"""Phase 1 (Color #26): Fetch all-sky Gaia DR4 nss_vim_fl & multi-survey data.

Audits 100% of ``gaiadr4.nss_vim_fl`` (N = 3,775 unique all-sky sources:
2,841 ``VIMF`` + 934 ``VIML`` linear-derivative solutions).

Stages (all checkpointed and resumable):
- Stage 1: ESA Gaia DR4 ``async`` TAP (UTF-8, live ``TAP_SCHEMA.columns`` check,
  exact ``COUNT(*)`` parity, NO ``correlations`` bloat, 27 companion tables incl.
  BOTH primary & secondary roles in ``nss_resolved_pair`` and deterministic dedup
  of ``vari_classifier_result``).
- Stage 2: IRSA ``gaia_dr3_source`` ``<= 30"`` cones via ``TAP_UPLOAD.mytab``
  (``batch=250``, 2 workers) storing full neighbor vectors for VIM PA-alignment,
  comoving pair tests, and ``<=30"`` bright-star halo vetting.
- Stage 3: IRSA ``allwise_p3as_psd`` (epoch ``2010.5``) + NASA HEASARC ``aavsovsx``
  (J2000, ``SAFE_NA_VALUES``, ``VSX_INDEPENDENT`` prioritized, post-blind ONLY).
- Stage 4: IRSA Gator ``spatial=Upload`` ``neowiser_p1bs_psd`` single-exposure IR
  vetting (``batch=50``, 4 workers, epoch ``2018.0``).
- Stage 5: SNAD ZTF DR unclipped curve download for all ``dec > -28, G >= 12.5``
  hosts (8 workers, polite retries, checkpointed in ``data/raw/ztf/``).
- Stage 6: 24-worker CPU sweep -> ``data/processed/c026_phase1_raw_metrics.csv``
  + ``data/processed/phase1_summary.json``.

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import os

for _env_k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_env_k, "1")

import io
import json
import math
import re
import sys
import time
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import requests
from astropy.table import Table
from astropy.utils import iers

iers.conf.auto_download = False
iers.conf.auto_max_age = None

SRC_DIR = Path(__file__).resolve().parent
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from dr4_vim_math import (
    DYN_PRIORITY,
    E_BPRP_OVER_AG,
    GAIA_DR3_EPOCH_YEAR,
    GAIA_DR4_EPOCH_YEAR,
    J2000_EPOCH_YEAR,
    SAFE_NA_VALUES,
    WISE_W1_SAT_GUARD_MAG,
    analyze_ztf_vim_lightcurve,
    angular_sep_arcsec,
    classify_vsx_vim,
    compute_neowise_visit_metrics,
    compute_vim_geometry_and_kinematics,
    dumps_strict_json,
    evaluate_nss_masses_glare_overlap,
    evaluate_nss_resolved_pair_kinematics,
    evaluate_spurious_scanangle_vim,
    evaluate_vim_neighbor_and_halo,
    is_true_flag,
    load_ztf_curve_any,
    propagate_ra_dec,
    repair_utf8_mojibake,
    sanitize_json,
    to_finite_float,
)

C26_ROOT = Path(__file__).resolve().parents[1]
RAW_DIR = C26_ROOT / "data" / "raw"
ESA_DIR = RAW_DIR / "esa"
HALO_CHUNKS_DIR = RAW_DIR / "halos_chunks_v2"
VSX_CHUNKS_DIR = RAW_DIR / "vsx_chunks"
NEO_CHUNKS_DIR = RAW_DIR / "neowise_chunks"
ZTF_DIR = RAW_DIR / "ztf"
ZTF_CHUNKS_DIR = RAW_DIR / "ztf_metrics_chunks"
PROC_DIR = C26_ROOT / "data" / "processed"

ESA_ASYNC_URL = "https://gea.esac.esa.int/tap-server/tap/async"
IRSA_TAP_URL = "https://irsa.ipac.caltech.edu/TAP/sync"
HEASARC_TAP_URL = "https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync"
SNAD_ZTF_URL = "https://db.ztf.snad.space/api/v3/data/latest/circle/full/json"

PROGRESS_LOG = PROC_DIR / "sweep_progress.log"
SEED_CSV = ESA_DIR / "nss_vim_fl.csv"
STAGE1_CSV = RAW_DIR / "c026_stage1_rows_base_v2.csv"
HALOS_CSV = RAW_DIR / "gaia_dr3_halos_c026_v2.csv"
ALLWISE_CSV = RAW_DIR / "allwise_matches_c026.csv"
VSX_CSV = RAW_DIR / "vsx_matches_c026.csv"
NEO_METRICS_CSV = RAW_DIR / "neowise_metrics_c026.csv"
ZTF_METRICS_CSV = RAW_DIR / "ztf_metrics_c026.csv"
PHASE1_CSV = PROC_DIR / "c026_phase1_raw_metrics.csv"
PHASE1_JSON = PROC_DIR / "phase1_summary.json"

SEED_TABLE = "gaiadr4.nss_vim_fl"
UNWISE_EPOCH_YR = 2010.5
CPU_WORKERS = min(24, max(4, (os.cpu_count() or 8) - 2))
ZTF_DL_WORKERS = 8

SEED_COLS: list[str] = [
    "solution_id", "source_id", "solution_type", "obj_func_value", "gof",
    "significance", "efficiency", "flags", "rv_used", "astrometric_jitter",
    "astrometric_n_obs_al", "astrometric_n_good_obs_al",
    "ra", "ra_error", "dec", "dec_error", "parallax", "parallax_error",
    "pmra", "pmra_error", "pmdec", "pmdec_error", "ref_flux_g",
    "vim_d_ra", "vim_d_ra_error", "vim_d_dec", "vim_d_dec_error",
    "derivative_vim_d_ra", "derivative_vim_d_ra_error",
    "derivative_vim_d_dec", "derivative_vim_d_dec_error",
    "correlations",
    "tuwe", "tuwe_uncertainty_rescaled",
]

COMPANION_SPECS: list[tuple[str, str, list[str], str, list[str] | None]] = [
    # (key, table_name, cols, join_col_on_target, dedup_cols)
    ("gaia_source", "gaiadr4.gaia_source",
     ["source_id", "ref_epoch", "ra", "dec", "l", "b", "parallax", "parallax_error",
      "pmra", "pmra_error", "pmdec", "pmdec_error", "pm", "phot_g_mean_mag", "phot_g_mean_flux", "phot_bp_mean_mag",
      "phot_rp_mean_mag", "bp_rp", "ruwe", "radial_velocity", "radial_velocity_error",
      "astrometric_excess_noise", "blended", "fraction_double_lined", "ag",
      "ipd_frac_multi_peak", "ipd_frac_odd_win",
      "ipd_gof_harmonic_amplitude", "ipd_gof_harmonic_phase",
      "phot_variable_flag", "phot_variable_best_class", "phot_variable_score"],
     "source_id", ["source_id"]),
    ("nss_two_body_orbit", "gaiadr4.nss_two_body_orbit",
     ["source_id", "solution_id", "solution_type", "period", "period_error", "eccentricity",
      "eccentricity_error", "inclination", "semi_amplitude_primary", "semi_major_axis",
      "gof", "significance", "bootstrap_probability", "rv_n_good_obs_primary"],
     "source_id", None),
    ("nss_two_body_orbit_supp", "gaiadr4.nss_two_body_orbit_supp",
     ["source_id", "solution_type", "period", "eccentricity", "significance"],
     "source_id", None),
    ("nss_masses", "gaiadr4.nss_masses",
     ["source_id", "solution_id", "combination_method", "m1", "m1_lower", "m1_upper",
      "m2", "m2_lower", "m2_upper", "fluxratio", "fluxratio_lower", "fluxratio_upper",
      "m1_ref", "flag"],
     "source_id", None),
    ("nss_masses_supp", "gaiadr4.nss_masses_supp",
     ["source_id", "solution_id", "combination_method", "m1", "m1_lower", "m1_upper",
      "m2", "m2_lower", "m2_upper", "fluxratio", "fluxratio_lower", "fluxratio_upper",
      "m1_ref", "flag"],
     "source_id", None),
    ("rvs_two_body_orbit", "gaiadr4.rvs_two_body_orbit",
     ["source_id", "period", "period_error", "eccentricity", "inclination",
      "semi_amplitude_primary", "center_of_mass_velocity"],
     "source_id", ["source_id"]),
    ("nss_multiplicity", "gaiadr4.nss_multiplicity",
     ["source_id", "number_of_pairs", "related_sources"],
     "source_id", ["source_id"]),
    ("nss_non_linear_spectro", "gaiadr4.nss_non_linear_spectro",
     ["source_id", "solution_type", "gof", "efficiency", "first_derivative_velocity"],
     "source_id", ["source_id"]),
    ("nss_resolved_pair_pri", "gaiadr4.nss_resolved_pair",
     ["source_id", "source_id_secondary", "solution_type", "separation", "separation_au",
      "position_angle", "physical_flags", "pmra_diff", "pmdec_diff",
      "fractional_mass_from_acceleration", "parallax_significance"],
     "source_id", None),
    ("nss_resolved_pair_sec", "gaiadr4.nss_resolved_pair",
     ["source_id", "source_id_secondary", "solution_type", "separation", "separation_au",
      "position_angle", "physical_flags", "pmra_diff", "pmdec_diff",
      "fractional_mass_from_acceleration", "parallax_significance"],
     "source_id_secondary", None),
    ("vari_eclipsing_binary", "gaiadr4.vari_eclipsing_binary",
     ["source_id", "frequency", "frequency_error", "model_type", "global_ranking",
      "geom_model_reference_level", "geom_model_gaussian1_depth", "geom_model_gaussian2_depth",
      "geom_model_cosine_half_period_amplitude"],
     "source_id", ["source_id"]),
    ("vari_long_period_variable", "gaiadr4.vari_long_period_variable",
     ["source_id", "model_phot_frequency", "model_g_amplitude", "score_lpv", "chemical_type"],
     "source_id", ["source_id"]),
    ("vari_rrlyrae", "gaiadr4.vari_rrlyrae",
     ["source_id", "pf", "p1_o", "best_classification", "peak_to_peak_g"],
     "source_id", ["source_id"]),
    ("vari_cepheid", "gaiadr4.vari_cepheid",
     ["source_id", "pf", "p1_o", "type_best_classification", "peak_to_peak_g"],
     "source_id", ["source_id"]),
    ("vari_yso", "gaiadr4.vari_yso",
     ["source_id", "periodicity_index_g", "asymmetry_index_g", "periodicity_asymmetry_class_g",
      "timescale_g", "amplitude_g", "colour_label"],
     "source_id", ["source_id"]),
    ("vari_flaring_star", "gaiadr4.vari_flaring_star",
     ["source_id", "num_flares", "num_segments"],
     "source_id", ["source_id"]),
    ("vari_short_timescale", "gaiadr4.vari_short_timescale",
     ["source_id", "amplitude_estimate", "frequency", "number_of_fov_transits"],
     "source_id", ["source_id"]),
    ("vari_compact_companion", "gaiadr4.vari_compact_companion",
     ["source_id", "period", "mod_min_mass_ratio", "mod_min_mass_ratio_three_sigma"],
     "source_id", ["source_id"]),
    ("vari_agn", "gaiadr4.vari_agn",
     ["source_id", "fractional_variability_g", "qso_variability"],
     "source_id", ["source_id"]),
    ("qso_candidates", "gaiadr4.qso_candidates",
     ["source_id", "classlabel_dsc", "classprob_dsc_combmod_quasar", "redshift_qsoc",
      "vari_best_class_name", "vari_agn_membership_score"],
     "source_id", ["source_id"]),
    ("vari_classifier_result", "gaiadr4.vari_classifier_result",
     ["source_id", "classifier_name", "classifier_best_class_name", "classifier_best_class_prob",
      "prob_ecl", "prob_lpv", "prob_rr", "prob_cep", "prob_yso", "prob_cv", "prob_syst", "prob_agn"],
     "source_id", None),
    ("vari_rad_vel_statistics", "gaiadr4.vari_rad_vel_statistics",
     ["source_id", "num_selected_rv", "range_rv", "trimmed_range_rv", "std_dev_rv",
      "std_dev_over_rms_err_rv", "median_rv", "abbe_rv"],
     "source_id", ["source_id"]),
    ("spurious_signal", "gaiadr4.spurious_signal",
     ["source_id", "astro_scanangle_red_chi2", "astro_scanangle_sig35",
      "phot_g_scanangle_red_chi2", "phot_g_scanangle_sig24", "phot_g_corr_ipd"],
     "source_id", ["source_id"]),
    ("ap_xp", "gaiadr4.ap_xp",
     ["source_id", "teff_gspphot", "ag_gspphot", "ebpminrp_gspphot", "mh_gspphot",
      "logg_gspphot", "radius_flame", "mass_flame", "lum_flame", "distance_gspphot"],
     "source_id", ["source_id"]),
    ("ap_hot", "gaiadr4.ap_hot",
     ["source_id", "teff_esphs", "logg_esphs", "ag_esphs", "ebpminrp_esphs", "flags_esphs"],
     "source_id", ["source_id"]),
    ("ap_rvs", "gaiadr4.ap_rvs",
     ["source_id", "teff_gspspec", "logg_gspspec", "mh_gspspec"],
     "source_id", ["source_id"]),
    ("ap_emission", "gaiadr4.ap_emission",
     ["source_id", "classlabel_espels", "classprob_espels_bestar"],
     "source_id", ["source_id"]),
    ("dr3_neighbourhood", "gaiadr4.dr3_neighbourhood",
     ["source_id", "dr3_source_id", "angular_distance", "magnitude_difference"],
     "source_id", None),
]


def _log(msg: str) -> None:
    stamp = time.strftime("%Y-%m-%d %H:%M:%S")
    line = f"[{stamp}] {msg}"
    print(line, flush=True)
    PROC_DIR.mkdir(parents=True, exist_ok=True)
    with PROGRESS_LOG.open("a", encoding="utf-8", newline="\n") as fh:
        fh.write(line + "\n")


def _run_esa_async_utf8(query: str, label: str, max_retries: int = 10) -> str:
    for attempt in range(1, max_retries + 1):
        try:
            r = requests.post(
                ESA_ASYNC_URL,
                data={
                    "REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv",
                    "MAXREC": "250000", "PHASE": "RUN", "QUERY": query,
                },
                allow_redirects=False,
                timeout=90,
            )
            if r.status_code in (429, 500, 502, 503, 504):
                wait = min(150.0, 8.0 * (1.7 ** (attempt - 1)))
                _log(f"  [ESA] {label} submit HTTP {r.status_code} ({attempt}/{max_retries}); sleep {wait:.0f}s")
                time.sleep(wait)
                continue
            r.raise_for_status()
            loc = r.headers.get("Location", "").strip()
            if not loc:
                raise RuntimeError(f"Missing Location header (HTTP {r.status_code})")
            t0 = time.monotonic()
            phase = "PENDING"
            while phase in ("PENDING", "QUEUED", "EXECUTING", "UNKNOWN"):
                time.sleep(2.0)
                rp = requests.get(f"{loc}/phase", timeout=40)
                if rp.status_code in (429, 500, 502, 503, 504):
                    time.sleep(6.0)
                    continue
                phase = rp.content.decode("utf-8", errors="replace").strip().upper()
                if time.monotonic() - t0 > 1800.0:
                    raise TimeoutError(f"{label} exceeded 30 min")
            if phase != "COMPLETED":
                err = requests.get(f"{loc}/error", timeout=30).content.decode("utf-8", errors="replace").strip()[:400]
                if "Cannot parse query" in err or "Unresolved" in err:
                    raise ValueError(f"{label} SQL error: {err}")
                raise RuntimeError(f"{label} phase={phase}: {err}")
            res = requests.get(f"{loc}/results/result", timeout=600)
            res.raise_for_status()
            try:
                requests.delete(loc, timeout=15)
            except Exception:
                pass
            txt = res.content.decode("utf-8")
            if not txt.strip():
                raise RuntimeError(f"{label} returned empty body")
            return txt
        except ValueError:
            raise
        except Exception as exc:
            if attempt >= max_retries:
                raise RuntimeError(f"{label} failed after {max_retries} attempts: {exc}") from exc
            wait = min(150.0, 10.0 * (1.7 ** (attempt - 1)))
            _log(f"  [ESA] {label} attempt {attempt}/{max_retries} failed ({exc}); sleep {wait:.0f}s")
            time.sleep(wait)
    raise RuntimeError(f"{label} exhausted retries")


def _run_esa_count(query: str, label: str) -> int:
    txt = _run_esa_async_utf8(query, f"{label}_cnt", max_retries=8)
    lines = [ln.strip() for ln in txt.strip().splitlines() if ln.strip()]
    if len(lines) < 2:
        raise RuntimeError(f"COUNT(*) failed for {label}: {txt[:200]}")
    return int(float(lines[1].split(",")[0]))


def _get_esa_schema_cols() -> dict[str, set[str]]:
    cache = ESA_DIR / "_tap_schema_cols.json"
    if cache.exists() and cache.stat().st_size > 100:
        return {k: set(v) for k, v in json.loads(cache.read_text(encoding="utf-8")).items()}
    tables = sorted({SEED_TABLE} | {spec[1] for spec in COMPANION_SPECS})
    in_list = ",".join(f"'{t}'" for t in tables)
    txt = _run_esa_async_utf8(
        f"SELECT table_name, column_name FROM TAP_SCHEMA.columns WHERE table_name IN ({in_list})",
        "c026_tap_schema",
    )
    df = pd.read_csv(io.StringIO(txt), keep_default_na=False)
    cmap: dict[str, set[str]] = {}
    for tn, cn in zip(df["table_name"].astype(str), df["column_name"].astype(str)):
        cmap.setdefault(tn.strip().lower(), set()).add(cn.strip().lower())
    ESA_DIR.mkdir(parents=True, exist_ok=True)
    with cache.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write(json.dumps({k: sorted(v) for k, v in cmap.items()}, indent=2) + "\n")
    _log(f"  [Stage 1] Verified live TAP_SCHEMA.columns for {len(cmap)} tables.")
    return cmap


def _fetch_companion(
    key: str,
    table_name: str,
    desired_cols: list[str],
    join_col: str,
    col_map: dict[str, set[str]],
    dedup_cols: list[str] | None,
) -> pd.DataFrame:
    out_csv = ESA_DIR / f"{key}.csv"
    str_cols = [c for c in ("source_id", "dr4_source_id", "dr3_source_id", "solution_id", "source_id_secondary", "related_sources") if c in desired_cols]
    dtype_map = {c: str for c in str_cols}
    if out_csv.exists() and out_csv.stat().st_size > 5:
        df = pd.read_csv(out_csv, dtype=dtype_map, keep_default_na=False, na_values=SAFE_NA_VALUES, low_memory=False)
        _log(f"  [Stage 1 cache] {key}: {len(df):,} rows")
        return df

    avail = col_map.get(table_name.lower(), set())
    if not avail:
        raise RuntimeError(f"Table {table_name} missing from live TAP_SCHEMA.columns!")
    missing = [c for c in desired_cols if c.lower() not in avail]
    if missing:
        raise ValueError(f"[{key}] Requested columns missing in {table_name}: {missing}")
    if join_col.lower() not in avail:
        raise ValueError(f"[{key}] Join column {join_col} missing in {table_name}")

    sel = ", ".join(f"t.{c}" for c in desired_cols)
    sub = f"(SELECT DISTINCT source_id FROM {SEED_TABLE})"
    exp_n = _run_esa_count(f"SELECT COUNT(*) AS n FROM {table_name} t INNER JOIN {sub} s ON t.{join_col} = s.source_id", key)
    if exp_n == 0:
        df = pd.DataFrame(columns=desired_cols)
        df.to_csv(out_csv, index=False, encoding="utf-8", lineterminator="\n")
        _log(f"  [Stage 1] {key}: 0 rows (exact COUNT=0)")
        return df

    txt = _run_esa_async_utf8(
        f"SELECT {sel} FROM {table_name} t INNER JOIN {sub} s ON t.{join_col} = s.source_id",
        key,
    )
    df = pd.read_csv(io.StringIO(txt), dtype=dtype_map, keep_default_na=False, na_values=SAFE_NA_VALUES, low_memory=False)
    if len(df) != exp_n:
        raise RuntimeError(f"[{key}] COUNT(*) parity mismatch: expected {exp_n}, got {len(df)}")
    if dedup_cols:
        df = df.drop_duplicates(subset=dedup_cols, keep="first")
    df.to_csv(out_csv, index=False, encoding="utf-8", lineterminator="\n")
    _log(f"  [Stage 1] {key}: {len(df):,} rows (COUNT(*)={exp_n:,} parity OK)")
    return df


def _stage1_esa_dr4() -> tuple[pd.DataFrame, dict[str, pd.DataFrame]]:
    ESA_DIR.mkdir(parents=True, exist_ok=True)
    if STAGE1_CSV.exists() and STAGE1_CSV.stat().st_size > 1000:
        df_base = pd.read_csv(STAGE1_CSV, dtype={"source_id": str, "matched_dr3_sid": str, "solution_id": str, "nss_rp_partner_sid": str}, keep_default_na=False, na_values=SAFE_NA_VALUES, low_memory=False)
        comps: dict[str, pd.DataFrame] = {}
        all_ok = True
        for key, _, dcols, _, _ in COMPANION_SPECS:
            p = ESA_DIR / f"{key}.csv"
            if not p.exists():
                all_ok = False
                break
            sc = {c: str for c in ("source_id", "dr3_source_id", "solution_id", "source_id_secondary", "related_sources") if c in dcols}
            comps[key] = pd.read_csv(p, dtype=sc, keep_default_na=False, na_values=SAFE_NA_VALUES, low_memory=False)
        if all_ok and len(df_base) == 3775:
            _log(f"[Stage 1] Using cached {STAGE1_CSV.name}: {len(df_base):,} rows")
            return df_base, comps

    _log("[Stage 1/6] Fetching Gaia DR4 nss_vim_fl & 27 companion tables via ESA async TAP...")
    col_map = _get_esa_schema_cols()

    # Fetch seed table without correlations bloat.
    if SEED_CSV.exists() and SEED_CSV.stat().st_size > 1000:
        df_seed = pd.read_csv(SEED_CSV, dtype={"source_id": str, "solution_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES, low_memory=False)
        _log(f"  [Stage 1 cache] seed {SEED_TABLE}: {len(df_seed):,} rows")
    else:
        avail_s = col_map.get(SEED_TABLE.lower(), set())
        miss_s = [c for c in SEED_COLS if c.lower() not in avail_s]
        if miss_s:
            raise ValueError(f"Seed columns missing in {SEED_TABLE}: {miss_s}")
        exp_seed = _run_esa_count(f"SELECT COUNT(*) AS n FROM {SEED_TABLE}", "seed")
        if exp_seed != 3775:
            raise RuntimeError(f"Unexpected COUNT(*) for {SEED_TABLE}: {exp_seed} != 3775")
        txt = _run_esa_async_utf8(f"SELECT {', '.join(SEED_COLS)} FROM {SEED_TABLE}", "nss_vim_fl")
        df_seed = pd.read_csv(io.StringIO(txt), dtype={"source_id": str, "solution_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES, low_memory=False)
        if len(df_seed) != exp_seed:
            raise RuntimeError(f"Seed parity mismatch: {len(df_seed)} != {exp_seed}")
        df_seed.to_csv(SEED_CSV, index=False, encoding="utf-8", lineterminator="\n")
        _log(f"  [Stage 1] seed {SEED_TABLE}: {len(df_seed):,} rows (COUNT(*)={exp_seed:,} parity OK)")

    comps = {}
    for key, tname, dcols, jcol, ddup in COMPANION_SPECS:
        comps[key] = _fetch_companion(key, tname, dcols, jcol, col_map, ddup)

    # Assemble base table keeping VIM astrometry explicit vs gaia_source.
    df = df_seed.copy()
    df["source_id"] = df["source_id"].astype(str).str.strip()
    df = df.rename(columns={
        "ra": "vim_ra", "ra_error": "vim_ra_error",
        "dec": "vim_dec", "dec_error": "vim_dec_error",
        "parallax": "vim_parallax", "parallax_error": "vim_parallax_error",
        "pmra": "vim_pmra", "pmra_error": "vim_pmra_error",
        "pmdec": "vim_pmdec", "pmdec_error": "vim_pmdec_error",
    })

    # Attach gaia_source (exact 1:1 verified)
    gs = comps["gaia_source"].copy()
    gs["source_id"] = gs["source_id"].astype(str).str.strip()
    df["in_gaia_source"] = df["source_id"].isin(set(gs["source_id"]))
    gs_keep = [c for c in gs.columns if c != "source_id"]
    m_gs = df[["source_id"]].merge(gs[["source_id"] + gs_keep].drop_duplicates("source_id"), on="source_id", how="left")
    for c in gs_keep:
        df[c] = m_gs[c].values

    # Attach dr3_neighbourhood -> matched_dr3_sid (NEVER dr3_source_id!)
    # Note: gaiadr4.dr3_neighbourhood.angular_distance is stored in milliarcseconds (mas) -> divide by 1000.0!
    dr3n = comps["dr3_neighbourhood"].copy()
    if len(dr3n) > 0:
        dr3n["source_id"] = dr3n["source_id"].astype(str).str.strip()
        dr3n["ang_num"] = pd.to_numeric(dr3n["angular_distance"], errors="coerce")
        dr3n = dr3n.sort_values(["source_id", "ang_num"], ascending=[True, True]).drop_duplicates("source_id", keep="first")
        dr3n = dr3n.rename(columns={"dr3_source_id": "matched_dr3_sid", "angular_distance": "dr3_match_sep_arcsec", "magnitude_difference": "dr3_match_dmag"})
        m_d3 = df[["source_id"]].merge(dr3n[["source_id", "matched_dr3_sid", "dr3_match_sep_arcsec", "dr3_match_dmag"]], on="source_id", how="left")
        df["matched_dr3_sid"] = m_d3["matched_dr3_sid"].fillna("").astype(str).str.strip()
        df["dr3_match_sep_arcsec"] = pd.to_numeric(m_d3["dr3_match_sep_arcsec"], errors="coerce").values / 1000.0
        df["dr3_match_dmag"] = m_d3["dr3_match_dmag"].values
    else:
        df["matched_dr3_sid"] = ""
        df["dr3_match_sep_arcsec"] = float("nan")
        df["dr3_match_dmag"] = float("nan")

    # Attach nss_two_body_orbit (prioritizing dynamical over EclipsingBinary, recording EB flag separately).
    nss2 = comps["nss_two_body_orbit"].copy()
    if len(nss2) > 0:
        nss2["source_id"] = nss2["source_id"].astype(str).str.strip()
        prio_map = {t: i for i, t in enumerate(DYN_PRIORITY)}
        df["in_nss_two_body_orbit"] = df["source_id"].isin(set(nss2["source_id"]))
        eb_sids = set(nss2.loc[nss2["solution_type"].astype(str).str.strip() == "EclipsingBinary", "source_id"])
        df["in_nss_eclipsing_binary"] = df["source_id"].isin(eb_sids)
        nss2["_prio"] = nss2["solution_type"].astype(str).str.strip().map(lambda x: prio_map.get(x, 99))
        nss2_best = nss2.sort_values(["source_id", "_prio"]).drop_duplicates("source_id", keep="first")
        rm = {
            "solution_type": "nss_orb_solution_type",
            "period": "nss_orb_period_d",
            "period_error": "nss_orb_period_err_d",
            "eccentricity": "nss_orb_ecc",
            "inclination": "nss_orb_incl_deg",
            "semi_amplitude_primary": "nss_orb_k1_kms",
            "semi_major_axis": "nss_orb_a_mas",
            "gof": "nss_orb_gof",
            "significance": "nss_orb_sig",
        }
        m_n2 = df[["source_id"]].merge(nss2_best[["source_id"] + list(rm.keys())].rename(columns=rm), on="source_id", how="left")
        for dst in rm.values():
            df[dst] = m_n2[dst].values
    else:
        df["in_nss_two_body_orbit"] = False
        df["in_nss_eclipsing_binary"] = False

    # Attach nss_masses (+ nss_masses_supp flag)
    nm = comps["nss_masses"].copy()
    nms = comps["nss_masses_supp"].copy()
    df["in_nss_masses"] = df["source_id"].isin(set(nm["source_id"].astype(str).str.strip())) if len(nm) > 0 else False
    df["in_nss_masses_supp"] = df["source_id"].isin(set(nms["source_id"].astype(str).str.strip())) if len(nms) > 0 else False
    if len(nm) > 0:
        nm["source_id"] = nm["source_id"].astype(str).str.strip()
        nm["m2l_n"] = pd.to_numeric(nm["m2_lower"], errors="coerce").fillna(-1.0)
        nm_b = nm.sort_values(["source_id", "m2l_n"], ascending=[True, False]).drop_duplicates("source_id", keep="first")
        nm_rm = {
            "combination_method": "nss_combination_method",
            "m1": "nss_m1", "m1_lower": "nss_m1_lower", "m1_upper": "nss_m1_upper",
            "m2": "nss_m2", "m2_lower": "nss_m2_lower", "m2_upper": "nss_m2_upper",
            "fluxratio": "nss_fluxratio", "fluxratio_lower": "nss_fluxratio_lower", "fluxratio_upper": "nss_fluxratio_upper",
            "flag": "nss_masses_flag",
        }
        m_nm = df[["source_id"]].merge(nm_b[["source_id"] + list(nm_rm.keys())].rename(columns=nm_rm), on="source_id", how="left")
        for dst in nm_rm.values():
            df[dst] = m_nm[dst].values

    # Attach nss_resolved_pair (UNION of primary and secondary roles!)
    rp_frames = []
    if len(comps["nss_resolved_pair_pri"]) > 0:
        t = comps["nss_resolved_pair_pri"].copy()
        t["vim_sid"] = t["source_id"].astype(str).str.strip()
        t["nss_rp_partner_sid"] = t["source_id_secondary"].astype(str).str.strip()
        t["nss_rp_role"] = "PRIMARY"
        rp_frames.append(t)
    if len(comps["nss_resolved_pair_sec"]) > 0:
        t = comps["nss_resolved_pair_sec"].copy()
        t["vim_sid"] = t["source_id_secondary"].astype(str).str.strip()
        t["nss_rp_partner_sid"] = t["source_id"].astype(str).str.strip()
        t["nss_rp_role"] = "SECONDARY"
        rp_frames.append(t)
    if rp_frames:
        rp_all = pd.concat(rp_frames, ignore_index=True)
        # gaiadr4.nss_resolved_pair.separation is in mas (1,070-3,959 mas), so use 1e9 for missing!
        rp_all["sep_n"] = pd.to_numeric(rp_all["separation"], errors="coerce").fillna(1e9)
        rp_best = rp_all.sort_values(["vim_sid", "sep_n", "nss_rp_partner_sid"]).drop_duplicates("vim_sid", keep="first")
        df["in_nss_resolved_pair"] = df["source_id"].isin(set(rp_best["vim_sid"]))
        rp_rm = {
            "nss_rp_role": "nss_rp_role",
            "nss_rp_partner_sid": "nss_rp_partner_sid",
            "solution_type": "nss_rp_solution_type",
            "separation": "nss_rp_sep_arcsec",
            "separation_au": "nss_rp_sep_au",
            "position_angle": "nss_rp_pa_deg",
            "physical_flags": "nss_rp_physical_flag",
            "pmra_diff": "nss_rp_pmra_diff",
            "pmdec_diff": "nss_rp_pmdec_diff",
        }
        m_rp = df[["source_id"]].merge(rp_best[["vim_sid"] + list(rp_rm.keys())].rename(columns={"vim_sid": "source_id", **rp_rm}), on="source_id", how="left")
        for dst in rp_rm.values():
            df[dst] = m_rp[dst].values
        # gaiadr4.nss_resolved_pair.separation is in mas -> store in true arcsec.
        df["nss_rp_sep_arcsec"] = pd.to_numeric(df["nss_rp_sep_arcsec"], errors="coerce") / 1000.0
        # Attach exact DR3 partner ID when cached via nss_rp_partner_dr3.csv (for blend identity verification).
        rp_dr3_csv = ESA_DIR / "nss_rp_partner_dr3.csv"
        if rp_dr3_csv.exists() and rp_dr3_csv.stat().st_size > 20:
            rp3 = pd.read_csv(rp_dr3_csv, dtype=str, keep_default_na=False)
            rp3["ang_n"] = pd.to_numeric(rp3["angular_distance"], errors="coerce").fillna(1e9)
            rp3 = rp3.sort_values(["partner_dr4_sid", "ang_n"]).drop_duplicates("partner_dr4_sid", keep="first")
            p3_map = dict(zip(rp3["partner_dr4_sid"].str.strip(), rp3["partner_dr3_sid"].str.strip()))
            df["nss_rp_partner_dr3_sid"] = df["nss_rp_partner_sid"].fillna("").astype(str).str.strip().map(lambda s: p3_map.get(s, ""))
        else:
            df["nss_rp_partner_dr3_sid"] = ""
    else:
        df["in_nss_resolved_pair"] = False
        df["nss_rp_partner_dr3_sid"] = ""

    # Deterministic dedup of vari_classifier_result (prioritize nTransits:5+ then highest prob).
    vc = comps["vari_classifier_result"].copy()
    if len(vc) > 0:
        vc["source_id"] = vc["source_id"].astype(str).str.strip()
        vc["_nt5"] = vc["classifier_name"].astype(str).str.contains("nTransits:5", case=False, na=False).map(lambda b: 0 if b else 1)
        vc["_prob"] = pd.to_numeric(vc["classifier_best_class_prob"], errors="coerce").fillna(-1.0)
        vc_b = vc.sort_values(["source_id", "_nt5", "_prob"], ascending=[True, True, False]).drop_duplicates("source_id", keep="first")
        vc_rm = {
            "classifier_name": "vari_clf_name",
            "classifier_best_class_name": "vari_clf_best_class",
            "classifier_best_class_prob": "vari_clf_best_prob",
            "prob_ecl": "vari_clf_prob_ecl",
            "prob_lpv": "vari_clf_prob_lpv",
            "prob_yso": "vari_clf_prob_yso",
            "prob_cv": "vari_clf_prob_cv",
            "prob_agn": "vari_clf_prob_agn",
        }
        m_vc = df[["source_id"]].merge(vc_b[["source_id"] + list(vc_rm.keys())].rename(columns=vc_rm), on="source_id", how="left")
        for dst in vc_rm.values():
            df[dst] = m_vc[dst].values

    def _attach(key: str, flag_col: str, rename_map: dict[str, str]) -> None:
        t = comps[key]
        if len(t) == 0:
            df[flag_col] = False
            for dst in rename_map.values():
                df[dst] = float("nan")
            return
        t2 = t.copy()
        t2["source_id"] = t2["source_id"].astype(str).str.strip()
        df[flag_col] = df["source_id"].isin(set(t2["source_id"]))
        keep_src = [k for k in rename_map if k in t2.columns]
        if keep_src:
            t_sub = t2[["source_id"] + keep_src].drop_duplicates("source_id").rename(columns=rename_map)
            m = df[["source_id"]].merge(t_sub, on="source_id", how="left")
            for dst in rename_map.values():
                if dst in m.columns:
                    df[dst] = m[dst].values

    _attach("nss_two_body_orbit_supp", "in_nss_two_body_orbit_supp",
            {"solution_type": "nss_orb_supp_type", "period": "nss_orb_supp_period_d",
             "eccentricity": "nss_orb_supp_ecc", "significance": "nss_orb_supp_sig"})
    _attach("rvs_two_body_orbit", "in_rvs_two_body_orbit",
            {"period": "rvs2b_period_d", "semi_amplitude_primary": "rvs2b_k1_kms", "eccentricity": "rvs2b_ecc"})
    _attach("nss_multiplicity", "in_nss_multiplicity", {"number_of_pairs": "nss_mult_n_pairs"})
    _attach("nss_non_linear_spectro", "in_nss_non_linear_spectro", {"solution_type": "nss_nls_type"})
    _attach("vari_eclipsing_binary", "in_vari_eb",
            {"frequency": "vari_eb_freq", "model_type": "vari_eb_model_type", "global_ranking": "vari_eb_rank",
             "geom_model_gaussian1_depth": "vari_eb_depth1", "geom_model_gaussian2_depth": "vari_eb_depth2",
             "geom_model_cosine_half_period_amplitude": "vari_eb_ell_amp"})
    _attach("vari_long_period_variable", "in_vari_lpv",
            {"model_phot_frequency": "vari_lpv_freq", "model_g_amplitude": "vari_lpv_amp",
             "score_lpv": "vari_lpv_score", "chemical_type": "vari_lpv_chem"})
    _attach("vari_rrlyrae", "in_vari_rrlyrae",
            {"pf": "vari_rr_pf", "p1_o": "vari_rr_p1o", "best_classification": "vari_rr_class", "peak_to_peak_g": "vari_rr_amp_g"})
    _attach("vari_cepheid", "in_vari_cepheid",
            {"pf": "vari_cep_pf", "p1_o": "vari_cep_p1o", "type_best_classification": "vari_cep_class", "peak_to_peak_g": "vari_cep_amp_g"})
    _attach("vari_yso", "in_vari_yso",
            {"periodicity_asymmetry_class_g": "vari_yso_class", "timescale_g": "vari_yso_timescale_d",
             "amplitude_g": "vari_yso_amp_g", "colour_label": "vari_yso_colour"})
    _attach("vari_flaring_star", "in_vari_flaring_star", {"num_flares": "vari_n_flares"})
    _attach("vari_short_timescale", "in_vari_short_timescale", {"frequency": "vari_st_freq", "amplitude_estimate": "vari_st_amp"})
    _attach("vari_compact_companion", "in_vari_compact_companion",
            {"period": "vcc_period_d", "mod_min_mass_ratio": "vcc_q_med", "mod_min_mass_ratio_three_sigma": "vcc_q3sig"})
    _attach("vari_agn", "in_vari_agn", {"fractional_variability_g": "vari_agn_fvar_g"})
    _attach("qso_candidates", "in_qso_candidates",
            {"classlabel_dsc": "qso_classlabel_dsc", "classprob_dsc_combmod_quasar": "qso_classprob_quasar",
             "redshift_qsoc": "qso_redshift", "vari_agn_membership_score": "qso_agn_score"})
    _attach("vari_rad_vel_statistics", "in_vari_rv_stats",
            {"num_selected_rv": "num_selected_rv", "range_rv": "range_rv",
             "trimmed_range_rv": "trimmed_range_rv", "std_dev_rv": "std_dev_rv",
             "std_dev_over_rms_err_rv": "std_dev_over_rms_err_rv", "median_rv": "median_rv", "abbe_rv": "abbe_rv"})
    _attach("spurious_signal", "in_spurious_signal",
            {"astro_scanangle_red_chi2": "astro_scanangle_red_chi2", "astro_scanangle_sig35": "astro_scanangle_sig35",
             "phot_g_scanangle_red_chi2": "phot_g_scanangle_red_chi2", "phot_g_scanangle_sig24": "phot_g_scanangle_sig24",
             "phot_g_corr_ipd": "phot_g_corr_ipd"})
    _attach("ap_xp", "in_ap_xp",
            {"teff_gspphot": "teff_gspphot", "ag_gspphot": "ag_gspphot", "radius_flame": "radius_flame",
             "mass_flame": "mass_flame", "lum_flame": "lum_flame", "distance_gspphot": "distance_gspphot"})
    _attach("ap_hot", "in_ap_hot",
            {"teff_esphs": "teff_esphs", "ag_esphs": "ag_esphs", "flags_esphs": "flags_esphs"})
    _attach("ap_rvs", "in_ap_rvs", {"teff_gspspec": "teff_gspspec", "mh_gspspec": "mh_gspspec"})
    _attach("ap_emission", "in_ap_emission", {"classlabel_espels": "classlabel_espels", "classprob_espels_bestar": "classprob_espels_bestar"})

    df.to_csv(STAGE1_CSV, index=False, encoding="utf-8", lineterminator="\n")
    _log(
        f"[Stage 1] Saved {STAGE1_CSV.name}: {len(df):,} rows, "
        f"in_vari_eb={int(df['in_vari_eb'].sum())}, in_nss_rp={int(df['in_nss_resolved_pair'].sum())}, "
        f"in_nss_masses={int(df['in_nss_masses'].sum())}, in_lpv={int(df['in_vari_lpv'].sum())}, "
        f"in_qso={int(df['in_qso_candidates'].sum())}"
    )
    return df, comps


def _irsa_tap_upload_with_split(
    chunk: list[tuple[str, float, float]],
    adql: str,
    *,
    maxrec: int = 500_000,
    split_threshold: int = 450_000,
    label: str = "irsa",
    timeout_s: int = 240,
) -> pd.DataFrame:
    if not chunk:
        return pd.DataFrame(columns=["sid_str"])
    tab = Table({
        "sid_str": np.array([c[0] for c in chunk], dtype="S24"),
        "ra_u": np.array([c[1] for c in chunk], dtype=np.float64),
        "dec_u": np.array([c[2] for c in chunk], dtype=np.float64),
    })
    buf = io.BytesIO()
    tab.write(buf, format="votable")
    vot_bytes = buf.getvalue()
    csv_txt = ""
    last_exc: Exception | None = None
    for attempt in range(1, 6):
        try:
            r = requests.post(
                IRSA_TAP_URL,
                data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "MAXREC": str(maxrec), "UPLOAD": "mytab,param:mytab", "QUERY": adql},
                files={"mytab": ("mytab.xml", vot_bytes, "application/x-votable+xml")},
                timeout=(20, timeout_s),
            )
            if r.status_code in (429, 500, 502, 503, 504):
                last_exc = RuntimeError(f"HTTP {r.status_code}")
                time.sleep(min(60, 4 * (2 ** (attempt - 1))))
                continue
            r.raise_for_status()
            cand = r.content.decode("utf-8", errors="replace")
            first_ln = cand.splitlines()[0].strip() if cand.strip() else ""
            if "sid_str" not in first_ln:
                raise RuntimeError(f"IRSA non-CSV: {cand[:200]}")
            csv_txt = cand
            break
        except Exception as exc:
            last_exc = exc
            if attempt < 5:
                time.sleep(min(60, 4 * (2 ** (attempt - 1))))
    if not csv_txt:
        if len(chunk) > 1:
            mid = len(chunk) // 2
            _log(f"  [{label}] failed ({last_exc}); splitting {len(chunk)} -> {mid}+{len(chunk)-mid}")
            return pd.concat([
                _irsa_tap_upload_with_split(chunk[:mid], adql, maxrec=maxrec, split_threshold=split_threshold, label=f"{label}_L", timeout_s=timeout_s),
                _irsa_tap_upload_with_split(chunk[mid:], adql, maxrec=maxrec, split_threshold=split_threshold, label=f"{label}_R", timeout_s=timeout_s),
            ], ignore_index=True)
        raise RuntimeError(f"[{label}] IRSA failed irreducibly: {last_exc}")
    df = pd.read_csv(io.StringIO(csv_txt), dtype={"sid_str": str, "nb_sid": str}, keep_default_na=False, na_values=SAFE_NA_VALUES, low_memory=False)
    df["sid_str"] = df["sid_str"].astype(str).str.strip()
    if len(df) >= split_threshold and len(chunk) > 1:
        mid = len(chunk) // 2
        _log(f"  [{label}] len={len(df):,} >= {split_threshold:,}; splitting {len(chunk)} -> {mid}+{len(chunk)-mid}")
        return pd.concat([
            _irsa_tap_upload_with_split(chunk[:mid], adql, maxrec=maxrec, split_threshold=split_threshold, label=label, timeout_s=timeout_s),
            _irsa_tap_upload_with_split(chunk[mid:], adql, maxrec=maxrec, split_threshold=split_threshold, label=label, timeout_s=timeout_s),
        ], ignore_index=True)
    return df


def _stage2_gaia_dr3_halos(df_base: pd.DataFrame) -> pd.DataFrame:
    halo_id_cols = {"source_id": str, "brightest_halo_sid": str, "nearest_nb_sid": str, "closest_blend_sid": str, "ambiguous_blend_sid": str}
    if HALOS_CSV.exists() and HALOS_CSV.stat().st_size > 1000:
        out = pd.read_csv(HALOS_CSV, dtype=halo_id_cols, keep_default_na=False, na_values=SAFE_NA_VALUES, low_memory=False)
        req_cols = {"ambiguous_blend_sid", "ambiguous_blend_kin_state", "close_ambiguous_blend_flag"}
        if req_cols.issubset(out.columns) and set(out["source_id"].astype(str).str.strip()) == set(df_base["source_id"].astype(str).str.strip()):
            _log(f"[Stage 2] Using cached {HALOS_CSV.name}: {len(out):,} rows")
            return out

    HALO_CHUNKS_DIR.mkdir(parents=True, exist_ok=True)
    _log("[Stage 2/6] Querying IRSA gaia_dr3_source <= 30\" neighbor cones via TAP_UPLOAD (batch=250, 2 workers)...")
    meta: dict[str, dict[str, Any]] = {}
    targets: list[tuple[str, float, float]] = []
    for r in df_base.to_dict(orient="records"):
        sid = str(r["source_id"]).strip()
        r16, d16 = propagate_ra_dec(
            to_finite_float(r["ra"]), to_finite_float(r["dec"]),
            to_finite_float(r.get("pmra")), to_finite_float(r.get("pmdec")),
            from_epoch_yr=GAIA_DR4_EPOCH_YEAR, to_epoch_yr=GAIA_DR3_EPOCH_YEAR,
        )
        dra_v = to_finite_float(r.get("vim_d_ra"))
        ddec_v = to_finite_float(r.get("vim_d_dec"))
        vim_pa = float(math.degrees(math.atan2(dra_v, ddec_v)) % 360.0) if (math.isfinite(dra_v) and math.isfinite(ddec_v)) else float("nan")
        gs_pmra_err = to_finite_float(r.get("pmra_error"))
        gs_pmdec_err = to_finite_float(r.get("pmdec_error"))
        meta[sid] = {
            "ra16": float(r16) if math.isfinite(r16) else float("nan"),
            "dec16": float(d16) if math.isfinite(d16) else float("nan"),
            "g": to_finite_float(r.get("phot_g_mean_mag")),
            "plx": to_finite_float(r.get("parallax")),
            "plx_err": to_finite_float(r.get("parallax_error")),
            "pmra": to_finite_float(r.get("pmra")),
            "pmra_err": gs_pmra_err if math.isfinite(gs_pmra_err) else to_finite_float(r.get("vim_pmra_error")),
            "pmdec": to_finite_float(r.get("pmdec")),
            "pmdec_err": gs_pmdec_err if math.isfinite(gs_pmdec_err) else to_finite_float(r.get("vim_pmdec_error")),
            "dr3_sid": str(r.get("matched_dr3_sid", "") or "").strip(),
            "vim_pa": vim_pa,
            "in_rp": is_true_flag(r.get("in_nss_resolved_pair")),
            "rp_phys": r.get("nss_rp_physical_flag"),
            "rp_sep": to_finite_float(r.get("nss_rp_sep_arcsec")),
            "rp_pa": to_finite_float(r.get("nss_rp_pa_deg")),
        }
        if math.isfinite(r16) and math.isfinite(d16):
            targets.append((sid, float(r16), float(d16)))

    adql = (
        "SELECT u.sid_str, g.source_id AS nb_sid, g.ra AS nb_ra, g.dec AS nb_dec, "
        "g.phot_g_mean_mag AS nb_g, g.parallax AS nb_plx, g.parallax_error AS nb_plx_err, "
        "g.pmra AS nb_pmra, g.pmra_error AS nb_pmra_err, g.pmdec AS nb_pmdec, g.pmdec_error AS nb_pmdec_err "
        "FROM gaia_dr3_source g, TAP_UPLOAD.mytab u "
        "WHERE 1=CONTAINS(POINT('ICRS', g.ra, g.dec), CIRCLE('ICRS', u.ra_u, u.dec_u, 0.0083333))"
    )
    bs = 250
    batches = [(bi, targets[st:st + bs]) for bi, st in enumerate(range(0, len(targets), bs))]

    def _run_batch(bi: int, chunk: list[tuple[str, float, float]]) -> Path:
        cp = HALO_CHUNKS_DIR / f"halo_up_{bi:04d}.csv"
        if cp.exists() and cp.stat().st_size > 50:
            return cp
        nb_df = _irsa_tap_upload_with_split(chunk, adql, maxrec=500_000, split_threshold=450_000, label=f"halos_{bi:04d}", timeout_s=240)
        grouped = {str(k): v for k, v in nb_df.groupby("sid_str")} if len(nb_df) > 0 else {}
        res_rows: list[dict[str, Any]] = []
        for sid0, ra0, dec0 in chunk:
            m = meta[sid0]
            dr3_sid = m["dr3_sid"]
            grp = grouped.get(sid0)
            nbs: list[dict[str, Any]] = []
            if grp is not None and len(grp) > 0:
                for nr_r in grp.to_dict("records"):
                    nb_sid = str(nr_r.get("nb_sid", "") or "").strip().replace(".0", "")
                    if dr3_sid and nb_sid == dr3_sid:
                        continue
                    nr = to_finite_float(nr_r.get("nb_ra"))
                    nd = to_finite_float(nr_r.get("nb_dec"))
                    ng = to_finite_float(nr_r.get("nb_g"))
                    if not (math.isfinite(nr) and math.isfinite(nd)):
                        continue
                    sep = float(angular_sep_arcsec(ra0, dec0, nr, nd))
                    nbs.append({
                        "source_id": nb_sid,
                        "ra": nr, "dec": nd, "sep_arcsec": sep, "phot_g_mean_mag": ng,
                        "parallax": to_finite_float(nr_r.get("nb_plx")),
                        "parallax_error": to_finite_float(nr_r.get("nb_plx_err")),
                        "pmra": to_finite_float(nr_r.get("nb_pmra")),
                        "pmra_error": to_finite_float(nr_r.get("nb_pmra_err")),
                        "pmdec": to_finite_float(nr_r.get("nb_pmdec")),
                        "pmdec_error": to_finite_float(nr_r.get("nb_pmdec_err")),
                    })
            ev = evaluate_vim_neighbor_and_halo(
                target_sid=dr3_sid or sid0,
                target_ra_dr3=ra0, target_dec_dr3=dec0, target_g=m["g"],
                target_plx=m["plx"], target_plx_err=m["plx_err"],
                target_pmra=m["pmra"], target_pmra_err=m["pmra_err"],
                target_pmdec=m["pmdec"], target_pmdec_err=m["pmdec_err"],
                vim_pa_deg=m["vim_pa"], neighbors=nbs,
                in_nss_resolved_pair=m["in_rp"],
                nss_rp_physical_flag=m["rp_phys"],
                nss_rp_sep_arcsec=m["rp_sep"],
                nss_rp_pa_deg=m["rp_pa"],
            )
            res_rows.append({"source_id": sid0, **ev})
        pd.DataFrame(res_rows).to_csv(cp, index=False, encoding="utf-8", lineterminator="\n")
        return cp

    done = 0
    with ThreadPoolExecutor(max_workers=2) as ex:
        futs = [ex.submit(_run_batch, bi, ch) for bi, ch in batches]
        for f in as_completed(futs):
            f.result()
            done += 1
            if done % 3 == 0 or done == len(batches):
                _log(f"  [Stage 2] {done}/{len(batches)} halo batches done")

    parts = [pd.read_csv(HALO_CHUNKS_DIR / f"halo_up_{bi:04d}.csv", dtype=halo_id_cols, keep_default_na=False, na_values=SAFE_NA_VALUES) for bi, _ in batches]
    out = pd.concat(parts, ignore_index=True)
    out.to_csv(HALOS_CSV, index=False, encoding="utf-8", lineterminator="\n")
    _log(
        f"[Stage 2] Saved {HALOS_CSV.name}: {len(out):,} rows, "
        f"halo_flagged={int((out['halo_reason'].astype(str) != 'CLEAN_ISOLATED').sum())}, "
        f"close_unbound_blend={int(out['close_unbound_blend_flag'].map(is_true_flag).sum())}, "
        f"close_pa_aligned={int(out['close_pa_aligned_blend_flag'].map(is_true_flag).sum())}"
    )
    return out


def _stage3_allwise_and_vsx(df_base: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    if ALLWISE_CSV.exists() and ALLWISE_CSV.stat().st_size > 1000:
        df_aw = pd.read_csv(ALLWISE_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
        _log(f"[Stage 3A] Using cached {ALLWISE_CSV.name}: {len(df_aw):,} rows")
    else:
        _log("[Stage 3A] Fetching IRSA allwise_p3as_psd matches via TAP_UPLOAD (epoch 2010.5)...")
        targets: list[tuple[str, float, float]] = []
        meta: dict[str, tuple[float, float]] = {}
        for r in df_base.to_dict(orient="records"):
            ra_p, dec_p = propagate_ra_dec(
                to_finite_float(r["ra"]), to_finite_float(r["dec"]),
                to_finite_float(r.get("pmra")), to_finite_float(r.get("pmdec")),
                from_epoch_yr=GAIA_DR4_EPOCH_YEAR, to_epoch_yr=UNWISE_EPOCH_YR,
            )
            if math.isfinite(ra_p) and math.isfinite(dec_p):
                sid = str(r["source_id"]).strip()
                targets.append((sid, float(ra_p), float(dec_p)))
                meta[sid] = (float(ra_p), float(dec_p))
        adql = (
            "SELECT u.sid_str, w.ra, w.dec, w.w1mpro, w.w2mpro, w.w3mpro, w.w3snr "
            "FROM allwise_p3as_psd w, TAP_UPLOAD.mytab u "
            "WHERE 1=CONTAINS(POINT('ICRS', w.ra, w.dec), CIRCLE('ICRS', u.ra_u, u.dec_u, 0.00083333))"
        )
        aw_rows: list[dict[str, Any]] = []
        for si in range(0, len(targets), 1000):
            sub = targets[si:si + 1000]
            dn = _irsa_tap_upload_with_split(sub, adql, maxrec=500_000, split_threshold=450_000, label=f"allwise_{si}", timeout_s=240)
            if len(dn) > 0:
                for sid, grp in dn.groupby("sid_str"):
                    ra0, dec0 = meta[str(sid)]
                    seps = angular_sep_arcsec(ra0, dec0, pd.to_numeric(grp["ra"], errors="coerce").to_numpy(), pd.to_numeric(grp["dec"], errors="coerce").to_numpy())
                    hits = np.flatnonzero(np.isfinite(seps) & (seps <= 3.0))
                    if len(hits) > 0:
                        bi = int(hits[int(np.argmin(seps[hits]))])
                        br = grp.iloc[bi]
                        aw_rows.append({
                            "source_id": str(sid),
                            "allwise_sep_arcsec": float(seps[bi]),
                            "allwise_w1": to_finite_float(br.get("w1mpro")),
                            "allwise_w2": to_finite_float(br.get("w2mpro")),
                            "allwise_w3": to_finite_float(br.get("w3mpro")),
                            "allwise_w3_snr": to_finite_float(br.get("w3snr")),
                        })
            _log(f"  [Stage 3A] {min(si + 1000, len(targets))}/{len(targets)} AllWISE checked")
        df_aw = pd.DataFrame(aw_rows) if aw_rows else pd.DataFrame(columns=["source_id", "allwise_sep_arcsec", "allwise_w1", "allwise_w2", "allwise_w3", "allwise_w3_snr"])
        df_aw.to_csv(ALLWISE_CSV, index=False, encoding="utf-8", lineterminator="\n")
        _log(f"[Stage 3A] Saved {ALLWISE_CSV.name}: {len(df_aw):,} matches")

    if VSX_CSV.exists() and VSX_CSV.stat().st_size > 100:
        df_vsx = pd.read_csv(VSX_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
        if len(df_vsx) > 0:
            recls = [
                classify_vsx_vim(str(nm or ""), str(vt or ""))
                for nm, vt in zip(df_vsx["vsx_name"].fillna(""), df_vsx["vsx_type"].fillna(""))
            ]
            df_vsx["vsx_provenance"] = [p for p, _ in recls]
            df_vsx["vsx_class_group"] = [g for _, g in recls]
        _log(f"[Stage 3B] Using cached {VSX_CSV.name}: {len(df_vsx):,} matches")
    else:
        _log("[Stage 3B] Fetching NASA HEASARC aavsovsx matches via TAP_UPLOAD (J2000, SAFE_NA_VALUES)...")
        vsx_adql = (
            "SELECT u.sid_str AS sid_str, v.name AS vsx_name, v.variability_type AS vsx_type, "
            "v.period AS vsx_period_d, v.ra AS vsx_ra, v.dec AS vsx_dec "
            "FROM aavsovsx v, TAP_UPLOAD.mytab u "
            "WHERE 1=CONTAINS(POINT('ICRS', v.ra, v.dec), CIRCLE('ICRS', u.ra_u, u.dec_u, 0.00083333))"
        )

        def _heasarc_upload_split(chunk: list[tuple[str, float, float]], label: str = "vsx") -> list[dict[str, Any]]:
            if not chunk:
                return []
            tab = Table({
                "sid_str": np.array([c[0] for c in chunk], dtype="S24"),
                "ra_u": np.array([c[1] for c in chunk], dtype=np.float64),
                "dec_u": np.array([c[2] for c in chunk], dtype=np.float64),
            })
            buf = io.BytesIO()
            tab.write(buf, format="votable")
            vot_bytes = buf.getvalue()
            raw_bytes = b""
            last_exc: Exception | None = None
            for attempt in range(1, 7):
                try:
                    resp = requests.post(
                        HEASARC_TAP_URL,
                        data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "votable", "MAXREC": "500000", "UPLOAD": "mytab,param:mytab", "QUERY": vsx_adql},
                        files={"mytab": ("mytab.xml", vot_bytes, "application/x-votable+xml")},
                        timeout=(20, 180),
                    )
                    if resp.status_code in (429, 500, 502, 503, 504):
                        last_exc = RuntimeError(f"HTTP {resp.status_code}")
                        time.sleep(min(60, 3 * (2 ** (attempt - 1))))
                        continue
                    resp.raise_for_status()
                    txt_head = resp.content[:1500].decode("utf-8", errors="replace")
                    if "QUERY_STATUS" in txt_head and 'value="ERROR"' in txt_head:
                        raise RuntimeError(f"HEASARC ERROR: {txt_head[:240]}")
                    if "<VOTABLE" not in txt_head.upper():
                        raise RuntimeError(f"HEASARC non-VOTable: {txt_head[:240]}")
                    raw_bytes = resp.content
                    break
                except Exception as exc:
                    last_exc = exc
                    if attempt < 6:
                        time.sleep(min(60, 3 * (2 ** (attempt - 1))))
            if not raw_bytes:
                if len(chunk) > 1:
                    mid = len(chunk) // 2
                    return _heasarc_upload_split(chunk[:mid], f"{label}_L") + _heasarc_upload_split(chunk[mid:], f"{label}_R")
                raise RuntimeError(f"[{label}] HEASARC failed: {last_exc}")
            try:
                vt = Table.read(io.BytesIO(raw_bytes), format="votable")
            except ValueError as exc:
                if "<VOTABLE" in raw_bytes.decode("utf-8", errors="replace").upper() and "No table found" in str(exc):
                    return []
                raise
            lm = {n.lower(): n for n in vt.colnames}
            c_sid = next((lm[k] for k in ("sid_str", "u_sid_str") if k in lm), "")
            c_name = next((lm[k] for k in ("vsx_name", "v_name", "name") if k in lm), "")
            c_type = next((lm[k] for k in ("vsx_type", "v_variability_type", "variability_type") if k in lm), "")
            c_per = next((lm[k] for k in ("vsx_period_d", "v_period", "period") if k in lm), "")
            c_ra = next((lm[k] for k in ("vsx_ra", "v_ra", "ra") if k in lm), "")
            c_dec = next((lm[k] for k in ("vsx_dec", "v_dec", "dec") if k in lm), "")
            rows_out: list[dict[str, Any]] = []
            for row in vt:
                nm_raw = row[c_name] if c_name else ""
                vt_raw = row[c_type] if c_type else ""
                sid_raw = row[c_sid] if c_sid else ""
                if isinstance(nm_raw, bytes):
                    nm_raw = nm_raw.decode("utf-8", errors="replace")
                if isinstance(vt_raw, bytes):
                    vt_raw = vt_raw.decode("utf-8", errors="replace")
                if isinstance(sid_raw, bytes):
                    sid_raw = sid_raw.decode("utf-8", errors="replace")
                rows_out.append({
                    "sid_str": str(sid_raw).strip(),
                    "vsx_name": repair_utf8_mojibake(str(nm_raw).strip()) if str(nm_raw) not in ("--", "nan", "None") else "",
                    "vsx_type": str(vt_raw).strip() if str(vt_raw) not in ("--", "nan", "None") else "",
                    "vsx_period_d": to_finite_float(row[c_per]) if c_per else float("nan"),
                    "vsx_ra": to_finite_float(row[c_ra]) if c_ra else float("nan"),
                    "vsx_dec": to_finite_float(row[c_dec]) if c_dec else float("nan"),
                })
            return rows_out

        targets_v: list[tuple[str, float, float]] = []
        for r in df_base.to_dict(orient="records"):
            ra_p, dec_p = propagate_ra_dec(
                to_finite_float(r["ra"]), to_finite_float(r["dec"]),
                to_finite_float(r.get("pmra")), to_finite_float(r.get("pmdec")),
                from_epoch_yr=GAIA_DR4_EPOCH_YEAR, to_epoch_yr=J2000_EPOCH_YEAR,
            )
            if math.isfinite(ra_p) and math.isfinite(dec_p):
                targets_v.append((str(r["source_id"]).strip(), float(ra_p), float(dec_p)))

        VSX_CHUNKS_DIR.mkdir(parents=True, exist_ok=True)
        bs_v = 800
        batches_v = [(bi, targets_v[st:st + bs_v]) for bi, st in enumerate(range(0, len(targets_v), bs_v))]

        def _vsx_batch(bi: int, chunk: list[tuple[str, float, float]]) -> Path:
            cp = VSX_CHUNKS_DIR / f"vsx_up_{bi:04d}.csv"
            if cp.exists() and cp.stat().st_size > 20:
                return cp
            hits_raw = _heasarc_upload_split(chunk, label=f"vsx_{bi:04d}")
            by_sid: dict[str, list[dict[str, Any]]] = {}
            for hr in hits_raw:
                by_sid.setdefault(hr["sid_str"], []).append(hr)
            out_r: list[dict[str, Any]] = []
            for sid, ra0, dec0 in chunk:
                cands = []
                for hr in by_sid.get(sid, []):
                    sep = float(angular_sep_arcsec(ra0, dec0, hr["vsx_ra"], hr["vsx_dec"]))
                    if not (math.isfinite(sep) and sep <= 3.0):
                        continue
                    prov, grp = classify_vsx_vim(hr["vsx_name"], hr["vsx_type"])
                    cands.append((0 if prov == "VSX_INDEPENDENT" else 1, sep, hr["vsx_name"], hr["vsx_type"], hr["vsx_period_d"], prov, grp))
                if cands:
                    cands.sort(key=lambda x: (x[0], x[1]))
                    _, s_b, nm_b, vt_b, pr_b, prov_b, grp_b = cands[0]
                    out_r.append({
                        "source_id": sid, "vsx_name": nm_b, "vsx_type": vt_b, "vsx_period_d": pr_b,
                        "vsx_sep_arcsec": s_b, "vsx_provenance": prov_b, "vsx_class_group": grp_b,
                    })
            if out_r:
                pd.DataFrame(out_r).to_csv(cp, index=False, encoding="utf-8", lineterminator="\n")
            else:
                cp.write_text("source_id,vsx_name,vsx_type,vsx_period_d,vsx_sep_arcsec,vsx_provenance,vsx_class_group\n", encoding="utf-8", newline="\n")
            return cp

        done = 0
        with ThreadPoolExecutor(max_workers=2) as ex:
            futs = [ex.submit(_vsx_batch, bi, sub) for bi, sub in batches_v]
            for f in as_completed(futs):
                f.result()
                done += 1
                _log(f"  [Stage 3B] {done}/{len(batches_v)} VSX batches done")
        parts = [pd.read_csv(VSX_CHUNKS_DIR / f"vsx_up_{bi:04d}.csv", dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES) for bi, _ in batches_v]
        df_vsx = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame(columns=["source_id", "vsx_name", "vsx_type", "vsx_period_d", "vsx_sep_arcsec", "vsx_provenance", "vsx_class_group"])
        df_vsx.to_csv(VSX_CSV, index=False, encoding="utf-8", lineterminator="\n")
        _log(f"[Stage 3B] Saved {VSX_CSV.name}: {len(df_vsx):,} matches (indep={int((df_vsx['vsx_provenance']=='VSX_INDEPENDENT').sum())})")

    return df_aw, df_vsx


def _stage4_neowise(df_base: pd.DataFrame) -> pd.DataFrame:
    if NEO_METRICS_CSV.exists() and NEO_METRICS_CSV.stat().st_size > 1000:
        out = pd.read_csv(NEO_METRICS_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
        if len(out) == len(df_base):
            _log(f"[Stage 4] Using cached {NEO_METRICS_CSV.name}: {len(out):,} rows")
            return out

    NEO_CHUNKS_DIR.mkdir(parents=True, exist_ok=True)
    _log("[Stage 4/6] Fetching IRSA NEOWISE-R single-exposure IR vetting via Gator Upload (batch=50, 4 workers)...")
    GATOR_URL = "https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query"
    rows = df_base[["source_id", "ra", "dec", "pmra", "pmdec"]].to_dict(orient="records")
    batches = [(i, rows[i:i + 50]) for i in range(0, len(rows), 50)]

    def _gator_upload_split(sub: list[dict[str, Any]], label: str = "neo") -> pd.DataFrame:
        if not sub:
            return pd.DataFrame()
        valid = []
        for r in sub:
            ra_p, dec_p = propagate_ra_dec(
                to_finite_float(r["ra"]), to_finite_float(r["dec"]),
                to_finite_float(r.get("pmra")), to_finite_float(r.get("pmdec")),
                from_epoch_yr=GAIA_DR4_EPOCH_YEAR, to_epoch_yr=2018.0,
            )
            if math.isfinite(ra_p) and math.isfinite(dec_p):
                valid.append((str(r["source_id"]), float(ra_p), float(dec_p)))
        if not valid:
            return pd.DataFrame()
        ut = Table({
            "ra": np.array([v[1] for v in valid], dtype=np.float64),
            "dec": np.array([v[2] for v in valid], dtype=np.float64),
        })
        buf = io.StringIO()
        ut.write(buf, format="ipac")
        tbl_bytes = buf.getvalue().encode("utf-8")
        last_exc: Exception | None = None
        for att in range(1, 6):
            try:
                resp = requests.post(
                    GATOR_URL,
                    data={
                        "catalog": "neowiser_p1bs_psd",
                        "spatial": "Upload",
                        "uradius": "3",
                        "uradunits": "arcsec",
                        "outfmt": "1",
                        "selcols": "ra,dec,mjd,w1mpro,w1sigmpro,w2mpro,w2sigmpro,qi_fact,saa_sep,moon_masked,qual_frame,cc_flags",
                    },
                    files={"filename": ("tbl.tbl", tbl_bytes, "text/plain")},
                    timeout=(20, 120),
                )
                if resp.status_code in (429, 500, 502, 503, 504):
                    last_exc = RuntimeError(f"HTTP {resp.status_code}")
                    time.sleep(min(45.0, 3.0 * (2 ** (att - 1))))
                    continue
                resp.raise_for_status()
                txt = resp.text
                if "\\RowsRetrieved" not in txt:
                    raise RuntimeError(f"Gator unexpected response: {txt[:180]}")
                gt = Table.read(txt, format="ipac")
                if len(gt) == 0:
                    return pd.DataFrame()
                gdf = gt.to_pandas()
                idx_map = {i + 1: valid[i][0] for i in range(len(valid))}
                gdf["sid_str"] = pd.to_numeric(gdf["cntr_01"], errors="coerce").map(idx_map)
                for sc in ("moon_masked", "cc_flags"):
                    if sc in gdf.columns:
                        gdf[sc] = gdf[sc].map(lambda x: x.decode("utf-8", errors="replace").strip() if isinstance(x, bytes) else str(x).strip())
                return gdf
            except Exception as exc:
                last_exc = exc
                if att < 5:
                    time.sleep(min(45.0, 3.0 * (2 ** (att - 1))))
        if len(sub) > 1:
            mid = len(sub) // 2
            return pd.concat([_gator_upload_split(sub[:mid], f"{label}_L"), _gator_upload_split(sub[mid:], f"{label}_R")], ignore_index=True)
        raise RuntimeError(f"[{label}] Gator NEOWISE-R failed irreducibly: {last_exc}")

    def _neo_batch(bi: int, chunk: list[dict[str, Any]]) -> Path:
        cp = NEO_CHUNKS_DIR / f"neo_gat_{bi:04d}.csv"
        if cp.exists() and cp.stat().st_size > 50:
            return cp
        df_all = _gator_upload_split(chunk, label=f"neo_{bi:04d}")
        grouped = {str(k): v for k, v in df_all.groupby("sid_str")} if len(df_all) > 0 else {}
        res_rows: list[dict[str, Any]] = []
        for r in chunk:
            sid = str(r["source_id"])
            empty_m = {
                "source_id": sid, "n_neowise_frames": 0, "n_neowise_visits": 0,
                "neowise_w1_med": float("nan"), "neowise_w2_med": float("nan"),
                "neowise_w1_delta_mag": float("nan"), "neowise_w1_iqr_mag": float("nan"),
                "neowise_ir_lpv_flag": False, "wise_saturated": False,
            }
            sub_df = grouped.get(sid)
            if sub_df is None or len(sub_df) == 0 or not math.isfinite(to_finite_float(r.get("ra"))):
                res_rows.append(empty_m)
                continue
            met = compute_neowise_visit_metrics(
                sub_df,
                ra_deg=to_finite_float(r["ra"]), dec_deg=to_finite_float(r["dec"]),
                pmra_masyr=to_finite_float(r.get("pmra")), pmdec_masyr=to_finite_float(r.get("pmdec")),
                ref_epoch_yr=GAIA_DR4_EPOCH_YEAR, max_sep_arcsec=3.0,
            )
            w1_med = to_finite_float(met.get("neo_w1_med"))
            w1_del = to_finite_float(met.get("neo_w1_range"))
            w1_iqr = to_finite_float(met.get("neo_w1_intra_visit_iqr_med"))
            n_vis = int(to_finite_float(met.get("n_neo_visits", 0)) or 0)
            w1w2 = to_finite_float(met.get("neo_w1w2_med"))
            w2_med = (w1_med - w1w2) if (math.isfinite(w1_med) and math.isfinite(w1w2)) else float("nan")
            sat = bool(is_true_flag(met.get("neo_w1_saturated")) or (math.isfinite(w1_med) and w1_med < WISE_W1_SAT_GUARD_MAG))
            ir_lpv = bool(is_true_flag(met.get("neo_lpv_or_ir_var_flag")) and (not sat))
            res_rows.append({
                "source_id": sid,
                "n_neowise_frames": int(to_finite_float(met.get("n_neo_clean_frames", len(sub_df))) or 0),
                "n_neowise_visits": n_vis,
                "neowise_w1_med": w1_med,
                "neowise_w2_med": w2_med,
                "neowise_w1_delta_mag": w1_del,
                "neowise_w1_iqr_mag": w1_iqr,
                "neowise_ir_lpv_flag": ir_lpv,
                "wise_saturated": sat,
            })
        pd.DataFrame(res_rows).to_csv(cp, index=False, encoding="utf-8", lineterminator="\n")
        return cp

    done = 0
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(_neo_batch, bi, ch) for bi, ch in batches]
        for f in as_completed(futs):
            f.result()
            done += 1
            if done % 5 == 0 or done == len(batches):
                _log(f"  [Stage 4] {done}/{len(batches)} NEOWISE-R Gator batches done")

    parts = [pd.read_csv(NEO_CHUNKS_DIR / f"neo_gat_{bi:04d}.csv", dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES) for bi, _ in batches]
    out = pd.concat(parts, ignore_index=True)
    out.to_csv(NEO_METRICS_CSV, index=False, encoding="utf-8", lineterminator="\n")
    _log(f"[Stage 4] Saved {NEO_METRICS_CSV.name}: {len(out):,} rows, >=6 visits={int((out['n_neowise_visits']>=6).sum())}")
    return out


def _stage5_download_ztf(df_base: pd.DataFrame) -> int:
    ZTF_DIR.mkdir(parents=True, exist_ok=True)
    dec_v = pd.to_numeric(df_base["dec"], errors="coerce")
    g_v = pd.to_numeric(df_base["phot_g_mean_mag"], errors="coerce")
    mask = (dec_v > -28.0) & (g_v >= 12.5)
    targets = df_base.loc[mask, ["source_id", "ra", "dec"]].to_dict(orient="records")
    _log(f"[Stage 5/6] ZTF DR download for {len(targets):,} visible (dec > -28, G >= 12.5) stars ({ZTF_DL_WORKERS} workers)...")

    def _fetch_one(r: dict[str, Any]) -> tuple[str, bool, str]:
        sid = str(r["source_id"])
        out_p = ZTF_DIR / f"{sid}.json"
        if out_p.exists() and out_p.stat().st_size >= 2:
            return sid, True, "cached"
        ra, dec = to_finite_float(r["ra"]), to_finite_float(r["dec"])
        if not (math.isfinite(ra) and math.isfinite(dec)):
            return sid, True, "no_coords"
        params = {"ra": f"{ra:.7f}", "dec": f"{dec:.7f}", "radius_arcsec": "2.0"}
        for att in range(1, 6):
            try:
                resp = requests.get(SNAD_ZTF_URL, params=params, timeout=45)
                if resp.status_code in (204, 404):
                    out_p.write_text("{}", encoding="utf-8", newline="\n")
                    return sid, True, "empty"
                if resp.status_code in (429, 500, 502, 503, 504):
                    time.sleep(min(45.0, 3.0 * (1.8 ** (att - 1))))
                    continue
                resp.raise_for_status()
                txt = resp.text.strip() or "{}"
                out_p.write_text(txt, encoding="utf-8", newline="\n")
                return sid, True, "ok"
            except Exception as exc:
                if att >= 5:
                    return sid, False, str(exc)[:120]
                time.sleep(min(45.0, 3.0 * (1.8 ** (att - 1))))
        return sid, False, "exhausted"

    n_dl = n_cache = n_empty = n_err = 0
    with ThreadPoolExecutor(max_workers=ZTF_DL_WORKERS) as ex:
        futs = [ex.submit(_fetch_one, r) for r in targets]
        for i, f in enumerate(as_completed(futs), 1):
            _, ok, st = f.result()
            if not ok:
                n_err += 1
            elif st == "cached":
                n_cache += 1
            elif st == "empty":
                n_empty += 1
            else:
                n_dl += 1
            if i % 250 == 0 or i == len(targets):
                _log(f"  [Stage 5] {i}/{len(targets)} (dl={n_dl}, cached={n_cache}, empty={n_empty}, err={n_err})")
    _log(f"[Stage 5] Complete: dl={n_dl}, cached={n_cache}, empty={n_empty}, err={n_err}")
    return n_err


def _process_cpu_chunk(chunk_rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    out: list[dict[str, Any]] = []
    for r in chunk_rows:
        sid = str(r["source_id"])
        geom = compute_vim_geometry_and_kinematics(
            solution_type=str(r.get("solution_type", "") or ""),
            vim_d_ra=to_finite_float(r.get("vim_d_ra")),
            vim_d_ra_error=to_finite_float(r.get("vim_d_ra_error")),
            vim_d_dec=to_finite_float(r.get("vim_d_dec")),
            vim_d_dec_error=to_finite_float(r.get("vim_d_dec_error")),
            derivative_vim_d_ra=to_finite_float(r.get("derivative_vim_d_ra")),
            derivative_vim_d_ra_error=to_finite_float(r.get("derivative_vim_d_ra_error")),
            derivative_vim_d_dec=to_finite_float(r.get("derivative_vim_d_dec")),
            derivative_vim_d_dec_error=to_finite_float(r.get("derivative_vim_d_dec_error")),
            correlations=r.get("correlations"),
            vim_parallax=to_finite_float(r.get("vim_parallax")),
            vim_parallax_error=to_finite_float(r.get("vim_parallax_error")),
            gs_parallax=to_finite_float(r.get("parallax")),
            gs_parallax_error=to_finite_float(r.get("parallax_error")),
            ref_flux_g=to_finite_float(r.get("ref_flux_g")),
            phot_g_mean_flux=to_finite_float(r.get("phot_g_mean_flux")),
            bp_rp=to_finite_float(r.get("bp_rp")),
            ipd_gof_harmonic_amplitude=to_finite_float(r.get("ipd_gof_harmonic_amplitude")),
            ipd_gof_harmonic_phase=to_finite_float(r.get("ipd_gof_harmonic_phase")),
        )
        spur = evaluate_spurious_scanangle_vim(
            astro_scanangle_sig35=to_finite_float(r.get("astro_scanangle_sig35")),
            astro_scanangle_red_chi2=to_finite_float(r.get("astro_scanangle_red_chi2")),
            phot_g_scanangle_sig24=to_finite_float(r.get("phot_g_scanangle_sig24")),
            phot_g_scanangle_red_chi2=to_finite_float(r.get("phot_g_scanangle_red_chi2")),
            phot_g_corr_ipd=to_finite_float(r.get("phot_g_corr_ipd")),
        )

        # Dereddened CMD estimates (real downloaded columns: ag_esphs -> ag_gspphot -> gaia_source.ag)
        g_mag = to_finite_float(r.get("phot_g_mean_mag"))
        bp_rp = to_finite_float(r.get("bp_rp"))
        ag = to_finite_float(r.get("ag_esphs"))
        if not math.isfinite(ag):
            ag = to_finite_float(r.get("ag_gspphot"))
        if not math.isfinite(ag):
            ag = to_finite_float(r.get("ag"))
        teff_ap = to_finite_float(r.get("teff_esphs"))
        if not math.isfinite(teff_ap):
            teff_ap = to_finite_float(r.get("teff_gspphot"))
        if not math.isfinite(teff_ap):
            teff_ap = to_finite_float(r.get("teff_gspspec"))
        plx_u = geom["plx_used_mas"]
        mg0 = (g_mag - (ag if math.isfinite(ag) else 0.0) + 5.0 * math.log10(plx_u) - 10.0) if (math.isfinite(g_mag) and math.isfinite(plx_u) and plx_u > 0.0) else float("nan")
        bprp0 = (bp_rp - E_BPRP_OVER_AG * (ag if math.isfinite(ag) else 0.0)) if math.isfinite(bp_rp) else float("nan")

        nm_ev = evaluate_nss_masses_glare_overlap(
            in_nss_masses=is_true_flag(r.get("in_nss_masses")),
            combination_method=str(r.get("nss_combination_method", "") or ""),
            m1=to_finite_float(r.get("nss_m1")),
            m1_lower=to_finite_float(r.get("nss_m1_lower")),
            m2_lower=to_finite_float(r.get("nss_m2_lower")),
            fluxratio=to_finite_float(r.get("nss_fluxratio")),
            fluxratio_lower=to_finite_float(r.get("nss_fluxratio_lower")),
            mg0_mag=mg0, bp_rp0_mag=bprp0,
            radius_flame=to_finite_float(r.get("radius_flame")),
            teff_est_k=teff_ap,
        )

        # Collect Gaia candidate periods for ZTF matching
        gaia_ps: list[float] = []
        eb_f = to_finite_float(r.get("vari_eb_freq"))
        if math.isfinite(eb_f) and eb_f > 0.0:
            gaia_ps.append(1.0 / eb_f)
        no_p = to_finite_float(r.get("nss_orb_period_d"))
        if math.isfinite(no_p) and no_p > 0.0:
            gaia_ps.append(no_p)
        for pc in ("vari_rr_pf", "vari_rr_p1o", "vari_cep_pf", "vari_cep_p1o"):
            pv = to_finite_float(r.get(pc))
            if math.isfinite(pv) and pv > 0.0:
                gaia_ps.append(pv)
        lpv_f = to_finite_float(r.get("vari_lpv_freq"))
        if math.isfinite(lpv_f) and lpv_f > 0.0:
            gaia_ps.append(1.0 / lpv_f)

        ztf_path = ZTF_DIR / f"{sid}.json"
        dec_v = to_finite_float(r.get("dec"))
        if ztf_path.exists() and math.isfinite(dec_v) and dec_v > -28.0 and math.isfinite(g_mag) and g_mag >= 12.5:
            df_lc = load_ztf_curve_any(ztf_path)
            ztf_m = analyze_ztf_vim_lightcurve(df_lc, ra_deg=to_finite_float(r.get("ra")), dec_deg=dec_v, gaia_periods_d=gaia_ps)
        else:
            ztf_m = {
                "ztf_analyzed": False, "ztf_n_total": 0, "ztf_n_g": 0, "ztf_n_r": 0,
                "ztf_std_g": float("nan"), "ztf_std_r": float("nan"),
                "ztf_iqr_g": float("nan"), "ztf_iqr_r": float("nan"),
                "ztf_p95_p05_g": float("nan"), "ztf_p95_p05_r": float("nan"),
                "ztf_best_band": "", "ztf_best_period_d": float("nan"), "ztf_best_fap": float("nan"),
                "ztf_best_amp_mag": float("nan"), "ztf_is_alias": False, "ztf_period_matches_gaia": False,
                "ztf_period_match_relation": "NO_GAIA_PERIOD",
                "ztf_amp_g_over_r": float("nan"), "ztf_chromatic_class": "NO_DUAL_BAND",
                "ztf_var_confirmed": False, "ztf_flat_refutation": False,
                "ztf_n_outlier_nights": 0, "ztf_gaia_dip_snr": float("nan"),
            }

        out.append({
            **r,
            "mg0_mag": mg0,
            "bp_rp0_mag": bprp0,
            "ag_used_mag": ag,
            "teff_est_k": teff_ap,
            **geom,
            **spur,
            **nm_ev,
            **ztf_m,
        })
    return out


def _stage6_cpu_sweep(
    df_base: pd.DataFrame,
    df_halos: pd.DataFrame,
    df_aw: pd.DataFrame,
    df_vsx: pd.DataFrame,
    df_neo: pd.DataFrame,
    ztf_dl_errors: int,
) -> pd.DataFrame:
    _log(f"[Stage 6/6] Running {CPU_WORKERS}-worker CPU sweep over {len(df_base):,} VIMs...")
    df = df_base.copy()
    for extra in (df_halos, df_aw, df_vsx, df_neo):
        if len(extra) > 0:
            ex_c = extra.copy()
            ex_c["source_id"] = ex_c["source_id"].astype(str).str.strip()
            ex_c = ex_c.drop_duplicates("source_id", keep="first")
            drop_dup = [c for c in ex_c.columns if c != "source_id" and c in df.columns]
            if drop_dup:
                ex_c = ex_c.drop(columns=drop_dup)
            df = df.merge(ex_c, on="source_id", how="left")

    rows = df.to_dict(orient="records")
    chunk_sz = max(40, math.ceil(len(rows) / (CPU_WORKERS * 2)))
    chunks = [rows[i:i + chunk_sz] for i in range(0, len(rows), chunk_sz)]
    results: list[dict[str, Any]] = []
    with ProcessPoolExecutor(max_workers=CPU_WORKERS) as ex:
        futs = [ex.submit(_process_cpu_chunk, ch) for ch in chunks]
        for idx, f in enumerate(as_completed(futs), 1):
            results.extend(f.result())
            if idx % 10 == 0 or idx == len(chunks):
                _log(f"  [Stage 6] {len(results):,}/{len(rows):,} CPU-swept")

    out = pd.DataFrame(results)
    # Restore canonical row ordering by source_id
    out["source_id"] = out["source_id"].astype(str).str.strip()
    out = out.sort_values("source_id").reset_index(drop=True)
    # Ensure exact string IDs stay clean
    for sc in ("matched_dr3_sid", "brightest_halo_sid", "nearest_nb_sid", "closest_blend_sid", "ambiguous_blend_sid", "nss_rp_partner_sid", "nss_rp_partner_dr3_sid", "solution_id"):
        if sc in out.columns:
            out[sc] = out[sc].fillna("").astype(str).map(lambda x: "" if x in ("nan", "None") else re.sub(r"\.0$", "", x))

    PROC_DIR.mkdir(parents=True, exist_ok=True)
    out.to_csv(PHASE1_CSV, index=False, encoding="utf-8", lineterminator="\n")

    ztf_cols = ["source_id"] + [c for c in out.columns if c.startswith("ztf_")]
    out[ztf_cols].to_csv(ZTF_METRICS_CSV, index=False, encoding="utf-8", lineterminator="\n")

    summary = {
        "n_total": int(len(out)),
        "n_unique_source_id": int(out["source_id"].nunique()),
        "n_vimf": int((out["solution_type"].astype(str).str.upper() == "VIMF").sum()),
        "n_viml": int((out["solution_type"].astype(str).str.upper() == "VIML").sum()),
        "n_in_gaia_source": int(out["in_gaia_source"].map(is_true_flag).sum()),
        "n_ztf_dl_errors": int(ztf_dl_errors),
        "n_ztf_visible_ge12p5": int(((pd.to_numeric(out["dec"], errors="coerce") > -28.0) & (pd.to_numeric(out["phot_g_mean_mag"], errors="coerce") >= 12.5)).sum()),
        "n_ztf_analyzed_ge30": int(out["ztf_analyzed"].map(is_true_flag).sum()),
        "n_ztf_var_confirmed": int(out["ztf_var_confirmed"].map(is_true_flag).sum()),
        "n_ztf_flat_refutation": int(out["ztf_flat_refutation"].map(is_true_flag).sum()),
        "n_neowise_ge6_visits": int((pd.to_numeric(out.get("n_neowise_visits"), errors="coerce") >= 6).sum()),
        "n_allwise_matches": int(pd.to_numeric(out.get("allwise_w1"), errors="coerce").notna().sum()),
        "n_vsx_matches": int(out.get("vsx_provenance", pd.Series(dtype=str)).fillna("").astype(str).isin(["VSX_INDEPENDENT", "VSX_GAIA_AUTO", "VSX_GAIA_ALERT", "VSX_GAIA_DERIVED"]).sum()),
        "n_vsx_independent": int((out.get("vsx_provenance", pd.Series(dtype=str)).fillna("") == "VSX_INDEPENDENT").sum()),
        "n_halo_flagged": int(out["halo_reason"].fillna("CLEAN_ISOLATED").astype(str).isin(["GAIA_NEIGHBOR_BLEND_2P5ARC", "GAIA_WING_BLEND_6ARC", "BRIGHT_STAR_HALO_GLARE_30ARC"]).sum()),
        "n_close_unbound_blend": int(out["close_unbound_blend_flag"].map(is_true_flag).sum()),
        "n_close_pa_aligned_blend": int(out["close_pa_aligned_blend_flag"].map(is_true_flag).sum()),
        "n_spurious_vim": int(out["spurious_vim_flag"].map(is_true_flag).sum()),
        "n_viml_unbound": int(out["viml_unbound_flag"].map(is_true_flag).sum()),
    }
    with PHASE1_JSON.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write(dumps_strict_json(sanitize_json(summary), indent=2) + "\n")
    _log(f"[Stage 6] Saved {PHASE1_CSV.name} ({len(out):,} rows) & {PHASE1_JSON.name}")
    _log(f"  Summary: {json.dumps(summary)}")
    return out


def main() -> None:
    t0 = time.monotonic()
    df_base, _ = _stage1_esa_dr4()
    df_halos = _stage2_gaia_dr3_halos(df_base)
    df_aw, df_vsx = _stage3_allwise_and_vsx(df_base)
    df_neo = _stage4_neowise(df_base)
    ztf_err = _stage5_download_ztf(df_base)
    _stage6_cpu_sweep(df_base, df_halos, df_aw, df_vsx, df_neo, ztf_err)
    _log(f"Phase 1 finished in {(time.monotonic() - t0)/60.0:.2f} min.")


if __name__ == "__main__":
    main()
