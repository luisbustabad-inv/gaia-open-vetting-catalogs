"""Phase 1 (Color #25): Fetch all-sky Gaia DR4 vari_compact_companion & multi-survey data.

Audits 100% of ``gaiadr4.vari_compact_companion`` (N = 6,224 unique all-sky sources).

Stages (all checkpointed and resumable):
- Stage 1: ESA Gaia DR4 ``async`` TAP (UTF-8, live ``TAP_SCHEMA.columns``, exact ``COUNT(*)``
  parity, NO ``correlations`` bloat, orphan rescue via ``all_source_astrometry`` +
  ``all_source_photometry``, 27 companion tables).
- Stage 2: IRSA ``gaia_dr3_source`` ``<= 30"`` cones (``batch=250``, 2 workers) computing
  ``halo_reason``, ``brightest_halo_sid`` (exact integer string) & wide-companion kinematics.
- Stage 3: IRSA ``allwise_p3as_psd`` (epoch ``2010.5``) + NASA HEASARC ``aavsovsx``
  (J2000, ``SAFE_NA_VALUES``, ``VSX_INDEPENDENT`` prioritized).
- Stage 4: IRSA ``neowiser_p1bs_psd`` all-sky single-exposure IR vetting (``batch=100``,
  ``MAXREC=500000``, recursive split at ``>= 450,000``, 3 workers, checkpointed).
- Stage 5: SNAD ZTF DR unclipped curve download for all ``dec > -28, G >= 12.5`` hosts
  (8 workers, polite retries, checkpointed in ``data/raw/ztf/``).
- Stage 6: 24-worker CPU sweep -> ``data/processed/c025_phase1_raw_metrics.csv``.

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import os

for _env_k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_env_k, "1")

import io
import json
import math
import shutil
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

from scipy.spatial import cKDTree

iers.conf.auto_download = False
iers.conf.auto_max_age = None

SRC_DIR = Path(__file__).resolve().parent
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from dr4_vcc_math import (
    DYN_PRIORITY,
    E_BPRP_OVER_AG,
    GAIA_DR3_EPOCH_YEAR,
    GAIA_DR4_EPOCH_YEAR,
    J2000_EPOCH_YEAR,
    SAFE_NA_VALUES,
    WISE_W1_SAT_GUARD_MAG,
    analyze_ztf_vcc_lightcurve,
    angular_sep_arcsec,
    classify_bright_halo_contamination,
    classify_vsx_vcc,
    compute_neowise_visit_metrics,
    dumps_strict_json,
    evaluate_nss_dynamical_orbit,
    evaluate_resolved_bound_wide_companion,
    evaluate_rvs_consistency,
    evaluate_vcc_host_and_tidal_physics,
    is_holl23_spurious_astrometric_scanangle,
    is_self_match_neighbor,
    is_true_flag,
    load_ztf_curve_any,
    parse_gaia_vcc_harmonics,
    propagate_ra_dec,
    repair_utf8_mojibake,
    sanitize_json,
    select_best_wide_companion,
    to_finite_float,
)

C25_ROOT = Path(__file__).resolve().parents[1]
REPO_ROOT = C25_ROOT.parent
RAW_DIR = C25_ROOT / "data" / "raw"
ESA_DIR = RAW_DIR / "esa"
OGLE_DIR = RAW_DIR / "ogle"
HALO_CHUNKS_DIR = RAW_DIR / "halos_chunks"
VSX_CHUNKS_DIR = RAW_DIR / "vsx_chunks"
NEO_CHUNKS_DIR = RAW_DIR / "neowise_chunks"
ZTF_DIR = RAW_DIR / "ztf"
ZTF_CHUNKS_DIR = RAW_DIR / "ztf_metrics_chunks"
PROC_DIR = C25_ROOT / "data" / "processed"

ESA_ASYNC_URL = "https://gea.esac.esa.int/tap-server/tap/async"
IRSA_TAP_URL = "https://irsa.ipac.caltech.edu/TAP/sync"
HEASARC_TAP_URL = "https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync"
SNAD_ZTF_URL = "https://db.ztf.snad.space/api/v3/data/latest/circle/full/json"
OGLE_OCVS_BASE = "https://sirius.astrouw.edu.pl/ogle/ogle4/OCVS"

PROGRESS_LOG = PROC_DIR / "sweep_progress.log"
STAGE1_CSV = RAW_DIR / "c025_stage1_rows_base.csv"
HALOS_CSV = RAW_DIR / "gaia_dr3_halos_c025.csv"
ALLWISE_CSV = RAW_DIR / "allwise_matches_c025.csv"
VSX_CSV = RAW_DIR / "vsx_matches_c025.csv"
OGLE_CSV = RAW_DIR / "ogle_matches_c025.csv"
NEO_METRICS_CSV = RAW_DIR / "neowise_metrics_c025.csv"
ZTF_METRICS_CSV = RAW_DIR / "ztf_metrics_c025.csv"
PHASE1_CSV = PROC_DIR / "c025_phase1_raw_metrics.csv"
PHASE1_JSON = PROC_DIR / "phase1_summary.json"

SEED_TABLE = "gaiadr4.vari_compact_companion"
STAGING_VCC = REPO_ROOT / "dr4_staging" / "gaiadr4_vari_compact_companion.csv"
UNWISE_EPOCH_YR = 2010.5
CPU_WORKERS = min(24, max(4, (os.cpu_count() or 8) - 2))
ZTF_DL_WORKERS = 8

COMPANION_SPECS: list[tuple[str, str, list[str], list[str] | None]] = [
    ("gaia_source", "gaiadr4.gaia_source",
     ["source_id", "ref_epoch", "ra", "dec", "l", "b", "parallax", "parallax_error",
      "pmra", "pmdec", "pm", "phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag",
      "bp_rp", "ruwe", "radial_velocity", "radial_velocity_error",
      "rv_nb_transits", "rv_renormalised_gof", "rv_expected_sig_to_noise", "rv_assumed_sb2",
      "astrometric_excess_noise_sig"],
     ["source_id"]),
    ("all_source_astrometry", "gaiadr4.all_source_astrometry",
     ["source_id", "ref_epoch", "ra", "dec", "l", "b", "parallax", "parallax_error",
      "pmra", "pmdec", "pm", "ruwe", "in_gaia_source", "astrometric_excess_noise_sig"],
     ["source_id"]),
    ("all_source_photometry", "gaiadr4.all_source_photometry",
     ["source_id", "phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag", "bp_rp"],
     ["source_id"]),
    ("nss_two_body_orbit", "gaiadr4.nss_two_body_orbit",
     ["source_id", "solution_id", "solution_type", "period", "period_error", "eccentricity",
      "eccentricity_error", "inclination", "inclination_error", "semi_amplitude_primary",
      "semi_amplitude_primary_error", "semi_major_axis", "gof", "significance",
      "bootstrap_probability", "rv_n_good_obs_primary"],
     None),
    ("nss_masses", "gaiadr4.nss_masses",
     ["source_id", "solution_id", "combination_method", "m1", "m1_lower", "m1_upper",
      "m2", "m2_lower", "m2_upper", "fluxratio", "fluxratio_lower", "fluxratio_upper",
      "m1_ref", "flag"],
     None),
    ("nss_masses_supp", "gaiadr4.nss_masses_supp",
     ["source_id", "solution_id", "combination_method", "m1", "m1_lower", "m1_upper",
      "m2", "m2_lower", "m2_upper", "fluxratio", "fluxratio_lower", "fluxratio_upper",
      "m1_ref", "flag"],
     None),
    ("rvs_two_body_orbit", "gaiadr4.rvs_two_body_orbit",
     ["source_id", "period", "period_error", "eccentricity", "semi_amplitude_primary",
      "semi_amplitude_secondary", "mass_ratio", "gof", "significance"],
     ["source_id"]),
    ("nss_acceleration_astro", "gaiadr4.nss_acceleration_astro",
     ["source_id", "solution_type", "gof", "significance", "accel_ra", "accel_dec"],
     ["source_id"]),
    ("nss_vim_fl", "gaiadr4.nss_vim_fl",
     ["source_id", "solution_type", "gof", "significance"],
     ["source_id"]),
    ("nss_resolved_pair", "gaiadr4.nss_resolved_pair",
     ["source_id", "source_id_secondary", "separation", "separation_au"],
     None),
    ("nss_multiplicity", "gaiadr4.nss_multiplicity",
     ["source_id", "number_of_pairs", "related_sources"],
     ["source_id"]),
    ("nss_non_linear_spectro", "gaiadr4.nss_non_linear_spectro",
     ["source_id", "solution_type", "gof", "significance", "first_derivative_velocity"],
     ["source_id"]),
    ("vari_eclipsing_binary", "gaiadr4.vari_eclipsing_binary",
     ["source_id", "frequency", "frequency_error", "model_type", "global_ranking",
      "geom_model_reference_level", "geom_model_gaussian1_depth", "geom_model_gaussian2_depth",
      "geom_model_cosine_half_period_amplitude"],
     ["source_id"]),
    ("vari_rrlyrae", "gaiadr4.vari_rrlyrae",
     ["source_id", "pf", "p1_o", "best_classification"],
     ["source_id"]),
    ("vari_cepheid", "gaiadr4.vari_cepheid",
     ["source_id", "pf", "p1_o", "type_best_classification"],
     ["source_id"]),
    ("vari_long_period_variable", "gaiadr4.vari_long_period_variable",
     ["source_id", "model_phot_frequency", "model_g_amplitude", "score_lpv", "chemical_type"],
     ["source_id"]),
    ("vari_yso", "gaiadr4.vari_yso",
     ["source_id", "variability_type", "variability_index"],
     ["source_id"]),
    ("vari_flaring_star", "gaiadr4.vari_flaring_star",
     ["source_id", "num_flares", "num_segments"],
     ["source_id"]),
    ("vari_agn", "gaiadr4.vari_agn",
     ["source_id", "fractional_variability_g"],
     ["source_id"]),
    ("qso_candidates", "gaiadr4.qso_candidates",
     ["source_id", "classlabel_dsc", "classlabel_dsc_combmod", "redshift_qsoc"],
     ["source_id"]),
    ("vari_rad_vel_statistics", "gaiadr4.vari_rad_vel_statistics",
     ["source_id", "num_selected_rv", "range_rv", "trimmed_range_rv", "std_dev_rv",
      "std_dev_over_rms_err_rv", "median_rv", "abbe_rv"],
     ["source_id"]),
    ("spurious_signal", "gaiadr4.spurious_signal",
     ["source_id", "astro_scanangle_red_chi2", "astro_scanangle_sig35",
      "phot_g_scanangle_red_chi2", "phot_g_scanangle_sig24", "phot_g_corr_ipd"],
     ["source_id"]),
    ("ap_xp", "gaiadr4.ap_xp",
     ["source_id", "teff_gspphot", "ag_gspphot", "ebpminrp_gspphot", "mh_gspphot",
      "logg_gspphot", "radius_flame", "mass_flame", "lum_flame", "distance_gspphot"],
     ["source_id"]),
    ("ap_hot", "gaiadr4.ap_hot",
     ["source_id", "teff_esphs", "logg_esphs", "ag_esphs", "ebpminrp_esphs", "spectraltype_esphs"],
     ["source_id"]),
    ("ap_rvs", "gaiadr4.ap_rvs",
     ["source_id", "teff_gspspec", "logg_gspspec", "mh_gspspec", "ag_gspspec"],
     ["source_id"]),
    ("ap_emission", "gaiadr4.ap_emission",
     ["source_id", "classlabel_espels", "classprob_espels_bestar"],
     ["source_id"]),
    ("dr3_neighbourhood", "gaiadr4.dr3_neighbourhood",
     ["source_id", "dr3_source_id", "angular_distance", "magnitude_difference"],
     None),
]


def _log(msg: str) -> None:
    stamp = time.strftime("%Y-%m-%d %H:%M:%S")
    line = f"[{stamp}] {msg}"
    print(line, flush=True)
    PROC_DIR.mkdir(parents=True, exist_ok=True)
    with PROGRESS_LOG.open("a", encoding="utf-8") as fh:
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
                time.sleep(2.5)
                rp = requests.get(f"{loc}/phase", timeout=40)
                if rp.status_code in (429, 500, 502, 503, 504):
                    time.sleep(8.0)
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
    tables = [SEED_TABLE] + [spec[1] for spec in COMPANION_SPECS]
    in_list = ",".join(f"'{t}'" for t in tables)
    txt = _run_esa_async_utf8(
        f"SELECT table_name, column_name FROM TAP_SCHEMA.columns WHERE table_name IN ({in_list})",
        "c025_tap_schema",
    )
    df = pd.read_csv(io.StringIO(txt), keep_default_na=False)
    cmap: dict[str, set[str]] = {}
    for tn, cn in zip(df["table_name"].astype(str), df["column_name"].astype(str)):
        cmap.setdefault(tn.strip().lower(), set()).add(cn.strip().lower())
    ESA_DIR.mkdir(parents=True, exist_ok=True)
    cache.write_text(json.dumps({k: sorted(v) for k, v in cmap.items()}, indent=2), encoding="utf-8")
    _log(f"  [Stage 1] Verified live TAP_SCHEMA.columns for {len(cmap)} tables.")
    return cmap


def _fetch_companion(
    key: str,
    table_name: str,
    desired_cols: list[str],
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
    kept = [c for c in desired_cols if (not avail) or (c.lower() in avail)]
    join_col = "source_id"
    if join_col not in [c.lower() for c in kept]:
        kept.insert(0, join_col)
    sel = ", ".join(f"t.{c}" for c in kept)
    sub = f"(SELECT DISTINCT source_id FROM {SEED_TABLE})"

    try:
        exp_n = _run_esa_count(f"SELECT COUNT(*) AS n FROM {table_name} t INNER JOIN {sub} s ON t.{join_col} = s.source_id", key)
    except ValueError as exc:
        _log(f"  [Stage 1 skip] {key} SQL schema mismatch: {exc}")
        df = pd.DataFrame(columns=kept)
        df.to_csv(out_csv, index=False, encoding="utf-8")
        return df

    if exp_n == 0:
        df = pd.DataFrame(columns=kept)
        df.to_csv(out_csv, index=False, encoding="utf-8")
        _log(f"  [Stage 1 ESA] {key}: 0 rows (verified)")
        return df

    txt = _run_esa_async_utf8(f"SELECT {sel} FROM {table_name} t INNER JOIN {sub} s ON t.{join_col} = s.source_id", key)
    df = pd.read_csv(io.StringIO(txt), dtype=dtype_map, keep_default_na=False, na_values=SAFE_NA_VALUES, low_memory=False)
    if len(df) != exp_n:
        raise RuntimeError(f"Trap #8 COUNT(*) mismatch for {key}: got {len(df)} vs expected {exp_n}")
    if dedup_cols:
        dc = [c for c in dedup_cols if c in df.columns]
        if dc:
            df = df.drop_duplicates(subset=dc)
    df.to_csv(out_csv, index=False, encoding="utf-8")
    _log(f"  [Stage 1 ESA] {key}: {len(df):,}/{exp_n:,} rows ({len(df.columns)} cols)")
    return df


def nearest_resolved_pairs(pairs: pd.DataFrame) -> pd.DataFrame:
    """One deterministic pair per primary. Gaia separation is in mas."""
    if pairs.empty:
        return pd.DataFrame(columns=["source_id", "source_id_secondary", "separation", "separation_au"])
    p = pairs.copy()
    for col in ("source_id", "source_id_secondary"):
        p[col] = p[col].astype(str).str.strip()
    p["separation"] = pd.to_numeric(p["separation"], errors="raise") / 1000.0
    return (
        p.sort_values(["source_id", "separation", "source_id_secondary", "separation_au"], na_position="last")
        .drop_duplicates("source_id")
    )


def _stage1_fetch_and_assemble() -> pd.DataFrame:
    ESA_DIR.mkdir(parents=True, exist_ok=True)
    if STAGE1_CSV.exists() and STAGE1_CSV.stat().st_size > 1_000_000:
        df_b = pd.read_csv(
            STAGE1_CSV,
            dtype={"source_id": str, "solution_id": str, "dr3_source_id": str},
            keep_default_na=False,
            na_values=SAFE_NA_VALUES,
            low_memory=False,
        )
        _log(f"[Stage 1] Using cached {STAGE1_CSV.name}: {len(df_b):,} rows")
        return df_b

    _log("[Stage 1/6] Fetching Gaia DR4 vari_compact_companion + 27 companion tables...")
    vcc_csv = ESA_DIR / "vari_compact_companion.csv"
    if not vcc_csv.exists():
        if STAGING_VCC.exists() and STAGING_VCC.stat().st_size > 1_000_000:
            shutil.copyfile(STAGING_VCC, vcc_csv)
            _log(f"  [Stage 1] Copied staged seed -> {vcc_csv.name}")
        else:
            txt = _run_esa_async_utf8(f"SELECT * FROM {SEED_TABLE}", "vari_compact_companion")
            vcc_csv.write_text(txt, encoding="utf-8")

    df_vcc = pd.read_csv(vcc_csv, dtype={"source_id": str, "solution_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES, low_memory=False)
    exp_vcc = _run_esa_count(f"SELECT COUNT(*) AS n FROM {SEED_TABLE}", "vcc_seed_parity")
    if len(df_vcc) != exp_vcc:
        raise RuntimeError(f"Seed parity mismatch: local={len(df_vcc)} vs ESA={exp_vcc}")
    _log(f"  [Stage 1] Verified seed parity: {len(df_vcc):,}/{exp_vcc:,} unique source_ids={df_vcc['source_id'].nunique():,}")

    cmap = _get_esa_schema_cols()
    tables: dict[str, pd.DataFrame] = {}
    for key, tname, cols, dcols in COMPANION_SPECS:
        tables[key] = _fetch_companion(key, tname, cols, cmap, dcols)

    # Assemble 1 row per unique source_id (N = 6,224), rescuing orphans from all_source_*.
    df = df_vcc.copy()
    df["source_id"] = df["source_id"].astype(str).str.strip()

    # Merge gaia_source + orphan fallback.
    gs = tables["gaia_source"].copy()
    gs["source_id"] = gs["source_id"].astype(str).str.strip()
    gs_set = set(gs["source_id"])
    df["in_gaia_source"] = df["source_id"].isin(gs_set)

    asa = tables["all_source_astrometry"].copy()
    asp = tables["all_source_photometry"].copy()
    if len(asa) > 0:
        asa["source_id"] = asa["source_id"].astype(str).str.strip()
    if len(asp) > 0:
        asp["source_id"] = asp["source_id"].astype(str).str.strip()

    # Merge base astrometry/photometry preferring gaia_source, filling orphans from all_source_*.
    df = df.merge(gs, on="source_id", how="left", suffixes=("", "_gs"))
    if len(asa) > 0:
        asa_ren = asa.rename(columns={c: f"{c}_asa" for c in asa.columns if c != "source_id"})
        df = df.merge(asa_ren, on="source_id", how="left")
        for c in ("ref_epoch", "ra", "dec", "l", "b", "parallax", "parallax_error", "pmra", "pmdec", "pm", "ruwe", "astrometric_excess_noise_sig"):
            if c in df.columns and f"{c}_asa" in df.columns:
                df[c] = df[c].combine_first(df[f"{c}_asa"])
    if len(asp) > 0:
        asp_ren = asp.rename(columns={c: f"{c}_asp" for c in asp.columns if c != "source_id"})
        df = df.merge(asp_ren, on="source_id", how="left")
        for c in ("phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag", "bp_rp"):
            if c in df.columns and f"{c}_asp" in df.columns:
                df[c] = df[c].combine_first(df[f"{c}_asp"])

    # Drop temporary _asa/_asp helper columns.
    drop_tmp = [c for c in df.columns if c.endswith("_asa") or c.endswith("_asp")]
    df = df.drop(columns=drop_tmp)

    # Best DR3 cross-match ID (live dr3_neighbourhood uses join key source_id).
    dr3n = tables["dr3_neighbourhood"]
    dr3_map: dict[str, str] = {}
    if len(dr3n) > 0 and "source_id" in dr3n.columns and "dr3_source_id" in dr3n.columns:
        d_s = dr3n.copy()
        d_s["source_id"] = d_s["source_id"].astype(str).str.strip()
        d_s["dr3_source_id"] = d_s["dr3_source_id"].astype(str).str.strip()
        d_s["_ang"] = pd.to_numeric(d_s.get("angular_distance"), errors="coerce").fillna(999.0)
        d_s = d_s.sort_values(["source_id", "_ang"]).drop_duplicates(subset=["source_id"], keep="first")
        dr3_map = dict(zip(d_s["source_id"], d_s["dr3_source_id"]))
    df["dr3_source_id"] = df["source_id"].map(dr3_map).astype("object").fillna("").astype(str)

    # Split nss_two_body_orbit into (1) EclipsingBinary flag and (2) best dynamical solution.
    nss_all = tables["nss_two_body_orbit"]
    eb_sids: set[str] = set()
    dyn_best: dict[str, dict[str, Any]] = {}
    n_nss_rows_map: dict[str, int] = {}
    if len(nss_all) > 0:
        nss_all = nss_all.copy()
        nss_all["source_id"] = nss_all["source_id"].astype(str).str.strip()
        for sid, cnt in nss_all.groupby("source_id").size().items():
            n_nss_rows_map[str(sid)] = int(cnt)
        eb_rows = nss_all[nss_all["solution_type"].astype(str).str.strip() == "EclipsingBinary"]
        eb_sids = set(eb_rows["source_id"])
        dyn_rows = nss_all[nss_all["solution_type"].astype(str).str.strip() != "EclipsingBinary"]
        prio_map = {t: i for i, t in enumerate(DYN_PRIORITY)}
        for sid, grp in dyn_rows.groupby("source_id"):
            g2 = grp.copy()
            g2["_pr"] = g2["solution_type"].astype(str).map(lambda x: prio_map.get(x.strip(), 99))
            best = g2.sort_values("_pr").iloc[0]
            dyn_best[str(sid)] = {
                "nss_dyn_type": str(best.get("solution_type", "")).strip(),
                "nss_dyn_period_d": to_finite_float(best.get("period")),
                "nss_dyn_ecc": to_finite_float(best.get("eccentricity")),
                "nss_dyn_k1_kms": to_finite_float(best.get("semi_amplitude_primary")),
                "nss_dyn_incl_deg": to_finite_float(best.get("inclination")),
                "nss_dyn_gof": to_finite_float(best.get("gof")),
                "nss_dyn_sig": to_finite_float(best.get("significance")),
                "nss_dyn_bootstrap_prob": to_finite_float(best.get("bootstrap_probability")),
                "nss_dyn_rv_n_good": to_finite_float(best.get("rv_n_good_obs_primary")),
            }

    df["in_nss_eclipsing_binary"] = df["source_id"].isin(eb_sids)
    df["n_nss_two_body_rows"] = df["source_id"].map(n_nss_rows_map).fillna(0).astype(int)
    for col in ("nss_dyn_type", "nss_dyn_period_d", "nss_dyn_ecc", "nss_dyn_k1_kms", "nss_dyn_incl_deg",
                "nss_dyn_gof", "nss_dyn_sig", "nss_dyn_bootstrap_prob", "nss_dyn_rv_n_good"):
        df[col] = df["source_id"].map(lambda s, c=col: dyn_best.get(s, {}).get(c, "" if c == "nss_dyn_type" else float("nan")))

    # Best nss_masses (+ supp fallback) preferring dynamical combination_method.
    nm_parts = []
    for k in ("nss_masses", "nss_masses_supp"):
        if len(tables[k]) > 0:
            nm_parts.append(tables[k].copy())
    nm_map: dict[str, dict[str, Any]] = {}
    if nm_parts:
        nm_all = pd.concat(nm_parts, ignore_index=True)
        nm_all["source_id"] = nm_all["source_id"].astype(str).str.strip()
        cm_prio = {"ECLIPSINGSPECTROSB1_M1": 0, "ORBITAL_SB1_M1": 1, "ORBITAL_M1": 2, "ORBITAL_LIA_M1": 3, "SB1_M1": 4}
        for sid, grp in nm_all.groupby("source_id"):
            g2 = grp.copy()
            g2["_pr"] = g2["combination_method"].astype(str).str.upper().map(lambda x: cm_prio.get(x.strip(), 9))
            best = g2.sort_values("_pr").iloc[0]
            nm_map[str(sid)] = {
                "nss_combination_method": str(best.get("combination_method", "")).strip(),
                "nss_m1": to_finite_float(best.get("m1")),
                "nss_m1_lower": to_finite_float(best.get("m1_lower")),
                "nss_m1_upper": to_finite_float(best.get("m1_upper")),
                "nss_m2": to_finite_float(best.get("m2")),
                "nss_m2_lower": to_finite_float(best.get("m2_lower")),
                "nss_m2_upper": to_finite_float(best.get("m2_upper")),
                "nss_fluxratio": to_finite_float(best.get("fluxratio")),
                "nss_fluxratio_lower": to_finite_float(best.get("fluxratio_lower")),
                "nss_fluxratio_upper": to_finite_float(best.get("fluxratio_upper")),
                "nss_m1_ref": str(best.get("m1_ref", "")).strip(),
                "nss_mass_flag": "" if pd.isna(best.get("flag")) else str(best.get("flag")).strip(),
            }
    df["in_nss_masses"] = df["source_id"].isin(nm_map)
    for col in ("nss_combination_method", "nss_m1", "nss_m1_lower", "nss_m1_upper", "nss_m2", "nss_m2_lower",
                "nss_m2_upper", "nss_fluxratio", "nss_fluxratio_lower", "nss_fluxratio_upper", "nss_m1_ref", "nss_mass_flag"):
        default_v: Any = "" if col in ("nss_combination_method", "nss_m1_ref", "nss_mass_flag") else float("nan")
        df[col] = df["source_id"].map(lambda s, c=col, dv=default_v: nm_map.get(s, {}).get(c, dv))

    # Simple left-joined companion tables.
    def _attach_flag_and_cols(tbl_key: str, flag_col: str, rename_map: dict[str, str]) -> None:
        t = tables[tbl_key]
        if len(t) == 0:
            df[flag_col] = False
            for dst in rename_map.values():
                df[dst] = float("nan")
            return
        t2 = t.copy()
        t2["source_id"] = t2["source_id"].astype(str).str.strip()
        sids = set(t2["source_id"])
        df[flag_col] = df["source_id"].isin(sids)
        keep_src = [k for k in rename_map if k in t2.columns]
        if keep_src:
            t_sub = t2[["source_id"] + keep_src].drop_duplicates(subset=["source_id"]).rename(columns=rename_map)
            m = df[["source_id"]].merge(t_sub, on="source_id", how="left")
            for dst in rename_map.values():
                if dst in m.columns:
                    df[dst] = m[dst].values

    _attach_flag_and_cols("rvs_two_body_orbit", "in_rvs_two_body_orbit",
                          {"period": "rvs2b_period_d", "semi_amplitude_primary": "rvs2b_k1_kms", "mass_ratio": "rvs2b_q"})
    _attach_flag_and_cols("nss_acceleration_astro", "in_nss_acceleration", {"solution_type": "nss_acc_type"})
    _attach_flag_and_cols("nss_vim_fl", "in_nss_vim_fl", {"solution_type": "nss_vim_type"})
    tables["nss_resolved_pair"] = nearest_resolved_pairs(tables["nss_resolved_pair"])
    _attach_flag_and_cols("nss_resolved_pair", "in_nss_resolved_pair", {"separation": "nss_rp_sep_arcsec", "separation_au": "nss_rp_sep_au"})
    _attach_flag_and_cols("nss_multiplicity", "in_nss_multiplicity", {"number_of_pairs": "nss_mult_n_pairs"})
    _attach_flag_and_cols("nss_non_linear_spectro", "in_nss_non_linear_spectro", {"solution_type": "nss_nls_type"})
    _attach_flag_and_cols("vari_eclipsing_binary", "in_vari_eb",
                          {"frequency": "vari_eb_freq", "model_type": "vari_eb_model_type", "global_ranking": "vari_eb_rank",
                           "geom_model_gaussian1_depth": "vari_eb_depth1", "geom_model_gaussian2_depth": "vari_eb_depth2",
                           "geom_model_cosine_half_period_amplitude": "vari_eb_ell_amp"})
    _attach_flag_and_cols("vari_rrlyrae", "in_vari_rrlyrae", {"best_classification": "vari_rr_class"})
    _attach_flag_and_cols("vari_cepheid", "in_vari_cepheid", {"type_best_classification": "vari_cep_class"})
    _attach_flag_and_cols("vari_long_period_variable", "in_vari_lpv",
                          {"model_g_amplitude": "vari_lpv_amp", "model_phot_frequency": "vari_lpv_freq",
                           "score_lpv": "vari_lpv_score", "chemical_type": "vari_lpv_chem"})
    _attach_flag_and_cols("vari_yso", "in_vari_yso", {"variability_type": "vari_yso_type"})
    _attach_flag_and_cols("vari_flaring_star", "in_vari_flaring_star", {"num_flares": "vari_n_flares"})
    _attach_flag_and_cols("vari_agn", "in_vari_agn", {"fractional_variability_g": "vari_agn_fvar_g"})
    _attach_flag_and_cols("qso_candidates", "in_qso_candidates", {"redshift_qsoc": "qso_redshift"})
    _attach_flag_and_cols("vari_rad_vel_statistics", "in_vari_rv_stats",
                          {"num_selected_rv": "num_selected_rv", "range_rv": "range_rv",
                           "trimmed_range_rv": "trimmed_range_rv", "std_dev_rv": "std_dev_rv",
                           "std_dev_over_rms_err_rv": "std_dev_over_rms_err_rv",
                           "median_rv": "median_rv", "abbe_rv": "abbe_rv"})
    _attach_flag_and_cols("spurious_signal", "in_spurious_signal",
                          {"astro_scanangle_red_chi2": "astro_scanangle_red_chi2",
                           "astro_scanangle_sig35": "astro_scanangle_sig35",
                           "phot_g_scanangle_red_chi2": "phot_g_scanangle_red_chi2",
                           "phot_g_scanangle_sig24": "phot_g_scanangle_sig24",
                           "phot_g_corr_ipd": "phot_g_corr_ipd"})
    _attach_flag_and_cols("ap_xp", "in_ap_xp",
                          {"teff_gspphot": "teff_gspphot", "ag_gspphot": "ag_gspphot", "radius_flame": "radius_flame",
                           "mass_flame": "mass_flame", "lum_flame": "lum_flame", "distance_gspphot": "distance_gspphot"})
    _attach_flag_and_cols("ap_hot", "in_ap_hot",
                          {"teff_esphs": "teff_esphs", "ag_esphs": "ag_esphs", "spectraltype_esphs": "spectraltype_esphs"})
    _attach_flag_and_cols("ap_rvs", "in_ap_rvs",
                          {"teff_gspspec": "teff_gspspec", "ag_gspspec": "ag_gspspec"})
    _attach_flag_and_cols("ap_emission", "in_ap_emission",
                          {"classlabel_espels": "classlabel_espels", "classprob_espels_bestar": "classprob_espels_bestar"})

    df.to_csv(STAGE1_CSV, index=False, encoding="utf-8")
    _log(f"[Stage 1] Saved {STAGE1_CSV.name}: {len(df):,} rows, orphans={(~df['in_gaia_source']).sum()}, in_nss_eb={df['in_nss_eclipsing_binary'].sum()}, in_vari_eb={df['in_vari_eb'].sum()}, in_nss_masses={df['in_nss_masses'].sum()}")
    return df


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
    df = pd.read_csv(io.StringIO(csv_txt), dtype={"sid_str": str}, keep_default_na=False, na_values=SAFE_NA_VALUES, low_memory=False)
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
    if HALOS_CSV.exists() and HALOS_CSV.stat().st_size > 1000:
        out = pd.read_csv(HALOS_CSV, dtype={"source_id": str, "brightest_halo_sid": str}, keep_default_na=False, na_values=SAFE_NA_VALUES, low_memory=False)
        if len(out) == len(df_base):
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
        ag_e = to_finite_float(r.get("ag_esphs"))
        if not math.isfinite(ag_e):
            ag_e = to_finite_float(r.get("ag_gspphot"))
        if not math.isfinite(ag_e):
            ag_e = to_finite_float(r.get("ag_gspspec"))
        te_e = to_finite_float(r.get("teff_esphs"))
        if not math.isfinite(te_e):
            te_e = to_finite_float(r.get("teff_gspphot"))
        if not math.isfinite(te_e):
            te_e = to_finite_float(r.get("teff_gspspec"))
        p_est = evaluate_vcc_host_and_tidal_physics(
            phot_g=to_finite_float(r.get("phot_g_mean_mag")),
            bp_rp=to_finite_float(r.get("bp_rp")),
            parallax_mas=to_finite_float(r.get("parallax")),
            parallax_error_mas=to_finite_float(r.get("parallax_error")),
            ag_est=ag_e,
            teff_ap=te_e,
            radius_flame=to_finite_float(r.get("radius_flame")),
            mass_flame=to_finite_float(r.get("mass_flame")),
            m1_nss=to_finite_float(r.get("nss_m1")),
            period_vcc_d=to_finite_float(r.get("period")),
            q_med=to_finite_float(r.get("mod_min_mass_ratio")),
            q_3sig=to_finite_float(r.get("mod_min_mass_ratio_three_sigma")),
            gaia_a2_g=float("nan"),
        )
        meta[sid] = {
            "ra16": float(r16) if math.isfinite(r16) else float("nan"),
            "dec16": float(d16) if math.isfinite(d16) else float("nan"),
            "g": to_finite_float(r.get("phot_g_mean_mag")),
            "plx": to_finite_float(r.get("parallax")),
            "plx_err": to_finite_float(r.get("parallax_error")),
            "pmra": to_finite_float(r.get("pmra")),
            "pmdec": to_finite_float(r.get("pmdec")),
            "m1_est": p_est["m1_est_msun"],
            "dr3_sid": str(r.get("dr3_source_id", "") or "").strip(),
        }
        if math.isfinite(r16) and math.isfinite(d16):
            targets.append((sid, float(r16), float(d16)))

    adql = (
        "SELECT u.sid_str, g.source_id AS nb_sid, g.ra AS nb_ra, g.dec AS nb_dec, "
        "g.phot_g_mean_mag AS nb_g, g.parallax AS nb_plx, g.parallax_error AS nb_plx_err, "
        "g.pmra AS nb_pmra, g.pmdec AS nb_pmdec "
        "FROM gaia_dr3_source g, TAP_UPLOAD.mytab u "
        "WHERE 1=CONTAINS(POINT('ICRS', g.ra, g.dec), CIRCLE('ICRS', u.ra_u, u.dec_u, 0.0083333))"
    )
    rank_map = {"CLEAN_ISOLATED": 0, "CLEAN": 0, "BRIGHT_STAR_HALO_GLARE_30ARC": 1, "GAIA_WING_BLEND_6ARC": 2, "GAIA_NEIGHBOR_BLEND_2P5ARC": 3}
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
            g_t = m["g"]
            dr3_sid = m["dr3_sid"]
            grp = grouped.get(sid0)
            best_reason, best_rank = "CLEAN_ISOLATED", 0
            nearest_sep = float("nan")
            brightest_sid = ""
            brightest_g = 99.0
            n_nbr = 0
            wide_candidates: list[dict[str, Any]] = []
            if grp is not None and len(grp) > 0:
                for nr_r in grp.to_dict("records"):
                    nb_sid = str(nr_r.get("nb_sid", "") or "").strip().replace(".0", "")
                    nr, nd, ng = to_finite_float(nr_r.get("nb_ra")), to_finite_float(nr_r.get("nb_dec")), to_finite_float(nr_r.get("nb_g"))
                    if not (math.isfinite(nr) and math.isfinite(nd)):
                        continue
                    sep = float(angular_sep_arcsec(ra0, dec0, nr, nd))
                    if is_self_match_neighbor(sid0, g_t, nb_sid, ng, sep) or (dr3_sid and is_self_match_neighbor(dr3_sid, g_t, nb_sid, ng, sep)):
                        continue
                    n_nbr += 1
                    if not math.isfinite(nearest_sep) or sep < nearest_sep:
                        nearest_sep = sep
                    if math.isfinite(ng) and ng < brightest_g:
                        brightest_g = ng
                        brightest_sid = nb_sid
                    rsn = classify_bright_halo_contamination(g_t, sep, ng)
                    if rank_map.get(rsn, 0) > best_rank:
                        best_rank, best_reason = rank_map.get(rsn, 0), rsn
                    wc = evaluate_resolved_bound_wide_companion(
                        target_plx_mas=m["plx"], target_plx_err_mas=m["plx_err"],
                        target_pmra=m["pmra"], target_pmdec=m["pmdec"],
                        target_m1_msun=m["m1_est"], nbr_sep_arcsec=sep,
                        nbr_plx_mas=to_finite_float(nr_r.get("nb_plx")),
                        nbr_plx_err_mas=to_finite_float(nr_r.get("nb_plx_err")),
                        nbr_pmra=to_finite_float(nr_r.get("nb_pmra")),
                        nbr_pmdec=to_finite_float(nr_r.get("nb_pmdec")),
                        nbr_gmag=ng,
                    )
                    if wc["wide_companion_kinematic_tier"] != "NONE":
                        wide_candidates.append(wc)
            wide_best = select_best_wide_companion(wide_candidates)
            res_rows.append({
                "source_id": sid0, "halo_reason": best_reason, "n_neighbors_30arc": n_nbr,
                "nearest_nbr_arcsec": nearest_sep, "brightest_halo_sid": brightest_sid,
                "brightest_halo_gmag": brightest_g if brightest_g < 90.0 else float("nan"),
                **wide_best,
            })
        pd.DataFrame(res_rows).to_csv(cp, index=False, encoding="utf-8")
        return cp

    done = 0
    with ThreadPoolExecutor(max_workers=2) as ex:
        futs = [ex.submit(_run_batch, bi, ch) for bi, ch in batches]
        for f in as_completed(futs):
            f.result()
            done += 1
            if done % 5 == 0 or done == len(batches):
                _log(f"  [Stage 2] {done}/{len(batches)} halo batches done")

    parts = [pd.read_csv(HALO_CHUNKS_DIR / f"halo_up_{bi:04d}.csv", dtype={"source_id": str, "brightest_halo_sid": str}, keep_default_na=False, na_values=SAFE_NA_VALUES) for bi, _ in batches]
    out = pd.concat(parts, ignore_index=True)
    # Include any target with missing coords as CLEAN_ISOLATED.
    seen = set(out["source_id"].astype(str))
    miss_rows = [
        {"source_id": str(s), "halo_reason": "CLEAN_ISOLATED", "n_neighbors_30arc": 0,
         "nearest_nbr_arcsec": float("nan"), "brightest_halo_sid": "", "brightest_halo_gmag": float("nan"),
         "bound_wide_sep_au": float("nan"), "bound_wide_dplx_sig": float("nan"),
         "bound_wide_dv_kms": float("nan"), "bound_wide_v_esc_kms": float("nan"),
         "bound_wide_dv_over_vesc": float("nan"), "wide_companion_kinematic_tier": "NONE"}
        for s in df_base["source_id"].astype(str) if s not in seen
    ]
    if miss_rows:
        out = pd.concat([out, pd.DataFrame(miss_rows)], ignore_index=True)
    out.to_csv(HALOS_CSV, index=False, encoding="utf-8")
    n_fl = int((~out["halo_reason"].astype(str).isin(["", "CLEAN", "CLEAN_ISOLATED"])).sum())
    _log(f"[Stage 2] Saved {HALOS_CSV.name}: {len(out):,} rows, halo_flagged={n_fl}")
    return out


def _stage3_allwise_and_vsx(df_base: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    # 3A: AllWISE via TAP_UPLOAD.mytab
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
            "WHERE 1=CONTAINS(POINT('ICRS', w.ra, w.dec), CIRCLE('ICRS', u.ra_u, u.dec_u, 0.0010))"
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
        df_aw.to_csv(ALLWISE_CSV, index=False, encoding="utf-8")
        _log(f"[Stage 3A] Saved {ALLWISE_CSV.name}: {len(df_aw):,} matches")

    # 3B: HEASARC AAVSO VSX via TAP_UPLOAD (batch=800, 2 workers, prioritizing VSX_INDEPENDENT!)
    if VSX_CSV.exists() and VSX_CSV.stat().st_size > 100:
        df_vsx = pd.read_csv(VSX_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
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
                if isinstance(nm_raw, bytes):
                    nm_raw = nm_raw.decode("utf-8", errors="replace")
                if isinstance(vt_raw, bytes):
                    vt_raw = vt_raw.decode("utf-8", errors="replace")
                sid_raw = row[c_sid] if c_sid else ""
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
        meta_v: dict[str, tuple[float, float]] = {}
        for r in df_base.to_dict(orient="records"):
            ra_p, dec_p = propagate_ra_dec(
                to_finite_float(r["ra"]), to_finite_float(r["dec"]),
                to_finite_float(r.get("pmra")), to_finite_float(r.get("pmdec")),
                from_epoch_yr=GAIA_DR4_EPOCH_YEAR, to_epoch_yr=J2000_EPOCH_YEAR,
            )
            if math.isfinite(ra_p) and math.isfinite(dec_p):
                sid = str(r["source_id"]).strip()
                targets_v.append((sid, float(ra_p), float(dec_p)))
                meta_v[sid] = (float(ra_p), float(dec_p))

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
                cands_raw = by_sid.get(sid, [])
                if not cands_raw:
                    continue
                cands = []
                for hr in cands_raw:
                    sep = float(angular_sep_arcsec(ra0, dec0, hr["vsx_ra"], hr["vsx_dec"]))
                    if not (math.isfinite(sep) and sep <= 3.0):
                        continue
                    prov, grp = classify_vsx_vcc(hr["vsx_name"], hr["vsx_type"])
                    cands.append((0 if prov == "VSX_INDEPENDENT" else 1, sep, hr["vsx_name"], hr["vsx_type"], hr["vsx_period_d"], prov, grp))
                if cands:
                    cands.sort(key=lambda x: (x[0], x[1]))
                    _, s_b, nm_b, vt_b, pr_b, prov_b, grp_b = cands[0]
                    out_r.append({
                        "source_id": sid, "vsx_name": nm_b, "vsx_type": vt_b, "vsx_period_d": pr_b,
                        "vsx_sep_arcsec": s_b, "vsx_provenance": prov_b, "vsx_class_group": grp_b,
                    })
            if out_r:
                pd.DataFrame(out_r).to_csv(cp, index=False, encoding="utf-8")
            else:
                cp.write_text("source_id,vsx_name,vsx_type,vsx_period_d,vsx_sep_arcsec,vsx_provenance,vsx_class_group\n", encoding="utf-8")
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
        df_vsx.to_csv(VSX_CSV, index=False, encoding="utf-8")
        _log(f"[Stage 3B] Saved {VSX_CSV.name}: {len(df_vsx):,} matches (indep={(df_vsx['vsx_provenance']=='VSX_INDEPENDENT').sum()})")

    return df_aw, df_vsx


def _parse_ogle_hms_deg(tok: bytes) -> float:
    a, b, c = tok.split(b":")
    sign = -1.0 if a.startswith(b"-") else 1.0
    return sign * (abs(float(a)) + float(b) / 60.0 + float(c) / 3600.0)


def _stage3c_ogle_ocvs(df_base: pd.DataFrame) -> pd.DataFrame:
    """Reproducible PM-propagated (2017.5 -> J2000) post-blind cross-match with OGLE-IV OCVS.

    Cross-matches all 6,224 sources against Soszynski et al. (2026) OGLE-IV Galactic Bulge
    and Disk eclipsing/ellipsoidal binary catalogs (``sep <= 0.5"`` and ``|P_Gaia/P_OGLE - 1| <= 0.02``).
    Strictly post-blind validation / follow-up context — NEVER used by ``classify_c025_row``.
    """
    cols = ["source_id", "ogle_id", "ogle_subtype", "ogle_sep_arcsec", "ogle_period_d", "ogle_region"]
    if OGLE_CSV.exists() and OGLE_CSV.stat().st_size > 100:
        df_og = pd.read_csv(OGLE_CSV, dtype={"source_id": str, "ogle_id": str, "ogle_subtype": str, "ogle_region": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
        _log(f"[Stage 3C] Using cached {OGLE_CSV.name}: {len(df_og):,} matches")
        return df_og

    OGLE_DIR.mkdir(parents=True, exist_ok=True)
    _log("[Stage 3C] Running PM-propagated (2017.5 -> J2000) OGLE-IV OCVS (blg+gd) cross-match...")
    for region in ("blg", "gd"):
        for fn in ("ident.dat", "ecl.dat", "ell.dat"):
            dst = OGLE_DIR / f"{region}_{fn}"
            if dst.exists() and dst.stat().st_size > 1000:
                continue
            url = f"{OGLE_OCVS_BASE}/{region}/ecl/{fn}"
            _log(f"  [Stage 3C] Downloading {url}...")
            resp = requests.get(url, timeout=240)
            resp.raise_for_status()
            if resp.content.startswith(b"<"):
                raise RuntimeError(f"OGLE returned HTML for {url}")
            dst.write_bytes(resp.content)

    ra_g = pd.to_numeric(df_base["ra"], errors="coerce").to_numpy(dtype=np.float64)
    dec_g = pd.to_numeric(df_base["dec"], errors="coerce").to_numpy(dtype=np.float64)
    pmra_g = pd.to_numeric(df_base.get("pmra"), errors="coerce").fillna(0.0).to_numpy(dtype=np.float64)
    pmdec_g = pd.to_numeric(df_base.get("pmdec"), errors="coerce").fillna(0.0).to_numpy(dtype=np.float64)
    per_g = pd.to_numeric(df_base["period"], errors="coerce").to_numpy(dtype=np.float64)
    sids = df_base["source_id"].astype(str).str.strip().to_numpy()

    ra2000, dec2000 = propagate_ra_dec(
        ra_g, dec_g, pmra_g, pmdec_g,
        from_epoch_yr=GAIA_DR4_EPOCH_YEAR, to_epoch_yr=J2000_EPOCH_YEAR,
    )

    def _to_xyz(ra_arr: np.ndarray, dec_arr: np.ndarray) -> np.ndarray:
        a = np.radians(ra_arr)
        b = np.radians(dec_arr)
        return np.column_stack([np.cos(a) * np.cos(b), np.sin(a) * np.cos(b), np.sin(b)])

    q_xyz = _to_xyz(ra2000, dec2000)
    q_ok = np.isfinite(q_xyz).all(axis=1)
    ok_idx = np.flatnonzero(q_ok)
    best: dict[str, dict[str, Any]] = {}

    for region in ("blg", "gd"):
        names: list[bytes] = []
        types: list[bytes] = []
        ras: list[float] = []
        decs: list[float] = []
        with (OGLE_DIR / f"{region}_ident.dat").open("rb") as fh:
            for line in fh:
                parts = line.split()
                if len(parts) < 4:
                    continue
                names.append(parts[0])
                types.append(parts[1])
                ras.append(15.0 * _parse_ogle_hms_deg(parts[2]))
                decs.append(_parse_ogle_hms_deg(parts[3]))
        tr = cKDTree(_to_xyz(np.array(ras, dtype=np.float64), np.array(decs, dtype=np.float64)))
        ix = tr.query_ball_point(q_xyz[q_ok], r=2.0 * math.sin(math.radians(1.0 / 3600.0) / 2.0))
        wanted = {names[j] for ids in ix for j in ids}
        periods: dict[bytes, float] = {}
        for fn in ("ecl.dat", "ell.dat"):
            with (OGLE_DIR / f"{region}_{fn}").open("rb") as fh:
                for line in fh:
                    parts = line.split()
                    if parts and parts[0] in wanted and len(parts) >= 4:
                        try:
                            periods[parts[0]] = float(parts[3])
                        except ValueError:
                            pass
        for k, ids in enumerate(ix):
            if not ids:
                continue
            row_i = int(ok_idx[k])
            sid = str(sids[row_i])
            pg = float(per_g[row_i])
            if not (math.isfinite(pg) and pg > 0.0):
                continue
            for j in ids:
                ds = float(np.linalg.norm(q_xyz[row_i] - tr.data[j]))
                sep = 2.0 * math.degrees(math.asin(min(1.0, ds / 2.0))) * 3600.0
                p_og = periods.get(names[j], float("nan"))
                if sep <= 0.5 and math.isfinite(p_og) and p_og > 0.0 and abs(pg / p_og - 1.0) <= 0.02:
                    prev = best.get(sid)
                    if prev is None or sep < prev["ogle_sep_arcsec"]:
                        best[sid] = {
                            "source_id": sid,
                            "ogle_id": names[j].decode("ascii", errors="replace"),
                            "ogle_subtype": types[j].decode("ascii", errors="replace"),
                            "ogle_sep_arcsec": round(sep, 4),
                            "ogle_period_d": p_og,
                            "ogle_region": region,
                        }

    df_og = pd.DataFrame(list(best.values()), columns=cols) if best else pd.DataFrame(columns=cols)
    df_og.to_csv(OGLE_CSV, index=False, encoding="utf-8")
    _log(f"[Stage 3C] Saved {OGLE_CSV.name}: {len(df_og):,} PM-propagated matches ({df_og['ogle_subtype'].value_counts().to_dict() if len(df_og) else {}})")
    return df_og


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
                # Decode byte strings if any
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
                ra_deg=to_finite_float(r["ra"]),
                dec_deg=to_finite_float(r["dec"]),
                pmra_masyr=to_finite_float(r.get("pmra")),
                pmdec_masyr=to_finite_float(r.get("pmdec")),
                ref_epoch_yr=GAIA_DR4_EPOCH_YEAR,
                max_sep_arcsec=3.0,
            )
            w1_med = to_finite_float(met.get("neo_w1_med"))
            w1_del = to_finite_float(met.get("neo_w1_range"))
            w1_iqr = to_finite_float(met.get("neo_w1_intra_visit_iqr_med"))
            n_vis = int(to_finite_float(met.get("n_neo_visits", 0)) or 0)
            w2_med = float("nan")
            w1w2 = to_finite_float(met.get("neo_w1w2_med"))
            if math.isfinite(w1_med) and math.isfinite(w1w2):
                w2_med = w1_med - w1w2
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
        pd.DataFrame(res_rows).to_csv(cp, index=False, encoding="utf-8")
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
    out.to_csv(NEO_METRICS_CSV, index=False, encoding="utf-8")
    _log(f"[Stage 4] Saved {NEO_METRICS_CSV.name}: {len(out):,} rows, >=6 visits={(out['n_neowise_visits']>=6).sum()}")
    return out


def _stage5_download_ztf(df_base: pd.DataFrame) -> int:
    ZTF_DIR.mkdir(parents=True, exist_ok=True)
    dec_v = pd.to_numeric(df_base["dec"], errors="coerce")
    g_v = pd.to_numeric(df_base["phot_g_mean_mag"], errors="coerce")
    mask = (dec_v > -28.0) & (g_v >= 12.5)
    targets = df_base.loc[mask, ["source_id", "ra", "dec"]].to_dict(orient="records")
    _log(f"[Stage 5/6] ZTF DR download for {len(targets):,} visible (dec > -28, G >= 12.5) stars (8 workers)...")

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
                if resp.status_code == 204 or resp.status_code == 404:
                    out_p.write_text("{}", encoding="utf-8")
                    return sid, True, "empty"
                if resp.status_code in (429, 500, 502, 503, 504):
                    time.sleep(min(45.0, 3.0 * (1.8 ** (att - 1))))
                    continue
                resp.raise_for_status()
                txt = resp.text.strip() or "{}"
                out_p.write_text(txt, encoding="utf-8")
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
        harm = parse_gaia_vcc_harmonics(r)
        ag_est = to_finite_float(r.get("ag_esphs"))
        if not math.isfinite(ag_est):
            ag_est = to_finite_float(r.get("ag_gspphot"))
        if not math.isfinite(ag_est):
            ag_est = to_finite_float(r.get("ag_gspspec"))
        teff_ap = to_finite_float(r.get("teff_esphs"))
        if not math.isfinite(teff_ap):
            teff_ap = to_finite_float(r.get("teff_gspphot"))
        if not math.isfinite(teff_ap):
            teff_ap = to_finite_float(r.get("teff_gspspec"))

        phys = evaluate_vcc_host_and_tidal_physics(
            phot_g=to_finite_float(r.get("phot_g_mean_mag")),
            bp_rp=to_finite_float(r.get("bp_rp")),
            parallax_mas=to_finite_float(r.get("parallax")),
            parallax_error_mas=to_finite_float(r.get("parallax_error")),
            ag_est=ag_est,
            teff_ap=teff_ap,
            radius_flame=to_finite_float(r.get("radius_flame")),
            mass_flame=to_finite_float(r.get("mass_flame")),
            m1_nss=to_finite_float(r.get("nss_m1")),
            period_vcc_d=to_finite_float(r.get("period")),
            q_med=to_finite_float(r.get("mod_min_mass_ratio")),
            q_3sig=to_finite_float(r.get("mod_min_mass_ratio_three_sigma")),
            gaia_a2_g=harm["gaia_a2_g"],
        )
        rvs_c = evaluate_rvs_consistency(
            num_selected_rv=to_finite_float(r.get("num_selected_rv")),
            trimmed_range_rv=to_finite_float(r.get("trimmed_range_rv")),
            range_rv=to_finite_float(r.get("range_rv")),
            std_dev_over_rms_err_rv=to_finite_float(r.get("std_dev_over_rms_err_rv")),
            m1_est_msun=phys["m1_est_msun"],
            q_3sig=to_finite_float(r.get("mod_min_mass_ratio_three_sigma")),
            period_vcc_d=to_finite_float(r.get("period")),
            in_vari_rv_stats=is_true_flag(r.get("in_vari_rv_stats")),
            radial_velocity_error=to_finite_float(r.get("radial_velocity_error")),
            rv_nb_transits=to_finite_float(r.get("rv_nb_transits")),
            rv_renormalised_gof=to_finite_float(r.get("rv_renormalised_gof")),
        )
        nss_e = evaluate_nss_dynamical_orbit(
            nss_dyn_type=str(r.get("nss_dyn_type", "") or ""),
            nss_dyn_period_d=to_finite_float(r.get("nss_dyn_period_d")),
            nss_dyn_ecc=to_finite_float(r.get("nss_dyn_ecc")),
            nss_combination_method=str(r.get("nss_combination_method", "") or ""),
            nss_m1=to_finite_float(r.get("nss_m1")),
            nss_m1_lower=to_finite_float(r.get("nss_m1_lower")),
            nss_m2_lower=to_finite_float(r.get("nss_m2_lower")),
            nss_fluxratio=to_finite_float(r.get("nss_fluxratio")),
            nss_fluxratio_lower=to_finite_float(r.get("nss_fluxratio_lower")),
            nss_fluxratio_upper=to_finite_float(r.get("nss_fluxratio_upper")),
            period_vcc_d=to_finite_float(r.get("period")),
            host_type=phys["host_type"],
            mg0_mag=phys["mg0_mag"],
            teff1_est_k=phys["teff1_est_k"],
            r1_est_rsun=phys["r1_est_rsun"],
        )
        holl23 = is_holl23_spurious_astrometric_scanangle(
            gof=to_finite_float(r.get("nss_dyn_gof")),
            significance=to_finite_float(r.get("nss_dyn_sig")),
            astro_scanangle_red_chi2=to_finite_float(r.get("astro_scanangle_red_chi2")),
            astro_scanangle_sig35=to_finite_float(r.get("astro_scanangle_sig35")),
            phot_g_scanangle_sig24=to_finite_float(r.get("phot_g_scanangle_sig24")),
        )
        rec = dict(r)
        rec["holl23_spurious_flag"] = holl23
        rec.update(harm)
        rec.update(phys)
        rec.update(rvs_c)
        rec.update(nss_e)
        if not bool(r.get("_use_cached_ztf", False)):
            zp = ZTF_DIR / f"{sid}.json"
            df_ztf = load_ztf_curve_any(zp) if zp.exists() else None
            zmet = analyze_ztf_vcc_lightcurve(
                df_ztf,
                ra_g=to_finite_float(r.get("ra")),
                dec_g=to_finite_float(r.get("dec")),
                period_vcc_d=to_finite_float(r.get("period")),
                pmra=to_finite_float(r.get("pmra")),
                pmdec=to_finite_float(r.get("pmdec")),
                is_hmjd_utc=True,
            )
            rec.update(zmet)
        rec.pop("_use_cached_ztf", None)
        out.append(rec)
    return out


_ZTF_METRIC_COLS: tuple[str, ...] = (
    "n_ztf_tot", "n_ztf_g", "n_ztf_r", "ztf_max_oid_offset_mag",
    "ztf_chi2_red", "ztf_chi2_red_trim", "ztf_n_sig_dip_nights",
    "ztf_ls_period_d", "ztf_ls_power", "ztf_ls_band_agree",
    "ztf_period_match", "ztf_p_eval_d", "ztf_period_doubled",
    "ztf_lono_log10_fap", "ztf_is_alias", "ztf_r2_harm",
    "ztf_amp_1", "ztf_amp_2", "ztf_amp_3", "ztf_amp_4",
    "ztf_a1_over_a2", "ztf_a4_over_a2", "ztf_minima_diff_mag",
    "ztf_minima_diff_sig", "ztf_amp_pp_model", "ztf_skewness",
    "ztf_amp_drift_frac", "ztf_phase_drift_cycles", "ztf_amp_g_over_r",
    "bls_narrow_eclipse_flag", "bls_best_period_d", "bls_depth_mag",
    "bls_snr", "bls_n_in", "bls_n_dip_nights", "bls_dur_over_p",
    "ztf_morph_class",
)


def _stage6_cpu_sweep(df_merged: pd.DataFrame) -> pd.DataFrame:
    df_work = df_merged.copy()
    use_cached_ztf = False
    if ZTF_METRICS_CSV.exists() and ZTF_METRICS_CSV.stat().st_size > 1000:
        zdf = pd.read_csv(ZTF_METRICS_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES, low_memory=False)
        zdf["source_id"] = zdf["source_id"].astype(str).str.strip()
        if len(zdf) == len(df_work) and set(zdf["source_id"]) == set(df_work["source_id"].astype(str).str.strip()):
            keep_z = ["source_id"] + [c for c in _ZTF_METRIC_COLS if c in zdf.columns]
            drop_existing = [c for c in keep_z if c != "source_id" and c in df_work.columns]
            if drop_existing:
                df_work = df_work.drop(columns=drop_existing)
            df_work = df_work.merge(zdf[keep_z], on="source_id", how="left")
            df_work["_use_cached_ztf"] = True
            use_cached_ztf = True
            _log(f"[Stage 6/6] Reusing cached {ZTF_METRICS_CSV.name} ({len(zdf):,} rows); recomputing Gaia/RVS/tidal/NSS/Holl23 physics...")
    if not use_cached_ztf:
        _log(f"[Stage 6/6] Running {CPU_WORKERS}-worker CPU sweep over {len(df_work):,} rows...")
    rows = df_work.to_dict(orient="records")
    chunks = [rows[i:i + 250] for i in range(0, len(rows), 250)]
    results: list[dict[str, Any]] = []
    t0 = time.monotonic()
    with ProcessPoolExecutor(max_workers=CPU_WORKERS) as ex:
        futs = [ex.submit(_process_cpu_chunk, ch) for ch in chunks]
        for i, f in enumerate(as_completed(futs), 1):
            results.extend(f.result())
            if i % 5 == 0 or i == len(chunks):
                _log(f"  [Stage 6] {i}/{len(chunks)} chunks done ({time.monotonic()-t0:.1f}s)")
    df_out = pd.DataFrame(results)
    # Preserve exact seed ordering.
    order_map = {str(s): idx for idx, s in enumerate(df_merged["source_id"].astype(str))}
    df_out["_ord"] = df_out["source_id"].astype(str).map(order_map)
    df_out = df_out.sort_values("_ord").drop(columns=["_ord"]).reset_index(drop=True)
    if "dr3_source_id" in df_out.columns:
        df_out = df_out.rename(columns={"dr3_source_id": "matched_dr3_sid"})
    if not use_cached_ztf:
        z_save_cols = ["source_id"] + [c for c in _ZTF_METRIC_COLS if c in df_out.columns]
        df_out[z_save_cols].to_csv(ZTF_METRICS_CSV, index=False, encoding="utf-8")
        _log(f"[Stage 6] Cached {ZTF_METRICS_CSV.name} ({len(df_out):,} rows)")
    df_out.to_csv(PHASE1_CSV, index=False, encoding="utf-8")
    return df_out


def main() -> None:
    t_start = time.monotonic()
    PROC_DIR.mkdir(parents=True, exist_ok=True)
    _log("=== Starting Color #25 (gaiadr4.vari_compact_companion, N=6,224) Phase 1 ===")
    df_base = _stage1_fetch_and_assemble()
    df_halo = _stage2_gaia_dr3_halos(df_base)
    df_aw, df_vsx = _stage3_allwise_and_vsx(df_base)
    df_ogle = _stage3c_ogle_ocvs(df_base)
    df_neo = _stage4_neowise(df_base)
    ztf_err = _stage5_download_ztf(df_base)

    # Merge everything strictly as string IDs.
    df_m = df_base.copy()
    df_m["source_id"] = df_m["source_id"].astype(str).str.strip()
    for d in (df_halo, df_aw, df_vsx, df_ogle, df_neo):
        if len(d) > 0:
            dc = d.copy()
            dc["source_id"] = dc["source_id"].astype(str).str.strip()
            df_m = df_m.merge(dc.drop_duplicates(subset=["source_id"]), on="source_id", how="left")
    if "halo_reason" not in df_m.columns:
        df_m["halo_reason"] = "CLEAN_ISOLATED"
    df_m["halo_reason"] = df_m["halo_reason"].replace("", "CLEAN_ISOLATED").fillna("CLEAN_ISOLATED")
    if "vsx_provenance" not in df_m.columns:
        df_m["vsx_provenance"] = "NOT_IN_VSX"
        df_m["vsx_class_group"] = "NOT_IN_VSX"
    df_m["vsx_provenance"] = df_m["vsx_provenance"].replace("", "NOT_IN_VSX").fillna("NOT_IN_VSX")
    df_m["vsx_class_group"] = df_m["vsx_class_group"].replace("", "NOT_IN_VSX").fillna("NOT_IN_VSX")
    for og_c in ("ogle_id", "ogle_subtype", "ogle_region"):
        if og_c not in df_m.columns:
            df_m[og_c] = ""
        df_m[og_c] = df_m[og_c].fillna("").astype(str).str.strip()

    df_out = _stage6_cpu_sweep(df_m)
    summary = {
        "catalog_id": "c025",
        "seed_table": SEED_TABLE,
        "n_rows": int(len(df_out)),
        "n_unique_source_id": int(df_out["source_id"].nunique()),
        "n_orphans_rescued": int((~df_out["in_gaia_source"].astype(bool)).sum()),
        "n_ztf_visible": int(((pd.to_numeric(df_out["dec"], errors="coerce") > -28.0) & (pd.to_numeric(df_out["phot_g_mean_mag"], errors="coerce") >= 12.5)).sum()),
        "n_ztf_analyzed_ge30": int((pd.to_numeric(df_out["n_ztf_tot"], errors="coerce") >= 30).sum()),
        "ztf_download_errors": int(ztf_err),
        "n_neowise_vetted_ge6": int((pd.to_numeric(df_out["n_neowise_visits"], errors="coerce") >= 6).sum()),
        "n_halo_flagged": int((~df_out["halo_reason"].astype(str).isin(["", "CLEAN", "CLEAN_ISOLATED"])).sum()),
        "n_vsx_independent": int((df_out["vsx_provenance"].astype(str) == "VSX_INDEPENDENT").sum()),
        "n_ogle_matches": int((df_out["ogle_id"].fillna("").astype(str).str.strip() != "").sum()),
        "n_in_nss_eclipsing_binary": int(df_out["in_nss_eclipsing_binary"].astype(bool).sum()),
        "n_in_nss_dynamical": int((df_out["nss_dyn_type"].fillna("").astype(str).str.strip() != "").sum()),
        "n_in_nss_masses": int(df_out["in_nss_masses"].astype(bool).sum()),
        "n_in_vari_eb": int(df_out["in_vari_eb"].astype(bool).sum()),
        "n_roche_lobe_overflow": int(df_out["roche_lobe_overflow"].astype(bool).sum()),
        "n_unphysical_tidal": int(df_out["unphysical_tidal_amplitude"].astype(bool).sum()),
        "n_rvs_flat_refutes": int(df_out["rvs_flat_refutes_compact"].astype(bool).sum()),
        "n_rvs_gaia_source_flat": int((df_out["rvs_flat_source"].astype(str) == "GAIA_SOURCE_FLAT_RV").sum()),
        "n_holl23_spurious": int(df_out["holl23_spurious_flag"].astype(bool).sum()),
        "elapsed_seconds": round(time.monotonic() - t_start, 1),
    }
    PHASE1_JSON.write_text(dumps_strict_json(sanitize_json(summary)), encoding="utf-8")
    _log(f"=== Color #25 Phase 1 COMPLETE in {summary['elapsed_seconds']:.1f}s (ztf_err={ztf_err}) ===")


if __name__ == "__main__":
    main()
