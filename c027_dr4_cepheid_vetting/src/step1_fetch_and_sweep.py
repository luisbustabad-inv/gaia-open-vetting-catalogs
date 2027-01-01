"""Phase 1 (Color #27): Fetch all-sky Gaia DR4 vari_cepheid (N = 19,339) & multi-survey data.

Stages (all checkpointed and resumable):
- Stage 1: ESA Gaia DR4 ``async`` TAP (UTF-8, live ``TAP_SCHEMA.columns`` check,
  exact ``COUNT(*)`` parity, orphan rescue from ``all_source_*``, 29 distinct DR4
  companion tables / 30 extractions incl. BOTH roles of ``nss_resolved_pair``,
  ``nss_two_body_orbit`` separating ``Pulsation`` fits from true binary orbits,
  ``nss_two_body_orbit_supp``, ``nss_multiple_orbits``, ``vari_rrlyrae``,
  ``vari_eclipsing_binary``, ``vari_rotation_modulation``, ``vari_pms_oscillator``,
  ``spurious_signal``, and ``ap_*``).
- Stage 2: IRSA ``gaia_dr3_source`` ``<= 30"`` cones via ``TAP_UPLOAD.mytab``
  (filtered in SQL to ``nb_g <= g0 + 6.0``, matching ``evaluate_cepheid_crowding_and_halo``),
  measuring exact ``<= 2.5"`` Leavitt-law crowding bias ``Delta m_crowd`` and
  ``6"-30"`` bright-star halos.
- Stage 3: IRSA ``allwise_p3as_psd`` (epoch 2010.5) + NASA HEASARC ``aavsovsx``
  (J2000, ``SAFE_NA_VALUES``, post-blind ONLY) + Warsaw **OGLE-IV OCVS** (24 live
  ``ident.dat`` tables across ``lmc``, ``smc``, ``gd``, ``blg``; J2000 PM-propagated
  ``cKDTree`` cross-match ``<= 2.0"``, strictly post-blind ONLY).
- Stage 4: IRSA Gator ``spatial=Upload`` ``neowiser_p1bs_psd`` single-exposure IR
  vetting (``batch=100``, 4 workers, epoch 2018.0, ``W1 < 7.0`` saturation guard).
- Stage 5: SNAD ZTF DR unclipped curve download for all ``dec > -28, G >= 12.5``
  Cepheids (``~4,842`` targets, 8 workers, checkpointed in ``data/raw/ztf/``).
- Stage 6: 24-worker CPU sweep computing host environment, Leavitt Wesenheit PL
  residuals, Holl+23 scan-angle screening, and full ZTF chromatic + ``2x P``
  even/odd eclipse analysis -> ``c027_phase1_raw_metrics.csv``.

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
from scipy.spatial import cKDTree

iers.conf.auto_download = False
iers.conf.auto_max_age = None

SRC_DIR = Path(__file__).resolve().parent
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from dr4_cepheid_math import (
    GAIA_DR3_EPOCH_YEAR,
    GAIA_DR4_EPOCH_YEAR,
    J2000_EPOCH_YEAR,
    NSS_PRIORITY,
    SAFE_NA_VALUES,
    WISE_W1_SAT_GUARD_MAG,
    analyze_ztf_cepheid_lightcurve,
    angular_sep_arcsec,
    classify_host_environment,
    classify_vsx_cepheid,
    compute_neowise_visit_metrics,
    dumps_strict_json,
    evaluate_cepheid_crowding_and_halo,
    evaluate_leavitt_pl_consistency,
    evaluate_spurious_scanangle_cepheid,
    is_true_flag,
    load_ztf_curve_any,
    primary_cepheid_period_d,
    propagate_ra_dec,
    repair_utf8_mojibake,
    sanitize_json,
    to_finite_float,
)

C27_ROOT = Path(__file__).resolve().parents[1]
RAW_DIR = C27_ROOT / "data" / "raw"
ESA_DIR = RAW_DIR / "esa"
HALO_CHUNKS_DIR = RAW_DIR / "halos_chunks"
VSX_CHUNKS_DIR = RAW_DIR / "vsx_chunks"
OGLE_DIR = RAW_DIR / "ogle"
NEO_CHUNKS_DIR = RAW_DIR / "neowise_chunks"
ZTF_DIR = RAW_DIR / "ztf"
PROC_DIR = C27_ROOT / "data" / "processed"

ESA_ASYNC_URL = "https://gea.esac.esa.int/tap-server/tap/async"
IRSA_TAP_URL = "https://irsa.ipac.caltech.edu/TAP/sync"
HEASARC_TAP_URL = "https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync"
SNAD_ZTF_URL = "https://db.ztf.snad.space/api/v3/data/latest/circle/full/json"
OGLE_BASE_URL = "https://www.astrouw.edu.pl/ogle/ogle4/OCVS"

PROGRESS_LOG = PROC_DIR / "sweep_progress.log"
SEED_CSV = ESA_DIR / "vari_cepheid.csv"
STAGE1_CSV = RAW_DIR / "c027_stage1_rows_base_v2.csv"
HALOS_CSV = RAW_DIR / "gaia_dr3_halos_c027_v2.csv"
ALLWISE_CSV = RAW_DIR / "allwise_matches_c027.csv"
VSX_CSV = RAW_DIR / "vsx_matches_c027.csv"
OGLE_CSV = RAW_DIR / "ogle4_matches_c027.csv"
NEO_METRICS_CSV = RAW_DIR / "neowise_metrics_c027.csv"
ZTF_METRICS_CSV = RAW_DIR / "ztf_metrics_c027.csv"
PHASE1_CSV = PROC_DIR / "c027_phase1_raw_metrics.csv"
PHASE1_JSON = PROC_DIR / "phase1_summary.json"

SEED_TABLE = "gaiadr4.vari_cepheid"
UNWISE_EPOCH_YR = 2010.5
CPU_WORKERS = min(24, max(4, (os.cpu_count() or 8) - 2))
ZTF_DL_WORKERS = 8

SEED_COLS: list[str] = [
    "source_id", "solution_id",
    "type_best_classification", "mode_best_classification",
    "type2_best_sub_classification", "multi_mode_best_classification",
    "pf", "pf_error", "p1_o", "p1_o_error", "p2_o", "p2_o_error",
    "fund_freq1", "fund_freq2",
    "int_average_g", "int_average_g_error", "int_average_bp", "int_average_rp",
    "peak_to_peak_g", "peak_to_peak_bp", "peak_to_peak_rp", "peak_to_peak_rv",
    "r21_g", "r21_g_error", "phi21_g", "phi21_g_error", "r31_g", "phi31_g", "phi_rise",
    "num_clean_epochs_g", "num_clean_epochs_bp", "num_clean_epochs_rp", "num_clean_epochs_rv",
    "lc_quality_flag_g", "rv_quality_flag", "uniformity_index_g",
    "g_absorption", "metallicity",
    "source_orbital_period", "source_orbital_period_error", "orbit_eccentricity", "orbit_k",
]

COMPANION_SPECS: list[tuple[str, str, list[str], str, list[str] | None]] = [
    ("gaia_source", "gaiadr4.gaia_source",
     ["source_id", "ref_epoch", "ra", "dec", "l", "b", "parallax", "parallax_error",
      "pmra", "pmra_error", "pmdec", "pmdec_error", "pm",
      "phot_g_mean_mag", "phot_g_mean_flux", "phot_bp_mean_mag", "phot_rp_mean_mag", "bp_rp",
      "ruwe", "radial_velocity", "radial_velocity_error", "rv_nb_transits",
      "astrometric_excess_noise", "blended", "fraction_double_lined", "ag",
      "ipd_frac_multi_peak", "ipd_frac_odd_win",
      "ipd_gof_harmonic_amplitude", "ipd_gof_harmonic_phase",
      "phot_variable_flag", "phot_variable_best_class", "phot_variable_score"],
     "source_id", ["source_id"]),
    ("nss_two_body_orbit", "gaiadr4.nss_two_body_orbit",
     ["source_id", "solution_id", "solution_type", "period", "period_error", "eccentricity",
      "inclination", "semi_amplitude_primary", "semi_major_axis", "gof", "significance"],
     "source_id", None),
    ("nss_two_body_orbit_supp", "gaiadr4.nss_two_body_orbit_supp",
     ["source_id", "solution_id", "solution_type", "period", "period_error", "eccentricity", "significance"],
     "source_id", None),
    ("nss_multiple_orbits", "gaiadr4.nss_multiple_orbits",
     ["source_id", "solution_id", "solution_type", "period", "period2", "eccentricity", "eccentricity2", "significance"],
     "source_id", None),
    ("nss_masses", "gaiadr4.nss_masses",
     ["source_id", "solution_id", "combination_method", "m1", "m1_lower", "m2", "m2_lower",
      "fluxratio", "fluxratio_lower", "m1_ref", "flag"],
     "source_id", None),
    ("nss_masses_supp", "gaiadr4.nss_masses_supp",
     ["source_id", "solution_id", "combination_method", "m1", "m1_lower", "m2", "m2_lower",
      "fluxratio", "fluxratio_lower", "m1_ref", "flag"],
     "source_id", None),
    ("nss_acceleration_astro", "gaiadr4.nss_acceleration_astro",
     ["source_id", "solution_type", "gof", "significance"],
     "source_id", ["source_id"]),
    ("nss_non_linear_spectro", "gaiadr4.nss_non_linear_spectro",
     ["source_id", "solution_type", "gof", "efficiency"],
     "source_id", ["source_id"]),
    ("nss_vim_fl", "gaiadr4.nss_vim_fl",
     ["source_id", "solution_type", "significance", "tuwe"],
     "source_id", ["source_id"]),
    ("nss_multiplicity", "gaiadr4.nss_multiplicity",
     ["source_id", "number_of_pairs"],
     "source_id", ["source_id"]),
    ("nss_resolved_pair_pri", "gaiadr4.nss_resolved_pair",
     ["source_id", "source_id_secondary", "solution_type", "separation", "separation_au",
      "position_angle", "physical_flags", "pmra_diff", "pmdec_diff"],
     "source_id", None),
    ("nss_resolved_pair_sec", "gaiadr4.nss_resolved_pair",
     ["source_id", "source_id_secondary", "solution_type", "separation", "separation_au",
      "position_angle", "physical_flags", "pmra_diff", "pmdec_diff"],
     "source_id_secondary", None),
    ("vari_rrlyrae", "gaiadr4.vari_rrlyrae",
     ["source_id", "pf", "p1_o", "best_classification", "peak_to_peak_g"],
     "source_id", ["source_id"]),
    ("vari_eclipsing_binary", "gaiadr4.vari_eclipsing_binary",
     ["source_id", "frequency", "model_type", "global_ranking"],
     "source_id", ["source_id"]),
    ("vari_long_period_variable", "gaiadr4.vari_long_period_variable",
     ["source_id", "model_phot_frequency", "model_g_amplitude"],
     "source_id", ["source_id"]),
    ("vari_yso", "gaiadr4.vari_yso",
     ["source_id", "amplitude_g"],
     "source_id", ["source_id"]),
    ("vari_compact_companion", "gaiadr4.vari_compact_companion",
     ["source_id", "period", "mod_min_mass_ratio"],
     "source_id", ["source_id"]),
    ("vari_rotation_modulation", "gaiadr4.vari_rotation_modulation",
     ["source_id"],
     "source_id", ["source_id"]),
    ("vari_pms_oscillator", "gaiadr4.vari_pms_oscillator",
     ["source_id"],
     "source_id", ["source_id"]),
    ("vari_short_timescale", "gaiadr4.vari_short_timescale",
     ["source_id", "frequency", "amplitude_estimate"],
     "source_id", ["source_id"]),
    ("vari_agn", "gaiadr4.vari_agn",
     ["source_id", "fractional_variability_g"],
     "source_id", ["source_id"]),
    ("qso_candidates", "gaiadr4.qso_candidates",
     ["source_id", "classlabel_dsc", "classprob_dsc_combmod_quasar", "redshift_qsoc"],
     "source_id", ["source_id"]),
    ("vari_classifier_result", "gaiadr4.vari_classifier_result",
     ["source_id", "classifier_name", "classifier_best_class_name", "classifier_best_class_prob",
      "prob_cep", "prob_rr", "prob_ecl", "prob_lpv"],
     "source_id", None),
    ("vari_rad_vel_statistics", "gaiadr4.vari_rad_vel_statistics",
     ["source_id", "num_selected_rv", "range_rv", "trimmed_range_rv", "std_dev_rv", "median_rv"],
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
     ["source_id", "teff_esphs", "ag_esphs"],
     "source_id", ["source_id"]),
    ("ap_rvs", "gaiadr4.ap_rvs",
     ["source_id", "teff_gspspec", "logg_gspspec", "mh_gspspec"],
     "source_id", ["source_id"]),
    ("ap_emission", "gaiadr4.ap_emission",
     ["source_id", "classlabel_espels"],
     "source_id", ["source_id"]),
    ("dr3_neighbourhood", "gaiadr4.dr3_neighbourhood",
     ["source_id", "dr3_source_id", "angular_distance", "magnitude_difference"],
     "source_id", None),
]

# 24 live Warsaw OGLE-IV OCVS ident.dat tables (strictly post-blind ONLY).
# Priority order: Cepheid classes > RR Lyr > ECL > DSCT > LPV.
OGLE_TABLES: list[tuple[str, str, str, int]] = [
    ("lmc", "cep", "CEP", 0), ("smc", "cep", "CEP", 0), ("gd", "cep", "CEP", 0), ("blg", "cep", "CEP", 0),
    ("lmc", "t2cep", "T2CEP", 1), ("smc", "t2cep", "T2CEP", 1), ("gd", "t2cep", "T2CEP", 1), ("blg", "t2cep", "T2CEP", 1),
    ("lmc", "acep", "ACEP", 2), ("smc", "acep", "ACEP", 2),
    ("lmc", "rrlyr", "RRLYR", 3), ("smc", "rrlyr", "RRLYR", 3), ("gd", "rrlyr", "RRLYR", 3), ("blg", "rrlyr", "RRLYR", 3),
    ("lmc", "ecl", "ECL", 4), ("smc", "ecl", "ECL", 4), ("gd", "ecl", "ECL", 4), ("blg", "ecl", "ECL", 4),
    ("lmc", "dsct", "DSCT", 5), ("smc", "dsct", "DSCT", 5), ("gd", "dsct", "DSCT", 5), ("blg", "dsct", "DSCT", 5),
    ("gd", "lpv", "LPV", 6), ("blg", "lpv", "LPV", 6),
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
                    "MAXREC": "500000", "PHASE": "RUN", "QUERY": query,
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
    tables = sorted({SEED_TABLE, "gaiadr4.all_source_astrometry", "gaiadr4.all_source_photometry"} | {spec[1] for spec in COMPANION_SPECS})
    in_list = ",".join(f"'{t}'" for t in tables)
    txt = _run_esa_async_utf8(
        f"SELECT table_name, column_name FROM TAP_SCHEMA.columns WHERE table_name IN ({in_list})",
        "c027_tap_schema",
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
    str_cols = [c for c in ("source_id", "dr3_source_id", "solution_id", "source_id_secondary") if c in desired_cols]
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


def _stage1_esa_dr4() -> pd.DataFrame:
    ESA_DIR.mkdir(parents=True, exist_ok=True)
    if STAGE1_CSV.exists() and STAGE1_CSV.stat().st_size > 1000:
        df_base = pd.read_csv(
            STAGE1_CSV,
            dtype={"source_id": str, "matched_dr3_sid": str, "solution_id": str, "nss_rp_partner_sid": str},
            keep_default_na=False, na_values=SAFE_NA_VALUES, low_memory=False,
        )
        if len(df_base) == 19339:
            _log(f"[Stage 1] Using cached {STAGE1_CSV.name}: {len(df_base):,} rows")
            return df_base

    _log("[Stage 1/6] Fetching Gaia DR4 vari_cepheid (N = 19,339) & 29 distinct DR4 companion tables (30 extractions) via ESA async TAP...")
    col_map = _get_esa_schema_cols()

    if SEED_CSV.exists() and SEED_CSV.stat().st_size > 1000:
        df_seed = pd.read_csv(SEED_CSV, dtype={"source_id": str, "solution_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES, low_memory=False)
        _log(f"  [Stage 1 cache] seed {SEED_TABLE}: {len(df_seed):,} rows")
    else:
        avail_s = col_map.get(SEED_TABLE.lower(), set())
        miss_s = [c for c in SEED_COLS if c.lower() not in avail_s]
        if miss_s:
            raise ValueError(f"Seed columns missing in {SEED_TABLE}: {miss_s}")
        exp_seed = _run_esa_count(f"SELECT COUNT(*) AS n FROM {SEED_TABLE}", "seed")
        if exp_seed != 19339:
            raise RuntimeError(f"Unexpected COUNT(*) for {SEED_TABLE}: {exp_seed} != 19339")
        txt = _run_esa_async_utf8(f"SELECT {', '.join(SEED_COLS)} FROM {SEED_TABLE}", "vari_cepheid")
        df_seed = pd.read_csv(io.StringIO(txt), dtype={"source_id": str, "solution_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES, low_memory=False)
        if len(df_seed) != exp_seed:
            raise RuntimeError(f"Seed parity mismatch: {len(df_seed)} != {exp_seed}")
        df_seed.to_csv(SEED_CSV, index=False, encoding="utf-8", lineterminator="\n")
        _log(f"  [Stage 1] seed {SEED_TABLE}: {len(df_seed):,} rows (COUNT(*)={exp_seed:,} parity OK)")

    comps: dict[str, pd.DataFrame] = {}
    for key, tname, dcols, jcol, ddup in COMPANION_SPECS:
        comps[key] = _fetch_companion(key, tname, dcols, jcol, col_map, ddup)

    df = df_seed.copy()
    df["source_id"] = df["source_id"].astype(str).str.strip()
    df = df.drop_duplicates("source_id", keep="first").reset_index(drop=True)

    # Attach gaia_source + rescue any in_gaia_source=False orphans from all_source_*.
    gs = comps["gaia_source"].copy()
    gs["source_id"] = gs["source_id"].astype(str).str.strip()
    gs_set = set(gs["source_id"])
    df["in_gaia_source"] = df["source_id"].isin(gs_set)
    gs_keep = [c for c in gs.columns if c != "source_id"]
    m_gs = df[["source_id"]].merge(gs[["source_id"] + gs_keep].drop_duplicates("source_id"), on="source_id", how="left")
    for c in gs_keep:
        df[c] = m_gs[c].values

    orphan_sids = df.loc[~df["in_gaia_source"], "source_id"].tolist()
    if orphan_sids:
        _log(f"  [Stage 1] Rescuing {len(orphan_sids)} in_gaia_source=False orphans via all_source_astrometry/photometry...")
        in_orph = ",".join(orphan_sids)
        oa_txt = _run_esa_async_utf8(
            f"SELECT source_id, ra, dec, l, b, parallax, parallax_error, pmra, pmra_error, pmdec, pmdec_error, ruwe "
            f"FROM gaiadr4.all_source_astrometry WHERE source_id IN ({in_orph})", "orphan_astro"
        )
        op_txt = _run_esa_async_utf8(
            f"SELECT source_id, phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, bp_rp "
            f"FROM gaiadr4.all_source_photometry WHERE source_id IN ({in_orph})", "orphan_phot"
        )
        oa = pd.read_csv(io.StringIO(oa_txt), dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES).set_index("source_id")
        op = pd.read_csv(io.StringIO(op_txt), dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES).set_index("source_id")
        for sid in orphan_sids:
            idx = df.index[df["source_id"] == sid]
            if sid in oa.index:
                for c in oa.columns:
                    if c in df.columns:
                        df.loc[idx, c] = oa.loc[sid, c]
            if sid in op.index:
                for c in op.columns:
                    if c in df.columns:
                        df.loc[idx, c] = op.loc[sid, c]

    # Attach dr3_neighbourhood -> matched_dr3_sid.
    # Note: gaiadr4.dr3_neighbourhood.angular_distance is stored in milliarcseconds (mas) -> divide by 1000.0!
    dr3n = comps["dr3_neighbourhood"].copy()
    if len(dr3n) > 0:
        dr3n["source_id"] = dr3n["source_id"].astype(str).str.strip()
        dr3n["ang_num"] = pd.to_numeric(dr3n["angular_distance"], errors="coerce").fillna(1e9)
        dr3n = dr3n.sort_values(["source_id", "ang_num", "dr3_source_id"]).drop_duplicates("source_id", keep="first")
        dr3n = dr3n.rename(columns={"dr3_source_id": "matched_dr3_sid", "angular_distance": "dr3_match_sep_arcsec", "magnitude_difference": "dr3_match_dmag"})
        m_d3 = df[["source_id"]].merge(dr3n[["source_id", "matched_dr3_sid", "dr3_match_sep_arcsec", "dr3_match_dmag"]], on="source_id", how="left")
        df["matched_dr3_sid"] = m_d3["matched_dr3_sid"].fillna("").astype(str).str.strip()
        df["dr3_match_sep_arcsec"] = pd.to_numeric(m_d3["dr3_match_sep_arcsec"], errors="coerce").values / 1000.0
        df["dr3_match_dmag"] = m_d3["dr3_match_dmag"].values
    else:
        df["matched_dr3_sid"] = ""
        df["dr3_match_sep_arcsec"] = float("nan")
        df["dr3_match_dmag"] = float("nan")

    # Attach nss_two_body_orbit (prioritizing true binary orbits BEFORE Pulsation; explicit EB flag).
    nss2 = comps["nss_two_body_orbit"].copy()
    if len(nss2) > 0:
        nss2["source_id"] = nss2["source_id"].astype(str).str.strip()
        prio_map = {t: i for i, t in enumerate(NSS_PRIORITY)}
        df["in_nss_two_body_orbit"] = df["source_id"].isin(set(nss2["source_id"]))
        eb_sids = set(nss2.loc[nss2["solution_type"].astype(str).str.strip() == "EclipsingBinary", "source_id"])
        df["in_nss_eclipsing_binary"] = df["source_id"].isin(eb_sids)
        nss2["_prio"] = nss2["solution_type"].astype(str).str.strip().map(lambda x: prio_map.get(x, 99))
        nss2_best = nss2.sort_values(["source_id", "_prio", "solution_id"]).drop_duplicates("source_id", keep="first")
        rm = {
            "solution_type": "nss_orb_solution_type", "period": "nss_orb_period_d",
            "period_error": "nss_orb_period_err_d", "eccentricity": "nss_orb_ecc",
            "inclination": "nss_orb_incl_deg", "semi_amplitude_primary": "nss_orb_k1_kms",
            "semi_major_axis": "nss_orb_a_mas", "gof": "nss_orb_gof", "significance": "nss_orb_sig",
        }
        m2 = df[["source_id"]].merge(nss2_best[["source_id"] + list(rm.keys())].rename(columns=rm), on="source_id", how="left")
        for dst in rm.values():
            df[dst] = m2[dst].values
    else:
        df["in_nss_two_body_orbit"] = False
        df["in_nss_eclipsing_binary"] = False
        for dst in ("nss_orb_solution_type", "nss_orb_period_d", "nss_orb_period_err_d", "nss_orb_ecc",
                    "nss_orb_incl_deg", "nss_orb_k1_kms", "nss_orb_a_mas", "nss_orb_gof", "nss_orb_sig"):
            df[dst] = "" if dst == "nss_orb_solution_type" else float("nan")

    # Attach nss_two_body_orbit_supp (auxiliary astrometric supplementary orbits, kept outside blind B1-B5).
    nss2s = comps["nss_two_body_orbit_supp"].copy()
    if len(nss2s) > 0:
        nss2s["source_id"] = nss2s["source_id"].astype(str).str.strip()
        df["in_nss_two_body_orbit_supp"] = df["source_id"].isin(set(nss2s["source_id"]))
        prio_map_s = {t: i for i, t in enumerate(NSS_PRIORITY)}
        nss2s["_prio"] = nss2s["solution_type"].astype(str).str.strip().map(lambda x: prio_map_s.get(x, 99))
        nss2s_b = nss2s.sort_values(["source_id", "_prio", "solution_id"]).drop_duplicates("source_id", keep="first")
        rms = {"solution_type": "nss_orb_supp_type", "period": "nss_orb_supp_period_d", "period_error": "nss_orb_supp_period_err_d", "significance": "nss_orb_supp_sig"}
        ms = df[["source_id"]].merge(nss2s_b[["source_id"] + list(rms.keys())].rename(columns=rms), on="source_id", how="left")
        for dst in rms.values():
            df[dst] = ms[dst].values
    else:
        df["in_nss_two_body_orbit_supp"] = False
        df["nss_orb_supp_type"] = ""
        df["nss_orb_supp_period_d"] = df["nss_orb_supp_period_err_d"] = df["nss_orb_supp_sig"] = float("nan")

    # Attach nss_multiple_orbits (PulsationSB1 / PulsationTrendSB1; kept outside blind B1-B5, surfaced for follow-up).
    nssm = comps["nss_multiple_orbits"].copy()
    if len(nssm) > 0:
        nssm["source_id"] = nssm["source_id"].astype(str).str.strip()
        df["in_nss_multiple_orbits"] = df["source_id"].isin(set(nssm["source_id"]))
        nssm["_sig"] = pd.to_numeric(nssm["significance"], errors="coerce").fillna(-1.0)
        nssm_b = nssm.sort_values(["source_id", "_sig"], ascending=[True, False]).drop_duplicates("source_id", keep="first")
        rmm = {"solution_type": "nss_mult_solution_type", "period": "nss_mult_period_d", "period2": "nss_mult_period2_d", "significance": "nss_mult_sig"}
        mm = df[["source_id"]].merge(nssm_b[["source_id"] + list(rmm.keys())].rename(columns=rmm), on="source_id", how="left")
        for dst in rmm.values():
            df[dst] = mm[dst].values
    else:
        df["in_nss_multiple_orbits"] = False
        df["nss_mult_solution_type"] = ""
        df["nss_mult_period_d"] = df["nss_mult_period2_d"] = df["nss_mult_sig"] = float("nan")

    # Attach nss_masses + supp (max m2_lower per source).
    nm = pd.concat([comps["nss_masses"], comps["nss_masses_supp"]], ignore_index=True)
    df["in_nss_masses"] = df["source_id"].isin(set(nm["source_id"].astype(str).str.strip())) if len(nm) > 0 else False
    if len(nm) > 0:
        nm["source_id"] = nm["source_id"].astype(str).str.strip()
        nm["_m2l"] = pd.to_numeric(nm["m2_lower"], errors="coerce").fillna(-1.0)
        nm_b = nm.sort_values(["source_id", "_m2l"], ascending=[True, False]).drop_duplicates("source_id", keep="first")
        rm_nm = {"combination_method": "nss_combination_method", "m1": "nss_m1", "m2_lower": "nss_m2_lower", "fluxratio": "nss_fluxratio"}
        mnm = df[["source_id"]].merge(nm_b[["source_id"] + list(rm_nm.keys())].rename(columns=rm_nm), on="source_id", how="left")
        for dst in rm_nm.values():
            df[dst] = mnm[dst].values
    else:
        df["nss_combination_method"] = ""
        df["nss_m1"] = df["nss_m2_lower"] = df["nss_fluxratio"] = float("nan")

    # Attach nss_resolved_pair (BOTH primary & secondary roles, fillna(1e9), mas -> arcsec).
    rp_frames = []
    if len(comps["nss_resolved_pair_pri"]) > 0:
        t = comps["nss_resolved_pair_pri"].copy()
        t["cep_sid"] = t["source_id"].astype(str).str.strip()
        t["nss_rp_partner_sid"] = t["source_id_secondary"].astype(str).str.strip()
        t["nss_rp_role"] = "PRIMARY"
        rp_frames.append(t)
    if len(comps["nss_resolved_pair_sec"]) > 0:
        t = comps["nss_resolved_pair_sec"].copy()
        t["cep_sid"] = t["source_id_secondary"].astype(str).str.strip()
        t["nss_rp_partner_sid"] = t["source_id"].astype(str).str.strip()
        t["nss_rp_role"] = "SECONDARY"
        rp_frames.append(t)
    if rp_frames:
        rp_all = pd.concat(rp_frames, ignore_index=True)
        rp_all["sep_n"] = pd.to_numeric(rp_all["separation"], errors="coerce").fillna(1e9)
        rp_best = rp_all.sort_values(["cep_sid", "sep_n", "nss_rp_partner_sid"]).drop_duplicates("cep_sid", keep="first")
        df["in_nss_resolved_pair"] = df["source_id"].isin(set(rp_best["cep_sid"]))
        rp_rm = {
            "nss_rp_role": "nss_rp_role", "nss_rp_partner_sid": "nss_rp_partner_sid",
            "solution_type": "nss_rp_solution_type", "separation": "nss_rp_sep_arcsec",
            "separation_au": "nss_rp_sep_au", "position_angle": "nss_rp_pa_deg",
            "physical_flags": "nss_rp_physical_flag", "pmra_diff": "nss_rp_pmra_diff", "pmdec_diff": "nss_rp_pmdec_diff",
        }
        m_rp = df[["source_id"]].merge(rp_best[["cep_sid"] + list(rp_rm.keys())].rename(columns={"cep_sid": "source_id", **rp_rm}), on="source_id", how="left")
        for dst in rp_rm.values():
            df[dst] = m_rp[dst].values
        df["nss_rp_sep_arcsec"] = pd.to_numeric(df["nss_rp_sep_arcsec"], errors="coerce") / 1000.0
    else:
        df["in_nss_resolved_pair"] = False

    # Deterministic dedup of vari_classifier_result.
    vc = comps["vari_classifier_result"].copy()
    if len(vc) > 0:
        vc["source_id"] = vc["source_id"].astype(str).str.strip()
        vc["_nt5"] = vc["classifier_name"].astype(str).str.contains("nTransits:5", case=False, na=False).map(lambda b: 0 if b else 1)
        vc["_prob"] = pd.to_numeric(vc["classifier_best_class_prob"], errors="coerce").fillna(-1.0)
        vc_b = vc.sort_values(["source_id", "_nt5", "_prob"], ascending=[True, True, False]).drop_duplicates("source_id", keep="first")
        vc_rm = {
            "classifier_best_class_name": "vari_clf_best_class",
            "classifier_best_class_prob": "vari_clf_best_prob",
            "prob_cep": "vari_clf_prob_cep", "prob_rr": "vari_clf_prob_rr",
            "prob_ecl": "vari_clf_prob_ecl", "prob_lpv": "vari_clf_prob_lpv",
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
        tc = t.copy()
        tc["source_id"] = tc["source_id"].astype(str).str.strip()
        tc = tc.drop_duplicates("source_id", keep="first")
        df[flag_col] = df["source_id"].isin(set(tc["source_id"]))
        if rename_map:
            m = df[["source_id"]].merge(tc[["source_id"] + list(rename_map.keys())].rename(columns=rename_map), on="source_id", how="left")
            for dst in rename_map.values():
                df[dst] = m[dst].values

    _attach("nss_acceleration_astro", "in_nss_acceleration_astro", {"solution_type": "nss_accel_type", "significance": "nss_accel_sig"})
    _attach("nss_non_linear_spectro", "in_nss_non_linear_spectro", {"solution_type": "nss_nls_type"})
    _attach("nss_vim_fl", "in_nss_vim_fl", {"solution_type": "nss_vim_type", "significance": "nss_vim_sig"})
    _attach("nss_multiplicity", "in_nss_multiplicity", {"number_of_pairs": "nss_mult_n_pairs"})
    _attach("vari_rrlyrae", "in_vari_rrlyrae", {"pf": "vari_rr_pf", "p1_o": "vari_rr_p1o", "best_classification": "vari_rr_class"})
    _attach("vari_eclipsing_binary", "in_vari_eb", {"frequency": "vari_eb_freq", "model_type": "vari_eb_model_type", "global_ranking": "vari_eb_rank"})
    _attach("vari_long_period_variable", "in_vari_lpv", {"model_phot_frequency": "vari_lpv_freq", "model_g_amplitude": "vari_lpv_amp"})
    _attach("vari_yso", "in_vari_yso", {"amplitude_g": "vari_yso_amp_g"})
    _attach("vari_compact_companion", "in_vari_compact_companion", {"period": "vcc_period_d"})
    _attach("vari_rotation_modulation", "in_vari_rotation_modulation", {})
    _attach("vari_pms_oscillator", "in_vari_pms_oscillator", {})
    _attach("vari_short_timescale", "in_vari_short_timescale", {"frequency": "vari_st_freq", "amplitude_estimate": "vari_st_amp"})
    _attach("vari_agn", "in_vari_agn", {"fractional_variability_g": "vari_agn_fvar_g"})
    _attach("qso_candidates", "in_qso_candidates", {"classlabel_dsc": "qso_classlabel_dsc", "classprob_dsc_combmod_quasar": "qso_classprob_quasar", "redshift_qsoc": "qso_redshift"})
    _attach("vari_rad_vel_statistics", "in_vari_rv_stats", {"num_selected_rv": "num_selected_rv", "trimmed_range_rv": "trimmed_range_rv", "std_dev_rv": "std_dev_rv", "median_rv": "median_rv"})
    _attach("spurious_signal", "in_spurious_signal", {"astro_scanangle_red_chi2": "astro_scanangle_red_chi2", "astro_scanangle_sig35": "astro_scanangle_sig35", "phot_g_scanangle_red_chi2": "phot_g_scanangle_red_chi2", "phot_g_scanangle_sig24": "phot_g_scanangle_sig24", "phot_g_corr_ipd": "phot_g_corr_ipd"})
    _attach("ap_xp", "in_ap_xp", {"teff_gspphot": "teff_gspphot", "ag_gspphot": "ag_gspphot", "mh_gspphot": "mh_gspphot", "radius_flame": "radius_flame", "mass_flame": "mass_flame", "lum_flame": "lum_flame", "distance_gspphot": "distance_gspphot"})
    _attach("ap_hot", "in_ap_hot", {"teff_esphs": "teff_esphs", "ag_esphs": "ag_esphs"})
    _attach("ap_rvs", "in_ap_rvs", {"teff_gspspec": "teff_gspspec", "mh_gspspec": "mh_gspspec"})
    _attach("ap_emission", "in_ap_emission", {"classlabel_espels": "classlabel_espels"})

    df.to_csv(STAGE1_CSV, index=False, encoding="utf-8", lineterminator="\n")
    _log(
        f"[Stage 1] Saved {STAGE1_CSV.name}: {len(df):,} rows (orphans={len(orphan_sids)}), "
        f"in_nss2b={int(df['in_nss_two_body_orbit'].sum())}, in_nss_eb={int(df['in_nss_eclipsing_binary'].sum())}, "
        f"in_rrl={int(df['in_vari_rrlyrae'].sum())}, in_accel={int(df['in_nss_acceleration_astro'].sum())}, "
        f"in_vim={int(df['in_nss_vim_fl'].sum())}"
    )
    return df


def _irsa_tap_upload_with_split(
    chunk: list[tuple],
    adql: str,
    *,
    has_g_col: bool = False,
    maxrec: int = 500_000,
    split_threshold: int = 450_000,
    label: str = "irsa",
    timeout_s: int = 240,
) -> pd.DataFrame:
    if not chunk:
        return pd.DataFrame(columns=["sid_str"])
    cols_d: dict[str, Any] = {
        "sid_str": np.array([c[0] for c in chunk], dtype="S24"),
        "ra_u": np.array([c[1] for c in chunk], dtype=np.float64),
        "dec_u": np.array([c[2] for c in chunk], dtype=np.float64),
    }
    if has_g_col:
        cols_d["g_u"] = np.array([c[3] for c in chunk], dtype=np.float64)
    tab = Table(cols_d)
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
                _irsa_tap_upload_with_split(chunk[:mid], adql, has_g_col=has_g_col, maxrec=maxrec, split_threshold=split_threshold, label=f"{label}_L", timeout_s=timeout_s),
                _irsa_tap_upload_with_split(chunk[mid:], adql, has_g_col=has_g_col, maxrec=maxrec, split_threshold=split_threshold, label=f"{label}_R", timeout_s=timeout_s),
            ], ignore_index=True)
        raise RuntimeError(f"[{label}] IRSA failed irreducibly: {last_exc}")
    df = pd.read_csv(io.StringIO(csv_txt), dtype={"sid_str": str, "nb_sid": str}, keep_default_na=False, na_values=SAFE_NA_VALUES, low_memory=False)
    df["sid_str"] = df["sid_str"].astype(str).str.strip()
    if len(df) >= split_threshold and len(chunk) > 1:
        mid = len(chunk) // 2
        _log(f"  [{label}] len={len(df):,} >= {split_threshold:,}; splitting {len(chunk)} -> {mid}+{len(chunk)-mid}")
        return pd.concat([
            _irsa_tap_upload_with_split(chunk[:mid], adql, has_g_col=has_g_col, maxrec=maxrec, split_threshold=split_threshold, label=label, timeout_s=timeout_s),
            _irsa_tap_upload_with_split(chunk[mid:], adql, has_g_col=has_g_col, maxrec=maxrec, split_threshold=split_threshold, label=label, timeout_s=timeout_s),
        ], ignore_index=True)
    return df


def _stage2_gaia_dr3_halos(df_base: pd.DataFrame) -> pd.DataFrame:
    if HALOS_CSV.exists() and HALOS_CSV.stat().st_size > 1000:
        out = pd.read_csv(HALOS_CSV, dtype={"source_id": str, "brightest_halo_sid": str, "nearest_nb_sid": str}, keep_default_na=False, na_values=SAFE_NA_VALUES, low_memory=False)
        if len(out) == len(df_base):
            _log(f"[Stage 2] Using cached {HALOS_CSV.name}: {len(out):,} rows")
            return out

    HALO_CHUNKS_DIR.mkdir(parents=True, exist_ok=True)
    _log("[Stage 2/6] Querying IRSA gaia_dr3_source <= 30\" cones (nb_g <= g0+6.0, batch=250, 2 workers)...")
    meta: dict[str, dict[str, Any]] = {}
    targets: list[tuple[str, float, float, float]] = []
    for r in df_base.to_dict(orient="records"):
        sid = str(r["source_id"]).strip()
        r16, d16 = propagate_ra_dec(
            to_finite_float(r["ra"]), to_finite_float(r["dec"]),
            to_finite_float(r.get("pmra")), to_finite_float(r.get("pmdec")),
            from_epoch_yr=GAIA_DR4_EPOCH_YEAR, to_epoch_yr=GAIA_DR3_EPOCH_YEAR,
        )
        g_val = to_finite_float(r.get("phot_g_mean_mag"))
        if not math.isfinite(g_val):
            g_val = to_finite_float(r.get("int_average_g"))
        meta[sid] = {
            "g": g_val,
            "plx": to_finite_float(r.get("parallax")),
            "plx_err": to_finite_float(r.get("parallax_error")),
            "pmra": to_finite_float(r.get("pmra")),
            "pmra_err": to_finite_float(r.get("pmra_error")),
            "pmdec": to_finite_float(r.get("pmdec")),
            "pmdec_err": to_finite_float(r.get("pmdec_error")),
            "dr3_sid": str(r.get("matched_dr3_sid", "") or "").strip(),
        }
        if math.isfinite(r16) and math.isfinite(d16):
            targets.append((sid, float(r16), float(d16), float(g_val) if math.isfinite(g_val) else 20.0))

    adql = (
        "SELECT u.sid_str, g.source_id AS nb_sid, g.ra AS nb_ra, g.dec AS nb_dec, "
        "g.phot_g_mean_mag AS nb_g, g.parallax AS nb_plx, g.parallax_error AS nb_plx_err, "
        "g.pmra AS nb_pmra, g.pmra_error AS nb_pmra_err, g.pmdec AS nb_pmdec, g.pmdec_error AS nb_pmdec_err "
        "FROM gaia_dr3_source g, TAP_UPLOAD.mytab u "
        "WHERE 1=CONTAINS(POINT('ICRS', g.ra, g.dec), CIRCLE('ICRS', u.ra_u, u.dec_u, 0.0083333)) "
        "AND g.phot_g_mean_mag IS NOT NULL AND g.phot_g_mean_mag <= u.g_u + 6.0"
    )
    bs = 250
    batches = [(bi, targets[st:st + bs]) for bi, st in enumerate(range(0, len(targets), bs))]

    def _run_batch(bi: int, chunk: list[tuple[str, float, float, float]]) -> Path:
        cp = HALO_CHUNKS_DIR / f"halo_up_{bi:04d}.csv"
        if cp.exists() and cp.stat().st_size > 50:
            return cp
        nb_df = _irsa_tap_upload_with_split(chunk, adql, has_g_col=True, maxrec=500_000, split_threshold=450_000, label=f"halos_{bi:04d}", timeout_s=240)
        grouped = {str(k): v for k, v in nb_df.groupby("sid_str")} if len(nb_df) > 0 else {}
        res_rows: list[dict[str, Any]] = []
        for sid0, ra0, dec0, _ in chunk:
            m = meta[sid0]
            dr3_sid = m["dr3_sid"]
            grp = grouped.get(sid0)
            nbs: list[dict[str, Any]] = []
            if grp is not None and len(grp) > 0:
                for nr_r in grp.to_dict("records"):
                    nb_sid = re.sub(r"\.0$", "", str(nr_r.get("nb_sid", "") or "").strip())
                    if dr3_sid and nb_sid == dr3_sid:
                        continue
                    nr = to_finite_float(nr_r.get("nb_ra"))
                    nd = to_finite_float(nr_r.get("nb_dec"))
                    ng = to_finite_float(nr_r.get("nb_g"))
                    if not (math.isfinite(nr) and math.isfinite(nd)):
                        continue
                    sep = float(angular_sep_arcsec(ra0, dec0, nr, nd))
                    nbs.append({
                        "source_id": nb_sid, "ra": nr, "dec": nd, "sep_arcsec": sep, "phot_g_mean_mag": ng,
                        "parallax": to_finite_float(nr_r.get("nb_plx")), "parallax_error": to_finite_float(nr_r.get("nb_plx_err")),
                        "pmra": to_finite_float(nr_r.get("nb_pmra")), "pmra_error": to_finite_float(nr_r.get("nb_pmra_err")),
                        "pmdec": to_finite_float(nr_r.get("nb_pmdec")), "pmdec_error": to_finite_float(nr_r.get("nb_pmdec_err")),
                    })
            ev = evaluate_cepheid_crowding_and_halo(
                target_sid=dr3_sid or sid0, target_ra_dr3=ra0, target_dec_dr3=dec0, target_g=m["g"],
                target_plx=m["plx"], target_plx_err=m["plx_err"],
                target_pmra=m["pmra"], target_pmra_err=m["pmra_err"],
                target_pmdec=m["pmdec"], target_pmdec_err=m["pmdec_err"],
                neighbors=nbs,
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
            if done % 10 == 0 or done == len(batches):
                _log(f"  [Stage 2] {done}/{len(batches)} halo batches done")

    parts = [pd.read_csv(HALO_CHUNKS_DIR / f"halo_up_{bi:04d}.csv", dtype={"source_id": str, "brightest_halo_sid": str, "nearest_nb_sid": str}, keep_default_na=False, na_values=SAFE_NA_VALUES) for bi, _ in batches]
    out = pd.concat(parts, ignore_index=True)
    out.to_csv(HALOS_CSV, index=False, encoding="utf-8", lineterminator="\n")
    _log(
        f"[Stage 2] Saved {HALOS_CSV.name}: {len(out):,} rows, "
        f"crowded>=0.05={int((pd.to_numeric(out['crowding_delta_mag_2p5arc'], errors='coerce') >= 0.05).sum())}, "
        f"halo_6_30={int((out['halo_reason'].astype(str) != 'CLEAN_ISOLATED').sum())}"
    )
    return out


def _sexagesimal_to_deg(ra_s: str, dec_s: str) -> tuple[float, float]:
    try:
        rh, rm, rs = map(float, ra_s.split(":"))
        ra_d = 15.0 * (rh + rm / 60.0 + rs / 3600.0)
        sign = -1.0 if dec_s.strip().startswith("-") else 1.0
        dd_s = dec_s.strip().lstrip("+-")
        dd, dm, ds = map(float, dd_s.split(":"))
        dec_d = sign * (dd + dm / 60.0 + ds / 3600.0)
        return ra_d, dec_d
    except Exception:
        return float("nan"), float("nan")


def _stage3_allwise_vsx_ogle(df_base: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    # 3A. AllWISE (epoch 2010.5)
    if ALLWISE_CSV.exists() and ALLWISE_CSV.stat().st_size > 1000:
        df_aw = pd.read_csv(ALLWISE_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
        _log(f"[Stage 3A] Using cached {ALLWISE_CSV.name}: {len(df_aw):,} matches")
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
                            "source_id": str(sid), "allwise_sep_arcsec": float(seps[bi]),
                            "allwise_w1": to_finite_float(br.get("w1mpro")),
                            "allwise_w2": to_finite_float(br.get("w2mpro")),
                            "allwise_w3": to_finite_float(br.get("w3mpro")),
                            "allwise_w3_snr": to_finite_float(br.get("w3snr")),
                        })
            if (si // 1000 + 1) % 5 == 0 or si + 1000 >= len(targets):
                _log(f"  [Stage 3A] {min(si + 1000, len(targets)):,}/{len(targets):,} AllWISE checked")
        df_aw = pd.DataFrame(aw_rows) if aw_rows else pd.DataFrame(columns=["source_id", "allwise_sep_arcsec", "allwise_w1", "allwise_w2", "allwise_w3", "allwise_w3_snr"])
        df_aw.to_csv(ALLWISE_CSV, index=False, encoding="utf-8", lineterminator="\n")
        _log(f"[Stage 3A] Saved {ALLWISE_CSV.name}: {len(df_aw):,} matches")

    # 3B. Post-blind AAVSO VSX via HEASARC TAP (J2000)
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
                        data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "votable", "UPLOAD": "mytab,param:mytab", "QUERY": vsx_adql},
                        files={"mytab": ("mytab.xml", vot_bytes, "application/x-votable+xml")},
                        timeout=(20, 240),
                    )
                    if resp.status_code in (429, 500, 502, 503, 504):
                        last_exc = RuntimeError(f"HTTP {resp.status_code}")
                        time.sleep(min(60, 3 * (2 ** (attempt - 1))))
                        continue
                    resp.raise_for_status()
                    txt_head = resp.content[:600].decode("utf-8", errors="replace")
                    if "<VOTABLE" not in txt_head.upper():
                        raise RuntimeError(f"HEASARC non-VOTable: {txt_head[:200]}")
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
                if "No table found" in str(exc):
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
                    prov, grp = classify_vsx_cepheid(hr["vsx_name"], hr["vsx_type"])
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
                if done % 5 == 0 or done == len(batches_v):
                    _log(f"  [Stage 3B] {done}/{len(batches_v)} VSX batches done")
        parts = [pd.read_csv(VSX_CHUNKS_DIR / f"vsx_up_{bi:04d}.csv", dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES) for bi, _ in batches_v]
        df_vsx = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame(columns=["source_id", "vsx_name", "vsx_type", "vsx_period_d", "vsx_sep_arcsec", "vsx_provenance", "vsx_class_group"])
        df_vsx.to_csv(VSX_CSV, index=False, encoding="utf-8", lineterminator="\n")
        _log(f"[Stage 3B] Saved {VSX_CSV.name}: {len(df_vsx):,} matches (indep={int((df_vsx['vsx_provenance']=='VSX_INDEPENDENT').sum())})")

    # 3C. Post-blind Warsaw OGLE-IV OCVS (24 live ident.dat tables, J2000 PM-propagated cKDTree <= 2.0")
    if OGLE_CSV.exists() and OGLE_CSV.stat().st_size > 100:
        df_og = pd.read_csv(OGLE_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
        _log(f"[Stage 3C] Using cached {OGLE_CSV.name}: {len(df_og):,} matches")
    else:
        OGLE_DIR.mkdir(parents=True, exist_ok=True)
        _log("[Stage 3C] Downloading & cross-matching 24 Warsaw OGLE-IV OCVS ident.dat catalogs (J2000, <=2.0\", post-blind ONLY)...")
        sids_j2 = []
        ra_j2 = []
        dec_j2 = []
        for r in df_base.to_dict(orient="records"):
            rp, dp = propagate_ra_dec(
                to_finite_float(r["ra"]), to_finite_float(r["dec"]),
                to_finite_float(r.get("pmra")), to_finite_float(r.get("pmdec")),
                from_epoch_yr=GAIA_DR4_EPOCH_YEAR, to_epoch_yr=J2000_EPOCH_YEAR,
            )
            if math.isfinite(rp) and math.isfinite(dp):
                sids_j2.append(str(r["source_id"]).strip())
                ra_j2.append(float(rp))
                dec_j2.append(float(dp))
        ra_arr = np.radians(np.asarray(ra_j2, dtype=np.float64))
        dec_arr = np.radians(np.asarray(dec_j2, dtype=np.float64))
        xyz_t = np.column_stack([np.cos(dec_arr) * np.cos(ra_arr), np.cos(dec_arr) * np.sin(ra_arr), np.sin(dec_arr)])
        tree = cKDTree(xyz_t)
        rad_2arc = 2.0 * math.pi / (180.0 * 3600.0)
        best_match: dict[str, tuple[int, float, str, str, str]] = {}

        for fld, cls_slug, cls_lbl, prio in OGLE_TABLES:
            lp = OGLE_DIR / f"{fld}_{cls_slug}_ident.dat"
            if not (lp.exists() and lp.stat().st_size > 100):
                url = f"{OGLE_BASE_URL}/{fld}/{cls_slug}/ident.dat"
                for att in range(1, 5):
                    try:
                        resp = requests.get(url, timeout=180)
                        resp.raise_for_status()
                        lp.write_bytes(resp.content)
                        break
                    except Exception as exc:
                        if att >= 4:
                            _log(f"  [Stage 3C] WARN: skipped {fld}/{cls_slug}: {exc}")
                        else:
                            time.sleep(3.0 * att)
            if not lp.exists():
                continue
            o_ids, o_ras, o_decs = [], [], []
            with lp.open("r", encoding="utf-8", errors="replace") as fh:
                for line in fh:
                    toks = line.split()
                    if len(toks) < 4 or not toks[0].startswith("OGLE"):
                        continue
                    sexs = [tk for tk in toks[1:6] if ":" in tk]
                    if len(sexs) < 2:
                        continue
                    rd, dd = _sexagesimal_to_deg(sexs[0], sexs[1])
                    if math.isfinite(rd) and math.isfinite(dd):
                        o_ids.append(toks[0])
                        o_ras.append(rd)
                        o_decs.append(dd)
            if not o_ids:
                continue
            ora = np.radians(np.asarray(o_ras, dtype=np.float64))
            odec = np.radians(np.asarray(o_decs, dtype=np.float64))
            oxyz = np.column_stack([np.cos(odec) * np.cos(ora), np.cos(odec) * np.sin(ora), np.sin(odec)])
            dists, idxs = tree.query(oxyz, distance_upper_bound=rad_2arc)
            hits = np.flatnonzero(np.isfinite(dists) & (idxs < len(sids_j2)))
            for hi in hits:
                ti = int(idxs[hi])
                sid = sids_j2[ti]
                sep_as = float(angular_sep_arcsec(ra_j2[ti], dec_j2[ti], o_ras[hi], o_decs[hi]))
                if sep_as <= 2.0:
                    prev = best_match.get(sid)
                    if prev is None or (prio, sep_as) < (prev[0], prev[1]):
                        best_match[sid] = (prio, sep_as, o_ids[hi], fld.upper(), cls_lbl)

        og_rows = [
            {"source_id": sid, "ogle_id": v[2], "ogle_field": v[3], "ogle_class": v[4], "ogle_sep_arcsec": round(v[1], 3)}
            for sid, v in sorted(best_match.items())
        ]
        df_og = pd.DataFrame(og_rows) if og_rows else pd.DataFrame(columns=["source_id", "ogle_id", "ogle_field", "ogle_class", "ogle_sep_arcsec"])
        df_og.to_csv(OGLE_CSV, index=False, encoding="utf-8", lineterminator="\n")
        _log(f"[Stage 3C] Saved {OGLE_CSV.name}: {len(df_og):,} OGLE-IV matches ({df_og['ogle_class'].value_counts().to_dict() if len(df_og)>0 else {}})")

    return df_aw, df_vsx, df_og


def _stage4_neowise(df_base: pd.DataFrame) -> pd.DataFrame:
    if NEO_METRICS_CSV.exists() and NEO_METRICS_CSV.stat().st_size > 1000:
        out = pd.read_csv(NEO_METRICS_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
        if len(out) == len(df_base):
            _log(f"[Stage 4] Using cached {NEO_METRICS_CSV.name}: {len(out):,} rows")
            return out

    NEO_CHUNKS_DIR.mkdir(parents=True, exist_ok=True)
    _log("[Stage 4/6] Fetching IRSA NEOWISE-R single-exposure IR vetting via Gator Upload (batch=100, 4 workers)...")
    GATOR_URL = "https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query"
    rows = df_base[["source_id", "ra", "dec", "pmra", "pmdec"]].to_dict(orient="records")
    batches = [(bi, rows[i:i + 100]) for bi, i in enumerate(range(0, len(rows), 100))]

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
                        "catalog": "neowiser_p1bs_psd", "spatial": "Upload", "uradius": "3",
                        "uradunits": "arcsec", "outfmt": "1",
                        "selcols": "ra,dec,mjd,w1mpro,w1sigmpro,w2mpro,w2sigmpro,qi_fact,saa_sep,moon_masked,qual_frame,cc_flags",
                    },
                    files={"filename": ("tbl.tbl", tbl_bytes, "text/plain")},
                    timeout=(20, 150),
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
                "source_id": sid, "n_neowise_frames": int(len(sub_df)), "n_neowise_visits": n_vis,
                "neowise_w1_med": w1_med, "neowise_w2_med": w2_med,
                "neowise_w1_delta_mag": w1_del, "neowise_w1_iqr_mag": w1_iqr,
                "neowise_ir_lpv_flag": ir_lpv, "wise_saturated": sat,
            })
        pd.DataFrame(res_rows).to_csv(cp, index=False, encoding="utf-8", lineterminator="\n")
        return cp

    done = 0
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(_neo_batch, bi, ch) for bi, ch in batches]
        for f in as_completed(futs):
            f.result()
            done += 1
            if done % 15 == 0 or done == len(batches):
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
    _log(f"[Stage 5/6] ZTF DR download for {len(targets):,} visible (dec > -28, G >= 12.5) Cepheids ({ZTF_DL_WORKERS} workers)...")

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
            if i % 500 == 0 or i == len(targets):
                _log(f"  [Stage 5] {i:,}/{len(targets):,} (dl={n_dl}, cached={n_cache}, empty={n_empty}, err={n_err})")
    _log(f"[Stage 5] Complete: dl={n_dl}, cached={n_cache}, empty={n_empty}, err={n_err}")
    return n_err


def _process_cpu_chunk(chunk_rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    out: list[dict[str, Any]] = []
    for r in chunk_rows:
        sid = str(r["source_id"])
        cep_p, cep_p_src = primary_cepheid_period_d(
            pf=to_finite_float(r.get("pf")),
            p1_o=to_finite_float(r.get("p1_o")),
            p2_o=to_finite_float(r.get("p2_o")),
            fund_freq1=to_finite_float(r.get("fund_freq1")),
        )
        env = classify_host_environment(
            ra_deg=to_finite_float(r.get("ra")),
            dec_deg=to_finite_float(r.get("dec")),
            plx_mas=to_finite_float(r.get("parallax")),
            plx_err_mas=to_finite_float(r.get("parallax_error")),
            g_mag=to_finite_float(r.get("phot_g_mean_mag")),
            ruwe=to_finite_float(r.get("ruwe")),
        )
        pl = evaluate_leavitt_pl_consistency(
            cep_type=str(r.get("type_best_classification", "") or ""),
            cep_mode=str(r.get("mode_best_classification", "") or ""),
            period_d=cep_p,
            period_source=cep_p_src,
            int_g=to_finite_float(r.get("int_average_g")),
            int_bp=to_finite_float(r.get("int_average_bp")),
            int_rp=to_finite_float(r.get("int_average_rp")),
            mean_g=to_finite_float(r.get("phot_g_mean_mag")),
            mean_bp=to_finite_float(r.get("phot_bp_mean_mag")),
            mean_rp=to_finite_float(r.get("phot_rp_mean_mag")),
            dist_mod_mag=env["dist_mod_mag"],
            plx_mas=to_finite_float(r.get("parallax")),
            plx_err_mas=to_finite_float(r.get("parallax_error")),
            host_environment=env["host_environment"],
            ruwe=to_finite_float(r.get("ruwe")),
        )
        spur = evaluate_spurious_scanangle_cepheid(
            astro_scanangle_sig35=to_finite_float(r.get("astro_scanangle_sig35")),
            astro_scanangle_red_chi2=to_finite_float(r.get("astro_scanangle_red_chi2")),
            phot_g_scanangle_sig24=to_finite_float(r.get("phot_g_scanangle_sig24")),
            phot_g_scanangle_red_chi2=to_finite_float(r.get("phot_g_scanangle_red_chi2")),
            phot_g_corr_ipd=to_finite_float(r.get("phot_g_corr_ipd")),
        )
        ztf_path = ZTF_DIR / f"{sid}.json"
        dec_v = to_finite_float(r.get("dec"))
        g_mag = to_finite_float(r.get("phot_g_mean_mag"))
        if ztf_path.exists() and math.isfinite(dec_v) and dec_v > -28.0 and math.isfinite(g_mag) and g_mag >= 12.5:
            df_lc = load_ztf_curve_any(ztf_path)
            ztf_m = analyze_ztf_cepheid_lightcurve(df_lc, ra_deg=to_finite_float(r.get("ra")), dec_deg=dec_v, gaia_period_d=cep_p)
        else:
            ztf_m = analyze_ztf_cepheid_lightcurve(None, ra_deg=0.0, dec_deg=0.0)

        out.append({
            **r,
            "cep_period_d": cep_p,
            "cep_period_source": cep_p_src,
            **env,
            **pl,
            **spur,
            **ztf_m,
        })
    return out


def _stage6_cpu_sweep(
    df_base: pd.DataFrame,
    df_halos: pd.DataFrame,
    df_aw: pd.DataFrame,
    df_vsx: pd.DataFrame,
    df_og: pd.DataFrame,
    df_neo: pd.DataFrame,
    ztf_dl_errors: int,
) -> pd.DataFrame:
    _log(f"[Stage 6/6] Running {CPU_WORKERS}-worker CPU sweep over {len(df_base):,} Gaia DR4 Cepheids...")
    df = df_base.copy()
    for extra in (df_halos, df_aw, df_vsx, df_og, df_neo):
        if len(extra) > 0:
            ex_c = extra.copy()
            ex_c["source_id"] = ex_c["source_id"].astype(str).str.strip()
            ex_c = ex_c.drop_duplicates("source_id", keep="first")
            drop_dup = [c for c in ex_c.columns if c != "source_id" and c in df.columns]
            if drop_dup:
                ex_c = ex_c.drop(columns=drop_dup)
            df = df.merge(ex_c, on="source_id", how="left")

    rows = df.to_dict(orient="records")
    chunk_sz = max(80, math.ceil(len(rows) / (CPU_WORKERS * 4)))
    chunks = [rows[i:i + chunk_sz] for i in range(0, len(rows), chunk_sz)]
    results: list[dict[str, Any]] = []
    with ProcessPoolExecutor(max_workers=CPU_WORKERS) as ex:
        futs = [ex.submit(_process_cpu_chunk, ch) for ch in chunks]
        for idx, f in enumerate(as_completed(futs), 1):
            results.extend(f.result())
            if idx % 16 == 0 or idx == len(chunks):
                _log(f"  [Stage 6] {len(results):,}/{len(rows):,} CPU-swept")

    out = pd.DataFrame(results)
    out["source_id"] = out["source_id"].astype(str).str.strip()
    out = out.sort_values("source_id").reset_index(drop=True)
    for sc in ("matched_dr3_sid", "brightest_halo_sid", "nearest_nb_sid", "nss_rp_partner_sid", "solution_id"):
        if sc in out.columns:
            out[sc] = out[sc].fillna("").astype(str).map(lambda x: "" if x in ("nan", "None") else re.sub(r"\.0$", "", x))

    PROC_DIR.mkdir(parents=True, exist_ok=True)
    out.to_csv(PHASE1_CSV, index=False, encoding="utf-8", lineterminator="\n")

    ztf_cols = ["source_id"] + [c for c in out.columns if c.startswith("ztf_")]
    out[ztf_cols].to_csv(ZTF_METRICS_CSV, index=False, encoding="utf-8", lineterminator="\n")

    summary = {
        "n_total": int(len(out)),
        "n_unique_source_id": int(out["source_id"].nunique()),
        "n_in_gaia_source": int(out["in_gaia_source"].map(is_true_flag).sum()),
        "n_ztf_dl_errors": int(ztf_dl_errors),
        "n_ztf_visible_ge12p5": int(((pd.to_numeric(out["dec"], errors="coerce") > -28.0) & (pd.to_numeric(out["phot_g_mean_mag"], errors="coerce") >= 12.5)).sum()),
        "n_ztf_analyzed_ge30": int(out["ztf_analyzed"].map(is_true_flag).sum()),
        "n_ztf_var_confirmed": int(out["ztf_var_confirmed"].map(is_true_flag).sum()),
        "n_ztf_flat_refutation": int(out["ztf_flat_refutation"].map(is_true_flag).sum()),
        "n_ztf_eb_double_period": int(out["ztf_eb_double_period_flag"].map(is_true_flag).sum()),
        "n_neowise_ge6_visits": int((pd.to_numeric(out.get("n_neowise_visits"), errors="coerce") >= 6).sum()),
        "n_allwise_matches": int(pd.to_numeric(out.get("allwise_w1"), errors="coerce").notna().sum()),
        "n_vsx_independent": int((out.get("vsx_provenance", pd.Series(dtype=str)).fillna("") == "VSX_INDEPENDENT").sum()),
        "n_ogle_matched": int((out.get("ogle_class", pd.Series(dtype=str)).fillna("").astype(str).str.strip() != "").sum()),
        "n_spurious_holl23": int(out["spurious_scanangle_flag"].map(is_true_flag).sum()),
        "n_pl_severe_outlier": int(out["pl_severe_outlier_flag"].map(is_true_flag).sum()),
        "n_crowded_ge_0p05mag": int((pd.to_numeric(out["crowding_delta_mag_2p5arc"], errors="coerce") >= 0.05).sum()),
    }
    with PHASE1_JSON.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write(dumps_strict_json(sanitize_json(summary), indent=2) + "\n")
    _log(f"[Stage 6] Saved {PHASE1_CSV.name} ({len(out):,} rows) & {PHASE1_JSON.name}")
    _log(f"  Summary: {json.dumps(summary)}")
    return out


def main() -> None:
    t0 = time.monotonic()
    df_base = _stage1_esa_dr4()
    df_halos = _stage2_gaia_dr3_halos(df_base)
    df_aw, df_vsx, df_og = _stage3_allwise_vsx_ogle(df_base)
    df_neo = _stage4_neowise(df_base)
    ztf_err = _stage5_download_ztf(df_base)
    _stage6_cpu_sweep(df_base, df_halos, df_aw, df_vsx, df_og, df_neo, ztf_err)
    _log(f"Phase 1 finished in {(time.monotonic() - t0)/60.0:.2f} min.")


if __name__ == "__main__":
    main()
