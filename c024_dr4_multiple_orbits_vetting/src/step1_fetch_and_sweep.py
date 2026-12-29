"""Phase 1 (Color #24): Fetch all-sky Gaia DR4 multiple-orbit tables & multi-survey data.

Audits 100% of:
- ``gaiadr4.nss_multiple_orbits`` (16,681 rows / 16,535 unique ``source_id``s)
- ``gaiadr4.nss_multiple_orbits_supp`` (1,153 rows / 1,153 unique ``source_id``s)
- ``gaiadr4.rv_constrained_multiple_systems`` (165 rows / 89 unique ``source_id``s)

Stages (all checkpointed and resumable):
- Stage 1: ESA Gaia DR4 ``async`` TAP (UTF-8, live ``TAP_SCHEMA.columns``, exact ``COUNT(*)``
  parity, NO ``correlations`` bloat vector, 3-seed ``INNER JOIN`` deduped by ``source_id``,
  orphan rescue via ``all_source_astrometry`` + ``all_source_photometry``).
- Stage 2: IRSA ``gaia_dr3_source`` ``<= 30"`` cones (``batch=250``, 2 workers) computing
  both ``halo_class`` and kinematics-bound wide 4th-body companions.
- Stage 3: IRSA ``allwise_p3as_psd`` (``batch=2000``, epoch ``2010.5``) + NASA HEASARC
  ``aavsovsx`` (``batch=800``, 2 workers, J2000, ``VSX_INDEPENDENT`` prioritized).
- Stage 4: IRSA ``neowiser_p1bs_psd`` all-sky single-exposure IR vetting (``batch=100``,
  ``MAXREC=500000``, recursive split at ``>= 450,000`` rows, 3 workers, checkpointed).
- Stage 5: Reuse local ``.csv``/``.json`` ZTF curves across ``c001``–``c023`` + 8-worker
  SNAD ZTF DR download for remaining ``dec > -28, G >= 12.5`` hosts.
- Stage 6: 24-worker CPU sweep (500-star chunks) -> ``c024_phase1_raw_metrics.csv``.

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import os

for _env_k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_env_k, "1")

import io
import json
import math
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

from dr4_multi_math import (
    E_BPRP_OVER_AG,
    GAIA_DR3_EPOCH_YEAR,
    GAIA_DR4_EPOCH_YEAR,
    J2000_EPOCH_YEAR,
    SAFE_NA_VALUES,
    analyze_ztf_multiple_curve,
    angular_sep_arcsec,
    classify_bright_halo_contamination,
    classify_vsx_provenance,
    compute_neowise_visit_metrics,
    dumps_strict_json,
    evaluate_resolved_bound_wide_companion,
    evaluate_triple_dark_remnant_and_glare,
    harmonize_multiple_orbit_row,
    is_holl23_spurious_astrometric_scanangle,
    is_self_match_neighbor,
    load_ztf_curve_any,
    propagate_ra_dec,
    sanitize_json,
    to_finite_float,
)

C24_ROOT = Path(__file__).resolve().parents[1]
REPO_ROOT = C24_ROOT.parent
RAW_DIR = C24_ROOT / "data" / "raw"
ESA_DIR = RAW_DIR / "esa"
HALO_CHUNKS_DIR = RAW_DIR / "halos_chunks"
VSX_CHUNKS_DIR = RAW_DIR / "vsx_chunks"
NEO_CHUNKS_DIR = RAW_DIR / "neowise_chunks"
ZTF_DIR = RAW_DIR / "ztf"
ZTF_CHUNKS_DIR = RAW_DIR / "ztf_metrics_chunks"
PROC_DIR = C24_ROOT / "data" / "processed"

ESA_ASYNC_URL = "https://gea.esac.esa.int/tap-server/tap/async"
IRSA_TAP_URL = "https://irsa.ipac.caltech.edu/TAP/sync"
HEASARC_TAP_URL = "https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync"
SNAD_ZTF_URL = "https://db.ztf.snad.space/api/v3/data/latest/circle/full/json"

PROGRESS_LOG = PROC_DIR / "sweep_progress.log"
STAGE1_CSV = RAW_DIR / "c024_stage1_rows_base.csv"
HALOS_CSV = RAW_DIR / "gaia_dr3_halos_c024.csv"
ALLWISE_CSV = RAW_DIR / "allwise_matches_c024.csv"
VSX_CSV = RAW_DIR / "vsx_matches_c024.csv"
NEO_METRICS_CSV = RAW_DIR / "neowise_metrics_c024.csv"
ZTF_METRICS_CSV = RAW_DIR / "ztf_metrics_c024.csv"
PHASE1_CSV = PROC_DIR / "c024_phase1_raw_metrics.csv"
PHASE1_JSON = PROC_DIR / "phase1_summary.json"

SEED_TABLES: tuple[str, ...] = (
    "gaiadr4.nss_multiple_orbits",
    "gaiadr4.nss_multiple_orbits_supp",
    "gaiadr4.rv_constrained_multiple_systems",
)
UNWISE_EPOCH_YR = 2010.5
ZTF_EPOCH_YR = 2021.0
CPU_WORKERS = min(24, max(4, (os.cpu_count() or 8) - 2))
ZTF_DL_WORKERS = 8

NSS_MULTI_COLS: list[str] = [
    "solution_id", "source_id", "solution_type", "subtype",
    "obj_func_value", "gof", "significance", "efficiency", "bic", "flags", "rv_used",
    "astrometric_jitter", "astrometric_n_obs_al", "astrometric_n_good_obs_al",
    "rv_n_obs_primary", "rv_n_good_obs_primary", "rv_n_obs_secondary", "rv_n_good_obs_secondary",
    "ra", "ra_error", "dec", "dec_error", "parallax", "parallax_error",
    "pmra", "pmra_error", "pmdec", "pmdec_error",
    "a_thiele_innes", "b_thiele_innes", "f_thiele_innes", "g_thiele_innes",
    "period", "period_error", "t_periastron", "arg_periastron",
    "eccentricity", "eccentricity_error", "inclination", "inclination_error",
    "semi_major_axis", "semi_major_axis_error", "pos_ascending_node", "pos_ascending_node_error",
    "semi_amplitude_primary", "semi_amplitude_primary_error",
    "semi_amplitude_secondary", "semi_amplitude_secondary_error",
    "tuwe",
    "a_thiele_innes2", "b_thiele_innes2", "f_thiele_innes2", "g_thiele_innes2",
    "period2", "period2_error", "t_periastron2", "arg_periastron2",
    "eccentricity2", "eccentricity2_error", "inclination2", "inclination2_error",
    "semi_major_axis2", "semi_major_axis2_error", "pos_ascending_node2", "pos_ascending_node2_error",
    "semi_amplitude_primary2", "semi_amplitude_primary2_error",
    "acceleration_ra", "acceleration_ra_error", "acceleration_dec", "acceleration_dec_error",
    "derivative_acceleration_ra", "derivative_acceleration_ra_error",
    "derivative_acceleration_dec", "derivative_acceleration_dec_error",
    "center_of_mass_velocity", "center_of_mass_velocity_error",
    "first_derivative_velocity", "first_derivative_velocity_error",
    "second_derivative_velocity", "second_derivative_velocity_error",
    "velocity_scan_angle_sine1", "velocity_scan_angle_cosine1",
    "velocity_scan_angle_sine2", "velocity_scan_angle_cosine2",
    "degree_of_trend", "largest_gap_in_phase", "conf_spectro_period", "mass_function",
    "n_significant_periods", "highest_peaks_ratio",
    "bootstrap_probability", "bootstrap_probability2",
]

RVCM_COLS: list[str] = [
    "source_id", "solution_type", "fit_bic", "parallax", "parallax_error_p", "parallax_error_m",
    "pmra", "pmdec",
    "accel_ra", "accel_ra_error_p", "accel_ra_error_m", "accel_dec", "accel_dec_error_p", "accel_dec_error_m",
    "deriv_accel_ra", "deriv_accel_ra_error_p", "deriv_accel_ra_error_m",
    "deriv_accel_dec", "deriv_accel_dec_error_p", "deriv_accel_dec_error_m",
    "a_thiele_innes1", "b_thiele_innes1", "f_thiele_innes1", "g_thiele_innes1",
    "period1", "period1_error_p", "period1_error_m", "eccentricity1", "eccentricity1_error_p", "eccentricity1_error_m",
    "semi_major_axis1", "semi_major_axis1_error_p", "semi_major_axis1_error_m",
    "argument_periastron1", "longitude_node1", "longitude_node1_error_p", "longitude_node1_error_m",
    "inclination1", "inclination1_error_p", "inclination1_error_m",
    "a_thiele_innes2", "b_thiele_innes2", "f_thiele_innes2", "g_thiele_innes2",
    "period2", "period2_error_p", "period2_error_m", "eccentricity2", "eccentricity2_error_p", "eccentricity2_error_m",
    "semi_major_axis2", "semi_major_axis2_error_p", "semi_major_axis2_error_m",
    "argument_periastron2", "longitude_node2", "longitude_node2_error_p", "longitude_node2_error_m",
    "inclination2", "inclination2_error_p", "inclination2_error_m",
    "combination_method", "m1", "m2_lower", "m3_lower", "source_name", "n_plan", "m_star_rv",
    "p_rv1", "k_rv1", "k_rv1_error_p", "k_rv1_error_m", "m_plan_rv1", "m_plan_rv_prov1",
    "p_rv2", "k_rv2", "m_plan_rv2", "m_plan_rv_prov2",
    "p_rv3", "m_plan_rv3", "p_rv4", "m_plan_rv4",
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
                data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "MAXREC": "250000", "PHASE": "RUN", "QUERY": query},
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
                time.sleep(3.0)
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
    tables = (
        *SEED_TABLES,
        "gaiadr4.nss_masses",
        "gaiadr4.nss_masses_supp",
        "gaiadr4.nss_two_body_orbit",
        "gaiadr4.bh_two_body_orbit",
        "gaiadr4.gaia_exoplanet_candidates",
        "gaiadr4.nss_multiplicity",
        "gaiadr4.nss_resolved_pair",
        "gaiadr4.nss_vim_fl",
        "gaiadr4.spurious_signal",
        "gaiadr4.gaia_source",
        "gaiadr4.all_source_astrometry",
        "gaiadr4.all_source_photometry",
        "gaiadr4.ap_hot",
        "gaiadr4.ap_xp",
        "gaiadr4.ap_rvs",
        "gaiadr4.ap_emission",
        "gaiadr4.vari_eclipsing_binary",
        "gaiadr4.vari_cepheid",
        "gaiadr4.vari_rrlyrae",
        "gaiadr4.vari_long_period_variable",
        "gaiadr4.vari_compact_companion",
        "gaiadr4.vari_rad_vel_statistics",
        "gaiadr4.dr3_neighbourhood",
    )
    in_list = ",".join(f"'{t}'" for t in tables)
    txt = _run_esa_async_utf8(f"SELECT table_name, column_name FROM TAP_SCHEMA.columns WHERE table_name IN ({in_list})", "c024_tap_schema")
    df = pd.read_csv(io.StringIO(txt), keep_default_na=False)
    cmap: dict[str, set[str]] = {}
    for tn, cn in zip(df["table_name"].astype(str), df["column_name"].astype(str)):
        cmap.setdefault(tn.strip().lower(), set()).add(cn.strip().lower())
    ESA_DIR.mkdir(parents=True, exist_ok=True)
    cache.write_text(json.dumps({k: sorted(v) for k, v in cmap.items()}, indent=2), encoding="utf-8")
    _log(f"  [Stage 1] Verified live TAP_SCHEMA.columns for {len(cmap)} tables.")
    return cmap


def _fetch_primary_table(key: str, table_name: str, desired_cols: list[str], col_map: dict[str, set[str]]) -> pd.DataFrame:
    out_csv = ESA_DIR / f"{key}.csv"
    dtype_map = {c: str for c in ("source_id", "solution_id", "dr3_source_id", "source_id_secondary") if c in desired_cols}
    if out_csv.exists() and out_csv.stat().st_size > 20:
        df = pd.read_csv(out_csv, dtype=dtype_map, keep_default_na=False, na_values=SAFE_NA_VALUES, low_memory=False)
        _log(f"  [Stage 1 cache] {key}: {len(df):,} rows")
        return df
    avail = col_map.get(table_name.lower(), set())
    kept = [c for c in desired_cols if (not avail) or (c.lower() in avail)]
    sel = ", ".join(f"t.{c}" for c in kept)
    exp_n = _run_esa_count(f"SELECT COUNT(*) AS n FROM {table_name} t", key)
    txt = _run_esa_async_utf8(f"SELECT {sel} FROM {table_name} t", key)
    df = pd.read_csv(io.StringIO(txt), dtype=dtype_map, keep_default_na=False, na_values=SAFE_NA_VALUES, low_memory=False)
    if len(df) != exp_n:
        raise RuntimeError(f"Trap #8 COUNT(*) mismatch for {key}: got {len(df)} vs expected {exp_n}")
    df.to_csv(out_csv, index=False, encoding="utf-8")
    _log(f"  [Stage 1 ESA] {key}: {len(df):,}/{exp_n:,} rows ({len(df.columns)} cols)")
    return df


def _fetch_companion_for_3_seeds(
    key: str,
    table_name: str,
    desired_cols: list[str],
    col_map: dict[str, set[str]],
    *,
    dedup_cols: list[str] | None = None,
) -> pd.DataFrame:
    """Fetch a companion table via 3 clean ``INNER JOIN`` seed queries (ESA ADQL rejects UNION/OR-IN)."""
    out_csv = ESA_DIR / f"{key}.csv"
    str_cols = [c for c in ("source_id", "solution_id", "dr3_source_id", "source_id_secondary", "related_sources") if c in desired_cols]
    dtype_map = {c: str for c in str_cols}
    if out_csv.exists() and out_csv.stat().st_size > 10:
        df = pd.read_csv(out_csv, dtype=dtype_map, keep_default_na=False, na_values=SAFE_NA_VALUES, low_memory=False)
        _log(f"  [Stage 1 cache] {key}: {len(df):,} rows")
        return df

    avail = col_map.get(table_name.lower(), set())
    kept = [c for c in desired_cols if (not avail) or (c.lower() in avail)]
    if "source_id" not in [c.lower() for c in kept]:
        kept.insert(0, "source_id")
    sel = ", ".join(f"t.{c}" for c in kept)

    parts = []
    for si, seed_tbl in enumerate(SEED_TABLES):
        sub = f"(SELECT DISTINCT source_id FROM {seed_tbl})"
        exp_n = _run_esa_count(f"SELECT COUNT(*) AS n FROM {table_name} t INNER JOIN {sub} s ON t.source_id = s.source_id", f"{key}_s{si}")
        if exp_n == 0:
            continue
        txt = _run_esa_async_utf8(f"SELECT {sel} FROM {table_name} t INNER JOIN {sub} s ON t.source_id = s.source_id", f"{key}_s{si}")
        p = pd.read_csv(io.StringIO(txt), dtype=dtype_map, keep_default_na=False, na_values=SAFE_NA_VALUES, low_memory=False)
        if len(p) != exp_n:
            raise RuntimeError(f"Trap #8 COUNT(*) mismatch for {key}_s{si}: got {len(p)} vs expected {exp_n}")
        parts.append(p)
    df = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame(columns=kept)
    if len(df) > 0:
        if dedup_cols:
            dc = [c for c in dedup_cols if c in df.columns]
            if dc:
                df = df.drop_duplicates(subset=dc)
        else:
            df = df.drop_duplicates()
    df.to_csv(out_csv, index=False, encoding="utf-8")
    _log(f"  [Stage 1 ESA] {key}: {len(df):,} rows (3-seed verified)")
    return df


def _stage1_fetch_and_assemble() -> pd.DataFrame:
    ESA_DIR.mkdir(parents=True, exist_ok=True)
    if STAGE1_CSV.exists() and STAGE1_CSV.stat().st_size > 1_000_000:
        df_b = pd.read_csv(
            STAGE1_CSV,
            dtype={"source_id": str, "solution_id": str, "solution_uid": str, "matched_dr3_sid": str},
            keep_default_na=False,
            na_values=SAFE_NA_VALUES,
            low_memory=False,
        )
        _log(f"[Stage 1] Using cached {STAGE1_CSV.name}: {len(df_b):,} rows / {df_b['source_id'].nunique():,} unique hosts")
        return df_b

    _log("[Stage 1/6] Fetching Gaia DR4 multiple-orbit universe + 20 companion tables via ESA async TAP...")
    cmap = _get_esa_schema_cols()

    df_mo = _fetch_primary_table("nss_multiple_orbits", "gaiadr4.nss_multiple_orbits", NSS_MULTI_COLS, cmap)
    df_mos = _fetch_primary_table("nss_multiple_orbits_supp", "gaiadr4.nss_multiple_orbits_supp", NSS_MULTI_COLS, cmap)
    df_rvcm = _fetch_primary_table("rv_constrained_multiple_systems", "gaiadr4.rv_constrained_multiple_systems", RVCM_COLS, cmap)

    # Companion tables (explicitly excluding `correlations` bloat!).
    df_gs = _fetch_companion_for_3_seeds(
        "gaia_source", "gaiadr4.gaia_source",
        ["source_id", "ref_epoch", "ra", "dec", "l", "b", "parallax", "parallax_error",
         "pmra", "pmdec", "pm", "phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag",
         "bp_rp", "ruwe", "radial_velocity", "radial_velocity_error"],
        cmap, dedup_cols=["source_id"],
    )
    df_asa = _fetch_companion_for_3_seeds(
        "all_source_astrometry", "gaiadr4.all_source_astrometry",
        ["source_id", "ref_epoch", "ra", "dec", "l", "b", "parallax", "parallax_error", "pmra", "pmdec", "pm", "ruwe", "in_gaia_source"],
        cmap, dedup_cols=["source_id"],
    )
    df_asp = _fetch_companion_for_3_seeds(
        "all_source_photometry", "gaiadr4.all_source_photometry",
        ["source_id", "phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag", "bp_rp"],
        cmap, dedup_cols=["source_id"],
    )
    df_nm = _fetch_companion_for_3_seeds(
        "nss_masses", "gaiadr4.nss_masses",
        ["source_id", "solution_id", "combination_method", "m1", "m1_lower", "m1_upper", "m2", "m2_lower", "m2_upper",
         "fluxratio", "fluxratio_lower", "fluxratio_upper", "m1_ref", "flag"],
        cmap,
    )
    df_nms = _fetch_companion_for_3_seeds(
        "nss_masses_supp", "gaiadr4.nss_masses_supp",
        ["source_id", "solution_id", "combination_method", "m1", "m1_lower", "m1_upper", "m2", "m2_lower", "m2_upper",
         "fluxratio", "fluxratio_lower", "fluxratio_upper", "m1_ref", "flag"],
        cmap,
    )
    df_bh = _fetch_companion_for_3_seeds(
        "bh_two_body_orbit", "gaiadr4.bh_two_body_orbit",
        ["source_id", "gaia_black_hole_name", "confidence_level", "refute_reason", "m2_lower"],
        cmap, dedup_cols=["source_id"],
    )
    df_exo = _fetch_companion_for_3_seeds(
        "gaia_exoplanet_candidates", "gaiadr4.gaia_exoplanet_candidates",
        ["source_id", "gaia_candidate_id", "gaia_confirmed_id", "known_system", "comments"],
        cmap,
    )
    df_mult = _fetch_companion_for_3_seeds(
        "nss_multiplicity", "gaiadr4.nss_multiplicity",
        ["source_id", "number_of_pairs", "related_sources"],
        cmap, dedup_cols=["source_id"],
    )
    df_rp = _fetch_companion_for_3_seeds(
        "nss_resolved_pair", "gaiadr4.nss_resolved_pair",
        ["source_id", "source_id_secondary", "separation", "separation_au"],
        cmap,
    )
    df_vim = _fetch_companion_for_3_seeds(
        "nss_vim_fl", "gaiadr4.nss_vim_fl",
        ["source_id", "solution_id", "solution_type", "significance", "gof"],
        cmap,
    )
    df_spur = _fetch_companion_for_3_seeds(
        "spurious_signal", "gaiadr4.spurious_signal",
        ["source_id", "astro_scanangle_sig35", "astro_scanangle_red_chi2", "phot_g_scanangle_sig24", "phot_g_scanangle_red_chi2"],
        cmap, dedup_cols=["source_id"],
    )
    df_aphot = _fetch_companion_for_3_seeds(
        "ap_hot", "gaiadr4.ap_hot",
        ["source_id", "ag_esphs", "ebpminrp_esphs", "teff_esphs", "logg_esphs"],
        cmap, dedup_cols=["source_id"],
    )
    df_apxp = _fetch_companion_for_3_seeds(
        "ap_xp", "gaiadr4.ap_xp",
        ["source_id", "ag_gspphot", "ebpminrp_gspphot", "teff_gspphot", "lum_flame", "radius_flame", "mass_flame"],
        cmap, dedup_cols=["source_id"],
    )
    df_aprvs = _fetch_companion_for_3_seeds(
        "ap_rvs", "gaiadr4.ap_rvs",
        ["source_id", "teff_gspspec", "radius_flame_spec", "lum_flame_spec", "mass_flame_spec"],
        cmap, dedup_cols=["source_id"],
    )
    df_veb = _fetch_companion_for_3_seeds("vari_eb", "gaiadr4.vari_eclipsing_binary", ["source_id", "frequency", "model_type"], cmap, dedup_cols=["source_id"])
    df_vcep = _fetch_companion_for_3_seeds("vari_cepheid", "gaiadr4.vari_cepheid", ["source_id", "pf", "p1_o", "type_best_classification"], cmap, dedup_cols=["source_id"])
    df_vrr = _fetch_companion_for_3_seeds("vari_rrlyrae", "gaiadr4.vari_rrlyrae", ["source_id", "pf", "p1_o", "best_classification"], cmap, dedup_cols=["source_id"])
    df_vlpv = _fetch_companion_for_3_seeds("vari_lpv", "gaiadr4.vari_long_period_variable", ["source_id", "score_lpv"], cmap, dedup_cols=["source_id"])
    df_vcc = _fetch_companion_for_3_seeds("vari_compact_companion", "gaiadr4.vari_compact_companion", ["source_id", "period", "mod_min_mass_ratio"], cmap, dedup_cols=["source_id"])
    df_dr3n = _fetch_companion_for_3_seeds(
        "dr3_neighbourhood", "gaiadr4.dr3_neighbourhood",
        ["source_id", "dr3_source_id", "angular_distance", "magnitude_difference"],
        cmap,
    )

    # Index 1-row-per-source_id companion maps (strictly preventing many-to-many bloat!).
    def _idx_one(df_x: pd.DataFrame) -> dict[str, dict[str, Any]]:
        if len(df_x) == 0:
            return {}
        d = df_x.copy()
        d["source_id"] = d["source_id"].astype(str).str.strip()
        return {r["source_id"]: r for r in d.drop_duplicates("source_id").to_dict("records")}

    gs_map = _idx_one(df_gs)
    asa_map = _idx_one(df_asa)
    asp_map = _idx_one(df_asp)
    bh_map = _idx_one(df_bh)
    mult_map = _idx_one(df_mult)
    spur_map = _idx_one(df_spur)
    aphot_map = _idx_one(df_aphot)
    apxp_map = _idx_one(df_apxp)
    aprvs_map = _idx_one(df_aprvs)
    veb_map = _idx_one(df_veb)
    vcep_map = _idx_one(df_vcep)
    vrr_map = _idx_one(df_vrr)
    vlpv_set = set(df_vlpv["source_id"].astype(str).str.strip()) if len(df_vlpv) else set()
    vcc_set = set(df_vcc["source_id"].astype(str).str.strip()) if len(df_vcc) else set()
    vim_set = set(df_vim["source_id"].astype(str).str.strip()) if len(df_vim) else set()

    # Aggregate exoplanet candidates (keep best ID/system name).
    exo_map: dict[str, dict[str, Any]] = {}
    if len(df_exo):
        for r in df_exo.to_dict("records"):
            s = str(r["source_id"]).strip()
            if s not in exo_map:
                exo_map[s] = r
            elif not str(exo_map[s].get("gaia_confirmed_id", "") or "").strip() and str(r.get("gaia_confirmed_id", "") or "").strip():
                exo_map[s] = r

    # Aggregate nss_resolved_pair counts per host.
    rp_count_map: dict[str, int] = {}
    if len(df_rp):
        for s, cnt in df_rp["source_id"].astype(str).str.strip().value_counts().items():
            rp_count_map[str(s)] = int(cnt)

    # Aggregate nss_masses + nss_masses_supp keeping the row with highest m2_lower per source_id.
    masses_all = pd.concat([df_nm, df_nms], ignore_index=True) if (len(df_nm) or len(df_nms)) else pd.DataFrame()
    mass_map: dict[str, dict[str, Any]] = {}
    if len(masses_all):
        masses_all["source_id"] = masses_all["source_id"].astype(str).str.strip()
        masses_all["_m2l_sort"] = pd.to_numeric(masses_all["m2_lower"], errors="coerce").fillna(-1.0)
        for r in masses_all.sort_values("_m2l_sort", ascending=False).drop_duplicates("source_id").to_dict("records"):
            mass_map[r["source_id"]] = r

    # Closest DR3 neighbourhood mapping per DR4 source_id.
    dr3_map: dict[str, str] = {}
    if len(df_dr3n):
        d3 = df_dr3n.copy()
        d3["source_id"] = d3["source_id"].astype(str).str.strip()
        d3["dr3_source_id"] = d3["dr3_source_id"].astype(str).str.strip()
        d3["_ang"] = pd.to_numeric(d3["angular_distance"], errors="coerce").fillna(999.0)
        for r in d3.sort_values("_ang", ascending=True).drop_duplicates("source_id").to_dict("records"):
            if r["dr3_source_id"].isdigit():
                dr3_map[r["source_id"]] = r["dr3_source_id"]

    # Harmonize all 3 primary tables sequentially with deterministic unique solution_uid!
    harm_rows: list[dict[str, Any]] = []
    for tbl_name, df_src in (
        ("nss_multiple_orbits", df_mo),
        ("nss_multiple_orbits_supp", df_mos),
        ("rv_constrained_multiple_systems", df_rvcm),
    ):
        rank_counter: dict[str, int] = {}
        for raw_r in df_src.to_dict("records"):
            sid = str(raw_r.get("source_id", "") or "").strip()
            sr = rank_counter.get(sid, 0)
            rank_counter[sid] = sr + 1
            ceph_r = vcep_map.get(sid)
            rr_r = vrr_map.get(sid)
            ceph_p = tuple(p for p in (to_finite_float(ceph_r.get("pf")) if ceph_r else float("nan"), to_finite_float(ceph_r.get("p1_o")) if ceph_r else float("nan")) if math.isfinite(p) and p > 0.0)
            rr_p = tuple(p for p in (to_finite_float(rr_r.get("pf")) if rr_r else float("nan"), to_finite_float(rr_r.get("p1_o")) if rr_r else float("nan")) if math.isfinite(p) and p > 0.0)
            h = harmonize_multiple_orbit_row(raw_r, source_table=tbl_name, sol_rank=sr, ceph_periods_d=ceph_p, rrl_periods_d=rr_p)

            gs = gs_map.get(sid)
            asa = asa_map.get(sid)
            asp = asp_map.get(sid)
            in_gs = gs is not None
            ra = to_finite_float(raw_r.get("ra")) if math.isfinite(to_finite_float(raw_r.get("ra"))) else (to_finite_float(gs.get("ra")) if gs else (to_finite_float(asa.get("ra")) if asa else float("nan")))
            dec = to_finite_float(raw_r.get("dec")) if math.isfinite(to_finite_float(raw_r.get("dec"))) else (to_finite_float(gs.get("dec")) if gs else (to_finite_float(asa.get("dec")) if asa else float("nan")))
            l_gal = to_finite_float(gs.get("l")) if gs else (to_finite_float(asa.get("l")) if asa else float("nan"))
            b_gal = to_finite_float(gs.get("b")) if gs else (to_finite_float(asa.get("b")) if asa else float("nan"))
            plx = to_finite_float(raw_r.get("parallax")) if math.isfinite(to_finite_float(raw_r.get("parallax"))) else (to_finite_float(gs.get("parallax")) if gs else (to_finite_float(asa.get("parallax")) if asa else float("nan")))
            plx_err = to_finite_float(raw_r.get("parallax_error")) if math.isfinite(to_finite_float(raw_r.get("parallax_error"))) else (to_finite_float(gs.get("parallax_error")) if gs else (to_finite_float(asa.get("parallax_error")) if asa else float("nan")))
            pmra = to_finite_float(raw_r.get("pmra")) if math.isfinite(to_finite_float(raw_r.get("pmra"))) else (to_finite_float(gs.get("pmra")) if gs else (to_finite_float(asa.get("pmra")) if asa else float("nan")))
            pmdec = to_finite_float(raw_r.get("pmdec")) if math.isfinite(to_finite_float(raw_r.get("pmdec"))) else (to_finite_float(gs.get("pmdec")) if gs else (to_finite_float(asa.get("pmdec")) if asa else float("nan")))
            pm_tot = math.hypot(pmra, pmdec) if (math.isfinite(pmra) and math.isfinite(pmdec)) else float("nan")
            ruwe = to_finite_float(gs.get("ruwe")) if gs else (to_finite_float(asa.get("ruwe")) if asa else float("nan"))
            g_mag = to_finite_float(gs.get("phot_g_mean_mag")) if gs else (to_finite_float(asp.get("phot_g_mean_mag")) if asp else float("nan"))
            bp_rp = to_finite_float(gs.get("bp_rp")) if gs else (to_finite_float(asp.get("bp_rp")) if asp else float("nan"))

            # Extinction & AP parameters cascade.
            aph = aphot_map.get(sid)
            apx = apxp_map.get(sid)
            apr = aprvs_map.get(sid)
            ag_u = eb_u = teff_ap = rad_ap = lum_ap = float("nan")
            if aph and math.isfinite(to_finite_float(aph.get("teff_esphs"))) and to_finite_float(aph.get("teff_esphs")) >= 8000.0 and math.isfinite(to_finite_float(aph.get("ag_esphs"))):
                teff_ap = to_finite_float(aph.get("teff_esphs"))
                ag_u = max(0.0, to_finite_float(aph.get("ag_esphs")))
                eb_u = max(0.0, to_finite_float(aph.get("ebpminrp_esphs"))) if math.isfinite(to_finite_float(aph.get("ebpminrp_esphs"))) else ag_u * E_BPRP_OVER_AG
            if apx:
                if not math.isfinite(ag_u) and math.isfinite(to_finite_float(apx.get("ag_gspphot"))):
                    ag_u = max(0.0, to_finite_float(apx.get("ag_gspphot")))
                    eb_u = max(0.0, to_finite_float(apx.get("ebpminrp_gspphot"))) if math.isfinite(to_finite_float(apx.get("ebpminrp_gspphot"))) else ag_u * E_BPRP_OVER_AG
                if not math.isfinite(teff_ap):
                    teff_ap = to_finite_float(apx.get("teff_gspphot"))
                if not math.isfinite(rad_ap):
                    rad_ap = to_finite_float(apx.get("radius_flame"))
                if not math.isfinite(lum_ap):
                    lum_ap = to_finite_float(apx.get("lum_flame"))
            if apr:
                if not math.isfinite(teff_ap):
                    teff_ap = to_finite_float(apr.get("teff_gspspec"))
                if not math.isfinite(rad_ap):
                    rad_ap = to_finite_float(apr.get("radius_flame_spec"))
                if not math.isfinite(lum_ap):
                    lum_ap = to_finite_float(apr.get("lum_flame_spec"))

            # Spurious scan-angle Holl+23 check.
            sp = spur_map.get(sid)
            sp_s35 = to_finite_float(sp.get("astro_scanangle_sig35")) if sp else float("nan")
            sp_rc = to_finite_float(sp.get("astro_scanangle_red_chi2")) if sp else float("nan")
            sp_flag = is_holl23_spurious_astrometric_scanangle(sp_s35, sp_rc, h["orbit_significance"])

            # BH overlap (CRITICAL: check refute_reason via finite string, NEVER bool(str(NaN))!).
            bh = bh_map.get(sid)
            bh_name = str(bh.get("gaia_black_hole_name", "") or "").strip() if bh else ""
            bh_conf = to_finite_float(bh.get("confidence_level")) if bh else float("nan")
            bh_rr_raw = bh.get("refute_reason") if bh else None
            bh_refuted = bool(bh_rr_raw is not None and not (isinstance(bh_rr_raw, float) and math.isnan(bh_rr_raw)) and str(bh_rr_raw).strip() not in ("", "nan", "NaN", "None", "null"))

            # Dark remnant screening in triple (nss_masses / nss_masses_supp).
            mm = mass_map.get(sid)
            m2l_n = to_finite_float(mm.get("m2_lower")) if mm else float("nan")
            m1_n = to_finite_float(mm.get("m1")) if mm else float("nan")
            m1l_n = to_finite_float(mm.get("m1_lower")) if mm else float("nan")
            fr_n = to_finite_float(mm.get("fluxratio")) if mm else float("nan")
            frl_n = to_finite_float(mm.get("fluxratio_lower")) if mm else float("nan")
            frh_n = to_finite_float(mm.get("fluxratio_upper")) if mm else float("nan")
            cm_n = str(mm.get("combination_method", "") or "").strip() if mm else ""
            m1_ref_n = "" if (not mm or pd.isna(mm.get("m1_ref"))) else str(mm.get("m1_ref")).strip()
            mass_flag_n = "" if (not mm or pd.isna(mm.get("flag"))) else str(mm.get("flag")).strip()
            dark_res = evaluate_triple_dark_remnant_and_glare(
                m2_lower_msun=m2l_n, m1_msun=m1_n, m1_lower_msun=m1l_n,
                fluxratio=fr_n, fluxratio_lower=frl_n, fluxratio_upper=frh_n,
                phot_g_mean_mag=g_mag, bp_rp=bp_rp, parallax_mas=plx,
                ag_used=ag_u, ebprp_used=eb_u, teff_ap_k=teff_ap, lum_ap_lsun=lum_ap, rad_ap_rsun=rad_ap,
                combination_method=cm_n,
            )

            exo_r = exo_map.get(sid)
            veb_r = veb_map.get(sid)
            veb_freq = to_finite_float(veb_r.get("frequency")) if veb_r else float("nan")
            veb_per = float(1.0 / veb_freq) if (math.isfinite(veb_freq) and veb_freq > 0.0) else float("nan")

            h.update({
                "matched_dr3_sid": dr3_map.get(sid, ""),
                "in_gaia_source": in_gs,
                "ra": ra,
                "dec": dec,
                "l": l_gal,
                "b": b_gal,
                "parallax_mas": plx,
                "parallax_err_mas": plx_err,
                "pmra": pmra,
                "pmdec": pmdec,
                "pm_tot_masyr": pm_tot,
                "ruwe": ruwe,
                "phot_g_mean_mag": g_mag,
                "bp_rp": bp_rp,
                "ag_used": ag_u,
                "ebprp_used": eb_u,
                "teff_ap_k": teff_ap,
                "rad_ap_rsun": rad_ap,
                "lum_ap_lsun": lum_ap,
                "spurious_astro_sig35": sp_s35,
                "spurious_astro_red_chi2": sp_rc,
                "spurious_scanangle_flag": sp_flag,
                "has_nss_vim_fl": sid in vim_set,
                "in_bh_two_body_orbit": bh is not None,
                "bh_name": bh_name,
                "bh_confidence_level": bh_conf,
                "is_bh_table_refuted": bh_refuted,
                "in_gaia_exoplanet_candidates": exo_r is not None,
                "exo_known_system": str(exo_r.get("known_system", "") or "").strip() if exo_r else "",
                "in_nss_multiplicity": sid in mult_map,
                "nss_resolved_pair_count": rp_count_map.get(sid, 0),
                "in_vari_eb": veb_r is not None,
                "vari_eb_period_d": veb_per,
                "in_vari_cepheid": ceph_r is not None,
                "in_vari_rrlyrae": rr_r is not None,
                "in_vari_lpv": sid in vlpv_set,
                "in_vari_compact_companion": sid in vcc_set,
                "nss_mass_combination_method": cm_n,
                "nss_m1_msun": m1_n,
                "nss_m1_lower_msun": m1l_n,
                "nss_m2_lower_msun": m2l_n,
                "nss_fluxratio": fr_n,
                "nss_fluxratio_lower": frl_n,
                "nss_fluxratio_upper": frh_n,
                "nss_m1_ref": m1_ref_n,
                "nss_mass_flag": mass_flag_n,
                **dark_res,
            })
            harm_rows.append(h)

    df_out = pd.DataFrame(harm_rows)
    assert df_out["solution_uid"].nunique() == len(df_out), "solution_uid collision!"
    df_out.to_csv(STAGE1_CSV, index=False, encoding="utf-8", lineterminator="\n")
    _log(f"[Stage 1] Saved {STAGE1_CSV.name}: {len(df_out):,} rows / {df_out['source_id'].nunique():,} unique hosts (orphans={(~df_out['in_gaia_source']).sum():,})")
    return df_out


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
            cand = r.content.decode("utf-8")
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


def _stage2_fetch_irsa_halos_and_wide_companions(df_hosts: pd.DataFrame) -> pd.DataFrame:
    if HALOS_CSV.exists() and HALOS_CSV.stat().st_size > 50_000:
        ex = pd.read_csv(HALOS_CSV, dtype={"source_id": str, "bound_wide_nbr_dr3_sid": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
        if len(ex) >= len(df_hosts):
            _log(f"[Stage 2] Using cached {HALOS_CSV.name}: {len(ex):,} rows")
            return ex
    HALO_CHUNKS_DIR.mkdir(parents=True, exist_ok=True)
    _log(f"[Stage 2/6] Querying IRSA gaia_dr3_source <=30\" halos + bound 4th-body kinematics for {len(df_hosts):,} unique hosts...")
    meta: dict[str, tuple[float, float, float, float, float, float, float]] = {}
    targets: list[tuple[str, float, float]] = []
    for r in df_hosts.to_dict("records"):
        sid = str(r["source_id"]).strip()
        r16, d16 = propagate_ra_dec(
            to_finite_float(r["ra"]), to_finite_float(r["dec"]),
            to_finite_float(r["pmra"]), to_finite_float(r["pmdec"]),
            from_epoch_yr=GAIA_DR4_EPOCH_YEAR, to_epoch_yr=GAIA_DR3_EPOCH_YEAR,
        )
        if math.isfinite(r16) and math.isfinite(d16):
            targets.append((sid, float(r16), float(d16)))
            meta[sid] = (
                float(r16), float(d16), to_finite_float(r["phot_g_mean_mag"]),
                to_finite_float(r["parallax_mas"]), to_finite_float(r["parallax_err_mas"]),
                to_finite_float(r["pmra"]), to_finite_float(r["pmdec"]),
            )
    adql = (
        "SELECT u.sid_str, g.source_id AS nb_sid, g.ra AS nb_ra, g.dec AS nb_dec, "
        "g.phot_g_mean_mag AS nb_g, g.parallax AS nb_plx, g.parallax_error AS nb_plx_err, "
        "g.pmra AS nb_pmra, g.pmdec AS nb_pmdec "
        "FROM gaia_dr3_source g, TAP_UPLOAD.mytab u "
        "WHERE 1=CONTAINS(POINT('ICRS', g.ra, g.dec), CIRCLE('ICRS', u.ra_u, u.dec_u, 0.0083333))"
    )
    rank_map = {"CLEAN_ISOLATED": 0, "BRIGHT_STAR_HALO_GLARE_30ARC": 1, "GAIA_WING_BLEND_6ARC": 2, "GAIA_NEIGHBOR_BLEND_2P5ARC": 3}
    bs = 250
    batches = [(bi, targets[st : st + bs]) for bi, st in enumerate(range(0, len(targets), bs))]

    def _run_batch(bi: int, chunk: list[tuple[str, float, float]]) -> Path:
        cp = HALO_CHUNKS_DIR / f"halos_{bi:04d}.csv"
        if cp.exists() and cp.stat().st_size > 20:
            return cp
        nb_df = _irsa_tap_upload_with_split(chunk, adql, maxrec=500_000, split_threshold=450_000, label=f"halos_{bi:04d}", timeout_s=240)
        grouped = {str(k): v for k, v in nb_df.groupby("sid_str")} if len(nb_df) else {}
        out_rows = []
        for sid0, ra0, dec0 in chunk:
            _, _, g0, hplx, hpe, hpmra, hpmdec = meta[sid0]
            grp = grouped.get(sid0)
            nearest_sep = nearest_g = bright_sep = bright_g = float("nan")
            worst_cls, worst_rank, n_nbr = "CLEAN_ISOLATED", 0, 0
            bound_flag = False
            bound_sid = ""
            bound_sep = bound_au = bound_dv = float("nan")
            if grp is not None and len(grp):
                for nr_r in grp.to_dict("records"):
                    nb_sid = str(nr_r.get("nb_sid", "") or "").strip()
                    nr, nd, ng = to_finite_float(nr_r.get("nb_ra")), to_finite_float(nr_r.get("nb_dec")), to_finite_float(nr_r.get("nb_g"))
                    if not (math.isfinite(nr) and math.isfinite(nd)):
                        continue
                    sep = float(angular_sep_arcsec(ra0, dec0, nr, nd))
                    if is_self_match_neighbor(sid0, g0, nb_sid, ng, sep):
                        continue
                    n_nbr += 1
                    if not math.isfinite(nearest_sep) or sep < nearest_sep:
                        nearest_sep, nearest_g = sep, ng
                    if math.isfinite(ng) and (not math.isfinite(bright_g) or ng < bright_g):
                        bright_g, bright_sep = ng, sep
                    cls = classify_bright_halo_contamination(g0, sep, ng)
                    if rank_map.get(cls, 0) > worst_rank:
                        worst_rank, worst_cls = rank_map[cls], cls
                    # Wide bound 4th-body kinematic check.
                    wb = evaluate_resolved_bound_wide_companion(
                        host_plx_mas=hplx, host_plx_err_mas=hpe, host_pmra=hpmra, host_pmdec=hpmdec,
                        nb_sep_arcsec=sep, nb_plx_mas=nr_r.get("nb_plx"), nb_plx_err_mas=nr_r.get("nb_plx_err"),
                        nb_pmra=nr_r.get("nb_pmra"), nb_pmdec=nr_r.get("nb_pmdec"),
                    )
                    if wb["is_bound_wide_companion"] and ((not bound_flag) or (sep < bound_sep)):
                        bound_flag = True
                        bound_sid = nb_sid
                        bound_sep = sep
                        bound_au = wb["wide_proj_sep_au"]
                        bound_dv = wb["wide_dv_tan_kms"]
            out_rows.append({
                "source_id": sid0,
                "n_dr3_neighbors_30arc": n_nbr,
                "nearest_nbr_arcsec": nearest_sep,
                "nearest_nbr_gmag": nearest_g,
                "brightest_nbr_arcsec": bright_sep,
                "brightest_nbr_gmag": bright_g,
                "halo_class": worst_cls,
                "has_resolved_bound_wide_companion_30arc": bound_flag,
                "bound_wide_nbr_dr3_sid": bound_sid,
                "bound_wide_sep_arcsec": bound_sep,
                "bound_wide_proj_sep_au": bound_au,
                "bound_wide_dv_tan_kms": bound_dv,
            })
        pd.DataFrame(out_rows).to_csv(cp, index=False, encoding="utf-8")
        return cp

    done = 0
    with ThreadPoolExecutor(max_workers=2) as ex:
        futs = [ex.submit(_run_batch, bi, ch) for bi, ch in batches]
        for fut in as_completed(futs):
            fut.result()
            done += 1
            if done % 15 == 0 or done == len(batches):
                _log(f"  [Stage 2] Halos progress: {done}/{len(batches)} batches")

    parts = [pd.read_csv(HALO_CHUNKS_DIR / f"halos_{bi:04d}.csv", dtype={"source_id": str, "bound_wide_nbr_dr3_sid": str}, keep_default_na=False, na_values=SAFE_NA_VALUES) for bi, _ in batches]
    out = pd.concat(parts, ignore_index=True).drop_duplicates("source_id")
    out.to_csv(HALOS_CSV, index=False, encoding="utf-8")
    _log(f"[Stage 2] Saved {HALOS_CSV.name}: {len(out):,} rows (bound_4th={int(out['has_resolved_bound_wide_companion_30arc'].sum()):,})")
    return out


def _vot_cell_str(val: Any) -> str:
    if val is None or isinstance(val, np.ma.core.MaskedConstant):
        return ""
    if isinstance(val, (bytes, np.bytes_)):
        return val.decode("utf-8", errors="replace").strip()
    if isinstance(val, (float, np.floating)):
        return "" if not math.isfinite(float(val)) else str(val)
    return str(val).strip()


def _heasarc_vsx_tap_upload_with_split(chunk: list[tuple[str, float, float]], *, maxrec: int = 50_000, split_threshold: int = 45_000, label: str = "vsx", timeout_s: int = 180) -> list[dict[str, Any]]:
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
    adql = (
        "SELECT u.sid_str AS sid_str, v.name AS vsx_name, v.variability_type AS vsx_type, "
        "v.period AS vsx_period_d, v.ra AS vsx_ra, v.dec AS vsx_dec "
        "FROM aavsovsx v, TAP_UPLOAD.mytab u "
        "WHERE 1=CONTAINS(POINT('ICRS', v.ra, v.dec), CIRCLE('ICRS', u.ra_u, u.dec_u, 0.00083333))"
    )
    raw_bytes = b""
    last_exc: Exception | None = None
    for attempt in range(1, 7):
        try:
            resp = requests.post(
                HEASARC_TAP_URL,
                data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "votable", "MAXREC": str(maxrec), "UPLOAD": "mytab,param:mytab", "QUERY": adql},
                files={"mytab": ("mytab.xml", vot_bytes, "application/x-votable+xml")},
                timeout=(20, timeout_s),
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
            return (
                _heasarc_vsx_tap_upload_with_split(chunk[:mid], maxrec=maxrec, split_threshold=split_threshold, label=f"{label}_L", timeout_s=timeout_s)
                + _heasarc_vsx_tap_upload_with_split(chunk[mid:], maxrec=maxrec, split_threshold=split_threshold, label=f"{label}_R", timeout_s=timeout_s)
            )
        raise RuntimeError(f"[{label}] HEASARC failed: {last_exc}")
    try:
        vt = Table.read(io.BytesIO(raw_bytes), format="votable")
    except ValueError as exc:
        txt_all = raw_bytes.decode("utf-8", errors="replace")
        if "<VOTABLE" in txt_all.upper() and "No table found" in str(exc):
            return []
        raise
    if len(vt) >= split_threshold and len(chunk) > 1:
        mid = len(chunk) // 2
        return (
            _heasarc_vsx_tap_upload_with_split(chunk[:mid], maxrec=maxrec, split_threshold=split_threshold, label=f"{label}_L", timeout_s=timeout_s)
            + _heasarc_vsx_tap_upload_with_split(chunk[mid:], maxrec=maxrec, split_threshold=split_threshold, label=f"{label}_R", timeout_s=timeout_s)
        )
    lm = {n.lower(): n for n in vt.colnames}
    c_sid = next((lm[k] for k in ("sid_str", "u_sid_str") if k in lm), "")
    c_name = next((lm[k] for k in ("vsx_name", "v_name", "name") if k in lm), "")
    c_type = next((lm[k] for k in ("vsx_type", "v_variability_type", "variability_type") if k in lm), "")
    c_per = next((lm[k] for k in ("vsx_period_d", "v_period", "period") if k in lm), "")
    c_ra = next((lm[k] for k in ("vsx_ra", "v_ra", "ra") if k in lm), "")
    c_dec = next((lm[k] for k in ("vsx_dec", "v_dec", "dec") if k in lm), "")
    return [
        {
            "sid_str": _vot_cell_str(row[c_sid]),
            "vsx_name": _vot_cell_str(row[c_name]),
            "vsx_type": _vot_cell_str(row[c_type]) if c_type else "",
            "vsx_period_d": to_finite_float(row[c_per]) if c_per else float("nan"),
            "vsx_ra": to_finite_float(row[c_ra]),
            "vsx_dec": to_finite_float(row[c_dec]),
        }
        for row in vt
    ]


def _stage3_fetch_allwise_and_vsx(df_hosts: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    if ALLWISE_CSV.exists() and ALLWISE_CSV.stat().st_size > 50_000:
        df_aw = pd.read_csv(ALLWISE_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
        _log(f"[Stage 3a] Using cached {ALLWISE_CSV.name}: {len(df_aw):,} rows")
    else:
        _log(f"[Stage 3a/6] Querying IRSA allwise_p3as_psd (<=3.0\" at 2010.5) for {len(df_hosts):,} unique hosts...")
        aw_targets = []
        for r in df_hosts.to_dict("records"):
            sid = str(r["source_id"]).strip()
            r10, d10 = propagate_ra_dec(
                to_finite_float(r["ra"]), to_finite_float(r["dec"]),
                to_finite_float(r["pmra"]), to_finite_float(r["pmdec"]),
                from_epoch_yr=GAIA_DR4_EPOCH_YEAR, to_epoch_yr=UNWISE_EPOCH_YR,
            )
            if math.isfinite(r10) and math.isfinite(d10):
                aw_targets.append((sid, float(r10), float(d10)))
        adql = (
            "SELECT u.sid_str, w.designation, w.w1mpro, w.w2mpro, w.w3mpro, w.j_m_2mass, w.h_m_2mass, w.k_m_2mass, "
            "w.ra AS w_ra, w.dec AS w_dec "
            "FROM allwise_p3as_psd w, TAP_UPLOAD.mytab u "
            "WHERE 1=CONTAINS(POINT('ICRS', w.ra, w.dec), CIRCLE('ICRS', u.ra_u, u.dec_u, 0.00083333))"
        )
        aw_rows = []
        bs = 2000
        for bi, st in enumerate(range(0, len(aw_targets), bs)):
            ch = aw_targets[st : st + bs]
            dfb = _irsa_tap_upload_with_split(ch, adql, maxrec=50_000, split_threshold=45_000, label=f"allwise_{bi:03d}", timeout_s=240)
            grouped = {str(k): v for k, v in dfb.groupby("sid_str")} if len(dfb) else {}
            for sid, r0, d0 in ch:
                grp = grouped.get(sid)
                best, best_sep = None, 999.0
                if grp is not None and len(grp):
                    for wr in grp.to_dict("records"):
                        sep = float(angular_sep_arcsec(r0, d0, to_finite_float(wr.get("w_ra")), to_finite_float(wr.get("w_dec"))))
                        if math.isfinite(sep) and sep < best_sep:
                            best_sep, best = sep, wr
                if best is not None:
                    aw_rows.append({
                        "source_id": sid, "allwise_id": str(best.get("designation", "") or ""),
                        "allwise_w1": to_finite_float(best.get("w1mpro")), "allwise_w2": to_finite_float(best.get("w2mpro")),
                        "allwise_w3": to_finite_float(best.get("w3mpro")), "allwise_sep_arcsec": best_sep,
                    })
                else:
                    aw_rows.append({"source_id": sid, "allwise_id": "", "allwise_w1": float("nan"), "allwise_w2": float("nan"), "allwise_w3": float("nan"), "allwise_sep_arcsec": float("nan")})
            _log(f"  [Stage 3a] AllWISE {min(st+bs, len(aw_targets)):,}/{len(aw_targets):,}")
        df_aw = pd.DataFrame(aw_rows).drop_duplicates("source_id")
        df_aw.to_csv(ALLWISE_CSV, index=False, encoding="utf-8")

    if VSX_CSV.exists() and VSX_CSV.stat().st_size > 50_000:
        df_vsx = pd.read_csv(VSX_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
        _log(f"[Stage 3b] Using cached {VSX_CSV.name}: {len(df_vsx):,} rows")
    else:
        VSX_CHUNKS_DIR.mkdir(parents=True, exist_ok=True)
        _log(f"[Stage 3b/6] Querying NASA HEASARC aavsovsx (<=3.0\" J2000, batch=800, 2 workers) for {len(df_hosts):,} unique hosts...")
        j2k = []
        for r in df_hosts.to_dict("records"):
            sid = str(r["source_id"]).strip()
            rj, dj = propagate_ra_dec(
                to_finite_float(r["ra"]), to_finite_float(r["dec"]),
                to_finite_float(r["pmra"]), to_finite_float(r["pmdec"]),
                from_epoch_yr=GAIA_DR4_EPOCH_YEAR, to_epoch_yr=J2000_EPOCH_YEAR,
            )
            if math.isfinite(rj) and math.isfinite(dj):
                j2k.append((sid, float(rj), float(dj)))
        bs = 800
        batches = [(bi, j2k[st : st + bs]) for bi, st in enumerate(range(0, len(j2k), bs))]

        def _run_vsx(bi: int, chunk: list[tuple[str, float, float]]) -> Path:
            cp = VSX_CHUNKS_DIR / f"vsx_{bi:04d}.csv"
            if cp.exists() and cp.stat().st_size > 20:
                return cp
            raw_m = _heasarc_vsx_tap_upload_with_split(chunk, label=f"vsx_{bi:04d}")
            by_sid: dict[str, list[dict[str, Any]]] = {}
            for m in raw_m:
                by_sid.setdefault(m["sid_str"], []).append(m)
            rows = []
            for sid, cr, cd in chunk:
                scored = []
                for m in by_sid.get(sid, []):
                    sa = float(angular_sep_arcsec(cr, cd, to_finite_float(m["vsx_ra"]), to_finite_float(m["vsx_dec"])))
                    if math.isfinite(sa) and sa <= 3.0:
                        vp = classify_vsx_provenance(str(m.get("vsx_name", "") or ""))
                        scored.append((0 if vp == "VSX_INDEPENDENT" else 1, sa, vp, m))
                if not scored:
                    rows.append({"source_id": sid, "vsx_name": "", "vsx_type": "", "vsx_period_d": float("nan"), "vsx_sep_arcsec": float("nan"), "vsx_provenance": "NOT_IN_VSX"})
                else:
                    scored.sort(key=lambda x: (x[0], x[1]))
                    _, sb, vpb, mb = scored[0]
                    rows.append({"source_id": sid, "vsx_name": str(mb.get("vsx_name", "") or ""), "vsx_type": str(mb.get("vsx_type", "") or ""), "vsx_period_d": to_finite_float(mb.get("vsx_period_d")), "vsx_sep_arcsec": sb, "vsx_provenance": vpb})
            pd.DataFrame(rows).to_csv(cp, index=False, encoding="utf-8")
            return cp

        done = 0
        with ThreadPoolExecutor(max_workers=2) as ex:
            futs = [ex.submit(_run_vsx, bi, ch) for bi, ch in batches]
            for fut in as_completed(futs):
                fut.result()
                done += 1
                if done % 5 == 0 or done == len(batches):
                    _log(f"  [Stage 3b] HEASARC VSX progress: {done}/{len(batches)} batches")
        parts = [pd.read_csv(VSX_CHUNKS_DIR / f"vsx_{bi:04d}.csv", dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES) for bi, _ in batches]
        df_vsx = pd.concat(parts, ignore_index=True).drop_duplicates("source_id")
        df_vsx.to_csv(VSX_CSV, index=False, encoding="utf-8")
        _log(f"[Stage 3b] Saved {VSX_CSV.name}: {len(df_vsx):,} rows ({int((df_vsx['vsx_provenance']=='VSX_INDEPENDENT').sum()):,} VSX_INDEPENDENT)")
    return df_aw, df_vsx


def _stage4_fetch_neowise_metrics(df_hosts: pd.DataFrame, df_aw: pd.DataFrame) -> pd.DataFrame:
    if NEO_METRICS_CSV.exists() and NEO_METRICS_CSV.stat().st_size > 100_000:
        ex = pd.read_csv(NEO_METRICS_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
        if len(ex) >= len(df_hosts):
            _log(f"[Stage 4] Using cached {NEO_METRICS_CSV.name}: {len(ex):,} rows")
            return ex
    NEO_CHUNKS_DIR.mkdir(parents=True, exist_ok=True)
    aw1_map = dict(zip(df_aw["source_id"].astype(str).str.strip(), pd.to_numeric(df_aw["allwise_w1"], errors="coerce")))
    meta: dict[str, tuple[float, float, float, float, float]] = {}
    targets: list[tuple[str, float, float]] = []
    for r in df_hosts.to_dict("records"):
        sid = str(r["source_id"]).strip()
        ra, dec = to_finite_float(r["ra"]), to_finite_float(r["dec"])
        if math.isfinite(ra) and math.isfinite(dec):
            targets.append((sid, ra, dec))
            meta[sid] = (ra, dec, to_finite_float(r["pmra"]), to_finite_float(r["pmdec"]), to_finite_float(aw1_map.get(sid)))
    adql = (
        "SELECT u.sid_str, n.ra, n.dec, n.mjd, n.w1mpro, n.w1sigmpro, n.w2mpro, n.w2sigmpro, "
        "n.qual_frame, n.qi_fact, n.saa_sep, n.moon_masked, n.cc_flags "
        "FROM neowiser_p1bs_psd n, TAP_UPLOAD.mytab u "
        "WHERE 1=CONTAINS(POINT('ICRS', n.ra, n.dec), CIRCLE('ICRS', u.ra_u, u.dec_u, 0.0016667))"
    )
    bs = 100
    batches = [(bi, targets[st : st + bs]) for bi, st in enumerate(range(0, len(targets), bs))]
    _log(f"[Stage 4/6] Fetching all-sky NEOWISE-R metrics in {len(batches)} batches (batch={bs}, MAXREC=500k, 3 workers)...")

    def _run_neo(bi: int, chunk: list[tuple[str, float, float]]) -> Path:
        cp = NEO_CHUNKS_DIR / f"neo_chunk_{bi:04d}.csv"
        if cp.exists() and cp.stat().st_size > 20:
            return cp
        dfb = _irsa_tap_upload_with_split(chunk, adql, maxrec=500_000, split_threshold=450_000, label=f"neo_{bi:04d}", timeout_s=300)
        grouped = {str(k): v for k, v in dfb.groupby("sid_str")} if len(dfb) else {}
        rows = []
        for sid, ra, dec in chunk:
            _, _, pmra, pmdec, aw1 = meta[sid]
            grp = grouped.get(sid)
            res = compute_neowise_visit_metrics(
                grp if grp is not None else pd.DataFrame(),
                ra_deg=ra, dec_deg=dec,
                pmra_masyr=pmra if math.isfinite(pmra) else 0.0,
                pmdec_masyr=pmdec if math.isfinite(pmdec) else 0.0,
                ref_epoch_yr=GAIA_DR4_EPOCH_YEAR,
                max_sep_arcsec=3.0,
                allwise_w1=aw1,
            )
            rows.append({"source_id": sid, **res})
        pd.DataFrame(rows).to_csv(cp, index=False, encoding="utf-8")
        return cp

    done = 0
    with ThreadPoolExecutor(max_workers=3) as ex:
        futs = [ex.submit(_run_neo, bi, ch) for bi, ch in batches]
        for fut in as_completed(futs):
            fut.result()
            done += 1
            if done % 15 == 0 or done == len(batches):
                _log(f"  [Stage 4] NEOWISE progress: {done}/{len(batches)} batches")
    parts = [pd.read_csv(NEO_CHUNKS_DIR / f"neo_chunk_{bi:04d}.csv", dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES) for bi, _ in batches]
    out = pd.concat(parts, ignore_index=True).drop_duplicates("source_id")
    out.to_csv(NEO_METRICS_CSV, index=False, encoding="utf-8")
    _log(f"[Stage 4] Saved {NEO_METRICS_CSV.name}: {len(out):,} rows")
    return out


def _index_local_ztf_caches() -> dict[str, Path]:
    cache: dict[str, Path] = {}
    for cdir in sorted(REPO_ROOT.glob("c0*")):
        if not cdir.is_dir():
            continue
        raw_d = cdir / "data" / "raw"
        if not raw_d.is_dir():
            continue
        for zdir in raw_d.glob("ztf*"):
            if not zdir.is_dir():
                continue
            for fp in zdir.rglob("*"):
                if fp.is_file() and fp.suffix.lower() in (".json", ".csv") and fp.stat().st_size > 15:
                    sid = fp.stem.strip()
                    if sid.isdigit() and len(sid) >= 15 and sid not in cache:
                        cache[sid] = fp
    return cache


def _ztf_shard_path(sid: str) -> Path:
    return ZTF_DIR / f"s_{sid[-2:]}" / f"{sid}.json"


def _download_one_ztf(args: tuple[str, float, float, float]) -> str:
    sid, ra21, dec21, rad_arcsec = args
    dst = _ztf_shard_path(sid)
    if dst.exists() and dst.stat().st_size >= 15:
        return "hit"
    dst.parent.mkdir(parents=True, exist_ok=True)
    for attempt in range(1, 5):
        try:
            r = requests.get(SNAD_ZTF_URL, params={"ra": f"{ra21:.6f}", "dec": f"{dec21:.6f}", "radius_arcsec": f"{rad_arcsec:.2f}"}, timeout=(10, 35))
            if r.status_code in (429, 500, 502, 503, 504):
                time.sleep(2.5 * attempt)
                continue
            if r.status_code == 404:
                dst.write_text("{}", encoding="utf-8")
                return "empty"
            r.raise_for_status()
            txt = r.content.decode("utf-8", errors="replace").strip()
            dst.write_text(txt if txt else "{}", encoding="utf-8")
            return "ok"
        except Exception:
            time.sleep(2.0 * attempt)
    return "err"


def _sweep_ztf_batch(tasks: list[tuple[str, str, float, float, float, float]]) -> list[dict[str, Any]]:
    out = []
    for sid, path_str, ra, dec, p_in_d, p_out_d in tasks:
        df_lc = load_ztf_curve_any(Path(path_str), ra, dec)
        res = analyze_ztf_multiple_curve(df_lc, p_in_d=p_in_d, p_out_d=p_out_d, seed=int(sid[-6:]) if sid[-6:].isdigit() else 42)
        out.append({"source_id": sid, **res})
    return out


def _stage5_and_6_ztf(df_hosts: pd.DataFrame) -> tuple[pd.DataFrame, dict[str, int]]:
    if ZTF_METRICS_CSV.exists() and ZTF_METRICS_CSV.stat().st_size > 50_000:
        ex = pd.read_csv(ZTF_METRICS_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
        _log(f"[Stage 5/6] Using cached {ZTF_METRICS_CSV.name}: {len(ex):,} rows")
        return ex, {"ztf_cache_hits": 0, "ztf_downloaded": 0, "ztf_errors": 0}
    ZTF_DIR.mkdir(parents=True, exist_ok=True)
    ZTF_CHUNKS_DIR.mkdir(parents=True, exist_ok=True)
    cache_idx = _index_local_ztf_caches()
    _log(f"[Stage 5/6] Indexed {len(cache_idx):,} local ZTF .csv/.json curves across c001..c023.")

    ztf_eligible = []
    dl_todo = []
    n_hit = 0
    for r in df_hosts.to_dict("records"):
        sid = str(r["source_id"]).strip()
        dec, g_mag = to_finite_float(r["dec"]), to_finite_float(r["phot_g_mean_mag"])
        if not (math.isfinite(dec) and dec > -28.0 and math.isfinite(g_mag) and g_mag >= 12.5):
            continue
        dr3_s = str(r.get("matched_dr3_sid", "") or "").strip()
        hit_p = cache_idx.get(sid) or (cache_idx.get(dr3_s) if dr3_s else None)
        if hit_p is None:
            sp = _ztf_shard_path(sid)
            if sp.exists() and sp.stat().st_size >= 15:
                hit_p = sp
        if hit_p is not None:
            n_hit += 1
            ztf_eligible.append((sid, str(hit_p), to_finite_float(r["ra"]), dec, to_finite_float(r["p_in_d"]), to_finite_float(r["p_out_d"])))
        else:
            r21, d21 = propagate_ra_dec(
                to_finite_float(r["ra"]), dec, to_finite_float(r["pmra"]), to_finite_float(r["pmdec"]),
                from_epoch_yr=GAIA_DR4_EPOCH_YEAR, to_epoch_yr=ZTF_EPOCH_YR,
            )
            pm = to_finite_float(r["pm_tot_masyr"])
            dl_todo.append((sid, float(r21), float(d21), 2.5 if (math.isfinite(pm) and pm > 100.0) else 1.8))
            ztf_eligible.append((sid, str(_ztf_shard_path(sid)), to_finite_float(r["ra"]), dec, to_finite_float(r["p_in_d"]), to_finite_float(r["p_out_d"])))

    _log(f"  ZTF eligible (dec>-28, G>=12.5): {len(ztf_eligible):,} | cache hits: {n_hit:,} | to download: {len(dl_todo):,}")
    n_ok = n_err = 0
    if dl_todo:
        with ThreadPoolExecutor(max_workers=ZTF_DL_WORKERS) as ex:
            futs = [ex.submit(_download_one_ztf, t) for t in dl_todo]
            done = 0
            for fut in as_completed(futs):
                st = fut.result()
                done += 1
                if st in ("ok", "empty", "hit"):
                    n_ok += 1
                else:
                    n_err += 1
                if done % 500 == 0 or done == len(dl_todo):
                    _log(f"  [Stage 5] ZTF download {done:,}/{len(dl_todo):,} (ok={n_ok:,}, err={n_err:,})")

    bs = 500
    batches = [(bi, ztf_eligible[st : st + bs]) for bi, st in enumerate(range(0, len(ztf_eligible), bs))]
    to_submit = [(bi, ch, ZTF_CHUNKS_DIR / f"ztf_m_{bi:04d}.csv") for bi, ch in batches if not (ZTF_CHUNKS_DIR / f"ztf_m_{bi:04d}.csv").exists() or (ZTF_CHUNKS_DIR / f"ztf_m_{bi:04d}.csv").stat().st_size <= 20]
    _log(f"[Stage 6/6] Running {CPU_WORKERS}-worker ZTF CPU sweep over {len(ztf_eligible):,} stars ({len(to_submit)} new chunks)...")
    if to_submit:
        with ProcessPoolExecutor(max_workers=CPU_WORKERS) as pool:
            fmap = {pool.submit(_sweep_ztf_batch, ch): (bi, cp) for bi, ch, cp in to_submit}
            done = 0
            for fut in as_completed(fmap):
                bi, cp = fmap[fut]
                pd.DataFrame(fut.result()).to_csv(cp, index=False, encoding="utf-8")
                done += 1
                if done % 4 == 0 or done == len(to_submit):
                    _log(f"  [Stage 6] CPU sweep {done}/{len(to_submit)} chunks")
    parts = [pd.read_csv(ZTF_CHUNKS_DIR / f"ztf_m_{bi:04d}.csv", dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES) for bi, _ in batches]
    out = pd.concat(parts, ignore_index=True).drop_duplicates("source_id") if parts else pd.DataFrame(columns=["source_id"])
    out.to_csv(ZTF_METRICS_CSV, index=False, encoding="utf-8")
    _log(f"[Stage 6] Saved {ZTF_METRICS_CSV.name}: {len(out):,} rows (eclipses={int(out['ztf_eclipse_flag'].sum()) if len(out) else 0:,})")
    return out, {"ztf_cache_hits": n_hit, "ztf_downloaded": n_ok, "ztf_errors": n_err}


def main() -> None:
    t0 = time.monotonic()
    PROC_DIR.mkdir(parents=True, exist_ok=True)
    _log("=== Color #24 Phase 1 START (All-Sky Gaia DR4 Multiple Orbits & Triples) ===")

    df_base = _stage1_fetch_and_assemble()
    df_hosts = df_base.drop_duplicates("source_id").reset_index(drop=True)
    df_halos = _stage2_fetch_irsa_halos_and_wide_companions(df_hosts)
    df_aw, df_vsx = _stage3_fetch_allwise_and_vsx(df_hosts)
    df_neo = _stage4_fetch_neowise_metrics(df_hosts, df_aw)
    df_ztf, ztf_stats = _stage5_and_6_ztf(df_hosts)

    m = df_base.copy()
    for add_df in (df_halos, df_aw, df_vsx, df_neo, df_ztf):
        if len(add_df) == 0:
            continue
        a = add_df.copy()
        a["source_id"] = a["source_id"].astype(str).str.strip()
        drop_dup = [c for c in a.columns if c in m.columns and c != "source_id"]
        if drop_dup:
            a = a.drop(columns=drop_dup)
        m = m.merge(a, on="source_id", how="left")

    assert len(m) == len(df_base), f"Merge changed row count: {len(m)} vs {len(df_base)}"
    m.to_csv(PHASE1_CSV, index=False, encoding="utf-8")
    summary = sanitize_json({
        "n_solution_rows": int(len(m)),
        "n_unique_systems": int(m["source_id"].nunique()),
        "n_orphans_rescued": int((~m["in_gaia_source"].astype(bool)).sum()),
        "n_swapped_period_order": int(m["period_order_swapped"].astype(bool).sum()),
        "n_ztf_analyzed": int((pd.to_numeric(m.get("ztf_n_pts", 0), errors="coerce").fillna(0) >= 12).sum()),
        "n_neowise_vetted": int(m["neowise_ir_vetted"].fillna(False).astype(bool).sum()) if "neowise_ir_vetted" in m.columns else 0,
        "n_bound_wide_4th_body": int(m["has_resolved_bound_wide_companion_30arc"].fillna(False).astype(bool).sum()) if "has_resolved_bound_wide_companion_30arc" in m.columns else 0,
        "elapsed_s": round(time.monotonic() - t0, 1),
        **ztf_stats,
    })
    PHASE1_JSON.write_text(dumps_strict_json(summary), encoding="utf-8")
    _log(f"=== Color #24 Phase 1 DONE in {summary['elapsed_s']:.1f}s -> {PHASE1_CSV.name} ===")


if __name__ == "__main__":
    main()
