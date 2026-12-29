"""Phase 1 (Color #23): Fetch all-sky Gaia DR4 NSS dark-remnant tables & cross-survey data.

Audits 100% of ``gaiadr4.nss_masses WHERE m2_lower >= 1.2`` (all-sky) with:
- Stage 1: ESA Gaia DR4 ``async`` TAP server-side JOINs (explicit UTF-8, live ``TAP_SCHEMA.columns``
  intersection, hard retry, NO silent empty markers), orphan rescue via ``all_source_*``,
  deterministic solution routing & host-level sibling inventory.
- Stage 2: IRSA ``gaia_dr3_source`` ``<= 30"`` neighbor cones (``batch=250``, ``MAXREC=500000``,
  recursive split at ``>= 450,000`` rows).
- Stage 3: IRSA ``allwise_p3as_psd`` (``batch=2000``, epoch ``2010.5``) + VizieR ``B/vsx/vsx``
  (``batch=400``, ``VSX_INDEPENDENT`` prioritized over ``VSX_GAIA_AUTO``).
- Stage 4: IRSA ``neowiser_p1bs_psd`` (``batch=80``, ``MAXREC=500000``, recursive split,
  per-batch metrics checkpointed; raw frames kept only for ``m2_lower >= 2.2`` showcase stars).
- Stage 5: SNAD ZTF DR unclipped curve cache reuse (BOTH ``*.csv`` & ``*.json`` across
  ``c001``–``c022``) + sharded download ``s_{sid[-2:]}/{sid}.json`` for ``dec > -28, G >= 12.5``.
- Stage 6: Multi-process CPU sweep (24 workers, 500-star checkpoints) producing
  ``c023_phase1_raw_metrics.csv`` & ``phase1_summary.json``.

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

from dr4_nss_math import (
    ASTRO_SPECTRO_PRIORITY,
    ASTROMETRIC_PRIORITY,
    GAIA_DR3_EPOCH_YEAR,
    GAIA_DR4_EPOCH_YEAR,
    J2000_EPOCH_YEAR,
    SAFE_NA_VALUES,
    SB1_PRIORITY,
    SB2_ECLIPSER_TYPES,
    analyze_ztf_nss_curve,
    angular_sep_arcsec,
    classify_bright_halo_contamination,
    classify_vsx_provenance,
    compute_joint_rv_and_rvs_scatter_diagnostics,
    compute_neowise_visit_metrics,
    compute_nss_glare_and_roche_metrics,
    dumps_strict_json,
    evaluate_fluxratio_posterior,
    evaluate_sb1_missing_wobble,
    is_holl23_spurious_astrometric_scanangle,
    is_self_match_neighbor,
    load_ztf_curve_any,
    propagate_ra_dec,
    resolve_best_parallax_and_extinction,
    sanitize_json,
    thiele_innes_to_campbell,
    to_finite_float,
)

C23_ROOT = Path(__file__).resolve().parents[1]
REPO_ROOT = C23_ROOT.parent
RAW_DIR = C23_ROOT / "data" / "raw"
ESA_DIR = RAW_DIR / "esa"
HALO_CHUNKS_DIR = RAW_DIR / "halos_chunks"
VSX_CHUNKS_DIR = RAW_DIR / "vsx_chunks"
NEO_CHUNKS_DIR = RAW_DIR / "neowise_chunks"
NEO_SHOWCASE_DIR = RAW_DIR / "neowise_showcase"
ZTF_DIR = RAW_DIR / "ztf"
ZTF_CHUNKS_DIR = RAW_DIR / "ztf_metrics_chunks"
PROC_DIR = C23_ROOT / "data" / "processed"

ESA_ASYNC_URL = "https://gea.esac.esa.int/tap-server/tap/async"
IRSA_TAP_URL = "https://irsa.ipac.caltech.edu/TAP/sync"
HEASARC_TAP_URL = "https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync"
HARVARD_ASU_URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
SNAD_ZTF_URL = "https://db.ztf.snad.space/api/v3/data/latest/circle/full/json"

PROGRESS_LOG = PROC_DIR / "sweep_progress.log"
PHASE1_CSV = PROC_DIR / "c023_phase1_raw_metrics.csv"
PHASE1_JSON = PROC_DIR / "phase1_summary.json"
HOST_BASE_CSV = RAW_DIR / "c023_stage1_hosts_base.csv"
HALOS_CSV = RAW_DIR / "gaia_dr3_halos_c023.csv"
ALLWISE_CSV = RAW_DIR / "allwise_matches_c023.csv"
VSX_CSV = RAW_DIR / "vsx_matches_c023.csv"
NEO_METRICS_CSV = RAW_DIR / "neowise_metrics_c023.csv"
ZTF_METRICS_CSV = RAW_DIR / "ztf_metrics_c023.csv"

M2_SUBQUERY = "(SELECT DISTINCT source_id FROM gaiadr4.nss_masses WHERE m2_lower >= 1.2)"
UNWISE_EPOCH_YR = 2010.5
ZTF_EPOCH_YR = 2021.0
CPU_WORKERS = min(24, max(4, (os.cpu_count() or 8) - 2))
ZTF_DL_WORKERS = 8


def _log(msg: str) -> None:
    stamp = time.strftime("%Y-%m-%d %H:%M:%S")
    line = f"[{stamp}] {msg}"
    print(line, flush=True)
    PROC_DIR.mkdir(parents=True, exist_ok=True)
    with PROGRESS_LOG.open("a", encoding="utf-8") as fh:
        fh.write(line + "\n")


def _run_esa_async_utf8(query: str, label: str, max_retries: int = 10) -> str:
    """Submit ADQL to ESA DR4 async TAP and decode strictly as UTF-8."""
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
                _log(f"  [ESA] {label} submit HTTP {r.status_code} (attempt {attempt}/{max_retries}); sleep {wait:.0f}s")
                time.sleep(wait)
                continue
            r.raise_for_status()
            loc = r.headers.get("Location", "").strip()
            if not loc:
                raise RuntimeError(f"Missing Location header (HTTP {r.status_code})")
            t0 = time.monotonic()
            phase = "PENDING"
            while phase in ("PENDING", "QUEUED", "EXECUTING", "UNKNOWN"):
                time.sleep(3.5)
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


def _run_esa_count(table_name: str, where_clause: str, label: str) -> int:
    """Return exact server-side ``COUNT(*)`` for an ESA DR4 query (Trap #8 guard)."""
    q = f"SELECT COUNT(*) AS n FROM {table_name} t {where_clause}"
    txt = _run_esa_async_utf8(q, f"{label}_count", max_retries=8)
    lines = [ln.strip() for ln in txt.strip().splitlines() if ln.strip()]
    if len(lines) < 2:
        raise RuntimeError(f"COUNT(*) failed for {label}: {txt[:200]}")
    return int(float(lines[1].split(",")[0]))


def _fetch_esa_table_range(
    sel: str,
    table_name: str,
    where_clause: str,
    lo: int | None,
    hi: int | None,
    *,
    label: str,
    dtype_map: dict[str, Any],
) -> pd.DataFrame:
    """Fetch a ``source_id`` range slice recursively if ESA truncates at 50,000 rows."""
    extra = []
    if lo is not None:
        extra.append(f"t.source_id >= {lo}")
    if hi is not None:
        extra.append(f"t.source_id < {hi}")
    if extra:
        cond = " AND ".join(extra)
        ws = where_clause.strip()
        # Find top-level WHERE (paren depth == 0) so we never match WHERE inside M2_SUBQUERY!
        depth = 0
        outer_where_idx = -1
        wsu = ws.upper()
        for i, ch in enumerate(wsu):
            if ch == "(":
                depth += 1
            elif ch == ")":
                depth = max(0, depth - 1)
            elif depth == 0 and wsu.startswith("WHERE", i):
                prev_ok = (i == 0) or (not (wsu[i - 1].isalnum() or wsu[i - 1] == "_"))
                next_ok = (i + 5 == len(wsu)) or (not (wsu[i + 5].isalnum() or wsu[i + 5] == "_"))
                if prev_ok and next_ok:
                    outer_where_idx = i
                    break
        if outer_where_idx >= 0:
            head = ws[:outer_where_idx]
            tail = ws[outer_where_idx + 5 :].strip()
            wc = f"{head}WHERE ({tail}) AND {cond}"
        else:
            wc = f"{ws} WHERE {cond}"
    else:
        wc = where_clause
    q = f"SELECT {sel} FROM {table_name} t {wc}"
    txt = _run_esa_async_utf8(q, label, max_retries=10)
    df = pd.read_csv(io.StringIO(txt), dtype=dtype_map, keep_default_na=False, na_values=SAFE_NA_VALUES, low_memory=False)
    if len(df) >= 49_999 and lo is not None and hi is not None and (hi - lo) > 1000:
        mid = (lo + hi) // 2
        _log(f"  [ESA Trap#8] {label} hit {len(df):,} rows; splitting [{lo}, {hi}) at {mid}")
        left = _fetch_esa_table_range(sel, table_name, where_clause, lo, mid, label=f"{label}_L", dtype_map=dtype_map)
        right = _fetch_esa_table_range(sel, table_name, where_clause, mid, hi, label=f"{label}_R", dtype_map=dtype_map)
        return pd.concat([left, right], ignore_index=True)
    return df


def _fetch_esa_table_cached(
    key: str,
    table_name: str,
    desired_cols: list[str],
    where_clause: str,
    *,
    col_map: dict[str, set[str]],
    str_cols: tuple[str, ...] = ("source_id", "solution_id"),
) -> pd.DataFrame:
    """Fetch one ESA DR4 table (cached CSV in ``data/raw/esa/``) with exact ``COUNT(*)`` parity."""
    out_csv = ESA_DIR / f"{key}.csv"
    dtype_map = {c: str for c in str_cols}
    if out_csv.exists() and out_csv.stat().st_size > 20:
        df = pd.read_csv(out_csv, dtype=dtype_map, keep_default_na=False, na_values=SAFE_NA_VALUES, low_memory=False)
        _log(f"  [Stage 1 cache] {key}: {len(df):,} rows")
        return df

    avail = col_map.get(table_name.lower(), set())
    if desired_cols == ["*"]:
        sel = "*"
    else:
        kept = [c for c in desired_cols if (not avail) or (c.lower() in avail)]
        if "source_id" not in [c.lower() for c in kept] and ("source_id" in avail or not avail):
            kept.insert(0, "source_id")
        if not kept:
            raise RuntimeError(f"No matching columns found for {table_name} (desired={desired_cols[:5]})")
        sel = ", ".join(f"t.{c}" for c in kept)

    _log(f"  [Stage 1 ESA] Counting & fetching {key} ({table_name})...")
    t0 = time.monotonic()
    exp_n = _run_esa_count(table_name, where_clause, f"c023_{key}")
    if exp_n == 0:
        hdr = ",".join(desired_cols if desired_cols != ["*"] else ["source_id"]) + "\n"
        out_csv.write_text(hdr, encoding="utf-8")
        _log(f"  [Stage 1 ESA] Saved {key}: 0 rows (verified COUNT(*)=0)")
        return pd.read_csv(io.StringIO(hdr), dtype=dtype_map)

    if exp_n <= 45_000:
        df = _fetch_esa_table_range(sel, table_name, where_clause, None, None, label=f"c023_{key}", dtype_map=dtype_map)
    else:
        # Shard Gaia 64-bit source_id range across 4 buckets (max observed DR4 ID < 7e18).
        # Skip sharding on OR clauses (e.g. resolved_pair_orbit has tiny count anyway).
        bounds = [0, 2_000_000_000_000_000_000, 4_000_000_000_000_000_000, 5_500_000_000_000_000_000, 9_223_372_036_854_775_807]
        parts = []
        for si in range(len(bounds) - 1):
            p = _fetch_esa_table_range(
                sel, table_name, where_clause, bounds[si], bounds[si + 1],
                label=f"c023_{key}_s{si}", dtype_map=dtype_map,
            )
            parts.append(p)
        df = pd.concat(parts, ignore_index=True)

    if len(df) != exp_n:
        raise RuntimeError(f"Trap #8 COUNT(*) mismatch for {key}: got {len(df):,} rows vs expected {exp_n:,}!")
    df.to_csv(out_csv, index=False, encoding="utf-8")
    _log(f"  [Stage 1 ESA] Saved {key}: {len(df):,}/{exp_n:,} rows (verified exact COUNT(*), {len(df.columns)} cols, {time.monotonic()-t0:.1f}s)")
    return df


def _get_esa_schema_cols() -> dict[str, set[str]]:
    """Fetch live ``TAP_SCHEMA.columns`` for all ``gaiadr4`` tables we join (prevents SQL typos)."""
    cache = ESA_DIR / "_tap_schema_cols.json"
    if cache.exists() and cache.stat().st_size > 100:
        raw = json.loads(cache.read_text(encoding="utf-8"))
        return {k: set(v) for k, v in raw.items()}

    tables = (
        "gaiadr4.nss_masses",
        "gaiadr4.nss_two_body_orbit",
        "gaiadr4.nss_vim_fl",
        "gaiadr4.bh_two_body_orbit",
        "gaiadr4.rvs_two_body_orbit",
        "gaiadr4.resolved_pair_orbit",
        "gaiadr4.nss_resolved_pair",
        "gaiadr4.gaia_source",
        "gaiadr4.all_source_astrometry",
        "gaiadr4.all_source_photometry",
        "gaiadr4.ap_hot",
        "gaiadr4.ap_xp",
        "gaiadr4.ap_rvs",
        "gaiadr4.ap_emission",
        "gaiadr4.vari_long_period_variable",
        "gaiadr4.vari_eclipsing_binary",
        "gaiadr4.vari_rad_vel_statistics",
        "gaiadr4.spurious_signal",
        "gaiadr4.dr3_neighbourhood",
    )
    in_list = ",".join(f"'{t}'" for t in tables)
    q = f"SELECT table_name, column_name FROM TAP_SCHEMA.columns WHERE table_name IN ({in_list})"
    txt = _run_esa_async_utf8(q, "c023_tap_schema", max_retries=8)
    df = pd.read_csv(io.StringIO(txt), keep_default_na=False)
    cmap: dict[str, set[str]] = {}
    for tn, cn in zip(df["table_name"].astype(str), df["column_name"].astype(str)):
        cmap.setdefault(tn.strip().lower(), set()).add(cn.strip().lower())
    ESA_DIR.mkdir(parents=True, exist_ok=True)
    cache.write_text(json.dumps({k: sorted(v) for k, v in cmap.items()}, indent=2), encoding="utf-8")
    _log(f"  [Stage 1] Verified live TAP_SCHEMA.columns for {len(cmap)} tables.")
    return cmap


def _stage1_fetch_and_assemble() -> pd.DataFrame:
    """Fetch all ESA DR4 tables, rescue orphans, route solutions & build sibling inventory."""
    ESA_DIR.mkdir(parents=True, exist_ok=True)
    if HOST_BASE_CSV.exists() and HOST_BASE_CSV.stat().st_size > 1_000_000:
        df_b = pd.read_csv(
            HOST_BASE_CSV,
            dtype={"source_id": str, "solution_id": str, "matched_dr3_sid": str, "source_id_secondary": str},
            keep_default_na=False,
            na_values=SAFE_NA_VALUES,
            low_memory=False,
        )
        _log(f"[Stage 1] Using cached {HOST_BASE_CSV.name}: {len(df_b):,} rows / {df_b['source_id'].nunique():,} unique hosts")
        return df_b

    _log("[Stage 1/6] Fetching Gaia DR4 nss_masses (m2_lower >= 1.2) and 17 companion tables via ESA async TAP...")
    cmap = _get_esa_schema_cols()
    join_q = f"INNER JOIN {M2_SUBQUERY} s ON t.source_id = s.source_id"

    df_m = _fetch_esa_table_cached(
        "nss_masses_ge1p2",
        "gaiadr4.nss_masses",
        ["*"],
        "WHERE t.m2_lower >= 1.2",
        col_map=cmap,
    )
    df_m["source_id"] = df_m["source_id"].astype(str).str.strip()
    df_m["solution_id"] = df_m["solution_id"].astype(str).str.strip()
    _log(f"  Target universe: {len(df_m):,} solution rows / {df_m['source_id'].nunique():,} unique source_ids")

    df_orb = _fetch_esa_table_cached(
        "nss_two_body_orbit",
        "gaiadr4.nss_two_body_orbit",
        [
            "source_id", "solution_id", "solution_type", "subtype",
            "ra", "dec", "parallax", "parallax_error", "pmra", "pmdec",
            "period", "period_error", "eccentricity", "eccentricity_error",
            "semi_major_axis", "semi_major_axis_error", "inclination", "inclination_error",
            "a_thiele_innes", "b_thiele_innes", "f_thiele_innes", "g_thiele_innes",
            "semi_amplitude_primary", "semi_amplitude_primary_error",
            "significance", "gof", "bootstrap_probability", "rv_n_good_obs_primary",
            "rv_n_obs_primary", "mass_function", "g_luminosity_ratio", "tuwe",
            "astrometric_jitter", "flags",
        ],
        join_q,
        col_map=cmap,
    )
    df_gs = _fetch_esa_table_cached(
        "gaia_source",
        "gaiadr4.gaia_source",
        [
            "source_id", "ref_epoch", "ra", "dec", "l", "b",
            "parallax", "parallax_error", "pmra", "pmdec", "pm",
            "phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag", "bp_rp", "ruwe",
            "radial_velocity", "radial_velocity_error",
        ],
        join_q,
        col_map=cmap,
    )
    df_asa = _fetch_esa_table_cached(
        "all_source_astrometry",
        "gaiadr4.all_source_astrometry",
        ["source_id", "ref_epoch", "ra", "dec", "l", "b", "parallax", "parallax_error", "pmra", "pmdec", "pm", "ruwe", "in_gaia_source"],
        join_q,
        col_map=cmap,
    )
    df_asp = _fetch_esa_table_cached(
        "all_source_photometry",
        "gaiadr4.all_source_photometry",
        ["source_id", "phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag", "bp_rp"],
        join_q,
        col_map=cmap,
    )
    df_aphot = _fetch_esa_table_cached(
        "ap_hot",
        "gaiadr4.ap_hot",
        ["source_id", "ag_esphs", "ebpminrp_esphs", "teff_esphs", "logg_esphs", "flags_esphs"],
        join_q,
        col_map=cmap,
    )
    df_apxp = _fetch_esa_table_cached(
        "ap_xp",
        "gaiadr4.ap_xp",
        [
            "source_id", "ag_gspphot", "ebpminrp_gspphot", "teff_gspphot",
            "lum_flame", "radius_flame", "mass_flame", "ew_espels_halpha",
        ],
        join_q,
        col_map=cmap,
    )
    df_aprvs = _fetch_esa_table_cached(
        "ap_rvs",
        "gaiadr4.ap_rvs",
        ["source_id", "teff_gspspec", "radius_flame_spec", "lum_flame_spec", "mass_flame_spec", "logg_gspspec"],
        join_q,
        col_map=cmap,
    )
    df_apem = _fetch_esa_table_cached(
        "ap_emission",
        "gaiadr4.ap_emission",
        ["source_id", "classlabel_espels", "classprob_espels_bestar", "classprob_espels_pne"],
        join_q,
        col_map=cmap,
    )
    df_vlpv = _fetch_esa_table_cached(
        "vari_lpv",
        "gaiadr4.vari_long_period_variable",
        ["source_id"],
        join_q,
        col_map=cmap,
    )
    df_veb = _fetch_esa_table_cached(
        "vari_eb",
        "gaiadr4.vari_eclipsing_binary",
        ["source_id"],
        join_q,
        col_map=cmap,
    )
    df_vrvs = _fetch_esa_table_cached(
        "vari_rad_vel_statistics",
        "gaiadr4.vari_rad_vel_statistics",
        ["source_id", "num_selected_rv", "range_rv", "trimmed_range_rv", "std_dev_rv", "std_dev_over_rms_err_rv"],
        join_q,
        col_map=cmap,
    )
    df_spur = _fetch_esa_table_cached(
        "spurious_signal",
        "gaiadr4.spurious_signal",
        ["source_id", "astro_scanangle_sig35", "astro_scanangle_red_chi2", "phot_g_scanangle_sig24", "phot_g_scanangle_red_chi2"],
        join_q,
        col_map=cmap,
    )
    df_vim = _fetch_esa_table_cached(
        "nss_vim_fl",
        "gaiadr4.nss_vim_fl",
        ["source_id", "solution_id", "solution_type", "significance", "gof"],
        join_q,
        col_map=cmap,
    )
    df_bh = _fetch_esa_table_cached(
        "bh_two_body_orbit",
        "gaiadr4.bh_two_body_orbit",
        ["source_id", "confidence_level", "refute_reason", "notes", "tentative_parallax_bias"],
        join_q,
        col_map=cmap,
    )
    df_lia = _fetch_esa_table_cached(
        "rvs_two_body_orbit",
        "gaiadr4.rvs_two_body_orbit",
        ["source_id", "solution_id", "period", "period_error", "eccentricity", "semi_amplitude_primary", "semi_amplitude_primary_error", "bootstrap_probability", "significance"],
        join_q,
        col_map=cmap,
    )
    join_sec_q = f"INNER JOIN {M2_SUBQUERY} s ON t.source_id_secondary = s.source_id"
    _rpo_cols = ["source_id", "source_id_secondary", "period", "eccentricity", "inclination", "semi_major_axis", "parallax", "parallax_error", "gof", "flag"]
    df_rpo_1 = _fetch_esa_table_cached("resolved_pair_orbit_p1", "gaiadr4.resolved_pair_orbit", _rpo_cols, join_q, col_map=cmap, str_cols=("source_id", "source_id_secondary"))
    df_rpo_2 = _fetch_esa_table_cached("resolved_pair_orbit_p2", "gaiadr4.resolved_pair_orbit", _rpo_cols, join_sec_q, col_map=cmap, str_cols=("source_id", "source_id_secondary"))
    df_rpo = pd.concat([df_rpo_1, df_rpo_2], ignore_index=True).drop_duplicates(["source_id", "source_id_secondary"])

    _nrp_cols = [
        "source_id", "source_id_secondary", "solution_type",
        "parallax", "parallax_error",
        "gof_with_astrometric_jitter", "significance_of_additional_parameters",
        "separation", "separation_au",
    ]
    df_nrp_1 = _fetch_esa_table_cached("nss_resolved_pair_p1", "gaiadr4.nss_resolved_pair", _nrp_cols, join_q, col_map=cmap, str_cols=("source_id", "source_id_secondary"))
    df_nrp_2 = _fetch_esa_table_cached("nss_resolved_pair_p2", "gaiadr4.nss_resolved_pair", _nrp_cols, join_sec_q, col_map=cmap, str_cols=("source_id", "source_id_secondary"))
    df_nrp = pd.concat([df_nrp_1, df_nrp_2], ignore_index=True).drop_duplicates(["source_id", "source_id_secondary"])
    df_dr3n = _fetch_esa_table_cached(
        "dr3_neighbourhood",
        "gaiadr4.dr3_neighbourhood",
        ["source_id", "dr3_source_id", "angular_distance", "probable_match"],
        join_q,
        col_map=cmap,
        str_cols=("source_id", "dr3_source_id"),
    )

    # Index lookup tables by string source_id (Trap #11 safe).
    gs_map = {str(r["source_id"]).strip(): r for r in df_gs.to_dict("records")}
    asa_map = {str(r["source_id"]).strip(): r for r in df_asa.to_dict("records")}
    asp_map = {str(r["source_id"]).strip(): r for r in df_asp.to_dict("records")}
    aphot_map = {str(r["source_id"]).strip(): r for r in df_aphot.to_dict("records")}
    apxp_map = {str(r["source_id"]).strip(): r for r in df_apxp.to_dict("records")}
    aprvs_map = {str(r["source_id"]).strip(): r for r in df_aprvs.to_dict("records")}
    apem_map = {str(r["source_id"]).strip(): r for r in df_apem.to_dict("records")}
    vrvs_map = {str(r["source_id"]).strip(): r for r in df_vrvs.to_dict("records")}
    spur_map = {str(r["source_id"]).strip(): r for r in df_spur.to_dict("records")}
    bh_map = {str(r["source_id"]).strip(): r for r in df_bh.to_dict("records")}
    lpv_set = set(df_vlpv["source_id"].astype(str).str.strip())
    eb_set = set(df_veb["source_id"].astype(str).str.strip())
    vim_set = set(df_vim["source_id"].astype(str).str.strip())

    # Closest DR3 match <= 500 mas.
    dr3_best: dict[str, str] = {}
    if len(df_dr3n):
        df_dr3n["ang_num"] = pd.to_numeric(df_dr3n["angular_distance"], errors="coerce")
        df_dr3n_s = df_dr3n.loc[df_dr3n["ang_num"] <= 500.0].sort_values("ang_num")
        for sid, d3 in zip(df_dr3n_s["source_id"].astype(str).str.strip(), df_dr3n_s["dr3_source_id"].astype(str).str.strip()):
            if sid not in dr3_best and d3.isdigit():
                dr3_best[sid] = d3

    # Group orbital & LIA & resolved_pair rows per host.
    orb_by_sid: dict[str, list[dict[str, Any]]] = {}
    for r in df_orb.to_dict("records"):
        orb_by_sid.setdefault(str(r["source_id"]).strip(), []).append(r)
    lia_by_sid: dict[str, list[dict[str, Any]]] = {}
    for r in df_lia.to_dict("records"):
        lia_by_sid.setdefault(str(r["source_id"]).strip(), []).append(r)
    rpo_by_sid: dict[str, list[dict[str, Any]]] = {}
    for r in df_rpo.to_dict("records"):
        s1 = str(r.get("source_id", "")).strip()
        s2 = str(r.get("source_id_secondary", "")).strip()
        if s1:
            rpo_by_sid.setdefault(s1, []).append(r)
        if s2 and s2 != s1:
            rpo_by_sid.setdefault(s2, []).append(r)
    nrp_by_sid: dict[str, list[dict[str, Any]]] = {}
    for r in df_nrp.to_dict("records"):
        s1 = str(r.get("source_id", "")).strip()
        s2 = str(r.get("source_id_secondary", "")).strip()
        if s1:
            nrp_by_sid.setdefault(s1, []).append(r)
        if s2 and s2 != s1:
            nrp_by_sid.setdefault(s2, []).append(r)

    def _pick_by_prio(cands: list[dict[str, Any]], prio: tuple[str, ...]) -> dict[str, Any] | None:
        for st in prio:
            for c in cands:
                if str(c.get("solution_type", "")).strip() == st:
                    return c
        return None

    rows: list[dict[str, Any]] = []
    n_orphans = 0
    for mr in df_m.to_dict("records"):
        sid = str(mr["source_id"]).strip()
        sol_id = str(mr["solution_id"]).strip()
        cm = str(mr.get("combination_method", "")).strip().upper()
        orbs = orb_by_sid.get(sid, [])
        lias = lia_by_sid.get(sid, [])
        rpos = rpo_by_sid.get(sid, [])
        nrps = nrp_by_sid.get(sid, [])

        # Host-level sibling inventory (HIGH-2).
        all_types = {str(o.get("solution_type", "")).strip() for o in orbs}
        has_sb2_eb_puls = bool(all_types & SB2_ECLIPSER_TYPES) or ("Pulsation" in all_types)
        has_any_astrom = bool(all_types & set(ASTROMETRIC_PRIORITY)) or ("AstroSpectroSB1" in all_types)
        has_vim = sid in vim_set

        # Deterministic routing by combination_method.
        ast_row = _pick_by_prio(orbs, ASTROMETRIC_PRIORITY)
        sb1_row = _pick_by_prio(orbs, SB1_PRIORITY)
        asb_row = _pick_by_prio(orbs, ASTRO_SPECTRO_PRIORITY)
        vimo_row = _pick_by_prio(orbs, ("VIMO",))
        lia_row = lias[0] if lias else None
        rpo_row = rpos[0] if rpos else None
        nrp_row = nrps[0] if nrps else None

        primary_row: dict[str, Any] = {}
        rv_row: dict[str, Any] | None = None
        if cm == "ORBITAL_SB1_M1":
            primary_row = asb_row or ast_row or sb1_row or {}
            rv_row = sb1_row or asb_row
        elif cm == "ORBITAL_LIA_M1":
            primary_row = ast_row or asb_row or {}
            rv_row = lia_row or sb1_row
        elif cm == "SB1_M1":
            primary_row = sb1_row or asb_row or {}
            rv_row = sb1_row
        elif cm == "VIMO":
            primary_row = vimo_row or ast_row or {}
        elif cm == "PAIR_M1":
            if rpo_row is not None:
                primary_row = dict(rpo_row)
                if not primary_row.get("solution_type"):
                    primary_row["solution_type"] = "ResolvedPairOrbit"
                # Backfill significance missing from resolved_pair_orbit via nss_resolved_pair.
                if not math.isfinite(to_finite_float(primary_row.get("significance"))):
                    if nrp_row is not None and math.isfinite(to_finite_float(nrp_row.get("significance_of_additional_parameters"))):
                        primary_row["significance"] = nrp_row.get("significance_of_additional_parameters")
                    else:
                        rp_p = to_finite_float(primary_row.get("parallax"))
                        rp_e = to_finite_float(primary_row.get("parallax_error"))
                        rp_g = to_finite_float(primary_row.get("gof"))
                        if math.isfinite(rp_p) and math.isfinite(rp_e) and rp_e > 0.0 and (rp_p / rp_e) >= 5.0 and math.isfinite(rp_g):
                            primary_row["significance"] = float(rp_p / rp_e)
            elif nrp_row is not None:
                primary_row = {
                    "solution_type": str(nrp_row.get("solution_type", "") or "ResolvedPair"),
                    "parallax": nrp_row.get("parallax"),
                    "parallax_error": nrp_row.get("parallax_error"),
                    "gof": nrp_row.get("gof_with_astrometric_jitter"),
                    "significance": nrp_row.get("significance_of_additional_parameters"),
                }
            else:
                primary_row = ast_row or {}
        else:  # ORBITAL_M1 and default
            primary_row = ast_row or asb_row or (orbs[0] if orbs else {})
            rv_row = sb1_row or lia_row

        # Period consistency check between astrometric & RV halves (MEDIUM-2).
        p_ast = to_finite_float(ast_row.get("period")) if ast_row else float("nan")
        p_rv = to_finite_float(rv_row.get("period")) if rv_row else float("nan")
        p_mismatch = False
        if math.isfinite(p_ast) and p_ast > 0.0 and math.isfinite(p_rv) and p_rv > 0.0:
            if abs(p_ast - p_rv) / max(p_ast, p_rv) > 0.05:
                p_mismatch = True

        # Rescue orphan source_ids (in_gaia_source = False) via all_source_* BEFORE any dec cut.
        gs = gs_map.get(sid)
        asa = asa_map.get(sid) or {}
        asp = asp_map.get(sid) or {}
        in_gs = gs is not None
        if not in_gs:
            n_orphans += 1
            gs = {}

        ra = to_finite_float(gs.get("ra"))
        dec = to_finite_float(gs.get("dec"))
        if not math.isfinite(ra):
            ra = to_finite_float(asa.get("ra"))
        if not math.isfinite(dec):
            dec = to_finite_float(asa.get("dec"))
        if not math.isfinite(ra):
            ra = to_finite_float(primary_row.get("ra"))
        if not math.isfinite(dec):
            dec = to_finite_float(primary_row.get("dec"))

        pmra = to_finite_float(gs.get("pmra")) if math.isfinite(to_finite_float(gs.get("pmra"))) else to_finite_float(asa.get("pmra"))
        pmdec = to_finite_float(gs.get("pmdec")) if math.isfinite(to_finite_float(gs.get("pmdec"))) else to_finite_float(asa.get("pmdec"))
        pm_tot = math.hypot(pmra, pmdec) if (math.isfinite(pmra) and math.isfinite(pmdec)) else float("nan")
        glat = to_finite_float(gs.get("b")) if math.isfinite(to_finite_float(gs.get("b"))) else to_finite_float(asa.get("b"))
        ruwe = to_finite_float(gs.get("ruwe")) if math.isfinite(to_finite_float(gs.get("ruwe"))) else to_finite_float(asa.get("ruwe"))
        g_mag = to_finite_float(gs.get("phot_g_mean_mag")) if math.isfinite(to_finite_float(gs.get("phot_g_mean_mag"))) else to_finite_float(asp.get("phot_g_mean_mag"))
        bp_rp = to_finite_float(gs.get("bp_rp")) if math.isfinite(to_finite_float(gs.get("bp_rp"))) else to_finite_float(asp.get("bp_rp"))

        bh_r = bh_map.get(sid) or {}
        ref_raw = bh_r.get("refute_reason")
        ref_txt = "" if (ref_raw is None or (isinstance(ref_raw, float) and not math.isfinite(ref_raw))) else str(ref_raw).strip()
        if ref_txt.lower() in ("nan", "none", "null"):
            ref_txt = ""
        conf_v = to_finite_float(bh_r.get("confidence_level"))
        is_bh_refuted = bool(ref_txt) or (math.isfinite(conf_v) and int(round(conf_v)) == 3)
        bh_tpb = to_finite_float(bh_r.get("tentative_parallax_bias"))

        # Orbital parallax + extinction cascade (HIGH-4).
        px_res = resolve_best_parallax_and_extinction(
            orb_parallax=primary_row.get("parallax"),
            orb_parallax_error=primary_row.get("parallax_error"),
            gs_parallax=gs.get("parallax") if in_gs else asa.get("parallax"),
            gs_parallax_error=gs.get("parallax_error") if in_gs else asa.get("parallax_error"),
            phot_g_mean_mag=g_mag,
            bp_rp=bp_rp,
            glat_deg=glat,
            tentative_parallax_bias=bh_tpb,
            ap_hot_row=aphot_map.get(sid),
            ap_xp_row=apxp_map.get(sid),
            ap_rvs_row=aprvs_map.get(sid),
        )

        # Thiele-Innes fallback for a0 and inclination.
        a0 = to_finite_float(primary_row.get("semi_major_axis"))
        inc = to_finite_float(primary_row.get("inclination"))
        if (not math.isfinite(a0)) or (not math.isfinite(inc)):
            a_ti, i_ti = thiele_innes_to_campbell(
                primary_row.get("a_thiele_innes"),
                primary_row.get("b_thiele_innes"),
                primary_row.get("f_thiele_innes"),
                primary_row.get("g_thiele_innes"),
            )
            if not math.isfinite(a0):
                a0 = a_ti
            if not math.isfinite(inc):
                inc = i_ti

        per = to_finite_float(primary_row.get("period"))
        ecc = to_finite_float(primary_row.get("eccentricity"))
        k1 = to_finite_float(rv_row.get("semi_amplitude_primary")) if rv_row else to_finite_float(primary_row.get("semi_amplitude_primary"))
        k1_e = to_finite_float(rv_row.get("semi_amplitude_primary_error")) if rv_row else to_finite_float(primary_row.get("semi_amplitude_primary_error"))
        boot = to_finite_float(rv_row.get("bootstrap_probability")) if rv_row else to_finite_float(primary_row.get("bootstrap_probability"))
        n_rv_good = to_finite_float(rv_row.get("rv_n_good_obs_primary")) if rv_row else to_finite_float(primary_row.get("rv_n_good_obs_primary"))

        fr_res = evaluate_fluxratio_posterior(mr.get("fluxratio"), mr.get("fluxratio_lower"), mr.get("fluxratio_upper"))
        apem_r = apem_map.get(sid) or {}
        gl_res = compute_nss_glare_and_roche_metrics(
            abs_g_dered=px_res["abs_g_dered"],
            bp_rp_dered=px_res["bp_rp_dered"],
            m1_msun=to_finite_float(mr.get("m1")),
            m1_lower_msun=to_finite_float(mr.get("m1_lower")),
            m2_lower_msun=to_finite_float(mr.get("m2_lower")),
            period_d=per,
            combination_method=cm,
            teff_ap_k=px_res["teff_ap_k"],
            lum_ap_lsun=px_res["lum_ap_lsun"],
            rad_ap_rsun=px_res["rad_ap_rsun"],
            has_measured_extinction=px_res["has_measured_extinction"],
            bestar_prob=to_finite_float(apem_r.get("classprob_espels_bestar")),
            ew_espels_halpha=px_res["ew_espels_halpha"],
            eccentricity=ecc,
        )
        wob_res = evaluate_sb1_missing_wobble(
            combination_method=cm,
            has_any_astrom_orbit=has_any_astrom,
            period_d=per,
            parallax_mas=px_res["parallax_used_mas"],
            parallax_err_mas=px_res["parallax_err_used_mas"],
            ruwe=ruwe,
            m1_msun=to_finite_float(mr.get("m1")),
            m2_lower_msun=to_finite_float(mr.get("m2_lower")),
        )
        vrvs_r = vrvs_map.get(sid) or {}
        rv_diag = compute_joint_rv_and_rvs_scatter_diagnostics(
            combination_method=cm,
            period_d=per,
            eccentricity=ecc,
            semi_major_axis_mas=a0,
            semi_major_axis_err_mas=to_finite_float(primary_row.get("semi_major_axis_error")),
            inclination_deg=inc,
            inclination_err_deg=to_finite_float(primary_row.get("inclination_error")),
            parallax_mas=px_res["parallax_used_mas"],
            parallax_err_mas=px_res["parallax_err_used_mas"],
            k1_gaia_km_s=k1,
            k1_gaia_err_km_s=k1_e,
            rvs_range_km_s=to_finite_float(vrvs_r.get("range_rv")),
            rvs_std_km_s=to_finite_float(vrvs_r.get("std_dev_rv")),
            rvs_n_selected=int(to_finite_float(vrvs_r.get("num_selected_rv"))) if math.isfinite(to_finite_float(vrvs_r.get("num_selected_rv"))) else 0,
        )
        spur_r = spur_map.get(sid) or {}
        sp_sig = to_finite_float(spur_r.get("astro_scanangle_sig35"))
        sp_astro = to_finite_float(spur_r.get("astro_scanangle_red_chi2"))
        # Holl et al. (2023): genuine scan-angle artifacts have high sig AND low red_chi2 <= 25
        # without being dominated by the Keplerian orbit significance.
        spurious_flag = is_holl23_spurious_astrometric_scanangle(
            sp_sig, sp_astro, primary_row.get("significance"),
        )

        rows.append({
            "source_id": sid,
            "solution_id": sol_id,
            "matched_dr3_sid": dr3_best.get(sid, ""),
            "in_gaia_source": in_gs,
            "combination_method": cm,
            "matched_solution_type": str(primary_row.get("solution_type", "") or ""),
            "is_poor_astrom_orbit": str(primary_row.get("solution_type", "") or "") == "OrbitalPoorlyConstrained",
            "has_sibling_sb2_eb_or_puls": has_sb2_eb_puls,
            "has_any_astrom_orbit": has_any_astrom,
            "has_nss_vim_fl": has_vim,
            "in_bh_two_body_orbit": sid in bh_map,
            "bh_confidence_level": str(bh_r.get("confidence_level", "") or ""),
            "is_bh_table_refuted": is_bh_refuted,
            "in_vari_lpv": sid in lpv_set,
            "in_vari_eb": sid in eb_set,
            "spurious_astro_sig35": sp_sig,
            "spurious_astro_red_chi2": sp_astro,
            "spurious_scanangle_flag": spurious_flag,
            "period_ast_vs_rv_mismatch": p_mismatch,
            "ra": ra,
            "dec": dec,
            "glat_deg": glat,
            "pmra": pmra,
            "pmdec": pmdec,
            "pm_tot_masyr": pm_tot,
            "ruwe": ruwe,
            "phot_g_mean_mag": g_mag,
            "bp_rp": bp_rp,
            "m1": to_finite_float(mr.get("m1")),
            "m1_lower": to_finite_float(mr.get("m1_lower")),
            "m1_upper": to_finite_float(mr.get("m1_upper")),
            "m2": to_finite_float(mr.get("m2")),
            "m2_lower": to_finite_float(mr.get("m2_lower")),
            "m2_upper": to_finite_float(mr.get("m2_upper")),
            "orbit_period_d": per,
            "orbit_eccentricity": ecc,
            "orbit_semi_major_axis_mas": a0,
            "orbit_inclination_deg": inc,
            "orbit_significance": to_finite_float(primary_row.get("significance")),
            "orbit_gof": to_finite_float(primary_row.get("gof")),
            "sb1_bootstrap_prob": boot,
            "sb1_rv_n_good_obs": n_rv_good,
            "k1_gaia_km_s": k1,
            "k1_gaia_err_km_s": k1_e,
            "rvs_num_selected": to_finite_float(vrvs_r.get("num_selected_rv")),
            "rvs_range_km_s": to_finite_float(vrvs_r.get("range_rv")),
            "rvs_std_km_s": to_finite_float(vrvs_r.get("std_dev_rv")),
            "bestar_prob": to_finite_float(apem_r.get("classprob_espels_bestar")),
            "source_id_secondary": str((rpo_row or nrp_row or {}).get("source_id_secondary", "") or ""),
            **px_res,
            **fr_res,
            **gl_res,
            **wob_res,
            **rv_diag,
        })

    out = pd.DataFrame(rows)
    out.to_csv(HOST_BASE_CSV, index=False, encoding="utf-8")
    _log(f"[Stage 1] Assembled {len(out):,} rows ({out['source_id'].nunique():,} unique hosts, {n_orphans} orphans rescued).")
    return out


def _irsa_tap_upload_with_split(
    chunk: list[tuple[str, float, float]],
    adql: str,
    *,
    maxrec: int = 500_000,
    split_threshold: int = 450_000,
    label: str = "irsa",
    timeout_s: int = 240,
) -> pd.DataFrame:
    """POST a ``TAP_UPLOAD`` VOTable to IRSA with explicit ``MAXREC`` & recursive half-split."""
    if not chunk:
        return pd.DataFrame()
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
                data={
                    "QUERY": adql,
                    "LANG": "ADQL",
                    "FORMAT": "csv",
                    "MAXREC": str(maxrec),
                    "UPLOAD": "mytab,param:mytab",
                },
                files={"mytab": ("mytab.xml", vot_bytes, "application/x-votable+xml")},
                timeout=(20, timeout_s),
            )
            if r.status_code in (429, 500, 502, 503, 504):
                last_exc = RuntimeError(f"HTTP {r.status_code}")
                time.sleep(min(60, 4 * (2 ** (attempt - 1))))
                continue
            r.raise_for_status()
            txt_cand = r.content.decode("utf-8")
            first_ln = txt_cand.splitlines()[0].strip() if txt_cand.strip() else ""
            if "sid_str" not in first_ln:
                raise RuntimeError(f"IRSA non-CSV payload: {txt_cand[:200]}")
            csv_txt = txt_cand
            break
        except Exception as exc:
            last_exc = exc
            if attempt < 5:
                time.sleep(min(60, 4 * (2 ** (attempt - 1))))

    if not csv_txt:
        if len(chunk) > 1:
            mid = len(chunk) // 2
            _log(f"  [{label}] failed after 5 tries ({last_exc}); splitting batch {len(chunk)} -> {mid}+{len(chunk)-mid}")
            left = _irsa_tap_upload_with_split(chunk[:mid], adql, maxrec=maxrec, split_threshold=split_threshold, label=f"{label}_L", timeout_s=timeout_s)
            right = _irsa_tap_upload_with_split(chunk[mid:], adql, maxrec=maxrec, split_threshold=split_threshold, label=f"{label}_R", timeout_s=timeout_s)
            return pd.concat([left, right], ignore_index=True)
        raise RuntimeError(f"[{label}] IRSA query failed after retries for irreducible chunk (n={len(chunk)}): {last_exc}")

    df = pd.read_csv(io.StringIO(csv_txt), dtype={"sid_str": str}, keep_default_na=False, na_values=SAFE_NA_VALUES, low_memory=False)
    df["sid_str"] = df["sid_str"].astype(str).str.strip()
    if len(df) >= split_threshold and len(chunk) > 1:
        mid = len(chunk) // 2
        _log(f"  [{label}] len={len(df):,} >= {split_threshold:,}; splitting batch {len(chunk)} -> {mid}+{len(chunk)-mid}")
        left = _irsa_tap_upload_with_split(chunk[:mid], adql, maxrec=maxrec, split_threshold=split_threshold, label=label, timeout_s=timeout_s)
        right = _irsa_tap_upload_with_split(chunk[mid:], adql, maxrec=maxrec, split_threshold=split_threshold, label=label, timeout_s=timeout_s)
        return pd.concat([left, right], ignore_index=True)
    return df


def _stage2_fetch_irsa_halos(df_hosts: pd.DataFrame) -> pd.DataFrame:
    """Query IRSA ``gaia_dr3_source`` ``<= 30"`` cones for unique hosts (batch=250, MAXREC=500k)."""
    if HALOS_CSV.exists() and HALOS_CSV.stat().st_size > 50_000:
        ex = pd.read_csv(HALOS_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
        if len(ex) >= len(df_hosts):
            _log(f"[Stage 2] Using cached {HALOS_CSV.name}: {len(ex):,} rows")
            return ex

    HALO_CHUNKS_DIR.mkdir(parents=True, exist_ok=True)
    _log(f"[Stage 2/6] Querying IRSA gaia_dr3_source <=30\" neighbor cones for {len(df_hosts):,} unique hosts...")
    meta: dict[str, tuple[float, float, float]] = {}
    targets: list[tuple[str, float, float]] = []
    for r in df_hosts.to_dict("records"):
        sid = str(r["source_id"]).strip()
        r16, d16 = propagate_ra_dec(
            to_finite_float(r["ra"]),
            to_finite_float(r["dec"]),
            to_finite_float(r["pmra"]),
            to_finite_float(r["pmdec"]),
            from_epoch_yr=GAIA_DR4_EPOCH_YEAR,
            to_epoch_yr=GAIA_DR3_EPOCH_YEAR,
        )
        if math.isfinite(r16) and math.isfinite(d16):
            targets.append((sid, float(r16), float(d16)))
            meta[sid] = (float(r16), float(d16), to_finite_float(r["phot_g_mean_mag"]))

    adql = (
        "SELECT u.sid_str, g.source_id AS nb_sid, g.ra AS nb_ra, g.dec AS nb_dec, g.phot_g_mean_mag AS nb_g "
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
            _, _, g0 = meta[sid0]
            grp = grouped.get(sid0)
            nearest_sep = nearest_g = bright_sep = bright_g = float("nan")
            worst_cls, worst_rank, n_nbr = "CLEAN_ISOLATED", 0, 0
            if grp is not None and len(grp):
                for nb_sid, nr_s, nd_s, ng_s in zip(grp["nb_sid"], grp["nb_ra"], grp["nb_dec"], grp["nb_g"]):
                    nr, nd, ng = to_finite_float(nr_s), to_finite_float(nd_s), to_finite_float(ng_s)
                    if not (math.isfinite(nr) and math.isfinite(nd)):
                        continue
                    sep = float(angular_sep_arcsec(ra0, dec0, nr, nd))
                    if is_self_match_neighbor(sid0, g0, str(nb_sid), ng, sep):
                        continue
                    n_nbr += 1
                    if not math.isfinite(nearest_sep) or sep < nearest_sep:
                        nearest_sep, nearest_g = sep, ng
                    if math.isfinite(ng) and (not math.isfinite(bright_g) or ng < bright_g):
                        bright_g, bright_sep = ng, sep
                    cls = classify_bright_halo_contamination(g0, sep, ng)
                    if rank_map.get(cls, 0) > worst_rank:
                        worst_rank, worst_cls = rank_map[cls], cls
            out_rows.append({
                "source_id": sid0,
                "n_dr3_neighbors_30arc": n_nbr,
                "nearest_nbr_arcsec": nearest_sep,
                "nearest_nbr_gmag": nearest_g,
                "brightest_nbr_arcsec": bright_sep,
                "brightest_nbr_gmag": bright_g,
                "halo_class": worst_cls,
            })
        pd.DataFrame(out_rows).to_csv(cp, index=False, encoding="utf-8")
        return cp

    done = 0
    with ThreadPoolExecutor(max_workers=2) as ex:
        futs = [ex.submit(_run_batch, bi, ch) for bi, ch in batches]
        for fut in as_completed(futs):
            fut.result()
            done += 1
            if done % 20 == 0 or done == len(batches):
                _log(f"  [Stage 2] Halos progress: {done}/{len(batches)} batches")

    parts = [pd.read_csv(HALO_CHUNKS_DIR / f"halos_{bi:04d}.csv", dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES) for bi, _ in batches]
    out = pd.concat(parts, ignore_index=True).drop_duplicates("source_id")
    out.to_csv(HALOS_CSV, index=False, encoding="utf-8")
    _log(f"[Stage 2] Saved {HALOS_CSV.name}: {len(out):,} rows")
    return out


def _vot_cell_str(val: Any) -> str:
    """Decode VOTable cell strictly to UTF-8 string while preserving literal ``"NA"`` (Trap #13)."""
    if val is None or isinstance(val, np.ma.core.MaskedConstant):
        return ""
    if isinstance(val, (bytes, np.bytes_)):
        return val.decode("utf-8", errors="replace").strip()
    if isinstance(val, (float, np.floating)):
        return "" if not math.isfinite(float(val)) else str(val)
    return str(val).strip()


def _heasarc_vsx_tap_upload_with_split(
    chunk: list[tuple[str, float, float]],
    *,
    maxrec: int = 50_000,
    split_threshold: int = 45_000,
    label: str = "vsx",
    timeout_s: int = 180,
) -> list[dict[str, Any]]:
    """Query NASA GSFC HEASARC ``aavsovsx`` via ``TAP_UPLOAD`` VOTable with strict error checking."""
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
                data={
                    "REQUEST": "doQuery",
                    "LANG": "ADQL",
                    "FORMAT": "votable",
                    "MAXREC": str(maxrec),
                    "UPLOAD": "mytab,param:mytab",
                    "QUERY": adql,
                },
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
                raise RuntimeError(f"HEASARC VOTable ERROR: {txt_head[:260]}")
            if "<VOTABLE" not in txt_head.upper():
                raise RuntimeError(f"HEASARC non-VOTable payload: {txt_head[:260]}")
            raw_bytes = resp.content
            break
        except Exception as exc:
            last_exc = exc
            if attempt < 6:
                time.sleep(min(60, 3 * (2 ** (attempt - 1))))

    if not raw_bytes:
        if len(chunk) > 1:
            mid = len(chunk) // 2
            _log(f"  [{label}] HEASARC failed after 6 tries ({last_exc}); splitting batch {len(chunk)} -> {mid}+{len(chunk)-mid}")
            return (
                _heasarc_vsx_tap_upload_with_split(chunk[:mid], maxrec=maxrec, split_threshold=split_threshold, label=f"{label}_L", timeout_s=timeout_s)
                + _heasarc_vsx_tap_upload_with_split(chunk[mid:], maxrec=maxrec, split_threshold=split_threshold, label=f"{label}_R", timeout_s=timeout_s)
            )
        raise RuntimeError(f"[{label}] HEASARC aavsovsx query failed after retries: {last_exc}")

    try:
        vt = Table.read(io.BytesIO(raw_bytes), format="votable")
    except ValueError as exc:
        # Valid empty VOTable (0 matches in this cone batch) raises ValueError("No table found").
        txt_all = raw_bytes.decode("utf-8", errors="replace")
        if "QUERY_STATUS" in txt_all and 'value="ERROR"' in txt_all:
            raise RuntimeError(f"[{label}] HEASARC VOTable ERROR: {txt_all[:300]}") from exc
        if "<VOTABLE" in txt_all.upper() and ("No table found" in str(exc)):
            return []
        raise

    if len(vt) >= split_threshold and len(chunk) > 1:
        mid = len(chunk) // 2
        _log(f"  [{label}] HEASARC len={len(vt):,} >= {split_threshold:,}; splitting batch {len(chunk)} -> {mid}+{len(chunk)-mid}")
        return (
            _heasarc_vsx_tap_upload_with_split(chunk[:mid], maxrec=maxrec, split_threshold=split_threshold, label=f"{label}_L", timeout_s=timeout_s)
            + _heasarc_vsx_tap_upload_with_split(chunk[mid:], maxrec=maxrec, split_threshold=split_threshold, label=f"{label}_R", timeout_s=timeout_s)
        )

    def _pick_col(names: list[str], *cands: str) -> str:
        low_map = {n.lower(): n for n in names}
        for c in cands:
            if c.lower() in low_map:
                return low_map[c.lower()]
        return ""

    cn = list(vt.colnames)
    c_sid = _pick_col(cn, "sid_str", "u_sid_str")
    c_name = _pick_col(cn, "vsx_name", "v_name", "name")
    c_type = _pick_col(cn, "vsx_type", "v_variability_type", "variability_type")
    c_per = _pick_col(cn, "vsx_period_d", "v_period", "period")
    c_ra = _pick_col(cn, "vsx_ra", "v_ra", "ra")
    c_dec = _pick_col(cn, "vsx_dec", "v_dec", "dec")
    if not (c_sid and c_name and c_ra and c_dec):
        raise RuntimeError(f"[{label}] Unexpected HEASARC aavsovsx columns: {cn}")

    out: list[dict[str, Any]] = []
    for row in vt:
        out.append({
            "sid_str": _vot_cell_str(row[c_sid]),
            "vsx_name": _vot_cell_str(row[c_name]),
            "vsx_type": _vot_cell_str(row[c_type]) if c_type else "",
            "vsx_period_d": to_finite_float(row[c_per]) if c_per else float("nan"),
            "vsx_ra": to_finite_float(row[c_ra]),
            "vsx_dec": to_finite_float(row[c_dec]),
        })
    return out


def fetch_vsx_batch_resolved(chunk: list[tuple[str, float, float]], label: str = "vsx") -> list[dict[str, Any]]:
    """Query HEASARC ``aavsovsx`` for ``chunk`` and resolve best match per target (``VSX_INDEPENDENT`` first)."""
    raw_matches = _heasarc_vsx_tap_upload_with_split(chunk, label=label)
    by_sid: dict[str, list[dict[str, Any]]] = {}
    for m in raw_matches:
        by_sid.setdefault(m["sid_str"], []).append(m)
    resolved: list[dict[str, Any]] = []
    for sid, cr, cd in chunk:
        ml = by_sid.get(sid, [])
        scored = []
        for m in ml:
            sep_a = float(angular_sep_arcsec(cr, cd, to_finite_float(m["vsx_ra"]), to_finite_float(m["vsx_dec"])))
            if math.isfinite(sep_a) and sep_a <= 3.0:
                vn = str(m.get("vsx_name", "") or "")
                vp = classify_vsx_provenance(vn)
                prio = 0 if vp == "VSX_INDEPENDENT" else 1
                scored.append((prio, sep_a, vp, m))
        if not scored:
            resolved.append({
                "source_id": sid, "vsx_name": "", "vsx_type": "",
                "vsx_period_d": float("nan"), "vsx_sep_arcsec": float("nan"),
                "vsx_provenance": "NOT_IN_VSX",
            })
        else:
            scored.sort(key=lambda x: (x[0], x[1]))
            _, sep_b, vp_b, mb = scored[0]
            resolved.append({
                "source_id": sid,
                "vsx_name": str(mb.get("vsx_name", "") or ""),
                "vsx_type": str(mb.get("vsx_type", "") or ""),
                "vsx_period_d": to_finite_float(mb.get("vsx_period_d")),
                "vsx_sep_arcsec": sep_b,
                "vsx_provenance": vp_b,
            })
    return resolved


def _stage3_fetch_allwise_and_vsx(df_hosts: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Batch IRSA ``allwise_p3as_psd`` (2000/batch) + NASA HEASARC ``aavsovsx`` (800/batch, checkpointed)."""
    # 3a. AllWISE via IRSA TAP_UPLOAD at epoch 2010.5.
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
                best = None
                best_sep = 999.0
                if grp is not None and len(grp):
                    for wr in grp.to_dict("records"):
                        sep = float(angular_sep_arcsec(r0, d0, to_finite_float(wr.get("w_ra")), to_finite_float(wr.get("w_dec"))))
                        if math.isfinite(sep) and sep < best_sep:
                            best_sep, best = sep, wr
                if best is not None:
                    aw_rows.append({
                        "source_id": sid,
                        "allwise_id": str(best.get("designation", "") or ""),
                        "allwise_w1": to_finite_float(best.get("w1mpro")),
                        "allwise_w2": to_finite_float(best.get("w2mpro")),
                        "allwise_w3": to_finite_float(best.get("w3mpro")),
                        "twomass_j": to_finite_float(best.get("j_m_2mass")),
                        "twomass_h": to_finite_float(best.get("h_m_2mass")),
                        "twomass_k": to_finite_float(best.get("k_m_2mass")),
                        "allwise_sep_arcsec": best_sep,
                    })
                else:
                    aw_rows.append({
                        "source_id": sid, "allwise_id": "", "allwise_w1": float("nan"), "allwise_w2": float("nan"),
                        "allwise_w3": float("nan"), "twomass_j": float("nan"), "twomass_h": float("nan"),
                        "twomass_k": float("nan"), "allwise_sep_arcsec": float("nan"),
                    })
            _log(f"  [Stage 3a] AllWISE {min(st+bs, len(aw_targets)):,}/{len(aw_targets):,}")
        df_aw = pd.DataFrame(aw_rows).drop_duplicates("source_id")
        df_aw.to_csv(ALLWISE_CSV, index=False, encoding="utf-8")

    # 3b. NASA GSFC HEASARC aavsovsx TAP_UPLOAD (800/batch, 2 workers, checkpointed).
    if VSX_CSV.exists() and VSX_CSV.stat().st_size > 50_000:
        df_vsx = pd.read_csv(VSX_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
        _log(f"[Stage 3b] Using cached {VSX_CSV.name}: {len(df_vsx):,} rows")
    else:
        VSX_CHUNKS_DIR.mkdir(parents=True, exist_ok=True)
        _log(f"[Stage 3b/6] Querying NASA HEASARC aavsovsx (<=3.0\" J2000, batch=800, 2 workers) for {len(df_hosts):,} unique hosts...")
        j2k_targets: list[tuple[str, float, float]] = []
        for r in df_hosts.to_dict("records"):
            sid = str(r["source_id"]).strip()
            rj, dj = propagate_ra_dec(
                to_finite_float(r["ra"]), to_finite_float(r["dec"]),
                to_finite_float(r["pmra"]), to_finite_float(r["pmdec"]),
                from_epoch_yr=GAIA_DR4_EPOCH_YEAR, to_epoch_yr=J2000_EPOCH_YEAR,
            )
            if math.isfinite(rj) and math.isfinite(dj):
                j2k_targets.append((sid, float(rj), float(dj)))
        bs = 800
        batches = [(bi, j2k_targets[st : st + bs]) for bi, st in enumerate(range(0, len(j2k_targets), bs))]

        def _run_vsx_batch(bi: int, chunk: list[tuple[str, float, float]]) -> Path:
            cp = VSX_CHUNKS_DIR / f"vsx_{bi:04d}.csv"
            if cp.exists() and cp.stat().st_size > 20:
                return cp
            res_rows = fetch_vsx_batch_resolved(chunk, label=f"vsx_{bi:04d}")
            pd.DataFrame(res_rows).to_csv(cp, index=False, encoding="utf-8")
            return cp

        done = 0
        with ThreadPoolExecutor(max_workers=2) as ex:
            futs = [ex.submit(_run_vsx_batch, bi, ch) for bi, ch in batches]
            for fut in as_completed(futs):
                fut.result()
                done += 1
                if done % 10 == 0 or done == len(batches):
                    _log(f"  [Stage 3b] HEASARC VSX progress: {done}/{len(batches)} batches")

        parts = [pd.read_csv(VSX_CHUNKS_DIR / f"vsx_{bi:04d}.csv", dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES) for bi, _ in batches]
        df_vsx = pd.concat(parts, ignore_index=True).drop_duplicates("source_id")
        df_vsx.to_csv(VSX_CSV, index=False, encoding="utf-8")
        n_m = int((df_vsx["vsx_provenance"] != "NOT_IN_VSX").sum())
        n_ind = int((df_vsx["vsx_provenance"] == "VSX_INDEPENDENT").sum())
        _log(f"[Stage 3b] Saved {VSX_CSV.name}: {len(df_vsx):,} rows ({n_m:,} matched, {n_ind:,} VSX_INDEPENDENT)")

    return df_aw, df_vsx


def _stage4_fetch_neowise_metrics(df_hosts: pd.DataFrame, df_aw: pd.DataFrame) -> pd.DataFrame:
    """All-sky IRSA NEOWISE-R ``TAP_UPLOAD`` (batch=80, MAXREC=500k, recursive split)."""
    if NEO_METRICS_CSV.exists() and NEO_METRICS_CSV.stat().st_size > 100_000:
        ex = pd.read_csv(NEO_METRICS_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
        if len(ex) >= len(df_hosts):
            _log(f"[Stage 4] Using cached {NEO_METRICS_CSV.name}: {len(ex):,} rows")
            return ex

    NEO_CHUNKS_DIR.mkdir(parents=True, exist_ok=True)
    NEO_SHOWCASE_DIR.mkdir(parents=True, exist_ok=True)
    aw1_map = dict(zip(df_aw["source_id"].astype(str).str.strip(), pd.to_numeric(df_aw["allwise_w1"], errors="coerce")))
    meta: dict[str, tuple[float, float, float, float, float, float]] = {}
    targets: list[tuple[str, float, float]] = []
    for r in df_hosts.to_dict("records"):
        sid = str(r["source_id"]).strip()
        ra, dec = to_finite_float(r["ra"]), to_finite_float(r["dec"])
        if math.isfinite(ra) and math.isfinite(dec):
            targets.append((sid, ra, dec))
            meta[sid] = (ra, dec, to_finite_float(r["pmra"]), to_finite_float(r["pmdec"]), to_finite_float(r["m2_lower"]), to_finite_float(aw1_map.get(sid)))

    adql = (
        "SELECT u.sid_str, n.ra, n.dec, n.mjd, n.w1mpro, n.w1sigmpro, n.w2mpro, n.w2sigmpro, "
        "n.qual_frame, n.qi_fact, n.saa_sep, n.moon_masked, n.cc_flags "
        "FROM neowiser_p1bs_psd n, TAP_UPLOAD.mytab u "
        "WHERE 1=CONTAINS(POINT('ICRS', n.ra, n.dec), CIRCLE('ICRS', u.ra_u, u.dec_u, 0.0016667))"
    )
    bs = 80
    batches = [(bi, targets[st : st + bs]) for bi, st in enumerate(range(0, len(targets), bs))]
    _log(f"[Stage 4/6] Fetching all-sky NEOWISE-R metrics in {len(batches)} batches (batch={bs}, MAXREC=500k)...")

    def _run_neo(bi: int, chunk: list[tuple[str, float, float]]) -> Path:
        cp = NEO_CHUNKS_DIR / f"neo_chunk_{bi:04d}.csv"
        if cp.exists() and cp.stat().st_size > 20:
            return cp
        dfb = _irsa_tap_upload_with_split(chunk, adql, maxrec=500_000, split_threshold=450_000, label=f"neo_{bi:04d}", timeout_s=300)
        grouped = {str(k): v for k, v in dfb.groupby("sid_str")} if len(dfb) else {}
        rows = []
        for sid, ra, dec in chunk:
            _, _, pmra, pmdec, m2l, aw1 = meta[sid]
            grp = grouped.get(sid)
            if grp is not None and len(grp) and math.isfinite(m2l) and m2l >= 2.2:
                sp = NEO_SHOWCASE_DIR / f"{sid}.csv"
                if not sp.exists():
                    grp.to_csv(sp, index=False, encoding="utf-8")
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
            if done % 25 == 0 or done == len(batches):
                _log(f"  [Stage 4] NEOWISE progress: {done}/{len(batches)} batches")

    parts = [pd.read_csv(NEO_CHUNKS_DIR / f"neo_chunk_{bi:04d}.csv", dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES) for bi, _ in batches]
    out = pd.concat(parts, ignore_index=True).drop_duplicates("source_id")
    out.to_csv(NEO_METRICS_CSV, index=False, encoding="utf-8")
    _log(f"[Stage 4] Saved {NEO_METRICS_CSV.name}: {len(out):,} rows")
    return out


def _index_local_ztf_caches() -> dict[str, Path]:
    """Index BOTH ``*.csv`` and ``*.json`` SNAD ZTF curves across ``c001``–``c023``."""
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
            r = requests.get(
                SNAD_ZTF_URL,
                params={"ra": f"{ra21:.6f}", "dec": f"{dec21:.6f}", "radius_arcsec": f"{rad_arcsec:.2f}"},
                timeout=(10, 35),
            )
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


def _sweep_ztf_batch(tasks: list[tuple[str, str, float, float, float]]) -> list[dict[str, Any]]:
    """Worker-pool entry point for 500-star ZTF analysis batches."""
    out = []
    for sid, path_str, ra, dec, per_d in tasks:
        df_lc = load_ztf_curve_any(Path(path_str), ra, dec)
        res = analyze_ztf_nss_curve(df_lc, gaia_period_d=per_d, seed=int(sid[-6:]) if sid[-6:].isdigit() else 42)
        out.append({"source_id": sid, **res})
    return out


def _stage5_and_6_ztf(df_hosts: pd.DataFrame) -> tuple[pd.DataFrame, dict[str, int]]:
    """Stage 5: Reuse + download ZTF DR curves. Stage 6: 24-worker CPU sweep."""
    if ZTF_METRICS_CSV.exists() and ZTF_METRICS_CSV.stat().st_size > 50_000:
        ex = pd.read_csv(ZTF_METRICS_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
        _log(f"[Stage 5/6] Using cached {ZTF_METRICS_CSV.name}: {len(ex):,} rows")
        return ex, {"ztf_cache_hits": 0, "ztf_downloaded": 0, "ztf_errors": 0}

    ZTF_DIR.mkdir(parents=True, exist_ok=True)
    ZTF_CHUNKS_DIR.mkdir(parents=True, exist_ok=True)
    cache_idx = _index_local_ztf_caches()
    _log(f"[Stage 5/6] Indexed {len(cache_idx):,} existing ZTF .csv/.json curves across c001..c023.")

    ztf_eligible = []
    dl_todo = []
    n_hit = 0
    for r in df_hosts.to_dict("records"):
        sid = str(r["source_id"]).strip()
        dec = to_finite_float(r["dec"])
        g_mag = to_finite_float(r["phot_g_mean_mag"])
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
            ztf_eligible.append((sid, str(hit_p), to_finite_float(r["ra"]), dec, to_finite_float(r["orbit_period_d"])))
        else:
            r21, d21 = propagate_ra_dec(
                to_finite_float(r["ra"]), dec, to_finite_float(r["pmra"]), to_finite_float(r["pmdec"]),
                from_epoch_yr=GAIA_DR4_EPOCH_YEAR, to_epoch_yr=ZTF_EPOCH_YR,
            )
            pm = to_finite_float(r["pm_tot_masyr"])
            rad = 2.5 if (math.isfinite(pm) and pm > 100.0) else 1.8
            dl_todo.append((sid, float(r21), float(d21), rad))
            ztf_eligible.append((sid, str(_ztf_shard_path(sid)), to_finite_float(r["ra"]), dec, to_finite_float(r["orbit_period_d"])))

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

    # Stage 6: 24-worker CPU sweep in 500-star checkpointed chunks.
    bs = 500
    batches = [(bi, ztf_eligible[st : st + bs]) for bi, st in enumerate(range(0, len(ztf_eligible), bs))]
    _log(f"[Stage 6/6] Running {CPU_WORKERS}-worker ZTF CPU sweep over {len(ztf_eligible):,} stars ({len(batches)} chunks)...")
    to_submit = []
    for bi, ch in batches:
        cp = ZTF_CHUNKS_DIR / f"ztf_m_{bi:04d}.csv"
        if not (cp.exists() and cp.stat().st_size > 20):
            to_submit.append((bi, ch, cp))

    if to_submit:
        with ProcessPoolExecutor(max_workers=CPU_WORKERS) as pool:
            fmap = {pool.submit(_sweep_ztf_batch, ch): (bi, cp) for bi, ch, cp in to_submit}
            done = 0
            for fut in as_completed(fmap):
                bi, cp = fmap[fut]
                rows = fut.result()
                pd.DataFrame(rows).to_csv(cp, index=False, encoding="utf-8")
                done += 1
                if done % 5 == 0 or done == len(to_submit):
                    _log(f"  [Stage 6] CPU sweep {done}/{len(to_submit)} new chunks")

    parts = [pd.read_csv(ZTF_CHUNKS_DIR / f"ztf_m_{bi:04d}.csv", dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES) for bi, _ in batches]
    out = pd.concat(parts, ignore_index=True).drop_duplicates("source_id") if parts else pd.DataFrame(columns=["source_id"])
    out.to_csv(ZTF_METRICS_CSV, index=False, encoding="utf-8")
    _log(f"[Stage 6] Saved {ZTF_METRICS_CSV.name}: {len(out):,} rows")
    return out, {"ztf_cache_hits": n_hit, "ztf_downloaded": n_ok, "ztf_errors": n_err}


def main() -> None:
    t0 = time.monotonic()
    PROC_DIR.mkdir(parents=True, exist_ok=True)
    _log("=== Color #23 Phase 1 START (All-Sky Gaia DR4 nss_masses m2_lower >= 1.2) ===")

    df_base = _stage1_fetch_and_assemble()
    df_hosts = df_base.drop_duplicates("source_id").reset_index(drop=True)

    df_halos = _stage2_fetch_irsa_halos(df_hosts)
    df_aw, df_vsx = _stage3_fetch_allwise_and_vsx(df_hosts)
    df_neo = _stage4_fetch_neowise_metrics(df_hosts, df_aw)
    df_ztf, ztf_stats = _stage5_and_6_ztf(df_hosts)

    # Merge onto ALL solution rows (preserving 86 multi-row stars!).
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

    m.to_csv(PHASE1_CSV, index=False, encoding="utf-8")
    summary = sanitize_json({
        "n_solution_rows": int(len(m)),
        "n_unique_hosts": int(m["source_id"].nunique()),
        "n_orphans_rescued": int((~m["in_gaia_source"].astype(bool)).sum()),
        "n_ztf_analyzed": int((pd.to_numeric(m.get("ztf_n_pts", 0), errors="coerce").fillna(0) >= 12).sum()),
        "n_neowise_vetted": int(m["neowise_ir_vetted"].fillna(False).astype(bool).sum()) if "neowise_ir_vetted" in m.columns else 0,
        "elapsed_s": round(time.monotonic() - t0, 1),
        **ztf_stats,
    })
    PHASE1_JSON.write_text(dumps_strict_json(summary), encoding="utf-8")
    _log(f"=== Color #23 Phase 1 DONE in {summary['elapsed_s']:.1f}s -> {PHASE1_CSV.name} ===")


if __name__ == "__main__":
    main()
