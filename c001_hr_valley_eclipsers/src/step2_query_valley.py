"""Step 2: Query Gaia DR3 for the ZTF-accessible low-extinction valley sample (d <= 250 pc),
apply sequential quality cuts with full cut-flow auditing, and enrich with Gaia variability/NSS tables.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from astroquery.gaia import Gaia

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gaia_math as gm
from step1_reference_cmd import run_gaia_async

PROJECT_ROOT = Path(__file__).resolve().parents[1]
RAW_DIR = PROJECT_ROOT / "data" / "raw"
PROC_DIR = PROJECT_ROOT / "data" / "processed"

BOUNDARIES_PATH = PROC_DIR / "valley_boundaries.json"
PREFILTER_CSV = RAW_DIR / "gaia_valley_prefilter.csv"
VARI_CSV = RAW_DIR / "gaia_valley_vari_summary.csv"
NSS_CSV = RAW_DIR / "gaia_valley_nss_two_body.csv"
CUTFLOW_PATH = PROC_DIR / "cutflow_phase1.json"
GOLD_CSV = PROC_DIR / "valley_gold.csv"

VALLEY_COLS = """
    source_id, ra, dec, l, b,
    parallax, parallax_error, parallax_over_error,
    pmra, pmra_error, pmdec, pmdec_error, radial_velocity,
    phot_g_mean_mag, phot_g_mean_flux_over_error,
    phot_bp_mean_mag, phot_bp_mean_flux_over_error,
    phot_rp_mean_mag, phot_rp_mean_flux_over_error,
    bp_rp, phot_bp_rp_excess_factor,
    phot_bp_n_obs, phot_bp_n_blended_transits,
    phot_rp_n_obs, phot_rp_n_blended_transits,
    ruwe, astrometric_excess_noise, astrometric_excess_noise_sig,
    ipd_frac_multi_peak, ipd_gof_harmonic_amplitude,
    non_single_star, phot_variable_flag,
    has_xp_continuous, has_epoch_photometry,
    ag_gspphot, ebpminrp_gspphot
"""


def query_by_source_ids(
    table_name: str, cols: str, source_ids: list[int], out_csv: Path, force: bool = False
) -> pd.DataFrame:
    """Query an auxiliary Gaia DR3 table by source_id list in chunks of 400."""
    if out_csv.exists() and not force:
        return pd.read_csv(out_csv)

    if not source_ids:
        df_empty = pd.DataFrame()
        df_empty.to_csv(out_csv, index=False)
        return df_empty

    Gaia.ROW_LIMIT = -1
    frames = []
    chunk_size = 400
    for i in range(0, len(source_ids), chunk_size):
        chunk = source_ids[i : i + chunk_size]
        id_list = ", ".join(str(int(sid)) for sid in chunk)
        adql = f"SELECT {cols} FROM {table_name} WHERE source_id IN ({id_list})"
        last_err: Exception | None = None
        for attempt in range(1, 5):
            try:
                job = Gaia.launch_job_async(adql, dump_to_file=False)
                phase = str(job.get_phase())
                if phase != "COMPLETED":
                    raise RuntimeError(f"Query on {table_name} failed: phase={phase}")
                df_part = job.get_results().to_pandas()
                if len(df_part) in (2000, 50000):
                    raise RuntimeError(f"Unexpected {len(df_part)}-row return on {table_name}")
                frames.append(df_part)
                last_err = None
                break
            except Exception as exc:
                last_err = exc
                if attempt < 4:
                    wait_s = 5 * (2 ** (attempt - 1))
                    print(f"{table_name} attempt {attempt}/4 failed ({exc}); retrying in {wait_s}s...")
                    time.sleep(wait_s)
        if last_err is not None:
            raise RuntimeError(f"{table_name} query failed after retries: {last_err}") from last_err

    df_all = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    df_all.to_csv(out_csv, index=False)
    return df_all


def main() -> None:
    """Query Gaia DR3 valley candidates within the empirical envelope and log the cut-flow."""
    parser = argparse.ArgumentParser(description="Query Gaia DR3 valley candidates and compute cut-flow.")
    parser.add_argument("--force", action="store_true", help="Re-query Gaia DR3 TAP even if cached.")
    args = parser.parse_args()

    with open(BOUNDARIES_PATH, "r", encoding="utf-8") as f:
        bounds = json.load(f)

    c_min = float(bounds["valley_color_domain"]["c_min"])
    c_max = float(bounds["valley_color_domain"]["c_max"])

    ms_nodes = bounds["ms_nodes"]
    wd_nodes = bounds["wd_nodes"]
    ms_c = np.array([n["c_center"] for n in ms_nodes], dtype=np.float64)
    ms_p995 = np.array([n["mg_p99.5"] for n in ms_nodes], dtype=np.float64)

    wd_c = np.array([n["c_center"] for n in wd_nodes], dtype=np.float64)
    wd_p50 = np.array([n["mg_median"] for n in wd_nodes], dtype=np.float64)
    wd_p05 = np.array([n["mg_p0.5"] for n in wd_nodes], dtype=np.float64)
    wd_upper_env = np.minimum(wd_p05, wd_p50 - gm.EQUAL_BINARY_DELTA_MG)

    # Two-segment linear ADQL envelope verified to strictly bracket the empirical valley
    # [0.225, 1.575] with >= 0.38 mag margin brighter than ms_p995+0.50 and >= 0.68 mag
    # margin fainter than wd_upper_env-0.30, while avoiding Main Sequence truncation.
    where_clause = f"""
    FROM gaiadr3.gaia_source
    WHERE parallax >= 4.0
      AND parallax_over_error >= 15.0
      AND dec > -28.0
      AND ABS(b) > 20.0
      AND bp_rp BETWEEN {c_min:.3f} AND {c_max:.3f}
      AND phot_g_mean_flux_over_error >= 20.0
      AND phot_bp_mean_flux_over_error >= 15.0
      AND phot_rp_mean_flux_over_error >= 15.0
      AND visibility_periods_used >= 10
      AND astrometric_params_solved IN (31, 95)
      AND (
            (bp_rp < 0.825 AND (phot_g_mean_mag + 5.0 * LOG10(parallax) - 10.0) > (5.11 * bp_rp + 1.08))
         OR (bp_rp >= 0.825 AND (phot_g_mean_mag + 5.0 * LOG10(parallax) - 10.0) > (3.55 * bp_rp + 2.37))
      )
      AND (phot_g_mean_mag + 5.0 * LOG10(parallax) - 10.0) < (2.6 * bp_rp + 11.5)
    """

    adql_count = f"SELECT COUNT(*) AS n {where_clause}"
    adql_valley = f"SELECT {VALLEY_COLS} {where_clause}"

    Gaia.ROW_LIMIT = -1
    if args.force or not PREFILTER_CSV.exists():
        print("Counting exact server-side rows for Gaia DR3 valley pre-filter...")
        server_count = None
        for attempt in range(1, 5):
            try:
                count_job = Gaia.launch_job_async(adql_count, dump_to_file=False)
                server_count = int(count_job.get_results()["n"][0])
                break
            except Exception as exc:
                if attempt < 4:
                    wait_s = 5 * (2 ** (attempt - 1))
                    print(f"COUNT(*) attempt {attempt}/4 failed ({exc}); retrying in {wait_s}s...")
                    time.sleep(wait_s)
                else:
                    raise
        print(f"Exact server-side COUNT(*): {server_count}")
    else:
        server_count = None

    print("Querying/loading Gaia DR3 valley pre-filter sample...")
    df, meta_query = run_gaia_async(adql_valley, PREFILTER_CSV, force=args.force)
    if server_count is not None:
        meta_query["server_count"] = server_count
        if len(df) != server_count:
            raise RuntimeError(f"Silent truncation detected! Downloaded {len(df)} != server COUNT(*) {server_count}")
    elif not args.force and PREFILTER_CSV.exists() and CUTFLOW_PATH.exists():
        try:
            with open(CUTFLOW_PATH, "r", encoding="utf-8") as f_prev:
                prev_query = json.load(f_prev).get("query", {})
            for key in ("jobid", "server_count"):
                if key in prev_query and prev_query[key] is not None:
                    meta_query[key] = prev_query[key]
        except Exception:
            pass
    print(f"Pre-filter result: {meta_query}")

    # Derived physical quantities and propagated errors
    mag_stats = gm.absolute_magnitude_and_errors(
        df["phot_g_mean_mag"],
        df["phot_g_mean_flux_over_error"],
        df["parallax"],
        df["parallax_error"],
    )
    for k, v in mag_stats.items():
        df[k] = v

    df["sigma_bp_rp"] = gm.color_error(
        df["phot_bp_mean_flux_over_error"],
        df["phot_rp_mean_flux_over_error"],
    )
    df["distance_pc"] = 1000.0 / df["parallax"]
    df["c_star"] = gm.corrected_excess_factor(df["phot_bp_rp_excess_factor"], df["bp_rp"])
    df["sigma_c_star"] = gm.sigma_c_star(df["phot_g_mean_mag"])
    df["c_star_ratio"] = np.abs(df["c_star"]) / df["sigma_c_star"]

    with np.errstate(divide="ignore", invalid="ignore"):
        df["bp_blend_frac"] = np.where(
            df["phot_bp_n_obs"] > 0,
            df["phot_bp_n_blended_transits"] / df["phot_bp_n_obs"],
            np.nan,
        )
        df["rp_blend_frac"] = np.where(
            df["phot_rp_n_obs"] > 0,
            df["phot_rp_n_blended_transits"] / df["phot_rp_n_obs"],
            np.nan,
        )

    # Interpolate empirical valley boundaries
    df["ms_p995_at_c"] = np.interp(df["bp_rp"], ms_c, ms_p995)
    df["wd_upper_at_c"] = np.interp(df["bp_rp"], wd_c, wd_upper_env)
    df["valley_upper_cut_mg"] = df["ms_p995_at_c"] + 0.50
    df["valley_lower_cut_mg"] = df["wd_upper_at_c"] - 0.30

    # Sequential cut-flow
    n0 = int(len(df))
    m1 = (
        (df["bp_rp"] >= c_min)
        & (df["bp_rp"] <= c_max)
        & ((df["M_G"] - 3.0 * df["sigma_M_G"]) > df["valley_upper_cut_mg"])
        & ((df["M_G"] + 3.0 * df["sigma_M_G"]) < df["valley_lower_cut_mg"])
    )
    n1 = int(m1.sum())

    m2 = m1 & np.isfinite(df["c_star_ratio"]) & (df["c_star_ratio"] <= 3.0)
    n2 = int(m2.sum())

    m3 = (
        m2
        & np.isfinite(df["bp_blend_frac"])
        & np.isfinite(df["rp_blend_frac"])
        & (df["bp_blend_frac"] < 0.10)
        & (df["rp_blend_frac"] < 0.10)
    )
    n3 = int(m3.sum())

    m4 = m3 & (df["ipd_frac_multi_peak"] <= 2)
    n4 = int(m4.sum())

    gold = df.loc[m4].copy().reset_index(drop=True)
    gold["ruwe_clean"] = gold["ruwe"] <= 1.4

    n4_ruwe_clean = int(gold["ruwe_clean"].sum())
    n4_ruwe_high = int((~gold["ruwe_clean"]).sum())

    cutflow = {
        "query": meta_query,
        "color_domain": {"c_min": c_min, "c_max": c_max},
        "cutflow": [
            {"step": "N0", "description": "ADQL two-segment linear envelope (d<=250 pc, plx/err>=15, dec>-28, |b|>20, 0.225<=BP-RP<=1.575; >=0.38 mag MS & >=0.68 mag WD margins)", "count": n0},
            {"step": "N1", "description": "Inside empirical valley (3*sigma_M_G margin from MS_p995+0.50 and WD_upper-0.30)", "count": n1},
            {"step": "N2", "description": "Riello et al. (2021) photometric excess |C*| <= 3*sigma_C*(G)", "count": n2},
            {"step": "N3", "description": "BP and RP blended transit fraction < 0.10", "count": n3},
            {"step": "N4", "description": "Gold Valley: ipd_frac_multi_peak <= 2", "count": n4},
        ],
        "ruwe_breakdown_on_N4": {
            "ruwe_le_1p4": n4_ruwe_clean,
            "ruwe_gt_1p4": n4_ruwe_high,
        },
    }

    PROC_DIR.mkdir(parents=True, exist_ok=True)
    with open(CUTFLOW_PATH, "w", encoding="utf-8") as f:
        json.dump(cutflow, f, indent=2)

    print("Cut-flow summary:")
    for item in cutflow["cutflow"]:
        print(f"  {item['step']}: {item['count']} ({item['description']})")
    print(f"  RUWE <= 1.4: {n4_ruwe_clean} | RUWE > 1.4: {n4_ruwe_high}")

    if n4 < 15 or n4 > 1500:
        gold.to_csv(GOLD_CSV, index=False)
        raise SystemExit(
            f"REPLAN_TRIGGER: Gold Valley count N4={n4} is outside [15, 1500]. "
            "Saved partial gold table and stopping before auxiliary queries."
        )

    source_ids = gold["source_id"].astype(int).tolist()

    print("Querying gaiadr3.vari_summary for Gold Valley sources...")
    vari_cols = (
        "source_id, num_selected_g_fov, mean_mag_g_fov, std_dev_mag_g_fov, "
        "range_mag_g_fov, median_mag_g_fov, iqr_mag_g_fov, "
        "in_vari_classification_result, in_vari_eclipsing_binary, in_vari_rrlyrae, "
        "in_vari_cepheid, in_vari_planetary_transit, in_vari_short_timescale, "
        "in_vari_long_period_variable, in_vari_rotation_modulation, "
        "in_vari_ms_oscillator, in_vari_agn, in_vari_microlensing, in_vari_compact_companion"
    )
    df_vari = query_by_source_ids("gaiadr3.vari_summary", vari_cols, source_ids, VARI_CSV, force=args.force)

    print("Querying gaiadr3.nss_two_body_orbit for Gold Valley sources...")
    nss_cols = (
        "source_id, nss_solution_type, period, period_error, eccentricity, eccentricity_error, "
        "semi_amplitude_primary, mass_ratio, goodness_of_fit, significance"
    )
    df_nss = query_by_source_ids("gaiadr3.nss_two_body_orbit", nss_cols, source_ids, NSS_CSV, force=args.force)

    if not df_vari.empty:
        df_vari = df_vari.drop_duplicates(subset=["source_id"]).copy()
        df_vari["in_gaia_vari_summary"] = True
        gold = gold.merge(df_vari, on="source_id", how="left")
        gold["in_gaia_vari_summary"] = gold["in_gaia_vari_summary"].fillna(False)
    else:
        gold["in_gaia_vari_summary"] = False

    if not df_nss.empty:
        df_nss = df_nss.drop_duplicates(subset=["source_id"]).copy()
        df_nss["in_gaia_nss_two_body"] = True
        gold = gold.merge(df_nss, on="source_id", how="left", suffixes=("", "_nss"))
        gold["in_gaia_nss_two_body"] = gold["in_gaia_nss_two_body"].fillna(False)
    else:
        gold["in_gaia_nss_two_body"] = False

    gold.to_csv(GOLD_CSV, index=False)
    print(f"Saved Gold Valley catalog ({len(gold)} rows) to {GOLD_CSV}")
    print(
        f"Gaia vari_summary matches: {int(gold['in_gaia_vari_summary'].sum())} | "
        f"phot_variable_flag=='VARIABLE': {int((gold['phot_variable_flag'] == 'VARIABLE').sum())} | "
        f"nss_two_body_orbit matches: {int(gold['in_gaia_nss_two_body'].sum())}"
    )


if __name__ == "__main__":
    main()
