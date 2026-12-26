"""Step 3 (Color #9): Phase 3 refinement — glint rejection, periodic rescue & final catalog.

Applies three forensic improvements on top of the completed 42,231-WD overnight sweep
(without re-downloading a single ZTF curve):
1. Computes trimmed reduced chi-squared (``oid_chi2_red_trim``, dropping the 2 largest
   outlier residuals) for all ``ERUPTIVE_OR_IRREG`` candidates to eliminate 1-frame
   cosmic-ray/satellite/asteroid glints (``SINGLE_FRAME_GLINT_OR_ASTEROID``).
2. Rescues clean low-amplitude dual-band periodic WDs (``oid_ls_fap < 1e-12``,
   ``oid_ls_r2 >= 0.15``, ``oid_ls_amp_pp >= 0.03`` and ``>= 1.8 * med_err``,
   ``oid_ls_band_agree == True``), incrementally fetching their 30" Gaia DR3 neighbors
   and AAVSO VSX cross-matches.
3. Aligns ``QUIET_OR_INSUFFICIENT_ZTF_WD`` vs. ``FALSE_POSITIVE_OID_BLEND_OR_FAINT_NOISE``
   consistently with Color #8 (0-100 pc) so the 0-200 pc synthesis is apples-to-apples.

Outputs:
- ``data/processed/color9_100_200pc_wd_master.csv`` (full 42,231 rows, archived on Zenodo)
- ``data/processed/color9_confirmed_variables_and_eclipsers.csv`` (Git-tracked ultra-pure table)
- ``data/processed/color9_nonquiet_alerts_summary.csv`` (Git-tracked compact summary < 3 MB)
- ``reports/color9_phase3_summary.json``
"""

from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys
from typing import Any

import numpy as np
import pandas as pd

C9_DIR = Path(__file__).resolve().parents[1]
REPO_ROOT = C9_DIR.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from c009_100_200pc_wd_eclipse_sweep.src.step2_overnight_sweep import (
    NB30_CACHE_CSV,
    SAMPLE_CSV,
    SWEEP_ALL_CSV,
    VSX_CACHE_CSV,
    ZTF_DIR,
    _fetch_gaia_neighbors_30arcsec,
    _fetch_vsx,
)
from c009_100_200pc_wd_eclipse_sweep.src.wd200_math import (
    FINAL_ECLIPSING_OR_DIPPER,
    FINAL_ERUPTIVE_OR_IRREG_WD,
    FINAL_FP_OID_OR_NOISE,
    FINAL_PERIODIC_WD,
    FINAL_QUIET_OR_INSUFF,
    classify_astrophysical_signal_class,
    classify_color9_final_bucket,
    compute_trimmed_chi2_red,
    prepare_per_oid_ztf,
    refine_periodic_wd_unaliased,
    solve_narrow_eclipser_period,
)

PROC_DIR = C9_DIR / "data" / "processed"
REP_DIR = C9_DIR / "reports"
MASTER_CSV = PROC_DIR / "color9_100_200pc_wd_master.csv"
CONF_CSV = PROC_DIR / "color9_confirmed_variables_and_eclipsers.csv"
NONQUIET_CSV = PROC_DIR / "color9_nonquiet_alerts_summary.csv"
SUMMARY_JSON = REP_DIR / "color9_phase3_summary.json"
C8_SUMMARY_JSON = REPO_ROOT / "c008_100pc_wd_eclipse_sweep" / "reports" / "color8_phase3_summary.json"


def _compute_glint_metrics(df_eru: pd.DataFrame, pm_map: dict[int, tuple[float, float]]) -> pd.DataFrame:
    """Compute ``oid_chi2_red_trim`` and multi-night burst pairs from cached ZTF CSVs."""
    rows: list[dict[str, Any]] = []
    for _, r in df_eru.iterrows():
        sid = int(r["source_id"])
        pmra, pmdec = pm_map.get(sid, (0.0, 0.0))
        zpath = ZTF_DIR / f"{sid}.csv"
        if not zpath.exists():
            rows.append({"source_id": sid, "oid_chi2_red_trim": float("nan"), "n_burst_pairs_5d": 0})
            continue
        df_z = pd.read_csv(zpath)
        prep = prepare_per_oid_ztf(df_z, float(r["ra"]), float(r["dec"]), pmra=pmra, pmdec=pmdec)
        t, y_rel, dy = prep["t"], prep["y_rel"], prep["dy"]
        chi2_trim = compute_trimmed_chi2_red(y_rel, dy, n_trim=2)
        br_t = np.sort(t[y_rel <= -0.80])
        if len(br_t) > 1:
            dts = np.diff(br_t)
            n_pairs = int(np.sum((dts > 0.3) & (dts < 5.0)))
        else:
            n_pairs = 0
        rows.append({"source_id": sid, "oid_chi2_red_trim": chi2_trim, "n_burst_pairs_5d": n_pairs})
    out = pd.DataFrame(rows)
    out["source_id"] = out["source_id"].astype("Int64")
    return out


def _refine_one_periodic(task: tuple[int, float, float, float, float]) -> dict[str, Any]:
    """Run Nyquist-resolved fast LS + 4-subsample alias duel on one PERIODIC WD."""
    sid, ra, dec, pmra, pmdec = task
    zpath = ZTF_DIR / f"{sid}.csv"
    if not zpath.exists():
        return {"source_id": sid, "ok": False}
    df_z = pd.read_csv(zpath)
    prep = prepare_per_oid_ztf(df_z, ra, dec, pmra=pmra, pmdec=pmdec)
    if len(prep["t"]) < 20:
        return {"source_id": sid, "ok": False}
    ref = refine_periodic_wd_unaliased(prep["t"], prep["y_rel"], prep["dy"], prep["fc"], p_min=0.04, p_max=10.0)
    return {"source_id": sid, "ok": True, **ref}


def _refine_one_eclipser(task: tuple[int, float, float, float, float, float, float, int, float, float, float]) -> dict[str, Any]:
    """Solve orbital period for one ECLIPSE_STRONG / DEEP_DIPPER WD without noise LS fallback."""
    sid, ra, dec, pmra, pmdec, mc_p, mc_fap, mc_base, ray_p, ray_r, ray_w = task
    zpath = ZTF_DIR / f"{sid}.csv"
    if not zpath.exists():
        return {"source_id": sid, "best_period_d": float("nan"), "period_method": "INDETERMINATE_SPARSE_DIPS"}
    df_z = pd.read_csv(zpath)
    prep = prepare_per_oid_ztf(df_z, ra, dec, pmra=pmra, pmdec=pmdec)
    t, y_rel, dy, raw_err = prep["t"], prep["y_rel"], prep["dy"], prep["raw_magerr"]
    dip_snr = y_rel / np.maximum(raw_err, 1e-4)
    sig_dip = (y_rel >= 0.35) & (dip_snr >= 5.0)
    p_ecl, meth = solve_narrow_eclipser_period(
        t, y_rel, dy, sig_dip,
        mc_p=mc_p, mc_fap=mc_fap, mc_n_base=mc_base,
        ray_p=ray_p, ray_r=ray_r, ray_w=ray_w,
    )
    return {"source_id": sid, "best_period_d": p_ecl, "period_method": meth}


def main() -> None:
    """Execute Color #9 Phase 3 refinement and write final tables + summary JSON."""
    PROC_DIR.mkdir(parents=True, exist_ok=True)
    REP_DIR.mkdir(parents=True, exist_ok=True)

    df_all = pd.read_csv(SWEEP_ALL_CSV, dtype={"source_id": "Int64"}, low_memory=False)
    df_sample = pd.read_csv(SAMPLE_CSV, dtype={"source_id": "Int64"})
    pm_map = {
        int(r["source_id"]): (
            float(r["pmra"]) if pd.notna(r["pmra"]) else 0.0,
            float(r["pmdec"]) if pd.notna(r["pmdec"]) else 0.0,
        )
        for _, r in df_sample.iterrows()
    }
    print(f"[1/4] Loaded {len(df_all):,} rows from {SWEEP_ALL_CSV.name}", flush=True)

    # 1. Compute trimmed chi2 on all 516 raw ERUPTIVE_OR_IRREG candidates to catch 1-frame glints.
    df_eru_raw = df_all[df_all["phot_class"] == "ERUPTIVE_OR_IRREG"].copy()
    print(f"[2/4] Computing trimmed chi2 (n_trim=2) on {len(df_eru_raw)} raw eruptive candidates...", flush=True)
    glint_df = _compute_glint_metrics(df_eru_raw, pm_map)
    drop_cols = [c for c in ("oid_chi2_red_trim", "n_burst_pairs_5d") if c in df_all.columns and c in glint_df.columns]
    if drop_cols:
        df_all = df_all.drop(columns=drop_cols)
    df_all = df_all.merge(glint_df, on="source_id", how="left")
    df_all["n_burst_pairs_5d"] = df_all["n_burst_pairs_5d"].fillna(0).astype(int)

    # Reject single-frame bright cosmic-ray/satellite/asteroid glints.
    glint_mask = (df_all["phot_class"] == "ERUPTIVE_OR_IRREG") & (
        df_all["oid_chi2_red_trim"].isna() | (df_all["oid_chi2_red_trim"] < 3.0)
    )
    n_glints = int(glint_mask.sum())
    df_all.loc[glint_mask, "phot_class"] = "FP_OID_OR_NOISE"
    df_all.loc[glint_mask, "fp_reason"] = "SINGLE_FRAME_GLINT_OR_ASTEROID"
    df_all.loc[glint_mask, "best_period_d"] = float("nan")
    print(f"  Rejected {n_glints} single-frame glint/asteroid false eruptives!", flush=True)

    # 2. Rescue clean low-amplitude dual-band periodic WDs.
    both_rich = (df_all["oid_n_g"] >= 30) & (df_all["oid_n_r"] >= 30)
    rescue_mask = (
        both_rich
        & (df_all["oid_ls_fap"] < 1e-12)
        & (df_all["oid_ls_r2"] >= 0.15)
        & (df_all["oid_ls_band_agree"] == True)
        & (df_all["oid_ls_amp_pp"] >= 0.03)
        & (df_all["oid_ls_amp_pp"] >= 1.8 * df_all["oid_med_magerr"].fillna(1.0))
        & (df_all["phot_class"] != "PERIODIC")
        & (df_all["phot_class"] != "ECLIPSE_STRONG")
    )
    n_rescued = int(rescue_mask.sum())
    df_all.loc[rescue_mask, "phot_class"] = "PERIODIC"
    df_all.loc[rescue_mask, "best_period_d"] = df_all.loc[rescue_mask, "oid_ls_period_d"]
    df_all.loc[rescue_mask, "fp_reason"] = "NONE"
    print(f"  Rescued {n_rescued} clean low-amplitude dual-band periodic WDs!", flush=True)

    # 3. Incremental Gaia 30" neighbor/halo + AAVSO VSX lookup for any newly rescued candidates.
    clean_classes = ["ECLIPSE_STRONG", "DEEP_DIPPER", "PERIODIC", "ERUPTIVE_OR_IRREG"]
    df_clean = df_all[df_all["phot_class"].isin(clean_classes)].copy().reset_index(drop=True)
    print(f"[3/4] Updating 30\" Gaia DR3 halo + AAVSO VSX cross-matches ({len(df_clean)} clean candidates)...", flush=True)
    df_nb = _fetch_gaia_neighbors_30arcsec(df_clean)
    df_nb["brightest_halo_sid"] = df_nb["brightest_halo_sid"].fillna("").astype(str).str.replace(r"\.0$", "", regex=True)
    df_vsx = _fetch_vsx(df_clean)

    # 3b. v1.1 unaliased fine-grid Lomb-Scargle for PERIODIC WDs & narrow-eclipse solver for eclipsers/dippers
    per_rows = df_all[df_all["phot_class"] == "PERIODIC"]
    print(f"  Refining {len(per_rows)} PERIODIC WDs with Nyquist-resolved LS + 4-subsample alias duel...", flush=True)
    per_tasks = [
        (int(r["source_id"]), float(r["ra"]), float(r["dec"]), pm_map.get(int(r["source_id"]), (0.0, 0.0))[0], pm_map.get(int(r["source_id"]), (0.0, 0.0))[1])
        for _, r in per_rows.iterrows()
    ]
    period_methods: dict[int, str] = {}
    if per_tasks:
        with ProcessPoolExecutor(max_workers=12) as pool:
            for res in pool.map(_refine_one_periodic, per_tasks):
                if res.get("ok") and np.isfinite(res["best_period_d"]):
                    m_sid = df_all["source_id"] == res["source_id"]
                    df_all.loc[m_sid, "oid_ls_period_d"] = res["best_period_d"]
                    df_all.loc[m_sid, "oid_ls_power"] = res["best_power"]
                    df_all.loc[m_sid, "oid_ls_r2"] = res["best_r2"]
                    df_all.loc[m_sid, "oid_ls_amp_pp"] = res["best_amp_pp"]
                    df_all.loc[m_sid, "best_period_d"] = res["best_period_d"]
                    period_methods[int(res["source_id"])] = "FINE_LS_UNALIASED"

    ecl_rows = df_all[df_all["phot_class"].isin(["ECLIPSE_STRONG", "DEEP_DIPPER"])]
    print(f"  Refining {len(ecl_rows)} ECLIPSE_STRONG / DEEP_DIPPER WDs with narrow-eclipse solver...", flush=True)
    ecl_tasks = [
        (
            int(r["source_id"]),
            float(r["ra"]),
            float(r["dec"]),
            pm_map.get(int(r["source_id"]), (0.0, 0.0))[0],
            pm_map.get(int(r["source_id"]), (0.0, 0.0))[1],
            float(r["oid_mc_p_mid_d"]) if pd.notna(r.get("oid_mc_p_mid_d")) else float("nan"),
            float(r["oid_mc_fap"]) if pd.notna(r.get("oid_mc_fap")) else float("nan"),
            int(r["oid_mc_n_base_in_arc"]) if pd.notna(r.get("oid_mc_n_base_in_arc")) else -1,
            float(r["oid_ray_period_d"]) if pd.notna(r.get("oid_ray_period_d")) else float("nan"),
            float(r["oid_ray_r"]) if pd.notna(r.get("oid_ray_r")) else float("nan"),
            float(r["oid_ray_arc_width"]) if pd.notna(r.get("oid_ray_arc_width")) else float("nan"),
        )
        for _, r in ecl_rows.iterrows()
    ]
    if ecl_tasks:
        with ProcessPoolExecutor(max_workers=12) as pool:
            for res in pool.map(_refine_one_eclipser, ecl_tasks):
                m_sid = df_all["source_id"] == res["source_id"]
                df_all.loc[m_sid, "best_period_d"] = res["best_period_d"]
                period_methods[int(res["source_id"])] = str(res["period_method"])

    df_m = df_all.merge(df_nb, on="source_id", how="left").merge(df_vsx, on="source_id", how="left")
    df_m["brightest_halo_sid"] = df_m["brightest_halo_sid"].fillna("").astype(str).str.replace(r"\.0$", "", regex=True)
    df_m["period_method"] = [period_methods.get(int(s), "NONE") for s in df_m["source_id"]]
    df_m["astrophysical_signal_class"] = [
        classify_astrophysical_signal_class(str(pc), str(pm))
        for pc, pm in zip(df_m["phot_class"], df_m["period_method"])
    ]
    df_m["field_quality_flag"] = [
        str(hr) if bool(hc) and str(hr) not in ("", "CLEAN", "NOT_CHECKED") else "CLEAN"
        for hc, hr in zip(df_m["bright_halo_contaminated"].fillna(False), df_m["halo_reason"].fillna("CLEAN"))
    ]
    df_m["n_gaia_nb_2p5"] = df_m["n_gaia_nb_2p5"].fillna(0).astype(int)
    df_m["n_gaia_nb_5p0"] = df_m["n_gaia_nb_5p0"].fillna(0).astype(int)
    df_m["bright_halo_contaminated"] = df_m["bright_halo_contaminated"].fillna(False).astype(bool)
    df_m["halo_reason"] = df_m["halo_reason"].fillna("NOT_CHECKED")
    df_m["brightest_halo_same_plx"] = df_m["brightest_halo_same_plx"].fillna(False).astype(bool)
    df_m["in_vsx"] = df_m["in_vsx"].fillna(False).astype(bool)
    df_m["vsx_origin"] = df_m["vsx_origin"].fillna("NOT_CHECKED")

    # 4. Align QUIET vs. FALSE_POSITIVE definition consistently with Color #8.
    raw_alert = (
        (df_m["oid_n_total"] >= 40)
        & (
            (df_m["n_sig_dip_nights"] >= 3)
            | (df_m["n_sig_bright_nights"] >= 3)
            | ((df_m["oid_ls_fap"] < 1e-6) & (df_m["oid_amp_p98_p02"] >= 0.08))
            | ((df_m["oid_chi2_red"] >= 5.0) & (df_m["oid_amp_p98_p02"] >= 0.30))
            | (df_m["max_same_band_oid_offset_mag"] >= 0.15)
            | (df_m["phot_class"].isin(clean_classes))
            | (df_m["fp_reason"] == "SINGLE_FRAME_GLINT_OR_ASTEROID")
        )
    )
    df_m["is_raw_alert"] = raw_alert

    final_buckets: list[str] = []
    final_reasons: list[str] = []
    for _, r in df_m.iterrows():
        if not bool(r["is_raw_alert"]):
            final_buckets.append(FINAL_QUIET_OR_INSUFF)
            final_reasons.append("INSUFFICIENT_ZTF" if int(r["oid_n_total"]) < 40 else "FLAT_OR_QUIET_WD")
            continue
        pc = str(r["phot_class"])
        n25 = int(r["n_gaia_nb_2p5"])
        halo_bad = bool(r["bright_halo_contaminated"])
        fb = classify_color9_final_bucket(pc, n25, halo_bad)
        final_buckets.append(fb)
        if fb == FINAL_FP_OID_OR_NOISE and pc in clean_classes and (n25 >= 1 or halo_bad):
            hrsn = str(r["halo_reason"])
            final_reasons.append(hrsn if hrsn not in ("CLEAN", "NOT_CHECKED") else "GAIA_NEIGHBOR_BLEND_2P5ARC")
        else:
            final_reasons.append(str(r["fp_reason"]))
    df_m["final_bucket"] = final_buckets
    df_m["final_reason"] = final_reasons

    # Keep a compact float-rounded master table (42,231 rows, archived on Zenodo).
    for col in df_m.select_dtypes(include=["float64"]).columns:
        if col in ("ra", "dec", "ra_j2000", "dec_j2000", "oid_mc_p_mid_d", "oid_ray_period_d", "oid_bls_period_d", "oid_ls_period_d", "best_period_d"):
            continue
        df_m[col] = df_m[col].round(4)
    df_m.to_csv(MASTER_CSV, index=False)

    # Confirmed ultra-pure table (tracked in Git).
    conf_buckets = [FINAL_ECLIPSING_OR_DIPPER, FINAL_PERIODIC_WD, FINAL_ERUPTIVE_OR_IRREG_WD]
    priority = {FINAL_ECLIPSING_OR_DIPPER: 0, FINAL_PERIODIC_WD: 1, FINAL_ERUPTIVE_OR_IRREG_WD: 2}
    df_conf = df_m[df_m["final_bucket"].isin(conf_buckets)].copy()
    df_conf["_prio"] = df_conf["final_bucket"].map(priority)
    df_conf = df_conf.sort_values(["_prio", "oid_ls_power", "oid_chi2_red"], ascending=[True, False, False]).drop(columns=["_prio"])
    df_conf.to_csv(CONF_CSV, index=False)

    # Compact Git-tracked summary of the ~9,620 raw non-flat alerts (< 2 MB).
    nq_cols = [
        "source_id", "ra", "dec", "phot_g_mean_mag", "bp_rp", "dist_pc", "M_G", "b",
        "oid_n_total", "oid_amp_p98_p02", "oid_chi2_red", "oid_chi2_red_trim",
        "n_sig_dip_nights", "n_sig_bright_nights", "best_period_d", "period_method",
        "astrophysical_signal_class", "field_quality_flag",
        "brightest_halo_same_plx", "in_vsx", "vsx_name", "vsx_type",
        "final_bucket", "final_reason",
    ]
    df_nq = df_m[df_m["is_raw_alert"]][nq_cols].copy()
    df_nq.to_csv(NONQUIET_CSV, index=False)

    alerts_df = df_m[df_m["is_raw_alert"]]
    bucket_counts = {str(k): int(v) for k, v in df_m["final_bucket"].value_counts().items()}
    reason_counts_alerts = {str(k): int(v) for k, v in alerts_df["final_reason"].value_counts().items()}
    sirius_n = int(((alerts_df["final_reason"] == "BRIGHT_STAR_HALO_GLARE_30ARC") & alerts_df["brightest_halo_same_plx"]).sum())

    c8_sum = json.loads(C8_SUMMARY_JSON.read_text(encoding="utf-8")) if C8_SUMMARY_JSON.exists() else {}
    per_df = df_conf[df_conf["final_bucket"] == FINAL_PERIODIC_WD].sort_values("oid_ls_power", ascending=False)
    eru_df = df_conf[df_conf["final_bucket"] == FINAL_ERUPTIVE_OR_IRREG_WD].sort_values("oid_chi2_red_trim", ascending=False)
    dip_df = df_conf[df_conf["final_bucket"] == FINAL_ECLIPSING_OR_DIPPER].sort_values(["n_sig_dip_nights", "max_sig_dip_mag"], ascending=[False, False])

    summary = {
        "n_total": int(len(df_m)),
        "download_errors": int(df_m["dl_status"].astype(str).str.startswith("err").sum()),
        "ztf_ep_ge_40": int((df_m["oid_n_total"] >= 40).sum()),
        "n_insufficient_ztf": int((df_m["oid_n_total"] < 40).sum()),
        "n_raw_alerts": int(len(alerts_df)),
        "n_glints_trimmed_out": n_glints,
        "n_low_amp_periodics_rescued": n_rescued,
        "final_bucket_counts": bucket_counts,
        "final_reason_counts_alerts": reason_counts_alerts,
        "n_sirius_wide_binaries_killed": sirius_n,
        "n_confirmed_total": int(len(df_conf)),
        "confirmed_vsx_origin": {str(k): int(v) for k, v in df_conf["vsx_origin"].value_counts().items()},
        "master_csv_mb": round(MASTER_CSV.stat().st_size / (1024 * 1024), 3),
        "nonquiet_csv_mb": round(NONQUIET_CSV.stat().st_size / (1024 * 1024), 3),
        "confirmed_csv_mb": round(CONF_CSV.stat().st_size / (1024 * 1024), 3),
        "combined_0_200pc": {
            "n_total_wds": int(len(df_m) + c8_sum.get("n_total", 0)),
            "n_confirmed_total": int(len(df_conf) + c8_sum.get("n_confirmed_total", 0)),
            "n_sirius_wide_binaries": int(sirius_n + c8_sum.get("n_sirius_wide_binaries_killed", 0)),
        },
        "top_periodics": per_df.head(20)[
            ["source_id", "phot_g_mean_mag", "bp_rp", "dist_pc", "M_G", "best_period_d",
             "oid_ls_power", "oid_ls_amp_pp", "in_vsx", "vsx_name", "vsx_type", "vsx_period_d"]
        ].to_dict(orient="records"),
        "top_eruptives": eru_df.head(15)[
            ["source_id", "phot_g_mean_mag", "bp_rp", "dist_pc", "M_G", "b", "oid_amp_p98_p02",
             "oid_chi2_red", "oid_chi2_red_trim", "n_sig_dip_nights", "n_sig_bright_nights",
             "max_sig_bright_mag", "n_burst_pairs_5d", "in_vsx", "vsx_name", "vsx_type"]
        ].to_dict(orient="records"),
        "top_dippers": dip_df.head(15)[
            ["source_id", "phot_g_mean_mag", "bp_rp", "dist_pc", "M_G", "n_sig_dip_nights",
             "max_sig_dip_mag", "oid_chi2_red", "best_period_d", "oid_ray_r", "in_vsx", "vsx_name", "vsx_type"]
        ].to_dict(orient="records"),
    }
    def _rfc8259_clean(obj: Any) -> Any:
        if isinstance(obj, float) and (obj != obj or obj in (float("inf"), float("-inf"))):
            return None
        if isinstance(obj, dict):
            return {k: _rfc8259_clean(v) for k, v in obj.items()}
        if isinstance(obj, list):
            return [_rfc8259_clean(v) for v in obj]
        return obj

    SUMMARY_JSON.write_text(json.dumps(_rfc8259_clean(summary), indent=2, default=str, allow_nan=False), encoding="utf-8")
    print(f"[4/4] Saved summary -> {SUMMARY_JSON}", flush=True)
    print("\nFINAL 5-BUCKET COUNTS (N = 42,231):")
    for k, v in bucket_counts.items():
        print(f"  {k:44s}: {v:6d} ({100.0 * v / len(df_m):5.2f}%)")
    print(f"\nRAW ALERTS: {len(alerts_df):,} | Glints trimmed: {n_glints} | Periodics rescued: {n_rescued} | Sirius wide-bin killed: {sirius_n}")
    print(f"CSV sizes: master={summary['master_csv_mb']} MB, nonquiet={summary['nonquiet_csv_mb']} MB, confirmed={summary['confirmed_csv_mb']} MB")


if __name__ == "__main__":
    main()
