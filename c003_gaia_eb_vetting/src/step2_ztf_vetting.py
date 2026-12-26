"""Step 2 (Color #3): Resumable ZTF DR light-curve download, multi-band period vetting,
5-bucket simplification, and positive-control benchmark against independent VSX & Chen+2020.

How to adapt this script:
- Adjust `rad_arcsec` in `_download_one_ztf()` if analyzing higher proper-motion stars (> 150 mas/yr).
- Change `max_workers` in `download_all_ztf()` if IRSA rate-limits your connection.
- Keep `catflags == 0` with unclipped faint epochs so narrow eclipses are never accidentally discarded.

Outputs:
  - data/raw/ztf/{source_id}.csv (cached per star; resumable)
  - data/processed/color3_eb_vetting_master.csv (456 rows)
  - reports/color3_phase2_summary.json
"""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor, as_completed
import io
import json
from pathlib import Path
import sys
import time
from typing import Any

import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from c003_gaia_eb_vetting.src.eb_vetting_math import (
    GAIA_DR3_EPOCH_MJD,
    angular_separation_arcsec,
    blind_ztf_period_search,
    classify_eb_vetting,
    classify_ztf_eclipse_morphology,
    compare_periods,
    lightcurve_basic_stats,
    mjd_to_bjd_tdb_mid_exposure,
    phase_folded_variance_reduction,
    propagate_gaia_to_epoch,
    select_final_period,
)

C3_DIR = Path(__file__).resolve().parents[1]
RAW_DIR = C3_DIR / "data" / "raw"
ZTF_DIR = RAW_DIR / "ztf"
PROC_DIR = C3_DIR / "data" / "processed"
REP_DIR = C3_DIR / "reports"

EMPTY_ZTF_HEADER = "oid,expid,hjd,mjd,mag,magerr,catflags,filtercode,ra,dec\n"


def _download_one_ztf(row_info: tuple[int, float, float, float]) -> tuple[int, str]:
    """Download one ZTF DR CSV light curve from IRSA and cache it locally (skips if already cached)."""
    sid, ra2020, dec2020, pm_tot = row_info
    out_path = ZTF_DIR / f"{sid}.csv"
    if out_path.exists():
        return sid, "cached"

    rad_arcsec = 2.5 if (np.isfinite(pm_tot) and pm_tot > 150.0) else 2.0
    rad_deg = rad_arcsec / 3600.0
    url = (
        f"https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves"
        f"?POS=CIRCLE+{ra2020:.6f}+{dec2020:.6f}+{rad_deg:.6f}&BAD_CATFLAGS_MASK=32768&FORMAT=csv"
    )
    last_err = ""
    for attempt in range(1, 5):
        try:
            r = requests.get(url, timeout=120)
            if r.status_code == 200:
                txt = r.text.strip()
                if not txt:
                    out_path.write_text(EMPTY_ZTF_HEADER, encoding="utf-8")
                    return sid, "empty"
                first_line = txt.splitlines()[0].lower()
                if ("mjd" in first_line) or ("oid" in first_line):
                    if len(txt.splitlines()) <= 1:
                        out_path.write_text(EMPTY_ZTF_HEADER, encoding="utf-8")
                        return sid, "empty"
                    out_path.write_text(txt + "\n", encoding="utf-8")
                    return sid, "downloaded"
                # Unexpected HTML/error message on 200
                raise RuntimeError(f"Unexpected body: {txt[:120]}")
            raise RuntimeError(f"HTTP {r.status_code}: {r.text[:120]}")
        except Exception as exc:
            last_err = f"{type(exc).__name__}: {exc}"
            if attempt < 4:
                time.sleep(min(3 * (2 ** (attempt - 1)), 25))
    return sid, f"failed:{last_err}"


def download_all_ztf(df: pd.DataFrame, max_workers: int = 5) -> dict[str, int]:
    """Fetch all uncached ZTF DR light curves concurrently and return status counts."""
    ZTF_DIR.mkdir(parents=True, exist_ok=True)
    pm_tot = np.hypot(df["pmra"].fillna(0.0).to_numpy(dtype=np.float64), df["pmdec"].fillna(0.0).to_numpy(dtype=np.float64))
    tasks = [
        (int(r["source_id"]), float(r["ra_j2020"]), float(r["dec_j2020"]), float(pm_tot[i]))
        for i, (_, r) in enumerate(df.iterrows())
    ]

    counts = {"cached": 0, "downloaded": 0, "empty": 0, "failed": 0}
    failed_list: list[tuple[int, str]] = []
    done = 0
    print(f"[1/3] Downloading/checking ZTF DR light curves for {len(tasks)} targets (workers={max_workers})...", flush=True)
    with ThreadPoolExecutor(max_workers=max_workers) as pool:
        futs = [pool.submit(_download_one_ztf, t) for t in tasks]
        for fut in as_completed(futs):
            sid, status = fut.result()
            done += 1
            if status in counts:
                counts[status] += 1
            else:
                counts["failed"] += 1
                failed_list.append((sid, status))
            if done % 25 == 0 or done == len(tasks):
                print(
                    f"  ZTF download: {done}/{len(tasks)} | dl={counts['downloaded']} cached={counts['cached']} empty={counts['empty']} fail={counts['failed']}",
                    flush=True,
                )
    if failed_list:
        print(f"  WARNING: {len(failed_list)} ZTF downloads failed (first 5): {failed_list[:5]}", flush=True)
    return counts


def _load_clean_ztf_bands(row: pd.Series) -> tuple[dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]], int, int]:
    """Load one cached ZTF CSV, filter `catflags == 0` and epoch-propagated sep <= 2\", convert to BJD_TDB."""
    sid = int(row["source_id"])
    path = ZTF_DIR / f"{sid}.csv"
    empty = {"zr": (np.array([]), np.array([]), np.array([])), "zg": (np.array([]), np.array([]), np.array([]))}
    if not path.exists():
        return empty, 0, 0
    try:
        zdf = pd.read_csv(path)
    except Exception:
        return empty, 0, 0
    if zdf.empty or "mjd" not in zdf.columns or "mag" not in zdf.columns:
        return empty, 0, 0

    n_raw = len(zdf)
    if "catflags" in zdf.columns:
        zdf = zdf[pd.to_numeric(zdf["catflags"], errors="coerce") == 0].copy()
    if zdf.empty:
        return empty, n_raw, 0

    mjd = pd.to_numeric(zdf["mjd"], errors="coerce").to_numpy(dtype=np.float64)
    mag = pd.to_numeric(zdf["mag"], errors="coerce").to_numpy(dtype=np.float64)
    err = pd.to_numeric(zdf["magerr"], errors="coerce").to_numpy(dtype=np.float64)
    good = np.isfinite(mjd) & np.isfinite(mag) & np.isfinite(err) & (err > 0.0)

    if "ra" in zdf.columns and "dec" in zdf.columns:
        z_ra = pd.to_numeric(zdf["ra"], errors="coerce").to_numpy(dtype=np.float64)
        z_dec = pd.to_numeric(zdf["dec"], errors="coerce").to_numpy(dtype=np.float64)
        ra_g, dec_g = propagate_gaia_to_epoch(
            float(row["ra"]),
            float(row["dec"]),
            float(row["pmra"]) if pd.notna(row["pmra"]) else 0.0,
            float(row["pmdec"]) if pd.notna(row["pmdec"]) else 0.0,
            GAIA_DR3_EPOCH_MJD,
            mjd,
        )
        sep = angular_separation_arcsec(ra_g, dec_g, z_ra, z_dec)
        good &= np.isfinite(sep) & (sep <= 2.0)

    zdf = zdf.loc[good].copy()
    if zdf.empty:
        return empty, n_raw, 0
    n_clean_tot = len(zdf)

    # Convert mid-exposure MJD -> BJD_TDB once for all clean points
    bjd_all = mjd_to_bjd_tdb_mid_exposure(
        pd.to_numeric(zdf["mjd"], errors="coerce").to_numpy(dtype=np.float64),
        float(row["ra"]),
        float(row["dec"]),
        exptime_s=30.0,
    )
    mag_all = pd.to_numeric(zdf["mag"], errors="coerce").to_numpy(dtype=np.float64)
    err_all = pd.to_numeric(zdf["magerr"], errors="coerce").to_numpy(dtype=np.float64)
    filt = zdf["filtercode"].astype(str).str.strip().to_numpy()

    out = {}
    for band in ("zr", "zg"):
        mb = filt == band
        if np.any(mb):
            order = np.argsort(bjd_all[mb])
            out[band] = (bjd_all[mb][order], mag_all[mb][order], err_all[mb][order])
        else:
            out[band] = (np.array([]), np.array([]), np.array([]))
    return out, n_raw, n_clean_tot


def analyze_all(df: pd.DataFrame) -> pd.DataFrame:
    """Run multi-band ZTF period vetting, 5-bucket classification, and VSX/Chen+2020 comparisons."""
    print(f"[2/3] Running multi-band ZTF vetting on all {len(df)} targets...", flush=True)
    records: list[dict[str, Any]] = []
    t0 = time.time()

    for i, (_, row) in enumerate(df.iterrows()):
        sid = int(row["source_id"])
        bands, n_raw, n_clean_tot = _load_clean_ztf_bands(row)
        t_zr, m_zr, e_zr = bands["zr"]
        t_zg, m_zg, e_zg = bands["zg"]
        st_zr = lightcurve_basic_stats(m_zr, e_zr)
        st_zg = lightcurve_basic_stats(m_zg, e_zg)
        n_zr, n_zg = int(st_zr["n_obs"]), int(st_zg["n_obs"])

        # Choose primary & secondary bands
        if n_zr >= 30 and not (n_zg > 1.5 * n_zr and n_zr < 60):
            prim_band, sec_band = "zr", "zg"
            t_p, m_p, e_p, st_p = t_zr, m_zr, e_zr, st_zr
            t_s, m_s, e_s = t_zg, m_zg, e_zg
        elif n_zg >= n_zr:
            prim_band, sec_band = "zg", "zr"
            t_p, m_p, e_p, st_p = t_zg, m_zg, e_zg, st_zg
            t_s, m_s, e_s = t_zr, m_zr, e_zr
        else:
            prim_band, sec_band = "zr", "zg"
            t_p, m_p, e_p, st_p = t_zr, m_zr, e_zr, st_zr
            t_s, m_s, e_s = t_zg, m_zg, e_zg

        n_prim, n_sec = int(len(m_p)), int(len(m_s))
        p_gaia = float(row["gaia_period_d"])
        has_scan_flag = bool(
            (pd.notna(row["ruwe"]) and float(row["ruwe"]) >= 1.4)
            or (pd.notna(row["ipd_frac_multi_peak"]) and float(row["ipd_frac_multi_peak"]) >= 10)
            or (pd.notna(row["spearman_corr_ipd_g_fov"]) and abs(float(row["spearman_corr_ipd_g_fov"])) >= 0.5)
            or (pd.notna(row["scan_angle_model_ampl_sig_g_fov"]) and float(row["scan_angle_model_ampl_sig_g_fov"]) >= 5.0)
            or (pd.notna(row["n_gaia_nb_2arcsec"]) and int(row["n_gaia_nb_2arcsec"]) > 0)
        )

        rec: dict[str, Any] = {
            "source_id": sid,
            "ztf_n_raw": n_raw,
            "ztf_n_clean_total": n_clean_tot,
            "ztf_n_zr": n_zr,
            "ztf_n_zg": n_zg,
            "ztf_zr_wmean": st_zr["wmean_mag"],
            "ztf_zr_chi2_red": st_zr["chi2_red"],
            "ztf_zr_amp_98_2": st_zr["amp_98_2"],
            "ztf_zr_faint_skew": st_zr["faint_tail_skew"],
            "ztf_zg_wmean": st_zg["wmean_mag"],
            "ztf_zg_chi2_red": st_zg["chi2_red"],
            "ztf_zg_amp_98_2": st_zg["amp_98_2"],
            "ztf_zg_faint_skew": st_zg["faint_tail_skew"],
            "prim_band": prim_band,
            "sec_band": sec_band,
            "n_prim": n_prim,
            "n_sec": n_sec,
            "prim_baseline_d": float(t_p[-1] - t_p[0]) if n_prim >= 2 else np.nan,
            "prim_chi2_red": st_p["chi2_red"],
            "prim_amp_98_2": st_p["amp_98_2"],
            "prim_faint_skew": st_p["faint_tail_skew"],
            "has_scan_angle_or_nb_flag": has_scan_flag,
        }

        if n_prim >= 30:
            blind = blind_ztf_period_search(t_p, m_p, e_p, min_period_d=0.05, max_period_d=50.0)
            sel = select_final_period(t_p, m_p, e_p, p_gaia, blind)
            rec.update(sel)

            sec_r2 = sec_fp = sec_amp = np.nan
            sec_r2_p = sec_r2_2p = sec_r2_05p = np.nan
            if n_sec >= 30 and np.isfinite(sel["final_period_d"]):
                s_stats = phase_folded_variance_reduction(t_s, m_s, e_s, sel["final_period_d"])
                sec_r2 = s_stats["r2_phase"]
                sec_fp = s_stats["f_pval"]
                sec_amp = s_stats["phase_amp"]
            if n_sec >= 30 and np.isfinite(p_gaia) and p_gaia > 0.0:
                sec_r2_p = phase_folded_variance_reduction(t_s, m_s, e_s, p_gaia)["r2_phase"]
                sec_r2_2p = phase_folded_variance_reduction(t_s, m_s, e_s, 2.0 * p_gaia)["r2_phase"]
                sec_r2_05p = phase_folded_variance_reduction(t_s, m_s, e_s, 0.5 * p_gaia)["r2_phase"]

            morph_cls, has_dip = classify_ztf_eclipse_morphology(t_p, m_p, e_p, sel["final_period_d"])
            rec["sec_r2_at_final_p"] = sec_r2
            rec["sec_f_pval_at_final_p"] = sec_fp
            rec["sec_phase_amp"] = sec_amp
            rec["sec_r2_at_p"] = sec_r2_p
            rec["sec_r2_at_2p"] = sec_r2_2p
            rec["sec_r2_at_05p"] = sec_r2_05p
            rec["ztf_morphology_class"] = morph_cls
            rec["has_distinct_ztf_eclipse_dip"] = bool(has_dip)

            if prim_band == "zr":
                amp_zr, amp_zg = sel["final_amp"], sec_amp
            else:
                amp_zg, amp_zr = sel["final_amp"], sec_amp
            rec["amp_ratio_g_over_r"] = (
                float(amp_zg / amp_zr)
                if (np.isfinite(amp_zg) and np.isfinite(amp_zr) and amp_zr > 0.02 and n_zr >= 30 and n_zg >= 30)
                else np.nan
            )

            sec_r2_use, sec_fp_use = sec_r2, sec_fp
            if (
                sel["period_rel"] == "EXACT_MATCH"
                and np.isfinite(sec_r2_p)
                and (not np.isfinite(sec_r2) or sec_r2_p > sec_r2 + 0.15)
            ):
                sec_r2_use = sec_r2_p
                sec_fp_use = np.nan
                sel["final_period_d"] = float(p_gaia)
                rec["final_period_d"] = float(p_gaia)
                rec["sec_r2_at_final_p"] = float(sec_r2_p)

            v_cls, v_reason = classify_eb_vetting(
                n_obs_best=n_prim,
                chi2_red=st_p["chi2_red"],
                amp_98_2=st_p["amp_98_2"],
                gaia_r2=sel["gaia_r2"],
                gaia_f_pval=sel["gaia_f_pval"],
                gaia_amp=sel["gaia_amp"],
                best_r2=sel["final_r2"],
                best_f_pval=sel["final_f_pval"],
                best_amp=sel["final_amp"],
                best_dip_snr=sel["final_dip_snr"],
                period_rel=sel["period_rel"],
                odd_even_sigma=sel["oe_gaia_sigma"],
                has_scan_angle_flag=has_scan_flag,
                sec_r2=sec_r2_use,
                sec_f_pval=sec_fp_use,
            )
            rec["vetting_class"] = v_cls
            rec["vetting_reason"] = v_reason
        else:
            rec.update(
                {
                    "final_period_d": np.nan,
                    "final_r2": np.nan,
                    "final_f_pval": np.nan,
                    "final_amp": np.nan,
                    "final_dip_snr": np.nan,
                    "period_rel": "NO_PERIOD",
                    "selection_source": "LOW_N_ZTF",
                    "possible_equal_minima_2x_alias": False,
                    "gaia_r2": np.nan,
                    "gaia_f_pval": np.nan,
                    "gaia_amp": np.nan,
                    "gaia_dip_snr": np.nan,
                    "gaia2x_r2": np.nan,
                    "gaia05x_r2": np.nan,
                    "oe_gaia_sigma": np.nan,
                    "blind_period_d": np.nan,
                    "blind_r2": np.nan,
                    "blind_method": "NONE",
                    "ls_fap": np.nan,
                    "sec_r2_at_final_p": np.nan,
                    "sec_f_pval_at_final_p": np.nan,
                    "sec_phase_amp": np.nan,
                    "sec_r2_at_p": np.nan,
                    "sec_r2_at_2p": np.nan,
                    "sec_r2_at_05p": np.nan,
                    "ztf_morphology_class": "LOW_SNR_OR_AMBIGUOUS_SHAPE",
                    "has_distinct_ztf_eclipse_dip": False,
                    "amp_ratio_g_over_r": np.nan,
                    "vetting_class": "INSUFFICIENT_ZTF_DATA",
                    "vetting_reason": "LOW_N_ZTF",
                }
            )
        records.append(rec)
        if (i + 1) % 25 == 0 or (i + 1) == len(df):
            dt = time.time() - t0
            print(f"  Vetted {i + 1}/{len(df)} targets ({dt:.1f}s elapsed)", flush=True)

    res_df = pd.DataFrame(records)
    merged = df.merge(res_df, on="source_id", how="left")
    merged["vsx_period_d"] = pd.to_numeric(merged.get("vsx_period"), errors="coerce")
    merged["chen_per_d"] = pd.to_numeric(merged.get("chen_per"), errors="coerce")
    merged["is_auto_gaia_vsx"] = (
        merged["vsx_name"].astype(str).str.startswith("Gaia DR3")
        | merged["vsx_name"].astype(str).str.startswith("Gaia EDR3")
    )
    merged["vsx_vs_gaia_period_rel"] = [
        compare_periods(float(pg), float(pv)) if pd.notna(pv) else "NO_PERIOD"
        for pg, pv in zip(merged["gaia_period_d"], merged["vsx_period_d"])
    ]
    merged["ztf_vs_vsx_period_rel"] = [
        compare_periods(float(pv), float(pz)) if (pd.notna(pv) and pd.notna(pz)) else "NO_PERIOD"
        for pv, pz in zip(merged["vsx_period_d"], merged["final_period_d"])
    ]
    merged["ztf_vs_chen_period_rel"] = [
        compare_periods(float(pc), float(pz)) if (pd.notna(pc) and pd.notna(pz)) else "NO_PERIOD"
        for pc, pz in zip(merged["chen_per_d"], merged["final_period_d"])
    ]
    return merged


def build_summary(m: pd.DataFrame, dl_counts: dict[str, int]) -> dict[str, Any]:
    """Aggregate master-table counts, quality strata, and independent VSX/Chen+2020 benchmark metrics."""
    vc = m["vetting_class"].value_counts().to_dict()
    vc_pct = {k: round(100.0 * v / len(m), 1) for k, v in vc.items()}

    # Breakdowns
    rank_bin = pd.cut(m["global_ranking"], bins=[0.0, 0.5, 0.6, 1.0], labels=["<0.5", "0.5-0.6", ">=0.6"], include_lowest=True)
    by_rank = pd.crosstab(rank_bin, m["vetting_class"]).to_dict()
    by_flag = pd.crosstab(m["has_scan_angle_or_nb_flag"], m["vetting_class"]).to_dict()
    by_nb2 = pd.crosstab(m["n_gaia_nb_2arcsec"] > 0, m["vetting_class"]).to_dict()
    by_gal = pd.crosstab(m["b"].abs() < 15.0, m["vetting_class"]).to_dict()
    by_vsx_origin = pd.crosstab(m["is_auto_gaia_vsx"], m["vetting_class"]).to_dict()

    # Positive control benchmark: independent non-Gaia VSX entries
    ind_vsx = m[m["vsx_matched"] & (~m["is_auto_gaia_vsx"]) & m["vsx_period_d"].notna()].copy()
    ind_vsx_obs = ind_vsx[ind_vsx["n_prim"] >= 30].copy()
    ind_vsx_conf = ind_vsx_obs[ind_vsx_obs["vetting_class"].str.startswith("CONFIRMED_EB")]
    ind_vsx_agree_exact = int((ind_vsx_conf["ztf_vs_vsx_period_rel"] == "EXACT_MATCH").sum())
    ind_vsx_agree_harm = int(
        ind_vsx_conf["ztf_vs_vsx_period_rel"].isin(["EXACT_MATCH", "DOUBLE_GAIA_2X", "HALF_GAIA_0.5X"]).sum()
    )

    # Specifically the 31 where VSX disagrees with Gaia DR3
    dis = ind_vsx[ind_vsx["vsx_vs_gaia_period_rel"] != "EXACT_MATCH"].copy()
    dis_obs = dis[dis["n_prim"] >= 30].copy()
    dis_conf = dis_obs[dis_obs["vetting_class"].str.startswith("CONFIRMED_EB")]
    dis_match_vsx_exact = int((dis_conf["ztf_vs_vsx_period_rel"] == "EXACT_MATCH").sum())
    dis_match_vsx_2x05 = int(
        dis_conf["ztf_vs_vsx_period_rel"].isin(["EXACT_MATCH", "DOUBLE_GAIA_2X", "HALF_GAIA_0.5X"]).sum()
    )

    # Chen+2020 benchmark
    chen = m[m["chen_matched"] & m["chen_per_d"].notna()].copy()
    chen_obs = chen[chen["n_prim"] >= 30].copy()
    chen_conf = chen_obs[chen_obs["vetting_class"].str.startswith("CONFIRMED_EB")]
    chen_exact = int((chen_conf["ztf_vs_chen_period_rel"] == "EXACT_MATCH").sum())

    # Newly corrected periods among unvetted auto-Gaia VSX stars!
    auto_corr = m[
        m["is_auto_gaia_vsx"] & (m["vetting_class"] == "CONFIRMED_EB_PERIOD_CORRECTED")
    ].sort_values("final_r2", ascending=False)
    top_auto_corr = []
    for _, r in auto_corr.head(15).iterrows():
        top_auto_corr.append(
            {
                "source_id": int(r["source_id"]),
                "dist_pc": round(float(r["dist_pc"]), 1),
                "G": round(float(r["phot_g_mean_mag"]), 2),
                "gaia_period_d": round(float(r["gaia_period_d"]), 5),
                "ztf_period_d": round(float(r["final_period_d"]), 5),
                "period_rel": str(r["period_rel"]),
                "final_r2": round(float(r["final_r2"]), 3),
                "final_amp": round(float(r["final_amp"]), 3),
                "n_prim": int(r["n_prim"]),
                "selection_source": str(r["selection_source"]),
            }
        )

    # Also list any CONFIRMED_EB_PERIOD_CORRECTED across all 456
    corr_counts = m.loc[m["vetting_class"] == "CONFIRMED_EB_PERIOD_CORRECTED", "period_rel"].value_counts().to_dict()
    fp_reasons = m.loc[m["vetting_class"] == "FALSE_POSITIVE_FLAT_OR_BLENDED", "vetting_reason"].value_counts().to_dict()

    return {
        "n_total": int(len(m)),
        "ztf_download_counts": dl_counts,
        "vetting_class_counts": vc,
        "vetting_class_pct": vc_pct,
        "period_corrected_breakdown": corr_counts,
        "false_positive_reasons": fp_reasons,
        "by_global_ranking": {str(k): {str(kk): int(vv) for kk, vv in v.items()} for k, v in by_rank.items()},
        "by_scan_angle_or_nb_flag": {str(k): {str(kk): int(vv) for kk, vv in v.items()} for k, v in by_flag.items()},
        "by_nb_2arcsec": {str(k): {str(kk): int(vv) for kk, vv in v.items()} for k, v in by_nb2.items()},
        "by_gal_plane_abs_b_lt_15": {str(k): {str(kk): int(vv) for kk, vv in v.items()} for k, v in by_gal.items()},
        "by_auto_gaia_vsx": {str(k): {str(kk): int(vv) for kk, vv in v.items()} for k, v in by_vsx_origin.items()},
        "positive_control_benchmark": {
            "ind_vsx_total": int(len(ind_vsx)),
            "ind_vsx_with_ztf_ge30": int(len(ind_vsx_obs)),
            "ind_vsx_confirmed_eb": int(len(ind_vsx_conf)),
            "ind_vsx_agree_exact": ind_vsx_agree_exact,
            "ind_vsx_agree_exact_or_2x05": ind_vsx_agree_harm,
            "ind_vsx_class_counts": ind_vsx_obs["vetting_class"].value_counts().to_dict(),
            "vsx_disagrees_gaia_total": int(len(dis)),
            "vsx_disagrees_gaia_with_ztf_ge30": int(len(dis_obs)),
            "vsx_disagrees_gaia_confirmed_eb": int(len(dis_conf)),
            "vsx_disagrees_gaia_matched_vsx_exact": dis_match_vsx_exact,
            "vsx_disagrees_gaia_matched_vsx_2x05": dis_match_vsx_2x05,
            "chen20_total": int(len(chen)),
            "chen20_with_ztf_ge30": int(len(chen_obs)),
            "chen20_confirmed_eb": int(len(chen_conf)),
            "chen20_agree_exact": chen_exact,
        },
        "n_auto_gaia_vsx_period_corrected": int(len(auto_corr)),
        "top_auto_gaia_vsx_corrected": top_auto_corr,
    }


def main() -> None:
    """Execute Phase 2 end-to-end: download/reuse ZTF cache, vet all stars, and save CSV/JSON outputs."""
    import argparse

    parser = argparse.ArgumentParser(description="Color #3 Phase 2 ZTF EB vetting.")
    parser.add_argument("--reclassify-only", action="store_true", help="Re-apply classify_eb_vetting to existing master CSV.")
    args = parser.parse_args()

    PROC_DIR.mkdir(parents=True, exist_ok=True)
    REP_DIR.mkdir(parents=True, exist_ok=True)
    out_csv = PROC_DIR / "color3_eb_vetting_master.csv"
    out_json = REP_DIR / "color3_phase2_summary.json"

    if args.reclassify_only:
        master = pd.read_csv(out_csv, dtype={"source_id": "int64"}, low_memory=False)
        old_p2 = json.loads(out_json.read_text(encoding="utf-8")) if out_json.exists() else {}
        dl_counts = old_p2.get("ztf_download_counts", {"cached": len(master), "downloaded": 0, "empty": 0, "failed": 0})
        new_cls, new_rsn = [], []
        for _, r in master.iterrows():
            s_r2_fin = float(r["sec_r2_at_final_p"]) if pd.notna(r.get("sec_r2_at_final_p")) else np.nan
            s_r2_p = float(r["sec_r2_at_p"]) if pd.notna(r.get("sec_r2_at_p")) else np.nan
            s_r2_use = s_r2_fin
            s_fp_use = float(r["sec_f_pval_at_final_p"]) if pd.notna(r.get("sec_f_pval_at_final_p")) else np.nan
            if (
                str(r["period_rel"]) == "EXACT_MATCH"
                and np.isfinite(s_r2_p)
                and (not np.isfinite(s_r2_fin) or s_r2_p > s_r2_fin + 0.15)
            ):
                s_r2_use = s_r2_p
                s_fp_use = np.nan
                # Keep unshifted P_Gaia when it aligns the secondary-band eclipse far better
                master.loc[_, "final_period_d"] = float(r["gaia_period_d"])
                master.loc[_, "sec_r2_at_final_p"] = s_r2_p
            vc, vr = classify_eb_vetting(
                n_obs_best=int(r["n_prim"]) if pd.notna(r["n_prim"]) else 0,
                chi2_red=float(r["prim_chi2_red"]) if pd.notna(r["prim_chi2_red"]) else np.nan,
                amp_98_2=float(r["prim_amp_98_2"]) if pd.notna(r["prim_amp_98_2"]) else np.nan,
                gaia_r2=float(r["gaia_r2"]) if pd.notna(r["gaia_r2"]) else np.nan,
                gaia_f_pval=float(r["gaia_f_pval"]) if pd.notna(r["gaia_f_pval"]) else np.nan,
                gaia_amp=float(r["gaia_amp"]) if pd.notna(r["gaia_amp"]) else np.nan,
                best_r2=float(r["final_r2"]) if pd.notna(r["final_r2"]) else np.nan,
                best_f_pval=float(r["final_f_pval"]) if pd.notna(r["final_f_pval"]) else np.nan,
                best_amp=float(r["final_amp"]) if pd.notna(r["final_amp"]) else np.nan,
                best_dip_snr=float(r["final_dip_snr"]) if pd.notna(r["final_dip_snr"]) else np.nan,
                period_rel=str(r["period_rel"]),
                odd_even_sigma=float(r["oe_gaia_sigma"]) if pd.notna(r["oe_gaia_sigma"]) else np.nan,
                has_scan_angle_flag=bool(r["has_scan_angle_or_nb_flag"]),
                sec_r2=s_r2_use,
                sec_f_pval=s_fp_use,
            )
            new_cls.append(vc)
            new_rsn.append(vr)
        master["vetting_class"] = new_cls
        master["vetting_reason"] = new_rsn
        master.to_csv(out_csv, index=False)
        summary = build_summary(master, dl_counts)
        out_json.write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        print(f"Reclassified {len(master)} rows -> {out_csv.name} & {out_json.name}")
        print(json.dumps(summary["vetting_class_counts"], indent=2))
        return

    gaia = pd.read_csv(RAW_DIR / "gaia_eb_200pc_ztf.csv", dtype={"source_id": "int64"})
    nb = pd.read_csv(RAW_DIR / "gaia_neighbors_6arcsec.csv", dtype={"source_id": "int64"})
    vsx = pd.read_csv(RAW_DIR / "vsx_xmatch.csv", dtype={"source_id": "int64"}).drop(columns=["_ok"], errors="ignore")
    chen = pd.read_csv(RAW_DIR / "chen2020_ztf_xmatch.csv", dtype={"source_id": "int64"}).drop(columns=["_ok"], errors="ignore")

    df = gaia.merge(nb, on="source_id", how="left").merge(vsx, on="source_id", how="left").merge(chen, on="source_id", how="left")
    dl_counts = download_all_ztf(df, max_workers=3)
    master = analyze_all(df)

    master.to_csv(out_csv, index=False)

    summary = build_summary(master, dl_counts)
    out_json.write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    print(f"\n[3/3] Saved {out_csv.name} ({len(master)} rows) and {out_json.name}")
    print("\n=== COLOR #3 PHASE 2 SUMMARY ===")
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
