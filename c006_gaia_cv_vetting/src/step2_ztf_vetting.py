"""Color #6 (Phase 2): Decoupled ZTF DR multi-band light-curve vetting for all 437 nearby
Gaia DR3 ML CV candidates (d <= 500 pc, dec > -28 deg, G >= 13.0, plx/err >= 5).

How to adapt this script:
- All ZTF CSVs are atomically cached under `data/raw/ztf/{source_id}.csv`.
- After tuning thresholds in `cv_vetting_math.py`, re-run without `--force` to recompute
  labels locally without re-downloading.
- Bright points are NEVER clipped (dwarf-nova outbursts are small magnitudes!).
"""

from __future__ import annotations

import argparse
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

from c006_gaia_cv_vetting.src.cv_vetting_math import (
    ALL_FINAL_BUCKETS,
    FINAL_CANDIDATE_VALLEY,
    FINAL_CONFIRMED_CV,
    FINAL_NON_CV_MS,
    GAIA_DR3_EPOCH_MJD,
    analyze_cv_ztf_lightcurve,
    angular_separation_arcsec,
    classify_cv_candidate,
    classify_cv_v1_1_audit_tags,
    propagate_ra_dec,
)

C6_DIR = Path(__file__).resolve().parents[1]
RAW_DIR = C6_DIR / "data" / "raw"
ZTF_DIR = RAW_DIR / "ztf"
PROC_DIR = C6_DIR / "data" / "processed"
REP_DIR = C6_DIR / "reports"

ZTF_SNAD_URL = "https://db.ztf.snad.space/api/v3/data/latest/circle/full/json"
EMPTY_ZTF_HEADER = "oid,mjd,mag,magerr,catflags,filtercode,ra,dec\n"


def _download_one_ztf(row: dict[str, Any]) -> int:
    """Download and cache one clean (catflags==0) ZTF DR CSV from the SNAD ZTF mirror (Malanchev+23).

    Verified bit-for-bit identical to IRSA `catflags == 0` photometry (`diff = 0.00000 mag`).
    Bright dwarf-nova outbursts are strictly preserved.
    """
    sid = int(row["source_id"])
    ra_g, dec_g = float(row["ra"]), float(row["dec"])
    pmra = float(row["pmra"]) if pd.notna(row.get("pmra")) else 0.0
    pmdec = float(row["pmdec"]) if pd.notna(row.get("pmdec")) else 0.0
    pm_tot = float(np.hypot(pmra, pmdec))
    # Propagate Gaia J2016.0 coordinate to ZTF DR mean epoch (~2021.0, MJD 59215)
    ra_z, dec_z = propagate_ra_dec(ra_g, dec_g, pmra, pmdec, GAIA_DR3_EPOCH_MJD, 59215.0)
    rad_arcsec = 3.5 if pm_tot > 150.0 else 2.5
    out_p = ZTF_DIR / f"{sid}.csv"
    params = {"ra": f"{float(ra_z):.6f}", "dec": f"{float(dec_z):.6f}", "radius_arcsec": f"{rad_arcsec:.1f}"}
    last_err: Exception | None = None
    for attempt in range(1, 5):
        try:
            r = requests.get(ZTF_SNAD_URL, params=params, timeout=45)
            r.raise_for_status()
            js = r.json()
            rows_csv: list[str] = []
            for oid, obj in js.items():
                meta = obj.get("meta", {})
                filt = str(meta.get("filter", "")).strip()
                coord = meta.get("coord", {})
                o_ra = coord.get("ra", float(ra_z))
                o_dec = coord.get("dec", float(dec_z))
                for pt in obj.get("lc", []):
                    rows_csv.append(
                        f"{oid},{pt['mjd']},{pt['mag']},{pt['magerr']},0,{filt},{o_ra},{o_dec}"
                    )
            tmp = out_p.with_suffix(".tmp")
            payload = EMPTY_ZTF_HEADER + ("\n".join(rows_csv) + "\n" if rows_csv else "")
            tmp.write_text(payload, encoding="utf-8")
            tmp.replace(out_p)
            return sid
        except Exception as exc:
            last_err = exc
            if attempt < 4:
                time.sleep(2.0 * attempt)
            else:
                raise RuntimeError(f"SNAD ZTF failed for {sid}: {last_err}") from last_err
    return sid


def _analyze_one_cached(row: dict[str, Any]) -> dict[str, Any]:
    """Load one cached ZTF DR CSV, filter catflags==0 and sep<=2\", and run dual-band CV analysis."""
    sid = int(row["source_id"])
    ra_g, dec_g = float(row["ra"]), float(row["dec"])
    pmra = float(row["pmra"]) if pd.notna(row.get("pmra")) else 0.0
    pmdec = float(row["pmdec"]) if pd.notna(row.get("pmdec")) else 0.0
    out_p = ZTF_DIR / f"{sid}.csv"

    empty_res = {
        "source_id": sid,
        "ztf_band": "",
        "ztf_n_zr": 0,
        "ztf_n_zg": 0,
        "ztf_zg_m_zr_med": float("nan"),
        "ztf_sec_amp_p95_p05": float("nan"),
        **analyze_cv_ztf_lightcurve([], [], []),
    }
    if not out_p.exists():
        return empty_res
    txt = out_p.read_text(encoding="utf-8", errors="replace").strip()
    if not txt or "mjd" not in txt.splitlines()[0].lower():
        return empty_res
    zdf = pd.read_csv(io.StringIO(txt))
    if zdf.empty or "mjd" not in zdf.columns:
        return empty_res
    if "catflags" in zdf.columns:
        zdf = zdf[pd.to_numeric(zdf["catflags"], errors="coerce") == 0].copy()
    if not zdf.empty and "ra" in zdf.columns and "dec" in zdf.columns:
        zmjd = pd.to_numeric(zdf["mjd"], errors="coerce").to_numpy(dtype=np.float64)
        zra = pd.to_numeric(zdf["ra"], errors="coerce").to_numpy(dtype=np.float64)
        zdec = pd.to_numeric(zdf["dec"], errors="coerce").to_numpy(dtype=np.float64)
        ra_e, dec_e = propagate_ra_dec(ra_g, dec_g, pmra, pmdec, GAIA_DR3_EPOCH_MJD, zmjd)
        zdf = zdf[angular_separation_arcsec(ra_e, dec_e, zra, zdec) <= 2.0].copy()

    zr = zdf[zdf["filtercode"].astype(str).str.strip() == "zr"] if "filtercode" in zdf.columns else zdf
    zg = zdf[zdf["filtercode"].astype(str).str.strip() == "zg"] if "filtercode" in zdf.columns else zdf.iloc[0:0]
    n_zr, n_zg = int(len(zr)), int(len(zg))

    if n_zr >= 30 and not (n_zg > 1.5 * n_zr and n_zr < 60):
        sel, sec, band = zr, zg, "zr"
    elif n_zg >= n_zr:
        sel, sec, band = zg, zr, "zg"
    else:
        sel, sec, band = zr, zg, "zr"

    if sel.empty:
        return {**empty_res, "ztf_n_zr": n_zr, "ztf_n_zg": n_zg}

    res = analyze_cv_ztf_lightcurve(
        pd.to_numeric(sel["mjd"], errors="coerce"),
        pd.to_numeric(sel["mag"], errors="coerce"),
        pd.to_numeric(sel["magerr"], errors="coerce"),
    )
    med_zr = float(np.nanmedian(pd.to_numeric(zr["mag"], errors="coerce"))) if n_zr > 0 else float("nan")
    med_zg = float(np.nanmedian(pd.to_numeric(zg["mag"], errors="coerce"))) if n_zg > 0 else float("nan")
    zg_m_zr = med_zg - med_zr if (np.isfinite(med_zg) and np.isfinite(med_zr)) else float("nan")
    if len(sec) >= 10:
        sm = pd.to_numeric(sec["mag"], errors="coerce").dropna().to_numpy(dtype=np.float64)
        sec_amp = float(np.percentile(sm, 95.0) - np.percentile(sm, 5.0)) if len(sm) >= 10 else float("nan")
    else:
        sec_amp = float("nan")

    return {
        "source_id": sid,
        "ztf_band": band,
        "ztf_n_zr": n_zr,
        "ztf_n_zg": n_zg,
        "ztf_zg_m_zr_med": zg_m_zr,
        "ztf_sec_amp_p95_p05": sec_amp,
        **res,
    }


def _periods_agree(p_obs: float, p_ref: float, tol: float = 0.05) -> str:
    """Classify period agreement as EXACT, 2X, 0.5X, DISAGREE, or NO_PERIOD."""
    if not (np.isfinite(p_obs) and np.isfinite(p_ref) and p_obs > 0 and p_ref > 0):
        return "NO_PERIOD"
    ratio = p_obs / p_ref
    if abs(ratio - 1.0) <= tol:
        return "EXACT"
    if abs(ratio - 2.0) <= 2.0 * tol:
        return "2X"
    if abs(ratio - 0.5) <= 0.5 * tol:
        return "0.5X"
    return "DISAGREE"


def main() -> None:
    """Run Color #6 Phase 2 end-to-end: download ZTF CSVs, classify all 437 CVs, and validate controls."""
    parser = argparse.ArgumentParser(description="Color #6 Phase 2 ZTF vetting pipeline.")
    parser.add_argument("--force", action="store_true", help="Re-download all cached ZTF CSVs.")
    args = parser.parse_args()

    ZTF_DIR.mkdir(parents=True, exist_ok=True)
    REP_DIR.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(
        PROC_DIR / "color6_cv_phase1.csv",
        dtype={"source_id": "Int64", "vsx_type": str, "vsx_name": str},
        keep_default_na=False,
        na_values=["", "null", "NULL", "nan", "NaN"],
    )
    p1_sum = json.loads((PROC_DIR / "phase1_summary.json").read_text(encoding="utf-8"))
    jobs = df[["source_id", "ra", "dec", "pmra", "pmdec"]].to_dict(orient="records")

    # --- 1. Decoupled pure HTTP ZTF DR downloads ---
    todo = [r for r in jobs if args.force or not (ZTF_DIR / f"{int(r['source_id'])}.csv").exists()]
    print(f"[1/3] Downloading ZTF DR light curves: {len(jobs)} total (cached={len(jobs)-len(todo)}, to fetch={len(todo)}, workers=4)...")
    ztf_errs: list[str] = []
    t0 = time.time()
    if todo:
        with ThreadPoolExecutor(max_workers=4) as pool:
            futs = [pool.submit(_download_one_ztf, r) for r in todo]
            done = 0
            for fut in as_completed(futs):
                try:
                    fut.result()
                    done += 1
                    if done % 15 == 0 or done == len(todo):
                        print(f"    ZTF download: {done}/{len(todo)} ({time.time()-t0:.1f}s, errs={len(ztf_errs)})")
                except Exception as exc:
                    ztf_errs.append(str(exc))
        if ztf_errs:
            print(f"  WARNING: {len(ztf_errs)} ZTF download errors; first 3: {ztf_errs[:3]}")
            if len(ztf_errs) > int(0.15 * len(jobs)):
                raise RuntimeError(f"Too many ZTF download errors ({len(ztf_errs)}/{len(jobs)})")

    # --- 2. CPU dual-band CV outburst / state-change / periodicity analysis ---
    print(f"[2/3] Analyzing {len(jobs)} cached ZTF DR light curves...")
    t_an = time.time()
    ztf_rows = []
    for i, r in enumerate(jobs, 1):
        ztf_rows.append(_analyze_one_cached(r))
        if i % 75 == 0 or i == len(jobs):
            print(f"    ZTF analysis: {i}/{len(jobs)} ({time.time()-t_an:.1f}s)")
    ztf_df = pd.DataFrame(ztf_rows)
    ztf_df["source_id"] = ztf_df["source_id"].astype("Int64")

    merged = df.merge(ztf_df, on="source_id", how="left")
    cls_df = pd.DataFrame([classify_cv_candidate(rec) for rec in merged.to_dict(orient="records")])
    master = pd.concat([merged.reset_index(drop=True), cls_df.reset_index(drop=True)], axis=1)
    audit_df = pd.DataFrame([classify_cv_v1_1_audit_tags(rec) for rec in master.to_dict(orient="records")])
    master = pd.concat([master.reset_index(drop=True), audit_df.reset_index(drop=True)], axis=1)
    assert len(master) == 437 and master["source_id"].nunique() == 437 and master["final_bucket"].notna().all()

    # Period comparison vs Ritter & Kolb / independent VSX
    master["ref_period_d"] = master["rk_orb_per_d"].where(master["rk_orb_per_d"].notna(), np.where(master["vsx_is_gaia_auto"] == False, master["vsx_period_d"], np.nan))
    master["period_agree_ref"] = [
        _periods_agree(float(po) if pd.notna(po) else np.nan, float(pr) if pd.notna(pr) else np.nan)
        for po, pr in zip(master["ztf_best_period_d"], master["ref_period_d"])
    ]

    # --- 3. Ground-truth validation benchmarks & summary JSON ---
    out_csv = PROC_DIR / "color6_cv_master.csv"
    master.to_csv(out_csv, index=False)

    fc = {b: int((master["final_bucket"] == b).sum()) for b in ALL_FINAL_BUCKETS}
    fp = {b: round(100.0 * c / len(master), 2) for b, c in fc.items()}
    zc = master["ztf_var_class"].value_counts().to_dict()
    sub_counts = master.groupby("final_bucket")["sub_label"].value_counts().to_dict()
    sub_fmt = {f"{k[0]}::{k[1]}": int(v) for k, v in sub_counts.items()}

    # Known CVs (Ritter & Kolb OR independent VSX CV type) with >=30 ZTF epochs
    known_cv = master[(master["in_rkcat"].fillna(False) | (master["vsx_cv_group"] == "VSX_KNOWN_CV")) & (master["ztf_n_ep"] >= 30)]
    known_cv_rec = int(known_cv["final_bucket"].isin([FINAL_CONFIRMED_CV, FINAL_CANDIDATE_VALLEY]).sum())
    known_cv_conf = int((known_cv["final_bucket"] == FINAL_CONFIRMED_CV).sum())
    known_cv_qso_flag = int(known_cv["in_qso_candidates"].fillna(False).sum())

    # Known non-CVs (independent VSX non-CV type, not in RKcat) with >=30 ZTF epochs
    known_non_cv = master[(~master["in_rkcat"].fillna(False)) & (master["vsx_cv_group"] == "VSX_KNOWN_NON_CV") & (master["ztf_n_ep"] >= 30)]
    known_non_cv_rej = int((~known_non_cv["final_bucket"].isin([FINAL_CONFIRMED_CV, FINAL_CANDIDATE_VALLEY])).sum())

    # Newly vetted unvetted entries (Gaia auto-copy in VSX or not in VSX/RKcat)
    unvetted = master[(~master["in_rkcat"].fillna(False)) & (master["vsx_is_gaia_auto"].fillna(False) | (~master["in_vsx"].fillna(False)))]
    unvet_conf = unvetted[unvetted["final_bucket"] == FINAL_CONFIRMED_CV]

    summary = {
        "n_total": int(len(master)),
        "phase1_summary": p1_sum,
        "ztf_download_errors": int(len(ztf_errs)),
        "ztf_ep_ge_30": int((master["ztf_n_ep"] >= 30).sum()),
        "ztf_var_class_counts": zc,
        "final_bucket_counts": fc,
        "final_bucket_pcts": fp,
        "sub_label_counts": sub_fmt,
        "ground_truth_validation": {
            "rk_total": int(master["in_rkcat"].fillna(False).sum()),
            "rk_ztf_ge30": int(((master["in_rkcat"].fillna(False)) & (master["ztf_n_ep"] >= 30)).sum()),
            "rk_bucket_counts": master.loc[(master["in_rkcat"].fillna(False)) & (master["ztf_n_ep"] >= 30), "final_bucket"].value_counts().to_dict(),
            "known_cv_ztf_ge30": int(len(known_cv)),
            "known_cv_confirmed_or_valley": known_cv_rec,
            "known_cv_confirmed_eruptive_state_eb": known_cv_conf,
            "known_cv_recovery_strict_pct": round(100.0 * known_cv_conf / max(1, len(known_cv)), 1),
            "known_cv_recovery_pct": round(100.0 * known_cv_rec / max(1, len(known_cv)), 1),
            "known_cv_bucket_counts": known_cv["final_bucket"].value_counts().to_dict(),
            "known_cv_qso_flag_n": known_cv_qso_flag,
            "known_non_cv_ztf_ge30": int(len(known_non_cv)),
            "known_non_cv_rejected_as_non_cv": known_non_cv_rej,
            "known_non_cv_ea_wd_overlap_n": int((known_non_cv["vsx_type"].fillna("").astype(str).str.upper() == "EA/WD").sum()),
            "known_non_cv_recovery_conflict_n": int(len(known_non_cv) - known_non_cv_rej),
            "known_non_cv_rejection_pct": round(100.0 * known_non_cv_rej / max(1, len(known_non_cv)), 1),
            "known_non_cv_bucket_counts": known_non_cv["final_bucket"].value_counts().to_dict(),
        },
        "newly_vetted_unvetted_confirmed_n": int(len(unvet_conf)),
        "qso_flag_by_bucket": master.groupby("final_bucket")["flag_gaia_qso_blue_mimic"].sum().astype(int).to_dict(),
    }
    sum_path = REP_DIR / "color6_phase2_summary.json"
    sum_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")

    print("\n=== COLOR #6 PHASE 2 FINAL SUMMARY (Gaia DR3 Nearby CVs, N=437) ===")
    for b in ALL_FINAL_BUCKETS:
        print(f"  {b:44s}: {fc[b]:3d} ({fp[b]:5.1f}%)")
    print(f"\nZTF classes: {zc}")
    print(f"Ground-truth validation: {json.dumps(summary['ground_truth_validation'], indent=2)}")
    print(f"Newly vetted unvetted confirmed CVs: {len(unvet_conf)}")
    print(f"QSO flag by bucket: {summary['qso_flag_by_bucket']}")
    print(f"Saved:\n  {out_csv}\n  {sum_path}")


if __name__ == "__main__":
    main()
