"""Color #5 (Phase 2): Multi-survey time-domain and direct-image vetting of all 533
high-Galactic-latitude (|b| > 35 deg, dec > -28 deg) Gaia DR3 ML YSO candidates:
  1. Direct unWISE W3 (12 um) FITS cutout centroiding (epoch 2010.4) on all 17 Phase 1
     STRONG_DISK_YSO_CANDIDATE stars + 11 LS-covered Upper Sco real disk controls.
  2. 10.5-year NEOWISE-R light curves (IRSA Gator, single-exposure w1mpro/w2mpro) on
     all 17 Phase 1 STRONG_DISK_YSO_CANDIDATE stars.
  3. 6-year ZTF DR light curves (catflags == 0, epoch-propagated <= 2.0") + Lomb-Scargle
     / BLS periodicity classification on all 515 unsaturated stars (G >= 13.0).
  4. Optical Legacy Survey JPEG cutouts (31.4" x 31.4") for the 17 disk candidates.
  5. Final 5-bucket classification + independent VSX period benchmark.

How to adapt this script:
- Re-run without `--force` after editing thresholds in `yso_vetting_math.py`; all raw downloads stay cached.
- HTTP downloads are decoupled from CPU period-finding so slow responses never block multiprocessing.

Idempotent & resumable unless --force is specified.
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

from astropy.io import ascii as astro_ascii
from astropy.io import fits
import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from c005_highlat_yso_vetting.src.yso_vetting_math import (
    ALL_FINAL_BUCKETS,
    BUCKET_DISK_YSO,
    FINAL_DISK_YSO,
    FINAL_FLAT_OR_IR_FP,
    GAIA_DR3_EPOCH_MJD,
    WISE_W3_EPOCH_MJD,
    analyze_ztf_lightcurve,
    angular_separation_arcsec,
    classify_highlat_yso_final,
    classify_yso_v1_1_evidence,
    clean_int_id_str,
    compute_neowise_variability_metrics,
    measure_w3_centroid_from_array,
    propagate_ra_dec,
)

C5_DIR = Path(__file__).resolve().parents[1]
RAW_DIR = C5_DIR / "data" / "raw"
PROC_DIR = C5_DIR / "data" / "processed"
REP_DIR = C5_DIR / "reports"
W3_DIR = RAW_DIR / "w3_fits"
NEO_DIR = RAW_DIR / "neowise"
ZTF_DIR = RAW_DIR / "ztf"
CUT_DIR = RAW_DIR / "cutouts"

LS_CUTOUT_FITS_URL = "https://www.legacysurvey.org/viewer/cutout.fits"
LS_CUTOUT_JPG_URL = "https://www.legacysurvey.org/viewer/cutout.jpg"
IRSA_GATOR_URL = "https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query"
ZTF_LC_URL = "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves"


def _prop_2010(row: pd.Series) -> tuple[float, float]:
    """Propagate a target's Gaia DR3 position back to cryogenic WISE W3 mean epoch (~2010.4)."""
    ra_g = float(row["ra"])
    dec_g = float(row["dec"])
    pmra = float(row["pmra"]) if pd.notna(row.get("pmra")) else 0.0
    pmdec = float(row["pmdec"]) if pd.notna(row.get("pmdec")) else 0.0
    r10, d10 = propagate_ra_dec(ra_g, dec_g, pmra, pmdec, GAIA_DR3_EPOCH_MJD, WISE_W3_EPOCH_MJD)
    return float(r10), float(d10)


def _fetch_w3_one(sid: int, ra10: float, dec10: float, force: bool = False) -> tuple[int, dict[str, float]]:
    """Download/cache one 25x25 unWISE W3 FITS cutout at epoch 2010.4 and measure centroid offset."""
    out_p = W3_DIR / f"{sid}.fits"
    if not out_p.exists() or force:
        params = {
            "ra": f"{ra10:.6f}",
            "dec": f"{dec10:.6f}",
            "layer": "unwise-w3w4",
            "pixscale": "2.75",
            "size": "25",
        }
        last_err: Exception | None = None
        for attempt in range(1, 5):
            try:
                r = requests.get(LS_CUTOUT_FITS_URL, params=params, timeout=30)
                r.raise_for_status()
                if r.content[:6] != b"SIMPLE":
                    raise ValueError(f"Non-FITS response ({len(r.content)} B)")
                tmp = out_p.with_suffix(".tmp")
                tmp.write_bytes(r.content)
                tmp.replace(out_p)
                break
            except Exception as exc:
                last_err = exc
                if attempt < 4:
                    time.sleep(2.0 * attempt)
                else:
                    raise RuntimeError(f"W3 FITS failed for {sid}: {last_err}") from last_err

    with fits.open(out_p) as hdul:
        arr = hdul[0].data
        im = np.asarray(arr[0] if arr.ndim == 3 else arr, dtype=np.float64)
        m = measure_w3_centroid_from_array(im, pixscale=2.75, search_rad_pix=4.0)
    return sid, m


def _fetch_neowise_one(row: dict[str, Any], force: bool = False) -> tuple[int, dict[str, Any]]:
    """Query IRSA Gator for 10.5-yr NEOWISE-R W1/W2 single exposures and compute visit variability."""
    sid = int(row["source_id"])
    ra_g, dec_g = float(row["ra"]), float(row["dec"])
    pmra = float(row["pmra"]) if pd.notna(row.get("pmra")) else 0.0
    pmdec = float(row["pmdec"]) if pd.notna(row.get("pmdec")) else 0.0
    out_p = NEO_DIR / f"{sid}.csv"

    if not out_p.exists() or force:
        params = {
            "catalog": "neowiser_p1bs_psd",
            "spatial": "cone",
            "objstr": f"{ra_g:.6f} {dec_g:.6f}",
            "radius": "3",
            "radunits": "arcsec",
            "outfmt": "1",
            "selcols": "mjd,ra,dec,w1mpro,w1sigmpro,w2mpro,w2sigmpro,qual_frame,qi_fact,saa_sep,moon_masked",
            "constraints": "qual_frame>0 and qi_fact>0 and saa_sep>5",
        }
        last_err: Exception | None = None
        for attempt in range(1, 5):
            try:
                r = requests.get(IRSA_GATOR_URL, params=params, timeout=60)
                r.raise_for_status()
                if '[struct stat="ERROR"' in r.text[:400]:
                    raise RuntimeError(f"IRSA Gator error: {r.text[:250]}")
                if "\\RowsRetrieved =               0" in r.text or ("RowsRetrieved" in r.text and " mjd " not in r.text[:2500] and "\\mjd" not in r.text):
                    df_empty = pd.DataFrame(columns=["mjd", "ra", "dec", "w1mpro", "w1sigmpro", "w2mpro", "w2sigmpro", "qual_frame", "qi_fact", "saa_sep", "moon_masked"])
                    tmp = out_p.with_suffix(".tmp")
                    df_empty.to_csv(tmp, index=False)
                    tmp.replace(out_p)
                    break
                df_ipac = astro_ascii.read(r.text, format="ipac").to_pandas()
                tmp = out_p.with_suffix(".tmp")
                df_ipac.to_csv(tmp, index=False)
                tmp.replace(out_p)
                break
            except Exception as exc:
                last_err = exc
                if attempt < 4:
                    time.sleep(2.5 * attempt)
                else:
                    raise RuntimeError(f"NEOWISE-R failed for {sid}: {last_err}") from last_err

    df = pd.read_csv(out_p, dtype={"moon_masked": str})
    if df.empty or "mjd" not in df.columns:
        return sid, {"neo_n_exp_clean": 0, "neo_n_visits": 0, "neo_baseline_yr": 0.0, "neo_w1_chi2_red": float("nan"), "neo_w1_amp_mag": float("nan"), "neo_w2_chi2_red": float("nan"), "neo_w2_amp_mag": float("nan"), "is_neowise_variable": False}

    mjd = pd.to_numeric(df["mjd"], errors="coerce").to_numpy(dtype=np.float64)
    nra = pd.to_numeric(df["ra"], errors="coerce").to_numpy(dtype=np.float64)
    ndec = pd.to_numeric(df["dec"], errors="coerce").to_numpy(dtype=np.float64)
    ra_e, dec_e = propagate_ra_dec(ra_g, dec_g, pmra, pmdec, GAIA_DR3_EPOCH_MJD, mjd)
    sep = angular_separation_arcsec(ra_e, dec_e, nra, ndec)
    moon_s = df["moon_masked"].astype(str).str.strip().str.replace(".0", "", regex=False).str.zfill(2)
    sub = df.loc[(sep <= 3.0) & (moon_s == "00")]
    if sub.empty:
        return sid, {"neo_n_exp_clean": 0, "neo_n_visits": 0, "neo_baseline_yr": 0.0, "neo_w1_chi2_red": float("nan"), "neo_w1_amp_mag": float("nan"), "neo_w2_chi2_red": float("nan"), "neo_w2_amp_mag": float("nan"), "is_neowise_variable": False}

    nm = compute_neowise_variability_metrics(
        pd.to_numeric(sub["mjd"], errors="coerce"),
        pd.to_numeric(sub["w1mpro"], errors="coerce"),
        pd.to_numeric(sub["w1sigmpro"], errors="coerce"),
        pd.to_numeric(sub["w2mpro"], errors="coerce"),
        pd.to_numeric(sub["w2sigmpro"], errors="coerce"),
    )
    return sid, {"neo_n_exp_clean": int(len(sub)), **nm}


def _fetch_ztf_one(row: dict[str, Any], force: bool = False) -> tuple[int, dict[str, Any]]:
    """Load/download one ZTF DR CSV light curve, filter cleanly, and classify variability/period."""
    sid = int(row["source_id"])
    ra_g, dec_g = float(row["ra"]), float(row["dec"])
    pmra = float(row["pmra"]) if pd.notna(row.get("pmra")) else 0.0
    pmdec = float(row["pmdec"]) if pd.notna(row.get("pmdec")) else 0.0
    out_p = ZTF_DIR / f"{sid}.csv"

    if not out_p.exists() or force:
        url = f"{ZTF_LC_URL}?POS=CIRCLE+{ra_g:.6f}+{dec_g:.6f}+0.000556&FORMAT=CSV"
        last_err: Exception | None = None
        for attempt in range(1, 5):
            try:
                r = requests.get(url, timeout=90)
                r.raise_for_status()
                tmp = out_p.with_suffix(".tmp")
                tmp.write_text(r.text, encoding="utf-8")
                tmp.replace(out_p)
                break
            except Exception as exc:
                last_err = exc
                if attempt < 4:
                    time.sleep(2.5 * attempt)
                else:
                    raise RuntimeError(f"ZTF failed for {sid}: {last_err}") from last_err

    txt = out_p.read_text(encoding="utf-8", errors="replace").strip()
    if not txt or "mjd" not in txt.splitlines()[0].lower():
        return sid, {"ztf_band": "", **analyze_ztf_lightcurve([], [], [])}
    zdf = pd.read_csv(io.StringIO(txt))
    if zdf.empty or "mjd" not in zdf.columns:
        return sid, {"ztf_band": "", **analyze_ztf_lightcurve([], [], [])}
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
    if len(zr) >= 30 or len(zr) >= len(zg):
        sel, band = zr, "zr"
    else:
        sel, band = zg, "zg"
    if sel.empty:
        return sid, {"ztf_band": "", **analyze_ztf_lightcurve([], [], [])}

    res = analyze_ztf_lightcurve(
        pd.to_numeric(sel["mjd"], errors="coerce"),
        pd.to_numeric(sel["mag"], errors="coerce"),
        pd.to_numeric(sel["magerr"], errors="coerce"),
    )
    return sid, {"ztf_band": band, **res}


def _fetch_opt_cutout(row: pd.Series, force: bool = False) -> Path:
    """Download/cache one 31.4\"x31.4\" Legacy Survey optical JPEG cutout centered on epoch 2010.4."""
    CUT_DIR.mkdir(parents=True, exist_ok=True)
    sid = int(row["source_id"])
    out_p = CUT_DIR / f"{sid}_opt.jpg"
    if out_p.exists() and not force:
        return out_p
    ra10, dec10 = _prop_2010(row)
    layer = "ls-dr10" if str(row.get("ls_survey", "")) == "dr10_south" else "ls-dr9"
    params = {"ra": f"{ra10:.6f}", "dec": f"{dec10:.6f}", "layer": layer, "pixscale": "0.262", "size": "120"}
    for attempt in range(1, 5):
        try:
            r = requests.get(LS_CUTOUT_JPG_URL, params=params, timeout=25)
            r.raise_for_status()
            tmp = out_p.with_suffix(".tmp")
            tmp.write_bytes(r.content)
            tmp.replace(out_p)
            return out_p
        except Exception:
            if attempt == 4:
                raise
            time.sleep(1.5 * attempt)
    return out_p


def _periods_agree(p_obs: float, p_ref: float, tol: float = 0.05) -> str:
    """Classify agreement between observed and reference periods as EXACT, 2X, 0.5X, DISAGREE, or NO_PERIOD."""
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
    """Execute Color #5 Phase 2 end-to-end: W3 centroiding, NEOWISE-R, ZTF LS/BLS, cutouts, and summary."""
    parser = argparse.ArgumentParser(description="Color #5 Phase 2 vetting pipeline.")
    parser.add_argument("--force", action="store_true", help="Re-download Phase 2 caches.")
    args = parser.parse_args()

    W3_DIR.mkdir(parents=True, exist_ok=True)
    NEO_DIR.mkdir(parents=True, exist_ok=True)
    ZTF_DIR.mkdir(parents=True, exist_ok=True)
    CUT_DIR.mkdir(parents=True, exist_ok=True)
    REP_DIR.mkdir(parents=True, exist_ok=True)

    yso = pd.read_csv(PROC_DIR / "color5_yso_phase1.csv", dtype={"source_id": "Int64"})
    ctrl = pd.read_csv(PROC_DIR / "color5_controls_phase1.csv", dtype={"source_id": "Int64"})
    p1_sum = json.loads((PROC_DIR / "phase1_summary.json").read_text(encoding="utf-8"))

    # 1. Direct unWISE W3 (12 um) cutouts & centroiding (17 disk candidates + 11 LS-covered controls)
    disk_sub = yso[yso["bucket"] == BUCKET_DISK_YSO].copy()
    ctrl_ls = ctrl[ctrl["has_ls"].fillna(False)].copy()
    print(f"[1/4] Direct unWISE W3 centroiding: {len(disk_sub)} disk YSOs + {len(ctrl_ls)} Upper Sco controls (workers=2)...")
    w3_rows_y, w3_rows_c = [], []
    w3_errs = []
    with ThreadPoolExecutor(max_workers=2) as pool:
        futs_y = [pool.submit(_fetch_w3_one, int(r["source_id"]), *_prop_2010(r), args.force) for _, r in disk_sub.iterrows()]
        futs_c = [pool.submit(_fetch_w3_one, int(r["source_id"]), *_prop_2010(r), args.force) for _, r in ctrl_ls.iterrows()]
        for fut in as_completed(futs_y):
            try:
                sid, m = fut.result()
                w3_rows_y.append({"source_id": sid, **m})
            except Exception as exc:
                w3_errs.append(str(exc))
        for fut in as_completed(futs_c):
            try:
                sid, m = fut.result()
                w3_rows_c.append({"source_id": sid, **m})
            except Exception as exc:
                w3_errs.append(str(exc))
    if w3_errs:
        print(f"  WARNING: {len(w3_errs)} W3 FITS errors: {w3_errs[:3]}")
        if len(w3_errs) > 3:
            raise RuntimeError(f"Too many W3 errors: {len(w3_errs)}")
    w3_y_df = pd.DataFrame(w3_rows_y)
    w3_y_df["source_id"] = w3_y_df["source_id"].astype("Int64")
    w3_c_df = pd.DataFrame(w3_rows_c)
    w3_c_df["source_id"] = w3_c_df["source_id"].astype("Int64")
    yso = yso.merge(w3_y_df, on="source_id", how="left")
    ctrl = ctrl.merge(w3_c_df, on="source_id", how="left")
    print(f"  W3 measured: {len(w3_y_df)}/{len(disk_sub)} disk YSOs, {len(w3_c_df)}/{len(ctrl_ls)} Upper Sco controls")

    # Save 2010.4 coords for disk candidates
    ra10_l, dec10_l = [], []
    for _, r in yso.iterrows():
        r10, d10 = _prop_2010(r)
        ra10_l.append(r10)
        dec10_l.append(d10)
    yso = pd.concat([yso, pd.DataFrame({"ra_2010": ra10_l, "dec_2010": dec10_l})], axis=1)

    # 2. 10.5-yr NEOWISE-R light curves on 17 Phase 1 disk candidates (IRSA Gator)
    print(f"\n[2/4] Fetching 10.5-year NEOWISE-R light curves for {len(disk_sub)} disk candidates...")
    neo_rows = []
    neo_errs = []
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=4) as pool:
        futs = [pool.submit(_fetch_neowise_one, r, args.force) for r in disk_sub[["source_id", "ra", "dec", "pmra", "pmdec"]].to_dict(orient="records")]
        for fut in as_completed(futs):
            try:
                sid, nm = fut.result()
                neo_rows.append({"source_id": sid, **nm})
            except Exception as exc:
                neo_errs.append(str(exc))
    if neo_errs:
        print(f"  WARNING: {len(neo_errs)} NEOWISE errors: {neo_errs[:3]}")
    neo_df = pd.DataFrame(neo_rows)
    if not neo_df.empty:
        neo_df["source_id"] = neo_df["source_id"].astype("Int64")
        yso = yso.merge(neo_df, on="source_id", how="left")
    print(f"  NEOWISE-R done: {len(neo_rows)}/{len(disk_sub)} ({time.time()-t0:.1f}s)")

    # 3. 6-year ZTF DR light curves & periodicity analysis on all 515 unsaturated targets (G >= 13.0)
    # Decouple pure HTTP downloads (max_workers=8) from CPU LS/BLS analysis so HTTP waits never stall!
    ztf_sub = yso[yso["phot_g_mean_mag"] >= 13.0].copy()
    ztf_jobs = ztf_sub[["source_id", "ra", "dec", "pmra", "pmdec"]].to_dict(orient="records")
    todo_dl = [r for r in ztf_jobs if args.force or not (ZTF_DIR / f"{int(r['source_id'])}.csv").exists()]
    print(f"\n[3/4] Downloading ZTF DR light curves: {len(ztf_jobs)} total (cached={len(ztf_jobs)-len(todo_dl)}, to fetch={len(todo_dl)}, workers=8)...")

    def _dl_only(row: dict[str, Any]) -> int:
        """Pure HTTP worker that downloads and atomically caches one ZTF DR CSV light curve."""
        sid = int(row["source_id"])
        ra_g, dec_g = float(row["ra"]), float(row["dec"])
        out_p = ZTF_DIR / f"{sid}.csv"
        url = f"{ZTF_LC_URL}?POS=CIRCLE+{ra_g:.6f}+{dec_g:.6f}+0.000556&FORMAT=CSV"
        last_err: Exception | None = None
        for attempt in range(1, 5):
            try:
                r = requests.get(url, timeout=90)
                r.raise_for_status()
                tmp = out_p.with_suffix(".tmp")
                tmp.write_text(r.text, encoding="utf-8")
                tmp.replace(out_p)
                return sid
            except Exception as exc:
                last_err = exc
                if attempt < 4:
                    time.sleep(2.5 * attempt)
                else:
                    raise RuntimeError(f"ZTF failed for {sid}: {last_err}") from last_err
        return sid

    ztf_errs = []
    t0 = time.time()
    if todo_dl:
        with ThreadPoolExecutor(max_workers=8) as pool:
            futs = [pool.submit(_dl_only, r) for r in todo_dl]
            done = 0
            for fut in as_completed(futs):
                try:
                    fut.result()
                    done += 1
                    if done % 25 == 0 or done == len(todo_dl):
                        print(f"    ZTF download progress: {done}/{len(todo_dl)} ({time.time()-t0:.1f}s, errs={len(ztf_errs)})")
                except Exception as exc:
                    ztf_errs.append(str(exc))
        if ztf_errs:
            print(f"  WARNING: {len(ztf_errs)} ZTF download errors; first 3: {ztf_errs[:3]}")
            if len(ztf_errs) > int(0.15 * len(ztf_sub)):
                raise RuntimeError(f"Too many ZTF errors ({len(ztf_errs)}/{len(ztf_sub)})")

    print(f"  Analyzing cached ZTF DR light curves ({len(ztf_jobs)} stars)...")
    t_an = time.time()
    ztf_rows = []
    for idx_j, r in enumerate(ztf_jobs, 1):
        sid = int(r["source_id"])
        if not (ZTF_DIR / f"{sid}.csv").exists():
            continue
        _, zm = _fetch_ztf_one(r, force=False)
        ztf_rows.append({"source_id": sid, **zm})
        if idx_j % 100 == 0 or idx_j == len(ztf_jobs):
            print(f"    ZTF analysis progress: {idx_j}/{len(ztf_jobs)} ({time.time()-t_an:.1f}s)")
    ztf_df = pd.DataFrame(ztf_rows)
    ztf_df["source_id"] = ztf_df["source_id"].astype("Int64")
    yso = yso.merge(ztf_df, on="source_id", how="left")
    yso["ztf_var_class"] = yso["ztf_var_class"].fillna("SATURATED_OR_NO_ZTF")

    # 4. Optical cutouts for all 17 disk candidates
    print(f"\n[4/4] Fetching optical cutouts for {len(disk_sub)} disk candidates...")
    for _, r in disk_sub.iterrows():
        _fetch_opt_cutout(r, force=args.force)

    # Final 5-bucket classification
    f_cls = pd.DataFrame([classify_highlat_yso_final(rec) for rec in yso.to_dict(orient="records")])
    yso = pd.concat([yso.reset_index(drop=True), f_cls.reset_index(drop=True)], axis=1)
    ev_cls = pd.DataFrame([classify_yso_v1_1_evidence(rec) for rec in yso.to_dict(orient="records")])
    yso = pd.concat([yso.reset_index(drop=True), ev_cls.reset_index(drop=True)], axis=1)
    for _id_col in ("source_id", "ls_objid"):
        if _id_col in yso.columns:
            yso[_id_col] = yso[_id_col].map(clean_int_id_str)
    assert len(yso) == 533 and yso["source_id"].nunique() == 533 and yso["final_bucket"].notna().all()

    c_cls = pd.DataFrame([classify_highlat_yso_final({**rec, "ztf_var_class": ""}) for rec in ctrl.to_dict(orient="records")])
    ctrl = pd.concat([ctrl.reset_index(drop=True), c_cls.reset_index(drop=True)], axis=1)
    c_ev = pd.DataFrame([classify_yso_v1_1_evidence(rec) for rec in ctrl.to_dict(orient="records")])
    ctrl = pd.concat([ctrl.reset_index(drop=True), c_ev.reset_index(drop=True)], axis=1)
    for _id_col in ("source_id", "ls_objid"):
        if _id_col in ctrl.columns:
            ctrl[_id_col] = ctrl[_id_col].map(clean_int_id_str)

    # Independent VSX period benchmark (G >= 13.0 with published vsx_period)
    vsx_bench = yso[(yso["vsx_is_independent"] == True) & (yso["phot_g_mean_mag"] >= 13.0) & yso["vsx_period"].notna()].copy()
    bench_rows = []
    for _, r in vsx_bench.iterrows():
        agree = _periods_agree(float(r["ztf_best_period_d"]) if pd.notna(r["ztf_best_period_d"]) else np.nan, float(r["vsx_period"]))
        agree_ls = _periods_agree(float(r["ztf_ls_period_d"]) if pd.notna(r["ztf_ls_period_d"]) else np.nan, float(r["vsx_period"]))
        bench_rows.append({
            "vsx_name": str(r["vsx_name"]),
            "vsx_type": str(r["vsx_type"]),
            "vsx_period": float(r["vsx_period"]),
            "ztf_n_ep": int(r["ztf_n_ep"]) if pd.notna(r["ztf_n_ep"]) else 0,
            "ztf_var_class": str(r["ztf_var_class"]),
            "ztf_best_period_d": None if pd.isna(r["ztf_best_period_d"]) else round(float(r["ztf_best_period_d"]), 5),
            "ztf_ls_period_d": None if pd.isna(r["ztf_ls_period_d"]) else round(float(r["ztf_ls_period_d"]), 5),
            "agree_best": agree,
            "agree_ls": agree_ls,
        })

    # Save master CSVs & JSON
    yso_out = PROC_DIR / "color5_yso_master.csv"
    ctrl_out = PROC_DIR / "color5_controls_master.csv"
    sum_out = REP_DIR / "color5_phase2_summary.json"
    yso.to_csv(yso_out, index=False)
    ctrl.to_csv(ctrl_out, index=False)

    fc = {b: int((yso["final_bucket"] == b).sum()) for b in ALL_FINAL_BUCKETS}
    fp = {b: round(100.0 * c / len(yso), 2) for b, c in fc.items()}
    zc = yso["ztf_var_class"].value_counts().to_dict()
    disk_final = yso[yso["final_bucket"] == FINAL_DISK_YSO]
    offset_disk = yso[(yso["bucket"] == BUCKET_DISK_YSO) & (yso["final_bucket"] == FINAL_FLAT_OR_IR_FP)]

    ctrl_w3_ok = ctrl.dropna(subset=["w3_img_snr", "w3_offset_arcsec"])
    summary = {
        "n_yso": int(len(yso)),
        "phase1_coverage": p1_sum["coverage"],
        "ztf_targets_queried": int(len(ztf_sub)),
        "ztf_errors": int(len(ztf_errs)),
        "ztf_ep_ge_30": int((yso["ztf_n_ep"].fillna(0) >= 30).sum()),
        "ztf_var_class_counts": zc,
        "final_bucket_counts": fc,
        "final_bucket_pcts": fp,
        "confirmed_disk_sub_labels": disk_final["sub_label"].value_counts().to_dict(),
        "confirmed_disk_ids": [int(x) for x in disk_final.sort_values("sigma_w3", ascending=False)["source_id"].tolist()],
        "offset_w3_disk_ids": [int(x) for x in offset_disk["source_id"].tolist()],
        "confirmed_disk_neowise_var": int(disk_final["is_neowise_variable"].fillna(False).sum()),
        "vsx_period_benchmark": bench_rows,
        "upper_sco_controls": {
            "n_total": int(len(ctrl)),
            "n_ls_covered": int(len(ctrl_ls)),
            "w3_measured_n": int(len(ctrl_w3_ok)),
            "w3_median_offset_arcsec": round(float(ctrl_w3_ok["w3_offset_arcsec"].median()), 2) if len(ctrl_w3_ok) > 0 else None,
            "w3_max_offset_arcsec": round(float(ctrl_w3_ok["w3_offset_arcsec"].max()), 2) if len(ctrl_w3_ok) > 0 else None,
            "w3_offset_gt_2arcsec_n": int((ctrl_w3_ok["w3_offset_arcsec"] > 2.0).sum()) if len(ctrl_w3_ok) > 0 else 0,
            "final_confirmed_disk_ls": int((ctrl_ls.merge(ctrl[["source_id", "final_bucket"]], on="source_id")["final_bucket"] == FINAL_DISK_YSO).sum()),
        },
        "phase1_bucket_counts": p1_sum["bucket_counts"],
    }
    sum_out.write_text(json.dumps(summary, indent=2), encoding="utf-8")

    print("\n=== COLOR #5 PHASE 2 FINAL SUMMARY (Gaia DR3 High-Lat YSO, N=533) ===")
    for b in ALL_FINAL_BUCKETS:
        print(f"  {b:44s}: {fc[b]:3d} ({fp[b]:5.1f}%)")
    print(f"\nZTF variability classes: {zc}")
    print(f"Confirmed disk YSOs ({len(disk_final)}): {summary['confirmed_disk_sub_labels']}, NEOWISE var={summary['confirmed_disk_neowise_var']}")
    print(f"Offset W3 rejected from Phase 1 disks: {len(offset_disk)} -> {summary['offset_w3_disk_ids']}")
    print(f"Upper Sco W3 controls: {summary['upper_sco_controls']}")
    print("\nVSX Independent Period Benchmark (G >= 13):")
    for br in bench_rows:
        print(f"  {br['vsx_name']:26s} {br['vsx_type']:5s} P_VSX={br['vsx_period']:7.4f}  ZTF={br['ztf_var_class']:20s} P_best={br['ztf_best_period_d']}  agree={br['agree_best']} (ls={br['agree_ls']})")
    print(f"\nSaved:\n  {yso_out}\n  {ctrl_out}\n  {sum_out}")


if __name__ == "__main__":
    main()
