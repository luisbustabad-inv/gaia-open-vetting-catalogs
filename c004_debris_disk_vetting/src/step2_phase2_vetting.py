"""Color #4 (Phase 2): Refresh Phase 1 classification with recalibrated M-dwarf ridge,
flux-competitive blend rule, and 3-sigma distant-giant bound; then run:
  1. Direct unWISE W3 (12 um) FITS cutout download & sub-pixel centroiding (epoch 2010.4)
     for all Phase 1 CLEAN stars, all LS-covered Upper Sco controls, and top gallery blends.
  2. ZTF DR unclipped (catflags == 0) optical light curves for all Phase 1 CLEAN stars.
  3. 10.5-year NEOWISE-R (W1/W2) light curves for all surviving GOLD candidates.
  4. Optical Legacy Survey JPEG cutouts for the visual proof gallery (fig4).

How to adapt this script:
- Re-use cached files automatically without `--force` when tuning thresholds in `debris_vetting_math.py`.
- Note: NEOWISE-R single-exposure queries MUST use IRSA Gator (`w1mpro, w1sigmpro, w2mpro, w2sigmpro`),
  NOT `*_ep` column names.

Produces:
  - data/processed/color4_tw17_master.csv (584 rows)
  - data/processed/color4_controls_master.csv (15 rows)
  - reports/color4_phase2_summary.json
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

from c004_debris_disk_vetting.src import step1_fetch_catalogs as s1
from c004_debris_disk_vetting.src.debris_vetting_math import (
    ALL_BUCKETS,
    ALL_FINAL_BUCKETS,
    BUCKET_CLEAN,
    BUCKET_GALAXY_BLEND,
    FINAL_GOLD,
    FINAL_OFFSET_BG,
    FINAL_OPT_BLEND,
    GAIA_DR3_EPOCH_MJD,
    WISE_W3_EPOCH_MJD,
    angular_separation_arcsec,
    classify_phase2_final,
    classify_w3_quality_tier,
    clean_int_id_str,
    compute_neowise_variability_metrics,
    compute_ztf_variability_metrics,
    measure_w3_centroid_from_array,
    propagate_ra_dec,
)

C4_DIR = Path(__file__).resolve().parents[1]
RAW_DIR = C4_DIR / "data" / "raw"
PROC_DIR = C4_DIR / "data" / "processed"
REP_DIR = C4_DIR / "reports"
W3_DIR = RAW_DIR / "w3_fits"
ZTF_DIR = RAW_DIR / "ztf"
NEO_DIR = RAW_DIR / "neowise"
CUT_DIR = RAW_DIR / "cutouts"

LS_CUTOUT_FITS_URL = "https://www.legacysurvey.org/viewer/cutout.fits"
LS_CUTOUT_JPG_URL = "https://www.legacysurvey.org/viewer/cutout.jpg"
ZTF_LC_URL = "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves"
IRSA_GATOR_URL = "https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query"


def _propagate_to_2010(row: pd.Series) -> tuple[float, float]:
    """Propagate a target's Gaia DR3 position to cryogenic WISE W3 mean epoch (~2010.4)."""
    ra_g = float(row["gaia_ra"]) if pd.notna(row.get("gaia_ra")) else float(row["ra_ref"])
    dec_g = float(row["gaia_dec"]) if pd.notna(row.get("gaia_dec")) else float(row["dec_ref"])
    pmra = float(row["pmra_g"]) if pd.notna(row.get("pmra_g")) else 0.0
    pmdec = float(row["pmdec_g"]) if pd.notna(row.get("pmdec_g")) else 0.0
    ra_2010, dec_2010 = propagate_ra_dec(ra_g, dec_g, pmra, pmdec, GAIA_DR3_EPOCH_MJD, WISE_W3_EPOCH_MJD)
    return float(ra_2010), float(dec_2010)


def _fetch_w3_fits_one(target_id: str, ra_2010: float, dec_2010: float, force: bool = False) -> tuple[str, dict[str, float]]:
    """Download/cache one 25x25 unWISE W3 FITS cutout at epoch 2010.4 and measure centroid offset."""
    out_path = W3_DIR / f"{target_id}.fits"
    if not out_path.exists() or force:
        params = {
            "ra": f"{ra_2010:.6f}",
            "dec": f"{dec_2010:.6f}",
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
                    raise ValueError(f"Non-FITS response ({len(r.content)} B): {r.content[:60]!r}")
                tmp = out_path.with_suffix(".tmp")
                tmp.write_bytes(r.content)
                tmp.replace(out_path)
                break
            except Exception as exc:
                last_err = exc
                if attempt < 4:
                    time.sleep(1.5 * attempt)
                else:
                    raise RuntimeError(f"unWISE W3 FITS failed for {target_id}: {last_err}") from last_err

    with fits.open(out_path) as hdul:
        data = hdul[0].data
        hdr = hdul[0].header
        w3_img = np.asarray(data[0] if data.ndim == 3 else data, dtype=np.float64)
        metrics = measure_w3_centroid_from_array(w3_img, pixscale=2.75, search_rad_pix=4.0)
        metrics["w3_cd1_1"] = float(hdr.get("CD1_1", hdr.get("CDELT1", -2.75 / 3600.0)))
        metrics["w3_cd2_2"] = float(hdr.get("CD2_2", hdr.get("CDELT2", 2.75 / 3600.0)))
    return target_id, metrics


def _fetch_w3_batch(df_sub: pd.DataFrame, max_workers: int = 6, force: bool = False, label: str = "W3") -> pd.DataFrame:
    """Concurrently download and centroid unWISE W3 FITS cutouts for a subset DataFrame."""
    W3_DIR.mkdir(parents=True, exist_ok=True)
    jobs = []
    for _, row in df_sub.iterrows():
        ra10, dec10 = _propagate_to_2010(row)
        jobs.append((str(row["target_id"]), ra10, dec10))
    print(f"  [{label}] Fetching/measuring {len(jobs)} unWISE W3 (12 um) FITS cutouts (workers={max_workers})...")
    t0 = time.time()
    results: list[dict[str, Any]] = []
    errors: list[str] = []
    with ThreadPoolExecutor(max_workers=max_workers) as pool:
        futs = [pool.submit(_fetch_w3_fits_one, tid, ra10, dec10, force) for tid, ra10, dec10 in jobs]
        done = 0
        for fut in as_completed(futs):
            try:
                tid, m = fut.result()
                row_d: dict[str, Any] = {"target_id": tid}
                row_d.update(m)
                results.append(row_d)
                done += 1
                if done % 50 == 0 or done == len(jobs):
                    print(f"    {label} progress: {done}/{len(jobs)} ({time.time()-t0:.1f}s)")
            except Exception as exc:
                errors.append(str(exc))
    if errors:
        print(f"    WARNING: {len(errors)} {label} FITS errors; first 3: {errors[:3]}")
        if len(errors) > max(3, int(0.05 * len(jobs))):
            raise RuntimeError(f"Too many {label} FITS errors ({len(errors)}/{len(jobs)})")
    return pd.DataFrame(results)


def _fetch_ztf_one(row_dict: dict[str, Any], force: bool = False) -> tuple[str, dict[str, Any]]:
    """Download/cache one ZTF DR CSV light curve from IRSA, filter cleanly, and compute variability metrics."""
    tid = str(row_dict["target_id"])
    ra_g = float(row_dict["gaia_ra"])
    dec_g = float(row_dict["gaia_dec"])
    pmra = float(row_dict["pmra_g"]) if pd.notna(row_dict.get("pmra_g")) else 0.0
    pmdec = float(row_dict["pmdec_g"]) if pd.notna(row_dict.get("pmdec_g")) else 0.0
    out_path = ZTF_DIR / f"{tid}.csv"

    if not out_path.exists() or force:
        # Exact IRSA space-delimited '+' URL (never '++' on positive dec!)
        url = f"{ZTF_LC_URL}?POS=CIRCLE+{ra_g:.6f}+{dec_g:.6f}+0.000556&FORMAT=CSV"
        last_err: Exception | None = None
        for attempt in range(1, 5):
            try:
                r = requests.get(url, timeout=90)
                r.raise_for_status()
                tmp = out_path.with_suffix(".tmp")
                tmp.write_text(r.text, encoding="utf-8")
                tmp.replace(out_path)
                break
            except Exception as exc:
                last_err = exc
                if attempt < 4:
                    time.sleep(2.5 * attempt)
                else:
                    raise RuntimeError(f"ZTF failed for {tid}: {last_err}") from last_err

    txt = out_path.read_text(encoding="utf-8", errors="replace").strip()
    if not txt or "mjd" not in txt.splitlines()[0].lower():
        return tid, {
            "ztf_band": "",
            "ztf_n_ep": 0,
            "ztf_baseline_yr": 0.0,
            "ztf_wmean_mag": float("nan"),
            "ztf_rms_mag": float("nan"),
            "ztf_iqr_mag": float("nan"),
            "ztf_chi2_red": float("nan"),
            "ztf_amp_p95_p05": float("nan"),
            "is_ztf_variable": False,
        }

    zdf = pd.read_csv(io.StringIO(txt))
    if zdf.empty or "mjd" not in zdf.columns:
        return tid, {
            "ztf_band": "",
            "ztf_n_ep": 0,
            "ztf_baseline_yr": 0.0,
            "ztf_wmean_mag": float("nan"),
            "ztf_rms_mag": float("nan"),
            "ztf_iqr_mag": float("nan"),
            "ztf_chi2_red": float("nan"),
            "ztf_amp_p95_p05": float("nan"),
            "is_ztf_variable": False,
        }

    if "catflags" in zdf.columns:
        zdf = zdf[pd.to_numeric(zdf["catflags"], errors="coerce") == 0].copy()
    if not zdf.empty and "ra" in zdf.columns and "dec" in zdf.columns:
        zmjd = pd.to_numeric(zdf["mjd"], errors="coerce").to_numpy(dtype=np.float64)
        zra = pd.to_numeric(zdf["ra"], errors="coerce").to_numpy(dtype=np.float64)
        zdec = pd.to_numeric(zdf["dec"], errors="coerce").to_numpy(dtype=np.float64)
        ra_e, dec_e = propagate_ra_dec(ra_g, dec_g, pmra, pmdec, GAIA_DR3_EPOCH_MJD, zmjd)
        sep = angular_separation_arcsec(ra_e, dec_e, zra, zdec)
        zdf = zdf[sep <= 2.0].copy()

    zr = zdf[zdf["filtercode"].astype(str).str.strip() == "zr"] if "filtercode" in zdf.columns else zdf
    zg = zdf[zdf["filtercode"].astype(str).str.strip() == "zg"] if "filtercode" in zdf.columns else zdf.iloc[0:0]
    if len(zr) >= 20 or len(zr) >= len(zg):
        sel, band = zr, "zr"
    else:
        sel, band = zg, "zg"

    if sel.empty:
        return tid, {
            "ztf_band": "",
            "ztf_n_ep": 0,
            "ztf_baseline_yr": 0.0,
            "ztf_wmean_mag": float("nan"),
            "ztf_rms_mag": float("nan"),
            "ztf_iqr_mag": float("nan"),
            "ztf_chi2_red": float("nan"),
            "ztf_amp_p95_p05": float("nan"),
            "is_ztf_variable": False,
        }

    m = compute_ztf_variability_metrics(
        pd.to_numeric(sel["mjd"], errors="coerce"),
        pd.to_numeric(sel["mag"], errors="coerce"),
        pd.to_numeric(sel["magerr"], errors="coerce"),
    )
    return tid, {
        "ztf_band": band,
        "ztf_n_ep": int(m["n_ep"]),
        "ztf_baseline_yr": m["baseline_yr"],
        "ztf_wmean_mag": m["wmean_mag"],
        "ztf_rms_mag": m["rms_mag"],
        "ztf_iqr_mag": m["iqr_mag"],
        "ztf_chi2_red": m["chi2_red"],
        "ztf_amp_p95_p05": m["amp_p95_p05"],
        "is_ztf_variable": bool(m["is_ztf_variable"]),
    }


def _fetch_neowise_one(row_dict: dict[str, Any], force: bool = False) -> tuple[str, dict[str, Any]]:
    """Query IRSA Gator for 10.5-yr NEOWISE-R W1/W2 single exposures and compute visit-binned variability."""
    tid = str(row_dict["target_id"])
    ra_g = float(row_dict["gaia_ra"])
    dec_g = float(row_dict["gaia_dec"])
    pmra = float(row_dict["pmra_g"]) if pd.notna(row_dict.get("pmra_g")) else 0.0
    pmdec = float(row_dict["pmdec_g"]) if pd.notna(row_dict.get("pmdec_g")) else 0.0
    out_path = NEO_DIR / f"{tid}.csv"

    if not out_path.exists() or force:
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
                if "\\RowsRetrieved =               0" in r.text or "RowsRetrieved" in r.text and "\\mjd" not in r.text and " mjd " not in r.text[:2000]:
                    df_empty = pd.DataFrame(columns=["mjd", "ra", "dec", "w1mpro", "w1sigmpro", "w2mpro", "w2sigmpro", "qual_frame", "qi_fact", "saa_sep", "moon_masked"])
                    tmp = out_path.with_suffix(".tmp")
                    df_empty.to_csv(tmp, index=False)
                    tmp.replace(out_path)
                    break
                tab = astro_ascii.read(r.text, format="ipac")
                df_ipac = tab.to_pandas()
                tmp = out_path.with_suffix(".tmp")
                df_ipac.to_csv(tmp, index=False)
                tmp.replace(out_path)
                break
            except Exception as exc:
                last_err = exc
                if attempt < 4:
                    time.sleep(2.5 * attempt)
                else:
                    raise RuntimeError(f"NEOWISE-R failed for {tid}: {last_err}") from last_err

    df = pd.read_csv(out_path, dtype={"moon_masked": str})
    if df.empty or "mjd" not in df.columns:
        return tid, {
            "neo_n_exp_clean": 0,
            "neo_n_visits": 0,
            "neo_baseline_yr": 0.0,
            "neo_w1_chi2_red": float("nan"),
            "neo_w1_amp_mag": float("nan"),
            "neo_w2_chi2_red": float("nan"),
            "neo_w2_amp_mag": float("nan"),
            "is_neowise_variable": False,
        }

    mjd = pd.to_numeric(df["mjd"], errors="coerce").to_numpy(dtype=np.float64)
    nra = pd.to_numeric(df["ra"], errors="coerce").to_numpy(dtype=np.float64)
    ndec = pd.to_numeric(df["dec"], errors="coerce").to_numpy(dtype=np.float64)
    ra_e, dec_e = propagate_ra_dec(ra_g, dec_g, pmra, pmdec, GAIA_DR3_EPOCH_MJD, mjd)
    sep = angular_separation_arcsec(ra_e, dec_e, nra, ndec)
    moon_str = df["moon_masked"].astype(str).str.strip().str.replace(".0", "", regex=False).str.zfill(2)
    ok = (sep <= 3.0) & (moon_str == "00")
    sub = df.loc[ok]
    if sub.empty:
        return tid, {
            "neo_n_exp_clean": 0,
            "neo_n_visits": 0,
            "neo_baseline_yr": 0.0,
            "neo_w1_chi2_red": float("nan"),
            "neo_w1_amp_mag": float("nan"),
            "neo_w2_chi2_red": float("nan"),
            "neo_w2_amp_mag": float("nan"),
            "is_neowise_variable": False,
        }

    nm = compute_neowise_variability_metrics(
        pd.to_numeric(sub["mjd"], errors="coerce"),
        pd.to_numeric(sub["w1mpro"], errors="coerce"),
        pd.to_numeric(sub["w1sigmpro"], errors="coerce"),
        pd.to_numeric(sub["w2mpro"], errors="coerce"),
        pd.to_numeric(sub["w2sigmpro"], errors="coerce"),
    )
    return tid, {
        "neo_n_exp_clean": int(len(sub)),
        "neo_n_visits": int(nm["n_visits"]),
        "neo_baseline_yr": nm["baseline_yr"],
        "neo_w1_chi2_red": nm["w1_chi2_red"],
        "neo_w1_amp_mag": nm["w1_amp_mag"],
        "neo_w2_chi2_red": nm["w2_chi2_red"],
        "neo_w2_amp_mag": nm["w2_amp_mag"],
        "is_neowise_variable": bool(nm["is_neowise_variable"]),
    }


def _fetch_opt_cutout(row: pd.Series, force: bool = False) -> Path:
    """Download/cache one 31.4\"x31.4\" Legacy Survey optical JPEG cutout centered on epoch 2010.4."""
    CUT_DIR.mkdir(parents=True, exist_ok=True)
    tid = str(row["target_id"])
    out_p = CUT_DIR / f"{tid}_opt.jpg"
    if out_p.exists() and not force:
        return out_p
    ra10, dec10 = _propagate_to_2010(row)
    layer = "ls-dr10" if str(row.get("ls_survey", "")) == "dr10_south" else "ls-dr9"
    # Match ~31.4" x 31.4" (120 pix * 0.262"/pix = 31.44")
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


def main() -> None:
    """Execute Phase 2 end-to-end: refresh Phase 1, W3 centroiding, ZTF, NEOWISE-R, and gallery cutouts."""
    parser = argparse.ArgumentParser(description="Color #4 Phase 2 vetting pipeline.")
    parser.add_argument("--force", action="store_true", help="Re-download Phase 2 caches.")
    args = parser.parse_args()

    REP_DIR.mkdir(parents=True, exist_ok=True)
    PROC_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Refresh Phase 1 using cached raw data + recalibrated math core
    print("[Step 1/5] Refreshing Phase 1 tables from cached raw data...")
    tw17, _tw14 = s1.step1_fetch_tw17_and_tw14(force=False)
    ctrl = s1.step2_fetch_positive_controls(force=False)
    targets = s1._build_master_targets(tw17, ctrl)
    gm, _gnb, geg = s1.step3_fetch_gaia(targets, force=False)
    cones_df = s1.step4_fetch_ls_tractor(targets, gm, force=False)
    cw_df = s1.step5_fetch_catwise(targets, gm, force=False)
    p1_sum = s1.step6_classify_and_save(tw17, ctrl, targets, gm, geg, cones_df, cw_df)

    tw = pd.read_csv(PROC_DIR / "tw17_phase1_vetted.csv", dtype={"objID": str, "fWcc": str, "source_id": "Int64"})
    ctrl_df = pd.read_csv(PROC_DIR / "controls_phase1_vetted.csv", dtype={"fWcc": str, "source_id": "Int64"})

    # 2. Direct unWISE W3 (12 um) FITS cutouts & sub-pixel centroiding
    print("\n[Step 2/5] Direct unWISE W3 (12 um) centroiding at epoch 2010.4...")
    clean_tw = tw[tw["bucket"] == BUCKET_CLEAN].copy()
    ctrl_ls = ctrl_df[ctrl_df["has_ls"].fillna(False)].copy()
    top_gal_for_gallery = (
        tw[(tw["bucket"] == BUCKET_GALAXY_BLEND) & (tw["n_ls_ext_nb_6p5"] >= 1)]
        .sort_values("nb_max_w3_snr_6p5", ascending=False)
        .head(8)
        .copy()
    )

    w3_tw_df = _fetch_w3_batch(clean_tw, max_workers=2, force=args.force, label="TW17-CLEAN-W3")
    w3_ctrl_df = _fetch_w3_batch(ctrl_ls, max_workers=2, force=args.force, label="USCO-CTRL-W3")
    _ = _fetch_w3_batch(top_gal_for_gallery, max_workers=2, force=args.force, label="GAL-GALLERY-W3")

    # Merge W3 centroiding back onto tw and ctrl_df
    w3_cols = ["target_id", "w3_img_snr", "w3_offset_arcsec", "w3_offset_sigma", "w3_dx_pix", "w3_dy_pix", "w3_dx_arcsec", "w3_dy_arcsec", "w3_xc_pix", "w3_yc_pix", "w3_bg", "w3_mad"]
    tw = tw.merge(w3_tw_df[w3_cols], on="target_id", how="left")
    ctrl_df = ctrl_df.merge(w3_ctrl_df[w3_cols], on="target_id", how="left")

    # Save 2010.4 propagated coordinates for convenience
    ra10_list, dec10_list = [], []
    for _, r in tw.iterrows():
        r10, d10 = _propagate_to_2010(r)
        ra10_list.append(r10)
        dec10_list.append(d10)
    tw["ra_2010"] = ra10_list
    tw["dec_2010"] = dec10_list

    # 3. ZTF DR optical light curves for all Phase 1 CLEAN TW17 stars
    print(f"\n[Step 3/5] Fetching ZTF DR light curves for {len(clean_tw)} Phase 1 CLEAN stars...")
    ZTF_DIR.mkdir(parents=True, exist_ok=True)
    ztf_jobs = clean_tw[["target_id", "gaia_ra", "gaia_dec", "pmra_g", "pmdec_g"]].to_dict(orient="records")
    ztf_results: list[dict[str, Any]] = []
    ztf_errors: list[str] = []
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=4) as pool:
        futs = [pool.submit(_fetch_ztf_one, job, args.force) for job in ztf_jobs]
        done = 0
        for fut in as_completed(futs):
            try:
                tid, zm = fut.result()
                ztf_results.append({"target_id": tid, **zm})
                done += 1
                if done % 30 == 0 or done == len(ztf_jobs):
                    print(f"    ZTF progress: {done}/{len(ztf_jobs)} ({time.time()-t0:.1f}s)")
            except Exception as exc:
                ztf_errors.append(str(exc))
    if ztf_errors:
        print(f"    WARNING: {len(ztf_errors)} ZTF errors; first 3: {ztf_errors[:3]}")
        if len(ztf_errors) > max(5, int(0.20 * len(ztf_jobs))):
            raise RuntimeError(f"Too many ZTF errors ({len(ztf_errors)}/{len(ztf_jobs)})")
    ztf_df = pd.DataFrame(ztf_results)
    tw = tw.merge(ztf_df, on="target_id", how="left")
    tw["is_ztf_variable"] = tw["is_ztf_variable"].fillna(False).astype(bool)

    # Identify surviving GOLD candidates BEFORE querying NEOWISE-R
    pre_cls = [classify_phase2_final(rec) for rec in tw.to_dict(orient="records")]
    pre_gold_mask = np.array([c["final_bucket"] == FINAL_GOLD for c in pre_cls], dtype=bool)
    gold_pre = tw.loc[pre_gold_mask].copy()
    print(f"\n  Pre-NEOWISE surviving GOLD candidates: {len(gold_pre)} / {len(clean_tw)} Phase 1 CLEAN")

    # 4. 10.5-year NEOWISE-R light curves for all surviving GOLD candidates
    print(f"\n[Step 4/5] Fetching 10.5-year NEOWISE-R light curves for {len(gold_pre)} GOLD candidates...")
    NEO_DIR.mkdir(parents=True, exist_ok=True)
    neo_jobs = gold_pre[["target_id", "gaia_ra", "gaia_dec", "pmra_g", "pmdec_g"]].to_dict(orient="records")
    neo_results: list[dict[str, Any]] = []
    neo_errors: list[str] = []
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=4) as pool:
        futs = [pool.submit(_fetch_neowise_one, job, args.force) for job in neo_jobs]
        done = 0
        for fut in as_completed(futs):
            try:
                tid, nm = fut.result()
                neo_results.append({"target_id": tid, **nm})
                done += 1
                if done % 20 == 0 or done == len(neo_jobs):
                    print(f"    NEOWISE-R progress: {done}/{len(neo_jobs)} ({time.time()-t0:.1f}s)")
            except Exception as exc:
                neo_errors.append(str(exc))
    if neo_errors:
        print(f"    WARNING: {len(neo_errors)} NEOWISE-R errors; first 3: {neo_errors[:3]}")
        if len(neo_errors) > max(5, int(0.20 * len(neo_jobs))):
            raise RuntimeError(f"Too many NEOWISE-R errors ({len(neo_errors)}/{len(neo_jobs)})")
    neo_df = pd.DataFrame(neo_results)
    if not neo_df.empty:
        tw = tw.merge(neo_df, on="target_id", how="left")
    else:
        for col in ("neo_n_exp_clean", "neo_n_visits", "neo_baseline_yr", "neo_w1_chi2_red", "neo_w1_amp_mag", "neo_w2_chi2_red", "neo_w2_amp_mag", "is_neowise_variable"):
            tw[col] = np.nan
    tw["is_neowise_variable"] = tw["is_neowise_variable"].fillna(False).astype(bool)

    # Final Phase 2 classification on TW17 and Upper Sco controls
    final_cls = pd.DataFrame([classify_phase2_final(rec) for rec in tw.to_dict(orient="records")])
    tw = pd.concat([tw.reset_index(drop=True), final_cls.reset_index(drop=True)], axis=1)
    tw["w3_quality_tier"] = [
        classify_w3_quality_tier(fb, snr, off)
        for fb, snr, off in zip(tw["final_bucket"], tw["w3_img_snr"], tw["w3_offset_arcsec"])
    ]
    for _id_col in ("source_id", "ls_objid", "objID"):
        if _id_col in tw.columns:
            tw[_id_col] = tw[_id_col].map(clean_int_id_str)
    assert len(tw) == 584 and tw["recno"].nunique() == 584 and tw["final_bucket"].notna().all()

    ctrl_cls = pd.DataFrame([classify_phase2_final(rec) for rec in ctrl_df.to_dict(orient="records")])
    ctrl_df = pd.concat([ctrl_df.reset_index(drop=True), ctrl_cls.reset_index(drop=True)], axis=1)
    ctrl_df["w3_quality_tier"] = [
        classify_w3_quality_tier(fb, snr, off)
        for fb, snr, off in zip(ctrl_df["final_bucket"], ctrl_df["w3_img_snr"], ctrl_df["w3_offset_arcsec"])
    ]
    for _id_col in ("source_id", "ls_objid", "objID"):
        if _id_col in ctrl_df.columns:
            ctrl_df[_id_col] = ctrl_df[_id_col].map(clean_int_id_str)

    # 5. Select & download optical cutouts for fig4 gallery (4 GOLD + 4 OFFSET_BG + 4 GALAXY_BLEND)
    print("\n[Step 5/5] Selecting and downloading optical cutouts for visual proof gallery...")
    gold_df = tw[tw["final_bucket"] == FINAL_GOLD].copy()
    gold_quiet = gold_df[(gold_df["gold_subtype"] == "GOLD_QUIET_MS") & (gold_df["w3_offset_arcsec"] <= 1.0)].sort_values("sigma_w3", ascending=False)
    gold_var = gold_df[(gold_df["gold_subtype"] == "GOLD_VARIABLE_OR_YOUNG_OR_BINARY") & (gold_df["w3_offset_arcsec"] <= 1.0)].sort_values("sigma_w3", ascending=False)
    g_pick = pd.concat([gold_quiet.head(3), gold_var.head(1)], ignore_index=True)
    if len(g_pick) < 4:
        used = set(g_pick["target_id"].tolist())
        extra = gold_df[~gold_df["target_id"].isin(used)].sort_values("sigma_w3", ascending=False).head(4 - len(g_pick))
        g_pick = pd.concat([g_pick, extra], ignore_index=True)

    off_pick = (
        tw[(tw["final_bucket"] == FINAL_OFFSET_BG) & (tw["w3_offset_arcsec"] >= 3.0)]
        .sort_values("w3_img_snr", ascending=False)
        .head(4)
    )
    gal_pick = (
        tw[(tw["final_bucket"] == FINAL_OPT_BLEND) & (tw["n_ls_ext_nb_6p5"] >= 1)]
        .sort_values("nb_max_w3_snr_6p5", ascending=False)
        .head(4)
    )
    gallery_df = pd.concat([g_pick, off_pick, gal_pick], ignore_index=True)
    for _, r in gallery_df.iterrows():
        _fetch_opt_cutout(r, force=args.force)

    # Save master CSVs and summary JSON
    tw_out_path = PROC_DIR / "color4_tw17_master.csv"
    ctrl_out_path = PROC_DIR / "color4_controls_master.csv"
    sum_path = REP_DIR / "color4_phase2_summary.json"
    tw.to_csv(tw_out_path, index=False)
    ctrl_df.to_csv(ctrl_out_path, index=False)

    final_counts = {b: int((tw["final_bucket"] == b).sum()) for b in ALL_FINAL_BUCKETS}
    final_pcts = {b: round(100.0 * c / len(tw), 2) for b, c in final_counts.items()}
    gold_sub_counts = gold_df["gold_subtype"].value_counts().to_dict()
    p1_counts = {b: int((tw["bucket"] == b).sum()) for b in ALL_BUCKETS}

    ctrl_ls_after = ctrl_df[ctrl_df["has_ls"].fillna(False)]
    ctrl_w3_ok = ctrl_ls_after[ctrl_ls_after["w3_img_snr"].notna()]
    ctrl_max_off = float(ctrl_w3_ok["w3_offset_arcsec"].max()) if len(ctrl_w3_ok) > 0 else float("nan")
    ctrl_med_off = float(ctrl_w3_ok["w3_offset_arcsec"].median()) if len(ctrl_w3_ok) > 0 else float("nan")
    ctrl_gt_2 = int((ctrl_w3_ok["w3_offset_arcsec"] > 2.0).sum()) if len(ctrl_w3_ok) > 0 else 0

    summary = {
        "n_tw17": int(len(tw)),
        "coverage": {
            "gaia_dr3": int(tw["has_gaia"].sum()),
            "ls_tractor": int(tw["has_ls"].sum()),
            "ls_dr10_south": int((tw["ls_survey"] == "dr10_south").sum()),
            "ls_dr9_north": int((tw["ls_survey"] == "dr9_north").sum()),
            "catwise2020": int(tw["has_cw"].fillna(False).sum()),
            "w3_cutouts_measured": int(tw["w3_img_snr"].notna().sum()),
            "ztf_ep_ge_30": int((tw["ztf_n_ep"].fillna(0) >= 30).sum()),
            "ztf_errors": int(len(ztf_errors)),
            "neowise_visits_ge_6": int((tw["neo_n_visits"].fillna(0) >= 6).sum()),
            "neowise_errors": int(len(neo_errors)),
        },
        "phase1_bucket_counts": p1_counts,
        "final_bucket_counts": final_counts,
        "final_bucket_pcts": final_pcts,
        "gold_subtype_counts": gold_sub_counts,
        "gold_ztf_variable": int(gold_df["is_ztf_variable"].sum()),
        "gold_neowise_variable": int(gold_df["is_neowise_variable"].sum()),
        "gold_elevated_binary_or_pms": int(gold_df["flag_elevated_binary_or_pms"].sum()),
        "gold_ruwe_ge_1p4": int((gold_df["ruwe"] >= 1.4).sum()),
        "gold_delta_mg_lt_m0p75": int((gold_df["delta_mg"] < -0.75).sum()),
        "tw17_distant_giants": tw[tw["primary_reason"] == "distant_giant_mg_upper_lt_5"]["target_id"].tolist(),
        "tw17_median_delta_mg_clean_plx": round(float(tw.loc[tw["parallax_over_error"] >= 10, "delta_mg"].median()), 3),
        "offset_bg_stats": {
            "n": int(final_counts[FINAL_OFFSET_BG]),
            "median_offset_arcsec": round(float(tw.loc[tw["final_bucket"] == FINAL_OFFSET_BG, "w3_offset_arcsec"].median()), 2) if final_counts[FINAL_OFFSET_BG] > 0 else None,
            "max_offset_arcsec": round(float(tw.loc[tw["final_bucket"] == FINAL_OFFSET_BG, "w3_offset_arcsec"].max()), 2) if final_counts[FINAL_OFFSET_BG] > 0 else None,
        },
        "upper_sco_controls": {
            "n_total": int(len(ctrl_df)),
            "n_ls_covered": int(len(ctrl_ls_after)),
            "n_w3_excess_survive": int((ctrl_ls_after["flag_w3_vanishes"] == False).sum()),
            "n_gold_clean": int((ctrl_df["final_bucket"] == FINAL_GOLD).sum()),
            "w3_measured_n": int(len(ctrl_w3_ok)),
            "w3_median_offset_arcsec": round(ctrl_med_off, 2) if np.isfinite(ctrl_med_off) else None,
            "w3_max_offset_arcsec": round(ctrl_max_off, 2) if np.isfinite(ctrl_max_off) else None,
            "w3_offset_gt_2arcsec_n": ctrl_gt_2,
            "final_bucket_counts": ctrl_df["final_bucket"].value_counts().to_dict(),
        },
        "gallery_ids": {
            "gold": g_pick["target_id"].tolist(),
            "offset_bg": off_pick["target_id"].tolist(),
            "galaxy_blend": gal_pick["target_id"].tolist(),
        },
        "phase1_summary_ref": p1_sum["flag_counts"],
    }
    sum_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")

    print("\n=== COLOR #4 PHASE 2 FINAL SUMMARY (TW17, N=584) ===")
    for b in ALL_FINAL_BUCKETS:
        print(f"  {b:42s}: {final_counts[b]:3d} ({final_pcts[b]:5.1f}%)")
    print(f"\nGOLD subtypes: {gold_sub_counts}")
    print(f"  ZTF var={summary['gold_ztf_variable']}, NEOWISE var={summary['gold_neowise_variable']}, "
          f"RUWE>=1.4={summary['gold_ruwe_ge_1p4']}, dMG<-0.75={summary['gold_delta_mg_lt_m0p75']}")
    print(f"TW17 median delta_mg (plx/err>=10): {summary['tw17_median_delta_mg_clean_plx']}")
    print(f"Distant giants caught: {summary['tw17_distant_giants']}")
    print(f"Upper Sco Controls: {summary['upper_sco_controls']}")
    print(f"Gallery IDs: {summary['gallery_ids']}")
    print(f"Saved:\n  {tw_out_path}\n  {ctrl_out_path}\n  {sum_path}")


if __name__ == "__main__":
    main()
