"""Step 5 (Phase 2): Validate ZTF analysis pipeline on 5 KNOWN_VSX eclipsing positive controls,
then download ZTF DR light curves for the 165 non-VSX target candidates.
"""

from __future__ import annotations

import argparse
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from io import StringIO
from pathlib import Path

import numpy as np
import pandas as pd
import requests

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gaia_math as gm
import ztf_analysis as za

PROJECT_ROOT = Path(__file__).resolve().parents[1]
RAW_ZTF_DIR = PROJECT_ROOT / "data" / "raw" / "ztf_lc"
PROC_DIR = PROJECT_ROOT / "data" / "processed"

XMATCH_CSV = PROC_DIR / "valley_gold_crossmatched.csv"
CONTROLS_CSV = PROC_DIR / "phase2_positive_controls.csv"
MANIFEST_CSV = PROC_DIR / "ztf_download_manifest.csv"

ZTF_API_URL = "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves"
CONTROL_SOURCE_IDS = [
    855167540988615296,
    1383821420340997248,
    1144803397942158208,
    1680466809952508544,
    1702389319463842560,
]


def download_ztf_lc(
    source_id: int,
    ra_j2021: float,
    dec_j2021: float,
    radius_deg: float,
    force: bool = False,
) -> dict[str, object]:
    """Download and cache ZTF DR light curve CSV from IRSA with exponential retry."""
    out_csv = RAW_ZTF_DIR / f"{source_id}.csv"
    if out_csv.exists() and not force:
        try:
            df_cached = pd.read_csv(out_csv)
            n_clean = int(
                (df_cached["filtercode"].isin(["zg", "zr"]) & (df_cached["catflags"] == 0)).sum()
            ) if not df_cached.empty and "filtercode" in df_cached.columns else 0
            return {
                "source_id": source_id,
                "status": "CACHED",
                "n_raw_rows": int(len(df_cached)),
                "n_clean_zg_zr": n_clean,
            }
        except Exception:
            pass

    query_url = f"{ZTF_API_URL}?POS=circle+{ra_j2021:.7f}+{dec_j2021:.7f}+{radius_deg:.6f}&BAD_CATFLAGS_MASK=32768&FORMAT=csv"
    last_err: Exception | None = None
    for attempt in range(1, 5):
        try:
            resp = requests.get(query_url, timeout=30)
            if resp.status_code != 200:
                raise RuntimeError(f"HTTP {resp.status_code}")
            text = resp.text.strip()
            if text.startswith("<!DOCTYPE html") or "<html" in text[:300].lower():
                raise RuntimeError("IRSA returned HTML error page")
            RAW_ZTF_DIR.mkdir(parents=True, exist_ok=True)
            if not text or "\n" not in text:
                pd.DataFrame(columns=["oid", "hjd", "mjd", "mag", "magerr", "catflags", "filtercode"]).to_csv(
                    out_csv, index=False
                )
                return {"source_id": source_id, "status": "EMPTY", "n_raw_rows": 0, "n_clean_zg_zr": 0}
            df = pd.read_csv(StringIO(text))
            df.to_csv(out_csv, index=False)
            n_clean = int((df["filtercode"].isin(["zg", "zr"]) & (df["catflags"] == 0)).sum()) if not df.empty else 0
            return {
                "source_id": source_id,
                "status": "OK",
                "n_raw_rows": int(len(df)),
                "n_clean_zg_zr": n_clean,
            }
        except Exception as exc:
            last_err = exc
            if attempt < 4:
                time.sleep(2 * (2 ** (attempt - 1)))

    return {
        "source_id": source_id,
        "status": f"ERROR: {last_err}",
        "n_raw_rows": 0,
        "n_clean_zg_zr": 0,
    }


def min_harmonic_rel_err(rec_period: float, true_period: float) -> tuple[float, float]:
    """Return (best_rel_err, best_ratio) comparing rec_period against 1x, 0.5x, 2x of true_period."""
    if not (np.isfinite(rec_period) and np.isfinite(true_period) and true_period > 0.0):
        return np.nan, np.nan
    best_err = np.inf
    best_ratio = np.nan
    for mult in (1.0, 0.5, 2.0):
        err = abs(rec_period - mult * true_period) / (mult * true_period)
        if err < best_err:
            best_err = err
            best_ratio = mult
    return float(best_err), float(best_ratio)


def validate_positive_controls(df_controls: pd.DataFrame, force: bool = False) -> pd.DataFrame:
    """Download and analyze the 5 KNOWN_VSX eclipsing controls and check period recovery."""
    rows = []
    for _, r in df_controls.iterrows():
        sid = int(r["source_id"])
        dl = download_ztf_lc(
            sid, float(r["ra_j2021"]), float(r["dec_j2021"]), float(r["ztf_radius_deg"]), force=force
        )
        df_raw = pd.read_csv(RAW_ZTF_DIR / f"{sid}.csv")
        cleaned = za.clean_and_align_ztf(df_raw)
        comb = cleaned["combined"]
        t = comb["hjd"].to_numpy(dtype=np.float64)
        y = comb["y_rel"].to_numpy(dtype=np.float64)
        e = comb["magerr"].to_numpy(dtype=np.float64)

        stats = za.compute_variability_stats(t, y, e)
        ls_res = za.run_lomb_scargle(t, y, e)
        bls_res = za.run_bls_eclipses(t, y, e)

        vsx_p = float(r["vsx_period"])
        ls_err, ls_mult = min_harmonic_rel_err(float(ls_res["ls_nonalias_period"]), vsx_p)
        bls_err, bls_mult = min_harmonic_rel_err(float(bls_res["bls_period"]), vsx_p)

        best_err = min(
            [x for x in (ls_err, bls_err) if np.isfinite(x)],
            default=np.nan,
        )
        recovered = bool(np.isfinite(best_err) and best_err < 0.002)
        rows.append(
            {
                "source_id": sid,
                "vsx_name": r["vsx_name"],
                "vsx_type": r["vsx_type"],
                "vsx_period": vsx_p,
                "dl_status": dl["status"],
                "n_comb": int(len(comb)),
                "chi2_red": stats["chi2_red"],
                "ls_nonalias_period": ls_res["ls_nonalias_period"],
                "ls_nonalias_fap": ls_res["ls_nonalias_fap"],
                "ls_rel_err": ls_err,
                "ls_mult": ls_mult,
                "bls_period": bls_res["bls_period"],
                "bls_sde": bls_res["bls_sde"],
                "bls_depth_mag": bls_res["bls_depth_mag"],
                "bls_rel_err": bls_err,
                "bls_mult": bls_mult,
                "best_rel_err": best_err,
                "recovered_within_0p2pct": recovered,
            }
        )
    df_out = pd.DataFrame(rows)
    df_out.to_csv(CONTROLS_CSV, index=False)
    return df_out


def main() -> None:
    """Validate ZTF retrieval on VSX controls and download unclipped light curves for targets."""
    parser = argparse.ArgumentParser(description="Validate ZTF pipeline on controls and download target LCs.")
    parser.add_argument("--force", action="store_true", help="Re-download ZTF light curves even if cached.")
    args = parser.parse_args()

    df = pd.read_csv(XMATCH_CSV)
    ra21, dec21 = gm.propagate_to_epoch(
        df["ra"].to_numpy(),
        df["dec"].to_numpy(),
        df["parallax"].to_numpy(),
        df["pmra"].to_numpy(),
        df["pmdec"].to_numpy(),
        df["radial_velocity"].to_numpy(),
        ref_epoch_jyear=2016.0,
        target_jyear=2021.0,
    )
    df["ra_j2021"] = ra21
    df["dec_j2021"] = dec21
    df["ztf_radius_deg"] = np.where(df["pm_total_mas_yr"] > 200.0, 0.000833, 0.000556)
    df["depth_below_ms_cut"] = df["M_G"] - df["valley_upper_cut_mg"]

    # 1. Positive controls validation
    df_ctrl = df[df["source_id"].isin(CONTROL_SOURCE_IDS)].copy()
    print(f"Validating pipeline on {len(df_ctrl)} KNOWN_VSX eclipsing positive controls...")
    ctrl_res = validate_positive_controls(df_ctrl, force=args.force)
    print(ctrl_res.to_string(index=False))

    n_rec = int(ctrl_res["recovered_within_0p2pct"].sum())
    print(f"Positive controls recovered within 0.2%: {n_rec}/{len(ctrl_res)}")
    if n_rec < 4:
        raise SystemExit(
            f"REPLAN_TRIGGER: Only {n_rec}/5 positive controls recovered VSX period within 0.2%."
        )

    # 2. Download the 165 non-VSX Phase 2 targets
    p2_mask = (~df["in_vsx_3arcsec"]) & (
        df["high_priority_phase2"] | ((df["depth_below_ms_cut"] >= 2.0) & (~df["is_high_vtan_halo"]))
    )
    targets = df.loc[p2_mask].copy().reset_index(drop=True)
    print(f"\nDownloading ZTF light curves for {len(targets)} non-VSX target pieces (4 threads)...")

    manifest_rows = []
    with ThreadPoolExecutor(max_workers=4) as ex:
        fut_map = {
            ex.submit(
                download_ztf_lc,
                int(r["source_id"]),
                float(r["ra_j2021"]),
                float(r["dec_j2021"]),
                float(r["ztf_radius_deg"]),
                args.force,
            ): r
            for _, r in targets.iterrows()
        }
        for i, fut in enumerate(as_completed(fut_map), 1):
            r = fut_map[fut]
            res = fut.result()
            res["ra_j2021"] = float(r["ra_j2021"])
            res["dec_j2021"] = float(r["dec_j2021"])
            res["radius_deg"] = float(r["ztf_radius_deg"])
            manifest_rows.append(res)
            if i % 25 == 0 or i == len(targets):
                print(f"  Progress: {i}/{len(targets)}", flush=True)

    df_man = pd.DataFrame(manifest_rows).sort_values("source_id").reset_index(drop=True)
    df_man.to_csv(MANIFEST_CSV, index=False)
    print(f"Saved download manifest to {MANIFEST_CSV}")
    print("Status breakdown:", df_man["status"].value_counts().to_dict())
    print("Targets with n_clean_zg_zr >= 30:", int((df_man["n_clean_zg_zr"] >= 30).sum()))


if __name__ == "__main__":
    main()
