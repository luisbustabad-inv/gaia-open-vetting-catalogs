"""Step 3 (Phase 2): Multi-epoch IR variability (LS-DR10.wise + 10.5-yr NEOWISE-R),
ZTF DR optical light curves, SIMBAD cross-check, and dual optical/IR cutouts.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import io
import json
from pathlib import Path
import sys
import time
from typing import Any, Callable

from astropy.io import ascii as astro_ascii
from astropy.timeseries import LombScargle
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import numpy as np
import pandas as pd
from PIL import Image
import requests

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from c002_wd_ir.src.wd_ir_math import (
    GAIA_DR3_EPOCH_MJD,
    angular_separation_arcsec,
    bin_neowise_visits,
    neowise_centroid_drift_test,
    propagate_ra_dec,
    stetson_j_index,
    weighted_epoch_stats,
)

C2_DIR = Path(__file__).resolve().parents[1]
RAW_DIR = C2_DIR / "data" / "raw"
PROC_DIR = C2_DIR / "data" / "processed"
FIG_DIR = C2_DIR / "figures"
CUTOUT_DIR = FIG_DIR / "cutouts"
REP_DIR = C2_DIR / "reports"

NEOWISE_DIR = RAW_DIR / "neowise"
ZTF_DIR = RAW_DIR / "ztf"
JPEG_CACHE_DIR = RAW_DIR / "cutout_jpegs"

DATALAB_TAP_URL = "https://datalab.noirlab.edu/tap/sync"
IRSA_GATOR_URL = "https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query"
IRSA_ZTF_URL = "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves"
SIMBAD_TAP_URL = "https://simbad.cds.unistra.fr/simbad/sim-tap/sync"
LS_CUTOUT_URL = "https://www.legacysurvey.org/viewer/cutout.jpg"

MJD_MID_NEOWISE = 58600.0
MJD_MID_ZTF = 59000.0

LIT_CROSS_IDS: dict[int, tuple[str, str]] = {
    2660358032257156736: ("G29-38", "ZZ Ceti + variable debris disk (Control)"),
    291057843317534464: ("WD 0145+234", "Variable colliding debris disk (Control)"),
    3251748915515143296: ("GD 56", "Variable dusty debris disk (Control)"),
    325899163483416704: ("LSPM J0207+3331", "3 Gyr cool dusty debris disk (Control)"),
    3796414192429498880: ("WD 1145+017", "Transiting planetary debris + disk (Control)"),
    3938156295111047680: ("GP Com", "AM CVn interacting binary"),
    2307289214897332480: ("BW Scl", "Cataclysmic variable / period bouncer"),
    2595728287804350720: ("HE 2221-1630", "Polluted DA + variable debris disk"),
    4913589203924379776: ("JL 234 (WD 0110-565)", "100pc dusty/IR-excess WD"),
    1641326979142898048: ("KX Dra (WD 1541+648)", "ZZ Ceti + debris disk"),
    5135466183642594304: ("WD 0145-221", "100pc IR-excess WD"),
    1146403741412820864: ("WD J102203.66+824310.00", "40pc cool DA WD (chance alignment)"),
}

BLOCK2A_FINAL_VETTING: dict[int, str] = {
    3834915417437497088: "CONFIRMED_COOL_WD_BINARY_COMOVING",
    4357309158618673024: "CONFIRMED_COOL_WD_BINARY_COMOVING",
    655245124121246720: "CANDIDATE_COOL_IR_EXCESS_ISOLATED",
    3275979398716956160: "CANDIDATE_COOL_IR_EXCESS_ISOLATED",
    4860937715238641792: "CANDIDATE_COOL_IR_EXCESS_TIER1B",
    2603586742221130496: "VISUAL_REJECT_BRIGHT_STAR_WING",
    1146403741412820864: "CHANCE_ALIGNMENT_CENTROID_LAG",
}


def _retry(fn: Callable[[], Any], label: str, max_tries: int = 4, base_delay: float = 2.0) -> Any:
    """Call ``fn`` with exponential backoff up to ``max_tries`` attempts."""
    last_err: Exception | None = None
    for attempt in range(1, max_tries + 1):
        try:
            return fn()
        except Exception as exc:
            last_err = exc
            if attempt == max_tries:
                break
            time.sleep(base_delay * (2 ** (attempt - 1)))
    raise RuntimeError(f"{label} failed after {max_tries} tries: {last_err}") from last_err


def _to_nullable_int64(series: pd.Series) -> pd.Series:
    """Convert a string/object ID series into nullable pandas Int64 without float64 precision loss."""
    vals = []
    for v in series:
        if pd.isna(v):
            vals.append(pd.NA)
            continue
        s = str(v).strip()
        if s.endswith(".0"):
            s = s[:-2]
        if s in ("", "nan", "NaN", "None", "<NA>"):
            vals.append(pd.NA)
        else:
            vals.append(int(s))
    return pd.Series(pd.array(vals, dtype="Int64"), index=series.index)


def build_target_cohort() -> tuple[pd.DataFrame, list[int]]:
    """Assemble the Phase 2 vetting cohort (controls, Block 2A/2B, and confirmed Block 1)."""
    id_dt = {"source_id": str, "ls_id": str, "brickid": str, "objid": str, "ref_id": str}
    master = pd.read_csv(PROC_DIR / "master_100pc_wds.csv", dtype={**id_dt, "control_name": str}, low_memory=False)
    master["source_id"] = _to_nullable_int64(master["source_id"]).astype("int64")
    for _c in ("ls_id", "brickid", "objid", "ref_id"):
        if _c in master.columns:
            master[_c] = _to_nullable_int64(master[_c])
    master["control_name"] = master["control_name"].fillna("")

    b1 = pd.read_csv(PROC_DIR / "block1_murillo2026_audit.csv", dtype={**id_dt, "audit_class": str}, low_memory=False)
    b1["source_id"] = _to_nullable_int64(b1["source_id"]).astype("int64")
    if "ls_id" in b1.columns:
        b1["ls_id"] = _to_nullable_int64(b1["ls_id"])

    b2a = pd.read_csv(PROC_DIR / "block2_cool_wd_candidates.csv", dtype={**id_dt, "candidate_tier": str}, low_memory=False)
    b2a["source_id"] = _to_nullable_int64(b2a["source_id"]).astype("int64")

    b2b = pd.read_csv(PROC_DIR / "block2_high_ruwe_candidates.csv", dtype={**id_dt, "candidate_tier": str}, low_memory=False)
    b2b["source_id"] = _to_nullable_int64(b2b["source_id"]).astype("int64")

    # Controls
    ctrl_ids = set(master[master["control_name"] != ""]["source_id"].tolist())

    # Block 2A: keep 100% of Tier 1 & Tier 2, cap Tier 3 at top 40 if total > 60
    b2a_t12 = b2a[b2a["candidate_tier"].isin(["Tier1_Gold_DualBand", "Tier2_RedTail_W2"])].copy()
    b2a_t3 = b2a[b2a["candidate_tier"] == "Tier3_Watchlist"].copy()
    if len(b2a_t12) + len(b2a_t3) > 60:
        b2a_t3["max_sig_u"] = np.fmax(b2a_t3["sigma_gw1_ls_upper"].fillna(-99.0), b2a_t3["sigma_gw2_ls_upper"].fillna(-99.0))
        b2a_t3 = b2a_t3.sort_values("max_sig_u", ascending=False).head(40)
    b2a_keep = pd.concat([b2a_t12, b2a_t3], ignore_index=True)

    # Block 2B: Tier 1 & 2
    b2b_keep = b2b[b2b["candidate_tier"].isin(["Tier1_Gold_DualBand", "Tier2_RedTail_W2"])].copy()

    # Block 1: DEBLENDED_CONFIRMED_CLEAN + DEBLENDED_CONFIRMED_CROWDED
    b1_conf = b1[b1["audit_class"].isin(["DEBLENDED_CONFIRMED_CLEAN", "DEBLENDED_CONFIRMED_CROWDED"])].copy()

    target_ids = sorted(
        ctrl_ids
        | set(b2a_keep["source_id"].tolist())
        | set(b2b_keep["source_id"].tolist())
        | set(b1_conf["source_id"].tolist())
    )

    cohort = master[master["source_id"].isin(target_ids)].copy().reset_index(drop=True)
    b1_map = b1.set_index("source_id")["audit_class"].to_dict()
    b2a_map = b2a_keep.set_index("source_id")["candidate_tier"].to_dict()
    b2b_map = b2b_keep.set_index("source_id")["candidate_tier"].to_dict()

    cohort["is_control"] = cohort["source_id"].isin(ctrl_ids)
    cohort["in_block1"] = cohort["source_id"].isin(set(b1["source_id"].tolist()))
    cohort["in_block2a"] = cohort["source_id"].isin(set(b2a_keep["source_id"].tolist()))
    cohort["in_block2b"] = cohort["source_id"].isin(set(b2b_keep["source_id"].tolist()))
    cohort["b1_class"] = cohort["source_id"].map(b1_map).fillna("")
    b2_tier_s = cohort["source_id"].map(b2a_map).astype("object").combine_first(cohort["source_id"].map(b2b_map).astype("object"))
    cohort["b2_tier"] = b2_tier_s.fillna("")

    # Bonus ls_dr10.wise ls_id list: union of ALL Block 1 LS-DR10 targets + cohort valid ls_id
    b1_ls_ids = set(b1[b1["ls_id"].notna()]["ls_id"].astype("int64").tolist())
    cohort_ls_ids = set(cohort[cohort["ls_id"].notna()]["ls_id"].astype("int64").tolist())
    all_wise_ls_ids = sorted(b1_ls_ids | cohort_ls_ids)

    print(
        f"Phase 2 Cohort: {len(cohort)} unique targets "
        f"(controls={int(cohort['is_control'].sum())}, b2a={int(cohort['in_block2a'].sum())}, "
        f"b2b={int(cohort['in_block2b'].sum())}, b1_conf={len(b1_conf)}); "
        f"LS-DR10.wise ls_ids={len(all_wise_ls_ids)}"
    )
    return cohort, all_wise_ls_ids


def fetch_and_analyze_ls_wise(all_ls_ids: list[int]) -> pd.DataFrame:
    """Query cached/remote ls_dr10.wise epoch light curves and compute variability indices."""
    cache_path = RAW_DIR / "ls_dr10_wise_lcs.csv"
    cols_list = ["ls_id"]
    for band in ("w1", "w2"):
        for k in range(1, 18):
            cols_list.extend([f"lc_mjd_{band}_{k}", f"lc_flux_{band}_{k}", f"lc_flux_ivar_{band}_{k}", f"lc_nobs_{band}_{k}"])
    col_sql = ", ".join(cols_list)

    if cache_path.exists():
        raw_df = pd.read_csv(cache_path, dtype={"ls_id": str})
        raw_df["ls_id"] = _to_nullable_int64(raw_df["ls_id"])
        cached_ids = set(raw_df["ls_id"].dropna().astype("int64").tolist())
    else:
        raw_df = pd.DataFrame(columns=cols_list)
        cached_ids = set()

    needed = [lid for lid in all_ls_ids if lid not in cached_ids]
    print(f"[1/5] Querying ls_dr10.wise for {len(all_ls_ids)} ls_ids ({len(cached_ids)} cached, {len(needed)} new)...")

    if needed:
        from astropy.io import fits as _fits

        master_pos = pd.read_csv(PROC_DIR / "master_100pc_wds.csv", usecols=["ls_id", "ra", "dec"], dtype={"ls_id": str})
        master_pos["ls_id"] = _to_nullable_int64(master_pos["ls_id"])
        pos_map = {
            int(r["ls_id"]): (float(r["ra"]), float(r["dec"]))
            for _, r in master_pos[master_pos["ls_id"].notna()].iterrows()
        }
        ls_cat_url = "https://www.legacysurvey.org/viewer/ls-dr10/cat.fits"
        new_rows = []
        for lid in needed:
            pos = pos_map.get(int(lid))
            if pos is None:
                continue
            ra0, dec0 = pos
            hb = 3.0 / 3600.0
            dra = hb / max(0.1, abs(np.cos(np.radians(dec0))))
            try:
                r = requests.get(
                    ls_cat_url,
                    params={
                        "ralo": f"{ra0 - dra:.6f}",
                        "rahi": f"{ra0 + dra:.6f}",
                        "declo": f"{max(-90.0, dec0 - hb):.6f}",
                        "dechi": f"{min(90.0, dec0 + hb):.6f}",
                    },
                    timeout=30,
                )
                if r.status_code != 200 or len(r.content) < 500:
                    continue
                with _fits.open(io.BytesIO(r.content)) as hdul:
                    if len(hdul) < 2 or hdul[1].data is None or len(hdul[1].data) == 0:
                        continue
                    dat = hdul[1].data
                    names = set(hdul[1].columns.names or [])
                    if "lc_flux_w1" not in names:
                        continue
                    rel = np.asarray(dat["release"], dtype=np.int64)
                    brk = np.asarray(dat["brickid"], dtype=np.int64)
                    obj = np.asarray(dat["objid"], dtype=np.int64)
                    lids = (rel << 40) | (brk << 20) | obj
                    hits = np.flatnonzero(lids == int(lid))
                    if len(hits) == 0:
                        continue
                    i0 = int(hits[0])
                    rec: dict[str, Any] = {"ls_id": int(lid)}
                    for band in ("w1", "w2"):
                        mjds = np.asarray(dat[f"lc_mjd_{band}"][i0], dtype=np.float64).ravel()
                        flxs = np.asarray(dat[f"lc_flux_{band}"][i0], dtype=np.float64).ravel()
                        ivrs = np.asarray(dat[f"lc_flux_ivar_{band}"][i0], dtype=np.float64).ravel()
                        nobs = np.asarray(dat[f"lc_nobs_{band}"][i0], dtype=np.float64).ravel()
                        for k in range(1, 18):
                            j = k - 1
                            rec[f"lc_mjd_{band}_{k}"] = float(mjds[j]) if j < len(mjds) else np.nan
                            rec[f"lc_flux_{band}_{k}"] = float(flxs[j]) if j < len(flxs) else np.nan
                            rec[f"lc_flux_ivar_{band}_{k}"] = float(ivrs[j]) if j < len(ivrs) else np.nan
                            rec[f"lc_nobs_{band}_{k}"] = float(nobs[j]) if j < len(nobs) else np.nan
                    new_rows.append(rec)
            except Exception:
                continue
        if new_rows:
            raw_df = pd.concat([raw_df, pd.DataFrame(new_rows)], ignore_index=True).drop_duplicates(subset=["ls_id"], keep="last")
            raw_df.to_csv(cache_path, index=False)

    # Summarize time-series metrics
    out_rows = []
    for _, r in raw_df.iterrows():
        if pd.isna(r["ls_id"]):
            continue
        lid = int(r["ls_id"])
        rec: dict[str, Any] = {"ls_id": lid}
        f_pair: dict[str, np.ndarray] = {}
        e_pair: dict[str, np.ndarray] = {}
        valid_pair: dict[str, np.ndarray] = {}

        for band in ("w1", "w2"):
            mjd = np.array([r[f"lc_mjd_{band}_{k}"] for k in range(1, 18)], dtype=np.float64)
            flux = np.array([r[f"lc_flux_{band}_{k}"] for k in range(1, 18)], dtype=np.float64)
            ivar = np.array([r[f"lc_flux_ivar_{band}_{k}"] for k in range(1, 18)], dtype=np.float64)
            nobs = np.array([r[f"lc_nobs_{band}_{k}"] for k in range(1, 18)], dtype=np.float64)

            ok = np.isfinite(mjd) & (mjd > 0.0) & np.isfinite(flux) & np.isfinite(ivar) & (ivar > 0.0) & np.isfinite(nobs) & (nobs > 0.0)
            ferr = np.where(ok, np.hypot(1.0 / np.sqrt(np.where(ok, ivar, 1.0)), 0.02 * np.abs(flux)), np.nan)
            st = weighted_epoch_stats(mjd[ok], flux[ok], ferr[ok])
            rec[f"ls_lc_n_{band}"] = st["n_epochs"]
            rec[f"ls_lc_chi2_red_{band}"] = st["chi2_red"]
            rec[f"ls_lc_slope_{band}_snr"] = st["slope_snr"]
            rec[f"ls_lc_frac_amp_{band}"] = st["frac_amp"]
            f_pair[band] = flux
            e_pair[band] = ferr
            valid_pair[band] = ok

        both = valid_pair["w1"] & valid_pair["w2"]
        rec["ls_lc_stetson_j"] = stetson_j_index(f_pair["w1"][both], e_pair["w1"][both], f_pair["w2"][both], e_pair["w2"][both])
        out_rows.append(rec)

    res_df = pd.DataFrame(out_rows)
    if not res_df.empty:
        res_df["ls_id"] = res_df["ls_id"].astype("Int64")
    return res_df


def _fetch_one_neowise(row: dict[str, Any]) -> dict[str, Any]:
    """Fetch/load NEOWISE-R single-exposure data for one WD and measure IR variability and drift."""
    sid = int(row["source_id"])
    raw_csv = NEOWISE_DIR / f"{sid}.csv"

    if raw_csv.exists():
        df_exp = pd.read_csv(raw_csv, dtype={"moon_masked": str, "cc_flags": str})
    else:
        ra_mid, dec_mid = propagate_ra_dec(
            float(row["ra"]),
            float(row["dec"]),
            float(row["pmra"]),
            float(row["pmdec"]),
            GAIA_DR3_EPOCH_MJD,
            MJD_MID_NEOWISE,
        )

        def _q_neo() -> pd.DataFrame:
            """Query IRSA Gator for NEOWISE-R single-exposure photometry around the mid-epoch position."""
            params = {
                "catalog": "neowiser_p1bs_psd",
                "spatial": "cone",
                "objstr": f"{ra_mid:.6f} {dec_mid:.6f}",
                "radius": "6",
                "radunits": "arcsec",
                "outfmt": "1",
                "selcols": "ra,dec,mjd,w1mpro,w1sigmpro,w2mpro,w2sigmpro,qual_frame,qi_fact,saa_sep,moon_masked,cc_flags",
            }
            r = requests.get(IRSA_GATOR_URL, params=params, timeout=35)
            r.raise_for_status()
            txt = r.text
            if "ERROR" in txt[:400] and "\\datatype" not in txt[:400]:
                raise RuntimeError(f"Gator error: {txt[:250]}")
            data_lines = [l for l in txt.splitlines() if l.strip() and not l.startswith("\\") and not l.startswith("|")]
            if not data_lines:
                return pd.DataFrame(
                    columns=["ra", "dec", "mjd", "w1mpro", "w1sigmpro", "w2mpro", "w2sigmpro", "qual_frame", "qi_fact", "saa_sep", "moon_masked", "cc_flags"]
                )
            tbl = astro_ascii.read(txt, format="ipac").to_pandas()
            return tbl

        df_exp = _retry(_q_neo, f"NEOWISE {sid}", max_tries=4, base_delay=2.0)
        df_exp.to_csv(raw_csv, index=False)

    empty_out = {
        "source_id": sid,
        "neo_n_exp_clean": 0,
        "neo_n_visits_w1": 0,
        "neo_mjd_min": np.nan,
        "neo_mjd_max": np.nan,
        "neo_chi2_red_w1": np.nan,
        "neo_slope_w1_mag_yr": np.nan,
        "neo_slope_w1_snr": np.nan,
        "neo_amp_w1_mag": np.nan,
        "neo_n_visits_w2": 0,
        "neo_chi2_red_w2": np.nan,
        "neo_slope_w2_mag_yr": np.nan,
        "neo_slope_w2_snr": np.nan,
        "neo_amp_w2_mag": np.nan,
        "neo_stetson_j": np.nan,
        "neo_delta_w1_2023_2024": np.nan,
        "neo_gaia_shift_arcsec": np.nan,
        "neo_obs_shift_arcsec": np.nan,
        "neo_f_comoving": np.nan,
        "neo_late_lag_arcsec": np.nan,
        "neo_ir_variable": False,
    }
    if df_exp.empty:
        return empty_out

    # Propagate Gaia position to each exposure MJD and apply <= 3.0" radius + quality gates
    ra_exp, dec_exp = propagate_ra_dec(
        float(row["ra"]),
        float(row["dec"]),
        float(row["pmra"]),
        float(row["pmdec"]),
        GAIA_DR3_EPOCH_MJD,
        df_exp["mjd"].to_numpy(dtype=np.float64),
    )
    sep = angular_separation_arcsec(ra_exp, dec_exp, df_exp["ra"], df_exp["dec"])
    moon_str = df_exp["moon_masked"].astype(str).str.strip().str.replace(".0", "", regex=False)
    base_ok = (
        (sep <= 3.0)
        & (pd.to_numeric(df_exp["qual_frame"], errors="coerce") >= 5)
        & (pd.to_numeric(df_exp["qi_fact"], errors="coerce") >= 1)
        & (pd.to_numeric(df_exp["saa_sep"], errors="coerce") >= 5)
        & moon_str.isin(["00", "0", "0.0", ""])
    )

    mjd = pd.to_numeric(df_exp["mjd"], errors="coerce").to_numpy(dtype=np.float64)
    w1 = pd.to_numeric(df_exp["w1mpro"], errors="coerce").to_numpy(dtype=np.float64)
    w1e = pd.to_numeric(df_exp["w1sigmpro"], errors="coerce").to_numpy(dtype=np.float64)
    w2 = pd.to_numeric(df_exp["w2mpro"], errors="coerce").to_numpy(dtype=np.float64)
    w2e = pd.to_numeric(df_exp["w2sigmpro"], errors="coerce").to_numpy(dtype=np.float64)

    ok_w1 = base_ok.to_numpy(dtype=bool) & np.isfinite(mjd) & np.isfinite(w1) & np.isfinite(w1e) & (w1e > 0.0)
    ok_w2 = base_ok.to_numpy(dtype=bool) & np.isfinite(mjd) & np.isfinite(w2) & np.isfinite(w2e) & (w2e > 0.0)

    vis1 = bin_neowise_visits(mjd[ok_w1], w1[ok_w1], w1e[ok_w1], gap_days=60.0, min_exp=3, sys_floor_mag=0.015)
    vis2 = bin_neowise_visits(mjd[ok_w2], w2[ok_w2], w2e[ok_w2], gap_days=60.0, min_exp=3, sys_floor_mag=0.015)

    st1 = weighted_epoch_stats(vis1["mjd_med"], vis1["mag_med"], vis1["mag_err_visit"])
    st2 = weighted_epoch_stats(vis2["mjd_med"], vis2["mag_med"], vis2["mag_err_visit"])

    amp1 = float(vis1["mag_med"].max() - vis1["mag_med"].min()) if len(vis1) >= 2 else np.nan
    amp2 = float(vis2["mag_med"].max() - vis2["mag_med"].min()) if len(vis2) >= 2 else np.nan

    # Pair W1 & W2 semi-annual visits within 15 days for Stetson J
    stetson_j = np.nan
    if len(vis1) >= 2 and len(vis2) >= 2:
        p1, e1, p2, e2 = [], [], [], []
        t2 = vis2["mjd_med"].to_numpy(dtype=np.float64)
        for _, rv1 in vis1.iterrows():
            diffs = np.abs(t2 - float(rv1["mjd_med"]))
            j = int(np.argmin(diffs))
            if diffs[j] < 15.0:
                p1.append(float(rv1["mag_med"]))
                e1.append(float(rv1["mag_err_visit"]))
                p2.append(float(vis2.iloc[j]["mag_med"]))
                e2.append(float(vis2.iloc[j]["mag_err_visit"]))
        if len(p1) >= 2:
            stetson_j = stetson_j_index(p1, e1, p2, e2)

    # Late-epoch 2023-2024 excursion relative to pre-2023 baseline
    delta_late = np.nan
    if len(vis1) >= 4:
        late = vis1[vis1["mjd_med"] >= 60000.0]
        early = vis1[vis1["mjd_med"] < 60000.0]
        if not late.empty and not early.empty:
            delta_late = float(late["mag_med"].median() - early["mag_med"].median())

    drift = neowise_centroid_drift_test(
        float(row["ra"]),
        float(row["dec"]),
        float(row["pmra"]),
        float(row["pmdec"]),
        mjd[ok_w1],
        pd.to_numeric(df_exp["ra"], errors="coerce").to_numpy(dtype=np.float64)[ok_w1],
        pd.to_numeric(df_exp["dec"], errors="coerce").to_numpy(dtype=np.float64)[ok_w1],
    )

    nv1 = int(len(vis1))
    c1 = float(st1["chi2_red"])
    s1 = float(st1["slope_snr"])
    s2 = float(st2["slope_snr"])
    sj = float(stetson_j)

    is_var = bool(
        (nv1 >= 10)
        and (
            ((np.isfinite(c1) and c1 >= 4.0) and (np.isfinite(sj) and sj >= 1.5))
            or ((np.isfinite(s1) and abs(s1) >= 5.0) and (np.isfinite(s2) and abs(s2) >= 3.0))
            or ((np.isfinite(c1) and c1 >= 6.0) and (np.isfinite(amp1) and amp1 >= 0.15))
        )
    )

    return {
        "source_id": sid,
        "neo_n_exp_clean": int(np.sum(ok_w1)),
        "neo_n_visits_w1": nv1,
        "neo_mjd_min": float(vis1["mjd_med"].min()) if nv1 > 0 else np.nan,
        "neo_mjd_max": float(vis1["mjd_med"].max()) if nv1 > 0 else np.nan,
        "neo_chi2_red_w1": c1,
        "neo_slope_w1_mag_yr": float(st1["slope_per_yr"]),
        "neo_slope_w1_snr": s1,
        "neo_amp_w1_mag": amp1,
        "neo_n_visits_w2": int(len(vis2)),
        "neo_chi2_red_w2": float(st2["chi2_red"]),
        "neo_slope_w2_mag_yr": float(st2["slope_per_yr"]),
        "neo_slope_w2_snr": s2,
        "neo_amp_w2_mag": amp2,
        "neo_stetson_j": sj,
        "neo_delta_w1_2023_2024": delta_late,
        "neo_gaia_shift_arcsec": drift["neo_gaia_shift_arcsec"],
        "neo_obs_shift_arcsec": drift["neo_obs_shift_arcsec"],
        "neo_f_comoving": drift["neo_f_comoving"],
        "neo_late_lag_arcsec": drift["neo_late_lag_arcsec"],
        "neo_ir_variable": is_var,
    }


def fetch_and_analyze_neowise(cohort: pd.DataFrame) -> pd.DataFrame:
    """Fetch and analyze 10.5-year NEOWISE-R light curves in parallel across the cohort."""
    NEOWISE_DIR.mkdir(parents=True, exist_ok=True)
    records = cohort.to_dict("records")
    print(f"[2/5] Fetching & analyzing 10.5-yr NEOWISE-R light curves for {len(records)} targets...")
    results: list[dict[str, Any]] = []
    done = 0
    with ThreadPoolExecutor(max_workers=4) as pool:
        futs = [pool.submit(_fetch_one_neowise, rec) for rec in records]
        for fut in as_completed(futs):
            results.append(fut.result())
            done += 1
            if done % 25 == 0 or done == len(records):
                print(f"    NEOWISE-R progress: {done}/{len(records)}")
    return pd.DataFrame(results)


def _best_non_alias_period(mjd: np.ndarray, mag: np.ndarray, magerr: np.ndarray) -> tuple[float, float, float]:
    """Find the strongest Lomb-Scargle peak outside diurnal 1/k-day aliases and its Baluev FAP."""
    freq = np.linspace(1.0 / 10.0, 1.0 / 0.05, 12000)
    ls = LombScargle(mjd, mag, magerr)
    power = ls.power(freq)
    periods = 1.0 / freq

    mask_alias = np.zeros_like(periods, dtype=bool)
    for k in (1, 2, 3, 4):
        mask_alias |= np.abs(periods - (1.0 / k)) < 0.003

    clean_idx = np.where(~mask_alias)[0]
    if len(clean_idx) == 0:
        idx = int(np.argmax(power))
    else:
        idx = int(clean_idx[np.argmax(power[clean_idx])])
    best_p = float(periods[idx])
    best_pow = float(power[idx])
    try:
        fap = float(ls.false_alarm_probability(best_pow, method="baluev"))
    except Exception:
        fap = float("nan")
    return best_p, best_pow, fap


def _fetch_one_ztf(row: dict[str, Any]) -> dict[str, Any]:
    """Fetch/load ZTF DR photometry for one WD and evaluate optical variability and period."""
    sid = int(row["source_id"])
    dec0 = float(row["dec"])
    out = {
        "source_id": sid,
        "ztf_in_footprint": dec0 > -28.0,
        "ztf_n_g": 0,
        "ztf_n_r": 0,
        "ztf_med_g": np.nan,
        "ztf_mad_g": np.nan,
        "ztf_chi2_red_g": np.nan,
        "ztf_max_dip_sigma_g": np.nan,
        "ztf_med_r": np.nan,
        "ztf_mad_r": np.nan,
        "ztf_chi2_red_r": np.nan,
        "ztf_max_dip_sigma_r": np.nan,
        "ztf_best_period_d": np.nan,
        "ztf_ls_power": np.nan,
        "ztf_ls_fap": np.nan,
        "ztf_opt_variable": False,
    }
    if dec0 <= -28.0:
        return out

    raw_csv = ZTF_DIR / f"{sid}.csv"
    c8_csv = ROOT / "c008_100pc_wd_eclipse_sweep" / "data" / "raw" / "ztf" / f"{sid}.csv"
    if raw_csv.exists():
        df_ztf = pd.read_csv(raw_csv)
    elif c8_csv.exists() and c8_csv.stat().st_size > 20:
        df_ztf = pd.read_csv(c8_csv)
        df_ztf.to_csv(raw_csv, index=False)
    else:
        ra_z, dec_z = propagate_ra_dec(
            float(row["ra"]),
            float(row["dec"]),
            float(row["pmra"]),
            float(row["pmdec"]),
            GAIA_DR3_EPOCH_MJD,
            MJD_MID_ZTF,
        )

        def _q_ztf() -> pd.DataFrame:
            """Query SNAD ZTF DR first, falling back to IRSA ZTF cone search."""
            try:
                r = requests.get(
                    "https://db.ztf.snad.space/api/v3/data/latest/circle/full/json",
                    params={"ra": f"{ra_z:.6f}", "dec": f"{dec_z:.6f}", "radius_arcsec": "3.0"},
                    timeout=35,
                )
                r.raise_for_status()
                js = r.json()
                rows_c = []
                for oid, obj in js.items():
                    filt = str(obj.get("meta", {}).get("filter", "")).strip()
                    for pt in obj.get("lc", []):
                        rows_c.append({"mjd": pt["mjd"], "mag": pt["mag"], "magerr": pt["magerr"], "catflags": 0, "filtercode": filt})
                return pd.DataFrame(rows_c, columns=["mjd", "mag", "magerr", "catflags", "filtercode"])
            except Exception:
                params = {
                    "POS": f"CIRCLE {ra_z:.6f} {dec_z:.6f} 0.000833",
                    "BANDNAME": "g,r,i",
                    "FORMAT": "CSV",
                }
                r = requests.get(IRSA_ZTF_URL, params=params, timeout=35)
                r.raise_for_status()
                txt = r.text.strip()
                if not txt:
                    return pd.DataFrame(columns=["mjd", "mag", "magerr", "catflags", "filtercode"])
                return pd.read_csv(io.StringIO(txt))

        df_ztf = _retry(_q_ztf, f"ZTF {sid}", max_tries=4, base_delay=2.0)
        df_ztf.to_csv(raw_csv, index=False)

    if df_ztf.empty or "catflags" not in df_ztf.columns:
        return out

    clean = df_ztf[(df_ztf["catflags"] == 0) & (df_ztf["mag"] < 99.0) & (df_ztf["magerr"] > 0.0)].copy()
    if clean.empty:
        return out

    best_band_data = None
    best_score = -1.0
    for b_short, fcode in (("g", "zg"), ("r", "zr")):
        sub = clean[clean["filtercode"].astype(str) == fcode]
        n = int(len(sub))
        out[f"ztf_n_{b_short}"] = n
        if n < 5:
            continue
        m = sub["mag"].to_numpy(dtype=np.float64)
        e = sub["magerr"].to_numpy(dtype=np.float64)
        med = float(np.median(m))
        mad = float(1.4826 * np.median(np.abs(m - med)))
        eff_e = np.hypot(e, 0.015)
        chi2_red = float(np.sum(((m - med) / eff_e) ** 2) / (n - 1)) if n >= 2 else np.nan
        max_dip = float(np.max((m - med) / eff_e))
        out[f"ztf_med_{b_short}"] = med
        out[f"ztf_mad_{b_short}"] = mad
        out[f"ztf_chi2_red_{b_short}"] = chi2_red
        out[f"ztf_max_dip_sigma_{b_short}"] = max_dip

        if n >= 30 and (chi2_red >= 3.0 or max_dip >= 5.0):
            out["ztf_opt_variable"] = True
            score = max(chi2_red, max_dip)
            if score > best_score:
                best_score = score
                best_band_data = (sub["mjd"].to_numpy(dtype=np.float64), m, eff_e)

    if best_band_data is not None:
        bp, bpow, bfap = _best_non_alias_period(*best_band_data)
        out["ztf_best_period_d"] = bp
        out["ztf_ls_power"] = bpow
        out["ztf_ls_fap"] = bfap

    return out


def fetch_and_analyze_ztf(cohort: pd.DataFrame) -> pd.DataFrame:
    """Fetch and analyze ZTF DR optical light curves in parallel for targets at Dec > -28."""
    ZTF_DIR.mkdir(parents=True, exist_ok=True)
    records = cohort.to_dict("records")
    n_north = int((cohort["dec"] > -28.0).sum())
    print(f"[3/5] Fetching & analyzing ZTF DR optical light curves ({n_north}/{len(records)} at Dec > -28)...")
    results: list[dict[str, Any]] = []
    done = 0
    with ThreadPoolExecutor(max_workers=4) as pool:
        futs = [pool.submit(_fetch_one_ztf, rec) for rec in records]
        for fut in as_completed(futs):
            results.append(fut.result())
            done += 1
            if done % 30 == 0 or done == len(records):
                print(f"    ZTF progress: {done}/{len(records)}")
    return pd.DataFrame(results)


def fetch_simbad_xmatch(cohort: pd.DataFrame) -> pd.DataFrame:
    """Cross-match cohort Gaia DR3 IDs against SIMBAD TAP with persistent local caching."""
    cache_path = RAW_DIR / "simbad_xmatch.csv"
    sids = sorted(cohort["source_id"].astype("int64").tolist())
    if cache_path.exists():
        df_s = pd.read_csv(cache_path)
        df_s["source_id"] = df_s["source_id"].astype("int64")
        cached = set(df_s["source_id"].tolist())
    else:
        df_s = pd.DataFrame(columns=["source_id", "simbad_main_id", "simbad_otype", "simbad_sp_type"])
        cached = set()

    needed = [sid for sid in sids if sid not in cached]
    print(f"[4/5] Crossmatching SIMBAD for {len(sids)} targets ({len(cached)} cached, {len(needed)} new)...")
    if needed:
        new_rows = []
        batches = [needed[i : i + 50] for i in range(0, len(needed), 50)]
        for idx, ch in enumerate(batches, 1):
            in_list = ",".join(f"'Gaia DR3 {sid}'" for sid in ch)
            adql = (
                "SELECT i.id AS gaia_name, b.main_id, b.otype, b.sp_type "
                f"FROM ident AS i JOIN basic AS b ON b.oid = i.oidref WHERE i.id IN ({in_list})"
            )
            got_batch = False
            for attempt in range(1, 4):
                try:
                    r = requests.post(
                        SIMBAD_TAP_URL,
                        data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
                        timeout=30,
                    )
                    r.raise_for_status()
                    sub = pd.read_csv(io.StringIO(r.text))
                    for _, rr in sub.iterrows():
                        gname = str(rr["gaia_name"])
                        sid_val = int(gname.replace("Gaia DR3", "").strip())
                        new_rows.append(
                            {
                                "source_id": sid_val,
                                "simbad_main_id": str(rr["main_id"]) if pd.notna(rr["main_id"]) else "",
                                "simbad_otype": str(rr["otype"]) if pd.notna(rr["otype"]) else "",
                                "simbad_sp_type": str(rr["sp_type"]) if pd.notna(rr["sp_type"]) else "",
                            }
                        )
                    got_batch = True
                    break
                except Exception as exc:
                    print(f"    SIMBAD batch {idx}/{len(batches)} try {attempt} warn: {exc}")
                    time.sleep(2.0 * attempt)

            if not got_batch:
                print(f"    SIMBAD batch {idx} skipped after retries (graceful fallback)")

            # Record unmatched IDs as queried empty strings so cache doesn't retry forever
            found_in_batch = {r["source_id"] for r in new_rows}
            for sid in ch:
                if sid not in found_in_batch:
                    new_rows.append({"source_id": sid, "simbad_main_id": "", "simbad_otype": "", "simbad_sp_type": ""})

        if new_rows:
            df_s = pd.concat([df_s, pd.DataFrame(new_rows)], ignore_index=True).drop_duplicates(subset=["source_id"], keep="first")
            df_s.to_csv(cache_path, index=False)

    return df_s


def _fetch_ls_10arcsec_objects(ra: float, dec: float) -> pd.DataFrame:
    """Query LS-DR10 Tractor sources within ~14 arcsec of (ra, dec) via cached cat.fits."""
    cache_p = JPEG_CACHE_DIR / f"ls14_{ra:.5f}_{dec:.5f}.csv"
    if cache_p.exists():
        try:
            df_c = pd.read_csv(cache_p, dtype={"ls_id": str, "type": str})
            if not df_c.empty:
                df_c["ls_id"] = _to_nullable_int64(df_c["ls_id"])
            return df_c
        except Exception:
            pass
    from astropy.io import fits as _fits

    box = 0.004  # ~14.4 arcsec box
    d_ra = box / max(0.1, abs(np.cos(np.radians(dec))))
    try:
        r = requests.get(
            "https://www.legacysurvey.org/viewer/ls-dr10/cat.fits",
            params={
                "ralo": f"{ra - d_ra:.6f}",
                "rahi": f"{ra + d_ra:.6f}",
                "declo": f"{max(-90.0, dec - box):.6f}",
                "dechi": f"{min(90.0, dec + box):.6f}",
            },
            timeout=25,
        )
        if r.status_code != 200 or len(r.content) < 500:
            return pd.DataFrame()
        with _fits.open(io.BytesIO(r.content)) as hdul:
            if len(hdul) < 2 or hdul[1].data is None or len(hdul[1].data) == 0:
                return pd.DataFrame()
            dat = hdul[1].data
            if "brick_primary" in (hdul[1].columns.names or []):
                dat = dat[np.asarray(dat["brick_primary"], dtype=int) == 1]
            if len(dat) == 0:
                return pd.DataFrame()
            lids = (np.asarray(dat["release"], dtype=np.int64) << 40) | (np.asarray(dat["brickid"], dtype=np.int64) << 20) | np.asarray(dat["objid"], dtype=np.int64)
            df_out = pd.DataFrame({
                "ls_id": lids,
                "ra": np.asarray(dat["ra"], dtype=np.float64),
                "dec": np.asarray(dat["dec"], dtype=np.float64),
                "type": [v.decode("utf-8", errors="replace").strip() if isinstance(v, (bytes, bytearray)) else str(v).strip() for v in dat["type"]],
                "ref_id": np.asarray(dat["ref_id"], dtype=np.int64) if "ref_id" in (hdul[1].columns.names or []) else 0,
                "flux_w1": np.asarray(dat["flux_w1"], dtype=np.float64) if "flux_w1" in (hdul[1].columns.names or []) else np.nan,
            })
            df_out.to_csv(cache_p, index=False)
            df_out["ls_id"] = _to_nullable_int64(df_out["ls_id"])
            return df_out
    except Exception:
        return pd.DataFrame()


def _download_jpeg(ra: float, dec: float, layer: str, out_jpg: Path) -> Image.Image:
    """Download or load a cached Legacy Survey viewer JPEG cutout for ``layer``."""
    if out_jpg.exists() and out_jpg.stat().st_size > 200:
        return Image.open(out_jpg).convert("RGB")

    def _get() -> bytes:
        """Fetch raw JPEG bytes from the Legacy Survey cutout service."""
        r = requests.get(
            LS_CUTOUT_URL,
            params={"ra": f"{ra:.6f}", "dec": f"{dec:.6f}", "size": 115, "layer": layer, "pixscale": 0.262},
            timeout=25,
        )
        r.raise_for_status()
        return r.content

    raw = _retry(_get, f"Cutout {layer} ({ra:.3f},{dec:.3f})", max_tries=3, base_delay=1.5)
    out_jpg.write_bytes(raw)
    return Image.open(io.BytesIO(raw)).convert("RGB")


def generate_cutout_panel(row: pd.Series, tag: str) -> Path:
    """Render a side-by-side optical (LS-DR10) and IR (unWISE NEO7) cutout panel with PM vector."""
    sid = int(row["source_id"])
    ra = float(row["ra"])
    dec = float(row["dec"])
    pmra = float(row["pmra"]) if pd.notna(row["pmra"]) else 0.0
    pmdec = float(row["pmdec"]) if pd.notna(row["pmdec"]) else 0.0

    img_opt = _download_jpeg(ra, dec, "ls-dr10", JPEG_CACHE_DIR / f"{sid}_ls.jpg")
    img_ir = _download_jpeg(ra, dec, "unwise-neo7", JPEG_CACHE_DIR / f"{sid}_neo7.jpg")

    nb_df = _fetch_ls_10arcsec_objects(ra, dec)

    # Pixel geometry: 115x115 at 0.262 arcsec/pix; center = (57.0, 57.0); East is left (-x), North is up (-y in imshow origin='upper' or extent in arcsec offset)
    # Using extent = [+half_arcsec, -half_arcsec, -half_arcsec, +half_arcsec] puts East LEFT (+dRA), North UP (+dDec)!
    half = 0.5 * 115 * 0.262
    extent = [half, -half, -half, half]

    # Gaia PM trajectory from 2010 (MJD 55197) -> 2016 (57388.5) -> 2022 (59580)
    ra_2010, dec_2010 = propagate_ra_dec(ra, dec, pmra, pmdec, GAIA_DR3_EPOCH_MJD, 55197.0)
    ra_2022, dec_2022 = propagate_ra_dec(ra, dec, pmra, pmdec, GAIA_DR3_EPOCH_MJD, 59580.0)
    cosd = np.cos(np.radians(dec))
    dx_10 = ((ra_2010 - ra + 180.0) % 360.0 - 180.0) * 3600.0 * cosd
    dy_10 = (dec_2010 - dec) * 3600.0
    dx_22 = ((ra_2022 - ra + 180.0) % 360.0 - 180.0) * 3600.0 * cosd
    dy_22 = (dec_2022 - dec) * 3600.0

    fig, axes = plt.subplots(1, 2, figsize=(9.0, 4.6), dpi=140)
    for ax, img, title in zip(axes, [img_opt, img_ir], ["Optical (LS-DR10)", "Infrared (unWISE NEO7)"]):
        ax.imshow(img, extent=extent, origin="upper")
        # 6" WISE beam diameter -> 3.0" radius circle
        ax.add_patch(Circle((0.0, 0.0), 3.0, fill=False, edgecolor="#00e5ff", lw=1.4, ls="--", label='6" WISE beam'))
        ax.plot(0.0, 0.0, "+", color="#00e5ff", ms=9, mew=1.5)

        if np.hypot(dx_22 - dx_10, dy_22 - dy_10) > 0.3:
            ax.annotate(
                "",
                xy=(dx_22, dy_22),
                xytext=(dx_10, dy_10),
                arrowprops=dict(arrowstyle="->", color="#ffea00", lw=1.6),
            )
            ax.plot(dx_10, dy_10, "o", color="#ffea00", ms=3)

        if not nb_df.empty and pd.notna(row.get("ls_id")):
            tlid = int(row["ls_id"])
            others = nb_df[nb_df["ls_id"].astype("int64") != tlid]
            for _, nb in others.iterrows():
                nx = ((float(nb["ra"]) - ra + 180.0) % 360.0 - 180.0) * 3600.0 * cosd
                ny = (float(nb["dec"]) - dec) * 3600.0
                if abs(nx) <= half and abs(ny) <= half:
                    ax.plot(nx, ny, "o", mfc="none", mec="#ff5252", ms=6, mew=1.2)

        ax.set_xlim(half, -half)
        ax.set_ylim(-half, half)
        ax.set_xlabel(r'$\Delta\alpha\cos\delta$ (")')
        ax.set_title(title, fontsize=10)
    axes[0].set_ylabel(r'$\Delta\delta$ (")')

    lbl = f"Gaia DR3 {sid}"
    for key in ("lit_name", "control_name", "simbad_main_id"):
        val = row.get(key)
        if pd.notna(val) and str(val).strip() not in ("", "nan", "None"):
            lbl = str(val).strip()
            break
    ff1 = row.get("fracflux_w1", np.nan)
    sig2 = row.get("sigma_gw2_ls", np.nan)
    chi1 = row.get("neo_chi2_red_w1", np.nan)
    fig.suptitle(
        f"[{tag}] {lbl} (sid={sid})\n"
        f"BP-RP={row['bp_rp']:.2f} | G={row['phot_g_mean_mag']:.2f} | fracW1={ff1:.2f} | sigGW2={sig2:.1f} | NEO_chi2={chi1:.1f}",
        fontsize=9.0,
        y=0.985,
    )
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.89])
    out_png = CUTOUT_DIR / f"{tag}_{sid}.png"
    fig.savefig(out_png, dpi=140)
    plt.close(fig)
    return out_png


def build_cutouts(vet: pd.DataFrame) -> list[str]:
    """Generate dual optical/IR cutout panels for controls, Block 2 candidates, and Block 1 highlights."""
    CUTOUT_DIR.mkdir(parents=True, exist_ok=True)
    for old in CUTOUT_DIR.glob("*.png"):
        old.unlink()
    JPEG_CACHE_DIR.mkdir(parents=True, exist_ok=True)

    b1 = pd.read_csv(PROC_DIR / "block1_murillo2026_audit.csv", dtype={"source_id": str, "ls_id": str, "audit_class": str}, low_memory=False)
    b1["source_id"] = _to_nullable_int64(b1["source_id"]).astype("int64")
    if "ls_id" in b1.columns:
        b1["ls_id"] = _to_nullable_int64(b1["ls_id"])

    panels_spec: list[tuple[pd.Series, str]] = []
    seen_sids: set[int] = set()

    # 1. All 5 positive controls
    for _, r in vet[vet["is_control"]].iterrows():
        sid = int(r["source_id"])
        seen_sids.add(sid)
        panels_spec.append((r, "CONTROL"))

    # 2. All Block 2A Tier 1 & 2, Block 2B Tier 1 & 2, plus any NEOWISE/ZTF-variable Block 2A Tier 3
    m_b2 = vet["b2_tier"].isin(["Tier1_Gold_DualBand", "Tier2_RedTail_W2"]) | (
        vet["in_block2a"] & (vet["neo_ir_variable"] | vet["ztf_opt_variable"])
    )
    for _, r in vet[m_b2].iterrows():
        sid = int(r["source_id"])
        if sid not in seen_sids:
            seen_sids.add(sid)
            panels_spec.append((r, "B2_COOL"))

    # 3. Newly flagged Block 1 neo_ir_variable / strong IR slope or chi2 / ztf_opt_variable
    b1_vars = vet[
        vet["in_block1"]
        & (~vet["is_control"])
        & (
            vet["neo_ir_variable"]
            | (vet["neo_slope_w1_snr"].abs() >= 5.0)
            | (vet["neo_chi2_red_w1"] >= 4.0)
            | vet["ztf_opt_variable"]
        )
    ].copy()
    b1_vars["_ir_prio"] = (
        b1_vars["neo_ir_variable"].astype(int) * 100.0
        + (b1_vars["neo_slope_w1_snr"].abs().fillna(0.0) >= 5.0).astype(int) * 50.0
        + (b1_vars["neo_chi2_red_w1"].fillna(0.0) >= 4.0).astype(int) * 25.0
        + b1_vars["neo_chi2_red_w1"].fillna(0.0)
    )
    b1_vars = b1_vars.sort_values("_ir_prio", ascending=False)
    for _, r in b1_vars.head(15).iterrows():
        sid = int(r["source_id"])
        if sid not in seen_sids:
            seen_sids.add(sid)
            panels_spec.append((r, "B1_VAR"))

    # Top 10 Block 1 showcase blends (PM_STATIC_CONTAMINANT + TRACTOR_EXCESS_VANISHES_HEAVY_BLEND)
    blends = b1[
        b1["audit_class"].isin(["PM_STATIC_CONTAMINANT", "TRACTOR_EXCESS_VANISHES_HEAVY_BLEND"])
        & b1["ls_id"].notna()
    ].copy()
    blends["blend_rank"] = blends["audit_class"].eq("PM_STATIC_CONTAMINANT").astype(int) * 1e6 + blends["fracflux_w1"].fillna(0.0)
    blends = blends.sort_values("blend_rank", ascending=False)
    for _, r in blends.head(10).iterrows():
        sid = int(r["source_id"])
        if sid not in seen_sids:
            seen_sids.add(sid)
            tag = "B1_STATIC" if r["audit_class"] == "PM_STATIC_CONTAMINANT" else "B1_BLEND"
            panels_spec.append((r, tag))

    print(f"[5/5] Generating {len(panels_spec)} dual Optical+IR cutout panels in {CUTOUT_DIR}...")
    saved_files = []
    for r, tag in panels_spec:
        p = generate_cutout_panel(r, tag)
        saved_files.append(p.name)
    return saved_files


def main() -> None:
    """Run Color #2 Phase 2 time-domain vetting (ls_dr10.wise, NEOWISE-R, ZTF, SIMBAD, cutouts)."""
    parser = argparse.ArgumentParser(description="Phase 2: Multi-epoch WISE/NEOWISE-R, ZTF, SIMBAD, and dual cutouts")
    _ = parser.parse_args()

    PROC_DIR.mkdir(parents=True, exist_ok=True)
    REP_DIR.mkdir(parents=True, exist_ok=True)

    cohort, all_wise_ls_ids = build_target_cohort()

    ls_wise_df = fetch_and_analyze_ls_wise(all_wise_ls_ids)
    ls_wise_df.to_csv(PROC_DIR / "block1_ls_wise_variability.csv", index=False)

    neo_df = fetch_and_analyze_neowise(cohort)
    ztf_df = fetch_and_analyze_ztf(cohort)
    simbad_df = fetch_simbad_xmatch(cohort)

    vet = cohort.merge(ls_wise_df, on="ls_id", how="left")
    vet = vet.merge(neo_df, on="source_id", how="left")
    vet = vet.merge(ztf_df, on="source_id", how="left")
    vet = vet.merge(simbad_df, on="source_id", how="left")

    vet["neo_ir_variable"] = vet["neo_ir_variable"].fillna(False).astype(bool)
    vet["ztf_opt_variable"] = vet["ztf_opt_variable"].fillna(False).astype(bool)

    vet["lit_name"] = vet["source_id"].map(lambda s: LIT_CROSS_IDS.get(int(s), ("", ""))[0])
    vet["lit_class"] = vet["source_id"].map(lambda s: LIT_CROSS_IDS.get(int(s), ("", ""))[1])
    vet["final_vetting_status"] = vet["source_id"].map(BLOCK2A_FINAL_VETTING).fillna("")

    vet.to_csv(PROC_DIR / "phase2_vetting_master.csv", index=False)

    print("\n=== Positive Control NEOWISE-R + ZTF Recovery Check ===")
    ctrl_sub = vet[vet["is_control"]]
    print(
        ctrl_sub[
            [
                "control_name",
                "neo_n_visits_w1",
                "neo_mjd_max",
                "neo_chi2_red_w1",
                "neo_stetson_j",
                "neo_amp_w1_mag",
                "neo_ir_variable",
                "ztf_n_g",
                "ztf_chi2_red_g",
                "ztf_opt_variable",
            ]
        ].to_string(index=False)
    )

    cutout_files = build_cutouts(vet)

    b2a_df = vet[vet["in_block2a"]]
    b1_df = vet[vet["in_block1"] & (~vet["is_control"])]
    summary = {
        "phase2_cohort_total": int(len(vet)),
        "controls_checked": int(len(ctrl_sub)),
        "controls_neo_ir_variable": ctrl_sub.set_index("control_name")["neo_ir_variable"].to_dict(),
        "controls_ztf_opt_variable": ctrl_sub.set_index("control_name")["ztf_opt_variable"].to_dict(),
        "block2a_total_checked": int(len(b2a_df)),
        "block2a_neo_ir_variable": int(b2a_df["neo_ir_variable"].sum()),
        "block2a_ztf_opt_variable": int(b2a_df["ztf_opt_variable"].sum()),
        "block1_confirmed_checked": int(len(b1_df)),
        "block1_neo_ir_variable": int(b1_df["neo_ir_variable"].sum()),
        "block1_ztf_opt_variable": int(b1_df["ztf_opt_variable"].sum()),
        "cutouts_generated": len(cutout_files),
    }
    (REP_DIR / "color2_phase2_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print("\nPhase 2 Summary:")
    print(json.dumps(summary, indent=2))
    print(f"Saved master vetting table -> {PROC_DIR / 'phase2_vetting_master.csv'}")


if __name__ == "__main__":
    main()
