"""Step 2 (Color #9): Resumable overnight ZTF DR sweep of 42,231 100-200 pc Gaia DR3 WDs.

Architecture for unattended ~8-hour execution:
- Processes the sample in **100-star atomic checkpoints** (~423 chunks).
- Downloads unclipped ZTF DR curves via SNAD (``--download-workers 4``) with 5 retries
  and exponential backoff, writing atomically to ``data/raw/ztf/{source_id}.csv``.
- Runs ``audit_wd_per_oid`` across ``--cpu-workers 20`` processes (per-OID median alignment,
  5-sigma dips/outbursts with baseline-floored bright-side error, beat-alias dual-band LS,
  Rayleigh dip coherence + 2-stage BLS + 500-trial MC FAP on surviving eclipsers).
- Upon finishing all chunks, automatically executes Phase 2B:
  1. Merges all chunks into ``data/processed/color9_wd_sweep_all.csv``.
  2. Queries ESA Gaia DR3 TAP (``<= 30"``) for PSF blends and Sirius-like bright-star
     halo glare on all photometrically clean candidates.
  3. Cross-matches all photometrically clean candidates against AAVSO VSX (``B/vsx/vsx``).
  4. Writes ``color9_100_200pc_wd_master.csv``, ``color9_confirmed_variables_and_eclipsers.csv``,
     and ``reports/color9_overnight_summary.json``.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from datetime import datetime
import io
import json
from pathlib import Path
import sys
import time
from typing import Any

import numpy as np
import pandas as pd
import requests

C9_DIR = Path(__file__).resolve().parents[1]
REPO_ROOT = C9_DIR.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from c009_100_200pc_wd_eclipse_sweep.src.wd200_math import (
    FINAL_ECLIPSING_OR_DIPPER,
    FINAL_ERUPTIVE_OR_IRREG_WD,
    FINAL_FP_OID_OR_NOISE,
    FINAL_PERIODIC_WD,
    GAIA_DR3_EPOCH_MJD,
    ZTF_MEAN_EPOCH_MJD,
    angular_separation_arcsec,
    audit_wd_per_oid,
    classify_bright_halo_contamination,
    classify_color9_final_bucket,
    propagate_ra_dec,
)

RAW_DIR = C9_DIR / "data" / "raw"
ZTF_DIR = RAW_DIR / "ztf"
PROC_DIR = C9_DIR / "data" / "processed"
CKPT_DIR = PROC_DIR / "sweep_checkpoints"
REP_DIR = C9_DIR / "reports"
LOG_DIR = C9_DIR / "logs"
LOG_FILE = LOG_DIR / "overnight_progress.log"

SAMPLE_CSV = PROC_DIR / "wd_100_200pc_sample.csv"
SWEEP_ALL_CSV = PROC_DIR / "color9_wd_sweep_all.csv"
NB30_CACHE_CSV = RAW_DIR / "gaia_neighbors_30arcsec_clean.csv"
VSX_CACHE_CSV = RAW_DIR / "vsx_clean_cands.csv"
MASTER_CSV = PROC_DIR / "color9_100_200pc_wd_master.csv"
CONF_CSV = PROC_DIR / "color9_confirmed_variables_and_eclipsers.csv"
SUMMARY_JSON = REP_DIR / "color9_overnight_summary.json"

ZTF_SNAD_URL = "https://db.ztf.snad.space/api/v3/data/latest/circle/full/json"
ESA_GAIA_TAP_URL = "https://gea.esac.esa.int/tap-server/tap/sync"
VIZIER_URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
EMPTY_ZTF_HEADER = "oid,mjd,mag,magerr,catflags,filtercode,ra,dec\n"


def _log(msg: str) -> None:
    """Print a timestamped status line and append it to ``logs/overnight_progress.log``."""
    ts = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    line = f"[{ts}] {msg}"
    print(line, flush=True)
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    with LOG_FILE.open("a", encoding="utf-8") as fh:
        fh.write(line + "\n")


def _download_one_ztf(row: dict[str, Any]) -> tuple[int, str]:
    """Download and atomically cache one clean unclipped ZTF DR curve from SNAD."""
    sid = int(row["source_id"])
    out_p = ZTF_DIR / f"{sid}.csv"
    if out_p.exists():
        return sid, "cached"

    ra_g, dec_g = float(row["ra"]), float(row["dec"])
    pmra = float(row["pmra"]) if pd.notna(row.get("pmra")) else 0.0
    pmdec = float(row["pmdec"]) if pd.notna(row.get("pmdec")) else 0.0
    pm_tot = float(np.hypot(pmra, pmdec))
    ra_z, dec_z = propagate_ra_dec(ra_g, dec_g, pmra, pmdec, GAIA_DR3_EPOCH_MJD, ZTF_MEAN_EPOCH_MJD)
    rad_arcsec = 5.0 if pm_tot > 400.0 else (3.5 if pm_tot > 150.0 else 2.5)
    params = {"ra": f"{float(ra_z):.6f}", "dec": f"{float(dec_z):.6f}", "radius_arcsec": f"{rad_arcsec:.1f}"}

    last_err: Exception | None = None
    for attempt in range(1, 6):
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
                    rows_csv.append(f"{oid},{pt['mjd']},{pt['mag']},{pt['magerr']},0,{filt},{o_ra},{o_dec}")
            tmp = out_p.with_suffix(".tmp")
            tmp.write_text(EMPTY_ZTF_HEADER + ("\n".join(rows_csv) + "\n" if rows_csv else ""), encoding="utf-8")
            tmp.replace(out_p)
            return sid, "ok"
        except Exception as exc:
            last_err = exc
            if attempt < 5:
                time.sleep(min(2.0 * (2 ** (attempt - 1)), 30.0))
    return sid, f"err:{type(last_err).__name__}"


def _analyze_one_star(task: tuple[dict[str, Any], str, int, int]) -> dict[str, Any]:
    """Worker function: load cached ZTF CSV and run full per-OID anti-artifact vetting."""
    row, dl_status, n_mc, seed = task
    sid = int(row["source_id"])
    ra_g, dec_g = float(row["ra"]), float(row["dec"])
    pmra = float(row["pmra"]) if pd.notna(row.get("pmra")) else 0.0
    pmdec = float(row["pmdec"]) if pd.notna(row.get("pmdec")) else 0.0

    z_path = ZTF_DIR / f"{sid}.csv"
    zdf = None
    if z_path.exists():
        try:
            txt = z_path.read_text(encoding="utf-8", errors="replace").strip()
            if txt and "mjd" in txt.splitlines()[0].lower():
                zdf = pd.read_csv(io.StringIO(txt))
        except Exception:
            zdf = None

    res = audit_wd_per_oid(zdf, ra_g, dec_g, pmra=pmra, pmdec=pmdec, n_mc_trials=n_mc, seed=seed)
    return {
        "source_id": sid,
        "ra": ra_g,
        "dec": dec_g,
        "ra_j2000": float(row["ra_j2000"]),
        "dec_j2000": float(row["dec_j2000"]),
        "l": float(row["l"]),
        "b": float(row["b"]),
        "parallax": float(row["parallax"]),
        "parallax_error": float(row["parallax_error"]),
        "dist_pc": float(row["dist_pc"]),
        "pm_tot_mas_yr": float(row["pm_tot_mas_yr"]),
        "phot_g_mean_mag": float(row["phot_g_mean_mag"]),
        "bp_rp": float(row["bp_rp"]),
        "M_G": float(row["M_G"]),
        "ruwe": float(row["ruwe"]) if pd.notna(row.get("ruwe")) else float("nan"),
        "dl_status": dl_status,
        **res,
    }


def _run_gaia_adql(adql: str, label: str, max_tries: int = 6) -> pd.DataFrame:
    """Execute a synchronous ADQL query against ESA Gaia DR3 TAP with retries."""
    last_err: Exception | None = None
    for attempt in range(1, max_tries + 1):
        try:
            r = requests.post(
                ESA_GAIA_TAP_URL,
                data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
                timeout=90,
            )
            r.raise_for_status()
            txt = r.text
            if txt.lstrip().startswith("<") or not txt.strip():
                raise RuntimeError(f"TAP XML/empty response: {txt[:250]}")
            return pd.read_csv(io.StringIO(txt))
        except Exception as exc:
            last_err = exc
            if attempt < max_tries:
                time.sleep(min(4.0 * attempt, 45.0))
    raise RuntimeError(f"{label} failed after {max_tries} tries: {last_err}") from last_err


def _fetch_gaia_neighbors_30arcsec(df_clean: pd.DataFrame) -> pd.DataFrame:
    """Query ESA Gaia DR3 TAP for PSF blends (<= 5") and Sirius-like bright halos (<= 30")."""
    if df_clean.empty:
        return pd.DataFrame(columns=[
            "source_id", "n_gaia_nb_2p5", "n_gaia_nb_5p0", "nearest_gaia_nb_arcsec",
            "nearest_gaia_nb_dmag", "bright_halo_contaminated", "halo_reason",
            "brightest_halo_sid", "brightest_halo_sep_arcsec", "brightest_halo_gmag",
            "brightest_halo_same_plx",
        ])

    need_ids = set(df_clean["source_id"].astype("int64").tolist())
    cached = (
        pd.read_csv(NB30_CACHE_CSV, dtype={"source_id": "Int64", "brightest_halo_sid": str}, keep_default_na=False, na_values=["", "null", "NULL", "nan", "NaN"])
        if NB30_CACHE_CSV.exists()
        else pd.DataFrame()
    )
    have_ids = set(cached["source_id"].astype("int64").tolist()) if not cached.empty else set()
    missing = sorted(need_ids - have_ids)
    if not missing:
        return cached[cached["source_id"].isin(need_ids)].reset_index(drop=True)

    df_todo = df_clean[df_clean["source_id"].isin(missing)].copy().reset_index(drop=True)
    _log(f"Phase 2B: Querying ESA Gaia DR3 30\" neighbors for {len(df_todo)} clean candidates...")
    rad30 = 30.0 / 3600.0
    rad5 = 5.0 / 3600.0
    cones: list[pd.DataFrame] = []
    batch_size = 20
    n_batches = (len(df_todo) + batch_size - 1) // batch_size
    for b_idx, start in enumerate(range(0, len(df_todo), batch_size), start=1):
        chunk = df_todo.iloc[start : start + batch_size]
        cond30 = " OR ".join(
            f"1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {float(r['ra']):.6f}, {float(r['dec']):.6f}, {rad30:.6f}))"
            for _, r in chunk.iterrows()
        )
        cond5 = " OR ".join(
            f"1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {float(r['ra']):.6f}, {float(r['dec']):.6f}, {rad5:.6f}))"
            for _, r in chunk.iterrows()
        )
        adql = (
            "SELECT source_id, ra, dec, phot_g_mean_mag, parallax, parallax_error "
            f"FROM gaiadr3.gaia_source WHERE ({cond30}) AND (phot_g_mean_mag <= 15.5 OR {cond5})"
        )
        dfb = _run_gaia_adql(adql, f"Gaia 30\" NB batch {b_idx}/{n_batches}")
        if not dfb.empty:
            cones.append(dfb)
        if b_idx % 5 == 0 or b_idx == n_batches:
            _log(f"  Gaia 30\" progress: {b_idx}/{n_batches} batches")

    if cones:
        all_c = pd.concat(cones, ignore_index=True).drop_duplicates(subset=["source_id"]).reset_index(drop=True)
        all_ra = all_c["ra"].to_numpy(dtype=np.float64)
        all_dec = all_c["dec"].to_numpy(dtype=np.float64)
        all_sid = all_c["source_id"].astype("int64").to_numpy()
        all_g = pd.to_numeric(all_c["phot_g_mean_mag"], errors="coerce").to_numpy(dtype=np.float64)
        all_plx = pd.to_numeric(all_c["parallax"], errors="coerce").to_numpy(dtype=np.float64)
        all_plxe = pd.to_numeric(all_c["parallax_error"], errors="coerce").to_numpy(dtype=np.float64)
    else:
        all_ra = all_dec = all_g = all_plx = all_plxe = np.empty(0, dtype=np.float64)
        all_sid = np.empty(0, dtype=np.int64)

    prio = {
        "GAIA_NEIGHBOR_BLEND_2P5ARC": 0,
        "GAIA_WING_BLEND_6ARC": 1,
        "BRIGHT_STAR_HALO_GLARE_30ARC": 2,
        "CLEAN": 3,
    }
    rows: list[dict[str, Any]] = []
    for _, r in df_todo.iterrows():
        sid0 = int(r["source_id"])
        g0 = float(r["phot_g_mean_mag"]) if pd.notna(r["phot_g_mean_mag"]) else float("nan")
        plx0 = float(r["parallax"]) if pd.notna(r["parallax"]) else float("nan")
        plxe0 = float(r["parallax_error"]) if pd.notna(r["parallax_error"]) else 0.0
        seps = angular_separation_arcsec(float(r["ra"]), float(r["dec"]), all_ra, all_dec) if len(all_sid) > 0 else np.empty(0)
        other = (all_sid != sid0) & (seps <= 30.0)
        n25 = int(np.sum(other & (seps <= 2.5)))
        n50 = int(np.sum(other & (seps <= 5.0)))

        near_sep = near_dmag = float("nan")
        other5 = other & (seps <= 5.0)
        if np.any(other5):
            idx5 = np.nonzero(other5)[0]
            bi = idx5[int(np.argmin(seps[idx5]))]
            near_sep = float(seps[bi])
            near_dmag = float(all_g[bi] - g0) if (np.isfinite(all_g[bi]) and np.isfinite(g0)) else float("nan")

        best_reason = "CLEAN"
        halo_sep = halo_g = float("nan")
        halo_same_plx = False
        halo_nb_sid = ""
        for idx in np.nonzero(other)[0]:
            rsn = classify_bright_halo_contamination(g0, float(seps[idx]), float(all_g[idx]))
            if rsn == "CLEAN":
                continue
            if (
                prio[rsn] < prio[best_reason]
                or (prio[rsn] == prio[best_reason] and (not np.isfinite(halo_g) or all_g[idx] < halo_g))
            ):
                best_reason = rsn
                halo_sep = float(seps[idx])
                halo_g = float(all_g[idx]) if np.isfinite(all_g[idx]) else float("nan")
                halo_nb_sid = str(int(all_sid[idx]))
                if np.isfinite(plx0) and np.isfinite(all_plx[idx]):
                    pe = float(all_plxe[idx]) if np.isfinite(all_plxe[idx]) else 0.0
                    halo_same_plx = bool(abs(all_plx[idx] - plx0) <= 3.0 * np.hypot(plxe0, pe) + 1.0)
                else:
                    halo_same_plx = False

        rows.append(
            {
                "source_id": sid0,
                "n_gaia_nb_2p5": n25,
                "n_gaia_nb_5p0": n50,
                "nearest_gaia_nb_arcsec": near_sep,
                "nearest_gaia_nb_dmag": near_dmag,
                "bright_halo_contaminated": best_reason != "CLEAN",
                "halo_reason": best_reason,
                "brightest_halo_sid": halo_nb_sid,
                "brightest_halo_sep_arcsec": halo_sep,
                "brightest_halo_gmag": halo_g,
                "brightest_halo_same_plx": halo_same_plx,
            }
        )

    new_df = pd.DataFrame(rows)
    new_df["source_id"] = new_df["source_id"].astype("Int64")
    new_df["brightest_halo_sid"] = new_df["brightest_halo_sid"].fillna("").astype(str)
    combined = (
        pd.concat([cached, new_df], ignore_index=True).drop_duplicates(subset=["source_id"], keep="last")
        if not cached.empty
        else new_df
    )
    combined["brightest_halo_sid"] = combined["brightest_halo_sid"].fillna("").astype(str).str.replace(r"\.0$", "", regex=True)
    combined = combined.sort_values("source_id").reset_index(drop=True)
    combined.to_csv(NB30_CACHE_CSV, index=False)
    return combined[combined["source_id"].isin(need_ids)].reset_index(drop=True)


def _parse_vizier_tsv(text: str) -> pd.DataFrame:
    """Parse a Harvard VizieR ``asu-tsv`` response into a pandas DataFrame."""
    data_lines = [line for line in text.splitlines() if line.strip() and not line.startswith("#")]
    if len(data_lines) < 3:
        return pd.DataFrame()
    return pd.read_csv(io.StringIO("\n".join([data_lines[0]] + data_lines[3:])), sep="\t", dtype=str)


def _fetch_vsx_one(task: tuple[int, float, float]) -> dict[str, Any]:
    """Query Harvard VizieR ``B/vsx/vsx`` at J2000 for one target (<= 5.0 arcsec)."""
    sid, ra0, dec0 = task
    params = {
        "-source": "B/vsx/vsx",
        "-c": f"{ra0:.6f} {dec0:+.6f}",
        "-c.rs": "5.0",
        "-out.max": "5",
        "-out": "Name,Type,Period,max,min,RAJ2000,DEJ2000",
    }
    empty = {
        "source_id": sid,
        "in_vsx": False,
        "vsx_origin": "NOT_IN_VSX",
        "vsx_sep_arcsec": float("nan"),
        "vsx_name": "",
        "vsx_type": "",
        "vsx_period_d": float("nan"),
    }
    for attempt in range(1, 5):
        try:
            r = requests.get(VIZIER_URL, params=params, timeout=25)
            r.raise_for_status()
            df_v = _parse_vizier_tsv(r.text)
            if df_v.empty:
                return empty
            ra_c = "_RAJ2000" if "_RAJ2000" in df_v.columns else "RAJ2000"
            dec_c = "_DEJ2000" if "_DEJ2000" in df_v.columns else "DEJ2000"
            df_v[ra_c] = pd.to_numeric(df_v[ra_c], errors="coerce")
            df_v[dec_c] = pd.to_numeric(df_v[dec_c], errors="coerce")
            seps = angular_separation_arcsec(ra0, dec0, df_v[ra_c], df_v[dec_c])
            if not np.any(np.isfinite(seps)):
                return empty
            bi = int(np.nanargmin(seps))
            bsep = float(seps[bi])
            if bsep > 5.0:
                return empty
            row = df_v.iloc[bi]
            name = str(row.get("Name", "") or "").strip()
            vtype = str(row.get("Type", "") or "").strip()
            origin = "VSX_GAIA_AUTO" if name.upper().startswith(("GAIA DR3", "GAIA DR2")) else "VSX_INDEPENDENT"
            p_raw = str(row.get("Period", "") or "").strip()
            try:
                p_val = float(p_raw) if p_raw else float("nan")
            except Exception:
                p_val = float("nan")
            return {
                "source_id": sid,
                "in_vsx": True,
                "vsx_origin": origin,
                "vsx_sep_arcsec": bsep,
                "vsx_name": name,
                "vsx_type": vtype,
                "vsx_period_d": p_val,
            }
        except Exception:
            if attempt < 4:
                time.sleep(1.5 * attempt)
    return {**empty, "vsx_origin": "VSX_ERROR"}


def _fetch_vsx(df_clean: pd.DataFrame) -> pd.DataFrame:
    """Cross-match clean candidates against AAVSO VSX at J2000 with incremental caching."""
    if df_clean.empty:
        return pd.DataFrame(columns=["source_id", "in_vsx", "vsx_origin", "vsx_sep_arcsec", "vsx_name", "vsx_type", "vsx_period_d"])
    need_ids = set(df_clean["source_id"].astype("int64").tolist())
    cached = pd.read_csv(VSX_CACHE_CSV, dtype={"source_id": "Int64"}) if VSX_CACHE_CSV.exists() else pd.DataFrame()
    have_ids = set(cached["source_id"].astype("int64").tolist()) if not cached.empty else set()
    missing = sorted(need_ids - have_ids)
    if not missing:
        return cached[cached["source_id"].isin(need_ids)].reset_index(drop=True)

    df_todo = df_clean[df_clean["source_id"].isin(missing)].copy().reset_index(drop=True)
    _log(f"Phase 2B: Cross-matching {len(df_todo)} clean candidates against AAVSO VSX...")
    tasks = [(int(r["source_id"]), float(r["ra_j2000"]), float(r["dec_j2000"])) for _, r in df_todo.iterrows()]
    rows: list[dict[str, Any]] = []
    with ThreadPoolExecutor(max_workers=6) as pool:
        futs = [pool.submit(_fetch_vsx_one, tk) for tk in tasks]
        for done, fut in enumerate(as_completed(futs), start=1):
            rows.append(fut.result())
            if done % 100 == 0 or done == len(tasks):
                _log(f"  VSX progress: {done}/{len(tasks)}")
    new_df = pd.DataFrame(rows)
    new_df["source_id"] = new_df["source_id"].astype("Int64")
    combined = (
        pd.concat([cached, new_df], ignore_index=True).drop_duplicates(subset=["source_id"], keep="last")
        if not cached.empty
        else new_df
    )
    combined = combined.sort_values("source_id").reset_index(drop=True)
    combined.to_csv(VSX_CACHE_CSV, index=False)
    return combined[combined["source_id"].isin(need_ids)].reset_index(drop=True)


def run_post_sweep_phase2b(master_all: pd.DataFrame, runtime_hr: float) -> None:
    """Automatically run 30\" Gaia bright-halo vetting and AAVSO VSX match on clean candidates."""
    clean_classes = ["ECLIPSE_STRONG", "DEEP_DIPPER", "PERIODIC", "ERUPTIVE_OR_IRREG"]
    df_clean = master_all[master_all["phot_class"].isin(clean_classes)].copy().reset_index(drop=True)
    _log(f"Phase 2B started: {len(df_clean)} photometrically clean candidates out of {len(master_all):,} WDs.")

    df_nb = _fetch_gaia_neighbors_30arcsec(df_clean)
    df_vsx = _fetch_vsx(df_clean)

    df_m = master_all.merge(df_nb, on="source_id", how="left").merge(df_vsx, on="source_id", how="left")
    df_m["n_gaia_nb_2p5"] = df_m["n_gaia_nb_2p5"].fillna(0).astype(int)
    df_m["n_gaia_nb_5p0"] = df_m["n_gaia_nb_5p0"].fillna(0).astype(int)
    df_m["bright_halo_contaminated"] = df_m["bright_halo_contaminated"].fillna(False).astype(bool)
    df_m["halo_reason"] = df_m["halo_reason"].fillna("NOT_CHECKED")
    df_m["brightest_halo_same_plx"] = df_m["brightest_halo_same_plx"].fillna(False).astype(bool)
    df_m["in_vsx"] = df_m["in_vsx"].fillna(False).astype(bool)
    df_m["vsx_origin"] = df_m["vsx_origin"].fillna("NOT_CHECKED")

    final_buckets: list[str] = []
    final_reasons: list[str] = []
    for _, r in df_m.iterrows():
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

    df_m.to_csv(MASTER_CSV, index=False)
    conf_buckets = [FINAL_ECLIPSING_OR_DIPPER, FINAL_PERIODIC_WD, FINAL_ERUPTIVE_OR_IRREG_WD]
    df_conf = df_m[df_m["final_bucket"].isin(conf_buckets)].copy()
    df_conf.to_csv(CONF_CSV, index=False)

    summary = {
        "n_total": int(len(df_m)),
        "download_errors": int(df_m["dl_status"].astype(str).str.startswith("err").sum()),
        "ztf_ep_ge_40": int((df_m["oid_n_total"] >= 40).sum()),
        "phot_class_counts": {str(k): int(v) for k, v in df_m["phot_class"].value_counts().items()},
        "final_bucket_counts": {str(k): int(v) for k, v in df_m["final_bucket"].value_counts().items()},
        "final_reason_counts": {str(k): int(v) for k, v in df_m["final_reason"].value_counts().items()},
        "n_confirmed_total": int(len(df_conf)),
        "n_confirmed_ecl_strong": int((df_conf["phot_class"] == "ECLIPSE_STRONG").sum()) if not df_conf.empty else 0,
        "n_sirius_wide_binaries_killed": int(((df_m["final_reason"] == "BRIGHT_STAR_HALO_GLARE_30ARC") & df_m["brightest_halo_same_plx"]).sum()),
        "runtime_hours_last_session": round(runtime_hr, 2),
    }
    SUMMARY_JSON.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    _log(f"=== COLOR #9 OVERNIGHT COMPLETE! Summary: {json.dumps(summary)} ===")


def main() -> None:
    """CLI entry point for the resumable overnight 100-200 pc white dwarf ZTF DR sweep."""
    parser = argparse.ArgumentParser(description="Color #9: Overnight 100-200 pc WD ZTF DR sweep.")
    parser.add_argument("--chunk-size", type=int, default=100, help="Stars per checkpoint CSV (default: 100).")
    parser.add_argument("--download-workers", type=int, default=4, help="Parallel SNAD ZTF downloads (default: 4).")
    parser.add_argument("--cpu-workers", type=int, default=20, help="Parallel CPU workers (default: 20).")
    parser.add_argument("--mc-trials", type=int, default=500, help="Monte Carlo trials per eclipse candidate.")
    parser.add_argument("--limit", type=int, default=None, help="Optional pilot limit (writes pilot_run.csv only).")
    args = parser.parse_args()

    ZTF_DIR.mkdir(parents=True, exist_ok=True)
    CKPT_DIR.mkdir(parents=True, exist_ok=True)
    REP_DIR.mkdir(parents=True, exist_ok=True)
    LOG_DIR.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(SAMPLE_CSV, dtype={"source_id": "Int64"})
    is_pilot = args.limit is not None
    if is_pilot:
        df = df.head(int(args.limit)).copy()
        _log(f"=== COLOR #9 PILOT MODE: {len(df)} stars ===")
    else:
        _log(f"=== COLOR #9 FULL OVERNIGHT SWEEP: {len(df):,} WDs (100-200 pc) | chunk={args.chunk_size}, dl={args.download_workers}, cpu={args.cpu_workers}, mc={args.mc_trials} ===")

    chunks = [df.iloc[i : i + args.chunk_size] for i in range(0, len(df), args.chunk_size)]
    n_chunks = len(chunks)
    t_start = time.time()
    stars_done_session = 0
    cum_counts = {"ECLIPSE_STRONG": 0, "DEEP_DIPPER": 0, "PERIODIC": 0, "ERUPTIVE_OR_IRREG": 0}
    pilot_frames: list[pd.DataFrame] = []

    with ProcessPoolExecutor(max_workers=int(args.cpu_workers)) as cpu_pool:
        for c_idx, ch in enumerate(chunks):
            ckpt_path = CKPT_DIR / f"chunk_{c_idx:04d}.csv"
            if (not is_pilot) and ckpt_path.exists():
                cdf = pd.read_csv(ckpt_path, dtype={"source_id": "Int64"})
                vc = cdf["phot_class"].value_counts().to_dict()
                for k in cum_counts:
                    cum_counts[k] += int(vc.get(k, 0))
                continue

            tc0 = time.time()
            recs = ch.to_dict("records")

            dl_map: dict[int, str] = {}
            dl_errs = 0
            with ThreadPoolExecutor(max_workers=int(args.download_workers)) as dl_pool:
                futs = [dl_pool.submit(_download_one_ztf, r) for r in recs]
                for fut in as_completed(futs):
                    sid, st = fut.result()
                    dl_map[sid] = st
                    if st.startswith("err"):
                        dl_errs += 1
            t_dl = time.time() - tc0

            t_cpu0 = time.time()
            base_seed = 10000 + c_idx * int(args.chunk_size)
            work_items = [
                (r, dl_map.get(int(r["source_id"]), "unknown"), int(args.mc_trials), base_seed + j)
                for j, r in enumerate(recs)
            ]
            out_rows = list(cpu_pool.map(_analyze_one_star, work_items))
            t_cpu = time.time() - t_cpu0

            cdf = pd.DataFrame(out_rows)
            cdf["source_id"] = cdf["source_id"].astype("Int64")
            vc = cdf["phot_class"].value_counts().to_dict()
            for k in cum_counts:
                cum_counts[k] += int(vc.get(k, 0))

            if is_pilot:
                pilot_frames.append(cdf)
            else:
                tmp = ckpt_path.with_suffix(".tmp")
                cdf.to_csv(tmp, index=False)
                tmp.replace(ckpt_path)

            stars_done_session += len(recs)
            elapsed = time.time() - t_start
            rate = elapsed / max(1, stars_done_session)
            total_done = min((c_idx + 1) * args.chunk_size, len(df))
            eta_hr = (max(0, len(df) - total_done) * rate) / 3600.0
            _log(
                f"Chunk {c_idx + 1:3d}/{n_chunks:3d} ({100.0 * total_done / len(df):5.1f}%) | "
                f"dl={t_dl:5.1f}s cpu={t_cpu:5.1f}s errs={dl_errs} | "
                f"ecl={cum_counts['ECLIPSE_STRONG']} dip={cum_counts['DEEP_DIPPER']} "
                f"per={cum_counts['PERIODIC']} eru={cum_counts['ERUPTIVE_OR_IRREG']} | "
                f"rate={rate:.2f}s/star | ETA={eta_hr:.2f}h"
            )

    if is_pilot:
        pdf = pd.concat(pilot_frames, ignore_index=True)
        out_p = PROC_DIR / "pilot_run.csv"
        pdf.to_csv(out_p, index=False)
        _log(f"Pilot finished: {len(pdf)} stars -> {out_p} | phot_class={pdf['phot_class'].value_counts().to_dict()}")
        return

    all_ckpts = sorted(CKPT_DIR.glob("chunk_*.csv"))
    master_all = pd.concat([pd.read_csv(p, dtype={"source_id": "Int64"}) for p in all_ckpts], ignore_index=True)
    master_all = master_all.drop_duplicates(subset=["source_id"]).sort_values("source_id").reset_index(drop=True)
    master_all.to_csv(SWEEP_ALL_CSV, index=False)
    _log(f"Merged {len(master_all):,} WDs -> {SWEEP_ALL_CSV}")

    run_post_sweep_phase2b(master_all, (time.time() - t_start) / 3600.0)


if __name__ == "__main__":
    main()
