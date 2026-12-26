"""Step 2 (Color #8): Resumable unattended overnight ZTF DR eclipse sweep for 11,391 100 pc WDs.

Architecture for rock-solid 10-20 hour local execution:
- Processes the sample in **50-star checkpoints** (228 chunks total).
- Each ZTF light curve is downloaded atomically via the official SNAD ZTF DR mirror
  (Malanchev et al. 2023) to ``data/raw/ztf/{source_id}.csv`` and never overwritten.
- Each chunk runs a two-stage physical-day BLS (0.04-0.50 d and 0.50-5.0 d) + non-aliased LS
  sweep across ``--cpu-workers`` processes and writes ``sweep_checkpoints/chunk_XXXX.csv``
  atomically. Pressing Ctrl+C, sleeping, or rebooting loses at most the current 50-star chunk.
- After all chunks finish, automatically merges ``color8_wd_sweep_master.csv`` and runs
  500-trial cadence-preserving Monte Carlo FAP + zero-baseline consistency-interval period
  refinement on every ``STRONG_ECLIPSE_CANDIDATE``.

Usage (PowerShell):
  .venv\\Scripts\\python.exe -u c008_100pc_wd_eclipse_sweep\\src\\step2_overnight_sweep.py
  .venv\\Scripts\\python.exe -u c008_100pc_wd_eclipse_sweep\\src\\step2_overnight_sweep.py --limit 25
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

C8_DIR = Path(__file__).resolve().parents[1]
REPO_ROOT = C8_DIR.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from c008_100pc_wd_eclipse_sweep.src.wd_eclipse_math import (
    GAIA_DR3_EPOCH_MJD,
    ZTF_MEAN_EPOCH_MJD,
    prepare_unclipped_ztf,
    propagate_ra_dec,
    sweep_single_wd_lightcurve,
    verify_eclipse_monte_carlo,
)

RAW_DIR = C8_DIR / "data" / "raw"
ZTF_DIR = RAW_DIR / "ztf"
PROC_DIR = C8_DIR / "data" / "processed"
CKPT_DIR = PROC_DIR / "sweep_checkpoints"
CKPT_V11_DIR = PROC_DIR / "sweep_checkpoints_v1_1"
REP_DIR = C8_DIR / "reports"
LOG_DIR = C8_DIR / "logs"
LOG_FILE = LOG_DIR / "overnight_progress.log"
SAMPLE_CSV = PROC_DIR / "wd_100pc_sample_14350.csv"
SAMPLE_V10_CSV = PROC_DIR / "wd_100pc_sample_11391.csv"

ZTF_SNAD_URL = "https://db.ztf.snad.space/api/v3/data/latest/circle/full/json"
EMPTY_ZTF_HEADER = "oid,mjd,mag,magerr,catflags,filtercode,ra,dec\n"


def _log(msg: str) -> None:
    """Print a timestamped status message and append it to ``logs/overnight_progress.log``."""
    ts = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    line = f"[{ts}] {msg}"
    print(line, flush=True)
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    with LOG_FILE.open("a", encoding="utf-8") as fh:
        fh.write(line + "\n")


def _download_one_ztf(row: dict[str, Any]) -> tuple[int, str]:
    """Download and atomically cache one clean unclipped ZTF DR curve from the SNAD mirror."""
    sid = int(row["source_id"])
    out_p = ZTF_DIR / f"{sid}.csv"
    if out_p.exists():
        return sid, "cached"

    ra_g, dec_g = float(row["ra"]), float(row["dec"])
    pmra = float(row["pmra"]) if pd.notna(row.get("pmra")) else 0.0
    pmdec = float(row["pmdec"]) if pd.notna(row.get("pmdec")) else 0.0
    pm_tot = float(np.hypot(pmra, pmdec))
    ra_z, dec_z = propagate_ra_dec(ra_g, dec_g, pmra, pmdec, GAIA_DR3_EPOCH_MJD, ZTF_MEAN_EPOCH_MJD)
    # Use a wider cone for high-proper-motion white dwarfs so epochs across 2018-2024 stay captured.
    rad_arcsec = 5.0 if pm_tot > 400.0 else (3.5 if pm_tot > 150.0 else 2.5)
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
                    rows_csv.append(f"{oid},{pt['mjd']},{pt['mag']},{pt['magerr']},0,{filt},{o_ra},{o_dec}")
            tmp = out_p.with_suffix(".tmp")
            tmp.write_text(EMPTY_ZTF_HEADER + ("\n".join(rows_csv) + "\n" if rows_csv else ""), encoding="utf-8")
            tmp.replace(out_p)
            return sid, "ok"
        except Exception as exc:
            last_err = exc
            if attempt < 4:
                time.sleep(2.0 * (2 ** (attempt - 1)))
    return sid, f"err:{type(last_err).__name__}"


def _analyze_one_star(args: tuple[dict[str, Any], str]) -> dict[str, Any]:
    """Worker function: load cached ZTF CSV for one WD and run the two-stage BLS + LS sweep."""
    row, dl_status = args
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

    t, y_rel, dy, n_g, n_r, med_g, med_r = prepare_unclipped_ztf(zdf, ra_g, dec_g, pmra, pmdec, max_sep_arcsec=2.0)
    res = sweep_single_wd_lightcurve(t, y_rel, dy, n_g, n_r)
    return {
        "source_id": sid,
        "ra": ra_g,
        "dec": dec_g,
        "phot_g_mean_mag": float(row["phot_g_mean_mag"]),
        "bp_rp": float(row["bp_rp"]),
        "dist_pc": float(row["dist_pc"]),
        "M_G": float(row["M_G"]),
        "ruwe": float(row["ruwe"]) if pd.notna(row.get("ruwe")) else float("nan"),
        "dl_status": dl_status,
        "ztf_med_g": med_g,
        "ztf_med_r": med_r,
        **res,
    }


def _mc_verify_one(args: tuple[dict[str, Any], int, int]) -> dict[str, Any]:
    """Worker function: run cadence-preserving Monte Carlo verification on one strong candidate."""
    row, n_trials, seed = args
    sid = int(row["source_id"])
    z_path = ZTF_DIR / f"{sid}.csv"
    zdf = pd.read_csv(z_path) if z_path.exists() else None
    pmra = float(row["pmra"]) if pd.notna(row.get("pmra")) else 0.0
    pmdec = float(row["pmdec"]) if pd.notna(row.get("pmdec")) else 0.0
    t, y_rel, _, _, _, _, _ = prepare_unclipped_ztf(zdf, float(row["ra"]), float(row["dec"]), pmra, pmdec, max_sep_arcsec=2.0)
    mc = verify_eclipse_monte_carlo(t, y_rel, float(row["bls_period_d"]), thr=0.35, n_trials=n_trials, seed=seed)
    return {**row, **mc}


def main() -> None:
    """Run the fully resumable chunked ZTF DR eclipse sweep across all 11,391 100 pc WDs."""
    parser = argparse.ArgumentParser(description="Color #8: Resumable overnight 100 pc WD eclipse sweep.")
    parser.add_argument("--chunk-size", type=int, default=50, help="Stars per checkpoint CSV (default: 50).")
    parser.add_argument("--download-workers", type=int, default=4, help="Parallel SNAD ZTF downloads (default: 4).")
    parser.add_argument("--cpu-workers", type=int, default=6, help="Parallel CPU workers for BLS+LS (default: 6).")
    parser.add_argument("--mc-trials", type=int, default=500, help="Monte Carlo trials per strong eclipser (default: 500).")
    parser.add_argument("--limit", type=int, default=None, help="Optional pilot limit (writes pilot_run.csv only).")
    args = parser.parse_args()

    ZTF_DIR.mkdir(parents=True, exist_ok=True)
    CKPT_DIR.mkdir(parents=True, exist_ok=True)
    REP_DIR.mkdir(parents=True, exist_ok=True)
    LOG_DIR.mkdir(parents=True, exist_ok=True)

    sample_path = SAMPLE_CSV if SAMPLE_CSV.exists() else SAMPLE_V10_CSV
    df = pd.read_csv(sample_path, dtype={"source_id": str})
    df["source_id"] = df["source_id"].str.strip()
    master_csv = PROC_DIR / "color8_wd_sweep_master.csv"
    is_pilot = args.limit is not None
    if is_pilot:
        df = df.head(int(args.limit)).copy()
        _log(f"=== PILOT MODE: {len(df)} stars (raw ZTF CSVs cached permanently for reuse) ===")
    else:
        _log(f"=== FULL SWEEP (v1.1 incremental): {len(df)} 100 pc white dwarfs (chunk={args.chunk_size}, dl={args.download_workers}, cpu={args.cpu_workers}) ===")

    # Reuse completed v1.0 11,391 sweep rows and only download/sweep missing source_ids!
    base_df = pd.DataFrame()
    if (not is_pilot) and master_csv.exists():
        base_df = pd.read_csv(master_csv, dtype={"source_id": str})
        base_df["source_id"] = base_df["source_id"].str.strip()
        have_ids = set(base_df["source_id"].tolist())
        df_todo = df[~df["source_id"].isin(have_ids)].copy().reset_index(drop=True)
        _log(f"Reusing {len(base_df)} cached sweep rows; {len(df_todo)} new WDs to download & sweep.")
        active_ckpt_dir = CKPT_V11_DIR
    else:
        df_todo = df.copy().reset_index(drop=True)
        active_ckpt_dir = CKPT_DIR
    active_ckpt_dir.mkdir(parents=True, exist_ok=True)

    chunks = [df_todo.iloc[i : i + args.chunk_size] for i in range(0, len(df_todo), args.chunk_size)]
    n_chunks = len(chunks)
    t_start = time.time()
    stars_done_session = 0
    cum_strong = 0
    pilot_frames: list[pd.DataFrame] = []

    with ProcessPoolExecutor(max_workers=int(args.cpu_workers)) as cpu_pool:
        for c_idx, ch in enumerate(chunks):
            ckpt_path = active_ckpt_dir / f"chunk_{c_idx:04d}.csv"
            if (not is_pilot) and ckpt_path.exists():
                cdf = pd.read_csv(ckpt_path, dtype={"source_id": str})
                cum_strong += int((cdf["sweep_class"] == "STRONG_ECLIPSE_CANDIDATE").sum())
                continue

            tc0 = time.time()
            recs = ch.to_dict("records")

            # 1. Polite parallel SNAD ZTF DR download for uncached targets in this chunk.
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

            # 2. Parallel physical-day BLS + Lomb-Scargle sweep across the chunk.
            t_cpu0 = time.time()
            work_items = [(r, dl_map.get(int(r["source_id"]), "unknown")) for r in recs]
            out_rows = list(cpu_pool.map(_analyze_one_star, work_items))
            t_cpu = time.time() - t_cpu0

            cdf = pd.DataFrame(out_rows)
            cdf["source_id"] = cdf["source_id"].astype(str)
            n_strong_c = int((cdf["sweep_class"] == "STRONG_ECLIPSE_CANDIDATE").sum())
            cum_strong += n_strong_c

            if is_pilot:
                pilot_frames.append(cdf)
            else:
                tmp = ckpt_path.with_suffix(".tmp")
                cdf.to_csv(tmp, index=False)
                tmp.replace(ckpt_path)

            stars_done_session += len(recs)
            elapsed = time.time() - t_start
            rate = elapsed / max(1, stars_done_session)
            total_done = min((c_idx + 1) * args.chunk_size, len(df_todo))
            remaining = max(0, len(df_todo) - total_done)
            eta_hr = (remaining * rate) / 3600.0
            _log(
                f"Chunk {c_idx + 1:3d}/{n_chunks:3d} ({100.0 * total_done / max(1, len(df_todo)):5.1f}%) | "
                f"dl={t_dl:5.1f}s cpu={t_cpu:5.1f}s errs={dl_errs} | "
                f"strong={cum_strong} (+{n_strong_c}) | rate={rate:.2f}s/star | ETA={eta_hr:.2f}h"
            )

    if is_pilot:
        pdf = pd.concat(pilot_frames, ignore_index=True)
        out_p = PROC_DIR / "pilot_run.csv"
        pdf.to_csv(out_p, index=False)
        _log(f"Pilot finished: {len(pdf)} stars -> {out_p} | classes={pdf['sweep_class'].value_counts().to_dict()}")
        return

    # 3. Merge base + new checkpoints into the master catalog.
    frames: list[pd.DataFrame] = []
    if not base_df.empty:
        frames.append(base_df)
    else:
        for p in sorted(CKPT_DIR.glob("chunk_*.csv")):
            frames.append(pd.read_csv(p, dtype={"source_id": str}))
    for p in sorted(CKPT_V11_DIR.glob("chunk_*.csv")):
        frames.append(pd.read_csv(p, dtype={"source_id": str}))
    master = pd.concat(frames, ignore_index=True)
    master["source_id"] = master["source_id"].str.strip()
    master = master.drop_duplicates(subset=["source_id"], keep="first").sort_values("source_id").reset_index(drop=True)
    master.to_csv(master_csv, index=False)
    _log(f"Merged {len(master)} WDs -> {master_csv}")

    # 4. Run 500-trial cadence-preserving Monte Carlo verification on all STRONG_ECLIPSE_CANDIDATEs.
    strong = master[master["sweep_class"] == "STRONG_ECLIPSE_CANDIDATE"].copy()
    if not strong.empty:
        pm_map = df.set_index("source_id")[["pmra", "pmdec"]].to_dict("index")
        s_items = []
        for idx, (_, sr) in enumerate(strong.iterrows()):
            d_sr = sr.to_dict()
            pm = pm_map.get(int(sr["source_id"]), {"pmra": 0.0, "pmdec": 0.0})
            d_sr["pmra"] = pm["pmra"]
            d_sr["pmdec"] = pm["pmdec"]
            s_items.append((d_sr, int(args.mc_trials), 1000 + idx))
        _log(f"Running {args.mc_trials}-trial Monte Carlo FAP verification on {len(s_items)} strong eclipsers...")
        with ProcessPoolExecutor(max_workers=int(args.cpu_workers)) as mc_pool:
            verified_rows = list(mc_pool.map(_mc_verify_one, s_items))
        vdf = pd.DataFrame(verified_rows).sort_values(["mc_fap", "bls_sde"], ascending=[True, False])
        vdf.to_csv(PROC_DIR / "color8_strong_eclipsers_verified.csv", index=False)
    else:
        vdf = pd.DataFrame()

    summary = {
        "n_total": int(len(master)),
        "sweep_class_counts": {str(k): int(v) for k, v in master["sweep_class"].value_counts().items()},
        "download_errors": int(master["dl_status"].astype(str).str.startswith("err").sum()),
        "ztf_ep_ge_40": int((master["ztf_n_total"] >= 40).sum()),
        "strong_eclipsers_n": int(len(vdf)),
        "strong_mc_fap_lt_0p01": int((vdf["mc_fap"] < 0.01).sum()) if not vdf.empty else 0,
        "runtime_hours_last_session": round((time.time() - t_start) / 3600.0, 2),
    }
    (REP_DIR / "color8_overnight_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    _log(f"=== SWEEP COMPLETE! Summary: {json.dumps(summary)} ===")


if __name__ == "__main__":
    main()
