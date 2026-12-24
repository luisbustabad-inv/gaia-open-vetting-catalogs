"""Overnight resumable 3-engine 1.025-30 d exoplanet & long-period sweep over 48,487 cached WDs.

Zero network downloads required: reuses ``c012_wd_ultrashort_bls_sweep/data/processed/c012_parent_index.csv``
and cached unclipped ZTF DR curves from Colors #8 and #9. Checkpoints atomically every ``--chunk-size``
stars so the run is 100% crash-safe and resumable.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime
from pathlib import Path
from typing import Any

import pandas as pd

SRC_DIR = Path(__file__).resolve().parent
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from wd_exoplanet_math import SAFE_NA_VALUES, analyze_wd_exoplanet_and_long_period, sanitize_json

REPO_ROOT = Path(__file__).resolve().parents[2]
C015_ROOT = Path(__file__).resolve().parents[1]
PARENT_INDEX = REPO_ROOT / "c012_wd_ultrashort_bls_sweep" / "data" / "processed" / "c012_parent_index.csv"
CHUNK_DIR = C015_ROOT / "data" / "raw" / "chunks"
PROC_DIR = C015_ROOT / "data" / "processed"
PROGRESS_LOG = PROC_DIR / "sweep_progress.log"
FULL_CSV = PROC_DIR / "c015_full_48k_exoplanet_metrics.csv"
TOP_CSV = PROC_DIR / "c015_top_exoplanet_and_longp_candidates.csv"
SUMMARY_JSON = PROC_DIR / "phase1_summary.json"


def _init_worker() -> None:
    """Prevent BLAS thread oversubscription inside multiprocessing workers."""
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["NUMEXPR_NUM_THREADS"] = "1"


def _process_one_star(args: tuple[str, str, float, float, float, float, int]) -> dict[str, Any]:
    """Worker analyzing one cached WD ZTF curve across all 3 engines (1.025-30 d)."""
    sid, ztf_path, ra_g, dec_g, pmra, pmdec, n_bls = args
    df_z = None
    if ztf_path:
        p = Path(ztf_path)
        if p.exists() and p.stat().st_size > 20:
            try:
                df_z = pd.read_csv(p, dtype={"oid": str})
            except Exception:
                df_z = None
    m = analyze_wd_exoplanet_and_long_period(
        df_z,
        ra_g,
        dec_g,
        pmra,
        pmdec,
        max_sep_arcsec=2.0,
        n_bls_periods=n_bls,
    )
    m["source_id"] = sid
    return m


def _log(msg: str) -> None:
    """Print timestamped message (flushed) and append to ``sweep_progress.log``."""
    line = f"[{datetime.now().strftime('%Y-%m-%d %H:%M:%S')}] {msg}"
    print(line, flush=True)
    PROC_DIR.mkdir(parents=True, exist_ok=True)
    with PROGRESS_LOG.open("a", encoding="utf-8") as fh:
        fh.write(line + "\n")


def main() -> None:
    """Run all resumable 500-star chunks across ``--workers`` processes and merge results."""
    parser = argparse.ArgumentParser(description="Run Color #15 48,487-WD exoplanet transit sweep.")
    parser.add_argument("--workers", type=int, default=48, help="Number of worker processes.")
    parser.add_argument("--chunk-size", type=int, default=500, help="Stars per resumable checkpoint chunk.")
    parser.add_argument("--n-bls-periods", type=int, default=100_000, help="Dense log-BLS trial periods.")
    args = parser.parse_args()

    CHUNK_DIR.mkdir(parents=True, exist_ok=True)
    PROC_DIR.mkdir(parents=True, exist_ok=True)

    df_idx = pd.read_csv(
        PARENT_INDEX,
        dtype={"source_id": str, "prev_c89_bucket": str, "prev_halo_reason": str, "prev_vsx_name": str, "prev_vsx_type": str, "ztf_csv_path": str},
        keep_default_na=False,
        na_values=SAFE_NA_VALUES,
    )
    n_tot = int(len(df_idx))
    assert n_tot == 48_487, f"Expected 48,487 rows in c012_parent_index, got {n_tot}"
    n_chunks = (n_tot + args.chunk_size - 1) // args.chunk_size

    _log(
        f"Starting Color #15 sweep: N={n_tot} WDs, chunks={n_chunks} (size={args.chunk_size}), "
        f"workers={args.workers}, n_bls_periods={args.n_bls_periods}"
    )

    t_start = time.time()
    stars_computed_this_run = 0
    chunk_paths: list[Path] = []

    with ProcessPoolExecutor(max_workers=args.workers, initializer=_init_worker) as pool:
        for ci in range(n_chunks):
            s = ci * args.chunk_size
            e = min(s + args.chunk_size, n_tot)
            expected = e - s
            cp = CHUNK_DIR / f"chunk_{ci:03d}.csv"
            chunk_paths.append(cp)

            if cp.exists() and cp.stat().st_size > 100:
                try:
                    dc_chk = pd.read_csv(cp, usecols=["source_id"], dtype={"source_id": str})
                    if len(dc_chk) == expected:
                        continue
                except Exception:
                    pass

            sub = df_idx.iloc[s:e]
            jobs = [
                (
                    str(sid),
                    str(zp) if pd.notna(zp) else "",
                    float(ra),
                    float(dec),
                    float(pmra) if pd.notna(pmra) else 0.0,
                    float(pmdec) if pd.notna(pmdec) else 0.0,
                    int(args.n_bls_periods),
                )
                for sid, zp, ra, dec, pmra, pmdec in zip(
                    sub["source_id"],
                    sub["ztf_csv_path"],
                    pd.to_numeric(sub["ra"], errors="coerce"),
                    pd.to_numeric(sub["dec"], errors="coerce"),
                    pd.to_numeric(sub["pmra"], errors="coerce"),
                    pd.to_numeric(sub["pmdec"], errors="coerce"),
                )
            ]
            t_c = time.time()
            res_rows = list(pool.map(_process_one_star, jobs, chunksize=4))
            dc = pd.DataFrame(res_rows)
            tmp = cp.with_suffix(".tmp")
            dc.to_csv(tmp, index=False)
            tmp.replace(cp)

            dt_c = time.time() - t_c
            stars_computed_this_run += expected
            elapsed = time.time() - t_start
            rate = stars_computed_this_run / max(elapsed, 1e-6)
            rem = n_tot - e
            eta_hr = (rem / max(rate, 1e-6)) / 3600.0

            n_exo_hi = int(((pd.to_numeric(dc["exo_snr_lono"], errors="coerce") >= 10.0) & (pd.to_numeric(dc["exo_n_nights"], errors="coerce") >= 2)).sum())
            n_bls_hi = int(((pd.to_numeric(dc["bls_snr_lono"], errors="coerce") >= 10.0) & (pd.to_numeric(dc["bls_n_nights"], errors="coerce") >= 2)).sum())
            n_ls_hi = int((pd.to_numeric(dc["ls_log10_fap"], errors="coerce") <= -6.0).sum())
            _log(
                f"Chunk {ci + 1:02d}/{n_chunks:02d} [{s}:{e}] done in {dt_c:.1f}s | "
                f"rate={rate:.2f} stars/s | ETA={eta_hr:.2f}h | hits(exo/bls/ls)={n_exo_hi}/{n_bls_hi}/{n_ls_hi}"
            )

    _log("All chunks complete! Merging 48,487 rows...")
    parts = [pd.read_csv(cp, dtype={"source_id": str}) for cp in chunk_paths]
    df_m = pd.concat(parts, ignore_index=True)
    assert len(df_m) == n_tot, f"Merged row count mismatch: {len(df_m)} != {n_tot}"
    assert df_m["source_id"].nunique() == n_tot, "Duplicate source_ids found in merged table!"

    meta_cols = [
        "source_id", "origin_color", "ra", "dec", "dist_pc", "phot_g_mean_mag", "bp_rp", "abs_mag_g",
        "ruwe", "prev_c89_bucket", "prev_halo_reason", "prev_vsx_name", "prev_vsx_type", "prev_vsx_period_d",
    ]
    full = df_idx[meta_cols].merge(df_m, on="source_id", how="inner")
    assert len(full) == n_tot, f"Final merge mismatch: {len(full)} != {n_tot}"
    full.to_csv(FULL_CSV, index=False)

    # Extract strong candidates across all 3 engines
    exo_lono = pd.to_numeric(full["exo_snr_lono"], errors="coerce")
    exo_nng = pd.to_numeric(full["exo_n_nights"], errors="coerce").fillna(0)
    bls_lono = pd.to_numeric(full["bls_snr_lono"], errors="coerce")
    bls_nng = pd.to_numeric(full["bls_n_nights"], errors="coerce").fillna(0)
    ls_fap = pd.to_numeric(full["ls_log10_fap"], errors="coerce")
    ls_dual = full["ls_dual_agree"].astype(str).str.lower().isin(["true", "1", "1.0"])
    clean_halo = full["prev_halo_reason"].fillna("").astype(str).str.upper().isin(["", "CLEAN", "NONE"])
    dip5_n = pd.to_numeric(full["n_dip5_nights"], errors="coerce").fillna(0)

    cand_mask = (
        ((exo_lono >= 8.0) & (exo_nng >= 2))
        | ((bls_lono >= 10.0) & (bls_nng >= 2))
        | ((ls_fap <= -6.0) & ls_dual)
        | (dip5_n >= 4)
    )
    top_df = full[cand_mask].copy()
    top_df.to_csv(TOP_CSV, index=False)

    summary = {
        "n_total": n_tot,
        "elapsed_hours": round((time.time() - t_start) / 3600.0, 3),
        "n_bls_periods": int(args.n_bls_periods),
        "workers": int(args.workers),
        "n_dip4_ge2_nights": int((pd.to_numeric(full["n_dip4_nights"], errors="coerce").fillna(0) >= 2).sum()),
        "n_dip5_ge4_nights": int((dip5_n >= 4).sum()),
        "n_exo_lono_ge8_nng2": int(((exo_lono >= 8.0) & (exo_nng >= 2)).sum()),
        "n_exo_lono_ge10_clean": int(((exo_lono >= 10.0) & (exo_nng >= 3) & clean_halo).sum()),
        "n_bls_lono_ge10_nng2": int(((bls_lono >= 10.0) & (bls_nng >= 2)).sum()),
        "n_bls_lono_ge10_clean": int(((bls_lono >= 10.0) & (bls_nng >= 3) & clean_halo).sum()),
        "n_ls_fap_le_m6_dual": int(((ls_fap <= -6.0) & ls_dual).sum()),
        "n_ls_fap_le_m6_dual_clean": int(((ls_fap <= -6.0) & ls_dual & clean_halo).sum()),
        "n_top_candidates_exported": int(len(top_df)),
    }
    SUMMARY_JSON.write_text(json.dumps(sanitize_json(summary), indent=2, allow_nan=False) + "\n", encoding="utf-8")
    _log(f"Color #15 sweep COMPLETE! Summary: {summary}")


if __name__ == "__main__":
    main()
