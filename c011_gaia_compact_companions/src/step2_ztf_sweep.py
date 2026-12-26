"""Step 2 (Color #11): 12-thread unclipped ZTF DR sweep & multi-core ellipsoidal vetting.

Downloads unclipped dual-band ZTF DR light curves from the SNAD API with atomic caching
and automatic retries (targeting ``0`` download errors), then analyzes all light curves in
parallel using ``ProcessPoolExecutor`` across all available CPU cores (up to 8 workers).
Computes a blind confusion matrix against independent AAVSO VSX ground truth
(``ELL`` vs ``EW/EA/EB`` vs ``PULSATOR`` vs ``ROTATOR``).

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import os

for _env_k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_env_k, "1")

import argparse
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
import ctypes
import json
from pathlib import Path
import sys
import threading
import time
from typing import Any

import numpy as np
import pandas as pd
import requests

C11_DIR = Path(__file__).resolve().parents[1]
REPO_ROOT = C11_DIR.parent
for _p in (REPO_ROOT, C11_DIR):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

try:
    from c011_gaia_compact_companions.src.compact_comp_math import (
        ALL_BUCKETS,
        BUCKET_ECLIPSING_EW_EA,
        BUCKET_FP_FLAT_BLEND,
        BUCKET_INSUFF_UNRESOLVED,
        BUCKET_PULSATOR_ROTATOR,
        BUCKET_STRONG_COMPACT,
        GAIA_DR3_EPOCH_MJD,
        ZTF_MEAN_EPOCH_MJD,
        analyze_compact_ztf_lightcurve,
        classify_c011_blind,
        classify_c011_bucket,
        propagate_ra_dec,
    )
except ImportError:
    from src.compact_comp_math import (
        ALL_BUCKETS,
        BUCKET_ECLIPSING_EW_EA,
        BUCKET_FP_FLAT_BLEND,
        BUCKET_INSUFF_UNRESOLVED,
        BUCKET_PULSATOR_ROTATOR,
        BUCKET_STRONG_COMPACT,
        GAIA_DR3_EPOCH_MJD,
        ZTF_MEAN_EPOCH_MJD,
        analyze_compact_ztf_lightcurve,
        classify_c011_blind,
        classify_c011_bucket,
        propagate_ra_dec,
    )

RAW_DIR = C11_DIR / "data" / "raw"
PROC_DIR = C11_DIR / "data" / "processed"
REP_DIR = C11_DIR / "reports"
ZTF_CACHE_DIR = RAW_DIR / "ztf_cache"
SNAD_URL = "https://db.ztf.snad.space/api/v3/data/latest/circle/full/json"
_TLS = threading.local()


def _get_session() -> requests.Session:
    """Return a thread-local persistent ``requests.Session``."""
    sess = getattr(_TLS, "session", None)
    if sess is None:
        sess = requests.Session()
        _TLS.session = sess
    return sess


def _snad_json_to_df(payload: Any) -> pd.DataFrame:
    """Convert a SNAD ZTF DR circle-query JSON dict into a flat DataFrame."""
    if not isinstance(payload, dict) or len(payload) == 0:
        return pd.DataFrame()
    rows: list[dict[str, Any]] = []
    for oid_str, entry in payload.items():
        if not isinstance(entry, dict):
            continue
        meta = entry.get("meta") or {}
        lc = entry.get("lc") or []
        fc = str(meta.get("filter", "")).strip()
        coord = meta.get("coord") or {}
        ra_m, dec_m = coord.get("ra"), coord.get("dec")
        try:
            oid_val = int(oid_str)
        except (TypeError, ValueError):
            oid_val = -1
        for pt in lc:
            if not isinstance(pt, dict):
                continue
            rows.append(
                {
                    "mjd": pt.get("mjd"),
                    "mag": pt.get("mag"),
                    "magerr": pt.get("magerr"),
                    "catflags": pt.get("catflags", 0),
                    "filtercode": fc,
                    "oid": oid_val,
                    "ra": ra_m,
                    "dec": dec_m,
                }
            )
    return pd.DataFrame(rows) if rows else pd.DataFrame()


def _download_one_ztf(
    sid: int,
    ra_g: float,
    dec_g: float,
    pmra: float,
    pmdec: float,
    force: bool = False,
    retries: int = 6,
) -> tuple[int, str]:
    """Download and atomically cache one star's unclipped SNAD ZTF DR JSON payload."""
    cpath = ZTF_CACHE_DIR / f"{sid}.json"
    if cpath.exists() and not force:
        return sid, "CACHED"
    ra_q, dec_q = propagate_ra_dec(ra_g, dec_g, pmra, pmdec, GAIA_DR3_EPOCH_MJD, ZTF_MEAN_EPOCH_MJD)
    params = {"ra": f"{ra_q:.6f}", "dec": f"{dec_q:.6f}", "radius_arcsec": "2.0"}
    sess = _get_session()
    last_err = ""
    for attempt in range(1, retries + 1):
        try:
            resp = sess.get(SNAD_URL, params=params, timeout=30)
            if resp.status_code == 200:
                txt = resp.text.strip()
                payload = json.loads(txt) if txt else {}
                tmp = cpath.with_suffix(".tmp")
                tmp.write_text(json.dumps(payload), encoding="utf-8")
                tmp.replace(cpath)
                return sid, "OK" if payload else "EMPTY"
            if resp.status_code == 404:
                tmp = cpath.with_suffix(".tmp")
                tmp.write_text("{}", encoding="utf-8")
                tmp.replace(cpath)
                return sid, "EMPTY"
            last_err = f"HTTP {resp.status_code}"
        except Exception as exc:
            last_err = f"{type(exc).__name__}: {exc}"
        time.sleep(min(20.0, 1.5 * (2 ** (attempt - 1))))
    return sid, f"ERROR:{last_err}"


def download_all_ztf(df: pd.DataFrame, max_workers: int = 12, force: bool = False) -> dict[str, int]:
    """Download all SNAD ZTF DR JSON payloads with up to 2 automatic cleanup passes."""
    ZTF_CACHE_DIR.mkdir(parents=True, exist_ok=True)
    todo = [
        (
            int(sid),
            float(ra_v),
            float(dec_v),
            float(pmra_v) if pd.notna(pmra_v) else 0.0,
            float(pmdec_v) if pd.notna(pmdec_v) else 0.0,
        )
        for sid, ra_v, dec_v, pmra_v, pmdec_v in zip(
            df["source_id"].tolist(),
            df["ra"].tolist(),
            df["dec"].tolist(),
            df["pmra"].tolist(),
            df["pmdec"].tolist(),
        )
    ]
    counts: dict[str, int] = {"OK": 0, "EMPTY": 0, "CACHED": 0, "ERROR": 0}
    t0 = time.time()
    for pnum in range(1, 4):
        if not todo:
            break
        failed: list[tuple[int, float, float, float, float]] = []
        done = 0
        workers = max_workers if pnum == 1 else max(4, max_workers // 2)
        with ThreadPoolExecutor(max_workers=workers) as ex:
            futs = {ex.submit(_download_one_ztf, *it, force=(force and pnum == 1)): it for it in todo}
            for fut in as_completed(futs):
                _, st = fut.result()
                done += 1
                if st.startswith("ERROR:"):
                    failed.append(futs[fut])
                    if pnum == 3:
                        counts["ERROR"] += 1
                else:
                    counts[st] = counts.get(st, 0) + 1
                if done % 300 == 0 or done == len(todo):
                    print(
                        f"  [ZTF pass {pnum}] {done}/{len(todo)} ({time.time()-t0:.0f}s) | "
                        f"OK={counts['OK']} EMPTY={counts['EMPTY']} CACHED={counts['CACHED']} pending={len(failed)}",
                        flush=True,
                    )
        todo = failed
        if todo and pnum < 3:
            time.sleep(10)
    return counts


def _analyze_worker(task: tuple[int, float, float, float, float, float]) -> dict[str, Any]:
    """Worker function analyzing one cached SNAD JSON light curve in a separate process."""
    sid, ra_g, dec_g, p_vcc, pmra, pmdec = task
    cpath = ZTF_CACHE_DIR / f"{sid}.json"
    df_ztf = pd.DataFrame()
    if cpath.exists():
        try:
            payload = json.loads(cpath.read_text(encoding="utf-8"))
            df_ztf = _snad_json_to_df(payload)
        except Exception:
            df_ztf = pd.DataFrame()
    res = analyze_compact_ztf_lightcurve(df_ztf, ra_g, dec_g, p_vcc, pmra=pmra, pmdec=pmdec)
    res["source_id"] = sid
    return res


def compute_blind_vsx_benchmark(master: pd.DataFrame) -> dict[str, Any]:
    """Compute blind ZTF morphological classification matrix vs. independent AAVSO VSX classes."""
    sub = master[
        (master["vsx_provenance"] == "VSX_INDEP")
        & (master["vsx_class_group"].isin(["VSX_INDEP_ELL", "VSX_INDEP_EW_EA_EB", "VSX_INDEP_PULSATOR", "VSX_INDEP_ROTATOR"]))
        & (master["ztf_morph_class"] != "INSUFFICIENT_ZTF")
    ].copy()
    if sub.empty:
        return {"n_eval": 0}
    cm = pd.crosstab(sub["vsx_class_group"], sub["blind_bucket"]).to_dict()
    contam = sub[sub["vsx_class_group"].isin(["VSX_INDEP_EW_EA_EB", "VSX_INDEP_PULSATOR", "VSX_INDEP_ROTATOR"])]
    n_contam = int(len(contam))
    n_contam_caught = int((contam["blind_bucket"] != BUCKET_STRONG_COMPACT).sum())
    n_ell = int((sub["vsx_class_group"] == "VSX_INDEP_ELL").sum())
    n_ell_kept = int(((sub["vsx_class_group"] == "VSX_INDEP_ELL") & (sub["blind_bucket"] == BUCKET_STRONG_COMPACT)).sum())
    return {
        "n_eval": int(len(sub)),
        "n_vsx_ell": n_ell,
        "n_vsx_ell_kept_strong": n_ell_kept,
        "n_contaminants_eval": n_contam,
        "n_contaminants_rejected_from_strong": n_contam_caught,
        "contaminant_rejection_pct": round(100.0 * n_contam_caught / n_contam, 2) if n_contam > 0 else None,
        "confusion_matrix_by_pred": cm,
    }


def _sanitize_for_json(obj: Any) -> Any:
    """Recursively convert non-finite floats to ``None`` for strict RFC-8259 JSON."""
    if isinstance(obj, dict):
        return {str(k): _sanitize_for_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_sanitize_for_json(v) for v in obj]
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, (np.integer, int)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        import math as _m

        fv = float(obj)
        return fv if _m.isfinite(fv) else None
    return obj


def _set_below_normal_priority() -> None:
    """Lower process priority to ``IDLE_PRIORITY_CLASS`` on Windows so the desktop stays responsive."""
    if os.name == "nt":
        try:
            ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x00000040)
        except Exception:
            pass


def main() -> None:
    """Execute Color #11 Phase 2 ZTF DR sweep, parallel analysis, and blind VSX benchmark."""
    _set_below_normal_priority()
    parser = argparse.ArgumentParser(description="Color #11 Phase 2 ZTF DR sweep.")
    parser.add_argument("--workers", type=int, default=12, help="Download threads.")
    parser.add_argument("--cpu-workers", type=int, default=min(8, os.cpu_count() or 4), help="Analysis processes.")
    args = parser.parse_args()

    REP_DIR.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(PROC_DIR / "c011_phase1_catalog.csv", dtype={"source_id": "int64"}, low_memory=False)
    print(f"[Phase 2] Loaded {len(df)} ZTF-visible vari_compact_companion stars", flush=True)

    dl_counts = download_all_ztf(df, max_workers=args.workers)
    print(f"[Phase 2] SNAD download counts: {dl_counts}", flush=True)

    tasks = [
        (
            int(sid),
            float(ra_v),
            float(dec_v),
            float(pv) if pd.notna(pv) else float("nan"),
            float(pmra_v) if pd.notna(pmra_v) else 0.0,
            float(pmdec_v) if pd.notna(pmdec_v) else 0.0,
        )
        for sid, ra_v, dec_v, pv, pmra_v, pmdec_v in zip(
            df["source_id"].tolist(),
            df["ra"].tolist(),
            df["dec"].tolist(),
            df["p_gaia_vcc_d"].tolist(),
            df["pmra"].tolist(),
            df["pmdec"].tolist(),
        )
    ]
    print(f"[Phase 2] Analyzing {len(tasks)} light curves across {args.cpu_workers} CPU workers...", flush=True)
    t0 = time.time()
    lc_rows: list[dict[str, Any]] = []
    with ProcessPoolExecutor(max_workers=args.cpu_workers, initializer=_set_below_normal_priority) as ex:
        for i, res in enumerate(ex.map(_analyze_worker, tasks, chunksize=25), 1):
            lc_rows.append(res)
            if i % 500 == 0 or i == len(tasks):
                print(f"  [analyze] {i}/{len(tasks)} ({time.time() - t0:.1f}s)", flush=True)

    lc_df = pd.DataFrame(lc_rows)
    df["source_id"] = df["source_id"].astype("int64")
    lc_df["source_id"] = lc_df["source_id"].astype("int64")
    master = df.merge(lc_df, on="source_id", how="left")

    blind_list, final_list, reason_list = [], [], []
    for rd in master.to_dict(orient="records"):
        blind_list.append(classify_c011_blind(rd))
        fb, fr = classify_c011_bucket(rd)
        final_list.append(fb)
        reason_list.append(fr)
    master["blind_bucket"] = blind_list
    master["final_bucket"] = final_list
    master["decision_reason"] = reason_list

    # Post-blind external RV benchmark: Nagarajan et al. (2023, arXiv:2304.07324v3) 14 VCC targets.
    # Strictly post-blind: never alters blind_bucket or final_bucket.
    n23_path = RAW_DIR / "nagarajan2023_rv_14.csv"
    n23_summary: dict[str, Any] = {"n_catalog": 0, "n_matched": 0, "bucket_counts": {}, "survivor_source_ids": []}
    if n23_path.exists():
        n23_df = pd.read_csv(n23_path, dtype={"source_id": str})
        n23_df["source_id_int"] = pd.Series([int(str(s).strip()) for s in n23_df["source_id"]], dtype="int64")
        n23_map = n23_df.set_index("source_id_int")
        master["nagarajan23_match"] = master["source_id"].isin(n23_map.index)
        master["n23_period_d"] = master["source_id"].map(n23_map["n23_period_d"])
        master["n23_qmin"] = master["source_id"].map(n23_map["n23_qmin"])
        master["n23_k_kms_note"] = master["source_id"].map(n23_map["n23_k_kms_note"]).fillna("")
        master["nagarajan23_verdict"] = master["source_id"].map(n23_map["n23_verdict"]).fillna("")
        n23_sub = master[master["nagarajan23_match"]]
        n23_surv = n23_sub[n23_sub["final_bucket"] == BUCKET_STRONG_COMPACT]["source_id"].astype(str).tolist()
        n23_summary = {
            "n_catalog": int(len(n23_df)),
            "n_matched": int(len(n23_sub)),
            "n_diverted_from_strong": int(len(n23_sub) - len(n23_surv)),
            "bucket_counts": {str(k): int(v) for k, v in n23_sub["final_bucket"].value_counts().items()},
            "survivor_source_ids": n23_surv,
        }
    else:
        master["nagarajan23_match"] = False
        master["n23_period_d"] = np.nan
        master["n23_qmin"] = np.nan
        master["n23_k_kms_note"] = ""
        master["nagarajan23_verdict"] = ""

    master.to_csv(PROC_DIR / "c011_master.csv", index=False)

    strong = master[master["final_bucket"] == BUCKET_STRONG_COMPACT].copy()
    strong = strong.sort_values(["mratio_min", "r2_harm"], ascending=[False, False]).reset_index(drop=True)
    strong.to_csv(PROC_DIR / "c011_strong_compact_candidates.csv", index=False)

    bench = compute_blind_vsx_benchmark(master)
    bcounts = {b: int((master["final_bucket"] == b).sum()) for b in ALL_BUCKETS}
    n_ew_blind_ell = int(
        bench.get("confusion_matrix_by_pred", {})
        .get(BUCKET_STRONG_COMPACT, {})
        .get("VSX_INDEP_EW_EA_EB", 0)
    )
    summary = {
        "n_total": int(len(master)),
        "snad_download_counts": dl_counts,
        "n_ztf_ge_30": int((master["n_ztf_tot"] >= 30).sum()),
        "ztf_morph_class_counts": master["ztf_morph_class"].value_counts().to_dict(),
        "final_bucket_counts": bcounts,
        "decision_reason_counts": master["decision_reason"].value_counts().to_dict(),
        "blind_vsx_benchmark": bench,
        "n_ew_passing_blind_ell": n_ew_blind_ell,
        "n_strong_mratio_ge_0p5": int((pd.to_numeric(strong["mratio_min"], errors="coerce") >= 0.5).sum()),
        "n_strong_with_rvs": int(pd.to_numeric(strong["rv_amplitude_robust"], errors="coerce").notna().sum()),
        "n_strong_not_in_vsx": int((strong["vsx_provenance"] == "NOT_IN_VSX").sum()),
        "n_strong_vsx_gaia_auto": int((strong["vsx_provenance"] == "VSX_GAIA_AUTO").sum()),
        "n_strong_vsx_absent": int((strong["vsx_provenance"] != "VSX_INDEP").sum()),
        "nagarajan23_benchmark": n23_summary,
    }
    (REP_DIR / "c011_phase2_summary.json").write_text(
        json.dumps(_sanitize_for_json(summary), indent=2, allow_nan=False), encoding="utf-8"
    )
    print("\n=== Color #11 Phase 2 Summary ===", flush=True)
    print(json.dumps(_sanitize_for_json(summary), indent=2, allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
