"""Step 2 (Color #10): 12-thread unclipped ZTF DR sweep & blind DESI DR1 benchmark.

Downloads unclipped dual-band ZTF DR light curves from the SNAD API
(``https://db.ztf.snad.space/api/v3/data/latest/circle/full/json``, radius ``2.0"`` at
epoch-propagated J2021.0 RA/Dec) with atomic per-star caching, 6 exponential-backoff retries,
and up to 2 automatic cleanup passes to target ``0`` download errors.

Applies all six ZTF DR anti-artifact gates, classifies every source both blindly
(``classify_blind_phot_astro``, ZERO DESI/VSX leakage) and with DESI DR1/VSX truth
(``classify_color10_final``), and computes the blind spectroscopic confusion matrix against
all unambiguous DESI DR1 spectra (``zwarn == 0``).

Outputs:
- ``c010_gaia_agn_interlopers/data/processed/color10_master.csv``
- ``c010_gaia_agn_interlopers/data/processed/color10_exotic_and_interesting.csv``
- ``c010_gaia_agn_interlopers/reports/color10_phase2_summary.json``

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
from pathlib import Path
import sys
import threading
import time
from typing import Any

import numpy as np
import pandas as pd
import requests

C10_DIR = Path(__file__).resolve().parents[1]
REPO_ROOT = C10_DIR.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from c010_gaia_agn_interlopers.src.agn_interloper_math import (
    ALL_BUCKETS,
    BUCKET_AMBIGUOUS_INSUFF,
    BUCKET_BLENDED_CROWDED,
    BUCKET_GALACTIC_EXOTIC_CV,
    BUCKET_GALACTIC_FIELD_STAR,
    BUCKET_GENUINE_AGN_NOISE,
    GAIA_DR3_EPOCH_MJD,
    ZTF_MEAN_EPOCH_MJD,
    analyze_agn_ztf_lightcurve,
    classify_blind_phot_astro,
    classify_color10_final,
    propagate_ra_dec,
)

RAW_DIR = C10_DIR / "data" / "raw"
PROC_DIR = C10_DIR / "data" / "processed"
REP_DIR = C10_DIR / "reports"
ZTF_CACHE_DIR = RAW_DIR / "ztf_cache"
SNAD_URL = "https://db.ztf.snad.space/api/v3/data/latest/circle/full/json"

_TLS = threading.local()


def _get_session() -> requests.Session:
    """Return a thread-local persistent ``requests.Session`` for SNAD HTTP keep-alive."""
    sess = getattr(_TLS, "session", None)
    if sess is None:
        sess = requests.Session()
        _TLS.session = sess
    return sess


def _snad_json_to_df(payload: Any) -> pd.DataFrame:
    """Parse a SNAD ZTF DR circle-query JSON payload into a standard ZTF DataFrame."""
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
        ra_m = coord.get("ra")
        dec_m = coord.get("dec")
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
    """Download and atomically cache one star's unclipped SNAD ZTF DR JSON response."""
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
    """Download SNAD ZTF DR JSON payloads in parallel with up to 2 automatic retry passes."""
    ZTF_CACHE_DIR.mkdir(parents=True, exist_ok=True)
    todo = [
        (
            int(r["source_id"]),
            float(r["ra"]),
            float(r["dec"]),
            float(r["pmra"]) if pd.notna(r["pmra"]) else 0.0,
            float(r["pmdec"]) if pd.notna(r["pmdec"]) else 0.0,
        )
        for _, r in df.iterrows()
    ]
    counts: dict[str, int] = {"OK": 0, "EMPTY": 0, "CACHED": 0, "ERROR": 0}
    t0 = time.time()

    for pass_num in range(1, 4):
        if not todo:
            break
        failed: list[tuple[int, float, float, float, float]] = []
        done = 0
        workers = max_workers if pass_num == 1 else max(4, max_workers // 2)
        with ThreadPoolExecutor(max_workers=workers) as ex:
            futs = {
                ex.submit(_download_one_ztf, sid, ra, dec, pmra, pmdec, force=(force and pass_num == 1)): (sid, ra, dec, pmra, pmdec)
                for sid, ra, dec, pmra, pmdec in todo
            }
            for fut in as_completed(futs):
                sid, status = fut.result()
                done += 1
                if status.startswith("ERROR:"):
                    failed.append(futs[fut])
                    if pass_num == 3:
                        counts["ERROR"] += 1
                else:
                    counts[status] = counts.get(status, 0) + 1
                if done % 250 == 0 or done == len(todo):
                    el = time.time() - t0
                    print(
                        f"  [ZTF pass {pass_num}] {done}/{len(todo)} ({el:.0f}s) | "
                        f"OK={counts['OK']} EMPTY={counts['EMPTY']} CACHED={counts['CACHED']} "
                        f"pending_retry={len(failed)}",
                        flush=True,
                    )
        todo = failed
        if todo and pass_num < 3:
            print(f"  Retrying {len(todo)} transient SNAD failures after 10s...", flush=True)
            time.sleep(10)

    return counts


def _wilson_ci_95(k: int, n: int) -> list[float] | None:
    """Compute exact Wilson score 95% confidence interval for proportion k/n."""
    if n <= 0:
        return None
    z = 1.959963984540054
    ph = k / n
    denom = 1.0 + (z * z) / n
    center = (ph + (z * z) / (2.0 * n)) / denom
    half = (z * np.sqrt((ph * (1.0 - ph) + (z * z) / (4.0 * n)) / n)) / denom
    return [round(float(max(0.0, center - half)), 4), round(float(min(1.0, center + half)), 4)]


def compute_blind_desi_benchmark(master: pd.DataFrame) -> dict[str, Any]:
    """Compute blind photometric+astrometric confusion matrix against DESI DR1 ``zwarn == 0``.

    Excludes zero-redshift ``GALAXY`` mislabels (``z <= 0.005``) from the extragalactic truth set.
    Explicitly reports abstentions (``BLENDED``, ``AMBIGUOUS``), binary coverage, and Wilson 95% CIs.
    """
    zwarn_num = pd.to_numeric(master.get("desi_zwarn"), errors="coerce")
    desi_z = pd.to_numeric(master.get("desi_z"), errors="coerce")
    spec = master.get("desi_spectype", pd.Series("", index=master.index)).fillna("").astype(str).str.upper()
    valid = (zwarn_num == 0) & spec.isin(["STAR", "QSO", "GALAXY"]) & ~((spec == "GALAXY") & (desi_z <= 0.005))
    sub = master.loc[valid].copy()
    if sub.empty:
        return {"n_desi_eval": 0}

    sub["true_grp"] = np.where(sub["desi_spectype"].str.upper() == "STAR", "STAR", "EXTRAGAL")
    sub["pred_grp"] = sub["blind_bucket"].map(
        {
            BUCKET_GALACTIC_EXOTIC_CV: "STAR",
            BUCKET_GALACTIC_FIELD_STAR: "STAR",
            BUCKET_GENUINE_AGN_NOISE: "EXTRAGAL",
            BUCKET_BLENDED_CROWDED: "BLENDED",
            BUCKET_AMBIGUOUS_INSUFF: "AMBIGUOUS",
        }
    )

    cm = pd.crosstab(sub["true_grp"], sub["pred_grp"]).to_dict()
    decided = sub[sub["pred_grp"].isin(["STAR", "EXTRAGAL"])]
    tp_star = int(((decided["true_grp"] == "STAR") & (decided["pred_grp"] == "STAR")).sum())
    fp_star = int(((decided["true_grp"] == "EXTRAGAL") & (decided["pred_grp"] == "STAR")).sum())
    tn_ext = int(((decided["true_grp"] == "EXTRAGAL") & (decided["pred_grp"] == "EXTRAGAL")).sum())
    fn_ext = int(((decided["true_grp"] == "STAR") & (decided["pred_grp"] == "EXTRAGAL")).sum())
    n_dec = len(decided)
    n_blended = int((sub["pred_grp"] == "BLENDED").sum())
    n_ambig = int((sub["pred_grp"] == "AMBIGUOUS").sum())
    n_true_star = int((sub["true_grp"] == "STAR").sum())

    star_prec = tp_star / (tp_star + fp_star) if (tp_star + fp_star) > 0 else float("nan")
    star_rec = tp_star / (tp_star + fn_ext) if (tp_star + fn_ext) > 0 else float("nan")
    star_rec_all = tp_star / n_true_star if n_true_star > 0 else float("nan")
    ext_prec = tn_ext / (tn_ext + fn_ext) if (tn_ext + fn_ext) > 0 else float("nan")
    ext_rec = tn_ext / (tn_ext + fp_star) if (tn_ext + fp_star) > 0 else float("nan")
    acc = (tp_star + tn_ext) / n_dec if n_dec > 0 else float("nan")
    coverage = n_dec / len(sub) if len(sub) > 0 else float("nan")

    qso_hi_ruwe = int(
        ((sub["desi_spectype"].str.upper() == "QSO") & (pd.to_numeric(sub["ruwe"], errors="coerce") >= 1.4)).sum()
    )
    return {
        "n_desi_eval": int(len(sub)),
        "n_desi_star": n_true_star,
        "n_desi_extragal": int((sub["true_grp"] == "EXTRAGAL").sum()),
        "n_decided_binary": int(n_dec),
        "n_abstained_blended": n_blended,
        "n_abstained_ambiguous": n_ambig,
        "binary_coverage_frac": round(float(coverage), 4) if np.isfinite(coverage) else None,
        "confusion_matrix_by_pred": cm,
        "tp_star": tp_star,
        "fp_star": fp_star,
        "tn_extragal": tn_ext,
        "fn_star_missed": fn_ext,
        "accuracy_decided": round(float(acc), 4) if np.isfinite(acc) else None,
        "accuracy_decided_wilson95": _wilson_ci_95(tp_star + tn_ext, n_dec),
        "star_precision_decided": round(float(star_prec), 4) if np.isfinite(star_prec) else None,
        "star_precision_decided_wilson95": _wilson_ci_95(tp_star, tp_star + fp_star),
        "star_recall_decided": round(float(star_rec), 4) if np.isfinite(star_rec) else None,
        "star_recall_incl_abstentions": round(float(star_rec_all), 4) if np.isfinite(star_rec_all) else None,
        "extragal_precision_decided": round(float(ext_prec), 4) if np.isfinite(ext_prec) else None,
        "extragal_recall_decided": round(float(ext_rec), 4) if np.isfinite(ext_rec) else None,
        "n_desi_qso_high_ruwe_ge_1p4": qso_hi_ruwe,
    }


def main() -> None:
    """Run the 12-thread ZTF DR sweep, 5-bucket classification, and blind DESI DR1 benchmark."""
    parser = argparse.ArgumentParser(description="Color #10 Phase 2 unclipped ZTF DR sweep.")
    parser.add_argument("--workers", type=int, default=12, help="Parallel SNAD download threads.")
    parser.add_argument("--force-download", action="store_true", help="Re-download cached ZTF JSONs.")
    parser.add_argument("--reclassify-only", action="store_true", help="Reuse ZTF metrics from color10_master.csv and reclassify.")
    args = parser.parse_args()

    REP_DIR.mkdir(parents=True, exist_ok=True)
    p1_path = PROC_DIR / "color10_phase1_catalog.csv"
    master_path = PROC_DIR / "color10_master.csv"
    summary_path = REP_DIR / "color10_phase2_summary.json"
    df = pd.read_csv(
        p1_path,
        dtype={"source_id": str, "desi_targetid": str, "ls_id": str},
        keep_default_na=False,
        na_values=["", "null", "NULL", "nan", "NaN"],
        low_memory=False,
    )
    print(f"[Phase 2] Loaded {len(df)} targets from {p1_path.name}", flush=True)

    if args.reclassify_only and master_path.exists():
        prev_master = pd.read_csv(
            master_path,
            dtype={"source_id": str, "desi_targetid": str, "ls_id": str},
            keep_default_na=False,
            na_values=["", "null", "NULL", "nan", "NaN"],
            low_memory=False,
        )
        prev_sum = json.loads(summary_path.read_text(encoding="utf-8")) if summary_path.exists() else {}
        dl_counts = prev_sum.get("snad_download_counts", {"OK": 0, "EMPTY": 0, "CACHED": 0, "ERROR": 0})
        ztf_cols = [
            c
            for c in prev_master.columns
            if c not in df.columns and c not in ("blind_bucket", "final_bucket", "decision_reason", "post_audit_note")
        ]
        lc_df = prev_master[["source_id"] + ztf_cols].drop_duplicates(subset=["source_id"]).copy()
        print(f"[Phase 2] Reclassify-only mode: reused ZTF metrics for {len(lc_df)} rows", flush=True)
    else:
        dl_counts = download_all_ztf(df, max_workers=args.workers, force=args.force_download)
        print(f"[Phase 2] SNAD download counts: {dl_counts}", flush=True)

        print("[Phase 2] Running 6-trap ZTF time-domain analysis & 5-bucket vetting...", flush=True)
        lc_rows: list[dict[str, Any]] = []
        t0 = time.time()
        for i, r in df.iterrows():
            sid = int(r["source_id"])
            cpath = ZTF_CACHE_DIR / f"{sid}.json"
            if cpath.exists():
                try:
                    payload = json.loads(cpath.read_text(encoding="utf-8"))
                    df_ztf = _snad_json_to_df(payload)
                except Exception:
                    df_ztf = pd.DataFrame()
            else:
                df_ztf = pd.DataFrame()

            metrics = analyze_agn_ztf_lightcurve(
                df_ztf,
                float(r["ra"]),
                float(r["dec"]),
                float(r["pmra"]) if pd.notna(r["pmra"]) else 0.0,
                float(r["pmdec"]) if pd.notna(r["pmdec"]) else 0.0,
            )
            metrics["source_id"] = sid
            lc_rows.append(metrics)
            if (i + 1) % 500 == 0 or (i + 1) == len(df):
                print(f"  [analyze] {i + 1}/{len(df)} ({time.time() - t0:.1f}s)", flush=True)

        lc_df = pd.DataFrame(lc_rows)

    df["source_id"] = df["source_id"].astype(str).str.strip().astype("int64")
    lc_df["source_id"] = lc_df["source_id"].astype(str).str.strip().astype("int64")
    master = df.merge(lc_df, on="source_id", how="left")
    for id_c in ("desi_targetid", "ls_id"):
        if id_c in master.columns:
            master[id_c] = master[id_c].fillna("").astype(str).str.strip()
            bad = [v for v in master[id_c].tolist() if v and not v.isdigit()]
            assert not bad, f"Non-integer IDs in {id_c}: {bad[:5]}"

    blind_list: list[str] = []
    final_list: list[str] = []
    reason_list: list[str] = []
    note_list: list[str] = []
    for _, row in master.iterrows():
        rd = row.to_dict()
        blind_list.append(classify_blind_phot_astro(rd))
        fb, fr = classify_color10_final(rd)
        final_list.append(fb)
        reason_list.append(fr)
        if str(row["source_id"]) == "2534988314843345536":
            note_list.append(
                "Gaia vari=AGN, DSC=whitedwarf, QSOC z=5.4493; DESI DR1 QSO z=1.569365 (ZWARN=0, sep=0.131 arcsec, "
                "targetid=39627791091638583); requires spectrum inspection to distinguish featureless 141 pc DC WD misfit "
                "vs 0.131 arcsec chance background QSO alignment"
            )
        else:
            note_list.append("")

    master["blind_bucket"] = blind_list
    master["final_bucket"] = final_list
    master["decision_reason"] = reason_list
    master["post_audit_note"] = note_list

    # Assert exact DESI targetid round-trip integrity.
    chk = master[master["source_id"] == 2534988314843345536]
    assert len(chk) == 1 and chk.iloc[0]["desi_targetid"] == "39627791091638583"

    master.to_csv(master_path, index=False)

    # Interesting subset: Bucket 1 exotic/CV interlopers + high-RUWE confirmed QSOs (lens/dual-AGN candidates)
    hi_ruwe_qso = (
        (master["final_bucket"] == BUCKET_GENUINE_AGN_NOISE)
        & (pd.to_numeric(master["ruwe"], errors="coerce") >= 1.4)
        & (master["halo_reason"] == "CLEAN")
    )
    exotic_sub = master[
        (master["final_bucket"] == BUCKET_GALACTIC_EXOTIC_CV) | hi_ruwe_qso
    ].copy()
    exotic_sub.to_csv(PROC_DIR / "color10_exotic_and_interesting.csv", index=False)

    bench = compute_blind_desi_benchmark(master)
    bucket_counts = {b: int((master["final_bucket"] == b).sum()) for b in ALL_BUCKETS}
    summary = {
        "n_total": int(len(master)),
        "snad_download_counts": dl_counts,
        "n_ztf_ge_30": int((master["n_ztf_tot"] >= 30).sum()),
        "ztf_class_counts": master["ztf_class"].value_counts().to_dict(),
        "final_bucket_counts": bucket_counts,
        "decision_reason_counts": master["decision_reason"].value_counts().to_dict(),
        "blind_desi_benchmark": bench,
        "n_exotic_galactic_bucket1": bucket_counts[BUCKET_GALACTIC_EXOTIC_CV],
        "n_high_ruwe_clean_agn_candidates": int(hi_ruwe_qso.sum()),
        "n_vsx_absent_exotic_galactic": int(
            ((master["final_bucket"] == BUCKET_GALACTIC_EXOTIC_CV) & (master["vsx_provenance"] != "VSX_INDEP")).sum()
        ),
    }
    (REP_DIR / "color10_phase2_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print("\n=== Color #10 Phase 2 Summary ===", flush=True)
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
