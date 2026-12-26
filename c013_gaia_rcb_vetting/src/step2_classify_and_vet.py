"""Phase 2: Calibrated 5-bucket classification and blind physics benchmark for Color #13 (RCB).

Loads ``data/processed/c013_phase1_raw_merged.csv`` with ``keep_default_na=False`` so AAVSO VSX
fast classical nova labels (``"NA"``) are preserved intact instead of silently becoming ``NaN``.
Computes an honest blind physics-only benchmark against independent VSX classifications (strictly
excluding ``VSX_GAIA_AUTO`` auto-copies from ground truth) and audits all 11 auto-copied rows.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

import pandas as pd

from rcb_vetting_math import (
    BUCKET_CANDIDATE_DUSTY_SPECTRA,
    BUCKET_CONFIRMED_STRONG_RCB,
    BUCKET_DUSTFREE_BLENDED_ARTIFACT,
    BUCKET_PERIODIC_LPV_MIRA,
    BUCKET_TRANSIENT_SN_NOVA_YSO,
    classify_final_rcb_bucket,
    sanitize_json,
)

C013_ROOT = Path(__file__).resolve().parents[1]
MERGED_CSV = C013_ROOT / "data" / "processed" / "c013_phase1_raw_merged.csv"
MASTER_CSV = C013_ROOT / "data" / "processed" / "color13_rcb_master.csv"
SUMMARY_JSON = C013_ROOT / "reports" / "c013_phase2_summary.json"

SAFE_NA_VALUES = ["", "null", "NULL", "nan", "NaN"]


def _is_true_bool(val: Any) -> bool:
    """Parse boolean CSV cells safely without pandas FutureWarnings."""
    return str(val).strip().lower() in ("true", "1", "1.0")


def main() -> None:
    """Classify all 153 Gaia DR3 ML RCB candidates and evaluate the blind physics benchmark."""
    SUMMARY_JSON.parent.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(
        MERGED_CSV,
        dtype={
            "source_id": str,
            "vsx_name": str,
            "vsx_type": str,
            "vsx_provenance": str,
            "sky_region": str,
            "t2020_sname": str,
            "t2020_sspclass": str,
            "t2022_name": str,
        },
        keep_default_na=False,
        na_values=SAFE_NA_VALUES,
    )
    assert len(df) == 153, f"Expected 153 Gaia DR3 ML RCB candidates, got {len(df)}"

    # Confirm V5667 Sgr & V5933 Sgr preserved their exact VSX 'NA' classical nova labels.
    na_check = df[df["vsx_name"].isin(["V5667 Sgr", "V5933 Sgr"])][["source_id", "vsx_name", "vsx_type"]]
    print("=== PANDAS 'NA' TRAP CHECK ===")
    print(na_check.to_string(index=False))

    records = df.to_dict(orient="records")
    final_buckets: list[str] = []
    blind_classes: list[str] = []
    reasons: list[str] = []
    for rec in records:
        fb, bc, rsn = classify_final_rcb_bucket(rec)
        final_buckets.append(fb)
        blind_classes.append(bc)
        reasons.append(rsn)

    df["final_bucket"] = final_buckets
    df["blind_class"] = blind_classes
    df["decision_reason"] = reasons
    n_ztf_tot = pd.to_numeric(df["n_ztf_tot"], errors="coerce").fillna(0)
    df["has_ztf_coverage"] = n_ztf_tot >= 20

    # Recompute clean ground-truth group strictly excluding VSX_GAIA_AUTO.
    gt_groups: list[str] = []
    for rec in records:
        prov = str(rec.get("vsx_provenance", "") or "").strip()
        vt = str(rec.get("vsx_type", "") or "").strip().upper()
        if _is_true_bool(rec.get("t2022_match")):
            gt_groups.append("CONFIRMED_RCB")
        elif prov == "VSX_INDEPENDENT" and vt in ("RCB", "RCB:"):
            gt_groups.append("CONFIRMED_RCB")
        elif prov == "VSX_INDEPENDENT" and vt in ("M", "M:", "SR", "SRD:", "LPV", "L", "LB", "IRA", "MIRA"):
            gt_groups.append("KNOWN_MIRA_SR_LPV")
        elif prov == "VSX_INDEPENDENT" and (vt.startswith("SN ") or vt.startswith("NA") or vt in ("N", "YSO", "SR|YSO", "ROT", "GCAS:", "*")):
            gt_groups.append("KNOWN_NON_RCB_IMPOSTOR")
        elif prov == "VSX_INDEPENDENT" and vt in ("DYPER", "DYPER:", "RVB", "RVB:"):
            gt_groups.append("KNOWN_DYPER_OR_RVB")
        else:
            gt_groups.append("UNVETTED_OR_AUTO")
    df["gt_group"] = gt_groups

    # Honest Blind Physics-Only Benchmark against independent ground truth.
    indep_rcb_all = df[(df["vsx_provenance"] == "VSX_INDEPENDENT") & (df["vsx_type"].fillna("").str.upper() == "RCB")]
    indep_rcb_clean = indep_rcb_all[indep_rcb_all["vsx_name"] != "HH Per"]
    impostors = df[df["gt_group"] == "KNOWN_NON_RCB_IMPOSTOR"]
    miras = df[df["gt_group"] == "KNOWN_MIRA_SR_LPV"]

    rec_all = int((indep_rcb_all["blind_class"] == "BLIND_RCB_LIKE").sum())
    rec_clean = int((indep_rcb_clean["blind_class"] == "BLIND_RCB_LIKE").sum())
    rej_impostors = int((impostors["blind_class"] != "BLIND_RCB_LIKE").sum())
    rej_miras = int((miras["blind_class"] != "BLIND_RCB_LIKE").sum())
    rej_all_non_rcb = rej_impostors + rej_miras
    n_all_non_rcb = int(len(impostors) + len(miras))

    # Audit the 11 VSX_GAIA_AUTO rows + 1 NOT_IN_VSX + 7 generic VAR.
    auto_df = df[df["vsx_provenance"] == "VSX_GAIA_AUTO"].copy()
    unvetted_strong = df[
        ((df["vsx_provenance"] != "VSX_INDEPENDENT") | (df["vsx_type"].fillna("").str.upper() == "VAR"))
        & (df["final_bucket"] == BUCKET_CONFIRMED_STRONG_RCB)
    ].copy()
    unvetted_with_ztf = unvetted_strong[unvetted_strong["has_ztf_coverage"]].copy()
    unvetted_no_ztf = unvetted_strong[~unvetted_strong["has_ztf_coverage"]].copy()
    unvetted_dualband_ztf = unvetted_strong[
        (pd.to_numeric(unvetted_strong["n_ztf_g"], errors="coerce").fillna(0) >= 1)
        & (pd.to_numeric(unvetted_strong["n_ztf_r"], errors="coerce").fillna(0) >= 1)
    ].copy()

    # Exact NA classical novae count preserved.
    n_vsx_na = int(df["vsx_type"].fillna("").str.upper().str.startswith("NA").sum())
    bucket_order = [
        BUCKET_CONFIRMED_STRONG_RCB,
        BUCKET_CANDIDATE_DUSTY_SPECTRA,
        BUCKET_PERIODIC_LPV_MIRA,
        BUCKET_TRANSIENT_SN_NOVA_YSO,
        BUCKET_DUSTFREE_BLENDED_ARTIFACT,
    ]
    bucket_counts = {b: int((df["final_bucket"] == b).sum()) for b in bucket_order}

    # Save master CSV (preserving exact string source_id and 'NA'!).
    df.to_csv(MASTER_CSV, index=False)

    # Breakdown by impostor family for fig4 benchmark panel.
    family_bench: dict[str, dict[str, Any]] = {}
    for label, mask in [
        ("Indep. RCB\n(excl. HH Per)", (df["vsx_provenance"] == "VSX_INDEPENDENT") & (df["vsx_type"].fillna("").str.upper() == "RCB") & (df["vsx_name"] != "HH Per")),
        ("SN / Novae\n(N, NA, SN)", (df["vsx_provenance"] == "VSX_INDEPENDENT") & (df["vsx_type"].fillna("").str.upper().isin(["SN II", "SN IB", "N", "NA", "NA:"]))),
        ("YSO / ROT /\nGCAS / *", (df["vsx_provenance"] == "VSX_INDEPENDENT") & (df["vsx_type"].fillna("").str.upper().isin(["YSO", "SR|YSO", "ROT", "GCAS:", "*"]))),
        ("Miras / SR /\nLPVs", df["gt_group"] == "KNOWN_MIRA_SR_LPV"),
        ("DYPer / RVB\n(cousins)", df["gt_group"] == "KNOWN_DYPER_OR_RVB"),
    ]:
        sub = df[mask]
        n = int(len(sub))
        n_rcb_like = int((sub["blind_class"] == "BLIND_RCB_LIKE").sum())
        family_bench[label] = {
            "n": n,
            "blind_rcb_like": n_rcb_like,
            "blind_rejected": n - n_rcb_like,
            "pct_rcb_like": round(100.0 * n_rcb_like / max(n, 1), 1),
            "pct_rejected": round(100.0 * (n - n_rcb_like) / max(n, 1), 1),
        }

    summary = {
        "n_total": int(len(df)),
        "sky_regions": df["sky_region"].value_counts().to_dict(),
        "vsx_provenance": df["vsx_provenance"].value_counts().to_dict(),
        "n_vsx_na_preserved": n_vsx_na,
        "final_bucket_counts": bucket_counts,
        "blind_class_counts": df["blind_class"].value_counts().to_dict(),
        "blind_benchmark": {
            "indep_rcb_all_n": int(len(indep_rcb_all)),
            "indep_rcb_all_recovered": rec_all,
            "indep_rcb_all_pct": round(100.0 * rec_all / len(indep_rcb_all), 2),
            "indep_rcb_clean_n": int(len(indep_rcb_clean)),
            "indep_rcb_clean_recovered": rec_clean,
            "indep_rcb_clean_pct": round(100.0 * rec_clean / len(indep_rcb_clean), 2),
            "impostors_non_lpv_n": int(len(impostors)),
            "impostors_non_lpv_rejected": rej_impostors,
            "impostors_non_lpv_pct": round(100.0 * rej_impostors / len(impostors), 2),
            "miras_lpv_n": int(len(miras)),
            "miras_lpv_rejected": rej_miras,
            "miras_lpv_pct": round(100.0 * rej_miras / len(miras), 2),
            "all_non_rcb_n": n_all_non_rcb,
            "all_non_rcb_rejected": rej_all_non_rcb,
            "all_non_rcb_pct": round(100.0 * rej_all_non_rcb / n_all_non_rcb, 2),
            "family_breakdown": family_bench,
        },
        "vsx_gaia_auto_audit": {
            "n_total": int(len(auto_df)),
            "final_buckets": auto_df["final_bucket"].value_counts().to_dict(),
            "blind_classes": auto_df["blind_class"].value_counts().to_dict(),
        },
        "n_unvetted_strong_rcb_discoveries": int(len(unvetted_strong)),
        "unvetted_strong_rcb_ids": unvetted_strong["source_id"].astype(str).tolist(),
        "n_unvetted_strong_with_ztf": int(len(unvetted_with_ztf)),
        "n_unvetted_strong_no_ztf": int(len(unvetted_no_ztf)),
        "n_unvetted_strong_dualband_ztf": int(len(unvetted_dualband_ztf)),
        "unvetted_strong_with_ztf_ids": unvetted_with_ztf["source_id"].astype(str).tolist(),
        "unvetted_strong_no_ztf_ids": unvetted_no_ztf["source_id"].astype(str).tolist(),
        "n_gaia_nbr_6arcsec_blends": int((pd.to_numeric(df["n_gaia_nbr_6arcsec"], errors="coerce").fillna(0) > 0).sum()),
        "n_tisserand2020_matches": int(df["t2020_match"].map(_is_true_bool).sum()),
        "n_tisserand2022_matches": int(df["t2022_match"].map(_is_true_bool).sum()),
    }
    SUMMARY_JSON.write_text(json.dumps(sanitize_json(summary), indent=2, allow_nan=False) + "\n", encoding="utf-8")

    print("\n=== FINAL 5-BUCKET COUNTS (N = 153) ===")
    for b, cnt in bucket_counts.items():
        print(f"  {b:<46s}: {cnt:3d} ({100.0 * cnt / len(df):5.1f}%)")

    print("\n=== BLIND PHYSICS-ONLY BENCHMARK (ZERO VSX LABELS) ===")
    bb = summary["blind_benchmark"]
    print(f"  Indep. VSX RCB (all 99)   recovered: {bb['indep_rcb_all_recovered']}/{bb['indep_rcb_all_n']} ({bb['indep_rcb_all_pct']}%)")
    print(f"  Indep. VSX RCB (clean 98) recovered: {bb['indep_rcb_clean_recovered']}/{bb['indep_rcb_clean_n']} ({bb['indep_rcb_clean_pct']}%)")
    print(f"  SN/Nova/YSO/ROT/GCAS/*    rejected : {bb['impostors_non_lpv_rejected']}/{bb['impostors_non_lpv_n']} ({bb['impostors_non_lpv_pct']}%)")
    print(f"  Mira/SR/LPV               rejected : {bb['miras_lpv_rejected']}/{bb['miras_lpv_n']} ({bb['miras_lpv_pct']}%)")

    print("\n=== ALL 11 VSX_GAIA_AUTO VERDICTS ===")
    cols = ["source_id", "vsx_name", "final_bucket", "blind_class", "w1_w2", "w2_w3", "range_mag_g_fov", "skewness_mag_g_fov", "neo_w1_range", "neo_ls_r2", "t2020_sname"]
    print(auto_df[cols].sort_values(["final_bucket", "w1_w2"]).to_string(index=False))

    print("\n=== UNVETTED / AUTO / VAR STRONG RCB CANDIDATES ===")
    print(unvetted_strong[cols].to_string(index=False))

    print("\n=== HH Per AUDIT ===")
    print(df[df["vsx_name"] == "HH Per"][["source_id", "vsx_name", "vsx_type", "final_bucket", "blind_class", "decision_reason", "abs_mag_g", "parallax_over_error", "neo_w1_range"]].to_string(index=False))
    print(f"\nSaved:\n  {MASTER_CSV}\n  {SUMMARY_JSON}")


if __name__ == "__main__":
    main()
