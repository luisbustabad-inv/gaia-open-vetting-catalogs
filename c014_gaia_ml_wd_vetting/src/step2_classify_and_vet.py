"""Phase 2 (Color #14): Calibrated 5-bucket classification and blind physics benchmark.

Loads ``data/processed/c014_phase1_raw_merged.csv`` with ``keep_default_na=False`` and exact
string ``source_id`` values, classifies all 910 all-sky Gaia DR3 ML 'WD' candidates into
5 clean buckets (strictly excluding ``VSX_GAIA_AUTO`` auto-copies from ground truth), and
evaluates an honest blind physics-only benchmark against ``Guidry+21``, independent ``VSX``,
and ``Geier+20`` confirmed hot subdwarfs.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

import pandas as pd

from wd_ml_math import (
    BUCKET_BINARY_ROT_CV,
    BUCKET_BLENDED_OR_FLAT_FP,
    BUCKET_LUMINOUS_NON_WD,
    BUCKET_PULSATOR,
    BUCKET_UNRESOLVED_OR_SOUTH,
    SAFE_NA_VALUES,
    classify_final_wd_bucket,
    classify_wd_instability_strip,
    sanitize_json,
)

REPO_ROOT = Path(__file__).resolve().parents[2]
C014_ROOT = Path(__file__).resolve().parents[1]
MERGED_CSV = C014_ROOT / "data" / "processed" / "c014_phase1_raw_merged.csv"
MASTER_CSV = C014_ROOT / "data" / "processed" / "color14_ml_wd_master.csv"
SUMMARY_JSON = C014_ROOT / "reports" / "c014_phase2_summary.json"
C012_MASTER_CSV = REPO_ROOT / "c012_wd_ultrashort_bls_sweep" / "data" / "processed" / "c012_candidates_master.csv"


def _is_true_bool(val: Any) -> bool:
    """Parse boolean CSV cells safely without pandas FutureWarnings."""
    return str(val).strip().lower() in ("true", "1", "1.0")


def main() -> None:
    """Classify all 910 Gaia DR3 ML 'WD' candidates and write master CSV + Phase 2 JSON."""
    SUMMARY_JSON.parent.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(
        MERGED_CSV,
        dtype={
            "source_id": str,
            "vsx_name": str,
            "vsx_type": str,
            "vsx_provenance": str,
            "gf21_sdss_class": str,
            "gf21_sdss_sp": str,
            "gf21_wdjname": str,
            "geier20_name": str,
            "geier20_spclass": str,
            "guidry21_wd": str,
            "guidry21_class": str,
            "halo_class": str,
            "instability_strip": str,
        },
        keep_default_na=False,
        na_values=SAFE_NA_VALUES,
    )
    assert len(df) == 910, f"Expected 910 Gaia DR3 ML 'WD' candidates, got {len(df)}"

    # Recompute instability_strip with calibrated GW_VIR_DOV priority, M_G < 7.8 cutoff & SDSS atmosphere classes.
    df["instability_strip"] = [
        classify_wd_instability_strip(th, the, lh, mg, br, sc)
        for th, the, lh, mg, br, sc in zip(
            pd.to_numeric(df["gf21_teff_h"], errors="coerce"),
            pd.to_numeric(df["gf21_teff_he"], errors="coerce"),
            pd.to_numeric(df["gf21_logg_h"], errors="coerce"),
            pd.to_numeric(df["abs_mag_g"], errors="coerce"),
            pd.to_numeric(df["bp_rp"], errors="coerce"),
            df["gf21_sdss_class"],
        )
    ]

    records = df.to_dict(orient="records")
    final_buckets: list[str] = []
    blind_classes: list[str] = []
    reasons: list[str] = []
    for rec in records:
        fb, bc, rsn = classify_final_wd_bucket(rec)
        final_buckets.append(fb)
        blind_classes.append(bc)
        reasons.append(rsn)

    # Honest cross-check against Color #12 ultra-short sweep (if available locally).
    c12_map: dict[str, str] = {}
    if C012_MASTER_CSV.exists():
        c12 = pd.read_csv(C012_MASTER_CSV, usecols=["source_id", "final_bucket"], dtype={"source_id": str})
        c12_map = dict(zip(c12["source_id"], c12["final_bucket"]))

    c12_recon_notes = {
        "6844375121726139520": "CONCORDANT_IN_C012: 637.71 s signal confirmed in c012 as CONFIRMED_SHORT_PERIOD_PULSATOR_OR_ELLIPSOIDAL (off-strip rotator/DWD).",
        "3598424931753893888": "C012_FP_vs_C014_LONO_CLEAN: 884.73 s signal flagged FALSE_POSITIVE_ALIAS_BLEND_OR_SINGLE_NIGHT in c012; passes c014 Regime-B LONO.",
        "3161618477052648192": "CONCORDANT_IN_C012: 1733.58 s signal confirmed in c012 as CONFIRMED_SHORT_PERIOD_PULSATOR_OR_ELLIPSOIDAL.",
        "3302538209462061696": "CONCORDANT_C012_TRANSIT_CAND: 1747.99 s signal labeled CANDIDATE_SHALLOW_TRANSIT_OR_ECLIPSER in c012 (off-strip compact binary/rotator).",
    }

    extra = pd.DataFrame({
        "final_bucket": final_buckets,
        "blind_class": blind_classes,
        "decision_reason": reasons,
        "c012_bucket": [c12_map.get(sid, "") for sid in df["source_id"].astype(str)],
        "c012_reconciliation_note": [c12_recon_notes.get(sid, "") for sid in df["source_id"].astype(str)],
    })
    df = pd.concat([df.reset_index(drop=True), extra], axis=1)

    # Save master CSV
    df.to_csv(MASTER_CSV, index=False)

    # Honest Blind Physics-Only Benchmark (ZERO VSX or Guidry+21 labels used!)
    n_ztf = pd.to_numeric(df["n_ztf_tot"], errors="coerce").fillna(0)
    clean_z = (n_ztf >= 30) & (df["halo_class"] == "CLEAN")
    g21_m = df["guidry21_match"].map(_is_true_bool)
    geier_m = df["geier20_match"].map(_is_true_bool)
    indep_m = df["vsx_provenance"] == "VSX_INDEPENDENT"
    vt_u = df["vsx_type"].fillna("").astype(str).str.upper().str.strip()

    g21_gt = df[clean_z & g21_m]
    g21_coh_rec = int((g21_gt["blind_class"] == "BLIND_COHERENT_PULSATOR").sum())
    g21_mm_rec = int((g21_gt["blind_class"] == "BLIND_STRIP_MULTIMODE_PULSATOR").sum())
    g21_puls_rec = g21_coh_rec + g21_mm_rec
    g21_var_rec = int((g21_gt["blind_class"] != "BLIND_FLAT_NON_VARIABLE").sum())
    g21_ct = pd.crosstab(g21_gt["guidry21_class"].fillna("NONE"), g21_gt["blind_class"])
    guidry21_by_subtype: dict[str, dict[str, int]] = {
        str(k): {str(col): int(g21_ct.loc[k, col]) for col in g21_ct.columns if int(g21_ct.loc[k, col]) > 0}
        for k in g21_ct.index
    }

    zz_gt = df[clean_z & indep_m & vt_u.isin(["ZZA", "ZZB", "ZZ", "ZZO"])]
    zz_puls_rec = int(zz_gt["blind_class"].isin(["BLIND_COHERENT_PULSATOR", "BLIND_STRIP_MULTIMODE_PULSATOR"]).sum())
    zz_var_rec = int((zz_gt["blind_class"] != "BLIND_FLAT_NON_VARIABLE").sum())

    orb_types = ["CV", "UGWZ", "NL", "AM+E", "IBWD", "EA/WD", "E", "EW", "R", "R:", "ROT/WD", "ROT", "DSCT"]
    orb_gt = df[clean_z & indep_m & vt_u.isin(orb_types) & (df["blind_class"] != "BLIND_LUMINOUS_NON_WD")]
    orb_rec = int(orb_gt["blind_class"].isin(["BLIND_ORBITAL_ECL_ROT_OR_CV", "BLIND_ULTRARAPID_OFFSTRIP_ROT_OR_BIN"]).sum())
    orb_var_rec = int((orb_gt["blind_class"] != "BLIND_FLAT_NON_VARIABLE").sum())

    geier_gt = df[geier_m]
    geier_rej = int((geier_gt["blind_class"] == "BLIND_LUMINOUS_NON_WD").sum())

    bucket_order = [
        BUCKET_PULSATOR,
        BUCKET_BINARY_ROT_CV,
        BUCKET_LUMINOUS_NON_WD,
        BUCKET_BLENDED_OR_FLAT_FP,
        BUCKET_UNRESOLVED_OR_SOUTH,
    ]
    bucket_counts = {b: int((df["final_bucket"] == b).sum()) for b in bucket_order}

    unv_mask = df["vsx_provenance"] != "VSX_INDEPENDENT"
    unv_coherent = df[
        unv_mask & (~g21_m) & (df["blind_class"] == "BLIND_COHERENT_PULSATOR")
    ].sort_values("ztf_puls_log10_fap")
    unv_ultrarapid = df[
        unv_mask & (df["blind_class"] == "BLIND_ULTRARAPID_OFFSTRIP_ROT_OR_BIN")
    ].sort_values("ztf_puls_log10_fap")
    unv_orb_cv = df[
        unv_mask & (df["blind_class"] == "BLIND_ORBITAL_ECL_ROT_OR_CV")
    ]
    dsct_wds = df[indep_m & vt_u.str.contains("DSCT", na=False)]
    dsct_clean = dsct_wds[dsct_wds["final_bucket"] == BUCKET_BINARY_ROT_CV]
    dsct_halo = dsct_wds[dsct_wds["final_bucket"] == BUCKET_BLENDED_OR_FLAT_FP]

    def _format_hf_rows(sub_df: pd.DataFrame) -> list[dict[str, Any]]:
        """Serialize high-frequency candidate rows cleanly for JSON reports."""
        rows_out: list[dict[str, Any]] = []
        for r in sub_df.to_dict(orient="records"):
            th = float(r["gf21_teff_h"]) if pd.notna(r.get("gf21_teff_h")) and str(r["gf21_teff_h"]).strip() else None
            the = float(r["gf21_teff_he"]) if pd.notna(r.get("gf21_teff_he")) and str(r["gf21_teff_he"]).strip() else None
            mg = float(r["abs_mag_g"]) if pd.notna(r.get("abs_mag_g")) else None
            lono = float(r["ztf_puls_lono_log10_fap"]) if pd.notna(r.get("ztf_puls_lono_log10_fap")) and str(r["ztf_puls_lono_log10_fap"]).strip() else None
            sdss_raw = r.get("gf21_sdss_class", "")
            sdss_s = "" if (sdss_raw is None or (isinstance(sdss_raw, float) and not math.isfinite(sdss_raw)) or str(sdss_raw).strip().lower() == "nan") else str(sdss_raw).strip()
            c12_raw = r.get("c012_bucket", "")
            c12_s = "" if (c12_raw is None or (isinstance(c12_raw, float) and not math.isfinite(c12_raw)) or str(c12_raw).strip().lower() == "nan") else str(c12_raw).strip()
            rows_out.append({
                "source_id": str(r["source_id"]),
                "phot_g_mean_mag": round(float(r["phot_g_mean_mag"]), 2),
                "abs_mag_g": round(mg, 2) if mg is not None and math.isfinite(mg) else None,
                "gf21_teff_h": round(th, 0) if th is not None and math.isfinite(th) else None,
                "gf21_teff_he": round(the, 0) if the is not None and math.isfinite(the) else None,
                "gf21_sdss_class": sdss_s,
                "instability_strip": str(r["instability_strip"]),
                "ztf_puls_period_s": round(float(r["ztf_puls_period_s"]), 2),
                "ztf_puls_amp_mag": round(float(r["ztf_puls_amp_mag"]), 4),
                "ztf_puls_log10_fap": round(float(r["ztf_puls_log10_fap"]), 1),
                "ztf_puls_lono_log10_fap": round(lono, 1) if lono is not None and math.isfinite(lono) else None,
                "ztf_chi2_trim_comb": round(float(r["ztf_chi2_trim_comb"]), 2),
                "c012_bucket": c12_s,
            })
        return rows_out

    top_puls_rows = _format_hf_rows(unv_coherent.head(15))
    ultrarapid_rows = _format_hf_rows(unv_ultrarapid)

    # Clean summary of forensic counts for fig4 & report
    summary = {
        "n_total": int(len(df)),
        "vsx_provenance": df["vsx_provenance"].value_counts().to_dict(),
        "final_bucket_counts": bucket_counts,
        "blind_class_counts": df["blind_class"].value_counts().to_dict(),
        "instability_strip_counts": df["instability_strip"].value_counts().to_dict(),
        "blind_benchmark": {
            "guidry21_n": int(len(g21_gt)),
            "guidry21_coherent_recovered": g21_coh_rec,
            "guidry21_strip_multimode_recovered": g21_mm_rec,
            "guidry21_puls_recovered": g21_puls_rec,
            "guidry21_puls_pct": round(100.0 * g21_puls_rec / max(len(g21_gt), 1), 2),
            "guidry21_var_recovered": g21_var_rec,
            "guidry21_var_pct": round(100.0 * g21_var_rec / max(len(g21_gt), 1), 2),
            "guidry21_by_subtype": guidry21_by_subtype,
            "indep_zz_n": int(len(zz_gt)),
            "indep_zz_puls_recovered": zz_puls_rec,
            "indep_zz_puls_pct": round(100.0 * zz_puls_rec / max(len(zz_gt), 1), 2),
            "indep_zz_var_recovered": zz_var_rec,
            "indep_zz_var_pct": round(100.0 * zz_var_rec / max(len(zz_gt), 1), 2),
            "indep_orb_cv_rot_dsct_n": int(len(orb_gt)),
            "indep_orb_cv_rot_dsct_recovered": orb_rec,
            "indep_orb_cv_rot_dsct_pct": round(100.0 * orb_rec / max(len(orb_gt), 1), 2),
            "indep_orb_cv_rot_dsct_var_recovered": orb_var_rec,
            "indep_orb_cv_rot_dsct_var_pct": round(100.0 * orb_var_rec / max(len(orb_gt), 1), 2),
            "geier20_hotsd_n": int(len(geier_gt)),
            "geier20_hotsd_rejected": geier_rej,
            "geier20_hotsd_pct": round(100.0 * geier_rej / max(len(geier_gt), 1), 2),
        },
        "unvetted_discoveries": {
            "n_unvetted_total": int(unv_mask.sum()),
            "n_unvetted_coherent_pulsators": int(len(unv_coherent)),
            "n_unvetted_ultrarapid_offstrip": int(len(unv_ultrarapid)),
            "n_unvetted_strip_multimode": int((unv_mask & (df["blind_class"] == "BLIND_STRIP_MULTIMODE_PULSATOR")).sum()),
            "n_unvetted_orb_ecl_rot_cv": int(len(unv_orb_cv)),
            "n_unvetted_flat_fp": int((unv_mask & (df["blind_class"] == "BLIND_FLAT_NON_VARIABLE")).sum()),
            "n_unvetted_blended_halo": int((unv_mask & (df["blind_class"] == "BLIND_BLENDED_OR_HALO")).sum()),
            "n_unvetted_luminous_non_wd": int((unv_mask & (df["blind_class"] == "BLIND_LUMINOUS_NON_WD")).sum()),
            "top_15_coherent_pulsators": top_puls_rows,
            "ultrarapid_offstrip_rows": ultrarapid_rows,
        },
        "n_dsct_mislabeled_wds": int(len(dsct_wds)),
        "n_dsct_clean_in_binary_bucket": int(len(dsct_clean)),
        "n_dsct_halo_contaminated": int(len(dsct_halo)),
        "dsct_mislabeled_wd_ids": dsct_wds["source_id"].astype(str).tolist(),
        "dsct_clean_wd_ids": dsct_clean["source_id"].astype(str).tolist(),
        "dsct_halo_wd_ids": dsct_halo["source_id"].astype(str).tolist(),
        "n_halo_contaminated_total": int((df["halo_class"] != "CLEAN").sum()),
        "n_sirius_like_companions": int(df["has_sirius_like_companion"].map(_is_true_bool).sum()),
        "n_flat_clean_ztf": int((df["blind_class"] == "BLIND_FLAT_NON_VARIABLE").sum()),
    }
    SUMMARY_JSON.write_text(json.dumps(sanitize_json(summary), indent=2, allow_nan=False) + "\n", encoding="utf-8")

    print("\n=== COLOR #14 FINAL 5-BUCKET COUNTS (N = 910) ===")
    for b, cnt in bucket_counts.items():
        print(f"  {b:<48s}: {cnt:3d} ({100.0 * cnt / len(df):5.1f}%)")

    bb = summary["blind_benchmark"]
    print("\n=== BLIND PHYSICS-ONLY BENCHMARK (ZERO VSX / GUIDRY+21 LABELS) ===")
    print(f"  Guidry+21 ZZ Ceti pulsator recovery : {bb['guidry21_puls_recovered']}/{bb['guidry21_n']} ({bb['guidry21_puls_pct']}%) [{bb['guidry21_coherent_recovered']} coherent + {bb['guidry21_strip_multimode_recovered']} strip multimode] | total var: {bb['guidry21_var_recovered']}/{bb['guidry21_n']} ({bb['guidry21_var_pct']}%)")
    print(f"  Indep. VSX ZZ* pulsator recovery    : {bb['indep_zz_puls_recovered']}/{bb['indep_zz_n']} ({bb['indep_zz_puls_pct']}%) | total var: {bb['indep_zz_var_recovered']}/{bb['indep_zz_n']} ({bb['indep_zz_var_pct']}%)")
    print(f"  Indep. VSX Orb/CV/Rot/DSCT recovery : {bb['indep_orb_cv_rot_dsct_recovered']}/{bb['indep_orb_cv_rot_dsct_n']} ({bb['indep_orb_cv_rot_dsct_pct']}%) | total var: {bb['indep_orb_cv_rot_dsct_var_recovered']}/{bb['indep_orb_cv_rot_dsct_n']} ({bb['indep_orb_cv_rot_dsct_var_pct']}%)")
    print(f"  Geier+20 Hot Subdwarfs rejected     : {bb['geier20_hotsd_rejected']}/{bb['geier20_hotsd_n']} ({bb['geier20_hotsd_pct']}%)")
    print(f"\nUnvetted coherent <30 min strip pulsators: {summary['unvetted_discoveries']['n_unvetted_coherent_pulsators']}")
    print(f"Unvetted ultra-rapid <30 min off-strip   : {summary['unvetted_discoveries']['n_unvetted_ultrarapid_offstrip']}")
    print(f"Chen+20 'DSCT'-mislabeled periodic WDs   : {summary['n_dsct_mislabeled_wds']} ({summary['n_dsct_clean_in_binary_bucket']} clean + {summary['n_dsct_halo_contaminated']} halo)")
    print(f"Saved:\n  {MASTER_CSV}\n  {SUMMARY_JSON}")


if __name__ == "__main__":
    main()
