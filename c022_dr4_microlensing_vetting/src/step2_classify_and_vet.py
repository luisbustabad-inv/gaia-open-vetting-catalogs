"""Phase 2 (Color #22): Classify all 1,360 Gaia DR4 microlensing candidates & benchmark blindly.

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path
from typing import Any

import pandas as pd

SRC_DIR = Path(__file__).resolve().parent
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from dr4_microlens_math import (
    ALL_BUCKETS,
    BUCKET_CLEAN_ASTROMETRIC_OR_LONG_TE_DARK_LENS,
    BUCKET_CLEAN_STANDARD_PHOTOMETRIC_MICROLENS,
    BUCKET_CROWDED_BLEND_OR_AMBIGUOUS_FOLLOWUP,
    BUCKET_DEGENERATE_PINNED_OR_SCANANGLE_ARTIFACT,
    BUCKET_REPEATING_ERUPTIVE_OR_VARIABLE_IMPOSTOR,
    SAFE_NA_VALUES,
    classify_blind_microlens,
    classify_dr4_microlens_candidate,
    classify_gsa_alert_family,
    classify_vsx_microlens_family,
    sanitize_json,
)

C22_ROOT = Path(__file__).resolve().parents[1]
REPO_ROOT = C22_ROOT.parent
PROC_DIR = C22_ROOT / "data" / "processed"
REPORTS_DIR = C22_ROOT / "reports"

PHASE1_CSV = PROC_DIR / "c022_phase1_raw_metrics.csv"
PHASE1_JSON = PROC_DIR / "phase1_summary.json"
MASTER_CSV = PROC_DIR / "color22_dr4_microlensing_master.csv"
DARK_LENS_CSV = PROC_DIR / "c022_dark_lens_and_astrometric_candidates.csv"
PHASE2_JSON = REPORTS_DIR / "c022_phase2_summary.json"


def _find_prior_overlaps(source_ids: set[str]) -> dict[str, list[str]]:
    overlaps: dict[str, list[str]] = {sid: [] for sid in source_ids}
    patterns = [
        ("c001", "c001_hr_valley_eclipsers/data/processed/*.csv"),
        ("c002", "c002_wd_ir/data/processed/*.csv"),
        ("c003", "c003_gaia_eb_vetting/data/processed/*.csv"),
        ("c004", "c004_debris_disk_vetting/data/processed/*.csv"),
        ("c005", "c005_highlat_yso_vetting/data/processed/*.csv"),
        ("c006", "c006_gaia_cv_vetting/data/processed/*.csv"),
        ("c007", "c007_gaia_syst_vetting/data/processed/*.csv"),
        ("c008", "c008_100pc_wd_eclipse_sweep/data/processed/wd_100pc_sample_11391.csv"),
        ("c009", "c009_100_200pc_wd_eclipse_sweep/data/processed/wd_100_200pc_sample.csv"),
        ("c010", "c010_gaia_agn_interlopers/data/processed/*master*.csv"),
        ("c011", "c011_gaia_compact_companions/data/processed/*master*.csv"),
        ("c013", "c013_gaia_rcb_vetting/data/processed/*master*.csv"),
        ("c014", "c014_gaia_ml_wd_vetting/data/processed/*master*.csv"),
        ("c016", "c016_hotsd_compact_binaries/data/processed/*master*.csv"),
        ("c017", "c017_gaia_sb1_dark_companions/data/processed/*master*.csv"),
        ("c018", "c018_wd_200_400pc_megasweep/data/processed/*master*.csv"),
        ("c019", "c019_hotsd_candidates_megasweep/data/processed/*master*.csv"),
        ("c020", "c020_dr4_exoplanet_transit_vetting/data/processed/*master*.csv"),
        ("c021", "c021_dr4_bh_candidates_vetting/data/processed/*master*.csv"),
    ]
    for label, pat in patterns:
        hits: set[str] = set()
        for fp in REPO_ROOT.glob(pat):
            try:
                hdr = pd.read_csv(fp, nrows=0).columns
                id_col = "source_id" if "source_id" in hdr else ("dr3_source_id" if "dr3_source_id" in hdr else None)
                if not id_col:
                    continue
                vals = pd.read_csv(fp, usecols=[id_col], dtype={id_col: str}, keep_default_na=False, na_values=SAFE_NA_VALUES)[id_col]
                for s in vals.astype(str).str.strip():
                    if s in source_ids:
                        hits.add(s)
            except Exception:
                continue
        for s in hits:
            overlaps[s].append(label)
    return overlaps


def _bool_col(df: pd.DataFrame, col: str) -> pd.Series:
    if col not in df.columns:
        return pd.Series(False, index=df.index)
    return df[col].astype(str).str.strip().str.lower().isin(("true", "1", "1.0", "yes"))


def _bucket_rank(b: str) -> int:
    return {
        BUCKET_CLEAN_ASTROMETRIC_OR_LONG_TE_DARK_LENS: 1,
        BUCKET_CLEAN_STANDARD_PHOTOMETRIC_MICROLENS: 2,
        BUCKET_CROWDED_BLEND_OR_AMBIGUOUS_FOLLOWUP: 3,
        BUCKET_REPEATING_ERUPTIVE_OR_VARIABLE_IMPOSTOR: 4,
        BUCKET_DEGENERATE_PINNED_OR_SCANANGLE_ARTIFACT: 5,
    }.get(b, 9)


def main() -> None:
    if not PHASE1_CSV.exists():
        raise FileNotFoundError(f"Missing Phase 1 table: {PHASE1_CSV}")
    df = pd.read_csv(PHASE1_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
    assert len(df) == 1360 and df["source_id"].nunique() == 1360
    assert all(s.isdigit() and len(s) >= 15 for s in df["source_id"])

    overlaps = _find_prior_overlaps(set(df["source_id"].tolist()))
    records = df.to_dict(orient="records")

    blind_cls, buckets, subclasses, covs, ev_tags, ov_strs, vsx_fams, gsa_fams = [], [], [], [], [], [], [], []
    for rec in records:
        blind_cls.append(classify_blind_microlens(rec))
        b, sc, cov, tags = classify_dr4_microlens_candidate(rec)
        buckets.append(b)
        subclasses.append(sc)
        covs.append(cov)
        ev_tags.append(tags)
        ov_strs.append(",".join(overlaps.get(str(rec["source_id"]), [])))
        vsx_fams.append(classify_vsx_microlens_family(rec.get("vsx_type", ""), rec.get("vsx_name", "")))
        gsa_fams.append(classify_gsa_alert_family(rec.get("gsa_class", ""), rec.get("gsa_comment", "")))

    add = pd.DataFrame({
        "blind_class": blind_cls,
        "final_bucket": buckets,
        "sub_class": subclasses,
        "vetting_coverage": covs,
        "evidence_tags": ev_tags,
        "vsx_family": vsx_fams,
        "gsa_family": gsa_fams,
        "prior_series_overlap": ov_strs,
        "_rank": [_bucket_rank(b) for b in buckets],
        "_mlens_sort": pd.to_numeric(df["m_lens_msun"], errors="coerce").fillna(-1.0).to_numpy(),
        "_te_sort": pd.to_numeric(df["te_used_d"], errors="coerce").fillna(-1.0).to_numpy(),
    }, index=df.index)
    df = pd.concat([df.copy(), add], axis=1)
    df = df.sort_values(["_rank", "_mlens_sort", "_te_sort"], ascending=[True, False, False]).drop(columns=["_rank", "_mlens_sort", "_te_sort"]).reset_index(drop=True)

    PROC_DIR.mkdir(parents=True, exist_ok=True)
    REPORTS_DIR.mkdir(parents=True, exist_ok=True)
    df.to_csv(MASTER_CSV, index=False, encoding="utf-8")

    dark_df = df[df["final_bucket"] == BUCKET_CLEAN_ASTROMETRIC_OR_LONG_TE_DARK_LENS].copy()
    prio_cols = [
        "source_id", "sub_class", "vetting_coverage", "ra", "dec", "l", "b", "phot_g_mean_mag",
        "phot_model_used", "te_used_d", "te_err_used_d", "u0_used", "u0_err_used", "dg_peak_pred_mag",
        "tmax_bjd_tdb", "tmax_mjd_approx", "min_phot_chi2_dof",
        "pi_e", "pi_e_err", "parallax_pi_e_valid", "pinned_pi_e_zero_error",
        "paczynski3_einstein_radius", "paczynski3_einstein_radius_error", "paczynski3_chi2_dof",
        "astrom_theta_e_valid", "m_lens_msun", "m_lens_err_msun", "m_lens_lower_1sig_msun",
        "halo_class", "nearest_nbr_arcsec", "n_neo_visits", "neowise_ir_vetted", "neo_out_w1_range",
        "n_ztf_clean", "ztf_clean_vettable", "ztf_caught_event", "ztf_in_event_color_diff",
        "vsx_name", "vsx_type", "vsx_provenance", "gsa_names", "gsa_class",
        "in_dr3_vari_microlensing", "prior_series_overlap", "evidence_tags",
    ]
    dark_df[[c for c in prio_cols if c in dark_df.columns]].to_csv(DARK_LENS_CSV, index=False, encoding="utf-8")

    bucket_counts = {b: int((df["final_bucket"] == b).sum()) for b in ALL_BUCKETS}
    cov_counts = {str(k): int(v) for k, v in df["vetting_coverage"].value_counts().items()}
    cov_by_bucket = {
        b: {str(k): int(v) for k, v in df[df["final_bucket"] == b]["vetting_coverage"].value_counts().items()}
        for b in ALL_BUCKETS
    }

    # Non-circular blind benchmark on independent VSX microlenses & confirmed GSA classes.
    clean_blind = (BUCKET_CLEAN_ASTROMETRIC_OR_LONG_TE_DARK_LENS, BUCKET_CLEAN_STANDARD_PHOTOMETRIC_MICROLENS)
    ind_ml = df[(df["vsx_provenance"] == "VSX_INDEPENDENT") & (df["vsx_family"] == "MICROLENS")]
    gsa_ml = df[df["gsa_family"] == "MICROLENS"]
    ind_imp = df[(df["vsx_provenance"] == "VSX_INDEPENDENT") & (df["vsx_family"].isin(("CV_NOVA", "YSO_OR_FUOR", "BE_GCAS", "LPV_MIRA_SR", "AGN_OR_SN", "PERIODIC_EB_OR_PULS")))]
    gsa_imp = df[df["gsa_family"].isin(("CV_NOVA", "YSO", "AGN_QSO_SN", "BE_OR_LPV"))]

    # Trap #22 quantified impact!
    pi_e_pos = (pd.to_numeric(df["pi_e"], errors="coerce").fillna(0.0) > 0.0)
    trap22 = {
        "epoch_offset_median_d": float(pd.to_numeric(df["epoch_offset_days"], errors="coerce").median()),
        "missing_from_gaia_source_all_source_only": int(len(df) - int(_bool_col(df, "in_gaia_source").sum())) if "in_gaia_source" in df.columns else 0,
        "pinned_u0_zero_error": int(_bool_col(df, "pinned_u0_zero_error").sum()),
        "unphysical_te": int(_bool_col(df, "unphysical_te").sum()),
        "poor_phot_chi2_gt_15": int(_bool_col(df, "poor_phot_chi2").sum()),
        "no_magnification_u0_gt_1p5": int(_bool_col(df, "no_magnification_u0").sum()),
        "scanangle_ipd_artifact": int(_bool_col(df, "scanangle_ipd_artifact").sum()),
        "degenerate_fit_veto_total": int(_bool_col(df, "degenerate_fit_veto").sum()),
        "pi_e_positive_total": int(pi_e_pos.sum()),
        "pinned_pi_e_zero_error": int(_bool_col(df, "pinned_pi_e_zero_error").sum()),
        "parallax_pi_e_valid": int(_bool_col(df, "parallax_pi_e_valid").sum()),
        "theta_e_negative": int(_bool_col(df, "theta_e_negative").sum()),
        "theta_e_naive_3sig": int(_bool_col(df, "theta_e_naive_3sig").sum()),
        "astrom_theta_e_valid": int(_bool_col(df, "astrom_theta_e_valid").sum()),
        "theta_e_naive_3sig_vetoed": int((_bool_col(df, "theta_e_naive_3sig") & ~_bool_col(df, "astrom_theta_e_valid")).sum()),
        "joint_valid_m_lens_count": int(pd.to_numeric(df["m_lens_msun"], errors="coerce").notna().sum()),
        "theta_e_veto_reason_counts": {str(k): int(v) for k, v in df[df["theta_e_veto_reason"].astype(str).str.len() > 0]["theta_e_veto_reason"].value_counts().items()},
    }

    p1_meta = json.loads(PHASE1_JSON.read_text(encoding="utf-8")) if PHASE1_JSON.exists() else {}
    n_ov = int((df["prior_series_overlap"].astype(str).str.strip() != "").sum())

    summary: dict[str, Any] = {
        "catalog_id": "c022",
        "catalog_name": "All-Sky Multi-Survey Audit of Gaia DR4 Gravitational Microlensing Candidates",
        "version": "1.0",
        "total_rows": int(len(df)),
        "unique_source_ids": int(df["source_id"].nunique()),
        "prior_series_overlap_count": n_ov,
        "new_unique_stars": int(len(df) - n_ov),
        "prior_series_overlaps": [
            {"source_id": str(r["source_id"]), "series": str(r["prior_series_overlap"]), "final_bucket": str(r["final_bucket"])}
            for _, r in df[df["prior_series_overlap"].astype(str).str.strip() != ""].iterrows()
        ],
        "bucket_counts": bucket_counts,
        "sub_class_counts": {str(k): int(v) for k, v in df["sub_class"].value_counts().items()},
        "vetting_coverage_counts": cov_counts,
        "vetting_coverage_by_bucket": cov_by_bucket,
        "trap22_audit": trap22,
        "dr3_to_dr4_retention": p1_meta.get("dr3_to_dr4_retention", {}),
        "blind_benchmarks": {
            "vsx_indep_microlens_total": int(len(ind_ml)),
            "vsx_indep_microlens_blind_clean": int(ind_ml["blind_class"].isin(clean_blind).sum()),
            "vsx_indep_microlens_blind_clean_or_b3": int(ind_ml["blind_class"].isin((*clean_blind, BUCKET_CROWDED_BLEND_OR_AMBIGUOUS_FOLLOWUP)).sum()),
            "vsx_indep_microlens_blind_impostor": int((ind_ml["blind_class"] == BUCKET_REPEATING_ERUPTIVE_OR_VARIABLE_IMPOSTOR).sum()),
            "gsa_microlens_total": int(len(gsa_ml)),
            "gsa_microlens_blind_clean": int(gsa_ml["blind_class"].isin(clean_blind).sum()),
            "gsa_microlens_blind_clean_or_b3": int(gsa_ml["blind_class"].isin((*clean_blind, BUCKET_CROWDED_BLEND_OR_AMBIGUOUS_FOLLOWUP)).sum()),
            "gsa_microlens_blind_impostor": int((gsa_ml["blind_class"] == BUCKET_REPEATING_ERUPTIVE_OR_VARIABLE_IMPOSTOR).sum()),
            "vsx_indep_impostor_total": int(len(ind_imp)),
            "vsx_indep_impostor_blind_caught": int((ind_imp["blind_class"] == BUCKET_REPEATING_ERUPTIVE_OR_VARIABLE_IMPOSTOR).sum()),
            "gsa_impostor_total": int(len(gsa_imp)),
            "gsa_impostor_blind_caught": int((gsa_imp["blind_class"] == BUCKET_REPEATING_ERUPTIVE_OR_VARIABLE_IMPOSTOR).sum()),
        },
        "survey_coverage": {
            "min_nearest_dr3_nbr_arcsec": float(pd.to_numeric(df["nearest_nbr_arcsec"], errors="coerce").min()),
            "ztf_visible_dec_gt_m28": int((pd.to_numeric(df["dec"], errors="coerce") > -28.0).sum()),
            "ztf_clean_vettable": int(_bool_col(df, "ztf_clean_vettable").sum()),
            "ztf_caught_event": int(_bool_col(df, "ztf_caught_event").sum()),
            "ztf_repeating_outburst_flag": int(_bool_col(df, "ztf_repeating_outburst_flag").sum()),
            "ztf_variable_baseline_flag": int(_bool_col(df, "ztf_variable_baseline_flag").sum()),
            "ztf_periodic_baseline_flag": int(_bool_col(df, "ztf_periodic_baseline_flag").sum()),
            "neowise_ge6_visits": int((pd.to_numeric(df["n_neo_visits"], errors="coerce").fillna(0) >= 6).sum()),
            "neowise_ir_vetted": int(_bool_col(df, "neowise_ir_vetted").sum()),
            "neowise_w1_saturated": int(_bool_col(df, "neo_w1_saturated").sum()),
            "neowise_crowded_6arc": int(_bool_col(df, "neo_crowded_6arc").sum()),
            "neowise_impostor_var_flag": int(_bool_col(df, "neo_impostor_var_flag").sum()),
            "gsa_matched_total": int((pd.to_numeric(df["gsa_n_alerts"], errors="coerce").fillna(0) > 0).sum()),
            "gsa_multi_episode": int((pd.to_numeric(df["n_gsa_distinct_episodes"], errors="coerce").fillna(0) >= 2).sum()),
            "vsx_provenance_counts": {str(k): int(v) for k, v in df["vsx_provenance"].value_counts().items()},
            "companion_tables_status": p1_meta.get("companion_tables_status", {}),
            "n_companion_tables_ok": p1_meta.get("n_companion_tables_ok", 0),
            "n_companion_tables_attempted": p1_meta.get("n_companion_tables_attempted", 9),
            "download_errors": p1_meta.get("download_errors", {}),
        },
        "top_dark_lens_candidates": [
            {
                "source_id": str(r["source_id"]),
                "sub_class": str(r["sub_class"]),
                "vetting_coverage": str(r["vetting_coverage"]),
                "te_used_d": float(r["te_used_d"]) if pd.notna(r["te_used_d"]) else None,
                "u0_used": float(r["u0_used"]) if pd.notna(r["u0_used"]) else None,
                "theta_e_mas": float(r["paczynski3_einstein_radius"]) if pd.notna(r["paczynski3_einstein_radius"]) else None,
                "pi_e": float(r["pi_e"]) if pd.notna(r["pi_e"]) else None,
                "m_lens_msun": float(r["m_lens_msun"]) if pd.notna(r["m_lens_msun"]) else None,
                "m_lens_err_msun": float(r["m_lens_err_msun"]) if pd.notna(r["m_lens_err_msun"]) else None,
                "vsx_name": "" if pd.isna(r["vsx_name"]) else str(r["vsx_name"]),
                "gsa_names": "" if pd.isna(r["gsa_names"]) else str(r["gsa_names"]),
            }
            for _, r in dark_df.head(15).iterrows()
        ],
    }
    PHASE2_JSON.write_text(json.dumps(sanitize_json(summary), indent=2, ensure_ascii=False, allow_nan=False), encoding="utf-8")

    print("=== Color #22 Phase 2 Summary ===")
    print(f"Total rows: {len(df)} | Unique source_ids: {df['source_id'].nunique()} | Overlaps: {n_ov} | New: {len(df)-n_ov}")
    print("\n5-Bucket Breakdown:")
    for b in ALL_BUCKETS:
        print(f"  {b:54s}: {bucket_counts[b]:4d} ({100.0*bucket_counts[b]/len(df):.1f}%)")
    print(f"\nTrap #22: pinned_piE_err0={trap22['pinned_pi_e_zero_error']}/{trap22['pi_e_positive_total']} | neg_thetaE={trap22['theta_e_negative']} | naive_3sig_thetaE={trap22['theta_e_naive_3sig']} -> valid={trap22['astrom_theta_e_valid']} | joint_M_lens={trap22['joint_valid_m_lens_count']}")
    print(f"Blind Benchmarks: VSX_ML={summary['blind_benchmarks']['vsx_indep_microlens_blind_clean']}/{summary['blind_benchmarks']['vsx_indep_microlens_total']} (b3+: {summary['blind_benchmarks']['vsx_indep_microlens_blind_clean_or_b3']}) | GSA_ML={summary['blind_benchmarks']['gsa_microlens_blind_clean']}/{summary['blind_benchmarks']['gsa_microlens_total']} | VSX_IMP={summary['blind_benchmarks']['vsx_indep_impostor_blind_caught']}/{summary['blind_benchmarks']['vsx_indep_impostor_total']} | GSA_IMP={summary['blind_benchmarks']['gsa_impostor_blind_caught']}/{summary['blind_benchmarks']['gsa_impostor_total']}")
    print(f"Dark-lens / astrometric / long-tE exported: {len(dark_df)} -> {DARK_LENS_CSV.name}")
    print(f"Min nearest DR3 sep: {summary['survey_coverage']['min_nearest_dr3_nbr_arcsec']:.4f}\"")


if __name__ == "__main__":
    main()
