"""Phase 2 (Color #21): Classify all 126 Gaia DR4 BH candidates & export master/priority tables.

Reads ``data/processed/c021_phase1_raw_metrics.csv`` (126 rows), cross-checks prior
series overlaps (``c001``–``c020``), applies the 5-bucket classifier in ``dr4_bh_math.py``,
and writes:
- ``data/processed/color21_dr4_bh_master.csv`` (126 rows)
- ``data/processed/c021_clean_dormant_bh_targets.csv`` (Buckets 1 & 2 + mass-gap NS/light-BH)
- ``reports/c021_phase2_summary.json`` (strict RFC-8259 JSON, ``allow_nan=False``)

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

SRC_DIR = Path(__file__).resolve().parent
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from dr4_bh_math import (
    ALL_BUCKETS,
    BUCKET_CLEAN_DORMANT_BH_ZTF_VETTED,
    BUCKET_DORMANT_BH_SOUTH_OR_BRIGHT,
    BUCKET_GAIA_DR4_REFUTED_OR_SPURIOUS_ORBIT,
    BUCKET_GLARE_OR_MASS_GAP_NEEDING_SPECTRA,
    BUCKET_LPV_JITTER_EB_OR_TRIPLE_IMPOSTOR,
    SAFE_NA_VALUES,
    classify_dr4_bh_candidate,
    sanitize_json,
)

C21_ROOT = Path(__file__).resolve().parents[1]
REPO_ROOT = C21_ROOT.parent
PROC_DIR = C21_ROOT / "data" / "processed"
REPORTS_DIR = C21_ROOT / "reports"
PHASE1_CSV = PROC_DIR / "c021_phase1_raw_metrics.csv"
PHASE1_JSON = PROC_DIR / "phase1_summary.json"
MASTER_CSV = PROC_DIR / "color21_dr4_bh_master.csv"
CLEAN_TARGETS_CSV = PROC_DIR / "c021_clean_dormant_bh_targets.csv"
PHASE2_JSON = REPORTS_DIR / "c021_phase2_summary.json"


def _find_prior_overlaps(source_ids: set[str]) -> dict[str, list[str]]:
    """Scan ``c001``–``c020`` master catalogs for exact 64-bit ``source_id`` overlaps."""
    overlaps: dict[str, list[str]] = {sid: [] for sid in source_ids}
    master_patterns = [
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
        ("c019", "c019_hotsd_candidates_megasweep/data/processed/*.csv"),
        ("c020", "c020_dr4_exoplanet_transit_vetting/data/processed/*master*.csv"),
    ]
    for label, pat in master_patterns:
        matched_here: set[str] = set()
        for fp in REPO_ROOT.glob(pat):
            try:
                hdr = pd.read_csv(fp, nrows=0).columns
                id_col = "source_id" if "source_id" in hdr else ("dr3_source_id" if "dr3_source_id" in hdr else None)
                if not id_col:
                    continue
                vals = pd.read_csv(fp, usecols=[id_col], dtype={id_col: str}, keep_default_na=False, na_values=SAFE_NA_VALUES)[id_col]
                for s in vals.astype(str).str.strip():
                    if s in source_ids:
                        matched_here.add(s)
            except Exception:
                continue
        for s in matched_here:
            overlaps[s].append(label)
    return overlaps


def _bucket_rank(b: str) -> int:
    order = {
        BUCKET_CLEAN_DORMANT_BH_ZTF_VETTED: 1,
        BUCKET_DORMANT_BH_SOUTH_OR_BRIGHT: 2,
        BUCKET_GLARE_OR_MASS_GAP_NEEDING_SPECTRA: 3,
        BUCKET_LPV_JITTER_EB_OR_TRIPLE_IMPOSTOR: 4,
        BUCKET_GAIA_DR4_REFUTED_OR_SPURIOUS_ORBIT: 5,
    }
    return order.get(b, 9)


def _bool_col(df: pd.DataFrame, col: str) -> pd.Series:
    if col not in df.columns:
        return pd.Series(False, index=df.index)
    return df[col].astype(str).str.strip().str.lower().isin(("true", "1", "1.0", "yes"))


def main() -> None:
    if not PHASE1_CSV.exists():
        raise FileNotFoundError(f"Missing Phase 1 table: {PHASE1_CSV}")
    df = pd.read_csv(PHASE1_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
    if len(df) != 126 or df["source_id"].nunique() != 126:
        raise ValueError(f"Expected 126 unique source_ids in Phase 1 table, got {len(df)} ({df['source_id'].nunique()} unique)")
    assert all(s.isdigit() and len(s) >= 15 for s in df["source_id"]), "Non-integer or truncated source_id detected!"

    overlaps = _find_prior_overlaps(set(df["source_id"].tolist()))
    records = df.to_dict(orient="records")

    buckets, subclasses, ev_tags, overlap_strs = [], [], [], []
    for rec in records:
        b, sc, tags = classify_dr4_bh_candidate(rec)
        buckets.append(b)
        subclasses.append(sc)
        ev_tags.append(tags)
        ov = overlaps.get(str(rec["source_id"]), [])
        overlap_strs.append(",".join(ov))

    add_cols = pd.DataFrame({
        "final_bucket": buckets,
        "sub_class": subclasses,
        "evidence_tags": ev_tags,
        "prior_series_overlap": overlap_strs,
        "_rank": [_bucket_rank(b) for b in buckets],
        "_m2l_sort": pd.to_numeric(df["m2_lower"], errors="coerce").fillna(-1.0).to_numpy(),
        "_conf_sort": pd.to_numeric(df["confidence_level"], errors="coerce").fillna(9).astype(int).to_numpy(),
    }, index=df.index)
    df = pd.concat([df.copy(), add_cols], axis=1)
    df = df.sort_values(["_rank", "_conf_sort", "_m2l_sort"], ascending=[True, True, False]).drop(columns=["_rank", "_m2l_sort", "_conf_sort"]).reset_index(drop=True)

    PROC_DIR.mkdir(parents=True, exist_ok=True)
    REPORTS_DIR.mkdir(parents=True, exist_ok=True)
    df.to_csv(MASTER_CSV, index=False, encoding="utf-8")

    # Priority follow-up table: Buckets 1 & 2 plus clean mass-gap NS/light-BH candidates from Bucket 3.
    mask_clean = (
        df["final_bucket"].isin((BUCKET_CLEAN_DORMANT_BH_ZTF_VETTED, BUCKET_DORMANT_BH_SOUTH_OR_BRIGHT))
        | (df["sub_class"] == "CLEAN_MASS_GAP_NS_OR_LIGHT_BH_CANDIDATE")
    )
    df_clean = df.loc[mask_clean].copy()
    prio_cols = [
        "gaia_black_hole_candidate_id", "gaia_black_hole_name", "confidence_level", "source_id",
        "final_bucket", "sub_class", "solution_type", "host_type", "ra", "dec", "phot_g_mean_mag",
        "abs_g_mag_used", "bprp0_used", "teff1_est_k", "r1_est_rsun", "period", "eccentricity",
        "significance", "m1", "m2", "m2_lower", "m2_upper", "eff_single_ms_glare_ratio",
        "f_ratio_single_ms_585nm", "f_ratio_single_ms_860nm", "eff_inner_pair_glare_ratio",
        "rules_out_single_ms", "rules_out_inner_ms_ms_triple", "luminous_host_marginal_glare",
        "r1_over_rl1", "pred_ellip_amp_mag", "k0_dark_pred_kms", "rv_k_over_k0_dark", "rv_astrom_status",
        "n_neo_visits", "neowise_ir_vetted", "neowise_vetting_status", "neo_w1_saturated",
        "neo_w1_intra_visit_iqr_med", "neo_w1_range", "neo_w1_chi2_red", "n_ztf_clean", "ztf_clean_vetted",
        "ztf_forced_period_tested", "ztf_chi2_trim",
        "ztf_mag_range_98_02", "forced_amp_p2p_mag", "forced_lono_log10_fap", "halo_class",
        "nearest_nbr_arcsec", "nearest_nbr_gmag", "vsx_name", "vsx_type", "vsx_provenance",
        "prior_series_overlap", "evidence_tags", "notes_clean",
    ]
    keep_cols = [c for c in prio_cols if c in df_clean.columns]
    df_clean[keep_cols].to_csv(CLEAN_TARGETS_CSV, index=False, encoding="utf-8")

    # Build Phase 2 summary JSON.
    bucket_counts = {b: int((df["final_bucket"] == b).sum()) for b in ALL_BUCKETS}
    level_cross: dict[str, dict[str, int]] = {}
    for lvl in (1, 2, 3):
        sub = df[pd.to_numeric(df["confidence_level"], errors="coerce").astype(int) == lvl]
        level_cross[f"level_{lvl}"] = {b: int((sub["final_bucket"] == b).sum()) for b in ALL_BUCKETS}

    unrefuted = df[~_bool_col(df, "is_gaia_refuted")]
    refuted = df[_bool_col(df, "is_gaia_refuted")]
    ext_mask = (
        _bool_col(refuted, "neo_lpv_or_ir_var_flag")
        | _bool_col(refuted, "ztf_bls_valid")
        | refuted["evidence_tags"].astype(str).str.contains("VSX_INDEP_|ZTF_LPV_PULSATION|TRAP16_INNER", regex=True)
    )
    any_mask = (
        ext_mask
        | _bool_col(refuted, "note_is_lpv")
        | _bool_col(refuted, "in_vari_lpv")
        | _bool_col(refuted, "in_vari_eb")
        | _bool_col(refuted, "note_is_eb")
        | _bool_col(refuted, "note_is_be_gcas")
        | _bool_col(refuted, "note_is_stripped_be")
        | _bool_col(refuted, "fails_ms_glare_veto")
    )
    ref_with_indep_flag = int(any_mask.sum())
    ref_with_ext_indicator = int(ext_mask.sum())
    ref_with_ztf_ecl = int(_bool_col(refuted, "ztf_bls_valid").sum())
    ref_gaia_or_glare_only = int((any_mask & ~ext_mask).sum())

    # Joint RV-vs-astrometry summary across unrefuted AstroSpectroSB1 orbits.
    asb_unr = unrefuted[unrefuted["solution_type"].astype(str).str.strip() == "AstroSpectroSB1"].copy()
    rv_status_counts = {str(k): int(v) for k, v in asb_unr["rv_astrom_status"].value_counts().items()} if "rv_astrom_status" in asb_unr.columns else {}

    p1_meta = json.loads(PHASE1_JSON.read_text(encoding="utf-8")) if PHASE1_JSON.exists() else {}
    n_overlap = int((df["prior_series_overlap"].astype(str).str.strip() != "").sum())

    b1_df = df[df["final_bucket"] == BUCKET_CLEAN_DORMANT_BH_ZTF_VETTED]
    b2_df = df[df["final_bucket"] == BUCKET_DORMANT_BH_SOUTH_OR_BRIGHT]
    b12_df = df[df["final_bucket"].isin((BUCKET_CLEAN_DORMANT_BH_ZTF_VETTED, BUCKET_DORMANT_BH_SOUTH_OR_BRIGHT))]
    neo_vetted_col = _bool_col(df, "neowise_ir_vetted")
    neo_sat_col = _bool_col(df, "neo_w1_saturated")
    b1_ir = _bool_col(b1_df, "neowise_ir_vetted")
    b2_ir = _bool_col(b2_df, "neowise_ir_vetted")

    summary: dict[str, Any] = {
        "catalog_id": "c021",
        "catalog_name": "Gaia DR4 Black Hole Candidate Orbits Multi-Survey Audit",
        "version": "1.0",
        "total_rows": int(len(df)),
        "unique_source_ids": int(df["source_id"].nunique()),
        "prior_series_overlap_count": n_overlap,
        "new_unique_stars": int(len(df) - n_overlap),
        "prior_series_overlaps": [
            {
                "source_id": str(r["source_id"]),
                "gaia_black_hole_name": "" if (pd.isna(r["gaia_black_hole_name"]) or str(r["gaia_black_hole_name"]).strip().lower() == "nan") else str(r["gaia_black_hole_name"]).strip(),
                "gaia_black_hole_candidate_id": str(r["gaia_black_hole_candidate_id"]),
                "confidence_level": int(r["confidence_level"]),
                "series": str(r["prior_series_overlap"]),
                "final_bucket": str(r["final_bucket"]),
            }
            for _, r in df[df["prior_series_overlap"].astype(str).str.strip() != ""].iterrows()
        ],
        "bucket_counts": bucket_counts,
        "level_by_bucket": level_cross,
        "sub_class_counts": {str(k): int(v) for k, v in df["sub_class"].value_counts().items()},
        "host_type_counts": {str(k): int(v) for k, v in df["host_type"].value_counts().items()},
        "trap20_unrefuted_audit": {
            "unrefuted_total": int(len(unrefuted)),
            "unrefuted_level1": int((pd.to_numeric(unrefuted["confidence_level"]) == 1).sum()),
            "unrefuted_level2": int((pd.to_numeric(unrefuted["confidence_level"]) == 2).sum()),
            "unrefuted_clean_bh_b1_b2": int(len(b12_df)),
            "clean_ztf_and_ir_vetted": int(b1_ir.sum()),
            "clean_ztf_only_no_ir": int((~b1_ir).sum()),
            "clean_south_or_bright_ir_vetted": int(b2_ir.sum()),
            "clean_gaia_glare_only_no_ztf_no_ir": int((~b2_ir).sum()),
            "unrefuted_glare_or_mass_gap_b3": int(bucket_counts[BUCKET_GLARE_OR_MASS_GAP_NEEDING_SPECTRA]),
            "unrefuted_lpv_eb_triple_impostors_b4": int(bucket_counts[BUCKET_LPV_JITTER_EB_OR_TRIPLE_IMPOSTOR]),
            "unrefuted_spurious_moved_to_b5": int(bucket_counts[BUCKET_GAIA_DR4_REFUTED_OR_SPURIOUS_ORBIT] - len(refuted)),
            "unrefuted_note_lpv_total": int(_bool_col(unrefuted, "note_is_lpv").sum()),
            "unrefuted_neo_ir_lpv_flagged": int(_bool_col(unrefuted, "neo_lpv_or_ir_var_flag").sum()),
            "unrefuted_neo_w1_saturated": int(_bool_col(unrefuted, "neo_w1_saturated").sum()),
            "unrefuted_fails_glare_veto": int(_bool_col(unrefuted, "fails_ms_glare_veto").sum()),
            "unrefuted_m2_lower_nan": int(pd.to_numeric(unrefuted["m2_lower"], errors="coerce").isna().sum()),
            "unrefuted_mass_gap_1p4_to_3p0": int(
                (pd.to_numeric(unrefuted["m2_lower"], errors="coerce").between(1.4, 3.0, inclusive="left")).sum()
            ),
            "clean_b1_b2_rules_out_single_ms": int(_bool_col(b12_df, "rules_out_single_ms").sum()),
            "clean_b1_b2_rules_out_inner_ms_ms_triple": int(_bool_col(b12_df, "rules_out_inner_ms_ms_triple").sum()),
            "clean_b1_b2_min_glare_ratio": float(pd.to_numeric(b12_df["eff_single_ms_glare_ratio"], errors="coerce").min()),
        },
        "benchmark_refuted_level3": {
            "total_refuted": int(len(refuted)),
            "refuted_with_independent_impostor_flag": ref_with_indep_flag,
            "refuted_with_any_additional_flag": ref_with_indep_flag,
            "refuted_with_external_survey_indicator": ref_with_ext_indicator,
            "refuted_with_ztf_eclipses": ref_with_ztf_ecl,
            "refuted_gaia_or_glare_only": ref_gaia_or_glare_only,
            "external_indicator_ids": sorted(refuted.loc[ext_mask, "gaia_black_hole_candidate_id"].astype(str).tolist()),
            "gaia_or_glare_only_ids": sorted(refuted.loc[any_mask & ~ext_mask, "gaia_black_hole_candidate_id"].astype(str).tolist()),
            "refuted_reason_counts": {str(k): int(v) for k, v in refuted["refute_reason_clean"].value_counts().items()},
        },
        "joint_rv_consistency_summary": {
            "n_unrefuted_astrospectrosb1": int(len(asb_unr)),
            "status_counts": rv_status_counts,
            "b1_forced_period_testable_count": int(_bool_col(b1_df, "ztf_forced_period_tested").sum()) if "ztf_forced_period_tested" in b1_df.columns else 0,
            "follow_up_targets_csv_rows": int(len(df_clean)),
        },
        "survey_coverage": {
            "neowise_with_visits": int((pd.to_numeric(df["n_neo_visits"], errors="coerce").fillna(0) >= 6).sum()),
            "neowise_ir_vetted_unsaturated": int(neo_vetted_col.sum()),
            "neowise_w1_saturated": int(neo_sat_col.sum()),
            "neowise_vetting_status_counts": {str(k): int(v) for k, v in df["neowise_vetting_status"].value_counts().items()} if "neowise_vetting_status" in df.columns else {},
            "neowise_total_frames": int(pd.to_numeric(df["n_neo_clean_frames"], errors="coerce").fillna(0).sum()),
            "ztf_visible_dec_gt_m28": int((pd.to_numeric(df["dec"], errors="coerce") > -28.0).sum()),
            "ztf_with_ge40_epochs": int((pd.to_numeric(df["n_ztf_clean"], errors="coerce").fillna(0) >= 40).sum()),
            "ztf_saturated_bright_lt_12p5": int(_bool_col(df, "ztf_saturated_bright").sum()),
            "min_nearest_dr3_nbr_arcsec": float(pd.to_numeric(df["nearest_nbr_arcsec"], errors="coerce").min()),
            "vsx_provenance_counts": {str(k): int(v) for k, v in df["vsx_provenance"].value_counts().items()},
            "dr4_companion_table_hits": {
                "in_vari_summary": int(_bool_col(df, "in_vari_summary").sum()),
                "in_vari_classifier": int(_bool_col(df, "in_vari_classifier").sum()),
                "in_vari_lpv": int(_bool_col(df, "in_vari_lpv").sum()),
                "in_vari_eb": int(_bool_col(df, "in_vari_eb").sum()),
                "in_vari_compact_companion": int(_bool_col(df, "in_vari_compact_companion").sum()),
                "in_nss_multiple_orbits": int(_bool_col(df, "in_nss_multiple_orbits").sum()),
                "in_nss_vim_fl": int(_bool_col(df, "in_nss_vim_fl").sum()),
            },
            "companion_tables_status": p1_meta.get("companion_tables_status", {}),
            "n_companion_tables_ok": p1_meta.get("n_companion_tables_ok", 7),
            "n_companion_tables_attempted": p1_meta.get("n_companion_tables_attempted", 8),
            "download_errors": p1_meta.get("download_errors", {}),
            "utf8_mojibake_repaired_rows": p1_meta.get("utf8_mojibake_repaired_rows", 0),
        },
        "gaia_bh_level1_audit": [
            {
                "name": str(r["gaia_black_hole_name"]),
                "source_id": str(r["source_id"]),
                "solution_type": str(r["solution_type"]),
                "host_type": str(r["host_type"]),
                "period_d": float(r["period"]) if math.isfinite(float(r["period"])) else None,
                "m2_msun": float(r["m2"]) if pd.notna(r["m2"]) else None,
                "m2_lower_msun": float(r["m2_lower"]) if pd.notna(r["m2_lower"]) else None,
                "final_bucket": str(r["final_bucket"]),
                "sub_class": str(r["sub_class"]),
                "evidence_tags": str(r["evidence_tags"] or ""),
            }
            for _, r in df[pd.to_numeric(df["confidence_level"], errors="coerce").astype(int) == 1].sort_values("gaia_black_hole_name").iterrows()
        ],
    }

    PHASE2_JSON.write_text(json.dumps(sanitize_json(summary), indent=2, ensure_ascii=False, allow_nan=False), encoding="utf-8")

    print("=== Color #21 Phase 2 Summary ===")
    print(f"Total rows: {len(df)} | Unique source_ids: {df['source_id'].nunique()} | Prior overlaps: {n_overlap} | New unique: {len(df) - n_overlap}")
    print("\n5-Bucket Breakdown:")
    for b in ALL_BUCKETS:
        print(f"  {b:52s}: {bucket_counts[b]:3d}")
    print("\nLevel x Bucket:")
    for lvl in (1, 2, 3):
        d = level_cross[f"level_{lvl}"]
        print(f"  Level {lvl}: B1={d[BUCKET_CLEAN_DORMANT_BH_ZTF_VETTED]:2d} B2={d[BUCKET_DORMANT_BH_SOUTH_OR_BRIGHT]:2d} B3={d[BUCKET_GLARE_OR_MASS_GAP_NEEDING_SPECTRA]:2d} B4={d[BUCKET_LPV_JITTER_EB_OR_TRIPLE_IMPOSTOR]:2d} B5={d[BUCKET_GAIA_DR4_REFUTED_OR_SPURIOUS_ORBIT]:2d}")
    print(f"\nClean targets exported: {len(df_clean)} -> {CLEAN_TARGETS_CSV.name}")
    print(f"Refuted Level-3 rows flagged: {ref_with_indep_flag}/{len(refuted)} ({ref_with_ext_indicator} external incl. {ref_with_ztf_ecl} ZTF EB + {ref_gaia_or_glare_only} Gaia/glare-only)")
    print(f"Min nearest DR3 neighbor sep: {summary['survey_coverage']['min_nearest_dr3_nbr_arcsec']:.4f}\"")


if __name__ == "__main__":
    main()
