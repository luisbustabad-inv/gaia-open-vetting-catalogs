"""Phase 2 (Color #25): Blind 5-bucket classification, VSX validation & ledger export.

Consumes ``data/processed/c025_phase1_raw_metrics.csv`` and produces:
- ``data/processed/color25_dr4_compact_companions_master.csv`` (6,224 unique source_ids)
- ``data/processed/c025_all_6224_ledger.csv`` (compact all-sky ledger)
- ``data/processed/c025_clean_compact_candidates_targets.csv`` (B1 + B2 RV follow-up targets)
- ``data/processed/c025_nss_orbit_and_rvs_overlap_audit.csv`` (NSS/RVS dynamical overlaps)
- ``reports/c025_phase2_summary.json`` (strict RFC-8259 summary with parity & Trap #25 stats)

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

from dr4_vcc_math import (
    ALL_BUCKETS,
    BUCKET_B1_CLEAN_ZTF,
    BUCKET_B2_CLEAN_SOUTH_OR_BRIGHT,
    BUCKET_B3_ECLIPSING_OR_LUMINOUS,
    BUCKET_B4_PULSATOR_ROTATOR_UNPHYS,
    BUCKET_B5_REFUTED_BLEND_SPURIOUS,
    SAFE_NA_VALUES,
    TIER_1A,
    TIER_1B,
    TIER_1C,
    classify_c025_row,
    dumps_strict_json,
    is_true_flag,
    sanitize_json,
    to_finite_float,
    validate_gaia_source_ids,
)

C25_ROOT = Path(__file__).resolve().parents[1]
PROC_DIR = C25_ROOT / "data" / "processed"
REPORTS_DIR = C25_ROOT / "reports"
PHASE1_CSV = PROC_DIR / "c025_phase1_raw_metrics.csv"
PHASE1_JSON = PROC_DIR / "phase1_summary.json"
MASTER_CSV = PROC_DIR / "color25_dr4_compact_companions_master.csv"
LEDGER_CSV = PROC_DIR / "c025_all_6224_ledger.csv"
TARGETS_CSV = PROC_DIR / "c025_clean_compact_candidates_targets.csv"
FOLLOWUP_CSV = PROC_DIR / "c025_followup_context.csv"
OVERLAP_CSV = PROC_DIR / "c025_nss_orbit_and_rvs_overlap_audit.csv"
PHASE2_JSON = REPORTS_DIR / "c025_phase2_summary.json"


def _wilson_ci95(k: int, n: int) -> tuple[float, float]:
    if n <= 0:
        return 0.0, 0.0
    z = 1.959963984540054
    p = k / n
    den = 1.0 + z * z / n
    cen = (p + z * z / (2.0 * n)) / den
    half = z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n) / den
    return max(0.0, cen - half), min(1.0, cen + half)


def read_metrics(path: Path) -> pd.DataFrame:
    """Preserve DR3 identifiers even when a column has missing values."""
    ids = ("source_id", "solution_id", "dr3_source_id", "matched_dr3_sid", "brightest_halo_sid")
    df = pd.read_csv(
        path,
        dtype={k: str for k in ids},
        keep_default_na=False,
        na_values=SAFE_NA_VALUES,
        low_memory=False,
    )
    for col in ("dr3_source_id", "matched_dr3_sid"):
        if col in df.columns:
            values = df[col].dropna().str.strip()
            if not values.str.fullmatch(r"[0-9]+").all():
                raise ValueError(f"{col}: invalid identifier. Regenerate from exact phase 1 IDs.")
    return df


def main() -> None:
    REPORTS_DIR.mkdir(parents=True, exist_ok=True)
    df = read_metrics(PHASE1_CSV)
    df["source_id"] = df["source_id"].astype(str).str.strip()

    id_chk = validate_gaia_source_ids(df["source_id"].tolist(), allow_duplicates=False)
    if id_chk["bad_examples"] or id_chk["suspected_float64_rounding"] or id_chk["duplicate_count"] > 0:
        raise RuntimeError(f"Primary source_id hygiene failed: {id_chk}")

    if "dr3_source_id" in df.columns:
        df = df.rename(columns={"dr3_source_id": "matched_dr3_sid"})
    if "matched_dr3_sid" in df.columns:
        df["matched_dr3_sid"] = df["matched_dr3_sid"].fillna("").astype(str).str.strip().replace({"nan": "", "None": ""})
    # Guarantee zero < 0.05" neighbor self-matches.
    if "nearest_nbr_arcsec" in df.columns:
        ns = pd.to_numeric(df["nearest_nbr_arcsec"], errors="coerce")
        if bool((ns < 0.05).any()):
            raise RuntimeError(f"Detected {(ns < 0.05).sum()} <0.05\" neighbor self-matches!")

    buckets: list[str] = []
    reasons: list[str] = []
    tiers: list[str] = []
    for rec in df.to_dict(orient="records"):
        b, rsn, t = classify_c025_row(rec)
        buckets.append(b)
        reasons.append(rsn)
        tiers.append(t)

    df["final_bucket"] = buckets
    df["bucket_reason"] = reasons
    df["compact_tier"] = tiers
    df["ir_vetted"] = (
        (pd.to_numeric(df["n_neowise_visits"], errors="coerce").fillna(0) >= 6)
        & (~df["wise_saturated"].astype(bool))
    )

    # Sort deterministically by bucket priority, tier, then descending q_3sigma.
    b_ord = {b: i for i, b in enumerate(ALL_BUCKETS)}
    t_ord = {TIER_1A: 0, TIER_1B: 1, TIER_1C: 2}
    df["_bo"] = df["final_bucket"].map(b_ord)
    df["_to"] = df["compact_tier"].map(t_ord)
    df["_q3"] = pd.to_numeric(df["mod_min_mass_ratio_three_sigma"], errors="coerce").fillna(-1.0)
    df = df.sort_values(["_bo", "_to", "_q3", "source_id"], ascending=[True, True, False, True]).drop(columns=["_bo", "_to", "_q3"]).reset_index(drop=True)

    # Save master CSV.
    df.to_csv(MASTER_CSV, index=False, encoding="utf-8")

    # Compact ledger.
    ledger_cols = [
        c for c in [
            "source_id", "matched_dr3_sid", "ra", "dec", "phot_g_mean_mag", "bp_rp", "parallax",
            "period", "mod_min_mass_ratio", "mod_min_mass_ratio_one_sigma", "mod_min_mass_ratio_three_sigma",
            "gaia_a2_g", "gaia_a1_over_a2_g", "gaia_amp_bp_over_rp", "host_type", "r1_over_rl1_vcc",
            "roche_lobe_overflow", "unphysical_tidal_amplitude", "in_nss_eclipsing_binary",
            "nss_dyn_type", "nss_m2_lower", "in_vari_eb", "rvs_flat_refutes_compact",
            "rvs_flat_source", "radial_velocity_error", "rv_nb_transits", "holl23_spurious_flag",
            "n_ztf_tot", "ztf_morph_class", "ztf_period_doubled", "bls_narrow_eclipse_flag",
            "halo_reason", "n_neowise_visits", "ir_vetted",
            "vsx_name", "vsx_type", "vsx_provenance", "vsx_class_group",
            "ogle_id", "ogle_subtype",
            "final_bucket", "bucket_reason", "compact_tier",
        ] if c in df.columns
    ]
    df[ledger_cols].to_csv(LEDGER_CSV, index=False, encoding="utf-8")

    # Clean RV follow-up target list (B1 + B2).
    is_clean = df["final_bucket"].isin([BUCKET_B1_CLEAN_ZTF, BUCKET_B2_CLEAN_SOUTH_OR_BRIGHT])
    df_tgt = df.loc[is_clean].copy()
    target_cols = [
        c for c in [
            "source_id", "matched_dr3_sid", "ra", "dec", "phot_g_mean_mag", "bp_rp", "parallax", "parallax_snr",
            "period", "period_error", "mod_min_mass_ratio", "mod_min_mass_ratio_three_sigma",
            "gaia_a2_g", "gaia_amp_bp_over_rp", "host_type", "m1_est_msun", "r1_est_rsun",
            "r1_over_rl1_vcc", "a2_max_tidal_mag", "n_ztf_tot", "ztf_r2_harm", "ztf_lono_log10_fap",
            "ztf_amp_g_over_r", "ztf_amp_drift_frac", "n_neowise_visits", "ir_vetted",
            "nss_dyn_type", "nss_dyn_period_d", "nss_m2_lower", "nss_glare_luminous_veto",
            "wide_companion_kinematic_tier", "bound_wide_sep_au",
            "vsx_name", "vsx_type", "vsx_provenance", "final_bucket", "bucket_reason", "compact_tier",
        ] if c in df_tgt.columns
    ]
    df_tgt[target_cols].to_csv(TARGETS_CSV, index=False, encoding="utf-8")

    # Reproducible post-selection follow-up context table (unified column schema, zero leakage).
    contam_grps = ("VSX_INDEP_EW_EA_EB", "VSX_INDEP_PULSATOR", "VSX_INDEP_ROTATOR_LPV")
    fu = pd.DataFrame(index=df_tgt.index)
    fu["source_id"] = df_tgt["source_id"].astype(str)
    fu["matched_dr3_sid"] = df_tgt["matched_dr3_sid"].fillna("").astype(str) if "matched_dr3_sid" in df_tgt.columns else ""
    fu["final_bucket"] = df_tgt["final_bucket"].astype(str)
    fu["compact_tier"] = df_tgt["compact_tier"].astype(str)
    fu["vsx_conflict"] = (
        (df_tgt["vsx_provenance"].astype(str) == "VSX_INDEPENDENT")
        & df_tgt["vsx_class_group"].astype(str).isin(contam_grps)
    )
    fu["ogle_id"] = df_tgt["ogle_id"].fillna("").astype(str).str.strip() if "ogle_id" in df_tgt.columns else ""
    fu["ogle_subtype"] = df_tgt["ogle_subtype"].fillna("").astype(str).str.strip() if "ogle_subtype" in df_tgt.columns else ""
    fu["ogle_sep_arcsec"] = pd.to_numeric(df_tgt["ogle_sep_arcsec"], errors="coerce") if "ogle_sep_arcsec" in df_tgt.columns else float("nan")
    fu["ogle_period_d"] = pd.to_numeric(df_tgt["ogle_period_d"], errors="coerce") if "ogle_period_d" in df_tgt.columns else float("nan")
    fu["ogle_eclipsing"] = fu["ogle_subtype"].isin(["C", "NC"])
    fu["followup_flag"] = fu["vsx_conflict"] | fu["ogle_eclipsing"]
    fu["radius_gt_rl"] = pd.to_numeric(df_tgt["r1_over_rl1_vcc"], errors="coerce") > 1.0
    fu["tidal_ratio_gt_3"] = pd.to_numeric(df_tgt["obs_over_max_tidal"], errors="coerce") > 3.0
    fu.to_csv(FOLLOWUP_CSV, index=False, encoding="utf-8")

    # NSS dynamical orbit & RVS overlap table.
    has_dyn_or_rvs = (
        (df["nss_dyn_type"].fillna("").astype(str).str.strip() != "")
        | df["in_nss_masses"].astype(bool)
        | df["in_rvs_two_body_orbit"].astype(bool)
        | df["rvs_flat_refutes_compact"].astype(bool)
    )
    df_ov = df.loc[has_dyn_or_rvs].copy()
    ov_cols = [
        c for c in [
            "source_id", "ra", "dec", "phot_g_mean_mag", "period", "mod_min_mass_ratio",
            "mod_min_mass_ratio_three_sigma", "nss_dyn_type", "nss_dyn_period_d", "nss_dyn_ecc",
            "nss_dyn_period_match", "nss_combination_method", "nss_m1", "nss_m2_lower",
            "nss_fluxratio", "nss_f_ratio_eff_single", "nss_glare_luminous_veto",
            "nss_fluxratio_luminous_veto", "nss_roche_periastron_warn",
            "in_rvs_two_body_orbit", "rvs2b_period_d", "rvs2b_k1_kms",
            "radial_velocity", "radial_velocity_error", "rv_nb_transits", "rv_renormalised_gof",
            "num_selected_rv", "trimmed_range_rv", "range_rv", "std_dev_over_rms_err_rv",
            "rvs_span_used_kms", "rvs_expected_2k1_i30_kms",
            "rvs_flat_refutes_compact", "rvs_flat_source",
            "vsx_name", "vsx_type", "final_bucket", "bucket_reason",
        ] if c in df_ov.columns
    ]
    df_ov[ov_cols].to_csv(OVERLAP_CSV, index=False, encoding="utf-8")

    # Bucket counts & clean tier counts.
    bucket_counts = {b: int((df["final_bucket"] == b).sum()) for b in ALL_BUCKETS}
    assert sum(bucket_counts.values()) == len(df), "Bucket partition mismatch!"

    clean_tier_counts = {
        t: int((df_tgt["compact_tier"] == t).sum()) for t in (TIER_1A, TIER_1B, TIER_1C)
    }
    b1_df = df[df["final_bucket"] == BUCKET_B1_CLEAN_ZTF]
    b2_df = df[df["final_bucket"] == BUCKET_B2_CLEAN_SOUTH_OR_BRIGHT]
    b1_tier_counts = {t: int((b1_df["compact_tier"] == t).sum()) for t in (TIER_1A, TIER_1B, TIER_1C)}

    # Blind post-hoc VSX validation benchmark (all-sky, ZTF-analyzed, AND isolated CLEAN_ISOLATED).
    vsx_ind = df[df["vsx_provenance"] == "VSX_INDEPENDENT"].copy()
    vsx_contam = vsx_ind[vsx_ind["vsx_class_group"].isin(contam_grps)]
    n_contam_tot = int(len(vsx_contam))
    n_contam_rej = int((~vsx_contam["final_bucket"].isin([BUCKET_B1_CLEAN_ZTF, BUCKET_B2_CLEAN_SOUTH_OR_BRIGHT])).sum())
    rej_ci_lo, rej_ci_hi = _wilson_ci95(n_contam_rej, n_contam_tot)

    # ZTF-subset blind contaminant rejection (where full photometric vetting acts).
    vsx_contam_ztf = vsx_contam[pd.to_numeric(vsx_contam["n_ztf_tot"], errors="coerce").fillna(0) >= 30]
    n_cz_tot = int(len(vsx_contam_ztf))
    n_cz_rej = int((~vsx_contam_ztf["final_bucket"].isin([BUCKET_B1_CLEAN_ZTF, BUCKET_B2_CLEAN_SOUTH_OR_BRIGHT])).sum())
    cz_ci_lo, cz_ci_hi = _wilson_ci95(n_cz_rej, n_cz_tot)

    # Isolated-star morphological/physical contaminant rejection (excluding <=30" halo blends).
    vsx_contam_iso = vsx_contam[vsx_contam["halo_reason"].astype(str) == "CLEAN_ISOLATED"]
    n_ci_tot = int(len(vsx_contam_iso))
    n_ci_rej = int((~vsx_contam_iso["final_bucket"].isin([BUCKET_B1_CLEAN_ZTF, BUCKET_B2_CLEAN_SOUTH_OR_BRIGHT])).sum())
    ci_ci_lo, ci_ci_hi = _wilson_ci95(n_ci_rej, n_ci_tot)

    fu_b1 = fu[fu["final_bucket"] == BUCKET_B1_CLEAN_ZTF]
    fu_b2 = fu[fu["final_bucket"] == BUCKET_B2_CLEAN_SOUTH_OR_BRIGHT]
    b2_ztf_n = pd.to_numeric(b2_df["n_ztf_tot"], errors="coerce").fillna(0)
    followup_summary = {
        "n_targets": int(len(fu)),
        "n_ogle_matched": int((fu["ogle_id"] != "").sum()),
        "n_ogle_c": int((fu["ogle_subtype"] == "C").sum()),
        "n_ogle_nc": int((fu["ogle_subtype"] == "NC").sum()),
        "n_ogle_ell": int((fu["ogle_subtype"] == "ELL").sum()),
        "n_ogle_eclipsing": int(fu["ogle_eclipsing"].sum()),
        "n_vsx_conflict": int(fu["vsx_conflict"].sum()),
        "n_both_vsx_and_ogle_ecl": int((fu["vsx_conflict"] & fu["ogle_eclipsing"]).sum()),
        "n_followup_flagged": int(fu["followup_flag"].sum()),
        "n_b1_ogle_matched": int((fu_b1["ogle_id"] != "").sum()),
        "n_b1_ogle_eclipsing": int(fu_b1["ogle_eclipsing"].sum()),
        "n_b1_ogle_ell": int((fu_b1["ogle_subtype"] == "ELL").sum()),
        "n_b2_ogle_matched": int((fu_b2["ogle_id"] != "").sum()),
        "n_b2_ogle_eclipsing": int(fu_b2["ogle_eclipsing"].sum()),
        "n_b2_ogle_ell": int((fu_b2["ogle_subtype"] == "ELL").sum()),
        "n_b2_ztf_zero": int((b2_ztf_n == 0).sum()),
        "n_b2_ztf_1_29": int(((b2_ztf_n >= 1) & (b2_ztf_n < 30)).sum()),
        "n_b2_ztf_ge30": int((b2_ztf_n >= 30).sum()),
    }

    vsx_group_breakdown: dict[str, dict[str, int]] = {}
    for grp, gdf in vsx_ind.groupby("vsx_class_group"):
        vsx_group_breakdown[str(grp)] = {
            "total": int(len(gdf)),
            "in_b1_b2": int(gdf["final_bucket"].isin([BUCKET_B1_CLEAN_ZTF, BUCKET_B2_CLEAN_SOUTH_OR_BRIGHT]).sum()),
            "in_b3": int((gdf["final_bucket"] == BUCKET_B3_ECLIPSING_OR_LUMINOUS).sum()),
            "in_b4": int((gdf["final_bucket"] == BUCKET_B4_PULSATOR_ROTATOR_UNPHYS).sum()),
            "in_b5": int((gdf["final_bucket"] == BUCKET_B5_REFUTED_BLEND_SPURIOUS).sum()),
        }

    # Top 15 B1/B2 highlights (preferring B1 Tier 1A/1B, then B2 Tier 1A).
    top_pool = df_tgt.copy()
    top_pool["_is_b1"] = (top_pool["final_bucket"] == BUCKET_B1_CLEAN_ZTF).astype(int)
    top_pool["_q3"] = pd.to_numeric(top_pool["mod_min_mass_ratio_three_sigma"], errors="coerce").fillna(0.0)
    top_pool = top_pool.sort_values(["_is_b1", "_q3"], ascending=[False, False]).head(15)
    top_highlights: list[dict[str, Any]] = []
    for _, r in top_pool.iterrows():
        top_highlights.append({
            "source_id": str(r["source_id"]),
            "final_bucket": str(r["final_bucket"]),
            "compact_tier": str(r["compact_tier"]),
            "ra": to_finite_float(r.get("ra")),
            "dec": to_finite_float(r.get("dec")),
            "phot_g_mean_mag": to_finite_float(r.get("phot_g_mean_mag")),
            "period_d": to_finite_float(r.get("period")),
            "q_med": to_finite_float(r.get("mod_min_mass_ratio")),
            "q_3sig": to_finite_float(r.get("mod_min_mass_ratio_three_sigma")),
            "gaia_a2_g": to_finite_float(r.get("gaia_a2_g")),
            "n_ztf_tot": int(to_finite_float(r.get("n_ztf_tot")) or 0),
            "host_type": str(r.get("host_type", "")),
            "vsx_name": "" if pd.isna(r.get("vsx_name")) else str(r.get("vsx_name", "")).strip(),
            "vsx_type": "" if pd.isna(r.get("vsx_type")) else str(r.get("vsx_type", "")).strip(),
        })

    # Trap #25 empirical counts.
    p1_js = json.loads(PHASE1_JSON.read_text(encoding="utf-8")) if PHASE1_JSON.exists() else {}
    reason_counts = {str(k): int(v) for k, v in df["bucket_reason"].value_counts().head(25).items()}
    trap25_stats = {
        "n_orphans_rescued": int((~df["in_gaia_source"].astype(bool)).sum()),
        "n_in_nss_eclipsing_binary": int(df["in_nss_eclipsing_binary"].astype(bool).sum()),
        "n_in_vari_eb": int(df["in_vari_eb"].astype(bool).sum()),
        "n_in_nss_dynamical": int((df["nss_dyn_type"].fillna("").astype(str).str.strip() != "").sum()),
        "n_in_nss_masses": int(df["in_nss_masses"].astype(bool).sum()),
        "n_in_nss_masses_m2_ge_1p2": int((pd.to_numeric(df["nss_m2_lower"], errors="coerce") >= 1.2).sum()),
        "n_nss_glare_or_fluxratio_vetoed": int((df["nss_glare_luminous_veto"].astype(bool) | df["nss_fluxratio_luminous_veto"].astype(bool)).sum()),
        "n_in_rvs_two_body_orbit": int(df["in_rvs_two_body_orbit"].astype(bool).sum()),
        "n_in_nss_acceleration": int(df["in_nss_acceleration"].astype(bool).sum()),
        "n_roche_lobe_overflow": int(df["roche_lobe_overflow"].astype(bool).sum()) if "roche_lobe_overflow" in df.columns else 0,
        "n_unphysical_tidal_amplitude": int(df["unphysical_tidal_amplitude"].astype(bool).sum()),
        "n_rvs_flat_refutes_compact": int(df["rvs_flat_refutes_compact"].astype(bool).sum()),
        "n_rvs_gaia_source_flat": int((df["rvs_flat_source"].astype(str) == "GAIA_SOURCE_FLAT_RV").sum()) if "rvs_flat_source" in df.columns else 0,
        "n_holl23_spurious": int(df["holl23_spurious_flag"].astype(bool).sum()),
        "n_phot_g_scanangle_spurious": int((pd.to_numeric(df["phot_g_scanangle_sig24"], errors="coerce") >= 5.0).sum()) if "phot_g_scanangle_sig24" in df.columns else 0,
        "n_ztf_irregular_moved_b5": int((df["bucket_reason"].astype(str) == "ZTF_IRREGULAR_OR_UNCONFIRMED").sum()),
        "n_ztf_bls_narrow_eclipse": int(df["bls_narrow_eclipse_flag"].astype(bool).sum()),
        "n_ztf_period_doubled": int(df["ztf_period_doubled"].astype(bool).sum()),
        "n_halo_flagged": int((~df["halo_reason"].astype(str).isin(["", "CLEAN", "CLEAN_ISOLATED"])).sum()),
        "n_wide_bound_le_1x_vesc": int((df["wide_companion_kinematic_tier"].astype(str) == "BOUND_LE_1X_VESC").sum()),
        "n_wide_marginal_1_2x_vesc": int((df["wide_companion_kinematic_tier"].astype(str) == "MARGINAL_1_TO_2X_VESC").sum()),
        "n_wise_saturated": int(df["wise_saturated"].astype(bool).sum()),
        "n_ir_vetted": int(df["ir_vetted"].astype(bool).sum()),
        "n_ogle_all_6224_matches": int((df["ogle_id"].fillna("").astype(str).str.strip() != "").sum()) if "ogle_id" in df.columns else 0,
        "gaia_a2s_zero_fraction_g": float((pd.to_numeric(df["gaia_a2s_abs_g"], errors="coerce") < 1e-10).mean()),
    }

    summary = {
        "catalog_id": "c025",
        "version": "1.0",
        "seed_table": "gaiadr4.vari_compact_companion",
        "n_total": int(len(df)),
        "n_unique_source_id": int(df["source_id"].nunique()),
        "n_ztf_analyzed_ge30": int((pd.to_numeric(df["n_ztf_tot"], errors="coerce").fillna(0) >= 30).sum()),
        "ztf_download_errors": int(p1_js.get("ztf_download_errors", 0)),
        "bucket_counts": bucket_counts,
        "clean_b1_b2_total": int(len(df_tgt)),
        "clean_b1_b2_unlisted_vsx": int((df_tgt["vsx_provenance"] != "VSX_INDEPENDENT").sum()),
        "clean_tier_counts_b1_b2": clean_tier_counts,
        "b1_tier_counts": b1_tier_counts,
        "n_nss_and_rvs_overlap_rows": int(len(df_ov)),
        "vsx_independent_total": int(len(vsx_ind)),
        "vsx_gaia_auto_total": int((df["vsx_provenance"] == "VSX_GAIA_AUTO").sum()),
        "blind_vsx_contam_rejection": {
            "all_sky_rejected": n_contam_rej,
            "all_sky_total": n_contam_tot,
            "all_sky_rate": float(n_contam_rej / n_contam_tot) if n_contam_tot > 0 else 0.0,
            "all_sky_wilson95_low": float(rej_ci_lo),
            "all_sky_wilson95_high": float(rej_ci_hi),
            "ztf_subset_rejected": n_cz_rej,
            "ztf_subset_total": n_cz_tot,
            "ztf_subset_rate": float(n_cz_rej / n_cz_tot) if n_cz_tot > 0 else 0.0,
            "ztf_subset_wilson95_low": float(cz_ci_lo),
            "ztf_subset_wilson95_high": float(cz_ci_hi),
            "isolated_rejected": n_ci_rej,
            "isolated_total": n_ci_tot,
            "isolated_rate": float(n_ci_rej / n_ci_tot) if n_ci_tot > 0 else 0.0,
            "isolated_wilson95_low": float(ci_ci_lo),
            "isolated_wilson95_high": float(ci_ci_hi),
        },
        "followup_context_summary": followup_summary,
        "vsx_group_breakdown": vsx_group_breakdown,
        "trap25_stats": trap25_stats,
        "top_bucket_reasons": reason_counts,
        "top_highlights": top_highlights,
    }
    PHASE2_JSON.write_text(dumps_strict_json(sanitize_json(summary)), encoding="utf-8")
    print(f"[Phase 2] Saved master={len(df):,}, targets={len(df_tgt):,}, followup={len(fu):,}, overlaps={len(df_ov):,}")
    print(f"  Buckets: {bucket_counts}")
    print(f"  Blind VSX contam rej (all): {n_contam_rej}/{n_contam_tot} ({100*summary['blind_vsx_contam_rejection']['all_sky_rate']:.1f}%)")
    print(f"  Blind VSX contam rej (ZTF): {n_cz_rej}/{n_cz_tot} ({100*summary['blind_vsx_contam_rejection']['ztf_subset_rate']:.1f}%)")
    print(f"  Blind VSX contam rej (iso): {n_ci_rej}/{n_ci_tot} ({100*summary['blind_vsx_contam_rejection']['isolated_rate']:.1f}%)")


if __name__ == "__main__":
    main()
