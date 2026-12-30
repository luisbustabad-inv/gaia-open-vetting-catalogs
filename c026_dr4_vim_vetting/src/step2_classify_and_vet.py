"""Phase 2 (Color #26): Strictly blind 5-bucket classification, ledgers & VSX validation.

Produces:
- ``data/processed/color26_dr4_vim_vetting_master.csv`` (3,775 rows, full schema)
- ``data/processed/c026_all_3775_ledger.csv`` (concise all-sky audit ledger)
- ``data/processed/c026_clean_hierarchical_triples_and_binaries.csv`` (B1+B2+B3 targets)
- ``data/processed/c026_viml_orbital_and_unbound_audit.csv`` (all 934 VIML solutions)
- ``reports/c026_phase2_summary.json`` (exact counts, Trap #26 stats & blind VSX matrix)

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import json
import math
import re
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

SRC_DIR = Path(__file__).resolve().parent
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from dr4_vim_math import (
    ALL_BUCKETS,
    BUCKET_B1_TRIPLE_EB,
    BUCKET_B2_PULS_LPV,
    BUCKET_B3_OTHER_YSO,
    BUCKET_B4_RESOLVED_OR_BORDERLINE,
    BUCKET_B5_REFUTED,
    SAFE_NA_VALUES,
    classify_c026_vim,
    classify_vsx_vim,
    dumps_strict_json,
    evaluate_nss_resolved_pair_kinematics,
    is_true_flag,
    parse_nss_rp_physical_flags,
    sanitize_json,
    to_finite_float,
    validate_gaia_source_ids,
)

C26_ROOT = Path(__file__).resolve().parents[1]
PROC_DIR = C26_ROOT / "data" / "processed"
REP_DIR = C26_ROOT / "reports"

PHASE1_CSV = PROC_DIR / "c026_phase1_raw_metrics.csv"
PHASE1_JSON = PROC_DIR / "phase1_summary.json"
MASTER_CSV = PROC_DIR / "color26_dr4_vim_vetting_master.csv"
LEDGER_CSV = PROC_DIR / "c026_all_3775_ledger.csv"
CLEAN_CSV = PROC_DIR / "c026_clean_hierarchical_triples_and_binaries.csv"
VIML_CSV = PROC_DIR / "c026_viml_orbital_and_unbound_audit.csv"
PHASE2_JSON = REP_DIR / "c026_phase2_summary.json"

STR_ID_COLS = (
    "source_id", "solution_id", "matched_dr3_sid",
    "brightest_halo_sid", "nearest_nb_sid", "closest_blend_sid", "nss_rp_partner_sid",
)


def _clean_id_str(series: pd.Series) -> pd.Series:
    return series.fillna("").astype(str).str.strip().map(
        lambda x: "" if x in ("nan", "None") else re.sub(r"\.0$", "", x)
    )


def _median_or_none(series: pd.Series) -> float | None:
    vals = pd.to_numeric(series, errors="coerce").to_numpy(dtype=np.float64)
    vals = vals[np.isfinite(vals)]
    return float(np.median(vals)) if len(vals) > 0 else None


def main() -> None:
    if not PHASE1_CSV.exists():
        raise FileNotFoundError(f"Missing {PHASE1_CSV}; run step1 first.")
    p1_sum = json.loads(PHASE1_JSON.read_text(encoding="utf-8")) if PHASE1_JSON.exists() else {}
    df = pd.read_csv(
        PHASE1_CSV,
        dtype={c: str for c in STR_ID_COLS},
        keep_default_na=False,
        na_values=SAFE_NA_VALUES,
        low_memory=False,
    )
    for c in STR_ID_COLS:
        if c in df.columns:
            df[c] = _clean_id_str(df[c])

    # Strictly validate primary source_ids before doing anything.
    id_res = validate_gaia_source_ids(df["source_id"].tolist())
    if not id_res["valid"]:
        raise ValueError(f"Corrupt primary source_ids detected: {id_res}")
    if df["source_id"].nunique() != len(df):
        raise ValueError("Duplicate source_ids detected in Phase 1 output!")

    # Normalize Phase 1 columns cleanly:
    # 1. UNKNOWN_NEIGHBOR_DATA -> CLEAN_ISOLATED (missing neighbor G_mag != bright halo glare).
    df["halo_reason"] = df["halo_reason"].fillna("CLEAN_ISOLATED").astype(str).map(
        lambda x: "CLEAN_ISOLATED" if x.strip() in ("", "CLEAN", "UNKNOWN_NEIGHBOR_DATA") else x.strip()
    )
    # 2. Convert nss_resolved_pair separation (mas -> arcsec) and compute kinematic binding status.
    rp_kin_rows = []
    for r in df.to_dict(orient="records"):
        if is_true_flag(r.get("in_nss_resolved_pair")):
            rp_kin_rows.append(
                evaluate_nss_resolved_pair_kinematics(
                    solution_type=str(r.get("nss_rp_solution_type", "") or ""),
                    sep_raw=to_finite_float(r.get("nss_rp_sep_arcsec")),
                    sep_au=to_finite_float(r.get("nss_rp_sep_au")),
                    pmra_diff=to_finite_float(r.get("nss_rp_pmra_diff")),
                    pmdec_diff=to_finite_float(r.get("nss_rp_pmdec_diff")),
                    plx_mas=to_finite_float(r.get("plx_used_mas")),
                )
            )
        else:
            rp_kin_rows.append({
                "nss_rp_sep_arcsec": float("nan"),
                "nss_rp_dpm_masyr": float("nan"),
                "nss_rp_v_rel_kms": float("nan"),
                "nss_rp_v_esc_kms": float("nan"),
                "nss_rp_kinematic_status": "NONE",
            })
    df["nss_rp_sep_arcsec"] = [x["nss_rp_sep_arcsec"] for x in rp_kin_rows]
    df["nss_rp_dpm_masyr"] = [x["nss_rp_dpm_masyr"] for x in rp_kin_rows]
    df["nss_rp_v_rel_kms"] = [x["nss_rp_v_rel_kms"] for x in rp_kin_rows]
    df["nss_rp_v_esc_kms"] = [x["nss_rp_v_esc_kms"] for x in rp_kin_rows]
    df["nss_rp_kinematic_status"] = [x["nss_rp_kinematic_status"] for x in rp_kin_rows]

    # 2b. Parse DR4 nss_resolved_pair.physical_flags tuples cleanly and sync resolved physical pair
    # & ambiguous close <=2.5" neighbor blend flags from cached DR3 halo metrics.
    rp_parsed_list = [parse_nss_rp_physical_flags(v) for v in df.get("nss_rp_physical_flag", pd.Series([""] * len(df)))]
    df["nss_rp_physical_bool"] = ["" if p["scalar_bool"] is None else p["scalar_bool"] for p in rp_parsed_list]
    df["nss_rp_any_param_flag"] = [bool(p["any_flag_true"]) for p in rp_parsed_list]

    in_rp_b = df["in_nss_resolved_pair"].map(is_true_flag)
    rp_sep_v = pd.to_numeric(df["nss_rp_sep_arcsec"], errors="coerce")
    rp_bound_close = in_rp_b & df["nss_rp_kinematic_status"].isin(["BOUND_FIXED", "BOUND_LINEAR"]) & (rp_sep_v.isna() | (rp_sep_v <= 2.5))
    df["resolved_physical_vim_pair_flag"] = df["resolved_physical_vim_pair_flag"].map(is_true_flag) | rp_bound_close

    nb_sep = pd.to_numeric(df.get("nearest_nb_sep_arcsec"), errors="coerce")
    nb_g = pd.to_numeric(df.get("nearest_nb_g"), errors="coerce")
    g0_v = pd.to_numeric(df.get("phot_g_mean_mag"), errors="coerce")
    nb_dg = nb_g - g0_v
    nb_pad = pd.to_numeric(df.get("nearest_nb_vim_pa_diff_deg"), errors="coerce")
    nb_comov = df.get("nearest_nb_comoving_physical", pd.Series([False] * len(df))).map(is_true_flag)
    close_unb_b = df["close_unbound_blend_flag"].map(is_true_flag)
    close_ambig_prev = df.get("close_ambiguous_blend_flag", pd.Series([False] * len(df))).map(is_true_flag)
    close_ambig_sync = (
        (~close_unb_b)
        & (~nb_comov)
        & (nb_sep <= 2.5)
        & (nb_dg <= 4.0)
        & ((nb_pad <= 25.0) | (nb_dg <= 2.5))
    )
    df["close_ambiguous_blend_flag"] = (close_ambig_prev | close_ambig_sync) & (~close_unb_b)

    # 2c. Re-apply post-blind VSX classification regexes (NEVER used in blind classifier)
    # so cached vsx_matches_c026.csv always reflects clean word-boundary groupings.
    vsx_names = df.get("vsx_name", pd.Series([""] * len(df))).fillna("").astype(str)
    vsx_types = df.get("vsx_type", pd.Series([""] * len(df))).fillna("").astype(str)
    vsx_recls = [
        classify_vsx_vim(nm, vt) if (nm.strip() or vt.strip()) else ("", "")
        for nm, vt in zip(vsx_names, vsx_types)
    ]
    df["vsx_provenance"] = [p for p, _ in vsx_recls]
    df["vsx_class_group"] = [g for _, g in vsx_recls]

    # 3. Compute VIML short-timescale linear-approximation diagnostic flag (< 1 yr).
    sol_u = df["solution_type"].astype(str).str.upper()
    dvim_snr_s = pd.to_numeric(df["dvim_r_snr"], errors="coerce")
    tau_s = pd.to_numeric(df["viml_timescale_yr"], errors="coerce")
    df["viml_linear_breakdown_flag"] = (sol_u == "VIML") & (dvim_snr_s >= 5.0) & (tau_s < 1.0)
    df["ztf_var_confirmed"] = df["ztf_var_confirmed"].map(is_true_flag)

    # Strictly blind classification (ZERO VSX leakage).
    df = df.copy()
    cls_rows = [classify_c026_vim(r) for r in df.to_dict(orient="records")]
    df = pd.concat(
        [
            df.drop(columns=[c for c in ("final_bucket", "sub_tier", "veto_reasons", "priority_score") if c in df.columns]),
            pd.DataFrame(
                {
                    "final_bucket": [c["final_bucket"] for c in cls_rows],
                    "sub_tier": [c["sub_tier"] for c in cls_rows],
                    "veto_reasons": [c["veto_reasons"] for c in cls_rows],
                },
                index=df.index,
            ),
        ],
        axis=1,
    )

    # Convenience priority score for clean targets (higher = stronger candidate).
    vim_snr = pd.to_numeric(df["vim_r_snr"], errors="coerce").fillna(0.0)
    dvim_snr = pd.to_numeric(df["dvim_r_snr"], errors="coerce").fillna(0.0)
    ztf_bonus = df["ztf_var_confirmed"].map(is_true_flag).astype(float) * 10.0
    p_match_bonus = df["ztf_period_matches_gaia"].map(is_true_flag).astype(float) * 10.0
    viml_bonus = ((df["solution_type"].astype(str).str.upper() == "VIML") & (dvim_snr >= 5.0)).astype(float) * 15.0
    df["priority_score"] = (vim_snr.clip(0.0, 100.0) + dvim_snr.clip(0.0, 50.0) + ztf_bonus + p_match_bonus + viml_bonus).round(2)

    # Save master CSV.
    PROC_DIR.mkdir(parents=True, exist_ok=True)
    REP_DIR.mkdir(parents=True, exist_ok=True)
    df = df.sort_values("source_id").reset_index(drop=True)
    df.to_csv(MASTER_CSV, index=False, encoding="utf-8", lineterminator="\n")

    # Concise all-3,775 ledger.
    ledger_cols = [
        "source_id", "solution_type", "ra", "dec", "b", "phot_g_mean_mag", "bp_rp",
        "mg0_mag", "bp_rp0_mag", "parallax", "parallax_error", "plx_snr",
        "vim_r_mas", "vim_r_snr", "vim_pa_deg", "a_min_au",
        "dvim_r_masyr", "dvim_r_snr", "m_vim_min_3sig_msun", "viml_unbound_flag",
        "significance", "tuwe", "efficiency", "flags", "phot_variable_flag",
        "in_vari_eb", "in_nss_two_body_orbit", "in_nss_resolved_pair", "nss_rp_sep_arcsec",
        "nss_rp_kinematic_status", "in_nss_masses",
        "in_vari_lpv", "in_vari_cepheid", "in_vari_rrlyrae", "in_vari_yso", "in_qso_candidates",
        "spurious_vim_flag", "halo_reason", "halo_is_physical_wide_companion",
        "close_unbound_blend_flag", "close_pa_aligned_blend_flag", "close_ambiguous_blend_flag", "nearest_nb_sep_arcsec",
        "nearest_nb_vim_pa_diff_deg", "n_neowise_visits", "neowise_ir_lpv_flag",
        "ztf_analyzed", "ztf_n_total", "ztf_var_confirmed", "ztf_flat_refutation",
        "ztf_amp_g_over_r", "ztf_chromatic_class", "ztf_period_matches_gaia",
        "vsx_name", "vsx_type", "vsx_provenance", "vsx_class_group",
        "final_bucket", "sub_tier", "veto_reasons", "priority_score",
    ]
    ledger_keep = [c for c in ledger_cols if c in df.columns]
    df[ledger_keep].to_csv(LEDGER_CSV, index=False, encoding="utf-8", lineterminator="\n")

    # Clean targets (B1 + B2 + B3).
    clean_mask = df["final_bucket"].isin([BUCKET_B1_TRIPLE_EB, BUCKET_B2_PULS_LPV, BUCKET_B3_OTHER_YSO])
    df_clean = df.loc[clean_mask, ledger_keep].sort_values(
        ["final_bucket", "priority_score", "vim_r_snr"], ascending=[True, False, False]
    ).reset_index(drop=True)
    df_clean.to_csv(CLEAN_CSV, index=False, encoding="utf-8", lineterminator="\n")

    # VIML linear-derivative audit table (all 934).
    viml_mask = df["solution_type"].astype(str).str.upper() == "VIML"
    viml_cols = [
        "source_id", "ra", "dec", "phot_g_mean_mag", "bp_rp", "plx_used_mas", "plx_snr",
        "vim_r_mas", "vim_r_err_mas", "vim_r_snr", "vim_pa_deg", "a_min_au",
        "dvim_r_masyr", "dvim_r_err_masyr", "dvim_r_snr", "viml_angle_deg", "viml_timescale_yr",
        "m_vim_min_msun", "m_vim_min_3sig_msun", "viml_unbound_flag", "viml_linear_breakdown_flag",
        "tuwe", "significance", "flags", "in_vari_eb", "in_vari_lpv", "in_nss_resolved_pair",
        "spurious_vim_flag", "close_unbound_blend_flag", "ztf_chromatic_class",
        "vsx_name", "vsx_type", "vsx_provenance", "final_bucket", "veto_reasons",
    ]
    viml_keep = [c for c in viml_cols if c in df.columns]
    df_viml = df.loc[viml_mask, viml_keep].sort_values("m_vim_min_3sig_msun", ascending=False).reset_index(drop=True)
    df_viml.to_csv(VIML_CSV, index=False, encoding="utf-8", lineterminator="\n")

    # Summary statistics.
    bucket_counts = {b: int((df["final_bucket"] == b).sum()) for b in ALL_BUCKETS}
    sub_tier_counts = {str(k): int(v) for k, v in df["sub_tier"].value_counts().to_dict().items()}

    # Individual veto-reason counts inside B5 & B4.
    b5_reason_counts: dict[str, int] = {}
    for s in df.loc[df["final_bucket"] == BUCKET_B5_REFUTED, "veto_reasons"].fillna("").astype(str):
        for tok in s.split("|"):
            tok = tok.strip()
            if tok:
                b5_reason_counts[tok] = b5_reason_counts.get(tok, 0) + 1
    b5_reason_counts = dict(sorted(b5_reason_counts.items(), key=lambda kv: -kv[1]))

    b4_reason_counts: dict[str, int] = {}
    for s in df.loc[df["final_bucket"] == BUCKET_B4_RESOLVED_OR_BORDERLINE, "veto_reasons"].fillna("").astype(str):
        for tok in s.split("|"):
            tok = tok.strip()
            if tok:
                b4_reason_counts[tok] = b4_reason_counts.get(tok, 0) + 1
    b4_reason_counts = dict(sorted(b4_reason_counts.items(), key=lambda kv: -kv[1]))

    # Independent VSX validation matrix (post-blind ONLY).
    vsx_indep = df[df["vsx_provenance"].fillna("") == "VSX_INDEPENDENT"].copy()
    vsx_matrix: dict[str, dict[str, int]] = {}
    for grp, gdf in vsx_indep.groupby(vsx_indep["vsx_class_group"].fillna("NONE")):
        vsx_matrix[str(grp)] = {b: int((gdf["final_bucket"] == b).sum()) for b in ALL_BUCKETS}

    # PA-alignment empirical checks.
    rp_sub = df[df["in_nss_resolved_pair"].map(is_true_flag)].copy()
    bl_sub = df[df["close_unbound_blend_flag"].map(is_true_flag)].copy()
    ipd_sub = df[pd.to_numeric(df["vim_ipd_pa_diff_deg"], errors="coerce").notna()].copy()

    # Chromatic ZTF classes across clean buckets.
    ztf_sub = df[df["ztf_analyzed"].map(is_true_flag)].copy()
    chrom_counts = {str(k): int(v) for k, v in ztf_sub["ztf_chromatic_class"].fillna("NO_DUAL_BAND").value_counts().to_dict().items()}
    chrom_clean_counts = {str(k): int(v) for k, v in ztf_sub.loc[ztf_sub["final_bucket"].isin([BUCKET_B1_TRIPLE_EB, BUCKET_B2_PULS_LPV, BUCKET_B3_OTHER_YSO]), "ztf_chromatic_class"].fillna("NO_DUAL_BAND").value_counts().to_dict().items()}

    # VIML stats
    viml_df = df[viml_mask].copy()
    dvim_snr_v = pd.to_numeric(viml_df["dvim_r_snr"], errors="coerce")
    m3_v = pd.to_numeric(viml_df["m_vim_min_3sig_msun"], errors="coerce")

    # Clean unlisted in independent VSX.
    clean_df = df[clean_mask].copy()
    n_clean_unlisted_vsx = int((clean_df["vsx_provenance"].fillna("") != "VSX_INDEPENDENT").sum())

    # nss_masses overlap stats.
    nm_sub = df[df["in_nss_masses"].map(is_true_flag)].copy()
    n_nm_dark = int(nm_sub["nss_masses_dark_cand"].map(is_true_flag).sum())
    n_nm_glare = int(nm_sub["nss_masses_glare_veto"].map(is_true_flag).sum())

    # EB recovery in clean B1 among VSX independent EBs.
    eb_vsx = vsx_indep[vsx_indep["vsx_class_group"] == "EB_EA_EB_EW"]
    eb_vsx_clean = eb_vsx[eb_vsx["final_bucket"].isin([BUCKET_B1_TRIPLE_EB, BUCKET_B2_PULS_LPV, BUCKET_B3_OTHER_YSO])]

    summary: dict[str, Any] = {
        "catalog": "c026_dr4_vim_vetting",
        "version": "1.0",
        "n_total": int(len(df)),
        "n_unique_source_id": int(df["source_id"].nunique()),
        "n_vimf": int((df["solution_type"].astype(str).str.upper() == "VIMF").sum()),
        "n_viml": int(viml_mask.sum()),
        "bucket_counts": bucket_counts,
        "sub_tier_counts": sub_tier_counts,
        "n_clean_total": int(clean_mask.sum()),
        "n_clean_unlisted_vsx_indep": n_clean_unlisted_vsx,
        "b5_veto_reason_counts": b5_reason_counts,
        "b4_reason_counts": b4_reason_counts,
        "trap26_stats": {
            "n_in_vari_eb": int(df["in_vari_eb"].map(is_true_flag).sum()),
            "pct_in_vari_eb": round(100.0 * float(df["in_vari_eb"].map(is_true_flag).sum()) / len(df), 2),
            "n_non_variable_flag": int((df["phot_variable_flag"].astype(str).str.upper() == "NON_VARIABLE").sum()),
            "n_flags_eq_1": int((pd.to_numeric(df["flags"], errors="coerce") == 1).sum()),
            "n_tuwe_rescaled": int(df["tuwe_uncertainty_rescaled"].map(is_true_flag).sum()),
            "n_spurious_vim": int(df["spurious_vim_flag"].map(is_true_flag).sum()),
            "n_spurious_phot": int(df["spurious_phot_scanangle_flag"].map(is_true_flag).sum()),
            "n_spurious_astro": int(df["spurious_astro_scanangle_flag"].map(is_true_flag).sum()),
            "n_close_unbound_blend": int(df["close_unbound_blend_flag"].map(is_true_flag).sum()),
            "n_close_pa_aligned_blend": int(df["close_pa_aligned_blend_flag"].map(is_true_flag).sum()),
            "n_close_ambiguous_blend": int(df["close_ambiguous_blend_flag"].map(is_true_flag).sum()),
            "n_halo_flagged_raw": int(df["halo_reason"].fillna("CLEAN_ISOLATED").astype(str).isin(["GAIA_WING_BLEND_6ARC", "BRIGHT_STAR_HALO_GLARE_30ARC", "BRIGHT_HALO_10ARCSEC"]).sum()),
            "n_halo_2p5_raw": int((df["halo_reason"].fillna("CLEAN_ISOLATED").astype(str) == "GAIA_NEIGHBOR_BLEND_2P5ARC").sum()),
            "n_halo_rescued_physical_wide": int((df["halo_reason"].fillna("CLEAN_ISOLATED").astype(str).isin(["GAIA_WING_BLEND_6ARC", "BRIGHT_STAR_HALO_GLARE_30ARC", "BRIGHT_HALO_10ARCSEC"]) & df["halo_is_physical_wide_companion"].map(is_true_flag)).sum()),
            "n_halo_2p5_comoving_physical": int(((df["halo_reason"].fillna("CLEAN_ISOLATED").astype(str) == "GAIA_NEIGHBOR_BLEND_2P5ARC") & df["halo_is_physical_wide_companion"].map(is_true_flag)).sum()),
            "n_in_nss_resolved_pair": int(len(rp_sub)),
            "n_nss_rp_bound_fixed": int((rp_sub["nss_rp_kinematic_status"] == "BOUND_FIXED").sum()),
            "n_nss_rp_bound_linear": int((rp_sub["nss_rp_kinematic_status"] == "BOUND_LINEAR").sum()),
            "n_nss_rp_unbound_optical": int((rp_sub["nss_rp_kinematic_status"] == "UNBOUND_OPTICAL").sum()),
            "n_nss_rp_close_le2p5": int((pd.to_numeric(rp_sub["nss_rp_sep_arcsec"], errors="coerce") <= 2.5).sum()),
            "median_pa_diff_nss_rp_deg": _median_or_none(rp_sub["vim_rp_pa_diff_deg"]),
            "median_pa_diff_close_unbound_deg": _median_or_none(bl_sub["closest_blend_vim_pa_diff_deg"]),
            "median_pa_diff_ipd_deg": _median_or_none(ipd_sub["vim_ipd_pa_diff_deg"]),
            "median_pa_diff_ipd_strong_deg": _median_or_none(ipd_sub.loc[pd.to_numeric(ipd_sub["ipd_gof_harmonic_amplitude"], errors="coerce") >= 0.20, "vim_ipd_pa_diff_deg"]),
            "n_ipd_pa_tested": int(len(ipd_sub)),
            "n_ipd_strong_tested": int((pd.to_numeric(ipd_sub["ipd_gof_harmonic_amplitude"], errors="coerce") >= 0.20).sum()),
            "n_in_qso_candidates": int(df["in_qso_candidates"].map(is_true_flag).sum()),
            "n_qso_galactic_plx_ge_10": int((df["in_qso_candidates"].map(is_true_flag) & (pd.to_numeric(df["plx_snr"], errors="coerce") >= 10.0)).sum()),
            "n_in_vari_agn": int(df["in_vari_agn"].map(is_true_flag).sum()),
            "n_in_vari_lpv": int(df["in_vari_lpv"].map(is_true_flag).sum()),
            "n_in_vari_cepheid": int(df["in_vari_cepheid"].map(is_true_flag).sum()),
            "n_in_vari_rrlyrae": int(df["in_vari_rrlyrae"].map(is_true_flag).sum()),
            "n_in_vari_yso": int(df["in_vari_yso"].map(is_true_flag).sum()),
            "n_in_nss_multiplicity": int(df["in_nss_multiplicity"].map(is_true_flag).sum()),
            "n_in_nss_two_body_orbit": int(df["in_nss_two_body_orbit"].map(is_true_flag).sum()),
            "n_in_nss_masses": int(len(nm_sub)),
            "n_nss_masses_m2lower_ge_1p2": n_nm_dark,
            "n_nss_masses_glare_vetoed": n_nm_glare,
            "n_galactic_plane_b_lt_10": int((pd.to_numeric(df["b"], errors="coerce").abs() < 10.0).sum()),
            "n_galactic_plane_b_lt_5": int((pd.to_numeric(df["b"], errors="coerce").abs() < 5.0).sum()),
        },
        "viml_stats": {
            "n_viml": int(len(viml_df)),
            "n_dvim_snr_ge_5": int((dvim_snr_v >= 5.0).sum()),
            "n_dvim_snr_ge_10": int((dvim_snr_v >= 10.0).sum()),
            "n_viml_unbound_flag": int(viml_df["viml_unbound_flag"].map(is_true_flag).sum()),
            "n_viml_linear_breakdown": int(viml_df["viml_linear_breakdown_flag"].map(is_true_flag).sum()),
            "max_m_vim_min_msun": float(pd.to_numeric(viml_df["m_vim_min_msun"], errors="coerce").max()),
            "max_m_vim_min_3sig_msun": float(m3_v.max()),
            "median_m_vim_min_msun": _median_or_none(viml_df["m_vim_min_msun"]),
            "median_m_vim_min_3sig_msun": _median_or_none(m3_v),
            "median_viml_angle_deg": _median_or_none(viml_df["viml_angle_deg"]),
            "median_viml_timescale_yr": _median_or_none(viml_df["viml_timescale_yr"]),
        },
        "ztf_and_ir_stats": {
            "n_ztf_visible_ge12p5": p1_sum.get("n_ztf_visible_ge12p5", 0),
            "n_ztf_dl_errors": p1_sum.get("n_ztf_dl_errors", 0),
            "n_ztf_analyzed_ge30": int(len(ztf_sub)),
            "n_ztf_var_confirmed": int(ztf_sub["ztf_var_confirmed"].map(is_true_flag).sum()),
            "n_ztf_flat_refutation": int(ztf_sub["ztf_flat_refutation"].map(is_true_flag).sum()),
            "n_ztf_period_matches_gaia": int(ztf_sub["ztf_period_matches_gaia"].map(is_true_flag).sum()),
            "ztf_chromatic_counts_all": chrom_counts,
            "ztf_chromatic_counts_clean": chrom_clean_counts,
            "n_allwise_matches": int(pd.to_numeric(df.get("allwise_w1"), errors="coerce").notna().sum()),
            "n_neowise_ge6_visits": int((pd.to_numeric(df.get("n_neowise_visits"), errors="coerce") >= 6).sum()),
            "n_neowise_ir_lpv_flag": int(df["neowise_ir_lpv_flag"].map(is_true_flag).sum()),
            "n_wise_saturated": int(df["wise_saturated"].map(is_true_flag).sum()),
        },
        "vsx_validation": {
            "n_vsx_total": int(df["vsx_provenance"].fillna("").isin(["VSX_INDEPENDENT", "VSX_GAIA_AUTO", "VSX_GAIA_ALERT", "VSX_GAIA_DERIVED"]).sum()),
            "n_vsx_independent": int(len(vsx_indep)),
            "n_vsx_gaia_derived": int(df["vsx_provenance"].fillna("").isin(["VSX_GAIA_AUTO", "VSX_GAIA_ALERT", "VSX_GAIA_DERIVED"]).sum()),
            "matrix_by_group": vsx_matrix,
            "n_vsx_indep_eb": int(len(eb_vsx)),
            "n_vsx_indep_eb_in_b1": int((eb_vsx["final_bucket"] == BUCKET_B1_TRIPLE_EB).sum()),
            "n_vsx_indep_eb_in_clean": int(len(eb_vsx_clean)),
        },
    }

    with PHASE2_JSON.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write(dumps_strict_json(sanitize_json(summary), indent=2) + "\n")

    print("=== Color #26 Phase 2 Summary ===")
    print(f"Total VIMs: {summary['n_total']:,} (unique={summary['n_unique_source_id']:,}, VIMF={summary['n_vimf']:,}, VIML={summary['n_viml']:,})")
    print("5-Bucket Counts:")
    for b in ALL_BUCKETS:
        n = bucket_counts[b]
        print(f"  {b:46s}: {n:5d} ({100.0*n/len(df):5.1f}%)")
    print("Sub-tiers:", sub_tier_counts)
    print("B5 Veto Reasons:", b5_reason_counts)
    print("B4 Reasons:", b4_reason_counts)
    print("Trap #26:", json.dumps(summary["trap26_stats"], indent=2))
    print("VIML stats:", json.dumps(summary["viml_stats"], indent=2))
    print("ZTF/IR stats:", json.dumps(summary["ztf_and_ir_stats"], indent=2))
    print(f"VSX indep={len(vsx_indep):,}, EB_in_B1={summary['vsx_validation']['n_vsx_indep_eb_in_b1']}/{len(eb_vsx)}, EB_in_clean={len(eb_vsx_clean)}/{len(eb_vsx)}")
    for grp, bm in vsx_matrix.items():
        tot = sum(bm.values())
        print(f"  VSX {grp:18s} (N={tot:4d}): B1={bm[BUCKET_B1_TRIPLE_EB]:4d} B2={bm[BUCKET_B2_PULS_LPV]:3d} B3={bm[BUCKET_B3_OTHER_YSO]:3d} B4={bm[BUCKET_B4_RESOLVED_OR_BORDERLINE]:3d} B5={bm[BUCKET_B5_REFUTED]:4d}")


if __name__ == "__main__":
    main()
