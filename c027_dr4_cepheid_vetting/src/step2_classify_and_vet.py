"""Phase 2 (Color #27): Strictly blind 5-bucket classification, ledgers & dual VSX/OGLE validation.

Produces:
- ``data/processed/color27_dr4_cepheid_vetting_master.csv`` (19,339 rows, full schema)
- ``data/processed/c027_all_19339_ledger.csv`` (concise all-sky audit ledger)
- ``data/processed/c027_gold_distance_ladder_cepheids.csv`` (B1 clean gold targets)
- ``data/processed/c027_binary_and_crowded_cepheids.csv`` (B2 binary/crowded benchmarks)
- ``data/processed/c027_b1_followup_priorities.csv`` (post-blind B1 follow-up watchlist:
  additional Gaia NSS multiple/supplementary orbits + tight <=0.3" OGLE non-Cepheid alerts,
  strictly separated from the blind B1-B5 assignment)
- ``reports/c027_phase2_summary.json`` (exact counts, Trap #27 pre-veto & final stats,
  centered & zero-centered MAD, PL coverage, VSX & OGLE-IV matrices)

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

from dr4_cepheid_math import (
    ALL_BUCKETS,
    BUCKET_B1_GOLD_CEPHEID,
    BUCKET_B2_BINARY_OR_CROWDED,
    BUCKET_B3_RECLASS_OR_RRL_OVERLAP,
    BUCKET_B4_BORDERLINE_QUALITY,
    BUCKET_B5_REFUTED,
    NSS_BINARY_SOLUTION_TYPES,
    NSS_PRIORITY,
    SAFE_NA_VALUES,
    classify_c027_cepheid,
    classify_host_environment,
    classify_vsx_cepheid,
    dr3_neighbourhood_mas_to_arcsec,
    dumps_strict_json,
    evaluate_leavitt_pl_consistency,
    evaluate_nss_resolved_pair_kinematics,
    is_true_flag,
    parse_nss_rp_physical_flags,
    sanitize_json,
    to_finite_float,
    validate_gaia_source_ids,
)

C27_ROOT = Path(__file__).resolve().parents[1]
RAW_DIR = C27_ROOT / "data" / "raw"
ESA_DIR = RAW_DIR / "esa"
PROC_DIR = C27_ROOT / "data" / "processed"
REP_DIR = C27_ROOT / "reports"

PHASE1_CSV = PROC_DIR / "c027_phase1_raw_metrics.csv"
PHASE1_JSON = PROC_DIR / "phase1_summary.json"
HALOS_V2_CSV = RAW_DIR / "gaia_dr3_halos_c027_v2.csv"
MASTER_CSV = PROC_DIR / "color27_dr4_cepheid_vetting_master.csv"
LEDGER_CSV = PROC_DIR / "c027_all_19339_ledger.csv"
GOLD_CSV = PROC_DIR / "c027_gold_distance_ladder_cepheids.csv"
BIN_CSV = PROC_DIR / "c027_binary_and_crowded_cepheids.csv"
FOLLOWUP_CSV = PROC_DIR / "c027_b1_followup_priorities.csv"
PHASE2_JSON = REP_DIR / "c027_phase2_summary.json"

STR_ID_COLS = (
    "source_id", "solution_id", "matched_dr3_sid",
    "brightest_halo_sid", "nearest_nb_sid", "nss_rp_partner_sid",
)


def _clean_id_str(series: pd.Series) -> pd.Series:
    return series.fillna("").astype(str).str.strip().map(
        lambda x: "" if x in ("nan", "None") else re.sub(r"\.0$", "", x)
    )


def _median_or_none(series: pd.Series) -> float | None:
    vals = pd.to_numeric(series, errors="coerce").to_numpy(dtype=np.float64)
    vals = vals[np.isfinite(vals)]
    return float(np.median(vals)) if len(vals) > 0 else None


def _mad_stats(series: pd.Series) -> tuple[float | None, float | None, float | None]:
    """Return ``(mad_centered, norm_mad_centered_1p4826, norm_mad_zero_1p4826)``."""
    vals = pd.to_numeric(series, errors="coerce").to_numpy(dtype=np.float64)
    vals = vals[np.isfinite(vals)]
    if len(vals) == 0:
        return None, None, None
    med = float(np.median(vals))
    mad_c = float(np.median(np.abs(vals - med)))
    mad_z = float(np.median(np.abs(vals)))
    return mad_c, float(1.4826 * mad_c), float(1.4826 * mad_z)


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

    id_res = validate_gaia_source_ids(df["source_id"].tolist())
    if not id_res["valid"]:
        raise ValueError(f"Corrupt primary source_ids detected: {id_res}")
    if df["source_id"].nunique() != len(df):
        raise ValueError("Duplicate source_ids detected in Phase 1 output!")

    # Idempotently attach unified <=2.5" inner crowding (Delta G <= 6.0 mag) from gaia_dr3_halos_c027_v2.csv.
    if HALOS_V2_CSV.exists() and HALOS_V2_CSV.stat().st_size > 1000:
        hv2 = pd.read_csv(
            HALOS_V2_CSV,
            dtype={"source_id": str, "brightest_halo_sid": str, "nearest_nb_sid": str},
            keep_default_na=False,
            na_values=SAFE_NA_VALUES,
            low_memory=False,
        )
        hv2["source_id"] = _clean_id_str(hv2["source_id"])
        hv2 = hv2.drop_duplicates("source_id", keep="first")
        if len(hv2) == len(df):
            inner_cols = [
                "n_dr3_neighbors_2p5arcsec",
                "crowding_flux_ratio_2p5arc",
                "crowding_delta_mag_2p5arc",
                "crowding_delta_mag_unbound_2p5arc",
                "has_comoving_close_2p5arc",
                "nearest_nb_sid",
                "nearest_nb_sep_arcsec",
                "nearest_nb_g",
                "nearest_nb_comoving_physical",
            ]
            use_cols = [c for c in inner_cols if c in hv2.columns]
            mh = df[["source_id"]].merge(hv2[["source_id"] + use_cols], on="source_id", how="left")
            for c in use_cols:
                df[c] = _clean_id_str(mh[c]) if c == "nearest_nb_sid" else mh[c].values

    df["halo_reason"] = df["halo_reason"].fillna("CLEAN_ISOLATED").astype(str).map(
        lambda x: "CLEAN_ISOLATED" if x.strip() in ("", "CLEAN", "UNKNOWN_NEIGHBOR_DATA") else x.strip()
    )

    # Idempotently enforce true arcseconds for dr3_match_sep_arcsec (gaiadr4.dr3_neighbourhood.angular_distance is in mas).
    dr3n_raw = ESA_DIR / "dr3_neighbourhood.csv"
    if dr3n_raw.exists() and dr3n_raw.stat().st_size > 20:
        dr3n = pd.read_csv(dr3n_raw, dtype={"source_id": str, "dr3_source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES, low_memory=False)
        dr3n["source_id"] = dr3n["source_id"].astype(str).str.strip()
        dr3n["ang_num"] = pd.to_numeric(dr3n["angular_distance"], errors="coerce").fillna(1e9)
        dr3n = dr3n.sort_values(["source_id", "ang_num", "dr3_source_id"]).drop_duplicates("source_id", keep="first")
        sep_map = {
            sid: dr3_neighbourhood_mas_to_arcsec(v)
            for sid, v in zip(dr3n["source_id"], dr3n["angular_distance"])
        }
        df["dr3_match_sep_arcsec"] = df["source_id"].map(lambda s: sep_map.get(s, float("nan")))

    # Idempotently attach nss_two_body_orbit_supp and nss_multiple_orbits (auxiliary columns; kept OUTSIDE blind B1-B5).
    aux_cols: dict[str, Any] = {}
    supp_raw = ESA_DIR / "nss_two_body_orbit_supp.csv"
    if supp_raw.exists() and supp_raw.stat().st_size > 20:
        ns2s = pd.read_csv(supp_raw, dtype={"source_id": str, "solution_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES, low_memory=False)
        ns2s["source_id"] = _clean_id_str(ns2s["source_id"])
        aux_cols["in_nss_two_body_orbit_supp"] = df["source_id"].isin(set(ns2s["source_id"])).values
        prio_s = {t: i for i, t in enumerate(NSS_PRIORITY)}
        ns2s["_prio"] = ns2s["solution_type"].astype(str).str.strip().map(lambda x: prio_s.get(x, 99))
        ns2s_b = ns2s.sort_values(["source_id", "_prio", "solution_id"]).drop_duplicates("source_id", keep="first")
        rms = {
            "solution_type": "nss_orb_supp_type",
            "period": "nss_orb_supp_period_d",
            "period_error": "nss_orb_supp_period_err_d",
            "significance": "nss_orb_supp_sig",
        }
        ms = df[["source_id"]].merge(ns2s_b[["source_id"] + list(rms.keys())].rename(columns=rms), on="source_id", how="left")
        for dst in rms.values():
            aux_cols[dst] = ms[dst].fillna("").astype(str).values if dst == "nss_orb_supp_type" else ms[dst].values
    elif "in_nss_two_body_orbit_supp" not in df.columns:
        aux_cols["in_nss_two_body_orbit_supp"] = False
        aux_cols["nss_orb_supp_type"] = ""
        aux_cols["nss_orb_supp_period_d"] = float("nan")
        aux_cols["nss_orb_supp_period_err_d"] = float("nan")
        aux_cols["nss_orb_supp_sig"] = float("nan")

    mult_raw = ESA_DIR / "nss_multiple_orbits.csv"
    if mult_raw.exists() and mult_raw.stat().st_size > 20:
        nsm = pd.read_csv(mult_raw, dtype={"source_id": str, "solution_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES, low_memory=False)
        nsm["source_id"] = _clean_id_str(nsm["source_id"])
        aux_cols["in_nss_multiple_orbits"] = df["source_id"].isin(set(nsm["source_id"])).values
        nsm["_sig"] = pd.to_numeric(nsm["significance"], errors="coerce").fillna(-1.0)
        nsm_b = nsm.sort_values(["source_id", "_sig"], ascending=[True, False]).drop_duplicates("source_id", keep="first")
        rmm = {
            "solution_type": "nss_mult_solution_type",
            "period": "nss_mult_period_d",
            "period2": "nss_mult_period2_d",
            "significance": "nss_mult_sig",
        }
        mm = df[["source_id"]].merge(nsm_b[["source_id"] + list(rmm.keys())].rename(columns=rmm), on="source_id", how="left")
        for dst in rmm.values():
            aux_cols[dst] = mm[dst].fillna("").astype(str).values if dst == "nss_mult_solution_type" else mm[dst].values
    elif "in_nss_multiple_orbits" not in df.columns:
        aux_cols["in_nss_multiple_orbits"] = False
        aux_cols["nss_mult_solution_type"] = ""
        aux_cols["nss_mult_period_d"] = float("nan")
        aux_cols["nss_mult_period2_d"] = float("nan")
        aux_cols["nss_mult_sig"] = float("nan")

    if aux_cols:
        aux_df = pd.DataFrame(aux_cols, index=df.index)
        df = pd.concat([df.drop(columns=[c for c in aux_df.columns if c in df.columns]), aux_df], axis=1)

    # Recompute host environment (with RUWE < 1.4 foreground guard) & calibrated Leavitt PL consistency (with 1O/2O mode fix).
    env_rows = []
    pl_rows = []
    ztf_eb_2p_ref = []
    rp_kin_rows = []
    for r in df.to_dict(orient="records"):
        env_d = classify_host_environment(
            ra_deg=to_finite_float(r.get("ra")),
            dec_deg=to_finite_float(r.get("dec")),
            plx_mas=to_finite_float(r.get("parallax")),
            plx_err_mas=to_finite_float(r.get("parallax_error")),
            g_mag=to_finite_float(r.get("phot_g_mean_mag")),
            ruwe=to_finite_float(r.get("ruwe")),
        )
        env_rows.append(env_d)
        pl_d = evaluate_leavitt_pl_consistency(
            cep_type=str(r.get("type_best_classification", "") or ""),
            cep_mode=str(r.get("mode_best_classification", "") or ""),
            period_d=to_finite_float(r.get("cep_period_d")),
            period_source=str(r.get("cep_period_source", "") or ""),
            int_g=to_finite_float(r.get("int_average_g")),
            int_bp=to_finite_float(r.get("int_average_bp")),
            int_rp=to_finite_float(r.get("int_average_rp")),
            mean_g=to_finite_float(r.get("phot_g_mean_mag")),
            mean_bp=to_finite_float(r.get("phot_bp_mean_mag")),
            mean_rp=to_finite_float(r.get("phot_rp_mean_mag")),
            dist_mod_mag=env_d["dist_mod_mag"],
            plx_mas=to_finite_float(r.get("parallax")),
            plx_err_mas=to_finite_float(r.get("parallax_error")),
            host_environment=env_d["host_environment"],
            ruwe=to_finite_float(r.get("ruwe")),
        )
        pl_rows.append(pl_d)

        cep_p = to_finite_float(r.get("cep_period_d"))
        eo2p = to_finite_float(r.get("ztf_even_odd_2p_sigma"))
        zpm = str(r.get("ztf_period_match", "") or "").strip().upper()
        ztf_eb_2p_ref.append(
            bool(
                math.isfinite(eo2p) and eo2p >= 4.5
                and ((not math.isfinite(cep_p)) or (0.8 <= cep_p <= 12.0))
                and zpm in ("MATCH_1X", "MATCH_2X_DOUBLE", "MATCH_0P5X_HALF")
            )
        )

        if is_true_flag(r.get("in_nss_resolved_pair")):
            rp_kin_rows.append(
                evaluate_nss_resolved_pair_kinematics(
                    solution_type=str(r.get("nss_rp_solution_type", "") or ""),
                    sep_raw=to_finite_float(r.get("nss_rp_sep_arcsec")),
                    sep_au=to_finite_float(r.get("nss_rp_sep_au")),
                    pmra_diff=to_finite_float(r.get("nss_rp_pmra_diff")),
                    pmdec_diff=to_finite_float(r.get("nss_rp_pmdec_diff")),
                    plx_mas=to_finite_float(r.get("parallax")),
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

    rp_parsed = [parse_nss_rp_physical_flags(v) for v in df.get("nss_rp_physical_flag", pd.Series([""] * len(df)))]

    # Re-apply post-blind VSX word-boundary regexes (NEVER used in blind classifier).
    vsx_names = df.get("vsx_name", pd.Series([""] * len(df))).fillna("").astype(str)
    vsx_types = df.get("vsx_type", pd.Series([""] * len(df))).fillna("").astype(str)
    vsx_recls = [
        classify_vsx_cepheid(nm, vt) if (nm.strip() or vt.strip()) else ("", "")
        for nm, vt in zip(vsx_names, vsx_types)
    ]

    sp_phot_has_ztf = [
        bool(is_true_flag(sp) and is_true_flag(za))
        for sp, za in zip(df["spurious_phot_scanangle_flag"], df["ztf_analyzed"])
    ]

    add_cols = pd.DataFrame(
        {
            "host_environment": [x["host_environment"] for x in env_rows],
            "in_mc_sky_cone": [x["in_mc_sky_cone"] for x in env_rows],
            "mc_foreground_plx_flag": [x["mc_foreground_plx_flag"] for x in env_rows],
            "dist_mod_mag": [x["dist_mod_mag"] for x in env_rows],
            "dist_mod_source": [x["dist_mod_source"] for x in env_rows],
            "plx_snr": [x["plx_snr"] for x in env_rows],
            "w_g_mag": [x["w_g_mag"] for x in pl_rows],
            "mw_g_mag": [x["mw_g_mag"] for x in pl_rows],
            "mw_g_pred_mag": [x["mw_g_pred_mag"] for x in pl_rows],
            "pl_ext_corr_mag": [x["pl_ext_corr_mag"] for x in pl_rows],
            "pl_resid_raw_mag": [x["pl_resid_raw_mag"] for x in pl_rows],
            "pl_resid_mag": [x["pl_resid_mag"] for x in pl_rows],
            "pl_resid_sigma": [x["pl_resid_sigma"] for x in pl_rows],
            "pl_best_ridge": [x["pl_best_ridge"] for x in pl_rows],
            "pl_best_ridge_abs_mag": [x["pl_best_ridge_abs_mag"] for x in pl_rows],
            "pl_severe_outlier_flag": [x["pl_severe_outlier_flag"] for x in pl_rows],
            "pl_cloud_overluminous_fg_flag": [x["pl_cloud_overluminous_fg_flag"] for x in pl_rows],
            "pl_ridge_mismatch_flag": [x["pl_ridge_mismatch_flag"] for x in pl_rows],
            "spurious_phot_has_ztf_check": sp_phot_has_ztf,
            "ztf_eb_double_period_flag": ztf_eb_2p_ref,
            "nss_rp_sep_arcsec": [x["nss_rp_sep_arcsec"] for x in rp_kin_rows],
            "nss_rp_dpm_masyr": [x["nss_rp_dpm_masyr"] for x in rp_kin_rows],
            "nss_rp_v_rel_kms": [x["nss_rp_v_rel_kms"] for x in rp_kin_rows],
            "nss_rp_v_esc_kms": [x["nss_rp_v_esc_kms"] for x in rp_kin_rows],
            "nss_rp_kinematic_status": [x["nss_rp_kinematic_status"] for x in rp_kin_rows],
            "nss_rp_any_param_flag": [bool(p["any_flag_true"]) for p in rp_parsed],
            "vsx_provenance": [p for p, _ in vsx_recls],
            "vsx_class_group": [g for _, g in vsx_recls],
        },
        index=df.index,
    )
    df = pd.concat([df.drop(columns=[c for c in add_cols.columns if c in df.columns]), add_cols], axis=1)

    # Strictly blind classification (ZERO VSX/OGLE leakage; nss_multiple_orbits & supp kept outside B1-B5).
    cls_rows = [classify_c027_cepheid(r) for r in df.to_dict(orient="records")]
    cls_df = pd.DataFrame(
        {
            "final_bucket": [c["final_bucket"] for c in cls_rows],
            "sub_tier": [c["sub_tier"] for c in cls_rows],
            "veto_reasons": [c["veto_reasons"] for c in cls_rows],
        },
        index=df.index,
    )
    df = pd.concat([df.drop(columns=[c for c in cls_df.columns if c in df.columns]), cls_df], axis=1)

    # Sort canonically by source_id.
    PROC_DIR.mkdir(parents=True, exist_ok=True)
    REP_DIR.mkdir(parents=True, exist_ok=True)
    df = df.sort_values("source_id").reset_index(drop=True)
    df.to_csv(MASTER_CSV, index=False, encoding="utf-8", lineterminator="\n")

    ledger_cols = [
        "source_id", "ra", "dec", "l", "b", "host_environment",
        "phot_g_mean_mag", "bp_rp", "parallax", "parallax_error", "plx_snr", "ruwe",
        "type_best_classification", "mode_best_classification", "type2_best_sub_classification",
        "multi_mode_best_classification", "cep_period_d", "cep_period_source",
        "peak_to_peak_g", "r21_g", "phi21_g", "phi_rise",
        "w_g_mag", "mw_g_mag", "mw_g_pred_mag", "pl_resid_mag", "pl_resid_sigma",
        "pl_best_ridge", "pl_severe_outlier_flag", "pl_cloud_overluminous_fg_flag", "pl_ridge_mismatch_flag",
        "in_nss_two_body_orbit", "nss_orb_solution_type", "nss_orb_period_d",
        "in_nss_two_body_orbit_supp", "nss_orb_supp_type", "nss_orb_supp_period_d",
        "in_nss_multiple_orbits", "nss_mult_solution_type", "nss_mult_period_d", "nss_mult_period2_d",
        "source_orbital_period", "in_nss_acceleration_astro", "in_nss_non_linear_spectro",
        "in_nss_vim_fl", "in_nss_resolved_pair", "nss_rp_sep_arcsec", "nss_rp_kinematic_status",
        "in_vari_rrlyrae", "in_vari_eb", "in_nss_eclipsing_binary", "in_vari_rotation_modulation",
        "in_vari_pms_oscillator", "in_vari_short_timescale", "vari_clf_best_class", "in_qso_candidates",
        "spurious_phot_scanangle_flag", "spurious_phot_has_ztf_check",
        "spurious_astro_scanangle_flag", "spurious_scanangle_flag",
        "crowding_delta_mag_2p5arc", "crowding_delta_mag_unbound_2p5arc", "halo_reason",
        "n_neowise_visits", "neowise_w1_med", "allwise_w1", "wise_saturated",
        "ztf_analyzed", "ztf_n_total", "ztf_best_period_d", "ztf_period_match",
        "ztf_amp_g_over_r", "ztf_chromatic_class", "ztf_even_odd_2p_sigma",
        "ztf_eb_double_period_flag", "ztf_var_confirmed", "ztf_flat_refutation",
        "vsx_name", "vsx_type", "vsx_provenance", "vsx_class_group",
        "ogle_id", "ogle_field", "ogle_class", "ogle_sep_arcsec",
        "final_bucket", "sub_tier", "veto_reasons",
    ]
    keep = [c for c in ledger_cols if c in df.columns]
    df[keep].to_csv(LEDGER_CSV, index=False, encoding="utf-8", lineterminator="\n")

    gold_df = df[df["final_bucket"] == BUCKET_B1_GOLD_CEPHEID].sort_values(
        ["sub_tier", "phot_g_mean_mag"], ascending=[True, True]
    ).reset_index(drop=True)
    gold_df[keep].to_csv(GOLD_CSV, index=False, encoding="utf-8", lineterminator="\n")

    bin_df = df[df["final_bucket"] == BUCKET_B2_BINARY_OR_CROWDED].sort_values(
        ["sub_tier", "phot_g_mean_mag"], ascending=[True, True]
    ).reset_index(drop=True)
    bin_df[keep].to_csv(BIN_CSV, index=False, encoding="utf-8", lineterminator="\n")

    # Separate post-blind follow-up watchlist inside B1 (ZERO feedback into B1-B5!).
    def _clean_txt(val: Any) -> str:
        if val is None or (isinstance(val, float) and not math.isfinite(val)):
            return ""
        s = str(val).strip()
        return "" if s.lower() in ("nan", "none") else s

    f_rows: list[dict[str, Any]] = []
    for r in gold_df.to_dict(orient="records"):
        flags: list[str] = []
        if is_true_flag(r.get("in_nss_multiple_orbits")):
            st = _clean_txt(r.get("nss_mult_solution_type"))
            flags.append(f"NSS_MULTIPLE_{st}" if st else "NSS_MULTIPLE_ORBITS")
        if is_true_flag(r.get("in_nss_two_body_orbit_supp")):
            flags.append("NSS_ORBIT_SUPP")
        oc = _clean_txt(r.get("ogle_class")).upper()
        osep = to_finite_float(r.get("ogle_sep_arcsec"))
        if oc in ("ECL", "RRLYR", "DSCT", "LPV") and math.isfinite(osep) and osep <= 0.30:
            flags.append(f"OGLE_TIGHT_{oc}_LE0P3ARC")
        if flags:
            f_rows.append({
                "source_id": r["source_id"],
                "priority_flags": "|".join(flags),
                "ra": r.get("ra"),
                "dec": r.get("dec"),
                "host_environment": _clean_txt(r.get("host_environment")),
                "phot_g_mean_mag": r.get("phot_g_mean_mag"),
                "type_best_classification": _clean_txt(r.get("type_best_classification")),
                "mode_best_classification": _clean_txt(r.get("mode_best_classification")),
                "cep_period_d": r.get("cep_period_d"),
                "pl_resid_mag": r.get("pl_resid_mag"),
                "in_nss_multiple_orbits": bool(is_true_flag(r.get("in_nss_multiple_orbits"))),
                "nss_mult_solution_type": _clean_txt(r.get("nss_mult_solution_type")),
                "nss_mult_period_d": r.get("nss_mult_period_d"),
                "nss_mult_period2_d": r.get("nss_mult_period2_d"),
                "in_nss_two_body_orbit_supp": bool(is_true_flag(r.get("in_nss_two_body_orbit_supp"))),
                "nss_orb_supp_type": _clean_txt(r.get("nss_orb_supp_type")),
                "nss_orb_supp_period_d": r.get("nss_orb_supp_period_d"),
                "ogle_id": _clean_txt(r.get("ogle_id")),
                "ogle_field": _clean_txt(r.get("ogle_field")),
                "ogle_class": oc,
                "ogle_sep_arcsec": osep,
                "vsx_name": _clean_txt(r.get("vsx_name")),
                "vsx_type": _clean_txt(r.get("vsx_type")),
                "vsx_provenance": _clean_txt(r.get("vsx_provenance")),
                "final_bucket": _clean_txt(r.get("final_bucket")),
                "sub_tier": _clean_txt(r.get("sub_tier")),
            })
    f_df = pd.DataFrame(f_rows).sort_values(["priority_flags", "phot_g_mean_mag"], ascending=[True, True]).reset_index(drop=True) if f_rows else pd.DataFrame(columns=["source_id", "priority_flags"])
    f_df.to_csv(FOLLOWUP_CSV, index=False, encoding="utf-8", lineterminator="\n")

    # Summary statistics (explicitly separating pre-veto signals from final bucket reasons!).
    bucket_counts = {b: int((df["final_bucket"] == b).sum()) for b in ALL_BUCKETS}
    sub_tier_counts = {str(k): int(v) for k, v in df["sub_tier"].value_counts().to_dict().items()}
    env_counts = {str(k): int(v) for k, v in df["host_environment"].value_counts().to_dict().items()}

    def _reason_counts(bucket_name: str) -> dict[str, int]:
        rc: dict[str, int] = {}
        for s in df.loc[df["final_bucket"] == bucket_name, "veto_reasons"].fillna("").astype(str):
            for tok in s.split("|"):
                tok = tok.strip()
                if tok:
                    rc[tok] = rc.get(tok, 0) + 1
        return dict(sorted(rc.items(), key=lambda kv: -kv[1]))

    # Independent VSX & OGLE-IV validation matrices (post-blind ONLY).
    vsx_indep = df[df["vsx_provenance"].fillna("") == "VSX_INDEPENDENT"].copy()
    vsx_matrix: dict[str, dict[str, int]] = {}
    for grp, gdf in vsx_indep.groupby(vsx_indep["vsx_class_group"].fillna("NONE")):
        vsx_matrix[str(grp)] = {b: int((gdf["final_bucket"] == b).sum()) for b in ALL_BUCKETS}

    ogle_sub = df[df.get("ogle_class", pd.Series([""] * len(df))).fillna("").astype(str).str.strip() != ""].copy()
    ogle_matrix: dict[str, dict[str, int]] = {}
    for grp, gdf in ogle_sub.groupby(ogle_sub["ogle_class"].astype(str)):
        ogle_matrix[str(grp)] = {b: int((gdf["final_bucket"] == b).sum()) for b in ALL_BUCKETS}

    # Independent Cepheid purity, retention & same-type agreement metrics.
    vsx_cep_set = {"CEP_CLASSICAL", "CEP_TYPE2", "CEP_ANOMALOUS"}
    vsx_imp_set = {"EB_IMPOSTOR", "ROT_YSO_IMPOSTOR", "LPV_IMPOSTOR", "DSCT_OTHER_PULS"}
    v_cep = vsx_indep[vsx_indep["vsx_class_group"].isin(vsx_cep_set)]
    v_imp = vsx_indep[vsx_indep["vsx_class_group"].isin(vsx_imp_set)]
    o_cep = ogle_sub[ogle_sub["ogle_class"].isin({"CEP", "T2CEP", "ACEP"})]
    o_imp = ogle_sub[ogle_sub["ogle_class"].isin({"ECL", "LPV", "DSCT"})]
    b12_set = {BUCKET_B1_GOLD_CEPHEID, BUCKET_B2_BINARY_OR_CROWDED}

    def _ogle_same_type(ocl: str, gtype: str) -> int:
        sub = ogle_sub[(ogle_sub["ogle_class"] == ocl) & (ogle_sub["final_bucket"].isin(b12_set))]
        return int((sub["type_best_classification"].astype(str).str.upper() == gtype).sum())

    # Pre-veto NSS true binary orbits & SB1 near P_puls breakdown.
    n_nss_sb1_near = 0
    n_nss_true_preveto = 0
    n_nss_poor = 0
    for st_raw, po_raw, pc_raw in zip(
        df["nss_orb_solution_type"].fillna("").astype(str),
        df["nss_orb_period_d"],
        df["cep_period_d"],
    ):
        st = st_raw.strip()
        po = to_finite_float(po_raw)
        pc = to_finite_float(pc_raw)
        if st == "OrbitalPoorlyConstrained":
            n_nss_poor += 1
        if st in NSS_BINARY_SOLUTION_TYPES:
            near_p = (
                st in ("SB1", "SB1C", "SB1ScanAngleK1", "SB1ScanAngleK12")
                and math.isfinite(po) and math.isfinite(pc) and pc > 0.0
                and abs(po / pc - 1.0) <= 0.05
            )
            if near_p:
                n_nss_sb1_near += 1
            else:
                n_nss_true_preveto += 1

    # Leavitt PL centered vs zero-centered MAD & exact B1 coverage.
    b1_pl_mask = pd.to_numeric(gold_df["pl_resid_mag"], errors="coerce").notna()
    b1_ruwe_na = pd.to_numeric(gold_df["ruwe"], errors="coerce").isna()
    b1_dcep = gold_df[gold_df["type_best_classification"].astype(str).str.upper() == "DCEP"]
    b1_dcep_lmc = b1_dcep[b1_dcep["host_environment"] == "LMC"]
    b1_dcep_smc = b1_dcep[b1_dcep["host_environment"] == "SMC"]
    b1_dcep_mw = b1_dcep[b1_dcep["host_environment"] == "MILKY_WAY_FIELD"]

    mad_c_all, nmad_c_all, nmad_z_all = _mad_stats(b1_dcep["pl_resid_mag"])
    mad_c_lmc, nmad_c_lmc, nmad_z_lmc = _mad_stats(b1_dcep_lmc["pl_resid_mag"])
    mad_c_smc, nmad_c_smc, nmad_z_smc = _mad_stats(b1_dcep_smc["pl_resid_mag"])
    mad_c_mw, nmad_c_mw, nmad_z_mw = _mad_stats(b1_dcep_mw["pl_resid_mag"])

    # 1O/2O multi-mode classical Cepheids.
    m1o2o = df[
        (df["type_best_classification"].astype(str).str.upper() == "DCEP")
        & (df["mode_best_classification"].astype(str).str.upper() == "MULTI")
        & (df["cep_period_source"].astype(str).str.lower() == "p1_o")
    ]
    m1o2o_b1 = m1o2o[m1o2o["final_bucket"] == BUCKET_B1_GOLD_CEPHEID]

    # Spurious phot scan-angle exact breakdown (incl. no-ZTF & ~46.8 d alias cluster).
    sp_phot_b5 = df[
        (df["final_bucket"] == BUCKET_B5_REFUTED)
        & df["veto_reasons"].fillna("").astype(str).str.contains("SPURIOUS_PHOT_SCANANGLE_HOLL23", regex=False)
    ]
    sp_phot_b5_p = pd.to_numeric(sp_phot_b5["cep_period_d"], errors="coerce")

    # QSO high-prob honest ZTF breakdown.
    qso_hp = df[
        df["in_qso_candidates"].map(is_true_flag)
        & (df.get("qso_classlabel_dsc", pd.Series([""] * len(df))).fillna("").astype(str).str.lower() == "quasar")
        & (pd.to_numeric(df.get("qso_classprob_quasar"), errors="coerce") >= 0.95)
    ]
    qso_hp_ztf = qso_hp[qso_hp["ztf_analyzed"].map(is_true_flag)]
    qso_hp_ztf_match = qso_hp_ztf[qso_hp_ztf["ztf_period_match"].astype(str).isin(["MATCH_1X", "MATCH_2X_DOUBLE", "MATCH_0P5X_HALF"])]

    ztf_sub = df[df["ztf_analyzed"].map(is_true_flag)].copy()
    pl_sub = df[pd.to_numeric(df["pl_resid_mag"], errors="coerce").notna()].copy()

    summary: dict[str, Any] = {
        "catalog": "c027_dr4_cepheid_vetting",
        "version": "1.0",
        "n_total": int(len(df)),
        "n_unique_source_id": int(df["source_id"].nunique()),
        "n_orphans_rescued": int((~df["in_gaia_source"].map(is_true_flag)).sum()),
        "n_dr4_companion_tables_distinct": 29,
        "n_dr4_companion_extractions": 30,
        "crowding_cone_delta_g_limit_mag": 6.0,
        "dr3_match_sep_arcsec_median": _median_or_none(df.get("dr3_match_sep_arcsec", pd.Series(dtype=float))),
        "dr3_match_sep_arcsec_max": float(pd.to_numeric(df.get("dr3_match_sep_arcsec", pd.Series(dtype=float)), errors="coerce").dropna().max()) if pd.to_numeric(df.get("dr3_match_sep_arcsec", pd.Series(dtype=float)), errors="coerce").notna().any() else None,
        "environment_counts": env_counts,
        "bucket_counts": bucket_counts,
        "sub_tier_counts": sub_tier_counts,
        "b2_reason_counts": _reason_counts(BUCKET_B2_BINARY_OR_CROWDED),
        "b3_reason_counts": _reason_counts(BUCKET_B3_RECLASS_OR_RRL_OVERLAP),
        "b4_reason_counts": _reason_counts(BUCKET_B4_BORDERLINE_QUALITY),
        "b5_reason_counts": _reason_counts(BUCKET_B5_REFUTED),
        "trap27_stats": {
            "n_dcep": int((df["type_best_classification"].astype(str).str.upper() == "DCEP").sum()),
            "n_t2cep": int((df["type_best_classification"].astype(str).str.upper() == "T2CEP").sum()),
            "n_acep": int((df["type_best_classification"].astype(str).str.upper() == "ACEP").sum()),
            "n_in_nss_two_body_orbit": int(df["in_nss_two_body_orbit"].map(is_true_flag).sum()),
            "n_nss_pulsation_fits": int(df["nss_orb_solution_type"].astype(str).isin(["Pulsation", "PulsationScanAngleK1"]).sum()),
            "n_nss_sb1_near_ppuls_5pct": int(n_nss_sb1_near),
            "n_nss_true_binary_orbits_preveto": int(n_nss_true_preveto),
            "n_nss_true_binary_orbits": int(df["veto_reasons"].fillna("").astype(str).str.contains("NSS_BINARY_", regex=False).sum()),
            "n_nss_poorly_constrained": int(n_nss_poor),
            "n_nss_eclipsing_binary": int(df["in_nss_eclipsing_binary"].map(is_true_flag).sum()),
            "n_in_nss_two_body_orbit_supp": int(df["in_nss_two_body_orbit_supp"].map(is_true_flag).sum()),
            "n_b1_in_nss_two_body_orbit_supp": int(gold_df["in_nss_two_body_orbit_supp"].map(is_true_flag).sum()),
            "n_in_nss_multiple_orbits": int(df["in_nss_multiple_orbits"].map(is_true_flag).sum()),
            "n_b1_in_nss_multiple_orbits": int(gold_df["in_nss_multiple_orbits"].map(is_true_flag).sum()),
            "n_b1_in_nss_mult_or_supp": int((gold_df["in_nss_multiple_orbits"].map(is_true_flag) | gold_df["in_nss_two_body_orbit_supp"].map(is_true_flag)).sum()),
            "n_gaia_cepheid_rv_orbits": int(pd.to_numeric(df.get("source_orbital_period"), errors="coerce").gt(0).sum()),
            "n_in_nss_acceleration": int(df["in_nss_acceleration_astro"].map(is_true_flag).sum()),
            "n_in_nss_vim_fl": int(df["in_nss_vim_fl"].map(is_true_flag).sum()),
            "n_in_nss_resolved_pair": int(df["in_nss_resolved_pair"].map(is_true_flag).sum()),
            "n_in_vari_rrlyrae": int(df["in_vari_rrlyrae"].map(is_true_flag).sum()),
            "n_in_vari_eb": int(df["in_vari_eb"].map(is_true_flag).sum()),
            "n_in_vari_rot": int(df["in_vari_rotation_modulation"].map(is_true_flag).sum()),
            "n_in_vari_ms_osc": int(
                (df.get("in_vari_pms_oscillator", pd.Series([False] * len(df))).map(is_true_flag)
                 | df.get("vari_clf_best_class", pd.Series([""] * len(df))).fillna("").astype(str).str.upper().isin(["DSCT|SXPHE", "DSCT|GDOR|SXPHE", "BCEP", "SPB", "GDOR"])).sum()
            ),
            "n_in_qso_candidates": int(df["in_qso_candidates"].map(is_true_flag).sum()),
            "n_qso_highprob_0p95": int(len(qso_hp)),
            "n_qso_hp_ztf_analyzed": int(len(qso_hp_ztf)),
            "n_qso_hp_ztf_var": int(qso_hp_ztf["ztf_var_confirmed"].map(is_true_flag).sum()),
            "n_qso_hp_ztf_period_match": int(len(qso_hp_ztf_match)),
            "n_qso_hp_ztf_no_match": int(len(qso_hp_ztf) - len(qso_hp_ztf_match)),
            "n_qso_galactic_plx_ge_3": int((df["in_qso_candidates"].map(is_true_flag) & (pd.to_numeric(df["plx_snr"], errors="coerce") >= 3.0)).sum()),
            "n_spurious_holl23": int(df["spurious_scanangle_flag"].map(is_true_flag).sum()),
            "n_spurious_phot_holl23": int(df["spurious_phot_scanangle_flag"].map(is_true_flag).sum()),
            "n_spurious_phot_refuted": int(len(sp_phot_b5)),
            "n_spurious_phot_ztf_rescued_b2": int((df["final_bucket"] == BUCKET_B2_BINARY_OR_CROWDED).mul(df["veto_reasons"].fillna("").astype(str).str.contains("PHOT_SCANANGLE_CONTAM_ZTF_CONFIRMED", regex=False)).sum()),
            "n_spurious_phot_refuted_no_ztf": int((~sp_phot_b5["ztf_analyzed"].map(is_true_flag)).sum()),
            "n_spurious_phot_refuted_near_46p8d": int(((sp_phot_b5_p - 46.8).abs() <= 1.0).sum()),
            "n_spurious_astro_pair": int((df["spurious_astro_scanangle_flag"].map(is_true_flag) & (~df["spurious_phot_scanangle_flag"].map(is_true_flag))).sum()),
            "n_spurious_astro_pair_b2": int((df["final_bucket"] == BUCKET_B2_BINARY_OR_CROWDED).mul(df["veto_reasons"].fillna("").astype(str).str.contains("ASTROMETRIC_SCANANGLE_UNRESOLVED_PAIR", regex=False)).sum()),
            "n_dr4_clf_rr_conflict": int((df.get("vari_clf_best_class", pd.Series([""] * len(df))).fillna("").astype(str).str.upper() == "RR").sum()),
            "n_dr4_clf_rr_only": int(((~df["in_vari_rrlyrae"].map(is_true_flag)) & (df.get("vari_clf_best_class", pd.Series([""] * len(df))).fillna("").astype(str).str.upper() == "RR")).sum()),
            "n_rr_overlap_union": int((df["in_vari_rrlyrae"].map(is_true_flag) | (df.get("vari_clf_best_class", pd.Series([""] * len(df))).fillna("").astype(str).str.upper() == "RR")).sum()),
            "n_t2cep_gt70d_lpv_overlap": int(((df["type_best_classification"].astype(str).str.upper() == "T2CEP") & (pd.to_numeric(df["cep_period_d"], errors="coerce") > 70.0)).sum()),
            "n_pl_evaluated": int(len(pl_sub)),
            "n_b1_with_pl_resid": int(b1_pl_mask.sum()),
            "n_b1_without_pl_resid": int((~b1_pl_mask).sum()),
            "n_b1_missing_ruwe": int(b1_ruwe_na.sum()),
            "n_b1_field_pl_missing_ruwe": int((b1_pl_mask & b1_ruwe_na & (gold_df["host_environment"] == "MILKY_WAY_FIELD")).sum()),
            "n_pl_severe_outlier": int(df["pl_severe_outlier_flag"].map(is_true_flag).sum()),
            "n_pl_cloud_overluminous_fg": int(df["pl_cloud_overluminous_fg_flag"].map(is_true_flag).sum()),
            "n_pl_ridge_mismatch": int(df["pl_ridge_mismatch_flag"].map(is_true_flag).sum()),
            "n_mc_foreground_plx": int(df["mc_foreground_plx_flag"].map(is_true_flag).sum()),
            "n_multi_1o2o_total": int(len(m1o2o)),
            "n_multi_1o2o_with_pl": int(pd.to_numeric(m1o2o["pl_resid_mag"], errors="coerce").notna().sum()),
            "median_pl_resid_multi_1o2o_mag": _median_or_none(m1o2o["pl_resid_mag"]),
            "median_pl_resid_b1_multi_1o2o_mag": _median_or_none(m1o2o_b1["pl_resid_mag"]),
            "n_crowded_ge_0p05mag": int((pd.to_numeric(df["crowding_delta_mag_2p5arc"], errors="coerce") >= 0.05).sum()),
            "n_crowded_ge_0p35mag_total": int((pd.to_numeric(df["crowding_delta_mag_2p5arc"], errors="coerce") >= 0.35).sum()),
            "n_crowded_unbound_ge_0p35mag": int((pd.to_numeric(df["crowding_delta_mag_unbound_2p5arc"], errors="coerce") >= 0.35).sum()),
            "n_halo_6_30_raw": int(df["halo_reason"].fillna("CLEAN_ISOLATED").astype(str).isin(["GAIA_WING_BLEND_6ARC", "BRIGHT_STAR_HALO_GLARE_30ARC", "BRIGHT_HALO_10ARCSEC"]).sum()),
            "n_halo_6_30_rescued_comoving": int((df["halo_reason"].fillna("CLEAN_ISOLATED").astype(str).isin(["GAIA_WING_BLEND_6ARC", "BRIGHT_STAR_HALO_GLARE_30ARC", "BRIGHT_HALO_10ARCSEC"]) & df["halo_6_30_is_physical_wide"].map(is_true_flag)).sum()),
            "n_b2_chromatic_only": int((bin_df["veto_reasons"].fillna("").astype(str) == "ZTF_CHROMATIC_BLUE_COMPANION_DILUTION").sum()),
            "median_pl_resid_b1_dcep_mag": _median_or_none(b1_dcep["pl_resid_mag"]),
            "mad_centered_pl_resid_b1_dcep_mag": mad_c_all,
            "norm_mad_centered_pl_resid_b1_dcep_mag": nmad_c_all,
            "mad_pl_resid_b1_dcep_mag": nmad_z_all,
            "median_pl_resid_b1_dcep_lmc_mag": _median_or_none(b1_dcep_lmc["pl_resid_mag"]),
            "mad_centered_pl_resid_b1_dcep_lmc_mag": mad_c_lmc,
            "norm_mad_centered_pl_resid_b1_dcep_lmc_mag": nmad_c_lmc,
            "mad_pl_resid_b1_dcep_lmc_mag": nmad_z_lmc,
            "median_pl_resid_b1_dcep_smc_mag": _median_or_none(b1_dcep_smc["pl_resid_mag"]),
            "mad_centered_pl_resid_b1_dcep_smc_mag": mad_c_smc,
            "norm_mad_centered_pl_resid_b1_dcep_smc_mag": nmad_c_smc,
            "median_pl_resid_b1_dcep_mw_mag": _median_or_none(b1_dcep_mw["pl_resid_mag"]),
            "mad_centered_pl_resid_b1_dcep_mw_mag": mad_c_mw,
            "norm_mad_centered_pl_resid_b1_dcep_mw_mag": nmad_c_mw,
        },
        "b1_followup_priorities": {
            "n_total": int(len(f_df)),
            "n_nss_mult_or_supp": int((gold_df["in_nss_multiple_orbits"].map(is_true_flag) | gold_df["in_nss_two_body_orbit_supp"].map(is_true_flag)).sum()),
            "n_ogle_tight_non_cep_le0p3": int(f_df["priority_flags"].astype(str).str.contains("OGLE_TIGHT_", regex=False).sum()) if len(f_df) > 0 else 0,
            "n_ogle_tight_ecl": int(f_df["priority_flags"].astype(str).str.contains("OGLE_TIGHT_ECL", regex=False).sum()) if len(f_df) > 0 else 0,
            "n_ogle_tight_rrlyr": int(f_df["priority_flags"].astype(str).str.contains("OGLE_TIGHT_RRLYR", regex=False).sum()) if len(f_df) > 0 else 0,
            "n_ogle_tight_dsct": int(f_df["priority_flags"].astype(str).str.contains("OGLE_TIGHT_DSCT", regex=False).sum()) if len(f_df) > 0 else 0,
        },
        "ztf_and_ir_stats": {
            "n_ztf_visible_ge12p5": int(p1_sum.get("n_ztf_visible_ge12p5", 0)),
            "n_ztf_dl_errors": int(p1_sum.get("n_ztf_dl_errors", 0)),
            "n_ztf_analyzed_ge30": int(len(ztf_sub)),
            "n_ztf_var_confirmed": int(ztf_sub["ztf_var_confirmed"].map(is_true_flag).sum()),
            "n_ztf_flat_refutation": int(ztf_sub["ztf_flat_refutation"].map(is_true_flag).sum()),
            "n_ztf_period_match_1x": int((ztf_sub["ztf_period_match"].astype(str) == "MATCH_1X").sum()),
            "n_ztf_eb_double_period": int(ztf_sub["ztf_eb_double_period_flag"].map(is_true_flag).sum()),
            "ztf_chromatic_counts": {str(k): int(v) for k, v in ztf_sub["ztf_chromatic_class"].fillna("NO_DUAL_BAND").value_counts().to_dict().items()},
            "n_allwise_matches": int(pd.to_numeric(df.get("allwise_w1"), errors="coerce").notna().sum()),
            "n_neowise_ge6_visits": int((pd.to_numeric(df.get("n_neowise_visits"), errors="coerce") >= 6).sum()),
            "n_wise_saturated": int(df["wise_saturated"].map(is_true_flag).sum()),
        },
        "vsx_validation": {
            "n_vsx_independent": int(len(vsx_indep)),
            "n_vsx_gaia_derived": int(df["vsx_provenance"].fillna("").isin(["VSX_GAIA_AUTO", "VSX_GAIA_ALERT", "VSX_GAIA_DERIVED"]).sum()),
            "matrix_by_group": vsx_matrix,
            "n_vsx_indep_cep": int(len(v_cep)),
            "n_vsx_indep_cep_in_b1_b2": int(v_cep["final_bucket"].isin(b12_set).sum()),
            "n_vsx_indep_impostors": int(len(v_imp)),
            "n_vsx_indep_impostors_removed_from_b1": int((v_imp["final_bucket"] != BUCKET_B1_GOLD_CEPHEID).sum()),
        },
        "ogle_validation": {
            "n_ogle_matched": int(len(ogle_sub)),
            "matrix_by_class": ogle_matrix,
            "n_ogle_cep": int(len(o_cep)),
            "n_ogle_cep_in_b1_b2": int(o_cep["final_bucket"].isin(b12_set).sum()),
            "n_ogle_cep_same_type_b1_b2": _ogle_same_type("CEP", "DCEP"),
            "n_ogle_t2cep_same_type_b1_b2": _ogle_same_type("T2CEP", "T2CEP"),
            "n_ogle_acep_same_type_b1_b2": _ogle_same_type("ACEP", "ACEP"),
            "n_ogle_impostors": int(len(o_imp)),
            "n_ogle_impostors_removed_from_b1": int((o_imp["final_bucket"] != BUCKET_B1_GOLD_CEPHEID).sum()),
        },
    }

    with PHASE2_JSON.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write(dumps_strict_json(sanitize_json(summary), indent=2) + "\n")

    print("=== Color #27 Phase 2 Summary ===")
    print(f"Total Cepheids: {summary['n_total']:,} (unique={summary['n_unique_source_id']:,}, orphans={summary['n_orphans_rescued']})")
    print("Environments:", env_counts)
    for b in ALL_BUCKETS:
        n = bucket_counts[b]
        print(f"  {b:52s}: {n:6d} ({100.0*n/len(df):5.1f}%)")
    print("B5 Reasons:", summary["b5_reason_counts"])
    print("B2 Reasons:", summary["b2_reason_counts"])
    print("B3 Reasons:", summary["b3_reason_counts"])
    print("B4 Reasons:", summary["b4_reason_counts"])
    print("B1 Follow-up Watchlist:", summary["b1_followup_priorities"])
    print("Trap #27:", json.dumps(summary["trap27_stats"], indent=2))
    print("ZTF/IR:", json.dumps(summary["ztf_and_ir_stats"], indent=2))
    print(f"VSX indep={len(vsx_indep):,}, OGLE-IV matched={len(ogle_sub):,}")


if __name__ == "__main__":
    main()
