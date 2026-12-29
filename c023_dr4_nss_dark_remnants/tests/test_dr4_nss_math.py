"""Offline unit tests for Color #23 (Gaia DR4 NSS dark remnant vetting math & classifier)."""

from __future__ import annotations

import json
import math
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

C23_SRC = Path(__file__).resolve().parents[1] / "src"
if str(C23_SRC) not in sys.path:
    sys.path.insert(0, str(C23_SRC))

from dr4_nss_math import (
    ALL_BUCKETS,
    BUCKET_CLEAN_SOUTH_OR_BRIGHT,
    BUCKET_CLEAN_ZTF_AND_GLARE_VETTED,
    BUCKET_GLARE_OR_QUALITY_NEEDING_SPECTRA,
    BUCKET_LUMINOUS_COMP_EB_OR_TRIPLE,
    BUCKET_REFUTED_SPURIOUS_OR_LPV as BUCKET_REFUTED_SPURIOUS_LPV,
    analyze_ztf_nss_curve,
    classify_dr4_nss_candidate,
    classify_remnant_mass_subclass,
    compute_joint_rv_and_rvs_scatter_diagnostics,
    compute_nss_glare_and_roche_metrics,
    evaluate_fluxratio_posterior,
    evaluate_sb1_missing_wobble,
    is_holl23_spurious_astrometric_scanangle,
    load_ztf_curve_any,
    resolve_best_parallax_and_extinction,
    thiele_innes_to_campbell,
)


# --- [HIGH-1] fluxratio posterior significance tests ---
def test_fluxratio_nan_never_vetoes_gaia_bh5_case() -> None:
    res = evaluate_fluxratio_posterior(float("nan"), 0.12, 0.25)
    assert res["fluxratio_veto_level"] == "UNMEASURED_NO_VETO"
    assert not res["fluxratio_b4_luminous"]
    assert not res["fluxratio_b3_marginal"]


def test_fluxratio_1sigma_ci_gaia_bh8_not_vetoed() -> None:
    # Gaia-BH8: 0.2278 [0.0509, 0.4080] -> SNR ≈ 1.27 < 2.0
    res = evaluate_fluxratio_posterior(0.2278, 0.0509, 0.4080)
    assert res["fluxratio_snr"] < 2.0
    assert not res["fluxratio_b4_luminous"]
    assert not res["fluxratio_b3_marginal"]


def test_fluxratio_b4_at_3sigma_above_0p05() -> None:
    res = evaluate_fluxratio_posterior(0.40, 0.30, 0.50)
    assert res["fluxratio_snr"] >= 3.0
    assert res["fluxratio_b4_luminous"]
    assert not res["fluxratio_b3_marginal"]


def test_fluxratio_b3_marginal_between_2_and_3sigma() -> None:
    res = evaluate_fluxratio_posterior(0.25, 0.14, 0.36)
    assert 2.0 <= res["fluxratio_snr"] < 3.0
    assert not res["fluxratio_b4_luminous"]
    assert res["fluxratio_b3_marginal"]


def test_fluxratio_negative_posterior_unvetoed() -> None:
    res = evaluate_fluxratio_posterior(-0.02, -0.10, 0.05)
    assert not res["fluxratio_b4_luminous"]
    assert not res["fluxratio_b3_marginal"]


# --- Mass sub-classes ---
@pytest.mark.parametrize(
    "m2,exp",
    [
        (1.25, "MASSIVE_WD_1P2_1P4"),
        (1.40, "NEUTRON_STAR_1P4_2P2"),
        (2.20, "MASS_GAP_2P2_3P0"),
        (3.00, "BLACK_HOLE_GE_3P0"),
        (9.50, "BLACK_HOLE_GE_3P0"),
        (0.95, "BELOW_1P2"),
    ],
)
def test_classify_remnant_mass_subclass(m2: float, exp: str) -> None:
    assert classify_remnant_mass_subclass(m2) == exp


# --- Thiele-Innes conversion ---
def test_thiele_innes_to_campbell_face_on() -> None:
    a0, inc = thiele_innes_to_campbell(2.0, 0.0, 0.0, 2.0)
    assert math.isclose(a0, 2.0, rel_tol=1e-6)
    assert math.isclose(inc, 0.0, abs_tol=1e-3)


def test_thiele_innes_to_campbell_edge_on() -> None:
    a0, inc = thiele_innes_to_campbell(3.0, 0.0, 0.0, 0.0)
    assert math.isclose(a0, 3.0, rel_tol=1e-6)
    assert math.isclose(inc, 90.0, abs_tol=1e-3)


def test_thiele_innes_handles_nan() -> None:
    a0, inc = thiele_innes_to_campbell(float("nan"), 1.0, 0.0, 1.0)
    assert math.isnan(a0) and math.isnan(inc)


# --- [HIGH-4] Parallax & extinction cascade ---
def test_parallax_prefers_orbital_and_applies_zp_offset() -> None:
    res = resolve_best_parallax_and_extinction(
        orb_parallax=2.0, orb_parallax_error=0.05,
        gs_parallax=1.2, gs_parallax_error=0.20,
        phot_g_mean_mag=13.0, bp_rp=0.8, glat_deg=35.0,
    )
    assert res["parallax_source"] == "ORBITAL"
    assert math.isclose(res["parallax_used_mas"], 2.03, rel_tol=1e-6)
    assert res["parallax_zp_applied"] is True
    assert not res["no_extinction_low_b_unconstrained"]


def test_parallax_falls_back_to_gaia_source_and_uses_tpb() -> None:
    res = resolve_best_parallax_and_extinction(
        orb_parallax=float("nan"), orb_parallax_error=float("nan"),
        gs_parallax=1.50, gs_parallax_error=0.10,
        phot_g_mean_mag=12.0, bp_rp=0.5, glat_deg=2.0,
        tentative_parallax_bias=0.05,
    )
    assert res["parallax_source"] == "GAIA_SOURCE"
    assert math.isclose(res["parallax_used_mas"], 1.45, rel_tol=1e-6)
    assert res["parallax_zp_applied"] is False
    assert res["no_extinction_low_b_unconstrained"] is True


def test_extinction_cascade_prefers_ap_hot_over_ap_xp() -> None:
    res = resolve_best_parallax_and_extinction(
        orb_parallax=1.0, orb_parallax_error=0.05,
        gs_parallax=1.0, gs_parallax_error=0.05,
        phot_g_mean_mag=11.0, bp_rp=0.4, glat_deg=1.0,
        ap_hot_row={"teff_esphs": 14000.0, "ag_esphs": 1.5, "ebpminrp_esphs": 0.75},
        ap_xp_row={"ag_gspphot": 0.2, "ebpminrp_gspphot": 0.1, "teff_gspphot": 6000.0, "ew_espels_halpha": -1.2},
    )
    assert res["ext_source"] == "AP_HOT_ESPHS"
    assert res["has_measured_extinction"] is True
    assert math.isclose(res["ag_used"], 1.5, rel_tol=1e-6)
    assert not res["no_extinction_low_b_unconstrained"]
    assert math.isclose(res["ew_espels_halpha"], -1.2, rel_tol=1e-6)


# --- [HIGH-4] ZAMS floor & Be-star glare ---
def test_zams_floor_catches_reddened_massive_primary_bhoi058() -> None:
    gl = compute_nss_glare_and_roche_metrics(
        abs_g_dered=4.5, bp_rp_dered=1.4,
        m1_msun=10.0, m1_lower_msun=8.0, m2_lower_msun=3.0,
        period_d=200.0, combination_method="ORBITAL_M1",
        has_measured_extinction=False,
    )
    assert gl["zams_floor_applied"] is True
    assert gl["glare_fail_b4"] is True


def test_emission_be_star_flagged_by_espels() -> None:
    gl = compute_nss_glare_and_roche_metrics(
        abs_g_dered=-1.0, bp_rp_dered=-0.1,
        m1_msun=6.0, m1_lower_msun=5.0, m2_lower_msun=3.0,
        period_d=120.0, combination_method="SB1_M1",
        has_measured_extinction=True, bestar_prob=0.82,
    )
    assert gl["is_emission_be_star"] is True


def test_pure_sb1_requires_860nm_ge_2_for_clean() -> None:
    gl = compute_nss_glare_and_roche_metrics(
        abs_g_dered=4.5, bp_rp_dered=0.8,
        m1_msun=1.0, m1_lower_msun=0.95, m2_lower_msun=1.1,
        period_d=80.0, combination_method="SB1_M1",
        has_measured_extinction=True,
    )
    assert gl["f_ratio_eff_single_ms"] < 2.0
    assert gl["glare_warn_b3"] is True


# --- [HIGH-5] SB1 missing astrometric wobble ---
def test_sb1_missing_wobble_triggered() -> None:
    res = evaluate_sb1_missing_wobble(
        combination_method="SB1_M1", has_any_astrom_orbit=False,
        period_d=200.0, parallax_mas=4.0, parallax_err_mas=0.05,
        ruwe=1.02, m1_msun=1.0, m2_lower_msun=3.0,
    )
    assert res["alpha0_dark_pred_mas"] >= 1.5
    assert res["sb1_missing_wobble_flag"] is True


def test_sb1_missing_wobble_skipped_near_1yr_or_high_ruwe() -> None:
    r_yr = evaluate_sb1_missing_wobble(
        combination_method="SB1_M1", has_any_astrom_orbit=False,
        period_d=365.0, parallax_mas=4.0, parallax_err_mas=0.05,
        ruwe=1.02, m1_msun=1.0, m2_lower_msun=3.0,
    )
    r_rw = evaluate_sb1_missing_wobble(
        combination_method="SB1_M1", has_any_astrom_orbit=False,
        period_d=200.0, parallax_mas=4.0, parallax_err_mas=0.05,
        ruwe=2.1, m1_msun=1.0, m2_lower_msun=3.0,
    )
    assert not r_yr["sb1_missing_wobble_flag"]
    assert not r_rw["sb1_missing_wobble_flag"]


# --- [HIGH-6 & MEDIUM-1] K1/K0 with cot(i)*sigma_i & RVS scatter deficit ---
def test_k1_over_k0_cot_i_error_prevents_false_tension() -> None:
    res = compute_joint_rv_and_rvs_scatter_diagnostics(
        combination_method="ORBITAL_SB1_M1",
        period_d=100.0, eccentricity=0.1,
        semi_major_axis_mas=2.0, semi_major_axis_err_mas=0.05,
        inclination_deg=15.0, inclination_err_deg=10.0,
        parallax_mas=2.0, parallax_err_mas=0.02,
        k1_gaia_km_s=15.0, k1_gaia_err_km_s=1.0,
    )
    assert res["k0_pred_err_km_s"] > 0.3 * res["k0_pred_km_s"]
    assert res["k_consistency_status"] == "CONSISTENT"


def test_k1_over_k0_rv_deficit_detected_when_well_constrained() -> None:
    res = compute_joint_rv_and_rvs_scatter_diagnostics(
        combination_method="ORBITAL_SB1_M1",
        period_d=100.0, eccentricity=0.0,
        semi_major_axis_mas=2.0, semi_major_axis_err_mas=0.02,
        inclination_deg=60.0, inclination_err_deg=1.0,
        parallax_mas=2.0, parallax_err_mas=0.02,
        k1_gaia_km_s=30.0, k1_gaia_err_km_s=1.0,
    )
    assert res["k1_over_k0"] < 0.70
    assert res["k_tension_sigma"] >= 2.0
    assert res["k_consistency_status"] == "RV_DEFICIT_LUMINOUS_PAIR_RISK"


def test_orbital_m1_rvs_scatter_deficit_severe_and_moderate() -> None:
    sev = compute_joint_rv_and_rvs_scatter_diagnostics(
        combination_method="ORBITAL_M1",
        period_d=150.0, eccentricity=0.0,
        semi_major_axis_mas=3.0, semi_major_axis_err_mas=0.05,
        inclination_deg=60.0, inclination_err_deg=2.0,
        parallax_mas=2.0, parallax_err_mas=0.05,
        k1_gaia_km_s=float("nan"), k1_gaia_err_km_s=float("nan"),
        rvs_range_km_s=8.0, rvs_std_km_s=2.5, rvs_n_selected=25,
    )
    mod = compute_joint_rv_and_rvs_scatter_diagnostics(
        combination_method="ORBITAL_M1",
        period_d=150.0, eccentricity=0.0,
        semi_major_axis_mas=3.0, semi_major_axis_err_mas=0.05,
        inclination_deg=60.0, inclination_err_deg=2.0,
        parallax_mas=2.0, parallax_err_mas=0.05,
        k1_gaia_km_s=float("nan"), k1_gaia_err_km_s=float("nan"),
        rvs_range_km_s=35.0, rvs_std_km_s=6.0, rvs_n_selected=15,
    )
    assert sev["rvs_scatter_deficit_level"] == "SEVERE_B5"
    assert mod["rvs_scatter_deficit_level"] == "MODERATE_B3"


# --- ZTF .csv + .json loader & night-binned LONO ---
def test_load_ztf_curve_any_csv_and_json(tmp_path: Path) -> None:
    csv_p = tmp_path / "123456789012345678.csv"
    pd.DataFrame({
        "filtercode": ["zg"] * 5,
        "oid": ["100"] * 5,
        "mjd": [59000.0 + i for i in range(5)],
        "mag": [15.0, 15.02, 14.99, 15.01, 15.0],
        "magerr": [0.02] * 5,
        "catflags": [0] * 5,
    }).to_csv(csv_p, index=False)
    df_csv = load_ztf_curve_any(csv_p, 180.0, 30.0)
    assert len(df_csv) == 5 and set(df_csv["band"]) == {"zg"}

    json_p = tmp_path / "123456789012345679.json"
    json_p.write_text(json.dumps({
        "999": {
            "meta": {"filter": "zr"},
            "lc": [{"mjd": 59100.0 + i, "mag": 16.0, "magerr": 0.03, "catflags": 0} for i in range(4)],
        }
    }), encoding="utf-8")
    df_js = load_ztf_curve_any(json_p, 180.0, 30.0)
    assert len(df_js) == 4 and set(df_js["band"]) == {"zr"}


def test_analyze_ztf_nss_curve_flat_and_long_period_binned() -> None:
    rng = np.random.default_rng(7)
    t = 2459000.0 + np.sort(rng.uniform(0.0, 400.0, 120))
    df_flat = pd.DataFrame({
        "band": ["zr"] * len(t),
        "oid": ["1"] * len(t),
        "bjd_tdb": t,
        "mag": 15.5 + rng.normal(0.0, 0.015, len(t)),
        "magerr": np.full(len(t), 0.02),
    })
    res_flat = analyze_ztf_nss_curve(df_flat, gaia_period_d=25.0)
    assert not res_flat["ztf_eclipse_or_triple_flag"]
    assert not res_flat["ztf_forced_match_flag"]

    # Strong sinusoidal variability at P_Gaia = 20 d (night-binned LONO >= 0.35).
    mag_sin = 15.5 + 0.18 * np.sin(2.0 * np.pi * t / 20.0)
    df_sin = pd.DataFrame({
        "band": ["zr"] * len(t),
        "oid": ["1"] * len(t),
        "bjd_tdb": t,
        "mag": mag_sin,
        "magerr": np.full(len(t), 0.015),
    })
    res_sin = analyze_ztf_nss_curve(df_sin, gaia_period_d=20.0)
    assert res_sin["ztf_forced_r2_lono"] >= 0.70
    assert res_sin["ztf_forced_match_flag"] is True


# --- 5-Bucket Classifier ---
def _base_clean_row(**overrides) -> dict:
    d = {
        "source_id": "1234567890123456789",
        "combination_method": "ORBITAL_SB1_M1",
        "matched_solution_type": "AstroSpectroSB1",
        "m2_lower": 4.2,
        "dec": 25.0,
        "phot_g_mean_mag": 14.5,
        "ztf_n_pts": 150,
        "parallax_snr": 25.0,
        "orbit_significance": 22.0,
        "orbit_gof": 1.2,
        "orbit_eccentricity": 0.3,
        "orbit_period_d": 180.0,
        "sb1_bootstrap_prob": 0.99,
        "sb1_rv_n_good_obs": 20,
        "fluxratio_b4_luminous": False,
        "fluxratio_b3_marginal": False,
        "glare_fail_b4": False,
        "glare_warn_b3": False,
        "is_emission_be_star": False,
        "no_extinction_low_b_unconstrained": False,
        "roche_overfill": False,
        "sb1_missing_wobble_flag": False,
        "rvs_scatter_deficit_level": "NOT_APPLICABLE",
        "k_consistency_status": "CONSISTENT",
        "halo_class": "CLEAN_ISOLATED",
        "vsx_provenance": "NOT_IN_VSX",
        "vsx_type": "",
    }
    d.update(overrides)
    return d


def test_classifier_bucket1_clean_ztf_and_glare_vetted() -> None:
    v = classify_dr4_nss_candidate(_base_clean_row())
    assert v["final_bucket"] == BUCKET_CLEAN_ZTF_AND_GLARE_VETTED
    assert v["sub_class"] == "BLACK_HOLE_GE_3P0"


def test_classifier_bucket2_south_or_bright() -> None:
    v = classify_dr4_nss_candidate(_base_clean_row(dec=-50.0, ztf_n_pts=0))
    assert v["final_bucket"] == BUCKET_CLEAN_SOUTH_OR_BRIGHT


def test_classifier_bucket3_poor_orbit_and_low_lat_ext() -> None:
    v1 = classify_dr4_nss_candidate(_base_clean_row(matched_solution_type="OrbitalPoorlyConstrained"))
    v2 = classify_dr4_nss_candidate(_base_clean_row(no_extinction_low_b_unconstrained=True))
    assert v1["final_bucket"] == BUCKET_GLARE_OR_QUALITY_NEEDING_SPECTRA
    assert v2["final_bucket"] == BUCKET_GLARE_OR_QUALITY_NEEDING_SPECTRA


def test_classifier_bucket3_missing_period_and_significance() -> None:
    v_per = classify_dr4_nss_candidate(_base_clean_row(orbit_period_d=float("nan")))
    v_sig = classify_dr4_nss_candidate(_base_clean_row(orbit_significance=float("nan")))
    assert v_per["final_bucket"] == BUCKET_GLARE_OR_QUALITY_NEEDING_SPECTRA
    assert "MISSING_KEPLERIAN_PERIOD" in v_per["veto_reasons"]
    assert v_sig["final_bucket"] == BUCKET_GLARE_OR_QUALITY_NEEDING_SPECTRA
    assert "MISSING_ORBIT_SIGNIFICANCE" in v_sig["veto_reasons"]


def test_classifier_bucket4_sibling_sb2_and_be_star_and_vsx_eb() -> None:
    assert classify_dr4_nss_candidate(_base_clean_row(has_sibling_sb2_eb_or_puls=True))["final_bucket"] == BUCKET_LUMINOUS_COMP_EB_OR_TRIPLE
    assert classify_dr4_nss_candidate(_base_clean_row(is_emission_be_star=True))["final_bucket"] == BUCKET_LUMINOUS_COMP_EB_OR_TRIPLE
    assert classify_dr4_nss_candidate(_base_clean_row(vsx_provenance="VSX_INDEPENDENT", vsx_type="EA"))["final_bucket"] == BUCKET_LUMINOUS_COMP_EB_OR_TRIPLE


def test_classifier_bucket5_bh_refuted_lpv_spurious_and_sb1_low_boot() -> None:
    assert classify_dr4_nss_candidate(_base_clean_row(is_bh_table_refuted=True))["final_bucket"] == BUCKET_REFUTED_SPURIOUS_LPV
    assert classify_dr4_nss_candidate(_base_clean_row(neo_lpv_or_ir_var_flag=True))["final_bucket"] == BUCKET_REFUTED_SPURIOUS_LPV
    assert classify_dr4_nss_candidate(_base_clean_row(spurious_scanangle_flag=True))["final_bucket"] == BUCKET_REFUTED_SPURIOUS_LPV
    assert classify_dr4_nss_candidate(_base_clean_row(combination_method="SB1_M1", sb1_bootstrap_prob=0.50))["final_bucket"] == BUCKET_REFUTED_SPURIOUS_LPV
    assert classify_dr4_nss_candidate(_base_clean_row(combination_method="SB1_M1", sb1_rv_n_good_obs=8))["final_bucket"] == BUCKET_REFUTED_SPURIOUS_LPV
    assert classify_dr4_nss_candidate(_base_clean_row(combination_method="ORBITAL_M1", rvs_scatter_deficit_level="SEVERE_B5"))["final_bucket"] == BUCKET_REFUTED_SPURIOUS_LPV


def test_classifier_vsx_gaia_auto_does_not_circularly_veto() -> None:
    v = classify_dr4_nss_candidate(_base_clean_row(vsx_provenance="VSX_GAIA_AUTO", vsx_type="EA"))
    assert v["final_bucket"] == BUCKET_CLEAN_ZTF_AND_GLARE_VETTED


def test_all_five_buckets_defined() -> None:
    assert len(ALL_BUCKETS) == 5
    assert ALL_BUCKETS[0] == "CLEAN_DARK_COMPACT_REMNANT_ZTF_AND_GLARE_VETTED"


def test_c022_frozen_zero_diff() -> None:
    repo_root = Path(__file__).resolve().parents[2]
    r = subprocess.run(
        ["git", "-C", str(repo_root), "status", "--porcelain", "--", "c022_dr4_microlensing_vetting"],
        capture_output=True, text=True, check=True,
    )
    assert r.stdout.strip() == "", f"c022 was modified! {r.stdout}"


def test_sb1_missing_wobble_catches_long_period_1911d_outlier() -> None:
    res = evaluate_sb1_missing_wobble(
        combination_method="SB1_M1", has_any_astrom_orbit=False,
        period_d=1911.4, parallax_mas=0.778, parallax_err_mas=0.006,
        ruwe=0.986, m1_msun=8.07, m2_lower_msun=1703.0,
    )
    assert res["alpha0_dark_pred_mas"] > 20.0
    assert res["sb1_missing_wobble_flag"] is True


def test_sb1_rvs_extreme_outlier_rejected_to_bucket5() -> None:
    v = classify_dr4_nss_candidate(_base_clean_row(
        combination_method="SB1_M1", matched_solution_type="SB1",
        k1_gaia_km_s=236.0, rvs_range_km_s=1705.0, rvs_num_selected=52,
    ))
    assert v["final_bucket"] == BUCKET_REFUTED_SPURIOUS_LPV
    assert "SB1_RVS_EXTREME_OUTLIER" in v["veto_reasons"]


def test_analyze_ztf_nss_curve_detects_positive_mag_eclipses() -> None:
    rng = np.random.default_rng(123)
    t = 2459000.0 + np.sort(rng.uniform(0.0, 200.0, 220))
    # Inject 6+ well-sampled nights of +0.45 mag dimming eclipses at P = 2.13 d.
    p_ecl = 2.13
    t_ecl = 2459000.0 + np.array([p_ecl * k + off for k in range(8) for off in (-0.01, 0.0, 0.01)])
    t_all = np.sort(np.concatenate([t, t_ecl]))
    ph = ((t_all - 2459000.0 + 0.5 * p_ecl) % p_ecl) / p_ecl - 0.5
    in_ecl = np.abs(ph * p_ecl) <= 0.05
    mag = 15.0 + np.where(in_ecl, 0.45, 0.0) + rng.normal(0.0, 0.015, len(t_all))
    df_eb = pd.DataFrame({
        "band": ["zr"] * len(t_all),
        "oid": ["1"] * len(t_all),
        "bjd_tdb": t_all,
        "mag": mag,
        "magerr": np.full(len(t_all), 0.02),
    })
    res = analyze_ztf_nss_curve(df_eb, gaia_period_d=float("nan"))
    assert res["ztf_blind_bls_depth_mag"] > 0.25
    assert res["ztf_blind_bls_n_nights"] >= 6
    assert res["ztf_eclipse_or_triple_flag"] is True


def test_bh_refute_reason_nan_not_treated_as_refuted() -> None:
    v = classify_dr4_nss_candidate(_base_clean_row(is_bh_table_refuted=False, bh_confidence_level=1))
    assert v["final_bucket"] == BUCKET_CLEAN_ZTF_AND_GLARE_VETTED


def test_holl23_scanangle_rescues_high_orbit_sig_gaia_bh13_and_flags_true_artifacts() -> None:
    # Gaia-BH13: orbit_sig=32.2 >> sig35=9.0, red_chi2=16.0 -> NOT spurious.
    assert is_holl23_spurious_astrometric_scanangle(9.027, 16.034, 32.217) is False
    # True Level-3 scan-angle artifact: sig35=15.0 > orbit_sig=12.2, red_chi2=4.18 -> spurious.
    assert is_holl23_spurious_astrometric_scanangle(15.024, 4.183, 12.201) is True
    # Very low red_chi2 <= 5.0 even with higher orbit_sig -> spurious.
    assert is_holl23_spurious_astrometric_scanangle(10.0, 3.2, 20.0) is True
    # Bucket 5 veto label uses LE_25 (not GT_25).
    v = classify_dr4_nss_candidate(_base_clean_row(
        spurious_astro_sig35=15.024, spurious_astro_red_chi2=4.183, orbit_significance=12.201,
    ))
    assert v["final_bucket"] == BUCKET_REFUTED_SPURIOUS_LPV
    assert "HOLL23_SPURIOUS_SCANANGLE_SIG35_GE_8_RED_CHI2_LE_25" in v["veto_reasons"]


def test_l1_gaia_bh15_joint_lpv_routed_to_bucket3_not_refuted() -> None:
    v = classify_dr4_nss_candidate(_base_clean_row(
        combination_method="ASTROSPECTROSB1_M1",
        in_bh_two_body_orbit=True,
        bh_confidence_level=1,
        is_bh_table_refuted=False,
        in_vari_lpv=True,
        neo_lpv_or_ir_var_flag=False,
    ))
    assert v["final_bucket"] == BUCKET_GLARE_OR_QUALITY_NEEDING_SPECTRA
    assert "GAIA_DR4_VARI_LPV_JOINT_ORBIT_NEEDING_SPECTRA" in v["veto_reasons"]


def test_sb1_mod_gof_and_high_ruwe_routed_to_bucket3() -> None:
    v_gof = classify_dr4_nss_candidate(_base_clean_row(
        combination_method="SB1_M1", matched_solution_type="SB1", orbit_gof=9.63,
    ))
    assert v_gof["final_bucket"] == BUCKET_GLARE_OR_QUALITY_NEEDING_SPECTRA
    assert "SB1_MOD_GOF" in v_gof["veto_reasons"]

    v_gof_hi = classify_dr4_nss_candidate(_base_clean_row(
        combination_method="SB1_M1", matched_solution_type="SB1", orbit_gof=15.0,
    ))
    assert v_gof_hi["final_bucket"] == BUCKET_REFUTED_SPURIOUS_LPV
    assert "SB1_HIGH_GOF" in v_gof_hi["veto_reasons"]

    v_ruwe = classify_dr4_nss_candidate(_base_clean_row(
        combination_method="SB1_M1", matched_solution_type="SB1",
        has_any_astrom_orbit=False, ruwe=2.86,
    ))
    assert v_ruwe["final_bucket"] == BUCKET_GLARE_OR_QUALITY_NEEDING_SPECTRA
    assert "SB1_HIGH_RUWE_TRIPLE_RISK" in v_ruwe["veto_reasons"]


def test_sb1_high_roche_flat_ztf_missing_ellipsoidal_routed_to_bucket3() -> None:
    v = classify_dr4_nss_candidate(_base_clean_row(
        combination_method="SB1_M1", matched_solution_type="SB1",
        r1_over_rl1=0.52, ztf_n_pts=658, ztf_forced_match_flag=False, ztf_forced_ellip_amp_mag=0.004,
    ))
    assert v["final_bucket"] == BUCKET_GLARE_OR_QUALITY_NEEDING_SPECTRA
    assert "SB1_MISSING_TIDAL_ELLIPSOIDAL_IN_ZTF" in v["veto_reasons"]


def test_orbital_m1_missing_provenance_needs_review() -> None:
    r = _base_clean_row(
        combination_method="ORBITAL_M1",
        matched_solution_type="SB1",
        orbit_period_d=2250.27037,
        orbit_significance=11.3354,
        dec=-45.0,
        ztf_n_pts=0,
    )
    v = classify_dr4_nss_candidate(r)
    assert v["final_bucket"] == BUCKET_GLARE_OR_QUALITY_NEEDING_SPECTRA
    assert "CHECK_ORBITAL_M1_PROVENANCE" in v["veto_reasons"]


def test_orbital_m1_genuine_orbit_retained() -> None:
    r = _base_clean_row(combination_method="ORBITAL_M1", matched_solution_type="Orbital")
    assert classify_dr4_nss_candidate(r)["final_bucket"] == BUCKET_CLEAN_ZTF_AND_GLARE_VETTED


def test_eligible_without_photometry_has_specific_reason() -> None:
    r = _base_clean_row(dec=15.0, phot_g_mean_mag=13.0, ztf_n_pts=0)
    v = classify_dr4_nss_candidate(r)
    assert v["final_bucket"] == BUCKET_CLEAN_SOUTH_OR_BRIGHT
    assert v["veto_reasons"] == "CLEAN_ZTF_ELIGIBLE_FEWER_THAN_12_POINTS"


def test_cut_boundaries_are_inclusive_only_in_magnitude() -> None:
    r = _base_clean_row(dec=-28.0, phot_g_mean_mag=12.5, ztf_n_pts=0)
    assert classify_dr4_nss_candidate(r)["veto_reasons"] == "CLEAN_SOUTH_OR_BRIGHT_NO_UNSAT_ZTF"
    r.update(dec=-27.99, ztf_n_pts=12)
    assert classify_dr4_nss_candidate(r)["final_bucket"] == BUCKET_CLEAN_ZTF_AND_GLARE_VETTED


def test_zams_floor_unifies_single_and_pair_primary_ref() -> None:
    # WD host (M_G,0 ~ 12.5, BP-RP ~ 0.1) with m1_lower=0.65: ZAMS floor must pull pair down to same primary ref!
    g = compute_nss_glare_and_roche_metrics(
        abs_g_dered=12.5, bp_rp_dered=0.1,
        m1_msun=0.65, m1_lower_msun=0.65, m2_lower_msun=1.42,
        period_d=951.4, combination_method="ORBITAL_M1",
        has_measured_extinction=False,
    )
    assert g["f_ratio_eff_pair_ms"] < g["f_ratio_eff_single_ms"]


def test_per_band_zams_floor_independent_at_585_and_860() -> None:
    g = compute_nss_glare_and_roche_metrics(
        abs_g_dered=4.5, bp_rp_dered=0.75,
        m1_msun=0.80, m1_lower_msun=0.76, m2_lower_msun=1.60,
        period_d=422.8, combination_method="ORBITAL_M1",
        has_measured_extinction=True,
    )
    assert math.isfinite(g["f_ratio_single_ms_585nm"])
    assert math.isfinite(g["f_ratio_single_ms_860nm"])
    if g["zams_floor_860nm"] < g["f_ratio_single_ms_860nm"] + 1e-9:
        assert g["f_ratio_single_ms_860nm"] <= g["zams_floor_860nm"] + 1e-9


def test_roche_periastron_warning_for_eccentric_sb1() -> None:
    g = compute_nss_glare_and_roche_metrics(
        abs_g_dered=2.0, bp_rp_dered=0.9,
        m1_msun=1.6, m1_lower_msun=1.4, m2_lower_msun=4.8,
        period_d=3.46, combination_method="SB1_M1",
        rad_ap_rsun=4.0, teff_ap_k=5000.0,
        eccentricity=0.667,
    )
    assert g["r1_over_rl1_periastron"] > g["r1_over_rl1"]
    assert g["r1_over_rl1_periastron"] == pytest.approx(g["r1_over_rl1"] / (1.0 - 0.667), rel=1e-5)
    assert g["roche_periastron_warn"] is True
