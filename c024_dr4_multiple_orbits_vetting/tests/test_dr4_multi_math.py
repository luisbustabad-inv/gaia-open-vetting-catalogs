"""Offline unit tests for Color #24 (Gaia DR4 Multiple Orbits & Dynamical Stability)."""

from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

SRC_DIR = Path(__file__).resolve().parents[1] / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from dr4_multi_math import (
    ALL_BUCKETS,
    ARCH_DOUBLE_KEPLERIAN_TRIPLE,
    ARCH_KEPLERIAN_PLUS_OUTER_TREND,
    ARCH_PULSATOR_PLUS_BINARY_OR_TREND,
    ARCH_RV_CONSTRAINED_MULTIPLANET,
    BUCKET_CLEAN_DOUBLE_ORBIT_TRIPLE,
    BUCKET_CLEAN_ORBIT_TREND_OR_MULTIPLANET,
    BUCKET_DYNAMICAL_IMPOSTOR_SPURIOUS_PINNED_VIM,
    BUCKET_PULSATOR_OR_VARIABILITY,
    BUCKET_SUPP_MARGINAL_OR_CROWDED,
    KOZAI_LIDOV_CRIT_DEG,
    MJUP_PER_MSUN,
    analyze_ztf_multiple_curve,
    check_period_commensurability,
    classify_dr4_multiple_system,
    classify_wide_companion_kinematics,
    compute_mutual_inclination_branches,
    evaluate_mardling_aarseth_stability,
    evaluate_resolved_bound_wide_companion,
    evaluate_substellar_multiplanet_hill_stability,
    evaluate_triple_dark_remnant_and_glare,
    harmonize_multiple_orbit_row,
    is_holl23_spurious_astrometric_scanangle,
    mardling_aarseth_p_ratio_crit,
    refine_ztf_eclipse_full_band,
    thiele_innes_to_campbell,
)


def _base_nss_mo_row(**kw):
    row = {
        "source_id": "1234567890123456789",
        "solution_id": "4329405996008407073",
        "solution_type": "OrbitalAlternativeMultiple",
        "significance": 25.0,
        "gof": 1.2,
        "bic": -50.0,
        "parallax": 10.0,
        "period": 1200.0,
        "period_error": 10.0,
        "eccentricity": 0.2,
        "eccentricity_error": 0.05,
        "semi_major_axis": 12.0,
        "semi_major_axis_error": 0.5,
        "inclination": 45.0,
        "inclination_error": 2.0,
        "arg_periastron": 30.0,
        "pos_ascending_node": 20.0,
        "pos_ascending_node_error": 3.0,
        "period2": 40.0,
        "period2_error": 0.4,
        "eccentricity2": 0.1,
        "eccentricity2_error": 0.02,
        "semi_major_axis2": 1.5,
        "semi_major_axis2_error": 0.1,
        "inclination2": 80.0,
        "inclination2_error": 3.0,
        "arg_periastron2": 150.0,
        "pos_ascending_node2": 110.0,
        "pos_ascending_node2_error": 4.0,
    }
    row.update(kw)
    return row


def test_trap23a_swaps_inverted_orbital_alternative_multiple():
    r = _base_nss_mo_row(
        period=1200.0, period_error=10.0, eccentricity=0.25, semi_major_axis=15.0, inclination=30.0, pos_ascending_node=10.0,
        period2=25.0, period2_error=0.2, eccentricity2=0.05, semi_major_axis2=1.1, inclination2=85.0, pos_ascending_node2=120.0,
    )
    h = harmonize_multiple_orbit_row(r, source_table="nss_multiple_orbits", sol_rank=0)
    assert h["architecture_family"] == ARCH_DOUBLE_KEPLERIAN_TRIPLE
    assert h["period_order_swapped"] is True
    assert h["p_in_d"] == pytest.approx(25.0)
    assert h["p_out_d"] == pytest.approx(1200.0)
    assert h["e_in"] == pytest.approx(0.05)
    assert h["e_out"] == pytest.approx(0.25)
    assert h["a0_in_mas"] == pytest.approx(1.1)
    assert h["a0_out_mas"] == pytest.approx(15.0)
    assert h["inc_in_deg"] == pytest.approx(85.0)
    assert h["inc_out_deg"] == pytest.approx(30.0)
    assert h["node_in_deg"] == pytest.approx(120.0)
    assert h["node_out_deg"] == pytest.approx(10.0)
    assert h["arg_peri_in_deg"] == pytest.approx(150.0)
    assert h["arg_peri_out_deg"] == pytest.approx(30.0)


def test_trap23a_does_not_swap_ordered_sb1sb1_and_carries_k2():
    r = _base_nss_mo_row(
        solution_type="SB2SB1",
        period=5.0, eccentricity=0.02, semi_amplitude_primary=40.0, semi_amplitude_secondary=45.0,
        period2=500.0, eccentricity2=0.3, semi_amplitude_primary2=8.0,
        inclination=float("nan"), inclination2=float("nan"),
        semi_major_axis=float("nan"), semi_major_axis2=float("nan"),
        bootstrap_probability=0.99, bootstrap_probability2=0.95,
    )
    h = harmonize_multiple_orbit_row(r, source_table="nss_multiple_orbits")
    assert h["period_order_swapped"] is False
    assert h["p_in_d"] == pytest.approx(5.0)
    assert h["p_out_d"] == pytest.approx(500.0)
    assert h["k1_in_km_s"] == pytest.approx(40.0)
    assert h["k2_in_km_s"] == pytest.approx(45.0)
    assert h["k1_out_km_s"] == pytest.approx(8.0)
    assert h["f_mass_in_msun"] > 0.0
    assert h["f_mass_out_msun"] > 0.0


def test_trap23a_sb2sb1_k2_follows_orbit1_if_swapped():
    r = _base_nss_mo_row(
        solution_type="SB2SB1",
        period=400.0, semi_amplitude_primary=12.0, semi_amplitude_secondary=15.0,
        period2=10.0, semi_amplitude_primary2=30.0,
        inclination=float("nan"), inclination2=float("nan"),
    )
    h = harmonize_multiple_orbit_row(r, source_table="nss_multiple_orbits")
    assert h["period_order_swapped"] is True
    assert math.isnan(h["k2_in_km_s"])
    assert h["k1_in_km_s"] == pytest.approx(30.0)
    assert h["k1_out_km_s"] == pytest.approx(12.0)


def test_trap23b_pulsation_sb1_routed_to_bucket4_no_stability():
    r = _base_nss_mo_row(
        solution_type="PulsationSB1",
        period=512.0, semi_amplitude_primary=10.0,
        period2=5.4321, semi_amplitude_primary2=18.0,
        inclination=float("nan"), inclination2=float("nan"),
    )
    h = harmonize_multiple_orbit_row(r, source_table="nss_multiple_orbits", ceph_periods_d=(5.435,))
    assert h["architecture_family"] == ARCH_PULSATOR_PLUS_BINARY_OR_TREND
    assert h["puls_period_d"] == pytest.approx(5.4321)
    assert h["binary_orb_period_d"] == pytest.approx(512.0)
    assert h["puls_match_src"] == "CEPHEID"
    assert h["stability_verdict"] == "NOT_APPLICABLE"
    c = classify_dr4_multiple_system(h)
    assert c["final_bucket"] == BUCKET_PULSATOR_OR_VARIABILITY


def test_trap23b_pulsation_trend_sb1_routed_to_bucket4():
    r = _base_nss_mo_row(
        solution_type="PulsationTrendSB1",
        period=12.5, period2=float("nan"), semi_amplitude_primary=15.0,
        first_derivative_velocity=0.01, first_derivative_velocity_error=0.001,
        inclination=float("nan"), inclination2=float("nan"),
    )
    h = harmonize_multiple_orbit_row(r, source_table="nss_multiple_orbits")
    assert h["architecture_family"] == ARCH_PULSATOR_PLUS_BINARY_OR_TREND
    assert h["puls_period_d"] == pytest.approx(12.5)
    assert h["rv_trend_snr"] == pytest.approx(10.0)
    assert classify_dr4_multiple_system(h)["final_bucket"] == BUCKET_PULSATOR_OR_VARIABILITY


def test_trap23c_unique_solution_uid_despite_global_solution_id():
    r1 = _base_nss_mo_row(source_id="1000000000000000001")
    r2 = _base_nss_mo_row(source_id="1000000000000000001", solution_type="SB1SB1", period=3.0, period2=200.0)
    h1 = harmonize_multiple_orbit_row(r1, source_table="nss_multiple_orbits", sol_rank=0)
    h2 = harmonize_multiple_orbit_row(r2, source_table="nss_multiple_orbits", sol_rank=1)
    assert h1["solution_id"] == h2["solution_id"]
    assert h1["solution_uid"] != h2["solution_uid"]


def test_trap23d_rvcm_unit_conversions_and_prv1_not_second_orbit():
    row = {
        "source_id": "704967037090946688",
        "source_name": "55 Cnc",
        "solution_type": "OrbitalAlternativeExtRvConstrained",
        "fit_bic": -120.0,
        "parallax": 79.4,
        "period1": 259.879425, "period1_error_p": 0.2, "period1_error_m": 0.1,
        "eccentricity1": 0.05, "eccentricity1_error_p": 0.01, "eccentricity1_error_m": 0.01,
        "semi_major_axis1": 0.2, "semi_major_axis1_error_p": 0.02, "semi_major_axis1_error_m": 0.02,
        "inclination1": math.pi / 3.0, "inclination1_error_p": 0.05, "inclination1_error_m": 0.05,
        "argument_periastron1": math.pi / 2.0,
        "longitude_node1": math.pi, "longitude_node1_error_p": 0.1, "longitude_node1_error_m": 0.1,
        "m1": 0.967, "m2_lower": 10.475655146, "m3_lower": float("nan"), "n_plan": 2,
        "p_rv1": 259.880, "k_rv1": 750.0, "k_rv1_error_p": 10.0, "k_rv1_error_m": 10.0,
        "m_plan_rv1": 0.15,
    }
    h = harmonize_multiple_orbit_row(row, source_table="rv_constrained_multiple_systems", sol_rank=0)
    assert h["architecture_family"] == ARCH_RV_CONSTRAINED_MULTIPLANET
    assert math.isnan(h["p_out_d"])
    assert h["rvcm_p_rv1_matches_p1"] is True
    assert h["inc_in_deg"] == pytest.approx(60.0)
    assert h["arg_peri_in_deg"] == pytest.approx(90.0)
    assert h["node_in_deg"] == pytest.approx(180.0)
    assert h["k1_in_km_s"] == pytest.approx(0.75)
    assert h["rvcm_m2_msun"] == pytest.approx(10.475655146 / MJUP_PER_MSUN)
    assert classify_dr4_multiple_system(h)["final_bucket"] == BUCKET_CLEAN_ORBIT_TREND_OR_MULTIPLANET


def test_trap23d_rvcm_double_orbit_55cnc_like_clean_b1():
    row = {
        "source_id": "704967037090946688",
        "source_name": "55 Cnc",
        "solution_type": "OrbitalAlternativeMultipleExtRvConstrained",
        "fit_bic": -200.0,
        "parallax": 79.4,
        "period1": 259.879425, "eccentricity1": 0.05, "inclination1": 1.0, "longitude_node1": 0.5,
        "period2": 5563.15, "eccentricity2": 0.05, "eccentricity2_error_p": 0.02, "eccentricity2_error_m": 0.02,
        "inclination2": 1.0, "longitude_node2": 0.6,
        "m1": 0.967, "m2_lower": 0.31, "m3_lower": 3.77, "n_plan": 2,
        "p_rv1": 259.88, "k_rv1": 100.0,
    }
    h = harmonize_multiple_orbit_row(row, source_table="rv_constrained_multiple_systems")
    assert h["architecture_family"] == ARCH_DOUBLE_KEPLERIAN_TRIPLE
    assert h["stability_verdict"] == "DYNAMICAL_STABLE_HIERARCHICAL"
    assert classify_dr4_multiple_system(h)["final_bucket"] == BUCKET_CLEAN_DOUBLE_ORBIT_TRIPLE


def test_trap23e_boundary_pinning_50000d_and_1d_astrom():
    h_ceil = harmonize_multiple_orbit_row(_base_nss_mo_row(period=50000.0), source_table="nss_multiple_orbits")
    assert h_ceil["is_boundary_pinned_period"] is True
    assert classify_dr4_multiple_system(h_ceil)["final_bucket"] == BUCKET_DYNAMICAL_IMPOSTOR_SPURIOUS_PINNED_VIM

    h_floor = harmonize_multiple_orbit_row(_base_nss_mo_row(period2=1.0005), source_table="nss_multiple_orbits")
    assert h_floor["is_boundary_pinned_period"] is True
    assert classify_dr4_multiple_system(h_floor)["final_bucket"] == BUCKET_DYNAMICAL_IMPOSTOR_SPURIOUS_PINNED_VIM


def test_trap23e_ecc_pinning_flagged():
    h = harmonize_multiple_orbit_row(_base_nss_mo_row(eccentricity=0.992), source_table="nss_multiple_orbits")
    assert h["is_boundary_pinned_ecc"] is True
    assert classify_dr4_multiple_system(h)["final_bucket"] == BUCKET_DYNAMICAL_IMPOSTOR_SPURIOUS_PINNED_VIM


def test_trap23e_short_period_sb1_not_astrometric_floor_pinned():
    r = _base_nss_mo_row(solution_type="SB1SB1", period=0.45, period2=150.0, inclination=float("nan"), inclination2=float("nan"))
    h = harmonize_multiple_orbit_row(r, source_table="nss_multiple_orbits")
    assert h["is_boundary_pinned_period"] is False


def test_mutual_inclination_branches_unambiguous_kozai():
    # Orthogonal planes (90 deg): both branches yield 90 deg -> UNAMBIGUOUS_KOZAI_LIDOV
    m = compute_mutual_inclination_branches(90.0, 0.0, 90.0, 90.0)
    assert m["i_mut_branch1_deg"] == pytest.approx(90.0)
    assert m["i_mut_branch2_deg"] == pytest.approx(90.0)
    assert m["kozai_lidov_status"] == "UNAMBIGUOUS_KOZAI_LIDOV"


def test_mutual_inclination_branches_branch_dependent_kozai():
    # i1=i2=45, dOmega=0 -> branch1 = 0 deg (coplanar), branch2 = 90 deg (Kozai!)
    m = compute_mutual_inclination_branches(45.0, 10.0, 45.0, 10.0)
    assert m["i_mut_min_deg"] == pytest.approx(0.0, abs=1e-6)
    assert m["i_mut_max_deg"] == pytest.approx(90.0, abs=1e-6)
    assert m["kozai_lidov_status"] == "BRANCH_DEPENDENT_KOZAI_LIDOV"


def test_mutual_inclination_branches_unambiguous_non_kozai():
    m = compute_mutual_inclination_branches(10.0, 0.0, 15.0, 0.0)
    assert m["i_mut_min_deg"] == pytest.approx(5.0)
    assert m["i_mut_max_deg"] == pytest.approx(25.0)
    assert m["kozai_lidov_status"] == "UNAMBIGUOUS_NON_KOZAI"


def test_mutual_inclination_unmeasured_when_nan():
    m = compute_mutual_inclination_branches(45.0, float("nan"), 30.0, 20.0)
    assert m["kozai_lidov_status"] == "UNMEASURED"
    assert math.isnan(m["i_mut_min_deg"])


def test_mardling_aarseth_exact_formula_values():
    c0 = mardling_aarseth_p_ratio_crit(0.0, q_out=0.0, i_mut_deg=0.0)
    assert c0 == pytest.approx(2.8 ** 1.5, rel=1e-6)
    c_ret = mardling_aarseth_p_ratio_crit(0.0, q_out=0.0, i_mut_deg=180.0)
    assert c_ret == pytest.approx((2.8 ** 1.5) * (0.7 ** 1.5), rel=1e-6)
    c_ecc = mardling_aarseth_p_ratio_crit(0.5, q_out=0.5, i_mut_deg=0.0)
    assert c_ecc > c0 * 2.5


def test_mardling_aarseth_verdicts_stable_marginal_unstable_alias():
    s_ok = evaluate_mardling_aarseth_stability(10.0, 500.0, 0.1, 0.02, q_out=0.5)
    assert s_ok["stability_verdict"] == "DYNAMICAL_STABLE_HIERARCHICAL"

    s_marg = evaluate_mardling_aarseth_stability(10.0, 50.0, 0.1, 0.02, q_out=0.5)
    assert s_marg["stability_verdict"] == "MARGINAL_OR_RETROGRADE_ONLY"

    s_uns = evaluate_mardling_aarseth_stability(10.0, 25.0, 0.3, 0.02, q_out=0.5)
    assert s_uns["stability_verdict"] == "STRICTLY_UNSTABLE_IMPOSTOR"

    s_1to1 = evaluate_mardling_aarseth_stability(100.0, 102.0, 0.0, 0.0)
    assert s_1to1["stability_verdict"] == "STRICTLY_UNSTABLE_IMPOSTOR"

    s_2to1 = evaluate_mardling_aarseth_stability(100.0, 200.5, 0.0, 0.0)
    assert s_2to1["stability_verdict"] == "STRICTLY_UNSTABLE_IMPOSTOR"


def test_mardling_aarseth_respects_measured_prograde_i_mut_max():
    # At P_out/P_in = 4.0, e=0, coplanar crit=4.88, retrograde unmeasured crit=2.75 (marginal).
    # With measured prograde i_mut_max=10 deg, crit_min > 4.0 -> strictly unstable!
    s = evaluate_mardling_aarseth_stability(10.0, 40.0, 0.0, 0.0, i_mut_min_deg=0.0, i_mut_max_deg=10.0)
    assert s["stability_verdict"] == "STRICTLY_UNSTABLE_IMPOSTOR"


def test_kozai_critical_angle_constant():
    assert KOZAI_LIDOV_CRIT_DEG == pytest.approx(39.2315205, rel=1e-5)


def test_thiele_innes_to_campbell_face_on():
    # Face-on circular orbit of a0 = 5 mas: A=5, B=0, F=0, G=5
    a0, inc = thiele_innes_to_campbell(5.0, 0.0, 0.0, 5.0)
    assert a0 == pytest.approx(5.0, rel=1e-6)
    assert inc == pytest.approx(0.0, abs=1e-5)


def test_resolved_bound_wide_companion_kinematics():
    ok = evaluate_resolved_bound_wide_companion(
        host_plx_mas=10.0, host_plx_err_mas=0.1, host_pmra=20.0, host_pmdec=-10.0,
        nb_sep_arcsec=10.0, nb_plx_mas=10.1, nb_plx_err_mas=0.1, nb_pmra=20.5, nb_pmdec=-10.2,
    )
    assert ok["is_bound_wide_companion"] is True
    assert ok["wide_proj_sep_au"] == pytest.approx(1000.0)
    assert ok["wide_dv_tan_kms"] < 1.0

    # Background star with mismatch parallax
    bg = evaluate_resolved_bound_wide_companion(
        host_plx_mas=10.0, host_plx_err_mas=0.1, host_pmra=20.0, host_pmdec=-10.0,
        nb_sep_arcsec=10.0, nb_plx_mas=2.0, nb_plx_err_mas=0.1, nb_pmra=20.1, nb_pmdec=-10.1,
    )
    assert bg["is_bound_wide_companion"] is False

    # Same parallax, too fast tangential velocity (unbound)
    fast = evaluate_resolved_bound_wide_companion(
        host_plx_mas=10.0, host_plx_err_mas=0.1, host_pmra=20.0, host_pmdec=-10.0,
        nb_sep_arcsec=10.0, nb_plx_mas=10.0, nb_plx_err_mas=0.1, nb_pmra=50.0, nb_pmdec=-10.0,
    )
    assert fast["is_bound_wide_companion"] is False

    # Too close (< 2 arcsec) excluded from wide 4th-body flag
    close = evaluate_resolved_bound_wide_companion(
        host_plx_mas=10.0, host_plx_err_mas=0.1, host_pmra=20.0, host_pmdec=-10.0,
        nb_sep_arcsec=1.2, nb_plx_mas=10.0, nb_plx_err_mas=0.1, nb_pmra=20.0, nb_pmdec=-10.0,
    )
    assert close["is_bound_wide_companion"] is False


def test_triple_dark_remnant_glare_single_vs_pair():
    # Sun-like host (1 M_sun, 1 R_sun, 5772 K) with 5 M_sun dark companion -> easily rules out MS and MS+MS pair
    d = evaluate_triple_dark_remnant_and_glare(
        m2_lower_msun=5.0, m1_msun=1.0, m1_lower_msun=0.9,
        fluxratio=float("nan"), fluxratio_lower=0.1, fluxratio_upper=0.5,
        phot_g_mean_mag=10.0, bp_rp=0.82, parallax_mas=10.0,
        teff_ap_k=5772.0, rad_ap_rsun=1.0, lum_ap_lsun=1.0,
        combination_method="ORBITAL_M1",
    )
    assert d["has_dark_remnant_candidate_in_triple"] is True
    assert d["dark_even_if_ms_pair"] is True
    assert d["triple_dark_glare_verdict"] == "DARK_EVEN_IF_MS_PAIR"


def test_triple_dark_remnant_vetoed_by_sig_fluxratio():
    d = evaluate_triple_dark_remnant_and_glare(
        m2_lower_msun=2.5, m1_msun=1.0, m1_lower_msun=0.9,
        fluxratio=0.40, fluxratio_lower=0.35, fluxratio_upper=0.45,
        phot_g_mean_mag=10.0, bp_rp=0.82, parallax_mas=10.0,
        teff_ap_k=5772.0, rad_ap_rsun=1.0,
    )
    assert d["has_dark_remnant_candidate_in_triple"] is False
    assert d["triple_dark_glare_verdict"] == "VETO_FLUXRATIO_LUMINOUS"


def test_triple_dark_remnant_glare_fail_on_bright_giant():
    # Bright luminous giant (R=50 R_sun) outshines a 1.3 M_sun MS companion
    d = evaluate_triple_dark_remnant_and_glare(
        m2_lower_msun=1.3, m1_msun=1.5, m1_lower_msun=1.2,
        fluxratio=float("nan"), fluxratio_lower=float("nan"), fluxratio_upper=float("nan"),
        phot_g_mean_mag=8.0, bp_rp=1.4, parallax_mas=2.0,
        teff_ap_k=4200.0, rad_ap_rsun=50.0,
    )
    assert d["has_dark_remnant_candidate_in_triple"] is False
    assert d["triple_dark_glare_verdict"] == "VETO_GLARE_LT_1"


def test_holl23_scanangle_dominance_guard():
    # Strong Keplerian orbit (32.2) rescues mild scan-angle (sig35=9.0, rchi2=16.0)
    assert is_holl23_spurious_astrometric_scanangle(9.0, 16.0, 32.2) is False
    # Scan-angle dominates orbit -> spurious
    assert is_holl23_spurious_astrometric_scanangle(15.0, 10.0, 12.0) is True
    # Very low reduced chi2 -> spurious even with high orbit_sig
    assert is_holl23_spurious_astrometric_scanangle(10.0, 3.5, 40.0) is True
    # High reduced chi2 -> genuine orbit
    assert is_holl23_spurious_astrometric_scanangle(20.0, 40.0, 15.0) is False


def test_rvs_scan_angle_harmonic_vetoes_sb1sb1():
    r = _base_nss_mo_row(
        solution_type="SB1SB1",
        period=12.0, period2=400.0,
        semi_amplitude_primary=5.0, semi_amplitude_primary2=3.0,
        velocity_scan_angle_sine1=4.5, velocity_scan_angle_cosine1=2.0,
        inclination=float("nan"), inclination2=float("nan"),
    )
    h = harmonize_multiple_orbit_row(r, source_table="nss_multiple_orbits")
    assert h["rv_scan_over_k1"] > 0.80
    assert classify_dr4_multiple_system(h)["final_bucket"] == BUCKET_DYNAMICAL_IMPOSTOR_SPURIOUS_PINNED_VIM


def test_period_commensurability():
    assert check_period_commensurability(2.50, 2.51) is True
    assert check_period_commensurability(1.25, 2.50) is True
    assert check_period_commensurability(5.00, 2.50) is True
    assert check_period_commensurability(3.71, 2.50) is False


def test_analyze_ztf_multiple_curve_detects_positive_mag_inner_eclipse():
    rng = np.random.default_rng(123)
    t = np.sort(rng.uniform(2458500.0, 2459600.0, 360))
    p_true = 2.3456
    ph = ((t - 2458501.0) % p_true) / p_true
    mag = 16.0 + rng.normal(0.0, 0.02, len(t))
    in_ecl = (ph < 0.03) | (ph > 0.97)
    mag[in_ecl] += 0.60  # Dimming = positive magnitude
    df = pd.DataFrame({
        "band": ["zr"] * len(t),
        "oid": ["100"] * len(t),
        "bjd_tdb": t,
        "mag": mag,
        "magerr": np.full(len(t), 0.02),
    })
    res = analyze_ztf_multiple_curve(df, p_in_d=p_true, p_out_d=250.0, seed=7)
    assert res["ztf_eclipse_flag"] is True
    assert res["ztf_blind_bls_depth_mag"] >= 0.40
    assert res["ztf_eclipse_class"] == "ECLIPSING_INNER_ORBIT_MATCH"


def test_analyze_ztf_multiple_curve_flat_noise_not_eclipsing():
    rng = np.random.default_rng(99)
    t = np.sort(rng.uniform(2458500.0, 2459600.0, 250))
    df = pd.DataFrame({
        "band": ["zr"] * len(t),
        "oid": ["200"] * len(t),
        "bjd_tdb": t,
        "mag": 16.5 + rng.normal(0.0, 0.025, len(t)),
        "magerr": np.full(len(t), 0.025),
    })
    res = analyze_ztf_multiple_curve(df, p_in_d=3.0, p_out_d=300.0, seed=11)
    assert res["ztf_eclipse_flag"] is False
    assert res["ztf_eclipse_class"] == "NONE"


def test_analyze_ztf_multiple_curve_extra_period_quadruple_class():
    rng = np.random.default_rng(321)
    t = np.sort(rng.uniform(2458500.0, 2459600.0, 380))
    p_ecl = 1.7321
    ph = ((t - 2458500.5) % p_ecl) / p_ecl
    mag = 15.8 + rng.normal(0.0, 0.02, len(t))
    mag[(ph < 0.03) | (ph > 0.97)] += 0.55
    df = pd.DataFrame({
        "band": ["zr"] * len(t),
        "oid": ["300"] * len(t),
        "bjd_tdb": t,
        "mag": mag,
        "magerr": np.full(len(t), 0.02),
    })
    res = analyze_ztf_multiple_curve(df, p_in_d=14.5, p_out_d=480.0, seed=5)
    assert res["ztf_eclipse_flag"] is True
    assert res["ztf_eclipse_class"] == "ECLIPSING_EXTRA_PERIOD_QUADRUPLE_OR_BLEND"


def test_supplementary_table_routes_to_bucket3():
    h = harmonize_multiple_orbit_row(_base_nss_mo_row(), source_table="nss_multiple_orbits_supp")
    assert h["is_supplementary"] is True
    assert classify_dr4_multiple_system(h)["final_bucket"] == BUCKET_SUPP_MARGINAL_OR_CROWDED


def test_trend_orbit_clean_routes_to_bucket2():
    r = _base_nss_mo_row(
        solution_type="OrbitalAlternativeAcceleration",
        period=450.0, period2=float("nan"), inclination2=float("nan"),
        acceleration_ra=1.2, acceleration_ra_error=0.1,
        acceleration_dec=-0.5, acceleration_dec_error=0.1,
    )
    h = harmonize_multiple_orbit_row(r, source_table="nss_multiple_orbits")
    assert h["architecture_family"] == ARCH_KEPLERIAN_PLUS_OUTER_TREND
    assert h["accel_snr"] > 8.0
    assert h["outer_accel_au_yr2"] == pytest.approx(math.hypot(1.2, -0.5) / 10.0)
    assert classify_dr4_multiple_system(h)["final_bucket"] == BUCKET_CLEAN_ORBIT_TREND_OR_MULTIPLANET


def test_weak_trend_snr_routes_to_bucket3():
    r = _base_nss_mo_row(
        solution_type="OrbitalAlternativeAcceleration",
        period=450.0, period2=float("nan"), inclination2=float("nan"),
        acceleration_ra=0.2, acceleration_ra_error=0.15,
        acceleration_dec=0.1, acceleration_dec_error=0.15,
    )
    h = harmonize_multiple_orbit_row(r, source_table="nss_multiple_orbits")
    assert h["accel_snr"] < 3.0
    assert classify_dr4_multiple_system(h)["final_bucket"] == BUCKET_SUPP_MARGINAL_OR_CROWDED


def test_jerk_period_estimate_positive():
    r = _base_nss_mo_row(
        solution_type="OrbitalAlternativeJerk",
        period=300.0, period2=float("nan"), inclination2=float("nan"),
        acceleration_ra=1.0, acceleration_ra_error=0.1,
        acceleration_dec=0.0, acceleration_dec_error=0.1,
        derivative_acceleration_ra=0.5, derivative_acceleration_ra_error=0.05,
        derivative_acceleration_dec=0.0, derivative_acceleration_dec_error=0.05,
    )
    h = harmonize_multiple_orbit_row(r, source_table="nss_multiple_orbits")
    assert h["p_out_jerk_est_yr"] == pytest.approx(2.0 * math.pi * 1.0 / 0.5)
    assert h["jerk_snr"] == pytest.approx(10.0)


def test_vim_fl_and_bh_refuted_route_to_bucket5():
    h = harmonize_multiple_orbit_row(_base_nss_mo_row(), source_table="nss_multiple_orbits")
    h["has_nss_vim_fl"] = True
    assert classify_dr4_multiple_system(h)["final_bucket"] == BUCKET_DYNAMICAL_IMPOSTOR_SPURIOUS_PINNED_VIM
    h2 = harmonize_multiple_orbit_row(_base_nss_mo_row(), source_table="nss_multiple_orbits")
    h2["is_bh_table_refuted"] = True
    assert classify_dr4_multiple_system(h2)["final_bucket"] == BUCKET_DYNAMICAL_IMPOSTOR_SPURIOUS_PINNED_VIM


def test_classifier_exhaustive_5_buckets_and_valid_names():
    for sol_t in ("OrbitalAlternativeMultiple", "OrbitalAlternativeAcceleration", "PulsationSB1", "SB1SB1"):
        r = _base_nss_mo_row(
            solution_type=sol_t,
            period=400.0,
            period2=20.0 if sol_t in ("OrbitalAlternativeMultiple", "SB1SB1", "PulsationSB1") else float("nan"),
            acceleration_ra=1.0, acceleration_ra_error=0.1,
            acceleration_dec=0.0, acceleration_dec_error=0.1,
        )
        h = harmonize_multiple_orbit_row(r, source_table="nss_multiple_orbits")
        res = classify_dr4_multiple_system(h)
        assert res["final_bucket"] in ALL_BUCKETS


def test_substellar_multiplanet_gladman_hill_vs_stellar_ma01():
    # 47 UMa / ups And-like substellar pair -> Gladman Hill stable (B1!)
    s_ok = evaluate_substellar_multiplanet_hill_stability(
        p_in_d=241.26, p_out_d=1276.46, e_in=0.26, e_out=0.30,
        m1_msun=1.28, m2_msun=2.11 / MJUP_PER_MSUN, m3_msun=3.76 / MJUP_PER_MSUN,
    )
    assert s_ok["delta_hill_mut"] > 2.0 * math.sqrt(3.0)
    assert s_ok["peri_out_over_apo_in"] >= 1.0
    assert s_ok["stability_verdict"] == "DYNAMICAL_STABLE_HIERARCHICAL"

    # GJ 876 2:1 MMR substellar pair -> MARGINAL_OR_RESONANT_MULTIPLANET (B3, NOT B5 impostor!)
    s_res = evaluate_substellar_multiplanet_hill_stability(
        p_in_d=30.09, p_out_d=61.11, e_in=0.256, e_out=0.032,
        m1_msun=0.35, m2_msun=0.85 / MJUP_PER_MSUN, m3_msun=2.42 / MJUP_PER_MSUN,
    )
    assert s_res["stability_verdict"] == "MARGINAL_OR_RESONANT_MULTIPLANET"
    h_res = harmonize_multiple_orbit_row(_base_nss_mo_row(solution_type="OrbitalAlternativeMultiple"), source_table="nss_multiple_orbits")
    h_res.update(s_res)
    v_res = classify_dr4_multiple_system(h_res)
    assert v_res["final_bucket"] == BUCKET_SUPP_MARGINAL_OR_CROWDED
    assert "COMPACT_OR_RESONANT_MULTIPLANET_NEEDS_NBODY" in v_res["veto_reasons"]

    # BD+20 2457-like stellar/BD companion (113.8 M_Jup > 0.08 M_sun) stays under MA01 -> strictly unstable (B5)
    s_bd = evaluate_mardling_aarseth_stability(379.78, 623.24, 0.18, 0.02, q_out=0.5)
    assert s_bd["stability_verdict"] == "STRICTLY_UNSTABLE_IMPOSTOR"


def test_zams_floor_clamps_pair_glare_per_band():
    # Faint cool-ish host where ZAMS(m1_lower=0.80) > observed R=0.35 -> wait: test bright host where ZAMS(m1_lower) < observed flux
    # Use a WD-excluded MS host with overly inflated R=4.0 R_sun vs ZAMS(m1_lower=0.90) ~ 0.8 R_sun:
    # Actually floor pulls ratio DOWN when ZAMS host is brighter than observed (e.g. M_G,0=10 subluminous vs m1_lower=1.0 ZAMS).
    d = evaluate_triple_dark_remnant_and_glare(
        m2_lower_msun=1.5, m1_msun=1.0, m1_lower_msun=1.0,
        fluxratio=float("nan"), fluxratio_lower=float("nan"), fluxratio_upper=float("nan"),
        phot_g_mean_mag=12.0, bp_rp=0.82, parallax_mas=10.0,
        combination_method="ORBITAL_M1",
    )
    assert math.isfinite(d["triple_dark_f_single_eff"])
    assert math.isfinite(d["triple_dark_f_pair_eff"])
    assert d["triple_dark_f_pair_eff"] < d["triple_dark_f_single_eff"]


def test_short_period_dsct_pulsator_guard_keeps_long_period_triples():
    h_long = harmonize_multiple_orbit_row(
        _base_nss_mo_row(solution_type="OrbitalAlternativeMultiple", period=42.2, period2=4194.6),
        source_table="nss_multiple_orbits",
    )
    h_long["vsx_provenance"] = "VSX_INDEPENDENT"
    h_long["vsx_type"] = "DSCT"
    assert classify_dr4_multiple_system(h_long)["final_bucket"] == BUCKET_CLEAN_DOUBLE_ORBIT_TRIPLE

    h_short = dict(h_long, p_in_d=0.40)
    v_short = classify_dr4_multiple_system(h_short)
    assert v_short["final_bucket"] == BUCKET_PULSATOR_OR_VARIABILITY
    assert "VSX_INDEP_PULSATOR(DSCT)" in v_short["veto_reasons"]


def test_wide_companion_kinematic_tiers():
    k_ok = classify_wide_companion_kinematics(1000.0, 1.0, total_mass_msun=2.5)
    assert k_ok["wide_companion_kinematic_tier"] == "STRICT_LE_1X_VESC"
    assert k_ok["bound_wide_dv_over_vesc"] < 1.0

    k_mod = classify_wide_companion_kinematics(5000.0, 1.2, total_mass_msun=2.5)
    assert k_mod["wide_companion_kinematic_tier"] == "MODERATE_1X_TO_2X_VESC"

    # 2211361841901582336-like extreme: 12,664 AU, 4.324 km/s -> v_esc ~ 0.592 -> 7.31x
    k_hi = classify_wide_companion_kinematics(12664.0, 4.324, total_mass_msun=2.5)
    assert k_hi["wide_companion_kinematic_tier"] == "HIGH_DV_GT_2X_VESC"
    assert k_hi["bound_wide_dv_over_vesc"] > 7.0


def test_refine_ztf_eclipse_full_band_multiband_vs_single_band_and_alias():
    rng = np.random.default_rng(17)
    p_true = 7.309
    t_r = np.sort(np.concatenate([rng.uniform(2458200.0, 2459600.0, 320), 2458204.3 + p_true * np.arange(1, 9)]))
    t_g = np.sort(np.concatenate([rng.uniform(2458200.0, 2459600.0, 160), 2458204.3 + p_true * np.arange(10, 16)]))
    ph_r = ((t_r - 2458204.3 + 0.5 * p_true) % p_true) / p_true - 0.5
    ph_g = ((t_g - 2458204.3 + 0.5 * p_true) % p_true) / p_true - 0.5
    in_r = np.abs(ph_r * p_true) <= 0.045
    in_g = np.abs(ph_g * p_true) <= 0.045
    df_mb = pd.DataFrame({
        "band": ["zr"] * len(t_r) + ["zg"] * len(t_g),
        "oid": ["1"] * len(t_r) + ["2"] * len(t_g),
        "bjd_tdb": np.concatenate([t_r, t_g]),
        "mag": np.concatenate([
            15.0 + np.where(in_r, 0.24, 0.0) + rng.normal(0.0, 0.015, len(t_r)),
            15.5 + np.where(in_g, 0.23, 0.0) + rng.normal(0.0, 0.015, len(t_g)),
        ]),
        "magerr": np.full(len(t_r) + len(t_g), 0.015),
    })
    mb = refine_ztf_eclipse_full_band(df_mb, 7.3117)
    assert mb["ztf_multiband_confirmed_eclipse"] is True
    assert mb["ztf_eclipse_vetting_note"] == "CONFIRMED_MULTIBAND_ECLIPSE"
    assert abs(mb["ztf_refined_period_d"] - p_true) < 0.01

    # Single-band zr-only artifact -> NOT confirmed in zg
    df_sb = df_mb.copy()
    df_sb.loc[df_sb["band"] == "zg", "mag"] = 15.5 + rng.normal(0.0, 0.015, len(t_g))
    sb = refine_ztf_eclipse_full_band(df_sb, 7.3117)
    assert sb["ztf_multiband_confirmed_eclipse"] is False
    assert sb["ztf_eclipse_vetting_note"] == "SINGLE_BAND_ZR_ONLY"

    # Pulsation diurnal beat alias: 1/3.313177 + 1.0027379 = 1.30456 -> P = 0.76654 d
    al = refine_ztf_eclipse_full_band(df_mb, 0.7665, p_puls_d=3.313177)
    assert al["ztf_multiband_confirmed_eclipse"] is False
    assert al["ztf_eclipse_vetting_note"] == "PULSATION_DIURNAL_ALIAS"
