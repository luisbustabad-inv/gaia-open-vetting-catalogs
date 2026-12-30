"""Offline unit tests for Color #25 (c025_dr4_compact_companions)."""

from __future__ import annotations

import importlib.util
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

SRC_DIR = Path(__file__).resolve().parents[1] / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from dr4_vcc_math import (
    ALL_BUCKETS,
    BUCKET_B1_CLEAN_ZTF,
    BUCKET_B2_CLEAN_SOUTH_OR_BRIGHT,
    BUCKET_B3_ECLIPSING_OR_LUMINOUS,
    BUCKET_B4_PULSATOR_ROTATOR_UNPHYS,
    BUCKET_B5_REFUTED_BLEND_SPURIOUS,
    TIER_1A,
    TIER_1B,
    TIER_1C,
    analyze_ztf_vcc_lightcurve,
    classify_c025_row,
    classify_compact_tier,
    classify_period_match,
    classify_vsx_vcc,
    evaluate_nss_dynamical_orbit,
    evaluate_resolved_bound_wide_companion,
    evaluate_rvs_consistency,
    evaluate_vcc_host_and_tidal_physics,
    is_holl23_spurious_astrometric_scanangle,
    parse_gaia_vcc_harmonics,
    parse_six_tuple,
    select_best_wide_companion,
)


def _synth_ztf(
    p_orb: float = 0.623,
    n_pts: int = 240,
    a2: float = 0.08,
    a1: float = 0.0,
    a4: float = 0.0,
    color_ratio: float = 1.0,
    drift: float = 0.0,
    noise: float = 0.012,
    seed: int = 42,
) -> pd.DataFrame:
    rng = np.random.default_rng(seed)
    t = np.sort(rng.uniform(58200.0, 60200.0, n_pts))
    fc = np.where(rng.random(n_pts) < 0.45, "zg", "zr")
    ph = 2.0 * np.pi * (t / p_orb)
    amp_scale = np.where(fc == "zg", color_ratio, 1.0)
    if drift != 0.0:
        amp_scale = amp_scale * np.where(t <= np.median(t), 1.0 + drift, 1.0 - drift)
    y = amp_scale * (a1 * np.cos(ph) + a2 * np.cos(2.0 * ph) + a4 * np.cos(4.0 * ph))
    mag = 16.0 + y + rng.normal(0.0, noise, n_pts)
    return pd.DataFrame({
        "oid": np.where(fc == "zg", 101, 202),
        "filtercode": fc,
        "mjd": t,
        "mag": mag,
        "magerr": np.full(n_pts, noise),
        "catflags": np.zeros(n_pts, dtype=int),
        "ra": np.full(n_pts, 180.0),
        "dec": np.full(n_pts, 25.0),
    })


def test_parse_six_tuple_valid_and_invalid() -> None:
    vals = parse_six_tuple("(0.01, 0.08, 0.004, 0.003, 1.5e-14, -0.002)")
    assert len(vals) == 6
    assert vals[1] == pytest.approx(0.08)
    assert abs(vals[4]) < 1e-10
    bad = parse_six_tuple("not_a_tuple")
    assert all(math.isnan(v) for v in bad)
    bad_none = parse_six_tuple(None)
    assert all(math.isnan(v) for v in bad_none)


def test_parse_gaia_vcc_harmonics_ordering_and_chromaticity() -> None:
    row = {
        "harmonic_model_params_g": "(0.005, 0.080, 0.004, 0.003, 1.2e-14, -0.002)",
        "harmonic_model_params_g_error": "(0.001, 0.002, 0.001, 0.001, 1e-15, 0.001)",
        "harmonic_model_params_bp": "(0.004, 0.120, 0.003, 0.002, 2.0e-14, 0.001)",
        "harmonic_model_params_bp_error": "(0.001, 0.003, 0.001, 0.001, 1e-15, 0.001)",
        "harmonic_model_params_rp": "(0.004, 0.060, 0.003, 0.002, 2.0e-14, 0.001)",
        "harmonic_model_params_rp_error": "(0.001, 0.002, 0.001, 0.001, 1e-15, 0.001)",
    }
    h = parse_gaia_vcc_harmonics(row)
    assert h["gaia_a2_g"] == pytest.approx(0.080, rel=1e-4)
    assert h["gaia_a2s_abs_g"] < 1e-10
    assert h["gaia_a1_g"] == pytest.approx(math.hypot(0.005, 0.003), rel=1e-4)
    assert h["gaia_amp_bp_over_rp"] == pytest.approx(2.0, rel=1e-3)
    assert h["gaia_chromatic_sig"] > 5.0
    assert h["gaia_amp_pp_g"] > 0.15
    assert 0.0 <= h["gaia_minima_asym_frac"] <= 1.0


def test_parse_gaia_vcc_harmonics_achromatic_symmetric() -> None:
    row = {
        "harmonic_model_params_g": "(0.0, 0.075, 0.0, 0.0, 0.0, 0.0)",
        "harmonic_model_params_g_error": "(0.001, 0.002, 0.001, 0.001, 1e-15, 0.001)",
        "harmonic_model_params_bp": "(0.0, 0.076, 0.0, 0.0, 0.0, 0.0)",
        "harmonic_model_params_bp_error": "(0.001, 0.002, 0.001, 0.001, 1e-15, 0.001)",
        "harmonic_model_params_rp": "(0.0, 0.074, 0.0, 0.0, 0.0, 0.0)",
        "harmonic_model_params_rp_error": "(0.001, 0.002, 0.001, 0.001, 1e-15, 0.001)",
    }
    h = parse_gaia_vcc_harmonics(row)
    assert h["gaia_a1_over_a2_g"] == pytest.approx(0.0)
    assert h["gaia_minima_diff_g"] == pytest.approx(0.0, abs=1e-6)
    assert h["gaia_amp_bp_over_rp"] == pytest.approx(0.076 / 0.074, rel=1e-4)
    assert h["gaia_chromatic_sig"] < 0.0


def test_tidal_physics_flags_unphysical_long_period_ms_star() -> None:
    res = evaluate_vcc_host_and_tidal_physics(
        phot_g=14.0,
        bp_rp=0.82,
        parallax_mas=10.0,
        parallax_error_mas=0.05,
        ag_est=0.0,
        teff_ap=5770.0,
        radius_flame=1.0,
        mass_flame=1.0,
        m1_nss=float("nan"),
        period_vcc_d=8.5,
        q_med=0.8,
        q_3sig=0.4,
        gaia_a2_g=0.08,
    )
    assert res["host_type"] == "MAIN_SEQUENCE"
    assert res["r1_over_rl1_vcc"] < 0.25
    assert res["a2_max_tidal_mag"] < 0.005
    assert res["unphysical_tidal_amplitude"] is True


def test_tidal_physics_allows_close_roche_filling_ms_binary() -> None:
    res = evaluate_vcc_host_and_tidal_physics(
        phot_g=14.0,
        bp_rp=0.82,
        parallax_mas=10.0,
        parallax_error_mas=0.05,
        ag_est=0.0,
        teff_ap=5770.0,
        radius_flame=1.0,
        mass_flame=1.0,
        m1_nss=float("nan"),
        period_vcc_d=0.42,
        q_med=1.2,
        q_3sig=0.6,
        gaia_a2_g=0.07,
    )
    assert res["unphysical_tidal_amplitude"] is False
    assert res["r1_over_rl1_vcc"] > 0.6


def test_tidal_physics_allows_red_giant_at_long_period() -> None:
    res = evaluate_vcc_host_and_tidal_physics(
        phot_g=11.0,
        bp_rp=1.35,
        parallax_mas=2.0,
        parallax_error_mas=0.05,
        ag_est=0.0,
        teff_ap=4300.0,
        radius_flame=15.0,
        mass_flame=1.4,
        m1_nss=float("nan"),
        period_vcc_d=35.0,
        q_med=1.0,
        q_3sig=0.5,
        gaia_a2_g=0.05,
    )
    assert res["host_type"] == "RED_GIANT_OR_SUBGIANT"
    assert res["unphysical_tidal_amplitude"] is False


def test_tidal_physics_does_not_flag_low_parallax_snr() -> None:
    res = evaluate_vcc_host_and_tidal_physics(
        phot_g=17.5,
        bp_rp=0.82,
        parallax_mas=0.4,
        parallax_error_mas=0.2,
        ag_est=0.0,
        teff_ap=float("nan"),
        radius_flame=float("nan"),
        mass_flame=float("nan"),
        m1_nss=float("nan"),
        period_vcc_d=12.0,
        q_med=0.8,
        q_3sig=0.4,
        gaia_a2_g=0.09,
    )
    assert res["parallax_snr"] < 5.0
    assert res["unphysical_tidal_amplitude"] is False


def test_rvs_consistency_flags_flat_rv_star() -> None:
    res = evaluate_rvs_consistency(
        num_selected_rv=12,
        trimmed_range_rv=6.5,
        range_rv=8.0,
        std_dev_over_rms_err_rv=1.1,
        m1_est_msun=1.0,
        q_3sig=1.0,
        period_vcc_d=0.6,
    )
    assert res["rvs_expected_2k1_i30_kms"] > 100.0
    assert res["rvs_flat_refutes_compact"] is True


def test_rvs_consistency_passes_high_rv_amplitude() -> None:
    res = evaluate_rvs_consistency(
        num_selected_rv=12,
        trimmed_range_rv=180.0,
        range_rv=195.0,
        std_dev_over_rms_err_rv=8.5,
        m1_est_msun=1.0,
        q_3sig=1.0,
        period_vcc_d=0.6,
    )
    assert res["rvs_flat_refutes_compact"] is False


def test_rvs_consistency_skips_few_rvs_epochs() -> None:
    res = evaluate_rvs_consistency(
        num_selected_rv=4,
        trimmed_range_rv=2.0,
        range_rv=3.0,
        std_dev_over_rms_err_rv=0.9,
        m1_est_msun=1.0,
        q_3sig=1.0,
        period_vcc_d=0.6,
    )
    assert res["rvs_flat_refutes_compact"] is False


@pytest.mark.parametrize(
    ("p1", "p2", "expected"),
    [
        (0.500, 0.501, "EXACT_1X"),
        (1.000, 0.500, "DOUBLE_2X"),
        (0.250, 0.500, "HALF_0P5X"),
        (50.0, 0.8, "HIERARCHICAL_OUTER_TRIPLE"),
        (0.10, 0.80, "SHORTER_SUBPERIOD"),
        (0.3333, 0.500, "BEAT_ALIAS_1_2D"),
        (float("nan"), 0.500, "NO_MATCH"),
    ],
)
def test_classify_period_match(p1: float, p2: float, expected: str) -> None:
    assert classify_period_match(p1, p2) == expected


def test_nss_dynamical_orbit_fluxratio_nan_safe() -> None:
    res = evaluate_nss_dynamical_orbit(
        nss_dyn_type="Orbital",
        nss_dyn_period_d=1.2,
        nss_dyn_ecc=0.05,
        nss_combination_method="ORBITAL_M1",
        nss_m1=1.0,
        nss_m1_lower=0.9,
        nss_m2_lower=2.5,
        nss_fluxratio=float("nan"),
        nss_fluxratio_lower=float("nan"),
        nss_fluxratio_upper=float("nan"),
        period_vcc_d=1.2,
        host_type="MAIN_SEQUENCE",
        mg0_mag=4.8,
        teff1_est_k=5772.0,
        r1_est_rsun=1.0,
    )
    assert res["nss_fluxratio_luminous_veto"] is False
    assert res["nss_glare_luminous_veto"] is False  # 2.5 Msun MS would far outshine 1.0 Msun MS (F2/F1 >> 1 -> dark remnant allowed!)
    assert res["nss_f_ratio_eff_single"] > 10.0
    assert res["nss_dyn_period_match"] == "EXACT_1X"


def test_nss_dynamical_orbit_luminous_fluxratio_veto() -> None:
    res = evaluate_nss_dynamical_orbit(
        nss_dyn_type="Orbital",
        nss_dyn_period_d=5.0,
        nss_dyn_ecc=0.1,
        nss_combination_method="ORBITAL_M1",
        nss_m1=1.5,
        nss_m1_lower=1.4,
        nss_m2_lower=0.4,
        nss_fluxratio=0.45,
        nss_fluxratio_lower=0.35,
        nss_fluxratio_upper=0.55,
        period_vcc_d=5.0,
        host_type="RED_GIANT_OR_SUBGIANT",
        mg0_mag=0.8,
        teff1_est_k=4500.0,
        r1_est_rsun=12.0,
    )
    assert res["nss_fluxratio_luminous_veto"] is True
    assert res["nss_fluxratio_sig"] >= 3.0


def test_nss_dynamical_orbit_giant_clean_dark_remnant() -> None:
    res = evaluate_nss_dynamical_orbit(
        nss_dyn_type="SB1",
        nss_dyn_period_d=30.0,
        nss_dyn_ecc=0.2,
        nss_combination_method="SB1_M1",
        nss_m1=1.2,
        nss_m1_lower=1.0,
        nss_m2_lower=2.0,
        nss_fluxratio=float("nan"),
        nss_fluxratio_lower=float("nan"),
        nss_fluxratio_upper=float("nan"),
        period_vcc_d=30.0,
        host_type="RED_GIANT_OR_SUBGIANT",
        mg0_mag=-0.5,
        teff1_est_k=4200.0,
        r1_est_rsun=25.0,
    )
    assert res["nss_glare_luminous_veto"] is True  # 25 Rsun red giant outshines a 2.0 Msun MS star (F2/F1 < 0.5)!
    assert res["nss_f_ratio_eff_single"] < 0.5


def test_resolved_bound_wide_companion_kinematics() -> None:
    res = evaluate_resolved_bound_wide_companion(
        target_plx_mas=5.0,
        target_plx_err_mas=0.05,
        target_pmra=10.0,
        target_pmdec=-5.0,
        target_m1_msun=1.0,
        nbr_sep_arcsec=5.0,
        nbr_plx_mas=5.02,
        nbr_plx_err_mas=0.06,
        nbr_pmra=10.2,
        nbr_pmdec=-4.9,
        nbr_gmag=17.0,
    )
    assert res["bound_wide_sep_au"] == pytest.approx(1000.0)
    assert res["wide_companion_kinematic_tier"] == "BOUND_LE_1X_VESC"
    assert res["bound_wide_dv_over_vesc"] < 1.0


def test_resolved_wide_companion_rejects_background() -> None:
    res = evaluate_resolved_bound_wide_companion(
        target_plx_mas=5.0,
        target_plx_err_mas=0.05,
        target_pmra=10.0,
        target_pmdec=-5.0,
        target_m1_msun=1.0,
        nbr_sep_arcsec=5.0,
        nbr_plx_mas=1.0,
        nbr_plx_err_mas=0.05,
        nbr_pmra=10.0,
        nbr_pmdec=-5.0,
        nbr_gmag=17.0,
    )
    assert res["wide_companion_kinematic_tier"] == "NONE"


def test_holl23_spurious_detection() -> None:
    assert is_holl23_spurious_astrometric_scanangle(gof=3.0, significance=20.0, astro_scanangle_red_chi2=40.0) is True
    assert is_holl23_spurious_astrometric_scanangle(gof=20.0, significance=5.0, astro_scanangle_red_chi2=float("nan")) is True
    assert is_holl23_spurious_astrometric_scanangle(gof=1.5, significance=30.0, astro_scanangle_red_chi2=3.0) is False


def test_ztf_clean_ellipsoidal_recovery() -> None:
    df = _synth_ztf(p_orb=0.6234, a2=0.08, noise=0.012, seed=11)
    res = analyze_ztf_vcc_lightcurve(df, ra_g=180.0, dec_g=25.0, period_vcc_d=0.6234, is_hmjd_utc=False)
    assert res["ztf_morph_class"] == "CLEAN_ELLIPSOIDAL"
    assert res["ztf_r2_harm"] > 0.85
    assert res["ztf_lono_log10_fap"] <= -6.0
    assert res["bls_narrow_eclipse_flag"] is False


def test_ztf_flat_quiet_detected() -> None:
    df = _synth_ztf(p_orb=0.6234, a2=0.0, noise=0.015, seed=12)
    res = analyze_ztf_vcc_lightcurve(df, ra_g=180.0, dec_g=25.0, period_vcc_d=0.6234, is_hmjd_utc=False)
    assert res["ztf_morph_class"] == "FLAT_QUIET"


def test_ztf_chromatic_pulsator_detected() -> None:
    df = _synth_ztf(p_orb=0.6234, a2=0.07, color_ratio=1.85, noise=0.010, seed=13)
    res = analyze_ztf_vcc_lightcurve(df, ra_g=180.0, dec_g=25.0, period_vcc_d=0.6234, is_hmjd_utc=False)
    assert res["ztf_morph_class"] == "CHROMATIC_PULSATOR_OR_SINGLE_HUMP"
    assert res["ztf_amp_g_over_r"] > 1.5


def test_ztf_single_hump_detected() -> None:
    df = _synth_ztf(p_orb=0.6234, a1=0.08, a2=0.02, noise=0.010, seed=14)
    res = analyze_ztf_vcc_lightcurve(df, ra_g=180.0, dec_g=25.0, period_vcc_d=0.6234, is_hmjd_utc=False)
    assert res["ztf_morph_class"] == "CHROMATIC_PULSATOR_OR_SINGLE_HUMP"


def test_ztf_drifting_rotator_detected() -> None:
    df = _synth_ztf(p_orb=0.6234, a2=0.07, drift=0.45, noise=0.010, seed=15)
    res = analyze_ztf_vcc_lightcurve(df, ra_g=180.0, dec_g=25.0, period_vcc_d=0.6234, is_hmjd_utc=False)
    assert res["ztf_morph_class"] == "DRIFTING_SPOTTED_ROTATOR"
    assert res["ztf_amp_drift_frac"] > 0.35


def test_ztf_sharp_eclipse_detected_via_negated_bls() -> None:
    rng = np.random.default_rng(16)
    p_orb = 1.4321
    n_pts = 320
    t = np.sort(rng.uniform(58200.0, 60200.0, n_pts))
    # Add 12 explicit in-eclipse points (positive mag = dimming!)
    t_ecl = 58250.0 + np.arange(12) * 3 * p_orb + rng.uniform(-0.01, 0.01, 12)
    t_all = np.sort(np.concatenate([t, t_ecl]))
    ph = ((t_all - 58250.0 + 0.5 * p_orb) % p_orb) - 0.5 * p_orb
    in_ecl = np.abs(ph) <= 0.03 * p_orb
    mag = 16.0 + np.where(in_ecl, 0.35, 0.0) + rng.normal(0.0, 0.015, len(t_all))
    fc = np.where(rng.random(len(t_all)) < 0.5, "zg", "zr")
    df = pd.DataFrame({
        "oid": np.where(fc == "zg", 101, 202),
        "filtercode": fc,
        "mjd": t_all,
        "mag": mag,
        "magerr": np.full(len(t_all), 0.015),
        "catflags": np.zeros(len(t_all), dtype=int),
        "ra": np.full(len(t_all), 180.0),
        "dec": np.full(len(t_all), 25.0),
    })
    res = analyze_ztf_vcc_lightcurve(df, ra_g=180.0, dec_g=25.0, period_vcc_d=p_orb, is_hmjd_utc=False)
    assert res["bls_narrow_eclipse_flag"] is True
    assert res["bls_depth_mag"] > 0.20  # residual depth after subtracting 2-harmonic sine projection
    assert res["ztf_morph_class"] == "ECLIPSING_SHARP_MINIMA"


def test_ztf_unequal_minima_doubles_period() -> None:
    rng = np.random.default_rng(17)
    p_true = 1.2468
    p_half = 0.5 * p_true
    n_pts = 280
    t = np.sort(rng.uniform(58200.0, 60200.0, n_pts))
    ph = 2.0 * np.pi * (t / p_true)
    # Unequal minima -> strong k=1 at P_true = 2 * P_half.
    y = 0.035 * np.cos(ph) + 0.075 * np.cos(2.0 * ph)
    fc = np.where(rng.random(n_pts) < 0.5, "zg", "zr")
    df = pd.DataFrame({
        "oid": np.where(fc == "zg", 101, 202),
        "filtercode": fc,
        "mjd": t,
        "mag": 16.0 + y + rng.normal(0.0, 0.012, n_pts),
        "magerr": np.full(n_pts, 0.012),
        "catflags": np.zeros(n_pts, dtype=int),
        "ra": np.full(n_pts, 180.0),
        "dec": np.full(n_pts, 25.0),
    })
    res = analyze_ztf_vcc_lightcurve(df, ra_g=180.0, dec_g=25.0, period_vcc_d=p_half, is_hmjd_utc=False)
    assert res["ztf_period_doubled"] is True
    assert res["ztf_p_eval_d"] == pytest.approx(p_true, rel=1e-4)
    assert res["ztf_morph_class"] == "ECLIPSING_SHARP_MINIMA"


def test_ztf_oid_offset_artifact_detected() -> None:
    rng = np.random.default_rng(18)
    n_a, n_b = 40, 40
    t = np.sort(rng.uniform(58200.0, 59500.0, n_a + n_b))
    oid = np.concatenate([np.full(n_a, 101), np.full(n_b, 102)])
    mag = np.concatenate([np.full(n_a, 16.0), np.full(n_b, 16.35)]) + rng.normal(0.0, 0.015, n_a + n_b)
    df = pd.DataFrame({
        "oid": oid,
        "filtercode": np.full(n_a + n_b, "zr"),
        "mjd": t,
        "mag": mag,
        "magerr": np.full(n_a + n_b, 0.015),
        "catflags": np.zeros(n_a + n_b, dtype=int),
        "ra": np.full(n_a + n_b, 180.0),
        "dec": np.full(n_a + n_b, 25.0),
    })
    res = analyze_ztf_vcc_lightcurve(df, ra_g=180.0, dec_g=25.0, period_vcc_d=0.6234, is_hmjd_utc=False)
    assert res["ztf_max_oid_offset_mag"] >= 0.30
    assert res["ztf_morph_class"] == "OID_OFFSET_ARTIFACT"


def test_ztf_insufficient_epochs() -> None:
    df = _synth_ztf(n_pts=18)
    res = analyze_ztf_vcc_lightcurve(df, ra_g=180.0, dec_g=25.0, period_vcc_d=0.6234, is_hmjd_utc=False)
    assert res["ztf_morph_class"] == "INSUFFICIENT_ZTF"


def test_vsx_provenance_and_class_groups() -> None:
    assert classify_vsx_vcc("Gaia DR3 123456", "ELL") == ("VSX_GAIA_AUTO", "VSX_GAIA_AUTO")
    assert classify_vsx_vcc("V1234 Cyg", "ELL") == ("VSX_INDEPENDENT", "VSX_INDEP_ELL")
    assert classify_vsx_vcc("ZTF J0101+0101", "EW") == ("VSX_INDEPENDENT", "VSX_INDEP_EW_EA_EB")
    assert classify_vsx_vcc("ASASSN-V J0202+0202", "RRAB") == ("VSX_INDEPENDENT", "VSX_INDEP_PULSATOR")
    assert classify_vsx_vcc("OGLE-BLG-LPV-1", "SR") == ("VSX_INDEPENDENT", "VSX_INDEP_ROTATOR_LPV")
    assert classify_vsx_vcc("NSV 1234", "HMXB") == ("VSX_INDEPENDENT", "VSX_INDEP_CV_XB")
    assert classify_vsx_vcc(None, None) == ("NOT_IN_VSX", "NOT_IN_VSX")


def test_compact_tier_boundaries() -> None:
    assert classify_compact_tier(1.25) == TIER_1A
    assert classify_compact_tier(0.75) == TIER_1B
    assert classify_compact_tier(0.35) == TIER_1C
    assert classify_compact_tier(float("nan")) == TIER_1C


def test_classifier_zero_vsx_leakage_all_buckets() -> None:
    base = {
        "mod_min_mass_ratio_three_sigma": 1.1,
        "halo_reason": "CLEAN",
        "holl23_spurious_flag": False,
        "in_vari_agn": False,
        "in_qso_candidates": False,
        "rvs_flat_refutes_compact": False,
        "in_vari_rrlyrae": False,
        "in_vari_cepheid": False,
        "in_vari_lpv": False,
        "in_vari_yso": False,
        "neowise_ir_lpv_flag": False,
        "wise_saturated": False,
        "unphysical_tidal_amplitude": False,
        "nss_glare_luminous_veto": False,
        "nss_fluxratio_luminous_veto": False,
        "in_vari_eb": False,
        "in_nss_eclipsing_binary": False,
        "ztf_morph_class": "CLEAN_ELLIPSOIDAL",
        "host_type": "MAIN_SEQUENCE",
    }
    b1, r1, t1 = classify_c025_row({**base, "vsx_name": "Fake EW", "vsx_type": "EW"})
    assert b1 == BUCKET_B1_CLEAN_ZTF
    assert r1 == "ZTF_CLEAN_ELLIPSOIDAL"
    assert t1 == TIER_1A

    b2, _, _ = classify_c025_row({**base, "ztf_morph_class": "INSUFFICIENT_ZTF"})
    assert b2 == BUCKET_B2_CLEAN_SOUTH_OR_BRIGHT

    b3, _, _ = classify_c025_row({**base, "nss_glare_luminous_veto": True})
    assert b3 == BUCKET_B3_ECLIPSING_OR_LUMINOUS

    b3_eb, _, _ = classify_c025_row({**base, "ztf_morph_class": "INSUFFICIENT_ZTF", "in_vari_eb": True, "vari_eb_model_type": "TWOGAUSSIANS", "vari_eb_depth1": 0.35, "vari_eb_depth2": 0.34})
    assert b3_eb == BUCKET_B3_ECLIPSING_OR_LUMINOUS

    b3_eb_asym, _, _ = classify_c025_row({**base, "ztf_morph_class": "INSUFFICIENT_ZTF", "in_vari_eb": True, "vari_eb_model_type": "TWOGAUSSIANS", "vari_eb_depth1": 0.22, "vari_eb_depth2": 0.16})
    assert b3_eb_asym == BUCKET_B3_ECLIPSING_OR_LUMINOUS

    b2_ell, _, _ = classify_c025_row({**base, "halo_reason": "CLEAN_ISOLATED", "ztf_morph_class": "INSUFFICIENT_ZTF", "in_vari_eb": True, "vari_eb_model_type": "ELLIPSOIDAL"})
    assert b2_ell == BUCKET_B2_CLEAN_SOUTH_OR_BRIGHT

    b1_iso, _, _ = classify_c025_row({**base, "halo_reason": "CLEAN_ISOLATED"})
    assert b1_iso == BUCKET_B1_CLEAN_ZTF

    b4, _, _ = classify_c025_row({**base, "unphysical_tidal_amplitude": True})
    assert b4 == BUCKET_B4_PULSATOR_ROTATOR_UNPHYS

    b4_col, _, _ = classify_c025_row({**base, "ztf_morph_class": "INSUFFICIENT_ZTF", "gaia_amp_bp_over_rp": 1.8, "gaia_chromatic_sig": 4.2})
    assert b4_col == BUCKET_B4_PULSATOR_ROTATOR_UNPHYS

    b5_halo, _, _ = classify_c025_row({**base, "halo_reason": "GAIA_NEIGHBOR_BLEND_2P5ARC"})
    assert b5_halo == BUCKET_B5_REFUTED_BLEND_SPURIOUS

    b5_rvs, _, _ = classify_c025_row({**base, "rvs_flat_refutes_compact": True})
    assert b5_rvs == BUCKET_B5_REFUTED_BLEND_SPURIOUS

    assert len(ALL_BUCKETS) == 5


def test_classifier_wise_saturation_guard() -> None:
    row = {
        "mod_min_mass_ratio_three_sigma": 0.8,
        "halo_reason": "CLEAN",
        "ztf_morph_class": "INSUFFICIENT_ZTF",
        "neowise_ir_lpv_flag": True,
        "wise_saturated": True,
    }
    b, _, _ = classify_c025_row(row)
    assert b == BUCKET_B2_CLEAN_SOUTH_OR_BRIGHT


def test_classifier_gaia_vari_eb_not_overruled_by_clean_ztf_ellipsoidal() -> None:
    b_ecl, r_ecl, _ = classify_c025_row({
        "mod_min_mass_ratio_three_sigma": 0.8,
        "halo_reason": "CLEAN_ISOLATED",
        "ztf_morph_class": "CLEAN_ELLIPSOIDAL",
        "in_vari_eb": True,
        "vari_eb_model_type": "TWOGAUSSIANS_WITH_ELLIPSOIDAL_ON_ECLIPSE1",
        "in_nss_eclipsing_binary": True,
    })
    assert b_ecl == BUCKET_B3_ECLIPSING_OR_LUMINOUS
    assert r_ecl == "DR4_VARI_EB_TWOGAUSSIANS_WITH_ELLIPSOIDAL_ON_ECLIPSE1"

    b_ell, _, _ = classify_c025_row({
        "mod_min_mass_ratio_three_sigma": 0.8,
        "halo_reason": "CLEAN_ISOLATED",
        "ztf_morph_class": "CLEAN_ELLIPSOIDAL",
        "in_vari_eb": True,
        "vari_eb_model_type": "ELLIPSOIDAL",
        "in_nss_eclipsing_binary": True,
    })
    assert b_ell == BUCKET_B1_CLEAN_ZTF


def test_roche_lobe_overflow_vetoes_contact_binary_only_at_high_plx_snr() -> None:
    b_ov, r_ov, _ = classify_c025_row({
        "mod_min_mass_ratio_three_sigma": 0.7,
        "halo_reason": "CLEAN_ISOLATED",
        "ztf_morph_class": "CLEAN_ELLIPSOIDAL",
        "parallax_snr": 12.0,
        "r1_over_rl1_vcc": 1.28,
        "roche_lobe_overflow": True,
    })
    assert b_ov == BUCKET_B3_ECLIPSING_OR_LUMINOUS
    assert r_ov == "ROCHE_LOBE_OVERFLOW_CONTACT"

    b_low, _, _ = classify_c025_row({
        "mod_min_mass_ratio_three_sigma": 0.7,
        "halo_reason": "CLEAN_ISOLATED",
        "ztf_morph_class": "CLEAN_ELLIPSOIDAL",
        "parallax_snr": 3.2,
        "r1_over_rl1_vcc": 1.28,
        "roche_lobe_overflow": False,
    })
    assert b_low == BUCKET_B1_CLEAN_ZTF


def test_tidal_physics_flags_unphysical_without_r1_rl1_cap_and_giants() -> None:
    # Mimics 6026003321478365952 (r1/rl1 ~ 0.32 >= 0.25, obs/max >> 3x)
    res_ms = evaluate_vcc_host_and_tidal_physics(
        phot_g=14.5,
        bp_rp=0.85,
        parallax_mas=1.2,
        parallax_error_mas=0.15,
        ag_est=0.2,
        teff_ap=5600.0,
        radius_flame=2.3,
        mass_flame=1.1,
        m1_nss=float("nan"),
        period_vcc_d=6.41,
        q_med=1.5,
        q_3sig=1.1,
        gaia_a2_g=0.133,
    )
    assert res_ms["r1_over_rl1_vcc"] > 0.25
    assert res_ms["obs_over_max_tidal"] > 3.0
    assert res_ms["unphysical_tidal_amplitude"] is True

    res_rg = evaluate_vcc_host_and_tidal_physics(
        phot_g=11.0,
        bp_rp=1.35,
        parallax_mas=2.0,
        parallax_error_mas=0.05,
        ag_est=0.0,
        teff_ap=4300.0,
        radius_flame=10.0,
        mass_flame=1.4,
        m1_nss=float("nan"),
        period_vcc_d=45.0,
        q_med=1.0,
        q_3sig=0.5,
        gaia_a2_g=0.08,
    )
    assert res_rg["host_type"] == "RED_GIANT_OR_SUBGIANT"
    assert res_rg["obs_over_max_tidal"] > 3.0
    assert res_rg["unphysical_tidal_amplitude"] is True


def test_rvs_consistency_flags_gaia_source_flat_rv() -> None:
    res = evaluate_rvs_consistency(
        num_selected_rv=float("nan"),
        trimmed_range_rv=float("nan"),
        m1_est_msun=1.0,
        q_3sig=0.6,
        period_vcc_d=0.40,
        in_vari_rv_stats=False,
        radial_velocity_error=5.8,
        rv_nb_transits=24,
        rv_renormalised_gof=float("nan"),
    )
    assert res["rvs_flat_refutes_compact"] is True
    assert res["rvs_flat_source"] == "GAIA_SOURCE_FLAT_RV"

    res_var = evaluate_rvs_consistency(
        num_selected_rv=float("nan"),
        trimmed_range_rv=float("nan"),
        m1_est_msun=1.0,
        q_3sig=0.6,
        period_vcc_d=0.40,
        in_vari_rv_stats=True,
        radial_velocity_error=5.8,
        rv_nb_transits=24,
    )
    assert res_var["rvs_flat_refutes_compact"] is False


def test_holl23_spurious_catches_phot_g_scanangle_sig24() -> None:
    assert is_holl23_spurious_astrometric_scanangle(
        gof=1.2, significance=25.0, astro_scanangle_red_chi2=2.0, phot_g_scanangle_sig24=5.4
    ) is True
    assert is_holl23_spurious_astrometric_scanangle(
        gof=1.2, significance=25.0, astro_scanangle_red_chi2=2.0, phot_g_scanangle_sig24=2.1
    ) is False


def test_select_best_wide_companion_prefers_bound_over_first_unbound() -> None:
    cands = [
        {"wide_companion_kinematic_tier": "UNBOUND_GT_2X_VESC", "bound_wide_dv_over_vesc": 18.0, "bound_wide_sep_au": 8000.0},
        {"wide_companion_kinematic_tier": "MARGINAL_1_TO_2X_VESC", "bound_wide_dv_over_vesc": 1.4, "bound_wide_sep_au": 3000.0},
        {"wide_companion_kinematic_tier": "BOUND_LE_1X_VESC", "bound_wide_dv_over_vesc": 0.42, "bound_wide_sep_au": 2100.0},
    ]
    best = select_best_wide_companion(cands)
    assert best["wide_companion_kinematic_tier"] == "BOUND_LE_1X_VESC"
    assert best["bound_wide_dv_over_vesc"] == pytest.approx(0.42)
    assert select_best_wide_companion([])["wide_companion_kinematic_tier"] == "NONE"


def test_classifier_ztf_irregular_ge30_routes_to_b5_not_b2() -> None:
    b, rsn, _ = classify_c025_row({
        "mod_min_mass_ratio_three_sigma": 0.6,
        "halo_reason": "CLEAN_ISOLATED",
        "ztf_morph_class": "IRREGULAR_OR_UNCONFIRMED",
        "n_ztf_tot": 240,
    })
    assert b == BUCKET_B5_REFUTED_BLEND_SPURIOUS
    assert rsn == "ZTF_IRREGULAR_OR_UNCONFIRMED"

    b2, _, _ = classify_c025_row({
        "mod_min_mass_ratio_three_sigma": 0.6,
        "halo_reason": "CLEAN_ISOLATED",
        "ztf_morph_class": "INSUFFICIENT_ZTF",
        "n_ztf_tot": 12,
    })
    assert b2 == BUCKET_B2_CLEAN_SOUTH_OR_BRIGHT


def test_classifier_spurious_and_agn_and_flat_quiet() -> None:
    assert classify_c025_row({"holl23_spurious_flag": True, "ztf_morph_class": "CLEAN_ELLIPSOIDAL"})[0] == BUCKET_B5_REFUTED_BLEND_SPURIOUS
    assert classify_c025_row({"in_vari_agn": True, "host_type": "MAIN_SEQUENCE", "ztf_morph_class": "CLEAN_ELLIPSOIDAL"})[0] == BUCKET_B5_REFUTED_BLEND_SPURIOUS
    assert classify_c025_row({"in_qso_candidates": True, "host_type": "WHITE_DWARF", "ztf_morph_class": "CLEAN_ELLIPSOIDAL"})[0] == BUCKET_B1_CLEAN_ZTF
    assert classify_c025_row({"ztf_morph_class": "FLAT_QUIET"})[0] == BUCKET_B5_REFUTED_BLEND_SPURIOUS


def test_load_ztf_curve_any_snad_clrcoeff_and_dict_oid(tmp_path: Path) -> None:
    import json
    from dr4_vcc_math import load_ztf_curve_any

    payload = {
        "824101000012345": {
            "meta": {"filter": "zg", "coord": {"ra": 180.0, "dec": 25.0}},
            "lc": [
                {"mjd": 58202.37, "mag": 17.34, "magerr": 0.02, "clrcoeff": -0.092},
                {"mjd": 58203.37, "mag": 17.24, "magerr": 0.02, "clrcoeff": -0.094},
            ],
        },
        "824201000099999": {
            "meta": {"filter": "zr", "coord": {"ra": 180.0, "dec": 25.0}},
            "lc": [
                {"mjd": 58204.37, "mag": 16.90, "magerr": 0.02, "clrcoeff": 0.055},
            ],
        },
    }
    fp = tmp_path / "snad_test.json"
    fp.write_text(json.dumps(payload), encoding="utf-8")
    df = load_ztf_curve_any(fp)
    assert df is not None
    assert len(df) == 3
    assert set(df["oid"].astype(str)) == {"824101000012345", "824201000099999"}
    assert (df["catflags"] == 0).all()
    assert set(df["filtercode"]) == {"zg", "zr"}


def _load_c025_module(stem: str):
    mod_name = f"_c025_{stem}"
    if mod_name in sys.modules:
        return sys.modules[mod_name]
    spec = importlib.util.spec_from_file_location(mod_name, SRC_DIR / f"{stem}.py")
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[mod_name] = mod
    spec.loader.exec_module(mod)
    return mod


@pytest.mark.parametrize("column", ["matched_dr3_sid", "dr3_source_id"])
def test_missing_dr3_id_keeps_exact_digits(tmp_path: Path, column: str) -> None:
    read_metrics = _load_c025_module("step2_classify_and_vet").read_metrics
    path = tmp_path / "input.csv"
    path.write_text(f"source_id,{column}\n10,4157861150955038464\n11,\n12,4157861150955038465\n", encoding="utf-8")
    x = read_metrics(path)[column].fillna("")
    assert x.tolist() == ["4157861150955038464", "", "4157861150955038465"]


def test_reject_already_rounded_dr3_id(tmp_path: Path) -> None:
    read_metrics = _load_c025_module("step2_classify_and_vet").read_metrics
    path = tmp_path / "input.csv"
    path.write_text("source_id,matched_dr3_sid\n10,4.1578611509550387e+18\n", encoding="utf-8")
    with pytest.raises(ValueError, match="matched_dr3_sid"):
        read_metrics(path)


def test_nearest_resolved_pair_units_and_order() -> None:
    nearest_resolved_pairs = _load_c025_module("step1_fetch_and_sweep").nearest_resolved_pairs
    x = pd.DataFrame({
        "source_id": ["1", "1", "1"],
        "source_id_secondary": ["9", "7", "8"],
        "separation": [4100.0, 2249.851, 2249.851],
        "separation_au": [50.0, 30.0, 10.0],
    })
    for pairs in (x, x.iloc[::-1]):
        y = nearest_resolved_pairs(pairs)
        assert len(y) == 1
        assert y.iloc[0].separation == pytest.approx(2.249851)
        assert y.iloc[0].separation_au == 30.0
        assert y.iloc[0].source_id_secondary == "7"
    assert x.iloc[1].separation == 2249.851
    assert nearest_resolved_pairs(x.iloc[0:0]).empty
