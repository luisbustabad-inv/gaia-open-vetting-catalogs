"""Unit tests for Color #3 EB vetting mathematical core (eb_vetting_math.py)."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

# Allow running via `pytest c003_gaia_eb_vetting/tests/...` from workspace root
ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from c003_gaia_eb_vetting.src.eb_vetting_math import (
    GAIA_DR3_EPOCH_MJD,
    J2000_EPOCH_MJD,
    angular_separation_arcsec,
    blind_ztf_period_search,
    classify_eb_vetting,
    classify_ztf_eclipse_morphology,
    compare_periods,
    is_diurnal_alias,
    lightcurve_basic_stats,
    mjd_to_bjd_tdb_mid_exposure,
    odd_even_asymmetry_test,
    phase_folded_variance_reduction,
    propagate_gaia_to_epoch,
    riello_c_star_and_sigma,
    select_final_period,
)


def _make_ztf_cadence(seed: int = 42, n_obs: int = 260, span_days: float = 1100.0) -> np.ndarray:
    """Generate a synthetic nightly-clustered ZTF-like MJD time grid."""
    rng = np.random.default_rng(seed)
    days = np.sort(rng.uniform(0.0, span_days, n_obs))
    # Nightly-like phase distribution (clustered around integer days + small offset)
    nightly = np.floor(days) + rng.normal(0.0, 0.10, n_obs)
    return 58500.0 + np.sort(nightly)


def test_propagate_gaia_to_epoch_and_ra_wrap() -> None:
    """Verify proper-motion propagation across the 0/360 RA boundary, NaN handling, and Haversine separation."""
    # RA wraparound near 0/360 deg: +1800 mas/yr over +20 yr = +36 arcsec = +0.01 deg (at dec=0)
    ra_new, dec_new = propagate_gaia_to_epoch(
        359.995, 0.0, 1800.0, -900.0,
        mjd_from=J2000_EPOCH_MJD,
        mjd_to=J2000_EPOCH_MJD + 20.0 * 365.25,
    )
    assert ra_new == pytest.approx(0.005, abs=1e-6)
    assert dec_new == pytest.approx(-0.005, abs=1e-6)

    # NaN proper motions treated as zero displacement
    ra_nan, dec_nan = propagate_gaia_to_epoch(120.5, -15.25, np.nan, np.nan, GAIA_DR3_EPOCH_MJD, J2000_EPOCH_MJD)
    assert ra_nan == pytest.approx(120.5, abs=1e-9)
    assert dec_nan == pytest.approx(-15.25, abs=1e-9)

    # Haversine sanity check: 1 arcsec in dec
    sep = angular_separation_arcsec(10.0, 20.0, 10.0, 20.0 + 1.0 / 3600.0)
    assert sep == pytest.approx(1.0, abs=1e-6)


def test_mjd_to_bjd_tdb_mid_exposure() -> None:
    """Verify +15 s mid-exposure shift and physical barycentric light-travel-time bounds for Palomar."""
    mjd0 = np.array([59000.0, 59180.0])
    bjd_0s = mjd_to_bjd_tdb_mid_exposure(mjd0, 180.0, 20.0, exptime_s=0.0)
    bjd_30s = mjd_to_bjd_tdb_mid_exposure(mjd0, 180.0, 20.0, exptime_s=30.0)
    # Mid-exposure offset is +15 s within Earth's orbital light-travel-time drift (~1.5 ms over 15 s)
    np.testing.assert_allclose((bjd_30s - bjd_0s) * 86400.0, 15.0, atol=5e-3)
    # Barycentric light travel time relative to JD_UTC lies within [-510, +510] s (plus TT-UTC ~69s)
    jd_utc = mjd0 + 2400000.5
    diff_s = (bjd_0s - jd_utc) * 86400.0
    assert np.all(np.abs(diff_s) < 600.0)


def test_riello_c_star_and_sigma() -> None:
    """Verify all three piecewise polynomial branches of Riello et al. (2021) C* and sigma_C*."""
    # Polynomial branches: BP-RP = 0.0 -> 1.154360, BP-RP = 1.0 -> 1.216844, BP-RP = 5.0 -> 1.760257
    c0, s0 = riello_c_star_and_sigma(0.0, 1.154360, 15.0)
    c1, _ = riello_c_star_and_sigma(1.0, 1.216844, 15.0)
    c5, _ = riello_c_star_and_sigma(5.0, 1.760257, 15.0)
    assert c0 == pytest.approx(0.0, abs=1e-6)
    assert c1 == pytest.approx(0.0, abs=1e-6)
    assert c5 == pytest.approx(0.0, abs=1e-6)
    assert s0 == pytest.approx(0.0059898 + 8.817481e-12 * (15.0 ** 7.618399), rel=1e-6)


def test_detached_eb_blind_search_recovers_exact_period() -> None:
    """Ensure blind LS+BLS recovers the exact period of a detached EB with unequal eclipses."""
    rng = np.random.default_rng(101)
    t = _make_ztf_cadence(seed=101, n_obs=320, span_days=1200.0)
    p_true = 0.7321
    phi = ((t - t[0]) / p_true) % 1.0
    # Primary (depth 0.60 mag) at phi=0, secondary (depth 0.15 mag) at phi=0.5
    d_prim = np.minimum(phi, 1.0 - phi)
    d_sec = np.abs(phi - 0.5)
    mag_model = 16.0 + 0.60 * np.exp(-0.5 * (d_prim / 0.032) ** 2) + 0.15 * np.exp(-0.5 * (d_sec / 0.032) ** 2)
    err = np.full_like(t, 0.02)
    mag = mag_model + rng.normal(0.0, err)

    basic = lightcurve_basic_stats(mag, err)
    assert basic["chi2_red"] > 5.0
    assert basic["faint_tail_skew"] > 1.5

    res = blind_ztf_period_search(t, mag, err, min_period_d=0.1, max_period_d=10.0)
    assert res["best_period_d"] == pytest.approx(p_true, rel=0.005)
    assert res["best_r2"] > 0.65
    rel = compare_periods(p_true, res["best_period_d"])
    assert rel == "EXACT_MATCH"

    g_stats = phase_folded_variance_reduction(t, mag, err, p_true)
    bucket, _ = classify_eb_vetting(
        len(t), basic["chi2_red"], basic["amp_98_2"],
        g_stats["r2_phase"], g_stats["f_pval"], g_stats["phase_amp"],
        res["best_r2"], res["best_f_pval"], res["best_phase_amp"],
        res["best_dip_snr"], rel, res["odd_even_sigma"],
    )
    assert bucket == "CONFIRMED_EB_EXACT_PERIOD"


def test_unequal_minima_half_period_upgrade() -> None:
    """Ensure odd/even asymmetry upgrades a half-period Gaia alias to the true 2x orbital period."""
    rng = np.random.default_rng(202)
    t = _make_ztf_cadence(seed=202, n_obs=300, span_days=1000.0)
    p_true = 0.4420
    p_gaia_wrong = 0.5 * p_true
    phi = ((t - t[0]) / p_true) % 1.0
    # W UMa-like continuous variation with unequal minima: depths 0.55 vs 0.25 mag
    d_prim = np.minimum(phi, 1.0 - phi)
    d_sec = np.abs(phi - 0.5)
    mag_model = (
        15.5
        + 0.20 * (np.cos(4.0 * np.pi * phi) + 1.0) * 0.5
        + 0.35 * np.exp(-0.5 * (d_prim / 0.06) ** 2)
        + 0.05 * np.exp(-0.5 * (d_sec / 0.06) ** 2)
    )
    err = np.full_like(t, 0.02)
    mag = mag_model + rng.normal(0.0, err)

    oe = odd_even_asymmetry_test(t, mag, err, p_gaia_wrong)
    assert oe["asym_sigma"] >= 3.0
    assert oe["delta_depth"] >= 0.15

    res = blind_ztf_period_search(t, mag, err, min_period_d=0.1, max_period_d=5.0)
    assert res["best_period_d"] == pytest.approx(p_true, rel=0.01)
    rel = compare_periods(p_gaia_wrong, res["best_period_d"])
    assert rel == "DOUBLE_GAIA_2X"

    basic = lightcurve_basic_stats(mag, err)
    g_stats = phase_folded_variance_reduction(t, mag, err, p_gaia_wrong)
    bucket, reason = classify_eb_vetting(
        len(t), basic["chi2_red"], basic["amp_98_2"],
        g_stats["r2_phase"], g_stats["f_pval"], g_stats["phase_amp"],
        res["best_r2"], res["best_f_pval"], res["best_phase_amp"],
        res["best_dip_snr"], rel, res["odd_even_sigma"],
    )
    assert bucket == "CONFIRMED_EB_PERIOD_CORRECTED"
    assert reason == "CORRECTED_DOUBLE_GAIA_2X"


def test_flat_white_noise_rejected_as_false_positive() -> None:
    """Ensure pure Gaussian white noise with a scan-angle flag is rejected as FALSE_POSITIVE_FLAT_OR_BLENDED."""
    rng = np.random.default_rng(303)
    t = _make_ztf_cadence(seed=303, n_obs=200, span_days=900.0)
    err = np.full_like(t, 0.02)
    mag = 16.5 + rng.normal(0.0, err)

    basic = lightcurve_basic_stats(mag, err)
    assert 0.5 < basic["chi2_red"] < 2.0
    res = blind_ztf_period_search(t, mag, err, min_period_d=0.1, max_period_d=10.0)
    assert res["best_r2"] < 0.25
    g_stats = phase_folded_variance_reduction(t, mag, err, 0.617)
    rel = compare_periods(0.617, res["best_period_d"])
    bucket, reason = classify_eb_vetting(
        len(t), basic["chi2_red"], basic["amp_98_2"],
        g_stats["r2_phase"], g_stats["f_pval"], g_stats["phase_amp"],
        res["best_r2"], res["best_f_pval"], res["best_phase_amp"],
        res["best_dip_snr"], rel, res["odd_even_sigma"],
        has_scan_angle_flag=True,
    )
    assert bucket == "FALSE_POSITIVE_FLAT_OR_BLENDED"
    assert reason == "FLAT_ZTF_SCAN_ANGLE_OR_BLEND"


def test_diurnal_alias_and_compare_periods() -> None:
    """Verify diurnal alias flagging and all period-comparison relationship labels."""
    for p_alias in (1.0, 0.5, 1.0 / 3.0, 0.25, 2.0):
        assert is_diurnal_alias(p_alias) is True
    assert is_diurnal_alias(0.412) is False
    assert is_diurnal_alias(1.735) is False

    assert compare_periods(0.500, 0.502) == "EXACT_MATCH"
    assert compare_periods(0.250, 0.501) == "DOUBLE_GAIA_2X"
    assert compare_periods(0.800, 0.401) == "HALF_GAIA_0.5X"
    assert compare_periods(0.300, 0.900) == "HARMONIC_OTHER"
    # Day alias: f_gaia = 2.3 c/d -> f_ztf = 1.3 c/d
    assert compare_periods(1.0 / 2.3, 1.0 / 1.3) == "DAY_ALIAS"
    assert compare_periods(0.42, 3.17) == "DIFFERENT_PERIOD"
    assert compare_periods(np.nan, 0.5) == "NO_PERIOD"


def test_classify_eb_vetting_all_five_buckets() -> None:
    """Exercise all five deterministic vetting buckets in classify_eb_vetting()."""
    # 1. Insufficient data
    assert classify_eb_vetting(12, 10.0, 0.5, 0.8, 1e-10, 0.4, 0.8, 1e-10, 0.4, 8.0, "EXACT_MATCH", 0.5)[0] == "INSUFFICIENT_ZTF_DATA"
    # 2. Flat false positive
    assert classify_eb_vetting(100, 1.1, 0.04, 0.05, 0.5, 0.01, 0.08, 0.3, 0.02, 1.0, "DIFFERENT_PERIOD", 0.2)[0] == "FALSE_POSITIVE_FLAT_OR_BLENDED"
    # 3. Confirmed exact
    assert classify_eb_vetting(150, 12.0, 0.4, 0.75, 1e-12, 0.35, 0.75, 1e-12, 0.35, 10.0, "EXACT_MATCH", 1.0)[0] == "CONFIRMED_EB_EXACT_PERIOD"
    # 4. Confirmed period corrected
    assert classify_eb_vetting(150, 12.0, 0.4, 0.40, 1e-6, 0.25, 0.80, 1e-15, 0.38, 12.0, "DOUBLE_GAIA_2X", 4.5)[0] == "CONFIRMED_EB_PERIOD_CORRECTED"
    # 5. Variable non-EB or ambiguous
    assert classify_eb_vetting(150, 6.5, 0.25, 0.12, 0.05, 0.05, 0.18, 0.01, 0.06, 2.0, "DIFFERENT_PERIOD", 0.5)[0] == "VARIABLE_NON_EB_OR_AMBIGUOUS"


def test_select_final_period_tiebreaker() -> None:
    """Verify tie-breaking across exact Gaia P, wrong Gaia P, and 2x odd/even upgrade."""
    rng = np.random.default_rng(404)
    t = _make_ztf_cadence(seed=404, n_obs=320, span_days=1200.0)
    err = np.full_like(t, 0.02)

    # Case A: exact detached EB -> keeps Gaia exact period
    p_det = 0.7321
    phi = ((t - t[0]) / p_det) % 1.0
    d_p = np.minimum(phi, 1.0 - phi)
    d_s = np.abs(phi - 0.5)
    mag_det = 16.0 + 0.60 * np.exp(-0.5 * (d_p / 0.032) ** 2) + 0.15 * np.exp(-0.5 * (d_s / 0.032) ** 2) + rng.normal(0.0, err)
    blind_det = blind_ztf_period_search(t, mag_det, err, min_period_d=0.1, max_period_d=10.0)
    sel_exact = select_final_period(t, mag_det, err, p_det, blind_det)
    assert sel_exact["selection_source"] == "GAIA_EXACT"
    assert sel_exact["period_rel"] == "EXACT_MATCH"

    # Case B: completely wrong Gaia period (1.913 d) -> blind period overrides
    sel_wrong = select_final_period(t, mag_det, err, 1.913, blind_det)
    assert sel_wrong["selection_source"].startswith("BLIND_")
    assert sel_wrong["period_rel"] == "DIFFERENT_PERIOD"
    assert sel_wrong["final_period_d"] == pytest.approx(p_det, rel=0.005)

    # Case C: unequal-minima W UMa where Gaia reports P/2 -> upgraded to 2*P_Gaia
    p_true = 0.4420
    phi_w = ((t - t[0]) / p_true) % 1.0
    dp_w = np.minimum(phi_w, 1.0 - phi_w)
    ds_w = np.abs(phi_w - 0.5)
    mag_w = (
        15.5
        + 0.20 * (np.cos(4.0 * np.pi * phi_w) + 1.0) * 0.5
        + 0.35 * np.exp(-0.5 * (dp_w / 0.06) ** 2)
        + 0.05 * np.exp(-0.5 * (ds_w / 0.06) ** 2)
        + rng.normal(0.0, err)
    )
    blind_w = blind_ztf_period_search(t, mag_w, err, min_period_d=0.1, max_period_d=5.0)
    sel_2x = select_final_period(t, mag_w, err, 0.5 * p_true, blind_w)
    assert sel_2x["period_rel"] == "DOUBLE_GAIA_2X"
    assert sel_2x["final_period_d"] == pytest.approx(p_true, rel=0.01)
    assert sel_2x["selection_source"] == "GAIA_2X_ODD_EVEN" or sel_2x["selection_source"].startswith("BLIND_")


def test_pure_sinusoid_morphology_not_localized_eclipse() -> None:
    """Pure 600-point sinusoid (P=2.374 d) must be labeled continuous sinusoid, not distinct eclipse dip."""
    rng = np.random.default_rng(707)
    t = np.sort(rng.uniform(58200.0, 60200.0, 600))
    p = 2.374
    err = np.full_like(t, 0.02)
    mag = 16.0 + 0.25 * np.sin(2.0 * np.pi * t / p) + rng.normal(0.0, err)
    morph, has_dip = classify_ztf_eclipse_morphology(t, mag, err, p)
    assert morph == "CONTINUOUS_EW_OR_ELLIPSOIDAL_SINUSOID"
    assert has_dip is False


def test_narrow_equal_minima_not_halved_and_drift_polished() -> None:
    """Verify equal-minima EBs are not spuriously halved and small Gaia period drifts are polished."""
    rng = np.random.default_rng(505)
    # 1. Narrow equal-minima detached EB (P = 0.4547 d, equal 0.5 mag eclipses at 0.0 and 0.5)
    t_eq = _make_ztf_cadence(seed=505, n_obs=260, span_days=1200.0)
    p_eq = 0.4547
    phi_eq = ((t_eq - t_eq[0]) / p_eq) % 1.0
    d1 = np.minimum(phi_eq, 1.0 - phi_eq)
    d2 = np.abs(phi_eq - 0.5)
    err_eq = np.full_like(t_eq, 0.02)
    mag_eq = 15.8 + 0.50 * np.exp(-0.5 * (d1 / 0.028) ** 2) + 0.50 * np.exp(-0.5 * (d2 / 0.028) ** 2) + rng.normal(0.0, err_eq)
    blind_eq = blind_ztf_period_search(t_eq, mag_eq, err_eq, min_period_d=0.08, max_period_d=5.0)
    sel_eq = select_final_period(t_eq, mag_eq, err_eq, p_eq, blind_eq)
    assert sel_eq["period_rel"] == "EXACT_MATCH"
    assert sel_eq["final_period_d"] == pytest.approx(p_eq, rel=0.005)
    # Also verify GU Boo-style twin case (Gaia reports P/2): kept EXACT_MATCH and flagged possible_equal_minima_2x_alias
    sel_twin = select_final_period(t_eq, mag_eq, err_eq, 0.5 * p_eq, blind_eq)
    assert sel_twin["period_rel"] == "EXACT_MATCH"
    assert sel_twin["possible_equal_minima_2x_alias"] is True

    # 2. Short-period EB with tiny Gaia period drift (+0.000015 d over 1500 d baseline)
    t_dr = _make_ztf_cadence(seed=606, n_obs=320, span_days=1500.0)
    p_true = 0.26356
    p_drifted = p_true + 0.000015
    phi_dr = ((t_dr - t_dr[0]) / p_true) % 1.0
    err_dr = np.full_like(t_dr, 0.02)
    mag_dr = 15.2 + 0.35 * (0.5 * (np.cos(4.0 * np.pi * phi_dr) + 1.0)) + 0.15 * np.exp(-0.5 * (np.minimum(phi_dr, 1.0 - phi_dr) / 0.07) ** 2) + rng.normal(0.0, err_dr)
    blind_dr = blind_ztf_period_search(t_dr, mag_dr, err_dr, min_period_d=0.08, max_period_d=5.0)
    sel_dr = select_final_period(t_dr, mag_dr, err_dr, p_drifted, blind_dr)
    assert sel_dr["period_rel"] == "EXACT_MATCH"
    assert sel_dr["gaia_r2"] > 0.80


def test_secondary_band_coherence_confirms_borderline_primary() -> None:
    """Verify strong secondary-band coherence rescues borderline primary R^2 (e.g. 4463909564008041472)."""
    cls_no_sec, _ = classify_eb_vetting(
        1203, 12.0, 0.25, 0.347, 1e-50, 0.16, 0.347, 1e-50, 0.16, 5.0, "EXACT_MATCH", 0.5,
    )
    assert cls_no_sec == "VARIABLE_NON_EB_OR_AMBIGUOUS"

    cls_with_sec, rsn = classify_eb_vetting(
        1203, 12.0, 0.25, 0.347, 1e-50, 0.16, 0.347, 1e-50, 0.16, 5.0, "EXACT_MATCH", 0.5,
        sec_r2=0.573, sec_f_pval=1e-40,
    )
    assert cls_with_sec == "CONFIRMED_EB_EXACT_PERIOD"
    assert rsn == "MATCH_GAIA_P"
