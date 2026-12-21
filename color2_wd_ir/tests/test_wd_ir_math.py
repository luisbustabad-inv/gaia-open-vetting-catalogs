"""Unit tests for color2_wd_ir.src.wd_ir_math."""

from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pytest

# Allow running via `pytest color2_wd_ir/tests/...` from workspace root
ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from color2_wd_ir.src.wd_ir_math import (
    AB_TO_VEGA_W1,
    AB_TO_VEGA_W2,
    CATWISE2020_PM_EPOCH_MJD,
    GAIA_DR3_EPOCH_MJD,
    angular_separation_arcsec,
    bin_neowise_visits,
    evaluate_ir_excess,
    fit_empirical_ir_locus,
    gaia_abs_mag_g,
    nanomaggy_to_ab_mag,
    neowise_centroid_drift_test,
    propagate_ra_dec,
    proper_motion_consistency,
    riello_c_star,
    riello_sigma_c_star,
    stetson_j_index,
    tractor_wise_to_vega,
    weighted_epoch_stats,
)


def test_nanomaggy_to_ab_and_tractor_vega_g29_38() -> None:
    """Verify nanomaggy-to-AB and Vega conversions against the G29-38 LS-DR10 probe."""
    # G29-38 sanity check from LS-DR10 Tractor probe: flux_w1 = 2000.1613
    mab, merr, snr = nanomaggy_to_ab_mag(2000.1613, 0.21272846)
    assert mab == pytest.approx(14.24735, abs=1e-4)
    assert snr == pytest.approx(2000.1613 * math.sqrt(0.21272846), rel=1e-6)
    assert merr == pytest.approx((2.5 / math.log(10.0)) / snr, rel=1e-6)

    vega = tractor_wise_to_vega(2000.1613, 0.21272846, 2320.919, 0.07314922)
    assert vega["w1_vega"] == pytest.approx(14.24735 - AB_TO_VEGA_W1, abs=1e-4)
    assert vega["w2_vega"] == pytest.approx((22.5 - 2.5 * math.log10(2320.919)) - AB_TO_VEGA_W2, abs=1e-4)

    # Edge cases: non-positive flux or ivar -> NaN
    arr_ab, arr_err, arr_snr = nanomaggy_to_ab_mag(
        np.array([10.0, 0.0, -5.0, 10.0]),
        np.array([1.0, 1.0, 1.0, 0.0]),
    )
    assert np.isfinite(arr_ab[0]) and arr_ab[0] == pytest.approx(20.0)
    assert np.all(np.isnan(arr_ab[1:]))
    assert np.all(np.isnan(arr_err[1:]))
    assert np.all(np.isnan(arr_snr[1:]))


def test_gaia_abs_mag_and_riello_c_star() -> None:
    """Verify absolute G magnitude and piecewise Riello et al. (2021) C* / sigma_C* formulas."""
    assert gaia_abs_mag_g(15.0, 10.0) == pytest.approx(10.0)
    assert gaia_abs_mag_g(15.0, 100.0) == pytest.approx(15.0)
    assert np.isnan(gaia_abs_mag_g(15.0, 0.0))
    assert np.isnan(gaia_abs_mag_g(15.0, -2.0))

    # Exact piecewise checks for Riello et al. (2021)
    assert riello_c_star(0.0, 1.154360) == pytest.approx(0.0, abs=1e-12)
    # Piecewise values at 0.5, 1.5, 4.5
    p_05 = 1.162004 + 0.011464 * 0.5 + 0.049255 * 0.25 - 0.005879 * 0.125
    assert riello_c_star(0.5, p_05) == pytest.approx(0.0, abs=1e-12)
    # Continuity near x = 0.5 (below vs at 0.5 matches within ~0.001 mag)
    p_05_left = 1.154360 + 0.033772 * 0.4999 + 0.032277 * (0.4999**2)
    assert abs(p_05 - p_05_left) < 0.002

    p_15 = 1.162004 + 0.011464 * 1.5 + 0.049255 * 2.25 - 0.005879 * 3.375
    assert riello_c_star(1.5, p_15 + 0.2) == pytest.approx(0.2, abs=1e-12)

    p_45 = 1.057572 + 0.140537 * 4.5
    assert riello_c_star(4.5, p_45 - 0.1) == pytest.approx(-0.1, abs=1e-12)

    assert riello_sigma_c_star(12.0) == pytest.approx(0.0059898 + 8.817481e-12 * (12.0**7.618399), rel=1e-12)


def test_propagate_and_angular_separation_ra_wrap() -> None:
    """Verify proper-motion propagation and angular separation across the RA 360/0 wrap."""
    # Wrap across RA = 360 -> 0 deg over 10 Julian years at dec = 0
    ra2, dec2 = propagate_ra_dec(
        359.999,
        0.0,
        pmra_mas_yr=1000.0,  # 1 arcsec/yr -> 10 arcsec in 10 yr = 10/3600 deg
        pmdec_mas_yr=-500.0,  # -5 arcsec over 10 yr
        mjd_from=GAIA_DR3_EPOCH_MJD,
        mjd_to=GAIA_DR3_EPOCH_MJD + 10.0 * 365.25,
    )
    assert ra2 == pytest.approx((359.999 + 10.0 / 3600.0) % 360.0, abs=1e-10)
    assert 0.0 < ra2 < 0.01
    assert dec2 == pytest.approx(-5.0 / 3600.0, abs=1e-10)

    sep = angular_separation_arcsec(359.999, 0.0, ra2, dec2)
    assert sep == pytest.approx(math.hypot(10.0, 5.0), abs=1e-4)

    # Same coordinates across 0/360 boundary
    assert angular_separation_arcsec(359.9995, 10.0, 0.0005, 10.0) == pytest.approx(
        3.6 * math.cos(math.radians(10.0)), abs=1e-4
    )

    # Gaia -> CatWISE delta t
    ra_cw, _ = propagate_ra_dec(180.0, 60.0, 100.0, 0.0, GAIA_DR3_EPOCH_MJD, CATWISE2020_PM_EPOCH_MJD)
    dt_yr = (CATWISE2020_PM_EPOCH_MJD - GAIA_DR3_EPOCH_MJD) / 365.25
    assert ra_cw == pytest.approx(180.0 + (100.0 * dt_yr) / (3.6e6 * 0.5), abs=1e-12)

    # Array mjd_to support (for NEOWISE single exposures)
    mjds = np.array([GAIA_DR3_EPOCH_MJD, GAIA_DR3_EPOCH_MJD + 365.25])
    ra_arr, dec_arr = propagate_ra_dec(180.0, 0.0, 3600.0, -3600.0, GAIA_DR3_EPOCH_MJD, mjds)
    assert ra_arr[0] == pytest.approx(180.0, abs=1e-12)
    assert ra_arr[1] == pytest.approx(180.001, abs=1e-12)
    assert dec_arr[1] == pytest.approx(-0.001, abs=1e-12)


def test_proper_motion_consistency_verdicts() -> None:
    """Verify comoving, static-contaminant, uninformative, and missing-PM verdict rules."""
    # 1. Comoving high-PM WD: Gaia = (300, -150) mas/yr, CatWISE = (0.30, -0.15) arcsec/yr
    res_co = proper_motion_consistency(300.0, 0.1, -150.0, 0.1, 0.30, 0.02, -0.15, 0.02)
    assert res_co["pm_verdict"] == "COMOVING"
    assert res_co["chi2_comoving"] == pytest.approx(0.0, abs=1e-12)
    assert res_co["delta_chi2_pm"] == pytest.approx(180.0, abs=1e-9)

    # 2. Static background galaxy mimicking high-PM WD
    res_st = proper_motion_consistency(300.0, 0.1, -150.0, 0.1, 0.00, 0.02, 0.00, 0.02)
    assert res_st["pm_verdict"] == "STATIC_CONTAMINANT"
    assert res_st["chi2_static"] == pytest.approx(0.0, abs=1e-12)
    assert res_st["chi2_comoving"] > 150.0
    assert res_st["delta_chi2_pm"] < -150.0

    # 3. Low-PM / noisy CatWISE -> UNINFORMATIVE
    res_un = proper_motion_consistency(10.0, 0.1, 5.0, 0.1, 0.005, 0.03, 0.002, 0.03)
    assert res_un["pm_verdict"] == "UNINFORMATIVE"

    # 4. Missing or invalid errors -> NO_PM
    res_no = proper_motion_consistency(100.0, 0.1, 50.0, 0.1, 0.1, 0.0, 0.05, 0.02)
    assert res_no["pm_verdict"] == "NO_PM"
    assert np.isnan(res_no["chi2_comoving"])

    # 5. Bright comoving WD (G29-38-like) with underestimated formal CatWISE errors -> COMOVING with 15 mas/yr floor
    res_g29 = proper_motion_consistency(-398.2, 0.03, -266.7, 0.02, -0.3975, 0.0035, -0.3216, 0.0032)
    assert res_g29["pm_verdict"] == "COMOVING"
    assert res_g29["delta_chi2_pm"] > 100.0

    # 6. Static galaxy against high-PM WD still -> STATIC_CONTAMINANT with 15 mas/yr floor
    res_gal = proper_motion_consistency(-251.0, 0.1, -104.0, 0.1, 0.05, 0.03, 0.12, 0.04)
    assert res_gal["pm_verdict"] == "STATIC_CONTAMINANT"
    assert res_gal["delta_chi2_pm"] < -9.0


def test_empirical_ir_locus_and_excess() -> None:
    """Verify empirical IR cooling-locus median fitting, excess significance, and no-extrapolation."""
    rng = np.random.default_rng(42)
    x = rng.uniform(-0.2, 1.2, size=1500)
    true_y = 0.2 + 1.5 * x
    err = np.full_like(x, 0.02)
    y = true_y + rng.normal(0.0, 0.04, size=x.shape)

    bins = np.arange(-0.2, 1.21, 0.05)
    loc = fit_empirical_ir_locus(x, y, err, bins, half_width=0.05, min_count=20, min_intrinsic_scatter=0.03)
    assert not loc.empty

    # Check interior bin median accuracy
    mid = loc[np.isclose(loc["bp_rp_center"], 0.5)].iloc[0]
    assert mid["median"] == pytest.approx(0.2 + 1.5 * 0.5, abs=0.02)
    assert mid["sigma_intrinsic"] >= 0.03

    # Injected +0.6 mag excess outlier at bp_rp = 0.5
    pred, lsig, ex, sig_ex, in_rng = evaluate_ir_excess(0.5, 0.95 + 0.6, 0.02, loc)
    assert in_rng is True
    assert ex == pytest.approx(0.6, abs=0.02)
    assert sig_ex == pytest.approx(ex / math.hypot(0.02, lsig), rel=1e-9)
    assert sig_ex > 8.0

    # Out-of-range check must NEVER extrapolate
    pred_out, _, ex_out, sig_out, in_out = evaluate_ir_excess(1.8, 3.0, 0.02, loc)
    assert in_out is False
    assert np.isnan(pred_out)
    assert np.isnan(ex_out)
    assert np.isnan(sig_out)


def test_weighted_epoch_stats_and_stetson_j() -> None:
    """Verify weighted chi2_red, linear slope SNR, and correlated/anti-correlated Stetson J."""
    # Constant flux light curve -> chi2_red ~ 0, slope ~ 0
    mjd = 57000.0 + np.arange(10) * 182.625  # 0.5 yr spacing over 4.5 yr
    f_const = np.full(10, 100.0)
    e_const = np.full(10, 2.0)
    st_const = weighted_epoch_stats(mjd, f_const, e_const)
    assert st_const["n_epochs"] == 10
    assert st_const["weighted_mean"] == pytest.approx(100.0)
    assert st_const["chi2_red"] == pytest.approx(0.0, abs=1e-12)
    assert st_const["slope_per_yr"] == pytest.approx(0.0, abs=1e-12)

    # Linear ramp +10 flux/yr
    t_yr = (mjd - mjd[0]) / 365.25
    f_ramp = 100.0 + 10.0 * t_yr
    st_ramp = weighted_epoch_stats(mjd, f_ramp, e_const)
    assert st_ramp["slope_per_yr"] == pytest.approx(10.0, abs=1e-9)
    assert st_ramp["slope_snr"] > 10.0
    assert st_ramp["chi2_red"] > 10.0

    # Stetson J: correlated variations -> J > 0; anti-correlated -> J < 0
    sig = np.array([-3.0, 3.0, -2.5, 2.5, -4.0, 4.0, -2.0, 2.0])
    e = np.ones_like(sig)
    j_pos = stetson_j_index(100.0 + sig, e, 80.0 + sig, e)
    j_neg = stetson_j_index(100.0 + sig, e, 80.0 - sig, e)
    assert j_pos > 2.0
    assert j_neg < -2.0


def test_bin_neowise_visits() -> None:
    """Verify semi-annual NEOWISE visit binning drops sparse visits and applies error floor."""
    # Two valid semi-annual visits (4 and 5 exposures) + one tiny 2-exposure visit skipped
    mjd = np.array([57000.0, 57000.2, 57000.4, 57000.6, 57180.0, 57180.3, 57365.0, 57365.2, 57365.4, 57365.6, 57365.8])
    mag = np.array([14.00, 14.02, 13.98, 14.01, 14.50, 14.52, 13.50, 13.51, 13.49, 13.52, 13.50])
    err = np.full_like(mjd, 0.03)
    vis = bin_neowise_visits(mjd, mag, err, gap_days=60.0, min_exp=3, sys_floor_mag=0.015)
    assert len(vis) == 2
    assert list(vis["n_exp"]) == [4, 5]
    assert vis.iloc[0]["mag_med"] == pytest.approx(14.005, abs=1e-6)
    assert vis.iloc[1]["mag_med"] == pytest.approx(13.50, abs=1e-6)
    expected_phot_err = 0.03 / math.sqrt(5)
    assert vis.iloc[1]["mag_err_visit"] >= math.hypot(expected_phot_err, 0.015) - 1e-12


def test_neowise_centroid_drift_test() -> None:
    """Verify centroid-drift fraction distinguishes comoving, half-speed blend, and static sources."""
    # 12 early exposures (2014-2016) and 12 late exposures (2022-2024)
    mjd_early = 56700.0 + np.arange(12) * 50.0  # ~2014.1..2015.6
    mjd_late = 59700.0 + np.arange(12) * 50.0   # ~2022.3..2023.8
    mjd = np.concatenate([mjd_early, mjd_late])
    ra0, dec0 = 150.0, 20.0
    pmra, pmdec = -200.0, -150.0  # 250 mas/yr total -> ~2.05" over 8.2 yr
    ra_g, dec_g = propagate_ra_dec(ra0, dec0, pmra, pmdec, GAIA_DR3_EPOCH_MJD, mjd)

    # 1. Pure comoving WD -> f_comoving ~ 1.0, lag ~ 0
    res_co = neowise_centroid_drift_test(ra0, dec0, pmra, pmdec, mjd, ra_g, dec_g)
    assert res_co["neo_n_early"] == 12
    assert res_co["neo_n_late"] == 12
    assert res_co["neo_gaia_shift_arcsec"] > 1.8
    assert res_co["neo_f_comoving"] == pytest.approx(1.0, abs=1e-6)
    assert res_co["neo_late_lag_arcsec"] < 0.05

    # 2. Half-speed chance-alignment blend (obs moves at 0.5 * pm from early epoch? Wait: centered halfway!)
    # If blend is halfway between static (ra0, dec0) and WD (ra_g, dec_g)
    ra_half, dec_half = propagate_ra_dec(ra0, dec0, 0.5 * pmra, 0.5 * pmdec, GAIA_DR3_EPOCH_MJD, mjd)
    res_half = neowise_centroid_drift_test(ra0, dec0, pmra, pmdec, mjd, ra_half, dec_half)
    assert res_half["neo_f_comoving"] == pytest.approx(0.5, abs=1e-4)
    assert res_half["neo_late_lag_arcsec"] > 0.7

    # 3. Pure static background source fixed at (ra0, dec0) -> f_comoving ~ 0.0
    res_st = neowise_centroid_drift_test(
        ra0, dec0, pmra, pmdec, mjd, np.full_like(mjd, ra0), np.full_like(mjd, dec0)
    )
    assert res_st["neo_f_comoving"] == pytest.approx(0.0, abs=1e-6)
