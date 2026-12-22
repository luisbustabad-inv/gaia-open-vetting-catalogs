"""Unit tests for src/gaia_math.py verifying exact analytical expectations."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import gaia_math as gm


def test_excess_factor_polynomial_values() -> None:
    """Verify Riello et al. (2021) BP/RP excess polynomial across all three color regimes."""
    expected = {
        -0.2: 1.154360 + 0.033772 * (-0.2) + 0.032277 * (-0.2) ** 2,
        0.5: 1.162004 + 0.011464 * 0.5 + 0.049255 * 0.5**2 - 0.005879 * 0.5**3,
        2.0: 1.162004 + 0.011464 * 2.0 + 0.049255 * 2.0**2 - 0.005879 * 2.0**3,
        4.0: 1.057572 + 0.140537 * 4.0,
        4.5: 1.057572 + 0.140537 * 4.5,
    }
    xs = np.array(list(expected.keys()), dtype=np.float64)
    vals = gm.excess_factor_polynomial(xs)
    for x, val, exp in zip(xs, vals, expected.values()):
        assert val == pytest.approx(exp, rel=1e-12, abs=1e-12), f"Mismatch at x={x}"
        assert gm.excess_factor_polynomial(float(x)) == pytest.approx(exp, rel=1e-12, abs=1e-12)


def test_corrected_excess_and_sigma_c_star() -> None:
    """Verify corrected excess C* and its magnitude-dependent scatter formula sigma_C*."""
    g_vals = np.array([10.0, 15.0, 20.0])
    sig = gm.sigma_c_star(g_vals)
    for g, s in zip(g_vals, sig):
        exp = 0.0059898 + 8.817481e-12 * (g**7.618399)
        assert s == pytest.approx(exp, rel=1e-12, abs=1e-15)

    c_star = gm.corrected_excess_factor(1.25, 0.5)
    f_05 = 1.162004 + 0.011464 * 0.5 + 0.049255 * 0.25 - 0.005879 * 0.125
    assert c_star == pytest.approx(1.25 - f_05, rel=1e-12, abs=1e-12)


def test_absolute_magnitude_and_errors_analytical() -> None:
    """Verify M_G, propagated photometric/parallax errors, and zero-point offset analytically."""
    # Star at 100 pc (parallax = 10 mas), parallax_error = 0.5 mas (5% -> SNR=20)
    # G = 15.0, G SNR = 1000 -> sigma_G = 2.5 / (ln(10) * 1000)
    res = gm.absolute_magnitude_and_errors(
        g_mag=15.0,
        g_flux_over_error=1000.0,
        parallax_mas=10.0,
        parallax_error_mas=0.5,
    )
    assert res["M_G"] == pytest.approx(10.0, rel=1e-12, abs=1e-12)

    expected_sigma_g = 2.5 / (np.log(10.0) * 1000.0)
    expected_sigma_mg = np.hypot(expected_sigma_g, (5.0 / np.log(10.0)) * 0.05)
    assert res["sigma_G"] == pytest.approx(expected_sigma_g, rel=1e-12)
    assert res["sigma_M_G"] == pytest.approx(expected_sigma_mg, rel=1e-12)

    assert res["delta_M_G_plus"] == pytest.approx(5.0 * np.log10(1.05), rel=1e-12)
    assert res["delta_M_G_minus"] == pytest.approx(-5.0 * np.log10(0.95), rel=1e-12)
    assert res["delta_M_G_zp"] == pytest.approx(abs(5.0 * np.log10(10.017 / 10.0)), rel=1e-12)


def test_equal_binary_shift() -> None:
    """Verify the equal-mass binary brightening constant 2.5 * log10(2) mag."""
    assert gm.EQUAL_BINARY_DELTA_MG == pytest.approx(0.752574989159953, rel=1e-12)


def test_propagate_to_j2000_spherical_geometry() -> None:
    """Verify J2016.0 to J2000.0 proper-motion propagation includes the 1/cos(dec) factor."""
    # Star at ra=180 deg, dec=60 deg, d=100 pc (plx=10 mas), pmra*=100 mas/yr, pmdec=-50 mas/yr.
    # Over dt = -16 yr (J2016.0 -> J2000.0):
    # delta_dec = -16 * (-50 mas/yr) = +800 mas = +0.8 arcsec
    # delta_ra*cos(dec) = -16 * (100 mas/yr) = -1600 mas = -1.6 arcsec
    # delta_ra = -1.6 / cos(60 deg) = -3.2 arcsec
    ra0, dec0 = 180.0, 60.0
    ra_j2000, dec_j2000 = gm.propagate_to_j2000(
        ra_deg=ra0,
        dec_deg=dec0,
        parallax_mas=10.0,
        pmra_mas_yr=100.0,
        pmdec_mas_yr=-50.0,
        radial_velocity_kms=np.nan,
        ref_epoch_jyear=2016.0,
    )
    delta_dec_arcsec = (dec_j2000 - dec0) * 3600.0
    delta_ra_arcsec = (ra_j2000 - ra0) * 3600.0

    assert delta_dec_arcsec == pytest.approx(0.8, abs=1e-3)
    assert delta_ra_arcsec == pytest.approx(-3.2, abs=1e-3)


def test_tangential_velocity_analytical() -> None:
    """Verify total proper motion, v_tan, and error propagation against closed-form values."""
    # Star at 100 pc (plx = 10 +/- 0.5 mas), pmra = 30 +/- 0.3, pmdec = 40 +/- 0.4 mas/yr
    # mu = 50 mas/yr -> sigma_mu = sqrt((30*0.3)^2 + (40*0.4)^2)/50 = sqrt(81 + 256)/50 = sqrt(337)/50
    res = gm.tangential_velocity_kms(
        parallax_mas=10.0,
        parallax_error_mas=0.5,
        pmra_mas_yr=30.0,
        pmra_error_mas_yr=0.3,
        pmdec_mas_yr=40.0,
        pmdec_error_mas_yr=0.4,
    )
    k = gm.VTAN_AU_PER_YR_KMS
    assert k == pytest.approx(4.740470463533348, rel=1e-12)
    assert res["pm_total_mas_yr"] == pytest.approx(50.0, rel=1e-12)
    expected_sigma_mu = np.sqrt(337.0) / 50.0
    assert res["sigma_pm_total_mas_yr"] == pytest.approx(expected_sigma_mu, rel=1e-12)
    assert res["v_tan_kms"] == pytest.approx(k * 5.0, rel=1e-12)
    expected_sigma_vtan = k * np.hypot(expected_sigma_mu / 10.0, 50.0 * 0.5 / 100.0)
    assert res["sigma_v_tan_kms"] == pytest.approx(expected_sigma_vtan, rel=1e-12)
