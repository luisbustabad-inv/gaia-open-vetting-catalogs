"""Verified mathematical utilities for Gaia DR3 photometry, astrometry, and error propagation.

All formulas and published constants are documented with their exact literature sources.
No approximations or constants are invented.
"""

from __future__ import annotations

import numpy as np
from astropy import constants as const
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.time import Time

# Exact shift for an equal-luminosity unresolved binary: 2.5 * log10(2) ~ 0.752574989 mag.
EQUAL_BINARY_DELTA_MG: float = float(2.5 * np.log10(2.0))

# Global Gaia EDR3/DR3 parallax zero-point magnitude scale (~17 micro-arcsec; Lindegren et al. 2021, A&A 649, A4).
GAIA_DR3_PARALLAX_ZP_MAS: float = 0.017

# Exact conversion factor k = (1 AU / 1 Julian year) in km/s (~4.740470463533348 km/s per mas/yr / mas).
VTAN_AU_PER_YR_KMS: float = float((1.0 * const.au / (1.0 * u.yr)).to(u.km / u.s).value)


def excess_factor_polynomial(bp_rp: np.ndarray | float) -> np.ndarray | float:
    """Piecewise polynomial reference locus f(G_BP - G_RP) for the BP/RP flux excess factor.

    Source: Riello et al. (2021), A&A 649, A3, Table 2.
    - x < 0.5:       1.154360 + 0.033772 * x + 0.032277 * x^2
    - 0.5 <= x < 4:  1.162004 + 0.011464 * x + 0.049255 * x^2 - 0.005879 * x^3
    - x >= 4.0:      1.057572 + 0.140537 * x
    """
    is_scalar = np.isscalar(bp_rp)
    x = np.asarray(bp_rp, dtype=np.float64)
    out = np.full_like(x, np.nan, dtype=np.float64)

    blue = x < 0.5
    green = (x >= 0.5) & (x < 4.0)
    red = x >= 4.0

    xb = x[blue]
    out[blue] = 1.154360 + 0.033772 * xb + 0.032277 * xb**2

    xg = x[green]
    out[green] = 1.162004 + 0.011464 * xg + 0.049255 * xg**2 - 0.005879 * xg**3

    xr = x[red]
    out[red] = 1.057572 + 0.140537 * xr

    if is_scalar:
        return float(out.item())
    return out


def corrected_excess_factor(
    phot_bp_rp_excess_factor: np.ndarray | float,
    bp_rp: np.ndarray | float,
) -> np.ndarray | float:
    """Compute corrected BP/RP excess factor C* = C - f(G_BP - G_RP) (Riello et al. 2021)."""
    return np.asarray(phot_bp_rp_excess_factor, dtype=np.float64) - excess_factor_polynomial(bp_rp)


def sigma_c_star(phot_g_mean_mag: np.ndarray | float) -> np.ndarray | float:
    """Compute 1-sigma dispersion envelope sigma_C*(G) from Riello et al. (2021), Eq. 18.

    sigma_C*(G) = 0.0059898 + 8.817481e-12 * G^7.618399
    """
    is_scalar = np.isscalar(phot_g_mean_mag)
    g = np.asarray(phot_g_mean_mag, dtype=np.float64)
    res = 0.0059898 + 8.817481e-12 * np.power(g, 7.618399)
    if is_scalar:
        return float(res.item())
    return res


def formal_mag_error(flux_over_error: np.ndarray | float) -> np.ndarray | float:
    """Formal statistical magnitude uncertainty from flux SNR: sigma_m = (2.5 / ln(10)) / SNR.

    Note: This is the formal statistical error only. Gaia DR3 photometric calibration has a
    systematic uncertainty floor of ~2.8-3.8 mmag (Riello et al. 2021, A&A 649, A3).
    """
    is_scalar = np.isscalar(flux_over_error)
    snr = np.asarray(flux_over_error, dtype=np.float64)
    with np.errstate(divide="ignore", invalid="ignore"):
        sigma = np.where(snr > 0.0, (2.5 / np.log(10.0)) / snr, np.nan)
    if is_scalar:
        return float(sigma.item())
    return sigma


def color_error(
    bp_flux_over_error: np.ndarray | float,
    rp_flux_over_error: np.ndarray | float,
) -> np.ndarray | float:
    """Propagated statistical uncertainty on G_BP - G_RP assuming independent band errors."""
    s_bp = formal_mag_error(bp_flux_over_error)
    s_rp = formal_mag_error(rp_flux_over_error)
    return np.hypot(s_bp, s_rp)


def absolute_magnitude_and_errors(
    g_mag: np.ndarray | float,
    g_flux_over_error: np.ndarray | float,
    parallax_mas: np.ndarray | float,
    parallax_error_mas: np.ndarray | float,
    zp_mas: float = GAIA_DR3_PARALLAX_ZP_MAS,
) -> dict[str, np.ndarray | float]:
    """Compute M_G, linear 1st-order error, non-linear parallax bounds, and ZP sensitivity.

    Valid in the high-SNR regime (parallax / parallax_error >= 15) where Lutz-Kelker /
    inverse-parallax non-linearity is <= 0.4%.
    """
    is_scalar = (
        np.isscalar(g_mag)
        and np.isscalar(g_flux_over_error)
        and np.isscalar(parallax_mas)
        and np.isscalar(parallax_error_mas)
    )
    g = np.asarray(g_mag, dtype=np.float64)
    snr_g = np.asarray(g_flux_over_error, dtype=np.float64)
    plx = np.asarray(parallax_mas, dtype=np.float64)
    plx_err = np.asarray(parallax_error_mas, dtype=np.float64)

    sigma_g = np.asarray(formal_mag_error(snr_g), dtype=np.float64)

    with np.errstate(divide="ignore", invalid="ignore"):
        valid = plx > 0.0
        m_g = np.where(valid, g + 5.0 * np.log10(plx) - 10.0, np.nan)
        rel_plx = np.where(valid, plx_err / plx, np.nan)
        sigma_mg = np.hypot(sigma_g, (5.0 / np.log(10.0)) * rel_plx)

        delta_mg_plus = np.where(valid & (1.0 + rel_plx > 0.0), 5.0 * np.log10(1.0 + rel_plx), np.nan)
        delta_mg_minus = np.where(valid & (1.0 - rel_plx > 0.0), -5.0 * np.log10(1.0 - rel_plx), np.nan)
        delta_mg_zp = np.where(valid & (plx + zp_mas > 0.0), np.abs(5.0 * np.log10((plx + zp_mas) / plx)), np.nan)

    result = {
        "M_G": m_g,
        "sigma_G": sigma_g,
        "sigma_M_G": sigma_mg,
        "delta_M_G_plus": delta_mg_plus,
        "delta_M_G_minus": delta_mg_minus,
        "delta_M_G_zp": delta_mg_zp,
    }
    if is_scalar:
        return {k: float(np.asarray(v).item()) for k, v in result.items()}
    return result


def propagate_to_epoch(
    ra_deg: np.ndarray | float,
    dec_deg: np.ndarray | float,
    parallax_mas: np.ndarray | float,
    pmra_mas_yr: np.ndarray | float,
    pmdec_mas_yr: np.ndarray | float,
    radial_velocity_kms: np.ndarray | float | None = None,
    ref_epoch_jyear: float = 2016.0,
    target_jyear: float = 2021.0,
) -> tuple[np.ndarray | float, np.ndarray | float]:
    """Propagate ICRS coordinates from Gaia reference epoch (J2016.0) to an arbitrary Julian epoch.

    Missing or NaN radial velocities are set to 0 km/s (perspective acceleration over 5-16 yr
    is negligible at d > 10 pc).
    """
    is_scalar = np.isscalar(ra_deg)
    ra = np.atleast_1d(np.asarray(ra_deg, dtype=np.float64))
    dec = np.atleast_1d(np.asarray(dec_deg, dtype=np.float64))
    plx = np.atleast_1d(np.asarray(parallax_mas, dtype=np.float64))
    pmra = np.atleast_1d(np.asarray(pmra_mas_yr, dtype=np.float64))
    pmdec = np.atleast_1d(np.asarray(pmdec_mas_yr, dtype=np.float64))

    if radial_velocity_kms is None:
        rv = np.zeros_like(ra, dtype=np.float64)
    else:
        rv = np.atleast_1d(np.asarray(radial_velocity_kms, dtype=np.float64)).copy()
        rv = np.where(np.isfinite(rv), rv, 0.0)

    dist_pc = 1000.0 / plx
    coord_ref = SkyCoord(
        ra=ra * u.deg,
        dec=dec * u.deg,
        distance=dist_pc * u.pc,
        pm_ra_cosdec=pmra * (u.mas / u.yr),
        pm_dec=pmdec * (u.mas / u.yr),
        radial_velocity=rv * (u.km / u.s),
        frame="icrs",
        obstime=Time(ref_epoch_jyear, format="jyear"),
    )
    coord_target = coord_ref.apply_space_motion(new_obstime=Time(target_jyear, format="jyear"))

    ra_out = coord_target.ra.deg
    dec_out = coord_target.dec.deg
    if is_scalar:
        return float(ra_out[0]), float(dec_out[0])
    return ra_out, dec_out


def propagate_to_j2000(
    ra_deg: np.ndarray | float,
    dec_deg: np.ndarray | float,
    parallax_mas: np.ndarray | float,
    pmra_mas_yr: np.ndarray | float,
    pmdec_mas_yr: np.ndarray | float,
    radial_velocity_kms: np.ndarray | float | None = None,
    ref_epoch_jyear: float = 2016.0,
) -> tuple[np.ndarray | float, np.ndarray | float]:
    """Propagate ICRS coordinates from Gaia reference epoch (J2016.0) to J2000.0."""
    return propagate_to_epoch(
        ra_deg=ra_deg,
        dec_deg=dec_deg,
        parallax_mas=parallax_mas,
        pmra_mas_yr=pmra_mas_yr,
        pmdec_mas_yr=pmdec_mas_yr,
        radial_velocity_kms=radial_velocity_kms,
        ref_epoch_jyear=ref_epoch_jyear,
        target_jyear=2000.0,
    )


def tangential_velocity_kms(
    parallax_mas: np.ndarray | float,
    parallax_error_mas: np.ndarray | float,
    pmra_mas_yr: np.ndarray | float,
    pmra_error_mas_yr: np.ndarray | float,
    pmdec_mas_yr: np.ndarray | float,
    pmdec_error_mas_yr: np.ndarray | float,
) -> dict[str, np.ndarray | float]:
    """Compute total proper motion, tangential velocity v_tan (km/s), and 1st-order formal error.

    Uses k = (1 AU / 1 Julian year) in km/s (~4.740470463533348). Assumes uncorrelated
    formal errors on (pmra, pmdec, parallax).
    """
    is_scalar = (
        np.isscalar(parallax_mas)
        and np.isscalar(parallax_error_mas)
        and np.isscalar(pmra_mas_yr)
        and np.isscalar(pmra_error_mas_yr)
        and np.isscalar(pmdec_mas_yr)
        and np.isscalar(pmdec_error_mas_yr)
    )
    plx = np.asarray(parallax_mas, dtype=np.float64)
    plx_err = np.asarray(parallax_error_mas, dtype=np.float64)
    pmra = np.asarray(pmra_mas_yr, dtype=np.float64)
    pmra_err = np.asarray(pmra_error_mas_yr, dtype=np.float64)
    pmdec = np.asarray(pmdec_mas_yr, dtype=np.float64)
    pmdec_err = np.asarray(pmdec_error_mas_yr, dtype=np.float64)

    mu = np.hypot(pmra, pmdec)
    with np.errstate(divide="ignore", invalid="ignore"):
        sigma_mu = np.where(
            mu > 0.0,
            np.hypot(pmra * pmra_err, pmdec * pmdec_err) / mu,
            np.hypot(pmra_err, pmdec_err),
        )
        valid = plx > 0.0
        v_tan = np.where(valid, VTAN_AU_PER_YR_KMS * (mu / plx), np.nan)
        sigma_v_tan = np.where(
            valid,
            VTAN_AU_PER_YR_KMS * np.hypot(sigma_mu / plx, (mu * plx_err) / (plx**2)),
            np.nan,
        )

    result = {
        "pm_total_mas_yr": mu,
        "sigma_pm_total_mas_yr": sigma_mu,
        "v_tan_kms": v_tan,
        "sigma_v_tan_kms": sigma_v_tan,
    }
    if is_scalar:
        return {k: float(np.asarray(v).item()) for k, v in result.items()}
    return result
