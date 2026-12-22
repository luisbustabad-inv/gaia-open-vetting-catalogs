"""Mathematical utilities for 100 pc white dwarf infrared-excess analysis.

All constants, photometric conversions, proper-motion propagation, empirical
photospheric cooling loci, and light-curve variability statistics are strictly
deterministic and unit-tested.
"""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd

# Photometric zero-points and Vega offsets (Jarrett et al. 2011; Legacy Survey DR10)
AB_TO_VEGA_W1: float = 2.699
AB_TO_VEGA_W2: float = 3.339
NANOMAGGY_ZP_AB: float = 22.5
LN10: float = float(np.log(10.0))

# Astrometric reference epochs
GAIA_DR3_EPOCH_MJD: float = 57388.5  # J2016.0 = 51544.5 + 16 * 365.25
CATWISE2020_PM_EPOCH_MJD: float = 57170.0  # Marocco et al. (2021)
DAYS_PER_JULIAN_YEAR: float = 365.25


def _match_scalar_or_array(res: np.ndarray, was_scalar: bool) -> Any:
    """Return a Python float if inputs were scalar, otherwise return the NumPy array."""
    if was_scalar:
        return float(res.item())
    return res


def nanomaggy_to_ab_mag(flux: Any, flux_ivar: Any) -> tuple[Any, Any, Any]:
    """Convert Legacy Survey nanomaggy flux & inverse variance to (mag_ab, mag_err, snr).

    Returns NaN where flux <= 0 or flux_ivar <= 0 or non-finite.
    Supports both Python scalars and NumPy/pandas arrays.
    """
    f_arr = np.asarray(flux, dtype=np.float64)
    iv_arr = np.asarray(flux_ivar, dtype=np.float64)
    was_scalar = np.ndim(flux) == 0 and np.ndim(flux_ivar) == 0

    f_b, iv_b = np.broadcast_arrays(f_arr, iv_arr)
    valid = np.isfinite(f_b) & np.isfinite(iv_b) & (f_b > 0.0) & (iv_b > 0.0)

    mag_ab = np.full(f_b.shape, np.nan, dtype=np.float64)
    mag_err = np.full(f_b.shape, np.nan, dtype=np.float64)
    snr = np.full(f_b.shape, np.nan, dtype=np.float64)

    if np.any(valid):
        fv = f_b[valid]
        ivv = iv_b[valid]
        sv = fv * np.sqrt(ivv)
        snr[valid] = sv
        mag_ab[valid] = NANOMAGGY_ZP_AB - 2.5 * np.log10(fv)
        mag_err[valid] = (2.5 / LN10) / sv

    return (
        _match_scalar_or_array(mag_ab, was_scalar),
        _match_scalar_or_array(mag_err, was_scalar),
        _match_scalar_or_array(snr, was_scalar),
    )


def tractor_wise_to_vega(
    flux_w1: Any,
    flux_ivar_w1: Any,
    flux_w2: Any,
    flux_ivar_w2: Any,
) -> dict[str, Any]:
    """Convert raw LS-DR10 Tractor W1/W2 nanomaggy fluxes into Vega magnitudes."""
    w1_ab, w1_err, w1_snr = nanomaggy_to_ab_mag(flux_w1, flux_ivar_w1)
    w2_ab, w2_err, w2_snr = nanomaggy_to_ab_mag(flux_w2, flux_ivar_w2)
    return {
        "w1_vega": w1_ab - AB_TO_VEGA_W1,
        "w1_err": w1_err,
        "w1_snr": w1_snr,
        "w2_vega": w2_ab - AB_TO_VEGA_W2,
        "w2_err": w2_err,
        "w2_snr": w2_snr,
    }


def gaia_abs_mag_g(g_mag: Any, parallax_mas: Any) -> Any:
    """Compute Gaia absolute G magnitude M_G = G + 5*log10(parallax_mas) - 10."""
    g_arr = np.asarray(g_mag, dtype=np.float64)
    p_arr = np.asarray(parallax_mas, dtype=np.float64)
    was_scalar = np.ndim(g_mag) == 0 and np.ndim(parallax_mas) == 0
    g_b, p_b = np.broadcast_arrays(g_arr, p_arr)

    valid = np.isfinite(g_b) & np.isfinite(p_b) & (p_b > 0.0)
    out = np.full(g_b.shape, np.nan, dtype=np.float64)
    if np.any(valid):
        out[valid] = g_b[valid] + 5.0 * np.log10(p_b[valid]) - 10.0
    return _match_scalar_or_array(out, was_scalar)


def riello_c_star(bp_rp: Any, bp_rp_excess_factor: Any) -> Any:
    """Compute corrected BP/RP flux excess factor C* (Riello et al. 2021, A&A 649, A3)."""
    x_arr = np.asarray(bp_rp, dtype=np.float64)
    e_arr = np.asarray(bp_rp_excess_factor, dtype=np.float64)
    was_scalar = np.ndim(bp_rp) == 0 and np.ndim(bp_rp_excess_factor) == 0
    x_b, e_b = np.broadcast_arrays(x_arr, e_arr)

    poly = np.full(x_b.shape, np.nan, dtype=np.float64)
    finite = np.isfinite(x_b) & np.isfinite(e_b)

    m1 = finite & (x_b < 0.5)
    m2 = finite & (x_b >= 0.5) & (x_b < 4.0)
    m3 = finite & (x_b >= 4.0)

    if np.any(m1):
        xv = x_b[m1]
        poly[m1] = 1.154360 + 0.033772 * xv + 0.032277 * xv**2
    if np.any(m2):
        xv = x_b[m2]
        poly[m2] = 1.162004 + 0.011464 * xv + 0.049255 * xv**2 - 0.005879 * xv**3
    if np.any(m3):
        xv = x_b[m3]
        poly[m3] = 1.057572 + 0.140537 * xv

    c_star = e_b - poly
    return _match_scalar_or_array(c_star, was_scalar)


def riello_sigma_c_star(g_mag: Any) -> Any:
    """Compute 1-sigma scatter of C* as a function of G magnitude (Riello et al. 2021)."""
    g_arr = np.asarray(g_mag, dtype=np.float64)
    was_scalar = np.ndim(g_mag) == 0
    valid = np.isfinite(g_arr) & (g_arr > 0.0)
    out = np.full(g_arr.shape, np.nan, dtype=np.float64)
    if np.any(valid):
        gv = g_arr[valid]
        out[valid] = 0.0059898 + 8.817481e-12 * (gv ** 7.618399)
    return _match_scalar_or_array(out, was_scalar)


def propagate_ra_dec(
    ra_deg: Any,
    dec_deg: Any,
    pmra_mas_yr: Any,
    pmdec_mas_yr: Any,
    mjd_from: Any,
    mjd_to: Any,
) -> tuple[Any, Any]:
    """Propagate ICRS (ra, dec) between MJD epochs using Gaia pmra (= pm_ra*cos(dec)), pmdec [mas/yr]."""
    ra_arr = np.asarray(ra_deg, dtype=np.float64)
    dec_arr = np.asarray(dec_deg, dtype=np.float64)
    pmra_arr = np.asarray(pmra_mas_yr, dtype=np.float64)
    pmdec_arr = np.asarray(pmdec_mas_yr, dtype=np.float64)
    mjd0_arr = np.asarray(mjd_from, dtype=np.float64)
    mjd1_arr = np.asarray(mjd_to, dtype=np.float64)
    was_scalar = all(np.ndim(v) == 0 for v in (ra_deg, dec_deg, pmra_mas_yr, pmdec_mas_yr, mjd_from, mjd_to))

    ra_b, dec_b, pmra_b, pmdec_b, mjd0_b, mjd1_b = np.broadcast_arrays(
        ra_arr, dec_arr, pmra_arr, pmdec_arr, mjd0_arr, mjd1_arr
    )
    dt_yr = (mjd1_b - mjd0_b) / DAYS_PER_JULIAN_YEAR

    cos_dec = np.cos(np.radians(dec_b))
    valid = (
        np.isfinite(ra_b)
        & np.isfinite(dec_b)
        & np.isfinite(pmra_b)
        & np.isfinite(pmdec_b)
        & np.isfinite(dt_yr)
        & (np.abs(cos_dec) >= 1e-6)
    )

    ra_new = np.full(ra_b.shape, np.nan, dtype=np.float64)
    dec_new = np.full(dec_b.shape, np.nan, dtype=np.float64)

    if np.any(valid):
        ra_new[valid] = np.mod(
            ra_b[valid] + (pmra_b[valid] * dt_yr[valid]) / (3.6e6 * cos_dec[valid]),
            360.0,
        )
        dec_new[valid] = dec_b[valid] + (pmdec_b[valid] * dt_yr[valid]) / 3.6e6

    return _match_scalar_or_array(ra_new, was_scalar), _match_scalar_or_array(dec_new, was_scalar)


def angular_separation_arcsec(ra1_deg: Any, dec1_deg: Any, ra2_deg: Any, dec2_deg: Any) -> Any:
    """Compute exact spherical angular separation in arcseconds using the Haversine formula."""
    r1 = np.radians(np.asarray(ra1_deg, dtype=np.float64))
    d1 = np.radians(np.asarray(dec1_deg, dtype=np.float64))
    r2 = np.radians(np.asarray(ra2_deg, dtype=np.float64))
    d2 = np.radians(np.asarray(dec2_deg, dtype=np.float64))
    was_scalar = all(np.ndim(v) == 0 for v in (ra1_deg, dec1_deg, ra2_deg, dec2_deg))

    r1, d1, r2, d2 = np.broadcast_arrays(r1, d1, r2, d2)
    valid = np.isfinite(r1) & np.isfinite(d1) & np.isfinite(r2) & np.isfinite(d2)
    sep = np.full(r1.shape, np.nan, dtype=np.float64)

    if np.any(valid):
        dr = r2[valid] - r1[valid]
        dd = d2[valid] - d1[valid]
        a = np.sin(dd / 2.0) ** 2 + np.cos(d1[valid]) * np.cos(d2[valid]) * (np.sin(dr / 2.0) ** 2)
        a = np.clip(a, 0.0, 1.0)
        c = 2.0 * np.arcsin(np.sqrt(a))
        sep[valid] = np.degrees(c) * 3600.0

    return _match_scalar_or_array(sep, was_scalar)


def proper_motion_consistency(
    gaia_pmra: Any,
    gaia_pmra_err: Any,
    gaia_pmdec: Any,
    gaia_pmdec_err: Any,
    cw_pmra_arcsec_yr: Any,
    cw_sigpmra_arcsec_yr: Any,
    cw_pmdec_arcsec_yr: Any,
    cw_sigpmdec_arcsec_yr: Any,
    cw_sys_floor_mas_yr: float = 15.0,
) -> dict[str, Any]:
    """Compare CatWISE2020 proper motion (arcsec/yr) against Gaia DR3 (mas/yr).

    Converts CatWISE PM and uncertainties from arcsec/yr to mas/yr, applies a
    systematic floor (`cw_sys_floor_mas_yr`) in quadrature, and computes
    chi2_comoving, chi2_static, delta_chi2_pm = chi2_static - chi2_comoving,
    and pm_verdict.
    """
    g_ra = np.asarray(gaia_pmra, dtype=np.float64)
    g_ra_e = np.asarray(gaia_pmra_err, dtype=np.float64)
    g_de = np.asarray(gaia_pmdec, dtype=np.float64)
    g_de_e = np.asarray(gaia_pmdec_err, dtype=np.float64)
    c_ra = np.asarray(cw_pmra_arcsec_yr, dtype=np.float64) * 1000.0
    c_ra_e = np.asarray(cw_sigpmra_arcsec_yr, dtype=np.float64) * 1000.0
    c_de = np.asarray(cw_pmdec_arcsec_yr, dtype=np.float64) * 1000.0
    c_de_e = np.asarray(cw_sigpmdec_arcsec_yr, dtype=np.float64) * 1000.0

    was_scalar = all(
        np.ndim(v) == 0
        for v in (
            gaia_pmra,
            gaia_pmra_err,
            gaia_pmdec,
            gaia_pmdec_err,
            cw_pmra_arcsec_yr,
            cw_sigpmra_arcsec_yr,
            cw_pmdec_arcsec_yr,
            cw_sigpmdec_arcsec_yr,
        )
    )

    g_ra, g_ra_e, g_de, g_de_e, c_ra, c_ra_e, c_de, c_de_e = np.broadcast_arrays(
        g_ra, g_ra_e, g_de, g_de_e, c_ra, c_ra_e, c_de, c_de_e
    )

    valid = (
        np.isfinite(g_ra)
        & np.isfinite(g_ra_e)
        & (g_ra_e > 0.0)
        & np.isfinite(g_de)
        & np.isfinite(g_de_e)
        & (g_de_e > 0.0)
        & np.isfinite(c_ra)
        & np.isfinite(c_ra_e)
        & (c_ra_e > 0.0)
        & np.isfinite(c_de)
        & np.isfinite(c_de_e)
        & (c_de_e > 0.0)
    )

    chi2_comov = np.full(g_ra.shape, np.nan, dtype=np.float64)
    chi2_static = np.full(g_ra.shape, np.nan, dtype=np.float64)
    delta_chi2 = np.full(g_ra.shape, np.nan, dtype=np.float64)
    verdict = np.full(g_ra.shape, "NO_PM", dtype=object)

    if np.any(valid):
        c_ra_e_eff = np.hypot(c_ra_e[valid], float(cw_sys_floor_mas_yr))
        c_de_e_eff = np.hypot(c_de_e[valid], float(cw_sys_floor_mas_yr))

        num_ra = (c_ra[valid] - g_ra[valid]) ** 2
        den_ra = c_ra_e_eff**2 + g_ra_e[valid] ** 2
        num_de = (c_de[valid] - g_de[valid]) ** 2
        den_de = c_de_e_eff**2 + g_de_e[valid] ** 2

        c_co = num_ra / den_ra + num_de / den_de
        c_st = (c_ra[valid] ** 2) / (c_ra_e_eff**2) + (c_de[valid] ** 2) / (c_de_e_eff**2)
        d_chi = c_st - c_co

        chi2_comov[valid] = c_co
        chi2_static[valid] = c_st
        delta_chi2[valid] = d_chi

        v_sub = np.full(c_co.shape, "UNINFORMATIVE", dtype=object)
        m_static = (d_chi <= -9.0) & (c_co > 13.8155)
        m_comov = (d_chi >= 9.0) & (c_co <= 13.8155)
        m_tension = (c_co > 13.8155) & (d_chi > -9.0)
        v_sub[m_tension] = "TENSION_OTHER"
        v_sub[m_comov] = "COMOVING"
        v_sub[m_static] = "STATIC_CONTAMINANT"
        verdict[valid] = v_sub

    if was_scalar:
        return {
            "chi2_comoving": float(chi2_comov.item()),
            "chi2_static": float(chi2_static.item()),
            "delta_chi2_pm": float(delta_chi2.item()),
            "pm_verdict": str(verdict.item()),
        }
    return {
        "chi2_comoving": chi2_comov,
        "chi2_static": chi2_static,
        "delta_chi2_pm": delta_chi2,
        "pm_verdict": verdict,
    }


def fit_empirical_ir_locus(
    bp_rp: Any,
    color: Any,
    color_err: Any,
    bin_centers: Any,
    half_width: float = 0.05,
    min_count: int = 20,
    min_intrinsic_scatter: float = 0.03,
) -> pd.DataFrame:
    """Fit empirical white dwarf cooling locus median and scatter vs BP-RP."""
    x = np.asarray(bp_rp, dtype=np.float64)
    y = np.asarray(color, dtype=np.float64)
    ye = np.asarray(color_err, dtype=np.float64)
    centers = np.asarray(bin_centers, dtype=np.float64)

    finite = np.isfinite(x) & np.isfinite(y) & np.isfinite(ye) & (ye >= 0.0)
    rows: list[dict[str, float | int]] = []

    for c in centers:
        sel = finite & (np.abs(x - c) <= half_width)
        n = int(np.sum(sel))
        if n < min_count:
            continue
        yv = y[sel]
        ev = ye[sel]
        med = float(np.median(yv))
        sigma_mad = float(1.4826 * np.median(np.abs(yv - med)))
        p16, p84, p95 = np.percentile(yv, [16.0, 84.0, 95.0])
        med_err = float(np.median(ev))
        sigma_int = float(max(min_intrinsic_scatter, np.sqrt(max(0.0, sigma_mad**2 - med_err**2))))
        upper_sigma = float(max(sigma_int, p84 - med))
        rows.append(
            {
                "bp_rp_center": float(c),
                "n": n,
                "median": med,
                "sigma_mad": sigma_mad,
                "p16": float(p16),
                "p84": float(p84),
                "p95": float(p95),
                "med_err": med_err,
                "sigma_intrinsic": sigma_int,
                "upper_sigma": upper_sigma,
            }
        )

    return pd.DataFrame(rows)


def evaluate_ir_excess(
    bp_rp: Any,
    obs_color: Any,
    obs_err: Any,
    locus_df: pd.DataFrame,
    use_upper_sigma: bool = False,
) -> tuple[Any, Any, Any, Any, Any]:
    """Evaluate IR excess over empirical locus without extrapolating beyond [c_min, c_max].

    Returns (pred_color, locus_sigma, excess_mag, sigma_excess, in_locus_range).
    """
    x = np.asarray(bp_rp, dtype=np.float64)
    y = np.asarray(obs_color, dtype=np.float64)
    ye = np.asarray(obs_err, dtype=np.float64)
    was_scalar = all(np.ndim(v) == 0 for v in (bp_rp, obs_color, obs_err))
    x, y, ye = np.broadcast_arrays(x, y, ye)

    if locus_df.empty:
        nan_arr = np.full(x.shape, np.nan, dtype=np.float64)
        bool_arr = np.zeros(x.shape, dtype=bool)
        if was_scalar:
            return float("nan"), float("nan"), float("nan"), float("nan"), False
        return nan_arr, nan_arr.copy(), nan_arr.copy(), nan_arr.copy(), bool_arr

    loc = locus_df.sort_values("bp_rp_center")
    grid_x = loc["bp_rp_center"].to_numpy(dtype=np.float64)
    grid_med = loc["median"].to_numpy(dtype=np.float64)
    sig_col = "upper_sigma" if use_upper_sigma else "sigma_intrinsic"
    grid_sig = loc[sig_col].to_numpy(dtype=np.float64)

    c_min = float(grid_x[0])
    c_max = float(grid_x[-1])

    in_range = np.isfinite(x) & (x >= c_min) & (x <= c_max)
    valid = in_range & np.isfinite(y) & np.isfinite(ye) & (ye >= 0.0)

    pred = np.full(x.shape, np.nan, dtype=np.float64)
    lsig = np.full(x.shape, np.nan, dtype=np.float64)
    excess = np.full(x.shape, np.nan, dtype=np.float64)
    sigma_ex = np.full(x.shape, np.nan, dtype=np.float64)

    if np.any(in_range):
        pred[in_range] = np.interp(x[in_range], grid_x, grid_med)
        lsig[in_range] = np.interp(x[in_range], grid_x, grid_sig)

    if np.any(valid):
        ex_v = y[valid] - pred[valid]
        tot_sig = np.sqrt(ye[valid] ** 2 + lsig[valid] ** 2)
        excess[valid] = ex_v
        with np.errstate(divide="ignore", invalid="ignore"):
            sigma_ex[valid] = np.where(tot_sig > 0.0, ex_v / tot_sig, np.nan)

    if was_scalar:
        return (
            float(pred.item()),
            float(lsig.item()),
            float(excess.item()),
            float(sigma_ex.item()),
            bool(in_range.item()),
        )
    return pred, lsig, excess, sigma_ex, in_range


def weighted_epoch_stats(mjd: Any, flux: Any, flux_err: Any) -> dict[str, float | int]:
    """Compute weighted mean, reduced chi2, weighted linear trend slope/yr, and amplitude."""
    t = np.asarray(mjd, dtype=np.float64)
    f = np.asarray(flux, dtype=np.float64)
    e = np.asarray(flux_err, dtype=np.float64)

    valid = np.isfinite(t) & np.isfinite(f) & np.isfinite(e) & (e > 0.0)
    t, f, e = t[valid], f[valid], e[valid]
    n = int(len(f))

    empty = {
        "n_epochs": n,
        "weighted_mean": float("nan"),
        "chi2": float("nan"),
        "chi2_red": float("nan"),
        "slope_per_yr": float("nan"),
        "slope_err_per_yr": float("nan"),
        "slope_snr": float("nan"),
        "frac_amp": float("nan"),
    }
    if n < 2:
        if n == 1:
            empty["weighted_mean"] = float(f[0])
        return empty

    w = 1.0 / (e**2)
    w_sum = float(np.sum(w))
    w_mean = float(np.sum(w * f) / w_sum)
    chi2 = float(np.sum(w * (f - w_mean) ** 2))
    chi2_red = chi2 / float(n - 1)

    t_yr = (t - float(np.mean(t))) / DAYS_PER_JULIAN_YEAR
    s_tt = float(np.sum(w * (t_yr**2)))
    s_tf = float(np.sum(w * t_yr * (f - w_mean)))

    # Weighted least squares centered at weighted time mean for exact orthogonality
    t_wmean_yr = float(np.sum(w * (t / DAYS_PER_JULIAN_YEAR)) / w_sum)
    dt_yr = (t / DAYS_PER_JULIAN_YEAR) - t_wmean_yr
    s_tt_orth = float(np.sum(w * (dt_yr**2)))
    if s_tt_orth > 0.0:
        slope = float(np.sum(w * dt_yr * (f - w_mean)) / s_tt_orth)
        slope_err = float(np.sqrt(1.0 / s_tt_orth))
        slope_snr = slope / slope_err
    else:
        slope = float("nan")
        slope_err = float("nan")
        slope_snr = float("nan")

    med_f = float(np.median(f))
    if med_f != 0.0 and np.isfinite(med_f):
        frac_amp = float((np.max(f) - np.min(f)) / abs(med_f))
    else:
        frac_amp = float("nan")

    return {
        "n_epochs": n,
        "weighted_mean": w_mean,
        "chi2": chi2,
        "chi2_red": chi2_red,
        "slope_per_yr": slope,
        "slope_err_per_yr": slope_err,
        "slope_snr": slope_snr,
        "frac_amp": frac_amp,
    }


def stetson_j_index(f1: Any, e1: Any, f2: Any, e2: Any) -> float:
    """Compute Stetson (1996) correlated dual-band variability index J across paired epochs."""
    a1 = np.asarray(f1, dtype=np.float64)
    s1 = np.asarray(e1, dtype=np.float64)
    a2 = np.asarray(f2, dtype=np.float64)
    s2 = np.asarray(e2, dtype=np.float64)

    valid = (
        np.isfinite(a1)
        & np.isfinite(s1)
        & (s1 > 0.0)
        & np.isfinite(a2)
        & np.isfinite(s2)
        & (s2 > 0.0)
    )
    a1, s1, a2, s2 = a1[valid], s1[valid], a2[valid], s2[valid]
    n = len(a1)
    if n < 2:
        return float("nan")

    w1 = 1.0 / (s1**2)
    w2 = 1.0 / (s2**2)
    m1 = float(np.sum(w1 * a1) / np.sum(w1))
    m2 = float(np.sum(w2 * a2) / np.sum(w2))

    scale = np.sqrt(float(n) / float(n - 1))
    d1 = scale * (a1 - m1) / s1
    d2 = scale * (a2 - m2) / s2
    p = d1 * d2
    return float(np.mean(np.sign(p) * np.sqrt(np.abs(p))))


def bin_neowise_visits(
    mjd: Any,
    mag: Any,
    mag_err: Any,
    gap_days: float = 60.0,
    min_exp: int = 3,
    sys_floor_mag: float = 0.015,
) -> pd.DataFrame:
    """Group NEOWISE single exposures into semi-annual visits and compute robust medians."""
    cols = ["mjd_med", "n_exp", "mag_med", "mad_err", "phot_err", "mag_err_visit"]
    t = np.asarray(mjd, dtype=np.float64)
    y = np.asarray(mag, dtype=np.float64)
    ye = np.asarray(mag_err, dtype=np.float64)

    valid = np.isfinite(t) & np.isfinite(y) & np.isfinite(ye) & (ye > 0.0)
    if not np.any(valid):
        return pd.DataFrame(columns=cols)

    t, y, ye = t[valid], y[valid], ye[valid]
    order = np.argsort(t)
    t, y, ye = t[order], y[order], ye[order]

    split_idx = np.where(np.diff(t) > float(gap_days))[0] + 1
    groups = np.split(np.arange(len(t)), split_idx)

    rows: list[dict[str, float | int]] = []
    for g in groups:
        n_exp = int(len(g))
        if n_exp < min_exp:
            continue
        tg = t[g]
        yg = y[g]
        eg = ye[g]
        mag_med = float(np.median(yg))
        mad_err = float(1.4826 * np.median(np.abs(yg - mag_med)) / np.sqrt(n_exp))
        phot_err = float(np.median(eg) / np.sqrt(n_exp))
        mag_err_visit = float(np.hypot(max(mad_err, phot_err), float(sys_floor_mag)))
        rows.append(
            {
                "mjd_med": float(np.median(tg)),
                "n_exp": n_exp,
                "mag_med": mag_med,
                "mad_err": mad_err,
                "phot_err": phot_err,
                "mag_err_visit": mag_err_visit,
            }
        )

    return pd.DataFrame(rows, columns=cols)


def neowise_centroid_drift_test(
    ra0_deg: float,
    dec0_deg: float,
    pmra_mas_yr: float,
    pmdec_mas_yr: float,
    mjd: Any,
    obs_ra_deg: Any,
    obs_dec_deg: Any,
    early_max_yr: float = 2017.0,
    late_min_yr: float = 2021.0,
    min_pts: int = 10,
) -> dict[str, float | int]:
    """Compare NEOWISE single-exposure centroid shift against Gaia proper-motion displacement."""
    t = np.asarray(mjd, dtype=np.float64)
    ra_o = np.asarray(obs_ra_deg, dtype=np.float64)
    dec_o = np.asarray(obs_dec_deg, dtype=np.float64)

    empty = {
        "neo_gaia_shift_arcsec": float("nan"),
        "neo_obs_shift_arcsec": float("nan"),
        "neo_f_comoving": float("nan"),
        "neo_late_lag_arcsec": float("nan"),
        "neo_n_early": 0,
        "neo_n_late": 0,
    }
    valid = (
        np.isfinite(t)
        & np.isfinite(ra_o)
        & np.isfinite(dec_o)
        & np.isfinite(ra0_deg)
        & np.isfinite(dec0_deg)
        & np.isfinite(pmra_mas_yr)
        & np.isfinite(pmdec_mas_yr)
    )
    if not np.any(valid):
        return empty

    t = t[valid]
    ra_o = ra_o[valid]
    dec_o = dec_o[valid]

    yr = 2000.0 + (t - 51544.5) / DAYS_PER_JULIAN_YEAR
    cosd = float(np.cos(np.radians(float(dec0_deg))))
    if abs(cosd) < 1e-6:
        return empty

    ra_g, dec_g = propagate_ra_dec(
        float(ra0_deg), float(dec0_deg), float(pmra_mas_yr), float(pmdec_mas_yr), GAIA_DR3_EPOCH_MJD, t
    )

    dx_obs = ((ra_o - float(ra0_deg) + 180.0) % 360.0 - 180.0) * 3600.0 * cosd
    dy_obs = (dec_o - float(dec0_deg)) * 3600.0
    dx_gaia = ((np.asarray(ra_g, dtype=np.float64) - float(ra0_deg) + 180.0) % 360.0 - 180.0) * 3600.0 * cosd
    dy_gaia = (np.asarray(dec_g, dtype=np.float64) - float(dec0_deg)) * 3600.0

    m_early = yr < float(early_max_yr)
    m_late = yr >= float(late_min_yr)
    n_early = int(np.sum(m_early))
    n_late = int(np.sum(m_late))
    if n_early < int(min_pts) or n_late < int(min_pts):
        empty["neo_n_early"] = n_early
        empty["neo_n_late"] = n_late
        return empty

    dxo_e, dyo_e = float(np.median(dx_obs[m_early])), float(np.median(dy_obs[m_early]))
    dxo_l, dyo_l = float(np.median(dx_obs[m_late])), float(np.median(dy_obs[m_late]))
    dxg_e, dyg_e = float(np.median(dx_gaia[m_early])), float(np.median(dy_gaia[m_early]))
    dxg_l, dyg_l = float(np.median(dx_gaia[m_late])), float(np.median(dy_gaia[m_late]))

    vgx, vgy = dxg_l - dxg_e, dyg_l - dyg_e
    vox, voy = dxo_l - dxo_e, dyo_l - dyo_e
    gaia_shift = float(np.hypot(vgx, vgy))
    obs_shift = float(np.hypot(vox, voy))
    late_lag = float(np.hypot(dxo_l - dxg_l, dyo_l - dyg_l))
    f_comov = float((vox * vgx + voy * vgy) / (gaia_shift**2)) if gaia_shift >= 0.3 else float("nan")

    return {
        "neo_gaia_shift_arcsec": gaia_shift,
        "neo_obs_shift_arcsec": obs_shift,
        "neo_f_comoving": f_comov,
        "neo_late_lag_arcsec": late_lag,
        "neo_n_early": n_early,
        "neo_n_late": n_late,
    }
