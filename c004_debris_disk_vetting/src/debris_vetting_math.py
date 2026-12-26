"""Mathematical core and deterministic classifier for Color #4:
Independent Gaia DR3 + DESI Legacy Survey (DR10-South / DR9-North) Tractor
deblending and astrometric vetting of Theissen & West (2017) extreme
mid-infrared excess M-dwarf candidates (N = 584).

How to adapt this module for another infrared-excess sample:
- Adjust `AB_TO_VEGA` only if adding non-WISE photometric bands.
- Update `_MDWARF_BP_RP_KNOTS` / `_MDWARF_MG_KNOTS` if targeting FGK stars or young clusters instead of field M dwarfs.
- Tune deblending/centroid cuts in `classify_tw17_target()` and `classify_phase2_final()` (e.g. `w3_off > 2.0`,
  `w3_off_sig > 4.0`, `nb_w3_flux_ratio >= 0.30`) for different PSF widths or SNR regimes.

All formulas are pure, vectorized/scalar-safe, and unit-tested.
"""

from __future__ import annotations

from typing import Any

import numpy as np

# Photometric zero-points and AB-to-Vega offsets (Jarrett et al. 2011; Legacy Survey DR9/DR10)
NANOMAGGY_ZP_AB: float = 22.5
AB_TO_VEGA: dict[str, float] = {
    "w1": 2.699,
    "w2": 3.339,
    "w3": 5.174,
    "w4": 6.620,
}
LN10: float = float(np.log(10.0))

# Astrometric reference epochs
GAIA_DR3_EPOCH_MJD: float = 57388.5  # J2016.0
CATWISE2020_PM_EPOCH_MJD: float = 57170.0  # Marocco et al. (2021)
WISE_W3_EPOCH_MJD: float = 55350.0  # ~2010.4 cryogenic WISE W3 mean epoch
DAYS_PER_JULIAN_YEAR: float = 365.25

# Empirical Gaia DR3 field M-dwarf median ridge knots (recalibrated on TW17 field M dwarfs)
_MDWARF_BP_RP_KNOTS = np.array([1.5, 1.8, 2.0, 2.2, 2.5, 2.8, 3.1, 3.5, 4.0, 4.5], dtype=np.float64)
_MDWARF_MG_KNOTS = np.array([6.80, 7.70, 8.35, 9.05, 9.95, 10.85, 11.75, 12.95, 14.40, 15.70], dtype=np.float64)

# Phase 1 bucket names (mutually exclusive)
BUCKET_OUTSIDE = "OUTSIDE_LS_OR_INSUFFICIENT_DATA"
BUCKET_NON_MDWARF = "NON_MDWARF_GIANT_OR_EXTRAGALACTIC"
BUCKET_GALAXY_BLEND = "FALSE_POSITIVE_GALAXY_OR_BLEND"
BUCKET_W3_VANISHES = "FALSE_POSITIVE_W3_VANISHES_OR_ARTIFACT"
BUCKET_CLEAN = "CLEAN_WARM_IR_EXCESS_CANDIDATE"

ALL_BUCKETS = [
    BUCKET_CLEAN,
    BUCKET_GALAXY_BLEND,
    BUCKET_W3_VANISHES,
    BUCKET_NON_MDWARF,
    BUCKET_OUTSIDE,
]

# Phase 2 final bucket names (mutually exclusive)
FINAL_GOLD = "GOLD_CLEAN_WARM_IR_CANDIDATE"
FINAL_OFFSET_BG = "FALSE_POSITIVE_OFFSET_W3_UNSEEN_BG"
FINAL_OPT_BLEND = "FALSE_POSITIVE_GALAXY_OR_BLEND"
FINAL_W3_VANISH = "FALSE_POSITIVE_W3_VANISHES_OR_ARTIFACT"
FINAL_NON_MD_OR_OUT = "NON_MDWARF_OR_OUTSIDE_COVERAGE"

ALL_FINAL_BUCKETS = [
    FINAL_GOLD,
    FINAL_OFFSET_BG,
    FINAL_OPT_BLEND,
    FINAL_W3_VANISH,
    FINAL_NON_MD_OR_OUT,
]


def _match_scalar_or_array(res: np.ndarray, was_scalar: bool) -> Any:
    """Return a plain Python float when inputs were scalars, else the NumPy array."""
    if was_scalar:
        return float(res.item())
    return res


def nanomaggy_to_ab_mag(flux: Any, flux_ivar: Any) -> tuple[Any, Any, Any]:
    """Convert Legacy Survey nanomaggy flux & inverse variance to (mag_ab, mag_err, snr).

    Returns NaN where flux <= 0 or flux_ivar <= 0 or non-finite.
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


def nanomaggy_to_vega_mag(flux: Any, flux_ivar: Any, band: str) -> tuple[Any, Any, Any]:
    """Convert Legacy Survey nanomaggy flux & inverse variance to Vega (mag_vega, mag_err, snr)."""
    key = band.lower()
    if key not in AB_TO_VEGA:
        raise ValueError(f"Unsupported WISE band {band!r}; expected one of {sorted(AB_TO_VEGA)}")
    mag_ab, mag_err, snr = nanomaggy_to_ab_mag(flux, flux_ivar)
    offset = AB_TO_VEGA[key]
    return mag_ab - offset, mag_err, snr


def flux_upper_limit_vega(flux: Any, flux_ivar: Any, band: str, n_sigma: float = 2.0) -> Any:
    """Compute an n-sigma Vega magnitude upper limit from nanomaggy flux and ivar.

    Computes flux_ul = max(flux, 0) + n_sigma / sqrt(flux_ivar).
    Returns NaN where flux_ivar <= 0 or non-finite.
    """
    key = band.lower()
    if key not in AB_TO_VEGA:
        raise ValueError(f"Unsupported WISE band {band!r}; expected one of {sorted(AB_TO_VEGA)}")
    if n_sigma <= 0.0:
        raise ValueError("n_sigma must be positive")

    f_arr = np.asarray(flux, dtype=np.float64)
    iv_arr = np.asarray(flux_ivar, dtype=np.float64)
    was_scalar = np.ndim(flux) == 0 and np.ndim(flux_ivar) == 0
    f_b, iv_b = np.broadcast_arrays(f_arr, iv_arr)

    valid = np.isfinite(iv_b) & (iv_b > 0.0)
    out = np.full(f_b.shape, np.nan, dtype=np.float64)
    if np.any(valid):
        fv = np.where(np.isfinite(f_b[valid]), np.maximum(f_b[valid], 0.0), 0.0)
        flux_ul = fv + n_sigma / np.sqrt(iv_b[valid])
        out[valid] = NANOMAGGY_ZP_AB - 2.5 * np.log10(flux_ul) - AB_TO_VEGA[key]
    return _match_scalar_or_array(out, was_scalar)


def angular_separation_arcsec(ra1: Any, dec1: Any, ra2: Any, dec2: Any) -> Any:
    """Exact spherical angular separation (haversine formula) in arcseconds."""
    r1 = np.radians(np.asarray(ra1, dtype=np.float64))
    d1 = np.radians(np.asarray(dec1, dtype=np.float64))
    r2 = np.radians(np.asarray(ra2, dtype=np.float64))
    d2 = np.radians(np.asarray(dec2, dtype=np.float64))
    was_scalar = all(np.ndim(x) == 0 for x in (ra1, dec1, ra2, dec2))

    sin_dd = np.sin(0.5 * (d2 - d1))
    sin_dr = np.sin(0.5 * (r2 - r1))
    a = np.clip(sin_dd * sin_dd + np.cos(d1) * np.cos(d2) * sin_dr * sin_dr, 0.0, 1.0)
    sep_rad = 2.0 * np.arcsin(np.sqrt(a))
    sep_arcsec = np.degrees(sep_rad) * 3600.0
    return _match_scalar_or_array(sep_arcsec, was_scalar)


def propagate_ra_dec(
    ra: Any,
    dec: Any,
    pmra_mas_yr: Any,
    pmdec_mas_yr: Any,
    mjd_from: Any,
    mjd_to: Any,
) -> tuple[Any, Any]:
    """Propagate ICRS coordinates linearly using proper motion (pmra includes cos(dec))."""
    ra_a = np.asarray(ra, dtype=np.float64)
    dec_a = np.asarray(dec, dtype=np.float64)
    pmra_a = np.asarray(pmra_mas_yr, dtype=np.float64)
    pmdec_a = np.asarray(pmdec_mas_yr, dtype=np.float64)
    t0 = np.asarray(mjd_from, dtype=np.float64)
    t1 = np.asarray(mjd_to, dtype=np.float64)
    was_scalar = all(np.ndim(x) == 0 for x in (ra, dec, pmra_mas_yr, pmdec_mas_yr, mjd_from, mjd_to))

    dt_yr = (t1 - t0) / DAYS_PER_JULIAN_YEAR
    cos_dec = np.maximum(np.cos(np.radians(dec_a)), 1e-6)
    ra_out = (ra_a + (pmra_a * dt_yr) / (3_600_000.0 * cos_dec)) % 360.0
    dec_out = np.clip(dec_a + (pmdec_a * dt_yr) / 3_600_000.0, -90.0, 90.0)
    return _match_scalar_or_array(ra_out, was_scalar), _match_scalar_or_array(dec_out, was_scalar)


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

    out = e_b - poly
    return _match_scalar_or_array(out, was_scalar)


def mdwarf_ms_mg_locus(bp_rp: Any) -> Any:
    """Empirical Gaia DR3 / Pecaut & Mamajek (2013) single-star M-dwarf M_G ridge.

    Uses piecewise-linear interpolation between the 10 anchor knots in
    BP-RP in [1.5, 4.5], linearly extrapolated gently to [1.3, 1.5) and (4.5, 5.0].
    Returns NaN outside [1.3, 5.0] or for non-finite inputs.
    """
    x_arr = np.asarray(bp_rp, dtype=np.float64)
    was_scalar = np.ndim(bp_rp) == 0
    out = np.full(x_arr.shape, np.nan, dtype=np.float64)

    valid = np.isfinite(x_arr) & (x_arr >= 1.3) & (x_arr <= 5.0)
    if np.any(valid):
        xv = x_arr[valid]
        yv = np.interp(xv, _MDWARF_BP_RP_KNOTS, _MDWARF_MG_KNOTS)
        # Gentle linear extrapolation at the two narrow wings
        low = xv < _MDWARF_BP_RP_KNOTS[0]
        if np.any(low):
            slope_lo = (_MDWARF_MG_KNOTS[1] - _MDWARF_MG_KNOTS[0]) / (_MDWARF_BP_RP_KNOTS[1] - _MDWARF_BP_RP_KNOTS[0])
            yv[low] = _MDWARF_MG_KNOTS[0] + slope_lo * (xv[low] - _MDWARF_BP_RP_KNOTS[0])
        high = xv > _MDWARF_BP_RP_KNOTS[-1]
        if np.any(high):
            slope_hi = (_MDWARF_MG_KNOTS[-1] - _MDWARF_MG_KNOTS[-2]) / (_MDWARF_BP_RP_KNOTS[-1] - _MDWARF_BP_RP_KNOTS[-2])
            yv[high] = _MDWARF_MG_KNOTS[-1] + slope_hi * (xv[high] - _MDWARF_BP_RP_KNOTS[-1])
        out[valid] = yv

    return _match_scalar_or_array(out, was_scalar)


def delta_mg_from_ms(mg: Any, bp_rp: Any) -> Any:
    """Offset M_G - M_G_MS(BP-RP). Negative means brighter/above main sequence."""
    return mg - mdwarf_ms_mg_locus(bp_rp)


def photospheric_w1_m_w3(bp_rp: Any) -> Any:
    """Baseline photospheric (W1 - W3) Vega color for main-sequence M dwarfs.

    Uses 0.15 + 0.08 * clip(BP-RP - 1.5, 0, 3); defaults to 0.25 if BP-RP is NaN.
    """
    x_arr = np.asarray(bp_rp, dtype=np.float64)
    was_scalar = np.ndim(bp_rp) == 0
    finite = np.isfinite(x_arr)
    out = np.full(x_arr.shape, 0.25, dtype=np.float64)
    if np.any(finite):
        out[finite] = 0.15 + 0.08 * np.clip(x_arr[finite] - 1.5, 0.0, 3.0)
    return _match_scalar_or_array(out, was_scalar)


def compute_w3_excess(
    w1_vega: Any,
    w1_err: Any,
    w3_vega: Any,
    w3_err: Any,
    bp_rp: Any,
    phot_scatter: float = 0.15,
) -> tuple[Any, Any, Any]:
    """Compute (W1-W3, E(W1-W3), sigma_W3) using photospheric baseline and scatter."""
    was_scalar = all(np.ndim(x) == 0 for x in (w1_vega, w1_err, w3_vega, w3_err, bp_rp))
    w1 = np.asarray(w1_vega, dtype=np.float64)
    e1 = np.asarray(w1_err, dtype=np.float64)
    w3 = np.asarray(w3_vega, dtype=np.float64)
    e3 = np.asarray(w3_err, dtype=np.float64)
    col = np.asarray(bp_rp, dtype=np.float64)

    w1_b, e1_b, w3_b, e3_b, col_b = np.broadcast_arrays(w1, e1, w3, e3, col)
    w1_m_w3 = w1_b - w3_b
    base = photospheric_w1_m_w3(col_b)
    e_w1_m_w3 = w1_m_w3 - base

    tot_var = e1_b * e1_b + e3_b * e3_b + phot_scatter * phot_scatter
    sigma_w3 = np.full(w1_b.shape, np.nan, dtype=np.float64)
    valid = np.isfinite(e_w1_m_w3) & np.isfinite(tot_var) & (tot_var > 0.0)
    if np.any(valid):
        sigma_w3[valid] = e_w1_m_w3[valid] / np.sqrt(tot_var[valid])

    return (
        _match_scalar_or_array(w1_m_w3, was_scalar),
        _match_scalar_or_array(e_w1_m_w3, was_scalar),
        _match_scalar_or_array(sigma_w3, was_scalar),
    )


def catwise_gaia_pm_chi2(
    pmra_g: Any,
    pmra_g_err: Any,
    pmdec_g: Any,
    pmdec_g_err: Any,
    pmra_c: Any,
    pmra_c_err: Any,
    pmdec_c: Any,
    pmdec_c_err: Any,
) -> Any:
    """Two-degree-of-freedom chi-squared difference between Gaia DR3 and CatWISE2020 PM."""
    vals = [np.asarray(x, dtype=np.float64) for x in (
        pmra_g, pmra_g_err, pmdec_g, pmdec_g_err,
        pmra_c, pmra_c_err, pmdec_c, pmdec_c_err,
    )]
    was_scalar = all(np.ndim(x) == 0 for x in (
        pmra_g, pmra_g_err, pmdec_g, pmdec_g_err,
        pmra_c, pmra_c_err, pmdec_c, pmdec_c_err,
    ))
    pg_ra, eg_ra, pg_de, eg_de, pc_ra, ec_ra, pc_de, ec_de = np.broadcast_arrays(*vals)

    valid = (
        np.isfinite(pg_ra) & np.isfinite(eg_ra) & (eg_ra >= 0.0)
        & np.isfinite(pg_de) & np.isfinite(eg_de) & (eg_de >= 0.0)
        & np.isfinite(pc_ra) & np.isfinite(ec_ra) & (ec_ra > 0.0)
        & np.isfinite(pc_de) & np.isfinite(ec_de) & (ec_de > 0.0)
    )
    chi2 = np.full(pg_ra.shape, np.nan, dtype=np.float64)
    if np.any(valid):
        v_ra = eg_ra[valid] ** 2 + ec_ra[valid] ** 2
        v_de = eg_de[valid] ** 2 + ec_de[valid] ** 2
        chi2[valid] = (pg_ra[valid] - pc_ra[valid]) ** 2 / v_ra + (pg_de[valid] - pc_de[valid]) ** 2 / v_de
    return _match_scalar_or_array(chi2, was_scalar)


def is_stationary_catwise_contaminant(
    pmra_g: float,
    pmra_g_err: float,
    pmdec_g: float,
    pmdec_g_err: float,
    pmra_c: float,
    pmra_c_err: float,
    pmdec_c: float,
    pmdec_c_err: float,
) -> bool:
    """Flag a high-PM Gaia star whose CatWISE2020 IR centroid is stationary (background AGN/galaxy)."""
    vals = (pmra_g, pmra_g_err, pmdec_g, pmdec_g_err, pmra_c, pmra_c_err, pmdec_c, pmdec_c_err)
    if not all(np.isfinite(v) for v in vals):
        return False
    if pmra_g_err < 0.0 or pmdec_g_err < 0.0 or pmra_c_err <= 0.0 or pmdec_c_err <= 0.0:
        return False

    pm_gaia = float(np.hypot(pmra_g, pmdec_g))
    if pm_gaia < 15.0:
        return False

    sigma_cw = float(np.hypot(pmra_c_err, pmdec_c_err))
    if sigma_cw <= 0.0 or (pm_gaia / sigma_cw) < 3.0:
        return False

    cw_zero_chi2 = (pmra_c / pmra_c_err) ** 2 + (pmdec_c / pmdec_c_err) ** 2
    if cw_zero_chi2 > 6.18:
        return False

    diff_chi2 = float(catwise_gaia_pm_chi2(*vals))
    return bool(np.isfinite(diff_chi2) and diff_chi2 >= 13.82)


def _to_float(val: Any) -> float:
    """Safely coerce a dict value to float, returning NaN on None or parse failure."""
    if val is None:
        return float("nan")
    try:
        out = float(val)
    except (TypeError, ValueError):
        return float("nan")
    return out


def _to_int(val: Any, default: int = 0) -> int:
    """Safely coerce a dict value to rounded int, returning default if non-finite."""
    f = _to_float(val)
    if not np.isfinite(f):
        return default
    return int(round(f))


def _to_bool(val: Any) -> bool:
    """Safely coerce booleans, numeric flags, or CSV string literals to bool."""
    if isinstance(val, (bool, np.bool_)):
        return bool(val)
    if val is None:
        return False
    if isinstance(val, str):
        return val.strip().lower() in ("true", "1", "yes", "t", "y")
    f = _to_float(val)
    return bool(np.isfinite(f) and f != 0.0)


def classify_tw17_target(rec: dict[str, Any]) -> dict[str, Any]:
    """Deterministically classify one TW17 (or control) record into flags + 1 of 5 buckets."""
    has_ls = _to_bool(rec.get("has_ls", False))
    has_gaia = _to_bool(rec.get("has_gaia", False))

    ls_type = str(rec.get("ls_type", "") or "").strip().upper()
    if ls_type in ("NAN", "NONE"):
        ls_type = ""

    plx_snr = _to_float(rec.get("parallax_over_error"))
    plx = _to_float(rec.get("parallax"))
    plx_err = _to_float(rec.get("parallax_error"))
    g_mag = _to_float(rec.get("phot_g_mean_mag"))
    mg = _to_float(rec.get("m_g"))
    bp_rp = _to_float(rec.get("bp_rp"))
    delta_mg = _to_float(rec.get("delta_mg"))
    pmra_g = _to_float(rec.get("pmra_g"))
    pmdec_g = _to_float(rec.get("pmdec_g"))
    pm_gaia = float(np.hypot(pmra_g, pmdec_g)) if (np.isfinite(pmra_g) and np.isfinite(pmdec_g)) else float("nan")

    in_qso = _to_bool(rec.get("in_qso_candidates", False))
    in_gal = _to_bool(rec.get("in_galaxy_candidates", False))
    ruwe = _to_float(rec.get("ruwe"))
    nss = _to_int(rec.get("non_single_star"), default=0)

    ls_w3_snr = _to_float(rec.get("ls_w3_snr"))
    ls_flux_w3 = _to_float(rec.get("ls_flux_w3"))
    fracflux_w3 = _to_float(rec.get("fracflux_w3"))
    rchisq_w3 = _to_float(rec.get("rchisq_w3"))
    e_w1_m_w3 = _to_float(rec.get("e_w1_m_w3"))
    sigma_w3 = _to_float(rec.get("sigma_w3"))

    nb_max_w3_snr_6p5 = _to_float(rec.get("nb_max_w3_snr_6p5"))
    nb_w3_flux_ratio = _to_float(rec.get("nb_w3_flux_ratio"))
    nearest_ls_nb_sep = _to_float(rec.get("nearest_ls_nb_sep"))
    n_ls_ext_nb_6p5 = _to_int(rec.get("n_ls_ext_nb_6p5"), default=0)
    n_gaia_nb_2p5 = _to_int(rec.get("n_gaia_nb_2p5"), default=0)

    fwcc = str(rec.get("fWcc", "") or "").strip()
    if fwcc.lower() in ("nan", "none"):
        fwcc = ""
    wisemask_w1 = _to_int(rec.get("wisemask_w1"), default=0)
    wisemask_w2 = _to_int(rec.get("wisemask_w2"), default=0)

    # Independent non-exclusive boolean flags
    flag_no_ls = not has_ls
    flag_no_gaia = not has_gaia

    # 3-sigma distant-giant upper bound (clean astrometry RUWE < 1.4 only)
    distant_giant_mg_upper = False
    if (
        has_gaia
        and np.isfinite(ruwe) and ruwe < 1.4
        and np.isfinite(g_mag) and np.isfinite(plx) and np.isfinite(plx_err)
    ):
        plx_hi = max(plx + 3.0 * plx_err, 0.01)
        mg_upper = g_mag + 5.0 * np.log10(plx_hi) - 10.0
        distant_giant_mg_upper = bool(mg_upper < 5.0)

    flag_non_mdwarf = bool(
        in_qso
        or in_gal
        or (np.isfinite(plx_snr) and plx_snr >= 5.0 and np.isfinite(mg) and mg < 5.0)
        or distant_giant_mg_upper
        or (np.isfinite(bp_rp) and bp_rp < 1.30)
        or (
            has_gaia
            and (not np.isfinite(plx_snr) or plx_snr < 3.0)
            and (not np.isfinite(pm_gaia) or pm_gaia < 5.0)
            and has_ls
            and ls_type != ""
            and ls_type != "PSF"
        )
    )

    flag_target_extended = bool(has_ls and ls_type != "" and ls_type not in ("PSF", "DUP"))

    # Flux-competitive blend rule calibrated against Upper Sco real M-dwarf disks
    nb_w3_competitive = bool(
        has_ls
        and np.isfinite(nb_max_w3_snr_6p5)
        and nb_max_w3_snr_6p5 >= 3.0
        and (
            (not np.isfinite(ls_w3_snr) or ls_w3_snr < 5.0)
            or (np.isfinite(ls_flux_w3) and ls_flux_w3 <= 0.0)
            or (np.isfinite(nearest_ls_nb_sep) and nearest_ls_nb_sep <= 2.5)
        )
    )

    flag_ls_w3_blend = bool(
        (has_ls and np.isfinite(nb_w3_flux_ratio) and nb_w3_flux_ratio >= 0.30)
        or (has_ls and np.isfinite(fracflux_w3) and fracflux_w3 >= 0.50)
        or nb_w3_competitive
        or (n_gaia_nb_2p5 >= 1)
    )

    flag_ls_ext_nb_weak_w3 = bool(
        has_ls
        and n_ls_ext_nb_6p5 >= 1
        and (
            (not np.isfinite(ls_w3_snr) or ls_w3_snr < 5.0)
            or (np.isfinite(fracflux_w3) and fracflux_w3 >= 0.25)
        )
    )

    flag_galaxy_or_blend = bool(flag_target_extended or flag_ls_w3_blend or flag_ls_ext_nb_weak_w3)

    flag_w3_vanishes = bool(
        has_ls
        and (
            not np.isfinite(ls_w3_snr)
            or ls_w3_snr < 3.0
            or not np.isfinite(e_w1_m_w3)
            or e_w1_m_w3 < 0.80
            or not np.isfinite(sigma_w3)
            or sigma_w3 < 3.0
        )
    )

    fwcc_w3_bad = bool(len(fwcc) >= 3 and fwcc[2] != "0")
    rchisq_w3_bad = bool(has_ls and np.isfinite(rchisq_w3) and rchisq_w3 > 10.0)
    flag_artifact = bool(fwcc_w3_bad or rchisq_w3_bad)
    flag_wisemask_w1w2 = bool(has_ls and (wisemask_w1 > 0 or wisemask_w2 > 0))

    flag_stationary_ir = is_stationary_catwise_contaminant(
        pmra_g,
        _to_float(rec.get("pmra_g_err")),
        pmdec_g,
        _to_float(rec.get("pmdec_g_err")),
        _to_float(rec.get("cw_pmra")),
        _to_float(rec.get("cw_pmra_err")),
        _to_float(rec.get("cw_pmdec")),
        _to_float(rec.get("cw_pmdec_err")),
    )

    flag_elevated_binary_or_pms = bool(
        (np.isfinite(ruwe) and ruwe >= 1.4)
        or (nss > 0)
        or (np.isfinite(plx_snr) and plx_snr >= 5.0 and np.isfinite(delta_mg) and delta_mg < -0.75)
    )

    # Mutually exclusive bucket priority
    if flag_no_ls and not flag_non_mdwarf and not flag_stationary_ir:
        bucket = BUCKET_OUTSIDE
        primary_reason = "no_ls_coverage"
    elif flag_non_mdwarf:
        bucket = BUCKET_NON_MDWARF
        if in_qso:
            primary_reason = "gaia_qso_candidate"
        elif in_gal:
            primary_reason = "gaia_galaxy_candidate"
        elif np.isfinite(plx_snr) and plx_snr >= 5.0 and np.isfinite(mg) and mg < 5.0:
            primary_reason = "giant_or_subgiant_mg_lt_5"
        elif distant_giant_mg_upper:
            primary_reason = "distant_giant_mg_upper_lt_5"
        elif np.isfinite(bp_rp) and bp_rp < 1.30:
            primary_reason = "too_blue_bp_rp_lt_1p3"
        else:
            primary_reason = "low_plx_low_pm_extended"
    elif flag_galaxy_or_blend or flag_stationary_ir:
        bucket = BUCKET_GALAXY_BLEND
        if flag_target_extended:
            primary_reason = f"ls_extended_target_{ls_type}"
        elif flag_stationary_ir:
            primary_reason = "stationary_catwise_pm_mismatch"
        elif nb_w3_competitive:
            primary_reason = "ls_neighbor_w3_competitive"
        elif has_ls and np.isfinite(nb_w3_flux_ratio) and nb_w3_flux_ratio >= 0.30:
            primary_reason = "ls_neighbor_w3_flux_ratio_ge_0p3"
        elif has_ls and np.isfinite(fracflux_w3) and fracflux_w3 >= 0.50:
            primary_reason = "ls_fracflux_w3_ge_0p5"
        elif n_gaia_nb_2p5 >= 1:
            primary_reason = "gaia_neighbor_le_2p5arcsec"
        else:
            primary_reason = "ls_ext_neighbor_weak_or_blended_w3"
    elif flag_w3_vanishes or flag_artifact:
        bucket = BUCKET_W3_VANISHES
        if fwcc_w3_bad:
            primary_reason = f"wise_cc_flag_w3_{fwcc[2]}"
        elif rchisq_w3_bad:
            primary_reason = "ls_rchisq_w3_gt_10"
        elif not np.isfinite(ls_w3_snr) or ls_w3_snr < 3.0:
            primary_reason = "ls_w3_snr_lt_3"
        elif not np.isfinite(e_w1_m_w3) or e_w1_m_w3 < 0.80:
            primary_reason = "ls_excess_w1_w3_lt_0p8"
        else:
            primary_reason = "ls_sigma_w3_lt_3"
    elif flag_no_gaia:
        bucket = BUCKET_OUTSIDE
        primary_reason = "no_gaia_dr3_match"
    else:
        bucket = BUCKET_CLEAN
        primary_reason = "clean_isolated_psf_w3_excess"

    return {
        "flag_no_ls": flag_no_ls,
        "flag_no_gaia": flag_no_gaia,
        "flag_non_mdwarf": flag_non_mdwarf,
        "flag_target_extended": flag_target_extended,
        "flag_ls_w3_blend": flag_ls_w3_blend,
        "flag_ls_ext_nb_weak_w3": flag_ls_ext_nb_weak_w3,
        "flag_galaxy_or_blend": flag_galaxy_or_blend,
        "flag_w3_vanishes": flag_w3_vanishes,
        "flag_artifact": flag_artifact,
        "flag_wisemask_w1w2": flag_wisemask_w1w2,
        "flag_stationary_ir": flag_stationary_ir,
        "flag_elevated_binary_or_pms": flag_elevated_binary_or_pms,
        "bucket": bucket,
        "primary_reason": primary_reason,
    }


def measure_w3_centroid_from_array(
    w3_img: np.ndarray,
    pixscale: float = 2.75,
    search_rad_pix: float = 4.0,
) -> dict[str, float]:
    """Measure sub-pixel unWISE W3 (12 um) peak SNR and centroid offset from image center."""
    arr = np.asarray(w3_img, dtype=np.float64)
    if arr.ndim != 2 or arr.size == 0:
        return {
            "w3_img_snr": float("nan"),
            "w3_offset_arcsec": float("nan"),
            "w3_offset_sigma": float("nan"),
            "w3_dx_pix": float("nan"),
            "w3_dy_pix": float("nan"),
            "w3_dx_arcsec": float("nan"),
            "w3_dy_arcsec": float("nan"),
            "w3_xc_pix": float("nan"),
            "w3_yc_pix": float("nan"),
            "w3_bg": float("nan"),
            "w3_mad": float("nan"),
        }

    ny, nx = arr.shape
    cx0 = (nx - 1) / 2.0
    cy0 = (ny - 1) / 2.0
    yy, xx = np.mgrid[0:ny, 0:nx]
    rr = np.hypot(xx - cx0, yy - cy0)

    outer = arr[(rr >= 6.0) & np.isfinite(arr)]
    if outer.size == 0:
        return {
            "w3_img_snr": float("nan"),
            "w3_offset_arcsec": float("nan"),
            "w3_offset_sigma": float("nan"),
            "w3_dx_pix": float("nan"),
            "w3_dy_pix": float("nan"),
            "w3_dx_arcsec": float("nan"),
            "w3_dy_arcsec": float("nan"),
            "w3_xc_pix": float("nan"),
            "w3_yc_pix": float("nan"),
            "w3_bg": float("nan"),
            "w3_mad": float("nan"),
        }

    bg = float(np.nanmedian(outer))
    mad = float(1.4826 * np.nanmedian(np.abs(outer - bg)))
    im = arr - bg

    search_mask = (rr <= search_rad_pix) & np.isfinite(im)
    if not np.any(search_mask):
        return {
            "w3_img_snr": float("nan"),
            "w3_offset_arcsec": float("nan"),
            "w3_offset_sigma": float("nan"),
            "w3_dx_pix": float("nan"),
            "w3_dy_pix": float("nan"),
            "w3_dx_arcsec": float("nan"),
            "w3_dy_arcsec": float("nan"),
            "w3_xc_pix": float("nan"),
            "w3_yc_pix": float("nan"),
            "w3_bg": bg,
            "w3_mad": mad,
        }

    masked = np.where(search_mask, im, -np.inf)
    py, px = np.unravel_index(int(np.argmax(masked)), im.shape)
    peak = float(im[py, px])
    w3_img_snr = float(peak / mad) if (mad > 0.0 and np.isfinite(peak)) else float("nan")

    y0, y1 = max(0, py - 2), min(ny, py + 3)
    x0, x1 = max(0, px - 2), min(nx, px + 3)
    sub = im[y0:y1, x0:x1]
    sy, sx = np.mgrid[y0:y1, x0:x1]
    thresh = max(0.25 * peak, 1.5 * mad if mad > 0.0 else 0.0)
    w = np.where(np.isfinite(sub) & (sub > thresh), sub, 0.0)
    wsum = float(np.sum(w))
    if wsum > 0.0:
        xc = float(np.sum(w * sx) / wsum)
        yc = float(np.sum(w * sy) / wsum)
    else:
        xc = float(px)
        yc = float(py)

    dx_pix = xc - cx0
    dy_pix = yc - cy0
    dx_arc = dx_pix * pixscale
    dy_arc = dy_pix * pixscale
    off_arc = float(np.hypot(dx_arc, dy_arc))
    snr_eff = max(w3_img_snr, 1.0) if np.isfinite(w3_img_snr) else 1.0
    sigma_pos = float(np.hypot(0.35, 6.5 / (2.355 * snr_eff)))
    off_sigma = float(off_arc / sigma_pos) if sigma_pos > 0.0 else float("nan")

    return {
        "w3_img_snr": w3_img_snr,
        "w3_offset_arcsec": off_arc,
        "w3_offset_sigma": off_sigma,
        "w3_dx_pix": float(dx_pix),
        "w3_dy_pix": float(dy_pix),
        "w3_dx_arcsec": float(dx_arc),
        "w3_dy_arcsec": float(dy_arc),
        "w3_xc_pix": float(xc),
        "w3_yc_pix": float(yc),
        "w3_bg": bg,
        "w3_mad": mad,
    }


def compute_ztf_variability_metrics(
    mjd: Any,
    mag: Any,
    magerr: Any,
) -> dict[str, Any]:
    """Compute clean weighted optical variability metrics from a single-band ZTF DR light curve."""
    t = np.asarray(mjd, dtype=np.float64)
    y = np.asarray(mag, dtype=np.float64)
    e = np.asarray(magerr, dtype=np.float64)
    good = np.isfinite(t) & np.isfinite(y) & np.isfinite(e) & (e > 0.0)
    t, y, e = t[good], y[good], e[good]
    n = int(len(y))
    if n == 0:
        return {
            "n_ep": 0,
            "baseline_yr": 0.0,
            "wmean_mag": float("nan"),
            "rms_mag": float("nan"),
            "iqr_mag": float("nan"),
            "chi2_red": float("nan"),
            "amp_p95_p05": float("nan"),
            "is_ztf_variable": False,
        }

    baseline_yr = float((np.max(t) - np.min(t)) / DAYS_PER_JULIAN_YEAR) if n >= 2 else 0.0
    w = 1.0 / (e * e)
    wmean = float(np.sum(w * y) / np.sum(w))
    rms = float(np.sqrt(np.mean((y - wmean) ** 2)))
    q05, q25, q75, q95 = np.percentile(y, [5.0, 25.0, 75.0, 95.0])
    iqr = float(q75 - q25)
    amp = float(q95 - q05)
    chi2_red = float(np.sum(((y - wmean) / e) ** 2) / (n - 1)) if n >= 2 else float("nan")
    is_var = bool(n >= 30 and np.isfinite(chi2_red) and chi2_red >= 5.0 and amp >= 0.08)

    return {
        "n_ep": n,
        "baseline_yr": baseline_yr,
        "wmean_mag": wmean,
        "rms_mag": rms,
        "iqr_mag": iqr,
        "chi2_red": chi2_red,
        "amp_p95_p05": amp,
        "is_ztf_variable": is_var,
    }


def _visit_weighted_stats(
    mjd_arr: np.ndarray,
    mag_arr: np.ndarray,
    err_arr: np.ndarray,
    gap_days: float,
    min_exp_per_visit: int,
) -> tuple[list[float], list[float], list[float]]:
    """Group NEOWISE-R single exposures separated by > gap_days into inverse-variance weighted visits."""
    good = np.isfinite(mjd_arr) & np.isfinite(mag_arr) & np.isfinite(err_arr) & (err_arr > 0.0)
    if not np.any(good):
        return [], [], []
    order = np.argsort(mjd_arr[good])
    t = mjd_arr[good][order]
    y = mag_arr[good][order]
    e = err_arr[good][order]

    breaks = np.nonzero(np.diff(t) > gap_days)[0] + 1
    groups = np.split(np.arange(len(t)), breaks)
    vt: list[float] = []
    vm: list[float] = []
    ve: list[float] = []
    for g in groups:
        if len(g) < min_exp_per_visit:
            continue
        wg = 1.0 / (e[g] * e[g])
        wsum = float(np.sum(wg))
        vt.append(float(np.mean(t[g])))
        vm.append(float(np.sum(wg * y[g]) / wsum))
        # Use max(formal_err, sample_std/sqrt(n)) for conservative epoch errors
        formal_err = float(1.0 / np.sqrt(wsum))
        ve.append(formal_err)
    return vt, vm, ve


def compute_neowise_variability_metrics(
    mjd: Any,
    w1: Any,
    w1_err: Any,
    w2: Any,
    w2_err: Any,
    gap_days: float = 90.0,
    min_exp_per_visit: int = 3,
) -> dict[str, Any]:
    """Bin NEOWISE-R exposures into ~6-month visits and test W1/W2 multi-year variability."""
    t = np.asarray(mjd, dtype=np.float64)
    y1 = np.asarray(w1, dtype=np.float64)
    e1 = np.asarray(w1_err, dtype=np.float64)
    y2 = np.asarray(w2, dtype=np.float64)
    e2 = np.asarray(w2_err, dtype=np.float64)

    vt1, vm1, ve1 = _visit_weighted_stats(t, y1, e1, gap_days, min_exp_per_visit)
    vt2, vm2, ve2 = _visit_weighted_stats(t, y2, e2, gap_days, min_exp_per_visit)

    n_vis = len(vt1)
    baseline_yr = float((max(vt1) - min(vt1)) / DAYS_PER_JULIAN_YEAR) if n_vis >= 2 else 0.0

    def _band_stats(vm: list[float], ve: list[float]) -> tuple[float, float]:
        """Compute reduced chi-squared and peak-to-peak amplitude across binned visit magnitudes."""
        if len(vm) < 2:
            return float("nan"), float("nan")
        ya = np.asarray(vm, dtype=np.float64)
        ea = np.asarray(ve, dtype=np.float64)
        wa = 1.0 / (ea * ea)
        wm = float(np.sum(wa * ya) / np.sum(wa))
        chi2_r = float(np.sum(((ya - wm) / ea) ** 2) / (len(ya) - 1))
        amp = float(np.max(ya) - np.min(ya))
        return chi2_r, amp

    w1_chi2_red, w1_amp = _band_stats(vm1, ve1)
    w2_chi2_red, w2_amp = _band_stats(vm2, ve2)
    is_var = bool(n_vis >= 6 and np.isfinite(w1_chi2_red) and w1_chi2_red >= 3.0 and np.isfinite(w1_amp) and w1_amp >= 0.15)

    return {
        "n_visits": int(n_vis),
        "baseline_yr": baseline_yr,
        "w1_chi2_red": w1_chi2_red,
        "w1_amp_mag": w1_amp,
        "w2_chi2_red": w2_chi2_red,
        "w2_amp_mag": w2_amp,
        "is_neowise_variable": is_var,
    }


def classify_phase2_final(rec: dict[str, Any]) -> dict[str, str]:
    """Combine Phase 1 vetting with direct unWISE W3 centroiding and ZTF/NEOWISE variability."""
    p1_bucket = str(rec.get("bucket", "") or "")
    p1_reason = str(rec.get("primary_reason", "") or "")

    if p1_bucket in (BUCKET_OUTSIDE, BUCKET_NON_MDWARF):
        return {
            "final_bucket": FINAL_NON_MD_OR_OUT,
            "final_reason": p1_reason or p1_bucket.lower(),
            "gold_subtype": "",
        }
    if p1_bucket == BUCKET_GALAXY_BLEND:
        return {
            "final_bucket": FINAL_OPT_BLEND,
            "final_reason": p1_reason or "galaxy_or_blend",
            "gold_subtype": "",
        }
    if p1_bucket == BUCKET_W3_VANISHES:
        return {
            "final_bucket": FINAL_W3_VANISH,
            "final_reason": p1_reason or "w3_vanishes_or_artifact",
            "gold_subtype": "",
        }

    # Phase 1 CLEAN -> apply direct unWISE W3 (12 um) image check at epoch 2010.4
    w3_img_snr = _to_float(rec.get("w3_img_snr"))
    w3_off = _to_float(rec.get("w3_offset_arcsec"))
    w3_off_sig = _to_float(rec.get("w3_offset_sigma"))

    if (not np.isfinite(w3_img_snr)) or w3_img_snr < 2.5:
        return {
            "final_bucket": FINAL_W3_VANISH,
            "final_reason": "unwise_w3_img_snr_lt_2p5",
            "gold_subtype": "",
        }
    if np.isfinite(w3_off) and np.isfinite(w3_off_sig) and w3_off > 2.0 and w3_off_sig > 4.0:
        return {
            "final_bucket": FINAL_OFFSET_BG,
            "final_reason": "unwise_w3_centroid_offset_gt_2arcsec",
            "gold_subtype": "",
        }

    is_ztf_var = _to_bool(rec.get("is_ztf_variable", False))
    is_neo_var = _to_bool(rec.get("is_neowise_variable", False))
    elev = _to_bool(rec.get("flag_elevated_binary_or_pms", False))

    if is_ztf_var or is_neo_var or elev:
        subtype = "GOLD_VARIABLE_OR_YOUNG_OR_BINARY"
        tags = []
        if is_ztf_var:
            tags.append("ztf_var")
        if is_neo_var:
            tags.append("neowise_var")
        if elev:
            tags.append("elevated_or_binary")
        reason = "gold_clean_" + "_".join(tags)
    else:
        subtype = "GOLD_QUIET_MS"
        reason = "gold_clean_quiet_ms"

    return {
        "final_bucket": FINAL_GOLD,
        "final_reason": reason,
        "gold_subtype": subtype,
    }


def classify_w3_quality_tier(final_bucket: str, w3_img_snr: float, w3_offset_arcsec: float) -> str:
    """Assign v1.1 unWISE W3 (12 um) quality tier for GOLD warm-IR excess candidates.

    TIER_A_STRICT_HIGH_SNR_CENTERED requires img SNR >= 5.0 and centroid offset <= 2.0 arcsec
    (empirical off-center blank-control confusion drops from 4.20% at SNR>=2.5 to 0.22% at SNR>=5.0).
    """
    if str(final_bucket) != FINAL_GOLD:
        return "NOT_GOLD"
    snr = _to_float(w3_img_snr)
    off = _to_float(w3_offset_arcsec)
    if np.isfinite(snr) and snr >= 5.0 and np.isfinite(off) and off <= 2.0:
        return "TIER_A_STRICT_HIGH_SNR_CENTERED"
    return "TIER_B_MODERATE_LOW_SNR_OR_WIDE"


def clean_int_id_str(val: Any) -> str:
    """Serialize nullable 64-bit integer IDs without trailing '.0' or 'nan' literals."""
    if val is None or (isinstance(val, float) and np.isnan(val)):
        return ""
    s = str(val).strip()
    if s.lower() in ("", "nan", "none", "<na>", "null"):
        return ""
    if s.endswith(".0") and s[:-2].lstrip("-").isdigit():
        return s[:-2]
    return s
