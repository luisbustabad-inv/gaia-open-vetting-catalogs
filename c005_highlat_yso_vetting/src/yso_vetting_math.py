"""Pure, deterministic mathematical core and Phase 1 classifier for Color #5:
Independent Multi-Survey Vetting of High-Galactic-Latitude (|b| > 35 deg, dec > -28 deg)
Gaia DR3 Machine-Learning YSO Candidates (N = 533).

How to adapt this module for another variable-star / YSO sample:
- Adjust `_MS_BP_RP_KNOTS` / `_MS_MG_KNOTS` if targeting giant branches or white dwarfs.
- Tune `compute_ir_disk_excess()` color cuts (`W1-W2 >= 0.35`, `E(W1-W3) >= 0.80`) for different disk classes.
- Tune `analyze_ztf_lightcurve()` thresholds (`flare_mask`, `ls_r2_v >= 0.25`, `bls_r2_v >= 0.45`) for other cadences.

All functions are scalar/vectorized-safe and unit-tested in
c005_highlat_yso_vetting/tests/test_yso_vetting_math.py.
"""

from __future__ import annotations

from typing import Any

import numpy as np
from astropy.timeseries import BoxLeastSquares, LombScargle

# Photometric zero-points and AB-to-Vega offsets (Jarrett et al. 2011; Legacy Survey DR9/DR10)
NANOMAGGY_ZP_AB: float = 22.5
AB_TO_VEGA: dict[str, float] = {
    "w1": 2.699,
    "w2": 3.339,
    "w3": 5.174,
    "w4": 6.620,
}
LN10: float = float(np.log(10.0))

# Astrometric epochs and constants
GAIA_DR3_EPOCH_MJD: float = 57388.5  # J2016.0
WISE_W3_EPOCH_MJD: float = 55350.0  # ~2010.4 cryogenic WISE W3 mean epoch
DAYS_PER_JULIAN_YEAR: float = 365.25
VTAN_CONST: float = 4.74047  # km/s per (mas/yr / mas)

# Smooth piecewise-linear Gaia DR3 single-star Main Sequence ridge across FGKM dwarfs
_MS_BP_RP_KNOTS = np.array(
    [0.5, 0.8, 1.1, 1.3, 1.5, 1.8, 2.0, 2.2, 2.5, 2.8, 3.1, 3.5, 4.0, 4.5],
    dtype=np.float64,
)
_MS_MG_KNOTS = np.array(
    [2.70, 4.50, 5.75, 6.25, 6.80, 7.70, 8.35, 9.05, 9.95, 10.85, 11.75, 12.95, 14.40, 15.70],
    dtype=np.float64,
)

# Phase 1 mutually exclusive bucket constants
BUCKET_DISK_YSO = "STRONG_DISK_YSO_CANDIDATE"
BUCKET_ELEVATED_NODISK = "DISKFREE_ELEVATED_PRE_MS_CANDIDATE"
BUCKET_MULTIPLE_NODISK = "ASTROMETRIC_OR_VISUAL_MULTIPLE_NO_DISK"
BUCKET_NON_YSO_FIELD = "NON_YSO_FIELD_OR_GIANT_OR_HIGH_VTAN"
BUCKET_BLEND_OR_INSUFF = "IR_BLEND_OR_INSUFFICIENT_DATA"

ALL_P1_BUCKETS = [
    BUCKET_DISK_YSO,
    BUCKET_ELEVATED_NODISK,
    BUCKET_MULTIPLE_NODISK,
    BUCKET_NON_YSO_FIELD,
    BUCKET_BLEND_OR_INSUFF,
]

# Phase 2 final bucket constants (mutually exclusive)
FINAL_DISK_YSO = "CONFIRMED_DISK_YSO_CANDIDATE"
FINAL_PERIODIC_EB_ROT = "FALSE_POSITIVE_PERIODIC_OR_EB"
FINAL_FLAT_OR_IR_FP = "FALSE_POSITIVE_FLAT_OR_BLENDED_IR"
FINAL_MULT_OR_FIELD = "DISKFREE_MULTIPLE_OR_FIELD_STAR"
FINAL_ELEV_IRREG_UNVET = "DISKFREE_ELEVATED_IRREGULAR_OR_UNVETTED"

ALL_FINAL_BUCKETS = [
    FINAL_DISK_YSO,
    FINAL_PERIODIC_EB_ROT,
    FINAL_FLAT_OR_IR_FP,
    FINAL_MULT_OR_FIELD,
    FINAL_ELEV_IRREG_UNVET,
]


def _match_scalar_or_array(res: np.ndarray, was_scalar: bool) -> Any:
    """Return a plain Python float when inputs were scalars, else the NumPy array."""
    return float(res.item()) if was_scalar else res


def nanomaggy_to_ab_mag(flux: Any, flux_ivar: Any) -> tuple[Any, Any, Any]:
    """Convert Legacy Survey nanomaggy flux & inverse variance to (mag_ab, mag_err, snr)."""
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
    return mag_ab - AB_TO_VEGA[key], mag_err, snr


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
    sep_arcsec = np.degrees(2.0 * np.arcsin(np.sqrt(a))) * 3600.0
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

    return _match_scalar_or_array(e_b - poly, was_scalar)


def tangential_velocity_km_s(parallax_mas: Any, pmra_mas_yr: Any, pmdec_mas_yr: Any) -> Any:
    """Compute tangential velocity v_tan = 4.74047 * hypot(pmra, pmdec) / parallax_mas."""
    p_a = np.asarray(parallax_mas, dtype=np.float64)
    mr_a = np.asarray(pmra_mas_yr, dtype=np.float64)
    md_a = np.asarray(pmdec_mas_yr, dtype=np.float64)
    was_scalar = all(np.ndim(x) == 0 for x in (parallax_mas, pmra_mas_yr, pmdec_mas_yr))
    p_b, mr_b, md_b = np.broadcast_arrays(p_a, mr_a, md_a)

    valid = np.isfinite(p_b) & (p_b > 0.0) & np.isfinite(mr_b) & np.isfinite(md_b)
    out = np.full(p_b.shape, np.nan, dtype=np.float64)
    if np.any(valid):
        out[valid] = VTAN_CONST * np.hypot(mr_b[valid], md_b[valid]) / p_b[valid]
    return _match_scalar_or_array(out, was_scalar)


def ms_mg_locus(bp_rp: Any) -> Any:
    """Piecewise-linear Gaia DR3 single-star Main Sequence ridge across FGKM dwarfs.

    Defined for BP-RP in [0.4, 5.0] (linearly extrapolated gently outside [0.5, 4.5]).
    Returns NaN outside [0.4, 5.0] or for non-finite inputs.
    """
    x_arr = np.asarray(bp_rp, dtype=np.float64)
    was_scalar = np.ndim(bp_rp) == 0
    out = np.full(x_arr.shape, np.nan, dtype=np.float64)

    valid = np.isfinite(x_arr) & (x_arr >= 0.4) & (x_arr <= 5.0)
    if np.any(valid):
        xv = x_arr[valid]
        yv = np.interp(xv, _MS_BP_RP_KNOTS, _MS_MG_KNOTS)
        lo = xv < _MS_BP_RP_KNOTS[0]
        if np.any(lo):
            sl_lo = (_MS_MG_KNOTS[1] - _MS_MG_KNOTS[0]) / (_MS_BP_RP_KNOTS[1] - _MS_BP_RP_KNOTS[0])
            yv[lo] = _MS_MG_KNOTS[0] + sl_lo * (xv[lo] - _MS_BP_RP_KNOTS[0])
        hi = xv > _MS_BP_RP_KNOTS[-1]
        if np.any(hi):
            sl_hi = (_MS_MG_KNOTS[-1] - _MS_MG_KNOTS[-2]) / (_MS_BP_RP_KNOTS[-1] - _MS_BP_RP_KNOTS[-2])
            yv[hi] = _MS_MG_KNOTS[-1] + sl_hi * (xv[hi] - _MS_BP_RP_KNOTS[-1])
        out[valid] = yv
    return _match_scalar_or_array(out, was_scalar)


def delta_mg_from_ms(mg: Any, bp_rp: Any) -> Any:
    """Offset M_G - M_G_MS(BP-RP). Negative means brighter/above Main Sequence."""
    return mg - ms_mg_locus(bp_rp)


def photospheric_w1_m_w2(bp_rp: Any) -> Any:
    """Baseline photospheric (W1 - W2) Vega color: 0.02 + 0.06 * clip(BP-RP - 1.0, 0, 3.5)."""
    x_arr = np.asarray(bp_rp, dtype=np.float64)
    was_scalar = np.ndim(bp_rp) == 0
    out = np.full(x_arr.shape, 0.15, dtype=np.float64)
    fin = np.isfinite(x_arr)
    if np.any(fin):
        out[fin] = 0.02 + 0.06 * np.clip(x_arr[fin] - 1.0, 0.0, 3.5)
    return _match_scalar_or_array(out, was_scalar)


def photospheric_w1_m_w3(bp_rp: Any) -> Any:
    """Baseline photospheric (W1 - W3) Vega color: 0.15 + 0.08 * clip(BP-RP - 1.5, 0, 3.0)."""
    x_arr = np.asarray(bp_rp, dtype=np.float64)
    was_scalar = np.ndim(bp_rp) == 0
    out = np.full(x_arr.shape, 0.25, dtype=np.float64)
    fin = np.isfinite(x_arr)
    if np.any(fin):
        out[fin] = 0.15 + 0.08 * np.clip(x_arr[fin] - 1.5, 0.0, 3.0)
    return _match_scalar_or_array(out, was_scalar)


def _to_float(val: Any) -> float:
    """Safely coerce a dict value to float, returning NaN on None or parse failure."""
    if val is None:
        return float("nan")
    try:
        return float(val)
    except (TypeError, ValueError):
        return float("nan")


def _to_int(val: Any, default: int = 0) -> int:
    """Safely coerce a dict value to rounded int, returning default if non-finite."""
    f = _to_float(val)
    return int(round(f)) if np.isfinite(f) else default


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


def compute_ir_disk_excess(
    w1: float,
    w1_err: float,
    w2: float,
    w2_err: float,
    w3: float,
    w3_err: float,
    w3_snr: float,
    bp_rp: float,
    phot_scatter_w3: float = 0.15,
) -> dict[str, Any]:
    """Evaluate mid-IR protoplanetary/debris disk excess from W1-W2 and W1-W3 Vega colors."""
    w1f, e1f = _to_float(w1), _to_float(w1_err)
    w2f, e2f = _to_float(w2), _to_float(w2_err)
    w3f, e3f, s3f = _to_float(w3), _to_float(w3_err), _to_float(w3_snr)
    col = _to_float(bp_rp)

    w1_m_w2 = w1f - w2f if (np.isfinite(w1f) and np.isfinite(w2f)) else float("nan")
    e_w1_m_w2 = w1_m_w2 - float(photospheric_w1_m_w2(col)) if np.isfinite(w1_m_w2) else float("nan")

    w1_m_w3 = w1f - w3f if (np.isfinite(w1f) and np.isfinite(w3f)) else float("nan")
    e_w1_m_w3 = w1_m_w3 - float(photospheric_w1_m_w3(col)) if np.isfinite(w1_m_w3) else float("nan")

    if np.isfinite(e_w1_m_w3) and np.isfinite(e1f) and np.isfinite(e3f):
        tot_var = e1f * e1f + e3f * e3f + phot_scatter_w3 * phot_scatter_w3
        sigma_w3 = float(e_w1_m_w3 / np.sqrt(tot_var)) if tot_var > 0.0 else float("nan")
    else:
        sigma_w3 = float("nan")

    has_w2 = bool(
        np.isfinite(w1_m_w2) and w1_m_w2 >= 0.35
        and np.isfinite(e_w1_m_w2) and e_w1_m_w2 >= 0.15
        and np.isfinite(e2f) and e2f <= 0.10
    )
    has_w3 = bool(
        np.isfinite(s3f) and s3f >= 3.0
        and np.isfinite(e_w1_m_w3) and e_w1_m_w3 >= 0.80
        and np.isfinite(sigma_w3) and sigma_w3 >= 3.0
    )

    return {
        "w1_m_w2": float(w1_m_w2),
        "e_w1_m_w2": float(e_w1_m_w2),
        "w1_m_w3": float(w1_m_w3),
        "e_w1_m_w3": float(e_w1_m_w3),
        "sigma_w3": float(sigma_w3),
        "has_w2_disk_excess": has_w2,
        "has_w3_disk_excess": has_w3,
        "has_ir_disk_excess": bool(has_w2 or has_w3),
    }


def classify_highlat_yso_phase1(rec: dict[str, Any]) -> dict[str, Any]:
    """Deterministically classify one high-latitude Gaia DR3 ML YSO candidate (Phase 1)."""
    has_ls = _to_bool(rec.get("has_ls", False))
    ls_type = str(rec.get("ls_type", "") or "").strip().upper()
    if ls_type in ("NAN", "NONE"):
        ls_type = ""

    plx_snr = _to_float(rec.get("parallax_over_error"))
    mg = _to_float(rec.get("m_g"))
    bp_rp = _to_float(rec.get("bp_rp"))
    bp_mag = _to_float(rec.get("phot_bp_mean_mag"))
    c_star = _to_float(rec.get("c_star"))
    delta_mg = _to_float(rec.get("delta_mg"))
    v_tan = _to_float(rec.get("v_tan_km_s"))

    ruwe = _to_float(rec.get("ruwe"))
    ipd_multi = _to_float(rec.get("ipd_frac_multi_peak"))
    nss = _to_int(rec.get("non_single_star"), default=0)
    in_qso = _to_bool(rec.get("in_qso_candidates", False))
    in_gal = _to_bool(rec.get("in_galaxy_candidates", False))

    n_gaia_nb_2p5 = _to_int(rec.get("n_gaia_nb_2p5"), default=0)
    n_ls_nb_2p5 = _to_int(rec.get("n_ls_nb_2p5"), default=0)

    ls_w3_snr = _to_float(rec.get("ls_w3_snr"))
    ls_flux_w3 = _to_float(rec.get("ls_flux_w3"))
    fracflux_w3 = _to_float(rec.get("fracflux_w3"))
    nb_max_w3_snr_6p5 = _to_float(rec.get("nb_max_w3_snr_6p5"))
    nb_w3_flux_ratio = _to_float(rec.get("nb_w3_flux_ratio"))
    nearest_ls_nb_sep = _to_float(rec.get("nearest_ls_nb_sep"))

    has_ir_disk = _to_bool(rec.get("has_ir_disk_excess", False))

    # Independent non-exclusive flags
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

    flag_ir_blend_or_galaxy = bool(
        has_ls
        and (
            (ls_type != "" and ls_type not in ("PSF", "DUP"))
            or (np.isfinite(nb_w3_flux_ratio) and nb_w3_flux_ratio >= 0.30)
            or (np.isfinite(fracflux_w3) and fracflux_w3 >= 0.50)
            or nb_w3_competitive
        )
    )

    flag_multiple_or_blend = bool(
        (np.isfinite(ruwe) and ruwe >= 1.4)
        or (np.isfinite(ipd_multi) and ipd_multi >= 5.0)
        or (nss > 0)
        or (n_gaia_nb_2p5 >= 1)
        or (n_ls_nb_2p5 >= 1)
    )

    flag_bp_faint_or_cstar = bool(
        (np.isfinite(bp_mag) and bp_mag > 20.0)
        or (np.isfinite(c_star) and abs(c_star) > 0.15)
    )

    flag_strongly_elevated_pms = bool(
        np.isfinite(plx_snr) and plx_snr >= 5.0 and np.isfinite(delta_mg) and delta_mg < -1.0
    )

    flag_on_old_ms = bool(
        np.isfinite(plx_snr) and plx_snr >= 5.0 and np.isfinite(delta_mg) and delta_mg >= -0.5
    )

    flag_non_pms_giant_or_hot = bool(
        in_qso
        or in_gal
        or (np.isfinite(plx_snr) and plx_snr >= 5.0 and np.isfinite(mg) and mg < 3.0)
        or (np.isfinite(bp_rp) and bp_rp < 1.0)
    )

    flag_high_vtan_old = bool(
        np.isfinite(plx_snr) and plx_snr >= 5.0 and np.isfinite(v_tan) and v_tan > 60.0
    )

    # Mutually exclusive bucket priority
    if flag_non_pms_giant_or_hot:
        bucket = BUCKET_NON_YSO_FIELD
        if in_qso:
            reason = "gaia_qso_candidate"
        elif in_gal:
            reason = "gaia_galaxy_candidate"
        elif np.isfinite(plx_snr) and plx_snr >= 5.0 and np.isfinite(mg) and mg < 3.0:
            reason = "giant_mg_lt_3"
        else:
            reason = "too_blue_bp_rp_lt_1p0"
    elif has_ir_disk and not flag_ir_blend_or_galaxy:
        bucket = BUCKET_DISK_YSO
        reason = "clean_ir_disk_excess_yso"
    elif has_ir_disk and flag_ir_blend_or_galaxy:
        bucket = BUCKET_BLEND_OR_INSUFF
        reason = "ir_excess_blended_with_neighbor_or_galaxy"
    elif flag_multiple_or_blend:
        bucket = BUCKET_MULTIPLE_NODISK
        reason = "astrometric_or_visual_multiple_no_disk"
    elif flag_high_vtan_old or flag_on_old_ms or (np.isfinite(plx_snr) and plx_snr >= 5.0 and np.isfinite(delta_mg) and delta_mg >= -1.0):
        bucket = BUCKET_NON_YSO_FIELD
        if flag_high_vtan_old:
            reason = "high_vtan_gt_60kms_no_disk"
        elif flag_on_old_ms:
            reason = "on_old_main_sequence_no_disk"
        else:
            reason = "mild_elevation_no_disk_dMG_ge_m1"
    elif flag_strongly_elevated_pms:
        bucket = BUCKET_ELEVATED_NODISK
        reason = "clean_single_elevated_pms_no_disk"
    else:
        bucket = BUCKET_BLEND_OR_INSUFF
        reason = "low_parallax_snr_no_disk"

    return {
        "flag_has_ir_disk": has_ir_disk,
        "flag_ir_blend_or_galaxy": flag_ir_blend_or_galaxy,
        "flag_multiple_or_blend": flag_multiple_or_blend,
        "flag_bp_faint_or_cstar": flag_bp_faint_or_cstar,
        "flag_strongly_elevated_pms": flag_strongly_elevated_pms,
        "flag_on_old_ms": flag_on_old_ms,
        "flag_non_pms_giant_or_hot": flag_non_pms_giant_or_hot,
        "flag_high_vtan_old": flag_high_vtan_old,
        "bucket": bucket,
        "primary_reason": reason,
    }


def measure_w3_centroid_from_array(
    w3_img: np.ndarray,
    pixscale: float = 2.75,
    search_rad_pix: float = 4.0,
) -> dict[str, float]:
    """Measure sub-pixel unWISE W3 (12 um) peak SNR and centroid offset from image center."""
    arr = np.asarray(w3_img, dtype=np.float64)
    empty = {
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
    if arr.ndim != 2 or arr.size == 0:
        return empty

    ny, nx = arr.shape
    cx0 = (nx - 1) / 2.0
    cy0 = (ny - 1) / 2.0
    yy, xx = np.mgrid[0:ny, 0:nx]
    rr = np.hypot(xx - cx0, yy - cy0)
    outer = arr[(rr >= 6.0) & np.isfinite(arr)]
    if outer.size == 0:
        return empty

    bg = float(np.nanmedian(outer))
    mad = float(1.4826 * np.nanmedian(np.abs(outer - bg)))
    im = arr - bg
    search_mask = (rr <= search_rad_pix) & np.isfinite(im)
    if not np.any(search_mask):
        return {**empty, "w3_bg": bg, "w3_mad": mad}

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
        xc, yc = float(px), float(py)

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


def is_diurnal_alias(period_d: float, tol: float = 0.03) -> bool:
    """True if period_d lies within relative tol of a diurnal/sidereal sampling alias."""
    p = _to_float(period_d)
    if not np.isfinite(p) or p <= 0.0:
        return False
    targets = (1.0, 0.5, 1.0 / 3.0, 0.25, 2.0, 0.99727)
    return any(abs(p - t0) / t0 <= tol for t0 in targets)


def phase_folded_r2_adj(
    t: Any,
    mag: Any,
    magerr: Any,
    period_d: float,
    n_bins: int = 40,
    err_floor: float = 0.015,
) -> float:
    """Weighted binned phase-folded adjusted variance reduction (R^2_adj)."""
    tt = np.asarray(t, dtype=np.float64)
    yy = np.asarray(mag, dtype=np.float64)
    ee = np.asarray(magerr, dtype=np.float64)
    good = np.isfinite(tt) & np.isfinite(yy) & np.isfinite(ee) & (ee > 0.0)
    tt, yy, ee = tt[good], yy[good], ee[good]
    n = len(yy)
    if n < 12 or not np.isfinite(period_d) or period_d <= 0.0:
        return float("nan")

    eff_e = np.hypot(ee, err_floor)
    w = 1.0 / (eff_e * eff_e)
    wmean = float(np.sum(w * yy) / np.sum(w))
    ss_tot = float(np.sum(w * (yy - wmean) ** 2))
    if ss_tot <= 0.0:
        return float("nan")

    nb = int(min(n_bins, max(12, n // 8)))
    phi = (tt / float(period_d)) % 1.0
    bidx = np.clip((phi * nb).astype(int), 0, nb - 1)

    ss_res = 0.0
    n_pop = 0
    for b in range(nb):
        mb = bidx == b
        cnt = int(np.sum(mb))
        if cnt == 0:
            continue
        n_pop += 1
        wb = w[mb]
        yb = yy[mb]
        bm = float(np.sum(wb * yb) / np.sum(wb))
        ss_res += float(np.sum(wb * (yb - bm) ** 2))

    dof_res = n - n_pop
    dof_tot = n - 1
    if dof_res <= 1 or dof_tot <= 1 or n_pop < 3:
        return float("nan")
    return float(1.0 - (ss_res / dof_res) / (ss_tot / dof_tot))


def analyze_ztf_lightcurve(
    mjd: Any,
    mag: Any,
    magerr: Any,
    err_floor: float = 0.015,
) -> dict[str, Any]:
    """Classify a single-band ZTF DR light curve into periodic EB/rotator, flat, flare, or irregular."""
    tt = np.asarray(mjd, dtype=np.float64)
    yy = np.asarray(mag, dtype=np.float64)
    ee = np.asarray(magerr, dtype=np.float64)
    good = np.isfinite(tt) & np.isfinite(yy) & np.isfinite(ee) & (ee > 0.0)
    tt, yy, ee = tt[good], yy[good], ee[good]
    n = int(len(yy))
    if n < 30:
        return {
            "ztf_n_ep": n,
            "ztf_baseline_yr": float((np.max(tt) - np.min(tt)) / DAYS_PER_JULIAN_YEAR) if n >= 2 else 0.0,
            "ztf_wmean_mag": float(np.median(yy)) if n > 0 else float("nan"),
            "ztf_chi2_red": float("nan"),
            "ztf_amp_p95_p05": float("nan"),
            "ztf_amp_p98_p02": float("nan"),
            "ztf_faint_tail_skew": float("nan"),
            "ztf_bright_tail_skew": float("nan"),
            "ztf_ls_period_d": float("nan"),
            "ztf_ls_fap": float("nan"),
            "ztf_ls_r2_adj": float("nan"),
            "ztf_bls_period_d": float("nan"),
            "ztf_bls_depth": float("nan"),
            "ztf_bls_snr": float("nan"),
            "ztf_bls_r2_adj": float("nan"),
            "ztf_best_period_d": float("nan"),
            "ztf_var_class": "INSUFFICIENT_ZTF",
        }

    baseline_yr = float((np.max(tt) - np.min(tt)) / DAYS_PER_JULIAN_YEAR)
    eff_e = np.hypot(ee, err_floor)
    w = 1.0 / (eff_e * eff_e)
    wmean = float(np.sum(w * yy) / np.sum(w))
    chi2_red = float(np.sum(((yy - wmean) / eff_e) ** 2) / (n - 1))
    p02, p05, p50, p95, p98 = np.percentile(yy, [2.0, 5.0, 50.0, 95.0, 98.0])
    amp_95_05 = float(p95 - p05)
    amp_98_02 = float(p98 - p02)
    faint_skew = float((p98 - p50) / max(p50 - p02, 1e-4))
    bright_skew = float((p50 - p02) / max(p98 - p50, 1e-4))

    # Robust bright-flare statistics (bright spikes = smaller magnitude)
    med = float(np.median(yy))
    mad = float(1.4826 * np.median(np.abs(yy - med)))
    flare_mask = (med - yy) > max(5.0 * mad, 0.50)
    n_bright_flares = int(np.sum(flare_mask))
    bright_jump = float(med - np.min(yy))

    # Run Lomb-Scargle on flare-clipped points when enough baseline epochs remain
    keep_ls = ~flare_mask
    if int(np.sum(keep_ls)) >= 30:
        tt_ls, yy_ls, ee_ls, eff_e_ls = tt[keep_ls], yy[keep_ls], ee[keep_ls], eff_e[keep_ls]
    else:
        tt_ls, yy_ls, ee_ls, eff_e_ls = tt, yy, ee, eff_e

    # Fast 1-harmonic Lomb-Scargle over [0.10, 100] days
    ls = LombScargle(tt_ls, yy_ls, dy=eff_e_ls, nterms=1)
    freqs, powers = ls.autopower(
        minimum_frequency=1.0 / 100.0,
        maximum_frequency=1.0 / 0.10,
        samples_per_peak=5,
    )
    i_best = int(np.argmax(powers))
    p_all = float(1.0 / freqs[i_best])
    pow_all = float(powers[i_best])
    r2_all = phase_folded_r2_adj(tt_ls, yy_ls, ee_ls, p_all, err_floor=err_floor)

    if is_diurnal_alias(p_all):
        periods = 1.0 / freqs
        alias_mask = np.zeros(len(periods), dtype=bool)
        for t0 in (1.0, 0.5, 1.0 / 3.0, 0.25, 2.0, 0.99727):
            alias_mask |= np.abs(periods - t0) / t0 <= 0.03
        non_alias = ~alias_mask
        if np.any(non_alias):
            na_idx = np.nonzero(non_alias)[0]
            i_na = int(na_idx[int(np.argmax(powers[na_idx]))])
            p_na = float(periods[i_na])
            r2_na = phase_folded_r2_adj(tt_ls, yy_ls, ee_ls, p_na, err_floor=err_floor)
            ls_p, ls_pow, ls_r2 = p_na, float(powers[i_na]), r2_na
        else:
            ls_p, ls_pow, ls_r2 = p_all, pow_all, r2_all
    else:
        ls_p, ls_pow, ls_r2 = p_all, pow_all, r2_all

    try:
        ls_fap = float(ls.false_alarm_probability(ls_pow, minimum_frequency=1.0 / 100.0, maximum_frequency=1.0 / 0.10, method="baluev"))
    except Exception:
        ls_fap = float("nan")

    # Optional BLS check for eclipsing binaries
    bls_p = float("nan")
    bls_depth = float("nan")
    bls_snr = float("nan")
    bls_r2 = float("nan")
    ls_r2_v = ls_r2 if np.isfinite(ls_r2) else -1.0
    if chi2_red >= 3.0 and (faint_skew >= 1.5 or ls_r2_v >= 0.25):
        try:
            # Invert magnitudes so eclipse dips (larger mag) become positive BLS transits!
            # Use a bounded uniform-frequency grid (~0.2-0.4s/star instead of 39M-point autoperiod)
            # plus local refinement around the best peak.
            f_min_b, f_max_b = 1.0 / 25.0, 1.0 / 0.20
            baseline_d = max(float(np.max(tt) - np.min(tt)), 10.0)
            df_b = max(1.0 / (3.0 * baseline_d), (f_max_b - f_min_b) / 35000.0)
            f_grid_b = np.arange(f_min_b, f_max_b, df_b)
            p_grid_b = 1.0 / f_grid_b
            bls = BoxLeastSquares(tt, -yy, dy=eff_e)
            b_res = bls.power(p_grid_b, [0.05, 0.10], objective="snr")
            ib = int(np.argmax(b_res.power))
            p0 = float(b_res.period[ib])
            # Local fine polish around p0
            f_fine = np.linspace(max(f_min_b, 1.0 / p0 - 2.0 * df_b), min(f_max_b, 1.0 / p0 + 2.0 * df_b), 41)
            b_fine = bls.power(1.0 / f_fine, [0.04, 0.08, 0.12], objective="snr")
            ibf = int(np.argmax(b_fine.power))
            bls_p = float(b_fine.period[ibf])
            bls_depth = float(b_fine.depth[ibf])
            bls_snr = float(b_fine.power[ibf])
            bls_r2 = phase_folded_r2_adj(tt, yy, ee, bls_p, err_floor=err_floor)
        except Exception:
            pass

    bls_r2_v = bls_r2 if np.isfinite(bls_r2) else -1.0
    if chi2_red < 3.0 and amp_95_05 < 0.08 and ls_r2_v < 0.25:
        vclass = "FLAT_CONSTANT"
        best_p = float("nan")
    elif (bls_r2_v >= 0.45 and faint_skew >= 1.8 and np.isfinite(bls_snr) and bls_snr >= 8.0) or (
        ls_r2_v >= 0.50 and amp_98_02 >= 0.25 and faint_skew >= 1.5
    ):
        vclass = "PERIODIC_EB"
        best_p = bls_p if (np.isfinite(bls_p) and bls_r2_v >= ls_r2_v) else ls_p
    elif np.isfinite(ls_fap) and ls_fap < 1e-4 and ls_r2_v >= 0.25 and (not is_diurnal_alias(ls_p)):
        vclass = "PERIODIC_ROTATOR"
        best_p = ls_p
    elif (chi2_red >= 3.0 and bright_skew >= 2.2 and ls_r2_v < 0.25) or (
        n_bright_flares >= 2 and bright_jump >= 0.75 and ls_r2_v < 0.25
    ):
        vclass = "FLARE_OR_BURSTER"
        best_p = float("nan")
    else:
        vclass = "STOCHASTIC_IRREGULAR"
        best_p = float("nan")

    return {
        "ztf_n_ep": n,
        "ztf_baseline_yr": baseline_yr,
        "ztf_wmean_mag": wmean,
        "ztf_chi2_red": chi2_red,
        "ztf_amp_p95_p05": amp_95_05,
        "ztf_amp_p98_p02": amp_98_02,
        "ztf_faint_tail_skew": faint_skew,
        "ztf_bright_tail_skew": bright_skew,
        "ztf_ls_period_d": ls_p,
        "ztf_ls_fap": ls_fap,
        "ztf_ls_r2_adj": ls_r2,
        "ztf_bls_period_d": bls_p,
        "ztf_bls_depth": bls_depth,
        "ztf_bls_snr": bls_snr,
        "ztf_bls_r2_adj": bls_r2,
        "ztf_best_period_d": best_p,
        "ztf_var_class": vclass,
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
        ve.append(float(1.0 / np.sqrt(wsum)))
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
    _, vm2, ve2 = _visit_weighted_stats(t, y2, e2, gap_days, min_exp_per_visit)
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
        return float(np.sum(((ya - wm) / ea) ** 2) / (len(ya) - 1)), float(np.max(ya) - np.min(ya))

    w1_chi2_red, w1_amp = _band_stats(vm1, ve1)
    w2_chi2_red, w2_amp = _band_stats(vm2, ve2)
    is_var = bool(n_vis >= 6 and np.isfinite(w1_chi2_red) and w1_chi2_red >= 3.0 and np.isfinite(w1_amp) and w1_amp >= 0.15)
    return {
        "neo_n_visits": int(n_vis),
        "neo_baseline_yr": baseline_yr,
        "neo_w1_chi2_red": w1_chi2_red,
        "neo_w1_amp_mag": w1_amp,
        "neo_w2_chi2_red": w2_chi2_red,
        "neo_w2_amp_mag": w2_amp,
        "is_neowise_variable": is_var,
    }


def classify_highlat_yso_final(rec: dict[str, Any]) -> dict[str, str]:
    """Final Phase 2 classification of high-latitude Gaia DR3 ML YSO candidates into 5 buckets."""
    p1_bucket = str(rec.get("bucket", "") or "")
    p1_reason = str(rec.get("primary_reason", "") or "")
    has_w2 = _to_bool(rec.get("has_w2_disk_excess", False))
    w3_img_snr = _to_float(rec.get("w3_img_snr"))
    w3_off = _to_float(rec.get("w3_offset_arcsec"))
    w3_off_sig = _to_float(rec.get("w3_offset_sigma"))
    z_cls = str(rec.get("ztf_var_class", "") or "").strip().upper()

    if p1_bucket == BUCKET_DISK_YSO:
        w3_centered_ok = (
            np.isfinite(w3_img_snr)
            and w3_img_snr >= 2.5
            and not (np.isfinite(w3_off) and np.isfinite(w3_off_sig) and w3_off > 2.0 and w3_off_sig > 4.0)
        )
        if has_w2 or w3_centered_ok:
            sub = "CLASS_II_HOT_DUST" if has_w2 else "WARM_W3_EXCESS_ONLY"
            return {
                "final_bucket": FINAL_DISK_YSO,
                "final_reason": "confirmed_hot_dust_w2" if has_w2 else "confirmed_centered_w3_excess",
                "sub_label": sub,
            }
        return {
            "final_bucket": FINAL_FLAT_OR_IR_FP,
            "final_reason": "offset_w3_or_dim_unwise_bg",
            "sub_label": "OFFSET_W3_UNSEEN_BG",
        }

    if p1_reason == "ir_excess_blended_with_neighbor_or_galaxy":
        return {
            "final_bucket": FINAL_FLAT_OR_IR_FP,
            "final_reason": "ir_excess_blended_with_neighbor_or_galaxy",
            "sub_label": "BLENDED_IR_EXCESS",
        }

    if z_cls in ("PERIODIC_EB", "PERIODIC_ROTATOR"):
        return {
            "final_bucket": FINAL_PERIODIC_EB_ROT,
            "final_reason": z_cls.lower(),
            "sub_label": z_cls,
        }

    if z_cls == "FLAT_CONSTANT":
        return {
            "final_bucket": FINAL_FLAT_OR_IR_FP,
            "final_reason": "ztf_flat_constant_no_disk",
            "sub_label": "ZTF_FLAT_CONSTANT",
        }

    if p1_bucket in (BUCKET_MULTIPLE_NODISK, BUCKET_NON_YSO_FIELD) or p1_reason == "low_parallax_snr_no_disk":
        return {
            "final_bucket": FINAL_MULT_OR_FIELD,
            "final_reason": p1_reason,
            "sub_label": p1_bucket,
        }

    if z_cls in ("STOCHASTIC_IRREGULAR", "FLARE_OR_BURSTER"):
        sub = "IRREGULAR_OR_FLARE_ELEVATED_NODISK"
    else:
        sub = "INSUFFICIENT_OR_SATURATED_ZTF"
    return {
        "final_bucket": FINAL_ELEV_IRREG_UNVET,
        "final_reason": z_cls.lower() if z_cls else "no_ztf_data",
        "sub_label": sub,
    }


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


def classify_yso_v1_1_evidence(rec: dict[str, Any]) -> dict[str, Any]:
    """Compute v1.1 transparent IR-excess support, W3 association tier, v_tan, and kinematic status."""
    has_w2 = _to_bool(rec.get("has_w2_disk_excess", False))
    has_w3 = _to_bool(rec.get("has_w3_excess", False))
    if not has_w3:
        w3_snr_cat = _to_float(rec.get("w3_img_snr"))
        has_w3 = bool(np.isfinite(w3_snr_cat) and w3_snr_cat >= 2.5 and _to_float(rec.get("sigma_w3")) >= 3.0)
    if has_w2 and has_w3:
        ir_sup = "DUAL_W2_AND_W3"
    elif has_w2:
        ir_sup = "W2_ONLY"
    elif has_w3:
        ir_sup = "W3_ONLY"
    else:
        ir_sup = "NONE"

    final_b = str(rec.get("final_bucket", "") or "")
    w3_snr = _to_float(rec.get("w3_img_snr"))
    w3_off = _to_float(rec.get("w3_offset_arcsec"))
    if final_b == FINAL_DISK_YSO:
        if np.isfinite(w3_snr) and w3_snr >= 5.0 and np.isfinite(w3_off) and w3_off <= 1.25:
            w3_tier = "TIER_A_STRICT"
        else:
            w3_tier = "TIER_B_TENTATIVE_W3"
    else:
        w3_tier = "REJECTED_OR_DISKFREE"

    v_tan = _to_float(rec.get("v_tan_km_s"))
    if not np.isfinite(v_tan):
        v_tan = float(tangential_velocity_km_s(_to_float(rec.get("parallax")), _to_float(rec.get("pmra")), _to_float(rec.get("pmdec"))))
    if np.isfinite(v_tan) and v_tan >= 50.0:
        kin_status = "HIGH_VTAN_NEEDS_LI_HALPHA_KINEMATIC_CHECK"
    else:
        kin_status = "LOW_VTAN_NEEDS_LI_HALPHA_SPEC_AGE"

    return {
        "ir_excess_support": ir_sup,
        "w3_association_tier": w3_tier,
        "v_tan_kms": round(v_tan, 2) if np.isfinite(v_tan) else float("nan"),
        "youth_kinematic_status": kin_status,
    }
