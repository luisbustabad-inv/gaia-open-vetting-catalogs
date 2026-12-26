"""Pure, deterministic mathematical core and 5-bucket classifier for Color #6:
Independent Multi-Survey Vetting of Nearby (d <= 500 pc, dec > -28 deg, G >= 13.0,
parallax/err >= 5) Gaia DR3 Machine-Learning Cataclysmic Variable (CV) Candidates (N = 437).

How to adapt this module for another CV or blue-variable sample:
- Adjust `_MS_BP_RP_KNOTS` / `_MS_MG_KNOTS` if defining a different Main-Sequence ridge.
- Tune dwarf-nova outburst thresholds in `analyze_cv_ztf_lightcurve()` (`bright_thr`,
  `outburst_amp_mag >= 1.20`, `n_outburst_nights >= 2`) for other cadences or depths.
- Tune `in_cv_valley` (`delta_mg >= 0.80`) in `classify_cv_candidate()` for stricter/looser
  H-R valley selection. Note: `in_qso_candidates` is NEVER used to reject nearby blue CVs!

All functions are scalar/vectorized-safe and unit-tested in
c006_gaia_cv_vetting/tests/test_cv_vetting_math.py.
"""

from __future__ import annotations

from typing import Any

import numpy as np
from astropy.timeseries import BoxLeastSquares, LombScargle

# --- Photometric zero-points and AB-to-Vega offsets (Jarrett et al. 2011; Legacy Survey DR9/DR10) ---
NANOMAGGY_ZP_AB: float = 22.5
AB_TO_VEGA: dict[str, float] = {
    "w1": 2.699,
    "w2": 3.339,
    "w3": 5.174,
    "w4": 6.620,
}
LN10: float = float(np.log(10.0))

# --- Astrometric reference epochs and kinematic constants ---
GAIA_DR3_EPOCH_MJD: float = 57388.5  # J2016.0
J2000_EPOCH_MJD: float = 51544.5     # J2000.0
ZTF_REF_EPOCH_MJD: float = 58849.0   # J2020.0
DAYS_PER_JULIAN_YEAR: float = 365.25
VTAN_CONST: float = 4.74047          # km/s per (mas/yr / mas)

# --- Smooth piecewise-linear Gaia DR3 single-star Main-Sequence ridge (BP-RP in [0.0, 4.5]) ---
_MS_BP_RP_KNOTS = np.array(
    [0.0, 0.3, 0.5, 0.8, 1.1, 1.3, 1.5, 1.8, 2.0, 2.2, 2.5, 2.8, 3.1, 3.5, 4.0, 4.5],
    dtype=np.float64,
)
_MS_MG_KNOTS = np.array(
    [1.20, 2.00, 2.70, 4.50, 5.75, 6.25, 6.80, 7.70, 8.35, 9.05, 9.95, 10.85, 11.75, 12.95, 14.40, 15.70],
    dtype=np.float64,
)

# --- Final 5 mutually exclusive vetting buckets ---
FINAL_CONFIRMED_CV = "CONFIRMED_CV_ERUPTIVE_OR_STATE_CHANGER"
FINAL_CANDIDATE_VALLEY = "CANDIDATE_CV_VALLEY_VARIABLE"
FINAL_NON_CV_MS = "NON_CV_MS_EB_ROTATOR_OR_FLARE"
FINAL_FP_FLAT_OR_EXT = "FALSE_POSITIVE_FLAT_BLENDED_OR_EXTENDED"
FINAL_INSUFF_ZTF = "INSUFFICIENT_ZTF_DATA"

ALL_FINAL_BUCKETS = [
    FINAL_CONFIRMED_CV,
    FINAL_CANDIDATE_VALLEY,
    FINAL_NON_CV_MS,
    FINAL_FP_FLAT_OR_EXT,
    FINAL_INSUFF_ZTF,
]

# --- Diurnal and sidereal sampling alias targets (days) ---
_ALIAS_TARGETS_D = (1.0, 0.5, 1.0 / 3.0, 0.25, 2.0, 0.99727)


def _match_scalar_or_array(res: np.ndarray, was_scalar: bool) -> Any:
    """Return a plain Python float when all inputs were scalars, else the NumPy array."""
    return float(res.item()) if was_scalar else res


def _to_float(val: Any) -> float:
    """Safely coerce a dict value to float, returning NaN on None or parse failure."""
    if val is None:
        return float("nan")
    try:
        return float(val)
    except (TypeError, ValueError):
        return float("nan")


def _to_int(val: Any, default: int = 0) -> int:
    """Safely coerce a dict value to rounded int, returning default when non-finite."""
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
    """Compute exact spherical angular separation (Haversine formula) in arcseconds."""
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
    """Propagate ICRS coordinates linearly using proper motion (non-finite PM treated as 0)."""
    ra_a, dec_a, pmra_a, pmdec_a, t0, t1 = np.broadcast_arrays(
        np.asarray(ra, dtype=np.float64),
        np.asarray(dec, dtype=np.float64),
        np.asarray(pmra_mas_yr, dtype=np.float64),
        np.asarray(pmdec_mas_yr, dtype=np.float64),
        np.asarray(mjd_from, dtype=np.float64),
        np.asarray(mjd_to, dtype=np.float64),
    )
    was_scalar = all(np.ndim(x) == 0 for x in (ra, dec, pmra_mas_yr, pmdec_mas_yr, mjd_from, mjd_to))

    pmra_c = np.where(np.isfinite(pmra_a), pmra_a, 0.0)
    pmdec_c = np.where(np.isfinite(pmdec_a), pmdec_a, 0.0)
    dt_yr = (t1 - t0) / DAYS_PER_JULIAN_YEAR
    cos_dec = np.maximum(np.cos(np.radians(dec_a)), 1e-6)
    ra_out = (ra_a + (pmra_c * dt_yr) / (3_600_000.0 * cos_dec)) % 360.0
    dec_out = np.clip(dec_a + (pmdec_c * dt_yr) / 3_600_000.0, -90.0, 90.0)
    return _match_scalar_or_array(ra_out, was_scalar), _match_scalar_or_array(dec_out, was_scalar)


def gaia_abs_mag_g(g_mag: Any, parallax_mas: Any) -> Any:
    """Compute Gaia absolute G magnitude M_G = G + 5 * log10(parallax_mas) - 10."""
    g_b, p_b = np.broadcast_arrays(
        np.asarray(g_mag, dtype=np.float64),
        np.asarray(parallax_mas, dtype=np.float64),
    )
    was_scalar = np.ndim(g_mag) == 0 and np.ndim(parallax_mas) == 0
    valid = np.isfinite(g_b) & np.isfinite(p_b) & (p_b > 0.0)
    out = np.full(g_b.shape, np.nan, dtype=np.float64)
    if np.any(valid):
        out[valid] = g_b[valid] + 5.0 * np.log10(p_b[valid]) - 10.0
    return _match_scalar_or_array(out, was_scalar)


def tangential_velocity_km_s(parallax_mas: Any, pmra_mas_yr: Any, pmdec_mas_yr: Any) -> Any:
    """Compute tangential velocity v_tan = 4.74047 * hypot(pmra, pmdec) / parallax_mas (km/s)."""
    p_b, mr_b, md_b = np.broadcast_arrays(
        np.asarray(parallax_mas, dtype=np.float64),
        np.asarray(pmra_mas_yr, dtype=np.float64),
        np.asarray(pmdec_mas_yr, dtype=np.float64),
    )
    was_scalar = all(np.ndim(x) == 0 for x in (parallax_mas, pmra_mas_yr, pmdec_mas_yr))
    valid = np.isfinite(p_b) & (p_b > 0.0) & np.isfinite(mr_b) & np.isfinite(md_b)
    out = np.full(p_b.shape, np.nan, dtype=np.float64)
    if np.any(valid):
        out[valid] = VTAN_CONST * np.hypot(mr_b[valid], md_b[valid]) / p_b[valid]
    return _match_scalar_or_array(out, was_scalar)


def riello_c_star(bp_rp: Any, bp_rp_excess_factor: Any) -> Any:
    """Compute corrected BP/RP flux excess factor C* (Riello et al. 2021, A&A 649, A3)."""
    x_b, e_b = np.broadcast_arrays(
        np.asarray(bp_rp, dtype=np.float64),
        np.asarray(bp_rp_excess_factor, dtype=np.float64),
    )
    was_scalar = np.ndim(bp_rp) == 0 and np.ndim(bp_rp_excess_factor) == 0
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


def ms_mg_locus(bp_rp: Any) -> Any:
    """Piecewise-linear Gaia DR3 single-star Main-Sequence M_G ridge across AFGKM dwarfs.

    Defined for BP-RP in [-0.3, 5.0] (linearly extrapolated gently outside [0.0, 4.5]).
    Returns NaN outside [-0.3, 5.0] or for non-finite inputs.
    """
    x_arr = np.asarray(bp_rp, dtype=np.float64)
    was_scalar = np.ndim(bp_rp) == 0
    out = np.full(x_arr.shape, np.nan, dtype=np.float64)

    valid = np.isfinite(x_arr) & (x_arr >= -0.3) & (x_arr <= 5.0)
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


def delta_mg_from_ms(m_g: Any, bp_rp: Any) -> Any:
    """Compute M_G - M_G_MS(BP-RP); positive values lie BELOW the Main Sequence (CV / WD valley)."""
    return m_g - ms_mg_locus(bp_rp)


def compute_uv_excess(
    nuv_mag: Any,
    fuv_mag: Any,
    g_mag: Any,
    bp_rp: Any,
) -> dict[str, Any]:
    """Compute GALEX UV-optical colors and flag blue accretion/white-dwarf UV excess.

    Flags `has_uv_excess = True` when `NUV - G < 2.5 + 3.5 * clip(BP-RP - 0.3, 0, 2.5)`
    or `FUV - NUV < 1.5`, clearly separating hot CV disks/WDs from cool MS stars.
    """
    nuv = _to_float(nuv_mag)
    fuv = _to_float(fuv_mag)
    g = _to_float(g_mag)
    col = _to_float(bp_rp)

    nuv_m_g = nuv - g if (np.isfinite(nuv) and np.isfinite(g)) else float("nan")
    fuv_m_nuv = fuv - nuv if (np.isfinite(fuv) and np.isfinite(nuv)) else float("nan")

    has_nuv_ex = False
    if np.isfinite(nuv_m_g) and np.isfinite(col):
        thresh = 2.5 + 3.5 * float(np.clip(col - 0.3, 0.0, 2.5))
        has_nuv_ex = bool(nuv_m_g < thresh)
    has_fuv_ex = bool(np.isfinite(fuv_m_nuv) and fuv_m_nuv < 1.5)

    return {
        "nuv_m_g": float(nuv_m_g),
        "fuv_m_nuv": float(fuv_m_nuv),
        "has_uv_excess": bool(has_nuv_ex or has_fuv_ex),
    }


def is_diurnal_alias(period_d: float, tol: float = 0.03) -> bool:
    """Return True if period_d lies within relative tol of a diurnal/sidereal sampling alias."""
    p = _to_float(period_d)
    if not np.isfinite(p) or p <= 0.0:
        return False
    return any(abs(p - t0) / t0 <= tol for t0 in _ALIAS_TARGETS_D)


def phase_folded_r2_adj(
    t: Any,
    mag: Any,
    magerr: Any,
    period_d: float,
    n_bins: int = 40,
    err_floor: float = 0.015,
) -> float:
    """Compute weighted binned phase-folded adjusted variance reduction (R^2_adj)."""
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
        if not np.any(mb):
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


def _cluster_outbursts(t_out: np.ndarray, gap_days: float = 15.0) -> tuple[int, float]:
    """Cluster bright outburst timestamps separated by <= gap_days into (n_events, max_duration_d)."""
    if len(t_out) == 0:
        return 0, 0.0
    ts = np.sort(t_out)
    breaks = np.nonzero(np.diff(ts) > gap_days)[0] + 1
    clusters = np.split(ts, breaks)
    n_events = int(len(clusters))
    max_dur = float(max(c[-1] - c[0] for c in clusters))
    return n_events, max_dur


def analyze_cv_ztf_lightcurve(
    mjd: Any,
    mag: Any,
    magerr: Any,
    err_floor: float = 0.015,
) -> dict[str, Any]:
    """Analyze a single-band unclipped ZTF DR light curve for CV outbursts, state changes, and periods.

    IMPORTANT: Bright points (small magnitudes) are NEVER removed from variability or outburst
    statistics because they represent the primary dwarf-nova outburst signal. Outburst epochs are
    masked strictly during Lomb-Scargle / BLS period searching so eruptions do not hijack periods.
    """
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
            "ztf_iqr_mag": float("nan"),
            "ztf_amp_p95_p05": float("nan"),
            "ztf_amp_p98_p02": float("nan"),
            "ztf_faint_tail_skew": float("nan"),
            "ztf_bright_tail_skew": float("nan"),
            "ztf_q_med_mag": float("nan"),
            "ztf_q_mad_mag": float("nan"),
            "ztf_outburst_amp_mag": float("nan"),
            "ztf_max_bright_jump": float("nan"),
            "ztf_n_outburst_ep": 0,
            "ztf_n_outburst_nights": 0,
            "ztf_n_outburst_events": 0,
            "ztf_max_outburst_dur_d": 0.0,
            "ztf_has_dn_outburst": False,
            "ztf_has_state_change": False,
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

    # --- Basic weighted statistics on FULL unclipped light curve ---
    baseline_yr = float((np.max(tt) - np.min(tt)) / DAYS_PER_JULIAN_YEAR)
    eff_e = np.hypot(ee, err_floor)
    w = 1.0 / (eff_e * eff_e)
    wmean = float(np.sum(w * yy) / np.sum(w))
    chi2_red = float(np.sum(((yy - wmean) / eff_e) ** 2) / (n - 1))
    p01, p02, p05, p25, p50, p75, p95, p98 = np.percentile(
        yy, [1.0, 2.0, 5.0, 25.0, 50.0, 75.0, 95.0, 98.0]
    )
    iqr = float(p75 - p25)
    amp_95_05 = float(p95 - p05)
    amp_98_02 = float(p98 - p02)
    faint_skew = float((p98 - p50) / max(p50 - p02, 1e-4))
    bright_skew = float((p50 - p02) / max(p98 - p50, 1e-4))

    # --- Multi-night dwarf-nova outburst detector vs. brief 1-hour stellar flares ---
    q_med = float(p50)
    q_mad = float(1.4826 * np.median(np.abs(yy - q_med)))
    bright_thr = max(0.80, 5.0 * q_mad)
    outburst_mask = (q_med - yy) >= bright_thr
    n_out_ep = int(np.sum(outburst_mask))
    out_amp = float(q_med - p01)
    max_bjump = float(q_med - float(np.min(yy)))
    if n_out_ep > 0:
        t_out = tt[outburst_mask]
        n_out_nights = int(len(set(np.floor(t_out).astype(np.int64).tolist())))
        n_out_events, max_out_dur = _cluster_outbursts(t_out, gap_days=15.0)
    else:
        n_out_nights = 0
        n_out_events = 0
        max_out_dur = 0.0

    has_dn_outburst = bool(
        (out_amp >= 1.20 and n_out_ep >= 3 and (n_out_nights >= 2 or max_out_dur >= 0.50))
        or (amp_98_02 >= 1.50 and n_out_ep >= 5 and n_out_nights >= 3)
    )
    has_state_change = bool(chi2_red >= 15.0 and (amp_95_05 >= 0.75 or iqr >= 0.45))

    # --- Mask outburst epochs during periodicity search so bursts do not hijack LS/BLS ---
    keep_p = ~outburst_mask
    if int(np.sum(keep_p)) >= 30:
        tt_p, yy_p, ee_p, eff_e_p = tt[keep_p], yy[keep_p], ee[keep_p], eff_e[keep_p]
    else:
        tt_p, yy_p, ee_p, eff_e_p = tt, yy, ee, eff_e

    # 1-harmonic Lomb-Scargle down to 0.04 d (58 min) to catch ultra-short-period CVs
    f_min_ls, f_max_ls = 1.0 / 50.0, 1.0 / 0.04
    ls = LombScargle(tt_p, yy_p, dy=eff_e_p, nterms=1)
    freqs, powers = ls.autopower(
        minimum_frequency=f_min_ls,
        maximum_frequency=f_max_ls,
        samples_per_peak=5,
    )
    i_best = int(np.argmax(powers))
    p_all = float(1.0 / freqs[i_best])
    pow_all = float(powers[i_best])
    r2_all = phase_folded_r2_adj(tt_p, yy_p, ee_p, p_all, err_floor=err_floor)

    if is_diurnal_alias(p_all):
        periods = 1.0 / freqs
        alias_mask = np.zeros(len(periods), dtype=bool)
        for t0 in _ALIAS_TARGETS_D:
            alias_mask |= np.abs(periods - t0) / t0 <= 0.03
        non_alias = ~alias_mask
        if np.any(non_alias):
            na_idx = np.nonzero(non_alias)[0]
            i_na = int(na_idx[int(np.argmax(powers[na_idx]))])
            p_na = float(periods[i_na])
            r2_na = phase_folded_r2_adj(tt_p, yy_p, ee_p, p_na, err_floor=err_floor)
            ls_p, ls_pow, ls_r2 = p_na, float(powers[i_na]), r2_na
        else:
            ls_p, ls_pow, ls_r2 = p_all, pow_all, r2_all
    else:
        ls_p, ls_pow, ls_r2 = p_all, pow_all, r2_all

    try:
        ls_fap = float(
            ls.false_alarm_probability(
                ls_pow, minimum_frequency=f_min_ls, maximum_frequency=f_max_ls, method="baluev"
            )
        )
    except Exception:
        ls_fap = float("nan")

    # Bounded uniform-frequency BLS search for eclipsing CVs & MS EBs (P in [0.05, 15.0] d)
    bls_p = float("nan")
    bls_depth = float("nan")
    bls_snr = float("nan")
    bls_r2 = float("nan")
    ls_r2_v = ls_r2 if np.isfinite(ls_r2) else -1.0
    if chi2_red >= 3.0 and (faint_skew >= 1.4 or ls_r2_v >= 0.25 or has_dn_outburst):
        try:
            f_min_b, f_max_b = 1.0 / 15.0, 1.0 / 0.05
            baseline_d = max(float(np.max(tt_p) - np.min(tt_p)), 10.0)
            df_b = max(1.0 / (3.0 * baseline_d), (f_max_b - f_min_b) / 40000.0)
            f_grid_b = np.arange(f_min_b, f_max_b, df_b)
            p_grid_b = 1.0 / f_grid_b
            # Invert magnitudes so eclipse dips (larger mag) become positive BLS transits.
            # Astropy BLS requires durations in DAYS strictly smaller than min(period) = 0.05 d.
            bls = BoxLeastSquares(tt_p, -yy_p, dy=eff_e_p)
            b_res = bls.power(p_grid_b, [0.005, 0.012, 0.025, 0.040], objective="snr")
            ib = int(np.argmax(b_res.power))
            p0 = float(b_res.period[ib])
            f_fine = np.linspace(max(f_min_b, 1.0 / p0 - 2.0 * df_b), min(f_max_b, 1.0 / p0 + 2.0 * df_b), 41)
            d_max = min(0.045, 0.25 * float(np.min(1.0 / f_fine)))
            d_fine = [d for d in (0.004, 0.008, 0.015, 0.030, 0.045) if d < d_max]
            if not d_fine:
                d_fine = [0.004]
            b_fine = bls.power(1.0 / f_fine, d_fine, objective="snr")
            ibf = int(np.argmax(b_fine.power))
            bls_p = float(b_fine.period[ibf])
            bls_depth = float(b_fine.depth[ibf])
            bls_snr = float(b_fine.power[ibf])
            bls_r2 = phase_folded_r2_adj(tt_p, yy_p, ee_p, bls_p, err_floor=err_floor)
        except Exception:
            pass

    bls_r2_v = bls_r2 if np.isfinite(bls_r2) else -1.0

    # --- Assign mutually exclusive ZTF light-curve class ---
    if has_dn_outburst:
        vclass = "DWARF_NOVA_OUTBURST"
        best_p = (
            bls_p
            if (np.isfinite(bls_p) and bls_r2_v >= 0.45 and np.isfinite(bls_snr) and bls_snr >= 8.0)
            else (ls_p if (np.isfinite(ls_fap) and ls_fap < 1e-4 and ls_r2_v >= 0.30 and not is_diurnal_alias(ls_p)) else float("nan"))
        )
    elif (bls_r2_v >= 0.55 and faint_skew >= 1.8 and np.isfinite(bls_snr) and bls_snr >= 8.0) or (
        ls_r2_v >= 0.55 and faint_skew >= 1.8 and amp_98_02 >= 0.25 and not is_diurnal_alias(ls_p)
    ):
        # Check ultra-coherent deep eclipsers before state-changers so eclipsing CVs keep their period
        vclass = "PERIODIC_EB"
        best_p = bls_p if (np.isfinite(bls_p) and bls_r2_v >= ls_r2_v) else ls_p
    elif has_state_change:
        vclass = "STATE_CHANGER_HIGH_AMP"
        best_p = ls_p if (np.isfinite(ls_fap) and ls_fap < 1e-4 and ls_r2_v >= 0.35 and not is_diurnal_alias(ls_p)) else float("nan")
    elif chi2_red < 3.0 and amp_95_05 < 0.10 and ls_r2_v < 0.25 and bls_r2_v < 0.35:
        vclass = "FLAT_CONSTANT"
        best_p = float("nan")
    elif (bls_r2_v >= 0.45 and faint_skew >= 1.6 and np.isfinite(bls_snr) and bls_snr >= 8.0) or (
        ls_r2_v >= 0.50 and amp_98_02 >= 0.25 and faint_skew >= 1.5
    ):
        vclass = "PERIODIC_EB"
        best_p = bls_p if (np.isfinite(bls_p) and bls_r2_v >= ls_r2_v) else ls_p
    elif np.isfinite(ls_fap) and ls_fap < 1e-4 and ls_r2_v >= 0.25 and (not is_diurnal_alias(ls_p)):
        vclass = "PERIODIC_ROTATOR"
        best_p = ls_p
    elif n_out_ep >= 1 and max_bjump >= 0.75 and n_out_nights <= 1 and max_out_dur < 0.50 and ls_r2_v < 0.25:
        vclass = "BRIEF_FLARE_ONLY"
        best_p = float("nan")
    else:
        vclass = "FLICKERING_OR_IRREGULAR"
        best_p = float("nan")

    return {
        "ztf_n_ep": n,
        "ztf_baseline_yr": baseline_yr,
        "ztf_wmean_mag": wmean,
        "ztf_chi2_red": chi2_red,
        "ztf_iqr_mag": iqr,
        "ztf_amp_p95_p05": amp_95_05,
        "ztf_amp_p98_p02": amp_98_02,
        "ztf_faint_tail_skew": faint_skew,
        "ztf_bright_tail_skew": bright_skew,
        "ztf_q_med_mag": q_med,
        "ztf_q_mad_mag": q_mad,
        "ztf_outburst_amp_mag": out_amp,
        "ztf_max_bright_jump": max_bjump,
        "ztf_n_outburst_ep": n_out_ep,
        "ztf_n_outburst_nights": n_out_nights,
        "ztf_n_outburst_events": n_out_events,
        "ztf_max_outburst_dur_d": max_out_dur,
        "ztf_has_dn_outburst": has_dn_outburst,
        "ztf_has_state_change": has_state_change,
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


def classify_cv_candidate(rec: dict[str, Any]) -> dict[str, Any]:
    """Deterministically classify one nearby Gaia DR3 ML CV candidate into 5 final buckets.

    CRITICAL: Gaia's `in_qso_candidates` flag is intentionally NOT used as an extragalactic
    rejection cut because nearby blue accretion disks mimic QSO colors in BP/RP. It is stored
    only as an informational diagnostic (`flag_gaia_qso_blue_mimic`).
    """
    m_g = _to_float(rec.get("m_g"))
    bp_rp = _to_float(rec.get("bp_rp"))
    delta_mg = _to_float(rec.get("delta_mg"))
    pmra = _to_float(rec.get("pmra"))
    pmdec = _to_float(rec.get("pmdec"))
    pm_tot = float(np.hypot(pmra, pmdec)) if (np.isfinite(pmra) and np.isfinite(pmdec)) else float("nan")
    ruwe = _to_float(rec.get("ruwe"))
    ipd_multi = _to_float(rec.get("ipd_frac_multi_peak"))
    sp_ipd = _to_float(rec.get("spearman_corr_ipd_g_fov"))
    sp_ampl = _to_float(rec.get("scan_angle_model_ampl_sig_g_fov"))
    n_nb2 = _to_int(rec.get("n_gaia_nb_2p5"), default=0)

    ls_type = str(rec.get("ls_type", "") or "").strip().upper()
    if ls_type in ("NAN", "NONE"):
        ls_type = ""
    in_qso = _to_bool(rec.get("in_qso_candidates", False))
    has_uv_ex = _to_bool(rec.get("has_uv_excess", False))

    z_n = _to_int(rec.get("ztf_n_ep"), default=0)
    z_cls = str(rec.get("ztf_var_class", "") or "").strip().upper()
    z_p = _to_float(rec.get("ztf_best_period_d"))

    in_cv_valley = bool(
        (np.isfinite(delta_mg) and delta_mg >= 0.80)
        or (np.isfinite(m_g) and m_g >= 8.5 and np.isfinite(bp_rp) and bp_rp < 0.80)
    )
    flag_crowded_or_scan = bool(
        (n_nb2 >= 1)
        or (np.isfinite(ruwe) and ruwe >= 1.4)
        or (np.isfinite(ipd_multi) and ipd_multi >= 10.0)
        or (np.isfinite(sp_ipd) and abs(sp_ipd) >= 0.5)
        or (np.isfinite(sp_ampl) and sp_ampl >= 5.0)
    )
    flag_extended_low_pm = bool(
        ls_type != ""
        and ls_type not in ("PSF", "DUP")
        and (not np.isfinite(pm_tot) or pm_tot < 5.0)
        and z_cls != "DWARF_NOVA_OUTBURST"
    )
    flag_qso_mimic = bool(in_qso)

    # --- Mutually exclusive 5-bucket assignment ---
    if z_n < 30 or z_cls in ("INSUFFICIENT_ZTF", "NO_ZTF", ""):
        bucket = FINAL_INSUFF_ZTF
        sub_label = "UNVETTED_IN_CV_VALLEY" if in_cv_valley else "UNVETTED_ON_MS"
        reason = "insufficient_ztf_epochs_lt_30"
    elif z_cls == "DWARF_NOVA_OUTBURST":
        bucket = FINAL_CONFIRMED_CV
        sub_label = "DWARF_NOVA_OUTBURST"
        reason = "multi_night_ztf_dwarf_nova_outburst"
    elif z_cls == "STATE_CHANGER_HIGH_AMP" and (in_cv_valley or has_uv_ex or (np.isfinite(bp_rp) and bp_rp < 1.2)):
        bucket = FINAL_CONFIRMED_CV
        sub_label = "STATE_CHANGER_NL_OR_POLAR"
        reason = "high_amp_state_change_blue_or_valley"
    elif z_cls == "PERIODIC_EB" and np.isfinite(z_p) and z_p < 0.50 and in_cv_valley:
        bucket = FINAL_CONFIRMED_CV
        sub_label = "SHORT_PERIOD_ECLIPSING_CV"
        reason = "short_period_eclipser_in_cv_valley"
    elif flag_extended_low_pm:
        bucket = FINAL_FP_FLAT_OR_EXT
        sub_label = "EXTENDED_GALAXY_LOW_PM"
        reason = f"ls_extended_{ls_type}_low_pm"
    elif z_cls == "FLAT_CONSTANT":
        bucket = FINAL_FP_FLAT_OR_EXT
        if flag_crowded_or_scan:
            sub_label = "FLAT_ZTF_WITH_NEIGHBOR_OR_SCAN_FLAG"
            reason = "flat_ztf_with_blend_or_scan_flag"
        else:
            sub_label = "FLAT_ZTF_NO_SIGNAL"
            reason = "flat_ztf_no_signal"
    elif in_cv_valley:
        bucket = FINAL_CANDIDATE_VALLEY
        if z_cls in ("PERIODIC_ROTATOR", "PERIODIC_EB") and np.isfinite(z_p) and z_p < 0.50:
            sub_label = "VALLEY_SHORT_PERIOD_CV"
            reason = "cv_valley_short_period_variable"
        else:
            sub_label = "VALLEY_FLICKERING_OR_QUIESCENT_CV"
            reason = f"cv_valley_{z_cls.lower()}"
    else:
        bucket = FINAL_NON_CV_MS
        if z_cls == "PERIODIC_EB":
            sub_label = "MS_ECLIPSING_BINARY"
        elif z_cls == "PERIODIC_ROTATOR":
            sub_label = "MS_PERIODIC_ROTATOR"
        else:
            sub_label = "MS_FLARE_OR_IRREGULAR_STAR"
        reason = f"on_or_above_ms_{z_cls.lower()}"

    return {
        "in_cv_valley": in_cv_valley,
        "flag_gaia_qso_blue_mimic": flag_qso_mimic,
        "flag_crowded_or_scan": flag_crowded_or_scan,
        "flag_extended_low_pm": flag_extended_low_pm,
        "final_bucket": bucket,
        "sub_label": sub_label,
        "final_reason": reason,
    }


def classify_cv_v1_1_audit_tags(rec: dict[str, Any]) -> dict[str, str]:
    """Assign v1.1 transparent entry-route and VSX-label-conflict audit tags."""
    fb = str(rec.get("final_bucket", "") or "")
    sl = str(rec.get("sub_label", "") or "")
    in_rk = _to_bool(rec.get("in_rkcat", False))
    vsx_grp = str(rec.get("vsx_cv_group", "") or "").strip()
    vsx_type = str(rec.get("vsx_type", "") or "").strip()
    z_n = _to_int(rec.get("ztf_n_ep"), default=0)

    if fb == FINAL_CONFIRMED_CV:
        if sl == "DWARF_NOVA_OUTBURST":
            route = "PHOTOMETRIC_OUTBURST"
        elif sl == "STATE_CHANGER_NL_OR_POLAR":
            route = "PHOTOMETRIC_STATE_CHANGE"
        elif sl == "SHORT_PERIOD_ECLIPSING_CV":
            route = "PHOTOMETRIC_SHORT_PERIOD_EB_VALLEY"
        else:
            route = "PHOTOMETRIC_CONFIRMED_OTHER"
    elif fb == FINAL_CANDIDATE_VALLEY:
        route = "VALLEY_SHORT_PERIOD_OR_FLICKERING"
    elif fb == FINAL_NON_CV_MS:
        route = "NON_CV_MS_OR_ROTATOR"
    elif fb == FINAL_FP_FLAT_OR_EXT:
        route = "FLAT_OR_EXTENDED_FP"
    else:
        route = "INSUFFICIENT_ZTF"

    conflict = ""
    if (not in_rk) and vsx_grp == "VSX_KNOWN_NON_CV" and z_n >= 30:
        if vsx_type.upper() == "EA/WD":
            conflict = "DETACHED_PRE_CV_EA_WD_IN_CONFIRMED_BUCKET"
        else:
            conflict = f"VSX_NON_CV_LABEL_IN_DEEP_VALLEY ({vsx_type or 'UNKNOWN'})"

    return {
        "cv_entry_route": route,
        "vsx_conflict_note": conflict,
    }
