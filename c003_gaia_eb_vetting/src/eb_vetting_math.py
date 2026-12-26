"""Pure, deterministic mathematical core for Color #3:
Independent ZTF DR & multi-catalog vetting of nearby (d <= 200 pc) Gaia DR3 eclipsing binary candidates.

How to adapt this module for another survey or sample:
- Update observatory coordinates (`PALOMAR_*`) if converting light-travel times for a telescope other than ZTF/Palomar.
- Adjust `err_floor` (default `0.015` mag) to match the systematic photometric floor of your light-curve survey.
- Tune classification thresholds in `classify_eb_vetting()` and `select_final_period()` (e.g. `n_obs_best >= 30`,
  `r2_phase >= 0.35`, `asym_sigma >= 3.5`) for shallower eclipses or sparser cadence.

All formulas are unit-tested in c003_gaia_eb_vetting/tests/test_eb_vetting_math.py.
"""

from __future__ import annotations

from typing import Any

import numpy as np
from astropy import units as u
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time
from astropy.timeseries import BoxLeastSquares, LombScargle
from scipy import stats

GAIA_DR3_EPOCH_MJD = 57388.5  # J2016.0
J2000_EPOCH_MJD = 51544.5     # J2000.0
ZTF_REF_EPOCH_MJD = 58849.0   # J2020.0
DAYS_PER_JULIAN_YEAR = 365.25

PALOMAR_LON_DEG = -116.863
PALOMAR_LAT_DEG = 33.356
PALOMAR_HEIGHT_M = 1712.0


def _match_scalar_or_array(val: np.ndarray, was_scalar: bool) -> Any:
    """Return a plain Python float when all inputs were scalars, else the NumPy array."""
    return float(val.item()) if was_scalar else val


def propagate_gaia_to_epoch(
    ra_deg: Any,
    dec_deg: Any,
    pmra_mas_yr: Any,
    pmdec_mas_yr: Any,
    mjd_from: Any = GAIA_DR3_EPOCH_MJD,
    mjd_to: Any = ZTF_REF_EPOCH_MJD,
) -> tuple[Any, Any]:
    """Propagate ICRS coordinates using linear proper motion (pmra = mu_alpha * cos(dec)).

    Non-finite proper motions are treated as 0.0 mas/yr. Fully vectorized and scalar-safe.
    """
    was_scalar = (
        np.ndim(ra_deg) == 0
        and np.ndim(dec_deg) == 0
        and np.ndim(pmra_mas_yr) == 0
        and np.ndim(pmdec_mas_yr) == 0
        and np.ndim(mjd_from) == 0
        and np.ndim(mjd_to) == 0
    )
    ra, dec, pmra, pmdec, t0, t1 = np.broadcast_arrays(
        np.asarray(ra_deg, dtype=np.float64),
        np.asarray(dec_deg, dtype=np.float64),
        np.asarray(pmra_mas_yr, dtype=np.float64),
        np.asarray(pmdec_mas_yr, dtype=np.float64),
        np.asarray(mjd_from, dtype=np.float64),
        np.asarray(mjd_to, dtype=np.float64),
    )
    pmra_clean = np.where(np.isfinite(pmra), pmra, 0.0)
    pmdec_clean = np.where(np.isfinite(pmdec), pmdec, 0.0)

    dt_yr = (t1 - t0) / DAYS_PER_JULIAN_YEAR
    cos_dec = np.clip(np.cos(np.radians(dec)), 1e-6, 1.0)
    ra_new = (ra + (pmra_clean / 3_600_000.0) * dt_yr / cos_dec) % 360.0
    dec_new = np.clip(dec + (pmdec_clean / 3_600_000.0) * dt_yr, -90.0, 90.0)
    return _match_scalar_or_array(ra_new, was_scalar), _match_scalar_or_array(dec_new, was_scalar)


def angular_separation_arcsec(ra1_deg: Any, dec1_deg: Any, ra2_deg: Any, dec2_deg: Any) -> Any:
    """Exact Haversine angular separation in arcseconds."""
    was_scalar = (
        np.ndim(ra1_deg) == 0
        and np.ndim(dec1_deg) == 0
        and np.ndim(ra2_deg) == 0
        and np.ndim(dec2_deg) == 0
    )
    ra1, dec1, ra2, dec2 = np.broadcast_arrays(
        np.radians(np.asarray(ra1_deg, dtype=np.float64)),
        np.radians(np.asarray(dec1_deg, dtype=np.float64)),
        np.radians(np.asarray(ra2_deg, dtype=np.float64)),
        np.radians(np.asarray(dec2_deg, dtype=np.float64)),
    )
    ddec = dec2 - dec1
    dra = ra2 - ra1
    a = np.sin(0.5 * ddec) ** 2 + np.cos(dec1) * np.cos(dec2) * np.sin(0.5 * dra) ** 2
    sep_rad = 2.0 * np.arcsin(np.sqrt(np.clip(a, 0.0, 1.0)))
    sep_arcsec = np.degrees(sep_rad) * 3600.0
    return _match_scalar_or_array(sep_arcsec, was_scalar)


def mjd_to_bjd_tdb_mid_exposure(
    mjd_start: Any,
    ra_deg: float,
    dec_deg: float,
    exptime_s: float = 30.0,
) -> np.ndarray:
    """Convert ZTF start-of-exposure UTC MJD to mid-exposure BJD_TDB at Palomar Observatory."""
    mjd_arr = np.asarray(mjd_start, dtype=np.float64)
    if mjd_arr.size == 0:
        return np.array([], dtype=np.float64)
    mid_mjd = mjd_arr + 0.5 * float(exptime_s) / 86400.0
    loc = EarthLocation.from_geodetic(
        lon=PALOMAR_LON_DEG * u.deg,
        lat=PALOMAR_LAT_DEG * u.deg,
        height=PALOMAR_HEIGHT_M * u.m,
    )
    t = Time(mid_mjd, format="mjd", scale="utc", location=loc)
    coord = SkyCoord(ra=float(ra_deg) * u.deg, dec=float(dec_deg) * u.deg, frame="icrs")
    ltt_bary = t.light_travel_time(coord, kind="barycentric")
    bjd_tdb = (t.tdb + ltt_bary).jd
    return np.asarray(bjd_tdb, dtype=np.float64)


def riello_c_star_and_sigma(
    bp_rp: Any,
    phot_bp_rp_excess_factor: Any,
    phot_g_mean_mag: Any,
) -> tuple[Any, Any]:
    """Compute Riello et al. (2021, A&A 649, A3, Table 2) C* and 1-sigma scatter."""
    was_scalar = (
        np.ndim(bp_rp) == 0
        and np.ndim(phot_bp_rp_excess_factor) == 0
        and np.ndim(phot_g_mean_mag) == 0
    )
    x_b, e_b, g_b = np.broadcast_arrays(
        np.asarray(bp_rp, dtype=np.float64),
        np.asarray(phot_bp_rp_excess_factor, dtype=np.float64),
        np.asarray(phot_g_mean_mag, dtype=np.float64),
    )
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
    sigma_c = np.full(g_b.shape, np.nan, dtype=np.float64)
    vg = np.isfinite(g_b) & (g_b > 0.0)
    if np.any(vg):
        sigma_c[vg] = 0.0059898 + 8.817481e-12 * (g_b[vg] ** 7.618399)
    return _match_scalar_or_array(c_star, was_scalar), _match_scalar_or_array(sigma_c, was_scalar)


def _clean_lc(t: np.ndarray | None, mag: np.ndarray, magerr: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Filter non-finite timestamps/magnitudes/errors and non-positive uncertainties."""
    m = np.asarray(mag, dtype=np.float64)
    e = np.asarray(magerr, dtype=np.float64)
    if t is None:
        mask = np.isfinite(m) & np.isfinite(e) & (e > 0.0)
        return np.array([], dtype=np.float64), m[mask], e[mask]
    tt = np.asarray(t, dtype=np.float64)
    mask = np.isfinite(tt) & np.isfinite(m) & np.isfinite(e) & (e > 0.0)
    return tt[mask], m[mask], e[mask]


def lightcurve_basic_stats(mag: Any, magerr: Any, err_floor: float = 0.015) -> dict[str, float]:
    """Compute robust variability summary statistics for a light curve in magnitudes."""
    _, m, e = _clean_lc(None, mag, magerr)
    n = len(m)
    if n < 3:
        return {
            "n_obs": float(n),
            "wmean_mag": np.nan,
            "chi2_red": np.nan,
            "amp_98_2": np.nan,
            "iqr": np.nan,
            "mad_sigma": np.nan,
            "faint_tail_skew": np.nan,
        }
    eff_err = np.hypot(e, err_floor)
    w = 1.0 / (eff_err**2)
    wmean = float(np.sum(w * m) / np.sum(w))
    chi2_red = float(np.sum(((m - wmean) / eff_err) ** 2) / max(1, n - 1))
    p02, p25, p50, p75, p98 = np.percentile(m, [2.0, 25.0, 50.0, 75.0, 98.0])
    mad_sigma = float(1.4826 * np.median(np.abs(m - p50)))
    faint_tail_skew = float((p98 - p50) / max(p50 - p02, 1e-4))
    return {
        "n_obs": float(n),
        "wmean_mag": wmean,
        "chi2_red": chi2_red,
        "amp_98_2": float(p98 - p02),
        "iqr": float(p75 - p25),
        "mad_sigma": mad_sigma,
        "faint_tail_skew": faint_tail_skew,
    }


def phase_folded_variance_reduction(
    t: Any,
    mag: Any,
    magerr: Any,
    period_d: float,
    n_bins: int = 50,
    err_floor: float = 0.015,
) -> dict[str, float]:
    """Evaluate phase-folding coherence at period_d using weighted binned model reduction."""
    tt, m, e = _clean_lc(t, mag, magerr)
    n = len(m)
    empty = {
        "r2_phase": np.nan,
        "r2_adj": np.nan,
        "chi2_null": np.nan,
        "chi2_folded": np.nan,
        "f_stat": np.nan,
        "f_pval": np.nan,
        "phase_amp": np.nan,
        "dip_snr": np.nan,
        "n_pop_bins": 0.0,
    }
    if n < 12 or not np.isfinite(period_d) or period_d <= 0.0:
        return empty

    eff_err = np.hypot(e, err_floor)
    w = 1.0 / (eff_err**2)
    wmean = float(np.sum(w * m) / np.sum(w))
    ss_null = float(np.sum(w * (m - wmean) ** 2))
    chi2_null = ss_null / max(1, n - 1)

    nb = int(min(n_bins, max(8, n // 8)))
    phi = (tt / float(period_d)) % 1.0
    bin_idx = np.clip((phi * nb).astype(int), 0, nb - 1)

    bin_centers = (np.arange(nb) + 0.5) / nb
    bin_means = np.full(nb, np.nan, dtype=np.float64)
    bin_errs = np.full(nb, np.nan, dtype=np.float64)
    bin_counts = np.zeros(nb, dtype=int)

    for b in range(nb):
        mb = bin_idx == b
        cnt = int(np.sum(mb))
        bin_counts[b] = cnt
        if cnt > 0:
            wb = w[mb]
            sw = float(np.sum(wb))
            bin_means[b] = float(np.sum(wb * m[mb]) / sw)
            bin_errs[b] = float(1.0 / np.sqrt(sw))

    valid_b = np.isfinite(bin_means)
    n_pop = int(np.sum(valid_b))
    if n_pop < 3 or n <= n_pop + 2:
        return empty

    # Circularly interpolate empty bins onto bin centers and per-point phases
    vc = bin_centers[valid_b]
    vm = bin_means[valid_b]
    vc_ext = np.concatenate([vc - 1.0, vc, vc + 1.0])
    vm_ext = np.concatenate([vm, vm, vm])
    pred = np.interp(phi, vc_ext, vm_ext)

    resid = m - pred
    ss_folded = float(np.sum(w * resid**2))
    r2_phase = float(1.0 - ss_folded / max(ss_null, 1e-12))
    dof_num = max(1, n_pop - 1)
    dof_den = max(1, n - n_pop)
    r2_adj = float(1.0 - (1.0 - r2_phase) * (n - 1) / dof_den)
    chi2_folded = ss_folded / dof_den
    f_stat = ((max(0.0, ss_null - ss_folded)) / dof_num) / max(chi2_folded, 1e-12)
    f_pval = float(stats.f.sf(f_stat, dof_num, dof_den))

    well_pop = valid_b & (bin_counts >= 2)
    if np.sum(well_pop) >= 2:
        phase_amp = float(np.max(bin_means[well_pop]) - np.min(bin_means[well_pop]))
        idx_candidates = np.where(well_pop)[0]
        i_max = idx_candidates[int(np.argmax(bin_means[well_pop]))]
        med_bin = float(np.median(bin_means[well_pop]))
        mad_resid = float(1.4826 * np.median(np.abs(resid - np.median(resid))))
        err_max = max(bin_errs[i_max], mad_resid / np.sqrt(max(1, bin_counts[i_max])), 1e-4)
        dip_snr = float((bin_means[i_max] - med_bin) / err_max)
    else:
        phase_amp = float(np.max(vm) - np.min(vm))
        dip_snr = np.nan

    return {
        "r2_phase": r2_phase,
        "r2_adj": r2_adj,
        "chi2_null": chi2_null,
        "chi2_folded": chi2_folded,
        "f_stat": float(f_stat),
        "f_pval": f_pval,
        "phase_amp": phase_amp,
        "dip_snr": dip_snr,
        "n_pop_bins": float(n_pop),
    }


def _window_wmean_err(m: np.ndarray, eff_err: np.ndarray) -> tuple[float, float]:
    """Compute inverse-variance weighted mean and conservative error (max of formal and sample SEM)."""
    w = 1.0 / (eff_err**2)
    sw = float(np.sum(w))
    wm = float(np.sum(w * m) / sw)
    err_prop = 1.0 / np.sqrt(sw)
    if len(m) >= 3:
        scat = float(np.std(m, ddof=1)) / np.sqrt(len(m))
        err = max(err_prop, scat)
    else:
        err = err_prop
    return wm, float(err)


def odd_even_asymmetry_test(
    t: Any,
    mag: Any,
    magerr: Any,
    half_period_d: float,
    err_floor: float = 0.015,
) -> dict[str, float]:
    """Test if folding at 2 * half_period_d reveals unequal primary vs. secondary eclipses."""
    tt, m, e = _clean_lc(t, mag, magerr)
    empty = {
        "depth_even": np.nan,
        "depth_odd": np.nan,
        "delta_depth": np.nan,
        "asym_sigma": np.nan,
        "n_even": 0.0,
        "n_odd": 0.0,
        "n_base": 0.0,
    }
    if len(m) < 16 or not np.isfinite(half_period_d) or half_period_d <= 0.0:
        return empty

    full_p = 2.0 * float(half_period_d)
    eff_err = np.hypot(e, err_floor)
    w = 1.0 / (eff_err**2)
    phi = (tt / full_p) % 1.0

    nb = 48
    bidx = np.clip((phi * nb).astype(int), 0, nb - 1)
    bmeans = np.full(nb, np.nan, dtype=np.float64)
    for b in range(nb):
        mb = bidx == b
        if np.any(mb):
            bmeans[b] = float(np.sum(w[mb] * m[mb]) / np.sum(w[mb]))
    if not np.any(np.isfinite(bmeans)):
        return empty

    phi_min = (int(np.nanargmax(bmeans)) + 0.5) / nb
    phi_shift = (phi - phi_min + 0.5) % 1.0 - 0.5
    abs_ps = np.abs(phi_shift)

    m_even = abs_ps <= 0.07
    m_odd = abs_ps >= 0.43
    m_base = (abs_ps >= 0.18) & (abs_ps <= 0.32)

    n_even, n_odd, n_base = int(np.sum(m_even)), int(np.sum(m_odd)), int(np.sum(m_base))
    if n_even < 1 or n_odd < 1 or n_base < 1:
        return {**empty, "n_even": float(n_even), "n_odd": float(n_odd), "n_base": float(n_base)}

    wm_even, err_even = _window_wmean_err(m[m_even], eff_err[m_even])
    wm_odd, err_odd = _window_wmean_err(m[m_odd], eff_err[m_odd])
    wm_base, _ = _window_wmean_err(m[m_base], eff_err[m_base])

    depth_even = wm_even - wm_base
    depth_odd = wm_odd - wm_base
    delta_depth = abs(depth_even - depth_odd)
    asym_sigma = delta_depth / max(float(np.hypot(err_even, err_odd)), 1e-5)

    return {
        "depth_even": float(depth_even),
        "depth_odd": float(depth_odd),
        "delta_depth": float(delta_depth),
        "asym_sigma": float(asym_sigma),
        "n_even": float(n_even),
        "n_odd": float(n_odd),
        "n_base": float(n_base),
    }


def is_diurnal_alias(period_d: float, tol_freq: float = 0.015) -> bool:
    """Flag periods near solar/sidereal day harmonics (1, 1/2, 1/3, 1/4, 2, 3 d)."""
    if not np.isfinite(period_d) or period_d <= 0.0:
        return True
    f = 1.0 / float(period_d)
    for target_f in (1.0, 2.0, 3.0, 4.0, 0.5, 1.0 / 3.0):
        if abs(f - target_f) < tol_freq:
            return True
    return False


def _top_non_alias_peaks(periods: np.ndarray, powers: np.ndarray, n_keep: int, min_rel_freq_sep: float = 0.02) -> list[float]:
    """Select up to n_keep highest-power non-alias periods separated in frequency by >= min_rel_freq_sep."""
    if len(periods) == 0:
        return []
    order = np.argsort(powers)[::-1]
    selected: list[float] = []
    selected_f: list[float] = []
    for idx in order:
        p = float(periods[idx])
        if not np.isfinite(p) or p <= 0.0 or is_diurnal_alias(p):
            continue
        f = 1.0 / p
        if any(abs(f - sf) / max(sf, 1e-6) < min_rel_freq_sep for sf in selected_f):
            continue
        selected.append(p)
        selected_f.append(f)
        if len(selected) >= n_keep:
            break
    return selected


def blind_ztf_period_search(
    t: Any,
    mag: Any,
    magerr: Any,
    min_period_d: float = 0.05,
    max_period_d: float = 50.0,
    err_floor: float = 0.015,
) -> dict[str, Any]:
    """Run blind 2-harmonic Lomb-Scargle + BoxLeastSquares period search with odd/even check."""
    tt, m, e = _clean_lc(t, mag, magerr)
    empty = {
        "best_period_d": np.nan,
        "best_r2": np.nan,
        "best_chi2_folded": np.nan,
        "best_f_pval": np.nan,
        "best_phase_amp": np.nan,
        "best_dip_snr": np.nan,
        "ls_fap": np.nan,
        "odd_even_sigma": np.nan,
        "odd_even_upgraded": False,
        "best_method": "NONE",
    }
    if len(m) < 20:
        return empty

    baseline = float(np.max(tt) - np.min(tt))
    if baseline <= 2.0 * min_period_d:
        return empty
    p_max = float(min(max_period_d, 0.4 * baseline))
    if p_max <= min_period_d * 1.1:
        return empty

    eff_err = np.hypot(e, err_floor)
    # 1. Fast full-grid 1-harmonic Lomb-Scargle (uses astropy 'fast' Press-Rybicki algorithm: ~15x faster
    # than global nterms=2 while still catching primary & half-period harmonics for our 2x/0.5x pool).
    ls1 = LombScargle(tt, m, eff_err, nterms=1)
    f_min, f_max = 1.0 / p_max, 1.0 / float(min_period_d)
    freq_ls, pow_ls = ls1.autopower(minimum_frequency=f_min, maximum_frequency=f_max, samples_per_peak=5)
    ls_periods = 1.0 / freq_ls
    ls_peaks = _top_non_alias_peaks(ls_periods, pow_ls, n_keep=8)

    # 1-term LS FAP on best peak
    try:
        ls_fap = float(ls1.false_alarm_probability(float(np.nanmax(pow_ls))))
    except Exception:
        ls_fap = np.nan

    # 1b. Refine candidate peak frequencies with local 2-harmonic Lomb-Scargle (~0.02s total)
    ls2 = LombScargle(tt, m, eff_err, nterms=2)
    ls2_refined: list[float] = []
    df_local = 1.0 / max(baseline, 10.0)
    for p0 in ls_peaks:
        f0 = 1.0 / p0
        f_grid_loc = np.linspace(max(f_min, f0 - 1.5 * df_local), min(f_max, f0 + 1.5 * df_local), 25)
        pow_loc = ls2.power(f_grid_loc)
        p_best_loc = float(1.0 / f_grid_loc[int(np.argmax(pow_loc))])
        if all(abs(p_best_loc / prev - 1.0) > 0.005 for prev in ls2_refined):
            ls2_refined.append(p_best_loc)
    ls_peaks = ls2_refined if ls2_refined else ls_peaks

    # 2. BoxLeastSquares (negate mag so eclipses are negative dips)
    bls_peaks: list[float] = []
    bls_min = max(0.08, float(min_period_d))
    bls_max = min(30.0, p_max)
    if bls_max > bls_min * 1.15:
        durs = np.array([d for d in (0.02, 0.04, 0.07, 0.12) if d < 0.4 * bls_min], dtype=np.float64)
        if len(durs) > 0:
            bls = BoxLeastSquares(tt, -m, eff_err)
            # Moderate, fast, logarithmic frequency grid capped for runtime safety
            n_grid = int(min(18000, max(3000, (1.0 / bls_min - 1.0 / bls_max) * min(baseline, 1500.0) * 1.5)))
            f_grid = np.linspace(1.0 / bls_max, 1.0 / bls_min, n_grid)
            p_grid = 1.0 / f_grid[::-1]
            res_bls = bls.power(p_grid, durs)
            bls_peaks = _top_non_alias_peaks(np.asarray(res_bls.period), np.asarray(res_bls.power), n_keep=5)

    # 3. Evaluate candidate pool: p, 2*p, 0.5*p
    cand_map: dict[float, str] = {}
    for src_name, peaks in (("LS2", ls_peaks), ("BLS", bls_peaks)):
        for p in peaks:
            for mult in (1.0, 2.0, 0.5):
                pc = p * mult
                if pc < min_period_d or pc > 2.0 * p_max or is_diurnal_alias(pc):
                    continue
                if all(abs(pc / prev - 1.0) > 0.005 for prev in cand_map):
                    cand_map[pc] = src_name if mult == 1.0 else f"{src_name}_{mult:g}x"

    if not cand_map:
        return empty

    best_entry: tuple[float, float, float, dict[str, float], str] | None = None
    nb1 = int(min(50, max(12, len(m) // 8)))
    nb_half = int(max(10, nb1 // 2))
    nb_2x = int(min(80, max(16, len(m) // 8)))
    for pc, method in cand_map.items():
        if method.endswith("_0.5x"):
            nb_c = nb_half
        elif method.endswith("_2x"):
            nb_c = nb_2x
        else:
            nb_c = nb1
        stats_p = phase_folded_variance_reduction(tt, m, e, pc, n_bins=nb_c, err_floor=err_floor)
        r2_score = stats_p["r2_adj"]
        c2 = stats_p["chi2_folded"]
        if not np.isfinite(r2_score) or not np.isfinite(c2):
            continue
        score = (r2_score, -c2)
        if best_entry is None or score > (best_entry[0], best_entry[1]):
            best_entry = (r2_score, -c2, pc, stats_p, method)

    if best_entry is None:
        return empty

    _, _, best_p, best_stats, best_method = best_entry
    best_r2 = float(best_stats["r2_phase"])

    # 4. Explicit odd/even check with matched bin widths (avoid halving equal-minima EBs)
    oe_up = odd_even_asymmetry_test(tt, m, e, best_p, err_floor=err_floor)
    odd_even_upgraded = False
    odd_even_sigma = oe_up["asym_sigma"]
    if (
        np.isfinite(oe_up["asym_sigma"])
        and oe_up["asym_sigma"] >= 3.5
        and np.isfinite(oe_up["delta_depth"])
        and oe_up["delta_depth"] >= 0.04
        and oe_up["n_even"] >= 3
        and oe_up["n_odd"] >= 3
        and 2.0 * best_p <= 2.0 * p_max
    ):
        stats_2p = phase_folded_variance_reduction(tt, m, e, 2.0 * best_p, n_bins=nb_2x, err_floor=err_floor)
        if np.isfinite(stats_2p["r2_phase"]) and stats_2p["r2_phase"] >= best_r2 - 0.01:
            best_p = 2.0 * best_p
            best_stats = stats_2p
            best_r2 = stats_2p["r2_phase"]
            best_method = f"{best_method}_OE2X"
            odd_even_upgraded = True
    elif best_p >= 2.0 * min_period_d:
        # Guard against spurious doubling of symmetric single-minimum variables
        oe_half = odd_even_asymmetry_test(tt, m, e, 0.5 * best_p, err_floor=err_floor)
        odd_even_sigma = oe_half["asym_sigma"]
        if np.isfinite(oe_half["asym_sigma"]) and oe_half["asym_sigma"] < 2.0:
            stats_half = phase_folded_variance_reduction(tt, m, e, 0.5 * best_p, n_bins=nb_half, err_floor=err_floor)
            if (
                np.isfinite(stats_half["r2_phase"])
                and stats_half["r2_phase"] >= best_r2 + 0.08
                and not is_diurnal_alias(0.5 * best_p)
            ):
                best_p = 0.5 * best_p
                best_stats = stats_half
                best_r2 = stats_half["r2_phase"]
                best_method = f"{best_method}_HALVED"

    return {
        "best_period_d": float(best_p),
        "best_r2": float(best_stats["r2_phase"]),
        "best_chi2_folded": float(best_stats["chi2_folded"]),
        "best_f_pval": float(best_stats["f_pval"]),
        "best_phase_amp": float(best_stats["phase_amp"]),
        "best_dip_snr": float(best_stats["dip_snr"]),
        "ls_fap": ls_fap,
        "odd_even_sigma": float(odd_even_sigma) if np.isfinite(odd_even_sigma) else np.nan,
        "odd_even_upgraded": odd_even_upgraded,
        "best_method": best_method,
    }


def compare_periods(p_gaia: float, p_ztf: float, tol_rel: float = 0.02) -> str:
    """Compare Gaia DR3 period against ZTF-recovered period."""
    if not (np.isfinite(p_gaia) and p_gaia > 0.0 and np.isfinite(p_ztf) and p_ztf > 0.0):
        return "NO_PERIOD"
    ratio = float(p_ztf) / float(p_gaia)
    if abs(ratio - 1.0) <= tol_rel:
        return "EXACT_MATCH"
    if abs(ratio - 2.0) <= tol_rel:
        return "DOUBLE_GAIA_2X"
    if abs(ratio - 0.5) <= tol_rel:
        return "HALF_GAIA_0.5X"
    for h in (3.0, 1.0 / 3.0, 4.0, 0.25):
        if abs(ratio / h - 1.0) <= tol_rel:
            return "HARMONIC_OTHER"
    fg, fz = 1.0 / float(p_gaia), 1.0 / float(p_ztf)
    if abs(fz - abs(fg + 1.0)) < 0.02 or abs(fz - abs(fg - 1.0)) < 0.02:
        return "DAY_ALIAS"
    return "DIFFERENT_PERIOD"


def classify_eb_vetting(
    n_obs_best: int,
    chi2_red: float,
    amp_98_2: float,
    gaia_r2: float,
    gaia_f_pval: float,
    gaia_amp: float,
    best_r2: float,
    best_f_pval: float,
    best_amp: float,
    best_dip_snr: float,
    period_rel: str,
    odd_even_sigma: float,
    has_scan_angle_flag: bool = False,
    sec_r2: float = np.nan,
    sec_f_pval: float = np.nan,
) -> tuple[str, str]:
    """Deterministic 5-bucket vetting classification for Gaia DR3 EB candidates."""
    del best_dip_snr, odd_even_sigma  # Retained in signature for auditability/future extensions
    if n_obs_best < 30:
        return ("INSUFFICIENT_ZTF_DATA", "LOW_N_ZTF")

    def _ok(x: float) -> bool:
        """Return True if x is finite."""
        return bool(np.isfinite(x))

    g_r2 = gaia_r2 if _ok(gaia_r2) else -1.0
    b_r2 = best_r2 if _ok(best_r2) else -1.0
    g_p = gaia_f_pval if _ok(gaia_f_pval) else 1.0
    b_p = best_f_pval if _ok(best_f_pval) else 1.0
    g_a = gaia_amp if _ok(gaia_amp) else 0.0
    b_a = best_amp if _ok(best_amp) else 0.0
    c2 = chi2_red if _ok(chi2_red) else 0.0
    amp = amp_98_2 if _ok(amp_98_2) else 0.0
    sec_coherent = _ok(sec_r2) and (sec_r2 >= 0.35) and (not _ok(sec_f_pval) or sec_f_pval < 1e-4)

    if c2 < 2.5 and b_r2 < 0.25 and g_r2 < 0.25 and not sec_coherent:
        reason = "FLAT_ZTF_SCAN_ANGLE_OR_BLEND" if has_scan_angle_flag else "FLAT_ZTF_NO_SIGNAL"
        return ("FALSE_POSITIVE_FLAT_OR_BLENDED", reason)

    best_coherent = (
        (b_r2 >= 0.35 and b_p < 1e-4 and b_a >= 0.05)
        or (b_r2 >= 0.28 and b_p < 1e-4 and b_a >= 0.05 and sec_coherent)
    )
    gaia_coherent = (
        (g_r2 >= 0.35 and g_p < 1e-4 and g_a >= 0.05)
        or (g_r2 >= 0.28 and g_p < 1e-4 and g_a >= 0.05 and sec_coherent)
    )

    if best_coherent or gaia_coherent:
        if period_rel == "EXACT_MATCH" and g_r2 >= 0.28 and g_p < 1e-4:
            return ("CONFIRMED_EB_EXACT_PERIOD", "MATCH_GAIA_P")
        if period_rel in ("DOUBLE_GAIA_2X", "HALF_GAIA_0.5X", "HARMONIC_OTHER", "DAY_ALIAS", "DIFFERENT_PERIOD") and best_coherent:
            return ("CONFIRMED_EB_PERIOD_CORRECTED", f"CORRECTED_{period_rel}")
        if gaia_coherent:
            return ("CONFIRMED_EB_EXACT_PERIOD", "MATCH_GAIA_P")

    if c2 >= 3.0 and amp >= 0.08:
        return ("VARIABLE_NON_EB_OR_AMBIGUOUS", "VAR_APERIODIC_OR_LOW_COHERENCE")

    return ("FALSE_POSITIVE_FLAT_OR_BLENDED", "WEAK_OR_SPURIOUS_ZTF_SIGNAL")


def _local_polish_period(
    tt: np.ndarray,
    m: np.ndarray,
    eff_err: np.ndarray,
    p0: float,
    rel_half_width: float = 0.003,
    n_grid: int = 41,
) -> float:
    """Locally polish a candidate period with 2-harmonic Lomb-Scargle within ±rel_half_width."""
    if not (np.isfinite(p0) and p0 > 0.0) or len(m) < 12:
        return float(p0)
    f0 = 1.0 / float(p0)
    baseline = float(np.max(tt) - np.min(tt))
    n_eff = int(max(n_grid, min(401, 2.0 * rel_half_width * f0 * max(baseline, 10.0) * 6.0)))
    f_grid = np.linspace(f0 * (1.0 - rel_half_width), f0 * (1.0 + rel_half_width), n_eff)
    try:
        ls2 = LombScargle(tt, m, eff_err, nterms=2)
        pow_loc = ls2.power(f_grid)
        if np.any(np.isfinite(pow_loc)):
            return float(1.0 / f_grid[int(np.nanargmax(pow_loc))])
    except Exception:
        pass
    return float(p0)


def select_final_period(
    t: Any,
    mag: Any,
    magerr: Any,
    p_gaia: float,
    blind_res: dict[str, Any],
    err_floor: float = 0.015,
) -> dict[str, Any]:
    """Select the final best orbital period by comparing polished P_Gaia, 2*P_Gaia, 0.5*P_Gaia, and blind search."""
    def _safe(val: Any, default: float) -> float:
        """Return float(val) when finite, otherwise fall back to default."""
        return float(val) if val is not None and np.isfinite(val) else default

    tt, m, e = _clean_lc(t, mag, magerr)
    eff_err = np.hypot(e, err_floor) if len(m) > 0 else np.array([], dtype=np.float64)

    p_g1 = _local_polish_period(tt, m, eff_err, p_gaia, rel_half_width=0.003, n_grid=41)
    p_g2 = 2.0 * p_g1
    p_g05 = 0.5 * p_g1

    nb1 = int(min(50, max(12, len(m) // 8)))
    nb_half = int(max(10, nb1 // 2))
    nb_2x = int(min(80, max(16, len(m) // 8)))

    g1 = phase_folded_variance_reduction(tt, m, e, p_g1, n_bins=nb1, err_floor=err_floor)
    g2 = phase_folded_variance_reduction(tt, m, e, p_g2, n_bins=nb_2x, err_floor=err_floor)
    g05 = phase_folded_variance_reduction(tt, m, e, p_g05, n_bins=nb_half, err_floor=err_floor)
    oe_g1 = odd_even_asymmetry_test(tt, m, e, p_g1, err_floor=err_floor)
    oe_g05 = odd_even_asymmetry_test(tt, m, e, p_g05, err_floor=err_floor)

    p_blind = _safe(blind_res.get("best_period_d"), np.nan)
    r2_blind = _safe(blind_res.get("best_r2"), -1.0)
    fp_blind = _safe(blind_res.get("best_f_pval"), 1.0)
    amp_blind = _safe(blind_res.get("best_phase_amp"), np.nan)
    dip_blind = _safe(blind_res.get("best_dip_snr"), np.nan)
    blind_method = str(blind_res.get("best_method", "NONE"))

    r2_g1 = _safe(g1.get("r2_phase"), -1.0)
    fp_g1 = _safe(g1.get("f_pval"), 1.0)
    r2_g2 = _safe(g2.get("r2_phase"), -1.0)
    fp_g2 = _safe(g2.get("f_pval"), 1.0)
    r2_g05 = _safe(g05.get("r2_phase"), -1.0)
    oe_sig = _safe(oe_g1.get("asym_sigma"), 0.0)
    oe_dd = _safe(oe_g1.get("delta_depth"), 0.0)
    oe_half_sig = _safe(oe_g05.get("asym_sigma"), 99.0)

    rel_blind = compare_periods(p_gaia, p_blind) if np.isfinite(p_blind) else "NO_PERIOD"
    blind_beats_gaia = (
        np.isfinite(p_blind)
        and r2_blind >= 0.35
        and fp_blind < 1e-4
        and rel_blind != "EXACT_MATCH"
        and r2_blind > r2_g1 + 0.12
    )
    if blind_beats_gaia and rel_blind == "HALF_GAIA_0.5X":
        # Guard against coarse-binning spurious halving of genuine equal-minima EBs
        if not (r2_g05 > r2_g1 + 0.10 and oe_half_sig < 2.0):
            blind_beats_gaia = False
    if blind_beats_gaia and rel_blind == "DOUBLE_GAIA_2X":
        # Symmetric guard against coarse-binning spurious doubling when Gaia P shows no odd/even asymmetry
        # or matched-resolution R^2 jump (e.g., Gaia DR3 4463909564008041472 at 0.412449 d).
        oe_confirms = (
            oe_sig >= 3.5
            and oe_dd >= 0.04
            and oe_g1.get("n_even", 0) >= 3
            and oe_g1.get("n_odd", 0) >= 3
        )
        if not (oe_confirms or (r2_g2 > r2_g1 + 0.12)):
            blind_beats_gaia = False

    # 1. Explicit 2*P_Gaia upgrade (odd/even depth asymmetry or decisive R2 jump)
    if (
        r2_g2 >= 0.35
        and fp_g2 < 1e-4
        and r2_g2 >= max(r2_g1, r2_blind) - 0.01
        and (
            (oe_sig >= 3.5 and oe_dd >= 0.04 and oe_g1.get("n_even", 0) >= 3 and oe_g1.get("n_odd", 0) >= 3)
            or (r2_g2 > r2_g1 + 0.12)
        )
    ):
        final_p = p_g2
        final_r2, final_fp, final_amp, final_dip = g2["r2_phase"], g2["f_pval"], g2["phase_amp"], g2["dip_snr"]
        source = "GAIA_2X_ODD_EVEN"
    # 2. Blind period clearly outperforms polished P_Gaia
    elif blind_beats_gaia:
        final_p = p_blind
        final_r2, final_fp, final_amp, final_dip = blind_res["best_r2"], blind_res["best_f_pval"], amp_blind, dip_blind
        source = f"BLIND_{blind_method}"
    # 3. Polished P_Gaia phases cleanly (only halve if dramatically better at matched resolution)
    elif r2_g1 >= 0.30 and fp_g1 < 1e-4:
        if (
            not is_diurnal_alias(p_g05)
            and r2_g05 >= r2_g1 + 0.10
            and oe_half_sig < 2.0
        ):
            final_p = p_g05
            final_r2, final_fp, final_amp, final_dip = g05["r2_phase"], g05["f_pval"], g05["phase_amp"], g05["dip_snr"]
            source = "GAIA_HALF_CLEAN"
        else:
            final_p = p_g1
            final_r2, final_fp, final_amp, final_dip = g1["r2_phase"], g1["f_pval"], g1["phase_amp"], g1["dip_snr"]
            source = "GAIA_EXACT"
    # 4. Fallback to blind best
    else:
        final_p = p_blind
        final_r2, final_fp, final_amp, final_dip = blind_res["best_r2"], blind_res["best_f_pval"], amp_blind, dip_blind
        source = f"BLIND_{blind_method}"

    period_rel = compare_periods(p_gaia, final_p)
    possible_twin_2x = bool(
        period_rel == "EXACT_MATCH"
        and r2_g1 >= 0.40
        and r2_g2 >= r2_g1 - 0.05
        and oe_sig < 3.5
        and _safe(g1.get("dip_snr"), 0.0) >= 4.0
    )

    return {
        "final_period_d": float(final_p) if np.isfinite(final_p) else np.nan,
        "final_r2": float(final_r2) if np.isfinite(final_r2) else np.nan,
        "final_f_pval": float(final_fp) if np.isfinite(final_fp) else np.nan,
        "final_amp": float(final_amp) if np.isfinite(final_amp) else np.nan,
        "final_dip_snr": float(final_dip) if np.isfinite(final_dip) else np.nan,
        "period_rel": period_rel,
        "selection_source": source,
        "possible_equal_minima_2x_alias": possible_twin_2x,
        "gaia_r2": float(g1["r2_phase"]) if np.isfinite(g1["r2_phase"]) else np.nan,
        "gaia_f_pval": float(g1["f_pval"]) if np.isfinite(g1["f_pval"]) else np.nan,
        "gaia_amp": float(g1["phase_amp"]) if np.isfinite(g1["phase_amp"]) else np.nan,
        "gaia_dip_snr": float(g1["dip_snr"]) if np.isfinite(g1["dip_snr"]) else np.nan,
        "gaia2x_r2": float(g2["r2_phase"]) if np.isfinite(g2["r2_phase"]) else np.nan,
        "gaia05x_r2": float(g05["r2_phase"]) if np.isfinite(g05["r2_phase"]) else np.nan,
        "oe_gaia_sigma": float(oe_g1["asym_sigma"]) if np.isfinite(oe_g1["asym_sigma"]) else np.nan,
        "blind_period_d": float(p_blind) if np.isfinite(p_blind) else np.nan,
        "blind_r2": float(blind_res["best_r2"]) if np.isfinite(blind_res.get("best_r2", np.nan)) else np.nan,
        "blind_method": blind_method,
        "ls_fap": float(blind_res["ls_fap"]) if np.isfinite(blind_res.get("ls_fap", np.nan)) else np.nan,
    }


def classify_ztf_eclipse_morphology(
    t: Any,
    mag: Any,
    magerr: Any,
    period_d: float,
    err_floor: float = 0.015,
) -> tuple[str, bool]:
    """Separate continuous sinusoidal modulation from localized eclipses in ZTF.

    Fits a weighted 2-harmonic Fourier series at ``period_d`` alongside faint-tail
    concentration and odd/even eclipse depth asymmetry. Returns
    ``(ztf_morphology_class, has_distinct_ztf_eclipse_dip)``.
    """
    tt, m, e = _clean_lc(t, mag, magerr)
    if len(m) < 20 or not (np.isfinite(period_d) and period_d > 0.0):
        return "LOW_SNR_OR_AMBIGUOUS_SHAPE", False

    eff_err = np.hypot(e, err_floor)
    w = 1.0 / (eff_err**2)
    ph = 2.0 * np.pi * ((tt / float(period_d)) % 1.0)
    design = np.column_stack([np.ones_like(ph), np.cos(ph), np.sin(ph), np.cos(2.0 * ph), np.sin(2.0 * ph)])
    sw = np.sqrt(w)
    try:
        beta, *_ = np.linalg.lstsq(design * sw[:, None], m * sw, rcond=None)
    except np.linalg.LinAlgError:
        return "LOW_SNR_OR_AMBIGUOUS_SHAPE", False

    a1 = float(np.hypot(beta[1], beta[2]))
    a2 = float(np.hypot(beta[3], beta[4]))
    model = design @ beta
    y_bar = float(np.sum(w * m) / np.sum(w))
    ss_tot = float(np.sum(w * (m - y_bar) ** 2))
    r2_f2 = 1.0 - float(np.sum(w * (m - model) ** 2)) / ss_tot if ss_tot > 0.0 else 0.0

    stats = phase_folded_variance_reduction(tt, m, e, period_d, err_floor=err_floor)
    dip_snr = float(stats["dip_snr"]) if np.isfinite(stats["dip_snr"]) else 0.0
    p02, p50, p98 = np.percentile(m, [2.0, 50.0, 98.0])
    faint_skew = float((p98 - p50) / max(p50 - p02, 1e-4))
    oe = odd_even_asymmetry_test(tt, m, e, period_d, err_floor=err_floor)
    oe_sig = float(oe["asym_sigma"]) if np.isfinite(oe["asym_sigma"]) else 0.0
    oe_dd = float(oe["delta_depth"]) if np.isfinite(oe["delta_depth"]) else 0.0

    # Pure single-harmonic sinusoids (or gentle ellipsoidal/rotator curves) show
    # balanced bright/faint tails and negligible harmonic power beyond A1.
    is_pure_sinusoid = (
        a1 > 0.02
        and (a2 / max(a1, 1e-6)) < 0.15
        and faint_skew < 1.35
        and r2_f2 >= 0.30
    )
    if is_pure_sinusoid:
        return "CONTINUOUS_EW_OR_ELLIPSOIDAL_SINUSOID", False

    if dip_snr >= 4.0 and (faint_skew >= 1.45 or (a2 / max(a1, 1e-6)) >= 0.35 or (stats["r2_phase"] - r2_f2) >= 0.08):
        if oe_sig >= 3.5 and oe_dd >= 0.04:
            return "LOCALIZED_ECLIPSE_ASYMMETRIC", True
        return "LOCALIZED_ECLIPSE_EQUAL_MINIMA", True

    if r2_f2 >= 0.30 and (a2 / max(a1, 1e-6)) < 0.35 and faint_skew < 1.45:
        return "CONTINUOUS_EW_OR_ELLIPSOIDAL_SINUSOID", False

    return "LOW_SNR_OR_AMBIGUOUS_SHAPE", False
