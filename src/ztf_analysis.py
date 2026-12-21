"""Rigorous ZTF light-curve cleaning, variability statistics, Lomb-Scargle, and BLS eclipse detection.

Preserves all faint measurements with catflags == 0 (no blind sigma-clipping on eclipses).
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from astropy import units as u
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time
from astropy.timeseries import BoxLeastSquares, LombScargle
from scipy.stats import chi2

SIDEREAL_FREQ_INV_DAY: float = 1.0 / 0.99726957
SOLAR_FREQ_INV_DAY: float = 1.0
ALIAS_MULTIPLIERS: tuple[float, ...] = (1.0 / 3.0, 0.5, 1.0, 2.0, 3.0, 4.0)
BLS_ALIAS_MULTIPLIERS: tuple[float, ...] = (0.5, 1.0, 2.0, 3.0, 4.0)


def clean_and_align_ztf(df_raw: pd.DataFrame) -> dict[str, pd.DataFrame]:
    """Filter ZTF epochs cleanly without clipping faint dips, and build median-aligned zg+zr series.

    Returns a dict with keys:
    - 'all_clean': all clean zg/zr epochs
    - 'zg': clean zg epochs
    - 'zr': clean zr epochs
    - 'combined': median-aligned zg+zr epochs (per (filtercode, oid) groups with N >= 15)
    """
    empty_cols = ["oid", "hjd", "mjd", "mag", "magerr", "filtercode", "y_rel"]
    if df_raw is None or df_raw.empty:
        empty = pd.DataFrame(columns=empty_cols)
        return {"all_clean": empty, "zg": empty, "zr": empty, "combined": empty}

    df = df_raw.copy()
    for col in ["hjd", "mjd", "mag", "magerr", "catflags"]:
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors="coerce")

    mask = (
        df["filtercode"].isin(["zg", "zr"])
        & (df["catflags"] == 0)
        & np.isfinite(df["hjd"])
        & np.isfinite(df["mag"])
        & np.isfinite(df["magerr"])
        & (df["magerr"] > 0.0)
        & (df["magerr"] < 0.5)
    )
    clean = df.loc[mask].sort_values("hjd").reset_index(drop=True)
    zg = clean.loc[clean["filtercode"] == "zg"].copy().reset_index(drop=True)
    zr = clean.loc[clean["filtercode"] == "zr"].copy().reset_index(drop=True)

    # Align relative magnitudes by subtracting median of each (filtercode, oid) group with N >= 15
    if clean.empty:
        comb = pd.DataFrame(columns=empty_cols)
    else:
        group_counts = clean.groupby(["filtercode", "oid"])["mag"].transform("size")
        big_groups = clean.loc[group_counts >= 15].copy()
        if not big_groups.empty:
            med_group = big_groups.groupby(["filtercode", "oid"])["mag"].transform("median")
            big_groups["y_rel"] = big_groups["mag"] - med_group
            comb = big_groups.sort_values("hjd").reset_index(drop=True)
        else:
            # Fallback to filtercode-level median if individual oids are fragmented (< 15 epochs)
            fc_counts = clean.groupby("filtercode")["mag"].transform("size")
            fc_big = clean.loc[fc_counts >= 15].copy()
            if not fc_big.empty:
                fc_med = fc_big.groupby("filtercode")["mag"].transform("median")
                fc_big["y_rel"] = fc_big["mag"] - fc_med
                comb = fc_big.sort_values("hjd").reset_index(drop=True)
            else:
                comb = clean.copy()
                comb["y_rel"] = comb["mag"] - float(comb["mag"].median())

    return {"all_clean": clean, "zg": zg, "zr": zr, "combined": comb}


def compute_variability_stats(t: np.ndarray, mag: np.ndarray, magerr: np.ndarray) -> dict[str, float]:
    """Compute rigorous time-series variability statistics."""
    t_arr = np.asarray(t, dtype=np.float64)
    m_arr = np.asarray(mag, dtype=np.float64)
    e_arr = np.asarray(magerr, dtype=np.float64)

    n = int(len(t_arr))
    if n < 3:
        return {
            "n": float(n),
            "baseline_d": np.nan,
            "median_mag": np.nan,
            "iqr_mag": np.nan,
            "mad_scaled": np.nan,
            "median_err": np.nan,
            "mad_snr": np.nan,
            "weighted_mean_mag": np.nan,
            "chi2_red": np.nan,
            "chi2_pvalue": np.nan,
            "n_faint_5sig": 0.0,
            "max_fade_mag": np.nan,
            "max_bright_mag": np.nan,
            "von_neumann_eta": np.nan,
        }

    order = np.argsort(t_arr)
    t_s = t_arr[order]
    m_s = m_arr[order]
    e_s = e_arr[order]

    baseline = float(t_s[-1] - t_s[0])
    med = float(np.median(m_s))
    q75, q25 = np.percentile(m_s, [75.0, 25.0])
    iqr = float(q75 - q25)
    mad_scaled = float(1.4826 * np.median(np.abs(m_s - med)))
    med_err = float(np.median(e_s))
    mad_snr = float(mad_scaled / med_err) if med_err > 0.0 else np.nan

    w = 1.0 / (e_s**2)
    w_mean = float(np.sum(w * m_s) / np.sum(w))
    chi2_val = float(np.sum(((m_s - w_mean) / e_s) ** 2))
    dof = n - 1
    chi2_red = float(chi2_val / dof)
    chi2_pval = float(chi2.sf(chi2_val, dof))

    n_faint_5sig = int(np.sum((m_s - med) > 5.0 * e_s))
    max_fade = float(np.max(m_s - med))
    max_bright = float(np.max(med - m_s))

    var_m = float(np.var(m_s, ddof=1))
    if var_m > 0.0:
        eta = float(np.sum(np.diff(m_s) ** 2) / ((n - 1) * var_m))
    else:
        eta = np.nan

    return {
        "n": float(n),
        "baseline_d": baseline,
        "median_mag": med,
        "iqr_mag": iqr,
        "mad_scaled": mad_scaled,
        "median_err": med_err,
        "mad_snr": mad_snr,
        "weighted_mean_mag": w_mean,
        "chi2_red": chi2_red,
        "chi2_pvalue": chi2_pval,
        "n_faint_5sig": float(n_faint_5sig),
        "max_fade_mag": max_fade,
        "max_bright_mag": max_bright,
        "von_neumann_eta": eta,
    }


def is_diurnal_alias(
    freq_inv_day: np.ndarray | float,
    multipliers: tuple[float, ...] = ALIAS_MULTIPLIERS,
    tol_inv_day: float = 0.005,
) -> np.ndarray | bool:
    """Return True where frequency lies within tol_inv_day of k*f_sid or k*f_sol."""
    is_scalar = np.isscalar(freq_inv_day)
    f = np.atleast_1d(np.asarray(freq_inv_day, dtype=np.float64))
    alias = np.zeros(len(f), dtype=bool)
    for k in multipliers:
        alias |= np.abs(f - k * SIDEREAL_FREQ_INV_DAY) < tol_inv_day
        alias |= np.abs(f - k * SOLAR_FREQ_INV_DAY) < tol_inv_day
    if is_scalar:
        return bool(alias[0])
    return alias


def run_lomb_scargle(
    t: np.ndarray,
    mag: np.ndarray,
    magerr: np.ndarray,
    min_period: float = 0.04,
    max_period: float = 100.0,
    samples_per_peak: int = 5,
    return_spectrum: bool = False,
) -> dict[str, object]:
    """Run Astropy Lomb-Scargle periodogram with Baluev FAP and diurnal alias rejection."""
    t_arr = np.asarray(t, dtype=np.float64)
    m_arr = np.asarray(mag, dtype=np.float64)
    e_arr = np.asarray(magerr, dtype=np.float64)

    empty = {
        "ls_best_period": np.nan,
        "ls_max_power": np.nan,
        "ls_fap_baluev": np.nan,
        "ls_is_alias": False,
        "ls_nonalias_period": np.nan,
        "ls_nonalias_power": np.nan,
        "ls_nonalias_fap": np.nan,
        "ls_amp_ptp": np.nan,
    }
    if len(t_arr) < 15 or (np.max(t_arr) - np.min(t_arr)) <= min_period:
        return empty

    ls = LombScargle(t_arr, m_arr, e_arr)
    f_min = 1.0 / max_period
    f_max = 1.0 / min_period
    freq, power = ls.autopower(
        minimum_frequency=f_min,
        maximum_frequency=f_max,
        samples_per_peak=samples_per_peak,
        method="fast",
    )
    if len(freq) == 0:
        return empty

    idx_best = int(np.argmax(power))
    f_best = float(freq[idx_best])
    p_best = float(power[idx_best])
    fap_best = float(ls.false_alarm_probability(p_best, method="baluev"))
    best_is_alias = bool(is_diurnal_alias(f_best))

    non_alias_mask = ~np.asarray(is_diurnal_alias(freq), dtype=bool)
    if np.any(non_alias_mask):
        idx_candidates = np.flatnonzero(non_alias_mask)
        idx_na = int(idx_candidates[np.argmax(power[non_alias_mask])])
        f_na = float(freq[idx_na])
        p_na = float(power[idx_na])
        fap_na = float(ls.false_alarm_probability(p_na, method="baluev"))
        phase_grid = np.linspace(0.0, 1.0, 200)
        model_vals = ls.model(phase_grid / f_na, f_na)
        amp_ptp = float(np.max(model_vals) - np.min(model_vals))
        period_na = 1.0 / f_na
    else:
        period_na = np.nan
        p_na = np.nan
        fap_na = np.nan
        amp_ptp = np.nan

    res: dict[str, object] = {
        "ls_best_period": float(1.0 / f_best),
        "ls_max_power": p_best,
        "ls_fap_baluev": fap_best,
        "ls_is_alias": best_is_alias,
        "ls_nonalias_period": float(period_na),
        "ls_nonalias_power": p_na,
        "ls_nonalias_fap": fap_na,
        "ls_amp_ptp": amp_ptp,
    }
    if return_spectrum:
        res["freq"] = freq
        res["power"] = power
    return res


def _run_bls_regime(
    bls: BoxLeastSquares,
    baseline: float,
    p_min: float,
    p_max: float,
    durations: list[float],
    max_freqs: int = 120000,
) -> dict[str, object]:
    """Evaluate BoxLeastSquares in one period regime with controlled uniform frequency spacing."""
    f_min = 1.0 / p_max
    f_max = 1.0 / p_min
    df = max(1.0 / (5.0 * baseline), (f_max - f_min) / max_freqs)
    freqs = np.arange(f_min, f_max, df, dtype=np.float64)
    if len(freqs) < 5:
        freqs = np.linspace(f_min, f_max, 50, dtype=np.float64)
    periods = 1.0 / freqs

    res = bls.power(periods, np.asarray(durations, dtype=np.float64))
    power = np.asarray(res.power, dtype=np.float64)
    mean_sr = float(np.mean(power))
    std_sr = float(np.std(power))

    non_alias = ~np.asarray(is_diurnal_alias(freqs, multipliers=BLS_ALIAS_MULTIPLIERS), dtype=bool)
    if not np.any(non_alias):
        return {"sde": np.nan}

    idx_cand = np.flatnonzero(non_alias)
    best_idx = int(idx_cand[np.argmax(power[non_alias])])

    best_sr = float(power[best_idx])
    sde = float((best_sr - mean_sr) / std_sr) if std_sr > 0.0 else 0.0
    best_period = float(res.period[best_idx])
    best_dur = float(res.duration[best_idx])
    best_t0 = float(res.transit_time[best_idx])

    stats = bls.compute_stats(best_period, best_dur, best_t0)
    depth_val, depth_err = float(stats["depth"][0]), float(stats["depth"][1])
    depth_snr = float(depth_val / depth_err) if depth_err > 0.0 else np.nan
    odd_val, odd_err = float(stats["depth_odd"][0]), float(stats["depth_odd"][1])
    even_val, even_err = float(stats["depth_even"][0]), float(stats["depth_even"][1])
    comb_err = float(np.hypot(odd_err, even_err))
    odd_even_sig = float(abs(odd_val - even_val) / comb_err) if comb_err > 0.0 else np.nan
    n_in_transit = int(np.sum(bls.transit_mask(bls.t, best_period, best_dur, best_t0)))

    return {
        "period": best_period,
        "duration": best_dur,
        "t0": best_t0,
        "sde": sde,
        "depth_mag": depth_val,
        "depth_err_mag": depth_err,
        "depth_snr": depth_snr,
        "n_in_transit": n_in_transit,
        "odd_depth_mag": odd_val,
        "even_depth_mag": even_val,
        "odd_even_diff_sigma": odd_even_sig,
        "periods_grid": np.asarray(res.period, dtype=np.float64),
        "power_grid": power,
    }


def run_bls_eclipses(
    t: np.ndarray,
    y_rel: np.ndarray,
    magerr: np.ndarray,
    return_spectrum: bool = False,
) -> dict[str, object]:
    """Run two-regime BoxLeastSquares search for eclipses in relative magnitudes.

    Inverts y_rel (-y_rel) when calling Astropy BoxLeastSquares because BLS searches for
    negative flux dips whereas eclipses in magnitudes are positive fades.
    """
    t_arr = np.asarray(t, dtype=np.float64)
    y_arr = np.asarray(y_rel, dtype=np.float64)
    e_arr = np.asarray(magerr, dtype=np.float64)

    empty = {
        "bls_period": np.nan,
        "bls_duration_d": np.nan,
        "bls_t0": np.nan,
        "bls_sde": np.nan,
        "bls_depth_mag": np.nan,
        "bls_depth_err_mag": np.nan,
        "bls_depth_snr": np.nan,
        "bls_n_in_transit": 0,
        "bls_odd_depth_mag": np.nan,
        "bls_even_depth_mag": np.nan,
        "bls_odd_even_diff_sigma": np.nan,
        "bls_regime": "",
    }
    if len(t_arr) < 20:
        return empty
    baseline = float(np.max(t_arr) - np.min(t_arr))
    if baseline < 1.0:
        return empty

    # Negate y_rel so positive magnitude fades become negative box dips for BoxLeastSquares
    bls = BoxLeastSquares(t_arr, -y_arr, e_arr)

    short_res = _run_bls_regime(
        bls,
        baseline=baseline,
        p_min=0.05,
        p_max=0.50,
        durations=[0.003, 0.006, 0.012, 0.025, 0.040],
    )
    med_res = _run_bls_regime(
        bls,
        baseline=baseline,
        p_min=0.50,
        p_max=10.0,
        durations=[0.015, 0.030, 0.060, 0.120, 0.250],
    )

    candidates = []
    if np.isfinite(short_res.get("sde", np.nan)):
        candidates.append(("short", short_res))
    if np.isfinite(med_res.get("sde", np.nan)):
        candidates.append(("medium", med_res))
    if not candidates:
        return empty

    best_label, best = max(candidates, key=lambda kv: float(kv[1]["sde"]))
    out: dict[str, object] = {
        "bls_period": float(best["period"]),
        "bls_duration_d": float(best["duration"]),
        "bls_t0": float(best["t0"]),
        "bls_sde": float(best["sde"]),
        "bls_depth_mag": float(best["depth_mag"]),
        "bls_depth_err_mag": float(best["depth_err_mag"]),
        "bls_depth_snr": float(best["depth_snr"]),
        "bls_n_in_transit": int(best["n_in_transit"]),
        "bls_odd_depth_mag": float(best["odd_depth_mag"]),
        "bls_even_depth_mag": float(best["even_depth_mag"]),
        "bls_odd_even_diff_sigma": float(best["odd_even_diff_sigma"]),
        "bls_regime": best_label,
    }
    if return_spectrum:
        out["short_periods"] = short_res.get("periods_grid")
        out["short_power"] = short_res.get("power_grid")
        out["med_periods"] = med_res.get("periods_grid")
        out["med_power"] = med_res.get("power_grid")
    return out


def ztf_mjd_to_bjd_tdb_mid(
    mjd: np.ndarray,
    exptime_s: np.ndarray | float,
    ra_deg: float,
    dec_deg: float,
) -> np.ndarray:
    """Convert ZTF start-of-exposure UTC MJD stamps to mid-exposure BJD_TDB at Palomar Observatory."""
    mjd_arr = np.asarray(mjd, dtype=np.float64)
    ex = np.broadcast_to(np.asarray(exptime_s, dtype=np.float64), mjd_arr.shape).copy()
    bad_ex = (~np.isfinite(ex)) | (ex < 0.0)
    if np.any(bad_ex):
        ex[bad_ex] = 30.0

    palomar = EarthLocation.of_site("Palomar")
    coord = SkyCoord(ra=float(ra_deg) * u.deg, dec=float(dec_deg) * u.deg, frame="icrs")
    t_mid = Time(mjd_arr + 0.5 * ex / 86400.0, format="mjd", scale="utc", location=palomar)
    ltt = t_mid.light_travel_time(coord, kind="barycentric")
    return np.asarray((t_mid.tdb + ltt).jd, dtype=np.float64)


def minimal_circular_arcs(phases: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return (arc_start, arc_width) in [0, 1) of the shortest circular arc enclosing all phases."""
    p = np.sort(phases, axis=1)
    gaps = np.diff(np.concatenate([p, p[:, :1] + 1.0], axis=1), axis=1)
    k = np.argmax(gaps, axis=1)
    rows = np.arange(p.shape[0])
    n = p.shape[1]
    start = p[rows, (k + 1) % n]
    width = 1.0 - gaps[rows, k]
    return start, width


def refine_eclipse_consistency_interval(
    t_all: np.ndarray,
    y_rel: np.ndarray,
    p_init: float,
    t0_init: float,
    thr: float,
    search_half_cycles: float = 4.0,
    n_grid: int = 80001,
    cluster_half_phase: float = 0.06,
) -> dict[str, float]:
    """Refine eclipse period via minimal-baseline-contamination consistency interval on a fine grid."""
    t_arr = np.asarray(t_all, dtype=np.float64)
    y_arr = np.asarray(y_rel, dtype=np.float64)

    dph_init = ((t_arr - t0_init) / p_init + 0.5) % 1.0 - 0.5
    ecl_mask = (y_arr > thr) & (np.abs(dph_init) <= cluster_half_phase)
    if int(ecl_mask.sum()) < 3:
        ecl_mask = y_arr > thr

    ecl = np.sort(t_arr[ecl_mask])
    base = np.sort(t_arr[np.abs(y_arr) < 0.15])
    baseline = float(np.max(t_arr) - np.min(t_arr))

    f_center = 1.0 / float(p_init)
    freqs = np.linspace(
        f_center - search_half_cycles / baseline,
        f_center + search_half_cycles / baseline,
        n_grid,
        dtype=np.float64,
    )

    nbase = np.empty(len(freqs), dtype=int)
    widths = np.empty(len(freqs), dtype=np.float64)
    t_ref = float(ecl[0])

    for i in range(0, len(freqs), 4000):
        fb = freqs[i : i + 4000]
        ph_e = np.mod(np.outer(fb, ecl - t_ref), 1.0)
        st, wd = minimal_circular_arcs(ph_e)
        ph_b = np.mod(np.outer(fb, base - t_ref), 1.0)
        d = np.mod(ph_b - st[:, None], 1.0)
        nbase[i : i + 4000] = np.sum(d <= wd[:, None], axis=1)
        widths[i : i + 4000] = wd

    nmin = int(nbase.min())
    cand = np.flatnonzero(nbase == nmin)
    ib = int(cand[np.argmin(widths[cand])])
    lo = ib
    while lo - 1 >= 0 and nbase[lo - 1] == nmin:
        lo -= 1
    hi = ib
    while hi + 1 < len(freqs) and nbase[hi + 1] == nmin:
        hi += 1

    p_lo = 1.0 / float(freqs[hi])
    p_hi = 1.0 / float(freqs[lo])
    p_best = 0.5 * (p_lo + p_hi)
    sigma_p = 0.5 * (p_hi - p_lo)

    ph_e_best = np.mod((ecl - t_ref) / p_best, 1.0)[None, :]
    st_b_arr, wd_b_arr = minimal_circular_arcs(ph_e_best)
    st_b = float(st_b_arr[0])
    wd_b = float(wd_b_arr[0])
    phi_mid = (st_b + 0.5 * wd_b) % 1.0
    t0_first = t_ref + phi_mid * p_best
    k_med = int(np.round((float(np.median(ecl)) - t0_first) / p_best))
    t0_mid = float(t0_first + k_med * p_best)

    core_half = float(0.5 * wd_b + 1e-6)
    dphi = ((t_arr - t0_mid) / p_best + 0.5) % 1.0 - 0.5
    in_core = np.abs(dphi) <= core_half
    n_base_core = int(np.sum(in_core & (np.abs(y_arr) < 0.15)))
    n_cap = int(np.sum(in_core & (y_arr > thr)))
    n_tot = int(np.sum(y_arr > thr))

    ang = 2.0 * np.pi * ((ecl - t_ref) / p_best)
    r_stat = float(np.hypot(np.mean(np.cos(ang)), np.mean(np.sin(ang))))

    return {
        "period_d": float(p_best),
        "sigma_period_d": float(sigma_p),
        "period_ci_min_d": float(p_lo),
        "period_ci_max_d": float(p_hi),
        "t0_mid": t0_mid,
        "r_stat": r_stat,
        "core_half_phase": core_half,
        "arc_width_phase": wd_b,
        "core_full_dur_min": float(wd_b * p_best * 1440.0),
        "n_baseline_in_core": n_base_core,
        "n_base_min": nmin,
        "n_faint_captured": n_cap,
        "n_faint_total": n_tot,
    }
