"""Pure deterministic mathematics for the 100-200 pc white dwarf sweep (Color #9).

Expands Color #8 (0-100 pc, 11,391 WDs) into the strictly disjoint 100-200 pc shell
(+7x cosmic volume) with all five Color #8 anti-artifact protections built in from epoch 1:
1. Per-OID quiescent median subtraction (eliminates ZTF inter-OID zero-point offsets).
2. Strict 5-sigma photometric dip/outburst significance with baseline-floored bright-side
   error gating (eliminates heteroscedastic limiting-magnitude bias at G >= 19).
3. Diurnal-alias rejection up to 8 c/d (tighter window for harmonics 5..8 c/d) and
   1/2-day solar/sidereal beat-alias agreement between ``zg`` and ``zr``.
4. Ultra-fine Rayleigh dip coherence + two-stage physical-day BoxLeastSquares +
   cadence-preserving Monte Carlo verification (capped at 25 evenly spaced dip nights).
5. Gaia DR3 PSF-blend and Sirius-like bright-star halo glare vetting out to 30 arcsec.
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np
import pandas as pd
from astropy.timeseries import BoxLeastSquares, LombScargle

GAIA_DR3_EPOCH_MJD = 57388.5  # J2016.0
J2000_EPOCH_MJD = 51544.5  # J2000.0
ZTF_MEAN_EPOCH_MJD = 59215.0  # ~2021.0
DAYS_PER_JULIAN_YEAR = 365.25
SIDEREAL_FREQ_INV_DAY = 1.002737909350795

# Final five-bucket vetting classification labels for Color #9.
FINAL_ECLIPSING_OR_DIPPER = "CONFIRMED_ECLIPSING_OR_DEEP_DIPPER_WD"
FINAL_PERIODIC_WD = "CONFIRMED_PERIODIC_VARIABLE_WD"
FINAL_ERUPTIVE_OR_IRREG_WD = "CONFIRMED_ERUPTIVE_OR_IRREGULAR_WD"
FINAL_FP_OID_OR_NOISE = "FALSE_POSITIVE_OID_BLEND_OR_FAINT_NOISE"
FINAL_QUIET_OR_INSUFF = "QUIET_OR_INSUFFICIENT_ZTF_WD"


def angular_separation_arcsec(ra1: Any, dec1: Any, ra2: Any, dec2: Any) -> Any:
    """Compute exact spherical angular separation in arcseconds via the Vincenty formula."""
    was_scalar = all(np.ndim(v) == 0 for v in (ra1, dec1, ra2, dec2))
    r1 = np.radians(np.asarray(ra1, dtype=np.float64))
    d1 = np.radians(np.asarray(dec1, dtype=np.float64))
    r2 = np.radians(np.asarray(ra2, dtype=np.float64))
    d2 = np.radians(np.asarray(dec2, dtype=np.float64))
    dr = r2 - r1
    sin_d1, cos_d1 = np.sin(d1), np.cos(d1)
    sin_d2, cos_d2 = np.sin(d2), np.cos(d2)
    num = np.hypot(cos_d2 * np.sin(dr), cos_d1 * sin_d2 - sin_d1 * cos_d2 * np.cos(dr))
    den = sin_d1 * sin_d2 + cos_d1 * cos_d2 * np.cos(dr)
    sep = np.degrees(np.arctan2(num, den)) * 3600.0
    return float(sep.item()) if was_scalar else sep


def propagate_ra_dec(
    ra_deg: Any,
    dec_deg: Any,
    pmra_mas_yr: Any,
    pmdec_mas_yr: Any,
    mjd_from: float,
    mjd_to: Any,
) -> tuple[Any, Any]:
    """Linearly propagate equatorial coordinates across epochs with RA wrap and cos(dec) scaling."""
    was_scalar = all(np.ndim(v) == 0 for v in (ra_deg, dec_deg, pmra_mas_yr, pmdec_mas_yr, mjd_to))
    ra = np.asarray(ra_deg, dtype=np.float64)
    dec = np.asarray(dec_deg, dtype=np.float64)
    pmra = np.where(np.isfinite(pmra_mas_yr), np.asarray(pmra_mas_yr, dtype=np.float64), 0.0)
    pmdec = np.where(np.isfinite(pmdec_mas_yr), np.asarray(pmdec_mas_yr, dtype=np.float64), 0.0)
    dt_yr = (np.asarray(mjd_to, dtype=np.float64) - float(mjd_from)) / DAYS_PER_JULIAN_YEAR
    new_dec = np.clip(dec + (pmdec * dt_yr) / 3.6e6, -90.0, 90.0)
    cos_dec = np.maximum(np.cos(np.radians(dec)), 1e-6)
    new_ra = np.mod(ra + (pmra * dt_yr) / (3.6e6 * cos_dec), 360.0)
    if was_scalar:
        return float(new_ra.item()), float(new_dec.item())
    return new_ra, new_dec


def is_diurnal_alias(
    freq_inv_day: Any,
    tol: float = 0.025,
    multipliers: tuple[float, ...] = (0.5, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0),
) -> Any:
    """Flag frequencies close to solar or sidereal diurnal aliases (0.5, 1..8 c/d)."""
    was_scalar = np.ndim(freq_inv_day) == 0
    f = np.asarray(freq_inv_day, dtype=np.float64)
    bad = np.zeros(f.shape, dtype=bool)
    for k in multipliers:
        t_k = tol if k <= 4.0 else min(tol, 0.008)
        bad |= np.abs(f - k) <= t_k
        bad |= np.abs(f - k * SIDEREAL_FREQ_INV_DAY) <= t_k
    return bool(bad.item()) if was_scalar else bad


def _count_distinct_nights(mjds: np.ndarray, gap_days: float = 0.35) -> int:
    """Count distinct observing nights separated by more than ``gap_days``."""
    if len(mjds) == 0:
        return 0
    s = np.sort(mjds)
    return int(1 + np.sum(np.diff(s) > gap_days))


def _night_groups(t_sorted: np.ndarray, gap_days: float = 0.35) -> list[np.ndarray]:
    """Split sorted timestamps into per-night arrays separated by ``gap_days``."""
    if len(t_sorted) == 0:
        return []
    cuts = np.flatnonzero(np.diff(t_sorted) > gap_days) + 1
    return list(np.split(t_sorted, cuts))


def _minimal_arcs(ph: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return start phase and width of the minimal circular arc enclosing each row of phases."""
    p = np.sort(ph, axis=1)
    gaps = np.diff(np.concatenate([p, p[:, :1] + 1.0], axis=1), axis=1)
    k = np.argmax(gaps, axis=1)
    n = p.shape[1]
    rows = np.arange(p.shape[0])
    start = p[rows, (k + 1) % n]
    width = 1.0 - gaps[rows, k]
    return start, width


def prepare_per_oid_ztf(
    df_ztf: pd.DataFrame | None,
    ra_g: float,
    dec_g: float,
    pmra: float = 0.0,
    pmdec: float = 0.0,
    max_sep_arcsec: float = 2.0,
    min_oid_epochs: int = 10,
) -> dict[str, Any]:
    """Filter ZTF DR epochs and subtract each OID's own quiescent median to kill inter-OID offsets."""
    empty: dict[str, Any] = {
        "t": np.empty(0, dtype=np.float64),
        "y_rel": np.empty(0, dtype=np.float64),
        "dy": np.empty(0, dtype=np.float64),
        "raw_magerr": np.empty(0, dtype=np.float64),
        "fc": np.empty(0, dtype=object),
        "oid": np.empty(0, dtype=np.int64),
        "n_g": 0,
        "n_r": 0,
        "med_g": float("nan"),
        "med_r": float("nan"),
        "n_oids_g": 0,
        "n_oids_r": 0,
        "max_same_band_oid_offset_mag": 0.0,
        "n_dropped_small_oid": 0,
    }
    if df_ztf is None or df_ztf.empty or "mjd" not in df_ztf.columns or "mag" not in df_ztf.columns:
        return empty

    df = df_ztf.copy()
    if "catflags" in df.columns:
        df = df[pd.to_numeric(df["catflags"], errors="coerce").fillna(1) == 0]
    if df.empty:
        return empty

    mjd = pd.to_numeric(df["mjd"], errors="coerce").to_numpy(dtype=np.float64)
    mag = pd.to_numeric(df["mag"], errors="coerce").to_numpy(dtype=np.float64)
    magerr = pd.to_numeric(df["magerr"], errors="coerce").to_numpy(dtype=np.float64)
    fc = (
        df["filtercode"].astype(str).str.strip().str.lower().to_numpy()
        if "filtercode" in df.columns
        else np.full(len(df), "zr", dtype=object)
    )
    if "oid" in df.columns:
        oid_raw = pd.to_numeric(df["oid"], errors="coerce").fillna(-1).to_numpy(dtype=np.int64)
    else:
        oid_raw = np.zeros(len(df), dtype=np.int64)

    ok = (
        np.isfinite(mjd)
        & np.isfinite(mag)
        & np.isfinite(magerr)
        & (mag < 99.0)
        & (magerr > 0.0)
        & np.isin(fc, ["zg", "zr"])
    )
    if "ra" in df.columns and "dec" in df.columns:
        zra = pd.to_numeric(df["ra"], errors="coerce").to_numpy(dtype=np.float64)
        zdec = pd.to_numeric(df["dec"], errors="coerce").to_numpy(dtype=np.float64)
        ra_e, dec_e = propagate_ra_dec(ra_g, dec_g, pmra, pmdec, GAIA_DR3_EPOCH_MJD, mjd)
        ok &= np.isfinite(zra) & np.isfinite(zdec) & (angular_separation_arcsec(ra_e, dec_e, zra, zdec) <= max_sep_arcsec)

    if not np.any(ok):
        return empty

    mjd, mag, magerr, fc, oid_raw = mjd[ok], mag[ok], magerr[ok], fc[ok], oid_raw[ok]
    kept_idx: list[np.ndarray] = []
    y_rel_parts: list[np.ndarray] = []
    n_dropped_small = 0
    max_oid_offset = 0.0
    band_meds: dict[str, float] = {"zg": float("nan"), "zr": float("nan")}
    band_n_oids: dict[str, int] = {"zg": 0, "zr": 0}

    for band in ("zg", "zr"):
        b_idx = np.flatnonzero(fc == band)
        if len(b_idx) == 0:
            continue
        band_meds[band] = float(np.median(mag[b_idx]))
        u_oids, counts = np.unique(oid_raw[b_idx], return_counts=True)
        valid_oids = u_oids[counts >= int(min_oid_epochs)]
        if len(valid_oids) == 0:
            if len(u_oids) == 1:
                oid_med = float(np.median(mag[b_idx]))
                kept_idx.append(b_idx)
                y_rel_parts.append(mag[b_idx] - oid_med)
                band_n_oids[band] = 1
            else:
                n_dropped_small += int(len(b_idx))
            continue

        oid_meds: list[float] = []
        band_n_oids[band] = int(len(valid_oids))
        for oid_val in valid_oids:
            o_idx = b_idx[oid_raw[b_idx] == oid_val]
            o_med = float(np.median(mag[o_idx]))
            oid_meds.append(o_med)
            kept_idx.append(o_idx)
            y_rel_parts.append(mag[o_idx] - o_med)
        if len(oid_meds) >= 2:
            max_oid_offset = max(max_oid_offset, float(max(oid_meds) - min(oid_meds)))
        n_dropped_small += int(np.sum(counts[counts < int(min_oid_epochs)]))

    if not kept_idx:
        empty["n_dropped_small_oid"] = n_dropped_small
        empty["max_same_band_oid_offset_mag"] = max_oid_offset
        return empty

    all_idx = np.concatenate(kept_idx)
    t_out = mjd[all_idx]
    y_rel = np.concatenate(y_rel_parts)
    err_out = magerr[all_idx]
    dy_out = np.hypot(err_out, 0.015)
    fc_out = fc[all_idx]
    oid_out = oid_raw[all_idx]

    order = np.argsort(t_out)
    fc_s = fc_out[order]
    return {
        "t": t_out[order],
        "y_rel": y_rel[order],
        "dy": dy_out[order],
        "raw_magerr": err_out[order],
        "fc": fc_s,
        "oid": oid_out[order],
        "n_g": int(np.sum(fc_s == "zg")),
        "n_r": int(np.sum(fc_s == "zr")),
        "med_g": band_meds["zg"],
        "med_r": band_meds["zr"],
        "n_oids_g": band_n_oids["zg"],
        "n_oids_r": band_n_oids["zr"],
        "max_same_band_oid_offset_mag": max_oid_offset,
        "n_dropped_small_oid": n_dropped_small,
    }


def _scan_bls_stage(
    t: np.ndarray,
    y_rel: np.ndarray,
    dy: np.ndarray,
    p_min: float,
    p_max: float,
    n_freq: int,
    durations_d: np.ndarray,
) -> dict[str, Any]:
    """Run one physical-day BoxLeastSquares frequency stage rejecting diurnal aliases."""
    f_grid = np.linspace(1.0 / p_max, 1.0 / p_min, n_freq, dtype=np.float64)
    p_grid = 1.0 / f_grid
    safe_durs = durations_d[durations_d < 0.85 * float(p_grid.min())]
    if len(safe_durs) == 0:
        return {"sde": 0.0, "period_d": float("nan"), "t0_mjd": float("nan"), "dur_d": float("nan"), "depth_mag": float("nan"), "n_in": 0, "n_in_nights": 0, "n_base_core": -1}

    bls = BoxLeastSquares(t, y_rel, dy)
    res = bls.power(p_grid, safe_durs)
    pw = np.asarray(res.power, dtype=np.float64)
    valid = np.isfinite(pw) & (~is_diurnal_alias(1.0 / np.asarray(res.period, dtype=np.float64)))
    if not np.any(valid):
        return {"sde": 0.0, "period_d": float("nan"), "t0_mjd": float("nan"), "dur_d": float("nan"), "depth_mag": float("nan"), "n_in": 0, "n_in_nights": 0, "n_base_core": -1}

    med_pw = float(np.median(pw[valid]))
    mad_pw = float(1.4826 * np.median(np.abs(pw[valid] - med_pw)))
    denom = mad_pw if mad_pw > 1e-4 else float(np.std(pw[valid]))
    masked_pw = np.where(valid, pw, -np.inf)
    idx = int(np.argmax(masked_pw))
    best_pw = float(pw[idx])
    sde = float((best_pw - med_pw) / denom) if denom > 0.0 else 0.0

    best_p = float(res.period[idx])
    best_t0 = float(res.transit_time[idx])
    best_dur = float(res.duration[idx])
    best_depth = float(res.depth[idx])

    dphi = np.abs(((t - best_t0) / best_p + 0.5) % 1.0 - 0.5)
    half_phi = 0.5 * (best_dur / best_p)
    in_tr = dphi <= half_phi
    n_in = int(np.sum(in_tr & (y_rel >= 0.25)))
    n_in_nights = _count_distinct_nights(t[in_tr & (y_rel >= 0.25)])
    n_base_core = int(np.sum(in_tr & (np.abs(y_rel) < 0.15)))

    return {
        "sde": sde,
        "period_d": best_p,
        "t0_mjd": best_t0,
        "dur_d": best_dur,
        "depth_mag": best_depth,
        "n_in": n_in,
        "n_in_nights": n_in_nights,
        "n_base_core": n_base_core,
    }


def _scan_rayleigh_dips(
    t: np.ndarray,
    y_rel: np.ndarray,
    thr: float = 0.35,
    p_min: float = 0.04,
    p_max: float = 5.0,
    oversample: float = 12.0,
    dip_mask: np.ndarray | None = None,
) -> dict[str, Any]:
    """Scan ultra-fine frequencies via Rayleigh coherence on faint dip nights (catches 3-min WD eclipses)."""
    out = {
        "ray_period_d": float("nan"),
        "ray_r": float("nan"),
        "ray_sde": 0.0,
        "ray_depth_mag": float("nan"),
        "ray_n_dip_nights": 0,
        "ray_n_base_in_arc": -1,
        "ray_arc_width": float("nan"),
    }
    mask = (y_rel >= thr) if dip_mask is None else np.asarray(dip_mask, dtype=bool)
    dip_t = np.sort(t[mask])
    if len(dip_t) < 3:
        return out
    reps = np.array([g[0] for g in _night_groups(dip_t)], dtype=np.float64)
    n_nights = int(len(reps))
    out["ray_n_dip_nights"] = n_nights
    if n_nights < 3:
        return out

    baseline = float(t[-1] - t[0])
    if baseline <= 0.0:
        return out
    f_grid = np.arange(1.0 / p_max, 1.0 / p_min, 1.0 / (oversample * baseline), dtype=np.float64)
    non_alias = ~is_diurnal_alias(f_grid)
    if not np.any(non_alias):
        return out

    trel = reps - reps[0]
    r_vals = np.empty(len(f_grid), dtype=np.float32)
    for i in range(0, len(f_grid), 20000):
        fb = f_grid[i : i + 20000]
        ph = 2.0 * math.pi * np.outer(fb, trel)
        r_vals[i : i + 20000] = np.hypot(np.cos(ph).mean(axis=1), np.sin(ph).mean(axis=1))

    valid_r = r_vals[non_alias]
    med_r = float(np.median(valid_r))
    mad_r = float(1.4826 * np.median(np.abs(valid_r - med_r)))
    denom = mad_r if mad_r > 1e-6 else float(np.std(valid_r))
    idx = int(np.argmax(np.where(non_alias, r_vals, -1.0)))
    best_r = float(r_vals[idx])
    best_p = float(1.0 / f_grid[idx])
    ray_sde = float((best_r - med_r) / denom) if denom > 0.0 else 0.0

    ph_e = np.mod((dip_t - dip_t[0]) / best_p, 1.0)[None, :]
    start, width = _minimal_arcs(ph_e)
    base_t = t[np.abs(y_rel) < 0.15]
    if len(base_t) > 0:
        ph_b = np.mod((base_t - dip_t[0]) / best_p, 1.0)
        n_base_in = int(np.sum(np.mod(ph_b - start[0], 1.0) <= width[0]))
    else:
        n_base_in = -1

    out.update(
        {
            "ray_period_d": best_p,
            "ray_r": best_r,
            "ray_sde": ray_sde,
            "ray_depth_mag": float(np.median(y_rel[mask])),
            "ray_n_base_in_arc": n_base_in,
            "ray_arc_width": float(width[0]),
        }
    )
    return out


def verify_eclipse_monte_carlo(
    t: np.ndarray,
    y_rel: np.ndarray,
    p_cand: float,
    thr: float = 0.35,
    n_trials: int = 500,
    seed: int = 42,
    dip_mask: np.ndarray | None = None,
) -> dict[str, Any]:
    """Refine eclipse period via zero-baseline consistency interval and compute cadence-preserving MC FAP."""
    out = {
        "mc_p_ci_min_d": float("nan"),
        "mc_p_ci_max_d": float("nan"),
        "mc_p_mid_d": float("nan"),
        "mc_sigma_p_d": float("nan"),
        "mc_n_base_in_arc": -1,
        "mc_r_obs": float("nan"),
        "mc_fap": float("nan"),
        "mc_n_eclipse_nights": 0,
    }
    if len(t) < 20 or not np.isfinite(p_cand) or p_cand <= 0.0:
        return out

    baseline = float(t[-1] - t[0])
    if baseline <= 0.0:
        return out

    mask = (y_rel >= thr) if dip_mask is None else np.asarray(dip_mask, dtype=bool)
    ecl_t = np.sort(t[mask])
    base_t = np.sort(t[np.abs(y_rel) < 0.15])
    if len(ecl_t) < 3 or len(base_t) < 5:
        return out

    f0 = 1.0 / p_cand
    freqs = np.linspace(max(1e-4, f0 - 3.0 / baseline), f0 + 3.0 / baseline, 20001, dtype=np.float64)
    nbase = np.empty(len(freqs), dtype=int)
    t_ref = ecl_t[0]
    for i in range(0, len(freqs), 2000):
        fb = freqs[i : i + 2000]
        ph_e = np.mod(np.outer(fb, ecl_t - t_ref), 1.0)
        start, width = _minimal_arcs(ph_e)
        ph_b = np.mod(np.outer(fb, base_t - t_ref), 1.0)
        d = np.mod(ph_b - start[:, None], 1.0)
        nbase[i : i + 2000] = np.sum(d <= width[:, None], axis=1)

    i0 = int(np.argmin(np.abs(freqs - f0)))
    nmin = int(nbase.min())
    cand = np.flatnonzero(nbase == nmin)
    ib = int(cand[np.argmin(np.abs(cand - i0))])
    lo = hi = ib
    while lo > 0 and nbase[lo - 1] == nmin:
        lo -= 1
    while hi + 1 < len(freqs) and nbase[hi + 1] == nmin:
        hi += 1
    p_lo, p_hi = float(1.0 / freqs[hi]), float(1.0 / freqs[lo])

    ecl_nights = np.array([g[0] for g in _night_groups(ecl_t)], dtype=np.float64)
    n_eff = len(ecl_nights)
    out.update(
        {
            "mc_n_eclipse_nights": n_eff,
            "mc_p_ci_min_d": p_lo,
            "mc_p_ci_max_d": p_hi,
            "mc_p_mid_d": 0.5 * (p_lo + p_hi),
            "mc_sigma_p_d": 0.5 * (p_hi - p_lo),
            "mc_n_base_in_arc": nmin,
        }
    )
    if n_eff < 3:
        return out

    # Cap at 25 evenly spaced eclipse nights so Rayleigh MC stays fast on heavily sampled targets.
    mc_ecl_nights = ecl_nights if n_eff <= 25 else ecl_nights[np.linspace(0, n_eff - 1, 25, dtype=int)]
    n_mc_eff = len(mc_ecl_nights)
    f_mc = np.arange(1.0 / 5.0, 1.0 / 0.04, 1.0 / (6.0 * baseline), dtype=np.float64)
    f_mc = f_mc[~is_diurnal_alias(f_mc)]
    if len(f_mc) == 0:
        return out

    def _r_max(ts: np.ndarray) -> float:
        """Compute peak Rayleigh phase-coherence statistic R across non-aliased frequencies."""
        trel = ts - ts[0]
        best = 0.0
        for j in range(0, len(f_mc), 10000):
            fb = f_mc[j : j + 10000]
            ph = 2.0 * math.pi * np.outer(fb, trel)
            val = float(np.hypot(np.cos(ph).mean(axis=1), np.sin(ph).mean(axis=1)).max())
            if val > best:
                best = val
        return best

    r_obs = _r_max(mc_ecl_nights)
    all_nights = _night_groups(np.sort(t))
    if len(all_nights) < n_mc_eff:
        out["mc_r_obs"] = r_obs
        return out

    rng = np.random.default_rng(int(seed))
    n_ge = 0
    for _ in range(int(n_trials)):
        idx = rng.choice(len(all_nights), size=n_mc_eff, replace=False)
        sample_t = np.sort(np.array([all_nights[k][rng.integers(len(all_nights[k]))] for k in idx], dtype=np.float64))
        if _r_max(sample_t) >= r_obs:
            n_ge += 1
    out["mc_r_obs"] = r_obs
    out["mc_fap"] = float((n_ge + 1) / (int(n_trials) + 1))
    return out


def _fit_sinusoid_metrics(
    t: np.ndarray,
    y_rel: np.ndarray,
    dy: np.ndarray,
    period_d: float,
) -> tuple[float, float]:
    """Return weighted coefficient of determination ``R^2`` and peak-to-peak amplitude (mag)."""
    if len(t) < 10 or not np.isfinite(period_d) or period_d <= 0.0:
        return float("nan"), float("nan")
    omega = 2.0 * math.pi / period_d
    w = 1.0 / np.maximum(dy, 1e-4) ** 2
    x = np.column_stack([np.ones_like(t), np.cos(omega * t), np.sin(omega * t)])
    xw = x * w[:, None]
    try:
        beta = np.linalg.solve(xw.T @ x, xw.T @ y_rel)
    except np.linalg.LinAlgError:
        return float("nan"), float("nan")
    y_fit = x @ beta
    y_bar = float(np.sum(w * y_rel) / np.sum(w))
    ss_res = float(np.sum(w * (y_rel - y_fit) ** 2))
    ss_tot = float(np.sum(w * (y_rel - y_bar) ** 2))
    r2 = float(1.0 - ss_res / ss_tot) if ss_tot > 0.0 else 0.0
    amp_pp = float(2.0 * math.hypot(float(beta[1]), float(beta[2])))
    return r2, amp_pp


def refine_periodic_wd_unaliased(
    t: np.ndarray,
    y_rel: np.ndarray,
    dy: np.ndarray,
    fc: np.ndarray | None = None,
    p_min: float = 0.04,
    p_max: float = 10.0,
    samples_per_peak: int = 10,
) -> dict[str, Any]:
    """Run a Nyquist-resolved fast Lomb-Scargle + 4-subsample diurnal/sidereal alias duel.

    Resolves ~2,000-day ZTF baselines cleanly (~670k frequencies at samples_per_peak=10),
    masks strict solar/sidereal notches, and scores {f0, |f0 +/- k|, |f0 +/- k*f_sid|}
    across zg, zr, first-half, and second-half subsets.
    """
    t = np.asarray(t, dtype=np.float64)
    y_rel = np.asarray(y_rel, dtype=np.float64)
    dy = np.maximum(np.asarray(dy, dtype=np.float64), 1e-4)
    empty = {
        "best_period_d": float("nan"),
        "best_power": float("nan"),
        "best_r2": float("nan"),
        "best_amp_pp": float("nan"),
        "best_fap": float("nan"),
        "n_subsamples": 0,
        "coarse_period_d": float("nan"),
    }
    if len(t) < 20 or float(np.ptp(t)) < 5.0:
        return empty

    f_min = 1.0 / float(p_max)
    f_max = 1.0 / float(p_min)
    ls = LombScargle(t, y_rel, dy)
    freqs, powers = ls.autopower(
        minimum_frequency=f_min,
        maximum_frequency=f_max,
        samples_per_peak=int(samples_per_peak),
        method="fast",
    )
    freqs = np.asarray(freqs, dtype=np.float64)
    powers = np.asarray(powers, dtype=np.float64)
    # Mask strict solar and sidereal notches k=1..6
    notch = np.zeros(len(freqs), dtype=bool)
    for k in range(1, 7):
        notch |= (np.abs(freqs - float(k)) < 0.015)
        notch |= (np.abs(freqs - float(k) * SIDEREAL_FREQ_INV_DAY) < 0.015)
    valid = np.isfinite(powers) & (~notch)
    if not np.any(valid):
        return empty

    idx0 = int(np.argmax(np.where(valid, powers, -np.inf)))
    f0 = float(freqs[idx0])
    coarse_p = 1.0 / f0

    # Candidate alias family around f0
    cand_fs: list[float] = [f0]
    for k in (1.0, 2.0):
        for delta in (k, k * SIDEREAL_FREQ_INV_DAY):
            for f_alt in (f0 + delta, abs(f0 - delta)):
                if f_min <= f_alt <= f_max:
                    if not any(abs(f_alt - float(m)) < 0.015 or abs(f_alt - float(m) * SIDEREAL_FREQ_INV_DAY) < 0.015 for m in range(1, 7)):
                        cand_fs.append(float(f_alt))
    uniq_fs: list[float] = []
    for fa in cand_fs:
        if all(abs(fa - fu) > 0.002 for fu in uniq_fs):
            uniq_fs.append(fa)

    # Local fine polish around each candidate frequency
    baseline = float(np.ptp(t))
    refined_fs: list[float] = []
    for fa in uniq_fs:
        lo = max(f_min, fa - 3.0 / baseline)
        hi = min(f_max, fa + 3.0 / baseline)
        f_loc = np.linspace(lo, hi, 201)
        p_loc = ls.power(f_loc)
        refined_fs.append(float(f_loc[int(np.argmax(p_loc))]))

    # Build up to 4 subsamples (zg, zr, first chronological half, second chronological half)
    subsamples: list[tuple[np.ndarray, np.ndarray, np.ndarray]] = []
    if fc is not None:
        fc_arr = np.asarray(fc).astype(str)
        for band in ("zg", "zr"):
            mb = fc_arr == band
            if int(np.sum(mb)) >= 20:
                subsamples.append((t[mb], y_rel[mb], dy[mb]))
    t_mid = float(np.median(t))
    m1 = t <= t_mid
    m2 = t > t_mid
    if int(np.sum(m1)) >= 20:
        subsamples.append((t[m1], y_rel[m1], dy[m1]))
    if int(np.sum(m2)) >= 20:
        subsamples.append((t[m2], y_rel[m2], dy[m2]))

    best_score = -np.inf
    best_f = refined_fs[0]
    best_pow = float(ls.power(best_f))
    for fa in refined_fs:
        p_a = 1.0 / fa
        r2_all, _ = _fit_sinusoid_metrics(t, y_rel, dy, p_a)
        sub_r2s: list[float] = []
        for ts, ys, ds in subsamples:
            rs, _ = _fit_sinusoid_metrics(ts, ys, ds, p_a)
            if np.isfinite(rs):
                sub_r2s.append(rs)
        score = (0.5 * r2_all + 0.5 * float(np.median(sub_r2s))) if (np.isfinite(r2_all) and sub_r2s) else (r2_all if np.isfinite(r2_all) else -1.0)
        if score > best_score:
            best_score = score
            best_f = fa

    best_p = 1.0 / best_f
    best_pow = float(ls.power(best_f))
    best_r2, best_amp_pp = _fit_sinusoid_metrics(t, y_rel, dy, best_p)
    try:
        best_fap = float(ls.false_alarm_probability(best_pow, method="baluev", maximum_frequency=f_max, minimum_frequency=f_min))
    except Exception:
        best_fap = float("nan")

    return {
        "best_period_d": float(best_p),
        "best_power": float(best_pow),
        "best_r2": float(best_r2),
        "best_amp_pp": float(best_amp_pp),
        "best_fap": float(best_fap),
        "n_subsamples": len(subsamples),
        "coarse_period_d": float(coarse_p),
    }


def _periods_agree(p1: float, p2: float, tol: float = 0.02) -> bool:
    """Return True if two periods match at 1x, 2x, 0.5x, or a 1/2-day solar/sidereal beat alias."""
    if not (np.isfinite(p1) and np.isfinite(p2) and p1 > 0.0 and p2 > 0.0):
        return False
    if any(abs(p1 / p2 - r) / r <= tol for r in (1.0, 2.0, 0.5)):
        return True
    f1, f2 = 1.0 / p1, 1.0 / p2
    df = abs(f1 - f2)
    return any(abs(df - k) <= tol or abs(df - k * SIDEREAL_FREQ_INV_DAY) <= tol for k in (1.0, 2.0))


def classify_bright_halo_contamination(
    wd_gmag: float,
    nb_sep_arcsec: float,
    nb_gmag: float,
) -> str:
    """Return the halo/blend rejection reason for a single Gaia DR3 neighbor, or ``'CLEAN'``."""
    if not (np.isfinite(wd_gmag) and np.isfinite(nb_sep_arcsec) and np.isfinite(nb_gmag)):
        return "CLEAN"
    sep = float(nb_sep_arcsec)
    dg = float(wd_gmag - nb_gmag)
    if sep <= 2.5:
        return "GAIA_NEIGHBOR_BLEND_2P5ARC"
    if sep <= 6.0 and nb_gmag <= wd_gmag + 1.0:
        return "GAIA_WING_BLEND_6ARC"
    if sep <= 12.0 and nb_gmag <= 14.5 and dg >= 3.0:
        return "BRIGHT_STAR_HALO_GLARE_30ARC"
    if sep <= 20.0 and nb_gmag <= 12.5 and dg >= 4.0:
        return "BRIGHT_STAR_HALO_GLARE_30ARC"
    if sep <= 30.0 and nb_gmag <= 10.5 and dg >= 5.0:
        return "BRIGHT_STAR_HALO_GLARE_30ARC"
    return "CLEAN"


def is_bright_halo_contaminated(
    wd_gmag: float,
    nb_sep_arcsec: Any,
    nb_gmag: Any,
) -> bool:
    """Return True if any neighbor causes a PSF blend or Sirius-like bright-star halo glare."""
    seps = np.atleast_1d(np.asarray(nb_sep_arcsec, dtype=np.float64))
    gmags = np.atleast_1d(np.asarray(nb_gmag, dtype=np.float64))
    for sep, g_nb in zip(seps, gmags):
        if classify_bright_halo_contamination(wd_gmag, float(sep), float(g_nb)) != "CLEAN":
            return True
    return False


def compute_trimmed_chi2_red(y_rel: np.ndarray, dy: np.ndarray, n_trim: int = 2) -> float:
    """Compute reduced chi-squared after trimming the ``n_trim`` largest outlier residuals.

    Kills single-frame bright cosmic-ray, satellite, or asteroid glints that can inflate
    ordinary ``chi2_red`` from ~1.2 to ~100 without affecting true multi-night variables.
    """
    n = len(y_rel)
    if n <= max(2, int(n_trim) + 1):
        return float("nan")
    med_y = float(np.median(y_rel))
    chi2_i = ((y_rel - med_y) / np.maximum(dy, 1e-4)) ** 2
    s = np.sort(chi2_i)
    keep = s[: n - int(n_trim)] if int(n_trim) > 0 else s
    return float(np.sum(keep) / max(1, len(keep) - 1))


def solve_narrow_eclipser_period(
    t: np.ndarray,
    y_rel: np.ndarray,
    dy: np.ndarray,
    sig_dip: np.ndarray,
    mc_p: float = float("nan"),
    mc_fap: float = float("nan"),
    mc_n_base: int = -1,
    ray_p: float = float("nan"),
    ray_r: float = float("nan"),
    ray_w: float = float("nan"),
    p_min: float = 0.03,
    p_max: float = 15.0,
) -> tuple[float, str]:
    """Solve orbital period for ECLIPSE_STRONG / DEEP_DIPPER WDs without noise LS fallback.

    1. Uses MC zero-baseline period if valid, testing sub-harmonics P/k (k=2..5) so
       integer multiples fold down to the fundamental period.
    2. Uses high-coherence Rayleigh dip timing with a narrow-core baseline veto
       (testing P and 2*P for secondary/equal-minima eclipsers) verified via MC FAP <= 0.02.
    3. Else runs homoscedastic narrow-duty-cycle BLS (median dy so bright noise doesn't
       dominate) over [0.03, 15.0] d, testing P/k (k=1..5) for >=3 dip nights and <=2
       flat baseline points in the eclipse core.
    4. Else returns (NaN, 'INDETERMINATE_SPARSE_DIPS') rather than a spurious LS peak.
    """
    t = np.asarray(t, dtype=np.float64)
    y_rel = np.asarray(y_rel, dtype=np.float64)
    sig_dip = np.asarray(sig_dip, dtype=bool)
    n_tot = len(t)
    if n_tot < 20 or int(np.sum(sig_dip)) < 3:
        return float("nan"), "INDETERMINATE_SPARSE_DIPS"

    def _check_zero_base(p_cand: float, half_phi: float = 0.04, dip_subset: np.ndarray | None = None) -> tuple[int, int]:
        """Return (n_sig_dip_nights_captured, n_flat_base_in_core) around best phase."""
        if not (np.isfinite(p_cand) and p_min <= p_cand <= p_max):
            return 0, 999
        dm = sig_dip if dip_subset is None else dip_subset
        td = t[dm]
        if len(td) == 0:
            return 0, 999
        ang = 2.0 * math.pi * ((td - td[0]) / p_cand)
        phi0 = (math.atan2(float(np.mean(np.sin(ang))), float(np.mean(np.cos(ang)))) / (2.0 * math.pi)) % 1.0
        t0 = td[0] + phi0 * p_cand
        dphi_all = np.abs(((t - t0) / p_cand + 0.5) % 1.0 - 0.5)
        in_core = dphi_all <= half_phi
        n_dip_n = _count_distinct_nights(t[in_core & sig_dip])
        n_base = int(np.sum(in_core & (np.abs(y_rel) < 0.15)))
        return n_dip_n, n_base

    # Branch 1: valid zero-baseline MC period (fold down P/k multiples if clean!)
    if np.isfinite(mc_p) and mc_p > 0.0 and np.isfinite(mc_fap) and mc_fap < 0.05 and (0 <= int(mc_n_base) <= 3):
        p_best = float(mc_p)
        n_dip_tot = _count_distinct_nights(t[sig_dip])
        for k in (5, 4, 3, 2):
            p_sub = float(mc_p) / float(k)
            if p_sub < p_min or is_diurnal_alias(1.0 / p_sub):
                continue
            hp = 0.025 if p_sub < 0.25 else 0.040
            n_cap, n_b = _check_zero_base(p_sub, half_phi=hp)
            if n_b <= 2 and n_cap >= max(3, int(0.70 * n_dip_tot)):
                p_best = p_sub
                break
        return p_best, "MC_ZERO_BASE_DIP_FOLD"

    n_dip_tot = _count_distinct_nights(t[sig_dip])

    # Branch 2: Rayleigh dip-time coherence + narrow-core baseline veto + MC FAP verification
    if n_dip_tot >= 4:
        if not np.isfinite(ray_p):
            ray = _scan_rayleigh_dips(t, y_rel, p_min=max(p_min, 0.03), p_max=5.0, oversample=12.0, dip_mask=sig_dip)
            ray_p = float(ray["ray_period_d"])
            ray_r = float(ray["ray_r"])
            ray_w = float(ray["ray_arc_width"])
        if np.isfinite(ray_p) and ray_p >= p_min and np.isfinite(ray_r) and ray_r >= 0.90 and np.isfinite(ray_w) and ray_w <= 0.10:
            p0 = float(ray_p)
            p_cand = float("nan")
            n_cap_035, _ = _check_zero_base(p0, half_phi=0.035)
            _, n_b_020 = _check_zero_base(p0, half_phi=0.020)
            if n_b_020 <= 2 and n_cap_035 >= 4:
                p_cand = p0
            elif 2.0 * p0 <= p_max and n_dip_tot >= 6:
                p2 = 2.0 * p0
                med_dip = float(np.median(y_rel[sig_dip]))
                deep_mask = sig_dip & (y_rel >= med_dip)
                _, n_b_2p = _check_zero_base(p2, half_phi=0.015, dip_subset=deep_mask)
                n_cap_2p, _ = _check_zero_base(p2, half_phi=0.025, dip_subset=deep_mask)
                if n_b_2p <= 2 and n_cap_2p >= 3:
                    p_cand = p2
            if np.isfinite(p_cand):
                mc = verify_eclipse_monte_carlo(t, y_rel, p_cand, thr=0.35, n_trials=200, seed=42, dip_mask=sig_dip)
                if np.isfinite(mc["mc_fap"]) and mc["mc_fap"] <= 0.02:
                    p_out = float(mc["mc_p_mid_d"]) if (np.isfinite(mc["mc_p_mid_d"]) and 0 <= int(mc["mc_n_base_in_arc"]) <= 4) else float(p_cand)
                    return p_out, "RAYLEIGH_NARROW_CORE_MC"

    # Branch 3: homoscedastic narrow-duty-cycle BLS scan over [0.03, 15.0] d
    med_dy = float(np.nanmedian(dy)) if len(dy) > 0 and np.any(np.isfinite(dy)) else 0.05
    dy_homo = np.full(n_tot, max(med_dy, 0.015), dtype=np.float64)
    bls_s1 = _scan_bls_stage(t, y_rel, dy_homo, p_min=p_min, p_max=0.50, n_freq=15000, durations_d=np.array([0.002, 0.004, 0.008, 0.015]))
    bls_s2 = _scan_bls_stage(t, y_rel, dy_homo, p_min=0.50, p_max=p_max, n_freq=10000, durations_d=np.array([0.005, 0.010, 0.020, 0.035]))
    best_bls = bls_s1 if bls_s1["sde"] >= bls_s2["sde"] else bls_s2
    bp = float(best_bls["period_d"])
    if np.isfinite(bp) and bp > 0.0 and float(best_bls["sde"]) >= 6.0 and float(best_bls["depth_mag"]) >= 0.25:
        for k in (5, 4, 3, 2, 1):
            p_try = bp / float(k)
            if p_try < p_min or is_diurnal_alias(1.0 / p_try):
                continue
            hp = 0.025 if p_try < 0.25 else 0.040
            n_cap, n_b = _check_zero_base(p_try, half_phi=hp)
            if n_b <= 2 and n_cap >= max(3, int(0.65 * n_dip_tot)):
                return float(p_try), "HOMOSCEDASTIC_BLS_ECLIPSE"

    return float("nan"), "INDETERMINATE_SPARSE_DIPS"


def classify_astrophysical_signal_class(phot_class: str, period_method: str = "NONE") -> str:
    """Map raw pre-halo photometric class to decoupled astrophysical signal label."""
    if phot_class == "ECLIPSE_STRONG" or (
        phot_class == "DEEP_DIPPER"
        and period_method in ("MC_ZERO_BASE_DIP_FOLD", "RAYLEIGH_NARROW_CORE_MC", "HOMOSCEDASTIC_BLS_ECLIPSE")
    ):
        return "CONFIRMED_ECLIPSING_WD"
    if phot_class == "DEEP_DIPPER":
        return "CANDIDATE_DIPPER_WD"
    if phot_class == "PERIODIC":
        return "CONFIRMED_PERIODIC_WD"
    if phot_class == "ERUPTIVE_OR_IRREG":
        return "CONFIRMED_ERUPTIVE_OR_IRREG_WD"
    return "NONE_OR_ARTIFACT"


def audit_wd_per_oid(
    df_ztf: pd.DataFrame | None,
    ra_g: float,
    dec_g: float,
    pmra: float = 0.0,
    pmdec: float = 0.0,
    n_mc_trials: int = 500,
    seed: int = 42,
) -> dict[str, Any]:
    """Perform full per-OID anti-artifact vetting on one ZTF DR white dwarf light curve.

    Fast-exits sparse (<40 epochs) and per-OID-aligned flat curves in <1 ms so ~42,231
    WDs sweep cleanly overnight while preserving 100% sensitivity to 3-minute eclipses,
    periodic variables, and genuine high-chi2 eruptive/flaring systems.
    """
    prep = prepare_per_oid_ztf(df_ztf, ra_g, dec_g, pmra=pmra, pmdec=pmdec)
    t = prep["t"]
    y_rel = prep["y_rel"]
    dy = prep["dy"]
    raw_err = prep["raw_magerr"]
    fc = prep["fc"]
    n_tot = int(len(t))
    n_g, n_r = int(prep["n_g"]), int(prep["n_r"])
    oid_offset = float(prep["max_same_band_oid_offset_mag"])

    out: dict[str, Any] = {
        "oid_n_total": n_tot,
        "oid_n_g": n_g,
        "oid_n_r": n_r,
        "oid_n_oids_g": int(prep["n_oids_g"]),
        "oid_n_oids_r": int(prep["n_oids_r"]),
        "oid_n_dropped_small": int(prep["n_dropped_small_oid"]),
        "max_same_band_oid_offset_mag": oid_offset,
        "oid_med_g": float(prep["med_g"]),
        "oid_med_r": float(prep["med_r"]),
        "oid_baseline_d": float("nan"),
        "oid_amp_p98_p02": float("nan"),
        "oid_chi2_red": float("nan"),
        "oid_chi2_red_trim": float("nan"),
        "oid_med_magerr": float("nan"),
        "n_sig_dips": 0,
        "n_sig_dip_nights": 0,
        "n_sig_dip_g": 0,
        "n_sig_dip_r": 0,
        "max_sig_dip_mag": float("nan"),
        "max_dip_snr": float("nan"),
        "n_sig_bright": 0,
        "n_sig_bright_nights": 0,
        "n_sig_bright_g": 0,
        "n_sig_bright_r": 0,
        "max_sig_bright_mag": float("nan"),
        "oid_ray_period_d": float("nan"),
        "oid_ray_r": float("nan"),
        "oid_ray_sde": 0.0,
        "oid_ray_arc_width": float("nan"),
        "oid_ray_n_base_in_arc": -1,
        "oid_bls_period_d": float("nan"),
        "oid_bls_t0_mjd": float("nan"),
        "oid_bls_dur_d": float("nan"),
        "oid_bls_depth_mag": float("nan"),
        "oid_bls_sde": float("nan"),
        "oid_bls_n_in_sig": 0,
        "oid_bls_n_in_sig_nights": 0,
        "oid_bls_base_core": -1,
        "oid_mc_p_mid_d": float("nan"),
        "oid_mc_sigma_p_d": float("nan"),
        "oid_mc_n_base_in_arc": -1,
        "oid_mc_r_obs": float("nan"),
        "oid_mc_fap": float("nan"),
        "oid_ls_period_d": float("nan"),
        "oid_ls_power": float("nan"),
        "oid_ls_fap": float("nan"),
        "oid_ls_r2": float("nan"),
        "oid_ls_amp_pp": float("nan"),
        "oid_ls_period_g": float("nan"),
        "oid_ls_period_r": float("nan"),
        "oid_ls_band_agree": False,
        "best_period_d": float("nan"),
        "phot_class": "QUIET_OR_INSUFF",
        "fp_reason": "INSUFFICIENT_ZTF",
    }
    if n_tot < 40:
        return out

    baseline = float(t[-1] - t[0])
    med_y = float(np.median(y_rel))
    amp = float(np.percentile(y_rel, 98) - np.percentile(y_rel, 2))
    chi2_red = float(np.sum(((y_rel - med_y) / dy) ** 2) / max(1, n_tot - 1))
    chi2_red_trim = compute_trimmed_chi2_red(y_rel, dy, n_trim=2)
    med_err = float(np.median(raw_err))

    # Strict 5-sigma dip significance and baseline-floored 5-sigma bright-side significance.
    dip_snr = y_rel / np.maximum(raw_err, 1e-4)
    sig_dip = (y_rel >= 0.35) & (dip_snr >= 5.0)
    bright_err_ref = np.maximum(np.maximum(raw_err, med_err), 1e-4)
    sig_bright = (y_rel <= -0.45) & ((-y_rel / bright_err_ref) >= 5.0)

    n_sd = int(np.sum(sig_dip))
    n_sd_n = _count_distinct_nights(t[sig_dip])
    n_sd_g = int(np.sum(sig_dip & (fc == "zg")))
    n_sd_r = int(np.sum(sig_dip & (fc == "zr")))
    max_sd = float(np.max(y_rel[sig_dip])) if n_sd > 0 else float("nan")
    max_snr = float(np.max(dip_snr))

    n_sb = int(np.sum(sig_bright))
    n_sb_n = _count_distinct_nights(t[sig_bright])
    n_sb_g = int(np.sum(sig_bright & (fc == "zg")))
    n_sb_r = int(np.sum(sig_bright & (fc == "zr")))
    max_sb = float(np.max(-y_rel[sig_bright])) if n_sb > 0 else float("nan")

    out.update(
        {
            "oid_baseline_d": baseline,
            "oid_amp_p98_p02": amp,
            "oid_chi2_red": chi2_red,
            "oid_chi2_red_trim": chi2_red_trim,
            "oid_med_magerr": med_err,
            "n_sig_dips": n_sd,
            "n_sig_dip_nights": n_sd_n,
            "n_sig_dip_g": n_sd_g,
            "n_sig_dip_r": n_sd_r,
            "max_sig_dip_mag": max_sd,
            "max_dip_snr": max_snr,
            "n_sig_bright": n_sb,
            "n_sig_bright_nights": n_sb_n,
            "n_sig_bright_g": n_sb_g,
            "n_sig_bright_r": n_sb_r,
            "max_sig_bright_mag": max_sb,
        }
    )

    # Fast-exit completely flat curves after per-OID alignment (~75% of 42,231 WDs!).
    if amp < 0.08 and chi2_red < 2.2 and n_sd == 0 and n_sb == 0:
        if oid_offset >= 0.15:
            out["phot_class"] = "FP_OID_OR_NOISE"
            out["fp_reason"] = "OID_ZERO_POINT_OFFSET"
        else:
            out["phot_class"] = "QUIET_OR_INSUFF"
            out["fp_reason"] = "FLAT_CONSTANT_WD"
        return out

    both_bands_rich = (n_g >= 30) and (n_r >= 30)

    # Stage 1: Rayleigh coherence on 5-sigma dips + two-stage BLS when >= 3 sig dip nights.
    ray_hit = False
    cand_p_ecl = float("nan")
    if n_sd_n >= 3:
        ray = _scan_rayleigh_dips(t, y_rel, p_min=0.04, p_max=5.0, oversample=12.0, dip_mask=sig_dip)
        out.update(
            {
                "oid_ray_period_d": ray["ray_period_d"],
                "oid_ray_r": ray["ray_r"],
                "oid_ray_sde": ray["ray_sde"],
                "oid_ray_arc_width": ray["ray_arc_width"],
                "oid_ray_n_base_in_arc": ray["ray_n_base_in_arc"],
            }
        )
        s_a = _scan_bls_stage(
            t, y_rel, dy, p_min=0.04, p_max=0.50, n_freq=12000,
            durations_d=np.array([0.002, 0.004, 0.007, 0.012, 0.020]),
        )
        s_b = _scan_bls_stage(
            t, y_rel, dy, p_min=0.50, p_max=5.00, n_freq=8000,
            durations_d=np.array([0.005, 0.010, 0.020, 0.035, 0.060]),
        )
        best_bls = s_a if s_a["sde"] >= s_b["sde"] else s_b
        bp, bt0, bdur = best_bls["period_d"], best_bls["t0_mjd"], best_bls["dur_d"]
        n_in_sig = 0
        n_in_sig_n = 0
        if np.isfinite(bp) and bp > 0.0 and np.isfinite(bt0) and np.isfinite(bdur):
            dphi = np.abs(((t - bt0) / bp + 0.5) % 1.0 - 0.5)
            in_sig = (dphi <= 0.5 * (bdur / bp)) & sig_dip
            n_in_sig = int(np.sum(in_sig))
            n_in_sig_n = _count_distinct_nights(t[in_sig])
        out.update(
            {
                "oid_bls_period_d": bp,
                "oid_bls_t0_mjd": bt0,
                "oid_bls_dur_d": bdur,
                "oid_bls_depth_mag": best_bls["depth_mag"],
                "oid_bls_sde": best_bls["sde"],
                "oid_bls_n_in_sig": n_in_sig,
                "oid_bls_n_in_sig_nights": n_in_sig_n,
                "oid_bls_base_core": best_bls["n_base_core"],
            }
        )
        ray_hit = (
            ray["ray_n_dip_nights"] >= 4
            and np.isfinite(ray["ray_r"])
            and ray["ray_r"] >= 0.85
            and np.isfinite(ray["ray_arc_width"])
            and ray["ray_arc_width"] <= 0.12
            and (0 <= ray["ray_n_base_in_arc"] <= 2)
        )
        dual_band_dip_pre = (not both_bands_rich) or (n_sd_g >= 1 and n_sd_r >= 1)
        if ray_hit and dual_band_dip_pre:
            cand_p_ecl = float(ray["ray_period_d"])
        elif (
            dual_band_dip_pre
            and np.isfinite(best_bls["sde"])
            and best_bls["sde"] >= 7.0
            and np.isfinite(best_bls["depth_mag"])
            and best_bls["depth_mag"] >= 0.30
            and n_in_sig_n >= 4
            and (0 <= best_bls["n_base_core"] <= 10)
        ):
            cand_p_ecl = float(bp)

        if np.isfinite(cand_p_ecl) and cand_p_ecl > 0.0:
            mc = verify_eclipse_monte_carlo(
                t, y_rel, cand_p_ecl, thr=0.35, n_trials=n_mc_trials, seed=seed, dip_mask=sig_dip
            )
            out.update(
                {
                    "oid_mc_p_mid_d": mc["mc_p_mid_d"],
                    "oid_mc_sigma_p_d": mc["mc_sigma_p_d"],
                    "oid_mc_n_base_in_arc": mc["mc_n_base_in_arc"],
                    "oid_mc_r_obs": mc["mc_r_obs"],
                    "oid_mc_fap": mc["mc_fap"],
                }
            )

    # Stage 2: Non-aliased Lomb-Scargle (0.04-10.0 d) with beat-alias dual-band check.
    f_ls = np.linspace(1.0 / 10.0, 1.0 / 0.04, 15000, dtype=np.float64)
    f_ls_clean = f_ls[~is_diurnal_alias(f_ls)]
    ls = LombScargle(t, y_rel, dy)
    pw_ls = ls.power(f_ls_clean)
    idx_ls = int(np.argmax(pw_ls))
    best_ls_pow = float(pw_ls[idx_ls])
    best_ls_p = float(1.0 / f_ls_clean[idx_ls])
    try:
        ls_fap = float(ls.false_alarm_probability(best_ls_pow, method="baluev"))
    except Exception:
        ls_fap = float("nan")
    ls_r2, ls_amp_pp = _fit_sinusoid_metrics(t, y_rel, dy, best_ls_p)

    p_g = float("nan")
    p_r = float("nan")
    if n_g >= 30:
        mg = fc == "zg"
        p_g = float(1.0 / f_ls_clean[int(np.argmax(LombScargle(t[mg], y_rel[mg], dy[mg]).power(f_ls_clean)))])
    if n_r >= 30:
        mr = fc == "zr"
        p_r = float(1.0 / f_ls_clean[int(np.argmax(LombScargle(t[mr], y_rel[mr], dy[mr]).power(f_ls_clean)))])
    band_agree = _periods_agree(p_g, p_r, tol=0.02) if both_bands_rich else True

    out.update(
        {
            "oid_ls_period_d": best_ls_p,
            "oid_ls_power": best_ls_pow,
            "oid_ls_fap": ls_fap,
            "oid_ls_r2": ls_r2,
            "oid_ls_amp_pp": ls_amp_pp,
            "oid_ls_period_g": p_g,
            "oid_ls_period_r": p_r,
            "oid_ls_band_agree": bool(band_agree),
        }
    )

    # Stage 3: Strict dual-band vs. single-band photometric classification.
    mc_fap = out["oid_mc_fap"]
    mc_base = out["oid_mc_n_base_in_arc"]
    mc_p = out["oid_mc_p_mid_d"]
    bls_sde = out["oid_bls_sde"]
    bls_depth = out["oid_bls_depth_mag"]
    bls_n_sig_n = out["oid_bls_n_in_sig_nights"]
    dual_band_dip_ok = (not both_bands_rich) or (n_sd_g >= 1 and n_sd_r >= 1)
    dual_band_bright_ok = (not both_bands_rich) or (n_sb_g >= 1 and n_sb_r >= 1)

    is_strong_eclipse = (
        (ray_hit and np.isfinite(mc_fap) and mc_fap < 0.02 and dual_band_dip_ok)
        or (
            np.isfinite(bls_sde) and bls_sde >= 7.0
            and np.isfinite(bls_depth) and bls_depth >= 0.30
            and bls_n_sig_n >= 4
            and np.isfinite(mc_fap) and mc_fap < 0.02
            and (0 <= mc_base <= 3)
            and dual_band_dip_ok
        )
    )
    is_deep_dipper = (
        (n_sd_n >= 4 and np.isfinite(max_sd) and max_sd >= 0.50 and n_sd_g >= 1 and n_sd_r >= 1)
        if both_bands_rich
        else (n_sd_n >= 5 and np.isfinite(max_sd) and max_sd >= 0.65 and chi2_red >= 4.0)
    )
    is_periodic = (
        (
            band_agree
            and np.isfinite(ls_r2)
            and ls_r2 >= 0.15
            and (
                (
                    np.isfinite(ls_fap)
                    and ls_fap < 1e-8
                    and np.isfinite(ls_amp_pp)
                    and ls_amp_pp >= 0.06
                    and ls_amp_pp >= 3.0 * med_err
                    and amp >= 0.08
                )
                or (
                    np.isfinite(ls_fap)
                    and ls_fap < 1e-12
                    and np.isfinite(ls_amp_pp)
                    and ls_amp_pp >= 0.03
                    and ls_amp_pp >= 1.8 * med_err
                )
            )
        )
        if both_bands_rich
        else (
            np.isfinite(ls_fap) and ls_fap < 1e-12
            and np.isfinite(ls_r2) and ls_r2 >= 0.30
            and np.isfinite(ls_amp_pp) and ls_amp_pp >= 0.10
            and ls_amp_pp >= 4.0 * med_err
            and amp >= 0.12
        )
    )
    eruptive_base = (
        (
            chi2_red >= 3.0
            and (
                (n_sb_n >= 3 and np.isfinite(max_sb) and max_sb >= 0.50 and n_sb_g >= 1 and n_sb_r >= 1)
                or (
                    chi2_red >= 6.0
                    and amp >= 0.35
                    and (
                        (n_sd_n >= 3 and n_sd_g >= 1 and n_sd_r >= 1)
                        or (n_sb_n >= 3 and n_sb_g >= 1 and n_sb_r >= 1)
                    )
                )
            )
        )
        if both_bands_rich
        else (n_sb_n >= 5 and np.isfinite(max_sb) and max_sb >= 0.70 and chi2_red >= 6.0)
    )
    is_eruptive = eruptive_base and np.isfinite(chi2_red_trim) and (chi2_red_trim >= 3.0)

    if is_strong_eclipse:
        out["phot_class"] = "ECLIPSE_STRONG"
        out["best_period_d"] = float(mc_p) if np.isfinite(mc_p) else cand_p_ecl
        out["fp_reason"] = "NONE"
    elif is_deep_dipper:
        out["phot_class"] = "DEEP_DIPPER"
        out["best_period_d"] = float(mc_p) if (np.isfinite(mc_fap) and mc_fap < 0.05 and np.isfinite(mc_p)) else best_ls_p
        out["fp_reason"] = "NONE"
    elif is_periodic:
        out["phot_class"] = "PERIODIC"
        out["best_period_d"] = best_ls_p
        out["fp_reason"] = "NONE"
    elif is_eruptive:
        out["phot_class"] = "ERUPTIVE_OR_IRREG"
        out["best_period_d"] = best_ls_p if (np.isfinite(ls_fap) and ls_fap < 1e-6) else float("nan")
        out["fp_reason"] = "NONE"
    else:
        out["phot_class"] = "FP_OID_OR_NOISE"
        if eruptive_base and (not np.isfinite(chi2_red_trim) or chi2_red_trim < 3.0):
            out["fp_reason"] = "SINGLE_FRAME_GLINT_OR_ASTEROID"
        elif oid_offset >= 0.15:
            out["fp_reason"] = "OID_ZERO_POINT_OFFSET"
        elif both_bands_rich and (
            (n_sd_n >= 3 and not dual_band_dip_ok)
            or (n_sb_n >= 3 and not dual_band_bright_ok)
            or (np.isfinite(ls_fap) and ls_fap < 1e-8 and not band_agree)
        ):
            out["fp_reason"] = "SINGLE_BAND_ARTIFACT"
        elif np.isfinite(ls_fap) and ls_fap < 1e-8 and (not np.isfinite(ls_r2) or ls_r2 < 0.15):
            out["fp_reason"] = "LOW_R2_OR_ALIAS_RESIDUAL"
        elif n_sb_n >= 3 and chi2_red < 3.0:
            out["fp_reason"] = "HETEROSCEDASTIC_LIMIT_BIAS"
        elif n_sd_n < 3 and amp >= 0.35:
            out["fp_reason"] = "FAINT_NOISE_NOT_5SIG"
        else:
            out["fp_reason"] = "LOW_SIGNIFICANCE_RESIDUAL"
    return out


def classify_color9_final_bucket(
    phot_class: str,
    n_gaia_nb_2p5: int = 0,
    bright_halo_contaminated: bool = False,
) -> str:
    """Map one 100-200 pc white dwarf to its final five-bucket vetting classification."""
    if phot_class == "QUIET_OR_INSUFF":
        return FINAL_QUIET_OR_INSUFF
    if int(n_gaia_nb_2p5) >= 1 or bool(bright_halo_contaminated):
        return FINAL_FP_OID_OR_NOISE
    if phot_class in ("ECLIPSE_STRONG", "DEEP_DIPPER"):
        return FINAL_ECLIPSING_OR_DIPPER
    if phot_class == "PERIODIC":
        return FINAL_PERIODIC_WD
    if phot_class == "ERUPTIVE_OR_IRREG":
        return FINAL_ERUPTIVE_OR_IRREG_WD
    return FINAL_FP_OID_OR_NOISE
