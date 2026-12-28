"""Unclipped ZTF DR light-curve alignment, alias masks, BLS vetoes & Monte Carlo null tests.

Covers empirical traps:
- **Trap #1**: Heteroscedastic faint-limit bright-side error flooring.
- **Trap #2**: Trimmed reduced chi-squared killing 1-frame glints/asteroids.
- **Trap #3 & #6**: Per-``(filtercode, oid)`` quiescent median alignment on unclipped ``catflags == 0``.
- **Trap #4, #12, #14, #15**: Solar/sidereal/rational harmonics + ``k ± m/P_syn`` lunar-beat forest.
- **Trap #17**: Inverted-duty-cycle BLS boxes & ``85 s`` ZTF dither dead-pixel dropouts.
- **Trap #18**: Zero-flat-core geometric permutation test with Phipson & Smyth (2010) p-values.
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import beta as beta_dist

SIDEREAL_FREQ_INV_DAY = 1.002737909350795
SYNODIC_MONTH_D = 29.530588


def align_ztf_per_oid(
    df_ztf: pd.DataFrame,
    *,
    min_oid_epochs: int = 5,
    bands: tuple[str, ...] = ("zg", "zr", "zi"),
) -> tuple[pd.DataFrame, float]:
    """Keep unclipped ``catflags == 0`` and subtract per-``(filtercode, oid)`` median (Trap #3/#6).

    Returns ``(aligned_dataframe, max_same_band_oid_offset_mag)``.
    """
    empty_cols = ["mjd", "mag", "magerr", "y_rel", "filtercode", "oid"]
    if df_ztf is None or len(df_ztf) == 0:
        return pd.DataFrame(columns=empty_cols), 0.0
    df = df_ztf.copy()
    for col in ("mjd", "mag", "magerr", "catflags"):
        df[col] = pd.to_numeric(df[col], errors="coerce") if col in df.columns else np.nan
    ok = (
        np.isfinite(df["mjd"].to_numpy())
        & np.isfinite(df["mag"].to_numpy())
        & np.isfinite(df["magerr"].to_numpy())
        & (df["magerr"].to_numpy() > 0.0)
        & (df["catflags"].fillna(-1).to_numpy() == 0)
    )
    df = df.loc[ok].copy()
    if len(df) == 0:
        return pd.DataFrame(columns=empty_cols), 0.0
    df["filtercode"] = df["filtercode"].astype(str).str.strip().str.lower()
    if "oid" not in df.columns:
        df["oid"] = "0"
    df["oid"] = df["oid"].astype(str).str.strip()
    df = df[df["filtercode"].isin(bands)].copy()
    if len(df) == 0:
        return pd.DataFrame(columns=empty_cols), 0.0

    counts = df.groupby(["filtercode", "oid"])["mag"].transform("size")
    df = df.loc[counts >= int(min_oid_epochs)].copy()
    if len(df) == 0:
        return pd.DataFrame(columns=empty_cols), 0.0

    med_series = df.groupby(["filtercode", "oid"])["mag"].transform("median")
    df["y_rel"] = df["mag"] - med_series

    max_offset = 0.0
    oid_meds = df.groupby(["filtercode", "oid"])["mag"].median().reset_index()
    for _, grp in oid_meds.groupby("filtercode"):
        if len(grp) >= 2:
            span = float(grp["mag"].max() - grp["mag"].min())
            if span > max_offset:
                max_offset = span
    return df.sort_values("mjd").reset_index(drop=True), max_offset


def bright_side_floored_errors(y_rel: np.ndarray, magerr: np.ndarray) -> np.ndarray:
    """Trap #1: floor bright-side (``y_rel < 0``) errors with ``median(magerr)``."""
    y = np.asarray(y_rel, dtype=np.float64)
    e = np.maximum(np.asarray(magerr, dtype=np.float64), 1e-4)
    finite_e = e[np.isfinite(e)]
    if len(finite_e) == 0:
        return e
    med_e = float(np.median(finite_e))
    return np.where(y < 0.0, np.maximum(e, med_e), e)


def compute_trimmed_chi2_red(y_rel: np.ndarray, dy: np.ndarray, *, n_trim: int = 2) -> float:
    """Trap #2: reduced chi-squared after trimming the ``n_trim`` largest squared residuals."""
    y = np.asarray(y_rel, dtype=np.float64)
    e = np.maximum(np.asarray(dy, dtype=np.float64), 1e-4)
    ok = np.isfinite(y) & np.isfinite(e)
    y, e = y[ok], e[ok]
    if len(y) <= max(2, int(n_trim) + 1):
        return float("nan")
    chi2_i = ((y - float(np.median(y))) / e) ** 2
    s = np.sort(chi2_i)
    keep = s[: len(s) - int(n_trim)] if int(n_trim) > 0 else s
    return float(np.sum(keep) / max(1, len(keep) - 1))


def is_lunar_or_diurnal_alias(freqs: np.ndarray, *, tol: float = 0.025) -> np.ndarray:
    """Traps #4, #12, #14 & #15: mask solar/sidereal/rational harmonics and ``k ± m/P_syn`` beats."""
    f = np.asarray(freqs, dtype=np.float64)
    bad = np.zeros_like(f, dtype=bool)
    f_syn = 1.0 / SYNODIC_MONTH_D
    mults = (
        1.0 / 6.0, 0.2, 0.25, 1.0 / 3.0, 0.5, 2.0 / 3.0, 1.0,
        4.0 / 3.0, 1.5, 5.0 / 3.0, 2.0, 2.5, 3.0, 10.0 / 3.0,
        4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0,
    )
    for k in mults:
        hw = min(tol, 0.008) if k >= 4.0 else (min(tol, 0.015) if k < 1.0 else tol)
        bad |= np.abs(f - k) <= hw
        bad |= np.abs(f - k * SIDEREAL_FREQ_INV_DAY) <= hw
    for k in range(1, 11):
        for m in (1, 2):
            for base in (float(k), k * SIDEREAL_FREQ_INV_DAY):
                bad |= np.abs(f - (base - m * f_syn)) <= 0.008
                bad |= np.abs(f - (base + m * f_syn)) <= 0.008
    for m in (3, 4):
        bad |= np.abs(f - (1.0 - m * f_syn)) <= 0.008
        bad |= np.abs(f - (SIDEREAL_FREQ_INV_DAY - m * f_syn)) <= 0.008
    return bad


def periods_agree_with_beat_aliases(p1: float, p2: float, *, tol: float = 0.02) -> bool:
    """Trap #4: check if two band periods agree at ``1×``, ``2×``, ``0.5×``, or ``±1..2 c/d`` beats."""
    try:
        a, b = float(p1), float(p2)
    except (TypeError, ValueError):
        return False
    if not (math.isfinite(a) and math.isfinite(b) and a > 0.0 and b > 0.0):
        return False
    if any(abs(a / b - r) / r <= tol for r in (1.0, 2.0, 0.5)):
        return True
    df = abs(1.0 / a - 1.0 / b)
    return any(abs(df - k) <= tol or abs(df - k * SIDEREAL_FREQ_INV_DAY) <= tol for k in (1.0, 2.0))


def vet_bls_candidate(
    t_days: np.ndarray,
    y_rel: np.ndarray,
    dy: np.ndarray,
    *,
    period_d: float,
    t0_d: float,
    dur_d: float,
    depth_mag: float,
    snr: float,
    min_snr: float = 8.0,
    min_depth_floor: float = 0.08,
    min_nights: int = 3,
) -> dict[str, Any]:
    """Traps #12, #14 & #17: vet a BLS dip for duty cycle, flat core & ``85 s`` dither dropouts."""
    t = np.asarray(t_days, dtype=np.float64)
    y = np.asarray(y_rel, dtype=np.float64)
    e = np.maximum(np.asarray(dy, dtype=np.float64), 1e-4)
    if not (t.ndim == 1 and t.shape == y.shape == e.shape and t.size > 0):
        raise ValueError("BLS input must be three non-empty arrays of the same length")
    if not all(np.isfinite(a).all() for a in (t, y, e)) or np.any(np.asarray(dy, dtype=float) <= 0):
        raise ValueError("BLS input requires finite observations and positive errors")
    if not all(math.isfinite(x) for x in (period_d, t0_d, dur_d, depth_mag, snr, min_snr, min_depth_floor)):
        raise ValueError("BLS parameters must be finite")
    if period_d <= 0 or dur_d <= 0:
        raise ValueError("BLS period and duration must be positive")
    med_dy = max(float(np.median(e)), 0.005)

    ph = ((t - float(t0_d)) / float(period_d) + 0.5) % 1.0 - 0.5
    in_e = np.abs(ph) * float(period_d) <= 0.5 * float(dur_d)
    in_core = np.abs(ph) * float(period_d) <= 0.30 * float(dur_d)
    n_in = int(np.sum(in_e))
    nights = np.floor(t - 0.5).astype(np.int64)
    ng_in = int(len(np.unique(nights[in_e]))) if n_in > 0 else 0
    near_dip4_frac = float(np.sum(y[in_e] >= 4.0 * e[in_e]) / max(1, n_in)) if n_in > 0 else 0.0

    veto = ""
    if float(depth_mag) < max(float(min_depth_floor), 4.0 * med_dy) or float(snr) < float(min_snr):
        veto = "LOW_SNR_OR_SHALLOW"
    elif (float(dur_d) / float(period_d)) > 0.20 or (n_in / max(1, len(t))) > 0.25:
        veto = "TRAP17_INVERTED_DUTY_CYCLE"
    elif ng_in < int(min_nights):
        veto = "FEWER_THAN_3_NIGHTS"
    elif int(np.sum(in_core)) >= 2 and float(np.median(y[in_core])) < max(float(min_depth_floor), 0.25 * float(depth_mag)):
        veto = "TRAP14_FLAT_CORE_CONTRADICTION"
    elif near_dip4_frac < 0.50:
        veto = "TRAP17_DITHER_OR_SPARSE_DIP"
    else:
        dip_idx = np.where(in_e & (y >= 5.0 * e))[0]
        reverted = 0
        for di in dip_idx:
            dt = np.abs(t - t[di])
            if np.any((dt > 1e-5) & (dt <= 0.0028) & (y < 0.10 * max(float(depth_mag), 0.1))):
                reverted += 1
        if len(dip_idx) > 0 and reverted >= max(2, int(0.5 * len(dip_idx))):
            veto = "TRAP17_85S_DITHER_DROPOUT"

    return {
        "valid": veto == "",
        "veto_reason": veto,
        "n_in_eclipse": n_in,
        "n_nights_in": ng_in,
        "duty_cycle": float(dur_d) / float(period_d),
        "near_dip4_frac": near_dip4_frac,
    }


def phipson_smyth_mc_pvalue(hits: int, n_trials: int) -> dict[str, float]:
    """Exact Phipson & Smyth (2010) Monte Carlo p-value and 95% one-sided upper limit."""
    k = max(0, int(hits))
    n = max(1, int(n_trials))
    k = min(k, n)
    p_est = float((k + 1) / (n + 1))
    if k >= n:
        p_ul95 = 1.0
    else:
        p_ul95 = float(beta_dist.ppf(0.95, k + 1, n - k))
    return {"p_est": p_est, "p_ul95_onesided": p_ul95}


def compute_sparse_dip_permutation_pvalue(
    t_days: np.ndarray,
    y_rel: np.ndarray,
    dy: np.ndarray,
    *,
    dep_mag: float,
    dur_d: float,
    n_nights_obs: int,
    n_trials: int = 200,
    seed: int = 42,
    p_min: float = 1.025,
    p_max: float = 30.0,
    exclude_injected_nights: bool = True,
) -> dict[str, Any]:
    """Trap #18 exact zero-flat-core geometric permutation null test for sparse ``1-30 d`` BLS.

    Tests per-star geometric cadence chance alignment conditioned on ``k_dip`` dip nights
    (not a population-wide blind periodogram FAP). When ``exclude_injected_nights=True``
    (default), the flat-core veto timestamps are recomputed dynamically per trial from
    the complement of the chosen permuted dip nights so simulated dips never self-veto.
    """
    t = np.asarray(t_days, dtype=np.float64)
    y = np.asarray(y_rel, dtype=np.float64)
    e = np.maximum(np.asarray(dy, dtype=np.float64), 1e-4)
    ok = np.isfinite(t) & np.isfinite(y) & np.isfinite(e)
    t, y, e = t[ok], y[ok], e[ok]
    n_tr = max(1, int(n_trials))
    if len(t) < 20 or not math.isfinite(dur_d) or dur_d <= 0.0:
        return {"hits": n_tr, "n_trials": n_tr, **phipson_smyth_mc_pvalue(n_tr, n_tr)}

    nights = np.floor(t - 0.5).astype(np.int64)
    uniq_nights = np.unique(nights)
    n_dip4 = int(len(np.unique(nights[y >= 4.0 * e])))
    k_dip = n_dip4 if n_dip4 >= 3 else int(n_nights_obs)
    if k_dip < 3 or len(uniq_nights) < k_dip:
        return {"hits": n_tr, "n_trials": n_tr, **phipson_smyth_mc_pvalue(n_tr, n_tr)}

    need_ng = min(max(3, int(n_nights_obs)), k_dip)
    flat_thr = max(0.08, 0.25 * max(float(dep_mag), 0.15))
    t_flat_fixed = t[y < flat_thr]
    night_idx = np.searchsorted(uniq_nights, nights)
    half_core = 0.30 * float(dur_d)
    night_t = np.array([float(np.median(t[nights == ni])) for ni in uniq_nights], dtype=np.float64)

    rng = np.random.default_rng(int(seed) & 0xFFFFFFFF)
    hits = 0
    for _ in range(n_tr):
        idx = rng.choice(len(night_t), size=k_dip, replace=False)
        td = np.sort(night_t[idx])
        if exclude_injected_nights:
            is_flat_night = np.ones(len(uniq_nights), dtype=bool)
            is_flat_night[idx] = False
            t_flat_trial = t[is_flat_night[night_idx]]
        else:
            t_flat_trial = t_flat_fixed
        found = False
        for i in range(len(td)):
            for j in range(i + 1, len(td)):
                dt = td[j] - td[i]
                if dt < p_min:
                    continue
                k_max = min(15, int(dt / p_min))
                for k in range(1, k_max + 1):
                    p = dt / k
                    if p < p_min or p > p_max:
                        continue
                    ph = ((td - td[i]) / p + 0.5) % 1.0 - 0.5
                    if int(np.sum(np.abs(ph) * p <= 0.5 * float(dur_d))) < need_ng:
                        continue
                    if len(t_flat_trial) > 0:
                        ph_f = ((t_flat_trial - td[i]) / p + 0.5) % 1.0 - 0.5
                        if np.any(np.abs(ph_f) * p <= half_core):
                            continue
                    found = True
                    break
                if found:
                    break
            if found:
                break
        if found:
            hits += 1
    return {"hits": hits, "n_trials": n_tr, **phipson_smyth_mc_pvalue(hits, n_tr)}
