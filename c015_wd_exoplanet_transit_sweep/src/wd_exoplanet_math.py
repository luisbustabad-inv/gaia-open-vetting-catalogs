"""Three-engine 1.025-30 d white-dwarf exoplanet transit and long-period variability engine.

Implements:
1. Dense logarithmic homoscedastic BoxLeastSquares (1.025-15.0 d, durations 22-137 min)
2. Exact Dip-Pair Harmonic BLS (1.025-30.0 d, durations 5.8-28.8 min, WD 1856+534 b regime)
3. Homoscedastic RFFT+Lomb-Scargle (1.025-15.0 d, rotators / reflection / ellipsoidal binaries)

All functions are 100% deterministic, offline, free of ``iterrows()``, and preserve 64-bit
integer / string Gaia DR3 ``source_id`` and ZTF ``oid`` identifiers.
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np
import pandas as pd
from astropy.timeseries import BoxLeastSquares, LombScargle

DAYS_PER_JULIAN_YEAR = 365.25
SIDEREAL_FREQ_INV_DAY = 1.002737909350795
GAIA_DR3_EPOCH_MJD = 57388.5
J2000_EPOCH_MJD = 51544.5
SYNODIC_MONTH_D = 29.530588
SAFE_NA_VALUES = ["", "null", "NULL", "nan", "NaN"]

# Final 5-bucket classification constants for Color #15.
BUCKET_STRONG_TRANSIT_OR_ECLIPSER = "STRONG_LONGP_TRANSIT_OR_ECLIPSER"
BUCKET_CAND_TRANSIT_OR_DIPPER = "CANDIDATE_LONGP_TRANSIT_OR_DIPPER"
BUCKET_LONGP_ROTATOR_OR_REFLECTION = "CANDIDATE_LONGP_ROTATOR_OR_REFLECTION"
BUCKET_FP_ALIAS_SUBHARM_OR_BLEND = "FALSE_POSITIVE_ALIAS_SUBHARMONIC_OR_BLEND"
BUCKET_QUIET_LONGP = "QUIET_NO_LONGP_DETECTION"


def _to_float(val: Any) -> float:
    """Convert a scalar value safely to a finite float or NaN."""
    if val is None:
        return float("nan")
    try:
        out = float(val)
    except (TypeError, ValueError):
        return float("nan")
    return out if math.isfinite(out) else float("nan")


def _is_true(val: Any) -> bool:
    """Parse boolean CSV cells safely without pandas FutureWarnings."""
    if isinstance(val, (bool, np.bool_)):
        return bool(val)
    return str(val).strip().lower() in ("true", "1", "1.0")


def classify_vsx_provenance(vsx_name: Any) -> str:
    """Separate independent VSX entries from automated ``Gaia DR2/eDR3/DR3 ...`` copies."""
    if vsx_name is None or (isinstance(vsx_name, float) and not math.isfinite(vsx_name)):
        return "NOT_IN_VSX"
    txt = str(vsx_name).strip()
    if not txt or txt.lower() == "nan":
        return "NOT_IN_VSX"
    low = txt.lower()
    if low.startswith("gaia dr3 ") or low.startswith("gaia dr2 ") or low.startswith("gaia edr3 "):
        return "VSX_GAIA_AUTO"
    return "VSX_INDEPENDENT"


def classify_bright_halo_contamination(wd_gmag: float, nb_sep_arcsec: float, nb_gmag: float) -> str:
    """Classify close PSF blend and bright-star halo glare contamination (Trap #5 gates)."""
    if not (math.isfinite(wd_gmag) and math.isfinite(nb_sep_arcsec) and math.isfinite(nb_gmag)):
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


def is_extended_long_period_alias(periods_d: Any) -> Any:
    """Mask integer-day, low-order rational, and lunar/fortnightly beat aliases in ``1-30 d``.

    Specifically eliminates the sharp ZTF fortnightly lunar-diurnal beat alias at
    ``f = 1 - 2 / P_syn = 0.93227 c/d`` (``P = 1.0726 d``), plus integer subharmonics
    ``1/q`` (``q = 1..30``) and low-order rational ``p/q`` (``q <= 5``) solar and sidereal beats,
    while preserving genuine exoplanet/WD periods such as ``WD 1856+534 b`` (``1.40794 d``).
    """
    was_scalar = np.ndim(periods_d) == 0
    p = np.asarray(periods_d, dtype=np.float64)
    f = np.where(np.isfinite(p) & (p > 0.0), 1.0 / np.where(p > 0.0, p, 1.0), np.nan)
    bad = ~np.isfinite(f)

    for q in range(1, 31):
        val = 1.0 / q
        tol = 0.025 if q == 1 else (0.005 if q <= 5 else (0.003 if q <= 10 else 0.002))
        bad |= (np.abs(f - val) <= tol) | (np.abs(f - val * SIDEREAL_FREQ_INV_DAY) <= tol)

    for q in range(2, 6):
        for p_num in range(2, q):
            val = p_num / q
            if 1.0 / 31.0 <= val <= 1.02:
                bad |= (np.abs(f - val) <= 0.003) | (np.abs(f - val * SIDEREAL_FREQ_INV_DAY) <= 0.003)

    lunar_f = 1.0 / SYNODIC_MONTH_D
    for k in (1, 2, 3, 4):
        bad |= np.abs(f - k * lunar_f) <= 0.0025
        for base in (1.0, SIDEREAL_FREQ_INV_DAY):
            bad |= (np.abs(f - (base - k * lunar_f)) <= 0.0065) | (
                np.abs(f - (base + k * lunar_f)) <= 0.0065
            )
        if k <= 2:
            bad |= (np.abs(f - (0.5 - k * lunar_f)) <= 0.003) | (
                np.abs(f - (0.5 * SIDEREAL_FREQ_INV_DAY - k * lunar_f)) <= 0.003
            )
    return bool(bad) if was_scalar else bad


def propagate_ra_dec(
    ra_deg: Any,
    dec_deg: Any,
    pmra_mas_yr: Any,
    pmdec_mas_yr: Any,
    mjd_from: float,
    mjd_to: Any,
) -> tuple[Any, Any]:
    """Propagate equatorial coordinates linearly using Gaia proper motions (mas/yr)."""
    was_scalar = all(
        np.ndim(v) == 0 for v in (ra_deg, dec_deg, pmra_mas_yr, pmdec_mas_yr, mjd_to)
    )
    ra_arr = np.asarray(ra_deg, dtype=np.float64)
    dec_arr = np.asarray(dec_deg, dtype=np.float64)
    pmra_in = np.asarray(pmra_mas_yr, dtype=np.float64)
    pmdec_in = np.asarray(pmdec_mas_yr, dtype=np.float64)
    pmra_arr = np.where(np.isfinite(pmra_in), pmra_in, 0.0)
    pmdec_arr = np.where(np.isfinite(pmdec_in), pmdec_in, 0.0)
    dt_yr = (np.asarray(mjd_to, dtype=np.float64) - float(mjd_from)) / DAYS_PER_JULIAN_YEAR

    cos_dec = np.clip(np.cos(np.deg2rad(dec_arr)), 1e-6, None)
    dra_deg = (pmra_arr * dt_yr) / (3_600_000.0 * cos_dec)
    ddec_deg = (pmdec_arr * dt_yr) / (3_600_000.0)

    ra_out = (ra_arr + dra_deg) % 360.0
    dec_out = np.clip(dec_arr + ddec_deg, -90.0, 90.0)
    if was_scalar:
        return float(ra_out), float(dec_out)
    return ra_out, dec_out


def angular_sep_arcsec(ra1_deg: Any, dec1_deg: Any, ra2_deg: Any, dec2_deg: Any) -> Any:
    """Compute exact spherical Haversine angular separation in arcseconds."""
    was_scalar = all(np.ndim(v) == 0 for v in (ra1_deg, dec1_deg, ra2_deg, dec2_deg))
    r1 = np.deg2rad(np.asarray(ra1_deg, dtype=np.float64))
    d1 = np.deg2rad(np.asarray(dec1_deg, dtype=np.float64))
    r2 = np.deg2rad(np.asarray(ra2_deg, dtype=np.float64))
    d2 = np.deg2rad(np.asarray(dec2_deg, dtype=np.float64))
    sin_d = np.sin(0.5 * (d2 - d1))
    sin_r = np.sin(0.5 * (r2 - r1))
    a = sin_d * sin_d + np.cos(d1) * np.cos(d2) * sin_r * sin_r
    c = 2.0 * np.arcsin(np.sqrt(np.clip(a, 0.0, 1.0)))
    sep = np.rad2deg(c) * 3600.0
    return float(sep) if was_scalar else sep


def compute_trimmed_chi2_red(y_rel: np.ndarray, dy: np.ndarray, n_trim: int = 2) -> float:
    """Compute reduced chi-squared after trimming the ``n_trim`` largest squared residuals."""
    y = np.asarray(y_rel, dtype=np.float64)
    e = np.maximum(np.asarray(dy, dtype=np.float64), 1e-4)
    ok = np.isfinite(y) & np.isfinite(e)
    y, e = y[ok], e[ok]
    n = len(y)
    if n <= max(2, int(n_trim) + 1):
        return float("nan")
    med_y = float(np.median(y))
    chi2_i = ((y - med_y) / e) ** 2
    s = np.sort(chi2_i)
    keep = s[: n - int(n_trim)] if int(n_trim) > 0 else s
    return float(np.sum(keep) / max(1, len(keep) - 1))


def is_long_period_alias(freqs: np.ndarray) -> np.ndarray:
    """Mask narrow ZTF diurnal, sub-diurnal rational, and lunar synodic aliases in ``[1/30, 1.0]`` c/d."""
    f = np.asarray(freqs, dtype=np.float64)
    bad = (np.abs(f - 1.0) <= 0.025) | (np.abs(f - SIDEREAL_FREQ_INV_DAY) <= 0.025)
    for k in (1.0 / 6.0, 1.0 / 5.0, 1.0 / 4.0, 1.0 / 3.0, 0.5, 2.0 / 3.0, 3.0 / 4.0, 4.0 / 5.0):
        bad |= (np.abs(f - k) <= 0.004) | (np.abs(f - k * SIDEREAL_FREQ_INV_DAY) <= 0.004)
    lunar_f = 1.0 / SYNODIC_MONTH_D
    bad |= (np.abs(f - lunar_f) <= 0.003) | (np.abs(f - 2.0 * lunar_f) <= 0.003)
    bad |= np.abs(f - (1.0 - lunar_f)) <= 0.008
    return bad


def periods_agree_with_alias(p1: float, p2: float, tol: float = 0.02) -> bool:
    """Return True when two periods agree directly, by a factor of 2, or via 1/2-d sidereal beats."""
    if not (math.isfinite(p1) and math.isfinite(p2) and p1 > 0.0 and p2 > 0.0):
        return False
    ratio = p1 / p2
    if any(abs(ratio - r) / r <= tol for r in (1.0, 2.0, 0.5)):
        return True
    df = abs(1.0 / p1 - 1.0 / p2)
    return any(abs(df - k) <= tol or abs(df - k * SIDEREAL_FREQ_INV_DAY) <= tol for k in (1.0, 2.0))


def _fit_sinusoid_amp(t: np.ndarray, y: np.ndarray, dy: np.ndarray, freq_cd: float) -> float:
    """Fit ``c0 + A cos(2 pi f t) + B sin(2 pi f t)`` and return semi-amplitude."""
    if len(t) < 5 or not math.isfinite(freq_cd) or freq_cd <= 0.0:
        return float("nan")
    w = 2.0 * np.pi * freq_cd
    X = np.column_stack([np.ones_like(t), np.cos(w * t), np.sin(w * t)])
    sw = 1.0 / np.maximum(dy, 1e-4)
    try:
        beta = np.linalg.lstsq(X * sw[:, None], y * sw, rcond=None)[0]
    except np.linalg.LinAlgError:
        return float("nan")
    return float(math.hypot(float(beta[1]), float(beta[2])))


def _rfft_ls_peak(
    t: np.ndarray,
    y: np.ndarray,
    dy_hom: np.ndarray,
    f_min: float,
    f_max: float,
    dt_bin: float = 0.25,
    *,
    mask_aliases: bool = True,
    n_peaks: int = 20,
) -> tuple[float, float, float]:
    """Pre-screen ``[f_min, f_max]`` via zero-padded ``rfft`` and refine top peaks with exact LS."""
    if len(t) < 10 or float(np.std(y)) <= 0.0:
        return float("nan"), float("nan"), float("nan")
    t_rel = t - t[0]
    baseline = float(t_rel[-1])
    if baseline <= 0.0:
        return float("nan"), float("nan"), float("nan")

    n_bins = int(np.ceil(baseline / dt_bin)) + 1
    n_fft = 1 << max(8, (n_bins - 1).bit_length())
    grid = np.zeros(n_fft, dtype=np.float32)
    idx_b = np.clip(np.round(t_rel / dt_bin).astype(np.int64), 0, n_fft - 1)
    np.add.at(grid, idx_b, (y - float(np.median(y))).astype(np.float32))
    spec = np.abs(np.fft.rfft(grid)) ** 2
    freqs_r = np.fft.rfftfreq(n_fft, d=dt_bin)

    m_band = (freqs_r >= f_min) & (freqs_r <= f_max)
    if mask_aliases:
        m_band &= ~is_long_period_alias(freqs_r)
    if not np.any(m_band):
        return float("nan"), float("nan"), float("nan")

    f_sub = freqs_r[m_band]
    s_sub = spec[m_band]
    k_cand = min(len(s_sub), max(n_peaks * 3, 40))
    if k_cand == len(s_sub):
        top_idx = np.argsort(s_sub)[::-1]
    else:
        top_idx = np.argpartition(s_sub, -k_cand)[-k_cand:]
        top_idx = top_idx[np.argsort(s_sub[top_idx])[::-1]]

    min_sep = max(0.004, 2.0 / baseline)
    cand_f: list[float] = []
    for i in top_idx:
        fi = float(f_sub[i])
        if all(abs(fi - prev) > min_sep for prev in cand_f):
            cand_f.append(fi)
        if len(cand_f) >= n_peaks:
            break
    if not cand_f:
        return float("nan"), float("nan"), float("nan")

    df_ref = 1.0 / (baseline * 8.0)
    f_ref = np.concatenate([
        np.linspace(max(f_min, cf - 6.0 * df_ref), min(f_max, cf + 6.0 * df_ref), 25)
        for cf in cand_f
    ])
    if mask_aliases:
        f_ref = f_ref[~is_long_period_alias(f_ref)]
    if len(f_ref) == 0:
        return float("nan"), float("nan"), float("nan")

    ls = LombScargle(t, y, dy_hom, nterms=1)
    p_ref = ls.power(f_ref)
    best_i = int(np.argmax(p_ref))
    best_f = float(f_ref[best_i])
    best_p = float(p_ref[best_i])
    try:
        fap = float(ls.false_alarm_probability(best_p, minimum_frequency=f_min, maximum_frequency=f_max))
        log10_fap = float(math.log10(max(fap, 1e-300))) if math.isfinite(fap) else float("nan")
    except Exception:
        log10_fap = float("nan")
    return best_f, best_p, log10_fap


def _eval_bls_candidate(
    t: np.ndarray,
    y_neg: np.ndarray,
    is_g: np.ndarray,
    is_r: np.ndarray,
    sigma_hom: float,
    period_d: float,
    t0_d: float,
    dur_d: float,
) -> tuple[float, float, int, int, int, int, float]:
    """Compute exact homoscedastic box SNR, depth, band/night counts, and LONO SNR."""
    if len(t) < 10 or period_d <= 0.0:
        return 0.0, 0.0, 0, 0, 0, 0, 0.0
    phase = ((t - t0_d + 0.5 * period_d) % period_d) - 0.5 * period_d
    in_tr = np.abs(phase) <= 0.5 * dur_d
    n_in = int(np.sum(in_tr))
    n_out = int(len(t) - n_in)
    n_in_g = int(np.sum(in_tr & is_g))
    n_in_r = int(np.sum(in_tr & is_r))
    nights = np.floor(t).astype(np.int64)
    n_nights = int(len(np.unique(nights[in_tr]))) if n_in else 0
    if n_in < 2 or n_out < 5:
        return 0.0, 0.0, n_in, n_in_g, n_in_r, n_nights, 0.0

    depth = float(np.median(y_neg[~in_tr]) - np.mean(y_neg[in_tr]))
    err_depth = sigma_hom * math.sqrt(1.0 / n_in + 1.0 / n_out)
    snr = depth / max(err_depth, 1e-6)

    snr_lono = 0.0
    if n_nights >= 2:
        vals, cnts = np.unique(nights[in_tr], return_counts=True)
        worst_night = int(vals[int(np.argmax(cnts))])
        keep = nights != worst_night
        in_k = in_tr[keep]
        n_ik = int(np.sum(in_k))
        n_ok = int(np.sum(~in_k))
        if n_ik >= 1 and n_ok >= 5:
            dep_k = float(np.median(y_neg[keep][~in_k]) - np.mean(y_neg[keep][in_k]))
            err_k = sigma_hom * math.sqrt(1.0 / n_ik + 1.0 / n_ok)
            snr_lono = dep_k / max(err_k, 1e-6)

    return float(snr), float(depth), n_in, n_in_g, n_in_r, n_nights, float(snr_lono)


def _select_best_bls_peak(
    t: np.ndarray,
    y_neg: np.ndarray,
    is_g: np.ndarray,
    is_r: np.ndarray,
    sigma_hom: float,
    bls_res: Any,
    min_df: float = 0.005,
    top_k: int = 5,
) -> tuple[float, float, float, float, float, int, int, int, int, float] | None:
    """Select the strongest multi-night dual-band BLS peak by ``(n_nights>=2, both_bands, lono, snr)``."""
    pow_arr = np.asarray(bls_res.power, dtype=np.float64)
    if len(pow_arr) == 0 or not np.any(np.isfinite(pow_arr)):
        return None
    pow_clean = np.where(np.isfinite(pow_arr), pow_arr, -1e9)
    k_scan = min(len(pow_clean), 200)
    cand_idx = np.argpartition(pow_clean, -k_scan)[-k_scan:]
    cand_idx = cand_idx[np.argsort(pow_clean[cand_idx])[::-1]]

    chosen: list[int] = []
    chosen_f: list[float] = []
    for ci in cand_idx:
        p_ci = float(bls_res.period[ci])
        if p_ci <= 0.0:
            continue
        f_ci = 1.0 / p_ci
        if all(abs(f_ci - pf) >= min_df for pf in chosen_f):
            chosen.append(int(ci))
            chosen_f.append(f_ci)
        if len(chosen) >= top_k:
            break

    best_score = (-1, -1, -1e9, -1e9)
    best_out = None
    for bi in chosen:
        b_per = float(bls_res.period[bi])
        b_t0 = float(bls_res.transit_time[bi])
        b_dur = float(bls_res.duration[bi])
        b_snr_raw = float(bls_res.power[bi])
        snr, depth, n_in, n_in_g, n_in_r, n_nights, snr_lono = _eval_bls_candidate(
            t, y_neg, is_g, is_r, sigma_hom, b_per, b_t0, b_dur
        )
        both_bands = 1 if (n_in_g >= 1 and n_in_r >= 1) else 0
        score = (1 if n_nights >= 2 else 0, both_bands, snr_lono, max(snr, b_snr_raw))
        if score > best_score:
            best_score = score
            best_out = (b_per, b_t0, b_dur, float(b_snr_raw), depth, n_in, n_in_g, n_in_r, n_nights, snr_lono)
    return best_out


def _build_dip_pair_periods(
    t: np.ndarray,
    y_rel: np.ndarray,
    dip4_mask: np.ndarray,
    p_min: float = 1.025,
    p_max: float = 30.0,
    max_nights: int = 15,
    max_periods: int = 60_000,
) -> np.ndarray:
    """Build exact harmonic trial periods ``dt / k`` from pairs of the deepest dip nights."""
    t_d = t[dip4_mask]
    y_d = y_rel[dip4_mask]
    if len(t_d) < 2:
        return np.array([], dtype=np.float64)

    nights = np.floor(t_d).astype(np.int64)
    uniq_n = np.unique(nights)
    if len(uniq_n) < 2:
        return np.array([], dtype=np.float64)

    # Collapse each dip night to (median_mjd, max_depth) and keep the deepest max_nights.
    night_info = [
        (float(np.median(t_d[nights == ng])), float(np.max(y_d[nights == ng])))
        for ng in uniq_n
    ]
    night_info.sort(key=lambda pair: pair[1], reverse=True)
    kept = night_info[:max_nights]
    kept.sort(key=lambda pair: pair[0])

    parts: list[np.ndarray] = []
    total_raw = 0
    # Prioritize deeper pairs first if we ever need to cap at max_periods.
    pair_list = []
    for i in range(len(kept)):
        for j in range(i + 1, len(kept)):
            dt = kept[j][0] - kept[i][0]
            if dt >= p_min:
                pair_list.append((kept[i][1] + kept[j][1], dt))
    pair_list.sort(key=lambda x: x[0], reverse=True)

    for _, dt in pair_list:
        k_min = max(1, int(math.floor(dt / p_max)))
        k_max = int(math.ceil(dt / p_min))
        ks = np.arange(k_min, k_max + 1, dtype=np.float64)
        ps = dt / ks
        ps = ps[(ps >= p_min) & (ps <= p_max)]
        if len(ps) > 0:
            ps = ps[~is_long_period_alias(1.0 / ps)]
        if len(ps) > 0:
            parts.append(ps)
            total_raw += len(ps)
            if total_raw >= max_periods * 2:
                break

    if not parts:
        return np.array([], dtype=np.float64)
    periods = np.unique(np.round(np.concatenate(parts), 6))
    if len(periods) > max_periods:
        idx = np.linspace(0, len(periods) - 1, max_periods, dtype=np.int64)
        periods = periods[idx]
    return periods


def analyze_wd_exoplanet_and_long_period(
    df_ztf: pd.DataFrame | None,
    ra_g: float,
    dec_g: float,
    pmra: float,
    pmdec: float,
    *,
    max_sep_arcsec: float = 2.0,
    n_bls_periods: int = 100_000,
) -> dict[str, Any]:
    """Run 3-engine ``1.025-30 d`` exoplanet-transit and long-period search on one ZTF WD curve."""
    empty: dict[str, Any] = {
        "n_ztf_tot": 0,
        "n_ztf_g": 0,
        "n_ztf_r": 0,
        "baseline_yr": float("nan"),
        "max_oid_offset_mag": 0.0,
        "chi2_trim_comb": float("nan"),
        "chi2_trim_min_dual": float("nan"),
        "n_dip4_tot": 0,
        "n_dip4_g": 0,
        "n_dip4_r": 0,
        "n_dip4_nights": 0,
        "n_dip5_tot": 0,
        "n_dip5_g": 0,
        "n_dip5_r": 0,
        "n_dip5_nights": 0,
        "max_dip_mag_1st": float("nan"),
        "max_dip_mag_3rd": float("nan"),
        "max_bright_mag_3rd": float("nan"),
        "bls_period_d": float("nan"),
        "bls_t0_mjd": float("nan"),
        "bls_dur_d": float("nan"),
        "bls_snr": float("nan"),
        "bls_depth_mag": float("nan"),
        "bls_n_in": 0,
        "bls_n_in_g": 0,
        "bls_n_in_r": 0,
        "bls_n_nights": 0,
        "bls_snr_lono": float("nan"),
        "exo_n_trial_periods": 0,
        "exo_period_d": float("nan"),
        "exo_t0_mjd": float("nan"),
        "exo_dur_min": float("nan"),
        "exo_snr": float("nan"),
        "exo_depth_mag": float("nan"),
        "exo_n_in": 0,
        "exo_n_in_g": 0,
        "exo_n_in_r": 0,
        "exo_n_nights": 0,
        "exo_snr_lono": float("nan"),
        "ls_period_d": float("nan"),
        "ls_power": float("nan"),
        "ls_log10_fap": float("nan"),
        "ls_amp_mag": float("nan"),
        "ls_dual_agree": False,
    }
    if df_ztf is None or df_ztf.empty or not {"mjd", "mag", "magerr", "filtercode"}.issubset(df_ztf.columns):
        return empty

    df = df_ztf.copy()
    if "catflags" in df.columns:
        df = df[pd.to_numeric(df["catflags"], errors="coerce") == 0].copy()
    df["filtercode"] = df["filtercode"].astype(str).str.strip()
    df = df[df["filtercode"].isin(["zg", "zr"])].copy()
    for col in ("mjd", "mag", "magerr"):
        df[col] = pd.to_numeric(df[col], errors="coerce")
    df = df[
        np.isfinite(df["mjd"])
        & np.isfinite(df["mag"])
        & np.isfinite(df["magerr"])
        & (df["mag"] < 99.0)
        & (df["magerr"] > 0.0)
    ].copy()
    if df.empty:
        return empty

    if {"ra", "dec"}.issubset(df.columns):
        ra_pts = pd.to_numeric(df["ra"], errors="coerce").to_numpy(dtype=np.float64)
        dec_pts = pd.to_numeric(df["dec"], errors="coerce").to_numpy(dtype=np.float64)
        ra_exp, dec_exp = propagate_ra_dec(
            float(ra_g), float(dec_g), float(pmra), float(pmdec), GAIA_DR3_EPOCH_MJD, df["mjd"].to_numpy(dtype=np.float64)
        )
        ok_pos = np.isfinite(ra_pts) & np.isfinite(dec_pts)
        sep = np.where(ok_pos, angular_sep_arcsec(ra_pts, dec_pts, ra_exp, dec_exp), 999.0)
        df = df[sep <= float(max_sep_arcsec)].copy()
        if df.empty:
            return empty

    if "oid" not in df.columns:
        df["oid"] = "0"
    oid_s = df["oid"].astype(str).str.strip()
    df["oid_key"] = oid_s
    grp_n = df.groupby(["filtercode", "oid_key"])["mag"].transform("size")
    df = df[grp_n >= 5].copy()
    if df.empty:
        return empty

    max_oid_offset = 0.0
    for band in ("zg", "zr"):
        sb = df[df["filtercode"] == band]
        if sb.empty:
            continue
        meds = sb.groupby("oid_key")["mag"].median().to_numpy(dtype=np.float64)
        if len(meds) >= 2:
            max_oid_offset = max(max_oid_offset, float(np.max(meds) - np.min(meds)))

    df["y_rel"] = df["mag"] - df.groupby(["filtercode", "oid_key"])["mag"].transform("median")
    df = df.sort_values("mjd").reset_index(drop=True)

    t = df["mjd"].to_numpy(dtype=np.float64)
    y = df["y_rel"].to_numpy(dtype=np.float64)
    dy = df["magerr"].to_numpy(dtype=np.float64)
    is_g = (df["filtercode"] == "zg").to_numpy(dtype=bool)
    is_r = (df["filtercode"] == "zr").to_numpy(dtype=bool)
    n_tot, n_g, n_r = int(len(t)), int(np.sum(is_g)), int(np.sum(is_r))
    baseline_d = float(t[-1] - t[0]) if n_tot >= 2 else 0.0

    # Clean dip audit (4-sigma and 5-sigma faint excursions).
    # Guard against Trap #12: deep transits inflate raw magerr at minimum light, so also accept
    # deep excursions (>= 0.45 mag) that are >= 5 sigma relative to the quiescent median error.
    sigma_hom = max(float(np.median(dy)), 0.015)
    snr_faint = y / np.maximum(dy, 1e-4)
    snr_hom = y / sigma_hom
    dip4_mask = ((y >= 0.25) & (snr_faint >= 4.0)) | ((y >= 0.45) & (snr_hom >= 5.0))
    dip5_mask = ((y >= 0.30) & (snr_faint >= 5.0)) | ((y >= 0.60) & (snr_hom >= 6.0))
    nights_all = np.floor(t).astype(np.int64)

    c2t_comb = compute_trimmed_chi2_red(y, dy, n_trim=2)
    c2t_g = compute_trimmed_chi2_red(y[is_g], dy[is_g], n_trim=2) if n_g >= 15 else float("nan")
    c2t_r = compute_trimmed_chi2_red(y[is_r], dy[is_r], n_trim=2) if n_r >= 15 else float("nan")
    c2t_min_dual = float(min(c2t_g, c2t_r)) if (math.isfinite(c2t_g) and math.isfinite(c2t_r)) else float("nan")

    if n_tot >= 10:
        sy = np.sort(y)
        max_dip_1st = float(sy[-1])
        max_dip_3rd = float(sy[-3])
        max_bright_3rd = float(-sy[2])
    else:
        max_dip_1st = float("nan")
        max_dip_3rd = float("nan")
        max_bright_3rd = float("nan")

    out = dict(empty)
    out.update({
        "n_ztf_tot": n_tot,
        "n_ztf_g": n_g,
        "n_ztf_r": n_r,
        "baseline_yr": baseline_d / DAYS_PER_JULIAN_YEAR,
        "max_oid_offset_mag": max_oid_offset,
        "chi2_trim_comb": c2t_comb,
        "chi2_trim_min_dual": c2t_min_dual,
        "n_dip4_tot": int(np.sum(dip4_mask)),
        "n_dip4_g": int(np.sum(dip4_mask & is_g)),
        "n_dip4_r": int(np.sum(dip4_mask & is_r)),
        "n_dip4_nights": int(len(np.unique(nights_all[dip4_mask]))) if np.any(dip4_mask) else 0,
        "n_dip5_tot": int(np.sum(dip5_mask)),
        "n_dip5_g": int(np.sum(dip5_mask & is_g)),
        "n_dip5_r": int(np.sum(dip5_mask & is_r)),
        "n_dip5_nights": int(len(np.unique(nights_all[dip5_mask]))) if np.any(dip5_mask) else 0,
        "max_dip_mag_1st": max_dip_1st,
        "max_dip_mag_3rd": max_dip_3rd,
        "max_bright_mag_3rd": max_bright_3rd,
    })

    if n_tot < 40 or baseline_d <= 15.0 or float(np.std(y)) <= 0.0:
        return out

    sigma_hom = max(float(np.median(dy)), 0.015)
    dy_hom = np.full_like(y, sigma_hom)
    y_neg = -np.clip(y, -0.5, 4.0)
    bls = BoxLeastSquares(t, y_neg, dy_hom)

    # Engine 1: Dense logarithmic homoscedastic BLS (1.025 - 15.0 d, wide detached eclipses 22-137 min).
    periods_log = np.geomspace(1.025, 15.0, int(n_bls_periods))
    periods_log = periods_log[~is_long_period_alias(1.0 / periods_log)]
    if len(periods_log) > 0:
        durs_wide = np.array([0.015, 0.030, 0.055, 0.095], dtype=np.float64)
        bls_res = bls.power(periods_log, durs_wide, objective="snr")
        best_wide = _select_best_bls_peak(t, y_neg, is_g, is_r, sigma_hom, bls_res, min_df=0.005, top_k=5)
        if best_wide is not None:
            b_per, b_t0, b_dur, b_snr, b_dep, n_in, n_ig, n_ir, n_ng, s_lono = best_wide
            out.update({
                "bls_period_d": b_per,
                "bls_t0_mjd": b_t0,
                "bls_dur_d": b_dur,
                "bls_snr": b_snr,
                "bls_depth_mag": b_dep,
                "bls_n_in": n_in,
                "bls_n_in_g": n_ig,
                "bls_n_in_r": n_ir,
                "bls_n_nights": n_ng,
                "bls_snr_lono": s_lono,
            })

    # Engine 2: Exact Dip-Pair Harmonic BLS (1.025 - 30.0 d, narrow 5.8-28.8 min WD 1856+534 b regime).
    if out["n_dip4_nights"] >= 2:
        exo_periods = _build_dip_pair_periods(t, y, dip4_mask, p_min=1.025, p_max=30.0, max_nights=15, max_periods=60_000)
        out["exo_n_trial_periods"] = int(len(exo_periods))
        if len(exo_periods) > 0:
            durs_exo = np.array([0.004, 0.007, 0.012, 0.020], dtype=np.float64)
            exo_res = bls.power(exo_periods, durs_exo, objective="snr")
            best_exo = _select_best_bls_peak(t, y_neg, is_g, is_r, sigma_hom, exo_res, min_df=0.002, top_k=5)
            if best_exo is not None:
                e_per, e_t0, e_dur, e_snr, e_dep, e_nin, e_ig, e_ir, e_nng, e_lono = best_exo
                out.update({
                    "exo_period_d": e_per,
                    "exo_t0_mjd": e_t0,
                    "exo_dur_min": e_dur * 1440.0,
                    "exo_snr": e_snr,
                    "exo_depth_mag": e_dep,
                    "exo_n_in": e_nin,
                    "exo_n_in_g": e_ig,
                    "exo_n_in_r": e_ir,
                    "exo_n_nights": e_nng,
                    "exo_snr_lono": e_lono,
                })

    # Engine 3: Homoscedastic RFFT+LS (1.025 - 15.0 d => 0.0667 - 0.9756 c/d).
    f_min, f_max = 1.0 / 15.0, 1.0 / 1.025
    best_f, best_p, log10_fap = _rfft_ls_peak(t, y, dy_hom, f_min, f_max, dt_bin=0.25, mask_aliases=True, n_peaks=20)
    if math.isfinite(best_f):
        amp = _fit_sinusoid_amp(t, y, dy_hom, best_f)
        dual_agree = False
        if n_g >= 20 and n_r >= 20:
            per_b = []
            for mb in (is_g, is_r):
                tb, yb = t[mb], y[mb]
                db = np.full_like(yb, max(float(np.median(dy[mb])), 0.015))
                if float(tb[-1] - tb[0]) > 15.0 and float(np.std(yb)) > 0.0:
                    fb, _, _ = _rfft_ls_peak(tb, yb, db, f_min, f_max, dt_bin=0.25, mask_aliases=True, n_peaks=15)
                    if math.isfinite(fb):
                        per_b.append(1.0 / fb)
            if len(per_b) == 2:
                dual_agree = bool(periods_agree_with_alias(per_b[0], per_b[1]))
        out.update({
            "ls_period_d": 1.0 / best_f,
            "ls_power": best_p,
            "ls_log10_fap": log10_fap,
            "ls_amp_mag": amp,
            "ls_dual_agree": dual_agree,
        })

    return out


def compute_longp_permutation_fap(
    t: np.ndarray,
    y: np.ndarray,
    dy: np.ndarray,
    sigma_hom: float,
    dur_d: float,
    n_nights_obs: int,
    *,
    n_trials: int = 200,
    seed: int = 42,
    p_min: float = 1.025,
    p_max: float = 30.0,
) -> tuple[float, int]:
    """Trap #18 exact zero-flat-core geometric permutation null test for ``1.025-30 d`` Dip-Pair BLS."""
    t_a = np.asarray(t, dtype=np.float64)
    y_a = np.asarray(y, dtype=np.float64)
    e_a = np.maximum(np.asarray(dy, dtype=np.float64), 1e-4)
    sig = max(float(sigma_hom), 0.015)
    dip4 = ((y_a >= 0.25) & (y_a / e_a >= 4.0)) | ((y_a >= 0.45) & (y_a / sig >= 5.0))
    nights_all = np.floor(t_a).astype(np.int64)
    u_nights_all = np.unique(nights_all)
    n_d4_nights = int(len(np.unique(nights_all[dip4]))) if np.any(dip4) else 0
    k_dip = min(max(n_d4_nights, int(n_nights_obs)), 15, len(u_nights_all))
    if len(u_nights_all) < 3 or k_dip < 3:
        return 0.0, 0

    night_to_idx: dict[int, np.ndarray] = {}
    order = np.argsort(nights_all, kind="mergesort")
    ns_s = nights_all[order]
    cuts = np.flatnonzero(np.diff(ns_s)) + 1
    starts = np.concatenate([[0], cuts])
    ends = np.concatenate([cuts, [len(ns_s)]])
    for st, en in zip(starts, ends):
        night_to_idx[int(ns_s[st])] = order[st:en]

    rng = np.random.default_rng(int(seed))
    half_dur = 0.5 * max(float(dur_d), 0.004)
    core_half = 0.30 * max(float(dur_d), 0.004)
    hits = 0

    for _ in range(int(n_trials)):
        chosen_ng = rng.choice(u_nights_all, size=k_dip, replace=False)
        inj_idx = np.array([int(rng.choice(night_to_idx[int(ng)])) for ng in chosen_ng], dtype=np.int64)
        ti = np.sort(t_a[inj_idx])
        p_chunks: list[np.ndarray] = []
        for i in range(len(ti)):
            for j in range(i + 1, len(ti)):
                dt = float(ti[j] - ti[i])
                if dt < p_min:
                    continue
                k_lo = max(1, int(math.ceil(dt / p_max)))
                k_hi = min(2000, int(math.floor(dt / p_min)))
                if k_lo <= k_hi:
                    p_chunks.append(dt / np.arange(k_lo, k_hi + 1, dtype=np.float64))
        if not p_chunks:
            continue
        pa = np.unique(np.concatenate(p_chunks))
        pa = pa[~is_extended_long_period_alias(pa)]
        if len(pa) == 0:
            continue
        in_inj = np.zeros(len(t_a), dtype=bool)
        in_inj[inj_idx] = True
        found = False
        for i0 in range(min(len(ti), 3)):
            t0 = float(ti[i0])
            for sp in range(0, len(pa), 512):
                pb = pa[sp : sp + 512]
                ph = np.abs((((ti[None, :] - t0 + 0.5 * pb[:, None]) % pb[:, None]) - 0.5 * pb[:, None])) <= half_dur
                good = np.flatnonzero(np.sum(ph, axis=1) >= 3)
                for ri in good[:40]:
                    pv = float(pb[ri])
                    pha = np.abs(((t_a - t0 + 0.5 * pv) % pv) - 0.5 * pv)
                    if not np.any((pha <= core_half) & (~in_inj)):
                        found = True
                        break
                if found:
                    break
            if found:
                break
        if found:
            hits += 1
    return float(hits / max(int(n_trials), 1)), int(hits)


def vet_candidate_lightcurve(
    df_ztf: pd.DataFrame | None,
    row_meta: dict[str, Any],
    max_sep_arcsec: float = 2.0,
) -> dict[str, Any]:
    """Perform raw ZTF DR transit-core vetting, sub-day subharmonic search, and LS LONO check.

    Checks for flat-baseline points inside the central ``±0.30 × duration`` core (vetoing sparse
    BLS alignments of unphased glitches), counts confirmed dual-band dip epochs and the fraction
    of all 4-sigma/5-sigma dips explained by the periodic transit, tests whether a sub-day
    ``0.12-1.00 d`` period beats the ``> 1 d`` period, and evaluates multi-night LS significance
    by dropping the single densest ZTF night.
    """
    out: dict[str, Any] = {
        "best_tr_engine": "",
        "best_tr_period_d": float("nan"),
        "best_tr_t0_mjd": float("nan"),
        "best_tr_dur_min": float("nan"),
        "best_tr_depth_mag": float("nan"),
        "best_tr_lono": float("nan"),
        "best_tr_n_real_dip": 0,
        "best_tr_n_real_dip_g": 0,
        "best_tr_n_real_dip_r": 0,
        "best_tr_n_real_dip_nights": 0,
        "best_tr_n_flat_core": 0,
        "best_tr_near_dip4_frac": float("nan"),
        "best_tr_n_dip5_near": 0,
        "best_tr_perm_fap": float("nan"),
        "best_tr_perm_hits_200": -1,
        "best_tr_perm_trials": 0,
        "best_tr_perm_hits": -1,
        "had_flat_core_contradiction": False,
        "had_transit_alias": False,
        "subday_beats_longp": False,
        "subday_best_period_d": float("nan"),
        "subday_best_lono": float("nan"),
        "ls_lono_log10_fap": float("nan"),
        "ls_is_ext_alias": False,
        "ls_outofband_beat_wins": False,
        "ls_true_unaliased_period_d": float("nan"),
    }

    ls_p_meta = _to_float(row_meta.get("ls_period_d"))
    if math.isfinite(ls_p_meta) and ls_p_meta > 0.0:
        out["ls_is_ext_alias"] = bool(is_extended_long_period_alias(ls_p_meta))

    if df_ztf is None or df_ztf.empty or not {"mjd", "mag", "magerr", "filtercode"}.issubset(df_ztf.columns):
        return out

    df = df_ztf.copy()
    if "catflags" in df.columns:
        df = df[pd.to_numeric(df["catflags"], errors="coerce") == 0].copy()
    df["filtercode"] = df["filtercode"].astype(str).str.strip()
    df = df[df["filtercode"].isin(["zg", "zr"])].copy()
    for col in ("mjd", "mag", "magerr"):
        df[col] = pd.to_numeric(df[col], errors="coerce")
    df = df[
        np.isfinite(df["mjd"])
        & np.isfinite(df["mag"])
        & np.isfinite(df["magerr"])
        & (df["mag"] < 99.0)
        & (df["magerr"] > 0.0)
    ].copy()
    if df.empty:
        return out

    ra_g = _to_float(row_meta.get("ra"))
    dec_g = _to_float(row_meta.get("dec"))
    pmra = _to_float(row_meta.get("pmra"))
    pmdec = _to_float(row_meta.get("pmdec"))
    if not math.isfinite(pmra):
        pmra = 0.0
    if not math.isfinite(pmdec):
        pmdec = 0.0

    if {"ra", "dec"}.issubset(df.columns) and math.isfinite(ra_g) and math.isfinite(dec_g):
        ra_pts = pd.to_numeric(df["ra"], errors="coerce").to_numpy(dtype=np.float64)
        dec_pts = pd.to_numeric(df["dec"], errors="coerce").to_numpy(dtype=np.float64)
        ra_exp, dec_exp = propagate_ra_dec(
            ra_g, dec_g, pmra, pmdec, GAIA_DR3_EPOCH_MJD, df["mjd"].to_numpy(dtype=np.float64)
        )
        ok_pos = np.isfinite(ra_pts) & np.isfinite(dec_pts)
        sep = np.where(ok_pos, angular_sep_arcsec(ra_pts, dec_pts, ra_exp, dec_exp), 999.0)
        df = df[sep <= float(max_sep_arcsec)].copy()
        if df.empty:
            return out

    if "oid" not in df.columns:
        df["oid"] = "0"
    df["oid_key"] = df["oid"].astype(str).str.strip()
    grp_n = df.groupby(["filtercode", "oid_key"])["mag"].transform("size")
    df = df[grp_n >= 5].copy()
    if df.empty:
        return out

    df["y_rel"] = df["mag"] - df.groupby(["filtercode", "oid_key"])["mag"].transform("median")
    df = df.sort_values("mjd").reset_index(drop=True)

    t = df["mjd"].to_numpy(dtype=np.float64)
    y = df["y_rel"].to_numpy(dtype=np.float64)
    dy = df["magerr"].to_numpy(dtype=np.float64)
    is_g = (df["filtercode"] == "zg").to_numpy(dtype=bool)
    is_r = (df["filtercode"] == "zr").to_numpy(dtype=bool)
    nights_all = np.floor(t).astype(np.int64)
    sigma_hom = max(float(np.median(dy)), 0.015)

    dip4_all = ((y >= 0.25) & (y / np.maximum(dy, 1e-4) >= 4.0)) | ((y >= 0.45) & (y / sigma_hom >= 5.0))
    dip5_all = ((y >= 0.30) & (y / np.maximum(dy, 1e-4) >= 5.0)) | ((y >= 0.45) & (y / sigma_hom >= 5.5))
    n_dip4_all = int(np.sum(dip4_all))

    # Evaluate EXO and wide-BLS transit models directly on the unclipped ZTF curve.
    best_score = (-1, -1.0)
    best_vals: dict[str, Any] | None = None
    exo_dur_min = _to_float(row_meta.get("exo_dur_min"))
    exo_dur_d = exo_dur_min / 1440.0 if math.isfinite(exo_dur_min) else float("nan")

    for eng, per_v, t0_v, dur_d, lono_v, dep_v in (
        (
            "EXO",
            _to_float(row_meta.get("exo_period_d")),
            _to_float(row_meta.get("exo_t0_mjd")),
            exo_dur_d,
            _to_float(row_meta.get("exo_snr_lono")),
            _to_float(row_meta.get("exo_depth_mag")),
        ),
        (
            "BLS",
            _to_float(row_meta.get("bls_period_d")),
            _to_float(row_meta.get("bls_t0_mjd")),
            _to_float(row_meta.get("bls_dur_d")),
            _to_float(row_meta.get("bls_snr_lono")),
            _to_float(row_meta.get("bls_depth_mag")),
        ),
    ):
        if not (
            math.isfinite(per_v)
            and per_v > 0.0
            and math.isfinite(t0_v)
            and math.isfinite(dur_d)
            and dur_d > 0.0
            and math.isfinite(lono_v)
            and math.isfinite(dep_v)
        ):
            continue
        if lono_v < 10.0 or dep_v < 0.25:
            continue
        if bool(is_extended_long_period_alias(per_v)):
            out["had_transit_alias"] = True
            continue

        phase = ((t - t0_v + 0.5 * per_v) % per_v) - 0.5 * per_v
        in_tr = np.abs(phase) <= 0.5 * dur_d
        core = np.abs(phase) <= 0.30 * dur_d
        near_tr = np.abs(phase) <= max(1.5 * dur_d, 0.015)

        n_flat_core = int(np.sum(core & (y < max(0.10, 0.25 * dep_v))))
        if n_flat_core > 0:
            out["had_flat_core_contradiction"] = True
            continue

        dip_thresh = max(0.20, 0.35 * dep_v)
        real_dip = in_tr & (y >= dip_thresh) & ((y / sigma_hom >= 3.5) | (y / np.maximum(dy, 1e-4) >= 3.0))
        n_rd = int(np.sum(real_dip))
        n_rd_g = int(np.sum(real_dip & is_g))
        n_rd_r = int(np.sum(real_dip & is_r))
        n_rd_ng = int(len(np.unique(nights_all[real_dip]))) if n_rd else 0
        if not (n_rd_g >= 1 and n_rd_r >= 1 and n_rd_ng >= 3):
            continue

        near_dip4_frac = float(int(np.sum(dip4_all & near_tr)) / max(n_dip4_all, 1))
        n_dip5_near = int(np.sum(dip5_all & near_tr))
        score = (n_rd_ng, lono_v)
        if score > best_score:
            best_score = score
            best_vals = {
                "best_tr_engine": eng,
                "best_tr_period_d": float(per_v),
                "best_tr_t0_mjd": float(t0_v),
                "best_tr_dur_min": float(dur_d * 1440.0),
                "best_tr_depth_mag": float(dep_v),
                "best_tr_lono": float(lono_v),
                "best_tr_n_real_dip": n_rd,
                "best_tr_n_real_dip_g": n_rd_g,
                "best_tr_n_real_dip_r": n_rd_r,
                "best_tr_n_real_dip_nights": n_rd_ng,
                "best_tr_n_flat_core": 0,
                "best_tr_near_dip4_frac": near_dip4_frac,
                "best_tr_n_dip5_near": n_dip5_near,
            }

    if best_vals is not None:
        out.update(best_vals)
        # Trap #18 exact geometric permutation null test on surviving transit/dipper models.
        # Adaptive Trap #18 permutation null: 200 screening trials, refined to 3,000 when p <= 0.15!
        n_tr_p = 200
        pfap, phits = compute_longp_permutation_fap(
            t, y, dy, sigma_hom,
            best_vals["best_tr_dur_min"] / 1440.0,
            best_vals["best_tr_n_real_dip_nights"],
            n_trials=n_tr_p, seed=42, p_min=1.025, p_max=30.0,
        )
        if math.isfinite(pfap) and pfap <= 0.15:
            n_tr_p = 3000
            pfap, phits = compute_longp_permutation_fap(
                t, y, dy, sigma_hom,
                best_vals["best_tr_dur_min"] / 1440.0,
                best_vals["best_tr_n_real_dip_nights"],
                n_trials=n_tr_p, seed=42, p_min=1.025, p_max=30.0,
            )
        out["best_tr_perm_fap"] = float(pfap)
        out["best_tr_perm_hits_200"] = int(phits)
        out["best_tr_perm_trials"] = int(n_tr_p)
        out["best_tr_perm_hits"] = int(phits)
        # Direct sub-day (0.12 - 1.00 d) subharmonic check via Dip-Pair BLS (apples-to-apples LONO).
        if best_vals["best_tr_lono"] >= 10.5 and best_vals["best_tr_n_real_dip_nights"] >= 3:
            sub_periods = _build_dip_pair_periods(
                t, y, dip4_all, p_min=0.12, p_max=1.00, max_nights=15, max_periods=40_000
            )
            if len(sub_periods) > 0:
                y_neg = -np.clip(y, -0.5, 4.0)
                dy_hom = np.full_like(y, sigma_hom)
                _, _, _, _, _, _, ref_lono = _eval_bls_candidate(
                    t,
                    y_neg,
                    is_g,
                    is_r,
                    sigma_hom,
                    best_vals["best_tr_period_d"],
                    best_vals["best_tr_t0_mjd"],
                    best_vals["best_tr_dur_min"] / 1440.0,
                )
                lono_ref = max(best_vals["best_tr_lono"], ref_lono)
                bls_sub = BoxLeastSquares(t, y_neg, dy_hom)
                durs_sub = np.array([0.004, 0.008, 0.015, 0.030], dtype=np.float64)
                sub_res = bls_sub.power(sub_periods, durs_sub, objective="snr")
                best_sub = _select_best_bls_peak(t, y_neg, is_g, is_r, sigma_hom, sub_res, min_df=0.005, top_k=5)
                if best_sub is not None:
                    sp_per, sp_t0, sp_dur, _, sp_dep, _, _, _, sp_nng, sp_lono = best_sub
                    sp_ph = ((t - sp_t0 + 0.5 * sp_per) % sp_per) - 0.5 * sp_per
                    sp_core = np.abs(sp_ph) <= 0.30 * sp_dur
                    sp_flat = int(np.sum(sp_core & (y < max(0.10, 0.25 * sp_dep))))
                    if sp_flat == 0 and sp_nng >= 3 and sp_lono > 1.05 * lono_ref:
                        out["subday_beats_longp"] = True
                        out["subday_best_period_d"] = float(sp_per)
                        out["subday_best_lono"] = float(sp_lono)

    # Multi-night LS LONO check (drops the single densest ZTF night).
    ls_fap_meta = _to_float(row_meta.get("ls_log10_fap"))
    if math.isfinite(ls_p_meta) and ls_p_meta > 0.0 and math.isfinite(ls_fap_meta) and ls_fap_meta <= -5.0:
        u_nights, cnt_nights = np.unique(nights_all, return_counts=True)
        if len(u_nights) >= 2:
            worst_night = int(u_nights[int(np.argmax(cnt_nights))])
            keep = nights_all != worst_night
            if int(np.sum(keep)) >= 30 and float(np.std(y[keep])) > 0.0:
                f0 = 1.0 / ls_p_meta
                f_min, f_max = 1.0 / 15.0, 1.0 / 1.025
                f_win = np.linspace(max(f_min, f0 - 0.002), min(f_max, f0 + 0.002), 41)
                dy_hom_k = np.full(int(np.sum(keep)), sigma_hom, dtype=np.float64)
                ls_lono = LombScargle(t[keep], y[keep], dy_hom_k, nterms=1)
                p_lono = float(np.max(ls_lono.power(f_win)))
                try:
                    fap_lono = float(
                        ls_lono.false_alarm_probability(p_lono, minimum_frequency=f_min, maximum_frequency=f_max)
                    )
                    out["ls_lono_log10_fap"] = (
                        float(math.log10(max(fap_lono, 1e-300))) if math.isfinite(fap_lono) else 0.0
                    )
                except Exception:
                    out["ls_lono_log10_fap"] = 0.0
        else:
            out["ls_lono_log10_fap"] = 0.0

        # Out-of-band diurnal-beat check: catch <1.025 d or >15.0 d signals beating into [1.025, 15.0] d.
        if len(t) >= 30 and float(np.std(y)) > 0.0:
            f0 = 1.0 / ls_p_meta
            f_min_ls, f_max_ls = 1.0 / 15.0, 1.0 / 1.025
            ls_full = LombScargle(t, y, np.full(len(t), sigma_hom, dtype=np.float64), nterms=1)
            p0_full = float(
                np.max(ls_full.power(np.linspace(max(f_min_ls, f0 - 0.002), min(f_max_ls, f0 + 0.002), 41)))
            )
            cand_oob: list[float] = [2.0 * f0, 0.5 * f0]
            for k_b in range(1, 16):
                for b_val in (SIDEREAL_FREQ_INV_DAY, 1.0):
                    cand_oob.append(k_b * b_val + f0)
                    if k_b * b_val - f0 > 0.01:
                        cand_oob.append(k_b * b_val - f0)
                    if f0 - k_b * b_val > 0.01:
                        cand_oob.append(f0 - k_b * b_val)
            best_oob_p = 1.05 * p0_full
            best_oob_f = float("nan")
            for fc in cand_oob:
                if fc <= 0.01:
                    continue
                if 1.025 <= 1.0 / fc <= 15.0:
                    continue
                if any(abs(fc - j) <= 0.02 or abs(fc - j * SIDEREAL_FREQ_INV_DAY) <= 0.02 for j in range(1, 17)):
                    continue
                f_grid = np.linspace(max(0.01, fc - 0.002), fc + 0.002, 41)
                pw_oob = ls_full.power(f_grid)
                i_max = int(np.argmax(pw_oob))
                if float(pw_oob[i_max]) > best_oob_p:
                    best_oob_p = float(pw_oob[i_max])
                    best_oob_f = float(f_grid[i_max])
            if math.isfinite(best_oob_f) and best_oob_f > 0.0:
                out["ls_outofband_beat_wins"] = True
                out["ls_true_unaliased_period_d"] = float(1.0 / best_oob_f)

    return out


def classify_c015_candidate(row: dict[str, Any]) -> tuple[str, str, str]:
    """Classify a Phase-1 triggered WD into 1 of 5 clean long-period buckets.

    Strictly ignores ``VSX_GAIA_AUTO`` (``Gaia DR2/eDR3/DR3 ...``) auto-copies as ground truth.
    Returns ``(final_bucket, blind_class, decision_reason)``.
    """
    max_br = _to_float(row.get("max_bright_mag_3rd"))
    prev_b = str(row.get("prev_c89_bucket", "") or "").upper()
    vsx_prov = str(row.get("vsx_provenance", "") or "").strip()
    vt_raw = str(row.get("vsx_type", "") or "").strip().upper()
    vt_indep = vt_raw if vsx_prov == "VSX_INDEPENDENT" else ""
    is_indep_cv = any(tok in vt_indep for tok in ("UG", "CV", "NL", "AM", "IBWD"))

    if (math.isfinite(max_br) and max_br >= 0.60) or ("ERUPTIVE" in prev_b) or ("CV" in prev_b) or is_indep_cv:
        return BUCKET_FP_ALIAS_SUBHARM_OR_BLEND, "BLIND_FP_OUTBURST_CV_MIMIC", "OUTBURST_CV_STATE_MIMIC"

    halo = str(row.get("halo_class", "CLEAN") or "CLEAN").strip()
    if halo and halo != "CLEAN" and halo != "NOT_CHECKED":
        return BUCKET_FP_ALIAS_SUBHARM_OR_BLEND, "BLIND_FP_HALO_OR_BLEND", f"HALO_{halo}"

    oid_off = _to_float(row.get("max_oid_offset_mag"))
    if math.isfinite(oid_off) and oid_off >= 0.15:
        return BUCKET_FP_ALIAS_SUBHARM_OR_BLEND, "BLIND_FP_OID_OFFSET", f"OID_OFFSET_{oid_off:.2f}"

    tr_per = _to_float(row.get("best_tr_period_d"))
    tr_lono = _to_float(row.get("best_tr_lono"))
    tr_dep = _to_float(row.get("best_tr_depth_mag"))
    tr_flat = int(_to_float(row.get("best_tr_n_flat_core"))) if math.isfinite(_to_float(row.get("best_tr_n_flat_core"))) else 0
    tr_ng = int(_to_float(row.get("best_tr_n_real_dip_nights"))) if math.isfinite(_to_float(row.get("best_tr_n_real_dip_nights"))) else 0
    tr_g = int(_to_float(row.get("best_tr_n_real_dip_g"))) if math.isfinite(_to_float(row.get("best_tr_n_real_dip_g"))) else 0
    tr_r = int(_to_float(row.get("best_tr_n_real_dip_r"))) if math.isfinite(_to_float(row.get("best_tr_n_real_dip_r"))) else 0
    tr_frac = _to_float(row.get("best_tr_near_dip4_frac"))
    tr_d5n = int(_to_float(row.get("best_tr_n_dip5_near"))) if math.isfinite(_to_float(row.get("best_tr_n_dip5_near"))) else 0

    c12_b = str(row.get("c12_bucket", "") or "").strip()
    c12_ls_fap = _to_float(row.get("c12_ls_fap"))
    sub_beats = _is_true(row.get("subday_beats_longp"))
    if sub_beats or c12_b in (
        "CONFIRMED_OR_STRONG_ULTRASHORT_ECLIPSER",
        "CANDIDATE_SHALLOW_TRANSIT_OR_ECLIPSER",
    ):
        return BUCKET_FP_ALIAS_SUBHARM_OR_BLEND, "BLIND_FP_SUBDAY_SUBHARMONIC", "SUBDAY_ECLIPSER_SUBHARMONIC"

    valid_tr = (
        math.isfinite(tr_per)
        and (1.025 <= tr_per <= 30.0)
        and (not bool(is_extended_long_period_alias(tr_per)))
        and tr_flat == 0
        and tr_g >= 1
        and tr_r >= 1
        and tr_ng >= 3
    )

    tr_perm_fap = _to_float(row.get("best_tr_perm_fap"))
    passes_strong_geom = (
        valid_tr
        and math.isfinite(tr_dep)
        and tr_dep >= 0.30
        and math.isfinite(tr_lono)
        and tr_lono >= 14.0
        and math.isfinite(tr_frac)
        and (tr_frac >= 0.65 or (tr_ng >= 4 and tr_frac >= 0.50))
        and tr_d5n >= 2
    )
    passes_cand_geom = (
        valid_tr
        and math.isfinite(tr_dep)
        and tr_dep >= 0.25
        and math.isfinite(tr_lono)
        and tr_lono >= 10.5
        and math.isfinite(tr_frac)
        and tr_frac >= 0.30
    )

    if (passes_strong_geom or passes_cand_geom) and math.isfinite(tr_perm_fap) and tr_perm_fap > 0.05:
        return (
            BUCKET_FP_ALIAS_SUBHARM_OR_BLEND,
            "BLIND_FP_CHANCE_DIP_ALIGNMENT",
            f"TRAP18_PERM_FAP={tr_perm_fap:.3f}",
        )

    if passes_strong_geom and ((not math.isfinite(tr_perm_fap)) or tr_perm_fap <= 0.02 or (tr_perm_fap <= 0.05 and tr_ng >= 4)):
        eng = str(row.get("best_tr_engine", "TR") or "TR")
        pf_s = f"_PFAP={tr_perm_fap:.3f}" if math.isfinite(tr_perm_fap) else ""
        return (
            BUCKET_STRONG_TRANSIT_OR_ECLIPSER,
            "BLIND_STRONG_LONGP_TRANSIT",
            f"{eng}_P={tr_per:.4f}d_LONO={tr_lono:.1f}_nNg={tr_ng}{pf_s}",
        )

    if passes_cand_geom:
        eng = str(row.get("best_tr_engine", "TR") or "TR")
        pf_s = f"_PFAP={tr_perm_fap:.3f}" if math.isfinite(tr_perm_fap) else ""
        return (
            BUCKET_CAND_TRANSIT_OR_DIPPER,
            "BLIND_CAND_LONGP_TRANSIT",
            f"{eng}_P={tr_per:.4f}d_LONO={tr_lono:.1f}_nNg={tr_ng}{pf_s}",
        )

    ls_per = _to_float(row.get("ls_period_d"))
    ls_dual = _is_true(row.get("ls_dual_agree"))
    ls_fap = _to_float(row.get("ls_log10_fap"))
    ls_lono_fap = _to_float(row.get("ls_lono_log10_fap"))
    ls_amp = _to_float(row.get("ls_amp_mag"))
    c2t = _to_float(row.get("chi2_trim_comb"))

    rot_base_ok = (
        math.isfinite(ls_per)
        and (1.025 <= ls_per <= 15.0)
        and (not bool(is_extended_long_period_alias(ls_per)))
        and ls_dual
        and math.isfinite(ls_fap)
        and ls_fap <= -6.0
        and math.isfinite(ls_lono_fap)
        and ls_lono_fap <= -6.0
        and math.isfinite(ls_amp)
        and ls_amp >= 0.010
        and math.isfinite(c2t)
        and c2t >= 1.5
        and (not _is_true(row.get("ls_outofband_beat_wins")))
        and not (math.isfinite(c12_ls_fap) and c12_ls_fap < ls_fap - 2.0)
    )
    if rot_base_ok and ls_lono_fap <= -15.0:
        return (
            BUCKET_LONGP_ROTATOR_OR_REFLECTION,
            "BLIND_LONGP_ROTATOR_OR_REFLECTION",
            f"LS_P={ls_per:.4f}d_LONOFAP={ls_lono_fap:.1f}",
        )
    if rot_base_ok:
        return (
            BUCKET_FP_ALIAS_SUBHARM_OR_BLEND,
            "BLIND_FP_WEAK_LS_LONO",
            f"WEAK_LS_LONO={ls_lono_fap:.1f}",
        )

    if (
        _is_true(row.get("ls_outofband_beat_wins"))
        and math.isfinite(ls_fap)
        and ls_fap <= -6.0
        and ls_dual
        and math.isfinite(ls_per)
        and (not bool(is_extended_long_period_alias(ls_per)))
    ):
        oob_p = _to_float(row.get("ls_true_unaliased_period_d"))
        if math.isfinite(oob_p) and oob_p < 1.025:
            return (
                BUCKET_FP_ALIAS_SUBHARM_OR_BLEND,
                "BLIND_FP_SUBDAY_SUBHARMONIC",
                f"SUBDAY_LS_DIURNAL_BEAT_TRUE_P={oob_p:.4f}d",
            )
        return (
            BUCKET_FP_ALIAS_SUBHARM_OR_BLEND,
            "BLIND_FP_LUNAR_OR_RATIONAL_ALIAS",
            f"GT15D_LS_DIURNAL_BEAT_TRUE_P={oob_p:.2f}d",
        )

    if (
        (math.isfinite(ls_fap) and ls_fap <= -6.0 and ls_dual and math.isfinite(ls_per) and bool(is_extended_long_period_alias(ls_per)))
        or _is_true(row.get("had_transit_alias"))
    ):
        return BUCKET_FP_ALIAS_SUBHARM_OR_BLEND, "BLIND_FP_LUNAR_OR_RATIONAL_ALIAS", "FORTNIGHTLY_LUNAR_OR_RATIONAL_ALIAS"

    if _is_true(row.get("had_flat_core_contradiction")):
        return BUCKET_FP_ALIAS_SUBHARM_OR_BLEND, "BLIND_FP_FLAT_CORE", "FLAT_CORE_CONTRADICTION"

    return BUCKET_FP_ALIAS_SUBHARM_OR_BLEND, "BLIND_FP_SCATTER_OR_LOW_LONO", "UNPHASED_FAINT_SCATTER_OR_LOW_LONO"


def sanitize_json(obj: Any) -> Any:
    """Recursively convert numpy types and replace NaN/Inf with None for strict RFC-8259 JSON."""
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_json(v) for v in obj]
    if isinstance(obj, (np.floating, float)):
        val = float(obj)
        return val if math.isfinite(val) else None
    if isinstance(obj, (np.integer, int)):
        return int(obj)
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    return obj
