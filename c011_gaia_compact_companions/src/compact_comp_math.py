"""Pure deterministic mathematics for Color #11: Gaia DR3 compact companion candidates.

Audits 100% of ZTF-visible (``dec > -28 deg``, ``13.0 <= G <= 20.5``) ellipsoidal
compact-companion candidates from ``gaiadr3.vari_compact_companion`` (VizieR ``I/358/vcc``;
Gomel et al. 2023) using unclipped dual-band ZTF DR photometry, all six anti-artifact traps
from Colors #8-#10, and three physics-based ellipsoidal diagnostics:
1. 4-harmonic Fourier decomposition at ``P_orb`` (separating pure ``A_2`` ellipsoidal waves
   from sharp ``EW/EB`` eclipses with large ``A_4/A_2`` or unequal minima, and single-hump
   ``A_1`` pulsators).
2. 6-year epoch amplitude and phase stability (separating stable tidal ellipsoidal binaries
   from drifting spotted rotators ``BY/RS``).
3. Dual-band ``zg/zr`` chromatic amplitude ratio (separating achromatic ellipsoidal gravity
   darkening from strongly blue-dominated ``RR/DSCT`` pulsators).

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import math
from typing import Any

from astropy.timeseries import LombScargle
import numpy as np
import pandas as pd

GAIA_DR3_EPOCH_MJD = 57388.5  # J2016.0
J2000_EPOCH_MJD = 51544.5  # J2000.0
ZTF_MEAN_EPOCH_MJD = 59215.0  # ~2021.0
DAYS_PER_JULIAN_YEAR = 365.25
SIDEREAL_FREQ_INV_DAY = 1.002737909350795

# Five canonical vetting buckets for Color #11.
BUCKET_STRONG_COMPACT = "STRONG_COMPACT_COMPANION_CANDIDATE"
BUCKET_ECLIPSING_EW_EA = "LIKELY_ECLIPSING_BINARY_EW_EA_EB"
BUCKET_PULSATOR_ROTATOR = "LIKELY_PULSATOR_OR_SPOTTED_ROTATOR"
BUCKET_FP_FLAT_BLEND = "FALSE_POSITIVE_FLAT_BLEND_OR_ARTIFACT"
BUCKET_INSUFF_UNRESOLVED = "INSUFFICIENT_ZTF_OR_UNRESOLVED"

ALL_BUCKETS = (
    BUCKET_STRONG_COMPACT,
    BUCKET_ECLIPSING_EW_EA,
    BUCKET_PULSATOR_ROTATOR,
    BUCKET_FP_FLAT_BLEND,
    BUCKET_INSUFF_UNRESOLVED,
)


def _to_finite_float(val: Any) -> float:
    """Convert an arbitrary scalar to ``float``, returning ``nan`` if missing or non-finite."""
    if val is None:
        return float("nan")
    try:
        f = float(val)
    except (TypeError, ValueError):
        return float("nan")
    return f if math.isfinite(f) else float("nan")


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


def compute_abs_mag_g(gmag: Any, parallax_mas: Any) -> float:
    """Compute absolute Gaia G magnitude ``G + 5 log10(parallax_mas) - 10`` (NaN if plx <= 0)."""
    g = _to_finite_float(gmag)
    plx = _to_finite_float(parallax_mas)
    if not (math.isfinite(g) and math.isfinite(plx) and plx > 0.0):
        return float("nan")
    return float(g + 5.0 * math.log10(plx) - 10.0)


def classify_bright_halo_contamination(
    target_gmag: float,
    nb_sep_arcsec: float,
    nb_gmag: float,
) -> str:
    """Return the PSF-blend or Sirius-like bright-star halo rejection reason, or ``'CLEAN'``."""
    g_t = _to_finite_float(target_gmag)
    sep = _to_finite_float(nb_sep_arcsec)
    g_n = _to_finite_float(nb_gmag)
    if not (math.isfinite(g_t) and math.isfinite(sep) and math.isfinite(g_n)):
        return "CLEAN"
    dg = g_t - g_n
    if sep <= 2.5:
        return "GAIA_NEIGHBOR_BLEND_2P5ARC"
    if sep <= 6.0 and g_n <= g_t + 1.0:
        return "GAIA_WING_BLEND_6ARC"
    if sep <= 12.0 and g_n <= 14.5 and dg >= 3.0:
        return "BRIGHT_STAR_HALO_GLARE_30ARC"
    if sep <= 20.0 and g_n <= 12.5 and dg >= 4.0:
        return "BRIGHT_STAR_HALO_GLARE_30ARC"
    if sep <= 30.0 and g_n <= 10.5 and dg >= 5.0:
        return "BRIGHT_STAR_HALO_GLARE_30ARC"
    return "CLEAN"


def classify_vsx_compact_type(vsx_name: Any, vsx_type: Any) -> tuple[str, str]:
    """Separate AAVSO VSX Gaia auto-copies from independent compact/binary/variable classes.

    Returns ``(vsx_provenance, vsx_class_group)``.
    """
    name = "" if vsx_name is None or (isinstance(vsx_name, float) and math.isnan(vsx_name)) else str(vsx_name).strip()
    vtype = "" if vsx_type is None or (isinstance(vsx_type, float) and math.isnan(vsx_type)) else str(vsx_type).strip().upper()
    if not name:
        return "NOT_IN_VSX", "NOT_IN_VSX"
    if name.lower().startswith("gaia dr3"):
        return "VSX_GAIA_AUTO", "VSX_GAIA_AUTO"
    toks = set(vtype.replace("|", "/").replace("+", "/").replace(":", "").split("/"))
    if toks & {"ELL", "EL"}:
        return "VSX_INDEP", "VSX_INDEP_ELL"
    if toks & {"CV", "UG", "UGSU", "UGWZ", "NL", "AM", "DQ", "HMXB", "LMXB", "XB", "X", "WD"}:
        return "VSX_INDEP", "VSX_INDEP_CV_XRAY"
    if toks & {"EW", "EA", "EB", "E", "EP", "EC", "ED", "ESD"}:
        return "VSX_INDEP", "VSX_INDEP_EW_EA_EB"
    if toks & {"RR", "RRAB", "RRC", "RRD", "DSCT", "HADS", "GDOR", "SXPHE", "CEP", "DCEP", "CWA", "CWB", "BCEP", "SPB"}:
        return "VSX_INDEP", "VSX_INDEP_PULSATOR"
    if toks & {"BY", "RS", "ROT", "ACV", "SXARI", "FKCOM", "SR", "LPV"}:
        return "VSX_INDEP", "VSX_INDEP_ROTATOR"
    return "VSX_INDEP", "VSX_INDEP_OTHER"


def is_diurnal_alias(
    freq_inv_day: Any,
    tol: float = 0.025,
    multipliers: tuple[float, ...] = (0.5, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0),
) -> Any:
    """Flag frequencies close to solar/sidereal diurnal or rational cadence aliases."""
    was_scalar = np.ndim(freq_inv_day) == 0
    f = np.asarray(freq_inv_day, dtype=np.float64)
    bad = np.zeros(f.shape, dtype=bool)
    for k in multipliers:
        t_k = tol if k <= 4.0 else min(tol, 0.008)
        bad |= np.abs(f - k) <= t_k
        bad |= np.abs(f - k * SIDEREAL_FREQ_INV_DAY) <= t_k
    for r in (
        1.0 / 6.0,
        1.0 / 5.0,
        1.0 / 4.0,
        1.0 / 3.0,
        2.0 / 3.0,
        4.0 / 3.0,
        3.0 / 2.0,
        5.0 / 3.0,
        5.0 / 2.0,
        10.0 / 3.0,
    ):
        bad |= np.abs(f - r) <= 0.012
        bad |= np.abs(f - r * SIDEREAL_FREQ_INV_DAY) <= 0.012
    return bool(bad.item()) if was_scalar else bad


def _periods_agree(p1: float, p2: float, tol: float = 0.02) -> bool:
    """Return True if two periods match at 1x, 2x, 0.5x, or a 1/2-day solar/sidereal beat alias."""
    if not (np.isfinite(p1) and np.isfinite(p2) and p1 > 0.0 and p2 > 0.0):
        return False
    if any(abs(p1 / p2 - r) / r <= tol for r in (1.0, 2.0, 0.5)):
        return True
    df = abs(1.0 / p1 - 1.0 / p2)
    return any(abs(df - k) <= tol or abs(df - k * SIDEREAL_FREQ_INV_DAY) <= tol for k in (1.0, 2.0))


def _count_distinct_nights(mjds: np.ndarray, gap_days: float = 0.35) -> int:
    """Count distinct observing nights separated by more than ``gap_days``."""
    if len(mjds) == 0:
        return 0
    s = np.sort(mjds)
    return int(1 + np.sum(np.diff(s) > gap_days))


def compute_trimmed_chi2_red(y_rel: np.ndarray, dy: np.ndarray, n_trim: int = 2) -> float:
    """Compute reduced chi-squared after dropping the ``n_trim`` largest squared residuals."""
    n = len(y_rel)
    if n <= max(2, int(n_trim) + 1):
        return float("nan")
    med_y = float(np.median(y_rel))
    chi2_i = ((y_rel - med_y) / np.maximum(dy, 1e-4)) ** 2
    s = np.sort(chi2_i)
    keep = s[: n - int(n_trim)] if int(n_trim) > 0 else s
    return float(np.sum(keep) / max(1, len(keep) - 1))


def prepare_per_oid_ztf(
    df_ztf: pd.DataFrame | None,
    ra_g: float,
    dec_g: float,
    pmra: float = 0.0,
    pmdec: float = 0.0,
    max_sep_arcsec: float = 2.0,
    min_oid_epochs: int = 5,
) -> dict[str, Any]:
    """Filter ZTF DR epochs without sigma-clipping and align each ``(filtercode, oid)`` to zero."""
    empty: dict[str, Any] = {
        "t": np.array([], dtype=np.float64),
        "y_rel": np.array([], dtype=np.float64),
        "dy": np.array([], dtype=np.float64),
        "raw_magerr": np.array([], dtype=np.float64),
        "fc": np.array([], dtype=str),
        "oid": np.array([], dtype=np.int64),
        "n_g": 0,
        "n_r": 0,
        "med_g": float("nan"),
        "med_r": float("nan"),
        "max_same_band_oid_offset_mag": 0.0,
    }
    if df_ztf is None or len(df_ztf) == 0:
        return empty
    req = ("mjd", "mag", "magerr", "catflags", "filtercode")
    if any(c not in df_ztf.columns for c in req):
        return empty

    mjd = pd.to_numeric(df_ztf["mjd"], errors="coerce").to_numpy(dtype=np.float64)
    mag = pd.to_numeric(df_ztf["mag"], errors="coerce").to_numpy(dtype=np.float64)
    magerr = pd.to_numeric(df_ztf["magerr"], errors="coerce").to_numpy(dtype=np.float64)
    catflags = pd.to_numeric(df_ztf["catflags"], errors="coerce").fillna(-1).to_numpy(dtype=np.int64)
    fc_raw = df_ztf["filtercode"].astype(str).to_numpy()
    oid_raw = (
        pd.to_numeric(df_ztf["oid"], errors="coerce").fillna(-1).to_numpy(dtype=np.int64)
        if "oid" in df_ztf.columns
        else np.zeros(len(df_ztf), dtype=np.int64)
    )

    good = (
        np.isfinite(mjd)
        & np.isfinite(mag)
        & np.isfinite(magerr)
        & (magerr > 0.0)
        & (magerr < 1.5)
        & (catflags == 0)
        & ((fc_raw == "zg") | (fc_raw == "zr"))
    )
    if "ra" in df_ztf.columns and "dec" in df_ztf.columns:
        ra_z = pd.to_numeric(df_ztf["ra"], errors="coerce").to_numpy(dtype=np.float64)
        dec_z = pd.to_numeric(df_ztf["dec"], errors="coerce").to_numpy(dtype=np.float64)
        ra_p, dec_p = propagate_ra_dec(ra_g, dec_g, pmra, pmdec, GAIA_DR3_EPOCH_MJD, mjd)
        sep = angular_separation_arcsec(ra_z, dec_z, ra_p, dec_p)
        good &= np.isfinite(sep) & (sep <= float(max_sep_arcsec))
    if not np.any(good):
        return empty

    mjd, mag, magerr, fc, oid_raw = mjd[good], mag[good], magerr[good], fc_raw[good], oid_raw[good]
    kept_idx: list[np.ndarray] = []
    y_rel_parts: list[np.ndarray] = []
    max_oid_offset = 0.0
    band_meds: dict[str, float] = {"zg": float("nan"), "zr": float("nan")}

    for band in ("zg", "zr"):
        b_idx = np.flatnonzero(fc == band)
        if len(b_idx) == 0:
            continue
        band_meds[band] = float(np.median(mag[b_idx]))
        u_oids, counts = np.unique(oid_raw[b_idx], return_counts=True)
        valid_oids = u_oids[counts >= int(min_oid_epochs)]
        if len(valid_oids) == 0:
            if len(u_oids) == 1:
                kept_idx.append(b_idx)
                y_rel_parts.append(mag[b_idx] - float(np.median(mag[b_idx])))
            continue
        oid_meds: list[float] = []
        for oid_val in valid_oids:
            o_idx = b_idx[oid_raw[b_idx] == oid_val]
            o_med = float(np.median(mag[o_idx]))
            oid_meds.append(o_med)
            kept_idx.append(o_idx)
            y_rel_parts.append(mag[o_idx] - o_med)
        if len(oid_meds) >= 2:
            max_oid_offset = max(max_oid_offset, float(max(oid_meds) - min(oid_meds)))

    if not kept_idx:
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
        "max_same_band_oid_offset_mag": max_oid_offset,
    }


def _best_non_alias_ls_period(
    t: np.ndarray,
    y: np.ndarray,
    dy: np.ndarray,
    min_period_d: float = 0.04,
    max_period_d: float = 50.0,
    samples_per_peak: int = 4,
) -> tuple[float, float]:
    """Compute Lomb-Scargle on a uniform grid for Press-Rybicki NFFT, then mask diurnal aliases."""
    if len(t) < 15:
        return float("nan"), 0.0
    baseline = float(t[-1] - t[0])
    if baseline <= 0.1:
        return float("nan"), 0.0
    p_max = min(float(max_period_d), 0.85 * baseline)
    if p_max <= min_period_d:
        return float("nan"), 0.0
    f_min, f_max = 1.0 / p_max, 1.0 / float(min_period_d)
    df = 1.0 / (max(1.0, baseline) * max(1, int(samples_per_peak)))
    n_grid = int(min(150000, max(1000, math.ceil((f_max - f_min) / df))))
    freqs = np.linspace(f_min, f_max, n_grid)
    try:
        ls = LombScargle(t, y, dy)
        power = ls.power(freqs, method="fast")
    except Exception:
        return float("nan"), 0.0
    keep = ~is_diurnal_alias(freqs)
    if int(np.sum(keep)) < 20:
        return float("nan"), 0.0
    freqs, power = freqs[keep], power[keep]
    if len(power) == 0 or not np.any(np.isfinite(power)):
        return float("nan"), 0.0
    idx = int(np.nanargmax(power))
    return float(1.0 / freqs[idx]), float(power[idx])


def _period_ratio_label(p_ztf: float, p_gaia: float, tol: float = 0.025) -> str:
    """Compare a ZTF Lomb-Scargle period against Gaia ``vari_compact_companion`` ``Per``."""
    if not (math.isfinite(p_ztf) and math.isfinite(p_gaia) and p_ztf > 0.0 and p_gaia > 0.0):
        return "NO_ZTF_PERIOD"
    ratio = p_ztf / p_gaia
    if abs(ratio - 1.0) <= tol:
        return "EXACT_1X"
    if abs(ratio - 0.5) <= tol:
        return "HALF_0P5X"
    if abs(ratio - 2.0) <= tol:
        return "DOUBLE_2X"
    f_z = 1.0 / p_ztf
    f_g = 1.0 / p_gaia
    for k in (1.0, 2.0):
        for step in (k, k * SIDEREAL_FREQ_INV_DAY):
            if abs(abs(f_z - f_g) - step) <= tol:
                return "BEAT_1X"
            if abs(abs(f_z - 2.0 * f_g) - step) <= tol:
                return "BEAT_0P5X"
    return "DISAGREE"


def fit_ellipsoidal_harmonics(t: np.ndarray, y: np.ndarray, dy: np.ndarray, p_orb: float) -> dict[str, float]:
    """Fit a weighted 4-harmonic Fourier series at ``p_orb`` and compute shape diagnostics."""
    empty = {
        "r2_harm": 0.0,
        "amp_1": 0.0,
        "amp_2": 0.0,
        "amp_3": 0.0,
        "amp_4": 0.0,
        "a1_over_a2": float("nan"),
        "a4_over_a2": float("nan"),
        "minima_diff_mag": float("nan"),
        "amp_pp_model": 0.0,
        "skewness": float("nan"),
    }
    if len(t) < 12 or not (math.isfinite(p_orb) and p_orb > 0.0):
        return empty
    w = 1.0 / np.maximum(dy, 1e-4) ** 2
    sw = np.sqrt(w)
    ph = 2.0 * np.pi * (t / p_orb)
    cols = [np.ones_like(ph)]
    for k in (1, 2, 3, 4):
        cols.append(np.cos(k * ph))
        cols.append(np.sin(k * ph))
    design = np.column_stack(cols)
    try:
        beta, *_ = np.linalg.lstsq(design * sw[:, None], y * sw, rcond=None)
    except np.linalg.LinAlgError:
        return empty

    resid = y - design @ beta
    y_bar = float(np.sum(w * y) / np.sum(w))
    ss_tot = float(np.sum(w * (y - y_bar) ** 2))
    ss_res = float(np.sum(w * resid**2))
    r2 = float(max(0.0, 1.0 - ss_res / ss_tot)) if ss_tot > 0.0 else 0.0

    amps = [float(np.hypot(beta[2 * k - 1], beta[2 * k])) for k in (1, 2, 3, 4)]
    a1, a2, a3, a4 = amps

    # Evaluate model on a dense 200-point phase grid to measure peak-to-peak and unequal minima.
    pg = np.linspace(0.0, 1.0, 200, endpoint=False)
    phg = 2.0 * np.pi * pg
    ym = np.full_like(pg, beta[0])
    for k in (1, 2, 3, 4):
        ym += beta[2 * k - 1] * np.cos(k * phg) + beta[2 * k] * np.sin(k * phg)
    amp_pp = float(np.max(ym) - np.min(ym))

    # Locate the deepest faint minimum (max magnitude) and the opposite half-cycle minimum.
    i_m1 = int(np.argmax(ym))
    opp = (np.abs(((pg - pg[i_m1] + 0.5) % 1.0) - 0.5) >= 0.25)
    m1 = float(ym[i_m1])
    m2 = float(np.max(ym[opp])) if np.any(opp) else m1
    minima_diff = abs(m1 - m2)

    ys = y - float(np.mean(y))
    sd = float(np.std(ys))
    skew = float(np.mean((ys / sd) ** 3)) if sd > 1e-6 else 0.0

    return {
        "r2_harm": r2,
        "amp_1": a1,
        "amp_2": a2,
        "amp_3": a3,
        "amp_4": a4,
        "a1_over_a2": float(a1 / a2) if a2 > 1e-5 else float("nan"),
        "a4_over_a2": float(a4 / a2) if a2 > 1e-5 else float("nan"),
        "minima_diff_mag": float(minima_diff),
        "amp_pp_model": amp_pp,
        "skewness": skew,
    }


def _fit_k2_amp_phase(t: np.ndarray, y: np.ndarray, dy: np.ndarray, p_orb: float) -> tuple[float, float]:
    """Fit ``k = 2`` harmonic ``a cos(4pi t/P) + b sin(4pi t/P)`` returning ``(amp, phase_cyc)``."""
    w = 1.0 / np.maximum(dy, 1e-4) ** 2
    sw = np.sqrt(w)
    ph = 4.0 * np.pi * (t / p_orb)
    design = np.column_stack([np.ones_like(ph), np.cos(ph), np.sin(ph)])
    try:
        beta, *_ = np.linalg.lstsq(design * sw[:, None], y * sw, rcond=None)
    except np.linalg.LinAlgError:
        return float("nan"), float("nan")
    amp = float(np.hypot(beta[1], beta[2]))
    phase = float((np.arctan2(beta[2], beta[1]) / (2.0 * np.pi)) % 1.0)
    return amp, phase


def measure_epoch_stability(t: np.ndarray, y: np.ndarray, dy: np.ndarray, p_orb: float) -> dict[str, float]:
    """Measure early-vs-late amplitude and phase stability of the ``k=2`` ellipsoidal wave."""
    empty = {"amp_drift_frac": float("nan"), "phase_drift_cycles": float("nan")}
    if len(t) < 30 or not (math.isfinite(p_orb) and p_orb > 0.0):
        return empty
    med_t = float(np.median(t))
    m_early = t <= med_t
    m_late = t > med_t
    if int(np.sum(m_early)) < 15 or int(np.sum(m_late)) < 15:
        return empty
    a_full, _ = _fit_k2_amp_phase(t, y, dy, p_orb)
    a_e, p_e = _fit_k2_amp_phase(t[m_early], y[m_early], dy[m_early], p_orb)
    a_l, p_l = _fit_k2_amp_phase(t[m_late], y[m_late], dy[m_late], p_orb)
    if not (math.isfinite(a_full) and math.isfinite(a_e) and math.isfinite(a_l) and a_full > 1e-4):
        return empty
    amp_drift = abs(a_e - a_l) / a_full
    dp = abs(p_e - p_l) % 1.0
    phase_drift = min(dp, 1.0 - dp)
    return {"amp_drift_frac": float(amp_drift), "phase_drift_cycles": float(phase_drift)}


def measure_chromatic_ratio(
    t: np.ndarray,
    y: np.ndarray,
    dy: np.ndarray,
    fc: np.ndarray,
    p_orb: float,
) -> float:
    """Return dual-band amplitude ratio ``A_{2,g} / A_{2,r}`` (``> 1.35`` indicates pulsation)."""
    if not (math.isfinite(p_orb) and p_orb > 0.0):
        return float("nan")
    mg = fc == "zg"
    mr = fc == "zr"
    if int(np.sum(mg)) < 15 or int(np.sum(mr)) < 15:
        return float("nan")
    a_g, _ = _fit_k2_amp_phase(t[mg], y[mg], dy[mg], p_orb)
    a_r, _ = _fit_k2_amp_phase(t[mr], y[mr], dy[mr], p_orb)
    if not (math.isfinite(a_g) and math.isfinite(a_r) and a_r > 1e-4):
        return float("nan")
    return float(a_g / a_r)


def analyze_compact_ztf_lightcurve(
    df_ztf: pd.DataFrame | None,
    ra_g: float,
    dec_g: float,
    p_gaia_vcc: float,
    pmra: float = 0.0,
    pmdec: float = 0.0,
) -> dict[str, Any]:
    """Run all 6 ZTF anti-artifact gates plus ellipsoidal Fourier/stability/color diagnostics."""
    prep = prepare_per_oid_ztf(df_ztf, ra_g, dec_g, pmra=pmra, pmdec=pmdec)
    t, y_rel, dy, raw_err, fc = prep["t"], prep["y_rel"], prep["dy"], prep["raw_magerr"], prep["fc"]
    n_tot = len(t)
    oid_offset = float(prep["max_same_band_oid_offset_mag"])
    p_vcc = _to_finite_float(p_gaia_vcc)

    out: dict[str, Any] = {
        "n_ztf_tot": int(n_tot),
        "n_ztf_g": int(prep["n_g"]),
        "n_ztf_r": int(prep["n_r"]),
        "med_g": float(prep["med_g"]),
        "med_r": float(prep["med_r"]),
        "max_same_band_oid_offset_mag": oid_offset,
        "chi2_red": float("nan"),
        "chi2_red_trim": float("nan"),
        "n_sig_dip_nights": 0,
        "n_sig_bright_nights": 0,
        "ls_period_d": float("nan"),
        "ls_power": 0.0,
        "ls_band_agree": False,
        "period_match": "NO_ZTF_PERIOD",
        "p_eval_d": p_vcc,
        "is_period_alias": False,
        "r2_harm": 0.0,
        "amp_1": 0.0,
        "amp_2": 0.0,
        "amp_3": 0.0,
        "amp_4": 0.0,
        "a1_over_a2": float("nan"),
        "a4_over_a2": float("nan"),
        "minima_diff_mag": float("nan"),
        "amp_pp_model": 0.0,
        "skewness": float("nan"),
        "amp_drift_frac": float("nan"),
        "phase_drift_cycles": float("nan"),
        "amp_g_over_r": float("nan"),
        "ztf_morph_class": "INSUFFICIENT_ZTF",
    }
    if n_tot < 30:
        return out

    med_y = float(np.median(y_rel))
    chi2_red = float(np.sum(((y_rel - med_y) / dy) ** 2) / max(1, n_tot - 1))
    chi2_red_trim = compute_trimmed_chi2_red(y_rel, dy, n_trim=2)
    med_err = float(np.median(raw_err))
    sig_dip = (y_rel >= 0.35) & ((y_rel / np.maximum(raw_err, 1e-4)) >= 5.0)
    bright_ref = np.maximum(np.maximum(raw_err, med_err), 1e-4)
    sig_bright = (y_rel <= -0.45) & ((-y_rel / bright_ref) >= 5.0)
    n_sd_n = _count_distinct_nights(t[sig_dip])
    n_sb_n = _count_distinct_nights(t[sig_bright])

    # Evaluate Fourier harmonics directly at Gaia's orbital period P_orb (or fallback to 2*LS).
    harm = fit_ellipsoidal_harmonics(t, y_rel, dy, p_vcc)
    stab = measure_epoch_stability(t, y_rel, dy, p_vcc)
    amp_gr = measure_chromatic_ratio(t, y_rel, dy, fc, p_vcc)

    p_comb, pow_comb = float("nan"), 0.0
    band_agree = False
    if chi2_red_trim >= 1.6 or harm["r2_harm"] >= 0.16 or n_sd_n >= 4:
        p_comb, pow_comb = _best_non_alias_ls_period(t, y_rel, dy)
        if math.isfinite(p_comb) and pow_comb >= 0.12:
            mg, mr = fc == "zg", fc == "zr"
            if int(np.sum(mg)) >= 15 and int(np.sum(mr)) >= 15:
                p_g, pow_g = _best_non_alias_ls_period(t[mg], y_rel[mg], dy[mg])
                p_r, pow_r = _best_non_alias_ls_period(t[mr], y_rel[mr], dy[mr])
                if pow_g >= 0.10 and pow_r >= 0.10 and _periods_agree(p_g, p_r):
                    band_agree = True

    p_match = _period_ratio_label(p_comb, p_vcc)
    p_eval = p_vcc
    period_doubled = False
    # If Gaia reported half the true orbital period, re-evaluate harmonics at 2*p_vcc for diagnostics.
    if p_match == "DOUBLE_2X" and math.isfinite(p_comb):
        h2 = fit_ellipsoidal_harmonics(t, y_rel, dy, p_comb)
        if h2["r2_harm"] > harm["r2_harm"] + 0.08:
            harm = h2
            stab = measure_epoch_stability(t, y_rel, dy, p_comb)
            amp_gr = measure_chromatic_ratio(t, y_rel, dy, fc, p_comb)
            p_eval = p_comb
            period_doubled = True

    p_eval_alias = bool(
        math.isfinite(p_eval)
        and p_eval > 0.0
        and (bool(is_diurnal_alias(1.0 / p_eval)) or bool(is_diurnal_alias(2.0 / p_eval)))
    )

    out.update(
        {
            "chi2_red": chi2_red,
            "chi2_red_trim": chi2_red_trim,
            "n_sig_dip_nights": n_sd_n,
            "n_sig_bright_nights": n_sb_n,
            "ls_period_d": p_comb,
            "ls_power": pow_comb,
            "ls_band_agree": band_agree,
            "period_match": p_match,
            "p_eval_d": p_eval,
            "is_period_alias": p_eval_alias,
            **harm,
            **stab,
            "amp_g_over_r": amp_gr,
        }
    )

    r2h = harm["r2_harm"]
    a12 = harm["a1_over_a2"]
    a42 = harm["a4_over_a2"]
    mdiff = harm["minima_diff_mag"]
    app = harm["amp_pp_model"]
    ad = stab["amp_drift_frac"]
    pd_cyc = stab["phase_drift_cycles"]
    skew = harm["skewness"]

    achromatic = (not math.isfinite(amp_gr)) or (amp_gr <= 1.35)
    stable = ((not math.isfinite(ad)) or (ad < 0.35)) and ((not math.isfinite(pd_cyc)) or (pd_cyc < 0.10))
    single_hump_or_blue = (math.isfinite(a12) and a12 >= 0.35) or (math.isfinite(amp_gr) and amp_gr > 1.35)
    strongly_single_or_blue = (math.isfinite(a12) and a12 >= 1.0) or (math.isfinite(amp_gr) and amp_gr > 1.35)
    blue_sawtooth = math.isfinite(skew) and skew < -0.2 and math.isfinite(amp_gr) and amp_gr > 1.35
    sharp_fourier = math.isfinite(a42) and a42 >= 0.25 and (not blue_sawtooth)
    sharp_eclipse = sharp_fourier or ((n_sd_n >= 4) and (not strongly_single_or_blue))
    unequal_minima = math.isfinite(mdiff) and app > 1e-4 and mdiff >= 0.12 * app
    sharp_or_unequal = sharp_eclipse or unequal_minima
    drifting = (math.isfinite(ad) and ad >= 0.35) or (math.isfinite(pd_cyc) and pd_cyc >= 0.10)
    match_ok = (p_match in ("HALF_0P5X", "EXACT_1X", "BEAT_0P5X", "BEAT_1X")) or (
        p_match == "DOUBLE_2X" and period_doubled
    )

    if oid_offset >= 0.15 and math.isfinite(chi2_red_trim) and chi2_red_trim < 2.0:
        mcls = "OID_OFFSET_ARTIFACT"
    elif math.isfinite(chi2_red) and chi2_red >= 3.0 and math.isfinite(chi2_red_trim) and chi2_red_trim < 2.0:
        mcls = "SINGLE_FRAME_GLINT"
    elif math.isfinite(chi2_red_trim) and chi2_red_trim < 1.8 and r2h < 0.18:
        mcls = "FLAT_QUIET"
    elif p_eval_alias and r2h >= 0.20:
        mcls = "DIURNAL_OR_RATIONAL_ALIAS"
    elif (
        r2h >= 0.30
        and band_agree
        and match_ok
        and (not p_eval_alias)
        and (not sharp_or_unequal)
        and (not single_hump_or_blue)
        and stable
        and achromatic
    ):
        mcls = "CLEAN_ELLIPSOIDAL"
    elif r2h >= 0.25 and strongly_single_or_blue and (not sharp_eclipse):
        mcls = "CHROMATIC_PULSATOR_OR_SINGLE_HUMP"
    elif r2h >= 0.25 and sharp_or_unequal:
        mcls = "ECLIPSING_SHARP_MINIMA"
    elif r2h >= 0.25 and single_hump_or_blue:
        mcls = "CHROMATIC_PULSATOR_OR_SINGLE_HUMP"
    elif r2h >= 0.20 and drifting:
        mcls = "DRIFTING_SPOTTED_ROTATOR"
    else:
        mcls = "IRREGULAR_OR_UNCONFIRMED"

    out["ztf_morph_class"] = mcls
    return out


def classify_c011_blind(row: dict[str, Any]) -> str:
    """Classify into 5 buckets using ONLY Gaia halos, Legacy Survey, and ZTF (zero VSX leakage)."""
    halo = str(row.get("halo_reason", "CLEAN") or "CLEAN")
    frac = _to_finite_float(row.get("ls_fracflux_r"))
    if halo != "CLEAN" or (math.isfinite(frac) and frac >= 0.50):
        return BUCKET_FP_FLAT_BLEND

    mcls = str(row.get("ztf_morph_class", "INSUFFICIENT_ZTF") or "INSUFFICIENT_ZTF")
    if mcls in ("FLAT_QUIET", "OID_OFFSET_ARTIFACT", "SINGLE_FRAME_GLINT", "DIURNAL_OR_RATIONAL_ALIAS"):
        return BUCKET_FP_FLAT_BLEND
    if mcls == "CLEAN_ELLIPSOIDAL":
        return BUCKET_STRONG_COMPACT
    if mcls == "ECLIPSING_SHARP_MINIMA":
        return BUCKET_ECLIPSING_EW_EA
    if mcls in ("CHROMATIC_PULSATOR_OR_SINGLE_HUMP", "DRIFTING_SPOTTED_ROTATOR"):
        return BUCKET_PULSATOR_ROTATOR
    return BUCKET_INSUFF_UNRESOLVED


def classify_c011_bucket(row: dict[str, Any]) -> tuple[str, str]:
    """Classify one source into the final 5 buckets, incorporating independent VSX truth."""
    halo = str(row.get("halo_reason", "CLEAN") or "CLEAN")
    frac = _to_finite_float(row.get("ls_fracflux_r"))
    if halo != "CLEAN":
        return BUCKET_FP_FLAT_BLEND, halo
    if math.isfinite(frac) and frac >= 0.50:
        return BUCKET_FP_FLAT_BLEND, "LEGACY_SURVEY_HIGH_FRACFLUX"

    mcls = str(row.get("ztf_morph_class", "INSUFFICIENT_ZTF") or "INSUFFICIENT_ZTF")
    vsx_prov = str(row.get("vsx_provenance", "NOT_IN_VSX") or "NOT_IN_VSX")
    vsx_grp = str(row.get("vsx_class_group", "NOT_IN_VSX") or "NOT_IN_VSX")

    if mcls in ("FLAT_QUIET", "OID_OFFSET_ARTIFACT", "SINGLE_FRAME_GLINT", "DIURNAL_OR_RATIONAL_ALIAS"):
        return BUCKET_FP_FLAT_BLEND, mcls
    if vsx_prov == "VSX_INDEP":
        if vsx_grp == "VSX_INDEP_EW_EA_EB":
            return BUCKET_ECLIPSING_EW_EA, "VSX_INDEP_EW_EA_EB"
        if vsx_grp in ("VSX_INDEP_PULSATOR", "VSX_INDEP_ROTATOR"):
            return BUCKET_PULSATOR_ROTATOR, vsx_grp

    blind = classify_c011_blind(row)
    if blind == BUCKET_STRONG_COMPACT:
        return blind, "ZTF_CLEAN_ELLIPSOIDAL"
    if blind == BUCKET_ECLIPSING_EW_EA:
        return blind, "ZTF_ECLIPSING_SHARP_MINIMA"
    if blind == BUCKET_PULSATOR_ROTATOR:
        return blind, f"ZTF_{mcls}"
    return BUCKET_INSUFF_UNRESOLVED, f"ZTF_{mcls}"
