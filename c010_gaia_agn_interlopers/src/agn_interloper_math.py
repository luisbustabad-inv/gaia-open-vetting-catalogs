"""Pure deterministic mathematics for Color #10: Gaia DR3 variable AGN interlopers.

Audits all ZTF-visible (``dec > -28 deg``, ``G >= 13.0``) Gaia DR3 variable AGN candidates
(``gaia_dr3.qso_candidates`` with ``vari_best_class_name = 'AGN'``) whose astrometry fails
the extragalactic zero-motion criterion (``astrometric_selection_flag IS NULL OR = 0``,
``parallax_over_error >= 3`` or ``pm_snr >= 3``).

Embeds all six proven ZTF DR anti-artifact protections from Colors #8 and #9:
1. Per-``(filtercode, oid)`` quiescent median subtraction (eliminates inter-OID offsets).
2. Strict 5-sigma photometric significance with baseline-floored bright-side error gating
   (eliminates heteroscedastic limiting-magnitude bias at ``G >= 19``).
3. Trimmed reduced chi-squared ``chi2_red_trim`` (``n_trim = 2``, kills 1-frame glints).
4. Dual-band Lomb-Scargle period checks with diurnal alias masking (tighter for ``k >= 5``)
   and 1/2-day solar/sidereal beat-alias agreement.
5. Unclipped ``catflags == 0`` photometry preserving deep eclipses and dwarf-nova outbursts.
6. Gaia DR3 optical neighbor and bright-star halo glare vetting out to 30 arcsec.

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

# Final five-bucket vetting classification labels for Color #10.
BUCKET_GALACTIC_EXOTIC_CV = "CONFIRMED_GALACTIC_EXOTIC_OR_CV_INTERLOPER"
BUCKET_GALACTIC_FIELD_STAR = "CONFIRMED_GALACTIC_FIELD_OR_PERIODIC_STAR"
BUCKET_GENUINE_AGN_NOISE = "GENUINE_AGN_OR_QSO_WITH_ASTROMETRIC_NOISE"
BUCKET_BLENDED_CROWDED = "BLENDED_STAR_PLUS_QSO_OR_CROWDED_FIELD"
BUCKET_AMBIGUOUS_INSUFF = "AMBIGUOUS_OR_INSUFFICIENT_DATA"

ALL_BUCKETS = (
    BUCKET_GALACTIC_EXOTIC_CV,
    BUCKET_GALACTIC_FIELD_STAR,
    BUCKET_GENUINE_AGN_NOISE,
    BUCKET_BLENDED_CROWDED,
    BUCKET_AMBIGUOUS_INSUFF,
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


def compute_pm_snr(pm: Any, pmra_err: Any, pmdec_err: Any) -> float:
    """Compute proper-motion signal-to-noise ratio ``pm / sqrt(pmra_err^2 + pmdec_err^2)``."""
    pm_f = _to_finite_float(pm)
    er_a = _to_finite_float(pmra_err)
    er_d = _to_finite_float(pmdec_err)
    if not (math.isfinite(pm_f) and math.isfinite(er_a) and math.isfinite(er_d)):
        return float("nan")
    denom = math.hypot(er_a, er_d)
    if denom <= 0.0:
        return float("nan")
    return float(pm_f / denom)


def compute_pm_chi2_2d(
    pmra: Any,
    pmdec: Any,
    pmra_err: Any,
    pmdec_err: Any,
    pmra_pmdec_corr: Any = 0.0,
) -> float:
    """Compute 2D covariance-aware proper-motion significance ``Q = mu^T C^-1 mu``.

    For 2 degrees of freedom under a bivariate Gaussian null, ``Q >= 11.829`` corresponds
    to ``p = 0.0027`` (3-sigma equivalent). Missing or degenerate ``|rho| >= 1`` correlation
    falls back gracefully to ``rho = 0.0`` (diagonal covariance).
    """
    ma = _to_finite_float(pmra)
    md = _to_finite_float(pmdec)
    ea = _to_finite_float(pmra_err)
    ed = _to_finite_float(pmdec_err)
    if not (math.isfinite(ma) and math.isfinite(md) and math.isfinite(ea) and math.isfinite(ed)):
        return float("nan")
    if ea <= 0.0 or ed <= 0.0:
        return float("nan")
    rho = _to_finite_float(pmra_pmdec_corr)
    if not math.isfinite(rho) or abs(rho) >= 1.0:
        rho = 0.0
    za = ma / ea
    zd = md / ed
    denom = 1.0 - rho * rho
    if denom <= 0.0:
        return float("nan")
    return float(max(0.0, (za * za - 2.0 * rho * za * zd + zd * zd) / denom))


def compute_abs_mag_g(gmag: Any, parallax_mas: Any) -> float:
    """Compute absolute Gaia G magnitude ``G + 5 log10(parallax_mas) - 10`` (NaN if plx <= 0)."""
    g = _to_finite_float(gmag)
    plx = _to_finite_float(parallax_mas)
    if not (math.isfinite(g) and math.isfinite(plx) and plx > 0.0):
        return float("nan")
    return float(g + 5.0 * math.log10(plx) - 10.0)


def is_in_cv_wd_valley(mg: Any, bp_rp: Any) -> bool:
    """Return True if ``(BP-RP, M_G)`` lies in the sub-Main-Sequence WD / CV / hot-subdwarf valley."""
    m = _to_finite_float(mg)
    c = _to_finite_float(bp_rp)
    if not (math.isfinite(m) and math.isfinite(c)):
        return False
    return bool((c < 1.8) and (m > max(3.5 + 3.2 * c, 6.0)))


def classify_wise_ir_regime(w1: Any, w2: Any, w1snr: Any, w2snr: Any) -> str:
    """Classify mid-IR WISE ``W1 - W2`` color into AGN, transitional, stellar, or unreliable."""
    f1 = _to_finite_float(w1)
    f2 = _to_finite_float(w2)
    s1 = _to_finite_float(w1snr)
    s2 = _to_finite_float(w2snr)
    if not (math.isfinite(f1) and math.isfinite(f2) and math.isfinite(s1) and math.isfinite(s2)):
        return "NO_RELIABLE_WISE"
    if s1 < 5.0 or s2 < 5.0:
        return "NO_RELIABLE_WISE"
    color = f1 - f2
    if color >= 0.80:
        return "STRONG_AGN_W1W2"
    if color >= 0.55:
        return "WARM_TRANSITIONAL_W1W2"
    return "STELLAR_PHOTOSPHERE_W1W2"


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


def classify_vsx_source(vsx_name: Any, vsx_type: Any) -> tuple[str, str]:
    """Split AAVSO VSX matches into Gaia auto-copies vs. independent variable classifications.

    Returns ``(vsx_provenance, vsx_class_group)`` where ``vsx_provenance`` is one of
    ``'NOT_IN_VSX'``, ``'VSX_GAIA_AUTO'``, or ``'VSX_INDEP'``.
    """
    name = "" if vsx_name is None or (isinstance(vsx_name, float) and math.isnan(vsx_name)) else str(vsx_name).strip()
    vtype = "" if vsx_type is None or (isinstance(vsx_type, float) and math.isnan(vsx_type)) else str(vsx_type).strip().upper()
    if not name:
        return "NOT_IN_VSX", "NOT_IN_VSX"
    if name.lower().startswith("gaia dr3"):
        return "VSX_GAIA_AUTO", "VSX_GAIA_AUTO"
    if any(tok in vtype for tok in ("AGN", "QSO", "BLLAC", "BLAZAR", "SY")):
        if vtype in ("SYST", "ZAND") or "SYMB" in vtype:
            return "VSX_INDEP", "VSX_INDEP_CV_WD"
        return "VSX_INDEP", "VSX_INDEP_QSO_AGN"
    cv_tokens = ("CV", "UG", "NL", "AM", "DQ", "NA", "NB", "NC", "NR", "SN", "ZZ", "WD", "DB", "DA", "SDB", "ZAND")
    if any(tok == t or t.startswith(tok) for tok in cv_tokens for t in vtype.replace("|", "/").replace("+", "/").split("/")):
        return "VSX_INDEP", "VSX_INDEP_CV_WD"
    per_tokens = ("EA", "EB", "EW", "E", "ELL", "RR", "CEP", "DSCT", "GDOR", "SXPHE", "BY", "RS", "ROT", "ACV", "SXARI", "M", "SR", "LPV")
    if any(tok == t for tok in per_tokens for t in vtype.replace("|", "/").replace("+", "/").split("/")):
        return "VSX_INDEP", "VSX_INDEP_PERIODIC"
    return "VSX_INDEP", "VSX_INDEP_OTHER"


def is_diurnal_alias(
    freq_inv_day: Any,
    tol: float = 0.025,
    multipliers: tuple[float, ...] = (0.5, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0),
) -> Any:
    """Flag frequencies close to solar or sidereal diurnal aliases (0.5, 1..8 c/d).

    Uses ``tol`` for low-order aliases (``k <= 4.0``) and ``min(tol, 0.008)`` c/d for
    higher harmonics (``k >= 5.0``) so genuine short-period stars are not masked.
    """
    was_scalar = np.ndim(freq_inv_day) == 0
    f = np.asarray(freq_inv_day, dtype=np.float64)
    bad = np.zeros(f.shape, dtype=bool)
    for k in multipliers:
        t_k = tol if k <= 4.0 else min(tol, 0.008)
        bad |= np.abs(f - k) <= t_k
        bad |= np.abs(f - k * SIDEREAL_FREQ_INV_DAY) <= t_k
    return bool(bad.item()) if was_scalar else bad


def _periods_agree(p1: float, p2: float, tol: float = 0.02) -> bool:
    """Return True if two periods agree at 1x, 2x, 0.5x, or a 1/2-day solar/sidereal beat alias."""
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
    """Compute reduced chi-squared after dropping the ``n_trim`` largest squared residuals.

    Kills single-frame cosmic-ray, satellite, or asteroid glints that can inflate ordinary
    ``chi2_red`` from ~1.2 to ~100 without suppressing true multi-night variability.
    """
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
    """Filter ZTF DR epochs without sigma-clipping and align each ``(filtercode, oid)`` to zero.

    Only ``catflags == 0`` epochs within ``max_sep_arcsec`` of the epoch-propagated Gaia DR3
    coordinates are retained. Positive ``y_rel`` indicates a faint dip below quiescent baseline.
    """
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
        "n_oids_g": 0,
        "n_oids_r": 0,
        "max_same_band_oid_offset_mag": 0.0,
        "n_dropped_small_oid": 0,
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

    mjd = mjd[good]
    mag = mag[good]
    magerr = magerr[good]
    fc = fc_raw[good]
    oid_raw = oid_raw[good]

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
                o_med = float(np.median(mag[b_idx]))
                kept_idx.append(b_idx)
                y_rel_parts.append(mag[b_idx] - o_med)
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


def _fit_sinusoid_metrics(t: np.ndarray, y: np.ndarray, dy: np.ndarray, period_d: float) -> tuple[float, float]:
    """Return ``(r2, amp_pp)`` for a weighted single-frequency sinusoid fit at ``period_d``."""
    if len(t) < 6 or not (np.isfinite(period_d) and period_d > 0.0):
        return 0.0, 0.0
    w = 1.0 / np.maximum(dy, 1e-4) ** 2
    ph = 2.0 * np.pi * (t / period_d)
    design = np.column_stack([np.ones_like(ph), np.cos(ph), np.sin(ph)])
    sw = np.sqrt(w)
    try:
        beta, *_ = np.linalg.lstsq(design * sw[:, None], y * sw, rcond=None)
    except np.linalg.LinAlgError:
        return 0.0, 0.0
    resid = y - design @ beta
    y_bar = float(np.sum(w * y) / np.sum(w))
    ss_tot = float(np.sum(w * (y - y_bar) ** 2))
    ss_res = float(np.sum(w * resid**2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0.0 else 0.0
    amp_pp = 2.0 * float(np.hypot(beta[1], beta[2]))
    return float(max(0.0, r2)), float(amp_pp)


def _best_non_alias_ls_period(
    t: np.ndarray,
    y: np.ndarray,
    dy: np.ndarray,
    min_period_d: float = 0.04,
    max_period_d: float = 100.0,
    samples_per_peak: int = 4,
) -> tuple[float, float]:
    """Return ``(best_period_d, best_power)`` from Lomb-Scargle after masking diurnal aliases."""
    if len(t) < 15:
        return float("nan"), 0.0
    baseline = float(t[-1] - t[0])
    if baseline <= 0.1:
        return float("nan"), 0.0
    p_max = min(float(max_period_d), 0.85 * baseline)
    if p_max <= min_period_d:
        return float("nan"), 0.0
    f_min = 1.0 / p_max
    f_max = 1.0 / float(min_period_d)
    df = 1.0 / (max(1.0, baseline) * max(1, int(samples_per_peak)))
    n_grid = int(min(150000, max(1000, math.ceil((f_max - f_min) / df))))
    freqs = np.linspace(f_min, f_max, n_grid)
    try:
        ls = LombScargle(t, y, dy)
        # Compute on the uniform grid so Press-Rybicki NFFT ("fast") is valid, then mask aliases.
        power = ls.power(freqs, method="fast")
    except Exception:
        return float("nan"), 0.0
    keep = ~is_diurnal_alias(freqs)
    if int(np.sum(keep)) < 20:
        return float("nan"), 0.0
    freqs = freqs[keep]
    power = power[keep]
    if len(power) == 0 or not np.any(np.isfinite(power)):
        return float("nan"), 0.0
    idx = int(np.nanargmax(power))
    return float(1.0 / freqs[idx]), float(power[idx])


def analyze_agn_ztf_lightcurve(
    df_ztf: pd.DataFrame | None,
    ra_g: float,
    dec_g: float,
    pmra: float = 0.0,
    pmdec: float = 0.0,
) -> dict[str, Any]:
    """Run all six ZTF anti-artifact gates and classify one candidate's optical light curve.

    Returns a flat dictionary of time-domain metrics including ``ztf_class``,
    ``chi2_red``, ``chi2_red_trim``, ``max_same_band_oid_offset_mag``, dual-band 5-sigma
    dip/outburst counts, and non-aliased dual-band Lomb-Scargle period metrics.
    """
    prep = prepare_per_oid_ztf(df_ztf, ra_g, dec_g, pmra=pmra, pmdec=pmdec)
    t = prep["t"]
    y_rel = prep["y_rel"]
    dy = prep["dy"]
    raw_err = prep["raw_magerr"]
    fc = prep["fc"]
    n_tot = len(t)
    oid_offset = float(prep["max_same_band_oid_offset_mag"])

    out: dict[str, Any] = {
        "n_ztf_tot": int(n_tot),
        "n_ztf_g": int(prep["n_g"]),
        "n_ztf_r": int(prep["n_r"]),
        "med_g": float(prep["med_g"]),
        "med_r": float(prep["med_r"]),
        "n_oids_g": int(prep["n_oids_g"]),
        "n_oids_r": int(prep["n_oids_r"]),
        "max_same_band_oid_offset_mag": oid_offset,
        "baseline_d": float(t[-1] - t[0]) if n_tot >= 2 else 0.0,
        "amp_p98_p02": float("nan"),
        "chi2_red": float("nan"),
        "chi2_red_trim": float("nan"),
        "n_sig_dip": 0,
        "n_sig_dip_nights": 0,
        "n_sig_dip_g": 0,
        "n_sig_dip_r": 0,
        "max_dip_mag": float("nan"),
        "n_sig_bright": 0,
        "n_sig_bright_nights": 0,
        "n_sig_bright_g": 0,
        "n_sig_bright_r": 0,
        "max_bright_mag": float("nan"),
        "ls_period_d": float("nan"),
        "ls_power": 0.0,
        "ls_r2": 0.0,
        "ls_amp_pp": 0.0,
        "ls_period_g": float("nan"),
        "ls_period_r": float("nan"),
        "ls_band_agree": False,
        "ztf_class": "INSUFFICIENT_ZTF",
    }
    if n_tot < 30:
        return out

    med_y = float(np.median(y_rel))
    amp = float(np.percentile(y_rel, 98) - np.percentile(y_rel, 2))
    chi2_red = float(np.sum(((y_rel - med_y) / dy) ** 2) / max(1, n_tot - 1))
    chi2_red_trim = compute_trimmed_chi2_red(y_rel, dy, n_trim=2)
    med_err = float(np.median(raw_err))

    # Trap #1: baseline-floored bright-side error eliminates G>=19 heteroscedastic spikes.
    dip_snr = y_rel / np.maximum(raw_err, 1e-4)
    sig_dip = (y_rel >= 0.35) & (dip_snr >= 5.0)
    bright_err_ref = np.maximum(np.maximum(raw_err, med_err), 1e-4)
    sig_bright = (y_rel <= -0.45) & ((-y_rel / bright_err_ref) >= 5.0)

    n_sd = int(np.sum(sig_dip))
    n_sd_n = _count_distinct_nights(t[sig_dip])
    n_sd_g = int(np.sum(sig_dip & (fc == "zg")))
    n_sd_r = int(np.sum(sig_dip & (fc == "zr")))
    max_sd = float(np.max(y_rel[sig_dip])) if n_sd > 0 else float("nan")

    n_sb = int(np.sum(sig_bright))
    n_sb_n = _count_distinct_nights(t[sig_bright])
    n_sb_g = int(np.sum(sig_bright & (fc == "zg")))
    n_sb_r = int(np.sum(sig_bright & (fc == "zr")))
    max_sb = float(np.max(-y_rel[sig_bright])) if n_sb > 0 else float("nan")

    out.update(
        {
            "amp_p98_p02": amp,
            "chi2_red": chi2_red,
            "chi2_red_trim": chi2_red_trim,
            "n_sig_dip": n_sd,
            "n_sig_dip_nights": n_sd_n,
            "n_sig_dip_g": n_sd_g,
            "n_sig_dip_r": n_sd_r,
            "max_dip_mag": max_sd,
            "n_sig_bright": n_sb,
            "n_sig_bright_nights": n_sb_n,
            "n_sig_bright_g": n_sb_g,
            "n_sig_bright_r": n_sb_r,
            "max_bright_mag": max_sb,
        }
    )

    # Dual-band Lomb-Scargle period check only for non-flat sources (saves compute on quiet curves).
    p_comb, pow_comb, r2_comb, amp_pp = float("nan"), 0.0, 0.0, 0.0
    p_g, p_r = float("nan"), float("nan")
    band_agree = False

    if (np.isfinite(chi2_red_trim) and chi2_red_trim >= 1.8) or n_sd_n >= 4 or n_sb_n >= 2:
        p_comb, pow_comb = _best_non_alias_ls_period(t, y_rel, dy)
        if np.isfinite(p_comb) and pow_comb >= 0.12:
            r2_comb, amp_pp = _fit_sinusoid_metrics(t, y_rel, dy, p_comb)
            mask_g = fc == "zg"
            mask_r = fc == "zr"
            if int(np.sum(mask_g)) >= 15 and int(np.sum(mask_r)) >= 15:
                p_g, pow_g = _best_non_alias_ls_period(t[mask_g], y_rel[mask_g], dy[mask_g])
                p_r, pow_r = _best_non_alias_ls_period(t[mask_r], y_rel[mask_r], dy[mask_r])
                if pow_g >= 0.10 and pow_r >= 0.10 and _periods_agree(p_g, p_r):
                    band_agree = True
                elif pow_g >= 0.12 and _periods_agree(p_g, p_comb) and pow_r < 0.08:
                    band_agree = False
            elif int(np.sum(mask_g)) >= 20 or int(np.sum(mask_r)) >= 20:
                band_agree = False

    out.update(
        {
            "ls_period_d": p_comb,
            "ls_power": pow_comb,
            "ls_r2": r2_comb,
            "ls_amp_pp": amp_pp,
            "ls_period_g": p_g,
            "ls_period_r": p_r,
            "ls_band_agree": band_agree,
        }
    )

    # Hierarchical anti-artifact classification.
    dual_dip = (n_sd_n >= 4) and (n_sd_g >= 1) and (n_sd_r >= 1)
    dual_bright = (n_sb_n >= 2) and (n_sb_g >= 1) and (n_sb_r >= 1)

    if (
        chi2_red >= 3.0
        and np.isfinite(chi2_red_trim)
        and chi2_red_trim < 2.5
        and n_sb_n <= 1
        and n_sd_n <= 1
    ):
        ztf_class = "SINGLE_FRAME_GLINT"
    elif band_agree and pow_comb >= 0.15 and r2_comb >= 0.25 and np.isfinite(p_comb) and p_comb < 2.0:
        ztf_class = "PERIODIC_SHORT_OR_EB"
    elif band_agree and pow_comb >= 0.20 and r2_comb >= 0.25 and np.isfinite(p_comb) and p_comb >= 2.0:
        ztf_class = "PERIODIC_LONG_ROTATOR_OR_LPV"
    elif np.isfinite(chi2_red_trim) and chi2_red_trim >= 3.0 and dual_bright and np.isfinite(max_sb) and max_sb >= 0.80:
        ztf_class = "ERUPTIVE_OR_HIGH_AMP_BURSTER"
    elif np.isfinite(chi2_red_trim) and chi2_red_trim >= 2.0 and dual_dip:
        ztf_class = "DEEP_DIPPER_OR_ECLIPSING"
    elif np.isfinite(chi2_red_trim) and (chi2_red_trim >= 3.0 or (amp >= 0.25 and chi2_red_trim >= 2.0)):
        ztf_class = "STOCHASTIC_IRREGULAR_VAR"
    elif oid_offset >= 0.15:
        ztf_class = "OID_OFFSET_ARTIFACT"
    else:
        ztf_class = "FLAT_QUIET"

    out["ztf_class"] = ztf_class
    return out


def _is_exotic_galactic_signature(row: dict[str, Any]) -> bool:
    """Return True if a confirmed star exhibits CV/WD/hot-subdwarf/eruptive/short-P signatures."""
    mg = _to_finite_float(row.get("abs_mag_g"))
    bp_rp = _to_finite_float(row.get("bp_rp"))
    ztf_class = str(row.get("ztf_class", ""))
    p_d = _to_finite_float(row.get("ls_period_d"))
    nuv_g = _to_finite_float(row.get("nuv_minus_g"))
    subtype = str(row.get("desi_subtype", "") or "").upper()
    if any(tok in subtype for tok in ("WD", "CV", "DA", "DB", "DC", "DO", "DZ", "SD")):
        return True
    if is_in_cv_wd_valley(mg, bp_rp):
        return True
    if ztf_class in ("ERUPTIVE_OR_HIGH_AMP_BURSTER", "DEEP_DIPPER_OR_ECLIPSING"):
        return True
    if ztf_class == "PERIODIC_SHORT_OR_EB" and math.isfinite(p_d) and p_d < 0.25:
        return True
    if math.isfinite(nuv_g) and nuv_g < 1.5:
        return True
    return False


def classify_blind_phot_astro(row: dict[str, Any]) -> str:
    """Classify a candidate into 5 buckets using ONLY astrometry, WISE, LS, Gaia halos, and ZTF.

    Strictly forbids DESI DR1 and AAVSO VSX inputs so the resulting labels provide an
    unbiased blind benchmark against DESI DR1 spectroscopic truth (``STAR`` vs ``QSO/GALAXY``).
    """
    halo_reason = str(row.get("halo_reason", "CLEAN") or "CLEAN")
    ls_fracflux_r = _to_finite_float(row.get("ls_fracflux_r"))
    if halo_reason != "CLEAN" or (math.isfinite(ls_fracflux_r) and ls_fracflux_r >= 0.50):
        return BUCKET_BLENDED_CROWDED

    plx_snr = _to_finite_float(row.get("parallax_over_error"))
    pm_snr = _to_finite_float(row.get("pm_snr"))
    ruwe = _to_finite_float(row.get("ruwe"))
    wise_regime = str(row.get("wise_regime", "NO_RELIABLE_WISE") or "NO_RELIABLE_WISE")
    ls_type = str(row.get("ls_type", "") or "").strip().upper()
    ztf_class = str(row.get("ztf_class", "INSUFFICIENT_ZTF") or "INSUFFICIENT_ZTF")
    is_ext_host = ls_type in ("REX", "EXP", "DEV", "SER")
    clean_ruwe = (not math.isfinite(ruwe)) or (ruwe < 1.4)
    very_strong_gal = (
        math.isfinite(plx_snr) and plx_snr >= 5.0 and math.isfinite(pm_snr) and pm_snr >= 5.0 and clean_ruwe
    )
    strong_gal = (
        ((math.isfinite(plx_snr) and plx_snr >= 5.0) or (math.isfinite(pm_snr) and pm_snr >= 5.0)) and clean_ruwe
    )

    # Clear extragalactic AGN/QSO evidence (mid-IR dusty torus or resolved host galaxy).
    if wise_regime == "STRONG_AGN_W1W2" and not (very_strong_gal and ls_type in ("PSF", "")):
        return BUCKET_GENUINE_AGN_NOISE
    if is_ext_host and wise_regime != "STELLAR_PHOTOSPHERE_W1W2" and not very_strong_gal:
        return BUCKET_GENUINE_AGN_NOISE

    # Periodic/dipping ZTF variability favors a star; stochastic brightening alone does NOT
    # because genuine blazars/QSOs routinely exhibit 0.9-1.1 mag red-noise outbursts.
    periodic_ztf = ztf_class in (
        "PERIODIC_SHORT_OR_EB",
        "PERIODIC_LONG_ROTATOR_OR_LPV",
        "DEEP_DIPPER_OR_ECLIPSING",
    )
    blind_row = {k: v for k, v in row.items() if not str(k).startswith("desi_")}
    if very_strong_gal or (strong_gal and wise_regime != "WARM_TRANSITIONAL_W1W2" and not is_ext_host):
        return BUCKET_GALACTIC_EXOTIC_CV if _is_exotic_galactic_signature(blind_row) else BUCKET_GALACTIC_FIELD_STAR
    if (
        wise_regime == "STELLAR_PHOTOSPHERE_W1W2"
        and ls_type in ("PSF", "")
        and clean_ruwe
        and (
            periodic_ztf
            or (math.isfinite(plx_snr) and plx_snr >= 3.5)
            or (math.isfinite(pm_snr) and pm_snr >= 4.0)
        )
    ):
        return BUCKET_GALACTIC_EXOTIC_CV if _is_exotic_galactic_signature(blind_row) else BUCKET_GALACTIC_FIELD_STAR
    if periodic_ztf and wise_regime != "STRONG_AGN_W1W2" and not is_ext_host:
        return BUCKET_GALACTIC_EXOTIC_CV if _is_exotic_galactic_signature(blind_row) else BUCKET_GALACTIC_FIELD_STAR

    return BUCKET_AMBIGUOUS_INSUFF


def classify_color10_final(row: dict[str, Any]) -> tuple[str, str]:
    """Classify one source into the final 5 buckets, incorporating DESI DR1 truth when available.

    Returns ``(final_bucket, decision_reason)``.
    """
    halo_reason = str(row.get("halo_reason", "CLEAN") or "CLEAN")
    ls_fracflux_r = _to_finite_float(row.get("ls_fracflux_r"))
    if halo_reason != "CLEAN":
        return BUCKET_BLENDED_CROWDED, halo_reason
    if math.isfinite(ls_fracflux_r) and ls_fracflux_r >= 0.50:
        return BUCKET_BLENDED_CROWDED, "LEGACY_SURVEY_HIGH_FRACFLUX"

    spectype = str(row.get("desi_spectype", "") or "").strip().upper()
    zwarn_val = _to_finite_float(row.get("desi_zwarn"))
    desi_z = _to_finite_float(row.get("desi_z"))
    desi_ok = bool(spectype) and math.isfinite(zwarn_val) and int(zwarn_val) == 0

    plx_snr = _to_finite_float(row.get("parallax_over_error"))
    pm_snr = _to_finite_float(row.get("pm_snr"))
    ruwe = _to_finite_float(row.get("ruwe"))
    mg = _to_finite_float(row.get("abs_mag_g"))
    bp_rp = _to_finite_float(row.get("bp_rp"))
    clean_ruwe = (not math.isfinite(ruwe)) or (ruwe < 1.4)

    # Physical sanity guard: a clean-RUWE >=10s plx / >=20s PM WD in the valley cannot be a z>0 QSO
    # (catches featureless DC white dwarfs mislabeled as high-z QSOs by automated redrock templates).
    if (
        desi_ok
        and spectype == "QSO"
        and clean_ruwe
        and math.isfinite(plx_snr)
        and plx_snr >= 10.0
        and math.isfinite(pm_snr)
        and pm_snr >= 20.0
        and is_in_cv_wd_valley(mg, bp_rp)
    ):
        return BUCKET_GALACTIC_EXOTIC_CV, "ASTRO_WD_OVERRIDES_DESI_REDROCK_QSO"

    if desi_ok and spectype in ("QSO", "GALAXY") and math.isfinite(desi_z) and desi_z > 0.005:
        return BUCKET_GENUINE_AGN_NOISE, f"DESI_DR1_{spectype}"
    if desi_ok and spectype == "STAR":
        if _is_exotic_galactic_signature(row):
            return BUCKET_GALACTIC_EXOTIC_CV, "DESI_DR1_STAR_EXOTIC_OR_CV"
        return BUCKET_GALACTIC_FIELD_STAR, "DESI_DR1_STAR_FIELD"

    # Independent VSX confirmation only when no DESI spectrum exists.
    vsx_prov = str(row.get("vsx_provenance", "NOT_IN_VSX") or "NOT_IN_VSX")
    vsx_grp = str(row.get("vsx_class_group", "NOT_IN_VSX") or "NOT_IN_VSX")
    if vsx_prov == "VSX_INDEP":
        if vsx_grp == "VSX_INDEP_QSO_AGN":
            return BUCKET_GENUINE_AGN_NOISE, "VSX_INDEP_QSO_AGN"
        if vsx_grp == "VSX_INDEP_CV_WD":
            return BUCKET_GALACTIC_EXOTIC_CV, "VSX_INDEP_CV_WD"
        if vsx_grp == "VSX_INDEP_PERIODIC":
            return BUCKET_GALACTIC_FIELD_STAR, "VSX_INDEP_PERIODIC"

    blind_bucket = classify_blind_phot_astro(row)
    if blind_bucket == BUCKET_GENUINE_AGN_NOISE:
        return blind_bucket, "PHOT_ASTRO_AGN_IR_OR_HOST"
    if blind_bucket == BUCKET_GALACTIC_EXOTIC_CV:
        return blind_bucket, "PHOT_ASTRO_GALACTIC_EXOTIC"
    if blind_bucket == BUCKET_GALACTIC_FIELD_STAR:
        return blind_bucket, "PHOT_ASTRO_GALACTIC_FIELD"
    return BUCKET_AMBIGUOUS_INSUFF, "BORDERLINE_3SIG_INSUFF_EVIDENCE"
