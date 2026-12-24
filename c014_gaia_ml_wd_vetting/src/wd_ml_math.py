"""Mathematical, astrometric, spectral, and ZTF dual-regime time-series helpers for Color #14.

All functions operate deterministically on in-memory arrays or DataFrames with zero network I/O
so they can be unit-tested offline. Avoids ``iterrows()`` and ``float64`` rounding of 19-digit
Gaia DR3 ``source_id`` values.
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np
import pandas as pd
from astropy.timeseries import BoxLeastSquares, LombScargle

DAYS_PER_JULIAN_YEAR = 365.25
SIDEREAL_FREQ_INV_DAY = 1.002737909350795
GAIA_DR3_EPOCH_MJD = 57388.5  # J2016.0
J2000_EPOCH_MJD = 51544.5  # J2000.0
ZTF_MEAN_EPOCH_MJD = 59215.0  # ~2021.0
SYNODIC_MONTH_D = 29.530588
SAFE_NA_VALUES = ["", "null", "NULL", "nan", "NaN"]


def _to_float(val: Any) -> float:
    """Convert a scalar value safely to a finite float or NaN."""
    if val is None:
        return float("nan")
    try:
        out = float(val)
    except (TypeError, ValueError):
        return float("nan")
    return out if math.isfinite(out) else float("nan")


def propagate_ra_dec(
    ra_deg: Any,
    dec_deg: Any,
    pmra_mas_yr: Any,
    pmdec_mas_yr: Any,
    mjd_from: float,
    mjd_to: Any,
) -> tuple[Any, Any]:
    """Propagate equatorial coordinates linearly using Gaia proper motions (mas/yr).

    Missing/non-finite proper motions are treated cleanly as ``0.0`` mas/yr.
    Divides ``pmra`` by ``cos(dec)`` as required by the Gaia DR3 convention.
    """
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
    ddec_deg = (pmdec_arr * dt_yr) / 3_600_000.0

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


def classify_wd_instability_strip(
    teff_h: Any,
    teff_he: Any,
    logg_h: Any,
    abs_mag_g: Any,
    bp_rp: Any,
    sdss_class: Any = "",
) -> str:
    """Classify physical white-dwarf instability strip membership respecting SDSS atmospheres.

    Gentile Fusillo+21 (``maincat``) reports both ``TeffH`` and ``TeffHe`` for nearly all stars
    regardless of true composition. Therefore ``DBV_V777_HER`` is restricted to spectroscopically
    confirmed He-atmosphere white dwarfs (``DB``, ``DBA``, ``DBZ``, ``DBZA``, ``DBQ``), while
    unconfirmed ``21-32 kK`` stars without an SDSS spectrum receive ``DBV_CAND_NO_SPEC``.
    """
    th = _to_float(teff_h)
    the = _to_float(teff_he)
    _ = _to_float(logg_h)
    mg = _to_float(abs_mag_g)
    col = _to_float(bp_rp)
    sc = (
        ""
        if (sdss_class is None or (isinstance(sdss_class, float) and not math.isfinite(sdss_class)))
        else str(sdss_class).strip().upper()
    )
    if sc == "NAN":
        sc = ""

    he_spec_classes = {"DB", "DBA", "DBZ", "DBZA", "DBQ"}
    non_dav_spec_classes = {
        "DB",
        "DBA",
        "DBZ",
        "DBZA",
        "DZBA",
        "DQ",
        "HOTDQ",
        "DC",
        "DO",
        "DOZ",
        "PG1159",
        "CV",
        "STAR",
        "QSO",
    }

    if sc == "PG1159" or (
        sc not in ("DA", "DA_MS", "CV", "STAR", "QSO")
        and ((math.isfinite(th) and th >= 60000.0) or (math.isfinite(the) and the >= 60000.0))
    ):
        return "GW_VIR_DOV"
    if math.isfinite(mg) and mg < 7.8:
        return "LUMINOUS_NON_WD"
    if sc not in non_dav_spec_classes and (
        (math.isfinite(th) and 10000.0 <= th <= 13600.0)
        or (
            (not math.isfinite(th))
            and math.isfinite(col)
            and math.isfinite(mg)
            and (-0.12 <= col <= 0.16)
            and (11.0 <= mg <= 12.8)
        )
    ):
        return "DAV_ZZ_CETI"
    if sc in he_spec_classes and math.isfinite(the) and 21000.0 <= the <= 32000.0:
        return "DBV_V777_HER"
    if sc == "" and math.isfinite(the) and 21000.0 <= the <= 32000.0:
        return "DBV_CAND_NO_SPEC"
    return "OFF_STRIP_WD"


def is_diurnal_alias(freqs: np.ndarray, tol: float = 0.025) -> np.ndarray:
    """Flag solar/sidereal diurnal, rational, and lunar synodic alias frequencies (c/d)."""
    f = np.asarray(freqs, dtype=np.float64)
    bad = np.zeros_like(f, dtype=bool)
    multipliers = (
        1.0 / 6.0,
        1.0 / 5.0,
        1.0 / 4.0,
        1.0 / 3.0,
        0.5,
        2.0 / 3.0,
        1.0,
        4.0 / 3.0,
        1.5,
        5.0 / 3.0,
        2.0,
        2.5,
        3.0,
        10.0 / 3.0,
        4.0,
        *tuple(float(k) for k in range(5, 49)),
    )
    for k in multipliers:
        t_k = tol if k <= 4.0 else min(tol, 0.008)
        bad |= (np.abs(f - k) <= t_k) | (np.abs(f - k * SIDEREAL_FREQ_INV_DAY) <= t_k)

    lunar_f = 1.0 / SYNODIC_MONTH_D
    for base in (1.0, 2.0):
        for sgn in (-1.0, 1.0):
            bad |= np.abs(f - (base + sgn * lunar_f)) <= 0.012
    return bad


def is_high_freq_diurnal_harmonic(
    freqs: np.ndarray,
    tol: float = 0.010,
    sidereal_max_freq: float = 100.0,
) -> np.ndarray:
    """Flag integer solar harmonics (and sidereal harmonics up to ``sidereal_max_freq``) in Regime B."""
    f = np.asarray(freqs, dtype=np.float64)
    bad = np.abs(f - np.round(f)) <= tol
    low_hf = f <= sidereal_max_freq
    bad |= low_hf & (np.abs(f - np.round(f / SIDEREAL_FREQ_INV_DAY) * SIDEREAL_FREQ_INV_DAY) <= tol)
    return bad


def periods_agree_with_alias(p1: float, p2: float, tol: float = 0.02) -> bool:
    """Check whether two periods agree directly, by a factor of 2, or via 1/2-d sidereal beats."""
    if not (math.isfinite(p1) and math.isfinite(p2) and p1 > 0.0 and p2 > 0.0):
        return False
    ratio = p1 / p2
    if any(abs(ratio - r) / r <= tol for r in (1.0, 2.0, 0.5)):
        return True
    df = abs(1.0 / p1 - 1.0 / p2)
    return any(abs(df - k) <= tol or abs(df - k * SIDEREAL_FREQ_INV_DAY) <= tol for k in (1.0, 2.0))


def compute_trimmed_chi2_red(y_rel: np.ndarray, dy: np.ndarray, n_trim: int = 2) -> float:
    """Compute reduced chi-squared after dropping the ``n_trim`` largest squared residuals (Trap #2)."""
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


def _compute_chi2_red(y_rel: np.ndarray, dy: np.ndarray) -> float:
    """Compute ordinary reduced chi-squared around the median."""
    y = np.asarray(y_rel, dtype=np.float64)
    e = np.maximum(np.asarray(dy, dtype=np.float64), 1e-4)
    ok = np.isfinite(y) & np.isfinite(e)
    y, e = y[ok], e[ok]
    if len(y) < 3:
        return float("nan")
    med_y = float(np.median(y))
    return float(np.sum(((y - med_y) / e) ** 2) / max(1, len(y) - 1))


def _fit_sinusoid_amp(t: np.ndarray, y: np.ndarray, dy: np.ndarray, freq_cd: float) -> float:
    """Fit ``c0 + A cos(2 pi f t) + B sin(2 pi f t)`` and return semi-amplitude ``sqrt(A^2 + B^2)``."""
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


def _compute_box_snr_for_subset(
    t: np.ndarray,
    y_neg: np.ndarray,
    dy_hom: np.ndarray,
    period_d: float,
    t0_d: float,
    dur_d: float,
) -> tuple[float, float, int, int]:
    """Compute homoscedastic box-transit SNR, depth, in-transit count, and unique nights."""
    if len(t) < 10 or period_d <= 0.0:
        return 0.0, 0.0, 0, 0
    phase = ((t - t0_d + 0.5 * period_d) % period_d) - 0.5 * period_d
    in_tr = np.abs(phase) <= 0.5 * dur_d
    n_in = int(np.sum(in_tr))
    n_out = int(len(t) - n_in)
    if n_in < 2 or n_out < 5:
        return 0.0, 0.0, n_in, int(len(np.unique(np.floor(t[in_tr]).astype(np.int64)))) if n_in else 0
    # y_neg = -y_rel, so eclipse dips (y_rel > 0) are negative in y_neg -> depth = mean_out - mean_in
    depth = float(np.median(y_neg[~in_tr]) - np.mean(y_neg[in_tr]))
    sigma = float(np.median(dy_hom))
    err_depth = sigma * math.sqrt(1.0 / n_in + 1.0 / n_out)
    snr = depth / max(err_depth, 1e-6)
    nights = np.floor(t[in_tr]).astype(np.int64)
    return float(snr), float(depth), n_in, int(len(np.unique(nights)))


def _compute_lono_snr(
    t: np.ndarray,
    y_neg: np.ndarray,
    dy_hom: np.ndarray,
    period_d: float,
    t0_d: float,
    dur_d: float,
) -> float:
    """Compute leave-one-night-out box SNR by dropping the night with the most in-transit points."""
    phase = ((t - t0_d + 0.5 * period_d) % period_d) - 0.5 * period_d
    in_tr = np.abs(phase) <= 0.5 * dur_d
    if int(np.sum(in_tr)) < 3:
        return 0.0
    nights_all = np.floor(t).astype(np.int64)
    vals, cnts = np.unique(nights_all[in_tr], return_counts=True)
    if len(vals) < 2:
        return 0.0
    worst_night = int(vals[int(np.argmax(cnts))])
    keep = nights_all != worst_night
    snr_lono, _, _, _ = _compute_box_snr_for_subset(t[keep], y_neg[keep], dy_hom[keep], period_d, t0_d, dur_d)
    return float(snr_lono)


def _rfft_ls_peak(
    t: np.ndarray,
    y: np.ndarray,
    dy_hom: np.ndarray,
    f_min: float,
    f_max: float,
    dt_bin: float,
    *,
    mask_aliases: bool = False,
    alias_fn: Any = None,
    n_peaks: int = 20,
) -> tuple[float, float, float]:
    """Pre-screen ``[f_min, f_max]`` via zero-padded ``rfft`` and refine top peaks with exact LS.

    Returns ``(best_freq_cd, best_power, log10_fap)`` or ``(nan, nan, nan)`` when no peak is valid.
    """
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

    active_alias_fn = alias_fn if alias_fn is not None else (is_diurnal_alias if mask_aliases else None)
    m_band = (freqs_r >= f_min) & (freqs_r <= f_max)
    if active_alias_fn is not None:
        m_band &= ~active_alias_fn(freqs_r)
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

    min_sep = max(0.01, 2.0 / baseline)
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
    if active_alias_fn is not None:
        f_ref = f_ref[~active_alias_fn(f_ref)]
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


def analyze_ztf_wd_curve(
    df_ztf: pd.DataFrame | None,
    ra_g: float,
    dec_g: float,
    pmra: float,
    pmdec: float,
    max_sep_arcsec: float = 2.0,
) -> dict[str, Any]:
    """Run unclipped ZTF DR multi-OID alignment plus orbital/BLS and ZZ Ceti pulsation searches."""
    empty: dict[str, Any] = {
        "n_ztf_tot": 0,
        "n_ztf_g": 0,
        "n_ztf_r": 0,
        "ztf_baseline_yr": float("nan"),
        "ztf_med_g": float("nan"),
        "ztf_med_r": float("nan"),
        "ztf_med_err_g": float("nan"),
        "ztf_med_err_r": float("nan"),
        "ztf_max_oid_offset_mag": 0.0,
        "ztf_chi2_red_g": float("nan"),
        "ztf_chi2_red_r": float("nan"),
        "ztf_chi2_trim_g": float("nan"),
        "ztf_chi2_trim_r": float("nan"),
        "ztf_chi2_trim_comb": float("nan"),
        "ztf_chi2_trim_min_dual": float("nan"),
        "ztf_wrms_comb": float("nan"),
        "ztf_range_comb": float("nan"),
        "n_dip_5sig_g": 0,
        "n_dip_5sig_r": 0,
        "n_bright_5sig_g": 0,
        "n_bright_5sig_r": 0,
        "max_dip_mag_comb": float("nan"),
        "max_bright_mag_comb": float("nan"),
        "ztf_orb_ls_period_d": float("nan"),
        "ztf_orb_ls_power": float("nan"),
        "ztf_orb_ls_log10_fap": float("nan"),
        "ztf_orb_ls_amp_mag": float("nan"),
        "ztf_orb_dual_agree": False,
        "ztf_low_freq_power": float("nan"),
        "ztf_bls_period_d": float("nan"),
        "ztf_bls_snr": float("nan"),
        "ztf_bls_depth_mag": float("nan"),
        "ztf_bls_n_in": 0,
        "ztf_bls_n_nights": 0,
        "ztf_bls_snr_lono": float("nan"),
        "ztf_puls_period_s": float("nan"),
        "ztf_puls_freq_cd": float("nan"),
        "ztf_puls_power": float("nan"),
        "ztf_puls_log10_fap": float("nan"),
        "ztf_puls_lono_log10_fap": float("nan"),
        "ztf_puls_amp_mag": float("nan"),
        "ztf_puls_amp_g": float("nan"),
        "ztf_puls_amp_r": float("nan"),
        "ztf_puls_dual_snr": float("nan"),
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
        df["oid"] = 0
    oid_list = []
    for v in df["oid"].tolist():
        if isinstance(v, (int, np.integer)):
            oid_list.append(int(v))
        else:
            s = "" if v is None else str(v).strip()
            oid_list.append(int(s) if s and s.lstrip("-").isdigit() else 0)
    df["oid_int"] = np.asarray(oid_list, dtype=np.int64)

    # Retain (filtercode, oid) groups with >= 5 epochs and compute per-OID median offsets (Trap #3).
    grp_sizes = df.groupby(["filtercode", "oid_int"])["mag"].transform("size")
    df = df[grp_sizes >= 5].copy()
    if df.empty:
        return empty

    max_oid_offset = 0.0
    for band in ("zg", "zr"):
        sub_b = df[df["filtercode"] == band]
        if sub_b.empty:
            continue
        oid_meds = sub_b.groupby("oid_int")["mag"].median().to_numpy(dtype=np.float64)
        if len(oid_meds) >= 2:
            max_oid_offset = max(max_oid_offset, float(np.max(oid_meds) - np.min(oid_meds)))

    df["y_rel"] = df["mag"] - df.groupby(["filtercode", "oid_int"])["mag"].transform("median")
    df = df.sort_values("mjd").reset_index(drop=True)

    df_g = df[df["filtercode"] == "zg"]
    df_r = df[df["filtercode"] == "zr"]
    n_g, n_r, n_tot = int(len(df_g)), int(len(df_r)), int(len(df))

    def _band_stats(sub: pd.DataFrame) -> tuple[float, float, float, float, int, int]:
        """Compute per-band median magnitude, noise floor, raw/trimmed chi2, and 5-sigma alert counts."""
        if sub.empty:
            return float("nan"), float("nan"), float("nan"), float("nan"), 0, 0
        m = sub["mag"].to_numpy(dtype=np.float64)
        y = sub["y_rel"].to_numpy(dtype=np.float64)
        e = sub["magerr"].to_numpy(dtype=np.float64)
        med_m = float(np.median(m))
        med_e = float(np.median(e))
        c2 = _compute_chi2_red(y, e)
        c2t = compute_trimmed_chi2_red(y, e, n_trim=2)
        n_dip = int(np.sum((y >= 0.20) & (y / np.maximum(e, 1e-4) >= 5.0)))
        # Trap #1: floor bright-side error by median error to resist faint-limit bias.
        e_br = np.maximum(np.maximum(e, med_e), 1e-4)
        n_br = int(np.sum((y <= -0.20) & (-y / e_br >= 5.0)))
        return med_m, med_e, c2, c2t, n_dip, n_br

    med_g, med_eg, c2_g, c2t_g, ndip_g, nbr_g = _band_stats(df_g)
    med_r, med_er, c2_r, c2t_r, ndip_r, nbr_r = _band_stats(df_r)

    t = df["mjd"].to_numpy(dtype=np.float64)
    y = df["y_rel"].to_numpy(dtype=np.float64)
    dy = df["magerr"].to_numpy(dtype=np.float64)
    baseline_d = float(np.max(t) - np.min(t)) if n_tot >= 2 else 0.0
    baseline_yr = baseline_d / DAYS_PER_JULIAN_YEAR

    c2t_comb = compute_trimmed_chi2_red(y, dy, n_trim=2)
    c2t_min_dual = float(min(c2t_g, c2t_r)) if (n_g >= 15 and n_r >= 15 and math.isfinite(c2t_g) and math.isfinite(c2t_r)) else float("nan")
    w = 1.0 / np.maximum(dy, 1e-4) ** 2
    wrms = float(math.sqrt(np.sum(w * y * y) / np.sum(w))) if n_tot >= 2 else float("nan")
    rng_comb = float(np.percentile(y, 98) - np.percentile(y, 2)) if n_tot >= 2 else float("nan")

    if n_tot >= 10:
        sy = np.sort(y)
        max_dip = float(sy[-3])
        max_bright = float(-sy[2])
    else:
        max_dip = float("nan")
        max_bright = float("nan")

    out = dict(empty)
    out.update({
        "n_ztf_tot": n_tot,
        "n_ztf_g": n_g,
        "n_ztf_r": n_r,
        "ztf_baseline_yr": baseline_yr,
        "ztf_med_g": med_g,
        "ztf_med_r": med_r,
        "ztf_med_err_g": med_eg,
        "ztf_med_err_r": med_er,
        "ztf_max_oid_offset_mag": max_oid_offset,
        "ztf_chi2_red_g": c2_g,
        "ztf_chi2_red_r": c2_r,
        "ztf_chi2_trim_g": c2t_g,
        "ztf_chi2_trim_r": c2t_r,
        "ztf_chi2_trim_comb": c2t_comb,
        "ztf_chi2_trim_min_dual": c2t_min_dual,
        "ztf_wrms_comb": wrms,
        "ztf_range_comb": rng_comb,
        "n_dip_5sig_g": ndip_g,
        "n_dip_5sig_r": ndip_r,
        "n_bright_5sig_g": nbr_g,
        "n_bright_5sig_r": nbr_r,
        "max_dip_mag_comb": max_dip,
        "max_bright_mag_comb": max_bright,
    })

    # Homoscedastic uncertainty prevents deep eclipses from being crushed by 1/magerr^2 (Trap #12).
    sigma_hom = max(float(np.median(dy)), 0.015)
    dy_hom = np.full_like(y, sigma_hom)

    # Regime A: Orbital / Rotational / Eclipsing (0.2 - 48.0 c/d, P >= 1800 s; zero overlap w/ Regime B)
    if n_tot >= 30 and baseline_d > 10.0 and float(np.std(y)) > 0.0:
        low_f_grid = np.linspace(0.002, 5.0, 5000)
        out["ztf_low_freq_power"] = float(np.max(LombScargle(t, y, dy_hom, nterms=1).power(low_f_grid)))

        best_f, best_p, log10_fap = _rfft_ls_peak(
            t, y, dy_hom, 0.2, 48.0, 1.0 / (2.0 * 60.0), mask_aliases=True, n_peaks=20
        )
        if math.isfinite(best_f):
            amp = _fit_sinusoid_amp(t, y, dy_hom, best_f)
            dual_agree = False
            if n_g >= 20 and n_r >= 20:
                per_band = []
                for sb in (df_g, df_r):
                    tb = sb["mjd"].to_numpy(dtype=np.float64)
                    yb = sb["y_rel"].to_numpy(dtype=np.float64)
                    db = np.full_like(yb, max(float(np.median(sb["magerr"].to_numpy(dtype=np.float64))), 0.015))
                    if float(np.max(tb) - np.min(tb)) > 10.0 and float(np.std(yb)) > 0.0:
                        fb_best, _, _ = _rfft_ls_peak(
                            tb, yb, db, 0.2, 48.0, 1.0 / (2.0 * 60.0), mask_aliases=True, n_peaks=15
                        )
                        if math.isfinite(fb_best):
                            per_band.append(1.0 / fb_best)
                if len(per_band) == 2:
                    dual_agree = bool(periods_agree_with_alias(per_band[0], per_band[1]))

            out.update({
                "ztf_orb_ls_period_d": 1.0 / best_f,
                "ztf_orb_ls_power": best_p,
                "ztf_orb_ls_log10_fap": log10_fap,
                "ztf_orb_ls_amp_mag": amp,
                "ztf_orb_dual_agree": dual_agree,
            })

        # Homoscedastic dense BLS (0.5 - 48.0 c/d, 120k freqs + top-5 LONO selection)
        freqs_bls = np.linspace(0.5, 48.0, 120_000)
        freqs_bls = freqs_bls[~is_diurnal_alias(freqs_bls)]
        if len(freqs_bls) > 0:
            periods_bls = 1.0 / freqs_bls
            y_neg = -np.clip(y, -0.5, 4.0)
            durations = np.array([0.004, 0.008, 0.015], dtype=np.float64)
            bls = BoxLeastSquares(t, y_neg, dy_hom)
            bls_res = bls.power(periods_bls, durations, objective="snr")
            pow_arr = np.asarray(bls_res.power, dtype=np.float64)
            k_top = min(len(pow_arr), 150)
            cand_idx = np.argpartition(pow_arr, -k_top)[-k_top:]
            cand_idx = cand_idx[np.argsort(pow_arr[cand_idx])[::-1]]
            chosen_peaks: list[int] = []
            chosen_freqs: list[float] = []
            for ci in cand_idx:
                cf = float(1.0 / bls_res.period[ci])
                if all(abs(cf - pf) >= 0.01 for pf in chosen_freqs):
                    chosen_peaks.append(int(ci))
                    chosen_freqs.append(cf)
                if len(chosen_peaks) >= 5:
                    break

            best_score = (-1, -1e9, -1e9)
            best_vals: tuple[float, float, float, int, int, float] | None = None
            for bi in chosen_peaks:
                b_per = float(bls_res.period[bi])
                b_t0 = float(bls_res.transit_time[bi])
                b_dur = float(bls_res.duration[bi])
                b_snr = float(bls_res.power[bi])
                b_depth = float(bls_res.depth[bi])
                _, _, n_in, n_nights = _compute_box_snr_for_subset(t, y_neg, dy_hom, b_per, b_t0, b_dur)
                snr_lono = _compute_lono_snr(t, y_neg, dy_hom, b_per, b_t0, b_dur)
                score = (1 if n_nights >= 2 else 0, snr_lono, b_snr)
                if score > best_score:
                    best_score = score
                    best_vals = (b_per, b_snr, b_depth, n_in, n_nights, snr_lono)

            if best_vals is not None:
                b_per, b_snr, b_depth, n_in, n_nights, snr_lono = best_vals
                out.update({
                    "ztf_bls_period_d": b_per,
                    "ztf_bls_snr": b_snr,
                    "ztf_bls_depth_mag": b_depth,
                    "ztf_bls_n_in": n_in,
                    "ztf_bls_n_nights": n_nights,
                    "ztf_bls_snr_lono": snr_lono,
                })

    # Regime B: High-Frequency Pulsation / Ultra-Rapid Band (48.05 - 720.0 c/d, P = 120 - 1798 s)
    if n_tot >= 40 and baseline_d > 10.0 and float(np.std(y)) > 0.0:
        best_fp, best_pp, log10_fap_p = _rfft_ls_peak(
            t,
            y,
            dy_hom,
            48.05,
            720.0,
            1.0 / (2.0 * 750.0),
            alias_fn=is_high_freq_diurnal_harmonic,
            n_peaks=20,
        )
        if math.isfinite(best_fp):
            amp_p = _fit_sinusoid_amp(t, y, dy_hom, best_fp)

            # Mandatory leave-one-night-out check (drops the single densest ZTF night).
            nights = np.floor(t).astype(np.int64)
            u_nights, cnt_nights = np.unique(nights, return_counts=True)
            lono_log10_fap = 0.0
            if len(u_nights) >= 2:
                worst_night = int(u_nights[int(np.argmax(cnt_nights))])
                keep = nights != worst_night
                if int(np.sum(keep)) >= 30 and float(np.std(y[keep])) > 0.0:
                    f_lono_win = np.linspace(max(48.05, best_fp - 0.005), min(720.0, best_fp + 0.005), 41)
                    ls_lono = LombScargle(t[keep], y[keep], dy_hom[keep], nterms=1)
                    p_lono = float(np.max(ls_lono.power(f_lono_win)))
                    try:
                        fap_lono = float(
                            ls_lono.false_alarm_probability(p_lono, minimum_frequency=48.05, maximum_frequency=720.0)
                        )
                        lono_log10_fap = float(math.log10(max(fap_lono, 1e-300))) if math.isfinite(fap_lono) else 0.0
                    except Exception:
                        lono_log10_fap = 0.0

            amp_g, amp_r, dual_snr = float("nan"), float("nan"), float("nan")
            band_snrs = []
            for code, sb in (("zg", df_g), ("zr", df_r)):
                if len(sb) >= 25:
                    tb = sb["mjd"].to_numpy(dtype=np.float64)
                    yb = sb["y_rel"].to_numpy(dtype=np.float64)
                    db = np.full_like(yb, max(float(np.median(sb["magerr"].to_numpy(dtype=np.float64))), 0.015))
                    if float(np.max(tb) - np.min(tb)) > 10.0 and float(np.std(yb)) > 0.0:
                        f_win = np.linspace(max(48.05, best_fp - 0.005), min(720.0, best_fp + 0.005), 41)
                        pw = LombScargle(tb, yb, db, nterms=1).power(f_win)
                        f_loc = float(f_win[int(np.argmax(pw))])
                        amp_loc = _fit_sinusoid_amp(tb, yb, db, f_loc)
                        # Approximate amplitude SNR in this band relative to median error / sqrt(N/2)
                        noise_amp = float(np.median(db)) * math.sqrt(2.0 / max(len(sb), 1))
                        snr_loc = amp_loc / max(noise_amp, 1e-5)
                        band_snrs.append(snr_loc)
                        if code == "zg":
                            amp_g = amp_loc
                        else:
                            amp_r = amp_loc
            if len(band_snrs) == 2:
                dual_snr = float(min(band_snrs))

            out.update({
                "ztf_puls_period_s": 86400.0 / best_fp,
                "ztf_puls_freq_cd": best_fp,
                "ztf_puls_power": best_pp,
                "ztf_puls_log10_fap": log10_fap_p,
                "ztf_puls_lono_log10_fap": lono_log10_fap,
                "ztf_puls_amp_mag": amp_p,
                "ztf_puls_amp_g": amp_g,
                "ztf_puls_amp_r": amp_r,
                "ztf_puls_dual_snr": dual_snr,
            })

    return out


# Final 5-bucket classification constants for Color #14.
BUCKET_PULSATOR = "CONFIRMED_OR_STRONG_WD_PULSATOR"
BUCKET_BINARY_ROT_CV = "CONFIRMED_OR_STRONG_WD_BINARY_ROTATOR_OR_CV"
BUCKET_LUMINOUS_NON_WD = "LUMINOUS_HOT_SUBDWARF_OR_NON_WD_INTERLOPER"
BUCKET_BLENDED_OR_FLAT_FP = "BLENDED_HALO_OR_UNCONFIRMED_FLAT_FP"
BUCKET_UNRESOLVED_OR_SOUTH = "LOW_ZTF_SOUTHERN_OR_UNRESOLVED_WD_CANDIDATE"


def _is_true(val: Any) -> bool:
    """Parse boolean CSV cells safely without pandas FutureWarnings."""
    if isinstance(val, (bool, np.bool_)):
        return bool(val)
    return str(val).strip().lower() in ("true", "1", "1.0")


def classify_blind_wd_physics(row: dict[str, Any]) -> tuple[str, str]:
    """Classify a Gaia DR3 ML 'WD' candidate strictly from physics (zero VSX/Guidry labels)."""
    mg = _to_float(row.get("abs_mag_g"))
    pwd = _to_float(row.get("gf21_pwd"))
    strip = str(row.get("instability_strip", "") or "").strip()
    halo = str(row.get("halo_class", "CLEAN") or "CLEAN").strip()
    sdss_cls = str(row.get("gf21_sdss_class", "") or "").strip().upper()
    n_ztf_f = _to_float(row.get("n_ztf_tot"))
    n_ztf = int(n_ztf_f) if math.isfinite(n_ztf_f) else 0
    c2t = _to_float(row.get("ztf_chi2_trim_comb"))
    pfap = _to_float(row.get("ztf_puls_log10_fap"))
    plono = _to_float(row.get("ztf_puls_lono_log10_fap"))
    ppow = _to_float(row.get("ztf_puls_power"))
    pdsnr = _to_float(row.get("ztf_puls_dual_snr"))
    ofap = _to_float(row.get("ztf_orb_ls_log10_fap"))
    opow = _to_float(row.get("ztf_orb_ls_power"))
    plow = _to_float(row.get("ztf_low_freq_power"))
    odual = _is_true(row.get("ztf_orb_dual_agree"))
    blono = _to_float(row.get("ztf_bls_snr_lono"))
    bnin_f = _to_float(row.get("ztf_bls_n_in"))
    bnng_f = _to_float(row.get("ztf_bls_n_nights"))
    bnin = int(bnin_f) if math.isfinite(bnin_f) else 0
    bnng = int(bnng_f) if math.isfinite(bnng_f) else 0
    bdep = _to_float(row.get("ztf_bls_depth_mag"))
    mdip = _to_float(row.get("max_dip_mag_comb"))
    mbr = _to_float(row.get("max_bright_mag_comb"))
    ng5 = int(_to_float(row.get("n_bright_5sig_g"))) if math.isfinite(_to_float(row.get("n_bright_5sig_g"))) else 0
    nr5 = int(_to_float(row.get("n_bright_5sig_r"))) if math.isfinite(_to_float(row.get("n_bright_5sig_r"))) else 0
    dg5 = int(_to_float(row.get("n_dip_5sig_g"))) if math.isfinite(_to_float(row.get("n_dip_5sig_g"))) else 0
    dr5 = int(_to_float(row.get("n_dip_5sig_r"))) if math.isfinite(_to_float(row.get("n_dip_5sig_r"))) else 0

    is_hot_wd = (strip == "GW_VIR_DOV") or (sdss_cls in ("PG1159", "DO"))
    if _is_true(row.get("culpan22_hotsd_match")):
        return "BLIND_LUMINOUS_NON_WD", "culpan22_hotsd"
    if _is_true(row.get("geier20_match")):
        return "BLIND_LUMINOUS_NON_WD", "geier20_hotsd"
    if sdss_cls in ("STAR", "QSO"):
        return "BLIND_LUMINOUS_NON_WD", f"sdss_{sdss_cls}"
    if math.isfinite(pwd) and pwd < 0.50:
        return "BLIND_LUMINOUS_NON_WD", f"low_gf21_Pwd={pwd:.2f}"
    if math.isfinite(mg) and mg < 7.8 and not is_hot_wd:
        return "BLIND_LUMINOUS_NON_WD", f"luminous_MG={mg:.2f}"

    if halo != "CLEAN":
        return "BLIND_BLENDED_OR_HALO", f"halo_{halo}"
    if n_ztf < 30:
        return "BLIND_LOW_OR_NO_ZTF", f"n_ztf={n_ztf}"

    if (
        math.isfinite(pfap)
        and pfap <= -6.0
        and math.isfinite(plono)
        and plono <= -6.0
        and math.isfinite(ppow)
        and (not math.isfinite(opow) or ppow >= opow)
        and not (math.isfinite(plow) and plow >= 0.10 and plow > 1.5 * ppow)
        and math.isfinite(pdsnr)
        and pdsnr >= 3.0
    ):
        if strip in ("DAV_ZZ_CETI", "DBV_V777_HER", "DBV_CAND_NO_SPEC", "GW_VIR_DOV") and sdss_cls != "CV":
            return "BLIND_COHERENT_PULSATOR", f"puls_logFAP={pfap:.1f}_lono={plono:.1f}_dualSNR={pdsnr:.1f}"
        return "BLIND_ULTRARAPID_OFFSTRIP_ROT_OR_BIN", f"ultrarapid_offstrip_logFAP={pfap:.1f}_lono={plono:.1f}"

    is_orb = math.isfinite(ofap) and ofap <= -6.0 and (odual or (math.isfinite(opow) and opow >= 0.15))
    is_bls = math.isfinite(blono) and blono >= 10.0 and bnin >= 4 and bnng >= 2 and math.isfinite(bdep) and bdep >= 0.25
    is_cv_erupt = (
        (math.isfinite(mbr) and mbr >= 0.70 and ng5 >= 2 and nr5 >= 2)
        or (math.isfinite(mdip) and mdip >= 0.70 and dg5 >= 2 and dr5 >= 2)
    ) and math.isfinite(c2t) and c2t >= 3.0
    if is_orb or is_bls or is_cv_erupt:
        tag = "orb_ls" if is_orb else ("bls_ecl" if is_bls else "cv_erupt")
        return "BLIND_ORBITAL_ECL_ROT_OR_CV", f"{tag}_c2t={c2t:.2f}"

    # Only promote multi-mode variability without coherent <30 min period for confirmed strips (not DBV_CAND_NO_SPEC).
    if strip in ("DAV_ZZ_CETI", "DBV_V777_HER", "GW_VIR_DOV") and math.isfinite(c2t) and c2t >= 2.0:
        return "BLIND_STRIP_MULTIMODE_PULSATOR", f"{strip}_c2t={c2t:.2f}"
    if math.isfinite(c2t) and c2t >= 2.0:
        return "BLIND_OFFSTRIP_VAR_UNRESOLVED", f"offstrip_c2t={c2t:.2f}"
    return "BLIND_FLAT_NON_VARIABLE", f"flat_c2t={c2t:.2f}" if math.isfinite(c2t) else "flat_no_c2t"


def classify_final_wd_bucket(row: dict[str, Any]) -> tuple[str, str, str]:
    """Assign final 5-bucket classification combining blind physics with independent labels.

    Strictly ignores ``VSX_GAIA_AUTO`` (``Gaia DR2/eDR3/DR3 ...``) auto-copies as ground truth.
    Returns ``(final_bucket, blind_class, decision_reason)``.
    """
    blind_cls, blind_reason = classify_blind_wd_physics(row)
    prov = str(row.get("vsx_provenance", "") or "").strip()
    vt_raw = row.get("vsx_type", "")
    vt = "" if (vt_raw is None or (isinstance(vt_raw, float) and not math.isfinite(vt_raw))) else str(vt_raw).strip().upper()
    vt_indep = vt if prov == "VSX_INDEPENDENT" else ""
    guidry_hit = _is_true(row.get("guidry21_match"))
    halo = str(row.get("halo_class", "CLEAN") or "CLEAN").strip()

    is_indep_zzo = "ZZO" in vt_indep
    is_indep_v361 = "V361" in vt_indep
    is_cv_hybrid = any(tok in vt_indep for tok in ("CV", "UG", "NL", "AM", "IBWD"))
    is_indep_pure_zz = (not is_cv_hybrid) and any(tok in vt_indep for tok in ("ZZ", "GWLIB", "V777"))
    is_indep_dsct = "DSCT" in vt_indep
    is_indep_orb_rot_cv = is_cv_hybrid or is_indep_dsct or any(
        tok in vt_indep for tok in ("EA", "EB", "EW", "ROT", "ACV", "DQ")
    ) or vt_indep in ("E", "R", "R:")

    # 1. Confirmed hot pre-WD ZZO pulsators (PG1159 / GW Vir) stay in PULSATOR even if M_G < 7.8.
    if is_indep_zzo:
        return BUCKET_PULSATOR, blind_cls, f"VSX_INDEP_{vt_indep}"

    # 2. Hot subdwarfs (V361 Hya, Culpan+22, Geier+20), SDSS STAR/QSO, low Pwd, luminous non-WD.
    if is_indep_v361:
        return BUCKET_LUMINOUS_NON_WD, blind_cls, f"VSX_INDEP_{vt_indep}"
    if blind_cls == "BLIND_LUMINOUS_NON_WD":
        return BUCKET_LUMINOUS_NON_WD, blind_cls, blind_reason

    # 3. Confirmed or strong WD pulsators (coherent <30 min, multi-mode strip, Guidry+21, pure indep ZZ*).
    if blind_cls in ("BLIND_COHERENT_PULSATOR", "BLIND_STRIP_MULTIMODE_PULSATOR"):
        return BUCKET_PULSATOR, blind_cls, blind_reason
    if (guidry_hit or is_indep_pure_zz) and halo == "CLEAN":
        tag = "GUIDRY21_CONFIRMED_ZZ" if guidry_hit else f"VSX_INDEP_{vt_indep}"
        return BUCKET_PULSATOR, blind_cls, tag

    # 4. Confirmed or strong WD binary / rotator / CV (incl. ultra-rapid off-strip & Chen+20 'DSCT'-mislabeled WDs).
    if blind_cls in ("BLIND_ORBITAL_ECL_ROT_OR_CV", "BLIND_ULTRARAPID_OFFSTRIP_ROT_OR_BIN"):
        if is_indep_dsct:
            return BUCKET_BINARY_ROT_CV, blind_cls, f"VSX_DSCT_MISLABELED_PERIODIC_WD({blind_reason})"
        return BUCKET_BINARY_ROT_CV, blind_cls, blind_reason
    if is_indep_orb_rot_cv and halo == "CLEAN":
        if is_indep_dsct:
            return BUCKET_BINARY_ROT_CV, blind_cls, "VSX_DSCT_MISLABELED_PERIODIC_WD"
        return BUCKET_BINARY_ROT_CV, blind_cls, f"VSX_INDEP_{vt_indep}"

    # 5. Blended/halo contaminations or ZTF-flat unconfirmed false positives.
    if blind_cls in ("BLIND_BLENDED_OR_HALO", "BLIND_FLAT_NON_VARIABLE"):
        return BUCKET_BLENDED_OR_FLAT_FP, blind_cls, blind_reason

    # 6. Southern / low-ZTF (<30 epochs) or unresolved off-strip variable WD candidates.
    return BUCKET_UNRESOLVED_OR_SOUTH, blind_cls, blind_reason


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
