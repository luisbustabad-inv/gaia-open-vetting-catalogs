"""Mathematical and astrophysical engine for Color #16 (hot subdwarf compact binaries).

Audits spectroscopically confirmed hot subdwarfs (``sdB/sdOB/sdO``, Culpan+2022 ``knownhsd``)
across unclipped dual-band ZTF DR photometry with three complementary engines:
1. Engine A: High-frequency ``[48.05, 720.0] c/d`` (``120-1798 s``) homoscedastic ``RFFT+LS``
   with harmonic masking, low-frequency leakage guard, dual-band SNR, and mandatory LONO.
2. Engine B: Orbital/rotational ``[0.0667, 48.00] c/d`` (``30 min - 15 d``) homoscedastic
   ``RFFT+LS`` with orbital/lunar alias masking, out-of-band diurnal-beat veto, and exact
   ``DOUBLE_2X`` two-harmonic ellipsoidal vs. reflection decomposition.
3. Engine C: Dense homoscedastic ``BoxLeastSquares`` (``0.035 - 15.0 d``, ``60,000`` periods)
   plus ``1.025 - 30.0 d`` exact Dip-Pair Harmonic BLS with zero-flat-core contradiction veto.

All functions are deterministic, offline, free of ``iterrows()``, and preserve 64-bit string/int IDs.
Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import math
import re
from typing import Any

import astropy.units as u
import numpy as np
import pandas as pd
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time
from astropy.timeseries import BoxLeastSquares, LombScargle

DAYS_PER_JULIAN_YEAR = 365.25
GAIA_DR3_EPOCH_MJD = 57388.5
J2000_EPOCH_MJD = 51544.5
ZTF_MEAN_EPOCH_MJD = 59215.0
SIDEREAL_FREQ_INV_DAY = 1.002737909350795
SYNODIC_MONTH_D = 29.530588
SAFE_NA_VALUES = ["", "null", "NULL", "nan", "NaN"]
PALOMAR_LOC = EarthLocation.of_site("Palomar")


def hmjd_utc_to_bjd_tdb(hmjd_utc: Any, ra_deg: float, dec_deg: float) -> Any:
    """Convert SNAD mid-exposure HMJD_UTC (``HJD_UTC - 2400000.5``) to exact ``BJD_TDB`` (Trap #21)."""
    was_scalar = np.ndim(hmjd_utc) == 0
    arr = np.atleast_1d(np.asarray(hmjd_utc, dtype=np.float64))
    if arr.size == 0 or not (math.isfinite(ra_deg) and math.isfinite(dec_deg)):
        return float("nan") if was_scalar else np.full_like(arr, np.nan)
    ok = np.isfinite(arr)
    out = np.full(arr.shape, np.nan, dtype=np.float64)
    if not np.any(ok):
        return float("nan") if was_scalar else out
    sc = SkyCoord(ra=float(ra_deg) * u.deg, dec=float(dec_deg) * u.deg, frame="icrs")
    tm_approx = Time(arr[ok], format="mjd", scale="utc", location=PALOMAR_LOC)
    ltt_helio0 = tm_approx.light_travel_time(sc, kind="heliocentric").to_value(u.day)
    tm_obs0 = Time(arr[ok] - ltt_helio0, format="mjd", scale="utc", location=PALOMAR_LOC)
    ltt_helio1 = tm_obs0.light_travel_time(sc, kind="heliocentric").to_value(u.day)
    tm_obs = Time(arr[ok] - ltt_helio1, format="mjd", scale="utc", location=PALOMAR_LOC)
    ltt_bary = tm_obs.light_travel_time(sc, kind="barycentric").to_value(u.day)
    out[ok] = tm_obs.tdb.jd + ltt_bary
    return float(out[0]) if was_scalar else out

# SI physical constants for Kepler + Peters (1964) GW merger timescale.
_G_SI = 6.67430e-11
_C_SI = 2.99792458e8
_MSUN_KG = 1.98840987e30
_RSUN_M = 6.957e8
_SEC_PER_DAY = 86400.0
_SEC_PER_MYR = 1.0e6 * 365.25 * _SEC_PER_DAY

# Final 5-bucket classification constants for Color #16.
BUCKET_ULTRACOMPACT_SDB_WD = "ULTRACOMPACT_SDB_WD_ELLIPSOIDAL_OR_ECLIPSER"
BUCKET_HW_VIR_OR_REFLECTION = "HW_VIR_ECLIPSER_OR_REFLECTION_BINARY"
BUCKET_SDBV_PULSATOR_OR_ROT = "SDBV_PULSATOR_OR_PERIODIC_ROTATOR"
BUCKET_CONTAMINANT_ALIAS_OR_BLEND = "CONTAMINANT_CV_OUTBURSTER_ALIAS_OR_BLEND"
BUCKET_QUIET_OR_LOW_ZTF = "QUIET_OR_LOW_ZTF_HOT_SUBDWARF"


def _to_float(val: Any) -> float:
    """Convert any scalar value safely to a finite float or NaN."""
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


_PN_SP_RE = re.compile(r"O\(H\)|O\(He\)|\[WR\]|\[WC\]|\[WO\]|\[WN\]|PG1159|DAO|CSPN|\bPN\b", re.IGNORECASE)
_PN_NAME_RE = re.compile(
    r"^(?:NGC\s*\d|IC\s*\d|M\s*[123]-\d|A(?:41|46|65)\b|PM\s*1-\d|J320\b|PN\s+|Abell\s*\d|Hen\s*2-|K\s*1-|Lo\s+\d|Sh\s*2-|Hf\s*2-)",
    re.IGNORECASE,
)
_COMPOSITE_SP_RE = re.compile(r"\+(?:MS|K|G|F|A|M|dM)\b|\bcomp\b|\b(?:K|G|F)\+", re.IGNORECASE)
_CULPAN_WD_RE = re.compile(r"\+WD\b|SDB\+WD|SDO\+WD|SDOB\+WD", re.IGNORECASE)


def is_pn_central_star(name: Any, sp_class: Any) -> bool:
    """Return True when ``name`` or ``sp_class`` indicates a planetary nebula central star (CSPN)."""
    sp = "" if (sp_class is None or (isinstance(sp_class, float) and not math.isfinite(sp_class))) else str(sp_class).strip()
    nm = "" if (name is None or (isinstance(name, float) and not math.isfinite(name))) else str(name).strip()
    if sp and sp.lower() != "nan" and _PN_SP_RE.search(sp):
        return True
    if nm and nm.lower() != "nan" and _PN_NAME_RE.search(nm):
        return True
    return False


def is_composite_sp_class(sp_class: Any) -> bool:
    """Return True when ``sp_class`` indicates a cool or main-sequence composite companion."""
    if sp_class is None or (isinstance(sp_class, float) and not math.isfinite(sp_class)):
        return False
    sp = str(sp_class).strip()
    if not sp or sp.lower() == "nan":
        return False
    return bool(_COMPOSITE_SP_RE.search(sp))


def is_culpan_sdb_wd(sp_class: Any) -> bool:
    """Return True when Culpan+22 ``sp_class`` explicitly designates a hot subdwarf + WD binary."""
    if sp_class is None or (isinstance(sp_class, float) and not math.isfinite(sp_class)):
        return False
    sp = str(sp_class).strip()
    if not sp or sp.lower() == "nan":
        return False
    up = sp.upper()
    return bool(_CULPAN_WD_RE.search(up) or ("+" in up and "WD" in up))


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


def is_high_freq_diurnal_harmonic(freqs_cd: Any, tol: float = 0.015) -> Any:
    """Mask integer solar (``48..720``) and sidereal (``48..120``) harmonics in Regime A."""
    was_scalar = np.ndim(freqs_cd) == 0
    f = np.asarray(freqs_cd, dtype=np.float64)
    bad = ~np.isfinite(f)
    near_sol = np.abs(f - np.round(f)) <= tol
    bad |= near_sol & (f >= 47.5) & (f <= 720.5)
    f_sid_ratio = f / SIDEREAL_FREQ_INV_DAY
    near_sid = np.abs(f - np.round(f_sid_ratio) * SIDEREAL_FREQ_INV_DAY) <= tol
    bad |= near_sid & (f_sid_ratio >= 47.5) & (f_sid_ratio <= 120.5)
    return bool(bad) if was_scalar else bad


def is_orbital_alias(freqs_cd: Any) -> Any:
    """Mask diurnal, rational, and lunar/fortnightly beat aliases in ``[0.0667, 48.00] c/d``."""
    was_scalar = np.ndim(freqs_cd) == 0
    f = np.asarray(freqs_cd, dtype=np.float64)
    bad = ~np.isfinite(f)

    # Half-day and integer solar/sidereal harmonics 0.5, 1, 2, ..., 48 c/d.
    bad |= (np.abs(f - 0.5) <= 0.015) | (np.abs(f - 0.5 * SIDEREAL_FREQ_INV_DAY) <= 0.015)
    for k in range(1, 49):
        t_k = 0.025 if k <= 4 else 0.010
        bad |= (np.abs(f - k) <= t_k) | (np.abs(f - k * SIDEREAL_FREQ_INV_DAY) <= t_k)

    # Integer subharmonics 1/q (q = 2..30).
    for q in range(2, 31):
        val = 1.0 / q
        t_q = 0.005 if q <= 5 else (0.003 if q <= 10 else 0.002)
        bad |= (np.abs(f - val) <= t_q) | (np.abs(f - val * SIDEREAL_FREQ_INV_DAY) <= t_q)

    # Low-order rationals p/q (q <= 5) across [0.06, 48.0] c/d (incl. 2/3, 4/3, 3/2, 5/3, 10/3).
    for q in (2, 3, 4, 5):
        for p_num in range(1, 5 * q):
            if math.gcd(p_num, q) != 1:
                continue
            val = p_num / q
            if 0.06 <= val <= 48.0:
                bad |= (np.abs(f - val) <= 0.0035) | (np.abs(f - val * SIDEREAL_FREQ_INV_DAY) <= 0.0035)

    # Trap #15: Lunar synodic & fortnightly beat forest k * (1.0 or f_sid) +- m / P_syn.
    # Includes Trap #14 (1 - 2/P_syn = 0.9323 c/d => 1.0726 d) plus bright-moon ZTF spikes
    # at 2 - 1/P_syn (~0.508 d) and f_sid + 1/P_syn (~0.964 d).
    lunar_f = 1.0 / SYNODIC_MONTH_D
    for m in (1, 2, 3, 4):
        bad |= np.abs(f - m * lunar_f) <= 0.0025
        tol_m = 0.0065 if m <= 2 else 0.0055
        for base in (1.0, SIDEREAL_FREQ_INV_DAY):
            bad |= (np.abs(f - (base - m * lunar_f)) <= tol_m) | (
                np.abs(f - (base + m * lunar_f)) <= tol_m
            )
    for m in (1, 2):
        for base in (0.5, 0.5 * SIDEREAL_FREQ_INV_DAY):
            bad |= (np.abs(f - (base - m * lunar_f)) <= 0.0035) | (
                np.abs(f - (base + m * lunar_f)) <= 0.0035
            )
        for k in range(2, 11):
            for base in (float(k), k * SIDEREAL_FREQ_INV_DAY):
                bad |= (np.abs(f - (base - m * lunar_f)) <= 0.0065) | (
                    np.abs(f - (base + m * lunar_f)) <= 0.0065
                )
    return bool(bad) if was_scalar else bad


def is_core_diurnal_or_lunar_alias(freqs_cd: Any) -> Any:
    """Identical to ``is_orbital_alias`` except omitting non-unit ``q in (4, 5)`` rationals (e.g. ``13/4``)."""
    was_scalar = np.ndim(freqs_cd) == 0
    f = np.asarray(freqs_cd, dtype=np.float64)
    bad = ~np.isfinite(f)

    bad |= (np.abs(f - 0.5) <= 0.015) | (np.abs(f - 0.5 * SIDEREAL_FREQ_INV_DAY) <= 0.015)
    for k in range(1, 49):
        t_k = 0.025 if k <= 4 else 0.010
        bad |= (np.abs(f - k) <= t_k) | (np.abs(f - k * SIDEREAL_FREQ_INV_DAY) <= t_k)

    for q in range(2, 31):
        val = 1.0 / q
        t_q = 0.005 if q <= 5 else (0.003 if q <= 10 else 0.002)
        bad |= (np.abs(f - val) <= t_q) | (np.abs(f - val * SIDEREAL_FREQ_INV_DAY) <= t_q)

    for q in (2, 3):
        for p_num in range(1, 5 * q):
            if math.gcd(p_num, q) != 1:
                continue
            val = p_num / q
            if 0.06 <= val <= 48.0:
                bad |= (np.abs(f - val) <= 0.0035) | (np.abs(f - val * SIDEREAL_FREQ_INV_DAY) <= 0.0035)

    lunar_f = 1.0 / SYNODIC_MONTH_D
    for m in (1, 2, 3, 4):
        bad |= np.abs(f - m * lunar_f) <= 0.0025
        tol_m = 0.0065 if m <= 2 else 0.0055
        for base in (1.0, SIDEREAL_FREQ_INV_DAY):
            bad |= (np.abs(f - (base - m * lunar_f)) <= tol_m) | (
                np.abs(f - (base + m * lunar_f)) <= tol_m
            )
    for m in (1, 2):
        for base in (0.5, 0.5 * SIDEREAL_FREQ_INV_DAY):
            bad |= (np.abs(f - (base - m * lunar_f)) <= 0.0035) | (
                np.abs(f - (base + m * lunar_f)) <= 0.0035
            )
        for k in range(2, 11):
            for base in (float(k), k * SIDEREAL_FREQ_INV_DAY):
                bad |= (np.abs(f - (base - m * lunar_f)) <= 0.0065) | (
                    np.abs(f - (base + m * lunar_f)) <= 0.0065
                )
    return bool(bad) if was_scalar else bad


def periods_agree_with_alias(p1: float, p2: float, tol: float = 0.02) -> bool:
    """Return True when two periods agree directly, by a factor of 2, or via 1/2-d sidereal beats."""
    if not (math.isfinite(p1) and math.isfinite(p2) and p1 > 0.0 and p2 > 0.0):
        return False
    ratio = p1 / p2
    if any(abs(ratio - r) / r <= tol for r in (1.0, 2.0, 0.5)):
        return True
    df = abs(1.0 / p1 - 1.0 / p2)
    return any(abs(df - k) <= tol or abs(df - k * SIDEREAL_FREQ_INV_DAY) <= tol for k in (1.0, 2.0))


def fit_two_harmonic_orbit(
    t: np.ndarray,
    y: np.ndarray,
    dy: np.ndarray,
    p_orb_d: float,
) -> tuple[float, float, float, float, float, float]:
    """Fit ``c0 + a1 cos(phi) + b1 sin(phi) + a2 cos(2 phi) + b2 sin(2 phi)`` at ``p_orb_d``.

    Returns ``(amp1, amp2, snr_a1, snr_a2, r2_harm, t0_min_mjd)`` where ``t0_min_mjd`` is the
    epoch nearest ``median(t)`` of maximum magnitude (faintest light / primary minimum).
    """
    nan6 = (float("nan"),) * 6
    if len(t) < 10 or not math.isfinite(p_orb_d) or p_orb_d <= 0.0:
        return nan6
    t_arr = np.asarray(t, dtype=np.float64)
    y_arr = np.asarray(y, dtype=np.float64)
    e_arr = np.maximum(np.asarray(dy, dtype=np.float64), 1e-4)
    t_mid = float(np.median(t_arr))
    phi = 2.0 * np.pi * (t_arr - t_mid) / float(p_orb_d)
    X = np.column_stack([np.ones_like(phi), np.cos(phi), np.sin(phi), np.cos(2.0 * phi), np.sin(2.0 * phi)])
    w = 1.0 / (e_arr * e_arr)
    Xw = X * w[:, None]
    xtx = Xw.T @ X
    xty = Xw.T @ y_arr
    try:
        beta = np.linalg.solve(xtx, xty)
        cov = np.linalg.inv(xtx)
    except np.linalg.LinAlgError:
        return nan6

    y_hat = X @ beta
    y_bar = float(np.sum(w * y_arr) / np.sum(w))
    ss_res = float(np.sum(w * (y_arr - y_hat) ** 2))
    ss_tot = float(np.sum(w * (y_arr - y_bar) ** 2))
    dof = max(1, len(y_arr) - 5)
    # Rescale covariance by empirical reduced chi2 so SNR reflects actual scatter.
    red_chi2 = max(1.0, ss_res / dof)
    cov_s = cov * red_chi2
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0.0 else 0.0

    a1, b1, a2, b2 = float(beta[1]), float(beta[2]), float(beta[3]), float(beta[4])
    amp1 = math.hypot(a1, b1)
    amp2 = math.hypot(a2, b2)

    def _amp_snr(a: float, b: float, idx_a: int, idx_b: int) -> float:
        amp = math.hypot(a, b)
        if amp <= 1e-12:
            return 0.0
        g = np.array([a / amp, b / amp], dtype=np.float64)
        sub_cov = cov_s[np.ix_([idx_a, idx_b], [idx_a, idx_b])]
        var = float(g @ sub_cov @ g)
        if not math.isfinite(var) or var <= 0.0:
            return 0.0
        return float(amp / math.sqrt(var))

    snr_a1 = _amp_snr(a1, b1, 1, 2)
    snr_a2 = _amp_snr(a2, b2, 3, 4)

    ph_grid = np.linspace(0.0, 1.0, 1000, endpoint=False)
    ang = 2.0 * np.pi * ph_grid
    mod = beta[0] + a1 * np.cos(ang) + b1 * np.sin(ang) + a2 * np.cos(2.0 * ang) + b2 * np.sin(2.0 * ang)
    # Maximum magnitude = faintest light = primary minimum / inferior conjunction.
    ph_min = float(ph_grid[int(np.argmax(mod))])
    t0_min_mjd = t_mid + ph_min * float(p_orb_d)
    return float(amp1), float(amp2), float(snr_a1), float(snr_a2), float(r2), float(t0_min_mjd)


def compute_sdb_wd_physics(
    p_orb_d: float,
    m1_msun: float = 0.47,
    m2_msun: float = 0.55,
    incl_deg: float = 60.0,
) -> dict[str, Any]:
    """Compute semi-major axis, expected RV ``K1``, Peters (1964) ``tau_GW``, and LISA ``f_GW``."""
    if not math.isfinite(p_orb_d) or p_orb_d <= 0.0:
        return {
            "a_rsun": float("nan"),
            "k1_pred_kms": float("nan"),
            "tau_gw_myr": float("nan"),
            "lisa_fgw_mhz": float("nan"),
            "merges_within_hubble": False,
        }
    p_sec = float(p_orb_d) * _SEC_PER_DAY
    m1 = float(m1_msun) * _MSUN_KG
    m2 = float(m2_msun) * _MSUN_KG
    mt = m1 + m2
    a_m = (_G_SI * mt * p_sec * p_sec / (4.0 * math.pi * math.pi)) ** (1.0 / 3.0)
    a_rsun = a_m / _RSUN_M
    sin_i = math.sin(math.radians(incl_deg))
    k1_ms = (2.0 * math.pi * a_m / p_sec) * (m2 / mt) * sin_i
    tau_sec = (5.0 * (_C_SI ** 5) * (a_m ** 4)) / (256.0 * (_G_SI ** 3) * m1 * m2 * mt)
    tau_myr = tau_sec / _SEC_PER_MYR
    lisa_mhz = 2000.0 / p_sec
    return {
        "a_rsun": float(a_rsun),
        "k1_pred_kms": float(k1_ms / 1000.0),
        "tau_gw_myr": float(tau_myr),
        "lisa_fgw_mhz": float(lisa_mhz),
        "merges_within_hubble": bool(tau_myr <= 13_800.0),
    }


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
    dt_bin: float,
    alias_fn: Any,
    *,
    mask_aliases: bool = True,
    n_peaks: int = 20,
    max_n_fft: int = 1 << 21,
) -> tuple[float, float, float]:
    """Pre-screen ``[f_min, f_max]`` via zero-padded ``rfft`` and refine top peaks with exact LS."""
    if len(t) < 15 or float(np.std(y)) <= 0.0:
        return float("nan"), float("nan"), float("nan")
    t_rel = t - t[0]
    baseline = float(t_rel[-1])
    if baseline <= 0.0:
        return float("nan"), float("nan"), float("nan")

    eff_dt = float(dt_bin)
    n_bins = int(np.ceil(baseline / eff_dt)) + 1
    if n_bins > max_n_fft:
        eff_dt = baseline / float(max_n_fft - 2)
        n_bins = max_n_fft
    n_fft = 1 << max(8, (n_bins - 1).bit_length())
    grid = np.zeros(n_fft, dtype=np.float32)
    idx_b = np.clip(np.round(t_rel / eff_dt).astype(np.int64), 0, n_fft - 1)
    np.add.at(grid, idx_b, (y - float(np.median(y))).astype(np.float32))
    spec = np.abs(np.fft.rfft(grid)) ** 2
    freqs_r = np.fft.rfftfreq(n_fft, d=eff_dt)

    m_band = (freqs_r >= f_min) & (freqs_r <= f_max)
    if mask_aliases and alias_fn is not None:
        m_band &= ~alias_fn(freqs_r)
    if not np.any(m_band):
        return float("nan"), float("nan"), float("nan")

    f_sub = freqs_r[m_band]
    s_sub = spec[m_band]
    k_cand = min(len(s_sub), max(n_peaks * 3, 45))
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
    if mask_aliases and alias_fn is not None:
        f_ref = f_ref[~alias_fn(f_ref)]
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


def _lono_ls_log10_fap(
    t: np.ndarray,
    y: np.ndarray,
    sigma_hom: float,
    freq_cd: float,
    f_min: float,
    f_max: float,
) -> float:
    """Evaluate Leave-One-Night-Out Baluev ``log10(FAP)`` dropping the single densest night."""
    nights = np.floor(t).astype(np.int64)
    u_n, c_n = np.unique(nights, return_counts=True)
    if len(u_n) < 2:
        return 0.0
    worst = int(u_n[int(np.argmax(c_n))])
    keep = nights != worst
    if int(np.sum(keep)) < 25 or float(np.std(y[keep])) <= 0.0:
        return 0.0
    f_win = np.linspace(max(f_min, freq_cd - 0.002), min(f_max, freq_cd + 0.002), 41)
    dy_k = np.full(int(np.sum(keep)), sigma_hom, dtype=np.float64)
    ls_k = LombScargle(t[keep], y[keep], dy_k, nterms=1)
    pk = float(np.max(ls_k.power(f_win)))
    try:
        fap = float(ls_k.false_alarm_probability(pk, minimum_frequency=f_min, maximum_frequency=f_max))
        return float(math.log10(max(fap, 1e-300))) if math.isfinite(fap) else 0.0
    except Exception:
        return 0.0


def _check_outofband_diurnal_beat(
    t: np.ndarray,
    y: np.ndarray,
    sigma_hom: float,
    freq_cd: float,
    f_min_inband: float,
    f_max_inband: float,
) -> tuple[bool, float]:
    """Check whether an out-of-band diurnal beat of ``freq_cd`` beats its LS power by ``> 5%``."""
    if len(t) < 30 or float(np.std(y)) <= 0.0 or not math.isfinite(freq_cd) or freq_cd <= 0.0:
        return False, float("nan")
    ls = LombScargle(t, y, np.full(len(t), sigma_hom, dtype=np.float64), nterms=1)
    p0 = float(np.max(ls.power(np.linspace(max(f_min_inband, freq_cd - 0.002), min(f_max_inband, freq_cd + 0.002), 41))))
    cand_oob: list[float] = []
    for k_b in range(1, 16):
        for b_val in (SIDEREAL_FREQ_INV_DAY, 1.0):
            cand_oob.append(k_b * b_val + freq_cd)
            if k_b * b_val - freq_cd > 0.01:
                cand_oob.append(k_b * b_val - freq_cd)
            if freq_cd - k_b * b_val > 0.01:
                cand_oob.append(freq_cd - k_b * b_val)
    best_p = 1.05 * p0
    best_f = float("nan")
    for fc in cand_oob:
        if fc <= 0.01 or (f_min_inband <= fc <= f_max_inband):
            continue
        if any(abs(fc - j) <= 0.02 or abs(fc - j * SIDEREAL_FREQ_INV_DAY) <= 0.02 for j in range(1, 17)):
            continue
        fg = np.linspace(max(0.01, fc - 0.002), fc + 0.002, 41)
        pw = ls.power(fg)
        imax = int(np.argmax(pw))
        if float(pw[imax]) > best_p:
            best_p = float(pw[imax])
            best_f = float(fg[imax])
    if math.isfinite(best_f) and best_f > 0.0:
        return True, float(1.0 / best_f)
    return False, float("nan")


def _select_best_inband_beat(
    t: np.ndarray,
    y: np.ndarray,
    sigma_hom: float,
    freq_cd: float,
    f_min: float,
    f_max: float,
) -> tuple[float, float]:
    """Return the highest-power non-aliased diurnal beat ``k ± f`` inside ``[f_min, f_max]``."""
    ls = LombScargle(t, y, np.full(len(t), sigma_hom, dtype=np.float64), nterms=1)
    best_f = float(freq_cd)
    best_p = float(np.max(ls.power(np.linspace(max(f_min, freq_cd - 0.002), min(f_max, freq_cd + 0.002), 41))))
    cands: list[float] = []
    for k_b in range(1, 6):
        for b_val in (SIDEREAL_FREQ_INV_DAY, 1.0):
            for fc in (k_b * b_val + freq_cd, k_b * b_val - freq_cd, freq_cd - k_b * b_val):
                if f_min <= fc <= f_max and abs(fc - freq_cd) > 0.01 and not bool(is_orbital_alias(fc)):
                    cands.append(fc)
    for fc in cands:
        fg = np.linspace(max(f_min, fc - 0.002), min(f_max, fc + 0.002), 41)
        pw = ls.power(fg)
        im = int(np.argmax(pw))
        if float(pw[im]) > best_p * 1.03:
            best_p = float(pw[im])
            best_f = float(fg[im])
    return best_f, best_p


def _eval_bls_candidate(
    t: np.ndarray,
    y: np.ndarray,
    is_g: np.ndarray,
    is_r: np.ndarray,
    sigma_hom: float,
    per: float,
    t0: float,
    dur_d: float,
) -> tuple[int, int, int, int, int, float, float]:
    """Audit one BLS transit/eclipse model directly on unclipped ``y`` (Trap #12 + #14)."""
    phase = ((t - t0 + 0.5 * per) % per) - 0.5 * per
    in_tr = np.abs(phase) <= 0.5 * dur_d
    n_in = int(np.sum(in_tr))
    if n_in < 2:
        return 0, 0, 0, 0, 0, 0.0, 0.0
    n_out = len(t) - n_in
    if n_out < 10:
        return n_in, 0, 0, 0, 0, 0.0, 0.0
    dep = float(np.median(y[in_tr]) - np.median(y[~in_tr]))
    if dep <= 0.0:
        return n_in, 0, 0, 0, 0, 0.0, 0.0
    core = np.abs(phase) <= 0.30 * dur_d
    n_flat_core = int(np.sum(core & (y < max(0.08, 0.25 * dep))))
    n_ig = int(np.sum(in_tr & is_g))
    n_ir = int(np.sum(in_tr & is_r))
    nights_in = np.floor(t[in_tr]).astype(np.int64)
    u_ng, c_ng = np.unique(nights_in, return_counts=True)
    n_ng = int(len(u_ng))
    n_lono = n_in - int(np.max(c_ng))
    if n_lono <= 0:
        snr_lono = 0.0
    else:
        snr_lono = float(dep / (sigma_hom * math.sqrt(1.0 / n_lono + 1.0 / max(n_out, 1))))
    return n_in, n_ig, n_ir, n_ng, n_flat_core, dep, snr_lono


def _build_dip_pair_periods(
    t: np.ndarray,
    y: np.ndarray,
    dip_mask: np.ndarray,
    p_min: float = 1.025,
    p_max: float = 30.0,
    max_nights: int = 15,
    max_periods: int = 40_000,
) -> np.ndarray:
    """Build exact harmonic trial periods ``dt / n`` linking the deepest multi-night dips."""
    idx_d = np.flatnonzero(dip_mask)
    if len(idx_d) < 2:
        return np.array([], dtype=np.float64)
    nights = np.floor(t[idx_d]).astype(np.int64)
    best_per_night: dict[int, tuple[float, float]] = {}
    for i in idx_d:
        ng = int(math.floor(float(t[i])))
        yi = float(y[i])
        if ng not in best_per_night or yi > best_per_night[ng][0]:
            best_per_night[ng] = (yi, float(t[i]))
    top = sorted(best_per_night.values(), key=lambda x: x[0], reverse=True)[:max_nights]
    if len(top) < 2:
        return np.array([], dtype=np.float64)
    t_dips = np.sort(np.array([x[1] for x in top], dtype=np.float64))

    parts: list[np.ndarray] = []
    for i in range(len(t_dips)):
        for j in range(i + 1, len(t_dips)):
            dt = float(t_dips[j] - t_dips[i])
            if dt < p_min:
                continue
            n_lo = max(1, int(math.ceil(dt / p_max)))
            n_hi = int(math.floor(dt / p_min))
            if n_hi >= n_lo:
                ns = np.arange(n_lo, min(n_hi, n_lo + 4000) + 1, dtype=np.float64)
                parts.append(dt / ns)
    if not parts:
        return np.array([], dtype=np.float64)
    all_p = np.sort(np.concatenate(parts))
    all_p = all_p[~is_orbital_alias(1.0 / all_p)]
    if len(all_p) == 0:
        return all_p
    keep = np.concatenate([[True], np.diff(all_p) > 2e-5])
    all_p = all_p[keep]
    if len(all_p) > max_periods:
        step = len(all_p) / float(max_periods)
        all_p = all_p[np.round(np.arange(max_periods) * step).astype(np.int64).clip(0, len(all_p) - 1)]
    return all_p


def _select_best_bls(
    t: np.ndarray,
    y: np.ndarray,
    is_g: np.ndarray,
    is_r: np.ndarray,
    sigma_hom: float,
    bls_res: Any,
    min_df: float = 0.005,
    top_k: int = 6,
) -> tuple[float, float, float, float, int, int, int, int, int, float] | None:
    """Rank top BLS peaks by ``(zero_flat_core, dual_band_>=3ng, snr_lono, raw_snr)``."""
    per_arr = np.asarray(bls_res.period, dtype=np.float64)
    pow_arr = np.asarray(bls_res.power, dtype=np.float64)
    t0_arr = np.asarray(bls_res.transit_time, dtype=np.float64)
    dur_arr = np.asarray(bls_res.duration, dtype=np.float64)
    ok = np.isfinite(pow_arr) & np.isfinite(per_arr) & (per_arr > 0.0)
    if not np.any(ok):
        return None
    idx_ok = np.flatnonzero(ok)
    order = idx_ok[np.argsort(pow_arr[idx_ok])[::-1]]

    chosen_f: list[float] = []
    best_tuple: tuple[int, int, float, float] | None = None
    best_out = None
    for idx in order:
        per = float(per_arr[idx])
        freq = 1.0 / per
        if any(abs(freq - cf) < min_df for cf in chosen_f):
            continue
        chosen_f.append(freq)
        t0 = float(t0_arr[idx])
        dur_d = float(dur_arr[idx])
        raw_snr = float(pow_arr[idx])
        n_in, n_ig, n_ir, n_ng, n_flat, dep, s_lono = _eval_bls_candidate(
            t, y, is_g, is_r, sigma_hom, per, t0, dur_d
        )
        key = (int(n_flat == 0), int(n_ig >= 1 and n_ir >= 1 and n_ng >= 3), s_lono, raw_snr)
        if best_tuple is None or key > best_tuple:
            best_tuple = key
            best_out = (per, t0, dur_d, raw_snr, n_in, n_ig, n_ir, n_ng, n_flat, dep, s_lono)
        if len(chosen_f) >= top_k:
            break
    if best_out is None:
        return None
    per, t0, dur_d, raw_snr, n_in, n_ig, n_ir, n_ng, n_flat, dep, s_lono = best_out
    return per, t0, dur_d, dep, n_in, n_ig, n_ir, n_ng, n_flat, s_lono


def _dual_band_snr_at_freq(
    t: np.ndarray,
    y: np.ndarray,
    dy_hom: np.ndarray,
    is_g: np.ndarray,
    is_r: np.ndarray,
    freq_cd: float,
) -> float:
    """Return minimum single-band amplitude SNR across ``zg`` and ``zr`` at ``freq_cd``."""
    snrs = []
    for mb in (is_g, is_r):
        if int(np.sum(mb)) < 15:
            return 0.0
        tb, yb, eb = t[mb], y[mb], dy_hom[mb]
        w = 2.0 * np.pi * freq_cd
        X = np.column_stack([np.ones_like(tb), np.cos(w * tb), np.sin(w * tb)])
        inv_e2 = 1.0 / (eb * eb)
        Xw = X * inv_e2[:, None]
        try:
            xtx = Xw.T @ X
            beta = np.linalg.solve(xtx, Xw.T @ yb)
            cov = np.linalg.inv(xtx)
        except np.linalg.LinAlgError:
            return 0.0
        a, b = float(beta[1]), float(beta[2])
        amp = math.hypot(a, b)
        if amp <= 1e-12:
            snrs.append(0.0)
            continue
        res = yb - X @ beta
        red = max(1.0, float(np.sum(inv_e2 * res * res) / max(1, len(yb) - 3)))
        g = np.array([a / amp, b / amp], dtype=np.float64)
        var = float(g @ (cov[np.ix_([1, 2], [1, 2])] * red) @ g)
        snrs.append(amp / math.sqrt(var) if (math.isfinite(var) and var > 0.0) else 0.0)
    return float(min(snrs)) if len(snrs) == 2 else 0.0


def analyze_hotsd_ztf_curve(
    df_ztf: pd.DataFrame | None,
    ra_deg: float,
    dec_deg: float,
    pmra_mas_yr: float = 0.0,
    pmdec_mas_yr: float = 0.0,
    max_sep_arcsec: float = 2.0,
    n_bls_periods: int = 60_000,
) -> dict[str, Any]:
    """Run all 3 unclipped ZTF DR engines on one hot subdwarf light curve."""
    out: dict[str, Any] = {
        "n_ztf_tot": 0,
        "n_ztf_g": 0,
        "n_ztf_r": 0,
        "baseline_yr": 0.0,
        "max_oid_offset_mag": 0.0,
        "chi2_trim_comb": float("nan"),
        "chi2_trim_min_dual": float("nan"),
        "max_dip_mag_3rd": float("nan"),
        "max_bright_mag_3rd": float("nan"),
        "low_freq_power": float("nan"),
        # Engine A: high-freq pulsator / < 30 min rotator (48.05 - 720 c/d)
        "puls_period_s": float("nan"),
        "puls_amp_mag": float("nan"),
        "puls_power": float("nan"),
        "puls_log10_fap": float("nan"),
        "puls_lono_log10_fap": float("nan"),
        "puls_dual_snr_min": float("nan"),
        # Engine B: orbital/reflection/ellipsoidal LS (0.0667 - 48.00 c/d)
        "orb_period_d": float("nan"),
        "orb_raw_ls_period_d": float("nan"),
        "orb_amp_mag": float("nan"),
        "orb_power": float("nan"),
        "orb_log10_fap": float("nan"),
        "orb_lono_log10_fap": float("nan"),
        "orb_dual_agree": False,
        "orb_outofband_beat_wins": False,
        "orb_true_unaliased_period_d": float("nan"),
        "is_ellipsoidal_2x": False,
        "harm_amp1": float("nan"),
        "harm_amp2": float("nan"),
        "harm_snr_a1": float("nan"),
        "harm_snr_a2": float("nan"),
        "harm_r2": float("nan"),
        "harm_t0_min_mjd": float("nan"),
        # Engine C: dense BLS (0.035 - 15 d) + Dip-Pair BLS (1.025 - 30 d)
        "bls_period_d": float("nan"),
        "bls_t0_mjd": float("nan"),
        "bls_dur_min": float("nan"),
        "bls_depth_mag": float("nan"),
        "bls_n_in": 0,
        "bls_n_in_g": 0,
        "bls_n_in_r": 0,
        "bls_n_nights": 0,
        "bls_n_flat_core": 0,
        "bls_snr_lono": float("nan"),
        "bls_had_flat_core": False,
    }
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

    if {"ra", "dec"}.issubset(df.columns) and math.isfinite(ra_deg) and math.isfinite(dec_deg):
        ra_p = pd.to_numeric(df["ra"], errors="coerce").to_numpy(dtype=np.float64)
        dec_p = pd.to_numeric(df["dec"], errors="coerce").to_numpy(dtype=np.float64)
        ra_e, dec_e = propagate_ra_dec(
            ra_deg, dec_deg, pmra_mas_yr, pmdec_mas_yr, GAIA_DR3_EPOCH_MJD, df["mjd"].to_numpy(dtype=np.float64)
        )
        ok_p = np.isfinite(ra_p) & np.isfinite(dec_p)
        sep = np.where(ok_p, angular_sep_arcsec(ra_p, dec_p, ra_e, dec_e), 999.0)
        df = df[sep <= float(max_sep_arcsec)].copy()
        if df.empty:
            return out

    df["oid_key"] = df["oid"].astype(str).str.strip() if "oid" in df.columns else "0"
    grp_n = df.groupby(["filtercode", "oid_key"])["mag"].transform("size")
    df = df[grp_n >= 5].copy()
    if df.empty:
        return out

    max_oid_off = 0.0
    for band in ("zg", "zr"):
        sb = df[df["filtercode"] == band]
        if sb.empty:
            continue
        meds = sb.groupby("oid_key")["mag"].median().to_numpy(dtype=np.float64)
        if len(meds) >= 2:
            max_oid_off = max(max_oid_off, float(np.max(meds) - np.min(meds)))

    df["y_rel"] = df["mag"] - df.groupby(["filtercode", "oid_key"])["mag"].transform("median")
    df = df.sort_values("mjd").reset_index(drop=True)

    t = df["mjd"].to_numpy(dtype=np.float64)
    y = df["y_rel"].to_numpy(dtype=np.float64)
    dy = df["magerr"].to_numpy(dtype=np.float64)
    is_g = (df["filtercode"] == "zg").to_numpy(dtype=bool)
    is_r = (df["filtercode"] == "zr").to_numpy(dtype=bool)
    n_tot, n_g, n_r = int(len(t)), int(np.sum(is_g)), int(np.sum(is_r))
    baseline_d = float(t[-1] - t[0]) if n_tot >= 2 else 0.0

    c2t_comb = compute_trimmed_chi2_red(y, dy, n_trim=2)
    c2t_g = compute_trimmed_chi2_red(y[is_g], dy[is_g], n_trim=2) if n_g >= 15 else float("nan")
    c2t_r = compute_trimmed_chi2_red(y[is_r], dy[is_r], n_trim=2) if n_r >= 15 else float("nan")
    c2t_min_dual = float(min(c2t_g, c2t_r)) if (math.isfinite(c2t_g) and math.isfinite(c2t_r)) else float("nan")
    sy = np.sort(y) if n_tot >= 10 else np.array([])

    out.update({
        "n_ztf_tot": n_tot,
        "n_ztf_g": n_g,
        "n_ztf_r": n_r,
        "baseline_yr": baseline_d / DAYS_PER_JULIAN_YEAR,
        "max_oid_offset_mag": max_oid_off,
        "chi2_trim_comb": c2t_comb,
        "chi2_trim_min_dual": c2t_min_dual,
        "max_dip_mag_3rd": float(sy[-3]) if len(sy) >= 10 else float("nan"),
        "max_bright_mag_3rd": float(-sy[2]) if len(sy) >= 10 else float("nan"),
    })

    if n_tot < 30 or baseline_d < 15.0 or float(np.std(y)) <= 0.0:
        return out

    sigma_hom = max(float(np.median(dy)), 0.010)
    dy_hom = np.full_like(y, sigma_hom)

    # Engine B: Orbital / rotational / ellipsoidal LS [0.0667, 48.00] c/d (30 min - 15 d).
    f_orb_min, f_orb_max = 1.0 / 15.0, 48.0
    fo, po, logf_o = _rfft_ls_peak(
        t, y, dy_hom, f_orb_min, f_orb_max, dt_bin=0.008, alias_fn=is_orbital_alias, mask_aliases=True, n_peaks=24
    )
    if math.isfinite(fo):
        fo_sel, po_sel = _select_best_inband_beat(t, y, sigma_hom, fo, f_orb_min, f_orb_max)
        p_ls = 1.0 / fo_sel
        amp_o = _fit_sinusoid_amp(t, y, dy_hom, fo_sel)
        lono_o = _lono_ls_log10_fap(t, y, sigma_hom, fo_sel, f_orb_min, f_orb_max) if logf_o <= -4.5 else float("nan")
        oob_wins, oob_p = (
            _check_outofband_diurnal_beat(t, y, sigma_hom, fo_sel, f_orb_min, f_orb_max)
            if logf_o <= -5.0
            else (False, float("nan"))
        )
        dual_o = False
        if n_g >= 18 and n_r >= 18:
            pb = []
            for mb in (is_g, is_r):
                tb, yb = t[mb], y[mb]
                db = np.full_like(yb, max(float(np.median(dy[mb])), 0.010))
                if float(tb[-1] - tb[0]) >= 15.0 and float(np.std(yb)) > 0.0:
                    fb, _, _ = _rfft_ls_peak(
                        tb, yb, db, f_orb_min, f_orb_max, dt_bin=0.008, alias_fn=is_orbital_alias, mask_aliases=True, n_peaks=16
                    )
                    if math.isfinite(fb):
                        pb.append(1.0 / fb)
            if len(pb) == 2:
                dual_o = bool(periods_agree_with_alias(pb[0], pb[1]))
        # Low-frequency reference power for Engine A leakage guard.
        out["low_freq_power"] = float(po_sel)

        # Two-harmonic & DOUBLE_2X ellipsoidal test.
        a1_1, a2_1, s1_1, s2_1, r2_1, t0_1 = fit_two_harmonic_orbit(t, y, dy_hom, p_ls)
        is_2x = False
        p_orb_final = p_ls
        h_out = (a1_1, a2_1, s1_1, s2_1, r2_1, t0_1)
        if p_ls <= 0.068:
            a1_2, a2_2, s1_2, s2_2, r2_2, t0_2 = fit_two_harmonic_orbit(t, y, dy_hom, 2.0 * p_ls)
            asym_2x = (
                math.isfinite(a1_2) and math.isfinite(s1_2) and math.isfinite(a2_2)
                and a1_2 >= 0.0025 and s1_2 >= 2.8 and a2_2 >= 0.70 * a1_2
            )
            roche_2x = (p_ls <= 0.045) and math.isfinite(amp_o) and (amp_o >= 0.018)
            if asym_2x or roche_2x:
                is_2x = True
                p_orb_final = 2.0 * p_ls
                h_out = (a1_2, a2_2, s1_2, s2_2, r2_2, t0_2)

        out.update({
            "orb_period_d": float(p_orb_final),
            "orb_raw_ls_period_d": float(p_ls),
            "orb_amp_mag": float(amp_o),
            "orb_power": float(po_sel),
            "orb_log10_fap": float(logf_o),
            "orb_lono_log10_fap": float(lono_o),
            "orb_dual_agree": dual_o,
            "orb_outofband_beat_wins": oob_wins,
            "orb_true_unaliased_period_d": oob_p,
            "is_ellipsoidal_2x": is_2x,
            "harm_amp1": h_out[0],
            "harm_amp2": h_out[1],
            "harm_snr_a1": h_out[2],
            "harm_snr_a2": h_out[3],
            "harm_r2": h_out[4],
            "harm_t0_min_mjd": h_out[5],
        })

    # Engine A: High-frequency sdBV p-modes / ultra-compact <30 min sdB+WD [48.05, 720.0] c/d.
    f_pu_min, f_pu_max = 48.05, 720.0
    fp, pp, logf_p = _rfft_ls_peak(
        t, y, dy_hom, f_pu_min, f_pu_max, dt_bin=60.0 / _SEC_PER_DAY,
        alias_fn=is_high_freq_diurnal_harmonic, mask_aliases=True, n_peaks=20, max_n_fft=1 << 20
    )
    if math.isfinite(fp):
        p_sec = _SEC_PER_DAY / fp
        amp_p = _fit_sinusoid_amp(t, y, dy_hom, fp)
        dual_snr_p = _dual_band_snr_at_freq(t, y, dy_hom, is_g, is_r, fp) if logf_p <= -5.0 else 0.0
        lono_p = _lono_ls_log10_fap(t, y, sigma_hom, fp, f_pu_min, f_pu_max) if logf_p <= -5.0 else float("nan")
        out.update({
            "puls_period_s": float(p_sec),
            "puls_amp_mag": float(amp_p),
            "puls_power": float(pp),
            "puls_log10_fap": float(logf_p),
            "puls_lono_log10_fap": float(lono_p),
            "puls_dual_snr_min": float(dual_snr_p),
        })
        # Ultra-compact symmetric ellipsoidal sdB+WD check (P_ls = 10-30 min, amp >= 0.018 mag).
        low_p = out["low_freq_power"] if math.isfinite(out["low_freq_power"]) else 0.0
        is_ultra_ellip = (
            600.0 <= p_sec <= 1800.0
            and math.isfinite(amp_p) and amp_p >= 0.018
            and math.isfinite(logf_p) and logf_p <= -6.0
            and math.isfinite(lono_p) and lono_p <= -6.0
            and dual_snr_p >= 3.0
            and not (low_p >= 0.12 and low_p > 1.3 * pp)
        )
        if is_ultra_ellip:
            p_orb_2x = 2.0 * (p_sec / _SEC_PER_DAY)
            h_u = fit_two_harmonic_orbit(t, y, dy_hom, p_orb_2x)
            out.update({
                "orb_period_d": float(p_orb_2x),
                "orb_raw_ls_period_d": float(p_sec / _SEC_PER_DAY),
                "orb_amp_mag": float(amp_p),
                "orb_power": float(pp),
                "orb_log10_fap": float(logf_p),
                "orb_lono_log10_fap": float(lono_p),
                "orb_dual_agree": True,
                "orb_outofband_beat_wins": False,
                "is_ellipsoidal_2x": True,
                "harm_amp1": h_u[0],
                "harm_amp2": h_u[1],
                "harm_snr_a1": h_u[2],
                "harm_snr_a2": h_u[3],
                "harm_r2": h_u[4],
                "harm_t0_min_mjd": h_u[5],
            })

    # Engine C: Dense homoscedastic BLS (0.035 - 15.0 d) + Dip-Pair Harmonic BLS (0.035 - 30.0 d)
    # + direct phase-matched BLS refinement at Engine B's exact orb_period_d (1x & 2x)!
    dip4_mask = ((y >= 0.12) & (y / np.maximum(dy, 1e-4) >= 4.0)) | ((y >= 0.25) & (y / sigma_hom >= 5.0))
    if int(np.sum(dip4_mask)) >= 3 and n_tot >= 40:
        bls = BoxLeastSquares(t, -np.clip(y, -0.5, 4.0), dy_hom)
        best_bls = None

        # Exact-period eclipse check at Engine B's detected period (catches HW Vir & grazing sdB+WD directly!).
        orb_cand_ps: list[float] = []
        if math.isfinite(out["orb_period_d"]) and out["orb_period_d"] >= 0.035:
            orb_cand_ps.append(float(out["orb_period_d"]))
            if math.isfinite(out["orb_raw_ls_period_d"]) and out["orb_raw_ls_period_d"] >= 0.035:
                orb_cand_ps.append(float(out["orb_raw_ls_period_d"]))
                orb_cand_ps.append(float(2.0 * out["orb_raw_ls_period_d"]))
        for p_ref in orb_cand_ps:
            p_grid = np.array([p_ref], dtype=np.float64)
            d_grid = np.array([min(0.012, 0.20 * p_ref), min(0.025, 0.30 * p_ref)])
            d_grid = np.unique(d_grid[d_grid >= 0.002])
            if len(d_grid) > 0:
                res_o = bls.power(p_grid, d_grid, objective="snr")
                cand_o = _select_best_bls(t, y, is_g, is_r, sigma_hom, res_o, min_df=0.001, top_k=2)
                if cand_o is not None and (
                    best_bls is None or (cand_o[8] == 0 and (best_bls[8] > 0 or cand_o[9] > best_bls[9]))
                ):
                    best_bls = cand_o

        dip_periods_short = _build_dip_pair_periods(t, y, dip4_mask, p_min=0.035, p_max=1.025, max_nights=15, max_periods=25_000)
        if len(dip_periods_short) > 0:
            res_ds = bls.power(dip_periods_short, np.array([0.003, 0.006, 0.010]), objective="snr")
            cand_ds = _select_best_bls(t, y, is_g, is_r, sigma_hom, res_ds, min_df=0.005, top_k=6)
            if cand_ds is not None and (
                best_bls is None or (cand_ds[8] == 0 and (best_bls[8] > 0 or cand_ds[9] > best_bls[9]))
            ):
                best_bls = cand_ds

        dip_periods_long = _build_dip_pair_periods(t, y, dip4_mask, p_min=1.025, p_max=30.0, max_nights=15, max_periods=25_000)
        if len(dip_periods_long) > 0:
            res_dl = bls.power(dip_periods_long, np.array([0.005, 0.010, 0.020]), objective="snr")
            cand_dl = _select_best_bls(t, y, is_g, is_r, sigma_hom, res_dl, min_df=0.003, top_k=6)
            if cand_dl is not None and (
                best_bls is None or (cand_dl[8] == 0 and (best_bls[8] > 0 or cand_dl[9] > best_bls[9]))
            ):
                best_bls = cand_dl

        # Dense log-BLS safety net for wide shallow eclipses (0.25 - 15.0 d).
        periods_bls = np.geomspace(0.25, 15.0, int(n_bls_periods))
        periods_bls = periods_bls[~is_orbital_alias(1.0 / periods_bls)]
        if len(periods_bls) > 0:
            res_w = bls.power(periods_bls, np.array([0.008, 0.018, 0.035, 0.065]), objective="snr")
            cand_w = _select_best_bls(t, y, is_g, is_r, sigma_hom, res_w, min_df=0.005, top_k=5)
            if cand_w is not None and (
                best_bls is None or (cand_w[8] == 0 and (best_bls[8] > 0 or cand_w[9] > best_bls[9]))
            ):
                best_bls = cand_w

        if best_bls is not None:
            per_b, t0_b, dur_b, dep_b, n_in, n_ig, n_ir, n_ng, n_flat, s_lono = best_bls
            out["bls_had_flat_core"] = bool(n_flat > 0)
            if n_flat == 0 and n_in >= 6 and n_ig >= 1 and n_ir >= 1 and n_ng >= 3 and s_lono >= 10.0:
                # Sub-harmonic check: prefer 0.5*P or 2*P only if clearly asymmetric/cleaner? Keep true peak unless 0.5*P has zero flat core & higher LONO.
                out.update({
                    "bls_period_d": float(per_b),
                    "bls_t0_mjd": float(t0_b),
                    "bls_dur_min": float(dur_b * 1440.0),
                    "bls_depth_mag": float(dep_b),
                    "bls_n_in": int(n_in),
                    "bls_n_in_g": int(n_ig),
                    "bls_n_in_r": int(n_ir),
                    "bls_n_nights": int(n_ng),
                    "bls_n_flat_core": 0,
                    "bls_snr_lono": float(s_lono),
                })

    return out


def resolve_orbital_diurnal_alias(
    t: np.ndarray,
    y: np.ndarray,
    dy_hom: np.ndarray,
    p_ls_d: float,
    f_min: float = 1.0 / 15.0,
    f_max: float = 48.0,
) -> tuple[float, float, float, bool]:
    """Compare ``f0 = 1/p_ls_d`` against ``±1, ±2 c/d`` solar/sidereal beats using LS + 2-harmonic R²."""
    if len(t) < 20 or float(np.std(y)) <= 0.0 or not (math.isfinite(p_ls_d) and p_ls_d > 0.0):
        return p_ls_d, float("nan"), float("nan"), False
    f0 = 1.0 / float(p_ls_d)
    ls = LombScargle(t, y, dy_hom, nterms=1)
    p0 = float(np.max(ls.power(np.linspace(max(f_min, f0 - 0.003), min(f_max, f0 + 0.003), 61))))
    _, _, _, _, r2_0, _ = fit_two_harmonic_orbit(t, y, dy_hom, float(p_ls_d))
    if not math.isfinite(r2_0):
        r2_0 = 0.0
    best_f, best_p, best_r2 = f0, p0, r2_0
    for k in (1, 2):
        for base in (SIDEREAL_FREQ_INV_DAY, 1.0):
            for fc in (f0 + k * base, abs(f0 - k * base)):
                if f_min <= fc <= f_max and abs(fc - f0) > 0.02 and not bool(is_orbital_alias(fc)):
                    fg = np.linspace(max(f_min, fc - 0.003), min(f_max, fc + 0.003), 61)
                    pw = ls.power(fg)
                    im = int(np.argmax(pw))
                    f_ref = float(fg[im])
                    p_ref = float(pw[im])
                    if p_ref <= best_p * 1.03:
                        continue
                    _, _, _, _, r2_c, _ = fit_two_harmonic_orbit(t, y, dy_hom, 1.0 / f_ref)
                    if math.isfinite(r2_c) and r2_c >= best_r2 + 0.01:
                        best_f, best_p, best_r2 = f_ref, p_ref, r2_c
    changed = bool(abs(best_f - f0) > 0.02)
    return float(1.0 / best_f), float(best_p), float(best_r2), changed


def test_double_period_ellipsoidal_or_eb(
    t: np.ndarray,
    y: np.ndarray,
    dy_hom: np.ndarray,
    p_ls_d: float,
    amp_ls: float,
) -> tuple[bool, float, tuple[float, float, float, float, float, float]]:
    """Test ``1×`` vs ``2×`` two-harmonic fits across ``p_ls_d <= 3.0 d`` for ellipsoidal/EB doubling."""
    h1 = fit_two_harmonic_orbit(t, y, dy_hom, p_ls_d)
    if not (math.isfinite(p_ls_d) and 0.0 < p_ls_d <= 3.0):
        return False, p_ls_d, h1
    a1_1, a2_1, s1_1, s2_1, r2_1, _ = h1
    h2 = fit_two_harmonic_orbit(t, y, dy_hom, 2.0 * p_ls_d)
    a1_2, a2_2, s1_2, s2_2, r2_2, _ = h2
    if p_ls_d <= 0.068:
        asym_2x = (
            math.isfinite(a1_2) and math.isfinite(s1_2) and math.isfinite(a2_2)
            and a1_2 >= 0.0025 and s1_2 >= 2.8 and a2_2 >= 0.70 * a1_2
        )
        roche_2x = (p_ls_d <= 0.045) and math.isfinite(amp_ls) and (amp_ls >= 0.018)
        if asym_2x or roche_2x:
            return True, float(2.0 * p_ls_d), h2
    else:
        asym_2x_wide = (
            math.isfinite(a1_2) and math.isfinite(s1_2) and math.isfinite(a2_2)
            and math.isfinite(r2_1) and math.isfinite(r2_2)
            and a1_2 >= 0.003 and s1_2 >= 4.0 and a2_2 >= 0.70 * a1_2
            and r2_2 >= r2_1 + 0.005
        )
        if asym_2x_wide:
            return True, float(2.0 * p_ls_d), h2
    return False, float(p_ls_d), h1


def resolve_bls_submultiple_period(
    t: np.ndarray,
    y: np.ndarray,
    is_g: np.ndarray,
    is_r: np.ndarray,
    sigma_hom: float,
    per_b: float,
    t0_b: float,
    dur_d: float,
    max_k: int = 12,
) -> tuple[float, int, int, int, int, int, float, float, int]:
    """Check ``per_b / k`` (``k = 2..max_k``) to collapse BLS integer-multiple periods onto ``1×``."""
    base = _eval_bls_candidate(t, y, is_g, is_r, sigma_hom, per_b, t0_b, dur_d)
    n_in_1, n_ig_1, n_ir_1, n_ng_1, n_flat_1, dep_1, s_lono_1 = base
    best = (float(per_b), n_in_1, n_ig_1, n_ir_1, n_ng_1, n_flat_1, float(dep_1), float(s_lono_1), 1)
    if not (math.isfinite(per_b) and per_b > 0.0 and math.isfinite(dur_d) and dur_d > 0.0):
        return best
    thresh = max(11.0, 1.05 * s_lono_1)
    for k in range(2, int(max_k) + 1):
        pk = float(per_b) / float(k)
        if pk < 0.035 or bool(is_orbital_alias(1.0 / pk)):
            continue
        res = _eval_bls_candidate(t, y, is_g, is_r, sigma_hom, pk, t0_b, dur_d)
        n_in, n_ig, n_ir, n_ng, n_flat, dep, s_lono = res
        if (
            n_flat == 0
            and n_in >= 6
            and n_ig >= 1
            and n_ir >= 1
            and n_ng >= 3
            and dep >= 0.12
            and s_lono >= thresh
        ):
            best = (pk, n_in, n_ig, n_ir, n_ng, n_flat, float(dep), float(s_lono), k)
    return best


def compute_bls_permutation_fap(
    t: np.ndarray,
    y: np.ndarray,
    is_g: np.ndarray,
    is_r: np.ndarray,
    sigma_hom: float,
    dur_d: float,
    n_ng_obs: int,
    snr_lono_obs: float,
    *,
    p_min: float = 1.025,
    p_max: float = 30.0,
    n_trials: int = 200,
    seed: int = 42,
) -> float:
    """Trap #18 geometric null test for sparse BLS-only ``P >= 1.0 d`` eclipse alignments."""
    if (
        len(t) < 20
        or n_ng_obs < 3
        or not (math.isfinite(dur_d) and dur_d > 0.0 and math.isfinite(snr_lono_obs) and snr_lono_obs > 0.0)
    ):
        return 1.0
    nights = np.floor(t).astype(np.int64)
    u_nights = np.unique(nights)
    if len(u_nights) < max(n_ng_obs + 2, 6):
        return 1.0
    rng = np.random.default_rng(int(seed))
    # Map each unique night to one representative epoch (its median MJD).
    n_pos = {int(ng): float(np.median(t[nights == ng])) for ng in u_nights}
    night_times = np.array([n_pos[int(ng)] for ng in u_nights], dtype=np.float64)
    half_dur = 0.5 * float(dur_d)
    core_dur = 0.30 * float(dur_d)
    target_snr = 0.85 * float(snr_lono_obs)
    hits = 0
    dep_fake = max(0.18, float(snr_lono_obs) * float(sigma_hom) / math.sqrt(max(n_ng_obs - 1, 1)))
    for _ in range(int(n_trials)):
        chosen_idx = rng.choice(len(u_nights), size=int(n_ng_obs), replace=False)
        chosen_ng = set(int(u_nights[i]) for i in chosen_idx)
        t_dips = np.sort(night_times[chosen_idx])
        found = False
        # Test exact harmonic periods linking pairs of chosen nights.
        cand_ps: list[float] = []
        for i in range(len(t_dips)):
            for j in range(i + 1, len(t_dips)):
                dt = float(t_dips[j] - t_dips[i])
                if dt < p_min:
                    continue
                n_lo = max(1, int(math.ceil(dt / p_max)))
                n_hi = min(int(math.floor(dt / p_min)), n_lo + 400)
                if n_hi >= n_lo:
                    for n_h in range(n_lo, n_hi + 1):
                        cand_ps.append(dt / float(n_h))
        if not cand_ps:
            continue
        if len(cand_ps) > 200:
            step = len(cand_ps) / 200.0
            cand_arr = np.asarray([cand_ps[min(len(cand_ps) - 1, int(k * step))] for k in range(200)], dtype=np.float64)
        else:
            cand_arr = np.asarray(cand_ps, dtype=np.float64)
        cand_arr = cand_arr[~is_orbital_alias(1.0 / cand_arr)]
        if len(cand_arr) == 0:
            continue
        t0_ref = float(t_dips[0])
        is_dip_night = np.isin(nights, u_nights[chosen_idx])
        for p_try in cand_arr:
            ph = ((t - t0_ref + 0.5 * p_try) % p_try) - 0.5 * p_try
            in_core_flat = (np.abs(ph) <= core_dur) & (~is_dip_night)
            if np.any(in_core_flat):
                continue
            in_tr = (np.abs(ph) <= half_dur) & is_dip_night
            ng_hit = np.unique(nights[in_tr])
            if len(ng_hit) >= 3:
                n_in = int(np.sum(in_tr))
                _, c_ng = np.unique(nights[in_tr], return_counts=True)
                n_lono = max(0, n_in - int(np.max(c_ng)))
                if n_lono > 0:
                    s_est = dep_fake / (sigma_hom * math.sqrt(1.0 / n_lono + 1.0 / max(len(t) - n_in, 1)))
                    if s_est >= target_snr and np.any(in_tr & is_g) and np.any(in_tr & is_r):
                        found = True
                        break
        if found:
            hits += 1
    return float(hits / float(n_trials))


def classify_hotsd_candidate(row: dict[str, Any]) -> tuple[str, str, str]:
    """Classify one hot subdwarf blindly into 1 of 5 buckets (zero SpClass/VSX labels).

    Returns ``(final_bucket, blind_class, decision_reason)``.
    """
    halo = str(row.get("halo_class", "CLEAN") or "CLEAN").strip()
    if halo and halo not in ("CLEAN", "NOT_CHECKED"):
        return BUCKET_CONTAMINANT_ALIAS_OR_BLEND, "BLIND_FP_HALO_OR_BLEND", f"HALO_{halo}"

    n_ztf = int(_to_float(row.get("n_ztf_tot"))) if math.isfinite(_to_float(row.get("n_ztf_tot"))) else 0
    if n_ztf < 30:
        return BUCKET_QUIET_OR_LOW_ZTF, "BLIND_LOW_ZTF_COVERAGE", f"LOW_ZTF_N={n_ztf}"

    max_br = _to_float(row.get("max_bright_mag_3rd"))
    c2t = _to_float(row.get("chi2_trim_comb"))
    if math.isfinite(max_br) and max_br >= 0.55 and math.isfinite(c2t) and c2t >= 4.0:
        return BUCKET_CONTAMINANT_ALIAS_OR_BLEND, "BLIND_FP_CV_OUTBURST_CONTAMINANT", f"OUTBURST_BR3={max_br:.2f}"

    orb_p = _to_float(row.get("orb_period_d"))
    orb_fap = _to_float(row.get("orb_log10_fap"))
    orb_lono = _to_float(row.get("orb_lono_log10_fap"))
    orb_amp = _to_float(row.get("orb_amp_mag"))
    orb_dual = _is_true(row.get("orb_dual_agree"))
    orb_oob = _is_true(row.get("orb_outofband_beat_wins"))
    is_2x = _is_true(row.get("is_ellipsoidal_2x"))
    orb_raw_p = _to_float(row.get("orb_raw_ls_period_d"))
    if not math.isfinite(orb_raw_p) and math.isfinite(orb_p):
        orb_raw_p = orb_p / 2.0 if is_2x else orb_p
    ironclad_orb_rational_ok = (
        math.isfinite(orb_lono) and orb_lono <= -50.0
        and math.isfinite(orb_amp) and orb_amp >= 0.025
        and orb_dual and (not orb_oob)
    )
    alias_check_fn = is_core_diurnal_or_lunar_alias if ironclad_orb_rational_ok else is_orbital_alias
    orb_lunar_beat_alias = (
        (math.isfinite(orb_raw_p) and orb_raw_p > 0.0 and bool(alias_check_fn(1.0 / orb_raw_p)))
        or (math.isfinite(orb_p) and orb_p > 0.0 and bool(alias_check_fn(1.0 / orb_p)))
    )
    a1 = _to_float(row.get("harm_amp1"))
    a2 = _to_float(row.get("harm_amp2"))

    bls_p = _to_float(row.get("bls_period_d"))
    bls_dep = _to_float(row.get("bls_depth_mag"))
    bls_lono = _to_float(row.get("bls_snr_lono"))
    bls_flat = int(_to_float(row.get("bls_n_flat_core"))) if math.isfinite(_to_float(row.get("bls_n_flat_core"))) else 0
    bls_ng = int(_to_float(row.get("bls_n_nights"))) if math.isfinite(_to_float(row.get("bls_n_nights"))) else 0
    bls_ig = int(_to_float(row.get("bls_n_in_g"))) if math.isfinite(_to_float(row.get("bls_n_in_g"))) else 0
    bls_ir = int(_to_float(row.get("bls_n_in_r"))) if math.isfinite(_to_float(row.get("bls_n_in_r"))) else 0
    bls_nin_raw = _to_float(row.get("bls_n_in"))
    bls_nin = int(bls_nin_raw) if math.isfinite(bls_nin_raw) else (bls_ig + bls_ir)
    bls_perm_fap = _to_float(row.get("bls_perm_fap"))
    bls_ok = (
        math.isfinite(bls_p)
        and bls_p > 0.0
        and not bool(is_orbital_alias(1.0 / bls_p))
        and bls_flat == 0
        and bls_nin >= 6
        and bls_ng >= 3
        and bls_ig >= 1
        and bls_ir >= 1
        and math.isfinite(bls_lono)
        and bls_lono >= 11.0
        and math.isfinite(bls_dep)
        and bls_dep >= 0.12
    )

    bp_rp = _to_float(row.get("bp_rp"))
    ebv = _to_float(row.get("ebv"))
    bprp0 = (bp_rp - 1.3 * (ebv if math.isfinite(ebv) else 0.0)) if math.isfinite(bp_rp) else float("nan")
    blue_hotsd_ok = (not math.isfinite(bprp0)) or (bprp0 <= 0.05)

    oid_off = _to_float(row.get("max_oid_offset_mag"))
    ironclad_sig = (math.isfinite(orb_lono) and orb_lono <= -15.0) or (bls_ok and bls_lono >= 15.0)
    if math.isfinite(oid_off) and oid_off >= 0.15 and not ironclad_sig:
        return BUCKET_CONTAMINANT_ALIAS_OR_BLEND, "BLIND_FP_OID_OFFSET", f"OID_OFFSET_{oid_off:.2f}"

    orb_ok = (
        math.isfinite(orb_p)
        and orb_p > 0.0
        and math.isfinite(orb_fap)
        and orb_fap <= -6.0
        and math.isfinite(orb_lono)
        and orb_lono <= -6.0
        and orb_dual
        and (not orb_oob)
        and (not orb_lunar_beat_alias)
    )

    # Gate 3: Ultra-compact sdB + dark WD pure ellipsoidal / Doppler-beaming (GW progenitor!).
    ellip_dom = math.isfinite(a2) and (a2 >= 1.25 * max(a1 if math.isfinite(a1) else 0.0, 1e-6))
    if (
        orb_ok
        and blue_hotsd_ok
        and math.isfinite(orb_raw_p)
        and orb_raw_p <= 0.068
        and orb_p <= 0.140
        and is_2x
        and ellip_dom
    ):
        return (
            BUCKET_ULTRACOMPACT_SDB_WD,
            "BLIND_ULTRACOMPACT_SDB_WD",
            f"ELLIP_2X_PORB={orb_p:.5f}d_LONOFAP={orb_lono:.1f}",
        )
    if (
        bls_ok
        and blue_hotsd_ok
        and bls_p <= 0.35
        and bls_dep <= 0.35
        and orb_ok
        and ellip_dom
    ):
        return (
            BUCKET_ULTRACOMPACT_SDB_WD,
            "BLIND_ULTRACOMPACT_SDB_WD",
            f"GRAZING_ELLIP_BLS_P={bls_p:.5f}d_LONO={bls_lono:.1f}",
        )

    # Gate 4: HW Vir eclipsers, wider DOUBLE_2X ellipsoidal/EBs, ambiguous A1~A2 compact binaries,
    # and physical (P <= 1.0 d) single-wave reflection binaries (sdB + dM/BD).
    if bls_ok:
        if not orb_ok:
            if is_pn_central_star(row.get("name"), row.get("sp_class")):
                return (
                    BUCKET_CONTAMINANT_ALIAS_OR_BLEND,
                    "BLIND_FP_PN_NEBULAR_CONTAMINATION",
                    f"PN_BLS_ONLY_P={bls_p:.4f}d",
                )
            if bls_p >= 1.0 and (bls_ng < 5 or (math.isfinite(bls_perm_fap) and bls_perm_fap > 0.05)):
                return (
                    BUCKET_CONTAMINANT_ALIAS_OR_BLEND,
                    "BLIND_FP_SPARSE_BLS_OR_CHANCE_DIP",
                    f"SPARSE_BLS_P={bls_p:.4f}d_NG={bls_ng}",
                )
        return (
            BUCKET_HW_VIR_OR_REFLECTION,
            "BLIND_HW_VIR_ECLIPSER",
            f"BLS_P={bls_p:.5f}d_DEP={bls_dep:.2f}_LONO={bls_lono:.1f}",
        )
    if orb_ok and blue_hotsd_ok and is_2x:
        if math.isfinite(orb_p) and orb_p <= 0.140:
            return (
                BUCKET_HW_VIR_OR_REFLECTION,
                "BLIND_COMPACT_BINARY_AMBIGUOUS_A1A2",
                f"AMBIG_A1A2_PORB={orb_p:.5f}d_LONOFAP={orb_lono:.1f}",
            )
        return (
            BUCKET_HW_VIR_OR_REFLECTION,
            "BLIND_ELLIPSOIDAL_OR_ECLIPSER_2X",
            f"ELLIP_EB_2X_PORB={orb_p:.5f}d_LONOFAP={orb_lono:.1f}",
        )
    if (
        orb_ok
        and (not is_2x)
        and math.isfinite(orb_amp)
        and orb_amp >= 0.012
        and math.isfinite(c2t)
        and c2t >= 1.6
        and orb_p <= 1.0
    ):
        return (
            BUCKET_HW_VIR_OR_REFLECTION,
            "BLIND_REFLECTION_SDB_DM_BD",
            f"REFL_P={orb_p:.5f}d_AMP={orb_amp:.3f}_LONOFAP={orb_lono:.1f}",
        )

    # Gate 5: Cool sdA/SX Phe mimics routed to contaminant; honest sdBV / periodic rotator bucket.
    if orb_ok and is_2x and (not blue_hotsd_ok):
        return (
            BUCKET_CONTAMINANT_ALIAS_OR_BLEND,
            "BLIND_SDA_SXPHE_MIMIC",
            f"COOL_COLOR_PULS_P={orb_raw_p:.5f}d_BPRP0={bprp0:.2f}",
        )
    puls_p_s = _to_float(row.get("puls_period_s"))
    puls_fap = _to_float(row.get("puls_log10_fap"))
    puls_lono = _to_float(row.get("puls_lono_log10_fap"))
    puls_pow = _to_float(row.get("puls_power"))
    puls_dsnr = _to_float(row.get("puls_dual_snr_min"))
    low_pow = _to_float(row.get("low_freq_power"))
    low_leak = math.isfinite(low_pow) and math.isfinite(puls_pow) and low_pow >= 0.12 and low_pow > 1.3 * puls_pow
    low_fap_sideband = math.isfinite(orb_fap) and math.isfinite(puls_fap) and (orb_fap < puls_fap - 2.0)

    if (
        math.isfinite(puls_p_s)
        and 120.0 <= puls_p_s <= 1650.0
        and math.isfinite(puls_fap)
        and puls_fap <= -6.0
        and math.isfinite(puls_lono)
        and puls_lono <= -6.0
        and math.isfinite(puls_dsnr)
        and puls_dsnr >= 3.0
        and (not low_leak)
        and (not low_fap_sideband)
    ):
        return (
            BUCKET_SDBV_PULSATOR_OR_ROT,
            "BLIND_SDBV_PMODE_PULSATOR",
            f"SDBV_P={puls_p_s:.1f}s_LONOFAP={puls_lono:.1f}",
        )
    if orb_ok:
        if orb_p <= 0.15 and not is_composite_sp_class(row.get("sp_class")):
            return (
                BUCKET_SDBV_PULSATOR_OR_ROT,
                "BLIND_SDBV_GMODE_CAND",
                f"GMODE_P={orb_p:.5f}d_LONOFAP={orb_lono:.1f}",
            )
        return (
            BUCKET_SDBV_PULSATOR_OR_ROT,
            "BLIND_ROTATOR_OR_COMPOSITE_COMPANION",
            f"ROT_COMP_P={orb_p:.5f}d_LONOFAP={orb_lono:.1f}",
        )

    # Gate 6: Raw triggers killed by out-of-band beats, Trap #15 lunar beats, flat cores, or single-night artifacts.
    if orb_oob and math.isfinite(orb_fap) and orb_fap <= -6.0 and orb_dual:
        return (
            BUCKET_CONTAMINANT_ALIAS_OR_BLEND,
            "BLIND_FP_DIURNAL_BEAT_ALIAS",
            f"OOB_BEAT_TRUE_P={_to_float(row.get('orb_true_unaliased_period_d')):.4f}d",
        )
    if orb_lunar_beat_alias and math.isfinite(orb_fap) and orb_fap <= -6.0 and orb_dual:
        return (
            BUCKET_CONTAMINANT_ALIAS_OR_BLEND,
            "BLIND_FP_LUNAR_BEAT_FOREST",
            f"TRAP15_LUNAR_BEAT_P={orb_raw_p:.5f}d",
        )
    if _is_true(row.get("bls_had_flat_core")):
        return BUCKET_CONTAMINANT_ALIAS_OR_BLEND, "BLIND_FP_FLAT_CORE", "FLAT_CORE_CONTRADICTION"
    if (math.isfinite(puls_fap) and puls_fap <= -6.0) or (math.isfinite(orb_fap) and orb_fap <= -6.0):
        return BUCKET_CONTAMINANT_ALIAS_OR_BLEND, "BLIND_FP_LOW_LONO_OR_SINGLE_BAND", "FAILED_DUAL_OR_LONO_GUARD"

    return BUCKET_QUIET_OR_LOW_ZTF, "BLIND_QUIET_HOTSD", "NO_SIGNIFICANT_VARIABILITY"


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
