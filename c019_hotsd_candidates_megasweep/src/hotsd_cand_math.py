"""Unified 4-engine 2.0 min - 30.0 d math engine for Color #19 (Culpan+22 hotsd candidates).

Combines Color #16 hot-subdwarf astrophysics (DOUBLE_2X ellipsoidal vs. single-wave reflection,
dereddened (BP-RP)_0 color gate, Peters 1964 GW merger timescale, BJD_TDB ephemerides) with
Color #18's 29x lossless optimizations and all 17 empirical cross-survey trap defenses:
1. Sub-day homoscedastic BLS (5.0 min - 1.025 d): 1-min harmonic-summed RFFT pre-screen +
   cached geometric grids (45k + 60k + 40k) + Dip-Pair Harmonic BLS + direct Engine-2 phase
   check (1x and 2x), with Trap #17 inverted-duty-cycle / 85 s dither guards and total-eclipse
   red-floor rescue.
2. Long-period eclipser / transit BLS (1.025 - 30.0 d): two-tier lossless BLS_WIDE (90k) +
   Dip-Pair Harmonic BLS (up to 60k), Trap #14 masked, zero-flat-core verification, and
   sub-day subharmonic dominance check.
3. Ultra-short sdBV p-mode / rapid rotator / ultra-compact sdB+WD RFFT+LS ([48.05, 720.0] c/d,
   2.0 - 29.97 min): solar/sidereal harmonic mask, dual-band SNR + agreement, low-frequency
   leakage guard, mandatory LONO, and 10-30 min ellipsoidal DOUBLE_2X promotion.
4. Orbital / ellipsoidal / reflection / rotator RFFT+LS ([0.0667, 48.00] c/d, 30 min - 15 d):
   split sub-day vs. 1.025-15 d with pre-merged Trap #14 + Trap #15 lunar-diurnal beat forest
   masking, out-of-band beat check, mandatory LONO, and two-harmonic DOUBLE_2X decomposition.

All functions are deterministic, offline (except optional BJD_TDB site lookup), free of
``iterrows()``, and preserve 64-bit string/int Gaia source_ids.

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import math
from functools import lru_cache
from typing import Any

import numpy as np
import pandas as pd
from astropy import units as u
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time
from astropy.timeseries import BoxLeastSquares, LombScargle
from scipy.fft import rfft as scipy_rfft, rfftfreq as scipy_rfftfreq

GAIA_DR3_EPOCH_MJD = 57388.5
J2000_EPOCH_MJD = 51544.5
ZTF_MEAN_EPOCH_MJD = 59215.0
DAYS_PER_JULIAN_YEAR = 365.25
SIDEREAL_FREQ_INV_DAY = 1.002737909350795
SYNODIC_MONTH_D = 29.530588

# Palomar Observatory (ZTF site) for BJD_TDB barycentric conversion.
PALOMAR_LON_DEG = -116.863
PALOMAR_LAT_DEG = 33.356
PALOMAR_HEIGHT_M = 1712.0

# SI physical constants for Kepler + Peters (1964) GW merger timescale.
_G_SI = 6.67430e-11
_C_SI = 2.99792458e8
_MSUN_KG = 1.98840987e30
_RSUN_M = 6.957e8
_SEC_PER_DAY = 86400.0
_SEC_PER_MYR = 1.0e6 * 365.25 * _SEC_PER_DAY

# Safe NA values preserving AAVSO VSX "NA" / "NA:" Fast Classical Nova tags (Trap #13).
SAFE_NA_VALUES = ["", "#N/A", "NULL", "null", "NaN", "nan", "-NaN", "-nan", "inf", "-inf"]

# Final 5 canonical vetting buckets for Color #19.
BUCKET_ULTRACOMPACT_SDB_WD = "ULTRACOMPACT_SDB_WD_GW_CANDIDATE"
BUCKET_HW_VIR_OR_REFLECTION = "HW_VIR_ECLIPSER_OR_REFLECTION_BINARY"
BUCKET_SDBV_PULSATOR_OR_ROT = "SDBV_PULSATOR_OR_PERIODIC_ROTATOR"
BUCKET_CONTAMINANT_ALIAS_OR_BLEND = "CONTAMINANT_CV_OUTBURSTER_ALIAS_OR_BLEND"
BUCKET_QUIET_OR_LOW_ZTF = "QUIET_OR_LOW_ZTF_HOTSD_CANDIDATE"

ALL_BUCKETS = (
    BUCKET_ULTRACOMPACT_SDB_WD,
    BUCKET_HW_VIR_OR_REFLECTION,
    BUCKET_SDBV_PULSATOR_OR_ROT,
    BUCKET_CONTAMINANT_ALIAS_OR_BLEND,
    BUCKET_QUIET_OR_LOW_ZTF,
)


def _to_float(val: Any) -> float:
    """Convert any scalar safely to a finite float or NaN."""
    if val is None:
        return float("nan")
    try:
        out = float(val)
    except (TypeError, ValueError):
        return float("nan")
    return out if math.isfinite(out) else float("nan")


def _is_true(val: Any) -> bool:
    """Parse boolean CSV/dict cells safely without pandas FutureWarnings."""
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


def classify_bright_halo_contamination(target_gmag: float, nb_sep_arcsec: float, nb_gmag: float) -> str:
    """Classify close PSF blend and bright-star halo glare contamination (Trap #5 gates)."""
    if not (math.isfinite(target_gmag) and math.isfinite(nb_sep_arcsec) and math.isfinite(nb_gmag)):
        return "CLEAN"
    sep = float(nb_sep_arcsec)
    dg = float(target_gmag - nb_gmag)
    if sep <= 2.5:
        return "GAIA_NEIGHBOR_BLEND_2P5ARC"
    if sep <= 6.0 and nb_gmag <= target_gmag + 1.0:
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
    """Linearly propagate equatorial coordinates across epochs with cos(dec) scaling."""
    was_scalar = all(np.ndim(v) == 0 for v in (ra_deg, dec_deg, pmra_mas_yr, pmdec_mas_yr, mjd_to))
    ra = np.asarray(ra_deg, dtype=np.float64)
    dec = np.asarray(dec_deg, dtype=np.float64)
    pmra_in = np.asarray(pmra_mas_yr, dtype=np.float64)
    pmdec_in = np.asarray(pmdec_mas_yr, dtype=np.float64)
    pmra = np.where(np.isfinite(pmra_in), pmra_in, 0.0)
    pmdec = np.where(np.isfinite(pmdec_in), pmdec_in, 0.0)
    dt_yr = (np.asarray(mjd_to, dtype=np.float64) - float(mjd_from)) / DAYS_PER_JULIAN_YEAR
    dec_out = np.clip(dec + (pmdec * dt_yr) / 3_600_000.0, -90.0, 90.0)
    cos_d = np.maximum(np.cos(np.radians(dec)), 1e-6)
    ra_out = (ra + (pmra * dt_yr) / (3_600_000.0 * cos_d)) % 360.0
    if was_scalar:
        return float(ra_out.item()), float(dec_out.item())
    return ra_out, dec_out


def angular_sep_arcsec(ra1: Any, dec1: Any, ra2: Any, dec2: Any) -> Any:
    """Compute exact spherical separation in arcseconds via the Vincenty formula."""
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


def compute_trimmed_chi2_red(y_rel: np.ndarray, dy: np.ndarray, n_trim: int = 2) -> float:
    """Compute reduced chi-squared after trimming the ``n_trim`` largest squared residuals."""
    y = np.asarray(y_rel, dtype=np.float64)
    e = np.maximum(np.asarray(dy, dtype=np.float64), 1e-4)
    ok = np.isfinite(y) & np.isfinite(e)
    y, e = y[ok], e[ok]
    if len(y) <= max(2, int(n_trim) + 1):
        return float("nan")
    z = (y - float(np.median(y))) / e
    s = np.sort(z * z)
    keep = s[: len(y) - int(n_trim)] if int(n_trim) > 0 else s
    return float(np.sum(keep) / max(1, len(keep) - 1))


def compute_bprp0(bp_rp: Any, ebpminrp_gspphot: Any, glat_deg: Any = float("nan")) -> tuple[float, str]:
    """Compute dereddened ``(BP-RP)_0`` without ever mistaking ``E(BP/RP)c`` for extinction."""
    c_raw = _to_float(bp_rp)
    ebprp = _to_float(ebpminrp_gspphot)
    b = _to_float(glat_deg)
    if not math.isfinite(c_raw):
        return float("nan"), "MISSING"
    if math.isfinite(ebprp) and -0.05 <= ebprp <= 3.0:
        return float(c_raw - max(0.0, ebprp)), "GAIA_GSPPHOT"
    if math.isfinite(b) and abs(b) > 20.0:
        return float(c_raw), "UNCORRECTED_HIGH_LAT"
    return float(c_raw), "UNCORRECTED_LOW_LAT"


def compute_sdb_wd_physics(
    p_orb_d: float,
    m1_msun: float = 0.47,
    m2_msun: float = 0.55,
    incl_deg: float = 60.0,
) -> dict[str, Any]:
    """Compute semi-major axis, expected RV ``K1``, Peters (1964) ``tau_GW``, and LISA ``f_GW``."""
    p_d = _to_float(p_orb_d)
    m1_v = _to_float(m1_msun)
    m2_v = _to_float(m2_msun)
    if not (math.isfinite(p_d) and p_d > 0.0 and math.isfinite(m1_v) and m1_v > 0.0 and math.isfinite(m2_v) and m2_v > 0.0):
        return {
            "a_rsun": float("nan"),
            "k1_pred_kms": float("nan"),
            "tau_gw_myr": float("nan"),
            "lisa_fgw_mhz": float("nan"),
            "merges_within_hubble": False,
        }
    p_sec = p_d * _SEC_PER_DAY
    m1 = m1_v * _MSUN_KG
    m2 = m2_v * _MSUN_KG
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


def peters_gw_merger_myr(p_orb_d: float, m1_msun: float = 0.47, m2_msun: float = 0.55) -> float:
    """Return Peters (1964) circular gravitational-wave merger timescale in Myr."""
    return float(compute_sdb_wd_physics(p_orb_d, m1_msun=m1_msun, m2_msun=m2_msun)["tau_gw_myr"])


def mjd_to_bjd_tdb(mjd_utc: float, ra_deg: float, dec_deg: float) -> float:
    """Convert ZTF Palomar ``MJD_UTC`` to solar-system barycentric ``BJD_TDB``."""
    m = _to_float(mjd_utc)
    r = _to_float(ra_deg)
    d = _to_float(dec_deg)
    if not (math.isfinite(m) and math.isfinite(r) and math.isfinite(d)):
        return float("nan")
    site = EarthLocation.from_geodetic(
        lon=PALOMAR_LON_DEG * u.deg,
        lat=PALOMAR_LAT_DEG * u.deg,
        height=PALOMAR_HEIGHT_M * u.m,
    )
    t_utc = Time(m, format="mjd", scale="utc", location=site)
    coord = SkyCoord(ra=r * u.deg, dec=d * u.deg, frame="icrs")
    ltt = t_utc.light_travel_time(coord, kind="barycentric")
    return float((t_utc.tdb + ltt).jd)


def hmjd_utc_to_bjd_tdb(hmjd_utc: Any, ra_deg: float, dec_deg: float) -> Any:
    """Convert SNAD ZTF API mid-exposure ``HMJD_UTC`` (``HJD_UTC - 2400000.5``) to ``BJD_TDB`` (Trap #21)."""
    was_scalar = np.ndim(hmjd_utc) == 0
    arr = np.atleast_1d(np.asarray(hmjd_utc, dtype=np.float64))
    r = _to_float(ra_deg)
    d = _to_float(dec_deg)
    if arr.size == 0 or not (math.isfinite(r) and math.isfinite(d)):
        return float("nan") if was_scalar else np.full_like(arr, np.nan)
    ok = np.isfinite(arr)
    out = np.full(arr.shape, np.nan, dtype=np.float64)
    if not np.any(ok):
        return float("nan") if was_scalar else out
    site = EarthLocation.from_geodetic(
        lon=PALOMAR_LON_DEG * u.deg,
        lat=PALOMAR_LAT_DEG * u.deg,
        height=PALOMAR_HEIGHT_M * u.m,
    )
    coord = SkyCoord(ra=r * u.deg, dec=d * u.deg, frame="icrs")
    tm_approx = Time(arr[ok], format="mjd", scale="utc", location=site)
    ltt_helio0 = tm_approx.light_travel_time(coord, kind="heliocentric").to_value(u.day)
    tm_obs0 = Time(arr[ok] - ltt_helio0, format="mjd", scale="utc", location=site)
    ltt_helio1 = tm_obs0.light_travel_time(coord, kind="heliocentric").to_value(u.day)
    tm_obs = Time(arr[ok] - ltt_helio1, format="mjd", scale="utc", location=site)
    ltt_bary = tm_obs.light_travel_time(coord, kind="barycentric").to_value(u.day)
    out[ok] = tm_obs.tdb.jd + ltt_bary
    return float(out[0]) if was_scalar else out


def _merge_intervals(raw: list[tuple[float, float]]) -> tuple[np.ndarray, np.ndarray]:
    """Sort and merge closed ``[lo, hi]`` intervals for exact O(log M) searchsorted masking."""
    if not raw:
        return np.empty(0, dtype=np.float64), np.empty(0, dtype=np.float64)
    srt = sorted(raw, key=lambda x: (x[0], x[1]))
    m_lo: list[float] = [srt[0][0]]
    m_hi: list[float] = [srt[0][1]]
    for lo, hi in srt[1:]:
        if lo <= m_hi[-1]:
            if hi > m_hi[-1]:
                m_hi[-1] = hi
        else:
            m_lo.append(lo)
            m_hi.append(hi)
    return np.asarray(m_lo, dtype=np.float64), np.asarray(m_hi, dtype=np.float64)


def _build_subday_alias_intervals() -> tuple[np.ndarray, np.ndarray]:
    """Pre-build exact closed intervals for Trap #15 diurnal, rational & lunar-beat masking."""
    raw: list[tuple[float, float]] = []
    # Half-day and integer solar/sidereal harmonics 0.5, 1..48 c/d (matches c016 + c018).
    raw.append((0.5 - 0.015, 0.5 + 0.015))
    raw.append((0.5 * SIDEREAL_FREQ_INV_DAY - 0.015, 0.5 * SIDEREAL_FREQ_INV_DAY + 0.015))
    for k in range(1, 49):
        tol = 0.025 if k <= 4 else 0.010
        raw.append((float(k) - tol, float(k) + tol))
        raw.append((k * SIDEREAL_FREQ_INV_DAY - tol, k * SIDEREAL_FREQ_INV_DAY + tol))
    # Integer subharmonics 1/q (q=2..30).
    for q in range(2, 31):
        val = 1.0 / q
        tol = 0.005 if q <= 5 else (0.003 if q <= 10 else 0.002)
        raw.append((val - tol, val + tol))
        raw.append((val * SIDEREAL_FREQ_INV_DAY - tol, val * SIDEREAL_FREQ_INV_DAY + tol))
    # Low-order rationals p/q (q <= 6), incl. 2/3, 4/3, 3/2, 5/3, 10/3.
    for q in range(2, 7):
        for p_num in range(1, 6 * q + 1):
            if math.gcd(p_num, q) != 1:
                continue
            val = p_num / q
            if 0.04 <= val <= 48.0:
                raw.append((val - 0.0045, val + 0.0045))
                raw.append((val * SIDEREAL_FREQ_INV_DAY - 0.0045, val * SIDEREAL_FREQ_INV_DAY + 0.0045))
    # Trap #14 + Trap #15: full lunar-diurnal beat forest k +/- m / P_syn (both + and -!).
    lunar_f = 1.0 / SYNODIC_MONTH_D
    for m in (1, 2, 3, 4):
        raw.append((m * lunar_f - 0.0030, m * lunar_f + 0.0030))
        tol_m = 0.0065 if m <= 2 else 0.0055
        for base in (1.0, SIDEREAL_FREQ_INV_DAY):
            raw.append((base - m * lunar_f - tol_m, base - m * lunar_f + tol_m))
            raw.append((base + m * lunar_f - tol_m, base + m * lunar_f + tol_m))
    for m in (1, 2):
        for base in (0.5, 0.5 * SIDEREAL_FREQ_INV_DAY):
            raw.append((base - m * lunar_f - 0.0035, base - m * lunar_f + 0.0035))
            raw.append((base + m * lunar_f - 0.0035, base + m * lunar_f + 0.0035))
        for k in range(2, 11):
            tol_k = 0.0065
            for base in (float(k), k * SIDEREAL_FREQ_INV_DAY):
                raw.append((base - m * lunar_f - tol_k, base - m * lunar_f + tol_k))
                raw.append((base + m * lunar_f - tol_k, base + m * lunar_f + tol_k))
    # Overlap guard sidebands at [47.95, 48.05] & [49.95, 50.05] c/d.
    raw.append((47.95, 48.05))
    raw.append((49.95, 50.05))
    return _merge_intervals(raw)


def _build_longp_alias_intervals() -> tuple[np.ndarray, np.ndarray]:
    """Pre-build exact closed intervals for Trap #14 long-period (1-30 d) alias masking."""
    raw: list[tuple[float, float]] = []
    for q in range(1, 31):
        val = 1.0 / q
        tol = 0.025 if q == 1 else (0.005 if q <= 5 else (0.003 if q <= 10 else 0.002))
        raw.append((val - tol, val + tol))
        raw.append((val * SIDEREAL_FREQ_INV_DAY - tol, val * SIDEREAL_FREQ_INV_DAY + tol))
    for q in range(2, 6):
        for p_num in range(2, q):
            val = p_num / q
            if 1.0 / 31.0 <= val <= 1.02:
                raw.append((val - 0.003, val + 0.003))
                raw.append((val * SIDEREAL_FREQ_INV_DAY - 0.003, val * SIDEREAL_FREQ_INV_DAY + 0.003))
    lunar_f = 1.0 / SYNODIC_MONTH_D
    for k in (1, 2, 3, 4):
        raw.append((k * lunar_f - 0.0025, k * lunar_f + 0.0025))
        raw.append((1.0 - k * lunar_f - 0.0055, 1.0 - k * lunar_f + 0.0055))
        raw.append((SIDEREAL_FREQ_INV_DAY - k * lunar_f - 0.0055, SIDEREAL_FREQ_INV_DAY - k * lunar_f + 0.0055))
        if k <= 2:
            raw.append((0.5 - k * lunar_f - 0.0035, 0.5 - k * lunar_f + 0.0035))
            raw.append((0.5 * SIDEREAL_FREQ_INV_DAY - k * lunar_f - 0.0035, 0.5 * SIDEREAL_FREQ_INV_DAY - k * lunar_f + 0.0035))
    return _merge_intervals(raw)


_SUBDAY_LO, _SUBDAY_HI = _build_subday_alias_intervals()
_LONGP_F_LO, _LONGP_F_HI = _build_longp_alias_intervals()


def _in_merged_intervals(f_arr: np.ndarray, lo_arr: np.ndarray, hi_arr: np.ndarray) -> np.ndarray:
    """Test membership of ``f_arr`` inside sorted disjoint closed intervals ``[lo_arr, hi_arr]``."""
    arr = np.atleast_1d(np.asarray(f_arr, dtype=np.float64))
    bad = ~np.isfinite(arr) | (arr <= 0.0)
    if len(hi_arr) == 0:
        return bad.reshape(f_arr.shape) if np.ndim(f_arr) > 0 else bad[0]
    m = (~bad) & (arr >= lo_arr[0]) & (arr <= hi_arr[-1])
    if np.any(m):
        f_sub = arr[m]
        idx = np.searchsorted(hi_arr, f_sub, side="left")
        in_rng = idx < len(hi_arr)
        bad_sub = np.zeros(len(f_sub), dtype=bool)
        if np.any(in_rng):
            bad_sub[in_rng] = f_sub[in_rng] >= lo_arr[idx[in_rng]]
        bad[m] = bad_sub
    return bad.reshape(f_arr.shape) if np.ndim(f_arr) > 0 else bad[0]


def _is_diurnal_integer_alias(freqs_cd: Any) -> Any:
    """Mask only 0.5 c/d and integer solar/sidereal harmonics ``k = 1..48`` (no lunar sidebands)."""
    was_scalar = np.ndim(freqs_cd) == 0
    f = np.atleast_1d(np.asarray(freqs_cd, dtype=np.float64))
    bad = ~np.isfinite(f) | (f <= 0.0)
    bad |= (np.abs(f - 0.5) <= 0.015) | (np.abs(f - 0.5 * SIDEREAL_FREQ_INV_DAY) <= 0.015)
    for k in range(1, 49):
        tol = 0.025 if k <= 4 else 0.010
        bad |= (np.abs(f - float(k)) <= tol) | (np.abs(f - k * SIDEREAL_FREQ_INV_DAY) <= tol)
    return bool(bad[0]) if was_scalar else bad


def _build_core_alias_intervals() -> tuple[np.ndarray, np.ndarray]:
    """Core diurnal, ``q in (2, 3)`` rational, and lunar-beat mask avoiding ``q = 4..6`` over-masking."""
    raw: list[tuple[float, float]] = []
    raw.append((0.5 - 0.015, 0.5 + 0.015))
    raw.append((0.5 * SIDEREAL_FREQ_INV_DAY - 0.015, 0.5 * SIDEREAL_FREQ_INV_DAY + 0.015))
    for k in range(1, 49):
        tol = 0.025 if k <= 4 else 0.0035
        raw.append((float(k) - tol, float(k) + tol))
        raw.append((k * SIDEREAL_FREQ_INV_DAY - tol, k * SIDEREAL_FREQ_INV_DAY + tol))
    for q in range(2, 31):
        val = 1.0 / q
        tol = 0.005 if q <= 5 else (0.003 if q <= 10 else 0.002)
        raw.append((val - tol, val + tol))
        raw.append((val * SIDEREAL_FREQ_INV_DAY - tol, val * SIDEREAL_FREQ_INV_DAY + tol))
    for q in (2, 3):
        for p_num in range(1, 6 * q + 1):
            if math.gcd(p_num, q) != 1:
                continue
            val = p_num / q
            if 0.04 <= val <= 48.0:
                raw.append((val - 0.004, val + 0.004))
                raw.append((val * SIDEREAL_FREQ_INV_DAY - 0.004, val * SIDEREAL_FREQ_INV_DAY + 0.004))
    lunar_f = 1.0 / SYNODIC_MONTH_D
    for m in (1, 2, 3, 4):
        raw.append((m * lunar_f - 0.003, m * lunar_f + 0.003))
        tm = 0.0065 if m <= 2 else 0.0055
        for base in (1.0, SIDEREAL_FREQ_INV_DAY):
            raw.append((base - m * lunar_f - tm, base - m * lunar_f + tm))
            raw.append((base + m * lunar_f - tm, base + m * lunar_f + tm))
    for m in (1, 2):
        for k in range(2, 5):
            for base in (float(k), k * SIDEREAL_FREQ_INV_DAY):
                raw.append((base - m * lunar_f - 0.0055, base - m * lunar_f + 0.0055))
                raw.append((base + m * lunar_f - 0.0055, base + m * lunar_f + 0.0055))
    raw.append((47.95, 48.05))
    raw.append((49.95, 50.05))
    return _merge_intervals(raw)


_CORE_ALIAS_LO, _CORE_ALIAS_HI = _build_core_alias_intervals()


def is_core_diurnal_or_lunar_alias(freqs_cd: Any) -> Any:
    """Core diurnal/lunar alias mask omitting ``q = 4, 5, 6`` rationals so real periods survive."""
    was_scalar = np.ndim(freqs_cd) == 0
    f = np.asarray(freqs_cd, dtype=np.float64)
    bad = _in_merged_intervals(f, _CORE_ALIAS_LO, _CORE_ALIAS_HI)
    return bool(bad) if was_scalar else bad


def resolve_orbital_diurnal_alias(
    t: np.ndarray,
    y: np.ndarray,
    dy_hom: np.ndarray,
    p_ls_d: float,
    *,
    max_k_beat: int = 3,
) -> tuple[float, float, float]:
    """Compare ``f0 = 1/p_ls_d`` against ``+/- 1..max_k_beat * (f_sid, 1.0)`` diurnal beats."""
    nan3 = (float("nan"), float("nan"), float("nan"))
    if len(t) < 25 or not math.isfinite(p_ls_d) or p_ls_d <= 0.0:
        return nan3
    f0 = 1.0 / float(p_ls_d)
    ls = LombScargle(t, y, dy_hom, nterms=1)
    fg0 = np.linspace(max(0.0667, f0 - 0.002), min(720.0, f0 + 0.002), 41)
    pw0 = ls.power(fg0)
    im0 = int(np.argmax(pw0))
    best_f = float(fg0[im0])
    best_pw = float(pw0[im0])
    _, _, _, _, r2_0, _ = fit_two_harmonic_orbit(t, y, dy_hom, 1.0 / best_f)
    best_r2 = float(r2_0) if math.isfinite(r2_0) else 0.0

    cands: list[float] = []
    for k in range(1, int(max_k_beat) + 1):
        for base in (SIDEREAL_FREQ_INV_DAY, 1.0):
            for fc in (f0 + k * base, f0 - k * base, k * base - f0):
                if 0.0667 <= fc <= 48.0:
                    cands.append(float(fc))
    for fc in cands:
        fg = np.linspace(max(0.0667, fc - 0.003), min(48.0, fc + 0.003), 61)
        fg = fg[~is_core_diurnal_or_lunar_alias(fg)]
        if len(fg) == 0:
            continue
        pw = ls.power(fg)
        im = int(np.argmax(pw))
        pw_try = float(pw[im])
        f_try = float(fg[im])
        if pw_try >= best_pw * 1.025:
            _, _, _, _, r2_c, _ = fit_two_harmonic_orbit(t, y, dy_hom, 1.0 / f_try)
            r2_try = float(r2_c) if math.isfinite(r2_c) else 0.0
            if (r2_try >= best_r2 + 0.008) or (pw_try >= best_pw * 1.10 and r2_try >= best_r2 - 0.005):
                best_pw = pw_try
                best_f = f_try
                best_r2 = r2_try
    best_amp = _fit_sinusoid_amp(t, y, dy_hom, best_f)
    return float(1.0 / best_f), float(best_pw), float(best_amp)


def test_double_period_ellipsoidal_or_eb(
    t: np.ndarray,
    y: np.ndarray,
    dy_hom: np.ndarray,
    p_ls_d: float,
    *,
    min_a2_over_a1: float = 0.70,
    max_p_ls_d: float = 3.0,
) -> tuple[bool, float, tuple[float, float, float, float, float, float]]:
    """Test genuine odd/even asymmetry at ``2 * p_ls_d`` (zero blind ``roche_2x`` doubling)."""
    h1 = fit_two_harmonic_orbit(t, y, dy_hom, p_ls_d)
    if not (math.isfinite(p_ls_d) and 0.0 < p_ls_d <= float(max_p_ls_d)):
        return False, float(p_ls_d), h1
    h2 = fit_two_harmonic_orbit(t, y, dy_hom, 2.0 * float(p_ls_d))
    r2_1 = h1[4] if math.isfinite(h1[4]) else 0.0
    r2_2 = h2[4] if math.isfinite(h2[4]) else 0.0
    if (
        math.isfinite(h2[0]) and math.isfinite(h2[1]) and math.isfinite(h2[2])
        and h2[0] >= 0.003 and h2[2] >= 3.8
        and h2[1] >= float(min_a2_over_a1) * h2[0]
        and r2_2 >= r2_1 + 0.003
    ):
        return True, float(2.0 * p_ls_d), h2
    return False, float(p_ls_d), h1


def test_double_bls_odd_even_asymmetry(
    t: np.ndarray,
    y_clip: np.ndarray,
    is_g: np.ndarray,
    is_r: np.ndarray,
    sigma_hom: float,
    period_d: float,
    t0_mjd: float,
    dur_d: float,
) -> tuple[bool, tuple[float, float, float, float, int, int, int, int, int, float]]:
    """Promote ``sub_bls`` from ``P`` to ``2P`` when odd vs. even eclipse depths differ by >=3.8 sigma."""
    dep0, nin0, nig0, nir0, nng0, nfl0, sl0 = _eval_bls_candidate(
        t, y_clip, is_g, is_r, sigma_hom, period_d, t0_mjd, dur_d, flat_floor_abs=0.08
    )
    orig = (float(period_d), float(t0_mjd), float(dur_d), float(dep0), int(nin0), int(nig0), int(nir0), int(nng0), int(nfl0), float(sl0))
    if not (math.isfinite(period_d) and 0.01 <= period_d <= 1.5 and math.isfinite(t0_mjd) and math.isfinite(dur_d)):
        return False, orig
    p2 = 2.0 * float(period_d)
    ph2 = ((t - float(t0_mjd) + 0.5 * p2) % p2) / p2 - 0.5
    half_q = max(0.35 * (float(dur_d) / p2), 0.004)
    m_even = np.abs(ph2) <= half_q
    m_odd = np.abs(np.abs(ph2) - 0.5) <= half_q
    n_e, n_o = int(np.sum(m_even)), int(np.sum(m_odd))
    if n_e < 3 or n_o < 3:
        return False, orig
    if len(np.unique(np.floor(t[m_even]).astype(np.int64))) < 2 or len(np.unique(np.floor(t[m_odd]).astype(np.int64))) < 2:
        return False, orig
    med_e = float(np.median(y_clip[m_even]))
    med_o = float(np.median(y_clip[m_odd]))
    sig = max(float(sigma_hom), 0.015)
    err_diff = sig * math.sqrt(1.0 / n_e + 1.0 / n_o)
    if abs(med_e - med_o) >= max(0.08, 3.8 * err_diff) and max(med_e, med_o) >= 0.15:
        t0_new = float(t0_mjd) if med_e >= med_o else float(t0_mjd) + float(period_d)
        dep2, nin2, nig2, nir2, nng2, nfl2, sl2 = _eval_bls_candidate(
            t, y_clip, is_g, is_r, sigma_hom, p2, t0_new, float(dur_d), flat_floor_abs=0.08
        )
        if nfl2 == 0 and nng2 >= 3:
            return True, (float(p2), float(t0_new), float(dur_d), float(dep2), int(nin2), int(nig2), int(nir2), int(nng2), int(nfl2), float(sl2))
    return False, orig


def is_orbital_alias(freqs_cd: Any) -> Any:
    """Mask diurnal, rational, and Trap #14 + #15 ``k +/- m/P_syn`` lunar-beat aliases."""
    was_scalar = np.ndim(freqs_cd) == 0
    f = np.asarray(freqs_cd, dtype=np.float64)
    bad = _in_merged_intervals(f, _SUBDAY_LO, _SUBDAY_HI)
    return bool(bad) if was_scalar else bad


def is_subday_or_orbital_alias(freqs_cd: Any) -> Any:
    """Alias for ``is_orbital_alias`` kept for API parity with Color #18."""
    return is_orbital_alias(freqs_cd)


def is_high_freq_diurnal_harmonic(freqs_cd: Any, tol: float = 0.035) -> Any:
    """Mask solar and sidereal integer harmonics in ``[48, 720] c/d`` pulsation band."""
    was_scalar = np.ndim(freqs_cd) == 0
    f = np.asarray(freqs_cd, dtype=np.float64)
    bad = ~np.isfinite(f) | (f <= 0.0)
    sol_res = np.abs(f - np.round(f))
    sid_f = f / SIDEREAL_FREQ_INV_DAY
    sid_res = np.abs(sid_f - np.round(sid_f)) * SIDEREAL_FREQ_INV_DAY
    bad |= (f >= 47.9) & (f <= 720.5) & ((sol_res <= tol) | (sid_res <= tol))
    return bool(bad) if was_scalar else bad


def is_extended_long_period_alias(periods_d: Any) -> Any:
    """Mask Trap #14 fortnightly lunar beat (``1.0726 d``), subharmonics, and rationals in ``1-30 d``."""
    was_scalar = np.ndim(periods_d) == 0
    p = np.asarray(periods_d, dtype=np.float64)
    f = np.where(np.isfinite(p) & (p > 0.0), 1.0 / np.where(p > 0.0, p, 1.0), np.nan)
    bad = _in_merged_intervals(f, _LONGP_F_LO, _LONGP_F_HI)
    return bool(bad) if was_scalar else bad


@lru_cache(maxsize=4)
def _get_sub_bls_grids(n2a: int, n2b: int, n2c: int) -> tuple[tuple[np.ndarray, np.ndarray, float], ...]:
    """Cache static alias-filtered sub-day BLS period grids once per worker process."""
    raw = (
        (np.geomspace(5.0 / 1440.0, 0.025, int(n2a)), np.array([0.0008, 0.0015, 0.0026]), 0.015),
        (np.geomspace(0.025, 0.125, int(n2b)), np.array([0.0015, 0.0030, 0.0055, 0.0100]), 0.008),
        (np.geomspace(0.125, 1.025, int(n2c)), np.array([0.0040, 0.0080, 0.0160, 0.0300]), 0.005),
    )
    return tuple((pa[~is_orbital_alias(1.0 / pa)], da, mdf) for pa, da, mdf in raw)


@lru_cache(maxsize=4)
def _get_long_bls_grids(
    n_long: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Cache static alias-filtered coarse and split two-tier ``BLS_WIDE`` grids once per worker."""
    n_c = max(1000, min(12_000, int(n_long)))
    p_coarse = np.geomspace(1.025, 15.0, n_c)
    p_coarse_ok = p_coarse[~is_extended_long_period_alias(p_coarse)]
    durs_coarse = np.array([0.025, 0.060], dtype=np.float64)

    n_la = max(500, int(round(0.53 * int(n_long))))
    p_la = np.geomspace(1.025, 4.5, n_la)
    p_la_ok = p_la[~is_extended_long_period_alias(p_la)]
    durs_la = np.array([0.015, 0.030, 0.055, 0.095], dtype=np.float64)

    n_lb = max(500, int(round(0.47 * int(n_long))))
    p_lb = np.geomspace(4.5, 15.0, n_lb)
    p_lb_ok = p_lb[~is_extended_long_period_alias(p_lb)]
    durs_lb = np.array([0.025, 0.050, 0.095], dtype=np.float64)
    return p_coarse_ok, durs_coarse, p_la_ok, durs_la, p_lb_ok, durs_lb


def periods_agree_with_alias(p1: float, p2: float, tol: float = 0.025) -> bool:
    """Return True when two periods agree directly, by 2x, or via 1/2-d sidereal beats."""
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
    """Fit ``c0 + a1 cos(phi) + b1 sin(phi) + a2 cos(2 phi) + b2 sin(2 phi)`` at ``p_orb_d``."""
    nan6 = (float("nan"),) * 6
    if len(t) < 12 or not math.isfinite(p_orb_d) or p_orb_d <= 0.0:
        return nan6
    t_arr = np.asarray(t, dtype=np.float64)
    y_arr = np.asarray(y, dtype=np.float64)
    e_arr = np.maximum(np.asarray(dy, dtype=np.float64), 1e-4)
    t_mid = float(np.median(t_arr))
    phi = 2.0 * np.pi * (t_arr - t_mid) / float(p_orb_d)
    X = np.column_stack([np.ones_like(phi), np.cos(phi), np.sin(phi), np.cos(2.0 * phi), np.sin(2.0 * phi)])
    w = 1.0 / (e_arr * e_arr)
    Xw = X * w[:, None]
    try:
        beta = np.linalg.solve(Xw.T @ X, Xw.T @ y_arr)
        cov = np.linalg.inv(Xw.T @ X)
    except np.linalg.LinAlgError:
        return nan6
    y_hat = X @ beta
    y_bar = float(np.sum(w * y_arr) / np.sum(w))
    ss_res = float(np.sum(w * (y_arr - y_hat) ** 2))
    ss_tot = float(np.sum(w * (y_arr - y_bar) ** 2))
    cov_s = cov * max(1.0, ss_res / max(1, len(y_arr) - 5))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0.0 else 0.0
    a1, b1, a2, b2 = float(beta[1]), float(beta[2]), float(beta[3]), float(beta[4])
    amp1, amp2 = math.hypot(a1, b1), math.hypot(a2, b2)

    def _snr(a: float, b: float, ia: int, ib: int) -> float:
        amp = math.hypot(a, b)
        if amp <= 1e-12:
            return 0.0
        g = np.array([a / amp, b / amp], dtype=np.float64)
        var = float(g @ cov_s[np.ix_([ia, ib], [ia, ib])] @ g)
        return float(amp / math.sqrt(var)) if (math.isfinite(var) and var > 0.0) else 0.0

    ph_grid = np.linspace(0.0, 1.0, 500, endpoint=False)
    ang = 2.0 * np.pi * ph_grid
    mod = beta[0] + a1 * np.cos(ang) + b1 * np.sin(ang) + a2 * np.cos(2.0 * ang) + b2 * np.sin(2.0 * ang)
    t0_min_mjd = t_mid + float(ph_grid[int(np.argmax(mod))]) * float(p_orb_d)
    return float(amp1), float(amp2), _snr(a1, b1, 1, 2), _snr(a2, b2, 3, 4), float(r2), float(t0_min_mjd)


def _fit_sinusoid_amp(t: np.ndarray, y: np.ndarray, dy: np.ndarray, freq_cd: float) -> float:
    """Fit ``c0 + A cos(2 pi f t) + B sin(2 pi f t)`` and return semi-amplitude."""
    if len(t) < 6 or not math.isfinite(freq_cd) or freq_cd <= 0.0:
        return float("nan")
    w = 2.0 * np.pi * freq_cd
    X = np.column_stack([np.ones_like(t), np.cos(w * t), np.sin(w * t)])
    sw = 1.0 / np.maximum(dy, 1e-4)
    try:
        beta = np.linalg.lstsq(X * sw[:, None], y * sw, rcond=None)[0]
    except np.linalg.LinAlgError:
        return float("nan")
    return float(math.hypot(float(beta[1]), float(beta[2])))


def _dual_band_snr_at_freq(
    t: np.ndarray,
    y: np.ndarray,
    dy_hom: np.ndarray,
    is_g: np.ndarray,
    is_r: np.ndarray,
    freq_cd: float,
) -> float:
    """Return minimum single-band amplitude SNR across ``zg`` and ``zr`` at ``freq_cd``."""
    snrs: list[float] = []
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
    max_n_fft: int = 1 << 20,
) -> tuple[float, float, float]:
    """Pre-screen ``[f_min, f_max]`` via ``scipy.fft.rfft`` and refine top peaks with exact LS."""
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
    spec = np.abs(scipy_rfft(grid)) ** 2
    freqs_r = scipy_rfftfreq(n_fft, d=eff_dt)

    inband = (freqs_r >= f_min) & (freqs_r <= f_max)
    if mask_aliases:
        inband &= ~alias_fn(freqs_r)
    if not np.any(inband):
        return float("nan"), float("nan"), float("nan")

    cand_idx = np.flatnonzero(inband)
    s_sub = spec[cand_idx]
    k_scan = min(len(s_sub), max(n_peaks * 25, 500))
    if k_scan < len(s_sub):
        part = np.argpartition(s_sub, -k_scan)[-k_scan:]
        order = part[np.argsort(s_sub[part])[::-1]]
    else:
        order = np.argsort(s_sub)[::-1]
    chosen: list[float] = []
    min_df = max(1.5 / baseline, 0.002)
    for k in order:
        fv = float(freqs_r[cand_idx[k]])
        if all(abs(fv - prev) > min_df for prev in chosen):
            chosen.append(fv)
            if len(chosen) >= n_peaks:
                break
    if len(chosen) < n_peaks and k_scan < len(s_sub):
        chosen = []
        for k in np.argsort(s_sub)[::-1]:
            fv = float(freqs_r[cand_idx[k]])
            if all(abs(fv - prev) > min_df for prev in chosen):
                chosen.append(fv)
                if len(chosen) >= n_peaks:
                    break

    ls = LombScargle(t, y, dy_hom, nterms=1)
    best_f, best_p = float("nan"), -1.0
    half_w = max(2.0 / baseline, 0.0008)
    fg_list: list[np.ndarray] = []
    for fv in chosen:
        fg = np.linspace(max(f_min, fv - half_w), min(f_max, fv + half_w), 41)
        if mask_aliases:
            fg = fg[~alias_fn(fg)]
        if len(fg) > 0:
            fg_list.append(fg)
    if fg_list:
        f_all = np.concatenate(fg_list)
        pw_all = ls.power(f_all)
        im = int(np.argmax(pw_all))
        best_p = float(pw_all[im])
        best_f = float(f_all[im])

    if not (math.isfinite(best_f) and best_p >= 0.0):
        return float("nan"), float("nan"), float("nan")
    try:
        fap = float(ls.false_alarm_probability(best_p, minimum_frequency=f_min, maximum_frequency=f_max))
        log10_fap = float(math.log10(max(fap, 1e-300))) if math.isfinite(fap) else 0.0
    except Exception:
        log10_fap = 0.0
    return best_f, best_p, log10_fap


def _lono_ls_log10_fap(
    t: np.ndarray,
    y: np.ndarray,
    sigma_hom: float,
    f0: float,
    f_min: float,
    f_max: float,
) -> float:
    """Leave-one-night-out Baluev ``log10(FAP)`` dropping the single densest ZTF night."""
    nights = np.floor(t).astype(np.int64)
    u_n, cnt_n = np.unique(nights, return_counts=True)
    if len(u_n) < 2:
        return 0.0
    keep = nights != int(u_n[int(np.argmax(cnt_n))])
    if int(np.sum(keep)) < 25 or float(np.std(y[keep])) <= 0.0:
        return 0.0
    fg = np.linspace(max(f_min, f0 - 0.002), min(f_max, f0 + 0.002), 41)
    ls = LombScargle(t[keep], y[keep], np.full(int(np.sum(keep)), sigma_hom, dtype=np.float64), nterms=1)
    pw = float(np.max(ls.power(fg)))
    try:
        fap = float(ls.false_alarm_probability(pw, minimum_frequency=f_min, maximum_frequency=f_max))
        return float(math.log10(max(fap, 1e-300))) if math.isfinite(fap) else 0.0
    except Exception:
        return 0.0


def _select_best_inband_beat(
    t: np.ndarray,
    y: np.ndarray,
    sigma_hom: float,
    f0: float,
    f_min: float,
    f_max: float,
    alias_fn: Any,
) -> tuple[float, float]:
    """Compare ``f0`` with in-band ``+/- 1,2 * (1 or f_sid)`` aliases and pick strongest peak."""
    ls = LombScargle(t, y, np.full(len(t), sigma_hom, dtype=np.float64), nterms=1)
    best_f = float(f0)
    best_p = float(np.max(ls.power(np.linspace(max(f_min, f0 - 0.002), min(f_max, f0 + 0.002), 41))))
    for k in (1, 2):
        for b in (1.0, SIDEREAL_FREQ_INV_DAY):
            for fc in (f0 + k * b, abs(f0 - k * b), k * b - f0):
                if not (f_min <= fc <= f_max) or bool(alias_fn(fc)):
                    continue
                fg = np.linspace(max(f_min, fc - 0.002), min(f_max, fc + 0.002), 41)
                pw = ls.power(fg)
                im = int(np.argmax(pw))
                if float(pw[im]) > 1.02 * best_p:
                    best_p = float(pw[im])
                    best_f = float(fg[im])
    return best_f, best_p


def _check_outofband_diurnal_beat(
    t: np.ndarray,
    y: np.ndarray,
    sigma_hom: float,
    f0: float,
    f_min: float,
    f_max: float,
) -> tuple[bool, float]:
    """Check if an out-of-band signal beats strongly into ``[f_min, f_max]`` (never tests ``2*f0``)."""
    if len(t) < 25 or not math.isfinite(f0) or f0 <= 0.0 or float(np.std(y)) <= 0.0:
        return False, float("nan")
    ls = LombScargle(t, y, np.full(len(t), sigma_hom, dtype=np.float64), nterms=1)
    p0 = float(np.max(ls.power(np.linspace(max(f_min, f0 - 0.002), min(f_max, f0 + 0.002), 41))))
    cand: list[float] = [0.5 * f0]
    for k in range(1, 16):
        for b in (SIDEREAL_FREQ_INV_DAY, 1.0):
            cand.append(k * b + f0)
            if k * b - f0 > 0.01:
                cand.append(k * b - f0)
            if f0 - k * b > 0.01:
                cand.append(f0 - k * b)
    best_p, best_f = 1.06 * p0, float("nan")
    for fc in cand:
        if fc <= 0.01 or fc > 750.0 or (f_min <= fc <= f_max):
            continue
        if any(abs(fc - j) <= 0.025 or abs(fc - j * SIDEREAL_FREQ_INV_DAY) <= 0.025 for j in range(1, 17)):
            continue
        fg = np.linspace(max(0.01, fc - 0.002), fc + 0.002, 31)
        pw = ls.power(fg)
        im = int(np.argmax(pw))
        if float(pw[im]) > best_p:
            best_p = float(pw[im])
            best_f = float(fg[im])
    if math.isfinite(best_f) and best_f > 0.0:
        return True, float(1.0 / best_f)
    return False, float("nan")


def _extract_rfft_subday_candidates(
    t: np.ndarray,
    y: np.ndarray,
    sigma_hom: float,
    f_min: float = 1.0,
    f_max: float = 288.0,
) -> tuple[list[float], float]:
    """1-minute homoscedastic dip-rectified harmonic-summed RFFT pre-screen."""
    dt_bin = 1.0 / 1440.0
    baseline = float(t[-1] - t[0])
    if baseline <= 0.0:
        return [], 0.0
    n_bins = int(np.ceil(baseline / dt_bin)) + 1
    n_fft = min(1 << 22, 1 << int(np.ceil(np.log2(max(n_bins * 2, 2048)))))
    if n_bins * 2 > n_fft:
        dt_bin = baseline / max(1, (n_fft // 2 - 2))

    sigma = max(float(sigma_hom), 0.015)
    z_dip = np.clip(y / sigma, -2.5, 15.0)
    val_dip = np.where(z_dip > 1.5, z_dip, 0.0)
    val_dip = val_dip - float(np.mean(val_dip))
    val_raw = z_dip - float(np.mean(z_dip))

    idx = np.clip(np.round((t - t[0]) / dt_bin).astype(np.int64), 0, n_fft - 1)
    freqs = scipy_rfftfreq(n_fft, d=dt_bin)
    df_f = float(freqs[1] - freqs[0])
    i_min = max(1, int(np.ceil(f_min / df_f)))
    i_max = min(len(freqs) - 1, int(np.floor(f_max / df_f)))
    if i_max <= i_min + 20:
        return [], df_f

    alias_full = np.zeros(i_max - i_min, dtype=bool)
    for lo, hi in zip(_SUBDAY_LO, _SUBDAY_HI):
        lo_i = max(i_min, int(math.ceil(float(lo) / df_f)))
        hi_i = min(i_max - 1, int(math.floor(float(hi) / df_f)))
        if lo_i <= hi_i:
            alias_full[lo_i - i_min : hi_i - i_min + 1] = True

    cand_freqs: list[float] = []
    for vec, h_list in ((val_dip, (1, 2, 4, 8, 16)), (val_raw, (1, 2, 4))):
        grid = np.zeros(n_fft, dtype=np.float32)
        np.add.at(grid, idx, vec.astype(np.float32))
        pwr = np.abs(scipy_rfft(grid)) ** 2
        for h_ord in h_list:
            i_hi = min(i_max, (len(pwr) - 1) // h_ord)
            if i_hi <= i_min + 10:
                continue
            base_idx = np.arange(i_min, i_hi, dtype=np.int64)
            hsum = np.zeros(i_hi - i_min, dtype=np.float32)
            for k in range(1, h_ord + 1):
                hsum += pwr[base_idx * k]
            f_h = freqs[i_min:i_hi]
            hsum[alias_full[: (i_hi - i_min)]] = 0.0
            k_top = min(30, len(hsum))
            top_i = np.argpartition(hsum, -k_top)[-k_top:]
            top_i = top_i[np.argsort(hsum[top_i])[::-1]]
            picked: list[float] = []
            for ti in top_i:
                fv = float(f_h[ti])
                if all(abs(fv - pv) > 0.004 for pv in picked):
                    picked.append(fv)
                    cand_freqs.append(fv)
                if len(picked) >= 5:
                    break
    return cand_freqs, df_f


def _build_dip_pair_periods(
    t: np.ndarray,
    y: np.ndarray,
    dip_mask: np.ndarray,
    *,
    p_min: float,
    p_max: float,
    max_nights: int = 15,
    max_periods: int = 60_000,
) -> np.ndarray:
    """Enumerate exact rational sub-harmonics ``dt / k`` (top-amplitude + short-``dt`` neighbor pairs)."""
    idx = np.flatnonzero(dip_mask)
    if len(idx) < 2:
        return np.empty(0, dtype=np.float64)
    nights = np.floor(t[idx]).astype(np.int64)
    reps: list[tuple[float, float]] = []
    for n_val in np.unique(nights):
        sub = idx[nights == n_val]
        pick = sub[int(np.argmax(y[sub]))]
        reps.append((float(y[pick]), float(t[pick])))
    if len(reps) < 2:
        return np.empty(0, dtype=np.float64)

    dts: list[float] = []
    reps_amp = sorted(reps, key=lambda x: x[0], reverse=True)
    times = np.sort(np.array([r[1] for r in reps_amp[:max_nights]], dtype=np.float64))
    for i in range(len(times)):
        for j in range(i + 1, len(times)):
            dt = float(times[j] - times[i])
            if dt >= p_min:
                dts.append(dt)
    times_all = np.sort(np.array([r[1] for r in reps], dtype=np.float64))
    for i in range(len(times_all)):
        for j in range(i + 1, min(i + 5, len(times_all))):
            dt = float(times_all[j] - times_all[i])
            if p_min <= dt <= 90.0:
                dts.append(dt)
    if not dts:
        return np.empty(0, dtype=np.float64)

    out: list[np.ndarray] = []
    for dt in dts:
        k_lo = max(1, int(math.ceil(dt / p_max)))
        k_hi = min(1200, int(math.floor(dt / p_min)))
        if k_lo <= k_hi:
            ks = np.arange(k_lo, k_hi + 1, dtype=np.float64)
            out.append(dt / ks)
    if not out:
        return np.empty(0, dtype=np.float64)
    arr = np.sort(np.concatenate(out))
    keep = np.empty(len(arr), dtype=bool)
    keep[0] = True
    keep[1:] = (arr[1:] - arr[:-1]) > 1e-6 * np.maximum(arr[:-1], 0.01)
    arr = arr[keep]
    if len(arr) > max_periods:
        arr = arr[np.linspace(0, len(arr) - 1, max_periods, dtype=np.int64)]
    return arr


def audit_dip5_dither_consistency(
    t: np.ndarray,
    y: np.ndarray,
    dy: np.ndarray,
) -> tuple[int, int]:
    """Count 4-min dither-dropout contradictions and 30-min multi-exposure confirmations on 5-sigma dips."""
    t_a = np.asarray(t, dtype=np.float64)
    y_a = np.asarray(y, dtype=np.float64)
    e_a = np.maximum(np.asarray(dy, dtype=np.float64), 1e-4)
    ok = np.isfinite(t_a) & np.isfinite(y_a) & np.isfinite(e_a)
    if int(np.sum(ok)) < 2:
        return 0, 0
    t_a, y_a, e_a = t_a[ok], y_a[ok], e_a[ok]
    d5 = np.flatnonzero((y_a >= 0.30) & (y_a / e_a >= 5.0))
    contra_4m = 0
    confirm_30m = 0
    for i in d5:
        dt = np.abs(t_a - t_a[i])
        if np.any((dt > 1e-6) & (dt <= 4.0 / 1440.0) & (y_a < max(0.10, 0.25 * float(y_a[i])))):
            contra_4m += 1
        if np.any((dt > 1e-6) & (dt <= 30.0 / 1440.0) & (y_a >= 0.20) & (y_a / e_a >= 3.5)):
            confirm_30m += 1
    return int(contra_4m), int(confirm_30m)


def _eval_bls_candidate(
    t: np.ndarray,
    y_faint_pos: np.ndarray,
    is_g: np.ndarray,
    is_r: np.ndarray,
    sigma_hom: float,
    period_d: float,
    t0_mjd: float,
    dur_d: float,
    *,
    flat_floor_abs: float = 0.08,
) -> tuple[float, int, int, int, int, int, float]:
    """Compute depth, in-transit counts, flat-core contradiction count, and LONO SNR."""
    ph = ((t - t0_mjd + 0.5 * period_d) % period_d) - 0.5 * period_d
    in_tr = np.abs(ph) <= 0.5 * dur_d
    n_in = int(np.sum(in_tr))
    if n_in < 3:
        return 0.0, n_in, 0, 0, 0, 0, 0.0
    n_ig = int(np.sum(in_tr & is_g))
    n_ir = int(np.sum(in_tr & is_r))
    nights = np.floor(t[in_tr]).astype(np.int64)
    u_ng, c_ng = np.unique(nights, return_counts=True)
    n_ng = int(len(u_ng))

    in_vals = y_faint_pos[in_tr]
    out_vals = y_faint_pos[~in_tr]
    med_out = float(np.median(out_vals)) if len(out_vals) > 0 else 0.0
    depth = float(np.mean(in_vals) - med_out)
    core = np.abs(ph) <= 0.30 * dur_d
    n_flat = int(np.sum(core & ((y_faint_pos - med_out) < max(flat_floor_abs, 0.25 * max(depth, 0.0)))))

    if n_ng < 2 or depth <= 0.0:
        return depth, n_in, n_ig, n_ir, n_ng, n_flat, 0.0
    drop_n = int(u_ng[int(np.argmax(c_ng))])
    in_keep = in_tr & (np.floor(t).astype(np.int64) != drop_n)
    n_k = int(np.sum(in_keep))
    if n_k < 2:
        return depth, n_in, n_ig, n_ir, n_ng, n_flat, 0.0
    dep_k = float(np.mean(y_faint_pos[in_keep]) - med_out)
    snr_lono = float(max(0.0, dep_k) * math.sqrt(n_k) / max(sigma_hom, 0.01))
    return depth, n_in, n_ig, n_ir, n_ng, n_flat, snr_lono


def _select_best_bls(
    t: np.ndarray,
    y_faint_pos: np.ndarray,
    is_g: np.ndarray,
    is_r: np.ndarray,
    sigma_hom: float,
    res: Any,
    *,
    min_df: float = 0.005,
    top_k: int = 5,
    flat_floor_abs: float = 0.08,
) -> tuple[float, float, float, float, int, int, int, int, int, float] | None:
    """Rank top distinct BLS peaks by zero-flat-core status, dual-band nights, and LONO SNR."""
    p_arr = np.asarray(res.period, dtype=np.float64)
    pow_arr = np.asarray(res.power, dtype=np.float64)
    t0_arr = np.asarray(res.transit_time, dtype=np.float64)
    dur_arr = np.asarray(res.duration, dtype=np.float64)
    ok = np.isfinite(pow_arr) & np.isfinite(p_arr) & (p_arr > 0.0)
    if not np.any(ok):
        return None
    idx_ok = np.flatnonzero(ok)
    pw_ok = pow_arr[idx_ok]
    k_scan = min(len(idx_ok), 600)
    if k_scan < len(idx_ok):
        part = np.argpartition(pw_ok, -k_scan)[-k_scan:]
        order = part[np.argsort(pw_ok[part])[::-1]]
    else:
        order = np.argsort(pw_ok)[::-1]
    picked: list[int] = []
    pf: list[float] = []
    for k in order:
        ii = int(idx_ok[k])
        fv = 1.0 / float(p_arr[ii])
        if all(abs(fv - fprev) > min_df for fprev in pf):
            picked.append(ii)
            pf.append(fv)
            if len(picked) >= top_k:
                break
    if len(picked) < top_k and k_scan < len(idx_ok):
        picked = []
        pf = []
        for k in np.argsort(pw_ok)[::-1]:
            ii = int(idx_ok[k])
            fv = 1.0 / float(p_arr[ii])
            if all(abs(fv - fprev) > min_df for fprev in pf):
                picked.append(ii)
                pf.append(fv)
                if len(picked) >= top_k:
                    break

    best_score = (-1, -1, -1.0)
    best_tup = None
    n_tot = max(len(t), 1)
    for ii in picked:
        per_v, t0_v, dur_v = float(p_arr[ii]), float(t0_arr[ii]), float(dur_arr[ii])
        if dur_v / max(per_v, 1e-6) > 0.25:
            continue
        dep, n_in, n_ig, n_ir, n_ng, n_flat, s_lono = _eval_bls_candidate(
            t, y_faint_pos, is_g, is_r, sigma_hom, per_v, t0_v, dur_v, flat_floor_abs=flat_floor_abs
        )
        ok_duty = (dur_v / max(per_v, 1e-6) <= 0.20) and (n_in / n_tot <= 0.25)
        score = (
            1 if (n_flat == 0 and ok_duty) else 0,
            1 if (n_in >= 5 and n_ig >= 1 and n_ir >= 1 and n_ng >= 3) else 0,
            float(s_lono),
        )
        if score > best_score:
            best_score = score
            best_tup = (per_v, t0_v, dur_v, dep, n_in, n_ig, n_ir, n_ng, n_flat, s_lono)
    return best_tup


def analyze_hotsd_cand_curve(
    df_ztf: pd.DataFrame | None,
    ra_g: float,
    dec_g: float,
    pmra: float = 0.0,
    pmdec: float = 0.0,
    *,
    max_sep_arcsec: float = 2.0,
    n_sub_2a: int = 45_000,
    n_sub_2b: int = 60_000,
    n_sub_2c: int = 40_000,
    n_long_bls: int = 90_000,
) -> dict[str, Any]:
    """Run all 4 unified engines (2.0 min - 30.0 d) on one unclipped ZTF DR light curve."""
    out: dict[str, Any] = {
        "n_ztf_tot": 0, "n_ztf_g": 0, "n_ztf_r": 0, "baseline_yr": float("nan"), "med_dy": float("nan"),
        "max_oid_offset_mag": float("nan"), "chi2_trim_comb": float("nan"), "chi2_trim_min_dual": float("nan"),
        "n_dip4_tot": 0, "n_dip4_nights": 0, "n_dip5_tot": 0, "n_dip5_g": 0, "n_dip5_r": 0, "n_dip5_nights": 0,
        "dip5_contra_4m": 0, "dip5_confirm_30m": 0,
        "max_dip_mag_1st": float("nan"), "max_dip_mag_3rd": float("nan"), "max_bright_mag_3rd": float("nan"),
        "low_freq_power": float("nan"),
        # Engine 1: Ultra-short sdBV p-modes / < 30 min ellipsoidal sdB+WD [48.05, 720.0] c/d
        "puls_period_d": float("nan"), "puls_period_s": float("nan"), "puls_amp_mag": float("nan"),
        "puls_power": float("nan"), "puls_log10_fap": float("nan"), "puls_lono_log10_fap": float("nan"),
        "puls_dual_snr_min": float("nan"), "puls_dual_agree": False,
        "puls_outofband_beat_wins": False, "puls_true_unaliased_period_d": float("nan"),
        # Engine 2: Orbital / ellipsoidal / reflection / rotator [0.0667, 48.00] c/d
        "orb_period_d": float("nan"), "orb_raw_ls_period_d": float("nan"), "orb_amp_mag": float("nan"),
        "orb_power": float("nan"), "orb_log10_fap": float("nan"), "orb_lono_log10_fap": float("nan"),
        "orb_dual_agree": False, "orb_outofband_beat_wins": False, "orb_true_unaliased_period_d": float("nan"),
        "is_ellipsoidal_2x": False, "harm_amp1": float("nan"), "harm_amp2": float("nan"),
        "harm_snr_a1": float("nan"), "harm_snr_a2": float("nan"), "harm_r2": float("nan"),
        "harm_t0_min_mjd": float("nan"),
        # Engine 3: Sub-day BLS (5.0 min - 1.025 d)
        "sub_bls_period_d": float("nan"), "sub_bls_t0_mjd": float("nan"), "sub_bls_dur_min": float("nan"),
        "sub_bls_depth_mag": float("nan"), "sub_bls_n_in": 0, "sub_bls_n_in_g": 0, "sub_bls_n_in_r": 0,
        "sub_bls_n_nights": 0, "sub_bls_n_flat_core": 0, "sub_bls_snr_lono": float("nan"),
        "sub_bls_near_dip4_frac": float("nan"), "sub_bls_had_flat_core": False,
        # Engine 4: Long-period BLS + Dip-Pair (1.025 - 30.0 d)
        "long_bls_engine": "", "long_bls_period_d": float("nan"), "long_bls_t0_mjd": float("nan"),
        "long_bls_dur_min": float("nan"), "long_bls_depth_mag": float("nan"),
        "long_bls_n_in": 0, "long_bls_n_in_g": 0, "long_bls_n_in_r": 0, "long_bls_n_nights": 0,
        "long_bls_n_flat_core": 0, "long_bls_snr_lono": float("nan"),
        "long_bls_near_dip4_frac": float("nan"), "long_bls_n_dip5_near": 0,
        "had_flat_core_contradiction": False, "had_longp_alias": False, "subday_beats_longp": False,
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
        np.isfinite(df["mjd"]) & np.isfinite(df["mag"]) & np.isfinite(df["magerr"])
        & (df["mag"] < 99.0) & (df["magerr"] > 0.0)
    ].copy()
    if df.empty:
        return out

    if {"ra", "dec"}.issubset(df.columns) and math.isfinite(ra_g) and math.isfinite(dec_g):
        ra_pts = pd.to_numeric(df["ra"], errors="coerce").to_numpy(dtype=np.float64)
        dec_pts = pd.to_numeric(df["dec"], errors="coerce").to_numpy(dtype=np.float64)
        ra_exp, dec_exp = propagate_ra_dec(
            float(ra_g), float(dec_g), float(pmra), float(pmdec),
            GAIA_DR3_EPOCH_MJD, df["mjd"].to_numpy(dtype=np.float64),
        )
        ok_pos = np.isfinite(ra_pts) & np.isfinite(dec_pts)
        sep = np.where(ok_pos, angular_sep_arcsec(ra_pts, dec_pts, ra_exp, dec_exp), 999.0)
        df = df[sep <= float(max_sep_arcsec)].copy()
        if df.empty:
            return out

    df["oid_key"] = df["oid"].astype(str).str.strip() if "oid" in df.columns else "0"
    grp_n = df.groupby(["filtercode", "oid_key"])["mag"].transform("size")
    df = df[grp_n >= 5].copy()
    if df.empty:
        return out

    max_oid_offset = 0.0
    for band in ("zg", "zr"):
        sb = df[df["filtercode"] == band]
        if not sb.empty:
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
    med_dy = float(np.median(dy))
    sigma_hom = max(med_dy, 0.012)

    dip4_mask = ((y >= 0.16) & (y / np.maximum(dy, 1e-4) >= 4.0)) | ((y >= 0.30) & (y / sigma_hom >= 4.5))
    dip5_mask = ((y >= 0.30) & (y / np.maximum(dy, 1e-4) >= 5.0)) | ((y >= 0.50) & (y / sigma_hom >= 5.5))
    nights_all = np.floor(t).astype(np.int64)
    contra_4m, confirm_30m = audit_dip5_dither_consistency(t, y, dy)

    c2t_comb = compute_trimmed_chi2_red(y, dy, n_trim=2)
    c2t_g = compute_trimmed_chi2_red(y[is_g], dy[is_g], n_trim=2) if n_g >= 15 else float("nan")
    c2t_r = compute_trimmed_chi2_red(y[is_r], dy[is_r], n_trim=2) if n_r >= 15 else float("nan")
    c2t_min_dual = float(min(c2t_g, c2t_r)) if (math.isfinite(c2t_g) and math.isfinite(c2t_r)) else float("nan")

    if n_tot >= 10:
        sy = np.sort(y)
        max_dip_1st, max_dip_3rd, max_br_3rd = float(sy[-1]), float(sy[-3]), float(-sy[2])
    else:
        max_dip_1st = max_dip_3rd = max_br_3rd = float("nan")

    out.update({
        "n_ztf_tot": n_tot, "n_ztf_g": n_g, "n_ztf_r": n_r,
        "baseline_yr": baseline_d / DAYS_PER_JULIAN_YEAR, "med_dy": med_dy,
        "max_oid_offset_mag": max_oid_offset, "chi2_trim_comb": c2t_comb, "chi2_trim_min_dual": c2t_min_dual,
        "n_dip4_tot": int(np.sum(dip4_mask)),
        "n_dip4_nights": int(len(np.unique(nights_all[dip4_mask]))) if np.any(dip4_mask) else 0,
        "n_dip5_tot": int(np.sum(dip5_mask)),
        "n_dip5_g": int(np.sum(dip5_mask & is_g)),
        "n_dip5_r": int(np.sum(dip5_mask & is_r)),
        "n_dip5_nights": int(len(np.unique(nights_all[dip5_mask]))) if np.any(dip5_mask) else 0,
        "dip5_contra_4m": int(contra_4m), "dip5_confirm_30m": int(confirm_30m),
        "max_dip_mag_1st": max_dip_1st, "max_dip_mag_3rd": max_dip_3rd, "max_bright_mag_3rd": max_br_3rd,
    })

    if n_tot < 40 or baseline_d <= 15.0 or float(np.std(y)) <= 0.0:
        return out

    dy_hom = np.full_like(y, sigma_hom)

    # Engine 2 (run before BLS so sub-day BLS can directly phase-check orb_period_d 1x & 2x!).
    f4a, _, lf4a = _rfft_ls_peak(t, y, dy_hom, 1.02, 48.00, dt_bin=0.004, alias_fn=is_orbital_alias, mask_aliases=True, n_peaks=20)
    f4b, _, lf4b = _rfft_ls_peak(
        t, y, dy_hom, 1.0 / 15.0, 1.0 / 1.025, dt_bin=0.10,
        alias_fn=lambda fr: is_extended_long_period_alias(1.0 / np.maximum(fr, 1e-9)),
        mask_aliases=True, n_peaks=20,
    )
    use_sub = math.isfinite(f4a) and (not math.isfinite(f4b) or lf4a <= lf4b)
    if use_sub or math.isfinite(f4b):
        f_lo, f_hi, dt_sel, afn = (
            (1.02, 48.00, 0.004, is_orbital_alias)
            if use_sub
            else (1.0 / 15.0, 1.0 / 1.025, 0.10, lambda fr: is_extended_long_period_alias(1.0 / np.maximum(fr, 1e-9)))
        )
        f_raw, lf_raw = (f4a, lf4a) if use_sub else (f4b, lf4b)
        fo_sel, po_sel = _select_best_inband_beat(t, y, sigma_hom, f_raw, f_lo, f_hi, afn)
        p_ls, po_res, amp_o = resolve_orbital_diurnal_alias(t, y, dy_hom, 1.0 / fo_sel, max_k_beat=3)
        if math.isfinite(p_ls) and p_ls > 0.0:
            fo_sel = 1.0 / p_ls
            po_sel = po_res
        else:
            p_ls = 1.0 / fo_sel
            amp_o = _fit_sinusoid_amp(t, y, dy_hom, fo_sel)
        lono_o = _lono_ls_log10_fap(t, y, sigma_hom, fo_sel, f_lo, f_hi) if lf_raw <= -4.5 else float("nan")
        oob_o_win, oob_o_val = _check_outofband_diurnal_beat(t, y, sigma_hom, fo_sel, f_lo, f_hi) if lf_raw <= -5.0 else (False, float("nan"))
        dual_o = False
        if n_g >= 18 and n_r >= 18 and lf_raw <= -4.0:
            pb: list[float] = []
            for mb in (is_g, is_r):
                tb, yb = t[mb], y[mb]
                db = np.full_like(yb, max(float(np.median(dy[mb])), 0.012))
                if float(tb[-1] - tb[0]) >= 15.0 and float(np.std(yb)) > 0.0:
                    fb, _, _ = _rfft_ls_peak(tb, yb, db, f_lo, f_hi, dt_bin=dt_sel, alias_fn=afn, mask_aliases=True, n_peaks=14)
                    if math.isfinite(fb):
                        pb.append(1.0 / fb)
            if len(pb) == 2:
                dual_o = bool(periods_agree_with_alias(pb[0], pb[1]))
        out["low_freq_power"] = float(po_sel)

        # Two-harmonic & DOUBLE_2X ellipsoidal sdB+WD decomposition (strictly asymmetry-gated; no roche_2x!).
        min_a2_r = 1.25 if p_ls <= 0.068 else 0.70
        is_2x, p_orb_final, h_out = test_double_period_ellipsoidal_or_eb(
            t, y, dy_hom, p_ls, min_a2_over_a1=min_a2_r, max_p_ls_d=3.0
        )

        out.update({
            "orb_period_d": float(p_orb_final), "orb_raw_ls_period_d": float(p_ls),
            "orb_amp_mag": float(amp_o), "orb_power": float(po_sel),
            "orb_log10_fap": float(lf_raw), "orb_lono_log10_fap": float(lono_o),
            "orb_dual_agree": dual_o, "orb_outofband_beat_wins": oob_o_win,
            "orb_true_unaliased_period_d": oob_o_val, "is_ellipsoidal_2x": is_2x,
            "harm_amp1": h_out[0], "harm_amp2": h_out[1],
            "harm_snr_a1": h_out[2], "harm_snr_a2": h_out[3],
            "harm_r2": h_out[4], "harm_t0_min_mjd": h_out[5],
        })

    # Engine 1: Ultra-short sdBV p-modes / ultra-compact <30 min sdB+WD [48.05, 720.0] c/d
    fp_min, fp_max = 48.05, 720.0
    fp, pp, logf_p = _rfft_ls_peak(
        t, y, dy_hom, fp_min, fp_max, dt_bin=0.00030,
        alias_fn=is_high_freq_diurnal_harmonic, mask_aliases=True, n_peaks=20,
    )
    if math.isfinite(fp):
        p_sec = _SEC_PER_DAY / fp
        amp_p = _fit_sinusoid_amp(t, y, dy_hom, fp)
        dual_snr_p = _dual_band_snr_at_freq(t, y, dy_hom, is_g, is_r, fp) if logf_p <= -5.0 else 0.0
        lono_p = _lono_ls_log10_fap(t, y, sigma_hom, fp, fp_min, fp_max) if logf_p <= -4.5 else float("nan")
        oob_p_win, oob_p_val = _check_outofband_diurnal_beat(t, y, sigma_hom, fp, fp_min, fp_max) if logf_p <= -5.0 else (False, float("nan"))
        dual_p = False
        if n_g >= 18 and n_r >= 18 and logf_p <= -4.0:
            pb_p: list[float] = []
            for mb in (is_g, is_r):
                tb, yb = t[mb], y[mb]
                db = np.full_like(yb, max(float(np.median(dy[mb])), 0.012))
                if float(tb[-1] - tb[0]) >= 15.0 and float(np.std(yb)) > 0.0:
                    fb, _, _ = _rfft_ls_peak(tb, yb, db, fp_min, fp_max, dt_bin=0.00030, alias_fn=is_high_freq_diurnal_harmonic, mask_aliases=True, n_peaks=12)
                    if math.isfinite(fb):
                        pb_p.append(1.0 / fb)
            if len(pb_p) == 2:
                dual_p = bool(periods_agree_with_alias(pb_p[0], pb_p[1]))
        out.update({
            "puls_period_d": float(1.0 / fp), "puls_period_s": float(p_sec),
            "puls_amp_mag": float(amp_p), "puls_power": float(pp),
            "puls_log10_fap": float(logf_p), "puls_lono_log10_fap": float(lono_p),
            "puls_dual_snr_min": float(dual_snr_p), "puls_dual_agree": dual_p,
            "puls_outofband_beat_wins": oob_p_win, "puls_true_unaliased_period_d": oob_p_val,
        })
        # Ultra-compact <30 min orbital promotion (STRICTLY asymmetry-gated; never unconditionally doubled!).
        low_p = out["low_freq_power"] if math.isfinite(out["low_freq_power"]) else 0.0
        if (
            600.0 <= p_sec <= 1800.0
            and math.isfinite(amp_p) and amp_p >= 0.018
            and math.isfinite(logf_p) and logf_p <= -6.0
            and math.isfinite(lono_p) and lono_p <= -10.0
            and dual_snr_p >= 3.0
            and (not oob_p_win)
            and not (low_p >= 0.12 and low_p > 1.3 * pp)
        ):
            p_1x = p_sec / _SEC_PER_DAY
            is_2x_u, p_u_final, h_u = test_double_period_ellipsoidal_or_eb(
                t, y, dy_hom, p_1x, min_a2_over_a1=1.25, max_p_ls_d=0.068
            )
            out.update({
                "orb_period_d": float(p_u_final), "orb_raw_ls_period_d": float(p_1x),
                "orb_amp_mag": float(amp_p), "orb_power": float(pp),
                "orb_log10_fap": float(logf_p), "orb_lono_log10_fap": float(lono_p),
                "orb_dual_agree": True, "orb_outofband_beat_wins": False,
                "is_ellipsoidal_2x": bool(is_2x_u),
                "harm_amp1": h_u[0], "harm_amp2": h_u[1],
                "harm_snr_a1": h_u[2], "harm_snr_a2": h_u[3],
                "harm_r2": h_u[4], "harm_t0_min_mjd": h_u[5],
            })

    # Shared homoscedastic BLS object for Engines 3 & 4.
    y_clip = np.clip(y, -0.5, 4.0)
    bls = BoxLeastSquares(t, -y_clip, dy_hom)

    def _sub_rank(c: tuple[float, float, float, float, int, int, int, int, int, float]) -> tuple[int, int, float]:
        ok_duty = (c[2] / max(c[0], 1e-6) <= 0.20) and (c[4] / max(n_tot, 1) <= 0.25)
        return (1 if (c[8] == 0 and ok_duty) else 0, 1 if (c[4] >= 5 and c[5] >= 1 and c[6] >= 1 and c[7] >= 3) else 0, float(c[9]))

    # Engine 3: Sub-day BLS (5.0 min - 1.025 d)
    best_sub = None
    # 3a: Direct phase-matched check at Engine 2's detected orbital period (1x & 2x, from c016).
    orb_cand_ps: list[float] = []
    if math.isfinite(out["orb_period_d"]) and 0.035 <= out["orb_period_d"] <= 1.025:
        orb_cand_ps.append(float(out["orb_period_d"]))
    if math.isfinite(out["orb_raw_ls_period_d"]) and 0.035 <= out["orb_raw_ls_period_d"] <= 1.025:
        orb_cand_ps.append(float(out["orb_raw_ls_period_d"]))
        if 2.0 * out["orb_raw_ls_period_d"] <= 1.025:
            orb_cand_ps.append(float(2.0 * out["orb_raw_ls_period_d"]))
    for p_ref in orb_cand_ps:
        if bool(is_orbital_alias(1.0 / p_ref)):
            continue
        d_grid = np.unique(np.array([min(0.012, 0.16 * p_ref), min(0.025, 0.19 * p_ref)], dtype=np.float64))
        d_grid = d_grid[(d_grid >= 0.002) & (d_grid < 0.50 * p_ref)]
        if len(d_grid) > 0:
            res_o = bls.power(np.array([p_ref], dtype=np.float64), d_grid, objective="snr")
            cand_o = _select_best_bls(t, y_clip, is_g, is_r, sigma_hom, res_o, min_df=0.001, top_k=2, flat_floor_abs=0.08)
            if cand_o is not None and (best_sub is None or _sub_rank(cand_o) > _sub_rank(best_sub)):
                best_sub = cand_o

    # 3b: 1-min harmonic-summed RFFT pre-screen -> coherent BLS refinement.
    cand_freqs, df_f = _extract_rfft_subday_candidates(t, y, sigma_hom, f_min=1.0, f_max=288.0)
    if cand_freqs and df_f > 0.0:
        test_chunks: list[np.ndarray] = []
        for fv in cand_freqs:
            for f_base in (
                fv, fv / 2.0, fv / 3.0, fv / 4.0, 2.0 * fv,
                fv + SIDEREAL_FREQ_INV_DAY, fv - SIDEREAL_FREQ_INV_DAY,
            ):
                if 1.0 <= f_base <= 288.0:
                    f_loc = np.linspace(max(1.0, f_base - 1.2 * df_f), min(288.0, f_base + 1.2 * df_f), 41)
                    test_chunks.append(1.0 / f_loc)
        if test_chunks:
            p_rfft = np.unique(np.concatenate(test_chunks))
            p_rfft = p_rfft[~is_orbital_alias(1.0 / p_rfft)]
            for durs, mask, mdf in (
                (np.array([0.0008, 0.0015, 0.0022]), p_rfft < 0.012, 0.015),
                (np.array([0.0009, 0.0016, 0.0028, 0.0045]), (p_rfft >= 0.012) & (p_rfft < 0.05), 0.015),
                (np.array([0.0018, 0.0035, 0.0070, 0.014, 0.025]), p_rfft >= 0.05, 0.005),
            ):
                pg = p_rfft[mask]
                if len(pg) == 0:
                    continue
                d_ok = durs[durs < 0.50 * float(np.min(pg))]
                if len(d_ok) == 0:
                    continue
                res_rf = bls.power(pg, d_ok, objective="snr")
                cand_rf = _select_best_bls(t, y_clip, is_g, is_r, sigma_hom, res_rf, min_df=mdf, top_k=5, flat_floor_abs=0.08)
                if cand_rf is not None and (best_sub is None or _sub_rank(cand_rf) > _sub_rank(best_sub)):
                    best_sub = cand_rf

    # 3c: Cached static geometric sub-day BLS grids.
    for p_ok, d_arr, mdf in _get_sub_bls_grids(int(n_sub_2a), int(n_sub_2b), int(n_sub_2c)):
        if len(p_ok) == 0:
            continue
        res = bls.power(p_ok, d_arr, objective="snr")
        cand = _select_best_bls(t, y_clip, is_g, is_r, sigma_hom, res, min_df=mdf, top_k=5, flat_floor_abs=0.08)
        if cand is not None and (best_sub is None or _sub_rank(cand) > _sub_rank(best_sub)):
            best_sub = cand

    # 3d: Short Dip-Pair Harmonic BLS (0.035 - 1.025 d).
    if out["n_dip4_nights"] >= 2:
        dp_sub = _build_dip_pair_periods(t, y, dip4_mask, p_min=0.035, p_max=1.025, max_nights=15, max_periods=25_000)
        dp_sub = dp_sub[~is_orbital_alias(1.0 / dp_sub)] if len(dp_sub) else dp_sub
        if len(dp_sub) > 0:
            res_ds = bls.power(dp_sub, np.array([0.0018, 0.0040, 0.0080, 0.0160]), objective="snr")
            cand_ds = _select_best_bls(t, y_clip, is_g, is_r, sigma_hom, res_ds, min_df=0.005, top_k=5, flat_floor_abs=0.08)
            if cand_ds is not None and (best_sub is None or _sub_rank(cand_ds) > _sub_rank(best_sub)):
                best_sub = cand_ds

    if best_sub is not None:
        ps, t0s, durs, deps, n_in, n_ig, n_ir, n_ng, n_fl, s_lono = best_sub
        half_span = max(0.0004 * ps, 1.2 * (ps * ps / max(baseline_d, 20.0)))
        p_loc = np.linspace(max(0.003, ps - half_span), min(1.025, ps + half_span), 81)
        p_loc = p_loc[~is_orbital_alias(1.0 / p_loc)]
        if len(p_loc) > 0 and durs < 0.90 * float(np.min(p_loc)):
            r_loc = bls.power(p_loc, np.array([durs]), objective="snr")
            c_loc = _select_best_bls(t, y_clip, is_g, is_r, sigma_hom, r_loc, min_df=0.0002, top_k=2, flat_floor_abs=0.08)
            if c_loc is not None and _sub_rank(c_loc) >= _sub_rank(best_sub):
                ps, t0s, durs, deps, n_in, n_ig, n_ir, n_ng, n_fl, s_lono = c_loc
        ph_s = ((t - t0s + 0.5 * ps) % ps) - 0.5 * ps
        near_s = np.abs(ph_s) <= max(1.5 * durs, 0.005)
        dip4_tot = max(int(np.sum(dip4_mask)), 1)
        near_s_frac = float(int(np.sum(dip4_mask & near_s)) / dip4_tot)
        out["sub_bls_had_flat_core"] = bool(n_fl > 0 and deps >= 0.07 and s_lono >= 7.5)
        out.update({
            "sub_bls_period_d": float(ps), "sub_bls_t0_mjd": float(t0s),
            "sub_bls_dur_min": float(durs * 1440.0), "sub_bls_depth_mag": float(deps),
            "sub_bls_n_in": int(n_in), "sub_bls_n_in_g": int(n_ig), "sub_bls_n_in_r": int(n_ir),
            "sub_bls_n_nights": int(n_ng), "sub_bls_n_flat_core": int(n_fl),
            "sub_bls_snr_lono": float(s_lono), "sub_bls_near_dip4_frac": near_s_frac,
        })

    # Engine 4: Long-period eclipser / transit BLS (1.025 - 30.0 d, two-tier lossless BLS_WIDE)
    best_long = None
    long_eng = ""
    p_coarse_ok, durs_coarse, p_la_ok, durs_la, p_lb_ok, durs_lb = _get_long_bls_grids(int(n_long_bls))
    if out["n_dip4_tot"] == 0 and (not math.isfinite(max_dip_3rd) or max_dip_3rd < 0.18):
        if len(p_coarse_ok) > 0:
            res_lw = bls.power(p_coarse_ok, durs_coarse, objective="snr")
            cand_lw = _select_best_bls(t, y_clip, is_g, is_r, sigma_hom, res_lw, min_df=0.005, top_k=5, flat_floor_abs=0.10)
            if cand_lw is not None:
                best_long, long_eng = cand_lw, "BLS_WIDE"
    else:
        for pg_w, d_w in ((p_la_ok, durs_la), (p_lb_ok, durs_lb)):
            if len(pg_w) == 0:
                continue
            res_lw = bls.power(pg_w, d_w, objective="snr")
            cand_lw = _select_best_bls(t, y_clip, is_g, is_r, sigma_hom, res_lw, min_df=0.005, top_k=5, flat_floor_abs=0.10)
            if cand_lw is not None and (best_long is None or _sub_rank(cand_lw) > _sub_rank(best_long)):
                best_long, long_eng = cand_lw, "BLS_WIDE"

    if out["n_dip4_nights"] >= 2:
        p_exo = _build_dip_pair_periods(t, y, dip4_mask, p_min=1.025, p_max=30.0, max_nights=15, max_periods=60_000)
        if len(p_exo) > 0:
            p_exo_ok = p_exo[~is_extended_long_period_alias(p_exo)]
            if len(p_exo_ok) == 0:
                out["had_longp_alias"] = True
            else:
                res_ex = bls.power(p_exo_ok, np.array([0.004, 0.007, 0.012, 0.020]), objective="snr")
                cand_ex = _select_best_bls(t, y_clip, is_g, is_r, sigma_hom, res_ex, min_df=0.002, top_k=5, flat_floor_abs=0.10)
                if cand_ex is not None and (
                    best_long is None
                    or (cand_ex[8] == 0 and (best_long[8] > 0 or cand_ex[9] > best_long[9]))
                ):
                    best_long, long_eng = cand_ex, "EXO_DIP_PAIR"

    if best_long is not None:
        pl, t0l, durl, depl, n_il, n_igl, n_irl, n_ngl, n_fll, s_lonol = best_long
        ph_l = ((t - t0l + 0.5 * pl) % pl) - 0.5 * pl
        near_tr = np.abs(ph_l) <= max(1.5 * durl, 0.015)
        dip4_tot = max(int(np.sum(dip4_mask)), 1)
        near_frac = float(int(np.sum(dip4_mask & near_tr)) / dip4_tot)
        n_d5n = int(np.sum(dip5_mask & near_tr))
        out["had_flat_core_contradiction"] = bool(n_fll > 0 and depl >= 0.22 and s_lonol >= 10.5)
        out.update({
            "long_bls_engine": long_eng, "long_bls_period_d": float(pl), "long_bls_t0_mjd": float(t0l),
            "long_bls_dur_min": float(durl * 1440.0), "long_bls_depth_mag": float(depl),
            "long_bls_n_in": int(n_il), "long_bls_n_in_g": int(n_igl), "long_bls_n_in_r": int(n_irl),
            "long_bls_n_nights": int(n_ngl), "long_bls_n_flat_core": int(n_fll), "long_bls_snr_lono": float(s_lonol),
            "long_bls_near_dip4_frac": near_frac, "long_bls_n_dip5_near": n_d5n,
        })
        if (
            out["sub_bls_n_flat_core"] == 0
            and out["sub_bls_n_in"] >= 5
            and out["sub_bls_n_nights"] >= 3
            and out["sub_bls_n_in_g"] >= 1
            and out["sub_bls_n_in_r"] >= 1
            and math.isfinite(out["sub_bls_snr_lono"])
            and (
                out["sub_bls_snr_lono"] > 1.05 * s_lonol
                or (out["sub_bls_n_nights"] >= n_ngl and out["sub_bls_snr_lono"] > s_lonol)
            )
        ):
            out["subday_beats_longp"] = True

    return out


def classify_hotsd_cand(row: dict[str, Any]) -> tuple[str, str, str]:
    """Blindly classify one Culpan+22 hot subdwarf candidate into 1 of 5 canonical buckets."""
    halo = str(row.get("halo_class", "CLEAN") or "CLEAN").strip()
    if halo and halo not in ("CLEAN", "NOT_CHECKED"):
        return BUCKET_CONTAMINANT_ALIAS_OR_BLEND, "BLIND_FP_HALO_OR_BLEND", f"HALO_{halo}"

    n_ztf = int(_to_float(row.get("n_ztf_tot"))) if math.isfinite(_to_float(row.get("n_ztf_tot"))) else 0
    if n_ztf < 40:
        return BUCKET_QUIET_OR_LOW_ZTF, "BLIND_LOW_ZTF_COVERAGE", f"LOW_ZTF_N={n_ztf}"

    max_br = _to_float(row.get("max_bright_mag_3rd"))
    c2t = _to_float(row.get("chi2_trim_comb"))
    c2t_min = _to_float(row.get("chi2_trim_min_dual"))
    harm_r2 = _to_float(row.get("harm_r2"))

    # Pre-evaluate color gates (strict when GSPPHOT is missing).
    bp_rp = _to_float(row.get("bp_rp"))
    bprp0 = _to_float(row.get("bprp0"))
    bprp0_src = str(row.get("bprp0_source", "") or "").strip()
    if not math.isfinite(bprp0):
        bprp0, bprp0_src = compute_bprp0(bp_rp, row.get("ebpminrp_gspphot"), row.get("glat_deg"))
    if bprp0_src == "GAIA_GSPPHOT":
        blue_b1_ok = math.isfinite(bprp0) and (bprp0 <= 0.05)
        hotsd_color_ok = math.isfinite(bprp0) and (bprp0 <= 0.08)
    elif bprp0_src == "UNCORRECTED_HIGH_LAT":
        blue_b1_ok = math.isfinite(bp_rp) and (bp_rp <= 0.08)
        hotsd_color_ok = math.isfinite(bp_rp) and (bp_rp <= 0.12)
    elif bprp0_src == "UNCORRECTED_LOW_LAT":
        blue_b1_ok = math.isfinite(bp_rp) and (bp_rp <= 0.15)
        hotsd_color_ok = math.isfinite(bp_rp) and (bp_rp <= 0.22)
    else:
        blue_b1_ok = False
        hotsd_color_ok = False

    # Pre-evaluate astrometric M_G hot-subdwarf locus bounds (2.0 <= M_G <= 7.0).
    plx = _to_float(row.get("parallax"))
    plxe = _to_float(row.get("parallax_error"))
    mg_abs = _to_float(row.get("mg_abs"))
    g_mag = _to_float(row.get("phot_g_mean_mag"))
    if not math.isfinite(mg_abs) and math.isfinite(g_mag) and math.isfinite(plx) and plx > 0.0:
        mg_abs = g_mag + 5.0 * math.log10(plx / 100.0)
    plx_snr = (plx / plxe) if (math.isfinite(plx) and plx > 0.0 and math.isfinite(plxe) and plxe > 0.0) else float("nan")
    mg_faintest_2sig = float("nan")
    mg_brightest_2sig = float("nan")
    if math.isfinite(g_mag) and math.isfinite(plxe) and plxe > 0.0:
        plx_hi2 = max(plx if math.isfinite(plx) else 0.0, 0.0) + 2.0 * plxe
        if plx_hi2 > 0.0:
            mg_faintest_2sig = g_mag + 5.0 * math.log10(plx_hi2 / 100.0)
        if math.isfinite(plx) and (plx - 2.0 * plxe) > 0.0:
            mg_brightest_2sig = g_mag + 5.0 * math.log10((plx - 2.0 * plxe) / 100.0)
    luminous_non_hotsd = bool(
        (math.isfinite(plx_snr) and plx_snr >= 2.0 and math.isfinite(mg_abs) and mg_abs < 2.0)
        or (math.isfinite(mg_faintest_2sig) and mg_faintest_2sig < 2.0)
    )
    wd_locus_non_hotsd = bool(
        (math.isfinite(plx_snr) and plx_snr >= 2.0 and math.isfinite(mg_abs) and mg_abs > 7.0)
        or (math.isfinite(mg_brightest_2sig) and mg_brightest_2sig > 7.0)
    )

    # Pre-evaluate Engine 2 (orbital/reflection/ellipsoidal)
    orb_p = _to_float(row.get("orb_period_d"))
    orb_raw_p = _to_float(row.get("orb_raw_ls_period_d"))
    orb_fap = _to_float(row.get("orb_log10_fap"))
    orb_lono = _to_float(row.get("orb_lono_log10_fap"))
    orb_amp = _to_float(row.get("orb_amp_mag"))
    orb_dual = _is_true(row.get("orb_dual_agree"))
    orb_oob = _is_true(row.get("orb_outofband_beat_wins"))
    is_2x = _is_true(row.get("is_ellipsoidal_2x"))
    orb_alias_res = _is_true(row.get("orb_alias_resolved"))
    if not math.isfinite(orb_raw_p) and math.isfinite(orb_p):
        orb_raw_p = orb_p / 2.0 if is_2x else orb_p
    orb_afn = is_core_diurnal_or_lunar_alias if orb_alias_res else is_orbital_alias
    orb_alias = False
    if math.isfinite(orb_raw_p) and orb_raw_p > 0.0:
        orb_alias = bool(is_extended_long_period_alias(orb_raw_p)) if orb_raw_p >= 1.025 else bool(orb_afn(1.0 / orb_raw_p))
    if math.isfinite(orb_p) and orb_p > 0.0:
        orb_alias = orb_alias or (bool(is_extended_long_period_alias(orb_p)) if orb_p >= 1.025 else bool(orb_afn(1.0 / orb_p)))
    a1 = _to_float(row.get("harm_amp1"))
    a2 = _to_float(row.get("harm_amp2"))
    s1 = _to_float(row.get("harm_snr_a1"))

    # Pre-evaluate Engine 1 (ultra-short sdBV p-modes, restricted to [120, 1650] s)
    puls_p_s = _to_float(row.get("puls_period_s"))
    puls_fap = _to_float(row.get("puls_log10_fap"))
    puls_lono = _to_float(row.get("puls_lono_log10_fap"))
    puls_pow = _to_float(row.get("puls_power"))
    puls_dsnr = _to_float(row.get("puls_dual_snr_min"))
    puls_oob = _is_true(row.get("puls_outofband_beat_wins"))
    puls_alias = math.isfinite(puls_p_s) and puls_p_s > 0.0 and bool(is_high_freq_diurnal_harmonic(86400.0 / puls_p_s))
    low_pow = _to_float(row.get("low_freq_power"))
    low_leak = math.isfinite(low_pow) and math.isfinite(puls_pow) and low_pow >= 0.12 and low_pow > 1.3 * puls_pow
    low_fap_sideband = math.isfinite(orb_fap) and math.isfinite(puls_fap) and (orb_fap < puls_fap - 2.0)

    # Pre-evaluate Engine 3 (sub-day BLS + Trap #17 + total-eclipse rescue)
    sub_p = _to_float(row.get("sub_bls_period_d"))
    sub_dur_min = _to_float(row.get("sub_bls_dur_min"))
    sub_q = ((sub_dur_min / 1440.0) / sub_p) if (math.isfinite(sub_dur_min) and math.isfinite(sub_p) and sub_p > 0.0) else 0.05
    sub_dep = _to_float(row.get("sub_bls_depth_mag"))
    sub_lono = _to_float(row.get("sub_bls_snr_lono"))
    sub_fl = int(_to_float(row.get("sub_bls_n_flat_core"))) if math.isfinite(_to_float(row.get("sub_bls_n_flat_core"))) else 0
    sub_nin = int(_to_float(row.get("sub_bls_n_in"))) if math.isfinite(_to_float(row.get("sub_bls_n_in"))) else 0
    sub_ig = int(_to_float(row.get("sub_bls_n_in_g"))) if math.isfinite(_to_float(row.get("sub_bls_n_in_g"))) else 0
    sub_ir = int(_to_float(row.get("sub_bls_n_in_r"))) if math.isfinite(_to_float(row.get("sub_bls_n_in_r"))) else 0
    sub_ng = int(_to_float(row.get("sub_bls_n_nights"))) if math.isfinite(_to_float(row.get("sub_bls_n_nights"))) else 0
    sub_near_frac = _to_float(row.get("sub_bls_near_dip4_frac"))
    sub_div_k = int(_to_float(row.get("sub_bls_divisor_k"))) if math.isfinite(_to_float(row.get("sub_bls_divisor_k"))) else 1
    sub_dbl_2x = _is_true(row.get("sub_bls_doubled_2x"))
    sub_alias_res = _is_true(row.get("sub_bls_alias_resolved"))
    if math.isfinite(sub_p) and sub_p > 0.0:
        if sub_div_k > 1 or sub_dbl_2x or sub_alias_res:
            sub_alias = bool(_is_diurnal_integer_alias(1.0 / sub_p))
        else:
            sub_alias = bool(is_orbital_alias(1.0 / sub_p))
    else:
        sub_alias = False

    # Pre-evaluate Engine 4 (long-P BLS 1.025-30 d)
    long_p = _to_float(row.get("long_bls_period_d"))
    long_dur_min = _to_float(row.get("long_bls_dur_min"))
    long_q = ((long_dur_min / 1440.0) / long_p) if (math.isfinite(long_dur_min) and math.isfinite(long_p) and long_p > 0.0) else 0.02
    long_dep = _to_float(row.get("long_bls_depth_mag"))
    long_lono = _to_float(row.get("long_bls_snr_lono"))
    long_fl = int(_to_float(row.get("long_bls_n_flat_core"))) if math.isfinite(_to_float(row.get("long_bls_n_flat_core"))) else 0
    long_ig = int(_to_float(row.get("long_bls_n_in_g"))) if math.isfinite(_to_float(row.get("long_bls_n_in_g"))) else 0
    long_ir = int(_to_float(row.get("long_bls_n_in_r"))) if math.isfinite(_to_float(row.get("long_bls_n_in_r"))) else 0
    long_ng = int(_to_float(row.get("long_bls_n_nights"))) if math.isfinite(_to_float(row.get("long_bls_n_nights"))) else 0
    long_frac = _to_float(row.get("long_bls_near_dip4_frac"))
    long_d5n = int(_to_float(row.get("long_bls_n_dip5_near"))) if math.isfinite(_to_float(row.get("long_bls_n_dip5_near"))) else 0
    long_div_k = int(_to_float(row.get("long_bls_divisor_k"))) if math.isfinite(_to_float(row.get("long_bls_divisor_k"))) else 1
    if math.isfinite(long_p) and long_p > 0.0:
        if long_div_k > 1 or (
            math.isfinite(long_lono) and long_lono >= 25.0 and long_ng >= 6 and math.isfinite(long_dep) and long_dep >= 0.30
        ):
            long_alias = bool(_is_diurnal_integer_alias(1.0 / long_p))
        else:
            long_alias = bool(is_extended_long_period_alias(long_p))
    else:
        long_alias = False
    sub_beats = _is_true(row.get("subday_beats_longp"))

    # Trap #17 dither-dropout ratio
    n_dip5_tot = int(_to_float(row.get("n_dip5_tot"))) if math.isfinite(_to_float(row.get("n_dip5_tot"))) else 0
    c4 = int(_to_float(row.get("dip5_contra_4m"))) if math.isfinite(_to_float(row.get("dip5_contra_4m"))) else 0
    dither_dominated = (n_dip5_tot >= 3) and (c4 >= max(2, int(0.5 * n_dip5_tot)))

    inv_duty_veto = bool(
        math.isfinite(sub_lono) and sub_lono >= 10.0 and math.isfinite(sub_dep) and sub_dep >= 0.12
        and (sub_q > 0.20 or (sub_nin / max(n_ztf, 1)) > 0.25)
    )
    lono_eff = sub_lono / math.sqrt(min(max(c2t, 1.0), 3.0)) if (math.isfinite(sub_lono) and math.isfinite(c2t)) else sub_lono
    near_ok = (not math.isfinite(sub_near_frac)) or (sub_near_frac >= 0.50)

    sub_base = (
        math.isfinite(sub_p) and (0.0 < sub_p <= 1.025) and (not sub_alias)
        and sub_fl == 0 and sub_q <= 0.20 and (sub_nin / max(n_ztf, 1)) <= 0.25 and sub_ng >= 3
        and near_ok and (not dither_dominated)
    )
    sub_ok = bool(
        sub_base and math.isfinite(sub_dep) and math.isfinite(sub_lono) and (
            (sub_nin >= 6 and sub_ig >= 1 and sub_ir >= 1 and sub_dep >= 0.12 and sub_lono >= 11.5 and lono_eff >= 9.0)
            or (sub_nin >= 3 and sub_ig >= 1 and sub_ir >= 1 and sub_dep >= 0.45 and sub_lono >= 18.0 and sub_ng >= 3)
            or (sub_nin >= 3 and (sub_ig >= 1 or sub_ir >= 1) and sub_dep >= 1.40 and sub_lono >= 35.0 and sub_ng >= 3)
        )
    )
    long_ok = bool(
        (not sub_beats) and math.isfinite(long_p) and (1.025 <= long_p <= 30.0) and (not long_alias)
        and long_fl == 0 and long_q <= 0.15 and (not dither_dominated)
        and math.isfinite(long_dep) and math.isfinite(long_lono) and math.isfinite(long_frac)
        and (
            (long_ig >= 1 and long_ir >= 1 and long_dep >= 0.25 and long_lono >= 13.0 and (
                (long_ng >= 4 and long_frac >= 0.50)
                or (long_ng == 3 and long_frac >= 0.65 and long_lono >= 14.5 and long_d5n >= 1)
            ))
            or (long_ng >= 3 and long_dep >= 1.40 and long_lono >= 35.0 and long_frac >= 0.50 and long_d5n >= 2)
        )
    )
    bls_ok = sub_ok or long_ok
    is_long_win = not (sub_ok and (not long_ok or sub_lono >= long_lono))
    bls_p_win = long_p if is_long_win else sub_p
    bls_dep_win = long_dep if is_long_win else sub_dep
    bls_lono_win = long_lono if is_long_win else sub_lono

    # CV outburst & accretion-disk flickering veto (evaluated after sub_ok so deep detached eclipsers survive).
    if math.isfinite(max_br) and math.isfinite(c2t):
        outburst_veto = max_br >= 0.55 and c2t >= 4.0 and (not math.isfinite(c2t_min) or c2t_min >= 2.5)
        heavy_flicker_veto = max_br >= 0.35 and c2t >= 25.0
        disk_flicker_veto = (
            max_br >= 0.25 and c2t >= 10.0
            and (not math.isfinite(harm_r2) or harm_r2 < 0.38)
            and not (sub_ok and max_br < 0.22)
        )
        if outburst_veto or heavy_flicker_veto or disk_flicker_veto:
            return BUCKET_CONTAMINANT_ALIAS_OR_BLEND, "BLIND_FP_CV_OUTBURST_OR_FLICKERING", f"CV_BR3={max_br:.2f}_C2T={c2t:.1f}"

    oid_off = _to_float(row.get("max_oid_offset_mag"))
    ironclad_sig = (math.isfinite(orb_lono) and orb_lono <= -15.0) or (bls_ok and bls_lono_win >= 15.0)
    if math.isfinite(oid_off) and oid_off >= 0.15 and not ironclad_sig:
        return BUCKET_CONTAMINANT_ALIAS_OR_BLEND, "BLIND_FP_OID_OFFSET", f"OID_OFFSET_{oid_off:.2f}"

    orb_ok = bool(
        math.isfinite(orb_p) and orb_p > 0.0 and math.isfinite(orb_fap) and orb_fap <= -6.0
        and math.isfinite(orb_lono) and orb_lono <= -10.0 and orb_dual
        and (not orb_oob) and (not orb_alias)
    )
    puls_ok = bool(
        math.isfinite(puls_p_s) and (120.0 <= puls_p_s <= 1650.0)
        and math.isfinite(puls_fap) and puls_fap <= -6.0
        and math.isfinite(puls_lono) and puls_lono <= -6.0
        and math.isfinite(puls_dsnr) and puls_dsnr >= 3.0
        and (not puls_oob) and (not puls_alias)
        and (not low_leak) and (not low_fap_sideband)
    )

    # Check if any clean science trigger fired; apply hot-subdwarf M_G & blue-color locus gates FIRST.
    refl_ok = bool(
        orb_ok and (not is_2x) and math.isfinite(orb_amp) and orb_amp >= 0.012
        and math.isfinite(c2t) and c2t >= 1.6 and (orb_p <= 1.0)
    )
    if bls_ok or orb_ok or puls_ok:
        if luminous_non_hotsd:
            return BUCKET_CONTAMINANT_ALIAS_OR_BLEND, "BLIND_NON_HOTSD_LUMINOUS_STAR", f"LUMINOUS_MG={mg_abs:.2f}"
        if wd_locus_non_hotsd:
            return BUCKET_CONTAMINANT_ALIAS_OR_BLEND, "BLIND_NON_HOTSD_WD_LOCUS", f"WD_LOCUS_MG={mg_abs:.2f}"
        if not hotsd_color_ok:
            return BUCKET_CONTAMINANT_ALIAS_OR_BLEND, "BLIND_NON_HOTSD_COOL_COLOR_MIMIC", f"COOL_COLOR_BPRP0={bprp0:.3f}_{bprp0_src}"

    # Bucket 1: Pure verified ultra-compact ellipsoidal sdB+WD GW candidates ONLY (no grazing/roche_2x).
    if (
        orb_ok and (orb_lono <= -15.0) and blue_b1_ok and is_2x
        and math.isfinite(orb_raw_p) and (orb_raw_p <= 0.068) and (orb_p <= 0.140)
        and math.isfinite(a1) and math.isfinite(a2) and (a2 >= 1.25 * max(a1, 1e-6))
        and math.isfinite(s1) and (s1 >= 3.8)
    ):
        return (
            BUCKET_ULTRACOMPACT_SDB_WD,
            "BLIND_ULTRACOMPACT_SDB_WD",
            f"ELLIP_2X_PORB={orb_p:.5f}d_LONOFAP={orb_lono:.1f}",
        )

    # Bucket 2: HW Vir / detached eclipsers, wider 2x ellipsoidal/EBs, & physical P <= 1.0 d reflection binaries.
    if bls_ok:
        if is_long_win:
            if math.isfinite(harm_r2) and harm_r2 >= 0.60 and long_dep < 2.2 * max(orb_amp if math.isfinite(orb_amp) else 0.0, 1e-6):
                return (
                    BUCKET_CONTAMINANT_ALIAS_OR_BLEND,
                    "BLIND_FP_PULSATOR_BOX_MIMIC",
                    f"SINUSOIDAL_R2={harm_r2:.3f}_DEP={long_dep:.3f}",
                )
            perm_fap = _to_float(row.get("long_bls_perm_fap"))
            fap_lim = 0.025 if long_ng <= 4 else 0.05
            if math.isfinite(perm_fap) and perm_fap > fap_lim:
                return (
                    BUCKET_CONTAMINANT_ALIAS_OR_BLEND,
                    "BLIND_FP_CHANCE_DIP_ALIGNMENT",
                    f"TRAP18_PERM_FAP={perm_fap:.3f}_NG={long_ng}",
                )
        tag = "BLIND_HW_VIR_SUBDAY_ECLIPSER" if bls_p_win <= 1.025 else "BLIND_LONGP_DETACHED_ECLIPSER"
        return (
            BUCKET_HW_VIR_OR_REFLECTION,
            tag,
            f"BLS_P={bls_p_win:.5f}d_DEP={bls_dep_win:.2f}_LONO={bls_lono_win:.1f}",
        )
    if orb_ok and is_2x:
        return (
            BUCKET_HW_VIR_OR_REFLECTION,
            "BLIND_ELLIPSOIDAL_OR_ECLIPSER_2X",
            f"ORB_2X_P={orb_p:.5f}d_LONOFAP={orb_lono:.1f}",
        )
    if refl_ok:
        return (
            BUCKET_HW_VIR_OR_REFLECTION,
            "BLIND_REFLECTION_SDB_DM_BD",
            f"REFL_P={orb_p:.5f}d_AMP={orb_amp:.3f}_LONOFAP={orb_lono:.1f}",
        )

    # Bucket 3: Rapid sdBV p-modes, g-mode candidates (P <= 0.15 d), and periodic rotators (P > 0.15 d).
    if puls_ok:
        return (
            BUCKET_SDBV_PULSATOR_OR_ROT,
            "BLIND_SDBV_PMODE_PULSATOR",
            f"SDBV_P={puls_p_s:.1f}s_LONOFAP={puls_lono:.1f}",
        )
    if orb_ok:
        if orb_p <= 0.15:
            return (
                BUCKET_SDBV_PULSATOR_OR_ROT,
                "BLIND_SDBV_GMODE_CAND",
                f"GMODE_P={orb_p:.5f}d_LONOFAP={orb_lono:.1f}",
            )
        return (
            BUCKET_SDBV_PULSATOR_OR_ROT,
            "BLIND_PERIODIC_ROTATOR",
            f"ROT_P={orb_p:.5f}d_LONOFAP={orb_lono:.1f}",
        )

    # Bucket 4: Explicitly killed triggers (Trap #17, Trap #14/#15, OOB beat, flat core, low LONO)
    if inv_duty_veto or dither_dominated:
        return BUCKET_CONTAMINANT_ALIAS_OR_BLEND, "BLIND_FP_INVERTED_BOX_OR_DITHER_DROPOUT", "TRAP17_INVERTED_DUTY_OR_DITHER"
    if (orb_oob and math.isfinite(orb_fap) and orb_fap <= -6.0 and orb_dual) or (puls_oob and math.isfinite(puls_fap) and puls_fap <= -6.0):
        return BUCKET_CONTAMINANT_ALIAS_OR_BLEND, "BLIND_FP_DIURNAL_BEAT_ALIAS", "OOB_BEAT"
    if (orb_alias and math.isfinite(orb_fap) and orb_fap <= -6.0 and orb_dual) or _is_true(row.get("had_longp_alias")):
        return BUCKET_CONTAMINANT_ALIAS_OR_BLEND, "BLIND_FP_LUNAR_BEAT_FOREST", "TRAP14_15_LUNAR_BEAT"
    if _is_true(row.get("sub_bls_had_flat_core")) or _is_true(row.get("had_flat_core_contradiction")):
        return BUCKET_CONTAMINANT_ALIAS_OR_BLEND, "BLIND_FP_FLAT_CORE", "FLAT_CORE_CONTRADICTION"
    if (math.isfinite(puls_fap) and puls_fap <= -6.0) or (math.isfinite(orb_fap) and orb_fap <= -6.0):
        return BUCKET_CONTAMINANT_ALIAS_OR_BLEND, "BLIND_FP_LOW_LONO_OR_SINGLE_BAND", "FAILED_DUAL_OR_LONO_GUARD"

    return BUCKET_QUIET_OR_LOW_ZTF, "BLIND_QUIET_HOTSD_CAND", "NO_SIGNIFICANT_VARIABILITY"


def resolve_bls_submultiple_period(
    t: np.ndarray,
    y_clip: np.ndarray,
    is_g: np.ndarray,
    is_r: np.ndarray,
    sigma_hom: float,
    period_d: float,
    t0_mjd: float,
    dur_d: float,
    *,
    max_k: int = 16,
) -> tuple[float, float, float, float, int, int, int, int, int, float, int]:
    """Test integer divisors ``P / k`` (``k = max_k..2``) to eliminate harmonic BLS multiples."""
    dep0, n_in0, n_ig0, n_ir0, n_ng0, n_fl0, s_lono0 = _eval_bls_candidate(
        t, y_clip, is_g, is_r, sigma_hom, period_d, t0_mjd, dur_d, flat_floor_abs=0.08
    )
    best = (
        float(period_d), float(t0_mjd), float(dur_d), float(dep0),
        int(n_in0), int(n_ig0), int(n_ir0), int(n_ng0), int(n_fl0), float(s_lono0), 1,
    )
    n_tot = max(len(t), 1)
    dy_hom = np.full(len(t), max(float(sigma_hom), 0.015), dtype=np.float64)
    bls = BoxLeastSquares(t, -y_clip, dy_hom)

    for k in range(int(max_k), 1, -1):
        p_try = float(period_d) / float(k)
        if p_try < 0.0035 or bool(_is_diurnal_integer_alias(1.0 / p_try)):
            continue
        p_grid = np.linspace(max(0.0035, p_try * 0.9975), p_try * 1.0025, 41)
        p_grid = p_grid[~_is_diurnal_integer_alias(1.0 / p_grid)]
        if len(p_grid) == 0:
            continue
        d_raw = np.array([min(dur_d, 0.18 * p_try), min(0.75 * dur_d, 0.14 * p_try)], dtype=np.float64)
        d_grid = np.unique(d_raw[(d_raw >= 0.0007) & (d_raw < 0.20 * float(np.min(p_grid)))])
        if len(d_grid) == 0:
            continue
        res_k = bls.power(p_grid, d_grid, objective="snr")
        cand = _select_best_bls(t, y_clip, is_g, is_r, sigma_hom, res_k, min_df=0.0005, top_k=2, flat_floor_abs=0.08)
        if cand is None:
            continue
        pk, t0k, durk, depk, n_ink, n_igk, n_irk, n_ngk, n_flk, s_lonok = cand
        strict_ok = (
            n_flk == 0
            and (
                (n_ink >= max(n_in0 + 2, int(math.ceil(1.30 * n_in0))) and s_lonok >= 0.85 * max(s_lono0, 1e-6))
                or (s_lonok >= 1.08 * max(s_lono0, 1e-6) and n_ink >= n_in0)
            )
        )
        strong_sin_ok = (
            n_flk <= int(0.18 * n_ink)
            and n_ink >= max(n_in0 + 10, int(math.ceil(1.80 * n_in0)))
            and s_lonok >= 1.45 * max(s_lono0, 1e-6)
        )
        if (
            (durk / max(pk, 1e-6)) <= 0.20
            and (n_ink / n_tot) <= 0.25
            and n_ngk >= 3
            and depk >= 0.60 * max(dep0, 0.05)
            and (strict_ok or strong_sin_ok)
        ):
            best = (
                float(pk), float(t0k), float(durk), float(depk),
                int(n_ink), int(n_igk), int(n_irk), int(n_ngk), int(n_flk), float(s_lonok), int(k),
            )
            break
    return best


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
    """Trap #18 exact zero-flat-core geometric permutation null test for sparse ``1.025-30 d`` BLS.

    Uses ``k_dip = min(max(n_d4_nights, n_nights_obs), 15, n_all_nights)`` so 3-night candidates
    whose 3rd night fell slightly below the 4-sigma threshold are still tested against a 3-night null.
    """
    t_a = np.asarray(t, dtype=np.float64)
    y_a = np.asarray(y, dtype=np.float64)
    e_a = np.maximum(np.asarray(dy, dtype=np.float64), 1e-4)
    sig = max(float(sigma_hom), 0.015)
    dip4 = ((y_a >= 0.20) & (y_a / e_a >= 4.0)) | ((y_a >= 0.35) & (y_a / sig >= 4.5))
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
    half_dur = 0.5 * max(float(dur_d), 0.002)
    core_half = 0.30 * max(float(dur_d), 0.002)
    need_ng = min(max(3, int(n_nights_obs)), k_dip)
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

        in_inj_mask = np.zeros(len(t_a), dtype=bool)
        in_inj_mask[inj_idx] = True
        found = False
        for i0 in range(min(len(ti), 3)):
            t0 = float(ti[i0])
            for s_p in range(0, len(pa), 512):
                pb = pa[s_p : s_p + 512]
                ph = np.abs((((ti[None, :] - t0 + 0.5 * pb[:, None]) % pb[:, None]) - 0.5 * pb[:, None])) <= half_dur
                good = np.flatnonzero(np.sum(ph, axis=1) >= need_ng)
                for ri in good[:40]:
                    pv = float(pb[ri])
                    pha = np.abs(((t_a - t0 + 0.5 * pv) % pv) - 0.5 * pv)
                    if not np.any((pha <= core_half) & (~in_inj_mask)):
                        found = True
                        break
                if found:
                    break
            if found:
                break
        if found:
            hits += 1
    return float(hits / max(int(n_trials), 1)), int(hits)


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
