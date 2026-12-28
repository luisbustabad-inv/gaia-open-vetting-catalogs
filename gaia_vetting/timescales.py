"""Offline Gaia DR3/DR4 epochs, coordinate propagation & barycentric ``BJD_TDB`` conversions.

100% offline: uses explicit Palomar geodetic coordinates (no Astropy site-table downloads).
Covers empirical traps:
- **Trap #19**: Gaia DR4 ``ref_epoch = 2017.5`` and ``BJD_TCB - 2455197.5 -> BJD_TDB``.
- **Trap #21**: SNAD ZTF API ``"mjd"`` is mid-exposure ``HMJD_UTC`` (double-Roemer offset
  of ``260 s`` median / up to ``±492 s`` if passed to ``mjd_utc_to_bjd_tdb`` directly).
- **Trap #22**: Mixed zero-points in ``gaiadr4.vari_microlensing`` (``5197.50 d`` offset).
"""

from __future__ import annotations

import math
from typing import Any

import astropy.units as u
import numpy as np
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time
from astropy.utils import iers

GAIA_DR3_EPOCH_YEAR = 2016.0
GAIA_DR4_EPOCH_YEAR = 2017.5
J2000_EPOCH_YEAR = 2000.0
UNWISE_EPOCH_YEAR = 2010.4
J2000_MJD = 51544.5
DAYS_PER_JULIAN_YEAR = 365.25

GAIA_DR3_REF_MJD = J2000_MJD + (GAIA_DR3_EPOCH_YEAR - J2000_EPOCH_YEAR) * DAYS_PER_JULIAN_YEAR  # 57388.5
GAIA_DR4_REF_MJD = J2000_MJD + (GAIA_DR4_EPOCH_YEAR - J2000_EPOCH_YEAR) * DAYS_PER_JULIAN_YEAR  # 57936.375

# Exact mixed epoch zero-points in Gaia DR4 (difference = 5197.50 d = 14.23 yr).
GAIA_BJD_TCB_OFFSET = 2455197.5
GAIA_PARALLAX_T0_JD_OFFSET = 2450000.0

# Explicit offline Palomar Observatory location (ZTF).
PALOMAR_LOC = EarthLocation.from_geodetic(
    lon=-116.8630 * u.deg,
    lat=33.3563 * u.deg,
    height=1712.0 * u.m,
)


def epoch_year_to_mjd(epoch_year: float = GAIA_DR4_EPOCH_YEAR) -> float:
    """Convert Julian year epoch (e.g. ``2017.5`` for Gaia DR4) to MJD."""
    return J2000_MJD + (float(epoch_year) - J2000_EPOCH_YEAR) * DAYS_PER_JULIAN_YEAR


def mjd_to_epoch_year(mjd: float) -> float:
    """Convert MJD to Julian year epoch."""
    return J2000_EPOCH_YEAR + (float(mjd) - J2000_MJD) / DAYS_PER_JULIAN_YEAR


def propagate_ra_dec(
    ra_deg: Any,
    dec_deg: Any,
    pmra_masyr: Any,
    pmdec_masyr: Any,
    *,
    from_epoch_yr: float = GAIA_DR4_EPOCH_YEAR,
    to_epoch_yr: float = J2000_EPOCH_YEAR,
) -> tuple[Any, Any]:
    """Propagate ICRS coordinates linearly using Gaia PM (mas/yr); scalar or NumPy array."""
    was_scalar = all(
        np.ndim(v) == 0 for v in (ra_deg, dec_deg, pmra_masyr, pmdec_masyr, to_epoch_yr)
    )
    ra = np.asarray(ra_deg, dtype=np.float64)
    dec = np.asarray(dec_deg, dtype=np.float64)
    pmra_in = np.asarray(pmra_masyr, dtype=np.float64)
    pmdec_in = np.asarray(pmdec_masyr, dtype=np.float64)
    pmra = np.where(np.isfinite(pmra_in), pmra_in, 0.0)
    pmdec = np.where(np.isfinite(pmdec_in), pmdec_in, 0.0)
    dt_yr = np.asarray(to_epoch_yr, dtype=np.float64) - float(from_epoch_yr)
    cos_dec = np.clip(np.cos(np.radians(dec)), 1e-6, None)
    ra_out = (ra + (pmra * dt_yr) / (3_600_000.0 * cos_dec)) % 360.0
    dec_out = np.clip(dec + (pmdec * dt_yr) / 3_600_000.0, -90.0, 90.0)
    if was_scalar:
        return float(ra_out), float(dec_out)
    return ra_out, dec_out


def angular_sep_arcsec(ra1: Any, dec1: Any, ra2: Any, dec2: Any) -> Any:
    """Great-circle haversine angular separation in arcseconds (scalar or array)."""
    was_scalar = all(np.ndim(v) == 0 for v in (ra1, dec1, ra2, dec2))
    r1 = np.radians(np.asarray(ra1, dtype=np.float64))
    d1 = np.radians(np.asarray(dec1, dtype=np.float64))
    r2 = np.radians(np.asarray(ra2, dtype=np.float64))
    d2 = np.radians(np.asarray(dec2, dtype=np.float64))
    a = np.sin(0.5 * (d2 - d1)) ** 2 + np.cos(d1) * np.cos(d2) * np.sin(0.5 * (r2 - r1)) ** 2
    sep_arc = np.degrees(2.0 * np.arcsin(np.sqrt(np.clip(a, 0.0, 1.0)))) * 3600.0
    return float(sep_arc) if was_scalar else sep_arc


def mjd_utc_to_bjd_tdb(
    mjd_utc: Any,
    ra_deg: float,
    dec_deg: float,
    *,
    location: EarthLocation = PALOMAR_LOC,
) -> Any:
    """Convert topocentric observatory ``MJD_UTC`` (e.g. IRSA ZTF DR) to barycentric ``BJD_TDB``."""
    was_scalar = np.ndim(mjd_utc) == 0
    arr = np.atleast_1d(np.asarray(mjd_utc, dtype=np.float64))
    out = np.full_like(arr, np.nan, dtype=np.float64)
    ok = np.isfinite(arr)
    if np.any(ok) and math.isfinite(float(ra_deg)) and math.isfinite(float(dec_deg)):
        sc = SkyCoord(ra=float(ra_deg) * u.deg, dec=float(dec_deg) * u.deg, frame="icrs")
        with iers.conf.set_temp("auto_download", False):
            tm = Time(arr[ok], format="mjd", scale="utc", location=location)
            out[ok] = tm.tdb.jd + tm.light_travel_time(sc, kind="barycentric").to_value(u.day)
    return float(out[0]) if was_scalar else out


def hmjd_utc_to_bjd_tdb(
    hmjd_utc: Any,
    ra_deg: float,
    dec_deg: float,
    *,
    location: EarthLocation = PALOMAR_LOC,
) -> Any:
    """Convert SNAD ZTF API mid-exposure ``HMJD_UTC`` to ``BJD_TDB`` (Trap #21).

    Subtracts the heliocentric light-travel time in ``UTC`` first to recover true
    topocentric ``MJD_UTC``, then adds the exact barycentric light-travel time in ``TDB``.
    """
    was_scalar = np.ndim(hmjd_utc) == 0
    arr = np.atleast_1d(np.asarray(hmjd_utc, dtype=np.float64))
    out = np.full_like(arr, np.nan, dtype=np.float64)
    ok = np.isfinite(arr)
    if np.any(ok) and math.isfinite(float(ra_deg)) and math.isfinite(float(dec_deg)):
        sc = SkyCoord(ra=float(ra_deg) * u.deg, dec=float(dec_deg) * u.deg, frame="icrs")
        with iers.conf.set_temp("auto_download", False):
            tm_approx = Time(arr[ok], format="mjd", scale="utc", location=location)
            ltt_helio0 = tm_approx.light_travel_time(sc, kind="heliocentric").to_value(u.day)
            tm_obs = Time(arr[ok] - ltt_helio0, format="mjd", scale="utc", location=location)
            out[ok] = tm_obs.tdb.jd + tm_obs.light_travel_time(sc, kind="barycentric").to_value(u.day)
    return float(out[0]) if was_scalar else out


def gaia_tcb_offset_to_bjd_tdb(
    t_rel_d: Any,
    *,
    jd_offset: float = GAIA_BJD_TCB_OFFSET,
) -> float:
    """Convert Gaia ``BJD_TCB - jd_offset`` (default ``2455197.5``) to full ``BJD_TDB``."""
    try:
        v = float(t_rel_d)
    except (TypeError, ValueError):
        return float("nan")
    if not math.isfinite(v):
        return float("nan")
    return float(Time(float(jd_offset) + v, format="jd", scale="tcb").tdb.jd)


def gaia_microlens_t0_par_to_bjd_tdb(t0_par_d: Any) -> float:
    """Convert ``paczynski2_t0_parallax`` (``JD_TCB - 2450000.0``) to ``BJD_TDB`` (Trap #22)."""
    return gaia_tcb_offset_to_bjd_tdb(t0_par_d, jd_offset=GAIA_PARALLAX_T0_JD_OFFSET)
