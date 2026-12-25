"""Core math, time-scale conversions, forced/blind engines & blind classifier for Color #20 (Gaia DR4 Exoplanets).

Audits 100% of ``gaiadr4.gaia_exoplanet_candidates`` (9,595 candidate rows across 9,581 unique hosts,
containing 100% of the 1,007 ``gaiadr4.vari_planetary_transit`` rows) using:
- Exact Gaia DR4 reference epoch (``ref_epoch = 2017.5``, ``MJD = 57936.875``) coordinate propagation.
- Exact ``TCB -> BJD_TDB`` conversion for Gaia ``transit_reference_time`` (``BJD_TCB - 2455197.5``)
  and Palomar ``MJD_UTC -> BJD_TDB`` conversion for ZTF DR photometry.
- **Trap #19**: ``gaiadr4.vari_planetary_transit`` omits the ``comments`` column from
  ``gaiadr4.gaia_exoplanet_candidates`` (87 ``REJECTED`` transits, 27 ``SB2``/``SB2?``, 3 ``SPURIOUS``,
  2 ``DIB``/``SIB``) and overlaps ``gaiadr4.vari_eclipsing_binary`` (21 unique hosts).
- DR3-vs-DR4 split-ID self-match exclusion in ``<= 30"`` IRSA neighbor cones.
- Engine A: Forced phase-folded transit validation with linear-drift phase search, odd/even depth test,
  secondary-eclipse scan, g-vs-r chromaticity test, and out-of-transit ellipsoidal modulation check.
- Engine B: Blind homoscedastic ``BLS`` (``0.25-30.0 d``) with ``P/k`` submultiple resolver & Trap #17/#18.
- Engine C: Blind ``RFFT+LS`` rotational/ellipsoidal/pulsational search (``[0.0333, 48.0] c/d``) with
  Trap #14+#15 ``k +/- m/P_syn`` lunar-beat forest masking & out-of-band diurnal-beat check.

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import math
import re
from typing import Any

import astropy.units as u
import numpy as np
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time
from astropy.timeseries import BoxLeastSquares, LombScargle

SAFE_NA_VALUES: list[str] = ["", "null", "NULL", "nan", "NaN"]

GAIA_DR4_EPOCH_YEAR = 2017.5
GAIA_DR3_EPOCH_YEAR = 2016.0
J2000_EPOCH_YEAR = 2000.0
J2000_MJD = 51544.5
GAIA_BJD_ZERO = 2455197.5
SIDEREAL_FREQ_INV_DAY = 1.002737909350795
SYNODIC_MONTH_D = 29.530588

PALOMAR_LOC = EarthLocation.from_geodetic(
    lon=-116.8630 * u.deg, lat=33.3563 * u.deg, height=1712.0 * u.m
)

BUCKET_VALIDATED_EXOPLANET = "CONFIRMED_OR_ZTF_VALIDATED_EXOPLANET_CANDIDATE"
BUCKET_UNRESOLVED_CAND = "UNRESOLVED_ASTROMETRIC_OR_SHALLOW_TRANSIT_CANDIDATE"
BUCKET_EB_TRIPLE_OR_MIMIC = "ECLIPSING_BINARY_HIERARCHICAL_TRIPLE_OR_STELLAR_MIMIC"
BUCKET_GAIA_REJ_ALIAS_OR_HALO = "GAIA_REJECTED_SB2_ALIAS_OR_HALO_FALSE_POSITIVE"
BUCKET_SOUTH_LOWZTF_OR_BRIGHT = "SOUTHERN_SKY_LOW_ZTF_OR_SATURATED_BRIGHT_HOST"

ALL_BUCKETS: tuple[str, ...] = (
    BUCKET_VALIDATED_EXOPLANET,
    BUCKET_UNRESOLVED_CAND,
    BUCKET_EB_TRIPLE_OR_MIMIC,
    BUCKET_GAIA_REJ_ALIAS_OR_HALO,
    BUCKET_SOUTH_LOWZTF_OR_BRIGHT,
)

# Trap #19: Veto tokens embedded in gaiadr4.gaia_exoplanet_candidates.comments.
_TRAP19_VETO_TOKENS: tuple[str, ...] = ("REJECTED", "SB2?", "SB2", "SPURIOUS", "DIB", "SIB")
_TOKEN_SPLIT_RE = re.compile(r"[;,\s]+")


def _to_float(val: Any) -> float:
    if val is None:
        return float("nan")
    if isinstance(val, (bool, np.bool_)):
        return float("nan")
    try:
        x = float(val)
    except (TypeError, ValueError):
        return float("nan")
    return x if math.isfinite(x) else float("nan")


def _is_true(val: Any) -> bool:
    if isinstance(val, (bool, np.bool_)):
        return bool(val)
    s = str(val).strip().lower()
    return s in ("true", "1", "1.0", "yes")


def epoch_year_to_mjd(epoch_year: float = GAIA_DR4_EPOCH_YEAR) -> float:
    """Convert Julian year epoch (e.g. ``2017.5`` for Gaia DR4) to MJD."""
    return J2000_MJD + (float(epoch_year) - J2000_EPOCH_YEAR) * 365.25


def propagate_ra_dec(
    ra_deg: Any,
    dec_deg: Any,
    pmra_masyr: Any,
    pmdec_masyr: Any,
    *,
    from_epoch_yr: float = GAIA_DR4_EPOCH_YEAR,
    to_epoch_yr: float = J2000_EPOCH_YEAR,
) -> tuple[float, float]:
    """Propagate ICRS coordinates from ``from_epoch_yr`` to ``to_epoch_yr`` using Gaia PM."""
    ra = float(ra_deg)
    dec = float(dec_deg)
    pmra = _to_float(pmra_masyr)
    pmdec = _to_float(pmdec_masyr)
    if not (math.isfinite(pmra) and math.isfinite(pmdec)):
        return ra, dec
    dt_yr = float(to_epoch_yr) - float(from_epoch_yr)
    cos_dec = max(math.cos(math.radians(dec)), 1e-6)
    ra_out = (ra + (pmra * dt_yr) / (3_600_000.0 * cos_dec)) % 360.0
    dec_out = max(-90.0, min(90.0, dec + (pmdec * dt_yr) / 3_600_000.0))
    return float(ra_out), float(dec_out)


def angular_sep_arcsec(ra1: Any, dec1: Any, ra2: Any, dec2: Any) -> Any:
    """Great-circle haversine angular separation in arcseconds (scalar or array)."""
    was_scalar = np.ndim(ra1) == 0 and np.ndim(ra2) == 0
    r1 = np.radians(np.asarray(ra1, dtype=np.float64))
    d1 = np.radians(np.asarray(dec1, dtype=np.float64))
    r2 = np.radians(np.asarray(ra2, dtype=np.float64))
    d2 = np.radians(np.asarray(dec2, dtype=np.float64))
    a = np.sin(0.5 * (d2 - d1)) ** 2 + np.cos(d1) * np.cos(d2) * np.sin(0.5 * (r2 - r1)) ** 2
    sep_deg = np.degrees(2.0 * np.arcsin(np.sqrt(np.clip(a, 0.0, 1.0))))
    sep_arc = sep_deg * 3600.0
    return float(sep_arc) if was_scalar else sep_arc


def is_self_match_dr3_neighbor(
    sid0: str,
    g0: float,
    nb_sid: str,
    nb_g: float,
    sep_arcsec_2016: float,
) -> bool:
    """Return True if a DR3 neighbor row is the DR4 target itself (handles split/re-ID'd sources)."""
    if str(nb_sid).strip() == str(sid0).strip():
        return True
    if math.isfinite(sep_arcsec_2016) and sep_arcsec_2016 <= 0.35:
        if not (math.isfinite(g0) and math.isfinite(nb_g)) or abs(nb_g - g0) <= 0.60:
            return True
    return False


def classify_bright_halo_contamination(target_gmag: float, nb_sep_arcsec: float, nb_gmag: float) -> str:
    """Canonical Trap #5 PSF-blend and bright-star halo-glare classifier (``<= 30"``)."""
    sep = _to_float(nb_sep_arcsec)
    tg = _to_float(target_gmag)
    ng = _to_float(nb_gmag)
    if not (math.isfinite(sep) and math.isfinite(tg) and math.isfinite(ng)):
        return "CLEAN"
    dg = tg - ng
    if sep <= 2.5:
        return "GAIA_NEIGHBOR_BLEND_2P5ARC"
    if sep <= 6.0 and ng <= tg + 1.0:
        return "GAIA_WING_BLEND_6ARC"
    if sep <= 12.0 and ng <= 14.5 and dg >= 3.0:
        return "BRIGHT_STAR_HALO_GLARE_30ARC"
    if sep <= 20.0 and ng <= 12.5 and dg >= 4.0:
        return "BRIGHT_STAR_HALO_GLARE_30ARC"
    if sep <= 30.0 and ng <= 10.5 and dg >= 5.0:
        return "BRIGHT_STAR_HALO_GLARE_30ARC"
    return "CLEAN"


def classify_vsx_provenance(vsx_name: Any) -> str:
    """Separate unvetted VSX Gaia auto-copies from independent human/survey entries (Trap #8)."""
    s = "" if vsx_name is None else str(vsx_name).strip()
    if not s or s.lower() == "nan":
        return "NOT_IN_VSX"
    if s.startswith("Gaia DR3") or s.startswith("Gaia DR2") or s.startswith("Gaia DR4"):
        return "VSX_GAIA_AUTO"
    return "VSX_INDEPENDENT"


def parse_dr4_comment_veto(comments: Any) -> tuple[bool, str]:
    """Trap #19 parser for ``gaiadr4.gaia_exoplanet_candidates.comments``.

    Returns ``(is_vetoed, primary_tag)``. Flags ``REJECTED``, ``SB2``, ``SB2?``, ``SPURIOUS``,
    ``DIB``, and ``SIB``; leaves ``REVIEW``, ``SB1``, and cross-table ``Gaia-*`` IDs unvetoed.
    """
    if comments is None:
        return False, ""
    raw = str(comments).strip()
    if not raw or raw.lower() == "nan":
        return False, ""
    tokens = [t.strip().upper() for t in _TOKEN_SPLIT_RE.split(raw) if t.strip()]
    for veto_tok in _TRAP19_VETO_TOKENS:
        if veto_tok in tokens:
            return True, veto_tok
    return False, ""


def gaia_tref_tcb_to_bjd_tdb(tref_rel_d: Any) -> float:
    """Convert Gaia ``transit_reference_time`` (``BJD_TCB - 2455197.5``) to full ``BJD_TDB``."""
    v = _to_float(tref_rel_d)
    if not math.isfinite(v):
        return float("nan")
    t_tcb = Time(GAIA_BJD_ZERO + v, format="jd", scale="tcb")
    return float(t_tcb.tdb.jd)


def mjd_to_bjd_tdb(mjd_utc: Any, ra_deg: float, dec_deg: float) -> Any:
    """Convert Palomar ZTF ``MJD_UTC`` scalar or array to barycentric ``BJD_TDB``."""
    was_scalar = np.ndim(mjd_utc) == 0
    arr = np.atleast_1d(np.asarray(mjd_utc, dtype=np.float64))
    sc = SkyCoord(ra=float(ra_deg) * u.deg, dec=float(dec_deg) * u.deg, frame="icrs")
    tm = Time(arr, format="mjd", scale="utc", location=PALOMAR_LOC)
    ltt = tm.light_travel_time(sc, kind="barycentric")
    bjd = tm.tdb.jd + ltt.to_value(u.day)
    return float(bjd[0]) if was_scalar else bjd


def compute_trimmed_chi2_red(y_rel: np.ndarray, dy: np.ndarray, n_trim: int = 2) -> float:
    """Trap #2 trimmed reduced chi-squared dropping the ``n_trim`` largest squared residuals."""
    y_a = np.asarray(y_rel, dtype=np.float64)
    e_a = np.maximum(np.asarray(dy, dtype=np.float64), 1e-4)
    n = len(y_a)
    if n <= max(2, int(n_trim) + 1):
        return float("nan")
    med_y = float(np.median(y_a))
    chi2_i = ((y_a - med_y) / e_a) ** 2
    s = np.sort(chi2_i)
    keep = s[: n - int(n_trim)] if int(n_trim) > 0 else s
    return float(np.sum(keep) / max(1, len(keep) - 1))


# ---------------------------------------------------------------------------
# Alias masks (Trap #14, Trap #15, and diurnal-only guard for P/k)
# ---------------------------------------------------------------------------
def _merge_intervals(raw: list[tuple[float, float]]) -> tuple[np.ndarray, np.ndarray]:
    if not raw:
        return np.array([], dtype=np.float64), np.array([], dtype=np.float64)
    s = sorted(raw)
    merged: list[tuple[float, float]] = [s[0]]
    for lo, hi in s[1:]:
        if lo <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], hi))
        else:
            merged.append((lo, hi))
    return (
        np.array([x[0] for x in merged], dtype=np.float64),
        np.array([x[1] for x in merged], dtype=np.float64),
    )


def _in_merged_intervals(f_arr: np.ndarray, lo_arr: np.ndarray, hi_arr: np.ndarray) -> np.ndarray:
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


def _build_orbital_alias_intervals() -> tuple[np.ndarray, np.ndarray]:
    raw: list[tuple[float, float]] = [
        (0.5 - 0.015, 0.5 + 0.015),
        (0.5 * SIDEREAL_FREQ_INV_DAY - 0.015, 0.5 * SIDEREAL_FREQ_INV_DAY + 0.015),
    ]
    for k in range(1, 49):
        tol = 0.025 if k <= 4 else 0.010
        raw.append((float(k) - tol, float(k) + tol))
        raw.append((k * SIDEREAL_FREQ_INV_DAY - tol, k * SIDEREAL_FREQ_INV_DAY + tol))
    for q in range(2, 31):
        val = 1.0 / q
        tol = 0.005 if q <= 5 else (0.003 if q <= 10 else 0.002)
        raw.append((val - tol, val + tol))
        raw.append((val * SIDEREAL_FREQ_INV_DAY - tol, val * SIDEREAL_FREQ_INV_DAY + tol))
    for q in range(2, 7):
        for p_num in range(1, 6 * q + 1):
            if math.gcd(p_num, q) != 1:
                continue
            val = p_num / q
            if 0.04 <= val <= 48.0:
                raw.append((val - 0.0045, val + 0.0045))
                raw.append((val * SIDEREAL_FREQ_INV_DAY - 0.0045, val * SIDEREAL_FREQ_INV_DAY + 0.0045))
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
            for base in (float(k), k * SIDEREAL_FREQ_INV_DAY):
                raw.append((base - m * lunar_f - 0.0065, base - m * lunar_f + 0.0065))
                raw.append((base + m * lunar_f - 0.0065, base + m * lunar_f + 0.0065))
    return _merge_intervals(raw)


def _build_longp_alias_intervals() -> tuple[np.ndarray, np.ndarray]:
    raw: list[tuple[float, float]] = []
    for q in range(1, 31):
        val = 1.0 / q
        tol = 0.025 if q == 1 else (0.005 if q <= 5 else (0.002 if q <= 10 else 0.0006))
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
        raw.append((k * lunar_f - 0.0010, k * lunar_f + 0.0010))
        raw.append((1.0 - k * lunar_f - 0.0055, 1.0 - k * lunar_f + 0.0055))
        raw.append((SIDEREAL_FREQ_INV_DAY - k * lunar_f - 0.0055, SIDEREAL_FREQ_INV_DAY - k * lunar_f + 0.0055))
    return _merge_intervals(raw)


_ORB_LO, _ORB_HI = _build_orbital_alias_intervals()
_LONGP_F_LO, _LONGP_F_HI = _build_longp_alias_intervals()


def _is_diurnal_integer_alias(freqs_cd: Any) -> Any:
    """Mask only 0.5 c/d and integer solar/sidereal harmonics (no lunar sidebands)."""
    was_scalar = np.ndim(freqs_cd) == 0
    f = np.atleast_1d(np.asarray(freqs_cd, dtype=np.float64))
    bad = ~np.isfinite(f) | (f <= 0.0)
    bad |= (np.abs(f - 0.5) <= 0.015) | (np.abs(f - 0.5 * SIDEREAL_FREQ_INV_DAY) <= 0.015)
    for k in range(1, 49):
        tol = 0.025 if k <= 4 else 0.010
        bad |= (np.abs(f - float(k)) <= tol) | (np.abs(f - k * SIDEREAL_FREQ_INV_DAY) <= tol)
    return bool(bad[0]) if was_scalar else bad


def is_orbital_alias(freqs_cd: Any) -> Any:
    """Mask diurnal, rational, and Trap #14 + #15 ``k +/- m/P_syn`` lunar-beat aliases."""
    was_scalar = np.ndim(freqs_cd) == 0
    f = np.asarray(freqs_cd, dtype=np.float64)
    bad = _in_merged_intervals(f, _ORB_LO, _ORB_HI)
    return bool(bad) if was_scalar else bad


def is_extended_long_period_alias(periods_d: Any) -> Any:
    """Mask long-period (``1-30 d``) diurnal, rational, and fortnightly lunar aliases (Trap #14)."""
    was_scalar = np.ndim(periods_d) == 0
    p = np.atleast_1d(np.asarray(periods_d, dtype=np.float64))
    with np.errstate(divide="ignore", invalid="ignore"):
        f = np.where(np.isfinite(p) & (p > 0.0), 1.0 / p, -1.0)
    bad = _in_merged_intervals(f, _LONGP_F_LO, _LONGP_F_HI)
    return bool(bad[0]) if was_scalar else bad


def periods_agree_with_alias(p1: float, p2: float, tol: float = 0.025) -> bool:
    """Return True if two periods match at 1x, 2x, 0.5x, or +/- 1, 2 diurnal/sidereal beats."""
    if not (math.isfinite(p1) and math.isfinite(p2) and p1 > 0 and p2 > 0):
        return False
    for r in (1.0, 2.0, 0.5):
        if abs(p1 / p2 - r) / r <= tol:
            return True
    df = abs(1.0 / p1 - 1.0 / p2)
    return any(abs(df - k) <= 0.035 or abs(df - k * SIDEREAL_FREQ_INV_DAY) <= 0.035 for k in (1.0, 2.0))


def compare_gaia_ztf_periods(p_gaia_d: Any, p_ztf_d: Any, tol: float = 0.03) -> str:
    """Compare a Gaia orbital/transit period against a blind ZTF period (Trap #16)."""
    pg = _to_float(p_gaia_d)
    pz = _to_float(p_ztf_d)
    if not (math.isfinite(pg) and pg > 0.0 and math.isfinite(pz) and pz > 0.0):
        return "NO_PERIOD_PAIR"
    rat = pz / pg
    if abs(rat - 1.0) <= tol:
        return "EXACT_1X_MATCH"
    if abs(rat - 2.0) <= 2.0 * tol or abs(rat - 0.5) <= 0.5 * tol:
        return "HALF_OR_2X_HARMONIC"
    df = abs(1.0 / pz - 1.0 / pg)
    if any(abs(df - k) <= 0.03 or abs(df - k * SIDEREAL_FREQ_INV_DAY) <= 0.03 for k in (1.0, 2.0)):
        return "ALIAS_MATCH"
    return "INCOMPATIBLE_HIERARCHICAL_TRIPLE"


def audit_dip5_dither_consistency(t: np.ndarray, y: np.ndarray, dy: np.ndarray) -> tuple[int, int]:
    """Trap #17: count back-to-back ``<= 4 min`` dither dropouts and ``<= 30 min`` confirmations."""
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


# ---------------------------------------------------------------------------
# Engine A: Forced Gaia DR4/DR3 Planetary Transit Validation in ZTF BJD_TDB
# ---------------------------------------------------------------------------
def _fit_two_harmonic_amp(t: np.ndarray, y: np.ndarray, sigma: float, period_d: float) -> tuple[float, float]:
    """Return ``(amp_2harm_mag, lono_log10_fap)`` for orbital period ``period_d``."""
    if len(t) < 25 or not (math.isfinite(period_d) and period_d > 0.0):
        return float("nan"), float("nan")
    w = 2.0 * math.pi / float(period_d)
    wt = w * (t - t[0])
    X = np.column_stack([np.ones_like(wt), np.cos(wt), np.sin(wt), np.cos(2.0 * wt), np.sin(2.0 * wt)])
    try:
        beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    except np.linalg.LinAlgError:
        return float("nan"), float("nan")
    model = X @ beta
    amp = 0.5 * float(np.max(model) - np.min(model))
    resid = y - model
    sig = max(float(sigma), 1e-4)
    chi2_0 = float(np.sum(((y - np.median(y)) / sig) ** 2))
    chi2_1 = float(np.sum((resid / sig) ** 2))
    dchi2 = max(0.0, chi2_0 - chi2_1)
    # Approximate log10 FAP using chi2(df=4) tail survival ~ exp(-dchi2/2) * (1 + dchi2/2)
    fap_log10 = float(max(-300.0, (-0.5 * dchi2 + math.log(max(1.0 + 0.5 * dchi2, 1.0))) / math.log(10.0)))
    if fap_log10 > -5.0 or not math.isfinite(amp):
        return float(amp), float(fap_log10)

    # Leave-One-Night-Out check (drop night contributing most to dchi2 reduction).
    nights = np.floor(t).astype(np.int64)
    u_ng, inv = np.unique(nights, return_inverse=True)
    if len(u_ng) < 4:
        return float(amp), float("nan")
    contrib = ((y - np.median(y)) / sig) ** 2 - (resid / sig) ** 2
    night_sum = np.bincount(inv, weights=contrib, minlength=len(u_ng))
    drop_ng = u_ng[int(np.argmax(night_sum))]
    keep = nights != drop_ng
    if int(np.sum(keep)) < 20:
        return float(amp), float("nan")
    try:
        b2, _, _, _ = np.linalg.lstsq(X[keep], y[keep], rcond=None)
    except np.linalg.LinAlgError:
        return float(amp), float("nan")
    r2 = y[keep] - (X[keep] @ b2)
    dchi2_l = max(0.0, float(np.sum(((y[keep] - np.median(y[keep])) / sig) ** 2) - np.sum((r2 / sig) ** 2)))
    lono_log10 = float(max(-300.0, (-0.5 * dchi2_l + math.log(max(1.0 + 0.5 * dchi2_l, 1.0))) / math.log(10.0)))
    return float(amp), float(lono_log10)


def audit_forced_gaia_transit(
    t_bjd_tdb: np.ndarray,
    y_rel: np.ndarray,
    dy: np.ndarray,
    is_g: np.ndarray,
    is_r: np.ndarray,
    p_tr_d: float,
    t0_bjd_tdb: float,
    dur_d: float,
    gaia_depth_mmag: float = float("nan"),
) -> dict[str, Any]:
    """Forced phase-folded validation of a Gaia DR4/DR3 transit in ZTF ``BJD_TDB`` photometry."""
    empty: dict[str, Any] = {
        "forced_depth_mmag": float("nan"),
        "forced_depth_err_mmag": float("nan"),
        "forced_snr": float("nan"),
        "forced_lono_snr": float("nan"),
        "forced_n_in": 0,
        "forced_n_in_g": 0,
        "forced_n_in_r": 0,
        "forced_n_nights": 0,
        "forced_best_t0_bjd_tdb": float("nan"),
        "forced_dt0_shift_d": float("nan"),
        "forced_depth_g_mmag": float("nan"),
        "forced_depth_r_mmag": float("nan"),
        "forced_chrom_snr": float("nan"),
        "forced_odd_depth_mmag": float("nan"),
        "forced_even_depth_mmag": float("nan"),
        "forced_oddeven_snr": float("nan"),
        "forced_sec_depth_mmag": float("nan"),
        "forced_sec_snr": float("nan"),
        "forced_oot_ellip_amp_mmag": float("nan"),
        "forced_oot_lono_log10_fap": float("nan"),
        "forced_depth_ratio_ztf_gaia": float("nan"),
    }
    if not (math.isfinite(p_tr_d) and p_tr_d > 0.0 and math.isfinite(t0_bjd_tdb) and len(t_bjd_tdb) >= 20):
        return empty
    dur = max(_to_float(dur_d) if math.isfinite(_to_float(dur_d)) else 0.04 * p_tr_d, 0.008)
    dur = min(dur, 0.25 * p_tr_d)
    half_dur = 0.5 * dur

    t = np.asarray(t_bjd_tdb, dtype=np.float64)
    y = np.asarray(y_rel, dtype=np.float64)
    e = np.maximum(np.asarray(dy, dtype=np.float64), 0.003)
    sig_hom = max(float(np.median(e)), 0.005)
    g_m = np.asarray(is_g, dtype=bool)
    r_m = np.asarray(is_r, dtype=bool)
    nights = np.floor(t).astype(np.int64)

    # Scan 25 small linear-drift shifts around t0_bjd_tdb to absorb 2017.5 -> 2021 ephemeris drift.
    max_shift = max(0.35 * dur, min(0.025 * p_tr_d, 0.08))
    shifts = np.linspace(-max_shift, max_shift, 25)
    best_snr = -1e9
    best_dt = 0.0
    best_in = np.zeros(len(t), dtype=bool)
    for dt_s in shifts:
        ph = ((t - (t0_bjd_tdb + dt_s) + 0.5 * p_tr_d) % p_tr_d) - 0.5 * p_tr_d
        in_m = np.abs(ph) <= half_dur
        n_in = int(np.sum(in_m))
        if n_in < 2:
            continue
        oot_m = np.abs(ph) > 0.75 * dur
        if int(np.sum(oot_m)) < 10:
            continue
        # Homoscedastic depth in mag (positive = dimming).
        dep = float(np.median(y[in_m]) - np.median(y[oot_m])) if n_in >= 5 else float(np.mean(y[in_m]) - np.median(y[oot_m]))
        err = sig_hom * math.sqrt(1.0 / n_in + 1.0 / int(np.sum(oot_m)))
        snr = dep / max(err, 1e-6)
        if snr > best_snr:
            best_snr = snr
            best_dt = float(dt_s)
            best_in = in_m

    if best_snr <= -1e8:
        # Fallback to zero-shift evaluation so stats are still reported.
        ph0 = ((t - t0_bjd_tdb + 0.5 * p_tr_d) % p_tr_d) - 0.5 * p_tr_d
        best_in = np.abs(ph0) <= half_dur
        best_dt = 0.0

    t0_best = float(t0_bjd_tdb + best_dt)
    ph = ((t - t0_best + 0.5 * p_tr_d) % p_tr_d) - 0.5 * p_tr_d
    oot_m = np.abs(ph) > 0.75 * dur
    n_in = int(np.sum(best_in))
    n_oot = int(np.sum(oot_m))
    if n_in == 0 or n_oot < 10:
        return empty

    oot_med = float(np.median(y[oot_m]))
    oot_mad = float(np.median(np.abs(y[oot_m] - oot_med))) * 1.4826
    sig_eff = max(sig_hom, oot_mad, 0.004)

    dep_mag = float(np.mean(np.clip(y[best_in] - oot_med, -0.5, 4.0)))
    err_mag = sig_eff * math.sqrt(1.0 / n_in + 1.0 / n_oot)
    snr_val = dep_mag / max(err_mag, 1e-6)

    # Leave-One-Night-Out SNR (drop the single night contributing most positive depth sum).
    ng_in = nights[best_in]
    u_ng_in = np.unique(ng_in)
    n_ng = int(len(u_ng_in))
    lono_snr = 0.0
    if n_ng >= 2:
        y_in_rel = np.clip(y[best_in] - oot_med, -0.5, 4.0)
        worst_sum = -1e9
        drop_ng = u_ng_in[0]
        for ng_v in u_ng_in:
            sv = float(np.sum(y_in_rel[ng_in == ng_v]))
            if sv > worst_sum:
                worst_sum = sv
                drop_ng = ng_v
        keep_in = best_in & (nights != drop_ng)
        n_ik = int(np.sum(keep_in))
        if n_ik >= 1:
            dep_k = float(np.mean(np.clip(y[keep_in] - oot_med, -0.5, 4.0)))
            err_k = sig_eff * math.sqrt(1.0 / n_ik + 1.0 / n_oot)
            lono_snr = dep_k / max(err_k, 1e-6)

    # Band chromaticity test (zg vs zr).
    ig = best_in & g_m
    ir = best_in & r_m
    n_ig, n_ir = int(np.sum(ig)), int(np.sum(ir))
    dep_g = float(np.mean(np.clip(y[ig] - oot_med, -0.5, 4.0))) if n_ig >= 2 else float("nan")
    dep_r = float(np.mean(np.clip(y[ir] - oot_med, -0.5, 4.0))) if n_ir >= 2 else float("nan")
    chrom_snr = float("nan")
    if math.isfinite(dep_g) and math.isfinite(dep_r):
        err_gr = sig_eff * math.sqrt(1.0 / n_ig + 1.0 / n_ir)
        chrom_snr = abs(dep_g - dep_r) / max(err_gr, 1e-6)

    # Odd vs even transit depth test (catches 2x-period EBs with unequal primary/secondary!).
    epoch_idx = np.rint((t[best_in] - t0_best) / p_tr_d).astype(np.int64)
    odd_vals = np.clip(y[best_in][np.abs(epoch_idx) % 2 == 1] - oot_med, -0.5, 4.0)
    even_vals = np.clip(y[best_in][np.abs(epoch_idx) % 2 == 0] - oot_med, -0.5, 4.0)
    dep_odd = float(np.mean(odd_vals)) if len(odd_vals) >= 2 else float("nan")
    dep_even = float(np.mean(even_vals)) if len(even_vals) >= 2 else float("nan")
    oe_snr = float("nan")
    if math.isfinite(dep_odd) and math.isfinite(dep_even):
        err_oe = sig_eff * math.sqrt(1.0 / len(odd_vals) + 1.0 / len(even_vals))
        oe_snr = abs(dep_odd - dep_even) / max(err_oe, 1e-6)

    # Secondary eclipse scan across orbital phases [0.15, 0.85] using median + LONO
    # (prevents a single noisy night across 36 trial phases from mimicking a secondary eclipse).
    ph01 = ((t - t0_best) / p_tr_d) % 1.0
    sec_best_snr = 0.0
    sec_best_dep = 0.0
    half_ph = half_dur / p_tr_d
    for pc in np.linspace(0.15, 0.85, 36):
        sec_m = np.abs(((ph01 - pc + 0.5) % 1.0) - 0.5) <= half_ph
        n_s = int(np.sum(sec_m))
        if n_s < 4:
            continue
        ng_s = nights[sec_m]
        u_ngs = np.unique(ng_s)
        if len(u_ngs) < 2:
            continue
        yr_s = np.clip(y[sec_m] - oot_med, -0.5, 4.0)
        worst_s = -1e9
        drop_ns = u_ngs[0]
        for nv in u_ngs:
            sv = float(np.sum(yr_s[ng_s == nv]))
            if sv > worst_s:
                worst_s = sv
                drop_ns = nv
        keep_s = sec_m & (nights != drop_ns)
        n_ks = int(np.sum(keep_s))
        if n_ks < 2:
            continue
        ds = float(np.median(np.clip(y[keep_s] - oot_med, -0.5, 4.0)))
        es = sig_eff * math.sqrt(1.0 / n_ks + 1.0 / n_oot)
        ss = ds / max(es, 1e-6)
        if ss > sec_best_snr:
            sec_best_snr = ss
            sec_best_dep = ds

    # Out-of-transit ellipsoidal modulation check at P_orb = p_tr_d.
    oot_amp, oot_lono = _fit_two_harmonic_amp(t[oot_m], y[oot_m], sig_eff, p_tr_d)

    g_dep = _to_float(gaia_depth_mmag)
    dep_ratio = (dep_mag * 1000.0) / g_dep if (math.isfinite(g_dep) and g_dep > 0.5) else float("nan")

    return {
        "forced_depth_mmag": float(dep_mag * 1000.0),
        "forced_depth_err_mmag": float(err_mag * 1000.0),
        "forced_snr": float(snr_val),
        "forced_lono_snr": float(lono_snr),
        "forced_n_in": int(n_in),
        "forced_n_in_g": int(n_ig),
        "forced_n_in_r": int(n_ir),
        "forced_n_nights": int(n_ng),
        "forced_best_t0_bjd_tdb": float(t0_best),
        "forced_dt0_shift_d": float(best_dt),
        "forced_depth_g_mmag": float(dep_g * 1000.0) if math.isfinite(dep_g) else float("nan"),
        "forced_depth_r_mmag": float(dep_r * 1000.0) if math.isfinite(dep_r) else float("nan"),
        "forced_chrom_snr": float(chrom_snr),
        "forced_odd_depth_mmag": float(dep_odd * 1000.0) if math.isfinite(dep_odd) else float("nan"),
        "forced_even_depth_mmag": float(dep_even * 1000.0) if math.isfinite(dep_even) else float("nan"),
        "forced_oddeven_snr": float(oe_snr),
        "forced_sec_depth_mmag": float(sec_best_dep * 1000.0),
        "forced_sec_snr": float(sec_best_snr),
        "forced_oot_ellip_amp_mmag": float(oot_amp * 1000.0) if math.isfinite(oot_amp) else float("nan"),
        "forced_oot_lono_log10_fap": float(oot_lono),
        "forced_depth_ratio_ztf_gaia": float(dep_ratio),
    }


# ---------------------------------------------------------------------------
# Engine B (Blind BLS + P/k + Trap #18) & Engine C (Blind RFFT+LS)
# ---------------------------------------------------------------------------
def _eval_bls_candidate(
    t: np.ndarray,
    y_clip: np.ndarray,
    is_g: np.ndarray,
    is_r: np.ndarray,
    sigma_hom: float,
    period_d: float,
    t0_mjd: float,
    dur_d: float,
    *,
    flat_floor_abs: float = 0.04,
) -> tuple[float, int, int, int, int, int, float]:
    ph = ((t - t0_mjd + 0.5 * period_d) % period_d) - 0.5 * period_d
    in_m = np.abs(ph) <= 0.5 * dur_d
    oot_m = ~in_m
    n_in = int(np.sum(in_m))
    n_oot = int(np.sum(oot_m))
    if n_in < 2 or n_oot < 10:
        return 0.0, n_in, 0, 0, 0, 0, 0.0
    oot_med = float(np.median(y_clip[oot_m]))
    dep = float(np.mean(y_clip[in_m]) - oot_med)
    n_ig = int(np.sum(in_m & is_g))
    n_ir = int(np.sum(in_m & is_r))
    nights = np.floor(t[in_m]).astype(np.int64)
    u_ng = np.unique(nights)
    n_ng = int(len(u_ng))
    core_m = np.abs(ph) <= 0.30 * dur_d
    flat_thr = max(float(flat_floor_abs), 0.25 * max(dep, 0.0))
    n_fl = int(np.sum(core_m & ((y_clip - oot_med) < flat_thr)))

    s_lono = 0.0
    if n_ng >= 2 and dep > 0.0:
        sig = max(float(sigma_hom), 0.004)
        vals = y_clip[in_m] - oot_med
        worst_sum = -1e9
        drop_ng = u_ng[0]
        for ng_v in u_ng:
            sv = float(np.sum(vals[nights == ng_v]))
            if sv > worst_sum:
                worst_sum = sv
                drop_ng = ng_v
        keep = nights != drop_ng
        nk = int(np.sum(keep))
        if nk >= 1:
            dk = float(np.mean(vals[keep]))
            ek = sig * math.sqrt(1.0 / nk + 1.0 / n_oot)
            s_lono = max(0.0, dk / max(ek, 1e-6))
    return float(dep), n_in, n_ig, n_ir, n_ng, n_fl, float(s_lono)


def _select_best_bls(
    t: np.ndarray,
    y_clip: np.ndarray,
    is_g: np.ndarray,
    is_r: np.ndarray,
    sigma_hom: float,
    res: Any,
    *,
    min_df: float = 0.005,
    top_k: int = 5,
    flat_floor_abs: float = 0.04,
) -> tuple[float, float, float, float, int, int, int, int, int, float] | None:
    p_arr = np.asarray(res.period, dtype=np.float64)
    pow_arr = np.asarray(res.power, dtype=np.float64)
    t0_arr = np.asarray(res.transit_time, dtype=np.float64)
    dur_arr = np.asarray(res.duration, dtype=np.float64)
    ok = np.isfinite(p_arr) & np.isfinite(pow_arr) & (pow_arr > 0.0)
    if not np.any(ok):
        return None
    p_arr, pow_arr, t0_arr, dur_arr = p_arr[ok], pow_arr[ok], t0_arr[ok], dur_arr[ok]
    f_arr = 1.0 / p_arr
    order = np.argsort(pow_arr)[::-1]
    picked_f: list[float] = []
    cands: list[tuple[float, float, float, float, int, int, int, int, int, float]] = []
    n_tot = max(len(t), 1)
    for idx in order:
        fv = float(f_arr[idx])
        if any(abs(fv - fp) < min_df for fp in picked_f):
            continue
        picked_f.append(fv)
        pv, t0v, dv = float(p_arr[idx]), float(t0_arr[idx]), float(dur_arr[idx])
        dep, n_in, n_ig, n_ir, n_ng, n_fl, s_lono = _eval_bls_candidate(
            t, y_clip, is_g, is_r, sigma_hom, pv, t0v, dv, flat_floor_abs=flat_floor_abs
        )
        cands.append((pv, t0v, dv, dep, n_in, n_ig, n_ir, n_ng, n_fl, s_lono))
        if len(cands) >= top_k:
            break
    if not cands:
        return None

    def _rank(c: tuple[float, float, float, float, int, int, int, int, int, float]) -> tuple[int, int, float]:
        ok_duty = (c[2] / max(c[0], 1e-6) <= 0.20) and (c[4] / n_tot <= 0.25)
        ok_multi = c[4] >= 4 and c[5] >= 1 and c[6] >= 1 and c[7] >= 3
        return (1 if (c[8] == 0 and ok_duty) else 0, 1 if ok_multi else 0, float(c[9]))

    return max(cands, key=_rank)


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
    max_k: int = 12,
    flat_floor_abs: float = 0.04,
) -> tuple[float, float, float, float, int, int, int, int, int, float, int]:
    """Test integer divisors ``P / k`` (``k = max_k..2``) using diurnal-only alias guard."""
    dep0, n_in0, n_ig0, n_ir0, n_ng0, n_fl0, s_lono0 = _eval_bls_candidate(
        t, y_clip, is_g, is_r, sigma_hom, period_d, t0_mjd, dur_d, flat_floor_abs=flat_floor_abs
    )
    best = (
        float(period_d), float(t0_mjd), float(dur_d), float(dep0),
        int(n_in0), int(n_ig0), int(n_ir0), int(n_ng0), int(n_fl0), float(s_lono0), 1,
    )
    n_tot = max(len(t), 1)
    dy_hom = np.full(len(t), max(float(sigma_hom), 0.005), dtype=np.float64)
    bls = BoxLeastSquares(t, -y_clip, dy_hom)

    for k in range(int(max_k), 1, -1):
        p_try = float(period_d) / float(k)
        if p_try < 0.05 or bool(_is_diurnal_integer_alias(1.0 / p_try)):
            continue
        p_grid = np.linspace(max(0.05, p_try * 0.9975), p_try * 1.0025, 41)
        p_grid = p_grid[~_is_diurnal_integer_alias(1.0 / p_grid)]
        if len(p_grid) == 0:
            continue
        d_raw = np.array([min(dur_d, 0.18 * p_try), min(0.75 * dur_d, 0.14 * p_try)], dtype=np.float64)
        d_grid = np.unique(d_raw[(d_raw >= 0.005) & (d_raw < 0.20 * float(np.min(p_grid)))])
        if len(d_grid) == 0:
            continue
        res_k = bls.power(p_grid, d_grid, objective="snr")
        cand = _select_best_bls(t, y_clip, is_g, is_r, sigma_hom, res_k, min_df=0.0005, top_k=2, flat_floor_abs=flat_floor_abs)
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
            and depk >= 0.60 * max(dep0, 0.01)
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
    """Trap #18 exact zero-flat-core geometric permutation null test for sparse ``1.025-30 d`` BLS."""
    t_a = np.asarray(t, dtype=np.float64)
    y_a = np.asarray(y, dtype=np.float64)
    e_a = np.maximum(np.asarray(dy, dtype=np.float64), 1e-4)
    sig = max(float(sigma_hom), 0.005)
    dip4 = ((y_a >= 0.15) & (y_a / e_a >= 4.0)) | ((y_a >= 0.25) & (y_a / sig >= 4.5))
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
    half_dur = 0.5 * max(float(dur_d), 0.005)
    core_half = 0.30 * max(float(dur_d), 0.005)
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


_STATIC_BLS_GRIDS: dict[tuple[int, int], tuple[np.ndarray, np.ndarray]] = {}


def _get_bls_grids(n_short: int = 32000, n_long: int = 12000) -> tuple[np.ndarray, np.ndarray]:
    key = (int(n_short), int(n_long))
    if key not in _STATIC_BLS_GRIDS:
        ps = np.geomspace(0.25, 15.0, int(n_short))
        ps = ps[~is_orbital_alias(1.0 / ps)]
        pl = np.geomspace(15.0, 30.0, int(n_long))
        pl = pl[~is_extended_long_period_alias(pl)]
        _STATIC_BLS_GRIDS[key] = (ps, pl)
    return _STATIC_BLS_GRIDS[key]


def _ls_peak_with_lono(
    t: np.ndarray,
    y: np.ndarray,
    dy: np.ndarray,
    is_g: np.ndarray,
    is_r: np.ndarray,
    sigma_hom: float,
    *,
    f_min: float = 0.0333,
    f_max: float = 48.0,
    samples_per_peak: int = 5,
) -> dict[str, Any]:
    out: dict[str, Any] = {
        "ls_period_d": float("nan"),
        "ls_amp_mag": float("nan"),
        "ls_power": float("nan"),
        "ls_log10_fap": float("nan"),
        "ls_lono_log10_fap": float("nan"),
        "ls_dual_agree": False,
        "ls_oob_beat_wins": False,
    }
    if len(t) < 25 or float(t[-1] - t[0]) < 15.0 or float(np.std(y)) <= 1e-6:
        return out
    dy_hom = np.full(len(t), max(float(sigma_hom), 0.005), dtype=np.float64)
    ls = LombScargle(t, y, dy_hom)
    freq, power = ls.autopower(minimum_frequency=f_min, maximum_frequency=f_max, samples_per_peak=samples_per_peak)
    if len(freq) == 0:
        return out
    ok = np.isfinite(power) & (~is_orbital_alias(freq))
    if not np.any(ok):
        return out
    f_ok, p_ok = freq[ok], power[ok]
    idx = int(np.argmax(p_ok))
    f_best = float(f_ok[idx])
    pow_best = float(p_ok[idx])
    fap = float(ls.false_alarm_probability(pow_best, maximum_frequency=f_max))
    log10_fap = float(max(-300.0, math.log10(max(fap, 1e-300))))
    theta = ls.model_parameters(f_best)
    amp = float(math.hypot(float(theta[1]), float(theta[2]))) if len(theta) >= 3 else float("nan")
    p_best = 1.0 / f_best

    # Dual-band agreement & Leave-One-Night-Out if significant.
    dual_ok = False
    lono_logf = float("nan")
    oob_win = False
    if log10_fap <= -5.0:
        nights = np.floor(t).astype(np.int64)
        u_ng, inv = np.unique(nights, return_inverse=True)
        if len(u_ng) >= 4:
            resid2 = (y - ls.model(t, f_best)) ** 2
            base2 = (y - np.median(y)) ** 2
            ns = np.bincount(inv, weights=base2 - resid2, minlength=len(u_ng))
            keep = nights != u_ng[int(np.argmax(ns))]
            if int(np.sum(keep)) >= 20:
                ls_k = LombScargle(t[keep], y[keep], dy_hom[keep])
                pk = float(ls_k.power(f_best))
                fk = float(ls_k.false_alarm_probability(pk, maximum_frequency=f_max))
                lono_logf = float(max(-300.0, math.log10(max(fk, 1e-300))))

        # Out-of-band diurnal beat check (+/- 1, 2 c/d).
        for df_b in (1.0, 2.0, SIDEREAL_FREQ_INV_DAY, 2.0 * SIDEREAL_FREQ_INV_DAY):
            for sgn in (-1.0, 1.0):
                ft = f_best + sgn * df_b
                if f_min <= ft <= f_max and not bool(is_orbital_alias(ft)):
                    if float(ls.power(ft)) > 1.08 * pow_best:
                        oob_win = True
                        break
            if oob_win:
                break

        # Dual-band check.
        pb_list: list[float] = []
        for mb in (is_g, is_r):
            if int(np.sum(mb)) >= 15 and float(t[mb][-1] - t[mb][0]) >= 15.0:
                lsb = LombScargle(t[mb], y[mb], np.full(int(np.sum(mb)), max(float(np.median(dy[mb])), 0.005)))
                fb, pb = lsb.autopower(minimum_frequency=f_min, maximum_frequency=f_max, samples_per_peak=3)
                okb = np.isfinite(pb) & (~is_orbital_alias(fb))
                if np.any(okb):
                    pb_list.append(1.0 / float(fb[okb][int(np.argmax(pb[okb]))]))
        if len(pb_list) == 2:
            dual_ok = periods_agree_with_alias(pb_list[0], pb_list[1])

    out.update({
        "ls_period_d": float(p_best),
        "ls_amp_mag": float(amp),
        "ls_power": float(pow_best),
        "ls_log10_fap": float(log10_fap),
        "ls_lono_log10_fap": float(lono_logf),
        "ls_dual_agree": bool(dual_ok),
        "ls_oob_beat_wins": bool(oob_win),
    })
    return out


def analyze_dr4_exo_host_curve(
    t_bjd_tdb: np.ndarray,
    y_rel: np.ndarray,
    dy: np.ndarray,
    is_g: np.ndarray,
    is_r: np.ndarray,
    *,
    p_tr_d: float = float("nan"),
    t0_bjd_tdb: float = float("nan"),
    dur_d: float = float("nan"),
    gaia_depth_mmag: float = float("nan"),
    n_bls_short: int = 32000,
    n_bls_long: int = 12000,
) -> dict[str, Any]:
    """Run all 3 engines (forced transit + blind BLS + blind RFFT+LS) on one host star."""
    order = np.argsort(t_bjd_tdb)
    t = np.asarray(t_bjd_tdb, dtype=np.float64)[order]
    y = np.asarray(y_rel, dtype=np.float64)[order]
    e = np.maximum(np.asarray(dy, dtype=np.float64)[order], 0.003)
    g_m = np.asarray(is_g, dtype=bool)[order]
    r_m = np.asarray(is_r, dtype=bool)[order]

    sig_hom = max(float(np.median(e)), 0.005)
    c2t = compute_trimmed_chi2_red(y, e, n_trim=2)
    c4, conf30 = audit_dip5_dither_consistency(t, y, e)
    dip5_m = (y >= 0.30) & (y / e >= 5.0)
    dip4_m = ((y >= 0.15) & (y / e >= 4.0)) | ((y >= 0.25) & (y / sig_hom >= 4.5))
    nights_all = np.floor(t).astype(np.int64)
    n_d4_ng = int(len(np.unique(nights_all[dip4_m]))) if np.any(dip4_m) else 0

    res: dict[str, Any] = {
        "n_ztf_tot": int(len(t)),
        "n_ztf_g": int(np.sum(g_m)),
        "n_ztf_r": int(np.sum(r_m)),
        "ztf_med_err_mmag": float(sig_hom * 1000.0),
        "ztf_mad_mmag": float(np.median(np.abs(y - np.median(y))) * 1.4826 * 1000.0),
        "chi2_trim_comb": float(c2t),
        "n_dip5_tot": int(np.sum(dip5_m)),
        "dip5_contra_4m": int(c4),
        "dip5_confirm_30m": int(conf30),
        "n_dip4_nights": int(n_d4_ng),
    }

    # Engine A: Forced Gaia transit audit.
    forced = audit_forced_gaia_transit(
        t, y, e, g_m, r_m, p_tr_d=p_tr_d, t0_bjd_tdb=t0_bjd_tdb, dur_d=dur_d, gaia_depth_mmag=gaia_depth_mmag
    )
    res.update(forced)

    # Engine B: Blind homoscedastic BLS (0.25 - 30.0 d).
    y_clip = np.clip(y, -0.5, 4.0)
    dy_hom = np.full(len(t), sig_hom, dtype=np.float64)
    bls = BoxLeastSquares(t, -y_clip, dy_hom)
    ps, pl = _get_bls_grids(n_bls_short, n_bls_long)
    best_bls = None
    if len(t) >= 40 and float(t[-1] - t[0]) >= 15.0:
        if len(ps) > 0:
            r_s = bls.power(ps, np.array([0.03, 0.06, 0.11, 0.18]), objective="snr")
            best_bls = _select_best_bls(t, y_clip, g_m, r_m, sig_hom, r_s, min_df=0.004, top_k=5, flat_floor_abs=0.03)
        if len(pl) > 0:
            r_l = bls.power(pl, np.array([0.06, 0.12, 0.22]), objective="snr")
            cand_l = _select_best_bls(t, y_clip, g_m, r_m, sig_hom, r_l, min_df=0.002, top_k=4, flat_floor_abs=0.03)
            if cand_l is not None and (best_bls is None or (cand_l[8] == 0 and (best_bls[8] > 0 or cand_l[9] > best_bls[9]))):
                best_bls = cand_l

    if best_bls is not None:
        bp, bt0, bdur, bdep, bnin, bnig, bnir, bnng, bnfl, blono = best_bls
        res.update({
            "bls_period_d": float(bp),
            "bls_t0_bjd_tdb": float(bt0),
            "bls_dur_d": float(bdur),
            "bls_depth_mmag": float(bdep * 1000.0),
            "bls_n_in": int(bnin),
            "bls_n_in_g": int(bnig),
            "bls_n_in_r": int(bnir),
            "bls_n_nights": int(bnng),
            "bls_n_flat_core": int(bnfl),
            "bls_snr_lono": float(blono),
        })
    else:
        res.update({
            "bls_period_d": float("nan"), "bls_t0_bjd_tdb": float("nan"),
            "bls_dur_d": float("nan"), "bls_depth_mmag": float("nan"),
            "bls_n_in": 0, "bls_n_in_g": 0, "bls_n_in_r": 0, "bls_n_nights": 0,
            "bls_n_flat_core": 0, "bls_snr_lono": 0.0,
        })

    # Engine C: Blind RFFT+LS rotational/ellipsoidal/pulsational search.
    res.update(_ls_peak_with_lono(t, y, e, g_m, r_m, sig_hom))
    return res


def classify_dr4_exo_candidate(row: dict[str, Any]) -> tuple[str, str, str]:
    """Strictly blind 5-bucket classifier (zero ``known_system``, ``gaia_confirmed_id``, or ``VSX`` labels!)."""
    # 1. Trap #19 DR4 comments veto (all-sky) & official DR4 vari_eclipsing_binary flag (all-sky).
    veto_flag, veto_tok = parse_dr4_comment_veto(row.get("comments"))
    if veto_flag:
        return BUCKET_GAIA_REJ_ALIAS_OR_HALO, "BLIND_FP_DR4_COMMENT_VETO", f"TRAP19_{veto_tok}"
    if _is_true(row.get("in_dr4_vari_eb")):
        return BUCKET_EB_TRIPLE_OR_MIMIC, "BLIND_DR4_VARI_EB_OVERLAP", "TRAP19_IN_VARI_EB"

    cand_id = str(row.get("gaia_candidate_id", "") or "").strip()
    is_troi = cand_id.startswith("Gaia-TROI")
    dec = _to_float(row.get("dec"))
    gmag = _to_float(row.get("phot_g_mean_mag"))
    n_ztf = int(_to_float(row.get("n_ztf_tot"))) if math.isfinite(_to_float(row.get("n_ztf_tot"))) else 0

    # Stellar-mass binary check (all-sky when Gaia DR4 nss_masses unambiguously exceeds hydrogen-burning limit).
    m2_lo = _to_float(row.get("m2_lower"))
    m2_hi = _to_float(row.get("m2_upper"))
    m2_med = _to_float(row.get("m2"))
    tuwe = _to_float(row.get("tuwe"))
    exo_p = _to_float(row.get("exoplanet_candidate_hrd_proba"))
    sol_type = str(row.get("solution_type", "") or "").strip()
    if math.isfinite(m2_lo) and m2_lo > 0.080 and not is_troi:
        return BUCKET_EB_TRIPLE_OR_MIMIC, "BLIND_STELLAR_MASS_BINARY", f"M2_LO={m2_lo:.3f}MSUN"

    # Sky / saturation / coverage gates.
    if math.isfinite(dec) and dec <= -28.0:
        return BUCKET_SOUTH_LOWZTF_OR_BRIGHT, "BLIND_SOUTHERN_DEC_LE_M28", f"DEC={dec:.1f}"

    # Check Trap #5 blend/halo on ZTF-visible hosts.
    halo = str(row.get("halo_class", "CLEAN") or "CLEAN").strip()
    if math.isfinite(gmag) and gmag >= 12.6 and halo and halo not in ("CLEAN", "NOT_CHECKED"):
        return BUCKET_GAIA_REJ_ALIAS_OR_HALO, "BLIND_FP_HALO_OR_BLEND", f"HALO_{halo}"

    # Allow extreme EB detection even slightly bright, else mark saturated.
    bls_dep = _to_float(row.get("bls_depth_mmag"))
    bls_lono = _to_float(row.get("bls_snr_lono"))
    bls_ng = int(_to_float(row.get("bls_n_nights"))) if math.isfinite(_to_float(row.get("bls_n_nights"))) else 0
    bls_fl = int(_to_float(row.get("bls_n_flat_core"))) if math.isfinite(_to_float(row.get("bls_n_flat_core"))) else 0
    bls_p = _to_float(row.get("bls_period_d"))
    bls_dur = _to_float(row.get("bls_dur_d"))
    bls_nin = int(_to_float(row.get("bls_n_in"))) if math.isfinite(_to_float(row.get("bls_n_in"))) else 0
    bls_ig = int(_to_float(row.get("bls_n_in_g"))) if math.isfinite(_to_float(row.get("bls_n_in_g"))) else 0
    bls_ir = int(_to_float(row.get("bls_n_in_r"))) if math.isfinite(_to_float(row.get("bls_n_in_r"))) else 0
    bls_divk = int(_to_float(row.get("bls_divisor_k"))) if math.isfinite(_to_float(row.get("bls_divisor_k"))) else 1
    bls_perm_fap = _to_float(row.get("bls_perm_fap"))

    if math.isfinite(gmag) and gmag < 12.6:
        if is_troi and n_ztf >= 40 and math.isfinite(bls_dep) and bls_dep >= 150.0 and bls_lono >= 12.0 and bls_fl == 0:
            return BUCKET_EB_TRIPLE_OR_MIMIC, "BLIND_TROI_DEEP_OR_SECONDARY_EB", f"SAT_DEEP_EB={bls_dep:.0f}MMAG"
        return BUCKET_SOUTH_LOWZTF_OR_BRIGHT, "BLIND_SATURATED_BRIGHT_G12P6", f"G={gmag:.2f}"

    if n_ztf < 40:
        return BUCKET_SOUTH_LOWZTF_OR_BRIGHT, "BLIND_LOW_ZTF_COVERAGE", f"LOW_ZTF_N={n_ztf}"

    # Multi-OID zero-point offset guard (Trap #3).
    oid_off = _to_float(row.get("max_oid_offset_mag"))
    f_snr = _to_float(row.get("forced_snr"))
    f_lono = _to_float(row.get("forced_lono_snr"))
    f_dep = _to_float(row.get("forced_depth_mmag"))
    f_ng = int(_to_float(row.get("forced_n_nights"))) if math.isfinite(_to_float(row.get("forced_n_nights"))) else 0
    f_ig = int(_to_float(row.get("forced_n_in_g"))) if math.isfinite(_to_float(row.get("forced_n_in_g"))) else 0
    f_ir = int(_to_float(row.get("forced_n_in_r"))) if math.isfinite(_to_float(row.get("forced_n_in_r"))) else 0
    f_sec_snr = _to_float(row.get("forced_sec_snr"))
    f_oe_snr = _to_float(row.get("forced_oddeven_snr"))
    f_chr_snr = _to_float(row.get("forced_chrom_snr"))
    f_oot_amp = _to_float(row.get("forced_oot_ellip_amp_mmag"))
    f_oot_lono = _to_float(row.get("forced_oot_lono_log10_fap"))
    g_dep = _to_float(row.get("gaia_depth_mmag"))
    p_tr = _to_float(row.get("transit_period_d"))
    p_nss = _to_float(row.get("nss_period_d"))

    strong_sig = (math.isfinite(f_lono) and f_lono >= 8.0) or (math.isfinite(bls_lono) and bls_lono >= 15.0)
    if math.isfinite(oid_off) and oid_off >= 0.15 and not strong_sig:
        return BUCKET_GAIA_REJ_ALIAS_OR_HALO, "BLIND_FP_OID_OFFSET", f"OID_OFFSET_{oid_off:.2f}"

    # Trap #17 dither-dropout dominance.
    n_d5 = int(_to_float(row.get("n_dip5_tot"))) if math.isfinite(_to_float(row.get("n_dip5_tot"))) else 0
    c4 = int(_to_float(row.get("dip5_contra_4m"))) if math.isfinite(_to_float(row.get("dip5_contra_4m"))) else 0
    dither_dom = (n_d5 >= 3) and (c4 >= max(2, int(0.5 * n_d5)))

    # Blind BLS validity flags.
    bls_q = (bls_dur / bls_p) if (math.isfinite(bls_dur) and math.isfinite(bls_p) and bls_p > 0.0) else 0.05
    if math.isfinite(bls_p) and bls_p > 0.0:
        bls_alias = bool(_is_diurnal_integer_alias(1.0 / bls_p)) if bls_divk > 1 else (
            bool(is_extended_long_period_alias(bls_p)) if bls_p >= 1.025 else bool(is_orbital_alias(1.0 / bls_p))
        )
    else:
        bls_alias = False
    trap18_bad = math.isfinite(bls_p) and bls_p >= 1.025 and bls_ng <= 4 and math.isfinite(bls_perm_fap) and bls_perm_fap > 0.05
    bls_clean_eb = (
        math.isfinite(bls_p) and (not bls_alias) and bls_fl == 0 and (not dither_dom)
        and bls_q <= 0.20 and (bls_nin / max(n_ztf, 1)) <= 0.25 and bls_ng >= 3
        and bls_ig >= 1 and bls_ir >= 1 and math.isfinite(bls_dep) and bls_dep >= 55.0 and bls_lono >= 10.0
        and (not trap18_bad)
    )
    bls_clean_pl = (
        math.isfinite(bls_p) and (not bls_alias) and bls_fl == 0 and (not dither_dom)
        and bls_q <= 0.16 and (bls_nin / max(n_ztf, 1)) <= 0.20 and bls_ng >= 4
        and bls_ig >= 2 and bls_ir >= 2 and math.isfinite(bls_dep) and (6.5 <= bls_dep < 55.0) and bls_lono >= 7.5
        and (not trap18_bad)
    )

    # Engine C (rotator / pulsator / ellipsoidal) validity.
    ls_p = _to_float(row.get("ls_period_d"))
    ls_amp = _to_float(row.get("ls_amp_mag"))
    ls_fap = _to_float(row.get("ls_log10_fap"))
    ls_lono = _to_float(row.get("ls_lono_log10_fap"))
    ls_dual = _is_true(row.get("ls_dual_agree"))
    ls_oob = _is_true(row.get("ls_oob_beat_wins"))
    ls_alias = math.isfinite(ls_p) and ls_p > 0.0 and (
        bool(is_extended_long_period_alias(ls_p)) if ls_p >= 1.025 else bool(is_orbital_alias(1.0 / ls_p))
    )
    ls_ok = (
        math.isfinite(ls_p) and math.isfinite(ls_fap) and ls_fap <= -6.0
        and math.isfinite(ls_lono) and ls_lono <= -6.0 and ls_dual
        and (not ls_oob) and (not ls_alias)
    )

    # --- Branch A: Transiting candidates (Gaia-TROI-*) ---
    if is_troi:
        has_ephem = math.isfinite(p_tr) and p_tr > 0.0
        # Stellar EB vetoes (deep, secondary, odd/even, chromaticity, 2x period, OOT ellipsoidal).
        eb_reasons: list[str] = []
        if math.isfinite(f_dep) and f_snr >= 4.0 and f_lono >= 3.0 and (
            f_dep > 55.0 or (math.isfinite(g_dep) and g_dep > 0.0 and f_dep > 2.8 * g_dep and f_dep > 35.0)
        ):
            eb_reasons.append(f"DEEP_DEP={f_dep:.1f}")
        if math.isfinite(f_sec_snr) and f_sec_snr >= 4.5 and f_ng >= 3:
            eb_reasons.append(f"SEC_ECL_SNR={f_sec_snr:.1f}")
        if math.isfinite(f_oe_snr) and f_oe_snr >= 3.5 and f_ng >= 3:
            eb_reasons.append(f"ODD_EVEN_SNR={f_oe_snr:.1f}")
        if math.isfinite(f_chr_snr) and f_chr_snr >= 3.5 and f_ig >= 2 and f_ir >= 2 and f_snr >= 3.5:
            eb_reasons.append(f"CHROM_SNR={f_chr_snr:.1f}")
        if math.isfinite(f_oot_amp) and f_oot_amp >= 15.0 and math.isfinite(f_oot_lono) and f_oot_lono <= -8.0:
            eb_reasons.append(f"OOT_ELLIP={f_oot_amp:.1f}")
        if bls_clean_eb:
            eb_reasons.append(f"BLIND_EB_P={bls_p:.4f}_DEP={bls_dep:.0f}")
        if has_ephem and math.isfinite(bls_p) and bls_lono >= 8.0 and compare_gaia_ztf_periods(p_tr, bls_p) == "HALF_OR_2X_HARMONIC" and bls_p > 1.5 * p_tr:
            eb_reasons.append(f"BLS_2X_PERIOD={bls_p:.4f}")
        if eb_reasons:
            return BUCKET_EB_TRIPLE_OR_MIMIC, "BLIND_TROI_DEEP_OR_SECONDARY_EB", ";".join(eb_reasons[:2])

        # ZTF-confirmed planetary transit!
        forced_confirmed = (
            has_ephem and math.isfinite(f_snr) and f_snr >= 4.0 and math.isfinite(f_lono) and f_lono >= 3.2
            and f_ng >= 3 and f_ig >= 2 and f_ir >= 2 and math.isfinite(f_dep) and (2.0 <= f_dep <= 55.0)
        )
        bls_match = has_ephem and bls_clean_pl and compare_gaia_ztf_periods(p_tr, bls_p) == "EXACT_1X_MATCH"
        if forced_confirmed or bls_match:
            tag = "FORCED_CONF" if forced_confirmed else "BLIND_BLS_MATCH"
            return BUCKET_VALIDATED_EXOPLANET, "BLIND_ZTF_TRANSIT_CONFIRMED_TROI", f"{tag}_DEP={f_dep if forced_confirmed else bls_dep:.1f}MMAG"
        if (not has_ephem) and bls_clean_pl:
            return BUCKET_VALIDATED_EXOPLANET, "BLIND_ZTF_SOLVED_EPHEM_TROI", f"NEW_EPHEM_P={bls_p:.4f}_DEP={bls_dep:.1f}MMAG"

        # Trap #18 / #17 / #14-15 explicit kills when no valid transit was recovered.
        if trap18_bad and bls_lono >= 8.0:
            return BUCKET_GAIA_REJ_ALIAS_OR_HALO, "BLIND_FP_CHANCE_DIP_ALIGNMENT", f"TRAP18_PERM_FAP={bls_perm_fap:.3f}"
        if dither_dom:
            return BUCKET_GAIA_REJ_ALIAS_OR_HALO, "BLIND_FP_INVERTED_BOX_OR_DITHER_DROPOUT", "TRAP17_DITHER_DOMINATED"
        if ls_alias and math.isfinite(ls_fap) and ls_fap <= -6.0 and ls_dual:
            return BUCKET_GAIA_REJ_ALIAS_OR_HALO, "BLIND_FP_LUNAR_OR_DIURNAL_ALIAS", "TRAP14_15_ALIAS"

        return BUCKET_UNRESOLVED_CAND, "BLIND_SHALLOW_TROI_BELOW_ZTF_FLOOR", f"GDEP={g_dep:.1f}_FSNR={f_snr:.2f}"

    # --- Branch B: Astrometric / RV candidates (Gaia-ASOI-* / Gaia-RVOI-*) ---
    if bls_clean_eb:
        p_cmp = compare_gaia_ztf_periods(p_nss, bls_p) if math.isfinite(p_nss) else "NO_PERIOD_PAIR"
        return BUCKET_EB_TRIPLE_OR_MIMIC, "BLIND_ASOI_RVOI_HIERARCHICAL_TRIPLE_EB", f"TRAP16_{p_cmp}_BLSP={bls_p:.4f}"

    if ls_ok and math.isfinite(ls_amp) and ls_amp >= 0.030 and ls_lono <= -10.0:
        return BUCKET_EB_TRIPLE_OR_MIMIC, "BLIND_STELLAR_MASS_OR_ACTIVE_ROTATOR_MIMIC", f"ACTIVE_LS_P={ls_p:.4f}_AMP={ls_amp:.3f}"

    if trap18_bad and bls_lono >= 8.0:
        return BUCKET_GAIA_REJ_ALIAS_OR_HALO, "BLIND_FP_CHANCE_DIP_ALIGNMENT", f"TRAP18_PERM_FAP={bls_perm_fap:.3f}"
    if dither_dom:
        return BUCKET_GAIA_REJ_ALIAS_OR_HALO, "BLIND_FP_INVERTED_BOX_OR_DITHER_DROPOUT", "TRAP17_DITHER_DOMINATED"

    # High-confidence ZTF-quiet planetary-mass orbital candidate!
    well_constrained_sol = any(k in sol_type for k in ("Orbital", "AstroSpectroSB1", "SB1")) and (
        "PoorlyConstrained" not in sol_type and "Alternative" not in sol_type
    )
    planet_mass_ok = (
        (math.isfinite(m2_hi) and m2_hi <= 0.080)
        or (math.isfinite(m2_med) and m2_med <= 0.030 and well_constrained_sol and (not math.isfinite(tuwe) or tuwe < 1.6))
    )
    if planet_mass_ok and (not math.isfinite(exo_p) or exo_p >= 0.70):
        return BUCKET_VALIDATED_EXOPLANET, "BLIND_ZTF_CLEAN_HIGHPROB_ORBITAL_PLANET", f"M2={m2_med:.4f}_ZTF_QUIET"

    return BUCKET_UNRESOLVED_CAND, "BLIND_ZTF_QUIET_ORBITAL_CAND_NEEDS_RV", f"SOL={sol_type[:24]}"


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
