"""Core math, time-scale conversions, Trap #22 gates & 5-bucket classifier for Color #22.

Audits 100% of ``gaiadr4.vari_microlensing`` (N = 1,360 unique 64-bit ``source_id``s;
631 ZTF-visible at ``dec > -28.0 deg``, 1,360 all-sky NEOWISE-R) using:
- Exact Gaia DR4 reference epoch (``2017.5``, ``MJD = 57936.375``) coordinate propagation
  and DR3-vs-DR4 split-ID self-match exclusion in ``<= 30"`` IRSA neighbor cones.
- **Trap #21**: SNAD ZTF API ``"mjd"`` (``HMJD_UTC``) -> ``BJD_TDB`` using explicit offline
  Palomar geodetic coordinates (no network site lookup).
- **Trap #22**: Mixed epoch zero-points (``paczynski2_t0_parallax - paczynski0_tmax = 5197.5 d``),
  pinned zero-error ``pi_E`` posteriors (819/1,150 rows), negative or high-``chi2_dof``
  astrometric Einstein radii ``theta_E``, pinned ``u0`` / unphysical ``t_E`` fits,
  scan-angle/IPD artifacts, and the ``in_gaia_source = False`` orphan (``1821196872314044032``)
  present only in ``gaiadr4.all_source_astrometry`` / ``all_source_photometry``.
- Gould (2000) isolated lens mass ``M_lens = theta_E / (8.14415 * pi_E)`` strictly gated
  on independent valid Level-2 ``pi_E`` and Level-3 ``theta_E`` posteriors.
- 10.5-year NEOWISE-R out-of-event IR audit (``sep <= 3.0"``, W2 UL-safe, sub-Nyquist
  ``[366, 1000] d`` LS, WISE ``W1 < 7.0`` saturation guard, and ``<= 6"`` Bulge crowding guard).
- Unclipped dual-band SNAD ZTF DR out-of-event repeating-outburst, variability, and
  periodic-baseline veto + in-event peak confirmation & achromaticity metric.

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
from astropy.timeseries import LombScargle
from astropy.utils import iers

iers.conf.auto_download = False
iers.conf.auto_max_age = None

SAFE_NA_VALUES: list[str] = ["", "null", "NULL", "nan", "NaN"]

GAIA_DR4_EPOCH_YEAR = 2017.5
GAIA_DR3_EPOCH_YEAR = 2016.0
J2000_EPOCH_YEAR = 2000.0
J2000_MJD = 51544.5
DAYS_PER_JULIAN_YEAR = 365.25

# Exact mixed epoch zero-points in gaiadr4.vari_microlensing (offset = 5197.5 d).
GAIA_JD_OFFSET = 2455197.5
PARALLAX_T0_JD_OFFSET = 2450000.0

# Gould (2000) microlensing constant: kappa = 4 G M_sun / (c^2 AU) in mas / M_sun.
KAPPA_MAS_PER_MSUN = 8.14415

# Empty gap [1e-8, 3e-4) separates IEEE-754 1-ULP pinned errors from physical posteriors.
MIN_PHYSICAL_PARAM_ERR = 1e-6

SIDEREAL_FREQ_INV_DAY = 1.002737909350795
SYNODIC_MONTH_D = 29.530588

# WISE W1 saturation guards (same validated thresholds as Color #21).
WISE_W1_SATURATION_MAG = 7.0
WISE_INTRA_VISIT_IQR_SAT_MAG = 0.30

# Explicit offline Palomar Observatory location (avoids downloading astropy sites.json).
PALOMAR_LOC = EarthLocation.from_geodetic(
    lon=-116.863 * u.deg,
    lat=33.356 * u.deg,
    height=1706.0 * u.m,
)

# 5 mutually exclusive final buckets (N = 1,360 ledger).
BUCKET_CLEAN_ASTROMETRIC_OR_LONG_TE_DARK_LENS = "CLEAN_ASTROMETRIC_OR_LONG_TE_DARK_LENS_CANDIDATE"
BUCKET_CLEAN_STANDARD_PHOTOMETRIC_MICROLENS = "CLEAN_STANDARD_PHOTOMETRIC_MICROLENSING_CANDIDATE"
BUCKET_CROWDED_BLEND_OR_AMBIGUOUS_FOLLOWUP = "CROWDED_BLEND_OR_AMBIGUOUS_FIT_NEEDING_FOLLOWUP"
BUCKET_REPEATING_ERUPTIVE_OR_VARIABLE_IMPOSTOR = "REPEATING_ERUPTIVE_CV_YSO_AGN_OR_LPV_IMPOSTOR"
BUCKET_DEGENERATE_PINNED_OR_SCANANGLE_ARTIFACT = "DEGENERATE_FIT_PINNED_BOUNDARY_OR_SCANANGLE_ARTIFACT"

ALL_BUCKETS: tuple[str, ...] = (
    BUCKET_CLEAN_ASTROMETRIC_OR_LONG_TE_DARK_LENS,
    BUCKET_CLEAN_STANDARD_PHOTOMETRIC_MICROLENS,
    BUCKET_CROWDED_BLEND_OR_AMBIGUOUS_FOLLOWUP,
    BUCKET_REPEATING_ERUPTIVE_OR_VARIABLE_IMPOSTOR,
    BUCKET_DEGENERATE_PINNED_OR_SCANANGLE_ARTIFACT,
)

_GAIA_ALERT_NAME_RE = re.compile(r"^Gaia\d{2}[a-z]+$", re.IGNORECASE)
_VSX_ML_RE = re.compile(r"^(?:ML|MICROLENS)", re.IGNORECASE)
_VSX_CV_RE = re.compile(r"^(?:CV|UG|UGSU|UGSS|UGZ|NL|AM|DQ|NA|NB|NC|NR|ZAND|SYST)(?:[:/+]|$)", re.IGNORECASE)
_VSX_YSO_RE = re.compile(r"^(?:YSO|IN|INA|INB|INS|INSB|INT|IT|EXOR|FUOR|UXOR|TTS|CTTS|WTTS|OR)(?:[:/+]|$)", re.IGNORECASE)
_VSX_BE_RE = re.compile(r"^(?:GCAS|BE|SDOR|WR|UVN)(?:[:/+]|$)", re.IGNORECASE)
_VSX_LPV_RE = re.compile(r"^(?:M|SR|SRA|SRB|SRC|SRD|SRS|L|LB|LC|LPV|MIRA|RV|RVA|RVB)(?:[:/+]|$)", re.IGNORECASE)
_VSX_AGN_SN_RE = re.compile(r"^(?:AGN|QSO|BLLAC|SN|SNI|SNII|SNIA)(?:[:/+]|$)", re.IGNORECASE)
_VSX_PER_RE = re.compile(
    r"^(?:EA|EB|EW|EC|E|ED|ESD|EL|EP|ELL|RR|RRAB|RRC|RRD|CEP|DCEP|DCEPS|CW|CWA|CWB|DSCT|HADS|SXPHE|ROT|BY|RS|ACV|GDOR|SPB)(?:[:/+]|$)",
    re.IGNORECASE,
)

# Literature reference tables (embedded so c022 runs standalone with zero external folder dependencies).
KACZMAREK26_CANDIDATES: dict[str, dict[str, Any]] = {
    "4511290951726598656": {"ulens_num": "0826", "name": "Izanamisia", "tier": "Gold", "mass_msun": 5.44, "err_minus": 0.70, "err_plus": 0.82},
    "5968055622725412736": {"ulens_num": "0648", "name": "Acherysia", "tier": "Silver", "mass_msun": 13.1, "err_minus": 8.1, "err_plus": 23.6},
    "4055680099471023616": {"ulens_num": "0323", "name": "Velysia", "tier": "Silver", "mass_msun": 12.6, "err_minus": 4.0, "err_plus": 8.4},
    "5254312773454650880": {"ulens_num": "0521", "name": "Anubysia", "tier": "Silver", "mass_msun": 8.5, "err_minus": 2.9, "err_plus": 10.3},
    "5958235373313851904": {"ulens_num": "0356", "name": "Nyxia", "tier": "Bronze", "mass_msun": 4.9, "err_minus": 2.2, "err_plus": 8.0},
    "1863548552693642496": {"ulens_num": "0263", "name": "Arawnisia", "tier": "Bronze", "mass_msun": 4.3, "err_minus": 1.4, "err_plus": 5.2},
    "4056592213195572736": {"ulens_num": "0555", "name": "Asphodelysia", "tier": "Bronze", "mass_msun": 2.59, "err_minus": 0.38, "err_plus": 0.45},
    "5864390372320262144": {"ulens_num": "0559", "name": "Erebysia", "tier": "Bronze", "mass_msun": 1.86, "err_minus": 0.37, "err_plus": 0.39},
}

GAIA_DR4_TABLE_B1_MASS_MSUN: dict[str, float] = {
    "4117363771228134400": 10.26,
    "4048864055145726976": 6.45,
    "4511290951726598656": 5.81,
    "4061907492762646912": 4.94,
    "5864390372320262144": 4.36,
    "5866151549352731648": 4.04,
    "5961538886031060480": 4.03,
    "4258874624245218304": 3.44,
    "1863548552693642496": 3.43,
    "6727552728557265536": 3.43,
    "4274948109837878528": 3.23,
    "4055680099471023616": 2.75,
    "4102914637914720128": 2.73,
    "4090441747947769856": 2.72,
    "5958235373313851904": 2.57,
    "5963748840026276224": 2.52,
    "4041207399653837312": 2.37,
    "1827309783335831296": 2.11,
    "4060352787652332544": 1.94,
    "4056592213195572736": 1.90,
    "5968055622725412736": 1.77,
    "5877397384329104896": 1.75,
    "5960669348421847040": 1.71,
    "5254312773454650880": 1.56,
    "4089281071809783424": 1.50,
    "449125318559730176": 1.50,
    "5980637059406474624": 1.46,
    "6733269879761239168": 1.40,
}


def _to_float(val: Any) -> float:
    if val is None or isinstance(val, (bool, np.bool_)):
        return float("nan")
    try:
        x = float(val)
    except (TypeError, ValueError):
        return float("nan")
    return x if math.isfinite(x) else float("nan")


def _is_true(val: Any) -> bool:
    if isinstance(val, (bool, np.bool_)):
        return bool(val)
    return str(val).strip().lower() in ("true", "1", "1.0", "yes")


def sanitize_json(obj: Any) -> Any:
    """Recursively convert NaN/Inf/numpy scalars into RFC-8259 strict JSON values."""
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_json(v) for v in obj]
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        return v if math.isfinite(v) else None
    if obj is None or isinstance(obj, (str, int)):
        return obj
    if pd.isna(obj):
        return None
    return str(obj)


# ---------------------------------------------------------------------------
# Time-scale & coordinate utilities (Trap #21 + Trap #22 mixed zero-points)
# ---------------------------------------------------------------------------
def gaia_tmax_to_bjd_tdb(tmax_gaia: float) -> float:
    """Convert Gaia ``paczynski*_tmax`` (``BJD_TCB - 2455197.5``) to ``BJD_TDB``."""
    t = _to_float(tmax_gaia)
    if not math.isfinite(t):
        return float("nan")
    return float(Time(t + GAIA_JD_OFFSET, format="jd", scale="tcb").tdb.jd)


def gaia_t0_parallax_to_bjd_tdb(t0_par: float) -> float:
    """Convert ``paczynski2_t0_parallax`` (``JD_TCB - 2450000.0``) to ``BJD_TDB``."""
    t = _to_float(t0_par)
    if not math.isfinite(t):
        return float("nan")
    return float(Time(t + PARALLAX_T0_JD_OFFSET, format="jd", scale="tcb").tdb.jd)


def hmjd_utc_to_bjd_tdb(hmjd_utc: Any, ra_deg: float, dec_deg: float) -> Any:
    """Convert SNAD ZTF API ``"mjd"`` (``HMJD_UTC``) to ``BJD_TDB`` (Trap #21, 100% offline)."""
    was_scalar = np.ndim(hmjd_utc) == 0
    arr = np.atleast_1d(np.asarray(hmjd_utc, dtype=np.float64))
    out = np.full_like(arr, np.nan, dtype=np.float64)
    ok = np.isfinite(arr)
    if np.any(ok) and math.isfinite(_to_float(ra_deg)) and math.isfinite(_to_float(dec_deg)):
        sc = SkyCoord(ra=float(ra_deg) * u.deg, dec=float(dec_deg) * u.deg, frame="icrs")
        t_in = arr[ok]
        tm_approx = Time(t_in, format="mjd", scale="utc", location=PALOMAR_LOC)
        ltt_helio0 = tm_approx.light_travel_time(sc, kind="heliocentric").to_value(u.day)
        tm_obs = Time(t_in - ltt_helio0, format="mjd", scale="utc", location=PALOMAR_LOC)
        out[ok] = tm_obs.tdb.jd + tm_obs.light_travel_time(sc, kind="barycentric").to_value(u.day)
    return float(out[0]) if was_scalar else out


def propagate_ra_dec(
    ra_deg: Any,
    dec_deg: Any,
    pmra_masyr: Any,
    pmdec_masyr: Any,
    *,
    from_epoch_yr: float = GAIA_DR4_EPOCH_YEAR,
    to_epoch_yr: float = J2000_EPOCH_YEAR,
) -> tuple[Any, Any]:
    """Propagate ICRS coordinates linearly using Gaia PM (mas/yr); handles scalars or arrays."""
    was_scalar = all(np.ndim(v) == 0 for v in (ra_deg, dec_deg, pmra_masyr, pmdec_masyr, to_epoch_yr))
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


def is_self_match_dr3_neighbor(
    sid0: str,
    g0: float,
    nb_sid: str,
    nb_g: float,
    sep_arcsec_2016: float,
) -> bool:
    """Return True if a DR3 neighbor row is the DR4 target itself (split/re-ID'd sources)."""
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
        return "CLEAN_ISOLATED"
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
    return "CLEAN_ISOLATED"


# ---------------------------------------------------------------------------
# Trap #22 Paczynski, Parallax (pi_E), Astrometric (theta_E) & Lens Mass
# ---------------------------------------------------------------------------
def evaluate_paczynski_and_lens_physics(row: dict[str, Any]) -> dict[str, Any]:
    """Evaluate Paczynski photometric/parallax/astrometric models and Trap #22 gates."""
    p0_u0 = _to_float(row.get("paczynski0_u0"))
    p0_u0_err = _to_float(row.get("paczynski0_u0_error"))
    p0_te = _to_float(row.get("paczynski0_te"))
    p0_te_err = _to_float(row.get("paczynski0_te_error"))
    p0_tmax = _to_float(row.get("paczynski0_tmax"))
    p0_c2 = _to_float(row.get("paczynski0_chi2_dof"))

    p1_u0 = _to_float(row.get("paczynski1_u0"))
    p1_u0_err = _to_float(row.get("paczynski1_u0_error"))
    p1_te = _to_float(row.get("paczynski1_te"))
    p1_te_err = _to_float(row.get("paczynski1_te_error"))
    p1_tmax = _to_float(row.get("paczynski1_tmax"))
    p1_c2 = _to_float(row.get("paczynski1_chi2_dof"))
    p1_fs_g = _to_float(row.get("paczynski1_fs_g"))

    use_p1 = (
        math.isfinite(p1_te) and p1_te > 0.0
        and math.isfinite(p1_te_err) and p1_te_err >= MIN_PHYSICAL_PARAM_ERR
        and math.isfinite(p1_u0_err) and p1_u0_err >= MIN_PHYSICAL_PARAM_ERR
        and math.isfinite(p1_tmax)
    )
    model_used = "PACZYNSKI1" if use_p1 else "PACZYNSKI0"
    u0_use = p1_u0 if use_p1 else p0_u0
    u0_err_use = p1_u0_err if use_p1 else p0_u0_err
    te_use = p1_te if use_p1 else p0_te
    te_err_use = p1_te_err if use_p1 else p0_te_err
    tmax_use = p1_tmax if use_p1 else p0_tmax

    c2_vals = [v for v in (p0_c2, p1_c2) if math.isfinite(v)]
    min_chi2_dof = min(c2_vals) if c2_vals else float("nan")

    tmax_bjd_tdb = gaia_tmax_to_bjd_tdb(tmax_use)
    tmax_mjd_approx = tmax_bjd_tdb - 2400000.5 if math.isfinite(tmax_bjd_tdb) else float("nan")

    t0_par = _to_float(row.get("paczynski2_t0_parallax"))
    t0_par_bjd_tdb = gaia_t0_parallax_to_bjd_tdb(t0_par)
    epoch_offset_days = (t0_par - p0_tmax) if (math.isfinite(t0_par) and math.isfinite(p0_tmax)) else float("nan")

    # Peak magnification & predicted peak Delta G (mag).
    a_max = dg_peak = float("nan")
    if math.isfinite(u0_use):
        u_eff = max(abs(u0_use), 1e-4)
        a_max = float((u_eff * u_eff + 2.0) / (u_eff * math.sqrt(u_eff * u_eff + 4.0)))
        fs_eff = float(np.clip(p1_fs_g, 0.05, 1.5)) if (use_p1 and math.isfinite(p1_fs_g)) else 1.0
        dg_peak = float(2.5 * math.log10(max(1.0 + fs_eff * (a_max - 1.0), 1.0)))

    unphysical_blending_fs = bool(
        use_p1 and math.isfinite(p1_fs_g) and (p1_fs_g > 1.5 or p1_fs_g < -0.1)
    )

    # Trap #22 photometric & scan-angle degeneracy gates (incl. IEEE-754 1-ULP errors & Holl+23 red chi2).
    phot_sig24 = _to_float(row.get("phot_g_scanangle_sig24"))
    phot_red_chi2 = _to_float(row.get("phot_g_scanangle_red_chi2"))
    phot_corr_ipd = _to_float(row.get("phot_g_corr_ipd"))
    pinned_u0_zero_error = bool(
        (not math.isfinite(u0_err_use))
        or (u0_err_use < MIN_PHYSICAL_PARAM_ERR)
        or (math.isfinite(u0_use) and abs(u0_use) < 1e-5)
        or (not math.isfinite(te_err_use))
        or (te_err_use < MIN_PHYSICAL_PARAM_ERR)
    )
    unphysical_te = bool((not math.isfinite(te_use)) or te_use <= 0.30 or te_use > 1200.0)
    poor_phot_chi2 = bool(math.isfinite(min_chi2_dof) and min_chi2_dof > 15.0)
    no_mag_u0 = bool(math.isfinite(u0_use) and abs(u0_use) > 1.50)
    scanangle_ipd_artifact = bool(
        math.isfinite(phot_sig24) and phot_sig24 >= 8.0
        and math.isfinite(phot_corr_ipd) and abs(phot_corr_ipd) >= 0.50
        and (not math.isfinite(phot_red_chi2) or phot_red_chi2 <= 25.0)
    )

    veto_reasons: list[str] = []
    if pinned_u0_zero_error:
        veto_reasons.append("PINNED_U0_ZERO_ERROR")
    if unphysical_te:
        veto_reasons.append("UNPHYSICAL_TE")
    if poor_phot_chi2:
        veto_reasons.append("POOR_PHOT_CHI2_GT_15")
    if no_mag_u0:
        veto_reasons.append("NO_MAGNIFICATION_U0_GT_1P5")
    if scanangle_ipd_artifact:
        veto_reasons.append("SCANANGLE_IPD_ARTIFACT")
    if "in_gaia_source" in row and row.get("in_gaia_source") not in (None, "") and not _is_true(row.get("in_gaia_source")):
        veto_reasons.append("NOT_IN_GAIA_SOURCE_ORPHAN")
    degenerate_fit_veto = bool(veto_reasons)

    # Trap #22 Level-2 microlensing parallax (pi_E) gate (blocks exact 0.0 and 1-ULP < 1e-6 errors).
    pi_en = _to_float(row.get("paczynski2_parallax_north"))
    pi_ee = _to_float(row.get("paczynski2_parallax_east"))
    pi_en_err = _to_float(row.get("paczynski2_parallax_north_error"))
    pi_ee_err = _to_float(row.get("paczynski2_parallax_east_error"))
    pi_e = float(math.hypot(pi_en, pi_ee)) if (math.isfinite(pi_en) and math.isfinite(pi_ee)) else float("nan")
    pinned_pi_e_zero_error = bool(
        math.isfinite(pi_e) and pi_e > 0.0 and not (
            math.isfinite(pi_en_err) and pi_en_err >= MIN_PHYSICAL_PARAM_ERR
            and math.isfinite(pi_ee_err) and pi_ee_err >= MIN_PHYSICAL_PARAM_ERR
        )
    )
    pinned_pi_e_exact_zero_error = bool(
        math.isfinite(pi_e) and pi_e > 0.0 and (
            (not math.isfinite(pi_en_err)) or pi_en_err == 0.0
            or (not math.isfinite(pi_ee_err)) or pi_ee_err == 0.0
        )
    )
    pinned_pi_e_sub_1e6_error = bool(pinned_pi_e_zero_error and not pinned_pi_e_exact_zero_error)
    pi_e_err = pi_e_snr = float("nan")
    if (
        math.isfinite(pi_e) and pi_e > 0.0
        and math.isfinite(pi_en_err) and pi_en_err >= MIN_PHYSICAL_PARAM_ERR
        and math.isfinite(pi_ee_err) and pi_ee_err >= MIN_PHYSICAL_PARAM_ERR
    ):
        pi_e_err = float(math.hypot(pi_en * pi_en_err, pi_ee * pi_ee_err) / pi_e)
        pi_e_snr = float(pi_e / pi_e_err) if pi_e_err > 0.0 else float("nan")

    parallax_pi_e_valid = bool(
        (not degenerate_fit_veto)
        and (not pinned_pi_e_zero_error)
        and math.isfinite(pi_e_snr) and pi_e_snr >= 2.5
        and math.isfinite(pi_e) and 0.0 < pi_e <= 3.0
    )

    # Trap #22 Level-3 astrometric Einstein radius (theta_E) gate.
    theta_e = _to_float(row.get("paczynski3_einstein_radius"))
    theta_e_err = _to_float(row.get("paczynski3_einstein_radius_error"))
    c3_dof = _to_float(row.get("paczynski3_chi2_dof"))
    varpi_s = _to_float(row.get("paczynski3_varpi_source"))
    varpi_se = _to_float(row.get("paczynski3_varpi_source_error"))
    astro_sig35 = _to_float(row.get("astro_scanangle_sig35"))
    halo_cls = str(row.get("halo_class", "CLEAN_ISOLATED") or "CLEAN_ISOLATED").strip()
    severe_2arc_blend = (halo_cls == "GAIA_NEIGHBOR_BLEND_2P5ARC")

    theta_e_negative = bool(math.isfinite(theta_e) and theta_e < 0.0)
    theta_e_snr = float(theta_e / theta_e_err) if (math.isfinite(theta_e) and math.isfinite(theta_e_err) and theta_e_err > 0.0) else float("nan")
    theta_e_naive_3sig = bool(
        math.isfinite(theta_e) and theta_e > 0.0
        and math.isfinite(theta_e_err) and theta_e_err > 0.0
        and math.isfinite(theta_e_snr) and theta_e_snr >= 3.0
    )

    theta_e_vetos: list[str] = []
    if theta_e_naive_3sig:
        if degenerate_fit_veto:
            theta_e_vetos.append("DEGENERATE_PHOT_FIT")
        if math.isfinite(c3_dof) and c3_dof > 3.0:
            theta_e_vetos.append("HIGH_ASTROM_CHI2_DOF")
        if math.isfinite(varpi_s) and math.isfinite(varpi_se) and (varpi_s <= -2.0 * max(varpi_se, 0.05) or abs(varpi_s) >= 25.0):
            theta_e_vetos.append("NEGATIVE_OR_EXTREME_SOURCE_PARALLAX")
        if math.isfinite(astro_sig35) and astro_sig35 >= 5.0:
            theta_e_vetos.append("ASTRO_SCANANGLE_ARTIFACT")
        if severe_2arc_blend:
            theta_e_vetos.append("SEVERE_2ARC_BLEND")
    astrom_theta_e_valid = bool(theta_e_naive_3sig and not theta_e_vetos)

    if astrom_theta_e_valid:
        astrom_theta_e_diagnostic = "VALID_CLEAN_THETA_E"
    elif theta_e_naive_3sig:
        astrom_theta_e_diagnostic = ",".join(theta_e_vetos)
    else:
        diag_parts: list[str] = []
        if not math.isfinite(theta_e):
            diag_parts.append("NO_LEVEL3_SOLUTION")
        elif theta_e < 0.0:
            diag_parts.append("NEGATIVE_THETA_E")
        elif theta_e == 0.0:
            diag_parts.append("ZERO_THETA_E")
        elif not (math.isfinite(theta_e_snr) and theta_e_snr >= 3.0):
            diag_parts.append("LOW_SNR_LT_3SIG")
        if math.isfinite(c3_dof) and c3_dof > 3.0:
            diag_parts.append("HIGH_ASTROM_CHI2_DOF")
        if math.isfinite(varpi_s) and math.isfinite(varpi_se) and (varpi_s <= -2.0 * max(varpi_se, 0.05) or abs(varpi_s) >= 25.0):
            diag_parts.append("NEGATIVE_OR_EXTREME_SOURCE_PARALLAX")
        if math.isfinite(astro_sig35) and astro_sig35 >= 5.0:
            diag_parts.append("ASTRO_SCANANGLE_ARTIFACT")
        if severe_2arc_blend:
            diag_parts.append("SEVERE_2ARC_BLEND")
        astrom_theta_e_diagnostic = ",".join(diag_parts)

    # Gould (2000) isolated lens mass strictly when BOTH pi_E and theta_E are valid!
    m_lens = m_lens_err = m_lens_low = float("nan")
    if astrom_theta_e_valid and parallax_pi_e_valid:
        m_lens = float(theta_e / (KAPPA_MAS_PER_MSUN * pi_e))
        rel_err = math.hypot(theta_e_err / theta_e, pi_e_err / pi_e)
        m_lens_err = float(m_lens * rel_err)
        m_lens_low = float(max(0.0, m_lens - m_lens_err))

    return {
        "phot_model_used": model_used,
        "u0_used": u0_use,
        "u0_err_used": u0_err_use,
        "te_used_d": te_use,
        "te_err_used_d": te_err_use,
        "tmax_gaia_used": tmax_use,
        "tmax_bjd_tdb": tmax_bjd_tdb,
        "tmax_mjd_approx": tmax_mjd_approx,
        "t0_par_bjd_tdb": t0_par_bjd_tdb,
        "epoch_offset_days": epoch_offset_days,
        "min_phot_chi2_dof": min_chi2_dof,
        "a_max_pred": a_max,
        "dg_peak_pred_mag": dg_peak,
        "unphysical_blending_fs": unphysical_blending_fs,
        "pinned_u0_zero_error": pinned_u0_zero_error,
        "unphysical_te": unphysical_te,
        "poor_phot_chi2": poor_phot_chi2,
        "no_magnification_u0": no_mag_u0,
        "scanangle_ipd_artifact": scanangle_ipd_artifact,
        "degenerate_fit_veto": degenerate_fit_veto,
        "degenerate_veto_reason": ",".join(veto_reasons),
        "pi_e": pi_e,
        "pi_e_err": pi_e_err,
        "pi_e_snr": pi_e_snr,
        "pinned_pi_e_zero_error": pinned_pi_e_zero_error,
        "pinned_pi_e_exact_zero_error": pinned_pi_e_exact_zero_error,
        "pinned_pi_e_sub_1e6_error": pinned_pi_e_sub_1e6_error,
        "parallax_pi_e_valid": parallax_pi_e_valid,
        "theta_e_negative": theta_e_negative,
        "theta_e_snr": theta_e_snr,
        "theta_e_naive_3sig": theta_e_naive_3sig,
        "astrom_theta_e_valid": astrom_theta_e_valid,
        "theta_e_veto_reason": ",".join(theta_e_vetos),
        "astrom_theta_e_diagnostic": astrom_theta_e_diagnostic,
        "m_lens_msun": m_lens,
        "m_lens_err_msun": m_lens_err,
        "m_lens_lower_1sig_msun": m_lens_low,
    }


# ---------------------------------------------------------------------------
# VSX & Cambridge Gaia Science Alerts classification helpers (Trap #8 & #13)
# ---------------------------------------------------------------------------
def classify_vsx_provenance(vsx_name: Any) -> str:
    """Separate independent surveys (OGLE/MOA/KMT/etc.) from Gaia alerts and DR auto-copies."""
    s = "" if vsx_name is None else str(vsx_name).strip()
    if not s or s.lower() == "nan":
        return "NOT_IN_VSX"
    low = s.lower()
    if low.startswith(("gaia dr2", "gaia edr3", "gaia dr3", "gaia dr4")):
        return "VSX_GAIA_DR_AUTO"
    if _GAIA_ALERT_NAME_RE.match(s):
        return "VSX_GAIA_ALERT"
    return "VSX_INDEPENDENT"


def classify_vsx_microlens_family(vsx_type: Any, vsx_name: Any = "") -> str:
    """Map an AAVSO VSX type (preserving ``"NA"`` Classical Nova!) into microlensing families."""
    s = "" if vsx_type is None else str(vsx_type).strip()
    nm = "" if vsx_name is None else str(vsx_name).strip()
    if not s or s.lower() == "nan":
        if any(nm.upper().startswith(p) for p in ("OGLE-", "MOA-", "KMT-")):
            return "GENERIC_VAR"
        return "NONE"
    if _VSX_ML_RE.match(s):
        return "MICROLENS"
    if _VSX_CV_RE.match(s):
        return "CV_NOVA"
    if _VSX_YSO_RE.match(s):
        return "YSO_OR_FUOR"
    if _VSX_BE_RE.match(s):
        return "BE_GCAS"
    if _VSX_LPV_RE.match(s):
        return "LPV_MIRA_SR"
    if _VSX_AGN_SN_RE.match(s):
        return "AGN_OR_SN"
    if _VSX_PER_RE.match(s):
        return "PERIODIC_EB_OR_PULS"
    up = s.upper()
    if "MICROLENS" in up or "ULENS" in up:
        return "MICROLENS"
    if "QSO" in up or "AGN" in up:
        return "AGN_OR_SN"
    if "BY" in up or "UV" in up:
        return "CV_NOVA"
    return "GENERIC_VAR"


def classify_gsa_alert_family(gsa_class: Any, gsa_comment: Any = "") -> str:
    """Parse Cambridge GSA ``Class`` strictly (do NOT treat speculative Comments as labels!)."""
    s = "" if gsa_class is None else str(gsa_class).strip().lower()
    if not s or s in ("nan", "unknown", "unclassified"):
        return "UNKNOWN"
    if "microlens" in s or "ulens" in s:
        return "MICROLENS"
    if any(k in s for k in ("cv", "cataclysmic", "nova", "dwarf nova")):
        return "CV_NOVA"
    if "yso" in s:
        return "YSO"
    if any(k in s for k in ("agn", "qso", "blazar", "sn", "supernova")):
        return "AGN_QSO_SN"
    if any(k in s for k in ("be", "gcas", "lpv", "mira", "symbiotic")):
        return "BE_OR_LPV"
    return "UNKNOWN"


# ---------------------------------------------------------------------------
# 10.5-year NEOWISE-R out-of-event IR audit (W1 sat & <=6" crowding safe)
# ---------------------------------------------------------------------------
def _is_unmasked_moon(val: Any) -> bool:
    if val is None or (isinstance(val, float) and not math.isfinite(val)):
        return True
    s = str(val).strip()
    return s in ("", "0", "00", "0000") or s.startswith("00")


def _fit_sinusoid_r2(t: np.ndarray, y: np.ndarray, dy: np.ndarray, period_d: float) -> tuple[float, float]:
    if len(t) < 5 or not math.isfinite(period_d) or period_d <= 0.0:
        return float("nan"), float("nan")
    w = 2.0 * np.pi / period_d
    X = np.column_stack([np.ones_like(t), np.cos(w * t), np.sin(w * t)])
    wt = 1.0 / np.clip(dy, 1e-3, None) ** 2
    sw = np.sqrt(wt)
    try:
        beta = np.linalg.lstsq(X * sw[:, None], y * sw, rcond=None)[0]
    except np.linalg.LinAlgError:
        return float("nan"), float("nan")
    y_hat = X @ beta
    y_bar = float(np.sum(wt * y) / np.sum(wt))
    ss_tot = float(np.sum(wt * (y - y_bar) ** 2))
    if ss_tot <= 0.0:
        return 0.0, 0.0
    ss_res = float(np.sum(wt * (y - y_hat) ** 2))
    return float(np.clip(1.0 - ss_res / ss_tot, 0.0, 1.0)), float(2.0 * math.hypot(float(beta[1]), float(beta[2])))


def compute_neowise_microlens_metrics(
    df_neo: pd.DataFrame,
    *,
    ra_2017p5: float,
    dec_2017p5: float,
    pmra_masyr: float = 0.0,
    pmdec_masyr: float = 0.0,
    tmax_mjd: float = float("nan"),
    te_d: float = 30.0,
    halo_class: str = "CLEAN_ISOLATED",
    allwise_w1: float = float("nan"),
    max_sep_arcsec: float = 3.0,
) -> dict[str, Any]:
    """Compute out-of-event 10.5-yr NEOWISE-R metrics with W1 saturation & <=6\" crowding guards."""
    aw1 = _to_float(allwise_w1)
    crowded_6arc = str(halo_class or "").strip() in ("GAIA_NEIGHBOR_BLEND_2P5ARC", "GAIA_WING_BLEND_6ARC")
    out: dict[str, Any] = {
        "n_neo_clean_frames": 0,
        "n_neo_visits": 0,
        "neo_out_n_visits": 0,
        "neo_out_n_outbursts": 0,
        "neo_w1_med": float("nan"),
        "neo_w1_range": float("nan"),
        "neo_out_w1_range": float("nan"),
        "neo_out_w1_chi2_red": float("nan"),
        "neo_w1_intra_visit_iqr_med": float("nan"),
        "neo_w1w2_med": float("nan"),
        "neo_ls_period_d": float("nan"),
        "neo_ls_r2": float("nan"),
        "neo_w1_saturated": bool(math.isfinite(aw1) and aw1 < WISE_W1_SATURATION_MAG),
        "neo_crowded_6arc": crowded_6arc,
        "neowise_ir_vetted": False,
        "neowise_vetting_status": "NO_NEOWISE_DETECTION",
        "neo_impostor_var_flag": False,
    }
    if df_neo is None or len(df_neo) == 0:
        return out

    df = df_neo.copy()
    for col in ("ra", "dec", "mjd", "w1mpro", "w1sigmpro", "w2mpro", "w2sigmpro", "qual_frame", "qi_fact", "saa_sep"):
        df[col] = pd.to_numeric(df[col], errors="coerce") if col in df.columns else np.nan

    ok = (
        np.isfinite(df["mjd"].to_numpy())
        & np.isfinite(df["w1mpro"].to_numpy())
        & np.isfinite(df["w1sigmpro"].to_numpy())
        & (df["w1sigmpro"].to_numpy() > 0.0)
        & (df["w1sigmpro"].to_numpy() <= 0.25)
        & np.isfinite(df["ra"].to_numpy())
        & np.isfinite(df["dec"].to_numpy())
    )
    if "qual_frame" in df_neo.columns:
        ok &= df["qual_frame"].fillna(0.0).to_numpy() > 0.0
    if "qi_fact" in df_neo.columns:
        ok &= df["qi_fact"].fillna(0.0).to_numpy() > 0.0
    if "saa_sep" in df_neo.columns:
        ok &= df["saa_sep"].fillna(0.0).to_numpy() > 0.0
    if "moon_masked" in df_neo.columns:
        ok &= np.array([_is_unmasked_moon(v) for v in df["moon_masked"].tolist()], dtype=bool)
    ok_no_cc = ok.copy()
    if "cc_flags" in df_neo.columns:
        ok &= np.array([str(v).strip()[:1] in ("", "0") for v in df["cc_flags"].tolist()], dtype=bool)
    n_no_cc, n_cc = int(np.sum(ok_no_cc)), int(np.sum(ok))

    df = df.loc[ok].copy()
    n_sep = 0
    if len(df) > 0:
        epoch_yr = J2000_EPOCH_YEAR + (df["mjd"].to_numpy(dtype=np.float64) - J2000_MJD) / DAYS_PER_JULIAN_YEAR
        ra_exp, dec_exp = propagate_ra_dec(
            np.full(len(df), ra_2017p5, dtype=np.float64),
            np.full(len(df), dec_2017p5, dtype=np.float64),
            np.full(len(df), pmra_masyr if math.isfinite(_to_float(pmra_masyr)) else 0.0, dtype=np.float64),
            np.full(len(df), pmdec_masyr if math.isfinite(_to_float(pmdec_masyr)) else 0.0, dtype=np.float64),
            from_epoch_yr=GAIA_DR4_EPOCH_YEAR,
            to_epoch_yr=epoch_yr,
        )
        sep = angular_sep_arcsec(ra_exp, dec_exp, df["ra"].to_numpy(dtype=np.float64), df["dec"].to_numpy(dtype=np.float64))
        df = df.loc[sep <= float(max_sep_arcsec)].copy()
        n_sep = int(len(df))

    if len(df) == 0:
        if n_no_cc >= 20 and n_cc < 0.2 * n_no_cc:
            out["neowise_vetting_status"] = "NO_CLEAN_VISITS_CC_FLAG_HALO_OR_SPIKE"
        elif n_cc >= 20 and n_sep < 10:
            out["neowise_vetting_status"] = "NO_CLEAN_VISITS_NEIGHBOR_SEP_GT_3ARC"
        else:
            out["neowise_vetting_status"] = "NO_CLEAN_VISITS_FAINT_OR_SPARSE"
        return out
    out["n_neo_clean_frames"] = int(len(df))

    df = df.sort_values("mjd")
    mjd = df["mjd"].to_numpy(dtype=np.float64)
    df["visit_id"] = np.cumsum(np.diff(mjd, prepend=mjd[0]) > 45.0)

    v_t, v_w1, v_e1, v_iqr, v_w1w2 = [], [], [], [], []
    for _, grp in df.groupby("visit_id", sort=True):
        if len(grp) < 3:
            continue
        w1 = grp["w1mpro"].to_numpy(dtype=np.float64)
        e1 = grp["w1sigmpro"].to_numpy(dtype=np.float64)
        w1_med = float(np.median(w1))
        scatter = float(1.4826 * np.median(np.abs(w1 - w1_med))) if len(w1) > 1 else 0.0
        iqr_v = float(np.percentile(w1, 75) - np.percentile(w1, 25))
        err_visit = max(float(np.median(e1)) / math.sqrt(len(w1)), scatter / math.sqrt(len(w1)), 0.015)
        v_t.append(float(np.median(grp["mjd"].to_numpy(dtype=np.float64))))
        v_w1.append(w1_med)
        v_e1.append(err_visit)
        v_iqr.append(iqr_v)

        w2 = grp["w2mpro"].to_numpy(dtype=np.float64)
        e2 = grp["w2sigmpro"].to_numpy(dtype=np.float64)
        w2_ok = np.isfinite(w2) & np.isfinite(e2) & (e2 > 0.0) & (e2 <= 0.30)
        if np.sum(w2_ok) >= 2:
            v_w1w2.append(w1_med - float(np.median(w2[w2_ok])))

    n_vis = len(v_t)
    out["n_neo_visits"] = int(n_vis)
    if n_vis == 0:
        out["neowise_vetting_status"] = "NO_CLEAN_VISITS_FAINT_OR_SPARSE"
        return out

    vt = np.asarray(v_t, dtype=np.float64)
    vw1 = np.asarray(v_w1, dtype=np.float64)
    ve1 = np.asarray(v_e1, dtype=np.float64)
    med_w1 = float(np.median(vw1))
    iqr_med = float(np.median(np.asarray(v_iqr, dtype=np.float64)))
    out["neo_w1_med"] = med_w1
    out["neo_w1_intra_visit_iqr_med"] = iqr_med
    if v_w1w2:
        out["neo_w1w2_med"] = float(np.median(np.asarray(v_w1w2, dtype=np.float64)))
    if n_vis >= 2:
        out["neo_w1_range"] = float(np.percentile(vw1, 95) - np.percentile(vw1, 5)) if n_vis >= 10 else float(np.max(vw1) - np.min(vw1))

    # Separate out-of-event baseline visits.
    tm = _to_float(tmax_mjd)
    te_safe = max(_to_float(te_d) if math.isfinite(_to_float(te_d)) else 30.0, 5.0)
    win_d = max(3.5 * te_safe, 60.0)
    if math.isfinite(tm):
        out_mask = np.abs(vt - tm) > win_d
    else:
        out_mask = np.ones(n_vis, dtype=bool)
    n_out = int(np.sum(out_mask))
    out["neo_out_n_visits"] = n_out
    out_rng = out_chi2 = float("nan")
    n_out_bursts = 0
    if n_out >= 2:
        ow = vw1[out_mask]
        oe = ve1[out_mask]
        omed = float(np.median(ow))
        out_rng = float(np.percentile(ow, 95) - np.percentile(ow, 5)) if n_out >= 10 else float(np.max(ow) - np.min(ow))
        out_chi2 = float(np.sum(((ow - omed) / oe) ** 2) / max(1, n_out - 1))
        n_out_bursts = int(np.sum((omed - ow) >= np.maximum(0.40, 5.0 * oe)))
        out["neo_out_w1_range"] = out_rng
        out["neo_out_w1_chi2_red"] = out_chi2
        out["neo_out_n_outbursts"] = n_out_bursts

    # Sub-Nyquist Lomb-Scargle strictly over P in [366, 1000] d.
    r2_val = float("nan")
    if n_vis >= 8:
        freqs = np.linspace(1.0 / 1000.0, 1.0 / 366.0, 600)
        pwr = LombScargle(vt, vw1, ve1).power(freqs)
        if len(pwr) > 0 and np.any(np.isfinite(pwr)):
            best_p = float(1.0 / freqs[int(np.nanargmax(pwr))])
            r2_val, _ = _fit_sinusoid_r2(vt, vw1, ve1, best_p)
            out["neo_ls_period_d"] = best_p
            out["neo_ls_r2"] = r2_val

    neo_sat = bool(
        (math.isfinite(med_w1) and med_w1 < WISE_W1_SATURATION_MAG)
        or (math.isfinite(aw1) and aw1 < WISE_W1_SATURATION_MAG)
        or (math.isfinite(iqr_med) and iqr_med >= WISE_INTRA_VISIT_IQR_SAT_MAG)
    )
    ir_vetted = bool(n_vis >= 6 and not neo_sat)
    out["neo_w1_saturated"] = neo_sat
    out["neowise_ir_vetted"] = ir_vetted
    if ir_vetted:
        out["neowise_vetting_status"] = "CROWDED_6ARC_IR_CAUTION" if crowded_6arc else "IR_VETTED_GE6_VISITS"
    elif neo_sat:
        out["neowise_vetting_status"] = "SATURATED_W1_LT_7"
    else:
        out["neowise_vetting_status"] = "FEWER_THAN_6_CLEAN_VISITS"

    out["neo_impostor_var_flag"] = bool(
        ir_vetted
        and (not crowded_6arc)
        and n_out >= 5
        and math.isfinite(out_rng)
        and math.isfinite(out_chi2)
        and (
            (out_rng >= 0.50 and out_chi2 >= 12.0)
            or (n_vis >= 8 and out_rng >= 0.35 and math.isfinite(r2_val) and r2_val >= 0.72)
        )
    )
    return out


# ---------------------------------------------------------------------------
# Unclipped SNAD ZTF DR out-of-event & in-event microlensing audit
# ---------------------------------------------------------------------------
def _build_lunar_diurnal_alias_intervals() -> tuple[np.ndarray, np.ndarray]:
    raw: list[tuple[float, float]] = [
        (0.5 - 0.015, 0.5 + 0.015),
        (0.5 * SIDEREAL_FREQ_INV_DAY - 0.015, 0.5 * SIDEREAL_FREQ_INV_DAY + 0.015),
    ]
    for k in range(1, 25):
        tol = 0.025 if k <= 4 else 0.010
        raw.append((float(k) - tol, float(k) + tol))
        raw.append((k * SIDEREAL_FREQ_INV_DAY - tol, k * SIDEREAL_FREQ_INV_DAY + tol))
    for q in range(2, 8):
        val = 1.0 / q
        raw.append((val - 0.005, val + 0.005))
        raw.append((val * SIDEREAL_FREQ_INV_DAY - 0.005, val * SIDEREAL_FREQ_INV_DAY + 0.005))
    lf = 1.0 / SYNODIC_MONTH_D
    for m in (1, 2, 3, 4):
        raw.append((m * lf - 0.003, m * lf + 0.003))
    for k in range(1, 11):
        for m in (1, 2):
            tol = 0.0065 if k == 1 else 0.005
            for base in (float(k), k * SIDEREAL_FREQ_INV_DAY):
                raw.append((base - m * lf - tol, base - m * lf + tol))
                raw.append((base + m * lf - tol, base + m * lf + tol))
    raw.sort()
    merged = [raw[0]]
    for lo, hi in raw[1:]:
        if lo <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], hi))
        else:
            merged.append((lo, hi))
    return np.array([x[0] for x in merged]), np.array([x[1] for x in merged])


_ALIAS_LO, _ALIAS_HI = _build_lunar_diurnal_alias_intervals()


def is_lunar_or_diurnal_alias(f_arr: np.ndarray) -> np.ndarray:
    arr = np.atleast_1d(np.asarray(f_arr, dtype=np.float64))
    bad = ~np.isfinite(arr) | (arr <= 0.0)
    m = (~bad) & (arr >= _ALIAS_LO[0]) & (arr <= _ALIAS_HI[-1])
    if np.any(m):
        fs = arr[m]
        idx = np.searchsorted(_ALIAS_HI, fs, side="left")
        in_r = idx < len(_ALIAS_HI)
        bs = np.zeros(len(fs), dtype=bool)
        if np.any(in_r):
            bs[in_r] = fs[in_r] >= _ALIAS_LO[idx[in_r]]
        bad[m] = bs
    return bad.reshape(f_arr.shape) if np.ndim(f_arr) > 0 else bad[0]


def compute_trimmed_chi2_red(y_rel: np.ndarray, dy: np.ndarray, n_trim: int = 2) -> float:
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


def _harmonic_lono_log10_fap(t: np.ndarray, y: np.ndarray, dy: np.ndarray, period_d: float) -> tuple[float, float]:
    """Return ``(amp_p2p_mag, lono_log10_fap)`` for a 2-harmonic fit dropping the densest night."""
    if len(t) < 20 or not math.isfinite(period_d) or period_d <= 0.0:
        return float("nan"), float("nan")

    def _fit_one(tt: np.ndarray, yy: np.ndarray, ee: np.ndarray) -> tuple[float, float]:
        n = len(tt)
        if n < 12:
            return float("nan"), float("nan")
        w = 2.0 * np.pi / period_d
        X = np.column_stack([np.ones(n), np.cos(w * tt), np.sin(w * tt), np.cos(2 * w * tt), np.sin(2 * w * tt)])
        sw = 1.0 / np.maximum(ee, 1e-3)
        try:
            beta = np.linalg.lstsq(X * sw[:, None], yy * sw, rcond=None)[0]
        except np.linalg.LinAlgError:
            return float("nan"), float("nan")
        y_bar = float(np.sum((sw * sw) * yy) / np.sum(sw * sw))
        rss0 = float(np.sum(((yy - y_bar) * sw) ** 2))
        rss1 = float(np.sum(((yy - (X @ beta)) * sw) ** 2))
        dof2 = max(1, n - 5)
        if rss1 <= 0.0 or rss0 <= rss1:
            return 0.0, 0.0
        f_stat = ((rss0 - rss1) / 4.0) / (rss1 / dof2)
        from scipy.stats import f as f_dist
        sf = float(f_dist.sf(f_stat, 4, dof2))
        lfap = float(math.log10(max(sf, 1e-300)))
        ph = np.linspace(0.0, 2.0 * np.pi, 64, endpoint=False)
        curve = beta[1] * np.cos(ph) + beta[2] * np.sin(ph) + beta[3] * np.cos(2 * ph) + beta[4] * np.sin(2 * ph)
        return float(np.ptp(curve)), lfap

    amp, _ = _fit_one(t, y, dy)
    nights = np.floor(t - 0.5).astype(np.int64)
    uniq, cnts = np.unique(nights, return_counts=True)
    if len(uniq) < 4:
        return amp, 0.0
    worst = uniq[int(np.argmax(cnts))]
    m = nights != worst
    _, lono = _fit_one(t[m], y[m], dy[m])
    return amp, lono


def align_ztf_out_of_event(
    df_ztf: pd.DataFrame,
    *,
    ra_deg: float,
    dec_deg: float,
    tmax_bjd_tdb: float = float("nan"),
    te_d: float = 30.0,
) -> pd.DataFrame:
    """Clean ``catflags == 0`` ZTF DR, convert ``HMJD_UTC -> BJD_TDB`` (Trap #21), and align per OID."""
    cols = ["oid", "filtercode", "bjd_tdb", "mag", "magerr", "y_rel", "is_out_of_event"]
    if df_ztf is None or len(df_ztf) == 0:
        return pd.DataFrame(columns=cols)
    df = df_ztf.copy()
    for c in ("mjd", "mag", "magerr", "catflags"):
        df[c] = pd.to_numeric(df[c], errors="coerce") if c in df.columns else np.nan
    df["filtercode"] = df["filtercode"].astype(str).str.strip().str.lower()
    df["oid"] = df["oid"].astype(str).str.strip()
    ok = (
        np.isfinite(df["mjd"].to_numpy())
        & np.isfinite(df["mag"].to_numpy())
        & np.isfinite(df["magerr"].to_numpy())
        & (df["magerr"].to_numpy() > 0.0)
        & (df["catflags"].fillna(1.0).to_numpy() == 0.0)
        & df["filtercode"].isin(["zg", "zr", "zi"]).to_numpy()
    )
    df = df.loc[ok].copy()
    if len(df) == 0:
        return pd.DataFrame(columns=cols)

    df["bjd_tdb"] = hmjd_utc_to_bjd_tdb(df["mjd"].to_numpy(dtype=np.float64), ra_deg, dec_deg)
    tm = _to_float(tmax_bjd_tdb)
    te_safe = max(_to_float(te_d) if math.isfinite(_to_float(te_d)) else 30.0, 5.0)
    win = max(3.5 * te_safe, 60.0)
    if math.isfinite(tm):
        df["is_out_of_event"] = np.abs(df["bjd_tdb"].to_numpy(dtype=np.float64) - tm) > win
    else:
        df["is_out_of_event"] = True

    parts = []
    for (_, _), grp in df.groupby(["filtercode", "oid"], sort=False):
        if len(grp) < 5:
            continue
        g = grp.copy()
        out_m = g["is_out_of_event"].to_numpy(dtype=bool)
        if int(np.sum(out_m)) >= 10:
            zp = float(np.median(g["mag"].to_numpy(dtype=np.float64)[out_m]))
        else:
            zp = float(np.median(g["mag"].to_numpy(dtype=np.float64)))
        g["y_rel"] = g["mag"].to_numpy(dtype=np.float64) - zp
        parts.append(g)
    if not parts:
        return pd.DataFrame(columns=cols)
    return pd.concat(parts, ignore_index=True).sort_values("bjd_tdb").reset_index(drop=True)


def analyze_ztf_microlens_curve(
    df_ztf: pd.DataFrame,
    *,
    ra_deg: float,
    dec_deg: float,
    tmax_bjd_tdb: float,
    te_d: float,
    phot_g_mean_mag: float,
    halo_class: str = "CLEAN_ISOLATED",
) -> dict[str, Any]:
    """Run unclipped dual-band SNAD ZTF DR microlensing audit (repeating outburst + baseline + peak)."""
    gmag = _to_float(phot_g_mean_mag)
    sat = bool(math.isfinite(gmag) and gmag < 12.5)
    out: dict[str, Any] = {
        "ztf_saturated_bright": sat,
        "n_ztf_clean": 0,
        "n_ztf_out_of_event": 0,
        "n_ztf_out_nights": 0,
        "n_ztf_in_event": 0,
        "ztf_clean_vettable": False,
        "ztf_out_chi2_trim": float("nan"),
        "ztf_out_range_98_02": float("nan"),
        "ztf_n_repeating_outburst_nights": 0,
        "ztf_n_outburst_episodes_35d": 0,
        "ztf_repeating_outburst_flag": False,
        "ztf_variable_baseline_flag": False,
        "ztf_periodic_baseline_flag": False,
        "ztf_ls_period_d": float("nan"),
        "ztf_ls_amp_p2p_mag": float("nan"),
        "ztf_ls_lono_log10_fap": float("nan"),
        "ztf_caught_event": False,
        "ztf_in_event_dg_mag": float("nan"),
        "ztf_in_event_dr_mag": float("nan"),
        "ztf_in_event_color_diff": float("nan"),
        "ztf_in_event_n_pairs_12h": 0,
        "ztf_in_event_paired_color_diff_12h": float("nan"),
    }
    df = align_ztf_out_of_event(df_ztf, ra_deg=ra_deg, dec_deg=dec_deg, tmax_bjd_tdb=tmax_bjd_tdb, te_d=te_d)
    if len(df) == 0:
        return out
    out["n_ztf_clean"] = int(len(df))
    if sat or len(df) < 40 or str(halo_class or "").strip() != "CLEAN_ISOLATED":
        return out

    # Use zg + zr for dual-band checks.
    gr = df[df["filtercode"].isin(["zg", "zr"])].copy()
    if len(gr) < 35:
        return out
    out["ztf_clean_vettable"] = True

    t = gr["bjd_tdb"].to_numpy(dtype=np.float64)
    y = gr["y_rel"].to_numpy(dtype=np.float64)
    e_raw = gr["magerr"].to_numpy(dtype=np.float64)
    fc = gr["filtercode"].to_numpy()
    med_err = float(np.median(e_raw))
    # Trap #1 bright-side heteroscedastic floor.
    e_eff = np.where(y < 0.0, np.maximum(e_raw, med_err), e_raw)

    tm = _to_float(tmax_bjd_tdb)
    te_safe = max(_to_float(te_d) if math.isfinite(_to_float(te_d)) else 30.0, 5.0)
    win_base = max(3.5 * te_safe, 45.0)
    win_rep = max(4.0 * te_safe, 60.0)
    if math.isfinite(tm):
        m_out = np.abs(t - tm) > win_base
        m_rep = np.abs(t - tm) > win_rep
        m_in = np.abs(t - tm) <= max(1.5 * te_safe, 10.0)
    else:
        m_out = np.ones(len(t), dtype=bool)
        m_rep = np.ones(len(t), dtype=bool)
        m_in = np.zeros(len(t), dtype=bool)

    n_out = int(np.sum(m_out))
    out["n_ztf_out_of_event"] = n_out
    out["n_ztf_in_event"] = int(np.sum(m_in))

    # 1. In-event peak confirmation & dual-band achromaticity.
    if int(np.sum(m_in)) >= 3:
        t_in, y_in, e_in, fc_in = t[m_in], y[m_in], e_eff[m_in], fc[m_in]
        ng_in = int(len(np.unique(np.floor(t_in - 0.5).astype(np.int64))))
        med_in = float(np.median(y_in))
        if ng_in >= 2 and med_in <= -max(0.15, 4.0 * med_err):
            out["ztf_caught_event"] = True
        if int(np.sum(fc_in == "zg")) >= 2:
            out["ztf_in_event_dg_mag"] = float(-np.median(y_in[fc_in == "zg"]))
        if int(np.sum(fc_in == "zr")) >= 2:
            out["ztf_in_event_dr_mag"] = float(-np.median(y_in[fc_in == "zr"]))
        if math.isfinite(out["ztf_in_event_dg_mag"]) and math.isfinite(out["ztf_in_event_dr_mag"]):
            out["ztf_in_event_color_diff"] = float(abs(out["ztf_in_event_dg_mag"] - out["ztf_in_event_dr_mag"]))
        mg_in = fc_in == "zg"
        mr_in = fc_in == "zr"
        if np.any(mg_in) and np.any(mr_in):
            tg_in, yg_in = t_in[mg_in], y_in[mg_in]
            tr_in, yr_in = t_in[mr_in], y_in[mr_in]
            paired_diffs: list[float] = []
            for tg, yg in zip(tg_in, yg_in):
                dt_gr = np.abs(tr_in - tg)
                j = int(np.argmin(dt_gr))
                if float(dt_gr[j]) <= 0.5:
                    paired_diffs.append(float(yg - yr_in[j]))
            out["ztf_in_event_n_pairs_12h"] = int(len(paired_diffs))
            if paired_diffs:
                out["ztf_in_event_paired_color_diff_12h"] = float(abs(np.median(paired_diffs)))

    if n_out < 40:
        return out
    t_o, y_o, e_o, fc_o = t[m_out], y[m_out], e_eff[m_out], fc[m_out]
    nights_o = np.floor(t_o - 0.5).astype(np.int64)
    n_ng_o = int(len(np.unique(nights_o)))
    out["n_ztf_out_nights"] = n_ng_o
    if n_ng_o < 20:
        return out

    # 2. Out-of-event baseline variability (require both bands active when both have >= 15 pts).
    chi2_o = compute_trimmed_chi2_red(y_o, e_o, n_trim=2)
    rng_o = float(np.percentile(y_o, 98) - np.percentile(y_o, 2))
    out["ztf_out_chi2_trim"] = chi2_o
    out["ztf_out_range_98_02"] = rng_o
    dual_ok = True
    if int(np.sum(fc_o == "zg")) >= 15 and int(np.sum(fc_o == "zr")) >= 15:
        c2g = compute_trimmed_chi2_red(y_o[fc_o == "zg"], e_o[fc_o == "zg"], n_trim=2)
        c2r = compute_trimmed_chi2_red(y_o[fc_o == "zr"], e_o[fc_o == "zr"], n_trim=2)
        dual_ok = (math.isfinite(c2g) and c2g >= 4.0) and (math.isfinite(c2r) and c2r >= 4.0)
    out["ztf_variable_baseline_flag"] = bool(
        math.isfinite(chi2_o) and chi2_o >= 12.0 and rng_o >= 0.45 and dual_ok
    )

    # 3. Out-of-event repeating outbursts (reject single-frame glints reverting < 4 min later).
    t_r, y_r, e_r = t[m_rep], y[m_rep], e_eff[m_rep]
    bright_idx = np.where(y_r <= -np.maximum(0.30, 5.0 * e_r))[0]
    clean_b_times = []
    for bi in bright_idx:
        dt = np.abs(t_r - t_r[bi])
        reverted = np.any((dt > 1e-5) & (dt <= 0.0028) & (y_r > -0.10))
        if not reverted:
            clean_b_times.append(t_r[bi])
    if clean_b_times:
        tb = np.sort(np.asarray(clean_b_times, dtype=np.float64))
        nb = np.floor(tb - 0.5).astype(np.int64)
        uniq_b = np.unique(nb)
        out["ztf_n_repeating_outburst_nights"] = int(len(uniq_b))
        # Cluster bright out-of-event nights separated by >35 d into distinct episodes (>=2 nights/episode).
        if len(uniq_b) >= 2:
            ep_ids = np.cumsum(np.diff(uniq_b, prepend=uniq_b[0]) > 35)
            out["ztf_n_outburst_episodes_35d"] = int(np.sum(np.bincount(ep_ids) >= 2))
            # Preserve legacy trigger: >=2 distinct bright nights within a 35-day cluster.
            if int(np.min(np.diff(uniq_b))) <= 35:
                out["ztf_repeating_outburst_flag"] = True

    # 4. Out-of-event periodic variability (0.05-24 c/d, Trap #14/#15 mask, dual-band LONO <= -12).
    med_eo = max(float(np.median(e_o)), 0.005)
    e_hom = np.full_like(y_o, med_eo)
    freqs = np.linspace(0.05, 24.0, 12000)
    pwr = LombScargle(t_o, y_o, e_hom).power(freqs)
    pwr_c = np.where(is_lunar_or_diurnal_alias(freqs), -1.0, pwr)
    if np.any(pwr_c > 0.0):
        best_p = float(1.0 / freqs[int(np.argmax(pwr_c))])
        amp_p, lono_p = _harmonic_lono_log10_fap(t_o, y_o, e_hom, best_p)
        band_ok = True
        if int(np.sum(fc_o == "zg")) >= 15 and int(np.sum(fc_o == "zr")) >= 15:
            _, lg = _harmonic_lono_log10_fap(t_o[fc_o == "zg"], y_o[fc_o == "zg"], e_hom[fc_o == "zg"], best_p)
            _, lr = _harmonic_lono_log10_fap(t_o[fc_o == "zr"], y_o[fc_o == "zr"], e_hom[fc_o == "zr"], best_p)
            band_ok = (math.isfinite(lg) and lg <= -3.0) and (math.isfinite(lr) and lr <= -3.0)
        if math.isfinite(lono_p) and lono_p <= -12.0 and math.isfinite(amp_p) and amp_p >= 0.15 and band_ok:
            out["ztf_periodic_baseline_flag"] = True
            out["ztf_ls_period_d"] = best_p
            out["ztf_ls_amp_p2p_mag"] = amp_p
            out["ztf_ls_lono_log10_fap"] = lono_p
    return out


# ---------------------------------------------------------------------------
# Non-circular blind & full multi-survey 5-bucket classifiers
# ---------------------------------------------------------------------------
def _compute_vetting_coverage(row: dict[str, Any]) -> str:
    z_ok = _is_true(row.get("ztf_clean_vettable"))
    n_ok = _is_true(row.get("neowise_ir_vetted")) and (not _is_true(row.get("neo_crowded_6arc")))
    if z_ok and n_ok:
        return "ZTF_AND_NEOWISE"
    if z_ok:
        return "ZTF_ONLY"
    if n_ok:
        return "NEOWISE_ONLY"
    return "GAIA_ONLY_NO_CLEAN_OPT_IR"


def _core_classify(row: dict[str, Any], *, use_external_labels: bool) -> tuple[str, str, str, str]:
    tags: list[str] = []
    cov = _compute_vetting_coverage(row)

    if _is_true(row.get("degenerate_fit_veto")):
        vr = str(row.get("degenerate_veto_reason", "") or "").strip()
        if vr:
            tags.extend([t for t in vr.split(",") if t])
        return BUCKET_DEGENERATE_PINNED_OR_SCANANGLE_ARTIFACT, vr.split(",")[0] if vr else "DEGENERATE_FIT", cov, ",".join(tags)

    # Blind impostor evidence (Gaia DR4 + DR3 + AllWISE + NEOWISE-R + ZTF DR).
    imp_tags: list[str] = []
    if _is_true(row.get("ztf_repeating_outburst_flag")):
        imp_tags.append("ZTF_REPEATING_OUTBURST")
    if _is_true(row.get("ztf_variable_baseline_flag")):
        imp_tags.append("ZTF_VARIABLE_BASELINE")
    if _is_true(row.get("ztf_periodic_baseline_flag")):
        imp_tags.append("ZTF_PERIODIC_BASELINE")
    if _is_true(row.get("neo_impostor_var_flag")):
        imp_tags.append("NEOWISE_OUT_OF_EVENT_VAR")

    # Unblended unsaturated AllWISE AGN / YSO colors.
    aw1 = _to_float(row.get("allwise_w1"))
    aw2 = _to_float(row.get("allwise_w2"))
    aw3 = _to_float(row.get("allwise_w3"))
    b_gal = _to_float(row.get("b"))
    halo_cls = str(row.get("halo_class", "CLEAN_ISOLATED") or "CLEAN_ISOLATED").strip()
    unblended_wise = (halo_cls not in ("GAIA_NEIGHBOR_BLEND_2P5ARC", "GAIA_WING_BLEND_6ARC")) and (not math.isfinite(aw1) or aw1 >= WISE_W1_SATURATION_MAG)
    if unblended_wise and math.isfinite(aw1) and math.isfinite(aw2):
        w1w2 = aw1 - aw2
        if w1w2 >= 0.80:
            imp_tags.append("ALLWISE_AGN_COLOR")
        elif math.isfinite(aw3) and math.isfinite(b_gal) and abs(b_gal) > 5.0 and w1w2 >= 0.45 and (aw2 - aw3) >= 1.80:
            imp_tags.append("ALLWISE_YSO_DISK_COLOR")

    if _is_true(row.get("in_vari_flaring_star")):
        imp_tags.append("DR4_VARI_FLARING")
    if _is_true(row.get("in_vari_eb")):
        imp_tags.append("DR4_VARI_EB")
    if _is_true(row.get("in_vari_agn")):
        imp_tags.append("DR4_VARI_AGN")
    if _is_true(row.get("in_galaxy_candidates")):
        imp_tags.append("DR4_GALAXY_CAND")

    # External human/survey labels strictly excluded in blind mode!
    vsx_prov = str(row.get("vsx_provenance", "NOT_IN_VSX") or "NOT_IN_VSX").strip()
    vsx_type_raw = "" if row.get("vsx_type") is None else str(row.get("vsx_type")).strip()
    vsx_uncertain = ":" in vsx_type_raw
    vsx_fam = classify_vsx_microlens_family(row.get("vsx_type", ""), row.get("vsx_name", ""))
    variable_source_needs_baseline = False
    if use_external_labels:
        # Rule A: Uncertain ':' tag on a single Gaia alert (e.g. Gaia19dae = UV:) must NOT demote to Bucket 4.
        if vsx_prov == "VSX_GAIA_ALERT" and vsx_uncertain and vsx_fam in (
            "CV_NOVA", "YSO_OR_FUOR", "BE_GCAS", "LPV_MIRA_SR", "AGN_OR_SN", "PERIODIC_EB_OR_PULS"
        ):
            tags.append("VSX_UNCERTAIN_GAIA_ALERT_TAG")
        # Rule B: Smooth periodic background variable (e.g. OGLE-BLG-ELL-010538) can be microlensed.
        elif vsx_prov in ("VSX_INDEPENDENT", "VSX_GAIA_ALERT") and vsx_fam == "PERIODIC_EB_OR_PULS":
            tags.append("VSX_PERIODIC_VARIABLE_SOURCE")
            variable_source_needs_baseline = True
        # Rule C: Firm eruptive / extragalactic / LPV contaminants route to Bucket 4 review.
        elif vsx_prov in ("VSX_INDEPENDENT", "VSX_GAIA_ALERT") and vsx_fam in (
            "CV_NOVA", "YSO_OR_FUOR", "BE_GCAS", "LPV_MIRA_SR", "AGN_OR_SN"
        ):
            imp_tags.append(f"VSX_{vsx_prov.replace('VSX_', '')}_{vsx_fam}")
        gsa_fam = classify_gsa_alert_family(row.get("gsa_class", ""), row.get("gsa_comment", ""))
        if gsa_fam in ("CV_NOVA", "YSO", "AGN_QSO_SN", "BE_OR_LPV"):
            imp_tags.append(f"GSA_CLASS_{gsa_fam}")
        n_gsa_ep = _to_float(row.get("n_gsa_distinct_episodes"))
        if math.isfinite(n_gsa_ep) and n_gsa_ep >= 2:
            imp_tags.append("GSA_REPEATING_ALERT_EPISODES")

    tags.extend(imp_tags)
    if _is_true(row.get("neo_w1_saturated")):
        tags.append("NEOWISE_W1_SATURATED")
    if _is_true(row.get("pinned_pi_e_zero_error")):
        tags.append("TRAP22_PINNED_PI_E_ERR0")
    if _is_true(row.get("theta_e_negative")):
        tags.append("TRAP22_NEG_THETA_E")
    if _is_true(row.get("ztf_caught_event")):
        tags.append("ZTF_PEAK_CONFIRMED")
    if _is_true(row.get("in_nss_two_body_orbit")):
        tags.append("DR4_NSS_BINARY")
    if _is_true(row.get("in_nss_acceleration_astro")):
        tags.append("DR4_NSS_ACCEL_ASTRO")
    if _is_true(row.get("in_vari_short_timescale")):
        tags.append("DR4_VARI_SHORT_TIMESCALE")

    if imp_tags:
        if any("OUTBURST" in t or "CV_NOVA" in t or "FLARING" in t or "REPEATING_ALERT" in t for t in imp_tags):
            sub = "REPEATING_CV_NOVA_OR_FLARE_IMPOSTOR"
        elif any("YSO" in t for t in imp_tags):
            sub = "YSO_OR_DISK_IMPOSTOR"
        elif any("AGN" in t or "GALAXY" in t for t in imp_tags):
            sub = "AGN_OR_GALAXY_IMPOSTOR"
        elif any("PERIODIC" in t or "EB" in t for t in imp_tags):
            sub = "PERIODIC_EB_OR_PULS_IMPOSTOR"
        else:
            sub = "LPV_OR_IR_VARIABLE_IMPOSTOR"
        return BUCKET_REPEATING_ERUPTIVE_OR_VARIABLE_IMPOSTOR, sub, cov, ",".join(tags)

    # Bucket 3: Crowded <=2.5" blend or ambiguous/weakly constrained fit.
    te = _to_float(row.get("te_used_d"))
    te_err = _to_float(row.get("te_err_used_d"))
    u0 = _to_float(row.get("u0_used"))
    c2 = _to_float(row.get("min_phot_chi2_dof"))
    amb_reasons: list[str] = []
    if halo_cls == "GAIA_NEIGHBOR_BLEND_2P5ARC":
        amb_reasons.append("SEVERE_2P5ARC_NEIGHBOR_BLEND")
    if not (math.isfinite(te) and math.isfinite(te_err) and te_err > 0.0 and (te / te_err) >= 2.0):
        amb_reasons.append("WEAK_TE_CONSTRAINT")
    if math.isfinite(u0) and abs(u0) > 1.0:
        amb_reasons.append("SHALLOW_U0_GT_1P0")
    if math.isfinite(c2) and c2 > 5.0:
        amb_reasons.append("MODERATE_PHOT_CHI2_GT_5")
    if _is_true(row.get("unphysical_blending_fs")):
        amb_reasons.append("UNPHYSICAL_BLENDING_FS")
    if (
        use_external_labels
        and variable_source_needs_baseline
        and cov == "GAIA_ONLY_NO_CLEAN_OPT_IR"
    ):
        amb_reasons.append("VARIABLE_SOURCE_NEEDS_BASELINE_MODEL")
    if (
        use_external_labels
        and vsx_prov == "VSX_GAIA_DR_AUTO"
        and vsx_fam in ("LPV_MIRA_SR", "PERIODIC_EB_OR_PULS", "CV_NOVA", "YSO_OR_FUOR", "AGN_OR_SN")
        and cov == "GAIA_ONLY_NO_CLEAN_OPT_IR"
    ):
        amb_reasons.append("DR3_CONFLICTING_VAR_CLASS")
    if amb_reasons:
        tags.extend(amb_reasons)
        return BUCKET_CROWDED_BLEND_OR_AMBIGUOUS_FOLLOWUP, amb_reasons[0], cov, ",".join(tags)

    # Bucket 1: Clean astrometric (valid theta_E) or long-timescale (t_E >= 100 d) dark-lens candidates!
    m_lens = _to_float(row.get("m_lens_msun"))
    th_ok = _is_true(row.get("astrom_theta_e_valid"))
    long_te_ok = bool(
        math.isfinite(te) and te >= 100.0
        and math.isfinite(te_err) and te_err > 0.0 and (te / te_err) >= 3.0
        and math.isfinite(u0) and abs(u0) <= 0.75
    )
    if th_ok or long_te_ok:
        if math.isfinite(m_lens):
            sub = "JOINT_MASS_ASTROMETRIC_DARK_LENS_CANDIDATE"
        elif th_ok:
            sub = "CLEAN_ASTROMETRIC_THETA_E_CANDIDATE"
        else:
            sub = "LONG_TE_GE100D_HEAVY_LENS_CANDIDATE"
        return BUCKET_CLEAN_ASTROMETRIC_OR_LONG_TE_DARK_LENS, sub, cov, ",".join(tags)

    # Bucket 2: Clean standard photometric microlensing candidates.
    return BUCKET_CLEAN_STANDARD_PHOTOMETRIC_MICROLENS, "CLEAN_SINGLE_BUMP_MICROLENS", cov, ",".join(tags)


def classify_blind_microlens(row: dict[str, Any]) -> str:
    """Strictly blind classifier (ZERO VSX or GSA labels) for non-circular benchmarking."""
    b, _, _, _ = _core_classify(row, use_external_labels=False)
    return b


def classify_dr4_microlens_candidate(row: dict[str, Any]) -> tuple[str, str, str, str]:
    """Final 5-bucket classifier returning ``(final_bucket, sub_class, vetting_coverage, evidence_tags)``."""
    return _core_classify(row, use_external_labels=True)
