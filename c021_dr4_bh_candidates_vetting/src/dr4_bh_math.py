"""Core math, astrophysics, IR/optical vetting & 5-bucket classifier for Color #21 (Gaia DR4 BHs).

Audits 100% of ``gaiadr4.bh_two_body_orbit`` (126 candidate rows; 26 Confidence Level 1
``Gaia-BH1..26``, 29 Confidence Level 2 unnamed, 71 Confidence Level 3 officially refuted)
using:
- Exact Gaia DR4 reference epoch (``ref_epoch = 2017.5``, ``MJD = 57936.375``) coordinate
  propagation and DR3-vs-DR4 split-ID self-match exclusion in ``<= 30"`` IRSA neighbor cones.
- **Trap #20**: Unrefuted LPV photocenter-jitter impostors (including Level-1 ``Gaia-BH15``
  claiming ``37.4 Msun`` around an ``M_G,0 = -3.16`` LPV/AGB giant!), supergiant-glare hosts,
  unconstrained-mass (``m2_lower = NaN``) solutions, ``e -> 0.99`` periastron-spike artifacts,
  and ESA TAP CSV UTF-8 mojibake (missing ``charset=utf-8`` on ``text/csv``).
- Dual-band Planck glare test at **both** Gaia ``G`` (``585 nm`` astrometric photocenter band)
  and Gaia ``RVS`` (``860 nm`` spectroscopic band) with ``BC_G(Teff)`` bolometric correction for
  **both** a single MS companion (``m2_lower``) and an equal-mass inner binary (``2 x MS(m2_lower/2)``).
- Eggleton (1983) Roche-lobe filling (``R1 / R_L1``) and tidal ellipsoidal semi-amplitude prediction.
- 10.5-year NEOWISE-R single-exposure IR metrics (``sep <= 3.0"`` per exposure, ``W2`` upper-limit
  safe, sub-Nyquist ``[366, 1000] d`` Lomb-Scargle).
- Unclipped dual-band SNAD ZTF DR forced + blind ``BLS`` (``P/k``, Trap #14/#17/#18) and
  ``RFFT+LS`` (Trap #14/#15 lunar-diurnal beat mask, ``±1..3 c/d`` alias resolution, ``LONO``)
  for Trap #16 hierarchical-triple / eclipsing-binary detection.

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import math
import re
from typing import Any

import numpy as np
import pandas as pd
from astropy.timeseries import BoxLeastSquares, LombScargle

SAFE_NA_VALUES: list[str] = ["", "null", "NULL", "nan", "NaN"]

GAIA_DR4_EPOCH_YEAR = 2017.5
GAIA_DR3_EPOCH_YEAR = 2016.0
J2000_EPOCH_YEAR = 2000.0
J2000_MJD = 51544.5
GAIA_DR4_REF_MJD = J2000_MJD + (GAIA_DR4_EPOCH_YEAR - J2000_EPOCH_YEAR) * 365.25  # 57936.375
GAIA_DR3_REF_MJD = J2000_MJD + (GAIA_DR3_EPOCH_YEAR - J2000_EPOCH_YEAR) * 365.25  # 57388.5
DAYS_PER_JULIAN_YEAR = 365.25
AU_KM = 149597870.7

SIDEREAL_FREQ_INV_DAY = 1.002737909350795
SYNODIC_MONTH_D = 29.530588

# hc / (lambda * k_B) in Kelvin for Gaia G (585 nm) and Gaia RVS (860 nm).
_HC_KB_NM_K = 1.43877688e7
_HC_KB_585NM_K = _HC_KB_NM_K / 585.0
_HC_KB_860NM_K = _HC_KB_NM_K / 860.0

# Final 5 mutually exclusive vetting buckets for Color #21.
BUCKET_CLEAN_DORMANT_BH_ZTF_VETTED = "CLEAN_DORMANT_BH_ZTF_VETTED"
BUCKET_DORMANT_BH_SOUTH_OR_BRIGHT = "CLEAN_DORMANT_BH_SOUTH_OR_BRIGHT"
BUCKET_GLARE_OR_MASS_GAP_NEEDING_SPECTRA = "LUMINOUS_HOST_GLARE_OR_MASS_GAP_NEEDING_SPECTRA"
BUCKET_LPV_JITTER_EB_OR_TRIPLE_IMPOSTOR = "LPV_PHOTOCENTER_JITTER_EB_OR_TRIPLE_IMPOSTOR"
BUCKET_GAIA_DR4_REFUTED_OR_SPURIOUS_ORBIT = "GAIA_DR4_REFUTED_OR_SPURIOUS_ORBIT"

ALL_BUCKETS: tuple[str, ...] = (
    BUCKET_CLEAN_DORMANT_BH_ZTF_VETTED,
    BUCKET_DORMANT_BH_SOUTH_OR_BRIGHT,
    BUCKET_GLARE_OR_MASS_GAP_NEEDING_SPECTRA,
    BUCKET_LPV_JITTER_EB_OR_TRIPLE_IMPOSTOR,
    BUCKET_GAIA_DR4_REFUTED_OR_SPURIOUS_ORBIT,
)

WISE_W1_SATURATION_MAG = 7.0
WISE_INTRA_VISIT_IQR_SAT_MAG = 0.30

# Empirical monotonic (BP - RP)_0 -> Teff (K) table calibrated from hot sdB through M-dwarfs.
_BPRP_GRID = np.array([-0.60, -0.45, -0.30, -0.15, 0.00, 0.20, 0.40, 0.60, 0.82, 1.00, 1.20, 1.45, 1.75, 2.20, 2.80, 3.60, 5.00])
_TEFF_GRID = np.array([34000.0, 28000.0, 21000.0, 14500.0, 9900.0, 8250.0, 7100.0, 6400.0, 5772.0, 5280.0, 4800.0, 4350.0, 3950.0, 3550.0, 3180.0, 2850.0, 2500.0])

# Empirical Gaia G-band bolometric correction BC_G(Teff) (mag), calibrated to Andrae+18 / Pecaut & Mamajek.
_BC_TEFF_GRID = np.array([2500.0, 3000.0, 3500.0, 4000.0, 4500.0, 5000.0, 5772.0, 6500.0, 7500.0, 10000.0, 15000.0, 22000.0, 30000.0, 40000.0])
_BC_G_GRID = np.array([-2.90, -1.95, -1.15, -0.62, -0.32, -0.15, -0.07, 0.02, 0.06, -0.25, -1.05, -1.95, -2.85, -3.65])

_VSX_ECLIPSER_RE = re.compile(r"^(?:EA|EB|EW|EC|E|ED|ESD|EL|EP)(?:[:/+]|$)", re.IGNORECASE)
_VSX_LPV_RE = re.compile(r"^(?:M|SR|SRA|SRB|SRC|SRD|SRS|L|LB|LC|LPV|MIRA|RV|RVA|RVB)(?:[:/+]|$)", re.IGNORECASE)
_VSX_BE_RE = re.compile(r"^(?:GCAS|BE|SDOR|WR|UVN)(?:[:/+]|$)", re.IGNORECASE)
_VSX_CV_RE = re.compile(r"^(?:CV|UG|UGSU|UGSS|UGZ|NL|AM|DQ|EA/WD|NA|NB|NC|NR)(?:[:/+]|$)", re.IGNORECASE)
_VSX_NON_EB_RE = re.compile(r"^(?:RR|RRAB|RRC|DSCT|HADS|SXPHE|CEP|DCEP|CW|BCEP|SPB|GDOR|BY|RS|ROT|ELL|ACV|ZZ)(?:[:/+]|$)", re.IGNORECASE)


def _to_float(val: Any) -> float:
    """Convert any scalar safely to a finite float or NaN."""
    if val is None or isinstance(val, (bool, np.bool_)):
        return float("nan")
    try:
        x = float(val)
    except (TypeError, ValueError):
        return float("nan")
    return x if math.isfinite(x) else float("nan")


def _is_true(val: Any) -> bool:
    """Parse boolean CSV cells safely without pandas FutureWarnings."""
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


def repair_utf8_mojibake(text: Any) -> str:
    """Repair Latin-1-decoded UTF-8 strings (e.g. ESA TAP ``text/csv`` lacking ``charset=utf-8``)."""
    if text is None or (isinstance(text, float) and not math.isfinite(text)):
        return ""
    s = str(text).strip()
    if not s or s.lower() == "nan":
        return ""
    markers = ("Ã", "Î", "Â", "â€")
    if any(m in s for m in markers):
        # Attempt single latin-1 -> utf-8 roundtrip when valid.
        try:
            fixed = s.encode("latin-1").decode("utf-8")
            if fixed and all(m not in fixed for m in ("Ã¼", "Ã©", "Ã¨", "Î³", "â€™")):
                s = fixed
        except (UnicodeEncodeError, UnicodeDecodeError):
            pass
    # Fix ESA TAP's specific double-encoded ``γ`` artifact (``Â³`` in ``Be or Â³ Cas``).
    s = s.replace("Be or ³ Cas", "Be or γ Cas").replace("Be or Â³ Cas", "Be or γ Cas")
    return s


def parse_bh_notes_flags(notes: Any, refute_reason: Any) -> dict[str, Any]:
    """Parse repaired UTF-8 ``notes`` and ``refute_reason`` from ``gaiadr4.bh_two_body_orbit``."""
    notes_clean = repair_utf8_mojibake(notes)
    refute_clean = repair_utf8_mojibake(refute_reason)
    nl = notes_clean.lower()
    return {
        "notes_clean": notes_clean,
        "refute_reason_clean": refute_clean,
        "is_gaia_refuted": bool(refute_clean),
        "note_is_lpv": "long period variable" in nl,
        "note_is_eb": "eclipsing binary" in nl,
        "note_is_be_gcas": ("be or " in nl and "cas" in nl) or ("gcas" in nl),
        "note_is_stripped_be": ("müller-horn" in nl) or ("muller-horn" in nl) or ("stripped-star" in nl) or ("stripped star" in nl),
        "note_is_sdb": ("sdb" in nl) or ("hot subdwarf" in nl),
        "note_is_wd": ("white dwarf" in nl),
        "note_is_published_bh": any(
            tok in nl for tok in ("el-badry", "gaia collaboration", "chakrabarti", "tanikawa", "gaia bh1", "gaia bh2", "gaia bh3")
        ),
    }


def epoch_year_to_mjd(epoch_year: float = GAIA_DR4_EPOCH_YEAR) -> float:
    """Convert Julian year epoch (e.g. ``2017.5`` for Gaia DR4) to MJD."""
    return J2000_MJD + (float(epoch_year) - J2000_EPOCH_YEAR) * DAYS_PER_JULIAN_YEAR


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


def classify_vsx_provenance(vsx_name: Any) -> str:
    """Separate unvetted VSX Gaia auto-copies from independent human/survey entries (Trap #8)."""
    s = "" if vsx_name is None else str(vsx_name).strip()
    if not s or s.lower() == "nan":
        return "NOT_IN_VSX"
    low = s.lower()
    if low.startswith("gaia dr3") or low.startswith("gaia dr2") or low.startswith("gaia dr4") or low.startswith("gaia edr3"):
        return "VSX_GAIA_AUTO"
    return "VSX_INDEPENDENT"


def classify_vsx_type_family(vsx_type: Any) -> str:
    """Map an AAVSO VSX variability type string into a clean physical family."""
    s = "" if vsx_type is None else str(vsx_type).strip()
    if not s or s.lower() == "nan":
        return "NONE"
    # Handle composite types like ``EA/WD`` or ``SRB+E``.
    if _VSX_CV_RE.match(s) and not s.upper().startswith("EA/WD"):
        return "CV_NOVA"
    if _VSX_ECLIPSER_RE.match(s):
        return "ECLIPSER"
    if _VSX_LPV_RE.match(s):
        return "LPV_MIRA_SR"
    if _VSX_BE_RE.match(s):
        return "BE_GCAS"
    if _VSX_NON_EB_RE.match(s):
        return "PULS_OR_ROT"
    return "OTHER"


def estimate_teff_from_bprp0(bprp0: float, host_type: str = "MAIN_SEQUENCE") -> float:
    """Estimate host effective temperature ``Teff,1`` (K) from dereddened Gaia ``(BP - RP)_0``."""
    c = _to_float(bprp0)
    if not math.isfinite(c):
        return float("nan")
    if host_type == "HOT_SUBDWARF":
        return float(np.clip(28000.0 if c <= -0.35 else 24000.0, 20000.0, 40000.0))
    if host_type == "WHITE_DWARF":
        # Rough DA/DB cooling color scale for WD optical colors.
        wd_c = np.array([-0.50, -0.25, 0.00, 0.25, 0.45, 0.70, 1.10])
        wd_t = np.array([30000.0, 18000.0, 11500.0, 8800.0, 7400.0, 6200.0, 4900.0])
        return float(np.interp(c, wd_c, wd_t))
    return float(np.interp(c, _BPRP_GRID, _TEFF_GRID))


def estimate_bc_g_from_teff(teff_k: float) -> float:
    """Empirical Gaia ``G``-band bolometric correction ``BC_G(Teff)`` (mag)."""
    t = _to_float(teff_k)
    if not math.isfinite(t) or t <= 500.0:
        return 0.0
    return float(np.interp(t, _BC_TEFF_GRID, _BC_G_GRID))


def ms_star_params(mass_msun: float) -> tuple[float, float, float]:
    """Return ZAMS main-sequence ``(L_lsun, Teff_K, R_rsun)`` for ``mass_msun``."""
    m = _to_float(mass_msun)
    if not math.isfinite(m) or m <= 0.0:
        return float("nan"), float("nan"), float("nan")
    if m < 0.43:
        lum = 0.23 * (m ** 2.3)
    elif m < 2.0:
        lum = m ** 4.0
    elif m < 20.0:
        lum = 1.4 * (m ** 3.5)
    else:
        lum = 32000.0 * (m / 20.0)
    rad = (m ** 0.80) if m <= 1.0 else (m ** 0.57)
    teff = float(np.clip(5772.0 * ((lum / (rad * rad)) ** 0.25), 2500.0, 45000.0))
    return float(lum), teff, float(rad)


def planck_brightness_ratio(teff2_k: float, teff1_k: float, wavelength_nm: float) -> float:
    """Return blackbody surface-brightness ratio ``B_lambda(T2) / B_lambda(T1)`` at ``wavelength_nm``."""
    t2 = _to_float(teff2_k)
    t1 = _to_float(teff1_k)
    lam = _to_float(wavelength_nm)
    if not (math.isfinite(t2) and math.isfinite(t1) and math.isfinite(lam) and t2 > 500.0 and t1 > 500.0 and lam > 50.0):
        return float("nan")
    hc_kb = _HC_KB_NM_K / lam
    x1 = min(max(hc_kb / t1, 1e-4), 50.0)
    x2 = min(max(hc_kb / t2, 1e-4), 50.0)
    return float(math.expm1(x1) / math.expm1(x2))


def eggleton_roche_lobe_frac(q_primary_over_secondary: float) -> float:
    """Eggleton (1983) effective Roche-lobe radius ``R_L1 / a`` for mass ratio ``q = M1 / M2``."""
    q = _to_float(q_primary_over_secondary)
    if not math.isfinite(q) or q <= 0.0:
        return float("nan")
    q13 = q ** (1.0 / 3.0)
    q23 = q13 * q13
    return float((0.49 * q23) / (0.60 * q23 + math.log1p(q13)))


def compute_host_glare_and_roche_metrics(
    *,
    phot_g_mean_mag: float,
    parallax_mas: float,
    abs_g_mag_dereddened: float,
    bp_rp: float,
    bp_rp_dereddened: float,
    m1_msun: float,
    m2_msun: float,
    m2_lower_msun: float,
    period_d: float,
    solution_type: str,
    note_is_sdb: bool = False,
    note_is_wd: bool = False,
) -> dict[str, Any]:
    """Compute host ``Teff``, ``L_bol``, ``R1``, dual-band glare ratios (single MS & inner MS+MS), & Roche metrics."""
    gmag = _to_float(phot_g_mean_mag)
    plx = _to_float(parallax_mas)
    mg0 = _to_float(abs_g_mag_dereddened)
    if not math.isfinite(mg0) and math.isfinite(gmag) and math.isfinite(plx) and plx > 0.0:
        mg0 = gmag + 5.0 * math.log10(max(plx, 0.02) / 100.0)
    bprp0 = _to_float(bp_rp_dereddened)
    if not math.isfinite(bprp0):
        bprp0 = _to_float(bp_rp)

    if note_is_wd or (math.isfinite(mg0) and math.isfinite(bprp0) and mg0 >= 9.5 and bprp0 <= 1.1):
        host_type = "WHITE_DWARF"
    elif note_is_sdb or (math.isfinite(mg0) and math.isfinite(bprp0) and 1.5 <= mg0 <= 6.5 and bprp0 <= -0.15):
        host_type = "HOT_SUBDWARF"
    elif math.isfinite(mg0) and mg0 <= -2.0:
        host_type = "SUPERGIANT_OR_BRIGHT_GIANT"
    elif math.isfinite(mg0) and (-2.0 < mg0 < 0.0) and math.isfinite(bprp0) and bprp0 <= 0.15:
        host_type = "LUMINOUS_OB_STAR"
    elif math.isfinite(mg0) and (
        (-2.0 < mg0 < 2.8 and math.isfinite(bprp0) and bprp0 >= 0.75)
        or (mg0 < 1.0 and math.isfinite(bprp0) and bprp0 > 0.35)
    ):
        host_type = "RED_GIANT_OR_SUBGIANT"
    else:
        host_type = "MAIN_SEQUENCE"

    teff1 = estimate_teff_from_bprp0(bprp0, host_type=host_type)
    bc_g = estimate_bc_g_from_teff(teff1)
    if math.isfinite(mg0):
        l1_bol = float(10.0 ** (-0.4 * (mg0 + bc_g - 4.74)))
        r1_rsun = float(math.sqrt(max(l1_bol, 1e-10)) * ((5772.0 / teff1) ** 2)) if (math.isfinite(teff1) and teff1 > 0.0) else float("nan")
    else:
        l1_bol = float("nan")
        r1_rsun = float("nan")

    m2l = _to_float(m2_lower_msun)
    m2_est = _to_float(m2_msun) if math.isfinite(_to_float(m2_msun)) else m2l
    m1_est = _to_float(m1_msun)

    f_s_585 = f_s_860 = f_p_585 = f_p_860 = float("nan")
    if math.isfinite(m2l) and m2l > 0.0 and math.isfinite(r1_rsun) and r1_rsun > 0.0 and math.isfinite(teff1):
        _, t_s, r_s = ms_star_params(m2l)
        _, t_p, r_p = ms_star_params(0.5 * m2l)
        r_fac_s = (r_s / r1_rsun) ** 2
        r_fac_p = 2.0 * ((r_p / r1_rsun) ** 2)
        f_s_585 = float(r_fac_s * planck_brightness_ratio(t_s, teff1, 585.0))
        f_s_860 = float(r_fac_s * planck_brightness_ratio(t_s, teff1, 860.0))
        f_p_585 = float(r_fac_p * planck_brightness_ratio(t_p, teff1, 585.0))
        f_p_860 = float(r_fac_p * planck_brightness_ratio(t_p, teff1, 860.0))

    sol = str(solution_type or "").strip()
    if sol == "SB1":
        eff_single_ratio = f_s_860
        eff_pair_ratio = f_p_860
    else:
        vals_s = [v for v in (f_s_585, f_s_860) if math.isfinite(v)]
        vals_p = [v for v in (f_p_585, f_p_860) if math.isfinite(v)]
        eff_single_ratio = max(vals_s) if vals_s else float("nan")
        eff_pair_ratio = max(vals_p) if vals_p else float("nan")

    # Evolved/luminous hosts can hide a bright MS companion in glare (LB-1 / HR 6819 / NGC 1850 BH1).
    # Require eff_single_ratio >= 1.0 for ALL hosts (no gap between 0.50 and 1.0), and enforce a
    # 3.0x ZAMS-blackbody safety margin on luminous M_G,0 < 0.0 hosts (supergiants & hot O/B stars).
    is_luminous_m_lt_0 = (
        host_type in ("SUPERGIANT_OR_BRIGHT_GIANT", "LUMINOUS_OB_STAR")
        or (math.isfinite(mg0) and mg0 < 0.0 and host_type not in ("WHITE_DWARF", "HOT_SUBDWARF"))
    )
    fails_ms_glare_veto = bool(
        math.isfinite(eff_single_ratio)
        and (eff_single_ratio < 1.0 or (is_luminous_m_lt_0 and eff_single_ratio < 3.0))
    )
    luminous_host_marginal_glare = bool(
        is_luminous_m_lt_0 and math.isfinite(eff_single_ratio) and 1.0 <= eff_single_ratio < 3.0
    )
    rules_out_single_ms = bool(math.isfinite(eff_single_ratio) and eff_single_ratio >= 1.0)
    rules_out_single_ms_585 = bool(math.isfinite(f_s_585) and f_s_585 >= 1.0)
    rules_out_single_ms_860 = bool(math.isfinite(f_s_860) and f_s_860 >= 1.0)
    rules_out_inner_ms_ms_triple = bool(math.isfinite(eff_pair_ratio) and eff_pair_ratio >= 1.0)

    # Roche-lobe filling & leading-order tidal ellipsoidal amplitude (Morris & Naftilan 1993).
    per = _to_float(period_d)
    a_rsun = r_l1_rsun = r1_over_rl1 = pred_ellip_amp = float("nan")
    roche_overfill_flag = False
    if (
        math.isfinite(m1_est) and m1_est > 0.0
        and math.isfinite(m2_est) and m2_est > 0.0
        and math.isfinite(per) and per > 0.0
        and math.isfinite(r1_rsun) and r1_rsun > 0.0
    ):
        a_rsun = float(4.207 * (((m1_est + m2_est) * (per ** 2)) ** (1.0 / 3.0)))
        rl_frac = eggleton_roche_lobe_frac(m1_est / m2_est)
        r_l1_rsun = float(a_rsun * rl_frac)
        if r_l1_rsun > 0.0:
            r1_over_rl1 = float(r1_rsun / r_l1_rsun)
            roche_overfill_flag = bool(r1_over_rl1 > 1.05)
        pred_ellip_amp = float(min(0.50, 0.15 * ((r1_rsun / a_rsun) ** 3) * (m2_est / m1_est)))

    return {
        "host_type": host_type,
        "abs_g_mag_used": mg0,
        "bprp0_used": bprp0,
        "teff1_est_k": teff1,
        "bc_g_est_mag": bc_g,
        "l1_bol_lsun": l1_bol,
        "r1_est_rsun": r1_rsun,
        "f_ratio_single_ms_585nm": f_s_585,
        "f_ratio_single_ms_860nm": f_s_860,
        "f_ratio_inner_ms_pair_585nm": f_p_585,
        "f_ratio_inner_ms_pair_860nm": f_p_860,
        "eff_single_ms_glare_ratio": eff_single_ratio,
        "eff_inner_pair_glare_ratio": eff_pair_ratio,
        "fails_ms_glare_veto": fails_ms_glare_veto,
        "luminous_host_marginal_glare": luminous_host_marginal_glare,
        "rules_out_single_ms": rules_out_single_ms,
        "rules_out_single_ms_585nm": rules_out_single_ms_585,
        "rules_out_single_ms_860nm": rules_out_single_ms_860,
        "rules_out_inner_ms_ms_triple": rules_out_inner_ms_ms_triple,
        "a_orb_rsun": a_rsun,
        "r_l1_rsun": r_l1_rsun,
        "r1_over_rl1": r1_over_rl1,
        "pred_ellip_amp_mag": pred_ellip_amp,
        "roche_overfill_flag": roche_overfill_flag,
    }


def _is_unmasked_moon(val: Any) -> bool:
    if val is None or (isinstance(val, float) and not math.isfinite(val)):
        return True
    s = str(val).strip()
    return s in ("", "0", "00", "0000") or s.startswith("00")


def _fit_sinusoid_r2(t: np.ndarray, y: np.ndarray, dy: np.ndarray, period_d: float) -> tuple[float, float]:
    """Return weighted ``(R^2, peak_to_peak_amp_mag)`` of a sinusoid at ``period_d``."""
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
    r2 = float(np.clip(1.0 - ss_res / ss_tot, 0.0, 1.0))
    amp_p2p = float(2.0 * math.hypot(float(beta[1]), float(beta[2])))
    return r2, amp_p2p


def compute_neowise_bh_metrics(
    df_neo: pd.DataFrame,
    *,
    ra_2017p5: float,
    dec_2017p5: float,
    pmra_masyr: float = 0.0,
    pmdec_masyr: float = 0.0,
    max_sep_arcsec: float = 3.0,
    allwise_w1: float = float("nan"),
) -> dict[str, Any]:
    """Compute AUDITOR-verified 10.5-yr NEOWISE-R visit metrics (W2 UL-safe, ``sep <= 3.0"``, sub-Nyquist LS, W1 sat guard)."""
    aw1 = _to_float(allwise_w1)
    out: dict[str, Any] = {
        "n_neo_clean_frames": 0,
        "n_neo_visits": 0,
        "neo_w1_med": float("nan"),
        "neo_w1_range": float("nan"),
        "neo_w1_chi2_red": float("nan"),
        "neo_w1_intra_visit_iqr_med": float("nan"),
        "neo_w1w2_med": float("nan"),
        "neo_ls_period_d": float("nan"),
        "neo_ls_r2": float("nan"),
        "neo_ls_amp_p2p_mag": float("nan"),
        "neo_w1_saturated": bool(math.isfinite(aw1) and aw1 < WISE_W1_SATURATION_MAG),
        "neowise_ir_vetted": False,
        "neowise_vetting_status": "NO_NEOWISE_DETECTION",
        "neo_lpv_or_ir_var_flag": False,
    }
    if df_neo is None or len(df_neo) == 0:
        return out

    n_raw = int(len(df_neo))
    df = df_neo.copy()
    for col in ("ra", "dec", "mjd", "w1mpro", "w1sigmpro", "w2mpro", "w2sigmpro", "qual_frame", "qi_fact", "saa_sep"):
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors="coerce")
        else:
            df[col] = np.nan

    # Base W1 quality mask — NEVER drop frames with missing w2sigmpro (W2 upper limits!).
    ok_base = (
        np.isfinite(df["mjd"].to_numpy())
        & np.isfinite(df["w1mpro"].to_numpy())
        & np.isfinite(df["w1sigmpro"].to_numpy())
        & (df["w1sigmpro"].to_numpy() > 0.0)
        & (df["w1sigmpro"].to_numpy() <= 0.25)
        & np.isfinite(df["ra"].to_numpy())
        & np.isfinite(df["dec"].to_numpy())
    )
    if "qual_frame" in df_neo.columns:
        ok_base &= df["qual_frame"].fillna(0.0).to_numpy() > 0.0
    if "qi_fact" in df_neo.columns:
        ok_base &= df["qi_fact"].fillna(0.0).to_numpy() > 0.0
    if "saa_sep" in df_neo.columns:
        ok_base &= df["saa_sep"].fillna(0.0).to_numpy() > 0.0
    if "moon_masked" in df_neo.columns:
        ok_base &= np.array([_is_unmasked_moon(v) for v in df["moon_masked"].tolist()], dtype=bool)
    n_after_base_no_cc = int(np.sum(ok_base))

    ok = ok_base.copy()
    if "cc_flags" in df_neo.columns:
        ok &= np.array([str(v).strip()[:1] in ("", "0") for v in df["cc_flags"].tolist()], dtype=bool)
    n_after_cc = int(np.sum(ok))

    df = df.loc[ok].copy()
    n_after_sep = 0
    if len(df) > 0:
        # Propagate Gaia DR4 (2017.5) position to each exposure's MJD and enforce sep <= 3.0".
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
        n_after_sep = int(len(df))

    if len(df) == 0:
        if n_after_base_no_cc >= 20 and n_after_cc < 0.2 * n_after_base_no_cc:
            out["neowise_vetting_status"] = "NO_CLEAN_VISITS_CC_FLAG_HALO_OR_SPIKE"
        elif n_after_cc >= 20 and n_after_sep < 10:
            out["neowise_vetting_status"] = "NO_CLEAN_VISITS_NEIGHBOR_SEP_GT_3ARC"
        elif n_raw > 0:
            out["neowise_vetting_status"] = "NO_CLEAN_VISITS_FAINT_OR_SPARSE"
        return out
    out["n_neo_clean_frames"] = int(len(df))

    # Group into semi-annual visits (gap > 45 d), requiring >= 3 clean W1 frames per visit.
    df = df.sort_values("mjd")
    mjd = df["mjd"].to_numpy(dtype=np.float64)
    gaps = np.diff(mjd, prepend=mjd[0])
    visit_id = np.cumsum(gaps > 45.0)
    df["visit_id"] = visit_id

    v_t, v_w1, v_e1, v_iqr, v_w1w2 = [], [], [], [], []
    for _, grp in df.groupby("visit_id", sort=True):
        if len(grp) < 3:
            continue
        w1 = grp["w1mpro"].to_numpy(dtype=np.float64)
        e1 = grp["w1sigmpro"].to_numpy(dtype=np.float64)
        w1_med = float(np.median(w1))
        scatter = float(1.4826 * np.median(np.abs(w1 - w1_med))) if len(w1) > 1 else 0.0
        iqr_v = float(np.percentile(w1, 75) - np.percentile(w1, 25)) if len(w1) >= 3 else 0.0
        err_visit = max(float(np.median(e1)) / math.sqrt(len(w1)), scatter / math.sqrt(len(w1)), 0.015)
        v_t.append(float(np.median(grp["mjd"].to_numpy(dtype=np.float64))))
        v_w1.append(w1_med)
        v_e1.append(err_visit)
        v_iqr.append(iqr_v)

        # W2 visit median uses ONLY frames with finite positive w2sigmpro (never drops W1 frames!).
        w2 = grp["w2mpro"].to_numpy(dtype=np.float64)
        e2 = grp["w2sigmpro"].to_numpy(dtype=np.float64)
        w2_ok = np.isfinite(w2) & np.isfinite(e2) & (e2 > 0.0) & (e2 <= 0.30)
        if np.sum(w2_ok) >= 2:
            v_w1w2.append(w1_med - float(np.median(w2[w2_ok])))

    n_vis = len(v_t)
    out["n_neo_visits"] = int(n_vis)
    if n_vis == 0:
        if n_after_base_no_cc >= 20 and n_after_cc < 0.2 * n_after_base_no_cc:
            out["neowise_vetting_status"] = "NO_CLEAN_VISITS_CC_FLAG_HALO_OR_SPIKE"
        elif n_after_cc >= 20 and n_after_sep < 10:
            out["neowise_vetting_status"] = "NO_CLEAN_VISITS_NEIGHBOR_SEP_GT_3ARC"
        else:
            out["neowise_vetting_status"] = "NO_CLEAN_VISITS_FAINT_OR_SPARSE"
        return out

    vt = np.asarray(v_t, dtype=np.float64)
    vw1 = np.asarray(v_w1, dtype=np.float64)
    ve1 = np.asarray(v_e1, dtype=np.float64)
    med_w1 = float(np.median(vw1))
    iqr_med = float(np.median(np.asarray(v_iqr, dtype=np.float64)))
    out["neo_w1_med"] = med_w1
    out["neo_w1_intra_visit_iqr_med"] = iqr_med
    if len(v_w1w2) > 0:
        out["neo_w1w2_med"] = float(np.median(np.asarray(v_w1w2, dtype=np.float64)))
    if n_vis >= 2:
        w1_rng = float(np.percentile(vw1, 95) - np.percentile(vw1, 5)) if n_vis >= 10 else float(np.max(vw1) - np.min(vw1))
        chi2 = float(np.sum(((vw1 - med_w1) / ve1) ** 2) / max(1, n_vis - 1))
        out["neo_w1_range"] = w1_rng
        out["neo_w1_chi2_red"] = chi2
    else:
        w1_rng = 0.0
        chi2 = 0.0

    # Sub-Nyquist Lomb-Scargle strictly over P in [366.0, 1000.0] d (NEOWISE P_Nyq ~ 365.25 d!).
    if n_vis >= 8:
        freqs = np.linspace(1.0 / 1000.0, 1.0 / 366.0, 600)
        power = LombScargle(vt, vw1, ve1).power(freqs)
        if len(power) > 0 and np.any(np.isfinite(power)):
            best_idx = int(np.nanargmax(power))
            best_p = float(1.0 / freqs[best_idx])
            r2, amp_p2p = _fit_sinusoid_r2(vt, vw1, ve1, best_p)
            out["neo_ls_period_d"] = best_p
            out["neo_ls_r2"] = r2
            out["neo_ls_amp_p2p_mag"] = amp_p2p

    neo_sat = bool(
        (math.isfinite(med_w1) and med_w1 < WISE_W1_SATURATION_MAG)
        or (math.isfinite(aw1) and aw1 < WISE_W1_SATURATION_MAG)
        or (math.isfinite(iqr_med) and iqr_med >= WISE_INTRA_VISIT_IQR_SAT_MAG)
    )
    ir_vetted = bool(n_vis >= 6 and not neo_sat)
    out["neo_w1_saturated"] = neo_sat
    out["neowise_ir_vetted"] = ir_vetted
    if ir_vetted:
        out["neowise_vetting_status"] = "IR_VETTED_GE6_VISITS"
    elif neo_sat:
        out["neowise_vetting_status"] = "SATURATED_W1_LT_7"
    elif n_after_base_no_cc >= 20 and n_after_cc < 0.3 * n_after_base_no_cc:
        out["neowise_vetting_status"] = "LIMITED_BY_CC_FLAG_HALO_OR_SPIKE"
    else:
        out["neowise_vetting_status"] = "FEWER_THAN_6_CLEAN_VISITS"

    r2_val = _to_float(out["neo_ls_r2"])
    # Never raise an IR LPV impostor flag in the WISE W1 saturation regime!
    out["neo_lpv_or_ir_var_flag"] = bool(
        ir_vetted
        and (
            (w1_rng >= 0.40 and chi2 >= 8.0)
            or (n_vis >= 8 and w1_rng >= 0.25 and math.isfinite(r2_val) and r2_val >= 0.68)
        )
    )
    return out


def compute_trimmed_chi2_red(y_rel: np.ndarray, dy: np.ndarray, n_trim: int = 2) -> float:
    """Compute reduced chi-squared after trimming the ``n_trim`` largest squared residuals (Trap #2)."""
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


def is_lunar_or_diurnal_alias(freqs: np.ndarray, tol: float = 0.025) -> np.ndarray:
    """Trap #14 + #15 mask covering solar/sidereal diurnal harmonics & ``k +/- m/P_syn`` lunar beats."""
    f = np.asarray(freqs, dtype=np.float64)
    bad = np.zeros_like(f, dtype=bool)
    f_syn = 1.0 / SYNODIC_MONTH_D
    # Diurnal + low-order rational harmonics.
    mults = (1.0 / 3.0, 0.5, 2.0 / 3.0, 1.0, 4.0 / 3.0, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0)
    for k in mults:
        hw = min(tol, 0.012) if k >= 4.0 else tol
        bad |= np.abs(f - k) <= hw
        bad |= np.abs(f - k * SIDEREAL_FREQ_INV_DAY) <= hw
    # Lunar-diurnal beat forest: k +/- m/P_syn (k=1..10, m=1..2; plus k=1, m=3..4).
    for k in range(1, 11):
        for m in (1, 2):
            for base in (float(k), k * SIDEREAL_FREQ_INV_DAY):
                bad |= np.abs(f - (base - m * f_syn)) <= 0.008
                bad |= np.abs(f - (base + m * f_syn)) <= 0.008
    for m in (3, 4):
        bad |= np.abs(f - (1.0 - m * f_syn)) <= 0.008
        bad |= np.abs(f - (SIDEREAL_FREQ_INV_DAY - m * f_syn)) <= 0.008
    return bad


def _is_diurnal_only_alias(freq: float, tol: float = 0.015) -> bool:
    for k in (1.0 / 3.0, 0.5, 2.0 / 3.0, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0):
        if abs(freq - k) <= tol or abs(freq - k * SIDEREAL_FREQ_INV_DAY) <= tol:
            return True
    return False


def _harmonic_fit_lono_log10_fap(t: np.ndarray, y: np.ndarray, dy: np.ndarray, period_d: float) -> tuple[float, float, float]:
    """Return ``(amp_p2p_mag, log10_fap_full, log10_fap_lono)`` for a 2-harmonic Fourier fit at ``period_d``."""
    if len(t) < 20 or not math.isfinite(period_d) or period_d <= 0.0:
        return float("nan"), float("nan"), float("nan")
    def _score(tt: np.ndarray, yy: np.ndarray, ee: np.ndarray) -> tuple[float, float]:
        n = len(tt)
        if n < 15:
            return float("nan"), float("nan")
        w = 2.0 * np.pi / period_d
        X = np.column_stack([np.ones(n), np.cos(w * tt), np.sin(w * tt), np.cos(2.0 * w * tt), np.sin(2.0 * w * tt)])
        sig = np.maximum(ee, float(np.median(ee)))
        wt = 1.0 / (sig * sig)
        sw = np.sqrt(wt)
        try:
            beta = np.linalg.lstsq(X * sw[:, None], yy * sw, rcond=None)[0]
        except np.linalg.LinAlgError:
            return float("nan"), float("nan")
        ph = np.linspace(0.0, 1.0, 200, endpoint=False)
        model = (
            beta[0]
            + beta[1] * np.cos(2.0 * np.pi * ph) + beta[2] * np.sin(2.0 * np.pi * ph)
            + beta[3] * np.cos(4.0 * np.pi * ph) + beta[4] * np.sin(4.0 * np.pi * ph)
        )
        amp_p2p = float(np.max(model) - np.min(model))
        y_hat = X @ beta
        y_bar = float(np.sum(wt * yy) / np.sum(wt))
        ss_tot = float(np.sum(wt * (yy - y_bar) ** 2))
        ss_res = float(np.sum(wt * (yy - y_hat) ** 2))
        if ss_tot <= 0.0 or ss_res <= 0.0:
            return amp_p2p, 0.0
        # Approximate F-statistic log10 p-value via Beta/F upper tail (4 df model, n-5 df resid).
        dof = max(1, n - 5)
        f_stat = ((ss_tot - ss_res) / 4.0) / (ss_res / dof)
        if not math.isfinite(f_stat) or f_stat <= 0.0:
            return amp_p2p, 0.0
        # High-precision log10 tail for F(4, dof) using normal/chi2-4 approximation clamped conservatively.
        from scipy.stats import f as f_dist
        lp = float(f_dist.logsf(f_stat, 4, dof) / math.log(10.0))
        return amp_p2p, max(-300.0, min(0.0, lp))

    amp, lfap = _score(t, y, dy)
    nights = np.floor(t - 0.5).astype(np.int64)
    uniq, counts = np.unique(nights, return_counts=True)
    if len(uniq) >= 3:
        worst_night = uniq[int(np.argmax(counts))]
        keep = nights != worst_night
        _, lfap_lono = _score(t[keep], y[keep], dy[keep])
    else:
        lfap_lono = float("nan")
    return amp, lfap, lfap_lono


def align_ztf_per_oid(df_ztf: pd.DataFrame) -> pd.DataFrame:
    """Filter ``catflags == 0`` (unclipped!) and subtract per-``(filtercode, oid)`` quiescent median (Trap #3/#6)."""
    if df_ztf is None or len(df_ztf) == 0:
        return pd.DataFrame(columns=["mjd", "mag", "magerr", "y_rel", "filtercode", "oid"])
    df = df_ztf.copy()
    for c in ("mjd", "mag", "magerr", "catflags"):
        if c in df.columns:
            df[c] = pd.to_numeric(df[c], errors="coerce")
        else:
            df[c] = np.nan
    ok = (
        np.isfinite(df["mjd"].to_numpy())
        & np.isfinite(df["mag"].to_numpy())
        & np.isfinite(df["magerr"].to_numpy())
        & (df["magerr"].to_numpy() > 0.0)
        & (df["catflags"].fillna(-1).to_numpy() == 0)
    )
    df = df.loc[ok].copy()
    if len(df) == 0:
        return pd.DataFrame(columns=["mjd", "mag", "magerr", "y_rel", "filtercode", "oid"])
    df["filtercode"] = df["filtercode"].astype(str).str.strip().str.lower()
    if "oid" not in df.columns:
        df["oid"] = "0"
    df["oid"] = df["oid"].astype(str).str.strip()
    df = df[df["filtercode"].isin(("zg", "zr", "zi"))].copy()
    if len(df) == 0:
        return pd.DataFrame(columns=["mjd", "mag", "magerr", "y_rel", "filtercode", "oid"])

    # Drop tiny isolated OID groups (< 5 epochs) that lack a robust quiescent baseline.
    grp_sizes = df.groupby(["filtercode", "oid"])["mag"].transform("size")
    df = df.loc[grp_sizes >= 5].copy()
    if len(df) == 0:
        return pd.DataFrame(columns=["mjd", "mag", "magerr", "y_rel", "filtercode", "oid"])
    med = df.groupby(["filtercode", "oid"])["mag"].transform("median")
    df["y_rel"] = df["mag"] - med
    return df.sort_values("mjd").reset_index(drop=True)


def compute_joint_rv_consistency(
    *,
    solution_type: str,
    semi_major_axis_mas: float,
    parallax_mas: float,
    tentative_parallax_bias_mas: float = 0.0,
    period_d: float,
    eccentricity: float,
    inclination_deg: float,
    semi_amplitude_primary_kms: float,
    significance: float = float("nan"),
) -> dict[str, Any]:
    """Compare spectroscopic ``K_Gaia`` vs. dark-companion astrometric prediction ``K0`` (``AstroSpectroSB1``).

    For a truly dark companion (``F2/F1 = 0``), the photocenter semi-major axis equals the
    primary's physical orbit ``a0 = a_mas / (plx - bias)`` (AU), giving:
    ``K0 = 2 * pi * a0 * sin(i) / (P * sqrt(1 - e^2))`` (km/s).
    - ``K / K0 < 0.65``: ``RV_DEFICIT_ALERT`` (line blending or astrometric bias, e.g. ``BHOI-123``).
    - ``K / K0 > 1.35``: ``RV_EXCESS_SECONDARY_LIGHT`` (photocenter dilution by luminous secondary, e.g. ``BHOI-075``).
    - ``e >= 0.95`` & ``sig < 8.0``: ``EXTREME_ECC_LOW_SIG`` (poorly constrained periastron spike, e.g. ``BHOI-027``).
    """
    out: dict[str, Any] = {
        "a0_photocenter_au": float("nan"),
        "k0_dark_pred_kms": float("nan"),
        "rv_k_over_k0_dark": float("nan"),
        "rv_astrom_status": "NOT_APPLICABLE",
    }
    if str(solution_type or "").strip() != "AstroSpectroSB1":
        return out
    a_mas = _to_float(semi_major_axis_mas)
    plx = _to_float(parallax_mas)
    bias = _to_float(tentative_parallax_bias_mas)
    per = _to_float(period_d)
    ecc = _to_float(eccentricity)
    inc = _to_float(inclination_deg)
    k_g = _to_float(semi_amplitude_primary_kms)
    sig = _to_float(significance)
    plx_c = plx - (bias if math.isfinite(bias) else 0.0)
    if not all(math.isfinite(v) for v in (a_mas, plx_c, per, ecc, inc, k_g)):
        return out
    if a_mas <= 0.0 or plx_c <= 0.0 or per <= 0.0 or ecc < 0.0 or ecc >= 1.0:
        return out
    a0_au = a_mas / plx_c
    k0 = (2.0 * math.pi * a0_au * AU_KM * math.sin(math.radians(inc))) / (
        per * 86400.0 * math.sqrt(max(1e-6, 1.0 - ecc * ecc))
    )
    if not math.isfinite(k0) or k0 <= 0.0:
        return out
    ratio = k_g / k0
    if ecc >= 0.95 and (not math.isfinite(sig) or sig < 8.0):
        status = "EXTREME_ECC_LOW_SIG"
    elif ratio < 0.65:
        status = "RV_DEFICIT_ALERT"
    elif ratio > 1.35:
        status = "RV_EXCESS_SECONDARY_LIGHT"
    else:
        status = "CONSISTENT_DARK_ORBIT"
    out["a0_photocenter_au"] = float(a0_au)
    out["k0_dark_pred_kms"] = float(k0)
    out["rv_k_over_k0_dark"] = float(ratio)
    out["rv_astrom_status"] = status
    return out


def compute_longp_permutation_fap(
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
) -> float:
    """Trap #18 exact zero-flat-core geometric permutation null test for sparse ``1-30 d`` BLS."""
    t = np.asarray(t_days, dtype=np.float64)
    y = np.asarray(y_rel, dtype=np.float64)
    e = np.maximum(np.asarray(dy, dtype=np.float64), 1e-4)
    ok = np.isfinite(t) & np.isfinite(y) & np.isfinite(e)
    t, y, e = t[ok], y[ok], e[ok]
    if len(t) < 20 or not math.isfinite(dur_d) or dur_d <= 0.0:
        return 1.0
    nights = np.floor(t - 0.5).astype(np.int64)
    uniq_nights = np.unique(nights)
    k_dip = int(len(np.unique(nights[y >= 4.0 * e])))
    if k_dip < 3 or len(uniq_nights) < k_dip:
        return 1.0
    need_ng = min(max(3, int(n_nights_obs)), k_dip)
    flat_thr = max(0.08, 0.25 * max(dep_mag, 0.15))
    is_flat = y < flat_thr
    t_flat = t[is_flat]
    half_core = 0.30 * dur_d

    # Represent each unique night by its median time for fast exact pairwise period draws.
    night_t = np.array([float(np.median(t[nights == ni])) for ni in uniq_nights], dtype=np.float64)
    rng = np.random.default_rng(int(seed) & 0xFFFFFFFF)
    hits = 0
    for _ in range(int(n_trials)):
        idx = rng.choice(len(night_t), size=k_dip, replace=False)
        td = np.sort(night_t[idx])
        found = False
        # Pairwise trial periods up to a bounded cap for speed.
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
                    if int(np.sum(np.abs(ph) * p <= 0.5 * dur_d)) < need_ng:
                        continue
                    if len(t_flat) > 0:
                        ph_f = ((t_flat - td[i]) / p + 0.5) % 1.0 - 0.5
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
    # Phipson & Smyth (2010) finite-sample Monte Carlo p-value: strictly > 0.
    return float((hits + 1) / (max(1, int(n_trials)) + 1))


def _compare_gaia_ztf_period(p_gaia: float, p_ztf: float) -> str:
    """Compare Gaia DR4 orbital period against blind ZTF DR period (Trap #16)."""
    if not (math.isfinite(p_gaia) and math.isfinite(p_ztf) and p_gaia > 0.0 and p_ztf > 0.0):
        return "NO_ZTF_PERIOD"
    if abs(p_ztf - p_gaia) / p_gaia <= 0.04:
        return "EXACT_1X"
    if abs(2.0 * p_ztf - p_gaia) / p_gaia <= 0.04:
        return "ELLIPSOIDAL_HALF_P"
    if abs(p_ztf - 2.0 * p_gaia) / (2.0 * p_gaia) <= 0.04:
        return "HARMONIC_2X"
    f_g, f_z = 1.0 / p_gaia, 1.0 / p_ztf
    for k in (1, 2):
        if abs(abs(f_z - f_g) - k) <= 0.03 or abs(abs(f_z - f_g) - k * SIDEREAL_FREQ_INV_DAY) <= 0.03:
            return "DIURNAL_BEAT"
    return "INCOMPATIBLE_INNER_TRIPLE"


def _resolve_bls_submultiples(t: np.ndarray, y: np.ndarray, dy: np.ndarray, p_cand: float, t0: float, dur: float) -> float:
    """Check ``P / k`` (``k = 16..2``) for an unflagged shorter true eclipse period."""
    best_p = float(p_cand)
    best_s = -1.0
    p_lo = 0.15
    for k in range(16, 1, -1):
        pk = p_cand / k
        if pk < p_lo:
            continue
        ph = ((t - t0) / pk + 0.5) % 1.0 - 0.5
        in_e = np.abs(ph) * pk <= 0.55 * dur
        if int(np.sum(in_e)) < 3:
            continue
        med_in = float(np.median(y[in_e]))
        med_out = float(np.median(y[~in_e])) if int(np.sum(~in_e)) >= 5 else 0.0
        # Require at least 35% of frames in-eclipse to actually be dipped (reject flat-core multiples).
        if float(np.mean(y[in_e] >= max(0.08, 0.30 * max(med_in - med_out, 0.1)))) >= 0.35:
            score = (med_in - med_out) / max(float(np.median(dy)), 0.005)
            if score > best_s:
                best_s = score
                best_p = float(pk)
    if best_p < p_cand:
        # Check parent p_cand score so we only divide when submultiple is similarly deep.
        ph0 = ((t - t0) / p_cand + 0.5) % 1.0 - 0.5
        in0 = np.abs(ph0) * p_cand <= 0.55 * dur
        if int(np.sum(in0)) >= 3:
            s0 = (float(np.median(y[in0])) - float(np.median(y[~in0]))) / max(float(np.median(dy)), 0.005)
            if best_s >= 0.72 * s0:
                return best_p
    return float(p_cand)


def analyze_ztf_bh_curve(
    df_ztf: pd.DataFrame,
    *,
    p_gaia_d: float,
    phot_g_mean_mag: float,
    source_id: str = "",
) -> dict[str, Any]:
    """Run unclipped dual-band forced + blind ZTF DR audit on one Gaia DR4 BH candidate."""
    gmag = _to_float(phot_g_mean_mag)
    saturated = bool(math.isfinite(gmag) and gmag < 12.5)
    out: dict[str, Any] = {
        "ztf_saturated_bright": saturated,
        "n_ztf_clean": 0,
        "n_ztf_zg": 0,
        "n_ztf_zr": 0,
        "ztf_baseline_d": float("nan"),
        "ztf_chi2_trim": float("nan"),
        "ztf_mag_range_98_02": float("nan"),
        "forced_amp_p2p_mag": float("nan"),
        "forced_log10_fap": float("nan"),
        "forced_lono_log10_fap": float("nan"),
        "ztf_ls_valid": False,
        "ztf_ls_period_d": float("nan"),
        "ztf_ls_amp_p2p_mag": float("nan"),
        "ztf_ls_lono_log10_fap": float("nan"),
        "ztf_bls_valid": False,
        "ztf_bls_period_d": float("nan"),
        "ztf_bls_dur_d": float("nan"),
        "ztf_bls_depth_mag": float("nan"),
        "ztf_bls_snr": float("nan"),
        "ztf_bls_n_nights_in": 0,
        "ztf_bls_perm_hits": -1,
        "ztf_bls_perm_trials": 0,
        "ztf_bls_perm_fap": float("nan"),
        "ztf_bls_veto_reason": "",
        "ztf_best_period_d": float("nan"),
        "gaia_vs_ztf_period_match": "NO_ZTF_PERIOD",
    }
    df = align_ztf_per_oid(df_ztf)
    if len(df) == 0:
        return out
    t_all = df["mjd"].to_numpy(dtype=np.float64)
    y_all = df["y_rel"].to_numpy(dtype=np.float64)
    e_all = df["magerr"].to_numpy(dtype=np.float64)
    f_all = df["filtercode"].to_numpy()
    out["n_ztf_clean"] = int(len(df))
    out["n_ztf_zg"] = int(np.sum(f_all == "zg"))
    out["n_ztf_zr"] = int(np.sum(f_all == "zr"))
    out["ztf_baseline_d"] = float(np.max(t_all) - np.min(t_all))

    # Heteroscedastic bright-side error floor (Trap #1).
    med_err = float(np.median(e_all))
    e_eff = np.where(y_all < 0.0, np.maximum(e_all, med_err), e_all)
    out["ztf_chi2_trim"] = compute_trimmed_chi2_red(y_all, e_eff, n_trim=2)
    out["ztf_mag_range_98_02"] = float(np.percentile(y_all, 98) - np.percentile(y_all, 2)) if len(y_all) >= 10 else float(np.max(y_all) - np.min(y_all))

    if saturated or len(df) < 40:
        return out

    # Use combined zg+zr relative magnitudes for timing (zi kept out of dual-band checks unless sparse).
    m_gr = (f_all == "zg") | (f_all == "zr")
    if int(np.sum(m_gr)) < 35:
        return out
    t = t_all[m_gr]
    y = y_all[m_gr]
    e = e_eff[m_gr]
    fc = f_all[m_gr]
    med_dy = max(float(np.median(e)), 0.005)
    e_hom = np.full_like(y, med_dy)

    # 1. Forced 2-harmonic check at Gaia DR4 orbital period.
    pg = _to_float(p_gaia_d)
    if math.isfinite(pg) and 0.5 <= pg <= 1500.0 and float(out["ztf_baseline_d"]) >= 1.1 * pg:
        amp_f, lfap_f, lfap_lono_f = _harmonic_fit_lono_log10_fap(t, y, e_hom, pg)
        out["forced_amp_p2p_mag"] = amp_f
        out["forced_log10_fap"] = lfap_f
        out["forced_lono_log10_fap"] = lfap_lono_f

    # 2. Blind Lomb-Scargle (0.05-48.0 c/d) with Trap #14/#15 mask & ±1..3 c/d alias refinement.
    freqs = np.linspace(0.05, 48.0, 24000)
    ls = LombScargle(t, y, e_hom)
    pwr = ls.power(freqs)
    alias_mask = is_lunar_or_diurnal_alias(freqs)
    pwr_clean = np.where(alias_mask, -1.0, pwr)
    if np.any(pwr_clean > 0.0):
        idx = int(np.argmax(pwr_clean))
        f0 = float(freqs[idx])
        # Test ±1..3 c/d beats (skip diurnal aliases).
        cand_fs = [f0]
        for k in (-3, -2, -1, 1, 2, 3):
            fk = f0 + k
            if 0.05 <= fk <= 48.0 and not _is_diurnal_only_alias(fk):
                cand_fs.append(fk)
            fk_s = f0 + k * SIDEREAL_FREQ_INV_DAY
            if 0.05 <= fk_s <= 48.0 and not _is_diurnal_only_alias(fk_s):
                cand_fs.append(fk_s)
        best_p = 1.0 / f0
        best_amp, _, best_lono = _harmonic_fit_lono_log10_fap(t, y, e_hom, best_p)
        for fk in cand_fs[1:]:
            pk = 1.0 / fk
            ak, _, lk = _harmonic_fit_lono_log10_fap(t, y, e_hom, pk)
            if math.isfinite(lk) and math.isfinite(best_lono) and lk < best_lono - 1.5:
                best_p, best_amp, best_lono = pk, ak, lk

        # Check dual-band consistency when both bands have >= 15 points.
        band_ok = True
        if int(np.sum(fc == "zg")) >= 15 and int(np.sum(fc == "zr")) >= 15:
            mg, mr = (fc == "zg"), (fc == "zr")
            _, _, lono_g = _harmonic_fit_lono_log10_fap(t[mg], y[mg], e_hom[mg], best_p)
            _, _, lono_r = _harmonic_fit_lono_log10_fap(t[mr], y[mr], e_hom[mr], best_p)
            band_ok = (
                (math.isfinite(lono_g) and lono_g <= -2.0)
                and (math.isfinite(lono_r) and lono_r <= -2.0)
            )
        if math.isfinite(best_lono) and best_lono <= -10.0 and band_ok:
            out["ztf_ls_valid"] = True
            out["ztf_ls_period_d"] = float(best_p)
            out["ztf_ls_amp_p2p_mag"] = float(best_amp)
            out["ztf_ls_lono_log10_fap"] = float(best_lono)

    # 3. Blind Homoscedastic BLS (0.15-30.0 d) in two duration-safe bands so wide boxes
    #    cannot hijack short periods (Trap #17). Astropy BoxLeastSquares looks for NEGATIVE
    #    excursions (flux drops), so pass ``-y`` because eclipses are POSITIVE in magnitude!
    if float(np.percentile(y, 99) - np.median(y)) >= max(0.08, 4.0 * med_dy):
        bls = BoxLeastSquares(t, -y, e_hom)
        baseline = max(float(np.max(t) - np.min(t)), 1.0)
        best_p_b = best_dur_b = best_t0_b = best_dep_b = best_snr_b = float("nan")
        for p_lo, p_hi, durs_band, min_nf, max_nf in (
            (0.15, 0.80, np.array([0.015, 0.025, 0.045, 0.075], dtype=np.float64), 40000, 120000),
            (0.80, 30.0, np.array([0.03, 0.06, 0.12, 0.24], dtype=np.float64), 30000, 100000),
        ):
            f_lo, f_hi = 1.0 / p_hi, 1.0 / p_lo
            # Resolve narrow eclipses across the full baseline (df ~ 0.1 / baseline).
            n_freq = int(min(max_nf, max(min_nf, math.ceil((f_hi - f_lo) * baseline * 12.0))))
            f_grid = np.linspace(f_lo, f_hi, n_freq)
            p_grid = 1.0 / f_grid[::-1]
            res = bls.power(p_grid, durs_band, objective="snr")
            p_arr = np.asarray(res.period, dtype=np.float64)
            d_arr = np.asarray(res.duration, dtype=np.float64)
            dep_arr = np.asarray(res.depth, dtype=np.float64)
            pow_arr = np.where(
                ((d_arr / p_arr) <= 0.20) & (dep_arr > 0.0),
                np.asarray(res.power, dtype=np.float64),
                -1.0,
            )
            if not np.any(pow_arr > 0.0):
                continue
            bidx = int(np.argmax(pow_arr))
            snr_cand = float(res.depth_snr[bidx])
            if not math.isfinite(best_snr_b) or snr_cand > best_snr_b:
                best_p_b = float(res.period[bidx])
                best_dur_b = float(res.duration[bidx])
                best_t0_b = float(res.transit_time[bidx])
                best_dep_b = float(res.depth[bidx])
                best_snr_b = snr_cand
        if math.isfinite(best_p_b):
            p_b, dur_b, t0_b, dep_b, snr_b = best_p_b, best_dur_b, best_t0_b, best_dep_b, best_snr_b
        else:
            p_b = dur_b = t0_b = dep_b = snr_b = float("nan")
        if math.isfinite(p_b):
            p_b = _resolve_bls_submultiples(t, y, e_hom, p_b, t0_b, dur_b)
            ph = ((t - t0_b) / p_b + 0.5) % 1.0 - 0.5
            in_e = np.abs(ph) * p_b <= 0.5 * dur_b
            in_core = np.abs(ph) * p_b <= 0.30 * dur_b
            n_in = int(np.sum(in_e))
            nights = np.floor(t - 0.5).astype(np.int64)
            ng_in = int(len(np.unique(nights[in_e])))
            out["ztf_bls_period_d"] = p_b
            out["ztf_bls_dur_d"] = dur_b
            out["ztf_bls_depth_mag"] = dep_b
            out["ztf_bls_snr"] = snr_b
            out["ztf_bls_n_nights_in"] = ng_in

            veto = ""
            if dep_b < max(0.08, 4.0 * med_dy) or snr_b < 8.0:
                veto = "LOW_SNR_OR_SHALLOW"
            elif dur_b / p_b > 0.20 or (n_in / max(1, len(t))) > 0.25:
                veto = "TRAP17_INVERTED_DUTY_CYCLE"
            elif ng_in < 3:
                veto = "FEWER_THAN_3_NIGHTS"
            elif int(np.sum(in_core)) >= 2 and float(np.median(y[in_core])) < max(0.08, 0.25 * dep_b):
                veto = "TRAP14_FLAT_CORE_CONTRADICTION"
            elif int(np.sum(y[in_e] >= 4.0 * e[in_e])) / max(1, n_in) < 0.50:
                veto = "TRAP17_DITHER_OR_SPARSE_DIP"
            else:
                # Check 85 s dither dropout reversion (< 4 min = 0.0028 d).
                dip_idx = np.where(in_e & (y >= 5.0 * e))[0]
                reverted = 0
                for di in dip_idx:
                    dt = np.abs(t - t[di])
                    nbr = (dt > 1e-5) & (dt <= 0.0028) & (y < 0.10 * max(dep_b, 0.1))
                    if np.any(nbr):
                        reverted += 1
                if len(dip_idx) > 0 and reverted >= max(2, int(0.5 * len(dip_idx))):
                    veto = "TRAP17_85S_DITHER_DROPOUT"
            if not veto and p_b > 1.025:
                n_tr = 200
                seed = int(str(source_id)[-8:]) if str(source_id).isdigit() and len(str(source_id)) >= 4 else 42
                pfap = compute_longp_permutation_fap(
                    t, y, e, dep_mag=dep_b, dur_d=dur_b, n_nights_obs=ng_in, n_trials=n_tr, seed=seed
                )
                out["ztf_bls_perm_trials"] = n_tr
                out["ztf_bls_perm_hits"] = max(0, int(round(pfap * (n_tr + 1))) - 1)
                out["ztf_bls_perm_fap"] = pfap
                thr = 0.025 if ng_in <= 4 else 0.05
                if pfap > thr:
                    veto = "TRAP18_CHANCE_DIP_ALIGNMENT"
            out["ztf_bls_veto_reason"] = veto
            out["ztf_bls_valid"] = (veto == "")

    # Select best blind ZTF period & compare vs Gaia DR4 orbital period.
    best_ztf_p = float("nan")
    if out["ztf_bls_valid"]:
        best_ztf_p = float(out["ztf_bls_period_d"])
    elif out["ztf_ls_valid"]:
        best_ztf_p = float(out["ztf_ls_period_d"])
    out["ztf_best_period_d"] = best_ztf_p
    out["gaia_vs_ztf_period_match"] = _compare_gaia_ztf_period(pg, best_ztf_p)
    return out


def classify_dr4_bh_candidate(row: dict[str, Any]) -> tuple[str, str, str]:
    """Classify one audited ``gaiadr4.bh_two_body_orbit`` row into the 5 canonical buckets.

    Returns ``(final_bucket, sub_class, evidence_tags_csv)``.
    """
    tags: list[str] = []

    is_refuted = _is_true(row.get("is_gaia_refuted"))
    refute_reason = str(row.get("refute_reason_clean", "") or "").strip()
    in_vim = _is_true(row.get("in_nss_vim_fl"))
    ecc = _to_float(row.get("eccentricity"))
    sig = _to_float(row.get("significance"))
    fluxratio = _to_float(row.get("fluxratio"))
    m2l = _to_float(row.get("m2_lower"))
    tg = _to_float(row.get("phot_g_mean_mag"))
    nb_sep = _to_float(row.get("nearest_nbr_arcsec"))
    nb_g = _to_float(row.get("nearest_nbr_gmag"))

    # Gather independent impostor tags even for officially refuted rows (benchmarking!).
    if _is_true(row.get("note_is_lpv")):
        tags.append("NOTE_LPV")
    if _is_true(row.get("in_vari_lpv")):
        tags.append("DR4_VARI_LPV")
    if _is_true(row.get("note_is_eb")) or _is_true(row.get("in_vari_eb")):
        tags.append("DR4_VARI_EB")
    if _is_true(row.get("note_is_be_gcas")):
        tags.append("NOTE_BE_GCAS")
    if _is_true(row.get("note_is_stripped_be")):
        tags.append("NOTE_STRIPPED_BE")
    v_cls = str(row.get("vari_best_class", "") or "").strip().upper()
    v_prob = _to_float(row.get("vari_best_class_prob"))
    if v_cls in ("LPV", "MIRA_SR", "ECL", "BE_GCAS_SXARI") and math.isfinite(v_prob) and v_prob >= 0.50:
        tags.append(f"DR4_ML_{v_cls}")
    if _is_true(row.get("neo_w1_saturated")):
        tags.append("NEOWISE_W1_SATURATED")
    if _is_true(row.get("neo_lpv_or_ir_var_flag")):
        tags.append("NEOWISE_IR_LPV_VAR")

    n_ztf = int(_to_float(row.get("n_ztf_clean")) if math.isfinite(_to_float(row.get("n_ztf_clean"))) else 0)
    ztf_sat = _is_true(row.get("ztf_saturated_bright"))
    halo_cls = str(row.get("halo_class", "CLEAN_ISOLATED") or "CLEAN_ISOLATED").strip()
    ztf_clean_ok = (n_ztf >= 40) and (not ztf_sat) and (halo_cls == "CLEAN_ISOLATED")
    host_type = str(row.get("host_type", "MAIN_SEQUENCE") or "MAIN_SEQUENCE").strip()
    is_evolved = host_type in ("SUPERGIANT_OR_BRIGHT_GIANT", "RED_GIANT_OR_SUBGIANT")

    if ztf_clean_ok and _is_true(row.get("ztf_bls_valid")):
        tags.append("ZTF_ECLIPSING_BINARY")
    if ztf_clean_ok and is_evolved:
        chi2_t = _to_float(row.get("ztf_chi2_trim"))
        rng_z = _to_float(row.get("ztf_mag_range_98_02"))
        if math.isfinite(chi2_t) and math.isfinite(rng_z) and chi2_t >= 15.0 and rng_z >= 0.35:
            tags.append("ZTF_LPV_PULSATION")
    if (
        ztf_clean_ok
        and _is_true(row.get("ztf_ls_valid"))
        and str(row.get("gaia_vs_ztf_period_match", "")) == "INCOMPATIBLE_INNER_TRIPLE"
    ):
        p_z = _to_float(row.get("ztf_ls_period_d"))
        a_z = _to_float(row.get("ztf_ls_amp_p2p_mag"))
        if math.isfinite(p_z) and math.isfinite(a_z) and p_z < 2.0 and a_z >= 0.08:
            tags.append("TRAP16_INNER_BINARY_TRIPLE")
    if _is_true(row.get("roche_overfill_flag")):
        tags.append("ROCHE_LOBE_OVERFILL")

    vsx_prov = str(row.get("vsx_provenance", "NOT_IN_VSX") or "NOT_IN_VSX").strip()
    vsx_fam = classify_vsx_type_family(row.get("vsx_type", ""))
    if vsx_prov == "VSX_INDEPENDENT" and vsx_fam in ("ECLIPSER", "LPV_MIRA_SR", "BE_GCAS", "CV_NOVA"):
        tags.append(f"VSX_INDEP_{vsx_fam}")

    if _is_true(row.get("fails_ms_glare_veto")):
        tags.append("MS_GLARE_AMBIGUOUS")
    if _is_true(row.get("luminous_host_marginal_glare")):
        tags.append("LUMINOUS_HOST_MARGINAL_GLARE")
    if math.isfinite(ecc) and ecc >= 0.95 and (not math.isfinite(sig) or sig < 8.0):
        tags.append("EXTREME_ECC_LOW_SIG")
    if math.isfinite(nb_sep) and nb_sep <= 2.0 and math.isfinite(nb_g) and math.isfinite(tg) and nb_g <= tg + 2.0:
        tags.append("SEVERE_ASTROMETRIC_BLEND")

    # Append joint RV-vs-astrometry diagnostic tag (does NOT alter historical 5-bucket routing).
    rv_status = str(row.get("rv_astrom_status", "") or "").strip()
    if rv_status == "RV_DEFICIT_ALERT":
        tags.append("RV_AMPLITUDE_DEFICIT_ALERT")
    elif rv_status == "RV_EXCESS_SECONDARY_LIGHT":
        tags.append("RV_EXCESS_SECONDARY_LIGHT")
    elif rv_status == "CONSISTENT_DARK_ORBIT":
        tags.append("RV_ASTROM_CONSISTENT")

    # Bucket 5: Official Gaia DR4 refutations + spurious unrefuted orbits / blends / sub-NS mass.
    if is_refuted:
        sub = "GAIA_REFUTED_" + re.sub(r"[^A-Z0-9]+", "_", refute_reason.upper()).strip("_")
        return BUCKET_GAIA_DR4_REFUTED_OR_SPURIOUS_ORBIT, sub, ",".join(tags)
    if in_vim:
        tags.append("NSS_VIM_FL")
        return BUCKET_GAIA_DR4_REFUTED_OR_SPURIOUS_ORBIT, "UNREFUTED_NSS_VIM_FL", ",".join(tags)
    # Note: Negative fluxratio posteriors (e.g. Gaia-BH1: -0.10 [-0.23, +0.04], Gaia-BH18: -0.08)
    # represent statistical noise around F2/F1 = 0 for truly dark BHs, NOT artifacts!
    if math.isfinite(ecc) and ecc >= 0.95 and (not math.isfinite(sig) or sig < 8.0):
        return BUCKET_GAIA_DR4_REFUTED_OR_SPURIOUS_ORBIT, "EXTREME_ECC_LOW_SIG_ARTIFACT", ",".join(tags)
    if math.isfinite(m2l) and m2l < 1.40:
        tags.append("SUB_NS_COMPANION_MASS")
        return BUCKET_GAIA_DR4_REFUTED_OR_SPURIOUS_ORBIT, "SUB_CHANDRASEKHAR_M2_LOWER", ",".join(tags)
    if math.isfinite(nb_sep) and nb_sep <= 2.0 and math.isfinite(nb_g) and math.isfinite(tg) and nb_g <= tg + 2.0:
        return BUCKET_GAIA_DR4_REFUTED_OR_SPURIOUS_ORBIT, "SEVERE_2ARC_ASTROMETRIC_BLEND", ",".join(tags)

    # Resolve IR-vetted flag cleanly (honors explicit column or falls back safely for synthetic dicts).
    neo_sat = _is_true(row.get("neo_w1_saturated"))
    n_neo_vis_val = _to_float(row.get("n_neo_visits"))
    n_neo_vis = int(n_neo_vis_val) if math.isfinite(n_neo_vis_val) else 0
    if "neowise_ir_vetted" in row and row.get("neowise_ir_vetted") is not None and str(row.get("neowise_ir_vetted")).strip() != "":
        ir_ok = _is_true(row.get("neowise_ir_vetted"))
    else:
        ir_ok = (n_neo_vis >= 6) and (not neo_sat)

    # Bucket 4: Unrefuted LPV photocenter jitter, EB, Be/stripped-star, or Trap #16 triple impostors.
    # Exception: stars flagged ONLY by Gaia DR4 LPV flags (no VSX, no unsaturated IR LPV, no ZTF LPV/EB)
    # whose independent unsaturated NEOWISE (ΔW1 < 0.20) AND clean ZTF (rng < 0.25, χ²_trim < 10)
    # are both modest-amplitude are routed to Bucket 3 needing spectroscopic confirmation (e.g. Gaia-BH15).
    impostor_prefixes = (
        "NOTE_LPV", "DR4_VARI_LPV", "DR4_VARI_EB", "NOTE_BE_GCAS", "NOTE_STRIPPED_BE",
        "DR4_ML_", "NEOWISE_IR_LPV_VAR", "ZTF_ECLIPSING_BINARY", "ZTF_LPV_PULSATION",
        "TRAP16_INNER_BINARY_TRIPLE", "ROCHE_LOBE_OVERFILL", "VSX_INDEP_",
    )
    gaia_lpv_only_tags = {"NOTE_LPV", "DR4_VARI_LPV", "DR4_ML_LPV"}
    imp_hits = [t for t in tags if t.startswith(impostor_prefixes)]
    if imp_hits:
        nw_rng = _to_float(row.get("neo_w1_range"))
        ztf_rng = _to_float(row.get("ztf_mag_range_98_02"))
        ztf_chi2 = _to_float(row.get("ztf_chi2_trim"))
        modest_dual_regime = (
            set(imp_hits).issubset(gaia_lpv_only_tags)
            and ir_ok and math.isfinite(nw_rng) and nw_rng < 0.20
            and ztf_clean_ok and math.isfinite(ztf_rng) and ztf_rng < 0.25
            and math.isfinite(ztf_chi2) and ztf_chi2 < 10.0
        )
        if modest_dual_regime:
            return BUCKET_GLARE_OR_MASS_GAP_NEEDING_SPECTRA, "GAIA_LPV_FLAGGED_MODEST_AMP_NEEDING_SPECTRA", ",".join(tags)
        if any("LPV" in t for t in imp_hits):
            sub = "LPV_PHOTOCENTER_JITTER_IMPOSTOR"
        elif any("EB" in t or "ECLIPSER" in t or "ECLIPSING" in t for t in imp_hits):
            sub = "ECLIPSING_BINARY_OR_TRIPLE_IMPOSTOR"
        elif any("BE_" in t or "STRIPPED" in t for t in imp_hits):
            sub = "BE_OR_STRIPPED_STAR_IMPOSTOR"
        else:
            sub = "ROCHE_OR_TRIPLE_MIMIC"
        return BUCKET_LPV_JITTER_EB_OR_TRIPLE_IMPOSTOR, sub, ",".join(tags)

    # Bucket 3: Unconstrained mass (m2_lower=NaN), mass-gap (1.4-3.0 Msun), or luminous-host glare.
    if not math.isfinite(m2l):
        tags.append("M2_LOWER_NAN")
        return BUCKET_GLARE_OR_MASS_GAP_NEEDING_SPECTRA, "UNCONSTRAINED_MASS_M2_NAN", ",".join(tags)
    if 1.40 <= m2l < 3.00:
        tags.append("MASS_GAP_1P4_TO_3P0_MSUN")
        return BUCKET_GLARE_OR_MASS_GAP_NEEDING_SPECTRA, "CLEAN_MASS_GAP_NS_OR_LIGHT_BH_CANDIDATE", ",".join(tags)
    if _is_true(row.get("fails_ms_glare_veto")):
        return BUCKET_GLARE_OR_MASS_GAP_NEEDING_SPECTRA, "LUMINOUS_HOST_GLARE_AMBIGUOUS", ",".join(tags)

    # Buckets 1 & 2: Clean dormant >= 3.0 Msun black hole candidates!
    is_pub = _is_true(row.get("note_is_published_bh"))
    if host_type in ("WHITE_DWARF", "HOT_SUBDWARF"):
        sub = f"EXOTIC_{host_type}_HOST_BH_CANDIDATE"
    elif is_pub:
        sub = "PUBLISHED_BENCHMARK_DORMANT_BH"
    else:
        sub = "CLEAN_DORMANT_BH_CANDIDATE"

    if not ir_ok:
        tags.append("NO_CLEAN_NEOWISE_IR_COVERAGE")

    if ztf_clean_ok:
        return BUCKET_CLEAN_DORMANT_BH_ZTF_VETTED, sub, ",".join(tags)

    if _to_float(row.get("dec")) <= -28.0:
        tags.append("SOUTH_SKY_OUTSIDE_ZTF")
    elif ztf_sat:
        tags.append("ZTF_SATURATED_BRIGHT_G_LT_12P5")
    elif halo_cls != "CLEAN_ISOLATED":
        tags.append(f"ZTF_HALO_{halo_cls}")
    else:
        tags.append("ZTF_LT_40_EPOCHS")
    return BUCKET_DORMANT_BH_SOUTH_OR_BRIGHT, sub, ",".join(tags)
