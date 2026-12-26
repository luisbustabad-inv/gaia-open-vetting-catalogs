"""Mathematical and astrophysical engine for Color #17 (Gaia DR3 SB1 dark companions).

Audits high-mass-function (``f(M) >= 0.15 Msun``, ``dec > -28 deg``) Gaia DR3 ``SB1`` & ``SB1C``
spectroscopic orbits across unclipped dual-band ZTF DR photometry to separate dormant compact
remnants (BH / NS / massive WD) from eclipsing binaries, stripped Algol donors, Cepheid/RR Lyrae
pulsator RV-mimics, hierarchical triples, Gaia RVS orbit artifacts, and PSF/halo blends.

All functions are deterministic, offline, free of ``iterrows()``, and preserve 64-bit IDs.
Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import math
from typing import Any

import astropy.units as u
import numpy as np
import pandas as pd
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time
from astropy.timeseries import BoxLeastSquares, LombScargle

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

DAYS_PER_JULIAN_YEAR = 365.25
GAIA_DR3_EPOCH_MJD = 57388.5
J2000_EPOCH_MJD = 51544.5
ZTF_MEAN_EPOCH_MJD = 59215.0
SIDEREAL_FREQ_INV_DAY = 1.002737909350795
SYNODIC_MONTH_D = 29.530588
SAFE_NA_VALUES = ["", "null", "NULL", "nan", "NaN"]

# Exact SI constants for Keplerian mass function, orbital geometry & RVS 860 nm Planck ratio.
_GM_SUN_SI = 1.32712440018e20
_RSUN_M = 6.957e8
_AU_M = 1.495978707e11
_SEC_PER_DAY = 86400.0
_HC_OVER_LAMBDA_KB_860NM = 1.43877688e7 / 860.0  # K (hc / (lambda * k_B) at Gaia RVS 860 nm)

# Final 5-bucket classification constants for Color #17.
BUCKET_DORMANT_REMNANT = "DORMANT_COMPACT_REMNANT_BH_NS_WD_CANDIDATE"
BUCKET_ECLIPSING_OR_LUMINOUS = "ECLIPSING_OR_LUMINOUS_HIGH_FM_BINARY"
BUCKET_TRIPLE_OR_PULSATOR = "HIERARCHICAL_TRIPLE_OR_PULSATOR_SB1_MIMIC"
BUCKET_SPURIOUS_OR_BLEND = "SPURIOUS_SB1_ORBIT_ALIAS_OR_HALO_BLEND"
BUCKET_LOW_ZTF_OR_SATURATED = "LOW_ZTF_COVERAGE_OR_SATURATED_BRIGHT_SB1"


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


def compute_mass_function_msun(
    per_d: float,
    k1_kms: float,
    ecc: float = 0.0,
    e_per_d: float = float("nan"),
    e_k1_kms: float = float("nan"),
    e_ecc: float = 0.0,
) -> tuple[float, float]:
    """Compute exact Keplerian binary mass function ``f(M)`` and 1-sigma uncertainty (Msun)."""
    p = _to_float(per_d)
    k = _to_float(k1_kms)
    e_in = _to_float(ecc)
    if not (math.isfinite(p) and math.isfinite(k) and p > 0.0 and k > 0.0):
        return float("nan"), float("nan")
    if math.isfinite(e_in) and e_in >= 1.0:
        return float("nan"), float("nan")
    e = min(max(e_in if math.isfinite(e_in) else 0.0, 0.0), 0.9999)
    p_sec = p * _SEC_PER_DAY
    k_ms = k * 1000.0
    one_me2 = 1.0 - e * e
    fm = (p_sec * (k_ms ** 3) * (one_me2 ** 1.5)) / (2.0 * math.pi * _GM_SUN_SI)

    ek = _to_float(e_k1_kms)
    if not math.isfinite(ek) or ek < 0.0:
        return float(fm), float("nan")
    ep = _to_float(e_per_d)
    ee = _to_float(e_ecc)
    t_p = (ep / p) if (math.isfinite(ep) and ep >= 0.0) else 0.0
    t_k = 3.0 * (ek / k)
    t_e = (3.0 * e * ee / one_me2) if (math.isfinite(ee) and ee >= 0.0) else 0.0
    sigma_f = fm * math.sqrt(t_p * t_p + t_k * t_k + t_e * t_e)
    return float(fm), float(sigma_f)


def solve_companion_mass_msun(f_mass_msun: float, m1_msun: float, sin_i: float = 1.0) -> float:
    """Solve ``(M2 * sin i)^3 - f * (M1 + M2)^2 = 0`` via Newton-Raphson (Msun)."""
    f = _to_float(f_mass_msun)
    si = _to_float(sin_i)
    if not (math.isfinite(f) and f > 0.0 and math.isfinite(si) and 0.0 < si <= 1.0):
        return float("nan")
    m1 = max(_to_float(m1_msun) if math.isfinite(_to_float(m1_msun)) else 1.0, 0.08)
    si3 = si ** 3
    m2 = max(((f * m1 * m1) ** (1.0 / 3.0)) / si + 2.0 * f / si3, 0.05)
    for _ in range(60):
        g = si3 * (m2 ** 3) - f * ((m1 + m2) ** 2)
        dg = 3.0 * si3 * (m2 ** 2) - 2.0 * f * (m1 + m2)
        if abs(dg) < 1e-18:
            break
        step = g / dg
        m2_new = max(m2 - step, 1e-6)
        if abs(m2_new - m2) < 1e-12 and abs(g) < 1e-12:
            m2 = m2_new
            break
        m2 = m2_new
    return float(m2)


def expected_ms_luminosity_lsun(mass_msun: float) -> float:
    """Return canonical main-sequence bolometric luminosity ``L(M)`` in solar units."""
    m = _to_float(mass_msun)
    if not math.isfinite(m) or m <= 0.0:
        return float("nan")
    if m < 0.43:
        return float(0.23 * (m ** 2.3))
    if m < 2.0:
        return float(m ** 4.0)
    if m < 20.0:
        return float(1.4 * (m ** 3.5))
    return float(32000.0 * (m / 20.0))


def expected_ms_radius_rsun(mass_msun: float) -> float:
    """Return canonical main-sequence radius ``R(M)`` in solar units."""
    m = _to_float(mass_msun)
    if not math.isfinite(m) or m <= 0.0:
        return float("nan")
    return float(m ** 0.80) if m <= 1.0 else float(m ** 0.57)


def expected_ms_teff_k(mass_msun: float) -> float:
    """Return canonical main-sequence effective temperature via Stefan-Boltzmann (K)."""
    lum = expected_ms_luminosity_lsun(mass_msun)
    rad = expected_ms_radius_rsun(mass_msun)
    if not (math.isfinite(lum) and math.isfinite(rad) and rad > 0.0):
        return float("nan")
    return float(min(max(5772.0 * ((lum / (rad * rad)) ** 0.25), 2500.0), 45000.0))


def planck_ratio_860nm(teff2_k: float, teff1_k: float) -> float:
    """Return blackbody surface-brightness ratio ``B_860(T2) / B_860(T1)`` at Gaia RVS 860 nm."""
    t2 = _to_float(teff2_k)
    t1 = _to_float(teff1_k)
    if not (math.isfinite(t2) and math.isfinite(t1) and t2 > 500.0 and t1 > 500.0):
        return float("nan")
    x1 = min(max(_HC_OVER_LAMBDA_KB_860NM / t1, 1e-4), 50.0)
    x2 = min(max(_HC_OVER_LAMBDA_KB_860NM / t2, 1e-4), 50.0)
    return float(math.expm1(x1) / math.expm1(x2))


def estimate_bc_g(bprp0: float) -> float:
    """Empirical Gaia ``G``-band bolometric correction ``BC_G`` for cool giants/dwarfs (mag)."""
    c = _to_float(bprp0)
    if not math.isfinite(c):
        return 0.0
    if c <= 0.80:
        return -0.05
    return float(max(-2.0, min(0.05, -0.05 - 0.35 * ((c - 0.80) ** 2))))


def estimate_teff_from_bprp0(bprp0: float) -> float:
    """Smooth empirical ``(BP-RP)_0 -> Teff`` fallback (K) when GSP-Phot ``Teff`` is missing."""
    c = _to_float(bprp0)
    if not math.isfinite(c):
        return float("nan")
    cc = min(max(c, -0.4), 3.0)
    denom = 0.4929 + 0.5092 * cc - 0.0353 * (cc * cc)
    if denom <= 0.05:
        return 12000.0
    return float(min(max(5040.0 / denom, 3300.0), 12000.0))


def _invert_ms_mass_from_lum(lum_lsun: float) -> float:
    """Invert canonical main-sequence ``L(M)`` relation, clipped to ``[0.18, 8.0] Msun``."""
    lum = max(_to_float(lum_lsun), 1e-4)
    if lum < 0.14:
        m = (lum / 0.23) ** (1.0 / 2.3)
    elif lum < 16.0:
        m = lum ** 0.25
    else:
        m = (lum / 1.4) ** (1.0 / 3.5)
    return float(min(max(m, 0.18), 8.0))


def _eggleton_roche_lobe_ratio(q_1: float) -> float:
    """Compute Eggleton (1983) ``R_L1 / a`` for mass ratio ``q_1 = M1 / M2``."""
    q = max(_to_float(q_1), 1e-4)
    q13 = q ** (1.0 / 3.0)
    q23 = q13 * q13
    return float((0.49 * q23) / (0.6 * q23 + math.log1p(q13)))


def estimate_primary_parameters(row: dict[str, Any]) -> dict[str, Any]:
    """Derive primary evolutionary state, mass/radius/luminosity, companion bounds & Roche fill."""
    per_d = _to_float(row.get("gaia_per_d", row.get("Per")))
    k1 = _to_float(row.get("gaia_k1_kms", row.get("K1")))
    ecc_raw = _to_float(row.get("gaia_ecc", row.get("ecc")))
    ecc = min(max(ecc_raw if math.isfinite(ecc_raw) else 0.0, 0.0), 0.9999)
    fm = _to_float(row.get("f_mass_msun"))
    sfm = _to_float(row.get("f_mass_err_msun"))
    if not math.isfinite(fm):
        fm, sfm = compute_mass_function_msun(
            per_d, k1, ecc,
            _to_float(row.get("gaia_e_per_d", row.get("e_Per"))),
            _to_float(row.get("gaia_e_k1_kms", row.get("e_K1"))),
            _to_float(row.get("gaia_e_ecc", row.get("e_ecc"))),
        )

    plx = _to_float(row.get("parallax"))
    plxe = _to_float(row.get("parallax_error"))
    gmag = _to_float(row.get("phot_g_mean_mag"))
    bprp = _to_float(row.get("bp_rp"))
    ag_raw = _to_float(row.get("ag_gspphot", row.get("AG")))
    ebprp_raw = _to_float(row.get("ebprp_gspphot", row.get("E(BP-RP)")))
    ag = min(max(ag_raw, 0.0), 5.0) if math.isfinite(ag_raw) else 0.0
    ebprp = min(max(ebprp_raw, 0.0), 2.5) if math.isfinite(ebprp_raw) else 0.0

    plx_snr = (plx / plxe) if (math.isfinite(plx) and math.isfinite(plxe) and plxe > 0.0) else float("nan")
    dist_ok_snr = math.isfinite(plx) and plx > 0.02 and math.isfinite(plx_snr) and plx_snr >= 3.0
    dist_pc = (1000.0 / plx) if (dist_ok_snr or (math.isfinite(plx) and plx > 0.1)) else float("nan")
    if dist_ok_snr and math.isfinite(gmag):
        mg0 = gmag + 5.0 * math.log10(plx / 100.0) - ag
        bprp0 = (bprp - ebprp) if math.isfinite(bprp) else float("nan")
    else:
        mg0 = float("nan")
        bprp0 = (bprp - ebprp) if math.isfinite(bprp) else float("nan")

    teff = _to_float(row.get("teff_gspphot", row.get("Teff")))
    logg = _to_float(row.get("logg_gspphot", row.get("logg")))
    r_fl = _to_float(row.get("rad_flame", row.get("Rad-Flame")))
    l_fl = _to_float(row.get("lum_flame", row.get("Lum-Flame")))
    m_fl = _to_float(row.get("mass_flame", row.get("Mass-Flame")))

    if (
        (math.isfinite(logg) and logg < 3.7)
        or (math.isfinite(r_fl) and r_fl >= 3.0)
        or (math.isfinite(mg0) and math.isfinite(bprp0) and mg0 < 3.2 and bprp0 > 0.85)
    ):
        evol = "GIANT_OR_SUBGIANT"
    elif (
        (math.isfinite(logg) and logg >= 3.7)
        or (math.isfinite(mg0) and mg0 >= 3.2)
        or (math.isfinite(bprp0) and bprp0 <= 0.85)
    ):
        evol = "MAIN_SEQUENCE_OR_TURN_OFF"
    else:
        evol = "LOW_PLX_SNR_UNKNOWN"

    l1_prelim = (
        float(l_fl)
        if (math.isfinite(l_fl) and 1e-4 <= l_fl <= 1e6)
        else (float(10.0 ** (0.4 * (4.67 - mg0))) if math.isfinite(mg0) else float("nan"))
    )
    if math.isfinite(m_fl) and 0.15 <= m_fl <= 25.0:
        m1, m1_src = float(m_fl), "FLAME"
    elif evol == "MAIN_SEQUENCE_OR_TURN_OFF" and math.isfinite(mg0) and math.isfinite(plx_snr) and plx_snr >= 5.0:
        l_approx = 10.0 ** (0.4 * (4.67 - mg0))
        m1, m1_src = _invert_ms_mass_from_lum(l_approx), "CMD_MS"
    elif (
        evol == "GIANT_OR_SUBGIANT"
        and math.isfinite(l1_prelim) and l1_prelim >= 200.0
        and math.isfinite(teff) and teff >= 5500.0
    ):
        m1, m1_src = float(max(1.20, min(12.0, (l1_prelim / 20.0) ** 0.28))), "SUPERGIANT_LUM"
    elif evol == "GIANT_OR_SUBGIANT":
        m1, m1_src = 1.20, "GIANT_CANONICAL_1P2"
    else:
        m1, m1_src = 1.00, "DEFAULT_1P0"

    has_flame_params = bool(
        math.isfinite(l_fl) and (1e-4 <= l_fl <= 1e6) and math.isfinite(teff) and teff > 1500.0
    )
    if math.isfinite(l_fl) and 1e-4 <= l_fl <= 1e6:
        l1, l1_src = float(l_fl), "FLAME"
    elif math.isfinite(mg0):
        bc_g = estimate_bc_g(bprp0)
        l1, l1_src = float(10.0 ** (0.4 * (4.74 - (mg0 + bc_g)))), "MG0_BCG_NO_FLAME"
    elif evol == "GIANT_OR_SUBGIANT":
        l1, l1_src = 40.0, "DEFAULT_GIANT"
    else:
        l1, l1_src = expected_ms_luminosity_lsun(m1), "DEFAULT_MS"

    if math.isfinite(teff) and teff > 1500.0:
        teff1_eff = float(teff)
    else:
        teff_fb = estimate_teff_from_bprp0(bprp0)
        teff1_eff = teff_fb if math.isfinite(teff_fb) else (4500.0 if evol == "GIANT_OR_SUBGIANT" else 5800.0)

    if math.isfinite(r_fl) and 0.08 <= r_fl <= 600.0:
        r1 = float(r_fl)
    elif math.isfinite(l1) and math.isfinite(teff1_eff) and teff1_eff > 1500.0:
        r1 = float(math.sqrt(max(l1, 1e-5)) * ((5772.0 / teff1_eff) ** 2))
    elif evol == "GIANT_OR_SUBGIANT":
        r1 = 8.0
    else:
        r1 = float(max(0.2, m1 ** 0.8))

    fm_lo = max(1e-4, fm - sfm) if (math.isfinite(fm) and math.isfinite(sfm)) else (0.85 * fm if math.isfinite(fm) else float("nan"))
    m2_min = solve_companion_mass_msun(fm, m1, sin_i=1.0)
    m2_i60 = solve_companion_mass_msun(fm, m1, sin_i=math.sin(math.radians(60.0)))
    m2_lo = solve_companion_mass_msun(fm_lo, m1, sin_i=1.0)

    if math.isfinite(per_d) and per_d > 0.0 and math.isfinite(m2_min):
        p_sec = per_d * _SEC_PER_DAY
        mt_si = (m1 + m2_min) * _GM_SUN_SI
        a_m = (mt_si * p_sec * p_sec / (4.0 * math.pi * math.pi)) ** (1.0 / 3.0)
        a_rsun = float(a_m / _RSUN_M)
        a_au = float(a_m / _AU_M)
        r_l1_peri = float(a_rsun * max(1.0 - ecc, 1e-4) * _eggleton_roche_lobe_ratio(m1 / max(m2_min, 1e-4)))
        roche_fill = float(r1 / max(r_l1_peri, 1e-4))
        wobble_mas = float(a_au * plx * (m2_min / (m1 + m2_min))) if (math.isfinite(plx) and plx > 0.0) else float("nan")
    else:
        a_rsun = a_au = r_l1_peri = roche_fill = wobble_mas = float("nan")

    l2_ms_over_l1 = (
        float(expected_ms_luminosity_lsun(m2_lo) / max(l1, 1e-4))
        if (math.isfinite(m2_lo) and math.isfinite(l1))
        else float("nan")
    )
    if math.isfinite(m2_lo) and math.isfinite(r1) and r1 > 0.0 and math.isfinite(teff1_eff):
        r2_ms = expected_ms_radius_rsun(m2_lo)
        teff2_ms = expected_ms_teff_k(m2_lo)
        b_ratio = planck_ratio_860nm(teff2_ms, teff1_eff)
        f2_rvs860 = float(((r2_ms / max(r1, 0.05)) ** 2) * b_ratio) if (math.isfinite(r2_ms) and math.isfinite(b_ratio)) else float("nan")
    else:
        f2_rvs860 = float("nan")

    single_ms_ruled_out_bol = bool(
        math.isfinite(m2_lo) and math.isfinite(l2_ms_over_l1) and m2_lo > 1.05 * m1 and l2_ms_over_l1 >= 1.25
    )
    single_ms_ruled_out_rvs860 = bool(
        has_flame_params and math.isfinite(m2_lo) and math.isfinite(f2_rvs860) and m2_lo > 1.05 * m1 and f2_rvs860 >= 1.0
    )

    return {
        "f_mass_msun": fm,
        "f_mass_err_msun": sfm,
        "f_mass_snr": float(fm / sfm) if (math.isfinite(fm) and math.isfinite(sfm) and sfm > 0.0) else float("nan"),
        "plx_snr": plx_snr,
        "dist_pc": dist_pc,
        "mg0": mg0,
        "bprp0": bprp0,
        "primary_evol_class": evol,
        "has_flame_params": has_flame_params,
        "l1_source": l1_src,
        "teff1_eff_k": teff1_eff,
        "m1_est_msun": m1,
        "m1_source": m1_src,
        "r1_est_rsun": r1,
        "l1_est_lsun": l1,
        "m2_min_msun": m2_min,
        "m2_i60_msun": m2_i60,
        "m2_min_1sig_lo_msun": m2_lo,
        "a_rsun": a_rsun,
        "a_au": a_au,
        "r_l1_peri_rsun": r_l1_peri,
        "roche_fill_peri": roche_fill,
        "astrom_wobble_mas_est": wobble_mas,
        "l2_ms_over_l1": l2_ms_over_l1,
        "f2_ms_over_f1_rvs860": f2_rvs860,
        "single_ms_ruled_out_bol": single_ms_ruled_out_bol,
        "single_ms_ruled_out_rvs860": single_ms_ruled_out_rvs860,
        "single_ms_companion_ruled_out": single_ms_ruled_out_rvs860,
    }


def audit_gaia_sb1_orbit_quality(row: dict[str, Any], *, ztf_confirms_period: bool = False) -> str:
    """Audit Gaia DR3 ``SB1``/``SB1C`` RVS orbit for unphysical Roche, eccentricity, or scan aliases."""
    per_d = _to_float(row.get("gaia_per_d", row.get("Per")))
    e_per = _to_float(row.get("gaia_e_per_d", row.get("e_Per")))
    ecc_in = _to_float(row.get("gaia_ecc", row.get("ecc")))
    ecc = min(max(ecc_in if math.isfinite(ecc_in) else 0.0, 0.0), 0.9999)
    n_rv = _to_float(row.get("gaia_n_rv", row.get("NRVp")))
    eff = _to_float(row.get("gaia_eff", row.get("eff")))
    signi = _to_float(row.get("gaia_signi", row.get("Signi")))
    goodness = _to_float(row.get("gaia_goodness", row.get("goodness")))
    roche_fill = _to_float(row.get("roche_fill_peri"))
    f_snr = _to_float(row.get("f_mass_snr"))

    if math.isfinite(roche_fill) and roche_fill > 1.15:
        return "ROCHE_PERIASTRON_OVERFLOW_IMPOSSIBLE"
    if math.isfinite(per_d) and ((per_d < 1.5 and ecc > 0.25) or (per_d < 0.7 and ecc > 0.10)):
        return "TIDAL_ECC_IMPOSSIBLE_SHORT_P"
    if (
        (ecc >= 0.70 and ((math.isfinite(n_rv) and n_rv < 18.0) or (math.isfinite(eff) and eff < 0.15)))
        or (ecc >= 0.85 and math.isfinite(n_rv) and n_rv < 25.0)
    ):
        return "SPURIOUS_HIGH_ECC_SPARSE_RVS"
    if (
        (math.isfinite(signi) and signi < 8.0)
        or (math.isfinite(goodness) and goodness > 4.5)
        or (math.isfinite(n_rv) and n_rv < 11.0)
        or (math.isfinite(e_per) and math.isfinite(per_d) and per_d > 0.0 and (e_per / per_d) > 0.05)
        or (math.isfinite(f_snr) and f_snr < 3.0)
    ):
        return "LOW_SIGNIFICANCE_OR_BAD_GOF"

    in_scan_alias = math.isfinite(per_d) and (
        abs(per_d - 0.5) <= 0.015
        or abs(per_d - 1.0) <= 0.025
        or 61.5 <= per_d <= 64.5
        or 180.0 <= per_d <= 185.5
        or 360.0 <= per_d <= 370.5
    )
    high_conf_rvs = (
        math.isfinite(n_rv) and n_rv >= 25.0
        and math.isfinite(signi) and signi >= 25.0
        and (not math.isfinite(goodness) or goodness <= 2.2)
    )
    if in_scan_alias and (not ztf_confirms_period) and (not high_conf_rvs):
        return "GAIA_SCAN_OR_DIURNAL_PERIOD_ALIAS"
    return "CLEAN_ORBIT"


def is_orbital_alias(freqs_cd: Any) -> Any:
    """Mask diurnal, rational, and Trap #14 + #15 lunar-diurnal beat forests ``k +- m/P_syn``."""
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

    for q in (2, 3, 4, 5):
        for p_num in range(1, 5 * q):
            if math.gcd(p_num, q) != 1:
                continue
            val = p_num / q
            if 0.04 <= val <= 48.0:
                bad |= (np.abs(f - val) <= 0.0035) | (np.abs(f - val * SIDEREAL_FREQ_INV_DAY) <= 0.0035)

    lunar_f = 1.0 / SYNODIC_MONTH_D
    for m in (1, 2):
        bad |= np.abs(f - m * lunar_f) <= 0.0025
    for m in (1, 2, 3, 4):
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
            tol_k = 0.0040 if m == 1 else 0.0030
            for base in (float(k), k * SIDEREAL_FREQ_INV_DAY):
                bad |= (np.abs(f - (base - m * lunar_f)) <= tol_k) | (
                    np.abs(f - (base + m * lunar_f)) <= tol_k
                )
    return bool(bad) if was_scalar else bad


def periods_agree_with_alias(p1: float, p2: float, tol: float = 0.025) -> bool:
    """Return True when two periods agree directly, by a factor of 2, or via 1/2-d sidereal beats."""
    if not (math.isfinite(p1) and math.isfinite(p2) and p1 > 0.0 and p2 > 0.0):
        return False
    ratio = p1 / p2
    if any(abs(ratio - r) / r <= tol for r in (1.0, 2.0, 0.5)):
        return True
    df = abs(1.0 / p1 - 1.0 / p2)
    return any(abs(df - k) <= tol or abs(df - k * SIDEREAL_FREQ_INV_DAY) <= tol for k in (1.0, 2.0))


def compare_gaia_and_ztf_periods(gaia_per_d: float, ztf_per_d: float) -> str:
    """Compare a Gaia ``SB1`` spectroscopic period against a clean ZTF photometric period."""
    pg = _to_float(gaia_per_d)
    pz = _to_float(ztf_per_d)
    if not (math.isfinite(pg) and pg > 0.0 and math.isfinite(pz) and pz > 0.0):
        return "NO_ZTF_PERIOD"
    if abs(pg / pz - 1.0) <= 0.025:
        return "EXACT_1X_MATCH"
    if abs(pg / (2.0 * pz) - 1.0) <= 0.025:
        return "ELLIPSOIDAL_2X_MATCH"
    if (
        abs(pg / (0.5 * pz) - 1.0) <= 0.025
        or abs(pg / (3.0 * pz) - 1.0) <= 0.025
        or abs((3.0 * pg) / pz - 1.0) <= 0.025
    ):
        return "HARMONIC_HALF_OR_DOUBLE_ALIAS"
    fg, fz = 1.0 / pg, 1.0 / pz
    for k in (1, 2):
        for b in (1.0, SIDEREAL_FREQ_INV_DAY):
            if abs(abs(fg - fz) - k * b) <= 0.025 or abs((fg + fz) - k * b) <= 0.025:
                return "DIURNAL_BEAT_ALIAS"
    return "INCOMPATIBLE_TRIPLE_OR_SPURIOUS"


def fit_two_harmonic_orbit(
    t: np.ndarray,
    y: np.ndarray,
    dy: np.ndarray,
    p_orb_d: float,
) -> tuple[float, float, float, float, float, float]:
    """Fit ``c0 + a1 cos(phi) + b1 sin(phi) + a2 cos(2 phi) + b2 sin(2 phi)`` at ``p_orb_d``."""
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
    ph_min = float(ph_grid[int(np.argmax(mod))])
    t0_min_mjd = t_mid + ph_min * float(p_orb_d)
    return float(amp1), float(amp2), float(snr_a1), float(snr_a2), float(r2), float(t0_min_mjd)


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
    max_n_fft: int = 1 << 20,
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


def _lono_forced_single_log10_fap(t: np.ndarray, y: np.ndarray, sigma_hom: float, gaia_per_d: float) -> float:
    """Analytic single-trial LONO ``log10(FAP)`` at ``1/P_Gaia`` and ``2/P_Gaia`` (zero look-elsewhere)."""
    if not (math.isfinite(gaia_per_d) and gaia_per_d > 0.0):
        return 0.0
    nights = np.floor(t).astype(np.int64)
    u_n, c_n = np.unique(nights, return_counts=True)
    if len(u_n) < 2:
        return 0.0
    worst = int(u_n[int(np.argmax(c_n))])
    keep = nights != worst
    nk = int(np.sum(keep))
    if nk < 20 or float(np.std(y[keep])) <= 0.0:
        return 0.0
    ls_k = LombScargle(t[keep], y[keep], np.full(nk, sigma_hom, dtype=np.float64), nterms=1)
    p1 = float(ls_k.power(1.0 / gaia_per_d))
    p2 = float(ls_k.power(2.0 / gaia_per_d))
    p_best = min(max(p1, p2, 0.0), 1.0 - 1e-15)
    dof_half = 0.5 * max(nk - 3, 1)
    # 2 independent trial harmonics (1x and 2x) => factor of 2.
    log10_fap = math.log10(2.0) + dof_half * math.log10(max(1.0 - p_best, 1e-300))
    return float(max(min(log10_fap, 0.0), -300.0))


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
    # Never test 2*f or 0.5*f as beats: 2*f is the physical ellipsoidal double-wave harmonic!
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
    """Return the highest-power non-aliased diurnal beat ``k +- f`` inside ``[f_min, f_max]``."""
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
    n_flat_core = int(np.sum(core & (y < max(0.06, 0.25 * dep))))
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
    p_min: float = 0.10,
    p_max: float = 40.0,
    max_nights: int = 15,
    max_periods: int = 25_000,
) -> np.ndarray:
    """Build exact harmonic trial periods ``dt / n`` linking the deepest multi-night dips."""
    idx_d = np.flatnonzero(dip_mask)
    if len(idx_d) < 2:
        return np.array([], dtype=np.float64)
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
                ns = np.arange(n_lo, min(n_hi, n_lo + 3000) + 1, dtype=np.float64)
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


def analyze_sb1_ztf_curve(
    df_ztf: pd.DataFrame | None,
    ra_deg: float,
    dec_deg: float,
    pmra_mas_yr: float = 0.0,
    pmdec_mas_yr: float = 0.0,
    gaia_per_d: float = float("nan"),
    max_sep_arcsec: float = 2.0,
    n_bls_periods: int = 45_000,
    skip_heavy_if_saturated: bool = False,
) -> dict[str, Any]:
    """Run forced ``P_Gaia`` + blind orbital ``RFFT+LS`` + blind/Dip-Pair ``BLS`` on one SB1 curve."""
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
        # Engine 0: forced at Gaia SB1 period
        "forced_amp1": float("nan"),
        "forced_amp2": float("nan"),
        "forced_snr_a1": float("nan"),
        "forced_snr_a2": float("nan"),
        "forced_r2": float("nan"),
        "forced_t0_min_mjd": float("nan"),
        "forced_lono_log10_fap": float("nan"),
        "forced_bls_period_d": float("nan"),
        "forced_bls_t0_mjd": float("nan"),
        "forced_bls_dur_min": float("nan"),
        "forced_bls_depth_mag": float("nan"),
        "forced_bls_n_in": 0,
        "forced_bls_n_in_g": 0,
        "forced_bls_n_in_r": 0,
        "forced_bls_n_nights": 0,
        "forced_bls_n_flat_core": 0,
        "forced_bls_snr_lono": float("nan"),
        # Engine 1: blind orbital/pulsational LS [0.04, 48.0] c/d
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
        # Engine 2: blind dense log-BLS + Dip-Pair Harmonic BLS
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

    if skip_heavy_if_saturated or n_tot < 30 or baseline_d < 15.0 or float(np.std(y)) <= 0.0:
        return out

    sigma_hom = max(float(np.median(dy)), 0.010)
    dy_hom = np.full_like(y, sigma_hom)
    pg = _to_float(gaia_per_d)

    # Engine 0: Forced P_Gaia two-harmonic fit + single-trial LONO FAP.
    if math.isfinite(pg) and pg >= 0.08:
        fa1, fa2, fs1, fs2, fr2, ft0 = fit_two_harmonic_orbit(t, y, dy_hom, pg)
        flono = _lono_forced_single_log10_fap(t, y, sigma_hom, pg)
        out.update({
            "forced_amp1": fa1,
            "forced_amp2": fa2,
            "forced_snr_a1": fs1,
            "forced_snr_a2": fs2,
            "forced_r2": fr2,
            "forced_t0_min_mjd": ft0,
            "forced_lono_log10_fap": flono,
        })

    # Engine 1: Blind orbital/pulsational RFFT+LS [0.04, 48.0] c/d (30 min - 25 d).
    f_orb_min, f_orb_max = 0.04, 48.0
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

        a1_1, a2_1, s1_1, s2_1, r2_1, t0_1 = fit_two_harmonic_orbit(t, y, dy_hom, p_ls)
        is_2x = False
        p_orb_final = p_ls
        h_out = (a1_1, a2_1, s1_1, s2_1, r2_1, t0_1)
        gaia_2x_match = math.isfinite(pg) and pg > 0.0 and abs(pg / (2.0 * p_ls) - 1.0) <= 0.025
        if p_ls <= 12.5 and (gaia_2x_match or p_ls <= 0.40):
            a1_2, a2_2, s1_2, s2_2, r2_2, t0_2 = fit_two_harmonic_orbit(t, y, dy_hom, 2.0 * p_ls)
            if gaia_2x_match or (
                math.isfinite(a1_2) and math.isfinite(s1_2) and math.isfinite(a2_2)
                and a1_2 >= 0.003 and s1_2 >= 3.0 and a2_2 >= 0.75 * a1_2
            ):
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

    # Engine 0b + Engine 2: Homoscedastic forced & blind BLS.
    dip4_mask = ((y >= 0.08) & (y / np.maximum(dy, 1e-4) >= 4.0)) | ((y >= 0.18) & (y / sigma_hom >= 4.5))
    if int(np.sum(dip4_mask)) >= 3 and n_tot >= 40:
        bls = BoxLeastSquares(t, -np.clip(y, -0.5, 4.0), dy_hom)

        # Forced BLS at P_Gaia, 0.5*P_Gaia, 2*P_Gaia.
        if math.isfinite(pg) and pg >= 0.08 and baseline_d >= 0.8 * pg:
            best_fb = None
            for p_ref in (pg, 0.5 * pg, 2.0 * pg):
                if p_ref < 0.08 or p_ref > baseline_d:
                    continue
                d_arr = np.unique(np.clip(
                    np.array([0.005, 0.012, 0.025, 0.05 * p_ref, 0.10 * p_ref], dtype=np.float64),
                    0.003,
                    0.45 * p_ref,
                ))
                res_f = bls.power(np.array([p_ref], dtype=np.float64), d_arr, objective="snr")
                cand_f = _select_best_bls(t, y, is_g, is_r, sigma_hom, res_f, min_df=0.001, top_k=2)
                if cand_f is not None and (
                    best_fb is None or (cand_f[8] == 0 and (best_fb[8] > 0 or cand_f[9] > best_fb[9]))
                ):
                    best_fb = cand_f
            if best_fb is not None:
                per_b, t0_b, dur_b, dep_b, n_in, n_ig, n_ir, n_ng, n_flat, s_lono = best_fb
                if n_flat == 0 and n_in >= 5 and n_ig >= 1 and n_ir >= 1 and n_ng >= 3 and s_lono >= 9.0 and dep_b >= 0.07:
                    out.update({
                        "forced_bls_period_d": float(per_b),
                        "forced_bls_t0_mjd": float(t0_b),
                        "forced_bls_dur_min": float(dur_b * 1440.0),
                        "forced_bls_depth_mag": float(dep_b),
                        "forced_bls_n_in": int(n_in),
                        "forced_bls_n_in_g": int(n_ig),
                        "forced_bls_n_in_r": int(n_ir),
                        "forced_bls_n_nights": int(n_ng),
                        "forced_bls_n_flat_core": 0,
                        "forced_bls_snr_lono": float(s_lono),
                    })

        # Blind Dip-Pair Harmonic BLS (0.10 - 40.0 d) + dense 45k log-BLS (0.10 - 20.0 d).
        best_bls = None
        dip_p = _build_dip_pair_periods(t, y, dip4_mask, p_min=0.10, p_max=40.0, max_nights=15, max_periods=25_000)
        if len(dip_p) > 0:
            res_dp = bls.power(dip_p, np.array([0.006, 0.015, 0.030]), objective="snr")
            cand_dp = _select_best_bls(t, y, is_g, is_r, sigma_hom, res_dp, min_df=0.004, top_k=6)
            if cand_dp is not None and (
                best_bls is None or (cand_dp[8] == 0 and (best_bls[8] > 0 or cand_dp[9] > best_bls[9]))
            ):
                best_bls = cand_dp

        periods_bls = np.geomspace(0.10, 20.0, int(n_bls_periods))
        periods_bls = periods_bls[~is_orbital_alias(1.0 / periods_bls)]
        if len(periods_bls) > 0:
            res_w = bls.power(periods_bls, np.array([0.008, 0.020, 0.040]), objective="snr")
            cand_w = _select_best_bls(t, y, is_g, is_r, sigma_hom, res_w, min_df=0.005, top_k=5)
            if cand_w is not None and (
                best_bls is None or (cand_w[8] == 0 and (best_bls[8] > 0 or cand_w[9] > best_bls[9]))
            ):
                best_bls = cand_w

        if best_bls is not None:
            per_b, t0_b, dur_b, dep_b, n_in, n_ig, n_ir, n_ng, n_flat, s_lono = best_bls
            out["bls_had_flat_core"] = bool(n_flat > 0)
            if n_flat == 0 and n_in >= 6 and n_ig >= 1 and n_ir >= 1 and n_ng >= 3 and s_lono >= 11.0 and dep_b >= 0.08:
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


def classify_sb1_candidate(row: dict[str, Any]) -> tuple[str, str, str]:
    """Classify one high-``f(M)`` Gaia ``SB1``/``SB1C`` blindly into 1 of 5 buckets (zero VSX labels)."""
    halo = str(row.get("halo_class", "CLEAN") or "CLEAN").strip()
    if halo and halo not in ("CLEAN", "NOT_CHECKED"):
        return BUCKET_SPURIOUS_OR_BLEND, "BLIND_FP_HALO_OR_BLEND", f"HALO_{halo}"

    gmag = _to_float(row.get("phot_g_mean_mag"))
    n_ztf = int(_to_float(row.get("n_ztf_tot"))) if math.isfinite(_to_float(row.get("n_ztf_tot"))) else 0
    ztf_sat = math.isfinite(gmag) and gmag < 12.6
    has_ztf = (not ztf_sat) and (n_ztf >= 30)

    pg = _to_float(row.get("gaia_per_d", row.get("Per")))
    bls_p = _to_float(row.get("bls_period_d"))
    bls_dep = _to_float(row.get("bls_depth_mag"))
    bls_lono = _to_float(row.get("bls_snr_lono"))
    bls_flat = int(_to_float(row.get("bls_n_flat_core"))) if math.isfinite(_to_float(row.get("bls_n_flat_core"))) else 0
    bls_ng = int(_to_float(row.get("bls_n_nights"))) if math.isfinite(_to_float(row.get("bls_n_nights"))) else 0
    bls_ig = int(_to_float(row.get("bls_n_in_g"))) if math.isfinite(_to_float(row.get("bls_n_in_g"))) else 0
    bls_ir = int(_to_float(row.get("bls_n_in_r"))) if math.isfinite(_to_float(row.get("bls_n_in_r"))) else 0
    bls_nin = int(_to_float(row.get("bls_n_in"))) if math.isfinite(_to_float(row.get("bls_n_in"))) else (bls_ig + bls_ir)
    bls_ok = bool(
        has_ztf and math.isfinite(bls_p) and bls_p > 0.0 and not bool(is_orbital_alias(1.0 / bls_p))
        and bls_flat == 0 and bls_nin >= 6 and bls_ng >= 3 and bls_ig >= 1 and bls_ir >= 1
        and math.isfinite(bls_lono) and bls_lono >= 11.0 and math.isfinite(bls_dep) and bls_dep >= 0.08
    )

    fbls_p = _to_float(row.get("forced_bls_period_d"))
    fbls_dep = _to_float(row.get("forced_bls_depth_mag"))
    fbls_lono = _to_float(row.get("forced_bls_snr_lono"))
    fbls_flat = int(_to_float(row.get("forced_bls_n_flat_core"))) if math.isfinite(_to_float(row.get("forced_bls_n_flat_core"))) else 0
    fbls_ng = int(_to_float(row.get("forced_bls_n_nights"))) if math.isfinite(_to_float(row.get("forced_bls_n_nights"))) else 0
    fbls_nin = int(_to_float(row.get("forced_bls_n_in"))) if math.isfinite(_to_float(row.get("forced_bls_n_in"))) else 0
    fbls_ok = bool(
        has_ztf and math.isfinite(fbls_p) and fbls_p > 0.0 and fbls_flat == 0
        and fbls_nin >= 5 and fbls_ng >= 3 and math.isfinite(fbls_lono) and fbls_lono >= 9.5
        and math.isfinite(fbls_dep) and fbls_dep >= 0.07
    )

    orb_p = _to_float(row.get("orb_period_d"))
    orb_raw_p = _to_float(row.get("orb_raw_ls_period_d"))
    orb_fap = _to_float(row.get("orb_log10_fap"))
    orb_lono = _to_float(row.get("orb_lono_log10_fap"))
    orb_amp = _to_float(row.get("orb_amp_mag"))
    orb_dual = _is_true(row.get("orb_dual_agree"))
    orb_oob = _is_true(row.get("orb_outofband_beat_wins"))
    is_2x = _is_true(row.get("is_ellipsoidal_2x"))
    if not math.isfinite(orb_raw_p) and math.isfinite(orb_p):
        orb_raw_p = orb_p / 2.0 if is_2x else orb_p
    orb_lunar = (
        (math.isfinite(orb_raw_p) and orb_raw_p > 0.0 and bool(is_orbital_alias(1.0 / orb_raw_p)))
        or (math.isfinite(orb_p) and orb_p > 0.0 and bool(is_orbital_alias(1.0 / orb_p)))
    )
    orb_ok = bool(
        has_ztf and math.isfinite(orb_p) and orb_p > 0.0
        and math.isfinite(orb_fap) and orb_fap <= -6.0
        and math.isfinite(orb_lono) and orb_lono <= -6.0
        and orb_dual and (not orb_oob) and (not orb_lunar)
    )

    ztf_best_p = bls_p if bls_ok else (fbls_p if fbls_ok else (orb_p if orb_ok else float("nan")))
    p_match = compare_gaia_and_ztf_periods(pg, ztf_best_p) if has_ztf else "NO_ZTF_PERIOD"
    ztf_confirms = p_match in ("EXACT_1X_MATCH", "ELLIPSOIDAL_2X_MATCH")

    q_flag = audit_gaia_sb1_orbit_quality(row, ztf_confirms_period=ztf_confirms)
    if q_flag != "CLEAN_ORBIT":
        return BUCKET_SPURIOUS_OR_BLEND, f"BLIND_FP_{q_flag}", q_flag

    if not has_ztf:
        if ztf_sat:
            return BUCKET_LOW_ZTF_OR_SATURATED, "BLIND_SATURATED_BRIGHT_G12P6", f"SAT_G={gmag:.2f}"
        return BUCKET_LOW_ZTF_OR_SATURATED, "BLIND_LOW_ZTF_COVERAGE", f"LOW_ZTF_N={n_ztf}"

    oid_off = _to_float(row.get("max_oid_offset_mag"))
    if math.isfinite(oid_off) and oid_off >= 0.20 and not (bls_ok or fbls_ok or (orb_ok and orb_lono <= -15.0)):
        return BUCKET_SPURIOUS_OR_BLEND, "BLIND_FP_OID_OFFSET", f"OID_OFFSET_{oid_off:.2f}"

    max_br3 = _to_float(row.get("max_bright_mag_3rd"))
    c2t = _to_float(row.get("chi2_trim_comb"))
    if math.isfinite(max_br3) and max_br3 >= 0.65 and math.isfinite(c2t) and c2t >= 5.0 and not (bls_ok or fbls_ok):
        return BUCKET_SPURIOUS_OR_BLEND, "BLIND_FP_OUTBURST_OR_CV", f"OUTBURST_BR3={max_br3:.2f}"

    a1 = _to_float(row.get("harm_amp1"))
    a2 = _to_float(row.get("harm_amp2"))
    fa1 = _to_float(row.get("forced_amp1"))
    fa2 = _to_float(row.get("forced_amp2"))
    fs2 = _to_float(row.get("forced_snr_a2"))
    flono = _to_float(row.get("forced_lono_log10_fap"))

    # Trap #16a: High-amplitude asymmetric single-wave pulsator (Cepheid / RR Lyr) RV-orbit mimic.
    if (not bls_ok) and (not fbls_ok):
        if orb_ok and p_match == "EXACT_1X_MATCH" and math.isfinite(orb_amp) and orb_amp >= 0.10 and (
            not math.isfinite(a2) or (math.isfinite(a1) and a1 > 1.6 * a2)
        ):
            return BUCKET_TRIPLE_OR_PULSATOR, "BLIND_PULSATOR_RV_ORBIT_MIMIC", f"CEPHEID_OR_PULS_AMP={orb_amp:.3f}"
        if (
            math.isfinite(flono) and flono <= -10.0 and math.isfinite(fa1) and fa1 >= 0.10
            and fa1 > 1.6 * max(fa2 if math.isfinite(fa2) else 0.0, 1e-4)
        ):
            return BUCKET_TRIPLE_OR_PULSATOR, "BLIND_PULSATOR_RV_ORBIT_MIMIC", f"FORCED_PULS_A1={fa1:.3f}"

    # Trap #16b: Gaia RVS period alias exposed by ZTF (0.5x, 2x, 3x, diurnal beat).
    if (bls_ok or orb_ok) and p_match in ("HARMONIC_HALF_OR_DOUBLE_ALIAS", "DIURNAL_BEAT_ALIAS"):
        return BUCKET_SPURIOUS_OR_BLEND, "BLIND_FP_GAIA_ZTF_PERIOD_ALIAS", f"{p_match}_PG={pg:.4f}_PZ={ztf_best_p:.4f}"

    # Trap #16c: Incompatible clean ZTF period => hierarchical triple or pulsator mimic.
    if (
        (bls_ok and bls_lono >= 14.0) or (orb_ok and orb_lono <= -10.0)
    ) and p_match == "INCOMPATIBLE_TRIPLE_OR_SPURIOUS":
        return BUCKET_TRIPLE_OR_PULSATOR, "BLIND_HIERARCHICAL_TRIPLE_ZTF_P_CONFLICT", f"PG={pg:.4f}_PZ={ztf_best_p:.4f}"

    # Trap #16d: High RUWE unexplained by the short-period inner SB1 wobble => unresolved outer triple.
    ruwe = _to_float(row.get("ruwe"))
    wobble = _to_float(row.get("astrom_wobble_mas_est"))
    if math.isfinite(ruwe) and ruwe >= 1.6 and math.isfinite(wobble) and wobble < 0.15 and math.isfinite(pg) and pg < 40.0:
        return BUCKET_TRIPLE_OR_PULSATOR, "BLIND_ASTROMETRIC_TRIPLE_HIGH_RUWE", f"RUWE={ruwe:.2f}_WOB={wobble:.3f}"

    if bls_ok or fbls_ok:
        use_p = bls_p if bls_ok else fbls_p
        use_d = bls_dep if bls_ok else fbls_dep
        use_s = bls_lono if bls_ok else fbls_lono
        return BUCKET_ECLIPSING_OR_LUMINOUS, "BLIND_ECLIPSING_HIGH_FM_SB1", f"ECL_P={use_p:.4f}d_DEP={use_d:.2f}_LONO={use_s:.1f}"

    evol = str(row.get("primary_evol_class", "LOW_PLX_SNR_UNKNOWN"))
    m2_lo = _to_float(row.get("m2_min_1sig_lo_msun"))
    roche_fill = _to_float(row.get("roche_fill_peri"))
    single_ms_out = _is_true(row.get("single_ms_companion_ruled_out"))
    l2_ratio = _to_float(row.get("l2_ms_over_l1"))
    f2_rvs = _to_float(row.get("f2_ms_over_f1_rvs860"))
    has_flame = _is_true(row.get("has_flame_params")) if "has_flame_params" in row else True
    # Use Gaia RVS 860 nm flux ratio (falls back to bolometric only when legacy row omits f2_ms_over_f1_rvs860).
    glare_ratio = f2_rvs if math.isfinite(f2_rvs) else (float("nan") if "f2_ms_over_f1_rvs860" in row else l2_ratio)
    giant_lum_ok = (evol == "MAIN_SEQUENCE_OR_TURN_OFF") or (math.isfinite(glare_ratio) and glare_ratio >= 0.50)

    ellip_locked = (
        math.isfinite(flono) and flono <= -8.0 and math.isfinite(fs2) and fs2 >= 5.5
        and math.isfinite(fa2) and fa2 >= 0.010 and fa2 >= 0.80 * max(fa1 if math.isfinite(fa1) else 0.0, 1e-4)
    ) or (
        orb_ok and p_match in ("EXACT_1X_MATCH", "ELLIPSOIDAL_2X_MATCH")
        and math.isfinite(a2) and a2 >= 0.010 and a2 >= 0.80 * max(a1 if math.isfinite(a1) else 0.0, 1e-4)
    )

    max_amp = max([v for v in (fa1, fa2, orb_amp if (orb_ok and ztf_confirms) else float("nan")) if math.isfinite(v)] or [0.0])
    quiet_detached = (not ellip_locked) and (max_amp < 0.035) and (not math.isfinite(roche_fill) or roche_fill <= 0.75)

    if quiet_detached and math.isfinite(m2_lo):
        if m2_lo >= 1.35 and (evol == "MAIN_SEQUENCE_OR_TURN_OFF" or m2_lo >= 2.20):
            if giant_lum_ok:
                if evol != "MAIN_SEQUENCE_OR_TURN_OFF" and not has_flame:
                    return BUCKET_DORMANT_REMNANT, "BLIND_DORMANT_BH_OR_NS_NO_FLAME_UNCONSTRAINED", f"NO_FLAME_F2F1_860={glare_ratio:.3f}_M2LO={m2_lo:.2f}"
                return BUCKET_DORMANT_REMNANT, "BLIND_DORMANT_BH_OR_NS_DETACHED", f"DETACHED_M2LO={m2_lo:.2f}_EVOL={evol}"
            return (
                BUCKET_ECLIPSING_OR_LUMINOUS,
                "BLIND_LUMINOUS_GIANT_CAN_HIDE_MS_COMPANION",
                f"RVS860_GLARE_F2F1={glare_ratio:.3f}_M2LO={m2_lo:.2f}",
            )
        if evol == "MAIN_SEQUENCE_OR_TURN_OFF" and single_ms_out and m2_lo >= 0.85:
            return BUCKET_DORMANT_REMNANT, "BLIND_DORMANT_MASSIVE_WD_OR_NS_MS_HOST", f"DARK_WD_NS_M2LO={m2_lo:.2f}"

    if (
        ellip_locked and math.isfinite(m2_lo) and m2_lo >= 1.25
        and (not math.isfinite(roche_fill) or roche_fill <= 0.98)
        and (evol == "MAIN_SEQUENCE_OR_TURN_OFF" or m2_lo >= 2.20)
    ):
        if giant_lum_ok:
            if evol != "MAIN_SEQUENCE_OR_TURN_OFF" and not has_flame:
                return BUCKET_DORMANT_REMNANT, "BLIND_DORMANT_BH_OR_NS_NO_FLAME_UNCONSTRAINED", f"NO_FLAME_ELLIP_F2F1_860={glare_ratio:.3f}_M2LO={m2_lo:.2f}"
            return BUCKET_DORMANT_REMNANT, "BLIND_ELLIPSOIDAL_COMPACT_REMNANT", f"ELLIP_M2LO={m2_lo:.2f}_EVOL={evol}"
        return (
            BUCKET_ECLIPSING_OR_LUMINOUS,
            "BLIND_LUMINOUS_GIANT_CAN_HIDE_MS_COMPANION",
            f"RVS860_GLARE_F2F1={glare_ratio:.3f}_M2LO={m2_lo:.2f}",
        )

    if ellip_locked or (orb_ok and ztf_confirms):
        return BUCKET_ECLIPSING_OR_LUMINOUS, "BLIND_ELLIPSOIDAL_OR_SPOTTED_LUMINOUS_SB1", f"LUM_VAR_PMATCH={p_match}"

    return BUCKET_ECLIPSING_OR_LUMINOUS, "BLIND_LUMINOUS_GIANT_OR_MS_PAIR_SB1", "CLEAN_DETACHED_LUMINOUS_COMPATIBLE"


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
