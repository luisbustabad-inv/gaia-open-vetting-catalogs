"""Binary astrophysics: dual-band glare (585/860 nm), ``K_Gaia/K0``, Roche, GW & DR4 comments.

Covers empirical traps:
- **Trap #16**: Luminous-giant glare at Gaia RVS ``860 nm`` (LB-1 / HR 6819 regime) + ``MS+MS`` triple caveat.
- **Trap #19**: Hidden ``REJECTED`` / ``SB2`` / ``SPURIOUS`` / ``DIB`` / ``SIB`` tokens in DR4 exoplanet comments.
- **Trap #20**: ``F2/F1 >= 1.0`` (``>= 3.0`` for ``M_G,0 < 0``) & joint ``K_Gaia / K0`` RV-vs-astrometry test.
"""

from __future__ import annotations

import math
import re
from typing import Any

import numpy as np
from scipy.integrate import quad

from .ids_and_io import to_finite_float

AU_KM = 149597870.7
# Exact CODATA Peters (1964) merger prefactor in Myr for P in days and masses in M_sun.
PETERS_GW_PREFACTOR_MYR = 47108.6358

_HC_KB_NM_K = 1.43877688e7
_BPRP_GRID = np.array([-0.60, -0.45, -0.30, -0.15, 0.00, 0.20, 0.40, 0.60, 0.82, 1.00, 1.20, 1.45, 1.75, 2.20, 2.80, 3.60, 5.00])
_TEFF_GRID = np.array([34000.0, 28000.0, 21000.0, 14500.0, 9900.0, 8250.0, 7100.0, 6400.0, 5772.0, 5280.0, 4800.0, 4350.0, 3950.0, 3550.0, 3180.0, 2850.0, 2500.0])
_BC_TEFF_GRID = np.array([2500.0, 3000.0, 3500.0, 4000.0, 4500.0, 5000.0, 5772.0, 6500.0, 7500.0, 10000.0, 15000.0, 22000.0, 30000.0, 40000.0])
_BC_G_GRID = np.array([-2.90, -1.95, -1.15, -0.62, -0.32, -0.15, -0.07, 0.02, 0.06, -0.25, -1.05, -1.95, -2.85, -3.65])

_TRAP19_VETO_TOKENS: tuple[str, ...] = ("REJECTED", "SB2?", "SB2", "SPURIOUS", "DIB", "SIB")
_TOKEN_SPLIT_RE = re.compile(r"[;,\s]+")


def estimate_teff_from_bprp0(bprp0: float, host_type: str = "MAIN_SEQUENCE") -> float:
    """Estimate host effective temperature ``Teff`` (K) from dereddened Gaia ``(BP - RP)_0``."""
    c = to_finite_float(bprp0)
    if not math.isfinite(c):
        return float("nan")
    if host_type == "HOT_SUBDWARF":
        return float(np.clip(28000.0 if c <= -0.35 else 24000.0, 20000.0, 40000.0))
    if host_type == "WHITE_DWARF":
        wd_c = np.array([-0.50, -0.25, 0.00, 0.25, 0.45, 0.70, 1.10])
        wd_t = np.array([30000.0, 18000.0, 11500.0, 8800.0, 7400.0, 6200.0, 4900.0])
        return float(np.interp(c, wd_c, wd_t))
    return float(np.interp(c, _BPRP_GRID, _TEFF_GRID))


def estimate_bc_g_from_teff(teff_k: float) -> float:
    """Empirical Gaia ``G``-band bolometric correction ``BC_G(Teff)`` (mag)."""
    t = to_finite_float(teff_k)
    if not math.isfinite(t) or t <= 500.0:
        return 0.0
    return float(np.interp(t, _BC_TEFF_GRID, _BC_G_GRID))


def ms_star_params(mass_msun: float) -> tuple[float, float, float]:
    """Return ZAMS main-sequence ``(L_lsun, Teff_K, R_rsun)`` for ``mass_msun``."""
    m = to_finite_float(mass_msun)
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
    """Blackbody surface-brightness ratio ``B_lambda(T2) / B_lambda(T1)`` at ``wavelength_nm``."""
    t2 = to_finite_float(teff2_k)
    t1 = to_finite_float(teff1_k)
    lam = to_finite_float(wavelength_nm)
    if not (math.isfinite(t2) and math.isfinite(t1) and math.isfinite(lam) and t2 > 500.0 and t1 > 500.0 and lam > 50.0):
        return float("nan")
    hc_kb = _HC_KB_NM_K / lam
    x1 = min(max(hc_kb / t1, 1e-4), 50.0)
    x2 = min(max(hc_kb / t2, 1e-4), 50.0)
    return float(math.expm1(x1) / math.expm1(x2))


def eggleton_roche_lobe_frac(q_primary_over_secondary: float) -> float:
    """Eggleton (1983) effective Roche-lobe radius ``R_L1 / a`` for ``q = M1 / M2``."""
    q = to_finite_float(q_primary_over_secondary)
    if not math.isfinite(q) or q <= 0.0:
        return float("nan")
    q13 = q ** (1.0 / 3.0)
    q23 = q13 * q13
    return float((0.49 * q23) / (0.60 * q23 + math.log1p(q13)))


def compute_dual_band_glare_metrics(
    *,
    abs_g_mag_dereddened: float,
    bp_rp_dereddened: float,
    m1_msun: float,
    m2_lower_msun: float,
    period_d: float,
    solution_type: str = "Orbital",
    note_is_sdb: bool = False,
    note_is_wd: bool = False,
    luminous_safety_margin: float = 3.0,
) -> dict[str, Any]:
    """Dual-band Planck glare test at ``G`` (``585 nm``) & ``RVS`` (``860 nm``) + Roche check.

    Note: ``m2_lower_msun`` is used both for the conservative MS companion flux floor
    and for the Eggleton Roche-lobe mass ratio ``q = M1 / M2`` (whereas ``C021`` evaluated
    Eggleton ``q`` at median ``M2`` while testing glare at ``m2_lower``).
    """
    mg0 = to_finite_float(abs_g_mag_dereddened)
    bprp0 = to_finite_float(bp_rp_dereddened)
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
    if math.isfinite(mg0) and math.isfinite(teff1) and teff1 > 0.0:
        l1_bol = float(10.0 ** (-0.4 * (mg0 + bc_g - 4.74)))
        r1_rsun = float(math.sqrt(max(l1_bol, 1e-10)) * ((5772.0 / teff1) ** 2))
    else:
        l1_bol = r1_rsun = float("nan")

    m2l = to_finite_float(m2_lower_msun)
    f_s_585 = f_s_860 = f_p_585 = f_p_860 = float("nan")
    if math.isfinite(m2l) and m2l > 0.0 and math.isfinite(r1_rsun) and r1_rsun > 0.0:
        _, t_s, r_s = ms_star_params(m2l)
        _, t_p, r_p = ms_star_params(0.5 * m2l)
        rf_s = (r_s / r1_rsun) ** 2
        rf_p = 2.0 * ((r_p / r1_rsun) ** 2)
        f_s_585 = float(rf_s * planck_brightness_ratio(t_s, teff1, 585.0))
        f_s_860 = float(rf_s * planck_brightness_ratio(t_s, teff1, 860.0))
        f_p_585 = float(rf_p * planck_brightness_ratio(t_p, teff1, 585.0))
        f_p_860 = float(rf_p * planck_brightness_ratio(t_p, teff1, 860.0))

    if str(solution_type or "").strip() == "SB1":
        eff_s, eff_p = f_s_860, f_p_860
    else:
        vals_s = [v for v in (f_s_585, f_s_860) if math.isfinite(v)]
        vals_p = [v for v in (f_p_585, f_p_860) if math.isfinite(v)]
        eff_s = max(vals_s) if vals_s else float("nan")
        eff_p = max(vals_p) if vals_p else float("nan")

    is_lum = (
        host_type in ("SUPERGIANT_OR_BRIGHT_GIANT", "LUMINOUS_OB_STAR")
        or (math.isfinite(mg0) and mg0 < 0.0 and host_type not in ("WHITE_DWARF", "HOT_SUBDWARF"))
    )
    fails_veto = bool(
        math.isfinite(eff_s) and (eff_s < 1.0 or (is_lum and eff_s < float(luminous_safety_margin)))
    )

    m1_v = to_finite_float(m1_msun)
    per = to_finite_float(period_d)
    r1_over_rl1 = float("nan")
    roche_overfill = False
    if all(math.isfinite(v) and v > 0.0 for v in (m1_v, m2l, per, r1_rsun)):
        a_rsun = 4.207 * (((m1_v + m2l) * (per ** 2)) ** (1.0 / 3.0))
        rl = a_rsun * eggleton_roche_lobe_frac(m1_v / m2l)
        if rl > 0.0:
            r1_over_rl1 = float(r1_rsun / rl)
            roche_overfill = bool(r1_over_rl1 > 1.05)

    return {
        "host_type": host_type,
        "teff1_est_k": teff1,
        "bc_g_est_mag": bc_g,
        "l1_bol_lsun": l1_bol,
        "r1_est_rsun": r1_rsun,
        "f_ratio_single_ms_585nm": f_s_585,
        "f_ratio_single_ms_860nm": f_s_860,
        "f_ratio_inner_ms_pair_585nm": f_p_585,
        "f_ratio_inner_ms_pair_860nm": f_p_860,
        "eff_single_ms_glare_ratio": eff_s,
        "eff_inner_pair_glare_ratio": eff_p,
        "fails_ms_glare_veto": fails_veto,
        "rules_out_single_ms": bool(math.isfinite(eff_s) and eff_s >= 1.0),
        "rules_out_inner_ms_ms_triple": bool(math.isfinite(eff_p) and eff_p >= 1.0),
        "r1_over_rl1": r1_over_rl1,
        "roche_overfill_flag": roche_overfill,
    }


def compute_joint_rv_consistency(
    *,
    solution_type: str,
    semi_major_axis_mas: float,
    parallax_mas: float,
    period_d: float,
    eccentricity: float,
    inclination_deg: float,
    semi_amplitude_primary_kms: float,
    tentative_parallax_bias_mas: float = 0.0,
    significance: float = float("nan"),
) -> dict[str, Any]:
    """Compare spectroscopic ``K_Gaia`` vs. dark-companion prediction ``K0`` (``AstroSpectroSB1``)."""
    out: dict[str, Any] = {
        "a0_photocenter_au": float("nan"),
        "k0_dark_pred_kms": float("nan"),
        "rv_k_over_k0_dark": float("nan"),
        "rv_astrom_status": "NOT_APPLICABLE",
    }
    if str(solution_type or "").strip() != "AstroSpectroSB1":
        return out
    a_mas = to_finite_float(semi_major_axis_mas)
    plx = to_finite_float(parallax_mas)
    bias = to_finite_float(tentative_parallax_bias_mas)
    per = to_finite_float(period_d)
    ecc = to_finite_float(eccentricity)
    inc = to_finite_float(inclination_deg)
    k_g = to_finite_float(semi_amplitude_primary_kms)
    sig = to_finite_float(significance)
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


def peters_gw_merger_time_myr(
    period_d: float,
    m1_msun: float,
    m2_msun: float,
    *,
    eccentricity: float = 0.0,
    is_detached: bool = True,
    integrate_eccentricity: bool = True,
) -> float:
    """CODATA Peters (1964) GW merger timescale (Myr); returns ``NaN`` if mass-transferring.

    When ``integrate_eccentricity=True`` (default) and ``eccentricity > 0``, evaluates the
    exact coupled ``(a, e)`` Peters (1964, Phys. Rev. 136, B1224, Eq. 5.14) inspiral
    integral via ``e = e0 * u`` (``u in [0, 1]``). When ``False``, multiplies ``t_circ``
    by the instantaneous ``(1 - e^2)^(7/2) / F(e)`` enhancement factor (a lower bound).
    """
    if not is_detached:
        return float("nan")
    p, m1, m2, e = (
        to_finite_float(period_d),
        to_finite_float(m1_msun),
        to_finite_float(m2_msun),
        to_finite_float(eccentricity),
    )
    if not (math.isfinite(p) and math.isfinite(m1) and math.isfinite(m2) and p > 0.0 and m1 > 0.0 and m2 > 0.0):
        return float("nan")
    if not math.isfinite(e) or e < 0.0 or e >= 1.0:
        return float("nan")
    t_circ = PETERS_GW_PREFACTOR_MYR * ((m1 + m2) ** (1.0 / 3.0)) / (m1 * m2) * (p ** (8.0 / 3.0))
    if e == 0.0:
        return float(t_circ)
    e2 = e * e
    if not integrate_eccentricity:
        ecc_fac = ((1.0 - e2) ** 3.5) / (1.0 + (73.0 / 24.0) * e2 + (37.0 / 96.0) * e2 * e2)
        return float(t_circ * ecc_fac)
    pref = (48.0 / 19.0) * ((1.0 - e2) ** 4) * ((1.0 + (121.0 / 304.0) * e2) ** (-3480.0 / 2299.0))
    integ, _ = quad(
        lambda u_var: (u_var ** (29.0 / 19.0))
        * ((1.0 + (121.0 / 304.0) * e2 * u_var * u_var) ** (1181.0 / 2299.0))
        / ((1.0 - e2 * u_var * u_var) ** 1.5),
        0.0,
        1.0,
        epsabs=1e-12,
        epsrel=1e-11,
    )
    return float(t_circ * pref * integ)


def parse_dr4_exoplanet_comment_veto(comments: Any) -> tuple[bool, str]:
    """Trap #19 parser for ``gaiadr4.gaia_exoplanet_candidates.comments``."""
    if comments is None or (isinstance(comments, float) and not math.isfinite(comments)):
        return False, ""
    raw = str(comments).strip()
    if not raw or raw.lower() == "nan":
        return False, ""
    tokens = [t.strip().upper() for t in _TOKEN_SPLIT_RE.split(raw) if t.strip()]
    for tok in _TRAP19_VETO_TOKENS:
        if tok in tokens:
            return True, tok
    return False, ""
