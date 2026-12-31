"""Core astrophysics, anti-trap math & blind 5-bucket classifier for Color #26.

Audits 100% of ``gaiadr4.nss_vim_fl`` (N = 3,775 unique all-sky sources:
2,841 ``VIMF`` + 934 ``VIML`` linear-derivative solutions) across 27 Gaia DR4
companion tables (including both primary and secondary roles in
``nss_resolved_pair``), ``<=30"`` Gaia DR3 neighbor halos with VIM position-angle
alignment, AllWISE, 10.5-yr NEOWISE-R, unclipped dual-band ZTF DR curves
(``HMJD_UTC -> BJD_TDB``), ``nss_masses`` Planck glare checks, and independent
post-blind AAVSO VSX validation (zero VSX leakage into primary buckets).

VIML bound-orbit lower-limit total mass derivation:
For a binary/triple with unresolved photocentre VIM vector ``D = (vim_d_ra, vim_d_dec)``
and time derivative ``dD = (derivative_vim_d_ra, derivative_vim_d_dec)``, the projected
component separation satisfies ``r_perp = D / (beta * plx)`` and relative projected speed
``v_perp = dD / (beta * plx)`` where ``0 < beta = f_c / F_ref < 1`` (for a constant
companion) or ``|beta| <= 1`` in general. A bound Keplerian orbit obeys ``E <= 0``, so:
    ``M_tot >= r_perp * v_perp^2 / (2 * G) = D * dD^2 / (8 * pi^2 * beta^3 * plx^3)``
Since ``beta < 1``, dropping ``beta`` yields the model-independent lower bound:
    ``M_vim_min (M_sun) = (D_mas * dD_masyr^2) / (8 * pi^2 * plx_mas^3)``.

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import json
import math
import re
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from astropy.timeseries import LombScargle
from astropy.utils import iers

iers.conf.auto_download = False
iers.conf.auto_max_age = None

from gaia_vetting import (
    GAIA_DR3_EPOCH_YEAR,
    GAIA_DR4_EPOCH_YEAR,
    J2000_EPOCH_YEAR,
    SAFE_NA_VALUES,
    SIDEREAL_FREQ_INV_DAY,
    SYNODIC_MONTH_D,
    align_ztf_per_oid,
    angular_sep_arcsec,
    bright_side_floored_errors,
    classify_bright_halo_contamination,
    classify_vsx_provenance,
    compute_neowise_visit_metrics,
    dumps_strict_json,
    estimate_bc_g_from_teff,
    estimate_teff_from_bprp0,
    hmjd_utc_to_bjd_tdb,
    is_lunar_or_diurnal_alias,
    is_self_match_neighbor,
    is_true_flag,
    ms_star_params,
    planck_brightness_ratio,
    propagate_ra_dec,
    repair_utf8_mojibake,
    sanitize_json,
    to_finite_float,
    validate_gaia_source_ids,
)

# 5 mutually exclusive blind vetting buckets for Color #26 (zero VSX leakage).
BUCKET_B1_TRIPLE_EB = "CONFIRMED_HIERARCHICAL_TRIPLE_EB_VIM"
BUCKET_B2_PULS_LPV = "CLEAN_PULSATOR_OR_LPV_BINARY_VIM"
BUCKET_B3_OTHER_YSO = "CLEAN_OTHER_OR_YSO_VARIABLE_VIM"
BUCKET_B4_RESOLVED_OR_BORDERLINE = "RESOLVED_WIDE_OR_BORDERLINE_QUALITY_VIM"
BUCKET_B5_REFUTED = "REFUTED_OPTICAL_BLEND_HALO_SPURIOUS_OR_UNBOUND"

ALL_BUCKETS: tuple[str, ...] = (
    BUCKET_B1_TRIPLE_EB,
    BUCKET_B2_PULS_LPV,
    BUCKET_B3_OTHER_YSO,
    BUCKET_B4_RESOLVED_OR_BORDERLINE,
    BUCKET_B5_REFUTED,
)

# Sub-tiers for B1 and B2.
TIER_B1_VIML_ORBITAL = "TIER_B1_VIML_ORBITAL"
TIER_B1_VIMF_ZTF_OR_RVS = "TIER_B1_VIMF_ZTF_OR_RVS"
TIER_B1_VIMF_GAIA_ONLY = "TIER_B1_VIMF_GAIA_ONLY"

TIER_B2_LPV_SYMBIOTIC = "TIER_B2_LPV_SYMBIOTIC"
TIER_B2_CEPHEID_BINARY = "TIER_B2_CEPHEID_BINARY"
TIER_B2_RRLYRAE_BINARY = "TIER_B2_RRLYRAE_BINARY"
TIER_B2_DSCT_OTHER_PULS = "TIER_B2_DSCT_OTHER_PULS"

WISE_W1_SAT_GUARD_MAG = 7.0
E_BPRP_OVER_AG = 0.50

# Deterministic dynamical solution priority (excluding EclipsingBinary phot-only solutions).
DYN_PRIORITY: tuple[str, ...] = (
    "EclipsingSpectroSB1",
    "AstroSpectroSB1",
    "Orbital",
    "SB1",
    "SB1ScanAngleK1",
    "SB1ScanAngleK12",
    "SB2",
    "SB2C",
    "EclipsingBinary",
)

# Vari classifier classes mapped into B1/B2.
PULS_LPV_CLF_CLASSES: frozenset[str] = frozenset({
    "LPV", "M", "RR", "RRAB", "RRC", "RRD", "ARRD",
    "CEP", "DCEP", "T2CEP", "ACEP", "DSCT|SXPHE", "SYST",
})

# Regexes for independent VSX classification grouping (post-blind ONLY).
# Trailing (?![A-Z]) prevents prefix leakage (e.g., M matching MISC); RS CVn spotted
# rotators and UXOR YSOs belong in YSO_ROT_BE rather than eclipsing binaries / VAR_OTHER.
_RE_VSX_EB = re.compile(r"(?<![A-Z])(EA|EB|EW|EP|ELL|ECL|EC|ESD|ED|W\s*UMA|BETA\s*LYR|ALGOL|E)(?![A-Z])", re.I)
_RE_VSX_LPV = re.compile(r"(?<![A-Z])(M|MIRA|SR|SRA|SRB|SRC|SRD|SRS|LPV|L|LB|LC|OSARG|RCB)(?![A-Z])", re.I)
_RE_VSX_PULS = re.compile(r"(?<![A-Z])(RR|RRAB|RRC|RRD|CEP|DCEP|DCEPS|CW|CWA|CWB|T2CEP|ACEP|BLHER|RV|DSCT|HADS|SXPHE|BCEP|SPB|GDOR)(?![A-Z])", re.I)
_RE_VSX_YSO_ROT = re.compile(r"(?<![A-Z])(YSO|TTS|CTTS|WTTS|UXOR|INT|INA|INB|INS|INSA|INSB|INST|IN|ISA|ISB|EXOR|FUOR|ROT|RS|BY|FKCOM|BE|GCAS|HB|UV|ACV|SXARI)(?![A-Z])", re.I)
_RE_VSX_CV_SYST = re.compile(r"(?<![A-Z])(CV|UG|UGSU|UGSS|UGZ|DN|N|NA|NB|NC|NL|NR|AM|DQ|ZAND|SYST|V\*)(?![A-Z])", re.I)

NON_LPV_CLF_CLASSES: frozenset[str] = frozenset({
    "YSO", "BE|GCAS", "CV", "RS", "SOLARLIKE", "S",
    "ACV|CP|MCP|ROAM|ROAP|SXARI", "AGN", "WD", "EP",
})

EIGHT_PI_SQ = 8.0 * (math.pi ** 2)


def pa_diff_mod180_deg(pa1_deg: float, pa2_deg: float) -> float:
    """Return smallest acute angle in ``[0, 90]`` deg between two undirected axes mod 180 deg."""
    a1 = to_finite_float(pa1_deg)
    a2 = to_finite_float(pa2_deg)
    if not (math.isfinite(a1) and math.isfinite(a2)):
        return float("nan")
    d = abs((a1 - a2) % 180.0)
    return float(min(d, 180.0 - d))


def compute_position_angle_deg(ra0_deg: float, dec0_deg: float, ra1_deg: float, dec1_deg: float) -> float:
    """Compute East-of-North position angle in ``[0, 360)`` deg from target 0 to neighbor 1."""
    r0, d0, r1, d1 = map(to_finite_float, (ra0_deg, dec0_deg, ra1_deg, dec1_deg))
    if not all(math.isfinite(v) for v in (r0, d0, r1, d1)):
        return float("nan")
    dra = ((r1 - r0 + 180.0) % 360.0) - 180.0
    x = dra * math.cos(math.radians(0.5 * (d0 + d1)))
    y = d1 - d0
    if x == 0.0 and y == 0.0:
        return float("nan")
    return float(math.degrees(math.atan2(x, y)) % 360.0)


def parse_vim_correlations(corr_val: Any) -> tuple[float, float]:
    """Extract Gaia DR4 ``nss_vim_fl`` component correlations ``(rho_D, rho_dD)``.

    Per Gaia DR4 data model §25.10.14, ``correlations`` packs the lower triangle
    of the parameter correlation matrix: 21 entries for ``VIMF`` (7 parameters;
    index 20 = ``corr(vim_d_ra, vim_d_dec)``) and 36 entries for ``VIML``
    (9 parameters; index 20 = ``corr(vim_d_ra, vim_d_dec)``,
    index 35 = ``corr(derivative_vim_d_ra, derivative_vim_d_dec)``).
    """
    if corr_val is None or (isinstance(corr_val, float) and math.isnan(corr_val)):
        return float("nan"), float("nan")
    if isinstance(corr_val, (list, tuple, np.ndarray)):
        vals = [to_finite_float(x) for x in corr_val]
    else:
        s = str(corr_val).strip()
        if not s or s.lower() in ("nan", "none"):
            return float("nan"), float("nan")
        toks = [t.strip() for t in s.strip("()[] ").split(",") if t.strip()]
        vals = [to_finite_float(t) for t in toks]
    rho_d = vals[20] if (len(vals) > 20 and math.isfinite(vals[20]) and abs(vals[20]) <= 1.0001) else float("nan")
    rho_dd = vals[35] if (len(vals) > 35 and math.isfinite(vals[35]) and abs(vals[35]) <= 1.0001) else float("nan")
    if math.isfinite(rho_d):
        rho_d = float(max(-1.0, min(1.0, rho_d)))
    if math.isfinite(rho_dd):
        rho_dd = float(max(-1.0, min(1.0, rho_dd)))
    return rho_d, rho_dd


def compute_vim_geometry_and_kinematics(
    *,
    solution_type: str,
    vim_d_ra: float,
    vim_d_ra_error: float,
    vim_d_dec: float,
    vim_d_dec_error: float,
    derivative_vim_d_ra: float = float("nan"),
    derivative_vim_d_ra_error: float = float("nan"),
    derivative_vim_d_dec: float = float("nan"),
    derivative_vim_d_dec_error: float = float("nan"),
    correlations: Any = None,
    vim_parallax: float = float("nan"),
    vim_parallax_error: float = float("nan"),
    gs_parallax: float = float("nan"),
    gs_parallax_error: float = float("nan"),
    ref_flux_g: float = float("nan"),
    phot_g_mean_flux: float = float("nan"),
    bp_rp: float = float("nan"),
    ipd_gof_harmonic_amplitude: float = float("nan"),
    ipd_gof_harmonic_phase: float = float("nan"),
) -> dict[str, Any]:
    """Compute VIM vector geometry, covariance-propagated S/R, IPD alignment, and VIML mass indicator."""
    sol_t = str(solution_type or "").strip().upper()
    dra = to_finite_float(vim_d_ra)
    edra = to_finite_float(vim_d_ra_error)
    ddec = to_finite_float(vim_d_dec)
    eddec = to_finite_float(vim_d_dec_error)
    rho_d, rho_dd = parse_vim_correlations(correlations)

    vim_r = vim_r_err = vim_r_snr = vim_pa = vim_pa180 = float("nan")
    vim_r_err_cov = vim_r_snr_cov = float("nan")
    if math.isfinite(dra) and math.isfinite(ddec):
        vim_r = float(math.hypot(dra, ddec))
        vim_pa = float(math.degrees(math.atan2(dra, ddec)) % 360.0)
        vim_pa180 = float(vim_pa % 180.0)
        if math.isfinite(edra) and math.isfinite(eddec) and edra >= 0.0 and eddec >= 0.0:
            if vim_r > 1e-12:
                vim_r_err = float(math.hypot(dra * edra, ddec * eddec) / vim_r)
                if math.isfinite(rho_d):
                    var_cov = max(0.0, (dra * edra) ** 2 + (ddec * eddec) ** 2 + 2.0 * rho_d * dra * ddec * edra * eddec)
                    vim_r_err_cov = float(math.sqrt(var_cov) / vim_r)
            else:
                vim_r_err = float(math.hypot(edra, eddec))
                if math.isfinite(rho_d):
                    vim_r_err_cov = vim_r_err
            if vim_r_err > 0.0:
                vim_r_snr = float(vim_r / vim_r_err)
            if math.isfinite(vim_r_err_cov) and vim_r_err_cov > 0.0:
                vim_r_snr_cov = float(vim_r / vim_r_err_cov)

    vplx = to_finite_float(vim_parallax)
    evplx = to_finite_float(vim_parallax_error)
    gplx = to_finite_float(gs_parallax)
    egplx = to_finite_float(gs_parallax_error)

    plx_use = vplx if (math.isfinite(vplx) and vplx > 0.0) else gplx
    plx_err_use = evplx if (math.isfinite(vplx) and vplx > 0.0 and math.isfinite(evplx) and evplx >= 0.0) else egplx
    plx_snr = float(plx_use / plx_err_use) if (math.isfinite(plx_use) and math.isfinite(plx_err_use) and plx_err_use > 0.0) else float("nan")
    a_min_au = float(vim_r / plx_use) if (math.isfinite(vim_r) and math.isfinite(plx_use) and plx_use > 0.0) else float("nan")

    plx_diff_sig = float("nan")
    if all(math.isfinite(v) for v in (vplx, evplx, gplx, egplx)) and (evplx > 0.0 or egplx > 0.0):
        plx_diff_sig = float(abs(vplx - gplx) / math.hypot(evplx, egplx))

    ipd_amp = to_finite_float(ipd_gof_harmonic_amplitude)
    ipd_ph = to_finite_float(ipd_gof_harmonic_phase)
    vim_ipd_pa_diff = float("nan")
    if math.isfinite(vim_pa) and math.isfinite(ipd_amp) and ipd_amp >= 0.05 and math.isfinite(ipd_ph):
        vim_ipd_pa_diff = pa_diff_mod180_deg(vim_pa, ipd_ph)

    rf = to_finite_float(ref_flux_g)
    gf = to_finite_float(phot_g_mean_flux)
    ref_flux_ratio = float(rf / gf) if (math.isfinite(rf) and math.isfinite(gf) and gf > 0.0) else float("nan")

    # VIML time-derivative Keplerian bound-orbit diagnostics.
    ddra = to_finite_float(derivative_vim_d_ra)
    eddra = to_finite_float(derivative_vim_d_ra_error)
    dddec = to_finite_float(derivative_vim_d_dec)
    edddec = to_finite_float(derivative_vim_d_dec_error)
    bprp = to_finite_float(bp_rp)

    has_deriv = bool(math.isfinite(ddra) and math.isfinite(dddec))
    dvim_r = dvim_r_err = dvim_r_snr = float("nan")
    dvim_r_err_cov = dvim_r_snr_cov = float("nan")
    viml_angle_deg = viml_timescale_yr = float("nan")
    m_vim_min = m_vim_min_3sig = float("nan")
    viml_unbound = False
    viml_linear_breakdown = False

    if has_deriv:
        dvim_r = float(math.hypot(ddra, dddec))
        if math.isfinite(eddra) and math.isfinite(edddec) and eddra >= 0.0 and edddec >= 0.0:
            if dvim_r > 1e-12:
                dvim_r_err = float(math.hypot(ddra * eddra, dddec * edddec) / dvim_r)
                if math.isfinite(rho_dd):
                    dvar_cov = max(0.0, (ddra * eddra) ** 2 + (dddec * edddec) ** 2 + 2.0 * rho_dd * ddra * dddec * eddra * edddec)
                    dvim_r_err_cov = float(math.sqrt(dvar_cov) / dvim_r)
            else:
                dvim_r_err = float(math.hypot(eddra, edddec))
                if math.isfinite(rho_dd):
                    dvim_r_err_cov = dvim_r_err
            if dvim_r_err > 0.0:
                dvim_r_snr = float(dvim_r / dvim_r_err)
            if math.isfinite(dvim_r_err_cov) and dvim_r_err_cov > 0.0:
                dvim_r_snr_cov = float(dvim_r / dvim_r_err_cov)

        if math.isfinite(vim_r) and vim_r > 0.0 and dvim_r > 0.0:
            dot_abs = abs(dra * ddra + ddec * dddec)
            cos_ang = min(1.0, max(0.0, dot_abs / (vim_r * dvim_r)))
            viml_angle_deg = float(math.degrees(math.acos(cos_ang)))
            viml_timescale_yr = float(vim_r / dvim_r)

        if math.isfinite(vim_r) and math.isfinite(plx_use) and plx_use > 0.0:
            m_vim_min = float((vim_r * (dvim_r ** 2)) / (EIGHT_PI_SQ * (plx_use ** 3)))
            if math.isfinite(vim_r_err) and math.isfinite(dvim_r_err) and math.isfinite(plx_err_use) and plx_err_use >= 0.0:
                r_lo = max(0.0, vim_r - 3.0 * vim_r_err)
                dr_lo = max(0.0, dvim_r - 3.0 * dvim_r_err)
                p_hi = plx_use + 3.0 * plx_err_use
                m_vim_min_3sig = float((r_lo * (dr_lo ** 2)) / (EIGHT_PI_SQ * (p_hi ** 3)))
            else:
                m_vim_min_3sig = m_vim_min

        if (
            sol_t == "VIML"
            and math.isfinite(dvim_r_snr) and dvim_r_snr >= 5.0
            and math.isfinite(m_vim_min_3sig)
            and (m_vim_min_3sig > 25.0 or (math.isfinite(bprp) and bprp > 0.5 and m_vim_min_3sig > 15.0))
        ):
            viml_unbound = True
        if sol_t == "VIML" and math.isfinite(dvim_r_snr) and dvim_r_snr >= 5.0 and math.isfinite(viml_timescale_yr) and viml_timescale_yr < 1.0:
            viml_linear_breakdown = True

    return {
        "vim_r_mas": vim_r,
        "vim_r_err_mas": vim_r_err,
        "vim_r_snr": vim_r_snr,
        "vim_d_corr": rho_d,
        "vim_r_err_cov_mas": vim_r_err_cov,
        "vim_r_snr_cov": vim_r_snr_cov,
        "vim_pa_deg": vim_pa,
        "vim_pa_mod180_deg": vim_pa180,
        "plx_used_mas": plx_use,
        "plx_err_used_mas": plx_err_use,
        "plx_snr": plx_snr,
        "a_min_au": a_min_au,
        "plx_diff_sigma": plx_diff_sig,
        "vim_ipd_pa_diff_deg": vim_ipd_pa_diff,
        "ref_flux_ratio": ref_flux_ratio,
        "has_viml_derivative": has_deriv,
        "dvim_r_masyr": dvim_r,
        "dvim_r_err_masyr": dvim_r_err,
        "dvim_r_snr": dvim_r_snr,
        "dvim_d_corr": rho_dd,
        "dvim_r_err_cov_masyr": dvim_r_err_cov,
        "dvim_r_snr_cov": dvim_r_snr_cov,
        "viml_angle_deg": viml_angle_deg,
        "viml_timescale_yr": viml_timescale_yr,
        "m_vim_min_msun": m_vim_min,
        "m_vim_min_3sig_msun": m_vim_min_3sig,
        "viml_unbound_flag": viml_unbound,
        "viml_linear_breakdown_flag": viml_linear_breakdown,
    }


def evaluate_nss_resolved_pair_kinematics(
    *,
    solution_type: str = "",
    sep_raw: float = float("nan"),
    sep_au: float = float("nan"),
    pmra_diff: float = float("nan"),
    pmdec_diff: float = float("nan"),
    plx_mas: float = float("nan"),
) -> dict[str, Any]:
    """Convert ``nss_resolved_pair.separation`` (mas -> arcsec) and evaluate kinematic binding.

    In Gaia DR4 ``gaiadr4.nss_resolved_pair``, ``separation`` is stored in milliarcseconds
    (typically 1,000-4,000 mas) and ``physical_flags`` is a multi-element boolean tuple
    (NOT a scalar bound/unbound boolean). Binding is therefore evaluated from
    ``solution_type`` (``ResolvedPairFixed`` = common parallax & proper motion) and relative
    tangential velocity ``v_rel`` against Keplerian escape velocity ``v_esc`` (assuming
    generous ``M_tot = 3 M_sun`` with a ``2x`` margin).
    """
    st = str(solution_type or "").strip()
    sr = to_finite_float(sep_raw)
    sep_arcsec = (sr / 1000.0) if (math.isfinite(sr) and sr > 20.0) else sr
    sau = to_finite_float(sep_au)
    dpr = to_finite_float(pmra_diff)
    dpd = to_finite_float(pmdec_diff)
    plx = to_finite_float(plx_mas)

    dpm = float(math.hypot(dpr, dpd)) if (math.isfinite(dpr) and math.isfinite(dpd)) else float("nan")
    v_rel = float(4.74047 * dpm / plx) if (math.isfinite(dpm) and math.isfinite(plx) and plx > 0.0) else float("nan")
    v_esc = float(math.sqrt(2.0 * 887.127 * 3.0 / max(sau, 1.0))) if (math.isfinite(sau) and sau > 0.0) else float("nan")

    if st == "ResolvedPairFixed":
        status = "BOUND_FIXED"
    elif math.isfinite(v_rel) and math.isfinite(v_esc) and v_esc > 0.0:
        if v_rel > 2.0 * v_esc and math.isfinite(dpm) and dpm > 3.0:
            status = "UNBOUND_OPTICAL"
        elif v_rel <= 2.0 * v_esc:
            status = "BOUND_LINEAR"
        else:
            status = "UNKNOWN"
    else:
        status = "UNKNOWN"

    return {
        "nss_rp_sep_arcsec": float(sep_arcsec) if math.isfinite(sep_arcsec) else float("nan"),
        "nss_rp_dpm_masyr": dpm,
        "nss_rp_v_rel_kms": v_rel,
        "nss_rp_v_esc_kms": v_esc,
        "nss_rp_kinematic_status": status,
    }


def _pair_is_comoving_physical(
    *,
    plx0: float,
    eplx0: float,
    pmra0: float,
    epmra0: float,
    pmdec0: float,
    epmdec0: float,
    plx_n: float,
    eplx_n: float,
    pmra_n: float,
    epmra_n: float,
    pmdec_n: float,
    epmdec_n: float,
) -> tuple[bool, bool]:
    """Return ``(is_comoving_physical, kinematics_explicitly_disagree)``."""
    has_p = all(math.isfinite(v) for v in (plx0, eplx0, plx_n, eplx_n)) and (eplx0 > 0.0 or eplx_n > 0.0)
    has_mu = all(math.isfinite(v) for v in (pmra0, pmdec0, pmra_n, pmdec_n))
    if not (has_p and has_mu):
        return False, False
    sp = math.hypot(eplx0, eplx_n)
    plx_diff_sig = abs(plx_n - plx0) / max(sp, 1e-6)
    epr0 = epmra0 if (math.isfinite(epmra0) and epmra0 >= 0.0) else 0.0
    epd0 = epmdec0 if (math.isfinite(epmdec0) and epmdec0 >= 0.0) else 0.0
    eprn = epmra_n if (math.isfinite(epmra_n) and epmra_n >= 0.0) else 0.0
    epdn = epmdec_n if (math.isfinite(epmdec_n) and epmdec_n >= 0.0) else 0.0
    dpm = math.hypot(pmra_n - pmra0, pmdec_n - pmdec0)
    spm = math.sqrt(epr0 ** 2 + epd0 ** 2 + eprn ** 2 + epdn ** 2)
    mu_tol = max(3.0 * spm, 2.0)
    good_p0 = (plx0 > 0.0) and (eplx0 > 0.0) and (plx0 / eplx0 >= 3.0)
    good_pn = (plx_n > 0.0) and (eplx_n > 0.0) and (plx_n / eplx_n >= 3.0)
    if good_p0 and good_pn and plx_diff_sig <= 3.0 and dpm <= mu_tol:
        return True, False
    if plx_diff_sig > 3.0 or dpm > max(5.0 * spm, 4.0):
        return False, True
    return False, False


def parse_nss_rp_physical_flags(val: Any) -> dict[str, Any]:
    """Parse ``gaiadr4.nss_resolved_pair.physical_flags`` (tuple or legacy scalar).

    In Gaia DR4, ``physical_flags`` is a per-parameter boolean array string such as
    ``"(false, false)"`` or ``"(false, false, true, ...)"`` — NOT a scalar binary
    physicality indicator. Only true scalar booleans map to ``scalar_bool``.
    """
    if val is None or (isinstance(val, float) and math.isnan(val)):
        return {"is_tuple": False, "n_flags": 0, "any_flag_true": False, "scalar_bool": None}
    if isinstance(val, (bool, np.bool_)):
        b = bool(val)
        return {"is_tuple": False, "n_flags": 1, "any_flag_true": b, "scalar_bool": b}
    if isinstance(val, (list, tuple)):
        bools = [is_true_flag(x) for x in val]
        return {"is_tuple": True, "n_flags": len(bools), "any_flag_true": any(bools), "scalar_bool": None}
    s = str(val).strip()
    if not s or s.lower() in ("nan", "none"):
        return {"is_tuple": False, "n_flags": 0, "any_flag_true": False, "scalar_bool": None}
    if (s.startswith("(") and s.endswith(")")) or (s.startswith("[") and s.endswith("]")) or ("," in s):
        inner = s.strip("()[] ")
        toks = [t.strip().lower() for t in inner.split(",") if t.strip()]
        bools = [t in ("true", "t", "1", "yes") for t in toks]
        return {"is_tuple": True, "n_flags": len(bools), "any_flag_true": any(bools), "scalar_bool": None}
    sl = s.lower()
    if sl in ("true", "t", "1", "yes"):
        return {"is_tuple": False, "n_flags": 1, "any_flag_true": True, "scalar_bool": True}
    if sl in ("false", "f", "0", "no"):
        return {"is_tuple": False, "n_flags": 1, "any_flag_true": False, "scalar_bool": False}
    return {"is_tuple": False, "n_flags": 0, "any_flag_true": False, "scalar_bool": None}


def evaluate_vim_neighbor_and_halo(
    *,
    target_sid: str,
    target_ra_dr3: float,
    target_dec_dr3: float,
    target_g: float,
    target_plx: float,
    target_plx_err: float,
    target_pmra: float,
    target_pmra_err: float,
    target_pmdec: float,
    target_pmdec_err: float,
    vim_pa_deg: float,
    neighbors: list[dict[str, Any]],
    in_nss_resolved_pair: bool = False,
    nss_rp_physical_flag: Any = None,
    nss_rp_kinematic_status: str = "",
    nss_rp_sep_arcsec: float = float("nan"),
    nss_rp_pa_deg: float = float("nan"),
) -> dict[str, Any]:
    """Evaluate <=30\" Gaia DR3 halos, close optical blends, and VIM PA alignment."""
    sid0 = str(target_sid).strip()
    ra0 = to_finite_float(target_ra_dr3)
    dec0 = to_finite_float(target_dec_dr3)
    g0 = to_finite_float(target_g)
    plx0 = to_finite_float(target_plx)
    eplx0 = to_finite_float(target_plx_err)
    pmra0 = to_finite_float(target_pmra)
    epmra0 = to_finite_float(target_pmra_err)
    pmdec0 = to_finite_float(target_pmdec)
    epmdec0 = to_finite_float(target_pmdec_err)
    vpa = to_finite_float(vim_pa_deg)

    # Filter out self-matches and keep valid neighbors <= 30".
    valid_nbs: list[dict[str, Any]] = []
    for nb in neighbors:
        nb_sid = str(nb.get("source_id", "")).strip()
        if not nb_sid:
            continue
        nb_ra = to_finite_float(nb.get("ra"))
        nb_dec = to_finite_float(nb.get("dec"))
        nb_g = to_finite_float(nb.get("phot_g_mean_mag"))
        sep = to_finite_float(nb.get("sep_arcsec"))
        if not math.isfinite(sep) and all(math.isfinite(v) for v in (ra0, dec0, nb_ra, nb_dec)):
            sep = float(angular_sep_arcsec(ra0, dec0, nb_ra, nb_dec))
        if not (math.isfinite(sep) and sep <= 30.0):
            continue
        if is_self_match_neighbor(sid0, g0, nb_sid, nb_g, sep):
            continue
        entry = dict(nb)
        entry["source_id"] = nb_sid
        entry["sep_arcsec"] = float(sep)
        entry["phot_g_mean_mag"] = nb_g
        entry["pa_deg"] = compute_position_angle_deg(ra0, dec0, nb_ra, nb_dec)
        entry["vim_pa_diff_deg"] = pa_diff_mod180_deg(vpa, entry["pa_deg"])
        comov, disagree = _pair_is_comoving_physical(
            plx0=plx0, eplx0=eplx0, pmra0=pmra0, epmra0=epmra0, pmdec0=pmdec0, epmdec0=epmdec0,
            plx_n=to_finite_float(nb.get("parallax")), eplx_n=to_finite_float(nb.get("parallax_error")),
            pmra_n=to_finite_float(nb.get("pmra")), epmra_n=to_finite_float(nb.get("pmra_error")),
            pmdec_n=to_finite_float(nb.get("pmdec")), epmdec_n=to_finite_float(nb.get("pmdec_error")),
        )
        entry["is_comoving_physical"] = comov
        entry["kinematics_disagree"] = disagree
        valid_nbs.append(entry)

    # Check standard halo classification from gaia_vetting.
    halo_reason = "CLEAN_ISOLATED"
    brightest_halo_sid = ""
    brightest_halo_sep = float("nan")
    brightest_halo_g = float("nan")
    halo_nbs = []
    if valid_nbs and math.isfinite(g0):
        best_halo_rank = 1e9
        for nb in valid_nbs:
            hr = classify_bright_halo_contamination(g0, nb["sep_arcsec"], nb["phot_g_mean_mag"])
            if hr not in ("CLEAN_ISOLATED", "CLEAN", "UNKNOWN_NEIGHBOR_DATA"):
                halo_nbs.append((hr, nb))
                # Pick brightest (smallest G) halo culprit.
                g_key = nb["phot_g_mean_mag"] if math.isfinite(nb["phot_g_mean_mag"]) else 99.0
                if g_key < best_halo_rank:
                    best_halo_rank = g_key
                    halo_reason = hr
                    brightest_halo_sid = nb["source_id"]
                    brightest_halo_sep = nb["sep_arcsec"]
                    brightest_halo_g = nb["phot_g_mean_mag"]

    halo_is_physical_wide = bool(
        len(halo_nbs) > 0 and all(nb["is_comoving_physical"] for _, nb in halo_nbs)
    )

    # Close neighbors <= 3.0" analysis.
    close_3 = [nb for nb in valid_nbs if nb["sep_arcsec"] <= 3.0]
    close_3.sort(key=lambda x: x["sep_arcsec"])
    nearest = close_3[0] if close_3 else (min(valid_nbs, key=lambda x: x["sep_arcsec"]) if valid_nbs else None)

    close_unbound_blend = False
    close_pa_aligned_blend = False
    close_ambiguous_blend = False
    resolved_physical_pair = False
    closest_blend_pa_diff = float("nan")
    closest_blend_sep = float("nan")
    closest_blend_g = float("nan")
    closest_blend_sid = ""
    ambiguous_blend_sid = ""
    ambiguous_blend_sep = float("nan")
    ambiguous_blend_g = float("nan")
    ambiguous_blend_pa_diff = float("nan")
    ambiguous_blend_kin_state = ""

    rp_parsed = parse_nss_rp_physical_flags(nss_rp_physical_flag)
    rp_phys_bool: bool | None = rp_parsed["scalar_bool"]
    rp_kin_u = str(nss_rp_kinematic_status or "").strip().upper()

    rp_sep = to_finite_float(nss_rp_sep_arcsec)
    if math.isfinite(rp_sep) and rp_sep > 20.0:
        rp_sep = rp_sep / 1000.0
    rp_is_bound_here = (rp_kin_u in ("BOUND_FIXED", "BOUND_LINEAR")) or (rp_phys_bool is True)
    if in_nss_resolved_pair and rp_is_bound_here and ((not math.isfinite(rp_sep)) or rp_sep <= 2.5):
        resolved_physical_pair = True

    for nb in close_3:
        sep = nb["sep_arcsec"]
        g_nb = nb["phot_g_mean_mag"]
        dg = (g_nb - g0) if (math.isfinite(g_nb) and math.isfinite(g0)) else float("nan")
        pad = nb["vim_pa_diff_deg"]
        if nb["is_comoving_physical"] and sep <= 2.5 and math.isfinite(pad) and pad <= 30.0:
            resolved_physical_pair = True

        # Unbound close optical blend test: require EXPLICIT kinematic disagreement
        # (parallax > 3sigma or proper motion > max(5sigma, 4 mas/yr)) for hard B5 refutation;
        # close <=2.5" neighbors with indeterminate or incomplete DR3 astrometry route cleanly
        # to close_ambiguous_blend_flag (B4) with full culprit provenance recorded.
        if math.isfinite(dg) and (not nb["is_comoving_physical"]):
            cond_disagree = (sep <= 2.5 and dg <= 4.0 and nb["kinematics_disagree"])
            cond_uncertain_tight = (sep <= 2.0 and dg <= 3.0 and (not nb["kinematics_disagree"]))
            cond_uncertain_wide = (sep <= 2.5 and dg <= 4.0 and (not nb["kinematics_disagree"]) and ((math.isfinite(pad) and pad <= 25.0) or dg <= 2.5))
            if cond_disagree:
                if not close_unbound_blend:
                    close_unbound_blend = True
                    closest_blend_sep = sep
                    closest_blend_g = g_nb
                    closest_blend_sid = nb["source_id"]
                    closest_blend_pa_diff = pad
                if math.isfinite(pad) and pad <= 25.0:
                    close_pa_aligned_blend = True
                    closest_blend_sep = sep
                    closest_blend_g = g_nb
                    closest_blend_sid = nb["source_id"]
                    closest_blend_pa_diff = pad
            elif cond_uncertain_tight or cond_uncertain_wide:
                has_nb_astrom = all(
                    math.isfinite(to_finite_float(nb.get(k)))
                    for k in ("parallax", "parallax_error", "pmra", "pmdec")
                )
                kin_lbl = "INDETERMINATE" if has_nb_astrom else "INCOMPLETE"
                if not close_ambiguous_blend:
                    close_ambiguous_blend = True
                    ambiguous_blend_sid = nb["source_id"]
                    ambiguous_blend_sep = sep
                    ambiguous_blend_g = g_nb
                    ambiguous_blend_pa_diff = pad
                    ambiguous_blend_kin_state = kin_lbl

    vim_rp_pa_diff = pa_diff_mod180_deg(vpa, to_finite_float(nss_rp_pa_deg)) if in_nss_resolved_pair else float("nan")

    return {
        "n_dr3_neighbors_30arcsec": len(valid_nbs),
        "n_dr3_neighbors_3arcsec": len(close_3),
        "nearest_nb_sid": nearest["source_id"] if nearest else "",
        "nearest_nb_sep_arcsec": float(nearest["sep_arcsec"]) if nearest else float("nan"),
        "nearest_nb_g": float(nearest["phot_g_mean_mag"]) if nearest else float("nan"),
        "nearest_nb_pa_deg": float(nearest["pa_deg"]) if nearest else float("nan"),
        "nearest_nb_vim_pa_diff_deg": float(nearest["vim_pa_diff_deg"]) if nearest else float("nan"),
        "nearest_nb_comoving_physical": bool(nearest["is_comoving_physical"]) if nearest else False,
        "halo_reason": halo_reason,
        "halo_is_physical_wide_companion": halo_is_physical_wide,
        "brightest_halo_sid": brightest_halo_sid,
        "brightest_halo_sep_arcsec": brightest_halo_sep,
        "brightest_halo_g": brightest_halo_g,
        "close_unbound_blend_flag": close_unbound_blend,
        "close_pa_aligned_blend_flag": close_pa_aligned_blend,
        "close_ambiguous_blend_flag": bool(close_ambiguous_blend and (not close_unbound_blend)),
        "closest_blend_sid": closest_blend_sid,
        "closest_blend_sep_arcsec": closest_blend_sep,
        "closest_blend_g": closest_blend_g,
        "closest_blend_vim_pa_diff_deg": closest_blend_pa_diff,
        "ambiguous_blend_sid": ambiguous_blend_sid,
        "ambiguous_blend_sep_arcsec": ambiguous_blend_sep,
        "ambiguous_blend_g": ambiguous_blend_g,
        "ambiguous_blend_vim_pa_diff_deg": ambiguous_blend_pa_diff,
        "ambiguous_blend_kin_state": ambiguous_blend_kin_state,
        "resolved_physical_vim_pair_flag": resolved_physical_pair,
        "vim_rp_pa_diff_deg": vim_rp_pa_diff,
        "nss_rp_physical_bool": "" if rp_phys_bool is None else rp_phys_bool,
        "nss_rp_any_param_flag": bool(rp_parsed["any_flag_true"]),
    }


def evaluate_spurious_scanangle_vim(
    *,
    astro_scanangle_sig35: float = float("nan"),
    astro_scanangle_red_chi2: float = float("nan"),
    phot_g_scanangle_sig24: float = float("nan"),
    phot_g_scanangle_red_chi2: float = float("nan"),
    phot_g_corr_ipd: float = float("nan"),
) -> dict[str, Any]:
    """Flag scan-angle correlated photometric/astrometric artefacts in VIM solutions.

    Applies the Holl et al. (2023) / Trap #22 reduced-chi2 guard (``red_chi2 <= 25``)
    so genuine high-amplitude variables (Miras, YSOs, T Tauri stars) with large
    ``phot_g_scanangle_red_chi2`` (~700-74,000) are never falsely refuted as scan-angle
    artefacts, while true low-chi2 astrometric scan-angle harmonics (``sig35 >= 8``
    and ``astro_red_chi2 <= 25``) are cleanly caught.
    """
    asig = to_finite_float(astro_scanangle_sig35)
    archi2 = to_finite_float(astro_scanangle_red_chi2)
    psig = to_finite_float(phot_g_scanangle_sig24)
    prchi2 = to_finite_float(phot_g_scanangle_red_chi2)
    pcorr = to_finite_float(phot_g_corr_ipd)

    phot_rchi2_ok = (not math.isfinite(prchi2)) or (prchi2 <= 25.0)
    astro_rchi2_ok = (not math.isfinite(archi2)) or (archi2 <= 25.0)

    phot_flag = bool(
        phot_rchi2_ok and (
            (math.isfinite(psig) and psig >= 10.0)
            or (math.isfinite(psig) and psig >= 6.0 and math.isfinite(pcorr) and abs(pcorr) >= 0.45)
        )
    )
    astro_flag = bool(
        astro_rchi2_ok and math.isfinite(asig) and asig >= 8.0
    )
    return {
        "spurious_phot_scanangle_flag": phot_flag,
        "spurious_astro_scanangle_flag": astro_flag,
        "spurious_vim_flag": bool(phot_flag or astro_flag),
    }


def evaluate_nss_masses_glare_overlap(
    *,
    in_nss_masses: bool,
    combination_method: str = "",
    m1: float = float("nan"),
    m1_lower: float = float("nan"),
    m2_lower: float = float("nan"),
    fluxratio: float = float("nan"),
    fluxratio_lower: float = float("nan"),
    mg0_mag: float = float("nan"),
    bp_rp0_mag: float = float("nan"),
    radius_flame: float = float("nan"),
    teff_est_k: float = float("nan"),
) -> dict[str, Any]:
    """Check ``nss_masses`` dark-remnant threshold & unified per-band Planck ``F2/F1`` glare."""
    m2l = to_finite_float(m2_lower)
    m1l = to_finite_float(m1_lower)
    fr = to_finite_float(fluxratio)
    fr_lo = to_finite_float(fluxratio_lower)
    mg0 = to_finite_float(mg0_mag)
    bprp0 = to_finite_float(bp_rp0_mag)
    r_fl = to_finite_float(radius_flame)
    teff1 = to_finite_float(teff_est_k)

    is_dark_cand = bool(in_nss_masses and math.isfinite(m2l) and m2l >= 1.2)
    if not math.isfinite(teff1) and math.isfinite(bprp0):
        teff1 = estimate_teff_from_bprp0(bprp0)
    r1 = r_fl if (math.isfinite(r_fl) and r_fl > 0.0) else float("nan")
    if not math.isfinite(r1) and math.isfinite(mg0) and math.isfinite(teff1) and teff1 > 0.0:
        bc_g = estimate_bc_g_from_teff(teff1)
        l_bol = 10.0 ** (-0.4 * (mg0 + bc_g - 4.74))
        r1 = float(math.sqrt(max(l_bol, 1e-10)) * ((5772.0 / teff1) ** 2))

    f_s_585 = f_s_860 = eff_s = float("nan")
    glare_fail = False
    if is_dark_cand and math.isfinite(m2l) and m2l > 0.0:
        _, t_s, r_s = ms_star_params(m2l)
        if math.isfinite(r1) and r1 > 0.0 and math.isfinite(teff1) and teff1 > 0.0:
            rf = (r_s / r1) ** 2
            f_s_585 = float(rf * planck_brightness_ratio(t_s, teff1, 585.0))
            f_s_860 = float(rf * planck_brightness_ratio(t_s, teff1, 860.0))
        if math.isfinite(m1l) and m1l > 0.1:
            _, t_m1, r_m1 = ms_star_params(m1l)
            z585 = float(((r_s / r_m1) ** 2) * planck_brightness_ratio(t_s, t_m1, 585.0))
            z860 = float(((r_s / r_m1) ** 2) * planck_brightness_ratio(t_s, t_m1, 860.0))
            f_s_585 = min(f_s_585, z585) if math.isfinite(f_s_585) else z585
            f_s_860 = min(f_s_860, z860) if math.isfinite(f_s_860) else z860
        cm = str(combination_method or "").strip().upper()
        if cm == "SB1_M1":
            eff_s = f_s_860
        else:
            vs = [v for v in (f_s_585, f_s_860) if math.isfinite(v)]
            eff_s = max(vs) if vs else float("nan")
        # Require F2/F1 >= 1.0 to rule out a luminous MS star (consistent with c021/c023).
        if math.isfinite(eff_s) and eff_s < 1.0:
            glare_fail = True
        if math.isfinite(fr) and math.isfinite(fr_lo) and fr_lo > 0.15 and (fr / max(abs(fr - fr_lo), 1e-4)) >= 3.0:
            glare_fail = True

    return {
        "nss_masses_dark_cand": is_dark_cand,
        "nss_masses_f2f1_eff": eff_s,
        "nss_masses_glare_veto": glare_fail,
    }


def load_ztf_curve_any(path: Path) -> pd.DataFrame | None:
    """Load an unclipped ZTF light curve from ``.csv`` or SNAD ``.json`` preserving ``oid``."""
    if not path.exists() or path.stat().st_size < 20:
        return None
    suf = path.suffix.lower()
    if suf == ".csv":
        try:
            df = pd.read_csv(path, keep_default_na=False, na_values=SAFE_NA_VALUES, low_memory=False)
            return df if len(df) > 0 else None
        except Exception:
            return None
    if suf == ".json":
        try:
            obj = json.loads(path.read_text(encoding="utf-8"))
        except Exception:
            return None
        rows: list[dict[str, Any]] = []
        items = obj.items() if isinstance(obj, dict) else ((idx, e) for idx, e in enumerate(obj)) if isinstance(obj, list) else ()
        for dict_key, entry in items:
            if not isinstance(entry, dict):
                continue
            meta = entry.get("meta") if isinstance(entry.get("meta"), dict) else {}
            oid = entry.get("oid", meta.get("oid", dict_key))
            fc = str(meta.get("filter", entry.get("filtercode", entry.get("filter", "")))).strip()
            if fc in ("g", "zg"):
                fc = "zg"
            elif fc in ("r", "zr"):
                fc = "zr"
            coord = meta.get("coord") if isinstance(meta.get("coord"), dict) else {}
            ra_e = coord.get("ra", meta.get("ra", entry.get("ra", float("nan"))))
            dec_e = coord.get("dec", meta.get("dec", entry.get("dec", float("nan"))))
            lc = entry.get("lc")
            if isinstance(lc, list):
                for pt in lc:
                    if not isinstance(pt, dict):
                        continue
                    # SNAD /circle/full/json already filters to catflags == 0 and provides
                    # clrcoeff (float), NOT catflags. Never map clrcoeff into catflags!
                    cf_val = pt["catflags"] if ("catflags" in pt and pt["catflags"] is not None) else 0
                    rows.append({
                        "oid": oid,
                        "filtercode": fc,
                        "mjd": pt.get("mjd", pt.get("hmjd")),
                        "mag": pt.get("mag"),
                        "magerr": pt.get("magerr"),
                        "catflags": cf_val,
                        "ra": pt.get("ra", ra_e),
                        "dec": pt.get("dec", dec_e),
                    })
        if not rows:
            return None
        return pd.DataFrame(rows)
    return None


def _fast_alias_mask_sorted(freq: np.ndarray, *, tol: float = 0.025) -> np.ndarray:
    """Bit-for-bit equivalent of ``is_lunar_or_diurnal_alias(freq)`` in O(log N) via ``searchsorted``."""
    f = np.asarray(freq, dtype=np.float64)
    bad = np.zeros(len(f), dtype=bool)
    if len(f) == 0:
        return bad
    f_syn = 1.0 / SYNODIC_MONTH_D
    mults = (
        1.0 / 6.0, 0.2, 0.25, 1.0 / 3.0, 0.5, 2.0 / 3.0, 1.0,
        4.0 / 3.0, 1.5, 5.0 / 3.0, 2.0, 2.5, 3.0, 10.0 / 3.0,
        4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0,
    )
    intervals: list[tuple[float, float]] = []
    for k in mults:
        hw = min(tol, 0.008) if k >= 4.0 else (min(tol, 0.015) if k < 1.0 else tol)
        intervals.append((k - hw, k + hw))
        ks = k * SIDEREAL_FREQ_INV_DAY
        intervals.append((ks - hw, ks + hw))
    for k in range(1, 11):
        for m in (1, 2):
            for base in (float(k), k * SIDEREAL_FREQ_INV_DAY):
                intervals.append((base - m * f_syn - 0.008, base - m * f_syn + 0.008))
                intervals.append((base + m * f_syn - 0.008, base + m * f_syn + 0.008))
    for m in (3, 4):
        intervals.append((1.0 - m * f_syn - 0.008, 1.0 - m * f_syn + 0.008))
        intervals.append((SIDEREAL_FREQ_INV_DAY - m * f_syn - 0.008, SIDEREAL_FREQ_INV_DAY - m * f_syn + 0.008))
    for lo, hi in intervals:
        i0 = int(np.searchsorted(f, lo, side="left"))
        i1 = int(np.searchsorted(f, hi, side="right"))
        if i1 > i0:
            bad[i0:i1] = True
    return bad


def _fit_sin_amp(t: np.ndarray, y: np.ndarray, dy: np.ndarray, period_d: float) -> float:
    """Weighted peak-to-peak sinusoid amplitude at ``period_d``."""
    if len(t) < 10 or not (math.isfinite(period_d) and period_d > 0.0):
        return float("nan")
    w = 1.0 / np.maximum(dy, 1e-4) ** 2
    sw = np.sqrt(w)
    ph = 2.0 * np.pi * (t / period_d)
    des = np.column_stack([np.ones_like(ph), np.cos(ph), np.sin(ph)])
    try:
        beta, *_ = np.linalg.lstsq(des * sw[:, None], y * sw, rcond=None)
    except np.linalg.LinAlgError:
        return float("nan")
    return float(2.0 * math.hypot(beta[1], beta[2]))


def classify_ztf_gaia_period_relation(p_ztf: float, gaia_periods: list[float], tol: float = 0.02) -> str:
    """Classify ZTF period agreement with Gaia DR4 periods (preferring DIRECT_1X over harmonics)."""
    valid_g = [float(p) for p in gaia_periods if math.isfinite(to_finite_float(p)) and float(p) > 0.0]
    if (not valid_g) or (not (math.isfinite(to_finite_float(p_ztf)) and float(p_ztf) > 0.0)):
        return "NO_GAIA_PERIOD"
    pz = float(p_ztf)
    for mult, lbl in ((1.0, "DIRECT_1X"), (0.5, "HALF_0P5X"), (2.0, "DOUBLE_2X")):
        for pg in valid_g:
            if abs(pz / (pg * mult) - 1.0) <= tol:
                return lbl
    return "NO_MATCH"


def _period_matches_gaia(p_ztf: float, gaia_periods: list[float], tol: float = 0.02) -> bool:
    return classify_ztf_gaia_period_relation(p_ztf, gaia_periods, tol=tol) in ("DIRECT_1X", "HALF_0P5X", "DOUBLE_2X")


def _phase_folded_dip_snr(t: np.ndarray, y_rel: np.ndarray, dy: np.ndarray, period_d: float) -> float:
    """Measure eclipse dip SNR (positive mag dimming above baseline) at ``period_d``."""
    if len(t) < 25 or not (math.isfinite(period_d) and period_d > 0.0):
        return float("nan")
    ph = (t / period_d) % 1.0
    bins = np.linspace(0.0, 1.0, 21)
    meds = []
    mads = []
    for i in range(20):
        m = (ph >= bins[i]) & (ph < bins[i + 1])
        if int(np.sum(m)) >= 2:
            meds.append(float(np.median(y_rel[m])))
            mads.append(float(np.median(np.abs(y_rel[m] - np.median(y_rel[m])))))
    if len(meds) < 6:
        return float("nan")
    base = float(np.percentile(meds, 30))
    peak_dip = float(np.max(meds) - base)
    noise = max(float(np.median(dy)), 1.4826 * float(np.median(mads)), 1e-4)
    return float(peak_dip / noise)


def analyze_ztf_vim_lightcurve(
    df_lc: pd.DataFrame,
    *,
    ra_deg: float,
    dec_deg: float,
    gaia_periods_d: list[float] | None = None,
    min_points_total: int = 30,
) -> dict[str, Any]:
    """Analyze unclipped dual-band ZTF light curve for variability, Gaia period match & chromaticity."""
    empty: dict[str, Any] = {
        "ztf_analyzed": False,
        "ztf_n_total": 0,
        "ztf_n_g": 0,
        "ztf_n_r": 0,
        "ztf_std_g": float("nan"),
        "ztf_std_r": float("nan"),
        "ztf_iqr_g": float("nan"),
        "ztf_iqr_r": float("nan"),
        "ztf_p95_p05_g": float("nan"),
        "ztf_p95_p05_r": float("nan"),
        "ztf_best_band": "",
        "ztf_best_period_d": float("nan"),
        "ztf_best_fap": float("nan"),
        "ztf_best_amp_mag": float("nan"),
        "ztf_is_alias": False,
        "ztf_period_matches_gaia": False,
        "ztf_period_match_relation": "NO_GAIA_PERIOD",
        "ztf_amp_g_over_r": float("nan"),
        "ztf_chromatic_class": "NO_DUAL_BAND",
        "ztf_var_confirmed": False,
        "ztf_flat_refutation": False,
        "ztf_n_outlier_nights": 0,
        "ztf_gaia_dip_snr": float("nan"),
    }
    if df_lc is None or len(df_lc) == 0:
        return empty

    df = df_lc.copy()
    for c in ("mjd", "mag", "magerr", "catflags"):
        if c in df.columns:
            df[c] = pd.to_numeric(df[c], errors="coerce")
        else:
            df[c] = 0.0 if c == "catflags" else np.nan
    df = df[
        np.isfinite(df["mjd"]) & np.isfinite(df["mag"]) & np.isfinite(df["magerr"])
        & (df["magerr"] > 0.0) & (df["magerr"] < 1.0) & (df["catflags"].fillna(0) == 0)
    ].copy()
    if len(df) < min_points_total:
        empty["ztf_n_total"] = int(len(df))
        return empty

    if "filtercode" not in df.columns:
        df["filtercode"] = "zr"
    df["filtercode"] = df["filtercode"].astype(str).str.strip().replace({"g": "zg", "r": "zr"})
    df["bjd_tdb"] = hmjd_utc_to_bjd_tdb(df["mjd"].to_numpy(dtype=np.float64), ra_deg, dec_deg)

    g_per_clean = [float(p) for p in (gaia_periods_d or []) if math.isfinite(to_finite_float(p)) and float(p) > 0.0]

    band_data: dict[str, dict[str, Any]] = {}
    for bcode, bkey in (("zg", "g"), ("zr", "r")):
        sub = df[df["filtercode"] == bcode].copy()
        if len(sub) < 10:
            continue
        sub_al, _ = align_ztf_per_oid(sub)
        t = sub_al["bjd_tdb"].to_numpy(dtype=np.float64)
        # align_ztf_per_oid() returns per-OID zero-centered column "y_rel" (Trap #3).
        if "y_rel" in sub_al.columns:
            y_rel_raw = sub_al["y_rel"].to_numpy(dtype=np.float64)
        elif "mag_aligned" in sub_al.columns:
            y_tmp = sub_al["mag_aligned"].to_numpy(dtype=np.float64)
            y_rel_raw = y_tmp - float(np.nanmedian(y_tmp))
        else:
            y_tmp = sub_al["mag"].to_numpy(dtype=np.float64)
            y_rel_raw = y_tmp - float(np.nanmedian(y_tmp))
        dy_raw = sub_al["magerr"].to_numpy(dtype=np.float64)
        ok = np.isfinite(t) & np.isfinite(y_rel_raw) & np.isfinite(dy_raw)
        t, y_rel_raw, dy_raw = t[ok], y_rel_raw[ok], dy_raw[ok]
        if len(t) < 10:
            continue
        med = float(np.median(y_rel_raw))
        y_rel = y_rel_raw - med
        # Apply Trap #1 bright-side error flooring on zero-centered y_rel (< 0 = bright side).
        dy = bright_side_floored_errors(y_rel, dy_raw)
        sd = float(np.std(y_rel))
        iqr = float(np.percentile(y_rel, 75) - np.percentile(y_rel, 25))
        p95_05 = float(np.percentile(y_rel, 95) - np.percentile(y_rel, 5))
        mad = float(1.4826 * np.median(np.abs(y_rel)))
        # Outlier nights (> 4*mad and > 0.04 mag).
        thr = max(4.0 * mad, 0.04)
        out_t = t[np.abs(y_rel) > thr]
        n_out_nights = int(len(np.unique(np.floor(out_t - 0.5)))) if len(out_t) > 0 else 0

        # Lomb-Scargle over 0.03–500 d (covers HADS/SX Phe down to 43 min up to Miras).
        # Preserve raw peaks already independently confirmed by space-based Gaia DR4
        # (Gaia at L2 has zero diurnal/lunar aliases, e.g., real W UMa binaries at P ~ 0.333 or 0.50 d);
        # otherwise mask diurnal/lunar alias combs (Traps #4, #12, #14, #15) before peak selection.
        best_p = best_fap = best_amp = float("nan")
        try:
            ls = LombScargle(t, y_rel, dy)
            freq, pwr = ls.autopower(
                minimum_frequency=1.0 / 500.0,
                maximum_frequency=1.0 / 0.03,
                samples_per_peak=5,
                nyquist_factor=1,
            )
            if len(pwr) > 0:
                raw_idx = int(np.nanargmax(pwr))
                p_raw = float(1.0 / freq[raw_idx])
                raw_fap = float(ls.false_alarm_probability(float(pwr[raw_idx]), method="baluev"))
                raw_is_alias = bool(is_lunar_or_diurnal_alias(np.array([freq[raw_idx]], dtype=np.float64))[0])
                if (not raw_is_alias) or (_period_matches_gaia(p_raw, g_per_clean) and math.isfinite(raw_fap) and raw_fap <= 1e-4):
                    idx = raw_idx
                else:
                    alias_mask = _fast_alias_mask_sorted(freq)
                    clean_mask = (~alias_mask) & np.isfinite(pwr)
                    if np.any(clean_mask):
                        clean_idx = int(np.nanargmax(np.where(clean_mask, pwr, -np.inf)))
                        clean_fap = float(ls.false_alarm_probability(float(pwr[clean_idx]), method="baluev"))
                        idx = clean_idx if (math.isfinite(clean_fap) and clean_fap <= 1e-3) else raw_idx
                    else:
                        idx = raw_idx
                best_p = float(1.0 / freq[idx])
                best_fap = float(ls.false_alarm_probability(float(pwr[idx]), method="baluev"))
                best_amp = _fit_sin_amp(t, y_rel, dy, best_p)
        except Exception:
            pass

        dip_snr = float("nan")
        for pg in g_per_clean[:2]:
            ds = _phase_folded_dip_snr(t, y_rel, dy, pg)
            if math.isfinite(ds) and (not math.isfinite(dip_snr) or ds > dip_snr):
                dip_snr = ds

        band_data[bkey] = {
            "n": len(t),
            "t": t,
            "y_rel": y_rel,
            "dy": dy,
            "std": sd,
            "iqr": iqr,
            "p95_p05": p95_05,
            "n_out_nights": n_out_nights,
            "best_p": best_p,
            "best_fap": best_fap,
            "best_amp": best_amp,
            "dip_snr": dip_snr,
        }

    n_g = int(band_data["g"]["n"]) if "g" in band_data else 0
    n_r = int(band_data["r"]["n"]) if "r" in band_data else 0
    n_tot = n_g + n_r
    if n_tot < min_points_total:
        empty["ztf_n_total"] = n_tot
        empty["ztf_n_g"] = n_g
        empty["ztf_n_r"] = n_r
        return empty

    # Choose band with smallest FAP (fallback: largest p95_p05).
    best_key = max(
        band_data.keys(),
        key=lambda k: (-math.log10(max(band_data[k]["best_fap"], 1e-300)) if math.isfinite(band_data[k]["best_fap"]) else -1.0, band_data[k]["p95_p05"]),
    )
    bd = band_data[best_key]
    best_p = float(bd["best_p"])
    best_fap = float(bd["best_fap"])
    best_amp = float(bd["best_amp"])
    n_out_max = max(v["n_out_nights"] for v in band_data.values())
    dip_vals = [v["dip_snr"] for v in band_data.values() if math.isfinite(v["dip_snr"])]
    best_dip_snr = max(dip_vals) if dip_vals else float("nan")

    p_match_rel = classify_ztf_gaia_period_relation(best_p, g_per_clean)
    p_match_gaia = p_match_rel in ("DIRECT_1X", "HALF_0P5X", "DOUBLE_2X")
    # Pass frequency (1 / best_p in c/d), NOT period in days!
    # A period independently confirmed by space-based Gaia DR4 is astrophysical, not a diurnal alias.
    freq_in_alias_comb = bool(
        math.isfinite(best_p) and best_p > 0.0
        and bool(is_lunar_or_diurnal_alias(np.array([1.0 / best_p], dtype=np.float64))[0])
    )
    is_alias = bool(freq_in_alias_comb and (not p_match_gaia))

    # Chromatic amplitude ratio A_g / A_r (only use sinusoid fit at non-alias periodic signals).
    amp_ratio = float("nan")
    chrom_class = "NO_DUAL_BAND"
    if "g" in band_data and "r" in band_data:
        if (not is_alias) and math.isfinite(best_fap) and best_fap <= 1e-3 and math.isfinite(best_p) and best_p > 0.0:
            ag = _fit_sin_amp(band_data["g"]["t"], band_data["g"]["y_rel"], band_data["g"]["dy"], best_p)
            ar = _fit_sin_amp(band_data["r"]["t"], band_data["r"]["y_rel"], band_data["r"]["dy"], best_p)
            if math.isfinite(ag) and math.isfinite(ar) and ar > 0.005:
                amp_ratio = float(ag / ar)
        if not math.isfinite(amp_ratio):
            pg_span = band_data["g"]["p95_p05"]
            pr_span = band_data["r"]["p95_p05"]
            if math.isfinite(pg_span) and math.isfinite(pr_span) and pr_span > 0.01:
                amp_ratio = float(pg_span / pr_span)
        if math.isfinite(amp_ratio):
            if amp_ratio > 1.30:
                chrom_class = "HOT_VAR_RED_COMPANION"
            elif amp_ratio < 0.77:
                chrom_class = "RED_VAR_HOT_COMPANION"
            else:
                chrom_class = "ACHROMATIC_OR_EQUAL_COLOR"

    # Variability confirmation vs flat-curve refutation.
    periodic_ok = any(
        math.isfinite(v["best_fap"]) and v["best_fap"] <= 1e-4 and math.isfinite(v["best_amp"]) and v["best_amp"] >= 0.025
        for v in band_data.values()
    )
    aperiodic_ok = any(
        (v["p95_p05"] >= 0.08 and v["n_out_nights"] >= 3)
        or (v["p95_p05"] >= 0.15 and v["std"] >= 0.04 and v["n"] >= 20)
        for v in band_data.values()
    )
    dip_ok = bool(math.isfinite(best_dip_snr) and best_dip_snr >= 5.0)
    var_confirmed = bool(periodic_ok or aperiodic_ok or dip_ok)

    all_p95_small = all(v["p95_p05"] < 0.04 for v in band_data.values())
    all_std_small = all(v["std"] < 0.015 for v in band_data.values())
    flat_refute = bool(n_tot >= 50 and (not var_confirmed) and all_p95_small and all_std_small)

    return {
        "ztf_analyzed": True,
        "ztf_n_total": n_tot,
        "ztf_n_g": n_g,
        "ztf_n_r": n_r,
        "ztf_std_g": float(band_data["g"]["std"]) if "g" in band_data else float("nan"),
        "ztf_std_r": float(band_data["r"]["std"]) if "r" in band_data else float("nan"),
        "ztf_iqr_g": float(band_data["g"]["iqr"]) if "g" in band_data else float("nan"),
        "ztf_iqr_r": float(band_data["r"]["iqr"]) if "r" in band_data else float("nan"),
        "ztf_p95_p05_g": float(band_data["g"]["p95_p05"]) if "g" in band_data else float("nan"),
        "ztf_p95_p05_r": float(band_data["r"]["p95_p05"]) if "r" in band_data else float("nan"),
        "ztf_best_band": best_key,
        "ztf_best_period_d": best_p,
        "ztf_best_fap": best_fap,
        "ztf_best_amp_mag": best_amp,
        "ztf_is_alias": is_alias,
        "ztf_period_matches_gaia": p_match_gaia,
        "ztf_period_match_relation": p_match_rel,
        "ztf_amp_g_over_r": amp_ratio,
        "ztf_chromatic_class": chrom_class,
        "ztf_var_confirmed": var_confirmed,
        "ztf_flat_refutation": flat_refute,
        "ztf_n_outlier_nights": n_out_max,
        "ztf_gaia_dip_snr": best_dip_snr,
    }


def classify_vsx_vim(vsx_name: str, vsx_type: str) -> tuple[str, str]:
    """Post-blind AAVSO VSX provenance & scientific class grouping (NEVER used for vetting)."""
    prov = classify_vsx_provenance(vsx_name)
    vt = str(vsx_type or "").strip().upper()
    if not vt:
        return prov, "NONE"
    if _RE_VSX_EB.search(vt):
        return prov, "EB_EA_EB_EW"
    if _RE_VSX_LPV.search(vt):
        return prov, "PULS_LPV_MIRA"
    if _RE_VSX_PULS.search(vt):
        return prov, "PULS_RRL_CEP_DSCT"
    if _RE_VSX_CV_SYST.search(vt):
        return prov, "CV_SYST_NOVA"
    if _RE_VSX_YSO_ROT.search(vt):
        return prov, "YSO_ROT_BE"
    return prov, "VAR_OTHER"


def classify_c026_vim(row: dict[str, Any]) -> dict[str, Any]:
    """Strictly blind 5-bucket classifier for Gaia DR4 ``nss_vim_fl`` (ZERO VSX leakage).

    Intentionally ignores ``vsx_name``, ``vsx_type``, ``vsx_class_group``, and ``vsx_provenance``.
    """
    veto_reasons: list[str] = []

    pvf = str(row.get("phot_variable_flag", "") or "").strip().upper()
    spurious_vim = is_true_flag(row.get("spurious_vim_flag"))
    close_unbound = is_true_flag(row.get("close_unbound_blend_flag"))
    close_pa_aligned = is_true_flag(row.get("close_pa_aligned_blend_flag"))
    halo_reason = str(row.get("halo_reason", "CLEAN_ISOLATED") or "CLEAN_ISOLATED").strip()
    halo_phys_wide = is_true_flag(row.get("halo_is_physical_wide_companion"))
    in_rp = is_true_flag(row.get("in_nss_resolved_pair"))
    rp_kin = str(row.get("nss_rp_kinematic_status", "") or "").strip().upper()
    rp_sep = to_finite_float(row.get("nss_rp_sep_arcsec"))
    if math.isfinite(rp_sep) and rp_sep > 20.0:
        rp_sep = rp_sep / 1000.0
    rp_is_bound = rp_kin in ("BOUND_FIXED", "BOUND_LINEAR")
    rp_is_unbound_close = bool(in_rp and rp_kin == "UNBOUND_OPTICAL" and ((not math.isfinite(rp_sep)) or rp_sep <= 2.5))
    # Backward compatibility if a unit test passes scalar nss_rp_physical_bool without kinematic status.
    rp_phys_raw = row.get("nss_rp_physical_bool")
    if (not rp_kin) and ((rp_phys_raw is False) or (str(rp_phys_raw).strip().lower() == "false")):
        rp_is_unbound_close = bool(in_rp)
    elif (not rp_kin) and ((rp_phys_raw is True) or (str(rp_phys_raw).strip().lower() == "true")):
        rp_is_bound = bool(in_rp)

    viml_unbound = is_true_flag(row.get("viml_unbound_flag"))
    in_qso = is_true_flag(row.get("in_qso_candidates"))
    in_agn = is_true_flag(row.get("in_vari_agn"))
    plx_snr = to_finite_float(row.get("plx_snr"))
    ztf_flat = is_true_flag(row.get("ztf_flat_refutation"))

    in_eb = is_true_flag(row.get("in_vari_eb"))
    in_lpv = is_true_flag(row.get("in_vari_lpv"))
    in_rrl = is_true_flag(row.get("in_vari_rrlyrae"))
    in_ceph = is_true_flag(row.get("in_vari_cepheid"))
    in_yso = is_true_flag(row.get("in_vari_yso"))
    nss_orb_type = str(row.get("nss_orb_solution_type", "") or "").strip()
    clf_best = str(row.get("vari_clf_best_class", "") or "").strip().upper()
    clf_prob = to_finite_float(row.get("vari_clf_best_prob"))
    espels_lbl = str(row.get("classlabel_espels", "") or "").strip().lower()
    neo_ir_lpv = is_true_flag(row.get("neowise_ir_lpv_flag"))
    bprp0_v = to_finite_float(row.get("bp_rp0_mag"))
    mg0_v = to_finite_float(row.get("mg0_mag"))
    # Dusty YSOs, Be/GCAS emission stars, and CVs (e.g., GK Per) also vary in NEOWISE W1/W2;
    # only treat NEOWISE IR variability as LPV/Symbiotic when the host sits in the red giant
    # locus ((BP-RP)_0 >= 1.8 and M_G,0 <= 2.0) and is not flagged YSO/Be/CV.
    neo_lpv_red_giant_ok = bool(
        neo_ir_lpv
        and (not in_yso)
        and (clf_best not in NON_LPV_CLF_CLASSES)
        and (espels_lbl not in ("bestar", "ttauri", "herbigae", "herbigbe"))
        and math.isfinite(bprp0_v) and bprp0_v >= 1.8
        and math.isfinite(mg0_v) and mg0_v <= 2.0
    )
    has_gaia_major_var = bool(in_eb or in_lpv or in_rrl or in_ceph)

    # Protect bound visual binaries (e.g., DK Tau A+B) ONLY when the DR3 close-blend culprit
    # actually matches the bound nss_resolved_pair partner (by exact partner DR3/DR4 ID whenever
    # both IDs are available, plus <= 0.5" separation consistency).
    cb_sep = to_finite_float(row.get("closest_blend_sep_arcsec"))
    cb_sid = str(row.get("closest_blend_sid", "") or "").strip()
    rp_partner_dr3 = str(row.get("nss_rp_partner_dr3_sid", "") or "").strip()
    rp_partner_dr4 = str(row.get("nss_rp_partner_sid", "") or "").strip()
    partner_ids = {x for x in (rp_partner_dr3, rp_partner_dr4) if x and x.lower() not in ("nan", "none")}
    id_matches_partner = (not cb_sid) or (not partner_ids) or (cb_sid in partner_ids)
    blend_is_bound_rp = bool(
        in_rp and rp_is_bound
        and math.isfinite(rp_sep) and math.isfinite(cb_sep) and abs(cb_sep - rp_sep) <= 0.5
        and id_matches_partner
    )
    if blend_is_bound_rp:
        close_unbound = False
        close_pa_aligned = False

    # 1. Hard refutations -> B5
    if pvf == "NON_VARIABLE":
        veto_reasons.append("NON_VARIABLE_HOST")
    if spurious_vim:
        veto_reasons.append("SPURIOUS_SCANANGLE_VIM")
    if close_pa_aligned:
        veto_reasons.append("CLOSE_PA_ALIGNED_OPTICAL_BLEND")
    elif close_unbound:
        veto_reasons.append("CLOSE_UNBOUND_PSF_BLEND")
    # Only veto on brightness-checked wing/halo glare (never UNKNOWN_NEIGHBOR_DATA or faint DeltaG > 4 stars).
    if halo_reason in ("GAIA_WING_BLEND_6ARC", "BRIGHT_STAR_HALO_GLARE_30ARC", "BRIGHT_HALO_10ARCSEC") and (not halo_phys_wide):
        veto_reasons.append("BRIGHT_HALO_GLARE")
    if rp_is_unbound_close:
        veto_reasons.append("UNBOUND_RESOLVED_PAIR")
    if viml_unbound:
        veto_reasons.append("VIML_HYPERBOLIC_UNBOUND_DERIVATIVE")
    # Trap #7: never let DSC quasar probability override a >=3sigma Galactic parallax!
    if (in_qso or in_agn) and ((not math.isfinite(plx_snr)) or plx_snr < 3.0):
        veto_reasons.append("AGN_QSO_INTERLOPER")
    if ztf_flat and (not has_gaia_major_var):
        veto_reasons.append("ZTF_FLAT_UNCONFIRMED_VAR")

    if veto_reasons:
        return {
            "final_bucket": BUCKET_B5_REFUTED,
            "sub_tier": "REFUTED",
            "veto_reasons": "|".join(veto_reasons),
            "observational_interpretation": "REFUTED_VIM_BLEND_HALO_SPURIOUS_OR_NONVAR",
            "b1_eb_evidence_source": "",
        }

    # 2. Resolved physical pairs (close <=2.5") or borderline astrometric/discordant quality -> B4
    b4_reasons: list[str] = []
    if is_true_flag(row.get("resolved_physical_vim_pair_flag")) or blend_is_bound_rp:
        b4_reasons.append("RESOLVED_PHYSICAL_PAIR")
    if in_rp and (not rp_is_unbound_close) and ((not math.isfinite(rp_sep)) or rp_sep <= 2.5):
        b4_reasons.append("CLOSE_RESOLVED_PAIR_PSF_WING")
    ambig_sid = str(row.get("ambiguous_blend_sid", "") or "").strip()
    ambig_is_bound_rp = bool(
        in_rp and rp_is_bound and ambig_sid and partner_ids and (ambig_sid in partner_ids)
    )
    if is_true_flag(row.get("close_ambiguous_blend_flag")) and (not blend_is_bound_rp) and (not ambig_is_bound_rp):
        b4_reasons.append("CLOSE_AMBIGUOUS_NEIGHBOR_BLEND")

    vim_snr = to_finite_float(row.get("vim_r_snr"))
    sig = to_finite_float(row.get("significance"))
    tuwe = to_finite_float(row.get("tuwe"))
    eff = to_finite_float(row.get("efficiency"))
    flags_v = to_finite_float(row.get("flags"))
    quality_bad = (
        (math.isfinite(vim_snr) and vim_snr < 5.0)
        or (math.isfinite(sig) and sig < 5.5)
        or (math.isfinite(tuwe) and tuwe > 2.0)
        or (math.isfinite(eff) and eff < 0.55)
        or (math.isfinite(flags_v) and int(round(flags_v)) == 1 and math.isfinite(tuwe) and tuwe > 1.35)
    )
    if quality_bad:
        b4_reasons.append("BORDERLINE_VIM_QUALITY")
    if ztf_flat and has_gaia_major_var:
        b4_reasons.append("ZTF_GAIA_DISCORDANT_FLAT")

    if b4_reasons:
        return {
            "final_bucket": BUCKET_B4_RESOLVED_OR_BORDERLINE,
            "sub_tier": "RESOLVED_OR_BORDERLINE",
            "veto_reasons": "|".join(b4_reasons),
            "observational_interpretation": "RESOLVED_PAIR_AMBIGUOUS_BLEND_OR_BORDERLINE_VIM",
            "b1_eb_evidence_source": "",
        }

    sol_type = str(row.get("solution_type", "") or "").strip().upper()
    dvim_snr = to_finite_float(row.get("dvim_r_snr"))
    ztf_conf = is_true_flag(row.get("ztf_var_confirmed"))
    n_rv = to_finite_float(row.get("num_selected_rv"))
    rvs_var = math.isfinite(n_rv) and n_rv >= 3.0

    # 3. Eclipsing-binary VIM hierarchical-triple candidates -> B1
    nss_is_eb = nss_orb_type in ("EclipsingBinary", "EclipsingSpectroSB1")
    clf_is_ecl = (clf_best == "ECL" and math.isfinite(clf_prob) and clf_prob >= 0.70)
    if in_eb or nss_is_eb or clf_is_ecl:
        if in_eb and nss_is_eb:
            eb_src = "VARI_EB_AND_NSS_EB"
        elif in_eb:
            eb_src = "VARI_EB_TABLE"
        elif nss_is_eb:
            eb_src = "NSS_EB_ORBIT"
        else:
            eb_src = "CLASSIFIER_ECL_ONLY"
        if sol_type == "VIML" and math.isfinite(dvim_snr) and dvim_snr >= 5.0:
            sub = TIER_B1_VIML_ORBITAL
        elif ztf_conf or rvs_var:
            sub = TIER_B1_VIMF_ZTF_OR_RVS
        else:
            sub = TIER_B1_VIMF_GAIA_ONLY
        return {
            "final_bucket": BUCKET_B1_TRIPLE_EB,
            "sub_tier": sub,
            "veto_reasons": "",
            "observational_interpretation": "EB_WITH_VIM_PHOTOCENTRE_SHIFT_TRIPLE_CANDIDATE",
            "b1_eb_evidence_source": eb_src,
        }

    # 4. Clean pulsator or LPV binary VIM candidate -> B2
    if in_lpv or in_rrl or in_ceph or (clf_best in PULS_LPV_CLF_CLASSES) or neo_lpv_red_giant_ok:
        if in_lpv or neo_lpv_red_giant_ok or clf_best in ("LPV", "M", "SYST"):
            sub = TIER_B2_LPV_SYMBIOTIC
        elif in_ceph or clf_best in ("CEP", "DCEP", "T2CEP", "ACEP"):
            sub = TIER_B2_CEPHEID_BINARY
        elif in_rrl or clf_best in ("RR", "RRAB", "RRC", "RRD", "ARRD"):
            sub = TIER_B2_RRLYRAE_BINARY
        else:
            sub = TIER_B2_DSCT_OTHER_PULS
        return {
            "final_bucket": BUCKET_B2_PULS_LPV,
            "sub_tier": sub,
            "veto_reasons": "",
            "observational_interpretation": "PULSATOR_OR_LPV_WITH_VIM_COMPANION_CANDIDATE",
            "b1_eb_evidence_source": "",
        }

    # 5. Clean other / YSO / compact / active variable VIM candidate -> B3
    return {
        "final_bucket": BUCKET_B3_OTHER_YSO,
        "sub_tier": "CLEAN_OTHER_YSO",
        "veto_reasons": "",
        "observational_interpretation": "OTHER_OR_YSO_VARIABLE_WITH_VIM_CANDIDATE",
        "b1_eb_evidence_source": "",
    }


__all__ = [
    "ALL_BUCKETS",
    "BUCKET_B1_TRIPLE_EB",
    "BUCKET_B2_PULS_LPV",
    "BUCKET_B3_OTHER_YSO",
    "BUCKET_B4_RESOLVED_OR_BORDERLINE",
    "BUCKET_B5_REFUTED",
    "DYN_PRIORITY",
    "E_BPRP_OVER_AG",
    "GAIA_DR3_EPOCH_YEAR",
    "GAIA_DR4_EPOCH_YEAR",
    "J2000_EPOCH_YEAR",
    "PULS_LPV_CLF_CLASSES",
    "SAFE_NA_VALUES",
    "TIER_B1_VIMF_GAIA_ONLY",
    "TIER_B1_VIMF_ZTF_OR_RVS",
    "TIER_B1_VIML_ORBITAL",
    "TIER_B2_CEPHEID_BINARY",
    "TIER_B2_DSCT_OTHER_PULS",
    "TIER_B2_LPV_SYMBIOTIC",
    "TIER_B2_RRLYRAE_BINARY",
    "WISE_W1_SAT_GUARD_MAG",
    "analyze_ztf_vim_lightcurve",
    "angular_sep_arcsec",
    "classify_bright_halo_contamination",
    "classify_c026_vim",
    "classify_vsx_vim",
    "classify_ztf_gaia_period_relation",
    "compute_neowise_visit_metrics",
    "compute_position_angle_deg",
    "compute_vim_geometry_and_kinematics",
    "parse_vim_correlations",
    "dumps_strict_json",
    "evaluate_nss_masses_glare_overlap",
    "evaluate_nss_resolved_pair_kinematics",
    "evaluate_spurious_scanangle_vim",
    "evaluate_vim_neighbor_and_halo",
    "is_self_match_neighbor",
    "is_true_flag",
    "load_ztf_curve_any",
    "pa_diff_mod180_deg",
    "parse_nss_rp_physical_flags",
    "propagate_ra_dec",
    "repair_utf8_mojibake",
    "sanitize_json",
    "to_finite_float",
    "validate_gaia_source_ids",
]
