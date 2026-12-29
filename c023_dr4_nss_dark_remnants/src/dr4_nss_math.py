"""Core astrophysics, anti-trap math & 5-bucket classifier for Color #23 (Gaia DR4 NSS Dark Remnants).

Audits 100% of ``gaiadr4.nss_masses WHERE m2_lower >= 1.2`` (all-sky: ~52,375 solution rows /
~52,289 unique ``source_id``s, including ``in_gaia_source = False`` orphans) across all combination
methods (``ORBITAL_M1``, ``ORBITAL_SB1_M1``, ``ORBITAL_LIA_M1``, ``SB1_M1``, ``VIMO``, ``PAIR_M1``).

Incorporates all 6 HIGH-severity and 4 MEDIUM-severity pre-launch design audit fixes:
- ``[HIGH-1]`` ``fluxratio`` posterior significance test (never veto on ``NaN``; 1-sigma CI aware).
- ``[HIGH-2]`` Deterministic solution-type routing + host-level sibling inventory across all NSS rows.
- ``[HIGH-4]`` Orbital parallax preference (+0.03 mas zero-point offset fallback), ``ap_hot`` / ``ap_xp`` /
  ``ap_rvs`` extinction cascade, ZAMS(``m1_lower``) host-flux floor, low-``|b|`` unconstrained-extinction
  guard, and ``ap_emission`` Be-star/stripped-star vetting.
- ``[HIGH-5]`` Pure ``SB1_M1`` strict 860 nm glare gate (``>= 2.0`` for B1/B2) + missing astrometric
  wobble test (``sb1_missing_wobble_flag``).
- ``[HIGH-6]`` Pure ``ORBITAL_M1`` RVS scatter deficit check via ``vari_rad_vel_statistics`` + strict
  per-solution orbital quality gates (``bootstrap_probability``, ``rv_n_good_obs_primary``, ``gof``,
  ``significance``, Holl+23 ``spurious_signal``).
- ``[MEDIUM]`` Full ``cot(i) * sigma_i`` propagation in ``K0`` error, Thiele-Innes fallback,
  night-median-binned forced 2-harmonic ``LONO`` for ``P_Gaia >= 5 d``, and ``.csv``+``.json`` ZTF parsing.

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
from astropy.config import set_temp_cache
from astropy.timeseries import BoxLeastSquares, LombScargle
from astropy.utils import iers

iers.conf.auto_download = False
iers.conf.auto_max_age = None

from gaia_vetting import (
    AU_KM,
    GAIA_DR3_EPOCH_YEAR,
    GAIA_DR4_EPOCH_YEAR,
    J2000_EPOCH_YEAR,
    SAFE_NA_VALUES,
    SYNODIC_MONTH_D,
    align_ztf_per_oid,
    angular_sep_arcsec,
    bright_side_floored_errors,
    classify_bright_halo_contamination,
    classify_vsx_provenance,
    compute_neowise_visit_metrics,
    compute_sparse_dip_permutation_pvalue,
    dumps_strict_json,
    eggleton_roche_lobe_frac,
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

# 5 mutually exclusive vetting buckets for Color #23 (exact approved naming).
BUCKET_CLEAN_ZTF_AND_GLARE_VETTED = "CLEAN_DARK_COMPACT_REMNANT_ZTF_AND_GLARE_VETTED"
BUCKET_CLEAN_SOUTH_OR_BRIGHT = "CLEAN_DARK_COMPACT_REMNANT_SOUTH_OR_BRIGHT"
BUCKET_GLARE_OR_QUALITY_NEEDING_SPECTRA = "GLARE_EXTINCTION_OR_ORBIT_NEEDING_SPECTRA"
BUCKET_LUMINOUS_COMP_EB_OR_TRIPLE = "LUMINOUS_COMPANION_EB_OR_TRIPLE_IMPOSTOR"
BUCKET_REFUTED_SPURIOUS_OR_LPV = "REFUTED_SPURIOUS_LPV_OR_POOR_ORBIT"

ALL_BUCKETS: tuple[str, ...] = (
    BUCKET_CLEAN_ZTF_AND_GLARE_VETTED,
    BUCKET_CLEAN_SOUTH_OR_BRIGHT,
    BUCKET_GLARE_OR_QUALITY_NEEDING_SPECTRA,
    BUCKET_LUMINOUS_COMP_EB_OR_TRIPLE,
    BUCKET_REFUTED_SPURIOUS_OR_LPV,
)

# Deterministic solution-type routing priority (HIGH-2).
ASTROMETRIC_PRIORITY: tuple[str, ...] = (
    "Orbital",
    "OrbitalPoorlyConstrained",
    "OrbitalAlternative",
)
SB1_PRIORITY: tuple[str, ...] = (
    "SB1",
    "SB1ScanAngleK1",
    "SB1ScanAngleK12",
)
ASTRO_SPECTRO_PRIORITY: tuple[str, ...] = (
    "AstroSpectroSB1",
)
SB2_ECLIPSER_TYPES: frozenset[str] = frozenset({
    "SB2",
    "SB2ScanAngleK1",
    "SB2ScanAngleK12",
    "AstroSpectroSB2",
    "EclipsingBinary",
    "EclipsingSpectroSB1",
    "EclipsingSpectroSB2",
})

# Dust extinction coefficients relative to A_G (Cardelli+89 / Gaia DR3 law).
E_BPRP_OVER_AG = 0.506  # A_G ≈ 1.98 * E(BP-RP) -> E(BP-RP) ≈ A_G / 1.98
AG_OVER_EBPRP = 1.98

# Regexes for independent VSX classification.
_VSX_ECLIPSER_RE = re.compile(r"^(?:EA|EB|EW|EC|E|ED|ESD|EL|EP)(?:[:/+]|$)", re.IGNORECASE)
_VSX_LPV_RE = re.compile(r"^(?:M|SR|SRA|SRB|SRC|SRD|SRS|L|LB|LC|LPV|MIRA|RV|RVA|RVB)(?:[:/+]|$)", re.IGNORECASE)
_VSX_BE_RE = re.compile(r"^(?:GCAS|BE|SDOR|WR|UVN)(?:[:/+]|$)", re.IGNORECASE)
_VSX_CV_RE = re.compile(r"^(?:CV|UG|UGSU|UGSS|UGZ|NL|AM|DQ|EA/WD|NA|NB|NC|NR)(?:[:/+]|$)", re.IGNORECASE)
_VSX_NON_EB_RE = re.compile(r"^(?:RR|RRAB|RRC|DSCT|HADS|SXPHE|CEP|DCEP|CW|BCEP|SPB|GDOR|BY|RS|ROT|ELL|ACV|ZZ)(?:[:/+]|$)", re.IGNORECASE)

# Solar/orbital constants for K0 & astrometric wobble.
_G_MSUN_KM3_S2 = 1.3271244e11
_RSUN_KM = 6.957e5
_SEC_PER_DAY = 86400.0
_K0_PREFACTOR_KM_S = 2.0 * math.pi * AU_KM / _SEC_PER_DAY  # 10878.277 km/s for a_au=1, P=1 d


def classify_remnant_mass_subclass(m2_lower_msun: float) -> str:
    """Assign mass regime subclass strictly from ``m2_lower`` (M_sun)."""
    m2l = to_finite_float(m2_lower_msun)
    if not math.isfinite(m2l):
        return "UNKNOWN"
    if m2l >= 3.0:
        return "BLACK_HOLE_GE_3P0"
    if m2l >= 2.2:
        return "MASS_GAP_2P2_3P0"
    if m2l >= 1.4:
        return "NEUTRON_STAR_1P4_2P2"
    if m2l >= 1.2:
        return "MASSIVE_WD_1P2_1P4"
    return "BELOW_1P2"


def thiele_innes_to_campbell(
    a_ti: float,
    b_ti: float,
    f_ti: float,
    g_ti: float,
) -> tuple[float, float]:
    """Convert Thiele-Innes elements (mas) to Campbell ``(a0_mas, inc_deg)`` when missing.

    Uses the standard Binnendijk / Gaia DR3 NSS inversion formulas.
    """
    vals = [to_finite_float(v) for v in (a_ti, b_ti, f_ti, g_ti)]
    if not all(math.isfinite(v) for v in vals):
        return float("nan"), float("nan")
    A, B, F, G = vals
    u = 0.5 * (A * A + B * B + F * F + G * G)
    v = A * G - B * F
    disc = max(0.0, u * u - v * v)
    sq = math.sqrt(disc)
    a2 = u + sq
    if a2 <= 0.0:
        return float("nan"), float("nan")
    a0 = math.sqrt(a2)
    denom = u + sq
    cos_i = np.clip(v / denom, -1.0, 1.0)
    inc_deg = float(math.degrees(math.acos(float(cos_i))))
    return float(a0), inc_deg


def evaluate_fluxratio_posterior(
    fluxratio: Any,
    fluxratio_lower: Any,
    fluxratio_upper: Any,
) -> dict[str, Any]:
    """``[HIGH-1]`` Significance-aware luminous-companion veto for ``nss_masses.fluxratio``.

    Fixes the severe bug where ``ORBITAL_M1`` (``fluxratio = NaN`` on 100% of rows) carries
    a prior ``fluxratio_lower > 0.05`` (including Level-1 ``Gaia-BH5``) and where
    ``[fluxratio_lower, fluxratio_upper]`` is a 1-sigma (16–84%) CI (e.g., ``Gaia-BH8``).
    """
    f_med = to_finite_float(fluxratio)
    f_lo = to_finite_float(fluxratio_lower)
    f_hi = to_finite_float(fluxratio_upper)
    if not math.isfinite(f_med):
        return {
            "fluxratio_med": float("nan"),
            "fluxratio_sigma_low": float("nan"),
            "fluxratio_snr": float("nan"),
            "fluxratio_veto_level": "UNMEASURED_NO_VETO",
            "fluxratio_b4_luminous": False,
            "fluxratio_b3_marginal": False,
        }
    parts = []
    if math.isfinite(f_lo):
        parts.append(f_med - f_lo)
    if math.isfinite(f_hi) and math.isfinite(f_lo):
        parts.append(0.5 * (f_hi - f_lo))
    sigma_low = max(max(parts) if parts else 0.0, 1e-6)
    snr = float(f_med / sigma_low) if f_med > 0.0 else 0.0

    b4 = bool(f_med > 0.05 and snr >= 3.0)
    b3 = bool((not b4) and f_med > 0.10 and 2.0 <= snr < 3.0)
    if b4:
        level = "B4_SIG_LUMINOUS_COMPANION"
    elif b3:
        level = "B3_MARGINAL_FLUXRATIO"
    else:
        level = "OK_CONSISTENT_WITH_DARK"
    return {
        "fluxratio_med": float(f_med),
        "fluxratio_sigma_low": float(sigma_low),
        "fluxratio_snr": float(snr),
        "fluxratio_veto_level": level,
        "fluxratio_b4_luminous": b4,
        "fluxratio_b3_marginal": b3,
    }


def resolve_best_parallax_and_extinction(
    *,
    orb_parallax: Any,
    orb_parallax_error: Any,
    gs_parallax: Any,
    gs_parallax_error: Any,
    phot_g_mean_mag: Any,
    bp_rp: Any,
    glat_deg: Any,
    tentative_parallax_bias: Any = float("nan"),
    ap_hot_row: dict[str, Any] | None = None,
    ap_xp_row: dict[str, Any] | None = None,
    ap_rvs_row: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """``[HIGH-4]`` Orbital-preferred parallax + ``ap_hot`` -> ``ap_xp`` -> ``ap_rvs`` extinction cascade."""
    op = to_finite_float(orb_parallax)
    ope = to_finite_float(orb_parallax_error)
    gp = to_finite_float(gs_parallax)
    gpe = to_finite_float(gs_parallax_error)
    tpb = to_finite_float(tentative_parallax_bias)

    if math.isfinite(op) and math.isfinite(ope) and ope > 0.0:
        plx_raw, plx_err, plx_src = op, ope, "ORBITAL"
    elif math.isfinite(gp) and math.isfinite(gpe) and gpe > 0.0:
        plx_raw, plx_err, plx_src = gp, gpe, "GAIA_SOURCE"
    else:
        plx_raw, plx_err, plx_src = float("nan"), float("nan"), "MISSING"

    # Apply conservative +0.03 mas zero-point offset when tentative_parallax_bias is absent.
    if math.isfinite(plx_raw):
        if math.isfinite(tpb):
            plx_corr = plx_raw - tpb
            plx_zp_applied = False
        else:
            plx_corr = plx_raw + 0.03
            plx_zp_applied = True
    else:
        plx_corr = float("nan")
        plx_zp_applied = False

    plx_snr = float(plx_corr / plx_err) if (math.isfinite(plx_corr) and math.isfinite(plx_err) and plx_err > 0.0) else float("nan")
    g_mag = to_finite_float(phot_g_mean_mag)
    c_obs = to_finite_float(bp_rp)
    abs_g_raw = float(g_mag + 5.0 * math.log10(plx_corr / 100.0)) if (math.isfinite(g_mag) and math.isfinite(plx_corr) and plx_corr > 0.0) else float("nan")

    # Extinction + Teff/Radius/Lum cascade: ap_hot -> ap_xp -> ap_rvs -> unextincted fallback.
    ag = float("nan")
    ebprp = float("nan")
    teff_ap = float("nan")
    lum_ap = float("nan")
    rad_ap = float("nan")
    ext_source = "NONE"
    ew_halpha = float("nan")

    if ap_hot_row:
        t_h = to_finite_float(ap_hot_row.get("teff_esphs"))
        ag_h = to_finite_float(ap_hot_row.get("ag_esphs"))
        eb_h = to_finite_float(ap_hot_row.get("ebpminrp_esphs"))
        if math.isfinite(t_h) and t_h >= 8000.0 and math.isfinite(ag_h):
            teff_ap = t_h
            ag = max(0.0, ag_h)
            ebprp = max(0.0, eb_h) if math.isfinite(eb_h) else ag * E_BPRP_OVER_AG
            ext_source = "AP_HOT_ESPHS"

    if ap_xp_row:
        ew_halpha = to_finite_float(ap_xp_row.get("ew_espels_halpha"))
        if ext_source == "NONE":
            ag_x = to_finite_float(ap_xp_row.get("ag_gspphot"))
            eb_x = to_finite_float(ap_xp_row.get("ebpminrp_gspphot"))
            if math.isfinite(ag_x):
                ag = max(0.0, ag_x)
                ebprp = max(0.0, eb_x) if math.isfinite(eb_x) else ag * E_BPRP_OVER_AG
                ext_source = "AP_XP_GSPPHOT"
        if not math.isfinite(teff_ap):
            teff_ap = to_finite_float(ap_xp_row.get("teff_gspphot"))
        if not math.isfinite(lum_ap):
            lum_ap = to_finite_float(ap_xp_row.get("lum_flame"))
        if not math.isfinite(rad_ap):
            rad_ap = to_finite_float(ap_xp_row.get("radius_flame"))

    if ap_rvs_row:
        if not math.isfinite(teff_ap):
            teff_ap = to_finite_float(ap_rvs_row.get("teff_gspspec"))
        if not math.isfinite(rad_ap):
            rad_ap = to_finite_float(ap_rvs_row.get("radius_flame_spec"))
        if not math.isfinite(lum_ap):
            lum_ap = to_finite_float(ap_rvs_row.get("lum_flame_spec"))
        if ext_source == "NONE" and math.isfinite(teff_ap) and math.isfinite(c_obs):
            # Infer lower-bound reddening cautiously only when spectroscopic Teff exists.
            # Do NOT claim measured extinction (keep has_measured_extinction = False).
            ext_source = "AP_RVS_TEFF_ONLY"

    has_measured_ext = ext_source in ("AP_HOT_ESPHS", "AP_XP_GSPPHOT")
    ag_use = ag if has_measured_ext and math.isfinite(ag) else 0.0
    eb_use = ebprp if has_measured_ext and math.isfinite(ebprp) else 0.0
    abs_g0 = float(abs_g_raw - ag_use) if math.isfinite(abs_g_raw) else float("nan")
    bprp0 = float(c_obs - eb_use) if math.isfinite(c_obs) else float("nan")

    b_deg = to_finite_float(glat_deg)
    is_wd_rough = math.isfinite(abs_g_raw) and abs_g_raw >= 9.5 and math.isfinite(c_obs) and c_obs <= 1.2
    no_ext_low_b = bool(
        (not has_measured_ext)
        and (not is_wd_rough)
        and math.isfinite(b_deg)
        and abs(b_deg) < 15.0
        and math.isfinite(plx_corr)
        and plx_corr < 5.0
    )

    return {
        "parallax_used_mas": float(plx_corr) if math.isfinite(plx_corr) else float("nan"),
        "parallax_err_used_mas": float(plx_err) if math.isfinite(plx_err) else float("nan"),
        "parallax_source": plx_src,
        "parallax_zp_applied": plx_zp_applied,
        "parallax_snr": float(plx_snr) if math.isfinite(plx_snr) else float("nan"),
        "abs_g_raw": float(abs_g_raw) if math.isfinite(abs_g_raw) else float("nan"),
        "ag_used": float(ag_use) if has_measured_ext else float("nan"),
        "ebpminrp_used": float(eb_use) if has_measured_ext else float("nan"),
        "abs_g_dered": float(abs_g0) if math.isfinite(abs_g0) else float("nan"),
        "bp_rp_dered": float(bprp0) if math.isfinite(bprp0) else float("nan"),
        "ext_source": ext_source,
        "has_measured_extinction": has_measured_ext,
        "teff_ap_k": float(teff_ap) if math.isfinite(teff_ap) else float("nan"),
        "lum_ap_lsun": float(lum_ap) if math.isfinite(lum_ap) else float("nan"),
        "rad_ap_rsun": float(rad_ap) if math.isfinite(rad_ap) else float("nan"),
        "ew_espels_halpha": float(ew_halpha) if math.isfinite(ew_halpha) else float("nan"),
        "no_extinction_low_b_unconstrained": no_ext_low_b,
    }


def compute_nss_glare_and_roche_metrics(
    *,
    abs_g_dered: float,
    bp_rp_dered: float,
    m1_msun: float,
    m1_lower_msun: float,
    m2_lower_msun: float,
    period_d: float,
    combination_method: str,
    teff_ap_k: float = float("nan"),
    lum_ap_lsun: float = float("nan"),
    rad_ap_rsun: float = float("nan"),
    has_measured_extinction: bool = False,
    bestar_prob: float = float("nan"),
    ew_espels_halpha: float = float("nan"),
    eccentricity: float = float("nan"),
) -> dict[str, Any]:
    """``[HIGH-4]`` Dual-band (585/860 nm) Planck glare test with ZAMS(``m1_lower``) host-flux floor.

    Prevents heavily reddened massive OB hosts with missing extinction from masquerading as
    faint cool K-giants that easily outshine a 2–5 M_sun MS companion.
    """
    mg0 = to_finite_float(abs_g_dered)
    bprp0 = to_finite_float(bp_rp_dered)
    t_ap = to_finite_float(teff_ap_k)
    r_ap = to_finite_float(rad_ap_rsun)
    l_ap = to_finite_float(lum_ap_lsun)

    if math.isfinite(mg0) and math.isfinite(bprp0) and mg0 >= 9.5 and bprp0 <= 1.2:
        host_type = "WHITE_DWARF"
    elif math.isfinite(mg0) and math.isfinite(bprp0) and 1.5 <= mg0 <= 6.5 and bprp0 <= -0.15:
        host_type = "HOT_SUBDWARF"
    elif math.isfinite(mg0) and mg0 <= -2.0:
        host_type = "SUPERGIANT_OR_BRIGHT_GIANT"
    elif math.isfinite(mg0) and (-2.0 < mg0 < 0.0) and ((math.isfinite(t_ap) and t_ap >= 9500.0) or (math.isfinite(bprp0) and bprp0 <= 0.15)):
        host_type = "LUMINOUS_OB_STAR"
    elif math.isfinite(mg0) and (
        (-2.0 < mg0 < 2.8 and math.isfinite(bprp0) and bprp0 >= 0.75)
        or (mg0 < 1.0 and math.isfinite(bprp0) and bprp0 > 0.35)
    ):
        host_type = "RED_GIANT_OR_SUBGIANT"
    else:
        host_type = "MAIN_SEQUENCE"

    teff1 = t_ap if (math.isfinite(t_ap) and t_ap >= 2500.0) else estimate_teff_from_bprp0(bprp0, host_type=host_type)
    bc_g = estimate_bc_g_from_teff(teff1)
    if math.isfinite(r_ap) and r_ap > 0.0 and math.isfinite(teff1) and teff1 > 0.0:
        r1_rsun = r_ap
        l1_bol = l_ap if (math.isfinite(l_ap) and l_ap > 0.0) else float((r1_rsun ** 2) * ((teff1 / 5772.0) ** 4))
    elif math.isfinite(mg0) and math.isfinite(teff1) and teff1 > 0.0:
        l1_bol = float(10.0 ** (-0.4 * (mg0 + bc_g - 4.74)))
        r1_rsun = float(math.sqrt(max(l1_bol, 1e-10)) * ((5772.0 / teff1) ** 2))
    else:
        l1_bol = r1_rsun = float("nan")

    m2l = to_finite_float(m2_lower_msun)
    m1_low = to_finite_float(m1_lower_msun)
    m1_v = to_finite_float(m1_msun)

    f_s_585 = f_s_860 = f_p_585 = f_p_860 = float("nan")
    zams_floor_585 = zams_floor_860 = float("nan")
    zams_floor_applied = False

    if math.isfinite(m2l) and m2l > 0.0:
        _, t_s, r_s = ms_star_params(m2l)
        _, t_p, r_p = ms_star_params(0.5 * m2l)
        if math.isfinite(r1_rsun) and r1_rsun > 0.0 and math.isfinite(teff1) and teff1 > 0.0:
            rf_s = (r_s / r1_rsun) ** 2
            rf_p = 2.0 * ((r_p / r1_rsun) ** 2)
            f_s_585 = float(rf_s * planck_brightness_ratio(t_s, teff1, 585.0))
            f_s_860 = float(rf_s * planck_brightness_ratio(t_s, teff1, 860.0))
            f_p_585 = float(rf_p * planck_brightness_ratio(t_p, teff1, 585.0))
            f_p_860 = float(rf_p * planck_brightness_ratio(t_p, teff1, 860.0))

        # ZAMS(m1_lower) host-flux floor (cannot be dimmer than its own ZAMS mass on MS).
        if (
            host_type not in ("WHITE_DWARF", "HOT_SUBDWARF")
            and math.isfinite(m1_low)
            and m1_low > 0.1
        ):
            _, t_m1, r_m1 = ms_star_params(m1_low)
            rf_m1 = (r_s / r_m1) ** 2
            zams_floor_585 = float(rf_m1 * planck_brightness_ratio(t_s, t_m1, 585.0))
            zams_floor_860 = float(rf_m1 * planck_brightness_ratio(t_s, t_m1, 860.0))
            rf_p_m1 = 2.0 * ((r_p / r_m1) ** 2)
            zams_pair_585 = float(rf_p_m1 * planck_brightness_ratio(t_p, t_m1, 585.0))
            zams_pair_860 = float(rf_p_m1 * planck_brightness_ratio(t_p, t_m1, 860.0))
            # Apply ZAMS(m1_lower) host-flux floor independently per band and keep single & pair on same primary ref.
            if (not math.isfinite(f_s_585)) or zams_floor_585 < f_s_585:
                f_s_585 = zams_floor_585
                f_p_585 = zams_pair_585
                zams_floor_applied = True
            if (not math.isfinite(f_s_860)) or zams_floor_860 < f_s_860:
                f_s_860 = zams_floor_860
                f_p_860 = zams_pair_860
                zams_floor_applied = True

    cm = str(combination_method or "").strip().upper()
    is_pure_sb1 = cm == "SB1_M1"
    if is_pure_sb1:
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
    be_prob = to_finite_float(bestar_prob)
    ew_ha = to_finite_float(ew_espels_halpha)
    is_emission_be = bool(
        (math.isfinite(be_prob) and be_prob >= 0.50)
        or (math.isfinite(ew_ha) and ew_ha <= -0.50)
    )

    # Single-MS glare verdict (HIGH-4 & HIGH-5).
    glare_fail_b4 = bool(math.isfinite(eff_s) and eff_s < 0.50)
    glare_warn_b3 = bool(
        (not glare_fail_b4)
        and math.isfinite(eff_s)
        and (
            (is_pure_sb1 and eff_s < 2.0)
            or (is_lum and eff_s < 3.0)
            or ((not is_pure_sb1) and (not is_lum) and eff_s < 1.0)
        )
    )

    r1_over_rl1 = float("nan")
    r1_over_rl1_peri = float("nan")
    roche_overfill = False
    roche_peri_warn = False
    per = to_finite_float(period_d)
    ecc_v = to_finite_float(eccentricity)
    if all(math.isfinite(v) and v > 0.0 for v in (m1_v, m2l, per, r1_rsun)):
        a_rsun = 4.207 * (((m1_v + m2l) * (per ** 2)) ** (1.0 / 3.0))
        rl = a_rsun * eggleton_roche_lobe_frac(m1_v / m2l)
        if rl > 0.0:
            r1_over_rl1 = float(r1_rsun / rl)
            roche_overfill = bool(r1_over_rl1 > 1.05)
            if math.isfinite(ecc_v) and 0.0 <= ecc_v < 0.99:
                r1_over_rl1_peri = float(r1_over_rl1 / max(1.0 - ecc_v, 0.01))
                roche_peri_warn = bool(r1_over_rl1_peri > 1.05)

    return {
        "host_type": host_type,
        "teff1_est_k": float(teff1) if math.isfinite(teff1) else float("nan"),
        "bc_g_est_mag": float(bc_g) if math.isfinite(bc_g) else float("nan"),
        "l1_bol_lsun": float(l1_bol) if math.isfinite(l1_bol) else float("nan"),
        "r1_est_rsun": float(r1_rsun) if math.isfinite(r1_rsun) else float("nan"),
        "f_ratio_single_ms_585nm": float(f_s_585) if math.isfinite(f_s_585) else float("nan"),
        "f_ratio_single_ms_860nm": float(f_s_860) if math.isfinite(f_s_860) else float("nan"),
        "f_ratio_pair_ms_585nm": float(f_p_585) if math.isfinite(f_p_585) else float("nan"),
        "f_ratio_pair_ms_860nm": float(f_p_860) if math.isfinite(f_p_860) else float("nan"),
        "f_ratio_eff_single_ms": float(eff_s) if math.isfinite(eff_s) else float("nan"),
        "f_ratio_eff_pair_ms": float(eff_p) if math.isfinite(eff_p) else float("nan"),
        "zams_floor_585nm": float(zams_floor_585) if math.isfinite(zams_floor_585) else float("nan"),
        "zams_floor_860nm": float(zams_floor_860) if math.isfinite(zams_floor_860) else float("nan"),
        "zams_floor_applied": zams_floor_applied,
        "is_luminous_host": is_lum,
        "is_emission_be_star": is_emission_be,
        "glare_fail_b4": glare_fail_b4,
        "glare_warn_b3": glare_warn_b3,
        "r1_over_rl1": float(r1_over_rl1) if math.isfinite(r1_over_rl1) else float("nan"),
        "r1_over_rl1_periastron": float(r1_over_rl1_peri) if math.isfinite(r1_over_rl1_peri) else float("nan"),
        "roche_overfill": roche_overfill,
        "roche_periastron_warn": roche_peri_warn,
    }


def evaluate_sb1_missing_wobble(
    *,
    combination_method: str,
    has_any_astrom_orbit: bool,
    period_d: float,
    parallax_mas: float,
    parallax_err_mas: float,
    ruwe: float,
    m1_msun: float,
    m2_lower_msun: float,
) -> dict[str, Any]:
    """``[HIGH-5]`` Flag pure ``SB1_M1`` stars where a dark companion should have produced an astrometric orbit."""
    cm = str(combination_method or "").strip().upper()
    per = to_finite_float(period_d)
    plx = to_finite_float(parallax_mas)
    pe = to_finite_float(parallax_err_mas)
    rw = to_finite_float(ruwe)
    m1 = to_finite_float(m1_msun)
    m2l = to_finite_float(m2_lower_msun)

    alpha0_dark_mas = float("nan")
    if all(math.isfinite(v) and v > 0.0 for v in (per, plx, m1, m2l)):
        a_au = ((m1 + m2l) * ((per / 365.25) ** 2)) ** (1.0 / 3.0)
        # Dark companion photocenter wobble: alpha_0 = (m2 / (m1 + m2)) * a_au * plx
        alpha0_dark_mas = float((m2l / (m1 + m2l)) * a_au * plx)

    plx_snr = float(plx / pe) if (math.isfinite(plx) and math.isfinite(pe) and pe > 0.0) else float("nan")
    flag = bool(
        cm == "SB1_M1"
        and (not has_any_astrom_orbit)
        and math.isfinite(per)
        and 40.0 <= per <= 3000.0
        and abs(per - 365.25) > 40.0
        and math.isfinite(plx_snr)
        and plx_snr >= 5.0
        and math.isfinite(rw)
        and rw < 1.30
        and math.isfinite(alpha0_dark_mas)
        and math.isfinite(pe)
        and alpha0_dark_mas >= max(1.5, 10.0 * pe)
    )
    return {
        "alpha0_dark_pred_mas": float(alpha0_dark_mas) if math.isfinite(alpha0_dark_mas) else float("nan"),
        "sb1_missing_wobble_flag": flag,
    }


def compute_joint_rv_and_rvs_scatter_diagnostics(
    *,
    combination_method: str,
    period_d: float,
    eccentricity: float,
    semi_major_axis_mas: float,
    semi_major_axis_err_mas: float,
    inclination_deg: float,
    inclination_err_deg: float,
    parallax_mas: float,
    parallax_err_mas: float,
    k1_gaia_km_s: float,
    k1_gaia_err_km_s: float,
    rvs_range_km_s: float = float("nan"),
    rvs_std_km_s: float = float("nan"),
    rvs_n_selected: int = 0,
) -> dict[str, Any]:
    """``[HIGH-6 & MEDIUM-1]`` Compute ``K0``, propagate ``cot(i)*sigma_i``, test ``K1/K0`` & RVS scatter deficit."""
    per = to_finite_float(period_d)
    ecc = to_finite_float(eccentricity)
    a0 = to_finite_float(semi_major_axis_mas)
    a0_e = to_finite_float(semi_major_axis_err_mas)
    inc = to_finite_float(inclination_deg)
    inc_e = to_finite_float(inclination_err_deg)
    plx = to_finite_float(parallax_mas)
    plx_e = to_finite_float(parallax_err_mas)
    k1 = to_finite_float(k1_gaia_km_s)
    k1_e = to_finite_float(k1_gaia_err_km_s)

    k0 = k0_err = k_ratio = k_tension_sigma = float("nan")
    if all(math.isfinite(v) and v > 0.0 for v in (per, a0, plx)) and math.isfinite(inc):
        ecc_c = float(np.clip(ecc if math.isfinite(ecc) else 0.0, 0.0, 0.995))
        inc_rad = math.radians(inc)
        sin_i = abs(math.sin(inc_rad))
        if sin_i > 1e-4:
            a_au = a0 / plx
            k0 = float(_K0_PREFACTOR_KM_S * a_au * sin_i / (per * math.sqrt(max(1.0 - ecc_c * ecc_c, 1e-6))))
            rel_var = 0.0
            if math.isfinite(a0_e) and a0_e > 0.0:
                rel_var += (a0_e / a0) ** 2
            if math.isfinite(plx_e) and plx_e > 0.0:
                rel_var += (plx_e / plx) ** 2
            if math.isfinite(inc_e) and inc_e > 0.0:
                cot_i = math.cos(inc_rad) / math.sin(inc_rad)
                rel_var += (cot_i * math.radians(inc_e)) ** 2
            k0_err = float(k0 * math.sqrt(max(rel_var, 1e-8)))

    if math.isfinite(k0) and k0 > 0.0 and math.isfinite(k1) and k1 > 0.0:
        k_ratio = float(k1 / k0)
        denom = math.hypot(k1_e if math.isfinite(k1_e) else 0.0, k0_err if math.isfinite(k0_err) else 0.0)
        if denom > 0.0:
            k_tension_sigma = float(abs(k1 - k0) / denom)

    k_status = "UNCONSTRAINED"
    if math.isfinite(k_ratio):
        sig_ok = (not math.isfinite(k_tension_sigma)) or (k_tension_sigma >= 2.0)
        if k_ratio < 0.70 and sig_ok:
            k_status = "RV_DEFICIT_LUMINOUS_PAIR_RISK"
        elif k_ratio > 1.35 and sig_ok:
            k_status = "RV_EXCESS_OR_INCLINATION_MISMATCH"
        else:
            k_status = "CONSISTENT"

    # [HIGH-6] Pure ORBITAL_M1 RVS scatter deficit using vari_rad_vel_statistics.
    cm = str(combination_method or "").strip().upper()
    rng = to_finite_float(rvs_range_km_s)
    std = to_finite_float(rvs_std_km_s)
    n_rv = int(rvs_n_selected) if rvs_n_selected else 0
    k0_snr = float(k0 / k0_err) if (math.isfinite(k0) and math.isfinite(k0_err) and k0_err > 0.0) else float("nan")
    rvs_deficit_level = "NOT_APPLICABLE"
    if (
        cm == "ORBITAL_M1"
        and math.isfinite(per)
        and per <= 1200.0
        and math.isfinite(k0_snr)
        and k0_snr >= 5.0
        and math.isfinite(k0)
        and (2.0 * k0) >= 25.0
        and n_rv >= 10
        and math.isfinite(rng)
        and math.isfinite(std)
    ):
        if rng < 0.15 * (2.0 * k0) and std < 0.25 * k0 and n_rv >= 20:
            rvs_deficit_level = "SEVERE_B5"
        elif rng < 0.35 * (2.0 * k0) and std < 0.25 * k0:
            rvs_deficit_level = "MODERATE_B3"
        else:
            rvs_deficit_level = "CONSISTENT"

    return {
        "k0_pred_km_s": float(k0) if math.isfinite(k0) else float("nan"),
        "k0_pred_err_km_s": float(k0_err) if math.isfinite(k0_err) else float("nan"),
        "k1_over_k0": float(k_ratio) if math.isfinite(k_ratio) else float("nan"),
        "k_tension_sigma": float(k_tension_sigma) if math.isfinite(k_tension_sigma) else float("nan"),
        "k_consistency_status": k_status,
        "rvs_scatter_deficit_level": rvs_deficit_level,
    }


def load_ztf_curve_any(path: Path, ra_deg: float, dec_deg: float) -> pd.DataFrame:
    """Load a SNAD ZTF light curve from EITHER ``.csv`` (c017-style) OR ``.json`` (c021-style)."""
    cols = ["band", "oid", "bjd_tdb", "mag", "magerr"]
    if not path.exists() or path.stat().st_size < 15:
        return pd.DataFrame(columns=cols)
    rows: list[dict[str, Any]] = []
    suf = path.suffix.lower()
    if suf == ".json":
        try:
            obj = json.loads(path.read_text(encoding="utf-8"))
        except Exception:
            return pd.DataFrame(columns=cols)
        if not isinstance(obj, dict):
            return pd.DataFrame(columns=cols)
        for oid_k, payload in obj.items():
            if not isinstance(payload, dict):
                continue
            meta = payload.get("meta", {}) or {}
            band = str(meta.get("filter", "")).strip().lower()
            lc = payload.get("lc", []) or []
            for pt in lc:
                if not isinstance(pt, dict):
                    continue
                if int(pt.get("catflags", 0) or 0) != 0:
                    continue
                mjd = to_finite_float(pt.get("mjd"))
                mag = to_finite_float(pt.get("mag"))
                err = to_finite_float(pt.get("magerr"))
                if math.isfinite(mjd) and math.isfinite(mag) and math.isfinite(err) and err > 0.0:
                    rows.append({"band": band, "oid": str(oid_k), "mjd": mjd, "mag": mag, "magerr": err})
    else:
        try:
            df_c = pd.read_csv(path, dtype={"oid": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
        except Exception:
            return pd.DataFrame(columns=cols)
        if len(df_c) == 0:
            return pd.DataFrame(columns=cols)
        if "catflags" in df_c.columns:
            cf = pd.to_numeric(df_c["catflags"], errors="coerce").fillna(0.0).to_numpy()
            df_c = df_c.loc[cf == 0].copy()
        band_col = "filtercode" if "filtercode" in df_c.columns else ("band" if "band" in df_c.columns else "")
        oid_col = "oid" if "oid" in df_c.columns else ""
        t_col = "mjd" if "mjd" in df_c.columns else ("hmjd" if "hmjd" in df_c.columns else "")
        if not (band_col and t_col and "mag" in df_c.columns and "magerr" in df_c.columns):
            return pd.DataFrame(columns=cols)
        for b, o, t, m, e in zip(
            df_c[band_col].tolist(),
            df_c[oid_col].tolist() if oid_col else [""] * len(df_c),
            df_c[t_col].tolist(),
            df_c["mag"].tolist(),
            df_c["magerr"].tolist(),
        ):
            mjd, mag, err = to_finite_float(t), to_finite_float(m), to_finite_float(e)
            if math.isfinite(mjd) and math.isfinite(mag) and math.isfinite(err) and err > 0.0:
                rows.append({"band": str(b).strip().lower(), "oid": str(o).strip(), "mjd": mjd, "mag": mag, "magerr": err})

    if not rows:
        return pd.DataFrame(columns=cols)
    df = pd.DataFrame(rows)
    mjds = df["mjd"].to_numpy(dtype=np.float64)
    try:
        bjds = hmjd_utc_to_bjd_tdb(mjds, ra_deg, dec_deg)
    except Exception:
        bjds = mjds + 2400000.5
    df["bjd_tdb"] = bjds
    # Normalize band labels to zg/zr/zi.
    bmap = {"g": "zg", "r": "zr", "i": "zi"}
    df["band"] = df["band"].map(lambda s: bmap.get(s, s))
    return df[cols].sort_values("bjd_tdb").reset_index(drop=True)


def _fit_two_harm_lono(t: np.ndarray, y: np.ndarray, dy: np.ndarray, period_d: float) -> tuple[float, float, float]:
    """Forced 2-harmonic Fourier fit + leave-one-night-out (LONO) validation."""
    n = len(t)
    if n < 10 or not math.isfinite(period_d) or period_d <= 0.0:
        return float("nan"), float("nan"), float("nan")
    w = 2.0 * np.pi / period_d
    x_mat = np.column_stack([
        np.ones(n),
        np.cos(w * t),
        np.sin(w * t),
        np.cos(2.0 * w * t),
        np.sin(2.0 * w * t),
    ])
    wt = 1.0 / np.clip(dy, 1e-3, None) ** 2
    sw = np.sqrt(wt)
    try:
        beta = np.linalg.lstsq(x_mat * sw[:, None], y * sw, rcond=None)[0]
    except np.linalg.LinAlgError:
        return float("nan"), float("nan"), float("nan")
    y_hat = x_mat @ beta
    y_bar = float(np.sum(wt * y) / np.sum(wt))
    ss_tot = float(np.sum(wt * (y - y_bar) ** 2))
    if ss_tot <= 0.0:
        return 0.0, 0.0, 0.0
    ss_res = float(np.sum(wt * (y - y_hat) ** 2))
    r2_full = float(np.clip(1.0 - ss_res / ss_tot, 0.0, 1.0))
    amp_ellip = float(2.0 * math.hypot(float(beta[3]), float(beta[4])))

    # Night-level leave-one-night-out R^2.
    nights = np.floor(t - 0.5).astype(np.int64)
    uniq_n = np.unique(nights)
    if len(uniq_n) < 6:
        return r2_full, amp_ellip, float("nan")
    oof_pred = np.empty(n, dtype=np.float64)
    for ni in uniq_n:
        tr = nights != ni
        te = ~tr
        if np.sum(tr) < 7:
            oof_pred[te] = y_bar
            continue
        try:
            b_sub = np.linalg.lstsq(x_mat[tr] * sw[tr, None], y[tr] * sw[tr], rcond=None)[0]
            oof_pred[te] = x_mat[te] @ b_sub
        except np.linalg.LinAlgError:
            oof_pred[te] = y_bar
    ss_oof = float(np.sum(wt * (y - oof_pred) ** 2))
    r2_lono = float(1.0 - ss_oof / ss_tot)
    return r2_full, amp_ellip, r2_lono


def _median_bin_by_night(t: np.ndarray, y: np.ndarray, dy: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Collapse same-night burst exposures into median-binned nightly points for long-period fits."""
    nights = np.floor(t - 0.5).astype(np.int64)
    uniq = np.unique(nights)
    bt = np.empty(len(uniq), dtype=np.float64)
    by = np.empty(len(uniq), dtype=np.float64)
    be = np.empty(len(uniq), dtype=np.float64)
    for idx, ni in enumerate(uniq):
        m = nights == ni
        bt[idx] = float(np.median(t[m]))
        ym = float(np.median(y[m]))
        by[idx] = ym
        mad = float(np.median(np.abs(y[m] - ym)))
        err_n = float(np.median(dy[m]) / math.sqrt(max(1, int(np.sum(m)))))
        be[idx] = max(err_n, 1.4826 * mad / math.sqrt(max(1, int(np.sum(m)))), 0.005)
    return bt, by, be


def analyze_ztf_nss_curve(
    df_lc: pd.DataFrame,
    *,
    gaia_period_d: float = float("nan"),
    seed: int = 42,
) -> dict[str, Any]:
    """Unclipped per-OID-aligned SNAD ZTF forced + blind variability & eclipse analysis.

    Uses ``night-median-binned`` forced 2-harmonic ``LONO`` for ``P_Gaia >= 5.0 d`` (up to
    ``ztf_baseline_d / 1.1``) per pre-launch audit ``[MEDIUM-3]``.
    """
    out: dict[str, Any] = {
        "ztf_n_pts": 0,
        "ztf_n_nights": 0,
        "ztf_baseline_d": float("nan"),
        "ztf_chi2_red_max": float("nan"),
        "ztf_forced_r2_full": float("nan"),
        "ztf_forced_r2_lono": float("nan"),
        "ztf_forced_ellip_amp_mag": float("nan"),
        "ztf_forced_match_flag": False,
        "ztf_blind_ls_period_d": float("nan"),
        "ztf_blind_ls_power": float("nan"),
        "ztf_blind_ls_is_alias": False,
        "ztf_blind_bls_period_d": float("nan"),
        "ztf_blind_bls_depth_mag": float("nan"),
        "ztf_blind_bls_snr": float("nan"),
        "ztf_blind_bls_n_nights": 0,
        "ztf_blind_bls_perm_p": float("nan"),
        "ztf_eclipse_or_triple_flag": False,
        "ztf_lpv_or_strong_var_flag": False,
    }
    if df_lc is None or len(df_lc) < 12:
        return out

    # Align per-(band, oid) quiescent medians using gaia_vetting (Trap #3).
    df_prep = pd.DataFrame({
        "mjd": df_lc["bjd_tdb"].to_numpy(dtype=np.float64),
        "mag": df_lc["mag"].to_numpy(dtype=np.float64),
        "magerr": df_lc["magerr"].to_numpy(dtype=np.float64),
        "catflags": 0,
        "filtercode": df_lc["band"].astype(str).to_numpy(),
        "oid": df_lc["oid"].astype(str).to_numpy(),
    })
    df_al, _ = align_ztf_per_oid(df_prep, min_oid_epochs=3, bands=("zg", "zr", "zi"))
    if len(df_al) < 12:
        return out
    t_all = df_al["mjd"].to_numpy(dtype=np.float64)
    y_all = df_al["y_rel"].to_numpy(dtype=np.float64)
    err_all = df_al["magerr"].to_numpy(dtype=np.float64)
    band_all = df_al["filtercode"].astype(str).to_numpy()
    dy_all = np.empty_like(err_all)
    for b in np.unique(band_all):
        m = band_all == b
        dy_all[m] = bright_side_floored_errors(y_all[m], err_all[m])
    dy_all = np.clip(dy_all, 0.004, 1.5)

    n_pts = int(len(t_all))
    nights_all = np.floor(t_all - 0.5).astype(np.int64)
    n_nights = int(len(np.unique(nights_all)))
    baseline = float(np.max(t_all) - np.min(t_all))
    out["ztf_n_pts"] = n_pts
    out["ztf_n_nights"] = n_nights
    out["ztf_baseline_d"] = baseline

    # Per-band robust chi2_red.
    chi2_max = 0.0
    for b in ("zg", "zr", "zi"):
        m = band_all == b
        if np.sum(m) >= 12:
            yb = y_all[m]
            db = dy_all[m]
            med = float(np.median(yb))
            r = np.sort((yb - med) / db)
            if len(r) > 6:
                r = r[2:-2]
            chi2_b = float(np.mean(r * r))
            if chi2_b > chi2_max:
                chi2_max = chi2_b
    out["ztf_chi2_red_max"] = float(chi2_max)

    # 1. Forced 2-harmonic LONO at P_Gaia and P_Gaia/2 (ellipsoidal check).
    pg = to_finite_float(gaia_period_d)
    if math.isfinite(pg) and pg > 0.05 and baseline >= 1.1 * pg:
        if pg >= 5.0:
            ft, fy, fe = _median_bin_by_night(t_all, y_all, dy_all)
        else:
            ft, fy, fe = t_all, y_all, dy_all
        best_lono = -1e9
        best_r2 = float("nan")
        best_amp = float("nan")
        for p_try in (pg, 0.5 * pg):
            if p_try <= 0.04:
                continue
            r2f, amp_e, r2l = _fit_two_harm_lono(ft, fy, fe, p_try)
            if math.isfinite(r2l) and r2l > best_lono:
                best_lono = r2l
                best_r2 = r2f
                best_amp = amp_e
        if math.isfinite(best_r2):
            out["ztf_forced_r2_full"] = best_r2
            out["ztf_forced_r2_lono"] = best_lono
            out["ztf_forced_ellip_amp_mag"] = best_amp
            out["ztf_forced_match_flag"] = bool(best_lono >= 0.35 and chi2_max >= 3.0)

    # Choose dominant band for blind searches (zr preferred for red/general coverage, else largest).
    counts = {b: int(np.sum(band_all == b)) for b in ("zr", "zg", "zi")}
    best_band = max(counts, key=lambda b: counts[b])
    mb = band_all == best_band
    if int(np.sum(mb)) >= 25 and baseline >= 5.0:
        tb, yb, db = t_all[mb], y_all[mb], dy_all[mb]
        # 2. Fast blind Lomb-Scargle on nightly-binned data for speed & alias control.
        nt, ny, ne = _median_bin_by_night(tb, yb, db)
        if len(nt) >= 15:
            min_f = max(1.0 / max(baseline, 10.0), 0.001)
            max_f = 2.0
            try:
                ls = LombScargle(nt, ny, ne)
                freq, power = ls.autopower(minimum_frequency=min_f, maximum_frequency=max_f, samples_per_peak=4)
                if len(power) > 0:
                    idx = int(np.argmax(power))
                    p_ls = float(1.0 / freq[idx])
                    pw_ls = float(power[idx])
                    is_al = bool(is_lunar_or_diurnal_alias(np.array([1.0 / p_ls]), tol=0.015)[0])
                    out["ztf_blind_ls_period_d"] = p_ls
                    out["ztf_blind_ls_power"] = pw_ls
                    out["ztf_blind_ls_is_alias"] = is_al
                    if pw_ls >= 0.45 and (not is_al) and chi2_max >= 4.0 and (np.ptp(ny) >= 0.35):
                        out["ztf_lpv_or_strong_var_flag"] = True
            except Exception:
                pass

        # 3. Fast blind BLS eclipse search on unclipped dominant band (only when chi2_red >= 2.2).
        if chi2_max >= 2.2 and len(tb) >= 30:
            # Cap sample count for extremely dense curves while preserving deepest dips.
            if len(tb) > 800:
                order_mag = np.argsort(yb)
                keep_idx = np.unique(np.concatenate([order_mag[-120:], np.linspace(0, len(tb) - 1, 680, dtype=int)]))
                tb_s, yb_s, db_s = tb[keep_idx], yb[keep_idx], db[keep_idx]
            else:
                tb_s, yb_s, db_s = tb, yb, db
            p_max = min(30.0, 0.4 * baseline)
            if p_max >= 0.6:
                try:
                    periods = np.geomspace(0.35, p_max, 250)
                    durs = np.array([0.04, 0.08, 0.14])
                    bls = BoxLeastSquares(tb_s, -yb_s, dy=np.full_like(db_s, float(np.median(db_s))))
                    res = bls.power(periods, durs)
                    idx = int(np.argmax(res.power))
                    pb_c = float(res.period[idx])
                    # Local fine refinement around coarse peak (±2.5%) to prevent phase smear over long baselines.
                    p_lo = max(0.35, pb_c * 0.975)
                    p_hi = min(p_max, pb_c * 1.025)
                    if p_hi > p_lo * 1.001:
                        res = bls.power(np.linspace(p_lo, p_hi, 120), durs)
                        idx = int(np.argmax(res.power))
                    pb = float(res.period[idx])
                    t0b = float(res.transit_time[idx])
                    durb = float(res.duration[idx])
                    depth_raw = float(res.depth[idx])
                    # Passed -yb_s so BoxLeastSquares detects dimming dips (positive mag = dimmer).
                    if depth_raw >= 0.12 and (not bool(is_lunar_or_diurnal_alias(np.array([1.0 / pb]), tol=0.015)[0])):
                        ph = ((tb_s - t0b + 0.5 * pb) % pb) / pb - 0.5
                        in_box = np.abs(ph * pb) <= 0.5 * durb
                        in_core = np.abs(ph * pb) <= 0.30 * durb
                        out_box = ~in_box
                        n_in = int(np.sum(in_box))
                        n_out = int(np.sum(out_box))
                        if n_in >= 3 and n_out >= 15 and (n_in / len(tb_s)) <= 0.25 and (durb / pb) <= 0.20:
                            med_out = float(np.median(yb_s[out_box]))
                            med_in = float(np.median(yb_s[in_box]))
                            depth_med = med_in - med_out
                            mad_out = max(1.4826 * float(np.median(np.abs(yb_s[out_box] - med_out))), float(np.median(db_s)))
                            # Trap #14 flat-core veto (strict zero-flat for sparse 3-5 nights; median core for >=6 nights).
                            n_core = int(np.sum(in_core))
                            flat_in_core = int(np.sum((yb_s[in_core] - med_out) < 0.35 * max(depth_med, 0.05)))
                            n_in_nights = int(len(np.unique(np.floor(tb_s[in_box] - 0.5).astype(np.int64))))
                            snr_b = float(depth_med / (mad_out / math.sqrt(max(1, n_in)))) if mad_out > 0.0 else 0.0
                            core_ok = (
                                (flat_in_core == 0)
                                if n_in_nights <= 5
                                else (n_core < 2 or float(np.median(yb_s[in_core] - med_out)) >= max(0.08, 0.35 * depth_med))
                            )
                            out["ztf_blind_bls_period_d"] = pb
                            out["ztf_blind_bls_depth_mag"] = float(depth_med)
                            out["ztf_blind_bls_snr"] = snr_b
                            out["ztf_blind_bls_n_nights"] = n_in_nights
                            if depth_med >= 0.15 and snr_b >= 6.0 and core_ok and n_in_nights >= 3:
                                # Trap #18 permutation null test for sparse eclipses (<= 5 nights).
                                if n_in_nights <= 5:
                                    perm_res = compute_sparse_dip_permutation_pvalue(
                                        tb_s,
                                        yb_s - med_out,
                                        db_s,
                                        dep_mag=float(depth_med),
                                        dur_d=float(durb),
                                        n_nights_obs=n_in_nights,
                                        n_trials=200,
                                        seed=seed,
                                    )
                                    p_perm = float(perm_res.get("p_est", 1.0))
                                    out["ztf_blind_bls_perm_p"] = p_perm
                                    if p_perm <= 0.02:
                                        out["ztf_eclipse_or_triple_flag"] = True
                                else:
                                    out["ztf_eclipse_or_triple_flag"] = True
                except Exception:
                    pass

    return out


def is_holl23_spurious_astrometric_scanangle(
    sp_sig35: Any,
    sp_red_chi2: Any,
    orbit_sig: Any = float("nan"),
) -> bool:
    """Holl et al. (2023) scan-angle artifact check with Keplerian significance dominance guard.

    Flags sources with high scan-angle harmonic significance (``sig35 >= 8``) and low
    scan-angle reduced chi-squared (``red_chi2 <= 25``), provided the Keplerian orbit
    significance does not strongly dominate the scan-angle harmonic (rescues faint real
    orbits such as Level-1 ``Gaia-BH13`` at ``orbit_sig = 32.2 >> sig35 = 9.0, red_chi2 = 16.0``,
    while rejecting 7/7 Level-3 scan-angle artifacts where ``sig35 > orbit_sig`` and ``red_chi2 <= 8.7``).
    """
    s35 = to_finite_float(sp_sig35)
    rchi2 = to_finite_float(sp_red_chi2)
    osig = to_finite_float(orbit_sig)
    if not (math.isfinite(s35) and s35 >= 8.0 and math.isfinite(rchi2) and rchi2 <= 25.0):
        return False
    return (not math.isfinite(osig)) or (s35 >= 0.85 * osig) or (rchi2 <= 5.0)


def classify_dr4_nss_candidate(row: dict[str, Any]) -> dict[str, Any]:
    """Classify one Gaia DR4 ``nss_masses`` (``m2_lower >= 1.2``) row into 1 of 5 buckets."""
    reasons: list[str] = []
    cm = str(row.get("combination_method", "") or "").strip().upper()
    sol_type = str(row.get("matched_solution_type", "") or "").strip()
    m2_low = to_finite_float(row.get("m2_lower"))
    sub_class = classify_remnant_mass_subclass(m2_low)

    # Flags extracted from row.
    is_bh_refuted = is_true_flag(row.get("is_bh_table_refuted"))
    has_vim_fl = is_true_flag(row.get("has_nss_vim_fl"))
    is_poor_astrom = sol_type == "OrbitalPoorlyConstrained" or is_true_flag(row.get("is_poor_astrom_orbit"))
    is_alt_astrom = sol_type == "OrbitalAlternative"
    has_sb2_eb_puls = is_true_flag(row.get("has_sibling_sb2_eb_or_puls"))
    period_mismatch = is_true_flag(row.get("period_ast_vs_rv_mismatch"))
    sig = to_finite_float(row.get("orbit_significance"))
    sp_sig35 = to_finite_float(row.get("spurious_astro_sig35"))
    sp_rchi2 = to_finite_float(row.get("spurious_astro_red_chi2"))
    if math.isfinite(sp_sig35) and math.isfinite(sp_rchi2):
        spurious_high = is_holl23_spurious_astrometric_scanangle(sp_sig35, sp_rchi2, sig)
    else:
        spurious_high = is_true_flag(row.get("spurious_scanangle_flag"))
    is_lpv_ir = is_true_flag(row.get("neo_lpv_or_ir_var_flag"))
    is_gaia_lpv = is_true_flag(row.get("in_vari_lpv"))
    is_gaia_eb = is_true_flag(row.get("in_vari_eb"))
    vsx_prov = str(row.get("vsx_provenance", "") or "").strip()
    vsx_type = str(row.get("vsx_type", "") or "").strip()
    is_vsx_indep = vsx_prov == "VSX_INDEPENDENT"
    vsx_is_lpv = is_vsx_indep and bool(_VSX_LPV_RE.match(vsx_type))
    vsx_is_eb = is_vsx_indep and bool(_VSX_ECLIPSER_RE.match(vsx_type))
    vsx_is_be = is_vsx_indep and bool(_VSX_BE_RE.match(vsx_type))
    vsx_is_cv = is_vsx_indep and bool(_VSX_CV_RE.match(vsx_type))
    vsx_is_non_eb = is_vsx_indep and bool(_VSX_NON_EB_RE.match(vsx_type))

    gof = to_finite_float(row.get("orbit_gof"))
    ecc = to_finite_float(row.get("orbit_eccentricity"))
    per = to_finite_float(row.get("orbit_period_d"))
    boot = to_finite_float(row.get("sb1_bootstrap_prob"))
    n_rv_good = to_finite_float(row.get("sb1_rv_n_good_obs"))
    rvs_rng = to_finite_float(row.get("rvs_range_km_s"))
    k1_g = to_finite_float(row.get("k1_gaia_km_s"))
    n_rv_sel = to_finite_float(row.get("rvs_num_selected"))
    plx_snr = to_finite_float(row.get("parallax_snr"))
    rvs_def = str(row.get("rvs_scatter_deficit_level", "") or "").strip()
    k_status = str(row.get("k_consistency_status", "") or "").strip()
    bh_conf = to_finite_float(row.get("bh_confidence_level"))
    is_l1_joint_gaia_lpv_only = (
        is_gaia_lpv
        and (not is_bh_refuted)
        and is_true_flag(row.get("in_bh_two_body_orbit"))
        and math.isfinite(bh_conf)
        and int(round(bh_conf)) == 1
        and cm in ("ASTROSPECTROSB1_M1", "ORBITAL_SB1_M1")
        and (not is_lpv_ir)
        and (not vsx_is_lpv)
    )

    # ----- Bucket 5: REFUTED_SPURIOUS_LPV_OR_POOR_ORBIT -----
    if is_bh_refuted:
        reasons.append("GAIA_BH_TABLE_REFUTED")
    if has_vim_fl:
        reasons.append("HAS_NSS_VIM_FL_PHOTOCENTER_JITTER")
    if spurious_high:
        reasons.append("HOLL23_SPURIOUS_SCANANGLE_SIG35_GE_8_RED_CHI2_LE_25")
    if is_lpv_ir:
        reasons.append("NEOWISE_IR_LPV_VAR")
    if is_gaia_lpv and (not is_l1_joint_gaia_lpv_only):
        reasons.append("GAIA_DR4_VARI_LPV")
    if vsx_is_lpv:
        reasons.append(f"VSX_INDEP_LPV({vsx_type})")
    if rvs_def == "SEVERE_B5":
        reasons.append("ORBITAL_M1_RVS_SCATTER_DEFICIT_SEVERE")
    # Per-solution hard quality vetoes (HIGH-6).
    if cm == "SB1_M1":
        if math.isfinite(boot) and boot < 0.90:
            reasons.append(f"SB1_LOW_BOOTSTRAP({boot:.2f})")
        if math.isfinite(n_rv_good) and n_rv_good < 11:
            reasons.append(f"SB1_FEW_RV_OBS({int(n_rv_good)})")
        if math.isfinite(sig) and sig < 8.0:
            reasons.append(f"SB1_LOW_SIG({sig:.1f})")
        if math.isfinite(gof) and gof > 12.0:
            reasons.append(f"SB1_HIGH_GOF({gof:.1f})")
        if math.isfinite(per) and math.isfinite(ecc) and per < 1.5 and ecc > 0.25:
            reasons.append("SB1_SHORT_PERIOD_ECCENTRIC_ALIAS")
        if (
            math.isfinite(rvs_rng)
            and math.isfinite(k1_g)
            and k1_g > 0.0
            and (not math.isfinite(n_rv_sel) or n_rv_sel >= 10)
            and rvs_rng > 3.0 * (2.0 * k1_g)
        ):
            reasons.append(f"SB1_RVS_EXTREME_OUTLIER({rvs_rng:.0f}kms)")
    else:
        if math.isfinite(sig) and sig < 5.0:
            reasons.append(f"ASTROM_LOW_SIG({sig:.1f})")
        if math.isfinite(gof) and gof > 12.0:
            reasons.append(f"ASTROM_HIGH_GOF({gof:.1f})")
        if math.isfinite(ecc) and math.isfinite(sig) and ecc >= 0.95 and sig < 8.0:
            reasons.append("ASTROM_EXTREME_ECC_LOW_SIG")
    if reasons:
        return {"final_bucket": BUCKET_REFUTED_SPURIOUS_OR_LPV, "sub_class": sub_class, "veto_reasons": ";".join(reasons)}

    # ----- Bucket 4: LUMINOUS_COMPANION_EB_OR_TRIPLE_IMPOSTOR -----
    if has_sb2_eb_puls:
        reasons.append("HOST_SIBLING_SB2_EB_OR_PULSATION")
    if is_true_flag(row.get("fluxratio_b4_luminous")):
        reasons.append("FLUXRATIO_SIG_LUMINOUS_COMPANION")
    if is_true_flag(row.get("glare_fail_b4")):
        reasons.append("PLANCK_GLARE_FAIL_LT_0P5")
    if is_true_flag(row.get("is_emission_be_star")) or vsx_is_be:
        reasons.append("BE_OR_EMISSION_STAR_IMPOSTOR")
    if is_gaia_eb:
        reasons.append("GAIA_DR4_VARI_EB")
    if vsx_is_eb or vsx_is_cv:
        reasons.append(f"VSX_INDEP_EB_OR_CV({vsx_type})")
    if is_true_flag(row.get("ztf_eclipse_or_triple_flag")):
        reasons.append("ZTF_ECLIPSE_OR_HIERARCHICAL_TRIPLE")
    if period_mismatch:
        reasons.append("INCOMPATIBLE_AST_VS_RV_PERIOD")
    if reasons:
        return {"final_bucket": BUCKET_LUMINOUS_COMP_EB_OR_TRIPLE, "sub_class": sub_class, "veto_reasons": ";".join(reasons)}

    # ----- Bucket 3: GLARE_EXTINCTION_OR_ORBIT_NEEDING_SPECTRA -----
    # Do not silently use a sibling SB1 as the orbit of an astrometric mass.
    if cm == "ORBITAL_M1" and sol_type not in ASTROMETRIC_PRIORITY:
        reasons.append("CHECK_ORBITAL_M1_PROVENANCE")
    if (not math.isfinite(per)) or per <= 0.0:
        reasons.append("MISSING_KEPLERIAN_PERIOD")
    if not math.isfinite(sig):
        reasons.append("MISSING_ORBIT_SIGNIFICANCE")
    if is_poor_astrom:
        reasons.append("ORBITAL_POORLY_CONSTRAINED")
    if is_alt_astrom:
        reasons.append("ORBITAL_ALTERNATIVE")
    if is_true_flag(row.get("fluxratio_b3_marginal")):
        reasons.append("FLUXRATIO_MARGINAL_2_TO_3SIG")
    if is_true_flag(row.get("glare_warn_b3")):
        reasons.append("GLARE_MARGINAL_OR_LUMINOUS_HOST")
    if is_true_flag(row.get("no_extinction_low_b_unconstrained")):
        reasons.append("LOW_LAT_UNMEASURED_EXTINCTION")
    if is_true_flag(row.get("roche_overfill")):
        reasons.append("ROCHE_LOBE_OVERFILL")
    if is_l1_joint_gaia_lpv_only:
        reasons.append("GAIA_DR4_VARI_LPV_JOINT_ORBIT_NEEDING_SPECTRA")
    if is_true_flag(row.get("sb1_missing_wobble_flag")):
        reasons.append("SB1_MISSING_ASTROMETRIC_WOBBLE")
    if cm == "SB1_M1" and math.isfinite(gof) and 5.0 < gof <= 12.0:
        reasons.append(f"SB1_MOD_GOF({gof:.1f})")
    ruwe_v = to_finite_float(row.get("ruwe"))
    if cm == "SB1_M1" and (not is_true_flag(row.get("has_any_astrom_orbit"))) and math.isfinite(ruwe_v) and ruwe_v >= 1.40:
        reasons.append(f"SB1_HIGH_RUWE_TRIPLE_RISK({ruwe_v:.2f})")
    r1_rl1 = to_finite_float(row.get("r1_over_rl1"))
    ztf_np = to_finite_float(row.get("ztf_n_pts"))
    ell_amp = to_finite_float(row.get("ztf_forced_ellip_amp_mag"))
    if (
        cm == "SB1_M1"
        and math.isfinite(r1_rl1)
        and r1_rl1 >= 0.45
        and math.isfinite(ztf_np)
        and ztf_np >= 80
        and (not is_true_flag(row.get("ztf_forced_match_flag")))
        and (not math.isfinite(ell_amp) or ell_amp < 0.015)
    ):
        reasons.append("SB1_MISSING_TIDAL_ELLIPSOIDAL_IN_ZTF")
    if (
        cm == "SB1_M1"
        and math.isfinite(rvs_rng)
        and math.isfinite(k1_g)
        and k1_g > 0.0
        and 2.5 * (2.0 * k1_g) < rvs_rng <= 3.0 * (2.0 * k1_g)
    ):
        reasons.append("SB1_EXCESS_RVS_SCATTER")
    if cm == "SB1_M1" and vsx_prov == "VSX_GAIA_AUTO" and bool(_VSX_NON_EB_RE.match(vsx_type)):
        reasons.append(f"VSX_GAIA_AUTO_PULSATOR_CAUTION({vsx_type})")
    if rvs_def == "MODERATE_B3":
        reasons.append("ORBITAL_M1_RVS_SCATTER_DEFICIT_MODERATE")
    if k_status == "RV_DEFICIT_LUMINOUS_PAIR_RISK":
        reasons.append("K1_OVER_K0_RV_DEFICIT")
    if cm != "SB1_M1" and math.isfinite(sig) and 5.0 <= sig < 8.0:
        reasons.append(f"ASTROM_MOD_SIG({sig:.1f})")
    if cm != "SB1_M1" and math.isfinite(gof) and 5.0 < gof <= 12.0:
        reasons.append(f"ASTROM_MOD_GOF({gof:.1f})")
    if (not math.isfinite(plx_snr)) or plx_snr < 3.0:
        reasons.append("PARALLAX_SNR_LT_3")
    if vsx_is_non_eb:
        reasons.append(f"VSX_INDEP_PULSATOR_OR_ROT({vsx_type})")
    if str(row.get("halo_class", "") or "") == "GAIA_NEIGHBOR_BLEND_2P5ARC":
        reasons.append("CLOSE_DR3_BLEND_2P5ARC")
    if is_true_flag(row.get("ztf_lpv_or_strong_var_flag")):
        reasons.append("ZTF_STRONG_NON_ECLIPSE_VAR")
    if reasons:
        return {"final_bucket": BUCKET_GLARE_OR_QUALITY_NEEDING_SPECTRA, "sub_class": sub_class, "veto_reasons": ";".join(reasons)}

    # ----- Bucket 1 vs Bucket 2 -----
    ztf_n = int(to_finite_float(row.get("ztf_n_pts")) if math.isfinite(to_finite_float(row.get("ztf_n_pts"))) else 0)
    dec_deg = to_finite_float(row.get("dec"))
    g_mag = to_finite_float(row.get("phot_g_mean_mag"))
    if ztf_n >= 12 and math.isfinite(dec_deg) and dec_deg > -28.0 and math.isfinite(g_mag) and g_mag >= 12.5:
        return {
            "final_bucket": BUCKET_CLEAN_ZTF_AND_GLARE_VETTED,
            "sub_class": sub_class,
            "veto_reasons": "CLEAN_ZTF_AND_GLARE_VETTED",
        }
    # Keep the existing bucket contract and distinguish missing coverage in the reason.
    note = "CLEAN_SOUTH_OR_BRIGHT_NO_UNSAT_ZTF"
    if not (math.isfinite(dec_deg) and math.isfinite(g_mag)):
        note = "CLEAN_ZTF_ELIGIBILITY_UNKNOWN"
    elif dec_deg > -28.0 and g_mag >= 12.5:
        note = "CLEAN_ZTF_ELIGIBLE_FEWER_THAN_12_POINTS"
    return {
        "final_bucket": BUCKET_CLEAN_SOUTH_OR_BRIGHT,
        "sub_class": sub_class,
        "veto_reasons": note,
    }
