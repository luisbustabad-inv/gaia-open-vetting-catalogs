"""Core astrophysics, anti-trap math & 5-bucket classifier for Color #24 (Gaia DR4 Multiple Orbits).

Audits 100% of Gaia DR4 solved triple & multiple-star orbits across:
- ``gaiadr4.nss_multiple_orbits`` (16,681 rows / 16,535 unique ``source_id``s)
- ``gaiadr4.nss_multiple_orbits_supp`` (1,153 rows / 1,153 unique ``source_id``s)
- ``gaiadr4.rv_constrained_multiple_systems`` (165 rows / 89 unique ``source_id``s)

Imports audited ``gaia_vetting`` (v1.1.0) primitives directly and implements all 7
live-verified Trap #24 guards:
- ``[Trap #24A]`` Canonical ``p_in_d <= p_out_d`` ordering in double-Keplerian triples
  (fixes ``962/1,102 = 87.3%`` inverted ``period >= period2`` in ``OrbitalAlternativeMultiple``),
  swapping all paired orbital elements atomically and recording ``period_order_swapped``.
- ``[Trap #24B]`` Separates ``PulsationSB1`` (256) & ``PulsationTrendSB1`` (21) from true
  3-body triples; never applies Mardling-Aarseth stability to radial pulsators.
- ``[Trap #24C]`` Deterministic unique ``solution_uid`` (because DR4 ``solution_id`` is a
  global batch constant across rows).
- ``[Trap #24D]`` Exact unit conversions for ``rv_constrained_multiple_systems``
  (radians -> degrees, m/s -> km/s, M_Jup -> M_sun) and non-duplication of ``p_rv1 ~= period1``.
- ``[Trap #24E]`` Optimizer box-boundary pinning detection (``50,000 d`` / ``1.0 d`` / ``e >= 0.99``)
  and ``in_gaia_source = False`` orphan rescue.
- ``[Trap #24F]`` Exact 2-branch 3D astrometric mutual inclination ``I_mut`` (Kozai-Lidov
  ``39.2315..140.7685 deg``) and Mardling & Aarseth (2001) stability criterion.
- ``[Trap #24G]`` Substellar multi-planet regime separation: Gladman (1993) Mutual Hill
  separation & apastron-periastron clearance for ``rv_constrained_multiple_systems``
  with ``m2 < 0.08 M_sun`` and ``m3 < 0.08 M_sun`` (avoiding false MA01 ``q_out = 0.5`` vetoes).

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

# 5 mutually exclusive vetting buckets for Color #24.
BUCKET_CLEAN_DOUBLE_ORBIT_TRIPLE = "CLEAN_DOUBLE_ORBIT_HIERARCHICAL_TRIPLE"
BUCKET_CLEAN_ORBIT_TREND_OR_MULTIPLANET = "CLEAN_ORBIT_PLUS_OUTER_TREND_OR_MULTIPLANET"
BUCKET_SUPP_MARGINAL_OR_CROWDED = "SUPPLEMENTARY_MARGINAL_STABILITY_OR_CROWDED_CANDIDATE"
BUCKET_PULSATOR_OR_VARIABILITY = "PULSATOR_IN_BINARY_OR_VARIABILITY_DOMINATED"
BUCKET_DYNAMICAL_IMPOSTOR_SPURIOUS_PINNED_VIM = "DYNAMICAL_IMPOSTOR_SPURIOUS_PINNED_OR_VIM"

ALL_BUCKETS: tuple[str, ...] = (
    BUCKET_CLEAN_DOUBLE_ORBIT_TRIPLE,
    BUCKET_CLEAN_ORBIT_TREND_OR_MULTIPLANET,
    BUCKET_SUPP_MARGINAL_OR_CROWDED,
    BUCKET_PULSATOR_OR_VARIABILITY,
    BUCKET_DYNAMICAL_IMPOSTOR_SPURIOUS_PINNED_VIM,
)

# Architecture families.
ARCH_DOUBLE_KEPLERIAN_TRIPLE = "DOUBLE_KEPLERIAN_TRIPLE"
ARCH_KEPLERIAN_PLUS_OUTER_TREND = "KEPLERIAN_PLUS_OUTER_TREND_TRIPLE"
ARCH_RV_CONSTRAINED_MULTIPLANET = "RV_CONSTRAINED_SINGLE_ASTROM_IN_MULTIPLANET"
ARCH_PULSATOR_PLUS_BINARY_OR_TREND = "PULSATOR_PLUS_BINARY_OR_TREND"

# Physical & numerical constants.
MJUP_PER_MSUN = 1047.5655146  # IAU 2015 nominal solar/jovian mass ratio
F_MASS_PREFACTOR = 1.036149e-7  # M_sun for P in days, K in km/s
KOZAI_LIDOV_CRIT_DEG = math.degrees(math.acos(math.sqrt(3.0 / 5.0)))  # 39.23152 deg
KOZAI_LIDOV_HIGH_DEG = 180.0 - KOZAI_LIDOV_CRIT_DEG  # 140.76848 deg
V_TANGENTIAL_CONST = 4.74047  # km/s for mu in arcsec/yr, d in pc
G_CONST_AU_KMS_MSUN = 887.128  # G * M_sun in AU * (km/s)^2 -> v_esc = sqrt(2 * 887.128 * M / s_au)
E_BPRP_OVER_AG = 0.506

# VSX classification regexes (applied strictly to VSX_INDEPENDENT).
_VSX_ECLIPSER_RE = re.compile(r"^(?:EA|EB|EW|EC|E|ED|ESD|EL|EP)(?:[:/+]|$)", re.IGNORECASE)
_VSX_CLASSICAL_OR_LONG_PULSATOR_RE = re.compile(
    r"^(?:CEP|DCEP|DCEPS|CWA|CWB|CW|BLHER|RR|RRAB|RRC|RRD|M|SR|SRA|SRB|SRC|SRD|SRS|L|LB|LC|LPV|MIRA|RV|RVA|RVB)(?:[:/+]|$)",
    re.IGNORECASE,
)
_VSX_SHORT_PULSATOR_RE = re.compile(
    r"^(?:DSCT|HADS|SXPHE|BCEP)(?:[:/+]|$)",
    re.IGNORECASE,
)
_VSX_PULSATOR_RE = re.compile(
    r"^(?:CEP|DCEP|DCEPS|CWA|CWB|CW|BLHER|RR|RRAB|RRC|RRD|M|SR|SRA|SRB|SRC|SRD|SRS|L|LB|LC|LPV|MIRA|RV|RVA|RVB|DSCT|HADS|SXPHE|BCEP)(?:[:/+]|$)",
    re.IGNORECASE,
)
_VSX_LPV_RE = re.compile(r"^(?:M|SR|SRA|SRB|SRC|SRD|SRS|L|LB|LC|LPV|MIRA|RV|RVA|RVB)(?:[:/+]|$)", re.IGNORECASE)
_VSX_CV_RE = re.compile(r"^(?:CV|UG|UGSU|UGSS|UGZ|NL|AM|DQ|EA/WD|NA|NB|NC|NR)(?:[:/+]|$)", re.IGNORECASE)

DOUBLE_ORBIT_TYPES: frozenset[str] = frozenset({
    "OrbitalAlternativeMultiple",
    "SB1SB1",
    "SB2SB1",
    "OrbitalAlternativeMultipleExtRvConstrained",
})
TREND_ORBIT_TYPES: frozenset[str] = frozenset({
    "OrbitalAlternativeAcceleration",
    "OrbitalAlternativeJerk",
    "SB1TrendSB1",
    "SB2TrendSB1",
    "OrbitalAlternativeAccelerationExtRvConstrained",
    "OrbitalAlternativeJerkExtRvConstrained",
})
PULSATION_TYPES: frozenset[str] = frozenset({
    "PulsationSB1",
    "PulsationTrendSB1",
})


def thiele_innes_to_campbell(
    a_ti: Any,
    b_ti: Any,
    f_ti: Any,
    g_ti: Any,
) -> tuple[float, float]:
    """Invert Thiele-Innes elements (mas) to Campbell ``(a0_mas, inc_deg)``."""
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
    cos_i = float(np.clip(v / a2, -1.0, 1.0))
    return float(a0), float(math.degrees(math.acos(cos_i)))


def _sym_err(ep: Any, em: Any) -> float:
    p = to_finite_float(ep)
    m = to_finite_float(em)
    if math.isfinite(p) and math.isfinite(m):
        return float(0.5 * (abs(p) + abs(m)))
    if math.isfinite(p):
        return float(abs(p))
    if math.isfinite(m):
        return float(abs(m))
    return float("nan")


def _rad_to_deg(val: Any) -> float:
    v = to_finite_float(val)
    return float(math.degrees(v)) if math.isfinite(v) else float("nan")


def _compute_sb_mass_function(period_d: float, k_km_s: float, ecc: float) -> float:
    p = to_finite_float(period_d)
    k = to_finite_float(k_km_s)
    e = to_finite_float(ecc)
    if not (math.isfinite(p) and p > 0.0 and math.isfinite(k) and k >= 0.0):
        return float("nan")
    ec = float(np.clip(e if math.isfinite(e) else 0.0, 0.0, 0.999))
    return float(F_MASS_PREFACTOR * p * (k ** 3) * ((1.0 - ec * ec) ** 1.5))


def _orbit_from_nss_multiple(row: dict[str, Any], suffix: str) -> dict[str, Any]:
    """Extract one orbit dict from ``nss_multiple_orbits`` (suffix '' or '2')."""
    a0 = to_finite_float(row.get(f"semi_major_axis{suffix}"))
    a0_err = to_finite_float(row.get(f"semi_major_axis{suffix}_error"))
    inc = to_finite_float(row.get(f"inclination{suffix}"))
    inc_err = to_finite_float(row.get(f"inclination{suffix}_error"))
    ti_a = to_finite_float(row.get(f"a_thiele_innes{suffix}"))
    ti_b = to_finite_float(row.get(f"b_thiele_innes{suffix}"))
    ti_f = to_finite_float(row.get(f"f_thiele_innes{suffix}"))
    ti_g = to_finite_float(row.get(f"g_thiele_innes{suffix}"))
    if (not math.isfinite(a0) or not math.isfinite(inc)) and all(math.isfinite(v) for v in (ti_a, ti_b, ti_f, ti_g)):
        a_fb, i_fb = thiele_innes_to_campbell(ti_a, ti_b, ti_f, ti_g)
        if not math.isfinite(a0):
            a0 = a_fb
        if not math.isfinite(inc):
            inc = i_fb
    # Note: arg_periastron2 has ESA metadata typo unit=km.s**-1; values are degrees [0, 360).
    k2 = to_finite_float(row.get("semi_amplitude_secondary")) if suffix == "" else float("nan")
    k2_err = to_finite_float(row.get("semi_amplitude_secondary_error")) if suffix == "" else float("nan")
    return {
        "period_d": to_finite_float(row.get(f"period{suffix}")),
        "period_err_d": to_finite_float(row.get(f"period{suffix}_error")),
        "ecc": to_finite_float(row.get(f"eccentricity{suffix}")),
        "ecc_err": to_finite_float(row.get(f"eccentricity{suffix}_error")),
        "a0_mas": a0,
        "a0_err_mas": a0_err,
        "inc_deg": inc,
        "inc_err_deg": inc_err,
        "arg_peri_deg": to_finite_float(row.get(f"arg_periastron{suffix}")),
        "node_deg": to_finite_float(row.get(f"pos_ascending_node{suffix}")),
        "node_err_deg": to_finite_float(row.get(f"pos_ascending_node{suffix}_error")),
        "k1_km_s": to_finite_float(row.get(f"semi_amplitude_primary{suffix}")),
        "k1_err_km_s": to_finite_float(row.get(f"semi_amplitude_primary{suffix}_error")),
        "k2_km_s": k2,
        "k2_err_km_s": k2_err,
        "bootstrap_prob": to_finite_float(row.get(f"bootstrap_probability{suffix}")),
        "ti_a": ti_a,
        "ti_b": ti_b,
        "ti_f": ti_f,
        "ti_g": ti_g,
    }


def _orbit_from_rvcm(row: dict[str, Any], idx: str) -> dict[str, Any]:
    """Extract one orbit dict from ``rv_constrained_multiple_systems`` (idx '1' or '2').

    Converts radians -> degrees (``[Trap #23D]``) and leaves ``k1_km_s`` NaN here
    (since ``k_rv1`` is an RV prior in m/s tied to orbit 1, handled separately).
    """
    a0 = to_finite_float(row.get(f"semi_major_axis{idx}"))
    a0_err = _sym_err(row.get(f"semi_major_axis{idx}_error_p"), row.get(f"semi_major_axis{idx}_error_m"))
    inc = _rad_to_deg(row.get(f"inclination{idx}"))
    inc_err = _rad_to_deg(_sym_err(row.get(f"inclination{idx}_error_p"), row.get(f"inclination{idx}_error_m")))
    ti_a = to_finite_float(row.get(f"a_thiele_innes{idx}"))
    ti_b = to_finite_float(row.get(f"b_thiele_innes{idx}"))
    ti_f = to_finite_float(row.get(f"f_thiele_innes{idx}"))
    ti_g = to_finite_float(row.get(f"g_thiele_innes{idx}"))
    if (not math.isfinite(a0) or not math.isfinite(inc)) and all(math.isfinite(v) for v in (ti_a, ti_b, ti_f, ti_g)):
        a_fb, i_fb = thiele_innes_to_campbell(ti_a, ti_b, ti_f, ti_g)
        if not math.isfinite(a0):
            a0 = a_fb
        if not math.isfinite(inc):
            inc = i_fb
    # RV prior semi-amplitude (m/s -> km/s) strictly for orbit 1 when p_rv1 matches period1.
    k1_kms = float("nan")
    k1_err_kms = float("nan")
    if idx == "1":
        krv = to_finite_float(row.get("k_rv1"))
        if math.isfinite(krv):
            k1_kms = krv / 1000.0
            k1_err_kms = _sym_err(row.get("k_rv1_error_p"), row.get("k_rv1_error_m")) / 1000.0
            if not math.isfinite(k1_err_kms):
                k1_err_kms = float("nan")
    return {
        "period_d": to_finite_float(row.get(f"period{idx}")),
        "period_err_d": _sym_err(row.get(f"period{idx}_error_p"), row.get(f"period{idx}_error_m")),
        "ecc": to_finite_float(row.get(f"eccentricity{idx}")),
        "ecc_err": _sym_err(row.get(f"eccentricity{idx}_error_p"), row.get(f"eccentricity{idx}_error_m")),
        "a0_mas": a0,
        "a0_err_mas": a0_err,
        "inc_deg": inc,
        "inc_err_deg": inc_err,
        "arg_peri_deg": _rad_to_deg(row.get(f"argument_periastron{idx}")),
        "node_deg": _rad_to_deg(row.get(f"longitude_node{idx}")),
        "node_err_deg": _rad_to_deg(_sym_err(row.get(f"longitude_node{idx}_error_p"), row.get(f"longitude_node{idx}_error_m"))),
        "k1_km_s": k1_kms,
        "k1_err_km_s": k1_err_kms,
        "k2_km_s": float("nan"),
        "k2_err_km_s": float("nan"),
        "bootstrap_prob": float("nan"),
        "ti_a": ti_a,
        "ti_b": ti_b,
        "ti_f": ti_f,
        "ti_g": ti_g,
    }


def _empty_orbit() -> dict[str, Any]:
    return {
        k: float("nan")
        for k in (
            "period_d", "period_err_d", "ecc", "ecc_err", "a0_mas", "a0_err_mas",
            "inc_deg", "inc_err_deg", "arg_peri_deg", "node_deg", "node_err_deg",
            "k1_km_s", "k1_err_km_s", "k2_km_s", "k2_err_km_s", "bootstrap_prob",
            "ti_a", "ti_b", "ti_f", "ti_g",
        )
    }


def harmonize_multiple_orbit_row(
    row: dict[str, Any],
    *,
    source_table: str,
    sol_rank: int = 0,
    ceph_periods_d: tuple[float, ...] = (),
    rrl_periods_d: tuple[float, ...] = (),
    vsx_period_d: float = float("nan"),
) -> dict[str, Any]:
    """Normalize one row from any of the 3 Gaia DR4 multiple-orbit tables into unified columns."""
    sid = str(row.get("source_id", "") or "").strip()
    solid = str(row.get("solution_id", "") or "").strip() if source_table != "rv_constrained_multiple_systems" else ""
    sol_type = str(row.get("solution_type", "") or "").strip()
    is_supp = source_table == "nss_multiple_orbits_supp"
    is_rvcm = source_table == "rv_constrained_multiple_systems"

    # Classify architecture family (Trap #23B & #23D).
    if sol_type in PULSATION_TYPES:
        arch = ARCH_PULSATOR_PLUS_BINARY_OR_TREND
    elif sol_type in DOUBLE_ORBIT_TYPES:
        arch = ARCH_DOUBLE_KEPLERIAN_TRIPLE
    elif sol_type in TREND_ORBIT_TYPES:
        arch = ARCH_KEPLERIAN_PLUS_OUTER_TREND
    elif is_rvcm:
        arch = ARCH_RV_CONSTRAINED_MULTIPLANET
    else:
        arch = ARCH_KEPLERIAN_PLUS_OUTER_TREND

    is_astrometric = sol_type.startswith("Orbital")

    if is_rvcm:
        o1 = _orbit_from_rvcm(row, "1")
        o2 = _orbit_from_rvcm(row, "2") if math.isfinite(to_finite_float(row.get("period2"))) else _empty_orbit()
        plx = to_finite_float(row.get("parallax"))
        acc_ra = to_finite_float(row.get("accel_ra"))
        acc_ra_e = _sym_err(row.get("accel_ra_error_p"), row.get("accel_ra_error_m"))
        acc_dec = to_finite_float(row.get("accel_dec"))
        acc_dec_e = _sym_err(row.get("accel_dec_error_p"), row.get("accel_dec_error_m"))
        jerk_ra = to_finite_float(row.get("deriv_accel_ra"))
        jerk_ra_e = _sym_err(row.get("deriv_accel_ra_error_p"), row.get("deriv_accel_ra_error_m"))
        jerk_dec = to_finite_float(row.get("deriv_accel_dec"))
        jerk_dec_e = _sym_err(row.get("deriv_accel_dec_error_p"), row.get("deriv_accel_dec_error_m"))
        dv1 = dv1_e = dv2 = dv2_e = float("nan")
        rv_scan_amp_kms = float("nan")
        sig = float("nan")
        gof = float("nan")
        bic = to_finite_float(row.get("fit_bic"))
        rv_n_good = float("nan")
        rv_n_obs = float("nan")
        ast_n_good = float("nan")
        rvcm_m1_msun = to_finite_float(row.get("m1"))
        rvcm_m2_mjup = to_finite_float(row.get("m2_lower"))
        rvcm_m3_mjup = to_finite_float(row.get("m3_lower"))
        rvcm_m2_msun = float(rvcm_m2_mjup / MJUP_PER_MSUN) if math.isfinite(rvcm_m2_mjup) else float("nan")
        rvcm_m3_msun = float(rvcm_m3_mjup / MJUP_PER_MSUN) if math.isfinite(rvcm_m3_mjup) else float("nan")
        rvcm_n_plan = int(to_finite_float(row.get("n_plan"))) if math.isfinite(to_finite_float(row.get("n_plan"))) else 0
        rvcm_name = str(row.get("source_name", "") or "").strip()
        rvcm_prv1_d = to_finite_float(row.get("p_rv1"))
        rvcm_krv1_kms = to_finite_float(row.get("k_rv1")) / 1000.0 if math.isfinite(to_finite_float(row.get("k_rv1"))) else float("nan")
        rvcm_mplan1_mjup = to_finite_float(row.get("m_plan_rv1"))
        rvcm_prv2_d = to_finite_float(row.get("p_rv2"))
    else:
        o1 = _orbit_from_nss_multiple(row, "")
        o2 = _orbit_from_nss_multiple(row, "2") if math.isfinite(to_finite_float(row.get("period2"))) else _empty_orbit()
        plx = to_finite_float(row.get("parallax"))
        acc_ra = to_finite_float(row.get("acceleration_ra"))
        acc_ra_e = to_finite_float(row.get("acceleration_ra_error"))
        acc_dec = to_finite_float(row.get("acceleration_dec"))
        acc_dec_e = to_finite_float(row.get("acceleration_dec_error"))
        jerk_ra = to_finite_float(row.get("derivative_acceleration_ra"))
        jerk_ra_e = to_finite_float(row.get("derivative_acceleration_ra_error"))
        jerk_dec = to_finite_float(row.get("derivative_acceleration_dec"))
        jerk_dec_e = to_finite_float(row.get("derivative_acceleration_dec_error"))
        dv1 = to_finite_float(row.get("first_derivative_velocity"))
        dv1_e = to_finite_float(row.get("first_derivative_velocity_error"))
        dv2 = to_finite_float(row.get("second_derivative_velocity"))
        dv2_e = to_finite_float(row.get("second_derivative_velocity_error"))
        s1 = to_finite_float(row.get("velocity_scan_angle_sine1"))
        c1 = to_finite_float(row.get("velocity_scan_angle_cosine1"))
        s2 = to_finite_float(row.get("velocity_scan_angle_sine2"))
        c2 = to_finite_float(row.get("velocity_scan_angle_cosine2"))
        scan_terms = [v for v in (s1, c1, s2, c2) if math.isfinite(v)]
        rv_scan_amp_kms = float(math.sqrt(sum(v * v for v in scan_terms))) if scan_terms else float("nan")
        sig = to_finite_float(row.get("significance"))
        gof = to_finite_float(row.get("gof"))
        bic = to_finite_float(row.get("bic"))
        rv_n_good = to_finite_float(row.get("rv_n_good_obs_primary"))
        rv_n_obs = to_finite_float(row.get("rv_n_obs_primary"))
        ast_n_good = to_finite_float(row.get("astrometric_n_good_obs_al"))
        rvcm_m1_msun = rvcm_m2_mjup = rvcm_m3_mjup = rvcm_m2_msun = rvcm_m3_msun = float("nan")
        rvcm_n_plan = 0
        rvcm_name = ""
        rvcm_prv1_d = rvcm_krv1_kms = rvcm_mplan1_mjup = rvcm_prv2_d = float("nan")

    # [Trap #23A] Canonicalize (o_in, o_out) so p_in_d <= p_out_d for double-Keplerian triples.
    period_order_swapped = False
    p1 = o1["period_d"]
    p2 = o2["period_d"]
    if arch == ARCH_DOUBLE_KEPLERIAN_TRIPLE and math.isfinite(p1) and math.isfinite(p2) and p1 > p2:
        o_in, o_out = o2, o1
        period_order_swapped = True
    else:
        o_in, o_out = o1, o2

    # [Trap #23B] Separate pulsation vs binary orbital period for PulsationSB1 / PulsationTrendSB1.
    puls_period_d = binary_orb_period_d = float("nan")
    puls_match_src = ""
    if arch == ARCH_PULSATOR_PLUS_BINARY_OR_TREND:
        known_p = [(p, "CEPHEID") for p in ceph_periods_d if math.isfinite(p) and p > 0.0]
        known_p += [(p, "RRLYR") for p in rrl_periods_d if math.isfinite(p) and p > 0.0]
        if math.isfinite(vsx_period_d) and vsx_period_d > 0.0:
            known_p.append((vsx_period_d, "VSX"))
        matched_which = None
        if math.isfinite(p1) and math.isfinite(p2):
            for kp, src in known_p:
                if abs(p1 - kp) / kp <= 0.03:
                    puls_period_d, binary_orb_period_d, puls_match_src, matched_which = p1, p2, src, 1
                    break
                if abs(p2 - kp) / kp <= 0.03:
                    puls_period_d, binary_orb_period_d, puls_match_src, matched_which = p2, p1, src, 2
                    break
            if matched_which is None:
                # Fallback: shorter period in [0.15, 80] d is pulsation; longer is binary orbit.
                p_lo, p_hi = (p1, p2) if p1 <= p2 else (p2, p1)
                if 0.15 <= p_lo <= 80.0:
                    puls_period_d, binary_orb_period_d, puls_match_src = p_lo, p_hi, "HEURISTIC_SHORTER"
                else:
                    puls_period_d, binary_orb_period_d, puls_match_src = p_lo, p_hi, "UNRESOLVED"
        elif math.isfinite(p1):
            puls_period_d, puls_match_src = p1, "PULSATION_TREND_SINGLE_P"

    # Outer acceleration & jerk diagnostics.
    accel_tot = accel_snr = outer_accel_au_yr2 = float("nan")
    if math.isfinite(acc_ra) and math.isfinite(acc_dec):
        accel_tot = float(math.hypot(acc_ra, acc_dec))
        if math.isfinite(acc_ra_e) and math.isfinite(acc_dec_e) and accel_tot > 0.0:
            sig_a = math.sqrt(((acc_ra * acc_ra_e) ** 2 + (acc_dec * acc_dec_e) ** 2) / (accel_tot ** 2))
            accel_snr = float(accel_tot / sig_a) if sig_a > 0.0 else float("nan")
        if math.isfinite(plx) and plx > 0.0:
            outer_accel_au_yr2 = float(accel_tot / plx)

    jerk_tot = jerk_snr = p_out_jerk_est_yr = float("nan")
    if math.isfinite(jerk_ra) and math.isfinite(jerk_dec):
        jerk_tot = float(math.hypot(jerk_ra, jerk_dec))
        if math.isfinite(jerk_ra_e) and math.isfinite(jerk_dec_e) and jerk_tot > 0.0:
            sig_j = math.sqrt(((jerk_ra * jerk_ra_e) ** 2 + (jerk_dec * jerk_dec_e) ** 2) / (jerk_tot ** 2))
            jerk_snr = float(jerk_tot / sig_j) if sig_j > 0.0 else float("nan")
        if math.isfinite(accel_tot) and accel_tot > 0.0 and jerk_tot > 0.0:
            p_out_jerk_est_yr = float(2.0 * math.pi * accel_tot / jerk_tot)

    rv_trend_snr = float("nan")
    snrs_rv = []
    if math.isfinite(dv1) and math.isfinite(dv1_e) and dv1_e > 0.0:
        snrs_rv.append(abs(dv1) / dv1_e)
    if math.isfinite(dv2) and math.isfinite(dv2_e) and dv2_e > 0.0:
        snrs_rv.append(abs(dv2) / dv2_e)
    if snrs_rv:
        rv_trend_snr = float(max(snrs_rv))

    # RVS scan-angle harmonic ratio relative to inner/dominant K1.
    k_ref = o_in["k1_km_s"]
    rv_scan_ratio = float("nan")
    if math.isfinite(rv_scan_amp_kms) and math.isfinite(k_ref) and k_ref > 0.0:
        rv_scan_ratio = float(rv_scan_amp_kms / k_ref)

    # Mass functions.
    f_mass_in = _compute_sb_mass_function(o_in["period_d"], o_in["k1_km_s"], o_in["ecc"]) if not is_astrometric else float("nan")
    f_mass_out = _compute_sb_mass_function(o_out["period_d"], o_out["k1_km_s"], o_out["ecc"]) if not is_astrometric else float("nan")

    # [Trap #23E] Optimizer box-boundary pinning flags.
    p_vals = [v for v in (o_in["period_d"], o_out["period_d"]) if math.isfinite(v)]
    e_vals = [v for v in (o_in["ecc"], o_out["ecc"]) if math.isfinite(v)]
    is_pinned_period = bool(
        any(v >= 49900.0 for v in p_vals)
        or (is_astrometric and any(v <= 1.001 for v in p_vals))
    )
    is_pinned_ecc = bool(any(v >= 0.99 for v in e_vals))

    # Mutual inclination (both node-ambiguity branches) for double-astrometric triples.
    mut = compute_mutual_inclination_branches(
        o_in["inc_deg"], o_in["node_deg"], o_out["inc_deg"], o_out["node_deg"]
    ) if arch == ARCH_DOUBLE_KEPLERIAN_TRIPLE else compute_mutual_inclination_branches(
        float("nan"), float("nan"), float("nan"), float("nan")
    )

    # Trap #24G: Gladman (1993) Mutual Hill stability for substellar 2-planet RV-constrained pairs;
    # Mardling-Aarseth (2001) strictly for stellar/BD DOUBLE_KEPLERIAN_TRIPLE (never PulsationSB1!).
    if arch == ARCH_DOUBLE_KEPLERIAN_TRIPLE:
        is_substellar_rvcm = (
            is_rvcm
            and math.isfinite(rvcm_m1_msun) and rvcm_m1_msun > 0.08
            and math.isfinite(rvcm_m2_msun) and 0.0 < rvcm_m2_msun < 0.08
            and math.isfinite(rvcm_m3_msun) and 0.0 < rvcm_m3_msun < 0.08
        )
        if is_substellar_rvcm:
            stab = evaluate_substellar_multiplanet_hill_stability(
                o_in["period_d"],
                o_out["period_d"],
                o_in["ecc"],
                o_out["ecc"],
                rvcm_m1_msun,
                rvcm_m2_msun,
                rvcm_m3_msun,
            )
        else:
            stab = evaluate_mardling_aarseth_stability(
                o_in["period_d"],
                o_out["period_d"],
                o_out["ecc"],
                o_out["ecc_err"],
                q_out=0.5,
                i_mut_min_deg=mut["i_mut_min_deg"],
                i_mut_max_deg=mut["i_mut_max_deg"],
            )
    else:
        stab = {
            "p_out_over_p_in": float("nan"),
            "p_ratio_crit_coplanar": float("nan"),
            "p_ratio_crit_min_1sigma": float("nan"),
            "stability_ratio_coplanar": float("nan"),
            "delta_hill_mut": float("nan"),
            "peri_out_over_apo_in": float("nan"),
            "stability_verdict": "NOT_APPLICABLE",
        }

    # Verify p_rv1 prior matches period1 (Trap #23D documentation check).
    rvcm_prv1_matches_p1 = bool(
        is_rvcm
        and math.isfinite(rvcm_prv1_d)
        and math.isfinite(o1["period_d"])
        and rvcm_prv1_d > 0.0
        and abs(o1["period_d"] - rvcm_prv1_d) / rvcm_prv1_d <= 0.05
    )

    return {
        "solution_uid": f"{source_table}:{sid}:{sol_rank}",
        "source_table": source_table,
        "source_id": sid,
        "solution_id": solid,
        "is_supplementary": is_supp,
        "is_rv_constrained": is_rvcm,
        "solution_type": sol_type,
        "architecture_family": arch,
        "period_order_swapped": period_order_swapped,
        "is_astrometric_multi": is_astrometric,
        "orbit_significance": sig,
        "orbit_gof": gof,
        "orbit_bic": bic,
        "rv_n_good_obs_primary": rv_n_good,
        "rv_n_obs_primary": rv_n_obs,
        "astrometric_n_good_obs_al": ast_n_good,
        "p_in_d": o_in["period_d"],
        "p_in_err_d": o_in["period_err_d"],
        "e_in": o_in["ecc"],
        "e_in_err": o_in["ecc_err"],
        "a0_in_mas": o_in["a0_mas"],
        "a0_in_err_mas": o_in["a0_err_mas"],
        "inc_in_deg": o_in["inc_deg"],
        "inc_in_err_deg": o_in["inc_err_deg"],
        "arg_peri_in_deg": o_in["arg_peri_deg"],
        "node_in_deg": o_in["node_deg"],
        "node_in_err_deg": o_in["node_err_deg"],
        "k1_in_km_s": o_in["k1_km_s"],
        "k1_in_err_km_s": o_in["k1_err_km_s"],
        "k2_in_km_s": o_in["k2_km_s"],
        "k2_in_err_km_s": o_in["k2_err_km_s"],
        "boot_in": o_in["bootstrap_prob"],
        "f_mass_in_msun": f_mass_in,
        "p_out_d": o_out["period_d"],
        "p_out_err_d": o_out["period_err_d"],
        "e_out": o_out["ecc"],
        "e_out_err": o_out["ecc_err"],
        "a0_out_mas": o_out["a0_mas"],
        "a0_out_err_mas": o_out["a0_err_mas"],
        "inc_out_deg": o_out["inc_deg"],
        "inc_out_err_deg": o_out["inc_err_deg"],
        "arg_peri_out_deg": o_out["arg_peri_deg"],
        "node_out_deg": o_out["node_deg"],
        "node_out_err_deg": o_out["node_err_deg"],
        "k1_out_km_s": o_out["k1_km_s"],
        "k1_out_err_km_s": o_out["k1_err_km_s"],
        "boot_out": o_out["bootstrap_prob"],
        "f_mass_out_msun": f_mass_out,
        "puls_period_d": puls_period_d,
        "binary_orb_period_d": binary_orb_period_d,
        "puls_match_src": puls_match_src,
        "accel_tot_mas_yr2": accel_tot,
        "accel_snr": accel_snr,
        "outer_accel_au_yr2": outer_accel_au_yr2,
        "jerk_tot_mas_yr3": jerk_tot,
        "jerk_snr": jerk_snr,
        "p_out_jerk_est_yr": p_out_jerk_est_yr,
        "rv_trend_snr": rv_trend_snr,
        "rv_scan_amp_km_s": rv_scan_amp_kms,
        "rv_scan_over_k1": rv_scan_ratio,
        "is_boundary_pinned_period": is_pinned_period,
        "is_boundary_pinned_ecc": is_pinned_ecc,
        "rvcm_source_name": rvcm_name,
        "rvcm_n_plan": rvcm_n_plan,
        "rvcm_m1_msun": rvcm_m1_msun,
        "rvcm_m2_mjup": rvcm_m2_mjup,
        "rvcm_m2_msun": rvcm_m2_msun,
        "rvcm_m3_mjup": rvcm_m3_mjup,
        "rvcm_m3_msun": rvcm_m3_msun,
        "rvcm_p_rv1_d": rvcm_prv1_d,
        "rvcm_p_rv1_matches_p1": rvcm_prv1_matches_p1,
        "rvcm_k_rv1_km_s": rvcm_krv1_kms,
        "rvcm_m_plan_rv1_mjup": rvcm_mplan1_mjup,
        "rvcm_p_rv2_d": rvcm_prv2_d,
        **mut,
        **stab,
    }


def compute_mutual_inclination_branches(
    inc_in_deg: Any,
    node_in_deg: Any,
    inc_out_deg: Any,
    node_out_deg: Any,
) -> dict[str, Any]:
    """Compute both 3D astrometric node-ambiguity mutual inclination branches & Kozai-Lidov status."""
    vals = [to_finite_float(v) for v in (inc_in_deg, node_in_deg, inc_out_deg, node_out_deg)]
    if not all(math.isfinite(v) for v in vals):
        return {
            "i_mut_branch1_deg": float("nan"),
            "i_mut_branch2_deg": float("nan"),
            "i_mut_min_deg": float("nan"),
            "i_mut_max_deg": float("nan"),
            "kozai_lidov_status": "UNMEASURED",
        }
    i1, n1, i2, n2 = (math.radians(v) for v in vals)
    base = math.cos(i1) * math.cos(i2)
    cross = math.sin(i1) * math.sin(i2) * math.cos(n1 - n2)
    b1 = math.degrees(math.acos(float(np.clip(base + cross, -1.0, 1.0))))
    b2 = math.degrees(math.acos(float(np.clip(base - cross, -1.0, 1.0))))
    imin, imax = min(b1, b2), max(b1, b2)

    def _in_kl(ang: float) -> bool:
        return KOZAI_LIDOV_CRIT_DEG <= ang <= KOZAI_LIDOV_HIGH_DEG

    kl1, kl2 = _in_kl(b1), _in_kl(b2)
    if kl1 and kl2:
        status = "UNAMBIGUOUS_KOZAI_LIDOV"
    elif kl1 or kl2:
        status = "BRANCH_DEPENDENT_KOZAI_LIDOV"
    else:
        status = "UNAMBIGUOUS_NON_KOZAI"
    return {
        "i_mut_branch1_deg": float(b1),
        "i_mut_branch2_deg": float(b2),
        "i_mut_min_deg": float(imin),
        "i_mut_max_deg": float(imax),
        "kozai_lidov_status": status,
    }


def mardling_aarseth_p_ratio_crit(e_out: float, q_out: float = 0.5, i_mut_deg: float = 0.0) -> float:
    """Exact Mardling & Aarseth (2001) critical period ratio ``(P_out / P_in)_crit``."""
    e = float(np.clip(e_out if math.isfinite(e_out) else 0.0, 0.0, 0.99))
    q = max(0.0, float(q_out) if math.isfinite(q_out) else 0.0)
    im = float(np.clip(i_mut_deg if math.isfinite(i_mut_deg) else 0.0, 0.0, 180.0))
    one_m_e = max(1.0 - e, 0.01)
    term_e1 = (2.8 / one_m_e) ** 1.5
    term_q = (1.0 + q) ** 0.10
    term_e2 = ((1.0 + e) / math.sqrt(one_m_e)) ** 0.60
    term_i = (1.0 - 0.3 * im / 180.0) ** 1.5
    return float(term_e1 * term_q * term_e2 * term_i)


def evaluate_mardling_aarseth_stability(
    p_in_d: Any,
    p_out_d: Any,
    e_out: Any,
    e_out_err: Any = 0.0,
    *,
    q_out: float = 0.5,
    i_mut_min_deg: float = float("nan"),
    i_mut_max_deg: float = float("nan"),
) -> dict[str, Any]:
    """Evaluate 3-body dynamical stability with coplanar nominal & conservative 1-sigma bounds."""
    pin = to_finite_float(p_in_d)
    pout = to_finite_float(p_out_d)
    eo = to_finite_float(e_out)
    ee = to_finite_float(e_out_err)
    if not (math.isfinite(pin) and math.isfinite(pout) and pin > 0.0 and pout > 0.0):
        return {
            "p_out_over_p_in": float("nan"),
            "p_ratio_crit_coplanar": float("nan"),
            "p_ratio_crit_min_1sigma": float("nan"),
            "stability_ratio_coplanar": float("nan"),
            "stability_verdict": "UNMEASURED",
        }
    if pout < pin:
        pin, pout = pout, pin
    ratio = float(pout / pin)
    eo_nom = float(np.clip(eo if math.isfinite(eo) else 0.0, 0.0, 0.99))
    eo_lo = float(np.clip(eo_nom - (abs(ee) if math.isfinite(ee) else 0.0), 0.0, 0.99))
    i_max = float(i_mut_max_deg) if math.isfinite(i_mut_max_deg) else 180.0  # retrograde bound if unmeasured

    crit_cop = mardling_aarseth_p_ratio_crit(eo_nom, q_out=q_out, i_mut_deg=0.0)
    crit_min = mardling_aarseth_p_ratio_crit(eo_lo, q_out=0.0, i_mut_deg=i_max)
    stab_ratio = float(ratio / crit_cop) if crit_cop > 0.0 else float("nan")

    near_1_to_1 = abs(ratio - 1.0) < 0.04
    near_2_to_1 = abs(ratio - 2.0) < 0.04
    if near_1_to_1 or near_2_to_1 or ratio < max(3.0, crit_min):
        verdict = "STRICTLY_UNSTABLE_IMPOSTOR"
    elif ratio < crit_cop:
        verdict = "MARGINAL_OR_RETROGRADE_ONLY"
    else:
        verdict = "DYNAMICAL_STABLE_HIERARCHICAL"

    return {
        "p_out_over_p_in": ratio,
        "p_ratio_crit_coplanar": crit_cop,
        "p_ratio_crit_min_1sigma": crit_min,
        "stability_ratio_coplanar": stab_ratio,
        "delta_hill_mut": float("nan"),
        "peri_out_over_apo_in": float("nan"),
        "stability_verdict": verdict,
    }


def evaluate_substellar_multiplanet_hill_stability(
    p_in_d: Any,
    p_out_d: Any,
    e_in: Any,
    e_out: Any,
    m1_msun: Any,
    m2_msun: Any,
    m3_msun: Any,
) -> dict[str, Any]:
    """Trap #24G: Gladman (1993) Mutual Hill separation & orbit-crossing check for substellar 2-planet pairs."""
    pin = to_finite_float(p_in_d)
    pout = to_finite_float(p_out_d)
    ei = float(np.clip(to_finite_float(e_in) if math.isfinite(to_finite_float(e_in)) else 0.0, 0.0, 0.99))
    eo = float(np.clip(to_finite_float(e_out) if math.isfinite(to_finite_float(e_out)) else 0.0, 0.0, 0.99))
    m1 = to_finite_float(m1_msun)
    m2 = to_finite_float(m2_msun)
    m3 = to_finite_float(m3_msun)
    if not (
        math.isfinite(pin) and math.isfinite(pout) and pin > 0.0 and pout > 0.0
        and math.isfinite(m1) and m1 > 0.0 and math.isfinite(m2) and m2 > 0.0 and math.isfinite(m3) and m3 > 0.0
    ):
        return {
            "p_out_over_p_in": float("nan"),
            "p_ratio_crit_coplanar": float("nan"),
            "p_ratio_crit_min_1sigma": float("nan"),
            "stability_ratio_coplanar": float("nan"),
            "delta_hill_mut": float("nan"),
            "peri_out_over_apo_in": float("nan"),
            "stability_verdict": "UNMEASURED",
        }
    if pout < pin:
        pin, pout = pout, pin
        ei, eo = eo, ei
    ratio = float(pout / pin)
    ar = ratio ** (2.0 / 3.0)
    rh_frac = 0.5 * (1.0 + ar) * (((m2 + m3) / (3.0 * m1)) ** (1.0 / 3.0))
    delta_hill = float((ar - 1.0) / rh_frac) if rh_frac > 0.0 else float("nan")
    peri_over_apo = float((ar * (1.0 - eo)) / max(1.0 + ei, 1e-6))
    crit_hill = 2.0 * math.sqrt(3.0)
    if abs(ratio - 1.0) < 0.04:
        verdict = "STRICTLY_UNSTABLE_IMPOSTOR"
    elif math.isfinite(delta_hill) and delta_hill >= crit_hill and peri_over_apo >= 1.0:
        verdict = "DYNAMICAL_STABLE_HIERARCHICAL"
    else:
        verdict = "MARGINAL_OR_RESONANT_MULTIPLANET"
    return {
        "p_out_over_p_in": ratio,
        "p_ratio_crit_coplanar": float("nan"),
        "p_ratio_crit_min_1sigma": float("nan"),
        "stability_ratio_coplanar": float(delta_hill / crit_hill) if math.isfinite(delta_hill) else float("nan"),
        "delta_hill_mut": delta_hill,
        "peri_out_over_apo_in": peri_over_apo,
        "stability_verdict": verdict,
    }


def classify_wide_companion_kinematics(
    s_au: Any,
    dv_kms: Any,
    *,
    total_mass_msun: float = 2.5,
) -> dict[str, Any]:
    """Classify wide companion kinematics relative to reference escape speed."""
    sa = to_finite_float(s_au)
    dv = to_finite_float(dv_kms)
    if not (math.isfinite(sa) and sa > 0.0 and math.isfinite(dv) and dv >= 0.0):
        return {
            "bound_wide_v_esc_kms": float("nan"),
            "bound_wide_dv_over_vesc": float("nan"),
            "wide_companion_kinematic_tier": "NONE",
        }
    v_esc = math.sqrt(2.0 * G_CONST_AU_KMS_MSUN * max(total_mass_msun, 0.5) / max(sa, 1.0))
    ratio = float(dv / v_esc) if v_esc > 0.0 else float("nan")
    if not math.isfinite(ratio):
        tier = "NONE"
    elif ratio <= 1.0:
        tier = "STRICT_LE_1X_VESC"
    elif ratio <= 2.0:
        tier = "MODERATE_1X_TO_2X_VESC"
    else:
        tier = "HIGH_DV_GT_2X_VESC"
    return {
        "bound_wide_v_esc_kms": float(v_esc),
        "bound_wide_dv_over_vesc": ratio,
        "wide_companion_kinematic_tier": tier,
    }


def evaluate_resolved_bound_wide_companion(
    *,
    host_plx_mas: Any,
    host_plx_err_mas: Any,
    host_pmra: Any,
    host_pmdec: Any,
    nb_sep_arcsec: Any,
    nb_plx_mas: Any,
    nb_plx_err_mas: Any,
    nb_pmra: Any,
    nb_pmdec: Any,
    total_mass_msun: float = 2.5,
) -> dict[str, Any]:
    """Test whether a resolved ``2.0..30.0"`` Gaia DR3 neighbor is a wide companion candidate."""
    hp, hpe = to_finite_float(host_plx_mas), to_finite_float(host_plx_err_mas)
    hpr, hpd = to_finite_float(host_pmra), to_finite_float(host_pmdec)
    sep = to_finite_float(nb_sep_arcsec)
    np_, npe = to_finite_float(nb_plx_mas), to_finite_float(nb_plx_err_mas)
    npr, npd = to_finite_float(nb_pmra), to_finite_float(nb_pmdec)

    out = {
        "is_bound_wide_companion": False,
        "wide_proj_sep_au": float("nan"),
        "wide_dv_tan_kms": float("nan"),
        "wide_v_esc_kms": float("nan"),
        "wide_dv_over_vesc": float("nan"),
        "wide_companion_kinematic_tier": "NONE",
        "wide_plx_delta_sigma": float("nan"),
    }
    if not all(math.isfinite(v) for v in (hp, hpe, hpr, hpd, sep, np_, npe, npr, npd)):
        return out
    if not (2.0 <= sep <= 30.0 and hpe > 0.0 and npe > 0.0 and hp >= 2.0):
        return out
    if (hp / hpe) < 5.0 or (np_ / npe) < 5.0:
        return out
    dplx_sig = abs(hp - np_) / math.hypot(hpe, npe)
    s_au = sep * (1000.0 / hp)
    dmu_masyr = math.hypot(hpr - npr, hpd - npd)
    dv_kms = V_TANGENTIAL_CONST * (dmu_masyr / 1000.0) / (hp / 1000.0)
    kin = classify_wide_companion_kinematics(s_au, dv_kms, total_mass_msun=total_mass_msun)
    v_esc = kin["bound_wide_v_esc_kms"]
    is_bound = bool(dplx_sig <= 3.0 and dv_kms <= max(5.0, 2.0 * v_esc))
    out.update({
        "is_bound_wide_companion": is_bound,
        "wide_proj_sep_au": float(s_au),
        "wide_dv_tan_kms": float(dv_kms),
        "wide_v_esc_kms": float(v_esc),
        "wide_dv_over_vesc": kin["bound_wide_dv_over_vesc"],
        "wide_companion_kinematic_tier": kin["wide_companion_kinematic_tier"] if is_bound else "NONE",
        "wide_plx_delta_sigma": float(dplx_sig),
    })
    return out


def evaluate_triple_dark_remnant_and_glare(
    *,
    m2_lower_msun: Any,
    m1_msun: Any,
    m1_lower_msun: Any,
    fluxratio: Any,
    fluxratio_lower: Any,
    fluxratio_upper: Any,
    phot_g_mean_mag: Any,
    bp_rp: Any,
    parallax_mas: Any,
    ag_used: Any = float("nan"),
    ebprp_used: Any = float("nan"),
    teff_ap_k: Any = float("nan"),
    lum_ap_lsun: Any = float("nan"),
    rad_ap_rsun: Any = float("nan"),
    combination_method: str = "",
) -> dict[str, Any]:
    """Screen Gaia ``nss_masses`` ``m2_lower >= 1.2 M_sun`` dark remnants inside triples.

    Computes both single-MS AND equal-mass MS+MS inner-pair Planck glare ratios at 585 & 860 nm.
    """
    m2l = to_finite_float(m2_lower_msun)
    out = {
        "has_dark_remnant_candidate_in_triple": False,
        "dark_even_if_ms_pair": False,
        "triple_dark_f_single_eff": float("nan"),
        "triple_dark_f_pair_eff": float("nan"),
        "triple_dark_fluxratio_snr": float("nan"),
        "triple_dark_glare_verdict": "NO_REMNANT_MASS",
    }
    if not (math.isfinite(m2l) and m2l >= 1.2):
        return out

    # Fluxratio posterior significance check (same logic as c023).
    f_med = to_finite_float(fluxratio)
    f_lo = to_finite_float(fluxratio_lower)
    f_hi = to_finite_float(fluxratio_upper)
    f_sig_lum = False
    f_snr = float("nan")
    if math.isfinite(f_med):
        parts = []
        if math.isfinite(f_lo):
            parts.append(f_med - f_lo)
        if math.isfinite(f_hi) and math.isfinite(f_lo):
            parts.append(0.5 * (f_hi - f_lo))
        sig_l = max(max(parts) if parts else 0.0, 1e-6)
        f_snr = float(f_med / sig_l) if f_med > 0.0 else 0.0
        f_sig_lum = bool(f_med > 0.05 and f_snr >= 3.0)
    out["triple_dark_fluxratio_snr"] = f_snr
    if f_sig_lum:
        out["triple_dark_glare_verdict"] = "VETO_FLUXRATIO_LUMINOUS"
        return out

    plx = to_finite_float(parallax_mas)
    gmag = to_finite_float(phot_g_mean_mag)
    c_obs = to_finite_float(bp_rp)
    ag = to_finite_float(ag_used)
    eb = to_finite_float(ebprp_used)
    has_ext = math.isfinite(ag)
    ag_u = max(0.0, ag) if has_ext else 0.0
    eb_u = max(0.0, eb) if math.isfinite(eb) else (ag_u * E_BPRP_OVER_AG if has_ext else 0.0)
    mg0 = (gmag + 5.0 * math.log10(plx / 100.0) - ag_u) if (math.isfinite(gmag) and math.isfinite(plx) and plx > 0.0) else float("nan")
    bprp0 = (c_obs - eb_u) if math.isfinite(c_obs) else float("nan")

    host_type = "RED_GIANT_OR_SUBGIANT" if (math.isfinite(mg0) and mg0 < 2.8 and math.isfinite(bprp0) and bprp0 >= 0.75) else "MAIN_SEQUENCE"
    if math.isfinite(mg0) and math.isfinite(bprp0) and mg0 >= 9.5 and bprp0 <= 1.2:
        host_type = "WHITE_DWARF"
    elif math.isfinite(mg0) and mg0 <= -2.0:
        host_type = "SUPERGIANT_OR_BRIGHT_GIANT"

    t_ap = to_finite_float(teff_ap_k)
    r_ap = to_finite_float(rad_ap_rsun)
    l_ap = to_finite_float(lum_ap_lsun)
    teff1 = t_ap if (math.isfinite(t_ap) and t_ap >= 2500.0) else estimate_teff_from_bprp0(bprp0, host_type=host_type)
    bc_g = estimate_bc_g_from_teff(teff1)
    if math.isfinite(r_ap) and r_ap > 0.0 and math.isfinite(teff1) and teff1 > 0.0:
        r1 = r_ap
    elif math.isfinite(mg0) and math.isfinite(teff1) and teff1 > 0.0:
        l1 = l_ap if (math.isfinite(l_ap) and l_ap > 0.0) else (10.0 ** (-0.4 * (mg0 + bc_g - 4.74)))
        r1 = math.sqrt(max(l1, 1e-10)) * ((5772.0 / teff1) ** 2)
    else:
        r1 = float("nan")

    if not (math.isfinite(r1) and r1 > 0.0 and math.isfinite(teff1) and teff1 > 0.0):
        out["triple_dark_glare_verdict"] = "UNCONSTRAINED_HOST"
        return out

    _, t_s, r_s = ms_star_params(m2l)
    _, t_p, r_p = ms_star_params(0.5 * m2l)
    rf_s = (r_s / r1) ** 2
    rf_p = 2.0 * ((r_p / r1) ** 2)
    f_s_585 = float(rf_s * planck_brightness_ratio(t_s, teff1, 585.0))
    f_s_860 = float(rf_s * planck_brightness_ratio(t_s, teff1, 860.0))
    f_p_585 = float(rf_p * planck_brightness_ratio(t_p, teff1, 585.0))
    f_p_860 = float(rf_p * planck_brightness_ratio(t_p, teff1, 860.0))

    m1_low = to_finite_float(m1_lower_msun)
    if host_type not in ("WHITE_DWARF",) and math.isfinite(m1_low) and m1_low > 0.1:
        _, t_m1, r_m1 = ms_star_params(m1_low)
        zf_585 = float(((r_s / r_m1) ** 2) * planck_brightness_ratio(t_s, t_m1, 585.0))
        zf_860 = float(((r_s / r_m1) ** 2) * planck_brightness_ratio(t_s, t_m1, 860.0))
        zfp_585 = float(2.0 * ((r_p / r_m1) ** 2) * planck_brightness_ratio(t_p, t_m1, 585.0))
        zfp_860 = float(2.0 * ((r_p / r_m1) ** 2) * planck_brightness_ratio(t_p, t_m1, 860.0))
        f_s_585 = min(f_s_585, zf_585)
        f_s_860 = min(f_s_860, zf_860)
        f_p_585 = min(f_p_585, zfp_585)
        f_p_860 = min(f_p_860, zfp_860)

    cm = str(combination_method or "").strip().upper()
    if cm == "SB1_M1":
        eff_s, eff_p = f_s_860, f_p_860
    else:
        eff_s = max(f_s_585, f_s_860)
        eff_p = max(f_p_585, f_p_860)

    out["triple_dark_f_single_eff"] = eff_s
    out["triple_dark_f_pair_eff"] = eff_p
    if eff_s >= 1.0:
        out["has_dark_remnant_candidate_in_triple"] = True
        if eff_p >= 1.0:
            out["dark_even_if_ms_pair"] = True
            out["triple_dark_glare_verdict"] = "DARK_EVEN_IF_MS_PAIR"
        else:
            out["triple_dark_glare_verdict"] = "DARK_SINGLE_MS_RULED_OUT"
    else:
        out["triple_dark_glare_verdict"] = "VETO_GLARE_LT_1"
    return out


def is_holl23_spurious_astrometric_scanangle(
    sp_sig35: Any,
    sp_red_chi2: Any,
    orbit_sig: Any = float("nan"),
) -> bool:
    """Holl et al. (2023) scan-angle artifact check with Keplerian significance dominance guard."""
    s35 = to_finite_float(sp_sig35)
    rchi2 = to_finite_float(sp_red_chi2)
    osig = to_finite_float(orbit_sig)
    if not (math.isfinite(s35) and s35 >= 8.0 and math.isfinite(rchi2) and rchi2 <= 25.0):
        return False
    return (not math.isfinite(osig)) or (s35 >= 0.85 * osig) or (rchi2 <= 5.0)


def check_period_commensurability(p_ztf_d: Any, p_gaia_d: Any, *, tol: float = 0.02) -> bool:
    """Return True if ``p_ztf_d`` matches ``p_gaia_d`` at 1x, 2x, or 0.5x within relative ``tol``."""
    pz = to_finite_float(p_ztf_d)
    pg = to_finite_float(p_gaia_d)
    if not (math.isfinite(pz) and math.isfinite(pg) and pz > 0.0 and pg > 0.0):
        return False
    return any(abs(pz / (k * pg) - 1.0) <= tol for k in (0.5, 1.0, 2.0))


def load_ztf_curve_any(path: Path, ra_deg: float, dec_deg: float) -> pd.DataFrame:
    """Load a SNAD ZTF light curve from EITHER ``.csv`` OR ``.json`` with ``HMJD_UTC -> BJD_TDB``."""
    cols = ["band", "oid", "bjd_tdb", "mag", "magerr"]
    if not path.exists() or path.stat().st_size < 15:
        return pd.DataFrame(columns=cols)
    rows: list[dict[str, Any]] = []
    if path.suffix.lower() == ".json":
        try:
            obj = json.loads(path.read_text(encoding="utf-8"))
        except Exception:
            return pd.DataFrame(columns=cols)
        if not isinstance(obj, dict):
            return pd.DataFrame(columns=cols)
        for oid_k, payload in obj.items():
            if not isinstance(payload, dict):
                continue
            band = str((payload.get("meta") or {}).get("filter", "")).strip().lower()
            for pt in payload.get("lc") or []:
                if not isinstance(pt, dict) or int(pt.get("catflags", 0) or 0) != 0:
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
        df["bjd_tdb"] = hmjd_utc_to_bjd_tdb(mjds, ra_deg, dec_deg)
    except Exception:
        df["bjd_tdb"] = mjds + 2400000.5
    bmap = {"g": "zg", "r": "zr", "i": "zi"}
    df["band"] = df["band"].map(lambda s: bmap.get(s, s))
    return df[cols].sort_values("bjd_tdb").reset_index(drop=True)


def _fit_two_harm_lono(t: np.ndarray, y: np.ndarray, dy: np.ndarray, period_d: float) -> tuple[float, float, float]:
    n = len(t)
    if n < 10 or not math.isfinite(period_d) or period_d <= 0.0:
        return float("nan"), float("nan"), float("nan")
    w = 2.0 * np.pi / period_d
    x_mat = np.column_stack([np.ones(n), np.cos(w * t), np.sin(w * t), np.cos(2.0 * w * t), np.sin(2.0 * w * t)])
    wt = 1.0 / np.clip(dy, 1e-3, None) ** 2
    sw = np.sqrt(wt)
    try:
        beta = np.linalg.lstsq(x_mat * sw[:, None], y * sw, rcond=None)[0]
    except np.linalg.LinAlgError:
        return float("nan"), float("nan"), float("nan")
    y_bar = float(np.sum(wt * y) / np.sum(wt))
    ss_tot = float(np.sum(wt * (y - y_bar) ** 2))
    if ss_tot <= 0.0:
        return 0.0, 0.0, 0.0
    r2_full = float(np.clip(1.0 - float(np.sum(wt * (y - x_mat @ beta) ** 2)) / ss_tot, 0.0, 1.0))
    amp = float(2.0 * math.hypot(float(beta[3]), float(beta[4])))
    nights = np.floor(t - 0.5).astype(np.int64)
    uniq_n = np.unique(nights)
    if len(uniq_n) < 6:
        return r2_full, amp, float("nan")
    oof = np.empty(n, dtype=np.float64)
    for ni in uniq_n:
        tr = nights != ni
        te = ~tr
        if np.sum(tr) < 7:
            oof[te] = y_bar
            continue
        try:
            b_sub = np.linalg.lstsq(x_mat[tr] * sw[tr, None], y[tr] * sw[tr], rcond=None)[0]
            oof[te] = x_mat[te] @ b_sub
        except np.linalg.LinAlgError:
            oof[te] = y_bar
    r2_lono = float(1.0 - float(np.sum(wt * (y - oof) ** 2)) / ss_tot)
    return r2_full, amp, r2_lono


def _median_bin_by_night(t: np.ndarray, y: np.ndarray, dy: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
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


def analyze_ztf_multiple_curve(
    df_lc: pd.DataFrame,
    *,
    p_in_d: float = float("nan"),
    p_out_d: float = float("nan"),
    seed: int = 42,
) -> dict[str, Any]:
    """Unclipped per-OID-aligned ZTF analysis tailored for solved triples & multiples.

    Uses ``-yb_s`` in ``BoxLeastSquares`` to detect dimming dips in positive-magnitude space,
    Trap #14 flat-core veto, ``gaia_vetting v1.1.0`` unbiased Trap #18 permutation test,
    and period commensurability tagging against ``p_in_d`` and ``p_out_d``.
    """
    out: dict[str, Any] = {
        "ztf_n_pts": 0,
        "ztf_n_nights": 0,
        "ztf_baseline_d": float("nan"),
        "ztf_chi2_red_max": float("nan"),
        "ztf_forced_r2_full": float("nan"),
        "ztf_forced_r2_lono": float("nan"),
        "ztf_forced_best_p_d": float("nan"),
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
        "ztf_eclipse_flag": False,
        "ztf_eclipse_class": "NONE",
        "ztf_lpv_or_strong_var_flag": False,
    }
    if df_lc is None or len(df_lc) < 12:
        return out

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

    baseline = float(np.max(t_all) - np.min(t_all))
    out["ztf_n_pts"] = int(len(t_all))
    out["ztf_n_nights"] = int(len(np.unique(np.floor(t_all - 0.5).astype(np.int64))))
    out["ztf_baseline_d"] = baseline

    chi2_max = 0.0
    for b in ("zg", "zr", "zi"):
        m = band_all == b
        if np.sum(m) >= 12:
            yb = y_all[m]
            db = dy_all[m]
            r = np.sort((yb - float(np.median(yb))) / db)
            if len(r) > 6:
                r = r[2:-2]
            chi2_max = max(chi2_max, float(np.mean(r * r)))
    out["ztf_chi2_red_max"] = float(chi2_max)

    # 1. Forced 2-harmonic LONO at (p_in_d, 0.5*p_in_d, 2.0*p_in_d).
    pi = to_finite_float(p_in_d)
    if math.isfinite(pi) and pi > 0.05 and baseline >= 1.1 * pi:
        ft, fy, fe = _median_bin_by_night(t_all, y_all, dy_all) if pi >= 5.0 else (t_all, y_all, dy_all)
        best_lono = -1e9
        best_r2 = best_amp = best_p = float("nan")
        for p_try in (pi, 0.5 * pi, 2.0 * pi):
            if p_try <= 0.04 or baseline < 1.1 * p_try:
                continue
            r2f, amp_e, r2l = _fit_two_harm_lono(ft, fy, fe, p_try)
            if math.isfinite(r2l) and r2l > best_lono:
                best_lono, best_r2, best_amp, best_p = r2l, r2f, amp_e, p_try
        if math.isfinite(best_r2):
            out["ztf_forced_r2_full"] = best_r2
            out["ztf_forced_r2_lono"] = best_lono
            out["ztf_forced_best_p_d"] = best_p
            out["ztf_forced_ellip_amp_mag"] = best_amp
            out["ztf_forced_match_flag"] = bool(best_lono >= 0.35 and chi2_max >= 3.0)

    # 2. Dominant-band blind Lomb-Scargle (nightly-binned).
    counts = {b: int(np.sum(band_all == b)) for b in ("zr", "zg", "zi")}
    best_band = max(counts, key=lambda b: counts[b])
    mb = band_all == best_band
    if int(np.sum(mb)) >= 25 and baseline >= 5.0:
        tb, yb, db = t_all[mb], y_all[mb], dy_all[mb]
        nt, ny, ne = _median_bin_by_night(tb, yb, db)
        if len(nt) >= 15:
            try:
                ls = LombScargle(nt, ny, ne)
                freq, power = ls.autopower(minimum_frequency=max(1.0 / max(baseline, 10.0), 0.001), maximum_frequency=2.0, samples_per_peak=4)
                if len(power) > 0:
                    idx = int(np.argmax(power))
                    p_ls = float(1.0 / freq[idx])
                    pw_ls = float(power[idx])
                    is_al = bool(is_lunar_or_diurnal_alias(np.array([1.0 / p_ls]), tol=0.015)[0])
                    out["ztf_blind_ls_period_d"] = p_ls
                    out["ztf_blind_ls_power"] = pw_ls
                    out["ztf_blind_ls_is_alias"] = is_al
                    if pw_ls >= 0.45 and (not is_al) and chi2_max >= 4.0 and float(np.ptp(ny)) >= 0.35:
                        out["ztf_lpv_or_strong_var_flag"] = True
            except Exception:
                pass

        # 3. Unclipped uniform-frequency + LS-guided fine BLS on positive-mag dimming dips (-yb_s!).
        if chi2_max >= 2.2 and len(tb) >= 30:
            if len(tb) > 800:
                order_mag = np.argsort(yb)
                keep_idx = np.unique(np.concatenate([order_mag[-120:], np.linspace(0, len(tb) - 1, 680, dtype=int)]))
                tb_s, yb_s, db_s = tb[keep_idx], yb[keep_idx], db[keep_idx]
            else:
                tb_s, yb_s, db_s = tb, yb, db
            p_max = min(30.0, 0.4 * baseline)
            if p_max >= 0.6:
                try:
                    durs = np.array([0.04, 0.08, 0.14])
                    med_dy = float(np.median(db_s))
                    bls = BoxLeastSquares(tb_s, -yb_s, dy=np.full_like(db_s, med_dy))
                    # Uniform frequency grid (0.06s) + top blind LS harmonic seeds (1x, 2x, 0.5x) + p_in_d!
                    # Avoids coarse-grid phase smear over 1000-d ZTF baselines.
                    f_grid = np.linspace(1.0 / p_max, 1.0 / 0.30, 8000)
                    cand_p = [1.0 / f_grid]
                    if math.isfinite(out["ztf_blind_ls_period_d"]) and out["ztf_blind_ls_period_d"] > 0.0:
                        pl = out["ztf_blind_ls_period_d"]
                        cand_p.append(np.array([p for p in (0.5 * pl, pl, 2.0 * pl) if 0.30 <= p <= p_max]))
                    if math.isfinite(pi) and 0.30 <= pi <= p_max:
                        cand_p.append(np.array([p for p in (0.5 * pi, pi, 2.0 * pi) if 0.30 <= p <= p_max]))
                    p_eval = np.unique(np.concatenate([c for c in cand_p if len(c) > 0]))
                    res = bls.power(p_eval, durs)
                    idx = int(np.argmax(res.power))
                    pb_c = float(res.period[idx])
                    # Test {pb_c, 2*pb_c, 0.5*pb_c} locally with fine frequency resolution to catch 1x vs 0.5x/2x!
                    best_tuple = None
                    for mult in (1.0, 2.0, 0.5):
                        pm = pb_c * mult
                        if not (0.30 <= pm <= p_max):
                            continue
                        f_c = 1.0 / pm
                        df_w = max(0.002, 2.0 / max(baseline, 100.0))
                        f_lo, f_hi = max(1.0 / p_max, f_c - df_w), min(1.0 / 0.30, f_c + df_w)
                        if f_hi <= f_lo * 1.0001:
                            continue
                        r_loc = bls.power(1.0 / np.linspace(f_lo, f_hi, 120), durs)
                        il = int(np.argmax(r_loc.power))
                        pw_l = float(r_loc.power[il])
                        dp_l = float(r_loc.depth[il])
                        if best_tuple is None or (pw_l > best_tuple[0] * (1.15 if mult == 2.0 else 1.0) and dp_l >= best_tuple[1] * 0.90) or (mult == 2.0 and dp_l > 1.25 * best_tuple[1] and pw_l >= 0.70 * best_tuple[0]):
                            best_tuple = (pw_l, dp_l, float(r_loc.period[il]), float(r_loc.transit_time[il]), float(r_loc.duration[il]))
                    if best_tuple is None:
                        raise ValueError("empty BLS")
                    _, depth_raw, pb, t0b, durb = best_tuple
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
                                is_real_ecl = False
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
                                    is_real_ecl = p_perm <= 0.02
                                else:
                                    is_real_ecl = True
                                if is_real_ecl:
                                    out["ztf_eclipse_flag"] = True
                                    if check_period_commensurability(pb, p_in_d):
                                        out["ztf_eclipse_class"] = "ECLIPSING_INNER_ORBIT_MATCH"
                                    elif check_period_commensurability(pb, p_out_d):
                                        out["ztf_eclipse_class"] = "ECLIPSING_OUTER_ORBIT_MATCH"
                                    else:
                                        out["ztf_eclipse_class"] = "ECLIPSING_EXTRA_PERIOD_QUADRUPLE_OR_BLEND"
                                    ref = refine_ztf_eclipse_full_band(df_lc, pb)
                                    out.update(ref)
                except Exception:
                    pass
    return out


def refine_ztf_eclipse_full_band(
    df_ztf: pd.DataFrame,
    p_init_d: Any,
    *,
    p_puls_d: Any = float("nan"),
) -> dict[str, Any]:
    """Refine a BLS eclipse on the FULL unsubsampled dominant band and check other ZTF bands."""
    res: dict[str, Any] = {
        "ztf_refined_period_d": float("nan"),
        "ztf_full_band_depth_mag": float("nan"),
        "ztf_full_band_n_in": 0,
        "ztf_full_band_n_nights": 0,
        "ztf_other_band_depth_mag": float("nan"),
        "ztf_other_band_n_in": 0,
        "ztf_multiband_confirmed_eclipse": False,
        "ztf_eclipse_vetting_note": "INSUFFICIENT_DATA",
    }
    p0 = to_finite_float(p_init_d)
    if df_ztf is None or len(df_ztf) < 20 or not (math.isfinite(p0) and p0 > 0.25):
        return res
    pp = to_finite_float(p_puls_d)
    is_puls_alias = bool(
        math.isfinite(pp) and pp > 0.0
        and any(abs((1.0 / p0) - ((1.0 / pp) + sgn * 1.0027379)) < 0.005 for sgn in (-1.0, 1.0))
    )
    band_counts = df_ztf["band"].astype(str).value_counts()
    dom_band = "zr" if band_counts.get("zr", 0) >= band_counts.get("zg", 0) else "zg"
    if band_counts.get(dom_band, 0) < 20:
        return res

    # Align per-OID across all ZTF bands using audited gaia_vetting helper.
    df_prep = pd.DataFrame({
        "mjd": df_ztf["bjd_tdb"].to_numpy(dtype=np.float64),
        "mag": df_ztf["mag"].to_numpy(dtype=np.float64),
        "magerr": df_ztf["magerr"].to_numpy(dtype=np.float64),
        "catflags": 0,
        "filtercode": df_ztf["band"].astype(str).to_numpy(),
        "oid": df_ztf["oid"].astype(str).to_numpy(),
    })
    df_al, _ = align_ztf_per_oid(df_prep, min_oid_epochs=3, bands=("zg", "zr", "zi"))
    if len(df_al) < 20:
        return res
    aligned: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
    for b in ("zr", "zg", "zi"):
        sub = df_al.loc[df_al["filtercode"] == b]
        if len(sub) < 4:
            continue
        t_b = sub["mjd"].to_numpy(dtype=np.float64)
        y_b = sub["y_rel"].to_numpy(dtype=np.float64)
        d_b = sub["magerr"].to_numpy(dtype=np.float64)
        ok = np.isfinite(t_b) & np.isfinite(y_b) & np.isfinite(d_b) & (d_b > 0.0)
        if np.sum(ok) >= 4:
            aligned[b] = (t_b[ok], y_b[ok], d_b[ok])
    if dom_band not in aligned:
        return res

    tb, yb, db = aligned[dom_band]
    med_dy = max(float(np.median(db)), 0.01)
    f0 = 1.0 / p0
    f_lo = max(1.0 / max(1.5 * p0, 0.5), f0 - 0.004)
    f_hi = min(1.0 / 0.25, f0 + 0.004)
    if f_hi <= f_lo * 1.00001:
        return res
    p_grid = 1.0 / np.linspace(f_lo, f_hi, 1200)
    d_lo = float(np.clip(0.01 * p0, 0.02, 0.08))
    d_hi = float(np.clip(0.10 * p0, 0.08, 0.30))
    durs = np.unique(np.round(np.linspace(d_lo, max(d_hi, d_lo + 0.01), 6), 4))
    durs = durs[durs < 0.25 * p0]
    if len(durs) == 0:
        durs = np.array([min(0.08, 0.12 * p0)])
    # BoxLeastSquares detects downward dips; negate relative magnitudes so +mag dimming becomes a dip.
    bls = BoxLeastSquares(tb, -yb, dy=np.full_like(yb, med_dy))
    pw = bls.power(p_grid, durs)
    idx = int(np.argmax(pw.power))
    p_ref = float(pw.period[idx])
    t0_ref = float(pw.transit_time[idx])
    dur_ref = float(pw.duration[idx])

    def _window_stats(t_arr: np.ndarray, y_arr: np.ndarray) -> tuple[float, int, int]:
        ph = ((t_arr - t0_ref + 0.5 * p_ref) % p_ref) / p_ref - 0.5
        in_b = np.abs(ph * p_ref) <= 0.5 * dur_ref
        out_b = ~in_b
        nin = int(np.sum(in_b))
        if nin < 2 or int(np.sum(out_b)) < 2:
            return float("nan"), nin, 0
        dep = float(np.median(y_arr[in_b]) - np.median(y_arr[out_b]))
        nn = int(len(np.unique(np.floor(t_arr[in_b] - 0.5).astype(np.int64))))
        return dep, nin, nn

    dep_dom, nin_dom, nn_dom = _window_stats(tb, yb)
    best_other_dep = float("nan")
    best_other_nin = 0
    for b_o in ("zg", "zr", "zi"):
        if b_o == dom_band or b_o not in aligned:
            continue
        dep_o, nin_o, _ = _window_stats(aligned[b_o][0], aligned[b_o][1])
        if nin_o >= 3 and math.isfinite(dep_o) and (not math.isfinite(best_other_dep) or dep_o > best_other_dep):
            best_other_dep = dep_o
            best_other_nin = nin_o

    confirmed = bool(
        (not is_puls_alias)
        and math.isfinite(dep_dom) and dep_dom >= 0.12 and nn_dom >= 3
        and math.isfinite(best_other_dep) and best_other_dep >= 0.10 and best_other_nin >= 3
    )
    if is_puls_alias:
        note = "PULSATION_DIURNAL_ALIAS"
    elif confirmed:
        note = "CONFIRMED_MULTIBAND_ECLIPSE"
    elif math.isfinite(dep_dom) and dep_dom >= 0.12 and nn_dom >= 3 and (not math.isfinite(best_other_dep) or best_other_dep < 0.05):
        note = f"SINGLE_BAND_{dom_band.upper()}_ONLY"
    else:
        note = "WEAK_OR_UNCONFIRMED_IN_FULL_BAND"

    res.update({
        "ztf_refined_period_d": p_ref,
        "ztf_full_band_depth_mag": dep_dom,
        "ztf_full_band_n_in": nin_dom,
        "ztf_full_band_n_nights": nn_dom,
        "ztf_other_band_depth_mag": best_other_dep,
        "ztf_other_band_n_in": best_other_nin,
        "ztf_multiband_confirmed_eclipse": confirmed,
        "ztf_eclipse_vetting_note": note,
    })
    return res


def classify_dr4_multiple_system(row: dict[str, Any]) -> dict[str, Any]:
    """Classify one harmonized Gaia DR4 multiple-orbit row into 1 of 5 exclusive buckets."""
    reasons: list[str] = []
    arch = str(row.get("architecture_family", "") or "").strip()
    is_supp = is_true_flag(row.get("is_supplementary"))
    is_rvcm = is_true_flag(row.get("is_rv_constrained"))
    is_astrom = is_true_flag(row.get("is_astrometric_multi"))
    stab = str(row.get("stability_verdict", "") or "").strip()
    sig = to_finite_float(row.get("orbit_significance"))
    gof = to_finite_float(row.get("orbit_gof"))
    boot_in = to_finite_float(row.get("boot_in"))
    boot_out = to_finite_float(row.get("boot_out"))
    rv_scan_ratio = to_finite_float(row.get("rv_scan_over_k1"))
    sp_sig35 = to_finite_float(row.get("spurious_astro_sig35"))
    sp_rchi2 = to_finite_float(row.get("spurious_astro_red_chi2"))
    spurious_high = (
        is_holl23_spurious_astrometric_scanangle(sp_sig35, sp_rchi2, sig)
        if (math.isfinite(sp_sig35) and math.isfinite(sp_rchi2))
        else is_true_flag(row.get("spurious_scanangle_flag"))
    )
    has_vim = is_true_flag(row.get("has_nss_vim_fl"))
    is_bh_refuted = is_true_flag(row.get("is_bh_table_refuted"))
    is_pinned_p = is_true_flag(row.get("is_boundary_pinned_period"))
    is_pinned_e = is_true_flag(row.get("is_boundary_pinned_ecc"))

    # ----- Bucket 5: DYNAMICAL_IMPOSTOR_SPURIOUS_PINNED_OR_VIM -----
    if is_bh_refuted:
        reasons.append("GAIA_BH_TABLE_REFUTED")
    if has_vim:
        reasons.append("HAS_NSS_VIM_FL_PHOTOCENTER_JITTER")
    if spurious_high:
        reasons.append("HOLL23_SPURIOUS_SCANANGLE_SIG35_GE_8_RED_CHI2_LE_25")
    if is_pinned_p:
        reasons.append("OPTIMIZER_BOUNDARY_PINNED_PERIOD")
    if is_pinned_e:
        reasons.append("OPTIMIZER_BOUNDARY_PINNED_ECC")
    if arch == ARCH_DOUBLE_KEPLERIAN_TRIPLE and stab == "STRICTLY_UNSTABLE_IMPOSTOR":
        reasons.append("MARDLING_AARSETH_STRICTLY_UNSTABLE")
    if (not is_rvcm) and math.isfinite(gof) and gof > 15.0:
        reasons.append(f"HIGH_GOF({gof:.1f})")
    if (not is_rvcm) and math.isfinite(sig) and sig < (5.0 if is_astrom else 8.0):
        reasons.append(f"LOW_SIG({sig:.1f})")
    if (not is_astrom) and (not is_rvcm) and math.isfinite(rv_scan_ratio) and rv_scan_ratio > 0.80:
        reasons.append(f"RVS_SCAN_ANGLE_HARMONIC({rv_scan_ratio:.2f})")
    if reasons:
        return {"final_bucket": BUCKET_DYNAMICAL_IMPOSTOR_SPURIOUS_PINNED_VIM, "veto_reasons": ";".join(reasons)}

    # ----- Bucket 4: PULSATOR_IN_BINARY_OR_VARIABILITY_DOMINATED -----
    vsx_prov = str(row.get("vsx_provenance", "") or "").strip()
    vsx_type = str(row.get("vsx_type", "") or "").strip()
    is_vsx_indep = vsx_prov == "VSX_INDEPENDENT"
    if arch == ARCH_PULSATOR_PLUS_BINARY_OR_TREND:
        reasons.append("DR4_PULSATION_SB1_ARCHITECTURE")
    if is_true_flag(row.get("in_vari_cepheid")):
        reasons.append("GAIA_DR4_VARI_CEPHEID")
    if is_true_flag(row.get("in_vari_rrlyrae")):
        reasons.append("GAIA_DR4_VARI_RRLYRAE")
    if is_true_flag(row.get("in_vari_lpv")) or is_true_flag(row.get("neo_lpv_or_ir_var_flag")):
        reasons.append("LPV_OR_NEOWISE_IR_VAR")
    p_in_d = to_finite_float(row.get("p_in_d"))
    if is_vsx_indep and bool(_VSX_CLASSICAL_OR_LONG_PULSATOR_RE.match(vsx_type)):
        reasons.append(f"VSX_INDEP_PULSATOR({vsx_type})")
    elif is_vsx_indep and bool(_VSX_SHORT_PULSATOR_RE.match(vsx_type)) and ((not math.isfinite(p_in_d)) or p_in_d < 1.5):
        reasons.append(f"VSX_INDEP_PULSATOR({vsx_type})")
    if is_true_flag(row.get("ztf_lpv_or_strong_var_flag")) and (not is_true_flag(row.get("ztf_eclipse_flag"))):
        reasons.append("ZTF_STRONG_NON_ECLIPSE_VAR")
    if reasons:
        return {"final_bucket": BUCKET_PULSATOR_OR_VARIABILITY, "veto_reasons": ";".join(reasons)}

    # ----- Bucket 3: SUPPLEMENTARY_MARGINAL_STABILITY_OR_CROWDED_CANDIDATE -----
    if is_supp:
        reasons.append("SUPPLEMENTARY_DR4_ORBIT_TABLE")
    if arch == ARCH_DOUBLE_KEPLERIAN_TRIPLE and stab == "MARGINAL_OR_RETROGRADE_ONLY":
        reasons.append("MARDLING_AARSETH_MARGINAL_OR_RETROGRADE_ONLY")
    if arch == ARCH_DOUBLE_KEPLERIAN_TRIPLE and stab == "MARGINAL_OR_RESONANT_MULTIPLANET":
        reasons.append("COMPACT_OR_RESONANT_MULTIPLANET_NEEDS_NBODY")
    if str(row.get("halo_class", "") or "") == "GAIA_NEIGHBOR_BLEND_2P5ARC":
        reasons.append("CLOSE_DR3_BLEND_2P5ARC")
    if (not is_astrom) and (not is_rvcm):
        if math.isfinite(boot_in) and boot_in < 0.85:
            reasons.append(f"LOW_BOOTSTRAP_IN({boot_in:.2f})")
        if math.isfinite(boot_out) and boot_out < 0.85:
            reasons.append(f"LOW_BOOTSTRAP_OUT({boot_out:.2f})")
    if (not is_rvcm) and math.isfinite(gof) and 8.0 < gof <= 15.0:
        reasons.append(f"MOD_GOF({gof:.1f})")
    if (not is_rvcm) and is_astrom and math.isfinite(sig) and 5.0 <= sig < 8.0:
        reasons.append(f"MOD_ASTROM_SIG({sig:.1f})")
    if arch == ARCH_KEPLERIAN_PLUS_OUTER_TREND and (not is_rvcm):
        acc_s = to_finite_float(row.get("accel_snr"))
        rvt_s = to_finite_float(row.get("rv_trend_snr"))
        best_tr = max([v for v in (acc_s, rvt_s) if math.isfinite(v)], default=float("nan"))
        if math.isfinite(best_tr) and best_tr < 3.0:
            reasons.append(f"WEAK_OUTER_TREND_SNR({best_tr:.1f})")
    if reasons:
        return {"final_bucket": BUCKET_SUPP_MARGINAL_OR_CROWDED, "veto_reasons": ";".join(reasons)}

    # ----- Bucket 1 vs Bucket 2 -----
    if arch == ARCH_DOUBLE_KEPLERIAN_TRIPLE:
        return {"final_bucket": BUCKET_CLEAN_DOUBLE_ORBIT_TRIPLE, "veto_reasons": "CLEAN_DOUBLE_ORBIT_TRIPLE"}
    return {"final_bucket": BUCKET_CLEAN_ORBIT_TREND_OR_MULTIPLANET, "veto_reasons": "CLEAN_TREND_OR_RVCM_MULTIPLANET"}
