"""Core astrophysics, anti-trap math & blind 5-bucket classifier for Color #25.

Audits 100% of ``gaiadr4.vari_compact_companion`` (N = 6,224 unique all-sky sources,
only 117 / 1.9% overlapping DR3 Color #11) across Gaia DR4 companion tables,
``<=30"`` Gaia DR3 neighbor halos, AllWISE, NEOWISE-R, unclipped dual-band ZTF DR,
and independent AAVSO VSX validation (zero VSX leakage into primary buckets).

Empirically verified Gaia DR4 harmonic tuple ordering across all 6,224 rows:
``harmonic_model_params_{g,bp,rp} = (a1c, a2c, a3c, a1s, a2s, a3s)`` with
``|a2s| < 1e-10`` for 100.00% of sources in G, BP, and RP (t0 aligned to double wave).

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import ast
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
    SIDEREAL_FREQ_INV_DAY,
    SYNODIC_MONTH_D,
    align_ztf_per_oid,
    angular_sep_arcsec,
    bright_side_floored_errors,
    classify_bright_halo_contamination,
    classify_vsx_provenance,
    compute_neowise_visit_metrics,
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

# 5 mutually exclusive blind vetting buckets for Color #25 (zero VSX leakage).
BUCKET_B1_CLEAN_ZTF = "CLEAN_ELLIPSOIDAL_COMPACT_CANDIDATE_ZTF_VETTED"
BUCKET_B2_CLEAN_SOUTH_OR_BRIGHT = "CLEAN_ELLIPSOIDAL_COMPACT_CANDIDATE_SOUTH_OR_BRIGHT"
BUCKET_B3_ECLIPSING_OR_LUMINOUS = "CONTACT_OR_ECLIPSING_BINARY_EW_EA_EB"
BUCKET_B4_PULSATOR_ROTATOR_UNPHYS = "PULSATOR_ROTATOR_OR_UNPHYSICAL_ELLIPSOIDAL"
BUCKET_B5_REFUTED_BLEND_SPURIOUS = "REFUTED_BLEND_HALO_SPURIOUS_ALIAS_OR_FLAT"

ALL_BUCKETS: tuple[str, ...] = (
    BUCKET_B1_CLEAN_ZTF,
    BUCKET_B2_CLEAN_SOUTH_OR_BRIGHT,
    BUCKET_B3_ECLIPSING_OR_LUMINOUS,
    BUCKET_B4_PULSATOR_ROTATOR_UNPHYS,
    BUCKET_B5_REFUTED_BLEND_SPURIOUS,
)

# Sub-tiers for B1/B2 compact candidates based on Gaia modified minimum mass ratio (0.135th pct).
TIER_1A = "TIER1A_BH_NS_Q3SIG_GE_1"
TIER_1B = "TIER1B_NS_WD_Q3SIG_0P5_1"
TIER_1C = "TIER1C_LOW_Q_OR_INCLINED"

# Deterministic dynamical solution priority (excluding EclipsingBinary phot-only solutions).
DYN_PRIORITY: tuple[str, ...] = (
    "EclipsingSpectroSB1",
    "AstroSpectroSB1",
    "Orbital",
    "SB1",
    "SB1ScanAngleK1",
    "SB1ScanAngleK12",
    "OrbitalPoorlyConstrained",
    "OrbitalAlternative",
)

# Physical constants.
E_BPRP_OVER_AG = 0.506
V_TANGENTIAL_CONST = 4.74047
G_CONST_AU_KMS_MSUN = 887.128
RV_K1_PREFACTOR_KMS = 212.908  # K1 [km/s] for M in M_sun, P in d: (2*pi*G/P)^(1/3) * M2*sin(i)/(M1+M2)^(2/3)
WISE_W1_SAT_GUARD_MAG = 7.0  # Trap #20 saturation floor
TIDAL_ALPHA_UPPER = 2.0  # Generous upper bound over Gomel+21 alpha=1.3 for radiative envelopes

# Independent VSX classification regexes (validation benchmark ONLY; NEVER used in classification).
_VSX_ELL_RE = re.compile(r"^(?:ELL|EL)(?:[:/+]|$)", re.IGNORECASE)
_VSX_CV_XB_RE = re.compile(
    r"^(?:CV|UG|UGSU|UGSS|UGZ|UGWZ|NL|AM|DQ|HMXB|LMXB|XB|X|WD|EA/WD|IBWD|NA|NB|NC|NR)(?:[:/+]|$)",
    re.IGNORECASE,
)
_VSX_ECL_RE = re.compile(r"^(?:EW|EA|EB|EC|ED|ESD|E|EP)(?:[:/+]|$)", re.IGNORECASE)
_VSX_PULS_RE = re.compile(
    r"^(?:RR|RRAB|RRC|RRD|DSCT|HADS|SXPHE|GDOR|CEP|DCEP|DCEPS|CWA|CWB|CW|BLHER|BCEP|SPB)(?:[:/+]|$)",
    re.IGNORECASE,
)
_VSX_ROT_LPV_RE = re.compile(
    r"^(?:BY|RS|ROT|ACV|SXARI|FKCOM|ELL/ROT|SR|SRA|SRB|SRC|SRD|SRS|L|LB|LC|LPV|M|MIRA|RV|RVA|RVB)(?:[:/+]|$)",
    re.IGNORECASE,
)


def parse_six_tuple(raw: Any) -> tuple[float, ...]:
    """Parse a Gaia DR4 6-element tuple string like ``'(a1c, a2c, a3c, a1s, a2s, a3s)'``."""
    nan6 = (float("nan"),) * 6
    if raw is None:
        return nan6
    if isinstance(raw, (list, tuple, np.ndarray)):
        vals = [to_finite_float(v) for v in raw]
        return tuple(vals[:6]) if len(vals) >= 6 else nan6
    txt = str(raw).strip()
    if not txt or txt.lower() in ("nan", "null", "none"):
        return nan6
    try:
        parsed = ast.literal_eval(txt)
    except (ValueError, SyntaxError):
        parts = [p.strip() for p in txt.strip("()[]{}").split(",")]
        if len(parts) < 6:
            return nan6
        return tuple(to_finite_float(p) for p in parts[:6])
    if not isinstance(parsed, (list, tuple)) or len(parsed) < 6:
        return nan6
    return tuple(to_finite_float(v) for v in parsed[:6])


def _harmonic_amp_and_err(
    ac: float,
    as_: float,
    eac: float,
    eas: float,
) -> tuple[float, float]:
    """Compute harmonic amplitude ``hypot(ac, as)`` and propagated formal uncertainty."""
    if not (math.isfinite(ac) and math.isfinite(as_)):
        return float("nan"), float("nan")
    amp = math.hypot(ac, as_)
    if amp <= 0.0:
        err = math.hypot(eac, eas) if (math.isfinite(eac) and math.isfinite(eas)) else float("nan")
        return 0.0, float(err)
    if math.isfinite(eac) and math.isfinite(eas) and eac >= 0.0 and eas >= 0.0:
        err = math.sqrt((ac * eac) ** 2 + (as_ * eas) ** 2) / amp
    elif math.isfinite(eac) and eac >= 0.0:
        err = abs(ac / amp) * eac
    elif math.isfinite(eas) and eas >= 0.0:
        err = abs(as_ / amp) * eas
    else:
        err = float("nan")
    return float(amp), float(err)


def parse_gaia_vcc_harmonics(row: dict[str, Any]) -> dict[str, float]:
    """Parse G/BP/RP 3-harmonic Gaia DR4 tuples ``(a1c, a2c, a3c, a1s, a2s, a3s)`` & shape metrics."""
    out: dict[str, float] = {}
    band_coeffs: dict[str, tuple[float, ...]] = {}
    for band in ("g", "bp", "rp"):
        c = parse_six_tuple(row.get(f"harmonic_model_params_{band}"))
        e = parse_six_tuple(row.get(f"harmonic_model_params_{band}_error"))
        band_coeffs[band] = c
        a1c, a2c, a3c, a1s, a2s, a3s = c
        e1c, e2c, e3c, e1s, e2s, e3s = e
        a1, e1 = _harmonic_amp_and_err(a1c, a1s, e1c, e1s)
        a2, e2 = _harmonic_amp_and_err(a2c, a2s, e2c, e2s)
        a3, e3 = _harmonic_amp_and_err(a3c, a3s, e3c, e3s)
        out[f"gaia_a1_{band}"] = a1
        out[f"gaia_a2_{band}"] = a2
        out[f"gaia_a3_{band}"] = a3
        out[f"gaia_a1_{band}_err"] = e1
        out[f"gaia_a2_{band}_err"] = e2
        out[f"gaia_a3_{band}_err"] = e3
        out[f"gaia_a2s_abs_{band}"] = abs(a2s) if math.isfinite(a2s) else float("nan")

    a1g, a2g, a3g = out["gaia_a1_g"], out["gaia_a2_g"], out["gaia_a3_g"]
    out["gaia_a1_over_a2_g"] = float(a1g / a2g) if (math.isfinite(a1g) and math.isfinite(a2g) and a2g > 1e-6) else float("nan")
    out["gaia_a3_over_a2_g"] = float(a3g / a2g) if (math.isfinite(a3g) and math.isfinite(a2g) and a2g > 1e-6) else float("nan")

    # All-sky BP/RP chromaticity of the k=2 double wave (achromatic ~1.0 for pure ellipsoidal).
    a2bp, e2bp = out["gaia_a2_bp"], out["gaia_a2_bp_err"]
    a2rp, e2rp = out["gaia_a2_rp"], out["gaia_a2_rp_err"]
    if math.isfinite(a2bp) and math.isfinite(a2rp) and a2rp > 1e-4:
        ratio = a2bp / a2rp
        if math.isfinite(e2bp) and math.isfinite(e2rp) and a2bp > 0.0:
            r_err = ratio * math.hypot(e2bp / a2bp, e2rp / a2rp)
            csig = (ratio - 1.35) / max(r_err, 1e-5)
        else:
            r_err = float("nan")
            csig = float("nan")
    else:
        ratio = r_err = csig = float("nan")
    out["gaia_amp_bp_over_rp"] = float(ratio) if math.isfinite(ratio) else float("nan")
    out["gaia_amp_bp_over_rp_err"] = float(r_err) if math.isfinite(r_err) else float("nan")
    out["gaia_chromatic_sig"] = float(csig) if math.isfinite(csig) else float("nan")

    # Analytical 3-harmonic light curve evaluation in G on a 200-point grid.
    a1c, a2c, a3c, a1s, a2s, a3s = band_coeffs["g"]
    if all(math.isfinite(v) for v in (a1c, a2c, a3c, a1s, a2s, a3s)):
        pg = np.linspace(0.0, 1.0, 200, endpoint=False)
        ph = 2.0 * np.pi * pg
        ym = (
            a1c * np.cos(ph)
            + a1s * np.sin(ph)
            + a2c * np.cos(2.0 * ph)
            + a2s * np.sin(2.0 * ph)
            + a3c * np.cos(3.0 * ph)
            + a3s * np.sin(3.0 * ph)
        )
        amp_pp = float(np.max(ym) - np.min(ym))
        i_m1 = int(np.argmax(ym))
        opp = np.abs(((pg - pg[i_m1] + 0.5) % 1.0) - 0.5) >= 0.25
        m1 = float(ym[i_m1])
        m2 = float(np.max(ym[opp])) if np.any(opp) else m1
        mdiff = abs(m1 - m2)
        asym = float(mdiff / amp_pp) if amp_pp > 1e-6 else float("nan")
    else:
        amp_pp = mdiff = asym = float("nan")
    out["gaia_amp_pp_g"] = float(amp_pp) if math.isfinite(amp_pp) else float("nan")
    out["gaia_minima_diff_g"] = float(mdiff) if math.isfinite(mdiff) else float("nan")
    out["gaia_minima_asym_frac"] = float(asym) if math.isfinite(asym) else float("nan")
    return out


def is_holl23_spurious_astrometric_scanangle(
    gof: Any,
    significance: Any,
    astro_scanangle_red_chi2: Any = float("nan"),
    astro_scanangle_sig35: Any = float("nan"),
    phot_g_scanangle_sig24: Any = float("nan"),
) -> bool:
    """Flag Holl et al. (2023) scan-angle spurious astrometric or photometric artifacts."""
    sc = to_finite_float(astro_scanangle_red_chi2)
    if math.isfinite(sc) and sc >= 25.0:
        return True
    ps24 = to_finite_float(phot_g_scanangle_sig24)
    if math.isfinite(ps24) and ps24 >= 5.0:
        return True
    s35 = to_finite_float(astro_scanangle_sig35)
    sig = to_finite_float(significance)
    if math.isfinite(s35) and s35 >= 0.8 and math.isfinite(sig) and sig < 12.0:
        return True
    g = to_finite_float(gof)
    if math.isfinite(g) and math.isfinite(sig) and g > 15.0 and sig < 10.0:
        return True
    return False


def evaluate_vcc_host_and_tidal_physics(
    *,
    phot_g: float,
    bp_rp: float,
    parallax_mas: float,
    parallax_error_mas: float,
    ag_est: float,
    teff_ap: float,
    radius_flame: float,
    mass_flame: float,
    m1_nss: float,
    period_vcc_d: float,
    q_med: float,
    q_3sig: float,
    gaia_a2_g: float,
) -> dict[str, Any]:
    """Compute host type, stellar parameters, Roche fill factor & Morris-Naftilan tidal ceiling."""
    g = to_finite_float(phot_g)
    col = to_finite_float(bp_rp)
    plx = to_finite_float(parallax_mas)
    plx_err = to_finite_float(parallax_error_mas)
    ag = to_finite_float(ag_est)
    ag_use = max(0.0, ag) if math.isfinite(ag) else 0.0
    t_ap = to_finite_float(teff_ap)
    r_fl = to_finite_float(radius_flame)
    m_fl = to_finite_float(mass_flame)
    m_n = to_finite_float(m1_nss)
    per = to_finite_float(period_vcc_d)
    qm = to_finite_float(q_med)
    q3 = to_finite_float(q_3sig)
    a2g = to_finite_float(gaia_a2_g)

    plx_snr = float(plx / plx_err) if (math.isfinite(plx) and math.isfinite(plx_err) and plx_err > 0.0) else float("nan")
    mg0 = float(g + 5.0 * math.log10(plx) - 10.0 - ag_use) if (math.isfinite(g) and math.isfinite(plx) and plx > 0.0) else float("nan")
    bprp0 = float(col - E_BPRP_OVER_AG * ag_use) if math.isfinite(col) else float("nan")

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
    if math.isfinite(r_fl) and r_fl > 0.0:
        r1_rsun = r_fl
        r1_source = "FLAME"
    elif math.isfinite(mg0) and math.isfinite(teff1) and teff1 > 0.0:
        l1_bol = float(10.0 ** (-0.4 * (mg0 + bc_g - 4.74)))
        r1_rsun = float(math.sqrt(max(l1_bol, 1e-10)) * ((5772.0 / teff1) ** 2))
        r1_source = "SB_MG0"
    else:
        r1_rsun = float("nan")
        r1_source = "NONE"

    # Estimate primary mass (preferring dynamical NSS m1, then FLAME, then color/type prior).
    if math.isfinite(m_n) and m_n > 0.05:
        m1_est, m1_source = m_n, "NSS_M1"
    elif math.isfinite(m_fl) and m_fl > 0.05:
        m1_est, m1_source = m_fl, "FLAME"
    elif host_type == "WHITE_DWARF":
        m1_est, m1_source = 0.60, "PRIOR_WD"
    elif host_type == "HOT_SUBDWARF":
        m1_est, m1_source = 0.47, "PRIOR_SDB"
    elif host_type == "RED_GIANT_OR_SUBGIANT":
        m1_est, m1_source = 1.50, "PRIOR_RG"
    elif host_type in ("SUPERGIANT_OR_BRIGHT_GIANT", "LUMINOUS_OB_STAR"):
        m1_est, m1_source = 6.00, "PRIOR_LUM"
    elif math.isfinite(mg0):
        # Rough ZAMS mass from M_G0
        if mg0 < 1.5:
            m1_est = 2.2
        elif mg0 < 3.0:
            m1_est = 1.45
        elif mg0 < 4.5:
            m1_est = 1.10
        elif mg0 < 6.0:
            m1_est = 0.90
        elif mg0 < 8.0:
            m1_est = 0.65
        else:
            m1_est = 0.40
        m1_source = "PRIOR_MS_MG0"
    else:
        m1_est, m1_source = 1.00, "PRIOR_SOLAR"

    q_eval_vals = [v for v in (q3, qm, 0.2) if math.isfinite(v) and v > 0.0]
    q_upper = max(max(q_eval_vals), 1.0)
    q_min_eval = max(q3 if math.isfinite(q3) else 0.2, 0.2)

    a_rsun = rl1_rsun = r1_over_rl1 = a2_max_tidal = obs_over_max_tidal = float("nan")
    if math.isfinite(m1_est) and m1_est > 0.0 and math.isfinite(per) and per > 0.0 and math.isfinite(r1_rsun) and r1_rsun > 0.0:
        a_rsun = 4.207 * ((m1_est * (1.0 + q_upper) * (per ** 2)) ** (1.0 / 3.0))
        rl1_rsun = a_rsun * eggleton_roche_lobe_frac(1.0 / q_upper)
        if rl1_rsun > 0.0 and a_rsun > 0.0:
            r1_over_rl1 = r1_rsun / rl1_rsun
            f_eff = min(r1_over_rl1, 1.05)
            r_over_a = (f_eff * rl1_rsun) / a_rsun
            a2_max_tidal = TIDAL_ALPHA_UPPER * q_upper * (r_over_a ** 3)
            if math.isfinite(a2g) and a2_max_tidal > 1e-8:
                obs_over_max_tidal = a2g / a2_max_tidal

    # Trap #25 Roche-lobe overflow veto (contact / W UMa binaries with reliable parallax):
    # A detached star orbiting a dark compact object cannot exceed R1 / RL1 > 1.05.
    roche_lobe_overflow = bool(
        math.isfinite(plx_snr) and plx_snr >= 5.0
        and math.isfinite(r1_over_rl1) and r1_over_rl1 > 1.05
    )

    # Trap #25 unphysical tidal amplitude veto:
    # Any non-degenerate star with reliable parallax whose observed double-wave amplitude
    # (A2_g >= 0.025 mag) exceeds 3x the generous radiative Morris-Naftilan ceiling
    # cannot be driven by pure tidal ellipsoidal distortion (no arbitrary r1/rl1 < 0.25 cap).
    unphysical_tidal = bool(
        host_type in ("MAIN_SEQUENCE", "RED_GIANT_OR_SUBGIANT", "SUPERGIANT_OR_BRIGHT_GIANT", "LUMINOUS_OB_STAR")
        and math.isfinite(plx_snr) and plx_snr >= 5.0
        and math.isfinite(a2_max_tidal) and a2_max_tidal > 0.0
        and math.isfinite(a2g) and a2g >= 0.025
        and a2g > 3.0 * a2_max_tidal
    )

    return {
        "parallax_snr": float(plx_snr) if math.isfinite(plx_snr) else float("nan"),
        "mg0_mag": float(mg0) if math.isfinite(mg0) else float("nan"),
        "bp_rp0_mag": float(bprp0) if math.isfinite(bprp0) else float("nan"),
        "host_type": host_type,
        "teff1_est_k": float(teff1) if math.isfinite(teff1) else float("nan"),
        "r1_est_rsun": float(r1_rsun) if math.isfinite(r1_rsun) else float("nan"),
        "r1_source": r1_source,
        "m1_est_msun": float(m1_est) if math.isfinite(m1_est) else float("nan"),
        "m1_source": m1_source,
        "q_min_eval": float(q_min_eval),
        "q_upper_tidal": float(q_upper),
        "a_vcc_rsun": float(a_rsun) if math.isfinite(a_rsun) else float("nan"),
        "rl1_vcc_rsun": float(rl1_rsun) if math.isfinite(rl1_rsun) else float("nan"),
        "r1_over_rl1_vcc": float(r1_over_rl1) if math.isfinite(r1_over_rl1) else float("nan"),
        "a2_max_tidal_mag": float(a2_max_tidal) if math.isfinite(a2_max_tidal) else float("nan"),
        "obs_over_max_tidal": float(obs_over_max_tidal) if math.isfinite(obs_over_max_tidal) else float("nan"),
        "roche_lobe_overflow": roche_lobe_overflow,
        "unphysical_tidal_amplitude": unphysical_tidal,
    }


def evaluate_rvs_consistency(
    *,
    num_selected_rv: float,
    trimmed_range_rv: float,
    range_rv: float = float("nan"),
    std_dev_over_rms_err_rv: float = float("nan"),
    m1_est_msun: float,
    q_3sig: float,
    period_vcc_d: float,
    in_vari_rv_stats: bool = False,
    radial_velocity_error: float = float("nan"),
    rv_nb_transits: float = float("nan"),
    rv_renormalised_gof: float = float("nan"),
) -> dict[str, Any]:
    """Check whether Gaia DR4 RVS flatness refutes a massive close companion.

    Combines (1) ``gaiadr4.vari_rad_vel_statistics`` (RV-variable subset) and
    (2) ``gaiadr4.gaia_source`` (``radial_velocity_error``, ``rv_nb_transits``,
    ``rv_renormalised_gof``) for sources absent from ``vari_rad_vel_statistics``.
    """
    n_rv = to_finite_float(num_selected_rv)
    span_t = to_finite_float(trimmed_range_rv)
    span_r = to_finite_float(range_rv)
    rv_span = span_t if math.isfinite(span_t) else span_r
    sd_over_err = to_finite_float(std_dev_over_rms_err_rv)
    m1 = to_finite_float(m1_est_msun)
    q3 = to_finite_float(q_3sig)
    per = to_finite_float(period_vcc_d)
    rv_err = to_finite_float(radial_velocity_error)
    rv_ntr = to_finite_float(rv_nb_transits)
    rv_gof = to_finite_float(rv_renormalised_gof)

    expected_2k_i30 = float("nan")
    expected_2k_i60 = float("nan")
    if all(math.isfinite(v) and v > 0.0 for v in (m1, q3, per)):
        m2 = m1 * q3
        k_edge = RV_K1_PREFACTOR_KMS * (m2 / ((m1 + m2) ** (2.0 / 3.0))) * (per ** (-1.0 / 3.0))
        expected_2k_i30 = 2.0 * k_edge * math.sin(math.radians(30.0))
        expected_2k_i60 = 2.0 * k_edge * math.sin(math.radians(60.0))

    rvs_stats_flat = bool(
        math.isfinite(n_rv) and n_rv >= 6.0
        and math.isfinite(rv_span) and rv_span >= 0.0
        and math.isfinite(expected_2k_i30) and expected_2k_i30 >= 60.0
        and rv_span < 0.25 * expected_2k_i30
        and ((not math.isfinite(sd_over_err)) or sd_over_err < 2.5)
    )
    rvs_gaia_source_flat = bool(
        (not bool(in_vari_rv_stats))
        and math.isfinite(rv_ntr) and rv_ntr >= 6.0
        and math.isfinite(rv_err) and 0.0 < rv_err <= 10.0
        and math.isfinite(expected_2k_i30) and expected_2k_i30 >= 60.0
        and rv_err < 0.15 * expected_2k_i30
        and ((not math.isfinite(rv_gof)) or rv_gof < 4.0)
    )
    rvs_flat_refutes = bool(rvs_stats_flat or rvs_gaia_source_flat)
    rvs_flat_source = (
        "VARI_RV_STATS" if rvs_stats_flat
        else ("GAIA_SOURCE_FLAT_RV" if rvs_gaia_source_flat else "NONE")
    )
    return {
        "rvs_expected_2k1_i30_kms": float(expected_2k_i30) if math.isfinite(expected_2k_i30) else float("nan"),
        "rvs_expected_2k1_i60_kms": float(expected_2k_i60) if math.isfinite(expected_2k_i60) else float("nan"),
        "rvs_span_used_kms": float(rv_span) if math.isfinite(rv_span) else float("nan"),
        "rvs_flat_refutes_compact": rvs_flat_refutes,
        "rvs_flat_source": rvs_flat_source,
    }


def classify_period_match(p_cand: float, p_ref: float, tol: float = 0.03) -> str:
    """Compare two periods returning ``EXACT_1X``, ``DOUBLE_2X``, ``HALF_0P5X``, ``HIERARCHICAL_OUTER_TRIPLE``, or ``DISAGREE``."""
    pc = to_finite_float(p_cand)
    pr = to_finite_float(p_ref)
    if not (math.isfinite(pc) and math.isfinite(pr) and pc > 0.0 and pr > 0.0):
        return "NO_MATCH"
    ratio = pc / pr
    if abs(ratio - 1.0) <= tol:
        return "EXACT_1X"
    if abs(ratio - 2.0) <= tol:
        return "DOUBLE_2X"
    if abs(ratio - 0.5) <= tol:
        return "HALF_0P5X"
    if ratio >= 3.0:
        return "HIERARCHICAL_OUTER_TRIPLE"
    if ratio <= 1.0 / 3.0:
        return "SHORTER_SUBPERIOD"
    # Check 1-day / 2-day solar or sidereal beat aliases.
    df = abs(1.0 / pc - 1.0 / pr)
    for k in (1.0, 2.0):
        if abs(df - k) <= 0.03 or abs(df - k * SIDEREAL_FREQ_INV_DAY) <= 0.03:
            return "BEAT_ALIAS_1_2D"
    return "DISAGREE"


def evaluate_nss_dynamical_orbit(
    *,
    nss_dyn_type: str,
    nss_dyn_period_d: float,
    nss_dyn_ecc: float,
    nss_combination_method: str,
    nss_m1: float,
    nss_m1_lower: float,
    nss_m2_lower: float,
    nss_fluxratio: float,
    nss_fluxratio_lower: float,
    nss_fluxratio_upper: float,
    period_vcc_d: float,
    host_type: str,
    mg0_mag: float,
    teff1_est_k: float,
    r1_est_rsun: float,
) -> dict[str, Any]:
    """Evaluate companion dynamical orbit match, unified per-band ZAMS glare & periastron Roche."""
    dtype = str(nss_dyn_type or "").strip()
    pm = classify_period_match(nss_dyn_period_d, period_vcc_d)
    m1_v = to_finite_float(nss_m1)
    m1_low = to_finite_float(nss_m1_lower)
    m2l = to_finite_float(nss_m2_lower)
    fr = to_finite_float(nss_fluxratio)
    fr_low = to_finite_float(nss_fluxratio_lower)
    fr_up = to_finite_float(nss_fluxratio_upper)
    teff1 = to_finite_float(teff1_est_k)
    r1 = to_finite_float(r1_est_rsun)
    mg0 = to_finite_float(mg0_mag)
    ecc_v = to_finite_float(nss_dyn_ecc)
    per_d = to_finite_float(nss_dyn_period_d)

    # fluxratio posterior significance (never veto on NaN; Trap #23).
    fr_sig = float("nan")
    fluxratio_luminous_veto = False
    if math.isfinite(fr) and math.isfinite(fr_low):
        sig_m = max(abs(fr - fr_low), 1e-4)
        fr_sig = fr / sig_m
        if fr_low > 0.15 and fr_sig >= 3.0:
            fluxratio_luminous_veto = True

    f_s_585 = f_s_860 = f_p_585 = f_p_860 = float("nan")
    zams_floor_applied = False
    if math.isfinite(m2l) and m2l > 0.0:
        _, t_s, r_s = ms_star_params(m2l)
        _, t_p, r_p = ms_star_params(0.5 * m2l)
        if math.isfinite(r1) and r1 > 0.0 and math.isfinite(teff1) and teff1 > 0.0:
            rf_s = (r_s / r1) ** 2
            rf_p = 2.0 * ((r_p / r1) ** 2)
            f_s_585 = float(rf_s * planck_brightness_ratio(t_s, teff1, 585.0))
            f_s_860 = float(rf_s * planck_brightness_ratio(t_s, teff1, 860.0))
            f_p_585 = float(rf_p * planck_brightness_ratio(t_p, teff1, 585.0))
            f_p_860 = float(rf_p * planck_brightness_ratio(t_p, teff1, 860.0))

        # Unified per-band ZAMS(m1_lower) host-flux floor for single-MS and MS+MS pair (Trap #23).
        if host_type not in ("WHITE_DWARF", "HOT_SUBDWARF") and math.isfinite(m1_low) and m1_low > 0.1:
            _, t_m1, r_m1 = ms_star_params(m1_low)
            z_s_585 = float(((r_s / r_m1) ** 2) * planck_brightness_ratio(t_s, t_m1, 585.0))
            z_s_860 = float(((r_s / r_m1) ** 2) * planck_brightness_ratio(t_s, t_m1, 860.0))
            z_p_585 = float(2.0 * ((r_p / r_m1) ** 2) * planck_brightness_ratio(t_p, t_m1, 585.0))
            z_p_860 = float(2.0 * ((r_p / r_m1) ** 2) * planck_brightness_ratio(t_p, t_m1, 860.0))
            if (not math.isfinite(f_s_585)) or z_s_585 < f_s_585:
                f_s_585, f_p_585 = z_s_585, z_p_585
                zams_floor_applied = True
            if (not math.isfinite(f_s_860)) or z_s_860 < f_s_860:
                f_s_860, f_p_860 = z_s_860, z_p_860
                zams_floor_applied = True

    cm = str(nss_combination_method or "").strip().upper()
    if cm == "SB1_M1":
        eff_s, eff_p = f_s_860, f_p_860
    else:
        vs = [v for v in (f_s_585, f_s_860) if math.isfinite(v)]
        vp = [v for v in (f_p_585, f_p_860) if math.isfinite(v)]
        eff_s = max(vs) if vs else float("nan")
        eff_p = max(vp) if vp else float("nan")

    is_lum = (host_type in ("SUPERGIANT_OR_BRIGHT_GIANT", "LUMINOUS_OB_STAR")) or (
        math.isfinite(mg0) and mg0 < 0.0 and host_type not in ("WHITE_DWARF", "HOT_SUBDWARF")
    )
    glare_fail = bool(math.isfinite(eff_s) and eff_s < 0.50)
    if is_lum and math.isfinite(eff_s) and eff_s < 1.0:
        glare_fail = True

    # Periastron Roche fill check on the dynamical orbit.
    roche_peri = float("nan")
    roche_peri_warn = False
    if all(math.isfinite(v) and v > 0.0 for v in (m1_v, m2l, per_d, r1)):
        a_dyn = 4.207 * (((m1_v + m2l) * (per_d ** 2)) ** (1.0 / 3.0))
        rl = a_dyn * eggleton_roche_lobe_frac(m1_v / m2l)
        if rl > 0.0:
            rr = r1 / rl
            e_use = max(0.0, min(ecc_v, 0.99)) if math.isfinite(ecc_v) else 0.0
            roche_peri = rr / max(1.0 - e_use, 0.01)
            roche_peri_warn = bool(roche_peri > 1.05)

    return {
        "nss_dyn_period_match": pm,
        "nss_fluxratio_sig": float(fr_sig) if math.isfinite(fr_sig) else float("nan"),
        "nss_fluxratio_luminous_veto": fluxratio_luminous_veto,
        "nss_f_ratio_single_585nm": float(f_s_585) if math.isfinite(f_s_585) else float("nan"),
        "nss_f_ratio_single_860nm": float(f_s_860) if math.isfinite(f_s_860) else float("nan"),
        "nss_f_ratio_pair_585nm": float(f_p_585) if math.isfinite(f_p_585) else float("nan"),
        "nss_f_ratio_pair_860nm": float(f_p_860) if math.isfinite(f_p_860) else float("nan"),
        "nss_f_ratio_eff_single": float(eff_s) if math.isfinite(eff_s) else float("nan"),
        "nss_f_ratio_eff_pair": float(eff_p) if math.isfinite(eff_p) else float("nan"),
        "nss_zams_floor_applied": zams_floor_applied,
        "nss_glare_luminous_veto": glare_fail,
        "nss_roche_periastron": float(roche_peri) if math.isfinite(roche_peri) else float("nan"),
        "nss_roche_periastron_warn": roche_peri_warn,
    }


def evaluate_resolved_bound_wide_companion(
    *,
    target_plx_mas: float,
    target_plx_err_mas: float,
    target_pmra: float,
    target_pmdec: float,
    target_m1_msun: float,
    nbr_sep_arcsec: float,
    nbr_plx_mas: float,
    nbr_plx_err_mas: float,
    nbr_pmra: float,
    nbr_pmdec: float,
    nbr_gmag: float,
) -> dict[str, Any]:
    """Compute physical separation and escape-velocity ratio for a resolved 2–30\" wide companion."""
    empty = {
        "bound_wide_sep_au": float("nan"),
        "bound_wide_dplx_sig": float("nan"),
        "bound_wide_dv_kms": float("nan"),
        "bound_wide_v_esc_kms": float("nan"),
        "bound_wide_dv_over_vesc": float("nan"),
        "wide_companion_kinematic_tier": "NONE",
    }
    sep = to_finite_float(nbr_sep_arcsec)
    if not (math.isfinite(sep) and 2.0 <= sep <= 30.0):
        return empty
    p1, e1 = to_finite_float(target_plx_mas), to_finite_float(target_plx_err_mas)
    p2, e2 = to_finite_float(nbr_plx_mas), to_finite_float(nbr_plx_err_mas)
    if not all(math.isfinite(v) for v in (p1, e1, p2, e2)) or p1 <= 0.1 or e1 <= 0.0 or e2 <= 0.0:
        return empty
    dplx_sig = abs(p1 - p2) / math.hypot(e1, e2)
    if dplx_sig > 3.0:
        return empty

    mu1r, mu1d = to_finite_float(target_pmra), to_finite_float(target_pmdec)
    mu2r, mu2d = to_finite_float(nbr_pmra), to_finite_float(nbr_pmdec)
    if not all(math.isfinite(v) for v in (mu1r, mu1d, mu2r, mu2d)):
        return empty
    d_pc = 1000.0 / p1
    s_au = sep * d_pc
    dmu_arcsec_yr = math.hypot(mu1r - mu2r, mu1d - mu2d) / 1000.0
    dv_kms = V_TANGENTIAL_CONST * dmu_arcsec_yr * d_pc
    m_tot = max(to_finite_float(target_m1_msun) if math.isfinite(to_finite_float(target_m1_msun)) else 1.0, 0.2) + 0.5
    v_esc = math.sqrt(2.0 * G_CONST_AU_KMS_MSUN * m_tot / max(s_au, 1.0))
    ratio = dv_kms / max(v_esc, 1e-4)
    if ratio <= 1.0:
        tier = "BOUND_LE_1X_VESC"
    elif ratio <= 2.0:
        tier = "MARGINAL_1_TO_2X_VESC"
    else:
        tier = "UNBOUND_GT_2X_VESC"
    return {
        "bound_wide_sep_au": float(s_au),
        "bound_wide_dplx_sig": float(dplx_sig),
        "bound_wide_dv_kms": float(dv_kms),
        "bound_wide_v_esc_kms": float(v_esc),
        "bound_wide_dv_over_vesc": float(ratio),
        "wide_companion_kinematic_tier": tier,
    }


_WIDE_TIER_RANK: dict[str, int] = {
    "BOUND_LE_1X_VESC": 0,
    "MARGINAL_1_TO_2X_VESC": 1,
    "UNBOUND_GT_2X_VESC": 2,
    "NONE": 3,
}


def select_best_wide_companion(candidates: list[dict[str, Any]]) -> dict[str, Any]:
    """Select the physically strongest wide-companion match across all 2–30\" neighbors.

    Ranks ``BOUND_LE_1X_VESC`` > ``MARGINAL_1_TO_2X_VESC`` > ``UNBOUND_GT_2X_VESC`` > ``NONE``,
    breaking ties by lowest ``bound_wide_dv_over_vesc`` and then smallest ``bound_wide_sep_au``.
    """
    empty = {
        "bound_wide_sep_au": float("nan"),
        "bound_wide_dplx_sig": float("nan"),
        "bound_wide_dv_kms": float("nan"),
        "bound_wide_v_esc_kms": float("nan"),
        "bound_wide_dv_over_vesc": float("nan"),
        "wide_companion_kinematic_tier": "NONE",
    }
    best: dict[str, Any] | None = None
    best_key: tuple[int, float, float] = (99, float("inf"), float("inf"))
    for cand in candidates:
        tier = str(cand.get("wide_companion_kinematic_tier", "NONE") or "NONE")
        rank = _WIDE_TIER_RANK.get(tier, 3)
        if rank >= 3:
            continue
        dv_r = to_finite_float(cand.get("bound_wide_dv_over_vesc"))
        sep_au = to_finite_float(cand.get("bound_wide_sep_au"))
        key = (
            rank,
            dv_r if math.isfinite(dv_r) else float("inf"),
            sep_au if math.isfinite(sep_au) else float("inf"),
        )
        if key < best_key:
            best_key = key
            best = cand
    return best if best is not None else empty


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


def _count_distinct_nights(t: np.ndarray, gap_d: float = 0.35) -> int:
    if len(t) == 0:
        return 0
    s = np.sort(t)
    return int(1 + np.sum(np.diff(s) > gap_d))


def _fit_4harm_with_cov(
    t: np.ndarray,
    y: np.ndarray,
    dy: np.ndarray,
    period_d: float,
) -> dict[str, float]:
    """Fit weighted 4-harmonic Fourier model with covariance-propagated ``minima_diff_sig``."""
    empty = {
        "r2_harm": 0.0,
        "amp_1": 0.0,
        "amp_2": 0.0,
        "amp_3": 0.0,
        "amp_4": 0.0,
        "a1_over_a2": float("nan"),
        "a4_over_a2": float("nan"),
        "minima_diff_mag": float("nan"),
        "minima_diff_sig": float("nan"),
        "amp_pp_model": 0.0,
        "skewness": float("nan"),
    }
    if len(t) < 16 or not (math.isfinite(period_d) and period_d > 0.0):
        return empty
    w = 1.0 / np.maximum(dy, 1e-4) ** 2
    sw = np.sqrt(w)
    ph = 2.0 * np.pi * (t / period_d)
    cols = [np.ones_like(ph)]
    for k in (1, 2, 3, 4):
        cols.append(np.cos(k * ph))
        cols.append(np.sin(k * ph))
    design = np.column_stack(cols)
    dw = design * sw[:, None]
    yw = y * sw
    try:
        beta, *_ = np.linalg.lstsq(dw, yw, rcond=None)
        xtx = dw.T @ dw
        cov = np.linalg.pinv(xtx)
    except np.linalg.LinAlgError:
        return empty

    resid = y - design @ beta
    dof = max(1, len(t) - design.shape[1])
    chi2_red_fit = float(np.sum(w * resid ** 2) / dof)
    cov_scaled = cov * max(chi2_red_fit, 1.0)

    y_bar = float(np.sum(w * y) / np.sum(w))
    ss_tot = float(np.sum(w * (y - y_bar) ** 2))
    ss_res = float(np.sum(w * resid ** 2))
    r2 = float(max(0.0, 1.0 - ss_res / ss_tot)) if ss_tot > 0.0 else 0.0

    amps = [float(np.hypot(beta[2 * k - 1], beta[2 * k])) for k in (1, 2, 3, 4)]
    a1, a2, a3, a4 = amps

    pg = np.linspace(0.0, 1.0, 200, endpoint=False)
    phg = 2.0 * np.pi * pg
    mat = np.ones((len(pg), 9), dtype=np.float64)
    for k in (1, 2, 3, 4):
        mat[:, 2 * k - 1] = np.cos(k * phg)
        mat[:, 2 * k] = np.sin(k * phg)
    ym = mat @ beta
    amp_pp = float(np.max(ym) - np.min(ym))

    i_m1 = int(np.argmax(ym))
    opp_idx = np.flatnonzero(np.abs(((pg - pg[i_m1] + 0.5) % 1.0) - 0.5) >= 0.25)
    i_m2 = int(opp_idx[int(np.argmax(ym[opp_idx]))]) if len(opp_idx) > 0 else i_m1
    diff_vec = mat[i_m1] - mat[i_m2]
    mdiff = abs(float(ym[i_m1] - ym[i_m2]))
    var_diff = float(diff_vec @ cov_scaled @ diff_vec)
    sig_diff = float(mdiff / math.sqrt(max(var_diff, 1e-12))) if var_diff > 0.0 else float("nan")

    ys = y - float(np.mean(y))
    sd = float(np.std(ys))
    skew = float(np.mean((ys / sd) ** 3)) if sd > 1e-6 else 0.0

    return {
        "r2_harm": r2,
        "amp_1": a1,
        "amp_2": a2,
        "amp_3": a3,
        "amp_4": a4,
        "a1_over_a2": float(a1 / a2) if a2 > 1e-5 else float("nan"),
        "a4_over_a2": float(a4 / a2) if a2 > 1e-5 else float("nan"),
        "minima_diff_mag": float(mdiff),
        "minima_diff_sig": float(sig_diff) if math.isfinite(sig_diff) else float("nan"),
        "amp_pp_model": amp_pp,
        "skewness": skew,
    }


def _fit_k2_amp_phase(t: np.ndarray, y: np.ndarray, dy: np.ndarray, period_d: float) -> tuple[float, float]:
    w = 1.0 / np.maximum(dy, 1e-4) ** 2
    sw = np.sqrt(w)
    ph = 4.0 * np.pi * (t / period_d)
    design = np.column_stack([np.ones_like(ph), np.cos(ph), np.sin(ph)])
    try:
        beta, *_ = np.linalg.lstsq(design * sw[:, None], y * sw, rcond=None)
    except np.linalg.LinAlgError:
        return float("nan"), float("nan")
    amp = float(np.hypot(beta[1], beta[2]))
    phase = float((np.arctan2(beta[2], beta[1]) / (2.0 * np.pi)) % 1.0)
    return amp, phase


def _lono_baluev_log10_fap(t: np.ndarray, y: np.ndarray, dy: np.ndarray, period_d: float) -> float:
    """Compute Leave-One-Night-Out worst Baluev ``log10(FAP)`` around ``period_d``."""
    if len(t) < 20 or not (math.isfinite(period_d) and period_d > 0.0):
        return float("nan")
    night_id = np.floor(t - 0.5).astype(np.int64)
    u_nights, counts = np.unique(night_id, return_counts=True)
    if len(u_nights) < 5:
        return float("nan")
    # Drop the single highest-leverage (most populated) night and check up to top 3 nights.
    top_nights = u_nights[np.argsort(counts)[::-1][:3]]
    f0 = 1.0 / period_d
    # Evaluate 2-harmonic frequency (2*f0 for ellipsoidal wave) and fundamental f0.
    worst_log_fap = -300.0
    for n_drop in top_nights:
        m = night_id != n_drop
        if int(np.sum(m)) < 15:
            continue
        best_p = 0.0
        best_fap = 1.0
        for f_eval in (f0, 2.0 * f0):
            try:
                ls = LombScargle(t[m], y[m], dy[m])
                pwr = float(ls.power(f_eval))
                if pwr > best_p:
                    best_p = pwr
                    fap = float(ls.false_alarm_probability(pwr, minimum_frequency=max(1e-3, 0.5 * f_eval), maximum_frequency=1.5 * f_eval, method="baluev"))
                    best_fap = max(fap, 1e-300)
            except Exception:
                continue
        worst_log_fap = max(worst_log_fap, math.log10(max(best_fap, 1e-300)))
    return float(worst_log_fap) if worst_log_fap > -299.0 else float("nan")


def _bls_narrow_eclipse_check(
    t: np.ndarray,
    y_rel: np.ndarray,
    dy: np.ndarray,
    period_vcc_d: float,
) -> dict[str, Any]:
    """Full-band unsubsampled ``BoxLeastSquares(t, -y_rel)`` narrow-eclipse check at P & 2P."""
    empty = {
        "bls_narrow_eclipse_flag": False,
        "bls_best_period_d": float("nan"),
        "bls_depth_mag": float("nan"),
        "bls_snr": float("nan"),
        "bls_n_in": 0,
        "bls_n_dip_nights": 0,
        "bls_dur_over_p": float("nan"),
    }
    if len(t) < 40 or not (math.isfinite(period_vcc_d) and period_vcc_d > 0.05):
        return empty
    # Subtract the smooth k=1,2 sinusoidal baseline so pure smooth ellipsoidal waves
    # never trigger the narrow-eclipse BLS detector; only sharp EA/EW residuals fire.
    med_dy = float(np.median(dy))
    if not (math.isfinite(med_dy) and med_dy > 0.0):
        med_dy = 0.03
    y_work = y_rel
    try:
        ph_s = 2.0 * np.pi * (t / period_vcc_d)
        des = np.column_stack([np.ones_like(ph_s), np.cos(ph_s), np.sin(ph_s), np.cos(2.0 * ph_s), np.sin(2.0 * ph_s)])
        w_s = 1.0 / np.maximum(dy, 1e-4)
        beta_s, *_ = np.linalg.lstsq(des * w_s[:, None], y_rel * w_s, rcond=None)
        y_resid = y_rel - des @ beta_s
        # Use residual curve for sharp-eclipse detection, keeping raw baseline depth floor.
        y_work = y_resid
    except np.linalg.LinAlgError:
        y_work = y_rel

    best = empty.copy()
    best_snr = -1.0
    # Pass NEGATED -y_work because astropy BLS detects downward dips (positive mag = dimming!).
    y_neg = -y_work
    for p_cand in (period_vcc_d, 2.0 * period_vcc_d):
        p_lo = max(0.05, 0.995 * p_cand)
        p_hi = 1.005 * p_cand
        durs = np.array([0.02, 0.04, 0.07, 0.11]) * p_cand
        durs = durs[(durs >= 0.005) & (durs < 0.13 * p_lo)]
        if len(durs) == 0:
            continue
        pgrid = np.linspace(p_lo, p_hi, 31)
        try:
            bls = BoxLeastSquares(t, y_neg, dy=med_dy)
            res = bls.power(pgrid, durs, oversample=10)
        except Exception:
            continue
        idx = int(np.nanargmax(res.power))
        p_b = float(res.period[idx])
        dur_b = float(res.duration[idx])
        t0_b = float(res.transit_time[idx])
        dep_b = float(res.depth[idx])
        if not (math.isfinite(dep_b) and dep_b > 0.0 and p_b > 0.0):
            continue
        ph = ((t - t0_b + 0.5 * p_b) % p_b) - 0.5 * p_b
        in_m = np.abs(ph) <= 0.5 * dur_b
        n_in = int(np.sum(in_m))
        n_out = int(np.sum(~in_m))
        if n_in < 4 or n_out < 15:
            continue
        dep_med = float(np.median(y_work[in_m]) - np.median(y_work[~in_m]))
        scatter = max(float(np.median(np.abs(y_work[~in_m] - np.median(y_work[~in_m]))) * 1.4826), med_dy, 0.01)
        snr = float(dep_med / (scatter / math.sqrt(max(n_in, 1))))
        n_nights = _count_distinct_nights(t[in_m])
        dur_frac = dur_b / p_b
        if snr > best_snr:
            best_snr = snr
            best = {
                "bls_narrow_eclipse_flag": bool(
                    snr >= 6.0 and dep_med >= 0.08 and n_in >= 4 and n_nights >= 3 and dur_frac <= 0.13
                ),
                "bls_best_period_d": p_b,
                "bls_depth_mag": dep_med,
                "bls_snr": snr,
                "bls_n_in": n_in,
                "bls_n_dip_nights": n_nights,
                "bls_dur_over_p": dur_frac,
            }
    return best


def _best_non_alias_ls_period(
    t: np.ndarray,
    y: np.ndarray,
    dy: np.ndarray,
    min_period_d: float = 0.04,
    max_period_d: float = 60.0,
) -> tuple[float, float]:
    if len(t) < 20:
        return float("nan"), 0.0
    baseline = float(t[-1] - t[0])
    if baseline <= 0.5:
        return float("nan"), 0.0
    p_max = min(max_period_d, 0.85 * baseline)
    if p_max <= min_period_d:
        return float("nan"), 0.0
    f_min, f_max = 1.0 / p_max, 1.0 / min_period_d
    df = 1.0 / (max(1.0, baseline) * 4.0)
    n_grid = int(min(120000, max(1000, math.ceil((f_max - f_min) / df))))
    freqs = np.linspace(f_min, f_max, n_grid)
    try:
        pwr = LombScargle(t, y, dy).power(freqs, method="fast")
    except Exception:
        return float("nan"), 0.0
    keep = ~is_lunar_or_diurnal_alias(freqs)
    if int(np.sum(keep)) < 20:
        return float("nan"), 0.0
    freqs, pwr = freqs[keep], pwr[keep]
    if not np.any(np.isfinite(pwr)):
        return float("nan"), 0.0
    idx = int(np.nanargmax(pwr))
    return float(1.0 / freqs[idx]), float(pwr[idx])


def analyze_ztf_vcc_lightcurve(
    df_ztf: pd.DataFrame | None,
    *,
    ra_g: float,
    dec_g: float,
    period_vcc_d: float,
    pmra: float = 0.0,
    pmdec: float = 0.0,
    is_hmjd_utc: bool = True,
) -> dict[str, Any]:
    """Run unclipped dual-band ZTF DR analysis (Trap #21 BJD_TDB, per-OID, LONO, 4-harm, BLS)."""
    out: dict[str, Any] = {
        "n_ztf_tot": 0,
        "n_ztf_g": 0,
        "n_ztf_r": 0,
        "ztf_max_oid_offset_mag": 0.0,
        "ztf_chi2_red": float("nan"),
        "ztf_chi2_red_trim": float("nan"),
        "ztf_n_sig_dip_nights": 0,
        "ztf_ls_period_d": float("nan"),
        "ztf_ls_power": 0.0,
        "ztf_ls_band_agree": False,
        "ztf_period_match": "NO_ZTF_PERIOD",
        "ztf_p_eval_d": to_finite_float(period_vcc_d),
        "ztf_period_doubled": False,
        "ztf_lono_log10_fap": float("nan"),
        "ztf_is_alias": False,
        "ztf_r2_harm": 0.0,
        "ztf_amp_1": 0.0,
        "ztf_amp_2": 0.0,
        "ztf_amp_3": 0.0,
        "ztf_amp_4": 0.0,
        "ztf_a1_over_a2": float("nan"),
        "ztf_a4_over_a2": float("nan"),
        "ztf_minima_diff_mag": float("nan"),
        "ztf_minima_diff_sig": float("nan"),
        "ztf_amp_pp_model": 0.0,
        "ztf_skewness": float("nan"),
        "ztf_amp_drift_frac": float("nan"),
        "ztf_phase_drift_cycles": float("nan"),
        "ztf_amp_g_over_r": float("nan"),
        "bls_narrow_eclipse_flag": False,
        "bls_best_period_d": float("nan"),
        "bls_depth_mag": float("nan"),
        "bls_snr": float("nan"),
        "bls_n_in": 0,
        "bls_n_dip_nights": 0,
        "bls_dur_over_p": float("nan"),
        "ztf_morph_class": "INSUFFICIENT_ZTF",
    }
    if df_ztf is None or len(df_ztf) == 0:
        return out

    df_in = df_ztf.copy()
    if "ra" in df_in.columns and "dec" in df_in.columns and "mjd" in df_in.columns:
        mjd_v = pd.to_numeric(df_in["mjd"], errors="coerce").to_numpy(dtype=np.float64)
        ra_z = pd.to_numeric(df_in["ra"], errors="coerce").to_numpy(dtype=np.float64)
        dec_z = pd.to_numeric(df_in["dec"], errors="coerce").to_numpy(dtype=np.float64)
        ok_t = np.isfinite(mjd_v) & np.isfinite(ra_z) & np.isfinite(dec_z)
        if np.any(ok_t):
            yr_obs = 2000.0 + (mjd_v[ok_t] - 51544.5) / 365.25
            ra_p, dec_p = propagate_ra_dec(
                ra_g, dec_g, pmra, pmdec,
                from_epoch_yr=GAIA_DR4_EPOCH_YEAR,
                to_epoch_yr=yr_obs,
            )
            sep = angular_sep_arcsec(ra_z[ok_t], dec_z[ok_t], ra_p, dec_p)
            keep_mask = np.zeros(len(df_in), dtype=bool)
            keep_mask[ok_t] = np.isfinite(sep) & (sep <= 2.0)
            df_in = df_in.loc[keep_mask].copy()

    df_al, oid_off = align_ztf_per_oid(df_in, min_oid_epochs=5, bands=("zg", "zr"))
    oid_off = float(oid_off)
    if len(df_al) == 0:
        out["ztf_max_oid_offset_mag"] = oid_off
        return out

    t_raw = df_al["mjd"].to_numpy(dtype=np.float64)
    y_rel = df_al["y_rel"].to_numpy(dtype=np.float64)
    raw_err = df_al["magerr"].to_numpy(dtype=np.float64)
    dy = np.hypot(np.maximum(raw_err, 1e-4), 0.015)
    fc = df_al["filtercode"].astype(str).to_numpy()

    n_tot = len(t_raw)
    out["n_ztf_tot"] = int(n_tot)
    out["n_ztf_g"] = int(np.sum(fc == "zg"))
    out["n_ztf_r"] = int(np.sum(fc == "zr"))
    out["ztf_max_oid_offset_mag"] = oid_off
    if n_tot < 30:
        return out

    # Trap #21: convert SNAD HMJD_UTC -> BJD_TDB.
    if is_hmjd_utc:
        try:
            t = np.asarray(hmjd_utc_to_bjd_tdb(t_raw, ra_g, dec_g), dtype=np.float64)
        except Exception:
            t = t_raw
    else:
        t = t_raw

    order = np.argsort(t)
    t, y_rel, dy, raw_err, fc = t[order], y_rel[order], dy[order], raw_err[order], fc[order]

    p_vcc = to_finite_float(period_vcc_d)
    med_y = float(np.median(y_rel))
    chi2_red = float(np.sum(((y_rel - med_y) / np.maximum(dy, 1e-4)) ** 2) / max(1, n_tot - 1))
    chi2_i = ((y_rel - med_y) / np.maximum(dy, 1e-4)) ** 2
    chi2_trim = float(np.sum(np.sort(chi2_i)[: max(1, n_tot - 2)]) / max(1, n_tot - 3))
    bright_ref = bright_side_floored_errors(y_rel, raw_err)
    _ = bright_ref  # reserved for bright-flare diagnostics
    sig_dip = (y_rel >= 0.35) & ((y_rel / np.maximum(raw_err, 1e-4)) >= 5.0)
    n_sd_n = _count_distinct_nights(t[sig_dip])

    h1 = _fit_4harm_with_cov(t, y_rel, dy, p_vcc)
    p_eval = p_vcc
    harm = h1
    period_doubled = False
    if math.isfinite(p_vcc) and p_vcc > 0.0:
        h2 = _fit_4harm_with_cov(t, y_rel, dy, 2.0 * p_vcc)
        if h2["r2_harm"] > h1["r2_harm"] + 0.08 or (
            h2["r2_harm"] >= 0.30 and math.isfinite(h2["minima_diff_sig"]) and h2["minima_diff_sig"] >= 4.0 and h2["minima_diff_mag"] >= 0.12 * max(h2["amp_pp_model"], 1e-4)
        ):
            harm = h2
            p_eval = 2.0 * p_vcc
            period_doubled = True

    # Epoch stability (early vs late half) and zg/zr chromatic ratio.
    amp_drift = ph_drift = amp_gr = float("nan")
    if math.isfinite(p_eval) and p_eval > 0.0:
        med_t = float(np.median(t))
        me, ml = t <= med_t, t > med_t
        if int(np.sum(me)) >= 15 and int(np.sum(ml)) >= 15:
            af, _ = _fit_k2_amp_phase(t, y_rel, dy, p_eval)
            ae, pe = _fit_k2_amp_phase(t[me], y_rel[me], dy[me], p_eval)
            al, pl = _fit_k2_amp_phase(t[ml], y_rel[ml], dy[ml], p_eval)
            if all(math.isfinite(v) for v in (af, ae, al)) and af > 1e-4:
                amp_drift = abs(ae - al) / af
                dp = abs(pe - pl) % 1.0
                ph_drift = min(dp, 1.0 - dp)
        mg, mr = fc == "zg", fc == "zr"
        if int(np.sum(mg)) >= 15 and int(np.sum(mr)) >= 15:
            ag_, _ = _fit_k2_amp_phase(t[mg], y_rel[mg], dy[mg], p_eval)
            ar_, _ = _fit_k2_amp_phase(t[mr], y_rel[mr], dy[mr], p_eval)
            if math.isfinite(ag_) and math.isfinite(ar_) and ar_ > 1e-4:
                amp_gr = ag_ / ar_

    # Blind LS + band agreement + LONO Baluev FAP.
    p_comb, pow_comb = float("nan"), 0.0
    band_agree = False
    if chi2_trim >= 1.6 or harm["r2_harm"] >= 0.16 or n_sd_n >= 3:
        p_comb, pow_comb = _best_non_alias_ls_period(t, y_rel, dy)
        if math.isfinite(p_comb) and pow_comb >= 0.12:
            mg, mr = fc == "zg", fc == "zr"
            if int(np.sum(mg)) >= 15 and int(np.sum(mr)) >= 15:
                pg_, powg = _best_non_alias_ls_period(t[mg], y_rel[mg], dy[mg])
                pr_, powr = _best_non_alias_ls_period(t[mr], y_rel[mr], dy[mr])
                if powg >= 0.10 and powr >= 0.10 and classify_period_match(pg_, pr_) in ("EXACT_1X", "DOUBLE_2X", "HALF_0P5X", "BEAT_ALIAS_1_2D"):
                    band_agree = True

    lono_log_fap = _lono_baluev_log10_fap(t, y_rel, dy, p_eval)
    p_match = classify_period_match(p_comb, p_vcc)
    is_alias = bool(
        math.isfinite(p_eval) and p_eval > 0.0
        and (bool(is_lunar_or_diurnal_alias(1.0 / p_eval)) or bool(is_lunar_or_diurnal_alias(2.0 / p_eval)))
    )

    bls_res = _bls_narrow_eclipse_check(t, y_rel, dy, p_vcc)

    r2h = harm["r2_harm"]
    a12 = harm["a1_over_a2"]
    a42 = harm["a4_over_a2"]
    mdiff = harm["minima_diff_mag"]
    mdsig = harm["minima_diff_sig"]
    app = harm["amp_pp_model"]
    skew = harm["skewness"]

    unequal_minima = bool(
        math.isfinite(mdiff) and app > 1e-4 and mdiff >= 0.12 * app
        and ((not math.isfinite(mdsig)) or mdsig >= 3.0)
    )
    single_or_blue = (math.isfinite(a12) and a12 >= 0.35) or (math.isfinite(amp_gr) and amp_gr > 1.35)
    strongly_single_or_blue = (math.isfinite(a12) and a12 >= 1.0) or (math.isfinite(amp_gr) and amp_gr > 1.35)
    blue_sawtooth = math.isfinite(skew) and skew < -0.2 and math.isfinite(amp_gr) and amp_gr > 1.35
    sharp_fourier = math.isfinite(a42) and a42 >= 0.25 and (not blue_sawtooth)
    sharp_eclipse = sharp_fourier or bls_res["bls_narrow_eclipse_flag"] or (n_sd_n >= 4 and not strongly_single_or_blue)
    drifting = (math.isfinite(amp_drift) and amp_drift >= 0.35) or (math.isfinite(ph_drift) and ph_drift >= 0.10)
    lono_ok = math.isfinite(lono_log_fap) and lono_log_fap <= -6.0
    match_ok = p_match in ("HALF_0P5X", "EXACT_1X", "BEAT_ALIAS_1_2D") or (p_match == "DOUBLE_2X" and period_doubled)

    if oid_off >= 0.15 and math.isfinite(chi2_trim) and chi2_trim < 2.0:
        mcls = "OID_OFFSET_ARTIFACT"
    elif math.isfinite(chi2_red) and chi2_red >= 3.0 and math.isfinite(chi2_trim) and chi2_trim < 2.0:
        mcls = "SINGLE_FRAME_GLINT"
    elif math.isfinite(chi2_trim) and chi2_trim < 1.8 and r2h < 0.18 and not bls_res["bls_narrow_eclipse_flag"]:
        mcls = "FLAT_QUIET"
    elif bls_res["bls_narrow_eclipse_flag"]:
        mcls = "ECLIPSING_SHARP_MINIMA"
    elif is_alias and r2h >= 0.20:
        mcls = "LUNAR_DIURNAL_OR_RATIONAL_ALIAS"
    elif (
        r2h >= 0.30
        and lono_ok
        and (band_agree or (math.isfinite(amp_gr) and amp_gr <= 1.35))
        and (not is_alias)
        and (not sharp_eclipse)
        and (not unequal_minima)
        and (not single_or_blue)
        and (not drifting)
        and (match_ok or p_match == "NO_ZTF_PERIOD")
    ):
        mcls = "CLEAN_ELLIPSOIDAL"
    elif r2h >= 0.25 and strongly_single_or_blue and (not sharp_eclipse):
        mcls = "CHROMATIC_PULSATOR_OR_SINGLE_HUMP"
    elif (r2h >= 0.25 and (sharp_eclipse or unequal_minima)) or bls_res["bls_narrow_eclipse_flag"]:
        mcls = "ECLIPSING_SHARP_MINIMA"
    elif r2h >= 0.25 and single_or_blue:
        mcls = "CHROMATIC_PULSATOR_OR_SINGLE_HUMP"
    elif r2h >= 0.20 and drifting:
        mcls = "DRIFTING_SPOTTED_ROTATOR"
    else:
        mcls = "IRREGULAR_OR_UNCONFIRMED"

    out.update({
        "ztf_chi2_red": chi2_red,
        "ztf_chi2_red_trim": chi2_trim,
        "ztf_n_sig_dip_nights": n_sd_n,
        "ztf_ls_period_d": p_comb,
        "ztf_ls_power": pow_comb,
        "ztf_ls_band_agree": band_agree,
        "ztf_period_match": p_match,
        "ztf_p_eval_d": p_eval,
        "ztf_period_doubled": period_doubled,
        "ztf_lono_log10_fap": lono_log_fap,
        "ztf_is_alias": is_alias,
        "ztf_r2_harm": harm["r2_harm"],
        "ztf_amp_1": harm["amp_1"],
        "ztf_amp_2": harm["amp_2"],
        "ztf_amp_3": harm["amp_3"],
        "ztf_amp_4": harm["amp_4"],
        "ztf_a1_over_a2": harm["a1_over_a2"],
        "ztf_a4_over_a2": harm["a4_over_a2"],
        "ztf_minima_diff_mag": harm["minima_diff_mag"],
        "ztf_minima_diff_sig": harm["minima_diff_sig"],
        "ztf_amp_pp_model": harm["amp_pp_model"],
        "ztf_skewness": harm["skewness"],
        "ztf_amp_drift_frac": amp_drift,
        "ztf_phase_drift_cycles": ph_drift,
        "ztf_amp_g_over_r": amp_gr,
        **bls_res,
        "ztf_morph_class": mcls,
    })
    return out


def classify_vsx_vcc(vsx_name: Any, vsx_type: Any) -> tuple[str, str]:
    """Classify AAVSO VSX provenance & class group strictly for post-blind validation."""
    prov = classify_vsx_provenance(vsx_name)
    if prov != "VSX_INDEPENDENT":
        return prov, prov
    vtype = "" if vsx_type is None or (isinstance(vsx_type, float) and math.isnan(vsx_type)) else str(vsx_type).strip().upper()
    if not vtype:
        return prov, "VSX_INDEP_OTHER"
    toks = [t.strip() for t in re.split(r"[|+;, ]+", vtype) if t.strip()]
    for tok in toks:
        if _VSX_ELL_RE.match(tok):
            return prov, "VSX_INDEP_ELL"
    for tok in toks:
        if _VSX_CV_XB_RE.match(tok):
            return prov, "VSX_INDEP_CV_XB"
    for tok in toks:
        if _VSX_ECL_RE.match(tok):
            return prov, "VSX_INDEP_EW_EA_EB"
    for tok in toks:
        if _VSX_PULS_RE.match(tok):
            return prov, "VSX_INDEP_PULSATOR"
    for tok in toks:
        if _VSX_ROT_LPV_RE.match(tok):
            return prov, "VSX_INDEP_ROTATOR_LPV"
    return prov, "VSX_INDEP_OTHER"


def classify_compact_tier(q_3sig: float) -> str:
    """Sub-tier compact candidates by Gaia 0.135th-percentile modified minimum mass ratio."""
    q3 = to_finite_float(q_3sig)
    if math.isfinite(q3) and q3 >= 1.0:
        return TIER_1A
    if math.isfinite(q3) and q3 >= 0.5:
        return TIER_1B
    return TIER_1C


def classify_c025_row(row: dict[str, Any]) -> tuple[str, str, str]:
    """Blind 5-bucket classifier for ``c025_dr4_compact_companions`` (ZERO VSX leakage).

    Returns ``(final_bucket, bucket_reason, compact_tier)``.
    """
    q3 = to_finite_float(row.get("mod_min_mass_ratio_three_sigma"))
    tier = classify_compact_tier(q3)

    # 1. Hard astrometric / blending / spurious / AGN / RVS-flat refutations -> B5.
    halo = str(row.get("halo_reason", "CLEAN_ISOLATED") or "CLEAN_ISOLATED").strip()
    if halo not in ("", "CLEAN", "CLEAN_ISOLATED"):
        return BUCKET_B5_REFUTED_BLEND_SPURIOUS, f"HALO_{halo}", tier

    if is_true_flag(row.get("holl23_spurious_flag")):
        return BUCKET_B5_REFUTED_BLEND_SPURIOUS, "HOLL23_SCANANGLE_SPURIOUS", tier

    if is_true_flag(row.get("in_vari_agn")) or is_true_flag(row.get("in_qso_candidates")):
        # Guard against blue CV/WD mimics only if not obviously compact WD; keep explicit reason.
        if str(row.get("host_type", "")) not in ("WHITE_DWARF", "HOT_SUBDWARF"):
            return BUCKET_B5_REFUTED_BLEND_SPURIOUS, "DR4_AGN_OR_QSO_CANDIDATE", tier

    if is_true_flag(row.get("rvs_flat_refutes_compact")):
        return BUCKET_B5_REFUTED_BLEND_SPURIOUS, "RVS_FLAT_REFUTES_CLOSE_COMPACT", tier

    mcls = str(row.get("ztf_morph_class", "INSUFFICIENT_ZTF") or "INSUFFICIENT_ZTF")
    if mcls in ("FLAT_QUIET", "OID_OFFSET_ARTIFACT", "SINGLE_FRAME_GLINT", "LUNAR_DIURNAL_OR_RATIONAL_ALIAS"):
        return BUCKET_B5_REFUTED_BLEND_SPURIOUS, f"ZTF_{mcls}", tier

    # 2. Pulsators / rotators / YSO / LPV / flaring / unphysical tidal amplitudes -> B4.
    if is_true_flag(row.get("in_vari_rrlyrae")):
        return BUCKET_B4_PULSATOR_ROTATOR_UNPHYS, "DR4_VARI_RRLYRAE", tier
    if is_true_flag(row.get("in_vari_cepheid")):
        return BUCKET_B4_PULSATOR_ROTATOR_UNPHYS, "DR4_VARI_CEPHEID", tier
    if is_true_flag(row.get("in_vari_lpv")):
        return BUCKET_B4_PULSATOR_ROTATOR_UNPHYS, "DR4_VARI_LPV", tier
    if is_true_flag(row.get("in_vari_yso")):
        return BUCKET_B4_PULSATOR_ROTATOR_UNPHYS, "DR4_VARI_YSO", tier
    if is_true_flag(row.get("neowise_ir_lpv_flag")) and (not is_true_flag(row.get("wise_saturated"))):
        return BUCKET_B4_PULSATOR_ROTATOR_UNPHYS, "NEOWISE_IR_LPV_VAR", tier
    if is_true_flag(row.get("unphysical_tidal_amplitude")):
        return BUCKET_B4_PULSATOR_ROTATOR_UNPHYS, "TRAP25_UNPHYSICAL_TIDAL_AMP", tier
    if mcls in ("CHROMATIC_PULSATOR_OR_SINGLE_HUMP", "DRIFTING_SPOTTED_ROTATOR"):
        return BUCKET_B4_PULSATOR_ROTATOR_UNPHYS, f"ZTF_{mcls}", tier

    # Gaia DR4 all-sky 3-harmonic & chromaticity vetoes (never bypassed by ZTF smoothness).
    gaia_a12 = to_finite_float(row.get("gaia_a1_over_a2_g"))
    gaia_bprp = to_finite_float(row.get("gaia_amp_bp_over_rp"))
    gaia_csig = to_finite_float(row.get("gaia_chromatic_sig"))
    if math.isfinite(gaia_bprp) and math.isfinite(gaia_csig) and gaia_bprp > 1.50 and gaia_csig >= 3.0:
        return BUCKET_B4_PULSATOR_ROTATOR_UNPHYS, "GAIA_CHROMATIC_BP_GT_RP", tier
    if math.isfinite(gaia_a12) and gaia_a12 >= 0.60:
        return BUCKET_B4_PULSATOR_ROTATOR_UNPHYS, "GAIA_SINGLE_HUMP_A1_DOMINANT", tier

    # 3. Eclipsing / contact / luminous companion binaries -> B3.
    if is_true_flag(row.get("nss_glare_luminous_veto")) or is_true_flag(row.get("nss_fluxratio_luminous_veto")):
        return BUCKET_B3_ECLIPSING_OR_LUMINOUS, "NSS_LUMINOUS_COMPANION_GLARE", tier
    if mcls == "ECLIPSING_SHARP_MINIMA":
        return BUCKET_B3_ECLIPSING_OR_LUMINOUS, "ZTF_ECLIPSING_SHARP_MINIMA", tier

    # Gaia DR4 vari_eclipsing_binary & nss_two_body_orbit EclipsingBinary vetoes:
    # NEVER bypassed by ZTF CLEAN_ELLIPSOIDAL; only pure model_type == "ELLIPSOIDAL" is exempt.
    eb_model = str(row.get("vari_eb_model_type", "") or "").strip().upper()
    gaia_asym = to_finite_float(row.get("gaia_minima_asym_frac"))
    gaia_a32 = to_finite_float(row.get("gaia_a3_over_a2_g"))
    d1 = to_finite_float(row.get("vari_eb_depth1"))
    d2 = to_finite_float(row.get("vari_eb_depth2"))
    d_vals = [v for v in (d1, d2) if math.isfinite(v) and v > 0.0]
    d_max = max(d_vals) if d_vals else float("nan")
    d_asym = (abs(d1 - d2) / max(d1, d2)) if (math.isfinite(d1) and math.isfinite(d2) and max(d1, d2) > 1e-4) else float("nan")

    if is_true_flag(row.get("in_vari_eb")) and eb_model != "ELLIPSOIDAL":
        if eb_model in (
            "ONEGAUSSIAN_WITH_ELLIPSOIDAL",
            "TWOGAUSSIANS_WITH_ELLIPSOIDAL_ON_ECLIPSE1",
            "TWOGAUSSIANS_WITH_ELLIPSOIDAL_ON_ECLIPSE2",
        ):
            return BUCKET_B3_ECLIPSING_OR_LUMINOUS, f"DR4_VARI_EB_{eb_model}", tier
        if eb_model == "TWOGAUSSIANS" and (
            (math.isfinite(d_max) and d_max >= 0.25)
            or (math.isfinite(d_asym) and d_asym >= 0.12)
            or (math.isfinite(gaia_asym) and gaia_asym >= 0.12)
            or (math.isfinite(gaia_a32) and gaia_a32 >= 0.15)
        ):
            return BUCKET_B3_ECLIPSING_OR_LUMINOUS, "DR4_VARI_EB_TWOGAUSSIANS_DEEP_OR_ASYM", tier

    if is_true_flag(row.get("in_nss_eclipsing_binary")) and eb_model != "ELLIPSOIDAL":
        if (
            (math.isfinite(gaia_asym) and gaia_asym >= 0.10)
            or (math.isfinite(d_max) and d_max >= 0.25)
            or (math.isfinite(gaia_a32) and gaia_a32 >= 0.12)
        ):
            return BUCKET_B3_ECLIPSING_OR_LUMINOUS, "DR4_NSS_EB_DEEP_OR_ASYM", tier

    # Roche-lobe overflow veto (reliable parallax_snr >= 5 and R1 / RL1 > 1.05):
    # Separates contact / W UMa binaries from detached stars orbiting dark compact objects.
    roche_ov = is_true_flag(row.get("roche_lobe_overflow"))
    if not roche_ov:
        plx_s = to_finite_float(row.get("parallax_snr"))
        r1_rl = to_finite_float(row.get("r1_over_rl1_vcc"))
        if math.isfinite(plx_s) and plx_s >= 5.0 and math.isfinite(r1_rl) and r1_rl > 1.05:
            roche_ov = True
    if roche_ov:
        return BUCKET_B3_ECLIPSING_OR_LUMINOUS, "ROCHE_LOBE_OVERFLOW_CONTACT", tier

    # 4. Clean ellipsoidal compact companion candidates -> B1 (ZTF-vetted) or B2 (South/bright/low-ZTF).
    if mcls == "CLEAN_ELLIPSOIDAL":
        return BUCKET_B1_CLEAN_ZTF, "ZTF_CLEAN_ELLIPSOIDAL", tier

    # Northern unsaturated stars well-observed by ZTF (n >= 30) that failed ellipsoidal confirmation
    # do NOT belong in B2 ("South or bright"); route them to B5.
    n_ztf = to_finite_float(row.get("n_ztf_tot"))
    if mcls == "IRREGULAR_OR_UNCONFIRMED" and math.isfinite(n_ztf) and n_ztf >= 30.0:
        return BUCKET_B5_REFUTED_BLEND_SPURIOUS, "ZTF_IRREGULAR_OR_UNCONFIRMED", tier

    return BUCKET_B2_CLEAN_SOUTH_OR_BRIGHT, "GAIA_ELLIPSOIDAL_NO_ZTF_VETO", tier
