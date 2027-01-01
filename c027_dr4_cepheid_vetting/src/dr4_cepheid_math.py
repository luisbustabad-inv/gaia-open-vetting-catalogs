"""Core astrophysics, Leavitt-law diagnostics, anti-trap math & blind classifier for Color #27.

Audits 100% of ``gaiadr4.vari_cepheid`` (N = 19,339 unique all-sky sources:
DCEP, T2CEP, ACEP across the Milky Way, LMC, and SMC) integrating 29 distinct
Gaia DR4 companion tables (30 extractions, incl. separating ``nss_two_body_orbit``
radial ``Pulsation`` fits from genuine binary Cepheid orbits, ``nss_multiple_orbits``,
``nss_two_body_orbit_supp``, & ``nss_resolved_pair`` mas/tuple schema),
unified ``<=6.0 mag`` ``<=30"`` Gaia DR3 neighbor cones with ``<=2.5"`` G-band
flux-blending indicator ``Delta m_crowd`` on the Leavitt Law, AllWISE, 10.5-yr NEOWISE-R (W1 < 7.0 guard),
unclipped dual-band SNAD ZTF DR curves (``HMJD_UTC -> BJD_TDB``, ``y_rel`` per-OID
alignment, bright-side error floor, ``O(log N)`` Gaia-protected alias masking,
chromatic ``A_g/A_r`` dilution & ``2*P`` even/odd eclipse vetting), and independent
post-blind AAVSO VSX + OGLE-IV OCVS validation (zero leakage into B1-B5).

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
    hmjd_utc_to_bjd_tdb,
    is_lunar_or_diurnal_alias,
    is_self_match_neighbor,
    is_true_flag,
    propagate_ra_dec,
    repair_utf8_mojibake,
    sanitize_json,
    to_finite_float,
    validate_gaia_source_ids,
)

# 5 mutually exclusive strictly blind vetting buckets (ZERO VSX / OGLE leakage).
BUCKET_B1_GOLD_CEPHEID = "B1_CLEAN_GOLD_DISTANCE_LADDER_CEPHEID"
BUCKET_B2_BINARY_OR_CROWDED = "B2_BINARY_OR_CROWDED_CEPHEID"
BUCKET_B3_RECLASS_OR_RRL_OVERLAP = "B3_RECLASSIFY_MODE_TYPE_OR_RRLYR_OVERLAP"
BUCKET_B4_BORDERLINE_QUALITY = "B4_BORDERLINE_QUALITY_OR_LOW_AMP_CANDIDATE"
BUCKET_B5_REFUTED = "B5_REFUTED_EB_ROTATOR_BLEND_PL_OUTLIER_OR_SPURIOUS"

ALL_BUCKETS: tuple[str, ...] = (
    BUCKET_B1_GOLD_CEPHEID,
    BUCKET_B2_BINARY_OR_CROWDED,
    BUCKET_B3_RECLASS_OR_RRL_OVERLAP,
    BUCKET_B4_BORDERLINE_QUALITY,
    BUCKET_B5_REFUTED,
)

TIER_B1_DCEP_GOLD = "TIER_B1_CLASSICAL_DCEP_GOLD"
TIER_B1_T2CEP_CLEAN = "TIER_B1_TYPE2_T2CEP_CLEAN"
TIER_B1_ACEP_CLEAN = "TIER_B1_ANOMALOUS_ACEP_CLEAN"

TIER_B2_BINARY_ORBIT_OR_RV = "TIER_B2_BINARY_CEPHEID_ORBIT_ACCEL_VIM"
TIER_B2_CHROMATIC_BLUE_COMP = "TIER_B2_CHROMATIC_BLUE_COMPANION_CAND"
TIER_B2_CROWDING_BIASED = "TIER_B2_CROWDED_LEAVITT_BIAS"

# Magellanic Cloud centers & empirical distance moduli (Pietrzynski+19; Graczyk+20).
LMC_RA_DEG, LMC_DEC_DEG, LMC_RADIUS_DEG, LMC_MU_MAG = 80.894, -69.756, 11.0, 18.477
SMC_RA_DEG, SMC_DEC_DEG, SMC_RADIUS_DEG, SMC_MU_MAG = 13.158, -72.800, 7.0, 18.977

# Gaia DR3/DR4 Wesenheit color coefficient (Ripepi+23): W_G = G - 1.90 * (BP - RP).
WESENHEIT_COEFF_G = 1.90
WISE_W1_SAT_GUARD_MAG = 7.0

# Deterministic NSS two-body priority (true orbital binary solutions ranked BEFORE Pulsation).
NSS_BINARY_SOLUTION_TYPES: frozenset[str] = frozenset({
    "AstroSpectroSB1",
    "Orbital",
    "OrbitalAlternative",
    "OrbitalPoorlyConstrained",
    "OrbitalTargetedSearch",
    "OrbitalTargetedSearchValidated",
    "SB1",
    "SB1C",
    "SB1ScanAngleK1",
    "SB1ScanAngleK12",
    "SB2",
    "SB2C",
    "EclipsingSpectroSB1",
})
NSS_PULSATION_SOLUTION_TYPES: frozenset[str] = frozenset({
    "Pulsation",
    "PulsationScanAngleK1",
    "PulsationSB1",
    "PulsationTrendSB1",
})
NSS_PRIORITY: tuple[str, ...] = (
    "AstroSpectroSB1",
    "Orbital",
    "OrbitalAlternative",
    "OrbitalPoorlyConstrained",
    "SB2",
    "SB2C",
    "SB1",
    "SB1C",
    "SB1ScanAngleK1",
    "SB1ScanAngleK12",
    "EclipsingSpectroSB1",
    "EclipsingBinary",
    "PulsationSB1",
    "PulsationTrendSB1",
    "Pulsation",
    "PulsationScanAngleK1",
)

# Post-blind AAVSO VSX grouping regexes (word-bounded; NEVER used in B1-B5!).
_RE_VSX_DCEP = re.compile(r"(?<![A-Z])(DCEP|DCEPS|CEP|CEP\(B\)|DCEP\(B\)|DCEPS\(B\))(?![A-Z])", re.I)
_RE_VSX_T2CEP = re.compile(r"(?<![A-Z])(CW|CWA|CWB|BLHER|WVIR|RV|RVA|RVB|T2CEP)(?![A-Z])", re.I)
_RE_VSX_ACEP = re.compile(r"(?<![A-Z])(ACEP|BLBOO)(?![A-Z])", re.I)
_RE_VSX_RRL = re.compile(r"(?<![A-Z])(RR|RRAB|RRC|RRD|ARRD|RRLYR)(?![A-Z])", re.I)
_RE_VSX_EB = re.compile(r"(?<![A-Z])(EA|EB|EW|EP|ELL|ECL|EC|ESD|ED|W\s*UMA|BETA\s*LYR|ALGOL|E)(?![A-Z])", re.I)
_RE_VSX_ROT_YSO = re.compile(r"(?<![A-Z])(ROT|RS|BY|FKCOM|YSO|TTS|CTTS|WTTS|UXOR|INT|INA|INB|INS|IN|GCAS|BE|ACV|SXARI)(?![A-Z])", re.I)
_RE_VSX_LPV = re.compile(r"(?<![A-Z])(M|MIRA|SR|SRA|SRB|SRC|SRD|SRS|LPV|L|LB|LC|OSARG|RCB)(?![A-Z])", re.I)
_RE_VSX_DSCT = re.compile(r"(?<![A-Z])(DSCT|HADS|SXPHE|BCEP|SPB|GDOR)(?![A-Z])", re.I)


def primary_cepheid_period_d(
    pf: float = float("nan"),
    p1_o: float = float("nan"),
    p2_o: float = float("nan"),
    fund_freq1: float = float("nan"),
) -> tuple[float, str]:
    """Return dominant pulsation period in days and its source column label."""
    for val, lbl in ((pf, "pf"), (p1_o, "p1_o"), (p2_o, "p2_o")):
        v = to_finite_float(val)
        if math.isfinite(v) and v > 0.0:
            return float(v), lbl
    f1 = to_finite_float(fund_freq1)
    if math.isfinite(f1) and f1 > 0.0:
        return float(1.0 / f1), "inv_fund_freq1"
    return float("nan"), ""


def classify_host_environment(
    ra_deg: float,
    dec_deg: float,
    plx_mas: float = float("nan"),
    plx_err_mas: float = float("nan"),
    g_mag: float = float("nan"),
    ruwe: float = float("nan"),
) -> dict[str, Any]:
    """Assign blind positional/astrometric environment (LMC, SMC, or MILKY_WAY_FIELD).

    Requires finite ``ruwe < 1.4`` before trusting a parallax to eject a star inside
    the LMC/SMC sky cones into the Milky Way foreground (prevents corrupted crowded-field
    parallaxes from misassigning real Magellanic Cepheids).
    """
    ra = to_finite_float(ra_deg)
    dec = to_finite_float(dec_deg)
    plx = to_finite_float(plx_mas)
    eplx = to_finite_float(plx_err_mas)
    g = to_finite_float(g_mag)
    ruwe_v = to_finite_float(ruwe)
    plx_snr = (plx / eplx) if (math.isfinite(plx) and math.isfinite(eplx) and eplx > 0.0) else float("nan")

    sep_lmc_deg = angular_sep_arcsec(ra, dec, LMC_RA_DEG, LMC_DEC_DEG) / 3600.0 if (math.isfinite(ra) and math.isfinite(dec)) else float("nan")
    sep_smc_deg = angular_sep_arcsec(ra, dec, SMC_RA_DEG, SMC_DEC_DEG) / 3600.0 if (math.isfinite(ra) and math.isfinite(dec)) else float("nan")

    in_lmc_cone = bool(math.isfinite(sep_lmc_deg) and sep_lmc_deg <= LMC_RADIUS_DEG)
    in_smc_cone = bool(math.isfinite(sep_smc_deg) and sep_smc_deg <= SMC_RADIUS_DEG)
    good_ruwe = bool(math.isfinite(ruwe_v) and ruwe_v < 1.4)
    # >= 5 sigma closer than LMC (plx_LMC ~ 0.020 mas) with clean RUWE < 1.4.
    is_foreground = bool(
        good_ruwe
        and math.isfinite(plx_snr)
        and plx_snr >= 5.0
        and math.isfinite(plx)
        and math.isfinite(eplx)
        and eplx > 0.0
        and ((plx - 0.020) / eplx) >= 5.0
        and plx > 0.07
    )

    if in_lmc_cone and (not is_foreground) and ((not math.isfinite(g)) or g >= 10.5):
        env = "LMC"
        mu = LMC_MU_MAG
        mu_src = "LMC_PIETRZYNSKI19"
    elif in_smc_cone and (not is_foreground) and ((not math.isfinite(g)) or g >= 11.5):
        env = "SMC"
        mu = SMC_MU_MAG
        mu_src = "SMC_GRACZYK20"
    elif math.isfinite(plx_snr) and plx_snr >= 5.0 and math.isfinite(plx) and plx > 0.0:
        env = "MILKY_WAY_FIELD"
        mu = float(10.0 - 5.0 * math.log10(plx))
        mu_src = "GAIA_DR4_PARALLAX"
    else:
        env = "MILKY_WAY_FIELD"
        mu = float("nan")
        mu_src = "NONE"

    return {
        "host_environment": env,
        "in_mc_sky_cone": bool(in_lmc_cone or in_smc_cone),
        "mc_foreground_plx_flag": bool((in_lmc_cone or in_smc_cone) and is_foreground),
        "dist_mod_mag": mu,
        "dist_mod_source": mu_src,
        "plx_snr": plx_snr,
    }


def dr3_neighbourhood_mas_to_arcsec(angular_distance_mas: Any) -> float:
    """Convert ``gaiadr4.dr3_neighbourhood.angular_distance`` (stored in mas) to arcseconds."""
    v = to_finite_float(angular_distance_mas)
    return float(v / 1000.0) if (math.isfinite(v) and v >= 0.0) else float("nan")


def predict_leavitt_mwg(cep_type: str, cep_mode: str, period_d: float, period_source: str = "") -> float:
    """Predict LMC-anchored Gaia Wesenheit ``M_{W,G}`` (``W_G = G - 1.90*(BP-RP)``, Ripepi+23).

    When ``cep_mode == 'MULTI'`` (double-mode Cepheids), selects the relation matching the
    period actually used (``p1_o -> FIRST_OVERTONE``, ``p2_o -> SECOND_OVERTONE``,
    ``pf -> FUNDAMENTAL``) so 1O/2O multi-mode Cepheids are never evaluated on the F ridge.
    """
    p = to_finite_float(period_d)
    if not (math.isfinite(p) and p > 0.0):
        return float("nan")
    lp = math.log10(p)
    ct = str(cep_type or "").strip().upper()
    cm = str(cep_mode or "").strip().upper()
    ps = str(period_source or "").strip().lower()
    if ct == "DCEP":
        if cm == "FIRST_OVERTONE" or (cm == "MULTI" and ps == "p1_o"):
            return float(-3.454 * lp - 2.959)
        if cm == "SECOND_OVERTONE" or (cm == "MULTI" and ps == "p2_o"):
            return float(-3.454 * math.log10(p / 0.80) - 2.959)
        return float(-3.314 * lp - 2.474)
    if ct == "T2CEP":
        return float(-2.429 * lp - 1.119)
    if ct == "ACEP":
        if cm == "FIRST_OVERTONE" or (cm == "MULTI" and ps == "p1_o"):
            return float(-3.305 * lp - 2.297)
        return float(-2.600 * lp - 1.820)
    return float(-3.314 * lp - 2.474)


def evaluate_leavitt_pl_consistency(
    *,
    cep_type: str,
    cep_mode: str,
    period_d: float,
    period_source: str = "",
    int_g: float,
    int_bp: float,
    int_rp: float,
    mean_g: float = float("nan"),
    mean_bp: float = float("nan"),
    mean_rp: float = float("nan"),
    dist_mod_mag: float = float("nan"),
    plx_mas: float = float("nan"),
    plx_err_mas: float = float("nan"),
    host_environment: str = "",
    ruwe: float = float("nan"),
) -> dict[str, Any]:
    """Compute Wesenheit ``W_G``, absolute ``M_{W,G}``, extinction/metallicity-corrected PL residual & flags.

    Accounts for the empirical Gaia DR4 nonlinear broadband extinction drift in the reddened
    Milky Way disk (where effective linear ``R_W = A_G/E(BP-RP)`` drops from 1.90 in the LMC
    to 1.53 for reddened Galactic Cepheids) and requires finite ``ruwe < 1.4`` before firing
    parallax-based ``MILKY_WAY_FIELD`` PL outlier flags.
    """
    g = to_finite_float(int_g)
    bp = to_finite_float(int_bp)
    rp = to_finite_float(int_rp)
    if not math.isfinite(g):
        g = to_finite_float(mean_g)
    if not math.isfinite(bp):
        bp = to_finite_float(mean_bp)
    if not math.isfinite(rp):
        rp = to_finite_float(mean_rp)

    col = float(bp - rp) if (math.isfinite(bp) and math.isfinite(rp)) else float("nan")
    w_g = float(g - WESENHEIT_COEFF_G * col) if (math.isfinite(g) and math.isfinite(col)) else float("nan")
    mu = to_finite_float(dist_mod_mag)
    mw_g = float(w_g - mu) if (math.isfinite(w_g) and math.isfinite(mu)) else float("nan")

    env = str(host_environment or "").strip().upper()
    ruwe_v = to_finite_float(ruwe)
    if env == "MILKY_WAY_FIELD" and math.isfinite(col):
        # Metallicity (-0.25 mag vs LMC) + nonlinear G-band extinction (-0.37*(BP-RP - 0.8)).
        ext_corr = float(-0.37 * max(0.0, min(col, 5.5) - 0.8) - 0.25)
    elif env == "SMC":
        ext_corr = 0.11
    else:
        ext_corr = 0.0

    # Distance-modulus uncertainty (0.15 mag intrinsic/depth floor for LMC/SMC; parallax error for MW).
    plx = to_finite_float(plx_mas)
    eplx = to_finite_float(plx_err_mas)
    if env == "MILKY_WAY_FIELD" and math.isfinite(plx) and math.isfinite(eplx) and plx > 0.0 and eplx > 0.0 and (plx / eplx) >= 5.0:
        sigma_mu = float(2.17147 * (eplx / plx))
    elif (not env) and math.isfinite(plx) and math.isfinite(eplx) and plx > 0.0 and eplx > 0.0 and (plx / eplx) >= 5.0:
        sigma_mu = float(2.17147 * (eplx / plx))
    else:
        sigma_mu = 0.15
    sigma_tot = float(math.hypot(sigma_mu, 0.25))

    pred_mw_g = predict_leavitt_mwg(cep_type, cep_mode, period_d, period_source=period_source)
    resid_raw = float(mw_g - pred_mw_g) if (math.isfinite(mw_g) and math.isfinite(pred_mw_g)) else float("nan")
    resid = float(mw_g - (pred_mw_g + ext_corr)) if (math.isfinite(mw_g) and math.isfinite(pred_mw_g)) else float("nan")
    resid_sig = float(resid / sigma_tot) if math.isfinite(resid) else float("nan")

    # Check best-matching Cepheid ridge (helps spot DCEP <-> T2CEP / ACEP misclassifications).
    best_ridge = ""
    best_ridge_abs = float("nan")
    if math.isfinite(mw_g) and math.isfinite(to_finite_float(period_d)) and float(period_d) > 0.0:
        ridges = [
            ("DCEP_F", predict_leavitt_mwg("DCEP", "FUNDAMENTAL", period_d) + ext_corr),
            ("DCEP_1O", predict_leavitt_mwg("DCEP", "FIRST_OVERTONE", period_d) + ext_corr),
            ("ACEP_F", predict_leavitt_mwg("ACEP", "FUNDAMENTAL", period_d) + ext_corr),
            ("T2CEP", predict_leavitt_mwg("T2CEP", "NOT_APPLICABLE", period_d) + ext_corr),
        ]
        best_r = min(ridges, key=lambda kv: abs(mw_g - kv[1]))
        best_ridge = best_r[0]
        best_ridge_abs = float(abs(mw_g - best_r[1]))

    # Parallax-based MW PL flags require clean astrometry (finite RUWE < 1.4).
    pl_astrom_ok = (env in ("LMC", "SMC")) or (math.isfinite(ruwe_v) and ruwe_v < 1.4)

    # In LMC/SMC sky cones, strongly NEGATIVE residuals (e.g. DF Hyi at -3.89 mag) indicate
    # a foreground Galactic Halo Cepheid rather than a non-Cepheid impostor -> flag for
    # membership verification (B4) instead of refuting into B5!
    pl_cloud_overlum_fg = bool(
        env in ("LMC", "SMC")
        and math.isfinite(resid)
        and resid < -3.5
        and math.isfinite(best_ridge_abs)
        and best_ridge_abs > 2.5
        and math.isfinite(resid_sig)
        and resid_sig <= -5.0
    )

    # Severe PL outlier: > 3.5 mag off declared ridge AND > 2.5 mag off ANY Cepheid ridge (and >= 5 sigma),
    # excluding overluminous LMC/SMC sky-cone foreground Cepheids handled by pl_cloud_overluminous_fg_flag.
    pl_severe_outlier = bool(
        (not pl_cloud_overlum_fg)
        and pl_astrom_ok
        and math.isfinite(resid)
        and abs(resid) > 3.5
        and math.isfinite(best_ridge_abs)
        and best_ridge_abs > 2.5
        and math.isfinite(resid_sig)
        and abs(resid_sig) >= 5.0
    )
    # Ridge mismatch: >= 1.5 mag off declared ridge (and >= 3.5 sigma), but within 1.2 mag of ANOTHER Cepheid ridge.
    pl_ridge_mismatch = bool(
        (not pl_severe_outlier)
        and (not pl_cloud_overlum_fg)
        and pl_astrom_ok
        and math.isfinite(resid)
        and abs(resid) >= 1.5
        and math.isfinite(resid_sig)
        and abs(resid_sig) >= 3.5
        and math.isfinite(best_ridge_abs)
        and best_ridge_abs <= 1.2
    )

    return {
        "w_g_mag": w_g,
        "mw_g_mag": mw_g,
        "mw_g_pred_mag": pred_mw_g,
        "pl_ext_corr_mag": ext_corr,
        "pl_resid_raw_mag": resid_raw,
        "pl_resid_mag": resid,
        "pl_resid_sigma": resid_sig,
        "pl_best_ridge": best_ridge,
        "pl_best_ridge_abs_mag": best_ridge_abs,
        "pl_severe_outlier_flag": pl_severe_outlier,
        "pl_cloud_overluminous_fg_flag": pl_cloud_overlum_fg,
        "pl_ridge_mismatch_flag": pl_ridge_mismatch,
    }


def parse_nss_rp_physical_flags(val: Any) -> dict[str, Any]:
    """Parse ``gaiadr4.nss_resolved_pair.physical_flags`` (tuple or legacy scalar)."""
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


def evaluate_nss_resolved_pair_kinematics(
    *,
    solution_type: str = "",
    sep_raw: float = float("nan"),
    sep_au: float = float("nan"),
    pmra_diff: float = float("nan"),
    pmdec_diff: float = float("nan"),
    plx_mas: float = float("nan"),
    m_tot_msun: float = 6.0,
) -> dict[str, Any]:
    """Convert ``nss_resolved_pair.separation`` (mas -> arcsec) and assess kinematic binding."""
    st = str(solution_type or "").strip()
    sr = to_finite_float(sep_raw)
    sep_arcsec = float(sr / 1000.0) if (math.isfinite(sr) and sr > 20.0) else float(sr)
    sau = to_finite_float(sep_au)
    plx = to_finite_float(plx_mas)
    if (not math.isfinite(sau) or sau <= 0.0) and math.isfinite(sep_arcsec) and math.isfinite(plx) and plx > 0.0:
        sau = float(sep_arcsec * 1000.0 / plx)

    dpma = to_finite_float(pmra_diff)
    dpmd = to_finite_float(pmdec_diff)
    dpm = float(math.hypot(dpma, dpmd)) if (math.isfinite(dpma) and math.isfinite(dpmd)) else float("nan")
    v_rel = float(4.74047 * dpm / plx) if (math.isfinite(dpm) and math.isfinite(plx) and plx > 0.0) else float("nan")
    v_esc = float(42.12 * math.sqrt(max(m_tot_msun, 1.0) / max(sau, 1.0))) if (math.isfinite(sau) and sau > 0.0) else float("nan")

    if st == "ResolvedPairFixed":
        status = "BOUND_FIXED"
    elif math.isfinite(v_rel) and math.isfinite(v_esc):
        status = "BOUND_LINEAR" if v_rel <= 2.5 * v_esc else "UNBOUND_OPTICAL"
    else:
        status = "UNKNOWN"
    return {
        "nss_rp_sep_arcsec": sep_arcsec,
        "nss_rp_dpm_masyr": dpm,
        "nss_rp_v_rel_kms": v_rel,
        "nss_rp_v_esc_kms": v_esc,
        "nss_rp_kinematic_status": status,
    }


def _pair_is_comoving_physical(
    *,
    plx0: float, eplx0: float, pmra0: float, epmra0: float, pmdec0: float, epmdec0: float,
    plx_n: float, eplx_n: float, pmra_n: float, epmra_n: float, pmdec_n: float, epmdec_n: float,
) -> tuple[bool, bool]:
    """Return ``(is_comoving_physical, kinematics_disagree)``."""
    have_p = all(math.isfinite(v) for v in (plx0, eplx0, plx_n, eplx_n)) and eplx0 > 0.0 and eplx_n > 0.0
    have_m = all(math.isfinite(v) for v in (pmra0, pmdec0, pmra_n, pmdec_n))
    if not (have_p and have_m):
        return False, False
    plx_sig = abs(plx0 - plx_n) / math.hypot(eplx0, eplx_n)
    epm0 = math.hypot(epmra0 if math.isfinite(epmra0) else 0.2, epmdec0 if math.isfinite(epmdec0) else 0.2)
    epmn = math.hypot(epmra_n if math.isfinite(epmra_n) else 0.2, epmdec_n if math.isfinite(epmdec_n) else 0.2)
    dpm = math.hypot(pmra0 - pmra_n, pmdec0 - pmdec_n)
    spm = math.hypot(epm0, epmn)
    good_p0 = (plx0 > 0.0) and (plx0 / eplx0 >= 3.0)
    good_pn = (plx_n > 0.0) and (plx_n / eplx_n >= 3.0)
    mu_tol = max(3.0 * spm, 2.5)
    if good_p0 and good_pn and plx_sig <= 3.0 and dpm <= mu_tol:
        return True, False
    if plx_sig > 3.0 or dpm > max(5.0 * spm, 4.0):
        return False, True
    return False, False


def evaluate_cepheid_crowding_and_halo(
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
    neighbors: list[dict[str, Any]],
) -> dict[str, Any]:
    """Quantify exact ``<=2.5"`` Leavitt-law crowding bias ``Delta m_crowd`` and ``<=30"`` halos."""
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
        comov, disagree = _pair_is_comoving_physical(
            plx0=plx0, eplx0=eplx0, pmra0=pmra0, epmra0=epmra0, pmdec0=pmdec0, epmdec0=epmdec0,
            plx_n=to_finite_float(nb.get("parallax")), eplx_n=to_finite_float(nb.get("parallax_error")),
            pmra_n=to_finite_float(nb.get("pmra")), epmra_n=to_finite_float(nb.get("pmra_error")),
            pmdec_n=to_finite_float(nb.get("pmdec")), epmdec_n=to_finite_float(nb.get("pmdec_error")),
        )
        entry = dict(nb)
        entry["source_id"] = nb_sid
        entry["sep_arcsec"] = float(sep)
        entry["phot_g_mean_mag"] = nb_g
        entry["is_comoving_physical"] = comov
        entry["kinematics_disagree"] = disagree
        valid_nbs.append(entry)

    # 6"-30" halo glare check (excluding UNKNOWN_NEIGHBOR_DATA and <=2.5" handled quantitatively below).
    halo_reason = "CLEAN_ISOLATED"
    brightest_halo_sid = ""
    brightest_halo_sep = float("nan")
    brightest_halo_g = float("nan")
    halo_6_30_nbs = []
    if valid_nbs and math.isfinite(g0):
        best_g = 1e9
        for nb in valid_nbs:
            hr = classify_bright_halo_contamination(g0, nb["sep_arcsec"], nb["phot_g_mean_mag"])
            if hr in ("GAIA_WING_BLEND_6ARC", "BRIGHT_STAR_HALO_GLARE_30ARC", "BRIGHT_HALO_10ARCSEC"):
                halo_6_30_nbs.append((hr, nb))
                gk = nb["phot_g_mean_mag"] if math.isfinite(nb["phot_g_mean_mag"]) else 99.0
                if gk < best_g:
                    best_g = gk
                    halo_reason = hr
                    brightest_halo_sid = nb["source_id"]
                    brightest_halo_sep = nb["sep_arcsec"]
                    brightest_halo_g = nb["phot_g_mean_mag"]

    halo_6_30_is_physical = bool(
        len(halo_6_30_nbs) > 0 and all(nb["is_comoving_physical"] for _, nb in halo_6_30_nbs)
    )

    # Exact <=2.5" photometric crowding flux ratio (total and unbound-only).
    close_2p5 = [nb for nb in valid_nbs if nb["sep_arcsec"] <= 2.5 and math.isfinite(nb["phot_g_mean_mag"])]
    close_2p5.sort(key=lambda x: x["sep_arcsec"])
    nearest = close_2p5[0] if close_2p5 else (min(valid_nbs, key=lambda x: x["sep_arcsec"]) if valid_nbs else None)

    flux_ratio_tot = 0.0
    flux_ratio_unbound = 0.0
    has_comoving_close = False
    if math.isfinite(g0):
        for nb in close_2p5:
            dg = nb["phot_g_mean_mag"] - g0
            if dg <= 6.0:
                fr = float(10.0 ** (-0.4 * dg))
                flux_ratio_tot += fr
                if nb["is_comoving_physical"]:
                    has_comoving_close = True
                else:
                    flux_ratio_unbound += fr

    dm_crowd_tot = float(2.5 * math.log10(1.0 + flux_ratio_tot)) if flux_ratio_tot > 0.0 else 0.0
    dm_crowd_unbound = float(2.5 * math.log10(1.0 + flux_ratio_unbound)) if flux_ratio_unbound > 0.0 else 0.0

    return {
        "n_dr3_neighbors_30arcsec": len(valid_nbs),
        "n_dr3_neighbors_2p5arcsec": len(close_2p5),
        "nearest_nb_sid": nearest["source_id"] if nearest else "",
        "nearest_nb_sep_arcsec": float(nearest["sep_arcsec"]) if nearest else float("nan"),
        "nearest_nb_g": float(nearest["phot_g_mean_mag"]) if nearest else float("nan"),
        "nearest_nb_comoving_physical": bool(nearest["is_comoving_physical"]) if nearest else False,
        "crowding_flux_ratio_2p5arc": flux_ratio_tot,
        "crowding_delta_mag_2p5arc": dm_crowd_tot,
        "crowding_delta_mag_unbound_2p5arc": dm_crowd_unbound,
        "has_comoving_close_2p5arc": has_comoving_close,
        "halo_reason": halo_reason,
        "halo_6_30_is_physical_wide": halo_6_30_is_physical,
        "brightest_halo_sid": brightest_halo_sid,
        "brightest_halo_sep_arcsec": brightest_halo_sep,
        "brightest_halo_g": brightest_halo_g,
    }


def evaluate_spurious_scanangle_cepheid(
    *,
    astro_scanangle_sig35: float = float("nan"),
    astro_scanangle_red_chi2: float = float("nan"),
    phot_g_scanangle_sig24: float = float("nan"),
    phot_g_scanangle_red_chi2: float = float("nan"),
    phot_g_corr_ipd: float = float("nan"),
) -> dict[str, Any]:
    """Holl et al. (2023) / Trap #22 scan-angle guard (strictly requiring ``red_chi2 <= 25``)."""
    asig = to_finite_float(astro_scanangle_sig35)
    archi2 = to_finite_float(astro_scanangle_red_chi2)
    psig = to_finite_float(phot_g_scanangle_sig24)
    prchi2 = to_finite_float(phot_g_scanangle_red_chi2)
    pcorr = to_finite_float(phot_g_corr_ipd)

    phot_ok = (not math.isfinite(prchi2)) or (prchi2 <= 25.0)
    astro_ok = (not math.isfinite(archi2)) or (archi2 <= 25.0)

    phot_flag = bool(
        phot_ok and (
            (math.isfinite(psig) and psig >= 10.0)
            or (math.isfinite(psig) and psig >= 6.0 and math.isfinite(pcorr) and abs(pcorr) >= 0.45)
        )
    )
    astro_flag = bool(astro_ok and math.isfinite(asig) and asig >= 8.0)
    return {
        "spurious_phot_scanangle_flag": phot_flag,
        "spurious_astro_scanangle_flag": astro_flag,
        "spurious_scanangle_flag": bool(phot_flag or astro_flag),
    }


def load_ztf_curve_any(path: Path) -> pd.DataFrame | None:
    """Load an unclipped ZTF light curve from ``.csv`` or SNAD ``.json`` preserving ``oid``."""
    if not path.exists() or path.stat().st_size < 20:
        return None
    if path.suffix.lower() == ".csv":
        try:
            df = pd.read_csv(path, keep_default_na=False, na_values=SAFE_NA_VALUES, low_memory=False)
            return df if len(df) > 0 else None
        except Exception:
            return None
    if path.suffix.lower() == ".json":
        try:
            obj = json.loads(path.read_text(encoding="utf-8"))
        except Exception:
            return None
        rows: list[dict[str, Any]] = []
        items = obj.items() if isinstance(obj, dict) else ((i, e) for i, e in enumerate(obj)) if isinstance(obj, list) else ()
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
            lc = entry.get("lc")
            if isinstance(lc, list):
                for pt in lc:
                    if not isinstance(pt, dict):
                        continue
                    cf_val = pt["catflags"] if ("catflags" in pt and pt["catflags"] is not None) else 0
                    rows.append({
                        "oid": oid,
                        "filtercode": fc,
                        "mjd": pt.get("mjd", pt.get("hmjd")),
                        "mag": pt.get("mag"),
                        "magerr": pt.get("magerr"),
                        "catflags": cf_val,
                    })
        return pd.DataFrame(rows) if rows else None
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


def _fit_harmonics(t: np.ndarray, y: np.ndarray, dy: np.ndarray, period_d: float, n_harm: int = 3) -> dict[str, float]:
    """Fit ``n_harm`` Fourier harmonics at ``period_d``; return peak-to-peak amp, R21, phi_rise, skewness."""
    nan_res = {"amp_ptp": float("nan"), "r21": float("nan"), "phi_rise": float("nan"), "a1": float("nan")}
    if len(t) < max(15, 2 * n_harm + 4) or not (math.isfinite(period_d) and period_d > 0.0):
        return nan_res
    w = 1.0 / np.maximum(dy, 0.005) ** 2
    sw = np.sqrt(w)
    ph = 2.0 * np.pi * ((t - t[0]) / period_d)
    cols = [np.ones_like(ph)]
    for k in range(1, n_harm + 1):
        cols.append(np.cos(k * ph))
        cols.append(np.sin(k * ph))
    des = np.column_stack(cols)
    try:
        beta, *_ = np.linalg.lstsq(des * sw[:, None], y * sw, rcond=None)
    except np.linalg.LinAlgError:
        return nan_res
    a1 = float(math.hypot(beta[1], beta[2]))
    a2 = float(math.hypot(beta[3], beta[4])) if n_harm >= 2 else float("nan")
    r21 = float(a2 / a1) if (math.isfinite(a2) and a1 > 1e-4) else float("nan")

    # Evaluate model on 200-point phase grid to measure peak-to-peak & rise fraction (min_mag -> max_mag -> min_mag).
    grid = np.linspace(0.0, 1.0, 200, endpoint=False)
    gp = 2.0 * np.pi * grid
    mod = np.full_like(grid, beta[0])
    for k in range(1, n_harm + 1):
        mod += beta[2 * k - 1] * np.cos(k * gp) + beta[2 * k] * np.sin(k * gp)
    i_bright = int(np.argmin(mod))  # smallest mag = brightest maximum
    i_faint = int(np.argmax(mod))   # largest mag = faintest minimum
    phi_rise = float(((i_bright - i_faint) % 200) / 200.0)
    amp_ptp = float(np.max(mod) - np.min(mod))
    return {"amp_ptp": amp_ptp, "r21": r21, "phi_rise": phi_rise, "a1": a1}


def _even_odd_double_period_sigma(t: np.ndarray, y_rel: np.ndarray, dy: np.ndarray, period_d: float) -> float:
    """Measure robust even-vs-odd minimum depth significance at ``2 * period_d`` (catches EW/EB folded at P/2)."""
    if len(t) < 40 or not (math.isfinite(period_d) and period_d > 0.0):
        return float("nan")
    p2 = 2.0 * period_d
    ph2 = ((t - t[0]) / p2) % 1.0
    # Find phase of deepest faint bin (largest positive y_rel) across 20 bins on [0, 1).
    bins = np.linspace(0.0, 1.0, 21)
    bmed = np.full(20, np.nan)
    for i in range(20):
        m = (ph2 >= bins[i]) & (ph2 < bins[i + 1])
        if int(np.sum(m)) >= 3:
            bmed[i] = float(np.median(y_rel[m]))
    if not np.any(np.isfinite(bmed)):
        return float("nan")
    ph_pri = (int(np.nanargmax(bmed)) + 0.5) / 20.0
    ph_sec = (ph_pri + 0.5) % 1.0

    def _dist(a: np.ndarray, c: float) -> np.ndarray:
        d = np.abs(a - c)
        return np.minimum(d, 1.0 - d)

    m_pri = _dist(ph2, ph_pri) <= 0.06
    m_sec = _dist(ph2, ph_sec) <= 0.06
    if int(np.sum(m_pri)) < 5 or int(np.sum(m_sec)) < 5:
        return float("nan")

    # Robust night-level medians inside primary & secondary minima to resist correlated intra-night noise.
    def _night_meds(mask: np.ndarray) -> np.ndarray:
        nights = np.floor(t[mask] - 0.5)
        vals = []
        for ng in np.unique(nights):
            vals.append(float(np.median(y_rel[mask][nights == ng])))
        return np.asarray(vals, dtype=np.float64)

    np_v = _night_meds(m_pri)
    ns_v = _night_meds(m_sec)
    if len(np_v) < 4 or len(ns_v) < 4:
        return float("nan")

    med_p, med_s = float(np.median(np_v)), float(np.median(ns_v))
    mad_p = max(1.4826 * float(np.median(np.abs(np_v - med_p))), float(np.median(dy[m_pri])), 0.008)
    mad_s = max(1.4826 * float(np.median(np.abs(ns_v - med_s))), float(np.median(dy[m_sec])), 0.008)
    se = math.hypot(1.253 * mad_p / math.sqrt(len(np_v)), 1.253 * mad_s / math.sqrt(len(ns_v)))
    diff = abs(med_p - med_s)
    # Require minimum physical difference >= 0.03 mag so tiny zero-point residuals never false-trigger.
    if diff < 0.03:
        return 0.0
    return float(diff / max(se, 1e-4))


def _period_match_relation(p_ztf: float, p_gaia: float, tol: float = 0.025) -> str:
    if not (math.isfinite(p_ztf) and p_ztf > 0.0 and math.isfinite(p_gaia) and p_gaia > 0.0):
        return "NO_MATCH"
    for mult, lbl in ((1.0, "MATCH_1X"), (2.0, "MATCH_2X_DOUBLE"), (0.5, "MATCH_0P5X_HALF")):
        if abs(p_ztf / (p_gaia * mult) - 1.0) <= tol:
            return lbl
    return "NO_MATCH"


def analyze_ztf_cepheid_lightcurve(
    df_lc: pd.DataFrame | None,
    *,
    ra_deg: float,
    dec_deg: float,
    gaia_period_d: float = float("nan"),
    min_points_total: int = 30,
) -> dict[str, Any]:
    """Analyze unclipped dual-band ZTF DR light curve for Cepheid confirmation & EB/companion vetting."""
    empty: dict[str, Any] = {
        "ztf_analyzed": False,
        "ztf_n_total": 0,
        "ztf_n_g": 0,
        "ztf_n_r": 0,
        "ztf_std_g": float("nan"),
        "ztf_std_r": float("nan"),
        "ztf_p95_p05_g": float("nan"),
        "ztf_p95_p05_r": float("nan"),
        "ztf_best_band": "",
        "ztf_best_period_d": float("nan"),
        "ztf_best_fap": float("nan"),
        "ztf_is_alias": False,
        "ztf_period_match": "NO_MATCH",
        "ztf_amp_g_mag": float("nan"),
        "ztf_amp_r_mag": float("nan"),
        "ztf_amp_g_over_r": float("nan"),
        "ztf_chromatic_class": "NO_DUAL_BAND",
        "ztf_r21": float("nan"),
        "ztf_phi_rise": float("nan"),
        "ztf_even_odd_2p_sigma": float("nan"),
        "ztf_eb_double_period_flag": False,
        "ztf_var_confirmed": False,
        "ztf_flat_refutation": False,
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

    pg = to_finite_float(gaia_period_d)
    f_max = max(1.0 / 0.08, (2.2 / pg) if (math.isfinite(pg) and pg > 0.04) else 12.5)
    f_max = min(f_max, 25.0)
    f_min = min(1.0 / 300.0, (0.4 / pg) if (math.isfinite(pg) and pg > 0.0) else (1.0 / 300.0))

    band_data: dict[str, dict[str, Any]] = {}
    for bcode, bkey in (("zg", "g"), ("zr", "r")):
        sub = df[df["filtercode"] == bcode].copy()
        if len(sub) < 10:
            continue
        sub_al, _ = align_ztf_per_oid(sub)
        t = sub_al["bjd_tdb"].to_numpy(dtype=np.float64)
        # Trap #3: use zero-centered per-OID column y_rel!
        if "y_rel" in sub_al.columns:
            y_rel_raw = sub_al["y_rel"].to_numpy(dtype=np.float64)
        else:
            y_tmp = sub_al["mag"].to_numpy(dtype=np.float64)
            y_rel_raw = y_tmp - float(np.nanmedian(y_tmp))
        dy_raw = sub_al["magerr"].to_numpy(dtype=np.float64)
        ok = np.isfinite(t) & np.isfinite(y_rel_raw) & np.isfinite(dy_raw)
        t, y_rel_raw, dy_raw = t[ok], y_rel_raw[ok], dy_raw[ok]
        if len(t) < 10:
            continue
        y_rel = y_rel_raw - float(np.median(y_rel_raw))
        # Trap #1: bright-side error flooring on zero-centered y_rel (< 0 = bright side).
        dy = bright_side_floored_errors(y_rel, dy_raw)
        sd = float(np.std(y_rel))
        p95_05 = float(np.percentile(y_rel, 95) - np.percentile(y_rel, 5))

        best_p = best_fap = float("nan")
        try:
            ls = LombScargle(t, y_rel, dy)
            freq, pwr = ls.autopower(
                minimum_frequency=f_min,
                maximum_frequency=f_max,
                samples_per_peak=5,
                nyquist_factor=1,
            )
            if len(pwr) > 0:
                raw_idx = int(np.nanargmax(pwr))
                p_raw = float(1.0 / freq[raw_idx])
                raw_fap = float(ls.false_alarm_probability(float(pwr[raw_idx]), method="baluev"))
                raw_is_alias = bool(is_lunar_or_diurnal_alias(np.array([freq[raw_idx]], dtype=np.float64))[0])
                raw_matches_gaia = _period_match_relation(p_raw, pg) != "NO_MATCH"
                if (not raw_is_alias) or (raw_matches_gaia and math.isfinite(raw_fap) and raw_fap <= 1e-4):
                    idx = raw_idx
                else:
                    am = _fast_alias_mask_sorted(freq)
                    cm = (~am) & np.isfinite(pwr)
                    if np.any(cm):
                        cidx = int(np.nanargmax(np.where(cm, pwr, -np.inf)))
                        cfap = float(ls.false_alarm_probability(float(pwr[cidx]), method="baluev"))
                        idx = cidx if (math.isfinite(cfap) and cfap <= 1e-3) else raw_idx
                    else:
                        idx = raw_idx
                best_p = float(1.0 / freq[idx])
                best_fap = float(ls.false_alarm_probability(float(pwr[idx]), method="baluev"))
        except Exception:
            pass

        p_fit = pg if (math.isfinite(pg) and pg > 0.0 and _period_match_relation(best_p, pg) == "MATCH_1X") else best_p
        hfit = _fit_harmonics(t, y_rel, dy, p_fit, n_harm=3)
        eo2p = _even_odd_double_period_sigma(t, y_rel, dy, pg if (math.isfinite(pg) and pg > 0.0) else best_p)

        band_data[bkey] = {
            "n": len(t),
            "t": t,
            "y_rel": y_rel,
            "dy": dy,
            "std": sd,
            "p95_p05": p95_05,
            "best_p": best_p,
            "best_fap": best_fap,
            "amp_ptp": hfit["amp_ptp"],
            "r21": hfit["r21"],
            "phi_rise": hfit["phi_rise"],
            "eo2p": eo2p,
        }

    n_g = int(band_data["g"]["n"]) if "g" in band_data else 0
    n_r = int(band_data["r"]["n"]) if "r" in band_data else 0
    n_tot = n_g + n_r
    if n_tot < min_points_total:
        empty["ztf_n_total"] = n_tot
        empty["ztf_n_g"] = n_g
        empty["ztf_n_r"] = n_r
        return empty

    best_key = max(
        band_data.keys(),
        key=lambda k: (-math.log10(max(band_data[k]["best_fap"], 1e-300)) if math.isfinite(band_data[k]["best_fap"]) else -1.0, band_data[k]["p95_p05"]),
    )
    bd = band_data[best_key]
    best_p = float(bd["best_p"])
    best_fap = float(bd["best_fap"])
    p_match = _period_match_relation(best_p, pg)

    freq_in_comb = bool(
        math.isfinite(best_p) and best_p > 0.0
        and bool(is_lunar_or_diurnal_alias(np.array([1.0 / best_p], dtype=np.float64))[0])
    )
    is_alias = bool(freq_in_comb and (p_match == "NO_MATCH"))

    # Chromatic amplitude ratio A_g / A_r at common period (prefer Gaia period if matched, else non-alias best_p).
    p_chrom = pg if (p_match == "MATCH_1X" and math.isfinite(pg) and pg > 0.0) else best_p
    amp_g = amp_r = amp_ratio = float("nan")
    chrom_class = "NO_DUAL_BAND"
    if "g" in band_data and "r" in band_data:
        if (not is_alias) and math.isfinite(best_fap) and best_fap <= 1e-3 and math.isfinite(p_chrom) and p_chrom > 0.0:
            amp_g = _fit_harmonics(band_data["g"]["t"], band_data["g"]["y_rel"], band_data["g"]["dy"], p_chrom, n_harm=3)["amp_ptp"]
            amp_r = _fit_harmonics(band_data["r"]["t"], band_data["r"]["y_rel"], band_data["r"]["dy"], p_chrom, n_harm=3)["amp_ptp"]
            if math.isfinite(amp_g) and math.isfinite(amp_r) and amp_r > 0.015:
                amp_ratio = float(amp_g / amp_r)
        if not math.isfinite(amp_ratio):
            amp_g = band_data["g"]["p95_p05"]
            amp_r = band_data["r"]["p95_p05"]
            if math.isfinite(amp_g) and math.isfinite(amp_r) and amp_r > 0.02:
                amp_ratio = float(amp_g / amp_r)
        if math.isfinite(amp_ratio):
            # Single Cepheid pulsation has A_g/A_r ~ 1.30-1.90; hot blue companion dilutes g -> < 1.15.
            if amp_ratio >= 1.25:
                chrom_class = "TYPICAL_PULSATION_CHROMATIC"
            elif amp_ratio < 1.15:
                chrom_class = "DILUTED_OR_ACHROMATIC_BLUE_COMP_OR_EB"
            else:
                chrom_class = "MODEST_CHROMATIC"

    eo_vals = [v["eo2p"] for v in band_data.values() if math.isfinite(v["eo2p"])]
    eo_max = max(eo_vals) if eo_vals else float("nan")
    # Flag ZTF double-period EB only when 2*P even/odd minimum asymmetry >= 4.5 sigma
    # within 0.8 <= P <= 12.0 d (excludes double-mode RRd beats <0.8 d and RV Tau
    # alternating-minima Type II Cepheids >12 d!).
    eb_double_p = bool(
        math.isfinite(eo_max) and eo_max >= 4.5
        and ((not math.isfinite(pg)) or (0.8 <= pg <= 12.0))
        and (p_match in ("MATCH_1X", "MATCH_2X_DOUBLE", "MATCH_0P5X_HALF"))
    )

    periodic_ok = any(
        math.isfinite(v["best_fap"]) and v["best_fap"] <= 1e-4 and math.isfinite(v["amp_ptp"]) and v["amp_ptp"] >= 0.03
        for v in band_data.values()
    )
    aperiodic_ok = any(v["p95_p05"] >= 0.12 and v["std"] >= 0.035 and v["n"] >= 20 for v in band_data.values())
    var_confirmed = bool(periodic_ok or aperiodic_ok)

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
        "ztf_p95_p05_g": float(band_data["g"]["p95_p05"]) if "g" in band_data else float("nan"),
        "ztf_p95_p05_r": float(band_data["r"]["p95_p05"]) if "r" in band_data else float("nan"),
        "ztf_best_band": best_key,
        "ztf_best_period_d": best_p,
        "ztf_best_fap": best_fap,
        "ztf_is_alias": is_alias,
        "ztf_period_match": p_match,
        "ztf_amp_g_mag": amp_g,
        "ztf_amp_r_mag": amp_r,
        "ztf_amp_g_over_r": amp_ratio,
        "ztf_chromatic_class": chrom_class,
        "ztf_r21": float(bd["r21"]),
        "ztf_phi_rise": float(bd["phi_rise"]),
        "ztf_even_odd_2p_sigma": eo_max,
        "ztf_eb_double_period_flag": eb_double_p,
        "ztf_var_confirmed": var_confirmed,
        "ztf_flat_refutation": flat_refute,
    }


def classify_vsx_cepheid(vsx_name: str, vsx_type: str) -> tuple[str, str]:
    """Post-blind AAVSO VSX provenance & Cepheid-focused class grouping (NEVER used for vetting)."""
    prov = classify_vsx_provenance(vsx_name)
    vt = str(vsx_type or "").strip().upper()
    if not vt:
        return prov, "NONE"
    if _RE_VSX_DCEP.search(vt):
        return prov, "CEP_CLASSICAL"
    if _RE_VSX_T2CEP.search(vt):
        return prov, "CEP_TYPE2"
    if _RE_VSX_ACEP.search(vt):
        return prov, "CEP_ANOMALOUS"
    if _RE_VSX_RRL.search(vt):
        return prov, "RRLYRAE"
    if _RE_VSX_EB.search(vt):
        return prov, "EB_IMPOSTOR"
    if _RE_VSX_ROT_YSO.search(vt):
        return prov, "ROT_YSO_IMPOSTOR"
    if _RE_VSX_LPV.search(vt):
        return prov, "LPV_IMPOSTOR"
    if _RE_VSX_DSCT.search(vt):
        return prov, "DSCT_OTHER_PULS"
    return prov, "VAR_OTHER"


def classify_c027_cepheid(row: dict[str, Any]) -> dict[str, Any]:
    """Strictly blind 5-bucket classifier for ``gaiadr4.vari_cepheid`` (ZERO VSX/OGLE leakage).

    Intentionally ignores ``vsx_*`` and ``ogle_*`` columns.
    Separates space-resolved Gaia G/BP-RP crowding (<=2.5" -> B2; <=0.5" severe -> B5)
    from ground-seeing 2.5"-30" wing halos, separates Holl+23 photometric scan-angle
    artefacts (B5) from astrometric unresolved-pair scan-angle harmonics (B2), and enforces
    Trap #7 against ``qso_candidates`` false-positive Galactic/Magellanic Cepheids.
    """
    veto_reasons: list[str] = []

    cep_type = str(row.get("type_best_classification", "") or "").strip().upper()
    cep_p = to_finite_float(row.get("cep_period_d"))
    pvf = str(row.get("phot_variable_flag", "") or "").strip().upper()
    in_eb = is_true_flag(row.get("in_vari_eb"))
    in_nss_eb = is_true_flag(row.get("in_nss_eclipsing_binary"))
    in_rrl = is_true_flag(row.get("in_vari_rrlyrae"))
    in_lpv = is_true_flag(row.get("in_vari_lpv"))
    in_yso = is_true_flag(row.get("in_vari_yso"))
    in_vcc = is_true_flag(row.get("in_vari_compact_companion"))
    in_rot = is_true_flag(row.get("in_vari_rotation_modulation"))
    clf_best = str(row.get("vari_clf_best_class", "") or "").strip().upper()
    in_mso = bool(
        is_true_flag(row.get("in_vari_ms_oscillator"))
        or is_true_flag(row.get("in_vari_pms_oscillator"))
        or (clf_best in ("DSCT|SXPHE", "DSCT|GDOR|SXPHE", "BCEP", "SPB", "GDOR"))
    )
    in_agn = is_true_flag(row.get("in_vari_agn"))
    in_qso = is_true_flag(row.get("in_qso_candidates"))
    qso_lbl = str(row.get("qso_classlabel_dsc", "") or "").strip().lower()
    qso_prob = to_finite_float(row.get("qso_classprob_quasar"))
    in_mc_cone = is_true_flag(row.get("in_mc_sky_cone"))
    plx_snr = to_finite_float(row.get("plx_snr"))

    has_split_spurious = ("spurious_phot_scanangle_flag" in row) or ("spurious_astro_scanangle_flag" in row)
    if has_split_spurious:
        sp_phot = is_true_flag(row.get("spurious_phot_scanangle_flag"))
        sp_astro = is_true_flag(row.get("spurious_astro_scanangle_flag"))
    else:
        sp_phot = is_true_flag(row.get("spurious_scanangle_flag"))
        sp_astro = False

    ztf_flat = is_true_flag(row.get("ztf_flat_refutation"))
    ztf_an = is_true_flag(row.get("ztf_analyzed"))
    ztf_var = is_true_flag(row.get("ztf_var_confirmed"))
    ztf_pm = str(row.get("ztf_period_match", "") or "").strip().upper()
    ztf_chrom = str(row.get("ztf_chromatic_class", "") or "").strip().upper()
    eo2p = to_finite_float(row.get("ztf_even_odd_2p_sigma"))
    # Restrict 2*P even/odd EB refutation to 0.8 <= P <= 12.0 d (protects RRd beats & RV Tau alternating minima).
    ztf_eb_2p_raw = is_true_flag(row.get("ztf_eb_double_period_flag")) or (
        math.isfinite(eo2p) and eo2p >= 4.5 and ztf_pm in ("MATCH_1X", "MATCH_2X_DOUBLE", "MATCH_0P5X_HALF")
    )
    ztf_eb_2p = bool(ztf_eb_2p_raw and ((not math.isfinite(cep_p)) or (0.8 <= cep_p <= 12.0)))

    pl_sev = is_true_flag(row.get("pl_severe_outlier_flag"))
    pl_mis = is_true_flag(row.get("pl_ridge_mismatch_flag"))
    mc_fg = is_true_flag(row.get("mc_foreground_plx_flag"))

    halo_phys = is_true_flag(row.get("halo_6_30_is_physical_wide"))
    brightest_halo_g = to_finite_float(row.get("brightest_halo_g"))
    dm_crowd_tot = to_finite_float(row.get("crowding_delta_mag_2p5arc"))
    dm_crowd_unb = to_finite_float(row.get("crowding_delta_mag_unbound_2p5arc"))
    nearest_sep = to_finite_float(row.get("nearest_nb_sep_arcsec"))
    has_comov_close = is_true_flag(row.get("has_comoving_close_2p5arc"))

    in_rp = is_true_flag(row.get("in_nss_resolved_pair"))
    rp_kin = str(row.get("nss_rp_kinematic_status", "") or "").strip().upper()
    rp_sep = to_finite_float(row.get("nss_rp_sep_arcsec"))
    rp_unbound_close = bool(in_rp and rp_kin == "UNBOUND_OPTICAL" and ((not math.isfinite(rp_sep)) or rp_sep <= 2.5))
    rp_bound_close = bool(in_rp and rp_kin in ("BOUND_FIXED", "BOUND_LINEAR") and ((not math.isfinite(rp_sep)) or rp_sep <= 2.5))

    # 1. Hard refutations -> B5 (high-purity non-Cepheid / severe artefact vetoes ONLY)
    if pvf == "NON_VARIABLE":
        veto_reasons.append("NON_VARIABLE_HOST")
    if in_eb or in_nss_eb or in_vcc:
        veto_reasons.append("GAIA_DR4_ECLIPSING_BINARY")
    if ztf_eb_2p:
        veto_reasons.append("ZTF_2X_EVEN_ODD_ECLIPSER")
    if ztf_flat:
        veto_reasons.append("ZTF_FLAT_NON_VARIABLE")
    # Holl+23 photometric scan-angle artefact (e.g. 46.8 d precession alias), unless ZTF confirms exact 1x period.
    if sp_phot and (not (ztf_an and ztf_pm == "MATCH_1X")):
        veto_reasons.append("SPURIOUS_PHOT_SCANANGLE_HOLL23")
    if pl_sev:
        veto_reasons.append("LEAVITT_PL_SEVERE_OUTLIER")
    if mc_fg and pl_sev:
        veto_reasons.append("MC_FOREGROUND_INTERLOPER")
    # Sub-0.5" Gaia G-band optical blend where unbound neighbor outshines target (dm >= 0.75 mag).
    if math.isfinite(nearest_sep) and nearest_sep <= 0.5 and math.isfinite(dm_crowd_unb) and dm_crowd_unb >= 0.75 and (not rp_bound_close):
        veto_reasons.append("SUB_HALF_ARCSEC_OPTICAL_BLEND")
    if rp_unbound_close:
        veto_reasons.append("UNBOUND_RESOLVED_PAIR")
    # Trap #7: NEVER refute distant MW/LMC/SMC Cepheids on qso_candidates alone!
    if in_agn or (
        in_qso
        and qso_lbl == "quasar"
        and math.isfinite(qso_prob)
        and qso_prob >= 0.95
        and (not in_mc_cone)
        and ((not math.isfinite(plx_snr)) or plx_snr < 3.0)
        and ztf_an
        and (not ztf_var)
    ):
        veto_reasons.append("AGN_QSO_INTERLOPER")

    if veto_reasons:
        return {
            "final_bucket": BUCKET_B5_REFUTED,
            "sub_tier": "REFUTED",
            "veto_reasons": "|".join(veto_reasons),
        }

    # 2. Internal DR4 reclassification / RR Lyrae & LPV overlap / Leavitt ridge mismatch -> B3
    b3_reasons: list[str] = []
    if in_rrl:
        b3_reasons.append("DUAL_CEPHEID_RRLYRAE_OVERLAP")
    elif clf_best == "RR":
        b3_reasons.append("DR4_CLASSIFIER_RRLYRAE_CONFLICT")
    if pl_mis:
        b3_reasons.append("LEAVITT_RIDGE_TYPE_MISMATCH")
    if in_lpv or clf_best == "LPV":
        b3_reasons.append("DUAL_CEPHEID_LPV_OVERLAP")
    if cep_type == "T2CEP" and math.isfinite(cep_p) and cep_p > 70.0:
        b3_reasons.append("T2CEP_GT70D_LPV_RVTAU_OVERLAP")
    if b3_reasons:
        return {
            "final_bucket": BUCKET_B3_RECLASS_OR_RRL_OVERLAP,
            "sub_tier": "RECLASS_OR_RRL_OVERLAP",
            "veto_reasons": "|".join(b3_reasons),
        }

    # 3. Binary or Photometrically Crowded Cepheids (valuable for masses; bias H0 if unflagged!) -> B2
    nss_st = str(row.get("nss_orb_solution_type", "") or "").strip()
    nss_orb_p = to_finite_float(row.get("nss_orb_period_d"))
    # Separate true NSS binary orbits from Gaia's Pulsation RV fits (and SB1 locked on P_puls!).
    nss_is_true_binary = bool(
        (nss_st in NSS_BINARY_SOLUTION_TYPES)
        and (
            nss_st not in ("SB1", "SB1C", "SB1ScanAngleK1", "SB1ScanAngleK12")
            or (not math.isfinite(nss_orb_p))
            or (not math.isfinite(cep_p))
            or (abs(nss_orb_p / max(cep_p, 1e-4) - 1.0) > 0.05)
        )
    )
    cep_rv_orb = math.isfinite(to_finite_float(row.get("source_orbital_period"))) and float(row.get("source_orbital_period")) > 0.0
    in_accel = is_true_flag(row.get("in_nss_acceleration_astro"))
    in_nls = is_true_flag(row.get("in_nss_non_linear_spectro"))
    in_vim = is_true_flag(row.get("in_nss_vim_fl"))
    ruwe = to_finite_float(row.get("ruwe"))
    high_ruwe = bool(math.isfinite(ruwe) and ruwe >= 1.4)
    severe_crowd = bool(math.isfinite(dm_crowd_unb) and dm_crowd_unb >= 0.35 and (not rp_bound_close))
    modest_crowd = bool((not severe_crowd) and math.isfinite(dm_crowd_tot) and dm_crowd_tot >= 0.05)
    sat_halo = bool(math.isfinite(brightest_halo_g) and brightest_halo_g < 8.0 and (not halo_phys))
    phot_sp_ztf_ok = bool(sp_phot and ztf_an and ztf_pm == "MATCH_1X")
    blue_dilut = bool(
        ztf_an and ztf_pm == "MATCH_1X"
        and ztf_chrom == "DILUTED_OR_ACHROMATIC_BLUE_COMP_OR_EB"
        and cep_type == "DCEP"
    )

    b2_reasons: list[str] = []
    if nss_is_true_binary:
        b2_reasons.append(f"NSS_BINARY_{nss_st}")
    if cep_rv_orb:
        b2_reasons.append("GAIA_CEPHEID_RV_ORBIT")
    if in_accel:
        b2_reasons.append("NSS_ASTROMETRIC_ACCELERATION")
    if in_nls:
        b2_reasons.append("NSS_NON_LINEAR_SPECTRO")
    if in_vim:
        b2_reasons.append("NSS_VIM_BINARY")
    if rp_bound_close or has_comov_close:
        b2_reasons.append("RESOLVED_PHYSICAL_COMPANION_2P5ARC")
    if high_ruwe:
        b2_reasons.append("HIGH_RUWE_ASTROMETRIC_BINARY")
    if sp_astro:
        b2_reasons.append("ASTROMETRIC_SCANANGLE_UNRESOLVED_PAIR")
    if phot_sp_ztf_ok:
        b2_reasons.append("PHOT_SCANANGLE_CONTAM_ZTF_CONFIRMED")
    if severe_crowd:
        b2_reasons.append("SEVERE_CROWDING_BIAS_2P5ARC_GE_0P35MAG")
    elif modest_crowd:
        b2_reasons.append("CROWDING_BIAS_LEAVITT_GE_0P05MAG")
    if sat_halo:
        b2_reasons.append("BRIGHT_SATURATING_HALO_LT8MAG")
    if blue_dilut:
        b2_reasons.append("ZTF_CHROMATIC_BLUE_COMPANION_DILUTION")

    if b2_reasons:
        is_orbital_or_astro = bool(
            nss_is_true_binary
            or any(
                k in b2_reasons
                for k in (
                    "GAIA_CEPHEID_RV_ORBIT",
                    "NSS_ASTROMETRIC_ACCELERATION",
                    "NSS_NON_LINEAR_SPECTRO",
                    "NSS_VIM_BINARY",
                    "HIGH_RUWE_ASTROMETRIC_BINARY",
                    "ASTROMETRIC_SCANANGLE_UNRESOLVED_PAIR",
                )
            )
        )
        if is_orbital_or_astro:
            sub = TIER_B2_BINARY_ORBIT_OR_RV
        elif blue_dilut and not (severe_crowd or modest_crowd):
            sub = TIER_B2_CHROMATIC_BLUE_COMP
        else:
            sub = TIER_B2_CROWDING_BIASED
        return {
            "final_bucket": BUCKET_B2_BINARY_OR_CROWDED,
            "sub_tier": sub,
            "veto_reasons": "|".join(b2_reasons),
        }

    # 4. Borderline quality / soft cross-table conflicts / symmetric low-amp T2CEP EB/ROT risk -> B4
    b4_reasons: list[str] = []
    if is_true_flag(row.get("pl_cloud_overluminous_fg_flag")):
        b4_reasons.append("MC_CONE_OVERLUMINOUS_CHECK_MEMBERSHIP")
    if in_rot:
        b4_reasons.append("SOFT_CONFLICT_VARI_ROTATION")
    if in_mso:
        b4_reasons.append("SOFT_CONFLICT_VARI_MS_OSCILLATOR")
    if clf_best in ("ECL", "ELL", "RS"):
        b4_reasons.append("SOFT_CONFLICT_VARI_CLF_EB_RS")
    if in_yso:
        b4_reasons.append("SOFT_CONFLICT_VARI_YSO")
    n_ep_g = to_finite_float(row.get("num_clean_epochs_g"))
    if math.isfinite(n_ep_g) and n_ep_g < 15:
        b4_reasons.append("LOW_GAIA_EPOCHS_LT15")
    if ztf_an and (ztf_pm == "NO_MATCH") and (not is_true_flag(row.get("ztf_is_alias"))):
        b4_reasons.append("ZTF_PERIOD_MISMATCH")

    phi_r = to_finite_float(row.get("phi_rise"))
    r21_v = to_finite_float(row.get("r21_g"))
    amp_g = to_finite_float(row.get("peak_to_peak_g"))
    if (
        cep_type == "T2CEP"
        and math.isfinite(phi_r) and 0.45 <= phi_r <= 0.55
        and ((not math.isfinite(r21_v)) or r21_v < 0.20)
        and math.isfinite(amp_g) and amp_g < 0.25
    ):
        b4_reasons.append("SYMMETRIC_LOW_AMP_T2CEP_EB_ROT_RISK")
    if (
        cep_type == "T2CEP"
        and ztf_an and ztf_pm == "MATCH_1X"
        and ztf_chrom == "DILUTED_OR_ACHROMATIC_BLUE_COMP_OR_EB"
        and math.isfinite(phi_r) and phi_r >= 0.43
    ):
        b4_reasons.append("ZTF_ACHROMATIC_SYM_T2CEP_EB_ROT_CAND")

    if b4_reasons:
        return {
            "final_bucket": BUCKET_B4_BORDERLINE_QUALITY,
            "sub_tier": "BORDERLINE_OR_CONFLICT",
            "veto_reasons": "|".join(b4_reasons),
        }

    # 5. Clean Gold Distance-Ladder Cepheids -> B1
    if cep_type == "DCEP":
        sub = TIER_B1_DCEP_GOLD
    elif cep_type == "T2CEP":
        sub = TIER_B1_T2CEP_CLEAN
    else:
        sub = TIER_B1_ACEP_CLEAN
    return {
        "final_bucket": BUCKET_B1_GOLD_CEPHEID,
        "sub_tier": sub,
        "veto_reasons": "",
    }


__all__ = [
    "ALL_BUCKETS",
    "BUCKET_B1_GOLD_CEPHEID",
    "BUCKET_B2_BINARY_OR_CROWDED",
    "BUCKET_B3_RECLASS_OR_RRL_OVERLAP",
    "BUCKET_B4_BORDERLINE_QUALITY",
    "BUCKET_B5_REFUTED",
    "GAIA_DR3_EPOCH_YEAR",
    "GAIA_DR4_EPOCH_YEAR",
    "J2000_EPOCH_YEAR",
    "LMC_MU_MAG",
    "NSS_BINARY_SOLUTION_TYPES",
    "NSS_PRIORITY",
    "NSS_PULSATION_SOLUTION_TYPES",
    "SAFE_NA_VALUES",
    "SMC_MU_MAG",
    "TIER_B1_ACEP_CLEAN",
    "TIER_B1_DCEP_GOLD",
    "TIER_B1_T2CEP_CLEAN",
    "TIER_B2_BINARY_ORBIT_OR_RV",
    "TIER_B2_CHROMATIC_BLUE_COMP",
    "TIER_B2_CROWDING_BIASED",
    "WESENHEIT_COEFF_G",
    "WISE_W1_SAT_GUARD_MAG",
    "_fast_alias_mask_sorted",
    "analyze_ztf_cepheid_lightcurve",
    "angular_sep_arcsec",
    "classify_c027_cepheid",
    "classify_host_environment",
    "classify_vsx_cepheid",
    "compute_neowise_visit_metrics",
    "dumps_strict_json",
    "evaluate_cepheid_crowding_and_halo",
    "evaluate_leavitt_pl_consistency",
    "evaluate_nss_resolved_pair_kinematics",
    "evaluate_spurious_scanangle_cepheid",
    "is_true_flag",
    "load_ztf_curve_any",
    "parse_nss_rp_physical_flags",
    "predict_leavitt_mwg",
    "primary_cepheid_period_d",
    "propagate_ra_dec",
    "repair_utf8_mojibake",
    "sanitize_json",
    "to_finite_float",
    "validate_gaia_source_ids",
]
