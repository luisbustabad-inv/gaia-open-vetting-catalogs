"""Astrometric neighbor/halo vetting, 2D PM covariance, ``unWISE W3`` shifts & microlensing hygiene.

Covers empirical traps:
- **Trap #5**: Close PSF blends (``<= 6"``) & bright-star halo glare (``6"-30"``) + Sirius-like binaries.
- **Trap #9**: Direct epoch-2010.4 ``unWISE W3`` (``12 um``) sub-pixel centroid shift check.
- **Trap #10**: Full 2D Gaia proper-motion covariance ``Q = mu^T C^-1 mu``.
- **Trap #22**: IEEE-754 ``1-ULP`` pinned errors (``< 1e-6``), Holl+23 ``scanangle_red_chi2 <= 25``,
  and strictly gated Gould (2000) isolated lens mass ``M_lens = theta_E / (8.14415 * pi_E)``.
"""

from __future__ import annotations

import math
from typing import Any

from .ids_and_io import to_finite_float

# Empty gap [1e-8, 3e-4) separates IEEE-754 1-ULP roundoff from real Paczynski posteriors.
MIN_PHYSICAL_PARAM_ERR = 1e-6

# Gould (2000) constant: kappa = 4 G M_sun / (c^2 AU) in mas / M_sun.
KAPPA_MAS_PER_MSUN = 8.14415


def is_self_match_neighbor(
    sid0: str,
    g0: float,
    nb_sid: str,
    nb_g: float,
    sep_arcsec: float,
    *,
    max_self_sep: float = 0.35,
    max_dg: float = 0.60,
) -> bool:
    """Return True if a neighbor-cone row is the target itself (handles DR3/DR4 split IDs)."""
    key = str(sid0).strip()
    if key.lower() not in ("", "none", "<na>", "nan", "null") and key == str(nb_sid).strip():
        return True
    sep = to_finite_float(sep_arcsec)
    g_t = to_finite_float(g0)
    g_n = to_finite_float(nb_g)
    if math.isfinite(sep) and sep <= float(max_self_sep):
        if not (math.isfinite(g_t) and math.isfinite(g_n)) or abs(g_n - g_t) <= float(max_dg):
            return True
    return False


def classify_bright_halo_contamination(
    target_gmag: float,
    nb_sep_arcsec: float,
    nb_gmag: float,
) -> str:
    """Canonical Trap #5 PSF-blend and bright-star halo-glare classifier (``<= 30"``)."""
    sep = to_finite_float(nb_sep_arcsec)
    tg = to_finite_float(target_gmag)
    ng = to_finite_float(nb_gmag)
    if math.isfinite(sep) and 0.0 <= sep <= 2.5:
        return "GAIA_NEIGHBOR_BLEND_2P5ARC"
    if not (math.isfinite(sep) and sep >= 0.0 and math.isfinite(tg) and math.isfinite(ng)):
        return "UNKNOWN_NEIGHBOR_DATA"
    dg = tg - ng
    if sep <= 6.0 and ng <= tg + 1.0:
        return "GAIA_WING_BLEND_6ARC"
    if sep <= 12.0 and ng <= 14.5 and dg >= 3.0:
        return "BRIGHT_STAR_HALO_GLARE_30ARC"
    if sep <= 20.0 and ng <= 12.5 and dg >= 4.0:
        return "BRIGHT_STAR_HALO_GLARE_30ARC"
    if sep <= 30.0 and ng <= 10.5 and dg >= 5.0:
        return "BRIGHT_STAR_HALO_GLARE_30ARC"
    return "CLEAN_ISOLATED"


def is_comoving_sirius_like_binary(
    plx1: float,
    plx_err1: float,
    plx2: float,
    plx_err2: float,
    *,
    max_plx_sigma: float = 3.0,
    min_plx_snr: float = 5.0,
) -> bool:
    """Return True if a bright halo neighbor shares a consistent positive parallax with the target.

    Tests radial distance consistency (necessary condition for bright-halo wide-binary rescue
    in ``C008``/``C009``); full 3D comoving confirmation additionally checks proper-motion
    consistency (e.g., via :func:`proper_motion_chi2_2d`).
    """
    p1, e1 = to_finite_float(plx1), to_finite_float(plx_err1)
    p2, e2 = to_finite_float(plx2), to_finite_float(plx_err2)
    if not all(math.isfinite(v) for v in (p1, e1, p2, e2)) or e1 <= 0.0 or e2 <= 0.0:
        return False
    if p1 <= 0.0 or p2 <= 0.0:
        return False
    if (p1 / e1) < float(min_plx_snr) or (p2 / e2) < float(min_plx_snr):
        return False
    return abs(p1 - p2) / math.hypot(e1, e2) <= float(max_plx_sigma)


def proper_motion_chi2_2d(
    pmra: float,
    pmra_err: float,
    pmdec: float,
    pmdec_err: float,
    pmra_pmdec_corr: float = 0.0,
) -> tuple[float, float]:
    """Trap #10 exact 2D proper-motion covariance test ``(Q, sqrt(Q))``."""
    mx, sx = to_finite_float(pmra), to_finite_float(pmra_err)
    my, sy = to_finite_float(pmdec), to_finite_float(pmdec_err)
    rho = to_finite_float(pmra_pmdec_corr)
    if not math.isfinite(rho):
        rho = 0.0
    if not all(math.isfinite(v) for v in (mx, sx, my, sy)) or sx <= 0.0 or sy <= 0.0:
        return float("nan"), float("nan")
    if abs(rho) >= 0.999999:
        return float("nan"), float("nan")
    zx = mx / sx
    zy = my / sy
    q = (zx * zx + zy * zy - 2.0 * rho * zx * zy) / (1.0 - rho * rho)
    if not math.isfinite(q) or q < 0.0:
        return float("nan"), float("nan")
    return float(q), float(math.sqrt(q))


def is_shifted_wise_w3_centroid(
    offset_arcsec: float,
    offset_sigma: float,
    *,
    w3_img_snr: float = 10.0,
    max_offset_arcsec: float = 2.0,
    max_offset_sigma: float = 4.0,
    min_img_snr: float = 2.5,
) -> bool:
    """Trap #9: detect unseen background galaxy blends pulling the epoch-2010.4 ``unWISE W3`` centroid."""
    off = to_finite_float(offset_arcsec)
    sig = to_finite_float(offset_sigma)
    snr = to_finite_float(w3_img_snr)
    if math.isfinite(snr) and snr < float(min_img_snr):
        return True
    if not (math.isfinite(off) and math.isfinite(sig)):
        return False
    return bool(off > float(max_offset_arcsec) and sig > float(max_offset_sigma))


def evaluate_microlens_posterior_hygiene(
    *,
    pi_e: float,
    pi_e_err: float,
    theta_e_mas: float,
    theta_e_err_mas: float,
    u0: float = float("nan"),
    u0_err: float = float("nan"),
    paczynski3_chi2_dof: float = float("nan"),
    source_parallax_mas: float = float("nan"),
    source_parallax_err_mas: float = float("nan"),
    scanangle_sig24: float = float("nan"),
    scanangle_red_chi2: float = float("nan"),
    halo_class: str = "CLEAN_ISOLATED",
    min_physical_err: float = MIN_PHYSICAL_PARAM_ERR,
    min_pi_e_snr: float = 3.0,
    allow_2sigma_negative_source_parallax: bool = False,
    require_unpinned_u0: bool = True,
) -> dict[str, Any]:
    """Trap #22 posterior validator & Gould (2000) isolated lens mass gate.

    Strict defaults (``min_pi_e_snr=3.0``, ``source_parallax_mas >= 0``,
    ``require_unpinned_u0=True``) reproduce the 6 strict ``C022`` lens masses.
    Passing ``min_pi_e_snr=2.5, allow_2sigma_negative_source_parallax=True`` with
    ``source_parallax_err_mas`` reproduces the 8 catalog-level ``C022`` masses.
    """
    pe = to_finite_float(pi_e)
    pe_e = to_finite_float(pi_e_err)
    te = to_finite_float(theta_e_mas)
    te_e = to_finite_float(theta_e_err_mas)
    u0_v = to_finite_float(u0)
    u0_e = to_finite_float(u0_err)
    chi2_d = to_finite_float(paczynski3_chi2_dof)
    s_plx = to_finite_float(source_parallax_mas)
    s_plx_e = to_finite_float(source_parallax_err_mas)
    sa_sig = to_finite_float(scanangle_sig24)
    sa_rchi2 = to_finite_float(scanangle_red_chi2)

    pi_e_zero_absent = bool(math.isfinite(pe) and pe == 0.0 and not math.isfinite(pe_e))
    pi_e_pinned = bool(math.isfinite(pe) and (not math.isfinite(pe_e) or pe_e < float(min_physical_err)))
    pi_e_pos_pinned = bool(pi_e_pinned and not pi_e_zero_absent)
    u0_pinned = bool(math.isfinite(u0_v) and (not math.isfinite(u0_e) or u0_e < float(min_physical_err)))
    theta_e_neg = bool(math.isfinite(te) and te < 0.0)
    # Holl+23: real high-amplitude microlenses have scanangle_red_chi2 ~ 2000-80000;
    # genuine scan-angle artifacts fit a scan-angle sinusoid at red_chi2 <= 25.
    holl23_art = bool(
        math.isfinite(sa_sig) and sa_sig >= 8.0 and math.isfinite(sa_rchi2) and sa_rchi2 <= 25.0
    )

    pi_e_snr = (pe / pe_e) if (math.isfinite(pe) and pe > 0.0 and math.isfinite(pe_e) and pe_e >= float(min_physical_err)) else float("nan")
    te_snr = (te / te_e) if (math.isfinite(te) and te > 0.0 and math.isfinite(te_e) and te_e >= float(min_physical_err)) else float("nan")

    pi_e_valid_3sig = bool(math.isfinite(pi_e_snr) and pi_e_snr >= 3.0 and not pi_e_pinned)
    pi_e_valid = bool(math.isfinite(pi_e_snr) and pi_e_snr >= float(min_pi_e_snr) and not pi_e_pinned)
    chi2_ok = (not math.isfinite(chi2_d)) or (chi2_d <= 3.0)
    if not math.isfinite(s_plx) or s_plx >= 0.0:
        src_plx_ok = True
    elif allow_2sigma_negative_source_parallax and math.isfinite(s_plx_e) and s_plx_e > 0.0:
        src_plx_ok = bool(s_plx >= -2.0 * s_plx_e)
    else:
        src_plx_ok = False
    halo_ok = str(halo_class or "CLEAN_ISOLATED").strip() not in (
        "GAIA_NEIGHBOR_BLEND_2P5ARC",
    )
    theta_e_valid_3sig = bool(
        math.isfinite(te_snr)
        and te_snr >= 3.0
        and not theta_e_neg
        and chi2_ok
        and src_plx_ok
        and halo_ok
        and not holl23_art
    )

    alg_mass = float("nan")
    alg_mass_err = float("nan")
    if pi_e_valid and theta_e_valid_3sig:
        alg_mass = float(te / (KAPPA_MAS_PER_MSUN * pe))
        alg_mass_err = float(alg_mass * math.hypot(te_e / te, pe_e / pe))

    u0_gate_ok = (not require_unpinned_u0) or (not u0_pinned)
    lens_mass = alg_mass if u0_gate_ok else float("nan")
    lens_mass_err = alg_mass_err if u0_gate_ok else float("nan")

    return {
        "pi_e_zero_absent": pi_e_zero_absent,
        "pi_e_pinned_or_1ulp": pi_e_pinned,
        "pi_e_positive_pinned_or_1ulp": pi_e_pos_pinned,
        "u0_pinned_or_1ulp": u0_pinned,
        "theta_e_negative": theta_e_neg,
        "holl23_scanangle_artifact": holl23_art,
        "pi_e_snr": pi_e_snr,
        "theta_e_snr": te_snr,
        "pi_e_valid_3sig": pi_e_valid_3sig,
        "theta_e_valid_3sig": theta_e_valid_3sig,
        "algebraic_lens_mass_msun": alg_mass,
        "joint_valid_lens_mass": bool(math.isfinite(lens_mass)),
        "lens_mass_msun": lens_mass,
        "lens_mass_err_msun": lens_mass_err,
    }
