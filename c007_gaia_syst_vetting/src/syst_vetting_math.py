"""Pure deterministic mathematics and classification logic for Color #7.

Covers all N = 302 ZTF-visible (dec > -28 deg) Gaia DR3 machine-learning
symbiotic star (``SYST``) candidates, separating genuine S-type and D-type
symbiotic binaries from Mira/SR pulsators, short-period variables, flat
blends, and unvetted stars.
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np
import pandas as pd
from astropy.timeseries import BoxLeastSquares, LombScargle

# 5-bucket final classification labels
FINAL_CONFIRMED_OR_STRONG_SYST = "CONFIRMED_OR_STRONG_SYMBIOTIC"
FINAL_CANDIDATE_SYST = "CANDIDATE_SYMBIOTIC_NEEDS_SPEC"
FINAL_LPV_MIRA_CONTAMINANT = "LIKELY_LPV_MIRA_OR_SR_CONTAMINANT"
FINAL_NON_SYST_SHORT_OR_HOT = "NON_SYMBIOTIC_SHORT_PERIOD_OR_HOT"
FINAL_FP_FLAT_OR_INSUFF = "FALSE_POSITIVE_FLAT_BLENDED_OR_UNVETTED"

GAIA_DR3_EPOCH_MJD = 57388.5  # J2016.0
DAYS_PER_JULIAN_YEAR = 365.25
SIDEREAL_FREQ_INV_DAY = 1.002737909350795


def angular_separation_arcsec(ra1: Any, dec1: Any, ra2: Any, dec2: Any) -> Any:
    """Compute exact spherical angular separation (arcsec) using the Vincenty formula."""
    was_scalar = all(np.ndim(v) == 0 for v in (ra1, dec1, ra2, dec2))
    r1 = np.radians(np.asarray(ra1, dtype=np.float64))
    d1 = np.radians(np.asarray(dec1, dtype=np.float64))
    r2 = np.radians(np.asarray(ra2, dtype=np.float64))
    d2 = np.radians(np.asarray(dec2, dtype=np.float64))
    dr = r2 - r1
    sin_d1, cos_d1 = np.sin(d1), np.cos(d1)
    sin_d2, cos_d2 = np.sin(d2), np.cos(d2)
    sin_dr, cos_dr = np.sin(dr), np.cos(dr)
    num = np.hypot(cos_d2 * sin_dr, cos_d1 * sin_d2 - sin_d1 * cos_d2 * cos_dr)
    den = sin_d1 * sin_d2 + cos_d1 * cos_d2 * cos_dr
    sep = np.degrees(np.arctan2(num, den)) * 3600.0
    return float(sep.item()) if was_scalar else sep


def propagate_ra_dec(
    ra_deg: Any,
    dec_deg: Any,
    pmra_mas_yr: Any,
    pmdec_mas_yr: Any,
    mjd_from: float,
    mjd_to: Any,
) -> tuple[Any, Any]:
    """Linearly propagate equatorial coordinates across epochs with RA wrap and cos(dec) scaling."""
    was_scalar = all(np.ndim(v) == 0 for v in (ra_deg, dec_deg, pmra_mas_yr, pmdec_mas_yr, mjd_to))
    ra = np.asarray(ra_deg, dtype=np.float64)
    dec = np.asarray(dec_deg, dtype=np.float64)
    pmra = np.where(np.isfinite(pmra_mas_yr), np.asarray(pmra_mas_yr, dtype=np.float64), 0.0)
    pmdec = np.where(np.isfinite(pmdec_mas_yr), np.asarray(pmdec_mas_yr, dtype=np.float64), 0.0)
    dt_yr = (np.asarray(mjd_to, dtype=np.float64) - float(mjd_from)) / DAYS_PER_JULIAN_YEAR

    new_dec = np.clip(dec + (pmdec * dt_yr) / 3.6e6, -90.0, 90.0)
    cos_dec = np.maximum(np.cos(np.radians(dec)), 1e-6)
    new_ra = np.mod(ra + (pmra * dt_yr) / (3.6e6 * cos_dec), 360.0)
    if was_scalar:
        return float(new_ra.item()), float(new_dec.item())
    return new_ra, new_dec


def gaia_abs_mag_g(g_mag: Any, parallax_mas: Any) -> Any:
    """Compute Gaia DR3 absolute magnitude M_G, returning NaN for non-positive parallax."""
    was_scalar = np.ndim(g_mag) == 0 and np.ndim(parallax_mas) == 0
    g = np.asarray(g_mag, dtype=np.float64)
    plx = np.asarray(parallax_mas, dtype=np.float64)
    ok = np.isfinite(g) & np.isfinite(plx) & (plx > 0.0)
    out = np.full(np.broadcast(g, plx).shape, np.nan, dtype=np.float64)
    gb, pb = np.broadcast_arrays(g, plx)
    out[ok] = gb[ok] + 5.0 * np.log10(pb[ok]) - 10.0
    return float(out.item()) if was_scalar else out


def riello_c_star(bp_rp: Any, excess_factor: Any) -> Any:
    """Compute Riello et al. (2021) corrected BP/RP flux excess factor C*."""
    was_scalar = np.ndim(bp_rp) == 0 and np.ndim(excess_factor) == 0
    c = np.asarray(bp_rp, dtype=np.float64)
    e = np.asarray(excess_factor, dtype=np.float64)
    cb, eb = np.broadcast_arrays(c, e)
    f = np.where(
        cb < 0.5,
        1.154360 + 0.033772 * cb + 0.032277 * cb**2,
        np.where(
            cb < 4.0,
            1.162004 + 0.011464 * cb + 0.049255 * cb**2 - 0.005879 * cb**3,
            1.057572 + 0.140537 * cb,
        ),
    )
    out = eb - f
    return float(out.item()) if was_scalar else out


def riello_sigma_c_star(g_mag: Any) -> Any:
    """Compute Riello et al. (2021) G-dependent scatter envelope sigma_C*(G)."""
    was_scalar = np.ndim(g_mag) == 0
    g = np.asarray(g_mag, dtype=np.float64)
    out = 0.0059898 + 8.817481e-12 * np.power(np.maximum(g, 0.0), 7.618399)
    return float(out.item()) if was_scalar else out


def is_diurnal_alias(freq_inv_day: Any, tol: float = 0.025) -> Any:
    """Return True if a frequency lies near solar or sidereal diurnal aliases (0.5, 1, 2, 3, 4 c/d)."""
    was_scalar = np.ndim(freq_inv_day) == 0
    f = np.asarray(freq_inv_day, dtype=np.float64)
    bad = np.zeros(f.shape, dtype=bool)
    for k in (0.5, 1.0, 2.0, 3.0, 4.0):
        bad |= np.abs(f - k) <= tol
        bad |= np.abs(f - k * SIDEREAL_FREQ_INV_DAY) <= tol
    return bool(bad.item()) if was_scalar else bad


def classify_ir_sed(
    j_mag: float,
    h_mag: float,
    k_mag: float,
    w1_mag: float,
    w2_mag: float,
    w3_mag: float,
    w4_mag: float,
) -> dict[str, Any]:
    """Classify 2MASS + AllWISE infrared SED colors into S-type, D-type, non-giant, or insufficient."""
    def _diff(a: float, b: float) -> float:
        """Return a - b when both magnitudes are finite, else NaN."""
        return float(a - b) if (np.isfinite(a) and np.isfinite(b)) else float("nan")

    j_h = _diff(j_mag, h_mag)
    h_k = _diff(h_mag, k_mag)
    k_w3 = _diff(k_mag, w3_mag)
    w1_w2 = _diff(w1_mag, w2_mag)
    w3_w4 = _diff(w3_mag, w4_mag)

    # Akras et al. (2019) style separation between dusty D-type, normal giant S-type, and hot/non-giant.
    if (np.isfinite(h_k) and h_k >= 1.0 and np.isfinite(w1_w2) and w1_w2 >= 0.5) or (
        np.isfinite(k_w3) and k_w3 >= 2.5 and np.isfinite(w1_w2) and w1_w2 >= 0.45
    ):
        sed_class = "D_TYPE_DUSTY"
    elif np.isfinite(j_h) and j_h >= 0.65 and np.isfinite(h_k) and (0.15 <= h_k < 1.0):
        sed_class = "S_TYPE_GIANT"
    elif np.isfinite(j_h) and j_h < 0.55 and np.isfinite(h_k) and h_k < 0.25:
        sed_class = "HOT_OR_NON_GIANT"
    else:
        sed_class = "INSUFFICIENT_IR"

    return {
        "j_h": j_h,
        "h_k": h_k,
        "k_w3": k_w3,
        "w1_w2": w1_w2,
        "w3_w4": w3_w4,
        "ir_sed_class": sed_class,
    }


def compute_symbiotic_uv_excess(
    g_mag: float,
    bp_rp: float,
    fuv_mag: float,
    nuv_mag: float,
) -> dict[str, Any]:
    """Detect hot ionizing-companion UV excess in red giants using GALEX FUV/NUV minus Gaia G."""
    fuv_g = float(fuv_mag - g_mag) if (np.isfinite(fuv_mag) and np.isfinite(g_mag)) else float("nan")
    nuv_g = float(nuv_mag - g_mag) if (np.isfinite(nuv_mag) and np.isfinite(g_mag)) else float("nan")

    has_uv = False
    if np.isfinite(bp_rp) and bp_rp >= 1.5:
        fuv_hit = np.isfinite(fuv_mag) and (fuv_mag < 23.0) and np.isfinite(fuv_g) and (fuv_g < 9.5)
        nuv_thresh = 6.5 if bp_rp >= 2.0 else 5.0
        nuv_hit = np.isfinite(nuv_g) and (nuv_g < nuv_thresh)
        has_uv = bool(fuv_hit or nuv_hit)

    return {"fuv_minus_g": fuv_g, "nuv_minus_g": nuv_g, "has_uv_excess": has_uv}


def classify_vsx_symbiotic_type(vsx_name: Any, vsx_type: Any) -> str:
    """Group AAVSO VSX entries into known symbiotic, LPV/Mira, other non-symbiotic, Gaia auto, or absent."""
    name = "" if vsx_name is None or (isinstance(vsx_name, float) and not np.isfinite(vsx_name)) else str(vsx_name).strip()
    vtype = "" if vsx_type is None or (isinstance(vsx_type, float) and not np.isfinite(vsx_type)) else str(vsx_type).strip()

    if not name and not vtype:
        return "NOT_IN_VSX"
    if name.upper().startswith("GAIA DR3"):
        return "VSX_GAIA_AUTO"

    # Split composite VSX types like "ZAND+EA", "SR:", or "M/E".
    tokens = {
        tok.strip().upper().rstrip(":")
        for tok in vtype.replace("+", "/").replace("|", "/").replace(" ", "/").split("/")
        if tok.strip()
    }
    syst_tokens = {"ZAND", "SYST", "NC", "NB"}
    lpv_tokens = {"M", "SR", "SRA", "SRB", "SRC", "SRD", "L", "LB", "LC", "LPV", "OSARG"}
    other_tokens = {
        "EA", "EB", "EW", "ELL", "ROT", "BY", "RS", "UG", "NL", "AM",
        "CV", "RR", "CEP", "DSCT", "YSO", "TTS", "GCAS", "BE", "RCB", "AGN", "QSO",
    }

    if tokens & syst_tokens:
        return "VSX_KNOWN_SYST"
    if tokens & lpv_tokens:
        return "VSX_KNOWN_LPV_MIRA"
    if tokens & other_tokens:
        return "VSX_KNOWN_OTHER_NON_SYST"
    return "VSX_OTHER"


def _compute_ls_r2(t: np.ndarray, y: np.ndarray, dy: np.ndarray, period_d: float) -> float:
    """Compute weighted sinusoidal R^2 explained variance at ``period_d``."""
    if len(t) < 6 or not np.isfinite(period_d) or period_d <= 0.0:
        return 0.0
    w = 1.0 / np.maximum(dy, 1e-3) ** 2
    w_mean = float(np.sum(w * y) / np.sum(w))
    sst = float(np.sum(w * (y - w_mean) ** 2))
    if sst <= 0.0:
        return 0.0
    omega = 2.0 * np.pi / period_d
    x_mat = np.column_stack([np.ones_like(t), np.cos(omega * t), np.sin(omega * t)])
    sw = np.sqrt(w)
    beta, *_ = np.linalg.lstsq(x_mat * sw[:, None], y * sw, rcond=None)
    resid = y - x_mat @ beta
    sse = float(np.sum(w * resid**2))
    return float(max(0.0, 1.0 - sse / sst))


def _compute_bls_r2(t: np.ndarray, y_rel: np.ndarray, dy: np.ndarray, period_d: float, duration_d: float) -> float:
    """Compute weighted box-eclipse R^2 explained variance at ``(period_d, duration_d)``."""
    if len(t) < 10 or not np.isfinite(period_d) or period_d <= 0.0:
        return 0.0
    w = 1.0 / np.maximum(dy, 1e-3) ** 2
    w_mean = float(np.sum(w * y_rel) / np.sum(w))
    sst = float(np.sum(w * (y_rel - w_mean) ** 2))
    if sst <= 0.0:
        return 0.0
    phase = ((t - t[0]) / period_d) % 1.0
    half_phi = 0.5 * min(duration_d / period_d, 0.25)
    # Test a coarse grid of box centers to locate the best-fitting dip phase.
    best_sse = sst
    for phi0 in np.linspace(0.0, 1.0, 40, endpoint=False):
        dphi = np.abs(((phase - phi0 + 0.5) % 1.0) - 0.5)
        in_box = dphi <= half_phi
        n_in = int(np.sum(in_box))
        n_out = int(len(t) - n_in)
        if n_in < 2 or n_out < 5:
            continue
        mu_in = float(np.sum(w[in_box] * y_rel[in_box]) / np.sum(w[in_box]))
        mu_out = float(np.sum(w[~in_box] * y_rel[~in_box]) / np.sum(w[~in_box]))
        if mu_in <= mu_out:
            continue
        sse = float(np.sum(w[in_box] * (y_rel[in_box] - mu_in) ** 2) + np.sum(w[~in_box] * (y_rel[~in_box] - mu_out) ** 2))
        if sse < best_sse:
            best_sse = sse
    return float(max(0.0, 1.0 - best_sse / sst))


def _count_distinct_nights(mjds: np.ndarray, gap_days: float = 0.5) -> int:
    """Count distinct observing nights separated by at least ``gap_days``."""
    if len(mjds) == 0:
        return 0
    s = np.sort(mjds)
    return int(1 + np.sum(np.diff(s) > gap_days))


def analyze_syst_ztf_lightcurve(df_ztf: pd.DataFrame | None, g_mag: float) -> dict[str, Any]:
    """Analyze an unclipped dual-band ZTF DR curve for symbiotic outbursts, Miras, or short periods."""
    out: dict[str, Any] = {
        "ztf_n_total": 0,
        "ztf_n_g": 0,
        "ztf_n_r": 0,
        "ztf_baseline_d": float("nan"),
        "ztf_amp_p98_p02": float("nan"),
        "ztf_amp_g": float("nan"),
        "ztf_amp_r": float("nan"),
        "ztf_chi2_red": float("nan"),
        "ztf_n_outburst_nights": 0,
        "ztf_best_period_d": float("nan"),
        "ztf_best_r2": float("nan"),
        "ztf_short_period_d": float("nan"),
        "ztf_short_r2": float("nan"),
        "ztf_long_period_d": float("nan"),
        "ztf_long_r2": float("nan"),
        "ztf_var_class": "INSUFFICIENT_ZTF",
    }

    if df_ztf is None or df_ztf.empty or "mag" not in df_ztf.columns:
        if np.isfinite(g_mag) and g_mag < 12.2:
            out["ztf_var_class"] = "SATURATED_BRIGHT_STAR"
        return out

    df = df_ztf.copy()
    if "catflags" in df.columns:
        df = df[pd.to_numeric(df["catflags"], errors="coerce").fillna(1) == 0]
    mjd = pd.to_numeric(df["mjd"], errors="coerce")
    mag = pd.to_numeric(df["mag"], errors="coerce")
    magerr = pd.to_numeric(df["magerr"], errors="coerce")
    fc = df["filtercode"].astype(str).str.strip().str.lower() if "filtercode" in df.columns else pd.Series("zr", index=df.index)
    valid = np.isfinite(mjd) & np.isfinite(mag) & np.isfinite(magerr) & (mag < 99.0) & (magerr > 0.0) & fc.isin(["zg", "zr"])
    df = df.loc[valid].copy()
    df["mjd"] = mjd.loc[valid].to_numpy(dtype=np.float64)
    df["mag"] = mag.loc[valid].to_numpy(dtype=np.float64)
    df["magerr"] = magerr.loc[valid].to_numpy(dtype=np.float64)
    df["fc"] = fc.loc[valid].to_numpy()

    n_tot = int(len(df))
    out["ztf_n_total"] = n_tot
    if n_tot == 0:
        if np.isfinite(g_mag) and g_mag < 12.2:
            out["ztf_var_class"] = "SATURATED_BRIGHT_STAR"
        return out

    df_g = df[df["fc"] == "zg"]
    df_r = df[df["fc"] == "zr"]
    out["ztf_n_g"] = int(len(df_g))
    out["ztf_n_r"] = int(len(df_r))

    if n_tot < 30:
        if np.isfinite(g_mag) and g_mag < 12.2:
            out["ztf_var_class"] = "SATURATED_BRIGHT_STAR"
        return out

    # Align zg and zr to a common quiescent median without clipping bright outbursts!
    parts = []
    outburst_mjds = []
    for sub, key in ((df_g, "g"), (df_r, "r")):
        if len(sub) >= 10:
            med_b = float(np.median(sub["mag"]))
            amp_b = float(np.percentile(sub["mag"], 98) - np.percentile(sub["mag"], 2))
            out[f"ztf_amp_{key}"] = amp_b
            y_b = sub["mag"].to_numpy(dtype=np.float64) - med_b
            # Brightening is negative delta-mag: >= 0.70 mag brighter than quiescent median.
            ob_mask = y_b <= -0.70
            if np.any(ob_mask):
                outburst_mjds.append(sub["mjd"].to_numpy(dtype=np.float64)[ob_mask])
            parts.append((sub["mjd"].to_numpy(dtype=np.float64), y_b, sub["magerr"].to_numpy(dtype=np.float64)))
        elif len(sub) >= 1:
            med_b = float(np.median(sub["mag"]))
            y_b = sub["mag"].to_numpy(dtype=np.float64) - med_b
            parts.append((sub["mjd"].to_numpy(dtype=np.float64), y_b, sub["magerr"].to_numpy(dtype=np.float64)))

    t = np.concatenate([p[0] for p in parts])
    y = np.concatenate([p[1] for p in parts])
    dy = np.hypot(np.concatenate([p[2] for p in parts]), 0.015)
    order = np.argsort(t)
    t, y, dy = t[order], y[order], dy[order]

    baseline = float(t[-1] - t[0])
    amp = float(np.percentile(y, 98) - np.percentile(y, 2))
    med_y = float(np.median(y))
    chi2_red = float(np.sum(((y - med_y) / dy) ** 2) / max(1, len(y) - 1))
    n_ob_nights = _count_distinct_nights(np.concatenate(outburst_mjds)) if outburst_mjds else 0

    out["ztf_baseline_d"] = baseline
    out["ztf_amp_p98_p02"] = amp
    out["ztf_chi2_red"] = chi2_red
    out["ztf_n_outburst_nights"] = n_ob_nights

    if amp < 0.20 and chi2_red < 3.0:
        out["ztf_var_class"] = "FLAT_CONSTANT"
        return out

    # Short-period scan (0.05 to 30 d) using non-aliased LS and physical-day BLS.
    ls = LombScargle(t, y, dy)
    short_p, short_r2 = float("nan"), 0.0
    freq_s = np.linspace(1.0 / 30.0, 1.0 / 0.05, 8000)
    mask_s = ~is_diurnal_alias(freq_s)
    if np.any(mask_s):
        fs_ok = freq_s[mask_s]
        pw_s = ls.power(fs_ok)
        p_ls_s = float(1.0 / fs_ok[int(np.argmax(pw_s))])
        r2_ls_s = _compute_ls_r2(t, y, dy, p_ls_s)
        short_p, short_r2 = p_ls_s, r2_ls_s

    try:
        p_grid = np.linspace(0.05, 10.0, 2500)
        durs = np.array([0.005, 0.015, 0.030, 0.042])
        bls = BoxLeastSquares(t, y, dy)
        bls_res = bls.power(p_grid, durs)
        idx_b = int(np.argmax(bls_res.power))
        p_bls = float(bls_res.period[idx_b])
        dur_bls = float(bls_res.duration[idx_b])
        if not bool(is_diurnal_alias(1.0 / p_bls)):
            r2_bls = _compute_bls_r2(t, y, dy, p_bls, dur_bls)
            if r2_bls > short_r2:
                short_p, short_r2 = p_bls, r2_bls
    except Exception:
        pass

    out["ztf_short_period_d"] = short_p
    out["ztf_short_r2"] = short_r2

    # Long-period Mira / semi-regular pulsation scan (50 to 650 d).
    long_p, long_r2 = float("nan"), 0.0
    if baseline >= 150.0:
        f_min = max(1.0 / 650.0, 1.0 / max(baseline, 200.0))
        freq_l = np.linspace(f_min, 1.0 / 50.0, 3000)
        pw_l = ls.power(freq_l)
        p_ls_l = float(1.0 / freq_l[int(np.argmax(pw_l))])
        long_r2 = _compute_ls_r2(t, y, dy, p_ls_l)
        long_p = p_ls_l

    out["ztf_long_period_d"] = long_p
    out["ztf_long_r2"] = long_r2

    if short_r2 >= long_r2:
        out["ztf_best_period_d"] = short_p
        out["ztf_best_r2"] = short_r2
    else:
        out["ztf_best_period_d"] = long_p
        out["ztf_best_r2"] = long_r2

    # Check UV/blue chromatic excess amplitude (hot component activity in zg > zr).
    amp_g = out["ztf_amp_g"]
    amp_r = out["ztf_amp_r"]
    blue_excess_var = (
        np.isfinite(amp_g)
        and np.isfinite(amp_r)
        and (amp_g >= 0.45)
        and ((amp_g - amp_r) >= 0.35)
    )

    # Strict precedence:
    # 1. Clean short-period eclipsing/orbital/rotational non-symbiotic variable.
    if short_r2 >= 0.55 and amp >= 0.12 and np.isfinite(short_p) and 0.05 <= short_p <= 30.0:
        out["ztf_var_class"] = "SHORT_PERIOD_NON_SYST"
    # 2. Smooth periodic Mira / SR pulsation without an erratic bright outburst spike.
    elif (
        long_r2 >= 0.55
        and amp >= 0.35
        and np.isfinite(long_p)
        and 50.0 <= long_p <= 650.0
        and not blue_excess_var
    ):
        out["ztf_var_class"] = "MIRA_OR_SR_PULSATOR"
    # 3. Symbiotic-like outburst, chromatic blue excess variability, or large erratic swings.
    elif (amp >= 0.80 and long_r2 < 0.55) or (n_ob_nights >= 3 and long_r2 < 0.55) or blue_excess_var:
        out["ztf_var_class"] = "SYMBIOTIC_OUTBURST_OR_ERRATIC"
    elif chi2_red >= 4.0 and amp >= 0.20:
        out["ztf_var_class"] = "SLOW_IRREGULAR_VARIABLE"
    else:
        out["ztf_var_class"] = "FLAT_CONSTANT"
    return out


def bin_and_analyze_neowise(
    df_neo: pd.DataFrame | None,
    ra0: float,
    dec0: float,
    pmra: float = 0.0,
    pmdec: float = 0.0,
    gap_days: float = 60.0,
    min_exp: int = 3,
    sys_floor_mag: float = 0.015,
) -> dict[str, Any]:
    """Bin clean NEOWISE-R exposures into semi-annual visits and test for Mira-like IR periodicity."""
    out: dict[str, Any] = {
        "neo_n_visits": 0,
        "neo_w1_amp": float("nan"),
        "neo_w1_chi2_red": float("nan"),
        "neo_best_period_d": float("nan"),
        "neo_ls_r2": float("nan"),
        "neo_is_mira_periodic": False,
        "neo_is_variable": False,
    }
    if df_neo is None or df_neo.empty or "mjd" not in df_neo.columns or "w1mpro" not in df_neo.columns:
        return out

    mjd = pd.to_numeric(df_neo["mjd"], errors="coerce").to_numpy(dtype=np.float64)
    w1 = pd.to_numeric(df_neo["w1mpro"], errors="coerce").to_numpy(dtype=np.float64)
    w1e = pd.to_numeric(df_neo["w1sigmpro"], errors="coerce").to_numpy(dtype=np.float64)
    ra_o = pd.to_numeric(df_neo["ra"], errors="coerce").to_numpy(dtype=np.float64)
    dec_o = pd.to_numeric(df_neo["dec"], errors="coerce").to_numpy(dtype=np.float64)

    ra_exp, dec_exp = propagate_ra_dec(ra0, dec0, pmra, pmdec, GAIA_DR3_EPOCH_MJD, mjd)
    sep = angular_separation_arcsec(ra_exp, dec_exp, ra_o, dec_o)

    ok = np.isfinite(mjd) & np.isfinite(w1) & np.isfinite(w1e) & (w1e > 0.0) & (sep <= 3.0)
    if "qual_frame" in df_neo.columns:
        ok &= pd.to_numeric(df_neo["qual_frame"], errors="coerce").fillna(0).to_numpy() >= 5
    if "qi_fact" in df_neo.columns:
        ok &= pd.to_numeric(df_neo["qi_fact"], errors="coerce").fillna(0).to_numpy() >= 1
    if "saa_sep" in df_neo.columns:
        ok &= pd.to_numeric(df_neo["saa_sep"], errors="coerce").fillna(0).to_numpy() >= 5
    if "moon_masked" in df_neo.columns:
        mm = df_neo["moon_masked"].astype(str).str.strip().str.replace(".0", "", regex=False).to_numpy()
        ok &= np.isin(mm, ["00", "0", ""])

    if int(np.sum(ok)) < min_exp:
        return out

    ms, ws, es = mjd[ok], w1[ok], w1e[ok]
    order = np.argsort(ms)
    ms, ws, es = ms[order], ws[order], es[order]
    cuts = np.flatnonzero(np.diff(ms) > gap_days) + 1
    groups = np.split(np.arange(len(ms)), cuts)

    v_t, v_m, v_e = [], [], []
    for g in groups:
        if len(g) < min_exp:
            continue
        v_t.append(float(np.median(ms[g])))
        v_m.append(float(np.median(ws[g])))
        # Combine statistical error of the median with the NEOWISE systematic floor.
        stat_e = float(np.median(es[g])) / math.sqrt(len(g))
        v_e.append(math.hypot(stat_e, sys_floor_mag))

    n_vis = len(v_t)
    out["neo_n_visits"] = n_vis
    if n_vis < 2:
        return out

    vt = np.array(v_t, dtype=np.float64)
    vm = np.array(v_m, dtype=np.float64)
    ve = np.array(v_e, dtype=np.float64)

    amp = float(vm.max() - vm.min())
    w = 1.0 / ve**2
    w_mean = float(np.sum(w * vm) / np.sum(w))
    chi2_red = float(np.sum(w * (vm - w_mean) ** 2) / max(1, n_vis - 1))
    out["neo_w1_amp"] = amp
    out["neo_w1_chi2_red"] = chi2_red
    out["neo_is_variable"] = bool(n_vis >= 8 and chi2_red >= 4.0 and amp >= 0.15)

    if n_vis >= 8 and (vt[-1] - vt[0]) >= 300.0:
        # Respect the semi-annual NEOWISE-R Nyquist limit (~365 d) to prevent 182.6 d aliases.
        freqs = np.linspace(1.0 / 900.0, 1.0 / 366.0, 2000)
        pw = LombScargle(vt, vm, ve).power(freqs)
        best_p = float(1.0 / freqs[int(np.argmax(pw))])
        r2 = _compute_ls_r2(vt, vm, ve, best_p)
        out["neo_best_period_d"] = best_p
        out["neo_ls_r2"] = r2
        out["neo_is_mira_periodic"] = bool(n_vis >= 10 and amp >= 0.30 and r2 >= 0.65 and 366.0 <= best_p <= 850.0)

    return out


def classify_syst_candidate(
    in_akras_confirmed: bool,
    in_belczynski: bool,
    vsx_group: str,
    ir_sed_class: str,
    has_uv_excess: bool,
    ztf_var_class: str,
    neo_is_mira_periodic: bool,
    neo_is_variable: bool,
    n_gaia_nb_2p5: int,
    bp_rp: float,
) -> tuple[str, str, str]:
    """Assign each Gaia DR3 SYST candidate to one of 5 transparent vetting buckets."""
    known_syst = bool(in_akras_confirmed or in_belczynski or vsx_group == "VSX_KNOWN_SYST")
    is_giant_ir = ir_sed_class in ("S_TYPE_GIANT", "D_TYPE_DUSTY")

    if known_syst:
        sub = "KNOWN_D_TYPE" if ir_sed_class == "D_TYPE_DUSTY" else ("KNOWN_S_TYPE" if ir_sed_class == "S_TYPE_GIANT" else "KNOWN_SYST_CATALOG")
        return (
            FINAL_CONFIRMED_OR_STRONG_SYST,
            sub,
            f"Catalogued symbiotic star (Akras19={in_akras_confirmed}, BMM00={in_belczynski}, VSX={vsx_group})",
        )

    if ztf_var_class == "SHORT_PERIOD_NON_SYST" or vsx_group == "VSX_KNOWN_OTHER_NON_SYST":
        return (
            FINAL_NON_SYST_SHORT_OR_HOT,
            "SHORT_PERIOD_OR_NON_SYST_VSX",
            f"Short-period or non-symbiotic variable (ZTF={ztf_var_class}, VSX={vsx_group})",
        )

    if ir_sed_class == "HOT_OR_NON_GIANT" and (not np.isfinite(bp_rp) or bp_rp < 1.3):
        return (
            FINAL_NON_SYST_SHORT_OR_HOT,
            "NO_RED_GIANT_DONOR",
            "Blue/hot SED without a cool giant donor required for a symbiotic binary",
        )

    if (ztf_var_class == "MIRA_OR_SR_PULSATOR" or neo_is_mira_periodic or vsx_group == "VSX_KNOWN_LPV_MIRA") and not has_uv_excess and ztf_var_class != "SYMBIOTIC_OUTBURST_OR_ERRATIC":
        return (
            FINAL_LPV_MIRA_CONTAMINANT,
            "MIRA_OR_SR_NO_UV",
            f"Periodic Mira/SR-like pulsation without GALEX UV excess (ZTF={ztf_var_class}, NEO_Mira={neo_is_mira_periodic}, VSX={vsx_group})",
        )

    if is_giant_ir and (has_uv_excess or ztf_var_class == "SYMBIOTIC_OUTBURST_OR_ERRATIC") and n_gaia_nb_2p5 == 0:
        sub = "NEW_STRONG_UV_GIANT" if has_uv_excess else "NEW_STRONG_OUTBURST_GIANT"
        return (
            FINAL_CONFIRMED_OR_STRONG_SYST,
            sub,
            f"Unblended {ir_sed_class} giant with symbiotic signature (UV={has_uv_excess}, ZTF={ztf_var_class})",
        )

    if ztf_var_class == "FLAT_CONSTANT" and not neo_is_variable and not has_uv_excess:
        return (
            FINAL_FP_FLAT_OR_INSUFF,
            "FLAT_NO_UV_NO_IR_VAR",
            "Flat ZTF curve with no NEOWISE variability and no GALEX UV excess",
        )

    if n_gaia_nb_2p5 >= 2 and not has_uv_excess and ztf_var_class in ("FLAT_CONSTANT", "INSUFFICIENT_ZTF", "SATURATED_BRIGHT_STAR"):
        return (
            FINAL_FP_FLAT_OR_INSUFF,
            "CROWDED_BLEND_UNCONFIRMED",
            f"Crowded Gaia field (n_nb_2p5={n_gaia_nb_2p5}) with no confirmed UV/outburst signature",
        )

    if ztf_var_class in ("INSUFFICIENT_ZTF", "SATURATED_BRIGHT_STAR") and not has_uv_excess and not neo_is_variable:
        return (
            FINAL_FP_FLAT_OR_INSUFF,
            "INSUFFICIENT_TIME_DOMAIN",
            f"Insufficient ZTF coverage ({ztf_var_class}) and no UV/NEOWISE confirmation",
        )

    return (
        FINAL_CANDIDATE_SYST,
        f"CANDIDATE_{ir_sed_class}",
        f"Unconfirmed symbiotic candidate warranting optical spectroscopy (IR={ir_sed_class}, UV={has_uv_excess}, ZTF={ztf_var_class})",
    )


# Independent spectroscopic follow-up classifications from Merc et al. (2026, MNRAS, doi:10.1093/mnras/stag1344)
MERC_2026_SPEC: dict[str, tuple[str, str]] = {
    "2163480206474053376": ("CONFIRMED_SYMBIOTIC_SPEC", "ATO J315.3668+45.9271"),
    "4062924712807508736": ("CONFIRMED_SYMBIOTIC_SPEC", "PN Sa 3-119"),
    "2025674084853852160": ("POSSIBLE_SYMBIOTIC_SPEC", "V469 Vul"),
    "2178988199495779456": ("CONFIRMED_SYMBIOTIC_SPEC", "2MASS J21180196+5721343 (ASASSN-15pg)"),
    "4110870983327739008": ("CONFIRMED_SYMBIOTIC_SPEC", "V3664 Oph"),
    "1861714292419512960": ("CONFIRMED_PULSATING_GIANT_NON_SYST_SPEC", "2MASS J20274687+3031193"),
}


def classify_variability_trigger_mode(
    has_uv_excess: bool,
    ztf_var_class: str,
    neo_is_variable: bool,
    neo_is_mira_periodic: bool,
) -> str:
    """Summarize which observational channel drives the symbiotic vs LPV decision."""
    tags: list[str] = []
    if has_uv_excess:
        tags.append("UV_EXCESS")
    if ztf_var_class == "SYMBIOTIC_OUTBURST_OR_ERRATIC":
        tags.append("ZTF_OUTBURST_ERRATIC")
    elif ztf_var_class == "MIRA_OR_SR_PULSATOR":
        tags.append("ZTF_MIRA_SR")
    elif ztf_var_class == "SHORT_PERIOD_NON_SYST":
        tags.append("ZTF_SHORT_PERIOD")
    if neo_is_mira_periodic:
        tags.append("NEO_MIRA")
    elif neo_is_variable:
        tags.append("NEO_VAR")
    return "+".join(tags) if tags else "NONE_OR_INSUFF"


def classify_uv_coverage_status(in_galex: bool, in_ais_footprint: bool) -> str:
    """Distinguish GALEX detections, footprint non-detections, and uncovered plane fields."""
    if in_galex:
        return "GALEX_DETECTED"
    if in_ais_footprint:
        return "GALEX_FOOTPRINT_NONDETECTION"
    return "OUTSIDE_GALEX_AIS_FOOTPRINT"
