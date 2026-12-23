"""Mathematical, astrometric, infrared, and optical time-series helpers for Color #13 (RCB vetting).

All functions operate deterministically on in-memory arrays or DataFrames with zero network I/O
so they can be unit-tested offline. Avoids ``iterrows()`` and ``float64`` rounding of 19-digit
Gaia DR3 ``source_id`` values.
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np
import pandas as pd
from astropy.timeseries import LombScargle

DAYS_PER_JULIAN_YEAR = 365.25
GAIA_DR3_EPOCH_MJD = 57388.5  # J2016.0
J2000_EPOCH_MJD = 51544.5  # J2000.0
ZTF_MEAN_EPOCH_MJD = 59215.0  # ~2021.0

# Magellanic Cloud centers (ICRS deg)
LMC_CENTER = (80.894, -69.756)
LMC_RADIUS_DEG = 10.0
SMC_CENTER = (13.187, -72.829)
SMC_RADIUS_DEG = 6.0


def propagate_ra_dec(
    ra_deg: Any,
    dec_deg: Any,
    pmra_mas_yr: Any,
    pmdec_mas_yr: Any,
    mjd_from: float,
    mjd_to: Any,
) -> tuple[Any, Any]:
    """Propagate equatorial coordinates linearly using Gaia proper motions (mas/yr).

    Missing/non-finite proper motions are treated cleanly as ``0.0`` mas/yr.
    Divides ``pmra`` by ``cos(dec)`` as required by the Gaia DR3 convention.
    """
    was_scalar = all(
        np.ndim(v) == 0 for v in (ra_deg, dec_deg, pmra_mas_yr, pmdec_mas_yr, mjd_to)
    )
    ra_arr = np.asarray(ra_deg, dtype=np.float64)
    dec_arr = np.asarray(dec_deg, dtype=np.float64)
    pmra_arr = np.where(np.isfinite(np.asarray(pmra_mas_yr, dtype=np.float64)), np.asarray(pmra_mas_yr, dtype=np.float64), 0.0)
    pmdec_arr = np.where(np.isfinite(np.asarray(pmdec_mas_yr, dtype=np.float64)), np.asarray(pmdec_mas_yr, dtype=np.float64), 0.0)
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


def in_magellanic_cloud(ra_deg: float, dec_deg: float) -> str:
    """Classify sky position as ``LMC``, ``SMC``, or ``GALACTIC``."""
    if not (math.isfinite(ra_deg) and math.isfinite(dec_deg)):
        return "GALACTIC"
    d_lmc_deg = angular_sep_arcsec(ra_deg, dec_deg, LMC_CENTER[0], LMC_CENTER[1]) / 3600.0
    if d_lmc_deg <= LMC_RADIUS_DEG:
        return "LMC"
    d_smc_deg = angular_sep_arcsec(ra_deg, dec_deg, SMC_CENTER[0], SMC_CENTER[1]) / 3600.0
    if d_smc_deg <= SMC_RADIUS_DEG:
        return "SMC"
    return "GALACTIC"


def classify_vsx_provenance(vsx_name: Any) -> str:
    """Separate independent VSX entries from automated ``Gaia DR2/DR3 ...`` copies."""
    if vsx_name is None or (isinstance(vsx_name, float) and not math.isfinite(vsx_name)):
        return "NOT_IN_VSX"
    txt = str(vsx_name).strip()
    if not txt or txt.lower() == "nan":
        return "NOT_IN_VSX"
    low = txt.lower()
    if low.startswith("gaia dr3 ") or low.startswith("gaia dr2 ") or low.startswith("gaia edr3 "):
        return "VSX_GAIA_AUTO"
    return "VSX_INDEPENDENT"


def _skewness(vals: np.ndarray) -> float:
    """Compute sample skewness safely, returning NaN when fewer than 3 finite points."""
    x = vals[np.isfinite(vals)]
    if len(x) < 3:
        return float("nan")
    sd = float(np.std(x, ddof=0))
    if sd <= 0.0:
        return 0.0
    mu = float(np.mean(x))
    return float(np.mean(((x - mu) / sd) ** 3))


def _is_unmasked_moon(val: Any) -> bool:
    """Check whether a NEOWISE-R ``moon_masked`` flag indicates unmasked W1 and W2."""
    if val is None or (isinstance(val, float) and not math.isfinite(val)):
        return True
    s = str(val).strip()
    if s in ("", "0", "00", "0000"):
        return True
    return s.startswith("00")


def _fit_sinusoid_r2(t: np.ndarray, y: np.ndarray, dy: np.ndarray, period_d: float) -> float:
    """Compute weighted variance fraction (R^2) explained by a single sinusoid at ``period_d``."""
    if len(t) < 5 or not math.isfinite(period_d) or period_d <= 0.0:
        return float("nan")
    w = 2.0 * np.pi / period_d
    X = np.column_stack([np.ones_like(t), np.cos(w * t), np.sin(w * t)])
    wt = 1.0 / np.clip(dy, 1e-3, None) ** 2
    sw = np.sqrt(wt)
    try:
        beta = np.linalg.lstsq(X * sw[:, None], y * sw, rcond=None)[0]
    except np.linalg.LinAlgError:
        return float("nan")
    y_hat = X @ beta
    y_bar = float(np.sum(wt * y) / np.sum(wt))
    ss_tot = float(np.sum(wt * (y - y_bar) ** 2))
    if ss_tot <= 0.0:
        return 0.0
    ss_res = float(np.sum(wt * (y - y_hat) ** 2))
    return float(np.clip(1.0 - ss_res / ss_tot, 0.0, 1.0))


def compute_neowise_metrics(df_neo: pd.DataFrame | None) -> dict[str, Any]:
    """Compute 10.5-year NEOWISE-R visit-median variability and LPV periodicity metrics.

    Filters ``qual_frame > 0``, ``qi_fact > 0``, ``saa_sep > 0``, unmasked W1/W2 moon flags,
    and finite W1/W2 magnitudes and errors. Groups single exposures into semi-annual visits
    separated by gaps ``> 30 d``, retaining visits with ``>= 3`` clean frames.
    """
    empty: dict[str, Any] = {
        "n_neo_obs": 0,
        "n_neo_visits": 0,
        "neo_baseline_yr": float("nan"),
        "neo_w1_med": float("nan"),
        "neo_w2_med": float("nan"),
        "neo_w1w2_med": float("nan"),
        "neo_w1_range": float("nan"),
        "neo_w1_max_min": float("nan"),
        "neo_w1_std": float("nan"),
        "neo_w1_skew": float("nan"),
        "neo_w1_max_fade": float("nan"),
        "neo_w1w2_range": float("nan"),
        "neo_ls_period_d": float("nan"),
        "neo_ls_power": float("nan"),
        "neo_ls_r2": float("nan"),
    }
    if df_neo is None or df_neo.empty:
        return empty

    req = {"mjd", "w1mpro", "w1sigmpro", "w2mpro", "w2sigmpro"}
    if not req.issubset(df_neo.columns):
        return empty

    df = df_neo.copy()
    for col in ("mjd", "w1mpro", "w1sigmpro", "w2mpro", "w2sigmpro"):
        df[col] = pd.to_numeric(df[col], errors="coerce")
    mask = (
        np.isfinite(df["mjd"])
        & np.isfinite(df["w1mpro"])
        & np.isfinite(df["w1sigmpro"])
        & np.isfinite(df["w2mpro"])
        & np.isfinite(df["w2sigmpro"])
        & (df["w1sigmpro"] > 0.0)
        & (df["w2sigmpro"] > 0.0)
    )
    if "qual_frame" in df.columns:
        mask &= pd.to_numeric(df["qual_frame"], errors="coerce").fillna(0) > 0
    if "qi_fact" in df.columns:
        mask &= pd.to_numeric(df["qi_fact"], errors="coerce").fillna(0) > 0
    if "saa_sep" in df.columns:
        mask &= pd.to_numeric(df["saa_sep"], errors="coerce").fillna(0) > 0
    if "moon_masked" in df.columns:
        mask &= df["moon_masked"].map(_is_unmasked_moon)

    df = df[mask].sort_values("mjd").reset_index(drop=True)
    n_obs = int(len(df))
    if n_obs == 0:
        return empty

    mjds = df["mjd"].to_numpy(dtype=np.float64)
    gaps = np.diff(mjds, prepend=mjds[0])
    visit_id = np.cumsum(gaps > 30.0)
    df["visit_id"] = visit_id

    v_rows = []
    for _, grp in df.groupby("visit_id", sort=True):
        if len(grp) < 3:
            continue
        w1 = grp["w1mpro"].to_numpy(dtype=np.float64)
        w2 = grp["w2mpro"].to_numpy(dtype=np.float64)
        e1 = grp["w1sigmpro"].to_numpy(dtype=np.float64)
        v_rows.append((
            float(np.median(grp["mjd"].to_numpy(dtype=np.float64))),
            float(np.median(w1)),
            float(np.median(w2)),
            float(np.median(w1 - w2)),
            float(max(np.std(w1, ddof=1) / math.sqrt(len(w1)), np.median(e1) / math.sqrt(len(w1)))),
        ))

    if not v_rows:
        out = dict(empty)
        out["n_neo_obs"] = n_obs
        return out

    arr = np.asarray(v_rows, dtype=np.float64)
    t_ep, w1_ep, w2_ep, col_ep, e1_ep = arr[:, 0], arr[:, 1], arr[:, 2], arr[:, 3], arr[:, 4]
    n_vis = int(len(t_ep))

    ls_p, ls_pow, ls_r2 = float("nan"), float("nan"), float("nan")
    if n_vis >= 8 and float(np.max(t_ep) - np.min(t_ep)) > 150.0 and float(np.std(w1_ep)) > 0.0:
        freqs = np.linspace(1.0 / 1000.0, 1.0 / 80.0, 10_000)
        ls = LombScargle(t_ep, w1_ep, np.clip(e1_ep, 0.01, None), nterms=1)
        pows = ls.power(freqs)
        idx = int(np.argmax(pows))
        ls_p = float(1.0 / freqs[idx])
        ls_pow = float(pows[idx])
        ls_r2 = _fit_sinusoid_r2(t_ep, w1_ep, np.clip(e1_ep, 0.01, None), ls_p)

    return {
        "n_neo_obs": n_obs,
        "n_neo_visits": n_vis,
        "neo_baseline_yr": float((np.max(t_ep) - np.min(t_ep)) / DAYS_PER_JULIAN_YEAR) if n_vis >= 2 else 0.0,
        "neo_w1_med": float(np.median(w1_ep)),
        "neo_w2_med": float(np.median(w2_ep)),
        "neo_w1w2_med": float(np.median(col_ep)),
        "neo_w1_range": float(np.percentile(w1_ep, 95) - np.percentile(w1_ep, 5)) if n_vis >= 2 else 0.0,
        "neo_w1_max_min": float(np.max(w1_ep) - np.min(w1_ep)) if n_vis >= 2 else 0.0,
        "neo_w1_std": float(np.std(w1_ep, ddof=1)) if n_vis >= 2 else 0.0,
        "neo_w1_skew": _skewness(w1_ep),
        "neo_w1_max_fade": float(np.max(w1_ep) - np.percentile(w1_ep, 10)) if n_vis >= 2 else 0.0,
        "neo_w1w2_range": float(np.percentile(col_ep, 95) - np.percentile(col_ep, 5)) if n_vis >= 2 else 0.0,
        "neo_ls_period_d": ls_p,
        "neo_ls_power": ls_pow,
        "neo_ls_r2": ls_r2,
    }


def compute_ztf_rcb_metrics(
    df_ztf: pd.DataFrame | None,
    ra_g: float,
    dec_g: float,
    pmra: float,
    pmdec: float,
    max_sep_arcsec: float = 2.0,
) -> dict[str, Any]:
    """Compute unclipped ZTF DR optical fading, skewness, and periodicity metrics."""
    empty: dict[str, Any] = {
        "n_ztf_tot": 0,
        "n_ztf_g": 0,
        "n_ztf_r": 0,
        "ztf_baseline_yr": float("nan"),
        "ztf_med_g": float("nan"),
        "ztf_med_r": float("nan"),
        "ztf_range_g": float("nan"),
        "ztf_range_r": float("nan"),
        "ztf_max_fade_r": float("nan"),
        "ztf_skew_r": float("nan"),
        "ztf_skew_g": float("nan"),
        "ztf_ls_period_d": float("nan"),
        "ztf_ls_power": float("nan"),
        "ztf_r2_best": float("nan"),
    }
    if df_ztf is None or df_ztf.empty or not {"mjd", "mag", "magerr", "filtercode"}.issubset(df_ztf.columns):
        return empty

    df = df_ztf.copy()
    if "catflags" in df.columns:
        df = df[pd.to_numeric(df["catflags"], errors="coerce") == 0].copy()
    df["filtercode"] = df["filtercode"].astype(str).str.strip()
    df = df[df["filtercode"].isin(["zg", "zr"])].copy()
    for col in ("mjd", "mag", "magerr"):
        df[col] = pd.to_numeric(df[col], errors="coerce")
    df = df[np.isfinite(df["mjd"]) & np.isfinite(df["mag"]) & np.isfinite(df["magerr"]) & (df["mag"] < 99.0) & (df["magerr"] > 0.0)].copy()
    if df.empty:
        return empty

    if "ra" in df.columns and "dec" in df.columns:
        ra_pts = pd.to_numeric(df["ra"], errors="coerce").to_numpy(dtype=np.float64)
        dec_pts = pd.to_numeric(df["dec"], errors="coerce").to_numpy(dtype=np.float64)
        ra_exp, dec_exp = propagate_ra_dec(
            ra_g, dec_g, pmra, pmdec, GAIA_DR3_EPOCH_MJD, df["mjd"].to_numpy(dtype=np.float64)
        )
        ok_pos = np.isfinite(ra_pts) & np.isfinite(dec_pts)
        sep = np.where(ok_pos, angular_sep_arcsec(ra_pts, dec_pts, ra_exp, dec_exp), 999.0)
        df = df[sep <= max_sep_arcsec].copy()
        if df.empty:
            return empty

    if "oid" not in df.columns:
        df["oid"] = 0
    df["oid"] = pd.to_numeric(df["oid"], errors="coerce").fillna(0).astype(np.int64)
    df = df.sort_values("mjd").reset_index(drop=True)

    # Keep raw band magnitudes for true fade depths; align per-(filtercode, oid) only for LS periodicity.
    mg = df[df["filtercode"] == "zg"]["mag"].to_numpy(dtype=np.float64)
    mr = df[df["filtercode"] == "zr"]["mag"].to_numpy(dtype=np.float64)
    n_g, n_r = int(len(mg)), int(len(mr))
    n_tot = n_g + n_r

    if n_r >= 10:
        sr = np.sort(mr)
        faint_ref = float(sr[-3])  # 3rd-faintest point resists single-frame glints
        ztf_max_fade_r = float(faint_ref - np.percentile(mr, 10))
    elif n_r >= 2:
        ztf_max_fade_r = float(np.max(mr) - np.percentile(mr, 10))
    else:
        ztf_max_fade_r = float("nan")

    # Combined relative light curve for Lomb-Scargle (0.05-600 d)
    df["y_rel"] = df["mag"] - df.groupby(["filtercode", "oid"])["mag"].transform("median")
    t = df["mjd"].to_numpy(dtype=np.float64)
    y = df["y_rel"].to_numpy(dtype=np.float64)
    dy = df["magerr"].to_numpy(dtype=np.float64)

    ls_p, ls_pow, ls_r2 = float("nan"), float("nan"), float("nan")
    if n_tot >= 20 and float(np.max(t) - np.min(t)) > 10.0 and float(np.std(y)) > 0.0:
        # Logarithmic grid covers short-period EBs/CVs (0.05 d) through Miras (600 d).
        freqs_low = np.linspace(1.0 / 600.0, 0.5, 4_000)
        freqs_hi = np.linspace(0.5, 20.0, 6_000)
        freqs = np.concatenate([freqs_low, freqs_hi])
        # Use homoscedastic median uncertainty so deep RCB dips do not get downweighted.
        dy_hom = np.full_like(dy, max(float(np.median(dy)), 0.02))
        ls = LombScargle(t, y, dy_hom, nterms=1)
        pows = ls.power(freqs)
        idx = int(np.argmax(pows))
        ls_p = float(1.0 / freqs[idx])
        ls_pow = float(pows[idx])
        ls_r2 = _fit_sinusoid_r2(t, y, dy_hom, ls_p)

    return {
        "n_ztf_tot": n_tot,
        "n_ztf_g": n_g,
        "n_ztf_r": n_r,
        "ztf_baseline_yr": float((np.max(t) - np.min(t)) / DAYS_PER_JULIAN_YEAR) if n_tot >= 2 else 0.0,
        "ztf_med_g": float(np.median(mg)) if n_g >= 1 else float("nan"),
        "ztf_med_r": float(np.median(mr)) if n_r >= 1 else float("nan"),
        "ztf_range_g": float(np.percentile(mg, 98) - np.percentile(mg, 2)) if n_g >= 2 else float("nan"),
        "ztf_range_r": float(np.percentile(mr, 98) - np.percentile(mr, 2)) if n_r >= 2 else float("nan"),
        "ztf_max_fade_r": ztf_max_fade_r,
        "ztf_skew_r": _skewness(mr),
        "ztf_skew_g": _skewness(mg),
        "ztf_ls_period_d": ls_p,
        "ztf_ls_power": ls_pow,
        "ztf_r2_best": ls_r2,
    }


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


# Final 5-bucket classification constants for Color #13.
BUCKET_CONFIRMED_STRONG_RCB = "CONFIRMED_OR_STRONG_RCB"
BUCKET_CANDIDATE_DUSTY_SPECTRA = "CANDIDATE_DUSTY_DYPER_OR_RVB_NEEDING_SPECTRA"
BUCKET_PERIODIC_LPV_MIRA = "PERIODIC_LPV_MIRA_OR_SR_CONTAMINANT"
BUCKET_TRANSIENT_SN_NOVA_YSO = "TRANSIENT_SN_NOVA_OR_YSO_INTERLOPER"
BUCKET_DUSTFREE_BLENDED_ARTIFACT = "DUSTFREE_BLENDED_OR_OPTICAL_ARTIFACT"


def _to_float(val: Any) -> float:
    """Convert a scalar value safely to a finite float or NaN."""
    if val is None:
        return float("nan")
    try:
        out = float(val)
    except (TypeError, ValueError):
        return float("nan")
    return out if math.isfinite(out) else float("nan")


def _max_finite(a: float, b: float) -> float:
    """Return the maximum of two floats, ignoring NaN values."""
    fa, fb = math.isfinite(a), math.isfinite(b)
    if fa and fb:
        return max(a, b)
    if fa:
        return a
    if fb:
        return b
    return float("nan")


def classify_blind_rcb_physics(row: dict[str, Any]) -> tuple[str, str]:
    """Classify an RCB candidate strictly from Gaia/WISE/NEOWISE/ZTF physics (zero VSX labels).

    Returns ``(blind_class, reason)`` for an honest blind benchmark against independent VSX
    ground truth and for vetting unvetted / ``VSX_GAIA_AUTO`` stars.
    """
    w1_w2 = _to_float(row.get("w1_w2"))
    w2_w3 = _to_float(row.get("w2_w3"))
    neo_w1w2 = _to_float(row.get("neo_w1w2_med"))
    neo_w1_range = _to_float(row.get("neo_w1_range"))
    neo_ls_r2 = _to_float(row.get("neo_ls_r2"))
    n_neo_vis = _to_float(row.get("n_neo_visits"))
    n_neo_vis_i = int(n_neo_vis) if math.isfinite(n_neo_vis) else 0
    range_g = _to_float(row.get("range_mag_g_fov"))
    skew_g = _to_float(row.get("skewness_mag_g_fov"))
    ztf_fade = _to_float(row.get("ztf_max_fade_r"))
    plx_snr = _to_float(row.get("parallax_over_error"))
    abs_g = _to_float(row.get("abs_mag_g"))

    warm_dust_color = _max_finite(w1_w2, neo_w1w2)
    has_warm_carbon_dust = (
        math.isfinite(warm_dust_color)
        and warm_dust_color >= 0.65
        and (not math.isfinite(w2_w3) or (0.80 <= w2_w3 <= 3.00))
    )
    has_mild_dust = math.isfinite(warm_dust_color) and warm_dust_color >= 0.35
    is_faint_nearby = math.isfinite(plx_snr) and math.isfinite(abs_g) and plx_snr >= 8.0 and abs_g > 2.5
    is_transient_like = (
        (not math.isfinite(w1_w2)) and (n_neo_vis_i < 4 or (math.isfinite(skew_g) and skew_g < -0.30))
    ) or (math.isfinite(range_g) and math.isfinite(skew_g) and range_g >= 4.0 and skew_g <= -0.95)
    is_periodic_lpv = n_neo_vis_i >= 8 and math.isfinite(neo_ls_r2) and neo_ls_r2 >= 0.82
    has_fade_amp = (math.isfinite(range_g) and range_g >= 1.5) or (math.isfinite(ztf_fade) and ztf_fade >= 1.5)
    has_rcb_fade = has_fade_amp and (math.isfinite(skew_g) and skew_g >= -0.15)
    has_neo_dust_var = n_neo_vis_i >= 6 and math.isfinite(neo_w1_range) and neo_w1_range >= 0.50

    if is_transient_like:
        return "BLIND_TRANSIENT_SN_NOVA", "missing_allwise_transient_or_negative_skew_eruption"
    if not has_mild_dust:
        return "BLIND_DUSTFREE_NON_RCB", f"dustfree_warm_color={warm_dust_color:.2f}" if math.isfinite(warm_dust_color) else "missing_warm_ir_color"
    if is_faint_nearby:
        return "BLIND_NEARBY_YSO_OR_DWARF", f"nearby_low_lum_MG={abs_g:.2f}_plxSNR={plx_snr:.1f}"
    if is_periodic_lpv:
        return "BLIND_PERIODIC_LPV", f"periodic_neowise_R2={neo_ls_r2:.3f}"
    if has_warm_carbon_dust and has_rcb_fade and has_neo_dust_var:
        return "BLIND_RCB_LIKE", f"warm_dust={warm_dust_color:.2f}_fade_and_neo_var={neo_w1_range:.2f}"
    return "BLIND_DUSTY_AMBIGUOUS", "dusty_or_moderate_amp_needs_spectra"


def classify_final_rcb_bucket(row: dict[str, Any]) -> tuple[str, str, str]:
    """Assign final 5-bucket classification combining blind physics with independent VSX provenance.

    Strictly ignores ``VSX_GAIA_AUTO`` (``Gaia DR2/DR3 ...``) auto-copies as ground truth.
    Returns ``(final_bucket, blind_class, decision_reason)``.
    """
    blind_cls, blind_reason = classify_blind_rcb_physics(row)
    prov = str(row.get("vsx_provenance", "") or "").strip()
    vt_raw = row.get("vsx_type", "")
    vt = "" if (vt_raw is None or (isinstance(vt_raw, float) and not math.isfinite(vt_raw))) else str(vt_raw).strip().upper()
    vt_indep = vt if prov == "VSX_INDEPENDENT" else ""
    t22_hit = str(row.get("t2022_match", "")).strip().lower() in ("true", "1", "1.0")

    w1_w2 = _to_float(row.get("w1_w2"))
    w2_w3 = _to_float(row.get("w2_w3"))
    neo_w1w2 = _to_float(row.get("neo_w1w2_med"))
    neo_w1_range = _to_float(row.get("neo_w1_range"))
    neo_ls_r2 = _to_float(row.get("neo_ls_r2"))
    plx_snr = _to_float(row.get("parallax_over_error"))
    abs_g = _to_float(row.get("abs_mag_g"))

    warm_dust_color = _max_finite(w1_w2, neo_w1w2)
    has_warm_carbon_dust = (
        math.isfinite(warm_dust_color)
        and warm_dust_color >= 0.65
        and (not math.isfinite(w2_w3) or (0.80 <= w2_w3 <= 3.00))
    )
    is_faint_nearby = math.isfinite(plx_snr) and math.isfinite(abs_g) and plx_snr >= 8.0 and abs_g > 2.5

    # 1. Transients / Supernovae / Classical Novae / YSOs (including exact VSX 'NA' Fast Novae!)
    if vt_indep in ("SN II", "SN IB", "SN IA", "SN", "N", "NA", "NA:", "NB", "YSO", "SR|YSO") or (
        vt_indep.startswith("SN ") or vt_indep.startswith("NA") or vt_indep == "YSO"
    ):
        return BUCKET_TRANSIENT_SN_NOVA_YSO, blind_cls, f"VSX_INDEP_{vt_indep.replace(' ', '_')}"
    if vt_indep in ("", "VAR", "*") and blind_cls == "BLIND_TRANSIENT_SN_NOVA":
        return BUCKET_TRANSIENT_SN_NOVA_YSO, blind_cls, f"UNVETTED_{blind_reason}"

    # 2. Periodic LPV / Mira / Semiregular contaminants
    if vt_indep in ("M", "M:", "SR", "SRD:", "LPV", "L", "LB", "IRA", "MIRA"):
        return BUCKET_PERIODIC_LPV_MIRA, blind_cls, f"VSX_INDEP_{vt_indep}"
    if vt_indep in ("", "VAR", "*") and blind_cls == "BLIND_PERIODIC_LPV":
        return BUCKET_PERIODIC_LPV_MIRA, blind_cls, f"UNVETTED_{blind_reason}"

    # 3. Dust-free / optical-only / non-RCB interlopers
    if vt_indep in ("ROT", "GCAS:", "GCAS", "*") and not has_warm_carbon_dust:
        return BUCKET_DUSTFREE_BLENDED_ARTIFACT, blind_cls, f"VSX_INDEP_{vt_indep}_DUSTFREE"
    if vt_indep in ("", "VAR") and blind_cls == "BLIND_DUSTFREE_NON_RCB":
        return BUCKET_DUSTFREE_BLENDED_ARTIFACT, blind_cls, f"UNVETTED_{blind_reason}"

    # 4. Confirmed or strong RCBs (flagging luminous/flat-NEOWISE outlier HH Per explicitly!)
    if vt_indep in ("RCB", "RCB:") or t22_hit:
        if is_faint_nearby and (not math.isfinite(neo_w1_range) or neo_w1_range < 0.45):
            return BUCKET_CANDIDATE_DUSTY_SPECTRA, blind_cls, "VSX_RCB_LUMINOSITY_OUTLIER_UXOR_SUSPECT"
        tag = "TISSERAND2022_CONFIRMED_RCB" if t22_hit else f"VSX_INDEP_{vt_indep}"
        return BUCKET_CONFIRMED_STRONG_RCB, blind_cls, tag

    if vt_indep in ("", "VAR") and blind_cls == "BLIND_RCB_LIKE":
        if (not math.isfinite(neo_ls_r2) or neo_ls_r2 < 0.78) and math.isfinite(neo_w1_range) and neo_w1_range >= 0.55:
            return BUCKET_CONFIRMED_STRONG_RCB, blind_cls, f"UNVETTED_STRONG_RCB_PHYSICS({blind_reason})"

    # 5. Dusty DYPer, RVB, luminosity outliers, or ambiguous unvetted candidates needing spectroscopy
    if vt_indep:
        return BUCKET_CANDIDATE_DUSTY_SPECTRA, blind_cls, f"VSX_INDEP_{vt_indep}_NEEDS_CLASSIFICATION"
    return BUCKET_CANDIDATE_DUSTY_SPECTRA, blind_cls, f"UNVETTED_NEEDS_SPECTRA({blind_reason})"
