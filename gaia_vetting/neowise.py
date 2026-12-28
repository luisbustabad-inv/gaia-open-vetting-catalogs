"""10.5-year NEOWISE-R single-exposure IR vetting with WISE ``W1 < 7.0`` saturation guard.

Features:
- Epoch-propagated per-exposure ``sep <= 3.0"`` matching.
- ``W2`` upper-limit safe (never drops valid ``W1`` frames with missing ``w2sigmpro``).
- Sub-Nyquist ``[366.0, 1000.0] d`` Lomb-Scargle periodogram (``P_Nyq ~ 365.25 d``).
- Profile-fit saturation guard (``W1 < 7.0 mag`` or intra-visit IQR ``>= 0.30 mag``)
  blocking false IR LPV flags on bright giants (Trap #20).
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np
import pandas as pd
from astropy.timeseries import LombScargle

from .ids_and_io import to_finite_float
from .timescales import (
    DAYS_PER_JULIAN_YEAR,
    GAIA_DR4_EPOCH_YEAR,
    J2000_EPOCH_YEAR,
    J2000_MJD,
    angular_sep_arcsec,
    propagate_ra_dec,
)

WISE_W1_SATURATION_MAG = 7.0
WISE_INTRA_VISIT_IQR_SAT_MAG = 0.30


def _is_unmasked_moon(val: Any) -> bool:
    if val is None or (isinstance(val, float) and not math.isfinite(val)):
        return True
    s = str(val).strip()
    return s in ("", "0", "00", "0000") or s.startswith("00")


def _fit_sinusoid_r2(t: np.ndarray, y: np.ndarray, dy: np.ndarray, period_d: float) -> tuple[float, float]:
    if len(t) < 5 or not math.isfinite(period_d) or period_d <= 0.0:
        return float("nan"), float("nan")
    w = 2.0 * np.pi / period_d
    x_mat = np.column_stack([np.ones_like(t), np.cos(w * t), np.sin(w * t)])
    wt = 1.0 / np.clip(dy, 1e-3, None) ** 2
    sw = np.sqrt(wt)
    try:
        beta = np.linalg.lstsq(x_mat * sw[:, None], y * sw, rcond=None)[0]
    except np.linalg.LinAlgError:
        return float("nan"), float("nan")
    y_hat = x_mat @ beta
    y_bar = float(np.sum(wt * y) / np.sum(wt))
    ss_tot = float(np.sum(wt * (y - y_bar) ** 2))
    if ss_tot <= 0.0:
        return 0.0, 0.0
    ss_res = float(np.sum(wt * (y - y_hat) ** 2))
    return float(np.clip(1.0 - ss_res / ss_tot, 0.0, 1.0)), float(2.0 * math.hypot(float(beta[1]), float(beta[2])))


def compute_neowise_visit_metrics(
    df_neo: pd.DataFrame,
    *,
    ra_deg: float,
    dec_deg: float,
    pmra_masyr: float = 0.0,
    pmdec_masyr: float = 0.0,
    ref_epoch_yr: float = GAIA_DR4_EPOCH_YEAR,
    max_sep_arcsec: float = 3.0,
    allwise_w1: float = float("nan"),
) -> dict[str, Any]:
    """Compute validated 10.5-yr NEOWISE-R semi-annual visit metrics (W2 UL-safe, saturation-guarded)."""
    aw1 = to_finite_float(allwise_w1)
    out: dict[str, Any] = {
        "n_neo_clean_frames": 0,
        "n_neo_visits": 0,
        "neo_w1_med": float("nan"),
        "neo_w1_range": float("nan"),
        "neo_w1_chi2_red": float("nan"),
        "neo_w1_intra_visit_iqr_med": float("nan"),
        "neo_w1w2_med": float("nan"),
        "neo_ls_period_d": float("nan"),
        "neo_ls_r2": float("nan"),
        "neo_ls_amp_p2p_mag": float("nan"),
        "neo_w1_saturated": bool(math.isfinite(aw1) and aw1 < WISE_W1_SATURATION_MAG),
        "neowise_ir_vetted": False,
        "neowise_vetting_status": "NO_NEOWISE_DETECTION",
        "neo_lpv_or_ir_var_flag": False,
    }
    if df_neo is None or len(df_neo) == 0:
        return out

    df = df_neo.copy()
    for col in ("ra", "dec", "mjd", "w1mpro", "w1sigmpro", "w2mpro", "w2sigmpro", "qual_frame", "qi_fact", "saa_sep"):
        df[col] = pd.to_numeric(df[col], errors="coerce") if col in df.columns else np.nan

    ok_base = (
        np.isfinite(df["mjd"].to_numpy())
        & np.isfinite(df["w1mpro"].to_numpy())
        & np.isfinite(df["w1sigmpro"].to_numpy())
        & (df["w1sigmpro"].to_numpy() > 0.0)
        & (df["w1sigmpro"].to_numpy() <= 0.25)
        & np.isfinite(df["ra"].to_numpy())
        & np.isfinite(df["dec"].to_numpy())
    )
    if "qual_frame" in df_neo.columns:
        ok_base &= df["qual_frame"].fillna(0.0).to_numpy() > 0.0
    if "qi_fact" in df_neo.columns:
        ok_base &= df["qi_fact"].fillna(0.0).to_numpy() > 0.0
    if "saa_sep" in df_neo.columns:
        ok_base &= df["saa_sep"].fillna(0.0).to_numpy() > 0.0
    if "moon_masked" in df_neo.columns:
        ok_base &= np.array([_is_unmasked_moon(v) for v in df["moon_masked"].tolist()], dtype=bool)
    n_base = int(np.sum(ok_base))

    ok = ok_base.copy()
    if "cc_flags" in df_neo.columns:
        ok &= np.array([str(v).strip()[:1] in ("", "0") for v in df["cc_flags"].tolist()], dtype=bool)
    n_cc = int(np.sum(ok))

    df = df.loc[ok].copy()
    n_sep = 0
    if len(df) > 0:
        epoch_yr = J2000_EPOCH_YEAR + (df["mjd"].to_numpy(dtype=np.float64) - J2000_MJD) / DAYS_PER_JULIAN_YEAR
        pmr = to_finite_float(pmra_masyr)
        pmd = to_finite_float(pmdec_masyr)
        ra_e, dec_e = propagate_ra_dec(
            np.full(len(df), float(ra_deg), dtype=np.float64),
            np.full(len(df), float(dec_deg), dtype=np.float64),
            np.full(len(df), pmr if math.isfinite(pmr) else 0.0, dtype=np.float64),
            np.full(len(df), pmd if math.isfinite(pmd) else 0.0, dtype=np.float64),
            from_epoch_yr=float(ref_epoch_yr),
            to_epoch_yr=epoch_yr,
        )
        sep = angular_sep_arcsec(ra_e, dec_e, df["ra"].to_numpy(dtype=np.float64), df["dec"].to_numpy(dtype=np.float64))
        df = df.loc[sep <= float(max_sep_arcsec)].copy()
        n_sep = int(len(df))

    if len(df) == 0:
        if n_base >= 20 and n_cc < 0.2 * n_base:
            out["neowise_vetting_status"] = "NO_CLEAN_VISITS_CC_FLAG_HALO_OR_SPIKE"
        elif n_cc >= 20 and n_sep < 10:
            out["neowise_vetting_status"] = "NO_CLEAN_VISITS_NEIGHBOR_SEP_GT_3ARC"
        else:
            out["neowise_vetting_status"] = "NO_CLEAN_VISITS_FAINT_OR_SPARSE"
        return out

    out["n_neo_clean_frames"] = int(len(df))
    df = df.sort_values("mjd")
    mjd = df["mjd"].to_numpy(dtype=np.float64)
    df["visit_id"] = np.cumsum(np.diff(mjd, prepend=mjd[0]) > 45.0)

    v_t, v_w1, v_e1, v_iqr, v_w1w2 = [], [], [], [], []
    for _, grp in df.groupby("visit_id", sort=True):
        if len(grp) < 3:
            continue
        w1 = grp["w1mpro"].to_numpy(dtype=np.float64)
        e1 = grp["w1sigmpro"].to_numpy(dtype=np.float64)
        med = float(np.median(w1))
        scatter = float(1.4826 * np.median(np.abs(w1 - med))) if len(w1) > 1 else 0.0
        iqr_v = float(np.percentile(w1, 75) - np.percentile(w1, 25))
        v_t.append(float(np.median(grp["mjd"].to_numpy(dtype=np.float64))))
        v_w1.append(med)
        v_e1.append(max(float(np.median(e1)) / math.sqrt(len(w1)), scatter / math.sqrt(len(w1)), 0.015))
        v_iqr.append(iqr_v)

        w2 = grp["w2mpro"].to_numpy(dtype=np.float64)
        e2 = grp["w2sigmpro"].to_numpy(dtype=np.float64)
        w2_ok = np.isfinite(w2) & np.isfinite(e2) & (e2 > 0.0) & (e2 <= 0.30)
        if "cc_flags" in grp.columns:
            # Keep clean W1 frames. For W1-W2 require a known clear second flag.
            w2_ok &= np.array([str(v).strip()[1:2] == "0" for v in grp["cc_flags"]])
        if np.sum(w2_ok) >= 2:
            v_w1w2.append(med - float(np.median(w2[w2_ok])))

    n_vis = len(v_t)
    out["n_neo_visits"] = int(n_vis)
    if n_vis == 0:
        out["neowise_vetting_status"] = "NO_CLEAN_VISITS_FAINT_OR_SPARSE"
        return out

    vt = np.asarray(v_t, dtype=np.float64)
    vw1 = np.asarray(v_w1, dtype=np.float64)
    ve1 = np.asarray(v_e1, dtype=np.float64)
    med_w1 = float(np.median(vw1))
    iqr_med = float(np.median(np.asarray(v_iqr, dtype=np.float64)))
    out["neo_w1_med"] = med_w1
    out["neo_w1_intra_visit_iqr_med"] = iqr_med
    if v_w1w2:
        out["neo_w1w2_med"] = float(np.median(np.asarray(v_w1w2, dtype=np.float64)))
    if n_vis >= 2:
        w1_rng = float(np.percentile(vw1, 95) - np.percentile(vw1, 5)) if n_vis >= 10 else float(np.max(vw1) - np.min(vw1))
        chi2 = float(np.sum(((vw1 - med_w1) / ve1) ** 2) / max(1, n_vis - 1))
        out["neo_w1_range"] = w1_rng
        out["neo_w1_chi2_red"] = chi2
    else:
        w1_rng, chi2 = 0.0, 0.0

    if n_vis >= 8 and np.ptp(vw1) > 0.0:
        freqs = np.linspace(1.0 / 1000.0, 1.0 / 366.0, 600)
        power = LombScargle(vt, vw1, ve1).power(freqs)
        if np.any(np.isfinite(power)):
            best_p = float(1.0 / freqs[int(np.nanargmax(power))])
            r2, amp = _fit_sinusoid_r2(vt, vw1, ve1, best_p)
            out["neo_ls_period_d"] = best_p
            out["neo_ls_r2"] = r2
            out["neo_ls_amp_p2p_mag"] = amp

    neo_sat = bool(
        (math.isfinite(med_w1) and med_w1 < WISE_W1_SATURATION_MAG)
        or (math.isfinite(aw1) and aw1 < WISE_W1_SATURATION_MAG)
        or (math.isfinite(iqr_med) and iqr_med >= WISE_INTRA_VISIT_IQR_SAT_MAG)
    )
    ir_vetted = bool(n_vis >= 6 and not neo_sat)
    out["neo_w1_saturated"] = neo_sat
    out["neowise_ir_vetted"] = ir_vetted
    if ir_vetted:
        out["neowise_vetting_status"] = "IR_VETTED_GE6_VISITS"
    elif neo_sat:
        out["neowise_vetting_status"] = "SATURATED_W1_LT_7"
    elif n_base >= 20 and n_cc < 0.3 * n_base:
        out["neowise_vetting_status"] = "LIMITED_BY_CC_FLAG_HALO_OR_SPIKE"
    else:
        out["neowise_vetting_status"] = "FEWER_THAN_6_CLEAN_VISITS"

    r2_val = to_finite_float(out["neo_ls_r2"])
    out["neo_lpv_or_ir_var_flag"] = bool(
        ir_vetted
        and (
            (w1_rng >= 0.40 and chi2 >= 8.0)
            or (n_vis >= 8 and w1_rng >= 0.25 and math.isfinite(r2_val) and r2_val >= 0.68)
        )
    )
    return out
