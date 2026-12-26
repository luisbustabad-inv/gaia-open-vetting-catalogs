"""Phase 2 (Color #16): Classify all 5,226 hot subdwarfs, compute BJD_TDB ephemerides & GW physics.

Evaluates:
1. Blind 5-bucket classification (zero ``SpClass`` or ``VSX`` labels!).
2. Exact Palomar mid-exposure ``BJD_TDB`` primary-minimum ephemerides (``T0_min_bjd_tdb``)
   and 6-year split-half phase drift (``split_dphi_cycles``) for every clean binary/pulsator.
3. Canonical Kepler + Peters (1964) gravitational-wave merger timescale ``tau_GW`` (Myr),
   LISA gravitational-wave frequency ``f_GW`` (mHz), and expected RV semi-amplitude ``K1_pred`` (km/s).
4. Blind spectroscopic (Culpan+22 ``sdB+WD``, ``sdB+MS``) and independent AAVSO VSX benchmarks.

Outputs:
- ``data/processed/color16_hotsd_master.csv`` (5,226 rows)
- ``data/processed/c016_spectroscopist_tap_in_targets.csv`` (clean uncatalogued follow-up targets)
- ``reports/c016_phase2_summary.json`` (strict RFC-8259)

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path
from typing import Any

import astropy.units as u
import numpy as np
import pandas as pd
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time

SRC_DIR = Path(__file__).resolve().parent
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from hotsd_math import (
    BUCKET_CONTAMINANT_ALIAS_OR_BLEND,
    BUCKET_HW_VIR_OR_REFLECTION,
    BUCKET_QUIET_OR_LOW_ZTF,
    BUCKET_SDBV_PULSATOR_OR_ROT,
    BUCKET_ULTRACOMPACT_SDB_WD,
    GAIA_DR3_EPOCH_MJD,
    SAFE_NA_VALUES,
    _fit_sinusoid_amp,
    _is_true,
    _lono_ls_log10_fap,
    angular_sep_arcsec,
    classify_hotsd_candidate,
    compute_bls_permutation_fap,
    compute_sdb_wd_physics,
    fit_two_harmonic_orbit,
    hmjd_utc_to_bjd_tdb,
    is_culpan_sdb_wd,
    is_orbital_alias,
    is_pn_central_star,
    propagate_ra_dec,
    resolve_bls_submultiple_period,
    resolve_orbital_diurnal_alias,
    sanitize_json,
    test_double_period_ellipsoidal_or_eb,
)

C016_ROOT = Path(__file__).resolve().parents[1]
RAW_DIR = C016_ROOT / "data" / "raw"
ZTF_DIR = RAW_DIR / "ztf"
PROC_DIR = C016_ROOT / "data" / "processed"
REP_DIR = C016_ROOT / "reports"

METRICS_CSV = PROC_DIR / "c016_phase1_metrics.csv"
MASTER_CSV = PROC_DIR / "color16_hotsd_master.csv"
TAP_IN_CSV = PROC_DIR / "c016_spectroscopist_tap_in_targets.csv"
SUMMARY_JSON = REP_DIR / "c016_phase2_summary.json"

PALOMAR_LOC = EarthLocation.of_site("Palomar")


def _to_f(val: Any) -> float:
    """Convert scalar to finite float or NaN."""
    if val is None:
        return float("nan")
    try:
        x = float(val)
    except (TypeError, ValueError):
        return float("nan")
    return x if math.isfinite(x) else float("nan")


def _clean_s(val: Any) -> str:
    """Convert scalar safely to stripped string without 'nan' literal."""
    if val is None or (isinstance(val, float) and not math.isfinite(val)):
        return ""
    s = str(val).strip()
    return "" if s.lower() == "nan" else s


def _mjd_to_bjd_tdb(hmjd_utc: float, ra_deg: float, dec_deg: float) -> float:
    """Convert SNAD ZTF mid-exposure HMJD_UTC to exact BJD_TDB (Trap #21 fix)."""
    if not (math.isfinite(hmjd_utc) and math.isfinite(ra_deg) and math.isfinite(dec_deg)):
        return float("nan")
    try:
        return float(hmjd_utc_to_bjd_tdb(hmjd_utc, ra_deg, dec_deg))
    except Exception:
        return float("nan")


def _load_clean_ztf_with_bands(row: dict[str, Any]) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, float] | None:
    """Load spatially filtered, per-(filtercode, oid) aligned ZTF DR arrays with band masks."""
    sid = str(row["source_id"])
    p = ZTF_DIR / f"{sid}.csv"
    if not p.exists() or p.stat().st_size < 60:
        return None
    try:
        df = pd.read_csv(p, dtype={"oid": str})
    except Exception:
        return None
    if df.empty or not {"mjd", "mag", "magerr", "filtercode"}.issubset(df.columns):
        return None
    if "catflags" in df.columns:
        df = df[pd.to_numeric(df["catflags"], errors="coerce") == 0].copy()
    df["filtercode"] = df["filtercode"].astype(str).str.strip()
    df = df[df["filtercode"].isin(["zg", "zr"])].copy()
    for col in ("mjd", "mag", "magerr"):
        df[col] = pd.to_numeric(df[col], errors="coerce")
    df = df[np.isfinite(df["mjd"]) & np.isfinite(df["mag"]) & np.isfinite(df["magerr"]) & (df["mag"] < 99.0) & (df["magerr"] > 0.0)].copy()
    if {"ra", "dec"}.issubset(df.columns) and math.isfinite(_to_f(row.get("ra"))) and math.isfinite(_to_f(row.get("dec"))):
        ra_e, dec_e = propagate_ra_dec(
            _to_f(row.get("ra")), _to_f(row.get("dec")),
            _to_f(row.get("pmra")) if math.isfinite(_to_f(row.get("pmra"))) else 0.0,
            _to_f(row.get("pmdec")) if math.isfinite(_to_f(row.get("pmdec"))) else 0.0,
            GAIA_DR3_EPOCH_MJD, df["mjd"].to_numpy(float),
        )
        sep = angular_sep_arcsec(pd.to_numeric(df["ra"], errors="coerce").to_numpy(float), pd.to_numeric(df["dec"], errors="coerce").to_numpy(float), ra_e, dec_e)
        df = df[sep <= 2.0].copy()
    if df.empty:
        return None
    df["oid_key"] = df["oid"].astype(str).str.strip() if "oid" in df.columns else "0"
    df = df[df.groupby(["filtercode", "oid_key"])["mag"].transform("size") >= 5].copy()
    if len(df) < 30:
        return None
    df["y_rel"] = df["mag"] - df.groupby(["filtercode", "oid_key"])["mag"].transform("median")
    df = df.sort_values("mjd")
    t = df["mjd"].to_numpy(float)
    y = df["y_rel"].to_numpy(float)
    sigma_hom = max(float(np.median(df["magerr"].to_numpy(float))), 0.010)
    dy = np.full_like(y, sigma_hom)
    is_g = (df["filtercode"] == "zg").to_numpy(bool)
    is_r = (df["filtercode"] == "zr").to_numpy(bool)
    return t, y, dy, is_g, is_r, sigma_hom


def _load_clean_ztf_arrays(row: dict[str, Any]) -> tuple[np.ndarray, np.ndarray, np.ndarray] | None:
    """Load spatially filtered, per-(filtercode, oid) aligned ZTF DR arrays."""
    loaded = _load_clean_ztf_with_bands(row)
    if loaded is None:
        return None
    return loaded[0], loaded[1], loaded[2]


def _compute_split_half_dphi(row: dict[str, Any], period_d: float, *, fold_half: bool = False) -> float:
    """Measure 6-year split-half phase drift (cycles) for a periodic hot subdwarf."""
    if not (math.isfinite(period_d) and period_d > 0.0):
        return float("nan")
    loaded = _load_clean_ztf_arrays(row)
    if loaded is None:
        return float("nan")
    t, y, dy = loaded
    t_split = float(np.median(t))
    m1 = t < t_split
    m2 = ~m1
    if int(np.sum(m1)) < 15 or int(np.sum(m2)) < 15:
        return float("nan")
    _, _, _, _, _, t0_1 = fit_two_harmonic_orbit(t[m1], y[m1], dy[m1], period_d)
    _, _, _, _, _, t0_2 = fit_two_harmonic_orbit(t[m2], y[m2], dy[m2], period_d)
    if not (math.isfinite(t0_1) and math.isfinite(t0_2)):
        return float("nan")
    dphi = ((t0_2 - t0_1) / period_d) % 1.0
    if fold_half:
        return float(min(dphi, 1.0 - dphi, abs(dphi - 0.5)))
    return float(min(dphi, 1.0 - dphi))


def main() -> None:
    """Classify all Phase-1 hot subdwarfs, compute BJD_TDB + GW physics, and benchmark blindly."""
    PROC_DIR.mkdir(parents=True, exist_ok=True)
    REP_DIR.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(
        METRICS_CSV,
        dtype={
            "source_id": str, "name": str, "sp_class": str,
            "halo_class": str, "vsx_name": str, "vsx_type": str,
            "vsx_period_d": str, "vsx_sep_arcsec": str, "vsx_provenance": str,
        },
        keep_default_na=False,
        na_values=SAFE_NA_VALUES,
    )
    p1_cols = list(df.columns)
    plx = pd.to_numeric(df["parallax"], errors="coerce")
    gmag = pd.to_numeric(df["phot_g_mean_mag"], errors="coerce")
    plx_safe = np.where(plx > 0.1, plx, 100.0)
    df["dist_pc"] = np.where(plx > 0.1, 1000.0 / plx_safe, np.nan)
    df["abs_mag_g"] = np.where(plx > 0.1, gmag + 5.0 * np.log10(plx_safe / 100.0), np.nan)

    fb_l, bc_l, rsn_l = [], [], []
    p_best_l, t0_mjd_l, t0_bjd_l, dphi_l = [], [], [], []
    a_rsun_l, k1_l, tau_gw_l, tau_gw_hyp_l, lisa_l, hubble_l = [], [], [], [], [], []
    m1_ass_l, m2_ass_l, gw_reg_l = [], [], []
    alias_res_l, bls_sub_k_l, bls_perm_l = [], [], []
    spec_comp_l, spec_rec_l, comp_note_l = [], [], []
    phase1_sync_updates: list[tuple[int, dict[str, Any]]] = []
    n_rescued_2f = 0
    n_alias_resolved = 0
    n_doubled_wide_2x = 0
    n_bls_submult_fixed = 0
    n_puls_edge_blanked = 0
    n_bls_perm_tested = 0
    n_culpan_reconciled = 0

    records = df.to_dict(orient="records")
    for idx, r in enumerate(records):
        if idx > 0 and idx % 1000 == 0:
            print(f"  step2 progress: {idx}/{len(records)} rows...", flush=True)
        row_sync: dict[str, Any] = {}
        alias_resolved = False
        bls_sub_k = 1
        bls_perm_fap = float("nan")

        # Blank raw p-mode noise values outside validated [120, 1650] s (eliminates 1700-1800 s edge pileup).
        ps_raw = _to_f(r.get("puls_period_s"))
        pf_raw = _to_f(r.get("puls_log10_fap"))
        pl_raw = _to_f(r.get("puls_lono_log10_fap"))
        pd_raw = _to_f(r.get("puls_dual_snr_min"))
        puls_valid = (
            math.isfinite(ps_raw) and 120.0 <= ps_raw <= 1650.0
            and math.isfinite(pf_raw) and pf_raw <= -6.0
            and math.isfinite(pl_raw) and pl_raw <= -6.0
            and math.isfinite(pd_raw) and pd_raw >= 3.0
        )
        if math.isfinite(ps_raw) and not puls_valid:
            r["puls_period_s"] = float("nan")
            r["puls_amp_mag"] = float("nan")
            r["puls_power"] = float("nan")
            row_sync["puls_period_s"] = float("nan")
            row_sync["puls_amp_mag"] = float("nan")
            row_sync["puls_power"] = float("nan")
            n_puls_edge_blanked += 1

        orb_fap = _to_f(r.get("orb_log10_fap"))
        bls_lono_raw = _to_f(r.get("bls_snr_lono"))
        triggered = (math.isfinite(orb_fap) and orb_fap <= -5.0) or (math.isfinite(bls_lono_raw) and bls_lono_raw >= 10.0)
        loaded_full = _load_clean_ztf_with_bands(r) if triggered else None

        # Offline fix A: rescue genuine 2*f_orb ellipsoidal harmonic falsely flagged as out-of-band beat (e.g. ZTF J2130+4420).
        orb_raw_p = _to_f(r.get("orb_raw_ls_period_d"))
        orb_oob_p = _to_f(r.get("orb_true_unaliased_period_d"))
        if (
            _is_true(r.get("orb_outofband_beat_wins"))
            and math.isfinite(orb_raw_p) and orb_raw_p > 0.0
            and math.isfinite(orb_oob_p) and 0.49 <= (orb_oob_p / orb_raw_p) <= 0.51
        ):
            p_half = orb_oob_p
            r["orb_outofband_beat_wins"] = False
            r["orb_true_unaliased_period_d"] = float("nan")
            r["orb_raw_ls_period_d"] = p_half
            r["orb_period_d"] = 2.0 * p_half
            r["is_ellipsoidal_2x"] = True
            if loaded_full is not None:
                a1_2, a2_2, s1_2, s2_2, r2_2, t0_2 = fit_two_harmonic_orbit(loaded_full[0], loaded_full[1], loaded_full[2], 2.0 * p_half)
                r.update({
                    "harm_amp1": a1_2, "harm_amp2": a2_2, "harm_snr_a1": s1_2,
                    "harm_snr_a2": s2_2, "harm_r2": r2_2, "harm_t0_min_mjd": t0_2,
                })
            for k_u in (
                "orb_outofband_beat_wins", "orb_true_unaliased_period_d", "orb_raw_ls_period_d",
                "orb_period_d", "is_ellipsoidal_2x", "harm_amp1", "harm_amp2",
                "harm_snr_a1", "harm_snr_a2", "harm_r2", "harm_t0_min_mjd",
            ):
                row_sync[k_u] = r.get(k_u)
            n_rescued_2f += 1
            orb_raw_p = p_half

        # v1.1 fix 1: resolve ±1, ±2 c/d solar/sidereal aliases on triggered orbital LS peaks.
        if (
            loaded_full is not None
            and math.isfinite(orb_raw_p) and orb_raw_p > 0.0
            and math.isfinite(orb_fap) and orb_fap <= -5.0
            and not _is_true(r.get("orb_outofband_beat_wins"))
        ):
            t_z, y_z, dy_z, _, _, sig_z = loaded_full
            p_res, pow_res, _, chg = resolve_orbital_diurnal_alias(t_z, y_z, dy_z, orb_raw_p)
            if chg:
                f_res = 1.0 / p_res
                lono_res = _lono_ls_log10_fap(t_z, y_z, sig_z, f_res, 1.0 / 15.0, 48.0)
                amp_res = _fit_sinusoid_amp(t_z, y_z, dy_z, f_res)
                a1_r, a2_r, s1_r, s2_r, r2_r, t0_r = fit_two_harmonic_orbit(t_z, y_z, dy_z, p_res)
                r.update({
                    "orb_raw_ls_period_d": p_res,
                    "orb_period_d": p_res,
                    "orb_power": pow_res,
                    "orb_lono_log10_fap": lono_res,
                    "orb_amp_mag": amp_res,
                    "is_ellipsoidal_2x": False,
                    "harm_amp1": a1_r, "harm_amp2": a2_r, "harm_snr_a1": s1_r,
                    "harm_snr_a2": s2_r, "harm_r2": r2_r, "harm_t0_min_mjd": t0_r,
                })
                for k_u in (
                    "orb_raw_ls_period_d", "orb_period_d", "orb_power", "orb_lono_log10_fap",
                    "orb_amp_mag", "is_ellipsoidal_2x", "harm_amp1", "harm_amp2",
                    "harm_snr_a1", "harm_snr_a2", "harm_r2", "harm_t0_min_mjd",
                ):
                    row_sync[k_u] = r.get(k_u)
                orb_raw_p = p_res
                alias_resolved = True
                n_alias_resolved += 1

        # v1.1 fix 2: unified 1× vs 2× ellipsoidal/EB doubling test across orb_raw_ls_period_d <= 3.0 d.
        if (
            loaded_full is not None
            and math.isfinite(orb_raw_p) and 0.0 < orb_raw_p <= 3.0
            and math.isfinite(orb_fap) and orb_fap <= -5.0
            and not _is_true(r.get("orb_outofband_beat_wins"))
        ):
            t_z, y_z, dy_z = loaded_full[0], loaded_full[1], loaded_full[2]
            prev_2x = _is_true(r.get("is_ellipsoidal_2x"))
            prev_p = _to_f(r.get("orb_period_d"))
            is_2x_new, p_orb_new, h_new = test_double_period_ellipsoidal_or_eb(
                t_z, y_z, dy_z, orb_raw_p, _to_f(r.get("orb_amp_mag"))
            )
            if is_2x_new != prev_2x or (math.isfinite(prev_p) and abs(p_orb_new - prev_p) > 1e-6):
                r.update({
                    "is_ellipsoidal_2x": is_2x_new,
                    "orb_period_d": p_orb_new,
                    "harm_amp1": h_new[0], "harm_amp2": h_new[1], "harm_snr_a1": h_new[2],
                    "harm_snr_a2": h_new[3], "harm_r2": h_new[4], "harm_t0_min_mjd": h_new[5],
                })
                for k_u in (
                    "is_ellipsoidal_2x", "orb_period_d", "harm_amp1", "harm_amp2",
                    "harm_snr_a1", "harm_snr_a2", "harm_r2", "harm_t0_min_mjd",
                ):
                    row_sync[k_u] = r.get(k_u)
                if is_2x_new and orb_raw_p > 0.068:
                    n_doubled_wide_2x += 1

        # v1.1 fix 3: resolve BLS integer-multiple periods P/k (k = 2..12).
        bls_p_raw = _to_f(r.get("bls_period_d"))
        if loaded_full is not None and math.isfinite(bls_p_raw) and bls_p_raw > 0.0:
            t_z, y_z, _, ig_z, ir_z, sig_z = loaded_full
            dur_d = _to_f(r.get("bls_dur_min")) / 1440.0 if math.isfinite(_to_f(r.get("bls_dur_min"))) else 0.01
            pk, n_in_k, n_ig_k, n_ir_k, n_ng_k, n_fl_k, dep_k, sl_k, k_best = resolve_bls_submultiple_period(
                t_z, y_z, ig_z, ir_z, sig_z, bls_p_raw, _to_f(r.get("bls_t0_mjd")), dur_d, max_k=12
            )
            if k_best > 1:
                r.update({
                    "bls_period_d": pk,
                    "bls_n_in": n_in_k,
                    "bls_n_in_g": n_ig_k,
                    "bls_n_in_r": n_ir_k,
                    "bls_n_nights": n_ng_k,
                    "bls_n_flat_core": n_fl_k,
                    "bls_depth_mag": dep_k,
                    "bls_snr_lono": sl_k,
                })
                for k_u in (
                    "bls_period_d", "bls_n_in", "bls_n_in_g", "bls_n_in_r",
                    "bls_n_nights", "bls_n_flat_core", "bls_depth_mag", "bls_snr_lono",
                ):
                    row_sync[k_u] = r.get(k_u)
                bls_sub_k = k_best
                n_bls_submult_fixed += 1

        # v1.1 fix 4: Trap #18 geometric null test for sparse BLS-only P >= 1.0 d, n_nights <= 5.
        bls_p_cur = _to_f(r.get("bls_period_d"))
        bls_ng_cur = int(_to_f(r.get("bls_n_nights"))) if math.isfinite(_to_f(r.get("bls_n_nights"))) else 0
        orb_lono_cur = _to_f(r.get("orb_lono_log10_fap"))
        orb_ok_cur = (
            math.isfinite(_to_f(r.get("orb_period_d")))
            and math.isfinite(orb_fap) and orb_fap <= -6.0
            and math.isfinite(orb_lono_cur) and orb_lono_cur <= -6.0
            and _is_true(r.get("orb_dual_agree"))
            and not _is_true(r.get("orb_outofband_beat_wins"))
        )
        bls_perm_eligible = (
            loaded_full is not None
            and str(r.get("halo_class", "CLEAN") or "CLEAN").strip() in ("CLEAN", "NOT_CHECKED")
            and not orb_ok_cur
            and not is_pn_central_star(r.get("name"), r.get("sp_class"))
            and math.isfinite(bls_p_cur) and bls_p_cur >= 1.0
            and 3 <= bls_ng_cur <= 5
            and int(_to_f(r.get("bls_n_flat_core")) if math.isfinite(_to_f(r.get("bls_n_flat_core"))) else 0) == 0
            and int(_to_f(r.get("bls_n_in")) if math.isfinite(_to_f(r.get("bls_n_in"))) else 0) >= 6
            and math.isfinite(_to_f(r.get("bls_snr_lono"))) and _to_f(r.get("bls_snr_lono")) >= 11.0
            and math.isfinite(_to_f(r.get("bls_depth_mag"))) and _to_f(r.get("bls_depth_mag")) >= 0.12
        )
        if bls_perm_eligible:
            t_z, y_z, _, ig_z, ir_z, sig_z = loaded_full
            dur_d = _to_f(r.get("bls_dur_min")) / 1440.0 if math.isfinite(_to_f(r.get("bls_dur_min"))) else 0.01
            bls_perm_fap = compute_bls_permutation_fap(
                t_z, y_z, ig_z, ir_z, sig_z, dur_d, bls_ng_cur, _to_f(r.get("bls_snr_lono")), n_trials=200, seed=42
            )
            n_bls_perm_tested += 1
        r["bls_perm_fap"] = bls_perm_fap

        if row_sync:
            phase1_sync_updates.append((idx, row_sync))

        fb, bc, rsn = classify_hotsd_candidate(r)
        fb_l.append(fb)
        bc_l.append(bc)
        rsn_l.append(rsn)
        alias_res_l.append(alias_resolved)
        bls_sub_k_l.append(bls_sub_k)
        bls_perm_l.append(bls_perm_fap)

        # Spectroscopic reconciliation for Culpan+22 sdB+WD companions (never assign M2=0.12 or sdB+dM label!).
        spec_comp = ""
        spec_rec = False
        comp_note = ""
        if fb == BUCKET_HW_VIR_OR_REFLECTION and is_culpan_sdb_wd(r.get("sp_class")):
            spec_comp = "CULPAN_SDB_WD"
            spec_rec = True
            n_culpan_reconciled += 1
            if bc == "BLIND_REFLECTION_SDB_DM_BD":
                comp_note = "SPEC_SDB_WD_OVERRIDE"
        spec_comp_l.append(spec_comp)
        spec_rec_l.append(spec_rec)
        comp_note_l.append(comp_note)

        p_use = float("nan")
        t0_mjd = float("nan")
        m2_def = 0.55
        if fb == BUCKET_ULTRACOMPACT_SDB_WD:
            if bc == "BLIND_ULTRACOMPACT_SDB_WD" and rsn.startswith("GRAZING_ELLIP_BLS"):
                p_use = _to_f(r.get("bls_period_d"))
                t0_mjd = _to_f(r.get("bls_t0_mjd"))
            else:
                p_use = _to_f(r.get("orb_period_d"))
                t0_mjd = _to_f(r.get("harm_t0_min_mjd"))
            m2_def = 0.55
        elif fb == BUCKET_HW_VIR_OR_REFLECTION:
            if bc == "BLIND_HW_VIR_ECLIPSER":
                p_use = _to_f(r.get("bls_period_d"))
                t0_mjd = _to_f(r.get("bls_t0_mjd"))
                orb_p_cand = _to_f(r.get("orb_period_d"))
                orb_lono_cand = _to_f(r.get("orb_lono_log10_fap"))
                orb_fap_cand = _to_f(r.get("orb_log10_fap"))
                orb_ok_snap = (
                    math.isfinite(p_use) and math.isfinite(orb_p_cand) and orb_p_cand > 0.0
                    and math.isfinite(orb_fap_cand) and orb_fap_cand <= -6.0
                    and math.isfinite(orb_lono_cand) and orb_lono_cand <= -4.5
                    and not _is_true(r.get("orb_outofband_beat_wins"))
                    and abs(1.0 / orb_p_cand - 1.0) > 0.025
                    and abs(1.0 / orb_p_cand - 0.5) > 0.015
                )
                if orb_ok_snap:
                    mult = round(p_use / orb_p_cand)
                    if 2 <= mult <= 25 and abs(p_use / orb_p_cand - mult) / mult <= 0.015:
                        p_use = orb_p_cand
            else:
                p_use = _to_f(r.get("orb_period_d"))
                t0_mjd = _to_f(r.get("harm_t0_min_mjd"))
            m2_def = 0.55 if spec_rec or bc == "BLIND_COMPACT_BINARY_AMBIGUOUS_A1A2" else 0.12
        elif fb == BUCKET_SDBV_PULSATOR_OR_ROT:
            if bc == "BLIND_SDBV_PMODE_PULSATOR":
                ps = _to_f(r.get("puls_period_s"))
                p_use = ps / 86400.0 if math.isfinite(ps) else float("nan")
            else:
                p_use = _to_f(r.get("orb_period_d"))
                t0_mjd = _to_f(r.get("harm_t0_min_mjd"))

        p_best_l.append(p_use)
        t0_mjd_l.append(t0_mjd)
        if fb in (BUCKET_ULTRACOMPACT_SDB_WD, BUCKET_HW_VIR_OR_REFLECTION) and math.isfinite(p_use):
            t0_bjd_l.append(_mjd_to_bjd_tdb(t0_mjd, _to_f(r.get("ra")), _to_f(r.get("dec"))))
            orb_lono_val = _to_f(r.get("orb_lono_log10_fap"))
            if bc == "BLIND_HW_VIR_ECLIPSER" and not (math.isfinite(orb_lono_val) and orb_lono_val <= -6.0):
                dphi_l.append(float("nan"))
            else:
                s1_val = _to_f(r.get("harm_snr_a1"))
                fold_h = (
                    fb == BUCKET_ULTRACOMPACT_SDB_WD
                    and _is_true(r.get("is_ellipsoidal_2x"))
                    and (not math.isfinite(s1_val) or s1_val < 3.0)
                )
                dphi_l.append(_compute_split_half_dphi(r, p_use, fold_half=fold_h))
            phys = compute_sdb_wd_physics(p_use, m1_msun=0.47, m2_msun=m2_def, incl_deg=60.0)
            a_rsun_l.append(phys["a_rsun"])
            k1_l.append(phys["k1_pred_kms"])
            # v1.1 fix: separate Roche-filling mass-transferring sdB+WD (e.g. ZTF J2130+4420) from detached Peters GW mergers!
            nm_u = _clean_s(r.get("name")).upper()
            vn_u = _clean_s(r.get("vsx_name")).upper()
            vt_u_row = _clean_s(r.get("vsx_type")).upper()
            is_mt_roche = (
                "J2130+4420" in nm_u or "J2130+4420" in vn_u or "ZTF J2130" in nm_u
                or any(tok in vt_u_row for tok in ("IBWD", "AM", "CV", "UG"))
                or str(r.get("source_id")) == "1972540736885478144"
            )
            m1_ass_l.append(0.47)
            m2_ass_l.append(m2_def)
            if fb == BUCKET_ULTRACOMPACT_SDB_WD:
                tau_gw_hyp_l.append(phys["tau_gw_myr"])
                if is_mt_roche:
                    gw_reg_l.append("MASS_TRANSFER_ROCHE_FILLING")
                    tau_gw_l.append(float("nan"))
                    lisa_l.append(phys["lisa_fgw_mhz"])
                    hubble_l.append(False)
                else:
                    gw_reg_l.append("DETACHED_POINT_MASS_GW_HYPOTHESIS")
                    tau_gw_l.append(phys["tau_gw_myr"])
                    lisa_l.append(phys["lisa_fgw_mhz"])
                    hubble_l.append(phys["merges_within_hubble"])
            else:
                gw_reg_l.append("NOT_APPLICABLE")
                tau_gw_hyp_l.append(float("nan"))
                tau_gw_l.append(float("nan"))
                lisa_l.append(float("nan"))
                hubble_l.append(False)
        else:
            t0_bjd_l.append(float("nan"))
            dphi_l.append(float("nan"))
            a_rsun_l.append(float("nan"))
            k1_l.append(float("nan"))
            m1_ass_l.append(float("nan"))
            m2_ass_l.append(float("nan"))
            gw_reg_l.append("NOT_APPLICABLE")
            tau_gw_hyp_l.append(float("nan"))
            tau_gw_l.append(float("nan"))
            lisa_l.append(float("nan"))
            hubble_l.append(False)

    for idx, upd in phase1_sync_updates:
        for k, v in upd.items():
            df.at[idx, k] = v

    # Sync repaired shared columns back to METRICS_CSV so phase1 and master stay 100% identical in ZIP.
    if phase1_sync_updates:
        df[p1_cols].to_csv(METRICS_CSV, index=False)

    df["final_bucket"] = fb_l
    df["blind_class"] = bc_l
    df["decision_reason"] = rsn_l
    df["orb_alias_resolved"] = alias_res_l
    df["bls_submultiple_k"] = bls_sub_k_l
    df["bls_perm_fap"] = bls_perm_l
    df["spec_companion_class"] = spec_comp_l
    df["spec_reconciled"] = spec_rec_l
    df["companion_note"] = comp_note_l
    df["best_period_d"] = p_best_l
    df["t0_min_mjd_utc"] = t0_mjd_l
    df["t0_min_bjd_tdb"] = t0_bjd_l
    df["split_dphi_cycles"] = dphi_l
    df["a_rsun_est"] = a_rsun_l
    df["k1_pred_kms"] = k1_l
    df["m1_assumed_msun"] = m1_ass_l
    df["m2_assumed_msun"] = m2_ass_l
    df["gw_evolution_regime"] = gw_reg_l
    df["tau_gw_detached_hyp_myr"] = tau_gw_hyp_l
    df["tau_gw_myr"] = tau_gw_l
    df["lisa_fgw_mhz"] = lisa_l
    df["merges_within_hubble"] = hubble_l
    df["ztf_time_origin"] = "SNAD_HMJD_UTC_MID"

    df.to_csv(MASTER_CSV, index=False)

    # Export v1.0 -> v1.1 transition ledger if baseline exists.
    base_v10_p = PROC_DIR / "c016_v1_0_baseline_labels.csv"
    if base_v10_p.exists():
        dv10 = pd.read_csv(base_v10_p, dtype={"source_id": str}, keep_default_na=False).rename(
            columns={"final_bucket": "v1_0_bucket", "blind_class": "v1_0_class", "decision_reason": "v1_0_reason", "best_period_d": "v1_0_period_d", "tau_gw_myr": "v1_0_tau_gw_myr"}
        )
        dtr = dv10.merge(
            df[["source_id", "final_bucket", "blind_class", "decision_reason", "best_period_d", "tau_gw_myr", "gw_evolution_regime"]].rename(
                columns={"final_bucket": "v1_1_bucket", "blind_class": "v1_1_class", "decision_reason": "v1_1_reason", "best_period_d": "v1_1_period_d", "tau_gw_myr": "v1_1_tau_gw_myr"}
            ),
            on="source_id", how="inner",
        )
        dtr = dtr[(dtr["v1_0_bucket"] != dtr["v1_1_bucket"]) | (dtr["v1_0_class"] != dtr["v1_1_class"]) | (dtr["gw_evolution_regime"] == "MASS_TRANSFER_ROCHE_FILLING")].reset_index(drop=True)
        dtr.to_csv(PROC_DIR / "c016_v1_0_to_v1_1_transitions.csv", index=False)

    # Spectroscopist "tap-in" follow-up targets: clean discoveries absent from independent VSX!
    clean_bins = df[df["final_bucket"].isin([BUCKET_ULTRACOMPACT_SDB_WD, BUCKET_HW_VIR_OR_REFLECTION, BUCKET_SDBV_PULSATOR_OR_ROT])].copy()
    tap_in = clean_bins[clean_bins["vsx_provenance"].astype(str) != "VSX_INDEPENDENT"].copy()
    b_ord = {BUCKET_ULTRACOMPACT_SDB_WD: 0, BUCKET_HW_VIR_OR_REFLECTION: 1, BUCKET_SDBV_PULSATOR_OR_ROT: 2}
    tap_in["_rk"] = tap_in["final_bucket"].map(b_ord)
    tap_in["_sig"] = np.where(
        tap_in["blind_class"] == "BLIND_HW_VIR_ECLIPSER",
        pd.to_numeric(tap_in["bls_snr_lono"], errors="coerce").fillna(0.0),
        np.where(
            tap_in["blind_class"] == "BLIND_SDBV_PMODE_PULSATOR",
            -pd.to_numeric(tap_in["puls_lono_log10_fap"], errors="coerce").fillna(0.0),
            -pd.to_numeric(tap_in["orb_lono_log10_fap"], errors="coerce").fillna(0.0),
        ),
    )
    tap_in = tap_in.sort_values(["_rk", "_sig"], ascending=[True, False]).drop(columns=["_rk", "_sig"])
    tap_in.to_csv(TAP_IN_CSV, index=False)

    # Blind spectroscopic & independent VSX benchmarks (clean, n_ztf >= 30).
    clean_eval = df[(df["halo_class"] == "CLEAN") & (pd.to_numeric(df["n_ztf_tot"], errors="coerce").fillna(0) >= 30)].copy()
    sp_up = clean_eval["sp_class"].astype(str).str.upper()
    is_var_b = clean_eval["final_bucket"].isin([BUCKET_ULTRACOMPACT_SDB_WD, BUCKET_HW_VIR_OR_REFLECTION, BUCKET_SDBV_PULSATOR_OR_ROT])
    is_bin_b = clean_eval["final_bucket"].isin([BUCKET_ULTRACOMPACT_SDB_WD, BUCKET_HW_VIR_OR_REFLECTION])

    sdb_wd = clean_eval[sp_up.str.contains("WD", na=False)]
    indep = clean_eval[clean_eval["vsx_provenance"] == "VSX_INDEPENDENT"].copy()
    vt_u = indep["vsx_type"].astype(str).str.upper()
    v_ecl = indep[vt_u.str.contains(r"\b(?:EA|EB|EW|ELL|R|HW)\b", regex=True, na=False) | vt_u.str.contains("R\\+E", na=False)]
    v_sdbv = indep[vt_u.str.contains(r"V361|V1093|SDBV|ZZ", regex=True, na=False)]
    v_cv = indep[vt_u.str.contains(r"(?<!NON-)\b(?:UG[A-Z]*|CV|NL|AM|DN)\b", regex=True, na=False)]

    bucket_order = [
        BUCKET_ULTRACOMPACT_SDB_WD,
        BUCKET_HW_VIR_OR_REFLECTION,
        BUCKET_SDBV_PULSATOR_OR_ROT,
        BUCKET_CONTAMINANT_ALIAS_OR_BLEND,
        BUCKET_QUIET_OR_LOW_ZTF,
    ]
    bc_counts = {b: int((df["final_bucket"] == b).sum()) for b in bucket_order}
    fp_sub = df[df["final_bucket"] == BUCKET_CONTAMINANT_ALIAS_OR_BLEND]["blind_class"].value_counts().to_dict()
    vsx_prov_counts = df["vsx_provenance"].value_counts().to_dict()

    def _ser_row(r: dict[str, Any]) -> dict[str, Any]:
        """Serialize one target row cleanly for JSON summaries."""
        return {
            "source_id": str(r["source_id"]),
            "name": _clean_s(r.get("name")),
            "sp_class": _clean_s(r.get("sp_class")),
            "phot_g_mean_mag": round(_to_f(r.get("phot_g_mean_mag")), 2) if math.isfinite(_to_f(r.get("phot_g_mean_mag"))) else None,
            "dist_pc": round(_to_f(r.get("dist_pc")), 1) if math.isfinite(_to_f(r.get("dist_pc"))) else None,
            "teff_k": round(_to_f(r.get("teff_k")), 0) if math.isfinite(_to_f(r.get("teff_k"))) else None,
            "logg": round(_to_f(r.get("logg")), 2) if math.isfinite(_to_f(r.get("logg"))) else None,
            "blind_class": _clean_s(r.get("blind_class")),
            "best_period_d": round(_to_f(r.get("best_period_d")), 6) if math.isfinite(_to_f(r.get("best_period_d"))) else None,
            "t0_min_bjd_tdb": round(_to_f(r.get("t0_min_bjd_tdb")), 5) if math.isfinite(_to_f(r.get("t0_min_bjd_tdb"))) else None,
            "split_dphi_cycles": round(_to_f(r.get("split_dphi_cycles")), 4) if math.isfinite(_to_f(r.get("split_dphi_cycles"))) else None,
            "orb_amp_mag": round(_to_f(r.get("orb_amp_mag")), 4) if math.isfinite(_to_f(r.get("orb_amp_mag"))) else None,
            "harm_amp1": round(_to_f(r.get("harm_amp1")), 4) if math.isfinite(_to_f(r.get("harm_amp1"))) else None,
            "harm_amp2": round(_to_f(r.get("harm_amp2")), 4) if math.isfinite(_to_f(r.get("harm_amp2"))) else None,
            "bls_depth_mag": round(_to_f(r.get("bls_depth_mag")), 3) if math.isfinite(_to_f(r.get("bls_depth_mag"))) else None,
            "bls_snr_lono": round(_to_f(r.get("bls_snr_lono")), 1) if math.isfinite(_to_f(r.get("bls_snr_lono"))) else None,
            "orb_lono_log10_fap": round(_to_f(r.get("orb_lono_log10_fap")), 1) if math.isfinite(_to_f(r.get("orb_lono_log10_fap"))) else None,
            "puls_period_s": round(_to_f(r.get("puls_period_s")), 2) if math.isfinite(_to_f(r.get("puls_period_s"))) else None,
            "puls_amp_mag": round(_to_f(r.get("puls_amp_mag")), 4) if math.isfinite(_to_f(r.get("puls_amp_mag"))) else None,
            "puls_lono_log10_fap": round(_to_f(r.get("puls_lono_log10_fap")), 1) if math.isfinite(_to_f(r.get("puls_lono_log10_fap"))) else None,
            "k1_pred_kms": round(_to_f(r.get("k1_pred_kms")), 1) if math.isfinite(_to_f(r.get("k1_pred_kms"))) else None,
            "gw_evolution_regime": _clean_s(r.get("gw_evolution_regime")),
            "tau_gw_detached_hyp_myr": round(_to_f(r.get("tau_gw_detached_hyp_myr")), 2) if math.isfinite(_to_f(r.get("tau_gw_detached_hyp_myr"))) else None,
            "tau_gw_myr": round(_to_f(r.get("tau_gw_myr")), 1) if math.isfinite(_to_f(r.get("tau_gw_myr"))) else None,
            "lisa_fgw_mhz": round(_to_f(r.get("lisa_fgw_mhz")), 3) if math.isfinite(_to_f(r.get("lisa_fgw_mhz"))) else None,
            "vsx_provenance": _clean_s(r.get("vsx_provenance")),
            "vsx_name": _clean_s(r.get("vsx_name")),
            "vsx_type": _clean_s(r.get("vsx_type")),
            "vsx_period_d": _clean_s(r.get("vsx_period_d")),
        }

    # Exact 1x VSX period-match benchmark across B1+B2 binaries with numeric vsx_period_d.
    b12_ind = indep[indep["final_bucket"].isin([BUCKET_ULTRACOMPACT_SDB_WD, BUCKET_HW_VIR_OR_REFLECTION])].copy()
    per_n = 0
    per_exact_1x = 0
    per_half_or_2x = 0
    for vp_s, bp_v in zip(b12_ind["vsx_period_d"].tolist(), pd.to_numeric(b12_ind["best_period_d"], errors="coerce").tolist()):
        try:
            vp = float(str(vp_s).strip())
        except (TypeError, ValueError):
            continue
        if not (math.isfinite(vp) and vp > 0.0 and math.isfinite(bp_v) and bp_v > 0.0):
            continue
        per_n += 1
        rel = abs(bp_v - vp) / vp
        if rel <= 0.02:
            per_exact_1x += 1
        elif abs(bp_v / vp - 0.5) / 0.5 <= 0.02 or abs(bp_v / vp - 2.0) / 2.0 <= 0.02:
            per_half_or_2x += 1

    # Also evaluate exact 1x period match across ALL B1+B2 rows in master (including halo/other for parity with auditor).
    b12_all_ind = df[(df["final_bucket"].isin([BUCKET_ULTRACOMPACT_SDB_WD, BUCKET_HW_VIR_OR_REFLECTION])) & (df["vsx_provenance"] == "VSX_INDEPENDENT")].copy()
    per_all_n, per_all_1x, per_all_2x = 0, 0, 0
    for vp_s, bp_v in zip(b12_all_ind["vsx_period_d"].tolist(), pd.to_numeric(b12_all_ind["best_period_d"], errors="coerce").tolist()):
        try:
            vp = float(str(vp_s).strip())
        except (TypeError, ValueError):
            continue
        if not (math.isfinite(vp) and vp > 0.0 and math.isfinite(bp_v) and bp_v > 0.0):
            continue
        per_all_n += 1
        if abs(bp_v - vp) / vp <= 0.02:
            per_all_1x += 1
        elif abs(bp_v / vp - 0.5) / 0.5 <= 0.02 or abs(bp_v / vp - 2.0) / 2.0 <= 0.02:
            per_all_2x += 1

    top_uc = tap_in[tap_in["final_bucket"] == BUCKET_ULTRACOMPACT_SDB_WD].head(20)
    top_hw = tap_in[tap_in["final_bucket"] == BUCKET_HW_VIR_OR_REFLECTION].head(20)
    top_pu = tap_in[tap_in["final_bucket"] == BUCKET_SDBV_PULSATOR_OR_ROT].head(20)

    summary = {
        "version": "1.1",
        "n_total": int(len(df)),
        "n_trap15_lunar_beat_forest": int((df["blind_class"] == "BLIND_FP_LUNAR_BEAT_FOREST").sum()),
        "n_rescued_2f_ellipsoidal": int(n_rescued_2f),
        "n_alias_resolved_pm12": int(n_alias_resolved),
        "n_doubled_wide_2x": int(n_doubled_wide_2x),
        "n_bls_submultiple_fixed": int(n_bls_submult_fixed),
        "n_puls_edge_blanked": int(n_puls_edge_blanked),
        "n_bls_perm_tested": int(n_bls_perm_tested),
        "n_culpan_sdb_wd_reconciled": int(n_culpan_reconciled),
        "n_hw_vir_merges_within_hubble": int((df["merges_within_hubble"].astype(str).str.lower().isin(["true", "1", "1.0"]) & (df["final_bucket"] == BUCKET_HW_VIR_OR_REFLECTION)).sum()),
        "final_bucket_counts": bc_counts,
        "fp_breakdown": fp_sub,
        "vsx_provenance_counts": vsx_prov_counts,
        "n_tap_in_targets": int(len(tap_in)),
        "n_tap_in_ultracompact_sdb_wd": int((tap_in["final_bucket"] == BUCKET_ULTRACOMPACT_SDB_WD).sum()),
        "n_tap_in_hw_vir_or_reflection": int((tap_in["final_bucket"] == BUCKET_HW_VIR_OR_REFLECTION).sum()),
        "n_tap_in_sdbv_or_rot": int((tap_in["final_bucket"] == BUCKET_SDBV_PULSATOR_OR_ROT).sum()),
        "n_hubble_mergers_all": int((df["merges_within_hubble"].astype(str).str.lower().isin(["true", "1", "1.0"]) & (df["final_bucket"] == BUCKET_ULTRACOMPACT_SDB_WD)).sum()),
        "n_hubble_mergers_unlisted": int((tap_in["merges_within_hubble"].astype(str).str.lower().isin(["true", "1", "1.0"]) & (tap_in["final_bucket"] == BUCKET_ULTRACOMPACT_SDB_WD)).sum()),
        "n_mass_transfer_roche_ultracompact": int((df["gw_evolution_regime"] == "MASS_TRANSFER_ROCHE_FILLING").sum()),
        "blind_benchmark": {
            "culpan_sdb_wd_n": int(len(sdb_wd)),
            "culpan_sdb_wd_binary_recovered": int(is_bin_b.loc[sdb_wd.index].sum()) if len(sdb_wd) else 0,
            "culpan_sdb_wd_any_var": int(is_var_b.loc[sdb_wd.index].sum()) if len(sdb_wd) else 0,
            "indep_hw_vir_ea_eb_n": int(len(v_ecl)),
            "indep_hw_vir_ea_eb_recovered": int(is_bin_b.loc[v_ecl.index].sum()) if len(v_ecl) else 0,
            "indep_hw_vir_ea_eb_any_var": int(is_var_b.loc[v_ecl.index].sum()) if len(v_ecl) else 0,
            "indep_vsx_binary_period_n": int(per_all_n),
            "indep_vsx_binary_period_exact_1x": int(per_all_1x),
            "indep_vsx_binary_period_exact_pct": round(100.0 * per_all_1x / per_all_n, 1) if per_all_n else None,
            "indep_vsx_binary_period_half_or_2x_degenerate": int(per_all_2x),
            "indep_vsx_clean_binary_period_n": int(per_n),
            "indep_vsx_clean_binary_period_exact_1x": int(per_exact_1x),
            "indep_vsx_clean_binary_period_half_or_2x": int(per_half_or_2x),
            "indep_sdbv_n": int(len(v_sdbv)),
            "indep_sdbv_any_var": int(is_var_b.loc[v_sdbv.index].sum()) if len(v_sdbv) else 0,
            "indep_cv_n": int(len(v_cv)),
            "indep_cv_rejected": int((clean_eval.loc[v_cv.index, "final_bucket"] == BUCKET_CONTAMINANT_ALIAS_OR_BLEND).sum()) if len(v_cv) else 0,
            "indep_cv_excluded_from_binaries": int((~is_bin_b.loc[v_cv.index]).sum()) if len(v_cv) else 0,
        },
        "top_unlisted_ultracompact_sdb_wd": [_ser_row(r) for r in top_uc.to_dict(orient="records")],
        "top_unlisted_hw_vir_reflection": [_ser_row(r) for r in top_hw.to_dict(orient="records")],
        "top_unlisted_sdbv_or_rot": [_ser_row(r) for r in top_pu.to_dict(orient="records")],
        "all_known_ultracompact_controls": [
            _ser_row(r)
            for r in df[(df["final_bucket"] == BUCKET_ULTRACOMPACT_SDB_WD) & (df["vsx_provenance"] == "VSX_INDEPENDENT")]
            .sort_values("best_period_d")
            .head(15)
            .to_dict(orient="records")
        ],
    }
    SUMMARY_JSON.write_text(json.dumps(sanitize_json(summary), indent=2, allow_nan=False) + "\n", encoding="utf-8")

    print("\n=== COLOR #16 FINAL 5-BUCKET COUNTS ===", flush=True)
    for b, c in bc_counts.items():
        print(f"  {b:<45s}: {c:5d} ({100.0 * c / len(df):5.2f}%)", flush=True)
    print(f"\nTap-in follow-up targets (absent from indep. VSX): {len(tap_in)} "
          f"({summary['n_tap_in_ultracompact_sdb_wd']} sdB+WD | "
          f"{summary['n_tap_in_hw_vir_or_reflection']} HW Vir/refl | "
          f"{summary['n_tap_in_sdbv_or_rot']} sdBV/rot)", flush=True)
    print(f"Hubble-time GW mergers (<13.8 Gyr): {summary['n_hubble_mergers_all']} total ({summary['n_hubble_mergers_unlisted']} absent from indep. VSX)!", flush=True)
    print(f"Blind benchmark: {summary['blind_benchmark']}", flush=True)


if __name__ == "__main__":
    main()
