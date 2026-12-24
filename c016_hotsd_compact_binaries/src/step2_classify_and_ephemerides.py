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
    _is_true,
    angular_sep_arcsec,
    classify_hotsd_candidate,
    compute_sdb_wd_physics,
    fit_two_harmonic_orbit,
    is_orbital_alias,
    propagate_ra_dec,
    sanitize_json,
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


def _mjd_to_bjd_tdb(mjd_utc: float, ra_deg: float, dec_deg: float) -> float:
    """Convert a Palomar mid-exposure MJD (UTC) timestamp to exact BJD_TDB."""
    if not (math.isfinite(mjd_utc) and math.isfinite(ra_deg) and math.isfinite(dec_deg)):
        return float("nan")
    try:
        tm = Time(float(mjd_utc), format="mjd", scale="utc", location=PALOMAR_LOC)
        sc = SkyCoord(ra=float(ra_deg) * u.deg, dec=float(dec_deg) * u.deg, frame="icrs")
        ltt = tm.light_travel_time(sc, kind="barycentric")
        return float((tm.tdb + ltt).jd)
    except Exception:
        return float("nan")


def _load_clean_ztf_arrays(row: dict[str, Any]) -> tuple[np.ndarray, np.ndarray, np.ndarray] | None:
    """Load spatially filtered, per-(filtercode, oid) aligned ZTF DR arrays."""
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
    dy = np.full_like(y, max(float(np.median(df["magerr"].to_numpy(float))), 0.010))
    return t, y, dy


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
    a_rsun_l, k1_l, tau_gw_l, lisa_l, hubble_l = [], [], [], [], []
    demoted_2x_updates: list[tuple[int, dict[str, Any]]] = []
    rescued_2f_updates: list[tuple[int, dict[str, Any]]] = []

    records = df.to_dict(orient="records")
    for idx, r in enumerate(records):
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
            loaded = _load_clean_ztf_arrays(r)
            if loaded is not None:
                a1_2, a2_2, s1_2, s2_2, r2_2, t0_2 = fit_two_harmonic_orbit(loaded[0], loaded[1], loaded[2], 2.0 * p_half)
                r["harm_amp1"] = a1_2
                r["harm_amp2"] = a2_2
                r["harm_snr_a1"] = s1_2
                r["harm_snr_a2"] = s2_2
                r["harm_r2"] = r2_2
                r["harm_t0_min_mjd"] = t0_2
            rescued_2f_updates.append((idx, {
                "orb_outofband_beat_wins": False,
                "orb_true_unaliased_period_d": float("nan"),
                "orb_raw_ls_period_d": r["orb_raw_ls_period_d"],
                "orb_period_d": r["orb_period_d"],
                "is_ellipsoidal_2x": True,
                "harm_amp1": r.get("harm_amp1"),
                "harm_amp2": r.get("harm_amp2"),
                "harm_snr_a1": r.get("harm_snr_a1"),
                "harm_snr_a2": r.get("harm_snr_a2"),
                "harm_r2": r.get("harm_r2"),
                "harm_t0_min_mjd": r.get("harm_t0_min_mjd"),
            }))
            orb_raw_p = p_half

        # Offline fix B: restore 1x period when Phase 1 flagged DOUBLE_2X above P_ls = 0.068 d.
        if _is_true(r.get("is_ellipsoidal_2x")) and math.isfinite(orb_raw_p) and orb_raw_p > 0.068:
            r["is_ellipsoidal_2x"] = False
            r["orb_period_d"] = orb_raw_p
            loaded = _load_clean_ztf_arrays(r)
            if loaded is not None:
                a1_1, a2_1, s1_1, s2_1, r2_1, t0_1 = fit_two_harmonic_orbit(loaded[0], loaded[1], loaded[2], orb_raw_p)
                r["harm_amp1"] = a1_1
                r["harm_amp2"] = a2_1
                r["harm_snr_a1"] = s1_1
                r["harm_snr_a2"] = s2_1
                r["harm_r2"] = r2_1
                r["harm_t0_min_mjd"] = t0_1
            demoted_2x_updates.append((idx, {
                "is_ellipsoidal_2x": False,
                "orb_period_d": r["orb_period_d"],
                "harm_amp1": r.get("harm_amp1"),
                "harm_amp2": r.get("harm_amp2"),
                "harm_snr_a1": r.get("harm_snr_a1"),
                "harm_snr_a2": r.get("harm_snr_a2"),
                "harm_r2": r.get("harm_r2"),
                "harm_t0_min_mjd": r.get("harm_t0_min_mjd"),
            }))

        fb, bc, rsn = classify_hotsd_candidate(r)
        fb_l.append(fb)
        bc_l.append(bc)
        rsn_l.append(rsn)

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
                orb_ok_snap = (
                    math.isfinite(p_use) and math.isfinite(orb_p_cand) and orb_p_cand > 0.0
                    and math.isfinite(orb_lono_cand) and orb_lono_cand <= -6.0
                    and _is_true(r.get("orb_dual_agree"))
                    and not _is_true(r.get("orb_outofband_beat_wins"))
                    and not bool(is_orbital_alias(1.0 / orb_p_cand))
                )
                if orb_ok_snap:
                    mult = round(p_use / orb_p_cand)
                    if 2 <= mult <= 25 and abs(p_use / orb_p_cand - mult) / mult <= 0.015:
                        p_use = orb_p_cand
            else:
                p_use = _to_f(r.get("orb_period_d"))
                t0_mjd = _to_f(r.get("harm_t0_min_mjd"))
            m2_def = 0.12
        elif fb == BUCKET_SDBV_PULSATOR_OR_ROT:
            if bc == "BLIND_SDBV_PMODE_PULSATOR":
                ps = _to_f(r.get("puls_period_s"))
                p_use = ps / 86400.0 if math.isfinite(ps) else float("nan")
            elif bc == "BLIND_SDA_SXPHE_OR_PULSATOR":
                p_use = _to_f(r.get("orb_raw_ls_period_d"))
                t0_mjd = _to_f(r.get("harm_t0_min_mjd"))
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
            tau_gw_l.append(phys["tau_gw_myr"])
            lisa_l.append(phys["lisa_fgw_mhz"])
            hubble_l.append(phys["merges_within_hubble"])
        else:
            t0_bjd_l.append(float("nan"))
            dphi_l.append(float("nan"))
            a_rsun_l.append(float("nan"))
            k1_l.append(float("nan"))
            tau_gw_l.append(float("nan"))
            lisa_l.append(float("nan"))
            hubble_l.append(False)

    for idx, upd in rescued_2f_updates + demoted_2x_updates:
        for k, v in upd.items():
            df.at[idx, k] = v

    # Sync repaired shared columns back to METRICS_CSV so phase1 and master stay 100% identical in ZIP.
    if rescued_2f_updates or demoted_2x_updates:
        df[p1_cols].to_csv(METRICS_CSV, index=False)

    df["final_bucket"] = fb_l
    df["blind_class"] = bc_l
    df["decision_reason"] = rsn_l
    df["best_period_d"] = p_best_l
    df["t0_min_mjd_utc"] = t0_mjd_l
    df["t0_min_bjd_tdb"] = t0_bjd_l
    df["split_dphi_cycles"] = dphi_l
    df["a_rsun_est"] = a_rsun_l
    df["k1_pred_kms"] = k1_l
    df["tau_gw_myr"] = tau_gw_l
    df["lisa_fgw_mhz"] = lisa_l
    df["merges_within_hubble"] = hubble_l

    df.to_csv(MASTER_CSV, index=False)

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
            "tau_gw_myr": round(_to_f(r.get("tau_gw_myr")), 1) if math.isfinite(_to_f(r.get("tau_gw_myr"))) else None,
            "lisa_fgw_mhz": round(_to_f(r.get("lisa_fgw_mhz")), 3) if math.isfinite(_to_f(r.get("lisa_fgw_mhz"))) else None,
            "vsx_provenance": _clean_s(r.get("vsx_provenance")),
            "vsx_name": _clean_s(r.get("vsx_name")),
            "vsx_type": _clean_s(r.get("vsx_type")),
            "vsx_period_d": _clean_s(r.get("vsx_period_d")),
        }

    top_uc = tap_in[tap_in["final_bucket"] == BUCKET_ULTRACOMPACT_SDB_WD].head(20)
    top_hw = tap_in[tap_in["final_bucket"] == BUCKET_HW_VIR_OR_REFLECTION].head(20)
    top_pu = tap_in[tap_in["final_bucket"] == BUCKET_SDBV_PULSATOR_OR_ROT].head(20)

    summary = {
        "n_total": int(len(df)),
        "n_trap15_lunar_beat_forest": int((df["blind_class"] == "BLIND_FP_LUNAR_BEAT_FOREST").sum()),
        "n_rescued_2f_ellipsoidal": int(len(rescued_2f_updates)),
        "n_demoted_2x_above_0p068d": int(len(demoted_2x_updates)),
        "final_bucket_counts": bc_counts,
        "fp_breakdown": fp_sub,
        "vsx_provenance_counts": vsx_prov_counts,
        "n_tap_in_targets": int(len(tap_in)),
        "n_tap_in_ultracompact_sdb_wd": int((tap_in["final_bucket"] == BUCKET_ULTRACOMPACT_SDB_WD).sum()),
        "n_tap_in_hw_vir_or_reflection": int((tap_in["final_bucket"] == BUCKET_HW_VIR_OR_REFLECTION).sum()),
        "n_tap_in_sdbv_or_rot": int((tap_in["final_bucket"] == BUCKET_SDBV_PULSATOR_OR_ROT).sum()),
        "n_hubble_mergers_all": int((df["merges_within_hubble"].astype(str).str.lower().isin(["true", "1", "1.0"]) & (df["final_bucket"] == BUCKET_ULTRACOMPACT_SDB_WD)).sum()),
        "n_hubble_mergers_unlisted": int((tap_in["merges_within_hubble"].astype(str).str.lower().isin(["true", "1", "1.0"]) & (tap_in["final_bucket"] == BUCKET_ULTRACOMPACT_SDB_WD)).sum()),
        "blind_benchmark": {
            "culpan_sdb_wd_n": int(len(sdb_wd)),
            "culpan_sdb_wd_binary_recovered": int(is_bin_b.loc[sdb_wd.index].sum()) if len(sdb_wd) else 0,
            "culpan_sdb_wd_any_var": int(is_var_b.loc[sdb_wd.index].sum()) if len(sdb_wd) else 0,
            "indep_hw_vir_ea_eb_n": int(len(v_ecl)),
            "indep_hw_vir_ea_eb_recovered": int(is_bin_b.loc[v_ecl.index].sum()) if len(v_ecl) else 0,
            "indep_hw_vir_ea_eb_any_var": int(is_var_b.loc[v_ecl.index].sum()) if len(v_ecl) else 0,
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
