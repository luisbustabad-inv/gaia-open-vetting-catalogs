"""Phase 2 (Color #19): Classify Culpan+22 hotsd candidates with P/k, Trap #18, honest GW physics & BJD_TDB.

Evaluates:
1. Blind 5-bucket classification (zero ``VSX`` labels used inside ``classify_hotsd_cand``).
2. Post-sweep ``P / k`` harmonic submultiple resolution (``resolve_bls_submultiple_period``, ``k = 16..2``)
   on all sub-day BLS detections (fixes e.g. ``UX UMa`` ``2x -> 1.000x`` exact).
3. Trap #18 exact zero-flat-core geometric permutation null test (``n_trials = 200``) on all sparse
   (``long_bls_n_nights <= 4``) ``1.025-30 d`` ``BLIND_LONGP_DETACHED_ECLIPSER`` candidates, demoting
   ``p_chance > 0.05`` to ``BLIND_FP_CHANCE_DIP_ALIGNMENT``.
4. Exact Palomar mid-exposure ``BJD_TDB`` primary-minimum ephemerides (``primary_t0_bjd_tdb``).
5. Hypothetical Kepler + Peters (1964) detached ``0.47 + 0.55 Msun sdB+WD`` gravitational-wave merger
   timescale (``tau_gw_sdbwd_hyp_myr`` / ``tau_gw_myr`` alias), computed ONLY for Buckets 1 & 2 and
   explicitly set to ``NaN`` for Bucket 3 pulsators/rotators and known VSX CVs (mass-transferring).
6. Blind independent AAVSO VSX benchmark (``EA/EB/EW/E/HW`` eclipsers, CVs) and period-ratio audit.

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import json
import math
import re
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

SRC_DIR = Path(__file__).resolve().parent
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from hotsd_cand_math import (
    ALL_BUCKETS,
    BUCKET_CONTAMINANT_ALIAS_OR_BLEND,
    BUCKET_HW_VIR_OR_REFLECTION,
    BUCKET_QUIET_OR_LOW_ZTF,
    BUCKET_SDBV_PULSATOR_OR_ROT,
    BUCKET_ULTRACOMPACT_SDB_WD,
    SAFE_NA_VALUES,
    classify_hotsd_cand,
    compute_longp_permutation_fap,
    compute_sdb_wd_physics,
    mjd_to_bjd_tdb,
    resolve_bls_submultiple_period,
    sanitize_json,
)

C19_ROOT = Path(__file__).resolve().parents[1]
RAW_ZTF_DIR = C19_ROOT / "data" / "raw" / "ztf"
PROC_DIR = C19_ROOT / "data" / "processed"
REP_DIR = C19_ROOT / "reports"

METRICS_CSV = PROC_DIR / "c019_phase1_full_metrics.csv"
PHASE1_JSON = PROC_DIR / "phase1_summary.json"
MASTER_CSV = PROC_DIR / "color19_hotsd_cand_master.csv"
CLEAN_CSV = PROC_DIR / "c019_clean_discoveries_master.csv"
LISA_CSV = PROC_DIR / "c019_lisa_gw_candidates.csv"
RV_CSV = PROC_DIR / "c019_rv_telescope_targets.csv"
SUMMARY_JSON = REP_DIR / "c019_phase2_summary.json"

CV_TYPE_RE = re.compile(r"(?:^|[/:+|,\s])(?:UG|UGSU|UGSS|UGZ|UGWZ|CV|NL|AM|DQ|DN|ZAND|N|NA|NB|NC|NR)(?:$|[/:+|,\s])", re.IGNORECASE)
ECL_TYPE_RE = r"(?:^|[/:+|,\s])(?:EA|EB|EW|E|HW)(?:$|[/:+|,\s])"
CV_BENCH_RE = r"(?:^|[/:+|,\s])(?:UG|UGSU|UGSS|UGZ|UGWZ|CV|NL|AM|DQ|DN|ZAND|N|NA|NB|NC|NR)(?:$|[/:+|,\s])"


def _to_f(val: Any) -> float:
    if val is None:
        return float("nan")
    try:
        x = float(val)
    except (TypeError, ValueError):
        return float("nan")
    return x if math.isfinite(x) else float("nan")


def _clean_s(val: Any) -> str:
    if val is None or (isinstance(val, float) and not math.isfinite(val)):
        return ""
    s = str(val).strip()
    return "" if s.lower() == "nan" else s


def _load_ztf_aligned(sid: str) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray] | None:
    """Load cached SNAD ZTF DR JSON/CSV curve with per-(filtercode, oid) quiescent median alignment."""
    p = RAW_ZTF_DIR / f"{sid}.json"
    if not p.exists():
        p = RAW_ZTF_DIR / f"{sid}.csv"
    if not p.exists():
        return None
    if p.suffix.lower() == ".json":
        raw = json.loads(p.read_text(encoding="utf-8"))
        rows: list[tuple[float, float, float, str, str]] = []
        if isinstance(raw, dict):
            for oid, rec in raw.items():
                if not isinstance(rec, dict):
                    continue
                meta = rec.get("meta", {}) if isinstance(rec.get("meta"), dict) else {}
                fc = str(meta.get("filter", "") or rec.get("filtercode", ""))
                for pt in rec.get("lc", []):
                    if pt.get("catflags", 0) == 0:
                        rows.append((float(pt["mjd"]), float(pt["mag"]), float(pt["magerr"]), fc, str(oid)))
        if not rows:
            return None
        z = pd.DataFrame(rows, columns=["mjd", "mag", "magerr", "filtercode", "oid"])
    else:
        z = pd.read_csv(p, dtype={"oid": str, "filtercode": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
        if "catflags" in z.columns:
            z = z[pd.to_numeric(z["catflags"], errors="coerce").fillna(1) == 0]
    if len(z) < 20:
        return None

    t_parts, y_parts, dy_parts, g_parts, r_parts = [], [], [], [], []
    for (fc, _oid), grp in z.groupby(["filtercode", "oid"]):
        if len(grp) < 3 or fc not in ("zg", "zr"):
            continue
        m = pd.to_numeric(grp["mag"], errors="coerce").to_numpy(dtype=np.float64)
        e = pd.to_numeric(grp["magerr"], errors="coerce").to_numpy(dtype=np.float64)
        tt = pd.to_numeric(grp["mjd"], errors="coerce").to_numpy(dtype=np.float64)
        ok = np.isfinite(tt) & np.isfinite(m) & np.isfinite(e) & (e > 0)
        if int(ok.sum()) < 3:
            continue
        t_parts.append(tt[ok])
        y_parts.append(m[ok] - float(np.median(m[ok])))
        dy_parts.append(e[ok])
        g_parts.append(np.full(int(ok.sum()), fc == "zg", dtype=bool))
        r_parts.append(np.full(int(ok.sum()), fc == "zr", dtype=bool))
    if not t_parts:
        return None
    t = np.concatenate(t_parts)
    y = np.concatenate(y_parts)
    dy = np.concatenate(dy_parts)
    is_g = np.concatenate(g_parts)
    is_r = np.concatenate(r_parts)
    order = np.argsort(t)
    return t[order], y[order], dy[order], is_g[order], is_r[order]


def _select_primary_ephem(row: dict[str, Any], bkt: str, cls: str) -> tuple[str, float, float, float, float]:
    """Return ``(ephem_engine, period_d, t0_mjd_utc, amp_or_depth_mag, score_lono)``."""
    sub_p = _to_f(row.get("sub_bls_period_d"))
    sub_t0 = _to_f(row.get("sub_bls_t0_mjd"))
    sub_dep = _to_f(row.get("sub_bls_depth_mag"))
    sub_lono = _to_f(row.get("sub_bls_snr_lono"))

    long_p = _to_f(row.get("long_bls_period_d"))
    long_t0 = _to_f(row.get("long_bls_t0_mjd"))
    long_dep = _to_f(row.get("long_bls_depth_mag"))
    long_lono = _to_f(row.get("long_bls_snr_lono"))

    orb_p = _to_f(row.get("orb_period_d"))
    orb_t0 = _to_f(row.get("harm_t0_min_mjd"))
    orb_amp = _to_f(row.get("orb_amp_mag"))
    orb_lono = _to_f(row.get("orb_lono_log10_fap"))

    puls_s = _to_f(row.get("puls_period_s"))
    puls_amp = _to_f(row.get("puls_amp_mag"))
    puls_lono = _to_f(row.get("puls_lono_log10_fap"))

    if cls == "BLIND_ULTRACOMPACT_SDB_WD":
        if math.isfinite(orb_p) and str(row.get("decision_reason", "")).startswith("ELLIP_2X"):
            return "ORB_ELLIP_2X", orb_p, orb_t0, orb_amp, abs(orb_lono) if math.isfinite(orb_lono) else float("nan")
        if math.isfinite(sub_p):
            return "SUB_BLS_GRAZING", sub_p, sub_t0, sub_dep, sub_lono
    if cls == "BLIND_HW_VIR_SUBDAY_ECLIPSER" and math.isfinite(sub_p):
        return "SUB_BLS", sub_p, sub_t0, sub_dep, sub_lono
    if cls == "BLIND_LONGP_DETACHED_ECLIPSER" and math.isfinite(long_p):
        return _clean_s(row.get("long_bls_engine")) or "LONG_BLS", long_p, long_t0, long_dep, long_lono
    if cls == "BLIND_REFLECTION_SDB_DM_BD" and math.isfinite(orb_p):
        return "ORB_REFL", orb_p, orb_t0, orb_amp, abs(orb_lono) if math.isfinite(orb_lono) else float("nan")
    if cls == "BLIND_SDBV_PMODE_PULSATOR" and math.isfinite(puls_s):
        return "PULS_HF", puls_s / 86400.0, float("nan"), puls_amp, abs(puls_lono) if math.isfinite(puls_lono) else float("nan")
    if bkt == BUCKET_SDBV_PULSATOR_OR_ROT and math.isfinite(orb_p):
        return "ORB_ROT_GMODE", orb_p, orb_t0, orb_amp, abs(orb_lono) if math.isfinite(orb_lono) else float("nan")
    return "", float("nan"), float("nan"), float("nan"), float("nan")


def main() -> None:
    """Run Color #19 Phase 2 with P/k resolution, Trap #18 null testing, honest GW physics & benchmarks."""
    PROC_DIR.mkdir(parents=True, exist_ok=True)
    REP_DIR.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(METRICS_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES).copy()
    n_tot = len(df)
    assert df["source_id"].nunique() == n_tot, "Duplicate source_id in Phase 1 metrics!"

    clean_buckets = {BUCKET_ULTRACOMPACT_SDB_WD, BUCKET_HW_VIR_OR_REFLECTION, BUCKET_SDBV_PULSATOR_OR_ROT}
    records = df.to_dict(orient="records")

    sub_div_ks: list[int] = [1] * n_tot
    long_perm_faps: list[float] = [float("nan")] * n_tot
    long_perm_hits_l: list[int] = [-1] * n_tot
    n_sub_pk_resolved = 0

    # Pass 1: initial blind classification to identify sub-day BLS & sparse long-P candidates.
    for idx, rec in enumerate(records):
        bkt0, cls0, rsn0 = classify_hotsd_cand(rec)
        rec["decision_reason"] = rsn0
        if cls0 in ("BLIND_HW_VIR_SUBDAY_ECLIPSER", "BLIND_ULTRACOMPACT_SDB_WD"):
            eng0, _, _, _, _ = _select_primary_ephem(rec, bkt0, cls0)
            if eng0 in ("SUB_BLS", "SUB_BLS_GRAZING"):
                p0 = _to_f(rec.get("sub_bls_period_d"))
                t0 = _to_f(rec.get("sub_bls_t0_mjd"))
                dur0 = _to_f(rec.get("sub_bls_dur_min")) / 1440.0
                if math.isfinite(p0) and math.isfinite(t0) and math.isfinite(dur0) and p0 > 0.0:
                    prep = _load_ztf_aligned(str(rec["source_id"]))
                    if prep is not None:
                        t, y, dy, is_g, is_r = prep
                        y_clip = np.clip(y, -0.5, 4.0)
                        sigma_hom = max(float(np.median(dy)), 0.015)
                        pk, t0k, durk, depk, nink, nigk, nirk, nngk, nflk, slk, div_k = resolve_bls_submultiple_period(
                            t, y_clip, is_g, is_r, sigma_hom, p0, t0, dur0, max_k=16
                        )
                        if div_k > 1:
                            n_sub_pk_resolved += 1
                            sub_div_ks[idx] = int(div_k)
                            rec["sub_bls_divisor_k"] = int(div_k)
                            rec["sub_bls_period_d"] = float(pk)
                            rec["sub_bls_t0_mjd"] = float(t0k)
                            rec["sub_bls_dur_min"] = float(durk * 1440.0)
                            rec["sub_bls_depth_mag"] = float(depk)
                            rec["sub_bls_n_in"] = int(nink)
                            rec["sub_bls_n_in_g"] = int(nigk)
                            rec["sub_bls_n_in_r"] = int(nirk)
                            rec["sub_bls_n_nights"] = int(nngk)
                            rec["sub_bls_n_flat_core"] = int(nflk)
                            rec["sub_bls_snr_lono"] = float(slk)
        elif cls0 == "BLIND_LONGP_DETACHED_ECLIPSER":
            ng_obs = int(_to_f(rec.get("long_bls_n_nights"))) if math.isfinite(_to_f(rec.get("long_bls_n_nights"))) else 0
            if ng_obs <= 4:
                prep = _load_ztf_aligned(str(rec["source_id"]))
                if prep is not None:
                    t, y, dy, _is_g, _is_r = prep
                    sigma_hom = max(float(np.median(dy)), 0.015)
                    dur_d = max(_to_f(rec.get("long_bls_dur_min")) / 1440.0, 0.004)
                    fap, hits = compute_longp_permutation_fap(
                        t, y, dy, sigma_hom, dur_d, ng_obs,
                        n_trials=200, seed=42, p_min=1.025, p_max=30.0,
                    )
                    long_perm_faps[idx] = float(fap)
                    long_perm_hits_l[idx] = int(hits)
                    rec["long_bls_perm_fap"] = float(fap)

    # Pass 2: final classification + ephemerides + honest GW bounds (NaN for CVs & Bucket 3).
    bkts: list[str] = []
    clss: list[str] = []
    reasons: list[str] = []
    ephem_engs: list[str] = []
    prim_ps: list[float] = []
    prim_t0_mjd: list[float] = []
    prim_t0_bjd: list[float] = []
    prim_amps: list[float] = []
    prim_scores: list[float] = []
    a_rsuns: list[float] = []
    k1_preds: list[float] = []
    tau_gws: list[float] = []
    lisa_fgs: list[float] = []
    merges_h: list[bool] = []
    sub_p_out: list[float] = []
    sub_t0_out: list[float] = []
    sub_dur_out: list[float] = []
    sub_dep_out: list[float] = []
    sub_nin_out: list[Any] = []
    sub_nig_out: list[Any] = []
    sub_nir_out: list[Any] = []
    sub_nng_out: list[Any] = []
    sub_nfl_out: list[Any] = []
    sub_sl_out: list[float] = []
    n_cv_tau_suppressed = 0

    for idx, rec in enumerate(records):
        bkt, cls, rsn = classify_hotsd_cand(rec)
        rec["decision_reason"] = rsn
        bkts.append(bkt)
        clss.append(cls)
        reasons.append(rsn)

        sub_p_out.append(_to_f(rec.get("sub_bls_period_d")))
        sub_t0_out.append(_to_f(rec.get("sub_bls_t0_mjd")))
        sub_dur_out.append(_to_f(rec.get("sub_bls_dur_min")))
        sub_dep_out.append(_to_f(rec.get("sub_bls_depth_mag")))
        sub_nin_out.append(rec.get("sub_bls_n_in"))
        sub_nig_out.append(rec.get("sub_bls_n_in_g"))
        sub_nir_out.append(rec.get("sub_bls_n_in_r"))
        sub_nng_out.append(rec.get("sub_bls_n_nights"))
        sub_nfl_out.append(rec.get("sub_bls_n_flat_core"))
        sub_sl_out.append(_to_f(rec.get("sub_bls_snr_lono")))

        if bkt in clean_buckets:
            eng, p_d, t0_m, amp_v, sc_v = _select_primary_ephem(rec, bkt, cls)
            ra_v = _to_f(rec.get("ra"))
            dec_v = _to_f(rec.get("dec"))
            t0_b = (
                mjd_to_bjd_tdb(t0_m, ra_v, dec_v)
                if (math.isfinite(t0_m) and math.isfinite(ra_v) and math.isfinite(dec_v))
                else float("nan")
            )
            vt_s = _clean_s(rec.get("vsx_type"))
            is_known_cv = bool(rec.get("vsx_provenance") == "VSX_INDEPENDENT" and CV_TYPE_RE.search(vt_s))
            allow_gw = bkt in (BUCKET_ULTRACOMPACT_SDB_WD, BUCKET_HW_VIR_OR_REFLECTION) and math.isfinite(p_d) and (0.0 < p_d <= 1.0)
            if allow_gw and is_known_cv:
                n_cv_tau_suppressed += 1
                allow_gw = False
            phys = (
                compute_sdb_wd_physics(p_d, m1_msun=0.47, m2_msun=0.55, incl_deg=60.0)
                if allow_gw
                else {
                    "a_rsun": float("nan"),
                    "k1_pred_kms": float("nan"),
                    "tau_gw_myr": float("nan"),
                    "lisa_fgw_mhz": float("nan"),
                    "merges_within_hubble": False,
                }
            )
        else:
            eng, p_d, t0_m, t0_b, amp_v, sc_v = "", float("nan"), float("nan"), float("nan"), float("nan"), float("nan")
            phys = {
                "a_rsun": float("nan"),
                "k1_pred_kms": float("nan"),
                "tau_gw_myr": float("nan"),
                "lisa_fgw_mhz": float("nan"),
                "merges_within_hubble": False,
            }

        ephem_engs.append(eng)
        prim_ps.append(p_d)
        prim_t0_mjd.append(t0_m)
        prim_t0_bjd.append(t0_b)
        prim_amps.append(amp_v)
        prim_scores.append(sc_v)
        a_rsuns.append(phys["a_rsun"])
        k1_preds.append(phys["k1_pred_kms"])
        tau_gws.append(phys["tau_gw_myr"])
        lisa_fgs.append(phys["lisa_fgw_mhz"])
        merges_h.append(bool(phys["merges_within_hubble"]))

    # Update resolved sub_bls_* columns and append new columns without fragmentation.
    df["sub_bls_period_d"] = sub_p_out
    df["sub_bls_t0_mjd"] = sub_t0_out
    df["sub_bls_dur_min"] = sub_dur_out
    df["sub_bls_depth_mag"] = sub_dep_out
    df["sub_bls_n_in"] = sub_nin_out
    df["sub_bls_n_in_g"] = sub_nig_out
    df["sub_bls_n_in_r"] = sub_nir_out
    df["sub_bls_n_nights"] = sub_nng_out
    df["sub_bls_n_flat_core"] = sub_nfl_out
    df["sub_bls_snr_lono"] = sub_sl_out

    new_cols = pd.DataFrame(
        {
            "sub_bls_divisor_k": sub_div_ks,
            "long_bls_perm_fap": long_perm_faps,
            "long_bls_perm_hits_200": long_perm_hits_l,
            "final_bucket": bkts,
            "blind_class": clss,
            "decision_reason": reasons,
            "primary_engine": ephem_engs,
            "primary_period_d": prim_ps,
            "primary_t0_mjd_utc": prim_t0_mjd,
            "primary_t0_bjd_tdb": prim_t0_bjd,
            "primary_amp_or_depth_mag": prim_amps,
            "primary_score": prim_scores,
            "a_rsun_assumed": a_rsuns,
            "k1_pred_kms_assumed": k1_preds,
            "tau_gw_sdbwd_hyp_myr": tau_gws,
            "tau_gw_myr": tau_gws,
            "lisa_fgw_mhz": lisa_fgs,
            "merges_within_hubble": merges_h,
        },
        index=df.index,
    )
    df = pd.concat([df, new_cols], axis=1)
    df.to_csv(MASTER_CSV, index=False)

    df_clean = df[df["final_bucket"].isin(clean_buckets)].sort_values(
        ["final_bucket", "primary_period_d"], ascending=[True, True]
    ).reset_index(drop=True)
    df_clean.to_csv(CLEAN_CSV, index=False)

    lisa_mask = (df_clean["final_bucket"] == BUCKET_ULTRACOMPACT_SDB_WD) | (
        df_clean["merges_within_hubble"].astype(bool)
        & df_clean["final_bucket"].isin([BUCKET_ULTRACOMPACT_SDB_WD, BUCKET_HW_VIR_OR_REFLECTION])
    )
    df_lisa = df_clean[lisa_mask].sort_values("tau_gw_sdbwd_hyp_myr", ascending=True, na_position="last").reset_index(drop=True)
    df_lisa.to_csv(LISA_CSV, index=False)

    rv_cols = [
        "source_id", "ra", "dec", "phot_g_mean_mag", "mg_abs", "bp_rp", "ebpminrp_gspphot",
        "bprp0", "bprp0_source", "dist_pc", "glat_deg", "final_bucket", "blind_class",
        "primary_engine", "primary_period_d", "primary_t0_mjd_utc", "primary_t0_bjd_tdb",
        "primary_amp_or_depth_mag", "primary_score", "sub_bls_divisor_k", "long_bls_perm_fap",
        "k1_pred_kms_assumed", "tau_gw_sdbwd_hyp_myr", "tau_gw_myr", "lisa_fgw_mhz",
        "merges_within_hubble", "n_ztf_tot", "halo_class", "nearest_nbr_arcsec",
        "vsx_name", "vsx_type", "vsx_period_d", "vsx_provenance",
    ]
    rv_cols_ok = [c for c in rv_cols if c in df_clean.columns]
    df_clean[rv_cols_ok].to_csv(RV_CSV, index=False)

    bucket_counts = {b: int((df["final_bucket"] == b).sum()) for b in ALL_BUCKETS}
    assert sum(bucket_counts.values()) == n_tot
    class_counts = {str(k): int(v) for k, v in df["blind_class"].value_counts().items()}

    prov_clean = df_clean["vsx_provenance"].astype(str)
    n_clean_total = int(len(df_clean))
    n_clean_not_in_vsx = int((prov_clean == "NOT_IN_VSX").sum())
    n_clean_gaia_auto = int((prov_clean == "VSX_GAIA_AUTO").sum())
    n_clean_indep = int((prov_clean == "VSX_INDEPENDENT").sum())
    n_clean_absent_indep = n_clean_not_in_vsx + n_clean_gaia_auto

    bench_pool = df[
        (df["halo_class"].astype(str) == "CLEAN")
        & (pd.to_numeric(df["n_ztf_tot"], errors="coerce").fillna(0) >= 40)
        & (df["vsx_provenance"].astype(str) == "VSX_INDEPENDENT")
    ].copy()
    vt_up = bench_pool["vsx_type"].astype(str).str.upper()

    m_ecl = vt_up.str.contains(ECL_TYPE_RE, regex=True, na=False)
    n_vsx_ecl = int(m_ecl.sum())
    n_vsx_ecl_rec_b12 = int(bench_pool.loc[m_ecl, "final_bucket"].isin([BUCKET_ULTRACOMPACT_SDB_WD, BUCKET_HW_VIR_OR_REFLECTION]).sum())
    n_vsx_ecl_rec_any = int(bench_pool.loc[m_ecl, "final_bucket"].isin(clean_buckets).sum())

    m_cv = vt_up.str.contains(CV_BENCH_RE, regex=True, na=False)
    n_vsx_cv = int(m_cv.sum())
    n_vsx_cv_flagged = int((bench_pool.loc[m_cv, "blind_class"] == "BLIND_FP_CV_OUTBURST_CONTAMINANT").sum())
    n_vsx_cv_non_b1 = int((bench_pool.loc[m_cv, "final_bucket"] != BUCKET_ULTRACOMPACT_SDB_WD).sum())

    # VSX period accuracy audit for B1+B2.
    b12_vsx = df_clean[
        df_clean["final_bucket"].isin([BUCKET_ULTRACOMPACT_SDB_WD, BUCKET_HW_VIR_OR_REFLECTION])
        & (df_clean["vsx_provenance"].astype(str) == "VSX_INDEPENDENT")
    ]
    n_pcmp = n_pexact = n_phalf = n_p2x = 0
    for _, r in b12_vsx.iterrows():
        vp, mp = _to_f(r["vsx_period_d"]), _to_f(r["primary_period_d"])
        if not (math.isfinite(vp) and vp > 0 and math.isfinite(mp) and mp > 0):
            continue
        n_pcmp += 1
        rat = mp / vp
        if abs(rat - 1.0) <= 0.02:
            n_pexact += 1
        elif abs(rat - 0.5) <= 0.02:
            n_phalf += 1
        elif abs(rat - 2.0) <= 0.04:
            n_p2x += 1

    # Trap #18 permutation FAP stats on sparse tested long-P candidates.
    tested_faps = [v for v in long_perm_faps if math.isfinite(v)]
    trap18_rejected = int((df["blind_class"] == "BLIND_FP_CHANCE_DIP_ALIGNMENT").sum())
    trap18_median = round(float(np.median(tested_faps)), 3) if tested_faps else None

    # GW hypothetical count breakdown (Buckets 1 & 2, non-CV).
    gw_sub = df_clean[df_clean["merges_within_hubble"].astype(bool)]
    gw_b1 = int((gw_sub["final_bucket"] == BUCKET_ULTRACOMPACT_SDB_WD).sum())
    gw_b2_sub = int((gw_sub["blind_class"] == "BLIND_HW_VIR_SUBDAY_ECLIPSER").sum())
    gw_b2_refl = int((gw_sub["blind_class"] == "BLIND_REFLECTION_SDB_DM_BD").sum())

    b1_df = df_clean[df_clean["final_bucket"] == BUCKET_ULTRACOMPACT_SDB_WD].sort_values("primary_period_d")
    top_b1 = [
        {
            "source_id": str(r["source_id"]),
            "period_min": round(float(r["primary_period_d"]) * 1440.0, 2) if math.isfinite(_to_f(r["primary_period_d"])) else None,
            "tau_gw_sdbwd_hyp_myr": round(float(r["tau_gw_sdbwd_hyp_myr"]), 2) if math.isfinite(_to_f(r["tau_gw_sdbwd_hyp_myr"])) else None,
            "tau_gw_myr": round(float(r["tau_gw_myr"]), 2) if math.isfinite(_to_f(r["tau_gw_myr"])) else None,
            "gmag": round(float(r["phot_g_mean_mag"]), 2) if math.isfinite(_to_f(r["phot_g_mean_mag"])) else None,
            "bprp0": round(float(r["bprp0"]), 3) if math.isfinite(_to_f(r["bprp0"])) else None,
            "bprp0_source": _clean_s(r["bprp0_source"]),
            "amp_mag": round(float(r["primary_amp_or_depth_mag"]), 3) if math.isfinite(_to_f(r["primary_amp_or_depth_mag"])) else None,
            "lono_score": round(float(r["primary_score"]), 1) if math.isfinite(_to_f(r["primary_score"])) else None,
            "vsx_provenance": _clean_s(r["vsx_provenance"]),
            "vsx_name": _clean_s(r["vsx_name"]),
            "vsx_type": _clean_s(r["vsx_type"]),
        }
        for _, r in b1_df.iterrows()
    ]

    p1 = json.loads(PHASE1_JSON.read_text(encoding="utf-8")) if PHASE1_JSON.exists() else {}
    summary = {
        "n_total": int(n_tot),
        "n_raw_hotsd_allsky": 61585,
        "n_ztf_visible_before_dedup": 31106,
        "n_excluded_c016_overlap": 4151,
        "n_ztf_ge40_epochs": int((pd.to_numeric(df["n_ztf_tot"], errors="coerce").fillna(0) >= 40).sum()),
        "n_halo_contaminated": int((df["halo_class"].astype(str) != "CLEAN").sum()),
        "n_physical_wide_companions": int(p1.get("n_physical_wide_companions", 4680)),
        "n_bprp0_gspphot": int((df["bprp0_source"].astype(str) == "GAIA_GSPPHOT").sum()),
        "bucket_counts": bucket_counts,
        "class_counts": class_counts,
        "n_clean_discoveries": n_clean_total,
        "n_clean_not_in_vsx": n_clean_not_in_vsx,
        "n_clean_gaia_auto": n_clean_gaia_auto,
        "n_clean_vsx_independent": n_clean_indep,
        "n_clean_absent_from_indep_vsx": n_clean_absent_indep,
        "n_sub_bls_submultiples_resolved": int(n_sub_pk_resolved),
        "n_trap18_sparse_tested": int(len(tested_faps)),
        "n_trap18_chance_dip_rejected": trap18_rejected,
        "trap18_median_perm_fap": trap18_median,
        "n_cv_tau_gw_suppressed": int(n_cv_tau_suppressed),
        "n_lisa_gw_lt_hubble": int(len(gw_sub)),
        "lisa_gw_breakdown": {
            "bucket1_ultracompact_non_cv": gw_b1,
            "bucket2_hw_vir_subday_non_cv": gw_b2_sub,
            "bucket2_reflection_non_cv": gw_b2_refl,
        },
        "n_lisa_table_rows": int(len(df_lisa)),
        "n_trap17_rejected": int((df["blind_class"] == "BLIND_FP_INVERTED_BOX_OR_DITHER_DROPOUT").sum()),
        "n_trap14_15_lunar_rejected": int((df["blind_class"] == "BLIND_FP_LUNAR_BEAT_FOREST").sum()),
        "n_oob_beat_rejected": int((df["blind_class"] == "BLIND_FP_DIURNAL_BEAT_ALIAS").sum()),
        "n_flat_core_rejected": int((df["blind_class"] == "BLIND_FP_FLAT_CORE").sum()),
        "n_cv_outburst_rejected": int((df["blind_class"] == "BLIND_FP_CV_OUTBURST_CONTAMINANT").sum()),
        "vsx_benchmark": {
            "pool_size": int(len(bench_pool)),
            "vsx_eclipsers_total": n_vsx_ecl,
            "vsx_eclipsers_recovered_b12": n_vsx_ecl_rec_b12,
            "vsx_eclipsers_recovered_b12_pct": round(100.0 * n_vsx_ecl_rec_b12 / max(n_vsx_ecl, 1), 1) if n_vsx_ecl else None,
            "vsx_eclipsers_recovered_any_clean": n_vsx_ecl_rec_any,
            "vsx_cvs_total": n_vsx_cv,
            "vsx_cvs_flagged_outburster": n_vsx_cv_flagged,
            "vsx_cvs_kept_out_of_b1": n_vsx_cv_non_b1,
            "vsx_period_compared": n_pcmp,
            "vsx_period_exact_1x": n_pexact,
            "vsx_period_half_0p5x": n_phalf,
            "vsx_period_double_2x": n_p2x,
        },
        "top_ultracompact_b1": top_b1,
    }
    SUMMARY_JSON.write_text(json.dumps(sanitize_json(summary), indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print("Color #19 Phase 2 COMPLETE:")
    print(f"  Buckets: {bucket_counts}")
    print(f"  Clean discoveries: {n_clean_total:,} ({n_clean_absent_indep:,} absent from indep. VSX)")
    print(f"  P/k resolved: {n_sub_pk_resolved} | Trap #18 sparse tested: {len(tested_faps)}, rejected: {trap18_rejected} (median FAP={trap18_median})")
    print(f"  Honest hyp. sdB+WD GW < 13.8 Gyr (B1+B2 non-CV): {len(gw_sub)} (B1={gw_b1}, B2_sub={gw_b2_sub}, B2_refl={gw_b2_refl}; {n_cv_tau_suppressed} CVs suppressed)")
    print(f"  VSX benchmark: eclipsers B1+B2 = {n_vsx_ecl_rec_b12}/{n_vsx_ecl} ({summary['vsx_benchmark']['vsx_eclipsers_recovered_b12_pct']}%), CVs out of B1 = {n_vsx_cv_non_b1}/{n_vsx_cv}")
    print(f"  VSX periods (B1+B2): exact={n_pexact}/{n_pcmp}, 0.5x={n_phalf}, 2x={n_p2x}")


if __name__ == "__main__":
    main()
