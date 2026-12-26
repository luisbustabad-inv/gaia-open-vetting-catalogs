"""Phase 2 (Color #19): Refine periods, Trap #18 null test, blind benchmark & clean catalog hygiene.

Evaluates:
1. Parallel ZTF refinement across all CLEAN, n_ztf >= 40 triggered rows:
   - Undoes Phase 1 blind ``roche_2x`` doubling (``ES Cet`` 10.34 m, ``MGAB-V248`` 27.95 m exact 1x).
   - Resolves orbital ``+/- 1, 2, 3 c/d`` solar/sidereal diurnal beats (``CzeV1431`` etc.).
   - Tests genuine ``2P <= 3.0 d`` two-harmonic odd/even asymmetry (zero blind doubling).
   - Resolves ``P / k`` (``k = 16..2``) harmonic submultiples on BOTH ``SUB_BLS`` and ``LONG_BLS``,
     plus ``2x`` odd/even depth asymmetry check on ``SUB_BLS`` and diurnal-alias tie-breaking.
   - Runs Trap #18 exact zero-flat-core geometric permutation null test (200 trials, ``need_ng =
     min(max(3, ng_obs), k_dip)``) on ALL ``BLIND_LONGP_DETACHED_ECLIPSER`` candidates (incl. ``ng >= 5``!).
   - Blanks unvalidated/band-edge ``puls_period_s`` outside ``[120, 1650] s``.
   - Syncs refined metrics back into ``c019_phase1_full_metrics.csv`` so Phase 1 & Phase 2 match 100%.
2. Two-layer classification:
   - Layer 1 (``blind_bucket``, ``blind_class``): 100% blind to AAVSO VSX — used for the VSX benchmark.
   - Layer 2 (``final_bucket``, ``final_class``): post-benchmark VSX catalog hygiene routing known
     independent VSX CVs/AM CVns and non-binary classical variables to Bucket 4 so clean discovery &
     RV target tables contain 0 known CVs and 0 known classical non-binary variables.
3. Strict GW physics restriction:
   - ``tau_gw_sdbwd_hyp_myr``, ``tau_gw_myr``, ``lisa_fgw_mhz``, ``merges_within_hubble`` computed
     EXCLUSIVELY for ``final_bucket == BUCKET_ULTRACOMPACT_SDB_WD`` (NaN / False for all other buckets).
   - Writes ``c019_ultracompact_gw_candidates.csv`` (Bucket 1 ONLY; removes stale ``c019_lisa_gw_candidates.csv``).
4. Exact Palomar mid-exposure ``BJD_TDB`` primary-minimum ephemerides & verified funnel from ``phase1_summary.json``.

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import os

for _env_k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_env_k, "1")

import json
import math
import re
import sys
import time
from concurrent.futures import ProcessPoolExecutor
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
    SIDEREAL_FREQ_INV_DAY,
    _eval_bls_candidate,
    _is_diurnal_integer_alias,
    _is_true,
    _lono_ls_log10_fap,
    classify_hotsd_cand,
    compute_longp_permutation_fap,
    compute_sdb_wd_physics,
    fit_two_harmonic_orbit,
    hmjd_utc_to_bjd_tdb,
    is_core_diurnal_or_lunar_alias,
    mjd_to_bjd_tdb,
    resolve_bls_submultiple_period,
    resolve_orbital_diurnal_alias,
    sanitize_json,
    test_double_bls_odd_even_asymmetry,
    test_double_period_ellipsoidal_or_eb,
)

C19_ROOT = Path(__file__).resolve().parents[1]
RAW_ZTF_DIR = C19_ROOT / "data" / "raw" / "ztf"
PROC_DIR = C19_ROOT / "data" / "processed"
REP_DIR = C19_ROOT / "reports"

METRICS_CSV = PROC_DIR / "c019_phase1_full_metrics.csv"
PHASE1_JSON = PROC_DIR / "phase1_summary.json"
MASTER_CSV = PROC_DIR / "color19_hotsd_cand_master.csv"
CLEAN_CSV = PROC_DIR / "c019_clean_discoveries_master.csv"
OLD_LISA_CSV = PROC_DIR / "c019_lisa_gw_candidates.csv"
GW_CSV = PROC_DIR / "c019_ultracompact_gw_candidates.csv"
RV_CSV = PROC_DIR / "c019_rv_telescope_targets.csv"
LEDGER_CSV = REP_DIR / "c019_all_26955_decisions_ledger.csv"
SUMMARY_JSON = REP_DIR / "c019_phase2_summary.json"

CV_TYPE_RE = re.compile(
    r"(?:^|[/:+|,\s])(?:UG|UGSU|UGSS|UGZ|UGWZ|CV|NL|AM|DQ|DN|ZAND|GWLIB|N|NA|NB|NC|NR)(?:$|[/:+|,\s])",
    re.IGNORECASE,
)
IBWD_FIRM_RE = re.compile(r"(?:^|[/:+|,\s])IBWD(?!:)(?:$|[/:+|,\s])", re.IGNORECASE)
IBWD_UNCERT_RE = re.compile(r"(?:^|[/:+|,\s])IBWD:(?:$|[/:+|,\s])", re.IGNORECASE)
BINARY_TAG_RE = re.compile(r"(?:^|[/:+|,\s])(?:EA|EB|EW|E|HW|ELL|R)(?:$|[/:+|,\s])", re.IGNORECASE)
CLASSICAL_NONBIN_RE = re.compile(
    r"(?:^|[/:+|,\s])(?:RR|RRAB|RRC|RRD|DSCT|HADS|SXPHE|GDOR|CWB|CWA|DCEP|CEP|DCEPS|BCEP|BCEPS|SPB|BY|RS|ROT|ACV|SR|SRA|SRB|SRC|SRD|M|LPV|YSO|TTS|INS|INA|INB)(?:$|[/:+|,\s])",
    re.IGNORECASE,
)
ECL_TYPE_RE = r"(?:^|[/:+|,\s])(?:EA|EB|EW|E|HW)(?:$|[/:+|,\s])"
CV_BENCH_RE = r"(?:^|[/:+|,\s])(?:UG|UGSU|UGSS|UGZ|UGWZ|CV|NL|AM|DQ|DN|ZAND|GWLIB|N|NA|NB|NC|NR)(?:$|[/:+|,\s])"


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


def _refine_one_row(args: tuple[int, dict[str, Any]]) -> tuple[int, dict[str, Any]]:
    """Worker: run alias/2x/P-k/odd-even refinement on one cached ZTF curve."""
    idx, rec = args
    sid = str(rec["source_id"])
    upd: dict[str, Any] = {}
    prep = _load_ztf_aligned(sid)
    if prep is None:
        return idx, upd
    t, y, dy, is_g, is_r = prep
    y_clip = np.clip(y, -0.5, 4.0)
    sigma_hom = max(float(np.median(dy)), 0.012)
    dy_hom = np.full_like(y, sigma_hom)

    # 1. Orbital repair: undo blind roche_2x + resolve +/-1..3 c/d diurnal beats + genuine 2P test.
    orb_raw_p = _to_f(rec.get("orb_raw_ls_period_d"))
    orb_fap = _to_f(rec.get("orb_log10_fap"))
    orb_lono = _to_f(rec.get("orb_lono_log10_fap"))
    orb_dual = _is_true(rec.get("orb_dual_agree"))
    is_2x_old = _is_true(rec.get("is_ellipsoidal_2x"))
    raw_puls_s = _to_f(rec.get("raw_puls_period_s"))
    raw_puls_fap = _to_f(rec.get("puls_log10_fap"))
    raw_puls_lono = _to_f(rec.get("puls_lono_log10_fap"))
    raw_puls_dsnr = _to_f(rec.get("puls_dual_snr_min"))

    p_seed = orb_raw_p
    if (not math.isfinite(p_seed) or p_seed <= 0.0) and math.isfinite(raw_puls_s) and 600.0 <= raw_puls_s <= 1800.0:
        if math.isfinite(raw_puls_fap) and raw_puls_fap <= -6.0 and math.isfinite(raw_puls_lono) and raw_puls_lono <= -10.0 and raw_puls_dsnr >= 3.0:
            p_seed = raw_puls_s / 86400.0

    need_orb = math.isfinite(p_seed) and p_seed > 0.0 and (
        (math.isfinite(orb_fap) and orb_fap <= -6.0 and math.isfinite(orb_lono) and orb_lono <= -6.0 and orb_dual)
        or is_2x_old
    )
    if need_orb:
        p_res = p_seed
        po_res = _to_f(rec.get("orb_power"))
        amp_res = _to_f(rec.get("orb_amp_mag"))
        alias_resolved = False
        if p_seed >= 1.0 / 48.0:
            p_try, pw_try, a_try = resolve_orbital_diurnal_alias(t, y, dy_hom, p_seed, max_k_beat=3)
            if math.isfinite(p_try) and p_try > 0.0:
                if abs(p_try - p_seed) / max(p_seed, 1e-9) > 0.005:
                    f_lo, f_hi = (1.02, 48.00) if (1.0 / p_try >= 1.02) else (1.0 / 15.0, 1.0 / 1.025)
                    new_lono = _lono_ls_log10_fap(t, y, sigma_hom, 1.0 / p_try, f_lo, f_hi)
                    p_res, po_res, amp_res = p_try, pw_try, a_try
                    upd["orb_lono_log10_fap"] = float(new_lono)
                alias_resolved = not bool(is_core_diurnal_or_lunar_alias(1.0 / p_res))

        min_a2_r = 1.25 if p_res <= 0.068 else 0.70
        is_2x_new, p_orb_new, h_new = test_double_period_ellipsoidal_or_eb(
            t, y, dy_hom, p_res, min_a2_over_a1=min_a2_r, max_p_ls_d=3.0
        )
        upd.update({
            "orb_raw_ls_period_d": float(p_res),
            "orb_period_d": float(p_orb_new),
            "orb_power": float(po_res),
            "orb_amp_mag": float(amp_res),
            "orb_alias_resolved": bool(alias_resolved),
            "is_ellipsoidal_2x": bool(is_2x_new),
            "harm_amp1": float(h_new[0]),
            "harm_amp2": float(h_new[1]),
            "harm_snr_a1": float(h_new[2]),
            "harm_snr_a2": float(h_new[3]),
            "harm_r2": float(h_new[4]),
            "harm_t0_min_mjd": float(h_new[5]),
        })

    # 2. Sub-day BLS P/k + 2x odd/even depth check + diurnal-alias tie-breaker (never snap 2*orb_raw -> orb_raw!).
    sub_p = _to_f(rec.get("sub_bls_period_d"))
    sub_t0 = _to_f(rec.get("sub_bls_t0_mjd"))
    sub_dur = _to_f(rec.get("sub_bls_dur_min")) / 1440.0
    sub_fl = int(_to_f(rec.get("sub_bls_n_flat_core"))) if math.isfinite(_to_f(rec.get("sub_bls_n_flat_core"))) else 99
    sub_sl = _to_f(rec.get("sub_bls_snr_lono"))
    sub_nin = int(_to_f(rec.get("sub_bls_n_in"))) if math.isfinite(_to_f(rec.get("sub_bls_n_in"))) else 0
    if sub_fl == 0 and sub_nin >= 3 and math.isfinite(sub_sl) and sub_sl >= 11.0 and math.isfinite(sub_p) and sub_p > 0.0 and math.isfinite(sub_t0) and math.isfinite(sub_dur):
        pk, t0k, durk, depk, nink, nigk, nirk, nngk, nflk, slk, div_k = resolve_bls_submultiple_period(
            t, y_clip, is_g, is_r, max(sigma_hom, 0.015), sub_p, sub_t0, sub_dur, max_k=16
        )
        cur = (pk, t0k, durk, depk, nink, nigk, nirk, nngk, nflk, slk)
        dbl_2x = False
        alias_tie = False
        if div_k == 1:
            dbl_2x, cur2 = test_double_bls_odd_even_asymmetry(
                t, y_clip, is_g, is_r, max(sigma_hom, 0.015), cur[0], cur[1], cur[2]
            )
            if dbl_2x:
                cur = cur2

        eff_orb_p = upd.get("orb_period_d", _to_f(rec.get("orb_period_d")))
        eff_orb_raw = upd.get("orb_raw_ls_period_d", _to_f(rec.get("orb_raw_ls_period_d")))
        eff_orb_lono = upd.get("orb_lono_log10_fap", _to_f(rec.get("orb_lono_log10_fap")))
        eff_hr2 = upd.get("harm_r2", _to_f(rec.get("harm_r2")))
        if (
            div_k == 1 and (not dbl_2x)
            and math.isfinite(eff_orb_p) and 0.04 <= eff_orb_p <= 1.025
            and math.isfinite(eff_orb_lono) and eff_orb_lono <= -30.0
            and math.isfinite(eff_hr2) and eff_hr2 >= 0.45
            and abs(cur[0] - eff_orb_p) / max(eff_orb_p, 1e-6) > 0.03
        ):
            # Explicitly guard against snapping a valid 2*orb_raw_p down to orb_raw_p!
            not_double_raw = (not math.isfinite(eff_orb_raw)) or (abs(cur[0] / max(eff_orb_raw, 1e-6) - 2.0) > 0.05)
            df_beat = abs(1.0 / cur[0] - 1.0 / eff_orb_p)
            is_diurnal_beat = any(
                abs(df_beat - k * b) <= 0.025 for k in (1, 2, 3) for b in (1.0, SIDEREAL_FREQ_INV_DAY)
            )
            if not_double_raw and is_diurnal_beat:
                t0_o = upd.get("harm_t0_min_mjd", _to_f(rec.get("harm_t0_min_mjd")))
                if math.isfinite(t0_o):
                    dur_o = min(max(cur[2], 0.004), 0.16 * eff_orb_p)
                    dep_o, nin_o, nig_o, nir_o, nng_o, nfl_o, sl_o = _eval_bls_candidate(
                        t, y_clip, is_g, is_r, max(sigma_hom, 0.015), eff_orb_p, t0_o, dur_o, flat_floor_abs=0.08
                    )
                    if nfl_o == 0 and nng_o >= 3 and sl_o >= 0.85 * cur[9]:
                        cur = (float(eff_orb_p), float(t0_o), float(dur_o), float(dep_o), int(nin_o), int(nig_o), int(nir_o), int(nng_o), int(nfl_o), float(sl_o))
                        alias_tie = True

        if div_k > 1 or dbl_2x or alias_tie:
            upd.update({
                "sub_bls_divisor_k": int(div_k),
                "sub_bls_doubled_2x": bool(dbl_2x),
                "sub_bls_alias_resolved": bool(alias_tie),
                "sub_bls_period_d": float(cur[0]),
                "sub_bls_t0_mjd": float(cur[1]),
                "sub_bls_dur_min": float(cur[2] * 1440.0),
                "sub_bls_depth_mag": float(cur[3]),
                "sub_bls_n_in": int(cur[4]),
                "sub_bls_n_in_g": int(cur[5]),
                "sub_bls_n_in_r": int(cur[6]),
                "sub_bls_n_nights": int(cur[7]),
                "sub_bls_n_flat_core": int(cur[8]),
                "sub_bls_snr_lono": float(cur[9]),
            })

    # 3. Long-period BLS P/k resolution (e.g., VSSP J220820 2.239 -> 1.120 d!).
    long_p = _to_f(rec.get("long_bls_period_d"))
    long_t0 = _to_f(rec.get("long_bls_t0_mjd"))
    long_dur = _to_f(rec.get("long_bls_dur_min")) / 1440.0
    long_fl = int(_to_f(rec.get("long_bls_n_flat_core"))) if math.isfinite(_to_f(rec.get("long_bls_n_flat_core"))) else 99
    long_ng = int(_to_f(rec.get("long_bls_n_nights"))) if math.isfinite(_to_f(rec.get("long_bls_n_nights"))) else 0
    long_sl = _to_f(rec.get("long_bls_snr_lono"))
    if long_fl == 0 and long_ng >= 3 and math.isfinite(long_sl) and long_sl >= 12.5 and math.isfinite(long_p) and long_p >= 1.025 and math.isfinite(long_t0) and math.isfinite(long_dur):
        pk_l, t0k_l, durk_l, depk_l, nink_l, nigk_l, nirk_l, nngk_l, nflk_l, slk_l, div_kl = resolve_bls_submultiple_period(
            t, y_clip, is_g, is_r, max(sigma_hom, 0.015), long_p, long_t0, long_dur, max_k=16
        )
        if div_kl > 1:
            upd["long_bls_divisor_k"] = int(div_kl)
            if pk_l <= 1.025:
                cur_sl = upd.get("sub_bls_snr_lono", _to_f(rec.get("sub_bls_snr_lono")))
                if (not math.isfinite(cur_sl)) or slk_l > cur_sl:
                    upd.update({
                        "sub_bls_divisor_k": int(div_kl),
                        "sub_bls_period_d": float(pk_l),
                        "sub_bls_t0_mjd": float(t0k_l),
                        "sub_bls_dur_min": float(durk_l * 1440.0),
                        "sub_bls_depth_mag": float(depk_l),
                        "sub_bls_n_in": int(nink_l),
                        "sub_bls_n_in_g": int(nigk_l),
                        "sub_bls_n_in_r": int(nirk_l),
                        "sub_bls_n_nights": int(nngk_l),
                        "sub_bls_n_flat_core": int(nflk_l),
                        "sub_bls_snr_lono": float(slk_l),
                        "subday_beats_longp": True,
                    })
            else:
                upd.update({
                    "long_bls_period_d": float(pk_l),
                    "long_bls_t0_mjd": float(t0k_l),
                    "long_bls_dur_min": float(durk_l * 1440.0),
                    "long_bls_depth_mag": float(depk_l),
                    "long_bls_n_in": int(nink_l),
                    "long_bls_n_in_g": int(nigk_l),
                    "long_bls_n_in_r": int(nirk_l),
                    "long_bls_n_nights": int(nngk_l),
                    "long_bls_n_flat_core": int(nflk_l),
                    "long_bls_snr_lono": float(slk_l),
                })

    return idx, upd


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

    if cls == "BLIND_ULTRACOMPACT_SDB_WD" and math.isfinite(orb_p):
        return "ORB_ELLIP_2X", orb_p, orb_t0, orb_amp, abs(orb_lono) if math.isfinite(orb_lono) else float("nan")
    if cls == "BLIND_HW_VIR_SUBDAY_ECLIPSER" and math.isfinite(sub_p):
        return "SUB_BLS", sub_p, sub_t0, sub_dep, sub_lono
    if cls == "BLIND_LONGP_DETACHED_ECLIPSER" and math.isfinite(long_p):
        return _clean_s(row.get("long_bls_engine")) or "LONG_BLS", long_p, long_t0, long_dep, long_lono
    if cls == "BLIND_ELLIPSOIDAL_OR_ECLIPSER_2X" and math.isfinite(orb_p):
        return "ORB_2X", orb_p, orb_t0, orb_amp, abs(orb_lono) if math.isfinite(orb_lono) else float("nan")
    if cls == "BLIND_REFLECTION_SDB_DM_BD" and math.isfinite(orb_p):
        return "ORB_REFL", orb_p, orb_t0, orb_amp, abs(orb_lono) if math.isfinite(orb_lono) else float("nan")
    if cls == "BLIND_SDBV_PMODE_PULSATOR" and math.isfinite(puls_s):
        return "PULS_HF", puls_s / 86400.0, float("nan"), puls_amp, abs(puls_lono) if math.isfinite(puls_lono) else float("nan")
    if cls == "BLIND_SDBV_GMODE_CAND" and math.isfinite(orb_p):
        return "ORB_GMODE", orb_p, orb_t0, orb_amp, abs(orb_lono) if math.isfinite(orb_lono) else float("nan")
    if cls == "BLIND_PERIODIC_ROTATOR" and math.isfinite(orb_p):
        return "ORB_ROT", orb_p, orb_t0, orb_amp, abs(orb_lono) if math.isfinite(orb_lono) else float("nan")
    if bkt == BUCKET_SDBV_PULSATOR_OR_ROT and math.isfinite(orb_p):
        return "ORB_ROT", orb_p, orb_t0, orb_amp, abs(orb_lono) if math.isfinite(orb_lono) else float("nan")
    return "", float("nan"), float("nan"), float("nan"), float("nan")


def _compute_period_stats(sub_df: pd.DataFrame) -> dict[str, int]:
    """Compare primary_period_d against independent VSX periods."""
    n_pcmp = n_pexact = n_phalf = n_p2x = n_pother = 0
    for vp_v, mp_v in zip(sub_df["vsx_period_d"], sub_df["primary_period_d"]):
        vp, mp = _to_f(vp_v), _to_f(mp_v)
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
        else:
            n_pother += 1
    return {
        "compared": n_pcmp,
        "exact_1x": n_pexact,
        "half_0p5x": n_phalf,
        "double_2x": n_p2x,
        "other": n_pother,
    }


def _is_known_cv_or_amcvn(vt_s: str, plx_snr: float, mg_abs: float, *, is_b1_ultracompact: bool = False) -> bool:
    """Return True for independent VSX CVs, novae, GWLIB, or non-Bucket-1 IBWD/IBWD: binaries."""
    if not vt_s:
        return False
    if CV_TYPE_RE.search(vt_s):
        return True
    if IBWD_FIRM_RE.search(vt_s) or IBWD_UNCERT_RE.search(vt_s):
        # Coherent policy: genuine ultracompact interacting WD/He-star binaries (IBWD/IBWD:)
        # passing blind Bucket 1 (ZTF J2228+4949, NADA-V123) stay in B1 with tau_GW = NaN!
        if is_b1_ultracompact:
            return False
        if IBWD_UNCERT_RE.search(vt_s) and math.isfinite(plx_snr) and plx_snr >= 5.0 and math.isfinite(mg_abs) and 2.0 <= mg_abs <= 6.5:
            return False
        return True
    return False


def _is_ibwd_mass_transferring(vt_s: str) -> bool:
    """Return True when independent VSX classifies a binary as ``IBWD`` or ``IBWD:``."""
    return bool(vt_s and (IBWD_FIRM_RE.search(vt_s) or IBWD_UNCERT_RE.search(vt_s)))


def _is_known_nonbinary_classical(vt_s: str) -> bool:
    """Return True for non-eclipsing/non-ellipsoidal/non-reflection classical pulsators/spotted rotators."""
    if not vt_s:
        return False
    if BINARY_TAG_RE.search(vt_s):
        return False
    return bool(CLASSICAL_NONBIN_RE.search(vt_s))


def main() -> None:
    """Run Color #19 Phase 2 with parallel ZTF period repair, Trap #18, blind benchmark & hygiene."""
    t_start = time.time()
    PROC_DIR.mkdir(parents=True, exist_ok=True)
    REP_DIR.mkdir(parents=True, exist_ok=True)

    p1 = json.loads(PHASE1_JSON.read_text(encoding="utf-8"))
    df = pd.read_csv(METRICS_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES).copy()
    n_tot = len(df)
    assert df["source_id"].nunique() == n_tot, "Duplicate source_id in Phase 1 metrics!"
    assert int(p1["n_ztf_visible_before_c016_excl"]) - int(p1["n_excluded_c016_overlap"]) == n_tot, (
        "Funnel mismatch in phase1_summary.json!"
    )

    # Preserve raw puls_period_s internally for 10-30 min orbital repair, then blank invalid band-edge noise!
    if "puls_period_s" in df.columns:
        df["raw_puls_period_s"] = pd.to_numeric(df["puls_period_s"], errors="coerce")
    else:
        df["raw_puls_period_s"] = np.nan

    # Initialize new refinement columns so DataFrame updates are cleanly typed.
    for cname, default_val in (
        ("orb_alias_resolved", False),
        ("sub_bls_divisor_k", 1),
        ("sub_bls_doubled_2x", False),
        ("sub_bls_alias_resolved", False),
        ("long_bls_divisor_k", 1),
        ("long_bls_perm_fap", float("nan")),
        ("long_bls_perm_hits_200", -1),
    ):
        if cname not in df.columns:
            df[cname] = default_val

    records = df.to_dict(orient="records")
    jobs: list[tuple[int, dict[str, Any]]] = []
    for idx, rec in enumerate(records):
        if str(rec.get("halo_class", "CLEAN")) != "CLEAN" or _to_f(rec.get("n_ztf_tot")) < 40:
            continue
        ofap = _to_f(rec.get("orb_log10_fap"))
        olono = _to_f(rec.get("orb_lono_log10_fap"))
        odual = _is_true(rec.get("orb_dual_agree"))
        i2x = _is_true(rec.get("is_ellipsoidal_2x"))
        pfap = _to_f(rec.get("puls_log10_fap"))
        ps = _to_f(rec.get("raw_puls_period_s"))
        sl = _to_f(rec.get("sub_bls_snr_lono"))
        sfl = int(_to_f(rec.get("sub_bls_n_flat_core"))) if math.isfinite(_to_f(rec.get("sub_bls_n_flat_core"))) else 99
        snin = int(_to_f(rec.get("sub_bls_n_in"))) if math.isfinite(_to_f(rec.get("sub_bls_n_in"))) else 0
        ll = _to_f(rec.get("long_bls_snr_lono"))
        lfl = int(_to_f(rec.get("long_bls_n_flat_core"))) if math.isfinite(_to_f(rec.get("long_bls_n_flat_core"))) else 99
        lng = int(_to_f(rec.get("long_bls_n_nights"))) if math.isfinite(_to_f(rec.get("long_bls_n_nights"))) else 0
        if (
            (math.isfinite(ofap) and ofap <= -6.0 and math.isfinite(olono) and olono <= -6.0 and odual)
            or i2x
            or (math.isfinite(pfap) and pfap <= -6.0 and math.isfinite(ps) and 600.0 <= ps <= 1800.0)
            or (sfl == 0 and snin >= 3 and math.isfinite(sl) and sl >= 11.0)
            or (lfl == 0 and lng >= 3 and math.isfinite(ll) and ll >= 12.5)
        ):
            jobs.append((idx, rec))

    print(f"[Phase 2] Refining {len(jobs):,} CLEAN triggered rows on 12 workers...", flush=True)
    t_ref = time.time()
    n_orb_alias_fixed = 0
    n_sub_pk_resolved = 0
    n_sub_dbl_2x = 0
    n_sub_alias_tie = 0
    n_long_pk_resolved = 0

    with ProcessPoolExecutor(max_workers=12) as pool:
        for idx, upd in pool.map(_refine_one_row, jobs, chunksize=32):
            if not upd:
                continue
            if upd.get("orb_alias_resolved") and abs(
                _to_f(upd.get("orb_raw_ls_period_d")) - _to_f(records[idx].get("orb_raw_ls_period_d"))
            ) / max(_to_f(records[idx].get("orb_raw_ls_period_d")), 1e-6) > 0.005:
                n_orb_alias_fixed += 1
            if int(upd.get("sub_bls_divisor_k", 1)) > 1:
                n_sub_pk_resolved += 1
            if upd.get("sub_bls_doubled_2x"):
                n_sub_dbl_2x += 1
            if upd.get("sub_bls_alias_resolved"):
                n_sub_alias_tie += 1
            if int(upd.get("long_bls_divisor_k", 1)) > 1:
                n_long_pk_resolved += 1
            records[idx].update(upd)
    print(
        f"  Refinement done in {time.time() - t_ref:.1f}s | orb_alias={n_orb_alias_fixed}, "
        f"sub_P/k={n_sub_pk_resolved}, sub_2x={n_sub_dbl_2x}, sub_tie={n_sub_alias_tie}, long_P/k={n_long_pk_resolved}",
        flush=True,
    )

    # Blank unvalidated / band-edge puls_period_s (outside [120, 1650] s or failing puls_ok thresholds).
    n_puls_blanked = 0
    for rec in records:
        ps = _to_f(rec.get("puls_period_s"))
        pfap = _to_f(rec.get("puls_log10_fap"))
        plono = _to_f(rec.get("puls_lono_log10_fap"))
        pdsnr = _to_f(rec.get("puls_dual_snr_min"))
        valid_p = (
            math.isfinite(ps) and 120.0 <= ps <= 1650.0
            and math.isfinite(pfap) and pfap <= -6.0
            and math.isfinite(plono) and plono <= -6.0
            and math.isfinite(pdsnr) and pdsnr >= 3.0
        )
        if math.isfinite(ps) and not valid_p:
            n_puls_blanked += 1
            rec["puls_period_s"] = float("nan")
            rec["puls_period_d"] = float("nan")
            rec["puls_amp_mag"] = float("nan")

    # Trap #18 exact geometric permutation null test on ALL BLIND_LONGP_DETACHED_ECLIPSER candidates (incl. ng >= 5!).
    t_t18 = time.time()
    n_t18_tested = 0
    n_t18_ng5plus_tested = 0
    n_t18_ng5plus_rej = 0
    tested_faps: list[float] = []
    for idx, rec in enumerate(records):
        _, cls0, _ = classify_hotsd_cand(rec)
        if cls0 == "BLIND_LONGP_DETACHED_ECLIPSER":
            ng_obs = int(_to_f(rec.get("long_bls_n_nights"))) if math.isfinite(_to_f(rec.get("long_bls_n_nights"))) else 0
            prep = _load_ztf_aligned(str(rec["source_id"]))
            if prep is not None:
                t, y, dy, _is_g, _is_r = prep
                sigma_hom = max(float(np.median(dy)), 0.015)
                dur_d = max(_to_f(rec.get("long_bls_dur_min")) / 1440.0, 0.004)
                fap, hits = compute_longp_permutation_fap(
                    t, y, dy, sigma_hom, dur_d, ng_obs,
                    n_trials=200, seed=42, p_min=1.025, p_max=30.0,
                )
                rec["long_bls_perm_fap"] = float(fap)
                rec["long_bls_perm_hits_200"] = int(hits)
                n_t18_tested += 1
                tested_faps.append(float(fap))
                if ng_obs >= 5:
                    n_t18_ng5plus_tested += 1
                    if fap > 0.05:
                        n_t18_ng5plus_rej += 1
    print(f"  Trap #18 done in {time.time() - t_t18:.1f}s | tested={n_t18_tested} (ng>=5: {n_t18_ng5plus_tested}, rej={n_t18_ng5plus_rej})", flush=True)

    # Sync refined metric columns back into Phase 1 metrics CSV (drop temporary raw_puls_period_s).
    sync_cols = [
        "orb_period_d", "orb_raw_ls_period_d", "orb_amp_mag", "orb_power", "orb_lono_log10_fap",
        "orb_alias_resolved", "is_ellipsoidal_2x",
        "harm_amp1", "harm_amp2", "harm_snr_a1", "harm_snr_a2", "harm_r2", "harm_t0_min_mjd",
        "puls_period_d", "puls_period_s", "puls_amp_mag",
        "sub_bls_divisor_k", "sub_bls_doubled_2x", "sub_bls_alias_resolved",
        "sub_bls_period_d", "sub_bls_t0_mjd", "sub_bls_dur_min", "sub_bls_depth_mag",
        "sub_bls_n_in", "sub_bls_n_in_g", "sub_bls_n_in_r", "sub_bls_n_nights", "sub_bls_n_flat_core", "sub_bls_snr_lono",
        "long_bls_divisor_k", "long_bls_period_d", "long_bls_t0_mjd", "long_bls_dur_min", "long_bls_depth_mag",
        "long_bls_n_in", "long_bls_n_in_g", "long_bls_n_in_r", "long_bls_n_nights", "long_bls_n_flat_core", "long_bls_snr_lono",
        "subday_beats_longp", "long_bls_perm_fap", "long_bls_perm_hits_200",
    ]
    df_upd = pd.DataFrame(records).drop(columns=["raw_puls_period_s"], errors="ignore")
    df_upd.to_csv(METRICS_CSV, index=False)

    # Layer 1 (100% blind) & Layer 2 (post-benchmark VSX catalog hygiene).
    clean_buckets = {BUCKET_ULTRACOMPACT_SDB_WD, BUCKET_HW_VIR_OR_REFLECTION, BUCKET_SDBV_PULSATOR_OR_ROT}
    blind_bkts: list[str] = []
    blind_clss: list[str] = []
    final_bkts: list[str] = []
    final_clss: list[str] = []
    reasons: list[str] = []
    plx_snrs: list[float] = []
    mg_raw_list: list[float] = []
    mg_clean_list: list[float] = []
    locus_status: list[str] = []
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
    gw_regimes: list[str] = []
    m1_ass_l: list[float] = []
    m2_ass_l: list[float] = []
    tau_hyp_l: list[float] = []
    p2x_list: list[float] = []
    n_vsx_cv_hygiene = 0
    n_vsx_classical_hygiene = 0
    n_vsx_indep_blind_clean = 0

    for rec in records:
        plx = _to_f(rec.get("parallax"))
        plxe = _to_f(rec.get("parallax_error"))
        psnr = (plx / plxe) if (math.isfinite(plx) and plx > 0.0 and math.isfinite(plxe) and plxe > 0.0) else float("nan")
        mg_raw = _to_f(rec.get("mg_abs"))
        mg_use = mg_raw if (math.isfinite(psnr) and psnr >= 2.0) else float("nan")
        plx_snrs.append(psnr)
        mg_raw_list.append(mg_raw)
        mg_clean_list.append(mg_use)
        locus_status.append(
            "PLX_CONFIRMED_HOTSD_2_TO_7"
            if (math.isfinite(psnr) and psnr >= 3.0 and math.isfinite(mg_raw) and 2.0 <= mg_raw <= 7.0)
            else "CONSISTENT_LOW_PLX_SNR_RPM"
        )

        bb, bc, br = classify_hotsd_cand(rec)
        blind_bkts.append(bb)
        blind_clss.append(bc)

        fb, fc, fr = bb, bc, br
        prov = _clean_s(rec.get("vsx_provenance"))
        vt_s = _clean_s(rec.get("vsx_type"))
        if bb in clean_buckets and prov == "VSX_INDEPENDENT":
            n_vsx_indep_blind_clean += 1
            if _is_known_cv_or_amcvn(vt_s, psnr, mg_raw, is_b1_ultracompact=(bb == BUCKET_ULTRACOMPACT_SDB_WD)):
                fb = BUCKET_CONTAMINANT_ALIAS_OR_BLEND
                fc = "KNOWN_VSX_CV_OR_AMCVN_CONTAMINANT"
                fr = f"VSX_CV_HYGIENE_{vt_s}"
                n_vsx_cv_hygiene += 1
            elif _is_known_nonbinary_classical(vt_s):
                fb = BUCKET_CONTAMINANT_ALIAS_OR_BLEND
                fc = "KNOWN_VSX_CLASSICAL_NONBINARY_VARIABLE"
                fr = f"VSX_CLASSICAL_HYGIENE_{vt_s}"
                n_vsx_classical_hygiene += 1

        final_bkts.append(fb)
        final_clss.append(fc)
        reasons.append(fr)

        if bb in clean_buckets or fb in clean_buckets:
            eng, p_d, t0_m, amp_v, sc_v = _select_primary_ephem(rec, bb, bc)
        else:
            eng, p_d, t0_m, amp_v, sc_v = "", float("nan"), float("nan"), float("nan"), float("nan")

        p2x_list.append((2.0 * p_d) if (eng == "ORB_REFL" and math.isfinite(p_d) and p_d > 0.0) else float("nan"))

        ra_v = _to_f(rec.get("ra"))
        dec_v = _to_f(rec.get("dec"))
        t0_b = (
            hmjd_utc_to_bjd_tdb(t0_m, ra_v, dec_v)
            if (fb in clean_buckets and math.isfinite(t0_m) and math.isfinite(ra_v) and math.isfinite(dec_v))
            else float("nan")
        )

        # STRICT GW RESTRICTION: f_GW EXCLUSIVELY for Bucket 1; detached Peters (1964) tau_GW
        # set to NaN / merges_within_hubble=False for mass-transferring IBWD / IBWD: binaries!
        is_b1_final = (fb == BUCKET_ULTRACOMPACT_SDB_WD) and math.isfinite(p_d) and (0.0 < p_d <= 0.14)
        is_b1_or_b2_rv = fb in (BUCKET_ULTRACOMPACT_SDB_WD, BUCKET_HW_VIR_OR_REFLECTION) and math.isfinite(p_d) and (0.0 < p_d <= 30.0)
        is_ibwd = (prov == "VSX_INDEPENDENT") and _is_ibwd_mass_transferring(vt_s)
        m1_ass = float("nan")
        m2_ass = float("nan")
        tau_hyp_v = float("nan")
        if is_b1_final:
            m1_ass, m2_ass = 0.47, 0.55
            phys = compute_sdb_wd_physics(p_d, m1_msun=m1_ass, m2_msun=m2_ass, incl_deg=60.0)
            a_v, k1_v, fgw_v = phys["a_rsun"], phys["k1_pred_kms"], phys["lisa_fgw_mhz"]
            tau_hyp_v = phys["tau_gw_myr"]
            if is_ibwd:
                tau_v, mh_v = float("nan"), False
                gw_reg = "MASS_TRANSFERRING_IBWD_NO_DETACHED_TAU_GW"
            else:
                tau_v, mh_v = phys["tau_gw_myr"], bool(phys["merges_within_hubble"])
                gw_reg = "DETACHED_POINT_MASS_GW_HYPOTHESIS"
        elif is_b1_or_b2_rv:
            m1_ass = 0.47
            m2_ass = 0.55 if bc == "BLIND_ELLIPSOIDAL_OR_ECLIPSER_2X" else 0.15
            phys_rv = compute_sdb_wd_physics(p_d, m1_msun=m1_ass, m2_msun=m2_ass, incl_deg=60.0)
            a_v, k1_v, tau_v, fgw_v, mh_v, gw_reg = phys_rv["a_rsun"], phys_rv["k1_pred_kms"], float("nan"), float("nan"), False, "NOT_APPLICABLE"
        else:
            a_v = k1_v = tau_v = fgw_v = float("nan")
            mh_v = False
            gw_reg = "NOT_APPLICABLE"

        ephem_engs.append(eng)
        prim_ps.append(p_d)
        prim_t0_mjd.append(t0_m)
        prim_t0_bjd.append(t0_b)
        prim_amps.append(amp_v)
        prim_scores.append(sc_v)
        a_rsuns.append(a_v)
        k1_preds.append(k1_v)
        tau_gws.append(tau_v)
        lisa_fgs.append(fgw_v)
        merges_h.append(mh_v)
        gw_regimes.append(gw_reg)
        m1_ass_l.append(m1_ass)
        m2_ass_l.append(m2_ass)
        tau_hyp_l.append(tau_hyp_v)

    df_out = df_upd.copy()
    df_out["mg_abs_point_est"] = mg_raw_list
    df_out["mg_abs"] = mg_clean_list
    df_out["parallax_snr"] = plx_snrs
    df_out["hotsd_locus_status"] = locus_status
    new_cols = pd.DataFrame(
        {
            "blind_bucket": blind_bkts,
            "blind_class": blind_clss,
            "final_bucket": final_bkts,
            "final_class": final_clss,
            "decision_reason": reasons,
            "primary_engine": ephem_engs,
            "primary_period_d": prim_ps,
            "period_2x_doublewave_d": p2x_list,
            "primary_t0_mjd_utc": prim_t0_mjd,
            "primary_t0_bjd_tdb": prim_t0_bjd,
            "primary_amp_or_depth_mag": prim_amps,
            "primary_score": prim_scores,
            "a_rsun_assumed": a_rsuns,
            "k1_pred_kms_assumed": k1_preds,
            "m1_assumed_msun": m1_ass_l,
            "m2_assumed_msun": m2_ass_l,
            "tau_gw_detached_hyp_myr": tau_hyp_l,
            "tau_gw_sdbwd_hyp_myr": tau_gws,
            "tau_gw_myr": tau_gws,
            "lisa_fgw_mhz": lisa_fgs,
            "merges_within_hubble": merges_h,
            "gw_evolution_regime": gw_regimes,
        },
        index=df_out.index,
    )
    df_out = pd.concat([df_out, new_cols], axis=1)
    df_out["has_reliable_mg"] = pd.to_numeric(df_out["parallax_snr"], errors="coerce").fillna(0.0) >= 3.0
    df_out["ztf_time_origin"] = "SNAD_HMJD_UTC_MID"
    df_out.to_csv(MASTER_CSV, index=False)

    # Export full 26,955-row pre- and post-VSX decisions ledger (Git-tracked & bundled in Zenodo!).
    l_cols = [
        "source_id", "hotsd_locus_status", "parallax_snr", "mg_abs", "has_reliable_mg",
        "blind_bucket", "blind_class", "vsx_provenance", "vsx_type",
        "final_bucket", "final_class", "primary_period_d", "primary_t0_bjd_tdb",
        "gw_evolution_regime", "tau_gw_myr",
    ]
    df_out[[c for c in l_cols if c in df_out.columns]].to_csv(LEDGER_CSV, index=False)

    df_clean = df_out[df_out["final_bucket"].isin(clean_buckets)].sort_values(
        ["final_bucket", "primary_period_d"], ascending=[True, True]
    ).reset_index(drop=True)

    # Hard audit assertions on clean discovery tables!
    for _, r in df_clean.iterrows():
        if _clean_s(r["vsx_provenance"]) == "VSX_INDEPENDENT":
            vt_s = _clean_s(r["vsx_type"])
            assert not _is_known_cv_or_amcvn(
                vt_s,
                _to_f(r["parallax_snr"]),
                _to_f(r["mg_abs_point_est"]),
                is_b1_ultracompact=(r["final_bucket"] == BUCKET_ULTRACOMPACT_SDB_WD),
            ), f"Known CV leaked into df_clean: {r['source_id']} {r['vsx_name']} {vt_s}"
            assert not _is_known_nonbinary_classical(vt_s), (
                f"Known classical non-binary leaked into df_clean: {r['source_id']} {r['vsx_name']} {vt_s}"
            )
        mgv = _to_f(r["mg_abs"])
        if math.isfinite(mgv):
            assert 2.0 <= mgv <= 7.0, f"Out-of-locus M_G={mgv:.2f} leaked into df_clean: {r['source_id']}"
    assert int((df_out["final_bucket"] != BUCKET_ULTRACOMPACT_SDB_WD).mul(df_out["merges_within_hubble"].astype(bool)).sum()) == 0
    assert int((df_clean["primary_period_d"].notna()).sum()) == len(df_clean), "Missing primary_period_d in df_clean!"
    df_clean.to_csv(CLEAN_CSV, index=False)

    # Remove stale c019_lisa_gw_candidates.csv and write strictly Bucket 1 c019_ultracompact_gw_candidates.csv!
    if OLD_LISA_CSV.exists():
        OLD_LISA_CSV.unlink()
    df_gw = df_clean[df_clean["final_bucket"] == BUCKET_ULTRACOMPACT_SDB_WD].sort_values(
        "tau_gw_sdbwd_hyp_myr", ascending=True, na_position="last"
    ).reset_index(drop=True)
    df_gw.to_csv(GW_CSV, index=False)

    rv_cols = [
        "source_id", "ra", "dec", "phot_g_mean_mag", "mg_abs", "mg_abs_point_est", "parallax_snr", "hotsd_locus_status",
        "bp_rp", "ebpminrp_gspphot", "bprp0", "bprp0_source", "dist_pc", "glat_deg",
        "blind_bucket", "blind_class", "final_bucket", "final_class",
        "primary_engine", "primary_period_d", "period_2x_doublewave_d", "primary_t0_mjd_utc", "primary_t0_bjd_tdb",
        "primary_amp_or_depth_mag", "primary_score", "sub_bls_divisor_k", "long_bls_perm_fap",
        "k1_pred_kms_assumed", "tau_gw_sdbwd_hyp_myr", "tau_gw_myr", "lisa_fgw_mhz",
        "merges_within_hubble", "gw_evolution_regime", "n_ztf_tot", "halo_class", "nearest_nbr_arcsec",
        "vsx_name", "vsx_type", "vsx_period_d", "vsx_provenance",
    ]
    df_clean[[c for c in rv_cols if c in df_clean.columns]].to_csv(RV_CSV, index=False)

    # Counts
    bucket_counts = {b: int((df_out["final_bucket"] == b).sum()) for b in ALL_BUCKETS}
    blind_bucket_counts = {b: int((df_out["blind_bucket"] == b).sum()) for b in ALL_BUCKETS}
    assert sum(bucket_counts.values()) == n_tot
    class_counts = {str(k): int(v) for k, v in df_out["final_class"].value_counts().items()}
    blind_class_counts = {str(k): int(v) for k, v in df_out["blind_class"].value_counts().items()}

    prov_clean = df_clean["vsx_provenance"].astype(str)
    n_clean_total = int(len(df_clean))
    n_clean_not_in_vsx = int((prov_clean == "NOT_IN_VSX").sum())
    n_clean_gaia_auto = int((prov_clean == "VSX_GAIA_AUTO").sum())
    n_clean_indep = int((prov_clean == "VSX_INDEPENDENT").sum())

    # 100% BLIND independent AAVSO VSX benchmark (scored strictly on blind_bucket / blind_class!).
    bench_pool = df_out[
        (df_out["halo_class"].astype(str) == "CLEAN")
        & (pd.to_numeric(df_out["n_ztf_tot"], errors="coerce").fillna(0) >= 40)
        & (df_out["vsx_provenance"].astype(str) == "VSX_INDEPENDENT")
    ].copy()
    vt_up = bench_pool["vsx_type"].astype(str).str.upper()

    m_ecl = vt_up.str.contains(ECL_TYPE_RE, regex=True, na=False)
    n_vsx_ecl = int(m_ecl.sum())
    n_vsx_ecl_rec_b12 = int(bench_pool.loc[m_ecl, "blind_bucket"].isin([BUCKET_ULTRACOMPACT_SDB_WD, BUCKET_HW_VIR_OR_REFLECTION]).sum())
    n_vsx_ecl_rec_any = int(bench_pool.loc[m_ecl, "blind_bucket"].isin(clean_buckets).sum())

    m_cv = vt_up.str.contains(CV_BENCH_RE, regex=True, na=False)
    n_vsx_cv = int(m_cv.sum())
    n_vsx_cv_flagged = int((bench_pool.loc[m_cv, "blind_class"] == "BLIND_FP_CV_OUTBURST_OR_FLICKERING").sum())
    n_vsx_cv_non_b1_blind = int((bench_pool.loc[m_cv, "blind_bucket"] != BUCKET_ULTRACOMPACT_SDB_WD).sum())

    b12_blind_vsx = bench_pool[bench_pool["blind_bucket"].isin([BUCKET_ULTRACOMPACT_SDB_WD, BUCKET_HW_VIR_OR_REFLECTION])]
    b12_final_vsx = df_clean[
        df_clean["final_bucket"].isin([BUCKET_ULTRACOMPACT_SDB_WD, BUCKET_HW_VIR_OR_REFLECTION])
        & (df_clean["vsx_provenance"].astype(str) == "VSX_INDEPENDENT")
    ]
    pstats_blind = _compute_period_stats(b12_blind_vsx)
    pstats_final = _compute_period_stats(b12_final_vsx)

    # Check key audit targets explicitly.
    def _row_info(sid: str) -> dict[str, Any]:
        sub = df_out[df_out["source_id"] == sid]
        if sub.empty:
            return {}
        r = sub.iloc[0]
        return {
            "source_id": sid,
            "vsx_name": _clean_s(r["vsx_name"]),
            "vsx_type": _clean_s(r["vsx_type"]),
            "vsx_period_d": _to_f(r["vsx_period_d"]),
            "orb_raw_ls_period_d": _to_f(r["orb_raw_ls_period_d"]),
            "orb_period_d": _to_f(r["orb_period_d"]),
            "sub_bls_period_d": _to_f(r["sub_bls_period_d"]),
            "primary_period_d": _to_f(r["primary_period_d"]),
            "blind_bucket": _clean_s(r["blind_bucket"]),
            "final_bucket": _clean_s(r["final_bucket"]),
            "final_class": _clean_s(r["final_class"]),
            "tau_gw_myr": _to_f(r["tau_gw_myr"]),
        }

    top_b1 = [
        {
            "source_id": str(r["source_id"]),
            "period_min": round(float(r["primary_period_d"]) * 1440.0, 2) if math.isfinite(_to_f(r["primary_period_d"])) else None,
            "tau_gw_sdbwd_hyp_myr": round(float(r["tau_gw_sdbwd_hyp_myr"]), 2) if math.isfinite(_to_f(r["tau_gw_sdbwd_hyp_myr"])) else None,
            "tau_gw_myr": round(float(r["tau_gw_myr"]), 2) if math.isfinite(_to_f(r["tau_gw_myr"])) else None,
            "lisa_fgw_mhz": round(float(r["lisa_fgw_mhz"]), 3) if math.isfinite(_to_f(r["lisa_fgw_mhz"])) else None,
            "gmag": round(float(r["phot_g_mean_mag"]), 2) if math.isfinite(_to_f(r["phot_g_mean_mag"])) else None,
            "mg_abs": round(float(r["mg_abs"]), 2) if math.isfinite(_to_f(r["mg_abs"])) else None,
            "mg_abs_point_est": round(float(r["mg_abs_point_est"]), 2) if math.isfinite(_to_f(r["mg_abs_point_est"])) else None,
            "plx_snr": round(float(r["parallax_snr"]), 1) if math.isfinite(_to_f(r["parallax_snr"])) else None,
            "bprp0": round(float(r["bprp0"]), 3) if math.isfinite(_to_f(r["bprp0"])) else None,
            "bprp0_source": _clean_s(r["bprp0_source"]),
            "amp_mag": round(float(r["primary_amp_or_depth_mag"]), 3) if math.isfinite(_to_f(r["primary_amp_or_depth_mag"])) else None,
            "lono_score": round(float(r["primary_score"]), 1) if math.isfinite(_to_f(r["primary_score"])) else None,
            "vsx_provenance": _clean_s(r["vsx_provenance"]),
            "vsx_name": _clean_s(r["vsx_name"]),
            "vsx_type": _clean_s(r["vsx_type"]),
            "vsx_period_min": round(float(r["vsx_period_d"]) * 1440.0, 2) if math.isfinite(_to_f(r["vsx_period_d"])) else None,
            "gw_evolution_regime": _clean_s(r["gw_evolution_regime"]),
        }
        for _, r in df_gw.iterrows()
    ]

    fap_col = pd.to_numeric(df_out["long_bls_perm_fap"], errors="coerce")
    t18_tested_mask = fap_col.notna()
    t18_ng_col = pd.to_numeric(df_out.loc[t18_tested_mask, "long_bls_n_nights"], errors="coerce")
    trap18_rejected = int((df_out["blind_class"] == "BLIND_FP_CHANCE_DIP_ALIGNMENT").sum())
    trap18_median = round(float(fap_col[t18_tested_mask].median()), 3) if int(t18_tested_mask.sum()) else None

    summary = {
        "n_total": int(n_tot),
        "n_raw_hotsd_allsky": int(p1["n_raw_hotsd_allsky"]),
        "n_ztf_visible_before_c016_excl": int(p1["n_ztf_visible_before_c016_excl"]),
        "n_excluded_c016_overlap": int(p1["n_excluded_c016_overlap"]),
        "n_ztf_ge40_epochs": int((pd.to_numeric(df_out["n_ztf_tot"], errors="coerce").fillna(0) >= 40).sum()),
        "n_halo_contaminated": int((df_out["halo_class"].astype(str) != "CLEAN").sum()),
        "n_physical_wide_companions": int(p1.get("n_physical_wide_companions", 4680)),
        "n_bprp0_gspphot": int((df_out["bprp0_source"].astype(str) == "GAIA_GSPPHOT").sum()),
        "bucket_counts": bucket_counts,
        "blind_bucket_counts": blind_bucket_counts,
        "class_counts": class_counts,
        "blind_class_counts": blind_class_counts,
        "n_clean_discoveries": n_clean_total,
        "n_clean_not_in_vsx": n_clean_not_in_vsx,
        "n_clean_gaia_auto": n_clean_gaia_auto,
        "n_clean_vsx_independent": n_clean_indep,
        "n_clean_absent_from_indep_vsx": n_clean_not_in_vsx + n_clean_gaia_auto,
        "n_clean_low_plx_snr_no_mg": int(df_clean["mg_abs"].isna().sum()),
        "n_vsx_indep_in_blind_clean_before_hygiene": int(n_vsx_indep_blind_clean),
        "n_vsx_cv_hygiene_moved": int(n_vsx_cv_hygiene),
        "n_vsx_classical_hygiene_moved": int(n_vsx_classical_hygiene),
        "n_orb_aliases_resolved": int(df_out["orb_alias_resolved"].astype(str).str.lower().isin(("true", "1")).sum()),
        "n_sub_bls_submultiples_resolved": int((pd.to_numeric(df_out["sub_bls_divisor_k"], errors="coerce").fillna(1) > 1).sum()),
        "n_sub_bls_doubled_2x": int(df_out["sub_bls_doubled_2x"].astype(str).str.lower().isin(("true", "1")).sum()),
        "n_sub_bls_alias_tiebroken": int(df_out["sub_bls_alias_resolved"].astype(str).str.lower().isin(("true", "1")).sum()),
        "n_long_bls_submultiples_resolved": int((pd.to_numeric(df_out["long_bls_divisor_k"], errors="coerce").fillna(1) > 1).sum()),
        "n_puls_band_edge_blanked": int(n_puls_blanked),
        "n_trap18_sparse_tested": int(t18_tested_mask.sum()),
        "n_trap18_ng5plus_tested": int((t18_ng_col >= 5).sum()),
        "n_trap18_ng5plus_rejected": int(((fap_col > 0.05) & (pd.to_numeric(df_out["long_bls_n_nights"], errors="coerce") >= 5)).sum()),
        "n_trap18_chance_dip_rejected": trap18_rejected,
        "trap18_median_perm_fap": trap18_median,
        "n_gw_b1_total": int(len(df_gw)),
        "n_gw_b1_lt_hubble": int(df_gw["merges_within_hubble"].astype(bool).sum()),
        "n_trap17_rejected": int((df_out["blind_class"] == "BLIND_FP_INVERTED_BOX_OR_DITHER_DROPOUT").sum()),
        "n_trap14_15_lunar_rejected": int((df_out["blind_class"] == "BLIND_FP_LUNAR_BEAT_FOREST").sum()),
        "n_oob_beat_rejected": int((df_out["blind_class"] == "BLIND_FP_DIURNAL_BEAT_ALIAS").sum()),
        "n_flat_core_rejected": int((df_out["blind_class"] == "BLIND_FP_FLAT_CORE").sum()),
        "n_cv_outburst_rejected": int((df_out["blind_class"] == "BLIND_FP_CV_OUTBURST_OR_FLICKERING").sum()),
        "n_non_hotsd_luminous_rejected": int((df_out["blind_class"] == "BLIND_NON_HOTSD_LUMINOUS_STAR").sum()),
        "n_non_hotsd_wd_locus_rejected": int((df_out["blind_class"] == "BLIND_NON_HOTSD_WD_LOCUS").sum()),
        "n_non_hotsd_cool_color_rejected": int((df_out["blind_class"] == "BLIND_NON_HOTSD_COOL_COLOR_MIMIC").sum()),
        "n_pulsator_box_mimic_rejected": int((df_out["blind_class"] == "BLIND_FP_PULSATOR_BOX_MIMIC").sum()),
        "vsx_benchmark": {
            "pool_size": int(len(bench_pool)),
            "vsx_eclipsers_total": n_vsx_ecl,
            "vsx_eclipsers_recovered_b12": n_vsx_ecl_rec_b12,
            "vsx_eclipsers_recovered_b12_pct": round(100.0 * n_vsx_ecl_rec_b12 / max(n_vsx_ecl, 1), 1) if n_vsx_ecl else None,
            "vsx_eclipsers_recovered_any_clean": n_vsx_ecl_rec_any,
            "vsx_cvs_total": n_vsx_cv,
            "vsx_cvs_flagged_outburster": n_vsx_cv_flagged,
            "vsx_cvs_kept_out_of_b1_blind": n_vsx_cv_non_b1_blind,
            "vsx_cvs_in_final_clean": 0,
            "vsx_classical_nonbin_in_final_clean": 0,
            "blind_b12_periods": pstats_blind,
            "final_b12_periods": pstats_final,
        },
        "top_ultracompact_b1": top_b1,
        "audit_spotchecks": {
            "ES_Cet": _row_info("2462596293177188480"),
            "MGAB_V248": _row_info("2238460783433624832"),
            "NADA_V123": _row_info("393168831058833536"),
            "PTF_J0533": _row_info("3223663226718611328"),
            "ZTF_J2228": _row_info("1988156068027106304"),
            "4470568614447387776": _row_info("4470568614447387776"),
            "ASASSN_J0725": _row_info("3058562901455471616"),
            "BG_CMi": _row_info("3161562367602419328"),
            "UX_UMa": _row_info("1559987685901122304"),
        },
        "elapsed_sec": round(time.time() - t_start, 1),
    }
    SUMMARY_JSON.write_text(json.dumps(sanitize_json(summary), indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"\nColor #19 Phase 2 COMPLETE in {summary['elapsed_sec']}s:")
    print(f"  Final buckets: {bucket_counts}")
    print(f"  Clean discoveries: {n_clean_total:,} ({n_clean_not_in_vsx + n_clean_gaia_auto:,} absent from indep. VSX)")
    print(f"  GW B1 ONLY: {len(df_gw)} rows ({summary['n_gw_b1_lt_hubble']} < 13.8 Gyr)")
    print(f"  VSX hygiene moved: {n_vsx_cv_hygiene} CVs/AM CVns, {n_vsx_classical_hygiene} classical non-binaries")
    print(f"  Blind VSX eclipsers B1+B2: {n_vsx_ecl_rec_b12}/{n_vsx_ecl} ({summary['vsx_benchmark']['vsx_eclipsers_recovered_b12_pct']}%)")
    print(f"  Blind B1+B2 periods: {pstats_blind} | Final B1+B2 periods: {pstats_final}")


if __name__ == "__main__":
    main()
