"""Phase 2 (Color #20): Classify all 9,595 Gaia DR4 exoplanet candidates with P/k, Trap #18 & Double Blind Benchmark.

Merges host-level Phase 1 metrics (9,581 unique hosts) onto all 9,595 candidate rows keyed by
``gaia_candidate_id`` (flagging the 14 dual-entry hosts / 28 rows explicitly).
Applies:
- ``P/k`` submultiple harmonic resolution (``k = 12..2``) on blind BLS candidates.
- Trap #18 exact zero-flat-core geometric permutation null test (200 trials) on sparse ``ng <= 4``,
  ``P >= 1.025 d`` BLS candidates.
- Strictly blind 5-bucket classification (zero ``known_system``, ``gaia_confirmed_id``, or ``VSX`` labels!).
- Double Blind Benchmark:
  1. Positive controls: ``Gaia-1..14`` (``gaia_confirmed_id``) & ``known_system`` (914 rows).
  2. Negative controls: independent ``AAVSO VSX`` ``EA/EB/EW/E`` eclipsers, ``gaiadr4.vari_eclipsing_binary``,
     and Trap #19 ``comments = REJECTED/SB2/SPURIOUS/DIB/SIB``.

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import argparse
import json
import math
import os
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

from dr4_exo_math import (
    ALL_BUCKETS,
    BUCKET_EB_TRIPLE_OR_MIMIC,
    BUCKET_GAIA_REJ_ALIAS_OR_HALO,
    BUCKET_SOUTH_LOWZTF_OR_BRIGHT,
    BUCKET_UNRESOLVED_CAND,
    BUCKET_VALIDATED_EXOPLANET,
    DEUTERIUM_LIMIT_MSUN,
    MJUP_PER_MSUN,
    SAFE_NA_VALUES,
    classify_dr4_exo_candidate,
    compute_companion_radius_rjup,
    compute_longp_permutation_fap,
    hmjd_utc_to_bjd_tdb,
    propagate_ra_dec,
    resolve_bls_submultiple_period,
    sanitize_json,
)

C20_ROOT = Path(__file__).resolve().parents[1]
RAW_DIR = C20_ROOT / "data" / "raw"
ZTF_DIR = RAW_DIR / "ztf"
PROC_DIR = C20_ROOT / "data" / "processed"
REP_DIR = C20_ROOT / "reports"

CANDS_CSV = RAW_DIR / "gaiadr4_exoplanet_candidates.csv"
HOST_METRICS_CSV = PROC_DIR / "c020_phase1_host_metrics.csv"
PHASE1_JSON = PROC_DIR / "phase1_summary.json"
MASTER_CSV = PROC_DIR / "color20_dr4_exoplanet_master.csv"
VALIDATED_CSV = PROC_DIR / "c020_validated_exoplanets_master.csv"
MIMICS_CSV = PROC_DIR / "c020_eb_triples_and_rejected_master.csv"
SUMMARY_JSON = REP_DIR / "c020_phase2_summary.json"
LEDGER_CSV = REP_DIR / "c020_all_9595_decisions_ledger.csv"
NASA_TOI_CSV = RAW_DIR / "nasa_exoarchive_toi.csv"
NASA_PS_CSV = RAW_DIR / "nasa_exoarchive_ps.csv"

ECL_RE = re.compile(r"(?:^|[/:+|,\s])(?:EA|EB|EW|E)(?:$|[/:+|,\s])", re.IGNORECASE)


def _to_f(val: Any) -> float:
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


def _load_ztf_bjd(sid: str, ra_deg: float, dec_deg: float) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray] | None:
    p = ZTF_DIR / f"{sid}.json"
    if not p.exists() or p.stat().st_size <= 5:
        return None
    try:
        raw = json.loads(p.read_text(encoding="utf-8"))
    except Exception:
        return None
    if not isinstance(raw, dict) or not raw:
        return None
    tp, yp, ep, gp, rp = [], [], [], [], []
    for _oid, rec in raw.items():
        if not isinstance(rec, dict):
            continue
        meta = rec.get("meta", {}) if isinstance(rec.get("meta"), dict) else {}
        fc = str(meta.get("filter", "") or rec.get("filtercode", "")).strip()
        if fc not in ("zg", "zr"):
            continue
        mjds, mags, errs = [], [], []
        for pt in rec.get("lc", []):
            if pt.get("catflags", 0) != 0:
                continue
            tv, mv, ev = _to_f(pt.get("mjd")), _to_f(pt.get("mag")), _to_f(pt.get("magerr"))
            if math.isfinite(tv) and math.isfinite(mv) and math.isfinite(ev) and ev > 0.0:
                mjds.append(tv)
                mags.append(mv)
                errs.append(ev)
        if len(mjds) < 3:
            continue
        ma = np.asarray(mags, dtype=np.float64)
        tp.append(np.asarray(mjds, dtype=np.float64))
        yp.append(ma - float(np.median(ma)))
        ep.append(np.asarray(errs, dtype=np.float64))
        gp.append(np.full(len(mjds), fc == "zg", dtype=bool))
        rp.append(np.full(len(mjds), fc == "zr", dtype=bool))
    if not tp:
        return None
    t_bjd = hmjd_utc_to_bjd_tdb(np.concatenate(tp), ra_deg, dec_deg)
    y = np.concatenate(yp)
    e = np.concatenate(ep)
    g = np.concatenate(gp)
    r = np.concatenate(rp)
    order = np.argsort(t_bjd)
    return t_bjd[order], y[order], e[order], g[order], r[order]


def _run_t18_worker(args: tuple[str, float, float, float, int]) -> tuple[str, float, int]:
    """Parallel worker for Trap #18 exact zero-flat-core permutation null test (1,000 trials)."""
    sid, ra, dec, bdur, bng = args
    loaded = _load_ztf_bjd(sid, ra, dec)
    if loaded is None:
        return sid, float("nan"), -1
    t, y, dy, _g, _r = loaded
    sig_hom = max(float(np.median(dy)), 0.005)
    pfap, phits = compute_longp_permutation_fap(
        t, y, dy, sig_hom, max(bdur, 0.02), bng, n_trials=1000, seed=42, p_min=1.025, p_max=30.0
    )
    return sid, float(pfap), int(phits)


def _match_nasa_exoarchive(df: pd.DataFrame, max_sep_arcsec: float = 4.0) -> pd.DataFrame:
    """Offline J2000 <=4\" cross-match against cached NASA Exoplanet Archive toi & pscomppars."""
    from astropy.coordinates import SkyCoord
    import astropy.units as u

    n = len(df)
    ps_name = [""] * n
    ps_per = [float("nan")] * n
    toi_id = [""] * n
    toi_disp = [""] * n
    ext_sep = [float("nan")] * n
    ext_per_ratio = [float("nan")] * n
    ext_grp = ["UNLISTED"] * n

    ra_j = np.empty(n, dtype=np.float64)
    dec_j = np.empty(n, dtype=np.float64)
    for i, (ra, dec, pmr, pmd) in enumerate(zip(df["ra"], df["dec"], df["pmra"], df["pmdec"])):
        r0, d0 = _to_f(ra), _to_f(dec)
        if math.isfinite(r0) and math.isfinite(d0):
            ra_j[i], dec_j[i] = propagate_ra_dec(r0, d0, pmr, pmd, from_epoch_yr=2017.5, to_epoch_yr=2000.0)
        else:
            ra_j[i], dec_j[i] = 0.0, -90.0
    sc_src = SkyCoord(ra=ra_j * u.deg, dec=dec_j * u.deg, frame="icrs")

    if NASA_PS_CSV.exists():
        dps = pd.read_csv(NASA_PS_CSV)
        dps = dps[np.isfinite(dps["ra"]) & np.isfinite(dps["dec"])].reset_index(drop=True)
        sc_ps = SkyCoord(ra=dps["ra"].to_numpy(float) * u.deg, dec=dps["dec"].to_numpy(float) * u.deg, frame="icrs")
        idx_ps, sep_ps, _ = sc_src.match_to_catalog_sky(sc_ps)
        s_arc = sep_ps.arcsec
        for i in np.flatnonzero(s_arc <= max_sep_arcsec):
            row = dps.iloc[int(idx_ps[i])]
            ps_name[i] = _clean_s(row.get("pl_name"))
            ps_per[i] = _to_f(row.get("pl_orbper"))
            ext_sep[i] = float(s_arc[i])

    if NASA_TOI_CSV.exists():
        dtoi = pd.read_csv(NASA_TOI_CSV)
        dtoi = dtoi[np.isfinite(dtoi["ra"]) & np.isfinite(dtoi["dec"])].reset_index(drop=True)
        # Prefer closest match; among multiple TOIs within 4\" pick closest period if Gaia period exists.
        sc_toi = SkyCoord(ra=dtoi["ra"].to_numpy(float) * u.deg, dec=dtoi["dec"].to_numpy(float) * u.deg, frame="icrs")
        idx_s, idx_t, sep_t, _ = sc_toi.search_around_sky(sc_src, max_sep_arcsec * u.arcsec)
        by_src: dict[int, list[tuple[int, float]]] = {}
        for isrc, itoi, sp in zip(idx_s, idx_t, sep_t.arcsec):
            by_src.setdefault(int(isrc), []).append((int(itoi), float(sp)))
        for i, cands in by_src.items():
            gp = _to_f(df["transit_period_d"].iloc[i])
            if math.isfinite(gp) and gp > 0.0 and len(cands) > 1:
                def _score(item: tuple[int, float]) -> float:
                    tp = _to_f(dtoi.iloc[item[0]].get("pl_orbper"))
                    return abs(math.log(tp / gp)) if (math.isfinite(tp) and tp > 0.0) else 99.0 + item[1]
                best_t, best_sp = min(cands, key=_score)
            else:
                best_t, best_sp = min(cands, key=lambda x: x[1])
            row = dtoi.iloc[best_t]
            toi_id[i] = f"TOI-{_clean_s(row.get('toi'))}" if _clean_s(row.get("toi")) else ""
            toi_disp[i] = _clean_s(row.get("tfopwg_disp")).upper()
            if not math.isfinite(ext_sep[i]) or best_sp < ext_sep[i]:
                ext_sep[i] = best_sp
            if not math.isfinite(ps_per[i]):
                ps_per[i] = _to_f(row.get("pl_orbper"))

    for i in range(n):
        td = toi_disp[i]
        if ps_name[i] or td in ("KP", "CP"):
            ext_grp[i] = "CONFIRMED_EXOPLANET"
        elif td in ("FP", "FA"):
            ext_grp[i] = "TESS_FALSE_POSITIVE_FP"
        elif td in ("PC", "APC"):
            ext_grp[i] = "TESS_CANDIDATE_PC"
        else:
            ext_grp[i] = "UNLISTED"
        gp = _to_f(df["transit_period_d"].iloc[i])
        ep = ps_per[i]
        if math.isfinite(gp) and gp > 0.0 and math.isfinite(ep) and ep > 0.0:
            ext_per_ratio[i] = float(gp / ep)

    return pd.DataFrame({
        "nasa_ps_planet_name": ps_name,
        "nasa_ps_period_d": ps_per,
        "nasa_toi_id": toi_id,
        "nasa_tfopwg_disp": toi_disp,
        "ext_sep_arcsec": ext_sep,
        "ext_period_ratio_gaia": ext_per_ratio,
        "ext_benchmark_group": ext_grp,
    }, index=df.index)


def main() -> None:
    parser = argparse.ArgumentParser(description="Color #20 Phase 2 classifier & Trap #18 validator.")
    parser.add_argument("--reuse-t18", action="store_true", help="Reuse cached P/k & Trap #18 columns from existing master CSV.")
    args = parser.parse_args()

    PROC_DIR.mkdir(parents=True, exist_ok=True)
    REP_DIR.mkdir(parents=True, exist_ok=True)

    df_c = pd.read_csv(CANDS_CSV, dtype={"source_id": str, "gaia_candidate_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
    df_h = pd.read_csv(HOST_METRICS_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
    assert df_c["gaia_candidate_id"].nunique() == len(df_c), "Duplicate gaia_candidate_id!"
    assert df_h["source_id"].nunique() == len(df_h), "Duplicate host source_id!"

    # Mark multi-entry hosts (14 hosts / 28 rows).
    cnt_map = df_c["source_id"].value_counts().to_dict()
    df_c["is_multi_entry_host"] = df_c["source_id"].map(lambda s: cnt_map.get(s, 1) > 1)
    df_c["cand_prefix"] = df_c["gaia_candidate_id"].str.extract(r"^(Gaia-[A-Z]+)")[0].fillna("")

    df = df_c.merge(df_h, on="source_id", how="left")
    assert len(df) == len(df_c)

    records = df.to_dict(orient="records")
    n_tot = len(records)
    bls_div_ks = [1] * n_tot
    bls_perm_faps = [float("nan")] * n_tot
    bls_perm_hits = [-1] * n_tot
    n_pk_resolved = 0
    n_trap18_tested = 0

    # Cache per-host P/k and Trap #18 evaluations so dual-entry hosts run once.
    pk_cache: dict[str, tuple[float, float, float, float, int, int, int, int, int, float, int] | None] = {}
    t18_cache: dict[str, tuple[float, int]] = {}

    if args.reuse_t18 and MASTER_CSV.exists():
        print("  [--reuse-t18] Reusing cached P/k & Trap #18 results from existing master CSV...", flush=True)
        prev = pd.read_csv(MASTER_CSV, dtype={"source_id": str, "gaia_candidate_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
        prev_map = prev.set_index("gaia_candidate_id")
        bls_cols_reuse = [
            "bls_period_d", "bls_t0_bjd_tdb", "bls_dur_d", "bls_depth_mmag",
            "bls_n_in", "bls_n_in_g", "bls_n_in_r", "bls_n_nights", "bls_n_flat_core", "bls_snr_lono",
        ]
        for idx, rec in enumerate(records):
            cid = str(rec["gaia_candidate_id"])
            if cid not in prev_map.index:
                continue
            pr = prev_map.loc[cid]
            dk = int(_to_f(pr.get("bls_divisor_k"))) if math.isfinite(_to_f(pr.get("bls_divisor_k"))) else 1
            bls_div_ks[idx] = dk
            rec["bls_divisor_k"] = dk
            if dk > 1:
                for ck in bls_cols_reuse:
                    rec[ck] = pr.get(ck)
            pf = _to_f(pr.get("bls_perm_fap"))
            ph = int(_to_f(pr.get("bls_perm_hits_200"))) if math.isfinite(_to_f(pr.get("bls_perm_hits_200"))) else -1
            if math.isfinite(pf):
                bls_perm_faps[idx] = pf
                bls_perm_hits[idx] = ph
                rec["bls_perm_fap"] = pf
    else:
        # Pass 1a: P/k submultiple refinement (reusing loaded ZTF curve per host).
        t_p1 = time.monotonic()
        for idx, rec in enumerate(records):
            sid = str(rec["source_id"])
            bp = _to_f(rec.get("bls_period_d"))
            bt0 = _to_f(rec.get("bls_t0_bjd_tdb"))
            bdur = _to_f(rec.get("bls_dur_d"))
            bdep = _to_f(rec.get("bls_depth_mmag"))
            blono = _to_f(rec.get("bls_snr_lono"))
            bng = int(_to_f(rec.get("bls_n_nights"))) if math.isfinite(_to_f(rec.get("bls_n_nights"))) else 0
            bfl = int(_to_f(rec.get("bls_n_flat_core"))) if math.isfinite(_to_f(rec.get("bls_n_flat_core"))) else 0
            ra, dec = _to_f(rec.get("ra")), _to_f(rec.get("dec"))
            if not (math.isfinite(bp) and bp > 0.0 and math.isfinite(blono) and blono >= 7.0 and math.isfinite(ra) and math.isfinite(dec)):
                continue
            if (bdep >= 45.0 and blono >= 9.0) or (bp >= 1.025 and bng >= 3 and bfl == 0 and blono >= 7.5):
                if sid not in pk_cache:
                    loaded = _load_ztf_bjd(sid, ra, dec)
                    if loaded is not None:
                        t, y, dy, is_g, is_r = loaded
                        sig_hom = max(float(np.median(dy)), 0.005)
                        y_clip = np.clip(y, -0.5, 4.0)
                        pk_cache[sid] = resolve_bls_submultiple_period(
                            t, y_clip, is_g, is_r, sig_hom, bp, bt0, bdur, max_k=12, flat_floor_abs=0.03
                        )
                    else:
                        pk_cache[sid] = None
                res_pk = pk_cache.get(sid)
                if res_pk is not None and res_pk[10] > 1:
                    pk, t0k, durk, depk, nink, nigk, nirk, nngk, nflk, slk, div_k = res_pk
                    bls_div_ks[idx] = int(div_k)
                    rec["bls_divisor_k"] = int(div_k)
                    rec["bls_period_d"] = float(pk)
                    rec["bls_t0_bjd_tdb"] = float(t0k)
                    rec["bls_dur_d"] = float(durk)
                    rec["bls_depth_mmag"] = float(depk * 1000.0)
                    rec["bls_n_in"] = int(nink)
                    rec["bls_n_in_g"] = int(nigk)
                    rec["bls_n_in_r"] = int(nirk)
                    rec["bls_n_nights"] = int(nngk)
                    rec["bls_n_flat_core"] = int(nflk)
                    rec["bls_snr_lono"] = float(slk)

        print(f"  [P/k] checked {len(pk_cache):,} hosts in {time.monotonic() - t_p1:.1f}s", flush=True)

        # Pass 1b: Trap #18 exact zero-flat-core permutation null test across flat-core-clean P >= 1.025 d, ng <= 4 sparse triggers.
        t18_tasks: dict[str, tuple[str, float, float, float, int]] = {}
        t18_row_map: dict[str, list[int]] = {}
        for idx, rec in enumerate(records):
            sid = str(rec["source_id"])
            bp = _to_f(rec.get("bls_period_d"))
            bdur = _to_f(rec.get("bls_dur_d"))
            blono = _to_f(rec.get("bls_snr_lono"))
            bng = int(_to_f(rec.get("bls_n_nights"))) if math.isfinite(_to_f(rec.get("bls_n_nights"))) else 0
            bfl = int(_to_f(rec.get("bls_n_flat_core"))) if math.isfinite(_to_f(rec.get("bls_n_flat_core"))) else 0
            ra, dec = _to_f(rec.get("ra")), _to_f(rec.get("dec"))
            if bp >= 1.025 and 3 <= bng <= 4 and bfl == 0 and blono >= 7.5 and math.isfinite(ra) and math.isfinite(dec):
                t18_tasks.setdefault(sid, (sid, ra, dec, bdur if math.isfinite(bdur) else 0.04, bng))
                t18_row_map.setdefault(sid, []).append(idx)

        if t18_tasks:
            t_t18 = time.monotonic()
            n_w = max(1, min(24, (os.cpu_count() or 4) // 2))
            print(f"  [Trap #18] Running 1,000-trial null test on {len(t18_tasks):,} flat-core-clean sparse hosts ({n_w} workers)...", flush=True)
            with ProcessPoolExecutor(max_workers=n_w) as pool:
                for sid, pfap, phits in pool.map(_run_t18_worker, list(t18_tasks.values()), chunksize=4):
                    t18_cache[sid] = (pfap, phits)
                    for r_idx in t18_row_map[sid]:
                        bls_perm_faps[r_idx] = float(pfap)
                        bls_perm_hits[r_idx] = int(phits)
                        records[r_idx]["bls_perm_fap"] = float(pfap)
            print(f"  [Trap #18] DONE {len(t18_cache):,} hosts in {time.monotonic() - t_t18:.1f}s", flush=True)

    # Pass 2: compute companion radius R_p (R_Jup) & run final strictly blind classification.
    rp_vals, rp_regs, g3_flags = [], [], []
    bkts, clss, rsns = [], [], []
    bp_out, bt0_out, bdur_out, bdep_out, bnin_out, bnig_out, bnir_out, bnng_out, bnfl_out, blono_out = (
        [], [], [], [], [], [], [], [], [], []
    )
    for rec in records:
        cid = _clean_s(rec.get("gaia_candidate_id"))
        is_troi = cid.startswith("Gaia-TROI")
        f_dep = _to_f(rec.get("forced_depth_mmag"))
        f_snr = _to_f(rec.get("forced_snr"))
        g_dep = _to_f(rec.get("gaia_depth_mmag"))
        b_dep = _to_f(rec.get("bls_depth_mmag"))
        if is_troi and math.isfinite(f_dep) and f_dep > 0.0 and math.isfinite(f_snr) and f_snr >= 3.5:
            dep_for_rp = f_dep
        elif math.isfinite(g_dep) and g_dep > 0.0:
            dep_for_rp = g_dep
        elif is_troi and math.isfinite(b_dep) and b_dep > 0.0:
            dep_for_rp = b_dep
        else:
            dep_for_rp = float("nan")
        rp_rj, rp_reg = compute_companion_radius_rjup(rec.get("r_star_rsun"), dep_for_rp)
        rec["rp_est_rjup"] = rp_rj
        rec["rp_regime"] = rp_reg
        rp_vals.append(rp_rj)
        rp_regs.append(rp_reg)

        is_g3_spur = bool(_clean_s(rec.get("gaia_confirmed_id")) and "SPURIOUS" in _clean_s(rec.get("comments")).upper())
        g3_flags.append(is_g3_spur)

        b, c, r = classify_dr4_exo_candidate(rec)
        bkts.append(b)
        clss.append(c)
        rsns.append(r)
        bp_out.append(_to_f(rec.get("bls_period_d")))
        bt0_out.append(_to_f(rec.get("bls_t0_bjd_tdb")))
        bdur_out.append(_to_f(rec.get("bls_dur_d")))
        bdep_out.append(_to_f(rec.get("bls_depth_mmag")))
        bnin_out.append(rec.get("bls_n_in"))
        bnig_out.append(rec.get("bls_n_in_g"))
        bnir_out.append(rec.get("bls_n_in_r"))
        bnng_out.append(rec.get("bls_n_nights"))
        bnfl_out.append(rec.get("bls_n_flat_core"))
        blono_out.append(_to_f(rec.get("bls_snr_lono")))

    df["bls_period_d"] = bp_out
    df["bls_t0_bjd_tdb"] = bt0_out
    df["bls_dur_d"] = bdur_out
    df["bls_depth_mmag"] = bdep_out
    df["bls_n_in"] = bnin_out
    df["bls_n_in_g"] = bnig_out
    df["bls_n_in_r"] = bnir_out
    df["bls_n_nights"] = bnng_out
    df["bls_n_flat_core"] = bnfl_out
    df["bls_snr_lono"] = blono_out

    add_df = pd.DataFrame({
        "rp_est_rjup": rp_vals,
        "rp_regime": rp_regs,
        "is_confirmed_host_with_dr4_spurious_astrometry": g3_flags,
        "bls_divisor_k": bls_div_ks,
        "bls_perm_fap": bls_perm_faps,
        "bls_perm_hits_200": bls_perm_hits,
        "bls_perm_hits_1000": bls_perm_hits,
        "final_bucket": bkts,
        "blind_class": clss,
        "decision_reason": rsns,
    }, index=df.index)
    df = pd.concat([df, add_df], axis=1)
    # Attach external NASA Exoplanet Archive (toi + pscomppars) disposition provenance strictly AFTER blind classification.
    df_nasa = _match_nasa_exoarchive(df, max_sep_arcsec=4.0)
    df = pd.concat([df, df_nasa], axis=1)
    df.to_csv(MASTER_CSV, index=False)

    # Export compact Git-tracked 9,595-row decisions & provenance ledger for offline auditability.
    ledger_cols = [
        "source_id", "gaia_candidate_id", "cand_prefix", "phot_g_mean_mag", "dec",
        "vsx_provenance", "vsx_type", "nasa_ps_planet_name", "nasa_toi_id", "nasa_tfopwg_disp",
        "ext_benchmark_group", "ext_period_ratio_gaia", "forced_snr", "forced_lono_snr",
        "forced_depth_mmag", "rp_est_rjup", "blind_class", "final_bucket", "decision_reason",
    ]
    df[[c for c in ledger_cols if c in df.columns]].to_csv(LEDGER_CSV, index=False)

    df_val = df[df["final_bucket"] == BUCKET_VALIDATED_EXOPLANET].sort_values(
        ["forced_lono_snr", "forced_snr"], ascending=[False, False]
    ).reset_index(drop=True)
    df_val.to_csv(VALIDATED_CSV, index=False)

    df_mim = df[df["final_bucket"].isin([BUCKET_EB_TRIPLE_OR_MIMIC, BUCKET_GAIA_REJ_ALIAS_OR_HALO])].reset_index(drop=True)
    df_mim.to_csv(MIMICS_CSV, index=False)

    # Counts & Double Blind Benchmark (idempotent from final DataFrame columns).
    n_pk_resolved = int((pd.to_numeric(df["bls_divisor_k"], errors="coerce").fillna(1) > 1).sum())
    tested_fap_series = pd.to_numeric(df["bls_perm_fap"], errors="coerce").dropna()
    n_trap18_tested = int(len(tested_fap_series))
    bucket_counts = {b: int((df["final_bucket"] == b).sum()) for b in ALL_BUCKETS}
    assert sum(bucket_counts.values()) == n_tot
    class_counts = {str(k): int(v) for k, v in df["blind_class"].value_counts().items()}

    by_prefix = {
        pref: {b: int(((df["cand_prefix"] == pref) & (df["final_bucket"] == b)).sum()) for b in ALL_BUCKETS}
        for pref in ("Gaia-ASOI", "Gaia-TROI", "Gaia-RVOI")
    }

    # Positive controls: Gaia-1..14 & known_system
    conf = df[df["gaia_confirmed_id"].fillna("").astype(str).str.strip().ne("")].copy()
    conf_records = [
        {
            "gaia_confirmed_id": _clean_s(r["gaia_confirmed_id"]),
            "gaia_candidate_id": _clean_s(r["gaia_candidate_id"]),
            "source_id": str(r["source_id"]),
            "gmag": round(_to_f(r["phot_g_mean_mag"]), 2) if math.isfinite(_to_f(r["phot_g_mean_mag"])) else None,
            "dec": round(_to_f(r["dec"]), 2) if math.isfinite(_to_f(r["dec"])) else None,
            "comments": _clean_s(r["comments"]),
            "gaia_depth_mmag": round(_to_f(r["gaia_depth_mmag"]), 2) if math.isfinite(_to_f(r["gaia_depth_mmag"])) else None,
            "forced_depth_mmag": round(_to_f(r["forced_depth_mmag"]), 2) if math.isfinite(_to_f(r["forced_depth_mmag"])) else None,
            "forced_snr": round(_to_f(r["forced_snr"]), 2) if math.isfinite(_to_f(r["forced_snr"])) else None,
            "forced_lono_snr": round(_to_f(r["forced_lono_snr"]), 2) if math.isfinite(_to_f(r["forced_lono_snr"])) else None,
            "rp_est_rjup": round(_to_f(r["rp_est_rjup"]), 2) if math.isfinite(_to_f(r["rp_est_rjup"])) else None,
            "final_bucket": str(r["final_bucket"]),
            "blind_class": str(r["blind_class"]),
            "decision_reason": str(r["decision_reason"]),
        }
        for _, r in conf.sort_values("gaia_confirmed_id").iterrows()
    ]

    known_ztf = df[
        df["known_system"].fillna("").astype(str).str.strip().ne("")
        & (pd.to_numeric(df["dec"], errors="coerce") > -28.0)
        & (pd.to_numeric(df["phot_g_mean_mag"], errors="coerce") >= 12.6)
        & (pd.to_numeric(df["n_ztf_tot"], errors="coerce").fillna(0) >= 40)
        & (df["halo_class"].fillna("CLEAN") == "CLEAN")
    ]
    known_troi = known_ztf[known_ztf["cand_prefix"] == "Gaia-TROI"]
    known_troi_non_rej = known_troi[known_troi["blind_class"] != "BLIND_FP_DR4_COMMENT_VETO"]
    known_troi_conf = int((known_troi_non_rej["final_bucket"] == BUCKET_VALIDATED_EXOPLANET).sum())
    known_troi_eb = int((known_troi_non_rej["final_bucket"] == BUCKET_EB_TRIPLE_OR_MIMIC).sum())
    known_troi_meas = known_troi_conf + known_troi_eb
    known_troi_spec = round(100.0 * known_troi_conf / max(known_troi_meas, 1), 1) if known_troi_meas else None

    # External NASA Exoplanet Archive stratified benchmark (EXCLUDING TESS FP such as TOI-4000.01!).
    kt_conf_ext = known_troi_non_rej[known_troi_non_rej["ext_benchmark_group"] == "CONFIRMED_EXOPLANET"]
    nasa_conf_non_eb = int((kt_conf_ext["final_bucket"] == BUCKET_VALIDATED_EXOPLANET).sum())
    nasa_conf_eb = int((kt_conf_ext["final_bucket"] == BUCKET_EB_TRIPLE_OR_MIMIC).sum())
    nasa_conf_meas = nasa_conf_non_eb + nasa_conf_eb

    kt_pc_ext = known_troi_non_rej[known_troi_non_rej["ext_benchmark_group"] == "TESS_CANDIDATE_PC"]
    nasa_pc_non_eb = int((kt_pc_ext["final_bucket"] == BUCKET_VALIDATED_EXOPLANET).sum())
    nasa_pc_eb = int((kt_pc_ext["final_bucket"] == BUCKET_EB_TRIPLE_OR_MIMIC).sum())
    nasa_pc_meas = nasa_pc_non_eb + nasa_pc_eb

    nasa_fp_trois = df[(df["cand_prefix"] == "Gaia-TROI") & (df["ext_benchmark_group"] == "TESS_FALSE_POSITIVE_FP")]
    pr_arr = pd.to_numeric(df["ext_period_ratio_gaia"], errors="coerce")
    m_pr_bad = (df["cand_prefix"] == "Gaia-TROI") & pr_arr.notna() & (np.abs(pr_arr - 1.0) > 0.05)
    n_pr_mismatch = int(m_pr_bad.sum())
    pr_mismatch_rows = [
        {
            "gaia_candidate_id": _clean_s(r["gaia_candidate_id"]),
            "nasa_toi_id": _clean_s(r["nasa_toi_id"]),
            "nasa_ps_planet_name": _clean_s(r["nasa_ps_planet_name"]),
            "nasa_tfopwg_disp": _clean_s(r["nasa_tfopwg_disp"]),
            "transit_period_d": round(_to_f(r["transit_period_d"]), 5) if math.isfinite(_to_f(r["transit_period_d"])) else None,
            "nasa_ps_period_d": round(_to_f(r["nasa_ps_period_d"]), 5) if math.isfinite(_to_f(r["nasa_ps_period_d"])) else None,
            "ext_period_ratio_gaia": round(_to_f(r["ext_period_ratio_gaia"]), 4) if math.isfinite(_to_f(r["ext_period_ratio_gaia"])) else None,
            "blind_class": _clean_s(r["blind_class"]),
        }
        for _, r in df[m_pr_bad].iterrows()
    ]

    # Negative controls: VSX independent EA/EB/EW/E eclipsers (ZTF-visible, clean halo) + Wilson 95% CI.
    vsx_pool = df[
        (df["vsx_provenance"].fillna("").astype(str) == "VSX_INDEPENDENT")
        & (pd.to_numeric(df["dec"], errors="coerce") > -28.0)
        & (pd.to_numeric(df["phot_g_mean_mag"], errors="coerce") >= 12.6)
        & (pd.to_numeric(df["n_ztf_tot"], errors="coerce").fillna(0) >= 40)
        & (df["halo_class"].fillna("CLEAN") == "CLEAN")
    ]
    m_ecl = vsx_pool["vsx_type"].fillna("").astype(str).apply(lambda s: bool(ECL_RE.search(s)))
    vsx_ecl = vsx_pool[m_ecl]
    n_vsx_ecl = int(len(vsx_ecl))
    n_vsx_ecl_caught = int(vsx_ecl["final_bucket"].isin([BUCKET_EB_TRIPLE_OR_MIMIC, BUCKET_GAIA_REJ_ALIAS_OR_HALO]).sum())
    wilson_lo, wilson_hi = None, None
    if n_vsx_ecl > 0:
        z = 1.959964
        phat = n_vsx_ecl_caught / n_vsx_ecl
        denom = 1.0 + (z * z) / n_vsx_ecl
        center = (phat + (z * z) / (2.0 * n_vsx_ecl)) / denom
        half = (z * math.sqrt((phat * (1.0 - phat) + (z * z) / (4.0 * n_vsx_ecl)) / n_vsx_ecl)) / denom
        wilson_lo = round(100.0 * max(0.0, center - half), 1)
        wilson_hi = round(100.0 * min(1.0, center + half), 1)

    # Stratified Bucket 1 breakdown (truly unlisted NOT_IN_VSX vs already-known EP vs VSX ROT).
    val_known_mask = (
        df_val["known_system"].fillna("").astype(str).str.strip().ne("")
        | df_val["gaia_confirmed_id"].fillna("").astype(str).str.strip().ne("")
        | df_val["vsx_type"].fillna("").astype(str).str.strip().eq("EP")
    )
    val_rot_mask = (~val_known_mask) & df_val["vsx_type"].fillna("").astype(str).str.contains("ROT", na=False)
    new_troi = df_val[
        (~val_known_mask)
        & (~val_rot_mask)
        & df_val["vsx_provenance"].fillna("").astype(str).eq("NOT_IN_VSX")
    ].sort_values("forced_lono_snr", ascending=False)
    new_troi_strong_1p8 = new_troi[
        (new_troi["blind_class"] == "BLIND_ZTF_STRONG_PLANETARY_TRANSIT_TROI")
    ]

    top_new_troi = [
        {
            "gaia_candidate_id": _clean_s(r["gaia_candidate_id"]),
            "source_id": str(r["source_id"]),
            "gmag": round(_to_f(r["phot_g_mean_mag"]), 2),
            "transit_period_d": round(_to_f(r["forced_eff_period_d"]), 5) if math.isfinite(_to_f(r["forced_eff_period_d"])) else (round(_to_f(r["transit_period_d"]), 5) if math.isfinite(_to_f(r["transit_period_d"])) else (round(_to_f(r["bls_period_d"]), 5) if math.isfinite(_to_f(r["bls_period_d"])) else None)),
            "gaia_depth_mmag": round(_to_f(r["gaia_depth_mmag"]), 2) if math.isfinite(_to_f(r["gaia_depth_mmag"])) else None,
            "forced_depth_mmag": round(_to_f(r["forced_depth_mmag"]), 2) if math.isfinite(_to_f(r["forced_depth_mmag"])) else None,
            "r_star_rsun": round(_to_f(r["r_star_rsun"]), 3) if math.isfinite(_to_f(r["r_star_rsun"])) else None,
            "r_star_source": _clean_s(r["r_star_source"]),
            "rp_est_rjup": round(_to_f(r["rp_est_rjup"]), 2) if math.isfinite(_to_f(r["rp_est_rjup"])) else None,
            "rp_regime": _clean_s(r["rp_regime"]),
            "forced_snr": round(_to_f(r["forced_snr"]), 2) if math.isfinite(_to_f(r["forced_snr"])) else None,
            "forced_lono_snr": round(_to_f(r["forced_lono_snr"]), 2) if math.isfinite(_to_f(r["forced_lono_snr"])) else None,
            "forced_n_nights": int(_to_f(r["forced_n_nights"])) if math.isfinite(_to_f(r["forced_n_nights"])) else 0,
            "vsx_provenance": _clean_s(r["vsx_provenance"]),
            "vsx_name": _clean_s(r["vsx_name"]),
            "vsx_type": _clean_s(r["vsx_type"]),
            "blind_class": str(r["blind_class"]),
        }
        for _, r in new_troi.head(35).iterrows()
    ]

    # Track Gaia-DR4 0.5x half-period rescues (e.g., TOI-5661 b!).
    rescued_2x_df = df[df["forced_period_2x_rescued"].astype(str).str.lower().isin(["true", "1", "1.0"])]
    rescued_2x_list = [
        {
            "gaia_candidate_id": _clean_s(r["gaia_candidate_id"]),
            "known_system": _clean_s(r["known_system"]),
            "p_gaia_d": round(_to_f(r["transit_period_d"]), 5) if math.isfinite(_to_f(r["transit_period_d"])) else None,
            "p_2x_ztf_d": round(_to_f(r["forced_eff_period_d"]), 5) if math.isfinite(_to_f(r["forced_eff_period_d"])) else None,
            "forced_depth_mmag": round(_to_f(r["forced_depth_mmag"]), 2) if math.isfinite(_to_f(r["forced_depth_mmag"])) else None,
            "forced_lono_snr": round(_to_f(r["forced_lono_snr"]), 2) if math.isfinite(_to_f(r["forced_lono_snr"])) else None,
            "blind_class": str(r["blind_class"]),
        }
        for _, r in rescued_2x_df.iterrows()
    ]

    p1 = json.loads(PHASE1_JSON.read_text(encoding="utf-8")) if PHASE1_JSON.exists() else {}
    n_dr4_veb_hosts_allsky = int(df.loc[df["in_dr4_vari_eb"].astype(str).str.lower().isin(["true", "1", "1.0"]), "source_id"].nunique())
    n_quiet_pl_13mj = int((df["blind_class"] == "BLIND_ZTF_QUIET_PLANETARY_MASS_ORBIT_LE_13MJUP").sum())
    n_quiet_bd = int((df["blind_class"] == "BLIND_ZTF_QUIET_BD_OR_SUPERJUP_ORBIT_13_84MJUP").sum())
    n_troi_strong = int((df_val["blind_class"] == "BLIND_ZTF_STRONG_PLANETARY_TRANSIT_TROI").sum())
    n_troi_cand_infl = int(df_val["blind_class"].isin(["BLIND_ZTF_CANDIDATE_OR_INFLATED_TRANSIT_TROI", "BLIND_ZTF_SOLVED_EPHEM_TROI"]).sum())

    summary = {
        "n_candidate_rows": int(n_tot),
        "n_unique_hosts": int(df["source_id"].nunique()),
        "n_multi_entry_hosts": int(df.loc[df["is_multi_entry_host"], "source_id"].nunique()),
        "n_ztf_ge40_rows": int((pd.to_numeric(df["n_ztf_tot"], errors="coerce").fillna(0) >= 40).sum()),
        "n_ztf_ge40_unique_hosts": int(p1.get("n_ztf_ge40_epochs", 0)),
        "bucket_counts": bucket_counts,
        "by_prefix": by_prefix,
        "class_counts": class_counts,
        "n_trap19_comment_vetoed": int((df["blind_class"] == "BLIND_FP_DR4_COMMENT_VETO").sum()),
        "n_trap19_troi_rejected": int(((df["cand_prefix"] == "Gaia-TROI") & (df["blind_class"] == "BLIND_FP_DR4_COMMENT_VETO")).sum()),
        "n_trap19_vari_eb_rows": int((df["blind_class"] == "BLIND_DR4_VARI_EB_OVERLAP").sum()),
        "n_trap19_vari_eb_unique_hosts_allsky": n_dr4_veb_hosts_allsky,
        "n_trap16_hier_triples": int((df["blind_class"] == "BLIND_ASOI_RVOI_INCOMPATIBLE_EB_OR_PSF_BLEND").sum()),
        "n_pk_resolved": int(n_pk_resolved),
        "n_trap18_tested": int(n_trap18_tested),
        "n_trap18_rejected": int((df["blind_class"] == "BLIND_FP_CHANCE_DIP_ALIGNMENT").sum()),
        "trap18_median_perm_fap": round(float(np.median(tested_fap_series)), 3) if n_trap18_tested else None,
        "n_validated_total": int(len(df_val)),
        "n_ztf_detected_troi_total": int(len(df_val)),
        "n_ztf_detected_strong_planetary_troi": n_troi_strong,
        "n_ztf_detected_candidate_or_inflated_troi": n_troi_cand_infl,
        "n_ztf_detected_known_exoplanets": int(val_known_mask.sum()),
        "n_ztf_detected_vsx_rot_host": int(val_rot_mask.sum()),
        "n_validated_new_troi": int(len(new_troi)),
        "n_ztf_detected_unlisted_new_troi": int(len(new_troi)),
        "n_ztf_detected_unlisted_strong_le_1p8rj": int(len(new_troi_strong_1p8)),
        "n_validated_unlisted_vsx": int((df_val["vsx_provenance"].astype(str) == "NOT_IN_VSX").sum()),
        "n_ztf_quiet_planetary_mass_asoi_le_13mjup": n_quiet_pl_13mj,
        "n_ztf_quiet_bd_superjup_asoi_13_84mjup": n_quiet_bd,
        "n_forced_2x_period_rescued": int(len(rescued_2x_list)),
        "forced_2x_period_rescued": rescued_2x_list,
        "n_ext_period_ratio_mismatch": n_pr_mismatch,
        "ext_period_ratio_mismatches": pr_mismatch_rows,
        "nasa_fp_troi_ids": nasa_fp_trois["gaia_candidate_id"].astype(str).tolist(),
        "double_blind_benchmark": {
            "known_ztf_total": int(len(known_ztf)),
            "known_troi_total": int(len(known_troi)),
            "known_troi_non_rejected": int(len(known_troi_non_rej)),
            "known_troi_ztf_measurable": known_troi_meas,
            "known_troi_ztf_confirmed": known_troi_conf,
            "known_troi_flagged_eb": known_troi_eb,
            "known_troi_non_eb_specificity_pct": known_troi_spec,
            "nasa_confirmed_measurable": nasa_conf_meas,
            "nasa_confirmed_non_eb": nasa_conf_non_eb,
            "nasa_confirmed_flagged_eb": nasa_conf_eb,
            "nasa_pc_measurable": nasa_pc_meas,
            "nasa_pc_non_eb": nasa_pc_non_eb,
            "nasa_pc_flagged_eb": nasa_pc_eb,
            "nasa_fp_trois_count": int(len(nasa_fp_trois)),
            "vsx_indep_eclipsers_total": n_vsx_ecl,
            "vsx_indep_eclipsers_caught_eb_or_rej": n_vsx_ecl_caught,
            "vsx_indep_eclipsers_caught_pct": round(100.0 * n_vsx_ecl_caught / max(n_vsx_ecl, 1), 1) if n_vsx_ecl else None,
            "vsx_indep_eclipsers_wilson95_pct": [wilson_lo, wilson_hi] if wilson_lo is not None else None,
            "dr4_vari_eb_allsky_unique_hosts": n_dr4_veb_hosts_allsky,
        },
        "gaia_confirmed_14": conf_records,
        "top_new_validated_troi": top_new_troi,
    }
    SUMMARY_JSON.write_text(json.dumps(sanitize_json(summary), indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print("Color #20 Phase 2 COMPLETE:")
    print(f"  Buckets (N={n_tot:,} rows / {summary['n_unique_hosts']:,} hosts): {bucket_counts}")
    print(f"  Trap #19: comments={summary['n_trap19_comment_vetoed']} (TROI REJECTED={summary['n_trap19_troi_rejected']}), vari_eb={summary['n_trap19_vari_eb_rows']} (all-sky unique={n_dr4_veb_hosts_allsky})")
    print(f"  Trap #16 incompat. EB/blend={summary['n_trap16_hier_triples']} | P/k={n_pk_resolved} | Trap #18={summary['n_trap18_rejected']}/{n_trap18_tested}")
    print(f"  Bucket 1 ZTF-detected TROIs={len(df_val)} (strong={n_troi_strong}, cand/infl={n_troi_cand_infl}, known={int(val_known_mask.sum())}, VSX_ROT={int(val_rot_mask.sum())}, truly unlisted NOT_IN_VSX={len(new_troi)}, strong<=1.8RJ={len(new_troi_strong_1p8)})")
    print(f"  Bucket 2 ZTF-quiet ASOI/RVOI: <=13 MJup={n_quiet_pl_13mj}, 13-84 MJup={n_quiet_bd}")
    print(f"  2x Gaia half-period rescued={len(rescued_2x_list)}: {rescued_2x_list}")
    print(f"  Double Blind: known TROI ZTF-detected={known_troi_conf}/{known_troi_meas} non-EB ({known_troi_spec}%, EB-flagged={known_troi_eb}), VSX EBs={n_vsx_ecl_caught}/{n_vsx_ecl} (Wilson 95%: {wilson_lo}-{wilson_hi}%)")


if __name__ == "__main__":
    main()
