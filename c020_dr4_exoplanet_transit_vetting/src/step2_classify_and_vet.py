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

from dr4_exo_math import (
    ALL_BUCKETS,
    BUCKET_EB_TRIPLE_OR_MIMIC,
    BUCKET_GAIA_REJ_ALIAS_OR_HALO,
    BUCKET_SOUTH_LOWZTF_OR_BRIGHT,
    BUCKET_UNRESOLVED_CAND,
    BUCKET_VALIDATED_EXOPLANET,
    SAFE_NA_VALUES,
    classify_dr4_exo_candidate,
    compute_longp_permutation_fap,
    mjd_to_bjd_tdb,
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
    t_bjd = mjd_to_bjd_tdb(np.concatenate(tp), ra_deg, dec_deg)
    y = np.concatenate(yp)
    e = np.concatenate(ep)
    g = np.concatenate(gp)
    r = np.concatenate(rp)
    order = np.argsort(t_bjd)
    return t_bjd[order], y[order], e[order], g[order], r[order]


def main() -> None:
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

    # Pass 1: P/k submultiple refinement & Trap #18 sparse null test on BLS-triggered rows.
    for idx, rec in enumerate(records):
        sid = str(rec["source_id"])
        bp = _to_f(rec.get("bls_period_d"))
        bt0 = _to_f(rec.get("bls_t0_bjd_tdb"))
        bdur = _to_f(rec.get("bls_dur_d"))
        bdep = _to_f(rec.get("bls_depth_mmag"))
        blono = _to_f(rec.get("bls_snr_lono"))
        bng = int(_to_f(rec.get("bls_n_nights"))) if math.isfinite(_to_f(rec.get("bls_n_nights"))) else 0
        ra, dec = _to_f(rec.get("ra")), _to_f(rec.get("dec"))
        if not (math.isfinite(bp) and bp > 0.0 and math.isfinite(blono) and blono >= 7.0 and math.isfinite(ra) and math.isfinite(dec)):
            continue
        if (bdep >= 50.0 and blono >= 9.0) or (bng <= 4 and bp >= 1.025 and blono >= 7.5):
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
                n_pk_resolved += 1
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
                bp, bdur, bng = float(pk), float(durk), int(nngk)

            # Trap #18 on sparse long-period BLS triggers.
            if bp >= 1.025 and bng <= 4 and blono >= 7.5:
                if sid not in t18_cache:
                    loaded = _load_ztf_bjd(sid, ra, dec)
                    if loaded is not None:
                        t, y, dy, _g, _r = loaded
                        sig_hom = max(float(np.median(dy)), 0.005)
                        t18_cache[sid] = compute_longp_permutation_fap(
                            t, y, dy, sig_hom, max(bdur, 0.02), bng, n_trials=200, seed=42, p_min=1.025, p_max=30.0
                        )
                    else:
                        t18_cache[sid] = (0.0, 0)
                pfap, phits = t18_cache[sid]
                n_trap18_tested += 1
                bls_perm_faps[idx] = float(pfap)
                bls_perm_hits[idx] = int(phits)
                rec["bls_perm_fap"] = float(pfap)

    # Pass 2: final strictly blind classification.
    bkts, clss, rsns = [], [], []
    bp_out, bt0_out, bdur_out, bdep_out, bnin_out, bnig_out, bnir_out, bnng_out, bnfl_out, blono_out = (
        [], [], [], [], [], [], [], [], [], []
    )
    for rec in records:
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
        "bls_divisor_k": bls_div_ks,
        "bls_perm_fap": bls_perm_faps,
        "bls_perm_hits_200": bls_perm_hits,
        "final_bucket": bkts,
        "blind_class": clss,
        "decision_reason": rsns,
    }, index=df.index)
    df = pd.concat([df, add_df], axis=1)
    df.to_csv(MASTER_CSV, index=False)

    df_val = df[df["final_bucket"] == BUCKET_VALIDATED_EXOPLANET].sort_values(["cand_prefix", "forced_lono_snr", "m2"], ascending=[False, False, True]).reset_index(drop=True)
    df_val.to_csv(VALIDATED_CSV, index=False)

    df_mim = df[df["final_bucket"].isin([BUCKET_EB_TRIPLE_OR_MIMIC, BUCKET_GAIA_REJ_ALIAS_OR_HALO])].reset_index(drop=True)
    df_mim.to_csv(MIMICS_CSV, index=False)

    # Counts & Double Blind Benchmark.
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
            "gaia_depth_mmag": round(_to_f(r["gaia_depth_mmag"]), 2) if math.isfinite(_to_f(r["gaia_depth_mmag"])) else None,
            "forced_depth_mmag": round(_to_f(r["forced_depth_mmag"]), 2) if math.isfinite(_to_f(r["forced_depth_mmag"])) else None,
            "forced_snr": round(_to_f(r["forced_snr"]), 2) if math.isfinite(_to_f(r["forced_snr"])) else None,
            "forced_lono_snr": round(_to_f(r["forced_lono_snr"]), 2) if math.isfinite(_to_f(r["forced_lono_snr"])) else None,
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
    known_troi_conf = int((known_troi["blind_class"] == "BLIND_ZTF_TRANSIT_CONFIRMED_TROI").sum())
    known_troi_eb = int((known_troi["final_bucket"] == BUCKET_EB_TRIPLE_OR_MIMIC).sum())

    # Negative controls: VSX independent EA/EB/EW/E eclipsers (ZTF-visible, clean halo).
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

    # Top newly validated unvetted TROI & ASOI rows.
    new_troi = df_val[
        (df_val["cand_prefix"] == "Gaia-TROI")
        & df_val["known_system"].fillna("").astype(str).str.strip().eq("")
        & df_val["gaia_confirmed_id"].fillna("").astype(str).str.strip().eq("")
    ].sort_values("forced_lono_snr", ascending=False)
    top_new_troi = [
        {
            "gaia_candidate_id": _clean_s(r["gaia_candidate_id"]),
            "source_id": str(r["source_id"]),
            "gmag": round(_to_f(r["phot_g_mean_mag"]), 2),
            "transit_period_d": round(_to_f(r["transit_period_d"]), 5) if math.isfinite(_to_f(r["transit_period_d"])) else (round(_to_f(r["bls_period_d"]), 5) if math.isfinite(_to_f(r["bls_period_d"])) else None),
            "gaia_depth_mmag": round(_to_f(r["gaia_depth_mmag"]), 2) if math.isfinite(_to_f(r["gaia_depth_mmag"])) else None,
            "forced_depth_mmag": round(_to_f(r["forced_depth_mmag"]), 2) if math.isfinite(_to_f(r["forced_depth_mmag"])) else None,
            "forced_snr": round(_to_f(r["forced_snr"]), 2) if math.isfinite(_to_f(r["forced_snr"])) else None,
            "forced_lono_snr": round(_to_f(r["forced_lono_snr"]), 2) if math.isfinite(_to_f(r["forced_lono_snr"])) else None,
            "forced_n_nights": int(_to_f(r["forced_n_nights"])) if math.isfinite(_to_f(r["forced_n_nights"])) else 0,
            "vsx_provenance": _clean_s(r["vsx_provenance"]),
            "vsx_name": _clean_s(r["vsx_name"]),
            "vsx_type": _clean_s(r["vsx_type"]),
            "blind_class": str(r["blind_class"]),
        }
        for _, r in new_troi.head(20).iterrows()
    ]

    p1 = json.loads(PHASE1_JSON.read_text(encoding="utf-8")) if PHASE1_JSON.exists() else {}
    tested_faps = [v for v in bls_perm_faps if math.isfinite(v)]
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
        "n_trap16_hier_triples": int((df["blind_class"] == "BLIND_ASOI_RVOI_HIERARCHICAL_TRIPLE_EB").sum()),
        "n_pk_resolved": int(n_pk_resolved),
        "n_trap18_tested": int(n_trap18_tested),
        "n_trap18_rejected": int((df["blind_class"] == "BLIND_FP_CHANCE_DIP_ALIGNMENT").sum()),
        "trap18_median_perm_fap": round(float(np.median(tested_faps)), 3) if tested_faps else None,
        "n_validated_total": int(len(df_val)),
        "n_validated_new_troi": int(len(new_troi)),
        "n_validated_unlisted_vsx": int((df_val["vsx_provenance"].astype(str) != "VSX_INDEPENDENT").sum()),
        "double_blind_benchmark": {
            "known_ztf_total": int(len(known_ztf)),
            "known_troi_total": int(len(known_troi)),
            "known_troi_ztf_confirmed": known_troi_conf,
            "known_troi_flagged_eb": known_troi_eb,
            "vsx_indep_eclipsers_total": n_vsx_ecl,
            "vsx_indep_eclipsers_caught_eb_or_rej": n_vsx_ecl_caught,
            "vsx_indep_eclipsers_caught_pct": round(100.0 * n_vsx_ecl_caught / max(n_vsx_ecl, 1), 1) if n_vsx_ecl else None,
        },
        "gaia_confirmed_14": conf_records,
        "top_new_validated_troi": top_new_troi,
    }
    SUMMARY_JSON.write_text(json.dumps(sanitize_json(summary), indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print("Color #20 Phase 2 COMPLETE:")
    print(f"  Buckets (N={n_tot:,} rows / {summary['n_unique_hosts']:,} hosts): {bucket_counts}")
    print(f"  Trap #19: comments={summary['n_trap19_comment_vetoed']} (TROI REJECTED={summary['n_trap19_troi_rejected']}), vari_eb={summary['n_trap19_vari_eb_rows']}")
    print(f"  Trap #16 hier. triples={summary['n_trap16_hier_triples']} | P/k={n_pk_resolved} | Trap #18={summary['n_trap18_rejected']}/{n_trap18_tested}")
    print(f"  Validated new TROI={summary['n_validated_new_troi']} | Validated total={summary['n_validated_total']}")
    print(f"  Double Blind: known TROI conf={known_troi_conf}/{len(known_troi)}, VSX EBs caught={n_vsx_ecl_caught}/{n_vsx_ecl}")


if __name__ == "__main__":
    main()
