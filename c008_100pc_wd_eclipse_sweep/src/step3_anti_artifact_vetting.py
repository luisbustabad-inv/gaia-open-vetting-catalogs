"""Step 3 (Color #8): Per-OID anti-artifact vetting, 30" bright-halo check, and VSX cross-match.

Re-audits all 1,619 raw non-flat candidates from the 11,391-WD overnight ZTF DR sweep
using:
1. Per-OID quiescent median subtraction (eliminating ZTF inter-OID zero-point offsets).
2. Strict 5-sigma photometric dip and outburst significance gates.
3. Diurnal-alias rejection up to 8 c/d (tighter window for harmonics 5..8 c/d).
4. Dual-band (``zg`` / ``zr``) confirmation with 1/2-day sidereal beat-alias agreement
   and stricter single-band purity gates.
5. 500-trial cadence-preserving Rayleigh Monte Carlo verification for narrow eclipses.
6. ESA Gaia DR3 optical neighbor & Sirius-like bright-star halo glare vetting (<= 30").
7. Harvard VizieR AAVSO VSX (``B/vsx/vsx``) cross-match at J2000 (<= 5.0").

Outputs:
- ``data/processed/phase3_oid_audit_1619.csv``
- ``data/raw/gaia_neighbors_30arcsec_clean.csv``
- ``data/raw/vsx_clean_cands.csv``
- ``data/processed/color8_100pc_wd_master.csv`` (11,391 rows)
- ``data/processed/color8_confirmed_variables_and_eclipsers.csv``
- ``reports/color8_phase3_summary.json``
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
import io
import json
from pathlib import Path
import sys
import time
from typing import Any

import numpy as np
import pandas as pd
import requests

C8_DIR = Path(__file__).resolve().parents[1]
REPO_ROOT = C8_DIR.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from c008_100pc_wd_eclipse_sweep.src.wd_eclipse_math import (
    FINAL_ECLIPSING_OR_DIPPER,
    FINAL_ERUPTIVE_OR_IRREG_WD,
    FINAL_FP_OID_OR_NOISE,
    FINAL_PERIODIC_WD,
    _periods_agree,
    angular_separation_arcsec,
    audit_wd_per_oid,
    classify_bright_halo_contamination,
    classify_color8_final_bucket,
)

RAW_DIR = C8_DIR / "data" / "raw"
ZTF_DIR = RAW_DIR / "ztf"
PROC_DIR = C8_DIR / "data" / "processed"
REP_DIR = C8_DIR / "reports"

SAMPLE_CSV = PROC_DIR / "wd_100pc_sample_14350.csv"
SAMPLE_V10_CSV = PROC_DIR / "wd_100pc_sample_11391.csv"
SWEEP_CSV = PROC_DIR / "color8_wd_sweep_master.csv"
AUDIT_CSV = PROC_DIR / "phase3_oid_audit_1619.csv"
NB30_CACHE_CSV = RAW_DIR / "gaia_neighbors_30arcsec_clean.csv"
VSX_CACHE_CSV = RAW_DIR / "vsx_clean_cands.csv"
MASTER_CSV = PROC_DIR / "color8_100pc_wd_master.csv"
CONFIRMED_CSV = PROC_DIR / "color8_confirmed_variables_and_eclipsers.csv"
SUMMARY_JSON = REP_DIR / "color8_phase3_summary.json"

ESA_GAIA_TAP_URL = "https://gea.esac.esa.int/tap-server/tap/sync"
VIZIER_URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"


def _audit_worker(task: tuple[int, float, float, float, float, str, int, int]) -> dict[str, Any]:
    """Worker function executing per-OID anti-artifact vetting on one cached ZTF CSV."""
    sid, ra_g, dec_g, pmra, pmdec, raw_cls, n_mc, seed = task
    zpath = ZTF_DIR / f"{sid}.csv"
    if not zpath.exists():
        res = audit_wd_per_oid(None, ra_g, dec_g, pmra, pmdec, raw_cls, n_mc_trials=n_mc, seed=seed)
        res["source_id"] = sid
        res["fp_reason"] = "MISSING_ZTF_FILE"
        return res
    try:
        df_z = pd.read_csv(zpath)
    except Exception:
        res = audit_wd_per_oid(None, ra_g, dec_g, pmra, pmdec, raw_cls, n_mc_trials=n_mc, seed=seed)
        res["source_id"] = sid
        res["fp_reason"] = "CORRUPT_ZTF_FILE"
        return res
    res = audit_wd_per_oid(df_z, ra_g, dec_g, pmra, pmdec, raw_cls, n_mc_trials=n_mc, seed=seed)
    res["source_id"] = sid
    return res


def reclassify_audit_df(df_audit: pd.DataFrame, df_cands: pd.DataFrame) -> pd.DataFrame:
    """Re-apply beat-alias and dual/single-band purity rules onto cached per-OID measurements."""
    raw_map = dict(zip(df_cands["source_id"].astype("int64"), df_cands["sweep_class"].astype(str)))
    out = df_audit.copy()

    band_agrees: list[bool] = []
    phot_classes: list[str] = []
    fp_reasons: list[str] = []
    best_periods: list[float] = []

    for _, r in out.iterrows():
        sid = int(r["source_id"])
        raw_cls = raw_map.get(sid, "")
        n_tot = int(r["oid_n_total"]) if pd.notna(r["oid_n_total"]) else 0
        if n_tot < 40:
            band_agrees.append(False)
            phot_classes.append("FP_OID_OR_NOISE")
            fp_reasons.append(str(r["fp_reason"]) if pd.notna(r["fp_reason"]) else "INSUFFICIENT_AFTER_OID_FILTER")
            best_periods.append(float("nan"))
            continue

        n_g = int(r["oid_n_g"]) if pd.notna(r["oid_n_g"]) else 0
        n_r = int(r["oid_n_r"]) if pd.notna(r["oid_n_r"]) else 0
        both_rich = (n_g >= 30) and (n_r >= 30)
        amp = float(r["oid_amp_p98_p02"]) if pd.notna(r["oid_amp_p98_p02"]) else float("nan")
        chi2_red = float(r["oid_chi2_red"]) if pd.notna(r["oid_chi2_red"]) else float("nan")
        med_err = float(r["oid_med_magerr"]) if pd.notna(r["oid_med_magerr"]) else float("nan")
        n_sd = int(r["n_sig_dips"]) if pd.notna(r["n_sig_dips"]) else 0
        n_sd_n = int(r["n_sig_dip_nights"]) if pd.notna(r["n_sig_dip_nights"]) else 0
        n_sd_g = int(r["n_sig_dip_g"]) if pd.notna(r["n_sig_dip_g"]) else 0
        n_sd_r = int(r["n_sig_dip_r"]) if pd.notna(r["n_sig_dip_r"]) else 0
        max_sd = float(r["max_sig_dip_mag"]) if pd.notna(r["max_sig_dip_mag"]) else float("nan")
        n_sb = int(r["n_sig_bright"]) if pd.notna(r["n_sig_bright"]) else 0
        n_sb_n = int(r["n_sig_bright_nights"]) if pd.notna(r["n_sig_bright_nights"]) else 0
        n_sb_g = int(r["n_sig_bright_g"]) if pd.notna(r["n_sig_bright_g"]) else 0
        n_sb_r = int(r["n_sig_bright_r"]) if pd.notna(r["n_sig_bright_r"]) else 0
        max_sb = float(r["max_sig_bright_mag"]) if pd.notna(r["max_sig_bright_mag"]) else float("nan")
        oid_offset = float(r["max_same_band_oid_offset_mag"]) if pd.notna(r["max_same_band_oid_offset_mag"]) else 0.0

        if np.isfinite(amp) and amp < 0.08 and np.isfinite(chi2_red) and chi2_red < 2.2 and n_sd == 0 and n_sb == 0:
            band_agrees.append(False)
            phot_classes.append("FP_OID_OR_NOISE")
            fp_reasons.append("OID_ZERO_POINT_OFFSET" if oid_offset >= 0.15 else "FLAT_AFTER_OID_ALIGN")
            best_periods.append(float("nan"))
            continue

        p_g = float(r["oid_ls_period_g"]) if pd.notna(r["oid_ls_period_g"]) else float("nan")
        p_r = float(r["oid_ls_period_r"]) if pd.notna(r["oid_ls_period_r"]) else float("nan")
        b_agree = _periods_agree(p_g, p_r, tol=0.02) if both_rich else True
        band_agrees.append(bool(b_agree))

        ray_r = float(r["oid_ray_r"]) if pd.notna(r["oid_ray_r"]) else float("nan")
        ray_w = float(r["oid_ray_arc_width"]) if pd.notna(r["oid_ray_arc_width"]) else float("nan")
        ray_base = int(r["oid_ray_n_base_in_arc"]) if pd.notna(r["oid_ray_n_base_in_arc"]) else -1
        ray_p = float(r["oid_ray_period_d"]) if pd.notna(r["oid_ray_period_d"]) else float("nan")
        ray_hit = (n_sd_n >= 4) and np.isfinite(ray_r) and (ray_r >= 0.85) and np.isfinite(ray_w) and (ray_w <= 0.12) and (0 <= ray_base <= 2)

        mc_fap = float(r["oid_mc_fap"]) if pd.notna(r["oid_mc_fap"]) else float("nan")
        mc_base = int(r["oid_mc_n_base_in_arc"]) if pd.notna(r["oid_mc_n_base_in_arc"]) else -1
        mc_p = float(r["oid_mc_p_mid_d"]) if pd.notna(r["oid_mc_p_mid_d"]) else float("nan")
        bls_sde = float(r["oid_bls_sde"]) if pd.notna(r["oid_bls_sde"]) else float("nan")
        bls_depth = float(r["oid_bls_depth_mag"]) if pd.notna(r["oid_bls_depth_mag"]) else float("nan")
        bls_n_sig_n = int(r["oid_bls_n_in_sig_nights"]) if pd.notna(r["oid_bls_n_in_sig_nights"]) else 0
        bls_p = float(r["oid_bls_period_d"]) if pd.notna(r["oid_bls_period_d"]) else float("nan")

        ls_p = float(r["oid_ls_period_d"]) if pd.notna(r["oid_ls_period_d"]) else float("nan")
        ls_fap = float(r["oid_ls_fap"]) if pd.notna(r["oid_ls_fap"]) else float("nan")
        ls_r2 = float(r["oid_ls_r2"]) if pd.notna(r["oid_ls_r2"]) else float("nan")
        ls_amp_pp = float(r["oid_ls_amp_pp"]) if pd.notna(r["oid_ls_amp_pp"]) else float("nan")

        dual_band_dip_ok = (not both_rich) or (n_sd_g >= 1 and n_sd_r >= 1)
        dual_band_bright_ok = (not both_rich) or (n_sb_g >= 1 and n_sb_r >= 1)

        is_strong_eclipse = (
            (ray_hit and np.isfinite(mc_fap) and mc_fap < 0.02 and dual_band_dip_ok)
            or (
                np.isfinite(bls_sde) and bls_sde >= 7.0
                and np.isfinite(bls_depth) and bls_depth >= 0.30
                and bls_n_sig_n >= 4
                and np.isfinite(mc_fap) and mc_fap < 0.02
                and (0 <= mc_base <= 3)
                and dual_band_dip_ok
            )
        )
        is_deep_dipper = (
            (n_sd_n >= 4 and np.isfinite(max_sd) and max_sd >= 0.50 and n_sd_g >= 1 and n_sd_r >= 1)
            if both_rich
            else (n_sd_n >= 5 and np.isfinite(max_sd) and max_sd >= 0.65 and np.isfinite(chi2_red) and chi2_red >= 4.0)
        )
        is_periodic = (
            (
                np.isfinite(ls_fap) and ls_fap < 1e-8
                and np.isfinite(ls_r2) and ls_r2 >= 0.15
                and np.isfinite(ls_amp_pp) and ls_amp_pp >= 0.06
                and np.isfinite(med_err) and ls_amp_pp >= 3.0 * med_err
                and np.isfinite(amp) and amp >= 0.08
                and b_agree
            )
            if both_rich
            else (
                np.isfinite(ls_fap) and ls_fap < 1e-12
                and np.isfinite(ls_r2) and ls_r2 >= 0.30
                and np.isfinite(ls_amp_pp) and ls_amp_pp >= 0.10
                and np.isfinite(med_err) and ls_amp_pp >= 4.0 * med_err
                and np.isfinite(amp) and amp >= 0.12
            )
        )
        is_eruptive = (
            (
                np.isfinite(chi2_red) and chi2_red >= 3.0
                and (
                    (n_sb_n >= 3 and np.isfinite(max_sb) and max_sb >= 0.50 and n_sb_g >= 1 and n_sb_r >= 1)
                    or (
                        chi2_red >= 6.0
                        and np.isfinite(amp) and amp >= 0.35
                        and (
                            (n_sd_n >= 3 and n_sd_g >= 1 and n_sd_r >= 1)
                            or (n_sb_n >= 3 and n_sb_g >= 1 and n_sb_r >= 1)
                        )
                    )
                )
            )
            if both_rich
            else (n_sb_n >= 5 and np.isfinite(max_sb) and max_sb >= 0.70 and np.isfinite(chi2_red) and chi2_red >= 6.0)
        )

        if is_strong_eclipse:
            phot_classes.append("ECLIPSE_STRONG")
            cand_p = ray_p if ray_hit else bls_p
            best_periods.append(float(mc_p) if np.isfinite(mc_p) else cand_p)
            fp_reasons.append("NONE")
        elif is_deep_dipper:
            phot_classes.append("DEEP_DIPPER")
            best_periods.append(float(mc_p) if (np.isfinite(mc_fap) and mc_fap < 0.05 and np.isfinite(mc_p)) else ls_p)
            fp_reasons.append("NONE")
        elif is_periodic:
            phot_classes.append("PERIODIC")
            best_periods.append(ls_p)
            fp_reasons.append("NONE")
        elif is_eruptive:
            phot_classes.append("ERUPTIVE_OR_IRREG")
            best_periods.append(ls_p if (np.isfinite(ls_fap) and ls_fap < 1e-6) else float("nan"))
            fp_reasons.append("NONE")
        else:
            phot_classes.append("FP_OID_OR_NOISE")
            best_periods.append(float("nan"))
            if oid_offset >= 0.15 and raw_cls in (
                "STRONG_ECLIPSE_CANDIDATE",
                "CANDIDATE_DIPPER_OR_SPARSE_ECLIPSE",
                "OUTBURST_OR_IRREGULAR_WD",
                "PERIODIC_VARIABLE_WD",
            ):
                fp_reasons.append("OID_ZERO_POINT_OFFSET")
            elif both_rich and (
                (n_sd_n >= 3 and not dual_band_dip_ok)
                or (n_sb_n >= 3 and not dual_band_bright_ok)
                or (np.isfinite(ls_fap) and ls_fap < 1e-8 and not b_agree)
            ):
                fp_reasons.append("SINGLE_BAND_ARTIFACT")
            elif np.isfinite(ls_fap) and ls_fap < 1e-8 and (not np.isfinite(ls_r2) or ls_r2 < 0.15):
                fp_reasons.append("LOW_R2_OR_ALIAS_RESIDUAL")
            elif (n_sb_n >= 3 or raw_cls == "OUTBURST_OR_IRREGULAR_WD") and (not np.isfinite(chi2_red) or chi2_red < 3.0):
                fp_reasons.append("HETEROSCEDASTIC_LIMIT_BIAS")
            elif n_sd_n < 3 and raw_cls in ("STRONG_ECLIPSE_CANDIDATE", "CANDIDATE_DIPPER_OR_SPARSE_ECLIPSE"):
                fp_reasons.append("FAINT_NOISE_NOT_5SIG")
            else:
                fp_reasons.append("LOW_SIGNIFICANCE_RESIDUAL")

    out["oid_ls_band_agree"] = band_agrees
    out["phot_class"] = phot_classes
    out["fp_reason"] = fp_reasons
    out["best_period_d"] = best_periods
    return out


def run_per_oid_audit(df_cands: pd.DataFrame, cpu_workers: int = 20, n_mc: int = 500, force: bool = False) -> pd.DataFrame:
    """Run parallel per-OID vetting across raw non-flat candidates, reusing cache for unchanged non-periodics."""
    need_ids = set(df_cands["source_id"].astype("int64").tolist())
    reused = pd.DataFrame()
    todo_ids = set(need_ids)

    if AUDIT_CSV.exists() and not force:
        df_cached = pd.read_csv(AUDIT_CSV, dtype={"source_id": "Int64"})
        # Always re-audit PERIODIC candidates so unaliased fine-grid LS (MS Peg fix) is guaranteed,
        # plus any new candidate IDs absent from the cached v1.0 audit!
        per_mask = df_cached["phot_class"].astype(str).eq("PERIODIC") | df_cands.set_index("source_id").reindex(df_cached["source_id"].astype("int64"))["sweep_class"].astype(str).eq("PERIODIC_VARIABLE_WD").to_numpy()
        re_ids = set(df_cached.loc[per_mask, "source_id"].dropna().astype("int64").tolist())
        have_ids = set(df_cached["source_id"].dropna().astype("int64").tolist())
        todo_ids = (need_ids - have_ids) | (re_ids & need_ids)
        reused = df_cached[df_cached["source_id"].isin(need_ids - todo_ids)].copy()
        if not todo_ids:
            print(f"[1/4] Reclassifying cached per-OID audit ({len(reused)} rows) with updated rules...")
            df_upd = reclassify_audit_df(reused, df_cands)
            df_upd.to_csv(AUDIT_CSV, index=False)
            return df_upd
        print(f"[1/4] Incremental per-OID audit: reusing {len(reused)} cached non-periodic rows, re-auditing {len(todo_ids)} new/PERIODIC candidates ({cpu_workers} workers, MC={n_mc})...")
    else:
        print(f"[1/4] Running per-OID anti-artifact audit on {len(df_cands)} candidates ({cpu_workers} workers, MC={n_mc})...")

    df_todo = df_cands[df_cands["source_id"].isin(todo_ids)].copy().reset_index(drop=True)
    tasks = [
        (
            int(r["source_id"]),
            float(r["ra"]),
            float(r["dec"]),
            float(r["pmra"]) if pd.notna(r["pmra"]) else 0.0,
            float(r["pmdec"]) if pd.notna(r["pmdec"]) else 0.0,
            str(r["sweep_class"]),
            int(n_mc),
            42 + idx,
        )
        for idx, (_, r) in enumerate(df_todo.iterrows())
    ]
    t0 = time.time()
    results: list[dict[str, Any]] = []
    with ProcessPoolExecutor(max_workers=cpu_workers) as pool:
        futs = [pool.submit(_audit_worker, tk) for tk in tasks]
        for done, fut in enumerate(as_completed(futs), start=1):
            results.append(fut.result())
            if done % 150 == 0 or done == len(tasks):
                print(f"  audit progress: {done}/{len(tasks)} ({time.time() - t0:.1f}s)")
    df_new = pd.DataFrame(results)
    df_new["source_id"] = df_new["source_id"].astype("Int64")
    if not reused.empty:
        reused_cls = reclassify_audit_df(reused, df_cands)
        df_a = pd.concat([reused_cls, df_new], ignore_index=True)
    else:
        df_a = df_new
    df_a = df_a.drop_duplicates(subset=["source_id"], keep="last").sort_values("source_id").reset_index(drop=True)
    df_a["source_id"] = df_a["source_id"].astype("Int64")
    df_a.to_csv(AUDIT_CSV, index=False)
    print(f"  Saved {len(df_a)} audited rows -> {AUDIT_CSV}")
    return df_a


def _run_gaia_adql(adql: str, label: str, max_tries: int = 5) -> pd.DataFrame:
    """Execute a synchronous ADQL query against ESA Gaia DR3 TAP with retries."""
    last_err: Exception | None = None
    for attempt in range(1, max_tries + 1):
        try:
            r = requests.post(
                ESA_GAIA_TAP_URL,
                data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
                timeout=90,
            )
            r.raise_for_status()
            txt = r.text
            if txt.lstrip().startswith("<") or not txt.strip():
                raise RuntimeError(f"TAP XML/empty response: {txt[:250]}")
            return pd.read_csv(io.StringIO(txt))
        except Exception as exc:
            last_err = exc
            if attempt < max_tries:
                time.sleep(3.0 * attempt)
    raise RuntimeError(f"{label} failed after {max_tries} tries: {last_err}") from last_err


def fetch_gaia_neighbors_30arcsec(df_clean: pd.DataFrame, force: bool = False) -> pd.DataFrame:
    """Query ESA Gaia DR3 TAP for PSF blends (<= 5") and bright-star glare neighbors (<= 30")."""
    need_ids = set(df_clean["source_id"].astype("int64").tolist())
    cached = pd.DataFrame()
    if NB30_CACHE_CSV.exists() and not force:
        cached = pd.read_csv(NB30_CACHE_CSV, dtype={"source_id": "Int64", "brightest_halo_sid": str})
        cached["brightest_halo_sid"] = cached["brightest_halo_sid"].fillna("").astype(str).str.strip().str.replace(r"\.0$", "", regex=True)
        have_ids = set(cached["source_id"].astype("int64").tolist())
        missing = sorted(need_ids - have_ids)
        if not missing:
            print(f"[2/4] Using cached 30\" Gaia DR3 neighbors ({len(cached)} rows)")
            return cached[cached["source_id"].isin(need_ids)].reset_index(drop=True)
        df_todo = df_clean[df_clean["source_id"].isin(missing)].copy().reset_index(drop=True)
        print(f"[2/4] Querying ESA Gaia DR3 TAP 30\" neighbors for {len(df_todo)} uncached candidates (reusing {len(cached)})...")
    else:
        df_todo = df_clean.copy().reset_index(drop=True)
        print(f"[2/4] Querying ESA Gaia DR3 TAP 30\" neighbors for {len(df_todo)} clean candidates...")

    rad30 = 30.0 / 3600.0
    rad5 = 5.0 / 3600.0
    cones: list[pd.DataFrame] = []
    batch_size = 20
    n_batches = (len(df_todo) + batch_size - 1) // batch_size
    for b_idx, start in enumerate(range(0, len(df_todo), batch_size), start=1):
        chunk = df_todo.iloc[start : start + batch_size]
        cond30 = " OR ".join(
            f"1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {float(r['ra']):.6f}, {float(r['dec']):.6f}, {rad30:.6f}))"
            for _, r in chunk.iterrows()
        )
        cond5 = " OR ".join(
            f"1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {float(r['ra']):.6f}, {float(r['dec']):.6f}, {rad5:.6f}))"
            for _, r in chunk.iterrows()
        )
        adql = (
            "SELECT source_id, ra, dec, phot_g_mean_mag, bp_rp, parallax, parallax_error "
            f"FROM gaiadr3.gaia_source WHERE ({cond30}) AND (phot_g_mean_mag <= 15.5 OR {cond5})"
        )
        dfb = _run_gaia_adql(adql, f"Gaia 30\" NB batch {b_idx}/{n_batches}")
        if not dfb.empty:
            cones.append(dfb)
        if b_idx % 5 == 0 or b_idx == n_batches:
            print(f"  Gaia 30\" progress: {b_idx}/{n_batches} batches")

    if cones:
        all_c = pd.concat(cones, ignore_index=True).drop_duplicates(subset=["source_id"]).reset_index(drop=True)
        all_ra = all_c["ra"].to_numpy(dtype=np.float64)
        all_dec = all_c["dec"].to_numpy(dtype=np.float64)
        all_sid = all_c["source_id"].astype("int64").to_numpy()
        all_g = pd.to_numeric(all_c["phot_g_mean_mag"], errors="coerce").to_numpy(dtype=np.float64)
        all_plx = pd.to_numeric(all_c["parallax"], errors="coerce").to_numpy(dtype=np.float64)
        all_plxe = pd.to_numeric(all_c["parallax_error"], errors="coerce").to_numpy(dtype=np.float64)
    else:
        all_ra = np.empty(0, dtype=np.float64)
        all_dec = np.empty(0, dtype=np.float64)
        all_sid = np.empty(0, dtype=np.int64)
        all_g = np.empty(0, dtype=np.float64)
        all_plx = np.empty(0, dtype=np.float64)
        all_plxe = np.empty(0, dtype=np.float64)

    prio = {
        "GAIA_NEIGHBOR_BLEND_2P5ARC": 0,
        "GAIA_WING_BLEND_6ARC": 1,
        "BRIGHT_STAR_HALO_GLARE_30ARC": 2,
        "CLEAN": 3,
    }
    rows: list[dict[str, Any]] = []
    for _, r in df_todo.iterrows():
        sid0 = int(r["source_id"])
        g0 = float(r["phot_g_mean_mag"]) if pd.notna(r["phot_g_mean_mag"]) else float("nan")
        plx0 = float(r["parallax"]) if pd.notna(r["parallax"]) else float("nan")
        plxe0 = float(r["parallax_error"]) if pd.notna(r["parallax_error"]) else 0.0
        seps = angular_separation_arcsec(float(r["ra"]), float(r["dec"]), all_ra, all_dec) if len(all_sid) > 0 else np.empty(0)
        other = (all_sid != sid0) & (seps <= 30.0)
        n25 = int(np.sum(other & (seps <= 2.5)))
        n50 = int(np.sum(other & (seps <= 5.0)))

        near_sep = near_dmag = float("nan")
        other5 = other & (seps <= 5.0)
        if np.any(other5):
            idx5 = np.nonzero(other5)[0]
            bi = idx5[int(np.argmin(seps[idx5]))]
            near_sep = float(seps[bi])
            near_dmag = float(all_g[bi] - g0) if (np.isfinite(all_g[bi]) and np.isfinite(g0)) else float("nan")

        best_reason = "CLEAN"
        halo_sep = halo_g = float("nan")
        halo_same_plx = False
        halo_nb_sid = pd.NA
        for idx in np.nonzero(other)[0]:
            rsn = classify_bright_halo_contamination(g0, float(seps[idx]), float(all_g[idx]))
            if rsn == "CLEAN":
                continue
            if (
                prio[rsn] < prio[best_reason]
                or (
                    prio[rsn] == prio[best_reason]
                    and (not np.isfinite(halo_g) or all_g[idx] < halo_g)
                )
            ):
                best_reason = rsn
                halo_sep = float(seps[idx])
                halo_g = float(all_g[idx]) if np.isfinite(all_g[idx]) else float("nan")
                halo_nb_sid = int(all_sid[idx])
                if np.isfinite(plx0) and np.isfinite(all_plx[idx]):
                    pe = float(all_plxe[idx]) if np.isfinite(all_plxe[idx]) else 0.0
                    halo_same_plx = bool(abs(all_plx[idx] - plx0) <= 3.0 * np.hypot(plxe0, pe) + 1.0)
                else:
                    halo_same_plx = False

        rows.append(
            {
                "source_id": sid0,
                "n_gaia_nb_2p5": n25,
                "n_gaia_nb_5p0": n50,
                "nearest_gaia_nb_arcsec": near_sep,
                "nearest_gaia_nb_dmag": near_dmag,
                "bright_halo_contaminated": best_reason != "CLEAN",
                "halo_reason": best_reason,
                "brightest_halo_sid": halo_nb_sid,
                "brightest_halo_sep_arcsec": halo_sep,
                "brightest_halo_gmag": halo_g,
                "brightest_halo_same_plx": halo_same_plx,
            }
        )

    new_df = pd.DataFrame(rows)
    new_df["source_id"] = new_df["source_id"].astype("Int64")
    if not cached.empty and not force:
        combined = pd.concat([cached, new_df], ignore_index=True).drop_duplicates(subset=["source_id"], keep="last").sort_values("source_id").reset_index(drop=True)
    else:
        combined = new_df.sort_values("source_id").reset_index(drop=True)
    combined.to_csv(NB30_CACHE_CSV, index=False)
    sub = combined[combined["source_id"].isin(need_ids)].reset_index(drop=True)
    print("  Halo/blend breakdown on clean candidates:", sub["halo_reason"].value_counts().to_dict())
    sirius = sub[(sub["halo_reason"] == "BRIGHT_STAR_HALO_GLARE_30ARC") & (sub["brightest_halo_same_plx"])]
    print(f"  Physical Sirius-like wide binaries (same parallax, 6\"-30\"): {len(sirius)}")
    return sub


def _parse_vizier_tsv(text: str) -> pd.DataFrame:
    """Parse a Harvard VizieR ``asu-tsv`` response into a pandas DataFrame."""
    data_lines = [line for line in text.splitlines() if line.strip() and not line.startswith("#")]
    if len(data_lines) < 3:
        return pd.DataFrame()
    return pd.read_csv(io.StringIO("\n".join([data_lines[0]] + data_lines[3:])), sep="\t", dtype=str)


def _classify_vsx_source(name: str) -> str:
    """Distinguish independent VSX entries from Gaia DR3 auto-copies."""
    nm = name.strip()
    if not nm:
        return "NOT_IN_VSX"
    if nm.upper().startswith("GAIA DR3") or nm.upper().startswith("GAIA DR2"):
        return "VSX_GAIA_AUTO"
    return "VSX_INDEPENDENT"


def _fetch_vsx_one(task: tuple[int, float, float]) -> dict[str, Any]:
    """Query Harvard VizieR ``B/vsx/vsx`` at J2000 for a single target (<= 5.0 arcsec)."""
    sid, ra0, dec0 = task
    params = {
        "-source": "B/vsx/vsx",
        "-c": f"{ra0:.6f} {dec0:+.6f}",
        "-c.rs": "5.0",
        "-out.max": "5",
        "-out": "Name,Type,Period,max,min,RAJ2000,DEJ2000",
    }
    empty = {
        "source_id": sid,
        "in_vsx": False,
        "vsx_origin": "NOT_IN_VSX",
        "vsx_sep_arcsec": float("nan"),
        "vsx_name": "",
        "vsx_type": "",
        "vsx_period_d": float("nan"),
    }
    last_err: Exception | None = None
    for attempt in range(1, 5):
        try:
            r = requests.get(VIZIER_URL, params=params, timeout=25)
            r.raise_for_status()
            df_v = _parse_vizier_tsv(r.text)
            if df_v.empty:
                return empty
            ra_c = "_RAJ2000" if "_RAJ2000" in df_v.columns else "RAJ2000"
            dec_c = "_DEJ2000" if "_DEJ2000" in df_v.columns else "DEJ2000"
            df_v[ra_c] = pd.to_numeric(df_v[ra_c], errors="coerce")
            df_v[dec_c] = pd.to_numeric(df_v[dec_c], errors="coerce")
            seps = angular_separation_arcsec(ra0, dec0, df_v[ra_c], df_v[dec_c])
            if not np.any(np.isfinite(seps)):
                return empty
            bi = int(np.nanargmin(seps))
            bsep = float(seps[bi])
            if bsep > 5.0:
                return empty
            row = df_v.iloc[bi]
            name = str(row.get("Name", "") or "").strip()
            vtype = str(row.get("Type", "") or "").strip()
            p_raw = str(row.get("Period", "") or "").strip()
            try:
                p_val = float(p_raw) if p_raw else float("nan")
            except Exception:
                p_val = float("nan")
            return {
                "source_id": sid,
                "in_vsx": True,
                "vsx_origin": _classify_vsx_source(name),
                "vsx_sep_arcsec": bsep,
                "vsx_name": name,
                "vsx_type": vtype,
                "vsx_period_d": p_val,
            }
        except Exception as exc:
            last_err = exc
            if attempt < 4:
                time.sleep(1.5 * attempt)
    print(f"  WARN: VSX query failed for {sid}: {last_err}")
    return {**empty, "vsx_origin": "VSX_ERROR"}


def fetch_vsx(df_clean: pd.DataFrame, force: bool = False) -> pd.DataFrame:
    """Cross-match clean candidates against AAVSO VSX (``B/vsx/vsx``) at J2000, reusing cache."""
    need_ids = set(df_clean["source_id"].astype("int64").tolist())
    cached = pd.DataFrame()
    if VSX_CACHE_CSV.exists() and not force:
        cached = pd.read_csv(VSX_CACHE_CSV, dtype={"source_id": "Int64"}, keep_default_na=False, na_values=["", "null", "NULL", "nan", "NaN"])
        have_ids = set(cached["source_id"].astype("int64").tolist())
        missing = sorted(need_ids - have_ids)
        if not missing:
            print(f"[3/4] Using cached AAVSO VSX cross-match ({len(cached)} rows)")
            return cached[cached["source_id"].isin(need_ids)].reset_index(drop=True)
        df_todo = df_clean[df_clean["source_id"].isin(missing)].copy().reset_index(drop=True)
        print(f"[3/4] Querying AAVSO VSX for {len(df_todo)} newly rescued candidates (reusing {len(cached)})...")
    else:
        df_todo = df_clean.copy().reset_index(drop=True)
        print(f"[3/4] Cross-matching {len(df_todo)} clean candidates against Harvard VizieR AAVSO VSX (J2000 <= 5\")...")

    tasks = [
        (int(r["source_id"]), float(r["ra_j2000"]), float(r["dec_j2000"]))
        for _, r in df_todo.iterrows()
    ]
    rows: list[dict[str, Any]] = []
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=6) as pool:
        futs = [pool.submit(_fetch_vsx_one, tk) for tk in tasks]
        for done, fut in enumerate(as_completed(futs), start=1):
            rows.append(fut.result())
            if done % 50 == 0 or done == len(tasks):
                print(f"  VSX progress: {done}/{len(tasks)} ({time.time() - t0:.1f}s)")
    new_df = pd.DataFrame(rows)
    new_df["source_id"] = new_df["source_id"].astype("Int64")
    if not cached.empty and not force:
        combined = pd.concat([cached, new_df], ignore_index=True).drop_duplicates(subset=["source_id"], keep="last").sort_values("source_id").reset_index(drop=True)
    else:
        combined = new_df.sort_values("source_id").reset_index(drop=True)
    combined.to_csv(VSX_CACHE_CSV, index=False)
    sub = combined[combined["source_id"].isin(need_ids)].reset_index(drop=True)
    print(f"  VSX matches on clean candidates: {int(sub['in_vsx'].sum())} ({sub['vsx_origin'].value_counts().to_dict()})")
    return sub


def main() -> None:
    """CLI entry point for Color #8 Phase 3 anti-artifact vetting and master catalog build."""
    parser = argparse.ArgumentParser(description="Color #8 Phase 3 per-OID, 30\" halo, and VSX vetting.")
    parser.add_argument("--cpu-workers", type=int, default=20)
    parser.add_argument("--n-mc", type=int, default=500)
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()

    PROC_DIR.mkdir(parents=True, exist_ok=True)
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    REP_DIR.mkdir(parents=True, exist_ok=True)

    sample_p = SAMPLE_CSV if SAMPLE_CSV.exists() else SAMPLE_V10_CSV
    df_sample = pd.read_csv(sample_p, dtype={"source_id": "Int64"})
    df_sweep = pd.read_csv(SWEEP_CSV, dtype={"source_id": "Int64"})
    assert len(df_sample) == len(df_sweep) and len(df_sample) >= 11391, f"Sample/sweep mismatch: {len(df_sample)} vs {len(df_sweep)}"

    sample_extra_cols = [
        "source_id", "l", "b", "parallax", "parallax_error", "pmra", "pmdec", "pm_tot_mas_yr",
        "ra_j2000", "dec_j2000", "parallax_over_error",
        "ipd_frac_multi_peak", "non_single_star", "has_xp_continuous",
        "phot_bp_rp_excess_factor",
    ]
    for opt_c in ("in_v1_0_11391", "passes_strict_c008_cut", "in_c012_c015_48k"):
        if opt_c in df_sample.columns:
            sample_extra_cols.append(opt_c)
    df_all = df_sweep.merge(df_sample[sample_extra_cols], on="source_id", how="left")
    df_raw_cands = df_all[~df_all["sweep_class"].isin(["FLAT_CONSTANT_WD", "INSUFFICIENT_ZTF"])].copy().reset_index(drop=True)
    print(f"Loaded {len(df_all)} total WDs; {len(df_raw_cands)} raw non-flat candidates to audit.")

    df_audit = run_per_oid_audit(df_raw_cands, cpu_workers=args.cpu_workers, n_mc=args.n_mc, force=args.force)
    print("  Per-OID phot_class counts:", df_audit["phot_class"].value_counts().to_dict())
    print("  Per-OID fp_reason counts:", df_audit["fp_reason"].value_counts().to_dict())

    clean_ids = set(df_audit.loc[df_audit["phot_class"] != "FP_OID_OR_NOISE", "source_id"].astype("int64").tolist())
    df_clean = df_all[df_all["source_id"].isin(clean_ids)].copy().reset_index(drop=True)
    print(f"  Photometrically clean candidates advancing to 30\" Gaia halo + VSX cross-match: {len(df_clean)}")

    if len(df_clean) > 0:
        df_nb = fetch_gaia_neighbors_30arcsec(df_clean, force=args.force)
        df_vsx = fetch_vsx(df_clean, force=args.force)
    else:
        df_nb = pd.DataFrame(columns=[
            "source_id", "n_gaia_nb_2p5", "n_gaia_nb_5p0", "nearest_gaia_nb_arcsec",
            "nearest_gaia_nb_dmag", "bright_halo_contaminated", "halo_reason",
            "brightest_halo_sid", "brightest_halo_sep_arcsec", "brightest_halo_gmag",
            "brightest_halo_same_plx",
        ])
        df_vsx = pd.DataFrame(columns=["source_id", "in_vsx", "vsx_origin", "vsx_sep_arcsec", "vsx_name", "vsx_type", "vsx_period_d"])

    df_m = df_all.merge(df_audit, on="source_id", how="left")
    df_m = df_m.merge(df_nb, on="source_id", how="left")
    df_m = df_m.merge(df_vsx, on="source_id", how="left")

    df_m["phot_class"] = df_m["phot_class"].fillna("QUIET_OR_INSUFF")
    df_m["fp_reason"] = df_m["fp_reason"].fillna("QUIET_OR_INSUFF")
    df_m["n_gaia_nb_2p5"] = df_m["n_gaia_nb_2p5"].fillna(0).astype(int)
    df_m["n_gaia_nb_5p0"] = df_m["n_gaia_nb_5p0"].fillna(0).astype(int)
    df_m["bright_halo_contaminated"] = df_m["bright_halo_contaminated"].fillna(False).astype(bool)
    df_m["halo_reason"] = df_m["halo_reason"].fillna("NOT_CHECKED")
    df_m["brightest_halo_sid"] = df_m["brightest_halo_sid"].fillna("").astype(str).str.strip().str.replace(r"\.0$", "", regex=True)
    df_m["brightest_halo_same_plx"] = df_m["brightest_halo_same_plx"].fillna(False).astype(bool)
    df_m["in_vsx"] = df_m["in_vsx"].fillna(False).astype(bool)
    df_m["vsx_origin"] = df_m["vsx_origin"].fillna("NOT_CHECKED")

    final_buckets: list[str] = []
    final_reasons: list[str] = []
    for _, r in df_m.iterrows():
        raw_cls = str(r["sweep_class"])
        pc = str(r["phot_class"])
        n25 = int(r["n_gaia_nb_2p5"])
        halo_bad = bool(r["bright_halo_contaminated"])
        fb = classify_color8_final_bucket(raw_cls, pc, n25, halo_bad)
        final_buckets.append(fb)
        if fb == FINAL_FP_OID_OR_NOISE and pc != "FP_OID_OR_NOISE" and (n25 >= 1 or halo_bad):
            hrsn = str(r["halo_reason"])
            final_reasons.append(hrsn if hrsn not in ("CLEAN", "NOT_CHECKED") else "GAIA_NEIGHBOR_BLEND_2P5ARC")
        else:
            final_reasons.append(str(r["fp_reason"]))
    df_m["final_bucket"] = final_buckets
    df_m["final_reason"] = final_reasons

    # Compact, publication-ready column schema (< 5 MB CSV for all 11,391 WDs).
    keep_cols = [
        "source_id", "ra", "dec", "ra_j2000", "dec_j2000", "l", "b",
        "dist_pc", "parallax_over_error", "pm_tot_mas_yr",
        "phot_g_mean_mag", "bp_rp", "M_G", "ruwe", "non_single_star",
        "sweep_class", "ztf_n_total", "ztf_n_g", "ztf_n_r", "ztf_baseline_d",
        "ztf_med_g", "ztf_med_r", "amp_p98_p02", "chi2_red", "n_deep_dip_nights",
        "max_same_band_oid_offset_mag", "oid_n_total", "oid_amp_p98_p02", "oid_chi2_red",
        "n_sig_dips", "n_sig_dip_nights", "n_sig_dip_g", "n_sig_dip_r", "max_sig_dip_mag", "max_dip_snr",
        "n_sig_bright_nights", "max_sig_bright_mag",
        "oid_ray_period_d", "oid_ray_r", "oid_bls_period_d", "oid_bls_dur_d", "oid_bls_depth_mag",
        "oid_bls_sde", "oid_bls_n_in_sig_nights",
        "oid_mc_p_mid_d", "oid_mc_sigma_p_d", "oid_mc_n_base_in_arc", "oid_mc_fap",
        "oid_ls_period_d", "oid_ls_power", "oid_ls_fap", "oid_ls_r2", "oid_ls_amp_pp", "oid_ls_band_agree",
        "best_period_d", "n_gaia_nb_2p5", "n_gaia_nb_5p0", "nearest_gaia_nb_arcsec", "nearest_gaia_nb_dmag",
        "bright_halo_contaminated", "halo_reason", "brightest_halo_sid", "brightest_halo_sep_arcsec", "brightest_halo_gmag", "brightest_halo_same_plx",
        "in_vsx", "vsx_origin", "vsx_name", "vsx_type", "vsx_period_d", "vsx_sep_arcsec",
        "phot_class", "final_bucket", "final_reason",
    ]
    for opt_c in ("in_v1_0_11391", "passes_strict_c008_cut", "in_c012_c015_48k"):
        if opt_c in df_m.columns:
            keep_cols.append(opt_c)
    df_out = df_m[keep_cols].copy()
    for col in df_out.select_dtypes(include=["float64"]).columns:
        if col in ("ra", "dec", "ra_j2000", "dec_j2000", "oid_mc_p_mid_d", "oid_ray_period_d", "oid_bls_period_d", "oid_ls_period_d", "best_period_d"):
            continue
        df_out[col] = df_out[col].round(4)
    df_out.to_csv(MASTER_CSV, index=False)
    master_mb = MASTER_CSV.stat().st_size / (1024 * 1024)
    print(f"[4/4] Saved master catalog ({len(df_out)} rows, {master_mb:.2f} MB) -> {MASTER_CSV}")

    confirmed_buckets = [FINAL_ECLIPSING_OR_DIPPER, FINAL_PERIODIC_WD, FINAL_ERUPTIVE_OR_IRREG_WD]
    df_conf = df_out[df_out["final_bucket"].isin(confirmed_buckets)].copy()
    priority = {FINAL_ECLIPSING_OR_DIPPER: 0, FINAL_PERIODIC_WD: 1, FINAL_ERUPTIVE_OR_IRREG_WD: 2}
    df_conf["_prio"] = df_conf["final_bucket"].map(priority)
    df_conf = df_conf.sort_values(["_prio", "oid_ls_power", "max_sig_dip_mag"], ascending=[True, False, False]).drop(columns=["_prio"])
    df_conf.to_csv(CONFIRMED_CSV, index=False)
    print(f"  Saved confirmed variables/dippers ({len(df_conf)} rows) -> {CONFIRMED_CSV}")

    bucket_counts = {k: int(v) for k, v in df_out["final_bucket"].value_counts().items()}
    raw_counts = {k: int(v) for k, v in df_out["sweep_class"].value_counts().items()}
    raw_nonflat_df = df_out[~df_out["sweep_class"].isin(["FLAT_CONSTANT_WD", "INSUFFICIENT_ZTF"])]
    reason_counts = {k: int(v) for k, v in raw_nonflat_df["final_reason"].value_counts().items()}
    phot_counts = {k: int(v) for k, v in df_audit["phot_class"].value_counts().items()}
    sirius_n = int(((raw_nonflat_df["final_reason"] == "BRIGHT_STAR_HALO_GLARE_30ARC") & raw_nonflat_df["brightest_halo_same_plx"]).sum())

    conf_vsx = df_conf["vsx_origin"].value_counts().to_dict()
    ecl_df = df_out[df_out["final_bucket"] == FINAL_ECLIPSING_OR_DIPPER].copy()
    per_df = df_out[df_out["final_bucket"] == FINAL_PERIODIC_WD].copy()
    eru_df = df_out[df_out["final_bucket"] == FINAL_ERUPTIVE_OR_IRREG_WD].copy()
    summary = {
        "n_total": int(len(df_out)),
        "n_raw_non_flat": int(len(raw_nonflat_df)),
        "raw_sweep_class_counts": raw_counts,
        "phot_class_counts_1619": phot_counts,
        "final_bucket_counts": bucket_counts,
        "final_reason_counts_1619": reason_counts,
        "n_gaia_blend_2p5_killed": int((raw_nonflat_df["final_reason"] == "GAIA_NEIGHBOR_BLEND_2P5ARC").sum()),
        "n_gaia_wing_6_killed": int((raw_nonflat_df["final_reason"] == "GAIA_WING_BLEND_6ARC").sum()),
        "n_bright_halo_30_killed": int((raw_nonflat_df["final_reason"] == "BRIGHT_STAR_HALO_GLARE_30ARC").sum()),
        "n_sirius_wide_binaries_killed": sirius_n,
        "n_oid_offset_ge_0p15_in_1619": int((raw_nonflat_df["max_same_band_oid_offset_mag"] >= 0.15).sum()),
        "n_oid_offset_ge_0p15_killed": int((raw_nonflat_df["final_reason"] == "OID_ZERO_POINT_OFFSET").sum()),
        "n_confirmed_total": int(len(df_conf)),
        "n_confirmed_ecl_strong": int((ecl_df["phot_class"] == "ECLIPSE_STRONG").sum()),
        "n_confirmed_deep_dipper": int((ecl_df["phot_class"] == "DEEP_DIPPER").sum()),
        "confirmed_vsx_origin": {str(k): int(v) for k, v in conf_vsx.items()},
        "master_csv_mb": round(master_mb, 3),
        "top_dippers": ecl_df.sort_values(["oid_ray_r", "n_sig_dip_nights"], ascending=[False, False]).head(10)[
            ["source_id", "phot_g_mean_mag", "bp_rp", "dist_pc", "M_G", "phot_class",
             "best_period_d", "oid_ray_r", "n_sig_dip_nights", "max_sig_dip_mag",
             "in_vsx", "vsx_name", "vsx_type", "vsx_origin"]
        ].to_dict(orient="records"),
        "top_periodics": per_df.sort_values("oid_ls_power", ascending=False).head(15)[
            ["source_id", "phot_g_mean_mag", "bp_rp", "dist_pc", "M_G",
             "best_period_d", "oid_ls_power", "oid_ls_r2", "oid_ls_amp_pp", "oid_ls_fap",
             "in_vsx", "vsx_name", "vsx_type", "vsx_origin"]
        ].to_dict(orient="records"),
        "top_eruptives": eru_df.sort_values("oid_chi2_red", ascending=False).head(12)[
            ["source_id", "phot_g_mean_mag", "bp_rp", "dist_pc", "M_G", "b",
             "oid_amp_p98_p02", "oid_chi2_red", "n_sig_dip_nights", "n_sig_bright_nights",
             "in_vsx", "vsx_name", "vsx_type", "vsx_origin"]
        ].to_dict(orient="records"),
    }
    def _rfc8259_clean(obj: Any) -> Any:
        if isinstance(obj, float) and (obj != obj or obj in (float("inf"), float("-inf"))):
            return None
        if isinstance(obj, dict):
            return {k: _rfc8259_clean(v) for k, v in obj.items()}
        if isinstance(obj, list):
            return [_rfc8259_clean(v) for v in obj]
        return obj

    SUMMARY_JSON.write_text(json.dumps(_rfc8259_clean(summary), indent=2, default=str, allow_nan=False), encoding="utf-8")
    print(f"  Summary saved -> {SUMMARY_JSON}")
    print("\nFINAL 5-BUCKET COUNTS:")
    for k, v in bucket_counts.items():
        print(f"  {k:44s}: {v:5d} ({100.0 * v / len(df_out):5.2f}%)")
    print("\nFINAL REASON COUNTS (1,619 raw non-flat):")
    for k, v in reason_counts.items():
        print(f"  {k:36s}: {v:5d}")
    print(f"  Sirius-like wide binaries (same plx): {sirius_n}")


if __name__ == "__main__":
    main()
