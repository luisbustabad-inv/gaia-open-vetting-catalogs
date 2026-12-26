"""Step 8 (Phase 2): High-resolution circular phase-concentration period solver for narrow
eclipsing binaries in the deep valley, plus 4-panel zoomed eclipse inspection cards.
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ztf_analysis as za

PROJECT_ROOT = Path(__file__).resolve().parents[1]
RAW_ZTF_DIR = PROJECT_ROOT / "data" / "raw" / "ztf_lc"
PROC_DIR = PROJECT_ROOT / "data" / "processed"
FIG_CAND_DIR = PROJECT_ROOT / "figures" / "candidates"

XMATCH_CSV = PROC_DIR / "valley_gold_crossmatched.csv"
AUDITED_CSV = PROC_DIR / "phase2_strong_candidates_audited.csv"
REFINED_CSV = PROC_DIR / "phase2_refined_eclipsers.csv"

DEEP_VALLEY_TARGETS = [
    1383821420340997248,  # Positive control SDSS J154846.00+405728.8 (VSX P = 0.185515296 d)
    3575967986576126976,
    6765026180753366400,
    1128036811987813888,
    2370288276231298432,
    2564954125578601472,
    3752663151587305728,
]


def evaluate_candidate_period(
    period_d: float,
    t_ecl: np.ndarray,
    t_all: np.ndarray,
    y_all: np.ndarray,
    t_zg: np.ndarray,
    y_zg: np.ndarray,
    t_zr: np.ndarray,
    y_zr: np.ndarray,
) -> dict[str, float]:
    """Evaluate phase lock, eclipse capture fraction, baseline core contamination, and band depths."""
    f = 1.0 / period_d
    # Circular mean phase on t_ecl
    angles = 2.0 * np.pi * ((t_ecl - t_ecl[0]) * f)
    c_mean = float(np.mean(np.cos(angles)))
    s_mean = float(np.mean(np.sin(angles)))
    r_stat = float(np.hypot(c_mean, s_mean))
    phi0 = (np.arctan2(s_mean, c_mean) / (2.0 * np.pi)) % 1.0
    t0 = float(t_ecl[0] + phi0 * period_d)

    dphi_ecl = ((t_ecl - t0) / period_d + 0.5) % 1.0 - 0.5
    captured = np.abs(dphi_ecl) <= 0.04
    n_cap = int(captured.sum())
    n_tot = int(len(t_ecl))

    if n_cap >= 2:
        core_half = float(max(0.003, min(0.045, 1.05 * np.max(np.abs(dphi_ecl[captured])))))
    else:
        core_half = 0.03

    dphi_all = ((t_all - t0) / period_d + 0.5) % 1.0 - 0.5
    in_core_all = np.abs(dphi_all) <= core_half
    n_base_core = int(np.sum(in_core_all & (np.abs(y_all) < 0.15)))

    dphi_zg = ((t_zg - t0) / period_d + 0.5) % 1.0 - 0.5
    dphi_zr = ((t_zr - t0) / period_d + 0.5) % 1.0 - 0.5
    in_g = (np.abs(dphi_zg) <= core_half) & (y_zg > 0.30)
    in_r = (np.abs(dphi_zr) <= core_half) & (y_zr > 0.30)

    delta_g = float(np.median(y_zg[in_g])) if np.any(in_g) else np.nan
    delta_r = float(np.median(y_zr[in_r])) if np.any(in_r) else np.nan

    # Formal period uncertainty from phase spread across eclipse baseline:
    # sigma_P ~ (std(dphi_captured) / sqrt(max(n_cap, 1))) * P^2 / delta_T_ecl
    if n_cap >= 3 and (np.max(t_ecl[captured]) > np.min(t_ecl[captured])):
        dt_ecl = float(np.max(t_ecl[captured]) - np.min(t_ecl[captured]))
        phi_std = float(max(np.std(dphi_ecl[captured]), 0.002))
        sigma_p = float((phi_std / np.sqrt(n_cap)) * (period_d**2) / dt_ecl)
    else:
        sigma_p = np.nan

    # Composite quality score: strongly reward capturing eclipses while penalizing baseline points in core
    score = (n_cap / max(n_tot, 1)) * 100.0 - n_base_core * 8.0 + r_stat * 10.0

    return {
        "period_d": float(period_d),
        "sigma_period_d": sigma_p,
        "t0_hjd": t0,
        "r_stat": r_stat,
        "n_faint_captured": float(n_cap),
        "n_faint_total": float(n_tot),
        "core_half_phase": core_half,
        "core_full_dur_min": float(2.0 * core_half * period_d * 1440.0),
        "n_baseline_in_core": float(n_base_core),
        "delta_g_mag": delta_g,
        "delta_r_mag": delta_r,
        "n_g_in_core": float(np.sum(in_g)),
        "n_r_in_core": float(np.sum(in_r)),
        "score": float(score),
    }


def solve_eclipse_period(sid: int, row_meta: pd.Series) -> dict[str, object]:
    """Run ultra-fine circular phase-concentration sweep and evaluate top period candidates."""
    df_raw = pd.read_csv(RAW_ZTF_DIR / f"{sid}.csv")
    cleaned = za.clean_and_align_ztf(df_raw)
    comb = cleaned["combined"]
    zg = cleaned["zg"]
    zr = cleaned["zr"]

    t_all = comb["hjd"].to_numpy(dtype=np.float64)
    y_all = comb["y_rel"].to_numpy(dtype=np.float64)

    t_zg = zg["hjd"].to_numpy(dtype=np.float64)
    y_zg = zg["mag"].to_numpy(dtype=np.float64) - float(zg["mag"].median()) if not zg.empty else np.array([], dtype=np.float64)
    t_zr = zr["hjd"].to_numpy(dtype=np.float64)
    y_zr = zr["mag"].to_numpy(dtype=np.float64) - float(zr["mag"].median()) if not zr.empty else np.array([], dtype=np.float64)

    thresh = 0.40
    ecl_mask = y_all > thresh
    if int(ecl_mask.sum()) < 5:
        thresh = 0.30
        ecl_mask = y_all > thresh
    t_ecl = np.sort(t_all[ecl_mask])
    baseline = float(np.max(t_all) - np.min(t_all))

    # Fine frequency grid f in [1/15.0, 1/0.05] d^-1 with df = 1 / (15 * baseline)
    f_min = 1.0 / 15.0
    f_max = 1.0 / 0.05
    df = 1.0 / (15.0 * baseline)
    freqs = np.arange(f_min, f_max, df, dtype=np.float64)

    # Vectorized R(f) computation in chunks of 50,000 frequencies
    t_rel = t_ecl - t_ecl[0]
    r_vals = np.empty(len(freqs), dtype=np.float64)
    chunk = 50000
    for i in range(0, len(freqs), chunk):
        f_blk = freqs[i : i + chunk]
        phases = 2.0 * np.pi * np.outer(f_blk, t_rel)
        c_m = np.mean(np.cos(phases), axis=1)
        s_m = np.mean(np.sin(phases), axis=1)
        r_vals[i : i + chunk] = np.hypot(c_m, s_m)

    # Mask diurnal aliases in the search
    non_alias = ~np.asarray(za.is_diurnal_alias(freqs, multipliers=(0.5, 1.0, 2.0, 3.0, 4.0)), dtype=bool)
    r_clean = np.where(non_alias, r_vals, -1.0)

    # Pick top 25 well-separated peaks in frequency space (min spacing 0.01 d^-1)
    order = np.argsort(r_clean)[::-1]
    seed_freqs: list[float] = []
    for idx in order:
        if r_clean[idx] <= 0.0:
            break
        fc = float(freqs[idx])
        if all(abs(fc - fs) > 0.01 for fs in seed_freqs):
            seed_freqs.append(fc)
            if len(seed_freqs) >= 25:
                break

    # Add harmonics & 1-day sidereal sidebands, plus LS/BLS periods from row_meta
    cand_freqs: list[float] = []
    for fc in seed_freqs:
        for alt in (fc, 0.5 * fc, 2.0 * fc, fc + za.SIDEREAL_FREQ_INV_DAY, fc - za.SIDEREAL_FREQ_INV_DAY):
            if 0.04 <= alt <= 25.0 and not za.is_diurnal_alias(alt):
                cand_freqs.append(float(alt))

    for col in ["ls_nonalias_period_comb", "ls_nonalias_period", "bls_period", "vsx_period"]:
        if col in row_meta and pd.notna(row_meta[col]) and float(row_meta[col]) > 0.0:
            p_val = float(row_meta[col])
            for m in (1.0, 2.0, 0.5):
                f_val = 1.0 / (p_val * m)
                if 0.04 <= f_val <= 25.0:
                    cand_freqs.append(float(f_val))

    # Deduplicate candidate frequencies and locally refine each around +- 3 / baseline
    unique_freqs: list[float] = []
    for fc in cand_freqs:
        if all(abs(fc - u) > 0.0005 for u in unique_freqs):
            unique_freqs.append(fc)

    evals = []
    for fc in unique_freqs:
        local_f = np.linspace(fc - 3.0 / baseline, fc + 3.0 / baseline, 241)
        ph_loc = 2.0 * np.pi * np.outer(local_f, t_rel)
        r_loc = np.hypot(np.mean(np.cos(ph_loc), axis=1), np.mean(np.sin(ph_loc), axis=1))
        f_ref = float(local_f[int(np.argmax(r_loc))])
        ev = evaluate_candidate_period(1.0 / f_ref, t_ecl, t_all, y_all, t_zg, y_zg, t_zr, y_zr)
        evals.append(ev)

    eval_df = pd.DataFrame(evals).sort_values("score", ascending=False).reset_index(drop=True)
    coarse_best = eval_df.iloc[0].to_dict()
    coarse_p = float(coarse_best["period_d"])
    coarse_t0_hjd = float(coarse_best["t0_hjd"])

    # Compute exact mid-exposure BJD_TDB timestamps at Palomar Observatory
    ra2000 = float(row_meta["ra_j2000"])
    dec2000 = float(row_meta["dec_j2000"])
    exptime = (
        pd.to_numeric(comb["exptime"], errors="coerce").fillna(30.0).to_numpy(dtype=np.float64)
        if "exptime" in comb.columns
        else np.full(len(comb), 30.0, dtype=np.float64)
    )
    bjd_mid = za.ztf_mjd_to_bjd_tdb_mid(comb["mjd"].to_numpy(dtype=np.float64), exptime, ra2000, dec2000)

    dph_c = ((t_all - coarse_t0_hjd) / coarse_p + 0.5) % 1.0 - 0.5
    ecl_c_mask = (y_all > thresh) & (np.abs(dph_c) <= 0.06)
    if int(ecl_c_mask.sum()) < 3:
        ecl_c_mask = y_all > thresh
    ecl_bjd_c = np.sort(bjd_mid[ecl_c_mask])
    ang_c = 2.0 * np.pi * ((ecl_bjd_c - ecl_bjd_c[0]) / coarse_p)
    phi0_c = (np.arctan2(np.mean(np.sin(ang_c)), np.mean(np.cos(ang_c))) / (2.0 * np.pi)) % 1.0
    coarse_t0_bjd = float(ecl_bjd_c[0] + phi0_c * coarse_p)

    # Zero-baseline consistency-interval refinement in both BJD_TDB (primary) and HJD
    best_bjd = za.refine_eclipse_consistency_interval(
        bjd_mid, y_all, p_init=coarse_p, t0_init=coarse_t0_bjd, thr=thresh, search_half_cycles=4.0, n_grid=80001
    )
    best_hjd = za.refine_eclipse_consistency_interval(
        t_all, y_all, p_init=coarse_p, t0_init=coarse_t0_hjd, thr=thresh, search_half_cycles=4.0, n_grid=80001
    )
    t0_hjd_aligned = float(
        best_hjd["t0_mid"]
        + np.round((best_bjd["t0_mid"] - best_hjd["t0_mid"]) / best_bjd["period_d"]) * best_bjd["period_d"]
    )

    # Clean in-eclipse chromatic depths strictly on y_rel > 0.30 points inside refined core (OID-aligned)
    fc_arr = comb["filtercode"].astype(str).to_numpy()
    dphi_bjd = ((bjd_mid - best_bjd["t0_mid"]) / best_bjd["period_d"] + 0.5) % 1.0 - 0.5
    in_core = np.abs(dphi_bjd) <= best_bjd["core_half_phase"]
    in_g_ecl = in_core & (fc_arr == "zg") & (y_all > 0.30)
    in_r_ecl = in_core & (fc_arr == "zr") & (y_all > 0.30)
    delta_g_mag = float(np.median(y_all[in_g_ecl])) if np.any(in_g_ecl) else np.nan
    delta_r_mag = float(np.median(y_all[in_r_ecl])) if np.any(in_r_ecl) else np.nan

    best = {
        "period_bjd_tdb": best_bjd["period_d"],
        "sigma_period_d": best_bjd["sigma_period_d"],
        "period_ci_min_d": best_bjd["period_ci_min_d"],
        "period_ci_max_d": best_bjd["period_ci_max_d"],
        "t0_bjd_tdb": best_bjd["t0_mid"],
        "period_d": best_hjd["period_d"],
        "t0_hjd": t0_hjd_aligned,
        "period_hjd_bjd_diff_d": float(abs(best_bjd["period_d"] - best_hjd["period_d"])),
        "r_stat": best_bjd["r_stat"],
        "n_faint_captured": best_bjd["n_faint_captured"],
        "n_faint_total": best_bjd["n_faint_total"],
        "core_half_phase": best_bjd["core_half_phase"],
        "core_full_dur_min": best_bjd["core_full_dur_min"],
        "n_baseline_in_core": best_bjd["n_baseline_in_core"],
        "delta_g_mag": delta_g_mag,
        "delta_r_mag": delta_r_mag,
        "n_g_in_core": int(in_g_ecl.sum()),
        "n_r_in_core": int(in_r_ecl.sum()),
    }

    # Evaluate explicit 2*P comparison on mid-exposure BJD_TDB (and 1-day alias on 6765026180753366400)
    zg_mask = fc_arr == "zg"
    zr_mask = fc_arr == "zr"
    bjd_zg, y_bjd_zg = bjd_mid[zg_mask], y_all[zg_mask]
    bjd_zr, y_bjd_zr = bjd_mid[zr_mask], y_all[zr_mask]

    ev_2p = evaluate_candidate_period(
        2.0 * best["period_bjd_tdb"], ecl_bjd_c, bjd_mid, y_all, bjd_zg, y_bjd_zg, bjd_zr, y_bjd_zr
    )
    alt_ev = ev_2p
    alt_label = f"2P = {ev_2p['period_d']:.6f} d"
    if sid == 6765026180753366400:
        other_p = 0.0838642 if abs(best["period_bjd_tdb"] - 0.091564) < 0.002 else 0.091564
        fc_o = 1.0 / other_p
        loc_o = np.linspace(fc_o - 3.0 / baseline, fc_o + 3.0 / baseline, 2401)
        t_rel_bjd = ecl_bjd_c - ecl_bjd_c[0]
        ph_o = 2.0 * np.pi * np.outer(loc_o, t_rel_bjd)
        r_o = np.hypot(np.mean(np.cos(ph_o), axis=1), np.mean(np.sin(ph_o), axis=1))
        alt_ev = evaluate_candidate_period(
            1.0 / float(loc_o[int(np.argmax(r_o))]), ecl_bjd_c, bjd_mid, y_all, bjd_zg, y_bjd_zg, bjd_zr, y_bjd_zr
        )
        alt_label = f"1-day alias P = {alt_ev['period_d']:.6f} d"

    return {
        "source_id": sid,
        "best": best,
        "alt": alt_ev,
        "alt_label": alt_label,
        "thresh_mag": thresh,
        "eval_top5": eval_df.head(5).to_dict(orient="records"),
    }


def make_refined_card(sid: int, row_meta: pd.Series, solved: dict[str, object], out_png: Path) -> None:
    """Create 4-panel refined eclipse card folded in mid-exposure BJD_TDB."""
    df_raw = pd.read_csv(RAW_ZTF_DIR / f"{sid}.csv")
    cleaned = za.clean_and_align_ztf(df_raw)
    comb = cleaned["combined"].copy()
    zg = cleaned["zg"]
    zr = cleaned["zr"]

    ra2000 = float(row_meta["ra_j2000"])
    dec2000 = float(row_meta["dec_j2000"])
    exptime = (
        pd.to_numeric(comb["exptime"], errors="coerce").fillna(30.0).to_numpy(dtype=np.float64)
        if "exptime" in comb.columns
        else np.full(len(comb), 30.0, dtype=np.float64)
    )
    comb["bjd_mid"] = za.ztf_mjd_to_bjd_tdb_mid(comb["mjd"].to_numpy(dtype=np.float64), exptime, ra2000, dec2000)

    best = solved["best"]
    alt = solved["alt"]
    p_best = float(best["period_bjd_tdb"])
    t0 = float(best["t0_bjd_tdb"])
    p_alt = float(alt["period_d"])
    t0_alt = float(alt["t0_hjd"])

    fig, axes = plt.subplots(2, 2, figsize=(14.2, 9.2))
    ax_lc, ax_fold, ax_zoom, ax_alt = axes[0, 0], axes[0, 1], axes[1, 0], axes[1, 1]

    # Panel 1: Time series
    if not zg.empty:
        ax_lc.errorbar(zg["mjd"], zg["mag"], yerr=zg["magerr"], fmt="o", ms=2.7, alpha=0.65, color="#16a34a", elinewidth=0.6, label=f"ZTF zg (N={len(zg)})")
    if not zr.empty:
        ax_lc.errorbar(zr["mjd"], zr["mag"], yerr=zr["magerr"], fmt="s", ms=2.7, alpha=0.65, color="#dc2626", elinewidth=0.6, label=f"ZTF zr (N={len(zr)})")
    ax_lc.invert_yaxis()
    ax_lc.set_xlabel("MJD (days)")
    ax_lc.set_ylabel("ZTF Magnitude (mag)")
    ax_lc.set_title("1. ZTF Light Curve (catflags == 0)")
    ax_lc.grid(True, alpha=0.25)
    ax_lc.legend(loc="best", fontsize=8)

    # Panel 2: Full phase fold [0, 2] at best BJD_TDB period (per-OID aligned y_rel)
    for label, col, mkr in [("zg", "#16a34a", "o"), ("zr", "#dc2626", "s")]:
        sub = comb[comb["filtercode"] == label]
        if sub.empty:
            continue
        t_b = sub["bjd_mid"].to_numpy(dtype=np.float64)
        y_b = sub["y_rel"].to_numpy(dtype=np.float64)
        e_b = sub["magerr"].to_numpy(dtype=np.float64)
        ph = ((t_b - t0) / p_best) % 1.0
        ax_fold.errorbar(
            np.concatenate([ph, ph + 1.0]), np.concatenate([y_b, y_b]), yerr=np.concatenate([e_b, e_b]),
            fmt=mkr, ms=2.5, alpha=0.45, color=col, elinewidth=0.5, label=f"{label} rel"
        )
    ax_fold.invert_yaxis()
    ax_fold.set_xlim(0.0, 2.0)
    ax_fold.set_xlabel(f"Phase (P_BJD = {p_best:.7f} d)")
    ax_fold.set_ylabel(r"$\Delta$ mag")
    ax_fold.set_title("2. Full Phase-Folded Curve [0, 2] (Mid-Exposure BJD_TDB)")
    ax_fold.grid(True, alpha=0.25)
    ax_fold.legend(loc="best", fontsize=8)

    # Panel 3: Eclipse Zoom [-0.08, +0.08]
    for label, col, mkr in [("zg", "#16a34a", "o"), ("zr", "#dc2626", "s")]:
        sub = comb[comb["filtercode"] == label]
        if sub.empty:
            continue
        t_b = sub["bjd_mid"].to_numpy(dtype=np.float64)
        y_b = sub["y_rel"].to_numpy(dtype=np.float64)
        e_b = sub["magerr"].to_numpy(dtype=np.float64)
        dph = ((t_b - t0) / p_best + 0.5) % 1.0 - 0.5
        zm = np.abs(dph) <= 0.08
        if np.any(zm):
            ax_zoom.errorbar(dph[zm], y_b[zm], yerr=e_b[zm], fmt=mkr, ms=4.2, alpha=0.82, color=col, elinewidth=0.8, label=f"{label} (N={int(zm.sum())})")
    hw = float(best["core_half_phase"])
    ax_zoom.axvline(-hw, color="#475569", ls=":", lw=1.1, label=f"Core ±{hw:.3f} ({best['core_full_dur_min']:.1f} min)")
    ax_zoom.axvline(hw, color="#475569", ls=":", lw=1.1)
    ax_zoom.invert_yaxis()
    ax_zoom.set_xlim(-0.08, 0.08)
    ax_zoom.set_xlabel("Phase relative to primary minimum T0 (BJD_TDB)")
    ax_zoom.set_ylabel(r"$\Delta$ mag")
    ax_zoom.set_title("3. Eclipse Zoom [-0.08, +0.08] (WD+M Chromatic Signature)")
    ax_zoom.grid(True, alpha=0.25)
    ax_zoom.legend(loc="best", fontsize=8)

    # Panel 4: Alternative hypothesis zoom [-0.08, +0.08] + metadata summary
    for label, col, mkr in [("zg", "#16a34a", "o"), ("zr", "#dc2626", "s")]:
        sub = comb[comb["filtercode"] == label]
        if sub.empty:
            continue
        t_b = sub["bjd_mid"].to_numpy(dtype=np.float64)
        y_b = sub["y_rel"].to_numpy(dtype=np.float64)
        e_b = sub["magerr"].to_numpy(dtype=np.float64)
        dph = ((t_b - t0_alt) / p_alt + 0.5) % 1.0 - 0.5
        zm = np.abs(dph) <= 0.08
        if np.any(zm):
            ax_alt.errorbar(dph[zm], y_b[zm], yerr=e_b[zm], fmt=mkr, ms=3.5, alpha=0.72, color=col, elinewidth=0.6)
    ax_alt.invert_yaxis()
    ax_alt.set_xlim(-0.08, 0.08)
    ax_alt.set_xlabel(f"Alt phase ({solved['alt_label']})")
    ax_alt.set_ylabel(r"$\Delta$ mag")
    ax_alt.set_title(
        f"4. Alt Check: cap={int(alt['n_faint_captured'])}/{int(alt['n_faint_total'])}, base_in_core={int(alt['n_baseline_in_core'])}"
    )
    ax_alt.grid(True, alpha=0.25)

    sim_id = row_meta.get("simbad_main_id", "")
    sim_ot = row_meta.get("simbad_otype", "")
    sim_str = f"{sim_id} ({sim_ot})" if pd.notna(sim_id) and str(sim_id).strip() else "Not in SIMBAD"
    ra_s = f"{row_meta['ra_j2000']:.6f}" if pd.notna(row_meta.get("ra_j2000")) else f"{row_meta['ra']:.6f}"
    dec_s = f"{row_meta['dec_j2000']:.6f}" if pd.notna(row_meta.get("dec_j2000")) else f"{row_meta['dec']:.6f}"
    dg_s = f"{best['delta_g_mag']:.2f}" if np.isfinite(best["delta_g_mag"]) else "N/A"
    dr_s = f"{best['delta_r_mag']:.2f}" if np.isfinite(best["delta_r_mag"]) else "N/A"

    summary_box = "\n".join(
        [
            f"J2000: {ra_s}, {dec_s} | G={row_meta['phot_g_mean_mag']:.2f}, C={row_meta['bp_rp']:.3f}, M_G={row_meta['M_G']:.2f}",
            f"P(BJD_TDB) = {p_best:.7f} +/- {best['sigma_period_d']:.1e} d | T0(BJD_TDB) = {t0:.5f}",
            f"Captured: {int(best['n_faint_captured'])}/{int(best['n_faint_total'])} | Baseline in core: {int(best['n_baseline_in_core'])}",
            f"Depths: d_zg={dg_s} mag (N={int(best['n_g_in_core'])}), d_zr={dr_s} mag (N={int(best['n_r_in_core'])})",
            f"SIMBAD: {sim_str} | VSX<=5\": {bool(row_meta.get('in_vsx_3arcsec', False))}",
        ]
    )
    ax_alt.text(
        0.02, 0.03, summary_box, transform=ax_alt.transAxes, fontsize=7.8, family="monospace",
        verticalalignment="bottom",
        bbox={"boxstyle": "round,pad=0.35", "facecolor": "#f8fafc", "edgecolor": "#cbd5e1", "alpha": 0.93},
    )

    tag = "CONTROL" if sid == 1383821420340997248 else "CANDIDATE"
    fig.suptitle(f"Refined Eclipse Analysis [{tag}] — Gaia DR3 {sid}", fontsize=13, fontweight="bold")
    plt.tight_layout(rect=[0, 0, 1, 0.965])
    out_png.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(out_png, dpi=180)
    plt.close(fig)


def main() -> None:
    """Refine eclipse periods for the deep-valley targets and export updated diagnostic cards."""
    df_all = pd.read_csv(XMATCH_CSV)
    df_aud = pd.read_csv(AUDITED_CSV)
    aud_map = {int(r["source_id"]): r for _, r in df_aud.iterrows()}
    all_map = {int(r["source_id"]): r for _, r in df_all.iterrows()}

    records = []
    for sid in DEEP_VALLEY_TARGETS:
        meta = aud_map.get(sid, all_map[sid])
        solved = solve_eclipse_period(sid, meta)
        best = solved["best"]
        alt = solved["alt"]

        out_png = FIG_CAND_DIR / f"refined_{sid}.png"
        make_refined_card(sid, meta, solved, out_png)

        rec = {
            "source_id": sid,
            "is_control": sid == 1383821420340997248,
            "ra_j2000": float(meta["ra_j2000"]),
            "dec_j2000": float(meta["dec_j2000"]),
            "phot_g_mean_mag": float(meta["phot_g_mean_mag"]),
            "bp_rp": float(meta["bp_rp"]),
            "M_G": float(meta["M_G"]),
            "sigma_M_G": float(meta["sigma_M_G"]),
            "ruwe": float(meta["ruwe"]),
            "v_tan_kms": float(meta["v_tan_kms"]),
            "simbad_main_id": meta.get("simbad_main_id", ""),
            "simbad_otype": meta.get("simbad_otype", ""),
            "in_vsx_3arcsec": bool(meta.get("in_vsx_3arcsec", False)),
            "eclipse_threshold_mag": float(solved["thresh_mag"]),
            "period_bjd_tdb": best["period_bjd_tdb"],
            "sigma_period_d": best["sigma_period_d"],
            "period_ci_min_d": best["period_ci_min_d"],
            "period_ci_max_d": best["period_ci_max_d"],
            "period_interval_type": "GEOMETRIC_ZERO_BASELINE_CONSISTENCY",
            "t0_bjd_tdb": best["t0_bjd_tdb"],
            "period_d": best["period_d"],
            "t0_hjd": best["t0_hjd"],
            "period_hjd_bjd_diff_d": best["period_hjd_bjd_diff_d"],
            "r_stat": best["r_stat"],
            "n_faint_captured": int(best["n_faint_captured"]),
            "n_faint_total": int(best["n_faint_total"]),
            "core_half_phase": best["core_half_phase"],
            "core_full_dur_min": best["core_full_dur_min"],
            "n_baseline_in_core": int(best["n_baseline_in_core"]),
            "delta_g_mag": best["delta_g_mag"],
            "delta_r_mag": best["delta_r_mag"],
            "n_g_ecl": int(best["n_g_in_core"]),
            "n_r_ecl": int(best["n_r_in_core"]),
            "alt_label": solved["alt_label"],
            "alt_n_faint_captured": int(alt["n_faint_captured"]),
            "alt_n_baseline_in_core": int(alt["n_baseline_in_core"]),
            "clean_eclipse_lock": (
                best["n_faint_captured"] >= 5
                and (best["n_faint_captured"] / max(best["n_faint_total"], 1)) >= 0.70
                and best["n_baseline_in_core"] == 0
            ),
        }
        records.append(rec)
        print(
            f"{sid}: P_bjd={rec['period_bjd_tdb']:.8f}±{rec['sigma_period_d']:.1e} d | "
            f"cap={rec['n_faint_captured']}/{rec['n_faint_total']} | "
            f"base_in_core={rec['n_baseline_in_core']} | "
            f"d_g={rec['delta_g_mag']:.2f}(N={rec['n_g_ecl']}), d_r={rec['delta_r_mag']:.2f}(N={rec['n_r_ecl']}) | "
            f"LOCK={rec['clean_eclipse_lock']}"
        )

    df_out = pd.DataFrame(records)
    df_out.to_csv(REFINED_CSV, index=False)
    print(f"\nSaved refined eclipser table to {REFINED_CSV}")


if __name__ == "__main__":
    main()
