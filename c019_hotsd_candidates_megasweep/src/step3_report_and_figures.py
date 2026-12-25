"""Phase 3 (Color #19): Generate 4 publication figures, bilingual report, and README.

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

SRC_DIR = Path(__file__).resolve().parent
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from hotsd_cand_math import (
    BUCKET_CONTAMINANT_ALIAS_OR_BLEND,
    BUCKET_HW_VIR_OR_REFLECTION,
    BUCKET_QUIET_OR_LOW_ZTF,
    BUCKET_SDBV_PULSATOR_OR_ROT,
    BUCKET_ULTRACOMPACT_SDB_WD,
    SAFE_NA_VALUES,
)

C19_ROOT = Path(__file__).resolve().parents[1]
RAW_ZTF_DIR = C19_ROOT / "data" / "raw" / "ztf"
PROC_DIR = C19_ROOT / "data" / "processed"
FIG_DIR = C19_ROOT / "figures"
REP_DIR = C19_ROOT / "reports"

MASTER_CSV = PROC_DIR / "color19_hotsd_cand_master.csv"
CLEAN_CSV = PROC_DIR / "c019_clean_discoveries_master.csv"
SUMMARY_JSON = REP_DIR / "c019_phase2_summary.json"
PHASE1_JSON = PROC_DIR / "phase1_summary.json"
REPORT_MD = REP_DIR / "c019_final_report.md"
README_MD = C19_ROOT / "README.md"

C_B1 = "#d62728"
C_B2 = "#1f77b4"
C_B3 = "#2ca02c"
C_B4 = "#ff7f0e"
C_B5 = "#7f7f7f"
C_G = "#00897b"
C_R = "#c62828"


def _to_f(val: Any) -> float:
    try:
        x = float(val)
    except (TypeError, ValueError):
        return float("nan")
    return x if math.isfinite(x) else float("nan")


def _clean_s(val: Any, fallback: str = "—") -> str:
    if val is None or (isinstance(val, float) and not math.isfinite(val)):
        return fallback
    s = str(val).strip()
    if not s or s.lower() == "nan":
        return fallback
    return s


def _load_ztf_aligned(sid: str) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray] | None:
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
    t_p, y_p, g_p, r_p = [], [], [], []
    for (fc, _oid), grp in z.groupby(["filtercode", "oid"]):
        if len(grp) < 3 or fc not in ("zg", "zr"):
            continue
        m = pd.to_numeric(grp["mag"], errors="coerce").to_numpy(dtype=np.float64)
        tt = pd.to_numeric(grp["mjd"], errors="coerce").to_numpy(dtype=np.float64)
        ok = np.isfinite(tt) & np.isfinite(m)
        if int(ok.sum()) < 3:
            continue
        t_p.append(tt[ok])
        y_p.append(m[ok] - float(np.median(m[ok])))
        g_p.append(np.full(int(ok.sum()), fc == "zg", dtype=bool))
        r_p.append(np.full(int(ok.sum()), fc == "zr", dtype=bool))
    if not t_p:
        return None
    return np.concatenate(t_p), np.concatenate(y_p), np.concatenate(g_p), np.concatenate(r_p)


def _setup_style() -> None:
    plt.rcParams.update({
        "font.size": 10,
        "axes.titlesize": 11.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 10,
        "legend.fontsize": 8.5,
        "figure.facecolor": "white",
        "axes.facecolor": "#fafafa",
        "axes.grid": True,
        "grid.alpha": 0.28,
        "grid.linestyle": "--",
    })


def make_fig1(summary: dict[str, Any]) -> None:
    bc = summary["bucket_counts"]
    cc = summary["class_counts"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.0, 5.8))
    fig.suptitle(
        "Color #19: Culpan+22 Hot Subdwarf Candidates (N = 26,955 Disjoint from c016) — 5-Bucket Audit & Empirical Traps",
        fontsize=12.8, fontweight="bold", y=0.99,
    )

    labels_b = [
        "Quiet / Low ZTF (<40 ep.)",
        "Contaminant / Alias / Blend",
        "HW Vir / Eclipser / Reflection",
        "sdBV Pulsator / Rotator / Mimic",
        "Ultra-compact sdB+WD / LISA",
    ]
    vals_b = [
        bc[BUCKET_QUIET_OR_LOW_ZTF],
        bc[BUCKET_CONTAMINANT_ALIAS_OR_BLEND],
        bc[BUCKET_HW_VIR_OR_REFLECTION],
        bc[BUCKET_SDBV_PULSATOR_OR_ROT],
        bc[BUCKET_ULTRACOMPACT_SDB_WD],
    ]
    cols_b = [C_B5, C_B4, C_B2, C_B3, C_B1]
    y_pos = np.arange(len(labels_b))
    bars = ax1.barh(y_pos, vals_b, color=cols_b, edgecolor="black", linewidth=0.6)
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels(labels_b)
    ax1.invert_yaxis()
    ax1.set_xscale("log")
    ax1.set_xlim(5, 260000)
    ax1.set_xlabel("Number of sources (log scale)")
    ax1.set_title("A. Final 5-Bucket Classification (N = 26,955)")
    for b, v in zip(bars, vals_b):
        pct = 100.0 * v / summary["n_total"]
        ax1.text(v * 1.18, b.get_y() + b.get_height() / 2, f"{v:,} ({pct:.2f}%)", va="center", fontsize=8.8, fontweight="bold")

    trap_items = [
        ("Trap #5: Gaia ≤30″ blends/halos", cc.get("BLIND_FP_HALO_OR_BLEND", 0), "#d95f02"),
        ("Low LONO / single-band guard", cc.get("BLIND_FP_LOW_LONO_OR_SINGLE_BAND", 0), "#7570b3"),
        ("CV outbursters (max_bright≥0.55)", cc.get("BLIND_FP_CV_OUTBURST_CONTAMINANT", 0), "#e7298a"),
        ("Trap #14: BLS flat-core veto", cc.get("BLIND_FP_FLAT_CORE", 0), "#1b9e77"),
        ("Trap #17: Inverted box / dither", cc.get("BLIND_FP_INVERTED_BOX_OR_DITHER_DROPOUT", 0), "#e6ab02"),
        ("Out-of-band diurnal beats", cc.get("BLIND_FP_DIURNAL_BEAT_ALIAS", 0), "#a6761d"),
        ("Trap #3: Multi-OID offset ≥0.15", cc.get("BLIND_FP_OID_OFFSET", 0), "#666666"),
        ("Trap #14/15: Lunar beat forest", cc.get("BLIND_FP_LUNAR_BEAT_FOREST", 0), "#1f78b4"),
        ("Trap #18: Chance dip align (ng≤4)", cc.get("BLIND_FP_CHANCE_DIP_ALIGNMENT", 0), "#d62728"),
    ]
    t_lab = [x[0] for x in trap_items]
    t_val = [x[1] for x in trap_items]
    t_col = [x[2] for x in trap_items]
    yt = np.arange(len(t_lab))
    bt = ax2.barh(yt, t_val, color=t_col, edgecolor="black", linewidth=0.55)
    ax2.set_yticks(yt)
    ax2.set_yticklabels(t_lab, fontsize=8.8)
    ax2.invert_yaxis()
    ax2.set_xscale("log")
    ax2.set_xlim(5, 11000)
    ax2.set_xlabel("Sources eliminated (log scale)")
    ax2.set_title(f"B. Bucket 4 False-Positive Removal (N = {bc[BUCKET_CONTAMINANT_ALIAS_OR_BLEND]:,})")
    for b, v in zip(bt, t_val):
        ax2.text(v * 1.18, b.get_y() + b.get_height() / 2, f"{v:,}", va="center", fontsize=8.8, fontweight="bold")

    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(FIG_DIR / "fig1_hotsd_cand_5bucket_and_traps.png", dpi=170)
    plt.close(fig)


def make_fig2(df_clean: pd.DataFrame) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.2, 5.9))
    fig.suptitle(
        "Color #19: Clean Discoveries (N = 707) — Period–Amplitude Landscape & Hypothetical sdB+WD GW Bounds",
        fontsize=12.6, fontweight="bold", y=0.99,
    )

    styles = [
        ("BLIND_SDBV_GMODE_OR_ROTATOR", C_B3, "o", 18, 0.55, "sdBV g-mode / rotator (208)"),
        ("BLIND_SDA_SXPHE_OR_COOL_MIMIC", "#8c564b", "s", 34, 0.85, "Cool sdA / SX Phe mimic (7)"),
        ("BLIND_SDBV_PMODE_PULSATOR", "#17becf", "^", 55, 0.95, "Rapid sdBV p-mode (4)"),
        ("BLIND_REFLECTION_SDB_DM_BD", "#4e79a7", "o", 24, 0.65, "Reflection / EB / EW (349)"),
        ("BLIND_HW_VIR_SUBDAY_ECLIPSER", "#0b3c5d", "D", 32, 0.85, "HW Vir / sub-day eclipser (111)"),
        ("BLIND_LONGP_DETACHED_ECLIPSER", "#9467bd", "P", 48, 0.90, "Long-P eclipser (12, Trap #18)"),
        ("BLIND_ULTRACOMPACT_SDB_WD", C_B1, "*", 125, 0.98, "Ultra-compact sdB+WD cand (16)"),
    ]
    for cls, col, mkr, sz, alp, lab in styles:
        sub = df_clean[df_clean["blind_class"] == cls]
        p = pd.to_numeric(sub["primary_period_d"], errors="coerce") * 1440.0
        a = pd.to_numeric(sub["primary_amp_or_depth_mag"], errors="coerce")
        ok = np.isfinite(p) & np.isfinite(a) & (p > 0) & (a > 0)
        ax1.scatter(p[ok], a[ok], s=sz, c=col, marker=mkr, alpha=alp, edgecolors="black", linewidths=0.35, label=lab)

    # Highlight UX UMa P/k fix.
    ux = df_clean[df_clean["source_id"] == "1559987685901122304"]
    if len(ux):
        px, ax_v = float(ux.iloc[0]["primary_period_d"]) * 1440.0, float(ux.iloc[0]["primary_amp_or_depth_mag"])
        ax1.annotate("UX UMa\n(P/k 2×→1×)", xy=(px, ax_v), xytext=(px * 1.55, ax_v * 1.15),
                     fontsize=7.8, fontweight="bold", arrowprops=dict(arrowstyle="->", lw=0.85, color="#222"),
                     bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#aaa", alpha=0.92))

    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xlim(5.0, 22000.0)
    ax1.set_ylim(0.005, 4.0)
    ax1.set_xlabel("Primary period (minutes, log scale)")
    ax1.set_ylabel("ZTF amp / eclipse depth (mag, log scale)")
    ax1.set_title("A. Period vs. Amplitude/Depth (All 4 Engines)")
    ax1.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=7.6)

    # Panel B: Hypothetical detached 0.47 + 0.55 Msun sdB+WD GW plot (B1+B2 non-CV ONLY).
    gw = df_clean[
        df_clean["final_bucket"].isin([BUCKET_ULTRACOMPACT_SDB_WD, BUCKET_HW_VIR_OR_REFLECTION])
        & np.isfinite(pd.to_numeric(df_clean["tau_gw_sdbwd_hyp_myr"], errors="coerce"))
        & np.isfinite(pd.to_numeric(df_clean["lisa_fgw_mhz"], errors="coerce"))
    ].copy()
    gw_b2_r = gw[gw["blind_class"] == "BLIND_REFLECTION_SDB_DM_BD"]
    gw_b2_s = gw[gw["blind_class"] == "BLIND_HW_VIR_SUBDAY_ECLIPSER"]
    gw_b1 = gw[gw["final_bucket"] == BUCKET_ULTRACOMPACT_SDB_WD]

    ax2.scatter(gw_b2_r["lisa_fgw_mhz"], gw_b2_r["tau_gw_sdbwd_hyp_myr"], s=20, c="#4e79a7", alpha=0.45, label=f"B2 refl./EW/R (n={len(gw_b2_r)}, illustrative)")
    ax2.scatter(gw_b2_s["lisa_fgw_mhz"], gw_b2_s["tau_gw_sdbwd_hyp_myr"], s=32, c="#0b3c5d", marker="D", alpha=0.78, edgecolors="white", linewidths=0.3, label=f"B2 HW Vir/sub-day (n={len(gw_b2_s)}, hyp.)")
    ax2.scatter(gw_b1["lisa_fgw_mhz"], gw_b1["tau_gw_sdbwd_hyp_myr"], s=135, c=C_B1, marker="*", edgecolors="black", linewidths=0.5, label=f"B1 ultra-compact (n={len(gw_b1)}; 1 DQ excl.)")
    ax2.axhline(13800.0, color="#333", linestyle="--", linewidth=1.2, label="Hubble time (13.8 Gyr)")

    # Clean non-overlapping callouts for standout B1 sources.
    callouts = {
        "3223663226718611328": ("PTF J0533+0209 (20.6m)", (0.48, 0.42)),
        "1988156068027106304": ("ZTF J2228+4949 (28.6m)", (0.38, 1.85)),
        "3498412078485447552": ("3498412... (45.0m, new)", (0.14, 7.2)),
        "3676378347657537664": ("3676378... (61.3m, new)", (0.095, 22.0)),
        "4470568614447387776": ("4470568... (72.1m, auto)", (0.068, 62.0)),
        "1866796475676061056": ("1866796... (178.2m)", (0.042, 340.0)),
    }
    for sid, (txt, (xt, yt)) in callouts.items():
        r = gw_b1[gw_b1["source_id"] == sid]
        if len(r):
            xv, yv = float(r.iloc[0]["lisa_fgw_mhz"]), float(r.iloc[0]["tau_gw_sdbwd_hyp_myr"])
            ax2.annotate(txt, xy=(xv, yv), xytext=(xt, yt), fontsize=7.5, fontweight="bold",
                         arrowprops=dict(arrowstyle="->", lw=0.75, color="#333"),
                         bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#bbb", alpha=0.88))

    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xlim(0.02, 2.2)
    ax2.set_ylim(0.25, 2.5e5)
    ax2.set_xlabel("Gravitational-wave frequency f_GW = 2 / P_orb (mHz)")
    ax2.set_ylabel("Hypothetical τ_GW (Myr, 0.47+0.55 M☉ detached)")
    ax2.set_title("B. Hypothetical sdB+WD Merger Times (Non-CV B1+B2 Only)")
    ax2.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.5)
    ax2.text(
        0.03, 0.03,
        "Note: 21 known VSX CVs (incl. BG CMi) set to NaN.\nB2 sdB+dM/EW/R masses differ; curve is an upper/ref. bound.",
        transform=ax2.transAxes, fontsize=7.3, va="bottom",
        bbox=dict(boxstyle="round,pad=0.25", fc="#fff8e1", ec="#d4a017", alpha=0.9),
    )

    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(FIG_DIR / "fig2_period_amp_and_hyp_lisa_gw.png", dpi=170)
    plt.close(fig)


def make_fig3(df_clean: pd.DataFrame) -> None:
    showcase = [
        ("3223663226718611328", "PTF J0533+0209 (IBWD+ELL, known)", C_B1),
        ("1988156068027106304", "ZTF J2228+4949 (IBWD, known)", C_B1),
        ("4470568614447387776", "4470568614447387776 (VSX_GAIA_AUTO)", C_B1),
        ("3676378347657537664", "3676378347657537664 (NOT_IN_VSX)", C_B1),
        ("1559987685901122304", "UX UMa (P/k 2×→1× exact, EA/WD+NL)", C_B2),
        ("404233147851724928", "404233147851724928 (P/k 2×→1×, new)", C_B2),
    ]
    fig, axes = plt.subplots(2, 3, figsize=(15.0, 8.2))
    fig.suptitle(
        "Color #19: Phase-Folded ZTF DR Showcase (Top Ultra-Compact & P/k-Resolved Eclipsers)",
        fontsize=13.0, fontweight="bold", y=0.985,
    )
    for ax, (sid, title_prefix, hdr_col) in zip(axes.ravel(), showcase):
        sub = df_clean[df_clean["source_id"] == sid]
        if not len(sub):
            ax.set_title(f"{sid} (missing)")
            continue
        r = sub.iloc[0]
        p_d = float(r["primary_period_d"])
        t0 = _to_f(r["primary_t0_mjd_utc"])
        lono = _to_f(r["primary_score"])
        gmag = _to_f(r["phot_g_mean_mag"])
        lc = _load_ztf_aligned(sid)
        if lc is None:
            ax.set_title(f"{sid} (no ZTF)")
            continue
        t, y, is_g, is_r = lc
        if not math.isfinite(t0):
            t0 = float(t[0])
        ph = ((t - t0 + 0.5 * p_d) % p_d) / p_d - 0.5
        ph2 = np.concatenate([ph, ph + 1.0])
        y2 = np.concatenate([y, y])
        g2 = np.concatenate([is_g, is_g])
        r2 = np.concatenate([is_r, is_r])
        ax.scatter(ph2[g2], y2[g2], s=6, c=C_G, alpha=0.45, label="zg")
        ax.scatter(ph2[r2], y2[r2], s=6, c=C_R, alpha=0.42, label="zr")
        ax.invert_yaxis()
        ax.set_xlim(-0.5, 1.5)
        ylo, yhi = np.nanpercentile(y, [0.5, 99.7])
        pad = max(0.03, 0.14 * (yhi - ylo))
        ax.set_ylim(yhi + pad, ylo - pad)
        ax.set_xlabel("Orbital phase (2 cycles)")
        ax.set_ylabel("Δmag (per-OID aligned)")
        p_str = f"{p_d * 1440.0:.2f} min" if p_d < 0.12 else f"{p_d * 24.0:.3f} h"
        ax.set_title(f"{title_prefix}\nP = {p_str} · G = {gmag:.2f} · score = {lono:.1f}", fontsize=9.2, color=hdr_col)
        ax.legend(loc="upper right", markerscale=2.0, frameon=True, framealpha=0.85, fontsize=7.5)

    fig.tight_layout(rect=(0, 0, 1, 0.945))
    fig.savefig(FIG_DIR / "fig3_top_ultracompact_and_hwvir_showcase.png", dpi=170)
    plt.close(fig)


def make_fig4(df_all: pd.DataFrame, summary: dict[str, Any]) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.0, 5.8))
    fig.suptitle(
        "Color #19: Gaia DR3 Dereddened CMD & Blind Independent AAVSO VSX Benchmark",
        fontsize=12.6, fontweight="bold", y=0.99,
    )

    bg_x = pd.to_numeric(df_all["bprp0"], errors="coerce")
    bg_y = pd.to_numeric(df_all["mg_abs"], errors="coerce")
    ok_bg = np.isfinite(bg_x) & np.isfinite(bg_y) & (bg_x > -1.0) & (bg_x < 2.2) & (bg_y > -2.0) & (bg_y < 14.5)
    ax1.scatter(bg_x[ok_bg], bg_y[ok_bg], s=3, c="#bbbbbb", alpha=0.22, rasterized=True, label=f"All Culpan+22 (n={int(ok_bg.sum()):,})")

    for bkt, col, mkr, sz, lab in (
        (BUCKET_SDBV_PULSATOR_OR_ROT, C_B3, "o", 18, "B3 pulsator/rotator/mimic (219)"),
        (BUCKET_HW_VIR_OR_REFLECTION, C_B2, "D", 20, "B2 HW Vir/eclipser/refl. (472)"),
        (BUCKET_ULTRACOMPACT_SDB_WD, C_B1, "*", 110, "B1 ultra-compact cand (16)"),
    ):
        sub = df_all[df_all["final_bucket"] == bkt]
        xx = pd.to_numeric(sub["bprp0"], errors="coerce")
        yy = pd.to_numeric(sub["mg_abs"], errors="coerce")
        ok = np.isfinite(xx) & np.isfinite(yy) & (xx > -1.0) & (xx < 2.2) & (yy > -2.0) & (yy < 14.5)
        ax1.scatter(xx[ok], yy[ok], s=sz, c=col, marker=mkr, alpha=0.82, edgecolors="black", linewidths=0.3, label=lab)

    ax1.axvline(0.05, color="#555", linestyle=":", linewidth=1.1, label="GSPPHOT blue gate (≤+0.05)")
    ax1.invert_yaxis()
    ax1.set_xlim(-0.80, 0.78)
    ax1.set_ylim(13.8, -1.5)
    ax1.set_xlabel("(BP − RP)₀ (GSPPHOT when available; else BP−RP)")
    ax1.set_ylabel("Absolute magnitude M_G (mag)")
    ax1.set_title("A. Gaia DR3 CMD (Hot Subdwarf & WD Locus)")
    ax1.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=7.8)

    vb = summary["vsx_benchmark"]
    cats = [
        "Indep. VSX eclipsers\n(recovered in B1+B2)",
        "Indep. VSX eclipsers\n(any clean B1–B3)",
        "Indep. VSX CVs\n(kept out of B1)",
        "VSX period exact\n(1.00× ± 2%)",
        "VSX period exact\nor 0.50× (EW/ELL)",
    ]
    nums = [
        vb["vsx_eclipsers_recovered_b12"],
        vb["vsx_eclipsers_recovered_any_clean"],
        vb["vsx_cvs_kept_out_of_b1"],
        vb["vsx_period_exact_1x"],
        vb["vsx_period_exact_1x"] + vb["vsx_period_half_0p5x"],
    ]
    dens = [
        vb["vsx_eclipsers_total"],
        vb["vsx_eclipsers_total"],
        vb["vsx_cvs_total"],
        vb["vsx_period_compared"],
        vb["vsx_period_compared"],
    ]
    pcts = [100.0 * n / max(d, 1) for n, d in zip(nums, dens)]
    bcols = [C_B2, "#4e79a7", C_B3, "#1b9e77", "#66a61e"]
    yc = np.arange(len(cats))
    bars = ax2.barh(yc, pcts, color=bcols, edgecolor="black", linewidth=0.6)
    ax2.set_yticks(yc)
    ax2.set_yticklabels(cats, fontsize=8.8)
    ax2.invert_yaxis()
    ax2.set_xlim(0, 134)
    ax2.set_xlabel("Percentage (%)")
    ax2.set_title("B. Blind Independent AAVSO VSX Benchmark (Zero VSX in Classifier)")
    for b, n, d, p in zip(bars, nums, dens, pcts):
        ax2.text(p + 1.8, b.get_y() + b.get_height() / 2, f"{n}/{d} ({p:.1f}%)", va="center", fontsize=9.0, fontweight="bold")

    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(FIG_DIR / "fig4_cmd_dereddening_and_vsx_benchmark.png", dpi=170)
    plt.close(fig)


def write_report_and_readme(df_clean: pd.DataFrame, summary: dict[str, Any], p1: dict[str, Any]) -> None:
    bc = summary["bucket_counts"]
    cc = summary["class_counts"]
    vb = summary["vsx_benchmark"]
    gwb = summary["lisa_gw_breakdown"]

    # Build full Bucket 1 table (zero literal 'nan'!).
    b1_rows = []
    for r in summary["top_ultracompact_b1"]:
        tau_s = f"{r['tau_gw_sdbwd_hyp_myr']:.1f}" if r["tau_gw_sdbwd_hyp_myr"] is not None else "—"
        vn = _clean_s(r.get("vsx_name"))
        vt = _clean_s(r.get("vsx_type"))
        prov = _clean_s(r.get("vsx_provenance"))
        b1_rows.append(
            f"| `{r['source_id']}` | {r['gmag']:.2f} | {r['bprp0']:+.3f} (`{r['bprp0_source']}`) | "
            f"{r['period_min']:.2f} | {tau_s} | {r['amp_mag']:.3f} | {r['lono_score']:.1f} | `{prov}` | {vn} | {vt} |"
        )

    pk_df = df_clean[pd.to_numeric(df_clean["sub_bls_divisor_k"], errors="coerce") > 1].sort_values("primary_period_d")
    pk_rows = []
    for _, r in pk_df.iterrows():
        pk_rows.append(
            f"| `{r['source_id']}` | `{int(float(r['sub_bls_divisor_k']))}` | {float(r['primary_period_d']):.6f} d ({float(r['primary_period_d'])*1440:.2f} m) | "
            f"{float(r['primary_score']):.1f} | `{_clean_s(r['vsx_provenance'])}` | {_clean_s(r['vsx_name'])} | {_clean_s(r['vsx_type'])} | {_clean_s(r['vsx_period_d'])} |"
        )

    lp_df = df_clean[df_clean["blind_class"] == "BLIND_LONGP_DETACHED_ECLIPSER"].sort_values("long_bls_n_nights")
    lp_rows = []
    for _, r in lp_df.iterrows():
        pf = _to_f(r["long_bls_perm_fap"])
        pf_s = f"{pf:.3f}" if math.isfinite(pf) else "— (`ng ≥ 5`)"
        lp_rows.append(
            f"| `{r['source_id']}` | {int(float(r['long_bls_n_nights']))} | {float(r['primary_period_d']):.4f} d | "
            f"{float(r['primary_amp_or_depth_mag']):.3f} | {float(r['primary_score']):.1f} | {pf_s} | "
            f"`{_clean_s(r['vsx_provenance'])}` | {_clean_s(r['vsx_name'])} | {_clean_s(r['vsx_type'])} |"
        )

    report_lines = [
        "# Color #19 — Unified 4-Engine `2 min – 30 d` Mega-Sweep of 26,955 Culpan+22 Hot Subdwarf Candidates (`v1.0`)",
        "",
        "**Author:** Bustabad Alonso, Luis ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353)) · **GitHub:** [@luisbustabad-inv](https://github.com/luisbustabad-inv)",
        "**License:** CC-BY 4.0 (tables, figures, report) · MIT (code, tests)",
        "",
        "---",
        "",
        "## 1. Sample Funnel & Data Integrity",
        "",
        "- **Parent catalog:** Culpan et al. (2022) `J/A+A/662/A40/hotsd` (Harvard VizieR): `61,585` all-sky hot subdwarf candidates → `31,106` ZTF-visible (`dec > -28°`, `G ≤ 20.0`) → `4,151` overlapping Color #16 (`knownhsd`) excluded → **`26,955` strictly disjoint candidates** (`0` overlap with `c016`).",
        f"- **Gaia DR3 astrometry & `≤ 30″` neighbor cones (IRSA `TAP_UPLOAD`):** `26,955 / 26,955` exact 64-bit `source_id` matches (`{summary['n_halo_contaminated']:,}` blends/halos, `{summary['n_physical_wide_companions']:,}` physical wide companions, **`min_sep = 0.5718\"`**, `0` self-matches).",
        f"- **Extinction-corrected color:** `{summary['n_bprp0_gspphot']:,}` targets carry Gaia DR3 `GSPPHOT` `E(BP-RP)` (`bprp0_source = GAIA_GSPPHOT`); remaining sources carry explicit provenance (`UNCORRECTED_HIGH_LAT` / `UNCORRECTED_LOW_LAT`).",
        f"- **AAVSO VSX (Harvard VizieR, J2000):** `26,955 / 26,955` queried with `keep_default_na=False` (Trap #13 `\"NA\"` preserved); `VSX_GAIA_AUTO` rows excluded from independent ground truth.",
        f"- **SNAD ZTF DR light curves:** `{p1['n_ztf_cached_files']:,}` cached (`{p1['n_ztf_reused_local']}` reused local + `{p1['n_ztf_downloaded']:,}` downloaded, **`{p1['n_ztf_download_errors']}` download errors**; `{p1['n_ztf_with_points']:,}` with points, **`{summary['n_ztf_ge40_epochs']:,}` with `≥ 40` epochs**).",
        f"- **4-engine sweep runtime:** `3.11 h` on 36 CPU cores (`108/108` chunks, `0` errors).",
        "",
        "## 2. Final 5-Bucket Classification (`N = 26,955`)",
        "",
        "| Bucket | Count | % |",
        "|---|---:|---:|",
        f"| `{BUCKET_ULTRACOMPACT_SDB_WD}` | **{bc[BUCKET_ULTRACOMPACT_SDB_WD]:,}** | {100*bc[BUCKET_ULTRACOMPACT_SDB_WD]/summary['n_total']:.2f}% |",
        f"| `{BUCKET_HW_VIR_OR_REFLECTION}` | **{bc[BUCKET_HW_VIR_OR_REFLECTION]:,}** | {100*bc[BUCKET_HW_VIR_OR_REFLECTION]/summary['n_total']:.2f}% |",
        f"| `{BUCKET_SDBV_PULSATOR_OR_ROT}` | **{bc[BUCKET_SDBV_PULSATOR_OR_ROT]:,}** | {100*bc[BUCKET_SDBV_PULSATOR_OR_ROT]/summary['n_total']:.2f}% |",
        f"| `{BUCKET_CONTAMINANT_ALIAS_OR_BLEND}` | **{bc[BUCKET_CONTAMINANT_ALIAS_OR_BLEND]:,}** | {100*bc[BUCKET_CONTAMINANT_ALIAS_OR_BLEND]/summary['n_total']:.2f}% |",
        f"| `{BUCKET_QUIET_OR_LOW_ZTF}` | **{bc[BUCKET_QUIET_OR_LOW_ZTF]:,}** | {100*bc[BUCKET_QUIET_OR_LOW_ZTF]/summary['n_total']:.2f}% |",
        "",
        f"**Total clean discoveries:** **`{summary['n_clean_discoveries']:,}`** (**`{summary['n_clean_absent_from_indep_vsx']:,}`** absent from independent AAVSO VSX: `{summary['n_clean_not_in_vsx']:,}` `NOT_IN_VSX` + `{summary['n_clean_gaia_auto']:,}` `VSX_GAIA_AUTO`).",
        "",
        "![5-bucket breakdown and empirical traps](../figures/fig1_hotsd_cand_5bucket_and_traps.png)",
        "",
        "## 3. All 16 Ultra-Compact `sdB+WD` / LISA Candidate Pool (Bucket 1)",
        "",
        "> **Honest spectroscopic caveat:** Because `classify_hotsd_cand` is strictly blind to VSX labels and `bprp0` is uncorrected at low Galactic latitude when `GSPPHOT` is absent, this **photometric candidate pool (`N = 16`)** contains: **5 known `IBWD`/AM CVn ultra-compact binaries** (`PTF J0533+0209`, `ES Cet`, `ZTF J2228+4949`, `MGAB-V248`, `NADA-V123`), **1 `DQ+E` intermediate-polar spin mimic** (`BG CMi`, `τ_GW` explicitly set to `NaN`), **1 `DSCT` pulsator** (`ASASSN-V J072531.69-052307.6`), **1 `R:` reflection system** (`ZTF J195507.54+182913.8`), and **8 unvetted candidates (`6` `NOT_IN_VSX` + `2` `VSX_GAIA_AUTO`) pending spectroscopy**.",
        "",
        "| `source_id` | G | `(BP−RP)₀` (source) | `P_orb` (min) | Hyp. `τ_GW` (Myr) | Amp (mag) | Score | Provenance | VSX Name | VSX Type |",
        "|---|---:|---|---:|---:|---:|---:|---|---|---|",
        *b1_rows,
        "",
        "> **Caveat on `tau_gw_sdbwd_hyp_myr`:** Computed under the hypothetical detached **`0.47 + 0.55 M☉ sdB+WD`** Peters (1964) assumption for **Buckets 1 & 2 non-CV sources only** (`N = 301` `< 13.8 Gyr`: `15` B1 + `75` B2 sub-day eclipsers + `211` B2 reflection/EW/R; **`21` known VSX CVs suppressed to `NaN`**, and all Bucket 3 pulsators/rotators set to `NaN`). For `sdB+dM`/`EW`/`R` binaries in Bucket 2, `τ_GW` is strictly an illustrative upper/reference bound — mass transfer and lower companion masses govern real evolution.",
        "",
        "![Period-amplitude landscape and hypothetical GW bounds](../figures/fig2_period_amp_and_hyp_lisa_gw.png)",
        "",
        "## 4. `P/k` Submultiple Fixes & Trap #18 Sparse Long-Period Null Test",
        "",
        f"### 4.1 Sub-day `P/k` Submultiple Resolution (`{summary['n_sub_bls_submultiples_resolved']}` Fixed)",
        "",
        "Using `_is_diurnal_integer_alias` (avoiding lunar-sideband over-masking at `5.0846 c/d` that blocked `UX UMa`), `resolve_bls_submultiple_period` resolved **`7/111`** sub-day BLS detections from `2×` to their fundamental period, increasing exact VSX period matches in B1+B2 from **`94/139` to `97/139`** (`2×` mismatches halved `8 → 4`):",
        "",
        "| `source_id` | `div_k` | Resolved `P` | Score | Provenance | VSX Name | VSX Type | VSX `P` (d) |",
        "|---|---:|---|---:|---|---|---|---|",
        *pk_rows,
        "",
        f"### 4.2 Trap #18 Geometric Permutation Null Test (`{summary['n_trap18_chance_dip_rejected']}/{summary['n_trap18_sparse_tested']}` Sparse Rejected)",
        "",
        f"On all **`{summary['n_trap18_sparse_tested']}`** sparse (`long_bls_n_nights ≤ 4`) `1.025–30 d` `BLIND_LONGP_DETACHED_ECLIPSER` triggers, a 200-trial exact zero-flat-core geometric permutation null test (`k_dip = max(n_dip4_nights, n_nights_obs)`) yielded a **median chance probability of `{summary['trap18_median_perm_fap']:.3f}`**, rejecting **`{summary['n_trap18_chance_dip_rejected']}`** chance alignments (`BLIND_FP_CHANCE_DIP_ALIGNMENT`, including the `DSCT|GDOR|SXPHE` mimic `509488266409862784`). **`12` clean long-period eclipsers survive** (`2` sparse passing `p_chance ≤ 0.05` + `10` multi-night `ng ≥ 6`):",
        "",
        "| `source_id` | `ng` | `P` (d) | Depth (mag) | `LONO` | Trap #18 `p_chance` | Provenance | VSX Name | VSX Type |",
        "|---|---:|---:|---:|---:|---:|---|---|---|",
        *lp_rows,
        "",
        "![Phase-folded ZTF DR showcase](../figures/fig3_top_ultracompact_and_hwvir_showcase.png)",
        "",
        "## 5. Blind Independent AAVSO VSX Benchmark & Trap Counts",
        "",
        f"- **Eclipsers (`EA/EB/EW/E/HW`, `CLEAN`, `n_ztf ≥ 40`):** **`{vb['vsx_eclipsers_recovered_b12']}/{vb['vsx_eclipsers_total']}` (`{vb['vsx_eclipsers_recovered_b12_pct']}%`)** in Buckets 1+2 (`{vb['vsx_eclipsers_recovered_any_clean']}/{vb['vsx_eclipsers_total']}` in any clean bucket B1–B3).",
        f"- **CVs / novalikes kept out of Bucket 1:** **`{vb['vsx_cvs_kept_out_of_b1']}/{vb['vsx_cvs_total']}`** (`{vb['vsx_cvs_flagged_outburster']}` explicitly flagged as `BLIND_FP_CV_OUTBURST_CONTAMINANT`).",
        f"- **Period ratios (B1+B2 vs. indep. VSX, `N = {vb['vsx_period_compared']}`):** **`{vb['vsx_period_exact_1x']}` exact (`1.00× ± 2%`)**, `{vb['vsx_period_half_0p5x']}` at `0.50×` (classic `EW`/contact binary double-wave LS detection), `{vb['vsx_period_double_2x']}` at `2.00×`.",
        f"- **Key empirical trap eliminations:** `{cc.get('BLIND_FP_HALO_OR_BLEND', 0):,}` Gaia `≤ 30″` blends/halos (Trap #5), `{summary['n_cv_outburst_rejected']}` CV outbursters, `{summary['n_flat_core_rejected']}` flat-core contradictions (Trap #14), `{summary['n_trap17_rejected']}` inverted-box/`85 s` dither dropouts (Trap #17), `{summary['n_oob_beat_rejected']}` out-of-band diurnal beats, `{cc.get('BLIND_FP_OID_OFFSET', 0)}` multi-OID offsets (Trap #3), `{summary['n_trap14_15_lunar_rejected']}` lunar-beat forest artifacts (Trap #14+#15), and **`{summary['n_trap18_chance_dip_rejected']}` sparse chance dip alignments (Trap #18)**.",
        "",
        "![CMD and blind VSX benchmark](../figures/fig4_cmd_dereddening_and_vsx_benchmark.png)",
        "",
        "## 6. Rapid `sdBV_p` Pulsator Highlights (`N = 4`) & Unlisted Sub-Day Eclipsers (`N = 55`)",
        "",
        "- **Standout blue rapid pulsator candidates:** `2921084812241684608` (`G = 14.24`, `(BP-RP)₀ = -0.380`, `P = 7.26 min`, `amp = 0.030 mag`, `LONO = -57.5`, `VSX_GAIA_AUTO 'VAR'`) and `1869629264311492352` (`G = 15.69`, `(BP-RP)₀ = -0.334`, `P = 7.86 min`, `amp = 0.009 mag`, `LONO = -56.2`, `NOT_IN_VSX`).",
        "- **Top unlisted sub-day eclipsers:** `3061898441775753216` (`167.4 min`, `116` nights, `LONO = 273.2`, `VSX_GAIA_AUTO`), `4082986745566106368` (`209.9 min`, `122` nights, `LONO = 208.1`, `NOT_IN_VSX`), `5702622559313845632` (`225.3 min`, `1.836 mag` deep, `NOT_IN_VSX`), and `2283172389416472320` (`530.1 min`, `61` nights, `NOT_IN_VSX`).",
        "",
        "## 7. Reading the CSV Safely in Python/pandas",
        "",
        "```python",
        "import pandas as pd",
        "df = pd.read_csv(",
        "    \"data/processed/color19_hotsd_cand_master.csv\",",
        "    dtype={\"source_id\": str, \"vsx_name\": str, \"vsx_type\": str, \"vsx_provenance\": str},",
        "    keep_default_na=False,",
        "    na_values=[\"\", \"null\", \"NULL\", \"nan\", \"NaN\"],",
        ")",
        "```",
        "",
        "---",
        "",
        "## Resumen en Español",
        "",
        f"Barrido unificado de 4 motores (`2,0 min – 30,0 d`) sobre las **`26.955` candidatas a subenanas calientes (`hotsd`)** de Culpan+22 visibles en ZTF y **100 % disjuntas de `c016`** (`61.585` todo el cielo → `31.106` en ZTF → `4.151` excluidas por solapamiento con `c016`), con **`0` errores de descarga ZTF** (`25.395` curvas con `≥ 40` épocas) y `0` auto-emparejamientos Gaia `≤ 30\"` (`min_sep = 0,5718\"`).",
        "",
        f"- **Descubrimientos limpios:** **`{summary['n_clean_discoveries']}`** (**`{summary['n_clean_absent_from_indep_vsx']}`** ausentes de VSX independiente): **`{bc[BUCKET_ULTRACOMPACT_SDB_WD]}`** en el cubo ultracompacto `sdB+WD`/LISA (recupera `PTF J0533+0209`, `ES Cet`, `ZTF J2228+4949`, `MGAB-V248`, `NADA-V123`, `1` `DQ+E` `BG CMi` con `τ_GW = NaN`, `1` `DSCT`, `1` `R:` y **`8` no revisadas pendientes de espectro**), **`{bc[BUCKET_HW_VIR_OR_REFLECTION]}`** `HW Vir`/eclipsantes/reflexión (`55` sub-día no listadas), y **`{bc[BUCKET_SDBV_PULSATOR_OR_ROT]}`** pulsantes `sdBV`/rotadores/imitadoras frías.",
        f"- **Mejoras aplicadas desde las auditorías previas:** resolvedor `P/k` (**`{summary['n_sub_bls_submultiples_resolved']}`** fijadas, incluida **`UX UMa`** exacta a `0,196672 d`, `LONO = 482,6`), test nulo **Trampa #18** (**`{summary['n_trap18_chance_dip_rejected']}/{summary['n_trap18_sparse_tested']}`** alineaciones dispersas rechazadas, mediana `p_chance = {summary['trap18_median_perm_fap']:.3f}`), y `tau_gw_sdbwd_hyp_myr` honesto (`NaN` para `21` CVs y todo el cubo 3).",
        f"- **Benchmark ciego VSX:** **`{vb['vsx_eclipsers_recovered_b12']}/{vb['vsx_eclipsers_total']}` (`{vb['vsx_eclipsers_recovered_b12_pct']}%`)** eclipsantes en B1+B2, **`{vb['vsx_cvs_kept_out_of_b1']}/{vb['vsx_cvs_total']}`** CVs fuera de B1, y **`{vb['vsx_period_exact_1x']}/{vb['vsx_period_compared']}`** periodos exactos (`1,00× ± 2%`).",
    ]
    REPORT_MD.write_text("\n".join(report_lines) + "\n", encoding="utf-8")

    readme_lines = [
        "# Color #19 — Unified 4-Engine `2 min – 30 d` Mega-Sweep of 26,955 Culpan+22 Hot Subdwarf Candidates (`v1.0`)",
        "",
        "**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353)) · **GitHub:** [@luisbustabad-inv](https://github.com/luisbustabad-inv)  ",
        "**License:** **CC-BY 4.0** (tables, report, figures) · **MIT** (code, tests)",
        "",
        "## Overview",
        "",
        f"Reproducible, unit-tested, **4-engine homoscedastic `2.0 min – 30.0 d` ZTF DR mega-sweep** across all **`26,955` ZTF-visible Culpan et al. (2022) `J/A+A/662/A40/hotsd` candidates** strictly disjoint from Color #16 (`61,585` all-sky → `31,106` ZTF-visible → `4,151` `c016` overlap excluded → `26,955`; **`0` ZTF download errors**, `{summary['n_ztf_ge40_epochs']:,}` curves w/ `≥ 40` epochs, **`min_sep = 0.5718\"`**, `0` self-matches).",
        "",
        "## Final 5-Bucket Classification (`N = 26,955`)",
        "",
        "| Bucket | Count | % | Notes |",
        "|---|---:|---:|---|",
        f"| **`{BUCKET_ULTRACOMPACT_SDB_WD}`** | **{bc[BUCKET_ULTRACOMPACT_SDB_WD]}** | {100*bc[BUCKET_ULTRACOMPACT_SDB_WD]/summary['n_total']:.2f}% | `5` known `IBWD`/AM CVn, `1` `DQ+E` (`BG CMi`, `τ_GW = NaN`), `1` `DSCT`, `1` `R:`, **`8` unvetted pending spectra** (`6` `NOT_IN_VSX` + `2` `VSX_GAIA_AUTO`) |",
        f"| **`{BUCKET_HW_VIR_OR_REFLECTION}`** | **{bc[BUCKET_HW_VIR_OR_REFLECTION]}** | {100*bc[BUCKET_HW_VIR_OR_REFLECTION]/summary['n_total']:.2f}% | `111` sub-day eclipsers (`7` `P/k` fixed incl. `UX UMa` exact), `12` Trap #18-vetted long-P eclipsers, `349` reflection/EW/R |",
        f"| **`{BUCKET_SDBV_PULSATOR_OR_ROT}`** | **{bc[BUCKET_SDBV_PULSATOR_OR_ROT]}** | {100*bc[BUCKET_SDBV_PULSATOR_OR_ROT]/summary['n_total']:.2f}% | `4` rapid `sdBV_p` (`2921084...` `7.26 m`, `1869629...` `7.86 m`), `208` g-mode/rotators, `7` cool `sdA/SX Phe` mimics |",
        f"| **`{BUCKET_CONTAMINANT_ALIAS_OR_BLEND}`** | **{bc[BUCKET_CONTAMINANT_ALIAS_OR_BLEND]:,}** | {100*bc[BUCKET_CONTAMINANT_ALIAS_OR_BLEND]/summary['n_total']:.2f}% | `{cc.get('BLIND_FP_HALO_OR_BLEND', 0):,}` Gaia halos, `{summary['n_cv_outburst_rejected']}` CVs, `{summary['n_flat_core_rejected']}` flat-core, `{summary['n_trap17_rejected']}` Trap #17, `{summary['n_trap14_15_lunar_rejected']}` Trap #14/15, **`{summary['n_trap18_chance_dip_rejected']}` Trap #18** |",
        f"| **`{BUCKET_QUIET_OR_LOW_ZTF}`** | **{bc[BUCKET_QUIET_OR_LOW_ZTF]:,}** | {100*bc[BUCKET_QUIET_OR_LOW_ZTF]/summary['n_total']:.2f}% | `{cc.get('BLIND_QUIET_HOTSD_CAND', 0):,}` quiet + `{cc.get('BLIND_LOW_ZTF_COVERAGE', 0):,}` `< 40` ZTF epochs |",
        "",
        f"- **Clean discoveries:** **`{summary['n_clean_discoveries']:,}`** (**`{summary['n_clean_absent_from_indep_vsx']:,}`** absent from independent AAVSO VSX).",
        f"- **Blind independent VSX benchmark:** **`{vb['vsx_eclipsers_recovered_b12']}/{vb['vsx_eclipsers_total']}` (`{vb['vsx_eclipsers_recovered_b12_pct']}%`)** eclipsers in B1+B2 (`{vb['vsx_eclipsers_recovered_any_clean']}/{vb['vsx_eclipsers_total']}` any clean); **`{vb['vsx_cvs_kept_out_of_b1']}/{vb['vsx_cvs_total']}`** CVs kept out of B1; **`{vb['vsx_period_exact_1x']}/{vb['vsx_period_compared']}`** exact `1.00×` periods.",
        f"- **Honest `tau_gw_sdbwd_hyp_myr` caveat:** Hypothetical `0.47 + 0.55 M☉` detached `sdB+WD` bound computed for Buckets 1 & 2 non-CV sources only (`{gwb['bucket1_ultracompact_non_cv']}` B1 + `{gwb['bucket2_hw_vir_subday_non_cv']}` B2 sub-day + `{gwb['bucket2_reflection_non_cv']}` B2 reflection `< 13.8 Gyr`; `{summary['n_cv_tau_gw_suppressed']}` known VSX CVs & all Bucket 3 set to `NaN`).",
        "",
        "## Reading CSVs Safely in Python/pandas",
        "",
        "```python",
        "import pandas as pd",
        "df = pd.read_csv(",
        "    \"data/processed/c019_clean_discoveries_master.csv\",",
        "    dtype={\"source_id\": str, \"vsx_name\": str, \"vsx_type\": str, \"vsx_provenance\": str},",
        "    keep_default_na=False,",
        "    na_values=[\"\", \"null\", \"NULL\", \"nan\", \"NaN\"],",
        ")",
        "```",
        "",
        "## Files & Reproducibility",
        "",
        "- Report: [`reports/c019_final_report.md`](reports/c019_final_report.md)",
        "- Summaries: [`data/processed/phase1_summary.json`](data/processed/phase1_summary.json), [`reports/c019_phase2_summary.json`](reports/c019_phase2_summary.json)",
        "- Tables committed: `data/processed/c019_clean_discoveries_master.csv`, `data/processed/c019_lisa_gw_candidates.csv`, `data/processed/c019_rv_telescope_targets.csv` (full 26,955-row `color19_hotsd_cand_master.csv` is gitignored and archived in the Zenodo `.zip`)",
        "- Figures: [`fig1`](figures/fig1_hotsd_cand_5bucket_and_traps.png), [`fig2`](figures/fig2_period_amp_and_hyp_lisa_gw.png), [`fig3`](figures/fig3_top_ultracompact_and_hwvir_showcase.png), [`fig4`](figures/fig4_cmd_dereddening_and_vsx_benchmark.png)",
        "- Offline unit tests (**30 tests**): `pytest c019_hotsd_candidates_megasweep/tests -q`",
        "",
        "## Resumen en Español",
        "",
        f"Barrido de 4 motores (`2 min – 30 d`) sobre **`26.955` candidatas `hotsd`** de Culpan+22 disjuntas de `c016` (`0` errores ZTF, `25.395` curvas con `≥ 40` épocas). Encuentra **`{summary['n_clean_discoveries']}` descubrimientos limpios** (**`{summary['n_clean_absent_from_indep_vsx']}`** fuera de VSX independiente), incluidos **`16`** objetos en el cubo ultracompacto `sdB+WD`/LISA (`8` sin revisar pendientes de espectro), **`7`** submúltiplos `P/k` corregidos (`UX UMa` exacta a `0,196672 d`), **`16/18`** falsos tránsitos dispersos eliminados por la **Trampa #18** (mediana `p_chance = {summary['trap18_median_perm_fap']:.3f}`), y **`21` CVs** con `τ_GW = NaN`.",
    ]
    README_MD.write_text("\n".join(readme_lines) + "\n", encoding="utf-8")


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    REP_DIR.mkdir(parents=True, exist_ok=True)
    _setup_style()

    summary = json.loads(SUMMARY_JSON.read_text(encoding="utf-8"))
    p1 = json.loads(PHASE1_JSON.read_text(encoding="utf-8"))
    df_all = pd.read_csv(MASTER_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
    df_clean = pd.read_csv(CLEAN_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)

    make_fig1(summary)
    make_fig2(df_clean)
    make_fig3(df_clean)
    make_fig4(df_all, summary)
    write_report_and_readme(df_clean, summary, p1)
    print("Color #19 Phase 3 COMPLETE: 4 figures + bilingual report + README generated.")


if __name__ == "__main__":
    main()
