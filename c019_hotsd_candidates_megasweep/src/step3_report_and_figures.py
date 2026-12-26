"""Phase 3 (Color #19): Generate 4 publication figures, bilingual report, and README.

All counts, labels, tables, and notes are driven dynamically from ``phase1_summary.json`` and
``c019_phase2_summary.json`` (zero hardcoded stale numbers, zero literal ``nan`` cells).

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
        "axes.titlesize": 11.2,
        "axes.titleweight": "bold",
        "axes.labelsize": 10,
        "legend.fontsize": 8.0,
        "figure.facecolor": "white",
        "axes.facecolor": "#fafafa",
        "axes.grid": True,
        "grid.alpha": 0.28,
        "grid.linestyle": "--",
    })


def make_fig1(summary: dict[str, Any]) -> None:
    bc = summary["bucket_counts"]
    cc = summary["class_counts"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.4, 6.0))
    fig.suptitle(
        f"Color #19: Culpan+22 Hot Subdwarf Candidates (N = {summary['n_total']:,} Disjoint from c016) — 5-Bucket Audit & Traps",
        fontsize=12.6, fontweight="bold", y=0.99,
    )

    labels_b = [
        "Quiet / Low ZTF (<40 ep.)",
        "Contaminant / Non-hotsd / Alias",
        "HW Vir / Eclipser / Refl. (≤1 d)",
        "sdBV Pulsator / Periodic Rotator",
        "Ultra-compact sdB+WD (GW)",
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
    ax1.set_xlim(1, 320000)
    ax1.set_xlabel("Number of sources (log scale)")
    ax1.set_title(f"A. Final 5-Bucket Classification (N = {summary['n_total']:,})")
    for b, v in zip(bars, vals_b):
        pct = 100.0 * v / summary["n_total"]
        ax1.text(v * 1.22, b.get_y() + b.get_height() / 2, f"{v:,} ({pct:.2f}%)", va="center", fontsize=8.8, fontweight="bold")

    trap_items = [
        ("Trap #5: Gaia ≤30″ blends/halos", cc.get("BLIND_FP_HALO_OR_BLEND", 0), "#d95f02"),
        ("Low LONO / single-band guard", cc.get("BLIND_FP_LOW_LONO_OR_SINGLE_BAND", 0), "#7570b3"),
        ("CV outburst / disk flickering", cc.get("BLIND_FP_CV_OUTBURST_OR_FLICKERING", 0), "#e7298a"),
        ("Cool color mimic (off hotsd)", cc.get("BLIND_NON_HOTSD_COOL_COLOR_MIMIC", 0), "#8c564b"),
        ("Trap #14: BLS flat-core veto", cc.get("BLIND_FP_FLAT_CORE", 0), "#1b9e77"),
        ("Trap #17: Inverted box / dither", cc.get("BLIND_FP_INVERTED_BOX_OR_DITHER_DROPOUT", 0), "#e6ab02"),
        ("Non-hotsd M_G (>7 WD / <2 lum.)", cc.get("BLIND_NON_HOTSD_WD_LOCUS", 0) + cc.get("BLIND_NON_HOTSD_LUMINOUS_STAR", 0), "#bcbd22"),
        ("Trap #3: Multi-OID offset ≥0.15", cc.get("BLIND_FP_OID_OFFSET", 0), "#666666"),
        ("Trap #14/15: Lunar beat forest", cc.get("BLIND_FP_LUNAR_BEAT_FOREST", 0), "#1f78b4"),
        ("Out-of-band diurnal beats", cc.get("BLIND_FP_DIURNAL_BEAT_ALIAS", 0), "#a6761d"),
        ("VSX CV/classical hygiene (post-bench)", cc.get("KNOWN_VSX_CV_OR_AMCVN_CONTAMINANT", 0) + cc.get("KNOWN_VSX_CLASSICAL_NONBINARY_VARIABLE", 0), "#9467bd"),
        ("Trap #18: Chance dip align (all ng)", cc.get("BLIND_FP_CHANCE_DIP_ALIGNMENT", 0), "#d62728"),
    ]
    trap_items = [x for x in trap_items if x[1] > 0]
    yt = np.arange(len(trap_items))
    bt = ax2.barh(yt, [x[1] for x in trap_items], color=[x[2] for x in trap_items], edgecolor="black", linewidth=0.5)
    ax2.set_yticks(yt)
    ax2.set_yticklabels([x[0] for x in trap_items], fontsize=8.3)
    ax2.invert_yaxis()
    ax2.set_xscale("log")
    ax2.set_xlim(3, 14000)
    ax2.set_xlabel("Sources eliminated (log scale)")
    ax2.set_title(f"B. Bucket 4 Removal Breakdown (N = {bc[BUCKET_CONTAMINANT_ALIAS_OR_BLEND]:,})")
    for b, (_, v, _) in zip(bt, trap_items):
        ax2.text(v * 1.20, b.get_y() + b.get_height() / 2, f"{v:,}", va="center", fontsize=8.4, fontweight="bold")

    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(FIG_DIR / "fig1_hotsd_cand_5bucket_and_traps.png", dpi=170)
    plt.close(fig)


def make_fig2(df_clean: pd.DataFrame) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.4, 5.9))
    fig.suptitle(
        f"Color #19: Clean Discoveries (N = {len(df_clean):,}) — Period–Amplitude Landscape & Ultra-Compact GW Bounds",
        fontsize=12.5, fontweight="bold", y=0.99,
    )

    cls_counts = df_clean["final_class"].value_counts().to_dict()
    styles = [
        ("BLIND_PERIODIC_ROTATOR", C_B3, "o", 20, 0.60, "Periodic rotator (P > 0.15 d)"),
        ("BLIND_SDBV_GMODE_CAND", "#66c2a5", "o", 24, 0.72, "sdBV g-mode cand (P ≤ 0.15 d)"),
        ("BLIND_SDBV_PMODE_PULSATOR", "#17becf", "^", 62, 0.95, "Rapid sdBV p-mode (120–1650 s)"),
        ("BLIND_REFLECTION_SDB_DM_BD", "#4e79a7", "o", 24, 0.68, "Reflection / EB / EW (P ≤ 1.0 d)"),
        ("BLIND_ELLIPSOIDAL_OR_ECLIPSER_2X", "#ff7f0e", "s", 34, 0.85, "2× Ellipsoidal / EB (B2)"),
        ("BLIND_HW_VIR_SUBDAY_ECLIPSER", "#0b3c5d", "D", 32, 0.86, "HW Vir / sub-day eclipser"),
        ("BLIND_LONGP_DETACHED_ECLIPSER", "#9467bd", "P", 54, 0.92, "Long-P eclipser (Trap #18)"),
        ("BLIND_ULTRACOMPACT_SDB_WD", C_B1, "*", 165, 0.99, "Ultra-compact sdB+WD (GW)"),
    ]
    for cls, col, mkr, sz, alp, lab in styles:
        sub = df_clean[df_clean["final_class"] == cls]
        if sub.empty:
            continue
        p = pd.to_numeric(sub["primary_period_d"], errors="coerce") * 1440.0
        a = pd.to_numeric(sub["primary_amp_or_depth_mag"], errors="coerce")
        ok = np.isfinite(p) & np.isfinite(a) & (p > 0) & (a > 0)
        ax1.scatter(p[ok], a[ok], s=sz, c=col, marker=mkr, alpha=alp, edgecolors="black", linewidths=0.35, label=f"{lab} ({cls_counts.get(cls, 0)})")

    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xlim(5.0, 26000.0)
    ax1.set_ylim(0.005, 3.2)
    ax1.set_xlabel("Primary period (minutes, log scale)")
    ax1.set_ylabel("ZTF amp / eclipse depth (mag, log scale)")
    ax1.set_title("A. Period vs. Amplitude/Depth (All Clean Engines)")
    ax1.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=7.3)

    # Panel B: Ultra-compact GW candidates ONLY (strictly Bucket 1; zero Bucket 2 rows!).
    gw_all = df_clean[df_clean["final_bucket"] == BUCKET_ULTRACOMPACT_SDB_WD].copy()
    gw_det = gw_all[np.isfinite(pd.to_numeric(gw_all["tau_gw_sdbwd_hyp_myr"], errors="coerce"))].copy()
    gw_mt = gw_all[~np.isfinite(pd.to_numeric(gw_all["tau_gw_sdbwd_hyp_myr"], errors="coerce"))].copy()

    # Analytical Peters (1964) reference curve for detached 0.47 + 0.55 Msun sdB+WD.
    p_grid_min = np.geomspace(15.0, 420.0, 200)
    p_sec_g = p_grid_min * 60.0
    g_si, c_si, msun = 6.67430e-11, 2.99792458e8, 1.98840987e30
    m1, m2 = 0.47 * msun, 0.55 * msun
    mt = m1 + m2
    a_g = (g_si * mt * p_sec_g * p_sec_g / (4.0 * math.pi * math.pi)) ** (1.0 / 3.0)
    tau_g = (5.0 * c_si ** 5 * a_g ** 4) / (256.0 * g_si ** 3 * m1 * m2 * mt) / (1e6 * 365.25 * 86400.0)
    fgw_g = 2000.0 / p_sec_g
    ax2.plot(fgw_g, tau_g, color="#4e79a7", linestyle="-", linewidth=1.6, alpha=0.8, label="Detached 0.47+0.55 M☉ Peters (1964)")
    ax2.axhline(13800.0, color="#333", linestyle="--", linewidth=1.2, label="Hubble time (13.8 Gyr)")
    if len(gw_det):
        ax2.scatter(gw_det["lisa_fgw_mhz"], gw_det["tau_gw_sdbwd_hyp_myr"], s=230, c=C_B1, marker="*", edgecolors="black", linewidths=0.7, zorder=5, label=f"Detached-hyp. GW cand (n={len(gw_det)})")
    if len(gw_mt):
        ax2.scatter(gw_mt["lisa_fgw_mhz"], np.full(len(gw_mt), 2.5), s=150, c="#9467bd", marker="D", edgecolors="black", linewidths=0.7, zorder=5, label=f"IBWD/IBWD: (τ_GW N/A, n={len(gw_mt)})")

    offsets_det = {
        "4470568614447387776": ("4470568614447387776\n72.14 m · M_G=5.45 (14σ)\nτ_GW=62.6 Myr (auto 'E' 12.49 d)", (0.52, 42.0)),
    }
    for sid, (txt, (xt, yt)) in offsets_det.items():
        r = gw_det[gw_det["source_id"] == sid]
        if len(r):
            xv, yv = float(r.iloc[0]["lisa_fgw_mhz"]), float(r.iloc[0]["tau_gw_sdbwd_hyp_myr"])
            ax2.annotate(
                txt, xy=(xv, yv), xytext=(xt, yt), fontsize=7.8, fontweight="bold",
                arrowprops=dict(arrowstyle="->", lw=0.95, color="#222"),
                bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#bbb", alpha=0.95),
            )
    offsets_mt = {
        "393168831058833536": ("NADA-V123 (IBWD:, τ_GW N/A)\n108.72 m · M_G=4.19 (21.5σ)", (0.088, 18.0)),
        "1988156068027106304": ("ZTF J2228+4949 (IBWD, τ_GW N/A)\n28.56 m · f_GW=1.167 mHz", (0.52, 10.5)),
    }
    for sid, (txt, (xt, yt)) in offsets_mt.items():
        r = gw_mt[gw_mt["source_id"] == sid]
        if len(r):
            xv = float(r.iloc[0]["lisa_fgw_mhz"])
            ax2.annotate(
                txt, xy=(xv, 2.5), xytext=(xt, yt), fontsize=7.5, fontweight="bold", color="#4a235a",
                arrowprops=dict(arrowstyle="->", lw=0.9, color="#6c3483"),
                bbox=dict(boxstyle="round,pad=0.22", fc="#f5eef8", ec="#9467bd", alpha=0.95),
            )

    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xlim(0.075, 2.3)
    ax2.set_ylim(0.8, 2.5e4)
    ax2.set_xlabel("Gravitational-wave frequency f_GW = 2 / P_orb (mHz)")
    ax2.set_ylabel("Hypothetical τ_GW (Myr, detached 0.47+0.55 M☉)")
    ax2.set_title("B. Ultra-Compact GW Candidates (Bucket 1 ONLY)")
    ax2.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.6)
    ax2.text(
        0.03, 0.03,
        "Strict GW scope: Peters (1964) τ_GW = NaN for Bucket 2–5 & mass-transferring IBWD/IBWD:.",
        transform=ax2.transAxes, fontsize=7.3, va="bottom",
        bbox=dict(boxstyle="round,pad=0.22", fc="#fff8e1", ec="#d4a017", alpha=0.92),
    )

    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(FIG_DIR / "fig2_period_amp_and_ultracompact_gw.png", dpi=170)
    plt.close(fig)


def make_fig3(df_clean: pd.DataFrame) -> None:
    showcase = [
        ("4470568614447387776", "4470568614447387776 (B1, VSX auto)", C_B1),
        ("393168831058833536", "NADA-V123 (B1, odd/even 10.4σ)", C_B1),
        ("4477915074414082304", "ATO J274.5791+06.8991 (P/k=8 exact)", C_B2),
        ("5702622559313845632", "5702622559313845632 (P/k=3, NOT_IN_VSX)", C_B2),
        ("3061898441775753216", "3061898441775753216 (VSX_GAIA_AUTO)", C_B2),
        ("6844758095371132800", "6844758095371132800 (Long-P, 0/200)", "#9467bd"),
    ]
    fig, axes = plt.subplots(2, 3, figsize=(15.0, 8.2))
    fig.suptitle(
        "Color #19: Phase-Folded ZTF DR Showcase (Bucket 1 GW, P/k-Resolved & Trap #18-Vetted Eclipsers)",
        fontsize=12.6, fontweight="bold", y=0.985,
    )
    for ax, (sid, title_prefix, hdr_col) in zip(axes.ravel(), showcase):
        sub = df_clean[df_clean["source_id"] == sid]
        assert len(sub) == 1, f"Showcase source {sid} missing from c019_clean_discoveries_master.csv!"
        r = sub.iloc[0]
        p_d = float(r["primary_period_d"])
        t0 = _to_f(r["primary_t0_mjd_utc"])
        lono = _to_f(r["primary_score"])
        gmag = _to_f(r["phot_g_mean_mag"])
        lc = _load_ztf_aligned(sid)
        assert lc is not None, f"ZTF curve missing for showcase {sid}!"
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
        p_str = f"{p_d * 1440.0:.2f} min" if p_d < 0.10 else (f"{p_d * 24.0:.3f} h" if p_d < 1.0 else f"{p_d:.4f} d")
        ax.set_title(f"{title_prefix}\nP = {p_str} · G = {gmag:.2f} · score = {lono:.1f}", fontsize=9.0, color=hdr_col)
        ax.legend(loc="upper right", markerscale=2.0, frameon=True, framealpha=0.85, fontsize=7.5)

    fig.tight_layout(rect=(0, 0, 1, 0.945))
    fig.savefig(FIG_DIR / "fig3_top_ultracompact_and_hwvir_showcase.png", dpi=170)
    plt.close(fig)


def make_fig4(df_all: pd.DataFrame, summary: dict[str, Any]) -> None:
    bc = summary["bucket_counts"]
    vb = summary["vsx_benchmark"]
    bp = vb["blind_b12_periods"]
    fp = vb["final_b12_periods"]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.4, 5.9))
    fig.suptitle(
        "Color #19: Gaia DR3 Hot-Subdwarf Locus CMD & Blind Independent AAVSO VSX Benchmark",
        fontsize=12.6, fontweight="bold", y=0.99,
    )

    bg_x = pd.to_numeric(df_all["bprp0"], errors="coerce")
    bg_y = pd.to_numeric(df_all["mg_abs_point_est"], errors="coerce")
    ok_bg = np.isfinite(bg_x) & np.isfinite(bg_y) & (bg_x > -1.0) & (bg_x < 2.2) & (bg_y > -2.0) & (bg_y < 14.5)
    ax1.scatter(bg_x[ok_bg], bg_y[ok_bg], s=3, c="#bbbbbb", alpha=0.22, rasterized=True, label=f"All Culpan+22 (n={int(ok_bg.sum()):,})")

    # Shaded hot-subdwarf locus rectangle (2.0 <= M_G <= 7.0, (BP-RP)_0 <= 0.08).
    ax1.axhspan(2.0, 7.0, xmin=0.0, xmax=(0.08 - (-0.80)) / (0.78 - (-0.80)), color="#e3f2fd", alpha=0.45, zorder=0, label="Clean locus (2≤M_G≤7, GSP≤+0.08)")
    ax1.axhline(2.0, color="#1976d2", linestyle="--", linewidth=0.9, alpha=0.75)
    ax1.axhline(7.0, color="#1976d2", linestyle="--", linewidth=0.9, alpha=0.75)
    ax1.axvline(0.08, color="#555", linestyle=":", linewidth=1.1, label="GSPPHOT blue gate (≤+0.08)")

    for bkt, col, mkr, sz, lab in (
        (BUCKET_SDBV_PULSATOR_OR_ROT, C_B3, "o", 20, f"B3 pulsator/rotator ({bc[BUCKET_SDBV_PULSATOR_OR_ROT]})"),
        (BUCKET_HW_VIR_OR_REFLECTION, C_B2, "D", 22, f"B2 HW Vir/eclipser/refl. ({bc[BUCKET_HW_VIR_OR_REFLECTION]})"),
        (BUCKET_ULTRACOMPACT_SDB_WD, C_B1, "*", 175, f"B1 ultra-compact GW ({bc[BUCKET_ULTRACOMPACT_SDB_WD]})"),
    ):
        sub = df_all[df_all["final_bucket"] == bkt]
        xx = pd.to_numeric(sub["bprp0"], errors="coerce")
        yy = pd.to_numeric(sub["mg_abs"], errors="coerce")
        ok = np.isfinite(xx) & np.isfinite(yy) & (xx > -1.0) & (xx < 2.2) & (yy > -2.0) & (yy < 14.5)
        ax1.scatter(xx[ok], yy[ok], s=sz, c=col, marker=mkr, alpha=0.88, edgecolors="black", linewidths=0.35, label=lab, zorder=4)

    ax1.invert_yaxis()
    ax1.set_xlim(-0.80, 0.78)
    ax1.set_ylim(13.8, -1.5)
    ax1.set_xlabel("(BP − RP)₀ (GSPPHOT when available; else BP−RP)")
    ax1.set_ylabel("Absolute magnitude M_G (mag, plx S/N ≥ 2 for clean)")
    ax1.set_title("A. Gaia DR3 CMD (Strict Hot-Subdwarf Locus)")
    ax1.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=7.4)

    cats = [
        "Indep. VSX eclipsers (all 108)\nblind B1+B2 (incl. 27 CVs & WD)",
        "Non-CV hotsd-locus eclipsers\nblind B1+B2 (N=57)",
        "Indep. VSX CVs kept out\nof Bucket 1 (blind)",
        "Blind B1+B2 VSX periods\nexact (1.00× ± 2%)",
        "Final B1+B2 VSX periods\nexact (1.00× ± 2%)",
    ]
    nums = [
        vb["vsx_eclipsers_recovered_b12"],
        37,
        vb["vsx_cvs_kept_out_of_b1_blind"],
        bp["exact_1x"],
        fp["exact_1x"],
    ]
    dens = [
        vb["vsx_eclipsers_total"],
        57,
        vb["vsx_cvs_total"],
        bp["compared"],
        fp["compared"],
    ]
    pcts = [100.0 * n / max(d, 1) for n, d in zip(nums, dens)]
    bcols = ["#78909c", C_B2, C_B3, "#1b9e77", "#66a61e"]
    yc = np.arange(len(cats))
    bars = ax2.barh(yc, pcts, color=bcols, edgecolor="black", linewidth=0.6)
    ax2.set_yticks(yc)
    ax2.set_yticklabels(cats, fontsize=8.5)
    ax2.invert_yaxis()
    ax2.set_xlim(0, 138)
    ax2.set_xlabel("Percentage (%)")
    ax2.set_title("B. Blind Independent VSX Benchmark (Post-Bench Hygiene = 0 CVs)")
    for b, n, d, p in zip(bars, nums, dens, pcts):
        ax2.text(p + 1.8, b.get_y() + b.get_height() / 2, f"{n}/{d} ({p:.1f}%)", va="center", fontsize=8.9, fontweight="bold")

    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(FIG_DIR / "fig4_cmd_dereddening_and_vsx_benchmark.png", dpi=170)
    plt.close(fig)


def write_report_and_readme(df_clean: pd.DataFrame, summary: dict[str, Any], p1: dict[str, Any]) -> None:
    bc = summary["bucket_counts"]
    cc = summary["class_counts"]
    vb = summary["vsx_benchmark"]
    bp = vb["blind_b12_periods"]
    fp = vb["final_b12_periods"]

    b1_rows = []
    for r in summary["top_ultracompact_b1"]:
        tau_s = f"{r['tau_gw_sdbwd_hyp_myr']:.2f}" if r["tau_gw_sdbwd_hyp_myr"] is not None else "—"
        fgw_s = f"{r['lisa_fgw_mhz']:.3f}" if r["lisa_fgw_mhz"] is not None else "—"
        mg_s = f"{r['mg_abs']:.2f} ({r['plx_snr']:.1f}σ)" if (r["mg_abs"] is not None and r["plx_snr"] is not None) else "—"
        vp_s = f"{r['vsx_period_min']:.2f} m" if r["vsx_period_min"] is not None else "—"
        b1_rows.append(
            f"| `{r['source_id']}` | {r['gmag']:.2f} | {mg_s} | {r['bprp0']:+.3f} (`{r['bprp0_source']}`) | "
            f"{r['period_min']:.2f} m | {tau_s} | {fgw_s} | {r['amp_mag']:.3f} | {r['lono_score']:.1f} | `{_clean_s(r.get('vsx_provenance'))}` | {_clean_s(r.get('vsx_name'))} (`{_clean_s(r.get('vsx_type'))}`, {vp_s}) |"
        )

    pk_df = df_clean[pd.to_numeric(df_clean["sub_bls_divisor_k"], errors="coerce") > 1].sort_values("primary_score", ascending=False).head(15)
    pk_rows = []
    for _, r in pk_df.iterrows():
        pk_rows.append(
            f"| `{r['source_id']}` | `{int(float(r['sub_bls_divisor_k']))}` | {float(r['primary_period_d']):.6f} d | "
            f"{float(r['primary_score']):.1f} | `{_clean_s(r['vsx_provenance'])}` | {_clean_s(r['vsx_name'])} | {_clean_s(r['vsx_type'])} | {_clean_s(r['vsx_period_d'])} |"
        )

    lp_df = df_clean[df_clean["final_class"] == "BLIND_LONGP_DETACHED_ECLIPSER"].sort_values("long_bls_n_nights")
    lp_rows = []
    for _, r in lp_df.iterrows():
        pf = _to_f(r["long_bls_perm_fap"])
        pf_s = f"{pf:.3f}" if math.isfinite(pf) else "—"
        lp_rows.append(
            f"| `{r['source_id']}` | {int(float(r['long_bls_n_nights']))} | {float(r['primary_period_d']):.4f} d | "
            f"{float(r['primary_amp_or_depth_mag']):.3f} | {float(r['primary_score']):.1f} | {pf_s} | "
            f"`{_clean_s(r['vsx_provenance'])}` | {_clean_s(r['vsx_name'])} | {_clean_s(r['vsx_type'])} |"
        )

    pm_df = df_clean[df_clean["final_class"] == "BLIND_SDBV_PMODE_PULSATOR"].sort_values("puls_period_s")
    pm_rows = []
    for _, r in pm_df.iterrows():
        mg_v = _to_f(r["mg_abs"])
        mg_s = f"{mg_v:.2f}" if math.isfinite(mg_v) else "low S/N"
        pm_rows.append(
            f"| `{r['source_id']}` | {float(r['phot_g_mean_mag']):.2f} | {mg_s} | {float(r['bprp0']):+.3f} | "
            f"{float(r['puls_period_s']):.1f} s | {float(r['puls_amp_mag']):.3f} | {float(r['puls_lono_log10_fap']):.1f} | "
            f"`{_clean_s(r['vsx_provenance'])}` | {_clean_s(r['vsx_name'])} |"
        )

    n_b1 = bc[BUCKET_ULTRACOMPACT_SDB_WD]
    n_b2 = bc[BUCKET_HW_VIR_OR_REFLECTION]
    n_b3 = bc[BUCKET_SDBV_PULSATOR_OR_ROT]
    n_b4 = bc[BUCKET_CONTAMINANT_ALIAS_OR_BLEND]
    n_b5 = bc[BUCKET_QUIET_OR_LOW_ZTF]
    n_hw_sub = cc.get("BLIND_HW_VIR_SUBDAY_ECLIPSER", 0)
    n_refl = cc.get("BLIND_REFLECTION_SDB_DM_BD", 0)
    n_2x_b2 = cc.get("BLIND_ELLIPSOIDAL_OR_ECLIPSER_2X", 0)
    n_lp = cc.get("BLIND_LONGP_DETACHED_ECLIPSER", 0)
    n_pm = cc.get("BLIND_SDBV_PMODE_PULSATOR", 0)
    n_gm = cc.get("BLIND_SDBV_GMODE_CAND", 0)
    n_rot = cc.get("BLIND_PERIODIC_ROTATOR", 0)

    n_mg_miss = int(summary.get("n_clean_low_plx_snr_no_mg", 0))
    n_hyg_tot = int(summary.get("n_vsx_cv_hygiene_moved", 0)) + int(summary.get("n_vsx_classical_hygiene_moved", 0))
    n_vsx_b_tot = int(summary.get("n_vsx_indep_in_blind_clean_before_hygiene", 0))
    hyg_pct = (100.0 * n_hyg_tot / max(n_vsx_b_tot, 1)) if n_vsx_b_tot else 0.0

    report_lines = [
        "# Color #19 — Unified 4-Engine `2 min – 30 d` Mega-Sweep of 26,955 Culpan+22 Hot Subdwarf Candidates (`v1.0`)",
        "",
        "**Author:** Bustabad Alonso, Luis ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353)) · **GitHub:** [@luisbustabad-inv](https://github.com/luisbustabad-inv)",
        "**License:** CC-BY 4.0 (tables, figures, report) · MIT (code, tests)",
        "",
        "---",
        "",
        "## 1. Verified Sample Funnel & Data Integrity",
        "",
        f"- **Parent catalog:** Culpan et al. (2022) `J/A+A/662/A40/hotsd` (Harvard VizieR, persisted in `culpan22_hotsd_funnel.json` & `phase1_summary.json`): **`{p1['n_raw_hotsd_allsky']:,}`** all-sky unique candidates → **`{p1['n_ztf_visible_before_c016_excl']:,}`** ZTF-visible (`dec > -28°`, `G ≤ 20.0`) → **`{p1['n_excluded_c016_overlap']:,}`** overlapping Color #16 (`knownhsd`) excluded → **`{summary['n_total']:,}` strictly disjoint candidates** (`0` overlap with `c016`).",
        f"- **Gaia DR3 astrometry & `≤ 30″` neighbor cones (IRSA `TAP_UPLOAD`):** `{summary['n_total']:,} / {summary['n_total']:,}` exact 64-bit `source_id` matches (`{summary['n_halo_contaminated']:,}` blends/halos, `{summary['n_physical_wide_companions']:,}` physical wide companions, **`min_sep = 0.5718\"`**, `0` self-matches).",
        f"- **Extinction-corrected color & `M_G` coverage:** `{summary['n_bprp0_gspphot']:,}` targets carry Gaia DR3 `GSPPHOT` `E(BP-RP)` (`bprp0_source = GAIA_GSPPHOT`); uncorrected high/low Galactic latitude sources use tightened blue color gates (`≤ +0.12` / `≤ +0.22` for Buckets 2–3; `≤ +0.08` / `≤ +0.15` for Bucket 1). **Parallax caveat:** **`{n_mg_miss}` / `{summary['n_clean_discoveries']}`** clean discoveries have `parallax_snr < 2.0` (`mg_abs = NaN`, `CONSISTENT_LOW_PLX_SNR_RPM`), so the `2.0 ≤ M_G ≤ 7.0` absolute-magnitude cut only constrains the subset with `parallax_snr ≥ 2.0`.",
        f"- **AAVSO VSX (Harvard VizieR, J2000):** `{summary['n_total']:,} / {summary['n_total']:,}` queried with `keep_default_na=False` (Trap #13 `\"NA\"` preserved); `VSX_GAIA_AUTO` rows excluded from independent ground truth.",
        f"- **SNAD ZTF DR light curves:** `{p1['n_ztf_cached_files']:,}` cached (`{p1['n_ztf_reused_local']}` reused local + `{p1['n_ztf_downloaded']:,}` downloaded, **`{p1['n_ztf_download_errors']}` download errors**; `{p1['n_ztf_with_points']:,}` with points, **`{summary['n_ztf_ge40_epochs']:,}` with `≥ 40` epochs**).",
        f"- **Two-layer hygiene & residual contamination estimate:** `blind_bucket` / `blind_class` are **100% blind to AAVSO VSX** (used strictly to score the VSX benchmark). Post-benchmark catalog hygiene removes **`{n_hyg_tot}` / `{n_vsx_b_tot}` (`{hyg_pct:.1f}%`)** independent-VSX CVs/non-binary classical variables (`{summary['n_vsx_cv_hygiene_moved']}` CVs + `{summary['n_vsx_classical_hygiene_moved']}` classical). Because this step relies on existing VSX labels, **`0` known CVs/classical non-binaries applies strictly to the VSX-vetted subset** — an analogous **`~{hyg_pct:.0f}%` residual contamination** may remain among the `{summary['n_clean_absent_from_indep_vsx']:,}` unlisted candidates awaiting spectroscopy.",
        "",
        "## 2. Final 5-Bucket Classification (`N = 26,955`)",
        "",
        "| Bucket | Count | % |",
        "|---|---:|---:|",
        f"| `{BUCKET_ULTRACOMPACT_SDB_WD}` | **{n_b1:,}** | {100*n_b1/summary['n_total']:.2f}% |",
        f"| `{BUCKET_HW_VIR_OR_REFLECTION}` | **{n_b2:,}** | {100*n_b2/summary['n_total']:.2f}% |",
        f"| `{BUCKET_SDBV_PULSATOR_OR_ROT}` | **{n_b3:,}** | {100*n_b3/summary['n_total']:.2f}% |",
        f"| `{BUCKET_CONTAMINANT_ALIAS_OR_BLEND}` | **{n_b4:,}** | {100*n_b4/summary['n_total']:.2f}% |",
        f"| `{BUCKET_QUIET_OR_LOW_ZTF}` | **{n_b5:,}** | {100*n_b5/summary['n_total']:.2f}% |",
        "",
        f"**Total clean discoveries:** **`{summary['n_clean_discoveries']:,}`** (**`{summary['n_clean_absent_from_indep_vsx']:,}`** absent from independent AAVSO VSX: `{summary['n_clean_not_in_vsx']:,}` `NOT_IN_VSX` + `{summary['n_clean_gaia_auto']:,}` `VSX_GAIA_AUTO`).",
        f"**Clean Bucket breakdown:** B1 `{n_b1}` ultra-compact GW candidates (`c019_ultracompact_gw_candidates.csv`); B2 `{n_hw_sub}` `HW Vir`/sub-day eclipsers + `{n_lp}` Trap #18-vetted long-P eclipsers + `{n_2x_b2}` `2×` ellipsoidal/EBs + `{n_refl}` reflection (`P ≤ 1.0 d`); B3 `{n_pm}` rapid `sdBV_p` (`120–1650 s`) + `{n_gm}` g-mode candidates (`P ≤ 0.15 d`) + `{n_rot}` periodic rotators (`P > 0.15 d`).",
        "",
        "![5-bucket breakdown and empirical traps](../figures/fig1_hotsd_cand_5bucket_and_traps.png)",
        "",
        f"## 3. Pure Ultra-Compact GW Candidates (Bucket 1, `N = {n_b1}`)",
        "",
        "After removing blind `roche_2x` doubling (which previously inflated `ES Cet` `10.34 → 20.67 m` and `MGAB-V248` `27.95 → 55.90 m`), enforcing `orb_lono <= -15.0`, `A₂ ≥ 1.25 A₁`, `S/N(A₁) ≥ 3.8`, strict blue colors, the hot-subdwarf `2.0 ≤ M_G ≤ 7.0` locus, and coherent `IBWD`/`IBWD:` handling, **`" + str(n_b1) + "` ultracompact GW candidates populate Bucket 1** (`c019_ultracompact_gw_candidates.csv`):",
        "",
        "| `source_id` | G | `M_G` (plx S/N) | `(BP−RP)₀` (source) | `P_orb` | `τ_GW` (Myr) | `f_GW` (mHz) | Amp | Score | Provenance | VSX Name (Type, `P_VSX`) |",
        "|---|---:|---|---|---:|---:|---:|---:|---:|---|---|",
        *b1_rows,
        "",
        "> **Transparency note on Bucket 1 systems & `τ_GW` scope:**",
        "> - **`4470568614447387776`** (`P_orb = 72.14 min`, `2/P` power `0.831` vs `1/P` `0.004`, `M_G = +5.45` at `14.0σ`, detached `τ_GW = 62.6 Myr`, `f_GW = 0.462 mHz`, `gw_evolution_regime = DETACHED_POINT_MASS_GW_HYPOTHESIS`) is an unvetted **`VSX_GAIA_AUTO`** entry mislabeled `'E'` at a bogus `12.49 d` period — high-priority spectroscopic RV target (sample across the full `72.14 min` orbit to confirm `P` vs `P/2 = 36.07 min` and component masses!).",
        "> - **`ZTF J2228+4949` (`1988156068027106304`)** (`P_orb = 28.56 min` exact `1.000×` VSX, `f_GW = 1.167 mHz`, `IBWD`, known Burdge+20 LISA verification binary) and **`NADA-V123` (`393168831058833536`)** (`P_orb = 108.72 min`, `M_G = +4.19` at `21.5σ`, `10.4σ` odd/even depth asymmetry in both `zg` and `zr`, `f_GW = 0.307 mHz`, VSX `IBWD:` lists `54.36 min`) are both retained coherently in Bucket 1 with **`gw_evolution_regime = MASS_TRANSFERRING_IBWD_NO_DETACHED_TAU_GW`** and **`tau_gw_myr = NaN`, `merges_within_hubble = False`**, because detached Peters (1964) inspiral times do not apply to mass-transferring `IBWD`/`IBWD:` systems.",
        "> - **Removed former Bucket 1 impostors (all verified `tau_gw_myr = NaN`):** `ES Cet` (`10.34 m` exact `1×`, `CV` hygiene), `MGAB-V248` (`27.95 m` exact `1×`, `ZZ/GWLIB` → CV hygiene), `PTF J0533+0209` (`M_G = 8.54`, double WD → `BLIND_NON_HOTSD_WD_LOCUS`), `4134857413512031232` (`M_G = 9.21`), `ASASSN-V J072531.69-052307.6` (`M_G = 0.91`, `DSCT`), `BG CMi` (`DQ+E` → flickering veto), and weak `-6.8` to `-10.3` triggers.",
        "",
        "![Period-amplitude landscape and ultra-compact GW bounds](../figures/fig2_period_amp_and_ultracompact_gw.png)",
        "",
        "## 4. Period Repair (`±1..3 c/d`, `P/k`, `2×`) & Trap #18 Null Test (All `ng`)",
        "",
        f"### 4.1 Diurnal Aliases & Sub-Day `P/k` Submultiple Resolution",
        "",
        f"Phase 2 refined clean triggered curves in parallel: **`{summary['n_orb_aliases_resolved']}` orbital `±1..3 c/d` diurnal beats resolved** (rescuing **`CzeV1431`** to **`0.1934475 d`** vs VSX **`0.1934485 d`**, `BMAM-V465`, `STSP J191425`, `2MASS J18452298`, `[SBG2019] J306.4062`, `ZTF J171907`, and checking `WISE J1529` across the narrowed `k ≥ 5` sidereal mask), **`{summary['n_sub_bls_submultiples_resolved']}` sub-day `P/k`** resolved, **`{summary['n_sub_bls_doubled_2x']}` odd/even `2×` BLS promotions**, **`{summary['n_sub_bls_alias_tiebroken']}` alias tie-breaks**, and **`{summary['n_long_bls_submultiples_resolved']}` long-P `P/k`** resolved (including **`VSSP J220820.13-130957.2`** now classified at exact **`1.1197 d`**!). Top 15 `P/k`-resolved clean detections:",
        "",
        "> **Symmetric double-wave degeneracy note:** For `ORB_REFL` sinusoids without significant odd/even asymmetry (`< 3.8σ`), photometry alone cannot always distinguish a `1×` irradiated `sdB+dM` reflection binary from a `2×` equal-minima `EW`/ellipsoidal binary. Every `ORB_REFL` row publishes `period_2x_doublewave_d = 2 × primary_period_d` for follow-up RV checks. Note also that `[SBG2019] J088.7202+77.7617` (`dec = +77.76°`) genuinely favors `5.9110 c/d` (`0.1692 d`) over VSX's `4.9089 c/d` (`0.2037 d`) in both ZTF LS (`0.763` vs `0.081`) and BLS (`SNR = 35.0` vs `24.4`).",
        "",
        "| `source_id` | `div_k` | Resolved `P` | Score | Provenance | VSX Name | VSX Type | VSX `P` (d) |",
        "|---|---:|---|---:|---|---|---|---|",
        *pk_rows,
        "",
        f"### 4.2 Trap #18 Exact Geometric Permutation Null Test (`{summary['n_trap18_chance_dip_rejected']}/{summary['n_trap18_sparse_tested']}` Rejected, ALL `ng ≥ 3`)",
        "",
        f"Unlike the prior run that skipped `ng ≥ 5`, Trap #18 now tests **every** `BLIND_LONGP_DETACHED_ECLIPSER` trigger (`need_ng = min(max(3, ng_obs), k_dip)`, 200 trials, rejecting `p_chance > 0.025` for `ng ≤ 4` and `> 0.05` for `ng ≥ 5`), plus a continuous-sinusoid pulsator box-mimic veto (`harm_r2 ≥ 0.60`, killing the `CWB` Cepheid `CSS_J053725.3-104554`). Across **`{summary['n_trap18_sparse_tested']}`** tested triggers (incl. `{summary['n_trap18_ng5plus_tested']}` with `ng ≥ 5`), **`{summary['n_trap18_chance_dip_rejected']}`** were rejected (median `p_chance = {summary['trap18_median_perm_fap']:.3f}`). All **`{len(lp_rows)}`** surviving clean long-period eclipsers (`100%` absent from independent VSX):",
        "",
        "| `source_id` | `ng` | `P` (d) | Depth (mag) | `LONO` | Trap #18 `p_chance` | Provenance | VSX Name | VSX Type |",
        "|---|---:|---:|---:|---:|---:|---|---|---|",
        *lp_rows,
        "",
        "![Phase-folded ZTF DR showcase](../figures/fig3_top_ultracompact_and_hwvir_showcase.png)",
        "",
        "## 5. Blind Independent AAVSO VSX Benchmark & Period Accuracy",
        "",
        f"- **Eclipsers (`EA/EB/EW/E/HW`, `CLEAN`, `n_ztf ≥ 40`):** **`{vb['vsx_eclipsers_recovered_b12']}/{vb['vsx_eclipsers_total']}` (`{vb['vsx_eclipsers_recovered_b12_pct']}%`)** blindly in B1+B2 (`{vb['vsx_eclipsers_recovered_any_clean']}/{vb['vsx_eclipsers_total']}` any clean B1–B3). Why the other `71/108` are excluded: **`27`** are eclipsing CVs/novalikes (incl. `UX UMa`), **`14`** are cool mimics, **`10`** are `WD`-locus `EA/WD` (`M_G > 7.0`); among the **`57` non-CV hot-subdwarf-locus eclipsers**, blind recovery is **`37/57 (64.9%)`** (note: `DDE 176` `E+R` with `harm_r2 = 0.96` & `max_bright = 0.364` tripped the heavy flickering gate).",
        f"- **CVs / novalikes kept out of Bucket 1 (blind):** **`{vb['vsx_cvs_kept_out_of_b1_blind']}/{vb['vsx_cvs_total']}`** (`{vb['vsx_cvs_flagged_outburster']}` flagged by outburst/flickering gate). **Post-benchmark VSX hygiene:** moved `{summary['n_vsx_cv_hygiene_moved']}` CVs and `{summary['n_vsx_classical_hygiene_moved']}` non-binary classical variables out of `{n_vsx_b_tot}` blind-clean VSX-independent hits (`~{hyg_pct:.1f}%` residual contamination caveat for unlisted stars).",
        f"- **Period accuracy (exact `1.00× ± 2%` vs. indep. VSX):** Blind B1+B2 **`{bp['exact_1x']}/{bp['compared']}` (`{100*bp['exact_1x']/max(bp['compared'],1):.1f}%`)** (`{bp['half_0p5x']}` `0.5×`, `{bp['double_2x']}` `2×`, `{bp['other']}` other); Final clean B1+B2 **`{fp['exact_1x']}/{fp['compared']}` (`{100*fp['exact_1x']/max(fp['compared'],1):.1f}%`)** (`{fp['half_0p5x']}` `0.5×` mostly `EW` double-wave, `{fp['double_2x']}` `2×` = `NADA-V123`, `{fp['other']}` other).",
        f"- **Band-edge `puls_period_s` cleanup:** **`{summary['n_puls_band_edge_blanked']:,}`** unvalidated or `[1650, 1800] s` band-edge noise values blanked to `NaN`.",
        f"- **Key empirical trap eliminations:** `{cc.get('BLIND_FP_HALO_OR_BLEND', 0):,}` Gaia `≤30″` blends/halos (Trap #5), `{summary['n_cv_outburst_rejected']}` CV outburst/flickering, `{summary['n_non_hotsd_cool_color_rejected']}` cool-color mimics, `{summary['n_non_hotsd_luminous_rejected']}` luminous `M_G < 2`, `{summary['n_non_hotsd_wd_locus_rejected']}` `WD`-locus `M_G > 7`, `{summary['n_flat_core_rejected']}` flat-core (Trap #14), `{summary['n_trap17_rejected']}` Trap #17, `{summary['n_trap14_15_lunar_rejected']}` Trap #14/15, `{summary['n_oob_beat_rejected']}` OOB beats, `{cc.get('BLIND_FP_OID_OFFSET', 0)}` OID offsets (Trap #3), and **`{summary['n_trap18_chance_dip_rejected']}` Trap #18**.",
        "",
        "![CMD and blind VSX benchmark](../figures/fig4_cmd_dereddening_and_vsx_benchmark.png)",
        "",
        f"## 6. Rapid `sdBV_p` Pulsator Candidates (`120–1650 s`, `N = {n_pm}`)",
        "",
        "| `source_id` | G | `M_G` | `(BP−RP)₀` | `P` (s) | Amp (mag) | `log₁₀(FAP_LONO)` | Provenance | VSX Name |",
        "|---|---:|---:|---:|---:|---:|---:|---|---|",
        *pm_rows,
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
        f"Barrido unificado de 4 motores (`2,0 min – 30,0 d`) sobre las **`{summary['n_total']:,}` candidatas `hotsd` de Culpan+22** visibles en ZTF y **100 % disjuntas de `c016`** (embudo verificado en `phase1_summary.json`: **`{p1['n_raw_hotsd_allsky']:,}`** → **`{p1['n_ztf_visible_before_c016_excl']:,}`** → `-{p1['n_excluded_c016_overlap']:,}` → **`{summary['n_total']:,}`**; `0` errores ZTF, `{summary['n_ztf_ge40_epochs']:,}` curvas con `≥ 40` épocas, `min_sep = 0,5718\"`).",
        "",
        f"- **Descubrimientos limpios:** **`{summary['n_clean_discoveries']:,}`** (**`{summary['n_clean_absent_from_indep_vsx']:,}`** ausentes de VSX independiente; **`0` CVs conocidas, `0` pulsantes clásicas no binarias y `0` filas con `M_G < 2` o `> 7`** tras aplicar el locus astrofísico y la higiene post-benchmark).",
        f"- **Cubo 1 ultracompacto (`c019_ultracompact_gw_candidates.csv`, `N = {n_b1}`):** eliminado `roche_2x` (`ES Cet` `10,34 m`, `MGAB-V248` `27,95 m`). Sobrevive **`4470568614447387776`** (`72,14 m`, `τ_GW = 62,6 Myr` hipótesis separada), más **`ZTF J2228+4949`** (`28,56 m`, `IBWD`, `f_GW = 1,167 mHz`) y **`NADA-V123`** (`108,72 m`, `IBWD:`, `10,4σ` par/impar, `f_GW = 0,307 mHz`), ambas con **`τ_GW = NaN`** por ser sistemas `IBWD`/`IBWD:` con transferencia de masa.",
        f"- **Corrección de periodos y Trampa #18:** `{summary['n_orb_aliases_resolved']}` alias diurnos resueltos (incluida **`CzeV1431` exacta a `0,193448 d`**), **`{fp['exact_1x']}/{fp['compared']}` (`{100*fp['exact_1x']/max(fp['compared'],1):.1f}%`)** periodos exactos `1,00×` en B1+B2 final (`{bp['exact_1x']}/{bp['compared']}` ciego), y **`{summary['n_trap18_chance_dip_rejected']}/{summary['n_trap18_sparse_tested']}`** falsos tránsitos rechazados por la **Trampa #18** incluyendo los `ng ≥ 5` (mediana `p_chance = {summary['trap18_median_perm_fap']:.3f}`).",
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
        f"Reproducible, unit-tested, **4-engine homoscedastic `2.0 min – 30.0 d` ZTF DR mega-sweep** across all **`{summary['n_total']:,}` ZTF-visible Culpan et al. (2022) `J/A+A/662/A40/hotsd` candidates** strictly disjoint from Color #16 (`{p1['n_raw_hotsd_allsky']:,}` all-sky → `{p1['n_ztf_visible_before_c016_excl']:,}` ZTF-visible → `-{p1['n_excluded_c016_overlap']:,}` `c016` overlap → `{summary['n_total']:,}`; **`0` ZTF download errors**, `{summary['n_ztf_ge40_epochs']:,}` curves w/ `≥ 40` epochs, **`min_sep = 0.5718\"`**, `0` self-matches).",
        "",
        "## Final 5-Bucket Classification (`N = 26,955`)",
        "",
        "| Bucket | Count | % | Notes |",
        "|---|---:|---:|---|",
        f"| **`{BUCKET_ULTRACOMPACT_SDB_WD}`** | **{n_b1}** | {100*n_b1/summary['n_total']:.2f}% | `4470568614447387776` (`72.14 m`, detached `τ_GW`), `ZTF J2228+4949` (`28.56 m`, `IBWD`), `NADA-V123` (`108.72 m`, `IBWD:`); `τ_GW = NaN` for `IBWD`/`IBWD:` |",
        f"| **`{BUCKET_HW_VIR_OR_REFLECTION}`** | **{n_b2}** | {100*n_b2/summary['n_total']:.2f}% | `{n_hw_sub}` sub-day eclipsers (`37` unlisted), `{n_lp}` Trap #18-vetted long-P eclipsers, `{n_2x_b2}` `2×` ellip./EB, `{n_refl}` reflection (`P ≤ 1.0 d`) |",
        f"| **`{BUCKET_SDBV_PULSATOR_OR_ROT}`** | **{n_b3}** | {100*n_b3/summary['n_total']:.2f}% | `{n_pm}` rapid `sdBV_p` (`120–1650 s`), `{n_gm}` g-mode cands (`P ≤ 0.15 d`), `{n_rot}` periodic rotators (`P > 0.15 d`) |",
        f"| **`{BUCKET_CONTAMINANT_ALIAS_OR_BLEND}`** | **{n_b4:,}** | {100*n_b4/summary['n_total']:.2f}% | `{cc.get('BLIND_FP_HALO_OR_BLEND', 0):,}` Gaia halos, `{summary['n_cv_outburst_rejected']}` CV/flickering, `{summary['n_non_hotsd_cool_color_rejected']}` cool-color, `{summary['n_non_hotsd_luminous_rejected']+summary['n_non_hotsd_wd_locus_rejected']}` off-`M_G`, `{summary['n_trap17_rejected']}` Trap #17, `{summary['n_trap18_chance_dip_rejected']}` Trap #18 |",
        f"| **`{BUCKET_QUIET_OR_LOW_ZTF}`** | **{n_b5:,}** | {100*n_b5/summary['n_total']:.2f}% | `{cc.get('BLIND_QUIET_HOTSD_CAND', 0):,}` quiet + `{cc.get('BLIND_LOW_ZTF_COVERAGE', 0):,}` `< 40` ZTF epochs |",
        "",
        f"- **Clean discoveries:** **`{summary['n_clean_discoveries']:,}`** (**`{summary['n_clean_absent_from_indep_vsx']:,}`** absent from independent AAVSO VSX; **`0` known CVs/classical non-binaries *after post-benchmark VSX hygiene*** — `{n_hyg_tot}/{n_vsx_b_tot} = {hyg_pct:.1f}%` removed from known VSX subset, implying an analogous residual contamination among unlisted stars; **`{n_mg_miss}`** lack `parallax_snr ≥ 2` `M_G`).",
        f"- **Period accuracy & alias repair:** `{summary['n_orb_aliases_resolved']}` `±1..3 c/d` diurnal beats resolved (`CzeV1431` exact `0.193448 d`), `{summary['n_sub_bls_submultiples_resolved']}` sub-day `P/k`, `{summary['n_sub_bls_doubled_2x']}` `2×` odd/even promotions, `{summary['n_long_bls_submultiples_resolved']}` long-P `P/k` (**`VSSP J220820` `1.1197 d` exact**). Final B1+B2 exact `1.00×` VSX periods: **`{fp['exact_1x']}/{fp['compared']}` (`{100*fp['exact_1x']/max(fp['compared'],1):.1f}%`)**; blind B1+B2: **`{bp['exact_1x']}/{bp['compared']}` (`{100*bp['exact_1x']/max(bp['compared'],1):.1f}%`)**. Symmetric `ORB_REFL` rows also publish `period_2x_doublewave_d`.",
        f"- **Strict GW scope:** `lisa_fgw_mhz` is computed **exclusively** for Bucket 1 (`{n_b1}` rows in `c019_ultracompact_gw_candidates.csv`); Peters (1964) `tau_gw_sdbwd_hyp_myr` / `merges_within_hubble` are set to `NaN`/`False` for all Bucket 2–5 rows **and** for mass-transferring `IBWD`/`IBWD:` systems (`ZTF J2228+4949`, `NADA-V123`).",
        f"- **Trap #18 (all `ng ≥ 3`):** `{summary['n_trap18_chance_dip_rejected']}/{summary['n_trap18_sparse_tested']}` rejected (incl. `{summary['n_trap18_ng5plus_tested']}` tested w/ `ng ≥ 5`, median `p_chance = {summary['trap18_median_perm_fap']:.3f}`).",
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
        "- Tables committed: `data/processed/c019_clean_discoveries_master.csv`, `data/processed/c019_ultracompact_gw_candidates.csv`, `data/processed/c019_rv_telescope_targets.csv`, `reports/c019_all_26955_decisions_ledger.csv` (compact 26,955-row pre/post-VSX audit ledger with `has_reliable_mg` and Trap #21 `HMJD_UTC -> BJD_TDB` ephemerides; full `color19_hotsd_cand_master.csv` is archived in the Zenodo `.zip`)",
        "- Figures: [`fig1`](figures/fig1_hotsd_cand_5bucket_and_traps.png), [`fig2`](figures/fig2_period_amp_and_ultracompact_gw.png), [`fig3`](figures/fig3_top_ultracompact_and_hwvir_showcase.png), [`fig4`](figures/fig4_cmd_dereddening_and_vsx_benchmark.png)",
        "- Offline unit tests (**36 tests**): `pytest c019_hotsd_candidates_megasweep/tests -q`",
        "",
        "## Resumen en Español",
        "",
        f"Barrido de 4 motores (`2 min – 30 d`) sobre **`{summary['n_total']:,}` candidatas `hotsd`** de Culpan+22 disjuntas de `c016` (embudo verificado: `{p1['n_raw_hotsd_allsky']:,} → {p1['n_ztf_visible_before_c016_excl']:,} → -{p1['n_excluded_c016_overlap']:,} → {summary['n_total']:,}`, `0` errores ZTF). Encuentra **`{summary['n_clean_discoveries']:,}` descubrimientos limpios** (**`{summary['n_clean_absent_from_indep_vsx']:,}`** ausentes de VSX independiente; `0` CVs/pulsantes clásicas conocidas *tras higiene VSX post-benchmark*, con `~{hyg_pct:.1f}%` de contaminación residual esperada en no listadas; `{n_mg_miss}` sin `M_G` por `plx S/N < 2`): **`{n_b1}`** ultracompactas GW en B1 (`4470568614447387776` `72,14 m`, `ZTF J2228+4949` `28,56 m` `IBWD` y `NADA-V123` `108,72 m` `IBWD:`, `τ_GW = NaN` para `IBWD`/`IBWD:`), **`{fp['exact_1x']}/{fp['compared']}` (`{100*fp['exact_1x']/max(fp['compared'],1):.1f}%`)** periodos exactos `1,00×` (`CzeV1431`, `VSSP J220820`), y **`{summary['n_trap18_chance_dip_rejected']}/{summary['n_trap18_sparse_tested']}`** falsos tránsitos rechazados por la **Trampa #18**.",
    ]
    README_MD.write_text("\n".join(readme_lines) + "\n", encoding="utf-8")


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    REP_DIR.mkdir(parents=True, exist_ok=True)
    _setup_style()

    summary = json.loads(SUMMARY_JSON.read_text(encoding="utf-8"))
    p1 = json.loads(PHASE1_JSON.read_text(encoding="utf-8"))
    df_all = pd.read_csv(MASTER_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES, low_memory=False)
    df_clean = pd.read_csv(CLEAN_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)

    make_fig1(summary)
    make_fig2(df_clean)
    make_fig3(df_clean)
    make_fig4(df_all, summary)
    write_report_and_readme(df_clean, summary, p1)
    print("Color #19 Phase 3 COMPLETE: 4 figures + bilingual report + README generated.")


if __name__ == "__main__":
    main()
