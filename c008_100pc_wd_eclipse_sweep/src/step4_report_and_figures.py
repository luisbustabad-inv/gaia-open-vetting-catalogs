"""Step 4 (Color #8): Generate publication-quality figures and final bilingual report.

Produces 4 300-dpi figures:
- ``figures/fig1_100pc_wd_5bucket_breakdown.png``
- ``figures/fig2_wd_cmd_and_period_distribution.png``
- ``figures/fig3_confirmed_variables_showcase.png``
- ``figures/fig4_artifact_traps_and_vsx_benchmark.png``

And writes the complete report:
- ``reports/color8_final_report.md`` (English Abstract + plain Spanish report)
"""

from __future__ import annotations

import json
from pathlib import Path
import sys
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

C8_DIR = Path(__file__).resolve().parents[1]
REPO_ROOT = C8_DIR.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from c008_100pc_wd_eclipse_sweep.src.wd_eclipse_math import (
    FINAL_ECLIPSING_OR_DIPPER,
    FINAL_ERUPTIVE_OR_IRREG_WD,
    FINAL_FP_OID_OR_NOISE,
    FINAL_PERIODIC_WD,
    FINAL_QUIET_OR_INSUFF,
    prepare_per_oid_ztf,
)

RAW_ZTF_DIR = C8_DIR / "data" / "raw" / "ztf"
PROC_DIR = C8_DIR / "data" / "processed"
FIG_DIR = C8_DIR / "figures"
REP_DIR = C8_DIR / "reports"

MASTER_CSV = PROC_DIR / "color8_100pc_wd_master.csv"
CONF_CSV = PROC_DIR / "color8_confirmed_variables_and_eclipsers.csv"
SUMMARY_JSON = REP_DIR / "color8_phase3_summary.json"
SAMPLE_CSV = PROC_DIR / "wd_100pc_sample_14350.csv"
SAMPLE_V10_CSV = PROC_DIR / "wd_100pc_sample_11391.csv"
REPORT_MD = REP_DIR / "color8_final_report.md"


def _load_aligned_ztf(sid: int, ra: float, dec: float, pmra: float, pmdec: float) -> dict[str, Any]:
    """Load and per-OID-align one cached ZTF DR CSV for clean plotting."""
    zpath = RAW_ZTF_DIR / f"{sid}.csv"
    df_z = pd.read_csv(zpath)
    return prepare_per_oid_ztf(df_z, ra, dec, pmra=pmra, pmdec=pmdec)


def make_fig1(df_m: pd.DataFrame, summary: dict[str, Any]) -> None:
    """Plot final 5-bucket classification of all 100 pc WDs and raw-alert anti-artifact funnel."""
    fig, (ax0, ax1) = plt.subplots(
        1, 2, figsize=(13.6, 5.6),
        gridspec_kw={"width_ratios": [1.0, 1.28], "wspace": 0.62},
    )

    # Panel (a): 5-bucket counts on log x-axis so small clean populations remain clearly legible.
    b_order = [
        (FINAL_QUIET_OR_INSUFF, "Quiet / <40 ZTF ep.", "#7f8c8d"),
        (FINAL_FP_OID_OR_NOISE, "Artifact / Blend / Noise", "#c0392b"),
        (FINAL_ECLIPSING_OR_DIPPER, "Deep-Dipper WD", "#1f77b4"),
        (FINAL_ERUPTIVE_OR_IRREG_WD, "Eruptive / CV / Flaring", "#e67e22"),
        (FINAL_PERIODIC_WD, "Periodic WD (LS)", "#27ae60"),
    ]
    labels = [x[1] for x in b_order][::-1]
    vals = [int(summary["final_bucket_counts"].get(x[0], 0)) for x in b_order][::-1]
    cols = [x[2] for x in b_order][::-1]
    y = np.arange(len(labels))
    bars = ax0.barh(y, vals, color=cols, edgecolor="#222222", linewidth=0.6)
    ax0.set_xscale("log")
    ax0.set_xlim(1, max(vals) * 55.0)
    ax0.set_yticks(y)
    ax0.set_yticklabels(labels, fontsize=9.5)
    ax0.set_xlabel("Number of 100 pc White Dwarfs (log scale)", fontsize=10)
    ax0.set_title(f"(a) Final 5-Bucket Classification\n(N = {len(df_m):,} ZTF-visible WDs)", fontsize=11, fontweight="bold")
    ax0.grid(axis="x", linestyle="--", alpha=0.35)
    for b, v in zip(bars, vals):
        pct = 100.0 * v / len(df_m)
        ax0.text(v * 1.18, b.get_y() + b.get_height() / 2, f"{v:,} ({pct:.2f}%)", va="center", fontsize=8.8, fontweight="bold")

    # Panel (b): Complete triage breakdown of raw non-flat alerts (5 artifact traps!).
    rc = summary["final_reason_counts_1619"]
    n_nf = int(summary["n_raw_non_flat"])
    fp_n = int(summary["final_bucket_counts"].get(FINAL_FP_OID_OR_NOISE, 0))
    sirius_n = int(summary["n_sirius_wide_binaries_killed"])
    r_items = [
        ("SINGLE_BAND_ARTIFACT", "Single-band glitch / disagreement", "#d62728"),
        ("FAINT_NOISE_NOT_5SIG", "Faint Gaussian noise (<5σ dip)", "#e74c3c"),
        ("LOW_SIGNIFICANCE_RESIDUAL", "Low-significance residual", "#e59866"),
        ("HETEROSCEDASTIC_LIMIT_BIAS", "Faint-limit heteroscedastic bias", "#9b59b6"),
        ("BRIGHT_STAR_HALO_GLARE_30ARC", f"Bright-star halo glare ≤30\" ({sirius_n} wide bin.)", "#8e44ad"),
        ("GAIA_NEIGHBOR_BLEND_2P5ARC", "Gaia DR3 blend (≤2.5\")", "#a04000"),
        ("LOW_R2_OR_ALIAS_RESIDUAL", "Low R² / alias residual", "#b7950b"),
        ("OID_ZERO_POINT_OFFSET", "Multi-OID zero-point offset", "#c0392b"),
        ("GAIA_WING_BLEND_6ARC", "Gaia wing blend (2.5\"–6\")", "#d35400"),
        ("NONE", "Clean confirmed variable / dipper", "#27ae60"),
    ]
    r_labels = [x[1] for x in r_items][::-1]
    r_vals = [int(rc.get(x[0], 0)) for x in r_items][::-1]
    r_cols = [x[2] for x in r_items][::-1]
    yr = np.arange(len(r_labels))
    rbars = ax1.barh(yr, r_vals, color=r_cols, edgecolor="#222222", linewidth=0.5)
    ax1.set_xlim(0, max(r_vals) * 1.28)
    ax1.set_yticks(yr)
    ax1.set_yticklabels(r_labels, fontsize=8.8)
    ax1.set_xlabel(f"Count out of {n_nf:,} Raw Non-Flat Alerts", fontsize=10)
    ax1.set_title(f"(b) Anti-Artifact Triage Funnel\n({fp_n:,} / {n_nf:,} = {100.0 * fp_n / n_nf:.1f}% rejected)", fontsize=11, fontweight="bold")
    ax1.grid(axis="x", linestyle="--", alpha=0.35)
    for b, v in zip(rbars, r_vals):
        ax1.text(v + 8, b.get_y() + b.get_height() / 2, f"{v}", va="center", fontsize=8.5, fontweight="bold")

    fig.subplots_adjust(left=0.14, right=0.97, top=0.86, bottom=0.13)
    fig.suptitle("Color #8 — 100 pc Gaia DR3 White Dwarf ZTF Eclipse & Variability Sweep (v1.1)", fontsize=12.5, fontweight="bold", y=0.97)
    out = FIG_DIR / "fig1_100pc_wd_5bucket_breakdown.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"  Saved {out.name}")


def make_fig2(df_m: pd.DataFrame) -> None:
    """Plot the 100 pc WD color-magnitude diagram and period distribution of clean variables."""
    fig, (ax0, ax1) = plt.subplots(1, 2, figsize=(12.6, 5.4), gridspec_kw={"wspace": 0.28})

    # Panel (a): CMD of all 100 pc WDs with clean variables overlaid.
    ax0.scatter(df_m["bp_rp"], df_m["M_G"], s=2.2, color="#bdbdbd", alpha=0.45, rasterized=True, label=f"All 100 pc WDs (N={len(df_m):,})")
    dip = df_m[df_m["final_bucket"] == FINAL_ECLIPSING_OR_DIPPER]
    per = df_m[df_m["final_bucket"] == FINAL_PERIODIC_WD]
    eru = df_m[df_m["final_bucket"] == FINAL_ERUPTIVE_OR_IRREG_WD]
    ax0.scatter(dip["bp_rp"], dip["M_G"], s=42, color="#1f77b4", edgecolor="#111111", linewidth=0.5, zorder=4, label=f"Deep-dipper WDs (N={len(dip)})")
    ax0.scatter(eru["bp_rp"], eru["M_G"], s=56, marker="^", color="#e67e22", edgecolor="#111111", linewidth=0.6, zorder=5, label=f"Eruptive / CV WDs (N={len(eru)})")
    ax0.scatter(per["bp_rp"], per["M_G"], s=68, marker="D", color="#27ae60", edgecolor="#111111", linewidth=0.6, zorder=6, label=f"Periodic WDs (N={len(per)})")

    # Annotate key VSX-confirmed benchmarks with non-overlapping offsets.
    annot = {
        2377863773908424448: ("BV Cet (ZZ)", (-52, -24)),
        722446385752579840: ("GH Leo", (-46, 18)),
        2208124536065383424: ("NSV 25966 (NL)", (12, -4)),
        2843374388402149632: ("MS Peg", (10, -2)),
        5135133886317601280: ("5135… (2.3 mag)", (-82, -16)),
    }
    for sid, (txt, off) in annot.items():
        row = df_m[df_m["source_id"] == sid]
        if len(row):
            r = row.iloc[0]
            ax0.annotate(
                txt, (float(r["bp_rp"]), float(r["M_G"])),
                xytext=off, textcoords="offset points", fontsize=7.6,
                arrowprops=dict(arrowstyle="-", lw=0.6, color="#333333"),
                bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#aaaaaa", alpha=0.88),
                zorder=7,
            )

    ax0.invert_yaxis()
    ax0.set_xlim(-0.65, 2.25)
    ax0.set_ylim(17.5, 9.2)
    ax0.set_xlabel(r"Gaia DR3 $G_{\mathrm{BP}} - G_{\mathrm{RP}}$ (mag)", fontsize=10)
    ax0.set_ylabel(r"Absolute Magnitude $M_G$ (mag)", fontsize=10)
    ax0.set_title("(a) 100 pc WD Color–Magnitude Diagram", fontsize=11, fontweight="bold")
    ax0.legend(loc="lower left", fontsize=8.3, framealpha=0.92)
    ax0.grid(alpha=0.25)

    # Panel (b): Period distribution in hours (log-spaced bins) for periodic WDs vs. dippers.
    p_per_hr = per["best_period_d"].dropna().to_numpy(dtype=np.float64) * 24.0
    p_dip_hr = dip["best_period_d"].dropna().to_numpy(dtype=np.float64) * 24.0
    bins = np.logspace(np.log10(0.8), np.log10(30.0), 14)
    ax1.hist(p_dip_hr, bins=bins, color="#1f77b4", alpha=0.65, edgecolor="#111111", label=f"Deep-dipper cand. P (N={len(p_dip_hr)})")
    ax1.hist(p_per_hr, bins=bins, color="#27ae60", alpha=0.92, edgecolor="#111111", label=f"Confirmed periodic WDs (N={len(p_per_hr)})")
    ax1.set_xscale("log")
    ax1.set_xticks([1, 2, 3, 4, 6, 8, 12, 24])
    ax1.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax1.set_xlabel("Best Period (hours, log scale)", fontsize=10)
    ax1.set_ylabel("Number of White Dwarfs", fontsize=10)
    ax1.set_title("(b) Period Distribution of Clean Variables", fontsize=11, fontweight="bold")
    ax1.legend(loc="upper right", fontsize=8.5, framealpha=0.92)
    ax1.grid(axis="y", linestyle="--", alpha=0.35)

    fig.subplots_adjust(left=0.07, right=0.97, top=0.88, bottom=0.13)
    out = FIG_DIR / "fig2_wd_cmd_and_period_distribution.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"  Saved {out.name}")


def make_fig3(df_m: pd.DataFrame, df_sample: pd.DataFrame) -> None:
    """Plot 6-panel showcase of top confirmed periodic WDs and the standout outburst candidate."""
    s_idx = df_sample.set_index("source_id")
    panels = [
        (2951380789991336192, "phase", "Gaia DR3 2951380789991336192 (VSX WD)"),
        (722446385752579840, "phase", "GH Leo / 722446385752579840 (ROT/WD)"),
        (2377863773908424448, "phase", "BV Cet / 2377863773908424448 (ZZ)"),
        (3984115430179696128, "phase", "Gaia DR3 3984115430179696128 (New P)"),
        (1534384148897669248, "phase", "1534384148897669248 (NOT in VSX)"),
        (5135133886317601280, "time", "5135133886317601280 (Unvetted Outburst)"),
    ]
    fig, axes = plt.subplots(2, 3, figsize=(14.4, 7.8))
    for ax, (sid, mode, title) in zip(axes.flat, panels):
        row = df_m[df_m["source_id"] == sid].iloc[0]
        sr = s_idx.loc[sid]
        prep = _load_aligned_ztf(
            sid, float(sr["ra"]), float(sr["dec"]),
            float(sr["pmra"]) if pd.notna(sr["pmra"]) else 0.0,
            float(sr["pmdec"]) if pd.notna(sr["pmdec"]) else 0.0,
        )
        t, y, fc = prep["t"], prep["y_rel"], prep["fc"]
        g_m = fc == "zg"
        r_m = fc == "zr"

        if mode == "phase":
            p_d = float(row["best_period_d"])
            ph = np.mod(t / p_d, 1.0)
            ax.scatter(np.concatenate([ph[g_m], ph[g_m] + 1.0]), np.concatenate([y[g_m], y[g_m]]), s=7, color="#2ca02c", alpha=0.55, label="zg")
            ax.scatter(np.concatenate([ph[r_m], ph[r_m] + 1.0]), np.concatenate([y[r_m], y[r_m]]), s=7, color="#d62728", alpha=0.55, label="zr")
            ax.set_xlim(0.0, 2.0)
            ax.set_xlabel("Orbital / Rotation Phase (2 cycles)", fontsize=8.8)
            sub = f"P = {p_d:.6f} d ({p_d * 24:.2f} h) | G = {float(row['phot_g_mean_mag']):.2f} | d = {float(row['dist_pc']):.1f} pc"
        else:
            ax.scatter(t[g_m], y[g_m], s=11, color="#2ca02c", alpha=0.75, label="zg")
            ax.scatter(t[r_m], y[r_m], s=11, color="#d62728", alpha=0.75, label="zr")
            ax.set_xlabel("Time (MJD)", fontsize=8.8)
            sub = f"Δmax = {float(row['max_sig_bright_mag']):.2f} mag | χ²ᵣ = {float(row['oid_chi2_red']):.1f} | b = {float(row['b']):.1f}°"
            ax.annotate("−2.32 mag\neruption", xy=(59233.11, -2.33), xytext=(59650, -1.95),
                        fontsize=7.6, arrowprops=dict(arrowstyle="->", lw=0.8, color="#333333"),
                        bbox=dict(boxstyle="round,pad=0.2", fc="#fff3cd", ec="#cc9900"))

        ax.invert_yaxis()
        ax.axhline(0.0, color="#666666", lw=0.6, ls="--")
        ax.set_ylabel("Δmag (per-OID aligned)", fontsize=8.8)
        ax.set_title(f"{title}\n{sub}", fontsize=8.7, fontweight="bold")
        ax.legend(loc="best", fontsize=7.5, markerscale=1.4, framealpha=0.85)
        ax.grid(alpha=0.22)

    fig.suptitle("Color #8 — Showcase of Clean Confirmed Periodic & Eruptive 100 pc White Dwarfs (Per-OID Aligned ZTF DR)", fontsize=12.5, fontweight="bold", y=0.98)
    fig.subplots_adjust(left=0.055, right=0.985, top=0.89, bottom=0.08, wspace=0.24, hspace=0.38)
    out = FIG_DIR / "fig3_confirmed_variables_showcase.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"  Saved {out.name}")


def make_fig4(df_m: pd.DataFrame) -> None:
    """Plot forensic proof of three major ZTF DR artifact traps discovered in Color #8."""
    fig, axes = plt.subplots(1, 3, figsize=(14.6, 4.7))

    # Panel (a): Multi-OID zero-point offset trap (2149253075743572224, zr = 0.62 mag jump!).
    sid_a = 2149253075743572224
    za = pd.read_csv(RAW_ZTF_DIR / f"{sid_a}.csv")
    za = za[(za["catflags"] == 0) & (za["filtercode"] == "zr")].copy()
    oid_colors = ["#1f77b4", "#d62728", "#2ca02c", "#9467bd"]
    for i, (oid_val, grp) in enumerate(za.groupby("oid")):
        if len(grp) < 10:
            continue
        axes[0].scatter(grp["mjd"], grp["mag"], s=10, alpha=0.65, color=oid_colors[i % len(oid_colors)],
                        label=f"OID …{str(oid_val)[-5:]} (med={grp['mag'].median():.2f})")
    axes[0].invert_yaxis()
    axes[0].set_xlabel("Time (MJD)", fontsize=9.2)
    axes[0].set_ylabel("Raw ZTF zr Magnitude", fontsize=9.2)
    axes[0].set_title(f"(a) Multi-OID Zero-Point Trap\nGaia DR3 {sid_a} (0.62 mag jump)", fontsize=9.4, fontweight="bold")
    axes[0].legend(loc="best", fontsize=7.6, framealpha=0.9)
    axes[0].grid(alpha=0.25)

    # Panel (b): Sirius-like wide-binary bright-star halo glare (2569398935690514176).
    sid_b = 2569398935690514176
    rb = df_m[df_m["source_id"] == sid_b].iloc[0]
    zb = pd.read_csv(RAW_ZTF_DIR / f"{sid_b}.csv")
    zb = zb[(zb["catflags"] == 0) & (zb["filtercode"].isin(["zg", "zr"]))].copy()
    for band, col in (("zg", "#2ca02c"), ("zr", "#d62728")):
        sub = zb[zb["filtercode"] == band]
        axes[1].scatter(sub["mjd"], sub["mag"], s=12, alpha=0.72, color=col, label=band)
    axes[1].invert_yaxis()
    axes[1].set_xlabel("Time (MJD)", fontsize=9.2)
    axes[1].set_ylabel("Raw ZTF Magnitude", fontsize=9.2)
    axes[1].set_title(
        f"(b) Sirius-Like Wide-Binary Halo Glare\n{sid_b} (G_nb={float(rb['brightest_halo_gmag']):.1f} at {float(rb['brightest_halo_sep_arcsec']):.1f}\", same π)",
        fontsize=9.2, fontweight="bold",
    )
    axes[1].legend(loc="best", fontsize=8.0, framealpha=0.9)
    axes[1].grid(alpha=0.25)

    # Panel (c): Heteroscedastic limiting-magnitude bias (974859547859050240).
    sid_c = 974859547859050240
    rc = df_m[df_m["source_id"] == sid_c].iloc[0]
    zc = pd.read_csv(RAW_ZTF_DIR / f"{sid_c}.csv")
    zc = zc[(zc["catflags"] == 0) & (zc["filtercode"] == "zg")].copy()
    med_c = float(zc["mag"].median())
    fake_br = ((med_c - zc["mag"]) >= 0.45) & (((med_c - zc["mag"]) / zc["magerr"]) >= 5.0)
    axes[2].scatter(zc.loc[~fake_br, "mag"], zc.loc[~fake_br, "magerr"], s=9, alpha=0.45, color="#7f8c8d", label="Normal ZTF zg")
    axes[2].scatter(zc.loc[fake_br, "mag"], zc.loc[fake_br, "magerr"], s=24, alpha=0.9, color="#9b59b6", edgecolor="#111111", lw=0.4, label=f"Fake >5σ raw SNR (N={int(fake_br.sum())})")
    axes[2].axvline(med_c, color="#333333", ls="--", lw=0.8, label=f"Median zg = {med_c:.2f}")
    axes[2].set_xlabel("ZTF zg Magnitude", fontsize=9.2)
    axes[2].set_ylabel("Reported magerr (mag)", fontsize=9.2)
    axes[2].set_title(
        f"(c) Heteroscedastic Faint-Limit Bias\n{sid_c} (χ²ᵣ = {float(rc['oid_chi2_red']):.2f}, G = {float(rc['phot_g_mean_mag']):.2f})",
        fontsize=9.2, fontweight="bold",
    )
    axes[2].legend(loc="upper left", fontsize=7.6, framealpha=0.9)
    axes[2].grid(alpha=0.25)

    fig.suptitle("Color #8 — Forensic Proof of Three Major ZTF DR False-Positive Traps", fontsize=12.5, fontweight="bold", y=0.98)
    fig.subplots_adjust(left=0.055, right=0.985, top=0.82, bottom=0.14, wspace=0.25)
    out = FIG_DIR / "fig4_artifact_traps_and_vsx_benchmark.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"  Saved {out.name}")


def main() -> None:
    """Entry point: build fig1–fig4 and write color8_final_report.md from Phase 3 outputs."""
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    REP_DIR.mkdir(parents=True, exist_ok=True)
    df_m = pd.read_csv(MASTER_CSV, dtype={"source_id": "Int64"}, low_memory=False)
    df_sample = pd.read_csv(SAMPLE_CSV, dtype={"source_id": "Int64"})
    summary = json.loads(SUMMARY_JSON.read_text(encoding="utf-8"))

    make_fig1(df_m, summary)
    make_fig2(df_m)
    make_fig3(df_m, df_sample)
    make_fig4(df_m)
    write_report_clean(df_m, summary, summary["final_bucket_counts"])


def write_report_clean(df_m: pd.DataFrame, summary: dict[str, Any], bc: dict[str, int]) -> None:
    """Format and write `reports/color8_final_report.md` with exact percentages and tables."""
    rc = summary["final_reason_counts_1619"]
    raw_c = summary["raw_sweep_class_counts"]
    n_tot = int(summary["n_total"])
    n_nf = int(summary["n_raw_non_flat"])
    n_conf = int(summary["n_confirmed_total"])
    n_sirius = int(summary["n_sirius_wide_binaries_killed"])

    q_n = int(bc[FINAL_QUIET_OR_INSUFF])
    fp_n = int(bc[FINAL_FP_OID_OR_NOISE])
    ecl_n = int(bc[FINAL_ECLIPSING_OR_DIPPER])
    eru_n = int(bc[FINAL_ERUPTIVE_OR_IRREG_WD])
    per_n = int(bc[FINAL_PERIODIC_WD])

    per_df = df_m[df_m["final_bucket"] == FINAL_PERIODIC_WD].sort_values("oid_ls_power", ascending=False)
    per_rows = []
    for _, r in per_df.iterrows():
        vname = str(r["vsx_name"]) if pd.notna(r["vsx_name"]) and str(r["vsx_name"]).strip() else "—"
        vtype = str(r["vsx_type"]) if pd.notna(r["vsx_type"]) and str(r["vsx_type"]).strip() else "—"
        vp = f"{float(r['vsx_period_d']):.6f}" if pd.notna(r["vsx_period_d"]) else "—"
        per_rows.append(
            f"| `{int(r['source_id'])}` | {float(r['phot_g_mean_mag']):.2f} | {float(r['bp_rp']):.2f} | "
            f"{float(r['dist_pc']):.1f} | `{float(r['best_period_d']):.6f}` ({float(r['best_period_d'])*24:.2f} h) | "
            f"{float(r['oid_ls_power']):.3f} | {float(r['oid_ls_amp_pp']):.3f} | {vname} | {vtype} | {vp} |"
        )

    eru_df = df_m[df_m["final_bucket"] == FINAL_ERUPTIVE_OR_IRREG_WD].sort_values("oid_chi2_red", ascending=False)
    eru_rows = []
    for _, r in eru_df.iterrows():
        vname = str(r["vsx_name"]) if pd.notna(r["vsx_name"]) and str(r["vsx_name"]).strip() else "—"
        vtype = str(r["vsx_type"]) if pd.notna(r["vsx_type"]) and str(r["vsx_type"]).strip() else "—"
        eru_rows.append(
            f"| `{int(r['source_id'])}` | {float(r['phot_g_mean_mag']):.2f} | {float(r['bp_rp']):.2f} | "
            f"{float(r['dist_pc']):.1f} | {float(r['b']):.1f}° | {float(r['oid_amp_p98_p02']):.2f} | "
            f"{float(r['oid_chi2_red']):.1f} | {int(r['n_sig_dip_nights'])} / {int(r['n_sig_bright_nights'])} | {vname} ({vtype}) |"
        )

    dip_df = df_m[df_m["final_bucket"] == FINAL_ECLIPSING_OR_DIPPER].sort_values(["oid_ray_r", "n_sig_dip_nights"], ascending=[False, False]).head(12)
    dip_rows = []
    for _, r in dip_df.iterrows():
        vname = str(r["vsx_name"]) if pd.notna(r["vsx_name"]) and str(r["vsx_name"]).strip() else "—"
        bp_str = f"{float(r['best_period_d']):.6f}" if pd.notna(r["best_period_d"]) else "—"
        ray_str = f"{float(r['oid_ray_r']):.4f}" if pd.notna(r["oid_ray_r"]) else "—"
        dip_rows.append(
            f"| `{int(r['source_id'])}` | {float(r['phot_g_mean_mag']):.2f} | {float(r['bp_rp']):.2f} | "
            f"{float(r['dist_pc']):.1f} | {int(r['n_sig_dip_nights'])} | {float(r['max_sig_dip_mag']):.2f} | "
            f"`{bp_str}` | {ray_str} | {vname} |"
        )

    n_ge40 = int((df_m["ztf_n_total"] >= 40).sum()) if "ztf_n_total" in df_m.columns else (n_tot - int(raw_c["INSUFFICIENT_ZTF"]))
    n_uncat_per = int((per_df["vsx_origin"] == "NOT_IN_VSX").sum()) if "vsx_origin" in per_df.columns else 3
    md = f"""# Color #8 — Unclipped ZTF DR Eclipse & Variability Sweep of {n_tot:,} Nearby (d ≤ 100 pc) Gaia DR3 White Dwarfs (v1.1)

**Author:** Bustabad Alonso, Luis (`ORCID: 0009-0007-7015-0353`)  
**Repository:** `gaia-open-vetting-catalogs` (`c008_100pc_wd_eclipse_sweep/`)  
**Input archives:** ESA Gaia DR3 (`10.1051/0004-6361/202243940`), ZTF DR via SNAD API (`10.1088/1538-3873/aaecbe`), Harvard VizieR AAVSO VSX (`B/vsx/vsx`).

---

## English Abstract

We present an independent, reproducible, unit-tested open-data time-domain audit of **all {n_tot:,} ZTF-visible** (`dec > -28°`, `13.0 ≤ G ≤ 20.5`) nearby (`d ≤ 100 pc`) **Gaia DR3 white dwarfs**. Downloading unclipped dual-band (`zg`/`zr`, `catflags == 0`) ZTF DR light curves yielded **0 download errors** across all `{n_tot:,}` sources (`{n_ge40:,}` with ≥40 epochs). An initial unclipped Rayleigh dip-coherence, two-stage physical-day `BoxLeastSquares`, and non-aliased Lomb–Scargle sweep flagged **{n_nf:,} raw non-flat candidates**. Strict Phase 3 anti-artifact auditing eliminated **{fp_n:,} / {n_nf:,} ({100.0 * fp_n / n_nf:.1f}%)** false positives across **five distinct ZTF systematic traps**: (1) single-band glitches or band disagreements (`{rc['SINGLE_BAND_ARTIFACT']}`), (2) faint Gaussian noise below 5σ (`{rc['FAINT_NOISE_NOT_5SIG']}`), (3) low-significance residuals (`{rc['LOW_SIGNIFICANCE_RESIDUAL']}`), (4) **heteroscedastic limiting-magnitude bias** where upward spikes shrink `magerr` at `G ≥ 19` (`{rc['HETEROSCEDASTIC_LIMIT_BIAS']}`), (5) **Gaia DR3 PSF blends and Sirius-like bright-star halo glare out to 30″** (`{rc['GAIA_NEIGHBOR_BLEND_2P5ARC']}` within `2.5″`, `{rc['GAIA_WING_BLEND_6ARC']}` within `2.5″–6″`, and `{rc['BRIGHT_STAR_HALO_GLARE_30ARC']}` within `6″–30″`, of which **`{n_sirius}`** are physical wide binaries sharing the WD's parallax!), plus `{rc['LOW_R2_OR_ALIAS_RESIDUAL']}` low-`R²`/alias residuals and `{rc['OID_ZERO_POINT_OFFSET']}` multi-OID zero-point offsets.

The resulting ultra-pure census isolates **`{n_conf}` clean active/variable 100 pc white dwarfs (`{100.0 * n_conf / n_tot:.2f}%`)**: **`{per_n}`** confirmed periodic WDs (including exact recoveries of `GH Leo`, `BV Cet`, `MS Peg`, and `Gaia DR3 2951380789991336192`, `ZTF J014635.73+491443.0` (`EW:`, half-period `0.085737 d` vs. `0.1715 d`), newly measured periods for `Gaia DR3 3984115430179696128` (`0.186039 d`) and `Gaia DR3 3857118439852847744` (`1.051746 d`), plus `{n_uncat_per}` uncatalogued periodic WDs), **`{eru_n}`** high-`χ²ᵣ ≥ 3.0` eruptive/flaring/CV WDs (recovering novalike `NSV 25966` and highlighting unvetted `2.32 mag` outburst candidate `Gaia DR3 5135133886317601280`), and **`{ecl_n}`** isolated dual-band 5σ deep-dipper candidates — while honestly reporting **`0`** unblended razor-sharp periodic deep eclipsing binaries (`mc_fap < 0.02`) inside 100 pc in ZTF DR.

---

## Resumen en Español (para entenderlo sin ser astrofísico)

### ¿Qué hicimos?
Esta noche dejamos el ordenador descargando y revisando **una por una las {n_tot:,} enanas blancas cercanas (a menos de 100 pársecs, ~326 años luz)** visibles desde el telescopio **ZTF** (`dec > -28°`). No se perdió **ni una sola descarga** (`0` errores en `{n_tot:,}` estrellas).

La primera pasada automática encontró **`{n_nf:,}` enanas blancas «raras»** (con posibles eclipses, caídas bruscas, destellos o variaciones periódicas). En la Fase 3 pasamos a esas `{n_nf:,}` candidatas por una **auditoría forense implacable** y descubrimos algo muy útil para la comunidad astronómica: **el `{100.0 * fp_n / n_nf:.1f}%` (`{fp_n:,}` de `{n_nf:,}`) eran falsas alarmas causadas por 5 trampas reales de ZTF.**

### Tabla final de las 5 categorías (`N = {n_tot:,}`)

| Categoría final | Estrellas | % del total | Qué significa |
|---|---:|---:|---|
| `QUIET_OR_INSUFFICIENT_ZTF_WD` | **{q_n:,}** | {100.0 * q_n / n_tot:.2f}% | Tranquilas/planas (`{raw_c['FLAT_CONSTANT_WD']:,}`) o con menos de 40 fotos en ZTF (`{raw_c['INSUFFICIENT_ZTF']:,}`) |
| `FALSE_POSITIVE_OID_BLEND_OR_FAINT_NOISE` | **{fp_n:,}** | {100.0 * fp_n / n_tot:.2f}% | Falsas alarmas eliminadas por las 5 trampas de ZTF y vecinos Gaia hasta 30″ |
| `CONFIRMED_ECLIPSING_OR_DEEP_DIPPER_WD` | **{ecl_n:,}** | {100.0 * ecl_n / n_tot:.2f}% | Candidatas limpias con ≥4–5 caídas fuertes (`5σ`) en dos colores (`0` eclipses periódicos ultra-nítidos `mc_fap < 0.02`) |
| `CONFIRMED_ERUPTIVE_OR_IRREGULAR_WD` | **{eru_n:,}** | {100.0 * eru_n / n_tot:.2f}% | Eruptivas / variables cataclísmicas / con fulguraciones (`χ²ᵣ ≥ 3.0`), sin vecinos ni halos |
| `CONFIRMED_PERIODIC_VARIABLE_WD` | **{per_n:,}** | {100.0 * per_n / n_tot:.2f}% | Variables periódicas ultra-limpias confirmadas en banda `g` y `r` (con alias de batido de 1/2 días) |

### Las 5 trampas reales de ZTF que cazamos (de `{n_nf:,}` alertas)

| Motivo de descarte / resultado | Cantidad | Explicación sencilla |
|---|---:|---|
| `SINGLE_BAND_ARTIFACT` | **{rc['SINGLE_BAND_ARTIFACT']}** | Solo aparece en un color (verde `g` o rojo `r`) o los periodos no coinciden |
| `FAINT_NOISE_NOT_5SIG` | **{rc['FAINT_NOISE_NOT_5SIG']}** | Ruido estadístico normal en estrellas débiles (`< 5σ`) |
| `LOW_SIGNIFICANCE_RESIDUAL` | **{rc['LOW_SIGNIFICANCE_RESIDUAL']}** | Variación demasiado pequeña tras limpiar la curva |
| `HETEROSCEDASTIC_LIMIT_BIAS` | **{rc['HETEROSCEDASTIC_LIMIT_BIAS']}** | **Trampa del límite de ZTF:** en estrellas `G ≥ 19`, un golpe de ruido hacia arriba encoge su barra de error (`magerr`), simulando un «estallido >5σ» con `χ²ᵣ` casi plano |
| `BRIGHT_STAR_HALO_GLARE_30ARC` | **{rc['BRIGHT_STAR_HALO_GLARE_30ARC']}** | **Deslumbramiento tipo Sirio (`6″–30″`):** **`{n_sirius}`** son **binarias anchas reales** (misma paralaje en Gaia) donde una estrella brillante (`G = 7–12`) mete su halo en la medida de la enana blanca |
| `GAIA_NEIGHBOR_BLEND_2P5ARC` | **{rc['GAIA_NEIGHBOR_BLEND_2P5ARC']}** | Estrella pegada a menos de `2.5″` (incluye `6888046005595865472`, contaminada por la pulsante `DSCT|GDOR|SXPHE` `6888046005594685312`!) |
| `LOW_R2_OR_ALIAS_RESIDUAL` | **{rc['LOW_R2_OR_ALIAS_RESIDUAL']}** | Ajuste periódico débil (`R²` bajo) o alias residual |
| `OID_ZERO_POINT_OFFSET` | **{rc['OID_ZERO_POINT_OFFSET']}** | **Salto entre campos (`OID`) de ZTF:** la misma estrella tiene distinta calibración base (`0.15–0.82 mag`) en dos identificadores distintos |
| `GAIA_WING_BLEND_6ARC` | **{rc['GAIA_WING_BLEND_6ARC']}** | Estrella cercana en el ala de la PSF (`2.5″–6″`) |
| `NONE` (**Limpias confirmadas**) | **{rc['NONE']}** | Sobreviven a todas las pruebas fotométricas y astrométricas |

![Clasificación final y embudo anti-artefactos](../figures/fig1_100pc_wd_5bucket_breakdown.png)

---

## Resultados limpios destacados (`N = {n_conf}`)

### 1. Variables periódicas confirmadas (`N = {per_n}`)

| Gaia DR3 `source_id` | `G` | `BP-RP` | `d` (pc) | Periodo (d / h) | `LS power` | Amp pp | VSX | Tipo | `P_VSX` (d) |
|---|---:|---:|---:|---|---:|---:|---|---|---:|
{chr(10).join(per_rows)}

- **Validación cruzada impecable:** recuperamos `GH Leo` (`0.141654 d` vs. `0.1417 d` en VSX), `Gaia DR3 2951380789991336192` (`0.185960 d` vs. `0.1860 d` en VSX), `BV Cet` (`ZZ`), `MS Peg` (`R`, `0.173667 d` vs. `0.1737 d` en VSX — corregido desde alias en `v1.1`), `ZTF J014635.73+491443.0` (`EW:`, `0.085737 d` = mitad de `0.1715 d`), medimos los periodos que faltaban en VSX para `Gaia DR3 3984115430179696128` (`0.186039 d`) y `Gaia DR3 3857118439852847744` (`1.051746 d`), e identificamos **{n_uncat_per} periódicas ausentes en VSX** (`2940050734981714432`, `1534384148897669248` a `36.1 pc` y `3007183101043508608`).
- **Acierto anti-contaminación:** `6888046005595865472` parecía una enana blanca de 61 minutos, pero nuestro cruce de vecinos `≤2.5″` demostró que está mezclada con `Gaia DR3 6888046005594685312` (`DSCT|GDOR|SXPHE`, `P = 0.0407 d`).

### 2. Eruptivas / variables cataclísmicas / con fulguraciones (`χ²ᵣ ≥ 3.0`, `N = {eru_n}`)

| Gaia DR3 `source_id` | `G` | `BP-RP` | `d` (pc) | `b` | Amp `p98-p02` | `χ²ᵣ` | Noches dip / bright | VSX |
|---|---:|---:|---:|---:|---:|---:|---|---|
{chr(10).join(eru_rows)}

- Recuperamos la variable cataclísmica tipo novalike **`NSV 25966`** (`χ²ᵣ = 113.4`) y destacamos **`5135133886317601280`** (`b = -73.4°`, `d = 55.2 pc`, `χ²ᵣ = 43.2`, erupción/fulguración de **`2.32 mag`** en `zr` hasta `16.62 mag` en MJD `59233.11`). Nota honesta: varias candidatas `G ≥ 19` con `BP-RP > 1.2` pueden ser **pares enana blanca + enana roja/subestelar sin resolver** cuya componente fría produce fulguraciones cromosféricas, o variables cataclísmicas débiles; requieren espectroscopía o fotometría de alta cadencia para confirmarlo.

### 3. Top 12 candidatas limpias de caídas profundas (`DEEP_DIPPER`, `N = {ecl_n}` total)

| Gaia DR3 `source_id` | `G` | `BP-RP` | `d` (pc) | Noches `5σ` dip | `Δmag` máx | `P_cand` (d) | `ray_r` | VSX |
|---|---:|---:|---:|---:|---:|---|---:|---|
{chr(10).join(dip_rows)}

### Nota honesta sobre el resultado nulo de eclipses ultra-nítidos en 100 pc
Tras eliminar las 5 trampas anteriores, **ninguna enana blanca aislada de nuestra muestra de `{n_tot:,}` estrellas dentro de `100 pc` pasó el umbral estricto de eclipse periódico ultra-nítido (`mc_fap < 0.02`) en ZTF DR**. Esto es físicamente coherente: los eclipses profundos y estrechos entre dos enanas blancas (o WD+BD) son intrínsecamente raros (la mayoría de los sistemas famosos como `ZTF J1539+5027` están a `~1–3 kpc`, no a `100 pc`), y la cadencia de ZTF DR puede perder eclipses de solo `3–10 minutos` si no coinciden al menos `4` noches. Las **`{ecl_n}` candidatas `DEEP_DIPPER`** son precisamente la lista limpia y priorizada para seguimiento rápido.

---

## Figuras de verificación

- ![Diagrama CMD y distribución de periodos](../figures/fig2_wd_cmd_and_period_distribution.png)
- ![Galería de variables periódicas y eruptivas confirmadas](../figures/fig3_confirmed_variables_showcase.png)
- ![Pruebas forenses de tres trampas de ZTF DR](../figures/fig4_artifact_traps_and_vsx_benchmark.png)

---

## Reproducibilidad

- Pruebas unitarias sin conexión: `pytest c008_100pc_wd_eclipse_sweep/tests -q` (**14 pruebas**).
- Pipeline completo:
  1. `src/step1_build_sample.py` (muestra Gaia DR3 `N = {n_tot:,}`)
  2. `src/step2_overnight_sweep.py` (descarga ZTF DR sin recorte + barrido Rayleigh/BLS/LS)
  3. `src/step3_anti_artifact_vetting.py` (alineación por `oid`, filtro `5σ`, cota de error en reposo, `χ²ᵣ ≥ 3.0`, vecinos/halos Gaia DR3 `≤30″` y cruce AAVSO VSX)
  4. `src/step4_report_and_figures.py` (4 figuras y este informe)
  5. `src/step5_build_zenodo_release.py` (paquete `v1.1` verificado con SHA-256)
"""
    REPORT_MD.write_text(md, encoding="utf-8")
    print(f"  Saved {REPORT_MD.name}")


if __name__ == "__main__":
    main()
