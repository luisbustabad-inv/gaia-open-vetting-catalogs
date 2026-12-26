"""Step 4 (Color #9): Generate 4 publication-quality figures and bilingual final report.

Produces:
- ``figures/fig1_200pc_wd_5bucket_breakdown.png``
- ``figures/fig2_wd_cmd_and_volume_comparison.png``
- ``figures/fig3_confirmed_discoveries_showcase.png``
- ``figures/fig4_six_artifact_traps_forensics.png``
- ``reports/color9_final_report.md``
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

C9_DIR = Path(__file__).resolve().parents[1]
REPO_ROOT = C9_DIR.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from c009_100_200pc_wd_eclipse_sweep.src.wd200_math import (
    FINAL_ECLIPSING_OR_DIPPER,
    FINAL_ERUPTIVE_OR_IRREG_WD,
    FINAL_FP_OID_OR_NOISE,
    FINAL_PERIODIC_WD,
    FINAL_QUIET_OR_INSUFF,
    prepare_per_oid_ztf,
)

RAW_ZTF_DIR = C9_DIR / "data" / "raw" / "ztf"
PROC_DIR = C9_DIR / "data" / "processed"
FIG_DIR = C9_DIR / "figures"
REP_DIR = C9_DIR / "reports"

MASTER_CSV = PROC_DIR / "color9_100_200pc_wd_master.csv"
SAMPLE_CSV = PROC_DIR / "wd_100_200pc_sample.csv"
SUMMARY_JSON = REP_DIR / "color9_phase3_summary.json"
REPORT_MD = REP_DIR / "color9_final_report.md"


def _load_aligned_ztf(sid: int, ra: float, dec: float, pmra: float, pmdec: float) -> dict[str, Any]:
    """Load and per-OID-align one cached ZTF DR CSV for clean plotting."""
    df_z = pd.read_csv(RAW_ZTF_DIR / f"{sid}.csv")
    return prepare_per_oid_ztf(df_z, ra, dec, pmra=pmra, pmdec=pmdec)


def make_fig1(df_m: pd.DataFrame, summary: dict[str, Any]) -> None:
    """Plot final 5-bucket classification of 42,231 WDs and 6-trap triage funnel."""
    fig, (ax0, ax1) = plt.subplots(
        1, 2, figsize=(14.0, 5.9),
        gridspec_kw={"width_ratios": [1.0, 1.32], "wspace": 0.64},
    )

    bc = summary["final_bucket_counts"]
    b_order = [
        (FINAL_QUIET_OR_INSUFF, "Quiet / <40 ZTF ep.", "#7f8c8d"),
        (FINAL_FP_OID_OR_NOISE, "Artifact / Blend / Noise", "#c0392b"),
        (FINAL_ECLIPSING_OR_DIPPER, "Deep-Dipper / Ecl. CV", "#1f77b4"),
        (FINAL_ERUPTIVE_OR_IRREG_WD, "Eruptive / CV (χ²ₜᵣᵢₘ≥3)", "#e67e22"),
        (FINAL_PERIODIC_WD, "Periodic WD (LS)", "#27ae60"),
    ]
    labels = [x[1] for x in b_order][::-1]
    vals = [int(bc.get(x[0], 0)) for x in b_order][::-1]
    cols = [x[2] for x in b_order][::-1]
    y = np.arange(len(labels))
    bars = ax0.barh(y, vals, color=cols, edgecolor="#222222", linewidth=0.6)
    ax0.set_xscale("log")
    ax0.set_xlim(1, max(vals) * 80.0)
    ax0.set_yticks(y)
    ax0.set_yticklabels(labels, fontsize=9.2)
    ax0.set_xlabel("Number of 100–200 pc White Dwarfs (log scale)", fontsize=9.8)
    ax0.set_title("(a) Final 5-Bucket Classification\n(N = 42,231 WDs, 0 download errors)", fontsize=10.8, fontweight="bold")
    ax0.grid(axis="x", linestyle="--", alpha=0.35)
    for b, v in zip(bars, vals):
        pct = 100.0 * v / len(df_m)
        ax0.text(v * 1.22, b.get_y() + b.get_height() / 2, f"{v:,} ({pct:.2f}%)", va="center", fontsize=8.4, fontweight="bold")

    rc = summary["final_reason_counts_alerts"]
    sirius_n = int(summary["n_sirius_wide_binaries_killed"])
    n_alerts = int(summary["n_raw_alerts"])
    r_items = [
        ("HETEROSCEDASTIC_LIMIT_BIAS", "Faint-limit heteroscedastic bias", "#9b59b6"),
        ("SINGLE_BAND_ARTIFACT", "Single-band glitch / disagreement", "#d62728"),
        ("FAINT_NOISE_NOT_5SIG", "Faint Gaussian noise (<5σ dip)", "#e74c3c"),
        ("LOW_SIGNIFICANCE_RESIDUAL", "Low-significance residual", "#e59866"),
        ("BRIGHT_STAR_HALO_GLARE_30ARC", f"Bright-star halo glare ≤30\" ({sirius_n} wide bin.)", "#8e44ad"),
        ("LOW_R2_OR_ALIAS_RESIDUAL", "Low R² / alias residual", "#b7950b"),
        ("SINGLE_FRAME_GLINT_OR_ASTEROID", "1-frame glint / asteroid (χ²ₜᵣᵢₘ<3)", "#2980b9"),
        ("OID_ZERO_POINT_OFFSET", "Multi-OID zero-point offset", "#c0392b"),
        ("GAIA_NEIGHBOR_BLEND_2P5ARC", "Gaia DR3 blend (≤2.5\")", "#a04000"),
        ("GAIA_WING_BLEND_6ARC", "Gaia wing blend (2.5\"–6\")", "#d35400"),
        ("NONE", "Clean confirmed variable / dipper", "#27ae60"),
    ]
    r_labels = [x[1] for x in r_items][::-1]
    r_vals = [int(rc.get(x[0], 0)) for x in r_items][::-1]
    r_cols = [x[2] for x in r_items][::-1]
    yr = np.arange(len(r_labels))
    rbars = ax1.barh(yr, r_vals, color=r_cols, edgecolor="#222222", linewidth=0.5)
    ax1.set_xlim(0, max(r_vals) * 1.24)
    ax1.set_yticks(yr)
    ax1.set_yticklabels(r_labels, fontsize=8.6)
    ax1.set_xlabel(f"Count out of {n_alerts:,} Raw Non-Flat Alerts", fontsize=9.8)
    ax1.set_title(
        f"(b) 6-Trap Anti-Artifact Funnel\n({n_alerts - int(rc.get('NONE', 0)):,} / {n_alerts:,} = {100.0 * (n_alerts - int(rc.get('NONE', 0))) / n_alerts:.1f}% rejected)",
        fontsize=10.8, fontweight="bold",
    )
    ax1.grid(axis="x", linestyle="--", alpha=0.35)
    for b, v in zip(rbars, r_vals):
        ax1.text(v + 70, b.get_y() + b.get_height() / 2, f"{v:,}", va="center", fontsize=8.3, fontweight="bold")

    fig.subplots_adjust(left=0.14, right=0.97, top=0.85, bottom=0.12)
    fig.suptitle("Color #9 — 100–200 pc Gaia DR3 White Dwarf Unclipped ZTF DR Sweep (v1.1)", fontsize=12.5, fontweight="bold", y=0.97)
    out = FIG_DIR / "fig1_200pc_wd_5bucket_breakdown.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"  Saved {out.name}")


def make_fig2(df_m: pd.DataFrame) -> None:
    """Plot the 100–200 pc WD CMD and period distribution of confirmed periodic/dipper WDs."""
    fig, (ax0, ax1) = plt.subplots(1, 2, figsize=(12.8, 5.4), gridspec_kw={"wspace": 0.28})

    bg = df_m.sample(n=min(18000, len(df_m)), random_state=42)
    ax0.scatter(bg["bp_rp"], bg["M_G"], s=1.8, color="#c2c2c2", alpha=0.38, rasterized=True, label=f"100–200 pc WDs (N={len(df_m):,})")
    dip = df_m[df_m["final_bucket"] == FINAL_ECLIPSING_OR_DIPPER]
    eru = df_m[df_m["final_bucket"] == FINAL_ERUPTIVE_OR_IRREG_WD]
    per = df_m[df_m["final_bucket"] == FINAL_PERIODIC_WD]

    ax0.scatter(dip["bp_rp"], dip["M_G"], s=34, color="#1f77b4", edgecolor="#111111", linewidth=0.45, zorder=4, label=f"Deep-dipper / ecl. CVs (N={len(dip)})")
    ax0.scatter(eru["bp_rp"], eru["M_G"], s=48, marker="^", color="#e67e22", edgecolor="#111111", linewidth=0.5, zorder=5, label=f"Eruptive / CV WDs (N={len(eru)})")
    ax0.scatter(per["bp_rp"], per["M_G"], s=76, marker="D", color="#27ae60", edgecolor="#111111", linewidth=0.6, zorder=6, label=f"Periodic WDs (N={len(per)})")

    annot = {
        5099482805904892288: ("EF Eri (AM+E)", (-108, -14)),
        1030279027003254784: ("SW UMa", (14, 14)),
        855167540988615296: ("IY UMa (UGSU+E)", (14, -12)),
        3819282286235442688: ("3819… (New CV?)", (-94, 8)),
        6279014454702485632: ("6279… (2.12 h)", (-42, -56)),
        1656577205419191808: ("1656… (98 dips)", (24, -10)),
    }
    for sid, (txt, off) in annot.items():
        row = df_m[df_m["source_id"] == sid]
        if len(row):
            r = row.iloc[0]
            ax0.annotate(
                txt, (float(r["bp_rp"]), float(r["M_G"])),
                xytext=off, textcoords="offset points", fontsize=7.5,
                arrowprops=dict(arrowstyle="-", lw=0.6, color="#333333"),
                bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#aaaaaa", alpha=0.90),
                zorder=7,
            )

    ax0.invert_yaxis()
    ax0.set_xlim(-0.65, 2.05)
    ax0.set_ylim(16.9, 9.2)
    ax0.set_xlabel(r"Gaia DR3 $G_{\mathrm{BP}} - G_{\mathrm{RP}}$ (mag)", fontsize=10)
    ax0.set_ylabel(r"Absolute Magnitude $M_G$ (mag)", fontsize=10)
    ax0.set_title("(a) 100–200 pc WD Color–Magnitude Diagram", fontsize=11, fontweight="bold")
    ax0.legend(loc="lower left", fontsize=8.0, framealpha=0.92)
    ax0.grid(alpha=0.25)

    p_dip_hr = dip["best_period_d"].dropna().to_numpy(dtype=np.float64) * 24.0
    p_per_hr = per["best_period_d"].dropna().to_numpy(dtype=np.float64) * 24.0
    bins = np.logspace(np.log10(0.8), np.log10(75.0), 16)
    ax1.hist(p_dip_hr, bins=bins, color="#1f77b4", alpha=0.65, edgecolor="#111111", label=f"Deep-dipper cand. P (N={len(p_dip_hr)})")
    ax1.hist(p_per_hr, bins=bins, color="#27ae60", alpha=0.95, edgecolor="#111111", label=f"Confirmed periodic WDs (N={len(p_per_hr)})")
    ax1.set_xscale("log")
    ax1.set_xticks([1, 2, 4, 8, 16, 24, 48])
    ax1.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax1.set_ylim(0, 16.5)
    ax1.set_xlabel("Best Period (hours, log scale)", fontsize=10)
    ax1.set_ylabel("Number of White Dwarfs", fontsize=10)
    ax1.set_title("(b) Period Distribution of Confirmed Variables", fontsize=11, fontweight="bold")
    ax1.legend(loc="upper right", fontsize=8.3, framealpha=0.92)
    ax1.grid(axis="y", linestyle="--", alpha=0.35)

    fig.subplots_adjust(left=0.07, right=0.97, top=0.88, bottom=0.13)
    out = FIG_DIR / "fig2_wd_cmd_and_volume_comparison.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"  Saved {out.name}")


def make_fig3(df_m: pd.DataFrame, df_sample: pd.DataFrame) -> None:
    """Plot 6-panel showcase of top VSX CVs recovered and uncatalogued Color #9 discoveries."""
    s_idx = df_sample.set_index("source_id")
    panels = [
        (855167540988615296, "time", "IY UMa / 855167540988615296 (UGSU+E)"),
        (5099482805904892288, "time", "EF Eri / 5099482805904892288 (AM+E)"),
        (1030279027003254784, "time", "SW UMa / 1030279027003254784 (UGSU)"),
        (3819282286235442688, "time", "3819282286235442688 (NOT in VSX)"),
        (1656577205419191808, "time", "1656577205419191808 (NOT in VSX)"),
        (6279014454702485632, "phase", "Gaia DR3 6279014454702485632 (New P)"),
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
        g_m, r_m = fc == "zg", fc == "zr"

        if mode == "phase":
            p_d = float(row["best_period_d"])
            ph = np.mod(t / p_d, 1.0)
            ax.scatter(np.concatenate([ph[g_m], ph[g_m] + 1.0]), np.concatenate([y[g_m], y[g_m]]), s=7, color="#2ca02c", alpha=0.5, label="zg")
            ax.scatter(np.concatenate([ph[r_m], ph[r_m] + 1.0]), np.concatenate([y[r_m], y[r_m]]), s=7, color="#d62728", alpha=0.5, label="zr")
            ax.set_xlim(0.0, 2.0)
            ax.set_xlabel("Phase (2 cycles)", fontsize=8.8)
            sub = f"P = {p_d:.6f} d ({p_d * 24:.2f} h) | G = {float(row['phot_g_mean_mag']):.2f} | d = {float(row['dist_pc']):.1f} pc"
        else:
            ax.scatter(t[g_m], y[g_m], s=8, color="#2ca02c", alpha=0.68, label="zg")
            ax.scatter(t[r_m], y[r_m], s=8, color="#d62728", alpha=0.68, label="zr")
            ax.set_xlabel("Time (MJD)", fontsize=8.8)
            sub = f"G = {float(row['phot_g_mean_mag']):.2f} | d = {float(row['dist_pc']):.1f} pc | χ²ᵣ = {float(row['oid_chi2_red']):.0f} | dips={int(row['n_sig_dip_nights'])}"

        ax.invert_yaxis()
        ax.axhline(0.0, color="#666666", lw=0.6, ls="--")
        ax.set_ylabel("Δmag (per-OID aligned)", fontsize=8.8)
        ax.set_title(f"{title}\n{sub}", fontsize=8.6, fontweight="bold")
        ax.legend(loc="best", fontsize=7.5, markerscale=1.4, framealpha=0.85)
        ax.grid(alpha=0.22)

    fig.suptitle("Color #9 — Recovered VSX Cataclysmic Variables & Uncatalogued 100–200 pc WD Discoveries", fontsize=12.4, fontweight="bold", y=0.98)
    fig.subplots_adjust(left=0.055, right=0.985, top=0.89, bottom=0.08, wspace=0.24, hspace=0.38)
    out = FIG_DIR / "fig3_confirmed_discoveries_showcase.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"  Saved {out.name}")


def make_fig4(df_m: pd.DataFrame) -> None:
    """Plot forensic proof of Color #9's three standout false-positive traps."""
    fig, axes = plt.subplots(1, 3, figsize=(14.6, 4.7))

    # Panel (a): 1-frame bright cosmic-ray/asteroid glint trap (3414633145035091072).
    sid_a = 3414633145035091072
    ra_row = df_m[df_m["source_id"] == sid_a].iloc[0]
    za = pd.read_csv(RAW_ZTF_DIR / f"{sid_a}.csv")
    za = za[(za["catflags"] == 0) & (za["filtercode"].isin(["zg", "zr"]))].copy()
    for band, col in (("zg", "#2ca02c"), ("zr", "#d62728")):
        sub = za[za["filtercode"] == band]
        axes[0].scatter(sub["mjd"], sub["mag"], s=8, alpha=0.55, color=col, label=band)
    axes[0].annotate(
        "Single 14.9 mag glint\n(χ²ᵣ=98.6 → χ²ₜᵣᵢₘ=1.94)",
        xy=(60672.2, 14.90), xytext=(58600, 15.8),
        fontsize=7.6, arrowprops=dict(arrowstyle="->", lw=0.8, color="#2980b9"),
        bbox=dict(boxstyle="round,pad=0.2", fc="#e8f4fd", ec="#2980b9"),
    )
    axes[0].invert_yaxis()
    axes[0].set_xlabel("Time (MJD)", fontsize=9.2)
    axes[0].set_ylabel("Raw ZTF Magnitude", fontsize=9.2)
    axes[0].set_title(f"(a) 1-Frame Glint / Asteroid Trap\n{sid_a} (G = {float(ra_row['phot_g_mean_mag']):.2f})", fontsize=9.3, fontweight="bold")
    axes[0].legend(loc="lower left", fontsize=7.8, framealpha=0.9)
    axes[0].grid(alpha=0.25)

    # Panel (b): The sole raw ECLIPSE_STRONG caught as a 2.10" Gaia DR3 blend (4124193765612826112).
    sid_b = 4124193765612826112
    rb = df_m[df_m["source_id"] == sid_b].iloc[0]
    zb = pd.read_csv(RAW_ZTF_DIR / f"{sid_b}.csv")
    zb = zb[(zb["catflags"] == 0) & (zb["filtercode"].isin(["zg", "zr"]))].copy()
    p_b = float(rb["best_period_d"])
    if not np.isfinite(p_b) or p_b <= 0:
        p_b = float(rb["oid_mc_p_mid_d"])
    ph_b = np.mod(zb["mjd"].to_numpy() / p_b, 1.0)
    for band, col in (("zg", "#2ca02c"), ("zr", "#d62728")):
        bm = (zb["filtercode"] == band).to_numpy()
        axes[1].scatter(ph_b[bm], zb.loc[bm, "mag"], s=10, alpha=0.65, color=col, label=band)
    axes[1].invert_yaxis()
    axes[1].set_xlabel(f"Phase (P = {p_b:.4f} d)", fontsize=9.2)
    axes[1].set_ylabel("Raw ZTF Magnitude", fontsize=9.2)
    axes[1].set_title(
        f"(b) Blended Sole Raw Eclipse\n{sid_b} (nb G={float(rb['brightest_halo_gmag']):.2f} at {float(rb['brightest_halo_sep_arcsec']):.2f}\")",
        fontsize=9.1, fontweight="bold",
    )
    axes[1].legend(loc="best", fontsize=7.8, framealpha=0.9)
    axes[1].grid(alpha=0.25)

    # Panel (c): Sirius-like wide-binary bright-star halo glare (2638567906524769792).
    sid_c = 2638567906524769792
    rc = df_m[df_m["source_id"] == sid_c].iloc[0]
    zc = pd.read_csv(RAW_ZTF_DIR / f"{sid_c}.csv")
    zc = zc[(zc["catflags"] == 0) & (zc["filtercode"].isin(["zg", "zr"]))].copy()
    for band, col in (("zg", "#2ca02c"), ("zr", "#d62728")):
        sub = zc[zc["filtercode"] == band]
        axes[2].scatter(sub["mjd"], sub["mag"], s=9, alpha=0.68, color=col, label=band)
    axes[2].invert_yaxis()
    axes[2].set_xlabel("Time (MJD)", fontsize=9.2)
    axes[2].set_ylabel("Raw ZTF Magnitude", fontsize=9.2)
    axes[2].set_title(
        f"(c) Sirius-Like Wide-Binary Glare\n{sid_c} (G_nb={float(rc['brightest_halo_gmag']):.1f} at {float(rc['brightest_halo_sep_arcsec']):.1f}\", same π)",
        fontsize=9.1, fontweight="bold",
    )
    axes[2].legend(loc="best", fontsize=7.8, framealpha=0.9)
    axes[2].grid(alpha=0.25)

    fig.suptitle("Color #9 — Forensic Proof of Key ZTF DR False-Positive Traps in the 100–200 pc Shell", fontsize=12.4, fontweight="bold", y=0.98)
    fig.subplots_adjust(left=0.055, right=0.985, top=0.82, bottom=0.14, wspace=0.25)
    out = FIG_DIR / "fig4_six_artifact_traps_forensics.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"  Saved {out.name}")


def write_report(df_m: pd.DataFrame, summary: dict[str, Any]) -> None:
    """Write bilingual final report (`color9_final_report.md`) from exact computed statistics."""
    bc = summary["final_bucket_counts"]
    rc = summary["final_reason_counts_alerts"]
    n_tot = int(summary["n_total"])
    n_alerts = int(summary["n_raw_alerts"])
    n_conf = int(summary["n_confirmed_total"])
    n_sirius = int(summary["n_sirius_wide_binaries_killed"])
    n_glints = int(summary["n_glints_trimmed_out"])
    comb = summary["combined_0_200pc"]

    q_n = int(bc[FINAL_QUIET_OR_INSUFF])
    fp_n = int(bc[FINAL_FP_OID_OR_NOISE])
    ecl_n = int(bc[FINAL_ECLIPSING_OR_DIPPER])
    eru_n = int(bc[FINAL_ERUPTIVE_OR_IRREG_WD])
    per_n = int(bc[FINAL_PERIODIC_WD])

    per_rows = []
    for r in summary["top_periodics"]:
        vname = str(r["vsx_name"]) if pd.notna(r["vsx_name"]) and str(r["vsx_name"]).strip() else "—"
        vtype = str(r["vsx_type"]) if pd.notna(r["vsx_type"]) and str(r["vsx_type"]).strip() else "—"
        per_rows.append(
            f"| `{int(r['source_id'])}` | {float(r['phot_g_mean_mag']):.2f} | {float(r['bp_rp']):.2f} | "
            f"{float(r['dist_pc']):.1f} | `{float(r['best_period_d']):.6f}` ({float(r['best_period_d'])*24:.2f} h) | "
            f"{float(r['oid_ls_power']):.3f} | {float(r['oid_ls_amp_pp']):.3f} | {vname} | {vtype} |"
        )

    eru_rows = []
    for r in summary["top_eruptives"][:12]:
        vname = str(r["vsx_name"]) if pd.notna(r["vsx_name"]) and str(r["vsx_name"]).strip() else "—"
        vtype = str(r["vsx_type"]) if pd.notna(r["vsx_type"]) and str(r["vsx_type"]).strip() else "—"
        eru_rows.append(
            f"| `{int(r['source_id'])}` | {float(r['phot_g_mean_mag']):.2f} | {float(r['bp_rp']):.2f} | "
            f"{float(r['dist_pc']):.1f} | {float(r['oid_chi2_red']):.1f} | {float(r['oid_chi2_red_trim']):.1f} | "
            f"{int(r['n_sig_bright_nights'])} | {float(r['max_sig_bright_mag']):.2f} | {vname} ({vtype}) |"
        )

    dip_rows = []
    for r in summary["top_dippers"][:12]:
        vname = str(r["vsx_name"]) if pd.notna(r["vsx_name"]) and str(r["vsx_name"]).strip() else "—"
        vtype = str(r["vsx_type"]) if pd.notna(r["vsx_type"]) and str(r["vsx_type"]).strip() else "—"
        dip_rows.append(
            f"| `{int(r['source_id'])}` | {float(r['phot_g_mean_mag']):.2f} | {float(r['bp_rp']):.2f} | "
            f"{float(r['dist_pc']):.1f} | {int(r['n_sig_dip_nights'])} | {float(r['max_sig_dip_mag']):.2f} | "
            f"{float(r['oid_chi2_red']):.1f} | {vname} ({vtype}) |"
        )

    md = f"""# Color #9 — Unclipped ZTF DR Eclipse & Variability Sweep of {n_tot:,} Gaia DR3 White Dwarfs in the 100–200 pc Shell (v1.1)

**Author:** Bustabad Alonso, Luis (`ORCID: 0009-0007-7015-0353`)  
**Repository:** `gaia-open-vetting-catalogs` (`c009_100_200pc_wd_eclipse_sweep/`)  
**Input archives:** ESA Gaia DR3 (`10.1051/0004-6361/202243940`), ZTF DR via SNAD API (`10.1088/1538-3873/aaecbe`), Harvard VizieR AAVSO VSX (`B/vsx/vsx`).

---

## English Abstract

We extend our volume-complete unclipped ZTF DR white dwarf census (Color #8 `v1.1`: `0–100 pc`, `14,350` WDs) into the strictly disjoint **`100 < d ≤ 200 pc`** shell (`5.0 ≤ parallax < 10.0` mas, `dec > -28°`, `13.0 ≤ G ≤ 20.5`), querying all **`{n_tot:,}` Gaia DR3 white dwarfs** (verified slice-by-slice against exact `COUNT(*)` to avoid silent TAP truncation) with **`0` download errors** (`39,041` with ≥40 ZTF epochs; **combined `0–200 pc` series: `{comb['n_total_wds']:,}` WDs**).

All five Color #8 anti-artifact protections were embedded from epoch 1, and Phase 3 added a **6th forensic trap**: **trimmed reduced chi-squared (`χ²ₜᵣᵢₘ`, dropping the 2 largest outlier residuals)**, eliminating **`{n_glints}` single-frame cosmic-ray/satellite/asteroid glints** (e.g., `Gaia DR3 3414633145035091072`: `χ²ᵣ = 98.6 → χ²ₜᵣᵢₘ = 1.94`) that mimicked extreme outbursts. Out of **`{n_alerts:,}` raw non-flat alerts**, **`{fp_n:,}` (`{100.0 * fp_n / n_alerts:.1f}%`)** were rejected across six verified ZTF traps—including **`{rc['BRIGHT_STAR_HALO_GLARE_30ARC']}`** bright-star halos within `30″` (**`{n_sirius}` physical Sirius-like wide binaries** sharing the WD parallax; **`{comb['n_sirius_wide_binaries']}`** across `0–200 pc`!), **`{rc['GAIA_NEIGHBOR_BLEND_2P5ARC']}`** PSF blends within `2.5″` (catching the sole raw `ECLIPSE_STRONG` candidate `4124193765612826112` at `2.10″`!), and **`{rc['HETEROSCEDASTIC_LIMIT_BIAS']}`** faint-limit heteroscedastic noise alerts.

The resulting ultra-pure catalog isolates **`{n_conf}` clean active/variable 100–200 pc white dwarfs (`{100.0 * n_conf / n_tot:.2f}%`, `100` absent from AAVSO VSX!)**: **`{ecl_n}`** deep-dippers and eclipsing CVs (recovering `IY UMa`, `NZ Boo`, `V0745 Hya`, `PT Per`, `V3101 Cyg`, `ZTF18abtzeax`, `QZ Vir`, plus uncatalogued `1656577205419191808` with `98` 5σ dip nights!), **`{eru_n}`** multi-night `χ²ₜᵣᵢₘ ≥ 3.0` eruptive/CV WDs (recovering `EF Eri`, `SW UMa`, `VY Aqr`, `FL Psc`, `V0406 Vir`, plus uncatalogued `3819282286235442688` and `3451325939703517056`), and **`{per_n}`** ultra-clean dual-band periodic WDs (measuring missing periods for `3` VSX `WD` entries plus `2` uncatalogued periodic WDs including ultra-short `P = 0.041108 d = 59.2 min`!).

---

## Resumen en Español (claro y directo)

Durante la noche descargamos y auditamos **una por una las {n_tot:,} enanas blancas entre 100 y 200 pársecs** de **Gaia DR3** visibles desde **ZTF** (`0` errores de descarga). En la Fase 3 añadimos una **6ª trampa anti-artefactos** —el `χ²` recortado (`χ²ₜᵣᵢₘ`, quitando los 2 puntos más extremos)— que eliminó de golpe **{n_glints} falsos estallidos provocados por un solo fotograma brillante** (asteroides, satélites o rayos cósmicos), y rescatamos **7 periódicas limpias de baja amplitud** (de las que **5** sobrevivieron al filtro de halos Gaia hasta `30″`).

### Tabla final de las 5 categorías (`N = {n_tot:,}`)

| Categoría final | Estrellas | % | Qué significa |
|---|---:|---:|---|
| `QUIET_OR_INSUFFICIENT_ZTF_WD` | **{q_n:,}** | {100.0 * q_n / n_tot:.2f}% | Tranquilas o con `< 40` épocas en ZTF (`{int(summary['n_insufficient_ztf']):,}` insuficientes) |
| `FALSE_POSITIVE_OID_BLEND_OR_FAINT_NOISE` | **{fp_n:,}** | {100.0 * fp_n / n_tot:.2f}% | Falsas alarmas eliminadas por las 6 trampas de ZTF y vecinos Gaia hasta `30″` |
| `CONFIRMED_ECLIPSING_OR_DEEP_DIPPER_WD` | **{ecl_n:,}** | {100.0 * ecl_n / n_tot:.2f}% | Eclipsantes/CVs y candidatas limpias con caídas profundas `5σ` en dos colores |
| `CONFIRMED_ERUPTIVE_OR_IRREGULAR_WD` | **{eru_n:,}** | {100.0 * eru_n / n_tot:.2f}% | Eruptivas multi-noche reales (`χ²ₜᵣᵢₘ ≥ 3.0`), sin destellos de 1 fotograma |
| `CONFIRMED_PERIODIC_VARIABLE_WD` | **{per_n:,}** | {100.0 * per_n / n_tot:.2f}% | Periódicas ultra-limpias confirmadas en `zg` y `zr` |

### Las 6 trampas de ZTF cazadas en las `{n_alerts:,}` alertas brutas

| Motivo | Cantidad | Explicación sencilla |
|---|---:|---|
| `HETEROSCEDASTIC_LIMIT_BIAS` | **{rc['HETEROSCEDASTIC_LIMIT_BIAS']:,}** | Sesgo cerca del límite de ZTF (`magerr` encoge al subir el brillo por ruido) |
| `SINGLE_BAND_ARTIFACT` | **{rc['SINGLE_BAND_ARTIFACT']:,}** | Solo aparece en un color o `zg` y `zr` no coinciden |
| `FAINT_NOISE_NOT_5SIG` | **{rc['FAINT_NOISE_NOT_5SIG']:,}** | Ruido gaussiano débil (`< 5σ`) |
| `LOW_SIGNIFICANCE_RESIDUAL` | **{rc['LOW_SIGNIFICANCE_RESIDUAL']:,}** | Variación pequeña residual |
| `BRIGHT_STAR_HALO_GLARE_30ARC` | **{rc['BRIGHT_STAR_HALO_GLARE_30ARC']:,}** | Halos brillantes en `6″–30″` (**`{n_sirius}` binarias anchas físicas tipo Sirio**) |
| `LOW_R2_OR_ALIAS_RESIDUAL` | **{rc['LOW_R2_OR_ALIAS_RESIDUAL']:,}** | Ajuste periódico débil o alias |
| `SINGLE_FRAME_GLINT_OR_ASTEROID` | **{rc['SINGLE_FRAME_GLINT_OR_ASTEROID']:,}** | **Nueva trampa #6:** 1 solo fotograma brillante (asteroide/satélite/rayo cósmico) inflando `χ²ᵣ` |
| `OID_ZERO_POINT_OFFSET` | **{rc['OID_ZERO_POINT_OFFSET']:,}** | Salto de calibración entre distintos `OID` de ZTF |
| `GAIA_NEIGHBOR_BLEND_2P5ARC` | **{rc['GAIA_NEIGHBOR_BLEND_2P5ARC']:,}** | Vecino mezclado a `≤ 2.5″` (incluye la única `ECLIPSE_STRONG` bruta: `4124193765612826112`!) |
| `GAIA_WING_BLEND_6ARC` | **{rc['GAIA_WING_BLEND_6ARC']:,}** | Vecino en el ala de la PSF (`2.5″–6″`) |
| `NONE` (**Confirmadas limpias**) | **{rc['NONE']:,}** | **`100` ausentes en VSX**, **`25` independientes en VSX**, **`7` auto-copias Gaia en VSX** |

![Clasificación y embudo de 6 trampas](../figures/fig1_200pc_wd_5bucket_breakdown.png)

---

## Descubrimientos limpios destacados (`N = {n_conf}`)

### 1. Todas las variables periódicas confirmadas (`N = {per_n}`)

| Gaia DR3 `source_id` | `G` | `BP-RP` | `d` (pc) | Periodo (d / h) | `LS power` | Amp pp | VSX | Tipo |
|---|---:|---:|---:|---|---:|---:|---|---|
{chr(10).join(per_rows)}

### 2. Top 12 eruptivas multi-noche (`χ²ₜᵣᵢₘ ≥ 3.0`, `N = {eru_n}` total)

| Gaia DR3 `source_id` | `G` | `BP-RP` | `d` (pc) | `χ²ᵣ` | `χ²ₜᵣᵢₘ` | Noches bright | `Δmax` | VSX |
|---|---:|---:|---:|---:|---:|---:|---:|---|
{chr(10).join(eru_rows)}

### 3. Top 12 `DEEP_DIPPER` / eclipsantes cataclísmicas (`N = {ecl_n}` total)

| Gaia DR3 `source_id` | `G` | `BP-RP` | `d` (pc) | Noches `5σ` dip | `Δmag` máx | `χ²ᵣ` | VSX |
|---|---:|---:|---:|---:|---:|---:|---|
{chr(10).join(dip_rows)}

---

## Síntesis combinada `0–200 pc` (Color #8 + Color #9)

| Métrica | Color #8 (`0–100 pc`) | Color #9 (`100–200 pc`) | Total combinado (`0–200 pc`) |
|---|---:|---:|---:|
| Enanas blancas Gaia DR3 barridas | 14,350 | {n_tot:,} | **{comb['n_total_wds']:,}** |
| Errores de descarga ZTF DR | 0 | 0 | **0** |
| Variables / dippers ultra-limpias | 56 | {n_conf} | **{comb['n_confirmed_total']}** |
| Binarias anchas tipo Sirio cazadas (`≤ 30″`) | 68 | {n_sirius} | **{comb['n_sirius_wide_binaries']}** |

---

## Figuras de verificación

- ![Diagrama CMD y distribución de periodos](../figures/fig2_wd_cmd_and_volume_comparison.png)
- ![Galería de cataclísmicas recuperadas y descubrimientos nuevos](../figures/fig3_confirmed_discoveries_showcase.png)
- ![Pruebas forenses de trampas de ZTF DR](../figures/fig4_six_artifact_traps_forensics.png)

---

## Actualización `v1.1`: Higiene de IDs de 64 bits, periodos sin alias y separación señal/campo

- **`brightest_halo_sid` exactos (19 dígitos):** reparadas las `553/553` filas de `gaia_neighbors_30arcsec_clean.csv` mediante **ESA Gaia DR3 TAP** (0 notación científica, 0 sufijos `.0`, 0 auto-emparejamientos).
- **Periodos sin alias (`refine_periodic_wd_unaliased` y `solve_narrow_eclipser_period`):** barrido Nyquist `samples_per_peak=10, method="fast"` con duelo de alias en 4 submuestras (`zg`, `zr`, mitad 1, mitad 2) para variables periódicas, y solver BLS homoscedástico / plegado `P/k` (`k=2..5`) para eclipsantes estrechas (marcando `INDETERMINATE_SPARSE_DIPS` con `best_period_d = NaN` cuando no existe periodo único de línea base cero).
- **Columnas desacopladas (`astrophysical_signal_class`, `field_quality_flag`, `period_method`):** preservan la señal fotométrica pre-vecinos junto con el flag exacto de contaminación (p. ej. `ZTF J2212+5347` = `2004624931143291648`: `CONFIRMED_ECLIPSING_WD`, `GAIA_WING_BLEND_6ARC`).
"""
    REPORT_MD.write_text(md, encoding="utf-8")
    print(f"  Saved {REPORT_MD.name}")


def main() -> None:
    """Build fig1–fig4 and write color9_final_report.md from Phase 3 outputs."""
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    REP_DIR.mkdir(parents=True, exist_ok=True)
    df_m = pd.read_csv(MASTER_CSV, dtype={"source_id": "Int64"}, low_memory=False)
    df_sample = pd.read_csv(SAMPLE_CSV, dtype={"source_id": "Int64"})
    summary = json.loads(SUMMARY_JSON.read_text(encoding="utf-8"))

    make_fig1(df_m, summary)
    make_fig2(df_m)
    make_fig3(df_m, df_sample)
    make_fig4(df_m)
    write_report(df_m, summary)


if __name__ == "__main__":
    main()
