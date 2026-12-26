"""Step 3 (Color #10): Generate 4 publication-grade figures and the bilingual final report.

Creates inside ``c010_gaia_agn_interlopers/``:
- ``figures/fig1_agn_interlopers_5bucket_breakdown.png``
- ``figures/fig2_cmd_wise_and_astrometry.png``
- ``figures/fig3_ztf_lightcurves_showcase.png``
- ``figures/fig4_desi_blind_benchmark_and_traps.png``
- ``reports/color10_final_report.md``

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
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

C10_DIR = Path(__file__).resolve().parents[1]
REPO_ROOT = C10_DIR.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from c010_gaia_agn_interlopers.src.agn_interloper_math import (
    BUCKET_AMBIGUOUS_INSUFF,
    BUCKET_BLENDED_CROWDED,
    BUCKET_GALACTIC_EXOTIC_CV,
    BUCKET_GALACTIC_FIELD_STAR,
    BUCKET_GENUINE_AGN_NOISE,
    prepare_per_oid_ztf,
)
from c010_gaia_agn_interlopers.src.step2_ztf_sweep import _snad_json_to_df

RAW_DIR = C10_DIR / "data" / "raw"
PROC_DIR = C10_DIR / "data" / "processed"
FIG_DIR = C10_DIR / "figures"
REP_DIR = C10_DIR / "reports"
ZTF_CACHE_DIR = RAW_DIR / "ztf_cache"


def _load_ztf_curve(row: pd.Series) -> dict[str, Any]:
    """Load and per-OID align one cached SNAD ZTF DR light curve for plotting."""
    sid = int(row["source_id"])
    cpath = ZTF_CACHE_DIR / f"{sid}.json"
    if not cpath.exists():
        return {"t": np.array([]), "y_rel": np.array([]), "fc": np.array([]), "dy": np.array([])}
    payload = json.loads(cpath.read_text(encoding="utf-8"))
    df_ztf = _snad_json_to_df(payload)
    return prepare_per_oid_ztf(
        df_ztf,
        float(row["ra"]),
        float(row["dec"]),
        float(row["pmra"]) if pd.notna(row["pmra"]) else 0.0,
        float(row["pmdec"]) if pd.notna(row["pmdec"]) else 0.0,
    )


def make_fig1(master: pd.DataFrame) -> None:
    """Plot 5-bucket classification summary and Gaia <=30 arcsec blend/halo breakdown."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 5.4), dpi=300)
    fig.patch.set_facecolor("white")

    order = [
        (BUCKET_BLENDED_CROWDED, "Blended / halo <=30\"\nor high fracflux", "#9E9E9E"),
        (BUCKET_AMBIGUOUS_INSUFF, "Ambiguous 3-5 sigma /\ninsufficient proof", "#F4A261"),
        (BUCKET_GENUINE_AGN_NOISE, "Genuine AGN / QSO\n(astrometric noise)", "#2A9D8F"),
        (BUCKET_GALACTIC_FIELD_STAR, "Galactic field /\nperiodic star", "#457B9D"),
        (BUCKET_GALACTIC_EXOTIC_CV, "Galactic exotic / WD /\nCV interloper", "#D62828"),
    ]
    labels = [o[1] for o in order]
    counts = [int((master["final_bucket"] == o[0]).sum()) for o in order]
    colors = [o[2] for o in order]
    n_tot = len(master)
    y = np.arange(len(order))

    bars = ax1.barh(y, counts, color=colors, edgecolor="#222222", linewidth=0.7, height=0.62)
    ax1.set_yticks(y)
    ax1.set_yticklabels(labels, fontsize=9)
    ax1.invert_yaxis()
    ax1.set_xlim(0, max(counts) * 1.32)
    for bar, c in zip(bars, counts):
        ax1.text(
            c + max(counts) * 0.02,
            bar.get_y() + bar.get_height() / 2,
            f"{c:,} ({100.0 * c / n_tot:.1f}%)",
            va="center",
            fontsize=8.7,
            fontweight="bold",
        )
    ax1.set_xlabel("Number of sources", fontsize=10)
    ax1.set_title(f"Final 5-Bucket Audit (N = {n_tot:,} finite >=3σ vari_agn)", fontsize=10.5, fontweight="bold", pad=10)
    ax1.grid(axis="x", linestyle="--", alpha=0.35)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    halo_order = [
        ("CLEAN", "Clean (no neighbor/halo <=30\")", "#2A9D8F"),
        ("GAIA_WING_BLEND_6ARC", "Wing blend (2.5\"-6\")", "#E9C46A"),
        ("GAIA_NEIGHBOR_BLEND_2P5ARC", "Core PSF blend (<=2.5\")", "#E76F51"),
        ("BRIGHT_STAR_HALO_GLARE_30ARC", "Bright-star halo (6\"-30\")", "#264653"),
    ]
    h_counts = [int((master["halo_reason"] == h[0]).sum()) for h in halo_order]
    h_labels = [h[1] for h in halo_order]
    h_colors = [h[2] for h in halo_order]
    yh = np.arange(len(halo_order))
    bars2 = ax2.barh(yh, h_counts, color=h_colors, edgecolor="#222222", linewidth=0.7, height=0.58)
    ax2.set_yticks(yh)
    ax2.set_yticklabels(h_labels, fontsize=9)
    ax2.invert_yaxis()
    ax2.set_xlim(0, max(h_counts) * 1.32)
    for bar, c in zip(bars2, h_counts):
        ax2.text(
            c + max(h_counts) * 0.02,
            bar.get_y() + bar.get_height() / 2,
            f"{c:,} ({100.0 * c / n_tot:.1f}%)",
            va="center",
            fontsize=8.7,
            fontweight="bold",
        )
    ax2.set_xlabel("Number of sources", fontsize=10)
    n_blend = int((master["halo_reason"] != "CLEAN").sum())
    ax2.set_title(
        f"Gaia DR3 <=30\" Contamination: {n_blend:,}/{n_tot:,} ({100.0 * n_blend / n_tot:.1f}%)",
        fontsize=10.5,
        fontweight="bold",
        pad=10,
    )
    ax2.grid(axis="x", linestyle="--", alpha=0.35)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    fig.suptitle(
        "Color #10 — Multi-Survey Audit of Gaia DR3 Variable AGN Astrometric Interlopers",
        fontsize=12.5,
        fontweight="bold",
        y=0.99,
    )
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(FIG_DIR / "fig1_agn_interlopers_5bucket_breakdown.png", dpi=300)
    plt.close(fig)


def make_fig2(master: pd.DataFrame) -> None:
    """Plot Gaia CMD (showing WD/CV valley interlopers) and AllWISE W1-W2 vs astrometric SNR."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.6), dpi=300)
    fig.patch.set_facecolor("white")

    # Panel 1: CMD for finite plx_snr >= 3
    cmd = master[pd.to_numeric(master["parallax_over_error"], errors="coerce") >= 3.0].copy()
    cmd = cmd[np.isfinite(cmd["bp_rp"]) & np.isfinite(cmd["abs_mag_g"])]
    bg = cmd[~cmd["final_bucket"].isin([BUCKET_GALACTIC_EXOTIC_CV, BUCKET_GALACTIC_FIELD_STAR])]
    ax1.scatter(bg["bp_rp"], bg["abs_mag_g"], s=14, c="#BDBDBD", alpha=0.55, label="Other >=3σ plx (blended/ambig)")
    b2 = cmd[cmd["final_bucket"] == BUCKET_GALACTIC_FIELD_STAR]
    ax1.scatter(b2["bp_rp"], b2["abs_mag_g"], s=36, c="#457B9D", edgecolor="white", linewidth=0.4, label="Galactic field/periodic star", zorder=4)
    b1 = cmd[cmd["final_bucket"] == BUCKET_GALACTIC_EXOTIC_CV]
    ax1.scatter(b1["bp_rp"], b1["abs_mag_g"], s=62, c="#D62828", marker="*", edgecolor="#222222", linewidth=0.4, label="Exotic / WD / CV interloper", zorder=5)

    cx = np.linspace(-0.4, 1.8, 120)
    cy = np.maximum(3.5 + 3.2 * cx, 6.0)
    ax1.plot(cx, cy, linestyle="--", color="#264653", linewidth=1.2, label="WD/CV valley boundary")

    for sid, txt, dx, dy in [
        (2534988314843345536, "2534988...\nWD (DESI 'QSO')", -0.45, 0.70),
        (3795715384071564288, "3795715...\nDESI WD", 0.02, -1.65),
    ]:
        hit = cmd[cmd["source_id"] == sid]
        if not hit.empty:
            r = hit.iloc[0]
            ax1.annotate(
                txt,
                xy=(float(r["bp_rp"]), float(r["abs_mag_g"])),
                xytext=(float(r["bp_rp"]) + dx, float(r["abs_mag_g"]) + dy),
                fontsize=7.6,
                fontweight="bold",
                color="#8B0000",
                arrowprops=dict(arrowstyle="->", color="#8B0000", lw=0.8),
            )

    ax1.invert_yaxis()
    ax1.set_xlabel("Gaia BP - RP (mag)", fontsize=10)
    ax1.set_ylabel("Absolute Magnitude $M_G$ (mag)", fontsize=10)
    ax1.set_title("Gaia DR3 CMD (parallax/err >= 3)", fontsize=10.5, fontweight="bold")
    ax1.legend(loc="upper right", fontsize=7.4, framealpha=0.92)
    ax1.grid(True, linestyle="--", alpha=0.3)

    # Panel 2: AllWISE W1-W2 vs log10(max(plx_snr, pm_snr))
    w = master[(pd.to_numeric(master["w1snr"], errors="coerce") >= 5.0) & (pd.to_numeric(master["w2snr"], errors="coerce") >= 5.0)].copy()
    plx_s = pd.to_numeric(w["parallax_over_error"], errors="coerce").fillna(0.0).clip(lower=0.0)
    pm_s = pd.to_numeric(w["pm_snr"], errors="coerce").fillna(0.0).clip(lower=0.0)
    w["max_snr"] = np.maximum(plx_s, pm_s).clip(lower=3.0)
    w["log_snr"] = np.log10(w["max_snr"])

    for bkt, lbl, col, mk, sz in [
        (BUCKET_BLENDED_CROWDED, "Blended/halo", "#C4C4C4", "o", 12),
        (BUCKET_AMBIGUOUS_INSUFF, "Ambiguous", "#F4A261", "o", 18),
        (BUCKET_GENUINE_AGN_NOISE, "Genuine AGN/QSO", "#2A9D8F", "s", 26),
        (BUCKET_GALACTIC_FIELD_STAR, "Field/periodic star", "#457B9D", "^", 38),
        (BUCKET_GALACTIC_EXOTIC_CV, "Exotic/WD/CV", "#D62828", "*", 70),
    ]:
        sub = w[w["final_bucket"] == bkt]
        if not sub.empty:
            ax2.scatter(sub["log_snr"], sub["w1_w2"], s=sz, c=col, marker=mk, alpha=0.82, edgecolors="#222222" if sz > 20 else "none", linewidth=0.35, label=lbl)

    ax2.axhline(0.80, color="#2A9D8F", linestyle="--", linewidth=1.1, label="Stern+12 AGN (0.80)")
    ax2.axhline(0.55, color="#457B9D", linestyle=":", linewidth=1.1, label="Transitional (0.55)")

    for vname, dx, dy in [("MRK 501", 0.05, -0.14), ("MRK 421", 0.05, 0.09), ("NGC 1275", 0.06, 0.09)]:
        hit = w[w["vsx_name"] == vname]
        if not hit.empty:
            r = hit.iloc[0]
            ax2.annotate(
                vname,
                xy=(float(r["log_snr"]), float(r["w1_w2"])),
                xytext=(float(r["log_snr"]) + dx, float(r["w1_w2"]) + dy),
                fontsize=7.6,
                fontweight="bold",
                color="#1B4332",
                arrowprops=dict(arrowstyle="->", color="#1B4332", lw=0.8),
            )

    ax2.set_xlabel("log10(max(parallax SNR, proper-motion SNR))", fontsize=10)
    ax2.set_ylabel("AllWISE W1 - W2 (mag)", fontsize=10)
    ax2.set_title("Mid-IR AGN Diagnostic vs. Astrometric SNR", fontsize=10.5, fontweight="bold")
    ax2.set_ylim(-0.6, 2.2)
    ax2.legend(loc="upper right", fontsize=7.2, framealpha=0.92, ncol=2)
    ax2.grid(True, linestyle="--", alpha=0.3)

    fig.suptitle("Color #10 — Separating Galactic Stars from AGNs via CMD & Mid-IR Colors", fontsize=12.5, fontweight="bold", y=0.99)
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(FIG_DIR / "fig2_cmd_wise_and_astrometry.png", dpi=300)
    plt.close(fig)


def make_fig3(master: pd.DataFrame) -> None:
    """Plot 2x3 unclipped ZTF DR showcase of standout discoveries and caught artifacts."""
    specs = [
        (2534988314843345536, "WD vs. DESI QSO (z=1.57; QSOC=5.45)\n(plx=22.8σ, pm=135.4σ, sep=0.13\")", False),
        (3795715384071564288, "DESI-confirmed WD in vari_agn\n(BP-RP=0.03, plx=6.8σ, pm=38.0σ)", False),
        (3343402585604738432, "Uncatalogued short-P star\n(P = 0.1640 d = 3.94 h)", True),
        (141953960533257728, "Uncatalogued deep-dipper\n(24 dip pts, χ²_trim = 4.06)", False),
        (1352838630075616384, "MRK 501 (blazar, bogus PM)\n(pm=13.2σ, RUWE=2.94)", False),
        (3134666075509617152, "1-frame glint caught!\n(χ²=364.5 → χ²_trim=1.58)", False),
    ]
    fig, axes = plt.subplots(2, 3, figsize=(14.4, 7.8), dpi=300)
    fig.patch.set_facecolor("white")

    for ax, (sid, title, fold) in zip(axes.flat, specs):
        hit = master[master["source_id"] == sid]
        if hit.empty:
            ax.text(0.5, 0.5, f"Missing {sid}", ha="center", va="center")
            continue
        r = hit.iloc[0]
        prep = _load_ztf_curve(r)
        t, y, fc = prep["t"], prep["y_rel"], prep["fc"]
        if len(t) == 0:
            ax.text(0.5, 0.5, f"No ZTF epochs\n{sid}", ha="center", va="center")
            ax.set_title(title, fontsize=9, fontweight="bold")
            continue
        p_d = float(r["ls_period_d"]) if pd.notna(r["ls_period_d"]) else float("nan")
        mg = fc == "zg"
        mr = fc == "zr"
        if fold and np.isfinite(p_d) and p_d > 0:
            x = (t / p_d) % 1.0
            ax.scatter(x[mg], y[mg], s=9, c="#2A9D8F", alpha=0.65, label="zg")
            ax.scatter(x[mr], y[mr], s=9, c="#E76F51", alpha=0.65, label="zr")
            ax.set_xlabel("Orbital phase", fontsize=8.5)
        else:
            x = t - 58000.0
            ax.scatter(x[mg], y[mg], s=9, c="#2A9D8F", alpha=0.65, label="zg")
            ax.scatter(x[mr], y[mr], s=9, c="#E76F51", alpha=0.65, label="zr")
            ax.set_xlabel("MJD - 58000", fontsize=8.5)
        ax.invert_yaxis()
        ax.set_ylabel("Δmag (per-OID)", fontsize=8.5)
        ax.set_title(f"{title}\nGaia DR3 {sid}", fontsize=8.7, fontweight="bold", pad=6)
        ax.legend(loc="best", fontsize=7.0, framealpha=0.85, markerscale=1.3)
        ax.grid(True, linestyle="--", alpha=0.3)

    fig.suptitle("Color #10 — Unclipped ZTF DR Light Curves: Real Interlopers, Blazars & Caught Glint", fontsize=12.5, fontweight="bold", y=0.99)
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(FIG_DIR / "fig3_ztf_lightcurves_showcase.png", dpi=300)
    plt.close(fig)


def make_fig4(master: pd.DataFrame, p1_sum: dict[str, Any], p2_sum: dict[str, Any]) -> None:
    """Plot blind DESI DR1 spectroscopic confusion matrix and quantified Color #10 traps."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.4, 5.2), dpi=300)
    fig.patch.set_facecolor("white")

    bench = p2_sum["blind_desi_benchmark"]
    mat = np.array(
        [
            [bench["tp_star"], bench["fn_star_missed"]],
            [bench["fp_star"], bench["tn_extragal"]],
        ],
        dtype=np.float64,
    )
    im = ax1.imshow(mat, cmap="Blues", vmin=0, vmax=max(mat.max(), 1.0) * 1.15)
    ax1.set_xticks([0, 1])
    ax1.set_xticklabels(["Pred: STAR", "Pred: EXTRAGAL"], fontsize=9.5, fontweight="bold")
    ax1.set_yticks([0, 1])
    ax1.set_yticklabels(["DESI: STAR", "DESI: QSO/GAL"], fontsize=9.5, fontweight="bold")
    notes = [
        [f"{bench['tp_star']}\n(TP STAR)", f"{bench['fn_star_missed']}\n(missed K star)"],
        [f"{bench['fp_star']}*\n(*WD 2534988)", f"{bench['tn_extragal']}\n(TN AGN/GAL)"],
    ]
    for i in range(2):
        for j in range(2):
            val = mat[i, j]
            tcol = "white" if val > mat.max() * 0.55 else "#111111"
            ax1.text(j, i, notes[i][j], ha="center", va="center", fontsize=10, fontweight="bold", color=tcol)
    ax1.set_title(
        f"Blind vs. DESI DR1 ({bench['n_decided_binary']}/{bench['n_desi_eval']} decided; {bench.get('n_abstained_blended', 0)} blend, {bench.get('n_abstained_ambiguous', 0)} ambig)\n"
        f"Acc={100*bench['accuracy_decided']:.1f}% | Star Prec={100*bench['star_precision_decided']:.1f}% | Rec={100*bench['star_recall_decided']:.1f}% ({100*bench.get('star_recall_incl_abstentions', 0):.1f}% incl. abst.)",
        fontsize=9.0,
        fontweight="bold",
        pad=10,
    )
    plt.colorbar(im, ax=ax1, fraction=0.046, pad=0.04)

    n_blend = int((master["halo_reason"] != "CLEAN").sum())
    n_nan = int(p1_sum["n_postgres_nan_dropped"])
    n_oid = int((master["ztf_class"] == "OID_OFFSET_ARTIFACT").sum())
    n_glint = int((master["ztf_class"] == "SINGLE_FRAME_GLINT").sum())
    n_hi_ruwe_agn = int(((master["final_bucket"] == BUCKET_GENUINE_AGN_NOISE) & (pd.to_numeric(master["ruwe"], errors="coerce") >= 1.4)).sum())
    n_wd_qso = int((master["decision_reason"] == "ASTRO_WD_OVERRIDES_DESI_REDROCK_QSO").sum())

    traps = [
        ("Gaia blend / halo <=30\"", n_blend, "#E76F51"),
        ("PostgreSQL NaN >= 3σ rows", n_nan, "#9B2226"),
        ("ZTF multi-OID jump artifact", n_oid, "#E9C46A"),
        ("ZTF 1-frame glint (χ²_trim)", n_glint, "#F4A261"),
        ("Clean AGN w/ high-RUWE PM", n_hi_ruwe_agn, "#2A9D8F"),
        ("DESI 'QSO' = 141 pc WD", n_wd_qso, "#457B9D"),
    ]
    yt = np.arange(len(traps))
    t_vals = [t[1] for t in traps]
    bars = ax2.barh(yt, t_vals, color=[t[2] for t in traps], edgecolor="#222222", linewidth=0.7, height=0.6)
    ax2.set_yticks(yt)
    ax2.set_yticklabels([t[0] for t in traps], fontsize=8.8)
    ax2.invert_yaxis()
    ax2.set_xlim(0, max(t_vals) * 1.25)
    for bar, v in zip(bars, t_vals):
        ax2.text(v + max(t_vals) * 0.02, bar.get_y() + bar.get_height() / 2, f"{v:,}", va="center", fontsize=8.8, fontweight="bold")
    ax2.set_xlabel("Sources affected", fontsize=10)
    ax2.set_title("Systematic Traps Quantified in Color #10", fontsize=10.5, fontweight="bold", pad=10)
    ax2.grid(axis="x", linestyle="--", alpha=0.35)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    fig.suptitle("Color #10 — Blind DESI DR1 Validation & Forensic Trap Summary", fontsize=12.5, fontweight="bold", y=0.99)
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(FIG_DIR / "fig4_desi_blind_benchmark_and_traps.png", dpi=300)
    plt.close(fig)


def write_report(master: pd.DataFrame, p1_sum: dict[str, Any], p2_sum: dict[str, Any]) -> None:
    """Write the bilingual scientific report ``reports/color10_final_report.md``."""
    bc = p2_sum["final_bucket_counts"]
    bench = p2_sum["blind_desi_benchmark"]
    n_tot = len(master)
    n_blend = int((master["halo_reason"] != "CLEAN").sum())

    b1 = master[master["final_bucket"] == BUCKET_GALACTIC_EXOTIC_CV].sort_values("pm_snr", ascending=False)
    b1_lines = [
        "| Gaia DR3 `source_id` | `G` | `BP-RP` | `plx/err` | `pm/err` | `M_G` | `ztf_class` | VSX / DESI | Reason |",
        "|---|---:|---:|---:|---:|---:|---|---|---|",
    ]
    for _, r in b1.iterrows():
        plx_s = f"{r['parallax_over_error']:.2f}" if pd.notna(r["parallax_over_error"]) else "—"
        pm_s = f"{r['pm_snr']:.2f}" if pd.notna(r["pm_snr"]) else "—"
        mg_s = f"{r['abs_mag_g']:.2f}" if pd.notna(r["abs_mag_g"]) else "—"
        vsx = str(r["vsx_name"]) if pd.notna(r["vsx_name"]) and str(r["vsx_name"]).strip() else "—"
        desi = f"{r['desi_spectype']} {r['desi_subtype'] if pd.notna(r['desi_subtype']) else ''}".strip() if pd.notna(r.get("desi_spectype")) else "—"
        b1_lines.append(
            f"| `{int(r['source_id'])}` | {r['phot_g_mean_mag']:.2f} | {r['bp_rp']:.2f} | {plx_s} | {pm_s} | {mg_s} | `{r['ztf_class']}` | {vsx} / {desi} | `{r['decision_reason']}` |"
        )

    b2 = master[master["final_bucket"] == BUCKET_GALACTIC_FIELD_STAR].sort_values("pm_snr", ascending=False).head(10)
    b2_lines = [
        "| Gaia DR3 `source_id` | `G` | `BP-RP` | `plx/err` | `pm/err` | `N_ZTF` | `ztf_class` | VSX / DESI |",
        "|---|---:|---:|---:|---:|---:|---|---|",
    ]
    for _, r in b2.iterrows():
        plx_s = f"{r['parallax_over_error']:.2f}" if pd.notna(r["parallax_over_error"]) else "—"
        pm_s = f"{r['pm_snr']:.2f}" if pd.notna(r["pm_snr"]) else "—"
        vsx = str(r["vsx_name"]) if pd.notna(r["vsx_name"]) and str(r["vsx_name"]).strip() else "—"
        desi = f"{r['desi_spectype']} {r['desi_subtype'] if pd.notna(r['desi_subtype']) else ''}".strip() if pd.notna(r.get("desi_spectype")) else "—"
        b2_lines.append(
            f"| `{int(r['source_id'])}` | {r['phot_g_mean_mag']:.2f} | {r['bp_rp']:.2f} | {plx_s} | {pm_s} | {int(r['n_ztf_tot'])} | `{r['ztf_class']}` | {vsx} / {desi} |"
        )

    hr = master[
        (master["final_bucket"] == BUCKET_GENUINE_AGN_NOISE)
        & (pd.to_numeric(master["ruwe"], errors="coerce") >= 1.4)
        & (master["halo_reason"] == "CLEAN")
    ]
    hr_lines = [
        "| Gaia DR3 `source_id` | `G` | `pm/err` | `RUWE` | `W1-W2` | `LS` | DESI / VSX |",
        "|---|---:|---:|---:|---:|---|---|",
    ]
    for _, r in hr.iterrows():
        w12 = f"{r['w1_w2']:.3f}" if pd.notna(r["w1_w2"]) else "—"
        lst = str(r["ls_type"]) if pd.notna(r["ls_type"]) else "—"
        dv = str(r["vsx_name"]) if pd.notna(r["vsx_name"]) and str(r["vsx_name"]).strip() else (
            f"DESI {r['desi_spectype']} z={r['desi_z']:.3f}" if pd.notna(r.get("desi_spectype")) else "—"
        )
        hr_lines.append(f"| `{int(r['source_id'])}` | {r['phot_g_mean_mag']:.2f} | {r['pm_snr']:.2f} | {r['ruwe']:.2f} | {w12} | `{lst}` | {dv} |")

    report = f"""# Color #10 — Audit of 2,279 Gaia DR3 Variable AGN Candidates with Apparent Galactic Astrometry (v1.1)

**Author:** Bustabad Alonso, Luis (`ORCID: 0009-0007-7015-0353`)  
**Repository:** `gaia-open-vetting-catalogs` (`c010_gaia_agn_interlopers/`)  
**Input archives:** Gaia DR3 via NOIRLab Astro Data Lab TAP (`10.1051/0004-6361/202243940`), ZTF DR via SNAD API (`10.1088/1538-3873/aaecbe`), DESI DR1 (`desi_dr1.zpix`), AllWISE, DESI Legacy Survey DR10, Harvard CfA VizieR AAVSO VSX (`B/vsx/vsx`) and GALEX AIS (`II/335/galex_ais`).

## v1.1 Changelog (External Audit Fixes)
1. **Exact 64-bit string IDs for `desi_targetid` (67 rows) and `ls_id` (982 rows):** Repaired `float64` rounding introduced when nullable ID columns merged with `NaN` rows (e.g., `2534988314843345536` now preserves exact `desi_targetid = 39627791091638583`).
2. **2D covariance-aware proper-motion significance (`pm_chi2_2d`):** Added `Q = mu^T C^-1 mu` using Gaia DR3 `pmra_pmdec_corr` (fetched for all `2,279/2,279` rows) alongside `passes_pm_chi2_3sig` (`Q >= 11.829`, 2-DoF `p = 0.0027`).
3. **Clarified `2534988314843345536` redshift & superposition note:** Both Gaia and DESI classify it as a QSO, but `z = 1.5694` (`ZWARN = 0`) is DESI DR1's redshift while Gaia `QSOC` reports `z = 5.4493` (and Gaia `DSC` assigns `whitedwarf`). Added `post_audit_note` leaving open both a featureless `141 pc` DC WD misfit to `redrock` and a rare `0.131"` chance background-QSO alignment pending direct spectrum inspection.
4. **DESI DR1 benchmark with abstentions & Wilson 95% CIs:** Reports coverage (`{bench['n_decided_binary']}/{bench['n_desi_eval']} = {100*bench.get('binary_coverage_frac', 0):.1f}%` binary decisions; `{bench.get('n_abstained_blended', 0)}` blended, `{bench.get('n_abstained_ambiguous', 0)}` ambiguous) and Wilson 95% CIs (`{100*bench['accuracy_decided']:.1f}%` [{100*bench['accuracy_decided_wilson95'][0]:.1f}%, {100*bench['accuracy_decided_wilson95'][1]:.1f}%] binary accuracy; `{100*bench['star_recall_incl_abstentions']:.1f}%` end-to-end stellar recall counting abstentions).

---

## English Abstract

We present an independent, reproducible, unit-tested open-data audit bridging extragalactic AGN and Galactic stellar astronomy across **all 2,279 genuine finite `>= 3σ` astrometric outliers** inside Gaia DR3's official variable AGN catalog (`gaia_dr3.qso_candidates`, `vari_best_class_name = 'AGN'`, `astrometric_selection_flag IS NULL OR = 0`, `dec > -28°`, `G >= 13.0`). A raw PostgreSQL/TAP query initially returned **`2,503`** rows because **`224` 2-parameter Gaia solutions with IEEE-754 `NaN` satisfied `parallax_over_error >= 3.0 -> TRUE`** (explicitly removed and documented as a reusable database trap).

Downloading unclipped dual-band ZTF DR light curves yielded **`0` download errors** (`OK=1,852`, `EMPTY=651`, `ERROR=0`; `1,498` with `>= 30` epochs). Applying all six Color #8/#9 anti-artifact gates plus Gaia DR3 `<= 30"` neighbor/halo vetting, AllWISE `W1 - W2`, Legacy Survey DR10 morphology, GALEX UV, AAVSO VSX (splitting `"Gaia DR3 ..."` auto-copies), and **DESI DR1** spectroscopy (`66` spectra with `zwarn == 0`: `39` `QSO`, `19` `STAR`, `8` `GALAXY`) organizes all **`2,279`** sources into 5 clean buckets:

- **`{BUCKET_BLENDED_CROWDED}`:** **{bc[BUCKET_BLENDED_CROWDED]:,}** (`{100.0 * bc[BUCKET_BLENDED_CROWDED] / n_tot:.1f}%`) — dominated by **`{n_blend:,}` (`{100.0 * n_blend / n_tot:.1f}%`)** Gaia DR3 optical blends or bright-star halos within `30"`!
- **`{BUCKET_AMBIGUOUS_INSUFF}`:** **{bc[BUCKET_AMBIGUOUS_INSUFF]:,}** (`{100.0 * bc[BUCKET_AMBIGUOUS_INSUFF] / n_tot:.1f}%`) — borderline `3σ–5σ` sources without decisive multi-survey proof.
- **`{BUCKET_GENUINE_AGN_NOISE}`:** **{bc[BUCKET_GENUINE_AGN_NOISE]:,}** (`{100.0 * bc[BUCKET_GENUINE_AGN_NOISE] / n_tot:.1f}%`) — genuine extragalactic AGNs/blazars whose astrometry jitters due to jets, extended host galaxies, or noise (incl. **`MRK 501`** at `pm = 13.17σ, RUWE = 2.94`, **`MRK 421`** at `pm = 5.00σ`, and **`NGC 1275`** at `pm = 4.50σ, RUWE = 1.64`).
- **`{BUCKET_GALACTIC_FIELD_STAR}`:** **{bc[BUCKET_GALACTIC_FIELD_STAR]:,}** (`{100.0 * bc[BUCKET_GALACTIC_FIELD_STAR] / n_tot:.1f}%`) — confirmed Galactic field/periodic stars hiding in `vari_agn` (up to `plx = 122.8σ`, `pm = 364.0σ`!).
- **`{BUCKET_GALACTIC_EXOTIC_CV}`:** **{bc[BUCKET_GALACTIC_EXOTIC_CV]:,}** (`{100.0 * bc[BUCKET_GALACTIC_EXOTIC_CV] / n_tot:.1f}%`; **`{p2_sum['n_vsx_absent_exotic_galactic']}` absent from independent VSX**) — including **`Gaia DR3 2534988314843345536`** (a **`141 pc` cool white dwarf**, `plx = 22.83σ, pm = 135.40σ, RUWE = 1.005, M_G = 13.37`, `863` flat ZTF epochs; classified as `QSO` by both Gaia `qso_candidates` [`QSOC z = 5.4493`, `DSC = whitedwarf`] and DESI DR1 `redrock` [`z = 1.5694`, `ZWARN = 0`, `sep = 0.131"`, `targetid = 39627791091638583`]), **`Gaia DR3 3795715384071564288`** (DESI-confirmed white dwarf `BP-RP = 0.03, M_G = 11.44`), dwarf nova **`ASASSN-17px`** (`UGSU`, `4.42 mag` outburst), and uncatalogued short-period **`Gaia DR3 3343402585604738432`** (`P = 0.1640 d`).

In a strictly zero-leakage **blind DESI DR1 benchmark** (`N_eval = {bench['n_desi_eval']}`: `{bench.get('n_abstained_blended', 0)}` blended, `{bench.get('n_abstained_ambiguous', 0)}` ambiguous, **`N_decided = {bench['n_decided_binary']}`** [`{100*bench.get('binary_coverage_frac', 0):.1f}%` coverage]), our photometric+astrometric classifier achieved **`{100*bench['accuracy_decided']:.1f}%` binary accuracy** (Wilson 95% CI `[{100*bench['accuracy_decided_wilson95'][0]:.1f}%, {100*bench['accuracy_decided_wilson95'][1]:.1f}%]`), **`{100*bench['star_precision_decided']:.1f}%` star precision** (`5/6`, Wilson 95% CI `[{100*bench['star_precision_decided_wilson95'][0]:.1f}%, {100*bench['star_precision_decided_wilson95'][1]:.1f}%]`), **`{100*bench['star_recall_decided']:.1f}%` decided star recall** (**`{100*bench['star_recall_incl_abstentions']:.1f}%` [`5/19`] end-to-end recall including abstentions**), and **`{100*bench['extragal_precision_decided']:.1f}%` extragalactic precision**.

---

## Resumen en Español (para entenderlo sin ser astrofísico)

En el **Color #6** descubrimos que Gaia DR3 confunde estrellas azules activas (variables cataclísmicas) con cuásares. En este **Color #10** le dimos la vuelta al problema para ayudar a **dos comunidades a la vez** (astrónomos de galaxias/cuásares y astrónomos estelares): revisamos **todas las `2.279` fuentes** del catálogo oficial de AGN/cuásares variables de Gaia DR3 (`vari_agn`, cielo de ZTF `dec > -28°`, `G ≥ 13.0`) que muestran **paralaje o movimiento propio real `≥ 3σ`** (algo físicamente imposible para un cuásar lejano).

Además, durante la auditoría cazamos **dos trampas técnicas muy valiosas**:
1. **Trampa PostgreSQL `NaN >= 3.0`:** la consulta SQL inicial devolvió `2.503` filas porque **`224` estrellas con datos `NaN` pasan el filtro `>= 3.0` como verdadero en PostgreSQL**. Se limpiaron explícitamente dejando las **`2.279`** genuinas.
2. **El desacuerdo en `Gaia DR3 2534988314843345536`:** una **enana blanca fría a solo `141 pc`** (`plx = 22,8σ`, `pm = 135,4σ`, `RUWE = 1,005`, `M_G = 13,37`, `863` medidas planas en ZTF) aparece clasificada como **cuásar** tanto por **Gaia DR3** (que en `QSOC` da `z = 5,449` mientras `DSC` la clasifica como `whitedwarf`) como por la tubería automática de **DESI DR1 (`redrock`)**, que da **`z = 1,5694`** (`ZWARN = 0`, `sep = 0,131″`, `targetid = 39627791091638583`). Conviene inspeccionar directamente el espectro para distinguir entre un ajuste erróneo de una enana blanca DC sin líneas o una alineación casual de una estrella cercana delante de un cuásar de fondo.

### Hallazgos clave en cifras
- **Sin errores de descarga ZTF DR:** `OK = 1.852`, `EMPTY = 651`, **`ERROR = 0`**.
- **Más de la mitad son mezclas/halos:** **`{n_blend:,} / {n_tot:,}` (`{100.0 * n_blend / n_tot:.1f}%`)** tienen otro objeto o halo brillante en `Gaia DR3 ≤ 30″`.
- **Trampas de ZTF cazadas:** **`52`** falsas alarmas por saltos entre campos (`OID`) y **`50`** destellos de 1 solo fotograma (`SINGLE_FRAME_GLINT`, como `3134666075509617152`: `χ² = 364,5 → χ²_trim = 1,58`). *Nota honesta:* la nova enana real **`ASASSN-17px`** (`UGSU`, estallido de `4,42 mag`) cayó en `SINGLE_FRAME_GLINT` porque ZTF solo pilló 1 noche de supererupción.
- **Blazares famosos con «movimiento propio fantasma»:** `MRK 501` (`pm = 13,2σ`, `RUWE = 2,94`), `MRK 421` (`pm = 5,0σ`) y `NGC 1275` (`pm = 4,5σ`, `RUWE = 1,64`) aparecen mezclados en la misma tabla que estrellas cercanas reales como `1420755291524381056` (**`pm = 364,0σ`**) o `ZTF J195021.01+604750.9` (`BY Dra`, **`pm = 131,7σ`**).

---

## Tablas destacadas

### 1. Todas las `13` estrellas exóticas / enanas blancas / CV escondidas en `vari_agn` (`Bucket 1`)

{chr(10).join(b1_lines)}

### 2. Top `10` estrellas galácticas de campo / periódicas (`Bucket 2`, ordenadas por `pm/err`)

{chr(10).join(b2_lines)}

### 3. Los `5` AGN/blazares limpios con `RUWE ≥ 1.4` (candidatos a chorro/galaxia anfitriona/lente/AGN dual)

{chr(10).join(hr_lines)}

---

## Validación ciega contra DESI DR1 (`zwarn == 0`, sin `GALAXY` con `z ≤ 0.005`)

- **Evaluadas con espectro real:** **`{bench['n_desi_eval']}`** (`{bench['n_desi_star']}` `STAR` + `{bench['n_desi_extragal']}` `QSO/GALAXY`)
- **Abstenciones explícitas:** `{bench.get('n_abstained_blended', 0)}` mezcladas (`BLENDED`) + `{bench.get('n_abstained_ambiguous', 0)}` ambiguas (`AMBIGUOUS`)
- **Decididas de forma binaria:** **`{bench['n_decided_binary']}/{bench['n_desi_eval']}`** (`{100 * bench.get('binary_coverage_frac', 0):.1f}%` de cobertura)
  - `TP_star`: **{bench['tp_star']}** · `FP_star`: **{bench['fp_star']}** (*la única es `2534988314843345536`, WD a `141 pc` vs. QSO a `0,131″`!*)
  - `TN_extragal`: **{bench['tn_extragal']}** · `FN_star_missed`: **{bench['fn_star_missed']}** (`2259097169279930368`, estrella K con `ls_type = REX`)
  - **Exactitud binaria:** **`{100 * bench['accuracy_decided']:.1f}%`** (IC Wilson 95% `[{100 * bench['accuracy_decided_wilson95'][0]:.1f}%, {100 * bench['accuracy_decided_wilson95'][1]:.1f}%]`) · **Precisión `STAR`:** **`{100 * bench['star_precision_decided']:.1f}%`** (`[{100 * bench['star_precision_decided_wilson95'][0]:.1f}%, {100 * bench['star_precision_decided_wilson95'][1]:.1f}%]`) · **Exhaustividad `STAR` (decididas / total con abstenciones):** **`{100 * bench['star_recall_decided']:.1f}%`** / **`{100 * bench['star_recall_incl_abstentions']:.1f}%`** (`5/19`)

---

## Figuras de verificación

- ![Clasificación en 5 cajas y mezcla Gaia <=30"](../figures/fig1_agn_interlopers_5bucket_breakdown.png)
- ![Diagrama CMD y diagnóstico infrarrojo AllWISE W1-W2](../figures/fig2_cmd_wise_and_astrometry.png)
- ![Galería de curvas de luz ZTF DR sin recortar](../figures/fig3_ztf_lightcurves_showcase.png)
- ![Matriz de confusión ciega DESI DR1 y resumen de trampas](../figures/fig4_desi_blind_benchmark_and_traps.png)

---

## Reproducibilidad

- Pruebas unitarias sin conexión: `pytest c010_gaia_agn_interlopers/tests -q` (**16 pruebas**).
- Pipeline completo:
  1. `src/step1_fetch_catalogs.py` (muestra `N = 2,279` + cruces DESI DR1, AllWISE, LS DR10, Gaia `≤ 30″`, VSX, GALEX)
  2. `src/step2_ztf_sweep.py` (descarga ZTF DR en 12 hilos + 6 trampas + benchmark ciego DESI DR1; admite `--reclassify-only`)
  3. `src/step3_report_and_figures.py` (4 figuras 300 dpi + este informe)
  4. `src/step4_build_zenodo_release.py` (paquete `v1.0` verificado con SHA-256)
"""
    (REP_DIR / "color10_final_report.md").write_text(report, encoding="utf-8")


def main() -> None:
    """Build all 4 figures and the bilingual scientific report for Color #10."""
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    REP_DIR.mkdir(parents=True, exist_ok=True)

    master = pd.read_csv(
        PROC_DIR / "color10_master.csv",
        dtype={"source_id": str, "desi_targetid": str, "ls_id": str},
        keep_default_na=False,
        na_values=["", "null", "NULL", "nan", "NaN"],
        low_memory=False,
    )
    master["source_id"] = master["source_id"].astype("int64")
    p1_sum = json.loads((PROC_DIR / "phase1_summary.json").read_text(encoding="utf-8"))
    p2_sum = json.loads((REP_DIR / "color10_phase2_summary.json").read_text(encoding="utf-8"))

    make_fig1(master)
    make_fig2(master)
    make_fig3(master)
    make_fig4(master, p1_sum, p2_sum)
    write_report(master, p1_sum, p2_sum)
    print(f"Generated 4 figures and color10_final_report.md (N={len(master)}).", flush=True)


if __name__ == "__main__":
    main()
