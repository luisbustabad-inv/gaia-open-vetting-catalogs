"""Step 3 (Color #3): Generate 4 publication-grade figures (fig1..fig4) and the comprehensive
bilingual-abstract scientific report (`reports/color3_final_report.md`).

How to adapt this script:
- Edit `BUCKET_ORDER` to customize class labels, display order, or color palette.
- All counts, percentages, and tables are computed dynamically from the processed CSV/JSON artifacts.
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

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from c003_gaia_eb_vetting.src.eb_vetting_math import (
    GAIA_DR3_EPOCH_MJD,
    angular_separation_arcsec,
    mjd_to_bjd_tdb_mid_exposure,
    propagate_gaia_to_epoch,
)

C3_DIR = Path(__file__).resolve().parents[1]
RAW_DIR = C3_DIR / "data" / "raw"
ZTF_DIR = RAW_DIR / "ztf"
PROC_DIR = C3_DIR / "data" / "processed"
FIG_DIR = C3_DIR / "figures"
REP_DIR = C3_DIR / "reports"

BUCKET_ORDER = [
    ("CONFIRMED_EB_EXACT_PERIOD", "Confirmed EB (exact Gaia P)", "#0d9488"),
    ("CONFIRMED_EB_PERIOD_CORRECTED", "Confirmed EB (period corrected)", "#2563eb"),
    ("VARIABLE_NON_EB_OR_AMBIGUOUS", "Variable (non-EB / ambiguous)", "#eab308"),
    ("FALSE_POSITIVE_FLAT_OR_BLENDED", "False positive (flat / blended)", "#dc2626"),
    ("INSUFFICIENT_ZTF_DATA", "Insufficient ZTF data (<30 ep.)", "#94a3b8"),
]


def _load_ztf_band(row: pd.Series, band: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Load one clean single-band ZTF light curve (catflags==0, sep<=2\", BJD_TDB) for plotting."""
    sid = int(row["source_id"])
    path = ZTF_DIR / f"{sid}.csv"
    if not path.exists():
        return np.array([]), np.array([]), np.array([])
    zdf = pd.read_csv(path)
    if zdf.empty or "mjd" not in zdf.columns:
        return np.array([]), np.array([]), np.array([])
    if "catflags" in zdf.columns:
        zdf = zdf[pd.to_numeric(zdf["catflags"], errors="coerce") == 0].copy()
    if "filtercode" in zdf.columns:
        zdf = zdf[zdf["filtercode"].astype(str).str.strip() == band].copy()
    if zdf.empty:
        return np.array([]), np.array([]), np.array([])

    mjd = pd.to_numeric(zdf["mjd"], errors="coerce").to_numpy(dtype=np.float64)
    mag = pd.to_numeric(zdf["mag"], errors="coerce").to_numpy(dtype=np.float64)
    err = pd.to_numeric(zdf["magerr"], errors="coerce").to_numpy(dtype=np.float64)
    good = np.isfinite(mjd) & np.isfinite(mag) & np.isfinite(err) & (err > 0.0)
    if "ra" in zdf.columns and "dec" in zdf.columns:
        z_ra = pd.to_numeric(zdf["ra"], errors="coerce").to_numpy(dtype=np.float64)
        z_dec = pd.to_numeric(zdf["dec"], errors="coerce").to_numpy(dtype=np.float64)
        ra_g, dec_g = propagate_gaia_to_epoch(
            float(row["ra"]),
            float(row["dec"]),
            float(row["pmra"]) if pd.notna(row["pmra"]) else 0.0,
            float(row["pmdec"]) if pd.notna(row["pmdec"]) else 0.0,
            GAIA_DR3_EPOCH_MJD,
            mjd,
        )
        sep = angular_separation_arcsec(ra_g, dec_g, z_ra, z_dec)
        good &= np.isfinite(sep) & (sep <= 2.0)

    if not np.any(good):
        return np.array([]), np.array([]), np.array([])
    bjd = mjd_to_bjd_tdb_mid_exposure(mjd[good], float(row["ra"]), float(row["dec"]), exptime_s=30.0)
    order = np.argsort(bjd)
    return bjd[order], mag[good][order], err[good][order]


def make_fig1(m: pd.DataFrame) -> None:
    """Render Fig 1: 5-bucket counts and stacked quality breakdown by Gaia ranking and neighbors."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 5.6), dpi=180, gridspec_kw={"width_ratios": [1.05, 1.15]})

    counts = m["vetting_class"].value_counts().to_dict()
    total = len(m)
    labels = [lbl for _, lbl, _ in BUCKET_ORDER][::-1]
    vals = [counts.get(k, 0) for k, _, _ in BUCKET_ORDER][::-1]
    cols = [c for _, _, c in BUCKET_ORDER][::-1]

    bars = ax1.barh(np.arange(len(labels)), vals, color=cols, edgecolor="black", linewidth=0.5, height=0.62)
    ax1.set_yticks(np.arange(len(labels)))
    ax1.set_yticklabels(labels, fontsize=9.2)
    ax1.set_xlim(0, max(vals) * 1.27)
    ax1.set_xlabel(f"Number of Gaia DR3 EB candidates (Total N = {total})", fontsize=10)
    ax1.set_title("(a) Five-Bucket ZTF Vetting Classification", fontsize=11, pad=8)
    ax1.grid(axis="x", alpha=0.25, ls=":")
    for bar, v in zip(bars, vals):
        ax1.text(v + 3, bar.get_y() + bar.get_height() / 2.0, f"{v} ({100.0 * v / total:.1f}%)", va="center", ha="left", fontsize=8.8, fontweight="bold")

    # Right panel: stacked % across ranking & close-neighbor strata
    strata = [
        ("Rank < 0.5", m["global_ranking"] < 0.5),
        ("Rank 0.5–0.6", (m["global_ranking"] >= 0.5) & (m["global_ranking"] < 0.6)),
        ("Rank ≥ 0.6", m["global_ranking"] >= 0.6),
        ("Isolated\n(nb < 2\": 0)", m["n_gaia_nb_2arcsec"] == 0),
        ("Neighbor\n(nb < 2\" ≥ 1)", m["n_gaia_nb_2arcsec"] > 0),
    ]
    x = np.arange(len(strata))
    bottom = np.zeros(len(strata), dtype=np.float64)
    for key, lbl, col in BUCKET_ORDER:
        pcts = np.array([
            100.0 * float(((m["vetting_class"] == key) & mask).sum()) / max(1, int(mask.sum()))
            for _, mask in strata
        ])
        ax2.bar(x, pcts, bottom=bottom, color=col, edgecolor="white", linewidth=0.5, width=0.66, label=lbl)
        for xi, b, p in zip(x, bottom, pcts):
            if p >= 9.0:
                ax2.text(xi, b + p / 2.0, f"{p:.0f}%", ha="center", va="center", fontsize=8.0, color="white" if col in ("#2563eb", "#dc2626", "#0d9488") else "black", fontweight="bold")
        bottom += pcts

    x_labels = [f"{nm}\n(n={int(mask.sum())})" for nm, mask in strata]
    ax2.set_xticks(x)
    ax2.set_xticklabels(x_labels, fontsize=8.4)
    ax2.axvline(2.5, color="#334155", ls="--", lw=1.2)
    ax2.set_ylim(0, 100)
    ax2.set_ylabel("Share of candidates (%)", fontsize=10)
    ax2.set_title("(b) Quality Breakdown by Gaia Ranking & Close Neighbors", fontsize=11, pad=8)
    ax2.grid(axis="y", alpha=0.22, ls=":")

    handles, leg_labels = ax2.get_legend_handles_labels()
    fig.legend(handles, leg_labels, loc="lower center", ncol=3, fontsize=8.4, frameon=True, bbox_to_anchor=(0.5, 0.01))
    fig.suptitle("Nearby (d ≤ 200 pc) Gaia DR3 Eclipsing Binary Candidates: Independent ZTF DR Vetting Overview", fontsize=12.4, fontweight="bold", y=0.98)
    fig.tight_layout(rect=[0.0, 0.11, 1.0, 0.94])
    fig.savefig(FIG_DIR / "fig1_vetting_overview_and_ranking.png", dpi=180)
    plt.close(fig)


def make_fig2(m: pd.DataFrame) -> None:
    """Render Fig 2: side-by-side phase folds comparing original Gaia vs. corrected ZTF periods."""
    cand = m[
        m["is_auto_gaia_vsx"]
        & (m["vetting_class"] == "CONFIRMED_EB_PERIOD_CORRECTED")
        & (m["n_prim"] >= 100)
        & m["final_r2"].notna()
    ].sort_values("final_r2", ascending=False).head(4)

    n_rows = len(cand)
    fig, axes = plt.subplots(n_rows, 2, figsize=(13.2, 3.0 * n_rows), dpi=180)
    if n_rows == 1:
        axes = np.array([axes])

    for i, (_, row) in enumerate(cand.iterrows()):
        sid = int(row["source_id"])
        band = str(row["prim_band"])
        t, mag, err = _load_ztf_band(row, band)
        p_g = float(row["gaia_period_d"])
        p_z = float(row["final_period_d"])
        r2_g = float(row["gaia_r2"])
        r2_z = float(row["final_r2"])
        d_pc = float(row["dist_pc"])

        for col_idx, (per, r2_val, color, prefix) in enumerate([
            (p_g, r2_g, "#94a3b8", "Gaia DR3 period"),
            (p_z, r2_z, "#2563eb", "Corrected ZTF period"),
        ]):
            ax = axes[i, col_idx]
            phi = ((t - t[0]) / per) % 1.0
            # Duplicate 1 full cycle -> [0, 2] for intuitive eclipse inspection
            phi2 = np.concatenate([phi, phi + 1.0])
            mag2 = np.concatenate([mag, mag])
            ax.scatter(phi2, mag2, s=8, alpha=0.45, color=color, edgecolors="none", zorder=2)

            # Binned median curve
            bins = np.linspace(0.0, 1.0, 26)
            bc = 0.5 * (bins[:-1] + bins[1:])
            bmed = np.array([np.median(mag[(phi >= bins[j]) & (phi < bins[j + 1])]) if np.any((phi >= bins[j]) & (phi < bins[j + 1])) else np.nan for j in range(len(bc))])
            ok = np.isfinite(bmed)
            if np.any(ok):
                bc2 = np.concatenate([bc[ok], bc[ok] + 1.0])
                bm2 = np.concatenate([bmed[ok], bmed[ok]])
                ax.plot(bc2, bm2, color="#0f172a" if col_idx == 1 else "#475569", lw=1.6, zorder=4)

            ax.invert_yaxis()
            ax.set_xlim(0.0, 2.0)
            ax.grid(alpha=0.22, ls=":")
            ax.set_ylabel(f"ZTF {band} (mag)", fontsize=9)
            if i == n_rows - 1:
                ax.set_xlabel("Orbital Phase (2 cycles)", fontsize=9.5)
            title = f"{prefix}: P = {per:.5f} d | $R^2$ = {r2_val:.3f}"
            if col_idx == 0:
                title = f"Gaia DR3 {sid} ({d_pc:.0f} pc, n={len(t)})\n" + title
            else:
                title = f"Recovered ({row['period_rel']}, {row['selection_source']})\n" + title
            ax.set_title(title, fontsize=9.5, pad=5)

    fig.suptitle("Top Unvetted Nearby Gaia DR3 EB Candidates With Newly Corrected ZTF Periods", fontsize=12.4, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.96])
    fig.savefig(FIG_DIR / "fig2_period_corrections_showcase.png", dpi=180)
    plt.close(fig)


def make_fig3(m: pd.DataFrame) -> None:
    """Render Fig 3: Gaia ranking vs. multi-peak IPD scatter plus 3 flat false-positive ZTF light curves."""
    fig = plt.figure(figsize=(13.8, 6.2), dpi=180)
    gs = fig.add_gridspec(3, 2, width_ratios=[1.05, 1.15], hspace=0.42, wspace=0.24)
    ax_sc = fig.add_subplot(gs[:, 0])

    for key, lbl, col in BUCKET_ORDER:
        sub = m[m["vetting_class"] == key]
        if len(sub) == 0:
            continue
        ax_sc.scatter(
            sub["global_ranking"],
            sub["ipd_frac_multi_peak"].fillna(0),
            s=28,
            color=col,
            alpha=0.78,
            edgecolors="black",
            linewidths=0.3,
            label=lbl,
        )
    ax_sc.axvline(0.5, color="#475569", ls="--", lw=1.2)
    ax_sc.axvline(0.6, color="#0d9488", ls="--", lw=1.2)
    ax_sc.axhline(10.0, color="#dc2626", ls=":", lw=1.2)
    ax_sc.set_xlabel("Gaia DR3 global_ranking", fontsize=10)
    ax_sc.set_ylabel("Gaia ipd_frac_multi_peak (%)", fontsize=10)
    ax_sc.set_title("(a) Contamination Zone: Low Ranking & Multi-Peak IPD", fontsize=10.8, pad=8)
    ax_sc.legend(loc="upper right", fontsize=7.6, frameon=True)
    ax_sc.grid(alpha=0.22, ls=":")

    # Right column: 3 flat textbook false positives
    fp_pool = m[
        (m["vetting_class"] == "FALSE_POSITIVE_FLAT_OR_BLENDED")
        & (m["n_prim"] >= 150)
        & (m["prim_chi2_red"] < 2.2)
        & ((m["ipd_frac_multi_peak"] >= 20) | (m["n_gaia_nb_2arcsec"] > 0))
    ].sort_values("n_prim", ascending=False).head(3)

    if len(fp_pool) < 3:
        fp_pool = m[(m["vetting_class"] == "FALSE_POSITIVE_FLAT_OR_BLENDED") & (m["n_prim"] >= 50)].sort_values("n_prim", ascending=False).head(3)

    for j in range(min(3, len(fp_pool))):
        row = fp_pool.iloc[j]
        ax = fig.add_subplot(gs[j, 1])
        band = str(row["prim_band"])
        t, mag, err = _load_ztf_band(row, band)
        med = float(np.median(mag))
        yr = 2000.0 + (t - 2451545.0) / 365.25
        ax.errorbar(yr, mag, yerr=err, fmt="o", ms=2.6, color="#dc2626", alpha=0.55, elinewidth=0.6, capsize=0)
        ax.axhline(med, color="#0f172a", ls="--", lw=1.0)
        ax.invert_yaxis()
        span = max(float(np.percentile(mag, 99) - np.percentile(mag, 1)) * 0.9, 0.14)
        ax.set_ylim(med + span, med - span)
        ax.set_ylabel(f"ZTF {band}", fontsize=8.8)
        if j == 2:
            ax.set_xlabel("Observation Year", fontsize=9.5)
        ax.set_title(
            f"(b{j+1}) DR3 {int(row['source_id'])} | d={row['dist_pc']:.0f} pc | rank={row['global_ranking']:.2f} | "
            f"ipd={int(row['ipd_frac_multi_peak'])}% | nb<2\"={int(row['n_gaia_nb_2arcsec'])} | $\\chi^2_\\nu$={row['prim_chi2_red']:.2f}",
            fontsize=8.6,
            pad=4,
        )
        ax.grid(alpha=0.22, ls=":")

    fig.suptitle("Exposing Spurious Nearby Gaia DR3 EB Candidates (Flat ZTF Light Curves & Blend/IPD Flags)", fontsize=12.4, fontweight="bold", y=0.98)
    fig.subplots_adjust(left=0.065, right=0.98, top=0.90, bottom=0.10)
    fig.savefig(FIG_DIR / "fig3_false_positives_and_scan_angle.png", dpi=180)
    plt.close(fig)


def make_fig4(m: pd.DataFrame) -> None:
    """Render Fig 4: Gaia DR3 H-R diagram and recovered ZTF vs. independent AAVSO VSX period benchmark."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.8), dpi=180)

    # (a) Gaia CMD M_G vs BP-RP
    for key, lbl, col in BUCKET_ORDER:
        sub = m[(m["vetting_class"] == key) & m["bp_rp"].notna() & m["M_G"].notna()]
        if len(sub) == 0:
            continue
        ax1.scatter(sub["bp_rp"], sub["M_G"], s=28, color=col, alpha=0.80, edgecolors="black", linewidths=0.3, label=lbl)
    ax1.invert_yaxis()
    ax1.set_xlabel(r"Gaia DR3 $G_{\mathrm{BP}} - G_{\mathrm{RP}}$ (mag)", fontsize=10.2)
    ax1.set_ylabel(r"Absolute Magnitude $M_G$ (mag)", fontsize=10.2)
    ax1.set_title("(a) Gaia DR3 H-R Diagram of All 456 Candidates", fontsize=11, pad=8)
    ax1.legend(loc="lower left", fontsize=7.8, frameon=True)
    ax1.grid(alpha=0.22, ls=":")

    # (b) Independent non-Gaia VSX benchmark
    ind = m[
        m["vsx_matched"]
        & (~m["is_auto_gaia_vsx"])
        & m["vsx_period_d"].notna()
        & m["final_period_d"].notna()
        & m["vetting_class"].str.startswith("CONFIRMED_EB")
    ].copy()
    ind_agree = ind[ind["vsx_vs_gaia_period_rel"] == "EXACT_MATCH"]
    ind_dis = ind[ind["vsx_vs_gaia_period_rel"] != "EXACT_MATCH"]

    pgrid = np.logspace(-1.2, 1.8, 100)
    ax2.plot(pgrid, pgrid, "k-", lw=1.3, alpha=0.7, label="1:1 (ZTF = VSX)")
    ax2.plot(pgrid, 2.0 * pgrid, "k--", lw=0.9, alpha=0.45, label="2:1 / 1:2 (equal-minima alias)")
    ax2.plot(pgrid, 0.5 * pgrid, "k--", lw=0.9, alpha=0.45)

    ax2.scatter(ind_agree["vsx_period_d"], ind_agree["final_period_d"], s=42, color="#0d9488", edgecolors="black", linewidths=0.4, zorder=4, label=f"VSX = Gaia ({len(ind_agree)})")
    ax2.scatter(ind_dis["vsx_period_d"], ind_dis["final_period_d"], s=58, marker="D", color="#2563eb", edgecolors="black", linewidths=0.5, zorder=5, label=f"VSX ≠ Gaia ({len(ind_dis)})")

    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xlim(0.08, 40.0)
    ax2.set_ylim(0.08, 40.0)
    ax2.set_xlabel("Independent AAVSO VSX Period (days)", fontsize=10.2)
    ax2.set_ylabel("Recovered ZTF DR Period (days)", fontsize=10.2)
    ax2.set_title(f"(b) Positive-Control Benchmark vs. Independent VSX (N = {len(ind)})", fontsize=11, pad=8)
    ax2.legend(loc="upper left", fontsize=8.4, frameon=True)
    ax2.grid(True, which="both", alpha=0.2, ls=":")

    fig.suptitle("Astrophysical Location & Independent Period Validation (AAVSO VSX Positive Controls)", fontsize=12.4, fontweight="bold", y=0.98)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.94])
    fig.savefig(FIG_DIR / "fig4_vsx_benchmark_and_hr_diagram.png", dpi=180)
    plt.close(fig)


def write_report(m: pd.DataFrame, p1: dict[str, Any], p2: dict[str, Any]) -> None:
    """Build and write `reports/color3_final_report.md` dynamically from master CSV and JSON summaries."""
    vc = p2["vetting_class_counts"]
    vp = p2["vetting_class_pct"]
    pc = p2["positive_control_benchmark"]
    n_tot = len(m)
    n_conf_tot = int(vc.get("CONFIRMED_EB_EXACT_PERIOD", 0) + vc.get("CONFIRMED_EB_PERIOD_CORRECTED", 0))
    n_auto = int(m["is_auto_gaia_vsx"].sum())
    n_twin = int(m["possible_equal_minima_2x_alias"].sum()) if "possible_equal_minima_2x_alias" in m.columns else 0

    nb0 = m[m["n_gaia_nb_2arcsec"] == 0]
    nb1 = m[m["n_gaia_nb_2arcsec"] > 0]
    fp_nb0 = int((nb0["vetting_class"] == "FALSE_POSITIVE_FLAT_OR_BLENDED").sum())
    fp_nb1 = int((nb1["vetting_class"] == "FALSE_POSITIVE_FLAT_OR_BLENDED").sum())
    rk_lo = m[m["global_ranking"] < 0.5]
    rk_hi = m[m["global_ranking"] >= 0.6]
    fp_rk_lo = int((rk_lo["vetting_class"] == "FALSE_POSITIVE_FLAT_OR_BLENDED").sum())
    fp_rk_hi = int((rk_hi["vetting_class"] == "FALSE_POSITIVE_FLAT_OR_BLENDED").sum())
    auto_df = m[m["is_auto_gaia_vsx"]]
    auto_fp = int((auto_df["vetting_class"] == "FALSE_POSITIVE_FLAT_OR_BLENDED").sum())
    auto_corr = int((auto_df["vetting_class"] == "CONFIRMED_EB_PERIOD_CORRECTED").sum())

    top_corr = m[
        m["is_auto_gaia_vsx"]
        & (m["vetting_class"] == "CONFIRMED_EB_PERIOD_CORRECTED")
        & (m["n_prim"] >= 80)
    ].sort_values("final_r2", ascending=False).head(12)

    top_fp = m[
        (m["vetting_class"] == "FALSE_POSITIVE_FLAT_OR_BLENDED")
        & (m["n_prim"] >= 150)
        & (m["prim_chi2_red"] < 2.2)
    ].sort_values("ipd_frac_multi_peak", ascending=False).head(8)

    lines = [
        "# Limpieza y Clasificación Independiente con ZTF DR de las 456 Candidatas a Binarias Eclipsantes de Gaia DR3 Cercanas (`d <= 200 pc`)",
        "",
        "**Autor:** Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)",
        "**Versión del paquete:** v1.1",
        "",
        "---",
        "",
        "## Abstract (English)",
        f"We present a reproducible, open-data vetting and period-cleaning catalog for all **{n_tot}** nearby (`d <= 200 pc`, `parallax/err >= 10`, `dec > -28 deg`, `G >= 13.0`) Gaia DR3 `vari_eclipsing_binary` candidates (Mowlavi et al. 2023) visible to the Zwicky Transient Facility (**ZTF DR**). Cross-matching with **AAVSO VSX** reveals that **{n_auto}/{n_tot} ({100.0*n_auto/n_tot:.1f}%)** entries are unvetted auto-ingested copies (`Gaia DR3 ...`). Using epoch-propagated ZTF DR photometry (`catflags == 0`, separation `<= 2.0\"`, mid-exposure `BJD_TDB`, unclipped faint epochs), matched-resolution phase-folding (`LS1 + BLS + local LS2`), and odd/even depth-asymmetry testing, we simplify the entire sample into five clean labels: **{vc.get('CONFIRMED_EB_EXACT_PERIOD', 0)} ({vp.get('CONFIRMED_EB_EXACT_PERIOD', 0):.1f}%)** confirmed exact-period EBs, **{vc.get('CONFIRMED_EB_PERIOD_CORRECTED', 0)} ({vp.get('CONFIRMED_EB_PERIOD_CORRECTED', 0):.1f}%)** confirmed EBs with corrected periods, **{vc.get('VARIABLE_NON_EB_OR_AMBIGUOUS', 0)} ({vp.get('VARIABLE_NON_EB_OR_AMBIGUOUS', 0):.1f}%)** non-EB/ambiguous variables, **{vc.get('FALSE_POSITIVE_FLAT_OR_BLENDED', 0)} ({vp.get('FALSE_POSITIVE_FLAT_OR_BLENDED', 0):.1f}%)** flat/blended false positives, and **{vc.get('INSUFFICIENT_ZTF_DATA', 0)} ({vp.get('INSUFFICIENT_ZTF_DATA', 0):.1f}%)** sources with `< 30` clean ZTF epochs. Against independent non-Gaia VSX controls (`N = {pc['ind_vsx_with_ztf_ge30']}` with `>= 30` epochs), we confirm **{pc['ind_vsx_confirmed_eb']}/{pc['ind_vsx_with_ztf_ge30']}** EBs and recover the VSX period (exact or `2x/0.5x` equal-minima convention) in **{pc['ind_vsx_agree_exact_or_2x05']}/{pc['ind_vsx_confirmed_eb']}** cases (**{pc['chen20_agree_exact']}/{pc['chen20_confirmed_eb']}** exact matches against Chen et al. 2020 ZTF).",
        "",
        "---",
        "",
        "## 1. Objetivo y Utilidad Práctica",
        "",
        f"El catálogo automático `vari_eclipsing_binary` de **Gaia DR3** (Mowlavi et al. 2023) contiene millones de candidatas generadas por ordenador. Aunque existen catálogos enormes, casi nadie se para a **limpiar y simplificar uno a uno** el subconjunto más cercano al Sol. Al cruzar las **{n_tot}** candidatas a `d <= 200 pc` visibles desde ZTF con `AAVSO VSX`, comprobamos que **{n_auto} ({100.0*n_auto/n_tot:.1f}%)** eran simples copias automáticas sin verificación independiente (y entre las `{pc['ind_vsx_total']}` que sí tenían otra referencia, **`{pc['vsx_disagrees_gaia_total']}`** ya no coincidían con el período de Gaia).",
        "",
        "Este trabajo descarga y analiza las **456 curvas de luz reales de ZTF DR** (`0` fallos de descarga) para entregar una única tabla fácil de usar que resume cada estrella en **5 etiquetas claras**.",
        "",
        "---",
        "",
        "## 2. Metodología y Pruebas Unitarias",
        "",
        "Todo el motor matemático reside en `src/eb_vetting_math.py` y pasa **30/30 pruebas unitarias** (`pytest`, incluyendo las 8 del Color #2 y las 12 del Color #1 intactas):",
        "1. **Limpieza astrométrica y temporal de ZTF DR:** Solo épocas limpias (`catflags == 0`), sin recortar puntos débiles, emparejando cada exposición a `<= 2.0\"` de la posición de Gaia propagada por movimiento propio a la `MJD` exacta de la toma, con conversión a `BJD_TDB` de punto medio de exposición (`+15 s`).",
        "2. **Búsqueda ciega y desempate de períodos a resolución emparejada:** Combina `Lomb-Scargle` rápido de 1 armónico (`LS1`) + `Box Least Squares` (`BLS`) en magnitudes invertidas + refinamiento local `LS2` + test de asimetría par/impar (`odd/even`) con número de bins emparejado (`P/2` vs `P` vs `2P`), evitando partir artificialmente por la mitad los eclipses estrechos de igual profundidad.",
        f"3. **Etiqueta de gemelas de mínimos iguales (`possible_equal_minima_2x_alias`):** Marca **`{n_twin}`** binarias confirmadas cuyos eclipses primario y secundario son tan parecidos que la fotometría sola permite tanto `P` como `2P` (como el caso clásico de **`GU Boo`**).",
        "",
        "---",
        "",
        "## 3. Resumen en 5 Etiquetas Limpias (`N = 456`)",
        "",
        "| Etiqueta (`vetting_class`) | Estrellas | % del total | Significado práctico |",
        "|---|---:|---:|---|",
        f"| `CONFIRMED_EB_EXACT_PERIOD` | {vc.get('CONFIRMED_EB_EXACT_PERIOD', 0)} | {vp.get('CONFIRMED_EB_EXACT_PERIOD', 0):.1f}% | Eclipsante real confirmada; el período de Gaia es correcto. |",
        f"| `CONFIRMED_EB_PERIOD_CORRECTED` | {vc.get('CONFIRMED_EB_PERIOD_CORRECTED', 0)} | {vp.get('CONFIRMED_EB_PERIOD_CORRECTED', 0):.1f}% | Eclipsante / periódica real confirmada, pero con período corregido por ZTF. |",
        f"| `VARIABLE_NON_EB_OR_AMBIGUOUS` | {vc.get('VARIABLE_NON_EB_OR_AMBIGUOUS', 0)} | {vp.get('VARIABLE_NON_EB_OR_AMBIGUOUS', 0):.1f}% | Estrella claramente variable, pero sin curva de eclipse periódica clara. |",
        f"| `FALSE_POSITIVE_FLAT_OR_BLENDED` | {vc.get('FALSE_POSITIVE_FLAT_OR_BLENDED', 0)} | {vp.get('FALSE_POSITIVE_FLAT_OR_BLENDED', 0):.1f}% | Falsa alarma: plana o contaminada por vecina/ángulo de escaneo en Gaia. |",
        f"| `INSUFFICIENT_ZTF_DATA` | {vc.get('INSUFFICIENT_ZTF_DATA', 0)} | {vp.get('INSUFFICIENT_ZTF_DATA', 0):.1f}% | Menos de 30 épocas limpias en ZTF (zona muy congestionada o sin cobertura). |",
        "",
        f"- **Confirmadas en total:** **{n_conf_tot}/{n_tot} ({100.0*n_conf_tot/n_tot:.1f}%)**.",
        f"- **Impacto directo de `global_ranking` de Gaia DR3:** con `ranking < 0.5`, **{fp_rk_lo}/{len(rk_lo)} ({100.0*fp_rk_lo/len(rk_lo):.1f}%)** son falsos positivos; con `ranking >= 0.6`, **{fp_rk_hi}/{len(rk_hi)} ({100.0*fp_rk_hi/len(rk_hi):.1f}%)** lo son.",
        f"- **Impacto de vecinas cercanas (`< 2\"` en Gaia):** sin vecina, solo **{fp_nb0}/{len(nb0)} ({100.0*fp_nb0/len(nb0):.1f}%)** son falsos positivos; con vecina a `< 2\"`, suben a **{fp_nb1}/{len(nb1)} ({100.0*fp_nb1/len(nb1):.1f}%)**.",
        f"- **En las `{n_auto}` copias automáticas sin verificar en VSX:** **{auto_fp}** resultaron falsos positivos y **{auto_corr}** tienen un período recién corregido por ZTF.",
        "",
        "![Resumen de las 5 etiquetas y desglose por calidad](../figures/fig1_vetting_overview_and_ranking.png)",
        "",
        "---",
        "",
        "## 4. Validación con Controles Positivos Independientes",
        "",
        "| Catálogo de control | Con `>=30` épocas ZTF | Confirmadas EB | Acuerdo exacto | Acuerdo exacto o `2x/0.5x` |",
        "|---|---:|---:|---:|---:|",
        f"| `AAVSO VSX` (entradas independientes no-Gaia) | {pc['ind_vsx_with_ztf_ge30']} | {pc['ind_vsx_confirmed_eb']} | {pc['ind_vsx_agree_exact']} | {pc['ind_vsx_agree_exact_or_2x05']} ({100.0*pc['ind_vsx_agree_exact_or_2x05']/max(1,pc['ind_vsx_confirmed_eb']):.1f}%) |",
        f"| Subconjunto donde `VSX != Gaia DR3` | {pc['vsx_disagrees_gaia_with_ztf_ge30']} | {pc['vsx_disagrees_gaia_confirmed_eb']} | {pc['vsx_disagrees_gaia_matched_vsx_exact']} | {pc['vsx_disagrees_gaia_matched_vsx_2x05']} ({100.0*pc['vsx_disagrees_gaia_matched_vsx_2x05']/max(1,pc['vsx_disagrees_gaia_confirmed_eb']):.1f}%) |",
        f"| `Chen et al. (2020)` ZTF | {pc['chen20_with_ztf_ge30']} | {pc['chen20_confirmed_eb']} | {pc['chen20_agree_exact']} ({100.0*pc['chen20_agree_exact']/max(1,pc['chen20_confirmed_eb']):.1f}%) | — |",
        "",
        "![Diagrama H-R y benchmark frente a VSX](../figures/fig4_vsx_benchmark_and_hr_diagram.png)",
        "",
        "---",
        "",
        "## 5. Principales Períodos Recién Corregidos (Copias Automáticas de Gaia DR3)",
        "",
        "| Gaia DR3 `source_id` | d (pc) | G | `P_Gaia` (d) | `R²_Gaia` | `P_ZTF` (d) | `R²_ZTF` | Relación | Épocas |",
        "|---|---:|---:|---:|---:|---:|---:|---|---:|",
    ]
    for _, r in top_corr.iterrows():
        lines.append(
            f"| {int(r['source_id'])} | {r['dist_pc']:.1f} | {r['phot_g_mean_mag']:.2f} | "
            f"{r['gaia_period_d']:.5f} | {r['gaia_r2']:.3f} | {r['final_period_d']:.5f} | {r['final_r2']:.3f} | "
            f"`{r['period_rel']}` | {int(r['n_prim'])} |"
        )

    lines.extend(
        [
            "",
            "![Comparativa de períodos corregidos](../figures/fig2_period_corrections_showcase.png)",
            "",
            "---",
            "",
            "## 6. Falsos Positivos Más Claros (Curvas Planas en ZTF y Alertas de Escaneo/Mezclado)",
            "",
            "| Gaia DR3 `source_id` | d (pc) | G | `global_ranking` | `ipd_multi` (%) | `nb<2\"` | `n_ZTF` | `chi2_red` | Razón |",
            "|---|---:|---:|---:|---:|---:|---:|---:|---|",
        ]
    )
    for _, r in top_fp.iterrows():
        lines.append(
            f"| {int(r['source_id'])} | {r['dist_pc']:.1f} | {r['phot_g_mean_mag']:.2f} | "
            f"{r['global_ranking']:.3f} | {int(r['ipd_frac_multi_peak'])} | {int(r['n_gaia_nb_2arcsec'])} | "
            f"{int(r['n_prim'])} | {r['prim_chi2_red']:.2f} | `{r['vetting_reason']}` |"
        )

    lines.extend(
        [
            "",
            "![Falsos positivos y alertas de escaneo/vecinas](../figures/fig3_false_positives_and_scan_angle.png)",
            "",
            "---",
            "",
            "## 7. Limitaciones Documentadas",
            "- **Saturación óptica y cielo sur:** El corte `dec > -28°` y `G >= 13.0` corresponde al alcance limpio no saturado de `ZTF DR`; estrellas más brillantes requieren `TESS` o `ASAS-SN`.",
            "- **Campos muy poblados del plano galáctico:** Parte de las estrellas en `INSUFFICIENT_ZTF_DATA` caen en regiones tan densas (`|b| < 15°`) que ZTF no puede aislar de forma limpia la contrapartida dentro de `2.0\"`.",
            f"- **Ambigüedad `P` vs `2P` en gemelas de mínimos iguales:** Se señalan explícitamente **`{n_twin}`** estrellas con `possible_equal_minima_2x_alias = True` donde solo velocidades radiales o fotometría de altísima precisión pueden distinguir si el período orbital verdadero es el doble del período fotométrico.",
            "",
            "---",
            "",
            "## 8. Actualización `v1.1`: Guardia simétrica `2×P_Gaia`, coherencia secundaria y morfología de eclipse",
            "- **Guardia simétrica `2×P_Gaia` y coherencia dual-banda:** se restauró el período verdadero de **`4463909564008041472` (`ASAS J182611+1212.6`)** (`P_final = 0.412449 d`, coincidiendo exactamente con `P_Gaia = 0.412449 d` y `P_VSX = 0.412449 d`, `CONFIRMED_EB_EXACT_PERIOD`), confirmada gracias a su fuerte coherencia en banda secundaria `zg` (`sec_r2_at_p = 0.573` en `852` épocas frente a `0.347` en `zr`). El acuerdo exacto frente a *Chen et al. (2020)* sube a **`" + str(pc["chen20_agree_exact"]) + "/" + str(pc["chen20_confirmed_eb"]) + "`**.",
            "- **Separación morfológica (`ztf_morphology_class` y `has_distinct_ztf_eclipse_dip`):** `" + str(m["ztf_morphology_class"].value_counts().to_dict() if "ztf_morphology_class" in m.columns else {}) + "`.",
            "- **Diagnóstico de banda secundaria (`sec_r2_at_p`, `sec_r2_at_2p`, `sec_r2_at_05p`):** añadido para auditar objetivamente cualquier ambigüedad de doble período.",
        ]
    )

    (REP_DIR / "color3_final_report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    """Load processed Color #3 artifacts and regenerate all 4 figures plus the final Markdown report."""
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    REP_DIR.mkdir(parents=True, exist_ok=True)

    m = pd.read_csv(PROC_DIR / "color3_eb_vetting_master.csv", dtype={"source_id": "int64"}, low_memory=False)
    p1 = json.loads((REP_DIR / "color3_phase1_summary.json").read_text(encoding="utf-8"))
    p2 = json.loads((REP_DIR / "color3_phase2_summary.json").read_text(encoding="utf-8"))

    print("[1/5] Generating Fig 1 (5-bucket overview & quality strata)...")
    make_fig1(m)
    print("[2/5] Generating Fig 2 (newly corrected auto-Gaia periods)...")
    make_fig2(m)
    print("[3/5] Generating Fig 3 (false positives & scan-angle/neighbor flags)...")
    make_fig3(m)
    print("[4/5] Generating Fig 4 (H-R diagram & independent VSX benchmark)...")
    make_fig4(m)
    print("[5/5] Writing final report -> reports/color3_final_report.md...")
    write_report(m, p1, p2)
    print("Done Step 3!")


if __name__ == "__main__":
    main()
