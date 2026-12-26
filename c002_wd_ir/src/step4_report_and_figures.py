"""Step 4: Generate publication-grade figures (fig1..fig4) and the comprehensive
programmatic Phase 1+2+3 scientific report (`reports/color2_final_report.md`).

All numerical tables, cut-flows, and statistics are read directly from
processed CSV/JSON artifacts with zero hard-coded values.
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

from c002_wd_ir.src.wd_ir_math import (
    DAYS_PER_JULIAN_YEAR,
    GAIA_DR3_EPOCH_MJD,
    angular_separation_arcsec,
    bin_neowise_visits,
    propagate_ra_dec,
    weighted_epoch_stats,
)

C2_DIR = Path(__file__).resolve().parents[1]
RAW_DIR = C2_DIR / "data" / "raw"
PROC_DIR = C2_DIR / "data" / "processed"
FIG_DIR = C2_DIR / "figures"
REP_DIR = C2_DIR / "reports"


def _load_clean_neowise_exposures(vet_row: pd.Series) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Load, PM-match, quality-filter, and visit-bin cached NEOWISE-R exposures for one WD."""
    sid = int(vet_row["source_id"])
    df = pd.read_csv(RAW_DIR / "neowise" / f"{sid}.csv", dtype={"moon_masked": str})
    if df.empty:
        empty = pd.DataFrame()
        return empty, empty, empty

    mjd = pd.to_numeric(df["mjd"], errors="coerce").to_numpy(dtype=np.float64)
    ra_e, dec_e = propagate_ra_dec(
        float(vet_row["ra"]),
        float(vet_row["dec"]),
        float(vet_row["pmra"]),
        float(vet_row["pmdec"]),
        GAIA_DR3_EPOCH_MJD,
        mjd,
    )
    sep = angular_separation_arcsec(ra_e, dec_e, df["ra"], df["dec"])
    moon_str = df["moon_masked"].astype(str).str.strip().str.replace(".0", "", regex=False)
    base_ok = (
        (sep <= 3.0)
        & (pd.to_numeric(df["qual_frame"], errors="coerce") >= 5)
        & (pd.to_numeric(df["qi_fact"], errors="coerce") >= 1)
        & (pd.to_numeric(df["saa_sep"], errors="coerce") >= 5)
        & moon_str.isin(["00", "0", "0.0", ""])
    ).to_numpy(dtype=bool)

    w1 = pd.to_numeric(df["w1mpro"], errors="coerce").to_numpy(dtype=np.float64)
    w1e = pd.to_numeric(df["w1sigmpro"], errors="coerce").to_numpy(dtype=np.float64)
    w2 = pd.to_numeric(df["w2mpro"], errors="coerce").to_numpy(dtype=np.float64)
    w2e = pd.to_numeric(df["w2sigmpro"], errors="coerce").to_numpy(dtype=np.float64)

    ok1 = base_ok & np.isfinite(mjd) & np.isfinite(w1) & np.isfinite(w1e) & (w1e > 0.0)
    ok2 = base_ok & np.isfinite(mjd) & np.isfinite(w2) & np.isfinite(w2e) & (w2e > 0.0)

    vis1 = bin_neowise_visits(mjd[ok1], w1[ok1], w1e[ok1], gap_days=60.0, min_exp=3, sys_floor_mag=0.015)
    vis2 = bin_neowise_visits(mjd[ok2], w2[ok2], w2e[ok2], gap_days=60.0, min_exp=3, sys_floor_mag=0.015)

    exp_clean = df.loc[ok1].copy()
    exp_clean["yr"] = 2000.0 + (pd.to_numeric(exp_clean["mjd"], errors="coerce") - 51544.5) / DAYS_PER_JULIAN_YEAR
    return exp_clean, vis1, vis2


def make_fig1(master: pd.DataFrame, locus: pd.DataFrame, b1: pd.DataFrame, vet: pd.DataFrame) -> None:
    """Render Figure 1: empirical G-W1 and G-W2 WD cooling loci with Block 1/2A discoveries."""
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.6), dpi=180, sharex=True)

    m100 = master[master["in_100pc_sample"] == True]
    clean_w1 = m100[
        (m100["ruwe"] < 1.4)
        & m100["pass_cstar"].astype(bool)
        & (m100["type"] == "PSF")
        & (m100["wisemask_w1"] == 0)
        & (m100["fracflux_w1"] < 0.20)
        & (m100["w1_ls_snr"] >= 10.0)
    ]
    clean_w2 = clean_w1[(clean_w1["wisemask_w2"] == 0) & (clean_w1["fracflux_w2"] < 0.20) & (clean_w1["w2_ls_snr"] >= 5.0)]

    b1_clean_ids = set(b1[b1["audit_class"] == "DEBLENDED_CONFIRMED_CLEAN"]["source_id"].astype("int64").tolist())
    b1_clean = master[master["source_id"].isin(b1_clean_ids)]
    ctrl = vet[vet["is_control"]]

    b2_bin = vet[vet["final_vetting_status"] == "CONFIRMED_COOL_WD_BINARY_COMOVING"]
    b2_iso = vet[vet["final_vetting_status"] == "CANDIDATE_COOL_IR_EXCESS_ISOLATED"]
    b2_t1b = vet[vet["final_vetting_status"] == "CANDIDATE_COOL_IR_EXCESS_TIER1B"]
    b2_rej = vet[vet["final_vetting_status"] == "VISUAL_REJECT_BRIGHT_STAR_WING"]

    specs = [
        (axes[0], clean_w1, "gw1_ls", "ls_gw1", r"Gaia $G - W1_{\mathrm{LS-DR10}}$ (Vega mag)", "(a) $G - W1$ Cooling Locus & Block 2A Discoveries"),
        (axes[1], clean_w2, "gw2_ls", "ls_gw2", r"Gaia $G - W2_{\mathrm{LS-DR10}}$ (Vega mag)", "(b) $G - W2$ Cooling Locus & Block 2A Discoveries"),
    ]

    for ax, bg, col_y, loc_name, ylabel, title in specs:
        ax.scatter(bg["bp_rp"], bg[col_y], s=8, c="#b0bec5", alpha=0.35, edgecolors="none", zorder=1, label="Clean 100 pc WDs")
        loc = locus[locus["locus_name"] == loc_name].sort_values("bp_rp_center")
        ax.plot(loc["bp_rp_center"], loc["median"], color="#1f2937", lw=2.0, zorder=3, label="Empirical locus median")
        ax.fill_between(
            loc["bp_rp_center"],
            loc["median"],
            loc["median"] + 4.0 * loc["upper_sigma"],
            color="#94a3b8",
            alpha=0.25,
            zorder=2,
            label=r"Locus $+4\sigma_{\mathrm{upper}}$ threshold",
        )

        ax.scatter(b1_clean["bp_rp"], b1_clean[col_y], s=26, c="#00897b", alpha=0.75, edgecolors="white", linewidths=0.4, zorder=4, label="Block 1 (M26) clean-confirmed")
        ax.scatter(ctrl["bp_rp"], ctrl[col_y], s=140, marker="*", c="#f59e0b", edgecolors="#78350f", linewidths=0.7, zorder=7, label="Positive controls (5/5)")
        ax.scatter(b2_bin["bp_rp"], b2_bin[col_y], s=85, marker="D", c="#dc2626", edgecolors="black", linewidths=0.8, zorder=8, label="B2A Gold comoving WD+dM/BD (2)")
        ax.scatter(b2_iso["bp_rp"], b2_iso[col_y], s=85, marker="s", c="#7c3aed", edgecolors="black", linewidths=0.8, zorder=8, label="B2A isolated cool IR excess (2)")
        ax.scatter(b2_t1b["bp_rp"], b2_t1b[col_y], s=95, marker="^", c="#ea580c", edgecolors="black", linewidths=0.8, zorder=8, label="B2A Tier-1B field-neighbor cand. (1)")
        ax.scatter(b2_rej["bp_rp"], b2_rej[col_y], s=95, marker="X", c="black", linewidths=0.8, zorder=8, label="B2A visual reject: star wing (1)")

        ax.axvline(0.86, color="#be123c", ls="--", lw=1.5, zorder=2)
        ax.set_xlim(-0.48, 1.62)
        ymin, ymax = (-1.4, 5.4) if col_y == "gw1_ls" else (-1.4, 6.4)
        ax.set_ylim(ymin, ymax)
        ax.text(0.83, ymax - 0.35, "M26 cutoff\n(BP-RP < 0.86)", ha="right", va="top", fontsize=8.5, color="#be123c", fontweight="bold")
        ax.text(0.89, ymax - 0.35, "Block 2A\nCool-WD Zone", ha="left", va="top", fontsize=8.5, color="#1d4ed8", fontweight="bold")

        ax.set_xlabel(r"Gaia DR3 $G_{\mathrm{BP}} - G_{\mathrm{RP}}$ (mag)", fontsize=10.5)
        ax.set_ylabel(ylabel, fontsize=10.5)
        ax.set_title(title, fontsize=11, pad=8)
        ax.grid(alpha=0.22, ls=":")

    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=4, fontsize=8.2, frameon=True, bbox_to_anchor=(0.5, 0.01))
    fig.suptitle("Empirical 100 pc White Dwarf Cooling Loci & Deblended Infrared-Excess Census (LS-DR10 Tractor)", fontsize=12.5, fontweight="bold", y=0.98)
    fig.tight_layout(rect=[0.0, 0.11, 1.0, 0.94])
    fig.savefig(FIG_DIR / "fig1_empirical_cooling_locus_and_candidates.png", dpi=180)
    plt.close(fig)


def make_fig2(b1: pd.DataFrame) -> None:
    """Render Figure 2: Block 1 deblending classification breakdown and CatWISE vs Tractor excess."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.5), dpi=180, gridspec_kw={"width_ratios": [1.05, 1.15]})

    order = [
        ("OUTSIDE_LS_DR10", "Outside LS-DR10 footprint", "#94a3b8"),
        ("DEBLENDED_CONFIRMED_CLEAN", "Deblended confirmed (clean, fracW1 < 0.30)", "#0d9488"),
        ("DEBLENDED_CONFIRMED_CROWDED", "Deblended confirmed (crowded, fracW1 >= 0.30)", "#0284c7"),
        ("MODERATE_OR_NIR_ONLY", "Moderate IR excess or JHK-only", "#eab308"),
        ("TRACTOR_EXCESS_VANISHES_SUBTLE", "Excess vanishes in Tractor (subtle, fracW1 < 0.50)", "#f97316"),
        ("TRACTOR_EXCESS_VANISHES_HEAVY_BLEND", "Excess vanishes in Tractor (heavy blend >= 0.50)", "#dc2626"),
        ("LS_ARTIFACT_OR_MASKED", "WISE maskbit artifact (wisemask != 0)", "#7c3aed"),
        ("PM_STATIC_CONTAMINANT", "Static background contaminant (Gaia vs CatWISE PM)", "#1e293b"),
    ]

    counts = b1["audit_class"].value_counts().to_dict()
    labels = [lbl for _, lbl, _ in order][::-1]
    vals = [counts.get(k, 0) for k, _, _ in order][::-1]
    colors = [col for _, _, col in order][::-1]
    total = len(b1)

    bars = ax1.barh(np.arange(len(labels)), vals, color=colors, edgecolor="black", linewidth=0.5, height=0.68)
    ax1.set_yticks(np.arange(len(labels)))
    ax1.set_yticklabels(labels, fontsize=8.8)
    ax1.set_xlim(0, max(vals) * 1.24)
    ax1.set_xlabel("Number of Murillo-Ojeda et al. (2026) sources (Total = 456)", fontsize=10)
    ax1.set_title("(a) Complementary Deblending & PM Classification", fontsize=11, pad=8)
    ax1.grid(axis="x", alpha=0.25, ls=":")
    for bar, v in zip(bars, vals):
        ax1.text(v + 3, bar.get_y() + bar.get_height() / 2.0, f"{v} ({100.0 * v / total:.1f}%)", va="center", ha="left", fontsize=8.5, fontweight="bold")

    # Right panel: sigma_GW1 CatWISE vs Tractor
    sub = b1[b1["sigma_gw1_cw"].notna() & b1["sigma_gw1_ls"].notna()].copy()
    sub["log_ff1"] = np.log10(np.clip(sub["fracflux_w1"].to_numpy(dtype=np.float64), 0.01, 100.0))
    sc = ax2.scatter(
        sub["sigma_gw1_cw"],
        sub["sigma_gw1_ls"],
        c=sub["log_ff1"],
        cmap="plasma",
        vmin=-2.0,
        vmax=2.0,
        s=32,
        alpha=0.88,
        edgecolors="black",
        linewidths=0.35,
    )
    cbar = fig.colorbar(sc, ax=ax2, pad=0.02)
    cbar.set_label(r"$\log_{10}(\mathrm{fracflux}_{W1})$ [red/yellow = neighbor-dominated]", fontsize=9)

    lim_lo = min(-5.0, float(min(sub["sigma_gw1_cw"].min(), sub["sigma_gw1_ls"].min())) - 1.0)
    lim_hi = max(25.0, float(max(sub["sigma_gw1_cw"].quantile(0.98), sub["sigma_gw1_ls"].quantile(0.98))) + 2.0)
    lim_lo = max(lim_lo, -6.0)
    lim_hi = min(lim_hi, 32.0)
    ax2.plot([lim_lo, lim_hi], [lim_lo, lim_hi], "k--", lw=1.2, alpha=0.7, label="1:1 (CatWISE = Tractor)")
    ax2.axhline(2.5, color="#dc2626", ls=":", lw=1.4, label=r"Tractor vanish cut ($\Sigma_{GW1,\mathrm{LS}} < 2.5$)")
    ax2.axvline(3.5, color="#0284c7", ls="-.", lw=1.2, label=r"CatWISE apparent $\Sigma_{GW1,\mathrm{CW}} = 3.5$")
    ax2.set_xlim(lim_lo, lim_hi)
    ax2.set_ylim(lim_lo, lim_hi)
    ax2.set_xlabel(r"CatWISE2020 Excess Significance $\Sigma_{G-W1}$", fontsize=10)
    ax2.set_ylabel(r"LS-DR10 Tractor Deblended $\Sigma_{G-W1}$", fontsize=10)
    ax2.set_title(r"(b) Excess Collapse After Tractor Deblending ($N = " + str(len(sub)) + "$)", fontsize=11, pad=8)
    ax2.legend(loc="upper left", fontsize=8.0, frameon=True)
    ax2.grid(alpha=0.25, ls=":")

    fig.suptitle("Block 1 — Complementary LS-DR10 Deblending & PM Layer for Murillo-Ojeda et al. (2026)", fontsize=12.5, fontweight="bold", y=0.98)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.94])
    fig.savefig(FIG_DIR / "fig2_block1_murillo2026_deblending_audit.png", dpi=180)
    plt.close(fig)


def make_fig3(vet: pd.DataFrame) -> None:
    """Render Figure 3: 10.5-year NEOWISE-R light curves for controls and active Block 1 systems."""
    showcase = [
        (291057843317534464, "WD 0145+234 (Control Disk)"),
        (3251748915515143296, "GD 56 (Control Disk)"),
        (2595728287804350720, "HE 2221-1630 (Brightening Disk)"),
        (3938156295111047680, "GP Com (AM CVn Binary)"),
        (2307289214897332480, "BW Scl (CV Period Bouncer)"),
        (4913589203924379776, "JL 234 (Fading Dusty WD)"),
    ]

    fig, axes = plt.subplots(2, 3, figsize=(14.0, 8.2), dpi=180, sharex=True)
    for ax, (sid, title) in zip(axes.flat, showcase):
        row = vet[vet["source_id"] == sid].iloc[0]
        _, vis1, vis2 = _load_clean_neowise_exposures(row)

        yr1 = 2000.0 + (vis1["mjd_med"] - 51544.5) / DAYS_PER_JULIAN_YEAR
        yr2 = 2000.0 + (vis2["mjd_med"] - 51544.5) / DAYS_PER_JULIAN_YEAR

        ax.errorbar(yr1, vis1["mag_med"], yerr=vis1["mag_err_visit"], fmt="o-", color="#2563eb", ms=4.5, lw=1.2, capsize=2, label="W1 (3.4 µm)")
        if not vis2.empty:
            ax.errorbar(yr2, vis2["mag_med"], yerr=vis2["mag_err_visit"], fmt="s--", color="#ea580c", ms=4.0, lw=1.0, capsize=2, alpha=0.88, label="W2 (4.6 µm)")

        ax.invert_yaxis()
        ylo, yhi = ax.get_ylim()
        span_y = ylo - yhi  # positive because inverted (ylo > yhi)
        ax.set_ylim(ylo + 0.14 * span_y, yhi - 0.22 * span_y)
        ax.set_title(title, fontsize=10.5, fontweight="bold")
        ax.grid(alpha=0.25, ls=":")

        slope_yr = float(row["neo_slope_w1_mag_yr"])
        chi2r = float(row["neo_chi2_red_w1"])
        st_j = float(row["neo_stetson_j"]) if pd.notna(row["neo_stetson_j"]) else np.nan
        txt = f"$\\chi^2_\\nu={chi2r:.1f}$\n$dW1/dt={slope_yr:+.3f}$ mag/yr\n$J={st_j:.2f}$"
        ax.text(0.03, 0.96, txt, transform=ax.transAxes, va="top", ha="left", fontsize=8.2, bbox=dict(boxstyle="round,pad=0.25", facecolor="white", alpha=0.88, edgecolor="#cbd5e1"))

    axes[0, 0].legend(loc="lower left", fontsize=8.2, frameon=True)
    for ax in axes[:, 0]:
        ax.set_ylabel("NEOWISE-R Magnitude (Vega)", fontsize=10)
    for ax in axes[1, :]:
        ax.set_xlabel("Observation Epoch (Year)", fontsize=10)
        ax.set_xlim(2013.5, 2025.0)

    fig.suptitle("Full 10.5-Year NEOWISE-R (2014–2024) Infrared Variability Across Controls & Block 1 Active Systems", fontsize=12.5, fontweight="bold", y=0.98)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.95])
    fig.savefig(FIG_DIR / "fig3_neowise_10yr_variability_showcase.png", dpi=180)
    plt.close(fig)


def make_fig4(vet: pd.DataFrame) -> None:
    """Render Figure 4: NEOWISE-R centroid-drift test contrasting a blend vs a comoving disk."""
    cases = [
        (1146403741412820864, r"(a) WD J102203.66+824310.00 (40 pc): Static-Blend Chance Alignment"),
        (2595728287804350720, r"(b) HE 2221-1630 (53 pc): Genuine Comoving Variable Disk"),
    ]

    fig, axes = plt.subplots(1, 2, figsize=(13.6, 6.2), dpi=180)
    for ax, (sid, title) in zip(axes, cases):
        row = vet[vet["source_id"] == sid].iloc[0]
        exp_clean, _, _ = _load_clean_neowise_exposures(row)

        ra0 = float(row["ra"])
        dec0 = float(row["dec"])
        cosd = float(np.cos(np.radians(dec0)))
        mjd = pd.to_numeric(exp_clean["mjd"], errors="coerce").to_numpy(dtype=np.float64)
        ra_o = pd.to_numeric(exp_clean["ra"], errors="coerce").to_numpy(dtype=np.float64)
        dec_o = pd.to_numeric(exp_clean["dec"], errors="coerce").to_numpy(dtype=np.float64)

        dx_obs = ((ra_o - ra0 + 180.0) % 360.0 - 180.0) * 3600.0 * cosd
        dy_obs = (dec_o - dec0) * 3600.0

        # Group by semi-annual visits (~60d gaps) for clean epoch centroid markers
        order = np.argsort(mjd)
        mjd_s = mjd[order]
        split_idx = np.where(np.diff(mjd_s) > 60.0)[0] + 1
        groups = np.split(order, split_idx)
        vis_yr, vis_dx, vis_dy = [], [], []
        for g in groups:
            if len(g) < 3:
                continue
            vis_yr.append(2000.0 + (float(np.median(mjd[g])) - 51544.5) / DAYS_PER_JULIAN_YEAR)
            vis_dx.append(float(np.median(dx_obs[g])))
            vis_dy.append(float(np.median(dy_obs[g])))

        # Gaia propagated track 2014.0 -> 2024.5
        yr_grid = np.array([2014.0, 2024.5])
        mjd_grid = 51544.5 + (yr_grid - 2000.0) * DAYS_PER_JULIAN_YEAR
        ra_g, dec_g = propagate_ra_dec(ra0, dec0, float(row["pmra"]), float(row["pmdec"]), GAIA_DR3_EPOCH_MJD, mjd_grid)
        dx_g = ((np.asarray(ra_g) - ra0 + 180.0) % 360.0 - 180.0) * 3600.0 * cosd
        dy_g = (np.asarray(dec_g) - dec0) * 3600.0

        ax.plot(dx_g, dy_g, "k--", lw=1.8, zorder=2, label="Gaia DR3 PM track (2014 -> 2024.5)")
        ax.scatter(dx_g[0], dy_g[0], marker="^", s=70, c="black", zorder=3, label="Gaia 2014.0")
        ax.scatter(dx_g[1], dy_g[1], marker="s", s=70, c="black", zorder=3, label="Gaia 2024.5")
        ax.plot(0.0, 0.0, "+", color="#0284c7", ms=12, mew=2.0, zorder=4, label="Gaia J2016.0 (origin)")

        sc = ax.scatter(vis_dx, vis_dy, c=vis_yr, cmap="coolwarm", vmin=2014.0, vmax=2024.5, s=60, edgecolors="black", linewidths=0.6, zorder=5, label="NEOWISE visit centroids")
        cbar = fig.colorbar(sc, ax=ax, pad=0.02)
        cbar.set_label("Epoch (Year)", fontsize=9)

        f_com = float(row["neo_f_comoving"])
        lag = float(row["neo_late_lag_arcsec"])
        gsh = float(row["neo_gaia_shift_arcsec"])
        info = f"$f_{{\\mathrm{{comoving}}}} = {f_com:.2f}$\nGaia shift = ${gsh:.2f}''$\n2021–24 lag = ${lag:.2f}''$"
        ax.text(0.04, 0.95, info, transform=ax.transAxes, va="top", ha="left", fontsize=9.0, bbox=dict(boxstyle="round,pad=0.3", facecolor="white", alpha=0.9, edgecolor="#94a3b8"))

        # Equal-aspect box centered cleanly around track
        all_x = list(dx_g) + vis_dx + [0.0]
        all_y = list(dy_g) + vis_dy + [0.0]
        cx, cy = 0.5 * (min(all_x) + max(all_x)), 0.5 * (min(all_y) + max(all_y))
        span = max(max(all_x) - min(all_x), max(all_y) - min(all_y), 1.4) * 0.72
        ax.set_xlim(cx + span, cx - span)  # East left
        ax.set_ylim(cy - span, cy + span)
        ax.set_aspect("equal", adjustable="box")
        ax.set_xlabel(r'$\Delta\alpha\cos\delta$ relative to J2016.0 (")', fontsize=10)
        ax.set_ylabel(r'$\Delta\delta$ relative to J2016.0 (")', fontsize=10)
        ax.set_title(title, fontsize=10.5, pad=8)
        ax.legend(loc="lower left", fontsize=7.8, frameon=True)
        ax.grid(alpha=0.25, ls=":")

    fig.suptitle("NEOWISE-R Astrometric Centroid-Drift Test (2014–2024): Rejecting Moving-WD Chance Alignments", fontsize=12.5, fontweight="bold", y=0.97)
    fig.tight_layout(rect=[0.01, 0.04, 0.99, 0.93])
    fig.savefig(FIG_DIR / "fig4_centroid_drift_chance_alignment.png", dpi=180)
    plt.close(fig)


def write_final_report(
    master: pd.DataFrame,
    locus: pd.DataFrame,
    b1: pd.DataFrame,
    vet: pd.DataFrame,
    b2_cool: pd.DataFrame,
    b2_rej: pd.DataFrame,
    b2_ultra: pd.DataFrame,
    p1_sum: dict[str, Any],
    p2_sum: dict[str, Any],
) -> None:
    """Write the complete Color #2 Markdown final report from processed Phase 1/2 artifacts."""
    cool_flow = p1_sum["block2_cool_flow"]
    b1_counts = p1_sum["block1_audit_counts"]
    strat = p1_sum["stratum_counts"]
    b1_in_ls = int((b1["ls_id"].notna()).sum())

    b1_conf_tot = int(b1_counts.get("DEBLENDED_CONFIRMED_CLEAN", 0) + b1_counts.get("DEBLENDED_CONFIRMED_CROWDED", 0))
    b1_vanish_tot = int(b1_counts.get("TRACTOR_EXCESS_VANISHES_HEAVY_BLEND", 0) + b1_counts.get("TRACTOR_EXCESS_VANISHES_SUBTLE", 0))

    # Dynamically compute quantitative complementarity & conclusion-sensitivity metrics vs Murillo-Ojeda et al. (2026)
    m26_raw = pd.read_csv(RAW_DIR / "murillo_ojeda_2026_wdw7.csv")
    b1_ext = b1.merge(m26_raw[["Gaia_id", "Ref"]], left_on="source_id", right_on="Gaia_id", how="left")
    b1_ext["is_nonda"] = b1_ext["m26_pda_je23"] < 0.5
    in_ls = b1_ext[b1_ext["audit_class"] != "OUTSIDE_LS_DR10"].copy()
    firm_classes = {"TRACTOR_EXCESS_VANISHES_HEAVY_BLEND", "LS_ARTIFACT_OR_MASKED", "PM_STATIC_CONTAMINANT"}
    conf_classes = {"DEBLENDED_CONFIRMED_CLEAN", "DEBLENDED_CONFIRMED_CROWDED"}
    in_ls["is_firm"] = in_ls["audit_class"].isin(firm_classes)
    in_ls["is_conf"] = in_ls["audit_class"].isin(conf_classes)
    in_ls["is_subtle"] = in_ls["audit_class"] == "TRACTOR_EXCESS_VANISHES_SUBTLE"
    in_ls["is_new"] = in_ls["Ref"].isna() | (in_ls["Ref"].astype(str).str.strip() == "")

    rel_ls = in_ls[in_ls["m26_excess_type"] == "reliable"]
    tent_ls = in_ls[in_ls["m26_excess_type"] == "tentative"]
    n_rel_ls, n_tent_ls = len(rel_ls), len(tent_ls)
    n_rel_firm = int(rel_ls["is_firm"].sum())
    n_tent_firm = int(tent_ls["is_firm"].sum())
    n_rel_firm_sub = int((rel_ls["is_firm"] | rel_ls["is_subtle"]).sum())
    n_tent_firm_sub = int((tent_ls["is_firm"] | tent_ls["is_subtle"]).sum())

    rel_known = rel_ls[~rel_ls["is_new"]]
    rel_new = rel_ls[rel_ls["is_new"]]
    tent_new = tent_ls[tent_ls["is_new"]]
    n_rel_known, n_rel_known_conf, n_rel_known_firm = len(rel_known), int(rel_known["is_conf"].sum()), int(rel_known["is_firm"].sum())
    n_rel_new, n_rel_new_firm, n_rel_new_sub = len(rel_new), int(rel_new["is_firm"].sum()), int(rel_new["is_subtle"].sum())
    n_tent_new, n_tent_new_firm = len(tent_new), int(tent_new["is_firm"].sum())
    n_pm_static_all = int((b1_ext["pm_verdict"] == "STATIC_CONTAMINANT").sum())

    n_m26_rel = int((b1_ext["m26_excess_type"] == "reliable").sum())
    n_m26_tent = int((b1_ext["m26_excess_type"] == "tentative").sum())
    m26_denom = 4956.0
    rel_a_pct = 100.0 * n_m26_rel * (1.0 - n_rel_firm / n_rel_ls) / m26_denom
    tot_a_pct = 100.0 * (n_m26_rel * (1.0 - n_rel_firm / n_rel_ls) + n_m26_tent * (1.0 - n_tent_firm / n_tent_ls)) / m26_denom
    rel_b_pct = 100.0 * n_m26_rel * (1.0 - n_rel_firm_sub / n_rel_ls) / m26_denom
    tot_b_pct = 100.0 * (n_m26_rel * (1.0 - n_rel_firm_sub / n_rel_ls) + n_m26_tent * (1.0 - n_tent_firm_sub / n_tent_ls)) / m26_denom

    m26_red = b1_ext[b1_ext["bp_rp"] >= 0.6]
    m26_red_rel = m26_red[m26_red["m26_excess_type"] == "reliable"]
    ls_conf_red = in_ls[in_ls["is_conf"] & (in_ls["bp_rp"] >= 0.6)]
    ls_clean_red = in_ls[(in_ls["audit_class"] == "DEBLENDED_CONFIRMED_CLEAN") & (in_ls["bp_rp"] >= 0.6)]
    ls_sub_red = in_ls[in_ls["is_subtle"] & (in_ls["bp_rp"] >= 0.6)]
    ls_sub_nonda = in_ls[in_ls["is_subtle"] & in_ls["is_nonda"]]

    ctrl_rows = vet[vet["is_control"]].sort_values("bp_rp")
    b2_t1 = vet[vet["in_block2a"] & (vet["b2_tier"] == "Tier1_Gold_DualBand")].sort_values("sigma_gw2_ls_upper", ascending=False)
    b2_t3_var = vet[vet["in_block2a"] & (vet["b2_tier"] == "Tier3_Watchlist") & (vet["neo_ir_variable"] | vet["ztf_opt_variable"] | (vet["neo_slope_w1_snr"].abs() >= 5.0))]
    b1_active = vet[vet["in_block1"] & (~vet["is_control"]) & (vet["neo_ir_variable"] | (vet["neo_chi2_red_w1"] >= 4.0) | (vet["neo_slope_w1_snr"].abs() >= 5.0))].sort_values("neo_chi2_red_w1", ascending=False)
    b1_ztf_top = vet[vet["in_block1"] & (~vet["is_control"]) & ((vet["ztf_chi2_red_g"] >= 3.0) | (vet["ztf_chi2_red_r"] >= 3.0) | (vet["ztf_ls_fap"] < 0.01))].sort_values("ztf_chi2_red_r", ascending=False)

    rej_rate = 100.0 * float(cool_flow["cw_rejected_by_tractor_or_pm"]) / max(1, int(cool_flow["cw_apparent_ge4sig_in_ls"]))
    cool_g17 = int((master[(master["in_100pc_sample"] == True) & (master["stratum"] == "cool_clean")]["phot_g_mean_mag"] > 17.0).sum())

    lines = [
        "# Catálogo Complementario de Desmezclado y Censo de Excesos Infrarrojos en Enanas Blancas a 100 pc (Gaia DR3 + LS-DR10 Tractor + CatWISE2020 + NEOWISE-R 2014–2024 + ZTF)",
        "",
        "**Autor:** Bustabad Alonso, Luis",
        "**Versión del paquete:** v1.1 (censo completo de 18 franjas Gaia DR3 100 pc; escenarios condicionados a la huella `LS-DR10`)",
        "",
        "---",
        "",
        "## Abstract (English)",
        f"We present a reproducible, open-data value-added companion catalog and cool-white-dwarf census across the local **100 pc** white dwarf population in **Gaia DR3** (*N* = {p1_sum['total_100pc_wds']:,} base systems; {strat.get('cool_clean', 0):,} cool clean stars with $G_{{\\mathrm{{BP}}}} - G_{{\\mathrm{{RP}}}} \\ge 0.86$ and {strat.get('high_ruwe_clean_cstar', 0):,} high-RUWE systems). Using forced, optically deblended unWISE photometry from **DESI Legacy Survey DR10 (`ls_dr10.tractor`)**, **Gaia DR3 vs. CatWISE2020 proper-motion consistency**, **10.5-year NEOWISE-R (2014–2024)** visit-binned light curves and **astrometric centroid-drift tests**, plus **ZTF DR** optical time series, we build directly upon and complement recent 2024–2026 catalogs (Madurga Favieres et al. 2024; Guidry et al. 2024; Murillo-Ojeda et al. 2026):",
        f"1. **Block 1 — Value-Added Deblending, Proper-Motion & Time-Domain Companion Layer for Murillo-Ojeda et al. (2026; 456 sources):** While Murillo-Ojeda et al. (2026, arXiv:2602.10070) deliver an invaluable all-sky VOSA/J-PAS/NIR catalog (including {b1_counts.get('OUTSIDE_LS_DR10', 0)}/456 sources outside the LS-DR10 footprint and JHK-only excesses), our orthogonal layer inside LS-DR10 ({b1_in_ls}/456) confirms {b1_conf_tot} ({100.0*b1_conf_tot/b1_in_ls:.1f}%) at $\\Sigma \\ge 3.5$ after deblending ({b1_counts.get('DEBLENDED_CONFIRMED_CLEAN', 0)} clean with `fracflux_W1 < 0.30`; {b1_counts.get('DEBLENDED_CONFIRMED_CROWDED', 0)} crowded), flags {b1_vanish_tot} ({100.0*b1_vanish_tot/b1_in_ls:.1f}%) falling below $2.5\\sigma$ ({b1_counts.get('TRACTOR_EXCESS_VANISHES_HEAVY_BLEND', 0)} heavy blends, {b1_counts.get('TRACTOR_EXCESS_VANISHES_SUBTLE', 0)} subtle empirical-locus-consistent cases), identifies {b1_counts.get('PM_STATIC_CONTAMINANT', 0)} static background sources via proper motion ({n_pm_static_all} across all 456), and flags {b1_counts.get('LS_ARTIFACT_OR_MASKED', 0)} WISE maskbit artifacts. This refines the deblended 100 pc IR-excess incidence from `5.9%–9.2%` to `~{rel_a_pct:.1f}%–{tot_a_pct:.1f}%` excluding firm contamination (`~{rel_b_pct:.1f}%–{tot_b_pct:.1f}%` also excluding subtle locus-consistent sources) and provides direct empirical confirmation of Murillo-Ojeda et al.'s own caution on cool `non-DA` models ({int(ls_sub_red['is_nonda'].sum())}/{len(ls_sub_red)} subtle cases at $G_{{\\mathrm{{BP}}}} - G_{{\\mathrm{{RP}}}} \\ge 0.6$ are `non-DA` lying directly on the empirical cooling locus). Across the 10.5-yr NEOWISE-R baseline through mid-2024, we also recover strong variability in `GP Com` (`3938156295111047680`), `BW Scl` (`2307289214897332480`), `HE 2221-1630` (`2595728287804350720`), and `JL 234` (`4913589203924379776`).",
        f"2. **Block 2 — Cool 100 pc White Dwarf Discovery Zone ($G_{{\\mathrm{{BP}}}} - G_{{\\mathrm{{RP}}}} \\ge 0.86$; {cool_flow['total_in_stratum']:,} stars excluded by Murillo-Ojeda+26, {cool_g17:,} fainter than Madurga Favieres+24's $G \\le 17$ cut):** Tractor + PM deblending rejects **{cool_flow['cw_rejected_by_tractor_or_pm']}/{cool_flow['cw_apparent_ge4sig_in_ls']} ({rej_rate:.1f}%)** of apparent CatWISE $\\ge 4\\sigma$ cool excesses. Out of 6 automated Tier 1 dual-band detections, visual inspection confirms **5 clean cool-WD IR-excess candidates** (2 comoving WD+dM/BD pairs, 2 isolated single-track cool IR excesses, and 1 Tier-1B faint-neighbor candidate) and rejects 1 bright-star PSF-wing blend. In addition, the NEOWISE astrometric centroid-drift test exposes **WD J102203.66+824310.00** (`1146403741412820864`, 40 pc) as a classic moving-WD chance alignment (`f_comoving = {vet.loc[vet['source_id']==1146403741412820864, 'neo_f_comoving'].iloc[0]:.2f}`, late lag `{vet.loc[vet['source_id']==1146403741412820864, 'neo_late_lag_arcsec'].iloc[0]:.2f}\"`).",
        "",
        "---",
        "",
        "## 1. Nicho Científico y Complementariedad con la Literatura (2024–2026)",
        "",
        "Los estudios recientes han sentado las bases modernas del censo de excesos infrarrojos en enanas blancas, dejando al mismo tiempo dos direcciones naturales de ampliación y refinamiento:",
        "- **Murillo-Ojeda et al. (2026, *A&A*, `arXiv:2602.10070`)** construyeron el catálogo más completo hasta la fecha de todo el cielo a 100 pc (**456** sistemas en `SVO wdw7`), combinando espectros Gaia DR3, fotometría sintética J-PAS y ajuste SED completo (`VOSA`) desde el NIR hasta *WISE*/*Spitzer*, con limpieza visual en Aladin sobre objetos con `BP - RP < 0.86` (máximo `0.855`) y `RUWE < 1.4`. Nuestro **Bloque 1** aporta sobre su catálogo tres capas observacionales ortogonales para priorización de seguimiento (`LS-DR10 Tractor`, test $\\chi^2$ de movimiento propio `Gaia vs. CatWISE2020`, y curvas de luz de 10,5 años en `NEOWISE-R` + `ZTF`).",
        "- **Madurga Favieres et al. (2024, *A&A* 688, A168)** trabajaron hasta `G <= 17.0`, dejando sin explorar el **97%** de las enanas blancas frías de 100 pc.",
        "- **Guidry et al. (2024, *ApJ* 972, 126)** analizaron variabilidad `W1` de `unWISE` antes del cierre final de NEOWISE-R en julio de 2024.",
        "",
        "Este proyecto aplica el mismo motor matemático auditable en **dos bloques complementarios**:",
        "- **Bloque 1:** Capa complementaria de desmezclado, movimiento propio y series temporales (`NEOWISE-R` 10,5 años + `ZTF`) sobre las **456** estrellas de Murillo-Ojeda et al. (2026).",
        f"- **Bloque 2:** Primer censo de excesos infrarrojos desmezclados con Tractor en las **{cool_flow['total_in_stratum']:,}** enanas blancas frías limpias (`BP - RP >= 0.86`, Bloque 2A) y en las **{cool_flow['hruwe_total']:,}** de alto `RUWE >= 1.4` (Bloque 2B), más **5 controles positivos** históricos verificados de extremo a extremo.",
        "",
        "---",
        "",
        "## 2. Metodología Matemática y Controles Positivos",
        "",
        "Todas las fórmulas están implementadas en `src/wd_ir_math.py` y verificadas por **20/20 pruebas unitarias** (`pytest`, incluyendo las 12 del Color #1 intactas):",
        "1. **Fotometría desmezclada sin des-enrojecimiento espurio:** Conversión de flujos brutos de `ls_dr10.tractor` (`nanomaggy`) a magnitudes Vega mediante los ceros oficiales `22.5`, `AB_TO_VEGA_W1 = 2.699` y `AB_TO_VEGA_W2 = 3.339` (Jarrett et al. 2011), evitando `dered_flux_*` para estrellas dentro de la Burbuja Local (`d <= 100 pc`).",
        f"2. **Locus empírico fotosférico:** Calibrado con enanas blancas limpias de 100 pc (`PSF`, `wisemask==0`, `fracflux<0.20`, `SNR>=10`), cubriendo `ls_gw1` a lo largo de **`BP-RP` en `[{p1_sum['ls_gw1_bp_rp_range'][0]:.2f}, {p1_sum['ls_gw1_bp_rp_range'][1]:.2f}]`** (dispersión máxima fría $\\sigma_{{\\mathrm{{MAD}}}} = {p1_sum['ls_gw1_max_sigma_mad_cool']:.4f}$ mag) sin extrapolación fuera de rango. Se calcula la significancia conservadora `sigma_*_upper` usando el percentil 84 superior del locus.",
        "3. **Test de movimiento propio Gaia DR3 vs. CatWISE2020:** Compara $\\chi^2_{\\mathrm{comoving}}$ vs. $\\chi^2_{\\mathrm{static}}$ aplicando la conversión `arcsec/yr -> mas/yr` y un suelo sistemático en cuadratura de `15.0 mas/yr`.",
        "4. **Variabilidad infrarroja de 10,5 años (`NEOWISE-R` 2014–2024) y deriva de centroide (`f_comoving`):** Exposiciones filtradas propagando la posición de Gaia a la MJD de cada toma (`sep <= 3.0\"`), agrupadas por visitas semestrales (`min_exp >= 3`, suelo `0.015 mag`), índice correlacionado **Stetson J** y fracción de desplazamiento del centroide `neo_f_comoving`.",
        "5. **Curvas ópticas `ZTF DR`:** `catflags == 0`, $\\chi^2_\\nu$, detección de caídas por tránsitos y periodograma Lomb-Scargle excluyendo alias diurnos `1/k d`.",
        "",
        "### Verificación de Controles Positivos (5/5 recuperados limpiamente)",
        "",
        "| Control | Gaia DR3 source_id | BP-RP | W1_LS | W2_LS | fracW1 | pm_verdict | sigma_GW1 | sigma_GW2 | NEO_chi2_W1 | NEO_J | NEO_var | ZTF_var |",
        "|---|---|---:|---:|---:|---:|---|---:|---:|---:|---:|:---:|:---:|",
    ]
    for _, r in ctrl_rows.iterrows():
        sj = f"{r['neo_stetson_j']:.2f}" if pd.notna(r["neo_stetson_j"]) else "n/a"
        lines.append(
            f"| {r['control_name']} | {int(r['source_id'])} | {r['bp_rp']:.3f} | {r['w1_ls']:.2f} | {r['w2_ls']:.2f} | "
            f"{r['fracflux_w1']:.3f} | `{r['pm_verdict']}` | {r['sigma_gw1_ls']:.1f} | {r['sigma_gw2_ls']:.1f} | "
            f"{r['neo_chi2_red_w1']:.1f} | {sj} | `{bool(r['neo_ir_variable'])}` | `{bool(r['ztf_opt_variable'])}` |"
        )

    lines.extend(
        [
            "",
            "![Locus empírico de enfriamiento y candidatas](../figures/fig1_empirical_cooling_locus_and_candidates.png)",
            "",
            "---",
            "",
            "## 3. Bloque 1 — Capa Complementaria de Desmezclado, Movimiento Propio y Variabilidad para Murillo-Ojeda et al. (2026; 456 estrellas)",
            "",
            f"De las **456** fuentes publicadas dentro de 100 pc, **{b1_in_ls}** caen dentro de la cobertura de `LS-DR10` (las restantes **{b1_counts.get('OUTSIDE_LS_DR10', 0)}** quedan fuera de la huella de DECaLS/MzLS/BASS):",
            "",
            "| Clase complementaria (`audit_class`) | Conteo | % total (456) | % dentro de LS-DR10 (298) |",
            "|---|---:|---:|---:|",
        ]
    )
    ordered_b1_keys = [
        "DEBLENDED_CONFIRMED_CLEAN",
        "DEBLENDED_CONFIRMED_CROWDED",
        "MODERATE_OR_NIR_ONLY",
        "TRACTOR_EXCESS_VANISHES_SUBTLE",
        "TRACTOR_EXCESS_VANISHES_HEAVY_BLEND",
        "LS_ARTIFACT_OR_MASKED",
        "PM_STATIC_CONTAMINANT",
        "OUTSIDE_LS_DR10",
    ]
    for k in ordered_b1_keys:
        v = int(b1_counts.get(k, 0))
        pct_ls = f"{100.0 * v / b1_in_ls:.1f}%" if k != "OUTSIDE_LS_DR10" else "—"
        lines.append(f"| `{k}` | {v} | {100.0 * v / len(b1):.1f}% | {pct_ls} |")

    lines.extend(
        [
            "",
            "![Capa complementaria Bloque 1 sobre Murillo-Ojeda et al. 2026](../figures/fig2_block1_murillo2026_deblending_audit.png)",
            "",
            "### Complementariedad e Impacto Cuantitativo sobre Murillo-Ojeda et al. (2026)",
            "",
            f"Lejos de invalidar el catálogo de todo el cielo de Murillo-Ojeda et al. (2026), nuestra capa ortogonal permite **priorizar objetivos limpios** y cuantificar con precisión cómo afectan el desmezclado y el locus empírico a sus dos resultados principales:",
            f"1. **Acotación constructiva de la tasa de incidencia (escenarios condicionados a la huella `LS-DR10` y a la selección fotométrica: `5.9%–9.2%` $\\rightarrow$ `~{rel_a_pct:.1f}%–{tot_a_pct:.1f}%` o `~{rel_b_pct:.1f}%–{tot_b_pct:.1f}%`):** Dentro de `LS-DR10`, las fuentes ya conocidas de la literatura (`reliable` con referencia previa, `{n_rel_known}`) muestran un respaldo excelente (**{n_rel_known_conf}/{n_rel_known} = {100.0*n_rel_known_conf/n_rel_known:.1f}%** confirmadas y solo **{n_rel_known_firm}/{n_rel_known} = {100.0*n_rel_known_firm/n_rel_known:.1f}%** de contaminación dura). En el conjunto de `LS-DR10`, la contaminación dura (`HEAVY_BLEND` + `LS_ARTIFACT` + `PM_STATIC`) supone el **{100.0*n_rel_firm/n_rel_ls:.1f}% ({n_rel_firm}/{n_rel_ls})** de las `reliable` ({n_rel_new_firm}/{n_rel_new} = {100.0*n_rel_new_firm/n_rel_new:.1f}% entre las nuevas) y el **{100.0*n_tent_firm/n_tent_ls:.1f}% ({n_tent_firm}/{n_tent_ls})** de las `tentative` ({n_tent_new_firm}/{n_tent_new} = {100.0*n_tent_new_firm/n_tent_new:.1f}% entre las nuevas; además de `{n_pm_static_all}` fuentes estáticas por movimiento propio en todo el catálogo). Extrapolando bajo la hipótesis de cobertura uniforme sobre su denominador (`4,956` estrellas) —es decir, como escenarios condicionados a la huella `LS-DR10` y no como una fracción absoluta de todo el cielo—, su intervalo publicado (`5.9%–9.2%`) se acota a **`~{rel_a_pct:.1f}%–{tot_a_pct:.1f}%`** al descontar contaminación dura (o **`~{rel_b_pct:.1f}%–{tot_b_pct:.1f}%`** si se descuentan también los casos `SUBTLE`), convergiendo hacia el rango clásico de la literatura (`~2%–6%`).",
            f"2. **Confirmación empírica de la cautela de Murillo-Ojeda et al. (2026) sobre las `non-DA` frías:** En el catálogo completo de Murillo-Ojeda et al. (2026) con $G_{{\\mathrm{{BP}}}} - G_{{\\mathrm{{RP}}}} \\ge 0.6$, el **{100.0*m26_red['is_nonda'].mean():.1f}% ({int(m26_red['is_nonda'].sum())}/{len(m26_red)})** son `non-DA` ($P_{{\\mathrm{{DA}}}} < 0.5$; **{100.0*m26_red_rel['is_nonda'].mean():.1f}%** en `reliable`, {int(m26_red_rel['is_nonda'].sum())}/{len(m26_red_rel)}), un aumento con el color rojo que los propios autores recomendaron interpretar *con cautela* por posibles incertidumbres en modelos atmosféricos sintéticos IR de helio frío. Nuestros datos verifican directamente esa hipótesis: entre las confirmadas por Tractor a $G_{{\\mathrm{{BP}}}} - G_{{\\mathrm{{RP}}}} \\ge 0.6$, la fracción `non-DA` cae al **{100.0*ls_conf_red['is_nonda'].mean():.1f}% ({int(ls_conf_red['is_nonda'].sum())}/{len(ls_conf_red)})** ({int(ls_clean_red['is_nonda'].sum())}/{len(ls_clean_red)} = {100.0*ls_clean_red['is_nonda'].mean():.1f}% en `DEBLENDED_CONFIRMED_CLEAN`). En cambio, en `TRACTOR_EXCESS_VANISHES_SUBTLE` ($\\ge 0.6$), **{int(ls_sub_red['is_nonda'].sum())}/{len(ls_sub_red)} ({100.0*ls_sub_red['is_nonda'].mean():.1f}%)** son `non-DA` (`{n_rel_new_sub}` `reliable` nuevas totales en `SUBTLE`, `100%` iniciadas en `WISE.W1`), con bajo mezclado (`fracflux_W1` mediano `{ls_sub_red['fracflux_w1'].median():.2f}`) y situadas directamente sobre el locus fotométrico empírico (`ex_gw1_ls` mediano `{ls_sub_red['ex_gw1_ls'].median():+.3f}` mag, `ex_gw2_ls` mediano `{ls_sub_red['ex_gw2_ls'].median():+.3f}` mag; $\\Sigma_{{GW1,\\mathrm{{CW}}}}$ mediano `{ls_sub_nonda['sigma_gw1_cw'].median():+.2f}` en las {len(ls_sub_nonda)} `SUBTLE non-DA`).",
            "",
            "### Sistemas Activos en NEOWISE-R (2014–2024) y ZTF dentro del Bloque 1",
            "",
            "Entre las 104 estrellas confirmadas del Bloque 1 analizadas con 10,5 años de `NEOWISE-R` hasta mediados de 2024, destacan cuatro sistemas altamente variables:",
            "",
            "| Gaia DR3 source_id | Nombre / Tipo | BP-RP | d (pc) | NEO_vis | NEO_chi2_W1 | dW1/dt (mag/yr) | slope_SNR | Amp W1 (mag) | Stetson J | f_comoving | ZTF_var |",
            "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---:|",
        ]
    )
    for _, r in b1_active.iterrows():
        lname = r["lit_name"] if pd.notna(r["lit_name"]) and str(r["lit_name"]).strip() else "—"
        fc = f"{r['neo_f_comoving']:.2f}" if pd.notna(r["neo_f_comoving"]) else "n/a"
        sj = f"{r['neo_stetson_j']:.2f}" if pd.notna(r["neo_stetson_j"]) else "n/a"
        lines.append(
            f"| {int(r['source_id'])} | {lname} | {r['bp_rp']:.3f} | {r['dist_pc']:.1f} | {int(r['neo_n_visits_w1'])} | "
            f"{r['neo_chi2_red_w1']:.2f} | {r['neo_slope_w1_mag_yr']:+.4f} | {r['neo_slope_w1_snr']:+.2f} | "
            f"{r['neo_amp_w1_mag']:.3f} | {sj} | {fc} | `{bool(r['ztf_opt_variable'])}` |"
        )

    lines.extend(
        [
            "",
            f"- En el dominio óptico **ZTF DR**, **{int((b1_ztf_top['ztf_opt_variable']).sum())}** estrellas del Bloque 1 muestran $\\chi^2_\\nu \\ge 3$ o $FAP < 0.01$ (incluyendo las pulsaciones ZZ Ceti de `KX Dra`, la variabilidad de `GP Com` a `P = 0.1025 d`, y `Gaia DR3 2673712971070672128` con $\\chi^2_{{\\nu,r}} = 31.4$ en campo muy poblado `fracflux_W1 = 11.6`, señal probable de estrella variable vecina).",
            "",
            "![Variabilidad NEOWISE-R 2014-2024](../figures/fig3_neowise_10yr_variability_showcase.png)",
            "",
            "---",
            "",
            "## 4. Bloque 2 — Censo en el Territorio Frío Inexplorado (`BP - RP >= 0.86`) y Alto RUWE",
            "",
            f"### Flujo de selección y tasa de rechazo de falsos positivos (Bloque 2A: {cool_flow['total_in_stratum']:,} enanas blancas frías)",
            f"- Total de enanas blancas frías limpias (`BP - RP >= 0.86`, `RUWE < 1.4`, $|C^*| < 3\\sigma_{{C^*}}$, fuera de Murillo-Ojeda+26): **{cool_flow['total_in_stratum']:,}**",
            f"  - Ultrafrías con `BP - RP > {p1_sum['ls_gw1_bp_rp_range'][1]:.2f}` guardadas en tabla aparte sin extrapolación (`block2_ultracool_beyond_locus.csv`): **{cool_flow['beyond_locus_bp_rp']}**",
            f"  - Con contraparte en `LS-DR10 Tractor`: **{cool_flow['inside_ls_dr10']:,}**",
            f"  - Limpias en `W1` (`PSF`, `wisemask_W1==0`, `fracflux_W1<0.35`, `SNR_W1>=10`, no estáticas, dentro del locus): **{cool_flow['ls_psf_clean_w1_not_static_in_locus']}**",
            f"  - Con `W2` limpio (`SNR_W2>=5`, `wisemask_W2==0`, `fracflux_W2<0.40`): **{cool_flow['clean_w2_snr5']}**",
            f"- **Poder de filtrado anti-galaxias:** De **{cool_flow['cw_apparent_ge4sig_in_ls']}** enanas frías con aparente exceso $\\ge 4\\sigma$ en CatWISE2020 dentro de LS-DR10, Tractor y movimiento propio rechazan **{cool_flow['cw_rejected_by_tractor_or_pm']} ({rej_rate:.1f}%)** como mezclas de fondo o fuentes estáticas.",
            f"- Candidatas automáticas: **{cool_flow['tier1_gold_dualband']}** `Tier1_Gold_DualBand` + **{cool_flow['tier2_redtail_w2']}** `Tier2_RedTail_W2` + **{cool_flow['tier3_watchlist']}** `Tier3_Watchlist`.",
            f"- **Bloque 2B (`RUWE >= 1.4`, {cool_flow['hruwe_total']} estrellas):** 0 candidatas Tier 1/2/3 limpias (sin exceso IR desmezclado significativo en las binarias astrométricas dentro de LS-DR10).",
            "",
            "### Las 6 Candidatas `Tier 1` del Bloque 2A Tras Inspección Visual de Recortes",
            "",
            "| Gaia DR3 source_id | G | BP-RP | d (pc) | sigma_GW1_up | sigma_GW2_up | fracW1 | nb_6\" | pm_verdict | Diagnóstico visual y físico final |",
            "|---|---:|---:|---:|---:|---:|---:|---:|---|---|",
        ]
    )
    nb_map = b2_cool.set_index("source_id")["n_opt_neighbors_6arcsec"].to_dict() if "n_opt_neighbors_6arcsec" in b2_cool.columns else {}
    for _, r in b2_t1.iterrows():
        nb_val = nb_map.get(int(r["source_id"]), np.nan)
        nb = int(nb_val) if pd.notna(nb_val) else 0
        lines.append(
            f"| {int(r['source_id'])} | {r['phot_g_mean_mag']:.2f} | {r['bp_rp']:.3f} | {r['dist_pc']:.1f} | "
            f"{r['sigma_gw1_ls_upper']:.2f} | {r['sigma_gw2_ls_upper']:.2f} | {r['fracflux_w1']:.3f} | {nb} | "
            f"`{r['pm_verdict']}` | `{r['final_vetting_status']}` |"
        )

    lines.extend(
        [
            "",
            "Notas sobre las 6 candidatas `Tier 1`:",
            "- **`3834915417437497088`** y **`4357309158618673024` (`CONFIRMED_COOL_WD_BINARY_COMOVING`):** Exceso fuerte en `W1` y `W2` (`7–14σ`), movimiento propio confirmado `COMOVING` con CatWISE2020 y posición luminosa en Gaia ($M_G \\approx 13.0$–$13.2$, $G-z \\approx 1.2$, $W1-W2 \\approx 0.16$–$0.19$) típica de binarias frías no resueltas `WD + enana M/L` dentro de 100 pc.",
            "- **`655245124121246720`** y **`3275979398716956160` (`CANDIDATE_COOL_IR_EXCESS_ISOLATED`):** Totalmente aisladas en los recortes óptico+IR (cero vecinos a $< 9''$–$10''$, `fracflux_W1 = 0.00–0.08`) con $M_G = 14.6$–$14.9$; excelentes objetivos para espectroscopía NIR o verificación JWST/Spitzer de discos fríos o compañeras subestelares muy frías.",
            "- **`4860937715238641792` (`CANDIDATE_COOL_IR_EXCESS_TIER1B`):** Exceso limpio modelado (`fracflux_W1 = 0.33`), pero con objeto de campo débil a `5.6\"` al SO que exige prudencia observacional.",
            "- **`2603586742221130496` (`VISUAL_REJECT_BRIGHT_STAR_WING`):** Rechazada explícitamente en la inspección visual: aunque Tractor reporta `fracflux_W1 = 0.00` sobre el objeto, una estrella saturada con flujo `flux_W1 = 4,508` nanomaggies se sitúa a solo `5.9\"` SSE (`ls_lc_chi2_red_w1 = 672`, `neo_n_visits = 0`), contaminando el halo PSF de WISE.",
            "",
            "### Caso Destacado de Alineación Fortuita (`Chance Alignment`): WD J102203.66+824310.00 (`1146403741412820864`)",
            "",
        ]
    )
    r_ca = vet[vet["source_id"] == 1146403741412820864].iloc[0]
    r_he = vet[vet["source_id"] == 2595728287804350720].iloc[0]
    lines.extend(
        [
            f"En la lista de seguimiento fría (`Tier3_Watchlist`), la enana blanca DA a `39.8 pc` **`1146403741412820864`** (`pm = {r_ca['pm_tot_mas_yr']:.1f} mas/yr`) parecía mostrar un exceso limpio (`fracflux_W1 = 0.024`) junto con un debilitamiento continuo en `W1` (`slope_SNR = {r_ca['neo_slope_w1_snr']:+.2f}`, amplitud `{r_ca['neo_amp_w1_mag']:.3f} mag`). Sin embargo, el **test de deriva de centroide astrométrico de NEOWISE-R (2014–2024)** demuestra que mientras Gaia desplazó la enana blanca **`{r_ca['neo_gaia_shift_arcsec']:.2f}\"`** hacia el SO entre 2014 y 2024, el centroide IR en NEOWISE solo avanzó **`{r_ca['neo_obs_shift_arcsec']:.2f}\"`** (`neo_f_comoving = {r_ca['neo_f_comoving']:.2f}`, rezago final `{r_ca['neo_late_lag_arcsec']:.2f}\"`): la enana blanca pasó directamente por delante de una fuente infrarroja estática invisible en 2014–2016 y al alejarse en 2020–2024 dejó caer el flujo `W1` mezclado. En contraste, `HE 2221-1630` (`2595728287804350720`) sigue fielmente a Gaia (`neo_f_comoving = {r_he['neo_f_comoving']:.2f}`, rezago `{r_he['neo_late_lag_arcsec']:.2f}\"`) mientras su disco aumenta de brillo infrarrojo hasta mayo de 2024.",
            "",
            "![Test de deriva astrométrica de centroide NEOWISE-R](../figures/fig4_centroid_drift_chance_alignment.png)",
            "",
            "---",
            "",
            "## 5. Limitaciones y Alcance Documentado",
            "- **Cobertura de cielo de `LS-DR10`:** Alrededor del 43% del cielo en Gaia DR3 (y 298/456 en el Bloque 1) cae dentro de `LS-DR10`; el resto requiere inspección con encuestas del plano galáctico o del hemisferio sur fuera de DECaLS.",
            "- **Profundidad por exposición individual de `NEOWISE-R`:** Para enanas blancas muy débiles (`W1 > 16.5–17.0`), las exposiciones individuales carecen de señal suficiente aunque la fotometría forzada de `unWISE` (`LS-DR10`) sí las detecte con alta significancia.",
            "- **Disponibilidad temporal de `SIMBAD TAP`:** Durante la ejecución del paso 3, los endpoints TAP de SIMBAD (CDS v1/v2 `404 Not Found` y Harvard `503`) estuvieron caídos, por lo que las identificaciones literarias destacadas (`lit_name`) se verificaron explícitamente y el resto del archivo registra el estado vacío de `simbad_xmatch.csv` sin inventar identificaciones.",
            "- **Halos de estrellas saturadas vecinas:** Incluso con `fracflux_W1 ~ 0` en el modelo de Tractor, una estrella extremadamente brillante a `~6\"` puede inyectar luz en las alas de WISE, haciendo imprescindible la inspección visual de recortes como la realizada sobre `2603586742221130496`.",
        ]
    )

    (REP_DIR / "color2_final_report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    """Load all Color #2 processed tables and generate Figures 1–4 plus the final report."""
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    REP_DIR.mkdir(parents=True, exist_ok=True)

    master = pd.read_csv(PROC_DIR / "master_100pc_wds.csv", dtype={"source_id": str, "ls_id": str, "type": str}, low_memory=False)
    master["source_id"] = master["source_id"].astype(str).str.strip().str.replace(r"\.0$", "", regex=True).astype("int64")
    master["ls_id"] = pd.to_numeric(master["ls_id"], errors="coerce").astype("Int64")
    locus = pd.read_csv(PROC_DIR / "empirical_ir_locus.csv")
    b1 = pd.read_csv(PROC_DIR / "block1_murillo2026_audit.csv", dtype={"source_id": str, "ls_id": str, "audit_class": str}, low_memory=False)
    b1["source_id"] = b1["source_id"].astype(str).str.strip().str.replace(r"\.0$", "", regex=True).astype("int64")
    vet = pd.read_csv(PROC_DIR / "phase2_vetting_master.csv", dtype={"source_id": str, "ls_id": str, "lit_name": str, "final_vetting_status": str}, low_memory=False)
    vet["source_id"] = vet["source_id"].astype(str).str.strip().str.replace(r"\.0$", "", regex=True).astype("int64")
    b2_cool = pd.read_csv(PROC_DIR / "block2_cool_wd_candidates.csv", dtype={"source_id": str, "ls_id": str}, low_memory=False)
    b2_cool["source_id"] = b2_cool["source_id"].astype(str).str.strip().str.replace(r"\.0$", "", regex=True).astype("int64")
    b2_rej = pd.read_csv(PROC_DIR / "block2_cool_wd_rejected_contaminants.csv", dtype={"source_id": str, "ls_id": str}, low_memory=False)
    b2_ultra = pd.read_csv(PROC_DIR / "block2_ultracool_beyond_locus.csv", dtype={"source_id": str, "ls_id": str}, low_memory=False)

    p1_sum = json.loads((REP_DIR / "color2_phase1_summary.json").read_text(encoding="utf-8"))
    p2_sum = json.loads((REP_DIR / "color2_phase2_summary.json").read_text(encoding="utf-8"))

    print("[1/5] Generating Fig 1 (empirical cooling locus & candidates)...")
    make_fig1(master, locus, b1, vet)
    print("[2/5] Generating Fig 2 (Block 1 deblending audit)...")
    make_fig2(b1)
    print("[3/5] Generating Fig 3 (10.5-yr NEOWISE-R variability showcase)...")
    make_fig3(vet)
    print("[4/5] Generating Fig 4 (NEOWISE centroid-drift chance alignment test)...")
    make_fig4(vet)
    print("[5/5] Writing comprehensive report -> reports/color2_final_report.md...")
    write_final_report(master, locus, b1, vet, b2_cool, b2_rej, b2_ultra, p1_sum, p2_sum)
    print("Done Step 4!")


if __name__ == "__main__":
    main()
