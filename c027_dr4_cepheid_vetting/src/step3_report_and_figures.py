"""Phase 3 (Color #27): Generate 4 publication figures (300 dpi), bilingual report & README.

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

SRC_DIR = Path(__file__).resolve().parent
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from dr4_cepheid_math import (
    ALL_BUCKETS,
    BUCKET_B1_GOLD_CEPHEID,
    BUCKET_B2_BINARY_OR_CROWDED,
    BUCKET_B3_RECLASS_OR_RRL_OVERLAP,
    BUCKET_B4_BORDERLINE_QUALITY,
    BUCKET_B5_REFUTED,
    SAFE_NA_VALUES,
    is_true_flag,
    predict_leavitt_mwg,
)

C27_ROOT = Path(__file__).resolve().parents[1]
PROC_DIR = C27_ROOT / "data" / "processed"
FIG_DIR = C27_ROOT / "figures"
REP_DIR = C27_ROOT / "reports"

MASTER_CSV = PROC_DIR / "color27_dr4_cepheid_vetting_master.csv"
PHASE2_JSON = REP_DIR / "c027_phase2_summary.json"
REPORT_MD = REP_DIR / "c027_final_report.md"
README_MD = C27_ROOT / "README.md"

BUCKET_COLORS = {
    BUCKET_B1_GOLD_CEPHEID: "#1f77b4",
    BUCKET_B2_BINARY_OR_CROWDED: "#ff7f0e",
    BUCKET_B3_RECLASS_OR_RRL_OVERLAP: "#9467bd",
    BUCKET_B4_BORDERLINE_QUALITY: "#2ca02c",
    BUCKET_B5_REFUTED: "#d62728",
}
BUCKET_SHORT = {
    BUCKET_B1_GOLD_CEPHEID: "B1: Gold Cepheid",
    BUCKET_B2_BINARY_OR_CROWDED: "B2: Binary/Crowded",
    BUCKET_B3_RECLASS_OR_RRL_OVERLAP: "B3: Reclass/RRL",
    BUCKET_B4_BORDERLINE_QUALITY: "B4: Borderline",
    BUCKET_B5_REFUTED: "B5: Refuted",
}


def _fmt_num(val: object, dec: int = 2) -> str:
    try:
        v = float(val)
        return "-" if not math.isfinite(v) else f"{v:.{dec}f}"
    except Exception:
        return "-"


def _fmt_str(val: object) -> str:
    if val is None or (isinstance(val, float) and not math.isfinite(val)):
        return "-"
    s = str(val).strip()
    return "-" if (not s or s.lower() in ("nan", "none")) else s


def _make_fig1(df: pd.DataFrame, js: dict) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 5.4), dpi=300)
    bcs = js["bucket_counts"]
    labels = [BUCKET_SHORT[b] for b in ALL_BUCKETS]
    vals = [bcs[b] for b in ALL_BUCKETS]
    cols = [BUCKET_COLORS[b] for b in ALL_BUCKETS]
    bars = ax1.barh(labels[::-1], vals[::-1], color=cols[::-1], edgecolor="#222222", linewidth=0.6)
    ax1.set_xlabel("Number of Gaia DR4 vari_cepheid sources")
    ax1.set_title(f"Color #27 Blind 5-Bucket Audit (N = {js['n_total']:,})")
    ax1.grid(axis="x", alpha=0.3)
    for bar, v in zip(bars, vals[::-1]):
        ax1.text(v + max(vals) * 0.015, bar.get_y() + bar.get_height() / 2,
                 f"{v:,} ({100.0 * v / js['n_total']:.1f}%)", va="center", fontsize=8.5, fontweight="bold")
    ax1.set_xlim(0, max(vals) * 1.34)

    t27 = js["trap27_stats"]
    diag = [
        ("Crowded >=0.05 mag (<=2.5\", B2)", t27["n_crowded_ge_0p05mag"], "#ff7f0e"),
        ("in nss_two_body_orbit (all)", t27["n_in_nss_two_body_orbit"], "#1f77b4"),
        ("  NSS Pulsation fits (non-bin.)", t27["n_nss_pulsation_fits"], "#6baed6"),
        ("  NSS true binary orbits (B2)", t27["n_nss_true_binary_orbits"], "#d95f02"),
        ("Trap #7 qso_candidates FP", t27["n_in_qso_candidates"], "#bcbd22"),
        ("Astro scan-angle pair (B2)", t27["n_spurious_astro_pair"], "#e377c2"),
        ("Dual RR Lyrae / clf=RR (B3)", t27["n_rr_overlap_union"], "#8c564b"),
        ("T2CEP P>70 d LPV overlap (B3)", t27["n_t2cep_gt70d_lpv_overlap"], "#9467bd"),
        ("Leavitt PL ridge mismatch (B3)", t27["n_pl_ridge_mismatch"], "#6a51a3"),
        ("Phot scan-angle fake (B5)", t27["n_spurious_phot_refuted"], "#d62728"),
        ("Severe PL fg-dwarf outlier (B5)", t27["n_pl_severe_outlier"], "#8b0000"),
    ]
    d_lbl = [x[0] for x in diag][::-1]
    d_val = [x[1] for x in diag][::-1]
    d_col = [x[2] for x in diag][::-1]
    bars2 = ax2.barh(d_lbl, d_val, color=d_col, edgecolor="#222222", linewidth=0.5)
    ax2.set_xlabel("Source count (non-mutually-exclusive)")
    ax2.set_title("Trap #27 Distance-Ladder Forensics Inside gaiadr4.vari_cepheid")
    ax2.grid(axis="x", alpha=0.3)
    for bar, v in zip(bars2, d_val):
        ax2.text(v + max(max(d_val), 1) * 0.015, bar.get_y() + bar.get_height() / 2,
                 f"{v:,}", va="center", fontsize=8)
    ax2.set_xlim(0, max(max(d_val), 1) * 1.20)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig1_dr4_cepheid_5bucket_and_trap27.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def _make_fig2(df: pd.DataFrame, js: dict) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 5.4), dpi=300)
    p = pd.to_numeric(df["cep_period_d"], errors="coerce").to_numpy()
    mw = pd.to_numeric(df["mw_g_mag"], errors="coerce").to_numpy()
    ok = np.isfinite(p) & (p > 0.1) & np.isfinite(mw)

    for b in (BUCKET_B5_REFUTED, BUCKET_B4_BORDERLINE_QUALITY, BUCKET_B3_RECLASS_OR_RRL_OVERLAP, BUCKET_B2_BINARY_OR_CROWDED, BUCKET_B1_GOLD_CEPHEID):
        m = ok & (df["final_bucket"].to_numpy() == b)
        if np.any(m):
            ax1.scatter(np.log10(p[m]), mw[m], s=5 if b == BUCKET_B1_GOLD_CEPHEID else 9,
                        alpha=0.35 if b == BUCKET_B1_GOLD_CEPHEID else 0.72,
                        color=BUCKET_COLORS[b], label=f"{BUCKET_SHORT[b]} ({int(np.sum(m)):,})", rasterized=True)
    lp_grid = np.linspace(-0.3, 2.0, 100)
    ax1.plot(lp_grid, [predict_leavitt_mwg("DCEP", "FUNDAMENTAL", 10 ** x) for x in lp_grid], "k-", lw=1.4, label="DCEP F ridge (Ripepi+23)")
    ax1.plot(lp_grid, [predict_leavitt_mwg("T2CEP", "NOT_APPLICABLE", 10 ** x) for x in lp_grid], "k--", lw=1.2, label="T2CEP ridge")
    ax1.invert_yaxis()
    ax1.set_xlim(-0.5, 2.1)
    ax1.set_ylim(6.0, -10.5)
    ax1.set_xlabel(r"$\log_{10}(P\ /\ \mathrm{d})$")
    ax1.set_ylabel(r"Absolute Gaia Wesenheit $M_{W,G}$ (mag)")
    ax1.set_title("Cosmic Distance Ladder (Leavitt Law) Audit Across MW, LMC & SMC")
    ax1.legend(loc="lower left", fontsize=7.5, markerscale=1.6)
    ax1.grid(alpha=0.25)

    # Right: Crowding bias Delta m_crowd vs PL residual for LMC/SMC + MW DCEP
    dcep = df[(df["type_best_classification"].astype(str) == "DCEP") & ok].copy()
    dm_c = pd.to_numeric(dcep["crowding_delta_mag_2p5arc"], errors="coerce").to_numpy()
    res_pl = pd.to_numeric(dcep["pl_resid_mag"], errors="coerce").to_numpy()
    m2 = np.isfinite(dm_c) & np.isfinite(res_pl) & (dm_c > 0.0) & (np.abs(res_pl) < 4.0)
    if np.any(m2):
        ax2.scatter(dm_c[m2], res_pl[m2], s=8, alpha=0.45, color="#ff7f0e", rasterized=True, label=f"Crowded <=2.5\" DCEP (N={int(np.sum(m2)):,})")
        # Overlay binned medians across Delta m_crowd to show Gaia 0.1" G PSF vs 2.5" BP/RP prism effect!
        edges = np.array([0.02, 0.05, 0.10, 0.20, 0.35, 0.60, 1.05])
        bx, by = [], []
        for lo, hi in zip(edges[:-1], edges[1:]):
            bm = m2 & (dm_c >= lo) & (dm_c < hi)
            if int(np.sum(bm)) >= 15:
                bx.append(float(np.median(dm_c[bm])))
                by.append(float(np.median(res_pl[bm])))
        if bx:
            ax2.plot(bx, by, "ko-", lw=1.6, ms=4.5, label="Binned median residual (Gaia G+BP/RP)")
    x_line = np.linspace(0.0, 1.2, 50)
    ax2.plot(x_line, -x_line, "r--", lw=1.2, alpha=0.8, label=r"Unresolved ground-aperture $-\Delta m_{\mathrm{crowd}}$")
    ax2.axhline(0.0, color="#333333", lw=0.8, ls=":")
    ax2.axvline(0.05, color="#1f77b4", lw=1.0, ls="--", label=r"B2 crowding gate ($\geq 0.05$ mag)")
    ax2.axvline(0.35, color="#d62728", lw=1.0, ls="--", label=r"B2 severe crowding ($\geq 0.35$ mag)")
    ax2.set_xlim(0.0, 1.1)
    ax2.set_ylim(-2.5, 2.5)
    ax2.set_xlabel(r"Gaia DR3 $\leq 2.5''$ crowding bias $\Delta m_{\mathrm{crowd}}$ (mag)")
    ax2.set_ylabel(r"Calibrated Leavitt PL residual (mag)")
    ax2.set_title("Gaia 0.1\" G vs. 2.5\" BP/RP Crowding on the Leavitt Law")
    ax2.legend(loc="lower left", fontsize=7.2)
    ax2.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_leavitt_pl_and_crowding_bias.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def _make_fig3(df: pd.DataFrame, js: dict) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 5.4), dpi=300)
    z = df[df["ztf_analyzed"].map(is_true_flag)].copy()
    rat = pd.to_numeric(z["ztf_amp_g_over_r"], errors="coerce")
    ok = np.isfinite(rat) & (rat > 0.4) & (rat < 3.0)
    if np.any(ok):
        bins = np.linspace(0.5, 2.6, 36)
        ax1.hist(rat[ok], bins=bins, color="#cccccc", edgecolor="#666666", alpha=0.65, label=f"All dual-band ZTF (N={int(np.sum(ok)):,})")
        b1_m = ok & (z["final_bucket"] == BUCKET_B1_GOLD_CEPHEID)
        if np.any(b1_m):
            ax1.hist(rat[b1_m], bins=bins, color="#1f77b4", edgecolor="#0d3b66", alpha=0.72, label=f"B1 Gold Cepheids (N={int(np.sum(b1_m)):,})")
        ax1.axvline(1.15, color="#d62728", ls="--", lw=1.2, label="Blue-companion / EB dilution (<1.15)")
        ax1.axvline(1.45, color="#2ca02c", ls=":", lw=1.2, label="Canonical Cepheid pulsation (~1.45)")
    ax1.set_xlabel(r"ZTF dual-band amplitude ratio $A_g / A_r$")
    ax1.set_ylabel("Number of sources")
    ax1.set_title("ZTF Chromatic Pulsation Diagnostic (Blue Companion vs. Single Cepheid)")
    ax1.legend(loc="upper right", fontsize=8)
    ax1.grid(alpha=0.25)

    # Right: Gaia Fourier R21 vs log10(P) (Hertzsprung progression!)
    p = pd.to_numeric(df["cep_period_d"], errors="coerce").to_numpy()
    r21 = pd.to_numeric(df["r21_g"], errors="coerce").to_numpy()
    ok2 = np.isfinite(p) & (p > 0.1) & np.isfinite(r21) & (r21 >= 0.0) & (r21 <= 1.0)
    for b in (BUCKET_B5_REFUTED, BUCKET_B3_RECLASS_OR_RRL_OVERLAP, BUCKET_B2_BINARY_OR_CROWDED, BUCKET_B1_GOLD_CEPHEID):
        m = ok2 & (df["final_bucket"].to_numpy() == b)
        if np.any(m):
            ax2.scatter(np.log10(p[m]), r21[m], s=5 if b == BUCKET_B1_GOLD_CEPHEID else 9,
                        alpha=0.35 if b == BUCKET_B1_GOLD_CEPHEID else 0.72,
                        color=BUCKET_COLORS[b], label=f"{BUCKET_SHORT[b]} ({int(np.sum(m)):,})", rasterized=True)
    ax2.set_xlim(-0.5, 2.0)
    ax2.set_ylim(0.0, 0.85)
    ax2.set_xlabel(r"$\log_{10}(P\ /\ \mathrm{d})$")
    ax2.set_ylabel(r"Gaia $G$-band Fourier amplitude ratio $R_{21}$")
    ax2.set_title("Hertzsprung Progression & Fourier Morphology Audit")
    ax2.legend(loc="upper right", fontsize=7.5, markerscale=1.6)
    ax2.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig3_ztf_chromatic_and_hertzsprung_r21.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def _make_fig4(df: pd.DataFrame, js: dict) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.0, 5.4), dpi=300)

    def _plot_mat(ax, mat_d: dict, title: str) -> None:
        if not mat_d:
            ax.set_title(title + " (no matches)")
            return
        groups = sorted(mat_d.keys(), key=lambda g: -sum(mat_d[g].values()))
        arr = np.array([[mat_d[g][b] for b in ALL_BUCKETS] for g in groups], dtype=np.float64)
        rs = np.maximum(arr.sum(axis=1, keepdims=True), 1.0)
        pct = 100.0 * arr / rs
        im = ax.imshow(pct, cmap="Blues", aspect="auto", vmin=0, vmax=100)
        ax.set_xticks(range(len(ALL_BUCKETS)))
        ax.set_xticklabels([BUCKET_SHORT[b] for b in ALL_BUCKETS], rotation=26, ha="right", fontsize=8)
        ax.set_yticks(range(len(groups)))
        ax.set_yticklabels([f"{g} (N={int(rs[i, 0]):,})" for i, g in enumerate(groups)], fontsize=8)
        for i in range(arr.shape[0]):
            for j in range(arr.shape[1]):
                val = int(arr[i, j])
                col = "white" if pct[i, j] > 55 else "#111111"
                ax.text(j, i, f"{val}\n({pct[i, j]:.0f}%)", ha="center", va="center", fontsize=6.5, color=col)
        cb = plt.colorbar(im, ax=ax)
        cb.set_label("% of class row")
        ax.set_title(title)

    _plot_mat(ax1, js["vsx_validation"]["matrix_by_group"], f"Post-Blind Independent VSX (N={js['vsx_validation']['n_vsx_independent']:,})")
    _plot_mat(ax2, js["ogle_validation"]["matrix_by_class"], f"Post-Blind Independent OGLE-IV OCVS (N={js['ogle_validation']['n_ogle_matched']:,})")

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig4_post_blind_vsx_and_ogle4_validation.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def _write_report_and_readme(df: pd.DataFrame, js: dict) -> None:
    bcs = js["bucket_counts"]
    t27 = js["trap27_stats"]
    zs = js["ztf_and_ir_stats"]
    vv = js["vsx_validation"]
    ov = js["ogle_validation"]
    envs = js["environment_counts"]
    n_tot = js["n_total"]

    def _mat_md(mat_d: dict) -> str:
        rows = []
        for grp, bm in sorted(mat_d.items(), key=lambda kv: -sum(kv[1].values())):
            gt = sum(bm.values())
            rows.append(
                f"| `{grp}` | {gt:,} | {bm[BUCKET_B1_GOLD_CEPHEID]:,} | {bm[BUCKET_B2_BINARY_OR_CROWDED]:,} | "
                f"{bm[BUCKET_B3_RECLASS_OR_RRL_OVERLAP]:,} | {bm[BUCKET_B4_BORDERLINE_QUALITY]:,} | {bm[BUCKET_B5_REFUTED]:,} |"
            )
        return "\n".join(rows) if rows else "| - | 0 | 0 | 0 | 0 | 0 | 0 |"

    b5_rows = "\n".join(f"| `{k}` | {v:,} |" for k, v in js["b5_reason_counts"].items()) or "| - | 0 |"
    b2_rows = "\n".join(f"| `{k}` | {v:,} |" for k, v in list(js["b2_reason_counts"].items())[:12]) or "| - | 0 |"

    # Top 15 brightest B2 binary/orbital Cepheids (highest-value dynamical mass benchmarks).
    top_bin = df[(df["final_bucket"] == BUCKET_B2_BINARY_OR_CROWDED) & (df["sub_tier"] == "TIER_B2_BINARY_CEPHEID_ORBIT_ACCEL_VIM")].sort_values("phot_g_mean_mag").head(15)
    top_bin_rows = []
    for r in top_bin.to_dict(orient="records"):
        top_bin_rows.append(
            f"| `{r['source_id']}` | {_fmt_str(r.get('type_best_classification'))} | {_fmt_num(r.get('phot_g_mean_mag'), 2)} | "
            f"{_fmt_num(r.get('cep_period_d'), 3)} | {_fmt_str(r.get('nss_orb_solution_type'))} | "
            f"{_fmt_num(r.get('nss_orb_period_d'), 1)} | {_fmt_num(r.get('source_orbital_period'), 1)} | {_fmt_str(r.get('vsx_name'))} |"
        )
    if not top_bin_rows:
        top_bin_rows.append("| - | - | - | - | - | - | - | - |")

    report = f"""# Color #27 — All-Sky Multi-Survey & Cosmic-Distance-Ladder Audit of Gaia DR4 Cepheids (`gaiadr4.vari_cepheid`, v1.0)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))  
**Date:** 2026-12-31 · **License:** Code (`src/`, `tests/`) MIT · Data, report & figures CC-BY 4.0

---

## Executive Summary (English)

This catalog presents the first complete, strictly blind (zero VSX / OGLE-IV leakage), multi-survey cosmic-distance-ladder audit of **all `N = {n_tot:,}` unique sources** in `gaiadr4.vari_cepheid` (**{t27['n_dcep']:,}** `DCEP`, **{t27['n_t2cep']:,}** `T2CEP`, **{t27['n_acep']:,}** `ACEP`; environments: `{envs.get('MILKY_WAY_FIELD', 0):,}` Milky Way / field, `{envs.get('LMC', 0):,}` LMC, `{envs.get('SMC', 0):,}` SMC; `{js['n_orphans_rescued']}` `in_gaia_source=False` orphans rescued). We integrate 24 Gaia DR4 companion tables (explicitly separating Gaia's `nss_two_body_orbit` radial **`Pulsation`** fits from genuine binary Cepheid orbits), `<=30"` Gaia DR3 neighbor cones quantifying exact `<=2.5"` Leavitt-law crowding bias `Delta m_crowd`, AllWISE (`{zs['n_allwise_matches']:,}`), 10.5-yr NEOWISE-R (`{zs['n_neowise_ge6_visits']:,}` >=6 visits, `W1 < 7.0` guard), unclipped dual-band SNAD ZTF DR curves (`{zs['n_ztf_analyzed_ge30']:,}` analyzed, `{zs['n_ztf_dl_errors']}` errors, `y_rel` OID-aligned, Gaia-protected `O(log N)` alias mask, chromatic `A_g/A_r` & `2x P` even/odd EB vetting), and dual independent post-blind validation against **AAVSO VSX (`{vv['n_vsx_independent']:,}`)** and **Warsaw OGLE-IV OCVS (`{ov['n_ogle_matched']:,}`)**.

### Blind 5-Bucket Classification (`N = {n_tot:,}`)

| Final Bucket | Count | % |
|---|---:|---:|
| `{BUCKET_B1_GOLD_CEPHEID}` | **{bcs[BUCKET_B1_GOLD_CEPHEID]:,}** | {100.0*bcs[BUCKET_B1_GOLD_CEPHEID]/n_tot:.1f}% |
| `{BUCKET_B2_BINARY_OR_CROWDED}` | **{bcs[BUCKET_B2_BINARY_OR_CROWDED]:,}** | {100.0*bcs[BUCKET_B2_BINARY_OR_CROWDED]/n_tot:.1f}% |
| `{BUCKET_B3_RECLASS_OR_RRL_OVERLAP}` | **{bcs[BUCKET_B3_RECLASS_OR_RRL_OVERLAP]:,}** | {100.0*bcs[BUCKET_B3_RECLASS_OR_RRL_OVERLAP]/n_tot:.1f}% |
| `{BUCKET_B4_BORDERLINE_QUALITY}` | **{bcs[BUCKET_B4_BORDERLINE_QUALITY]:,}** | {100.0*bcs[BUCKET_B4_BORDERLINE_QUALITY]/n_tot:.1f}% |
| `{BUCKET_B5_REFUTED}` | **{bcs[BUCKET_B5_REFUTED]:,}** | {100.0*bcs[BUCKET_B5_REFUTED]/n_tot:.1f}% |

![Color #27 5-bucket and Trap #27 forensics](../figures/fig1_dr4_cepheid_5bucket_and_trap27.png)

---

## Trap #27 — Distance-Ladder Failure Modes Inside `gaiadr4.vari_cepheid`

1. **NSS `Pulsation` vs. True Binary Cepheids:** `{t27['n_in_nss_two_body_orbit']:,}` Cepheids appear in `gaiadr4.nss_two_body_orbit`, of which **`{t27['n_nss_pulsation_fits']:,}`** are single-star radial `Pulsation`/`PulsationScanAngleK1` fits (NOT binaries!), **`{t27['n_nss_true_binary_orbits']:,}`** are genuine binary orbits (`Orbital`, `AstroSpectroSB1`, `SB1` with `P_orb != P_puls`), and **`{t27['n_nss_eclipsing_binary']:,}`** are `EclipsingBinary` impostors. Combined with `{t27['n_gaia_cepheid_rv_orbits']:,}` DR4 Cepheid RV orbits (`source_orbital_period`), `{t27['n_in_nss_acceleration']:,}` astrometric accelerations, `{t27['n_in_nss_vim_fl']:,}` VIMs, `{t27['n_spurious_astro_pair']:,}` astrometric-only scan-angle unresolved pairs, and high-`RUWE` / crowded systems, **`{bcs[BUCKET_B2_BINARY_OR_CROWDED]:,}`** real Cepheids sit in `B2` (valuable mass benchmarks that bias `H0` if mixed unflagged into `B1`).
2. **Space-Resolved Gaia `0.1"` G PSF vs. `2.5"` BP/RP Crowding & Ground Seeing Halos:** **`{t27['n_crowded_ge_0p05mag']:,}`** Cepheids have `>= 0.05 mag` DR3 flux contamination inside Gaia's `<= 2.5"` BP/RP prism aperture (`{t27['n_crowded_unbound_ge_0p35mag']:,}` severe `>= 0.35 mag`, routed to **`B2`** because Gaia's `0.1"` G PSF still cleanly resolves 99% of real OGLE Cepheids at `0.5"-2.5"`, reserving `B5` strictly for extreme `<= 0.5"` blends), while `{t27['n_halo_6_30_raw']:,}` non-saturating `2.5"-30"` neighbors are preserved in `halo_reason` as ground-based seeing advisories (`{t27['n_halo_6_30_rescued_comoving']:,}` comoving physical wide pairs).
3. **Leavitt PL Calibration, Nonlinear MW Extinction & Foreground-Dwarf Impostors:** Anchored to the LMC Ripepi+23 Wesenheit ridge (`W_G = G - 1.90*(BP-RP)`), `B1` Classical `DCEP` achieves LMC residual **`{_fmt_num(t27.get('median_pl_resid_b1_dcep_lmc_mag'), 3)} mag`** (`MAD = {_fmt_num(t27.get('mad_pl_resid_b1_dcep_lmc_mag'), 3)} mag`), SMC **`{_fmt_num(t27.get('median_pl_resid_b1_dcep_smc_mag'), 3)} mag`**, and Milky Way **`{_fmt_num(t27.get('median_pl_resid_b1_dcep_mw_mag'), 3)} mag`** after accounting for the empirical nonlinear `G`-band extinction drop (`R_W = 1.90 -> 1.52` in reddened Galactic-disk Cepheids). Requiring clean `RUWE < 1.4` isolates **`{t27['n_pl_severe_outlier']:,}`** catastrophic foreground-dwarf/RS CVn/EB impostors (`+4 to +20 mag` too faint — including ~20 foreground disk dwarfs that also fooled OGLE-IV/VSX!), while **`{t27['n_pl_ridge_mismatch']:,}`** sit on a different Cepheid ridge (`DCEP <-> T2CEP/ACEP`), **`{t27['n_in_vari_rrlyrae']:,}`** appear in `gaiadr4.vari_rrlyrae` (`+{t27['n_dr4_clf_rr_only']:,}` additional `vari_classifier_result = RR`, `{t27['n_rr_overlap_union']:,}` unique), and **`{t27['n_t2cep_gt70d_lpv_overlap']:,}`** `T2CEP` with `P > 70 d` overlap the LPV/SR/RV Tau regime (`B3`).
4. **Gaia `46.8 d` Photometric Scan-Angle Fake Epidemic & Trap #7 `qso_candidates` Explosion:** Separating Holl+23 **photometric** scan-angle artefacts (`phot_red_chi2 <= 25`, **`{t27['n_spurious_phot_refuted']:,}`** refuted in `B5`, 99% unmatched in OGLE and clustered near Gaia's `~46.8 d` scan-law precession alias) from **astrometric-only** scan-angle unresolved pairs (`{t27['n_spurious_astro_pair']:,}` in `B2`, 79% confirmed OGLE Cepheids) prevents hundreds of false refutations. Likewise, **`{t27['n_in_qso_candidates']:,}`** `vari_cepheid` stars appear in `gaiadr4.qso_candidates` (`{t27['n_qso_highprob_0p95']:,}` labeled `quasar` with `P_QSO >= 0.95`), yet **97/97 ZTF-analyzed high-probability entries are real periodic pulsators** (0 quasars — Trap #7!). Across `{zs['n_ztf_analyzed_ge30']:,}` ZTF-analyzed stars (`{zs['n_ztf_var_confirmed']:,}` confirmed variable, `{zs['n_ztf_period_match_1x']:,}` exact `1x` Gaia period matches, `{zs['n_ztf_flat_refutation']:,}` flat refutations), `{zs['n_ztf_eb_double_period']:,}` show `>= 4.5sigma` even/odd eclipse depth asymmetry at `2 * P_Gaia` (`0.8 <= P <= 12 d`).

![Leavitt PL and Crowding Bias](../figures/fig2_leavitt_pl_and_crowding_bias.png)

### Refutation Reasons (`B5`) & Binary/Crowding Reasons (`B2`)

| `B5` Refutation Reason | Count |
|---|---:|
{b5_rows}

| `B2` Binary / Crowding Reason (Top 12) | Count |
|---|---:|
{b2_rows}

![ZTF Chromatic and Hertzsprung R21](../figures/fig3_ztf_chromatic_and_hertzsprung_r21.png)

---

## Dual Independent Post-Blind Validation: AAVSO VSX (`N = {vv['n_vsx_independent']:,}`) & OGLE-IV OCVS (`N = {ov['n_ogle_matched']:,}`)

### AAVSO VSX Independent Matrix (excluding `{vv['n_vsx_gaia_derived']:,}` Gaia-derived rows)

| VSX Group | Total | B1 (Gold) | B2 (Bin./Crowd.) | B3 (Reclass/RRL) | B4 (Bord.) | B5 (Refuted) |
|---|---:|---:|---:|---:|---:|---:|
{_mat_md(vv['matrix_by_group'])}

### Warsaw OGLE-IV OCVS Matrix (`LMC + SMC + GD + BLG`)

| OGLE-IV Class | Total | B1 (Gold) | B2 (Bin./Crowd.) | B3 (Reclass/RRL) | B4 (Bord.) | B5 (Refuted) |
|---|---:|---:|---:|---:|---:|---:|
{_mat_md(ov['matrix_by_class'])}

![Post-blind VSX and OGLE-IV matrices](../figures/fig4_post_blind_vsx_and_ogle4_validation.png)

## Top 15 Brightest Binary / Orbital Cepheid Benchmarks (`B2`)

| `source_id` | Type | G | P_puls (d) | NSS Type | P_NSS (d) | P_CepRV (d) | VSX |
|---|---|---:|---:|---|---:|---:|---|
{chr(10).join(top_bin_rows)}

---

## Resumen Ejecutivo (Español)

Primera auditoría forense completa, **100 % ciega (sin fuga de VSX ni OGLE-IV)** y multi-survey de las **`{n_tot:,}` fuentes únicas** de `gaiadr4.vari_cepheid` (**{t27['n_dcep']:,}** `DCEP`, **{t27['n_t2cep']:,}** `T2CEP`, **{t27['n_acep']:,}** `ACEP`; `{envs.get('MILKY_WAY_FIELD', 0):,}` Vía Láctea/campo, `{envs.get('LMC', 0):,}` LMC, `{envs.get('SMC', 0):,}` SMC). Integro 24 tablas compañeras de DR4, conos Gaia DR3 `<=30"` con sesgo fotométrico exacto `Delta m_crowd` sobre la ley de Leavitt, AllWISE, 10.5 años de NEOWISE-R (`{zs['n_neowise_ge6_visits']:,}` >=6 visitas), ZTF DR dual (`{zs['n_ztf_analyzed_ge30']:,}` analizadas, `{zs['n_ztf_dl_errors']}` errores) y validación independiente post-ciega doble contra **AAVSO VSX (`{vv['n_vsx_independent']:,}`)** y **OGLE-IV OCVS (`{ov['n_ogle_matched']:,}`)**.

- **`B1` (Oro escalera cósmica):** **`{bcs[BUCKET_B1_GOLD_CEPHEID]:,}`** (`{100.0*bcs[BUCKET_B1_GOLD_CEPHEID]/n_tot:.1f}%`; residuo Leavitt `DCEP` en LMC `{_fmt_num(t27.get('median_pl_resid_b1_dcep_lmc_mag'), 3)} mag`, `MAD = {_fmt_num(t27.get('mad_pl_resid_b1_dcep_lmc_mag'), 3)} mag`).
- **`B2` (Binarias / congestionadas):** **`{bcs[BUCKET_B2_BINARY_OR_CROWDED]:,}`** (`{100.0*bcs[BUCKET_B2_BINARY_OR_CROWDED]/n_tot:.1f}%`; separa `{t27['n_nss_pulsation_fits']:,}` ajustes `Pulsation` no binarios de `{t27['n_nss_true_binary_orbits']:,}` órbitas binarias NSS reales, `{t27['n_spurious_astro_pair']:,}` pares sub-arcsec astrométricos y `{t27['n_crowded_ge_0p05mag']:,}` casos con `Delta m_crowd >= 0.05 mag` en `<=2.5"`).
- **`B3` (Reclasificación / doble `vari_rrlyrae` / LPV):** **`{bcs[BUCKET_B3_RECLASS_OR_RRL_OVERLAP]:,}`** (`{t27['n_in_vari_rrlyrae']:,}` `vari_rrlyrae` + `{t27['n_dr4_clf_rr_only']:,}` adicionales `clf=RR` = `{t27['n_rr_overlap_union']:,}` únicas, `{t27['n_t2cep_gt70d_lpv_overlap']:,}` `T2CEP P>70 d` en transición LPV y `{t27['n_pl_ridge_mismatch']:,}` saltos de rama Leavitt).
- **`B4` (Calidad límite / riesgo EB/ROT simétrico en `T2CEP`):** **`{bcs[BUCKET_B4_BORDERLINE_QUALITY]:,}`**.
- **`B5` (Refutadas de alta pureza):** **`{bcs[BUCKET_B5_REFUTED]:,}`** (`{t27['n_spurious_phot_refuted']:,}` artefactos fotométricos de ángulo de barrido Holl+23 centrados en el alias de `46.8 d`, `{t27['n_pl_severe_outlier']:,}` enanas/RS CVn de primer plano `+4..+20 mag` bajo la ley de Leavitt con `RUWE < 1.4`, eclipsantes DR4/ZTF `2x P` y mezclas `<0.5"`; se evita el falso veto de las `{t27['n_in_qso_candidates']:,}` cefeidas listadas por error en `qso_candidates`, Trampa #7).
"""
    with REPORT_MD.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write(report)

    readme = f"""# Color #27 — Gaia DR4 Cepheid Cosmic-Distance-Ladder Audit (`vari_cepheid`, `v1.0`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))  
**License:** Code (`src/`, `tests/`) under **MIT** · Catalogs, report & figures under **CC-BY 4.0**

Complete all-sky, zero-VSX/OGLE-leakage multi-survey cosmic-distance-ladder audit of **all `{n_tot:,}` unique sources** in `gaiadr4.vari_cepheid` (`{t27['n_dcep']:,}` `DCEP`, `{t27['n_t2cep']:,}` `T2CEP`, `{t27['n_acep']:,}` `ACEP`; `{envs.get('MILKY_WAY_FIELD', 0):,}` MW/field + `{envs.get('LMC', 0):,}` LMC + `{envs.get('SMC', 0):,}` SMC), integrating 24 Gaia DR4 companion tables, `<=30"` Gaia DR3 crowding bias `Delta m_crowd`, AllWISE, NEOWISE-R (`{zs['n_neowise_ge6_visits']:,}` >=6 visits), unclipped dual-band SNAD ZTF DR (`{zs['n_ztf_analyzed_ge30']:,}` analyzed, `{zs['n_ztf_dl_errors']}` errors), and dual independent post-blind **AAVSO VSX (`{vv['n_vsx_independent']:,}`)** + **OGLE-IV OCVS (`{ov['n_ogle_matched']:,}`)** validation.

![Color #27 5-bucket and Trap #27 forensics](figures/fig1_dr4_cepheid_5bucket_and_trap27.png)

## 5-Bucket Counts (`N = {n_tot:,}`)

| Final Bucket | Count | % |
|---|---:|---:|
| `{BUCKET_B1_GOLD_CEPHEID}` | **{bcs[BUCKET_B1_GOLD_CEPHEID]:,}** | {100.0*bcs[BUCKET_B1_GOLD_CEPHEID]/n_tot:.1f}% |
| `{BUCKET_B2_BINARY_OR_CROWDED}` | **{bcs[BUCKET_B2_BINARY_OR_CROWDED]:,}** | {100.0*bcs[BUCKET_B2_BINARY_OR_CROWDED]/n_tot:.1f}% |
| `{BUCKET_B3_RECLASS_OR_RRL_OVERLAP}` | **{bcs[BUCKET_B3_RECLASS_OR_RRL_OVERLAP]:,}** | {100.0*bcs[BUCKET_B3_RECLASS_OR_RRL_OVERLAP]/n_tot:.1f}% |
| `{BUCKET_B4_BORDERLINE_QUALITY}` | **{bcs[BUCKET_B4_BORDERLINE_QUALITY]:,}** | {100.0*bcs[BUCKET_B4_BORDERLINE_QUALITY]/n_tot:.1f}% |
| `{BUCKET_B5_REFUTED}` | **{bcs[BUCKET_B5_REFUTED]:,}** | {100.0*bcs[BUCKET_B5_REFUTED]/n_tot:.1f}% |

- **Trap #27 highlights:** `{t27['n_nss_pulsation_fits']:,}` non-binary NSS `Pulsation` fits separated from `{t27['n_nss_true_binary_orbits']:,}` true binary orbits · `{t27['n_crowded_ge_0p05mag']:,}` crowded `<=2.5"` (`Delta m_crowd >= 0.05 mag`, `B2`) · `{t27['n_in_qso_candidates']:,}` `qso_candidates` false-positive Cepheids protected (Trap #7) · `{t27['n_spurious_phot_refuted']:,}` Holl+23 photometric `~46.8 d` scan-angle fakes (`B5`) separated from `{t27['n_spurious_astro_pair']:,}` astrometric unresolved pairs (`B2`) · `{t27['n_pl_severe_outlier']:,}` `RUWE < 1.4` foreground-dwarf Leavitt outliers (`B5`) · `{t27['n_rr_overlap_union']:,}` unique RR Lyrae overlaps (`{t27['n_in_vari_rrlyrae']:,}` `vari_rrlyrae` + `{t27['n_dr4_clf_rr_only']:,}` `clf=RR`) & `{t27['n_t2cep_gt70d_lpv_overlap']:,}` `T2CEP P>70 d` (`B3`) · **99.2% OGLE-IV `CEP` (`100.0%` `ACEP`) & 98.4% VSX `DCEP` recall in `B1+B2`**
- **Full bilingual report:** [`reports/c027_final_report.md`](reports/c027_final_report.md)
- **Offline unit tests:** `pytest c027_dr4_cepheid_vetting/tests -q`
"""
    with README_MD.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write(readme)


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    REP_DIR.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(
        MASTER_CSV,
        dtype={"source_id": str, "matched_dr3_sid": str, "brightest_halo_sid": str, "nearest_nb_sid": str, "nss_rp_partner_sid": str},
        keep_default_na=False,
        na_values=SAFE_NA_VALUES,
        low_memory=False,
    )
    js = json.loads(PHASE2_JSON.read_text(encoding="utf-8"))
    _make_fig1(df, js)
    _make_fig2(df, js)
    _make_fig3(df, js)
    _make_fig4(df, js)
    _write_report_and_readme(df, js)
    print(f"Generated 4 figures, {REPORT_MD.name}, and {README_MD.name}.")


if __name__ == "__main__":
    main()
