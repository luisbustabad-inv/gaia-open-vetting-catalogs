"""Phase 3 (Color #25): Generate 4 publication figures, bilingual report & standalone README.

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

from dr4_vcc_math import (
    ALL_BUCKETS,
    BUCKET_B1_CLEAN_ZTF,
    BUCKET_B2_CLEAN_SOUTH_OR_BRIGHT,
    BUCKET_B3_ECLIPSING_OR_LUMINOUS,
    BUCKET_B4_PULSATOR_ROTATOR_UNPHYS,
    BUCKET_B5_REFUTED_BLEND_SPURIOUS,
    SAFE_NA_VALUES,
    TIER_1A,
    TIER_1B,
    TIER_1C,
    to_finite_float,
)

C25_ROOT = Path(__file__).resolve().parents[1]
PROC_DIR = C25_ROOT / "data" / "processed"
FIG_DIR = C25_ROOT / "figures"
REP_DIR = C25_ROOT / "reports"
MASTER_CSV = PROC_DIR / "color25_dr4_compact_companions_master.csv"
PHASE2_JSON = REP_DIR / "c025_phase2_summary.json"
REPORT_MD = REP_DIR / "c025_final_report.md"
README_MD = C25_ROOT / "README.md"

BUCKET_SHORT = {
    BUCKET_B1_CLEAN_ZTF: "B1 Targets\n(ZTF-vetted)",
    BUCKET_B2_CLEAN_SOUTH_OR_BRIGHT: "B2 Targets\n(South/Bright)",
    BUCKET_B3_ECLIPSING_OR_LUMINOUS: "B3 Eclipsing/\nRoche/Lum.",
    BUCKET_B4_PULSATOR_ROTATOR_UNPHYS: "B4 Puls./Rot./\nUnphys. Tidal",
    BUCKET_B5_REFUTED_BLEND_SPURIOUS: "B5 Refuted/\nBlend/Flat",
}
BUCKET_COLORS = {
    BUCKET_B1_CLEAN_ZTF: "#1f9d55",
    BUCKET_B2_CLEAN_SOUTH_OR_BRIGHT: "#38a169",
    BUCKET_B3_ECLIPSING_OR_LUMINOUS: "#d97706",
    BUCKET_B4_PULSATOR_ROTATOR_UNPHYS: "#7c3aed",
    BUCKET_B5_REFUTED_BLEND_SPURIOUS: "#dc2626",
}


def _fmt(v: Any, fmt: str = ".3f", dash: str = "—") -> str:
    f = to_finite_float(v)
    return format(f, fmt) if math.isfinite(f) else dash


def _plot_fig1(df: pd.DataFrame, js: dict[str, Any]) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.2), dpi=150)
    bcs = js["bucket_counts"]
    labels = [BUCKET_SHORT[b] for b in ALL_BUCKETS]
    vals = [bcs[b] for b in ALL_BUCKETS]
    cols = [BUCKET_COLORS[b] for b in ALL_BUCKETS]
    bars = ax1.bar(range(len(vals)), vals, color=cols, edgecolor="#111827", linewidth=0.7)
    for bar, v in zip(bars, vals):
        ax1.text(bar.get_x() + bar.get_width() / 2.0, v + max(vals) * 0.015,
                 f"{v:,}\n({100*v/js['n_total']:.1f}%)", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
    ax1.set_xticks(range(len(labels)))
    ax1.set_xticklabels(labels, fontsize=8.2)
    ax1.set_ylabel("Unique Gaia DR4 sources")
    ax1.set_title("Blind 5-Bucket Classification (N = 6,224 all-sky)", fontsize=10.5, fontweight="bold")
    ax1.set_ylim(0, max(vals) * 1.18)
    ax1.grid(axis="y", alpha=0.25)

    t25 = js["trap25_stats"]
    t_labels = [
        "vari_eb overlap",
        "Roche overflow (>1.05)",
        "nss EclipsingBinary",
        "Halo/blend <=30\"",
        "Unphys. tidal amp (>3x)",
        "RVS flat refutes",
        "Holl+23 / phot scanangle",
        "ZTF BLS narrow ecl.",
    ]
    t_vals = [
        t25["n_in_vari_eb"],
        t25.get("n_roche_lobe_overflow", 0),
        t25["n_in_nss_eclipsing_binary"],
        t25["n_halo_flagged"],
        t25["n_unphysical_tidal_amplitude"],
        t25["n_rvs_flat_refutes_compact"],
        t25["n_holl23_spurious"],
        t25["n_ztf_bls_narrow_eclipse"],
    ]
    y_pos = np.arange(len(t_labels))[::-1]
    ax2.barh(y_pos, t_vals, color="#2563eb", edgecolor="#1e3a8a", linewidth=0.6)
    for y, v in zip(y_pos, t_vals):
        ax2.text(v + max(t_vals) * 0.015, y, f"{v:,}", va="center", fontsize=8.5, fontweight="bold")
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(t_labels, fontsize=8.5)
    ax2.set_xlabel("Flagged sources in vari_compact_companion")
    ax2.set_title("Trap #25 Forensics & DR4 Cross-Table Overlaps", fontsize=10.5, fontweight="bold")
    ax2.set_xlim(0, max(t_vals) * 1.18)
    ax2.grid(axis="x", alpha=0.25)

    fig.suptitle("Color #25 — Gaia DR4 vari_compact_companion Multi-Survey Audit (v1.0)", fontsize=12, fontweight="bold", y=0.98)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(FIG_DIR / "fig1_dr4_vcc_5bucket_and_trap25.png", dpi=150)
    plt.close(fig)


def _plot_fig2(df: pd.DataFrame) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.2), dpi=150)
    p = pd.to_numeric(df["period"], errors="coerce")
    q3 = pd.to_numeric(df["mod_min_mass_ratio_three_sigma"], errors="coerce")
    a2 = pd.to_numeric(df["gaia_a2_g"], errors="coerce")
    for b in (BUCKET_B5_REFUTED_BLEND_SPURIOUS, BUCKET_B4_PULSATOR_ROTATOR_UNPHYS, BUCKET_B3_ECLIPSING_OR_LUMINOUS, BUCKET_B2_CLEAN_SOUTH_OR_BRIGHT, BUCKET_B1_CLEAN_ZTF):
        m = (df["final_bucket"] == b) & np.isfinite(p) & (p > 0) & np.isfinite(q3) & (q3 > 0)
        sz = 16 if b in (BUCKET_B1_CLEAN_ZTF, BUCKET_B2_CLEAN_SOUTH_OR_BRIGHT) else 6
        al = 0.85 if b == BUCKET_B1_CLEAN_ZTF else 0.35
        ax1.scatter(p[m], q3[m], s=sz, alpha=al, c=BUCKET_COLORS[b], label=BUCKET_SHORT[b].replace("\n", " "), edgecolors="none")
    ax1.axhline(1.0, color="#111827", linestyle="--", linewidth=0.9, label="q_3sigma = 1.0 (Tier 1A)")
    ax1.axhline(0.5, color="#6b7280", linestyle=":", linewidth=0.9, label="q_3sigma = 0.5 (Tier 1B)")
    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xlabel("Gaia DR4 Orbital Period P [d]")
    ax1.set_ylabel("Modified Min. Mass Ratio q (0.135th pct, 3-sigma)")
    ax1.set_title("Period vs. q_3sigma Across Vetting Buckets", fontsize=10.5, fontweight="bold")
    ax1.legend(fontsize=7.2, loc="upper right", framealpha=0.88)
    ax1.grid(alpha=0.25)

    # Right: Observed A2_g vs tidal ceiling A2_max_tidal (accurately categorized legend!)
    a2max = pd.to_numeric(df["a2_max_tidal_mag"], errors="coerce")
    ok = np.isfinite(a2) & np.isfinite(a2max) & (a2 > 1e-4) & (a2max > 1e-5)
    unp = ok & df["unphysical_tidal_amplitude"].astype(bool)
    above_3x_other = ok & (~unp) & (a2 > 3.0 * a2max)
    below_3x = ok & (~unp) & (~above_3x_other)
    ax2.scatter(a2max[below_3x], a2[below_3x], s=7, alpha=0.26, c="#64748b", label=f"Within 3x tidal ceiling (N={int(below_3x.sum())})")
    ax2.scatter(a2max[above_3x_other], a2[above_3x_other], s=10, alpha=0.55, c="#f59e0b", label=f">3x ceiling, low plx SNR<5 or A2<0.025/WD (N={int(above_3x_other.sum())})")
    ax2.scatter(a2max[unp], a2[unp], s=18, alpha=0.85, c="#7c3aed", label=f"Unphysical tidal veto plx>=5 (N={int(unp.sum())})")
    grid = np.logspace(-5, 0, 50)
    ax2.plot(grid, grid, "k--", linewidth=0.9, label="A2_obs = A2_max,tidal")
    ax2.plot(grid, 3.0 * grid, "r:", linewidth=0.9, label="3x ceiling (Trap #25 veto)")
    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xlim(1e-5, 0.5)
    ax2.set_ylim(5e-3, 0.8)
    ax2.set_xlabel("Morris-Naftilan Tidal Ceiling A2,max [mag]")
    ax2.set_ylabel("Observed Gaia G-band A2 [mag]")
    ax2.set_title("Tidal Ellipsoidal Physical Limit (Trap #25)", fontsize=10.5, fontweight="bold")
    ax2.legend(fontsize=6.8, loc="lower right", framealpha=0.90)
    ax2.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_period_vs_q3sigma_and_tidal_limit.png", dpi=150)
    plt.close(fig)


def _plot_fig3(df: pd.DataFrame) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.2), dpi=150)
    # Left: Gaia BP/RP chromaticity vs A1/A2
    a12 = pd.to_numeric(df["gaia_a1_over_a2_g"], errors="coerce")
    bprp = pd.to_numeric(df["gaia_amp_bp_over_rp"], errors="coerce")
    ok = np.isfinite(a12) & np.isfinite(bprp) & (a12 >= 0) & (bprp > 0.2) & (bprp < 4.0)
    for b in (BUCKET_B5_REFUTED_BLEND_SPURIOUS, BUCKET_B3_ECLIPSING_OR_LUMINOUS, BUCKET_B4_PULSATOR_ROTATOR_UNPHYS, BUCKET_B2_CLEAN_SOUTH_OR_BRIGHT, BUCKET_B1_CLEAN_ZTF):
        m = ok & (df["final_bucket"] == b)
        sz = 16 if b == BUCKET_B1_CLEAN_ZTF else 6
        ax1.scatter(a12[m], bprp[m], s=sz, alpha=0.55 if b == BUCKET_B1_CLEAN_ZTF else 0.25, c=BUCKET_COLORS[b], label=BUCKET_SHORT[b].replace("\n", " "), edgecolors="none")
    ax1.axvline(0.60, color="#7c3aed", linestyle="--", linewidth=0.9)
    ax1.axhline(1.50, color="#7c3aed", linestyle=":", linewidth=0.9)
    ax1.set_xlim(-0.02, 2.0)
    ax1.set_ylim(0.3, 3.0)
    ax1.set_xlabel("Gaia G-band Harmonic Ratio A1 / A2")
    ax1.set_ylabel("Gaia Double-Wave Chromaticity A2(BP) / A2(RP)")
    ax1.set_title("All-Sky Chromaticity & Single-Hump Diagnostics", fontsize=10.5, fontweight="bold")
    ax1.legend(fontsize=7.2, loc="upper right", framealpha=0.88)
    ax1.grid(alpha=0.25)

    # Right: NSS dynamical mass ratio / m2_lower vs glare ratio
    fr = pd.to_numeric(df["nss_f_ratio_eff_single"], errors="coerce")
    m2l = pd.to_numeric(df["nss_m2_lower"], errors="coerce")
    m_nss = np.isfinite(m2l) & np.isfinite(fr) & (fr > 0)
    if np.any(m_nss):
        for b in (BUCKET_B5_REFUTED_BLEND_SPURIOUS, BUCKET_B4_PULSATOR_ROTATOR_UNPHYS, BUCKET_B3_ECLIPSING_OR_LUMINOUS, BUCKET_B2_CLEAN_SOUTH_OR_BRIGHT, BUCKET_B1_CLEAN_ZTF):
            mm = m_nss & (df["final_bucket"] == b)
            if np.any(mm):
                ax2.scatter(m2l[mm], fr[mm], s=28, alpha=0.8, c=BUCKET_COLORS[b], label=BUCKET_SHORT[b].replace("\n", " "), edgecolors="#111827", linewidth=0.3)
        ax2.axhline(0.50, color="#dc2626", linestyle="--", linewidth=1.0, label="Glare veto F2/F1 = 0.5")
        ax2.axvline(1.40, color="#111827", linestyle=":", linewidth=0.9, label="M2,lower = 1.4 Msun")
        ax2.set_yscale("log")
        ax2.set_xlabel("NSS Dynamical Companion Mass Lower Limit m2_lower [Msun]")
        ax2.set_ylabel("Expected MS Flux Ratio F2,MS / F1")
        ax2.set_title(f"NSS Dynamical Mass & Glare Overlap (N={int(m_nss.sum())})", fontsize=10.5, fontweight="bold")
        ax2.legend(fontsize=7.2, loc="upper left", framealpha=0.88)
        ax2.grid(alpha=0.25)
    else:
        ax2.text(0.5, 0.5, "No finite NSS mass/glare pairs", ha="center", va="center", transform=ax2.transAxes)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig3_chromaticity_and_nss_glare_overlap.png", dpi=150)
    plt.close(fig)


def _plot_fig4(df: pd.DataFrame, js: dict[str, Any]) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.2), dpi=150)
    # Left: Sky distribution of B1/B2 clean candidates
    clean = df[df["final_bucket"].isin([BUCKET_B1_CLEAN_ZTF, BUCKET_B2_CLEAN_SOUTH_OR_BRIGHT])]
    ra = pd.to_numeric(clean["ra"], errors="coerce")
    dec = pd.to_numeric(clean["dec"], errors="coerce")
    b1_m = clean["final_bucket"] == BUCKET_B1_CLEAN_ZTF
    ax1.scatter(ra[~b1_m], dec[~b1_m], s=8, alpha=0.5, c="#38a169", label=f"B2 South/Bright/Low-ZTF (N={int((~b1_m).sum())})")
    ax1.scatter(ra[b1_m], dec[b1_m], s=14, alpha=0.85, c="#065f46", label=f"B1 ZTF-vetted (N={int(b1_m.sum())})")
    ax1.axhline(-28.0, color="#dc2626", linestyle="--", linewidth=0.9, label="ZTF dec = -28 deg")
    ax1.set_xlim(360, 0)
    ax1.set_ylim(-90, 90)
    ax1.set_xlabel("RA [deg]")
    ax1.set_ylabel("Dec [deg]")
    ax1.set_title("All-Sky Clean Ellipsoidal Compact Candidates", fontsize=10.5, fontweight="bold")
    ax1.legend(fontsize=8.0, loc="lower left", framealpha=0.9)
    ax1.grid(alpha=0.25)

    # Right: Blind VSX class breakdown stacked bar
    vb = js["vsx_group_breakdown"]
    grps = sorted(vb.keys(), key=lambda g: vb[g]["total"], reverse=True)
    if grps:
        x = np.arange(len(grps))
        b12 = np.array([vb[g]["in_b1_b2"] for g in grps])
        b3 = np.array([vb[g]["in_b3"] for g in grps])
        b4 = np.array([vb[g]["in_b4"] for g in grps])
        b5 = np.array([vb[g]["in_b5"] for g in grps])
        ax2.bar(x, b12, color="#1f9d55", label="B1+B2 targets")
        ax2.bar(x, b3, bottom=b12, color="#d97706", label="B3 Ecl./Lum.")
        ax2.bar(x, b4, bottom=b12 + b3, color="#7c3aed", label="B4 Puls./Rot./Unphys.")
        ax2.bar(x, b5, bottom=b12 + b3 + b4, color="#dc2626", label="B5 Refuted/Blend/Flat")
        ax2.set_xticks(x)
        ax2.set_xticklabels([g.replace("VSX_INDEP_", "") for g in grps], rotation=22, ha="right", fontsize=8.0)
        ax2.set_ylabel("Independent VSX matches")
        rej = js["blind_vsx_contam_rejection"]
        ax2.set_title(
            f"Blind VSX Contam. Rej.: {100*rej['all_sky_rate']:.1f}% all / {100*rej['isolated_rate']:.1f}% isolated / {100*rej['ztf_subset_rate']:.1f}% ZTF",
            fontsize=9.2, fontweight="bold",
        )
        ax2.legend(fontsize=7.8, loc="upper right", framealpha=0.9)
        ax2.grid(axis="y", alpha=0.25)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig4_sky_distribution_and_vsx_validation.png", dpi=150)
    plt.close(fig)


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    REP_DIR.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(
        MASTER_CSV,
        dtype={"source_id": str, "solution_id": str, "matched_dr3_sid": str, "brightest_halo_sid": str},
        keep_default_na=False, na_values=SAFE_NA_VALUES, low_memory=False,
    )
    js = json.loads(PHASE2_JSON.read_text(encoding="utf-8"))

    _plot_fig1(df, js)
    _plot_fig2(df)
    _plot_fig3(df)
    _plot_fig4(df, js)

    bcs = js["bucket_counts"]
    t25 = js["trap25_stats"]
    rej = js["blind_vsx_contam_rejection"]
    fu = js.get("followup_context_summary", {})
    tc = js["clean_tier_counts_b1_b2"]
    b1tc = js["b1_tier_counts"]

    # Build top-15 table safely without any `| nan |`.
    top_rows = []
    for h in js["top_highlights"]:
        vsx_s = f"{h['vsx_name']} ({h['vsx_type']})" if h.get("vsx_name") else "UNLISTED"
        b_short = "B1" if h["final_bucket"] == BUCKET_B1_CLEAN_ZTF else "B2"
        top_rows.append(
            f"| `{h['source_id']}` | {b_short} | `{h['compact_tier']}` | {_fmt(h['phot_g_mean_mag'], '.2f')} | "
            f"{_fmt(h['period_d'], '.4f')} | {_fmt(h['q_med'], '.2f')} | {_fmt(h['q_3sig'], '.2f')} | "
            f"{_fmt(h['gaia_a2_g'], '.3f')} | {h['n_ztf_tot']} | {h['host_type']} | {vsx_s} |"
        )
    top_tbl = "\n".join(top_rows)

    vsx_rows = []
    for grp, gd in sorted(js["vsx_group_breakdown"].items(), key=lambda kv: kv[1]["total"], reverse=True):
        vsx_rows.append(f"| `{grp}` | {gd['total']} | {gd['in_b1_b2']} | {gd['in_b3']} | {gd['in_b4']} | {gd['in_b5']} |")
    vsx_tbl = "\n".join(vsx_rows) if vsx_rows else "| `NONE` | 0 | 0 | 0 | 0 | 0 |"

    ell_info = js["vsx_group_breakdown"].get("VSX_INDEP_ELL", {"total": 0, "in_b1_b2": 0, "in_b3": 0, "in_b4": 0, "in_b5": 0})

    report_txt = f"""# Color #25 — All-Sky Audit of Gaia DR4 `vari_compact_companion` (`v1.0`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))
**License:** Code (`MIT`) · Catalogs, report & figures (`CC-BY 4.0`)

## Executive Summary (EN)

We audited **100% of `gaiadr4.vari_compact_companion` (`N = {js['n_total']:,}` unique all-sky sources)** — a virtually fresh Gaia DR4 sample (`120 / 6,224 = 1.93%` linked to DR3 Color #11 by nearest DR3 neighbour, including `117` with unchanged IDs) — combining 27 Gaia DR4 companion tables (incl. `nss_two_body_orbit`, `nss_masses`, `vari_eclipsing_binary`, `vari_rad_vel_statistics`, `gaia_source` RVS transits/errors, `rvs_two_body_orbit`, and `spurious_signal`), `<=30"` Gaia DR3 neighbor halos, AllWISE, 10.5-yr NEOWISE-R (`{t25['n_ir_vetted']:,}` un-saturated IR-vetted), unclipped dual-band ZTF DR photometry (`{js['n_ztf_analyzed_ge30']:,}` analyzed with `n >= 30`, `{js['ztf_download_errors']}` download errors, `HMJD_UTC -> BJD_TDB`), Roche-lobe overflow & Morris-Naftilan tidal amplitude ceilings, and post-selection validation against AAVSO VSX (`{js['vsx_independent_total']:,}` independent matches) and OGLE-IV OCVS (`{t25.get('n_ogle_all_6224_matches', 0):,}` PM-propagated matches).

- **Blind 5-bucket classification (zero VSX / OGLE leakage):**
  - `B1` (`{BUCKET_B1_CLEAN_ZTF}`): **{bcs[BUCKET_B1_CLEAN_ZTF]:,}** (`{100*bcs[BUCKET_B1_CLEAN_ZTF]/js['n_total']:.2f}%`; Tier 1A `{b1tc[TIER_1A]}`, Tier 1B `{b1tc[TIER_1B]}`, Tier 1C `{b1tc[TIER_1C]}`)
  - `B2` (`{BUCKET_B2_CLEAN_SOUTH_OR_BRIGHT}`): **{bcs[BUCKET_B2_CLEAN_SOUTH_OR_BRIGHT]:,}** (`{100*bcs[BUCKET_B2_CLEAN_SOUTH_OR_BRIGHT]/js['n_total']:.2f}%`; strictly South/bright/low-ZTF: `{fu.get('n_b2_ztf_zero', 0)}` zero ZTF, `{fu.get('n_b2_ztf_1_29', 0)}` with `1–29` ZTF pts, `{fu.get('n_b2_ztf_ge30', 0)}` with `>=30` inconclusive ZTF pts)
  - `B3` (`{BUCKET_B3_ECLIPSING_OR_LUMINOUS}`): **{bcs[BUCKET_B3_ECLIPSING_OR_LUMINOUS]:,}** (`{100*bcs[BUCKET_B3_ECLIPSING_OR_LUMINOUS]/js['n_total']:.1f}%`)
  - `B4` (`{BUCKET_B4_PULSATOR_ROTATOR_UNPHYS}`): **{bcs[BUCKET_B4_PULSATOR_ROTATOR_UNPHYS]:,}** (`{100*bcs[BUCKET_B4_PULSATOR_ROTATOR_UNPHYS]/js['n_total']:.1f}%`)
  - `B5` (`{BUCKET_B5_REFUTED_BLEND_SPURIOUS}`): **{bcs[BUCKET_B5_REFUTED_BLEND_SPURIOUS]:,}** (`{100*bcs[BUCKET_B5_REFUTED_BLEND_SPURIOUS]/js['n_total']:.1f}%`)
- **Detached RV follow-up candidates (`B1 + B2`):** **{js['clean_b1_b2_total']:,}** (**{js['clean_b1_b2_unlisted_vsx']:,}** unlisted in independent VSX; Tier 1A `{tc[TIER_1A]}`, Tier 1B `{tc[TIER_1B]}`, Tier 1C `{tc[TIER_1C]}`).
- **Blind VSX contaminant rejection (`EW/EA/EB` + pulsators + rotators/LPV):**
  - All-sky: **`{rej['all_sky_rejected']:,} / {rej['all_sky_total']:,}` (`{100*rej['all_sky_rate']:.2f}%`, 95% Wilson CI `{100*rej['all_sky_wilson95_low']:.1f}%–{100*rej['all_sky_wilson95_high']:.1f}%`)**
  - Isolated stars (`CLEAN_ISOLATED`, excluding angular `<=30"` halo blends): **`{rej['isolated_rejected']:,} / {rej['isolated_total']:,}` (`{100*rej['isolated_rate']:.2f}%`, 95% Wilson CI `{100*rej['isolated_wilson95_low']:.1f}%–{100*rej['isolated_wilson95_high']:.1f}%`)**
  - ZTF-analyzed subset (`n >= 30`): **`{rej['ztf_subset_rejected']:,} / {rej['ztf_subset_total']:,}` (`{100*rej['ztf_subset_rate']:.2f}%`, 95% Wilson CI `{100*rej['ztf_subset_wilson95_low']:.1f}%–{100*rej['ztf_subset_wilson95_high']:.1f}%`)**
- **Trade-off & physical caveats:**
  - The `<=30"` halo veto also rejects crowded VSX `ELL` systems (`{ell_info['in_b5']}/{ell_info['total']}` in `B5`), and the Roche-lobe overflow veto (`R1/RL1 > 1.05` at `parallax_snr >= 5`) intentionally removes low-inclination luminous MS+MS contact binaries whose composite `2x` flux inflates single-star radii above `RL1`, leaving `{ell_info['in_b1_b2']}/{ell_info['total']}` VSX `ELL` systems in `B1+B2`.
  - **Sinusoidal `2 x P_rot` degeneracy (`HALF_0P5X`):** A true ellipsoidal double wave at orbital period `P_orb` has its dominant single-sinusoid Lomb–Scargle peak at `P_orb / 2` (`HALF_0P5X`), which is photometrically degenerate with a single-wave spotted rotator or RRc pulsator folded by Gaia at `2 x P_real`. While flat-RVS, tidal-ceiling, chromaticity, and drift vetoes remove most interlopers, spectroscopic RV follow-up remains essential to confirm a dark compact companion.
  - Priority tiers (`Tier 1A/1B/1C`) rank a photometric minimum mass-ratio proxy (`q_3sigma`) and do not imply dynamical confirmation. For `nss_resolved_pair`, the nearest secondary is selected deterministically and separation is converted from `mas` to `arcsec`.

## Reproducible Post-Selection Follow-up Context (`c025_followup_context.csv`)

`data/processed/c025_followup_context.csv` is generated reproducibly by `step1_fetch_and_sweep.py` (Stage 3C) and `step2_classify_and_vet.py` using unified schema columns (`source_id`, `matched_dr3_sid`, `final_bucket`, `compact_tier`, ...). **Zero fields in this table enter the blind classifier.**

- **OGLE-IV OCVS cross-match:** All 6,224 Gaia DR4 coordinates are propagated with proper motion from `2017.5 -> J2000` and matched against [Soszyński et al. (2026)](https://arxiv.org/abs/2611.25024) Galactic Bulge and Disk catalogs ([blg](https://sirius.astrouw.edu.pl/ogle/ogle4/OCVS/blg/ecl/), [gd](https://sirius.astrouw.edu.pl/ogle/ogle4/OCVS/gd/ecl/)) within `sep <= 0.5"` and `|P_Gaia / P_OGLE - 1| <= 0.02` (`{t25.get('n_ogle_all_6224_matches', 0):,}` total matches across all `6,224` rows).
- **Selected `B1 + B2` targets (`N = {fu.get('n_targets', 0):,}`):** `{fu.get('n_ogle_matched', 0)}` have PM-propagated OGLE matches (`{fu.get('n_ogle_ell', 0)}` `ELL`, `{fu.get('n_ogle_c', 0)}` contact `C`, `{fu.get('n_ogle_nc', 0)}` non-contact `NC`; `B1`: `{fu.get('n_b1_ogle_ell', 0)}` `ELL` / `{fu.get('n_b1_ogle_eclipsing', 0)}` ecl.; `B2`: `{fu.get('n_b2_ogle_ell', 0)}` `ELL` / `{fu.get('n_b2_ogle_eclipsing', 0)}` ecl.), `{fu.get('n_vsx_conflict', 0)}` carry conflicting independent VSX labels, and `{fu.get('n_followup_flagged', 0)}` carry `followup_flag = True` (union of `vsx_conflict` and `ogle_eclipsing`, with `{fu.get('n_both_vsx_and_ogle_ecl', 0)}` in both).

## Trap #25 Empirical Findings (Gaia DR4 `vari_compact_companion`)

1. **Exact 3-harmonic tuple ordering verified (`100.00%`):** across all `6,224` rows, `|a2s| < 1e-10` in `{100*t25['gaia_a2s_zero_fraction_g']:.2f}%` of G-band entries, consistent with `(a1c, a2c, a3c, a1s, a2s, a3s)` with `t0` locked to the ellipsoidal double wave.
2. **Massive `vari_eclipsing_binary`, `nss_two_body_orbit` `EclipsingBinary` & Roche-lobe overflow contamination:** **`{t25['n_in_vari_eb']:,}`** rows overlap `gaiadr4.vari_eclipsing_binary`, **`{t25['n_in_nss_eclipsing_binary']:,}`** carry NSS `EclipsingBinary` solutions, and **`{t25.get('n_roche_lobe_overflow', 0):,}`** stars with `parallax_snr >= 5` overflow their Roche lobe (`R1 / RL1 > 1.05`, characteristic of contact W UMa binaries). Gaia DR4 eclipse vetoes are never bypassed by ZTF 4-harmonic smoothness.
3. **Active flat-RVS refutations (`gaia_source` + `vari_rad_vel_statistics`):** `gaiadr4.vari_rad_vel_statistics` only contains RV-variable stars (`p1 = 70.9 km/s`), so flat-RV checks must query `gaiadr4.gaia_source` (`rv_nb_transits >= 6`, `radial_velocity_error <= 10 km/s`, `radial_velocity_error < 0.15 * 2K1(i=30 deg)`). This actively refutes **`{t25['n_rvs_flat_refutes_compact']:,}`** close-compact claims (`{t25.get('n_rvs_gaia_source_flat', 0):,}` via `gaia_source`).
4. **Unphysical tidal amplitudes (all non-degenerate hosts):** removing the arbitrary `R1/RL1 < 0.25` cap and covering both main-sequence and giant/subgiant hosts (`parallax_snr >= 5`, `A2_g >= 0.025 mag`, `A2_g > 3 * A2_max_tidal`) catches **`{t25['n_unphysical_tidal_amplitude']:,}`** physically impossible ellipsoidal claims.
5. **Other automated vetoes & rescues:** **`{t25['n_orphans_rescued']}`** orphans rescued from `all_source_*`, **`{t25['n_holl23_spurious']:,}`** Holl+23 astrometric + photometric (`phot_g_scanangle_sig24 >= 5`: `{t25.get('n_phot_g_scanangle_spurious', 0):,}`) scan-angle artifacts, **`{t25['n_halo_flagged']:,}`** `<=30"` Gaia DR3 blend/halo rejections, **`{t25.get('n_ztf_irregular_moved_b5', 0):,}`** well-observed (`n >= 30`) inconclusive ZTF curves routed out of `B2` into `B5`, **`{t25['n_ztf_bls_narrow_eclipse']:,}`** residual-BLS narrow eclipses, **`{t25['n_in_nss_masses']:,}`** `nss_masses` (`{t25['n_in_nss_masses_m2_ge_1p2']}` with `m2_lower >= 1.2 M_sun`, `{t25['n_nss_glare_or_fluxratio_vetoed']}` glare/flux-ratio vetoed), and **`{t25['n_wide_bound_le_1x_vesc']:,}`** bound (`<=1x v_esc`) / **`{t25['n_wide_marginal_1_2x_vesc']:,}`** marginal (`1–2x v_esc`) wide companions using best-tier selection and realistic `m1_est_msun`.

## Figures

![5-Bucket & Trap #25](../figures/fig1_dr4_vcc_5bucket_and_trap25.png)
![Period vs q_3sigma & Tidal Ceiling](../figures/fig2_period_vs_q3sigma_and_tidal_limit.png)
![Chromaticity & NSS Glare Overlap](../figures/fig3_chromaticity_and_nss_glare_overlap.png)
![Sky Distribution & VSX Validation](../figures/fig4_sky_distribution_and_vsx_validation.png)

## Top 15 Detached Targets (`B1` prioritized by `q_3sigma`)

| `source_id` | B | Tier | `G` | `P [d]` | `mod_min_mass_ratio` | `q_3sigma` | `A2_g` | `n_ZTF` | Host | VSX |
|---|---|---|---:|---:|---:|---:|---:|---:|---|---|
{top_tbl}

## Post-Blind Independent VSX Class Breakdown

| VSX Group | Total | B1+B2 | B3 | B4 | B5 |
|---|---:|---:|---:|---:|---:|
{vsx_tbl}

---

## Resumen en Español (ES)

Auditoría del **100 % de `gaiadr4.vari_compact_companion` (`N = {js['n_total']:,}` fuentes únicas all-sky)** — una muestra prácticamente nueva respecto a DR3 Color #11 (`120 / 6,224 = 1,93 %` por enlace DR3 más cercano, `117` con ID sin cambio). Combinamos 27 tablas compañeras de Gaia DR4 (incluyendo `rv_nb_transits`/`radial_velocity_error` de `gaia_source` y `phot_g_scanangle_sig24` de `spurious_signal`), halos/vecinas Gaia DR3 `<= 30"`, AllWISE, NEOWISE-R (`{t25['n_ir_vetted']:,}` con fotometría IR no saturada), curvas ZTF DR sin recortar (`{js['n_ztf_analyzed_ge30']:,}` con `n >= 30`, `{js['ztf_download_errors']}` errores, convertidas a `BJD_TDB`), límites físicos de lóbulo de Roche (`R₁/RL₁ <= 1.05`) y marea de Morris-Naftilan, y validación externa post-ciega contra AAVSO VSX (`{js['vsx_independent_total']:,}` coincidencias) y OGLE-IV OCVS con propagación de movimiento propio `2017.5 -> J2000` (`{t25.get('n_ogle_all_6224_matches', 0):,}` coincidencias).

- **Rechazo ciego de contaminantes VSX:** **`{rej['all_sky_rejected']:,}/{rej['all_sky_total']:,}` (`{100*rej['all_sky_rate']:.1f}%`)** all-sky · **`{rej['isolated_rejected']:,}/{rej['isolated_total']:,}` (`{100*rej['isolated_rate']:.1f}%`)** en estrellas aisladas (`CLEAN_ISOLATED`, sin halos) · **`{rej['ztf_subset_rejected']:,}/{rej['ztf_subset_total']:,}` (`{100*rej['ztf_subset_rate']:.1f}%`)** en el subconjunto ZTF.
- **Candidatas separadas para seguimiento RV (`B1+B2`):** **`{js['clean_b1_b2_total']:,}`** (`{bcs[BUCKET_B1_CLEAN_ZTF]:,}` en `B1` validadas en ZTF y `{bcs[BUCKET_B2_CLEAN_SOUTH_OR_BRIGHT]:,}` en `B2` estrictamente Sur/brillantes/`<30` épocas ZTF; `{js['clean_b1_b2_unlisted_vsx']:,}` no listadas en VSX independiente). En el suplemento reproducible [`c025_followup_context.csv`](../data/processed/c025_followup_context.csv), `{fu.get('n_ogle_matched', 0)}` coinciden con OGLE (`{fu.get('n_ogle_ell', 0)}` `ELL`, `{fu.get('n_ogle_c', 0)}` `C`, `{fu.get('n_ogle_nc', 0)}` `NC`) y `{fu.get('n_followup_flagged', 0)}` llevan aviso de revisión (`followup_flag`).
- **Trampa #25:** `{t25['n_in_vari_eb']:,}` solapan con `vari_eclipsing_binary`, `{t25.get('n_roche_lobe_overflow', 0):,}` desbordan el lóbulo de Roche (`R₁/RL₁ > 1.05`), `{t25['n_unphysical_tidal_amplitude']:,}` superan el límite físico de marea `> 3×`, `{t25['n_rvs_flat_refutes_compact']:,}` quedan refutadas por RVS plano (`{t25.get('n_rvs_gaia_source_flat', 0):,}` desde `gaia_source`), `{t25['n_holl23_spurious']:,}` por señal espuria de barrido (astrométrica + fotométrica) y `{t25['n_orphans_rescued']}` huérfanas fueron rescatadas de `all_source_*`.
"""
    REPORT_MD.write_text(report_txt, encoding="utf-8")

    # Standalone README.md (opens with clear Color #25 overview; no escaping `](../` links!).
    readme_txt = f"""# Color #25 — Gaia DR4 Compact Companion Candidates Audit (`vari_compact_companion`, `v1.0`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))  
**License:** Code (`src/`, `tests/`) under **MIT** · Catalogs, report & figures under **CC-BY 4.0**

Complete all-sky, zero-VSX/OGLE-leakage multi-survey audit of **all `{js['n_total']:,}` unique sources** in `gaiadr4.vari_compact_companion` (`120 / 6,224 = 1.93%` linked to DR3 Color #11 by nearest DR3 neighbour, including `117` with unchanged IDs), integrating 27 Gaia DR4 companion tables, `gaia_source` flat-RV transits/errors, astrometric + photometric `spurious_signal`, `<=30"` Gaia DR3 neighbor halos & best-tier wide-companion kinematics, AllWISE, 10.5-yr NEOWISE-R (`{t25['n_ir_vetted']:,}` IR-vetted), unclipped dual-band ZTF DR curves (`{js['n_ztf_analyzed_ge30']:,}` analyzed, `{js['ztf_download_errors']}` errors, `HMJD_UTC -> BJD_TDB`), Roche-lobe overflow & Morris-Naftilan tidal amplitude limits, and reproducible post-selection AAVSO VSX & PM-propagated OGLE-IV OCVS validation.

![Color #25 5-bucket and Trap #25 forensics](figures/fig1_dr4_vcc_5bucket_and_trap25.png)

## 5-Bucket Counts (`N = {js['n_total']:,}`)

| Final Bucket | Count | % |
|---|---:|---:|
| `{BUCKET_B1_CLEAN_ZTF}` | **{bcs[BUCKET_B1_CLEAN_ZTF]:,}** | {100*bcs[BUCKET_B1_CLEAN_ZTF]/js['n_total']:.2f}% |
| `{BUCKET_B2_CLEAN_SOUTH_OR_BRIGHT}` | **{bcs[BUCKET_B2_CLEAN_SOUTH_OR_BRIGHT]:,}** | {100*bcs[BUCKET_B2_CLEAN_SOUTH_OR_BRIGHT]/js['n_total']:.2f}% |
| `{BUCKET_B3_ECLIPSING_OR_LUMINOUS}` | **{bcs[BUCKET_B3_ECLIPSING_OR_LUMINOUS]:,}** | {100*bcs[BUCKET_B3_ECLIPSING_OR_LUMINOUS]/js['n_total']:.1f}% |
| `{BUCKET_B4_PULSATOR_ROTATOR_UNPHYS}` | **{bcs[BUCKET_B4_PULSATOR_ROTATOR_UNPHYS]:,}** | {100*bcs[BUCKET_B4_PULSATOR_ROTATOR_UNPHYS]/js['n_total']:.1f}% |
| `{BUCKET_B5_REFUTED_BLEND_SPURIOUS}` | **{bcs[BUCKET_B5_REFUTED_BLEND_SPURIOUS]:,}** | {100*bcs[BUCKET_B5_REFUTED_BLEND_SPURIOUS]/js['n_total']:.1f}% |

- **Blind VSX contaminant rejection:** `{rej['all_sky_rejected']:,}/{rej['all_sky_total']:,} ({100*rej['all_sky_rate']:.1f}%)` all-sky · `{rej['isolated_rejected']:,}/{rej['isolated_total']:,} ({100*rej['isolated_rate']:.1f}%)` isolated (`CLEAN_ISOLATED`) · `{rej['ztf_subset_rejected']:,}/{rej['ztf_subset_total']:,} ({100*rej['ztf_subset_rate']:.1f}%)` ZTF subset
- **Detached RV follow-up candidates (`B1+B2`):** `{js['clean_b1_b2_total']:,}` (`{js['clean_b1_b2_unlisted_vsx']:,}` unlisted in independent VSX; `B2` strictly South/bright/`<30` ZTF epochs: `{fu.get('n_b2_ztf_zero', 0)}` zero ZTF, `{fu.get('n_b2_ztf_1_29', 0)}` with `1–29` ZTF epochs, `0` inconclusive `>=30` curves)
- **Trap #25 highlights:** `{t25['n_orphans_rescued']}` orphans rescued · `{t25['n_in_vari_eb']:,}` `vari_eclipsing_binary` · `{t25.get('n_roche_lobe_overflow', 0):,}` Roche overflow (`R1/RL1 > 1.05`) · `{t25['n_in_nss_eclipsing_binary']:,}` NSS `EclipsingBinary` · `{t25['n_unphysical_tidal_amplitude']:,}` unphysical tidal amps (`>3x`) · `{t25['n_rvs_flat_refutes_compact']:,}` flat-RVS refutations · `{t25['n_holl23_spurious']:,}` Holl+23/photometric scan-angle flags · `{t25['n_wide_bound_le_1x_vesc']:,}` bound / `{t25['n_wide_marginal_1_2x_vesc']:,}` marginal wide companions · `{t25['n_in_nss_masses']:,}` `nss_masses` (`{t25['n_in_nss_masses_m2_ge_1p2']}` `m2_lower >= 1.2 Msun`)

## Post-Selection Follow-Up Context (`c025_followup_context.csv`)

Generated reproducibly by `src/step1_fetch_and_sweep.py` and `src/step2_classify_and_vet.py` with unified columns (`source_id`, `matched_dr3_sid`, `final_bucket`, `compact_tier`, `vsx_conflict`, `ogle_id`, `ogle_subtype`, `ogle_sep_arcsec`, `ogle_period_d`, `ogle_eclipsing`, `followup_flag`, `radius_gt_rl`, `tidal_ratio_gt_3`). Uses proper-motion propagation (`2017.5 -> J2000`, `sep <= 0.5"`, `|P_Gaia/P_OGLE - 1| <= 0.02`) against [Soszyński et al. (2026)](https://arxiv.org/abs/2611.25024) OGLE-IV OCVS ([bulge](https://sirius.astrouw.edu.pl/ogle/ogle4/OCVS/blg/ecl/) and [disk](https://sirius.astrouw.edu.pl/ogle/ogle4/OCVS/gd/ecl/)). Across the `{fu.get('n_targets', 0):,}` `B1+B2` targets, `{fu.get('n_ogle_matched', 0)}` match OGLE (`{fu.get('n_ogle_ell', 0)}` `ELL`, `{fu.get('n_ogle_c', 0)}` `C`, `{fu.get('n_ogle_nc', 0)}` `NC`), `{fu.get('n_vsx_conflict', 0)}` carry conflicting independent VSX labels, and `{fu.get('n_followup_flagged', 0)}` are marked `followup_flag = True` for spectroscopic review. Priority tiers rank a photometric mass-ratio proxy (`q_3sigma`) and do not imply dynamical confirmation; for `nss_resolved_pair`, the nearest secondary is selected with separation in arcseconds.

- **Full bilingual report:** [`reports/c025_final_report.md`](reports/c025_final_report.md)
- **Offline unit tests:** `pytest c025_dr4_compact_companions/tests -q`
"""
    README_MD.write_text(readme_txt, encoding="utf-8")
    print("[Phase 3] Generated 4 figures, bilingual final report, and README.md")


if __name__ == "__main__":
    main()
