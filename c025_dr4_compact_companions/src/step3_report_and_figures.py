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
    BUCKET_B2_CLEAN_SOUTH_OR_BRIGHT: "B2 Targets\n(no ZTF support)",
    BUCKET_B3_ECLIPSING_OR_LUMINOUS: "B3 Eclipsing/\nLuminous",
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
        "nss EclipsingBinary",
        "Halo/blend <=30\"",
        "Unphys. tidal amp",
        "RVS flat refutes",
        "ZTF BLS narrow ecl.",
        "ZTF 2x P doubled",
        "NSS dynamical orbit",
    ]
    t_vals = [
        t25["n_in_vari_eb"],
        t25["n_in_nss_eclipsing_binary"],
        t25["n_halo_flagged"],
        t25["n_unphysical_tidal_amplitude"],
        t25["n_rvs_flat_refutes_compact"],
        t25["n_ztf_bls_narrow_eclipse"],
        t25["n_ztf_period_doubled"],
        t25["n_in_nss_dynamical"],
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

    # Right: Observed A2_g vs tidal ceiling A2_max_tidal
    a2max = pd.to_numeric(df["a2_max_tidal_mag"], errors="coerce")
    ok = np.isfinite(a2) & np.isfinite(a2max) & (a2 > 1e-4) & (a2max > 1e-5)
    unp = ok & df["unphysical_tidal_amplitude"].astype(bool)
    ok_n = ok & (~unp)
    ax2.scatter(a2max[ok_n], a2[ok_n], s=7, alpha=0.28, c="#64748b", label="Physically allowed / low plx SNR")
    ax2.scatter(a2max[unp], a2[unp], s=18, alpha=0.85, c="#7c3aed", label=f"Unphysical tidal amp (N={int(unp.sum())})")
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
    ax2.legend(fontsize=7.5, loc="lower right", framealpha=0.88)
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
    ax1.scatter(ra[~b1_m], dec[~b1_m], s=8, alpha=0.5, c="#38a169", label=f"B2 without ZTF confirmation (N={int((~b1_m).sum())})")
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
            f"Blind VSX Validation (Contam. Rej.: {100*rej['all_sky_rate']:.1f}% all / {100*rej['ztf_subset_rate']:.1f}% ZTF)",
            fontsize=10.0, fontweight="bold",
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

    report_txt = f"""# Color #25 — All-Sky Audit of Gaia DR4 `vari_compact_companion` (`v1.0`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))
**License:** Code (`MIT`) · Catalogs, report & figures (`CC-BY 4.0`)

## Executive Summary (EN)

We audited **100% of `gaiadr4.vari_compact_companion` (`N = {js['n_total']:,}` unique all-sky sources)** — a virtually fresh Gaia DR4 sample (`120 / 6,224 = 1.93%` linked to DR3 Color #11 by nearest DR3 neighbour, including 117 with unchanged IDs) — combining 27 Gaia DR4 companion tables (incl. `nss_two_body_orbit`, `nss_masses`, `vari_eclipsing_binary`, `vari_rad_vel_statistics`, `rvs_two_body_orbit`, and `spurious_signal`), `<=30"` Gaia DR3 neighbor halos, AllWISE, 10.5-yr NEOWISE-R (`{t25['n_ir_vetted']:,}` un-saturated IR-vetted), unclipped dual-band ZTF DR photometry (`{js['n_ztf_analyzed_ge30']:,}` analyzed with `n >= 30`, `{js['ztf_download_errors']}` download errors, `HMJD_UTC -> BJD_TDB`), and a post-selection comparison with AAVSO VSX (`{js['vsx_independent_total']:,}` matches).

- **Blind 5-bucket classification (zero VSX leakage):**
  - `B1` (`{BUCKET_B1_CLEAN_ZTF}`): **{bcs[BUCKET_B1_CLEAN_ZTF]:,}** (`{100*bcs[BUCKET_B1_CLEAN_ZTF]/js['n_total']:.1f}%`; Tier 1A `{b1tc[TIER_1A]}`, Tier 1B `{b1tc[TIER_1B]}`, Tier 1C `{b1tc[TIER_1C]}`)
  - `B2` (`{BUCKET_B2_CLEAN_SOUTH_OR_BRIGHT}`): **{bcs[BUCKET_B2_CLEAN_SOUTH_OR_BRIGHT]:,}** (`{100*bcs[BUCKET_B2_CLEAN_SOUTH_OR_BRIGHT]/js['n_total']:.1f}%`)
  - `B3` (`{BUCKET_B3_ECLIPSING_OR_LUMINOUS}`): **{bcs[BUCKET_B3_ECLIPSING_OR_LUMINOUS]:,}** (`{100*bcs[BUCKET_B3_ECLIPSING_OR_LUMINOUS]/js['n_total']:.1f}%`)
  - `B4` (`{BUCKET_B4_PULSATOR_ROTATOR_UNPHYS}`): **{bcs[BUCKET_B4_PULSATOR_ROTATOR_UNPHYS]:,}** (`{100*bcs[BUCKET_B4_PULSATOR_ROTATOR_UNPHYS]/js['n_total']:.1f}%`)
  - `B5` (`{BUCKET_B5_REFUTED_BLEND_SPURIOUS}`): **{bcs[BUCKET_B5_REFUTED_BLEND_SPURIOUS]:,}** (`{100*bcs[BUCKET_B5_REFUTED_BLEND_SPURIOUS]/js['n_total']:.1f}%`)
- **RV follow-up candidates (`B1 + B2`):** **{js['clean_b1_b2_total']:,}** (**{js['clean_b1_b2_unlisted_vsx']:,}** unlisted in independent VSX; Tier 1A `{tc[TIER_1A]}`, Tier 1B `{tc[TIER_1B]}`, Tier 1C `{tc[TIER_1C]}`).
- **Blind VSX contaminant rejection (`EW/EA/EB` + pulsators + rotators/LPV):**
  - All-sky: **`{rej['all_sky_rejected']:,} / {rej['all_sky_total']:,}` (`{100*rej['all_sky_rate']:.2f}%`, 95% Wilson CI `{100*rej['all_sky_wilson95_low']:.1f}%–{100*rej['all_sky_wilson95_high']:.1f}%`)**
  - ZTF-analyzed subset (`n >= 30`): **`{rej['ztf_subset_rejected']:,} / {rej['ztf_subset_total']:,}` (`{100*rej['ztf_subset_rate']:.2f}%`, 95% Wilson CI `{100*rej['ztf_subset_wilson95_low']:.1f}%–{100*rej['ztf_subset_wilson95_high']:.1f}%`)**

**Scope of v1.0.** B2 includes 532 targets with zero ZTF points, 16 with 1–29 and 144 with at least 30 but inconclusive morphology. Rejection measures recovery of comparison labels. Of 822 targets, 226 have conflicting VSX labels, 446 have a Gaia-auto match and 119 have no VSX match. The tier ranks a photometric proxy. No dynamical confirmation is implied. The nearest resolved pair is selected by angular distance and separation is converted from mas to arcsec. The all-sky DR3 parent table has 365 links, including the 120 in the restricted Color #11 sample.

## Follow-up context for v1.0

`data/processed/c025_followup_context.csv` is a frozen post-selection supplement keyed by DR4 `source_id` (read identifiers as strings). The first four columns link DR4, DR3, bucket and tier. No flags in the supplement enter classification.

The catalogue comparison uses the unpropagated DR4 coordinates, spherical separation at most 0.5 arcsec and absolute fractional period difference at most 0.02 relative to OGLE. All 388 matches are unique and meet 0.001 as well. The four OGLE fields record identifier, subtype, offset and period. Blank entries mean no match at these cuts. `ogle_eclipsing` flags C (contact, 281) and NC (non-contact, 34). ELL (73) describes ellipsoidal variability. OGLE coverage varies strongly by sky position.

`vsx_conflict` marks the 226 conflicting VSX labels in the selected sample used for the rejection statistic. `followup_flag` is the union with OGLE C/NC (470 sources including 71 in both sets). These labels guide follow-up. Purity remains unknown. `radius_gt_rl` and `tidal_ratio_gt_3` are separate checks on the adopted model, with R1/RL1 above 1 and observed amplitude above three times the C025 reference respectively.

Data from [Soszyński et al. 2026](https://arxiv.org/abs/2611.25024), OGLE Collection of Variable Stars [bulge](https://sirius.astrouw.edu.pl/ogle/ogle4/OCVS/blg/ecl/) and [disk](https://sirius.astrouw.edu.pl/ogle/ogle4/OCVS/gd/ecl/), ident.dat, ecl.dat and ell.dat retrieved 2026-12-30. This snapshot should be regenerated if the selection or comparison catalogues change.

## Trap #25 Empirical Findings (Gaia DR4 `vari_compact_companion`)

1. **Exact 3-harmonic tuple ordering verified (`100.00%`):** across all `6,224` rows, `|a2s| < 1e-10` in `{100*t25['gaia_a2s_zero_fraction_g']:.2f}%` of G-band entries, consistent with `(a1c, a2c, a3c, a1s, a2s, a3s)` with `t0` locked to the ellipsoidal double wave.
2. **Massive `vari_eclipsing_binary` & `nss_two_body_orbit` `EclipsingBinary` overlap:** **`{t25['n_in_vari_eb']:,}`** rows appear in `gaiadr4.vari_eclipsing_binary` and **`{t25['n_in_nss_eclipsing_binary']:,}`** carry photometric `EclipsingBinary` NSS solutions (vs. `{t25['n_in_nss_dynamical']:,}` dynamical orbits, `{t25['n_in_nss_masses']:,}` `nss_masses` rows, `{t25['n_in_nss_masses_m2_ge_1p2']:,}` with `m2_lower >= 1.2 M_sun`, and `{t25['n_nss_glare_or_fluxratio_vetoed']:,}` glare/flux-ratio vetoed).
3. **Orphans rescued:** **`{t25['n_orphans_rescued']}`** sources absent from `gaiadr4.gaia_source` recovered from `all_source_astrometry` + `all_source_photometry`.
4. **Unphysical long-period MS tidal amplitudes:** **`{t25['n_unphysical_tidal_amplitude']:,}`** well-measured MS stars (`plx SNR >= 5`, `P > 3 d`, `R1/RL1 < 0.25`) exceed `3x` the generous radiative Morris-Naftilan tidal ceiling (`alpha = 2.0`).
5. **Other automated vetoes:** **`{t25['n_rvs_flat_refutes_compact']:,}`** flat-RVS refutations, **`{t25['n_holl23_spurious']:,}`** Holl+23 scan-angle spurious flags, **`{t25['n_halo_flagged']:,}`** `<=30"` Gaia DR3 blend/halo rejections, **`{t25['n_ztf_bls_narrow_eclipse']:,}`** residual-BLS narrow eclipses, **`{t25['n_ztf_period_doubled']:,}`** ZTF `2x` period doublings, and **`{t25['n_wide_bound_le_1x_vesc']:,}`** bound (`<=1x v_esc`) / **`{t25['n_wide_marginal_1_2x_vesc']:,}`** marginal (`1–2x v_esc`) wide companions.

## Figures

![5-Bucket & Trap #25](../figures/fig1_dr4_vcc_5bucket_and_trap25.png)
![Period vs q_3sigma & Tidal Ceiling](../figures/fig2_period_vs_q3sigma_and_tidal_limit.png)
![Chromaticity & NSS Glare Overlap](../figures/fig3_chromaticity_and_nss_glare_overlap.png)
![Sky Distribution & VSX Validation](../figures/fig4_sky_distribution_and_vsx_validation.png)

## First 15 B1 targets before external checks (`B1` prioritized by `q_3sigma`)

| `source_id` | B | Tier | `G` | `P [d]` | `mod_min_mass_ratio` | `q_3sigma` | `A2_g` | `n_ZTF` | Host | VSX |
|---|---|---|---:|---:|---:|---:|---:|---:|---|---|
{top_tbl}

## Post-Blind Independent VSX Class Breakdown

| VSX Group | Total | B1+B2 | B3 | B4 | B5 |
|---|---:|---:|---:|---:|---:|
{vsx_tbl}

---

## Resumen en Español (ES)

El suplemento `data/processed/c025_followup_context.csv` conserva la selección ciega. De los 822 objetivos, 315 coinciden con eclipsantes OGLE y 226 tienen etiquetas VSX discordantes. Hay 71 casos comunes y 470 con algún aviso. Los avisos orientan la revisión espectroscópica. El 88,6 % mide el rechazo de las etiquetas de comparación. B2 incluye 144 curvas inconcluyentes con al menos 30 puntos. La prioridad depende de una estimación fotométrica de razón de masas. Ninguna prioridad confirma la presencia de una compañera compacta.

Auditoría del **100 % de `gaiadr4.vari_compact_companion` (`N = {js['n_total']:,}` fuentes únicas all-sky)** — una muestra prácticamente nueva respecto a DR3 Color #11 (`120 / 6,224 = 1,93 %` por la correspondencia DR3 más cercana, de las que 117 conservan ID). Cruzamos 27 tablas compañeras de Gaia DR4, halos/vecinas Gaia DR3 `<= 30"`, AllWISE, NEOWISE-R (`{t25['n_ir_vetted']:,}` con fotometría IR no saturada), curvas ZTF DR sin recortar (`{js['n_ztf_analyzed_ge30']:,}` con `n >= 30`, `{js['ztf_download_errors']}` errores, convertidas a `BJD_TDB`) y validación externa ciega contra AAVSO VSX (`{js['vsx_independent_total']:,}` coincidencias independientes).

- **Rechazo ciego de contaminantes VSX:** **`{rej['all_sky_rejected']:,}/{rej['all_sky_total']:,}` (`{100*rej['all_sky_rate']:.1f}%`)** all-sky y **`{rej['ztf_subset_rejected']:,}/{rej['ztf_subset_total']:,}` (`{100*rej['ztf_subset_rate']:.1f}%`)** en el subconjunto ZTF.
- **Candidatas para seguimiento RV (`B1+B2`):** **`{js['clean_b1_b2_total']:,}`** (`{bcs[BUCKET_B1_CLEAN_ZTF]:,}` en `B1` con morfología ZTF compatible y `{bcs[BUCKET_B2_CLEAN_SOUTH_OR_BRIGHT]:,}` en `B2` sin confirmación ZTF; `{js['clean_b1_b2_unlisted_vsx']:,}` no listadas en VSX independiente).
- **Trampa #25:** `{t25['n_in_vari_eb']:,}` solapan con `vari_eclipsing_binary`, `{t25['n_in_nss_eclipsing_binary']:,}` con `EclipsingBinary` en NSS, `{t25['n_unphysical_tidal_amplitude']:,}` exceden el límite físico de marea de Morris-Naftilan, `{t25['n_rvs_flat_refutes_compact']:,}` quedan refutadas por RVS plano y `{t25['n_orphans_rescued']}` huérfanas fueron rescatadas de `all_source_*`.
"""
    REPORT_MD.write_text(report_txt, encoding="utf-8")

    # Standalone README.md (no escaping `](../` links so Zenodo ZIP passes --strict!).
    readme_txt = f"""# Color #25 — Gaia DR4 Compact Companion Candidates Audit (`vari_compact_companion`, `v1.0`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))  
**License:** Code (`src/`, `tests/`) under **MIT** · Catalogs, report & figures under **CC-BY 4.0**

## Follow-up context for v1.0

`data/processed/c025_followup_context.csv` is a frozen post-selection supplement keyed by DR4 `source_id` (read identifiers as strings). The first four columns link DR4, DR3, bucket and tier. No flags in the supplement enter classification.

The catalogue comparison uses the unpropagated DR4 coordinates, spherical separation at most 0.5 arcsec and absolute fractional period difference at most 0.02 relative to OGLE. All 388 matches are unique and meet 0.001 as well. The four OGLE fields record identifier, subtype, offset and period. Blank entries mean no match at these cuts. `ogle_eclipsing` flags C (contact, 281) and NC (non-contact, 34). ELL (73) describes ellipsoidal variability. OGLE coverage varies strongly by sky position.

`vsx_conflict` marks the 226 conflicting VSX labels in the selected sample used for the rejection statistic. `followup_flag` is the union with OGLE C/NC (470 sources including 71 in both sets). These labels guide follow-up. Purity remains unknown. `radius_gt_rl` and `tidal_ratio_gt_3` are separate checks on the adopted model, with R1/RL1 above 1 and observed amplitude above three times the C025 reference respectively.

Data from [Soszyński et al. 2026](https://arxiv.org/abs/2611.25024), OGLE Collection of Variable Stars [bulge](https://sirius.astrouw.edu.pl/ogle/ogle4/OCVS/blg/ecl/) and [disk](https://sirius.astrouw.edu.pl/ogle/ogle4/OCVS/gd/ecl/), ident.dat, ecl.dat and ell.dat retrieved 2026-12-30. This snapshot should be regenerated if the selection or comparison catalogues change.

**v1.0 data notes.** B2 includes 144 inconclusive curves with at least 30 ZTF points. Of the 822 targets, 226 carry conflicting VSX labels. The rejection statistic does not measure purity. For resolved pairs the nearest secondary is used, with separation in arcseconds. The all-sky DR3 parent sample has 365 nearest-neighbour links.

Complete all-sky, zero-VSX-leakage multi-survey audit of **all `{js['n_total']:,}` unique sources** in `gaiadr4.vari_compact_companion` (`120 / 6,224 = 1.93%` linked to DR3 Color #11 by nearest DR3 neighbour, including 117 with unchanged IDs), integrating 27 Gaia DR4 companion tables, `<=30"` Gaia DR3 neighbor halos, AllWISE, 10.5-yr NEOWISE-R (`{t25['n_ir_vetted']:,}` IR-vetted), unclipped dual-band ZTF DR curves (`{js['n_ztf_analyzed_ge30']:,}` analyzed, `{js['ztf_download_errors']}` errors, `HMJD_UTC -> BJD_TDB`), Morris-Naftilan tidal amplitude limits, Gaia RVS flat-RV refutations, and post-selection AAVSO VSX comparison.

![Color #25 5-bucket and Trap #25 forensics](figures/fig1_dr4_vcc_5bucket_and_trap25.png)

## 5-Bucket Counts (`N = {js['n_total']:,}`)

| Final Bucket | Count | % |
|---|---:|---:|
| `{BUCKET_B1_CLEAN_ZTF}` | **{bcs[BUCKET_B1_CLEAN_ZTF]:,}** | {100*bcs[BUCKET_B1_CLEAN_ZTF]/js['n_total']:.1f}% |
| `{BUCKET_B2_CLEAN_SOUTH_OR_BRIGHT}` | **{bcs[BUCKET_B2_CLEAN_SOUTH_OR_BRIGHT]:,}** | {100*bcs[BUCKET_B2_CLEAN_SOUTH_OR_BRIGHT]/js['n_total']:.1f}% |
| `{BUCKET_B3_ECLIPSING_OR_LUMINOUS}` | **{bcs[BUCKET_B3_ECLIPSING_OR_LUMINOUS]:,}** | {100*bcs[BUCKET_B3_ECLIPSING_OR_LUMINOUS]/js['n_total']:.1f}% |
| `{BUCKET_B4_PULSATOR_ROTATOR_UNPHYS}` | **{bcs[BUCKET_B4_PULSATOR_ROTATOR_UNPHYS]:,}** | {100*bcs[BUCKET_B4_PULSATOR_ROTATOR_UNPHYS]/js['n_total']:.1f}% |
| `{BUCKET_B5_REFUTED_BLEND_SPURIOUS}` | **{bcs[BUCKET_B5_REFUTED_BLEND_SPURIOUS]:,}** | {100*bcs[BUCKET_B5_REFUTED_BLEND_SPURIOUS]/js['n_total']:.1f}% |

- **Blind VSX contaminant rejection:** `{rej['all_sky_rejected']:,}/{rej['all_sky_total']:,} ({100*rej['all_sky_rate']:.1f}%)` all-sky · `{rej['ztf_subset_rejected']:,}/{rej['ztf_subset_total']:,} ({100*rej['ztf_subset_rate']:.1f}%)` ZTF subset
- **RV follow-up candidates (`B1+B2`):** `{js['clean_b1_b2_total']:,}` (`{js['clean_b1_b2_unlisted_vsx']:,}` unlisted in independent VSX)
- **Trap #25 highlights:** `{t25['n_orphans_rescued']}` orphans rescued · `{t25['n_in_vari_eb']:,}` `vari_eclipsing_binary` · `{t25['n_in_nss_eclipsing_binary']:,}` NSS `EclipsingBinary` · `{t25['n_unphysical_tidal_amplitude']:,}` unphysical tidal amps · `{t25['n_rvs_flat_refutes_compact']:,}` flat-RVS refutations · `{t25['n_in_nss_masses']:,}` `nss_masses` (`{t25['n_in_nss_masses_m2_ge_1p2']}` `m2_lower >= 1.2 Msun`)
- **Full bilingual report:** [`reports/c025_final_report.md`](reports/c025_final_report.md)
- **Offline unit tests:** `pytest c025_dr4_compact_companions/tests -q`
"""
    README_MD.write_text(readme_txt, encoding="utf-8")
    print("[Phase 3] Generated 4 figures, bilingual final report, and README.md")


if __name__ == "__main__":
    main()
