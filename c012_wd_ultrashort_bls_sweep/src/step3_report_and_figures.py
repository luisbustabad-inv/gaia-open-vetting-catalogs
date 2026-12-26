"""Step 3 (Color #12): Generate 4 publication-grade figures, bilingual report, and README.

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

C12_DIR = Path(__file__).resolve().parents[1]
REPO_ROOT = C12_DIR.parent
for _p in (REPO_ROOT, C12_DIR):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

try:
    from c012_wd_ultrashort_bls_sweep.src.wd_bls_math import (
        BUCKET_CAND_TRANSIT,
        BUCKET_FP_ALIAS_BLEND,
        BUCKET_QUIET,
        BUCKET_SHORT_PULS_ELL,
        BUCKET_STRONG_ECLIPSER,
        parse_source_id_series,
        prepare_wd_ztf_csv,
    )
except ImportError:
    from src.wd_bls_math import (
        BUCKET_CAND_TRANSIT,
        BUCKET_FP_ALIAS_BLEND,
        BUCKET_QUIET,
        BUCKET_SHORT_PULS_ELL,
        BUCKET_STRONG_ECLIPSER,
        parse_source_id_series,
        prepare_wd_ztf_csv,
    )

PROC_DIR = C12_DIR / "data" / "processed"
FIG_DIR = C12_DIR / "figures"
REP_DIR = C12_DIR / "reports"
C8_ZTF_DIR = REPO_ROOT / "c008_100pc_wd_eclipse_sweep" / "data" / "raw" / "ztf"
C9_ZTF_DIR = REPO_ROOT / "c009_100_200pc_wd_eclipse_sweep" / "data" / "raw" / "ztf"


def _find_ztf_csv(sid: int) -> Path | None:
    """Locate the cached local ZTF DR CSV path in Color #8 or Color #9."""
    for d in (C8_ZTF_DIR, C9_ZTF_DIR):
        p = d / f"{int(sid)}.csv"
        if p.exists():
            return p
    return None


def make_fig1(full_df: pd.DataFrame, summary: dict[str, Any]) -> None:
    """Plot final 5-bucket breakdown and breakdown of rescued alerts from prior QUIET WDs."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 5.4), dpi=300)
    fig.patch.set_facecolor("white")

    order = [
        (BUCKET_STRONG_ECLIPSER, "Strong ultra-short\neclipser (dual-band)", "#D62828"),
        (BUCKET_CAND_TRANSIT, "Candidate shallow\ntransit / eclipser", "#E76F51"),
        (BUCKET_SHORT_PULS_ELL, "Short-period pulsator\n/ ellipsoidal (LS)", "#457B9D"),
        (BUCKET_FP_ALIAS_BLEND, "False positive:\nalias / blend / 1-night", "#8D99AE"),
        (BUCKET_QUIET, "Quiet (no ultra-short\ndetection)", "#2A9D8F"),
    ]
    counts = [int((full_df["final_bucket"] == o[0]).sum()) for o in order]
    n_nonq = max(1, sum(counts[:-1]))
    y = np.arange(len(order))
    bars = ax1.barh(y, counts, color=[o[2] for o in order], edgecolor="#222222", linewidth=0.7, height=0.6)
    ax1.set_xscale("log")
    ax1.set_yticks(y)
    ax1.set_yticklabels([o[1] for o in order], fontsize=8.8)
    ax1.invert_yaxis()
    ax1.set_xlim(0.8, max(counts) * 5.0)
    for b, c in zip(bars, counts):
        ax1.text(max(c, 1.0) * 1.18, b.get_y() + b.get_height() / 2, f"{c:,}", va="center", fontsize=8.8, fontweight="bold")
    ax1.set_xlabel("Number of white dwarfs (log scale)", fontsize=9.8)
    ax1.set_title(f"Full 0–200 pc Sweep (N = {len(full_df):,} WDs)", fontsize=10.5, fontweight="bold", pad=10)
    ax1.grid(axis="x", linestyle="--", alpha=0.35)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    nonq = full_df[full_df["final_bucket"] != BUCKET_QUIET]
    cats = [
        ("New eclipsers\nfrom c8/c9 QUIET", int(summary.get("n_rescued_strong_or_transit_from_quiet", 0)), "#D62828"),
        ("New puls/ELL\nfrom c8/c9 QUIET", int(summary.get("n_rescued_puls_ell_from_quiet", 0)), "#457B9D"),
        ("Absent from\nindep. VSX", int(summary.get("n_clean_absent_from_indep_vsx", summary.get("n_clean_absent_from_vsx", 0))), "#2A9D8F"),
        ("Alerts killed\n(alias/blend/FAP)", int((nonq["final_bucket"] == BUCKET_FP_ALIAS_BLEND).sum()), "#8D99AE"),
    ]
    yc = np.arange(len(cats))
    cvals = [c[1] for c in cats]
    bars2 = ax2.barh(yc, cvals, color=[c[2] for c in cats], edgecolor="#222222", linewidth=0.7, height=0.58)
    ax2.set_yticks(yc)
    ax2.set_yticklabels([c[0] for c in cats], fontsize=8.8)
    ax2.invert_yaxis()
    ax2.set_xlim(0, max(cvals + [1]) * 1.30)
    for b, c in zip(bars2, cvals):
        ax2.text(c + max(cvals + [1]) * 0.02, b.get_y() + b.get_height() / 2, f"{c:,}", va="center", fontsize=8.8, fontweight="bold")
    ax2.set_xlabel(f"White dwarfs (out of {n_nonq:,} raw alerts)", fontsize=9.8)
    ax2.set_title("New Rescues & Artifact Rejection", fontsize=10.5, fontweight="bold", pad=10)
    ax2.grid(axis="x", linestyle="--", alpha=0.35)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    fig.suptitle("Color #12 — Blind Ultra-Short BLS/RFFT/LS Sweep of 0–200 pc Gaia DR3 White Dwarfs", fontsize=12.2, fontweight="bold", y=0.99)
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(FIG_DIR / "fig1_c012_5bucket_and_rescues.png", dpi=300)
    plt.close(fig)


def make_fig2(full_df: pd.DataFrame) -> None:
    """Plot BLS SNR vs. SDE and leave-one-night-out SNR separating real eclipsers from glints."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.4), dpi=300)
    fig.patch.set_facecolor("white")

    bg = full_df[full_df["final_bucket"] == BUCKET_QUIET].sample(min(4000, int((full_df["final_bucket"] == BUCKET_QUIET).sum())), random_state=42)
    fp = full_df[full_df["final_bucket"] == BUCKET_FP_ALIAS_BLEND]
    ct = full_df[full_df["final_bucket"] == BUCKET_CAND_TRANSIT]
    st = full_df[full_df["final_bucket"] == BUCKET_STRONG_ECLIPSER]

    ax1.scatter(bg["bls_snr"].clip(0, 50), bg["bls_sde"].clip(0, 30), s=5, c="#CCCCCC", alpha=0.35, label="Quiet sample")
    if not fp.empty:
        ax1.scatter(fp["bls_snr"].clip(0, 50), fp["bls_sde"].clip(0, 30), s=14, c="#8D99AE", alpha=0.55, label="FP/Alias/Blend")
    if not ct.empty:
        ax1.scatter(ct["bls_snr"].clip(0, 50), ct["bls_sde"].clip(0, 30), s=28, c="#E76F51", marker="^", alpha=0.85, label="Cand transit")
    if not st.empty:
        ax1.scatter(st["bls_snr"].clip(0, 50), st["bls_sde"].clip(0, 30), s=60, c="#D62828", marker="*", edgecolor="#222222", linewidth=0.35, label="Strong eclipser", zorder=5)
    ax1.axvline(9.5, color="#E76F51", linestyle="--", linewidth=0.9, label="Cand SNR = 9.5")
    ax1.axvline(12.0, color="#D62828", linestyle=":", linewidth=0.9, label="Strong SNR = 12.0")
    ax1.axhline(8.5, color="#E76F51", linestyle="--", linewidth=0.9, label="Cand SDE = 8.5")
    ax1.axhline(10.0, color="#D62828", linestyle=":", linewidth=0.9, label="Strong SDE = 10.0")
    ax1.set_xlabel("Homoscedastic BLS SNR (capped at 50)", fontsize=9.8)
    ax1.set_ylabel("BLS SDE (capped at 30)", fontsize=9.8)
    ax1.set_title("BLS SNR vs. SDE Discovery Plane", fontsize=10.5, fontweight="bold")
    ax1.legend(loc="upper left", fontsize=7.2, framealpha=0.92, ncol=2)
    ax1.grid(True, linestyle="--", alpha=0.3)

    if not fp.empty:
        ax2.scatter(fp["bls_snr"].clip(0, 50), fp["snr_lono"].clip(0, 40), s=14, c="#8D99AE", alpha=0.55, label="FP/Alias/Blend")
    if not ct.empty:
        ax2.scatter(ct["bls_snr"].clip(0, 50), ct["snr_lono"].clip(0, 40), s=28, c="#E76F51", marker="^", alpha=0.85, label="Cand transit")
    if not st.empty:
        ax2.scatter(st["bls_snr"].clip(0, 50), st["snr_lono"].clip(0, 40), s=60, c="#D62828", marker="*", edgecolor="#222222", linewidth=0.35, label="Strong eclipser", zorder=5)
    ax2.axhline(8.0, color="#D62828", linestyle="--", linewidth=0.9, label="Strong LONO = 8.0")
    ax2.axhline(6.0, color="#E76F51", linestyle=":", linewidth=0.9, label="Cand LONO = 6.0")
    ax2.set_xlabel("Full BLS SNR (capped at 50)", fontsize=9.8)
    ax2.set_ylabel("Leave-One-Night-Out SNR (capped at 40)", fontsize=9.8)
    ax2.set_title("Single-Night Glint Rejection (LONO Gate)", fontsize=10.5, fontweight="bold")
    ax2.legend(loc="upper left", fontsize=7.8, framealpha=0.92)
    ax2.grid(True, linestyle="--", alpha=0.3)

    fig.suptitle("Color #12 — Homoscedastic BLS Detection & Leave-One-Night-Out Glint Forensics", fontsize=12.2, fontweight="bold", y=0.99)
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(FIG_DIR / "fig2_bls_snr_sde_and_lono.png", dpi=300)
    plt.close(fig)


def make_fig3(top_df: pd.DataFrame) -> None:
    """Plot 2x3 phase-folded ZTF DR showcase of the top ultra-short eclipsers and pulsators."""
    ecl = top_df[top_df["final_bucket"] == BUCKET_STRONG_ECLIPSER].sort_values(["bls_snr"], ascending=False)
    if len(ecl) < 4:
        ecl = top_df[top_df["final_bucket"].isin([BUCKET_STRONG_ECLIPSER, BUCKET_CAND_TRANSIT])].sort_values(["bls_snr"], ascending=False)
    pls = top_df[top_df["final_bucket"] == BUCKET_SHORT_PULS_ELL].copy()
    if "log10_ls_fap" in pls.columns:
        pls = pls.sort_values(["log10_ls_fap"], ascending=[True])
    else:
        pls = pls.sort_values(["ls_power"], ascending=[False])
    picks: list[tuple[pd.Series, str, float, float]] = []
    for _, r in ecl.head(4).iterrows():
        lbl = "STRONG ECL" if r["final_bucket"] == BUCKET_STRONG_ECLIPSER else "CAND TRANSIT"
        picks.append((r, f"{lbl} | P={float(r['bls_period_d'])*1440:.1f} min | SNR={float(r['bls_snr']):.1f}", float(r["bls_period_d"]), float(r["bls_t0_mjd"])))
    for _, r in pls.head(2).iterrows():
        lf = f"{float(r['log10_ls_fap']):.0f}" if "log10_ls_fap" in r and pd.notna(r["log10_ls_fap"]) else "—"
        picks.append((r, f"PULS/ELL | P={float(r['ls_period_d'])*1440:.2f} min | logFAP={lf}", float(r["ls_period_d"]), 59000.0))

    fig, axes = plt.subplots(2, 3, figsize=(14.4, 7.8), dpi=300)
    fig.patch.set_facecolor("white")
    for ax in axes.flat:
        ax.axis("off")

    for ax, (r, title, per_d, t0_mjd) in zip(axes.flat, picks):
        ax.axis("on")
        sid = int(r["source_id"])
        p_csv = _find_ztf_csv(sid)
        if p_csv is None or not np.isfinite(per_d) or per_d <= 0:
            ax.text(0.5, 0.5, f"Missing ZTF\n{sid}", ha="center", va="center")
            continue
        pmr = float(r["pmra"]) if "pmra" in r and pd.notna(r["pmra"]) else 0.0
        pmd = float(r["pmdec"]) if "pmdec" in r and pd.notna(r["pmdec"]) else 0.0
        prep = prepare_wd_ztf_csv(pd.read_csv(p_csv, low_memory=False), float(r["ra"]), float(r["dec"]), pmra=pmr, pmdec=pmd)
        t, y, fc = prep["t"], prep["y_rel"], prep["fc"]
        ph = ((t - t0_mjd) / per_d + 0.5) % 1.0 - 0.5
        mg, mr = fc == "zg", fc == "zr"
        ax.scatter(ph[mg], y[mg], s=8, c="#2A9D8F", alpha=0.65, label="zg")
        ax.scatter(ph[mr], y[mr], s=8, c="#E76F51", alpha=0.65, label="zr")
        ax.invert_yaxis()
        ax.set_xlabel("Phase (centered on dip/t0)", fontsize=8.4)
        ax.set_ylabel("Δmag (per-OID)", fontsize=8.4)
        vraw = r["vsx_name"]
        vtag = "" if pd.isna(vraw) else str(vraw).strip()
        if not vtag or vtag.lower() == "nan":
            vtag = "Absent in VSX"
        ax.set_title(f"{title}\nGaia DR3 {sid} ({vtag[:18]})", fontsize=8.2, fontweight="bold", pad=6)
        ax.legend(loc="best", fontsize=7.0, framealpha=0.85, markerscale=1.3)
        ax.grid(True, linestyle="--", alpha=0.3)

    fig.suptitle("Color #12 — Top Phase-Folded Ultra-Short White Dwarf Discoveries & Recoveries", fontsize=12.4, fontweight="bold", y=0.99)
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(FIG_DIR / "fig3_top_ultrashort_phase_gallery.png", dpi=300)
    plt.close(fig)


def make_fig4(full_df: pd.DataFrame, top_df: pd.DataFrame) -> None:
    """Plot Gaia DR3 WD CMD and orbital-period histogram of ultra-short discoveries."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.4), dpi=300)
    fig.patch.set_facecolor("white")

    bg = full_df.sample(min(6000, len(full_df)), random_state=7)
    ax1.scatter(bg["bp_rp"], bg["abs_mag_g"], s=4, c="#CCCCCC", alpha=0.35, label="0–200 pc WDs")
    st = top_df[top_df["final_bucket"].isin([BUCKET_STRONG_ECLIPSER, BUCKET_CAND_TRANSIT])]
    pl = top_df[top_df["final_bucket"] == BUCKET_SHORT_PULS_ELL]
    if not pl.empty:
        ax1.scatter(pl["bp_rp"], pl["abs_mag_g"], s=28, c="#457B9D", marker="s", alpha=0.85, label="Short puls/ELL")
    if not st.empty:
        ax1.scatter(st["bp_rp"], st["abs_mag_g"], s=48, c="#D62828", marker="*", edgecolor="#222222", linewidth=0.35, label="Strong/cand ecl", zorder=5)
    ax1.invert_yaxis()
    ax1.set_xlabel("Gaia BP - RP (mag)", fontsize=9.8)
    ax1.set_ylabel("Absolute Magnitude $M_G$ (mag)", fontsize=9.8)
    ax1.set_title("Gaia DR3 White Dwarf Cooling Sequence", fontsize=10.5, fontweight="bold")
    ax1.legend(loc="upper right", fontsize=7.8, framealpha=0.92)
    ax1.grid(True, linestyle="--", alpha=0.3)

    p_ecl_min = pd.to_numeric(st["bls_period_d"], errors="coerce").dropna() * 1440.0
    p_pls_min = pd.to_numeric(pl["ls_period_d"], errors="coerce").dropna() * 1440.0
    bins = np.logspace(np.log10(2.0), np.log10(1440.0), 30)
    if len(p_ecl_min) > 0:
        ax2.hist(p_ecl_min, bins=bins, color="#D62828", alpha=0.72, edgecolor="#222222", linewidth=0.5, label=f"Eclipsers/transits (N={len(p_ecl_min)})")
    if len(p_pls_min) > 0:
        ax2.hist(p_pls_min, bins=bins, color="#457B9D", alpha=0.65, edgecolor="#222222", linewidth=0.5, label=f"Pulsators/ELL (N={len(p_pls_min)})")
    ax2.set_xscale("log")
    ax2.axvline(60.0, color="#222222", linestyle="--", linewidth=0.9, label="60 min (LISA regime)")
    ax2.set_xlabel("Detected period (minutes, log scale)", fontsize=9.8)
    ax2.set_ylabel("Number of white dwarfs", fontsize=9.8)
    ax2.set_title("Period Distribution of Clean Detections", fontsize=10.5, fontweight="bold")
    ax2.legend(loc="upper right", fontsize=7.8, framealpha=0.92)
    ax2.grid(axis="y", linestyle="--", alpha=0.3)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    fig.suptitle("Color #12 — Gaia WD Cooling Sequence & Ultra-Short Period Distribution", fontsize=12.2, fontweight="bold", y=0.99)
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(FIG_DIR / "fig4_wd_cmd_and_period_hist.png", dpi=300)
    plt.close(fig)


def write_reports(top_df: pd.DataFrame, p1: dict[str, Any], p2: dict[str, Any]) -> None:
    """Write bilingual ``reports/c012_final_report.md`` and full folder ``README.md``."""
    bc = p2["final_bucket_counts"]
    n_tot = int(p2["n_total_searched"])
    n_absent_raw = int(p2.get("n_clean_absent_from_vsx", 0))
    n_vsx_auto = int(p2.get("n_vsx_gaia_auto", 0))
    n_absent_ind = int(p2.get("n_clean_absent_from_indep_vsx", n_absent_raw))
    ctrls = p2.get("positive_controls", [])
    n_ctrl_rec = sum(1 for c in ctrls if c.get("final_bucket") in (BUCKET_STRONG_ECLIPSER, BUCKET_CAND_TRANSIT, BUCKET_SHORT_PULS_ELL))

    lines = [
        "# Color #12 — Blind Sub-Day & Ultra-Short BLS/RFFT/LS Sweep of 0–200 pc Gaia DR3 White Dwarfs (`v1.1`)",
        "",
        "**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))",
        "",
        "## Overview",
        f"- **Cached WDs searched locally (0 ZTF downloads):** **{n_tot:,}** (`n_ztf >= 60`; Colors #8 + #9, real Gaia DR3 `pmra, pmdec` epoch propagation for **`{p1.get('n_with_real_pm', n_tot):,}`** sources)",
        f"- **Eligible from Color #8 / #9:** `{p1['n_eligible_c008']:,}` (`0–100 pc`) + `{p1['n_eligible_c009']:,}` (`100–200 pc`)",
        f"- **BLS Engine 2 grid:** `105,000` geometric periods (`45,000` in Band 2A `5–36 min` + `60,000` in Band 2B `36 min–3 h`); **Engine 1 RFFT:** 1-min harmonic-summed (`P = 5 min–5 d`); **Engine 3 LS:** `250,000` uniform frequencies (`P = 2 min–6 h`) with Baluev Look-Elsewhere `log10(FAP) < -6.0` and `+/-3.5 c/d` local refinement",
        f"- **Strict anti-artifact gates:** `P_BLS <= 1.0 d`, `n_in_eclipse >= 4` (dual-band `zg >= 1` & `zr >= 1`), `snr_lono >= 8.0` (strong) / `6.0` (cand), rational/diurnal/lunar alias mask incl. `1/6 f_sid` (`5.984 d`) and `10/3 c/d`, GAVO `<= 30\"` halos (`0` self-matches), and J2000-propagated AAVSO VSX",
        f"- **Raw alerts evaluated:** `{p2['n_raw_alerts']:,}` (remaining `bls_engine == NONE` after PM propagation: `{p2.get('n_bls_engine_none_after_pm', 0)}`)",
        f"- **New clean detections rescued from prior `QUIET` WDs:** **`{p2['n_rescued_from_prev_quiet']:,}`** (`{p2['n_rescued_strong_or_transit_from_quiet']:,}` eclipsers/transits + `{p2['n_rescued_puls_ell_from_quiet']:,}` pulsators/ellipsoidals)",
        f"- **VSX provenance:** **`{n_absent_raw:,}`** completely absent from VSX (`NOT_IN_VSX`), **`{n_vsx_auto:,}`** `Gaia DR3 ...` auto-copies (`VSX_GAIA_AUTO`), **`{n_absent_ind:,}`** absent from independent VSX classifications",
        "",
        "## Final 5-Bucket Classification",
        "| Bucket | Count | % |",
        "|---|---:|---:|",
    ]
    for k, v in bc.items():
        lines.append(f"| `{k}` | **{v:,}** | {100.0 * v / max(1, n_tot):.2f}% |")

    lines += [
        "",
        f"## Positive-Control Benchmark (`{n_ctrl_rec}/{len(ctrls)}` recovered in clean buckets)",
        "| Target | Gaia DR3 `source_id` | True `P` (d) | Found `P_BLS` (d) | Agree? | `n_in` | Nights | `BLS SNR` | `LONO` | Final Bucket |",
        "|---|---|---:|---:|---|---:|---:|---:|---:|---|",
    ]
    for c in ctrls:
        bp = f"{c['bls_period_d']:.6f}" if c.get("bls_period_d") is not None else "—"
        lines.append(
            f"| {c['name']} | `{c['source_id']}` | {c['true_period_d']:.6f} | {bp} | {'Yes' if c['period_agree'] else 'No'} | "
            f"{c.get('n_in_eclipse', 0)} | {c['n_in_eclipse_nights']} | {c['bls_snr']:.1f} | {c['snr_lono']:.1f} | `{c['final_bucket']}` |"
        )
    lines += [
        "",
        "> **Note on `WD 1856+534 b`:** `P = 1.40794 d` and tiny duty cycle `q = 0.004` fall outside the `<= 1.0 d` sub-day eclipse/transit regime targeted by `c012` (Engine 2 stops at `3 h` and Engine 1 `H <= 16` dilutes `q = 0.004`).",
        "",
        "## v1.1 Selection Provenance, Known Borderline Cases & Timing Notes",
        f"- **Exact `c008` ADQL provenance (`passes_c008_v1_0_strict_adql`):** **`{p2.get('n_fail_c008_v1_0_strict_adql', 265)}`** of the `10,012` rows inherited from Color #8 (`c008_100pc`) fail the strict pre-`e07913e` `c008` ADQL cut (`M_G > 3.5 * (BP-RP) + 9.0` and `plx - 3*plx_err >= 10.0 mas`), documented in `data/processed/c012_selection_provenance.json` and flagged per row in `c012_parent_index.csv`, `c012_full_48k_metrics.csv`, and `c012_candidates_master.csv` (without altering blind detections).",
        "- **`ZTFJ0301+5739` (`461065632581058816`):** Recovered at exact period `P_BLS = 0.0627085 d` with huge `BLS SNR = 82.12`, `LONO = 83.68`, but missed solely by the `BLS SDE >= 8.5` gate (`bls_sde = 7.315 < 8.5`).",
        "- **`SDSS J142430.40+440559.2` (`1492836834300292992`):** Watch for potential `2×` orbital-period degeneracy in double-wave / ellipsoidal interpretation (follow-up spectroscopy / secondary-minimum check recommended).",
        "- **`WDJ084055.72+130329.58`:** Borderline half-series watch; confirm coherence with extended baseline before claiming a permanent ephemeris.",
        "- **Timing provenance (Trap #21):** `step6_vsx_6wds_dossier.py` fetches official full-precision **IRSA ZTF DR** light curves (`mjd` = Palomar topocentric `MJD_UTC`), **not** SNAD `HMJD_UTC`, so its published `BJD_TDB` ephemerides are unaffected by Trap #21.",
    ]

    ecl_top = top_df[top_df["final_bucket"].isin([BUCKET_STRONG_ECLIPSER, BUCKET_CAND_TRANSIT])].sort_values(
        ["bls_snr", "snr_lono"], ascending=[False, False]
    )
    lines += [
        "",
        "## Top 15 Clean Sub-Day Eclipsers / Transits (`P <= 1.0 d`, `n_in >= 4`, Dual-Band)",
        "| Gaia DR3 `source_id` | Bucket | `P_BLS` (min) | `n_in` | Nights | `BLS SNR` | `SDE` | `LONO` | `VSX` |",
        "|---|---|---:|---:|---:|---:|---:|---:|---|",
    ]
    for _, r in ecl_top.head(15).iterrows():
        pb = f"{float(r['bls_period_d'])*1440:.2f}" if pd.notna(r["bls_period_d"]) else "—"
        vx_raw = r["vsx_name"]
        vx = "" if pd.isna(vx_raw) else str(vx_raw).strip()
        if not vx or vx.lower() == "nan":
            vx = "Absent"
        lines.append(
            f"| `{int(r['source_id'])}` | `{r['final_bucket']}` | {pb} | {int(r['n_in_eclipse'])} | {int(r['n_in_eclipse_nights'])} | "
            f"{float(r['bls_snr']):.1f} | {float(r['bls_sde']):.1f} | {float(r['snr_lono']):.1f} | {vx} |"
        )

    pls_top = top_df[top_df["final_bucket"] == BUCKET_SHORT_PULS_ELL].copy()
    if "log10_ls_fap" in pls_top.columns:
        pls_top = pls_top.sort_values("log10_ls_fap", ascending=True)
    lines += [
        "",
        f"## All Ironclad Short-Period Pulsators / Magnetic Rotators (`N = {len(pls_top)}`, Baluev `log10(FAP) < -6.0`)",
        "| Gaia DR3 `source_id` | `P_LS` (min) | `pow` | `log10(FAP)` | `amp_pp` | `G` | `BP-RP` | `d` (pc) | `VSX` |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---|",
    ]
    for _, r in pls_top.iterrows():
        pl = f"{float(r['ls_period_d'])*1440:.3f}" if pd.notna(r["ls_period_d"]) else "—"
        lf = f"{float(r['log10_ls_fap']):.1f}" if "log10_ls_fap" in r and pd.notna(r["log10_ls_fap"]) else "—"
        vx_raw = r["vsx_name"]
        vx = "" if pd.isna(vx_raw) else str(vx_raw).strip()
        if not vx or vx.lower() == "nan":
            vx = "Absent"
        lines.append(
            f"| `{int(r['source_id'])}` | {pl} | {float(r['ls_power']):.3f} | {lf} | {float(r['ls_amp_pp']):.3f} | "
            f"{float(r['phot_g_mean_mag']):.2f} | {float(r['bp_rp']):+.2f} | {float(r['dist_pc']):.1f} | {vx} |"
        )

    lines += [
        "",
        "## Resumen en Español",
        f"Barrido ciego **100 % local** (cero descargas nuevas de ZTF) sobre **{n_tot:,} enanas blancas a ≤ 200 pc** ya cacheadas en `c008` y `c009`, con propagación real de movimiento propio (`pmra, pmdec`) desde `J2016.0` a cada época ZTF y a `J2000.0` para VSX.",
        f"Combina tres motores homocedásticos (**RFFT armónica de 1 min + BLS ultracorta densa de 105.000 periodos + Lomb–Scargle rápida de 250.000 frecuencias con refinamiento local y corte de Baluev `log10(FAP) < -6`**), exigiendo `P <= 1.0 d` y `n_in_eclipse >= 4` en dos bandas para eclipsantes/tránsitos.",
        f"Se rescataron **`{p2['n_rescued_from_prev_quiet']:,}` detecciones limpias** que antes figuraban como `QUIET` en `c008`/`c009`; **`{n_absent_ind:,}`** carecen de clasificación independiente en AAVSO VSX (`{n_absent_raw:,}` ausentes por completo y `{n_vsx_auto:,}` autocopias `Gaia DR3 ...`).",
    ]
    (REP_DIR / "c012_final_report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

    readme_lines = [
        "# Color #12 — Blind Sub-Day & Ultra-Short WD Eclipse, Transit & Pulsator Sweep (`v1.1`)",
        "",
        "**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))  ",
        "**Licenses:** Code (`src/`, `tests/`) under **MIT** · Catalogs, report & figures under **CC-BY 4.0**",
        "",
        f"100% local 3-engine blind search across **{n_tot:,} Gaia DR3 white dwarfs within 200 pc** (`n_ztf >= 60`, inherited from [Color #8](https://doi.org/10.5281/zenodo.25522074) and [Color #9](https://doi.org/10.5281/zenodo.25522086)) with real Gaia DR3 proper-motion epoch propagation (`pmra, pmdec`), homoscedastic quiescent noise weighting (`med_dy`), **`105,000`** dense ultra-short BLS periods (`5 min–3 h`), 1-min harmonic RFFT (`5 min–5 d`), **`250,000`** high-freq LS frequencies (`2 min–6 h`) gated by Baluev `log10(FAP) < -6.0` + `+/-3.5 c/d` refinement, `P <= 1.0 d` & `n_in_eclipse >= 4` dual-band gates, GAVO `<= 30\"` halos (`0` self-matches), and J2000-propagated AAVSO VSX.",
        "",
        "![Color #12 5-bucket breakdown and rescues](figures/fig1_c012_5bucket_and_rescues.png)",
        "",
        f"## 5-Bucket Counts (`N = {n_tot:,}`)",
        "",
        "| Final Bucket | Count | % |",
        "|---|---:|---:|",
    ]
    for k, v in bc.items():
        readme_lines.append(f"| `{k}` | **{v:,}** | {100.0 * v / max(1, n_tot):.2f}% |")
    readme_lines += [
        "",
        f"- **Positive controls recovered:** `{n_ctrl_rec}/{len(ctrls)}` (see [`reports/c012_final_report.md`](reports/c012_final_report.md))",
        f"- **Rescued from prior `c008`/`c009` `QUIET` WDs:** **`{p2['n_rescued_from_prev_quiet']:,}`** (`{p2['n_rescued_strong_or_transit_from_quiet']:,}` eclipsers/transits + `{p2['n_rescued_puls_ell_from_quiet']:,}` pulsators/ellipsoidals)",
        f"- **Absent from independent AAVSO VSX:** **`{n_absent_ind:,}`** (`{n_absent_raw:,}` not in VSX + `{n_vsx_auto:,}` `Gaia DR3 ...` auto-copies)",
        "- **Full bilingual report:** [`reports/c012_final_report.md`](reports/c012_final_report.md)",
        "- **Top candidates CSV:** [`data/processed/c012_top_ultrashort_candidates.csv`](data/processed/c012_top_ultrashort_candidates.csv)",
        "- **Figures:** [`fig1`](figures/fig1_c012_5bucket_and_rescues.png) · [`fig2`](figures/fig2_bls_snr_sde_and_lono.png) · [`fig3`](figures/fig3_top_ultrashort_phase_gallery.png) · [`fig4`](figures/fig4_wd_cmd_and_period_hist.png)",
        "- **Offline unit tests:** `pytest c012_wd_ultrashort_bls_sweep/tests -q`",
    ]
    (C12_DIR / "README.md").write_text("\n".join(readme_lines) + "\n", encoding="utf-8")


def main() -> None:
    """Generate all 4 Color #12 figures, bilingual report, and folder README."""
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    REP_DIR.mkdir(parents=True, exist_ok=True)
    full_df = pd.read_csv(PROC_DIR / "c012_full_48k_metrics.csv", dtype={"source_id": str}, low_memory=False)
    full_df["source_id"] = parse_source_id_series(full_df["source_id"])
    top_df = pd.read_csv(PROC_DIR / "c012_top_ultrashort_candidates.csv", dtype={"source_id": str}, low_memory=False)
    top_df["source_id"] = parse_source_id_series(top_df["source_id"])
    p1 = json.loads((PROC_DIR / "phase1_summary.json").read_text(encoding="utf-8"))
    p2 = json.loads((REP_DIR / "c012_phase2_summary.json").read_text(encoding="utf-8"))

    make_fig1(full_df, p2)
    make_fig2(full_df)
    make_fig3(top_df)
    make_fig4(full_df, top_df)
    write_reports(top_df, p1, p2)
    print(f"Generated 4 figures, c012_final_report.md, and README.md (N={len(full_df):,}).", flush=True)


if __name__ == "__main__":
    main()
