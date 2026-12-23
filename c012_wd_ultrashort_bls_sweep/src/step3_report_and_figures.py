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
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from c012_wd_ultrashort_bls_sweep.src.wd_bls_math import (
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
        ("Clean & absent\nfrom AAVSO VSX", int(summary.get("n_clean_absent_from_vsx", 0)), "#2A9D8F"),
        ("Alerts killed\n(blend/alias/1-night)", int((nonq["final_bucket"] == BUCKET_FP_ALIAS_BLEND).sum()), "#8D99AE"),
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
    ax1.axvline(9.0, color="#D62828", linestyle="--", linewidth=0.9)
    ax1.axhline(7.0, color="#D62828", linestyle="--", linewidth=0.9)
    ax1.set_xlabel("Homoscedastic BLS SNR (capped at 50)", fontsize=9.8)
    ax1.set_ylabel("BLS SDE (capped at 30)", fontsize=9.8)
    ax1.set_title("BLS SNR vs. SDE Discovery Plane", fontsize=10.5, fontweight="bold")
    ax1.legend(loc="upper left", fontsize=7.8, framealpha=0.92)
    ax1.grid(True, linestyle="--", alpha=0.3)

    if not fp.empty:
        ax2.scatter(fp["bls_snr"].clip(0, 50), fp["snr_lono"].clip(0, 40), s=14, c="#8D99AE", alpha=0.55, label="FP/Alias/Blend")
    if not ct.empty:
        ax2.scatter(ct["bls_snr"].clip(0, 50), ct["snr_lono"].clip(0, 40), s=28, c="#E76F51", marker="^", alpha=0.85, label="Cand transit")
    if not st.empty:
        ax2.scatter(st["bls_snr"].clip(0, 50), st["snr_lono"].clip(0, 40), s=60, c="#D62828", marker="*", edgecolor="#222222", linewidth=0.35, label="Strong eclipser", zorder=5)
    ax2.axhline(5.0, color="#D62828", linestyle="--", linewidth=0.9, label="LONO SNR = 5.0")
    ax2.axhline(4.5, color="#E76F51", linestyle=":", linewidth=0.9, label="LONO SNR = 4.5")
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
    pls = top_df[top_df["final_bucket"] == BUCKET_SHORT_PULS_ELL].sort_values(["ls_sde"], ascending=False)
    picks: list[tuple[pd.Series, str, float, float]] = []
    for _, r in ecl.head(4).iterrows():
        lbl = "STRONG ECL" if r["final_bucket"] == BUCKET_STRONG_ECLIPSER else "CAND TRANSIT"
        picks.append((r, f"{lbl} | P={float(r['bls_period_d'])*1440:.1f} min | SNR={float(r['bls_snr']):.1f}", float(r["bls_period_d"]), float(r["bls_t0_mjd"])))
    for _, r in pls.head(2).iterrows():
        picks.append((r, f"PULS/ELL | P={float(r['ls_period_d'])*1440:.1f} min | SDE={float(r['ls_sde']):.1f}", float(r["ls_period_d"]), 59000.0))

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
        prep = prepare_wd_ztf_csv(pd.read_csv(p_csv, low_memory=False), float(r["ra"]), float(r["dec"]))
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
    bins = np.logspace(np.log10(2.0), np.log10(7200.0), 32)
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
    """Write bilingual ``reports/c012_final_report.md`` and concise folder ``README.md``."""
    bc = p2["final_bucket_counts"]
    lines = [
        "# Color #12 — Blind Ultra-Short BLS/RFFT/LS Sweep of 0–200 pc Gaia DR3 White Dwarfs (`v1.0`)",
        "",
        "**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))",
        "",
        "## Overview",
        f"- **Cached WDs searched locally (0 ZTF downloads):** **{p2['n_total_searched']:,}** (`n_ztf >= 60`; Colors #8 + #9)",
        f"- **Eligible from Color #8 / #9:** `{p1['n_eligible_c008']:,}` (`0–100 pc`) + `{p1['n_eligible_c009']:,}` (`100–200 pc`)",
        f"- **Total sweep wall time:** `{p2['wall_time_min']}` min on local multi-core CPU",
        f"- **Raw alerts evaluated:** `{p2['n_raw_alerts']:,}`",
        f"- **New clean detections rescued from prior `QUIET` WDs:** **`{p2['n_rescued_from_prev_quiet']:,}`** (`{p2['n_rescued_strong_or_transit_from_quiet']:,}` eclipsers/transits + `{p2['n_rescued_puls_ell_from_quiet']:,}` pulsators/ellipsoidals)",
        f"- **Clean detections absent from AAVSO VSX:** **`{p2['n_clean_absent_from_vsx']:,}`**",
        "",
        "## Final 5-Bucket Classification",
        "| Bucket | Count |",
        "|---|---|",
    ]
    for k, v in bc.items():
        lines.append(f"| `{k}` | **{v:,}** |")

    lines += ["", "## Top 15 Clean Ultra-Short Candidates", "| Gaia DR3 `source_id` | Bucket | `P_BLS` (min) | `BLS SNR` | `SDE` | `LONO SNR` | `P_LS` (min) | `VSX` |", "|---|---|---|---|---|---|---|---|"]
    for _, r in top_df.head(15).iterrows():
        pb = f"{float(r['bls_period_d'])*1440:.2f}" if pd.notna(r["bls_period_d"]) else "—"
        pl = f"{float(r['ls_period_d'])*1440:.2f}" if pd.notna(r["ls_period_d"]) else "—"
        vx_raw = r["vsx_name"]
        vx = "" if pd.isna(vx_raw) else str(vx_raw).strip()
        if not vx or vx.lower() == "nan":
            vx = "Absent"
        lines.append(
            f"| `{int(r['source_id'])}` | `{r['final_bucket']}` | {pb} | {float(r['bls_snr']):.1f} | {float(r['bls_sde']):.1f} | {float(r['snr_lono']):.1f} | {pl} | {vx} |"
        )

    lines += [
        "",
        "## Resumen en Español",
        f"Barrido ciego **100 % local** (cero descargas nuevas de ZTF) sobre **{p2['n_total_searched']:,} enanas blancas a ≤ 200 pc** ya cacheadas en `c008` y `c009`, combinando tres motores homocedásticos (**RFFT armónica de 1 min + BLS ultracorta densa de 160.000 periodos + Lomb–Scargle rápida de alta frecuencia**) para derrotar la trampa de ponderación `1/magerr²` en eclipses profundos.",
        f"Se rescataron **`{p2['n_rescued_from_prev_quiet']:,}` detecciones limpias** que antes figuraban como `QUIET` en `c008`/`c009`, y **`{p2['n_clean_absent_from_vsx']:,}`** detecciones limpias no aparecen en AAVSO VSX.",
    ]
    (REP_DIR / "c012_final_report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

    readme = [
        "# `c012_wd_ultrashort_bls_sweep/` — Blind Ultra-Short WD Eclipse, Transit & Pulsator Sweep (`v1.0`)",
        "",
        f"100% local 3-engine blind sweep across **{p2['n_total_searched']:,} Gaia DR3 white dwarfs within 200 pc** (`n_ztf >= 60`, inherited from Colors #8 and #9). **`{p2['n_rescued_from_prev_quiet']:,}` clean detections rescued from prior `QUIET` WDs**.",
        "",
        "- **Full report:** [`reports/c012_final_report.md`](reports/c012_final_report.md)",
        "- **Top candidates:** [`data/processed/c012_top_ultrashort_candidates.csv`](data/processed/c012_top_ultrashort_candidates.csv)",
        "- **Figures:** [`fig1`](figures/fig1_c012_5bucket_and_rescues.png) · [`fig2`](figures/fig2_bls_snr_sde_and_lono.png) · [`fig3`](figures/fig3_top_ultrashort_phase_gallery.png) · [`fig4`](figures/fig4_wd_cmd_and_period_hist.png)",
    ]
    (C12_DIR / "README.md").write_text("\n".join(readme) + "\n", encoding="utf-8")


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
