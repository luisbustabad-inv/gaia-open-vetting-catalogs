"""Step 3 (Color #11): Generate 4 publication-grade figures, bilingual report, and README.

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

C11_DIR = Path(__file__).resolve().parents[1]
REPO_ROOT = C11_DIR.parent
for _p in (REPO_ROOT, C11_DIR):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

try:
    from c011_gaia_compact_companions.src.compact_comp_math import (
        BUCKET_ECLIPSING_EW_EA,
        BUCKET_FP_FLAT_BLEND,
        BUCKET_INSUFF_UNRESOLVED,
        BUCKET_PULSATOR_ROTATOR,
        BUCKET_STRONG_COMPACT,
        prepare_per_oid_ztf,
    )
    from c011_gaia_compact_companions.src.step2_ztf_sweep import _snad_json_to_df
except ImportError:
    from src.compact_comp_math import (
        BUCKET_ECLIPSING_EW_EA,
        BUCKET_FP_FLAT_BLEND,
        BUCKET_INSUFF_UNRESOLVED,
        BUCKET_PULSATOR_ROTATOR,
        BUCKET_STRONG_COMPACT,
        prepare_per_oid_ztf,
    )
    from src.step2_ztf_sweep import _snad_json_to_df

RAW_DIR = C11_DIR / "data" / "raw"
PROC_DIR = C11_DIR / "data" / "processed"
FIG_DIR = C11_DIR / "figures"
REP_DIR = C11_DIR / "reports"
ZTF_CACHE_DIR = RAW_DIR / "ztf_cache"


def _load_curve(row: pd.Series) -> dict[str, Any]:
    """Load and per-OID align one cached SNAD ZTF DR light curve."""
    cpath = ZTF_CACHE_DIR / f"{int(row['source_id'])}.json"
    if not cpath.exists():
        return {"t": np.array([]), "y_rel": np.array([]), "fc": np.array([])}
    return prepare_per_oid_ztf(
        _snad_json_to_df(json.loads(cpath.read_text(encoding="utf-8"))),
        float(row["ra"]),
        float(row["dec"]),
        float(row["pmra"]) if pd.notna(row["pmra"]) else 0.0,
        float(row["pmdec"]) if pd.notna(row["pmdec"]) else 0.0,
    )


def make_fig1(master: pd.DataFrame) -> None:
    """Plot final 5-bucket classification and independent VSX contaminant composition."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 5.4), dpi=300)
    fig.patch.set_facecolor("white")

    order = [
        (BUCKET_STRONG_COMPACT, "Strong compact\ncompanion (clean ELL)", "#D62828"),
        (BUCKET_ECLIPSING_EW_EA, "Likely eclipsing\nEW / EA / EB binary", "#457B9D"),
        (BUCKET_PULSATOR_ROTATOR, "Likely pulsator /\nspotted rotator", "#F4A261"),
        (BUCKET_FP_FLAT_BLEND, "False positive:\nblend / flat / artifact", "#8D99AE"),
        (BUCKET_INSUFF_UNRESOLVED, "Insufficient ZTF /\nunresolved", "#2A9D8F"),
    ]
    counts = [int((master["final_bucket"] == o[0]).sum()) for o in order]
    n_tot = len(master)
    y = np.arange(len(order))
    bars = ax1.barh(y, counts, color=[o[2] for o in order], edgecolor="#222222", linewidth=0.7, height=0.6)
    ax1.set_yticks(y)
    ax1.set_yticklabels([o[1] for o in order], fontsize=9)
    ax1.invert_yaxis()
    ax1.set_xlim(0, max(counts) * 1.32)
    for b, c in zip(bars, counts):
        ax1.text(c + max(counts) * 0.02, b.get_y() + b.get_height() / 2, f"{c:,} ({100*c/n_tot:.1f}%)", va="center", fontsize=8.6, fontweight="bold")
    ax1.set_xlabel("Number of sources", fontsize=10)
    ax1.set_title(f"Final 5-Bucket Audit (N = {n_tot:,} ZTF-visible vcc)", fontsize=10.5, fontweight="bold", pad=10)
    ax1.grid(axis="x", linestyle="--", alpha=0.35)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    ind = master[master["vsx_provenance"] == "VSX_INDEP"]
    vc = ind["vsx_class_group"].value_counts()
    v_labels = list(vc.index)
    v_vals = [int(v) for v in vc.values]
    yv = np.arange(len(v_labels))
    bars2 = ax2.barh(yv, v_vals, color="#264653", edgecolor="#222222", linewidth=0.7, height=0.58)
    ax2.set_yticks(yv)
    ax2.set_yticklabels([lb.replace("VSX_INDEP_", "") for lb in v_labels], fontsize=9)
    ax2.invert_yaxis()
    ax2.set_xlim(0, max(v_vals + [1]) * 1.30)
    for b, c in zip(bars2, v_vals):
        ax2.text(c + max(v_vals + [1]) * 0.02, b.get_y() + b.get_height() / 2, f"{c:,}", va="center", fontsize=8.6, fontweight="bold")
    ax2.set_xlabel("Independent VSX matches", fontsize=10)
    ax2.set_title(f"Independent AAVSO VSX Ground Truth (N = {len(ind):,})", fontsize=10.5, fontweight="bold", pad=10)
    ax2.grid(axis="x", linestyle="--", alpha=0.35)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    fig.suptitle("Color #11 — Complete Audit of Gaia DR3 Compact Companion Candidates (I/358/vcc)", fontsize=12.4, fontweight="bold", y=0.99)
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(FIG_DIR / "fig1_compact_5bucket_breakdown.png", dpi=300)
    plt.close(fig)


def make_fig2(master: pd.DataFrame) -> None:
    """Plot Fourier harmonic shape space (A4/A2 vs A1/A2) and stability vs chromaticity."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.5), dpi=300)
    fig.patch.set_facecolor("white")

    per = master[master["r2_harm"] >= 0.20].copy()
    palette = [
        (BUCKET_FP_FLAT_BLEND, "Blend/FP", "#C4C4C4", "o", 11),
        (BUCKET_INSUFF_UNRESOLVED, "Unresolved", "#2A9D8F", "o", 14),
        (BUCKET_ECLIPSING_EW_EA, "EW/EA/EB", "#457B9D", "^", 22),
        (BUCKET_PULSATOR_ROTATOR, "Pulsator/Rot", "#F4A261", "s", 22),
        (BUCKET_STRONG_COMPACT, "Strong ELL", "#D62828", "*", 58),
    ]
    for bkt, lbl, col, mk, sz in palette:
        s = per[per["final_bucket"] == bkt]
        if not s.empty:
            ax1.scatter(s["a1_over_a2"].clip(0, 2.0), s["a4_over_a2"].clip(0, 1.2), s=sz, c=col, marker=mk, alpha=0.78, label=lbl, edgecolors="#222222" if sz > 25 else "none", linewidth=0.35)
    ax1.axvline(0.35, color="#D62828", linestyle="--", linewidth=1.0, label="A1/A2 = 0.35")
    ax1.axhline(0.25, color="#457B9D", linestyle=":", linewidth=1.0, label="A4/A2 = 0.25")
    ax1.set_xlabel("Harmonic ratio A1 / A2 (single-hump asymmetry)", fontsize=9.8)
    ax1.set_ylabel("Harmonic ratio A4 / A2 (eclipse sharpness)", fontsize=9.8)
    ax1.set_title("4-Harmonic Fourier Morphology Space", fontsize=10.5, fontweight="bold")
    ax1.set_xlim(-0.04, 2.05)
    ax1.set_ylim(-0.03, 1.23)
    ax1.legend(loc="upper right", fontsize=7.4, ncol=2, framealpha=0.92)
    ax1.grid(True, linestyle="--", alpha=0.3)

    for bkt, lbl, col, mk, sz in palette:
        s = per[per["final_bucket"] == bkt]
        if not s.empty:
            ax2.scatter(s["phase_drift_cycles"].clip(0, 0.5), s["amp_g_over_r"].clip(0.2, 2.5), s=sz, c=col, marker=mk, alpha=0.78, label=lbl, edgecolors="#222222" if sz > 25 else "none", linewidth=0.35)
    ax2.axvline(0.10, color="#F4A261", linestyle="--", linewidth=1.0, label="Phase drift = 0.10 cyc")
    ax2.axhline(1.35, color="#9B2226", linestyle=":", linewidth=1.0, label="Ag/Ar = 1.35 (pulsation)")
    ax2.set_xlabel("6-year k=2 phase drift (cycles)", fontsize=9.8)
    ax2.set_ylabel("Chromatic ratio A2(zg) / A2(zr)", fontsize=9.8)
    ax2.set_title("Epoch Stability vs. Chromatic Amplitude Ratio", fontsize=10.5, fontweight="bold")
    ax2.set_xlim(-0.01, 0.51)
    ax2.set_ylim(0.2, 2.55)
    ax2.legend(loc="upper right", fontsize=7.4, ncol=2, framealpha=0.92)
    ax2.grid(True, linestyle="--", alpha=0.3)

    fig.suptitle("Color #11 — Physics Diagnostics Separating Clean Ellipsoidal Binaries from Mimics", fontsize=12.4, fontweight="bold", y=0.99)
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(FIG_DIR / "fig2_fourier_ellipsoidal_diagnostics.png", dpi=300)
    plt.close(fig)


def make_fig3(master: pd.DataFrame) -> None:
    """Plot 2x3 phase-folded ZTF DR gallery: top 4 strong ELL + 1 EW + 1 pulsator/rotator."""
    strong = master[master["final_bucket"] == BUCKET_STRONG_COMPACT].sort_values(["mratio_min", "r2_harm"], ascending=[False, False]).head(4)
    ew = master[master["ztf_morph_class"] == "ECLIPSING_SHARP_MINIMA"].sort_values("r2_harm", ascending=False).head(1)
    rot = master[master["ztf_morph_class"].isin(["DRIFTING_SPOTTED_ROTATOR", "CHROMATIC_PULSATOR_OR_SINGLE_HUMP"])].sort_values("r2_harm", ascending=False).head(1)

    panels: list[tuple[pd.Series, str]] = []
    for _, r in strong.iterrows():
        mr = f"{r['mratio_min']:.2f}" if pd.notna(r["mratio_min"]) else "—"
        panels.append((r, f"STRONG ELL | P={r['p_gaia_vcc_d']:.4f} d | Mratio={mr}"))
    for _, r in ew.iterrows():
        panels.append((r, f"REJECTED EW/EB | P={r['p_gaia_vcc_d']:.4f} d | A4/A2={r['a4_over_a2']:.2f}"))
    for _, r in rot.iterrows():
        panels.append((r, f"REJECTED {r['ztf_morph_class'][:16]} | P={r['p_gaia_vcc_d']:.4f} d"))

    fig, axes = plt.subplots(2, 3, figsize=(14.4, 7.8), dpi=300)
    fig.patch.set_facecolor("white")
    for ax in axes.flat:
        ax.axis("off")

    for ax, (r, title) in zip(axes.flat, panels):
        ax.axis("on")
        prep = _load_curve(r)
        t, y, fc = prep["t"], prep["y_rel"], prep["fc"]
        p_orb = float(r["p_gaia_vcc_d"])
        if len(t) == 0 or not np.isfinite(p_orb) or p_orb <= 0:
            ax.text(0.5, 0.5, f"No ZTF\n{int(r['source_id'])}", ha="center", va="center")
            continue
        ph = (t / p_orb) % 1.0
        mg, mr = fc == "zg", fc == "zr"
        ax.scatter(ph[mg], y[mg], s=9, c="#2A9D8F", alpha=0.65, label="zg")
        ax.scatter(ph[mr], y[mr], s=9, c="#E76F51", alpha=0.65, label="zr")
        ax.invert_yaxis()
        ax.set_xlabel("Orbital phase (folded at Gaia Per)", fontsize=8.4)
        ax.set_ylabel("Δmag (per-OID)", fontsize=8.4)
        ax.set_title(f"{title}\nGaia DR3 {int(r['source_id'])}", fontsize=8.4, fontweight="bold", pad=6)
        ax.legend(loc="best", fontsize=7.0, framealpha=0.85, markerscale=1.3)
        ax.grid(True, linestyle="--", alpha=0.3)

    fig.suptitle("Color #11 — Phase-Folded ZTF DR Showcase: Clean Ellipsoidal vs. Rejected Mimics", fontsize=12.4, fontweight="bold", y=0.99)
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(FIG_DIR / "fig3_top_compact_candidates_showcase.png", dpi=300)
    plt.close(fig)


def make_fig4(master: pd.DataFrame) -> None:
    """Plot Gaia CMD highlighting strong candidates / RVS amplitude and trap counts."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.4), dpi=300)
    fig.patch.set_facecolor("white")

    cmd = master[(pd.to_numeric(master["parallax_over_error"], errors="coerce") >= 5.0) & np.isfinite(master["bp_rp"]) & np.isfinite(master["abs_mag_g"])].copy()
    ax1.scatter(cmd["bp_rp"], cmd["abs_mag_g"], s=8, c="#C4C4C4", alpha=0.45, label="Other vcc (plx/err >= 5)")
    st = cmd[cmd["final_bucket"] == BUCKET_STRONG_COMPACT]
    if not st.empty:
        ax1.scatter(st["bp_rp"], st["abs_mag_g"], s=52, c="#D62828", marker="*", edgecolor="#222222", linewidth=0.35, label="Strong ELL", zorder=5)
    rv = cmd[(cmd["final_bucket"] == BUCKET_STRONG_COMPACT) & (pd.to_numeric(cmd["rv_amplitude_robust"], errors="coerce") >= 20.0)]
    if not rv.empty:
        ax1.scatter(rv["bp_rp"], rv["abs_mag_g"], s=85, facecolors="none", edgecolors="#1D3557", linewidth=1.2, label="RVS ΔRV >= 20 km/s", zorder=6)
    ax1.invert_yaxis()
    ax1.set_xlabel("Gaia BP - RP (mag)", fontsize=10)
    ax1.set_ylabel("Absolute Magnitude $M_G$ (mag)", fontsize=10)
    ax1.set_title("Gaia DR3 CMD & Strong Ellipsoidal Candidates", fontsize=10.5, fontweight="bold")
    ax1.legend(loc="upper right", fontsize=7.8, framealpha=0.92)
    ax1.grid(True, linestyle="--", alpha=0.3)

    traps = [
        ("Gaia blend / halo <=30\"", int((master["halo_reason"] != "CLEAN").sum()), "#E76F51"),
        ("ZTF flat / quiet", int((master["ztf_morph_class"] == "FLAT_QUIET").sum()), "#8D99AE"),
        ("ZTF sharp EW/EB minima", int((master["ztf_morph_class"] == "ECLIPSING_SHARP_MINIMA").sum()), "#457B9D"),
        ("Pulsator / single-hump", int((master["ztf_morph_class"] == "CHROMATIC_PULSATOR_OR_SINGLE_HUMP").sum()), "#F4A261"),
        ("Drifting spotted rotator", int((master["ztf_morph_class"] == "DRIFTING_SPOTTED_ROTATOR").sum()), "#E9C46A"),
        ("OID offset / 1-frame glint", int(master["ztf_morph_class"].isin(["OID_OFFSET_ARTIFACT", "SINGLE_FRAME_GLINT"]).sum()), "#9B2226"),
    ]
    n_alias = int((master["ztf_morph_class"] == "DIURNAL_OR_RATIONAL_ALIAS").sum())
    if n_alias > 0:
        traps.append(("Diurnal / rational alias", n_alias, "#6D597A"))
    yt = np.arange(len(traps))
    vals = [t[1] for t in traps]
    bars = ax2.barh(yt, vals, color=[t[2] for t in traps], edgecolor="#222222", linewidth=0.7, height=0.6)
    ax2.set_yticks(yt)
    ax2.set_yticklabels([t[0] for t in traps], fontsize=8.8)
    ax2.invert_yaxis()
    ax2.set_xlim(0, max(vals + [1]) * 1.25)
    for b, v in zip(bars, vals):
        ax2.text(v + max(vals + [1]) * 0.02, b.get_y() + b.get_height() / 2, f"{v:,}", va="center", fontsize=8.6, fontweight="bold")
    ax2.set_xlabel("Sources affected", fontsize=10)
    ax2.set_title("Contaminants & Artifacts Separated in Color #11", fontsize=10.5, fontweight="bold")
    ax2.grid(axis="x", linestyle="--", alpha=0.35)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    fig.suptitle("Color #11 — Gaia CMD & Forensic Artifact / Mimic Counts", fontsize=12.4, fontweight="bold", y=0.99)
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(FIG_DIR / "fig4_cmd_rvs_and_traps.png", dpi=300)
    plt.close(fig)


def write_reports(master: pd.DataFrame, p1: dict[str, Any], p2: dict[str, Any]) -> None:
    """Write truthful bilingual ``reports/c011_final_report.md`` and visual folder ``README.md``."""
    bc = p2["final_bucket_counts"]
    bench = p2["blind_vsx_benchmark"]
    n_tot = len(master)
    n_desi = int(p1.get("n_desi_dr1", 0))
    n_ls = int(p1.get("n_ls_dr10", 0))
    n_rv_amp = int(p1.get("n_with_rvs_rv_amp", 0))
    n_rv = int(p1.get("n_with_rvs_rv", 0))
    n_ew_blind = int(p2.get("n_ew_passing_blind_ell", 0))
    n_auto = int(p2.get("n_strong_vsx_gaia_auto", 0))
    n_not = int(p2.get("n_strong_not_in_vsx", 0))
    n_alias = int(p2.get("ztf_morph_class_counts", {}).get("DIURNAL_OR_RATIONAL_ALIAS", 0))

    active_archives = [
        f"Harvard VizieR `I/358/vcc` (Gomel et al. 2023, `{p1['n_vcc_all_sky']:,}` all-sky)",
        f"Gaia DR3 (`I/355/gaiadr3`, `{p1.get('n_vcc_matched_vizier', n_tot):,}` matched + GAVO `gaia.dr3lite` `<= 30\"` halos)",
        f"SNAD ZTF DR (`0` target errors)",
        f"AllWISE (`II/328/allwise`, `{p1.get('n_allwise', 0):,}`)",
        f"GALEX AIS (`II/335/galex_ais`, `{p1.get('n_galex_nuv', 0):,}`)",
        "AAVSO VSX (`B/vsx/vsx`)",
    ]
    if n_desi > 0:
        active_archives.append(f"DESI DR1 (`{n_desi:,}`)")
    if n_ls > 0:
        active_archives.append(f"DESI Legacy Survey DR10 (`{n_ls:,}`)")

    opt_notes: list[str] = []
    if n_rv_amp == 0:
        opt_notes.append(
            f"Gaia DR3 `rv_amplitude_robust` is `0/{n_tot:,}` because ESA publishes it only for `G_RVS <= 12.0` "
            f"(brighter than the ZTF-visible `13.0 <= G <= 20.5` sample; `radial_velocity` exists for `{n_rv}` source(s))."
        )
    if n_desi == 0 or n_ls == 0:
        opt_notes.append(
            f"Optional NOIRLab Astro Data Lab TAP layers (`DESI DR1`: `{n_desi}/{n_tot:,}`, `LS DR10`: `{n_ls}/{n_tot:,}`) "
            f"were unavailable during `v1.0` ingestion (`noirlab_available: {str(bool(p1.get('noirlab_available', False))).lower()}`) "
            "and remain `NaN` in `c011_master.csv`."
        )
    opt_note_md = " ".join(opt_notes)

    strong = master[master["final_bucket"] == BUCKET_STRONG_COMPACT].sort_values(["mratio_min", "r2_harm"], ascending=[False, False]).head(20)
    rows_md = [
        "| Gaia DR3 `source_id` | `G` | `P_orb` (d) | `Mratio_min` | `R²` | `A1/A2` | `A4/A2` | `Ag/Ar` | VSX |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---|",
    ]
    for _, r in strong.iterrows():
        mr = f"{r['mratio_min']:.2f}" if pd.notna(r["mratio_min"]) else "—"
        agr = f"{r['amp_g_over_r']:.2f}" if pd.notna(r["amp_g_over_r"]) else "—"
        vn = str(r["vsx_name"]) if pd.notna(r["vsx_name"]) and str(r["vsx_name"]).strip() else "—"
        rows_md.append(
            f"| `{int(r['source_id'])}` | {r['phot_g_mean_mag']:.2f} | {r['p_gaia_vcc_d']:.5f} | {mr} | {r['r2_harm']:.2f} | {r['a1_over_a2']:.2f} | {r['a4_over_a2']:.2f} | {agr} | {vn} |"
        )

    n23 = p2.get("nagarajan23_benchmark", {})
    n23_matched = int(n23.get("n_matched", 0))
    n23_div = int(n23.get("n_diverted_from_strong", 0))
    n23_surv_ids = ", ".join(f"`{s}`" for s in n23.get("survivor_source_ids", [])) or "none"
    n23_bc = n23.get("bucket_counts", {})
    r205 = master[master["source_id"] == 2058218735682780800]
    if not r205.empty:
        rr205 = r205.iloc[0]
        unlisted_205_md = (
            f"- **Notable unlisted `NOT_IN_VSX` candidate:** `2058218735682780800` "
            f"(`P_orb = {float(rr205['p_gaia_vcc_d']):.6f} d`, `G = {float(rr205['phot_g_mean_mag']):.2f}`, "
            f"`Mratio_min = {float(rr205['mratio_min']):.2f}`, `R² = {float(rr205['r2_harm']):.2f}`, "
            f"`{rr205['final_bucket']}`)."
        )
    else:
        unlisted_205_md = ""

    rej_txt = f"{bench['n_contaminants_rejected_from_strong']}/{bench['n_contaminants_eval']} ({bench['contaminant_rejection_pct']}%)" if bench.get("n_contaminants_eval", 0) > 0 else "N/A"
    report = f"""# Color #11 — Complete ZTF DR & Multi-Survey Audit of Gaia DR3 Compact Companion Candidates (`I/358/vcc`, v1.1)

**Author:** Bustabad Alonso, Luis (`ORCID: 0009-0007-7015-0353`)  
**Repository:** `gaia-open-vetting-catalogs` (`c011_gaia_compact_companions/`)  
**Active archives used:** {', '.join(active_archives)}.

> **Layer availability note:** {opt_note_md}

---

## English Abstract

We audit **100% of ZTF-visible** (`dec > -28°`, `13.0 <= G <= 20.5`) compact-companion ellipsoidal binary candidates from **Gaia DR3 `vari_compact_companion`** (`I/358/vcc`; **`N = {n_tot:,}`** out of `{p1['n_vcc_all_sky']:,}` all-sky). Using unclipped dual-band ZTF DR light curves (`OK={p2['snad_download_counts']['OK']:,}`, `EMPTY={p2['snad_download_counts']['EMPTY']:,}`, `ERROR={p2['snad_download_counts']['ERROR']}`), all six anti-artifact protections from Colors #8–#10 (plus diurnal/rational alias masking catching `{n_alias}` aliases incl. `10/3 c/d`), and three physics-based ellipsoidal diagnostics (**4-harmonic Fourier decomposition** with active `DOUBLE_2X` period-doubling recovery, **6-year epoch amplitude/phase stability**, and **`zg/zr` chromatic amplitude ratio**), we sort all **`{n_tot:,}`** sources into 5 clean buckets:

- **`{BUCKET_STRONG_COMPACT}`:** **{bc[BUCKET_STRONG_COMPACT]:,}** (`{100*bc[BUCKET_STRONG_COMPACT]/n_tot:.1f}%`; **`{p2['n_strong_mratio_ge_0p5']}`** with `Mratio_min >= 0.5`, **`{p2['n_strong_vsx_absent']}`** absent from independent VSX: `{n_auto}` `Gaia DR3 ...` auto-copies + `{n_not}` not in VSX)
- **`{BUCKET_ECLIPSING_EW_EA}`:** **{bc[BUCKET_ECLIPSING_EW_EA]:,}** (`{100*bc[BUCKET_ECLIPSING_EW_EA]/n_tot:.1f}%`)
- **`{BUCKET_PULSATOR_ROTATOR}`:** **{bc[BUCKET_PULSATOR_ROTATOR]:,}** (`{100*bc[BUCKET_PULSATOR_ROTATOR]/n_tot:.1f}%`)
- **`{BUCKET_FP_FLAT_BLEND}`:** **{bc[BUCKET_FP_FLAT_BLEND]:,}** (`{100*bc[BUCKET_FP_FLAT_BLEND]/n_tot:.1f}%`)
- **`{BUCKET_INSUFF_UNRESOLVED}`:** **{bc[BUCKET_INSUFF_UNRESOLVED]:,}** (`{100*bc[BUCKET_INSUFF_UNRESOLVED]/n_tot:.1f}%`)

Blind validation against independent AAVSO VSX contaminants (`EW/EA/EB`, pulsators, and rotators) rejected **`{rej_txt}`** from the clean `STRONG_COMPACT_COMPANION_CANDIDATE` list.

### Physical Degeneracy Caveat (Photometry vs. RV Spectroscopy)
In the blind VSX confusion matrix, **`{n_ew_blind}`** independent `EW/EA/EB` binaries still pass the pure-Fourier `CLEAN_ELLIPSOIDAL` filter because **low-inclination contact binaries (`EW`)** produce smooth, nearly sinusoidal, achromatic double-humped light curves indistinguishable from tidal ellipsoidal binaries from photometry alone. Therefore, `STRONG_COMPACT_COMPANION_CANDIDATE` should be treated as a **clean photometric shortlist for radial-velocity (RV) spectroscopic follow-up**, not proof of a dark compact object.

### Post-Blind External RV Benchmark: Nagarajan et al. (2023, `arXiv:2304.07324v3`)
Cross-matching the 14 spectroscopic RV follow-up targets from Nagarajan et al. (2023) **post-blind** (zero label leakage into `blind_bucket` or `final_bucket`; raw table bundled in `data/raw/nagarajan2023_rv_14.csv`):
- **Diverted from Bucket 1 before RV follow-up:** **`{n23_div}/{n23_matched}`** (`{n23_bc.get(BUCKET_ECLIPSING_EW_EA, 0)}` `LIKELY_ECLIPSING_BINARY_EW_EA_EB` + `{n23_bc.get(BUCKET_FP_FLAT_BLEND, 0)}` `FALSE_POSITIVE_FLAT_BLEND_OR_ARTIFACT`).
- **Sole Bucket-1 survivor:** {n23_surv_ids} (`P_orb = 0.409171 d`, `K ~ 17±9 km/s`, `ORDINARY_BINARY_LOW_K_CONTAMINANT_CONTROL`), illustrating why RV spectroscopy remains mandatory even after clean photometric filtering.
{unlisted_205_md}

### Timing Provenance Note (Trap #21)
Raw ZTF DR light curves are fetched via SNAD API (`"mjd"` = mid-exposure `HMJD_UTC`, not Palomar topocentric `MJD_UTC`). Color #11 does **not** publish `BJD_TDB` eclipse ephemerides; its 4-harmonic Fourier fitting and 6-year phase-stability diagnostics are relative to `P_orb` (`<= 0.0057 d` annual Roemer modulation is negligible compared to orbital stability gates).

---

## Resumen en Español

El catálogo oficial **`vari_compact_companion`** de Gaia DR3 reúne **`{p1['n_vcc_all_sky']:,}`** candidatas a estrellas que orbitan un **objeto compacto oscuro** (enana blanca masiva, estrella de neutrones o agujero negro), detectadas por su ligera deformación elipsoidal. En la práctica está muy contaminado por binarias eclipsantes normales (`EW/EA/EB`), pulsantes (`RR/DSCT`), estrellas con manchas (`BY/RS`) y mezclas.

Aquí auditamos **el 100% de las `{n_tot:,}` visibles desde ZTF** con **4 armónicos de Fourier**, **estabilidad en 6 años**, **razón cromática `zg/zr`**, **máscara de alias diurnos/racionales** (incl. `10/3 c/d`), vecinos **`≤ 30″`**, **AllWISE**, **GALEX AIS** y **AAVSO VSX** — separando **`{bc[BUCKET_STRONG_COMPACT]:,}` candidatas elipsoidales limpias** listas para seguimiento de velocidad radial (rechazando el **`{rej_txt}`** de los contaminantes conocidos de VSX en prueba ciega).

*Nota de transparencia (`v1.1`):* `rv_amplitude_robust` de Gaia DR3 es `0/{n_tot:,}` porque solo se publica para estrellas más brillantes (`G_RVS <= 12.0`); las capas opcionales de NOIRLab TAP (`DESI DR1`, `LS DR10`) no estuvieron accesibles durante la ingesta (`noirlab_available: false`) y quedan como `NaN`. Asimismo, **`{n_ew_blind}`** binarias `EW/EA/EB` de baja inclinación pasan el filtro puramente fotométrico por degeneración física. En el benchmark externo post-ciego de **Nagarajan et al. (2023, `arXiv:2304.07324v3`)**, **`{n23_div}/{n23_matched}`** objetivos ordinarios se desviaron antes de la espectroscopía RV (solo sobrevive `{n23_surv_ids}`, de baja amplitud `K ~ 17±9 km/s`), y se destaca la candidata no listada `2058218735682780800` (`P = 0.432282 d`, `NOT_IN_VSX`).

---

## Top 20 `STRONG_COMPACT_COMPANION_CANDIDATE` (por `Mratio_min` y `R²`)

{chr(10).join(rows_md)}

---

## Figuras de verificación

- ![Clasificación en 5 cajas y VSX](../figures/fig1_compact_5bucket_breakdown.png)
- ![Espacio de Fourier, estabilidad y cromaticidad](../figures/fig2_fourier_ellipsoidal_diagnostics.png)
- ![Galería de curvas ZTF dobladas en fase](../figures/fig3_top_compact_candidates_showcase.png)
- ![CMD Gaia y conteo de trampas](../figures/fig4_cmd_rvs_and_traps.png)
"""
    (REP_DIR / "c011_final_report.md").write_text(report, encoding="utf-8")

    readme = f"""# Color #11 — Gaia DR3 Compact Companion Candidates Audit (`I/358/vcc`, `v1.1`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))  
**License:** Code (`src/`, `tests/`) under **MIT** · Catalogs, report & figures under **CC-BY 4.0**

Complete, reproducible, unit-tested open-data vetting of **all `{n_tot:,}` ZTF-visible** (`dec > -28°`, `13.0 <= G <= 20.5`) Gaia DR3 `vari_compact_companion` candidates (`I/358/vcc`; Gomel et al. 2023) using unclipped dual-band ZTF DR light curves (`ERROR={p2['snad_download_counts']['ERROR']}`), 4-harmonic Fourier fitting (incl. active `DOUBLE_2X` recovery), 6-year epoch stability, `zg/zr` chromaticity, diurnal/rational alias masking (incl. `10/3 c/d`), `<=30"` Gaia DR3 halo vetting, AllWISE, GALEX AIS, and AAVSO VSX.

> **Transparency note:** {opt_note_md}

![Color #11 5-bucket breakdown](figures/fig1_compact_5bucket_breakdown.png)

## 5-Bucket Counts (`N = {n_tot:,}`)

| Final Bucket | Count | % |
|---|---:|---:|
| `{BUCKET_STRONG_COMPACT}` | **{bc[BUCKET_STRONG_COMPACT]:,}** | {100*bc[BUCKET_STRONG_COMPACT]/n_tot:.1f}% |
| `{BUCKET_ECLIPSING_EW_EA}` | **{bc[BUCKET_ECLIPSING_EW_EA]:,}** | {100*bc[BUCKET_ECLIPSING_EW_EA]/n_tot:.1f}% |
| `{BUCKET_PULSATOR_ROTATOR}` | **{bc[BUCKET_PULSATOR_ROTATOR]:,}** | {100*bc[BUCKET_PULSATOR_ROTATOR]/n_tot:.1f}% |
| `{BUCKET_FP_FLAT_BLEND}` | **{bc[BUCKET_FP_FLAT_BLEND]:,}** | {100*bc[BUCKET_FP_FLAT_BLEND]/n_tot:.1f}% |
| `{BUCKET_INSUFF_UNRESOLVED}` | **{bc[BUCKET_INSUFF_UNRESOLVED]:,}** | {100*bc[BUCKET_INSUFF_UNRESOLVED]/n_tot:.1f}% |

- **Blind VSX contaminant rejection:** `{rej_txt}` (`{n_ew_blind}` low-inclination `EW/EA/EB` pass the photometric Fourier filter due to physical degeneracy; RV spectroscopy required)
- **Nagarajan+23 RV benchmark (post-blind):** **`{n23_div}/{n23_matched}`** diverted from Bucket 1 (`{n23_bc.get(BUCKET_ECLIPSING_EW_EA, 0)}` EW/EA/EB + `{n23_bc.get(BUCKET_FP_FLAT_BLEND, 0)}` FP/blend; sole survivor {n23_surv_ids})
- **Full bilingual report:** [`reports/c011_final_report.md`](reports/c011_final_report.md)
- **Offline unit tests:** `pytest c011_gaia_compact_companions/tests -q`
"""
    (C11_DIR / "README.md").write_text(readme, encoding="utf-8")


def main() -> None:
    """Generate all 4 figures, bilingual final report, and folder README for Color #11."""
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    REP_DIR.mkdir(parents=True, exist_ok=True)
    master = pd.read_csv(PROC_DIR / "c011_master.csv", dtype={"source_id": str}, low_memory=False)
    master["source_id"] = pd.Series([int(str(s).strip()) for s in master["source_id"].tolist()], dtype=np.int64)
    p1 = json.loads((PROC_DIR / "phase1_summary.json").read_text(encoding="utf-8"))
    p2 = json.loads((REP_DIR / "c011_phase2_summary.json").read_text(encoding="utf-8"))
    make_fig1(master)
    make_fig2(master)
    make_fig3(master)
    make_fig4(master)
    write_reports(master, p1, p2)
    print(f"Generated 4 figures, c011_final_report.md, and README.md (N={len(master)}).", flush=True)


if __name__ == "__main__":
    main()
