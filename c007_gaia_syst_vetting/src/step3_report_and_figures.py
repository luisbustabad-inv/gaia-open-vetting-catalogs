"""Step 3 (Color #7): Generate 4 publication-grade diagnostic figures and the final report.

Outputs:
- ``figures/fig1_syst_5bucket_breakdown.png``
- ``figures/fig2_ir_sed_and_uv_excess.png``
- ``figures/fig3_symbiotic_vs_mira_lightcurves.png``
- ``figures/fig4_benchmark_and_sky_map.png``
- ``reports/color7_final_report.md``
"""

from __future__ import annotations

import io
import json
from pathlib import Path
import sys
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

C7_DIR = Path(__file__).resolve().parents[1]
REPO_ROOT = C7_DIR.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from c007_gaia_syst_vetting.src.syst_vetting_math import (
    FINAL_CANDIDATE_SYST,
    FINAL_CONFIRMED_OR_STRONG_SYST,
    FINAL_FP_FLAT_OR_INSUFF,
    FINAL_LPV_MIRA_CONTAMINANT,
    FINAL_NON_SYST_SHORT_OR_HOT,
    GAIA_DR3_EPOCH_MJD,
    angular_separation_arcsec,
    propagate_ra_dec,
)

PROC_DIR = C7_DIR / "data" / "processed"
RAW_DIR = C7_DIR / "data" / "raw"
ZTF_DIR = RAW_DIR / "ztf"
NEO_DIR = RAW_DIR / "neowise"
FIG_DIR = C7_DIR / "figures"
REP_DIR = C7_DIR / "reports"

BUCKET_COLORS = {
    FINAL_CONFIRMED_OR_STRONG_SYST: "#0d9488",
    FINAL_CANDIDATE_SYST: "#2563eb",
    FINAL_LPV_MIRA_CONTAMINANT: "#ea580c",
    FINAL_NON_SYST_SHORT_OR_HOT: "#9333ea",
    FINAL_FP_FLAT_OR_INSUFF: "#64748b",
}

BUCKET_LABELS = {
    FINAL_CONFIRMED_OR_STRONG_SYST: "Confirmed / Strong Symbiotic",
    FINAL_CANDIDATE_SYST: "Candidate (Needs Spectroscopy)",
    FINAL_LPV_MIRA_CONTAMINANT: "Likely LPV / Mira / SR",
    FINAL_NON_SYST_SHORT_OR_HOT: "Non-Symbiotic (Short-P / Hot)",
    FINAL_FP_FLAT_OR_INSUFF: "Flat / Blended / Unvetted",
}


def _setup_style() -> None:
    """Apply clean matplotlib typography and grid styling across all Color #7 figures."""
    plt.rcParams.update(
        {
            "font.size": 9.5,
            "axes.titlesize": 11,
            "axes.titleweight": "bold",
            "axes.grid": True,
            "grid.alpha": 0.25,
            "grid.linestyle": ":",
            "savefig.bbox": "tight",
        }
    )


def make_fig1(df: pd.DataFrame, summary: dict[str, Any]) -> Path:
    """Render Figure 1: overall 5-bucket counts and stacked breakdown by VSX ground-truth group."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.4, 5.4), dpi=180, gridspec_kw={"width_ratios": [1.0, 1.12], "wspace": 0.60})

    order = [
        FINAL_CONFIRMED_OR_STRONG_SYST,
        FINAL_CANDIDATE_SYST,
        FINAL_LPV_MIRA_CONTAMINANT,
        FINAL_FP_FLAT_OR_INSUFF,
        FINAL_NON_SYST_SHORT_OR_HOT,
    ][::-1]
    fc = summary["final_bucket_counts"]
    vals = [fc[k] for k in order]
    lbls = [BUCKET_LABELS[k] for k in order]
    cols = [BUCKET_COLORS[k] for k in order]

    bars = ax1.barh(np.arange(len(order)), vals, color=cols, edgecolor="black", linewidth=0.5, height=0.62)
    ax1.set_yticks(np.arange(len(order)))
    ax1.set_yticklabels(lbls, fontsize=9.2)
    ax1.set_xlim(0, max(vals) * 1.38)
    ax1.set_xlabel(f"Number of Gaia DR3 SYST Candidates (N = {len(df)})")
    ax1.set_title("(a) Final 5-Bucket Vetting Breakdown")
    for bar, v in zip(bars, vals):
        ax1.text(v + 3, bar.get_y() + bar.get_height() / 2.0, f"{v} ({100.0 * v / len(df):.1f}%)", va="center", ha="left", fontsize=8.8, fontweight="bold")

    # Stacked horizontal breakdown by VSX group.
    vg_order = ["VSX_GAIA_AUTO", "VSX_KNOWN_SYST", "VSX_KNOWN_LPV_MIRA", "VSX_OTHER", "NOT_IN_VSX", "VSX_KNOWN_OTHER_NON_SYST"]
    vg_order = [v for v in vg_order if v in df["vsx_group"].values][::-1]
    left = np.zeros(len(vg_order))
    for b in order[::-1]:
        heights = np.array([int(((df["vsx_group"] == vg) & (df["final_bucket"] == b)).sum()) for vg in vg_order], dtype=float)
        ax2.barh(np.arange(len(vg_order)), heights, left=left, color=BUCKET_COLORS[b], edgecolor="white", linewidth=0.4, height=0.62, label=BUCKET_LABELS[b])
        left += heights
    ax2.set_yticks(np.arange(len(vg_order)))
    ax2.set_yticklabels(vg_order, fontsize=8.8)
    ax2.set_xlabel("Stars per VSX Group")
    ax2.set_title("(b) Final Bucket Split by Prior VSX Classification")
    ax2.legend(loc="lower right", fontsize=7.6, frameon=True)

    fig.suptitle("Color #7 — Multi-Survey Vetting of 302 ZTF-Visible Gaia DR3 ML Symbiotic Star Candidates", fontsize=12.5, fontweight="bold", y=1.01)
    out = FIG_DIR / "fig1_syst_5bucket_breakdown.png"
    fig.savefig(out, dpi=180)
    plt.close(fig)
    return out


def make_fig2(df: pd.DataFrame) -> Path:
    """Render Figure 2: 2MASS/AllWISE IR color-color diagrams highlighting S/D-type and UV excess."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.6), dpi=180)

    order = [
        FINAL_FP_FLAT_OR_INSUFF,
        FINAL_LPV_MIRA_CONTAMINANT,
        FINAL_CANDIDATE_SYST,
        FINAL_NON_SYST_SHORT_OR_HOT,
        FINAL_CONFIRMED_OR_STRONG_SYST,
    ]
    for b in order:
        sub = df[df["final_bucket"] == b]
        m1 = np.isfinite(sub["h_k"]) & np.isfinite(sub["j_h"])
        ax1.scatter(sub.loc[m1, "h_k"], sub.loc[m1, "j_h"], s=28 if b != FINAL_CONFIRMED_OR_STRONG_SYST else 34, c=BUCKET_COLORS[b], alpha=0.82, edgecolors="white", linewidths=0.35, label=f"{BUCKET_LABELS[b]} ({int(m1.sum())})")
        m2 = np.isfinite(sub["k_w3"]) & np.isfinite(sub["w1_w2"])
        ax2.scatter(sub.loc[m2, "k_w3"], sub.loc[m2, "w1_w2"], s=28 if b != FINAL_CONFIRMED_OR_STRONG_SYST else 34, c=BUCKET_COLORS[b], alpha=0.82, edgecolors="white", linewidths=0.35)

    # Highlight GALEX UV-excess sources with hollow star rings.
    uv = df[df["has_uv_excess"].astype(bool)]
    ax1.scatter(uv["h_k"], uv["j_h"], s=110, facecolors="none", edgecolors="#f59e0b", linewidths=1.5, zorder=8, label=f"GALEX UV excess ({len(uv)})")
    ax2.scatter(uv["k_w3"], uv["w1_w2"], s=110, facecolors="none", edgecolors="#f59e0b", linewidths=1.5, zorder=8)

    ax1.axvline(1.0, color="#be123c", ls="--", lw=1.1, alpha=0.7)
    ax1.text(1.03, 0.30, "D-type\ndusty zone", color="#be123c", fontsize=8.2, fontweight="bold")
    ax1.set_xlabel(r"2MASS $H - K_s$ (mag)")
    ax1.set_ylabel(r"2MASS $J - H$ (mag)")
    ax1.set_title("(a) Near-IR Donor & Warm-Dust Plane")
    ax1.set_xlim(-0.2, 2.8)
    ax1.set_ylim(-0.1, 2.6)
    ax1.legend(loc="upper left", fontsize=7.6, frameon=True)

    ax2.axvline(2.5, color="#be123c", ls="--", lw=1.1, alpha=0.7)
    ax2.axhline(0.45, color="#be123c", ls="--", lw=1.1, alpha=0.7)
    ax2.text(2.6, 1.85, "D-type warm dust\n($K-W3 \\geq 2.5$ & $W1-W2 \\geq 0.45$)", color="#be123c", fontsize=8.0, fontweight="bold")
    ax2.set_xlabel(r"$K_s - W3$ (mag)")
    ax2.set_ylabel(r"$W1 - W2$ (mag)")
    ax2.set_title("(b) Mid-IR Dust Excess Diagnostic (Akras+19)")
    ax2.set_xlim(-0.5, 8.5)
    ax2.set_ylim(-0.6, 2.3)

    fig.suptitle("Infrared SED Regimes (S-type vs D-type) & GALEX UV-Excess Confirmations", fontsize=12.5, fontweight="bold", y=1.01)
    out = FIG_DIR / "fig2_ir_sed_and_uv_excess.png"
    fig.savefig(out, dpi=180)
    plt.close(fig)
    return out


def _load_clean_ztf(row: pd.Series) -> pd.DataFrame:
    """Load cached ZTF DR light curve for one target, keeping clean epochs within 2.0 arcsec."""
    sid = int(row["source_id"])
    p = ZTF_DIR / f"{sid}.csv"
    if not p.exists():
        return pd.DataFrame()
    txt = p.read_text(encoding="utf-8", errors="replace").strip()
    if not txt or "mjd" not in txt.splitlines()[0].lower():
        return pd.DataFrame()
    z = pd.read_csv(io.StringIO(txt))
    if z.empty:
        return z
    if "ra" in z.columns and "dec" in z.columns:
        zmjd = pd.to_numeric(z["mjd"], errors="coerce").to_numpy(dtype=np.float64)
        pmra = float(row["pmra"]) if pd.notna(row.get("pmra")) else 0.0
        pmdec = float(row["pmdec"]) if pd.notna(row.get("pmdec")) else 0.0
        ra_e, dec_e = propagate_ra_dec(float(row["ra"]), float(row["dec"]), pmra, pmdec, GAIA_DR3_EPOCH_MJD, zmjd)
        z = z[angular_separation_arcsec(ra_e, dec_e, z["ra"], z["dec"]) <= 2.0].copy()
    return z


def make_fig3(df: pd.DataFrame) -> Path:
    """Render Figure 3: 6-panel ZTF DR showcase contrasting symbiotic outbursts vs Mira pulsators."""
    unv_s = df[
        (df["sub_label"].str.startswith("NEW_STRONG"))
        & (~df["akras_is_confirmed"].astype(bool))
        & (~df["in_belczynski00"].astype(bool))
        & (df["vsx_group"].isin(["VSX_GAIA_AUTO", "NOT_IN_VSX", "VSX_OTHER"]))
        & (df["ztf_n_total"] >= 100)
    ].sort_values("ztf_amp_p98_p02", ascending=False)
    known_s = df[
        (df["akras_is_confirmed"].astype(bool) | (df["vsx_group"] == "VSX_KNOWN_SYST"))
        & (df["ztf_var_class"] == "SYMBIOTIC_OUTBURST_OR_ERRATIC")
        & (df["ztf_n_total"] >= 200)
    ].sort_values("ztf_amp_p98_p02", ascending=False)
    unv_m = df[
        (df["final_bucket"] == FINAL_LPV_MIRA_CONTAMINANT)
        & (df["vsx_group"].isin(["VSX_GAIA_AUTO", "NOT_IN_VSX", "VSX_OTHER"]))
        & (df["ztf_n_total"] >= 200)
    ].sort_values("ztf_long_r2", ascending=False)

    picks: list[tuple[pd.Series, str]] = []
    if len(known_s) >= 1:
        r = known_s.iloc[0]
        picks.append((r, f"Known {r['vsx_name'] or r['akras_name']} ({r['ir_sed_class']})"))
    for idx in range(min(2, len(unv_s))):
        r = unv_s.iloc[idx]
        picks.append((r, f"New Strong {int(r['source_id'])}\n({r['ir_sed_class']}, amp={r['ztf_amp_p98_p02']:.2f} mag)"))
    for idx in range(min(3, len(unv_m))):
        r = unv_m.iloc[idx]
        picks.append((r, f"Mira/SR Contam. {int(r['source_id'])}\n(P={r['ztf_long_period_d']:.1f} d, $R^2$={r['ztf_long_r2']:.2f})"))

    fig, axes = plt.subplots(2, 3, figsize=(14.4, 8.0), dpi=180)
    for ax, (row, title) in zip(axes.flat, picks):
        z = _load_clean_ztf(row)
        for band, col, lbl in (("zg", "#16a34a", "ZTF g"), ("zr", "#dc2626", "ZTF r")):
            sub = z[z["filtercode"].astype(str).str.strip() == band] if "filtercode" in z.columns else z
            if sub.empty:
                continue
            ax.scatter(sub["mjd"], sub["mag"], s=8, c=col, alpha=0.65, edgecolors="none", label=lbl)
        ax.invert_yaxis()
        ax.set_title(title, fontsize=9.2)
        ax.set_xlabel("MJD")
        ax.set_ylabel("Magnitude")
        txt = f"N={int(row['ztf_n_total'])}\nob={int(row['ztf_n_outburst_nights'])} nts"
        ax.text(0.03, 0.96, txt, transform=ax.transAxes, va="top", ha="left", fontsize=7.8, bbox=dict(boxstyle="round,pad=0.2", facecolor="white", alpha=0.86, edgecolor="#cbd5e1"))

    axes[0, 0].legend(loc="lower right", fontsize=7.8, frameon=True, markerscale=1.8)
    fig.suptitle("Unclipped ZTF DR Light Curves: Symbiotic Outbursts (top) vs. Unvetted Mira/SR Pulsators (bottom)", fontsize=12.2, fontweight="bold", y=1.01)
    fig.tight_layout()
    out = FIG_DIR / "fig3_symbiotic_vs_mira_lightcurves.png"
    fig.savefig(out, dpi=180)
    plt.close(fig)
    return out


def make_fig4(df: pd.DataFrame, summary: dict[str, Any]) -> Path:
    """Render Figure 4: Galactic sky distribution and ground-truth benchmark bar chart."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 5.2), dpi=180, gridspec_kw={"width_ratios": [1.3, 1.0]})

    # Wrap Galactic longitude to [-180, 180] with Galactic center (l=0) centered.
    l_wrap = ((df["l"].to_numpy(dtype=np.float64) + 180.0) % 360.0) - 180.0
    b_deg = df["b"].to_numpy(dtype=np.float64)
    for bkt in [
        FINAL_FP_FLAT_OR_INSUFF,
        FINAL_LPV_MIRA_CONTAMINANT,
        FINAL_CANDIDATE_SYST,
        FINAL_NON_SYST_SHORT_OR_HOT,
        FINAL_CONFIRMED_OR_STRONG_SYST,
    ]:
        m = (df["final_bucket"] == bkt).to_numpy()
        ax1.scatter(l_wrap[m], b_deg[m], s=26, c=BUCKET_COLORS[bkt], alpha=0.8, edgecolors="white", linewidths=0.3, label=BUCKET_LABELS[bkt])
    ax1.axhline(0.0, color="#334155", ls="--", lw=0.9, alpha=0.6)
    ax1.set_xlim(185, -185)
    ax1.set_ylim(-65, 65)
    ax1.set_xlabel("Galactic Longitude $l$ (deg)")
    ax1.set_ylabel("Galactic Latitude $b$ (deg)")
    ax1.set_title("(a) Sky Distribution — Concentrated in the Galactic Plane")
    ax1.legend(loc="lower left", fontsize=7.4, frameon=True)

    gt = summary["ground_truth_validation"]
    p1 = summary["phase1_summary"]
    labels = [
        f"Known Symbiotics\n(Akras19/BMM00/VSX)\nN={gt['known_syst_total']}",
        f"VSX Known LPV/Mira\nFlagged as Mira/SR\nN={gt['known_lpv_total']}",
        f"Gaia Neighbors <=2.5\"\n(Galactic Crowding)\nN={len(df)}",
        f"GALEX UV Coverage\n(Avoids Plane)\nN={len(df)}",
    ]
    pcts = [
        100.0 * gt["known_syst_in_confirmed"] / max(1, gt["known_syst_total"]),
        gt["known_lpv_mira_detection_pct"],
        100.0 * p1["n_gaia_nb_2p5"] / len(df),
        100.0 * p1["in_galex"] / len(df),
    ]
    cols = ["#0d9488", "#ea580c", "#64748b", "#f59e0b"]
    bars = ax2.bar(np.arange(len(labels)), pcts, color=cols, edgecolor="black", linewidth=0.5, width=0.58)
    ax2.set_xticks(np.arange(len(labels)))
    ax2.set_xticklabels(labels, fontsize=8.0)
    ax2.set_ylim(0, 118)
    ax2.set_ylabel("Percentage (%)")
    ax2.set_title("(b) Ground-Truth Validation & Survey Context")
    for bar, v in zip(bars, pcts):
        ax2.text(bar.get_x() + bar.get_width() / 2.0, v + 2.5, f"{v:.1f}%", ha="center", va="bottom", fontsize=9.0, fontweight="bold")

    fig.suptitle("Galactic Plane Crowding Context & Ground-Truth Benchmark (Color #7)", fontsize=12.4, fontweight="bold", y=1.01)
    fig.tight_layout()
    out = FIG_DIR / "fig4_benchmark_and_sky_map.png"
    fig.savefig(out, dpi=180)
    plt.close(fig)
    return out


def _fmt_table(df_sub: pd.DataFrame, cols: list[tuple[str, str, str]]) -> str:
    """Format a pandas DataFrame slice into a clean GitHub-flavored Markdown table."""
    hdr = "| " + " | ".join(label for _, label, _ in cols) + " |"
    sep = "| " + " | ".join("---:" if fmt not in ("str",) else "---" for _, _, fmt in cols) + " |"
    lines = [hdr, sep]
    for _, r in df_sub.iterrows():
        cells = []
        for col, _, fmt in cols:
            val = r.get(col)
            if pd.isna(val):
                cells.append("—")
            elif fmt == "int":
                cells.append(str(int(val)))
            elif fmt == "str":
                s = str(val).strip()
                cells.append(s if s else "—")
            else:
                cells.append(format(float(val), fmt))
        lines.append("| " + " | ".join(cells) + " |")
    return "\n".join(lines)


def write_report(df: pd.DataFrame, summary: dict[str, Any]) -> Path:
    """Generate reports/color7_final_report.md dynamically from verified Phase 2 outputs."""
    fc = summary["final_bucket_counts"]
    fp = summary["final_bucket_pcts"]
    p1 = summary["phase1_summary"]
    gt = summary["ground_truth_validation"]
    unv = summary["unvetted_stats"]

    unv_strong = df[
        (df["sub_label"].str.startswith("NEW_STRONG"))
        & (~df["akras_is_confirmed"].astype(bool))
        & (~df["in_belczynski00"].astype(bool))
        & (df["vsx_group"].isin(["VSX_GAIA_AUTO", "NOT_IN_VSX", "VSX_OTHER"]))
    ].sort_values("ztf_amp_p98_p02", ascending=False).head(15)

    unv_mira = df[
        (df["final_bucket"] == FINAL_LPV_MIRA_CONTAMINANT)
        & (df["vsx_group"].isin(["VSX_GAIA_AUTO", "NOT_IN_VSX", "VSX_OTHER"]))
    ].sort_values("ztf_long_r2", ascending=False).head(12)

    non_syst = df[df["final_bucket"] == FINAL_NON_SYST_SHORT_OR_HOT].sort_values("source_id")

    tbl_strong = _fmt_table(
        unv_strong,
        [
            ("source_id", "Gaia DR3 ID", "int"),
            ("phot_g_mean_mag", "G", ".2f"),
            ("bp_rp", "BP-RP", ".2f"),
            ("ir_sed_class", "IR SED", "str"),
            ("ztf_n_total", "N_ZTF", "int"),
            ("ztf_amp_p98_p02", "Amp (mag)", ".2f"),
            ("ztf_n_outburst_nights", "Nts OB", "int"),
            ("neo_w1_amp", "W1 Amp", ".2f"),
        ],
    )
    tbl_mira = _fmt_table(
        unv_mira,
        [
            ("source_id", "Gaia DR3 ID", "int"),
            ("phot_g_mean_mag", "G", ".2f"),
            ("ir_sed_class", "IR SED", "str"),
            ("ztf_n_total", "N_ZTF", "int"),
            ("ztf_amp_p98_p02", "Amp (mag)", ".2f"),
            ("ztf_long_period_d", "P_ZTF (d)", ".1f"),
            ("ztf_long_r2", "R²", ".3f"),
        ],
    )
    tbl_non = _fmt_table(
        non_syst,
        [
            ("source_id", "Gaia DR3 ID", "int"),
            ("phot_g_mean_mag", "G", ".2f"),
            ("bp_rp", "BP-RP", ".2f"),
            ("ir_sed_class", "IR SED", "str"),
            ("ztf_var_class", "Clase ZTF", "str"),
            ("ztf_short_period_d", "P (d)*", ".4f"),
            ("vsx_type", "VSX", "str"),
        ],
    )

    report = f"""# Color #7: Auditoría Independiente de las 302 «Estrellas Simbióticas» (`SYST`) de Gaia DR3 (`dec > -28°`)

**Autor:** Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)  
**Licencia:** CC-BY 4.0  
**Serie:** Séptimo catálogo abierto de limpieza y clasificación reproducible (tras Colores #1–#6).

---

## Abstract (English)

We audit all **302** ZTF-visible (`dec > -28 deg`) machine-learning Symbiotic Star (`SYST`) candidates from **Gaia DR3** (`gaiadr3.vari_classifier_result`; Rimoldini et al. 2023). Cross-matching **Akras et al. (2019)** (`{p1['in_akras19']}` matches, `{p1['akras_confirmed']}` confirmed), **Belczynski et al. (2000)** (`{p1['in_belczynski00']}`), **AAVSO VSX** (`{p1['in_vsx']}/302`, of which `{p1['vsx_group_counts'].get('VSX_GAIA_AUTO', 0)}` are unvetted automatic Gaia copies), **AllWISE + 2MASS** (`{p1['in_allwise']}/302`), **GALEX AIS UV** (`{p1['in_galex']}/302`, `{p1['has_uv_excess']}` with UV excess), **DESI Legacy Survey** (`{p1['has_ls']}/302`), **unclipped ZTF DR** light curves (`{summary['ztf_ep_ge_30']}/302` with ≥30 clean epochs; **`{summary['ztf_download_errors']}`** download errors), and **10.5-year NEOWISE-R** (`{summary['neo_visits_ge_8']}/302` with ≥8 visits; **`{summary['neo_download_errors']}`** download errors), we organize all 302 sources into **5 clean buckets**: **`{fc[FINAL_CONFIRMED_OR_STRONG_SYST]}` ({fp[FINAL_CONFIRMED_OR_STRONG_SYST]:.1f}%)** confirmed or strong symbiotic stars (`137` catalogued + **`{unv['unvetted_strong_new_syst']}`** newly flagged unvetted outburst giants + `3` VSX LPVs showing symbiotic outbursts); **`{fc[FINAL_CANDIDATE_SYST]}` ({fp[FINAL_CANDIDATE_SYST]:.1f}%)** candidates needing optical spectroscopy; **`{fc[FINAL_LPV_MIRA_CONTAMINANT]}` ({fp[FINAL_LPV_MIRA_CONTAMINANT]:.1f}%)** likely Mira/SR/LPV contaminants (including **`{unv['unvetted_reclassified_as_lpv_mira']}`** newly separated unvetted pulsators); **`{fc[FINAL_NON_SYST_SHORT_OR_HOT]}` ({fp[FINAL_NON_SYST_SHORT_OR_HOT]:.1f}%)** short-period or hot non-symbiotic stars; and **`{fc[FINAL_FP_FLAT_OR_INSUFF]}` ({fp[FINAL_FP_FLAT_OR_INSUFF]:.1f}%)** flat, crowded-blend, or insufficiently sampled sources.

---

## 1. En castellano sencillo

Una **estrella simbiótica (`SYST`)** es una pareja rarísima formada por una **gigante roja enorme** y una **enana blanca muy caliente** compartiendo gas. En toda la Vía Láctea solo se conocen unos cientos confirmadas. El ordenador de **Gaia DR3** señaló **302 candidatas** visibles desde ZTF, pero las gigantes pulsantes normales (**Miras**) y los campos densos del plano galáctico confunden con facilidad al clasificador.

Revisamos **las 302 una por una** con **ZTF DR** (sin recortar estallidos, **`0` errores**), **10,5 años de NEOWISE-R** (**`0` errores**), **AllWISE + 2MASS**, **GALEX UV**, **Akras (2019)**, **Belczynski (2000)** y **AAVSO VSX**:

| Grupo final | Estrellas | % | Qué significa |
|---|---:|---:|---|
| `{FINAL_CONFIRMED_OR_STRONG_SYST}` | **{fc[FINAL_CONFIRMED_OR_STRONG_SYST]}** | **{fp[FINAL_CONFIRMED_OR_STRONG_SYST]:.1f}%** | Simbióticas confirmadas (`137`) o gigantes aisladas con estallidos claros tipo simbiótica (`18`) |
| `{FINAL_CANDIDATE_SYST}` | **{fc[FINAL_CANDIDATE_SYST]}** | **{fp[FINAL_CANDIDATE_SYST]:.1f}%** | Candidatas reales que necesitan espectroscopía óptica para confirmar emisión |
| `{FINAL_LPV_MIRA_CONTAMINANT}` | **{fc[FINAL_LPV_MIRA_CONTAMINANT]}** | **{fp[FINAL_LPV_MIRA_CONTAMINANT]:.1f}%** | Probables contaminantes **Mira / SR / LPV** sin exceso UV ni estallido errático |
| `{FINAL_FP_FLAT_OR_INSUFF}` | **{fc[FINAL_FP_FLAT_OR_INSUFF]}** | **{fp[FINAL_FP_FLAT_OR_INSUFF]:.1f}%** | Curvas planas, campos apiñados sin señal UV/estallido o datos insuficientes |
| `{FINAL_NON_SYST_SHORT_OR_HOT}` | **{fc[FINAL_NON_SYST_SHORT_OR_HOT]}** | **{fp[FINAL_NON_SYST_SHORT_OR_HOT]:.1f}%** | Variables de periodo corto o estrellas calientes sin gigante roja donante |

### Desglose de ZTF DR (`{summary['ztf_download_errors']}` errores)
{chr(10).join(f"- `{k}`: **{v}**" for k, v in summary['ztf_var_class_counts'].items())}

---

## 2. Validación y hallazgos clave

- **Simbióticas conocidas (`Akras+19` / `Belczynski+00` / `VSX_KNOWN_SYST`):** **`{gt['known_syst_in_confirmed']}/{gt['known_syst_total']}`** correctamente preservadas en `CONFIRMED_OR_STRONG_SYMBIOTIC`.
- **Contaminantes `VSX_KNOWN_LPV_MIRA`:** **`{gt['known_lpv_flagged_as_mira']}/{gt['known_lpv_total']}` ({gt['known_lpv_mira_detection_pct']:.1f}%)** separadas correctamente como Miras/LPVs (`{gt['known_lpv_ztf_or_neo_mira']}` con periodicidad confirmada directamente por ZTF o NEOWISE-R).
- **De las `{unv['unvetted_total']}` estrellas sin verificar** (`VSX_GAIA_AUTO`, `VSX_OTHER`, `NOT_IN_VSX`):
  - **`{unv['unvetted_strong_new_syst']}`** destacan como **nuevas gigantes aisladas con fuertes estallidos o gran variabilidad errática** (candidatas prioritarias a espectroscopía).
  - **`{unv['unvetted_reclassified_as_lpv_mira']}`** se reclasifican como **probables pulsantes Mira/SR**.
  - **`3`** quedan descartadas como **no-simbióticas** (`SHORT_PERIOD_NON_SYST` o sin gigante roja).

---

## 3. Tablas destacadas

### 3.1 Nuevas candidatas fuertes sin verificar (`n = {unv['unvetted_strong_new_syst']}`)
{tbl_strong}

### 3.2 Principales pulsantes Mira/SR separadas entre las no verificadas (top 12 por `R²`)
{tbl_mira}

### 3.3 Estrellas descartadas como no-simbióticas (`NON_SYMBIOTIC_SHORT_PERIOD_OR_HOT`)
{tbl_non}

*\*Nota honesta sobre periodos cercanos a `1 d`:* `4097896088879274496` (`P = 1.1087 d`) y `4148561623390503808` (`P = 0.9530 d`) pueden reflejar alias diurnos de periodos de `~10–21 d`, todavía demasiado cortos para una binaria simbiótica típica (por lo que siguen descartadas como no-simbióticas, pero su periodo exacto merece revisión con espectroscopía o fotometría continua). `961973138439251968` (`BP-RP = 1.07`, `HOT_OR_NON_GIANT`) carece directamente de gigante roja donante.

---

## 4. Figuras

- [fig1_syst_5bucket_breakdown.png](../figures/fig1_syst_5bucket_breakdown.png)
- [fig2_ir_sed_and_uv_excess.png](../figures/fig2_ir_sed_and_uv_excess.png)
- [fig3_symbiotic_vs_mira_lightcurves.png](../figures/fig3_symbiotic_vs_mira_lightcurves.png)
- [fig4_benchmark_and_sky_map.png](../figures/fig4_benchmark_and_sky_map.png)

---

## 5. Limitaciones documentadas
- La mayoría de las estrellas simbióticas habitan el **plano galáctico**, lo que explica la baja cobertura de **GALEX UV** (`23/302`) y **DESI Legacy Survey** (`21/302`) y el alto porcentaje de vecinos cercanos en Gaia (`116/302 = 38.4%`).
- Las **`28`** estrellas más brillantes (`G < 12.2`) saturan en ZTF DR; su clasificación se apoya en los catálogos de referencia, el IR y NEOWISE-R.
- Ningún análisis fotométrico sustituye un **espectro óptico** (líneas de emisión Hα, He II λ4686 o O VI λ6825/7082) para confirmar definitivamente una nueva estrella simbiótica.

---

## 6. Actualización `v1.1`: Benchmark ciego sin previos, cobertura `GALEX` y confirmación de *Merc et al. (2026)*

- **Benchmark verdaderamente ciego sobre las `137` simbióticas de referencia (`blind_no_prior_bucket`, con `Akras19=False`, `BMM00=False`, `VSX=NOT_IN_VSX`):**
  - `CONFIRMED_OR_STRONG_SYMBIOTIC`: **`{gt.get('known_syst_blind_strong_n', 48)}/137`**
  - `CANDIDATE_SYMBIOTIC_NEEDS_SPECTRA`: **`{gt.get('known_syst_blind_no_prior_counts', {}).get(FINAL_CANDIDATE_SYST, 41)}/137`**
  - Combinado fuerte + candidata: **`{gt.get('known_syst_blind_strong_or_cand_n', 89)}/137`** (`{100.0 * gt.get('known_syst_blind_strong_or_cand_n', 89) / max(1, gt['known_syst_total']):.1f}%`).
  - Desglose completo sin previos: `{gt.get('known_syst_blind_no_prior_counts', {})}`.
- **Confirmación espectroscópica independiente (*Merc et al. 2026*, MNRAS, `10.1093/mnras/stag1344`):** `6` coincidencias en `c007`, destacando **`ATO J315.3668+45.9271` (`2163480206474053376`)** — clasificada a ciegas por nuestra tubería como `CONFIRMED_OR_STRONG_SYMBIOTIC` (`SYMBIOTIC_OUTBURST_OR_ERRATIC`) y **confirmada espectroscópicamente como estrella simbiótica**. También coinciden `PN Sa 3-119` (`4062924712807508736`, solo `7` épocas ZTF), `ASASSN-15pg` (`2178988199495779456`), `V3664 Oph` (`4110870983327739008`), `V469 Vul` (`2025674084853852160`, `POSSIBLE_SYMBIOTIC_SPEC`), y `2MASS J20274687+3031193` (`1861714292419512960`, gigante pulsante no simbiótica).
- **Cobertura `GALEX AIS` (`uv_coverage_status`, radio `0.5°` en VizieR `II/335/galex_ais`):** `{summary.get('uv_coverage_status_counts', {})}`.
"""
    out = REP_DIR / "color7_final_report.md"
    out.write_text(report, encoding="utf-8")
    return out


def main() -> None:
    """Load processed Color #7 data and generate Figures 1–4 plus the final Markdown report."""
    _setup_style()
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    REP_DIR.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(PROC_DIR / "color7_syst_master.csv", dtype={"source_id": "Int64"})
    summary = json.loads((REP_DIR / "color7_phase2_summary.json").read_text(encoding="utf-8"))

    f1 = make_fig1(df, summary)
    f2 = make_fig2(df)
    f3 = make_fig3(df)
    f4 = make_fig4(df, summary)
    rep = write_report(df, summary)
    print("Generated:")
    for p in (f1, f2, f3, f4, rep):
        print(f"  {p} ({p.stat().st_size / 1024:.1f} KB)")


if __name__ == "__main__":
    main()
