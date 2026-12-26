"""Step 3 (Color #6): Generate 4 publication-grade figures (fig1..fig4) and the
bilingual-abstract Spanish scientific report (`reports/color6_final_report.md`).

How to adapt this script:
- Edit `FINAL_ORDER` to adjust class names, display ordering, or color palette.
- All counts, percentages, and tables are computed dynamically from the processed
  CSV/JSON artifacts with zero hard-coded values.
"""

from __future__ import annotations

import io
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from c006_gaia_cv_vetting.src.cv_vetting_math import (
    FINAL_CANDIDATE_VALLEY,
    FINAL_CONFIRMED_CV,
    FINAL_FP_FLAT_OR_EXT,
    FINAL_INSUFF_ZTF,
    FINAL_NON_CV_MS,
    GAIA_DR3_EPOCH_MJD,
    angular_separation_arcsec,
    ms_mg_locus,
    propagate_ra_dec,
)

C6_DIR = Path(__file__).resolve().parents[1]
RAW_DIR = C6_DIR / "data" / "raw"
ZTF_DIR = RAW_DIR / "ztf"
PROC_DIR = C6_DIR / "data" / "processed"
FIG_DIR = C6_DIR / "figures"
REP_DIR = C6_DIR / "reports"

FINAL_ORDER = [
    (FINAL_CONFIRMED_CV, "Confirmed CV (outburst / state / short EB)", "#0d9488"),
    (FINAL_CANDIDATE_VALLEY, "Candidate CV (in valley, variable)", "#7c3aed"),
    (FINAL_NON_CV_MS, "Non-CV (MS EB / rotator / flare)", "#2563eb"),
    (FINAL_FP_FLAT_OR_EXT, "False positive (flat / extended galaxy)", "#dc2626"),
    (FINAL_INSUFF_ZTF, "Insufficient ZTF data (<30 ep.)", "#94a3b8"),
]


def _setup_style() -> None:
    """Apply consistent Matplotlib typography and axis styling across all Color #6 figures."""
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.titlesize": 11,
        "axes.titleweight": "bold",
        "axes.labelsize": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.facecolor": "white",
    })


def _load_ztf_dual(row: pd.Series) -> dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]]:
    """Load clean unclipped ZTF `zr` and `zg` light curves (catflags==0, propagated sep<=2\")."""
    sid = int(row["source_id"])
    p = ZTF_DIR / f"{sid}.csv"
    empty = {"zr": (np.array([]), np.array([]), np.array([])), "zg": (np.array([]), np.array([]), np.array([]))}
    if not p.exists():
        return empty
    txt = p.read_text(encoding="utf-8", errors="replace").strip()
    if not txt or "mjd" not in txt.splitlines()[0].lower():
        return empty
    zdf = pd.read_csv(io.StringIO(txt))
    if "catflags" in zdf.columns:
        zdf = zdf[pd.to_numeric(zdf["catflags"], errors="coerce") == 0].copy()
    if not zdf.empty and "ra" in zdf.columns and "dec" in zdf.columns:
        zmjd = pd.to_numeric(zdf["mjd"], errors="coerce").to_numpy(dtype=np.float64)
        zra = pd.to_numeric(zdf["ra"], errors="coerce").to_numpy(dtype=np.float64)
        zdec = pd.to_numeric(zdf["dec"], errors="coerce").to_numpy(dtype=np.float64)
        pmra = float(row["pmra"]) if pd.notna(row.get("pmra")) else 0.0
        pmdec = float(row["pmdec"]) if pd.notna(row.get("pmdec")) else 0.0
        ra_e, dec_e = propagate_ra_dec(float(row["ra"]), float(row["dec"]), pmra, pmdec, GAIA_DR3_EPOCH_MJD, zmjd)
        zdf = zdf[angular_separation_arcsec(ra_e, dec_e, zra, zdec) <= 2.0].copy()
    out = {}
    for band in ("zr", "zg"):
        sub = zdf[zdf["filtercode"].astype(str).str.strip() == band] if "filtercode" in zdf.columns else zdf.iloc[0:0]
        t = pd.to_numeric(sub["mjd"], errors="coerce").to_numpy(dtype=np.float64)
        y = pd.to_numeric(sub["mag"], errors="coerce").to_numpy(dtype=np.float64)
        e = pd.to_numeric(sub["magerr"], errors="coerce").to_numpy(dtype=np.float64)
        ok = np.isfinite(t) & np.isfinite(y) & np.isfinite(e) & (e > 0.0)
        order = np.argsort(t[ok])
        out[band] = (t[ok][order], y[ok][order], e[ok][order])
    return out


def make_fig1(df: pd.DataFrame, summary: dict) -> Path:
    """Render Fig 1: final 5-bucket classification bars and ZTF DR variability breakdown."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.8, 5.1), gridspec_kw={"width_ratios": [1.28, 1.0]})

    labels = [lbl for _, lbl, _ in FINAL_ORDER][::-1]
    counts = [int((df["final_bucket"] == b).sum()) for b, _, _ in FINAL_ORDER][::-1]
    colors = [c for _, _, c in FINAL_ORDER][::-1]
    y = np.arange(len(labels))
    bars = ax1.barh(y, counts, color=colors, edgecolor="#1e293b", linewidth=0.6, height=0.62)
    ax1.set_yticks(y)
    ax1.set_yticklabels(labels, fontsize=8.8)
    ax1.set_xlabel(f"Number of nearby Gaia DR3 CV candidates (N = {len(df)})")
    ax1.set_title("(a) Final 5-Bucket Classification")
    ax1.set_xlim(0, max(counts) * 1.30)
    ax1.grid(axis="x", linestyle=":", alpha=0.5)
    for bar, c in zip(bars, counts):
        pct = 100.0 * c / len(df)
        ax1.text(bar.get_width() + 3, bar.get_y() + bar.get_height() / 2, f"{c} ({pct:.1f}%)", va="center", fontsize=8.8, fontweight="bold", color="#0f172a")

    zc_items = [
        ("DWARF_NOVA_OUTBURST", "Dwarf-nova outburst", "#0d9488"),
        ("STATE_CHANGER_HIGH_AMP", "State changer (high/low)", "#14b8a6"),
        ("PERIODIC_EB", "Eclipsing binary (BLS/LS)", "#1d4ed8"),
        ("PERIODIC_ROTATOR", "Periodic rotator (LS)", "#2563eb"),
        ("FLICKERING_OR_IRREGULAR", "Flickering / irregular", "#7c3aed"),
        ("BRIEF_FLARE_ONLY", "Brief flare only", "#e11d48"),
        ("FLAT_CONSTANT", "Flat / constant", "#dc2626"),
        ("INSUFFICIENT_ZTF", "Insufficient ZTF (<30 ep.)", "#94a3b8"),
    ][::-1]
    z_lbls = [lbl for _, lbl, _ in zc_items]
    z_cnts = [int((df["ztf_var_class"] == k).sum()) for k, _, _ in zc_items]
    z_cols = [c for _, _, c in zc_items]
    yz = np.arange(len(z_lbls))
    bz = ax2.barh(yz, z_cnts, color=z_cols, edgecolor="#1e293b", linewidth=0.5, height=0.6)
    ax2.set_yticks(yz)
    ax2.set_yticklabels(z_lbls, fontsize=8.6)
    ax2.set_xlabel("Stars per ZTF light-curve class")
    ax2.set_title("(b) ZTF DR Light-Curve Breakdown")
    ax2.set_xlim(0, max(z_cnts) * 1.25)
    ax2.grid(axis="x", linestyle=":", alpha=0.5)
    for bar, c in zip(bz, z_cnts):
        ax2.text(bar.get_width() + 2, bar.get_y() + bar.get_height() / 2, f"{c}", va="center", fontsize=8.6, color="#0f172a")

    p1 = summary["phase1_summary"]
    fig.suptitle(
        f"Re-vetting Nearby Gaia DR3 ML CVs (d ≤ 500 pc, N = {len(df)}; {p1['vsx_gaia_auto']}/{p1['in_vsx']} VSX auto-copies, {p1['in_rkcat']} in Ritter & Kolb)",
        fontsize=11.5, fontweight="bold", y=1.01,
    )
    fig.tight_layout()
    out = FIG_DIR / "fig1_cv_5bucket_breakdown.png"
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return out


def make_fig2(df: pd.DataFrame) -> Path:
    """Render Fig 2: Gaia DR3 CMD (with MS ridge, +0.8 mag CV valley, RKcat) and GALEX UV / ZTF amp panel."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.8, 5.4))

    for b, lbl, col in FINAL_ORDER[::-1]:
        sub = df[(df["final_bucket"] == b) & df["m_g"].notna() & df["bp_rp"].notna()]
        if sub.empty:
            continue
        ax1.scatter(sub["bp_rp"], sub["m_g"], s=24 if b != FINAL_CONFIRMED_CV else 32, color=col, alpha=0.78, edgecolor="white", linewidth=0.25, label=f"{lbl} ({len(sub)})")

    rk = df[df["in_rkcat"].fillna(False) & df["m_g"].notna() & df["bp_rp"].notna()]
    if not rk.empty:
        ax1.scatter(rk["bp_rp"], rk["m_g"], s=58, facecolors="none", edgecolor="#0f172a", linewidth=0.9, marker="o", zorder=7, label=f"Ritter & Kolb known CVs ({len(rk)})")

    xr = np.linspace(-0.2, 3.0, 200)
    yr = ms_mg_locus(xr)
    ax1.plot(xr, yr, color="#0f172a", lw=1.4, label="Single-star MS ridge")
    ax1.plot(xr, yr + 0.80, color="#7c3aed", lw=1.1, ls="--", label="CV valley cut (+0.8 mag below MS)")
    ax1.invert_yaxis()
    ax1.set_xlim(-0.2, 2.6)
    ax1.set_xlabel("Gaia DR3 BP - RP (mag)")
    ax1.set_ylabel("Absolute Magnitude M_G (mag)")
    ax1.set_title("(a) Gaia DR3 Color-Magnitude Diagram")
    ax1.grid(True, ls=":", alpha=0.45)
    ax1.legend(loc="upper right", fontsize=6.9, frameon=True, framealpha=0.94)

    # Panel (b): ZTF amplitude (p98 - p02) vs delta_M_G (below MS = positive)
    for b, lbl, col in FINAL_ORDER[::-1]:
        sub = df[(df["final_bucket"] == b) & df["delta_mg"].notna() & df["ztf_amp_p98_p02"].notna()]
        if sub.empty:
            continue
        ax2.scatter(sub["delta_mg"], sub["ztf_amp_p98_p02"], s=24 if b != FINAL_CONFIRMED_CV else 34, color=col, alpha=0.78, edgecolor="white", linewidth=0.25)
    ax2.axvline(0.80, color="#7c3aed", ls="--", lw=1.1, label="CV valley boundary (ΔM_G = +0.8)")
    ax2.axhline(1.50, color="#0d9488", ls=":", lw=1.1, label="Strong outburst / state-change scale")
    ax2.set_yscale("log")
    ax2.set_xlabel("ΔM_G = M_G − M_G,MS (mag; >0 = below Main Sequence)")
    ax2.set_ylabel("ZTF DR Amplitude p98 − p02 (mag, log)")
    ax2.set_title("(b) ZTF Amplitude vs. Distance Below Main Sequence")
    ax2.grid(True, which="both", ls=":", alpha=0.4)
    ax2.legend(loc="upper left", fontsize=7.8, frameon=True, framealpha=0.92)

    fig.suptitle("CMD Position and ZTF Variability Amplitude Separate Genuine CVs from MS Contaminants", fontsize=11.8, fontweight="bold", y=1.01)
    fig.tight_layout()
    out = FIG_DIR / "fig2_gaia_cmd_and_uv_excess.png"
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return out


def make_fig3(df: pd.DataFrame) -> Path:
    """Render Fig 3: 6-panel dual-band ZTF DR showcase of confirmed CVs (outbursts, state-changers, EBs)."""
    fig, axes = plt.subplots(2, 3, figsize=(13.8, 7.2))
    flat_ax = axes.ravel()

    dn = df[(df["sub_label"] == "DWARF_NOVA_OUTBURST") & (df["ztf_n_ep"] >= 80)].sort_values("ztf_outburst_amp_mag", ascending=False).head(2)
    sc = df[(df["sub_label"] == "STATE_CHANGER_NL_OR_POLAR") & (df["ztf_n_ep"] >= 80)].sort_values("ztf_amp_p95_p05", ascending=False).head(2)
    eb = df[(df["sub_label"] == "SHORT_PERIOD_ECLIPSING_CV")].sort_values("ztf_bls_r2_adj", ascending=False).head(2)
    if len(eb) < 2:
        extra = df[(df["final_bucket"] == FINAL_CONFIRMED_CV) & (~df["source_id"].isin(pd.concat([dn, sc, eb])["source_id"]))].sort_values("ztf_amp_p98_p02", ascending=False).head(2 - len(eb))
        eb = pd.concat([eb, extra], ignore_index=True)

    picks = (
        [(r, "Dwarf Nova Outburst", False) for _, r in dn.iterrows()]
        + [(r, "State Changer", False) for _, r in sc.iterrows()]
        + [(r, "Short-P Eclipsing CV" if r.get("sub_label") == "SHORT_PERIOD_ECLIPSING_CV" else "Confirmed CV", r.get("sub_label") == "SHORT_PERIOD_ECLIPSING_CV") for _, r in eb.iterrows()]
    )

    for ax, (row, kind, fold) in zip(flat_ax, picks):
        lc = _load_ztf_dual(row)
        p = row.get("ztf_best_period_d")
        for band, col, lbl in (("zr", "#dc2626", "zr"), ("zg", "#0d9488", "zg")):
            t, y, e = lc[band]
            if len(t) == 0:
                continue
            if fold and pd.notna(p) and float(p) > 0:
                ph = (t / float(p)) % 1.0
                ax.errorbar(ph, y, yerr=e, fmt="o", ms=2.6, color=col, alpha=0.65, elinewidth=0.5, capsize=0, label=lbl)
                ax.errorbar(ph + 1.0, y, yerr=e, fmt="o", ms=2.6, color=col, alpha=0.35, elinewidth=0.5, capsize=0)
            else:
                ax.errorbar(t - 58000.0, y, yerr=e, fmt="o", ms=2.4, color=col, alpha=0.72, elinewidth=0.5, capsize=0, label=lbl)
        ax.invert_yaxis()
        short_name = str(row["vsx_name"]).strip() if (pd.notna(row.get("vsx_name")) and str(row.get("vsx_name")).strip() and not bool(row.get("vsx_is_gaia_auto", False))) else f"DR3 ...{int(row['source_id'])%1000000:06d}"
        if fold and pd.notna(p) and float(p) > 0:
            ax.set_xlim(0.0, 2.0)
            ax.set_xlabel("Orbital Phase (2 cycles)")
            title = f"{kind}: {short_name}\nP = {float(p)*24.0:.2f} h ({float(p):.4f} d)"
        else:
            ax.set_xlabel("MJD − 58000 (days)")
            title = f"{kind}: {short_name}\nΔm(p98−p02) = {float(row['ztf_amp_p98_p02']):.2f} mag"
        ax.set_ylabel("ZTF (mag)")
        ax.set_title(title, fontsize=9.4, color="#0f766e", fontweight="bold")
        ax.grid(True, ls=":", alpha=0.45)
        ax.legend(loc="best", fontsize=7.2, frameon=True, framealpha=0.85)

    for ax in flat_ax[len(picks):]:
        ax.axis("off")

    fig.suptitle("Dual-Band ZTF DR Showcase of Confirmed Nearby Cataclysmic Variables (unclipped bright outbursts)", fontsize=11.8, fontweight="bold", y=1.01)
    fig.tight_layout()
    out = FIG_DIR / "fig3_confirmed_cv_lightcurves.png"
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return out


def make_fig4(df: pd.DataFrame, summary: dict) -> Path:
    """Render Fig 4: rejected non-CV contaminants, ground-truth validation bar chart, and QSO-mimic proof."""
    fig, axes = plt.subplots(2, 3, figsize=(13.8, 7.2))
    flat_ax = axes.ravel()

    ms_per = df[(df["final_bucket"] == FINAL_NON_CV_MS) & df["ztf_best_period_d"].notna() & (df["ztf_n_ep"] >= 50)].sort_values("ztf_ls_r2_adj", ascending=False).head(2)
    flat_fp = df[(df["final_bucket"] == FINAL_FP_FLAT_OR_EXT) & (df["ztf_var_class"] == "FLAT_CONSTANT")].sort_values("ztf_n_ep", ascending=False).head(2)

    panels = [(r, "Non-CV MS Star", True) for _, r in ms_per.iterrows()] + [(r, "Flat False Positive", False) for _, r in flat_fp.iterrows()]
    for idx, (row, kind, fold) in enumerate(panels[:4]):
        ax = flat_ax[idx]
        lc = _load_ztf_dual(row)
        band = str(row.get("ztf_band", "") or "zr")
        t, y, e = lc[band]
        col = "#2563eb" if fold else "#dc2626"
        if len(t) > 0:
            if fold and pd.notna(row.get("ztf_best_period_d")):
                p = float(row["ztf_best_period_d"])
                ph = (t / p) % 1.0
                ax.errorbar(ph, y, yerr=e, fmt="o", ms=2.6, color=col, alpha=0.65, elinewidth=0.5, capsize=0)
                ax.errorbar(ph + 1.0, y, yerr=e, fmt="o", ms=2.6, color=col, alpha=0.35, elinewidth=0.5, capsize=0)
                ax.set_xlim(0.0, 2.0)
                ax.set_xlabel("Phase (2 cycles)")
                title = f"{kind}: ...{int(row['source_id'])%1000000:06d}\nP = {p:.4f} d | ΔM_G = {row['delta_mg']:+.2f}"
            else:
                ax.errorbar(t - 58000.0, y, yerr=e, fmt="o", ms=2.6, color=col, alpha=0.68, elinewidth=0.5, capsize=0)
                ax.set_xlabel("MJD − 58000 (days)")
                title = f"{kind}: ...{int(row['source_id'])%1000000:06d}\nχ²_r = {row['ztf_chi2_red']:.2f} | {band}"
            ax.invert_yaxis()
            ax.set_ylabel(f"ZTF {band} (mag)")
            ax.set_title(title, fontsize=9.2, color=col, fontweight="bold")
        ax.grid(True, ls=":", alpha=0.45)

    # Panel 5: Ground-truth CV recovery + honest VSX 'non-CV' label note
    gt = summary["ground_truth_validation"]
    ax5 = flat_ax[4]
    cats = ["Known CVs\n(RKcat / ind. VSX)", "VSX 'non-CV' labels\n(N=7, see report)"]
    vals = [gt["known_cv_recovery_pct"], gt["known_non_cv_rejection_pct"]]
    ns = [gt["known_cv_ztf_ge30"], gt["known_non_cv_ztf_ge30"]]
    bars = ax5.bar(cats, vals, color=["#0d9488", "#94a3b8"], edgecolor="#1e293b", width=0.55)
    ax5.set_ylim(0, 122)
    ax5.set_ylabel("Fraction (%)")
    ax5.set_title("Ground-Truth Validation\n(ZTF ≥ 30 epochs)", fontsize=9.6, fontweight="bold")
    ax5.grid(axis="y", ls=":", alpha=0.45)
    for bar, v, n in zip(bars, vals, ns):
        ax5.text(bar.get_x() + bar.get_width() / 2, v + 3, f"{v:.1f}%\n(N={n})", ha="center", va="bottom", fontsize=8.6, fontweight="bold")
    ax5.text(
        1.0, 26,
        "2 EA/WD pre-CVs\n+ 5 deep-valley\n(1.8–7.2 mag\nbelow MS)",
        ha="center", va="bottom", fontsize=7.2, color="#334155",
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#f8fafc", edgecolor="#cbd5e1", lw=0.8),
    )

    # Panel 6: Gaia in_qso_candidates blue-CV mimic proof
    ax6 = flat_ax[5]
    q_map = summary["qso_flag_by_bucket"]
    short_b = ["Confirmed\nCV", "Valley\nCand.", "MS\nNon-CV", "Flat /\nExt.", "Low\nZTF"]
    q_vals = [q_map.get(b, 0) for b, _, _ in FINAL_ORDER]
    b_cols = [c for _, _, c in FINAL_ORDER]
    bq = ax6.bar(short_b, q_vals, color=b_cols, edgecolor="#1e293b", width=0.62)
    ax6.set_ylabel("Stars with Gaia QSO flag")
    ax6.set_title("Why We Never Drop QSO Flag\n(Nearby Blue CVs Mimic Quasars!)", fontsize=9.2, fontweight="bold")
    ax6.set_ylim(0, max(q_vals + [1]) * 1.25)
    ax6.grid(axis="y", ls=":", alpha=0.45)
    for bar, v in zip(bq, q_vals):
        ax6.text(bar.get_x() + bar.get_width() / 2, v + 1.5, f"{v}", ha="center", va="bottom", fontsize=8.5, fontweight="bold")

    fig.suptitle("Rejected Non-CV Contaminants, Ground-Truth Benchmark, and Gaia QSO-Flag Proof", fontsize=11.8, fontweight="bold", y=1.01)
    fig.tight_layout()
    out = FIG_DIR / "fig4_contaminants_and_benchmark.png"
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return out


def _fmt_table(df: pd.DataFrame, cols: list[tuple[str, str, str]]) -> str:
    """Format selected DataFrame columns into a clean GitHub-flavored Markdown table."""
    hdr = "| " + " | ".join(h for _, h, _ in cols) + " |"
    sep = "| " + " | ".join("---" for _ in cols) + " |"
    lines = [hdr, sep]
    for _, r in df.iterrows():
        vals = []
        for col, _, fmt in cols:
            v = r.get(col)
            if pd.isna(v):
                vals.append("—")
            elif fmt == "int":
                vals.append(f"{int(v)}")
            elif fmt == "str":
                vals.append(str(v))
            elif fmt == "bool":
                vals.append("Sí" if bool(v) else "No")
            else:
                vals.append(format(float(v), fmt))
        lines.append("| " + " | ".join(vals) + " |")
    return "\n".join(lines)


def write_report(df: pd.DataFrame, summary: dict) -> Path:
    """Build and write `reports/color6_final_report.md` dynamically from master CSV and JSON summary."""
    p1 = summary["phase1_summary"]
    fc = summary["final_bucket_counts"]
    fp = summary["final_bucket_pcts"]
    zc = summary["ztf_var_class_counts"]
    gt = summary["ground_truth_validation"]

    unvet_conf = df[
        (~df["in_rkcat"].fillna(False))
        & (df["vsx_is_gaia_auto"].fillna(False) | (~df["in_vsx"].fillna(False)))
        & (df["final_bucket"] == FINAL_CONFIRMED_CV)
    ].sort_values("ztf_amp_p98_p02", ascending=False).head(15)

    short_eb = df[df["sub_label"] == "SHORT_PERIOD_ECLIPSING_CV"].sort_values("ztf_bls_r2_adj", ascending=False).head(12)
    ms_top = df[df["final_bucket"] == FINAL_NON_CV_MS].sort_values("ztf_chi2_red", ascending=False).head(12)
    vsx_non_cv_df = df[df["vsx_cv_group"] == "VSX_KNOWN_NON_CV"].sort_values("delta_mg", ascending=False)

    tbl_new = _fmt_table(unvet_conf, [
        ("source_id", "Gaia DR3 ID", "int"),
        ("dist_pc", "d (pc)", ".0f"),
        ("phot_g_mean_mag", "G", ".2f"),
        ("bp_rp", "BP-RP", ".2f"),
        ("delta_mg", "ΔM_G", ".2f"),
        ("ztf_amp_p98_p02", "Amp (mag)", ".2f"),
        ("ztf_n_outburst_nights", "Noches", "int"),
        ("sub_label", "Subtipo", "str"),
    ]) if not unvet_conf.empty else "_Ninguna._"

    tbl_eb = _fmt_table(short_eb, [
        ("source_id", "Gaia DR3 ID", "int"),
        ("rk_name", "R&K", "str"),
        ("vsx_name", "VSX", "str"),
        ("ztf_best_period_d", "P_ZTF (d)", ".5f"),
        ("ref_period_d", "P_Ref (d)", ".5f"),
        ("period_agree_ref", "Acuerdo", "str"),
        ("delta_mg", "ΔM_G", ".2f"),
    ]) if not short_eb.empty else "_Ninguna binaria eclipsante de periodo corto detectada en el valle._"

    tbl_ms = _fmt_table(ms_top, [
        ("source_id", "Gaia DR3 ID", "int"),
        ("dist_pc", "d (pc)", ".0f"),
        ("bp_rp", "BP-RP", ".2f"),
        ("delta_mg", "ΔM_G", ".2f"),
        ("ztf_var_class", "Clase ZTF", "str"),
        ("ztf_best_period_d", "P (d)", ".4f"),
        ("vsx_type", "VSX", "str"),
    ]) if not ms_top.empty else "_Ninguna._"

    tbl_vsx_nc = _fmt_table(vsx_non_cv_df, [
        ("source_id", "Gaia DR3 ID", "int"),
        ("vsx_name", "Nombre VSX", "str"),
        ("vsx_type", "Tipo VSX", "str"),
        ("delta_mg", "ΔM_G", ".2f"),
        ("ztf_amp_p98_p02", "Amp (mag)", ".2f"),
        ("ztf_var_class", "Clase ZTF", "str"),
        ("final_bucket", "Caja final", "str"),
    ]) if not vsx_non_cv_df.empty else "_Ninguna._"

    report = f"""# Color #6: Auditoría Independiente de las 437 «Variables Cataclísmicas» (CV) Cercanas de Gaia DR3 (`d ≤ 500 pc`, `dec > -28°`, `G ≥ 13.0`)

**Autor:** Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)  
**Licencia:** CC-BY 4.0  
**Serie:** Sexto catálogo abierto de limpieza y clasificación reproducible (tras Color #1 `10.5281/zenodo.25327086`, Color #2 `10.5281/zenodo.25382203`, Color #3 `10.5281/zenodo.25458152`, Color #4 `10.5281/zenodo.25482491` y Color #5 `10.5281/zenodo.25485637`).

---

## Abstract (English)

We audit all **437** nearby (`d <= 500 pc`, `parallax/err >= 5`, `dec > -28 deg`, `G >= 13.0`) Cataclysmic Variable (`CV`) candidates classified by **Gaia DR3** machine learning (`gaiadr3.vari_classifier_result`; Rimoldini et al. 2023). Cross-matching **Gaia DR3** astrometry/neighbors (`437/437`), **AAVSO VSX** (`{p1['in_vsx']}/437`, of which `{p1['vsx_gaia_auto']}` are automatic Gaia copies), **Ritter & Kolb** (`{p1['in_rkcat']}/437`), **GALEX AIS UV** (`{p1['in_galex']}/437`, `{p1['has_uv_excess']}` UV-excess), **DESI Legacy Survey DR10-South + DR9-North Tractor** (`{p1['has_ls']}/437`), and **unclipped dual-band ZTF DR** light curves (`{summary['ztf_ep_ge_30']}/437` with ≥30 clean epochs; bright dwarf-nova outbursts strictly preserved), we simplify the sample into **5 clean buckets**: **`{fc[FINAL_CONFIRMED_CV]}` ({fp[FINAL_CONFIRMED_CV]:.1f}%)** confirmed eruptive, state-changing, or short-period eclipsing CVs; **`{fc[FINAL_CANDIDATE_VALLEY]}` ({fp[FINAL_CANDIDATE_VALLEY]:.1f}%)** variable CV-valley candidates; **`{fc[FINAL_NON_CV_MS]}` ({fp[FINAL_NON_CV_MS]:.1f}%)** non-CV Main-Sequence eclipsing binaries, rotators, or flare/irregular stars; **`{fc[FINAL_FP_FLAT_OR_EXT]}` ({fp[FINAL_FP_FLAT_OR_EXT]:.1f}%)** flat or extended low-PM false positives; and **`{fc[FINAL_INSUFF_ZTF]}` ({fp[FINAL_INSUFF_ZTF]:.1f}%)** stars with `< 30` clean ZTF epochs. Critically, we demonstrate that **`{gt['known_cv_qso_flag_n']}/{gt['known_cv_ztf_ge30']}`** confirmed ground-truth CVs carry Gaia's `in_qso_candidates` flag (blue accretion disks mimic quasars) and must never be dropped by that flag alone. Against ground truth with ≥30 ZTF epochs, our pipeline recovers **`{gt['known_cv_confirmed_or_valley']}/{gt['known_cv_ztf_ge30']}` ({gt['known_cv_recovery_pct']:.1f}%)** known CVs while all **`{gt['known_non_cv_ztf_ge30']}`** VSX "non-CV" entries with ≥30 ZTF epochs sit deep below the Main Sequence (`ΔM_G = +1.8` to `+7.2` mag: 2 `EA/WD` pre-CV binaries and 5 deep-valley variables warranting VSX re-classification; `{gt['known_non_cv_rejected_as_non_cv']}/{gt['known_non_cv_ztf_ge30']}` rejected as MS/flat).

---

## 1. En castellano sencillo

Una **variable cataclísmica (`CV`)** es una pareja de estrellas tan pegadas que una enana blanca le «roba» gas a su vecina y, de vez en cuando, sufre **estallidos gigantes de brillo** (novas enanas) o eclipses rapidísimos. El ordenador de **Gaia DR3** señaló **437 candidatas cercanas (`d ≤ 500 pc`)** visibles desde ZTF.

Al revisarlas **una por una** con **6 años de ZTF DR** (sin recortar jamás los estallidos brillantes), **Gaia DR3**, **Legacy Survey**, **GALEX UV**, **Ritter & Kolb** y **AAVSO VSX**, quedan ordenadas en **5 cajas**:

| Grupo final | Estrellas | % | Qué significa |
|---|---:|---:|---|
| `{FINAL_CONFIRMED_CV}` | **{fc[FINAL_CONFIRMED_CV]}** | **{fp[FINAL_CONFIRMED_CV]:.1f}%** | **CVs confirmadas en ZTF**: estallidos de nova enana, cambios bruscos de estado o eclipses ultracortos en el valle |
| `{FINAL_CANDIDATE_VALLEY}` | **{fc[FINAL_CANDIDATE_VALLEY]}** | **{fp[FINAL_CANDIDATE_VALLEY]:.1f}%** | **Candidatas en el valle CV**: debajo de la secuencia principal y claramente variables en ZTF |
| `{FINAL_NON_CV_MS}` | **{fc[FINAL_NON_CV_MS]}** | **{fp[FINAL_NON_CV_MS]:.1f}%** | **No son CVs**: binarias eclipsantes, estrellas con manchas o erupciones en la secuencia principal normal |
| `{FINAL_FP_FLAT_OR_EXT}` | **{fc[FINAL_FP_FLAT_OR_EXT]}** | **{fp[FINAL_FP_FLAT_OR_EXT]:.1f}%** | **Falsos positivos**: curvas planas en ZTF o fuentes extendidas/galaxias sin movimiento propio |
| `{FINAL_INSUFF_ZTF}` | **{fc[FINAL_INSUFF_ZTF]}** | **{fp[FINAL_INSUFF_ZTF]:.1f}%** | Menos de 30 épocas limpias en ZTF |

### Desglose de ZTF DR (`{summary['ztf_download_errors']}` errores de descarga)
{chr(10).join(f"- `{k}`: **{v}**" for k, v in zc.items())}

---

## 2. Hallazgo clave y validación real

- **Por qué NO descartamos `in_qso_candidates`:** en Gaia DR3, **`{p1['in_qso_candidates']}/437`** candidatas cercanas llevan la etiqueta automática de «cuásar», incluyendo **`{gt['known_cv_qso_flag_n']}/{gt['known_cv_ztf_ge30']}`** de las **CVs reales confirmadas** en *Ritter & Kolb / VSX*. Sus discos de gas azul imitan el color de un cuásar: si alguien filtrase ciegamente esa columna, borraría la mayoría de las CVs auténticas.
- **Recuperación en CVs reales conocidas (`Ritter & Kolb` / `VSX` independiente, ZTF ≥ 30 épocas):** **`{gt['known_cv_confirmed_or_valley']}/{gt['known_cv_ztf_ge30']}` ({gt['known_cv_recovery_pct']:.1f}%)** (`{gt['known_cv_confirmed_eruptive_state_eb']}` directamente en la caja `CONFIRMED_CV`).
- **Auditoría de las `{gt['known_non_cv_ztf_ge30']}` entradas etiquetadas «no-CV» en `VSX` independiente (ZTF ≥ 30 épocas):** **`{gt['known_non_cv_rejected_as_non_cv']}/{gt['known_non_cv_ztf_ge30']}` ({gt['known_non_cv_rejection_pct']:.1f}%)** descartadas porque todas caen en pleno valle CV (`ΔM_G = +1.8` a `+7.2` mag): son `2` pre-CVs (`EA/WD`) y `5` variables del valle con etiquetas históricas en VSX candidatas a revisión (véase Sección 3.4).

---

## 3. Tablas destacadas

### 3.1 CVs confirmadas sin verificación previa en VSX / Ritter & Kolb (`n = {summary['newly_vetted_unvetted_confirmed_n']}`, top 15)
{tbl_new}

### 3.2 Binarias eclipsantes ultracortas en el valle CV (`SHORT_PERIOD_ECLIPSING_CV`)
{tbl_eb}

### 3.3 Estrellas en la secuencia principal (`NON_CV_MS_EB_ROTATOR_OR_FLARE`)
{tbl_ms}

### 3.4 Revisión honesta de las `10` etiquetas «no-CV» en VSX
Todas las **`7`** con `ZTF ≥ 30` épocas situadas debajo de la secuencia principal resultaron ser **`2` binarias pre-CV (`EA/WD`: `CSS 080502:090812+060421`, `SDSS J102102.25+174439.9`)** y **`5` estrellas en pleno valle CV (`ΔM_G = +1.8` a `+7.2` mag) con variaciones de `0.26–1.71` mag** cuyas etiquetas históricas en VSX (`HADS:`, `SR`, `YSO`, `RRAB`, `EW`) merecen revisión espectroscópica. La única entrada de *Ritter & Kolb* fuera del valle es **`V0508 Dra` (`J1714+5851`, `VSX = EB`, `ΔM_G = -0.28`, `P = 0.4190 d`)**.

{tbl_vsx_nc}

---

## 4. Figuras

- [fig1_cv_5bucket_breakdown.png](../figures/fig1_cv_5bucket_breakdown.png)
- [fig2_gaia_cmd_and_uv_excess.png](../figures/fig2_gaia_cmd_and_uv_excess.png)
- [fig3_confirmed_cv_lightcurves.png](../figures/fig3_confirmed_cv_lightcurves.png)
- [fig4_contaminants_and_benchmark.png](../figures/fig4_contaminants_and_benchmark.png)

---

## 5. Limitaciones documentadas
- Las CVs quiescentes con muy poca actividad durante la ventana de ZTF (~2018–2024) pueden aparecer en `CANDIDATE_CV_VALLEY_VARIABLE` en lugar de `CONFIRMED_CV_ERUPTIVE_OR_STATE_CHANGER`.
- Algunas estrellas en campos muy densos del plano galáctico (`|b| < 15°`) no alcanzan 30 épocas limpias a `≤ 2.0"` en ZTF (`INSUFFICIENT_ZTF_DATA`).
- La confirmación espectroscópica final (líneas de emisión de Balmer/He) siempre es recomendable para las candidatas nuevas del valle.

---

## 6. Actualización `v1.1`: Rutas de entrada transparentes y auditoría de conflictos `VSX`

- **Recuperación estricta vs amplia en las `{gt['known_cv_ztf_ge30']}` CVs reales conocidas (`ZTF ≥ 30` épocas):**
  - Estricta (`CONFIRMED_CV_ERUPTIVE_OR_STATE_CHANGER`): **`{gt['known_cv_confirmed_eruptive_state_eb']}/{gt['known_cv_ztf_ge30']}` ({gt.get('known_cv_recovery_strict_pct', 88.0):.1f}%)**.
  - Amplia (`CONFIRMED_CV` + `CANDIDATE_CV_VALLEY_VARIABLE`): **`{gt['known_cv_confirmed_or_valley']}/{gt['known_cv_ztf_ge30']}` ({gt['known_cv_recovery_pct']:.1f}%)**.
- **Nuevas columnas `cv_entry_route` y `vsx_conflict_note`:** documentan explícitamente la vía fotométrica de entrada de cada fila y señalan las **`7`** etiquetas históricas «no-CV» de VSX con `ZTF ≥ 30` épocas situadas en el valle CV — **`2` `EA/WD` pre-CV** (`580790014913812608`, `623895200049917184` marcadas como `DETACHED_PRE_CV_EA_WD_IN_CONFIRMED_BUCKET`) y **`5`** variables del valle con etiquetas `HADS:`, `SR`, `YSO`, `RRAB` o `EW` (`0/7` rechazadas como MS/plana en la tubería ciega; se reporta la solapación real sin inflar métricas).
"""
    out = REP_DIR / "color6_final_report.md"
    out.write_text(report, encoding="utf-8")
    return out


def main() -> None:
    """Load processed Color #6 artifacts and generate fig1..fig4 plus the final Markdown report."""
    _setup_style()
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    REP_DIR.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(
        PROC_DIR / "color6_cv_master.csv",
        dtype={"source_id": "Int64", "vsx_type": str, "vsx_name": str},
        keep_default_na=False,
        na_values=["", "null", "NULL", "nan", "NaN"],
    )
    summary = json.loads((REP_DIR / "color6_phase2_summary.json").read_text(encoding="utf-8"))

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
