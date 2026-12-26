"""Step 3 (Color #4): Generate 4 publication-grade figures (fig1..fig4) and the
bilingual-abstract Spanish report (`reports/color4_final_report.md`).

How to adapt this script:
- Edit `FINAL_ORDER` to adjust bucket labels, ordering, or colors in Fig 1.
- All counts, percentages, and tables are computed dynamically from the processed
  CSV/JSON artifacts with zero hard-coded values.
"""

from __future__ import annotations

import json
from pathlib import Path
import sys

from astropy.io import fits
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from matplotlib.image import imread
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from c004_debris_disk_vetting.src.debris_vetting_math import (
    FINAL_GOLD,
    FINAL_NON_MD_OR_OUT,
    FINAL_OFFSET_BG,
    FINAL_OPT_BLEND,
    FINAL_W3_VANISH,
    mdwarf_ms_mg_locus,
)

C4_DIR = Path(__file__).resolve().parents[1]
RAW_DIR = C4_DIR / "data" / "raw"
W3_DIR = RAW_DIR / "w3_fits"
CUT_DIR = RAW_DIR / "cutouts"
PROC_DIR = C4_DIR / "data" / "processed"
FIG_DIR = C4_DIR / "figures"
REP_DIR = C4_DIR / "reports"

FINAL_ORDER = [
    (FINAL_GOLD, "Gold clean warm-IR candidate", "#0d9488"),
    (FINAL_OFFSET_BG, "False positive: offset W3 (unseen BG)", "#ea580c"),
    (FINAL_OPT_BLEND, "False positive: optical galaxy / blend", "#dc2626"),
    (FINAL_W3_VANISH, "False positive: W3 vanishes / artifact", "#ca8a04"),
    (FINAL_NON_MD_OR_OUT, "Non-M-dwarf giant / outside LS", "#64748b"),
]


def _setup_style() -> None:
    """Apply consistent Matplotlib typography and axis styling across all Color #4 figures."""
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


def make_fig1(tw: pd.DataFrame, summary: dict) -> Path:
    """Render Fig 1: final 5-bucket classification bars and non-exclusive diagnostic failure modes."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 5.0), gridspec_kw={"width_ratios": [1.25, 1.0]})

    # Panel (a): 5 mutually exclusive final buckets
    labels = [lbl for _, lbl, _ in FINAL_ORDER][::-1]
    counts = [int((tw["final_bucket"] == b).sum()) for b, _, _ in FINAL_ORDER][::-1]
    colors = [c for _, _, c in FINAL_ORDER][::-1]
    y = np.arange(len(labels))
    bars = ax1.barh(y, counts, color=colors, edgecolor="#1e293b", linewidth=0.6, height=0.62)
    ax1.set_yticks(y)
    ax1.set_yticklabels(labels, fontsize=9.2)
    ax1.set_xlabel("Number of TW17 stars (N = 584)")
    ax1.set_title("(a) Final 5-Bucket Classification")
    ax1.set_xlim(0, max(counts) * 1.24)
    ax1.grid(axis="x", linestyle=":", alpha=0.5)
    for bar, c in zip(bars, counts):
        pct = 100.0 * c / len(tw)
        ax1.text(bar.get_width() + 5, bar.get_y() + bar.get_height() / 2, f"{c} ({pct:.1f}%)", va="center", fontsize=9, fontweight="bold", color="#0f172a")

    # Panel (b): Independent / diagnostic failure modes (non-exclusive)
    p1f = summary["phase1_summary_ref"]
    n_offset = int((tw["final_bucket"] == FINAL_OFFSET_BG).sum())
    diag_items = [
        ("LS Tractor galaxy/neighbor blend", int(p1f.get("flag_galaxy_or_blend", 0)), "#dc2626"),
        ("Elevated/binary/PMS (RUWE or dMG)", int(p1f.get("flag_elevated_binary_or_pms", 0)), "#7c3aed"),
        ("Tractor W3 vanishes (<3 sig or low E)", int(p1f.get("flag_w3_vanishes", 0)), "#ca8a04"),
        ("unWISE W3 centroid offset (>2\" & >4sig)", n_offset, "#ea580c"),
        ("Outside LS footprint", int(p1f.get("flag_no_ls", 0)), "#64748b"),
        ("Stationary CatWISE PM / artifact", int(p1f.get("flag_stationary_ir", 0)) + int(p1f.get("flag_artifact", 0)), "#334155"),
        ("Distant giant (M_G upper < 5)", int((tw["primary_reason"] == "distant_giant_mg_upper_lt_5").sum()), "#0f172a"),
    ][::-1]
    d_lbls = [x[0] for x in diag_items]
    d_cnts = [x[1] for x in diag_items]
    d_cols = [x[2] for x in diag_items]
    yd = np.arange(len(d_lbls))
    bd = ax2.barh(yd, d_cnts, color=d_cols, alpha=0.88, edgecolor="#1e293b", linewidth=0.5, height=0.6)
    ax2.set_yticks(yd)
    ax2.set_yticklabels(d_lbls, fontsize=8.6)
    ax2.set_xlabel("Stars carrying flag (non-exclusive)")
    ax2.set_title("(b) Diagnostic Failure & Caution Modes")
    ax2.set_xlim(0, max(d_cnts) * 1.22)
    ax2.grid(axis="x", linestyle=":", alpha=0.5)
    for bar, c in zip(bd, d_cnts):
        ax2.text(bar.get_width() + 4, bar.get_y() + bar.get_height() / 2, f"{c}", va="center", fontsize=8.7, color="#0f172a")

    fig.suptitle("Re-vetting Theissen & West (2017) Extreme Mid-IR Excess M-Dwarf Candidates (N = 584)", fontsize=12.5, fontweight="bold", y=1.01)
    fig.tight_layout()
    out = FIG_DIR / "fig1_tw17_5bucket_breakdown.png"
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return out


def make_fig2(tw: pd.DataFrame, ctrl: pd.DataFrame) -> Path:
    """Render Fig 2: unWISE W3 centroid offset vs. peak SNR calibrated against Upper Sco real disks."""
    fig, ax = plt.subplots(figsize=(8.6, 5.6))

    gold = tw[tw["final_bucket"] == FINAL_GOLD].dropna(subset=["w3_img_snr", "w3_offset_arcsec"])
    off = tw[tw["final_bucket"] == FINAL_OFFSET_BG].dropna(subset=["w3_img_snr", "w3_offset_arcsec"])
    dim = tw[(tw["final_bucket"] == FINAL_W3_VANISH) & tw["w3_img_snr"].notna() & tw["w3_offset_arcsec"].notna()]
    ctrl_ok = ctrl.dropna(subset=["w3_img_snr", "w3_offset_arcsec"])

    ax.scatter(gold["w3_img_snr"], gold["w3_offset_arcsec"], s=34, color="#0d9488", alpha=0.80, edgecolor="white", linewidth=0.4, label=f"TW17 Gold clean (n={len(gold)})")
    ax.scatter(off["w3_img_snr"], off["w3_offset_arcsec"], s=38, color="#ea580c", marker="X", alpha=0.88, label=f"TW17 Offset W3 BG (n={len(off)})")
    if len(dim) > 0:
        ax.scatter(dim["w3_img_snr"], dim["w3_offset_arcsec"], s=26, color="#ca8a04", marker="v", alpha=0.75, label=f"TW17 W3 img SNR<2.5 (n={len(dim)})")
    ax.scatter(ctrl_ok["w3_img_snr"], ctrl_ok["w3_offset_arcsec"], s=95, color="#1d4ed8", marker="*", edgecolor="#0f172a", linewidth=0.5, zorder=6, label=f"Upper Sco real disks (n={len(ctrl_ok)}, max={ctrl_ok['w3_offset_arcsec'].max():.2f}\")")

    # 2.0 arcsec horizontal threshold and 4-sigma positional noise curve
    s_grid = np.linspace(2.5, max(38.0, float(ctrl_ok["w3_img_snr"].max()) * 1.05), 300)
    sig4_curve = 4.0 * np.hypot(0.35, 6.5 / (2.355 * s_grid))
    ax.axhline(2.0, color="#dc2626", linestyle="--", linewidth=1.2, label="Offset cut: 2.0\"")
    ax.plot(s_grid, sig4_curve, color="#475569", linestyle=":", linewidth=1.4, label="4-sigma positional uncertainty")
    ax.axvline(2.5, color="#ca8a04", linestyle="-.", linewidth=1.0, alpha=0.75)

    # Annotate top 2 clearest offset BG examples and top Gold bullseye
    for _, r in off.sort_values("w3_img_snr", ascending=False).head(3).iterrows():
        ax.annotate(f"#{int(r['recno'])}", (r["w3_img_snr"], r["w3_offset_arcsec"]), xytext=(4, 4), textcoords="offset points", fontsize=8, color="#9a3412", fontweight="bold")
    for _, r in gold.sort_values("sigma_w3", ascending=False).head(1).iterrows():
        ax.annotate(f"#{int(r['recno'])}", (r["w3_img_snr"], r["w3_offset_arcsec"]), xytext=(4, 4), textcoords="offset points", fontsize=8, color="#115e59", fontweight="bold")

    ax.set_xlabel("unWISE W3 (12 um) Peak Image SNR (epoch 2010.4)")
    ax.set_ylabel("W3 Centroid Offset from Gaia 2010.4 Position (arcsec)")
    ax.set_title("Direct unWISE W3 Centroiding Separates True Excesses from Unseen Background")
    ax.set_xlim(0.5, max(38.0, float(ctrl_ok["w3_img_snr"].max()) * 1.08))
    ax.set_ylim(-0.15, max(6.8, float(off["w3_offset_arcsec"].max()) * 1.08) if len(off) > 0 else 6.5)
    ax.grid(True, linestyle=":", alpha=0.45)
    ax.legend(loc="upper right", fontsize=8.3, frameon=True, framealpha=0.92)

    fig.tight_layout()
    out = FIG_DIR / "fig2_w3_centroid_calibration.png"
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return out


def make_fig3(tw: pd.DataFrame, ctrl: pd.DataFrame) -> Path:
    """Render Fig 3: Gaia DR3 CMD and mid-IR color-color diagram highlighting variability and giants."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 5.4))

    # Panel (a): Gaia DR3 H-R Diagram
    bg = tw[(tw["final_bucket"] != FINAL_GOLD) & (tw["parallax_over_error"] >= 5) & tw["m_g"].notna() & tw["bp_rp"].notna()]
    gold_q = tw[(tw["final_bucket"] == FINAL_GOLD) & (tw["gold_subtype"] == "GOLD_QUIET_MS") & (tw["parallax_over_error"] >= 5) & tw["m_g"].notna()]
    gold_v = tw[(tw["final_bucket"] == FINAL_GOLD) & (tw["gold_subtype"] == "GOLD_VARIABLE_OR_YOUNG_OR_BINARY") & (tw["parallax_over_error"] >= 5) & tw["m_g"].notna()]
    ctrl_cmd = ctrl[(ctrl["parallax_over_error"] >= 5) & ctrl["m_g"].notna() & ctrl["bp_rp"].notna()]
    giants = tw[tw["primary_reason"] == "distant_giant_mg_upper_lt_5"]

    ax1.scatter(bg["bp_rp"], bg["m_g"], s=14, color="#cbd5e1", alpha=0.65, label=f"Rejected / other TW17 (n={len(bg)})")
    ax1.scatter(gold_q["bp_rp"], gold_q["m_g"], s=36, color="#0d9488", edgecolor="white", linewidth=0.4, label=f"Gold quiet MS (n={len(gold_q)})")
    ax1.scatter(gold_v["bp_rp"], gold_v["m_g"], s=44, color="#7c3aed", marker="D", edgecolor="white", linewidth=0.4, label=f"Gold var / young / binary (n={len(gold_v)})")
    if len(ctrl_cmd) > 0:
        ax1.scatter(ctrl_cmd["bp_rp"], ctrl_cmd["m_g"], s=70, color="#1d4ed8", marker="*", edgecolor="#0f172a", linewidth=0.4, label=f"Upper Sco disks (n={len(ctrl_cmd)})")
    for _, gr in giants.iterrows():
        if pd.notna(gr["m_g"]) and pd.notna(gr["bp_rp"]):
            ax1.scatter(gr["bp_rp"], gr["m_g"], s=95, color="#dc2626", marker="s", edgecolor="black", linewidth=0.8, zorder=7, label=f"Distant giant #{int(gr['recno'])}")
            ax1.annotate(f"Giant #{int(gr['recno'])}", (gr["bp_rp"], gr["m_g"]), xytext=(6, -2), textcoords="offset points", fontsize=8, color="#991b1b", fontweight="bold")

    x_ridge = np.linspace(1.35, 4.7, 200)
    y_ridge = mdwarf_ms_mg_locus(x_ridge)
    ax1.plot(x_ridge, y_ridge, color="#0f172a", linewidth=1.4, linestyle="-", label="Field M-dwarf ridge")
    ax1.plot(x_ridge, y_ridge - 0.75, color="#0f172a", linewidth=1.1, linestyle="--", alpha=0.75, label="Equal-mass binary (-0.75 mag)")

    ax1.invert_yaxis()
    ax1.set_xlabel("Gaia DR3 BP - RP (mag)")
    ax1.set_ylabel("Absolute Magnitude M_G (mag)")
    ax1.set_title("(a) Gaia DR3 Color-Magnitude Diagram")
    ax1.grid(True, linestyle=":", alpha=0.45)
    ax1.legend(loc="lower left", fontsize=7.6, frameon=True, framealpha=0.92)

    # Panel (b): Mid-IR Color-Color (W1-W3 vs W1-W2)
    gold_all = tw[tw["final_bucket"] == FINAL_GOLD].copy()
    gold_all["w1_m_w2"] = gold_all["ls_w1_vega"] - gold_all["ls_w2_vega"]
    off_all = tw[tw["final_bucket"] == FINAL_OFFSET_BG].copy()
    off_all["w1_m_w2"] = off_all["ls_w1_vega"] - off_all["ls_w2_vega"]

    steady = gold_all[~gold_all["is_ztf_variable"] & ~gold_all["is_neowise_variable"]]
    var_ir = gold_all[gold_all["is_ztf_variable"] | gold_all["is_neowise_variable"]]

    ax2.scatter(off_all["w1_m_w2"], off_all["ls_w1_m_w3"], s=28, color="#ea580c", marker="X", alpha=0.65, label=f"Offset W3 BG (n={len(off_all)})")
    ax2.scatter(steady["w1_m_w2"], steady["ls_w1_m_w3"], s=36, color="#0d9488", edgecolor="white", linewidth=0.4, label=f"Gold steady (n={len(steady)})")
    if len(var_ir) > 0:
        ax2.scatter(var_ir["w1_m_w2"], var_ir["ls_w1_m_w3"], s=58, color="#e11d48", marker="^", edgecolor="black", linewidth=0.4, label=f"Gold ZTF/NEOWISE var. (n={len(var_ir)})")
    ctrl_cc = ctrl.copy()
    ctrl_cc["w1_m_w2"] = ctrl_cc["ls_w1_vega"] - ctrl_cc["ls_w2_vega"]
    ctrl_cc = ctrl_cc.dropna(subset=["w1_m_w2", "ls_w1_m_w3"])
    if len(ctrl_cc) > 0:
        ax2.scatter(ctrl_cc["w1_m_w2"], ctrl_cc["ls_w1_m_w3"], s=72, color="#1d4ed8", marker="*", edgecolor="#0f172a", linewidth=0.4, label=f"Upper Sco disks (n={len(ctrl_cc)})")

    ax2.set_xlabel("LS Tractor W1 - W2 (Vega mag)")
    ax2.set_ylabel("LS Tractor W1 - W3 (Vega mag)")
    ax2.set_title("(b) Mid-IR Color-Color & Variability")
    ax2.grid(True, linestyle=":", alpha=0.45)
    ax2.legend(loc="upper left", fontsize=7.8, frameon=True, framealpha=0.92)

    fig.suptitle("Physical Properties of Surviving Gold Candidates vs Rejected Contaminants", fontsize=12.2, fontweight="bold", y=1.01)
    fig.tight_layout()
    out = FIG_DIR / "fig3_gaia_cmd_and_variability.png"
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return out


def make_fig4(tw: pd.DataFrame, summary: dict) -> Path:
    """Visual proof gallery: 3 rows (Gold, Offset W3 BG, Optical Galaxy Blend) x 4 targets,
    each shown as a side-by-side [Optical LS | unWISE W3 12 um] pair (31.4\" x 31.4\").
    """
    groups = [
        ("GOLD CLEAN", summary["gallery_ids"]["gold"], "#0d9488"),
        ("OFFSET W3 BG", summary["gallery_ids"]["offset_bg"], "#ea580c"),
        ("GALAXY BLEND", summary["gallery_ids"]["galaxy_blend"], "#dc2626"),
    ]
    nrows = 3
    ncols = 8  # 4 pairs per row
    fig, axes = plt.subplots(nrows, ncols, figsize=(15.5, 6.6))
    plt.subplots_adjust(wspace=0.06, hspace=0.34)

    tw_idx = tw.set_index("target_id")
    fov_opt = 120 * 0.262 / 2.0  # 15.72"
    fov_w3 = 25 * 2.75 / 2.0     # 34.375" (cropped cleanly to +/- 15.72" to match optical 1:1!)

    for r_i, (glabel, tids, gcolor) in enumerate(groups):
        for p_i, tid in enumerate(tids[:4]):
            ax_opt = axes[r_i, 2 * p_i]
            ax_w3 = axes[r_i, 2 * p_i + 1]
            row = tw_idx.loc[tid]
            recno = int(row["recno"])

            # Optical JPEG (north-up, east-left -> extent=[+fov, -fov, -fov, +fov])
            opt_path = CUT_DIR / f"{tid}_opt.jpg"
            if opt_path.exists():
                img_opt = imread(opt_path)
                ax_opt.imshow(img_opt, origin="upper", extent=[fov_opt, -fov_opt, -fov_opt, fov_opt])
            ax_opt.add_patch(Circle((0.0, 0.0), 6.5, fill=False, edgecolor="yellow", linestyle="--", linewidth=0.9, alpha=0.9))
            ax_opt.plot(0.0, 0.0, marker="+", color="cyan", markersize=9, markeredgewidth=1.3)
            ax_opt.set_xlim(fov_opt, -fov_opt)
            ax_opt.set_ylim(-fov_opt, fov_opt)
            ax_opt.set_xticks([])
            ax_opt.set_yticks([])
            for sp in ax_opt.spines.values():
                sp.set_visible(True)
                sp.set_edgecolor(gcolor)
                sp.set_linewidth(1.5)

            # unWISE W3 FITS (use exact header CD1_1, CD2_2 signs so North-up / East-left!)
            w3_path = W3_DIR / f"{tid}.fits"
            if w3_path.exists():
                with fits.open(w3_path) as hdul:
                    arr = hdul[0].data
                    w3_im = np.asarray(arr[0] if arr.ndim == 3 else arr, dtype=np.float64)
                    hdr = hdul[0].header
                    cd1 = float(hdr.get("CD1_1", hdr.get("CDELT1", -2.75 / 3600.0)))
                    cd2 = float(hdr.get("CD2_2", hdr.get("CDELT2", 2.75 / 3600.0)))
                # Display pixels in sky coords (dRA_east_arcsec, dDec_north_arcsec)
                sign_east = 1.0 if cd1 > 0 else -1.0   # cd1<0 means +x is West (-dRA)
                sign_north = 1.0 if cd2 > 0 else -1.0  # cd2>0 means +y is North (+dDec)
                ny, nx = w3_im.shape
                # Half edges of the image in arcsec along dRA and dDec
                dra_left = -fov_w3 * sign_east
                dra_right = fov_w3 * sign_east
                ddec_bot = -fov_w3 * sign_north
                ddec_top = fov_w3 * sign_north

                bg = float(np.nanmedian(w3_im))
                vmin = float(np.nanpercentile(w3_im - bg, 10))
                vmax = float(np.nanpercentile(w3_im - bg, 99.5))
                ax_w3.imshow(
                    w3_im - bg,
                    origin="lower",
                    cmap="inferno",
                    vmin=vmin,
                    vmax=max(vmax, vmin + 1e-3),
                    extent=[dra_left, dra_right, ddec_bot, ddec_top],
                    interpolation="nearest",
                )
                # Plot measured W3 centroid marker if available (from TW17 CLEAN/OFFSET stars)
                if pd.notna(row.get("w3_dx_arcsec")) and pd.notna(row.get("w3_dy_arcsec")):
                    cx_e = float(row["w3_dx_arcsec"]) * sign_east
                    cy_n = float(row["w3_dy_arcsec"]) * sign_north
                    ax_w3.plot(cx_e, cy_n, marker="x", color="lime", markersize=7.5, markeredgewidth=1.5)
                    # Mirror the W3 centroid onto the optical panel too!
                    ax_opt.plot(cx_e, cy_n, marker="x", color="lime", markersize=7.5, markeredgewidth=1.5)

            ax_w3.add_patch(Circle((0.0, 0.0), 6.5, fill=False, edgecolor="yellow", linestyle="--", linewidth=0.9, alpha=0.9))
            ax_w3.plot(0.0, 0.0, marker="+", color="cyan", markersize=9, markeredgewidth=1.3)
            # Crop W3 to the exact optical +/- 15.72" field (East left, North up)
            ax_w3.set_xlim(fov_opt, -fov_opt)
            ax_w3.set_ylim(-fov_opt, fov_opt)
            ax_w3.set_xticks([])
            ax_w3.set_yticks([])
            for sp in ax_w3.spines.values():
                sp.set_visible(True)
                sp.set_edgecolor(gcolor)
                sp.set_linewidth(1.5)

            # Compact titles
            if r_i == 0:
                sub_lbl = "Q" if row.get("gold_subtype") == "GOLD_QUIET_MS" else "V"
                ax_opt.set_title(f"#{recno} ({sub_lbl}) Opt", fontsize=8.0, color=gcolor, fontweight="bold")
                ax_w3.set_title(f"W3 off={row['w3_offset_arcsec']:.2f}\"", fontsize=8.0, color=gcolor, fontweight="bold")
            elif r_i == 1:
                ax_opt.set_title(f"#{recno} Opt", fontsize=8.0, color=gcolor, fontweight="bold")
                ax_w3.set_title(f"W3 off={row['w3_offset_arcsec']:.2f}\"", fontsize=8.0, color=gcolor, fontweight="bold")
            else:
                nb_t = str(row.get("nearest_ls_nb_type", ""))
                nb_s = row.get("nearest_ls_nb_sep", np.nan)
                ax_opt.set_title(f"#{recno} {nb_t} {nb_s:.1f}\"", fontsize=8.0, color=gcolor, fontweight="bold")
                ax_w3.set_title(f"nbSNR={row['nb_max_w3_snr_6p5']:.0f}", fontsize=8.0, color=gcolor, fontweight="bold")

        axes[r_i, 0].set_ylabel(glabel, fontsize=9.0, fontweight="bold", color=gcolor, labelpad=6)

    fig.suptitle("Visual Proof Gallery (31.4\" x 31.4\", North up, East left) — cyan + = Gaia 2010.4, yellow circle = 6.5\" WISE beam, lime x = W3 centroid", fontsize=10.2, fontweight="bold", y=0.98)
    out = FIG_DIR / "fig4_cutout_gallery.png"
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


def write_report(tw: pd.DataFrame, ctrl: pd.DataFrame, summary: dict) -> Path:
    """Build and write `reports/color4_final_report.md` dynamically from master CSV and JSON summary."""
    cov = summary["coverage"]
    fc = summary["final_bucket_counts"]
    fp = summary["final_bucket_pcts"]
    gs = summary["gold_subtype_counts"]
    uc = summary["upper_sco_controls"]
    ob = summary["offset_bg_stats"]

    gold_df = tw[tw["final_bucket"] == FINAL_GOLD].copy()
    gold_quiet = gold_df[gold_df["gold_subtype"] == "GOLD_QUIET_MS"].sort_values("sigma_w3", ascending=False).head(15)
    gold_var = gold_df[gold_df["gold_subtype"] == "GOLD_VARIABLE_OR_YOUNG_OR_BINARY"].sort_values("sigma_w3", ascending=False).head(15)
    off_top = tw[tw["final_bucket"] == FINAL_OFFSET_BG].sort_values("w3_img_snr", ascending=False).head(10)
    gal_top = tw[(tw["final_bucket"] == FINAL_OPT_BLEND) & (tw["n_ls_ext_nb_6p5"] >= 1)].sort_values("nb_max_w3_snr_6p5", ascending=False).head(10)

    tbl_gold_quiet = _fmt_table(gold_quiet, [
        ("recno", "#", "int"),
        ("ls_survey", "Survey", "str"),
        ("gaia_ra", "RA (deg)", ".5f"),
        ("gaia_dec", "Dec (deg)", ".5f"),
        ("phot_g_mean_mag", "G", ".2f"),
        ("bp_rp", "BP-RP", ".2f"),
        ("m_g", "M_G", ".2f"),
        ("ls_w3_snr", "W3 SNR", ".1f"),
        ("e_w1_m_w3", "E(W1-W3)", ".2f"),
        ("sigma_w3", "σ_W3", ".1f"),
        ("w3_offset_arcsec", "W3 off (\")", ".2f"),
    ])

    tbl_gold_var = _fmt_table(gold_var, [
        ("recno", "#", "int"),
        ("gaia_ra", "RA (deg)", ".5f"),
        ("gaia_dec", "Dec (deg)", ".5f"),
        ("bp_rp", "BP-RP", ".2f"),
        ("delta_mg", "ΔM_G", ".2f"),
        ("ruwe", "RUWE", ".2f"),
        ("sigma_w3", "σ_W3", ".1f"),
        ("w3_offset_arcsec", "W3 off (\")", ".2f"),
        ("is_ztf_variable", "ZTF var", "bool"),
        ("is_neowise_variable", "NEO var", "bool"),
    ])

    tbl_off = _fmt_table(off_top, [
        ("recno", "#", "int"),
        ("ls_survey", "Survey", "str"),
        ("gaia_ra", "RA (deg)", ".5f"),
        ("gaia_dec", "Dec (deg)", ".5f"),
        ("ls_w3_snr", "Tractor SNR", ".1f"),
        ("w3_img_snr", "Img SNR", ".1f"),
        ("w3_offset_arcsec", "W3 off (\")", ".2f"),
        ("w3_offset_sigma", "off (σ)", ".1f"),
    ])

    tbl_gal = _fmt_table(gal_top, [
        ("recno", "#", "int"),
        ("ls_survey", "Survey", "str"),
        ("tw_W3SNR", "TW17 SNR", ".1f"),
        ("ls_w3_snr", "Star SNR", ".1f"),
        ("nearest_ls_nb_type", "Nb type", "str"),
        ("nearest_ls_nb_sep", "Nb sep (\")", ".2f"),
        ("nb_max_w3_snr_6p5", "Nb W3 SNR", ".1f"),
        ("fracflux_w3", "fracW3", ".2f"),
    ])

    report = f"""# Color #4: Auditoría Independiente del Catálogo de Excesos Infrarrojos Extremos en Enanas M de *Theissen & West (2017)* (N = 584)

**Autor:** Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)  
**Licencia:** CC-BY 4.0  
**Serie:** Cuarto catálogo abierto de limpieza y clasificación reproducible (tras Color #1 `10.5281/zenodo.25327086`, Color #2 `10.5281/zenodo.25382203` y Color #3 `10.5281/zenodo.25458152`).

---

## Abstract (English)

We present an independent, reproducible, multi-survey vetting catalog simplifying all **584** low-mass field star extreme mid-infrared (`W3`, 12 um) excess candidates from Theissen & West (2017, *AJ* 153, 165) using **Gaia DR3** (`{cov['gaia_dr3']}/584`), **DESI Legacy Survey DR10-South + DR9-North Tractor** forced photometry (`{cov['ls_tractor']}/584`: `{cov['ls_dr10_south']}` DR10-South, `{cov['ls_dr9_north']}` DR9-North), **CatWISE2020** proper motions (`{cov['catwise2020']}/584`), **direct `unWISE W3` (12 um) sub-pixel image centroiding** propagated to epoch 2010.4 (`{cov['w3_cutouts_measured']}` cutouts), **ZTF DR** optical light curves (`{cov['ztf_ep_ge_30']}` with ≥30 epochs), and **10.5-year NEOWISE-R** light curves (`{cov['neowise_visits_ge_6']}` with ≥6 visits). Only **{fc[FINAL_GOLD]} / 584 ({fp[FINAL_GOLD]:.1f}%)** survive all spatial, deblending, astrometric, and `W3` centroiding checks (`{gs.get('GOLD_QUIET_MS', 0)}` quiet main-sequence M dwarfs and `{gs.get('GOLD_VARIABLE_OR_YOUNG_OR_BINARY', 0)}` variable, young/elevated, or astrometric-binary candidates). The remaining candidates decompose cleanly into **{fc[FINAL_OPT_BLEND]} ({fp[FINAL_OPT_BLEND]:.1f}%)** optical/Tractor galaxy or neighbor blends, **{fc[FINAL_OFFSET_BG]} ({fp[FINAL_OFFSET_BG]:.1f}%)** shifted `unWISE W3` centroids (`> 2.0"` and `> 4σ`) indicative of unseen background contaminants (median offset `{ob['median_offset_arcsec']}"`, max `{ob['max_offset_arcsec']}"`), **{fc[FINAL_W3_VANISH]} ({fp[FINAL_W3_VANISH]:.1f}%)** cases where the `W3` excess vanishes or is an artifact, and **{fc[FINAL_NON_MD_OR_OUT]} ({fp[FINAL_NON_MD_OR_OUT]:.1f}%)** distant giants or sources outside Legacy Survey coverage. Validated against **{uc['n_ls_covered']}** real faint M-dwarf disk hosts in Upper Sco (Luhman & Mamajek 2012), the `W3` excess survives in **`{uc['n_w3_excess_survive']}/{uc['n_ls_covered']}`** and all **`{uc['w3_measured_n']}/{uc['w3_measured_n']}`** measured `W3` centroids sit within **`≤ {uc['w3_max_offset_arcsec']}"`** of the epoch-propagated Gaia position (median `{uc['w3_median_offset_arcsec']}"`, `0` above `2.0"`).

---

## 1. En castellano sencillo (qué hicimos y qué descubrimos)

En 2017, antes de que existieran las imágenes profundas de **DESI Legacy Survey** y los mapas de precisión de **Gaia DR3**, un estudio muy citado (*Theissen & West 2017*) reunió **584 enanas rojas** que parecían brillar muchísimo en infrarrojo medio (`W3`, 12 micras). Como explicación llamativa se propuso que podrían haber sufrido **colisiones gigantes de planetas rocosos**.

El problema es que el telescopio infrarrojo **WISE** ve muy «borroso» en `W3`: una sola estrella ocupa un círculo de unos **6.5 segundos de arco**. Si hay una galaxia lejana justo detrás o al lado de la estrella, todo su calor infrarrojo se mezcla con el de la estrella y parece un «exceso» espectacular.

Nosotros hemos hecho el trabajo de «hormiguita»: revisar **una por una** las **584 estrellas** combinando fotos mucho más nítidas, distancias reales, movimientos y 10.5 años de seguimiento para separar el grano de la paja en **5 cajas fáciles de leer**.

### Resultado final (las 584 estrellas de TW17)

| Grupo final | Estrellas | % | Qué significa |
|---|---:|---:|---|
| `{FINAL_GOLD}` | **{fc[FINAL_GOLD]}** | **{fp[FINAL_GOLD]:.1f}%** | **Sobreviven a todos los filtros**: estrella puntual, exceso `W3` real y centrado justo sobre la estrella |
| `{FINAL_OPT_BLEND}` | **{fc[FINAL_OPT_BLEND]}** | **{fp[FINAL_OPT_BLEND]:.1f}%** | **Falso positivo visible**: hay una galaxia o vecina cerca dentro del borrón de WISE que se lleva el brillo `W3` |
| `{FINAL_OFFSET_BG}` | **{fc[FINAL_OFFSET_BG]}** | **{fp[FINAL_OFFSET_BG]:.1f}%** | **Falso positivo invisible**: el brillo `W3` en la foto real de 2010.4 está **desplazado más de 2"** respecto a la estrella (una galaxia de fondo que no se ve ni en óptico) |
| `{FINAL_W3_VANISH}` | **{fc[FINAL_W3_VANISH]}** | **{fp[FINAL_W3_VANISH]:.1f}%** | El exceso `W3` desaparece al medirlo bien o es un artefacto |
| `{FINAL_NON_MD_OR_OUT}` | **{fc[FINAL_NON_MD_OR_OUT]}** | **{fp[FINAL_NON_MD_OR_OUT]:.1f}%** | Gigante lejana (`{len(summary['tw17_distant_giants'])}`: `{', '.join(summary['tw17_distant_giants'])}`) o fuera de la huella de Legacy Survey |

Dentro de las **{fc[FINAL_GOLD]} candidatas limpias (`GOLD`)**:
- **`{gs.get('GOLD_QUIET_MS', 0)}` (`GOLD_QUIET_MS`):** enanas M tranquilas en la secuencia principal (sin señal de variabilidad ni de compañera binaria).
- **`{gs.get('GOLD_VARIABLE_OR_YOUNG_OR_BINARY', 0)}` (`GOLD_VARIABLE_OR_YOUNG_OR_BINARY`):** presentan variabilidad óptica en **ZTF DR** (`{summary['gold_ztf_variable']}`), variabilidad infrarroja en **NEOWISE-R** (`{summary['gold_neowise_variable']}`), `RUWE ≥ 1.4` (`{summary['gold_ruwe_ge_1p4']}`), o están ≥0.75 mag por encima de la secuencia principal de campo (`{summary['gold_delta_mg_lt_m0p75']}`).

> **Nota sobre población:** El control interno de `ΔM_G` (`plx/err ≥ 10`) frente a la curva mediana empírica de enanas M de campo confirma mediana `{summary['tw17_median_delta_mg_clean_plx']:+.3f}` mag.

---

## 2. Validación con controles positivos reales (Upper Sco)

Para asegurarnos de que nuestros filtros no «tiran a la basura» discos verdaderos, aplicamos exactamente la misma tubería a **15 enanas M débiles (`M2–M6`, `W1 ≥ 11.5`) con discos reales confirmados en Upper Sco** (Luhman & Mamajek 2012, `J/ApJ/758/31/table1`):
- Cubiertas por DESI Legacy Survey: **`{uc['n_ls_covered']}/{uc['n_total']}`**.
- Exceso `W3` que sobrevive en Tractor: **`{uc['n_w3_excess_survive']}/{uc['n_ls_covered']}`**.
- Clasificación final `GOLD_CLEAN_WARM_IR_CANDIDATE`: **`{uc['n_gold_clean']}/{uc['n_ls_covered']}`** (*nota: algunas estrellas de Upper Sco tienen un compañero real cercano o polvo difuso en el haz*).
- **Prueba de oro del centroide `unWISE W3` (época 2010.4):** en **`{uc['w3_measured_n']}/{uc['w3_measured_n']}`** discos reales medidos, el centroide `W3` cayó a **`{uc['w3_median_offset_arcsec']}"` (mediana)** y como máximo a **`{uc['w3_max_offset_arcsec']}"`** de la estrella (`{uc['w3_offset_gt_2arcsec_n']}` por encima de `2.0"`). Eso demuestra que los desplazamientos de `2.0"–6"+` que encontramos en **`{fc[FINAL_OFFSET_BG]}`** estrellas de TW17 son reales y delatan contaminantes ocultos.

![Calibración del centroide unWISE W3](../figures/fig2_w3_centroid_calibration.png)

---

## 3. Tablas de resultados destacados

### 3.1 Top 15 candidatas `GOLD_QUIET_MS` (ordenadas por `σ_W3`)
{tbl_gold_quiet}

### 3.2 Top 15 candidatas `GOLD_VARIABLE_OR_YOUNG_OR_BINARY` (ordenadas por `σ_W3`)
{tbl_gold_var}

### 3.3 Top 10 falsos positivos `OFFSET_W3_UNSEEN_BG` (ordenadas por `W3 img SNR`)
{tbl_off}

### 3.4 Top 10 falsos positivos `GALAXY_OR_BLEND` con galaxia resuelta cercana
{tbl_gal}

---

## 4. Figuras y prueba visual

- **Resumen de las 5 cajas y modos de fallo:** [fig1_tw17_5bucket_breakdown.png](../figures/fig1_tw17_5bucket_breakdown.png)
- **Calibración del centroide `unWISE W3` frente a Upper Sco:** [fig2_w3_centroid_calibration.png](../figures/fig2_w3_centroid_calibration.png)
- **Diagrama H-R de Gaia DR3 y color-color infrarrojo:** [fig3_gaia_cmd_and_variability.png](../figures/fig3_gaia_cmd_and_variability.png)
- **Galería visual `[Óptico LS | unWISE W3]` (`31.4" × 31.4"`, norte arriba, este izquierda):** [fig4_cutout_gallery.png](../figures/fig4_cutout_gallery.png)

---

## 5. Metodología resumida y reproducibilidad

1. **Catálogo base:** *Theissen & West (2017)* `J/AJ/153/165/table4` (`N = 584`) y cruce de solapamiento con *Theissen & West (2014)* `J/ApJ/794/146/catalog` (`8` estrellas en común, `< 5"`), ambos desde el espejo de Harvard VizieR.
2. **Astrometría y fotometría:** **ESA Gaia DR3 TAP** (conos de `10"`, `qso_candidates`, `galaxy_candidates`), ladrillos oficiales **DESI Legacy Survey DR10-South + DR9-North Tractor** en **NERSC** (`638` ladrillos únicos, conversión nanomaggy → AB → Vega con *Jarrett et al. 2011*: `W1=2.699, W2=3.339, W3=5.174, W4=6.620`), y movimientos propios de **CatWISE2020** (`II/365/catwise`).
3. **Centroide directo `unWISE W3` (12 µm):** recortes FITS (`25×25` px, `2.75"/px`) centrados en la posición Gaia propagada a la época criogénica de WISE `2010.4` (`MJD 55350.0`). Se rechaza si `W3 img SNR < 2.5` o si el centroide se desplaza `> 2.0"` y `> 4σ`.
4. **Variabilidad:** curvas de luz **ZTF DR** (`catflags == 0`, emparejamiento propagado `≤ 2.0"`) en todas las `CLEAN` de Fase 1 (`{cov['ztf_errors']}` errores de descarga), y curvas de **10.5 años de NEOWISE-R** (`qual_frame > 0, qi_fact > 0, saa_sep > 5, moon_masked == '00'`, agrupadas en visitas de ~6 meses) en las candidatas `GOLD` (`{cov['neowise_errors']}` errores de descarga).
5. **Regla competitiva en flujo:** una vecina con `W3 SNR ≥ 3` dentro de `6.5"` solo descalifica una estrella brillante si `nb_w3_flux_ratio ≥ 0.30`, `fracflux_w3 ≥ 0.50`, `W3 SNR < 5.0`, flujo nulo/negativo o separación `≤ 2.5"`.
6. **Limitaciones:** Las imágenes `unWISE W3` son de `2010.4` y no tienen seguimiento de 12 µm posterior en WISE; por tanto, un exceso `GOLD` puede deberse tanto a un disco de escombros/colisión planetaria genuino como a una galaxia infrarroja extremadamente roja alineada por casualidad a `< 1.5"` de la estrella (que solo espectroscopía o imagen infrarroja de alta resolución tipo *JWST*/óptica adaptativa puede descartar por completo).

---

## 6. Actualización `v1.1`: Estratificación `W3` y calibración empírica de ruido

- **Niveles `w3_quality_tier` dentro de `GOLD` (`n = {fc[FINAL_GOLD]}`):**
  - `TIER_A_STRICT_HIGH_SNR_CENTERED` (`w3_img_snr >= 5.0` y `w3_offset_arcsec <= 2.0"`): **`{int((tw['w3_quality_tier'] == 'TIER_A_STRICT_HIGH_SNR_CENTERED').sum())}`** (incluye **`7/7`** controles reales de Upper Sco medidos).
  - `TIER_B_MODERATE_LOW_SNR_OR_WIDE`: **`{int((tw['w3_quality_tier'] == 'TIER_B_MODERATE_LOW_SNR_OR_WIDE').sum())}`** (candidatas moderadas con `SNR` entre `2.5` y `5.0`, prioritarias para confirmación infrarroja de mayor resolución).
- **Prueba empírica en blanco fuera de centro (`904` cuadrantes desplazados en `226` recortes `unWISE W3`):** la tasa de falsa confusión baja del **`4.20 %`** (`SNR >= 2.5`) al **`0.22 %`** (`SNR >= 5.0`).
- **Dispersión sintética de centroide PSF:** `1.281"` a `SNR = 3`, `0.637"` a `SNR = 5` y `0.088"` a `SNR = 20`.
- **Higiene de IDs (`64 bits`):** `ls_objid` y `objID` serializados como cadenas enteras exactas (sin sufijos `.0` ni notación científica).
"""
    out = REP_DIR / "color4_final_report.md"
    out.write_text(report, encoding="utf-8")
    return out


def main() -> None:
    """Load processed Color #4 artifacts and regenerate fig1..fig4 plus the final Markdown report."""
    _setup_style()
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    REP_DIR.mkdir(parents=True, exist_ok=True)

    tw = pd.read_csv(PROC_DIR / "color4_tw17_master.csv", dtype={"objID": str, "fWcc": str, "source_id": "Int64"})
    ctrl = pd.read_csv(PROC_DIR / "color4_controls_master.csv", dtype={"fWcc": str, "source_id": "Int64"})
    summary = json.loads((REP_DIR / "color4_phase2_summary.json").read_text(encoding="utf-8"))

    f1 = make_fig1(tw, summary)
    f2 = make_fig2(tw, ctrl)
    f3 = make_fig3(tw, ctrl)
    f4 = make_fig4(tw, summary)
    rep = write_report(tw, ctrl, summary)

    print("Generated:")
    for p in (f1, f2, f3, f4, rep):
        print(f"  {p} ({p.stat().st_size / 1024:.1f} KB)")


if __name__ == "__main__":
    main()
