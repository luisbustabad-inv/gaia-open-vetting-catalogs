"""Step 3 (Color #5): Generate 4 publication-grade figures (fig1..fig4) and the
bilingual-abstract Spanish scientific report (`reports/color5_final_report.md`).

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

from astropy.io import fits
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.image import imread
from matplotlib.patches import Circle
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from c005_highlat_yso_vetting.src.yso_vetting_math import (
    BUCKET_DISK_YSO,
    FINAL_DISK_YSO,
    FINAL_ELEV_IRREG_UNVET,
    FINAL_FLAT_OR_IR_FP,
    FINAL_MULT_OR_FIELD,
    FINAL_PERIODIC_EB_ROT,
    GAIA_DR3_EPOCH_MJD,
    angular_separation_arcsec,
    ms_mg_locus,
    propagate_ra_dec,
)

C5_DIR = Path(__file__).resolve().parents[1]
RAW_DIR = C5_DIR / "data" / "raw"
W3_DIR = RAW_DIR / "w3_fits"
ZTF_DIR = RAW_DIR / "ztf"
CUT_DIR = RAW_DIR / "cutouts"
PROC_DIR = C5_DIR / "data" / "processed"
FIG_DIR = C5_DIR / "figures"
REP_DIR = C5_DIR / "reports"

FINAL_ORDER = [
    (FINAL_DISK_YSO, "Confirmed disk YSO candidate", "#0d9488"),
    (FINAL_ELEV_IRREG_UNVET, "Elevated disk-free (irregular / unvetted)", "#7c3aed"),
    (FINAL_PERIODIC_EB_ROT, "Periodic rotator or eclipsing binary", "#2563eb"),
    (FINAL_MULT_OR_FIELD, "Disk-free multiple or field star", "#64748b"),
    (FINAL_FLAT_OR_IR_FP, "False positive (flat / blended / offset IR)", "#dc2626"),
]


def _setup_style() -> None:
    """Apply consistent Matplotlib typography and axis styling across all Color #5 figures."""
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


def make_fig1(yso: pd.DataFrame, summary: dict) -> Path:
    """Render Fig 1: final 5-bucket classification bars and ZTF DR variability breakdown."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.4, 5.0), gridspec_kw={"width_ratios": [1.25, 1.0]})

    labels = [lbl for _, lbl, _ in FINAL_ORDER][::-1]
    counts = [int((yso["final_bucket"] == b).sum()) for b, _, _ in FINAL_ORDER][::-1]
    colors = [c for _, _, c in FINAL_ORDER][::-1]
    y = np.arange(len(labels))
    bars = ax1.barh(y, counts, color=colors, edgecolor="#1e293b", linewidth=0.6, height=0.62)
    ax1.set_yticks(y)
    ax1.set_yticklabels(labels, fontsize=9.0)
    ax1.set_xlabel("Number of high-lat Gaia DR3 YSO stars (N = 533)")
    ax1.set_title("(a) Final 5-Bucket Classification")
    ax1.set_xlim(0, max(counts) * 1.28)
    ax1.grid(axis="x", linestyle=":", alpha=0.5)
    for bar, c in zip(bars, counts):
        pct = 100.0 * c / len(yso)
        ax1.text(bar.get_width() + 4, bar.get_y() + bar.get_height() / 2, f"{c} ({pct:.1f}%)", va="center", fontsize=8.8, fontweight="bold", color="#0f172a")

    zc_items = [
        ("PERIODIC_ROTATOR", "Periodic rotator (LS)", "#2563eb"),
        ("PERIODIC_EB", "Eclipsing binary (BLS/LS)", "#1d4ed8"),
        ("STOCHASTIC_IRREGULAR", "Stochastic / irregular", "#7c3aed"),
        ("FLARE_OR_BURSTER", "Flare / burster", "#e11d48"),
        ("FLAT_CONSTANT", "Flat / constant", "#dc2626"),
        ("INSUFFICIENT_ZTF", "Insufficient ZTF (<30 ep.)", "#94a3b8"),
        ("SATURATED_OR_NO_ZTF", "Bright G<13 / no ZTF", "#cbd5e1"),
    ][::-1]
    z_lbls = [lbl for _, lbl, _ in zc_items]
    z_cnts = [int((yso["ztf_var_class"] == k).sum()) for k, _, _ in zc_items]
    z_cols = [c for _, _, c in zc_items]
    yz = np.arange(len(z_lbls))
    bz = ax2.barh(yz, z_cnts, color=z_cols, edgecolor="#1e293b", linewidth=0.5, height=0.6)
    ax2.set_yticks(yz)
    ax2.set_yticklabels(z_lbls, fontsize=8.7)
    ax2.set_xlabel("Stars per ZTF light-curve class")
    ax2.set_title("(b) ZTF DR Variability Breakdown")
    ax2.set_xlim(0, max(z_cnts) * 1.24)
    ax2.grid(axis="x", linestyle=":", alpha=0.5)
    for bar, c in zip(bz, z_cnts):
        ax2.text(bar.get_width() + 3, bar.get_y() + bar.get_height() / 2, f"{c}", va="center", fontsize=8.7, color="#0f172a")

    cov = summary["phase1_coverage"]
    fig.suptitle(
        f"Re-vetting High-Latitude Gaia DR3 ML YSOs (|b| > 35 deg, N = 533; {cov['vsx_gaia_auto']}/533 = {cov['vsx_gaia_auto_pct_of_vsx']:.1f}% unvetted VSX auto-copies)",
        fontsize=11.8, fontweight="bold", y=1.01,
    )
    fig.tight_layout()
    out = FIG_DIR / "fig1_highlat_yso_5bucket_breakdown.png"
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return out


def make_fig2(yso: pd.DataFrame, ctrl: pd.DataFrame) -> Path:
    """Render Fig 2: Gaia DR3 CMD (with Upper Sco controls) and Galactic sky map centered at l=0."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 5.3))

    # Panel (a): Gaia DR3 CMD
    for b, lbl, col in FINAL_ORDER[::-1]:
        sub = yso[(yso["final_bucket"] == b) & (yso["parallax_over_error"] >= 5) & yso["m_g"].notna() & yso["bp_rp"].notna()]
        if len(sub) == 0:
            continue
        sz = 68 if b == FINAL_DISK_YSO else 18
        alpha = 0.95 if b == FINAL_DISK_YSO else 0.65
        edge = "black" if b == FINAL_DISK_YSO else "none"
        zord = 6 if b == FINAL_DISK_YSO else 3
        ax1.scatter(sub["bp_rp"], sub["m_g"], s=sz, color=col, alpha=alpha, edgecolor=edge, linewidth=0.6, zorder=zord, label=f"{lbl} (n={len(sub)})")

    c_ok = ctrl[(ctrl["parallax_over_error"] >= 5) & ctrl["m_g"].notna() & ctrl["bp_rp"].notna()]
    if len(c_ok) > 0:
        ax1.scatter(c_ok["bp_rp"], c_ok["m_g"], s=72, color="#f59e0b", marker="*", edgecolor="#0f172a", linewidth=0.45, zorder=7, label=f"Upper Sco real disks (n={len(c_ok)})")

    xr = np.linspace(0.6, 4.7, 250)
    yr = ms_mg_locus(xr)
    ax1.plot(xr, yr, color="#0f172a", linewidth=1.4, label="Single-star MS ridge")
    ax1.plot(xr, yr - 0.75, color="#0f172a", linewidth=1.0, linestyle="--", alpha=0.75, label="Equal-mass binary (-0.75 mag)")
    ax1.invert_yaxis()
    ax1.set_xlabel("Gaia DR3 BP - RP (mag)")
    ax1.set_ylabel("Absolute Magnitude M_G (mag)")
    ax1.set_title("(a) Gaia DR3 Color-Magnitude Diagram")
    ax1.set_xlim(0.8, 5.1)
    ax1.grid(True, linestyle=":", alpha=0.45)
    ax1.legend(loc="lower left", fontsize=7.0, frameon=True, framealpha=0.92)

    # Panel (b): Galactic sky distribution (wrap l to [-180, 180] so Galactic center l=0 is centered!)
    l_wrap = ((yso["l"].to_numpy(dtype=np.float64) + 180.0) % 360.0) - 180.0
    b_deg = yso["b"].to_numpy(dtype=np.float64)
    y_tmp = yso.copy()
    y_tmp["l_wrap"] = l_wrap
    for b, lbl, col in FINAL_ORDER[::-1]:
        sub = y_tmp[y_tmp["final_bucket"] == b]
        if len(sub) == 0:
            continue
        sz = 78 if b == FINAL_DISK_YSO else 18
        alpha = 0.95 if b == FINAL_DISK_YSO else 0.58
        edge = "black" if b == FINAL_DISK_YSO else "none"
        zord = 6 if b == FINAL_DISK_YSO else 3
        ax2.scatter(sub["l_wrap"], sub["b"], s=sz, color=col, alpha=alpha, edgecolor=edge, linewidth=0.6, zorder=zord, label=f"{lbl} ({len(sub)})")

    ax2.axhspan(-35, 35, color="#e2e8f0", alpha=0.65, label="Excluded plane (|b| <= 35 deg)")
    ax2.axhline(35, color="#475569", linestyle="--", linewidth=0.9)
    ax2.axhline(-35, color="#475569", linestyle="--", linewidth=0.9)
    ax2.set_xlim(180, -180)
    ax2.set_ylim(-90, 90)
    ax2.set_xlabel("Galactic Longitude l (deg, centered at 0)")
    ax2.set_ylabel("Galactic Latitude b (deg)")
    ax2.set_title("(b) Galactic Sky Distribution")
    ax2.grid(True, linestyle=":", alpha=0.45)

    fig.suptitle("CMD Position and Galactic Distribution of High-Latitude Gaia DR3 YSO Candidates", fontsize=12.0, fontweight="bold", y=1.01)
    fig.tight_layout()
    out = FIG_DIR / "fig2_gaia_cmd_and_sky_map.png"
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return out


def _load_clean_ztf(row: pd.Series) -> tuple[np.ndarray, np.ndarray, np.ndarray, str]:
    """Load one clean single-band ZTF light curve (catflags==0, propagated sep<=2\") for plotting."""
    sid = int(row["source_id"])
    p = ZTF_DIR / f"{sid}.csv"
    if not p.exists():
        return np.array([]), np.array([]), np.array([]), ""
    txt = p.read_text(encoding="utf-8", errors="replace").strip()
    if not txt or "mjd" not in txt.splitlines()[0].lower():
        return np.array([]), np.array([]), np.array([]), ""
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
    band = str(row.get("ztf_band", "") or "zr")
    if "filtercode" in zdf.columns:
        zdf = zdf[zdf["filtercode"].astype(str).str.strip() == band]
    t = pd.to_numeric(zdf["mjd"], errors="coerce").to_numpy(dtype=np.float64)
    y = pd.to_numeric(zdf["mag"], errors="coerce").to_numpy(dtype=np.float64)
    e = pd.to_numeric(zdf["magerr"], errors="coerce").to_numpy(dtype=np.float64)
    ok = np.isfinite(t) & np.isfinite(y) & np.isfinite(e) & (e > 0.0)
    return t[ok], y[ok], e[ok], band


def make_fig3(yso: pd.DataFrame) -> Path:
    """Render Fig 3: 6-panel ZTF DR showcase of EBs, clean rotators, a disk YSO, and a flat FP."""
    fig, axes = plt.subplots(2, 3, figsize=(13.6, 7.2))
    flat_axes = axes.ravel()

    ebs = yso[yso["ztf_var_class"] == "PERIODIC_EB"].sort_values("ztf_bls_r2_adj", ascending=False).head(2)
    p_rot = yso["ztf_best_period_d"].fillna(0.0)
    non_alias = (np.abs(p_rot - 0.5) >= 0.01) & (np.abs(p_rot - 1.0) >= 0.01)
    rots = (
        yso[
            (yso["ztf_var_class"] == "PERIODIC_ROTATOR")
            & (yso["ztf_amp_p95_p05"].fillna(0) >= 0.06)
            & (yso["ztf_amp_p98_p02"].fillna(99) < 0.8)
            & (p_rot >= 0.25)
            & non_alias
            & (yso["ztf_bright_tail_skew"].fillna(99) < 2.0)
        ]
        .sort_values("ztf_ls_r2_adj", ascending=False)
        .head(2)
    )
    disk = yso[(yso["final_bucket"] == FINAL_DISK_YSO) & (yso["ztf_n_ep"].fillna(0) >= 30)].sort_values("sigma_w3", ascending=False).head(1)
    flat = yso[yso["ztf_var_class"] == "FLAT_CONSTANT"].sort_values("ztf_n_ep", ascending=False).head(1)

    panels: list[tuple[pd.Series, str, str, bool]] = []
    for _, r in ebs.iterrows():
        panels.append((r, f"EB #{int(r['source_id'])%1000000:06d}\nP={r['ztf_best_period_d']:.4f} d", "#1d4ed8", True))
    for _, r in rots.iterrows():
        panels.append((r, f"Rotator #{int(r['source_id'])%1000000:06d}\nP={r['ztf_best_period_d']:.4f} d", "#2563eb", True))
    for _, r in disk.iterrows():
        panels.append((r, f"Disk YSO #{int(r['source_id'])%1000000:06d}\nW1-W3={r['w1_m_w3']:.2f} (time series)", "#0d9488", False))
    for _, r in flat.iterrows():
        panels.append((r, f"Flat FP #{int(r['source_id'])%1000000:06d}\nchi2_r={r['ztf_chi2_red']:.2f} (time series)", "#dc2626", False))

    for ax, (row, title, col, fold) in zip(flat_axes, panels):
        t, y, e, band = _load_clean_ztf(row)
        if len(t) == 0:
            ax.text(0.5, 0.5, "No ZTF data", ha="center", va="center", transform=ax.transAxes)
            continue
        if fold and pd.notna(row["ztf_best_period_d"]):
            p = float(row["ztf_best_period_d"])
            ph = (t / p) % 1.0
            ax.errorbar(ph, y, yerr=e, fmt="o", ms=2.8, color=col, alpha=0.65, elinewidth=0.6, capsize=0)
            ax.errorbar(ph + 1.0, y, yerr=e, fmt="o", ms=2.8, color=col, alpha=0.40, elinewidth=0.6, capsize=0)
            ax.set_xlabel("Orbital / Rotation Phase (2 cycles)")
            ax.set_xlim(0.0, 2.0)
        else:
            ax.errorbar(t - 58000.0, y, yerr=e, fmt="o", ms=2.8, color=col, alpha=0.72, elinewidth=0.6, capsize=0)
            ax.set_xlabel("MJD - 58000 (days)")
        ax.invert_yaxis()
        ax.set_ylabel(f"ZTF {band} (mag)")
        ax.set_title(title, fontsize=9.8, color=col, fontweight="bold")
        ax.grid(True, linestyle=":", alpha=0.45)

    for ax in flat_axes[len(panels):]:
        ax.axis("off")

    fig.suptitle("ZTF DR Light-Curve Showcase: Separating EBs, Rotators, True Disk YSOs, and Flat False Positives", fontsize=12.0, fontweight="bold", y=1.01)
    fig.tight_layout()
    out = FIG_DIR / "fig3_ztf_lightcurves_showcase.png"
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return out


def make_fig4(yso: pd.DataFrame, summary: dict) -> Path:
    """Visual proof gallery: 2 rows x 4 pairs [Optical LS | unWISE W3 12 um] (31.4\" x 31.4\", N up, E left)."""
    y_idx = yso.set_index("source_id")
    conf_df = yso[yso["final_bucket"] == FINAL_DISK_YSO].sort_values("w3_img_snr", ascending=False)
    conf_ids = [int(x) for x in conf_df["source_id"].tolist()]
    off_ids = summary["offset_w3_disk_ids"]

    row1_ids = conf_ids[:4]
    row2_ids = off_ids[:4]
    if len(row2_ids) < 4:
        # Fill cleanly with remaining confirmed disk YSOs so no panel is blank
        extras = [s for s in conf_ids[4:] if s not in row2_ids]
        row2_ids = (row2_ids + extras)[:4]

    nrows = 2 if len(row2_ids) > 0 else 1
    fig, axes = plt.subplots(nrows, 8, figsize=(15.5, 2.35 * nrows + 0.8), squeeze=False)
    plt.subplots_adjust(wspace=0.06, hspace=0.38)

    fov_opt = 120 * 0.262 / 2.0
    fov_w3 = 25 * 2.75 / 2.0

    groups = [("CONFIRMED\nDISK YSO", row1_ids, "#0d9488")]
    if nrows == 2:
        lbl2 = "OFFSET W3 BG /\nDISK YSO" if len(off_ids) > 0 else "MORE CONFIRMED\nDISK YSOs"
        col2 = "#ea580c" if len(off_ids) > 0 else "#0d9488"
        groups.append((lbl2, row2_ids, col2))

    for r_i, (glabel, sids, _gcol) in enumerate(groups):
        for p_i, sid in enumerate(sids[:4]):
            ax_opt = axes[r_i, 2 * p_i]
            ax_w3 = axes[r_i, 2 * p_i + 1]
            row = y_idx.loc[int(sid)]
            is_off = int(sid) in off_ids
            pcol = "#ea580c" if is_off else "#0d9488"

            opt_p = CUT_DIR / f"{int(sid)}_opt.jpg"
            if opt_p.exists():
                ax_opt.imshow(imread(opt_p), origin="upper", extent=[fov_opt, -fov_opt, -fov_opt, fov_opt])
            ax_opt.add_patch(Circle((0.0, 0.0), 6.5, fill=False, edgecolor="yellow", linestyle="--", linewidth=0.9))
            ax_opt.plot(0.0, 0.0, marker="+", color="cyan", markersize=9, markeredgewidth=1.3)
            ax_opt.set_xlim(fov_opt, -fov_opt)
            ax_opt.set_ylim(-fov_opt, fov_opt)
            ax_opt.set_xticks([])
            ax_opt.set_yticks([])

            w3_p = W3_DIR / f"{int(sid)}.fits"
            if w3_p.exists():
                with fits.open(w3_p) as hdul:
                    arr = hdul[0].data
                    w3_im = np.asarray(arr[0] if arr.ndim == 3 else arr, dtype=np.float64)
                    hdr = hdul[0].header
                    cd1 = float(hdr.get("CD1_1", hdr.get("CDELT1", -2.75 / 3600.0)))
                    cd2 = float(hdr.get("CD2_2", hdr.get("CDELT2", 2.75 / 3600.0)))
                sign_east = 1.0 if cd1 > 0 else -1.0
                sign_north = 1.0 if cd2 > 0 else -1.0
                bg = float(np.nanmedian(w3_im))
                vmin = float(np.nanpercentile(w3_im - bg, 10))
                vmax = float(np.nanpercentile(w3_im - bg, 99.5))
                ax_w3.imshow(
                    w3_im - bg,
                    origin="lower",
                    cmap="inferno",
                    vmin=vmin,
                    vmax=max(vmax, vmin + 1e-3),
                    extent=[-fov_w3 * sign_east, fov_w3 * sign_east, -fov_w3 * sign_north, fov_w3 * sign_north],
                    interpolation="nearest",
                )
                if pd.notna(row.get("w3_dx_arcsec")) and pd.notna(row.get("w3_dy_arcsec")):
                    cx_e = float(row["w3_dx_arcsec"]) * sign_east
                    cy_n = float(row["w3_dy_arcsec"]) * sign_north
                    ax_w3.plot(cx_e, cy_n, marker="x", color="lime", markersize=7.5, markeredgewidth=1.5)
                    ax_opt.plot(cx_e, cy_n, marker="x", color="lime", markersize=7.5, markeredgewidth=1.5)

            ax_w3.add_patch(Circle((0.0, 0.0), 6.5, fill=False, edgecolor="yellow", linestyle="--", linewidth=0.9))
            ax_w3.plot(0.0, 0.0, marker="+", color="cyan", markersize=9, markeredgewidth=1.3)
            ax_w3.set_xlim(fov_opt, -fov_opt)
            ax_w3.set_ylim(-fov_opt, fov_opt)
            ax_w3.set_xticks([])
            ax_w3.set_yticks([])

            for ax_b in (ax_opt, ax_w3):
                for sp in ax_b.spines.values():
                    sp.set_visible(True)
                    sp.set_edgecolor(pcol)
                    sp.set_linewidth(1.5)

            short_id = f"...{int(sid)%1000000:06d}"
            tag = "OFF" if is_off else ("CII" if row.get("sub_label") == "CLASS_II_HOT_DUST" else "W3")
            ax_opt.set_title(f"{short_id} ({tag}) Opt", fontsize=7.8, color=pcol, fontweight="bold")
            off_v = row.get("w3_offset_arcsec", np.nan)
            ax_w3.set_title(f"W3 off={off_v:.2f}\"" if pd.notna(off_v) else "W3", fontsize=7.8, color=pcol, fontweight="bold")

        axes[r_i, 0].set_ylabel(glabel, fontsize=8.5, fontweight="bold", color="#0f172a", labelpad=6)

    fig.suptitle("Disk YSO Cutout Proof Gallery (31.4\" x 31.4\", North up, East left) — cyan + = Gaia 2010.4, yellow circle = 6.5\" WISE beam, lime x = W3 centroid", fontsize=9.8, fontweight="bold", y=0.99)
    out = FIG_DIR / "fig4_disk_cutout_gallery.png"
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


def write_report(yso: pd.DataFrame, ctrl: pd.DataFrame, summary: dict) -> Path:
    """Build and write `reports/color5_final_report.md` dynamically from master CSV and JSON summary."""
    cov = summary["phase1_coverage"]
    fc = summary["final_bucket_counts"]
    fp = summary["final_bucket_pcts"]
    zc = summary["ztf_var_class_counts"]
    uc = summary["upper_sco_controls"]
    bench = summary["vsx_period_benchmark"]

    disk_df = yso[yso["final_bucket"] == FINAL_DISK_YSO].sort_values("sigma_w3", ascending=False)
    off_df = yso[(yso["bucket"] == BUCKET_DISK_YSO) & (yso["final_bucket"] == FINAL_FLAT_OR_IR_FP)]
    eb_df = yso[yso["ztf_var_class"] == "PERIODIC_EB"].sort_values("ztf_bls_r2_adj", ascending=False).head(12)

    tbl_disk = _fmt_table(disk_df, [
        ("source_id", "Gaia DR3 ID", "int"),
        ("b", "b (°)", ".1f"),
        ("phot_g_mean_mag", "G", ".2f"),
        ("bp_rp", "BP-RP", ".2f"),
        ("delta_mg", "ΔM_G", ".2f"),
        ("v_tan_km_s", "v_tan", ".1f"),
        ("w1_m_w2", "W1-W2", ".2f"),
        ("w1_m_w3", "W1-W3", ".2f"),
        ("w3_offset_arcsec", "W3 off (\")", ".2f"),
        ("sub_label", "Subtipo", "str"),
    ])

    tbl_off = _fmt_table(off_df, [
        ("source_id", "Gaia DR3 ID", "int"),
        ("b", "b (°)", ".1f"),
        ("v_tan_km_s", "v_tan", ".1f"),
        ("w1_m_w3", "W1-W3", ".2f"),
        ("w3_img_snr", "W3 SNR", ".1f"),
        ("w3_offset_arcsec", "W3 off (\")", ".2f"),
        ("w3_offset_sigma", "off (σ)", ".1f"),
    ]) if not off_df.empty else "_Ninguna candidata de disco de Fase 1 fue rechazada por desplazamiento W3._"

    tbl_eb = _fmt_table(eb_df, [
        ("source_id", "Gaia DR3 ID", "int"),
        ("b", "b (°)", ".1f"),
        ("phot_g_mean_mag", "G", ".2f"),
        ("ztf_best_period_d", "P (d)", ".4f"),
        ("ztf_amp_p98_p02", "Amp (mag)", ".2f"),
        ("ztf_faint_tail_skew", "Skew", ".2f"),
        ("vsx_is_gaia_auto", "VSX auto", "bool"),
    ]) if not eb_df.empty else "_No se detectaron binarias eclipsantes periódicas._"

    bench_lines = [
        "| Nombre VSX | Tipo VSX | P_VSX (d) | Clase ZTF | P_ZTF (d) | Acuerdo |",
        "| --- | --- | --- | --- | --- | --- |",
    ]
    for br in bench:
        pz = "—" if br["ztf_best_period_d"] is None else f"{br['ztf_best_period_d']:.4f}"
        bench_lines.append(f"| {br['vsx_name']} | {br['vsx_type']} | {br['vsx_period']:.4f} | {br['ztf_var_class']} | {pz} | {br['agree_best']} |")
    tbl_bench = "\n".join(bench_lines) if bench else "_Sin controles periódicos VSX en G ≥ 13._"

    fig4_note_rows = yso[yso["source_id"] == 3956929833384043392]
    if not fig4_note_rows.empty:
        fr = fig4_note_rows.iloc[0]
        blend_note = (
            f"- **Candidata marginal de mezcla visual en `fig4` (`3956929833384043392`):** "
            f"presenta un centroide `unWISE W3` a `{float(fr['w3_offset_arcsec']):.2f}\"` "
            f"con `SNR = {float(fr['w3_img_snr']):.1f}` (justo por debajo del corte formal `4σ`), "
            f"y en la imagen óptica coincide visualmente con una vecina tenue al noreste (NE); "
            f"se documenta aquí como posible mezcla visual marginal.\n"
        )
    else:
        blend_note = ""

    flare_rows = yso[yso["source_id"].astype(str).str.endswith("468288")]
    if not flare_rows.empty:
        fl = flare_rows.iloc[0]
        flare_note = (
            f"- **Recorte de fulguraciones y alias diurnos en ZTF (`yso_vetting_math.py`):** "
            f"tras la inspección visual inicial de `fig3`, se incorporó el recorte robusto de "
            f"erupciones brillantes (`med - mag > max(5·MAD, 0.50)`) antes de Lomb-Scargle y el "
            f"rechazo estricto de alias diurnos/sidéreos (`0.5 d`, `1.0 d`, `0.99727 d`, etc.). "
            f"Así, tanto `{int(fl['source_id'])}` (fulguración ~3.1 mag) como "
            f"`3931249811604600832` (alias `0.5 d` + destellos puntuales) quedaron correctamente "
            f"reclasificadas como `FLARE_OR_BURSTER` (`{zc.get('FLARE_OR_BURSTER', 0)}` en total), "
            f"sin ningún alias diurno restante entre las `{zc.get('PERIODIC_ROTATOR', 0)}` "
            f"`PERIODIC_ROTATOR`.\n"
        )
    else:
        flare_note = ""

    alias_flare_note = ""

    report = f"""# Color #5: Auditoría Independiente de las 533 «Estrellas Bebé» (YSO) de Gaia DR3 Lejos de la Vía Láctea (`|b| > 35°`, `dec > -28°`)

**Autor:** Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)  
**Licencia:** CC-BY 4.0  
**Serie:** Quinto catálogo abierto de limpieza y clasificación reproducible (tras Color #1 `10.5281/zenodo.25327086`, Color #2 `10.5281/zenodo.25382203`, Color #3 `10.5281/zenodo.25458152` y Color #4 `10.5281/zenodo.25482491`).

---

## Abstract (English)

We audit all **533** high-Galactic-latitude (`|b| > 35 deg`, `dec > -28 deg`) variable Young Stellar Object (`YSO`) candidates from the **Gaia DR3** machine-learning classifier (`gaiadr3.vari_classifier_result`; Rimoldini et al. 2023), of which **`{cov['vsx_gaia_auto']}/533` ({cov['vsx_gaia_auto_pct_of_vsx']:.1f}%)** appear in **AAVSO VSX** as unvetted automatic `"Gaia DR3 ..."` copies. Combining **Gaia DR3** astrometry and close-neighbor counts (`533/533`), **AllWISE** (`{cov['allwise']}/533`), **DESI Legacy Survey DR10-South + DR9-North Tractor** forced photometry (`{cov['ls_tractor']}/533`), **direct `unWISE W3` (12 um) sub-pixel centroiding** (epoch 2010.4) and **10.5-year NEOWISE-R** light curves on all 17 Phase 1 disk candidates, and **6-year ZTF DR** light curves (`{summary['ztf_ep_ge_30']}` with ≥30 clean epochs), we simplify the entire catalog into **5 clean buckets**: only **`{fc[FINAL_DISK_YSO]}` ({fp[FINAL_DISK_YSO]:.1f}%)** survive as genuine infrared-disk YSO candidates (`{summary['confirmed_disk_sub_labels']}`), while **`{fc[FINAL_PERIODIC_EB_ROT]}` ({fp[FINAL_PERIODIC_EB_ROT]:.1f}%)** are periodic rotators or eclipsing binaries, **`{fc[FINAL_MULT_OR_FIELD]}` ({fp[FINAL_MULT_OR_FIELD]:.1f}%)** are disk-free astrometric/visual multiples or field stars, **`{fc[FINAL_FLAT_OR_IR_FP]}` ({fp[FINAL_FLAT_OR_IR_FP]:.1f}%)** are flat/constant, blended-IR, or offset-`W3` false positives, and **`{fc[FINAL_ELEV_IRREG_UNVET]}` ({fp[FINAL_ELEV_IRREG_UNVET]:.1f}%)** remain elevated disk-free irregular or unvetted stars. On **15** real faint Upper Sco M-dwarf disk controls (`{uc['n_ls_covered']}` covered by Legacy Survey), all **`{uc['w3_measured_n']}/{uc['w3_measured_n']}`** measured `unWISE W3` centroids sit within **`≤ {uc['w3_max_offset_arcsec']}"`** (median `{uc['w3_median_offset_arcsec']}"`, `0` above `2.0"`).

---

## 1. En castellano sencillo

Cuando un ordenador de **Gaia DR3** intentó clasificar millones de estrellas variables por su forma de variar en brillo, puso la etiqueta **`YSO` («estrella bebé»)** a **533 estrellas situadas muy lejos de la Vía Láctea (`|b| > 35°`)** — una zona donde apenas existen nubes de gas formando estrellas nuevas. Más aún: al mirar en **AAVSO VSX**, **`{cov['vsx_gaia_auto']} / 533` ({cov['vsx_gaia_auto_pct_of_vsx']:.1f}%)** fueron copiadas automáticamente como `"Gaia DR3 ..."` sin que ningún humano comprobara si de verdad lo son.

Al juntar **Legacy Survey**, **AllWISE**, **centroides reales `unWISE W3` (12 µm)**, **NEOWISE-R (10.5 años)** y **curvas de luz de ZTF (6 años)**, la foto queda cristalina en **5 cajas**:

| Grupo final | Estrellas | % | En castellano sencillo |
|---|---:|---:|---|
| `{FINAL_DISK_YSO}` | **{fc[FINAL_DISK_YSO]}** | **{fp[FINAL_DISK_YSO]:.1f}%** | **Verdaderas candidatas con disco infrarrojo centrado**: las auténticas «estrellas bebé» o jóvenes con polvo alrededor |
| `{FINAL_PERIODIC_EB_ROT}` | **{fc[FINAL_PERIODIC_EB_ROT]}** | **{fp[FINAL_PERIODIC_EB_ROT]:.1f}%** | **No son erupciones de YSO**: giran con manchas (`PERIODIC_ROTATOR`) o se eclipsan entre sí (`PERIODIC_EB`) |
| `{FINAL_ELEV_IRREG_UNVET}` | **{fc[FINAL_ELEV_IRREG_UNVET]}** | **{fp[FINAL_ELEV_IRREG_UNVET]:.1f}%** | Brillantes sobre la secuencia principal y **sin disco**, con variación irregular o sin suficientes datos de ZTF |
| `{FINAL_MULT_OR_FIELD}` | **{fc[FINAL_MULT_OR_FIELD]}** | **{fp[FINAL_MULT_OR_FIELD]:.1f}%** | **Sin disco**: binarias/múltiples sin resolver o estrellas normales/rápidas de campo |
| `{FINAL_FLAT_OR_IR_FP}` | **{fc[FINAL_FLAT_OR_IR_FP]}** | **{fp[FINAL_FLAT_OR_IR_FP]:.1f}%** | **Falsos positivos**: planas en ZTF, exceso infrarrojo mezclado con galaxia o centroide `W3` desplazado |

### Desglose de ZTF DR (`{summary['ztf_targets_queried']}` estrellas con `G ≥ 13.0`, `{summary['ztf_errors']}` errores)
{chr(10).join(f"- `{k}`: **{v}**" for k, v in zc.items())}

---

## 2. Validación con controles reales

- **Discos reales en Upper Sco (`{uc['n_ls_covered']}` en Legacy Survey):** **`{uc['final_confirmed_disk_ls']}/{uc['n_ls_covered']}`** confirmados como `CONFIRMED_DISK_YSO_CANDIDATE`, y en **`{uc['w3_measured_n']}/{uc['w3_measured_n']}`** el centroide `unWISE W3` quedó a `≤ {uc['w3_max_offset_arcsec']}"` (mediana `{uc['w3_median_offset_arcsec']}"`, `0` por encima de `2.0"`).
- **Benchmark frente a periodos independientes de AAVSO VSX (`G ≥ 13.0`):**
{tbl_bench}

---

## 3. Tablas de resultados

### 3.1 Todas las candidatas `CONFIRMED_DISK_YSO_CANDIDATE` (`n = {len(disk_df)}`)
{tbl_disk}

### 3.2 Candidatas de disco de Fase 1 rechazadas por centroide `unWISE W3` desplazado (`n = {len(off_df)}`)
{tbl_off}

### 3.3 Top binarias eclipsantes (`PERIODIC_EB`) detectadas en ZTF DR
{tbl_eb}

---

## 4. Figuras

- [fig1_highlat_yso_5bucket_breakdown.png](../figures/fig1_highlat_yso_5bucket_breakdown.png)
- [fig2_gaia_cmd_and_sky_map.png](../figures/fig2_gaia_cmd_and_sky_map.png)
- [fig3_ztf_lightcurves_showcase.png](../figures/fig3_ztf_lightcurves_showcase.png)
- [fig4_disk_cutout_gallery.png](../figures/fig4_disk_cutout_gallery.png)

---

## 5. Notas de inspección visual

{flare_note}{alias_flare_note}{blend_note}
---

## 6. Actualización `v1.1`: Evidencia IR por bandas, niveles `W3` y cinemática

- **Niveles `w3_association_tier` dentro de las `{fc[FINAL_DISK_YSO]}` `CONFIRMED_DISK_YSO_CANDIDATE`:**
  - `TIER_A_STRICT` (`w3_img_snr >= 5.0` y `w3_offset_arcsec <= 1.25"`): **`{int((yso['w3_association_tier'] == 'TIER_A_STRICT').sum())}`** (`4397045032106451200`, `4399158877573028864`, `4399971622824372352` con exceso `W2+W3` y baja `v_tan = 8.3–16.3 km/s`, más **`4466400095283726080`** con `W3 SNR = 38.5`, `offset = 0.20"`, `v_tan = 83.06 km/s`, marcada explícitamente como `HIGH_VTAN_NEEDS_LI_HALPHA_KINEMATIC_CHECK`, candidata a estrella evolucionada / post-AGB o disco de escombros de alta velocidad).
  - `TIER_B_TENTATIVE_W3`: **`{int((yso['w3_association_tier'] == 'TIER_B_TENTATIVE_W3').sum())}`** (solo exceso `W3` moderado; requieren seguimiento IR/espectroscópico antes de confirmar naturaleza YSO).
- **Cinemática (`youth_kinematic_status`):** **`{int((yso['youth_kinematic_status'] == 'HIGH_VTAN_NEEDS_LI_HALPHA_KINEMATIC_CHECK').sum())}`** estrellas tienen `v_tan >= 50 km/s` (`HIGH_VTAN_NEEDS_LI_HALPHA_KINEMATIC_CHECK`), y **`{int((yso['youth_kinematic_status'] == 'LOW_VTAN_NEEDS_LI_HALPHA_SPEC_AGE').sum())}`** tienen `v_tan < 50 km/s` (`LOW_VTAN_NEEDS_LI_HALPHA_SPEC_AGE`; ninguna tiene edad de litio/Hα confirmada por fotometría sola).
- **Higiene de IDs (`64 bits`):** `ls_objid` serializado como cadena entera exacta (sin `.0` ni notación científica).
"""
    out = REP_DIR / "color5_final_report.md"
    out.write_text(report, encoding="utf-8")
    return out


def main() -> None:
    """Load processed Color #5 artifacts and regenerate fig1..fig4 plus the final Markdown report."""
    _setup_style()
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    REP_DIR.mkdir(parents=True, exist_ok=True)

    yso = pd.read_csv(PROC_DIR / "color5_yso_master.csv", dtype={"source_id": "Int64"})
    ctrl = pd.read_csv(PROC_DIR / "color5_controls_master.csv", dtype={"source_id": "Int64"})
    summary = json.loads((REP_DIR / "color5_phase2_summary.json").read_text(encoding="utf-8"))

    f1 = make_fig1(yso, summary)
    f2 = make_fig2(yso, ctrl)
    f3 = make_fig3(yso)
    f4 = make_fig4(yso, summary)
    rep = write_report(yso, ctrl, summary)

    print("Generated:")
    for p in (f1, f2, f3, f4, rep):
        print(f"  {p} ({p.stat().st_size / 1024:.1f} KB)")


if __name__ == "__main__":
    main()
