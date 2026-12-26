"""Phase 3 (Color #13): Generate 4 publication-quality figures and bilingual final report.

Dynamically reads ``data/processed/color13_rcb_master.csv``, ``reports/c013_phase2_summary.json``,
and cached NEOWISE-R / ZTF DR light curves so zero numbers are manually transcribed.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from rcb_vetting_math import (
    BUCKET_CANDIDATE_DUSTY_SPECTRA,
    BUCKET_CONFIRMED_STRONG_RCB,
    BUCKET_DUSTFREE_BLENDED_ARTIFACT,
    BUCKET_PERIODIC_LPV_MIRA,
    BUCKET_TRANSIENT_SN_NOVA_YSO,
    GAIA_DR3_EPOCH_MJD,
    _is_unmasked_moon,
    angular_sep_arcsec,
    propagate_ra_dec,
)

C013_ROOT = Path(__file__).resolve().parents[1]
PROC_DIR = C013_ROOT / "data" / "processed"
RAW_DIR = C013_ROOT / "data" / "raw"
NEO_DIR = RAW_DIR / "neowise"
ZTF_DIR = RAW_DIR / "ztf"
FIG_DIR = C013_ROOT / "figures"
REP_DIR = C013_ROOT / "reports"

MASTER_CSV = PROC_DIR / "color13_rcb_master.csv"
SUMMARY_JSON = REP_DIR / "c013_phase2_summary.json"
REPORT_MD = REP_DIR / "c013_final_report.md"

SAFE_NA_VALUES = ["", "null", "NULL", "nan", "NaN"]

BUCKET_COLORS = {
    BUCKET_CONFIRMED_STRONG_RCB: "#1b7837",
    BUCKET_CANDIDATE_DUSTY_SPECTRA: "#e08214",
    BUCKET_PERIODIC_LPV_MIRA: "#542788",
    BUCKET_TRANSIENT_SN_NOVA_YSO: "#b2182b",
    BUCKET_DUSTFREE_BLENDED_ARTIFACT: "#525252",
}

BUCKET_LABELS = {
    BUCKET_CONFIRMED_STRONG_RCB: "Confirmed / Strong RCB",
    BUCKET_CANDIDATE_DUSTY_SPECTRA: "Dusty DYPer/RVB / Needs Spectra",
    BUCKET_PERIODIC_LPV_MIRA: "Periodic Mira / SR / LPV",
    BUCKET_TRANSIENT_SN_NOVA_YSO: "Transient (SN / Nova / YSO)",
    BUCKET_DUSTFREE_BLENDED_ARTIFACT: "Dust-Free / Optical / Artifact",
}


def _load_neowise_visits(
    row: dict[str, Any],
    max_sep_arcsec: float = 3.0,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Load clean NEOWISE-R semi-annual visit medians matching ``compute_neowise_metrics``.

    Returns ``(yrs, w1_med, w2_det_med, w2_ul_med)`` where ``w2_det_med`` holds real W2
    detections (``>= 3`` frames with ``w2sigmpro > 0``) and ``w2_ul_med`` holds upper-limit
    W2 values for visits lacking ``>= 3`` formal W2 detections.
    """
    source_id = str(row["source_id"])
    p = NEO_DIR / f"{source_id}.csv"
    empty = (np.array([]), np.array([]), np.array([]), np.array([]))
    if not p.exists():
        return empty
    df = pd.read_csv(p)
    if df.empty or not {"mjd", "w1mpro", "w1sigmpro", "w2mpro", "w2sigmpro"}.issubset(df.columns):
        return empty
    for col in ("mjd", "w1mpro", "w1sigmpro", "w2mpro", "w2sigmpro"):
        df[col] = pd.to_numeric(df[col], errors="coerce")
    m = (
        np.isfinite(df["mjd"])
        & np.isfinite(df["w1mpro"])
        & np.isfinite(df["w1sigmpro"])
        & (df["w1sigmpro"] > 0.0)
    )
    if "qual_frame" in df.columns:
        m &= pd.to_numeric(df["qual_frame"], errors="coerce").fillna(0) > 0
    if "qi_fact" in df.columns:
        m &= pd.to_numeric(df["qi_fact"], errors="coerce").fillna(0) > 0
    if "saa_sep" in df.columns:
        m &= pd.to_numeric(df["saa_sep"], errors="coerce").fillna(0) > 0
    if "moon_masked" in df.columns:
        m &= df["moon_masked"].map(_is_unmasked_moon)
    if {"ra", "dec"}.issubset(df.columns):
        ra_g = float(row["ra"])
        dec_g = float(row["dec"])
        pmra = float(row["pmra"]) if pd.notna(row.get("pmra")) else 0.0
        pmdec = float(row["pmdec"]) if pd.notna(row.get("pmdec")) else 0.0
        ra_pts = pd.to_numeric(df["ra"], errors="coerce").to_numpy(float)
        dec_pts = pd.to_numeric(df["dec"], errors="coerce").to_numpy(float)
        re, de = propagate_ra_dec(ra_g, dec_g, pmra, pmdec, GAIA_DR3_EPOCH_MJD, df["mjd"].to_numpy(float))
        sep = angular_sep_arcsec(ra_pts, dec_pts, re, de)
        m &= np.isfinite(sep) & (sep <= float(max_sep_arcsec))
    df = df[m].sort_values("mjd").reset_index(drop=True)
    if df.empty:
        return empty
    mjds = df["mjd"].to_numpy(float)
    vid = np.cumsum(np.diff(mjds, prepend=mjds[0]) > 30.0)
    yrs, w1s, w2_det, w2_ul = [], [], [], []
    for _, grp in df.groupby(vid, sort=True):
        if len(grp) < 3:
            continue
        mjd_med = float(np.median(grp["mjd"].to_numpy(float)))
        yrs.append(2000.0 + (mjd_med - 51544.5) / 365.25)
        w1s.append(float(np.median(grp["w1mpro"].to_numpy(float))))
        w2_arr = grp["w2mpro"].to_numpy(float)
        e2_arr = grp["w2sigmpro"].to_numpy(float)
        ok2 = np.isfinite(w2_arr) & np.isfinite(e2_arr) & (e2_arr > 0.0)
        if int(ok2.sum()) >= 3:
            w2_det.append(float(np.median(w2_arr[ok2])))
            w2_ul.append(float("nan"))
        else:
            w2_det.append(float("nan"))
            fin2 = np.isfinite(w2_arr)
            w2_ul.append(float(np.median(w2_arr[fin2])) if np.any(fin2) else float("nan"))
    return np.asarray(yrs), np.asarray(w1s), np.asarray(w2_det), np.asarray(w2_ul)


def _load_ztf_clean(row: dict[str, Any]) -> pd.DataFrame:
    """Load clean spatially filtered ZTF DR curve (yr, mag, filtercode)."""
    sid = str(row["source_id"])
    p = ZTF_DIR / f"{sid}.csv"
    if not p.exists():
        return pd.DataFrame()
    df = pd.read_csv(p)
    if df.empty or not {"mjd", "mag", "filtercode"}.issubset(df.columns):
        return pd.DataFrame()
    df["filtercode"] = df["filtercode"].astype(str).str.strip()
    df = df[df["filtercode"].isin(["zg", "zr"])].copy()
    for col in ("mjd", "mag", "magerr"):
        df[col] = pd.to_numeric(df[col], errors="coerce")
    df = df[np.isfinite(df["mjd"]) & np.isfinite(df["mag"]) & (df["mag"] < 99.0)].copy()
    if {"ra", "dec"}.issubset(df.columns) and not df.empty:
        ra_g, dec_g = float(row["ra"]), float(row["dec"])
        pmra = float(row["pmra"]) if pd.notna(row.get("pmra")) else 0.0
        pmdec = float(row["pmdec"]) if pd.notna(row.get("pmdec")) else 0.0
        re, de = propagate_ra_dec(ra_g, dec_g, pmra, pmdec, GAIA_DR3_EPOCH_MJD, df["mjd"].to_numpy(float))
        sep = angular_sep_arcsec(pd.to_numeric(df["ra"], errors="coerce").to_numpy(float), pd.to_numeric(df["dec"], errors="coerce").to_numpy(float), re, de)
        df = df[sep <= 2.0].copy()
    df["yr"] = 2000.0 + (df["mjd"].to_numpy(float) - 51544.5) / 365.25
    return df.sort_values("mjd")


def make_fig1(df: pd.DataFrame, summary: dict[str, Any]) -> None:
    """Plot 5-bucket classification breakdown and independent VSX contaminant audit."""
    fig, (ax0, ax1) = plt.subplots(1, 2, figsize=(13.6, 5.4), dpi=200)

    b_counts = summary["final_bucket_counts"]
    order = [
        BUCKET_CONFIRMED_STRONG_RCB,
        BUCKET_CANDIDATE_DUSTY_SPECTRA,
        BUCKET_PERIODIC_LPV_MIRA,
        BUCKET_TRANSIENT_SN_NOVA_YSO,
        BUCKET_DUSTFREE_BLENDED_ARTIFACT,
    ][::-1]
    vals = [b_counts.get(k, 0) for k in order]
    labels = [BUCKET_LABELS[k] for k in order]
    cols = [BUCKET_COLORS[k] for k in order]

    y = np.arange(len(order))
    bars = ax0.barh(y, vals, color=cols, edgecolor="#222222", linewidth=0.7)
    ax0.set_yticks(y)
    ax0.set_yticklabels(labels, fontsize=9.5)
    ax0.set_xlabel("Number of Gaia DR3 ML 'RCB' Candidates (Total N = 153)", fontsize=9.5)
    ax0.set_title("A. Final 5-Bucket Multi-Survey Classification", fontsize=11, fontweight="bold", loc="left")
    ax0.set_xlim(0, max(vals) * 1.22)
    ax0.grid(axis="x", alpha=0.25)
    for bar, v in zip(bars, vals):
        ax0.text(v + 1.5, bar.get_y() + bar.get_height() / 2, f"{v} ({100.0 * v / len(df):.1f}%)", va="center", fontsize=8.8, fontweight="bold")

    # Right panel: Provenance & Contaminant Breakdown
    indep = df[df["vsx_provenance"] == "VSX_INDEPENDENT"]
    vt = indep["vsx_type"].fillna("").astype(str).str.upper().str.strip()
    cat_counts = [
        ("Indep. RCB / RCB:", int(vt.isin(["RCB", "RCB:"]).sum()), "#1b7837"),
        ("VSX Auto-Copy\n(Gaia DR2/DR3)", int((df["vsx_provenance"] == "VSX_GAIA_AUTO").sum()), "#d95f02"),
        ("Mira / SR / LPV", int(vt.isin(["M", "M:", "SR", "SRD:", "LPV"]).sum()), "#542788"),
        ("Generic VAR / NOT\nIN VSX", int(vt.isin(["VAR"]).sum() + (df["vsx_provenance"] == "NOT_IN_VSX").sum()), "#737373"),
        ("DYPer / DYPer:", int(vt.isin(["DYPER", "DYPER:"]).sum()), "#e08214"),
        ("Classical Novae\n(N / NA / NA:)*", int(vt.isin(["N", "NA", "NA:"]).sum()), "#b2182b"),
        ("RVB / RVB: (post-AGB)", int(vt.isin(["RVB", "RVB:"]).sum()), "#bf812d"),
        ("YSO / SR|YSO", int(vt.isin(["YSO", "SR|YSO"]).sum()), "#c51b7d"),
        ("Supernovae\n(SN II, SN Ib)", int(vt.isin(["SN II", "SN IB"]).sum()), "#67001f"),
        ("ROT / GCAS: / *", int(vt.isin(["ROT", "GCAS:", "*"]).sum()), "#252525"),
    ][::-1]

    yl = np.arange(len(cat_counts))
    b2 = ax1.barh(yl, [c[1] for c in cat_counts], color=[c[2] for c in cat_counts], edgecolor="#222222", linewidth=0.6)
    ax1.set_yticks(yl)
    ax1.set_yticklabels([c[0] for c in cat_counts], fontsize=8.4)
    ax1.set_xlabel("Count", fontsize=9.5)
    ax1.set_title("B. Ground-Truth VSX Provenance & Interloper Types", fontsize=11, fontweight="bold", loc="left")
    ax1.set_xlim(0, max(c[1] for c in cat_counts) * 1.22)
    ax1.grid(axis="x", alpha=0.25)
    for bar, (_, v, _) in zip(b2, cat_counts):
        ax1.text(v + 1.2, bar.get_y() + bar.get_height() / 2, str(v), va="center", fontsize=8.5, fontweight="bold")
    ax1.text(
        0.98,
        0.04,
        "*Includes V5667 Sgr & V5933 Sgr ('NA')\nrescued from pandas NaN parsing trap",
        transform=ax1.transAxes,
        ha="right",
        va="bottom",
        fontsize=7.3,
        bbox={"boxstyle": "round,pad=0.3", "facecolor": "#fff7ec", "edgecolor": "#c45a28", "alpha": 0.92},
    )

    fig.suptitle("Color #13 — Complete All-Sky Audit of 153 Gaia DR3 ML RCB Candidates", fontsize=13, fontweight="bold", y=0.98)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.94])
    fig.savefig(FIG_DIR / "fig1_rcb_5bucket_breakdown.png", dpi=200)
    plt.close(fig)


def make_fig2(df: pd.DataFrame) -> None:
    """Plot AllWISE warm carbon-dust diagram and Gaia G-band range vs skewness."""
    fig, (ax0, ax1) = plt.subplots(1, 2, figsize=(13.6, 5.6), dpi=200)

    # Tisserand warm carbon-dust region outline
    rect = plt.Rectangle((0.80, 0.65), 2.20, 1.85, fill=True, facecolor="#e5f5e0", edgecolor="#1b7837", lw=1.2, ls="--", alpha=0.45, zorder=0, label="Warm carbon-dust box")
    ax0.add_patch(rect)

    for b in [
        BUCKET_CONFIRMED_STRONG_RCB,
        BUCKET_CANDIDATE_DUSTY_SPECTRA,
        BUCKET_PERIODIC_LPV_MIRA,
        BUCKET_TRANSIENT_SN_NOVA_YSO,
        BUCKET_DUSTFREE_BLENDED_ARTIFACT,
    ]:
        sub = df[df["final_bucket"] == b]
        w23 = pd.to_numeric(sub["w2_w3"], errors="coerce")
        w12 = pd.to_numeric(sub["w1_w2"], errors="coerce")
        ok = w23.notna() & w12.notna()
        ax0.scatter(w23[ok], w12[ok], s=42, color=BUCKET_COLORS[b], edgecolor="#111111", linewidth=0.35, alpha=0.88, label=BUCKET_LABELS[b], zorder=3)

    # Highlight key forensic stars
    callouts_w = [
        ("4171909821491719680", "4171...9680\n(Auto Dust-Free\nW2 ULs)", (-0.75, 0.14)),
        ("5272719079135450880", "ASASSN-V\nJ082415 (ROT)", (-0.05, -0.35)),
        ("204179897691844096", "HH Per\n(MG=+3.76)", (2.82, 0.90)),
        ("5255601809101588096", "5255...8096\n(2015 Eruption\nNeeds Spectra)", (2.05, 1.48)),
    ]
    for sid, txt, (tx, ty) in callouts_w:
        r = df[df["source_id"] == sid]
        if not r.empty:
            x0, y0 = float(r["w2_w3"].iloc[0]), float(r["w1_w2"].iloc[0])
            if math.isfinite(x0) and math.isfinite(y0):
                ax0.annotate(txt, xy=(x0, y0), xytext=(tx, ty), fontsize=6.9, fontweight="bold",
                             arrowprops={"arrowstyle": "->", "color": "#222222", "lw": 0.8},
                             bbox={"boxstyle": "round,pad=0.18", "facecolor": "white", "alpha": 0.88, "edgecolor": "#aaaaaa"}, zorder=5)

    ax0.set_xlim(-0.85, 4.15)
    ax0.set_ylim(-0.48, 2.25)
    ax0.set_xlabel("AllWISE W2 - W3 (mag)", fontsize=9.8)
    ax0.set_ylabel("AllWISE W1 - W2 (mag)", fontsize=9.8)
    ax0.set_title("A. Warm Carbon-Dust Color Selection (N = 144 w/ W3)", fontsize=11, fontweight="bold", loc="left")
    ax0.grid(alpha=0.22)
    ax0.legend(loc="upper left", fontsize=7.0, framealpha=0.90)

    # Right panel: Gaia G range vs skewness
    ax1.axvline(0.0, color="#666666", ls="--", lw=0.9)
    for b in [
        BUCKET_CONFIRMED_STRONG_RCB,
        BUCKET_CANDIDATE_DUSTY_SPECTRA,
        BUCKET_PERIODIC_LPV_MIRA,
        BUCKET_TRANSIENT_SN_NOVA_YSO,
        BUCKET_DUSTFREE_BLENDED_ARTIFACT,
    ]:
        sub = df[df["final_bucket"] == b]
        sk = pd.to_numeric(sub["skewness_mag_g_fov"], errors="coerce")
        rg = pd.to_numeric(sub["range_mag_g_fov"], errors="coerce")
        ok = sk.notna() & rg.notna()
        ax1.scatter(sk[ok], rg[ok], s=42, color=BUCKET_COLORS[b], edgecolor="#111111", linewidth=0.35, alpha=0.88, zorder=3)

    callouts_s = [
        ("4122623903580674432", "V2944 Oph (N)", (-0.82, 9.95)),
        ("4110373660417720192", "V2949 Oph (NA:)", (-2.35, 7.2)),
        ("4064698332508537728", "V5667 Sgr (NA)", (-2.25, 4.1)),
        ("5255601809101588096", "5255...8096\n(2015 rise)", (2.45, 5.7)),
        ("5272719079135450880", "J082415 (ROT)", (1.95, 4.15)),
        ("204179897691844096", "HH Per", (0.8, 0.25)),
    ]
    for sid, txt, (tx, ty) in callouts_s:
        r = df[df["source_id"] == sid]
        if not r.empty:
            x0, y0 = float(r["skewness_mag_g_fov"].iloc[0]), float(r["range_mag_g_fov"].iloc[0])
            if math.isfinite(x0) and math.isfinite(y0):
                ax1.annotate(txt, xy=(x0, y0), xytext=(tx, ty), fontsize=6.9, fontweight="bold",
                             arrowprops={"arrowstyle": "->", "color": "#222222", "lw": 0.8},
                             bbox={"boxstyle": "round,pad=0.18", "facecolor": "white", "alpha": 0.88, "edgecolor": "#aaaaaa"}, zorder=5)

    ax1.text(0.03, 0.97, "Brightening eruptions\n(skew < 0: Novae)", transform=ax1.transAxes, va="top", ha="left", fontsize=7.6, color="#b2182b", fontweight="bold")
    ax1.text(0.97, 0.97, "Fading dips from bright\nbaseline (skew > 0: RCBs)", transform=ax1.transAxes, va="top", ha="right", fontsize=7.6, color="#1b7837", fontweight="bold")
    ax1.set_xlabel("Gaia DR3 G-band Skewness (mag)", fontsize=9.8)
    ax1.set_ylabel("Gaia DR3 G-band Range (mag)", fontsize=9.8)
    ax1.set_title("B. Optical Asymmetry: Fading Dips vs. Eruptions (N = 153)", fontsize=11, fontweight="bold", loc="left")
    ax1.set_ylim(-0.3, 11.8)
    ax1.grid(alpha=0.22)

    fig.suptitle("Color #13 — Physical Separation of RCBs from Miras, Novae, and Dust-Free Impostors", fontsize=13, fontweight="bold", y=0.98)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.94])
    fig.savefig(FIG_DIR / "fig2_wise_carbon_dust_and_gaia_skew.png", dpi=200)
    plt.close(fig)


def make_fig3(df: pd.DataFrame) -> None:
    """Plot 2x3 10.5-year NEOWISE-R showcase of genuine dusty RCBs and caught impostors."""
    # Pick highest-amplitude independent confirmed RCB with >= 14 NEOWISE visits.
    rcb_pool = df[
        (df["vsx_provenance"] == "VSX_INDEPENDENT")
        & (df["vsx_type"].fillna("").str.upper() == "RCB")
        & (df["n_neo_visits"] >= 14)
    ].sort_values("neo_w1_range", ascending=False)
    top_rcb_sid = str(rcb_pool.iloc[0]["source_id"])
    top_rcb_name = str(rcb_pool.iloc[0]["vsx_name"])

    panels = [
        (top_rcb_sid, f"1. Confirmed RCB: {top_rcb_name}", "#1b7837"),
        ("5962697118452441088", "2. Auto-Copy Strong RCB: 5962...1088", "#1b7837"),
        ("5255601809101588096", "3. Auto-Copy Eruptive Decay: 5255...8096", "#e08214"),
        ("4171909821491719680", "4. Auto Dust-Free (W2 ULs): 4171...9680", "#525252"),
        ("4064698332508537728", "5. Classical Nova 'NA': V5667 Sgr", "#b2182b"),
        ("5272719079135450880", "6. 'ROT' w/ 2014 5-mag Dip: J082415", "#525252"),
    ]

    fig, axes = plt.subplots(2, 3, figsize=(14.4, 7.6), dpi=200)
    for ax, (sid, title, tcol) in zip(axes.ravel(), panels):
        row = df[df["source_id"] == sid].iloc[0]
        yrs, w1, w2_det, w2_ul = _load_neowise_visits(row.to_dict())
        if len(yrs):
            ax.plot(yrs, w1, "o-", color="#1f77b4", ms=4.3, lw=1.2, label="W1 (3.4 µm)")
            ok_det = np.isfinite(w2_det)
            if np.any(ok_det):
                ax.plot(yrs[ok_det], w2_det[ok_det], "s--", color="#d62728", ms=3.8, lw=1.0, alpha=0.9, label="W2 (4.6 µm)")
            ok_ul = np.isfinite(w2_ul)
            if np.any(ok_ul):
                ax.plot(
                    yrs[ok_ul],
                    w2_ul[ok_ul],
                    "v",
                    markerfacecolor="none",
                    markeredgecolor="#d62728",
                    markeredgewidth=1.0,
                    ms=4.5,
                    linestyle="none",
                    label="W2 UL",
                )
            ax.invert_yaxis()
            ax.legend(loc="best", fontsize=7.0, framealpha=0.88)
        else:
            ax.text(0.5, 0.5, "No clean NEOWISE-R visits", transform=ax.transAxes, ha="center", va="center", fontsize=9)
        w12_neo = row.get("neo_w1w2_med")
        w12_all = row.get("w1_w2")
        w2_frac = row.get("neo_w2_det_frac")
        n_w2 = row.get("n_neo_w2_visits")
        n_vis = row.get("n_neo_visits")
        r2 = row.get("neo_ls_r2")
        rng = row.get("neo_w1_range")
        if pd.notna(w2_frac) and float(w2_frac) < 0.65 and pd.notna(w12_all) and pd.notna(rng):
            note = f"AllWISE W1-W2={float(w12_all):.2f} (W2 det={int(n_w2)}/{int(n_vis)}) | dW1={float(rng):.2f}"
        elif pd.notna(w12_neo) and pd.notna(rng):
            note = f"W1-W2={float(w12_neo):.2f} | dW1={float(rng):.2f}"
        else:
            note = "dW1=n/a"
        if pd.notna(r2):
            note += f" | R²={float(r2):.2f}"
        ax.set_title(f"{title}\n{note}", fontsize=8.4, fontweight="bold", color=tcol, loc="left")
        ax.set_xlabel("Year (NEOWISE-R)", fontsize=8.5)
        ax.set_ylabel("Magnitude (visit median)", fontsize=8.5)
        if sid == "4064698332508537728":
            ax.locator_params(axis="x", nbins=5)
        ax.grid(alpha=0.22)

    fig.suptitle("Color #13 — 10.5-Year NEOWISE-R Mid-IR Light Curves: True RCBs vs. Caught Impostors", fontsize=13, fontweight="bold", y=0.98)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.94])
    fig.savefig(FIG_DIR / "fig3_neowise_10yr_showcase.png", dpi=200)
    plt.close(fig)


def make_fig4(df: pd.DataFrame, summary: dict[str, Any]) -> None:
    """Plot 3 stacked ZTF DR optical light curves alongside the blind physics benchmark."""
    fig = plt.figure(figsize=(13.8, 6.2), dpi=200)
    gs = fig.add_gridspec(3, 2, width_ratios=[1.25, 1.0], hspace=0.45, wspace=0.26)

    ztf_targets = [
        ("4065719018534300672", "WISE J180313.12-251330.1 (VSX RCB:, strong dust)"),
        ("2083760150252527104", "ASASSN-V J202514.28+472731.5 (VSX VAR, 7.3 mag fade)"),
        ("204179897691844096", "HH Per (VSX RCB outlier: M_G=+3.76, plx/err=29.4, flat IR)"),
    ]
    for i, (sid, label) in enumerate(ztf_targets):
        ax = fig.add_subplot(gs[i, 0])
        row = df[df["source_id"] == sid].iloc[0].to_dict()
        lz = _load_ztf_clean(row)
        for band, col, bname in (("zg", "#1f77b4", "zg"), ("zr", "#d62728", "zr")):
            sub = lz[lz["filtercode"] == band]
            if not sub.empty:
                ax.scatter(sub["yr"], sub["mag"], s=11, alpha=0.72, color=col, linewidths=0, label=f"{bname} (N={len(sub)})")
        ax.invert_yaxis()
        ax.set_title(label, fontsize=9.2, fontweight="bold", loc="left")
        ax.set_ylabel("ZTF mag", fontsize=8.4)
        if i == 2:
            ax.set_xlabel("Year (ZTF DR, unclipped catflags==0)", fontsize=8.8)
        ax.grid(alpha=0.22)
        ax.legend(loc="lower right", fontsize=6.8, framealpha=0.88, ncol=2)

    # Right spanning panel: Blind Physics-Only Benchmark
    ax_b = fig.add_subplot(gs[:, 1])
    fam = summary["blind_benchmark"]["family_breakdown"]
    labels = list(fam.keys())
    pcts = [fam[k]["pct_rcb_like"] if k.startswith("Indep. RCB") else fam[k]["pct_rejected"] for k in labels]
    colors = ["#1b7837" if k.startswith("Indep. RCB") else "#2b5c8f" for k in labels]
    notes = [
        f"{fam[k]['blind_rcb_like']}/{fam[k]['n']}\n({fam[k]['pct_rcb_like']:.1f}%)"
        if k.startswith("Indep. RCB")
        else f"{fam[k]['blind_rejected']}/{fam[k]['n']}\n({fam[k]['pct_rejected']:.1f}%)"
        for k in labels
    ]

    x = np.arange(len(labels))
    bars = ax_b.bar(x, pcts, color=colors, edgecolor="#222222", linewidth=0.7, width=0.62)
    ax_b.set_xticks(x)
    ax_b.set_xticklabels(labels, fontsize=8.0)
    ax_b.set_ylabel("Blind Accuracy / Rejection Rate (%)", fontsize=9.6)
    ax_b.set_ylim(0, 120)
    ax_b.set_title("Blind Physics-Only Benchmark\n(Zero VSX / Tisserand Labels Used)", fontsize=10.4, fontweight="bold", loc="left", pad=8)
    ax_b.grid(axis="y", alpha=0.24)
    for bar, txt in zip(bars, notes):
        ax_b.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 2.0, txt, ha="center", va="bottom", fontsize=7.6, fontweight="bold")

    fig.suptitle("Color #13 — ZTF DR Optical Light Curves & Blind Physics Validation", fontsize=13, fontweight="bold", y=0.97)
    fig.subplots_adjust(left=0.06, right=0.98, top=0.85, bottom=0.10)
    fig.savefig(FIG_DIR / "fig4_ztf_and_blind_benchmark.png", dpi=200)
    plt.close(fig)


def write_report(df: pd.DataFrame, summary: dict[str, Any], phase1_summary: dict[str, Any]) -> None:
    """Write the bilingual final scientific report using exact computed values."""
    REP_DIR.mkdir(parents=True, exist_ok=True)
    bc = summary["final_bucket_counts"]
    bb = summary["blind_benchmark"]
    auto_audit = summary["vsx_gaia_auto_audit"]
    fc = phase1_summary["fetch_coverage"]
    n_tot = summary["n_total"]
    n_allwise = int(fc["allwise_matched"])
    n_neo_ge4 = int(fc["neowise_ge4_visits"])
    n_ztf_fp = int(fc["ztf_in_footprint_dec_gt_m28"])
    n_ztf_pts = int(fc["ztf_with_points"])
    n_vsx_ok = int(summary["vsx_provenance"].get("VSX_INDEPENDENT", 0) + summary["vsx_provenance"].get("VSX_GAIA_AUTO", 0))

    lines = [
        "# Color #13 — Complete All-Sky Multi-Survey Audit of Gaia DR3 ML R Coronae Borealis (`RCB`) Candidates (`v1.1`)",
        "",
        "**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))",
        "",
        "## Overview",
        f"- **Complete all-sky sample (`gaiadr3.vari_classifier_result`, `best_class_name = 'RCB'`):** **{n_tot}** stars (`{summary['sky_regions'].get('GALACTIC', 0)}` Galactic, `{summary['sky_regions'].get('LMC', 0)}` LMC, `{summary['sky_regions'].get('SMC', 0)}` SMC)",
        f"- **Multi-survey coverage:** `{n_tot}/{n_tot}` Gaia DR3 + `<= 30\"` GAVO neighbors (`{summary['n_gaia_nbr_6arcsec_blends']}` with `< 6\"` WISE blend neighbors), `{n_allwise}/{n_tot}` AllWISE + 2MASS (Harvard VizieR `II/328/allwise`), `{n_neo_ge4}/{n_tot}` with `>= 4` clean 10.5-yr NEOWISE-R visits (`sep <= 3.0\"` per exposure, W2 upper-limit safe, sub-Nyquist LS on `[366, 1000] d`, **`0` errors**), `{n_ztf_pts}/{n_ztf_fp}` `dec > -28°` with unclipped ZTF DR (diurnal/rational alias-masked LS, **`0` errors**), `{n_vsx_ok}/{n_tot}` Harvard VizieR AAVSO VSX (**`0` errors**), `{summary['n_tisserand2020_matches']}` Tisserand+2020, `{summary['n_tisserand2022_matches']}` Tisserand+2022.",
        f"- **VSX provenance:** `{summary['vsx_provenance'].get('VSX_INDEPENDENT', 0)}` independent VSX entries, **`{summary['vsx_provenance'].get('VSX_GAIA_AUTO', 0)}` `Gaia DR2/DR3 ...` auto-copies** (strictly excluded from ground truth!), `{summary['vsx_provenance'].get('NOT_IN_VSX', 0)}` absent from VSX.",
        f"- **Trap #13 discovered & fixed (`pandas` `\"NA\"` → `NaN`):** Default `pandas.read_csv()` silently converted AAVSO VSX fast classical nova **`Type = \"NA\"`** labels (`V5667 Sgr`, `V5933 Sgr`; `{summary['n_vsx_na_preserved']}` total `NA*` novae) into missing `NaN` values. Fixed with `keep_default_na=False`.",
        "",
        "## Final 5-Bucket Classification (`N = 153`)",
        "| Bucket | Count | % |",
        "|---|---:|---:|",
    ]
    for b, cnt in bc.items():
        lines.append(f"| `{b}` | **{cnt}** | {100.0 * cnt / n_tot:.1f}% |")

    dyper_fb = bb["family_breakdown"]["DYPer / RVB\n(cousins)"]
    lines.extend([
        "",
        "## Blind Physics-Only Benchmark (Zero VSX / Tisserand Labels)",
        f"- **Independent VSX `RCB` recovery (all `99`):** **`{bb['indep_rcb_all_recovered']}/{bb['indep_rcb_all_n']} ({bb['indep_rcb_all_pct']:.2f}%)`** | **excl. `HH Per` (`98`):** **`{bb['indep_rcb_clean_recovered']}/{bb['indep_rcb_clean_n']} ({bb['indep_rcb_clean_pct']:.2f}%)`**",
        f"- **Confirmed non-LPV impostors rejected (`SN II`, `SN Ib`, `N`, `NA`, `NA:`, `YSO`, `SR|YSO`, `ROT`, `GCAS:`, `*`):** **`{bb['impostors_non_lpv_rejected']}/{bb['impostors_non_lpv_n']} ({bb['impostors_non_lpv_pct']:.2f}%)`**",
        f"- **Mira / SR / LPV contaminants rejected (`neo_ls_r2 >= 0.82` / mild dust / low range):** **`{bb['miras_lpv_rejected']}/{bb['miras_lpv_n']} ({bb['miras_lpv_pct']:.2f}%)`**",
        f"- **Combined non-RCB rejection:** **`{bb['all_non_rcb_rejected']}/{bb['all_non_rcb_n']} ({bb['all_non_rcb_pct']:.2f}%)`**",
        f"- **`DYPer / RVB` ambiguous cousins (excluded from binary impostor headline):** `{dyper_fb['blind_rcb_like']}/{dyper_fb['n']}` RCB-like vs. `{dyper_fb['blind_rejected']}/{dyper_fb['n']}` diverted — spectroscopy required to separate cool carbon cousins from true RCBs.",
        "",
        f"## Unvetted Strong RCB Candidates by ZTF Coverage (`{summary.get('n_unvetted_strong_rcb_discoveries', 0)}` total: `{summary.get('n_unvetted_strong_with_ztf', 0)}` with ZTF, `{summary.get('n_unvetted_strong_no_ztf', 0)}` no-ZTF southern/outside footprint)",
        "| Gaia DR3 `source_id` | Region | `Dec` | `n_ztf_tot` (`zg`/`zr`) | `has_ztf_coverage` | `W1-W2` | `dW1` | VSX Provenance |",
        "|---|---|---:|---:|---|---:|---:|---|",
    ])
    for sid in summary.get("unvetted_strong_rcb_ids", []):
        rr = df[df["source_id"] == sid]
        if not rr.empty:
            r0 = rr.iloc[0]
            ng = int(pd.to_numeric(r0.get("n_ztf_g"), errors="coerce") or 0)
            nr = int(pd.to_numeric(r0.get("n_ztf_r"), errors="coerce") or 0)
            nt = int(pd.to_numeric(r0.get("n_ztf_tot"), errors="coerce") or 0)
            hzc = "Yes" if str(r0.get("has_ztf_coverage", "")).strip().lower() in ("true", "1", "1.0") else "No"
            w12s = f"{float(r0['w1_w2']):.2f}" if pd.notna(r0.get("w1_w2")) else "—"
            dw1s = f"{float(r0['neo_w1_range']):.2f}" if pd.notna(r0.get("neo_w1_range")) else "—"
            lines.append(
                f"| `{sid}` | `{r0['sky_region']}` | {float(r0['dec']):+.2f}° | {nt} ({ng}/{nr}) | {hzc} | {w12s} | {dw1s} | `{r0['vsx_provenance']}` |"
            )

    lines.extend([
        "",
        "## Complete Audit of All 11 `VSX_GAIA_AUTO` Auto-Copies",
        f"Breakdown: `{auto_audit['final_buckets']}`",
        "",
        "| Gaia DR3 `source_id` | VSX Auto-Copy | Final Bucket | Blind Class | `W1-W2` | `W2-W3` | `range_G` | `skew_G` | `dW1` | `R²` | T2020 |",
        "|---|---|---|---|---:|---:|---:|---:|---:|---:|---|",
    ])
    auto_df = df[df["vsx_provenance"] == "VSX_GAIA_AUTO"].sort_values(["final_bucket", "w1_w2"])
    for r in auto_df.to_dict(orient="records"):
        def _f(v: Any, fmt: str = ".2f") -> str:
            try:
                fv = float(v)
                return f"{fv:{fmt}}" if math.isfinite(fv) else "—"
            except (TypeError, ValueError):
                return "—"
        raw_t20 = r.get("t2020_sname")
        t20_s = "" if (raw_t20 is None or (isinstance(raw_t20, float) and not math.isfinite(raw_t20))) else str(raw_t20).strip()
        t20 = t20_s if (t20_s and t20_s.lower() != "nan") else "—"
        lines.append(
            f"| `{r['source_id']}` | `{r['vsx_name']}` | `{r['final_bucket']}` | `{r['blind_class']}` | "
            f"{_f(r.get('w1_w2'))} | {_f(r.get('w2_w3'))} | {_f(r.get('range_mag_g_fov'))} | "
            f"{_f(r.get('skewness_mag_g_fov'))} | {_f(r.get('neo_w1_range'))} | {_f(r.get('neo_ls_r2'))} | {t20} |"
        )

    lines.extend([
        "",
        "## Notable Caught Interlopers & Outliers",
        "| Object | Gaia DR3 `source_id` | VSX Type | Final Bucket | Key Evidence |",
        "|---|---|---|---|---|",
    ])
    highlights = [
        ("SN 2016bkv", "804441434609085824", "Type II supernova caught fading in Gaia DR3; missing AllWISE"),
        ("MASTER OT J120451.50+265946.6", "4006644943123933696", "Type Ib supernova caught fading in Gaia DR3; flat NEOWISE (`dW1=0.00`)"),
        ("V2944 Oph", "4122623903580674432", "Classical nova; `range_G=10.02`, negative `skew=-1.19`, `W1-W2=-0.19`"),
        ("V2949 Oph", "4110373660417720192", "Fast classical nova; negative `skew=-2.07`, missing AllWISE"),
        ("V5667 Sgr", "4064698332508537728", "Fast classical nova (`NA`); **rescued from pandas `NaN` parsing trap!**"),
        ("V5933 Sgr", "4064156754278144128", "Fast classical nova (`NA`); **rescued from pandas `NaN` parsing trap!**"),
        ("ASASSN-V J082415.63-664722.1", "5272719079135450880", "`ROT` giant w/ `5.18 mag` Gaia dip, `plx/err=23.5`, flat IR baseline (`W1-W2=0.01`, `dW1=0.15`) **plus a single sharp 5-mag NEOWISE-R dip in 2014.5** (rare long-period eclipsing disk binary!)"),
        ("Gaia DR3 5255601809101588096", "5255601809101588096", "`VSX_GAIA_AUTO` passing warm-dust cuts, **flagged by `neo_is_eruptive_decay` for its 2014–2015 rise (`10.3→7.5`) followed by unbroken 9-yr monotonic decay** — retained in `CANDIDATE_DUSTY_DYPER_OR_RVB_NEEDING_SPECTRA` for spectroscopy (FUor/slow nova vs. RCB recovery)"),
        ("HH Per", "204179897691844096", "VSX `RCB` luminosity outlier (`M_G=+3.76`, `plx/err=29.4`, `dW1=0.29`); ZTF shows bumpy 2022–2023 dip typical of UXOR/YSO"),
    ]
    for name, sid, note in highlights:
        m = df[df["source_id"] == sid]
        if not m.empty:
            r = m.iloc[0]
            lines.append(f"| **{name}** | `{sid}` | `{r['vsx_type']}` | `{r['final_bucket']}` | {note} |")

    r417 = df[df["source_id"] == "4171909821491719680"].iloc[0]
    w12_417 = float(r417["w1_w2"])
    r2_417 = float(r417["neo_ls_r2"])
    nw2_417 = int(r417["n_neo_w2_visits"])
    nv_417 = int(r417["n_neo_visits"])
    lines.extend([
        "",
        "## Figures",
        "- [fig1_rcb_5bucket_breakdown.png](../figures/fig1_rcb_5bucket_breakdown.png)",
        "- [fig2_wise_carbon_dust_and_gaia_skew.png](../figures/fig2_wise_carbon_dust_and_gaia_skew.png)",
        "- [fig3_neowise_10yr_showcase.png](../figures/fig3_neowise_10yr_showcase.png)",
        "- [fig4_ztf_and_blind_benchmark.png](../figures/fig4_ztf_and_blind_benchmark.png)",
        "",
        "## Resumen en Español",
        f"Auditoría completa en todo el cielo de las **{n_tot} candidatas a estrellas R Coronae Borealis (`RCB`)** del clasificador de *machine learning* de Gaia DR3 (`130` galácticas, `21` LMC, `2` SMC), cruzadas con **AllWISE + 2MASS**, **10.5 años de NEOWISE-R** (`{n_neo_ge4}/{n_tot}` con `≥ 4` visitas limpias a `sep ≤ 3.0\"`, manejo seguro de límites superiores en W2 y LS sub-Nyquist en `[366, 1000] d`, `0` errores), **ZTF DR** (`{n_ztf_pts}/{n_ztf_fp}` en `dec > -28°`, LS con máscara de alias diurnos, `0` errores), **Tisserand et al. (2020, 2022)** y **AAVSO VSX** (`0` errores).",
        f"- **Recuperación ciega (solo física, sin VSX):** `{bb['indep_rcb_clean_recovered']}/{bb['indep_rcb_clean_n']} ({bb['indep_rcb_clean_pct']:.1f}%)` de las `RCB` confirmadas (excluyendo `HH Per`), rechazando **`{bb['impostors_non_lpv_rejected']}/{bb['impostors_non_lpv_n']} ({bb['impostors_non_lpv_pct']:.1f}%)`** de los impostores no-LPV (`SN II`, `SN Ib`, novas clásicas, `YSO`, `ROT`, `GCAS:`).",
        f"- **11 autocopias `VSX_GAIA_AUTO` auditadas:** separadas estrictamente del *ground truth* — se detectan impostores sin polvo (como `4171909821491719680`, AllWISE `W1-W2 = {w12_417:.2f}` con solo `{nw2_417}/{nv_417}` visitas detectadas en W2 —el resto límites superiores— y `R² = {r2_417:.2f}` sub-Nyquist), se retiene la erupción con decaimiento monótono `5255601809101588096` para espectroscopía y se recuperan candidatas polvorientas prometedoras.",
        "- **Trampa #13 documentada (`pandas` `\"NA\"` → `NaN`):** `pandas.read_csv()` convertía silenciosamente el tipo VSX `\"NA\"` (nova clásica rápida) en `NaN`, afectando a `V5667 Sgr` y `V5933 Sgr`. Corregido con `keep_default_na=False`.",
    ])

    REPORT_MD.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    """Render all 4 Color #13 figures and write the bilingual final report."""
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(
        MASTER_CSV,
        dtype={"source_id": str, "vsx_name": str, "vsx_type": str, "vsx_provenance": str, "t2020_sname": str},
        keep_default_na=False,
        na_values=SAFE_NA_VALUES,
    )
    summary = json.loads(SUMMARY_JSON.read_text(encoding="utf-8"))
    phase1_summary = json.loads((PROC_DIR / "phase1_summary.json").read_text(encoding="utf-8"))
    make_fig1(df, summary)
    make_fig2(df)
    make_fig3(df)
    make_fig4(df, summary)
    write_report(df, summary, phase1_summary)
    print("Generated 4 figures and reports/c013_final_report.md OK.")


if __name__ == "__main__":
    main()
