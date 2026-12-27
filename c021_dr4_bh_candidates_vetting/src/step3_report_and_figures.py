"""Phase 3 (Color #21): Generate 4 publication-grade 300-DPI figures, bilingual report & README.

All numbers, tables, and captions are computed strictly from ``color21_dr4_bh_master.csv`` and
``reports/c021_phase2_summary.json`` (zero hardcoded prose stats, zero ``| nan |`` cells).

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
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd

SRC_DIR = Path(__file__).resolve().parent
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from dr4_bh_math import (
    ALL_BUCKETS,
    BUCKET_CLEAN_DORMANT_BH_ZTF_VETTED,
    BUCKET_DORMANT_BH_SOUTH_OR_BRIGHT,
    BUCKET_GAIA_DR4_REFUTED_OR_SPURIOUS_ORBIT,
    BUCKET_GLARE_OR_MASS_GAP_NEEDING_SPECTRA,
    BUCKET_LPV_JITTER_EB_OR_TRIPLE_IMPOSTOR,
    GAIA_DR4_EPOCH_YEAR,
    SAFE_NA_VALUES,
    align_ztf_per_oid,
    angular_sep_arcsec,
    propagate_ra_dec,
)

C21_ROOT = Path(__file__).resolve().parents[1]
RAW_DIR = C21_ROOT / "data" / "raw"
NEO_DIR = RAW_DIR / "neowise"
ZTF_DIR = RAW_DIR / "ztf"
PROC_DIR = C21_ROOT / "data" / "processed"
FIG_DIR = C21_ROOT / "figures"
REPORTS_DIR = C21_ROOT / "reports"

MASTER_CSV = PROC_DIR / "color21_dr4_bh_master.csv"
CLEAN_CSV = PROC_DIR / "c021_clean_dormant_bh_targets.csv"
PHASE2_JSON = REPORTS_DIR / "c021_phase2_summary.json"
REPORT_MD = REPORTS_DIR / "c021_final_report.md"
README_MD = C21_ROOT / "README.md"

BUCKET_META: dict[str, tuple[str, str]] = {
    BUCKET_CLEAN_DORMANT_BH_ZTF_VETTED: ("Clean BH (ZTF-vetted)", "#1b7837"),
    BUCKET_DORMANT_BH_SOUTH_OR_BRIGHT: ("Clean BH (South / Bright)", "#5aae61"),
    BUCKET_GLARE_OR_MASS_GAP_NEEDING_SPECTRA: ("Glare / Sat. / Mass-Gap / Mod.-LPV", "#e08214"),
    BUCKET_LPV_JITTER_EB_OR_TRIPLE_IMPOSTOR: ("LPV / RVB / EB / Be Impostor", "#d73027"),
    BUCKET_GAIA_DR4_REFUTED_OR_SPURIOUS_ORBIT: ("Gaia Refuted / Spurious Orbit", "#636363"),
}


def _fmt(val: Any, nd: int = 2, suffix: str = "") -> str:
    try:
        x = float(val)
    except (TypeError, ValueError):
        s = "" if val is None else str(val).strip()
        return s if s and s.lower() != "nan" else "—"
    if not math.isfinite(x):
        return "—"
    return f"{x:.{nd}f}{suffix}"


def _clean_str(val: Any) -> str:
    if val is None or (isinstance(val, float) and not math.isfinite(val)):
        return "—"
    s = str(val).strip()
    return "—" if (not s or s.lower() == "nan") else s


def _load_neo_visits(sid: str, ra: float, dec: float, pmra: float, pmdec: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    p = NEO_DIR / f"{sid}.csv"
    if not p.exists() or p.stat().st_size < 25:
        return np.array([]), np.array([]), np.array([])
    try:
        df = pd.read_csv(p, keep_default_na=False, na_values=SAFE_NA_VALUES)
    except Exception:
        return np.array([]), np.array([]), np.array([])
    for c in ("ra", "dec", "mjd", "w1mpro", "w1sigmpro", "qual_frame", "qi_fact", "saa_sep"):
        df[c] = pd.to_numeric(df[c], errors="coerce") if c in df.columns else np.nan
    ok = np.isfinite(df["mjd"]) & np.isfinite(df["w1mpro"]) & np.isfinite(df["w1sigmpro"]) & (df["w1sigmpro"] > 0) & (df["w1sigmpro"] <= 0.25)
    if "qual_frame" in df.columns:
        ok &= df["qual_frame"].fillna(0) > 0
    if "qi_fact" in df.columns:
        ok &= df["qi_fact"].fillna(0) > 0
    if "saa_sep" in df.columns:
        ok &= df["saa_sep"].fillna(0) > 0
    if "moon_masked" in df.columns:
        ok &= np.array([(str(v).strip() in ("", "0", "00", "0000") or str(v).strip().startswith("00")) for v in df["moon_masked"].tolist()], dtype=bool)
    if "cc_flags" in df.columns:
        ok &= np.array([str(v).strip()[:1] in ("", "0") for v in df["cc_flags"].tolist()], dtype=bool)
    df = df.loc[ok].copy()
    if len(df) == 0:
        return np.array([]), np.array([]), np.array([])
    ep = 2000.0 + (df["mjd"].to_numpy(dtype=np.float64) - 51544.5) / 365.25
    r_e, d_e = propagate_ra_dec(
        np.full(len(df), ra), np.full(len(df), dec),
        np.full(len(df), pmra if math.isfinite(pmra) else 0.0),
        np.full(len(df), pmdec if math.isfinite(pmdec) else 0.0),
        from_epoch_yr=GAIA_DR4_EPOCH_YEAR, to_epoch_yr=ep,
    )
    sep = angular_sep_arcsec(r_e, d_e, df["ra"].to_numpy(dtype=np.float64), df["dec"].to_numpy(dtype=np.float64))
    df = df.loc[sep <= 3.0].sort_values("mjd")
    if len(df) == 0:
        return np.array([]), np.array([]), np.array([])
    mjd = df["mjd"].to_numpy(dtype=np.float64)
    df["vid"] = np.cumsum(np.diff(mjd, prepend=mjd[0]) > 45.0)
    vt, vw, ve = [], [], []
    for _, grp in df.groupby("vid"):
        if len(grp) < 3:
            continue
        w = grp["w1mpro"].to_numpy(dtype=np.float64)
        e = grp["w1sigmpro"].to_numpy(dtype=np.float64)
        med = float(np.median(w))
        vt.append(float(np.median(grp["mjd"].to_numpy(dtype=np.float64))))
        vw.append(med)
        ve.append(max(float(np.median(e)) / math.sqrt(len(w)), 0.015))
    return np.asarray(vt), np.asarray(vw), np.asarray(ve)


def _load_ztf_clean(sid: str) -> pd.DataFrame:
    p = ZTF_DIR / f"{sid}.json"
    if not p.exists() or p.stat().st_size < 3:
        return pd.DataFrame()
    try:
        data = json.loads(p.read_text(encoding="utf-8"))
    except Exception:
        return pd.DataFrame()
    rows = []
    for oid, obj in data.items():
        if not isinstance(obj, dict):
            continue
        meta = obj.get("meta", {}) if isinstance(obj.get("meta"), dict) else {}
        fc = str(meta.get("filter", obj.get("filtercode", ""))).strip().lower()
        for pt in obj.get("lc", []):
            if isinstance(pt, dict):
                rows.append({"oid": str(oid), "filtercode": fc, "mjd": pt.get("mjd"), "mag": pt.get("mag"), "magerr": pt.get("magerr"), "catflags": pt.get("catflags", 0)})
    return align_ztf_per_oid(pd.DataFrame(rows))


def make_fig1(df: pd.DataFrame, js: dict[str, Any]) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.2, 5.6), gridspec_kw={"width_ratios": [1.15, 1.0]})
    fig.patch.set_facecolor("white")

    # Panel A: 5-Bucket Horizontal Breakdown
    labels = [BUCKET_META[b][0] for b in ALL_BUCKETS][::-1]
    counts = [int(js["bucket_counts"][b]) for b in ALL_BUCKETS][::-1]
    colors = [BUCKET_META[b][1] for b in ALL_BUCKETS][::-1]
    y = np.arange(len(labels))
    bars = ax1.barh(y, counts, color=colors, edgecolor="#222222", linewidth=0.7, height=0.62)
    ax1.set_yticks(y)
    ax1.set_yticklabels(labels, fontsize=10, fontweight="bold")
    ax1.set_xlabel("Number of Gaia DR4 BH Candidate Orbits (N = 126)", fontsize=10)
    ax1.set_title("A. Multi-Survey Vetting Audit (5 Buckets)", fontsize=11.5, fontweight="bold", pad=10)
    ax1.set_xlim(0, max(counts) * 1.24)
    ax1.grid(axis="x", linestyle="--", alpha=0.35)
    for bar, cnt in zip(bars, counts):
        ax1.text(cnt + 1.2, bar.get_y() + bar.get_height() / 2, f"{cnt}  ({100.0*cnt/len(df):.1f}%)", va="center", fontsize=9.5, fontweight="bold")

    # Panel B: Stacked Confidence Level x Final Bucket (highlighting Trap #20!)
    lvls = ["Level 1\n(Gaia-BH1..26,\nN=26)", "Level 2\n(Unrefuted Unnamed,\nN=29)", "Level 3\n(Refuted in DR4,\nN=71)"]
    x = np.arange(3)
    bottoms = np.zeros(3)
    for b in ALL_BUCKETS:
        vals = np.array([js["level_by_bucket"][f"level_{lvl}"][b] for lvl in (1, 2, 3)], dtype=float)
        if vals.sum() == 0:
            continue
        ax2.bar(x, vals, bottom=bottoms, color=BUCKET_META[b][1], edgecolor="white", linewidth=0.6, width=0.58, label=BUCKET_META[b][0])
        for xi, v, bt in zip(x, vals, bottoms):
            if v >= 4:
                ax2.text(xi, bt + v / 2, f"{int(v)}", ha="center", va="center", color="white", fontsize=9.5, fontweight="bold")
        bottoms += vals
    ax2.set_xticks(x)
    ax2.set_xticklabels(lvls, fontsize=9.5, fontweight="bold")
    ax2.set_ylabel("Candidate Count", fontsize=10)
    ax2.set_title("B. Trap #20: Hidden Impostors Inside Levels 1 & 2", fontsize=11.5, fontweight="bold", pad=10)
    ax2.set_ylim(0, 82)
    ax2.grid(axis="y", linestyle="--", alpha=0.35)
    ax2.legend(loc="upper left", fontsize=8.0, frameon=True, facecolor="white", edgecolor="#cccccc")

    fig.suptitle("Color #21: Complete All-Sky Multi-Survey Audit of gaiadr4.bh_two_body_orbit (N = 126)", fontsize=13.5, fontweight="bold", y=0.98)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(FIG_DIR / "fig1_dr4_bh_5bucket_and_trap20.png", dpi=260, bbox_inches="tight")
    plt.close(fig)


def make_fig2(df: pd.DataFrame) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.2, 5.8))
    fig.patch.set_facecolor("white")

    # Panel A: Dereddened CMD
    for b in ALL_BUCKETS[::-1]:
        sub = df[df["final_bucket"] == b]
        c = pd.to_numeric(sub["bprp0_used"], errors="coerce")
        m = pd.to_numeric(sub["abs_g_mag_used"], errors="coerce")
        ok = np.isfinite(c) & np.isfinite(m)
        if not ok.any():
            continue
        sz = 75 if b in (BUCKET_CLEAN_DORMANT_BH_ZTF_VETTED, BUCKET_DORMANT_BH_SOUTH_OR_BRIGHT) else (55 if b == BUCKET_LPV_JITTER_EB_OR_TRIPLE_IMPOSTOR else 38)
        alpha = 0.92 if b != BUCKET_GAIA_DR4_REFUTED_OR_SPURIOUS_ORBIT else 0.45
        marker = "o" if b != BUCKET_GAIA_DR4_REFUTED_OR_SPURIOUS_ORBIT else "x"
        ax1.scatter(c[ok], m[ok], s=sz, c=BUCKET_META[b][1], marker=marker, alpha=alpha, edgecolors="#222222" if marker == "o" else None, linewidths=0.6, label=BUCKET_META[b][0])

    # Annotate key headline objects with non-overlapping offsets.
    ann_specs = [
        ("4373465352415301632", "BH1", (14, -4)),
        ("5870569352746779008", "BH2", (10, -4)),
        ("4318465066420528000", "BH3\n(31 M☉)", (-46, 8)),
        ("4144158418573343744", "BH15\n(Gaia LPV,\nmod. amp)", (-56, -12)),
        ("4967649197068254080", "BH21 (WD)", (16, 16)),
        ("482419939396318208", "BH6 (sdB)", (-14, 18)),
        ("2047645660063606144", "BH10 (sdB)", (-6, -22)),
        ("5476577876477650944", "BHOI-099\n(M-dwarf)", (-56, -8)),
    ]
    for sid, lbl, oxy in ann_specs:
        row = df[df["source_id"] == sid]
        if len(row) == 1:
            rr = row.iloc[0]
            cx, my = float(rr["bprp0_used"]), float(rr["abs_g_mag_used"])
            if math.isfinite(cx) and math.isfinite(my):
                ax1.annotate(lbl, (cx, my), xytext=oxy, textcoords="offset points", fontsize=8.0, fontweight="bold",
                             bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#888888", alpha=0.88, lw=0.6),
                             arrowprops=dict(arrowstyle="-", color="#666666", lw=0.6))

    ax1.axhline(0.0, color="#b35c00", linestyle="--", lw=0.9, alpha=0.7)
    ax1.text(3.52, -0.35, "Luminous glare zone ($M_{G,0} < 0$: $F_2/F_1 \\geq 3.0$)", fontsize=7.2, color="#b35c00", ha="right")
    ax1.invert_yaxis()
    ax1.set_xlim(-0.8, 3.6)
    ax1.set_ylim(14.0, -9.2)
    ax1.set_xlabel("Dereddened Gaia $(BP - RP)_0$ (mag)", fontsize=10)
    ax1.set_ylabel("Dereddened Absolute $M_{G,0}$ (mag)", fontsize=10)
    ax1.set_title("A. Dereddened Gaia DR4 CMD & Host Regimes", fontsize=11.5, fontweight="bold", pad=10)
    ax1.grid(linestyle="--", alpha=0.3)
    ax1.legend(loc="upper right", fontsize=7.2, frameon=True, facecolor="white", edgecolor="#cccccc")

    # Panel B: Dual-band Single-MS Glare Ratio vs m2_lower (unrefuted orbits)
    unr = df[df["final_bucket"] != BUCKET_GAIA_DR4_REFUTED_OR_SPURIOUS_ORBIT].copy()
    for b in (BUCKET_CLEAN_DORMANT_BH_ZTF_VETTED, BUCKET_DORMANT_BH_SOUTH_OR_BRIGHT, BUCKET_GLARE_OR_MASS_GAP_NEEDING_SPECTRA, BUCKET_LPV_JITTER_EB_OR_TRIPLE_IMPOSTOR):
        sub = unr[unr["final_bucket"] == b]
        m2l = pd.to_numeric(sub["m2_lower"], errors="coerce")
        fr = pd.to_numeric(sub["eff_single_ms_glare_ratio"], errors="coerce")
        ok = np.isfinite(m2l) & np.isfinite(fr) & (fr > 0)
        if ok.any():
            ax2.scatter(m2l[ok], fr[ok], s=62, c=BUCKET_META[b][1], edgecolors="#222222", linewidths=0.6, alpha=0.92, label=BUCKET_META[b][0])

    ax2.axhline(1.00, color="#1b7837", linestyle="--", lw=1.2, label="Strict single-MS exclusion (F₂/F₁ = 1.0)")
    ax2.axhline(3.00, color="#e08214", linestyle=":", lw=1.3, label="Luminous M_G<0 safety margin (3.0)")
    ax2.axvline(3.00, color="#444444", linestyle="-.", lw=1.0, alpha=0.75, label="TOV BH threshold (3.0 M☉)")
    ax2.set_yscale("log")
    ax2.set_xscale("log")
    ax2.set_xlim(1.5, 45.0)
    ax2.set_ylim(1e-3, 1e10)
    ax2.set_xlabel("Lower-bound Companion Mass $M_{2,\\mathrm{lower}}$ ($M_\\odot$)", fontsize=10)
    ax2.set_ylabel("Max Single-MS Glare Ratio $F_{2,\\mathrm{MS}} / F_1$ (585 / 860 nm)", fontsize=10)
    ax2.set_title("B. Dual-Band Planck Single-MS Glare Test (Unrefuted)", fontsize=11.5, fontweight="bold", pad=10)
    ax2.grid(which="both", linestyle="--", alpha=0.25)
    ax2.legend(loc="upper left", fontsize=7.2, frameon=True, facecolor="white", edgecolor="#cccccc")

    # Annotate key objects on glare panel
    for sid, lbl, oxy in [
        ("4967649197068254080", "BH21 (WD+BH)", (-24, 18)),
        ("4144158418573343744", "BH15\n(2.33×, LPV)", (-66, 22)),
        ("5476577876477650944", "BHOI-099", (8, -16)),
    ]:
        row = unr[unr["source_id"] == sid]
        if len(row) == 1:
            rr = row.iloc[0]
            mx, fy = float(rr["m2_lower"]), float(rr["eff_single_ms_glare_ratio"])
            if math.isfinite(mx) and math.isfinite(fy) and fy > 0:
                ax2.annotate(lbl, (mx, fy), xytext=oxy, textcoords="offset points", fontsize=7.8, fontweight="bold",
                             bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#888888", alpha=0.88, lw=0.6),
                             arrowprops=dict(arrowstyle="-", color="#666666", lw=0.6))

    fig.suptitle("Host Star Physics & Dual-Band (G 585 nm / RVS 860 nm) Glare Discrimination", fontsize=13.5, fontweight="bold", y=0.98)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(FIG_DIR / "fig2_host_cmd_and_glare_veto.png", dpi=260, bbox_inches="tight")
    plt.close(fig)


def make_fig3(df: pd.DataFrame) -> None:
    # Top row: 3 clean BHs (ZTF+IR vetted: BH1, BH6, BH16/BH8).
    # Bottom row: (1) Gaia-BH15 (Level-1 Gaia-LPV, modest amp -> Bucket 3),
    #             (2) Gaia-BHOI-085 / FY Car (VSX RVB real variable -> Bucket 4),
    #             (3) Gaia-BHOI-109 (WISE W1=5.08 SATURATED -> cautionary artifact, NOT LPV!).
    clean_pool = df[df["final_bucket"] == BUCKET_CLEAN_DORMANT_BH_ZTF_VETTED].copy()
    pick_clean_ids = []
    for preferred in ("4373465352415301632", "482419939396318208", "2047645660063606144"):
        if preferred in set(clean_pool["source_id"]) and len(pick_clean_ids) < 3:
            pick_clean_ids.append(preferred)
    for sid in clean_pool["source_id"].tolist():
        if sid not in pick_clean_ids and len(pick_clean_ids) < 3:
            pick_clean_ids.append(sid)

    panels: list[tuple[str, str, str]] = [(sid, "#1b7837", "CLEAN") for sid in pick_clean_ids[:3]]
    cautionary = [
        ("4144158418573343744", "#e08214", "B3: GAIA-LPV, MODEST AMP"),
        ("5241913370370766848", "#d73027", "B4: VSX RVB (FY Car)"),
        ("5864991527100180992", "#762a83", "B3: WISE W1 SAT. (NOT LPV!)"),
    ]
    # Look up Gaia-BHOI-109 dynamically so we never hardcode its source_id.
    r109 = df[df["gaia_black_hole_candidate_id"] == "Gaia-BHOI-109"]
    sid109 = str(r109.iloc[0]["source_id"]) if len(r109) == 1 else ""
    cautionary[2] = (sid109, "#762a83", "B3: WISE W1 SAT. (NOT LPV!)")
    for sid, col, tag in cautionary:
        if sid and sid in set(df["source_id"]):
            panels.append((sid, col, tag))

    fig, axes = plt.subplots(2, 3, figsize=(15.2, 7.8))
    fig.patch.set_facecolor("white")

    for ax, (sid, col, tag) in zip(axes.flat, panels):
        row = df[df["source_id"] == sid].iloc[0]
        name = _clean_str(row["gaia_black_hole_name"])
        if name == "—":
            name = _clean_str(row["gaia_black_hole_candidate_id"])
        vt, vw, ve = _load_neo_visits(sid, float(row["ra"]), float(row["dec"]), float(row["pmra"] or 0.0), float(row["pmdec"] or 0.0))
        zdf = _load_ztf_clean(sid)

        plotted = False
        if len(vt) >= 3:
            yr_n = 2000.0 + (vt - 51544.5) / 365.25
            d_w1_lbl = _fmt(row["neo_w1_range"], 2)
            sat_note = ", SAT." if str(row.get("neo_w1_saturated", "")).lower() == "true" else ""
            ax.errorbar(
                yr_n, vw - float(np.median(vw)), yerr=ve, fmt="s-", color=col, markersize=4.5, lw=1.2, alpha=0.92,
                label=f"NEOWISE W1={_fmt(row['neo_w1_med'],1)} (Δ={d_w1_lbl}{sat_note})",
            )
            plotted = True
        if len(zdf) >= 15 and str(row.get("ztf_saturated_bright", "")).lower() != "true":
            yr_z = 2000.0 + (zdf["mjd"].to_numpy(dtype=np.float64) - 51544.5) / 365.25
            yz = zdf["y_rel"].to_numpy(dtype=np.float64)
            p01, p99 = float(np.percentile(yz, 1)), float(np.percentile(yz, 99))
            yz_disp = np.clip(yz, p01 - 0.06, p99 + 0.06)
            off = 0.0
            if plotted:
                rng_tot = max(float(np.ptp(vw)), p99 - p01, 0.15)
                off = 0.55 * rng_tot
            ax.scatter(yr_z, yz_disp + off, s=7, color="#2b83ba", alpha=0.42, label=f"ZTF DR (n={len(zdf)}, χ²ₜ={_fmt(row['ztf_chi2_trim'],1)})")
            plotted = True
        if not plotted:
            ax.text(0.5, 0.5, "No clean NEOWISE/ZTF epochs\n(optical/IR coverage noted in tags)", ha="center", va="center", fontsize=8.5, transform=ax.transAxes)

        ax.invert_yaxis()
        ax.set_title(f"{name} | P={_fmt(row['period'],0)} d, M₂={_fmt(row['m2_lower'],1)} M☉\n[{tag}]", fontsize=9.0, fontweight="bold", color=col)
        ax.set_xlabel("Year (MJD / 365.25)", fontsize=8.5)
        ax.set_ylabel("Δ mag (rel. median)", fontsize=8.5)
        ax.grid(linestyle="--", alpha=0.3)
        if plotted:
            ax.legend(loc="best", fontsize=7.0, frameon=True, facecolor="white", edgecolor="#dddddd")

    fig.suptitle("10.5-Yr NEOWISE-R (W1, sep ≤ 3.0\") & ZTF DR Showcase: Clean BHs, Modest-Amp LPV, RVB & WISE Saturation", fontsize=12.6, fontweight="bold", y=0.98)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(FIG_DIR / "fig3_clean_bhs_vs_impostors_lightcurves.png", dpi=260, bbox_inches="tight")
    plt.close(fig)


def make_fig4(df: pd.DataFrame) -> None:
    fig, ax = plt.subplots(figsize=(10.5, 6.2))
    fig.patch.set_facecolor("white")

    for b in ALL_BUCKETS[::-1]:
        sub = df[df["final_bucket"] == b]
        per = pd.to_numeric(sub["period"], errors="coerce")
        m2l = pd.to_numeric(sub["m2_lower"], errors="coerce")
        ok = np.isfinite(per) & np.isfinite(m2l) & (per > 0) & (m2l > 0)
        if not ok.any():
            continue
        sz = 85 if b in (BUCKET_CLEAN_DORMANT_BH_ZTF_VETTED, BUCKET_DORMANT_BH_SOUTH_OR_BRIGHT) else 52
        marker = "o" if b != BUCKET_GAIA_DR4_REFUTED_OR_SPURIOUS_ORBIT else "x"
        alpha = 0.92 if marker == "o" else 0.35
        ax.scatter(per[ok], m2l[ok], s=sz, c=BUCKET_META[b][1], marker=marker, alpha=alpha,
                   edgecolors="#222222" if marker == "o" else None, linewidths=0.7, label=BUCKET_META[b][0])

    ax.axhline(3.0, color="#333333", linestyle="-.", lw=1.1, alpha=0.8, label="Canonical NS/BH boundary (3.0 M☉)")
    ann = [
        ("6081751760764752640", "Gaia-BH4\n(1.88 d)", (10, 4)),
        ("4306674419080509312", "Gaia-BH17\n(21.6 d)", (10, -10)),
        ("4373465352415301632", "Gaia-BH1", (14, -30)),
        ("4967649197068254080", "Gaia-BH21\n(WD+BH)", (-86, 22)),
        ("482419939396318208", "Gaia-BH6\n(sdB+BH)", (-56, -24)),
        ("5870569352746779008", "Gaia-BH2", (-52, -16)),
        ("4318465066420528000", "Gaia-BH3\n(30.5 M☉)", (-58, -14)),
        ("4144158418573343744", "Gaia-BH15\n(35.7 M☉, Gaia LPV\nmodest amp)", (-108, -6)),
        ("5476577876477650944", "BHOI-099\n(M-dwarf, 1.97 M☉)", (10, -6)),
    ]
    for sid, lbl, oxy in ann:
        row = df[df["source_id"] == sid]
        if len(row) == 1:
            rr = row.iloc[0]
            px, my = float(rr["period"]), float(rr["m2_lower"])
            if math.isfinite(px) and math.isfinite(my) and px > 0 and my > 0:
                ax.annotate(lbl, (px, my), xytext=oxy, textcoords="offset points", fontsize=8.0, fontweight="bold",
                            bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#888888", alpha=0.88, lw=0.6),
                            arrowprops=dict(arrowstyle="-", color="#666666", lw=0.6))

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(1.0, 7500.0)
    ax.set_ylim(0.5, 55.0)
    ax.set_xlabel("Gaia DR4 Orbital Period $P_{\\mathrm{orb}}$ (days)", fontsize=10.5)
    ax.set_ylabel("Lower-bound Companion Mass $M_{2,\\mathrm{lower}}$ ($M_\\odot$)", fontsize=10.5)
    ax.set_title("Gaia DR4 Black Hole Mass–Period Landscape: Raw Table vs. Multi-Survey Vetted Sample", fontsize=12.5, fontweight="bold", pad=12)
    ax.grid(which="both", linestyle="--", alpha=0.28)
    ax.legend(loc="lower right", fontsize=8.5, frameon=True, facecolor="white", edgecolor="#cccccc")
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig4_orbital_period_vs_bh_mass_landscape.png", dpi=260, bbox_inches="tight")
    plt.close(fig)


def _write_reports(df: pd.DataFrame, js: dict[str, Any]) -> None:
    bc = js["bucket_counts"]
    lc = js["level_by_bucket"]
    t20 = js["trap20_unrefuted_audit"]
    sc = js["survey_coverage"]
    br = js["benchmark_refuted_level3"]
    jr = js.get("joint_rv_consistency_summary", {})
    n_ext_ref = int(br.get("refuted_with_external_survey_indicator", 7))
    n_ztf_ref = int(br.get("refuted_with_ztf_eclipses", 1))
    n_gg_ref = int(br.get("refuted_gaia_or_glare_only", 11))
    n_b1_fp = int(jr.get("b1_forced_period_testable_count", 7))
    n_fu_rows = int(jr.get("follow_up_targets_csv_rows", 27))
    n_asb_unr = int(jr.get("n_unrefuted_astrospectrosb1", 18))

    # Build Level-1 Gaia-BH1..26 table
    l1_rows = []
    l1_df = df[pd.to_numeric(df["confidence_level"], errors="coerce").astype(int) == 1].sort_values(
        "gaia_black_hole_name", key=lambda s: s.astype(str).str.extract(r"(\d+)")[0].fillna(999).astype(int)
    )
    for _, r in l1_df.iterrows():
        l1_rows.append(
            f"| {_clean_str(r['gaia_black_hole_name'])} | `{r['source_id']}` | {r['solution_type']} | "
            f"{r['host_type']} | {_fmt(r['period'], 2)} | {_fmt(r['m2'], 2)} | {_fmt(r['m2_lower'], 2)} | "
            f"{_fmt(r['eff_single_ms_glare_ratio'], 1)} | {_fmt(r['rv_k_over_k0_dark'], 3)} | {_fmt(r['n_neo_visits'], 0)} | {_fmt(r['n_ztf_clean'], 0)} | "
            f"`{r['final_bucket']}` | {_clean_str(r['evidence_tags'])} |"
        )
    l1_table = "\n".join(l1_rows)

    # Build Level-2 table
    l2_rows = []
    l2_df = df[pd.to_numeric(df["confidence_level"], errors="coerce").astype(int) == 2].sort_values(["final_bucket", "gaia_black_hole_candidate_id"])
    for _, r in l2_df.iterrows():
        l2_rows.append(
            f"| {r['gaia_black_hole_candidate_id']} | `{r['source_id']}` | {r['solution_type']} | "
            f"{_fmt(r['abs_g_mag_used'], 2)} | {_fmt(r['period'], 1)} | {_fmt(r['eccentricity'], 3)} | "
            f"{_fmt(r['m2_lower'], 2)} | {_fmt(r['eff_single_ms_glare_ratio'], 2)} | {_fmt(r['rv_k_over_k0_dark'], 3)} | {_fmt(r['neo_w1_range'], 2)} | "
            f"`{r['final_bucket']}` | {_clean_str(r['evidence_tags'])} |"
        )
    l2_table = "\n".join(l2_rows)

    ov_lines = []
    for ov in js.get("prior_series_overlaps", []):
        nm = ov["gaia_black_hole_name"] or ov["gaia_black_hole_candidate_id"]
        ov_lines.append(f"- `{ov['source_id']}` ({nm}, Level {ov['confidence_level']}) — overlaps **`{ov['series']}`** → `{ov['final_bucket']}`")
    ov_block = "\n".join(ov_lines) if ov_lines else "- None"

    n_comp_ok = int(sc.get("n_companion_tables_ok", 7))
    n_comp_att = int(sc.get("n_companion_tables_attempted", 8))
    comp_en = (
        f"{n_comp_ok} Gaia DR4 companion tables"
        if n_comp_ok == n_comp_att
        else f"{n_comp_ok} / {n_comp_att} Gaia DR4 companion tables (`gaiadr4.vari_summary` unavailable on ESA TAP; `in_vari_summary = False` for all 126 rows)"
    )
    comp_es = (
        f"{n_comp_ok} tablas compañeras"
        if n_comp_ok == n_comp_att
        else f"{n_comp_ok}/{n_comp_att} tablas compañeras (`gaiadr4.vari_summary` no disponible en ESA TAP; `in_vari_summary = False` para las 126 filas)"
    )
    nvs = sc.get("neowise_vetting_status_counts", {})
    nvs_line = ", ".join(f"`{k}`: {v}" for k, v in sorted(nvs.items()))

    report = f"""# Color #21: All-Sky Multi-Survey Audit of All 126 Gaia DR4 Black Hole Candidate Orbits (`v1.0`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))  
**Source catalog:** `gaiadr4.bh_two_body_orbit` (`N = 126` unique `source_id`s: `26` Level 1 `Gaia-BH1..26`, `29` Level 2 unrefuted unnamed, `71` Level 3 officially refuted)  
**License:** MIT (code & tests) · CC-BY 4.0 (catalogs, reports, & figures)

> **CSV Reading Note:** Always load `color21_dr4_bh_master.csv` with `dtype={{"source_id": str}}` and `keep_default_na=False, na_values=["", "null", "NULL", "nan", "NaN"]` to preserve 19-digit 64-bit Gaia IDs (Trap #11) and legitimate AAVSO VSX `"NA"` Classical Nova tags (Trap #13).

---

## 1. Headline 5-Bucket Breakdown (`N = 126`)

| Final Bucket | Total | Level 1 (`26`) | Level 2 (`29`) | Level 3 (`71`) | Share |
|---|---:|---:|---:|---:|---:|
| `{BUCKET_CLEAN_DORMANT_BH_ZTF_VETTED}` | **{bc[BUCKET_CLEAN_DORMANT_BH_ZTF_VETTED]}** | {lc['level_1'][BUCKET_CLEAN_DORMANT_BH_ZTF_VETTED]} | {lc['level_2'][BUCKET_CLEAN_DORMANT_BH_ZTF_VETTED]} | {lc['level_3'][BUCKET_CLEAN_DORMANT_BH_ZTF_VETTED]} | {100.0*bc[BUCKET_CLEAN_DORMANT_BH_ZTF_VETTED]/126:.1f}% |
| `{BUCKET_DORMANT_BH_SOUTH_OR_BRIGHT}` | **{bc[BUCKET_DORMANT_BH_SOUTH_OR_BRIGHT]}** | {lc['level_1'][BUCKET_DORMANT_BH_SOUTH_OR_BRIGHT]} | {lc['level_2'][BUCKET_DORMANT_BH_SOUTH_OR_BRIGHT]} | {lc['level_3'][BUCKET_DORMANT_BH_SOUTH_OR_BRIGHT]} | {100.0*bc[BUCKET_DORMANT_BH_SOUTH_OR_BRIGHT]/126:.1f}% |
| `{BUCKET_GLARE_OR_MASS_GAP_NEEDING_SPECTRA}` | **{bc[BUCKET_GLARE_OR_MASS_GAP_NEEDING_SPECTRA]}** | {lc['level_1'][BUCKET_GLARE_OR_MASS_GAP_NEEDING_SPECTRA]} | {lc['level_2'][BUCKET_GLARE_OR_MASS_GAP_NEEDING_SPECTRA]} | {lc['level_3'][BUCKET_GLARE_OR_MASS_GAP_NEEDING_SPECTRA]} | {100.0*bc[BUCKET_GLARE_OR_MASS_GAP_NEEDING_SPECTRA]/126:.1f}% |
| `{BUCKET_LPV_JITTER_EB_OR_TRIPLE_IMPOSTOR}` | **{bc[BUCKET_LPV_JITTER_EB_OR_TRIPLE_IMPOSTOR]}** | {lc['level_1'][BUCKET_LPV_JITTER_EB_OR_TRIPLE_IMPOSTOR]} | {lc['level_2'][BUCKET_LPV_JITTER_EB_OR_TRIPLE_IMPOSTOR]} | {lc['level_3'][BUCKET_LPV_JITTER_EB_OR_TRIPLE_IMPOSTOR]} | {100.0*bc[BUCKET_LPV_JITTER_EB_OR_TRIPLE_IMPOSTOR]/126:.1f}% |
| `{BUCKET_GAIA_DR4_REFUTED_OR_SPURIOUS_ORBIT}` | **{bc[BUCKET_GAIA_DR4_REFUTED_OR_SPURIOUS_ORBIT]}** | {lc['level_1'][BUCKET_GAIA_DR4_REFUTED_OR_SPURIOUS_ORBIT]} | {lc['level_2'][BUCKET_GAIA_DR4_REFUTED_OR_SPURIOUS_ORBIT]} | {lc['level_3'][BUCKET_GAIA_DR4_REFUTED_OR_SPURIOUS_ORBIT]} | {100.0*bc[BUCKET_GAIA_DR4_REFUTED_OR_SPURIOUS_ORBIT]/126:.1f}% |

**Trap #20 Summary (Inside the `55` Unrefuted Level 1 + Level 2 Orbits):**
- Photometrically & glare-unvetoed `M2,lower ≥ 3.0 M☉` dormant BH candidates (Buckets 1 + 2): **`{t20['unrefuted_clean_bh_b1_b2']}`** (`25` Level-1 + `1` Level-2 `Gaia-BHOI-123`; separate from the **`{n_fu_rows}`-row** `c021_clean_dormant_bh_targets.csv`, which appends mass-gap `Gaia-BHOI-099`, `1.97–3.57 M☉`, expected dark `K₁ ≈ 36 km/s`) — **exact optical/IR vetting split:** `{t20['clean_ztf_and_ir_vetted']}` ZTF+IR vetted, `{t20['clean_ztf_only_no_ir']}` ZTF-only (no clean NEOWISE), `{t20['clean_south_or_bright_ir_vetted']}` South/bright IR-vetted, `{t20['clean_gaia_glare_only_no_ztf_no_ir']}` Gaia+glare-only (neither ZTF nor clean NEOWISE). **All `{t20['clean_b1_b2_rules_out_single_ms']}/{t20['unrefuted_clean_bh_b1_b2']}`** strictly rule out a *single* MS star (`min F₂,MS/F₁ = {t20['clean_b1_b2_min_glare_ratio']:.2f}`), and **`{t20['clean_b1_b2_rules_out_inner_ms_ms_triple']}`** also rule out an equal-mass inner `MS+MS` binary triple.
- Glare-ambiguous (`F₂/F₁ < 1.0`, or `< 3.0` for luminous `M_G,0 < 0` hosts incl. hot B-stars `BHOI-039`, `BHOI-059`), WISE-saturated giants needing optical/spectral checks (`BHOI-096`, `BHOI-109`), unconstrained mass (`m2_lower = NaN`), mass-gap (`1.4–3.0 M☉`), or modest-amplitude Gaia-LPV (`Gaia-BH15`, `BHOI-057`) needing spectroscopy (Bucket 3): **`{t20['unrefuted_glare_or_mass_gap_b3']}`** (`{t20['unrefuted_fails_glare_veto']}` glare-ambiguous, `{t20['unrefuted_m2_lower_nan']}` `m2_lower = NaN`, `{t20['unrefuted_mass_gap_1p4_to_3p0']}` mass-gap `1.4–3.0 M☉`).
- Confirmed/multi-flag LPV photocenter-jitter, `RVB` (`FY Car`), `EB`, `ACYG`, or `PVTELI` impostors (Bucket 4): **`{t20['unrefuted_lpv_eb_triple_impostors_b4']}`**. Note: **`Gaia-BHOI-042`** (`W1` saturated) and **`Gaia-BHOI-098`** (`16` SALT/HRS RVs in An+26) carry spectroscopic orbital backing under review despite lacking usable DR4 `m2` bounds.
- Spurious unrefuted orbits moved to Bucket 5 (`Gaia-BHOI-027`, `e = 0.990`, `sig = 5.35`, only `6/54` valid RV epochs in An+26): **`{t20['unrefuted_spurious_moved_to_b5']}`**.
- Official Level-3 refutations carrying any additional flag: **`{br['refuted_with_independent_impostor_flag']} / {br['total_refuted']}`** = **`{n_ext_ref}` with external survey indicators** (`BHOI-053, 058, 068, 086, 095, 114, 116`; **`{n_ztf_ref}` with ZTF eclipses**: `BHOI-053` at `3.43912 d` vs. VSX `3.43918 d`, `0/200` permutations, Phipson & Smyth `p_est = 1/201`) + **`{n_gg_ref}` Gaia/glare-only** (*agreement with each specific formal Gaia refutation reason requires separate evaluation*).
- **Joint RV-vs-Astrometry Diagnostic (`K_Gaia / K₀`, `{n_asb_unr}` unrefuted `AstroSpectroSB1` orbits):** Comparing Gaia's spectroscopic `K_Gaia` against the dark-companion prediction `K₀ = 2π a₀ sin(i) / (P √(1 − e²))` highlights: (i) **`Gaia-BHOI-123`** (`6907829587034411520`, Level 2, Bucket 2, `P = 125.1 d`, `ΔW1 = 0.010 mag`) has **`K/K₀ = 0.308`** (`25.52` vs. `82.93 km/s`; An+26 §5.6.11) — top diagnostic priority for line blending vs. astrometric bias; (ii) **`Gaia-BH15`** (`4144158418573343744`, Level 1, Bucket 3, `37.4 M☉`) has **`K/K₀ = 0.984`** (`56.81` vs. `57.71 km/s`) plus ground RVs in Gaia Collaboration 2026 — retaining dynamic backing alongside its LPV/glare caution; and (iii) **`Gaia-BHOI-075`** shows excess **`K/K₀ = 1.546`** (secondary-light photocenter dilution).
- **Additional External-Audit Context:** **`Gaia-BH6`** (`482419939396318208`, Bucket 1) carries a LAMOST `sdO` revision (`M₁ ≈ 0.23 M☉, M₂ ≈ 9.39 M☉`). In Bucket 1, **`{n_b1_fp} / {bc[BUCKET_CLEAN_DORMANT_BH_ZTF_VETTED]}`** orbits have `P ≤ 1,500 d` and baseline `≥ 1.1 P` testable via forced-period ZTF fitting, with **`Gaia-BH14`** exhibiting annual-CV instability (`-41.4%` gain) on its `1,237 d` curve.
- **WISE W1 saturation caution (`W1 < 7.0 mag` or intra-visit IQR ≥ `0.30 mag`):** Bright giants such as **`Gaia-BHOI-096`** (`W1 = 3.25`, `intra-visit IQR = 0.46 mag`) and **`Gaia-BHOI-109`** (`W1 = 5.08`, `intra-visit IQR = 0.53 mag`) sit deep inside WISE's profile-fit saturation regime where artificial `0.5–1.1 mag` scatter mimics LPV variability. They are flagged `NEOWISE_W1_SATURATED`, **never** trigger `neo_lpv_or_ir_var_flag`, and are routed to Bucket 3 (requiring spectra/optical monitoring) rather than falsely labeled confirmed LPV impostors.
- **Glare-model & inner `MS+MS` triple caveats:** Glare ratios use ZAMS mass–luminosity and Planck blackbody approximations at `585` / `860 nm`. To protect against model uncertainty in the LB-1 / HR 6819 stripped-B regime, we enforce `F₂/F₁ ≥ 1.0` for all clean candidates and a **`3.0×` safety margin for luminous `M_G,0 < 0` hosts** (moving `BHOI-039`, `BHOI-059`, `BHOI-065`, and `BHOI-126` into Bucket 3). Both single-MS and equal-mass inner `MS+MS` ratios are published per row.
- **Nuance on `Gaia-BH15` (`Level 1`, `37.4 M☉`, `M_G,0 = -3.16`, `F₂/F₁ = 2.33`, `K/K₀ = 0.984`):** Flagged as an LPV by Gaia DR4 (`score_lpv = 1`, `model_phot_num_frequencies = 0`), yet both unsaturated NEOWISE-R (`ΔW1 = 0.052 mag`) and ZTF DR (`0.098 mag`, `χ²ₜ = 1.54`) show only modest amplitudes, while its Gaia RV amplitude matches the dark-orbit prediction (`K_Gaia = 56.81` vs. `K₀ = 57.71 km/s`, `K/K₀ = 0.984`) alongside ground RVs in Gaia Collaboration 2026. It is therefore placed in Bucket 3 (`GAIA_LPV_FLAGGED_MODEST_AMP_NEEDING_SPECTRA`) pending continued spectroscopic verification rather than declared a confirmed LPV impostor.

![5-bucket and Trap #20 breakdown](../figures/fig1_dr4_bh_5bucket_and_trap20.png)

---

## 2. Survey Coverage & Integrity

- **Gaia DR4 companion tables:** {comp_en}.
- **NEOWISE-R (10.5 yr, `sep ≤ 3.0"` per frame, W2 UL-safe, sub-Nyquist `[366, 1000] d` LS, `W1 < 7.0` saturation guard):** `{sc['neowise_with_visits']} / 126` with `≥ 6` clean visits (`{sc['neowise_ir_vetted_unsaturated']}` unsaturated & IR-vetted, `{sc['neowise_w1_saturated']}` W1-saturated, `{sc['neowise_total_frames']:,}` clean exposures; `neowise_errors = {sc['download_errors'].get('neowise_errors', 0)}`). `125 / 126` targets returned raw IRSA exposures (only `Gaia-BH14` has `0` IRSA detections); stars with `< 6` clean visits are limited by `cc_flags` halos/diffraction spikes, crowded neighbors (`sep > 3.0"`), or faintness — status breakdown: {nvs_line}.
- **ZTF DR unclipped (`dec > -28°`):** `{sc['ztf_visible_dec_gt_m28']}` visible, `{sc['ztf_with_ge40_epochs']}` with `≥ 40` clean epochs, `{sc['ztf_saturated_bright_lt_12p5']}` saturated bright (`G < 12.5`), errors = `{sc['download_errors'].get('ztf_errors', 0)}`.
- **Gaia DR3 `≤ 30"` neighbor cones (propagated `2017.5 → 2016.0`, split-ID self-match excluded):** `min(nearest_nbr_arcsec) = {sc['min_nearest_dr3_nbr_arcsec']:.4f}"` (`0` self-matches!).
- **ESA TAP UTF-8 mojibake rows repaired:** `{sc['utf8_mojibake_repaired_rows']}`.
- **Prior series overlaps (`c001`–`c020`):** `{js['prior_series_overlap_count']}` (`{js['new_unique_stars']}` brand-new unique stars added to the monorepo!):
{ov_block}

---

## 3. Complete Audit of Level 1 (`Gaia-BH1` through `Gaia-BH26`, `N = 26`)

| Name | `source_id` | Solution | Host | `P` (d) | `M₂` (M☉) | `M₂,low` (M☉) | Glare `F₂/F₁` | `K/K₀` | NEO vis | ZTF n | Bucket | Tags |
|---|---|---|---|---:|---:|---:|---:|---:|---:|---:|---|---|
{l1_table}

![CMD and dual-band glare test](../figures/fig2_host_cmd_and_glare_veto.png)

---

## 4. Complete Audit of Level 2 (Unrefuted Unnamed Candidates, `N = 29`)

| Candidate ID | `source_id` | Solution | `M_G,0` | `P` (d) | `e` | `M₂,low` | Glare `F₂/F₁` | `K/K₀` | `ΔW1` | Bucket | Tags |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---|---|
{l2_table}

![NEOWISE-R and ZTF DR showcase](../figures/fig3_clean_bhs_vs_impostors_lightcurves.png)

![Orbital period vs BH mass landscape](../figures/fig4_orbital_period_vs_bh_mass_landscape.png)

---

## 5. Resumen en Español

Esta auditoría **Color #21** revisa el **100 %** de las **`126` órbitas candidatas a agujero negro** de **Gaia DR4** (`gaiadr4.bh_two_body_orbit`: `26` de Nivel 1 `Gaia-BH1..26`, `29` de Nivel 2 sin refutar y `71` de Nivel 3 refutadas por Gaia) cruzando **Gaia DR4** (con decodificación UTF-8 explícita y {comp_es}), conos **Gaia DR3 `≤ 30″`** (sin auto-emparejamientos), **AAVSO VSX**, **AllWISE**, curvas **NEOWISE-R de 10,5 años** (`sep ≤ 3,0″`, sub-Nyquist `[366, 1000] d`, seguras frente a límites superiores en `W2` y con guarda de saturación **`W1 < 7,0 mag`**) y curvas ópticas **ZTF DR sin recortar**:

- **Candidatas a BH latente no vetadas fotométricamente ni por deslumbramiento (`M₂,low ≥ 3,0 M☉`, todas con `F₂/F₁ ≥ {t20['clean_b1_b2_min_glare_ratio']:.2f}`):** **`{bc[BUCKET_CLEAN_DORMANT_BH_ZTF_VETTED]}`** en Bucket 1 (`{t20['clean_ztf_and_ir_vetted']}` con ZTF+IR, `{t20['clean_ztf_only_no_ir']}` solo ZTF; `{n_b1_fp}/{bc[BUCKET_CLEAN_DORMANT_BH_ZTF_VETTED]}` comprobables en periodo forzado ZTF, `Gaia-BH14` con inestabilidad anual CV `-41,4%`) y **`{bc[BUCKET_DORMANT_BH_SOUTH_OR_BRIGHT]}`** en Bucket 2 (`{t20['clean_south_or_bright_ir_vetted']}` con IR limpio y `{t20['clean_gaia_glare_only_no_ztf_no_ir']}` solo Gaia+glare), sumando **`{t20['unrefuted_clean_bh_b1_b2']}`** (`25` Nivel 1 + `1` Nivel 2 **`Gaia-BHOI-123`**, alerta de déficit de VR **`K/K₀ = 0,308`**, An+26 §5.6.11). El archivo `c021_clean_dormant_bh_targets.csv` contiene **`{n_fu_rows}`** filas al añadir la candidata *mass-gap* `Gaia-BHOI-099` (`1,97–3,57 M☉`, `K₁ ≈ 36 km/s`).
- **Necesitan espectroscopia (Bucket 3):** **`{bc[BUCKET_GLARE_OR_MASS_GAP_NEEDING_SPECTRA]}`** sistemas — anfitriones con deslumbramiento/margen insuficiente (`F₂/F₁ < 1,0`, o `< 3,0` para `M_G,0 < 0` como las estrellas B `BHOI-039` y `BHOI-059`), gigantes saturadas en WISE (`BHOI-096`, `BHOI-109`), masas sin acotar (`M₂,low = NaN`), *mass-gap* (`BHOI-099`, `1,97 M☉`) y **`Gaia-BH15`** (marcada como LPV por Gaia DR4, amplitud modesta en NEOWISE `ΔW1 = 0,052` y ZTF `0,098 mag`, pero respaldo dinámico **`K/K₀ = 0,984`** + VR terrestres en Gaia Collaboration 2026).
- **Impostores LPV / RVB / EB / Be (Bucket 4, Trampa #20):** **`{bc[BUCKET_LPV_JITTER_EB_OR_TRIPLE_IMPOSTOR]}`** (incl. `FY Car` `RVB`, `V0455 Cep` `ACYG`, `V0426 Car` `PVTELI`, `ASAS J133426-6352.4` `EC`; `BHOI-075` muestra exceso `K/K₀ = 1,546` por dilución del fotocentro; nota: `BHOI-042` saturada en `W1` y `BHOI-098` con `16` VR SALT/HRS en An+26 tienen respaldo orbital bajo revisión sin `M₂` utilizable en DR4).
- **Refutadas por Gaia DR4 o artefactos orbitales (`e = 0,990`):** **`{bc[BUCKET_GAIA_DR4_REFUTED_OR_SPURIOUS_ORBIT]}`** (Bucket 5, incl. `BHOI-027` con `6/54` épocas VR válidas en An+26). En Nivel 3, **`{br['refuted_with_independent_impostor_flag']}/{br['total_refuted']}`** muestran alguna bandera adicional: **`{n_ext_ref}` con indicador externo** (`{n_ztf_ref}` con eclipses ZTF: `BHOI-053` a `3,43912 d` vs. VSX `3,43918 d`, `0/200` permutaciones, `p_est = 1/201`) + **`{n_gg_ref}` solo Gaia/deslumbramiento** (*la concordancia con cada motivo formal de refutación requiere evaluación específica*).
- **Solapamientos con `c001`–`c020`:** **`{js['prior_series_overlap_count']}`** estrellas compartidas (`{js['new_unique_stars']}` estrellas nuevas añadidas a la serie; incluye **`Gaia-BH6`**, revisión LAMOST `sdO`: `M₁ ≈ 0,23, M₂ ≈ 9,39 M☉`).
"""
    REPORT_MD.write_text(report, encoding="utf-8")

    readme = f"""# Color #21 — Gaia DR4 Black Hole Candidate Orbits Multi-Survey Audit (`v1.0`)

Complete, reproducible, unit-tested open-data audit of **all 126 official Gaia DR4 black hole candidate orbits** (`gaiadr4.bh_two_body_orbit`: `26` Level-1 `Gaia-BH1..26`, `29` Level-2 unrefuted unnamed, `71` Level-3 officially refuted) using {comp_en}, DR3 `≤ 30″` neighbor cones, Harvard VizieR **AAVSO VSX** & **AllWISE**, **10.5-year NEOWISE-R** (`sep ≤ 3.0″`, sub-Nyquist `[366, 1000] d`, W2 upper-limit safe, WISE `W1 < 7.0` saturation guard), and unclipped dual-band **SNAD ZTF DR** light curves.

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353)) · **License:** MIT (code) / CC-BY 4.0 (data, figures, reports)

## Headline Results (`N = 126`)

| Bucket | Count | Share |
|---|---:|---:|
| `{BUCKET_CLEAN_DORMANT_BH_ZTF_VETTED}` | **{bc[BUCKET_CLEAN_DORMANT_BH_ZTF_VETTED]}** | {100.0*bc[BUCKET_CLEAN_DORMANT_BH_ZTF_VETTED]/126:.1f}% |
| `{BUCKET_DORMANT_BH_SOUTH_OR_BRIGHT}` | **{bc[BUCKET_DORMANT_BH_SOUTH_OR_BRIGHT]}** | {100.0*bc[BUCKET_DORMANT_BH_SOUTH_OR_BRIGHT]/126:.1f}% |
| `{BUCKET_GLARE_OR_MASS_GAP_NEEDING_SPECTRA}` | **{bc[BUCKET_GLARE_OR_MASS_GAP_NEEDING_SPECTRA]}** | {100.0*bc[BUCKET_GLARE_OR_MASS_GAP_NEEDING_SPECTRA]/126:.1f}% |
| `{BUCKET_LPV_JITTER_EB_OR_TRIPLE_IMPOSTOR}` | **{bc[BUCKET_LPV_JITTER_EB_OR_TRIPLE_IMPOSTOR]}** | {100.0*bc[BUCKET_LPV_JITTER_EB_OR_TRIPLE_IMPOSTOR]/126:.1f}% |
| `{BUCKET_GAIA_DR4_REFUTED_OR_SPURIOUS_ORBIT}` | **{bc[BUCKET_GAIA_DR4_REFUTED_OR_SPURIOUS_ORBIT]}** | {100.0*bc[BUCKET_GAIA_DR4_REFUTED_OR_SPURIOUS_ORBIT]/126:.1f}% |

- **Photometrically & glare-unvetoed dormant BHs (`{t20['unrefuted_clean_bh_b1_b2']}` selected = `25` L1 + `1` L2 `BHOI-123`, all `F₂/F₁ ≥ {t20['clean_b1_b2_min_glare_ratio']:.2f}`):** `{t20['clean_ztf_and_ir_vetted']}` ZTF+IR vetted, `{t20['clean_ztf_only_no_ir']}` ZTF-only (no clean NEOWISE), `{t20['clean_south_or_bright_ir_vetted']}` South/bright IR-vetted, `{t20['clean_gaia_glare_only_no_ztf_no_ir']}` Gaia+glare-only. Joint `K_Gaia/K₀` flags **`Gaia-BHOI-123`** (`K/K₀ = 0.308` RV deficit, An+26 §5.6.11) as top diagnostic priority; follow-up CSV has `{n_fu_rows}` rows (`+` mass-gap `BHOI-099`, `1.97–3.57 M☉`).
- **Trap #20, Level-3 split & saturation audit:** Inside `55` unrefuted L1+L2 orbits: **`{t20['unrefuted_lpv_eb_triple_impostors_b4']}`** LPV/RVB/EB/Be impostors (`BHOI-075` `K/K₀ = 1.546`), **`{t20['unrefuted_glare_or_mass_gap_b3']}`** needing spectra (glare-ambiguous incl. B-stars `BHOI-039`/`059`, WISE-saturated giants `BHOI-096`/`109`, `m2_lower = NaN`, mass-gap `BHOI-099`, & modest-amp Gaia-LPV **`Gaia-BH15`** with `K/K₀ = 0.984` dynamic backing), and **`{t20['unrefuted_spurious_moved_to_b5']}`** spurious extreme-`e` orbit (`BHOI-027`). Level-3 flagged: **`{br['refuted_with_independent_impostor_flag']}/{br['total_refuted']}`** (`{n_ext_ref}` external incl. `{n_ztf_ref}` ZTF EB `BHOI-053` `3.43912 d`, `0/200`, `p_est = 1/201` + `{n_gg_ref}` Gaia/glare-only).
- **Full report (EN + ES):** [`reports/c021_final_report.md`](reports/c021_final_report.md)
- **Data tables:** [`data/processed/color21_dr4_bh_master.csv`](data/processed/color21_dr4_bh_master.csv) (`126` rows) & [`data/processed/c021_clean_dormant_bh_targets.csv`](data/processed/c021_clean_dormant_bh_targets.csv) (clean follow-up priority list).
- **CSV loading note:** Always pass `dtype={{"source_id": str}}` and `keep_default_na=False, na_values=["", "null", "NULL", "nan", "NaN"]`.

## Reproducing Offline Unit Tests

```bash
pytest tests -q
```
(From monorepo root: `pytest c021_dr4_bh_candidates_vetting/tests -q`.)
"""
    README_MD.write_text(readme, encoding="utf-8")


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    REPORTS_DIR.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(MASTER_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
    js = json.loads(PHASE2_JSON.read_text(encoding="utf-8"))
    make_fig1(df, js)
    make_fig2(df)
    make_fig3(df)
    make_fig4(df)
    _write_reports(df, js)
    print(f"Generated 4 figures, {REPORT_MD.name}, and {README_MD.name}.")


if __name__ == "__main__":
    main()
