"""Phase 3 (Color #22): Generate 4 publication-grade figures, bilingual report & README.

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

from dr4_microlens_math import (
    ALL_BUCKETS,
    BUCKET_CLEAN_ASTROMETRIC_OR_LONG_TE_DARK_LENS,
    BUCKET_CLEAN_STANDARD_PHOTOMETRIC_MICROLENS,
    BUCKET_CROWDED_BLEND_OR_AMBIGUOUS_FOLLOWUP,
    BUCKET_DEGENERATE_PINNED_OR_SCANANGLE_ARTIFACT,
    BUCKET_REPEATING_ERUPTIVE_OR_VARIABLE_IMPOSTOR,
    GAIA_DR4_EPOCH_YEAR,
    SAFE_NA_VALUES,
    align_ztf_out_of_event,
    angular_sep_arcsec,
    propagate_ra_dec,
)

C22_ROOT = Path(__file__).resolve().parents[1]
RAW_DIR = C22_ROOT / "data" / "raw"
NEO_DIR = RAW_DIR / "neowise"
ZTF_DIR = RAW_DIR / "ztf"
PROC_DIR = C22_ROOT / "data" / "processed"
FIG_DIR = C22_ROOT / "figures"
REPORTS_DIR = C22_ROOT / "reports"

MASTER_CSV = PROC_DIR / "color22_dr4_microlensing_master.csv"
PHASE2_JSON = REPORTS_DIR / "c022_phase2_summary.json"
REPORT_MD = REPORTS_DIR / "c022_final_report.md"
README_MD = C22_ROOT / "README.md"

BUCKET_META: dict[str, tuple[str, str]] = {
    BUCKET_CLEAN_ASTROMETRIC_OR_LONG_TE_DARK_LENS: ("Dark-Lens / Valid θ_E / t_E≥100 d", "#1b7837"),
    BUCKET_CLEAN_STANDARD_PHOTOMETRIC_MICROLENS: ("Clean Standard Microlens", "#5aae61"),
    BUCKET_CROWDED_BLEND_OR_AMBIGUOUS_FOLLOWUP: ("Crowded Blend / Ambiguous Fit", "#e08214"),
    BUCKET_REPEATING_ERUPTIVE_OR_VARIABLE_IMPOSTOR: ("Repeating CV/YSO/AGN/LPV Impostor", "#d73027"),
    BUCKET_DEGENERATE_PINNED_OR_SCANANGLE_ARTIFACT: ("Degenerate / Pinned / Scan-Angle", "#636363"),
}


def _fmt(val: Any, nd: int = 2) -> str:
    try:
        x = float(val)
    except (TypeError, ValueError):
        s = "" if val is None else str(val).strip()
        return s if s and s.lower() != "nan" else "—"
    return f"{x:.{nd}f}" if math.isfinite(x) else "—"


def _clean_s(val: Any) -> str:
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
    if "cc_flags" in df.columns:
        ok &= np.array([str(v).strip()[:1] in ("", "0") for v in df["cc_flags"].tolist()], dtype=bool)
    df = df.loc[ok].copy()
    if len(df) == 0:
        return np.array([]), np.array([]), np.array([])
    ep = 2000.0 + (df["mjd"].to_numpy(dtype=np.float64) - 51544.5) / 365.25
    re_, de_ = propagate_ra_dec(
        np.full(len(df), ra), np.full(len(df), dec),
        np.full(len(df), pmra if math.isfinite(pmra) else 0.0),
        np.full(len(df), pmdec if math.isfinite(pmdec) else 0.0),
        from_epoch_yr=GAIA_DR4_EPOCH_YEAR, to_epoch_yr=ep,
    )
    df = df.loc[angular_sep_arcsec(re_, de_, df["ra"].to_numpy(), df["dec"].to_numpy()) <= 3.0].sort_values("mjd")
    if len(df) == 0:
        return np.array([]), np.array([]), np.array([])
    mjd = df["mjd"].to_numpy(dtype=np.float64)
    df["vid"] = np.cumsum(np.diff(mjd, prepend=mjd[0]) > 45.0)
    vt, vw, ve = [], [], []
    for _, g in df.groupby("vid"):
        if len(g) < 3:
            continue
        w = g["w1mpro"].to_numpy(dtype=np.float64)
        e = g["w1sigmpro"].to_numpy(dtype=np.float64)
        vt.append(float(np.median(g["mjd"].to_numpy(dtype=np.float64))))
        vw.append(float(np.median(w)))
        ve.append(max(float(np.median(e)) / math.sqrt(len(w)), 0.015))
    return np.asarray(vt), np.asarray(vw), np.asarray(ve)


def _load_ztf_aligned(sid: str, ra: float, dec: float, tmax_bjd: float, te_d: float) -> pd.DataFrame:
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
    return align_ztf_out_of_event(pd.DataFrame(rows), ra_deg=ra, dec_deg=dec, tmax_bjd_tdb=tmax_bjd, te_d=te_d)


def make_fig1(df: pd.DataFrame, js: dict[str, Any]) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.4, 5.6), gridspec_kw={"width_ratios": [1.15, 1.0]})
    fig.patch.set_facecolor("white")

    labels = [BUCKET_META[b][0] for b in ALL_BUCKETS][::-1]
    counts = [int(js["bucket_counts"][b]) for b in ALL_BUCKETS][::-1]
    colors = [BUCKET_META[b][1] for b in ALL_BUCKETS][::-1]
    y = np.arange(len(labels))
    bars = ax1.barh(y, counts, color=colors, edgecolor="#222222", linewidth=0.7, height=0.62)
    ax1.set_yticks(y)
    ax1.set_yticklabels(labels, fontsize=9.5, fontweight="bold")
    ax1.set_xlabel("Number of Gaia DR4 Microlensing Candidates (N = 1,360)", fontsize=10)
    ax1.set_title("A. Multi-Survey Vetting Audit (5 Buckets)", fontsize=11.5, fontweight="bold", pad=10)
    ax1.set_xlim(0, max(counts) * 1.28)
    ax1.grid(axis="x", linestyle="--", alpha=0.35)
    for bar, cnt in zip(bars, counts):
        ax1.text(cnt + 8, bar.get_y() + bar.get_height() / 2, f"{cnt} ({100.0*cnt/len(df):.1f}%)", va="center", fontsize=9.2, fontweight="bold")

    t22 = js["trap22_audit"]
    t_labels = [
        "All π_E > 0\n(raw L2)",
        "Pinned π_E\n(0 / 1-ULP)",
        "Naive θ_E\n≥ 3σ (L3)",
        "Vetted valid\nθ_E (L3)",
        "θ_E < 0\n(unphysical)",
        "Joint valid\nM_lens",
    ]
    t_vals = [
        t22["pi_e_positive_total"],
        t22["pinned_pi_e_zero_error"],
        t22["theta_e_naive_3sig"],
        t22["astrom_theta_e_valid"],
        t22["theta_e_negative"],
        t22["joint_valid_m_lens_count"],
    ]
    t_cols = ["#4575b4", "#d73027", "#e08214", "#1b7837", "#762a83", "#006837"]
    x = np.arange(len(t_labels))
    bars2 = ax2.bar(x, t_vals, color=t_cols, edgecolor="#222222", linewidth=0.7, width=0.62)
    ax2.set_xticks(x)
    ax2.set_xticklabels(t_labels, fontsize=8.4, fontweight="bold")
    ax2.set_ylabel("Candidate Count", fontsize=10)
    ax2.set_title("B. Trap #22: Pinned π_E & Fake Astrometric θ_E Wall", fontsize=11.5, fontweight="bold", pad=10)
    ax2.set_ylim(0, max(t_vals) * 1.18)
    ax2.grid(axis="y", linestyle="--", alpha=0.35)
    for bar, v in zip(bars2, t_vals):
        ax2.text(bar.get_x() + bar.get_width() / 2, v + 18, f"{v}", ha="center", va="bottom", fontsize=9.2, fontweight="bold")

    fig.suptitle("Color #22: All-Sky Multi-Survey Audit of gaiadr4.vari_microlensing (N = 1,360)", fontsize=13.5, fontweight="bold", y=0.98)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(FIG_DIR / "fig1_dr4_microlens_5bucket_and_trap22.png", dpi=260, bbox_inches="tight")
    plt.close(fig)


def make_fig2(df: pd.DataFrame) -> None:
    fig = plt.figure(figsize=(14.4, 5.8))
    fig.patch.set_facecolor("white")

    # Panel A: All-sky Galactic (l, b) Aitoff projection
    ax1 = fig.add_subplot(1, 2, 1, projection="aitoff")
    l_deg = pd.to_numeric(df["l"], errors="coerce").to_numpy(dtype=np.float64)
    b_deg = pd.to_numeric(df["b"], errors="coerce").to_numpy(dtype=np.float64)
    l_rad = -np.radians(((l_deg + 180.0) % 360.0) - 180.0)
    b_rad = np.radians(b_deg)
    for bkt in ALL_BUCKETS[::-1]:
        m = (df["final_bucket"].to_numpy() == bkt) & np.isfinite(l_rad) & np.isfinite(b_rad)
        if np.any(m):
            sz = 18 if bkt == BUCKET_CLEAN_ASTROMETRIC_OR_LONG_TE_DARK_LENS else (12 if bkt == BUCKET_REPEATING_ERUPTIVE_OR_VARIABLE_IMPOSTOR else 9)
            alpha = 0.88 if bkt in (BUCKET_CLEAN_ASTROMETRIC_OR_LONG_TE_DARK_LENS, BUCKET_REPEATING_ERUPTIVE_OR_VARIABLE_IMPOSTOR) else 0.45
            ax1.scatter(l_rad[m], b_rad[m], s=sz, c=BUCKET_META[bkt][1], alpha=alpha, label=BUCKET_META[bkt][0], linewidths=0)
    ax1.grid(True, linestyle="--", alpha=0.4)
    ax1.set_title("A. Galactic Sky Distribution (l, b; N = 1,360)", fontsize=11.5, fontweight="bold", pad=14)
    ax1.legend(loc="lower center", bbox_to_anchor=(0.5, -0.34), ncol=2, fontsize=7.6, frameon=True)

    # Panel B: Naive theta_E >= 3sigma vs paczynski3_chi2_dof (exposing Trap #22 wall!)
    ax2 = fig.add_subplot(1, 2, 2)
    th = pd.to_numeric(df["paczynski3_einstein_radius"], errors="coerce")
    c3 = pd.to_numeric(df["paczynski3_chi2_dof"], errors="coerce")
    naive = df["theta_e_naive_3sig"].astype(str).str.lower().isin(("true", "1"))
    valid = df["astrom_theta_e_valid"].astype(str).str.lower().isin(("true", "1"))
    ok_all = np.isfinite(th) & (th > 0) & np.isfinite(c3) & (c3 > 0)
    ax2.scatter(c3[ok_all & ~naive], th[ok_all & ~naive], s=14, c="#bdbdbd", alpha=0.45, label="Other positive θ_E (< 3σ)")
    ax2.scatter(c3[ok_all & naive & ~valid], th[ok_all & naive & ~valid], s=28, c="#d73027", alpha=0.72, marker="x", label="Naive θ_E ≥ 3σ VETOED (Trap #22)")
    ax2.scatter(c3[ok_all & valid], th[ok_all & valid], s=42, c="#1b7837", alpha=0.92, edgecolors="#222222", linewidths=0.5, label="Vetted valid θ_E (χ²/dof ≤ 3, clean)")
    ax2.axvline(3.0, color="#1b7837", linestyle="--", lw=1.2, label="Astrometric χ²/dof = 3.0 gate")
    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xlim(0.2, 500.0)
    ax2.set_ylim(0.1, 80.0)
    ax2.set_xlabel("Level-3 Astrometric Reduced $\\chi^2 / \\mathrm{dof}$ (paczynski3_chi2_dof)", fontsize=10)
    ax2.set_ylabel("Astrometric Einstein Radius $\\theta_{\\mathrm{E}}$ (mas)", fontsize=10)
    ax2.set_title("B. Trap #22: Vetted vs. Inflated Astrometric $\\theta_{\\mathrm{E}}$", fontsize=11.5, fontweight="bold", pad=10)
    ax2.grid(which="both", linestyle="--", alpha=0.25)
    ax2.legend(loc="upper left", fontsize=7.6, frameon=True, facecolor="white", edgecolor="#cccccc")

    fig.suptitle(r"Galactic Geometry & Astrometric Einstein-Radius ($\theta_{\mathrm{E}}$) Quality Audit", fontsize=13.5, fontweight="bold", y=0.98)
    fig.tight_layout(rect=[0, 0.06, 1, 0.94])
    fig.savefig(FIG_DIR / "fig2_astrometric_theta_e_and_sky_map.png", dpi=260, bbox_inches="tight")
    plt.close(fig)


def make_fig3(df: pd.DataFrame) -> None:
    # Top row: 3 clean ZTF-confirmed microlensing/dark-lens events (prefer caught peak!).
    c_pool = df[df["final_bucket"].isin((BUCKET_CLEAN_ASTROMETRIC_OR_LONG_TE_DARK_LENS, BUCKET_CLEAN_STANDARD_PHOTOMETRIC_MICROLENS))].copy()
    c_pool["_caught"] = c_pool["ztf_caught_event"].astype(str).str.lower().isin(("true", "1")).astype(int)
    c_pool["_dark"] = (c_pool["final_bucket"] == BUCKET_CLEAN_ASTROMETRIC_OR_LONG_TE_DARK_LENS).astype(int)
    c_pool["_nztf"] = pd.to_numeric(c_pool["n_ztf_clean"], errors="coerce").fillna(0)
    c_pool = c_pool[c_pool["_nztf"] >= 60].sort_values(["_caught", "_dark", "_nztf"], ascending=[False, False, False])
    top3 = c_pool.head(3)["source_id"].tolist()

    # Bottom row: 3 repeating eruptive / variable impostors caught by ZTF or NEOWISE!
    i_pool = df[df["final_bucket"] == BUCKET_REPEATING_ERUPTIVE_OR_VARIABLE_IMPOSTOR].copy()
    i_pool["_rep"] = i_pool["ztf_repeating_outburst_flag"].astype(str).str.lower().isin(("true", "1")).astype(int)
    i_pool["_nvar"] = i_pool["neo_impostor_var_flag"].astype(str).str.lower().isin(("true", "1")).astype(int)
    i_pool["_rng"] = pd.to_numeric(i_pool["ztf_out_range_98_02"], errors="coerce").fillna(0) + pd.to_numeric(i_pool["neo_out_w1_range"], errors="coerce").fillna(0)
    i_pool = i_pool.sort_values(["_rep", "_nvar", "_rng"], ascending=[False, False, False])
    bot3 = i_pool.head(3)["source_id"].tolist()

    panels = [(s, True) for s in top3] + [(s, False) for s in bot3]
    fig, axes = plt.subplots(2, 3, figsize=(15.2, 7.8))
    fig.patch.set_facecolor("white")

    for ax, (sid, is_clean) in zip(axes.flat, panels):
        row = df[df["source_id"] == sid].iloc[0]
        col = "#1b7837" if is_clean else "#d73027"
        ra, dec = float(row["ra"]), float(row["dec"])
        pmra = float(row["pmra"]) if pd.notna(row["pmra"]) else 0.0
        pmdec = float(row["pmdec"]) if pd.notna(row["pmdec"]) else 0.0
        tmax_bjd = float(row["tmax_bjd_tdb"]) if pd.notna(row["tmax_bjd_tdb"]) else float("nan")
        te_d = float(row["te_used_d"]) if pd.notna(row["te_used_d"]) else 30.0

        zdf = _load_ztf_aligned(sid, ra, dec, tmax_bjd, te_d)
        vt, vw, ve = _load_neo_visits(sid, ra, dec, pmra, pmdec)

        plotted = False
        if len(zdf) >= 15:
            yr_z = 2000.0 + ((zdf["bjd_tdb"].to_numpy() - 2400000.5) - 51544.5) / 365.25
            yz = zdf["y_rel"].to_numpy(dtype=np.float64)
            p01, p99 = float(np.percentile(yz, 1)), float(np.percentile(yz, 99))
            yz_d = np.clip(yz, p01 - 0.1, p99 + 0.1)
            ax.scatter(yr_z, yz_d, s=8, color="#2b83ba", alpha=0.52, label=f"ZTF DR (n={len(zdf)})")
            plotted = True
        if len(vt) >= 4:
            yr_n = 2000.0 + (vt - 51544.5) / 365.25
            off = 0.0
            if plotted:
                off = -max(0.6, float(np.ptp(vw)))
            ax.errorbar(yr_n, (vw - float(np.median(vw))) + off, yerr=ve, fmt="s-", color=col, markersize=3.8, lw=1.0, alpha=0.9, label=f"NEOWISE W1 (Δ={_fmt(row['neo_out_w1_range'],2)})")
            plotted = True
        if math.isfinite(tmax_bjd):
            yr_pk = 2000.0 + ((tmax_bjd - 2400000.5) - 51544.5) / 365.25
            if 2013.0 <= yr_pk <= 2027.0:
                ax.axvline(yr_pk, color="#444444", linestyle="--", lw=1.0, alpha=0.8, label=f"t_max ({yr_pk:.2f})")
        ax.invert_yaxis()
        short_id = f"DR4 {sid[-7:]}"
        nm = _clean_s(row["gsa_names"]) if _clean_s(row["gsa_names"]) != "—" else (_clean_s(row["vsx_name"]) if _clean_s(row["vsx_name"]) != "—" else short_id)
        tag = _clean_s(row["sub_class"]).replace("_CANDIDATE", "").replace("_IMPOSTOR", "")
        ax.set_title(f"{nm} | t_E={_fmt(te_d,1)} d, u₀={_fmt(row['u0_used'],2)}\n[{tag}]", fontsize=8.8, fontweight="bold", color=col)
        ax.set_xlabel("Year (BJD_TDB / MJD)", fontsize=8.5)
        ax.set_ylabel("Δ mag (rel. baseline)", fontsize=8.5)
        ax.grid(linestyle="--", alpha=0.3)
        if plotted:
            ax.legend(loc="best", fontsize=6.9, frameon=True, facecolor="white", edgecolor="#dddddd")

    fig.suptitle("Time-Domain Showcase: Clean Microlensing Peaks vs. Repeating / Variable Impostors", fontsize=13.0, fontweight="bold", y=0.98)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(FIG_DIR / "fig3_clean_microlens_vs_repeating_impostors.png", dpi=260, bbox_inches="tight")
    plt.close(fig)


def make_fig4(df: pd.DataFrame) -> None:
    fig, ax = plt.subplots(figsize=(10.5, 6.2))
    fig.patch.set_facecolor("white")

    for bkt in ALL_BUCKETS[::-1]:
        sub = df[df["final_bucket"] == bkt]
        te = pd.to_numeric(sub["te_used_d"], errors="coerce")
        u0 = pd.to_numeric(sub["u0_used"], errors="coerce").abs()
        ok = np.isfinite(te) & np.isfinite(u0) & (te > 0.1) & (u0 > 1e-4)
        if not ok.any():
            continue
        sz = 46 if bkt == BUCKET_CLEAN_ASTROMETRIC_OR_LONG_TE_DARK_LENS else 22
        marker = "o" if bkt != BUCKET_DEGENERATE_PINNED_OR_SCANANGLE_ARTIFACT else "x"
        alpha = 0.88 if bkt == BUCKET_CLEAN_ASTROMETRIC_OR_LONG_TE_DARK_LENS else 0.45
        ax.scatter(te[ok], u0[ok], s=sz, c=BUCKET_META[bkt][1], marker=marker, alpha=alpha,
                   edgecolors="#222222" if bkt == BUCKET_CLEAN_ASTROMETRIC_OR_LONG_TE_DARK_LENS else None,
                   linewidths=0.45, label=BUCKET_META[bkt][0])

    ax.axvline(100.0, color="#1b7837", linestyle="--", lw=1.2, label="Long-t_E dark-lens threshold (100 d)")
    ax.axhline(0.75, color="#1b7837", linestyle=":", lw=1.1, alpha=0.8)
    ax.axhline(1.00, color="#e08214", linestyle="--", lw=1.0, alpha=0.75, label="Shallow bump boundary (|u₀| = 1.0)")
    ax.set_xscale("log")
    ax.set_xlim(0.2, 2000.0)
    ax.set_ylim(0.0, 1.8)
    ax.set_xlabel("Einstein Crossing Timescale $t_{\\mathrm{E}}$ (days)", fontsize=10.5)
    ax.set_ylabel("Impact Parameter $|u_0|$ (Einstein radii)", fontsize=10.5)
    ax.set_title("Gaia DR4 Microlensing Timescale vs. Impact Parameter Landscape (N = 1,360)", fontsize=12.2, fontweight="bold", pad=12)
    ax.grid(which="both", linestyle="--", alpha=0.25)
    ax.legend(loc="upper left", fontsize=8.0, frameon=True, facecolor="white", edgecolor="#cccccc")
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig4_timescale_te_vs_magnification_and_mass.png", dpi=260, bbox_inches="tight")
    plt.close(fig)


def _write_reports(df: pd.DataFrame, js: dict[str, Any]) -> None:
    bc = js["bucket_counts"]
    t22 = js["trap22_audit"]
    bm = js["blind_benchmarks"]
    sc = js["survey_coverage"]
    dr3 = js["dr3_to_dr4_retention"]
    cov = js["vetting_coverage_counts"]

    top_rows = []
    for r in js.get("top_dark_lens_candidates", []):
        uid = r.get("gaia_dr4_ulens_id") or "—"
        mode = r.get("priority_entry_mode") or r["sub_class"]
        kname = r.get("kaczmarek26_name") or ""
        ext_parts = [x for x in (kname, r.get("gsa_names", ""), r.get("vsx_name", "")) if x]
        nm = " / ".join(dict.fromkeys(ext_parts)) if ext_parts else "—"
        top_rows.append(
            f"| `{uid}` | `{r['source_id']}` | `{mode}` | `{r['vetting_coverage']}` | "
            f"{_fmt(r['te_used_d'], 1)} | {_fmt(r['u0_used'], 3)} | {_fmt(r['theta_e_mas'], 2)} | "
            f"{_fmt(r.get('theta_e_snr'), 1)} | {_fmt(r['pi_e'], 3)} | {_fmt(r['m_lens_msun'], 2)} | {nm} |"
        )
    top_table = "\n".join(top_rows) if top_rows else "| — | — | — | — | — | — | — | — | — | — | — |"

    n_comp_ok = sc.get("n_companion_tables_ok", 0)
    n_comp_att = sc.get("n_companion_tables_attempted", 12)
    n_ir_clean = sc.get("neowise_ir_clean_uncrowded", 0)
    n_ir_crowded_vetted = max(0, int(sc.get("neowise_ir_vetted", 0)) - int(n_ir_clean))
    n_dr4_unmatched = dr3.get("dr4_without_dr3_ml_0p5arc", dr3.get("dr4_brand_new", 0))
    n_dr4_reassigned = dr3.get("dr4_reassigned_source_ids", 0)
    n_pi_ex0 = t22.get("pinned_pi_e_exact_zero_error", 0)
    n_pi_ulp = t22.get("pinned_pi_e_sub_1e6_error", 0)

    report = f"""# Color #22: All-Sky Multi-Survey Audit of All 1,360 Gaia DR4 Gravitational Microlensing Candidates (`v1.0`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))  
**Source catalog:** `gaiadr4.vari_microlensing` (`N = 1,360` unique 64-bit `source_id`s; `{sc['ztf_visible_dec_gt_m28']}` ZTF-visible at `dec > -28.0°`, `1,360` all-sky NEOWISE-R)  
**External archives:** NASA GSFC HEASARC TAP `aavsovsx` (`≤ 2.5″`, J2000, `"NA"`-safe) & IRSA TAP `allwise_p3as_psd` (`≤ 3.0″`, epoch `2010.5`) — replacing VizieR cones that returned silent HTTP-200 DB errors during the CDS/Harvard outage  
**License:** MIT (code & offline tests) · CC-BY 4.0 (catalogs, reports, & figures)

> **CSV Reading Note:** Always load `color22_dr4_microlensing_master.csv` with `dtype={{"source_id": str, "matched_dr3_ml_sid": str}}` and `keep_default_na=False, na_values=["", "null", "NULL", "nan", "NaN"]` to preserve 19-digit Gaia IDs (Trap #11) and legitimate AAVSO VSX `"NA"` Classical Nova tags (Trap #13).

---

## 1. Headline 5-Bucket Breakdown (`N = 1,360`)

| Final Bucket | Count | Share |
|---|---:|---:|
| `{BUCKET_CLEAN_ASTROMETRIC_OR_LONG_TE_DARK_LENS}` | **{bc[BUCKET_CLEAN_ASTROMETRIC_OR_LONG_TE_DARK_LENS]}** | {100.0*bc[BUCKET_CLEAN_ASTROMETRIC_OR_LONG_TE_DARK_LENS]/1360:.1f}% |
| `{BUCKET_CLEAN_STANDARD_PHOTOMETRIC_MICROLENS}` | **{bc[BUCKET_CLEAN_STANDARD_PHOTOMETRIC_MICROLENS]}** | {100.0*bc[BUCKET_CLEAN_STANDARD_PHOTOMETRIC_MICROLENS]/1360:.1f}% |
| `{BUCKET_CROWDED_BLEND_OR_AMBIGUOUS_FOLLOWUP}` | **{bc[BUCKET_CROWDED_BLEND_OR_AMBIGUOUS_FOLLOWUP]}** | {100.0*bc[BUCKET_CROWDED_BLEND_OR_AMBIGUOUS_FOLLOWUP]/1360:.1f}% |
| `{BUCKET_REPEATING_ERUPTIVE_OR_VARIABLE_IMPOSTOR}` | **{bc[BUCKET_REPEATING_ERUPTIVE_OR_VARIABLE_IMPOSTOR]}** | {100.0*bc[BUCKET_REPEATING_ERUPTIVE_OR_VARIABLE_IMPOSTOR]/1360:.1f}% |
| `{BUCKET_DEGENERATE_PINNED_OR_SCANANGLE_ARTIFACT}` | **{bc[BUCKET_DEGENERATE_PINNED_OR_SCANANGLE_ARTIFACT]}** | {100.0*bc[BUCKET_DEGENERATE_PINNED_OR_SCANANGLE_ARTIFACT]/1360:.1f}% |

**Honest Optical / IR Vetting Coverage Split:**
- `ZTF_AND_NEOWISE`: **`{cov.get('ZTF_AND_NEOWISE', 0)}`**
- `ZTF_ONLY`: **`{cov.get('ZTF_ONLY', 0)}`**
- `NEOWISE_ONLY`: **`{cov.get('NEOWISE_ONLY', 0)}`**
- `GAIA_ONLY_NO_CLEAN_OPT_IR`: **`{cov.get('GAIA_ONLY_NO_CLEAN_OPT_IR', 0)}`**

*Note on IR coverage:* `{sc['neowise_ir_vetted']}` stars have `≥ 6` unsaturated NEOWISE-R visits (`{n_ir_clean}` uncrowded with `ir_clean_coverage = True` and `{n_ir_crowded_vetted}` crowded within `≤ 6″`).

![5-bucket and Trap #22 breakdown](../figures/fig1_dr4_microlens_5bucket_and_trap22.png)

---

## 2. Trap #22: Hidden Pathologies Inside `gaiadr4.vari_microlensing`

| Trap #22 Pathology | Count | Impact / Recipe |
|---|---:|---|
| Mixed epoch offset (`paczynski2_t0_parallax − paczynski0_tmax`) | **`{t22['epoch_offset_median_d']:.2f} d`** | Convert `tmax` with `+2455197.5` and `t0_parallax` with `+2450000.0` |
| Orphan absent from `gaiadr4.gaia_source` (`in_gaia_source = False`) | **`{t22.get('missing_from_gaia_source_all_source_only', 0)} / 1,360`** | Rescue via `gaiadr4.all_source_astrometry` + `all_source_photometry` (`1821196872314044032`) |
| Pinned / 1-ULP parallax `π_E` (`π_E > 0`, `err = 0.0` or `< 10⁻⁶`) | **`{t22['pinned_pi_e_zero_error']} / {t22['pi_e_positive_total']}`** (`{n_pi_ex0}` exact `0.0` + `{n_pi_ulp}` `< 10⁻⁶` 1-ULP) | Never compute `M_lens` on zero/1-ULP boundary solutions! |
| Unphysical negative Einstein radius (`θ_E < 0`) | **`{t22['theta_e_negative']}`** | Reject from astrometric dark-lens samples |
| Naive `θ_E ≥ 3σ` vetoed by high `χ²/dof > 3`, bad `ϖ_s`, scan-angle, or `≤ 2.5″` blend (`SEVERE_2ARC_BLEND`) | **`{t22['theta_e_naive_3sig_vetoed']} / {t22['theta_e_naive_3sig']}`** | Only **`{t22['astrom_theta_e_valid']}`** pass clean astrometric vetting (`astrom_theta_e_diagnostic` populates every row) |
| Joint valid isolated lens mass `M_lens = θ_E / (8.14415 π_E)` | **`{t22['joint_valid_m_lens_count']}`** | Strictly requires BOTH valid Level-2 `π_E` AND valid Level-3 `θ_E` (6 in B1 + 2 in B3; see `c022_direct_gould_masses.csv`) |
| Pinned `u0`/`t_E` (`err = 0` or `< 10⁻⁶`), unphysical `t_E`, `χ² > 15` (incl. binary-lens caustics like `Gaia16aye` & boundary `ULENS-0804`), `|u0| > 1.5`, or Holl+23 scan-angle/IPD artifact (`red_χ² ≤ 25`) | **`{t22['degenerate_fit_veto_total']}`** | Routed to Bucket 5 (`DEGENERATE_FIT_PINNED_BOUNDARY_OR_SCANANGLE_ARTIFACT`) |
| Close DR3 neighbor (`≤ 2.5″`) missing `G` magnitude (`close_neighbor_missing_g`) | **`{sc.get('close_neighbor_missing_g', 0)}`** | Flagged explicitly (incl. `GaiaDR4-ULENS-0081` & `GaiaDR4-ULENS-0550` at `0.99″`) because halo-blend test lacks neighbor `G` |

- **DR3 → DR4 Retention Audit (`gaiadr3.vari_microlensing` = `{dr3.get('dr3_total', 363)}`):** `{dr3.get('dr4_exact_id_match', 0)}` exact `source_id` matches, `{dr3.get('dr3_sky_match_0p5arc', 0)}` sky matches (`≤ 0.5″`; `{n_dr4_reassigned}` reassigned `source_id`s stored in `matched_dr3_ml_sid`), **`{n_dr4_unmatched}`** DR4 entries without a counterpart within `0.5″` in `gaiadr3.vari_microlensing` (note: the Gaia DR4 paper counts `482` events uncataloged across all external microlensing surveys).

![Galactic sky map and astrometric theta_E audit](../figures/fig2_astrometric_theta_e_and_sky_map.png)

---

## 3. Non-Circular Blind Benchmarks & Survey Coverage

*Evaluated with `blind_class` (zero VSX or Cambridge GSA labels used!)*:
- **Independent VSX Microlenses (`OGLE/MOA/KMT`):** **`{bm['vsx_indep_microlens_blind_clean']} / {bm['vsx_indep_microlens_total']}`** blind clean (`{bm['vsx_indep_microlens_blind_clean_or_b3']}` clean or crowded-blend B3; `{bm['vsx_indep_microlens_blind_impostor']}` flagged as impostors).
- **Cambridge GSA ULENS Labels:** **`{bm['gsa_microlens_blind_clean']} / {bm['gsa_microlens_total']}`** blind clean (`{bm['gsa_microlens_blind_clean_or_b3']}` incl. B3; `{bm['gsa_microlens_blind_impostor']}` flagged as impostors).
- **Independent VSX Eruptive/LPV/AGN Contaminant Rejection:** **`{bm['vsx_indep_impostor_blind_caught']} / {bm['vsx_indep_impostor_total']}`** caught blindly (`{bm.get('vsx_indep_periodic_variable_sources', 0)}` smooth periodic variable sources tracked separately because a variable star can be microlensed).
- **Cambridge GSA Contaminant Rejection:** **`{bm['gsa_impostor_blind_caught']} / {bm['gsa_impostor_total']}`** caught blindly.
- **Survey Coverage & Integrity:** `{n_comp_ok}/{n_comp_att}` Gaia DR4 companion tables OK (incl. `nss_acceleration_astro` = `{sc.get('in_nss_acceleration_astro', 0)}` [`GaiaDR4-ULENS-0059` positive astrometric control], `vari_short_timescale` = `{sc.get('in_vari_short_timescale', 0)}`, `nss_two_body_orbit` = `1`); `min(nearest_nbr_arcsec) = {sc['min_nearest_dr3_nbr_arcsec']:.4f}"` (`0` self-matches); AllWISE matched = `{sc.get('allwise_matched_total', 0)}/1,360`; VSX provenance = `{sc.get('vsx_provenance_counts', {})}`; ZTF clean vettable = `{sc['ztf_clean_vettable']}` (`{sc['ztf_caught_event']}` peaks confirmed, `{sc['ztf_repeating_outburst_flag']}` repeating-night triggers, `{sc.get('ztf_multi_episode_35d', 0)}` multi-episode `≥ 2` with `35 d` clustering, `{sc['ztf_variable_baseline_flag']}` variable baselines, `{sc['ztf_periodic_baseline_flag']}` periodic baselines); NEOWISE IR-vetted = `{sc['neowise_ir_vetted']}` (`{n_ir_clean}` uncrowded, `{n_ir_crowded_vetted}` crowded `≤ 6″`, `{sc['neowise_w1_saturated']}` W1-saturated guarded, `{sc['neowise_impostor_var_flag']}` IR impostors); GSA matched = `{sc['gsa_matched_total']}` (`{sc['gsa_multi_episode']}` multi-episode); download errors = `{sc['download_errors']}`.
- **Astrophysical Rule Refinement (Uncertain `:` Tags & Variable Sources):** Single-alert Gaia VSX tags carrying `:` (e.g., `GaiaDR4-ULENS-0263` = `Gaia19dae`, `UV:`) are tagged `VSX_UNCERTAIN_GAIA_ALERT_TAG` and NOT demoted to Bucket 4 unless corroborated by ZTF/NEOWISE/GSA; smooth periodic background variables (e.g., `GaiaDR4-ULENS-0323` = `OGLE-BLG-ELL-010538`, `ELL` `P = 73.034 d`) are tagged `VSX_PERIODIC_VARIABLE_SOURCE` and routed to Bucket 3 follow-up rather than Bucket 4 impostors.
- **ZTF Near-Simultaneous Color Pairing (`≤ 12 h`):** `ztf_in_event_paired_color_diff_12h` pairs each in-event `zg` observation with its nearest `zr` point within `12 h` (e.g., `GaiaDR4-ULENS-0815` / `Gaia18cov` drops from `0.382 mag` unpaired to **`0.042 mag`** across `6` pairs).
- **Prior series overlaps (`c001`–`c021`, incl. `c012` & `c015` and `≤ 2.0″` DR3 neighbors):** **`{js['prior_series_overlap_count']}`** (`{js['new_unique_stars']}` unmatched IDs across searched tracked CSVs).

---

## 4. Top 15 Priority Dark-Lens / Valid-`θ_E` Candidates (`Bucket 1`)

*Ordered by `DIRECT_MASS_AND_THETA_E` → `VALID_THETA_E_NO_DIRECT_MASS` (by `θ_E/σ`) → `LONG_TE_ONLY_REVIEW`. This spotlights **`GaiaDR4-ULENS-0826` (Izanamisia, `13.1σ`)**, **`GaiaDR4-ULENS-0059`** (`nss_acceleration_astro` positive control), and **`GaiaDR4-ULENS-0521` (Anubysia, `11.3σ`)** directly inside the Top 15.*

| `gaia_dr4_ulens_id` | `source_id` | Entry Mode | Coverage | `t_E` (d) | `u₀` | `θ_E` (mas) | `θ_E/σ` | `π_E` | `M_lens` (M☉) | Literature / External ID |
|---|---|---|---|---:|---:|---:|---:|---:|---:|---|
{top_table}

### 4b. Companion Tables & Review Cautions
- **[`data/processed/c022_direct_gould_masses.csv`](../data/processed/c022_direct_gould_masses.csv) (`8` rows):** All isolated Gould (2000) direct-mass solutions across Buckets 1 & 3 (including `GaiaDR4-ULENS-0091` = `ASASSN-16oe` and `GaiaDR4-ULENS-0051`). Propagates diagonal `(π_E,N, π_E,E)` errors only; note `GaiaDR4-ULENS-0110` (`Gaia18dep`) is flagged `SINGLE_TRANSIT_SENSITIVE_FIT_CAUTION`.
- **[`data/processed/c022_literature_companion_candidates.csv`](../data/processed/c022_literature_companion_candidates.csv) (`28` rows):** Cross-reference of all **28 Gaia DR4 Table B.1** remnant candidates (`{sc.get('gaia_dr4_table_b1_in_bucket1', 0)}/28` in Bucket 1) and all **8 Kaczmarek+26** (`arXiv:2612.06217`) Gold/Silver/Bronze candidates (`{sc.get('kaczmarek26_in_bucket1', 0)}/8` in Bucket 1: *Izanamisia* `0826`, *Anubysia* `0521`, *Arawnisia* `0263`), explaining the 5 outside Bucket 1 (*Acherysia* `0648` B2, *Velysia* `0323` B3, *Nyxia* `0356` B3, *Asphodelysia* `0555` B3, *Erebysia* `0559` B3) and boundary `0804` (`χ² > 15`).
- **Long-`t_E`-only review cautions (`long_only_review = True`):** `GaiaDR4-ULENS-1246` (`θ_E < 0`, `χ²_3 = 34.5`), `GaiaDR4-ULENS-1280` (unstable L2 evolution), and `GaiaDR4-ULENS-0765` (`t_E = 1122 d`, linear-acceleration alternative) are explicitly tagged in `priority_caution_flags`.

![Clean microlensing peaks vs repeating impostors](../figures/fig3_clean_microlens_vs_repeating_impostors.png)

![Timescale vs impact parameter landscape](../figures/fig4_timescale_te_vs_magnification_and_mass.png)

---

## 5. Resumen en Español

Esta auditoría **Color #22** revisa el **100 %** de los **`1.360` candidatos a microlente gravitatoria** de **Gaia DR4** (`gaiadr4.vari_microlensing`: `{sc['ztf_visible_dec_gt_m28']}` visibles en ZTF DR a `dec > -28°` y `1.360` en NEOWISE-R), usando **HEASARC TAP `aavsovsx`** (`≤ 2,5″`, seguro frente a `"NA"`) e **IRSA TAP `allwise_p3as_psd`** (`≤ 3,0″`, época `2010.5`) para evitar los errores silenciosos HTTP-200 de VizieR:

- **5 buckets (`N = 1.360`):** **`{bc[BUCKET_CLEAN_ASTROMETRIC_OR_LONG_TE_DARK_LENS]}`** candidatas a lente oscura / `θ_E` válida / `t_E ≥ 100 d` (Bucket 1), **`{bc[BUCKET_CLEAN_STANDARD_PHOTOMETRIC_MICROLENS]}`** microlentes fotométricas limpias (Bucket 2), **`{bc[BUCKET_CROWDED_BLEND_OR_AMBIGUOUS_FOLLOWUP]}`** mezclas densas o ajustes ambiguos (Bucket 3), **`{bc[BUCKET_REPEATING_ERUPTIVE_OR_VARIABLE_IMPOSTOR]}`** impostores repetitivos CV/YSO/AGN/LPV (Bucket 4) y **`{bc[BUCKET_DEGENERATE_PINNED_OR_SCANANGLE_ARTIFACT]}`** ajustes degenerados / clavados en frontera / artefactos de barrido (Bucket 5).
- **Trampa #22 cuantificada:** desplazamiento mixto de época de **`{t22['epoch_offset_median_d']:.2f} d`**; **`{t22.get('missing_from_gaia_source_all_source_only', 0)}/1.360`** fuente huérfana ausente en `gaiadr4.gaia_source` (`1821196872314044032`, rescatada desde `all_source_*`); **`{t22['pinned_pi_e_zero_error']}/{t22['pi_e_positive_total']}`** paralajes `π_E` clavadas (`{n_pi_ex0}` exactas `0,0` + `{n_pi_ulp}` `< 10⁻⁶` `1-ULP`); **`{t22['theta_e_negative']}`** radios `θ_E < 0`; **`{t22['theta_e_naive_3sig_vetoed']}/{t22['theta_e_naive_3sig']}`** falsos `θ_E ≥ 3σ` vetados (`SEVERE_2ARC_BLEND` usa corte `≤ 2,5″`), quedando **`{t22['astrom_theta_e_valid']}`** `θ_E` limpias y **`{t22['joint_valid_m_lens_count']}`** masas físicas conjuntas `M_lens` (incluyendo `Gaia19bld`). Destacan en el Top 15 **`GaiaDR4-ULENS-0826` (*Izanamisia*, `13,1σ`)**, **`GaiaDR4-ULENS-0059`** (control positivo `nss_acceleration_astro`) y **`GaiaDR4-ULENS-0521` (*Anubysia*, `11,3σ`)**.
- **Regla astrofísica refinada:** las etiquetas inciertas con `:` en una única alerta de Gaia (p. ej. *Arawnisia* `0263` = `Gaia19dae`, `UV:`) no se degradan a impostores, y las variables periódicas suaves de fondo (p. ej. *Velysia* `0323` = `OGLE-BLG-ELL-010538`, `ELL`) se conservan en Bucket 3 como fuentes variables potencialmente amplificadas por microlente.
- **Retención DR3 → DR4:** `{dr3.get('dr4_exact_id_match', 0)}` coincidencias exactas de ID, `{dr3.get('dr3_sky_match_0p5arc', 0)}` por posición `≤ 0,5″` (`{n_dr4_reassigned}` IDs reasignados) y **`{n_dr4_unmatched}`** entradas DR4 sin contrapartida a `0,5″` en `gaiadr3.vari_microlensing` (el artículo de Gaia DR4 cuenta `482` nuevas respecto a todos los sondeos).
- **Solapamientos con `c001`–`c021` (incl. `c012` y `c015` y vecinos DR3 `≤ 2,0″`):** **`{js['prior_series_overlap_count']}`** (`{js['new_unique_stars']}` IDs sin coincidencia en los ficheros revisados).
"""
    REPORT_MD.write_text(report, encoding="utf-8")

    readme = f"""# Color #22 — Gaia DR4 Gravitational Microlensing Multi-Survey Audit (`v1.0`)

Complete, reproducible, unit-tested open-data audit of **all 1,360 official Gaia DR4 gravitational microlensing candidates** (`gaiadr4.vari_microlensing`: `{sc['ztf_visible_dec_gt_m28']}` ZTF-visible at `dec > -28°`, `1,360` all-sky NEOWISE-R) using `{n_comp_ok}/{n_comp_att}` Gaia DR4 companion tables (incl. `nss_acceleration_astro` & `vari_short_timescale`), `gaiadr3.vari_microlensing` retention audit, Cambridge Gaia Photometric Science Alerts, DR3 `≤ 30″` neighbor cones, **NASA GSFC HEASARC TAP AAVSO VSX** (`aavsovsx`, `≤ 2.5″`, `"NA"` safe), **IRSA TAP AllWISE** (`allwise_p3as_psd`, `≤ 3.0″` at `2010.5`), **10.5-year NEOWISE-R** (`sep ≤ 3.0″`, W1 `< 7.0` saturation & `≤ 6″` crowding guards), and unclipped dual-band **SNAD ZTF DR** light curves (`HMJD_UTC → BJD_TDB`, Trap #21).

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353)) · **License:** MIT (code) / CC-BY 4.0 (data, figures, reports)

## Headline Results (`N = 1,360`)

| Bucket | Count | Share |
|---|---:|---:|
| `{BUCKET_CLEAN_ASTROMETRIC_OR_LONG_TE_DARK_LENS}` | **{bc[BUCKET_CLEAN_ASTROMETRIC_OR_LONG_TE_DARK_LENS]}** | {100.0*bc[BUCKET_CLEAN_ASTROMETRIC_OR_LONG_TE_DARK_LENS]/1360:.1f}% |
| `{BUCKET_CLEAN_STANDARD_PHOTOMETRIC_MICROLENS}` | **{bc[BUCKET_CLEAN_STANDARD_PHOTOMETRIC_MICROLENS]}** | {100.0*bc[BUCKET_CLEAN_STANDARD_PHOTOMETRIC_MICROLENS]/1360:.1f}% |
| `{BUCKET_CROWDED_BLEND_OR_AMBIGUOUS_FOLLOWUP}` | **{bc[BUCKET_CROWDED_BLEND_OR_AMBIGUOUS_FOLLOWUP]}** | {100.0*bc[BUCKET_CROWDED_BLEND_OR_AMBIGUOUS_FOLLOWUP]/1360:.1f}% |
| `{BUCKET_REPEATING_ERUPTIVE_OR_VARIABLE_IMPOSTOR}` | **{bc[BUCKET_REPEATING_ERUPTIVE_OR_VARIABLE_IMPOSTOR]}** | {100.0*bc[BUCKET_REPEATING_ERUPTIVE_OR_VARIABLE_IMPOSTOR]/1360:.1f}% |
| `{BUCKET_DEGENERATE_PINNED_OR_SCANANGLE_ARTIFACT}` | **{bc[BUCKET_DEGENERATE_PINNED_OR_SCANANGLE_ARTIFACT]}** | {100.0*bc[BUCKET_DEGENERATE_PINNED_OR_SCANANGLE_ARTIFACT]/1360:.1f}% |

- **Trap #22:** **`{t22['epoch_offset_median_d']:.2f} d`** mixed epoch zero-point offset, **`{t22.get('missing_from_gaia_source_all_source_only', 0)}/1,360`** `in_gaia_source = False` orphan (`1821196872314044032`), **`{t22['pinned_pi_e_zero_error']}/{t22['pi_e_positive_total']}`** zero/1-ULP error `π_E` (`{n_pi_ex0}` exact `0.0` + `{n_pi_ulp}` `< 10⁻⁶`), **`{t22['theta_e_negative']}`** negative `θ_E`, **`{t22['theta_e_naive_3sig_vetoed']}/{t22['theta_e_naive_3sig']}`** naive `θ_E ≥ 3σ` vetoed (`{t22['astrom_theta_e_valid']}` valid `θ_E`, **`{t22['joint_valid_m_lens_count']}`** joint valid `M_lens`, incl. `Gaia19bld`).
- **Top Literature Highlights:** **`GaiaDR4-ULENS-0826`** (*Izanamisia*, Kaczmarek+26 Gold, `θ_E` at `13.1σ`), **`GaiaDR4-ULENS-0059`** (`nss_acceleration_astro` positive control), **`GaiaDR4-ULENS-0521`** (*Anubysia*, Silver `11.3σ`), **`GaiaDR4-ULENS-0263`** (*Arawnisia*, preserved in Bucket 1), and **`GaiaDR4-ULENS-0323`** (*Velysia* / `OGLE-BLG-ELL-010538`, preserved in Bucket 3).
- **Full report (EN + ES):** [`reports/c022_final_report.md`](reports/c022_final_report.md)
- **Data tables:**
  - [`data/processed/color22_dr4_microlensing_master.csv`](data/processed/color22_dr4_microlensing_master.csv) (`1,360` rows, incl. `gaia_dr4_ulens_id`)
  - [`data/processed/c022_dark_lens_and_astrometric_candidates.csv`](data/processed/c022_dark_lens_and_astrometric_candidates.csv) (Bucket 1 priority list ordered by direct mass → valid `θ_E` → long-`t_E`-only review)
  - [`data/processed/c022_direct_gould_masses.csv`](data/processed/c022_direct_gould_masses.csv) (`8` direct Gould masses across Buckets 1 & 3)
  - [`data/processed/c022_literature_companion_candidates.csv`](data/processed/c022_literature_companion_candidates.csv) (`28` Gaia DR4 Table B.1 / `8` Kaczmarek+26 cross-reference)
- **CSV loading note:** Always pass `dtype={{"source_id": str, "matched_dr3_ml_sid": str}}` and `keep_default_na=False, na_values=["", "null", "NULL", "nan", "NaN"]`.

## Scope of the Priority List & Companion Tables

- Bucket 1 is a follow-up list; a long event alone (`long_only_review = True`) does not establish a heavy or dark lens.
- Use `ir_clean_coverage` for uncrowded infrared coverage (`{n_ir_clean}` of `{sc['neowise_ir_vetted']}` IR-vetted stars).
- The legacy `in_dr3_vari_microlensing` flag is an exact ID match (`240`); use `dr3_ml_sky_0p5arc` (`246`) and `matched_dr3_ml_sid` for positional DR3→DR4 continuity.
- `ztf_repeating_outburst_flag` can be triggered by two bright nights within a single episode; consult `ztf_n_outburst_episodes_35d` for distinct `35 d`-separated episodes.
- Bucket 4 flags likely eruptive/extragalactic/LPV contaminants for review; uncertain single-alert `:` VSX tags and smooth periodic background variables are NOT automatically demoted to Bucket 4.
- Bucket 5 flags model limitations (incl. binary-lens caustics and boundary `χ² > 15` fits); `SEVERE_2ARC_BLEND` uses a `≤ 2.5″` DR3 neighbor cut.

## Reproducing Offline Unit Tests

```bash
pytest tests -q
```
(From monorepo root: `pytest c022_dr4_microlensing_vetting/tests -q`.)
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
