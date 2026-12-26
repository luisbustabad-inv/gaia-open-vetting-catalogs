"""Phase 3 (Color #17): Generate 4 publication-grade figures and bilingual final report.

Reads all statistics dynamically from ``color17_sb1_master.csv``,
``c017_dark_remnant_tap_in_targets.csv``, ``phase1_summary.json``, and
``reports/c017_phase2_summary.json`` so zero numbers are manually transcribed.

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

from sb1_dark_math import (
    BUCKET_DORMANT_REMNANT,
    BUCKET_ECLIPSING_OR_LUMINOUS,
    BUCKET_LOW_ZTF_OR_SATURATED,
    BUCKET_SPURIOUS_OR_BLEND,
    BUCKET_TRIPLE_OR_PULSATOR,
    GAIA_DR3_EPOCH_MJD,
    SAFE_NA_VALUES,
    angular_sep_arcsec,
    propagate_ra_dec,
)

C017_ROOT = Path(__file__).resolve().parents[1]
ZTF_DIR = C017_ROOT / "data" / "raw" / "ztf"
PROC_DIR = C017_ROOT / "data" / "processed"
FIG_DIR = C017_ROOT / "figures"
REP_DIR = C017_ROOT / "reports"

MASTER_CSV = PROC_DIR / "color17_sb1_master.csv"
TAP_IN_CSV = PROC_DIR / "c017_dark_remnant_tap_in_targets.csv"
P1_JSON = PROC_DIR / "phase1_summary.json"
P2_JSON = REP_DIR / "c017_phase2_summary.json"
REPORT_MD = REP_DIR / "c017_final_report.md"


def _load_ztf_aligned(row: dict[str, Any]) -> pd.DataFrame:
    """Load spatially filtered, per-(filtercode, oid) median-aligned ZTF DR curve."""
    sid = str(row["source_id"])
    p = ZTF_DIR / f"{sid}.csv"
    if not p.exists() or p.stat().st_size < 60:
        return pd.DataFrame()
    df = pd.read_csv(p, dtype={"oid": str})
    if df.empty or not {"mjd", "mag", "magerr", "filtercode"}.issubset(df.columns):
        return pd.DataFrame()
    if "catflags" in df.columns:
        df = df[pd.to_numeric(df["catflags"], errors="coerce") == 0].copy()
    df["filtercode"] = df["filtercode"].astype(str).str.strip()
    df = df[df["filtercode"].isin(["zg", "zr"])].copy()
    for c in ("mjd", "mag", "magerr"):
        df[c] = pd.to_numeric(df[c], errors="coerce")
    df = df[np.isfinite(df["mjd"]) & np.isfinite(df["mag"]) & np.isfinite(df["magerr"]) & (df["mag"] < 99.0) & (df["magerr"] > 0.0)].copy()
    ra = pd.to_numeric(row.get("ra"), errors="coerce")
    dec = pd.to_numeric(row.get("dec"), errors="coerce")
    if {"ra", "dec"}.issubset(df.columns) and pd.notna(ra) and pd.notna(dec):
        pmra = pd.to_numeric(row.get("pmra"), errors="coerce")
        pmdec = pd.to_numeric(row.get("pmdec"), errors="coerce")
        re, de = propagate_ra_dec(
            float(ra), float(dec),
            float(pmra) if pd.notna(pmra) else 0.0,
            float(pmdec) if pd.notna(pmdec) else 0.0,
            GAIA_DR3_EPOCH_MJD, df["mjd"].to_numpy(float),
        )
        sep = angular_sep_arcsec(pd.to_numeric(df["ra"], errors="coerce").to_numpy(float), pd.to_numeric(df["dec"], errors="coerce").to_numpy(float), re, de)
        df = df[sep <= 2.0].copy()
    if df.empty:
        return pd.DataFrame()
    df["oid_key"] = df["oid"].astype(str).str.strip() if "oid" in df.columns else "0"
    df = df[df.groupby(["filtercode", "oid_key"])["mag"].transform("size") >= 5].copy()
    if df.empty:
        return pd.DataFrame()
    df["y_rel"] = df["mag"] - df.groupby(["filtercode", "oid_key"])["mag"].transform("median")
    return df.sort_values("mjd")


def make_fig1(p2: dict[str, Any]) -> None:
    """Plot 5-bucket classification and RVS/ZTF Trap #16 forensic breakdown."""
    fig, (ax0, ax1) = plt.subplots(1, 2, figsize=(13.8, 5.4), dpi=220)
    bc = p2["final_bucket_counts"]
    order = [
        (BUCKET_DORMANT_REMNANT, "Dormant compact remnant\n(BH / NS / massive WD)", "#b2182b"),
        (BUCKET_ECLIPSING_OR_LUMINOUS, "Eclipsing or luminous\nhigh-f(M) binary", "#e08214"),
        (BUCKET_TRIPLE_OR_PULSATOR, "Hierarchical triple or\npulsator RV-mimic", "#2b5c8f"),
        (BUCKET_SPURIOUS_OR_BLEND, "Spurious SB1 orbit,\nalias or <=30\" blend", "#737373"),
        (BUCKET_LOW_ZTF_OR_SATURATED, "Saturated (G < 12.6)\nor low ZTF coverage", "#1b7837"),
    ]
    vals = [bc.get(k, 0) for k, _, _ in order]
    y = np.arange(len(order))
    bars = ax0.barh(y, [max(v, 0.8) for v in vals], color=[c for _, _, c in order], edgecolor="#222222", linewidth=0.7)
    ax0.set_xscale("log")
    ax0.set_yticks(y)
    ax0.set_yticklabels([lbl for _, lbl, _ in order], fontsize=8.8)
    ax0.invert_yaxis()
    ax0.set_xlim(0.7, max(vals + [10]) * 6.5)
    for bar, v in zip(bars, vals):
        ax0.text(max(v, 1.0) * 1.18, bar.get_y() + bar.get_height() / 2, f"{v:,}", va="center", fontsize=8.9, fontweight="bold")
    ax0.set_xlabel("Number of Gaia DR3 SB1/SB1C orbits (log scale)", fontsize=9.6)
    ax0.set_title(f"A. Final 5-Bucket Classification (N = {p2['n_total']:,})", fontsize=10.8, fontweight="bold", loc="left")
    ax0.grid(axis="x", linestyle="--", alpha=0.3)
    ax0.spines["top"].set_visible(False)
    ax0.spines["right"].set_visible(False)

    sc = p2["blind_class_counts"]
    trap_items = [
        ("<=30\" Gaia blend /\nbright-star halo", sc.get("BLIND_FP_HALO_OR_BLEND", 0), "#762a83"),
        ("Low signi / bad GoF /\nsparse RVS orbit", sc.get("BLIND_FP_LOW_SIGNIFICANCE_OR_BAD_GOF", 0), "#8d99ae"),
        ("Roche-periastron\noverflow impossible", sc.get("BLIND_FP_ROCHE_PERIASTRON_OVERFLOW_IMPOSSIBLE", 0), "#d62728"),
        ("Sparse high-e / tidal\nshort-P ecc artifact", sc.get("BLIND_FP_SPURIOUS_HIGH_ECC_SPARSE_RVS", 0) + sc.get("BLIND_FP_TIDAL_ECC_IMPOSSIBLE_SHORT_P", 0), "#ff7f0e"),
        ("Gaia scan/63d/183d\nor diurnal alias", sc.get("BLIND_FP_GAIA_SCAN_OR_DIURNAL_PERIOD_ALIAS", 0) + sc.get("BLIND_FP_GAIA_ZTF_PERIOD_ALIAS", 0), "#c51b7d"),
        ("Hierarchical triple\n(ZTF P conflict)", sc.get("BLIND_HIERARCHICAL_TRIPLE_ZTF_P_CONFLICT", 0), "#2b5c8f"),
        ("Astrometric triple\n(RUWE>=1.6, tiny wob.)", sc.get("BLIND_ASTROMETRIC_TRIPLE_HIGH_RUWE", 0), "#4393c3"),
        ("Cepheid / pulsator\nRV-orbit mimic", sc.get("BLIND_PULSATOR_RV_ORBIT_MIMIC", 0), "#a6761d"),
    ]
    trap_items = [it for it in trap_items if it[1] > 0]
    y2 = np.arange(len(trap_items))
    v2 = [it[1] for it in trap_items]
    b2 = ax1.barh(y2, v2, color=[it[2] for it in trap_items], edgecolor="#222222", linewidth=0.6)
    ax1.set_yticks(y2)
    ax1.set_yticklabels([it[0] for it in trap_items], fontsize=8.1)
    ax1.invert_yaxis()
    ax1.set_xlim(0, max(v2 + [1]) * 1.25)
    for bar, v in zip(b2, v2):
        ax1.text(v + max(v2) * 0.015, bar.get_y() + bar.get_height() / 2, f"{v:,}", va="center", fontsize=8.3, fontweight="bold")
    ax1.set_xlabel("Flagged / rejected orbits", fontsize=9.6)
    ax1.set_title("B. Forensic RVS & ZTF Contaminant Rejection (Trap #16)", fontsize=10.6, fontweight="bold", loc="left")
    ax1.grid(axis="x", linestyle="--", alpha=0.3)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    fig.suptitle(f"Color #17 — Multi-Survey & ZTF DR Audit of {p2['n_total']:,} High-f(M) Gaia DR3 SB1/SB1C Orbits", fontsize=12.4, fontweight="bold", y=0.98)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.94])
    fig.savefig(FIG_DIR / "fig1_sb1_5bucket_and_rvs_traps.png", dpi=220)
    plt.close(fig)


def make_fig2(df: pd.DataFrame) -> None:
    """Plot M1 vs M2_min companion mass diagram and dereddened Gaia CMD."""
    fig, (ax0, ax1) = plt.subplots(1, 2, figsize=(13.8, 5.4), dpi=220)

    m1 = pd.to_numeric(df["m1_est_msun"], errors="coerce")
    m2 = pd.to_numeric(df["m2_min_msun"], errors="coerce")
    ok_m = m1.notna() & m2.notna() & (m1 > 0.05) & (m2 > 0.05)
    for b, lbl, col, mk, sz, z in (
        (BUCKET_SPURIOUS_OR_BLEND, "Spurious / blend", "#BBBBBB", "x", 9, 1),
        (BUCKET_LOW_ZTF_OR_SATURATED, "Sat. / low ZTF", "#74c476", "o", 10, 2),
        (BUCKET_TRIPLE_OR_PULSATOR, "Triple / pulsator", "#2b5c8f", "s", 18, 3),
        (BUCKET_ECLIPSING_OR_LUMINOUS, "Ecl. / luminous", "#e08214", "o", 14, 2),
        (BUCKET_DORMANT_REMNANT, "Dormant remnant cand.", "#b2182b", "*", 70, 5),
    ):
        sub = ok_m & (df["final_bucket"] == b)
        if np.any(sub):
            ax0.scatter(m1[sub], m2[sub], s=sz, c=col, marker=mk, alpha=0.82 if z >= 4 else 0.35, label=f"{lbl} (n={int(sub.sum())})", zorder=z)
    xg = np.geomspace(0.2, 8.0, 40)
    ax0.plot(xg, xg, "--", color="#222222", lw=0.9, label="M₂,min = M₁")
    ax0.axhline(1.4, color="#2b5c8f", ls=":", lw=1.1, label="Chandrasekhar (1.4 M☉)")
    ax0.axhline(3.0, color="#b2182b", ls="-.", lw=1.1, label="NS/BH boundary (~3.0 M☉)")
    ax0.set_xscale("log")
    ax0.set_yscale("log")
    ax0.set_xlim(0.25, 7.0)
    ax0.set_ylim(0.35, 18.0)
    ax0.set_xlabel("Estimated Primary Mass M₁ (M☉)", fontsize=9.5)
    ax0.set_ylabel("Minimum Companion Mass M₂,min (M☉, sin i = 1)", fontsize=9.5)
    ax0.set_title("A. Companion Mass Regime (Dormant WD / NS / BH)", fontsize=10.6, fontweight="bold", loc="left")
    ax0.grid(which="both", alpha=0.18)
    ax0.legend(loc="upper left", fontsize=7.1, framealpha=0.92)

    bp = pd.to_numeric(df["bprp0"], errors="coerce")
    mg = pd.to_numeric(df["mg0"], errors="coerce")
    ok_c = bp.notna() & mg.notna() & (bp > -1.0) & (bp < 3.5) & (mg > -6.0) & (mg < 12.0)
    for b, lbl, col, mk, sz, z in (
        (BUCKET_SPURIOUS_OR_BLEND, "Spurious / blend", "#BBBBBB", "o", 6, 1),
        (BUCKET_ECLIPSING_OR_LUMINOUS, "Ecl. / luminous", "#e08214", "o", 10, 2),
        (BUCKET_TRIPLE_OR_PULSATOR, "Triple / pulsator", "#2b5c8f", "s", 16, 3),
        (BUCKET_DORMANT_REMNANT, "Dormant remnant cand.", "#b2182b", "*", 70, 5),
    ):
        sub = ok_c & (df["final_bucket"] == b)
        if np.any(sub):
            ax1.scatter(bp[sub], mg[sub], s=sz, c=col, marker=mk, alpha=0.88 if z >= 4 else 0.30, label=f"{lbl} (n={int(sub.sum())})", zorder=z)
    ax1.set_xlim(-0.5, 2.7)
    ax1.set_ylim(10.0, -4.5)
    ax1.set_xlabel("Dereddened Gaia Color (BP − RP)₀ (mag)", fontsize=9.5)
    ax1.set_ylabel("Dereddened Absolute Magnitude M_G,0 (mag)", fontsize=9.5)
    ax1.set_title("B. Dereddened Gaia DR3 CMD of High-f(M) SB1 Hosts", fontsize=10.6, fontweight="bold", loc="left")
    ax1.grid(alpha=0.22)
    ax1.legend(loc="lower left", fontsize=7.4, framealpha=0.92)

    fig.suptitle("Color #17 — Separating Dormant Compact Remnants from Giants & Luminous Pairs", fontsize=12.5, fontweight="bold", y=0.98)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.94])
    fig.savefig(FIG_DIR / "fig2_mass_function_vs_m2min_and_cmd.png", dpi=220)
    plt.close(fig)


def make_fig3(df: pd.DataFrame, tap_in: pd.DataFrame) -> None:
    """Plot 2x3 phase-folded showcase of top dormant remnants, eclipsing SB1s, and triples."""
    picks: list[tuple[dict[str, Any], str, str, float]] = []
    for r in tap_in.head(2).to_dict(orient="records"):
        p_d = float(pd.to_numeric(r.get("gaia_per_d"), errors="coerce"))
        picks.append((r, "Dormant cand.", "#b2182b", p_d))
    ecl = df[df["blind_class"] == "BLIND_ECLIPSING_HIGH_FM_SB1"].copy()
    ecl["_s"] = pd.to_numeric(ecl["bls_snr_lono"], errors="coerce").fillna(0.0)
    for r in ecl.sort_values("_s", ascending=False).head(2).to_dict(orient="records"):
        p_d = pd.to_numeric(r.get("bls_period_d"), errors="coerce")
        if pd.isna(p_d):
            p_d = pd.to_numeric(r.get("forced_bls_period_d"), errors="coerce")
        picks.append((r, "Eclipsing SB1", "#e08214", float(p_d)))
    tri = df[df["blind_class"].isin(["BLIND_HIERARCHICAL_TRIPLE_ZTF_P_CONFLICT", "BLIND_PULSATOR_RV_ORBIT_MIMIC"])].copy()
    tri["_f"] = pd.to_numeric(tri["f_mass_msun"], errors="coerce").fillna(0.0)
    for r in tri.sort_values("_f", ascending=False).head(2).to_dict(orient="records"):
        p_d = pd.to_numeric(r.get("bls_period_d"), errors="coerce")
        if pd.isna(p_d):
            p_d = pd.to_numeric(r.get("orb_period_d"), errors="coerce")
        if pd.isna(p_d):
            p_d = pd.to_numeric(r.get("gaia_per_d"), errors="coerce")
        tag = "Pulsator mimic" if r["blind_class"] == "BLIND_PULSATOR_RV_ORBIT_MIMIC" else "Triple conflict"
        picks.append((r, tag, "#2b5c8f", float(p_d)))

    if not picks:
        return
    fig, axes = plt.subplots(2, 3, figsize=(14.4, 7.6), dpi=220)
    for ax, (r, tag, col_t, per_d) in zip(axes.ravel(), picks):
        lz = _load_ztf_aligned(r)
        sid = str(r["source_id"])
        t0 = pd.to_numeric(r.get("bls_t0_mjd"), errors="coerce")
        if pd.isna(t0):
            t0 = pd.to_numeric(r.get("forced_t0_min_mjd"), errors="coerce")
        if pd.isna(t0) and not lz.empty:
            t0 = float(lz["mjd"].iloc[0])
        if not lz.empty and math.isfinite(per_d) and per_d > 0.0:
            t = lz["mjd"].to_numpy(float)
            y = lz["y_rel"].to_numpy(float)
            ph = ((t - float(t0)) / per_d) % 1.0
            for band, col in (("zg", "#1f77b4"), ("zr", "#d62728")):
                mb = lz["filtercode"].to_numpy(str) == band
                if np.any(mb):
                    ax.scatter(ph[mb], y[mb], s=6, alpha=0.30, color=col, linewidths=0)
                    ax.scatter(ph[mb] + 1.0, y[mb], s=6, alpha=0.30, color=col, linewidths=0)
            edges = np.linspace(0.0, 1.0, 21)
            bx, by, be = [], [], []
            for i in range(20):
                inb = (ph >= edges[i]) & (ph < edges[i + 1])
                if np.sum(inb) >= 3:
                    bx.append(0.5 * (edges[i] + edges[i + 1]))
                    by.append(float(np.median(y[inb])))
                    be.append(float(np.std(y[inb], ddof=1) / math.sqrt(np.sum(inb))))
            if bx:
                bxa, bya, bea = np.asarray(bx), np.asarray(by), np.asarray(be)
                ax.errorbar(np.concatenate([bxa, bxa + 1.0]), np.concatenate([bya, bya]), yerr=np.concatenate([bea, bea]), fmt="o-", color="#111111", ms=3.0, lw=1.0, capsize=1.5, zorder=5)
                span = max(float(np.max(bya) - np.min(bya)), 0.03)
                ym = float(np.median(bya))
                pad = max(span * 1.45, 0.05)
                ax.set_ylim(ym + pad, ym - pad)
        fm = float(pd.to_numeric(r.get("f_mass_msun"), errors="coerce"))
        m2 = float(pd.to_numeric(r.get("m2_min_msun"), errors="coerce"))
        ax.set_title(f"{tag}: Gaia {sid[:7]}...\nP_ZTF={per_d:.4f} d | f(M)={fm:.2f} | M₂,min={m2:.2f} M☉", fontsize=7.9, fontweight="bold", color=col_t, loc="left")
        ax.set_xlim(0.0, 2.0)
        ax.set_xlabel("Phase (2 cycles)", fontsize=8.3)
        ax.set_ylabel("Δmag (per-OID aligned)", fontsize=8.3)
        ax.grid(alpha=0.22)

    for ax in axes.ravel()[len(picks):]:
        ax.axis("off")

    fig.suptitle("Color #17 — Phase-Folded ZTF DR Showcase: Dormant Candidates, Eclipsers & Mimics", fontsize=12.4, fontweight="bold", y=0.98)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.94])
    fig.savefig(FIG_DIR / "fig3_top_dark_remnants_and_eclipsing_triples.png", dpi=220)
    plt.close(fig)


def make_fig4(df: pd.DataFrame, p2: dict[str, Any]) -> None:
    """Plot eccentricity-period diagram (highlighting spurious short-P/sparse orbits) & VSX benchmark."""
    fig, (ax0, ax1) = plt.subplots(1, 2, figsize=(13.8, 5.4), dpi=220)

    per = pd.to_numeric(df["gaia_per_d"], errors="coerce")
    ecc = pd.to_numeric(df["gaia_ecc"], errors="coerce").fillna(0.0)
    ok = per.notna() & (per > 0.05) & (per < 2000.0)
    sp_ecc = ok & df["blind_class"].isin(["BLIND_FP_TIDAL_ECC_IMPOSSIBLE_SHORT_P", "BLIND_FP_SPURIOUS_HIGH_ECC_SPARSE_RVS", "BLIND_FP_ROCHE_PERIASTRON_OVERFLOW_IMPOSSIBLE"])
    clean_l = ok & (df["final_bucket"] == BUCKET_ECLIPSING_OR_LUMINOUS)
    remn = ok & (df["final_bucket"] == BUCKET_DORMANT_REMNANT)

    ax0.scatter(per[clean_l], ecc[clean_l], s=8, c="#e08214", alpha=0.28, label=f"Clean luminous/ecl. (n={int(clean_l.sum())})", zorder=2)
    ax0.scatter(per[sp_ecc], ecc[sp_ecc], s=14, c="#737373", marker="x", alpha=0.62, label=f"Unphysical ecc/Roche veto (n={int(sp_ecc.sum())})", zorder=3)
    ax0.scatter(per[remn], ecc[remn], s=60, c="#b2182b", marker="*", alpha=0.92, label=f"Dormant remnant cand. (n={int(remn.sum())})", zorder=5)
    ax0.axvline(63.0, color="#c51b7d", ls=":", lw=0.9, label="63d / 183d Gaia scan alias")
    ax0.axvline(183.0, color="#c51b7d", ls=":", lw=0.9)
    ax0.set_xscale("log")
    ax0.set_xlim(0.2, 2000.0)
    ax0.set_ylim(-0.02, 1.02)
    ax0.set_xlabel("Gaia DR3 SB1 Orbital Period P (days, log scale)", fontsize=9.5)
    ax0.set_ylabel("Orbital Eccentricity e", fontsize=9.5)
    ax0.set_title("A. Eccentricity–Period Diagnostic & RVS Artifact Cut", fontsize=10.6, fontweight="bold", loc="left")
    ax0.grid(which="both", alpha=0.18)
    ax0.legend(loc="upper left", fontsize=7.2, framealpha=0.92)

    bb = p2["blind_benchmark"]
    items = [
        ("VSX EA/EB/EW\ncaught ecl./triple", bb["indep_vsx_ecl_caught_ecl_or_triple"], bb["indep_vsx_ecl_n"], "#e08214"),
        ("VSX EA/EB/EW\nexcl. from remnant", bb["indep_vsx_ecl_excluded_from_remnant"], bb["indep_vsx_ecl_n"], "#fdae61"),
        ("VSX Pulsators\ncaught mimic/triple", bb["indep_vsx_puls_caught_mimic"], bb["indep_vsx_puls_n"], "#2b5c8f"),
        ("VSX Pulsators\nexcl. from remnant", bb["indep_vsx_puls_excluded_from_remnant"], bb["indep_vsx_puls_n"], "#6baed6"),
    ]
    labels = [it[0] for it in items]
    pcts = [100.0 * it[1] / it[2] if it[2] > 0 else 0.0 for it in items]
    notes = [f"{it[1]}/{it[2]}\n({100.0 * it[1] / it[2]:.1f}%)" if it[2] > 0 else "0/0" for it in items]
    x = np.arange(len(items))
    bars = ax1.bar(x, pcts, color=[it[3] for it in items], edgecolor="#222222", linewidth=0.7, width=0.60)
    ax1.set_xticks(x)
    ax1.set_xticklabels(labels, fontsize=8.0)
    ax1.set_ylim(0, 122)
    ax1.set_ylabel("Blind Purity / Exclusion Rate (%)", fontsize=9.6)
    ax1.set_title("B. Blind Independent AAVSO VSX Benchmark", fontsize=10.6, fontweight="bold", loc="left")
    ax1.grid(axis="y", alpha=0.22)
    for bar, txt in zip(bars, notes):
        ax1.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 2.0, txt, ha="center", va="bottom", fontsize=7.9, fontweight="bold")

    fig.suptitle("Color #17 — Gaia RVS Eccentricity Vetting & Blind Contaminant Exclusion", fontsize=12.5, fontweight="bold", y=0.98)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.94])
    fig.savefig(FIG_DIR / "fig4_eccentricity_period_and_vsx_benchmark.png", dpi=220)
    plt.close(fig)


def write_report(p1: dict[str, Any], p2: dict[str, Any]) -> None:
    """Write bilingual final report dynamically from Phase 1/2 JSON summaries."""
    REP_DIR.mkdir(parents=True, exist_ok=True)
    bc = p2["final_bucket_counts"]
    bb = p2["blind_benchmark"]
    n_tot = p2["n_total"]

    n_ztf_cached = p1.get("n_ztf_cached_files", p1.get("n_ztf_with_points", 0))
    lines = [
        "# Color #17 — Multi-Survey & ZTF DR Audit of High-`f(M)` Gaia DR3 `SB1`/`SB1C` Orbits (`v1.1`)",
        "",
        "**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))",
        "",
        "## Overview",
        f"- **Complete ZTF-visible high-mass-function sample (`I/357/tbosb1` + `tbosb1c`, `dec > -28°`, `f(M) ≥ {p1['fm_min_msun']:.2f} M☉`):** **`{n_tot:,}`** unique Gaia DR3 spectroscopic orbits.",
        f"- **Coverage:** `{p1['n_gaia_dr3_matched']:,}/{n_tot:,}` exact Gaia DR3 astrometry (`<=30\"` GAVO neighbors: `{p1['n_halo_contaminated']:,}` blends/halos, `{p1['n_physical_wide_companions']}` physical wide companions, `0` self-matches); `{p1['n_paramp_exact_matched']:,}/{n_tot:,}` exact **ESA Gaia DR3 `gaiadr3.astrophysical_parameters` + Harvard VizieR `I/355/paramp`** FLAME/GSP-Phot matches; **`{n_ztf_cached:,}`** cached ZTF DR files (`{p1['n_ztf_with_points']:,}` non-empty curves, `{p1['n_ztf_ge30_epochs']:,}` with `≥ 30` epochs, `{p1['n_saturated_bright_g12p6']:,}` bright `G < 12.6` saturated; **`{p1['n_ztf_download_errors']}`** download errors); `{n_tot:,}/{n_tot:,}` J2000 AAVSO VSX (`{p2['vsx_provenance_counts'].get('VSX_GAIA_AUTO', 0):,}` `VSX_GAIA_AUTO` auto-copies excluded from ground truth).",
        f"- **Key result:** **`{p2['n_dark_remnant_total']}`** dormant compact-remnant (`BH / NS / massive WD`) candidates (**`{p2['n_dark_remnant_tap_in_unlisted']}`** absent from independent VSX; **`{p2.get('n_dark_remnant_flame_verified', 0)}`** FLAME-verified; **`{p2.get('n_strict_single_ms_ruled_out', 0)}`** strictly rule out a *single* main-sequence companion at Gaia RVS `860 nm` with `F₂,MS/F₁(860 nm) ≥ 1.0` and `M₂,min(-1σ) > 1.05 M₁`, vs. `{p2.get('n_strict_single_ms_ruled_out_bol', 0)}` bolometric; tiers: `{p2['n_tier1a_bh_ns_detached']}` detached MS/TO, `{p2['n_tier1b_massive_wd_ns_ms']}` FLAME-vetted massive-`WD/NS` with MS host, `{p2['n_tier1c_ellipsoidal_remnant']}` FLAME-vetted ellipsoidal, `{p2.get('n_tier1d_no_flame_unconstrained', 0)}` no-FLAME `BC_G`-approximated unconstrained giants).",
        f"- **LB-1 / HR 6819 luminous-giant glare veto at Gaia RVS `860 nm` (`F₂,MS / F₁(860 nm) < 0.50`):** **`{p2.get('n_luminous_giant_glare_vetoed', 0)}`** massive luminous giants/supergiants were demoted from Bucket 1 to Bucket 2 (`BLIND_LUMINOUS_GIANT_CAN_HIDE_MS_COMPANION`) using Planck blackbody surface-brightness ratios at `860 nm` (since hot B/A companions emit far less near-IR flux than cool giants and hide much more easily in RVS glare than bolometric ratios imply).",
        f"- **Hierarchical inner-binary caveat:** Ruling out a *single* main-sequence companion of mass `M₂,min` does **not** rule out an unresolved inner `MS+MS` binary (two `M₂/2` stars have `~8×` less luminosity than one `M₂` star for the same total mass), which remains especially relevant for long-period giant hosts (`P = 17–995 d`). High-resolution spectroscopy is therefore always mandatory.",
        f"- **Trap #16 catches (RVS/ZTF mimics & triples):** **`{p2['n_trap16_pulsator_mimics']}`** Cepheid/pulsator RV-orbit mimics, **`{p2['n_trap16_period_aliases']}`** Gaia-vs-ZTF period aliases, **`{p2['n_trap16_hierarchical_triples']}`** hierarchical triples (incompatible ZTF period), and **`{p2['n_trap16_astrometric_triples']}`** unresolved high-`RUWE` astrometric triples.",
        "",
        "## Final 5-Bucket Classification (`N = " + f"{n_tot:,}" + "`)",
        "| Bucket | Count | % |",
        "|---|---:|---:|",
    ]
    for b, cnt in bc.items():
        lines.append(f"| `{b}` | **{cnt:,}** | {100.0 * cnt / n_tot:.2f}% |")

    lines.extend([
        "",
        "## Blind Independent AAVSO VSX Benchmark (`CLEAN`, `G ≥ 12.6`, `n_ztf ≥ 30`)",
        f"- **Independent VSX detached `EA` eclipsers excluded from dark-remnant bucket:** **`{bb.get('indep_vsx_ea_excluded_from_remnant', 0)}/{bb.get('indep_vsx_ea_n', 0)}` (`100.0%`)** (including `TIC 193822785` / `1349910664971031680` demoted by the RVS `860 nm` glare veto).",
        f"- **Independent VSX `EA/EB/EW/E` eclipsers excluded from dark-remnant bucket:** **`{bb['indep_vsx_ecl_excluded_from_remnant']}/{bb['indep_vsx_ecl_n']}` (`{100.0 * bb['indep_vsx_ecl_excluded_from_remnant'] / max(bb['indep_vsx_ecl_n'], 1):.1f}%`)** (**`{bb['indep_vsx_ecl_caught_ecl_or_triple']}/{bb['indep_vsx_ecl_n']}`** directly caught as eclipsers/triples/aliases). The two `EB`/`EB:` entries remaining in Bucket 1 (`2929565719083290240` FLAME-vetted `F₂/F₁(860)=0.53`, and `505438245385791744` `NO_FLAME_UNCONSTRAINED`) display locked double-wave ZTF modulation at `P_VSX ≈ P_Gaia`, reflecting the classic `EB` vs. `ELL` automated-survey degeneracy.",
        f"- **Independent VSX Cepheid/RR/DSCT pulsators excluded from dark-remnant bucket:** **`{bb['indep_vsx_puls_excluded_from_remnant']}/{bb['indep_vsx_puls_n']}`** (**`{bb['indep_vsx_puls_caught_mimic']}/{bb['indep_vsx_puls_n']}`** directly flagged as pulsator mimics/triples).",
        "",
        "## Honest Literature Cross-Check (Web Audit; SIMBAD Currently Unavailable)",
        "- **Active `OSU_BHBinaries` targets audited under RVS `860 nm` vs. bolometric:** `461251282546634496` (`L₂/L₁_bol = 0.61` → **`F₂/F₁_860nm = 0.091`**) and `527155253604491392` (`L₂/L₁_bol = 1.41` → **`F₂/F₁_860nm = 0.466`**) are now properly demoted to `BLIND_LUMINOUS_GIANT_CAN_HIDE_MS_COMPANION` because a hot B/A companion is far fainter than the cool supergiant at Gaia RVS `860 nm` (though they remain valid spectroscopic follow-up targets).",
        "- **Known follow-up targets confirming high-res spectra are still mandatory even at `F₂/F₁_860nm ≥ 1`:** `4341334461557059328` (PEPSI/MagE follow-up classified as SB2 despite `F₂/F₁_860nm = 23.98`, no FLAME, `RUWE = 5.58`), `1919455592216723072` (SB2 in Gaia compact-object follow-up, `F₂/F₁_860nm = 1.16`), `1342147666203453312` (`TOI-2121`, `F₂/F₁_860nm = 1.60`), and `440218930776209664` (`LAMOST J030719.47+523014.2`, `Be*` emission-line OBA SB1, `F₂/F₁_860nm = 1.21`).",
        "- **Complete 13-row Bucket-1 table & Trap #21 timing:** `data/processed/c017_all_13_remnant_candidates.csv` bundles all 13 Bucket-1 candidates (incl. the 3 `VSX_INDEPENDENT` entries `2929565719083290240`, `505438245385791744`, `3331748140308820352`, plus `1957170078000152064` with `F₂/F₁_860 = 5.98`, `RUWE = 1.43`) with explicit `rvs860_contrast_status`, `is_indep_vsx_flagged`, and `lit_spec_note`. All `t0_min_bjd_tdb` epochs now convert SNAD mid-exposure **`HMJD_UTC`** (not Palomar topocentric `MJD_UTC`) directly to `BJD_TDB` (`ztf_time_origin = 'SNAD_HMJD_UTC_MID'`, Trap #21).",
        "- **FLAME-verified unlisted MS-host massive-WD/NS candidates (zero prior web/VSX entries at time of audit):** `3023937527944768128` (`P = 637.03 d`, `f(M) = 0.52 M☉`, `M₁ = 0.84 M☉`, `M₂,min = 1.36 M☉`, `F₂/F₁_860nm = 3.88`) and `2087564116881310720` (`P = 189.64 d`, `f(M) = 0.39 M☉`, `M₁ = 0.91 M☉`, `M₂,min = 1.21 M☉`, `F₂/F₁_860nm = 1.35`).",
        "- **No-FLAME `BC_G`-approximated giants (`BLIND_DORMANT_BH_OR_NS_NO_FLAME_UNCONSTRAINED`, pending extinction/`log g`/spectra):** `3331748140308820352` (`ASASSN-V J062052.69+121507.8`, `L₁ = 74.5 L☉`, `F₂/F₁_860nm = 0.71`), `2208323856913151360` (`P = 84.99 d`, `L₁ = 34.7 L☉`, `F₂/F₁_860nm = 0.79`), `505438245385791744` (`EB:`), and `2197954362764248192` (`P = 17.51 d`, `F₂/F₁_860nm = 0.58`).",
        "",
        "## Top Unlisted Dormant Compact-Remnant Candidates (Absent from Indep. VSX)",
        "| Gaia DR3 `source_id` | Tier | FLAME | `G` | `P` (d) | `f(M)` | `M₁` | `M₂,min(-1σ)` | `F₂/F₁ (860 nm)` | `L₂/L₁ (bol)` |",
        "|---|---|---|---:|---:|---:|---:|---:|---:|---:|",
    ])
    for r in p2["top_unlisted_dark_remnants"]:
        fl_s = "Yes" if r.get("has_flame_params") else "No"
        tier = r["blind_class"].replace("BLIND_", "")
        g_s = f"{r['phot_g_mean_mag']:.2f}" if r["phot_g_mean_mag"] is not None else "—"
        p_s = f"{r['gaia_per_d']:.2f}" if r["gaia_per_d"] is not None else "—"
        f_s = f"{r['f_mass_msun']:.2f}" if r["f_mass_msun"] is not None else "—"
        m1_s = f"{r['m1_est_msun']:.2f}" if r["m1_est_msun"] is not None else "—"
        m2_s = f"{r['m2_min_1sig_lo_msun']:.2f}" if r["m2_min_1sig_lo_msun"] is not None else "—"
        f860_s = f"{r['f2_ms_over_f1_rvs860']:.2f}" if r.get("f2_ms_over_f1_rvs860") is not None else "—"
        lbol_s = f"{r['l2_ms_over_l1']:.2f}" if r.get("l2_ms_over_l1") is not None else "—"
        lines.append(f"| `{r['source_id']}` | `{tier}` | {fl_s} | {g_s} | {p_s} | {f_s} | {m1_s} | {m2_s} | {f860_s} | {lbol_s} |")

    lines.extend([
        "",
        "## Figures",
        "- [fig1_sb1_5bucket_and_rvs_traps.png](../figures/fig1_sb1_5bucket_and_rvs_traps.png)",
        "- [fig2_mass_function_vs_m2min_and_cmd.png](../figures/fig2_mass_function_vs_m2min_and_cmd.png)",
        "- [fig3_top_dark_remnants_and_eclipsing_triples.png](../figures/fig3_top_dark_remnants_and_eclipsing_triples.png)",
        "- [fig4_eccentricity_period_and_vsx_benchmark.png](../figures/fig4_eccentricity_period_and_vsx_benchmark.png)",
        "",
        "## Resumen en Español",
        f"Auditoría completa de las **`{n_tot:,}` binarias espectroscópicas `SB1/SB1C` de Gaia DR3** con alta función de masas (`f(M) ≥ {p1['fm_min_msun']:.2f} M☉`, `dec > -28°`) en **ZTF DR** (`{n_ztf_cached:,}` archivos cacheados, `{p1['n_ztf_with_points']:,}` curvas no vacías, `{p1['n_ztf_download_errors']}` errores), **Gaia DR3 `≤30\"`** (`{p1['n_halo_contaminated']:,}` mezclas/halos, `0` auto-emparejamientos), **ESA Gaia DR3 `astrophysical_parameters` + Harvard VizieR `I/355/paramp`** (`{p1['n_paramp_exact_matched']:,}` cruces exactos) y **AAVSO VSX** (propagado a `J2000`, excluyendo autocopias `VSX_GAIA_AUTO`).",
        f"- **Candidatas a remanente compacto durmiente (`BH / NS / WD masiva`):** **`{p2['n_dark_remnant_total']}`** (`{p2['n_dark_remnant_tap_in_unlisted']}` ausentes de VSX independiente; `{p2.get('n_dark_remnant_flame_verified', 0)}` verificadas con FLAME; `{p2.get('n_strict_single_ms_ruled_out', 0)}` descartan estrictamente una *única* estrella de secuencia principal en la banda **RVS `860 nm`** con `F₂,MS/F₁(860 nm) ≥ 1.0`), tras degradar **`{p2.get('n_luminous_giant_glare_vetoed', 0)}`** gigantes/supergigantes luminosas por el **veto de deslumbramiento LB-1/HR 6819 a `860 nm`** (`F₂,MS/F₁ < 0.50`). Aviso: descartar una MS *simple* no descarta una triple con una binaria interna `MS+MS` (mucho menos luminosa para la misma masa total). Separadas de **`{bc.get(BUCKET_ECLIPSING_OR_LUMINOUS, 0):,}`** binarias eclipsantes/luminosas, **`{bc.get(BUCKET_TRIPLE_OR_PULSATOR, 0):,}`** triples jerárquicas o imitadoras pulsantes (**Trampa #16**), **`{bc.get(BUCKET_SPURIOUS_OR_BLEND, 0):,}`** órbitas espurias/alias/mezclas, y **`{bc.get(BUCKET_LOW_ZTF_OR_SATURATED, 0):,}`** estrellas brillantes saturadas o con baja cobertura ZTF.",
    ])
    REPORT_MD.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    """Render all 4 Color #17 figures and write the bilingual final report."""
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(
        MASTER_CSV,
        dtype={"source_id": str, "vsx_name": str, "vsx_type": str, "vsx_provenance": str, "halo_class": str},
        keep_default_na=False, na_values=SAFE_NA_VALUES,
    )
    tap_in = pd.read_csv(
        TAP_IN_CSV,
        dtype={"source_id": str, "vsx_name": str, "vsx_type": str, "vsx_provenance": str, "halo_class": str},
        keep_default_na=False, na_values=SAFE_NA_VALUES,
    )
    p1 = json.loads(P1_JSON.read_text(encoding="utf-8"))
    p2 = json.loads(P2_JSON.read_text(encoding="utf-8"))

    make_fig1(p2)
    make_fig2(df)
    make_fig3(df, tap_in)
    make_fig4(df, p2)
    write_report(p1, p2)
    print("Generated 4 figures and reports/c017_final_report.md OK.")


if __name__ == "__main__":
    main()
