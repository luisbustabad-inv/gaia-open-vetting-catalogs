"""Step 3 (Color #18): Generate 4 publication figures (220 dpi) and bilingual final report.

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

from wd400_mega_math import (
    BUCKET_FP_ALIAS_HALO_OR_ARTIFACT,
    BUCKET_LONGP_EXOPLANET_OR_DIPPER,
    BUCKET_PULSATOR_ROTATOR_OR_CV,
    BUCKET_QUIET_OR_LOW_ZTF,
    BUCKET_SUBDAY_ECLIPSER_OR_LISA,
    GAIA_DR3_EPOCH_MJD,
    SAFE_NA_VALUES,
    angular_sep_arcsec,
    propagate_ra_dec,
)

C18_ROOT = Path(__file__).resolve().parents[1]
PROC_DIR = C18_ROOT / "data" / "processed"
ZTF_DIR = C18_ROOT / "data" / "raw" / "ztf"
FIG_DIR = C18_ROOT / "figures"
REP_DIR = C18_ROOT / "reports"

FULL_CSV = PROC_DIR / "c018_full_58k_wd400_master.csv"
CLEAN_CSV = PROC_DIR / "c018_clean_discoveries_master.csv"
P1_JSON = PROC_DIR / "phase1_summary.json"
P2_JSON = REP_DIR / "c018_phase2_summary.json"
REPORT_MD = REP_DIR / "c018_final_report.md"


def _load_ztf_aligned(row: dict[str, Any]) -> pd.DataFrame:
    """Load, epoch-propagate (<=2\"), and per-OID align one ZTF DR curve for plotting."""
    p = ZTF_DIR / f"{row['source_id']}.csv"
    if not p.exists() or p.stat().st_size < 60:
        return pd.DataFrame()
    df = pd.read_csv(p, dtype={"oid": str})
    if "catflags" in df.columns:
        df = df[pd.to_numeric(df["catflags"], errors="coerce") == 0].copy()
    df["filtercode"] = df["filtercode"].astype(str).str.strip()
    df = df[df["filtercode"].isin(["zg", "zr"])].copy()
    for c in ("mjd", "mag", "magerr"):
        df[c] = pd.to_numeric(df[c], errors="coerce")
    df = df[np.isfinite(df["mjd"]) & np.isfinite(df["mag"]) & (df["mag"] < 99.0)].copy()
    if {"ra", "dec"}.issubset(df.columns):
        ra_g = float(pd.to_numeric(row.get("ra"), errors="coerce"))
        dec_g = float(pd.to_numeric(row.get("dec"), errors="coerce"))
        pmra = float(pd.to_numeric(row.get("pmra"), errors="coerce") or 0.0)
        pmdec = float(pd.to_numeric(row.get("pmdec"), errors="coerce") or 0.0)
        if not math.isfinite(pmra):
            pmra = 0.0
        if not math.isfinite(pmdec):
            pmdec = 0.0
        if math.isfinite(ra_g) and math.isfinite(dec_g):
            rp = pd.to_numeric(df["ra"], errors="coerce").to_numpy(float)
            dp = pd.to_numeric(df["dec"], errors="coerce").to_numpy(float)
            rexp, dexp = propagate_ra_dec(ra_g, dec_g, pmra, pmdec, GAIA_DR3_EPOCH_MJD, df["mjd"].to_numpy(float))
            sep = angular_sep_arcsec(rp, dp, rexp, dexp)
            df = df[sep <= 2.0].copy()
    if df.empty:
        return df
    df["oid_key"] = df["oid"].astype(str).str.strip() if "oid" in df.columns else "0"
    df = df[df.groupby(["filtercode", "oid_key"])["mag"].transform("size") >= 5].copy()
    df["y_rel"] = df["mag"] - df.groupby(["filtercode", "oid_key"])["mag"].transform("median")
    return df.sort_values("mjd").reset_index(drop=True)


def make_fig1(p2: dict[str, Any]) -> None:
    """Plot 5-bucket classification counts and Trap #1-#16 artifact rejection bar chart."""
    bc = p2["final_bucket_counts"]
    sub = p2["blind_class_counts"]
    fig, (ax0, ax1) = plt.subplots(1, 2, figsize=(14.4, 5.5), dpi=220)

    items = [
        ("Sub-day eclipser / LISA\ncompact WD binary", bc[BUCKET_SUBDAY_ECLIPSER_OR_LISA], "#b2182b"),
        ("Long-P exoplanet transit\nor debris dipper", bc[BUCKET_LONGP_EXOPLANET_OR_DIPPER], "#e08214"),
        ("Pulsator, magnetic rotator\nor eruptive CV", bc[BUCKET_PULSATOR_ROTATOR_OR_CV], "#2b5c8f"),
        ("Rejected FP / alias /\nflat-core / halo blend", bc[BUCKET_FP_ALIAS_HALO_OR_ARTIFACT], "#737373"),
        ("Quiet or low ZTF\ncoverage (< 40 epochs)", bc[BUCKET_QUIET_OR_LOW_ZTF], "#1b7837"),
    ]
    y = np.arange(len(items))[::-1]
    vals = [max(it[1], 1) for it in items]
    bars = ax0.barh(y, vals, color=[it[2] for it in items], edgecolor="#222222", linewidth=0.7, height=0.62)
    ax0.set_xscale("log")
    ax0.set_yticks(y)
    ax0.set_yticklabels([it[0] for it in items], fontsize=8.4)
    ax0.set_xlim(0.7, max(vals) * 3.8)
    ax0.set_xlabel("Number of 200–400 pc Gaia DR3 WDs (log scale)", fontsize=9.5)
    ax0.set_title(f"A. Final 5-Bucket Classification (N = {p2['n_total']:,})", fontsize=10.6, fontweight="bold", loc="left")
    ax0.grid(axis="x", which="both", alpha=0.22)
    for bar, it in zip(bars, items):
        ax0.text(bar.get_width() * 1.15, bar.get_y() + bar.get_height() / 2, f"{it[1]:,}", va="center", ha="left", fontsize=8.8, fontweight="bold")

    traps = [
        ("<=30\" Gaia blend / halo", sub.get("BLIND_FP_HALO_OR_BLEND", 0), "#762a83"),
        ("Non-WD spec/lum contaminant", sub.get("BLIND_FP_NON_WD_CONTAMINANT", 0), "#9970ab"),
        ("Inverted box / 85s dither (T#17)", sub.get("BLIND_FP_INVERTED_BOX_OR_DITHER_DROPOUT", 0), "#b35806"),
        ("Chance dip alignment (T#18)", sub.get("BLIND_FP_CHANCE_DIP_ALIGNMENT", 0), "#e08214"),
        ("Lunar / diurnal alias (T#14+15)", sub.get("BLIND_FP_LUNAR_OR_DIURNAL_ALIAS", 0), "#c51b7d"),
        ("Out-of-band diurnal beat", sub.get("BLIND_FP_OUTOFBAND_BEAT", 0), "#de77ae"),
        ("Sub-day subharmonic veto", sub.get("BLIND_FP_SUBDAY_SUBHARMONIC", 0), "#2b5c8f"),
        ("Flat-core contradiction", sub.get("BLIND_FP_FLAT_CORE", 0), "#d73027"),
        ("Multi-OID zero-point offset", sub.get("BLIND_FP_OID_OFFSET", 0), "#fc8d59"),
        ("Scatter / single-band / low LONO", sub.get("BLIND_FP_SCATTER_OR_LOW_LONO", 0), "#8c96ab"),
    ]
    yt = np.arange(len(traps))[::-1]
    bt = ax1.barh(yt, [t[1] for t in traps], color=[t[2] for t in traps], edgecolor="#222222", linewidth=0.7, height=0.60)
    ax1.set_yticks(yt)
    ax1.set_yticklabels([t[0] for t in traps], fontsize=8.3)
    ax1.set_xlim(0, max([t[1] for t in traps] + [10]) * 1.24)
    ax1.set_xlabel("Rejected raw triggers", fontsize=9.5)
    ax1.set_title("B. Forensic Artifact & Trap Rejection (Traps #1–#18)", fontsize=10.6, fontweight="bold", loc="left")
    ax1.grid(axis="x", alpha=0.22)
    for bar, t in zip(bt, traps):
        ax1.text(bar.get_width() + max([x[1] for x in traps] + [10]) * 0.015, bar.get_y() + bar.get_height() / 2, f"{t[1]:,}", va="center", ha="left", fontsize=8.4, fontweight="bold")

    for ax in (ax0, ax1):
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
    fig.suptitle(f"Color #18 — Unified 4-Engine 2 min–30 d Mega-Sweep of {p2['n_total']:,} 200–400 pc White Dwarfs", fontsize=12.6, fontweight="bold", y=0.98)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.94])
    fig.savefig(FIG_DIR / "fig1_wd400_5bucket_and_16traps.png", dpi=220)
    plt.close(fig)


def make_fig2(clean: pd.DataFrame) -> None:
    """Plot Period vs Amplitude/Depth across all 4 engines and LISA GW merger times."""
    fig, (ax0, ax1) = plt.subplots(1, 2, figsize=(14.0, 5.5), dpi=220)

    b1 = clean[clean["final_bucket"] == BUCKET_SUBDAY_ECLIPSER_OR_LISA]
    b2 = clean[clean["blind_class"].isin(["BLIND_LOW_FAP_LONGP_TRANSIT_OR_ECLIPSER", "BLIND_MOD_FAP_LONGP_TRANSIT_CAND"])]
    b3 = clean[clean["final_bucket"] == BUCKET_PULSATOR_ROTATOR_OR_CV]
    b3_p = b3[b3["blind_class"].isin(["BLIND_ZZ_CETI_OR_STRIP_PULSATOR", "BLIND_ULTRASHORT_PULSATOR_OR_RAPID_BINARY", "BLIND_ULTRARAPID_OFFSTRIP_ROTATOR_OR_AMCVN"])]
    b3_r = b3[b3["blind_class"].isin(["BLIND_SUBDAY_ROTATOR_OR_REFLECTION", "BLIND_LONGP_MAGNETIC_ROTATOR_OR_REFLECTION"])]

    for sub, pcol, acol, lbl, col, mk, sz in (
        (b3_p, "best_period_d", "puls_amp_mag", "Pulsator / rapid rotator", "#2b5c8f", "^", 24),
        (b3_r, "best_period_d", "orb_amp_mag", "Rotator / reflection", "#6baed6", "o", 18),
        (b1, "best_period_d", "sub_bls_depth_mag", "Sub-day eclipser / LISA", "#b2182b", "*", 58),
        (b2, "best_period_d", "long_bls_depth_mag", "Long-P transit / dipper", "#e08214", "D", 28),
    ):
        px = pd.to_numeric(sub[pcol], errors="coerce")
        py = pd.to_numeric(sub[acol], errors="coerce")
        ok = px.notna() & py.notna() & (px > 0) & (py > 0)
        if np.any(ok):
            ax0.scatter(px[ok], py[ok], s=sz, c=col, marker=mk, alpha=0.84, label=f"{lbl} (n={int(ok.sum())})")

    ax0.axvline(1.0, color="#444444", ls=":", lw=0.9, label="1.0 d solar boundary")
    ax0.set_xscale("log")
    ax0.set_yscale("log")
    ax0.set_xlim(1e-3, 35.0)
    ax0.set_ylim(0.008, 4.5)
    ax0.set_xlabel("Period (days, log scale: 2 min – 30 d)", fontsize=9.5)
    ax0.set_ylabel("Transit Depth / Semi-Amplitude (mag)", fontsize=9.5)
    ax0.set_title("A. Unified 4-Engine Discovery Landscape", fontsize=10.6, fontweight="bold", loc="left")
    ax0.grid(which="both", alpha=0.18)
    ax0.legend(loc="lower right", fontsize=7.2, framealpha=0.92)

    tgw = pd.to_numeric(b1["t_gw_merger_myr"], errors="coerce")
    per_min = pd.to_numeric(b1["best_period_d"], errors="coerce") * 1440.0
    ok_g = tgw.notna() & per_min.notna() & (tgw > 0)
    if np.any(ok_g):
        sc = ax1.scatter(per_min[ok_g], tgw[ok_g], s=42, c=np.log10(np.maximum(tgw[ok_g], 0.1)), cmap="plasma_r", edgecolor="#222222", linewidth=0.4)
        plt.colorbar(sc, ax=ax1, label="log₁₀(t_GW / Myr)")
    ax1.axhline(13800.0, color="#b2182b", ls="--", lw=1.1, label="Hubble time (13.8 Gyr)")
    ax1.axhline(1000.0, color="#e08214", ls=":", lw=1.0, label="1 Gyr fast merger")
    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xlim(5.0, 1500.0)
    ax1.set_ylim(1.0, 1e6)
    ax1.set_xlabel("Orbital Period P_orb (minutes, log scale)", fontsize=9.5)
    ax1.set_ylabel("Hypoth. DWD t_GW (Myr; non-CV, M₂=0.50 M☉)", fontsize=9.2)
    ax1.set_title("B. Hypothetical WD+WD GW Merger Timescale (Incl. WD+dM)", fontsize=10.2, fontweight="bold", loc="left")
    ax1.grid(which="both", alpha=0.18)
    ax1.legend(loc="upper left", fontsize=7.6, framealpha=0.92)

    fig.suptitle("Color #18 — 200–400 pc White Dwarf Discovery Space & LISA GW Progenitors", fontsize=12.5, fontweight="bold", y=0.98)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.94])
    fig.savefig(FIG_DIR / "fig2_period_depth_and_lisa_gw.png", dpi=220)
    plt.close(fig)


def make_fig3(clean: pd.DataFrame) -> None:
    """Plot 2x3 phase-folded ZTF DR showcase of top sub-day, long-P, and pulsator discoveries."""
    picks: list[tuple[dict[str, Any], str, str, float, float]] = []
    b1 = clean[clean["blind_class"] == "BLIND_STRONG_SUBDAY_ECLIPSER"].copy()
    b1_u = b1[b1["vsx_provenance"].astype(str) != "VSX_INDEPENDENT"].copy()
    if len(b1_u) >= 2:
        b1_u["_p"] = pd.to_numeric(b1_u["best_period_d"], errors="coerce").fillna(99.0)
        b1_u["_l"] = pd.to_numeric(b1_u["sub_bls_snr_lono"], errors="coerce").fillna(0.0)
        p_short = b1_u.sort_values("_p").iloc[0].to_dict()
        rest_b1 = b1_u[b1_u["source_id"] != str(p_short["source_id"])]
        p_lono = rest_b1.sort_values("_l", ascending=False).iloc[0].to_dict()
        for r in (p_short, p_lono):
            picks.append((r, "Sub-day eclipser", "#b2182b", float(r["best_period_d"]), float(pd.to_numeric(r.get("sub_bls_t0_mjd"), errors="coerce") or 58300.0)))
    else:
        b1["_p"] = pd.to_numeric(b1["best_period_d"], errors="coerce").fillna(99.0)
        for r in b1.sort_values("_p").head(2).to_dict(orient="records"):
            picks.append((r, "Sub-day eclipser", "#b2182b", float(r["best_period_d"]), float(pd.to_numeric(r.get("sub_bls_t0_mjd"), errors="coerce") or 58300.0)))

    b2 = clean[clean["blind_class"].isin(["BLIND_LOW_FAP_LONGP_TRANSIT_OR_ECLIPSER", "BLIND_MOD_FAP_LONGP_TRANSIT_CAND"])].copy()
    b2["_l"] = pd.to_numeric(b2["long_bls_snr_lono"], errors="coerce").fillna(0.0)
    for r in b2.sort_values("_l", ascending=False).head(2).to_dict(orient="records"):
        picks.append((r, "Long-P transit", "#e08214", float(r["best_period_d"]), float(pd.to_numeric(r.get("long_bls_t0_mjd"), errors="coerce") or 58300.0)))

    b3 = clean[clean["blind_class"].isin(["BLIND_ZZ_CETI_OR_STRIP_PULSATOR", "BLIND_ULTRASHORT_PULSATOR_OR_RAPID_BINARY", "BLIND_ULTRARAPID_OFFSTRIP_ROTATOR_OR_AMCVN"])].copy()
    b3["_f"] = pd.to_numeric(b3["puls_lono_log10_fap"], errors="coerce").fillna(0.0)
    b3_top = b3.sort_values("_f")
    chosen_b3: list[dict[str, Any]] = []
    if len(b3_top) > 0:
        chosen_b3.append(b3_top.iloc[0].to_dict())
    b3_dav = b3_top[b3_top["instability_strip"].astype(str) == "ZZ_CETI_DAV"]
    if len(b3_dav) > 0 and str(b3_dav.iloc[0]["source_id"]) not in {str(x["source_id"]) for x in chosen_b3}:
        chosen_b3.append(b3_dav.iloc[0].to_dict())
    elif len(b3_top) > 1:
        chosen_b3.append(b3_top.iloc[1].to_dict())
    for r in chosen_b3:
        picks.append((r, "Ultra-short puls/rot", "#2b5c8f", float(r["best_period_d"]), 58300.0))

    if not picks:
        return
    fig, axes = plt.subplots(2, 3, figsize=(14.4, 7.6), dpi=220)
    for ax, (r, tag, col_t, per_d, t0) in zip(axes.ravel(), picks):
        lz = _load_ztf_aligned(r)
        sid = str(r["source_id"])
        is_ecl = "eclipser" in tag or "transit" in tag
        if not lz.empty and math.isfinite(per_d) and per_d > 0.0:
            t = lz["mjd"].to_numpy(float)
            y = lz["y_rel"].to_numpy(float)
            if is_ecl:
                ph = ((t - t0 + 0.5 * per_d) / per_d) % 1.0
            else:
                ph = ((t - t0) / per_d) % 1.0
            for band, col in (("zg", "#1f77b4"), ("zr", "#d62728")):
                mb = lz["filtercode"].to_numpy(str) == band
                if np.any(mb):
                    ax.scatter(ph[mb], y[mb], s=7, alpha=0.40, color=col, linewidths=0)
                    ax.scatter(ph[mb] + 1.0, y[mb], s=7, alpha=0.40, color=col, linewidths=0)
            n_bins = 40 if is_ecl else 20
            edges = np.linspace(0.0, 1.0, n_bins + 1)
            bx, by = [], []
            for i in range(n_bins):
                inb = (ph >= edges[i]) & (ph < edges[i + 1])
                if np.sum(inb) >= 2:
                    bx.append(0.5 * (edges[i] + edges[i + 1]))
                    by.append(float(np.median(y[inb])))
            if bx:
                bxa, bya = np.asarray(bx), np.asarray(by)
                ax.plot(np.concatenate([bxa, bxa + 1.0]), np.concatenate([bya, bya]), "o-", color="#111111", ms=2.4, lw=0.85, zorder=5)
            ym = float(np.median(y))
            p_lo = float(np.percentile(y, 0.5))
            if is_ecl:
                dur_min = float(pd.to_numeric(r.get("sub_bls_dur_min") if "Sub-day" in tag else r.get("long_bls_dur_min"), errors="coerce") or 5.0)
                half_ph = max(0.5 * (dur_min / 1440.0) / per_d, 0.004)
                in_tr = np.abs(ph - 0.5) <= half_ph
                if np.any(in_tr):
                    tr_med = float(np.median(y[in_tr]))
                    ax.scatter([0.5, 1.5], [tr_med, tr_med], s=34, color="#b2182b", marker="v", zorder=6, edgecolor="#111111", linewidth=0.5)
                dep_m = float(pd.to_numeric(r.get("sub_bls_depth_mag") if "Sub-day" in tag else r.get("long_bls_depth_mag"), errors="coerce") or 0.0)
                y_bot = max(float(np.percentile(y, 99.8)) + 0.08, ym + dep_m * 1.18, ym + 0.18)
                ax.set_ylim(y_bot, min(p_lo - 0.08, ym - 0.12))
            else:
                p_hi = float(np.percentile(y, 99.5))
                ax.set_ylim(max(p_hi + 0.08, ym + 0.15), min(p_lo - 0.08, ym - 0.12))
        p_lbl = f"{per_d * 86400.0:.1f} s" if per_d < 0.025 else (f"{per_d * 1440.0:.2f} min" if per_d < 1.0 else f"{per_d:.4f} d")
        gmag = float(pd.to_numeric(r.get("phot_g_mean_mag"), errors="coerce"))
        ax.set_title(f"{tag}: Gaia {sid[:7]}...\nP={p_lbl} | G={gmag:.2f}", fontsize=8.0, fontweight="bold", color=col_t, loc="left")
        ax.set_xlim(0.0, 2.0)
        ax.set_xlabel("Phase (2 cycles)", fontsize=8.3)
        ax.set_ylabel("Δmag (per-OID aligned)", fontsize=8.3)
        ax.grid(alpha=0.22)

    for ax in axes.ravel()[len(picks):]:
        ax.axis("off")

    fig.suptitle("Color #18 — Phase-Folded ZTF DR Showcase (200–400 pc White Dwarfs)", fontsize=12.4, fontweight="bold", y=0.98)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.94])
    fig.savefig(FIG_DIR / "fig3_top_discoveries_phase_showcase.png", dpi=220)
    plt.close(fig)


def make_fig4(full_df: pd.DataFrame, p2: dict[str, Any]) -> None:
    """Plot Gaia DR3 WD CMD colored by discovery class and blind VSX benchmark bars."""
    fig, (ax0, ax1) = plt.subplots(1, 2, figsize=(13.8, 5.4), dpi=220)

    bp = pd.to_numeric(full_df["bp_rp"], errors="coerce")
    mg = pd.to_numeric(full_df["mg_abs"], errors="coerce")
    ok = bp.notna() & mg.notna() & (bp > -0.8) & (bp < 2.2) & (mg > 6.5) & (mg < 17.5)
    bg = ok & (full_df["final_bucket"] == BUCKET_QUIET_OR_LOW_ZTF)
    if np.any(bg):
        idx = np.flatnonzero(bg)
        if len(idx) > 15000:
            rng = np.random.default_rng(18)
            idx = rng.choice(idx, size=15000, replace=False)
        ax0.scatter(bp.iloc[idx], mg.iloc[idx], s=3, c="#CCCCCC", alpha=0.25, label=f"Quiet/low-ZTF WDs (n={int(bg.sum()):,})", zorder=1)
    for b, lbl, col, mk, sz, z in (
        (BUCKET_PULSATOR_ROTATOR_OR_CV, "Puls./rot./CV", "#2b5c8f", "^", 18, 3),
        (BUCKET_LONGP_EXOPLANET_OR_DIPPER, "Long-P/dipper", "#e08214", "D", 20, 4),
        (BUCKET_SUBDAY_ECLIPSER_OR_LISA, "Sub-day/LISA", "#b2182b", "*", 48, 5),
    ):
        sub = ok & (full_df["final_bucket"] == b)
        if np.any(sub):
            ax0.scatter(bp[sub], mg[sub], s=sz, c=col, marker=mk, alpha=0.88, label=f"{lbl} (n={int(sub.sum())})", zorder=z)
    ax0.set_xlim(-0.7, 2.0)
    ax0.set_ylim(16.8, 7.5)
    ax0.set_xlabel("Gaia Color BP − RP (mag)", fontsize=9.5)
    ax0.set_ylabel("Absolute Magnitude M_G (mag)", fontsize=9.5)
    ax0.set_title("A. Gaia DR3 WD CMD (200–400 pc)", fontsize=10.6, fontweight="bold", loc="left")
    ax0.grid(alpha=0.22)
    ax0.legend(loc="lower left", fontsize=7.4, framealpha=0.92)

    bb = p2["blind_benchmark"]
    items = [
        ("VSX EA/EB/EW/E\nrecovered clean", bb["indep_vsx_ecl_recovered_clean"], bb["indep_vsx_ecl_n"], "#b2182b"),
        ("VSX CV/UG/NL/AM\nrecovered clean", bb["indep_vsx_cv_recovered_clean"], bb["indep_vsx_cv_n"], "#2b5c8f"),
    ]
    x = np.arange(len(items))
    pcts = [100.0 * it[1] / it[2] if it[2] > 0 else 0.0 for it in items]
    bars = ax1.bar(x, pcts, color=[it[3] for it in items], edgecolor="#222222", linewidth=0.7, width=0.52)
    ax1.set_xticks(x)
    ax1.set_xticklabels([it[0] for it in items], fontsize=8.8)
    ax1.set_ylim(0, 122)
    ax1.set_ylabel("Blind Clean Recovery (%)", fontsize=9.6)
    ax1.set_title("B. Blind Independent AAVSO VSX Benchmark", fontsize=10.6, fontweight="bold", loc="left")
    ax1.grid(axis="y", alpha=0.22)
    for bar, it in zip(bars, items):
        txt = f"{it[1]}/{it[2]}\n({100.0 * it[1] / it[2]:.1f}%)" if it[2] > 0 else "0/0"
        ax1.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 2.0, txt, ha="center", va="bottom", fontsize=8.6, fontweight="bold")

    fig.suptitle("Color #18 — White Dwarf CMD Distribution & Blind VSX Recovery", fontsize=12.5, fontweight="bold", y=0.98)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.94])
    fig.savefig(FIG_DIR / "fig4_wd_cmd_strips_and_lunar_forensics.png", dpi=220)
    plt.close(fig)


def write_report(p1: dict[str, Any], p2: dict[str, Any]) -> None:
    """Write bilingual Color #18 final report dynamically from JSON summaries."""
    REP_DIR.mkdir(parents=True, exist_ok=True)
    bc = p2["final_bucket_counts"]
    bb = p2["blind_benchmark"]
    n_tot = p2["n_total"]

    lines = [
        "# Color #18 — Unified 4-Engine `2 min – 30 d` Mega-Sweep of 200–400 pc Gaia DR3 White Dwarfs (`v1.1`)",
        "",
        "**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))",
        "",
        "## Overview",
        f"- **Strictly disjoint 200–400 pc sample (Gentile Fusillo+21 `P_WD ≥ 0.75`, `Plx ∈ [2.5, 5.0)`, `Plx/e_Plx ≥ 5`, `13 ≤ G ≤ 20`, `dec > -28°`):** **`{n_tot:,}`** unique WDs (`{p1['n_excluded_c89_overlap']}` overlapping `c008`/`c009` IDs excluded).",
        f"- **Coverage:** `{p1['n_gaia_dr3_matched']:,}/{n_tot:,}` exact Gaia DR3 astrometry (`<=30\"` GAVO neighbors: `{p1['n_halo_contaminated']:,}` blends/halos, `{p1['n_physical_wide_companions']:,}` physical wide companions, `0` self-matches); **`{p1['n_ztf_cached_files']:,}`** ZTF DR cached files (`{p1['n_ztf_ge40_epochs']:,}` with `≥ 40` epochs, **`{p1['n_ztf_download_errors']}`** download errors); elapsed `{p1['elapsed_hours']} h`.",
        f"- **Clean discoveries:** **`{p2['n_clean_discoveries']:,}`** (**`{p2['n_clean_absent_indep_vsx']:,}`** absent from independent VSX). After removing eruptive CVs from GW estimates and resolving `P/k` integer multiples (`{p2.get('n_subday_submultiples_resolved', 0)}` sub-day harmonics resolved, incl. `MGAB-V1236` `5×→1×` & `CSS06653` `4×→1×`, plus `EPIC 212235321` `2×→1×`), **`{p2['n_lisa_hubble_mergers']}`** non-eruptive compact candidates have a *hypothetical* `WD + 0.50 M☉ WD` Peters (1964) merger timescale `< 13.8 Gyr` (upper bound pending IR/spectra: `{p2.get('dwd_hyp_lt_hubble_vsx_breakdown', {}).get('known_vsx_ea_wd_dM', 0)}` known `EA/WD` `WD+dM`, `{p2.get('dwd_hyp_lt_hubble_vsx_breakdown', {}).get('known_vsx_cv', 0)}` known `CV`, `{p2.get('dwd_hyp_lt_hubble_vsx_breakdown', {}).get('unlisted_in_indep_vsx', 0)}` unlisted).",
        f"- **Artifact defenses (Traps #1–#18):** `{p2['n_halo_blends_killed']:,}` Gaia `<=30\"` blends/halos, `{p2.get('n_non_wd_contaminants_killed', 0):,}` non-WD spec/lum contaminants, `{p2.get('n_inverted_or_dither_killed', 0):,}` inverted-duty-cycle BLS / 85 s dither dropouts (**Trap #17**), **`{p2.get('n_trap18_chance_dip_rejected', 0):,}`** sparse `1–30 d` chance dip alignments (**Trap #18** permutation null test `p_chance > 0.05`; retiring the earlier `Gold`/`Silver` labels!), `{p2['n_lunar_or_diurnal_aliases_killed']:,}` lunar/diurnal aliases (Trap #14+#15), `{p2['n_outofband_beats_killed']:,}` out-of-band diurnal beats, `{p2['n_subday_subharmonics_killed']:,}` sub-day subharmonics, and `{p2['n_flat_core_vetoed']:,}` flat-core transit contradictions vetoed.",
        "",
        "## Final 5-Bucket Classification (`N = " + f"{n_tot:,}" + "`)",
        "| Bucket | Count | % |",
        "|---|---:|---:|",
    ]
    for b, cnt in bc.items():
        lines.append(f"| `{b}` | **{cnt:,}** | {100.0 * cnt / n_tot:.2f}% |")

    if p2.get("n_dbv_cand_no_spec_puls", 0) > 0:
        n_dbv = int(p2["n_dbv_cand_no_spec_puls"])
        noun = "rapid pulsator" if n_dbv == 1 else "rapid pulsators"
        verb = "lacks" if n_dbv == 1 else "lack"
        lines.extend([
            "",
            f"> **Spectroscopic note:** `{n_dbv}` {noun} in `DBV_CAND_NO_SPEC` {verb} SDSS spectra — its/their helium-atmosphere DBV status is *pending spectroscopic confirmation* (if H-dominated DA, it/they would be off-strip rapid rotators or compact binaries).",
        ])

    lines.extend([
        "",
        "## Blind Independent AAVSO VSX Benchmark (`CLEAN`, `n_ztf ≥ 40`)",
        f"- **Eclipsers (`EA/EB/EW/E`) recovered cleanly:** **`{bb['indep_vsx_ecl_recovered_clean']}/{bb['indep_vsx_ecl_n']}`**.",
        f"- **CVs / dwarf novae (`UG/CV/NL/AM/...`) recovered cleanly:** **`{bb['indep_vsx_cv_recovered_clean']}/{bb['indep_vsx_cv_n']}`**.",
        "",
        "## Top Sub-Day Compact & LISA WD Candidates",
        "| Gaia DR3 `source_id` | Class | `G` | `d` (pc) | `P` (min) | `Depth` | `LONO` | `t_GW` (Myr) | VSX |",
        "|---|---|---:|---:|---:|---:|---:|---:|---|",
    ])
    for r in p2["top_subday_compact_wds"][:20]:
        pm = f"{r['best_period_d'] * 1440.0:.2f}" if r["best_period_d"] is not None else "—"
        g_s = f"{r['phot_g_mean_mag']:.2f}" if r["phot_g_mean_mag"] is not None else "—"
        d_s = f"{r['dist_pc']:.1f}" if r["dist_pc"] is not None else "—"
        dp_v = r["sub_bls_depth_mag"] if r["sub_bls_depth_mag"] is not None else r.get("orb_amp_mag")
        dp_s = f"{dp_v:.2f}" if dp_v is not None else "—"
        ln_v = r["sub_bls_snr_lono"] if r["sub_bls_snr_lono"] is not None else r.get("orb_lono_log10_fap")
        ln_s = f"{ln_v:.1f}" if ln_v is not None else "—"
        tg_s = f"{r['t_gw_merger_myr']:.1f}" if r["t_gw_merger_myr"] is not None else "—"
        vx = r["vsx_name"] if r["vsx_provenance"] == "VSX_INDEPENDENT" and r["vsx_name"] else "—"
        lines.append(f"| `{r['source_id']}` | `{r['blind_class'].replace('BLIND_', '')}` | {g_s} | {d_s} | {pm} | {dp_s} | {ln_s} | {tg_s} | {vx} |")

    lines.extend([
        "",
        "## Top Long-Period (`1.025–30 d`) Low-FAP Transit & Eclipser Candidates (Trap #18 Vetted)",
        "> **Trap #18 note (v1.1, 3,000-trial null):** `12/14` prior sparse `1.025–30 d` periodic candidates failed the 3,000-trial geometric permutation null test (`p_chance > 0.05`) and were demoted to `BLIND_FP_CHANCE_DIP_ALIGNMENT` (retiring the earlier `Gold`/`Silver` labels). Eliminating the `n_d4_nights < 3` early-exit bug (`k_dip = max(n_d4_nights, n_nights_obs)`, never returning `0.0` for skipped tests), both surviving candidates sit in `BLIND_MOD_FAP_LONGP_TRANSIT_CAND` (`1% < p_chance <= 5%`; independent follow-up is required). All `t0_bjd_tdb` ephemerides use exact `HMJD_UTC -> BJD_TDB` conversion (**Trap #21**), Peters (1964) `t_GW` uses unified CODATA SI constants (`47,108.64 Myr` prefactor), and `sub_bls_n_flat_core` / `sub_bls_had_flat_core` are exported on `P/k` rows for `58,109/58,109` exact round-trip reproducibility.",
        "| Gaia DR3 `source_id` | Class | `G` | `d` (pc) | `P` (d) | `Depth` | `LONO` | `p_chance` | VSX |",
        "|---|---|---:|---:|---:|---:|---:|---:|---|",
    ])
    for r in p2["top_longp_exoplanet_cands"][:20]:
        p_s = f"{r['best_period_d']:.5f}" if r["best_period_d"] is not None else "—"
        g_s = f"{r['phot_g_mean_mag']:.2f}" if r["phot_g_mean_mag"] is not None else "—"
        d_s = f"{r['dist_pc']:.1f}" if r["dist_pc"] is not None else "—"
        dp_s = f"{r['long_bls_depth_mag']:.2f}" if r["long_bls_depth_mag"] is not None else "—"
        ln_s = f"{r['long_bls_snr_lono']:.1f}" if r["long_bls_snr_lono"] is not None else "—"
        pf_s = f"{r['long_bls_perm_fap']:.3f}" if r.get("long_bls_perm_fap") is not None else "—"
        vx = r["vsx_name"] if r["vsx_provenance"] == "VSX_INDEPENDENT" and r["vsx_name"] else "—"
        lines.append(f"| `{r['source_id']}` | `{r['blind_class'].replace('BLIND_', '')}` | {g_s} | {d_s} | {p_s} | {dp_s} | {ln_s} | {pf_s} | {vx} |")

    lines.extend([
        "",
        "## Top Ultra-Short Pulsators & Rapid Rotators (`< 30 min`)",
        "| Gaia DR3 `source_id` | Class | Strip | `G` | `d` (pc) | `P` (s) | `log10(FAP_LONO)` | VSX |",
        "|---|---|---|---:|---:|---:|---:|---|",
    ])
    for r in p2.get("top_ultrashort_pulsators", [])[:20]:
        ps_s = f"{r['puls_period_s']:.2f}" if r.get("puls_period_s") is not None else "—"
        g_s = f"{r['phot_g_mean_mag']:.2f}" if r["phot_g_mean_mag"] is not None else "—"
        d_s = f"{r['dist_pc']:.1f}" if r["dist_pc"] is not None else "—"
        fl_s = f"{r['puls_lono_log10_fap']:.1f}" if r.get("puls_lono_log10_fap") is not None else "—"
        vx = r["vsx_name"] if r["vsx_provenance"] == "VSX_INDEPENDENT" and r["vsx_name"] else "—"
        lines.append(f"| `{r['source_id']}` | `{r['blind_class'].replace('BLIND_', '')}` | `{r.get('instability_strip', '')}` | {g_s} | {d_s} | {ps_s} | {fl_s} | {vx} |")

    debris = p2.get("debris_dippers", [])
    if debris:
        lines.extend([
            "",
            "## Coherent Multi-Exposure Debris-Dipper Candidates (`0` 4-min dropouts, `≥ 2` 30-min confirmations)",
            "| Gaia DR3 `source_id` | `WDJ` | `G` | `d` (pc) | `5σ` dip nights | `3rd dip` (mag) | `30m conf.` | VSX |",
            "|---|---|---:|---:|---:|---:|---:|---|",
        ])
        for r in debris:
            g_s = f"{r['phot_g_mean_mag']:.2f}" if r["phot_g_mean_mag"] is not None else "—"
            d_s = f"{r['dist_pc']:.1f}" if r["dist_pc"] is not None else "—"
            md_s = f"{r['max_dip_mag_3rd']:.2f}" if r.get("max_dip_mag_3rd") is not None else "—"
            vx = r["vsx_name"] if r["vsx_provenance"] == "VSX_INDEPENDENT" and r["vsx_name"] else "—"
            lines.append(f"| `{r['source_id']}` | `{r.get('wdj_name', '')}` | {g_s} | {d_s} | {r.get('n_dip5_nights', 0)} | {md_s} | {r.get('dip5_confirm_30m', 0)} | {vx} |")

    lines.extend([
        "",
        "## Literature Cross-Checks & Honest Notes",
        "- **`2645314612950022400` (`ZTF22aanygxe` / `WDJ232724.85+001942.47`):** blind recovery of van Roestel et al.'s disintegrating-planetesimal `DA` white dwarf (classified in Bucket 1 at `sub_lono = 37.9` with `51` `5σ` dip nights, `0` 4-min contradictions, and `7` 30-min confirmations), motivating the coherent debris-dipper gate above that isolates `6` unlisted cousins.",
        "- **`1397068581247122176` (`WDJ155135.76+451058.08`):** unlisted SDSS `DA` white dwarf (`17` `5σ` dip nights, `9` intra-night multi-exposure confirmations, `0` 4-min contradictions) — prime debris-dipper follow-up cousin of `ZTF22aanygxe`.",
        "- **`1313013249470212352` (`WDJ165427.30+311224.41`):** confirmed `DA` white dwarf; blind ZZ Ceti detection at `P = 581.10 s` (`log10(FAP_LONO) = -26.2`, unlisted in VSX).",
        "- **`4569543730600175744` (`WDJ173021.14+235540.33`):** DESI/Warwick `WD+MS` candidate independently recovered with `4.84 h` eclipses (`LONO = 42.5`, unlisted in VSX).",
        "- **`1637431649964103040` (`DBV_CAND_NO_SPEC`):** *pending spectroscopic confirmation* (no SDSS spectrum; if H-dominated DA, it would be an off-strip rapid rotator or compact binary).",
        "- **`4512557005011225472` (`1780.7 s`, `0.138 mag`, `12,785 K`):** relabeled neutrally as `BLIND_ULTRASHORT_PULSATOR_OR_RAPID_BINARY` because high-amplitude ~30 min signals on the hot edge of the ZZ Ceti strip can be rapid rotators or compact binaries (`P_orb < 60 min` ellipsoidal waves sit above `48 c/d` in Engine 3).",
        "- **Residual sub-day period caveats:** `SDSS J011009.09+132616.1` (`0.332687 d = 3.0058 c/d`, masked by the `3 c/d` diurnal alias), `GY Cet` (`UGWZ+ZZ` dwarf nova with outbursts), `IW Eri` (`AM` polar), and `SDSS J105756.93+130703.5` (`4` in-eclipse ZTF points) remain at non-1× periods due to sparse/outbursting cadence or diurnal masking; `MGAB-V1236` (`5×→1×`), `CSS06653` (`4×→1×`), and `EPIC 212235321` (`2×→1×`) all resolved cleanly to exact `1.000×` VSX periods.",
        "",
        "## Figures",
        "- [fig1_wd400_5bucket_and_16traps.png](../figures/fig1_wd400_5bucket_and_16traps.png)",
        "- [fig2_period_depth_and_lisa_gw.png](../figures/fig2_period_depth_and_lisa_gw.png)",
        "- [fig3_top_discoveries_phase_showcase.png](../figures/fig3_top_discoveries_phase_showcase.png)",
        "- [fig4_wd_cmd_strips_and_lunar_forensics.png](../figures/fig4_wd_cmd_strips_and_lunar_forensics.png)",
        "",
        "## Resumen en Español",
        f"Barrido unificado de 4 motores (`2,0 min – 30,0 d`) sobre las **`{n_tot:,}` enanas blancas `200–400 pc`** de Gentile Fusillo+21 (100 % disjuntas de `c008`/`c009`), auditadas en **ZTF DR** (`{p1['n_ztf_ge40_epochs']:,}` curvas con `≥ 40` épocas, `{p1['n_ztf_download_errors']}` errores), **Gaia DR3 `≤30\"`** (`0` auto-emparejamientos) y **AAVSO VSX** (`J2000`, preservando `\"NA\"`).",
        f"- **Descubrimientos limpios:** **`{p2['n_clean_discoveries']:,}`** (**`{p2['n_clean_absent_indep_vsx']:,}`** ausentes de VSX independiente), incluyendo **`{bc[BUCKET_SUBDAY_ECLIPSER_OR_LISA]:,}`** eclipsantes sub-día/compactas (**`{p2['n_lisa_hubble_mergers']}`** no eruptivas con `t_GW` *hipotético* `WD+WD < 13,8 Gyr` — cota superior pendiente de espectroscopia/IR para excluir `WD+dM` y CVs), **`{bc[BUCKET_LONGP_EXOPLANET_OR_DIPPER]:,}`** candidatos a tránsito de bajo FAP/escombros (**`{p2.get('n_trap18_chance_dip_rejected', 0)}`** alineaciones por azar rechazadas por **Trampa #18**) y **`{bc[BUCKET_PULSATOR_ROTATOR_OR_CV]:,}`** pulsantes/rotadores/CVs.",
    ])
    REPORT_MD.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    """Render all 4 Color #18 figures and write the bilingual final report."""
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    full_df = pd.read_csv(FULL_CSV, dtype={"source_id": str, "vsx_name": str, "vsx_type": str, "vsx_provenance": str, "halo_class": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
    clean_df = pd.read_csv(CLEAN_CSV, dtype={"source_id": str, "vsx_name": str, "vsx_type": str, "vsx_provenance": str, "halo_class": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
    p1 = json.loads(P1_JSON.read_text(encoding="utf-8"))
    p2 = json.loads(P2_JSON.read_text(encoding="utf-8"))
    make_fig1(p2)
    make_fig2(clean_df)
    make_fig3(clean_df)
    make_fig4(full_df, p2)
    write_report(p1, p2)
    print("Generated 4 figures and reports/c018_final_report.md OK.")


if __name__ == "__main__":
    main()
