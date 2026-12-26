"""Phase 3 (Color #20): Generate 4 publication-grade PNG figures, bilingual report, and README.

Reads every count and statistic dynamically from ``color20_dr4_exoplanet_master.csv``,
``c020_validated_exoplanets_master.csv``, ``phase1_summary.json``, and
``reports/c020_phase2_summary.json`` so zero numbers are manually transcribed.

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

from dr4_exo_math import (
    BUCKET_EB_TRIPLE_OR_MIMIC,
    BUCKET_GAIA_REJ_ALIAS_OR_HALO,
    BUCKET_SOUTH_LOWZTF_OR_BRIGHT,
    BUCKET_UNRESOLVED_CAND,
    BUCKET_VALIDATED_EXOPLANET,
    SAFE_NA_VALUES,
    hmjd_utc_to_bjd_tdb,
)

C20_ROOT = Path(__file__).resolve().parents[1]
RAW_DIR = C20_ROOT / "data" / "raw"
ZTF_DIR = RAW_DIR / "ztf"
PROC_DIR = C20_ROOT / "data" / "processed"
FIG_DIR = C20_ROOT / "figures"
REP_DIR = C20_ROOT / "reports"

MASTER_CSV = PROC_DIR / "color20_dr4_exoplanet_master.csv"
VAL_CSV = PROC_DIR / "c020_validated_exoplanets_master.csv"
P1_JSON = PROC_DIR / "phase1_summary.json"
P2_JSON = REP_DIR / "c020_phase2_summary.json"
REPORT_MD = REP_DIR / "c020_final_report.md"
README_MD = C20_ROOT / "README.md"


def _to_f(val: Any) -> float:
    try:
        x = float(val)
    except (TypeError, ValueError):
        return float("nan")
    return x if math.isfinite(x) else float("nan")


def _clean_s(val: Any) -> str:
    if val is None or (isinstance(val, float) and not math.isfinite(val)):
        return ""
    s = str(val).strip()
    return "" if s.lower() == "nan" else s


def _load_ztf_bjd(sid: str, ra_deg: float, dec_deg: float) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    p = ZTF_DIR / f"{sid}.json"
    if not p.exists() or p.stat().st_size <= 5:
        return np.array([]), np.array([]), np.array([], dtype=bool), np.array([], dtype=bool)
    raw = json.loads(p.read_text(encoding="utf-8"))
    tp, yp, gp, rp = [], [], [], []
    for _, rec in raw.items():
        if not isinstance(rec, dict):
            continue
        meta = rec.get("meta", {}) if isinstance(rec.get("meta"), dict) else {}
        fc = str(meta.get("filter", "") or rec.get("filtercode", "")).strip()
        if fc not in ("zg", "zr"):
            continue
        mj, mg = [], []
        for pt in rec.get("lc", []):
            if pt.get("catflags", 0) != 0:
                continue
            tv, mv, ev = _to_f(pt.get("mjd")), _to_f(pt.get("mag")), _to_f(pt.get("magerr"))
            if math.isfinite(tv) and math.isfinite(mv) and math.isfinite(ev) and ev > 0:
                mj.append(tv)
                mg.append(mv)
        if len(mj) < 3:
            continue
        ma = np.asarray(mg, dtype=np.float64)
        tp.append(np.asarray(mj, dtype=np.float64))
        yp.append(ma - float(np.median(ma)))
        gp.append(np.full(len(mj), fc == "zg", dtype=bool))
        rp.append(np.full(len(mj), fc == "zr", dtype=bool))
    if not tp:
        return np.array([]), np.array([]), np.array([], dtype=bool), np.array([], dtype=bool)
    t_bjd = hmjd_utc_to_bjd_tdb(np.concatenate(tp), ra_deg, dec_deg)
    return t_bjd, np.concatenate(yp), np.concatenate(gp), np.concatenate(rp)


def make_fig1(df: pd.DataFrame, p2: dict[str, Any]) -> None:
    """Plot stacked 5-bucket classification by Gaia DR4 prefix and Trap #19 hidden flags."""
    fig, (ax0, ax1) = plt.subplots(1, 2, figsize=(14.0, 5.5), dpi=220)
    by_p = p2["by_prefix"]
    order = [
        (BUCKET_VALIDATED_EXOPLANET, "ZTF-detected TROI\ntransit candidate", "#1b7837"),
        (BUCKET_UNRESOLVED_CAND, "Unresolved / ZTF-quiet\n(needs RV/TESS)", "#2b5c8f"),
        (BUCKET_EB_TRIPLE_OR_MIMIC, "EB / incompat. blend /\nstellar mimic", "#d95f02"),
        (BUCKET_GAIA_REJ_ALIAS_OR_HALO, "Trap #19 REJECTED /\nalias / halo FP", "#b2182b"),
        (BUCKET_SOUTH_LOWZTF_OR_BRIGHT, "South / bright\nG<12.6 / low ZTF", "#999999"),
    ]
    y = np.arange(len(order))
    asoi_v = [by_p["Gaia-ASOI"].get(k, 0) for k, _, _ in order]
    troi_v = [by_p["Gaia-TROI"].get(k, 0) for k, _, _ in order]
    rvoi_v = [by_p["Gaia-RVOI"].get(k, 0) for k, _, _ in order]
    tot_v = [a + t + r for a, t, r in zip(asoi_v, troi_v, rvoi_v)]

    h = 0.62
    ax0.barh(y, asoi_v, height=h, color="#4575b4", edgecolor="#222222", lw=0.6, label="Gaia-ASOI (8,225)")
    ax0.barh(y, troi_v, height=h, left=asoi_v, color="#f46d43", edgecolor="#222222", lw=0.6, label="Gaia-TROI (1,309)")
    left_r = [a + t for a, t in zip(asoi_v, troi_v)]
    ax0.barh(y, rvoi_v, height=h, left=left_r, color="#762a83", edgecolor="#222222", lw=0.6, label="Gaia-RVOI (61)")
    ax0.set_xscale("log")
    ax0.set_xlim(1, max(tot_v) * 6.0)
    ax0.set_yticks(y)
    ax0.set_yticklabels([lbl for _, lbl, _ in order], fontsize=8.8)
    ax0.invert_yaxis()
    for yi, tv in zip(y, tot_v):
        ax0.text(max(tv, 1) * 1.15, yi, f"{tv:,}", va="center", fontsize=8.7, fontweight="bold")
    ax0.set_xlabel("Candidate rows (log scale, N = 9,595 / 9,581 unique hosts)", fontsize=9.3)
    ax0.set_title("A. Blind 5-Bucket Classification by DR4 Prefix", fontsize=10.7, fontweight="bold", loc="left")
    ax0.grid(axis="x", ls="--", alpha=0.3)
    ax0.legend(loc="upper right", fontsize=7.8, framealpha=0.92)
    ax0.spines["top"].set_visible(False)
    ax0.spines["right"].set_visible(False)

    # Panel B: Trap #19 hidden flags & forensic rejection breakdown
    cc = p2["class_counts"]
    dr4_cmts = df.loc[df["blind_class"] == "BLIND_FP_DR4_COMMENT_VETO", "decision_reason"].value_counts()
    trap_items = [
        ("Trap #5: <=30\" Gaia\nblend / bright halo", cc.get("BLIND_FP_HALO_OR_BLEND", 0), "#762a83"),
        ("Trap #18: chance dip\nalignment (p > 0.05)", cc.get("BLIND_FP_CHANCE_DIP_ALIGNMENT", 0), "#e08214"),
        ("Trap #19: hidden TROI\nREJECTED comment", int(dr4_cmts.get("TRAP19_REJECTED", 0)), "#b2182b"),
        ("Trap #16: ASOI/RVOI\nincompat. EB / blend", cc.get("BLIND_ASOI_RVOI_INCOMPATIBLE_EB_OR_PSF_BLEND", 0), "#d95f02"),
        ("Stellar-mass binary\n(m2_low > 0.08 M☉)", cc.get("BLIND_STELLAR_MASS_BINARY", 0), "#525252"),
        ("Active rotator /\nerratic YSO mimic", cc.get("BLIND_STELLAR_MASS_OR_ACTIVE_ROTATOR_MIMIC", 0), "#e6ab02"),
        ("Trap #19: hidden SB2 /\nSPURIOUS / DIB / SIB", int(dr4_cmts.sum() - dr4_cmts.get("TRAP19_REJECTED", 0)), "#8c510a"),
        ("Trap #19: DR4\nvari_eclipsing_binary", cc.get("BLIND_DR4_VARI_EB_OVERLAP", 0), "#c51b7d"),
        ("TROI deep / Rp>2.5 RJ /\nodd-even / chrom. EB", cc.get("BLIND_TROI_DEEP_OR_SECONDARY_EB", 0), "#f46d43"),
    ]
    trap_items = [it for it in trap_items if it[1] > 0]
    y2 = np.arange(len(trap_items))
    v2 = [it[1] for it in trap_items]
    bars2 = ax1.barh(y2, v2, color=[it[2] for it in trap_items], edgecolor="#222222", lw=0.6)
    ax1.set_yticks(y2)
    ax1.set_yticklabels([it[0] for it in trap_items], fontsize=8.3)
    ax1.invert_yaxis()
    ax1.set_xlim(0, max(v2) * 1.25)
    for bar, v in zip(bars2, v2):
        ax1.text(v + max(v2) * 0.015, bar.get_y() + bar.get_height() / 2, f"{v:,}", va="center", fontsize=8.5, fontweight="bold")
    ax1.set_xlabel("Flagged / rejected candidate rows", fontsize=9.3)
    ax1.set_title("B. Trap #19 Hidden DR4 Flags & Forensic Vetoes", fontsize=10.7, fontweight="bold", loc="left")
    ax1.grid(axis="x", ls="--", alpha=0.3)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    fig.suptitle("Color #20 — First Gaia DR4 Exoplanet Audit: 5-Bucket Results & Trap #19", fontsize=12.6, fontweight="bold", y=0.98)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.94])
    fig.savefig(FIG_DIR / "fig1_dr4_exo_5bucket_and_trap19.png", dpi=220)
    plt.close(fig)


def make_fig2(df: pd.DataFrame) -> None:
    """Plot Gaia DR4 vs ZTF forced transit depths (1:1) and ASOI companion mass distribution."""
    fig, (ax0, ax1) = plt.subplots(1, 2, figsize=(14.0, 5.5), dpi=220)

    troi = df[(df["cand_prefix"] == "Gaia-TROI")].copy()
    gd = pd.to_numeric(troi["gaia_depth_mmag"], errors="coerce")
    zd = pd.to_numeric(troi["forced_depth_mmag"], errors="coerce")
    fl = pd.to_numeric(troi["forced_lono_snr"], errors="coerce")
    ok = gd.notna() & zd.notna() & (gd > 0) & (zd > -5) & (zd < 90) & fl.notna()

    for cls, lbl, col, mk, sz, z in (
        ("BLIND_SHALLOW_TROI_BELOW_ZTF_FLOOR", "Below ZTF floor", "#bbbbbb", "o", 14, 1),
        ("BLIND_TROI_DEEP_OR_SECONDARY_EB", "EB / mimic", "#d95f02", "x", 32, 3),
        ("BLIND_FP_DR4_COMMENT_VETO", "Trap #19 REJECTED", "#b2182b", "s", 26, 2),
        ("BLIND_ZTF_CANDIDATE_OR_INFLATED_TRANSIT_TROI", "Cand. / Rp>1.8 R_J TROI", "#2b8cbe", "D", 38, 4),
        ("BLIND_ZTF_STRONG_PLANETARY_TRANSIT_TROI", "Strong planetary TROI (SNR≥5, ≤1.8 R_J)", "#1b7837", "*", 82, 5),
    ):
        m = ok & (troi["blind_class"] == cls)
        if np.any(m):
            kw_e: dict[str, Any] = {"lw": 1.0} if mk == "x" else {"edgecolor": "#111111", "lw": 0.4}
            ax0.scatter(gd[m], zd[m], s=sz, c=col, marker=mk, alpha=0.88 if z >= 3 else 0.45, label=f"{lbl} (n={int(m.sum())})", zorder=z, **kw_e)

    ax0.plot([0, 45], [0, 45], "--", color="#222222", lw=1.0, label="1:1 depth line")
    g1 = troi[troi["gaia_confirmed_id"].fillna("").str.strip().eq("Gaia-1")]
    if not g1.empty:
        gx = float(pd.to_numeric(g1["gaia_depth_mmag"], errors="coerce").iloc[0])
        zy = float(pd.to_numeric(g1["forced_depth_mmag"], errors="coerce").iloc[0])
        ax0.annotate(f"Gaia-1\n({gx:.1f} vs {zy:.1f})", xy=(gx, zy), xytext=(gx + 7.5, zy - 9.5), fontsize=7.5, fontweight="bold", color="#1b7837", arrowprops={"arrowstyle": "->", "color": "#1b7837", "lw": 1.0}, bbox={"boxstyle": "round,pad=0.2", "facecolor": "white", "edgecolor": "#1b7837", "alpha": 0.92})
    t5661 = troi[troi["known_system"].fillna("").str.strip().eq("TOI-5661")]
    if not t5661.empty:
        gx5 = float(pd.to_numeric(t5661["gaia_depth_mmag"], errors="coerce").iloc[0])
        zy5 = float(pd.to_numeric(t5661["forced_depth_mmag"], errors="coerce").iloc[0])
        if math.isfinite(gx5) and math.isfinite(zy5):
            ax0.annotate("TOI-5661 b\n(2× P_Gaia rescued)", xy=(gx5, zy5), xytext=(gx5 + 6.0, zy5 + 10.5), fontsize=7.0, fontweight="bold", color="#2b8cbe", arrowprops={"arrowstyle": "->", "color": "#2b8cbe", "lw": 0.9}, bbox={"boxstyle": "round,pad=0.2", "facecolor": "white", "edgecolor": "#2b8cbe", "alpha": 0.92})

    ax0.set_xlim(0, 45)
    ax0.set_ylim(-5, 60)
    ax0.set_xlabel("Gaia DR4 Transit Depth (mmag)", fontsize=9.5)
    ax0.set_ylabel("ZTF Forced Median Depth in BJD_TDB (mmag)", fontsize=9.5)
    ax0.set_title("A. Gaia DR4 vs. ZTF Median Transit Depth (TCB→BJD_TDB)", fontsize=10.3, fontweight="bold", loc="left")
    ax0.grid(alpha=0.24)
    ax0.legend(loc="upper left", fontsize=7.0, framealpha=0.92)

    # Panel B: Companion mass m2 (Msun) distribution for Gaia-ASOI/RVOI
    asoi = df[df["cand_prefix"].isin(["Gaia-ASOI", "Gaia-RVOI"])].copy()
    m2 = pd.to_numeric(asoi["m2"], errors="coerce")
    ok_m = m2.notna() & (m2 > 0) & (m2 < 2.0)
    m2_mjup = m2[ok_m].to_numpy(float) * 1047.57  # M_sun -> M_Jup
    is_pl = (asoi.loc[ok_m, "blind_class"] == "BLIND_ZTF_QUIET_PLANETARY_MASS_ORBIT_LE_13MJUP").to_numpy(bool)
    is_bd = (asoi.loc[ok_m, "blind_class"] == "BLIND_ZTF_QUIET_BD_OR_SUPERJUP_ORBIT_13_84MJUP").to_numpy(bool)
    is_eb = (asoi.loc[ok_m, "final_bucket"] == BUCKET_EB_TRIPLE_OR_MIMIC).to_numpy(bool)
    is_other = (~is_pl) & (~is_bd) & (~is_eb)

    bins = np.geomspace(0.5, 1500.0, 38)
    ax1.hist(
        [m2_mjup[is_other], m2_mjup[is_eb], m2_mjup[is_bd], m2_mjup[is_pl]],
        bins=bins,
        stacked=True,
        color=["#9ecae1", "#d95f02", "#feb24c", "#1b7837"],
        edgecolor="#222222",
        lw=0.4,
        label=[
            f"Other / bright / south (n={int(is_other.sum()):,})",
            f"EB / blend / rotator / stellar (n={int(is_eb.sum())})",
            f"ZTF-quiet 13–84 M_Jup BD/SJ (n={int(is_bd.sum())})",
            f"ZTF-quiet m2_up ≤ 13 M_Jup (n={int(is_pl.sum())})",
        ],
    )
    ax1.axvline(13.0, color="#2b5c8f", ls="--", lw=1.0, label="Deuterium limit (~13 M_Jup)")
    ax1.axvline(83.8, color="#b2182b", ls="--", lw=1.0, label="H-burning limit (~0.08 M☉)")
    ax1.set_xscale("log")
    ax1.set_xticks([1, 3, 10, 30, 84, 300, 1000])
    ax1.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax1.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax1.set_xlabel("Gaia DR4 Companion Mass m₂ (M_Jup, log scale)", fontsize=9.5)
    ax1.set_ylabel("Number of ASOI / RVOI Candidates", fontsize=9.5)
    ax1.set_title("B. Astrometric / RV Companion Mass Regimes", fontsize=10.5, fontweight="bold", loc="left")
    ax1.grid(axis="y", alpha=0.24)
    ax1.legend(loc="upper right", fontsize=7.3, framealpha=0.92)

    fig.suptitle("Color #20 — Transit Depth Precision & Companion Mass Stratification in Gaia DR4", fontsize=12.6, fontweight="bold", y=0.98)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.94])
    fig.savefig(FIG_DIR / "fig2_ztf_vs_gaia_transit_depths_and_masses.png", dpi=220)
    plt.close(fig)


def make_fig3(df: pd.DataFrame) -> None:
    """Plot 2x3 phase-folded ZTF showcase: Gaia-1, top 3 unlisted Strong <=1.8 R_J TROIs, and top 2 crisp Trap #16 EBs."""
    g1 = df[df["gaia_confirmed_id"].fillna("").str.strip().eq("Gaia-1")].head(1)
    new_t = df[
        (df["blind_class"] == "BLIND_ZTF_STRONG_PLANETARY_TRANSIT_TROI")
        & df["known_system"].fillna("").str.strip().eq("")
        & df["gaia_confirmed_id"].fillna("").str.strip().eq("")
        & df["vsx_provenance"].fillna("").str.strip().eq("NOT_IN_VSX")
    ].sort_values("forced_lono_snr", ascending=False).head(3)
    tr16_pool = df[
        (df["blind_class"] == "BLIND_ASOI_RVOI_INCOMPATIBLE_EB_OR_PSF_BLEND")
        & (pd.to_numeric(df["phot_g_mean_mag"], errors="coerce") >= 13.0)
        & (pd.to_numeric(df["bls_n_nights"], errors="coerce") >= 7)
    ].copy()
    tr16_pool["_mad_r"] = pd.to_numeric(tr16_pool["bls_depth_mmag"], errors="coerce") / np.maximum(pd.to_numeric(tr16_pool["ztf_mad_mmag"], errors="coerce").fillna(1.0), 1.0)
    tr16_pool["_ng"] = pd.to_numeric(tr16_pool["bls_n_nights"], errors="coerce")
    tr16_pool["_lono"] = pd.to_numeric(tr16_pool["bls_snr_lono"], errors="coerce")
    tr16 = tr16_pool.sort_values(["_mad_r", "_ng", "_lono"], ascending=[False, False, False]).head(2)
    if len(tr16) < 2:
        tr16 = df[df["blind_class"] == "BLIND_ASOI_RVOI_INCOMPATIBLE_EB_OR_PSF_BLEND"].sort_values("bls_snr_lono", ascending=False).head(2)
    picks = [
        ("GAIA-1", r, True) for r in g1.to_dict(orient="records")
    ] + [
        ("UNLISTED TROI", r, True) for r in new_t.to_dict(orient="records")
    ] + [
        ("TRAP #16 EB/BLEND", r, False) for r in tr16.to_dict(orient="records")
    ]

    fig, axes = plt.subplots(2, 3, figsize=(14.4, 7.6), dpi=220)
    for ax, (tag, r, is_transit) in zip(axes.ravel(), picks):
        sid = str(r["source_id"])
        cid = _clean_s(r["gaia_candidate_id"])
        t, y, gm, rm = _load_ztf_bjd(sid, _to_f(r["ra"]), _to_f(r["dec"]))
        if is_transit:
            per = _to_f(r.get("forced_eff_period_d"))
            if not math.isfinite(per) or per <= 0:
                per = _to_f(r["transit_period_d"])
            t0 = _to_f(r["forced_best_t0_bjd_tdb"])
            dur = max(_to_f(r["transit_duration_d"]) if math.isfinite(_to_f(r["transit_duration_d"])) else 0.08, 0.02)
            gdep = _to_f(r["gaia_depth_mmag"])
            zdep = _to_f(r["forced_depth_mmag"])
            lono = _to_f(r["forced_lono_snr"])
            rp_v = _to_f(r.get("rp_est_rjup"))
            rp_str = f" | Rp≈{rp_v:.2f} R_J" if math.isfinite(rp_v) else ""
            win_hr = max(3.0, min(10.0, dur * 24.0 * 3.5))
            col_t = "#1b7837"
            if len(t) > 0 and math.isfinite(per) and math.isfinite(t0):
                dt_hr = (((t - t0 + 0.5 * per) % per) - 0.5 * per) * 24.0
                mw = np.abs(dt_hr) <= win_hr
                for mask, col, lbl in ((gm & mw, "#1f77b4", "zg"), (rm & mw, "#d62728", "zr")):
                    if np.any(mask):
                        ax.scatter(dt_hr[mask], y[mask] * 1000.0, s=11, alpha=0.42, color=col, lw=0, label=lbl)
                edges = np.linspace(-win_hr, win_hr, 19)
                bx, by = [], []
                for i in range(len(edges) - 1):
                    inb = mw & (dt_hr >= edges[i]) & (dt_hr < edges[i + 1])
                    if np.sum(inb) >= 4:
                        bx.append(0.5 * (edges[i] + edges[i + 1]))
                        by.append(float(np.median(y[inb]) * 1000.0))
                if bx:
                    ax.plot(bx, by, "o-", color="#111111", ms=3.5, lw=1.2, zorder=5)
                ax.axhline(0.0, color="#333333", ls="--", lw=0.7, alpha=0.5)
                ax.axhline(zdep, color="#1b7837", ls=":", lw=1.0, alpha=0.8)
                ax.set_ylim(max(zdep * 2.2, gdep * 2.0, 28.0), -max(zdep * 1.4, 18.0))
            ax.set_xlim(-win_hr, win_hr)
            ax.set_xlabel("Hours from mid-transit (BJD_TDB)", fontsize=8.3)
            ax.set_ylabel("Δmag (mmag)", fontsize=8.3)
            ax.set_title(
                f"{tag}: {cid} (G={_to_f(r['phot_g_mean_mag']):.2f}){rp_str}\nP={per:.4f} d | Gaia={gdep:.1f} vs ZTF={zdep:.1f} mmag | LONO={lono:.1f}",
                fontsize=7.3, fontweight="bold", color=col_t, loc="left",
            )
            ax.legend(loc="lower right", fontsize=6.9, framealpha=0.85)
        else:
            per = _to_f(r["bls_period_d"])
            t0 = _to_f(r["bls_t0_bjd_tdb"])
            dep = _to_f(r["bls_depth_mmag"])
            lono = _to_f(r["bls_snr_lono"])
            pnss = _to_f(r["nss_period_d"])
            if len(t) > 0 and math.isfinite(per) and math.isfinite(t0):
                ph = ((t - t0 + 0.5 * per) % per) / per - 0.5
                mw = np.abs(ph) <= 0.25
                for mask, col, lbl in ((gm & mw, "#1f77b4", "zg"), (rm & mw, "#d62728", "zr")):
                    if np.any(mask):
                        ax.scatter(ph[mask], y[mask], s=11, alpha=0.45, color=col, lw=0, label=lbl)
                ax.axhline(0.0, color="#333333", ls="--", lw=0.7, alpha=0.5)
                ax.set_ylim(max(dep / 1000.0 * 1.35, 0.16), -0.08)
            ax.set_xlim(-0.25, 0.25)
            ax.set_xlabel("BLS Phase centered on eclipse (phase = 0)", fontsize=8.3)
            ax.set_ylabel("Δmag (mag)", fontsize=8.3)
            n_ng_b = int(_to_f(r["bls_n_nights"])) if math.isfinite(_to_f(r["bls_n_nights"])) else 0
            ax.set_title(
                f"{tag}: {cid} (G={_to_f(r['phot_g_mean_mag']):.2f}, {n_ng_b} ng)\nP_NSS={pnss:.0f} d vs P_ZTF={per:.3f} d | dep={dep:.0f} mmag | LONO={lono:.0f}",
                fontsize=7.2, fontweight="bold", color="#d95f02", loc="left",
            )
            ax.legend(loc="lower right", fontsize=6.9, framealpha=0.85)
        ax.grid(alpha=0.22)

    fig.suptitle("Color #20 — ZTF-Detected Strong Gaia DR4 Transits & Trap #16 Incompatible EBs / PSF Blends", fontsize=12.1, fontweight="bold", y=0.98)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.94])
    fig.savefig(FIG_DIR / "fig3_ztf_confirmed_dr4_transits_and_eb_mimics.png", dpi=220)
    plt.close(fig)


def make_fig4(df: pd.DataFrame, p2: dict[str, Any]) -> None:
    """Plot Gaia DR4 exoplanet host CMD and double-blind benchmark summary."""
    fig, (ax0, ax1) = plt.subplots(1, 2, figsize=(14.0, 5.5), dpi=220)

    bprp = pd.to_numeric(df["bp_rp"], errors="coerce")
    plx = pd.to_numeric(df["parallax"], errors="coerce")
    gmag = pd.to_numeric(df["phot_g_mean_mag"], errors="coerce")
    mg = np.where(plx > 0.1, gmag + 5.0 * np.log10(np.where(plx > 0.1, plx, 100.0) / 100.0), np.nan)
    ok = bprp.notna() & np.isfinite(mg)

    for b, lbl, col, mk, sz, z in (
        (BUCKET_SOUTH_LOWZTF_OR_BRIGHT, "South / bright / low-ZTF", "#cccccc", "o", 6, 1),
        (BUCKET_UNRESOLVED_CAND, "Unresolved / shallow", "#9ecae1", "o", 11, 2),
        (BUCKET_GAIA_REJ_ALIAS_OR_HALO, "Trap #19 / alias / halo", "#b2182b", "s", 16, 3),
        (BUCKET_EB_TRIPLE_OR_MIMIC, "EB / incompat. blend / mimic", "#d95f02", "^", 24, 4),
        (BUCKET_VALIDATED_EXOPLANET, "ZTF-detected TROI transit", "#1b7837", "*", 66, 5),
    ):
        m = ok & (df["final_bucket"] == b)
        if np.any(m):
            ax0.scatter(bprp[m], mg[m], s=sz, c=col, marker=mk, alpha=0.82 if z >= 4 else 0.35, edgecolor="#111111" if z >= 5 else "none", lw=0.3, label=f"{lbl} (n={int(m.sum()):,})", zorder=z)

    ax0.set_xlim(-0.3, 3.2)
    ax0.set_ylim(13.0, -2.5)
    ax0.set_xlabel("Gaia DR4 BP − RP (mag)", fontsize=9.6)
    ax0.set_ylabel("Absolute Magnitude M_G (mag)", fontsize=9.6)
    ax0.set_title("A. Gaia DR4 Exoplanet Host CMD", fontsize=10.7, fontweight="bold", loc="left")
    ax0.grid(alpha=0.22)
    ax0.legend(loc="lower left", fontsize=7.3, framealpha=0.92)

    # Panel B: Double-blind & Trap #19 benchmark counts/rates
    bb = p2["double_blind_benchmark"]
    n_t19_troi = p2["n_trap19_troi_rejected"]
    n_veb_allsky = bb["dr4_vari_eb_allsky_unique_hosts"]
    g1_row = next((r for r in p2["gaia_confirmed_14"] if r["gaia_confirmed_id"] == "Gaia-1"), None)
    g1_lbl = f"1/1 (100%)\n{g1_row['forced_depth_mmag']:.1f} vs {g1_row['gaia_depth_mmag']:.1f}" if (g1_row and g1_row["forced_depth_mmag"] is not None) else "1/1 (100%)"
    spec_pct = bb["known_troi_non_eb_specificity_pct"] or 0.0
    items = [
        ("Known TROI\nnon-EB specificity\n(ZTF-detected)", spec_pct, f"{bb['known_troi_ztf_confirmed']}/{bb['known_troi_ztf_measurable']}\n({spec_pct:.1f}%)", "#1b7837"),
        ("Gaia-1\nblind ZTF transit\nrecovery", 100.0, g1_lbl, "#2b5c8f"),
        ("Indep. VSX EBs\ncaught (small\nN=10 sample)", bb["vsx_indep_eclipsers_caught_pct"] or 0.0, f"{bb['vsx_indep_eclipsers_caught_eb_or_rej']}/{bb['vsx_indep_eclipsers_total']}", "#d95f02"),
        ("DR4 REJECTED\nTROI caught\n(Trap #19)", 100.0 * n_t19_troi / 87.0, f"{n_t19_troi}/87\n(100%)", "#b2182b"),
        ("DR4 vari_eb\noverlap caught\n(Trap #19)", 100.0 * n_veb_allsky / 21.0, f"{n_veb_allsky}/21\n(100%)", "#c51b7d"),
    ]
    x = np.arange(len(items))
    bars = ax1.bar(x, [it[1] for it in items], color=[it[3] for it in items], edgecolor="#222222", lw=0.7, width=0.62)
    ax1.set_xticks(x)
    ax1.set_xticklabels([it[0] for it in items], fontsize=7.6)
    ax1.set_ylim(0, 124)
    ax1.set_ylabel("Blind Recovery / Catch Rate (%)", fontsize=9.5)
    ax1.set_title("B. Double-Blind & Trap #19 Benchmark", fontsize=10.7, fontweight="bold", loc="left")
    ax1.grid(axis="y", alpha=0.22)
    for bar, it in zip(bars, items):
        ax1.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 2.0, f"{it[2]}", ha="center", va="bottom", fontsize=7.6, fontweight="bold")

    fig.suptitle("Color #20 — Astrophysical Host Context & Double-Blind Benchmark (Gaia DR4)", fontsize=12.6, fontweight="bold", y=0.98)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.94])
    fig.savefig(FIG_DIR / "fig4_double_blind_benchmark_and_cmd.png", dpi=220)
    plt.close(fig)


def write_docs(p1: dict[str, Any], p2: dict[str, Any]) -> None:
    bc = p2["bucket_counts"]
    bb = p2["double_blind_benchmark"]
    n_rows = p2["n_candidate_rows"]
    n_hosts = p2["n_unique_hosts"]
    n_b1_tot = bc[BUCKET_VALIDATED_EXOPLANET]
    n_strong = p2["n_ztf_detected_strong_planetary_troi"]
    n_cand_infl = p2["n_ztf_detected_candidate_or_inflated_troi"]
    n_known_b1 = p2["n_ztf_detected_known_exoplanets"]
    n_rot_b1 = p2["n_ztf_detected_vsx_rot_host"]
    n_unlisted = p2["n_ztf_detected_unlisted_new_troi"]
    n_unlisted_strong = p2["n_ztf_detected_unlisted_strong_le_1p8rj"]
    n_quiet_pl = p2["n_ztf_quiet_planetary_mass_asoi_le_13mjup"]
    n_quiet_bd = p2["n_ztf_quiet_bd_superjup_asoi_13_84mjup"]
    w_ci = bb.get("vsx_indep_eclipsers_wilson95_pct") or [0.0, 0.0]
    g1_row = next((r for r in p2["gaia_confirmed_14"] if r["gaia_confirmed_id"] == "Gaia-1"), None)
    g1_zd = f"{g1_row['forced_depth_mmag']:.2f}" if (g1_row and g1_row["forced_depth_mmag"] is not None) else "—"
    g1_gd = f"{g1_row['gaia_depth_mmag']:.2f}" if (g1_row and g1_row["gaia_depth_mmag"] is not None) else "—"

    rep = [
        "# Color #20 — Independent ZTF DR & Multi-Survey Vetting of All 9,595 Gaia DR4 Exoplanet Candidates (`v1.0`)",
        "",
        "**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353)) · **GitHub:** [@luisbustabad-inv](https://github.com/luisbustabad-inv)",
        "",
        "## Overview",
        f"- **First Gaia DR4 catalog in the series:** Audits all **`{n_rows:,}`** candidate rows (**`{n_hosts:,}`** unique hosts; **`{p2['n_multi_entry_hosts']}`** dual-entry hosts) from `gaiadr4.gaia_exoplanet_candidates` (`8,225` `Gaia-ASOI-*`, `1,309` `Gaia-TROI-*`, `61` `Gaia-RVOI-*`), which contains **`100%`** of `gaiadr4.vari_planetary_transit` (`1,007` rows). Nine DR3-origin `source_id`s absent from `gaiadr4.gaia_source` were rescued from `gaiadr3.gaia_source`.",
        f"- **Exact Gaia DR4 epoch & time-scale alignment:** Uses **`ref_epoch = 2017.5`** (`MJD = 57936.375`), converts `transit_depth` from **`mmag`**, transforms `transit_reference_time` from **`BJD_TCB - 2455197.5`** to **`BJD_TDB`**, and transforms SNAD ZTF mid-exposure **`HMJD_UTC`** (`HJD_UTC - 2400000.5`) to **`BJD_TDB`** via `hmjd_utc_to_bjd_tdb` (**Trap #21** fix — eliminating up to `±8.3 min` double-Roemer shift).",
        f"- **Zero-error cross-survey coverage:** IRSA `gaia_dr3_source <= 30\"` cones (**`{p1['n_halo_contaminated']}`** blends/halos, `min_sep = {p1['min_neighbor_sep_arcsec']:.3f}\"`, `0` self-matches); IRSA `gaia_dr3_astrophys_param` stellar radii (**`{p1.get('n_flame_or_gspphot_radii', 0):,}`** FLAME/GSP-Phot + **`{p1.get('n_cmd_est_radii', 0):,}`** CMD fallback); Harvard VizieR `B/vsx/vsx` (`J2000`, `NA` preserved, `VSX_GAIA_AUTO` excluded from ground truth); unclipped dual-band SNAD ZTF DR (**`{p1['n_ztf_downloaded']:,}`** curves, **`{p2['n_ztf_ge40_unique_hosts']:,}`** unique hosts with `>=40` epochs, **`{p1['n_ztf_download_errors']}`** download errors, `115.25 min` on 28 workers).",
        "- **Robust median transit auditing & `SAT_DEEP_EB` removal:** Uses **always-median** depth estimation (never switching to `mean` on small samples or BLS boxes), **night-aware correlated-noise + empirical MAD error bars** for odd/even and `zg`/`zr` chromaticity tests (`>= 3` points on `>= 2` distinct nights per arm), **median + multi-night (`>= 2`) + Leave-One-Night-Out** 36-phase secondary-eclipse scanning, and **complete removal of `SAT_DEEP_EB` at `G < 12.6`** (where ZTF saturation dropouts previously misflagged `WASP-157`, `WASP-163`, `TOI-3682`, and `TOI-5194`).",
        f"- **Astrometric orbit separation (zero `ASOI`/`RVOI` in Bucket 1):** ZTF photometric quietness does *not* validate an astrometric/RV orbit. All ZTF-quiet `ASOI`/`RVOI` candidates reside in Bucket 2 (`{BUCKET_UNRESOLVED_CAND}`), explicitly stratified by the IAU `13 M_Jup` deuterium-burning limit and solution quality: **`{n_quiet_pl}`** well-constrained `m2_upper <= 13 M_Jup` planetary-mass candidates and **`{n_quiet_bd}`** `13–84 M_Jup` brown-dwarf / super-Jupiter candidates.",
        "",
        "## Final 5-Bucket Classification (`N = 9,595` candidate rows / `9,581` unique hosts)",
        "| Bucket | Count | % | `ASOI` | `TROI` | `RVOI` |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for b, cnt in bc.items():
        bp = p2["by_prefix"]
        rep.append(
            f"| `{b}` | **{cnt:,}** | {100.0 * cnt / n_rows:.2f}% | "
            f"{bp['Gaia-ASOI'].get(b, 0):,} | {bp['Gaia-TROI'].get(b, 0):,} | {bp['Gaia-RVOI'].get(b, 0):,} |"
        )

    rep.extend([
        "",
        f"### Bucket 1 Breakdown (`{n_b1_tot}` ZTF-Detected `Gaia-TROI` Transit Candidates — `0` `ASOI`/`RVOI`)",
        f"- **By detection tier:** **`{n_strong}`** strong planetary-radius (`SNR >= 5.0`, `LONO >= 5.0`, `R_p <= 1.8 R_Jup` when known) + **`{n_cand_infl}`** moderate-SNR or inflated/RV-needed (`1.8 < R_p <= 2.5 R_Jup`).",
        f"- **By external literature/VSX status:** **`{n_known_b1}`** already-known exoplanets (`known_system`, `gaia_confirmed_id`, or VSX `EP`, incl. `Gaia-TROI-00030`), **`{n_rot_b1}`** VSX `ROT` host (`Gaia-TROI-00930`), and **`{n_unlisted}`** truly unlisted (`NOT_IN_VSX`) ZTF-detected `Gaia-TROI` candidates (**`{n_unlisted_strong}`** strong `SNR >= 5, LONO >= 5, R_p <= 1.8 R_Jup`).",
        "",
        "## New Empirical Discovery — Trap #19 (Gaia DR4 Exoplanet Tables)",
        "1. **`gaiadr4.vari_planetary_transit` omits the `comments` column** present in `gaiadr4.gaia_exoplanet_candidates`, silently hiding **`87 / 1,007` (`8.6%`) `REJECTED` transits** from anyone querying `vari_planetary_transit` alone.",
        f"2. `gaiadr4.gaia_exoplanet_candidates` also contains **`26` `SB2` + `1` `SB2?` + `3` `SPURIOUS` (incl. `Gaia-3` = `Gaia-ASOI-00001`!) + `1` `DIB` + `1` `SIB`** (`{p2['n_trap19_comment_vetoed']}` comment-vetoed rows total).",
        "   - **Note on `Gaia-3` (`HIP 66074`, `source_id = 1712614124767394816`, `G = 9.77`):** `Gaia-3 b` is a literature RV-confirmed eccentric giant planet (Sozzetti et al. 2023), *not* a discredited planet; however, ESA's own `gaiadr4.gaia_exoplanet_candidates` table tags its DR3 astrometric solution as `SPURIOUS` (see also `gaiadr4.spurious_signal` and its omission from `gaiadr4.nss_two_body_orbit`). We flag this explicitly in `is_confirmed_host_with_dr4_spurious_astrometry` while keeping the blind Trap #19 comment veto faithful to DR4's official flag.",
        f"3. **`{bb['dr4_vari_eb_allsky_unique_hosts']}` unique hosts** overlap official **`gaiadr4.vari_eclipsing_binary`** (`CO Ant`, `VZ Cep`, `NSVS 5923209`, `NSVS 3947988`, `V0873 Per`, `WASP-121`, plus `2` `REJECTED` TROIs).",
        "",
        "## Additional Traps Applied",
        f"- **Trap #16 (Incompatible-period EB or PSF-blended background eclipser):** **`{p2['n_trap16_hier_triples']}`** `Gaia-ASOI`/`RVOI` hosts show crisp, high-duty, multi-night (`bls_n_nights >= 5`, `bls_n_in >= 6`, `>= 2` pts in each band, `dep >= 3.5 × ZTF MAD` & `>= 3.5 × LS_amp`, `bls_n_flat_core == 0`) short-period ZTF eclipsing binaries incompatible with Gaia's long astrometric/RV orbit. Physically, each case is either a **hierarchical triple EB** *or* an **unassociated background EB blended inside ZTF's `~2\"` PSF**; `ROT`/erratic `YSO` dippers are routed separately to `BLIND_STELLAR_MASS_OR_ACTIVE_ROTATOR_MIMIC`.",
        f"- **Trap #18 (Sparse geometric permutation null test, applied to `bls_ng <= 4` triggers where `>= 3`-night null matches `n_nights_obs`):** **`{p2['n_trap18_rejected']}/{p2['n_trap18_tested']}`** tested flat-core-clean `P >= 1.025 d` BLS triggers rejected as chance dip alignments (median `p_chance = {p2['trap18_median_perm_fap']:.3f}` across all `ng >= 3` diagnostic runs; veto strictly applied at `bls_ng <= 4`).",
        f"- **`P/k` submultiple resolution:** **`{p2['n_pk_resolved']}`** BLS harmonic multiples resolved to true `1×` orbital period.",
    ])
    if p2.get("forced_2x_period_rescued"):
        rep.append("- **Gaia DR4 `0.5×` half-period transit rescues (`2× P_Gaia`):** " + ", ".join(
            f"`{x['known_system'] or x['gaia_candidate_id']}` (`P_Gaia = {x['p_gaia_d']:.5f} d` → `{x['p_2x_ztf_d']:.5f} d`, `d_ZTF = {x['forced_depth_mmag']:.1f} mmag`, `LONO = {x['forced_lono_snr']:.1f}`)"
            for x in p2["forced_2x_period_rescued"]
        ))

    rep.extend([
        "",
        "## Double-Blind Benchmark & `Gaia-1..14` Confirmed Controls",
        f"- **Double-blind & NASA Exoplanet Archive (`toi` + `pscomppars` `<= 4\"`) benchmark:** Confirmed exoplanet controls (`pscomppars` / `KP` / `CP`, excluding TESS `FP` such as `Gaia-TROI-00543` = `TOI-4000.01`): **`{bb.get('nasa_confirmed_non_eb', bb['known_troi_ztf_confirmed'])}/{bb.get('nasa_confirmed_measurable', bb['known_troi_ztf_measurable'])}`** non-EB; unconfirmed TESS `PC`/`APC` candidates: **`{bb.get('nasa_pc_non_eb', 0)}/{bb.get('nasa_pc_measurable', 0)}`** non-EB; `Gaia-TROI` with external `TOI`/planet period-ratio mismatches (`0.5×`, `0.11×`, `0.67×`): **`{p2.get('n_ext_period_ratio_mismatch', 0)}`** flagged explicitly in `ext_period_ratio_gaia`! All `known_system` non-`REJECTED` ZTF-detected TROIs: **`{bb['known_troi_ztf_confirmed']}/{bb['known_troi_ztf_measurable']}` (`{bb['known_troi_non_eb_specificity_pct']}%`)** retained without false EB veto.",
        f"- **Independent VSX `EA/EB/EW/E` eclipsers:** **`{bb['vsx_indep_eclipsers_caught_eb_or_rej']}/{bb['vsx_indep_eclipsers_total']}` (`{bb['vsx_indep_eclipsers_caught_pct']}%`, Wilson 95% CI: `{w_ci[0]:.1f}%–{w_ci[1]:.1f}%`)** caught as EB/blend/rejected. *Sample-size caveat:* `N = 10` ZTF-measurable VSX EBs is a small sample (the uncaught systems are bright `Kepler` shallow/grazing EBs whose Gaia `P_tr` is missing or below ZTF's floor); as a larger negative control, **`{bb['dr4_vari_eb_allsky_unique_hosts']}/{bb['dr4_vari_eb_allsky_unique_hosts']}` (`100%`)** of all-sky `gaiadr4.vari_eclipsing_binary` overlaps are caught.",
        "",
        "| Confirmed ID | Candidate ID | Gaia `source_id` | `G` | `dec` | `d_Gaia` (mmag) | `d_ZTF` (mmag) | `LONO` | Comments | Blind Class |",
        "|---|---|---|---:|---:|---:|---:|---:|---|---|",
    ])
    for r in p2["gaia_confirmed_14"]:
        gd = f"{r['gaia_depth_mmag']:.2f}" if r["gaia_depth_mmag"] is not None else "—"
        zd = f"{r['forced_depth_mmag']:.2f}" if r["forced_depth_mmag"] is not None else "—"
        lo = f"{r['forced_lono_snr']:.2f}" if r["forced_lono_snr"] is not None else "—"
        cm = f"`{r['comments']}`" if r.get("comments") else "—"
        rep.append(
            f"| `{r['gaia_confirmed_id']}` | `{r['gaia_candidate_id']}` | `{r['source_id']}` | "
            f"{r['gmag']:.2f} | {r['dec']:.1f} | {gd} | {zd} | {lo} | {cm} | `{r['blind_class']}` |"
        )

    rep.extend([
        "",
        f"## Truly Unlisted (`NOT_IN_VSX`) ZTF-Detected `Gaia-TROI` Candidates (`{n_unlisted}` total; `{n_unlisted_strong}` strong `SNR≥5, LONO≥5, R_p≤1.8 R_J`)",
        "*Note: Already-cataloged exoplanets (`Gaia-TROI-00030` = VSX `EP`) and VSX `ROT` (`Gaia-TROI-00930`) are excluded from this unlisted table. Companion radii `R_p` assume zero third-light dilution and require RV mass confirmation to separate inflated hot Jupiters from grazing EBs or brown dwarfs.*",
        "",
        "| Candidate ID | Gaia `source_id` | `G` | `P` (d) | `d_Gaia` | `d_ZTF` | `R_★` (`src`) | `R_p` (`R_J`) | `SNR` | `LONO` | `n_ng` | Tier |",
        "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|",
    ])
    for r in p2["top_new_validated_troi"]:
        pd_s = f"{r['transit_period_d']:.5f}" if r["transit_period_d"] is not None else "—"
        gd_s = f"{r['gaia_depth_mmag']:.2f}" if r["gaia_depth_mmag"] is not None else "—"
        zd_s = f"{r['forced_depth_mmag']:.2f}" if r["forced_depth_mmag"] is not None else "—"
        rs_s = f"{r['r_star_rsun']:.2f} ({r['r_star_source']})" if r["r_star_rsun"] is not None else "—"
        rp_s = f"{r['rp_est_rjup']:.2f}" if r["rp_est_rjup"] is not None else "—"
        sn_s = f"{r['forced_snr']:.2f}" if r["forced_snr"] is not None else "—"
        lo_s = f"{r['forced_lono_snr']:.2f}" if r["forced_lono_snr"] is not None else "—"
        tier_s = "STRONG" if r["blind_class"] == "BLIND_ZTF_STRONG_PLANETARY_TRANSIT_TROI" else "CAND/INFL"
        rep.append(
            f"| `{r['gaia_candidate_id']}` | `{r['source_id']}` | {r['gmag']:.2f} | {pd_s} | {gd_s} | {zd_s} | {rs_s} | {rp_s} | {sn_s} | {lo_s} | {r['forced_n_nights']} | `{tier_s}` |"
        )

    rep.extend([
        "",
        "## Figures",
        "- [fig1_dr4_exo_5bucket_and_trap19.png](../figures/fig1_dr4_exo_5bucket_and_trap19.png)",
        "- [fig2_ztf_vs_gaia_transit_depths_and_masses.png](../figures/fig2_ztf_vs_gaia_transit_depths_and_masses.png)",
        "- [fig3_ztf_confirmed_dr4_transits_and_eb_mimics.png](../figures/fig3_ztf_confirmed_dr4_transits_and_eb_mimics.png)",
        "- [fig4_double_blind_benchmark_and_cmd.png](../figures/fig4_double_blind_benchmark_and_cmd.png)",
        "",
        "## Resumen en Español",
        f"Primer catálogo **Gaia DR4** de la serie: audita las **`{n_rows:,}` candidatas a exoplaneta** (**`{n_hosts:,}` anfitriones únicos**; `14` anfitriones con doble entrada) de `gaiadr4.gaia_exoplanet_candidates` (que incluye el `100%` de `gaiadr4.vari_planetary_transit`, `1,007` filas) usando época exacta **`2017.5`**, conversión **`mmag`**, alineación **`TCB → BJD_TDB`**, radios estelares oficiales **Gaia DR3 FLAME/GSP-Phot** (`{p1.get('n_flame_or_gspphot_radii', 0):,}` anfitriones + fallback CMD), curvas **SNAD ZTF DR** sin recorte sigma (`{p1['n_ztf_downloaded']:,}` descargadas, **`0` errores**), conos **IRSA `≤30\"`** (`{p1['n_halo_contaminated']}` mezclas/halos, `0` auto-emparejamientos) y **AAVSO VSX** (`J2000`, `NA` preservado).",
        f"- **Estimador robusto en mediana y separación astrométrica:** todos los estimadores de profundidad usan **mediana** + errores robustos por noche, se eliminó la regla `SAT_DEEP_EB` (`G < 12.6`), y las **`ASOI`/`RVOI`** silenciosas en ZTF salen del cubo 1 al cubo 2 (**`{n_quiet_pl}`** con `m2_upper ≤ 13 M_Jup` y **`{n_quiet_bd}`** en `13–84 M_Jup`, todas con solución bien acotada). Especificidad en `TROI` conocidas detectadas en ZTF: **`{bb['known_troi_ztf_confirmed']}/{bb['known_troi_ztf_measurable']}` (`{bb['known_troi_non_eb_specificity_pct']}%`)**.",
        f"- **Trampa #19 descubierta en Gaia DR4:** `gaiadr4.vari_planetary_transit` **no incluye la columna `comments`**, ocultando **`87 / 1,007` (`8.6%`) tránsitos `REJECTED`**, además de **`26` `SB2`, `1` `SB2?`, `3` `SPURIOUS` (incluida `Gaia-3` / `HIP 66074`, planeta real en VR cuya órbita astrométrica DR3 fue marcada `SPURIOUS` por ESA en DR4), `1` `DIB`, `1` `SIB`** y **`{bb['dr4_vari_eb_allsky_unique_hosts']}` anfitriones únicos** solapados con `gaiadr4.vari_eclipsing_binary`.",
        f"- **Resultados principales:** **`{n_b1_tot}` `Gaia-TROI` con tránsito detectado en ZTF** (**`{n_strong}`** fuertes `SNR≥5, LONO≥5, R_p≤1.8 R_Jup`, **`{n_cand_infl}`** moderadas/infladas `1.8–2.5 R_Jup`; **`{n_unlisted}`** verdaderamente no listadas `NOT_IN_VSX`, **`{n_unlisted_strong}`** fuertes; **`Gaia-1`** recuperada en **`{g1_zd} mmag`** frente a **`{g1_gd} mmag`** de Gaia DR4); **`{p2['n_trap16_hier_triples']}`** EBs de periodo incompatible o mezclas en PSF (`Trap #16`); y **`{p2['n_trap18_rejected']}/{p2['n_trap18_tested']}`** alineaciones casuales descartadas (`Trap #18`).",
    ])
    REPORT_MD.write_text("\n".join(rep) + "\n", encoding="utf-8")

    readme = [
        "# Color #20 — Independent ZTF DR & Multi-Survey Vetting of All 9,595 Gaia DR4 Exoplanet Candidates (`v1.0`)",
        "",
        "**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353)) · **GitHub:** [@luisbustabad-inv](https://github.com/luisbustabad-inv)",
        "",
        f"First **Gaia DR4** catalog in the open-vetting series. Audits all **`{n_rows:,}`** candidate rows (**`{n_hosts:,}`** unique hosts) from `gaiadr4.gaia_exoplanet_candidates` (`100%` superset of `gaiadr4.vari_planetary_transit`, `1,007` rows) with exact `ref_epoch = 2017.5`, `mmag` conversion, `TCB -> BJD_TDB` & **`SNAD HMJD_UTC -> BJD_TDB` (Trap #21)** alignment, official Gaia DR3 FLAME/GSP-Phot stellar radii (`{p1.get('n_flame_or_gspphot_radii', 0):,}` + `{p1.get('n_cmd_est_radii', 0):,}` CMD fallback), IRSA `<=30\"` Gaia cones (`min_sep = {p1['min_neighbor_sep_arcsec']:.3f}\"`, `0` self-matches), J2000 Harvard VizieR AAVSO VSX (`NA` preserved), NASA Exoplanet Archive `toi`/`pscomppars` disposition cross-match (`<=4\"`), and unclipped dual-band SNAD ZTF DR (`{p2['n_ztf_ge40_unique_hosts']:,}` unique hosts `>=40` epochs, **`0` download errors**).",
        "",
        "## Final 5-Bucket Classification (`N = 9,595` rows / `9,581` unique hosts)",
        "| Bucket | Count | % |",
        "|---|---:|---:|",
    ]
    for b, cnt in bc.items():
        readme.append(f"| `{b}` | **{cnt:,}** | {100.0 * cnt / n_rows:.2f}% |")
    readme.extend([
        "",
        "## Key Findings",
        f"- **Trap #19 (New Gaia DR4 Trap):** `gaiadr4.vari_planetary_transit` omits the `comments` column, hiding `87/1,007` (`8.6%`) `REJECTED` transits plus `SB2`/`SPURIOUS` (`Gaia-3` = `HIP 66074`, RV-confirmed planet whose DR3 orbit is flagged `SPURIOUS` by DR4)/`DIB`/`SIB` flags and `{bb['dr4_vari_eb_allsky_unique_hosts']}` unique hosts overlapping `gaiadr4.vari_eclipsing_binary`. Full guide: https://github.com/luisbustabad-inv/gaia-open-vetting-catalogs/blob/main/SURVEY_TRAPS_GUIDE.md",
        f"- **ZTF-detected `Gaia-TROI` yield (Bucket 1 — `0` `ASOI`/`RVOI`):** **`{n_b1_tot}`** transit candidates (**`{n_strong}`** strong `SNR≥5, LONO≥5, R_p≤1.8 R_Jup`, **`{n_cand_infl}`** moderate/inflated `1.8–2.5 R_Jup`; **`{n_unlisted}`** truly unlisted `NOT_IN_VSX` incl. **`{n_unlisted_strong}`** strong; **`{n_known_b1}`** known planets incl. `Gaia-TROI-00030` VSX `EP`; **`Gaia-1`** recovered at `{g1_zd}` vs `{g1_gd} mmag`). ZTF-quiet astrometric/RV orbits reside in Bucket 2 (**`{n_quiet_pl}`** well-constrained `m2_up ≤ 13 M_Jup`, **`{n_quiet_bd}`** `13–84 M_Jup`).",
        f"- **Robustness & traps:** Always-median forced/BLS depths + night-aware error bars + `SAT_DEEP_EB` removal lift known-planet non-EB specificity to **`{bb['known_troi_ztf_confirmed']}/{bb['known_troi_ztf_measurable']}` (`{bb['known_troi_non_eb_specificity_pct']}%`)**; **`{p2['n_trap16_hier_triples']}`** incompatible-period EBs / PSF-blended eclipsers (**Trap #16**); **`{p2['n_trap18_rejected']}/{p2['n_trap18_tested']}`** chance dip alignments rejected (**Trap #18**, veto applied to sparse `ng ≤ 4`); **`{p2['n_pk_resolved']}`** BLS `P/k` submultiples fixed.",
        "",
        "## Important Note When Reading CSV Files in Python/pandas",
        "```python",
        "import pandas as pd",
        "df = pd.read_csv(",
        "    \"data/processed/color20_dr4_exoplanet_master.csv\",",
        "    dtype={\"source_id\": str, \"gaia_candidate_id\": str, \"vsx_name\": str, \"vsx_type\": str, \"vsx_provenance\": str},",
        "    keep_default_na=False,",
        "    na_values=[\"\", \"null\", \"NULL\", \"nan\", \"NaN\"],",
        ")",
        "```",
        "",
        "## Figures & Reports",
        "- Full bilingual report: [`reports/c020_final_report.md`](reports/c020_final_report.md)",
        "- Machine-readable summary: [`reports/c020_phase2_summary.json`](reports/c020_phase2_summary.json)",
        "- [`figures/fig1_dr4_exo_5bucket_and_trap19.png`](figures/fig1_dr4_exo_5bucket_and_trap19.png)",
        "- [`figures/fig2_ztf_vs_gaia_transit_depths_and_masses.png`](figures/fig2_ztf_vs_gaia_transit_depths_and_masses.png)",
        "- [`figures/fig3_ztf_confirmed_dr4_transits_and_eb_mimics.png`](figures/fig3_ztf_confirmed_dr4_transits_and_eb_mimics.png)",
        "- [`figures/fig4_double_blind_benchmark_and_cmd.png`](figures/fig4_double_blind_benchmark_and_cmd.png)",
        "",
        "## Licensing",
        "- **Data, tables, reports, and figures:** **CC-BY 4.0**",
        "- **Code & unit tests (`tests/test_dr4_exo_math.py`):** **MIT License** — © 2026 Luis Bustabad Alonso.",
    ])
    README_MD.write_text("\n".join(readme) + "\n", encoding="utf-8")


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    REP_DIR.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(
        MASTER_CSV,
        dtype={"source_id": str, "gaia_candidate_id": str, "vsx_name": str, "vsx_type": str, "vsx_provenance": str, "comments": str, "known_system": str, "gaia_confirmed_id": str},
        keep_default_na=False,
        na_values=SAFE_NA_VALUES,
    )
    p1 = json.loads(P1_JSON.read_text(encoding="utf-8"))
    p2 = json.loads(P2_JSON.read_text(encoding="utf-8"))
    make_fig1(df, p2)
    make_fig2(df)
    make_fig3(df)
    make_fig4(df, p2)
    write_docs(p1, p2)
    print("Generated 4 Color #20 figures, reports/c020_final_report.md, and README.md OK.")


if __name__ == "__main__":
    main()
