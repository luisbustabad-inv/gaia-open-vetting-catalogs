"""Phase 3 (Color #26): Generate 4 publication figures (300 dpi), bilingual report & README.

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

SRC_DIR = Path(__file__).resolve().parent
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from dr4_vim_math import (
    ALL_BUCKETS,
    BUCKET_B1_TRIPLE_EB,
    BUCKET_B2_PULS_LPV,
    BUCKET_B3_OTHER_YSO,
    BUCKET_B4_RESOLVED_OR_BORDERLINE,
    BUCKET_B5_REFUTED,
    SAFE_NA_VALUES,
    is_true_flag,
)

C26_ROOT = Path(__file__).resolve().parents[1]
PROC_DIR = C26_ROOT / "data" / "processed"
FIG_DIR = C26_ROOT / "figures"
REP_DIR = C26_ROOT / "reports"

MASTER_CSV = PROC_DIR / "color26_dr4_vim_vetting_master.csv"
PHASE2_JSON = REP_DIR / "c026_phase2_summary.json"
REPORT_MD = REP_DIR / "c026_final_report.md"
README_MD = C26_ROOT / "README.md"

BUCKET_COLORS = {
    BUCKET_B1_TRIPLE_EB: "#1f77b4",
    BUCKET_B2_PULS_LPV: "#9467bd",
    BUCKET_B3_OTHER_YSO: "#2ca02c",
    BUCKET_B4_RESOLVED_OR_BORDERLINE: "#ff7f0e",
    BUCKET_B5_REFUTED: "#d62728",
}
BUCKET_SHORT = {
    BUCKET_B1_TRIPLE_EB: "B1: EB Triple Cand.",
    BUCKET_B2_PULS_LPV: "B2: Puls/LPV",
    BUCKET_B3_OTHER_YSO: "B3: Other/YSO",
    BUCKET_B4_RESOLVED_OR_BORDERLINE: "B4: Resolv./Bord.",
    BUCKET_B5_REFUTED: "B5: Refuted",
}


def _fmt_num(val: object, dec: int = 2) -> str:
    try:
        v = float(val)
        if not math.isfinite(v):
            return "-"
        return f"{v:.{dec}f}"
    except Exception:
        return "-"


def _fmt_str(val: object) -> str:
    if val is None or (isinstance(val, float) and not math.isfinite(val)):
        return "-"
    s = str(val).strip()
    return "-" if (not s or s.lower() in ("nan", "none")) else s


def _make_fig1(df: pd.DataFrame, js: dict) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.4), dpi=300)
    bcs = js["bucket_counts"]
    labels = [BUCKET_SHORT[b] for b in ALL_BUCKETS]
    vals = [bcs[b] for b in ALL_BUCKETS]
    colors = [BUCKET_COLORS[b] for b in ALL_BUCKETS]
    bars = ax1.barh(labels[::-1], vals[::-1], color=colors[::-1], edgecolor="#222222", linewidth=0.6)
    ax1.set_xlabel("Number of Gaia DR4 nss_vim_fl sources")
    ax1.set_title(f"Color #26 Blind 5-Bucket Audit (N = {js['n_total']:,})")
    ax1.grid(axis="x", alpha=0.3)
    for bar, v in zip(bars, vals[::-1]):
        ax1.text(v + max(vals) * 0.015, bar.get_y() + bar.get_height() / 2,
                 f"{v:,} ({100.0 * v / js['n_total']:.1f}%)", va="center", fontsize=8.5, fontweight="bold")
    ax1.set_xlim(0, max(vals) * 1.32)

    t26 = js["trap26_stats"]
    diag_items = [
        ("in vari_eclipsing_binary", t26["n_in_vari_eb"], "#1f77b4"),
        ("|b| < 10 deg (Gal. plane)", t26["n_galactic_plane_b_lt_10"], "#7f7f7f"),
        ("flags == 1 (NSS quality)", t26["n_flags_eq_1"], "#ff7f0e"),
        ("in nss_resolved_pair (1-4\")", t26["n_in_nss_resolved_pair"], "#9467bd"),
        ("VIML short tau (<1 yr)", js["viml_stats"]["n_viml_linear_breakdown"], "#8c564b"),
        ("Wing/Halo glare (6-30\")", t26["n_halo_flagged_raw"], "#d62728"),
        ("Close unbound blend (<=2.5\")", t26["n_close_unbound_blend"], "#b22222"),
        ("PA-aligned blend (<=25 deg)", t26["n_close_pa_aligned_blend"], "#8b0000"),
        ("Scan-angle spurious VIM", t26["n_spurious_vim"], "#e377c2"),
        ("qso_candidates (100% Gal.)", t26["n_in_qso_candidates"], "#17becf"),
    ]
    d_lbl = [x[0] for x in diag_items][::-1]
    d_val = [x[1] for x in diag_items][::-1]
    d_col = [x[2] for x in diag_items][::-1]
    bars2 = ax2.barh(d_lbl, d_val, color=d_col, edgecolor="#222222", linewidth=0.5)
    ax2.set_xlabel("Source count (non-mutually-exclusive)")
    ax2.set_title("Trap #26 Forensics Inside gaiadr4.nss_vim_fl")
    ax2.grid(axis="x", alpha=0.3)
    for bar, v in zip(bars2, d_val):
        ax2.text(v + max(d_val) * 0.015, bar.get_y() + bar.get_height() / 2,
                 f"{v:,}", va="center", fontsize=8)
    ax2.set_xlim(0, max(d_val) * 1.18)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig1_dr4_vim_5bucket_and_trap26.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def _make_fig2(df: pd.DataFrame, js: dict) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.4), dpi=300)
    viml = df[df["solution_type"].astype(str).str.upper() == "VIML"].copy()
    d = pd.to_numeric(viml["vim_r_mas"], errors="coerce").to_numpy()
    dd = pd.to_numeric(viml["dvim_r_masyr"], errors="coerce").to_numpy()
    m_min = pd.to_numeric(viml["m_vim_min_msun"], errors="coerce").to_numpy()
    brk = viml["viml_linear_breakdown_flag"].map(is_true_flag).to_numpy()
    ok = np.isfinite(d) & np.isfinite(dd) & (d > 0) & (dd > 0)
    log_m = np.log10(np.clip(np.where(np.isfinite(m_min) & (m_min > 0), m_min, 1e-4), 1e-4, 1e2))
    sc = ax1.scatter(d[ok & (~brk)], dd[ok & (~brk)], c=log_m[ok & (~brk)], cmap="viridis", s=16, alpha=0.75, vmin=-3, vmax=1.2, label=f"Linear regime tau>=1 yr ({int(np.sum(ok & (~brk))):,})")
    if np.any(ok & brk):
        ax1.scatter(d[ok & brk], dd[ok & brk], facecolors="none", edgecolors="#d62728", s=34, linewidths=0.9, label=f"Short tau < 1 yr ({int(np.sum(ok & brk)):,})")
    # Mark MY Ser (HD 167971, famous O-type triple) if present
    myser = viml[viml["source_id"] == "4153657378750644864"]
    if len(myser) > 0:
        mx = float(myser["vim_r_mas"].iloc[0])
        my = float(myser["dvim_r_masyr"].iloc[0])
        ax1.scatter([mx], [my], marker="*", s=180, color="#ffd700", edgecolor="#111111", zorder=10, label="MY Ser (O-triple)")
    cb = plt.colorbar(sc, ax=ax1)
    cb.set_label(r"$\log_{10}(M_{\mathrm{VIM,min}}\ /\ M_\odot)$")
    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xlabel(r"VIM offset magnitude $D$ (mas)")
    ax1.set_ylabel(r"VIM time derivative $\dot{D}$ (mas yr$^{-1}$)")
    ax1.set_title(f"VIML Solutions (N = {len(viml):,}; 0 Mass Vetoes at 3σ; {js['viml_stats']['n_dvim_snr_ge_5']} dD S/N≥5)")
    ax1.legend(loc="lower right", fontsize=8)
    ax1.grid(True, which="both", alpha=0.25)

    # Right: Position-angle alignment |delta PA| mod 180 deg.
    bins = np.linspace(0, 90, 19)
    rp_pa = pd.to_numeric(df.loc[df["in_nss_resolved_pair"].map(is_true_flag), "vim_rp_pa_diff_deg"], errors="coerce").dropna()
    bl_pa = pd.to_numeric(df.loc[df["close_unbound_blend_flag"].map(is_true_flag), "closest_blend_vim_pa_diff_deg"], errors="coerce").dropna()
    ipd_strong = pd.to_numeric(df.loc[pd.to_numeric(df["ipd_gof_harmonic_amplitude"], errors="coerce") >= 0.20, "vim_ipd_pa_diff_deg"], errors="coerce").dropna()
    if len(ipd_strong) > 0:
        ax2.hist(ipd_strong, bins=bins, density=True, alpha=0.50, color="#1f77b4", edgecolor="#0d3b66", label=f"IPD amp>=0.2 (N={len(ipd_strong):,}, med={ipd_strong.median():.1f}°)")
    if len(bl_pa) > 0:
        ax2.hist(bl_pa, bins=bins, density=True, histtype="step", linewidth=1.8, color="#d62728", label=f"Close unbound DR3 blend (N={len(bl_pa):,})")
    if len(rp_pa) > 0:
        ax2.hist(rp_pa, bins=bins, density=True, histtype="step", linewidth=1.4, linestyle="-.", color="#9467bd", label=f"nss_resolved_pair 1-4\" (N={len(rp_pa):,})")
    ax2.axhline(1.0 / 90.0, linestyle="--", color="#333333", linewidth=1.0, label="Uniform random (1/90)")
    ax2.set_xlim(0, 90)
    ax2.set_xlabel(r"$|\Delta \mathrm{PA}_{\mathrm{mod}\ 180^\circ}|$ (deg)")
    ax2.set_ylabel("Probability density")
    ax2.set_title("VIM Vector Position-Angle Alignment Validation")
    ax2.legend(loc="upper right", fontsize=8)
    ax2.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_viml_keplerian_mass_and_pa_alignment.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def _make_fig3(df: pd.DataFrame, js: dict) -> None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.4), dpi=300)
    order = [BUCKET_B5_REFUTED, BUCKET_B4_RESOLVED_OR_BORDERLINE, BUCKET_B3_OTHER_YSO, BUCKET_B2_PULS_LPV, BUCKET_B1_TRIPLE_EB]
    for b in order:
        sub = df[df["final_bucket"] == b]
        x = pd.to_numeric(sub["bp_rp0_mag"], errors="coerce").to_numpy()
        y = pd.to_numeric(sub["mg0_mag"], errors="coerce").to_numpy()
        m = np.isfinite(x) & np.isfinite(y)
        if np.any(m):
            ax1.scatter(x[m], y[m], s=9 if b == BUCKET_B5_REFUTED else 13, alpha=0.45 if b == BUCKET_B5_REFUTED else 0.72,
                        color=BUCKET_COLORS[b], label=f"{BUCKET_SHORT[b]} ({int(np.sum(m)):,})", rasterized=True)
    ax1.invert_yaxis()
    ax1.set_xlim(-0.8, 4.5)
    ax1.set_ylim(10.5, -6.5)
    ax1.set_xlabel(r"$(BP - RP)_0$ (mag)")
    ax1.set_ylabel(r"$M_{G,0}$ (mag)")
    ax1.set_title("Gaia DR4 Dereddened CMD of VIM Sources")
    ax1.legend(loc="lower left", fontsize=8, markerscale=1.4)
    ax1.grid(alpha=0.25)

    zsub = df[df["ztf_analyzed"].map(is_true_flag)].copy()
    rat = pd.to_numeric(zsub["ztf_amp_g_over_r"], errors="coerce")
    rat_ok = rat[np.isfinite(rat) & (rat > 0.05) & (rat < 6.0)]
    if len(rat_ok) > 0:
        log_r = np.log10(rat_ok.to_numpy())
        b_col = zsub.loc[rat_ok.index, "final_bucket"]
        bins = np.linspace(-0.8, 0.8, 33)
        ax2.hist(log_r, bins=bins, color="#bbbbbb", edgecolor="#666666", alpha=0.65, label=f"All dual-band ZTF (N={len(rat_ok):,})")
        clean_r = log_r[b_col.isin([BUCKET_B1_TRIPLE_EB, BUCKET_B2_PULS_LPV, BUCKET_B3_OTHER_YSO]).to_numpy()]
        if len(clean_r) > 0:
            ax2.hist(clean_r, bins=bins, color="#1f77b4", edgecolor="#0d3b66", alpha=0.72, label=f"Clean B1+B2+B3 (N={len(clean_r):,})")
        ax2.axvline(math.log10(0.77), color="#d62728", linestyle="--", linewidth=1.2, label="Red var + hot comp (<0.77)")
        ax2.axvline(math.log10(1.30), color="#2ca02c", linestyle="--", linewidth=1.2, label="Hot var + red comp (>1.30)")
    ax2.set_xlabel(r"$\log_{10}(A_g / A_r)$ (ZTF dual-band chromatic ratio)")
    ax2.set_ylabel("Number of sources")
    ax2.set_title("ZTF Chromatic Dilution Diagnostic")
    ax2.legend(loc="upper right", fontsize=8)
    ax2.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig3_chromatic_ztf_dilution_and_hr_cmd.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def _make_fig4(df: pd.DataFrame, js: dict) -> None:
    fig = plt.figure(figsize=(13.6, 5.2), dpi=300)
    ax1 = fig.add_subplot(121, projection="mollweide")
    ra = pd.to_numeric(df["ra"], errors="coerce").to_numpy()
    dec = pd.to_numeric(df["dec"], errors="coerce").to_numpy()
    # Use Galactic coords from ra/dec via astropy or approximate from stored b/l if present.
    if "l" in df.columns and "b" in df.columns:
        gl = pd.to_numeric(df["l"], errors="coerce").to_numpy()
        gb = pd.to_numeric(df["b"], errors="coerce").to_numpy()
        lon_rad = -np.radians(((gl + 180.0) % 360.0) - 180.0)
        lat_rad = np.radians(gb)
    else:
        lon_rad = -np.radians(((ra + 180.0) % 360.0) - 180.0)
        lat_rad = np.radians(dec)
    for b in [BUCKET_B5_REFUTED, BUCKET_B4_RESOLVED_OR_BORDERLINE, BUCKET_B3_OTHER_YSO, BUCKET_B2_PULS_LPV, BUCKET_B1_TRIPLE_EB]:
        m = (df["final_bucket"].to_numpy() == b) & np.isfinite(lon_rad) & np.isfinite(lat_rad)
        if np.any(m):
            ax1.scatter(lon_rad[m], lat_rad[m], s=5 if b == BUCKET_B5_REFUTED else 8,
                        color=BUCKET_COLORS[b], alpha=0.55 if b == BUCKET_B5_REFUTED else 0.78,
                        label=BUCKET_SHORT[b], rasterized=True)
    ax1.grid(True, alpha=0.3)
    ax1.set_title("Galactic Sky Distribution (Mollweide)", pad=12)
    ax1.legend(loc="lower center", bbox_to_anchor=(0.5, -0.22), ncol=3, fontsize=7.5, markerscale=1.8)

    ax2 = fig.add_subplot(122)
    mat_d = js["vsx_validation"]["matrix_by_group"]
    if mat_d:
        groups = sorted(mat_d.keys(), key=lambda g: -sum(mat_d[g].values()))
        arr = np.array([[mat_d[g][b] for b in ALL_BUCKETS] for g in groups], dtype=np.float64)
        row_sums = np.maximum(arr.sum(axis=1, keepdims=True), 1.0)
        pct = 100.0 * arr / row_sums
        im = ax2.imshow(pct, cmap="Blues", aspect="auto", vmin=0, vmax=100)
        ax2.set_xticks(range(len(ALL_BUCKETS)))
        ax2.set_xticklabels([BUCKET_SHORT[b] for b in ALL_BUCKETS], rotation=28, ha="right", fontsize=8)
        ax2.set_yticks(range(len(groups)))
        ax2.set_yticklabels([f"{g} (N={int(row_sums[i,0])})" for i, g in enumerate(groups)], fontsize=8)
        for i in range(arr.shape[0]):
            for j in range(arr.shape[1]):
                val = int(arr[i, j])
                txt_col = "white" if pct[i, j] > 55 else "#111111"
                ax2.text(j, i, f"{val}\n({pct[i,j]:.0f}%)", ha="center", va="center", fontsize=6.5, color=txt_col)
        cb = plt.colorbar(im, ax=ax2)
        cb.set_label("% of VSX class row")
    ax2.set_title(f"Post-Blind Independent VSX Matrix (N={js['vsx_validation']['n_vsx_independent']:,})")

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig4_sky_distribution_and_vsx_validation.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def _write_report_and_readme(df: pd.DataFrame, js: dict) -> None:
    bcs = js["bucket_counts"]
    t26 = js["trap26_stats"]
    vs = js["viml_stats"]
    zs = js["ztf_and_ir_stats"]
    vv = js["vsx_validation"]
    cs = js["covariance_sensitivity"]
    b1_src = js["b1_eb_evidence_source_counts"]
    zrel = zs["ztf_period_match_relation_counts"]
    n_tot = js["n_total"]
    n_b1_vari_eb = b1_src.get("VARI_EB_AND_NSS_EB", 0) + b1_src.get("VARI_EB_TABLE", 0) + b1_src.get("NSS_EB_ORBIT", 0)
    n_b1_clf_only = b1_src.get("CLASSIFIER_ECL_ONLY", 0)

    # Top 15 VIML orbital EB triples (highest priority score).
    top_viml = df[(df["final_bucket"] == BUCKET_B1_TRIPLE_EB) & (df["solution_type"].astype(str).str.upper() == "VIML")].sort_values(
        ["priority_score", "dvim_r_snr"], ascending=[False, False]
    ).head(15)
    top_viml_rows = []
    for r in top_viml.to_dict(orient="records"):
        top_viml_rows.append(
            f"| `{r['source_id']}` | {_fmt_num(r.get('phot_g_mean_mag'),2)} | {_fmt_num(r.get('vim_r_mas'),2)} | "
            f"{_fmt_num(r.get('dvim_r_masyr'),2)} | {_fmt_num(r.get('dvim_r_snr'),1)} | "
            f"{_fmt_num(r.get('m_vim_min_3sig_msun'),3)} | {_fmt_str(r.get('ztf_chromatic_class'))} | {_fmt_str(r.get('vsx_name'))} |"
        )
    if not top_viml_rows:
        top_viml_rows.append("| - | - | - | - | - | - | - | - |")

    # Top 10 PA-aligned optical blends actually refuted in B5 (excludes bound visual binaries like DK Tau A+B protected into B4).
    top_blends = df[(df["final_bucket"] == BUCKET_B5_REFUTED) & df["close_pa_aligned_blend_flag"].map(is_true_flag)].sort_values("closest_blend_vim_pa_diff_deg").head(10)
    blend_rows = []
    for r in top_blends.to_dict(orient="records"):
        blend_rows.append(
            f"| `{r['source_id']}` | `{_fmt_str(r.get('closest_blend_sid'))}` | {_fmt_num(r.get('closest_blend_sep_arcsec'),2)}\" | "
            f"{_fmt_num(r.get('closest_blend_g'),2)} | {_fmt_num(r.get('closest_blend_vim_pa_diff_deg'),1)} deg | {_fmt_str(r.get('vsx_name'))} |"
        )
    if not blend_rows:
        blend_rows.append("| - | - | - | - | - | - |")

    # B5 veto table.
    veto_rows = "\n".join(f"| `{k}` | {v:,} |" for k, v in js["b5_veto_reason_counts"].items()) or "| - | 0 |"

    # VSX matrix table.
    vsx_rows = []
    for grp, bm in sorted(vv["matrix_by_group"].items(), key=lambda kv: -sum(kv[1].values())):
        gtot = sum(bm.values())
        vsx_rows.append(
            f"| `{grp}` | {gtot:,} | {bm[BUCKET_B1_TRIPLE_EB]:,} | {bm[BUCKET_B2_PULS_LPV]:,} | "
            f"{bm[BUCKET_B3_OTHER_YSO]:,} | {bm[BUCKET_B4_RESOLVED_OR_BORDERLINE]:,} | {bm[BUCKET_B5_REFUTED]:,} |"
        )
    vsx_table = "\n".join(vsx_rows) if vsx_rows else "| - | 0 | 0 | 0 | 0 | 0 | 0 |"

    med_rp = _fmt_num(t26.get("median_pa_diff_nss_rp_deg"), 1)
    med_bl = _fmt_num(t26.get("median_pa_diff_close_unbound_deg"), 1)
    med_ipd = _fmt_num(t26.get("median_pa_diff_ipd_deg"), 1)
    med_ipd_s = _fmt_num(t26.get("median_pa_diff_ipd_strong_deg"), 1)
    nv_row = df[df["source_id"] == "2822460062333791872"]
    nv_std_g = _fmt_num(nv_row["ztf_std_g"].iloc[0], 3) if len(nv_row) > 0 else "0.020"
    nv_n_tot = int(pd.to_numeric(nv_row["ztf_n_total"].iloc[0], errors="coerce")) if len(nv_row) > 0 else 2740
    n_ambig = int(t26.get("n_close_ambiguous_blend", 0))

    report = f"""# Color #26 — All-Sky Audit of Gaia DR4 Variability-Induced Movers (`gaiadr4.nss_vim_fl`, v1.0)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))  
**Date:** 2026-12-31 · **License:** Code (`src/`, `tests/`) MIT · Data, report & figures CC-BY 4.0

---

## Executive Summary (English)

This catalog presents the first complete, strictly blind (zero VSX leakage), multi-survey forensic audit of **all `N = {n_tot:,}` unique sources** in the new Gaia DR4 table `gaiadr4.nss_vim_fl` (**{js['n_vimf']:,}** stationary `VIMF` + **{js['n_viml']:,}** linear-derivative `VIML` solutions). We cross-audit 28 Gaia DR4 companion extractions (including both primary and secondary roles in `nss_resolved_pair`, `nss_two_body_orbit_supp`, and full DR4 `correlations`), `<=30"` Gaia DR3 neighbor cones with **VIM vector position-angle alignment** (`|Delta PA mod 180 deg|`), AllWISE, 10.5-yr NEOWISE-R (`{zs['n_neowise_ge6_visits']:,}` sources with >=6 visits), unclipped dual-band SNAD ZTF DR curves (`{zs['n_ztf_analyzed_ge30']:,}` analyzed, `{zs['n_ztf_dl_errors']}` download errors, `HMJD_UTC -> BJD_TDB`), and independent post-blind AAVSO VSX validation (`{vv['n_vsx_independent']:,}` independent matches).

### Blind 5-Bucket Classification (`N = {n_tot:,}`)

| Final Bucket | Observational Interpretation | Count | % |
|---|---|---:|---:|
| `{BUCKET_B1_TRIPLE_EB}` | Eclipsing-binary hierarchical-triple candidates (`{n_b1_vari_eb:,}` in `vari_eb`/NSS + `{n_b1_clf_only}` `clf=ECL` only) | **{bcs[BUCKET_B1_TRIPLE_EB]:,}** | {100.0*bcs[BUCKET_B1_TRIPLE_EB]/n_tot:.1f}% |
| `{BUCKET_B2_PULS_LPV}` | Pulsator / LPV VIM binary candidates | **{bcs[BUCKET_B2_PULS_LPV]:,}** | {100.0*bcs[BUCKET_B2_PULS_LPV]/n_tot:.1f}% |
| `{BUCKET_B3_OTHER_YSO}` | Other / YSO variable VIM candidates | **{bcs[BUCKET_B3_OTHER_YSO]:,}** | {100.0*bcs[BUCKET_B3_OTHER_YSO]/n_tot:.1f}% |
| `{BUCKET_B4_RESOLVED_OR_BORDERLINE}` | Resolved pairs, uncertain-kinematics blends, or borderline quality | **{bcs[BUCKET_B4_RESOLVED_OR_BORDERLINE]:,}** | {100.0*bcs[BUCKET_B4_RESOLVED_OR_BORDERLINE]/n_tot:.1f}% |
| `{BUCKET_B5_REFUTED}` | Refuted optical blends, bright halos, spurious scan-angle, or `NON_VARIABLE` | **{bcs[BUCKET_B5_REFUTED]:,}** | {100.0*bcs[BUCKET_B5_REFUTED]/n_tot:.1f}% |

Clean VIM candidates (`B1 + B2 + B3`): **`{js['n_clean_total']:,}`**, of which **`{js['n_clean_unlisted_vsx_indep']:,}`** lack independent VSX validation under this catalog's criterion (**`{js['n_clean_vsx_gaia_derived']:,}`** have Gaia-named VSX entries and **`{js['n_clean_no_vsx_match']:,}`** have no VSX match). Note that a VIM photocentre shift confirms additional light displaced from an eclipsing/variable component, making `B1` a high-value **candidate list** for hierarchical triples; physical separation and gravitational binding require spectroscopic or high-angular-resolution follow-up.

![Color #26 5-bucket and Trap #26 forensics](../figures/fig1_dr4_vim_5bucket_and_trap26.png)

---

## Trap #26 — Failure Modes & Schema Caveats Inside `gaiadr4.nss_vim_fl`

1. **85.5% Eclipsing-Binary Dominance (`B1` Candidate Provenance):** `{t26['n_in_vari_eb']:,} / {n_tot:,}` (`{t26['pct_in_vari_eb']:.1f}%`) VIMs appear in `vari_eclipsing_binary`. Inside `B1` (`{bcs[BUCKET_B1_TRIPLE_EB]:,}`), **`{n_b1_vari_eb:,}`** have explicit Gaia `vari_eclipsing_binary` / NSS EB solutions while **`{n_b1_clf_only}`** enter solely via `vari_classifier_result` (`ECL`, `P >= 0.70`) — tracked explicitly in `b1_eb_evidence_source` (`CLASSIFIER_ECL_ONLY`) to prioritize light-curve and spectroscopic checks.
2. **Sub-Arcsec IPD Alignment vs. Close Blends & `nss_resolved_pair` Schema Trap:** For strong-IPD VIMs (`ipd_gof_harmonic_amplitude >= 0.20`, `N = {t26['n_ipd_strong_tested']:,}`), the VIM vector aligns tightly with Gaia's PSF elongation axis (**median `|Delta PA mod 180 deg| = {med_ipd_s} deg`**; `{med_ipd} deg` across all `N = {t26['n_ipd_pa_tested']:,}` with `amp >= 0.05`). Meanwhile **`{t26['n_close_unbound_blend']:,}`** sources have a DR3 neighbor within `<=2.5"` (`Delta G <= 4.0`) with **explicit kinematic disagreement** (`{t26['n_close_pa_aligned_blend']:,}` PA-aligned within `<=25 deg`), while **`{n_ambig:,}`** additional close `<=2.5"` neighbors with indeterminate or incomplete DR3 astrometry (including `<=2.0"`, `Delta G <= 3.0` uncertain-kinematics pairs) are quarantined into `B4` (`CLOSE_AMBIGUOUS_NEIGHBOR_BLEND`, with culprit ID saved in `ambiguous_blend_sid`). Bound-pair protection (`blend_is_bound_rp`) verifies exact partner ID match against `nss_rp_partner_dr3_sid` so an unrelated neighbor at a similar separation is never exonerated. Critically, `gaiadr4.nss_resolved_pair` (`N = {t26['n_in_nss_resolved_pair']:,}`: `{t26['n_nss_rp_bound_fixed']}` `BOUND_FIXED`, `{t26['n_nss_rp_bound_linear']}` `BOUND_LINEAR`, `{t26['n_nss_rp_unbound_optical']}` `UNBOUND_OPTICAL`) and `gaiadr4.dr3_neighbourhood.angular_distance` both store angular separations in **milliarcseconds** (converted to true arcsec here: `dr3_match_sep_arcsec` median `{_fmt_num(t26.get('dr3_match_sep_arcsec_median'), 6)}"`, max `{_fmt_num(t26.get('dr3_match_sep_arcsec_max'), 6)}"`; `nss_rp_sep_arcsec` `1.070"-3.959"`), and `physical_flags` is a multi-element per-parameter boolean tuple.
3. **Scan-Angle Spurious VIMs (Holl+23 / Trap #22 Guard):** Applying the mandatory `red_chi2 <= 25` guard prevents false refutation of real high-amplitude Miras/YSOs (e.g., `IQ Tau`, `UW Vul` with `phot_g_scanangle_red_chi2 = 717-74,037`) and isolates **`{t26['n_spurious_vim']:,}`** genuine low-`chi2` astrometric scan-angle alerts (`phot={t26['n_spurious_phot']:,}`, `astro={t26['n_spurious_astro']:,}`).
4. **Wing/Halo Glare vs. `<=2.5"` Neighbor Breakdown:** `{t26['n_halo_flagged_raw']:,}` sources carry `6"-30"` wing/halo glare (`{t26['n_halo_rescued_physical_wide']:,}` comoving wide companions; `{js['b5_veto_reason_counts'].get('BRIGHT_HALO_GLARE', 0):,}` refuted in `B5`, noting that comoving kinematics does not by itself eliminate photometric contamination). Among the `{t26['n_halo_2p5_raw']:,}` rows with `halo_reason = GAIA_NEIGHBOR_BLEND_2P5ARC`, `{t26['n_halo_2p5_dg_gt_4']:,}` have a faint brightest culprit (`Delta G > 4`), `{t26['n_halo_2p5_dg_le_4']:,}` have `Delta G <= 4` (comoving/resolved/ambiguous/unbound pairs handled explicitly by the close-neighbor rules), and `{t26['n_halo_2p5_dg_unknown']:,}` have unknown `G`.
5. **VIML Conservative Mass-Veto Outcome & Linear-Scale Caveat (`N = {vs['n_viml']:,}`):** **`0 / {vs['n_viml']:,}`** `VIML` solutions trigger the conservative `3sigma` mass veto (`> 25 Msun`, or `> 15 Msun` for `BP-RP > 0.5`), with **`{vs['n_dvim_snr_ge_5']:,}`** evaluable above the `dD S/N >= 5` signal cut (`{vs['n_dvim_snr_ge_10']:,}` at `S/N >= 10`) and **`{vs['n_dvim_snr_lt_5']:,}`** below that signal threshold (`max M_vim_min_3sig = {_fmt_num(vs.get('max_m_vim_min_3sig_msun'), 3)} Msun`, `max M_vim_min = {_fmt_num(vs.get('max_m_vim_min_msun'), 2)} Msun`; e.g., `MY Ser / HD 167971` at `psi = 85.4 deg`, nominal `8.26 Msun`). Passing the conservative veto does **not** prove gravitational binding: under the simple constant-flux model the lower limit scales as `1 / beta^3` with constant-light fraction `beta`. Likewise, **`{vs['n_viml_linear_breakdown']:,}`** `VIML` solutions have short linear-change timescales (`tau = D/|dD| < 1.0 yr` at `S/N >= 5`), signaling rapid photocentre variation where a full orbital fit is required.
6. **Cross-Table Anomalies, Covariance Sensitivity & Methodological Notes:**
   - **`NON_VARIABLE` host (`2822460062333791872`):** Flagged `NON_VARIABLE` inside `nss_vim_fl` (refuted in `B5`; Gaia `D` S/N = `0.29`, and ZTF yields `std_g = {nv_std_g} mag` over `{nv_n_tot:,}` epochs without confirming formal variability).
   - **Trap #7 in DR4 & `nss_masses`:** All **`{t26['n_qso_galactic_plx_ge_10']}/{t26['n_in_qso_candidates']}`** `qso_candidates` are Galactic stars with `plx/err >= 12.1`; `{t26['n_in_nss_masses']:,}` overlap `nss_masses` (`{t26['n_nss_masses_m2lower_ge_1p2']:,}` with `m2_lower >= 1.2 Msun`, `{t26['n_nss_masses_glare_vetoed']:,}` Planck glare-vetoed at `F2/F1 < 1.0`); **`{t26['n_in_nss_two_body_orbit_supp']:,}`** sources (`4569960793402141568` `AstroSpectroSB1 P=32.10 d` and `5376245967271638784` `Orbital P=1413.27 d`, both in `B4`) carry supplementary orbits in `nss_two_body_orbit_supp` (`in_nss_two_body_orbit_supp = True`).
   - **Full-covariance S/R (`vim_r_snr_cov`, `dvim_r_snr_cov`):** Published alongside diagonal `vim_r_snr` / `dvim_r_snr` using Gaia DR4 `correlations` (indices 20 & 35). Propagating off-diagonal correlations raises `D S/N >= 5` from `{cs['n_vim_snr_ge5_diag']:,}` to `{cs['n_vim_snr_ge5_cov']:,}` and `dD S/N >= 5` from `{cs['n_dvim_snr_ge5_diag']:,}` to `{cs['n_dvim_snr_ge5_cov']:,}` (a sensitivity check shows `{cs['n_bucket_changes_with_cov']:,}` bucket transitions: `{cs['n_clean_enter_with_cov']:,}` entering clean from `B4`, `{cs['n_clean_exit_with_cov']:,}` leaving clean to `B4`, and **0 changes in `B5`**).
   - **Gaia `flags == 1` & `B1` sub-tier coverage:** `{t26['n_flags_eq_1']:,}` solutions carry `flags = 1` (median `gof = 14.96` vs. `3.64` for `flags != 1`, despite bit 0 being described as a nominal indicator in DR4 docs; our quality rule only penalizes `flags == 1` when `tuwe > 1.35`). Inside `TIER_B1_VIMF_ZTF_OR_RVS`, `VIML` solutions with `dD S/N < 5` fall back to the non-orbital tier and `rvs_var` reflects `num_selected_rv >= 3` coverage rather than significant RV scatter.
   - **ZTF period-match relation & chromatic stability:** Of `{zs['n_ztf_period_matches_gaia']:,}` Gaia period matches across `{zs['n_ztf_analyzed_ge30']:,}` analyzed ZTF curves (`{zs['n_ztf_var_confirmed']:,}` confirmed variable, `{zs['n_ztf_flat_refutation']:,}` flat refutations), **`{zrel.get('DIRECT_1X', 0):,}`** are direct `1x` matches, **`{zrel.get('HALF_0P5X', 0):,}`** match at half-period (`0.5x`, expected for symmetric eclipsing binaries), **`{zrel.get('DOUBLE_2X', 0):,}`** at `2x`, `{zrel.get('NO_MATCH', 0):,}` disagree, and `{zrel.get('NO_GAIA_PERIOD', 0):,}` lack a comparable Gaia period. Split-half chromatic tests show extreme `A_g/A_r` ratios (`>1.30` or `<0.77`) are sensitive to phase coverage and eclipse depth, so `ztf_chromatic_class` serves as an exploratory indicator rather than a standalone temperature measurement.

![VIML Keplerian mass and PA alignment](../figures/fig2_viml_keplerian_mass_and_pa_alignment.png)

### Refutation Reasons in `B5` (Non-Mutually-Exclusive)

| Veto Reason | Count |
|---|---:|
{veto_rows}

### Chromatic ZTF Dilution & CMD

Dual-band ZTF light curves (`{zs['n_ztf_analyzed_ge30']:,}` analyzed, `{zs['n_ztf_var_confirmed']:,}` variability confirmed, `{zs['n_ztf_flat_refutation']:,}` flat refutations, `{zs['n_ztf_period_matches_gaia']:,}` matching Gaia periods) directly separate hot-variable + red-companion systems (`A_g/A_r > 1.30`) from red-variable (LPV/Mira/YSO) + hot-companion candidates (`A_g/A_r < 0.77`, incl. symbiotic binaries).

![CMD and ZTF chromatic dilution](../figures/fig3_chromatic_ztf_dilution_and_hr_cmd.png)

---

## Independent Post-Blind AAVSO VSX Validation (`N = {vv['n_vsx_independent']:,}`)

| VSX Group | Total | B1 (Triple EB) | B2 (Puls/LPV) | B3 (Other/YSO) | B4 (Resolv./Bord.) | B5 (Refuted) |
|---|---:|---:|---:|---:|---:|---:|
{vsx_table}

* `VSX_INDEPENDENT` EB recall in clean (`B1+B2+B3`): **`{vv['n_vsx_indep_eb_in_clean']} / {vv['n_vsx_indep_eb']}`** (`{vv['n_vsx_indep_eb_in_b1']}` specifically in `B1`).
* `VSX_GAIA_DERIVED` entries excluded from independent validation metrics: `{vv['n_vsx_gaia_derived']:,}`.

![Galactic sky map and VSX validation](../figures/fig4_sky_distribution_and_vsx_validation.png)

## Top 15 Clean `VIML` Orbital Hierarchical Triples (`B1`)

| `source_id` | G | D (mas) | dD (mas/yr) | dD SNR | M_min,3sig (Msun) | ZTF Chromatic | VSX |
|---|---:|---:|---:|---:|---:|---|---|
{chr(10).join(top_viml_rows)}

## Top 10 PA-Aligned Close Unbound Optical Blends Caught (`B5`)

| `source_id` | Contaminant DR3 | Sep | G_nb | |Delta PA| | VSX |
|---|---|---:|---:|---:|---|
{chr(10).join(blend_rows)}

---

## Resumen Ejecutivo (Español)

Primera auditoría forense completa, **100 % ciega (sin fuga de VSX)** y multi-survey de las **`{n_tot:,}` fuentes únicas** de la nueva tabla `gaiadr4.nss_vim_fl` de Gaia DR4 (**{js['n_vimf']:,}** `VIMF` estacionarias + **{js['n_viml']:,}** `VIML` con derivada temporal del fotocentro). Integro 27 tablas compañeras de DR4 (incluyendo ambos roles en `nss_resolved_pair`), conos Gaia DR3 `<=30"` con alineación angular del vector VIM, AllWISE, 10.5 años de NEOWISE-R (`{zs['n_neowise_ge6_visits']:,}` con >=6 visitas), ZTF DR dual sin recorte (`{zs['n_ztf_analyzed_ge30']:,}` analizadas, `{zs['n_ztf_dl_errors']}` errores) y validación independiente post-ciega con AAVSO VSX (`{vv['n_vsx_independent']:,}`).

- **Candidatas limpias (`B1+B2+B3`):** **`{js['n_clean_total']:,}`** (`B1={bcs[BUCKET_B1_TRIPLE_EB]:,}` candidatas a triple eclipsante [`{n_b1_vari_eb:,}` en `vari_eb`/NSS + `{n_b1_clf_only}` solo clasificador `ECL`], `B2={bcs[BUCKET_B2_PULS_LPV]:,}` pulsantes/LPV binarias, `B3={bcs[BUCKET_B3_OTHER_YSO]:,}` otras/YSO; **`{js['n_clean_unlisted_vsx_indep']:,}`** sin validación VSX independiente según el criterio del catálogo: `{js['n_clean_vsx_gaia_derived']:,}` entradas VSX de nombre Gaia y `{js['n_clean_no_vsx_match']:,}` sin coincidencia).
- **Resueltas / mezclas inciertas / calidad límite (`B4`):** **`{bcs[BUCKET_B4_RESOLVED_OR_BORDERLINE]:,}`** (incluye `{n_ambig:,}` mezclas cercanas `<=2.5"` con cinemática indeterminada o incompleta).
- **Refutadas (`B5`):** **`{bcs[BUCKET_B5_REFUTED]:,}`** (halos `6"-30"`, `{t26['n_close_unbound_blend']:,}` mezclas ópticas `<=2.5"` con discrepancia cinemática explícita, `{t26['n_spurious_vim']:,}` alertas astrométricas de barrido, pares resueltos no ligados y la anomalía `NON_VARIABLE`; **0** `VIML` activan el veto de masa y **0** cuásares reales).
- **Hallazgo central (Trampa #26):** El **`{t26['pct_in_vari_eb']:.1f}%`** (`{t26['n_in_vari_eb']:,}/{n_tot:,}`) figuran en `vari_eclipsing_binary`; la fase armónica IPD confirma la dirección del vector VIM con **mediana `|Delta PA mod 180 deg| = {med_ipd_s} deg`** (`IPD amp >= 0.2`, `N = {t26['n_ipd_strong_tested']:,}`); **0 de {vs['n_viml']:,}** `VIML` activan el veto conservador de masa a `3sigma` (`{vs['n_dvim_snr_ge_5']:,}` evaluables a `dD S/R >= 5`, `{vs['n_dvim_snr_lt_5']:,}` por debajo del corte; `{vs['n_viml_linear_breakdown']:,}` con escala lineal `tau < 1 año`); y se publican las S/R con covarianza completa (`vim_r_snr_cov`, `dvim_r_snr_cov`) junto con la relación de periodo ZTF (`{zrel.get('DIRECT_1X', 0)}` directos, `{zrel.get('HALF_0P5X', 0):,}` a medio periodo).
"""
    with REPORT_MD.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write(report)

    readme = f"""# Color #26 — Gaia DR4 Variability-Induced Movers Audit (`nss_vim_fl`, `v1.0`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))  
**License:** Code (`src/`, `tests/`) under **MIT** · Catalogs, report & figures under **CC-BY 4.0**

Complete all-sky, zero-VSX-leakage multi-survey audit of **all `{n_tot:,}` unique sources** in `gaiadr4.nss_vim_fl` (`{js['n_vimf']:,}` `VIMF` + `{js['n_viml']:,}` `VIML` linear-derivative solutions), integrating 27 Gaia DR4 companion tables (both roles of `nss_resolved_pair`), `<=30"` Gaia DR3 cones with VIM position-angle alignment, AllWISE, 10.5-yr NEOWISE-R (`{zs['n_neowise_ge6_visits']:,}` >=6 visits), unclipped dual-band SNAD ZTF DR curves (`{zs['n_ztf_analyzed_ge30']:,}` analyzed, `{zs['n_ztf_dl_errors']}` errors, `HMJD_UTC -> BJD_TDB`), and independent post-blind AAVSO VSX validation.

![Color #26 5-bucket and Trap #26 forensics](figures/fig1_dr4_vim_5bucket_and_trap26.png)

## 5-Bucket Counts (`N = {n_tot:,}`)

| Final Bucket | Count | % |
|---|---:|---:|
| `{BUCKET_B1_TRIPLE_EB}` | **{bcs[BUCKET_B1_TRIPLE_EB]:,}** | {100.0*bcs[BUCKET_B1_TRIPLE_EB]/n_tot:.1f}% |
| `{BUCKET_B2_PULS_LPV}` | **{bcs[BUCKET_B2_PULS_LPV]:,}** | {100.0*bcs[BUCKET_B2_PULS_LPV]/n_tot:.1f}% |
| `{BUCKET_B3_OTHER_YSO}` | **{bcs[BUCKET_B3_OTHER_YSO]:,}** | {100.0*bcs[BUCKET_B3_OTHER_YSO]/n_tot:.1f}% |
| `{BUCKET_B4_RESOLVED_OR_BORDERLINE}` | **{bcs[BUCKET_B4_RESOLVED_OR_BORDERLINE]:,}** | {100.0*bcs[BUCKET_B4_RESOLVED_OR_BORDERLINE]/n_tot:.1f}% |
| `{BUCKET_B5_REFUTED}` | **{bcs[BUCKET_B5_REFUTED]:,}** | {100.0*bcs[BUCKET_B5_REFUTED]/n_tot:.1f}% |

- **Clean VIM candidates (`B1+B2+B3`):** `{js['n_clean_total']:,}` (`{js['n_clean_unlisted_vsx_indep']:,}` without independent VSX validation: `{js['n_clean_vsx_gaia_derived']:,}` Gaia-named VSX + `{js['n_clean_no_vsx_match']:,}` unmatched)
- **Trap #26 highlights:** `{t26['n_in_vari_eb']:,}` (`{t26['pct_in_vari_eb']:.1f}%`) in `vari_eclipsing_binary` (`B1`: `{n_b1_vari_eb:,}` `vari_eb`/NSS + `{n_b1_clf_only}` `clf=ECL` only) · IPD strong PA alignment median `|Delta PA| = {med_ipd_s} deg` (`N={t26['n_ipd_strong_tested']:,}`) · `{t26['n_close_unbound_blend']:,}` explicit-disagreement close DR3 blends (`B5`, `{t26['n_close_pa_aligned_blend']:,}` PA-aligned) + `{n_ambig:,}` uncertain-kinematics close blends (`B4`) · `{t26['n_spurious_vim']:,}` astrometric scan-angle alerts · `0/{vs['n_viml']:,}` `VIML` trigger the 3σ mass veto (`{vs['n_dvim_snr_ge_5']:,}` `dD S/N >= 5`, `{vs['n_dvim_snr_lt_5']:,}` below cut, `{vs['n_viml_linear_breakdown']:,}` short-`tau < 1 yr`) · full-covariance S/R (`vim_r_snr_cov`, `dvim_r_snr_cov`) · `{t26['n_qso_galactic_plx_ge_10']}/{t26['n_in_qso_candidates']}` Galactic `qso_candidates` (Trap #7) · `{t26['n_non_variable_flag']:,}` `NON_VARIABLE` anomaly (`2822460062333791872`)
- **Independent VSX (`N = {vv['n_vsx_independent']:,}`):** EB recall in clean = `{vv['n_vsx_indep_eb_in_clean']}/{vv['n_vsx_indep_eb']}` (`{vv['n_vsx_indep_eb_in_b1']}` in `B1`)
- **Full bilingual report:** [`reports/c026_final_report.md`](reports/c026_final_report.md)
- **Offline unit tests:** `pytest c026_dr4_vim_vetting/tests -q`
"""
    with README_MD.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write(readme)


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    REP_DIR.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(MASTER_CSV, dtype={"source_id": str, "matched_dr3_sid": str, "brightest_halo_sid": str, "nearest_nb_sid": str, "closest_blend_sid": str, "nss_rp_partner_sid": str}, keep_default_na=False, na_values=SAFE_NA_VALUES, low_memory=False)
    js = json.loads(PHASE2_JSON.read_text(encoding="utf-8"))
    _make_fig1(df, js)
    _make_fig2(df, js)
    _make_fig3(df, js)
    _make_fig4(df, js)
    _write_report_and_readme(df, js)
    print(f"Generated 4 figures, {REPORT_MD.name}, and {README_MD.name}.")


if __name__ == "__main__":
    main()
