"""Step 7 (Phase 2): Multi-catalog novelty audit (Chen+20 ZTF, ASAS-SN, ATLAS, VSX, SIMBAD)
on all 74 strong candidates, plus 4-panel inspection card generation.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ztf_analysis as za
from step3_crossmatch_known import check_simbad_mirrors, query_simbad_tap, safe_str_col, vizier_batch_crossmatch

PROJECT_ROOT = Path(__file__).resolve().parents[1]
RAW_DIR = PROJECT_ROOT / "data" / "raw"
RAW_ZTF_DIR = RAW_DIR / "ztf_lc"
PROC_DIR = PROJECT_ROOT / "data" / "processed"
FIG_CAND_DIR = PROJECT_ROOT / "figures" / "candidates"

CANDIDATES_CSV = PROC_DIR / "phase2_strong_candidates.csv"
CONTROLS_CSV = PROC_DIR / "phase2_positive_controls.csv"
XMATCH_FULL_CSV = PROC_DIR / "valley_gold_crossmatched.csv"
AUDITED_CSV = PROC_DIR / "phase2_strong_candidates_audited.csv"
AUDIT_SUMMARY_JSON = PROC_DIR / "phase2_audit_summary.json"


def is_lunar_or_month_alias(period_d: float) -> bool:
    """Flag ~1.035 d (1 - 1/29.53 d^-1) and ~29.5 d synodic aliases or unphysical duty cycles."""
    if not np.isfinite(period_d) or period_d <= 0.0:
        return False
    f = 1.0 / period_d
    # 1 - 1/29.53 = 0.9661 d^-1 (P=1.035 d); 1/29.53 = 0.03386 d^-1 (P=29.53 d)
    if abs(f - 0.9661) < 0.008 or abs(f - 1.0339) < 0.008:
        return True
    if 27.0 <= period_d <= 32.0:
        return True
    return False


def make_4panel_card(
    row: pd.Series,
    df_all_gold: pd.DataFrame,
    out_png: Path,
    title_prefix: str,
    override_period: float | None = None,
) -> None:
    """Generate a 4-panel diagnostic inspection card for one source."""
    sid = int(row["source_id"])
    df_raw = pd.read_csv(RAW_ZTF_DIR / f"{sid}.csv")
    cleaned = za.clean_and_align_ztf(df_raw)
    zg = cleaned["zg"]
    zr = cleaned["zr"]
    comb = cleaned["combined"]

    t = comb["hjd"].to_numpy(dtype=np.float64)
    y = comb["y_rel"].to_numpy(dtype=np.float64)
    e = comb["magerr"].to_numpy(dtype=np.float64)

    ls_spec = za.run_lomb_scargle(t, y, e, return_spectrum=True)
    bls_spec = za.run_bls_eclipses(t, y, e, return_spectrum=True)

    # Choose period to fold on
    if override_period is not None and np.isfinite(override_period):
        fold_p = float(override_period)
        fold_src = "Known/Override"
    else:
        bls_duty = float(row.get("bls_duration_d", np.nan)) / max(float(row.get("bls_period", 1.0)), 1e-6)
        use_bls = (
            bool(row.get("class_B_eclipsing_bls", False))
            and np.isfinite(bls_duty)
            and (bls_duty <= 0.25)
            and not is_lunar_or_month_alias(float(row.get("bls_period", np.nan)))
        )
        if use_bls:
            fold_p = float(row["bls_period"])
            fold_src = "BLS"
        elif np.isfinite(row.get("ls_nonalias_period_comb", np.nan)) and float(row.get("ls_nonalias_fap_comb", 1.0)) < 1e-4:
            fold_p = float(row["ls_nonalias_period_comb"])
            fold_src = "LS"
        elif np.isfinite(row.get("bls_period", np.nan)):
            fold_p = float(row["bls_period"])
            fold_src = "BLS"
        else:
            fold_p = 1.0
            fold_src = "None"

    t0_ref = float(row["bls_t0"]) if np.isfinite(row.get("bls_t0", np.nan)) else float(np.min(t))

    fig, axes = plt.subplots(2, 2, figsize=(14.0, 9.2))
    ax_lc, ax_per, ax_fold, ax_cmd = axes[0, 0], axes[0, 1], axes[1, 0], axes[1, 1]

    # Panel 1: Raw ZTF light curve (zg & zr)
    if not zg.empty:
        ax_lc.errorbar(
            zg["mjd"], zg["mag"], yerr=zg["magerr"], fmt="o", ms=2.8, alpha=0.65,
            color="#16a34a", elinewidth=0.6, label=f"ZTF zg (N={len(zg)})"
        )
    if not zr.empty:
        ax_lc.errorbar(
            zr["mjd"], zr["mag"], yerr=zr["magerr"], fmt="s", ms=2.8, alpha=0.65,
            color="#dc2626", elinewidth=0.6, label=f"ZTF zr (N={len(zr)})"
        )
    ax_lc.invert_yaxis()
    ax_lc.set_xlabel("MJD (days)")
    ax_lc.set_ylabel("ZTF Magnitude (mag)")
    ax_lc.set_title("1. ZTF Light Curve (catflags == 0, no faint clipping)")
    ax_lc.grid(True, alpha=0.25)
    ax_lc.legend(loc="best", fontsize=8)

    # Panel 2: LS & BLS Periodograms
    if "freq" in ls_spec:
        p_ls = 1.0 / ls_spec["freq"]
        ax_per.plot(p_ls, ls_spec["power"], color="#2563eb", lw=0.7, alpha=0.8, label="LS power")
    if "short_periods" in bls_spec and bls_spec["short_periods"] is not None:
        sp_p = bls_spec["short_periods"]
        sp_pwr = bls_spec["short_power"]
        # Normalize BLS power slightly for joint display
        if np.max(sp_pwr) > 0:
            ax_per.plot(sp_p, sp_pwr / np.max(sp_pwr) * 0.9, color="#d97706", lw=0.6, alpha=0.65, label="BLS short (norm)")
    if "med_periods" in bls_spec and bls_spec["med_periods"] is not None:
        mp_p = bls_spec["med_periods"]
        mp_pwr = bls_spec["med_power"]
        if np.max(mp_pwr) > 0:
            ax_per.plot(mp_p, mp_pwr / np.max(mp_pwr) * 0.9, color="#9333ea", lw=0.6, alpha=0.55, label="BLS med (norm)")

    ax_per.axvline(1.0, color="#6b7280", ls=":", lw=1.0, label="1 d / 0.5 d aliases")
    ax_per.axvline(0.5, color="#6b7280", ls=":", lw=1.0)
    if np.isfinite(fold_p) and fold_p > 0:
        ax_per.axvline(fold_p, color="#dc2626", ls="--", lw=1.4, label=f"Selected P={fold_p:.6f} d ({fold_src})")
    ax_per.set_xscale("log")
    ax_per.set_xlim(0.04, 40.0)
    ax_per.set_xlabel("Period (days, log scale)")
    ax_per.set_ylabel("Power / Norm. BLS SR")
    ax_per.set_title("2. Lomb-Scargle & BLS Periodograms")
    ax_per.grid(True, alpha=0.25, which="both")
    ax_per.legend(loc="upper right", fontsize=7.5)

    # Panel 3: Phase-folded curve on [0, 2]
    for label, sub, col, mkr in [
        ("zg", zg, "#16a34a", "o"),
        ("zr", zr, "#dc2626", "s"),
    ]:
        if sub.empty:
            continue
        t_b = sub["hjd"].to_numpy(dtype=np.float64)
        y_b = sub["mag"].to_numpy(dtype=np.float64) - float(sub["mag"].median())
        e_b = sub["magerr"].to_numpy(dtype=np.float64)
        ph = ((t_b - t0_ref) / fold_p) % 1.0
        ph2 = np.concatenate([ph, ph + 1.0])
        y2 = np.concatenate([y_b, y_b])
        e2 = np.concatenate([e_b, e_b])
        ax_fold.errorbar(
            ph2, y2, yerr=e2, fmt=mkr, ms=2.5, alpha=0.45, color=col, elinewidth=0.5, label=f"{label} rel"
        )

    # Binned median curve across phase
    ph_c = ((t - t0_ref) / fold_p) % 1.0
    bins = np.linspace(0.0, 1.0, 31)
    bin_centers = 0.5 * (bins[:-1] + bins[1:])
    bin_meds = [np.median(y[(ph_c >= bins[i]) & (ph_c < bins[i + 1])]) if np.any((ph_c >= bins[i]) & (ph_c < bins[i + 1])) else np.nan for i in range(len(bins) - 1)]
    bin_c2 = np.concatenate([bin_centers, bin_centers + 1.0])
    bin_m2 = np.concatenate([bin_meds, bin_meds])
    ax_fold.plot(bin_c2, bin_m2, "-o", ms=3.5, color="black", lw=1.3, label="Binned median", zorder=5)

    ax_fold.invert_yaxis()
    ax_fold.set_xlim(0.0, 2.0)
    ax_fold.set_xlabel(f"Phase (P = {fold_p:.6f} d, epoch t0 = {t0_ref:.4f})")
    ax_fold.set_ylabel(r"$\Delta$ mag (relative to band median)")
    ax_fold.set_title("3. Phase-Folded Light Curve [0, 2]")
    ax_fold.grid(True, alpha=0.25)
    ax_fold.legend(loc="best", fontsize=8)

    # Panel 4: Valley CMD position + metadata box
    ax_cmd.scatter(
        df_all_gold["bp_rp"], df_all_gold["M_G"], s=14, color="#94a3b8", alpha=0.65, label="Gold Valley (N=312)"
    )
    ax_cmd.scatter(
        [row["bp_rp"]], [row["M_G"]], s=170, color="#dc2626", marker="*", edgecolor="black", lw=0.8, zorder=5,
        label=f"Target {sid}"
    )
    ax_cmd.set_xlim(0.15, 1.65)
    ax_cmd.set_ylim(14.5, 2.8)
    ax_cmd.set_xlabel(r"$G_{\mathrm{BP}} - G_{\mathrm{RP}}$ (mag)")
    ax_cmd.set_ylabel(r"$M_G$ (mag)")
    ax_cmd.set_title("4. CMD Context & Physical / Audit Summary")
    ax_cmd.grid(True, alpha=0.25)
    ax_cmd.legend(loc="upper right", fontsize=8)

    ra_str = f"{row['ra_j2000']:.5f}" if "ra_j2000" in row and pd.notna(row["ra_j2000"]) else f"{row['ra']:.5f}"
    dec_str = f"{row['dec_j2000']:.5f}" if "dec_j2000" in row and pd.notna(row["dec_j2000"]) else f"{row['dec']:.5f}"
    meta_txt = "\n".join(
        [
            f"Gaia DR3 {sid}",
            f"J2000: ({ra_str}, {dec_str})",
            f"G={row['phot_g_mean_mag']:.2f}, C={row['bp_rp']:.3f}, M_G={row['M_G']:.2f}±{row['sigma_M_G']:.2f}",
            f"RUWE={row['ruwe']:.2f}, v_tan={row['v_tan_kms']:.1f} km/s",
            f"N_comb={int(len(comb))}, chi2_red={row.get('chi2_red_comb', np.nan):.2f}, n_5sig_fade={int(row.get('n_faint_5sig_comb', 0))}",
            f"LS P={row.get('ls_nonalias_period_comb', np.nan):.5f}d (FAP={row.get('ls_nonalias_fap_comb', np.nan):.2e})",
            f"BLS P={row.get('bls_period', np.nan):.5f}d (SDE={row.get('bls_sde', np.nan):.1f}, dur={row.get('bls_duration_d', np.nan):.3f}d)",
            f"Audit: {row.get('novelty_status', 'CONTROL')}",
        ]
    )
    ax_cmd.text(
        0.03,
        0.04,
        meta_txt,
        transform=ax_cmd.transAxes,
        fontsize=8.2,
        verticalalignment="bottom",
        family="monospace",
        bbox={"boxstyle": "round,pad=0.4", "facecolor": "#f8fafc", "edgecolor": "#cbd5e1", "alpha": 0.94},
    )

    fig.suptitle(f"{title_prefix} — Gaia DR3 {sid}", fontsize=13, fontweight="bold")
    plt.tight_layout(rect=[0, 0, 1, 0.965])
    out_png.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(out_png, dpi=170)
    plt.close(fig)


def main() -> None:
    """Cross-match strong Phase 2 candidates against literature catalogs and save 4-panel cards."""
    parser = argparse.ArgumentParser(description="Audit 74 strong Phase 2 candidates and generate 4-panel cards.")
    parser.add_argument("--force", action="store_true", help="Re-query VizieR catalogs.")
    args = parser.parse_args()

    cand = pd.read_csv(CANDIDATES_CSV)
    df_all = pd.read_csv(XMATCH_FULL_CSV)
    df_ctrl = pd.read_csv(CONTROLS_CSV)

    print(f"Auditing {len(cand)} strong Phase 2 candidates on vizier.idia.ac.za...")

    # 1. Chen et al. (2020) ZTF Periodic Variables: J/ApJS/249/18/table2 & table3
    chen_matches: dict[int, tuple[str, float, float]] = {}
    for tbl_id, cache_name in [
        ("J/ApJS/249/18/table2", "xmatch_p2_chen20_t2.csv"),
        ("J/ApJS/249/18/table3", "xmatch_p2_chen20_t3.csv"),
    ]:
        df_ch = vizier_batch_crossmatch(
            cand, "ra_j2000", "dec_j2000", tbl_id, 3.0, RAW_DIR / cache_name, force=args.force
        )
        if not df_ch.empty:
            df_ch = df_ch.sort_values("_r").drop_duplicates(subset=["target_source_id"])
            for _, r in df_ch.iterrows():
                sid = int(r["target_source_id"])
                sep = float(r["_r"])
                per = pd.to_numeric(r.get("Per"), errors="coerce")
                ident = str(r.get("ID", r.get("Seq", tbl_id)))
                if sid not in chen_matches or sep < chen_matches[sid][1]:
                    chen_matches[sid] = (ident, sep, float(per) if np.isfinite(per) else np.nan)

    cand["chen20_id"] = [chen_matches[int(s)][0] if int(s) in chen_matches else "" for s in cand["source_id"]]
    cand["chen20_sep_arcsec"] = [chen_matches[int(s)][1] if int(s) in chen_matches else np.nan for s in cand["source_id"]]
    cand["chen20_period"] = [chen_matches[int(s)][2] if int(s) in chen_matches else np.nan for s in cand["source_id"]]
    cand["in_chen20_ztf"] = cand["source_id"].astype(int).isin(chen_matches.keys())

    # 2. ASAS-SN II/366/catv2021 (J2000, 5.0 arcsec)
    df_as = vizier_batch_crossmatch(
        cand, "ra_j2000", "dec_j2000", "II/366/catv2021", 5.0, RAW_DIR / "xmatch_p2_asassn.csv", force=args.force
    )
    if not df_as.empty:
        df_as = df_as.sort_values("_r").drop_duplicates(subset=["target_source_id"])
        as_sub = pd.DataFrame(
            {
                "source_id": df_as["target_source_id"].astype(np.int64),
                "asassn_id": safe_str_col(df_as, "ASASSN-V"),
                "asassn_type": safe_str_col(df_as, "Type"),
                "asassn_period": pd.to_numeric(df_as.get("Per"), errors="coerce"),
                "asassn_sep_arcsec": pd.to_numeric(df_as["_r"], errors="coerce"),
            }
        )
        cand = cand.merge(as_sub, on="source_id", how="left")
    else:
        for col in ["asassn_id", "asassn_type", "asassn_period", "asassn_sep_arcsec"]:
            cand[col] = np.nan
    cand["in_asassn_5arcsec"] = cand["asassn_sep_arcsec"].notna() & (cand["asassn_sep_arcsec"] <= 5.0)

    # 3. ATLAS Heinze et al. (2018) J/AJ/156/241/table4 (J2000, 3.0 arcsec)
    df_at = vizier_batch_crossmatch(
        cand, "ra_j2000", "dec_j2000", "J/AJ/156/241/table4", 3.0, RAW_DIR / "xmatch_p2_atlas.csv", force=args.force
    )
    if not df_at.empty:
        df_at = df_at.sort_values("_r").drop_duplicates(subset=["target_source_id"])
        at_sub = pd.DataFrame(
            {
                "source_id": df_at["target_source_id"].astype(np.int64),
                "atlas_id": safe_str_col(df_at, "ATOID"),
                "atlas_period": pd.to_numeric(df_at.get("fp-lngfitper"), errors="coerce"),
                "atlas_sep_arcsec": pd.to_numeric(df_at["_r"], errors="coerce"),
            }
        )
        cand = cand.merge(at_sub, on="source_id", how="left")
    else:
        for col in ["atlas_id", "atlas_period", "atlas_sep_arcsec"]:
            cand[col] = np.nan
    cand["in_atlas_3arcsec"] = cand["atlas_sep_arcsec"].notna() & (cand["atlas_sep_arcsec"] <= 3.0)

    # 4. Double-check VSX up to 5 arcsec
    df_vsx5 = vizier_batch_crossmatch(
        cand, "ra_j2000", "dec_j2000", "B/vsx/vsx", 5.0, RAW_DIR / "xmatch_p2_vsx5.csv", force=args.force
    )
    if not df_vsx5.empty:
        df_vsx5 = df_vsx5.sort_values("_r").drop_duplicates(subset=["target_source_id"])
        vsx_sub = pd.DataFrame(
            {
                "source_id": df_vsx5["target_source_id"].astype(np.int64),
                "vsx_5arcsec_name": safe_str_col(df_vsx5, "Name"),
                "vsx_5arcsec_sep": pd.to_numeric(df_vsx5["_r"], errors="coerce"),
            }
        )
        cand = cand.merge(vsx_sub, on="source_id", how="left")
    else:
        cand["vsx_5arcsec_name"] = ""
        cand["vsx_5arcsec_sep"] = np.nan
    cand["in_vsx_5arcsec"] = cand["vsx_5arcsec_sep"].notna()

    # 5. Re-check SIMBAD mirrors
    simbad_url, simbad_note = check_simbad_mirrors()
    print(simbad_note)
    if simbad_url is not None:
        df_sim = query_simbad_tap(cand, simbad_url, RAW_DIR / "xmatch_p2_simbad.csv", force=args.force)
        if not df_sim.empty:
            cand = cand.merge(df_sim, on="source_id", how="left")
    else:
        for col in ["simbad_main_id", "simbad_otype", "simbad_nbref", "simbad_sep_arcsec"]:
            cand[col] = np.nan

    # Novelty classification
    in_other = (
        cand["in_chen20_ztf"]
        | cand["in_asassn_5arcsec"]
        | cand["in_atlas_3arcsec"]
        | cand["in_vsx_5arcsec"]
    )
    cand["novelty_status"] = np.where(
        in_other, "IN_OTHER_SURVEY_NOT_VSX", "GENUINELY_UNCATALOGUED_CANDIDATE"
    )

    # Physical clean-signal score to rank Top 12 for visual inspection
    bls_duty = cand["bls_duration_d"] / cand["bls_period"].clip(lower=1e-6)
    clean_bls = (
        cand["class_B_eclipsing_bls"]
        & (bls_duty <= 0.25)
        & (~cand["bls_period"].apply(is_lunar_or_month_alias))
    )
    clean_ls = (
        cand["class_A_periodic_ls"]
        & (~cand["ls_nonalias_period_comb"].apply(is_lunar_or_month_alias))
    )
    clean_c = (
        (cand["n_faint_5sig_comb"] >= 5) & (cand["max_fade_mag_comb"] >= 0.40)
    ) | (cand["max_bright_mag_comb"] >= 0.50)

    cand["clean_bls_flag"] = clean_bls
    cand["clean_ls_flag"] = clean_ls
    cand["clean_fade_or_bright_flag"] = clean_c

    # Score balances physical cleanliness + novelty + significance
    cand["rank_score"] = (
        (cand["novelty_status"] == "GENUINELY_UNCATALOGUED_CANDIDATE").astype(float) * 100.0
        + clean_ls.astype(float) * 40.0
        + clean_bls.astype(float) * 35.0
        + clean_c.astype(float) * 25.0
        + np.minimum(-np.log10(cand["ls_nonalias_fap_comb"].clip(lower=1e-30)), 30.0)
        + np.minimum(cand["bls_sde"].fillna(0.0), 30.0) * 0.5
        + np.minimum(cand["n_faint_5sig_comb"].fillna(0.0), 30.0) * 0.8
    )
    cand = cand.sort_values("rank_score", ascending=False).reset_index(drop=True)
    cand.to_csv(AUDITED_CSV, index=False)

    audit_summary = {
        "total_strong_candidates": int(len(cand)),
        "simbad_available": bool(simbad_url is not None),
        "simbad_note": simbad_note,
        "in_chen20_ztf": int(cand["in_chen20_ztf"].sum()),
        "in_asassn_5arcsec": int(cand["in_asassn_5arcsec"].sum()),
        "in_atlas_3arcsec": int(cand["in_atlas_3arcsec"].sum()),
        "in_vsx_5arcsec": int(cand["in_vsx_5arcsec"].sum()),
        "novelty_counts": {k: int(v) for k, v in cand["novelty_status"].value_counts().items()},
        "clean_signal_counts": {
            "clean_ls": int(clean_ls.sum()),
            "clean_bls_duty_le_0p25": int(clean_bls.sum()),
            "clean_fades_or_bright": int(clean_c.sum()),
        },
    }
    with open(AUDIT_SUMMARY_JSON, "w", encoding="utf-8") as f:
        json.dump(audit_summary, f, indent=2)

    print("Audit summary:")
    print(json.dumps(audit_summary, indent=2))

    # Generate 1 positive control card (SDSS J154846.00+405728.8 -> 1383821420340997248)
    ctrl_sid = 1383821420340997248
    ctrl_gaia = df_all[df_all["source_id"] == ctrl_sid].iloc[0].copy()
    ctrl_val = df_ctrl[df_ctrl["source_id"] == ctrl_sid].iloc[0]
    for col in ["vsx_period", "bls_sde", "bls_depth_mag", "bls_period", "ls_nonalias_period"]:
        ctrl_gaia[col] = ctrl_val[col]
    ctrl_gaia["ls_nonalias_period_comb"] = ctrl_val["ls_nonalias_period"]
    ctrl_gaia["ls_nonalias_fap_comb"] = ctrl_val["ls_nonalias_fap"]
    ctrl_gaia["chi2_red_comb"] = ctrl_val["chi2_red"]
    ctrl_gaia["novelty_status"] = f"CONTROL ({ctrl_val['vsx_name']} {ctrl_val['vsx_type']})"
    make_4panel_card(
        ctrl_gaia,
        df_all,
        FIG_CAND_DIR / f"control_{ctrl_sid}.png",
        title_prefix=f"Positive Control ({ctrl_val['vsx_name']})",
        override_period=float(ctrl_val["vsx_period"]),
    )

    # Generate Top 12 candidate cards
    top12 = cand.head(12)
    print("\nGenerating Top 12 candidate 4-panel cards:")
    for rank, (_, r) in enumerate(top12.iterrows(), 1):
        sid = int(r["source_id"])
        out_png = FIG_CAND_DIR / f"cand_{rank:02d}_{sid}.png"
        make_4panel_card(
            r,
            df_all,
            out_png,
            title_prefix=f"Candidate #{rank} [{r['novelty_status']}]",
        )
        print(f"  #{rank:02d}: {sid} -> {out_png.name} (score={r['rank_score']:.1f})")


if __name__ == "__main__":
    main()
