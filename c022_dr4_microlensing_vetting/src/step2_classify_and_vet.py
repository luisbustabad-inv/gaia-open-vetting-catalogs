"""Phase 2 (Color #22): Classify all 1,360 Gaia DR4 microlensing candidates & benchmark blindly.

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path
from typing import Any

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
    GAIA_DR4_TABLE_B1_MASS_MSUN,
    KACZMAREK26_CANDIDATES,
    SAFE_NA_VALUES,
    classify_blind_microlens,
    classify_dr4_microlens_candidate,
    classify_gsa_alert_family,
    classify_vsx_microlens_family,
    sanitize_json,
)

C22_ROOT = Path(__file__).resolve().parents[1]
REPO_ROOT = C22_ROOT.parent
PROC_DIR = C22_ROOT / "data" / "processed"
RAW_DIR = C22_ROOT / "data" / "raw"
REPORTS_DIR = C22_ROOT / "reports"

PHASE1_CSV = PROC_DIR / "c022_phase1_raw_metrics.csv"
PHASE1_JSON = PROC_DIR / "phase1_summary.json"
MASTER_CSV = PROC_DIR / "color22_dr4_microlensing_master.csv"
DARK_LENS_CSV = PROC_DIR / "c022_dark_lens_and_astrometric_candidates.csv"
DIRECT_MASS_CSV = PROC_DIR / "c022_direct_gould_masses.csv"
LIT_COMPANION_CSV = PROC_DIR / "c022_literature_companion_candidates.csv"
PHASE2_JSON = REPORTS_DIR / "c022_phase2_summary.json"


def _load_dr3_neighbor_map(df: pd.DataFrame) -> dict[str, set[str]]:
    """Map each DR4 source_id to DR3 candidate IDs (<= 2.0\" from dr3_neighbourhood + matched_dr3_ml_sid)."""
    nb_map: dict[str, set[str]] = {}
    nb_path = RAW_DIR / "dr4_companions" / "dr3_neighbourhood.csv"
    if nb_path.exists() and nb_path.stat().st_size > 20:
        try:
            ndf = pd.read_csv(
                nb_path,
                dtype={"source_id": str, "dr3_source_id": str},
                keep_default_na=False,
                na_values=SAFE_NA_VALUES,
            )
            ang = pd.to_numeric(ndf["angular_distance"], errors="coerce")
            for s4, s3, d_mas in zip(ndf["source_id"], ndf["dr3_source_id"], ang):
                s4s, s3s = str(s4).strip(), str(s3).strip()
                if s4s and s3s.isdigit() and pd.notna(d_mas) and float(d_mas) <= 2000.0:
                    nb_map.setdefault(s4s, set()).add(s3s)
        except Exception:
            pass
    if "matched_dr3_ml_sid" in df.columns:
        for s4, s3 in zip(df["source_id"], df["matched_dr3_ml_sid"]):
            s4s, s3s = str(s4).strip(), str(s3).strip()
            if s4s and s3s.isdigit():
                nb_map.setdefault(s4s, set()).add(s3s)
    return nb_map


def _find_prior_overlaps(
    source_ids: set[str],
    dr3_neighbor_map: dict[str, set[str]] | None = None,
) -> dict[str, list[str]]:
    """Check DR4 IDs (and <=2.0\" DR3 neighbor IDs) strictly against git-tracked c001-c021 CSVs."""
    overlaps: dict[str, list[str]] = {sid: [] for sid in source_ids}
    dr3_to_dr4: dict[str, set[str]] = {}
    if dr3_neighbor_map:
        for s4, s3_set in dr3_neighbor_map.items():
            if s4 in source_ids:
                for s3 in s3_set:
                    dr3_to_dr4.setdefault(s3, set()).add(s4)
    query_ids = source_ids | set(dr3_to_dr4.keys())

    patterns = [
        ("c001", "c001_hr_valley_eclipsers/data/processed/*.csv"),
        ("c002", "c002_wd_ir/data/processed/*.csv"),
        ("c003", "c003_gaia_eb_vetting/data/processed/*.csv"),
        ("c004", "c004_debris_disk_vetting/data/processed/*.csv"),
        ("c005", "c005_highlat_yso_vetting/data/processed/*.csv"),
        ("c006", "c006_gaia_cv_vetting/data/processed/*.csv"),
        ("c007", "c007_gaia_syst_vetting/data/processed/*.csv"),
        ("c008", "c008_100pc_wd_eclipse_sweep/data/processed/color8_100pc_wd_master.csv"),
        ("c009", "c009_100_200pc_wd_eclipse_sweep/data/processed/color9_*.csv"),
        ("c010", "c010_gaia_agn_interlopers/data/processed/*master*.csv"),
        ("c011", "c011_gaia_compact_companions/data/processed/*master*.csv"),
        ("c012", "c012_wd_ultrashort_bls_sweep/data/processed/c012_candidates_master.csv"),
        ("c013", "c013_gaia_rcb_vetting/data/processed/*master*.csv"),
        ("c014", "c014_gaia_ml_wd_vetting/data/processed/*master*.csv"),
        ("c015", "c015_wd_exoplanet_transit_sweep/data/processed/c015_candidates_master.csv"),
        ("c016", "c016_hotsd_compact_binaries/data/processed/*master*.csv"),
        ("c017", "c017_gaia_sb1_dark_companions/data/processed/*master*.csv"),
        ("c018", "c018_wd_200_400pc_megasweep/data/processed/*master*.csv"),
        ("c019", "c019_hotsd_candidates_megasweep/data/processed/*master*.csv"),
        ("c020", "c020_dr4_exoplanet_transit_vetting/data/processed/*master*.csv"),
        ("c021", "c021_dr4_bh_candidates_vetting/data/processed/*master*.csv"),
    ]
    for label, pat in patterns:
        hits_dr4: set[str] = set()
        for fp in REPO_ROOT.glob(pat):
            try:
                hdr = pd.read_csv(fp, nrows=0).columns
                id_col = "source_id" if "source_id" in hdr else ("dr3_source_id" if "dr3_source_id" in hdr else None)
                if not id_col:
                    continue
                vals = pd.read_csv(fp, usecols=[id_col], dtype={id_col: str}, keep_default_na=False, na_values=SAFE_NA_VALUES)[id_col]
                for s in vals.astype(str).str.strip():
                    if s in query_ids:
                        if s in source_ids:
                            hits_dr4.add(s)
                        for s4 in dr3_to_dr4.get(s, ()):
                            hits_dr4.add(s4)
            except Exception:
                continue
        for s in hits_dr4:
            overlaps[s].append(label)
    return overlaps


def _bool_col(df: pd.DataFrame, col: str) -> pd.Series:
    if col not in df.columns:
        return pd.Series(False, index=df.index)
    return df[col].astype(str).str.strip().str.lower().isin(("true", "1", "1.0", "yes"))


def _bucket_rank(b: str) -> int:
    return {
        BUCKET_CLEAN_ASTROMETRIC_OR_LONG_TE_DARK_LENS: 1,
        BUCKET_CLEAN_STANDARD_PHOTOMETRIC_MICROLENS: 2,
        BUCKET_CROWDED_BLEND_OR_AMBIGUOUS_FOLLOWUP: 3,
        BUCKET_REPEATING_ERUPTIVE_OR_VARIABLE_IMPOSTOR: 4,
        BUCKET_DEGENERATE_PINNED_OR_SCANANGLE_ARTIFACT: 5,
    }.get(b, 9)


def main() -> None:
    if not PHASE1_CSV.exists():
        raise FileNotFoundError(f"Missing Phase 1 table: {PHASE1_CSV}")
    df = pd.read_csv(PHASE1_CSV, dtype={"source_id": str, "matched_dr3_ml_sid": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
    assert len(df) == 1360 and df["source_id"].nunique() == 1360
    assert all(s.isdigit() and len(s) >= 15 for s in df["source_id"])

    dr3_nb_map = _load_dr3_neighbor_map(df)
    overlaps = _find_prior_overlaps(set(df["source_id"].tolist()), dr3_nb_map)
    records = df.to_dict(orient="records")

    blind_cls, buckets, subclasses, covs, ev_tags, ov_strs, vsx_fams, gsa_fams = [], [], [], [], [], [], [], []
    for rec in records:
        blind_cls.append(classify_blind_microlens(rec))
        b, sc, cov, tags = classify_dr4_microlens_candidate(rec)
        buckets.append(b)
        subclasses.append(sc)
        covs.append(cov)
        ev_tags.append(tags)
        ov_strs.append(",".join(overlaps.get(str(rec["source_id"]), [])))
        vsx_fams.append(classify_vsx_microlens_family(rec.get("vsx_type", ""), rec.get("vsx_name", "")))
        gsa_fams.append(classify_gsa_alert_family(rec.get("gsa_class", ""), rec.get("gsa_comment", "")))

    add = pd.DataFrame({
        "blind_class": blind_cls,
        "final_bucket": buckets,
        "sub_class": subclasses,
        "vetting_coverage": covs,
        "evidence_tags": ev_tags,
        "vsx_family": vsx_fams,
        "gsa_family": gsa_fams,
        "prior_series_overlap": ov_strs,
    }, index=df.index)
    df = pd.concat([df.copy(), add], axis=1)

    # External-audit diagnostic, traceability & literature cross-match columns.
    df["ir_clean_coverage"] = _bool_col(df, "neowise_ir_vetted") & ~_bool_col(df, "neo_crowded_6arc")
    df["close_neighbor_missing_g"] = (
        (pd.to_numeric(df["nearest_nbr_arcsec"], errors="coerce") <= 2.5)
        & pd.to_numeric(df["nearest_nbr_gmag"], errors="coerce").isna()
    )
    df["long_only_review"] = (
        (df["final_bucket"] == BUCKET_CLEAN_ASTROMETRIC_OR_LONG_TE_DARK_LENS)
        & ~_bool_col(df, "astrom_theta_e_valid")
    )
    df["variable_source_or_uncertain_vsx_flag"] = df["evidence_tags"].astype(str).str.contains(
        "VSX_PERIODIC_VARIABLE_SOURCE|VSX_UNCERTAIN_GAIA_ALERT_TAG", regex=True
    )
    sids_list = df["source_id"].astype(str).tolist()
    df["in_gaia_dr4_table_b1"] = [s in GAIA_DR4_TABLE_B1_MASS_MSUN for s in sids_list]
    df["gaia_dr4_b1_median_mass_msun"] = [GAIA_DR4_TABLE_B1_MASS_MSUN.get(s, float("nan")) for s in sids_list]
    df["kaczmarek26_name"] = [KACZMAREK26_CANDIDATES[s]["name"] if s in KACZMAREK26_CANDIDATES else "" for s in sids_list]
    df["kaczmarek26_tier"] = [KACZMAREK26_CANDIDATES[s]["tier"] if s in KACZMAREK26_CANDIDATES else "" for s in sids_list]
    df["kaczmarek26_mass_msun"] = [KACZMAREK26_CANDIDATES[s]["mass_msun"] if s in KACZMAREK26_CANDIDATES else float("nan") for s in sids_list]
    df["kaczmarek26_err_minus_msun"] = [KACZMAREK26_CANDIDATES[s]["err_minus"] if s in KACZMAREK26_CANDIDATES else float("nan") for s in sids_list]
    df["kaczmarek26_err_plus_msun"] = [KACZMAREK26_CANDIDATES[s]["err_plus"] if s in KACZMAREK26_CANDIDATES else float("nan") for s in sids_list]

    entry_modes: list[str] = []
    caution_flags: list[str] = []
    m_num = pd.to_numeric(df["m_lens_msun"], errors="coerce")
    th_ok_s = _bool_col(df, "astrom_theta_e_valid")
    th_neg_s = _bool_col(df, "theta_e_negative")
    c3_num = pd.to_numeric(df["paczynski3_chi2_dof"], errors="coerce")
    z_unp = pd.to_numeric(df["ztf_in_event_color_diff"], errors="coerce") if "ztf_in_event_color_diff" in df.columns else pd.Series(float("nan"), index=df.index)
    z_p12 = pd.to_numeric(df["ztf_in_event_paired_color_diff_12h"], errors="coerce") if "ztf_in_event_paired_color_diff_12h" in df.columns else pd.Series(float("nan"), index=df.index)
    for i, sid in enumerate(sids_list):
        if df["final_bucket"].iat[i] == BUCKET_CLEAN_ASTROMETRIC_OR_LONG_TE_DARK_LENS:
            if pd.notna(m_num.iat[i]):
                entry_modes.append("DIRECT_MASS_AND_THETA_E")
            elif bool(th_ok_s.iat[i]):
                entry_modes.append("VALID_THETA_E_NO_DIRECT_MASS")
            else:
                entry_modes.append("LONG_TE_ONLY_REVIEW")
        else:
            entry_modes.append("")
        cfl: list[str] = []
        if bool(df["long_only_review"].iat[i]):
            cfl.append("LONG_TE_ONLY_NO_VALID_THETA_E")
        if bool(th_neg_s.iat[i]):
            cfl.append("NEGATIVE_THETA_E")
        if pd.notna(c3_num.iat[i]) and float(c3_num.iat[i]) > 3.0:
            cfl.append("HIGH_ASTROM_CHI2_DOF")
        if bool(df["close_neighbor_missing_g"].iat[i]):
            cfl.append("CLOSE_NEIGHBOR_MISSING_GMAG")
        if bool(_bool_col(df, "neo_crowded_6arc").iat[i]):
            cfl.append("NEOWISE_CROWDED_6ARC")
        if bool(df["variable_source_or_uncertain_vsx_flag"].iat[i]):
            cfl.append("VARIABLE_OR_UNCERTAIN_VSX_TAG")
        if sid == "5304738163418696192":
            cfl.append("SINGLE_TRANSIT_SENSITIVE_FIT_CAUTION")
        if sid in ("2078420406388651520", "5241832384471956480"):
            cfl.append("LINEAR_ACCEL_ALTERNATIVE_CAUTION")
        if pd.notna(z_unp.iat[i]) and float(z_unp.iat[i]) > 0.20 and pd.notna(z_p12.iat[i]) and float(z_p12.iat[i]) <= 0.08:
            cfl.append("PAIRED_12H_ACHROMATIC")
        caution_flags.append(",".join(cfl))
    df["priority_entry_mode"] = entry_modes
    df["priority_caution_flags"] = caution_flags

    # Priority ordering: direct mass -> valid theta_E (by SNR) -> long-tE-only review.
    df["_rank"] = [_bucket_rank(b) for b in df["final_bucket"]]
    df["_has_direct_mass"] = pd.to_numeric(df["m_lens_msun"], errors="coerce").notna().astype(int)
    df["_theta_e_valid"] = _bool_col(df, "astrom_theta_e_valid").astype(int)
    df["_mlens_sort"] = pd.to_numeric(df["m_lens_msun"], errors="coerce").fillna(-1.0)
    df["_theta_snr_sort"] = np.where(
        _bool_col(df, "astrom_theta_e_valid").to_numpy(),
        pd.to_numeric(df["theta_e_snr"], errors="coerce").fillna(-1.0).to_numpy(),
        -1.0,
    )
    df["_te_sort"] = pd.to_numeric(df["te_used_d"], errors="coerce").fillna(-1.0)
    df = (
        df.sort_values(
            ["_rank", "_has_direct_mass", "_theta_e_valid", "_mlens_sort", "_theta_snr_sort", "_te_sort"],
            ascending=[True, False, False, False, False, False],
        )
        .drop(columns=["_rank", "_has_direct_mass", "_theta_e_valid", "_mlens_sort", "_theta_snr_sort", "_te_sort"])
        .reset_index(drop=True)
    )

    PROC_DIR.mkdir(parents=True, exist_ok=True)
    REPORTS_DIR.mkdir(parents=True, exist_ok=True)
    df.to_csv(MASTER_CSV, index=False, encoding="utf-8")

    dark_df = df[df["final_bucket"] == BUCKET_CLEAN_ASTROMETRIC_OR_LONG_TE_DARK_LENS].copy()
    prio_cols = [
        "gaia_dr4_ulens_id", "source_id", "sub_class", "priority_entry_mode", "vetting_coverage",
        "ra", "dec", "l", "b", "phot_g_mean_mag",
        "phot_model_used", "te_used_d", "te_err_used_d", "u0_used", "u0_err_used", "dg_peak_pred_mag",
        "tmax_bjd_tdb", "tmax_mjd_approx", "min_phot_chi2_dof",
        "pi_e", "pi_e_err", "pi_e_snr", "parallax_pi_e_valid", "pinned_pi_e_zero_error",
        "paczynski3_einstein_radius", "paczynski3_einstein_radius_error", "theta_e_snr", "paczynski3_chi2_dof",
        "astrom_theta_e_valid", "theta_e_negative", "theta_e_veto_reason", "astrom_theta_e_diagnostic",
        "m_lens_msun", "m_lens_err_msun", "m_lens_lower_1sig_msun",
        "halo_class", "nearest_nbr_arcsec", "nearest_nbr_gmag", "close_neighbor_missing_g",
        "n_neo_visits", "neowise_ir_vetted", "neo_crowded_6arc", "ir_clean_coverage", "neo_out_w1_range",
        "n_ztf_clean", "ztf_clean_vettable", "ztf_caught_event", "ztf_in_event_color_diff",
        "ztf_in_event_n_pairs_12h", "ztf_in_event_paired_color_diff_12h",
        "vsx_name", "vsx_type", "vsx_provenance", "gsa_names", "gsa_class",
        "in_dr3_vari_microlensing", "dr3_ml_sky_0p5arc", "matched_dr3_ml_sid",
        "in_nss_acceleration_astro", "in_gaia_dr4_table_b1", "gaia_dr4_b1_median_mass_msun",
        "kaczmarek26_name", "kaczmarek26_tier", "kaczmarek26_mass_msun",
        "long_only_review", "priority_caution_flags", "prior_series_overlap", "evidence_tags",
    ]
    dark_df[[c for c in prio_cols if c in dark_df.columns]].to_csv(DARK_LENS_CSV, index=False, encoding="utf-8")

    # Companion CSV 1: All 8 direct Gould (2000) isolated-lens mass estimates (Buckets 1 & 3).
    dm_df = df[pd.to_numeric(df["m_lens_msun"], errors="coerce").notna()].copy()
    dm_df = dm_df.sort_values("m_lens_msun", ascending=False).reset_index(drop=True)
    dm_notes = []
    for _, r in dm_df.iterrows():
        s = str(r["source_id"])
        parts = ["Diagonal (pi_E,N, pi_E,E) error propagation without covariance; confirm against epoch-level joint fit."]
        if s == "5860179620698137600":
            parts.append("Known astrometric microlensing event Gaia19bld (Rybicki+22).")
        elif s == "5304738163418696192":
            parts.append("Gaia18dep: single-transit removal sensitive fit (leave-one-out check recommended).")
        elif s == "6059816980526317568":
            parts.append("ASASSN-16oe (Bucket 3: min_phot_chi2_dof > 5.0; bright peak requires binary/FS check).")
        elif s == "5546617183791572736":
            parts.append("Bucket 3: shallow |u0| > 1.0 (follow-up photometric constraint recommended).")
        elif s == "2929944672635931264":
            parts.append("Gaia18cov: unpaired ZTF color diff 0.382 mag drops to 0.042 mag when paired within <=12 h.")
        dm_notes.append(" ".join(parts))
    dm_df["mass_uncertainty_note"] = dm_notes
    dm_cols = [
        "gaia_dr4_ulens_id", "source_id", "final_bucket", "sub_class", "vetting_coverage",
        "te_used_d", "te_err_used_d", "u0_used", "min_phot_chi2_dof",
        "paczynski3_einstein_radius", "paczynski3_einstein_radius_error", "theta_e_snr", "paczynski3_chi2_dof",
        "pi_e", "pi_e_err", "pi_e_snr", "m_lens_msun", "m_lens_err_msun", "m_lens_lower_1sig_msun",
        "halo_class", "nearest_nbr_arcsec", "ztf_in_event_color_diff", "ztf_in_event_paired_color_diff_12h",
        "gsa_names", "vsx_name", "vsx_type", "mass_uncertainty_note",
    ]
    dm_df[[c for c in dm_cols if c in dm_df.columns]].to_csv(DIRECT_MASS_CSV, index=False, encoding="utf-8")

    # Companion CSV 2: All 28 Gaia DR4 Table B.1 dark-remnant candidates (includes all 8 Kaczmarek+26 Gold/Silver/Bronze).
    tier_rank = {"Gold": 0, "Silver": 1, "Bronze": 2, "": 3}
    lit_df = df[_bool_col(df, "in_gaia_dr4_table_b1") | (df["kaczmarek26_name"].astype(str).str.len() > 0)].copy()
    lit_df["_tr"] = [tier_rank.get(str(t), 3) for t in lit_df["kaczmarek26_tier"]]
    lit_df["_b1m"] = pd.to_numeric(lit_df["gaia_dr4_b1_median_mass_msun"], errors="coerce").fillna(-1.0)
    lit_df = lit_df.sort_values(["_tr", "_b1m"], ascending=[True, False]).drop(columns=["_tr", "_b1m"]).reset_index(drop=True)
    recs_txt = []
    for _, r in lit_df.iterrows():
        s = str(r["source_id"])
        bkt = str(r["final_bucket"])
        sc = str(r["sub_class"])
        if s == "4511290951726598656":
            recs_txt.append("Priority Bucket 1 (Kaczmarek Gold, Izanamisia): isolated, 13.1-sigma theta_E, 20 clean NEOWISE visits; joint epoch-level fit confirms ~5.3-5.4 Msun.")
        elif s == "1863548552693642496":
            recs_txt.append("Preserved in Bucket 1 (Kaczmarek Bronze, Arawnisia): uncertain single-alert VSX 'UV:' tag ignored per Rule A; clean ZTF+NEOWISE peak.")
        elif s == "4055680099471023616":
            recs_txt.append("Bucket 3 follow-up (Kaczmarek Silver, Velysia): DR3 neighbor at 1.74\" + chi2_3=4.58; VSX OGLE-BLG-ELL-010538 (ELL 73.034 d) flagged as variable baseline source, not impostor.")
        elif s == "5968055622725412736":
            recs_txt.append("Bucket 2 clean photometric (Kaczmarek Silver, Acherysia): |u0|=0.935 > 0.75 and theta_E SNR=2.17 (<3); retains follow-up value.")
        elif s == "5958235373313851904":
            recs_txt.append("Bucket 3 follow-up (Kaczmarek Bronze, Nyxia): DR3 neighbor at 1.38\" triggers 2.5\" blend gate; low chi2_3=1.44 warrants crowded-field PSF fit.")
        elif s == "4056592213195572736":
            recs_txt.append("Bucket 3 follow-up (Kaczmarek Bronze, Asphodelysia): DR3 neighbor at 1.80\", chi2_3=3.87, scan-angle flag; valid pi_E=2.50 sigma.")
        elif s == "5864390372320262144":
            recs_txt.append("Bucket 3 follow-up (Kaczmarek Bronze, Erebysia): close DR3 neighbor at 0.72\", chi2_3=24.34; deblended HST/AO + epoch astrometry needed.")
        elif s == "449125318559730176":
            recs_txt.append("Boundary Bucket 5 (ULENS-0804): min_phot_chi2_dof marginally > 15.0; review binary/FS model despite clean ZTF peak.")
        elif bkt == BUCKET_CLEAN_ASTROMETRIC_OR_LONG_TE_DARK_LENS:
            recs_txt.append("In Bucket 1 priority dark-lens / valid-theta_E list.")
        elif bkt == BUCKET_CLEAN_STANDARD_PHOTOMETRIC_MICROLENS:
            recs_txt.append("Bucket 2 clean photometric event (below Bucket 1 |u0|/tE/theta_E thresholds).")
        else:
            recs_txt.append(f"Outside Bucket 1 ({sc}); review DR3 blend / fit quality before discarding.")
    lit_df["followup_recommendation"] = recs_txt
    lit_cols = [
        "gaia_dr4_ulens_id", "source_id", "kaczmarek26_name", "kaczmarek26_tier",
        "kaczmarek26_mass_msun", "kaczmarek26_err_minus_msun", "kaczmarek26_err_plus_msun",
        "in_gaia_dr4_table_b1", "gaia_dr4_b1_median_mass_msun",
        "final_bucket", "sub_class", "priority_entry_mode", "vetting_coverage",
        "te_used_d", "u0_used", "min_phot_chi2_dof",
        "paczynski3_einstein_radius", "paczynski3_einstein_radius_error", "theta_e_snr", "paczynski3_chi2_dof",
        "astrom_theta_e_valid", "theta_e_veto_reason", "pi_e", "pi_e_snr", "parallax_pi_e_valid",
        "halo_class", "nearest_nbr_arcsec", "ir_clean_coverage", "ztf_caught_event",
        "vsx_name", "vsx_type", "vsx_provenance", "followup_recommendation",
    ]
    lit_df[[c for c in lit_cols if c in lit_df.columns]].to_csv(LIT_COMPANION_CSV, index=False, encoding="utf-8")

    bucket_counts = {b: int((df["final_bucket"] == b).sum()) for b in ALL_BUCKETS}
    cov_counts = {str(k): int(v) for k, v in df["vetting_coverage"].value_counts().items()}
    cov_by_bucket = {
        b: {str(k): int(v) for k, v in df[df["final_bucket"] == b]["vetting_coverage"].value_counts().items()}
        for b in ALL_BUCKETS
    }

    # Non-circular blind benchmark on independent VSX microlenses & confirmed GSA classes.
    clean_blind = (BUCKET_CLEAN_ASTROMETRIC_OR_LONG_TE_DARK_LENS, BUCKET_CLEAN_STANDARD_PHOTOMETRIC_MICROLENS)
    ind_ml = df[(df["vsx_provenance"] == "VSX_INDEPENDENT") & (df["vsx_family"] == "MICROLENS")]
    gsa_ml = df[df["gsa_family"] == "MICROLENS"]
    ind_imp = df[(df["vsx_provenance"] == "VSX_INDEPENDENT") & (df["vsx_family"].isin(("CV_NOVA", "YSO_OR_FUOR", "BE_GCAS", "LPV_MIRA_SR", "AGN_OR_SN")))]
    ind_per = df[(df["vsx_provenance"] == "VSX_INDEPENDENT") & (df["vsx_family"] == "PERIODIC_EB_OR_PULS")]
    gsa_imp = df[df["gsa_family"].isin(("CV_NOVA", "YSO", "AGN_QSO_SN", "BE_OR_LPV"))]

    # Trap #22 quantified impact!
    pi_e_pos = (pd.to_numeric(df["pi_e"], errors="coerce").fillna(0.0) > 0.0)
    trap22 = {
        "epoch_offset_median_d": float(pd.to_numeric(df["epoch_offset_days"], errors="coerce").median()),
        "missing_from_gaia_source_all_source_only": int(len(df) - int(_bool_col(df, "in_gaia_source").sum())) if "in_gaia_source" in df.columns else 0,
        "pinned_u0_zero_error": int(_bool_col(df, "pinned_u0_zero_error").sum()),
        "unphysical_te": int(_bool_col(df, "unphysical_te").sum()),
        "poor_phot_chi2_gt_15": int(_bool_col(df, "poor_phot_chi2").sum()),
        "no_magnification_u0_gt_1p5": int(_bool_col(df, "no_magnification_u0").sum()),
        "scanangle_ipd_artifact": int(_bool_col(df, "scanangle_ipd_artifact").sum()),
        "degenerate_fit_veto_total": int(_bool_col(df, "degenerate_fit_veto").sum()),
        "pi_e_positive_total": int(pi_e_pos.sum()),
        "pinned_pi_e_zero_error": int(_bool_col(df, "pinned_pi_e_zero_error").sum()),
        "pinned_pi_e_exact_zero_error": int(_bool_col(df, "pinned_pi_e_exact_zero_error").sum()),
        "pinned_pi_e_sub_1e6_error": int(_bool_col(df, "pinned_pi_e_sub_1e6_error").sum()),
        "parallax_pi_e_valid": int(_bool_col(df, "parallax_pi_e_valid").sum()),
        "theta_e_negative": int(_bool_col(df, "theta_e_negative").sum()),
        "theta_e_naive_3sig": int(_bool_col(df, "theta_e_naive_3sig").sum()),
        "astrom_theta_e_valid": int(_bool_col(df, "astrom_theta_e_valid").sum()),
        "theta_e_naive_3sig_vetoed": int((_bool_col(df, "theta_e_naive_3sig") & ~_bool_col(df, "astrom_theta_e_valid")).sum()),
        "joint_valid_m_lens_count": int(pd.to_numeric(df["m_lens_msun"], errors="coerce").notna().sum()),
        "theta_e_veto_reason_counts": {str(k): int(v) for k, v in df[df["theta_e_veto_reason"].astype(str).str.len() > 0]["theta_e_veto_reason"].value_counts().items()},
    }

    p1_meta = json.loads(PHASE1_JSON.read_text(encoding="utf-8")) if PHASE1_JSON.exists() else {}
    n_ov = int((df["prior_series_overlap"].astype(str).str.strip() != "").sum())

    summary: dict[str, Any] = {
        "catalog_id": "c022",
        "catalog_name": "All-Sky Multi-Survey Audit of Gaia DR4 Gravitational Microlensing Candidates",
        "version": "1.0",
        "total_rows": int(len(df)),
        "unique_source_ids": int(df["source_id"].nunique()),
        "prior_series_overlap_count": n_ov,
        "new_unique_stars": int(len(df) - n_ov),
        "prior_series_overlaps": [
            {"source_id": str(r["source_id"]), "series": str(r["prior_series_overlap"]), "final_bucket": str(r["final_bucket"])}
            for _, r in df[df["prior_series_overlap"].astype(str).str.strip() != ""].iterrows()
        ],
        "bucket_counts": bucket_counts,
        "sub_class_counts": {str(k): int(v) for k, v in df["sub_class"].value_counts().items()},
        "vetting_coverage_counts": cov_counts,
        "vetting_coverage_by_bucket": cov_by_bucket,
        "trap22_audit": trap22,
        "dr3_to_dr4_retention": p1_meta.get("dr3_to_dr4_retention", {}),
        "blind_benchmarks": {
            "vsx_indep_microlens_total": int(len(ind_ml)),
            "vsx_indep_microlens_blind_clean": int(ind_ml["blind_class"].isin(clean_blind).sum()),
            "vsx_indep_microlens_blind_clean_or_b3": int(ind_ml["blind_class"].isin((*clean_blind, BUCKET_CROWDED_BLEND_OR_AMBIGUOUS_FOLLOWUP)).sum()),
            "vsx_indep_microlens_blind_impostor": int((ind_ml["blind_class"] == BUCKET_REPEATING_ERUPTIVE_OR_VARIABLE_IMPOSTOR).sum()),
            "gsa_microlens_total": int(len(gsa_ml)),
            "gsa_microlens_blind_clean": int(gsa_ml["blind_class"].isin(clean_blind).sum()),
            "gsa_microlens_blind_clean_or_b3": int(gsa_ml["blind_class"].isin((*clean_blind, BUCKET_CROWDED_BLEND_OR_AMBIGUOUS_FOLLOWUP)).sum()),
            "gsa_microlens_blind_impostor": int((gsa_ml["blind_class"] == BUCKET_REPEATING_ERUPTIVE_OR_VARIABLE_IMPOSTOR).sum()),
            "vsx_indep_impostor_total": int(len(ind_imp)),
            "vsx_indep_impostor_blind_caught": int((ind_imp["blind_class"] == BUCKET_REPEATING_ERUPTIVE_OR_VARIABLE_IMPOSTOR).sum()),
            "vsx_indep_periodic_variable_sources": int(len(ind_per)),
            "gsa_impostor_total": int(len(gsa_imp)),
            "gsa_impostor_blind_caught": int((gsa_imp["blind_class"] == BUCKET_REPEATING_ERUPTIVE_OR_VARIABLE_IMPOSTOR).sum()),
        },
        "survey_coverage": {
            "min_nearest_dr3_nbr_arcsec": float(pd.to_numeric(df["nearest_nbr_arcsec"], errors="coerce").min()),
            "close_neighbor_missing_g": int(_bool_col(df, "close_neighbor_missing_g").sum()),
            "ztf_visible_dec_gt_m28": int((pd.to_numeric(df["dec"], errors="coerce") > -28.0).sum()),
            "ztf_clean_vettable": int(_bool_col(df, "ztf_clean_vettable").sum()),
            "ztf_caught_event": int(_bool_col(df, "ztf_caught_event").sum()),
            "ztf_repeating_outburst_flag": int(_bool_col(df, "ztf_repeating_outburst_flag").sum()),
            "ztf_multi_episode_35d": int((pd.to_numeric(df["ztf_n_outburst_episodes_35d"], errors="coerce").fillna(0) >= 2).sum()) if "ztf_n_outburst_episodes_35d" in df.columns else 0,
            "ztf_variable_baseline_flag": int(_bool_col(df, "ztf_variable_baseline_flag").sum()),
            "ztf_periodic_baseline_flag": int(_bool_col(df, "ztf_periodic_baseline_flag").sum()),
            "neowise_ge6_visits": int((pd.to_numeric(df["n_neo_visits"], errors="coerce").fillna(0) >= 6).sum()),
            "neowise_ir_vetted": int(_bool_col(df, "neowise_ir_vetted").sum()),
            "neowise_ir_clean_uncrowded": int(_bool_col(df, "ir_clean_coverage").sum()),
            "neowise_w1_saturated": int(_bool_col(df, "neo_w1_saturated").sum()),
            "neowise_crowded_6arc": int(_bool_col(df, "neo_crowded_6arc").sum()),
            "neowise_impostor_var_flag": int(_bool_col(df, "neo_impostor_var_flag").sum()),
            "allwise_matched_total": int((df["allwise_id"].astype(str).str.strip().str.len() > 0).sum()) if "allwise_id" in df.columns else 0,
            "gsa_matched_total": int((pd.to_numeric(df["gsa_n_alerts"], errors="coerce").fillna(0) > 0).sum()),
            "gsa_multi_episode": int((pd.to_numeric(df["n_gsa_distinct_episodes"], errors="coerce").fillna(0) >= 2).sum()),
            "in_nss_acceleration_astro": int(_bool_col(df, "in_nss_acceleration_astro").sum()) if "in_nss_acceleration_astro" in df.columns else 0,
            "in_vari_short_timescale": int(_bool_col(df, "in_vari_short_timescale").sum()) if "in_vari_short_timescale" in df.columns else 0,
            "gaia_dr4_table_b1_total": int(_bool_col(df, "in_gaia_dr4_table_b1").sum()),
            "gaia_dr4_table_b1_in_bucket1": int((_bool_col(df, "in_gaia_dr4_table_b1") & (df["final_bucket"] == BUCKET_CLEAN_ASTROMETRIC_OR_LONG_TE_DARK_LENS)).sum()),
            "kaczmarek26_total": int((df["kaczmarek26_name"].astype(str).str.len() > 0).sum()),
            "kaczmarek26_in_bucket1": int(((df["kaczmarek26_name"].astype(str).str.len() > 0) & (df["final_bucket"] == BUCKET_CLEAN_ASTROMETRIC_OR_LONG_TE_DARK_LENS)).sum()),
            "vsx_provenance_counts": {str(k): int(v) for k, v in df["vsx_provenance"].value_counts().items()},
            "companion_tables_status": p1_meta.get("companion_tables_status", {}),
            "n_companion_tables_ok": p1_meta.get("n_companion_tables_ok", 0),
            "n_companion_tables_attempted": p1_meta.get("n_companion_tables_attempted", 12),
            "download_errors": p1_meta.get("download_errors", {}),
        },
        "top_dark_lens_candidates": [
            {
                "gaia_dr4_ulens_id": str(r.get("gaia_dr4_ulens_id", "")),
                "source_id": str(r["source_id"]),
                "sub_class": str(r["sub_class"]),
                "priority_entry_mode": str(r.get("priority_entry_mode", "")),
                "vetting_coverage": str(r["vetting_coverage"]),
                "te_used_d": float(r["te_used_d"]) if pd.notna(r["te_used_d"]) else None,
                "u0_used": float(r["u0_used"]) if pd.notna(r["u0_used"]) else None,
                "theta_e_mas": float(r["paczynski3_einstein_radius"]) if pd.notna(r["paczynski3_einstein_radius"]) else None,
                "theta_e_snr": float(r["theta_e_snr"]) if pd.notna(r["theta_e_snr"]) else None,
                "pi_e": float(r["pi_e"]) if pd.notna(r["pi_e"]) else None,
                "m_lens_msun": float(r["m_lens_msun"]) if pd.notna(r["m_lens_msun"]) else None,
                "m_lens_err_msun": float(r["m_lens_err_msun"]) if pd.notna(r["m_lens_err_msun"]) else None,
                "kaczmarek26_name": "" if pd.isna(r.get("kaczmarek26_name")) else str(r.get("kaczmarek26_name", "")),
                "vsx_name": "" if pd.isna(r["vsx_name"]) else str(r["vsx_name"]),
                "gsa_names": "" if pd.isna(r["gsa_names"]) else str(r["gsa_names"]),
            }
            for _, r in dark_df.head(15).iterrows()
        ],
    }
    PHASE2_JSON.write_text(json.dumps(sanitize_json(summary), indent=2, ensure_ascii=False, allow_nan=False), encoding="utf-8")

    print("=== Color #22 Phase 2 Summary ===")
    print(f"Total rows: {len(df)} | Unique source_ids: {df['source_id'].nunique()} | Overlaps: {n_ov} | New: {len(df)-n_ov}")
    print("\n5-Bucket Breakdown:")
    for b in ALL_BUCKETS:
        print(f"  {b:54s}: {bucket_counts[b]:4d} ({100.0*bucket_counts[b]/len(df):.1f}%)")
    print(
        f"\nTrap #22: pinned_piE_err0={trap22['pinned_pi_e_zero_error']}/{trap22['pi_e_positive_total']} "
        f"(exact0={trap22['pinned_pi_e_exact_zero_error']}, sub1e6={trap22['pinned_pi_e_sub_1e6_error']}) | "
        f"neg_thetaE={trap22['theta_e_negative']} | naive_3sig_thetaE={trap22['theta_e_naive_3sig']} -> "
        f"valid={trap22['astrom_theta_e_valid']} | joint_M_lens={trap22['joint_valid_m_lens_count']}"
    )
    print(f"Blind Benchmarks: VSX_ML={summary['blind_benchmarks']['vsx_indep_microlens_blind_clean']}/{summary['blind_benchmarks']['vsx_indep_microlens_total']} (b3+: {summary['blind_benchmarks']['vsx_indep_microlens_blind_clean_or_b3']}) | GSA_ML={summary['blind_benchmarks']['gsa_microlens_blind_clean']}/{summary['blind_benchmarks']['gsa_microlens_total']} | VSX_IMP={summary['blind_benchmarks']['vsx_indep_impostor_blind_caught']}/{summary['blind_benchmarks']['vsx_indep_impostor_total']} | VSX_PER={summary['blind_benchmarks']['vsx_indep_periodic_variable_sources']} | GSA_IMP={summary['blind_benchmarks']['gsa_impostor_blind_caught']}/{summary['blind_benchmarks']['gsa_impostor_total']}")
    print(f"Exported: {len(dark_df)} -> {DARK_LENS_CSV.name} | {len(dm_df)} -> {DIRECT_MASS_CSV.name} | {len(lit_df)} -> {LIT_COMPANION_CSV.name}")
    print(f"Kaczmarek+26 in B1: {summary['survey_coverage']['kaczmarek26_in_bucket1']}/{summary['survey_coverage']['kaczmarek26_total']} | Table B.1 in B1: {summary['survey_coverage']['gaia_dr4_table_b1_in_bucket1']}/{summary['survey_coverage']['gaia_dr4_table_b1_total']}")
    print(f"Min nearest DR3 sep: {summary['survey_coverage']['min_nearest_dr3_nbr_arcsec']:.4f}\"")


if __name__ == "__main__":
    main()
