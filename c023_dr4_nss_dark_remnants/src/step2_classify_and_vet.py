"""Phase 2 (Color #23): 5-bucket classification, DR3+DR4 cross-catalog overlaps & CSV exports.

Outputs:
- ``data/processed/color23_dr4_nss_remnants_master.csv`` (all solution rows)
- ``data/processed/c023_unique_hosts_summary.csv`` (1 row per unique ``source_id``)
- ``data/processed/c023_clean_ns_massgap_bh_ge1p4_targets.csv`` (B1/B2, ``m2_lower >= 1.4``)
- ``data/processed/c023_clean_massive_wd_1p2_1p4_targets.csv`` (B1/B2, ``1.2 <= m2_lower < 1.4``)
- ``reports/c023_phase2_summary.json``

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import sys
from pathlib import Path
from typing import Any

import pandas as pd

SRC_DIR = Path(__file__).resolve().parent
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from dr4_nss_math import (
    ALL_BUCKETS,
    BUCKET_CLEAN_SOUTH_OR_BRIGHT,
    BUCKET_CLEAN_ZTF_AND_GLARE_VETTED,
    SAFE_NA_VALUES,
    classify_dr4_nss_candidate,
    compute_nss_glare_and_roche_metrics,
    dumps_strict_json,
    is_holl23_spurious_astrometric_scanangle,
    sanitize_json,
    to_finite_float,
    validate_gaia_source_ids,
)

C23_ROOT = Path(__file__).resolve().parents[1]
REPO_ROOT = C23_ROOT.parent
PROC_DIR = C23_ROOT / "data" / "processed"
REP_DIR = C23_ROOT / "reports"

PHASE1_CSV = PROC_DIR / "c023_phase1_raw_metrics.csv"
MASTER_CSV = PROC_DIR / "color23_dr4_nss_remnants_master.csv"
HOSTS_CSV = PROC_DIR / "c023_unique_hosts_summary.csv"
LEDGER_CSV = PROC_DIR / "c023_all_52289_unique_hosts_ledger.csv"
NS_BH_CSV = PROC_DIR / "c023_clean_ns_massgap_bh_ge1p4_targets.csv"
MWD_CSV = PROC_DIR / "c023_clean_massive_wd_1p2_1p4_targets.csv"
PHASE2_JSON = REP_DIR / "c023_phase2_summary.json"

LEDGER_COLS: list[str] = [
    "source_id", "solution_id", "nss_masses_row_idx", "matched_dr3_sid", "in_gaia_source",
    "combination_method", "matched_solution_type", "m1_ref", "nss_mass_flag",
    "m1", "m2", "m2_lower",
    "orbit_period_d", "orbit_eccentricity", "orbit_significance",
    "final_bucket", "sub_class", "veto_reasons",
    "in_c011", "in_c017", "in_c019", "in_c021",
]

# Git-tracked cross-catalog CSVs (clean-clone safe!).
TRACKED_OVERLAPS: dict[str, str] = {
    "in_c011": "c011_gaia_compact_companions/data/processed/c011_master.csv",
    "in_c017": "c017_gaia_sb1_dark_companions/data/processed/color17_sb1_master.csv",
    "in_c019": "c019_hotsd_candidates_megasweep/data/processed/c019_all_26955_source_ids.csv",
    "in_c021": "c021_dr4_bh_candidates_vetting/data/processed/color21_dr4_bh_master.csv",
}


def _load_id_set(rel_path: str) -> set[str]:
    fp = REPO_ROOT / rel_path
    if not fp.exists():
        return set()
    df = pd.read_csv(fp, usecols=["source_id"], dtype={"source_id": str}, keep_default_na=False)
    return {s.strip() for s in df["source_id"].astype(str) if s.strip().isdigit()}


def main() -> None:
    REP_DIR.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(
        PHASE1_CSV,
        dtype={"source_id": str, "solution_id": str, "matched_dr3_sid": str, "source_id_secondary": str},
        keep_default_na=False,
        na_values=SAFE_NA_VALUES,
        low_memory=False,
    )
    df["source_id"] = df["source_id"].astype(str).str.strip()
    id_chk = validate_gaia_source_ids(df["source_id"].tolist(), allow_duplicates=True)
    if id_chk["bad_examples"] or id_chk["suspected_float64_rounding"]:
        raise RuntimeError(f"Corrupted source_id detected: {id_chk}")

    # Load git-tracked DR3/DR4 overlap sets (copy once to avoid fragmentation warnings).
    df = df.copy()
    ov_sets = {k: _load_id_set(v) for k, v in TRACKED_OVERLAPS.items()}
    for col, sset in ov_sets.items():
        if col == "in_c021":
            df[col] = df["source_id"].isin(sset)
        else:
            df[col] = df["source_id"].isin(sset) | df["matched_dr3_sid"].astype(str).str.strip().isin(sset)

    # Keep spurious_scanangle_flag synchronized with refined Holl+23 dominance guard.
    if "spurious_astro_sig35" in df.columns and "spurious_astro_red_chi2" in df.columns:
        new_sp = [
            is_holl23_spurious_astrometric_scanangle(s35, rc, osig)
            for s35, rc, osig in zip(
                df["spurious_astro_sig35"].tolist(),
                df["spurious_astro_red_chi2"].tolist(),
                df["orbit_significance"].tolist(),
            )
        ]
        prev_sp = df["spurious_scanangle_flag"].astype(str).str.lower().isin(["true", "1"]).tolist() if "spurious_scanangle_flag" in df.columns else None
        df["spurious_scanangle_flag"] = new_sp
        if prev_sp is None or new_sp != prev_sp:
            df.to_csv(PHASE1_CSV, index=False, encoding="utf-8")

    # Enrich locally from cached nss_masses_ge1p2.csv (m1_ref, flag, nss_masses_row_idx).
    nm_path = C23_ROOT / "data" / "raw" / "esa" / "nss_masses_ge1p2.csv"
    if nm_path.exists():
        df_nm = pd.read_csv(
            nm_path,
            usecols=["source_id", "combination_method", "m2_lower", "m1_ref", "flag"],
            dtype={"source_id": str, "combination_method": str, "m1_ref": str, "flag": str},
            keep_default_na=False,
            na_values=SAFE_NA_VALUES,
        )
        df_nm["source_id"] = df_nm["source_id"].astype(str).str.strip()
        df_nm["nss_masses_row_idx"] = list(range(len(df_nm)))
        if len(df_nm) == len(df) and (df["source_id"].values == df_nm["source_id"].values).all():
            df["nss_masses_row_idx"] = df_nm["nss_masses_row_idx"].values
            df["m1_ref"] = df_nm["m1_ref"].fillna("").astype(str).str.strip().values
            df["nss_mass_flag"] = df_nm["flag"].fillna("").astype(str).str.strip().values
        else:
            # Deterministic fallback matching on (source_id, combination_method, rounded m2_lower).
            nm_idx_map: dict[tuple[str, str, str], tuple[int, str, str]] = {}
            for r_nm in df_nm.to_dict("records"):
                m2k = f"{to_finite_float(r_nm['m2_lower']):.6f}"
                key = (r_nm["source_id"], str(r_nm["combination_method"]).strip(), m2k)
                m1r_s = "" if pd.isna(r_nm["m1_ref"]) else str(r_nm["m1_ref"]).strip()
                flg_s = "" if pd.isna(r_nm["flag"]) else str(r_nm["flag"]).strip()
                nm_idx_map.setdefault(key, (int(r_nm["nss_masses_row_idx"]), m1r_s, flg_s))
            r_idxs, r_refs, r_flags = [], [], []
            for s, cm_s, m2_s in zip(df["source_id"].tolist(), df["combination_method"].astype(str).tolist(), df["m2_lower"].tolist()):
                m2k = f"{to_finite_float(m2_s):.6f}"
                hit = nm_idx_map.get((s, cm_s.strip(), m2k))
                if hit is not None:
                    r_idxs.append(hit[0])
                    r_refs.append(hit[1])
                    r_flags.append(hit[2])
                else:
                    r_idxs.append(-1)
                    r_refs.append("")
                    r_flags.append("")
            df["nss_masses_row_idx"] = r_idxs
            df["m1_ref"] = r_refs
            df["nss_mass_flag"] = r_flags

    # Refresh per-band ZAMS-floor glare metrics & eccentric-periastron Roche warning across all rows.
    glare_updates = [
        compute_nss_glare_and_roche_metrics(
            abs_g_dered=r.get("abs_g_dered"),
            bp_rp_dered=r.get("bp_rp_dered"),
            m1_msun=r.get("m1"),
            m1_lower_msun=r.get("m1_lower"),
            m2_lower_msun=r.get("m2_lower"),
            period_d=r.get("orbit_period_d"),
            combination_method=r.get("combination_method", ""),
            teff_ap_k=r.get("teff_ap_k"),
            lum_ap_lsun=r.get("lum_ap_lsun"),
            rad_ap_rsun=r.get("rad_ap_rsun"),
            has_measured_extinction=bool(r.get("has_measured_extinction", False)),
            bestar_prob=r.get("bestar_prob", float("nan")),
            ew_espels_halpha=r.get("ew_espels_halpha", float("nan")),
            eccentricity=r.get("orbit_eccentricity", float("nan")),
        )
        for r in df.to_dict("records")
    ]
    for gcol in (
        "f_ratio_single_ms_585nm", "f_ratio_single_ms_860nm",
        "f_ratio_pair_ms_585nm", "f_ratio_pair_ms_860nm",
        "f_ratio_eff_single_ms", "f_ratio_eff_pair_ms",
        "zams_floor_585nm", "zams_floor_860nm", "zams_floor_applied",
        "glare_fail_b4", "glare_warn_b3",
        "r1_over_rl1", "r1_over_rl1_periastron",
        "roche_overfill", "roche_periastron_warn",
    ):
        df[gcol] = [g[gcol] for g in glare_updates]

    # Flag hosts lacking BOTH ZTF (>=12 pts) and NEOWISE-R (>=6 clean visits).
    ztf_n_all = pd.to_numeric(df.get("ztf_n_pts", 0), errors="coerce").fillna(0)
    neo_ok_all = df["neowise_ir_vetted"].fillna(False).astype(bool) if "neowise_ir_vetted" in df.columns else pd.Series(False, index=df.index)
    df["limited_photometric_coverage_flag"] = (ztf_n_all < 12) & (~neo_ok_all)

    # Classify every solution row.
    verdicts = [classify_dr4_nss_candidate(r) for r in df.to_dict("records")]
    df["final_bucket"] = [v["final_bucket"] for v in verdicts]
    df["sub_class"] = [v["sub_class"] for v in verdicts]
    df["veto_reasons"] = [v["veto_reasons"] for v in verdicts]

    # Save master CSV (all solution rows, LF endings for byte-stable ZIPs).
    df.to_csv(MASTER_CSV, index=False, encoding="utf-8", lineterminator="\n")

    # Unique hosts summary (keep best/cleanest bucket per host).
    b_rank = {b: i for i, b in enumerate(ALL_BUCKETS)}
    df_u = df.copy()
    df_u["_br"] = df_u["final_bucket"].map(b_rank).fillna(9)
    df_u = df_u.sort_values(["_br", "m2_lower"], ascending=[True, False]).drop_duplicates("source_id").drop(columns=["_br"])
    df_u.to_csv(HOSTS_CSV, index=False, encoding="utf-8", lineterminator="\n")
    df_u[LEDGER_COLS].to_csv(LEDGER_CSV, index=False, encoding="utf-8", lineterminator="\n")

    # Clean follow-up target lists (B1 + B2).
    clean_mask = df_u["final_bucket"].isin([BUCKET_CLEAN_ZTF_AND_GLARE_VETTED, BUCKET_CLEAN_SOUTH_OR_BRIGHT])
    m2_num = pd.to_numeric(df_u["m2_lower"], errors="coerce")
    df_nsbh = df_u.loc[clean_mask & (m2_num >= 1.4)].sort_values("m2_lower", ascending=False)
    df_mwd = df_u.loc[clean_mask & (m2_num >= 1.2) & (m2_num < 1.4)].sort_values("m2_lower", ascending=False)
    df_nsbh.to_csv(NS_BH_CSV, index=False, encoding="utf-8", lineterminator="\n")
    df_mwd.to_csv(MWD_CSV, index=False, encoding="utf-8", lineterminator="\n")

    bc_rows = {b: int((df["final_bucket"] == b).sum()) for b in ALL_BUCKETS}
    bc_hosts = {b: int((df_u["final_bucket"] == b).sum()) for b in ALL_BUCKETS}
    sub_counts = {str(k): int(v) for k, v in df_u["sub_class"].value_counts().items()}
    cm_counts = {str(k): int(v) for k, v in df["combination_method"].value_counts().items()}
    ov_counts = {col: int(df_u[col].sum()) for col in TRACKED_OVERLAPS}

    summary: dict[str, Any] = sanitize_json({
        "n_solution_rows": int(len(df)),
        "n_unique_hosts": int(len(df_u)),
        "n_orphans_rescued": int((~df["in_gaia_source"].astype(bool)).sum()),
        "bucket_counts_rows": bc_rows,
        "bucket_counts_unique_hosts": bc_hosts,
        "sub_class_counts_unique_hosts": sub_counts,
        "combination_method_counts_rows": cm_counts,
        "clean_ns_massgap_bh_ge1p4_count": int(len(df_nsbh)),
        "clean_massive_wd_1p2_1p4_count": int(len(df_mwd)),
        "cross_catalog_overlaps_unique_hosts": ov_counts,
        "n_ztf_analyzed_hosts": int((pd.to_numeric(df_u.get("ztf_n_pts", 0), errors="coerce").fillna(0) >= 12).sum()),
        "n_neowise_vetted_hosts": int(df_u["neowise_ir_vetted"].fillna(False).astype(bool).sum()) if "neowise_ir_vetted" in df_u.columns else 0,
        "n_fluxratio_b4_rows": int(df["fluxratio_b4_luminous"].fillna(False).astype(bool).sum()),
        "n_sb1_missing_wobble_rows": int(df["sb1_missing_wobble_flag"].fillna(False).astype(bool).sum()),
        "n_rvs_deficit_rows": int(df["rvs_scatter_deficit_level"].isin(["MODERATE_B3", "SEVERE_B5"]).sum()),
        "n_ztf_eclipse_or_triple_rows": int(df["ztf_eclipse_or_triple_flag"].fillna(False).astype(bool).sum()) if "ztf_eclipse_or_triple_flag" in df.columns else 0,
        "n_clean_ztf_eligible_lt12": int((df_u["veto_reasons"] == "CLEAN_ZTF_ELIGIBLE_FEWER_THAN_12_POINTS").sum()),
        "n_clean_limited_phot_both": int((clean_mask & df_u["limited_photometric_coverage_flag"].astype(bool)).sum()),
        "n_clean_with_nss_mass_flag": int((clean_mask & (df_u["nss_mass_flag"].astype(str).str.strip() != "")).sum()) if "nss_mass_flag" in df_u.columns else 0,
        "n_clean_roche_periastron_warn": int((clean_mask & df_u["roche_periastron_warn"].fillna(False).astype(bool)).sum()),
        "n_orbital_m1_provenance_b3_rows": int(df["veto_reasons"].astype(str).str.contains("CHECK_ORBITAL_M1_PROVENANCE", na=False).sum()),
    })
    with PHASE2_JSON.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write(dumps_strict_json(summary))
    print(f"[Phase 2] Master={len(df):,} rows | Unique={len(df_u):,} | Clean>=1.4={len(df_nsbh):,} | Clean1.2-1.4={len(df_mwd):,}", flush=True)


if __name__ == "__main__":
    main()
