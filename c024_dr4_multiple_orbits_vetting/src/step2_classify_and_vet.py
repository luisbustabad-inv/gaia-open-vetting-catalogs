"""Phase 2 (Color #24): 5-bucket classification, cross-catalog overlaps & CSV exports.

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import math
import sys
from pathlib import Path
from typing import Any

import pandas as pd

SRC_DIR = Path(__file__).resolve().parent
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from dr4_multi_math import (
    ALL_BUCKETS,
    ARCH_DOUBLE_KEPLERIAN_TRIPLE,
    ARCH_PULSATOR_PLUS_BINARY_OR_TREND,
    BUCKET_CLEAN_DOUBLE_ORBIT_TRIPLE,
    BUCKET_CLEAN_ORBIT_TREND_OR_MULTIPLANET,
    BUCKET_DYNAMICAL_IMPOSTOR_SPURIOUS_PINNED_VIM,
    BUCKET_PULSATOR_OR_VARIABILITY,
    BUCKET_SUPP_MARGINAL_OR_CROWDED,
    SAFE_NA_VALUES,
    classify_dr4_multiple_system,
    dumps_strict_json,
    evaluate_mardling_aarseth_stability,
    evaluate_substellar_multiplanet_hill_stability,
    evaluate_triple_dark_remnant_and_glare,
    is_true_flag,
    sanitize_json,
    to_finite_float,
    validate_gaia_source_ids,
)

C24_ROOT = Path(__file__).resolve().parents[1]
REPO_ROOT = C24_ROOT.parent
ESA_DIR = C24_ROOT / "data" / "raw" / "esa"
PROC_DIR = C24_ROOT / "data" / "processed"
REP_DIR = C24_ROOT / "reports"

PHASE1_CSV = PROC_DIR / "c024_phase1_raw_metrics.csv"
MASTER_CSV = PROC_DIR / "color24_dr4_multiple_orbits_master.csv"
UNIQUE_CSV = PROC_DIR / "c024_unique_systems_summary.csv"
LEDGER_CSV = PROC_DIR / "c024_all_17667_unique_systems_ledger.csv"
CLEAN_TRIPLES_CSV = PROC_DIR / "c024_clean_double_orbit_triples_targets.csv"
HIGHLIGHTS_CSV = PROC_DIR / "c024_eclipsing_dark_and_quadruple_multiples.csv"
PHASE2_JSON = REP_DIR / "c024_phase2_summary.json"

LEDGER_COLS: list[str] = [
    "source_id", "solution_uid", "source_table", "matched_dr3_sid", "in_gaia_source",
    "solution_type", "architecture_family", "period_order_swapped",
    "p_in_d", "e_in", "p_out_d", "e_out", "p_out_over_p_in",
    "delta_hill_mut", "peri_out_over_apo_in",
    "stability_verdict", "i_mut_min_deg", "i_mut_max_deg", "kozai_lidov_status",
    "nss_m1_ref", "nss_mass_flag",
    "has_dark_remnant_candidate_in_triple", "dark_even_if_ms_pair", "triple_dark_glare_verdict",
    "has_resolved_bound_wide_companion_30arc",
    "in_vari_eb", "ztf_eclipse_flag", "ztf_eclipse_class",
    "final_bucket", "veto_reasons",
    "in_c003", "in_c011", "in_c017", "in_c020", "in_c021", "in_c023",
]

# Strictly git-tracked cross-catalog reference files (clean-clone audit parity).
TRACKED_OVERLAPS: dict[str, str] = {
    "in_c003": "c003_gaia_eb_vetting/data/processed/color3_eb_vetting_master.csv",
    "in_c011": "c011_gaia_compact_companions/data/processed/c011_master.csv",
    "in_c017": "c017_gaia_sb1_dark_companions/data/processed/color17_sb1_master.csv",
    "in_c021": "c021_dr4_bh_candidates_vetting/data/processed/color21_dr4_bh_master.csv",
    "in_c023": "c023_dr4_nss_dark_remnants/data/processed/c023_all_52289_unique_hosts_ledger.csv",
}


def _load_id_set(rel_path: str) -> set[str]:
    fp = REPO_ROOT / rel_path
    if not fp.exists():
        return set()
    df = pd.read_csv(fp, usecols=["source_id"], dtype={"source_id": str}, keep_default_na=False)
    return {s.strip() for s in df["source_id"].astype(str) if s.strip().isdigit()}


def _load_mass_flag_map() -> dict[str, dict[str, Any]]:
    """Load cached nss_masses (+ supp) keeping the highest-m2_lower row per source_id."""
    flags_p = ESA_DIR / "nss_masses_flags.csv"
    if flags_p.exists() and flags_p.stat().st_size > 100:
        mdf = pd.read_csv(
            flags_p,
            dtype={"source_id": str, "solution_id": str, "combination_method": str, "m1_ref": str, "flag": str},
            keep_default_na=False,
            na_values=SAFE_NA_VALUES,
            low_memory=False,
        )
    else:
        parts = []
        for fn in ("nss_masses.csv", "nss_masses_supp.csv"):
            fp = ESA_DIR / fn
            if fp.exists() and fp.stat().st_size > 100:
                parts.append(pd.read_csv(
                    fp,
                    dtype={"source_id": str, "solution_id": str, "combination_method": str},
                    keep_default_na=False,
                    na_values=SAFE_NA_VALUES,
                    low_memory=False,
                ))
        if not parts:
            return {}
        mdf = pd.concat(parts, ignore_index=True)

    mdf["source_id"] = mdf["source_id"].fillna("").astype(str).str.strip()
    for sc in ("combination_method", "m1_ref", "flag"):
        if sc in mdf.columns:
            mdf[sc] = mdf[sc].fillna("").astype(str).str.strip()
        else:
            mdf[sc] = ""
    mdf["_m2l_sort"] = pd.to_numeric(mdf["m2_lower"], errors="coerce").fillna(-1.0)
    out: dict[str, dict[str, Any]] = {}
    for rec in mdf.sort_values("_m2l_sort", ascending=False).drop_duplicates("source_id").to_dict("records"):
        out[rec["source_id"]] = rec
    return out


def main() -> None:
    REP_DIR.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(
        PHASE1_CSV,
        dtype={"source_id": str, "solution_id": str, "solution_uid": str, "matched_dr3_sid": str, "bound_wide_nbr_dr3_sid": str},
        keep_default_na=False,
        na_values=SAFE_NA_VALUES,
        low_memory=False,
    )
    df["source_id"] = df["source_id"].astype(str).str.strip()
    id_chk = validate_gaia_source_ids(df["source_id"].tolist(), allow_duplicates=True)
    if id_chk["bad_examples"] or id_chk["suspected_float64_rounding"]:
        raise RuntimeError(f"Corrupted source_id detected: {id_chk}")

    df = df.copy()
    ov_sets = {k: _load_id_set(v) for k, v in TRACKED_OVERLAPS.items()}
    for col, sset in ov_sets.items():
        if col in ("in_c021", "in_c023"):
            df[col] = df["source_id"].isin(sset)
        else:
            df[col] = df["source_id"].isin(sset) | df["matched_dr3_sid"].astype(str).str.strip().isin(sset)
    # c020 audits 100% of gaiadr4.gaia_exoplanet_candidates.
    df["in_c020"] = df["in_gaia_exoplanet_candidates"].map(is_true_flag)

    # Enrich nss_masses provenance/flags & recompute Trap #24G stability + per-band ZAMS glare floor.
    mass_map = _load_mass_flag_map()
    records = df.to_dict("records")
    new_rows: list[dict[str, Any]] = []
    for r in records:
        sid = str(r["source_id"]).strip()
        mm = mass_map.get(sid)
        m1_n = to_finite_float(mm.get("m1")) if mm else to_finite_float(r.get("nss_m1_msun"))
        m1l_n = to_finite_float(mm.get("m1_lower")) if mm else to_finite_float(r.get("nss_m1_lower_msun"))
        m2l_n = to_finite_float(mm.get("m2_lower")) if mm else to_finite_float(r.get("nss_m2_lower_msun"))
        fr_n = to_finite_float(mm.get("fluxratio")) if mm else to_finite_float(r.get("nss_fluxratio"))
        frl_n = to_finite_float(mm.get("fluxratio_lower")) if mm else to_finite_float(r.get("nss_fluxratio_lower"))
        frh_n = to_finite_float(mm.get("fluxratio_upper")) if mm else to_finite_float(r.get("nss_fluxratio_upper"))
        cm_n = (str(mm.get("combination_method", "") or "").strip() if mm else str(r.get("nss_mass_combination_method", "") or "").strip())
        m1_ref_n = "" if (not mm or pd.isna(mm.get("m1_ref"))) else str(mm.get("m1_ref")).strip()
        mass_flag_n = "" if (not mm or pd.isna(mm.get("flag"))) else str(mm.get("flag")).strip()
        r["nss_m1_msun"] = m1_n
        r["nss_m1_lower_msun"] = m1l_n
        r["nss_m2_lower_msun"] = m2l_n
        r["nss_fluxratio"] = fr_n
        r["nss_fluxratio_lower"] = frl_n
        r["nss_fluxratio_upper"] = frh_n
        r["nss_mass_combination_method"] = cm_n
        r["nss_m1_ref"] = m1_ref_n
        r["nss_mass_flag"] = mass_flag_n

        # Recompute per-band ZAMS(m1_lower) glare floor for BOTH single-MS and MS+MS pair.
        dark_res = evaluate_triple_dark_remnant_and_glare(
            m2_lower_msun=m2l_n, m1_msun=m1_n, m1_lower_msun=m1l_n,
            fluxratio=fr_n, fluxratio_lower=frl_n, fluxratio_upper=frh_n,
            phot_g_mean_mag=r.get("phot_g_mean_mag"), bp_rp=r.get("bp_rp"),
            parallax_mas=r.get("parallax_mas"),
            ag_used=r.get("ag_used"), ebprp_used=r.get("ebprp_used"),
            teff_ap_k=r.get("teff_ap_k"), lum_ap_lsun=r.get("lum_ap_lsun"), rad_ap_rsun=r.get("rad_ap_rsun"),
            combination_method=cm_n,
        )
        r.update(dark_res)

        # Recompute Trap #24G stability (Gladman+93 Hill for substellar 2-planet RVCM vs MA01 for stellar).
        arch = str(r.get("architecture_family", "") or "").strip()
        is_rvcm = is_true_flag(r.get("is_rv_constrained"))
        if arch == ARCH_DOUBLE_KEPLERIAN_TRIPLE:
            rm1 = to_finite_float(r.get("rvcm_m1_msun"))
            rm2 = to_finite_float(r.get("rvcm_m2_msun"))
            rm3 = to_finite_float(r.get("rvcm_m3_msun"))
            if is_rvcm and math.isfinite(rm1) and rm1 > 0.08 and math.isfinite(rm2) and 0.0 < rm2 < 0.08 and math.isfinite(rm3) and 0.0 < rm3 < 0.08:
                stab = evaluate_substellar_multiplanet_hill_stability(
                    r.get("p_in_d"), r.get("p_out_d"), r.get("e_in"), r.get("e_out"), rm1, rm2, rm3,
                )
            else:
                stab = evaluate_mardling_aarseth_stability(
                    r.get("p_in_d"), r.get("p_out_d"), r.get("e_out"), r.get("e_out_err"),
                    q_out=0.5,
                    i_mut_min_deg=to_finite_float(r.get("i_mut_min_deg")),
                    i_mut_max_deg=to_finite_float(r.get("i_mut_max_deg")),
                )
            r.update(stab)
        else:
            r["delta_hill_mut"] = float("nan")
            r["peri_out_over_apo_in"] = float("nan")

        v = classify_dr4_multiple_system(r)
        r["final_bucket"] = v["final_bucket"]
        r["veto_reasons"] = v["veto_reasons"]
        new_rows.append(r)

    df = pd.DataFrame(new_rows)
    for sc in ("nss_m1_ref", "nss_mass_flag"):
        assert not df[sc].astype(str).str.lower().isin(("nan", "none")).any(), f"Stringified NaN in {sc}"
    df.to_csv(MASTER_CSV, index=False, encoding="utf-8", lineterminator="\n")

    b_rank = {b: i for i, b in enumerate(ALL_BUCKETS)}
    df_u = df.copy()
    df_u["_br"] = df_u["final_bucket"].map(b_rank).fillna(9)
    df_u["_sig"] = pd.to_numeric(df_u["orbit_significance"], errors="coerce").fillna(-1.0)
    df_u = df_u.sort_values(["_br", "_sig"], ascending=[True, False]).drop_duplicates("source_id").drop(columns=["_br", "_sig"])
    df_u.to_csv(UNIQUE_CSV, index=False, encoding="utf-8", lineterminator="\n")
    keep_lcols = [c for c in LEDGER_COLS if c in df_u.columns]
    df_u[keep_lcols].to_csv(LEDGER_CSV, index=False, encoding="utf-8", lineterminator="\n")

    # Clean double-orbit hierarchical triples (B1).
    df_b1 = df_u.loc[df_u["final_bucket"] == BUCKET_CLEAN_DOUBLE_ORBIT_TRIPLE].copy()
    df_b1.to_csv(CLEAN_TRIPLES_CSV, index=False, encoding="utf-8", lineterminator="\n")

    # High-value showcase: clean/marginal systems with inner ZTF/Gaia eclipses, dark remnant >=1.2 Msun, or bound 4th body.
    b12 = (BUCKET_CLEAN_DOUBLE_ORBIT_TRIPLE, BUCKET_CLEAN_ORBIT_TREND_OR_MULTIPLANET)
    b123 = ALL_BUCKETS[:3]
    clean_cand = df_u["final_bucket"].isin(b123)
    is_ztf_ecl = df_u["ztf_eclipse_flag"].map(is_true_flag)
    is_veb = df_u["in_vari_eb"].map(is_true_flag)
    is_dark = df_u["has_dark_remnant_candidate_in_triple"].map(is_true_flag)
    is_dark_pair = df_u["dark_even_if_ms_pair"].map(is_true_flag)
    is_quad = df_u["has_resolved_bound_wide_companion_30arc"].map(is_true_flag)
    df_hi = df_u.loc[clean_cand & (is_ztf_ecl | is_veb | is_dark | is_quad)].copy()
    df_hi.to_csv(HIGHLIGHTS_CSV, index=False, encoding="utf-8", lineterminator="\n")

    # Benchmarks: pick best-ranked solution row per named RVCM system from df_u!
    benchmarks = []
    for name in ("55 Cnc", "14 Her", "Kepler-48", "47 UMa", "ups And", "HD 154857", "GJ 876", "BD+20 2457"):
        sub = df_u.loc[df_u["rvcm_source_name"].astype(str).str.strip() == name]
        if len(sub) == 0:
            sub = df.loc[df["rvcm_source_name"].astype(str).str.strip() == name]
        if len(sub):
            r0 = sub.iloc[0]
            benchmarks.append({
                "name": name, "source_id": str(r0["source_id"]), "solution_type": str(r0["solution_type"]),
                "final_bucket": str(r0["final_bucket"]), "stability_verdict": str(r0["stability_verdict"]),
                "p_in_d": float(r0["p_in_d"]) if pd.notna(r0["p_in_d"]) else None,
                "p_out_d": float(r0["p_out_d"]) if pd.notna(r0["p_out_d"]) else None,
                "delta_hill_mut": float(r0["delta_hill_mut"]) if pd.notna(r0["delta_hill_mut"]) else None,
            })

    puls_mask = df["architecture_family"] == ARCH_PULSATOR_PLUS_BINARY_OR_TREND
    all_ov_cols = list(TRACKED_OVERLAPS.keys()) + ["in_c020"]

    summary: dict[str, Any] = sanitize_json({
        "n_solution_rows": int(len(df)),
        "n_unique_systems": int(len(df_u)),
        "n_orphans_rescued": int((~df["in_gaia_source"].astype(bool)).sum()),
        "n_swapped_period_order_rows": int(df["period_order_swapped"].astype(bool).sum()),
        "n_swapped_in_orb_alt_mult": int(((df["solution_type"] == "OrbitalAlternativeMultiple") & df["period_order_swapped"].astype(bool)).sum()),
        "n_pulsation_sb1_rows": int(puls_mask.sum()),
        "n_pulsation_sb1_in_b4": int((puls_mask & (df["final_bucket"] == BUCKET_PULSATOR_OR_VARIABILITY)).sum()),
        "n_pulsation_sb1_in_b5": int((puls_mask & (df["final_bucket"] == BUCKET_DYNAMICAL_IMPOSTOR_SPURIOUS_PINNED_VIM)).sum()),
        "n_clean_with_nss_mass_flag": int((df_u["final_bucket"].isin(b12) & (df_u["nss_mass_flag"].astype(str).str.strip() != "")).sum()),
        "bucket_counts_rows": {b: int((df["final_bucket"] == b).sum()) for b in ALL_BUCKETS},
        "bucket_counts_unique_systems": {b: int((df_u["final_bucket"] == b).sum()) for b in ALL_BUCKETS},
        "architecture_counts_rows": {str(k): int(v) for k, v in df["architecture_family"].value_counts().items()},
        "stability_counts_double_orbit_rows": {str(k): int(v) for k, v in df.loc[df["architecture_family"] == ARCH_DOUBLE_KEPLERIAN_TRIPLE, "stability_verdict"].value_counts().items()},
        "kozai_lidov_counts_double_orbit_rows": {str(k): int(v) for k, v in df.loc[df["architecture_family"] == ARCH_DOUBLE_KEPLERIAN_TRIPLE, "kozai_lidov_status"].value_counts().items()},
        "kozai_lidov_counts_clean_b1_unique": {str(k): int(v) for k, v in df_b1["kozai_lidov_status"].value_counts().items()},
        "clean_double_orbit_triples_count": int(len(df_b1)),
        "highlights_ecl_dark_quad_count": int(len(df_hi)),
        "n_ztf_eclipsing_unique": int(is_ztf_ecl.sum()),
        "n_ztf_eclipsing_clean_b1_b3_unique": int((is_ztf_ecl & clean_cand).sum()),
        "n_vari_eb_unique": int(is_veb.sum()),
        "n_vari_eb_clean_b1_b2_unique": int((is_veb & df_u["final_bucket"].isin(b12)).sum()),
        "n_vari_eb_non_impostor_b1_b3_unique": int((is_veb & clean_cand).sum()),
        "n_dark_remnant_in_triple_unique": int(is_dark.sum()),
        "n_dark_remnant_clean_b1_b2_unique": int((is_dark & df_u["final_bucket"].isin(b12)).sum()),
        "n_dark_remnant_b3_unique": int((is_dark & (df_u["final_bucket"] == BUCKET_SUPP_MARGINAL_OR_CROWDED)).sum()),
        "n_dark_remnant_b5_impostor_unique": int((is_dark & (df_u["final_bucket"] == BUCKET_DYNAMICAL_IMPOSTOR_SPURIOUS_PINNED_VIM)).sum()),
        "n_dark_even_if_ms_pair_unique": int(is_dark_pair.sum()),
        "n_dark_even_if_ms_pair_non_impostor_unique": int((is_dark_pair & clean_cand).sum()),
        "n_bound_wide_4th_body_unique": int(is_quad.sum()),
        "n_bound_wide_4th_body_clean_b1_b2_unique": int((is_quad & df_u["final_bucket"].isin(b12)).sum()),
        "n_bound_wide_4th_body_b3_unique": int((is_quad & (df_u["final_bucket"] == BUCKET_SUPP_MARGINAL_OR_CROWDED)).sum()),
        "n_boundary_pinned_rows": int((df["is_boundary_pinned_period"].astype(bool) | df["is_boundary_pinned_ecc"].astype(bool)).sum()),
        "n_spurious_holl23_rows": int(df["spurious_scanangle_flag"].astype(bool).sum()),
        "n_ztf_analyzed_unique": int((pd.to_numeric(df_u.get("ztf_n_pts", 0), errors="coerce").fillna(0) >= 12).sum()),
        "n_neowise_vetted_unique": int(df_u["neowise_ir_vetted"].map(is_true_flag).sum()) if "neowise_ir_vetted" in df_u.columns else 0,
        "cross_catalog_overlaps_unique": {col: int(df_u[col].sum()) for col in sorted(all_ov_cols)},
        "benchmarks": benchmarks,
    })
    with PHASE2_JSON.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write(dumps_strict_json(summary))
    print(
        f"[Phase 2] Master={len(df):,} rows | Unique={len(df_u):,} | B1 triples={len(df_b1):,} | "
        f"PulsSB1 B4/B5={summary['n_pulsation_sb1_in_b4']}/{summary['n_pulsation_sb1_in_b5']} | "
        f"Dark B1+B2/B3/B5={summary['n_dark_remnant_clean_b1_b2_unique']}/{summary['n_dark_remnant_b3_unique']}/{summary['n_dark_remnant_b5_impostor_unique']} | "
        f"Highlights={len(df_hi):,}",
        flush=True,
    )


if __name__ == "__main__":
    main()
