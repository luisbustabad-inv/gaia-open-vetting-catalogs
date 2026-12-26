"""Phase 2 (Color #17): Classify all high-f(M) Gaia SB1 orbits, compute M2_min & BJD_TDB.

Outputs:
- ``data/processed/color17_sb1_master.csv``
- ``data/processed/c017_dark_remnant_tap_in_targets.csv`` (clean Bucket-1 follow-up targets)
- ``reports/c017_phase2_summary.json`` (strict RFC-8259)

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path
from typing import Any

import astropy.units as u
import numpy as np
import pandas as pd
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time

SRC_DIR = Path(__file__).resolve().parent
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from sb1_dark_math import (
    BUCKET_DORMANT_REMNANT,
    BUCKET_ECLIPSING_OR_LUMINOUS,
    BUCKET_LOW_ZTF_OR_SATURATED,
    BUCKET_SPURIOUS_OR_BLEND,
    BUCKET_TRIPLE_OR_PULSATOR,
    SAFE_NA_VALUES,
    classify_sb1_candidate,
    compare_gaia_and_ztf_periods,
    estimate_primary_parameters,
    hmjd_utc_to_bjd_tdb,
    sanitize_json,
)

C017_ROOT = Path(__file__).resolve().parents[1]
PROC_DIR = C017_ROOT / "data" / "processed"
REP_DIR = C017_ROOT / "reports"

METRICS_CSV = PROC_DIR / "c017_phase1_metrics.csv"
MASTER_CSV = PROC_DIR / "color17_sb1_master.csv"
TAP_IN_CSV = PROC_DIR / "c017_dark_remnant_tap_in_targets.csv"
ALL_13_CSV = PROC_DIR / "c017_all_13_remnant_candidates.csv"
SUMMARY_JSON = REP_DIR / "c017_phase2_summary.json"

PALOMAR_LOC = EarthLocation.of_site("Palomar")

_LIT_SPEC_NOTES = {
    "440218930776209664": "LAMOST J030719.47+523014.2: Be* emission-line star (OBA SB1; web/LAMOST audit)",
    "4341334461557059328": "PEPSI/MagE follow-up classified as SB2; no FLAME; high RUWE=5.58",
    "1919455592216723072": "SB2 in Gaia compact-object follow-up; F2/F1_860=1.16",
    "1342147666203453312": "TOI-2121; high RUWE=10.69; F2/F1_860=1.60",
    "1957170078000152064": "FLAME-vetted MS host; F2/F1_860=5.98; RUWE=1.43; VSX_GAIA_AUTO ROT",
    "2929565719083290240": "VSX_INDEPENDENT EB (ASASSN-V J070822.95-195357.0); F2/F1_860=0.53 (EB/ELL degeneracy)",
    "505438245385791744": "VSX_INDEPENDENT EB: (ZTF J020343.85+581058.0); NO_FLAME_UNCONSTRAINED",
    "3331748140308820352": "VSX_INDEPENDENT L (ASASSN-V J062052.69+121507.8); NO_FLAME_UNCONSTRAINED",
}


def _to_f(val: Any) -> float:
    """Convert scalar safely to finite float or NaN."""
    if val is None:
        return float("nan")
    try:
        x = float(val)
    except (TypeError, ValueError):
        return float("nan")
    return x if math.isfinite(x) else float("nan")


def _clean_s(val: Any) -> str:
    """Convert scalar safely to stripped string without 'nan' literal."""
    if val is None or (isinstance(val, float) and not math.isfinite(val)):
        return ""
    s = str(val).strip()
    return "" if s.lower() == "nan" else s


def _mjd_to_bjd_tdb(hmjd_utc: float, ra_deg: float, dec_deg: float) -> float:
    """Convert SNAD mid-exposure HMJD_UTC to exact BJD_TDB (Trap #21)."""
    return float(hmjd_utc_to_bjd_tdb(hmjd_utc, ra_deg, dec_deg))


def main() -> None:
    """Derive primary/companion physics, classify blindly, compute BJD_TDB, and benchmark VSX."""
    PROC_DIR.mkdir(parents=True, exist_ok=True)
    REP_DIR.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(
        METRICS_CSV,
        dtype={
            "source_id": str, "nss_model": str, "gaia_flags": str, "halo_class": str,
            "vsx_name": str, "vsx_type": str, "vsx_period_d": str, "vsx_sep_arcsec": str,
            "vsx_provenance": str,
        },
        keep_default_na=False,
        na_values=SAFE_NA_VALUES,
    )

    phys_rows: list[dict[str, Any]] = []
    fb_l, bc_l, rsn_l, pm_l, bjd_l = [], [], [], [], []

    for r in df.to_dict(orient="records"):
        phys = estimate_primary_parameters(r)
        phys_rows.append(phys)
        merged_r = {**r, **phys}
        fb, bc, rsn = classify_sb1_candidate(merged_r)
        fb_l.append(fb)
        bc_l.append(bc)
        rsn_l.append(rsn)

        ztf_p = _to_f(r.get("bls_period_d")) if math.isfinite(_to_f(r.get("bls_period_d"))) else (
            _to_f(r.get("forced_bls_period_d")) if math.isfinite(_to_f(r.get("forced_bls_period_d"))) else _to_f(r.get("orb_period_d"))
        )
        pm_l.append(compare_gaia_and_ztf_periods(_to_f(r.get("gaia_per_d")), ztf_p))

        t0_mjd = float("nan")
        if bc == "BLIND_ECLIPSING_HIGH_FM_SB1":
            t0_mjd = _to_f(r.get("bls_t0_mjd")) if math.isfinite(_to_f(r.get("bls_t0_mjd"))) else _to_f(r.get("forced_bls_t0_mjd"))
        elif bc == "BLIND_ELLIPSOIDAL_COMPACT_REMNANT":
            t0_mjd = _to_f(r.get("forced_t0_min_mjd")) if math.isfinite(_to_f(r.get("forced_t0_min_mjd"))) else _to_f(r.get("harm_t0_min_mjd"))
        bjd_l.append(_mjd_to_bjd_tdb(t0_mjd, _to_f(r.get("ra")), _to_f(r.get("dec"))) if math.isfinite(t0_mjd) else float("nan"))

    df_phys = pd.DataFrame(phys_rows)
    extra_df = pd.DataFrame({
        "final_bucket": fb_l,
        "blind_class": bc_l,
        "decision_reason": rsn_l,
        "period_match_gaia_ztf": pm_l,
        "t0_min_bjd_tdb": bjd_l,
        "ztf_time_origin": ["SNAD_HMJD_UTC_MID"] * len(fb_l),
        "rvs860_contrast_status": [
            "NO_FLAME_UNCONSTRAINED"
            if not bool(p.get("has_flame_params"))
            else (
                "STRICT_SINGLE_MS_RULED_OUT_860NM"
                if bool(p.get("single_ms_ruled_out_rvs860"))
                else (
                    "FLAME_PASS_BORDERLINE_860NM"
                    if math.isfinite(_to_f(p.get("f2_ms_over_f1_rvs860"))) and _to_f(p.get("f2_ms_over_f1_rvs860")) >= 0.50
                    else "GLARE_COMPANION_POSSIBLE_860NM"
                )
            )
            for p in phys_rows
        ],
        "is_indep_vsx_flagged": [str(v).strip() == "VSX_INDEPENDENT" for v in df["vsx_provenance"].tolist()],
        "lit_spec_note": [_LIT_SPEC_NOTES.get(str(s).strip(), "") for s in df["source_id"].tolist()],
    })
    overlap = [c for c in list(df_phys.columns) + list(extra_df.columns) if c in df.columns]
    base_df = df.drop(columns=overlap).reset_index(drop=True) if overlap else df.reset_index(drop=True)
    df = pd.concat([base_df, df_phys.reset_index(drop=True), extra_df.reset_index(drop=True)], axis=1)
    assert df.columns.is_unique, "Duplicate columns in color17_sb1_master.csv!"
    df.to_csv(MASTER_CSV, index=False)

    # Top spectroscopist "tap-in" dark-remnant candidates absent from independent VSX BH/EB/pulsator entries.
    remnants = df[df["final_bucket"] == BUCKET_DORMANT_REMNANT].copy()
    tier_ord = {
        "BLIND_DORMANT_BH_OR_NS_DETACHED": 0,
        "BLIND_ELLIPSOIDAL_COMPACT_REMNANT": 1,
        "BLIND_DORMANT_MASSIVE_WD_OR_NS_MS_HOST": 2,
        "BLIND_DORMANT_BH_OR_NS_NO_FLAME_UNCONSTRAINED": 3,
    }
    remnants["_tr"] = remnants["blind_class"].map(tier_ord).fillna(9)
    remnants["_m2lo"] = pd.to_numeric(remnants["m2_min_1sig_lo_msun"], errors="coerce").fillna(0.0)
    all_13 = remnants.sort_values(["_tr", "_m2lo"], ascending=[True, False]).drop(columns=["_tr", "_m2lo"])
    all_13.to_csv(ALL_13_CSV, index=False)
    tap_in = all_13[all_13["vsx_provenance"].astype(str) != "VSX_INDEPENDENT"].copy()
    tap_in.to_csv(TAP_IN_CSV, index=False)

    # Blind independent VSX benchmarks (clean, unsaturated G>=12.6, n_ztf>=30).
    clean_ev = df[
        (df["halo_class"] == "CLEAN")
        & (pd.to_numeric(df["phot_g_mean_mag"], errors="coerce") >= 12.6)
        & (pd.to_numeric(df["n_ztf_tot"], errors="coerce").fillna(0) >= 30)
    ].copy()
    indep = clean_ev[clean_ev["vsx_provenance"] == "VSX_INDEPENDENT"].copy()
    vt_u = indep["vsx_type"].astype(str).str.upper()
    v_ecl = indep[vt_u.str.contains(r"\b(?:EA|EB|EW|E)\b", regex=True, na=False)]
    v_ea = indep[vt_u.str.contains(r"\bEA\b", regex=True, na=False)]
    v_puls = indep[vt_u.str.contains(r"\b(?:CEP|DCEP|CW|CWA|CWB|RRAB|RRC|RR|DSCT|HADS|SXPHE)\b", regex=True, na=False)]

    bucket_order = [
        BUCKET_DORMANT_REMNANT,
        BUCKET_ECLIPSING_OR_LUMINOUS,
        BUCKET_TRIPLE_OR_PULSATOR,
        BUCKET_SPURIOUS_OR_BLEND,
        BUCKET_LOW_ZTF_OR_SATURATED,
    ]
    bc_counts = {b: int((df["final_bucket"] == b).sum()) for b in bucket_order}
    sub_counts = df["blind_class"].value_counts().to_dict()
    vsx_prov = df["vsx_provenance"].value_counts().to_dict()

    def _ser(r: dict[str, Any]) -> dict[str, Any]:
        def _rn(k: str, nd: int = 3) -> float | None:
            v = _to_f(r.get(k))
            return round(v, nd) if math.isfinite(v) else None
        return {
            "source_id": str(r["source_id"]),
            "nss_model": _clean_s(r.get("nss_model")),
            "phot_g_mean_mag": _rn("phot_g_mean_mag", 2),
            "dist_pc": _rn("dist_pc", 1),
            "mg0": _rn("mg0", 2),
            "bprp0": _rn("bprp0", 2),
            "primary_evol_class": _clean_s(r.get("primary_evol_class")),
            "gaia_per_d": _rn("gaia_per_d", 4),
            "gaia_k1_kms": _rn("gaia_k1_kms", 2),
            "gaia_ecc": _rn("gaia_ecc", 3),
            "f_mass_msun": _rn("f_mass_msun", 3),
            "f_mass_err_msun": _rn("f_mass_err_msun", 3),
            "m1_est_msun": _rn("m1_est_msun", 2),
            "m1_source": _clean_s(r.get("m1_source")),
            "m2_min_msun": _rn("m2_min_msun", 2),
            "m2_min_1sig_lo_msun": _rn("m2_min_1sig_lo_msun", 2),
            "l1_source": _clean_s(r.get("l1_source")),
            "has_flame_params": bool(str(r.get("has_flame_params", "")).strip().lower() in ("true", "1", "1.0")),
            "teff1_eff_k": _rn("teff1_eff_k", 0),
            "l2_ms_over_l1": _rn("l2_ms_over_l1", 3),
            "f2_ms_over_f1_rvs860": _rn("f2_ms_over_f1_rvs860", 3),
            "roche_fill_peri": _rn("roche_fill_peri", 3),
            "blind_class": _clean_s(r.get("blind_class")),
            "t0_min_bjd_tdb": _rn("t0_min_bjd_tdb", 5),
            "forced_amp2": _rn("forced_amp2", 4),
            "forced_lono_log10_fap": _rn("forced_lono_log10_fap", 1),
            "bls_period_d": _rn("bls_period_d", 5),
            "bls_depth_mag": _rn("bls_depth_mag", 3),
            "vsx_provenance": _clean_s(r.get("vsx_provenance")),
            "vsx_name": _clean_s(r.get("vsx_name")),
            "vsx_type": _clean_s(r.get("vsx_type")),
            "vsx_period_d": _clean_s(r.get("vsx_period_d")),
        }

    top_remnants = tap_in.head(25)
    top_bh_all = remnants.sort_values("m2_min_1sig_lo_msun", ascending=False).head(25)
    top_triples = df[df["blind_class"] == "BLIND_HIERARCHICAL_TRIPLE_ZTF_P_CONFLICT"].sort_values("f_mass_msun", ascending=False).head(15)

    summary = {
        "n_total": int(len(df)),
        "final_bucket_counts": bc_counts,
        "blind_class_counts": sub_counts,
        "vsx_provenance_counts": vsx_prov,
        "n_dark_remnant_total": int(len(remnants)),
        "n_dark_remnant_tap_in_unlisted": int(len(tap_in)),
        "n_tier1a_bh_ns_detached": int((df["blind_class"] == "BLIND_DORMANT_BH_OR_NS_DETACHED").sum()),
        "n_tier1b_massive_wd_ns_ms": int((df["blind_class"] == "BLIND_DORMANT_MASSIVE_WD_OR_NS_MS_HOST").sum()),
        "n_tier1c_ellipsoidal_remnant": int((df["blind_class"] == "BLIND_ELLIPSOIDAL_COMPACT_REMNANT").sum()),
        "n_tier1d_no_flame_unconstrained": int((df["blind_class"] == "BLIND_DORMANT_BH_OR_NS_NO_FLAME_UNCONSTRAINED").sum()),
        "n_dark_remnant_flame_verified": int(
            (remnants["has_flame_params"].astype(str).str.lower().isin(["true", "1", "1.0"])).sum()
        ),
        "n_strict_single_ms_ruled_out": int(
            remnants["single_ms_ruled_out_rvs860"].astype(str).str.lower().isin(["true", "1", "1.0"]).sum()
        ),
        "n_strict_single_ms_ruled_out_bol": int(
            remnants["single_ms_ruled_out_bol"].astype(str).str.lower().isin(["true", "1", "1.0"]).sum()
        ),
        "n_luminous_giant_glare_vetoed": int((df["blind_class"] == "BLIND_LUMINOUS_GIANT_CAN_HIDE_MS_COMPANION").sum()),
        "n_trap16_pulsator_mimics": int((df["blind_class"] == "BLIND_PULSATOR_RV_ORBIT_MIMIC").sum()),
        "n_trap16_period_aliases": int((df["blind_class"] == "BLIND_FP_GAIA_ZTF_PERIOD_ALIAS").sum()),
        "n_trap16_hierarchical_triples": int((df["blind_class"] == "BLIND_HIERARCHICAL_TRIPLE_ZTF_P_CONFLICT").sum()),
        "n_trap16_astrometric_triples": int((df["blind_class"] == "BLIND_ASTROMETRIC_TRIPLE_HIGH_RUWE").sum()),
        "blind_benchmark": {
            "indep_vsx_ecl_n": int(len(v_ecl)),
            "indep_vsx_ecl_caught_ecl_or_triple": int(
                v_ecl["blind_class"].isin(["BLIND_ECLIPSING_HIGH_FM_SB1", "BLIND_HIERARCHICAL_TRIPLE_ZTF_P_CONFLICT", "BLIND_FP_GAIA_ZTF_PERIOD_ALIAS"]).sum()
            ) if len(v_ecl) else 0,
            "indep_vsx_ecl_excluded_from_remnant": int((v_ecl["final_bucket"] != BUCKET_DORMANT_REMNANT).sum()) if len(v_ecl) else 0,
            "indep_vsx_ea_n": int(len(v_ea)),
            "indep_vsx_ea_excluded_from_remnant": int((v_ea["final_bucket"] != BUCKET_DORMANT_REMNANT).sum()) if len(v_ea) else 0,
            "indep_vsx_puls_n": int(len(v_puls)),
            "indep_vsx_puls_caught_mimic": int((v_puls["final_bucket"] == BUCKET_TRIPLE_OR_PULSATOR).sum()) if len(v_puls) else 0,
            "indep_vsx_puls_excluded_from_remnant": int((v_puls["final_bucket"] != BUCKET_DORMANT_REMNANT).sum()) if len(v_puls) else 0,
        },
        "top_unlisted_dark_remnants": [_ser(r) for r in top_remnants.to_dict(orient="records")],
        "top_all_dark_remnants": [_ser(r) for r in top_bh_all.to_dict(orient="records")],
        "top_hierarchical_triples": [_ser(r) for r in top_triples.to_dict(orient="records")],
    }
    SUMMARY_JSON.write_text(json.dumps(sanitize_json(summary), indent=2, allow_nan=False) + "\n", encoding="utf-8")

    print("\n=== COLOR #17 FINAL 5-BUCKET COUNTS ===", flush=True)
    for b, c in bc_counts.items():
        print(f"  {b:<45s}: {c:5d} ({100.0 * c / len(df):5.2f}%)", flush=True)
    print(
        f"\nDark remnants: {len(remnants)} total ({len(tap_in)} unlisted in indep. VSX) | "
        f"T1A={summary['n_tier1a_bh_ns_detached']} | T1B={summary['n_tier1b_massive_wd_ns_ms']} | T1C={summary['n_tier1c_ellipsoidal_remnant']}",
        flush=True,
    )
    print(
        f"Trap #16 catches: pulsator_mimics={summary['n_trap16_pulsator_mimics']} | "
        f"period_aliases={summary['n_trap16_period_aliases']} | "
        f"hier_triples={summary['n_trap16_hierarchical_triples']} | "
        f"astro_triples={summary['n_trap16_astrometric_triples']}",
        flush=True,
    )
    print(f"Blind benchmark: {summary['blind_benchmark']}", flush=True)


if __name__ == "__main__":
    main()
