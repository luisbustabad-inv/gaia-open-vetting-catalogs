"""Step 2: Empirical cooling-locus calibration, positive-control verification,
Block 1 audit of Murillo-Ojeda+26 (456 stars), Block 2 cool/high-RUWE candidate
selection, and LS-DR10 6-arcsec optical neighbor audit.
"""

from __future__ import annotations

import argparse
import io
import json
from pathlib import Path
import sys
import time
from typing import Any

import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from c002_wd_ir.src.wd_ir_math import (
    CATWISE2020_PM_EPOCH_MJD,
    GAIA_DR3_EPOCH_MJD,
    LN10,
    angular_separation_arcsec,
    evaluate_ir_excess,
    fit_empirical_ir_locus,
    gaia_abs_mag_g,
    propagate_ra_dec,
    proper_motion_consistency,
    riello_c_star,
    riello_sigma_c_star,
    tractor_wise_to_vega,
)

C2_DIR = Path(__file__).resolve().parents[1]
RAW_DIR = C2_DIR / "data" / "raw"
PROC_DIR = C2_DIR / "data" / "processed"
REP_DIR = C2_DIR / "reports"
NEIGHBOR_CACHE_PATH = RAW_DIR / "optical_neighbors_6arcsec_cache.csv"
DATALAB_TAP_URL = "https://datalab.noirlab.edu/tap/sync"

POSITIVE_CONTROLS: dict[int, str] = {
    2660358032257156736: "G29-38",
    291057843317534464: "WD 0145+234",
    3251748915515143296: "GD 56",
    325899163483416704: "LSPM J0207+3331",
    3796414192429498880: "WD 1145+017",
}
HIGH_PM_CONTROLS: set[int] = {
    2660358032257156736,
    291057843317534464,
    3251748915515143296,
    325899163483416704,
}


def _clean_flag_str(series: pd.Series, width: int | None = None) -> pd.Series:
    """Normalize numeric/null quality-flag columns into clean zero-padded strings."""
    def _fmt(v: Any) -> str:
        """Convert one flag cell to a stripped string (removing trailing ``.0`` if present)."""
        if pd.isna(v):
            return ""
        s = str(v).strip()
        if s in ("", "nan", "None", "<NA>"):
            return ""
        if s.endswith(".0"):
            s = s[:-2]
        if width is not None and s.isdigit() and len(s) < width:
            s = s.zfill(width)
        return s

    return series.apply(_fmt)


def _to_nullable_int64(series: pd.Series) -> pd.Series:
    """Convert a string/object ID series into nullable pandas Int64 without float64 precision loss."""
    vals = []
    for v in series:
        if pd.isna(v):
            vals.append(pd.NA)
            continue
        s = str(v).strip()
        if s.endswith(".0"):
            s = s[:-2]
        if s in ("", "nan", "NaN", "None", "<NA>"):
            vals.append(pd.NA)
        else:
            vals.append(int(s))
    return pd.Series(pd.array(vals, dtype="Int64"), index=series.index)


def load_and_merge_master() -> pd.DataFrame:
    """Merge Gaia DR3, LS-DR10 Tractor, CatWISE2020, and M26 tables and compute derived metrics."""
    union_df = pd.read_csv(
        RAW_DIR / "union_gaia_sources.csv",
        dtype={"source_id": str, "control_name": str},
    )
    union_df["source_id"] = _to_nullable_int64(union_df["source_id"]).astype("int64")
    union_df["control_name"] = union_df["control_name"].fillna("")
    v10_ids_p = RAW_DIR / "gaia_100pc_wds_v1_0_16385_ids.txt"
    if v10_ids_p.exists():
        v10_set = {int(l.strip()) for l in v10_ids_p.read_text(encoding="utf-8").splitlines() if l.strip()}
        union_df["in_v1_0_16385"] = union_df["source_id"].isin(v10_set)
    else:
        union_df["in_v1_0_16385"] = True

    ls_df = pd.read_csv(
        RAW_DIR / "ls_dr10_tractor_matches.csv",
        dtype={"source_id": str, "ls_id": str, "brickid": str, "objid": str, "ref_id": str, "type": str, "ref_cat": str, "matched_via": str},
    )
    if not ls_df.empty:
        ls_df["source_id"] = _to_nullable_int64(ls_df["source_id"]).astype("int64")
        for _idc in ("ls_id", "brickid", "objid", "ref_id"):
            ls_df[_idc] = _to_nullable_int64(ls_df[_idc])
        ls_df = ls_df.rename(columns={"matched_via": "ls_matched_via"})

    cw_df = pd.read_csv(
        RAW_DIR / "catwise2020_matches.csv",
        dtype={"source_id": str, "ab_flags": str, "cc_flags": str, "cw_source_id": str, "matched_via": str},
    )
    if not cw_df.empty:
        cw_df["source_id"] = _to_nullable_int64(cw_df["source_id"]).astype("int64")
        cw_df["ab_flags"] = _clean_flag_str(cw_df["ab_flags"], width=2)
        cw_df["cc_flags"] = _clean_flag_str(cw_df["cc_flags"], width=4)
        cw_df = cw_df.rename(columns={"matched_via": "cw_matched_via"})

    m26_df = pd.read_csv(RAW_DIR / "murillo_ojeda_2026_wdw7.csv", dtype={"Gaia_id": str})
    m26_df["source_id"] = _to_nullable_int64(m26_df["Gaia_id"]).astype("int64")
    m26_rename = {
        "Distance": "m26_distance",
        "G_abs": "m26_g_abs",
        "Excess_type": "m26_excess_type",
        "Excess_beginning": "m26_excess_beginning",
        "PDA_JE_23": "m26_pda_je23",
        "Teff_JE_23": "m26_teff_je23",
        "logg_JE_23": "m26_logg_je23",
        "M_JE_23": "m26_m_je23",
    }
    keep_m26 = ["source_id"] + [c for c in m26_rename if c in m26_df.columns]
    m26_sub = m26_df[keep_m26].rename(columns=m26_rename).drop_duplicates(subset=["source_id"])

    df = union_df.merge(ls_df, on="source_id", how="left")
    df = df.merge(cw_df, on="source_id", how="left")
    df = df.merge(m26_sub, on="source_id", how="left")

    # Compute all derived columns cleanly via dict + single concat (zero DataFrame fragmentation)
    derived: dict[str, Any] = {}
    derived["dist_pc"] = 1000.0 / df["parallax"]
    derived["M_G"] = gaia_abs_mag_g(df["phot_g_mean_mag"], df["parallax"])
    c_star = riello_c_star(df["bp_rp"], df["phot_bp_rp_excess_factor"])
    sigma_c_star = riello_sigma_c_star(df["phot_g_mean_mag"])
    pass_cstar = np.abs(c_star) < (3.0 * sigma_c_star)
    pass_low_ruwe = (df["ruwe"] < 1.4).to_numpy(dtype=bool)

    derived["c_star"] = c_star
    derived["sigma_c_star"] = sigma_c_star
    derived["pass_cstar"] = pass_cstar
    derived["pass_low_ruwe"] = pass_low_ruwe
    derived["pm_tot_mas_yr"] = np.hypot(df["pmra"].fillna(0.0), df["pmdec"].fillna(0.0))

    g_snr = df["phot_g_mean_flux_over_error"].to_numpy(dtype=np.float64)
    g_mag_err = np.where(np.isfinite(g_snr) & (g_snr > 0.0), (2.5 / LN10) / g_snr, 0.005)
    derived["g_mag_err"] = g_mag_err

    vega = tractor_wise_to_vega(
        df["flux_w1"],
        df["flux_ivar_w1"],
        df["flux_w2"],
        df["flux_ivar_w2"],
    )
    derived["w1_ls"] = vega["w1_vega"]
    derived["w1_ls_err"] = vega["w1_err"]
    derived["w1_ls_snr"] = vega["w1_snr"]
    derived["w2_ls"] = vega["w2_vega"]
    derived["w2_ls_err"] = vega["w2_err"]
    derived["w2_ls_snr"] = vega["w2_snr"]

    g_mag = df["phot_g_mean_mag"].to_numpy(dtype=np.float64)
    derived["gw1_ls"] = g_mag - vega["w1_vega"]
    derived["gw1_ls_err"] = np.hypot(g_mag_err, vega["w1_err"])
    derived["gw2_ls"] = g_mag - vega["w2_vega"]
    derived["gw2_ls_err"] = np.hypot(g_mag_err, vega["w2_err"])
    derived["w1w2_ls"] = vega["w1_vega"] - vega["w2_vega"]
    derived["w1w2_ls_err"] = np.hypot(vega["w1_err"], vega["w2_err"])

    w1_cw = df["w1mpro_pm"].where(df["w1mpro_pm"].notna(), df["w1mpro"]).to_numpy(dtype=np.float64)
    w1_cw_err = df["w1sigmpro_pm"].where(df["w1sigmpro_pm"].notna(), df["w1sigmpro"]).to_numpy(dtype=np.float64)
    w1_cw_snr = df["w1snr_pm"].where(df["w1snr_pm"].notna(), df["w1snr"]).to_numpy(dtype=np.float64)
    w2_cw = df["w2mpro_pm"].where(df["w2mpro_pm"].notna(), df["w2mpro"]).to_numpy(dtype=np.float64)
    w2_cw_err = df["w2sigmpro_pm"].where(df["w2sigmpro_pm"].notna(), df["w2sigmpro"]).to_numpy(dtype=np.float64)
    w2_cw_snr = df["w2snr_pm"].where(df["w2snr_pm"].notna(), df["w2snr"]).to_numpy(dtype=np.float64)

    derived["w1_cw"] = w1_cw
    derived["w1_cw_err"] = w1_cw_err
    derived["w1_cw_snr"] = w1_cw_snr
    derived["w2_cw"] = w2_cw
    derived["w2_cw_err"] = w2_cw_err
    derived["w2_cw_snr"] = w2_cw_snr

    derived["gw1_cw"] = g_mag - w1_cw
    derived["gw1_cw_err"] = np.hypot(g_mag_err, w1_cw_err)
    derived["gw2_cw"] = g_mag - w2_cw
    derived["gw2_cw_err"] = np.hypot(g_mag_err, w2_cw_err)
    derived["w1w2_cw"] = w1_cw - w2_cw
    derived["w1w2_cw_err"] = np.hypot(w1_cw_err, w2_cw_err)

    ra_at_cw, dec_at_cw = propagate_ra_dec(
        df["ra"],
        df["dec"],
        df["pmra"],
        df["pmdec"],
        GAIA_DR3_EPOCH_MJD,
        CATWISE2020_PM_EPOCH_MJD,
    )
    cw_ra_ref = df["cw_ra_pm"].where(df["cw_ra_pm"].notna(), df["cw_ra"])
    cw_dec_ref = df["cw_dec_pm"].where(df["cw_dec_pm"].notna(), df["cw_dec"])
    derived["gaia_cw_epoch_sep_arcsec"] = angular_separation_arcsec(ra_at_cw, dec_at_cw, cw_ra_ref, cw_dec_ref)

    pm_res = proper_motion_consistency(
        df["pmra"],
        df["pmra_error"],
        df["pmdec"],
        df["pmdec_error"],
        df["cw_pmra"],
        df["cw_sigpmra"],
        df["cw_pmdec"],
        df["cw_sigpmdec"],
        cw_sys_floor_mas_yr=15.0,
    )
    derived["chi2_comoving"] = pm_res["chi2_comoving"]
    derived["chi2_static"] = pm_res["chi2_static"]
    derived["delta_chi2_pm"] = pm_res["delta_chi2_pm"]
    derived["pm_verdict"] = pm_res["pm_verdict"]

    stratum = np.full(len(df), "external_control_or_m26", dtype=object)
    m100 = df["in_100pc_sample"].to_numpy(dtype=bool)
    bp_rp = df["bp_rp"].to_numpy(dtype=np.float64)
    stratum[m100 & (~pass_cstar)] = "cstar_flagged"
    stratum[m100 & pass_cstar & (~pass_low_ruwe)] = "high_ruwe_clean_cstar"
    stratum[m100 & pass_cstar & pass_low_ruwe & (bp_rp < 0.86)] = "warm_clean"
    stratum[m100 & pass_cstar & pass_low_ruwe & (bp_rp >= 0.86)] = "cool_clean"
    derived["stratum"] = stratum

    df = pd.concat([df, pd.DataFrame(derived, index=df.index)], axis=1)
    return df


def fit_and_apply_loci(df: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Fit empirical WD cooling loci on clean isolated stars and evaluate excess significances."""
    bin_centers = np.arange(-0.45, 1.751, 0.05)

    ls_gw1_mask = (
        df["in_100pc_sample"].astype(bool)
        & (df["ruwe"] < 1.4)
        & df["pass_cstar"].astype(bool)
        & (df["type"].fillna("") == "PSF")
        & (df["wisemask_w1"].fillna(-1) == 0)
        & (df["fracflux_w1"].fillna(99.0) < 0.20)
        & (df["w1_ls_snr"].fillna(0.0) >= 10.0)
    )
    ls_w2_mask = (
        ls_gw1_mask
        & (df["wisemask_w2"].fillna(-1) == 0)
        & (df["fracflux_w2"].fillna(99.0) < 0.20)
        & (df["w2_ls_snr"].fillna(0.0) >= 5.0)
    )
    cw_base = (
        df["in_100pc_sample"].astype(bool)
        & (df["ruwe"] < 1.4)
        & df["pass_cstar"].astype(bool)
        & (df["cc_flags"].fillna("") == "0000")
        & (df["ab_flags"].fillna("") == "00")
        & (df["w1_cw_snr"].fillna(0.0) >= 10.0)
    )

    specs = [
        ("ls_gw1", ls_gw1_mask, "gw1_ls", "gw1_ls_err", "gw1_ls"),
        ("ls_gw2", ls_w2_mask, "gw2_ls", "gw2_ls_err", "gw2_ls"),
        ("ls_w1w2", ls_w2_mask, "w1w2_ls", "w1w2_ls_err", "w1w2_ls"),
        ("cw_gw1", cw_base, "gw1_cw", "gw1_cw_err", "gw1_cw"),
        ("cw_gw2", cw_base & (df["w2_cw_snr"].fillna(0.0) >= 5.0), "gw2_cw", "gw2_cw_err", "gw2_cw"),
        ("cw_w1w2", cw_base & (df["w2_cw_snr"].fillna(0.0) >= 5.0), "w1w2_cw", "w1w2_cw_err", "w1w2_cw"),
    ]

    locus_frames = []
    extra_cols: dict[str, Any] = {}
    for name, mask, col_val, col_err, out_prefix in specs:
        sub = df[mask]
        loc = fit_empirical_ir_locus(
            sub["bp_rp"],
            sub[col_val],
            sub[col_err],
            bin_centers=bin_centers,
            half_width=0.05,
            min_count=20,
            min_intrinsic_scatter=0.03,
        )
        loc.insert(0, "locus_name", name)
        locus_frames.append(loc)

        pred, lsig, ex, sig_ex, in_rng = evaluate_ir_excess(
            df["bp_rp"], df[col_val], df[col_err], loc, use_upper_sigma=False
        )
        extra_cols[f"pred_{out_prefix}"] = pred
        extra_cols[f"lsig_{out_prefix}"] = lsig
        extra_cols[f"ex_{out_prefix}"] = ex
        extra_cols[f"sigma_{out_prefix}"] = sig_ex
        extra_cols[f"in_locus_{out_prefix}"] = in_rng

        _, lsig_u, _, sig_ex_u, _ = evaluate_ir_excess(
            df["bp_rp"], df[col_val], df[col_err], loc, use_upper_sigma=True
        )
        extra_cols[f"lsig_{out_prefix}_upper"] = lsig_u
        extra_cols[f"sigma_{out_prefix}_upper"] = sig_ex_u

    df = pd.concat([df, pd.DataFrame(extra_cols, index=df.index)], axis=1)
    all_loci = pd.concat(locus_frames, ignore_index=True)
    return df, all_loci


def check_positive_controls(df: pd.DataFrame) -> tuple[pd.DataFrame, list[str]]:
    """Verify the 5 known dusty WD controls pass Tractor cleanliness, PM, and excess checks."""
    ctrl = df[df["source_id"].isin(POSITIVE_CONTROLS.keys())].copy()
    ctrl["control_name"] = ctrl["source_id"].map(POSITIVE_CONTROLS)
    ctrl["max_sigma_ls_g"] = np.fmax(ctrl["sigma_gw1_ls"].fillna(-99.0), ctrl["sigma_gw2_ls"].fillna(-99.0))
    ctrl["max_sigma_ls_upper_g"] = np.fmax(
        ctrl["sigma_gw1_ls_upper"].fillna(-99.0), ctrl["sigma_gw2_ls_upper"].fillna(-99.0)
    )

    failures: list[str] = []
    for sid, cname in POSITIVE_CONTROLS.items():
        sub = ctrl[ctrl["source_id"] == sid]
        if sub.empty:
            failures.append(f"{cname} ({sid}): missing from master table")
            continue
        r = sub.iloc[0]
        reasons = []
        if pd.isna(r["ls_id"]):
            reasons.append("not in LS-DR10")
        if str(r.get("type", "")) != "PSF":
            reasons.append(f"type={r.get('type')}")
        if not (pd.notna(r["fracflux_w1"]) and float(r["fracflux_w1"]) < 0.20):
            reasons.append(f"fracflux_w1={r['fracflux_w1']}")
        if r["wisemask_w1"] != 0:
            reasons.append(f"wisemask_w1={r['wisemask_w1']}")
        if sid in HIGH_PM_CONTROLS and r["pm_verdict"] != "COMOVING":
            reasons.append(f"pm_verdict={r['pm_verdict']} (expected COMOVING)")
        elif r["pm_verdict"] == "STATIC_CONTAMINANT":
            reasons.append("pm_verdict=STATIC_CONTAMINANT")
        if not (pd.notna(r["max_sigma_ls_g"]) and float(r["max_sigma_ls_g"]) >= 4.0):
            reasons.append(f"max_sigma_ls_g={r['max_sigma_ls_g']:.2f}")
        if reasons:
            failures.append(f"{cname} ({sid}): " + ", ".join(reasons))

    return ctrl.sort_values("bp_rp"), failures


def classify_block1_murillo2026(df: pd.DataFrame) -> pd.DataFrame:
    """Assign Tractor deblending, artifact, and PM audit classes to the 456 M26 sources."""
    b1 = df[df["in_m26"].astype(bool)].copy()

    stack = np.vstack(
        [
            b1["sigma_gw1_ls"].to_numpy(dtype=np.float64),
            b1["sigma_gw2_ls"].to_numpy(dtype=np.float64),
            b1["sigma_w1w2_ls"].to_numpy(dtype=np.float64),
        ]
    )
    all_nan = np.all(np.isnan(stack), axis=0)
    b1["max_sigma_ls"] = np.where(all_nan, np.nan, np.max(np.where(np.isnan(stack), -np.inf, stack), axis=0))

    classes = []
    for _, r in b1.iterrows():
        has_ls = pd.notna(r["ls_id"])
        pm_v = str(r.get("pm_verdict", "NO_PM"))
        wm1 = r["wisemask_w1"]
        wm2 = r["wisemask_w2"]
        typ = str(r.get("type", ""))
        ff1 = r["fracflux_w1"]
        w1ls = r["w1_ls"]
        ex_beg = str(r.get("m26_excess_beginning", ""))
        sg1 = r["sigma_gw1_ls"]
        sg2 = r["sigma_gw2_ls"]
        msig = r["max_sigma_ls"]

        wise_vanishes = (
            (ex_beg in ("WISE/WISE.W1", "WISE/WISE.W2"))
            and (pd.isna(sg1) or sg1 < 2.5)
            and (pd.isna(sg2) or sg2 < 2.5)
        )
        heavy_blend = (typ != "PSF") or pd.isna(w1ls) or (pd.notna(ff1) and ff1 >= 0.50)

        if not has_ls:
            classes.append("OUTSIDE_LS_DR10")
        elif pm_v == "STATIC_CONTAMINANT":
            classes.append("PM_STATIC_CONTAMINANT")
        elif (pd.notna(wm1) and wm1 != 0) or (pd.notna(wm2) and wm2 != 0):
            classes.append("LS_ARTIFACT_OR_MASKED")
        elif wise_vanishes and heavy_blend:
            classes.append("TRACTOR_EXCESS_VANISHES_HEAVY_BLEND")
        elif wise_vanishes:
            classes.append("TRACTOR_EXCESS_VANISHES_SUBTLE")
        elif (typ == "PSF") and (pd.notna(ff1) and ff1 < 0.30) and (pd.notna(msig) and msig >= 3.5):
            classes.append("DEBLENDED_CONFIRMED_CLEAN")
        elif (typ == "PSF") and (pd.notna(ff1) and ff1 >= 0.30) and (pd.notna(msig) and msig >= 3.5):
            classes.append("DEBLENDED_CONFIRMED_CROWDED")
        else:
            classes.append("MODERATE_OR_NIR_ONLY")

    b1["audit_class"] = classes
    return b1


def select_block2_candidates(
    df: pd.DataFrame,
    locus_df: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame, dict[str, int]]:
    """Select tiered IR-excess candidates in the cool-WD and high-RUWE strata beyond M26."""
    ls_gw1_loc = locus_df[locus_df["locus_name"] == "ls_gw1"]
    c_max_gw1 = float(ls_gw1_loc["bp_rp_center"].max()) if not ls_gw1_loc.empty else 1.75

    cool_all = df[df["in_100pc_sample"].astype(bool) & (~df["in_m26"].astype(bool)) & (df["stratum"] == "cool_clean")].copy()
    beyond_locus = cool_all[cool_all["bp_rp"] > c_max_gw1].copy()

    def _assign_tiers(sub: pd.DataFrame) -> tuple[pd.DataFrame, dict[str, int]]:
        """Assign Tier1/Tier2/Tier3 IR-excess labels and record selection cut-flow counts."""
        has_ls = sub["ls_id"].notna()
        is_psf = sub["type"].fillna("") == "PSF"
        clean_w1 = (sub["wisemask_w1"].fillna(-1) == 0) & (sub["fracflux_w1"].fillna(99.0) < 0.35) & (sub["w1_ls_snr"].fillna(0.0) >= 10.0)
        not_static = sub["pm_verdict"] != "STATIC_CONTAMINANT"
        in_rng_1 = sub["in_locus_gw1_ls"].astype(bool)
        base_ok = has_ls & is_psf & clean_w1 & not_static & in_rng_1

        clean_w2 = (
            (sub["w2_ls_snr"].fillna(0.0) >= 5.0)
            & (sub["wisemask_w2"].fillna(-1) == 0)
            & (sub["fracflux_w2"].fillna(99.0) < 0.40)
            & sub["in_locus_gw2_ls"].astype(bool)
            & sub["in_locus_w1w2_ls"].astype(bool)
        )

        s1 = sub["sigma_gw1_ls_upper"].fillna(-99.0)
        s2 = sub["sigma_gw2_ls_upper"].fillna(-99.0)
        s12 = sub["sigma_w1w2_ls_upper"].fillna(-99.0)

        t1 = base_ok & clean_w2 & (s1 >= 4.0) & ((s2 >= 3.5) | (s12 >= 3.0))
        t2 = base_ok & clean_w2 & (~t1) & (s12 >= 4.0) & (s2 >= 4.0)
        t3 = base_ok & (~t1) & (~t2) & ((s1 >= 3.5) | (s2 >= 3.5) | (s12 >= 3.5))

        selected = sub[t1 | t2 | t3].copy()
        tiers = np.where(t1[t1 | t2 | t3], "Tier1_Gold_DualBand", np.where(t2[t1 | t2 | t3], "Tier2_RedTail_W2", "Tier3_Watchlist"))
        selected["candidate_tier"] = tiers
        selected = selected.sort_values(["candidate_tier", "sigma_gw2_ls_upper", "sigma_gw1_ls_upper"], ascending=[True, False, False])

        flow = {
            "total_in_stratum": int(len(sub)),
            "beyond_locus_bp_rp": int((sub["bp_rp"] > c_max_gw1).sum()),
            "inside_ls_dr10": int(has_ls.sum()),
            "ls_psf_clean_w1_not_static_in_locus": int(base_ok.sum()),
            "clean_w2_snr5": int((base_ok & clean_w2).sum()),
            "tier1_gold_dualband": int(t1.sum()),
            "tier2_redtail_w2": int(t2.sum()),
            "tier3_watchlist": int(t3.sum()),
        }
        return selected, flow

    cool_cands, cool_flow = _assign_tiers(cool_all)

    cw_apparent = cool_all["sigma_gw1_cw_upper"].fillna(-99.0) >= 4.0
    fail_vet = (
        (cool_all["pm_verdict"] == "STATIC_CONTAMINANT")
        | (cool_all["type"].fillna("NONE") != "PSF")
        | (cool_all["fracflux_w1"].fillna(99.0) >= 0.35)
        | (cool_all["sigma_gw1_ls_upper"].fillna(-99.0) < 2.5)
    )
    cool_rejected = cool_all[cw_apparent & cool_all["ls_id"].notna() & fail_vet].copy()
    cool_flow["cw_apparent_ge4sig_in_ls"] = int((cw_apparent & cool_all["ls_id"].notna()).sum())
    cool_flow["cw_rejected_by_tractor_or_pm"] = int(len(cool_rejected))

    hruwe_all = df[
        df["in_100pc_sample"].astype(bool) & (~df["in_m26"].astype(bool)) & (df["stratum"] == "high_ruwe_clean_cstar")
    ].copy()
    hruwe_cands, hruwe_flow = _assign_tiers(hruwe_all)
    cool_flow["hruwe_total"] = hruwe_flow["total_in_stratum"]
    cool_flow["hruwe_tier1"] = hruwe_flow["tier1_gold_dualband"]
    cool_flow["hruwe_tier2"] = hruwe_flow["tier2_redtail_w2"]
    cool_flow["hruwe_tier3"] = hruwe_flow["tier3_watchlist"]

    return cool_cands, cool_rejected, beyond_locus, hruwe_cands, cool_flow


def query_optical_neighbors_6arcsec(targets_df: pd.DataFrame) -> pd.DataFrame:
    """Query LS-DR10 Tractor within 6 arcsec around targets, cached permanently by source_id."""
    cols = [
        "source_id",
        "n_opt_neighbors_6arcsec",
        "nearest_neighbor_arcsec",
        "nearest_neighbor_type",
        "max_neighbor_w1_flux",
        "neighbor_w1_to_target_ratio",
    ]
    sub = targets_df[targets_df["ls_id"].notna()][["source_id", "ls_id", "ls_ra", "ls_dec", "flux_w1"]].drop_duplicates(
        subset=["source_id"]
    )
    if sub.empty:
        return pd.DataFrame(columns=cols)

    if NEIGHBOR_CACHE_PATH.exists():
        cache_df = pd.read_csv(NEIGHBOR_CACHE_PATH, dtype={"source_id": str, "nearest_neighbor_type": str})
        cache_df["source_id"] = _to_nullable_int64(cache_df["source_id"]).astype("int64")
        cached_ids = set(cache_df["source_id"].tolist())
    else:
        cache_df = pd.DataFrame(columns=cols)
        cached_ids = set()

    needed = sub[~sub["source_id"].isin(cached_ids)].copy()
    print(f"6-arcsec optical neighbor audit: {len(sub)} targets ({len(sub) - len(needed)} cached, {len(needed)} new)...")

    new_rows = []
    if not needed.empty:
        from astropy.io import fits as _fits

        ls_cat_url = "https://www.legacysurvey.org/viewer/ls-dr10/cat.fits"
        for rec in needed.to_dict("records"):
            sid = int(rec["source_id"])
            tlid = int(rec["ls_id"])
            tra = float(rec["ls_ra"])
            tdec = float(rec["ls_dec"])
            tfw1 = float(rec["flux_w1"]) if pd.notna(rec["flux_w1"]) else np.nan
            half_box = 6.5 / 3600.0
            d_ra = half_box / max(0.1, abs(np.cos(np.radians(tdec))))
            nb_match = pd.DataFrame()
            for attempt in range(1, 5):
                try:
                    r = requests.get(
                        ls_cat_url,
                        params={
                            "ralo": f"{tra - d_ra:.6f}",
                            "rahi": f"{tra + d_ra:.6f}",
                            "declo": f"{max(-90.0, tdec - half_box):.6f}",
                            "dechi": f"{min(90.0, tdec + half_box):.6f}",
                        },
                        timeout=30,
                    )
                    if r.status_code == 204 or len(r.content) < 500:
                        break
                    r.raise_for_status()
                    with _fits.open(io.BytesIO(r.content)) as hdul:
                        if len(hdul) >= 2 and hdul[1].data is not None and len(hdul[1].data) > 0:
                            dat = hdul[1].data
                            if "brick_primary" in (hdul[1].columns.names or []):
                                dat = dat[np.asarray(dat["brick_primary"], dtype=int) == 1]
                            if len(dat) > 0:
                                rel = np.asarray(dat["release"], dtype=np.int64)
                                brk = np.asarray(dat["brickid"], dtype=np.int64)
                                obj = np.asarray(dat["objid"], dtype=np.int64)
                                lids = (rel << 40) | (brk << 20) | obj
                                lra = np.asarray(dat["ra"], dtype=np.float64)
                                ldec = np.asarray(dat["dec"], dtype=np.float64)
                                seps = angular_separation_arcsec(tra, tdec, lra, ldec)
                                mask_nb = (lids != tlid) & (seps <= 6.0)
                                if np.any(mask_nb):
                                    nb_match = pd.DataFrame({
                                        "ls_id": lids[mask_nb],
                                        "sep_arcsec": seps[mask_nb],
                                        "type": [v.decode("utf-8", errors="replace").strip() if isinstance(v, (bytes, bytearray)) else str(v).strip() for v in dat["type"][mask_nb]],
                                        "flux_w1": np.asarray(dat["flux_w1"][mask_nb], dtype=np.float64),
                                    })
                    break
                except Exception:
                    if attempt < 4:
                        time.sleep(1.5 * attempt)

            n_nb = int(len(nb_match))
            if n_nb == 0:
                new_rows.append(
                    {
                        "source_id": sid,
                        "n_opt_neighbors_6arcsec": 0,
                        "nearest_neighbor_arcsec": np.nan,
                        "nearest_neighbor_type": "",
                        "max_neighbor_w1_flux": np.nan,
                        "neighbor_w1_to_target_ratio": 0.0,
                    }
                )
            else:
                nb_match = nb_match.sort_values("sep_arcsec")
                nearest = nb_match.iloc[0]
                max_w1 = float(nb_match["flux_w1"].max()) if nb_match["flux_w1"].notna().any() else np.nan
                ratio = float(max_w1 / tfw1) if (pd.notna(max_w1) and pd.notna(tfw1) and tfw1 > 0.0) else np.nan
                new_rows.append(
                    {
                        "source_id": sid,
                        "n_opt_neighbors_6arcsec": n_nb,
                        "nearest_neighbor_arcsec": float(nearest["sep_arcsec"]),
                        "nearest_neighbor_type": str(nearest["type"]),
                        "max_neighbor_w1_flux": max_w1,
                        "neighbor_w1_to_target_ratio": ratio,
                    }
                )

        new_df = pd.DataFrame(new_rows, columns=cols)
        cache_df = pd.concat([cache_df, new_df], ignore_index=True).drop_duplicates(subset=["source_id"], keep="last")
        cache_df.to_csv(NEIGHBOR_CACHE_PATH, index=False)

    return cache_df[cache_df["source_id"].isin(sub["source_id"])].reset_index(drop=True)


def write_phase1_outputs(
    df: pd.DataFrame,
    locus_df: pd.DataFrame,
    ctrl_df: pd.DataFrame,
    ctrl_failures: list[str],
    b1: pd.DataFrame,
    cool_cands: pd.DataFrame,
    cool_rejected: pd.DataFrame,
    beyond_locus: pd.DataFrame,
    hruwe_cands: pd.DataFrame,
    cool_flow: dict[str, int],
) -> None:
    """Persist processed Phase 1 CSV tables, summary JSON, and Markdown report."""
    PROC_DIR.mkdir(parents=True, exist_ok=True)
    REP_DIR.mkdir(parents=True, exist_ok=True)

    df.to_csv(PROC_DIR / "master_100pc_wds.csv", index=False)
    locus_df.to_csv(PROC_DIR / "empirical_ir_locus.csv", index=False)
    b1.to_csv(PROC_DIR / "block1_murillo2026_audit.csv", index=False)
    cool_cands.to_csv(PROC_DIR / "block2_cool_wd_candidates.csv", index=False)
    cool_rejected.to_csv(PROC_DIR / "block2_cool_wd_rejected_contaminants.csv", index=False)
    beyond_locus.to_csv(PROC_DIR / "block2_ultracool_beyond_locus.csv", index=False)
    hruwe_cands.to_csv(PROC_DIR / "block2_high_ruwe_candidates.csv", index=False)

    stratum_counts = {str(k): int(v) for k, v in df[df["in_100pc_sample"]].groupby("stratum").size().items()}
    b1_counts = {str(k): int(v) for k, v in b1["audit_class"].value_counts().items()}

    ls_gw1 = locus_df[locus_df["locus_name"] == "ls_gw1"].copy()
    max_cool_sigma_mad = (
        float(ls_gw1[ls_gw1["bp_rp_center"] >= 0.85]["sigma_mad"].max())
        if not ls_gw1[ls_gw1["bp_rp_center"] >= 0.85].empty
        else float("nan")
    )

    summary = {
        "total_100pc_wds": int(df["in_100pc_sample"].sum()),
        "stratum_counts": stratum_counts,
        "positive_controls_passed": int(len(POSITIVE_CONTROLS) - len(ctrl_failures)),
        "positive_control_failures": ctrl_failures,
        "ls_gw1_bp_rp_range": [float(ls_gw1["bp_rp_center"].min()), float(ls_gw1["bp_rp_center"].max())],
        "ls_gw1_max_sigma_mad_cool": max_cool_sigma_mad,
        "block1_total": int(len(b1)),
        "block1_audit_counts": b1_counts,
        "block2_cool_flow": cool_flow,
    }
    (REP_DIR / "color2_phase1_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    lines = [
        "# Color #2 — Phase 1 Report: 100 pc White Dwarf Infrared Excess Census & Deblending Audit",
        "",
        "## 1. Gaia DR3 100 pc White Dwarf Census Breakdown",
        f"- Total base 100 pc Gaia DR3 white dwarfs (`plx >= 10`, `plx - 3*err >= 10`, `SNR_plx/BP/RP >= 10`): **{summary['total_100pc_wds']}**",
    ]
    for k, v in stratum_counts.items():
        lines.append(f"  - `{k}`: **{v}**")

    lines.extend(["", "## 2. Positive Control Gate (5/5 Known Dusty WDs)"])
    if ctrl_failures:
        lines.append(f"- **WARNING — FAILURES:** {ctrl_failures}")
    else:
        lines.append(
            "- **PASS (5/5)**: All five known dusty white dwarfs cleanly recovered in LS-DR10 Tractor "
            "(`PSF`, `wisemask_w1==0`, `fracflux_w1<0.20`, and all 4 high-PM controls `COMOVING` with 15 mas/yr CatWISE floor)."
        )

    lines.append("")
    lines.append("| Control | Gaia DR3 source_id | BP-RP | W1 (LS Vega) | W2 (LS Vega) | fracflux_W1 | pm_verdict | sigma_GW1_LS | sigma_GW2_LS |")
    lines.append("|---|---|---:|---:|---:|---:|---|---:|---:|")
    for _, r in ctrl_df.iterrows():
        lines.append(
            f"| {r['control_name']} | {int(r['source_id'])} | {r['bp_rp']:.3f} | "
            f"{r['w1_ls']:.2f} | {r['w2_ls']:.2f} | {r['fracflux_w1']:.3f} | "
            f"{r['pm_verdict']} | {r['sigma_gw1_ls']:.2f} | {r['sigma_gw2_ls']:.2f} |"
        )

    lines.extend(
        [
            "",
            "## 3. Empirical Cooling Locus (`ls_gw1`, calibration `fracflux_w1 < 0.20`)",
            f"- Covered range: `BP-RP` in **[{summary['ls_gw1_bp_rp_range'][0]:.2f}, {summary['ls_gw1_bp_rp_range'][1]:.2f}]**",
            f"- Cool-WD max `sigma_mad` (`BP-RP >= 0.85`): **{max_cool_sigma_mad:.4f} mag**",
            "",
            "| BP-RP | N | Median G-W1 | sigma_MAD | sigma_intrinsic | upper_sigma |",
            "|---:|---:|---:|---:|---:|---:|",
        ]
    )
    for _, r in ls_gw1.iterrows():
        lines.append(
            f"| {r['bp_rp_center']:.2f} | {int(r['n'])} | {r['median']:.3f} | "
            f"{r['sigma_mad']:.3f} | {r['sigma_intrinsic']:.3f} | {r['upper_sigma']:.3f} |"
        )

    lines.extend(["", "## 4. Block 1 Audit — Murillo-Ojeda et al. (2026, 456 sources)"])
    for k, v in b1_counts.items():
        lines.append(f"- `{k}`: **{v}**")

    suspect_b1 = b1[
        b1["audit_class"].isin(
            [
                "PM_STATIC_CONTAMINANT",
                "TRACTOR_EXCESS_VANISHES_HEAVY_BLEND",
                "TRACTOR_EXCESS_VANISHES_SUBTLE",
                "LS_ARTIFACT_OR_MASKED",
            ]
        )
    ].sort_values(["audit_class", "fracflux_w1"], ascending=[True, False])
    lines.extend(
        [
            "",
            "### Sample of Flagged / Refuted Block 1 Sources (first 30)",
            "| Gaia DR3 source_id | m26_type | m26_beg | audit_class | type | fracflux_W1 | sigma_GW1_CW | sigma_GW1_LS | pm_verdict | nb_6arcsec |",
            "|---|---|---|---|:---:|---:|---:|---:|---|---:|",
        ]
    )
    for _, r in suspect_b1.head(30).iterrows():
        nb = int(r["n_opt_neighbors_6arcsec"]) if pd.notna(r.get("n_opt_neighbors_6arcsec")) else -1
        s_cw = f"{r['sigma_gw1_cw']:.2f}" if pd.notna(r.get("sigma_gw1_cw")) else "—"
        s_ls = f"{r['sigma_gw1_ls']:.2f}" if pd.notna(r.get("sigma_gw1_ls")) else "—"
        lines.append(
            f"| {int(r['source_id'])} | {r.get('m26_excess_type','')} | {r.get('m26_excess_beginning','')} | "
            f"`{r['audit_class']}` | {r.get('type','')} | {r['fracflux_w1']:.3f} | "
            f"{s_cw} | {s_ls} | {r['pm_verdict']} | {nb} |"
        )

    lines.extend(["", "## 5. Block 2A — Cool Clean 100 pc WDs (`BP-RP >= 0.86`, outside Murillo-Ojeda+26)"])
    for k, v in cool_flow.items():
        lines.append(f"- `{k}`: **{v}**")

    lines.extend(
        [
            "",
            f"### Cool WD Tier 1, 2 & 3 Candidates ({len(cool_cands)} targets; showing top 40)",
            "| Gaia DR3 source_id | Tier | G | BP-RP | d(pc) | W1_LS | W2_LS | sigma_GW1_up | sigma_GW2_up | sigma_W1W2_up | fracflux_W1 | pm_verdict | nb_6arcsec |",
            "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|",
        ]
    )
    for _, r in cool_cands.head(40).iterrows():
        nb = int(r["n_opt_neighbors_6arcsec"]) if pd.notna(r.get("n_opt_neighbors_6arcsec")) else -1
        lines.append(
            f"| {int(r['source_id'])} | {r['candidate_tier']} | {r['phot_g_mean_mag']:.2f} | {r['bp_rp']:.3f} | "
            f"{r['dist_pc']:.1f} | {r['w1_ls']:.2f} | {r['w2_ls']:.2f} | "
            f"{r['sigma_gw1_ls_upper']:.2f} | {r['sigma_gw2_ls_upper']:.2f} | {r['sigma_w1w2_ls_upper']:.2f} | "
            f"{r['fracflux_w1']:.3f} | {r['pm_verdict']} | {nb} |"
        )

    b2b_t12 = hruwe_cands[hruwe_cands["candidate_tier"].isin(["Tier1_Gold_DualBand", "Tier2_RedTail_W2"])]
    lines.extend(["", f"## 6. Block 2B — High-RUWE Clean-C* 100 pc WDs Tier 1 & 2 ({len(b2b_t12)} targets)"])

    (REP_DIR / "color2_phase1_report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Saved Phase 1 outputs & report -> {REP_DIR / 'color2_phase1_report.md'}")


def main() -> None:
    """Run Color #2 Phase 1 calibration, positive-control validation, audits, and reports."""
    parser = argparse.ArgumentParser(description="Calibrate empirical IR loci, check controls, audit Block 1, select Block 2.")
    _ = parser.parse_args()

    print("[1/6] Loading and merging master 100 pc catalog...")
    df = load_and_merge_master()
    print(f"  Master rows: {len(df)} (100pc={int(df['in_100pc_sample'].sum())}, M26={int(df['in_m26'].sum())})")

    print("[2/6] Fitting empirical WD photospheric cooling loci...")
    df, locus_df = fit_and_apply_loci(df)
    ls_gw1 = locus_df[locus_df["locus_name"] == "ls_gw1"]
    print(f"  ls_gw1 bins: {len(ls_gw1)} covering BP-RP [{ls_gw1['bp_rp_center'].min():.2f}, {ls_gw1['bp_rp_center'].max():.2f}]")

    print("[3/6] Verifying 5/5 positive controls...")
    ctrl_df, ctrl_failures = check_positive_controls(df)
    print(ctrl_df[["control_name", "source_id", "bp_rp", "w1_ls", "w2_ls", "fracflux_w1", "pm_verdict", "sigma_gw1_ls", "sigma_gw2_ls"]].to_string(index=False))
    if ctrl_failures:
        print("POSITIVE CONTROL FAILURE:", ctrl_failures)
        raise SystemExit(2)

    print("[4/6] Auditing Block 1 (Murillo-Ojeda+26, 456 sources)...")
    b1 = classify_block1_murillo2026(df)
    print(b1["audit_class"].value_counts().to_string())

    print("[5/6] Selecting Block 2A (cool WDs) and Block 2B (high-RUWE WDs)...")
    cool_cands, cool_rejected, beyond_locus, hruwe_cands, cool_flow = select_block2_candidates(df, locus_df)
    print("  Block 2 cool flow:", cool_flow)

    print("[6/6] Running LS-DR10 6-arcsec optical neighbor audit across controls, Block 1 LS-DR10, and Block 2...")
    b1_ls = b1[b1["ls_id"].notna()]
    b2b_t12 = hruwe_cands[hruwe_cands["candidate_tier"].isin(["Tier1_Gold_DualBand", "Tier2_RedTail_W2"])]
    nb_input = pd.concat([ctrl_df, b1_ls, cool_cands, b2b_t12], ignore_index=True)
    nb_summary = query_optical_neighbors_6arcsec(nb_input)

    if not nb_summary.empty:
        ctrl_df = ctrl_df.merge(nb_summary, on="source_id", how="left")
        b1 = b1.merge(nb_summary, on="source_id", how="left")
        cool_cands = cool_cands.merge(nb_summary, on="source_id", how="left")
        hruwe_cands = hruwe_cands.merge(nb_summary, on="source_id", how="left")

    write_phase1_outputs(
        df=df,
        locus_df=locus_df,
        ctrl_df=ctrl_df,
        ctrl_failures=ctrl_failures,
        b1=b1,
        cool_cands=cool_cands,
        cool_rejected=cool_rejected,
        beyond_locus=beyond_locus,
        hruwe_cands=hruwe_cands,
        cool_flow=cool_flow,
    )


if __name__ == "__main__":
    main()
