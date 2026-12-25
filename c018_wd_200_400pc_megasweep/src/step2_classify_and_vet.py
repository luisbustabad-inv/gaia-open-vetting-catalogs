"""Phase 2 (Color #18): Classify ~58k 200-400 pc WDs, compute GW times & BJD_TDB ephemerides.

Outputs:
- ``data/processed/c018_full_58k_wd400_master.csv`` (full census; gitignored, packed in Zenodo ZIP)
- ``data/processed/c018_clean_discoveries_master.csv`` (clean Bucket 1+2+3 discoveries)
- ``data/processed/c018_all_triggered_alerts_vetted.csv`` (Bucket 1-4 triggered stars incl. FPs)
- ``reports/c018_phase2_summary.json`` (strict RFC-8259)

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

from wd400_mega_math import (
    BUCKET_FP_ALIAS_HALO_OR_ARTIFACT,
    BUCKET_LONGP_EXOPLANET_OR_DIPPER,
    BUCKET_PULSATOR_ROTATOR_OR_CV,
    BUCKET_QUIET_OR_LOW_ZTF,
    BUCKET_SUBDAY_ECLIPSER_OR_LISA,
    GAIA_DR3_EPOCH_MJD,
    SAFE_NA_VALUES,
    angular_sep_arcsec,
    audit_dip5_dither_consistency,
    classify_wd400_candidate,
    classify_wd_instability_strip,
    compute_gw_merger_myr,
    propagate_ra_dec,
    sanitize_json,
)

C18_ROOT = Path(__file__).resolve().parents[1]
PROC_DIR = C18_ROOT / "data" / "processed"
ZTF_DIR = C18_ROOT / "data" / "raw" / "ztf"
REP_DIR = C18_ROOT / "reports"

METRICS_CSV = PROC_DIR / "c018_phase1_full_metrics.csv"
FULL_MASTER_CSV = PROC_DIR / "c018_full_58k_wd400_master.csv"
CLEAN_CSV = PROC_DIR / "c018_clean_discoveries_master.csv"
TRIG_CSV = PROC_DIR / "c018_all_triggered_alerts_vetted.csv"
SUMMARY_JSON = REP_DIR / "c018_phase2_summary.json"

PALOMAR_LOC = EarthLocation.of_site("Palomar")


def _to_f(val: Any) -> float:
    """Safely convert scalar to finite float or NaN."""
    if val is None:
        return float("nan")
    try:
        x = float(val)
    except (TypeError, ValueError):
        return float("nan")
    return x if math.isfinite(x) else float("nan")


def _clean_s(val: Any) -> str:
    """Safely convert scalar to string without 'nan' literal."""
    if val is None or (isinstance(val, float) and not math.isfinite(val)):
        return ""
    s = str(val).strip()
    return "" if s.lower() == "nan" else s


def _mjd_to_bjd_tdb(mjd_utc: float, ra_deg: float, dec_deg: float) -> float:
    """Convert Palomar mid-exposure MJD (UTC) to exact BJD_TDB."""
    if not (math.isfinite(mjd_utc) and math.isfinite(ra_deg) and math.isfinite(dec_deg)):
        return float("nan")
    try:
        tm = Time(float(mjd_utc), format="mjd", scale="utc", location=PALOMAR_LOC)
        sc = SkyCoord(ra=float(ra_deg) * u.deg, dec=float(dec_deg) * u.deg, frame="icrs")
        return float((tm.tdb + tm.light_travel_time(sc, kind="barycentric")).jd)
    except Exception:
        return float("nan")


def _load_aligned_ztf_for_dither(row: dict[str, Any], max_sep_arcsec: float = 2.0) -> tuple[np.ndarray, np.ndarray, np.ndarray] | None:
    """Load and align one cached ZTF DR curve identically to ``analyze_wd400_curve``."""
    p = ZTF_DIR / f"{row['source_id']}.csv"
    if not p.exists() or p.stat().st_size < 60:
        return None
    df_z = pd.read_csv(p, dtype={"oid": str})
    if df_z.empty or not {"mjd", "mag", "magerr", "filtercode"}.issubset(df_z.columns):
        return None
    if "catflags" in df_z.columns:
        df_z = df_z[pd.to_numeric(df_z["catflags"], errors="coerce") == 0].copy()
    df_z["filtercode"] = df_z["filtercode"].astype(str).str.strip()
    df_z = df_z[df_z["filtercode"].isin(["zg", "zr"])].copy()
    for col in ("mjd", "mag", "magerr"):
        df_z[col] = pd.to_numeric(df_z[col], errors="coerce")
    df_z = df_z[
        np.isfinite(df_z["mjd"]) & np.isfinite(df_z["mag"]) & np.isfinite(df_z["magerr"])
        & (df_z["mag"] < 99.0) & (df_z["magerr"] > 0.0)
    ].copy()
    if df_z.empty:
        return None
    ra_g = _to_f(row.get("ra"))
    dec_g = _to_f(row.get("dec"))
    if {"ra", "dec"}.issubset(df_z.columns) and math.isfinite(ra_g) and math.isfinite(dec_g):
        pmra = _to_f(row.get("pmra"))
        pmdec = _to_f(row.get("pmdec"))
        if not math.isfinite(pmra):
            pmra = 0.0
        if not math.isfinite(pmdec):
            pmdec = 0.0
        rp = pd.to_numeric(df_z["ra"], errors="coerce").to_numpy(dtype=np.float64)
        dp = pd.to_numeric(df_z["dec"], errors="coerce").to_numpy(dtype=np.float64)
        rexp, dexp = propagate_ra_dec(ra_g, dec_g, pmra, pmdec, GAIA_DR3_EPOCH_MJD, df_z["mjd"].to_numpy(dtype=np.float64))
        ok_pos = np.isfinite(rp) & np.isfinite(dp)
        sep = np.where(ok_pos, angular_sep_arcsec(rp, dp, rexp, dexp), 999.0)
        df_z = df_z[sep <= float(max_sep_arcsec)].copy()
        if df_z.empty:
            return None
    df_z["oid_key"] = df_z["oid"].astype(str).str.strip() if "oid" in df_z.columns else "0"
    df_z = df_z[df_z.groupby(["filtercode", "oid_key"])["mag"].transform("size") >= 5].copy()
    if df_z.empty:
        return None
    df_z["y_rel"] = df_z["mag"] - df_z.groupby(["filtercode", "oid_key"])["mag"].transform("median")
    return (
        df_z["mjd"].to_numpy(dtype=np.float64),
        df_z["y_rel"].to_numpy(dtype=np.float64),
        df_z["magerr"].to_numpy(dtype=np.float64),
    )


def main() -> None:
    """Classify all ~58k 200-400 pc WDs blindly and compute GW/ephemeris tables."""
    PROC_DIR.mkdir(parents=True, exist_ok=True)
    REP_DIR.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(
        METRICS_CSV,
        dtype={
            "source_id": str, "wdj_name": str, "sdss_spclass": str, "halo_class": str,
            "vsx_name": str, "vsx_type": str, "vsx_period_d": str, "vsx_sep_arcsec": str,
            "vsx_provenance": str,
        },
        keep_default_na=False, na_values=SAFE_NA_VALUES,
    )

    mg_abs_l, dist_l, strip_l, m1_l, tgw_l = [], [], [], [], []
    fb_l, bc_l, rsn_l, best_p_l, t0_bjd_l = [], [], [], [], []
    c4_l, c30_l = [], []

    for r in df.to_dict(orient="records"):
        plx = _to_f(r.get("parallax"))
        if not math.isfinite(plx):
            plx = _to_f(r.get("plx_gf21"))
        gmag = _to_f(r.get("phot_g_mean_mag"))
        if not math.isfinite(gmag):
            gmag = _to_f(r.get("gmag_gf21"))
        dist_pc = 1000.0 / plx if (math.isfinite(plx) and plx > 0.1) else float("nan")
        mg_abs = gmag + 5.0 * math.log10(plx / 100.0) if (math.isfinite(plx) and plx > 0.1 and math.isfinite(gmag)) else float("nan")
        strip = classify_wd_instability_strip(
            r.get("teff_h"), r.get("teff_he"), r.get("logg_h"), mg_abs, r.get("sdss_spclass", "")
        )
        m1 = _to_f(r.get("mass_h"))
        if not math.isfinite(m1):
            m1 = _to_f(r.get("mass_he"))
        m1_eff = min(max(m1, 0.20), 1.38) if math.isfinite(m1) else 0.60

        n_d5_ng = int(_to_f(r.get("n_dip5_nights"))) if math.isfinite(_to_f(r.get("n_dip5_nights"))) else 0
        c4_v, c30_v = 0, 0
        if n_d5_ng >= 4:
            loaded = _load_aligned_ztf_for_dither(r)
            if loaded is not None:
                c4_v, c30_v = audit_dip5_dither_consistency(loaded[0], loaded[1], loaded[2])

        fb, bc, rsn = classify_wd400_candidate({
            **r,
            "instability_strip": strip,
            "dip5_contra_4m": c4_v,
            "dip5_confirm_30m": c30_v,
        })

        best_p = float("nan")
        t0_mjd = float("nan")
        tgw = float("nan")
        if bc in ("BLIND_STRONG_SUBDAY_ECLIPSER", "BLIND_CAND_SUBDAY_ECLIPSER", "BLIND_ECLIPSING_CV_OR_WD_BINARY"):
            best_p = _to_f(r.get("sub_bls_period_d"))
            t0_mjd = _to_f(r.get("sub_bls_t0_mjd"))
            tgw = compute_gw_merger_myr(best_p, m1_eff, 0.50)
        elif bc == "BLIND_ULTRACOMPACT_ELLIPSOIDAL_DOUBLE_WD":
            best_p = _to_f(r.get("orb_period_d"))
            t0_mjd = _to_f(r.get("harm_t0_min_mjd"))
            tgw = compute_gw_merger_myr(best_p, m1_eff, 0.50)
        elif bc in ("BLIND_GOLD_LONGP_EXOPLANET_OR_ECLIPSER", "BLIND_SILVER_LONGP_TRANSIT_OR_DIPPER"):
            best_p = _to_f(r.get("long_bls_period_d"))
            t0_mjd = _to_f(r.get("long_bls_t0_mjd"))
        elif bc in ("BLIND_ZZ_CETI_OR_STRIP_PULSATOR", "BLIND_ULTRARAPID_OFFSTRIP_ROTATOR_OR_AMCVN"):
            best_p = _to_f(r.get("puls_period_d"))
        elif bc in ("BLIND_SUBDAY_ROTATOR_OR_REFLECTION", "BLIND_LONGP_MAGNETIC_ROTATOR_OR_REFLECTION"):
            best_p = _to_f(r.get("orb_period_d"))
            t0_mjd = _to_f(r.get("harm_t0_min_mjd"))

        bjd_v = _mjd_to_bjd_tdb(t0_mjd, _to_f(r.get("ra")), _to_f(r.get("dec"))) if math.isfinite(t0_mjd) else float("nan")

        dist_l.append(dist_pc)
        mg_abs_l.append(mg_abs)
        strip_l.append(strip)
        m1_l.append(m1_eff)
        tgw_l.append(tgw)
        fb_l.append(fb)
        bc_l.append(bc)
        rsn_l.append(rsn)
        best_p_l.append(best_p)
        t0_bjd_l.append(bjd_v)
        c4_l.append(c4_v)
        c30_l.append(c30_v)

    extra = pd.DataFrame({
        "dist_pc": dist_l,
        "mg_abs": mg_abs_l,
        "instability_strip": strip_l,
        "m1_est_msun": m1_l,
        "t_gw_merger_myr": tgw_l,
        "dip5_contra_4m": c4_l,
        "dip5_confirm_30m": c30_l,
        "final_bucket": fb_l,
        "blind_class": bc_l,
        "decision_reason": rsn_l,
        "best_period_d": best_p_l,
        "t0_bjd_tdb": t0_bjd_l,
    })
    overlap = [c for c in extra.columns if c in df.columns]
    base_df = df.drop(columns=overlap).reset_index(drop=True) if overlap else df.reset_index(drop=True)
    df = pd.concat([base_df, extra], axis=1)
    assert df.columns.is_unique, "Duplicate columns in c018_full_58k_wd400_master.csv!"
    df.to_csv(FULL_MASTER_CSV, index=False)

    clean_buckets = (BUCKET_SUBDAY_ECLIPSER_OR_LISA, BUCKET_LONGP_EXOPLANET_OR_DIPPER, BUCKET_PULSATOR_ROTATOR_OR_CV)
    clean_df = df[df["final_bucket"].isin(clean_buckets)].copy()
    clean_df.to_csv(CLEAN_CSV, index=False)
    trig_df = df[df["final_bucket"] != BUCKET_QUIET_OR_LOW_ZTF].copy()
    trig_df.to_csv(TRIG_CSV, index=False)

    bucket_order = [
        BUCKET_SUBDAY_ECLIPSER_OR_LISA,
        BUCKET_LONGP_EXOPLANET_OR_DIPPER,
        BUCKET_PULSATOR_ROTATOR_OR_CV,
        BUCKET_FP_ALIAS_HALO_OR_ARTIFACT,
        BUCKET_QUIET_OR_LOW_ZTF,
    ]
    bc_counts = {b: int((df["final_bucket"] == b).sum()) for b in bucket_order}

    indep_clean = df[
        (df["vsx_provenance"] == "VSX_INDEPENDENT")
        & (df["halo_class"] == "CLEAN")
        & (df["instability_strip"] != "LUMINOUS_NON_WD")
        & (pd.to_numeric(df["n_ztf_tot"], errors="coerce") >= 40)
    ].copy()
    vtu = indep_clean["vsx_type"].astype(str).str.upper()
    v_ecl = indep_clean[vtu.str.contains(r"\b(?:EA|EB|EW|E)\b", regex=True, na=False)]
    v_cv = indep_clean[vtu.str.contains(r"\b(?:UG|UGSU|UGSS|UGZ|CV|NL|AM|DQ|DN|IP|NA|NB|NR)\b", regex=True, na=False)]

    def _ser(r: dict[str, Any]) -> dict[str, Any]:
        def _rn(k: str, nd: int = 4) -> float | None:
            v = _to_f(r.get(k))
            return round(v, nd) if math.isfinite(v) else None
        return {
            "source_id": str(r["source_id"]),
            "wdj_name": _clean_s(r.get("wdj_name")),
            "final_bucket": _clean_s(r.get("final_bucket")),
            "blind_class": _clean_s(r.get("blind_class")),
            "instability_strip": _clean_s(r.get("instability_strip")),
            "phot_g_mean_mag": _rn("phot_g_mean_mag", 2),
            "dist_pc": _rn("dist_pc", 1),
            "best_period_d": _rn("best_period_d", 6),
            "sub_bls_depth_mag": _rn("sub_bls_depth_mag", 3),
            "sub_bls_snr_lono": _rn("sub_bls_snr_lono", 1),
            "long_bls_depth_mag": _rn("long_bls_depth_mag", 3),
            "long_bls_snr_lono": _rn("long_bls_snr_lono", 1),
            "t_gw_merger_myr": _rn("t_gw_merger_myr", 1),
            "puls_period_s": _rn("puls_period_s", 2),
            "puls_lono_log10_fap": _rn("puls_lono_log10_fap", 1),
            "orb_amp_mag": _rn("orb_amp_mag", 3),
            "orb_lono_log10_fap": _rn("orb_lono_log10_fap", 1),
            "n_dip5_nights": int(_to_f(r.get("n_dip5_nights"))) if math.isfinite(_to_f(r.get("n_dip5_nights"))) else 0,
            "max_dip_mag_3rd": _rn("max_dip_mag_3rd", 2),
            "dip5_confirm_30m": int(_to_f(r.get("dip5_confirm_30m"))) if math.isfinite(_to_f(r.get("dip5_confirm_30m"))) else 0,
            "t0_bjd_tdb": _rn("t0_bjd_tdb", 5),
            "vsx_provenance": _clean_s(r.get("vsx_provenance")),
            "vsx_name": _clean_s(r.get("vsx_name")),
            "vsx_type": _clean_s(r.get("vsx_type")),
        }

    b1 = clean_df[clean_df["final_bucket"] == BUCKET_SUBDAY_ECLIPSER_OR_LISA].copy()
    b1["_p"] = pd.to_numeric(b1["best_period_d"], errors="coerce").fillna(999.0)
    b2 = clean_df[clean_df["blind_class"].isin(["BLIND_GOLD_LONGP_EXOPLANET_OR_ECLIPSER", "BLIND_SILVER_LONGP_TRANSIT_OR_DIPPER"])].copy()
    b2["_l"] = pd.to_numeric(b2["long_bls_snr_lono"], errors="coerce").fillna(0.0)
    b3 = clean_df[clean_df["blind_class"].isin(["BLIND_ZZ_CETI_OR_STRIP_PULSATOR", "BLIND_ULTRARAPID_OFFSTRIP_ROTATOR_OR_AMCVN"])].copy()
    b3["_f"] = pd.to_numeric(b3["puls_lono_log10_fap"], errors="coerce").fillna(0.0)

    n_unlisted_clean = int((clean_df["vsx_provenance"].astype(str) != "VSX_INDEPENDENT").sum())
    n_lisa_hubble = int((pd.to_numeric(b1["t_gw_merger_myr"], errors="coerce") < 13800.0).sum())

    summary = {
        "n_total": int(len(df)),
        "final_bucket_counts": bc_counts,
        "blind_class_counts": df["blind_class"].value_counts().to_dict(),
        "vsx_provenance_counts": df["vsx_provenance"].value_counts().to_dict(),
        "n_clean_discoveries": int(len(clean_df)),
        "n_clean_absent_indep_vsx": n_unlisted_clean,
        "n_lisa_hubble_mergers": n_lisa_hubble,
        "n_flat_core_vetoed": int((df["blind_class"] == "BLIND_FP_FLAT_CORE").sum()),
        "n_lunar_or_diurnal_aliases_killed": int((df["blind_class"] == "BLIND_FP_LUNAR_OR_DIURNAL_ALIAS").sum()),
        "n_outofband_beats_killed": int((df["blind_class"] == "BLIND_FP_OUTOFBAND_BEAT").sum()),
        "n_subday_subharmonics_killed": int((df["blind_class"] == "BLIND_FP_SUBDAY_SUBHARMONIC").sum()),
        "n_halo_blends_killed": int((df["blind_class"] == "BLIND_FP_HALO_OR_BLEND").sum()),
        "n_non_wd_contaminants_killed": int((df["blind_class"] == "BLIND_FP_NON_WD_CONTAMINANT").sum()),
        "n_inverted_or_dither_killed": int((df["blind_class"] == "BLIND_FP_INVERTED_BOX_OR_DITHER_DROPOUT").sum()),
        "n_dbv_cand_no_spec_puls": int(((df["blind_class"] == "BLIND_ZZ_CETI_OR_STRIP_PULSATOR") & (df["instability_strip"] == "DBV_CAND_NO_SPEC")).sum()),
        "blind_benchmark": {
            "indep_vsx_ecl_n": int(len(v_ecl)),
            "indep_vsx_ecl_recovered_clean": int(v_ecl["final_bucket"].isin(clean_buckets).sum()) if len(v_ecl) else 0,
            "indep_vsx_cv_n": int(len(v_cv)),
            "indep_vsx_cv_recovered_clean": int(v_cv["final_bucket"].isin(clean_buckets).sum()) if len(v_cv) else 0,
        },
        "top_subday_compact_wds": [_ser(r) for r in b1.sort_values("_p").head(25).to_dict(orient="records")],
        "top_longp_exoplanet_cands": [_ser(r) for r in b2.sort_values("_l", ascending=False).head(25).to_dict(orient="records")],
        "debris_dippers": [_ser(r) for r in clean_df[clean_df["blind_class"] == "BLIND_APERIODIC_DEBRIS_DIPPER_CAND"].sort_values("n_dip5_nights", ascending=False).to_dict(orient="records")],
        "top_ultrashort_pulsators": [_ser(r) for r in b3.sort_values("_f").head(20).to_dict(orient="records")],
    }
    SUMMARY_JSON.write_text(json.dumps(sanitize_json(summary), indent=2, allow_nan=False) + "\n", encoding="utf-8")

    print("\n=== COLOR #18 FINAL 5-BUCKET COUNTS ===", flush=True)
    for b, c in bc_counts.items():
        print(f"  {b:<45s}: {c:6d} ({100.0 * c / len(df):5.2f}%)", flush=True)
    print(f"\nClean discoveries: {len(clean_df)} ({n_unlisted_clean} absent from indep. VSX) | LISA <13.8 Gyr: {n_lisa_hubble}", flush=True)
    print(f"Blind benchmark: {summary['blind_benchmark']}", flush=True)


if __name__ == "__main__":
    main()
