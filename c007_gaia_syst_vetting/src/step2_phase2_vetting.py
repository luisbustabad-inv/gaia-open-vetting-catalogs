"""Step 2 (Color #7): ZTF DR and 10.5-year NEOWISE-R time-domain vetting for all 302
ZTF-visible (dec > -28 deg) Gaia DR3 ML symbiotic star (``SYST``) candidates.

How to adapt this script:
- Raw ZTF curves are cached via the official SNAD ZTF DR mirror under ``data/raw/ztf/{source_id}.csv``.
- Raw NEOWISE-R single-exposure curves are cached via IRSA Gator under ``data/raw/neowise/{source_id}.csv``.
- Re-run without ``--force`` after adjusting thresholds in ``syst_vetting_math.py`` to reclassify locally.
- Bright symbiotic outbursts are NEVER clipped.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import io
import json
from pathlib import Path
import sys
import time
from typing import Any

from astropy.io import ascii as astro_ascii
import numpy as np
import pandas as pd
import requests

C7_DIR = Path(__file__).resolve().parents[1]
REPO_ROOT = C7_DIR.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from c007_gaia_syst_vetting.src.syst_vetting_math import (
    FINAL_CANDIDATE_SYST,
    FINAL_CONFIRMED_OR_STRONG_SYST,
    FINAL_FP_FLAT_OR_INSUFF,
    FINAL_LPV_MIRA_CONTAMINANT,
    FINAL_NON_SYST_SHORT_OR_HOT,
    GAIA_DR3_EPOCH_MJD,
    MERC_2026_SPEC,
    analyze_syst_ztf_lightcurve,
    angular_separation_arcsec,
    bin_and_analyze_neowise,
    classify_syst_candidate,
    classify_uv_coverage_status,
    classify_variability_trigger_mode,
    propagate_ra_dec,
)

RAW_DIR = C7_DIR / "data" / "raw"
ZTF_DIR = RAW_DIR / "ztf"
NEO_DIR = RAW_DIR / "neowise"
PROC_DIR = C7_DIR / "data" / "processed"
REP_DIR = C7_DIR / "reports"

ZTF_SNAD_URL = "https://db.ztf.snad.space/api/v3/data/latest/circle/full/json"
IRSA_GATOR_URL = "https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query"
EMPTY_ZTF_HEADER = "oid,mjd,mag,magerr,catflags,filtercode,ra,dec\n"
EMPTY_NEO_HEADER = "ra,dec,mjd,w1mpro,w1sigmpro,w2mpro,w2sigmpro,qual_frame,qi_fact,saa_sep,moon_masked,cc_flags\n"
MJD_MID_NEOWISE = 58650.0  # ~2019.5 mid-point of NEOWISE-R (2014-2024)


def _download_one_ztf(row: dict[str, Any]) -> tuple[int, str]:
    """Download and cache one unclipped clean (catflags==0) ZTF DR curve from the SNAD mirror."""
    sid = int(row["source_id"])
    out_p = ZTF_DIR / f"{sid}.csv"
    if out_p.exists():
        return sid, "cached"

    ra_g, dec_g = float(row["ra"]), float(row["dec"])
    pmra = float(row["pmra"]) if pd.notna(row.get("pmra")) else 0.0
    pmdec = float(row["pmdec"]) if pd.notna(row.get("pmdec")) else 0.0
    pm_tot = float(np.hypot(pmra, pmdec))
    ra_z, dec_z = propagate_ra_dec(ra_g, dec_g, pmra, pmdec, GAIA_DR3_EPOCH_MJD, 59215.0)
    rad_arcsec = 3.5 if pm_tot > 150.0 else 2.5
    params = {"ra": f"{float(ra_z):.6f}", "dec": f"{float(dec_z):.6f}", "radius_arcsec": f"{rad_arcsec:.1f}"}

    last_err: Exception | None = None
    for attempt in range(1, 5):
        try:
            r = requests.get(ZTF_SNAD_URL, params=params, timeout=45)
            r.raise_for_status()
            js = r.json()
            rows_csv: list[str] = []
            for oid, obj in js.items():
                meta = obj.get("meta", {})
                filt = str(meta.get("filter", "")).strip()
                coord = meta.get("coord", {})
                o_ra = coord.get("ra", float(ra_z))
                o_dec = coord.get("dec", float(dec_z))
                for pt in obj.get("lc", []):
                    rows_csv.append(f"{oid},{pt['mjd']},{pt['mag']},{pt['magerr']},0,{filt},{o_ra},{o_dec}")
            tmp = out_p.with_suffix(".tmp")
            payload = EMPTY_ZTF_HEADER + ("\n".join(rows_csv) + "\n" if rows_csv else "")
            tmp.write_text(payload, encoding="utf-8")
            tmp.replace(out_p)
            return sid, "ok"
        except Exception as exc:
            last_err = exc
            if attempt < 4:
                time.sleep(2.0 * attempt)
    return sid, f"err:{type(last_err).__name__}"


def _download_one_neowise(row: dict[str, Any]) -> tuple[int, str]:
    """Download and cache 10.5-year NEOWISE-R single-exposure photometry via IRSA Gator."""
    sid = int(row["source_id"])
    out_p = NEO_DIR / f"{sid}.csv"
    if out_p.exists():
        return sid, "cached"

    ra_g, dec_g = float(row["ra"]), float(row["dec"])
    pmra = float(row["pmra"]) if pd.notna(row.get("pmra")) else 0.0
    pmdec = float(row["pmdec"]) if pd.notna(row.get("pmdec")) else 0.0
    ra_m, dec_m = propagate_ra_dec(ra_g, dec_g, pmra, pmdec, GAIA_DR3_EPOCH_MJD, MJD_MID_NEOWISE)
    params = {
        "catalog": "neowiser_p1bs_psd",
        "spatial": "cone",
        "objstr": f"{float(ra_m):.6f} {float(dec_m):.6f}",
        "radius": "6",
        "radunits": "arcsec",
        "outfmt": "1",
        "selcols": "ra,dec,mjd,w1mpro,w1sigmpro,w2mpro,w2sigmpro,qual_frame,qi_fact,saa_sep,moon_masked,cc_flags",
    }

    last_err: Exception | None = None
    for attempt in range(1, 5):
        try:
            r = requests.get(IRSA_GATOR_URL, params=params, timeout=45)
            r.raise_for_status()
            txt = r.text
            if "ERROR" in txt[:400] and "\\datatype" not in txt[:400]:
                raise RuntimeError(f"Gator error: {txt[:200]}")
            data_lines = [line for line in txt.splitlines() if line.strip() and not line.startswith(("\\", "|"))]
            tmp = out_p.with_suffix(".tmp")
            if not data_lines:
                tmp.write_text(EMPTY_NEO_HEADER, encoding="utf-8")
            else:
                tbl = astro_ascii.read(txt, format="ipac").to_pandas()
                tbl.to_csv(tmp, index=False)
            tmp.replace(out_p)
            return sid, "ok"
        except Exception as exc:
            last_err = exc
            if attempt < 4:
                time.sleep(2.0 * attempt)
    return sid, f"err:{type(last_err).__name__}"


def _analyze_one_target(row: dict[str, Any]) -> dict[str, Any]:
    """Load cached ZTF & NEOWISE-R curves for one target, run math analyzers, and assign final bucket."""
    sid = int(row["source_id"])
    ra_g, dec_g = float(row["ra"]), float(row["dec"])
    pmra = float(row["pmra"]) if pd.notna(row.get("pmra")) else 0.0
    pmdec = float(row["pmdec"]) if pd.notna(row.get("pmdec")) else 0.0
    g_mag = float(row["phot_g_mean_mag"]) if pd.notna(row.get("phot_g_mean_mag")) else np.nan
    bp_rp = float(row["bp_rp"]) if pd.notna(row.get("bp_rp")) else np.nan

    # Load and spatially filter ZTF curve to <= 2.0 arcsec around PM-propagated Gaia position.
    z_path = ZTF_DIR / f"{sid}.csv"
    zdf = None
    if z_path.exists():
        txt = z_path.read_text(encoding="utf-8", errors="replace").strip()
        if txt and "mjd" in txt.splitlines()[0].lower():
            cand = pd.read_csv(io.StringIO(txt))
            if not cand.empty and "ra" in cand.columns and "dec" in cand.columns:
                zmjd = pd.to_numeric(cand["mjd"], errors="coerce").to_numpy(dtype=np.float64)
                zra = pd.to_numeric(cand["ra"], errors="coerce").to_numpy(dtype=np.float64)
                zdec = pd.to_numeric(cand["dec"], errors="coerce").to_numpy(dtype=np.float64)
                ra_e, dec_e = propagate_ra_dec(ra_g, dec_g, pmra, pmdec, GAIA_DR3_EPOCH_MJD, zmjd)
                cand = cand[angular_separation_arcsec(ra_e, dec_e, zra, zdec) <= 2.0].copy()
            zdf = cand

    ztf_res = analyze_syst_ztf_lightcurve(zdf, g_mag)

    # Load NEOWISE-R exposures and analyze semi-annual IR visits.
    n_path = NEO_DIR / f"{sid}.csv"
    ndf = None
    if n_path.exists():
        try:
            cand_n = pd.read_csv(n_path, dtype={"moon_masked": str, "cc_flags": str})
            if not cand_n.empty:
                ndf = cand_n
        except Exception:
            ndf = None
    neo_res = bin_and_analyze_neowise(ndf, ra_g, dec_g, pmra, pmdec)

    bucket, sub_label, reason = classify_syst_candidate(
        in_akras_confirmed=bool(row.get("akras_is_confirmed", False)),
        in_belczynski=bool(row.get("in_belczynski00", False)),
        vsx_group=str(row.get("vsx_group", "NOT_IN_VSX")),
        ir_sed_class=str(row.get("ir_sed_class", "INSUFFICIENT_IR")),
        has_uv_excess=bool(row.get("has_uv_excess", False)),
        ztf_var_class=str(ztf_res["ztf_var_class"]),
        neo_is_mira_periodic=bool(neo_res["neo_is_mira_periodic"]),
        neo_is_variable=bool(neo_res["neo_is_variable"]),
        n_gaia_nb_2p5=int(row.get("n_gaia_nb_2p5", 0)),
        bp_rp=bp_rp,
    )
    blind_bucket, blind_sub, _ = classify_syst_candidate(
        in_akras_confirmed=False,
        in_belczynski=False,
        vsx_group="NOT_IN_VSX",
        ir_sed_class=str(row.get("ir_sed_class", "INSUFFICIENT_IR")),
        has_uv_excess=bool(row.get("has_uv_excess", False)),
        ztf_var_class=str(ztf_res["ztf_var_class"]),
        neo_is_mira_periodic=bool(neo_res["neo_is_mira_periodic"]),
        neo_is_variable=bool(neo_res["neo_is_variable"]),
        n_gaia_nb_2p5=int(row.get("n_gaia_nb_2p5", 0)),
        bp_rp=bp_rp,
    )
    trig_mode = classify_variability_trigger_mode(
        has_uv_excess=bool(row.get("has_uv_excess", False)),
        ztf_var_class=str(ztf_res["ztf_var_class"]),
        neo_is_variable=bool(neo_res["neo_is_variable"]),
        neo_is_mira_periodic=bool(neo_res["neo_is_mira_periodic"]),
    )
    in_galex = bool(row.get("in_galex", False))
    in_ais_fp = bool(row.get("in_galex_footprint_0p5deg", False))
    uv_status = classify_uv_coverage_status(in_galex, in_ais_fp)
    merc_info = MERC_2026_SPEC.get(str(sid), ("", ""))

    return {
        "source_id": sid,
        **ztf_res,
        **neo_res,
        "final_bucket": bucket,
        "sub_label": sub_label,
        "final_reason": reason,
        "blind_no_prior_bucket": blind_bucket,
        "blind_no_prior_sub_label": blind_sub,
        "variability_trigger_mode": trig_mode,
        "uv_coverage_status": uv_status,
        "merc2026_spec_status": merc_info[0],
        "merc2026_name": merc_info[1],
    }


def main() -> None:
    """Download ZTF DR and NEOWISE-R curves, classify all 302 targets, and save outputs."""
    parser = argparse.ArgumentParser(description="Color #7 Phase 2: ZTF DR + NEOWISE-R vetting of 302 SYST stars.")
    parser.add_argument("--force", action="store_true", help="Delete and re-download cached ZTF/NEOWISE curves.")
    args = parser.parse_args()

    ZTF_DIR.mkdir(parents=True, exist_ok=True)
    NEO_DIR.mkdir(parents=True, exist_ok=True)
    REP_DIR.mkdir(parents=True, exist_ok=True)

    df_p1 = pd.read_csv(PROC_DIR / "color7_syst_phase1.csv", dtype={"source_id": "Int64"})
    fp_csv = RAW_DIR / "galex_footprint_302.csv"
    if fp_csv.exists():
        df_fp = pd.read_csv(fp_csv, dtype={"source_id": "Int64"})
        df_p1 = df_p1.merge(df_fp[["source_id", "in_galex_footprint_0p5deg"]], on="source_id", how="left")
        df_p1["in_galex_footprint_0p5deg"] = df_p1["in_galex_footprint_0p5deg"].fillna(False).astype(bool)
    else:
        df_p1["in_galex_footprint_0p5deg"] = False
    p1_summary = json.loads((PROC_DIR / "phase1_summary.json").read_text(encoding="utf-8"))
    if args.force:
        for p in list(ZTF_DIR.glob("*.csv")) + list(NEO_DIR.glob("*.csv")):
            p.unlink()

    records = df_p1.to_dict("records")

    print(f"[1/3] Downloading/caching SNAD ZTF DR curves for {len(records)} targets...")
    t0 = time.time()
    ztf_err = 0
    with ThreadPoolExecutor(max_workers=4) as pool:
        futs = [pool.submit(_download_one_ztf, r) for r in records]
        for i, fut in enumerate(as_completed(futs), 1):
            _, st = fut.result()
            if st.startswith("err"):
                ztf_err += 1
            if i % 60 == 0 or i == len(records):
                print(f"  ZTF download progress: {i}/{len(records)} (errs={ztf_err}, {time.time() - t0:.1f}s)")

    print(f"[2/3] Downloading/caching IRSA NEOWISE-R curves for {len(records)} targets...")
    t1 = time.time()
    neo_err = 0
    with ThreadPoolExecutor(max_workers=4) as pool:
        futs = [pool.submit(_download_one_neowise, r) for r in records]
        for i, fut in enumerate(as_completed(futs), 1):
            _, st = fut.result()
            if st.startswith("err"):
                neo_err += 1
            if i % 60 == 0 or i == len(records):
                print(f"  NEOWISE download progress: {i}/{len(records)} (errs={neo_err}, {time.time() - t1:.1f}s)")

    print(f"[3/3] Analyzing ZTF DR + NEOWISE-R curves locally for {len(records)} targets...")
    t2 = time.time()
    results = [_analyze_one_target(r) for r in records]
    print(f"  Local time-domain analysis complete in {time.time() - t2:.1f}s.")

    res_df = pd.DataFrame(results)
    res_df["source_id"] = res_df["source_id"].astype("Int64")
    master = df_p1.merge(res_df, on="source_id", how="left")
    assert len(master) == 302, f"Expected 302 rows, got {len(master)}"
    assert master["source_id"].duplicated().sum() == 0, "Duplicate source_id!"
    assert master["final_bucket"].isna().sum() == 0, "Missing final_bucket!"

    out_csv = PROC_DIR / "color7_syst_master.csv"
    master.to_csv(out_csv, index=False)

    # Compute exact summary & ground-truth validation statistics.
    n_tot = len(master)
    fc = {k: int(v) for k, v in master["final_bucket"].value_counts().items()}
    for b in (
        FINAL_CONFIRMED_OR_STRONG_SYST,
        FINAL_CANDIDATE_SYST,
        FINAL_LPV_MIRA_CONTAMINANT,
        FINAL_NON_SYST_SHORT_OR_HOT,
        FINAL_FP_FLAT_OR_INSUFF,
    ):
        fc.setdefault(b, 0)
    fp = {k: round(100.0 * v / n_tot, 2) for k, v in fc.items()}

    known_syst = master[master["akras_is_confirmed"].astype(bool) | master["in_belczynski00"].astype(bool) | (master["vsx_group"] == "VSX_KNOWN_SYST")]
    known_lpv = master[(master["vsx_group"] == "VSX_KNOWN_LPV_MIRA") & (~master["akras_is_confirmed"].astype(bool)) & (~master["in_belczynski00"].astype(bool))]
    unvetted = master[(~master["akras_is_confirmed"].astype(bool)) & (~master["in_belczynski00"].astype(bool)) & master["vsx_group"].isin(["VSX_GAIA_AUTO", "NOT_IN_VSX", "VSX_OTHER"])]
    unvetted_strong = unvetted[unvetted["final_bucket"] == FINAL_CONFIRMED_OR_STRONG_SYST]
    unvetted_lpv_rej = unvetted[unvetted["final_bucket"] == FINAL_LPV_MIRA_CONTAMINANT]

    summary = {
        "n_total": int(n_tot),
        "phase1_summary": p1_summary,
        "ztf_download_errors": int(ztf_err),
        "neo_download_errors": int(neo_err),
        "ztf_ep_ge_30": int((master["ztf_n_total"] >= 30).sum()),
        "neo_visits_ge_8": int((master["neo_n_visits"] >= 8).sum()),
        "neo_mira_periodic_n": int(master["neo_is_mira_periodic"].sum()),
        "ztf_var_class_counts": {str(k): int(v) for k, v in master["ztf_var_class"].value_counts().items()},
        "final_bucket_counts": fc,
        "final_bucket_pcts": fp,
        "sub_label_counts": {f"{r['final_bucket']}::{r['sub_label']}": int(v) for r, v in master.groupby(["final_bucket", "sub_label"]).size().reset_index(name="c").apply(lambda x: ({"final_bucket": x["final_bucket"], "sub_label": x["sub_label"]}, x["c"]), axis=1)},
        "ground_truth_validation": {
            "known_syst_total": int(len(known_syst)),
            "known_syst_in_confirmed": int((known_syst["final_bucket"] == FINAL_CONFIRMED_OR_STRONG_SYST).sum()),
            "known_syst_blind_no_prior_counts": {str(k): int(v) for k, v in known_syst["blind_no_prior_bucket"].value_counts().items()},
            "known_syst_blind_strong_n": int((known_syst["blind_no_prior_bucket"] == FINAL_CONFIRMED_OR_STRONG_SYST).sum()),
            "known_syst_blind_strong_or_cand_n": int(known_syst["blind_no_prior_bucket"].isin([FINAL_CONFIRMED_OR_STRONG_SYST, FINAL_CANDIDATE_SYST]).sum()),
            "known_lpv_total": int(len(known_lpv)),
            "known_lpv_flagged_as_mira": int((known_lpv["final_bucket"] == FINAL_LPV_MIRA_CONTAMINANT).sum()),
            "known_lpv_mira_detection_pct": round(100.0 * (known_lpv["final_bucket"] == FINAL_LPV_MIRA_CONTAMINANT).sum() / max(1, len(known_lpv)), 1),
            "known_lpv_bucket_counts": {str(k): int(v) for k, v in known_lpv["final_bucket"].value_counts().items()},
            "known_lpv_ztf_or_neo_mira": int(((known_lpv["ztf_var_class"] == "MIRA_OR_SR_PULSATOR") | known_lpv["neo_is_mira_periodic"].astype(bool)).sum()),
        },
        "merc_2026_spec_matches": {
            "n_matched": int((master["merc2026_spec_status"] != "").sum()),
            "status_counts": {str(k): int(v) for k, v in master.loc[master["merc2026_spec_status"] != "", "merc2026_spec_status"].value_counts().items()},
        },
        "uv_coverage_status_counts": {str(k): int(v) for k, v in master["uv_coverage_status"].value_counts().items()},
        "unvetted_stats": {
            "unvetted_total": int(len(unvetted)),
            "unvetted_strong_new_syst": int(len(unvetted_strong)),
            "unvetted_reclassified_as_lpv_mira": int(len(unvetted_lpv_rej)),
            "unvetted_bucket_counts": {str(k): int(v) for k, v in unvetted["final_bucket"].value_counts().items()},
        },
    }
    (REP_DIR / "color7_phase2_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print("\n=== Phase 2 Summary ===")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
