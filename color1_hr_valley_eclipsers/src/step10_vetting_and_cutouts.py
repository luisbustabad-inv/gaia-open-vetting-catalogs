"""Step 10 (Phase 3): Final anti-artifact vetting for the 6 confirmed deep-valley eclipsers:
1. Gaia DR3 neighbor search within 10 arcsec.
2. ZTF frame quality (limitmag, chi, sharp, airmass) in-eclipse vs baseline + distinct cycles.
3. Exact barycentric BJD_TDB ephemerides via Astropy Palomar light-travel time.
4. Real 30"x30" optical cutouts (Legacy Survey DR10 / DR9 / DSS2 Red fallback) + 2x3 mosaic.
"""

from __future__ import annotations

import argparse
import io
import json
import sys
import time
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import requests
from astropy import units as u
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time
from astroquery.gaia import Gaia
from matplotlib.patches import Circle
from PIL import Image

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ztf_analysis as za

PROJECT_ROOT = Path(__file__).resolve().parents[1]
RAW_ZTF_DIR = PROJECT_ROOT / "data" / "raw" / "ztf_lc"
CUTOUT_DIR = PROJECT_ROOT / "data" / "raw" / "cutouts"
PROC_DIR = PROJECT_ROOT / "data" / "processed"
FIG_DIR = PROJECT_ROOT / "figures"

NEIGHBORS_CACHE = PROJECT_ROOT / "data" / "raw" / "gaia_neighbors_6.json"
AUDIT_JSON = PROC_DIR / "audit_part_a.json"
XMATCH_CSV = PROC_DIR / "valley_gold_crossmatched.csv"
REFINED_CSV = PROC_DIR / "phase2_refined_eclipsers.csv"
VETTED_CSV = PROC_DIR / "phase3_vetted_eclipsers.csv"
MOSAIC_PNG = FIG_DIR / "03_eclipsers_optical_vetting.png"

LITERATURE_XREF: dict[int, dict[str, object]] = {
    2370288276231298432: {
        "vanroestel26_name": "ZTFJ0041-1639",
        "vanroestel26_period_d": 0.1912186166,
        "vanroestel26_tags": "eclipsing",
        "vanroestel26_doi": "10.5281/zenodo.15007293",
        "other_literature_ref": "",
    },
    3575967986576126976: {
        "vanroestel26_name": "ZTFJ1222-1338",
        "vanroestel26_period_d": 0.0751349415,
        "vanroestel26_tags": "eclipsing,ellipsoidal",
        "vanroestel26_doi": "10.5281/zenodo.15007293",
        "other_literature_ref": "",
    },
    3752663151587305728: {
        "vanroestel26_name": "ZTFJ1014-1515",
        "vanroestel26_period_d": 0.2410267416,
        "vanroestel26_tags": "eclipsing",
        "vanroestel26_doi": "10.5281/zenodo.15007293",
        "other_literature_ref": "",
    },
    2564954125578601472: {
        "vanroestel26_name": "ZTFJ0133+0538",
        "vanroestel26_period_d": 0.3643245370,
        "vanroestel26_tags": "eclipsing",
        "vanroestel26_doi": "10.5281/zenodo.15007293",
        "other_literature_ref": "K2 EPIC 220448185 background EB (Livingston/Crossfield et al.)",
    },
    1128036811987813888: {
        "vanroestel26_name": "ZTFJ1020+7716",
        "vanroestel26_period_d": 1.3820521985,
        "vanroestel26_tags": "eclipsing",
        "vanroestel26_doi": "10.5281/zenodo.15007293",
        "other_literature_ref": "SIMBAD EB* (2MASS J10202102+7716569; PCEB)",
    },
    6765026180753366400: {
        "vanroestel26_name": "ZTFJ1936-2755",
        "vanroestel26_period_d": 0.0838641766,
        "vanroestel26_tags": "eclipsing,reflection,ellipsoidal",
        "vanroestel26_doi": "10.5281/zenodo.15007293",
        "other_literature_ref": "SIMBAD EB* (PCEB)",
    },
}


def query_gaia_neighbors(sid: int, ra16: float, dec16: float, radius_arcsec: float = 10.0) -> dict[str, object]:
    """Query Gaia DR3 neighbors within radius_arcsec around J2016.0 coordinates."""
    adql = f"""
    SELECT source_id, ra, dec, phot_g_mean_mag,
           DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra16:.8f}, {dec16:.8f})) * 3600.0 AS sep_arcsec
    FROM gaiadr3.gaia_source
    WHERE 1 = CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra16:.8f}, {dec16:.8f}, {radius_arcsec/3600.0:.8f}))
      AND source_id != {int(sid)}
    ORDER BY sep_arcsec ASC
    """
    Gaia.ROW_LIMIT = -1
    last_err: Exception | None = None
    for attempt in range(1, 5):
        try:
            job = Gaia.launch_job_async(adql, dump_to_file=False)
            if str(job.get_phase()) != "COMPLETED":
                raise RuntimeError(f"Phase {job.get_phase()}")
            df_n = job.get_results().to_pandas()
            n10 = int(len(df_n))
            n4 = int((df_n["sep_arcsec"] <= 4.0).sum()) if n10 > 0 else 0
            if n10 > 0:
                nearest = df_n.iloc[0]
                return {
                    "n_neighbors_10arcsec": n10,
                    "n_neighbors_4arcsec": n4,
                    "nearest_neighbor_id": int(nearest["source_id"]),
                    "nearest_neighbor_sep_arcsec": float(nearest["sep_arcsec"]),
                    "nearest_neighbor_g_mag": float(nearest["phot_g_mean_mag"]),
                }
            return {
                "n_neighbors_10arcsec": 0,
                "n_neighbors_4arcsec": 0,
                "nearest_neighbor_id": np.nan,
                "nearest_neighbor_sep_arcsec": np.nan,
                "nearest_neighbor_g_mag": np.nan,
            }
        except Exception as exc:
            last_err = exc
            if attempt < 4:
                time.sleep(4 * (2 ** (attempt - 1)))
    raise RuntimeError(f"Gaia neighbor query failed for {sid}: {last_err}") from last_err


def fetch_optical_cutout(sid: int, ra2000: float, dec2000: float, force: bool = False) -> tuple[Path, str]:
    """Download a ~31.4\" x 31.4\" optical cutout (Legacy Survey DR10 -> DR9 -> SkyView DSS2 Red)."""
    CUTOUT_DIR.mkdir(parents=True, exist_ok=True)
    out_jpg = CUTOUT_DIR / f"{sid}.jpg"
    meta_txt = CUTOUT_DIR / f"{sid}_source.txt"
    if out_jpg.exists() and meta_txt.exists() and not force:
        return out_jpg, meta_txt.read_text(encoding="utf-8").strip()

    candidates = [
        ("LS-DR10", f"https://www.legacysurvey.org/viewer/cutout.jpg?ra={ra2000:.6f}&dec={dec2000:.6f}&size=120&layer=ls-dr10&pixscale=0.262"),
        ("LS-DR9", f"https://www.legacysurvey.org/viewer/cutout.jpg?ra={ra2000:.6f}&dec={dec2000:.6f}&size=120&layer=ls-dr9&pixscale=0.262"),
        ("DSS2-Red", f"https://skyview.gsfc.nasa.gov/current/cgi/runquery.pl?Position={ra2000:.6f},{dec2000:.6f}&Survey=DSS2+Red&Pixels=120&Size=0.008733&Return=JPEG"),
    ]
    for label, url in candidates:
        try:
            r = requests.get(url, timeout=25)
            if r.status_code != 200 or "image" not in r.headers.get("Content-Type", "").lower():
                continue
            img = Image.open(io.BytesIO(r.content)).convert("RGB")
            arr = np.asarray(img, dtype=np.float64)
            # Legacy Survey returns a uniform black/gray image when outside footprint
            if arr.shape[0] < 60 or float(np.std(arr)) < 4.0:
                continue
            img.save(out_jpg, format="JPEG", quality=95)
            meta_txt.write_text(label, encoding="utf-8")
            return out_jpg, label
        except Exception:
            continue

    raise RuntimeError(f"Could not download non-empty optical cutout for {sid}")


def vet_ztf_and_bjd(row: pd.Series, audit_entry: dict | None = None) -> dict[str, object]:
    """Audit ZTF frame quality in/out of eclipse, count distinct cycles, and compute mid-exposure BJD_TDB stats."""
    sid = int(row["source_id"])
    df_raw = pd.read_csv(RAW_ZTF_DIR / f"{sid}.csv")
    cleaned = za.clean_and_align_ztf(df_raw)
    comb = cleaned["combined"].copy()

    p_bjd = float(row["period_bjd_tdb"])
    t0_bjd = float(row["t0_bjd_tdb"])
    core_half = float(row["core_half_phase"])
    thr = float(row["eclipse_threshold_mag"]) if "eclipse_threshold_mag" in row and pd.notna(row["eclipse_threshold_mag"]) else 0.40
    ra2000 = float(row["ra_j2000"])
    dec2000 = float(row["dec_j2000"])

    # Compute exact mid-exposure BJD_TDB timestamps at Palomar Observatory
    exptime = (
        pd.to_numeric(comb["exptime"], errors="coerce").fillna(30.0).to_numpy(dtype=np.float64)
        if "exptime" in comb.columns
        else np.full(len(comb), 30.0, dtype=np.float64)
    )
    bjd_tdb = za.ztf_mjd_to_bjd_tdb_mid(comb["mjd"].to_numpy(dtype=np.float64), exptime, ra2000, dec2000)
    comb["bjd_tdb"] = bjd_tdb

    y_rel = comb["y_rel"].to_numpy(dtype=np.float64)
    dphi = ((bjd_tdb - t0_bjd) / p_bjd + 0.5) % 1.0 - 0.5

    in_ecl = (np.abs(dphi) <= core_half) & (y_rel > thr)
    in_base = np.abs(y_rel) < 0.15

    # Distinct orbital cycles observed in eclipse
    cycles_ecl = np.round((bjd_tdb[in_ecl] - t0_bjd) / p_bjd).astype(int)
    n_distinct_cycles = int(len(set(cycles_ecl.tolist())))
    span_yr = float((np.max(bjd_tdb[in_ecl]) - np.min(bjd_tdb[in_ecl])) / 365.25) if np.any(in_ecl) else 0.0
    arc_width = max(2.0 * (core_half - 1e-6), 0.0)

    # Frame quality diagnostics in vs out of eclipse
    qual = {}
    for col in ["limitmag", "chi", "sharp", "airmass"]:
        if col in comb.columns:
            v_ecl = pd.to_numeric(comb.loc[in_ecl, col], errors="coerce").dropna()
            v_base = pd.to_numeric(comb.loc[in_base, col], errors="coerce").dropna()
            qual[f"{col}_ecl_med"] = float(v_ecl.median()) if len(v_ecl) else np.nan
            qual[f"{col}_base_med"] = float(v_base.median()) if len(v_base) else np.nan
        else:
            qual[f"{col}_ecl_med"] = np.nan
            qual[f"{col}_base_med"] = np.nan

    # Observed zg and zr magnitudes (baseline median vs in-eclipse median & 90th pct) using consistent BJD_TDB mask
    band_stats = {}
    fc_arr = comb["filtercode"].astype(str).to_numpy()
    for b_name in ("zg", "zr"):
        sub = comb[fc_arr == b_name]
        if sub.empty:
            band_stats[f"{b_name}_base_med"] = np.nan
            band_stats[f"{b_name}_ecl_med"] = np.nan
            band_stats[f"{b_name}_ecl_p90"] = np.nan
            band_stats[f"{b_name}_n_ecl"] = 0
        else:
            tb = sub["bjd_tdb"].to_numpy(dtype=np.float64)
            mb = sub["mag"].to_numpy(dtype=np.float64)
            yb = sub["y_rel"].to_numpy(dtype=np.float64)
            med_b = float(np.median(mb))
            dph_b = ((tb - t0_bjd) / p_bjd + 0.5) % 1.0 - 0.5
            ecl_b = (np.abs(dph_b) <= core_half) & (yb > 0.30)
            band_stats[f"{b_name}_base_med"] = med_b
            band_stats[f"{b_name}_n_ecl"] = int(ecl_b.sum())
            band_stats[f"{b_name}_ecl_med"] = float(np.median(mb[ecl_b])) if np.any(ecl_b) else np.nan
            band_stats[f"{b_name}_ecl_p90"] = float(np.percentile(mb[ecl_b], 90.0)) if np.any(ecl_b) else np.nan

    n_base_tot = int(in_base.sum())
    veto_prob = float((1.0 - arc_width) ** n_base_tot) if arc_width < 1.0 else np.nan
    mc_fap = float(audit_entry["mc_fap"]) if audit_entry and "mc_fap" in audit_entry else np.nan
    if audit_entry and audit_entry.get("mc_fap_is_upper_limit"):
        mc_note = f"R-only MC FAP < {mc_fap:.4f} (0/{audit_entry['mc_n_trials']}); 0-base veto P={veto_prob:.1e}"
    elif np.isfinite(mc_fap):
        mc_note = f"R-only MC FAP = {mc_fap:.4f}; 0/{n_base_tot} base veto P={veto_prob:.1e}"
    else:
        mc_note = f"0/{n_base_tot} base veto P={veto_prob:.1e}"

    return {
        "n_eclipse_epochs_vetted": int(in_ecl.sum()),
        "n_distinct_eclipse_cycles": n_distinct_cycles,
        "eclipse_time_span_yr": span_yr,
        "duration_pct_of_period": float(100.0 * arc_width),
        "mc_fap_r_only": mc_fap,
        "baseline_veto_prob": veto_prob,
        "mc_fap_note": mc_note,
        **qual,
        **band_stats,
    }


def main() -> None:
    """Run final optical neighbor/cutout vetting and build the BJD_TDB eclipser table."""
    parser = argparse.ArgumentParser(description="Final anti-artifact vetting and BJD_TDB summary for 6 eclipsers.")
    parser.add_argument("--force", action="store_true", help="Re-query Gaia DR3 neighbors and cutouts even if cached.")
    args = parser.parse_args()

    df_ref = pd.read_csv(REFINED_CSV)
    df_all = pd.read_csv(XMATCH_CSV)
    all_map = {int(r["source_id"]): r for _, r in df_all.iterrows()}

    audit_map: dict[str, dict] = {}
    if AUDIT_JSON.exists():
        audit_map = json.loads(AUDIT_JSON.read_text(encoding="utf-8"))

    nbr_cache: dict[str, dict] = {}
    if NEIGHBORS_CACHE.exists() and not args.force:
        nbr_cache = json.loads(NEIGHBORS_CACHE.read_text(encoding="utf-8"))

    cands = df_ref[~df_ref["is_control"]].copy().reset_index(drop=True)
    order_map = {
        2370288276231298432: 1,
        3575967986576126976: 2,
        3752663151587305728: 3,
        2564954125578601472: 4,
        1128036811987813888: 5,
        6765026180753366400: 6,
    }
    cands["ord"] = cands["source_id"].map(order_map)
    cands = cands.sort_values("ord").drop(columns=["ord"]).reset_index(drop=True)

    vetted_rows = []
    cutout_info = []
    cache_updated = False

    for _, r in cands.iterrows():
        sid = int(r["source_id"])
        g_row = all_map[sid]
        ra16, dec16 = float(g_row["ra"]), float(g_row["dec"])
        ra2000, dec2000 = float(r["ra_j2000"]), float(r["dec_j2000"])

        print(f"Vetting {sid}...")
        if str(sid) in nbr_cache and not args.force:
            nbr = dict(nbr_cache[str(sid)])
        else:
            nbr = query_gaia_neighbors(sid, ra16, dec16, radius_arcsec=10.0)
            nbr_cache[str(sid)] = dict(nbr)
            cache_updated = True

        if nbr["nearest_neighbor_g_mag"] is not None and np.isfinite(nbr["nearest_neighbor_g_mag"]):
            nbr["nearest_neighbor_delta_g"] = float(nbr["nearest_neighbor_g_mag"]) - float(r["phot_g_mean_mag"])
        else:
            nbr["nearest_neighbor_delta_g"] = np.nan

        ztf_v = vet_ztf_and_bjd(r, audit_entry=audit_map.get(str(sid)))
        cut_path, survey_used = fetch_optical_cutout(sid, ra2000, dec2000, force=args.force)

        merged = r.to_dict()
        merged.update(nbr)
        merged.update(ztf_v)
        merged.update(LITERATURE_XREF.get(sid, {}))
        merged["cutout_survey"] = survey_used
        merged["cutout_file"] = cut_path.name

        # Strict isolation check: no bright neighbor (delta_G < 2.5 mag) within 4 arcsec
        bright_close = (
            nbr["nearest_neighbor_sep_arcsec"] is not None
            and np.isfinite(nbr["nearest_neighbor_sep_arcsec"])
            and nbr["nearest_neighbor_sep_arcsec"] <= 4.0
            and nbr["nearest_neighbor_delta_g"] < 2.5
        )
        merged["isolated_clean"] = (not bright_close) and (ztf_v["n_distinct_eclipse_cycles"] >= 5)
        vetted_rows.append(merged)
        cutout_info.append((merged, cut_path))

        print(
            f"  Neighbors<=10\": {nbr['n_neighbors_10arcsec']} (<=4\": {nbr['n_neighbors_4arcsec']}), "
            f"nearest={nbr['nearest_neighbor_sep_arcsec']}\" (dG={nbr['nearest_neighbor_delta_g']:.2f}) | "
            f"Cycles={ztf_v['n_distinct_eclipse_cycles']} over {ztf_v['eclipse_time_span_yr']:.2f} yr | "
            f"Epochs={ztf_v['n_eclipse_epochs_vetted']} | BaseInCore={int(r['n_baseline_in_core'])} | "
            f"Cutout={survey_used}"
        )

    if cache_updated or not NEIGHBORS_CACHE.exists():
        NEIGHBORS_CACHE.parent.mkdir(parents=True, exist_ok=True)
        clean_cache = {
            k: {ck: (None if isinstance(cv, float) and np.isnan(cv) else cv) for ck, cv in v.items()}
            for k, v in nbr_cache.items()
        }
        NEIGHBORS_CACHE.write_text(json.dumps(clean_cache, indent=2), encoding="utf-8")

    df_vet = pd.DataFrame(vetted_rows)
    for int_col in ["nearest_neighbor_id", "n_neighbors_10arcsec", "n_neighbors_4arcsec"]:
        if int_col in df_vet.columns:
            df_vet[int_col] = pd.array(df_vet[int_col], dtype="Int64")
    df_vet.to_csv(VETTED_CSV, index=False)
    print(f"\nSaved vetted eclipsers table to {VETTED_CSV}")

    # Plot 2x3 optical vetting mosaic
    fig, axes = plt.subplots(2, 3, figsize=(14.5, 9.6))
    half_box = 15.72  # 120 * 0.262 / 2 arcsec
    for ax, (m, c_path) in zip(axes.flat, cutout_info):
        img = Image.open(c_path)
        ax.imshow(img, extent=[-half_box, half_box, -half_box, half_box], origin="upper")
        # Open crosshairs leaving center clear
        ax.plot([-7.5, -2.6], [0, 0], color="#fde047", lw=1.2)
        ax.plot([2.6, 7.5], [0, 0], color="#fde047", lw=1.2)
        ax.plot([0, 0], [-7.5, -2.6], color="#fde047", lw=1.2)
        ax.plot([0, 0], [2.6, 7.5], color="#fde047", lw=1.2)

        ax.add_patch(Circle((0, 0), 2.0, fill=False, edgecolor="#22c55e", lw=1.5, ls="-", label='2" ZTF aperture'))
        ax.add_patch(Circle((0, 0), 10.0, fill=False, edgecolor="#93c5fd", lw=1.0, ls="--", label='10" Gaia search'))

        sid = int(m["source_id"])
        nbr_txt = (
            f"nearest: {m['nearest_neighbor_sep_arcsec']:.1f}\" (dG={m['nearest_neighbor_delta_g']:+.1f})"
            if m["nearest_neighbor_sep_arcsec"] is not None and np.isfinite(m["nearest_neighbor_sep_arcsec"])
            else "no Gaia neighbor <=10\""
        )
        ax.set_title(
            f"Gaia DR3 {sid} [{m['cutout_survey']}]\n"
            f"P={m['period_bjd_tdb']:.6f} d | {m['n_distinct_eclipse_cycles']} cycles | {nbr_txt}",
            fontsize=9.2,
        )
        ax.set_xlabel(r"$\Delta$RA (arcsec, E left)")
        ax.set_ylabel(r"$\Delta$Dec (arcsec, N up)")

    axes.flat[0].legend(loc="upper right", fontsize=8, framealpha=0.85)
    fig.suptitle(
        "Optical Field Vetting (31\" x 31\" Cutouts) — 6 Confirmed Deep-Valley Eclipsing Binaries",
        fontsize=13,
        fontweight="bold",
    )
    plt.tight_layout(rect=[0, 0, 1, 0.96])
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    plt.savefig(MOSAIC_PNG, dpi=180)
    plt.close(fig)
    print(f"Saved optical vetting mosaic to {MOSAIC_PNG}")


if __name__ == "__main__":
    main()
