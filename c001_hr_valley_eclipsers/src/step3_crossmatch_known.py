"""Step 3: Propagate Gold Valley coordinates to J2000.0, compute tangential velocities,
query Gaia vari_classifier_result, and crossmatch against AAVSO VSX, Gentile Fusillo (2021),
Culpan et al. (2022), Ritter & Kolb, and SIMBAD (when reachable).
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy import units as u
from astropy.coordinates import SkyCoord
from astroquery.vizier import Vizier

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gaia_math as gm
from step2_query_valley import query_by_source_ids

PROJECT_ROOT = Path(__file__).resolve().parents[1]
RAW_DIR = PROJECT_ROOT / "data" / "raw"
PROC_DIR = PROJECT_ROOT / "data" / "processed"

GOLD_CSV = PROC_DIR / "valley_gold.csv"
VARI_CLASS_CSV = RAW_DIR / "gaia_valley_vari_classifier.csv"
XMATCH_OUT_CSV = PROC_DIR / "valley_gold_crossmatched.csv"
SUMMARY_JSON = PROC_DIR / "crossmatch_summary.json"

VIZIER_SERVER = "vizier.idia.ac.za"
GENERIC_SIMBAD_OTYPES = {"*", "PM*", "HighPM*"}


def vizier_batch_crossmatch(
    df_targets: pd.DataFrame,
    ra_col: str,
    dec_col: str,
    catalog: str,
    radius_arcsec: float,
    cache_csv: Path,
    force: bool = False,
    chunk_size: int = 40,
) -> pd.DataFrame:
    """Query VizieR in coordinate batches and attach target source_id via 1-based _q index."""
    if cache_csv.exists() and not force:
        return pd.read_csv(cache_csv)

    v = Vizier(columns=["**", "_r"], row_limit=-1, vizier_server=VIZIER_SERVER)
    frames = []

    for start in range(0, len(df_targets), chunk_size):
        sub = df_targets.iloc[start : start + chunk_size].reset_index(drop=True)
        coords = SkyCoord(
            ra=sub[ra_col].to_numpy(dtype=np.float64) * u.deg,
            dec=sub[dec_col].to_numpy(dtype=np.float64) * u.deg,
            frame="icrs",
        )
        last_err: Exception | None = None
        res = None
        for attempt in range(1, 5):
            try:
                res = v.query_region(coords, radius=radius_arcsec * u.arcsec, catalog=catalog)
                last_err = None
                break
            except Exception as exc:
                last_err = exc
                if attempt < 4:
                    wait_s = 3 * (2 ** (attempt - 1))
                    print(f"VizieR {catalog} batch {start} attempt {attempt}/4 failed ({exc}); retrying in {wait_s}s...")
                    time.sleep(wait_s)
        if last_err is not None:
            raise RuntimeError(f"VizieR query failed for {catalog}: {last_err}") from last_err

        if res is not None and len(res) > 0:
            tbl = res[0].to_pandas()
            if "_q" in tbl.columns and len(tbl) > 0:
                q_idx = tbl["_q"].astype(int).to_numpy() - 1
                tbl["target_source_id"] = sub["source_id"].iloc[q_idx].to_numpy()
                frames.append(tbl)

    df_out = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    cache_csv.parent.mkdir(parents=True, exist_ok=True)
    df_out.to_csv(cache_csv, index=False)
    return df_out


def check_simbad_mirrors() -> tuple[str | None, str]:
    """Probe SIMBAD TAP mirrors transparently with short timeout; return working base URL or None."""
    mirrors = [
        "https://simbad.cds.unistra.fr/simbad/sim-tap/sync",
        "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync",
    ]
    probe_params = {
        "request": "doQuery",
        "lang": "adql",
        "format": "json",
        "query": "SELECT TOP 1 main_id FROM basic",
    }
    diagnostics = []
    for url in mirrors:
        try:
            resp = requests.get(url, params=probe_params, timeout=10)
            if resp.status_code == 200 and "data" in resp.json():
                return url, f"SIMBAD TAP operational at {url}"
            diagnostics.append(f"{url} -> HTTP {resp.status_code}")
        except Exception as exc:
            diagnostics.append(f"{url} -> {type(exc).__name__}")
    return None, "SIMBAD unavailable during run (" + "; ".join(diagnostics) + ")"


def query_simbad_tap(df_targets: pd.DataFrame, sync_url: str, cache_csv: Path, force: bool = False) -> pd.DataFrame:
    """Query SIMBAD TAP around J2000 coordinates within 3.0 arcsec if SIMBAD is reachable."""
    if cache_csv.exists() and not force:
        return pd.read_csv(cache_csv)

    rows = []
    for _, r in df_targets.iterrows():
        ra0, dec0 = float(r["ra_j2000"]), float(r["dec_j2000"])
        sid = int(r["source_id"])
        adql = (
            "SELECT main_id, otype, nbref, "
            f"DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra0:.7f}, {dec0:.7f})) * 3600.0 AS sep_arcsec "
            "FROM basic "
            f"WHERE 1 = CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra0:.7f}, {dec0:.7f}, {3.0/3600.0:.8f})) "
            "ORDER BY sep_arcsec ASC"
        )
        resp = requests.get(
            sync_url,
            params={"request": "doQuery", "lang": "adql", "format": "json", "query": adql},
            timeout=15,
        )
        resp.raise_for_status()
        payload = resp.json()
        data = payload.get("data", [])
        if data:
            top = data[0]
            rows.append(
                {
                    "source_id": sid,
                    "simbad_main_id": top[0],
                    "simbad_otype": top[1],
                    "simbad_nbref": top[2],
                    "simbad_sep_arcsec": float(top[3]),
                }
            )
    df_sim = pd.DataFrame(rows)
    df_sim.to_csv(cache_csv, index=False)
    return df_sim


def safe_str_col(df: pd.DataFrame, col: str) -> pd.Series:
    """Return a trimmed string Series for ``col``, or empty strings when the column is absent."""
    if col not in df.columns:
        return pd.Series("", index=df.index)
    return df[col].fillna("").astype(str).str.strip()


def main() -> None:
    """Propagate Gold Valley stars to J2000 and cross-match Gaia, VSX, GF21, Culpan22, and RKcat."""
    parser = argparse.ArgumentParser(description="Crossmatch Gold Valley catalog at J2000.")
    parser.add_argument("--force", action="store_true", help="Re-query remote catalogs even if cached.")
    args = parser.parse_args()

    df = pd.read_csv(GOLD_CSV)
    print(f"Loaded Gold Valley catalog: {len(df)} sources")

    # 1. Propagate Gaia J2016.0 -> J2000.0
    ra_j2000, dec_j2000 = gm.propagate_to_j2000(
        df["ra"].to_numpy(),
        df["dec"].to_numpy(),
        df["parallax"].to_numpy(),
        df["pmra"].to_numpy(),
        df["pmdec"].to_numpy(),
        df["radial_velocity"].to_numpy(),
        ref_epoch_jyear=2016.0,
    )
    df["ra_j2000"] = ra_j2000
    df["dec_j2000"] = dec_j2000

    # 2. Tangential velocity and error propagation
    vtan = gm.tangential_velocity_kms(
        df["parallax"].to_numpy(),
        df["parallax_error"].to_numpy(),
        df["pmra"].to_numpy(),
        df["pmra_error"].to_numpy(),
        df["pmdec"].to_numpy(),
        df["pmdec_error"].to_numpy(),
    )
    for k, v in vtan.items():
        df[k] = v
    df["is_high_vtan_halo"] = df["v_tan_kms"] >= 150.0

    # 3. Gaia vari_classifier_result
    print("Querying gaiadr3.vari_classifier_result...")
    source_ids = df["source_id"].astype(int).tolist()
    df_vc = query_by_source_ids(
        "gaiadr3.vari_classifier_result",
        "source_id, classifier_name, best_class_name, best_class_score",
        source_ids,
        VARI_CLASS_CSV,
        force=args.force,
    )
    if not df_vc.empty:
        df_vc = df_vc.sort_values("best_class_score", ascending=False).drop_duplicates(subset=["source_id"])
        df = df.merge(df_vc, on="source_id", how="left")
    else:
        df["classifier_name"] = np.nan
        df["best_class_name"] = np.nan
        df["best_class_score"] = np.nan

    # 4. VizieR B/vsx/vsx (J2000, radius 5.0 arcsec)
    print(f"Crossmatching AAVSO VSX (B/vsx/vsx) via {VIZIER_SERVER}...")
    df_vsx = vizier_batch_crossmatch(
        df, "ra_j2000", "dec_j2000", "B/vsx/vsx", 5.0, RAW_DIR / "xmatch_vsx.csv", force=args.force
    )
    if not df_vsx.empty:
        df_vsx = df_vsx.sort_values("_r").drop_duplicates(subset=["target_source_id"]).copy()
        vsx_sub = pd.DataFrame(
            {
                "source_id": df_vsx["target_source_id"].astype(np.int64),
                "vsx_oid": pd.to_numeric(df_vsx["OID"], errors="coerce").astype("Int64").astype(str).replace("<NA>", ""),
                "vsx_name": safe_str_col(df_vsx, "Name"),
                "vsx_type": safe_str_col(df_vsx, "Type"),
                "vsx_period": pd.to_numeric(df_vsx.get("Period"), errors="coerce"),
                "vsx_max": pd.to_numeric(df_vsx.get("max"), errors="coerce"),
                "vsx_min": pd.to_numeric(df_vsx.get("min"), errors="coerce"),
                "vsx_sp": safe_str_col(df_vsx, "Sp"),
                "vsx_sep_arcsec": pd.to_numeric(df_vsx["_r"], errors="coerce"),
            }
        )
        df = df.merge(vsx_sub, on="source_id", how="left")
    else:
        for col in ["vsx_oid", "vsx_name", "vsx_type", "vsx_period", "vsx_max", "vsx_min", "vsx_sp", "vsx_sep_arcsec"]:
            df[col] = np.nan

    df["in_vsx_3arcsec"] = df["vsx_sep_arcsec"].notna() & (df["vsx_sep_arcsec"] <= 3.0)
    df["in_vsx_5arcsec_only"] = (
        df["vsx_sep_arcsec"].notna() & (df["vsx_sep_arcsec"] > 3.0) & (df["vsx_sep_arcsec"] <= 5.0)
    )
    n_vsx_3 = int(df["in_vsx_3arcsec"].sum())
    n_vsx_5_only = int(df["in_vsx_5arcsec_only"].sum())
    print(f"VSX matches <= 3.0\": {n_vsx_3} | (3.0\"..5.0\" diagnostic: {n_vsx_5_only})")
    if n_vsx_3 == 0:
        raise SystemExit("REPLAN_TRIGGER: Zero matches against B/vsx/vsx; check query coordinates/epoch.")

    # 5. VizieR Gentile Fusillo et al. (2021) (J/MNRAS/508/3877/maincat, Gaia EDR3 J2016.0 coords, 5.0 arcsec)
    print(f"Crossmatching Gentile Fusillo et al. (2021) via {VIZIER_SERVER}...")
    df_gf = vizier_batch_crossmatch(
        df, "ra", "dec", "J/MNRAS/508/3877/maincat", 5.0, RAW_DIR / "xmatch_gf21.csv", force=args.force
    )
    if not df_gf.empty:
        df_gf["gf_edr3_int"] = pd.to_numeric(df_gf.get("GaiaEDR3"), errors="coerce").astype("Int64")
        df_gf["gf_id_match"] = df_gf["gf_edr3_int"] == df_gf["target_source_id"].astype("Int64")
        # Keep exact GaiaEDR3 match first, otherwise closest within 3.0 arcsec
        df_gf_keep = df_gf[df_gf["gf_id_match"] | (pd.to_numeric(df_gf["_r"], errors="coerce") <= 3.0)].copy()
        df_gf_keep = df_gf_keep.sort_values(["gf_id_match", "_r"], ascending=[False, True]).drop_duplicates(
            subset=["target_source_id"]
        )
        gf_sub = pd.DataFrame(
            {
                "source_id": df_gf_keep["target_source_id"].astype(np.int64),
                "gf21_wdjname": safe_str_col(df_gf_keep, "WDJname"),
                "gf21_pwd": pd.to_numeric(df_gf_keep.get("Pwd"), errors="coerce"),
                "gf21_teff_h": pd.to_numeric(df_gf_keep.get("TeffH"), errors="coerce"),
                "gf21_logg_h": pd.to_numeric(df_gf_keep.get("loggH"), errors="coerce"),
                "gf21_mass_h": pd.to_numeric(df_gf_keep.get("MassH"), errors="coerce"),
                "gf21_sep_arcsec": pd.to_numeric(df_gf_keep["_r"], errors="coerce"),
                "gf21_id_match": df_gf_keep["gf_id_match"].to_numpy(),
            }
        )
        df = df.merge(gf_sub, on="source_id", how="left")
    else:
        for col in ["gf21_wdjname", "gf21_pwd", "gf21_teff_h", "gf21_logg_h", "gf21_mass_h", "gf21_sep_arcsec"]:
            df[col] = np.nan
        df["gf21_id_match"] = False
    df["gf21_id_match"] = df["gf21_id_match"].fillna(False)

    # 6. VizieR Culpan et al. (2022) hot subdwarfs (J/A+A/662/A40)
    print(f"Crossmatching Culpan et al. (2022) hot subdwarfs via {VIZIER_SERVER}...")
    for table_id, flag_col, cache_name in [
        ("J/A+A/662/A40/hotsd", "in_culpan22_hotsd", "xmatch_culpan_hotsd.csv"),
        ("J/A+A/662/A40/knownhsd", "in_culpan22_knownhsd", "xmatch_culpan_knownhsd.csv"),
    ]:
        df_c = vizier_batch_crossmatch(
            df, "ra", "dec", table_id, 3.0, RAW_DIR / cache_name, force=args.force
        )
        if not df_c.empty:
            edr3_match = pd.to_numeric(df_c.get("GaiaEDR3"), errors="coerce").astype("Int64") == df_c[
                "target_source_id"
            ].astype("Int64")
            matched_ids = set(
                df_c.loc[edr3_match | (pd.to_numeric(df_c["_r"], errors="coerce") <= 3.0), "target_source_id"].astype(
                    np.int64
                )
            )
            df[flag_col] = df["source_id"].astype(np.int64).isin(matched_ids)
        else:
            df[flag_col] = False

    # 7. VizieR Ritter & Kolb Cataclysmic Binaries (B/cb/cbdata, J2000, 5.0 arcsec)
    print(f"Crossmatching Ritter & Kolb CBs (B/cb/cbdata) via {VIZIER_SERVER}...")
    df_rk = vizier_batch_crossmatch(
        df, "ra_j2000", "dec_j2000", "B/cb/cbdata", 5.0, RAW_DIR / "xmatch_rk_cb.csv", force=args.force
    )
    if not df_rk.empty:
        df_rk = df_rk.sort_values("_r").drop_duplicates(subset=["target_source_id"]).copy()
        rk_sub = pd.DataFrame(
            {
                "source_id": df_rk["target_source_id"].astype(np.int64),
                "rk_cb_name": safe_str_col(df_rk, "Name"),
                "rk_cb_type1": safe_str_col(df_rk, "Type1"),
                "rk_cb_type2": safe_str_col(df_rk, "Type2"),
                "rk_cb_orb_per": pd.to_numeric(df_rk.get("Orb.Per"), errors="coerce"),
                "rk_cb_sep_arcsec": pd.to_numeric(df_rk["_r"], errors="coerce"),
            }
        )
        df = df.merge(rk_sub, on="source_id", how="left")
    else:
        for col in ["rk_cb_name", "rk_cb_type1", "rk_cb_type2", "rk_cb_orb_per", "rk_cb_sep_arcsec"]:
            df[col] = np.nan
    df["in_rk_cb_3arcsec"] = df["rk_cb_sep_arcsec"].notna() & (df["rk_cb_sep_arcsec"] <= 3.0)

    # 8. Transparent SIMBAD check
    simbad_url, simbad_note = check_simbad_mirrors()
    print(simbad_note)
    simbad_available = simbad_url is not None
    if simbad_available:
        df_sim = query_simbad_tap(df, simbad_url, RAW_DIR / "xmatch_simbad.csv", force=args.force)
        if not df_sim.empty:
            df = df.merge(df_sim, on="source_id", how="left")
        else:
            for col in ["simbad_main_id", "simbad_otype", "simbad_nbref", "simbad_sep_arcsec"]:
                df[col] = np.nan
    else:
        for col in ["simbad_main_id", "simbad_otype", "simbad_nbref", "simbad_sep_arcsec"]:
            df[col] = np.nan

    # 9. Mutually exclusive classification
    simbad_specific = (
        simbad_available
        & df["simbad_otype"].notna()
        & (~df["simbad_otype"].fillna("").astype(str).isin(GENERIC_SIMBAD_OTYPES))
        & (df["simbad_otype"].fillna("").astype(str) != "")
    )
    known_spec_catalog = (
        (df["gf21_pwd"].fillna(-1.0) >= 0.75)
        | df["in_culpan22_hotsd"]
        | df["in_culpan22_knownhsd"]
        | df["in_rk_cb_3arcsec"]
        | simbad_specific
    )

    conditions = [
        df["in_vsx_3arcsec"],
        (~df["in_vsx_3arcsec"]) & known_spec_catalog,
    ]
    choices = ["KNOWN_VSX", "KNOWN_CATALOG_NOT_VSX"]
    df["catalog_status"] = np.select(conditions, choices, default="UNCATALOGUED_NOT_VSX")

    # 10. Phase 2 top priority flag
    df["high_priority_phase2"] = (~df["in_vsx_3arcsec"]) & (
        (df["phot_variable_flag"] == "VARIABLE")
        | df["in_gaia_vari_summary"].astype(bool)
        | df["in_gaia_nss_two_body"].astype(bool)
        | (df["ruwe"] > 1.4)
    )

    df.to_csv(XMATCH_OUT_CSV, index=False)

    summary = {
        "total_gold_valley": int(len(df)),
        "vizier_server": VIZIER_SERVER,
        "simbad_available": bool(simbad_available),
        "simbad_note": simbad_note,
        "counts_by_catalog_status": {k: int(v) for k, v in df["catalog_status"].value_counts().items()},
        "matches_breakdown": {
            "in_vsx_3arcsec": n_vsx_3,
            "in_vsx_5arcsec_only_diagnostic": n_vsx_5_only,
            "gf21_any_match": int(df["gf21_wdjname"].notna().sum()),
            "gf21_pwd_ge_0p75": int((df["gf21_pwd"].fillna(-1.0) >= 0.75).sum()),
            "culpan22_hotsd": int(df["in_culpan22_hotsd"].sum()),
            "culpan22_knownhsd": int(df["in_culpan22_knownhsd"].sum()),
            "ritter_kolb_cb_3arcsec": int(df["in_rk_cb_3arcsec"].sum()),
            "gaia_vari_summary": int(df["in_gaia_vari_summary"].sum()),
            "gaia_phot_variable_flag": int((df["phot_variable_flag"] == "VARIABLE").sum()),
            "gaia_vari_classifier_result": int(df["best_class_name"].notna().sum()),
            "gaia_nss_two_body_orbit": int(df["in_gaia_nss_two_body"].sum()),
            "ruwe_gt_1p4": int((df["ruwe"] > 1.4).sum()),
            "high_vtan_halo_ge_150kms": int(df["is_high_vtan_halo"].sum()),
            "high_priority_phase2_not_in_vsx": int(df["high_priority_phase2"].sum()),
        },
    }
    with open(SUMMARY_JSON, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    print("Saved crossmatched catalog to", XMATCH_OUT_CSV)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
