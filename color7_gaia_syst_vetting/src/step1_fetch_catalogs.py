"""Step 1 (Color #7): Fetch and cross-match all 302 ZTF-visible Gaia DR3 ML symbiotic stars.

Queries:
1. ESA Gaia DR3 TAP: ``best_class_name = 'SYST'`` with ``dec > -28 deg`` (N = 302).
2. ESA Gaia DR3 TAP: optical neighbors within 5.0 arcsec.
3. Harvard VizieR: Akras et al. (2019, ``J/ApJS/240/21/systars``) ground-truth catalog.
4. Harvard VizieR: Belczynski et al. (2000, ``J/A+AS/146/407/catalog``) ground-truth catalog.
5. Harvard VizieR: AAVSO VSX (``B/vsx/vsx``) at J2000 (<= 5.0 arcsec).
6. Harvard VizieR: AllWISE + 2MASS (``II/328/allwise``) at J2000 (<= 3.0 arcsec).
7. Harvard VizieR: GALEX AIS UV (``II/335/galex_ais``) at J2000 (<= 4.0 arcsec).
8. NERSC DESI Legacy Survey DR10-South / DR9-North Tractor photometry (<= 2.5 arcsec).

Outputs:
- ``color7_gaia_syst_vetting/data/processed/color7_syst_phase1.csv``
- ``color7_gaia_syst_vetting/data/processed/phase1_summary.json``
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import io
import json
from pathlib import Path
import sys
import time
from typing import Callable

from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.table import Table
import astropy.units as u
import numpy as np
import pandas as pd
import requests

C7_DIR = Path(__file__).resolve().parents[1]
REPO_ROOT = C7_DIR.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from color7_gaia_syst_vetting.src.syst_vetting_math import (
    GAIA_DR3_EPOCH_MJD,
    angular_separation_arcsec,
    classify_ir_sed,
    classify_vsx_symbiotic_type,
    compute_symbiotic_uv_excess,
    gaia_abs_mag_g,
    propagate_ra_dec,
    riello_c_star,
    riello_sigma_c_star,
)

RAW_DIR = C7_DIR / "data" / "raw"
PROC_DIR = C7_DIR / "data" / "processed"
BRICKS_CACHE = RAW_DIR / "survey-bricks.fits.gz"
SHARED_BRICKS = REPO_ROOT / "color6_gaia_cv_vetting" / "data" / "raw" / "survey-bricks.fits.gz"

ESA_GAIA_TAP_URL = "https://gea.esac.esa.int/tap-server/tap/sync"
VIZIER_URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
NERSC_BASE_DR10 = "https://portal.nersc.gov/cfs/cosmo/data/legacysurvey/dr10/south/tractor"
NERSC_BASE_DR9 = "https://portal.nersc.gov/cfs/cosmo/data/legacysurvey/dr9/north/tractor"
BRICKS_URL = "https://portal.nersc.gov/cfs/cosmo/data/legacysurvey/dr10/south/survey-bricks.fits.gz"

J2000_EPOCH_MJD = 51544.5


def _run_gaia_adql(adql: str, label: str, max_tries: int = 4) -> pd.DataFrame:
    """Execute a synchronous ADQL query against ESA Gaia DR3 TAP with retries."""
    last_err: Exception | None = None
    for attempt in range(1, max_tries + 1):
        try:
            r = requests.post(
                ESA_GAIA_TAP_URL,
                data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
                timeout=90,
            )
            r.raise_for_status()
            txt = r.text
            if txt.lstrip().startswith("<"):
                raise RuntimeError(f"TAP XML error: {txt[:300]}")
            return pd.read_csv(io.StringIO(txt))
        except Exception as exc:
            last_err = exc
            if attempt < max_tries:
                time.sleep(3.0 * attempt)
    raise RuntimeError(f"{label} failed after {max_tries} tries: {last_err}") from last_err


def _parse_vizier_tsv(text: str) -> pd.DataFrame:
    """Parse a Harvard VizieR ``asu-tsv`` response into a clean pandas DataFrame."""
    data_lines = [line for line in text.splitlines() if line.strip() and not line.startswith("#")]
    if len(data_lines) < 3:
        return pd.DataFrame()
    # Skip unit row (line 1) and dashed separator row (line 2).
    header = data_lines[0]
    body = data_lines[3:]
    if not body:
        return pd.DataFrame()
    return pd.read_csv(io.StringIO("\n".join([header] + body)), sep="\t", dtype=str)


def _fetch_full_vizier_catalog(source: str, out_cols: str, cache_path: Path, force: bool = False) -> pd.DataFrame:
    """Download an entire small VizieR table (e.g., Akras+19 or Belczynski+00) and cache as CSV."""
    if cache_path.exists() and not force:
        return pd.read_csv(cache_path, dtype=str)
    params = {"-source": source, "-out.max": "unlimited", "-out": out_cols}
    last_err: Exception | None = None
    for attempt in range(1, 5):
        try:
            r = requests.get(VIZIER_URL, params=params, timeout=60)
            r.raise_for_status()
            df = _parse_vizier_tsv(r.text)
            if df.empty:
                raise RuntimeError(f"Empty VizieR table for {source}")
            df.to_csv(cache_path, index=False)
            return df
        except Exception as exc:
            last_err = exc
            if attempt < 4:
                time.sleep(2.0 * attempt)
    raise RuntimeError(f"Failed fetching full VizieR table {source}: {last_err}") from last_err


def _hms_dms_to_deg(df: pd.DataFrame, ra_col: str, dec_col: str) -> tuple[np.ndarray, np.ndarray]:
    """Convert sexagesimal RA/Dec columns (h:m:s, d:m:s) to decimal degrees using SkyCoord."""
    ra_out = np.full(len(df), np.nan, dtype=np.float64)
    dec_out = np.full(len(df), np.nan, dtype=np.float64)
    ra_s = df[ra_col].fillna("").astype(str).str.strip().tolist()
    dec_s = df[dec_col].fillna("").astype(str).str.strip().tolist()
    valid_idx = [i for i, (a, b) in enumerate(zip(ra_s, dec_s)) if a and b]
    if valid_idx:
        sc = SkyCoord(
            [ra_s[i] for i in valid_idx],
            [dec_s[i] for i in valid_idx],
            unit=(u.hourangle, u.deg),
            frame="icrs",
        )
        ra_out[valid_idx] = sc.ra.deg
        dec_out[valid_idx] = sc.dec.deg
    return ra_out, dec_out


def fetch_gaia_syst(force: bool = False) -> pd.DataFrame:
    """Fetch all 302 ZTF-visible (dec > -28 deg) Gaia DR3 ML symbiotic star candidates."""
    out_path = RAW_DIR / "gaia_syst_302.csv"
    if out_path.exists() and not force:
        df = pd.read_csv(out_path, dtype={"source_id": "Int64"})
        print(f"[1/8] Using cached Gaia DR3 SYST ({len(df)} rows)")
        return df

    print("[1/8] Querying ESA Gaia DR3 TAP for all SYST candidates (dec > -28 deg)...")
    adql = """
    SELECT v.source_id, v.best_class_score,
           g.ra, g.dec, g.l, g.b,
           g.parallax, g.parallax_error, g.parallax_over_error,
           g.pmra, g.pmra_error, g.pmdec, g.pmdec_error,
           g.ruwe, g.astrometric_excess_noise, g.astrometric_excess_noise_sig,
           g.ipd_frac_multi_peak, g.ipd_gof_harmonic_amplitude, g.non_single_star,
           g.phot_g_mean_mag, g.phot_bp_mean_mag, g.phot_rp_mean_mag,
           g.bp_rp, g.g_rp, g.phot_bp_rp_excess_factor,
           g.in_qso_candidates, g.in_galaxy_candidates,
           s.std_dev_mag_g_fov, s.range_mag_g_fov, s.num_selected_g_fov, s.median_mag_g_fov
    FROM gaiadr3.vari_classifier_result v
    JOIN gaiadr3.gaia_source g ON g.source_id = v.source_id
    LEFT JOIN gaiadr3.vari_summary s ON s.source_id = v.source_id
    WHERE v.best_class_name = 'SYST'
      AND g.dec > -28.0
    """.strip()
    df = _run_gaia_adql(adql, "Gaia DR3 SYST (dec > -28)")
    assert len(df) == 302, f"Expected 302 Gaia DR3 SYST rows, got {len(df)}"
    df["source_id"] = df["source_id"].astype("Int64")
    df = df.sort_values("source_id").reset_index(drop=True)
    ra2000, dec2000 = propagate_ra_dec(df["ra"], df["dec"], df["pmra"], df["pmdec"], GAIA_DR3_EPOCH_MJD, J2000_EPOCH_MJD)
    df["ra_j2000"] = ra2000
    df["dec_j2000"] = dec2000
    df["dist_pc"] = np.where(df["parallax"] > 0.0, 1000.0 / df["parallax"], np.nan)
    df["M_G"] = gaia_abs_mag_g(df["phot_g_mean_mag"], df["parallax"])
    df["c_star"] = riello_c_star(df["bp_rp"], df["phot_bp_rp_excess_factor"])
    df["sigma_c_star"] = riello_sigma_c_star(df["phot_g_mean_mag"])
    df.to_csv(out_path, index=False)
    print(f"  Saved {len(df)} Gaia DR3 SYST rows -> {out_path}")
    return df


def fetch_gaia_neighbors(df: pd.DataFrame, force: bool = False) -> pd.DataFrame:
    """Count close Gaia DR3 neighbors within 2.5 and 5.0 arcsec around every SYST candidate."""
    out_path = RAW_DIR / "gaia_neighbors_5arcsec.csv"
    if out_path.exists() and not force:
        nb = pd.read_csv(out_path, dtype={"source_id": "Int64"})
        print(f"[2/8] Using cached Gaia neighbors ({len(nb)} rows)")
        return nb

    print(f"[2/8] Querying ESA Gaia DR3 TAP for neighbors (<=5\") around {len(df)} SYST stars...")
    rad_deg = 5.0 / 3600.0
    cones = []
    batch_size = 35
    for start in range(0, len(df), batch_size):
        chunk = df.iloc[start : start + batch_size]
        conds = " OR ".join(
            f"1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {float(r['ra']):.6f}, {float(r['dec']):.6f}, {rad_deg:.6f}))"
            for _, r in chunk.iterrows()
        )
        dfb = _run_gaia_adql(
            f"SELECT source_id, ra, dec, phot_g_mean_mag, bp_rp FROM gaiadr3.gaia_source WHERE {conds}",
            f"Gaia NB batch {start // batch_size + 1}",
        )
        if not dfb.empty:
            cones.append(dfb)

    all_c = pd.concat(cones, ignore_index=True).drop_duplicates(subset=["source_id"]).reset_index(drop=True)
    all_ra = all_c["ra"].to_numpy(dtype=np.float64)
    all_dec = all_c["dec"].to_numpy(dtype=np.float64)
    all_sid = all_c["source_id"].astype("int64").to_numpy()
    all_g = pd.to_numeric(all_c["phot_g_mean_mag"], errors="coerce").to_numpy(dtype=np.float64)
    all_c_bprp = pd.to_numeric(all_c["bp_rp"], errors="coerce").to_numpy(dtype=np.float64)

    rows = []
    for _, r in df.iterrows():
        sid0 = int(r["source_id"])
        g0 = float(r["phot_g_mean_mag"]) if pd.notna(r["phot_g_mean_mag"]) else np.nan
        seps = angular_separation_arcsec(float(r["ra"]), float(r["dec"]), all_ra, all_dec)
        other = (all_sid != sid0) & (seps <= 5.0)
        n25 = int(np.sum(other & (seps <= 2.5)))
        n50 = int(np.sum(other))
        if np.any(other):
            idx = np.nonzero(other)[0]
            bi = idx[int(np.argmin(seps[idx]))]
            near_sep = float(seps[bi])
            near_dmag = float(all_g[bi] - g0) if (np.isfinite(all_g[bi]) and np.isfinite(g0)) else np.nan
            near_bprp = float(all_c_bprp[bi]) if np.isfinite(all_c_bprp[bi]) else np.nan
        else:
            near_sep = near_dmag = near_bprp = np.nan
        rows.append(
            {
                "source_id": sid0,
                "n_gaia_nb_2p5": n25,
                "n_gaia_nb_5p0": n50,
                "nearest_gaia_nb_arcsec": near_sep,
                "nearest_gaia_nb_dmag": near_dmag,
                "nearest_gaia_nb_bprp": near_bprp,
            }
        )
    out = pd.DataFrame(rows)
    out["source_id"] = out["source_id"].astype("Int64")
    out.to_csv(out_path, index=False)
    print(f"  Saved neighbors: nb<=2.5\"={int((out['n_gaia_nb_2p5'] >= 1).sum())}, nb<=5.0\"={int((out['n_gaia_nb_5p0'] >= 1).sum())}")
    return out


def match_akras19(df: pd.DataFrame, force: bool = False) -> pd.DataFrame:
    """Cross-match against Akras et al. (2019) symbiotic stars catalog at <= 5.0 arcsec J2000."""
    cat_df = _fetch_full_vizier_catalog(
        "J/ApJS/240/21/systars",
        "Name,RAJ2000,DEJ2000,New,OVI,X-ray,Tcool,TBB,Dist",
        RAW_DIR / "akras2019_systars_full.csv",
        force=force,
    )
    ra_c, dec_c = _hms_dms_to_deg(cat_df, "RAJ2000", "DEJ2000")
    rows = []
    for _, r in df.iterrows():
        seps = angular_separation_arcsec(float(r["ra_j2000"]), float(r["dec_j2000"]), ra_c, dec_c)
        if np.any(np.isfinite(seps)):
            bi = int(np.nanargmin(seps))
            bsep = float(seps[bi])
            if bsep <= 5.0:
                m = cat_df.iloc[bi]
                new_flag = str(m.get("New", "") or "").strip()
                rows.append(
                    {
                        "source_id": int(r["source_id"]),
                        "in_akras19": True,
                        "akras_sep_arcsec": bsep,
                        "akras_name": str(m.get("Name", "") or "").strip(),
                        "akras_new_flag": new_flag,
                        "akras_is_confirmed": new_flag != "?",
                        "akras_ovi": str(m.get("OVI", "") or "").strip(),
                        "akras_xray": str(m.get("X-ray", "") or "").strip(),
                    }
                )
                continue
        rows.append(
            {
                "source_id": int(r["source_id"]),
                "in_akras19": False,
                "akras_sep_arcsec": np.nan,
                "akras_name": "",
                "akras_new_flag": "",
                "akras_is_confirmed": False,
                "akras_ovi": "",
                "akras_xray": "",
            }
        )
    out = pd.DataFrame(rows)
    out["source_id"] = out["source_id"].astype("Int64")
    print(f"[3/8] Akras+19 matches: {int(out['in_akras19'].sum())} total ({int(out['akras_is_confirmed'].sum())} confirmed)")
    return out


def match_belczynski00(df: pd.DataFrame, force: bool = False) -> pd.DataFrame:
    """Cross-match against Belczynski et al. (2000) symbiotic stars catalog at <= 5.0 arcsec J2000."""
    cat_df = _fetch_full_vizier_catalog(
        "J/A+AS/146/407/catalog",
        "Name,RAJ2000,DEJ2000,IR",
        RAW_DIR / "belczynski2000_full.csv",
        force=force,
    )
    ra_c, dec_c = _hms_dms_to_deg(cat_df, "RAJ2000", "DEJ2000")
    rows = []
    for _, r in df.iterrows():
        seps = angular_separation_arcsec(float(r["ra_j2000"]), float(r["dec_j2000"]), ra_c, dec_c)
        if np.any(np.isfinite(seps)):
            bi = int(np.nanargmin(seps))
            bsep = float(seps[bi])
            if bsep <= 5.0:
                m = cat_df.iloc[bi]
                rows.append(
                    {
                        "source_id": int(r["source_id"]),
                        "in_belczynski00": True,
                        "bmm_sep_arcsec": bsep,
                        "bmm_name": str(m.get("Name", "") or "").strip(),
                        "bmm_ir_type": str(m.get("IR", "") or "").strip(),
                    }
                )
                continue
        rows.append(
            {
                "source_id": int(r["source_id"]),
                "in_belczynski00": False,
                "bmm_sep_arcsec": np.nan,
                "bmm_name": "",
                "bmm_ir_type": "",
            }
        )
    out = pd.DataFrame(rows)
    out["source_id"] = out["source_id"].astype("Int64")
    print(f"[4/8] Belczynski+00 matches: {int(out['in_belczynski00'].sum())}")
    return out


def _fetch_vizier_chunk(
    idx: int,
    chunk: pd.DataFrame,
    cache_path: Path,
    source: str,
    out_cols: str,
    radius_arcsec: float,
    match_max_arcsec: float,
    parser_fn: Callable[[int, pd.DataFrame, float], dict],
) -> tuple[int, int]:
    """Query one Harvard VizieR table for a chunk of J2000 positions and cache atomically."""
    session = requests.Session()
    rows = []
    for _, r in chunk.iterrows():
        sid = int(r["source_id"])
        ra0, dec0 = float(r["ra_j2000"]), float(r["dec_j2000"])
        params = {
            "-source": source,
            "-c": f"{ra0:.6f} {dec0:+.6f}",
            "-c.rs": f"{radius_arcsec:.1f}",
            "-out.max": "5",
            "-out": out_cols,
        }
        df_v = pd.DataFrame()
        last_err: Exception | None = None
        for attempt in range(1, 5):
            try:
                resp = session.get(VIZIER_URL, params=params, timeout=25)
                resp.raise_for_status()
                df_v = _parse_vizier_tsv(resp.text)
                break
            except Exception as exc:
                last_err = exc
                if attempt < 4:
                    time.sleep(1.5 * attempt)
                else:
                    raise RuntimeError(f"VizieR {source} failed for {sid}: {last_err}") from last_err
        if df_v.empty:
            rows.append(parser_fn(sid, pd.DataFrame(), float("nan")))
            continue
        ra_c = "_RAJ2000" if "_RAJ2000" in df_v.columns else "RAJ2000"
        dec_c = "_DEJ2000" if "_DEJ2000" in df_v.columns else "DEJ2000"
        df_v[ra_c] = pd.to_numeric(df_v[ra_c], errors="coerce")
        df_v[dec_c] = pd.to_numeric(df_v[dec_c], errors="coerce")
        seps = angular_separation_arcsec(ra0, dec0, df_v[ra_c], df_v[dec_c])
        if not np.any(np.isfinite(seps)):
            rows.append(parser_fn(sid, pd.DataFrame(), float("nan")))
            continue
        bi = int(np.nanargmin(seps))
        bsep = float(seps[bi])
        if bsep > match_max_arcsec:
            rows.append(parser_fn(sid, pd.DataFrame(), bsep))
        else:
            rows.append(parser_fn(sid, df_v.iloc[[bi]], bsep))
    out_df = pd.DataFrame(rows)
    tmp = cache_path.with_suffix(".tmp")
    out_df.to_csv(tmp, index=False)
    tmp.replace(cache_path)
    return idx, len(out_df)


def _run_chunked_vizier(
    df: pd.DataFrame,
    cache_dir: Path,
    out_path: Path,
    label: str,
    source: str,
    out_cols: str,
    radius_arcsec: float,
    match_max_arcsec: float,
    parser_fn: Callable[[int, pd.DataFrame, float], dict],
    force: bool = False,
) -> pd.DataFrame:
    """Run parallel chunked Harvard VizieR cross-matching with resume-safe CSV caching."""
    cache_dir.mkdir(parents=True, exist_ok=True)
    if out_path.exists() and not force:
        res = pd.read_csv(out_path, dtype={"source_id": "Int64"})
        print(f"  Using cached {label} ({len(res)} rows)")
        return res

    print(f"  Cross-matching {len(df)} targets against {label} ({source})...")
    chunk_size = 25
    chunks = [df.iloc[i : i + chunk_size] for i in range(0, len(df), chunk_size)]
    todo = [
        (i, ch, cache_dir / f"chunk_{i:03d}.csv")
        for i, ch in enumerate(chunks)
        if force or not (cache_dir / f"chunk_{i:03d}.csv").exists()
    ]
    if todo:
        t0 = time.time()
        done = 0
        with ThreadPoolExecutor(max_workers=4) as pool:
            futs = [
                pool.submit(_fetch_vizier_chunk, i, ch, p, source, out_cols, radius_arcsec, match_max_arcsec, parser_fn)
                for i, ch, p in todo
            ]
            for fut in as_completed(futs):
                fut.result()
                done += 1
                if done % 4 == 0 or done == len(todo):
                    print(f"    {label} progress: {done}/{len(todo)} chunks ({time.time() - t0:.1f}s)")
    out_df = pd.concat(
        [pd.read_csv(cache_dir / f"chunk_{i:03d}.csv", dtype={"source_id": "Int64"}) for i in range(len(chunks))],
        ignore_index=True,
    )
    out_df.to_csv(out_path, index=False)
    return out_df


def _to_float(val: object) -> float:
    """Convert a VizieR string cell to float, returning NaN on blank or invalid entries."""
    try:
        s = str(val).strip()
        return float(s) if s else float("nan")
    except Exception:
        return float("nan")


def _parse_vsx(sid: int, row_df: pd.DataFrame, sep: float) -> dict:
    """Extract VSX name, variability type, period, and normalized symbiotic group."""
    if row_df.empty:
        return {"source_id": sid, "in_vsx": False, "vsx_sep_arcsec": np.nan, "vsx_name": "", "vsx_type": "", "vsx_period_d": np.nan, "vsx_group": "NOT_IN_VSX"}
    r = row_df.iloc[0]
    name = str(r.get("Name", "") or "").strip()
    vtype = str(r.get("Type", "") or "").strip()
    return {
        "source_id": sid,
        "in_vsx": True,
        "vsx_sep_arcsec": sep,
        "vsx_name": name,
        "vsx_type": vtype,
        "vsx_period_d": _to_float(r.get("Period", "")),
        "vsx_group": classify_vsx_symbiotic_type(name, vtype),
    }


def _parse_allwise(sid: int, row_df: pd.DataFrame, sep: float) -> dict:
    """Extract 2MASS J/H/K and AllWISE W1-W4 magnitudes plus quality flags."""
    if row_df.empty:
        return {
            "source_id": sid, "in_allwise": False, "allwise_sep_arcsec": np.nan,
            "j_mag": np.nan, "h_mag": np.nan, "k_mag": np.nan,
            "w1_mag": np.nan, "w2_mag": np.nan, "w3_mag": np.nan, "w4_mag": np.nan,
            "cc_flags": "", "ext_flg": np.nan,
        }
    r = row_df.iloc[0]
    return {
        "source_id": sid, "in_allwise": True, "allwise_sep_arcsec": sep,
        "j_mag": _to_float(r.get("Jmag", "")),
        "h_mag": _to_float(r.get("Hmag", "")),
        "k_mag": _to_float(r.get("Kmag", "")),
        "w1_mag": _to_float(r.get("W1mag", "")),
        "w2_mag": _to_float(r.get("W2mag", "")),
        "w3_mag": _to_float(r.get("W3mag", "")),
        "w4_mag": _to_float(r.get("W4mag", "")),
        "cc_flags": str(r.get("ccf", "") or "").strip(),
        "ext_flg": _to_float(r.get("ex", "")),
    }


def _parse_galex(sid: int, row_df: pd.DataFrame, sep: float) -> dict:
    """Extract GALEX AIS FUV and NUV magnitudes and uncertainties."""
    if row_df.empty:
        return {"source_id": sid, "in_galex": False, "galex_sep_arcsec": np.nan, "fuv_mag": np.nan, "e_fuv_mag": np.nan, "nuv_mag": np.nan, "e_nuv_mag": np.nan}
    r = row_df.iloc[0]
    return {
        "source_id": sid, "in_galex": True, "galex_sep_arcsec": sep,
        "fuv_mag": _to_float(r.get("FUVmag", "")),
        "e_fuv_mag": _to_float(r.get("e_FUVmag", "")),
        "nuv_mag": _to_float(r.get("NUVmag", "")),
        "e_nuv_mag": _to_float(r.get("e_NUVmag", "")),
    }


def fetch_legacy_survey_tractor(df: pd.DataFrame, force: bool = False) -> pd.DataFrame:
    """Fetch DESI Legacy Survey DR10-South / DR9-North Tractor morphology for each SYST target."""
    out_path = RAW_DIR / "legacy_survey_tractor.csv"
    if out_path.exists() and not force:
        res = pd.read_csv(out_path, dtype={"source_id": "Int64"})
        print(f"[8/8] Using cached Legacy Survey Tractor ({len(res)} rows)")
        return res

    if not BRICKS_CACHE.exists():
        if SHARED_BRICKS.exists():
            BRICKS_CACHE.write_bytes(SHARED_BRICKS.read_bytes())
        else:
            print("  Downloading survey-bricks.fits.gz...")
            r = requests.get(BRICKS_URL, timeout=120)
            r.raise_for_status()
            BRICKS_CACHE.write_bytes(r.content)

    print("[8/8] Matching Legacy Survey bricks & fetching NERSC Tractor files...")
    with fits.open(BRICKS_CACHE) as hdul:
        bdata = hdul[1].data
        bname = np.asarray(bdata["BRICKNAME"]).astype(str)
        ra1 = np.asarray(bdata["RA1"], dtype=np.float64)
        ra2 = np.asarray(bdata["RA2"], dtype=np.float64)
        dec1 = np.asarray(bdata["DEC1"], dtype=np.float64)
        dec2 = np.asarray(bdata["DEC2"], dtype=np.float64)

    # Map each target to its covering Legacy Survey brick name.
    target_bricks: list[str] = []
    for _, r in df.iterrows():
        ra0, dec0 = float(r["ra"]), float(r["dec"])
        m = (ra0 >= ra1) & (ra0 < ra2) & (dec0 >= dec1) & (dec0 < dec2)
        target_bricks.append(str(bname[np.nonzero(m)[0][0]]) if np.any(m) else "")

    df_b = df[["source_id", "ra", "dec"]].copy()
    df_b["brickname"] = target_bricks
    unique_bricks = sorted({b for b in target_bricks if b})
    print(f"  Unique bricks needed: {len(unique_bricks)}")

    brick_dir = RAW_DIR / "ls_bricks"
    brick_dir.mkdir(parents=True, exist_ok=True)

    def _fetch_brick(brick: str) -> tuple[str, str, list[dict]]:
        """Download a single DR10-South or DR9-North Tractor FITS file and extract rows near our targets."""
        sub_t = df_b[df_b["brickname"] == brick]
        cache_p = brick_dir / f"{brick}.csv"
        if cache_p.exists() and not force:
            cdf = pd.read_csv(cache_p, dtype={"source_id": "Int64"})
            return brick, "cached", cdf.to_dict("records")
        sub_dir = brick[:3]
        survey_used = "NONE"
        raw_bytes = None
        for srv, base in (("dr10_south", NERSC_BASE_DR10), ("dr9_north", NERSC_BASE_DR9)):
            url = f"{base}/{sub_dir}/tractor-{brick}.fits"
            try:
                resp = requests.get(url, timeout=40)
                if resp.status_code == 200 and len(resp.content) > 1000:
                    raw_bytes = resp.content
                    survey_used = srv
                    break
            except Exception:
                continue
        out_rows = []
        if raw_bytes is not None:
            with fits.open(io.BytesIO(raw_bytes)) as hdul:
                t = Table(hdul[1].data)
                tra = np.asarray(t["ra"], dtype=np.float64)
                tdec = np.asarray(t["dec"], dtype=np.float64)
                ttype = np.asarray(t["type"]).astype(str)
                tfw1 = np.asarray(t["flux_w1"], dtype=np.float64) if "flux_w1" in t.colnames else np.full(len(t), np.nan)
                for _, tr in sub_t.iterrows():
                    seps = angular_separation_arcsec(float(tr["ra"]), float(tr["dec"]), tra, tdec)
                    if len(seps) and np.nanmin(seps) <= 2.5:
                        bi = int(np.nanargmin(seps))
                        n_nb = int(np.sum((seps <= 5.0) & (np.arange(len(seps)) != bi)))
                        out_rows.append(
                            {
                                "source_id": int(tr["source_id"]),
                                "ls_survey": survey_used,
                                "ls_sep_arcsec": float(seps[bi]),
                                "ls_type": str(ttype[bi]).strip(),
                                "ls_flux_w1": float(tfw1[bi]) if np.isfinite(tfw1[bi]) else np.nan,
                                "ls_n_nb_5p0": n_nb,
                            }
                        )
                    else:
                        out_rows.append({"source_id": int(tr["source_id"]), "ls_survey": "NONE", "ls_sep_arcsec": np.nan, "ls_type": "NONE", "ls_flux_w1": np.nan, "ls_n_nb_5p0": 0})
        else:
            for _, tr in sub_t.iterrows():
                out_rows.append({"source_id": int(tr["source_id"]), "ls_survey": "NONE", "ls_sep_arcsec": np.nan, "ls_type": "NONE", "ls_flux_w1": np.nan, "ls_n_nb_5p0": 0})
        pd.DataFrame(out_rows).to_csv(cache_p, index=False)
        return brick, survey_used, out_rows

    all_rows = []
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=6) as pool:
        futs = [pool.submit(_fetch_brick, b) for b in unique_bricks]
        done = 0
        for fut in as_completed(futs):
            _, _, rlist = fut.result()
            all_rows.extend(rlist)
            done += 1
            if done % 60 == 0 or done == len(unique_bricks):
                print(f"    LS bricks progress: {done}/{len(unique_bricks)} ({time.time() - t0:.1f}s)")

    ls_df = pd.DataFrame(all_rows)
    # Include any targets that fell outside survey-bricks polygons.
    missing_ids = set(df["source_id"].astype("int64").tolist()) - set(ls_df["source_id"].astype("int64").tolist() if not ls_df.empty else [])
    for sid in sorted(missing_ids):
        ls_df = pd.concat(
            [ls_df, pd.DataFrame([{"source_id": sid, "ls_survey": "NONE", "ls_sep_arcsec": np.nan, "ls_type": "NONE", "ls_flux_w1": np.nan, "ls_n_nb_5p0": 0}])],
            ignore_index=True,
        )
    ls_df["source_id"] = ls_df["source_id"].astype("Int64")
    ls_df = ls_df.drop_duplicates(subset=["source_id"]).sort_values("source_id").reset_index(drop=True)
    ls_df.to_csv(out_path, index=False)
    print(f"  Saved Legacy Survey Tractor: matched={(ls_df['ls_survey'] != 'NONE').sum()}/{len(ls_df)}")
    return ls_df


def main() -> None:
    """Orchestrate Phase 1 multi-survey acquisition and write color7_syst_phase1.csv."""
    parser = argparse.ArgumentParser(description="Color #7 Phase 1: fetch and cross-match Gaia DR3 SYST catalogs.")
    parser.add_argument("--force", action="store_true", help="Re-download all remote tables.")
    args = parser.parse_args()

    RAW_DIR.mkdir(parents=True, exist_ok=True)
    PROC_DIR.mkdir(parents=True, exist_ok=True)

    df = fetch_gaia_syst(force=args.force)
    nb_df = fetch_gaia_neighbors(df, force=args.force)
    ak_df = match_akras19(df, force=args.force)
    bm_df = match_belczynski00(df, force=args.force)

    print("[5/8] AAVSO VSX cross-match...")
    vsx_df = _run_chunked_vizier(
        df, RAW_DIR / "vsx_chunks", RAW_DIR / "vsx_xmatch.csv",
        "AAVSO VSX", "B/vsx/vsx", "_RAJ2000,_DEJ2000,Name,Type,Period",
        radius_arcsec=6.0, match_max_arcsec=5.0, parser_fn=_parse_vsx, force=args.force,
    )
    print("[6/8] AllWISE + 2MASS cross-match...")
    aw_df = _run_chunked_vizier(
        df, RAW_DIR / "allwise_chunks", RAW_DIR / "allwise_xmatch.csv",
        "AllWISE", "II/328/allwise", "_RAJ2000,_DEJ2000,Jmag,Hmag,Kmag,W1mag,W2mag,W3mag,W4mag,ccf,ex",
        radius_arcsec=4.0, match_max_arcsec=3.0, parser_fn=_parse_allwise, force=args.force,
    )
    print("[7/8] GALEX AIS UV cross-match...")
    gx_df = _run_chunked_vizier(
        df, RAW_DIR / "galex_chunks", RAW_DIR / "galex_xmatch.csv",
        "GALEX AIS", "II/335/galex_ais", "_RAJ2000,_DEJ2000,FUVmag,e_FUVmag,NUVmag,e_NUVmag",
        radius_arcsec=5.0, match_max_arcsec=4.0, parser_fn=_parse_galex, force=args.force,
    )
    ls_df = fetch_legacy_survey_tractor(df, force=args.force)

    merged = df.copy()
    for sub in (nb_df, ak_df, bm_df, vsx_df, aw_df, gx_df, ls_df):
        merged = merged.merge(sub, on="source_id", how="left")

    # Compute IR SED and GALEX UV excess classifications deterministically.
    ir_rows = [
        classify_ir_sed(
            float(r["j_mag"]) if pd.notna(r["j_mag"]) else np.nan,
            float(r["h_mag"]) if pd.notna(r["h_mag"]) else np.nan,
            float(r["k_mag"]) if pd.notna(r["k_mag"]) else np.nan,
            float(r["w1_mag"]) if pd.notna(r["w1_mag"]) else np.nan,
            float(r["w2_mag"]) if pd.notna(r["w2_mag"]) else np.nan,
            float(r["w3_mag"]) if pd.notna(r["w3_mag"]) else np.nan,
            float(r["w4_mag"]) if pd.notna(r["w4_mag"]) else np.nan,
        )
        for _, r in merged.iterrows()
    ]
    uv_rows = [
        compute_symbiotic_uv_excess(
            float(r["phot_g_mean_mag"]) if pd.notna(r["phot_g_mean_mag"]) else np.nan,
            float(r["bp_rp"]) if pd.notna(r["bp_rp"]) else np.nan,
            float(r["fuv_mag"]) if pd.notna(r["fuv_mag"]) else np.nan,
            float(r["nuv_mag"]) if pd.notna(r["nuv_mag"]) else np.nan,
        )
        for _, r in merged.iterrows()
    ]
    merged = pd.concat([merged, pd.DataFrame(ir_rows), pd.DataFrame(uv_rows)], axis=1)

    out_csv = PROC_DIR / "color7_syst_phase1.csv"
    merged.to_csv(out_csv, index=False)

    summary = {
        "n_total": int(len(merged)),
        "in_akras19": int(merged["in_akras19"].sum()),
        "akras_confirmed": int(merged["akras_is_confirmed"].sum()),
        "in_belczynski00": int(merged["in_belczynski00"].sum()),
        "in_vsx": int(merged["in_vsx"].sum()),
        "vsx_group_counts": {str(k): int(v) for k, v in merged["vsx_group"].value_counts().items()},
        "in_allwise": int(merged["in_allwise"].sum()),
        "ir_sed_counts": {str(k): int(v) for k, v in merged["ir_sed_class"].value_counts().items()},
        "in_galex": int(merged["in_galex"].sum()),
        "has_uv_excess": int(merged["has_uv_excess"].sum()),
        "has_ls": int((merged["ls_survey"] != "NONE").sum()),
        "ls_survey_counts": {str(k): int(v) for k, v in merged["ls_survey"].value_counts().items()},
        "ls_type_counts": {str(k): int(v) for k, v in merged["ls_type"].value_counts().items()},
        "n_gaia_nb_2p5": int((merged["n_gaia_nb_2p5"] >= 1).sum()),
    }
    (PROC_DIR / "phase1_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print("\n=== Phase 1 Summary ===")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
