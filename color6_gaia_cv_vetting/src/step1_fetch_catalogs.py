"""Color #6 (Phase 1): Independent Multi-Survey Vetting of Nearby (d <= 500 pc,
dec > -28 deg, G >= 13.0, parallax/err >= 5) Gaia DR3 ML CV Candidates (N = 437).

How to adapt this script for another sample:
- Edit the ADQL `WHERE` clause in `step1_fetch_gaia_cvs()` to adjust distance (`parallax >= 2.0`),
  declination (`dec > -28.0`), brightness (`phot_g_mean_mag >= 13.0`), or ML class (`'CV'`).
- All outputs are cached inside `data/raw/` so re-runs are instant unless `--force` is passed.

Steps:
  1. Fetch all 437 Gaia DR3 ML CV candidates (plus Holl+23 scan-angle flags).
  2. Count close Gaia DR3 neighbors (<= 2.5", <= 6.5", <= 10").
  3. Cross-match against AAVSO VSX (`B/vsx/vsx` via Harvard VizieR, J2000).
  4. Cross-match against Ritter & Kolb Cataclysmic Binaries (`B/cb/cbdata`, J2000).
  5. Cross-match against GALEX AIS UV (`II/335/galex_ais`, J2000).
  6. Extract DESI Legacy Survey DR10-South + DR9-North Tractor cones from NERSC.
  7. Merge and save `data/processed/color6_cv_phase1.csv` + `phase1_summary.json`.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import io
import json
from pathlib import Path
import re
import shutil
import sys
import time
from typing import Callable

from astropy.io import fits
import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from color6_gaia_cv_vetting.src.cv_vetting_math import (
    GAIA_DR3_EPOCH_MJD,
    J2000_EPOCH_MJD,
    angular_separation_arcsec,
    compute_uv_excess,
    delta_mg_from_ms,
    gaia_abs_mag_g,
    nanomaggy_to_ab_mag,
    nanomaggy_to_vega_mag,
    propagate_ra_dec,
    riello_c_star,
    tangential_velocity_km_s,
)

# --- Paths and remote endpoints ---
C6_DIR = Path(__file__).resolve().parents[1]
RAW_DIR = C6_DIR / "data" / "raw"
PROC_DIR = C6_DIR / "data" / "processed"
VSX_CACHE_DIR = RAW_DIR / "vsx_cache"
RK_CACHE_DIR = RAW_DIR / "rkcat_cache"
GX_CACHE_DIR = RAW_DIR / "galex_cache"
LS_CACHE_DIR = RAW_DIR / "ls_bricks_cache"

C4_BRICKS_COPY = ROOT / "color4_debris_disk_vetting" / "data" / "raw" / "survey-bricks.fits.gz"

ESA_GAIA_TAP_URL = "https://gea.esac.esa.int/tap-server/tap/sync"
VIZIER_URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
NERSC_BASE = "https://portal.nersc.gov/cfs/cosmo/data/legacysurvey"
SURVEY_BRICKS_URL = f"{NERSC_BASE}/dr9/survey-bricks.fits.gz"

CONE_RADIUS_GAIA_ARCSEC = 10.0
CONE_RADIUS_LS_ARCSEC = 15.0

TRACTOR_COLS = [
    "brickname", "objid", "brick_primary", "type", "ra", "dec", "ref_cat", "ref_id",
    "shape_r", "sersic", "flux_g", "flux_ivar_g", "flux_r", "flux_ivar_r",
    "flux_z", "flux_ivar_z", "flux_w1", "flux_ivar_w1", "flux_w2", "flux_ivar_w2",
]

GAIA_NB_COLS = "source_id, ra, dec, phot_g_mean_mag, bp_rp"

# --- VSX variable-type classification tokens ---
_VSX_CV_TOKENS = ("UG", "NL", "AM", "DQ", "CV", "NA", "NB", "NC", "ZAND", "VY", "SU", "WZ", "DN", "IP", "CBSS", "NR")
_VSX_NON_CV_TOKENS = ("EA", "EB", "EW", "BY", "ROT", "RR", "DSCT", "SR", "L", "YSO", "UV", "QSO", "ELL", "RS", "HADS", "CEP")


def _retry(fn: Callable[[], object], label: str, max_tries: int = 5, base_delay: float = 2.5) -> object:
    """Execute fn() with exponential backoff retries on transient network or service errors."""
    last_err: Exception | None = None
    for attempt in range(1, max_tries + 1):
        try:
            return fn()
        except Exception as exc:
            last_err = exc
            if attempt == max_tries:
                break
            wait = min(base_delay * (2 ** (attempt - 1)), 30.0)
            print(f"  [retry {attempt}/{max_tries}] {label}: {type(exc).__name__}: {exc}; sleeping {wait:.1f}s")
            time.sleep(wait)
    raise RuntimeError(f"{label} failed after {max_tries} attempts: {last_err}") from last_err


def _run_gaia_adql(adql: str, label: str, timeout: int = 90) -> pd.DataFrame:
    """Execute a synchronous ADQL query against ESA Gaia TAP with retry protection."""
    def _post() -> pd.DataFrame:
        """Perform one HTTP POST request to ESA Gaia TAP and validate CSV output."""
        r = requests.post(
            ESA_GAIA_TAP_URL,
            data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
            timeout=timeout,
        )
        r.raise_for_status()
        txt = r.text
        if txt.lstrip().startswith("<"):
            raise RuntimeError(f"ESA Gaia TAP error: {txt[:300]}")
        if not txt.strip():
            raise RuntimeError("Empty response from ESA Gaia TAP")
        return pd.read_csv(io.StringIO(txt), dtype={"source_id": "Int64"})

    df = _retry(_post, label, max_tries=5, base_delay=3.0)
    assert isinstance(df, pd.DataFrame)
    return df


def _parse_vizier_tsv(text: str) -> pd.DataFrame:
    """Parse a VizieR asu-tsv response (stripping `#` comments, unit row, and dash separator)."""
    lines = [l for l in text.splitlines() if l and not l.startswith("#")]
    if len(lines) < 3:
        return pd.DataFrame()
    hdr = lines[0].split("\t")
    ncols = len(hdr)
    rows = [l.split("\t") for l in lines[3:]]
    rows = [r + [""] * (ncols - len(r)) if len(r) < ncols else r[:ncols] for r in rows]
    return pd.DataFrame(rows, columns=hdr)


def _classify_vsx_cv_group(vsx_type: str, is_gaia_auto: bool) -> str:
    """Map a VSX variable type string into VSX_KNOWN_CV, VSX_KNOWN_NON_CV, or VSX_OTHER_OR_GAIA_AUTO."""
    if is_gaia_auto:
        return "VSX_OTHER_OR_GAIA_AUTO"
    t = str(vsx_type or "").upper().strip()
    if not t:
        return "VSX_OTHER_OR_GAIA_AUTO"
    parts = [p for p in re.split(r"[^A-Z0-9]+", t) if p]
    if any(p.startswith(tok) for p in parts for tok in _VSX_CV_TOKENS if tok not in ("L",)):
        # Guard against e.g. 'ELL' matching nothing; CV tokens take priority on hybrid tags like 'UG+E'
        return "VSX_KNOWN_CV"
    if any(p == tok or (len(tok) >= 2 and p.startswith(tok)) for p in parts for tok in _VSX_NON_CV_TOKENS):
        return "VSX_KNOWN_NON_CV"
    return "VSX_OTHER_OR_GAIA_AUTO"


def step1_fetch_gaia_cvs(force: bool = False) -> pd.DataFrame:
    """Fetch and cache all 437 nearby Gaia DR3 ML CV candidates with Holl+23 scan-angle flags."""
    out_path = RAW_DIR / "gaia_cv_500pc_437.csv"
    if out_path.exists() and not force:
        df = pd.read_csv(out_path, dtype={"source_id": "Int64"})
        assert len(df) == 437, f"Expected 437 CV rows, got {len(df)}"
        print(f"[1/6] Using cached Gaia DR3 nearby CVs ({len(df)} rows): {out_path}")
        return df

    print("[1/6] Querying ESA Gaia DR3 TAP for nearby CV candidates (d <= 500 pc, dec > -28, G >= 13)...")
    adql = """
    SELECT v.source_id, v.best_class_score,
           g.ra, g.dec, g.l, g.b,
           g.parallax, g.parallax_error, g.parallax_over_error,
           g.pmra, g.pmra_error, g.pmdec, g.pmdec_error,
           g.ruwe, g.astrometric_excess_noise, g.astrometric_excess_noise_sig,
           g.ipd_frac_multi_peak, g.non_single_star,
           g.phot_g_mean_mag, g.phot_bp_mean_mag, g.phot_rp_mean_mag,
           g.bp_rp, g.g_rp, g.phot_bp_rp_excess_factor,
           g.in_qso_candidates, g.in_galaxy_candidates,
           s.std_dev_mag_g_fov, s.range_mag_g_fov, s.num_selected_g_fov, s.median_mag_g_fov,
           sp.spearman_corr_ipd_g_fov, sp.scan_angle_model_ampl_sig_g_fov
    FROM gaiadr3.vari_classifier_result v
    JOIN gaiadr3.gaia_source g ON g.source_id = v.source_id
    LEFT JOIN gaiadr3.vari_summary s ON s.source_id = v.source_id
    LEFT JOIN gaiadr3.vari_spurious_signals sp ON sp.source_id = v.source_id
    WHERE v.best_class_name = 'CV'
      AND g.dec > -28.0
      AND g.phot_g_mean_mag >= 13.0
      AND g.parallax >= 2.0
      AND g.parallax_over_error >= 5.0
    """.strip()
    df = _run_gaia_adql(adql, "Gaia DR3 nearby CVs")
    assert len(df) == 437, f"Expected 437 rows, got {len(df)}"
    df["source_id"] = df["source_id"].astype("Int64")
    df = df.sort_values("source_id").reset_index(drop=True)
    ra2000, dec2000 = propagate_ra_dec(
        df["ra"], df["dec"], df["pmra"], df["pmdec"], GAIA_DR3_EPOCH_MJD, J2000_EPOCH_MJD
    )
    df["ra_j2000"] = ra2000
    df["dec_j2000"] = dec2000
    df.to_csv(out_path, index=False)
    print(f"  Saved {len(df)} Gaia DR3 nearby CVs -> {out_path}")
    return df


def step2_fetch_gaia_neighbors(df: pd.DataFrame, force: bool = False) -> pd.DataFrame:
    """Count close Gaia DR3 neighbors (<= 2.5\", <= 6.5\", <= 10\") around all 437 CV candidates."""
    out_path = RAW_DIR / "gaia_neighbors_10arcsec.csv"
    if out_path.exists() and not force:
        nb = pd.read_csv(out_path, dtype={"source_id": "Int64"})
        print(f"[2/6] Using cached Gaia neighbor counts ({len(nb)} rows): {out_path}")
        return nb

    print(f"[2/6] Querying ESA Gaia DR3 TAP for close neighbors (<=10\") around {len(df)} targets...")
    rad_deg = CONE_RADIUS_GAIA_ARCSEC / 3600.0
    batch_size = 35
    cones = []
    for start in range(0, len(df), batch_size):
        chunk = df.iloc[start : start + batch_size]
        conds = " OR ".join(
            f"1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {float(r['ra']):.6f}, {float(r['dec']):.6f}, {rad_deg:.6f}))"
            for _, r in chunk.iterrows()
        )
        dfb = _run_gaia_adql(f"SELECT {GAIA_NB_COLS} FROM gaiadr3.gaia_source WHERE {conds}", f"Gaia NB batch {start//batch_size+1}")
        if not dfb.empty:
            cones.append(dfb)
        if ((start // batch_size) + 1) % 5 == 0 or (start + batch_size) >= len(df):
            print(f"  Gaia NB progress: {min(start+batch_size, len(df))}/{len(df)}")

    all_c = pd.concat(cones, ignore_index=True).drop_duplicates(subset=["source_id"]).reset_index(drop=True)
    all_ra = all_c["ra"].to_numpy(dtype=np.float64)
    all_dec = all_c["dec"].to_numpy(dtype=np.float64)
    all_sid = all_c["source_id"].astype("int64").to_numpy()
    all_g = pd.to_numeric(all_c["phot_g_mean_mag"], errors="coerce").to_numpy(dtype=np.float64)

    rows = []
    for _, r in df.iterrows():
        sid0 = int(r["source_id"])
        seps = angular_separation_arcsec(float(r["ra"]), float(r["dec"]), all_ra, all_dec)
        other = (all_sid != sid0) & (seps <= CONE_RADIUS_GAIA_ARCSEC)
        n25 = int(np.sum(other & (seps <= 2.5)))
        n65 = int(np.sum(other & (seps <= 6.5)))
        if np.any(other):
            o_idx = np.nonzero(other)[0]
            bi = o_idx[int(np.argmin(seps[o_idx]))]
            near_sep, near_g = float(seps[bi]), float(all_g[bi])
        else:
            near_sep = near_g = np.nan
        rows.append({
            "source_id": sid0,
            "n_gaia_nb_2p5": n25,
            "n_gaia_nb_6p5": n65,
            "nearest_gaia_nb_sep": near_sep,
            "nearest_gaia_nb_g": near_g,
        })
    out_df = pd.DataFrame(rows)
    out_df["source_id"] = out_df["source_id"].astype("Int64")
    out_df.to_csv(out_path, index=False)
    print(f"  Saved Gaia neighbors ({len(out_df)} rows, nb<=2.5\"={int((out_df['n_gaia_nb_2p5']>=1).sum())})")
    return out_df


def _fetch_vizier_chunk(
    idx: int,
    chunk: pd.DataFrame,
    cache_path: Path,
    source: str,
    out_cols: str,
    radius_arcsec: float,
    match_max_arcsec: float,
    parser_fn: Callable[[int, pd.DataFrame, float], dict],
    extra_params: dict[str, str] | None = None,
) -> tuple[int, int]:
    """Query one Harvard VizieR table for a 25-star chunk at J2000 coords and atomically cache CSV."""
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
        if extra_params:
            params.update(extra_params)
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
    extra_params: dict[str, str] | None = None,
    force: bool = False,
) -> pd.DataFrame:
    """Orchestrate parallel chunked Harvard VizieR cross-matching with resume-safe CSV caching."""
    cache_dir.mkdir(parents=True, exist_ok=True)
    if out_path.exists() and not force:
        res = pd.read_csv(out_path, dtype={"source_id": "Int64"})
        print(f"  Using cached {label} ({len(res)} rows): {out_path}")
        return res

    print(f"  Cross-matching {len(df)} targets against {label} ({source}, Harvard VizieR)...")
    chunk_size = 25
    chunks = [df.iloc[i : i + chunk_size] for i in range(0, len(df), chunk_size)]
    todo = [(i, ch, cache_dir / f"chunk_{i:03d}.csv") for i, ch in enumerate(chunks) if force or not (cache_dir / f"chunk_{i:03d}.csv").exists()]
    if todo:
        t0 = time.time()
        done = 0
        with ThreadPoolExecutor(max_workers=4) as pool:
            futs = [
                pool.submit(_fetch_vizier_chunk, i, ch, p, source, out_cols, radius_arcsec, match_max_arcsec, parser_fn, extra_params)
                for i, ch, p in todo
            ]
            for fut in as_completed(futs):
                fut.result()
                done += 1
                if done % 6 == 0 or done == len(todo):
                    print(f"    {label} progress: {done}/{len(todo)} chunks ({time.time()-t0:.1f}s)")
    out_df = pd.concat([pd.read_csv(cache_dir / f"chunk_{i:03d}.csv", dtype={"source_id": "Int64"}) for i in range(len(chunks))], ignore_index=True)
    out_df.to_csv(out_path, index=False)
    return out_df


def _parse_vsx_row(sid: int, row_df: pd.DataFrame, sep: float) -> dict:
    """Format one matched AAVSO VSX row into standardized Color #6 columns."""
    if row_df.empty:
        return {"source_id": sid, "in_vsx": False, "vsx_sep_arcsec": sep, "vsx_name": "", "vsx_type": "", "vsx_period_d": np.nan, "vsx_is_gaia_auto": False, "vsx_cv_group": "NOT_IN_VSX"}
    br = row_df.iloc[0]
    vname = str(br.get("Name", "")).strip()
    vtype = str(br.get("Type", "")).strip()
    is_auto = vname.startswith("Gaia DR3 ") or vname.startswith("Gaia EDR3 ")
    return {
        "source_id": sid,
        "in_vsx": True,
        "vsx_sep_arcsec": sep,
        "vsx_name": vname,
        "vsx_type": vtype,
        "vsx_period_d": pd.to_numeric(br.get("Period", np.nan), errors="coerce"),
        "vsx_is_gaia_auto": bool(is_auto),
        "vsx_cv_group": _classify_vsx_cv_group(vtype, is_auto),
    }


def _parse_rk_row(sid: int, row_df: pd.DataFrame, sep: float) -> dict:
    """Format one matched Ritter & Kolb (B/cb/cbdata) row into standardized Color #6 columns."""
    if row_df.empty:
        return {"source_id": sid, "in_rkcat": False, "rk_sep_arcsec": sep, "rk_name": "", "rk_type1": "", "rk_type2": "", "rk_orb_per_d": np.nan}
    br = row_df.iloc[0]
    return {
        "source_id": sid,
        "in_rkcat": True,
        "rk_sep_arcsec": sep,
        "rk_name": str(br.get("Name", "")).strip(),
        "rk_type1": str(br.get("Type1", "")).strip(),
        "rk_type2": str(br.get("Type2", "")).strip(),
        "rk_orb_per_d": pd.to_numeric(br.get("Orb.Per", np.nan), errors="coerce"),
    }


def _parse_galex_row(sid: int, row_df: pd.DataFrame, sep: float) -> dict:
    """Format one matched GALEX AIS UV row into standardized Color #6 columns."""
    if row_df.empty:
        return {"source_id": sid, "in_galex": False, "galex_sep_arcsec": sep, "galex_fuv": np.nan, "galex_fuv_err": np.nan, "galex_nuv": np.nan, "galex_nuv_err": np.nan}
    br = row_df.iloc[0]
    return {
        "source_id": sid,
        "in_galex": True,
        "galex_sep_arcsec": sep,
        "galex_fuv": pd.to_numeric(br.get("FUVmag", np.nan), errors="coerce"),
        "galex_fuv_err": pd.to_numeric(br.get("e_FUVmag", np.nan), errors="coerce"),
        "galex_nuv": pd.to_numeric(br.get("NUVmag", np.nan), errors="coerce"),
        "galex_nuv_err": pd.to_numeric(br.get("e_NUVmag", np.nan), errors="coerce"),
    }


def _load_bricks() -> pd.DataFrame:
    """Load `survey-bricks.fits.gz`, copying from Color #4 cache if present else downloading from NERSC."""
    bpath = RAW_DIR / "survey-bricks.fits.gz"
    if not bpath.exists():
        if C4_BRICKS_COPY.exists():
            shutil.copy2(C4_BRICKS_COPY, bpath)
        else:
            def _dl() -> bytes:
                """Download the Legacy Survey bricks index file from NERSC."""
                r = requests.get(SURVEY_BRICKS_URL, timeout=90)
                r.raise_for_status()
                return r.content
            data = _retry(_dl, "survey-bricks.fits.gz", max_tries=4, base_delay=3.0)
            assert isinstance(data, (bytes, bytearray))
            bpath.write_bytes(data)
    with fits.open(bpath) as hdul:
        d = hdul[1].data
        return pd.DataFrame({
            "brickname": [str(x).strip() for x in d["brickname"]],
            "ra1": np.asarray(d["ra1"], dtype=np.float64),
            "ra2": np.asarray(d["ra2"], dtype=np.float64),
            "dec1": np.asarray(d["dec1"], dtype=np.float64),
            "dec2": np.asarray(d["dec2"], dtype=np.float64),
        })


def _find_bricks(targets: pd.DataFrame, bricks: pd.DataFrame, margin_arcsec: float = 15.0) -> dict[str, list[tuple[int, float, float]]]:
    """Map each Legacy Survey brickname to targets lying within margin_arcsec of its boundary."""
    margin_dec = margin_arcsec / 3600.0
    b_ra1, b_ra2 = bricks["ra1"].to_numpy(), bricks["ra2"].to_numpy()
    b_dec1, b_dec2 = bricks["dec1"].to_numpy(), bricks["dec2"].to_numpy()
    b_names = bricks["brickname"].to_numpy()
    bmap: dict[str, list[tuple[int, float, float]]] = {}
    for _, r in targets.iterrows():
        ra0, dec0 = float(r["ra"]), float(r["dec"])
        margin_ra = margin_dec / max(0.1, float(np.cos(np.radians(dec0))))
        in_dec = (dec0 >= b_dec1 - margin_dec) & (dec0 <= b_dec2 + margin_dec)
        d1 = ((ra0 - b_ra1 + 180.0) % 360.0) - 180.0
        d2 = ((b_ra2 - ra0 + 180.0) % 360.0) - 180.0
        in_ra = (d1 >= -margin_ra) & (d2 >= -margin_ra)
        wrap = b_ra1 > b_ra2
        if np.any(wrap):
            in_ra = np.where(wrap, (ra0 >= b_ra1 - margin_ra) | (ra0 <= b_ra2 + margin_ra), in_ra)
        for bn in b_names[in_dec & in_ra]:
            bmap.setdefault(str(bn), []).append((int(r["source_id"]), ra0, dec0))
    return bmap


def _fetch_one_brick(brickname: str, tgt_list: list[tuple[int, float, float]], cache_path: Path) -> tuple[str, str, int]:
    """Download one Tractor FITS brick in memory, extract 15\" target cones, and cache only the CSV."""
    ra3 = brickname[:3]
    mean_dec = float(np.mean([t[2] for t in tgt_list]))
    if mean_dec < 32.375:
        candidates = [
            ("dr10_south", f"{NERSC_BASE}/dr10/south/tractor/{ra3}/tractor-{brickname}.fits"),
            ("dr9_south", f"{NERSC_BASE}/dr9/south/tractor/{ra3}/tractor-{brickname}.fits"),
            ("dr9_north", f"{NERSC_BASE}/dr9/north/tractor/{ra3}/tractor-{brickname}.fits"),
        ]
    else:
        candidates = [
            ("dr9_north", f"{NERSC_BASE}/dr9/north/tractor/{ra3}/tractor-{brickname}.fits"),
            ("dr10_south", f"{NERSC_BASE}/dr10/south/tractor/{ra3}/tractor-{brickname}.fits"),
            ("dr9_south", f"{NERSC_BASE}/dr9/south/tractor/{ra3}/tractor-{brickname}.fits"),
        ]
    session = requests.Session()
    for survey, url in candidates:
        for attempt in range(1, 4):
            try:
                r = session.get(url, timeout=60)
                if r.status_code == 404:
                    break
                if r.status_code in (500, 502, 503, 504):
                    raise RuntimeError(f"HTTP {r.status_code}")
                r.raise_for_status()
                with fits.open(io.BytesIO(r.content)) as hdul:
                    dat = hdul[1].data
                    ras = np.asarray(dat["ra"], dtype=np.float64)
                    decs = np.asarray(dat["dec"], dtype=np.float64)
                    col_map = {c.lower(): c for c in hdul[1].columns.names}
                    parts = []
                    for sid0, ra0, dec0 in tgt_list:
                        seps = angular_separation_arcsec(ra0, dec0, ras, decs)
                        m = seps <= CONE_RADIUS_LS_ARCSEC
                        if np.any(m):
                            idx = np.nonzero(m)[0]
                            rec: dict[str, object] = {
                                "source_id": [sid0] * len(idx),
                                "ls_survey": [survey] * len(idx),
                                "cone_sep_arcsec": seps[idx],
                            }
                            for cname in TRACTOR_COLS:
                                real_c = col_map.get(cname)
                                if real_c is None:
                                    rec[cname] = [np.nan] * len(idx)
                                else:
                                    arr = dat[real_c][idx]
                                    if arr.dtype.kind in ("S", "U"):
                                        rec[cname] = [
                                            x.decode("utf-8", errors="replace").strip()
                                            if isinstance(x, (bytes, bytearray))
                                            else str(x).strip()
                                            for x in arr
                                        ]
                                    else:
                                        rec[cname] = np.asarray(arr).astype(arr.dtype.newbyteorder("="), copy=False)
                            parts.append(pd.DataFrame(rec))
                    out_df = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame(
                        columns=["source_id", "ls_survey", "cone_sep_arcsec"] + TRACTOR_COLS
                    )
                    tmp = cache_path.with_suffix(".tmp")
                    out_df.to_csv(tmp, index=False)
                    tmp.replace(cache_path)
                    return brickname, survey, len(out_df)
            except Exception as exc:
                if attempt < 3:
                    time.sleep(2.0 * attempt)
                else:
                    raise RuntimeError(f"Brick {brickname} ({survey}) failed: {exc}") from exc
    sentinel = pd.DataFrame(columns=["source_id", "ls_survey", "cone_sep_arcsec"] + TRACTOR_COLS)
    sentinel.loc[0, "ls_survey"] = "NONE"
    sentinel.loc[0, "brickname"] = brickname
    tmp = cache_path.with_suffix(".tmp")
    sentinel.to_csv(tmp, index=False)
    tmp.replace(cache_path)
    return brickname, "NONE", 0


def step6_fetch_ls_tractor(df: pd.DataFrame, max_workers: int = 6, force: bool = False) -> pd.DataFrame:
    """Fetch DR10-South / DR9-North Tractor forced photometry cones from NERSC for all targets."""
    LS_CACHE_DIR.mkdir(parents=True, exist_ok=True)
    cones_path = RAW_DIR / "ls_tractor_cones.csv"
    if cones_path.exists() and not force:
        cones = pd.read_csv(cones_path, dtype={"source_id": "Int64", "ref_id": str, "brickname": str, "type": str})
        print(f"[6/6] Using cached LS Tractor cones ({len(cones)} rows): {cones_path}")
        return cones

    print("[6/6] Fetching DESI Legacy Survey DR10-South / DR9-North Tractor cones from NERSC...")
    bricks = _load_bricks()
    bmap = _find_bricks(df, bricks, margin_arcsec=CONE_RADIUS_LS_ARCSEC)
    unique_bricks = sorted(bmap.keys())
    todo = [bn for bn in unique_bricks if force or not (LS_CACHE_DIR / f"{bn}.csv").exists()]
    print(f"  Unique bricks: {len(unique_bricks)} (cached={len(unique_bricks)-len(todo)}, to fetch={len(todo)})")
    if todo:
        t0 = time.time()
        done = 0
        errors: list[str] = []
        with ThreadPoolExecutor(max_workers=max_workers) as pool:
            futs = [pool.submit(_fetch_one_brick, bn, bmap[bn], LS_CACHE_DIR / f"{bn}.csv") for bn in todo]
            for fut in as_completed(futs):
                try:
                    bn, survey, nrows = fut.result()
                    done += 1
                    if done % 50 == 0 or done == len(todo):
                        print(f"    LS progress: {done}/{len(todo)} ({time.time()-t0:.1f}s, last={bn}:{survey}:{nrows})")
                except Exception as exc:
                    errors.append(str(exc))
        if errors:
            print(f"  WARNING: {len(errors)} brick errors; first 3: {errors[:3]}")
            if len(errors) > max(5, int(0.05 * len(todo))):
                raise RuntimeError(f"Too many brick errors ({len(errors)}/{len(todo)})")

    frames = []
    for bn in unique_bricks:
        p = LS_CACHE_DIR / f"{bn}.csv"
        if p.exists():
            db = pd.read_csv(p, dtype={"source_id": "Int64", "ref_id": str, "brickname": str, "type": str})
            db = db[db["ls_survey"] != "NONE"]
            if not db.empty:
                frames.append(db)
    cones_df = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(
        columns=["source_id", "ls_survey", "cone_sep_arcsec"] + TRACTOR_COLS
    )
    cones_df.to_csv(cones_path, index=False)
    print(f"  Saved {len(cones_df)} LS Tractor cone rows -> {cones_path}")
    return cones_df


def _summarize_ls_target(sid: int, ra0: float, dec0: float, sub: pd.DataFrame) -> dict[str, object]:
    """Select the primary Tractor source, count neighbors <=2.5\"/6.5\", and convert g/r/z/W1/W2 mags."""
    if sub.empty:
        return {"source_id": sid, "has_ls": False, "ls_survey": "NONE"}
    sub = sub[sub["brick_primary"] == 1].copy()
    if sub.empty:
        return {"source_id": sid, "has_ls": False, "ls_survey": "NONE"}
    sub["sep_q"] = angular_separation_arcsec(ra0, dec0, sub["ra"], sub["dec"])
    sub = sub.sort_values("sep_q")
    ref_ids = pd.to_numeric(sub["ref_id"], errors="coerce")
    ref_m = sub[(ref_ids == sid) & (sub["sep_q"] <= 2.5)]
    if not ref_m.empty:
        tgt = ref_m.iloc[0]
    else:
        near = sub[sub["sep_q"] <= 2.5]
        if near.empty:
            return {"source_id": sid, "has_ls": False, "ls_survey": str(sub.iloc[0]["ls_survey"])}
        tgt = near.iloc[0]

    tgt_ra, tgt_dec = float(tgt["ra"]), float(tgt["dec"])
    tgt_brick, tgt_objid = str(tgt["brickname"]), int(tgt["objid"])
    sep_t = angular_separation_arcsec(tgt_ra, tgt_dec, sub["ra"], sub["dec"])
    is_same = ((sub["brickname"].astype(str) == tgt_brick) & (sub["objid"].astype(int) == tgt_objid)) | (sep_t < 0.25)
    others = sub[~is_same].copy()
    others["sep_tgt"] = sep_t[~is_same]
    n_ls_nb_2p5 = int((others["sep_tgt"] <= 2.5).sum()) if not others.empty else 0
    n_ls_nb_6p5 = int((others["sep_tgt"] <= 6.5).sum()) if not others.empty else 0

    g_ab, _, _ = nanomaggy_to_ab_mag(float(tgt["flux_g"]), float(tgt["flux_ivar_g"]))
    r_ab, _, _ = nanomaggy_to_ab_mag(float(tgt["flux_r"]), float(tgt["flux_ivar_r"]))
    z_ab, _, _ = nanomaggy_to_ab_mag(float(tgt["flux_z"]), float(tgt["flux_ivar_z"]))
    w1_v, _, _ = nanomaggy_to_vega_mag(float(tgt["flux_w1"]), float(tgt["flux_ivar_w1"]), "w1")
    w2_v, _, _ = nanomaggy_to_vega_mag(float(tgt["flux_w2"]), float(tgt["flux_ivar_w2"]), "w2")
    return {
        "source_id": sid,
        "has_ls": True,
        "ls_survey": str(tgt["ls_survey"]),
        "ls_type": str(tgt["type"]).strip().upper(),
        "ls_sep_arcsec": float(tgt["sep_q"]),
        "ls_g_ab": g_ab,
        "ls_r_ab": r_ab,
        "ls_z_ab": z_ab,
        "ls_w1_vega": w1_v,
        "ls_w2_vega": w2_v,
        "n_ls_nb_2p5": n_ls_nb_2p5,
        "n_ls_nb_6p5": n_ls_nb_6p5,
    }


def main() -> None:
    """Execute all Phase 1 steps and save `color6_cv_phase1.csv` and `phase1_summary.json`."""
    parser = argparse.ArgumentParser(description="Color #6 Phase 1 fetch & cross-match pipeline.")
    parser.add_argument("--force", action="store_true", help="Re-download all cached data.")
    args = parser.parse_args()

    RAW_DIR.mkdir(parents=True, exist_ok=True)
    PROC_DIR.mkdir(parents=True, exist_ok=True)

    df = step1_fetch_gaia_cvs(force=args.force)
    gnb = step2_fetch_gaia_neighbors(df, force=args.force)
    print("[3/6] Cross-matching AAVSO VSX...")
    vsx = _run_chunked_vizier(
        df, VSX_CACHE_DIR, RAW_DIR / "vsx_xmatch.csv",
        "AAVSO VSX", "B/vsx/vsx", "Name,RAJ2000,DEJ2000,Type,Period",
        5.0, 3.0, _parse_vsx_row, force=args.force,
    )
    print("[4/6] Cross-matching Ritter & Kolb (B/cb/cbdata)...")
    rk = _run_chunked_vizier(
        df, RK_CACHE_DIR, RAW_DIR / "rkcat_xmatch.csv",
        "Ritter & Kolb", "B/cb/cbdata", "Name,Type1,Type2,Orb.Per",
        8.0, 5.0, _parse_rk_row, extra_params={"-out.add": "_RAJ,_DEJ"}, force=args.force,
    )
    print("[5/6] Cross-matching GALEX AIS UV...")
    gx = _run_chunked_vizier(
        df, GX_CACHE_DIR, RAW_DIR / "galex_xmatch.csv",
        "GALEX AIS", "II/335/galex_ais", "RAJ2000,DEJ2000,FUVmag,e_FUVmag,NUVmag,e_NUVmag",
        5.0, 3.0, _parse_galex_row, force=args.force,
    )
    cones_df = step6_fetch_ls_tractor(df, max_workers=6, force=args.force)

    cones_by_sid = {int(s): g for s, g in cones_df.groupby("source_id")} if not cones_df.empty else {}
    ls_rows = [
        _summarize_ls_target(int(r["source_id"]), float(r["ra"]), float(r["dec"]), cones_by_sid.get(int(r["source_id"]), pd.DataFrame()))
        for _, r in df.iterrows()
    ]
    ls_df = pd.DataFrame(ls_rows)
    ls_df["source_id"] = ls_df["source_id"].astype("Int64")

    m = (
        df.merge(gnb, on="source_id", how="left")
        .merge(vsx, on="source_id", how="left")
        .merge(rk, on="source_id", how="left")
        .merge(gx, on="source_id", how="left")
        .merge(ls_df, on="source_id", how="left")
    )
    m["dist_pc"] = 1000.0 / m["parallax"].to_numpy(dtype=np.float64)
    m["m_g"] = gaia_abs_mag_g(m["phot_g_mean_mag"], m["parallax"])
    m["delta_mg"] = delta_mg_from_ms(m["m_g"], m["bp_rp"])
    m["c_star"] = riello_c_star(m["bp_rp"], m["phot_bp_rp_excess_factor"])
    m["v_tan_km_s"] = tangential_velocity_km_s(m["parallax"], m["pmra"], m["pmdec"])

    uv_rows = [
        compute_uv_excess(r.get("galex_nuv"), r.get("galex_fuv"), r.get("phot_g_mean_mag"), r.get("bp_rp"))
        for _, r in m.iterrows()
    ]
    m = pd.concat([m.reset_index(drop=True), pd.DataFrame(uv_rows)], axis=1)
    assert len(m) == 437 and m["source_id"].nunique() == 437

    out_csv = PROC_DIR / "color6_cv_phase1.csv"
    m.to_csv(out_csv, index=False)

    n_vsx = int(m["in_vsx"].fillna(False).sum())
    n_vsx_auto = int(m["vsx_is_gaia_auto"].fillna(False).sum())
    summary = {
        "n_total": int(len(m)),
        "in_vsx": n_vsx,
        "vsx_gaia_auto": n_vsx_auto,
        "vsx_gaia_auto_pct_of_vsx": round(100.0 * n_vsx_auto / max(1, n_vsx), 1),
        "vsx_cv_group_counts": m["vsx_cv_group"].fillna("NOT_IN_VSX").value_counts().to_dict(),
        "in_rkcat": int(m["in_rkcat"].fillna(False).sum()),
        "in_galex": int(m["in_galex"].fillna(False).sum()),
        "has_uv_excess": int(m["has_uv_excess"].fillna(False).sum()),
        "has_ls": int(m["has_ls"].fillna(False).sum()),
        "ls_survey_counts": m["ls_survey"].fillna("NONE").value_counts().to_dict(),
        "ls_type_counts": m["ls_type"].fillna("NONE").value_counts().to_dict(),
        "in_qso_candidates": int(m["in_qso_candidates"].fillna(False).sum()),
        "in_galaxy_candidates": int(m["in_galaxy_candidates"].fillna(False).sum()),
        "n_gaia_nb_2p5": int((m["n_gaia_nb_2p5"].fillna(0) >= 1).sum()),
    }
    sum_path = PROC_DIR / "phase1_summary.json"
    sum_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")

    print("\n=== COLOR #6 PHASE 1 SUMMARY (Gaia DR3 Nearby CVs, N=437) ===")
    print(json.dumps(summary, indent=2))
    print(f"Saved:\n  {out_csv}\n  {sum_path}")


if __name__ == "__main__":
    main()
