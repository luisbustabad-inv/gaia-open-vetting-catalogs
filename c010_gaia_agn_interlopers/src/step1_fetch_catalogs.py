"""Step 1 (Color #10): Fetch all 2,503 Gaia DR3 variable AGN interlopers and cross-matches.

Uses fast standard-SQL bounding-box batches (50 stars/batch, atomic chunk caching,
exact Vincenty matching in Python) against **NOIRLab Astro Data Lab TAP** plus parallel
**Harvard CfA VizieR** cone searches for AAVSO VSX and GALEX AIS:
1. Exact ``COUNT(*)``-verified parent sample (``2,279`` genuine finite ``>=3-sigma``
   rows from ``gaia_dr3.qso_candidates`` JOIN ``gaia_dr3.gaia_source``; explicitly
   filters out ``224`` 2-parameter Gaia rows returned by PostgreSQL's IEEE-754
   ``NaN >= 3.0 -> TRUE`` comparison trap).
2. DESI DR1 spectroscopy (``desi_dr1.zpix``, ``zcat_primary = 't'``, ``<= 2.0"``).
3. AllWISE mid-IR photometry (``allwise.source``, ``<= 2.0"``).
4. DESI Legacy Survey DR10-South (primary) + DR9-North (fallback) Tractor morphology (``<= 2.0"``).
5. Gaia DR3 optical neighbors & bright-star halos within ``30 arcsec``.
6. Harvard CfA VizieR: AAVSO VSX (``B/vsx/vsx``, ``<= 5.0"`` J2000) and
   GALEX AIS UV (``II/335/galex_ais``, ``<= 4.0"`` J2000).

Outputs:
- ``c010_gaia_agn_interlopers/data/processed/color10_phase1_catalog.csv``
- ``c010_gaia_agn_interlopers/data/processed/phase1_summary.json``

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import io
import json
import math
from pathlib import Path
import sys
import threading
import time
from typing import Any, Callable

import numpy as np
import pandas as pd
import requests

C10_DIR = Path(__file__).resolve().parents[1]
REPO_ROOT = C10_DIR.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from c010_gaia_agn_interlopers.src.agn_interloper_math import (
    GAIA_DR3_EPOCH_MJD,
    J2000_EPOCH_MJD,
    angular_separation_arcsec,
    classify_bright_halo_contamination,
    classify_vsx_source,
    classify_wise_ir_regime,
    compute_abs_mag_g,
    compute_pm_chi2_2d,
    compute_pm_snr,
    is_in_cv_wd_valley,
    propagate_ra_dec,
)

RAW_DIR = C10_DIR / "data" / "raw"
PROC_DIR = C10_DIR / "data" / "processed"
DATALAB_TAP_URL = "https://datalab.noirlab.edu/tap/sync"
HARVARD_VIZIER_URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"

_TLS = threading.local()

SAMPLE_WHERE = """
WHERE q.vari_best_class_name = 'AGN'
  AND (q.astrometric_selection_flag IS NULL OR q.astrometric_selection_flag = 0)
  AND g.dec > -28 AND g.phot_g_mean_mag >= 13.0
  AND g.pmra_error > 0 AND g.pmdec_error > 0
  AND g.pmra_error < 1e9 AND g.pmdec_error < 1e9
  AND (
    (g.parallax_over_error >= 3.0 AND g.parallax_over_error < 1e9)
    OR (g.pm < 1e9 AND (g.pm / SQRT(g.pmra_error*g.pmra_error + g.pmdec_error*g.pmdec_error)) >= 3.0)
  )
"""


def _get_session() -> requests.Session:
    """Return a thread-local persistent ``requests.Session``."""
    sess = getattr(_TLS, "session", None)
    if sess is None:
        sess = requests.Session()
        _TLS.session = sess
    return sess


def _datalab_query(adql: str, label: str, timeout: int = 90, retries: int = 6) -> pd.DataFrame:
    """Execute a synchronous ADQL query against NOIRLab Astro Data Lab TAP with retries."""
    sess = _get_session()
    last_err: Exception | None = None
    for attempt in range(1, retries + 1):
        try:
            resp = sess.post(
                DATALAB_TAP_URL,
                data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
                timeout=timeout,
            )
            if resp.status_code != 200:
                raise RuntimeError(f"HTTP {resp.status_code}: {resp.text[:200]}")
            txt = resp.text.strip()
            if txt.startswith("<?xml") and "ERROR" in txt:
                raise RuntimeError(f"TAP SQL error: {txt[:300]}")
            if not txt:
                return pd.DataFrame()
            return pd.read_csv(io.StringIO(txt), low_memory=False)
        except Exception as exc:
            last_err = exc
            wait = min(25, 3 * attempt)
            print(f"  [retry {attempt}/{retries}] {label}: {exc}; waiting {wait}s", flush=True)
            time.sleep(wait)
    raise RuntimeError(f"NOIRLab TAP failed for {label}: {last_err}") from last_err


def _build_box_clause(sub: pd.DataFrame, col_ra: str, col_dec: str, rad_arcsec: float, use_j2000: bool = False) -> str:
    """Build an RA-wrap-safe SQL bounding-box ``OR`` clause for a batch of stars."""
    r = rad_arcsec / 3600.0
    ra_col = "ra_j2000" if use_j2000 else "ra"
    dec_col = "dec_j2000" if use_j2000 else "dec"
    parts = []
    for _, row in sub.iterrows():
        ra0 = float(row[ra_col])
        dec0 = float(row[dec_col])
        dra = r / max(math.cos(math.radians(dec0)), 0.05)
        if ra0 - dra < 0.0 or ra0 + dra >= 360.0:
            parts.append(
                f"({col_dec} BETWEEN {dec0 - r:.6f} AND {dec0 + r:.6f} "
                f"AND ({col_ra} >= {(ra0 - dra) % 360.0:.6f} OR {col_ra} <= {(ra0 + dra) % 360.0:.6f}))"
            )
        else:
            parts.append(
                f"({col_ra} BETWEEN {ra0 - dra:.6f} AND {ra0 + dra:.6f} "
                f"AND {col_dec} BETWEEN {dec0 - r:.6f} AND {dec0 + r:.6f})"
            )
    return " OR ".join(parts)


def fetch_parent_sample(force: bool = False) -> pd.DataFrame:
    """Fetch exact COUNT(*)-verified Gaia DR3 variable AGN interloper parent sample."""
    cache_path = RAW_DIR / "gaia_agn_interlopers_parent.csv"
    if cache_path.exists() and not force:
        df = pd.read_csv(cache_path, low_memory=False)
        print(f"[cache] Parent sample: {len(df)} rows", flush=True)
        return df

    cnt_df = _datalab_query(
        f"""
        SELECT COUNT(*) AS n
        FROM gaia_dr3.qso_candidates q
        JOIN gaia_dr3.gaia_source g ON q.source_id = g.source_id
        {SAMPLE_WHERE}
        """,
        "parent COUNT(*)",
        timeout=120,
    )
    expected_n = int(cnt_df.iloc[0, 0])
    print(f"[1/6] Exact parent COUNT(*): {expected_n}", flush=True)

    adql = f"""
    SELECT
        g.source_id, g.ra, g.dec, g.l, g.b,
        g.parallax, g.parallax_error, g.parallax_over_error,
        g.pm, g.pmra, g.pmra_error, g.pmdec, g.pmdec_error,
        g.ruwe, g.phot_g_mean_mag, g.bp_rp,
        g.phot_bp_mean_mag, g.phot_rp_mean_mag,
        g.phot_bp_rp_excess_factor, g.astrometric_excess_noise_sig,
        g.ipd_frac_multi_peak, g.in_qso_candidates,
        q.vari_agn_membership_score, q.vari_best_class_score,
        q.fractional_variability_g, q.qso_variability, q.non_qso_variability,
        q.classlabel_dsc, q.classprob_dsc_combmod_quasar,
        q.redshift_qsoc, q.host_galaxy_detected,
        q.gaia_crf_source, q.astrometric_selection_flag
    FROM gaia_dr3.qso_candidates q
    JOIN gaia_dr3.gaia_source g ON q.source_id = g.source_id
    {SAMPLE_WHERE}
    """
    df = _datalab_query(adql, "parent fetch", timeout=180)
    assert len(df) == expected_n, f"Silent TAP truncation: fetched {len(df)} != expected {expected_n}"
    df = df.drop_duplicates(subset=["source_id"]).reset_index(drop=True)
    assert len(df) == expected_n, f"Duplicate source_ids after fetch: {len(df)} != {expected_n}"

    ra_j2000, dec_j2000 = propagate_ra_dec(
        df["ra"].to_numpy(dtype=np.float64),
        df["dec"].to_numpy(dtype=np.float64),
        df["pmra"].to_numpy(dtype=np.float64),
        df["pmdec"].to_numpy(dtype=np.float64),
        GAIA_DR3_EPOCH_MJD,
        J2000_EPOCH_MJD,
    )
    df["ra_j2000"] = ra_j2000
    df["dec_j2000"] = dec_j2000
    df["pm_snr"] = [
        compute_pm_snr(p, ea, ed)
        for p, ea, ed in zip(df["pm"], df["pmra_error"], df["pmdec_error"])
    ]
    df["abs_mag_g"] = [
        compute_abs_mag_g(gm, plx)
        for gm, plx in zip(df["phot_g_mean_mag"], df["parallax"])
    ]
    df["in_cv_wd_valley"] = [
        is_in_cv_wd_valley(mg, c) for mg, c in zip(df["abs_mag_g"], df["bp_rp"])
    ]
    tmp = cache_path.with_suffix(".tmp")
    df.to_csv(tmp, index=False)
    tmp.replace(cache_path)
    print(f"  Saved verified parent sample: {len(df)} rows", flush=True)
    return df


def _run_spatial_batches(
    df: pd.DataFrame,
    label: str,
    cache_path: Path,
    chunk_dir: Path,
    sql_builder: Callable[[pd.DataFrame], str],
    matcher: Callable[[pd.DataFrame, pd.DataFrame], list[dict[str, Any]]],
    batch_size: int = 50,
    max_workers: int = 4,
    force: bool = False,
) -> pd.DataFrame:
    """Execute parallel NOIRLab SQL bounding-box batches with per-batch atomic CSV caching."""
    if cache_path.exists() and not force:
        try:
            out = pd.read_csv(
                cache_path,
                dtype={"source_id": str, "desi_targetid": str, "ls_id": str},
                keep_default_na=False,
                na_values=["", "null", "NULL", "nan", "NaN"],
                low_memory=False,
            )
        except pd.errors.EmptyDataError:
            out = pd.DataFrame()
        print(f"[cache] {label}: {len(out)} rows", flush=True)
        return out

    chunk_dir.mkdir(parents=True, exist_ok=True)
    n_batches = math.ceil(len(df) / batch_size)
    parts: list[pd.DataFrame] = []
    todo_batches: list[int] = []
    for b in range(n_batches):
        cfile = chunk_dir / f"b_{b:03d}.csv"
        if cfile.exists() and not force:
            cdf = pd.read_csv(cfile, low_memory=False)
            if not cdf.empty:
                parts.append(cdf)
        else:
            todo_batches.append(b)

    def _do_batch(b_idx: int) -> pd.DataFrame:
        """Fetch and match one spatial batch and cache atomically."""
        sub = df.iloc[b_idx * batch_size : (b_idx + 1) * batch_size]
        dfb = _datalab_query(sql_builder(sub), f"{label} batch {b_idx + 1}/{n_batches}", timeout=90)
        rows = matcher(sub, dfb)
        cdf = pd.DataFrame(rows)
        cfile = chunk_dir / f"b_{b_idx:03d}.csv"
        tmp = cfile.with_suffix(".tmp")
        cdf.to_csv(tmp, index=False)
        tmp.replace(cfile)
        return cdf

    if todo_batches:
        done = 0
        with ThreadPoolExecutor(max_workers=max_workers) as ex:
            futs = {ex.submit(_do_batch, b): b for b in todo_batches}
            for fut in as_completed(futs):
                cdf = fut.result()
                if not cdf.empty:
                    parts.append(cdf)
                done += 1
                if done % 10 == 0 or done == len(todo_batches):
                    print(f"  {label}: {done}/{len(todo_batches)} new batches done", flush=True)

    out = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()
    if not out.empty and "source_id" in out.columns:
        out = out.drop_duplicates(subset=["source_id"]).reset_index(drop=True)
    tmp = cache_path.with_suffix(".tmp")
    out.to_csv(tmp, index=False)
    tmp.replace(cache_path)
    print(f"  {label} complete: {len(out)} matched rows", flush=True)
    return out


def _closest_matcher(
    sub: pd.DataFrame,
    dfb: pd.DataFrame,
    ra_col: str,
    dec_col: str,
    max_sep_arcsec: float,
    sep_col: str,
    keep_cols: dict[str, str],
) -> list[dict[str, Any]]:
    """Return closest catalog match within ``max_sep_arcsec`` for each target in ``sub``."""
    if dfb.empty:
        return []
    c_ra = pd.to_numeric(dfb[ra_col], errors="coerce").to_numpy(dtype=np.float64)
    c_dec = pd.to_numeric(dfb[dec_col], errors="coerce").to_numpy(dtype=np.float64)
    out: list[dict[str, Any]] = []
    for _, r in sub.iterrows():
        seps = angular_separation_arcsec(float(r["ra"]), float(r["dec"]), c_ra, c_dec)
        if not np.any(np.isfinite(seps)):
            continue
        bi = int(np.nanargmin(seps))
        bsep = float(seps[bi])
        if bsep <= max_sep_arcsec:
            m = dfb.iloc[bi]
            rec: dict[str, Any] = {"source_id": int(r["source_id"]), sep_col: bsep}
            for src_k, dst_k in keep_cols.items():
                rec[dst_k] = m.get(src_k)
            out.append(rec)
    return out


def fetch_desi_dr1(df: pd.DataFrame, force: bool = False) -> pd.DataFrame:
    """Fetch closest primary DESI DR1 spectrum (``<= 2.0"``) for all targets."""
    return _run_spatial_batches(
        df,
        "DESI DR1",
        RAW_DIR / "desi_dr1_matched.csv",
        RAW_DIR / "desi_chunks",
        lambda sub: (
            "SELECT targetid, spectype, subtype, z, zerr, zwarn, survey, program, "
            "mean_fiber_ra, mean_fiber_dec FROM desi_dr1.zpix "
            f"WHERE zcat_primary = 't' AND ({_build_box_clause(sub, 'mean_fiber_ra', 'mean_fiber_dec', 2.5)})"
        ),
        lambda sub, dfb: _closest_matcher(
            sub,
            dfb,
            "mean_fiber_ra",
            "mean_fiber_dec",
            2.0,
            "desi_sep_arcsec",
            {
                "targetid": "desi_targetid",
                "spectype": "desi_spectype",
                "subtype": "desi_subtype",
                "z": "desi_z",
                "zerr": "desi_zerr",
                "zwarn": "desi_zwarn",
                "survey": "desi_survey",
                "program": "desi_program",
            },
        ),
        force=force,
    )


def fetch_allwise(df: pd.DataFrame, force: bool = False) -> pd.DataFrame:
    """Fetch closest AllWISE mid-IR photometry (``<= 2.0"``) for all targets."""
    out = _run_spatial_batches(
        df,
        "AllWISE",
        RAW_DIR / "allwise_matched.csv",
        RAW_DIR / "allwise_chunks",
        lambda sub: (
            "SELECT ra, dec, w1mpro, w1sigmpro, w1snr, w2mpro, w2sigmpro, w2snr, "
            "w3mpro, w3sigmpro, w3snr, cc_flags, ext_flg FROM allwise.source "
            f"WHERE {_build_box_clause(sub, 'ra', 'dec', 2.5)}"
        ),
        lambda sub, dfb: _closest_matcher(
            sub,
            dfb,
            "ra",
            "dec",
            2.0,
            "wise_sep_arcsec",
            {
                "w1mpro": "w1mpro",
                "w1sigmpro": "w1sigmpro",
                "w1snr": "w1snr",
                "w2mpro": "w2mpro",
                "w2sigmpro": "w2sigmpro",
                "w2snr": "w2snr",
                "w3mpro": "w3mpro",
                "w3sigmpro": "w3sigmpro",
                "w3snr": "w3snr",
                "cc_flags": "wise_cc_flags",
                "ext_flg": "wise_ext_flg",
            },
        ),
        force=force,
    )
    if not out.empty:
        out["w1_w2"] = pd.to_numeric(out["w1mpro"], errors="coerce") - pd.to_numeric(out["w2mpro"], errors="coerce")
        out["wise_regime"] = [
            classify_wise_ir_regime(w1, w2, s1, s2)
            for w1, w2, s1, s2 in zip(out["w1mpro"], out["w2mpro"], out["w1snr"], out["w2snr"])
        ]
    return out


def fetch_legacy_survey(df: pd.DataFrame, force: bool = False) -> pd.DataFrame:
    """Fetch DESI Legacy Survey DR10-South (primary) and DR9-North (fallback) Tractor morphology."""
    cols_map = {
        "ls_id": "ls_id",
        "type": "ls_type",
        "fracflux_r": "ls_fracflux_r",
        "flux_g": "ls_flux_g",
        "flux_r": "ls_flux_r",
        "flux_z": "ls_flux_z",
        "snr_g": "ls_snr_g",
        "snr_r": "ls_snr_r",
    }
    dr10 = _run_spatial_batches(
        df,
        "LS DR10",
        RAW_DIR / "ls_dr10_matched.csv",
        RAW_DIR / "ls10_chunks",
        lambda sub: (
            "SELECT ls_id, type, ra, dec, fracflux_r, flux_g, flux_r, flux_z, snr_g, snr_r "
            f"FROM ls_dr10.tractor WHERE {_build_box_clause(sub, 'ra', 'dec', 2.5)}"
        ),
        lambda sub, dfb: _closest_matcher(sub, dfb, "ra", "dec", 2.0, "ls_sep_arcsec", cols_map),
        force=force,
    )
    matched_ids: set[int] = set()
    if not dr10.empty:
        dr10["ls_survey"] = "DR10"
        matched_ids = set(dr10["source_id"].astype(int).tolist())

    rem_df = df[~df["source_id"].astype(int).isin(matched_ids)].reset_index(drop=True)
    dr9 = (
        _run_spatial_batches(
            rem_df,
            "LS DR9",
            RAW_DIR / "ls_dr9_matched.csv",
            RAW_DIR / "ls9_chunks",
            lambda sub: (
                "SELECT ls_id, type, ra, dec, fracflux_r, flux_g, flux_r, flux_z, snr_g, snr_r "
                f"FROM ls_dr9.tractor WHERE {_build_box_clause(sub, 'ra', 'dec', 2.5)}"
            ),
            lambda sub, dfb: _closest_matcher(sub, dfb, "ra", "dec", 2.0, "ls_sep_arcsec", cols_map),
            force=force,
        )
        if not rem_df.empty
        else pd.DataFrame()
    )
    if not dr9.empty:
        dr9["ls_survey"] = "DR9"
    parts = [p for p in (dr10, dr9) if not p.empty]
    return pd.concat(parts, ignore_index=True) if parts else pd.DataFrame(columns=["source_id"])


def fetch_gaia_neighbors_30arc(df: pd.DataFrame, force: bool = False) -> pd.DataFrame:
    """Query Gaia DR3 optical neighbors and bright-star halos within ``30 arcsec``."""
    reason_rank = {
        "CLEAN": 0,
        "BRIGHT_STAR_HALO_GLARE_30ARC": 1,
        "GAIA_WING_BLEND_6ARC": 2,
        "GAIA_NEIGHBOR_BLEND_2P5ARC": 3,
    }

    def _match_halos(sub: pd.DataFrame, dfb: pd.DataFrame) -> list[dict[str, Any]]:
        """Evaluate worst-case PSF blend or Sirius-like halo for each target in ``sub``."""
        nb_ra = pd.to_numeric(dfb["ra"], errors="coerce").to_numpy(dtype=np.float64) if not dfb.empty else np.array([])
        nb_dec = pd.to_numeric(dfb["dec"], errors="coerce").to_numpy(dtype=np.float64) if not dfb.empty else np.array([])
        nb_sid = pd.to_numeric(dfb["source_id"], errors="coerce").fillna(-1).to_numpy(dtype=np.int64) if not dfb.empty else np.array([], dtype=np.int64)
        nb_g = pd.to_numeric(dfb["phot_g_mean_mag"], errors="coerce").to_numpy(dtype=np.float64) if not dfb.empty else np.array([])
        nb_plx = pd.to_numeric(dfb["parallax"], errors="coerce").to_numpy(dtype=np.float64) if not dfb.empty else np.array([])
        nb_plxe = pd.to_numeric(dfb["parallax_error"], errors="coerce").to_numpy(dtype=np.float64) if not dfb.empty else np.array([])

        rows = []
        for _, r in sub.iterrows():
            sid0 = int(r["source_id"])
            g0 = float(r["phot_g_mean_mag"])
            plx0 = float(r["parallax"]) if pd.notna(r["parallax"]) else math.nan
            plxe0 = float(r["parallax_error"]) if pd.notna(r["parallax_error"]) else math.nan
            worst_reason = "CLEAN"
            worst_sep = math.nan
            worst_g = math.nan
            worst_plx_match = False
            n_nb_2p5 = 0
            n_nb_30 = 0
            if len(nb_sid) > 0:
                seps = angular_separation_arcsec(float(r["ra"]), float(r["dec"]), nb_ra, nb_dec)
                other = (nb_sid != sid0) & np.isfinite(seps) & (seps <= 30.0)
                n_nb_2p5 = int(np.sum(other & (seps <= 2.5)))
                n_nb_30 = int(np.sum(other))
                for idx in np.flatnonzero(other):
                    rsn = classify_bright_halo_contamination(g0, float(seps[idx]), float(nb_g[idx]))
                    if reason_rank[rsn] > reason_rank[worst_reason] or (
                        rsn == worst_reason and rsn != "CLEAN" and (not math.isfinite(worst_sep) or seps[idx] < worst_sep)
                    ):
                        worst_reason = rsn
                        worst_sep = float(seps[idx])
                        worst_g = float(nb_g[idx])
                        if math.isfinite(plx0) and math.isfinite(plxe0) and math.isfinite(nb_plx[idx]) and math.isfinite(nb_plxe[idx]):
                            err_comb = math.hypot(plxe0, float(nb_plxe[idx]))
                            worst_plx_match = bool(err_comb > 0 and abs(plx0 - float(nb_plx[idx])) <= 3.0 * err_comb)
                        else:
                            worst_plx_match = False
            rows.append(
                {
                    "source_id": sid0,
                    "n_gaia_nb_2p5": n_nb_2p5,
                    "n_gaia_nb_30": n_nb_30,
                    "halo_reason": worst_reason,
                    "halo_nb_sep_arcsec": worst_sep,
                    "halo_nb_gmag": worst_g,
                    "halo_nb_plx_match": worst_plx_match,
                }
            )
        return rows

    return _run_spatial_batches(
        df,
        "Gaia NB <=30\"",
        RAW_DIR / "gaia_neighbors_30arc.csv",
        RAW_DIR / "nb_chunks",
        lambda sub: (
            "SELECT source_id, ra, dec, phot_g_mean_mag, parallax, parallax_error "
            f"FROM gaia_dr3.gaia_source WHERE {_build_box_clause(sub, 'ra', 'dec', 32.0)}"
        ),
        _match_halos,
        batch_size=50,
        max_workers=4,
        force=force,
    )


def _parse_vizier_tsv(text: str) -> pd.DataFrame:
    """Parse a Harvard VizieR ``asu-tsv`` response into a clean pandas DataFrame."""
    data_lines = [ln for ln in text.splitlines() if ln.strip() and not ln.startswith("#")]
    if len(data_lines) < 3:
        return pd.DataFrame()
    header = [c.strip() for c in data_lines[0].split("\t")]
    body = [ln.split("\t") for ln in data_lines[2:] if not ln.startswith("-")]
    if not body:
        return pd.DataFrame()
    return pd.DataFrame([row[: len(header)] + [""] * max(0, len(header) - len(row)) for row in body], columns=header)


def _fetch_harvard_vizier_table(
    df: pd.DataFrame,
    source: str,
    out_cols: str,
    radius_arcsec: float,
    match_max_arcsec: float,
    cache_path: Path,
    label: str,
    row_parser: Callable[[int, pd.DataFrame, float], dict[str, Any]],
    max_workers: int = 8,
    force: bool = False,
) -> pd.DataFrame:
    """Parallel Harvard CfA VizieR cone searches with per-chunk atomic CSV caching."""
    if cache_path.exists() and not force:
        try:
            out = pd.read_csv(
                cache_path,
                dtype={"source_id": str, "desi_targetid": str, "ls_id": str},
                keep_default_na=False,
                na_values=["", "null", "NULL", "nan", "NaN"],
                low_memory=False,
            )
        except pd.errors.EmptyDataError:
            out = pd.DataFrame()
        print(f"[cache] {label}: {len(out)} rows", flush=True)
        return out

    chunk_dir = RAW_DIR / f"viz_{cache_path.stem}"
    chunk_dir.mkdir(parents=True, exist_ok=True)
    chunk_size = 50
    n_chunks = math.ceil(len(df) / chunk_size)
    parts: list[pd.DataFrame] = []
    todo: list[int] = []
    for i in range(n_chunks):
        cf = chunk_dir / f"c_{i:03d}.csv"
        if cf.exists() and not force:
            parts.append(pd.read_csv(cf, low_memory=False))
        else:
            todo.append(i)

    def _do_chunk(ci: int) -> pd.DataFrame:
        """Query one chunk of J2000 coordinates against Harvard VizieR."""
        sess = _get_session()
        sub = df.iloc[ci * chunk_size : (ci + 1) * chunk_size]
        rows: list[dict[str, Any]] = []
        for _, r in sub.iterrows():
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
            for attempt in range(1, 5):
                try:
                    resp = sess.get(HARVARD_VIZIER_URL, params=params, timeout=25)
                    resp.raise_for_status()
                    df_v = _parse_vizier_tsv(resp.text)
                    break
                except Exception:
                    if attempt < 4:
                        time.sleep(1.5 * attempt)
            if df_v.empty:
                rows.append(row_parser(sid, pd.DataFrame(), math.nan))
                continue
            ra_c = "_RAJ2000" if "_RAJ2000" in df_v.columns else "RAJ2000"
            dec_c = "_DEJ2000" if "_DEJ2000" in df_v.columns else "DEJ2000"
            c_ra = pd.to_numeric(df_v[ra_c], errors="coerce").to_numpy(dtype=np.float64)
            c_dec = pd.to_numeric(df_v[dec_c], errors="coerce").to_numpy(dtype=np.float64)
            seps = angular_separation_arcsec(ra0, dec0, c_ra, c_dec)
            if not np.any(np.isfinite(seps)):
                rows.append(row_parser(sid, pd.DataFrame(), math.nan))
                continue
            bi = int(np.nanargmin(seps))
            bsep = float(seps[bi])
            if bsep <= match_max_arcsec:
                rows.append(row_parser(sid, df_v.iloc[[bi]], bsep))
            else:
                rows.append(row_parser(sid, pd.DataFrame(), math.nan))
        cdf = pd.DataFrame(rows)
        cf = chunk_dir / f"c_{ci:03d}.csv"
        tmp = cf.with_suffix(".tmp")
        cdf.to_csv(tmp, index=False)
        tmp.replace(cf)
        return cdf

    if todo:
        done = 0
        with ThreadPoolExecutor(max_workers=max_workers) as ex:
            futs = {ex.submit(_do_chunk, ci): ci for ci in todo}
            for fut in as_completed(futs):
                parts.append(fut.result())
                done += 1
                if done % 10 == 0 or done == len(todo):
                    print(f"  {label}: {done}/{len(todo)} chunks done", flush=True)

    out = pd.concat(parts, ignore_index=True).drop_duplicates(subset=["source_id"]).reset_index(drop=True)
    tmp = cache_path.with_suffix(".tmp")
    out.to_csv(tmp, index=False)
    tmp.replace(cache_path)
    return out


def _parse_vsx_row(sid: int, hit: pd.DataFrame, sep: float) -> dict[str, Any]:
    """Convert one AAVSO VSX hit row into standardized output fields."""
    if hit.empty:
        return {"source_id": sid, "vsx_sep_arcsec": math.nan, "vsx_name": "", "vsx_type": "", "vsx_period_d": math.nan}
    m = hit.iloc[0]
    p_val = pd.to_numeric(m.get("Period"), errors="coerce")
    return {
        "source_id": sid,
        "vsx_sep_arcsec": sep,
        "vsx_name": str(m.get("Name", "") or "").strip(),
        "vsx_type": str(m.get("Type", "") or "").strip(),
        "vsx_period_d": float(p_val) if pd.notna(p_val) else math.nan,
    }


def _parse_galex_row(sid: int, hit: pd.DataFrame, sep: float) -> dict[str, Any]:
    """Convert one GALEX AIS hit row into standardized output fields."""
    if hit.empty:
        return {"source_id": sid, "galex_sep_arcsec": math.nan, "galex_nuv": math.nan, "galex_fuv": math.nan}
    m = hit.iloc[0]
    nuv = pd.to_numeric(m.get("NUVmag"), errors="coerce")
    fuv = pd.to_numeric(m.get("FUVmag"), errors="coerce")
    return {
        "source_id": sid,
        "galex_sep_arcsec": sep,
        "galex_nuv": float(nuv) if pd.notna(nuv) else math.nan,
        "galex_fuv": float(fuv) if pd.notna(fuv) else math.nan,
    }


def main() -> None:
    """Execute Color #10 Phase 1 catalog retrieval, cross-matching, and summary export."""
    parser = argparse.ArgumentParser(description="Color #10 Phase 1 multi-survey catalog fetch.")
    parser.add_argument("--force", action="store_true", help="Ignore local caches and re-query.")
    args = parser.parse_args()

    RAW_DIR.mkdir(parents=True, exist_ok=True)
    PROC_DIR.mkdir(parents=True, exist_ok=True)

    df = fetch_parent_sample(force=args.force)

    print("[2/6] Fetching DESI DR1 spectroscopic truth (NOIRLab SQL boxes)...", flush=True)
    desi = fetch_desi_dr1(df, force=args.force)
    print("[3/6] Fetching AllWISE mid-IR photometry (NOIRLab SQL boxes)...", flush=True)
    wise = fetch_allwise(df, force=args.force)
    print("[4/6] Fetching DESI Legacy Survey DR10 + DR9 morphology...", flush=True)
    ls = fetch_legacy_survey(df, force=args.force)
    print("[5/6] Fetching Gaia DR3 <=30\" neighbors and bright-star halos...", flush=True)
    nbs = fetch_gaia_neighbors_30arc(df, force=args.force)
    print("[6/6] Harvard CfA VizieR: AAVSO VSX and GALEX AIS...", flush=True)
    vsx = _fetch_harvard_vizier_table(
        df, "B/vsx/vsx", "_RAJ2000,_DEJ2000,Name,Type,Period", 6.0, 5.0,
        RAW_DIR / "vsx_matched.csv", "AAVSO VSX", _parse_vsx_row, max_workers=8, force=args.force,
    )
    gal = _fetch_harvard_vizier_table(
        df, "II/335/galex_ais", "_RAJ2000,_DEJ2000,FUVmag,NUVmag", 5.0, 4.0,
        RAW_DIR / "galex_matched.csv", "GALEX AIS", _parse_galex_row, max_workers=8, force=args.force,
    )

    merged = df.copy()
    merged["source_id"] = merged["source_id"].astype("int64")
    n_raw_tap = int(len(merged))
    # Explicit finite-astrometry guard against PostgreSQL IEEE-754 `NaN >= 3.0 -> TRUE` rows.
    plx_num = pd.to_numeric(merged["parallax_over_error"], errors="coerce")
    pm_num = pd.to_numeric(merged["pm_snr"], errors="coerce")
    finite_mask = (np.isfinite(plx_num) & (plx_num >= 3.0)) | (np.isfinite(pm_num) & (pm_num >= 3.0))
    n_nan_dropped = int((~finite_mask).sum())
    merged = merged.loc[finite_mask].reset_index(drop=True)
    print(f"[guard] Finite >=3-sigma astrometry filter: kept {len(merged)}/{n_raw_tap} (dropped {n_nan_dropped} PostgreSQL NaN rows)", flush=True)

    for sub in (desi, wise, ls, nbs, vsx, gal):
        if not sub.empty and "source_id" in sub.columns:
            sc = sub.copy()
            sc["source_id"] = sc["source_id"].astype(str).str.strip().astype("int64")
            for id_c in ("desi_targetid", "ls_id"):
                if id_c in sc.columns:
                    sc[id_c] = sc[id_c].apply(
                        lambda v: "" if pd.isna(v) else (str(v).strip()[:-2] if str(v).strip().endswith(".0") else str(v).strip())
                    )
            merged = merged.merge(sc, on="source_id", how="left")

    # Merge Gaia DR3 pmra_pmdec_corr if cached and compute 2D covariance-aware Q = mu^T C^-1 mu.
    pm_corr_path = RAW_DIR / "gaia_pm_corr_2279.csv"
    if pm_corr_path.exists():
        pm_corr_df = pd.read_csv(pm_corr_path, dtype={"source_id": str})
        pm_corr_df["source_id"] = pm_corr_df["source_id"].astype("int64")
        pm_corr_df = pm_corr_df[["source_id", "pmra_pmdec_corr"]].drop_duplicates(subset=["source_id"])
        if "pmra_pmdec_corr" in merged.columns:
            merged = merged.drop(columns=["pmra_pmdec_corr"])
        merged = merged.merge(pm_corr_df, on="source_id", how="left")
    if "pmra_pmdec_corr" in merged.columns:
        merged["pm_chi2_2d"] = [
            compute_pm_chi2_2d(ma, md, ea, ed, rho)
            for ma, md, ea, ed, rho in zip(
                merged["pmra"], merged["pmdec"], merged["pmra_error"], merged["pmdec_error"], merged["pmra_pmdec_corr"]
            )
        ]
        merged["passes_pm_chi2_3sig"] = merged["pm_chi2_2d"] >= 11.829

    for id_c in ("desi_targetid", "ls_id"):
        if id_c in merged.columns:
            merged[id_c] = merged[id_c].fillna("").astype(str).str.strip()
            bad_ids = [v for v in merged[id_c].tolist() if v and not v.isdigit()]
            assert not bad_ids, f"Non-integer IDs detected in {id_c}: {bad_ids[:5]}"

    prov_cls = [
        classify_vsx_source(n, t)
        for n, t in zip(merged.get("vsx_name", ""), merged.get("vsx_type", ""))
    ]
    merged["vsx_provenance"] = [p[0] for p in prov_cls]
    merged["vsx_class_group"] = [p[1] for p in prov_cls]
    merged["nuv_minus_g"] = pd.to_numeric(merged.get("galex_nuv"), errors="coerce") - pd.to_numeric(
        merged["phot_g_mean_mag"], errors="coerce"
    )
    merged["wise_regime"] = merged.get("wise_regime", pd.Series("NO_RELIABLE_WISE", index=merged.index)).fillna(
        "NO_RELIABLE_WISE"
    )
    merged["halo_reason"] = merged.get("halo_reason", pd.Series("CLEAN", index=merged.index)).fillna("CLEAN")

    out_csv = PROC_DIR / "color10_phase1_catalog.csv"
    merged.to_csv(out_csv, index=False)

    desi_ok = merged["desi_spectype"].notna() & (pd.to_numeric(merged.get("desi_zwarn"), errors="coerce") == 0)
    summary = {
        "n_raw_tap_with_nan": n_raw_tap,
        "n_postgres_nan_dropped": n_nan_dropped,
        "n_total": int(len(merged)),
        "n_ruwe_ge_1p4": int((pd.to_numeric(merged["ruwe"], errors="coerce") >= 1.4).sum()),
        "n_abs_b_gt_20": int((pd.to_numeric(merged["b"], errors="coerce").abs() > 20.0).sum()),
        "n_plx_snr_ge_5": int((pd.to_numeric(merged["parallax_over_error"], errors="coerce") >= 5.0).sum()),
        "n_pm_snr_ge_5": int((pd.to_numeric(merged["pm_snr"], errors="coerce") >= 5.0).sum()),
        "n_in_cv_wd_valley": int(merged["in_cv_wd_valley"].sum()),
        "n_desi_dr1_zwarn0": int(desi_ok.sum()),
        "desi_dr1_spectype_counts": merged.loc[desi_ok, "desi_spectype"].value_counts().to_dict(),
        "n_allwise_matched": int(merged["w1mpro"].notna().sum()) if "w1mpro" in merged.columns else 0,
        "wise_regime_counts": merged["wise_regime"].value_counts().to_dict(),
        "n_ls_matched": int(merged["ls_type"].notna().sum()) if "ls_type" in merged.columns else 0,
        "ls_type_counts": merged["ls_type"].fillna("NONE").value_counts().to_dict() if "ls_type" in merged.columns else {},
        "halo_reason_counts": merged["halo_reason"].value_counts().to_dict(),
        "vsx_provenance_counts": merged["vsx_provenance"].value_counts().to_dict(),
        "n_galex_nuv": int(merged["galex_nuv"].notna().sum()),
    }
    (PROC_DIR / "phase1_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print("\n=== Color #10 Phase 1 Summary ===", flush=True)
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
