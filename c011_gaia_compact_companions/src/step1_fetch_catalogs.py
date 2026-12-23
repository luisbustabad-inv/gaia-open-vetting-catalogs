"""Step 1 (Color #11): Fetch 100% of ZTF-visible Gaia DR3 compact companions (I/358/vcc).

Uses zero dependence on flapping ESA Gaia TAP and survives NOIRLab TAP outages:
1. Downloads the complete 6,306-row ``I/358/vcc`` catalog from Harvard CfA VizieR
   (Gomel et al. 2023; ``Source``, ``Per``, ``T0G``, ``Gmodmean``, ``BPmodmean``, ``RPmodmean``,
   ``Mratiomin``, ``alpha``, ``_RAJ2000``, ``_DEJ2000``).
2. Joins Gaia DR3 astrometry, photometry, and RVS radial-velocity amplitudes
   (``RV``, ``e_RV``, ``RVamp``, ``o_RV``) via batched multipart POST to Harvard CfA VizieR
   ``I/355/gaiadr3`` (150 stars/batch), filling any missed ``source_id`` via GAVO Heidelberg
   TAP ``gaia.dr3lite``.
3. Queries Gaia DR3 optical neighbors and Sirius-like bright-star halos (``<= 30.0"``) via
   GAVO Heidelberg TAP ``UPLOAD`` cone join (150 stars/batch).
4. Cross-matches via batched multipart POST to Harvard CfA VizieR (100 stars/batch, automatic
   recursive batch-halving on timeout, exact Vincenty separation in Python):
   - AllWISE mid-IR photometry (``II/328/allwise``, ``<= 2.0"``)
   - AAVSO VSX (``B/vsx/vsx``, ``<= 5.0"`` J2000)
   - GALEX AIS UV (``II/335/galex_ais``, ``<= 4.0"`` J2000)
5. Auto-probes NOIRLab Astro Data Lab TAP for optional DESI DR1 spectroscopy
   (``desi_dr1.zpix``) and DESI Legacy Survey DR10 Tractor morphology (``ls_dr10.tractor``).
   If NOIRLab is unhealthy, logs a warning, populates those columns with ``NaN``, and records
   ``"noirlab_available": false`` in ``phase1_summary.json``.

All 19-digit Gaia DR3 ``source_id`` values are parsed strictly through Python ``int`` (never
``float64`` or ``pd.DataFrame.iterrows()`` on numeric frames) to prevent 53-bit truncation.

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

C11_DIR = Path(__file__).resolve().parents[1]
REPO_ROOT = C11_DIR.parent
for _p in (REPO_ROOT, C11_DIR):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

try:
    from c011_gaia_compact_companions.src.compact_comp_math import (
        GAIA_DR3_EPOCH_MJD,
        J2000_EPOCH_MJD,
        angular_separation_arcsec,
        classify_bright_halo_contamination,
        classify_vsx_compact_type,
        compute_abs_mag_g,
        propagate_ra_dec,
    )
except ImportError:
    from src.compact_comp_math import (
        GAIA_DR3_EPOCH_MJD,
        J2000_EPOCH_MJD,
        angular_separation_arcsec,
        classify_bright_halo_contamination,
        classify_vsx_compact_type,
        compute_abs_mag_g,
        propagate_ra_dec,
    )

RAW_DIR = C11_DIR / "data" / "raw"
PROC_DIR = C11_DIR / "data" / "processed"
DATALAB_TAP_URL = "https://datalab.noirlab.edu/tap/sync"
GAVO_TAP_URL = "https://dc.g-vo.org/tap/sync"
HARVARD_VIZIER_URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
_TLS = threading.local()


def _get_session() -> requests.Session:
    """Return a thread-local persistent ``requests.Session``."""
    sess = getattr(_TLS, "session", None)
    if sess is None:
        sess = requests.Session()
        _TLS.session = sess
    return sess


def _parse_source_id_series(series: pd.Series) -> pd.Series:
    """Parse Gaia DR3 ``source_id`` values strictly as Python ``int`` (never ``float64``)."""
    out: list[int] = []
    for v in series.tolist():
        if v is None:
            out.append(-1)
            continue
        if isinstance(v, (int, np.integer)):
            out.append(int(v))
            continue
        s = str(v).strip()
        if s and s.lstrip("-").isdigit():
            out.append(int(s))
        else:
            out.append(-1)
    return pd.Series(out, index=series.index, dtype=np.int64)


def _read_csv_exact_sid(path: Path) -> pd.DataFrame:
    """Read a CSV file keeping ``source_id`` exact as ``int64`` without ``float64`` rounding."""
    df = pd.read_csv(path, dtype={"source_id": str}, low_memory=False)
    if not df.empty and "source_id" in df.columns:
        df["source_id"] = _parse_source_id_series(df["source_id"])
    return df


def _parse_vizier_tsv(text: str) -> pd.DataFrame:
    """Parse a Harvard VizieR ``asu-tsv`` response into a clean pandas DataFrame."""
    data_lines = [ln for ln in text.splitlines() if ln.strip() and not ln.startswith("#")]
    if len(data_lines) < 3:
        return pd.DataFrame()
    header = [c.strip() for c in data_lines[0].split("\t")]
    body = [ln.split("\t") for ln in data_lines[2:] if not ln.startswith("-")]
    if not body:
        return pd.DataFrame()
    return pd.DataFrame(
        [row[: len(header)] + [""] * max(0, len(header) - len(row)) for row in body],
        columns=header,
    )


def _datalab_query(adql: str, label: str, timeout: int = 90, retries: int = 5) -> pd.DataFrame:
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
            return pd.read_csv(io.StringIO(txt), dtype={"source_id": str}, low_memory=False)
        except Exception as exc:
            last_err = exc
            wait = min(25, 3 * attempt)
            print(f"  [retry {attempt}/{retries}] {label}: {exc}; waiting {wait}s", flush=True)
            time.sleep(wait)
    raise RuntimeError(f"NOIRLab TAP failed for {label}: {last_err}") from last_err


def _gavo_query(
    adql: str,
    label: str,
    upload_vot: str | None = None,
    timeout: int = 60,
    retries: int = 5,
) -> pd.DataFrame:
    """Execute a synchronous ADQL query (with optional VOTable upload) against GAVO TAP."""
    sess = _get_session()
    last_err: Exception | None = None
    for attempt in range(1, retries + 1):
        try:
            data = {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql}
            files = None
            if upload_vot is not None:
                data["UPLOAD"] = "t,param:tfile"
                files = {"tfile": ("t.vot", upload_vot, "application/x-votable+xml")}
            resp = sess.post(GAVO_TAP_URL, data=data, files=files, timeout=timeout)
            if resp.status_code != 200:
                raise RuntimeError(f"HTTP {resp.status_code}: {resp.text[:200]}")
            txt = resp.text.strip()
            if txt.startswith("<?xml") and "ERROR" in txt:
                raise RuntimeError(f"GAVO TAP SQL error: {txt[:300]}")
            if not txt:
                return pd.DataFrame()
            return pd.read_csv(io.StringIO(txt), dtype={"source_id": str, "sid": str}, low_memory=False)
        except Exception as exc:
            last_err = exc
            wait = min(25, 3 * attempt)
            print(f"  [retry {attempt}/{retries}] {label}: {exc}; waiting {wait}s", flush=True)
            time.sleep(wait)
    raise RuntimeError(f"GAVO TAP failed for {label}: {last_err}") from last_err


def _vizier_list_post(
    source: str,
    coords_lines: list[str],
    out_cols: str,
    radius_arcsec: float,
    label: str,
    timeout: int = 75,
    retries: int = 3,
) -> pd.DataFrame:
    """POST a coordinate list to Harvard CfA VizieR with automatic recursive halving on timeout."""
    sess = _get_session()
    payload = "\n".join(coords_lines) + "\n"
    last_err: Exception | None = None
    for attempt in range(1, retries + 1):
        try:
            resp = sess.post(
                HARVARD_VIZIER_URL,
                data={
                    "-source": source,
                    "-c.rs": f"{radius_arcsec:.1f}",
                    "-out": out_cols,
                    "-out.max": "unlimited",
                },
                files={"-c": ("coords.txt", payload, "text/plain")},
                timeout=timeout,
            )
            if resp.status_code != 200:
                raise RuntimeError(f"HTTP {resp.status_code}: {resp.text[:200]}")
            return _parse_vizier_tsv(resp.text)
        except Exception as exc:
            last_err = exc
            wait = min(15, 3 * attempt)
            print(f"  [retry {attempt}/{retries}] {label} (n={len(coords_lines)}): {exc}; waiting {wait}s", flush=True)
            time.sleep(wait)

    if len(coords_lines) > 20:
        mid = len(coords_lines) // 2
        print(f"  [split] {label}: halving {len(coords_lines)} -> {mid} + {len(coords_lines) - mid}", flush=True)
        left = _vizier_list_post(
            source, coords_lines[:mid], out_cols, radius_arcsec, f"{label}a", timeout=timeout, retries=retries
        )
        right = _vizier_list_post(
            source, coords_lines[mid:], out_cols, radius_arcsec, f"{label}b", timeout=timeout, retries=retries
        )
        if not right.empty and "_q" in right.columns:
            right = right.copy()
            right["_q"] = [
                str(int(q_s.strip()) + mid) if str(q_s).strip().isdigit() else str(q_s)
                for q_s in right["_q"].tolist()
            ]
        frames = [f for f in (left, right) if not f.empty]
        return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()

    raise RuntimeError(f"Harvard VizieR failed for {label}: {last_err}") from last_err


def _noirlab_is_healthy(timeout: int = 15) -> bool:
    """Probe NOIRLab Astro Data Lab TAP with a single-row Gaia query before running optional layers."""
    try:
        resp = requests.post(
            DATALAB_TAP_URL,
            data={
                "REQUEST": "doQuery",
                "LANG": "ADQL",
                "FORMAT": "csv",
                "QUERY": "SELECT TOP 1 source_id FROM gaia_dr3.gaia_source WHERE source_id=4111834567779557376",
            },
            timeout=timeout,
        )
        txt = resp.text.strip()
        return resp.status_code == 200 and not (txt.startswith("<?xml") and "ERROR" in txt) and "source_id" in txt
    except Exception:
        return False


def _build_box_clause(sub: pd.DataFrame, col_ra: str, col_dec: str, rad_arcsec: float) -> str:
    """Build an RA-wrap-safe SQL bounding-box ``OR`` clause for a batch of targets."""
    r = rad_arcsec / 3600.0
    parts = []
    for ra_v, dec_v in zip(sub["ra"].tolist(), sub["dec"].tolist()):
        ra0, dec0 = float(ra_v), float(dec_v)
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


def fetch_vcc_full(force: bool = False) -> pd.DataFrame:
    """Download the complete ``I/358/vcc`` catalog (6,306 rows) from Harvard CfA VizieR."""
    cache_path = RAW_DIR / "vcc_vizier_full.csv"
    if cache_path.exists() and not force:
        df = _read_csv_exact_sid(cache_path)
        print(f"[cache] I/358/vcc full: {len(df)} rows", flush=True)
        return df

    print("[1/6] Downloading full I/358/vcc from Harvard CfA VizieR...", flush=True)
    params = {
        "-source": "I/358/vcc",
        "-out": "_RAJ2000,_DEJ2000,Source,Per,T0G,Gmodmean,BPmodmean,RPmodmean,Mratiomin,alpha",
        "-out.max": "unlimited",
    }
    resp = requests.get(HARVARD_VIZIER_URL, params=params, timeout=120)
    resp.raise_for_status()
    raw = _parse_vizier_tsv(resp.text)
    if raw.empty:
        raise RuntimeError("Empty response from Harvard VizieR for I/358/vcc")
    out = pd.DataFrame(
        {
            "source_id": _parse_source_id_series(raw["Source"]),
            "vcc_ra_j2000": pd.to_numeric(raw["_RAJ2000"], errors="coerce"),
            "vcc_dec_j2000": pd.to_numeric(raw["_DEJ2000"], errors="coerce"),
            "p_gaia_vcc_d": pd.to_numeric(raw["Per"], errors="coerce"),
            "t0g_vcc": pd.to_numeric(raw["T0G"], errors="coerce"),
            "g_mod_mean": pd.to_numeric(raw["Gmodmean"], errors="coerce"),
            "bp_mod_mean": pd.to_numeric(raw["BPmodmean"], errors="coerce"),
            "rp_mod_mean": pd.to_numeric(raw["RPmodmean"], errors="coerce"),
            "mratio_min": pd.to_numeric(raw["Mratiomin"], errors="coerce"),
            "alpha_vcc": pd.to_numeric(raw["alpha"], errors="coerce"),
        }
    )
    out = out[out["source_id"] > 0].drop_duplicates(subset=["source_id"]).reset_index(drop=True)
    tmp = cache_path.with_suffix(".tmp")
    out.to_csv(tmp, index=False)
    tmp.replace(cache_path)
    print(f"  Saved I/358/vcc full: {len(out)} unique sources", flush=True)
    return out


def _standardize_vizier_gaia(raw: pd.DataFrame, target_sids: set[int]) -> pd.DataFrame:
    """Filter Harvard VizieR ``I/355/gaiadr3`` rows to exact ``source_id`` matches and standardize columns."""
    if raw.empty or "Source" not in raw.columns:
        return pd.DataFrame()
    sids = _parse_source_id_series(raw["Source"])
    keep = sids.isin(target_sids)
    sub = raw.loc[keep].copy()
    sub_sids = sids.loc[keep].copy()
    if sub.empty:
        return pd.DataFrame()

    def _col(name: str) -> pd.Series:
        """Safely convert a TSV column to numeric, returning NaN series if absent."""
        return pd.to_numeric(sub[name], errors="coerce") if name in sub.columns else pd.Series(np.nan, index=sub.index)

    out = pd.DataFrame(
        {
            "source_id": sub_sids,
            "ra": _col("RA_ICRS"),
            "dec": _col("DE_ICRS"),
            "l": _col("GLON"),
            "b": _col("GLAT"),
            "parallax": _col("Plx"),
            "parallax_error": _col("e_Plx"),
            "parallax_over_error": _col("RPlx"),
            "pm": _col("PM"),
            "pmra": _col("pmRA"),
            "pmdec": _col("pmDE"),
            "ruwe": _col("RUWE"),
            "phot_g_mean_mag": _col("Gmag"),
            "bp_rp": _col("BP-RP"),
            "phot_bp_mean_mag": _col("BPmag"),
            "phot_rp_mean_mag": _col("RPmag"),
            "ipd_frac_multi_peak": _col("IPDfmp"),
            "in_qso_candidates": _col("QSO"),
            "radial_velocity": _col("RV"),
            "radial_velocity_error": _col("e_RV"),
            "rv_amplitude_robust": _col("RVamp"),
            "rv_nb_transits": _col("o_RV"),
        }
    )
    return out.drop_duplicates(subset=["source_id"]).reset_index(drop=True)


def _fetch_gavo_gaia_fallback(missing_sids: list[int]) -> pd.DataFrame:
    """Fetch any Gaia DR3 sources missed by the VizieR cone POST from GAVO ``gaia.dr3lite``."""
    if not missing_sids:
        return pd.DataFrame()
    print(f"  GAVO gaia.dr3lite fallback for {len(missing_sids)} missing source_id(s)...", flush=True)
    parts: list[pd.DataFrame] = []
    chunk_size = 200
    n_chunks = math.ceil(len(missing_sids) / chunk_size)
    for ci in range(n_chunks):
        id_list = ",".join(str(s) for s in missing_sids[ci * chunk_size : (ci + 1) * chunk_size])
        adql = f"""
        SELECT
            source_id, ra, dec, parallax, parallax_error,
            pmra, pmdec, ruwe, phot_g_mean_mag,
            phot_bp_mean_mag, phot_rp_mean_mag,
            radial_velocity, radial_velocity_error
        FROM gaia.dr3lite
        WHERE source_id IN ({id_list})
        """
        dfc = _gavo_query(adql, f"GAVO gaia.dr3lite fallback {ci + 1}/{n_chunks}", timeout=60)
        if not dfc.empty:
            dfc = dfc.copy()
            dfc["source_id"] = _parse_source_id_series(dfc["source_id"])
            plx = pd.to_numeric(dfc["parallax"], errors="coerce")
            plx_err = pd.to_numeric(dfc["parallax_error"], errors="coerce")
            pmra = pd.to_numeric(dfc["pmra"], errors="coerce")
            pmdec = pd.to_numeric(dfc["pmdec"], errors="coerce")
            dfc["l"] = np.nan
            dfc["b"] = np.nan
            dfc["parallax_over_error"] = np.where((plx_err > 0) & np.isfinite(plx_err), plx / plx_err, np.nan)
            dfc["pm"] = np.hypot(pmra, pmdec)
            dfc["bp_rp"] = (
                pd.to_numeric(dfc["phot_bp_mean_mag"], errors="coerce")
                - pd.to_numeric(dfc["phot_rp_mean_mag"], errors="coerce")
            )
            dfc["ipd_frac_multi_peak"] = np.nan
            dfc["in_qso_candidates"] = np.nan
            dfc["rv_amplitude_robust"] = np.nan
            dfc["rv_nb_transits"] = np.nan
            parts.append(dfc)
    return pd.concat(parts, ignore_index=True).drop_duplicates(subset=["source_id"]) if parts else pd.DataFrame()


def fetch_gaia_source_enriched(vcc_df: pd.DataFrame, force: bool = False) -> tuple[pd.DataFrame, int]:
    """Join Gaia DR3 (incl. RVS ``RVamp``) via Harvard VizieR ``I/355/gaiadr3`` + GAVO fallback."""
    cache_path = RAW_DIR / "vcc_gaia_ztf_parent.csv"
    if cache_path.exists() and not force:
        df = _read_csv_exact_sid(cache_path)
        n_rv = int(pd.to_numeric(df["rv_amplitude_robust"], errors="coerce").notna().sum())
        chunk_dir = RAW_DIR / "gaia_viz_chunks"
        viz_sids: set[int] = set()
        if chunk_dir.exists():
            for cf in sorted(chunk_dir.glob("v_*.csv")):
                try:
                    cdf = _read_csv_exact_sid(cf)
                    if not cdf.empty and "source_id" in cdf.columns:
                        viz_sids.update(int(s) for s in cdf["source_id"].tolist() if int(s) > 0)
                except pd.errors.EmptyDataError:
                    pass
        n_viz_cached = len(viz_sids) if viz_sids else int(len(df))
        print(
            f"[cache] ZTF-visible vcc + gaia_source: {len(df)} rows "
            f"(n_vcc_matched_vizier={n_viz_cached}, rv_amp notna={n_rv})",
            flush=True,
        )
        return df, n_viz_cached

    cand = vcc_df[pd.to_numeric(vcc_df["vcc_dec_j2000"], errors="coerce") > -28.5].copy().reset_index(drop=True)
    cand["source_id"] = _parse_source_id_series(cand["source_id"])
    print(f"[2/6] Joining VizieR I/355/gaiadr3 (incl. RVS) for {len(cand)} dec>-28.5° vcc sources...", flush=True)
    chunk_dir = RAW_DIR / "gaia_viz_chunks"
    chunk_dir.mkdir(parents=True, exist_ok=True)
    batch_size = 150
    n_batches = math.ceil(len(cand) / batch_size)
    out_cols = "_q,Source,RA_ICRS,DE_ICRS,GLON,GLAT,Plx,e_Plx,RPlx,PM,pmRA,pmDE,RUWE,Gmag,BP-RP,BPmag,RPmag,IPDfmp,QSO,RV,e_RV,RVamp,o_RV"
    parts: list[pd.DataFrame] = []
    todo: list[int] = []

    for ci in range(n_batches):
        cf = chunk_dir / f"v_{ci:03d}.csv"
        if cf.exists() and not force:
            try:
                cdf = _read_csv_exact_sid(cf)
                if not cdf.empty:
                    parts.append(cdf)
            except pd.errors.EmptyDataError:
                pass
        else:
            todo.append(ci)

    def _do_chunk(ci: int) -> pd.DataFrame:
        """Query one 150-target batch of ``I/355/gaiadr3`` and persist atomically."""
        sub = cand.iloc[ci * batch_size : (ci + 1) * batch_size]
        coords = [
            f"{float(ra_v):.6f} {float(dec_v):+.6f}"
            for ra_v, dec_v in zip(sub["vcc_ra_j2000"].tolist(), sub["vcc_dec_j2000"].tolist())
        ]
        target_sids = {int(s) for s in sub["source_id"].tolist()}
        raw = _vizier_list_post(
            "I/355/gaiadr3", coords, out_cols, 8.0, f"I/355/gaiadr3 batch {ci + 1}/{n_batches}", timeout=75
        )
        cdf = _standardize_vizier_gaia(raw, target_sids)
        cf = chunk_dir / f"v_{ci:03d}.csv"
        tmp = cf.with_suffix(".tmp")
        cdf.to_csv(tmp, index=False)
        tmp.replace(cf)
        return cdf

    if todo:
        done = 0
        with ThreadPoolExecutor(max_workers=4) as ex:
            futs = {ex.submit(_do_chunk, ci): ci for ci in todo}
            for fut in as_completed(futs):
                cdf = fut.result()
                if not cdf.empty:
                    parts.append(cdf)
                done += 1
                if done % 5 == 0 or done == len(todo):
                    print(f"  I/355/gaiadr3: {done}/{len(todo)} batches done", flush=True)

    gaia = pd.concat(parts, ignore_index=True).drop_duplicates(subset=["source_id"]) if parts else pd.DataFrame()
    if not gaia.empty:
        gaia["source_id"] = _parse_source_id_series(gaia["source_id"])
    matched_set = set(gaia["source_id"].tolist()) if not gaia.empty else set()
    n_viz_matched = len(matched_set)
    missing_sids = [int(s) for s in cand["source_id"].tolist() if int(s) not in matched_set]
    print(f"  VizieR I/355/gaiadr3 matched {n_viz_matched}/{len(cand)}; missing={len(missing_sids)}", flush=True)
    if missing_sids:
        fb = _fetch_gavo_gaia_fallback(missing_sids)
        if not fb.empty:
            gaia = pd.concat([gaia, fb], ignore_index=True).drop_duplicates(subset=["source_id"])
            print(f"  After GAVO fallback: {len(gaia)}/{len(cand)} matched", flush=True)

    merged = cand.merge(gaia, on="source_id", how="inner")
    merged = merged[
        (pd.to_numeric(merged["dec"], errors="coerce") > -28.0)
        & (pd.to_numeric(merged["phot_g_mean_mag"], errors="coerce") >= 13.0)
        & (pd.to_numeric(merged["phot_g_mean_mag"], errors="coerce") <= 20.5)
    ].reset_index(drop=True)

    ra_j2000, dec_j2000 = propagate_ra_dec(
        merged["ra"].to_numpy(dtype=np.float64),
        merged["dec"].to_numpy(dtype=np.float64),
        merged["pmra"].to_numpy(dtype=np.float64),
        merged["pmdec"].to_numpy(dtype=np.float64),
        GAIA_DR3_EPOCH_MJD,
        J2000_EPOCH_MJD,
    )
    merged["ra_j2000"] = ra_j2000
    merged["dec_j2000"] = dec_j2000
    merged["abs_mag_g"] = [
        compute_abs_mag_g(gm, plx)
        for gm, plx in zip(merged["phot_g_mean_mag"], merged["parallax"])
    ]
    n_rv = int(pd.to_numeric(merged["rv_amplitude_robust"], errors="coerce").notna().sum())
    tmp = cache_path.with_suffix(".tmp")
    merged.to_csv(tmp, index=False)
    tmp.replace(cache_path)
    print(
        f"  Saved ZTF-visible parent sample (dec>-28, 13<=G<=20.5): {len(merged)} rows "
        f"(n_vcc_matched_vizier={n_viz_matched}, n_with_rvs_rv_amp={n_rv})",
        flush=True,
    )
    return merged, n_viz_matched


def _build_upload_votable(sub: pd.DataFrame) -> str:
    """Serialize target ``source_id``, ``ra``, ``dec`` rows as a minimal VOTable for GAVO TAP upload."""
    rows_xml = "".join(
        f"<TR><TD>{int(sid)}</TD><TD>{float(ra_v):.7f}</TD><TD>{float(dec_v):.7f}</TD></TR>"
        for sid, ra_v, dec_v in zip(sub["source_id"].tolist(), sub["ra"].tolist(), sub["dec"].tolist())
    )
    return (
        '<?xml version="1.0"?>'
        '<VOTABLE version="1.3" xmlns="http://www.ivoa.net/xml/VOTable/v1.3">'
        "<RESOURCE><TABLE>"
        '<FIELD name="sid" datatype="long"/>'
        '<FIELD name="ra0" datatype="double"/>'
        '<FIELD name="dec0" datatype="double"/>'
        f"<DATA><TABLEDATA>{rows_xml}</TABLEDATA></DATA>"
        "</TABLE></RESOURCE></VOTABLE>"
    )


def _run_spatial_batches(
    df: pd.DataFrame,
    label: str,
    cache_path: Path,
    chunk_dir: Path,
    sql_builder: Callable[[pd.DataFrame], str],
    matcher: Callable[[pd.DataFrame, pd.DataFrame], list[dict[str, Any]]],
    batch_size: int = 40,
    max_workers: int = 2,
    force: bool = False,
) -> pd.DataFrame:
    """Execute parallel NOIRLab SQL bounding-box batches with per-batch atomic CSV caching."""
    if cache_path.exists() and not force:
        try:
            out = _read_csv_exact_sid(cache_path)
        except pd.errors.EmptyDataError:
            out = pd.DataFrame()
        print(f"[cache] {label}: {len(out)} rows", flush=True)
        return out

    chunk_dir.mkdir(parents=True, exist_ok=True)
    n_batches = math.ceil(len(df) / batch_size)
    parts: list[pd.DataFrame] = []
    todo: list[int] = []
    for b in range(n_batches):
        cf = chunk_dir / f"b_{b:03d}.csv"
        if cf.exists() and not force:
            try:
                cdf = _read_csv_exact_sid(cf)
                if not cdf.empty:
                    parts.append(cdf)
            except pd.errors.EmptyDataError:
                pass
        else:
            todo.append(b)

    def _do_batch(bi: int) -> pd.DataFrame:
        """Fetch and match one spatial batch atomically."""
        sub = df.iloc[bi * batch_size : (bi + 1) * batch_size]
        dfb = _datalab_query(sql_builder(sub), f"{label} batch {bi + 1}/{n_batches}", timeout=90)
        cdf = pd.DataFrame(matcher(sub, dfb))
        cf = chunk_dir / f"b_{bi:03d}.csv"
        tmp = cf.with_suffix(".tmp")
        cdf.to_csv(tmp, index=False)
        tmp.replace(cf)
        return cdf

    if todo:
        done = 0
        with ThreadPoolExecutor(max_workers=max_workers) as ex:
            futs = {ex.submit(_do_batch, b): b for b in todo}
            for fut in as_completed(futs):
                cdf = fut.result()
                if not cdf.empty:
                    parts.append(cdf)
                done += 1
                if done % 15 == 0 or done == len(todo):
                    print(f"  {label}: {done}/{len(todo)} batches done", flush=True)

    out = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()
    if not out.empty and "source_id" in out.columns:
        out["source_id"] = _parse_source_id_series(out["source_id"])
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
    """Return closest catalog match within ``max_sep_arcsec`` for each star in ``sub``."""
    if dfb.empty:
        return []
    c_ra = pd.to_numeric(dfb[ra_col], errors="coerce").to_numpy(dtype=np.float64)
    c_dec = pd.to_numeric(dfb[dec_col], errors="coerce").to_numpy(dtype=np.float64)
    out: list[dict[str, Any]] = []
    for sid_v, ra_v, dec_v in zip(sub["source_id"].tolist(), sub["ra"].tolist(), sub["dec"].tolist()):
        seps = angular_separation_arcsec(float(ra_v), float(dec_v), c_ra, c_dec)
        if not np.any(np.isfinite(seps)):
            continue
        bi = int(np.nanargmin(seps))
        bsep = float(seps[bi])
        if bsep <= max_sep_arcsec:
            m = dfb.iloc[bi]
            rec: dict[str, Any] = {"source_id": int(sid_v), sep_col: bsep}
            for src_k, dst_k in keep_cols.items():
                rec[dst_k] = m.get(src_k)
            out.append(rec)
    return out


def fetch_gaia_neighbors_30arc(df: pd.DataFrame, force: bool = False) -> pd.DataFrame:
    """Query Gaia DR3 neighbors and Sirius-like bright-star halos (``<= 30"``) via GAVO TAP UPLOAD."""
    cache_path = RAW_DIR / "gaia_neighbors_30arc.csv"
    if cache_path.exists() and not force:
        try:
            out = _read_csv_exact_sid(cache_path)
        except pd.errors.EmptyDataError:
            out = pd.DataFrame()
        print(f"[cache] Gaia NB <=30\": {len(out)} rows", flush=True)
        return out

    rank = {
        "CLEAN": 0,
        "BRIGHT_STAR_HALO_GLARE_30ARC": 1,
        "GAIA_WING_BLEND_6ARC": 2,
        "GAIA_NEIGHBOR_BLEND_2P5ARC": 3,
    }
    chunk_dir = RAW_DIR / "nb_chunks"
    chunk_dir.mkdir(parents=True, exist_ok=True)
    batch_size = 150
    n_batches = math.ceil(len(df) / batch_size)
    parts: list[pd.DataFrame] = []
    todo: list[int] = []
    for b in range(n_batches):
        cf = chunk_dir / f"b_{b:03d}.csv"
        if cf.exists() and not force:
            try:
                cdf = _read_csv_exact_sid(cf)
                if not cdf.empty:
                    parts.append(cdf)
            except pd.errors.EmptyDataError:
                pass
        else:
            todo.append(b)

    adql = (
        "SELECT u.sid, g.source_id, g.ra, g.dec, g.phot_g_mean_mag "
        "FROM TAP_UPLOAD.t AS u JOIN gaia.dr3lite AS g "
        "ON 1=CONTAINS(POINT('ICRS', g.ra, g.dec), CIRCLE('ICRS', u.ra0, u.dec0, 0.0085))"
    )

    def _do_batch(bi: int) -> pd.DataFrame:
        """Upload one 150-target batch to GAVO TAP and classify worst-case 30" halo/blend."""
        sub = df.iloc[bi * batch_size : (bi + 1) * batch_size]
        vot = _build_upload_votable(sub)
        dfb = _gavo_query(adql, f"GAVO Gaia NB <=30\" batch {bi + 1}/{n_batches}", upload_vot=vot, timeout=90)
        grouped: dict[int, pd.DataFrame] = {}
        if not dfb.empty and "sid" in dfb.columns:
            dfb_sid = _parse_source_id_series(dfb["sid"])
            for sid_val, grp in dfb.groupby(dfb_sid):
                grouped[int(sid_val)] = grp

        rows = []
        for sid_v, ra_v, dec_v, g_v in zip(
            sub["source_id"].tolist(),
            sub["ra"].tolist(),
            sub["dec"].tolist(),
            sub["phot_g_mean_mag"].tolist(),
        ):
            sid0, g0 = int(sid_v), float(g_v)
            worst_r, worst_sep, worst_g = "CLEAN", math.nan, math.nan
            n_2p5 = n_30 = 0
            grp = grouped.get(sid0)
            if grp is not None and not grp.empty:
                nb_sid = _parse_source_id_series(grp["source_id"]).to_numpy(dtype=np.int64)
                nb_ra = pd.to_numeric(grp["ra"], errors="coerce").to_numpy(dtype=np.float64)
                nb_dec = pd.to_numeric(grp["dec"], errors="coerce").to_numpy(dtype=np.float64)
                nb_g = pd.to_numeric(grp["phot_g_mean_mag"], errors="coerce").to_numpy(dtype=np.float64)
                seps = angular_separation_arcsec(float(ra_v), float(dec_v), nb_ra, nb_dec)
                other = (nb_sid != sid0) & np.isfinite(seps) & (seps <= 30.0)
                n_2p5 = int(np.sum(other & (seps <= 2.5)))
                n_30 = int(np.sum(other))
                for idx in np.flatnonzero(other):
                    rsn = classify_bright_halo_contamination(g0, float(seps[idx]), float(nb_g[idx]))
                    if rank[rsn] > rank[worst_r] or (
                        rsn == worst_r and rsn != "CLEAN" and (not math.isfinite(worst_sep) or seps[idx] < worst_sep)
                    ):
                        worst_r, worst_sep, worst_g = rsn, float(seps[idx]), float(nb_g[idx])
            rows.append(
                {
                    "source_id": sid0,
                    "n_gaia_nb_2p5": n_2p5,
                    "n_gaia_nb_30": n_30,
                    "halo_reason": worst_r,
                    "halo_nb_sep_arcsec": worst_sep,
                    "halo_nb_gmag": worst_g,
                }
            )
        cdf = pd.DataFrame(rows)
        cf = chunk_dir / f"b_{bi:03d}.csv"
        tmp = cf.with_suffix(".tmp")
        cdf.to_csv(tmp, index=False)
        tmp.replace(cf)
        return cdf

    if todo:
        done = 0
        with ThreadPoolExecutor(max_workers=3) as ex:
            futs = {ex.submit(_do_batch, b): b for b in todo}
            for fut in as_completed(futs):
                cdf = fut.result()
                if not cdf.empty:
                    parts.append(cdf)
                done += 1
                if done % 5 == 0 or done == len(todo):
                    print(f"  Gaia NB <=30\" (GAVO): {done}/{len(todo)} batches done", flush=True)

    out = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()
    if not out.empty:
        out["source_id"] = _parse_source_id_series(out["source_id"])
        out = out.drop_duplicates(subset=["source_id"]).reset_index(drop=True)
        n_self = int((pd.to_numeric(out["halo_nb_sep_arcsec"], errors="coerce") < 0.02).sum())
        assert n_self == 0, f'Self-match bug detected in Gaia NB <=30": {n_self} rows with sep < 0.02"'
    tmp = cache_path.with_suffix(".tmp")
    out.to_csv(tmp, index=False)
    tmp.replace(cache_path)
    print(f"  Gaia NB <=30\" complete: {len(out)} rows (0 self-matches)", flush=True)
    return out


def _fetch_harvard_vizier_table(
    df: pd.DataFrame,
    source: str,
    out_cols: str,
    radius_arcsec: float,
    match_max_arcsec: float,
    cache_path: Path,
    label: str,
    row_parser: Callable[[int, pd.DataFrame, float], dict[str, Any]],
    batch_size: int = 100,
    max_workers: int = 3,
    force: bool = False,
) -> pd.DataFrame:
    """Batch-query Harvard CfA VizieR via multipart ``-c`` list POST with exact Vincenty matching."""
    if cache_path.exists() and not force:
        out = _read_csv_exact_sid(cache_path)
        print(f"[cache] {label}: {len(out)} rows", flush=True)
        return out

    cols_with_q = out_cols if out_cols.startswith("_q,") or ",_q," in out_cols else f"_q,{out_cols}"
    chunk_dir = RAW_DIR / f"viz_{cache_path.stem}"
    chunk_dir.mkdir(parents=True, exist_ok=True)
    n_chunks = math.ceil(len(df) / batch_size)
    parts: list[pd.DataFrame] = []
    todo: list[int] = []
    for i in range(n_chunks):
        cf = chunk_dir / f"c_{i:03d}.csv"
        if cf.exists() and not force:
            parts.append(_read_csv_exact_sid(cf))
        else:
            todo.append(i)

    def _do_chunk(ci: int) -> pd.DataFrame:
        """Query one 100-target batch of J2000 coordinates against Harvard VizieR."""
        sub = df.iloc[ci * batch_size : (ci + 1) * batch_size].reset_index(drop=True)
        sids = [int(s) for s in sub["source_id"].tolist()]
        ras = [float(x) for x in sub["ra_j2000"].tolist()]
        decs = [float(x) for x in sub["dec_j2000"].tolist()]
        valid_pos: list[int] = []
        coords: list[str] = []
        for idx, (ra0, dec0) in enumerate(zip(ras, decs)):
            if math.isfinite(ra0) and math.isfinite(dec0):
                valid_pos.append(idx)
                coords.append(f"{ra0:.6f} {dec0:+.6f}")

        grouped: dict[int, pd.DataFrame] = {}
        if coords:
            df_v = _vizier_list_post(
                source, coords, cols_with_q, radius_arcsec, f"{label} batch {ci + 1}/{n_chunks}", timeout=75
            )
            if not df_v.empty and "_q" in df_v.columns:
                q_vals = pd.to_numeric(df_v["_q"], errors="coerce")
                ok = q_vals.notna()
                for q_i, grp in df_v.loc[ok].groupby(q_vals.loc[ok].astype(int)):
                    if 1 <= q_i <= len(valid_pos):
                        grouped[valid_pos[q_i - 1]] = grp

        rows: list[dict[str, Any]] = []
        for idx, (sid, ra0, dec0) in enumerate(zip(sids, ras, decs)):
            grp = grouped.get(idx)
            if grp is None or grp.empty:
                rows.append(row_parser(sid, pd.DataFrame(), math.nan))
                continue
            ra_c = "_RAJ2000" if "_RAJ2000" in grp.columns else "RAJ2000"
            dec_c = "_DEJ2000" if "_DEJ2000" in grp.columns else "DEJ2000"
            c_ra = pd.to_numeric(grp[ra_c], errors="coerce").to_numpy(dtype=np.float64)
            c_dec = pd.to_numeric(grp[dec_c], errors="coerce").to_numpy(dtype=np.float64)
            seps = angular_separation_arcsec(ra0, dec0, c_ra, c_dec)
            if not np.any(np.isfinite(seps)):
                rows.append(row_parser(sid, pd.DataFrame(), math.nan))
                continue
            bi = int(np.nanargmin(seps))
            bsep = float(seps[bi])
            rows.append(
                row_parser(sid, grp.iloc[[bi]], bsep)
                if bsep <= match_max_arcsec
                else row_parser(sid, pd.DataFrame(), math.nan)
            )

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
                if done % 5 == 0 or done == len(todo):
                    print(f"  {label}: {done}/{len(todo)} batches done", flush=True)

    out = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()
    if not out.empty and "source_id" in out.columns:
        out["source_id"] = _parse_source_id_series(out["source_id"])
        out = out.drop_duplicates(subset=["source_id"]).reset_index(drop=True)
    tmp = cache_path.with_suffix(".tmp")
    out.to_csv(tmp, index=False)
    tmp.replace(cache_path)
    return out


def _parse_allwise_row(sid: int, hit: pd.DataFrame, sep: float) -> dict[str, Any]:
    """Convert one VizieR ``II/328/allwise`` hit row into standardized output fields."""
    if hit.empty:
        return {
            "source_id": sid,
            "wise_sep_arcsec": math.nan,
            "w1mpro": math.nan,
            "w1snr": math.nan,
            "w2mpro": math.nan,
            "w2snr": math.nan,
            "w3mpro": math.nan,
            "w3snr": math.nan,
        }
    m = hit.iloc[0]

    def _num(col: str) -> float:
        """Parse one WISE magnitude or SNR field to float or NaN."""
        v = pd.to_numeric(m.get(col), errors="coerce")
        return float(v) if pd.notna(v) else math.nan

    return {
        "source_id": sid,
        "wise_sep_arcsec": sep,
        "w1mpro": _num("W1mag"),
        "w1snr": _num("snr1"),
        "w2mpro": _num("W2mag"),
        "w2snr": _num("snr2"),
        "w3mpro": _num("W3mag"),
        "w3snr": _num("snr3"),
    }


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
    """Execute Color #11 Phase 1 multi-survey retrieval and summary export."""
    parser = argparse.ArgumentParser(description="Color #11 Phase 1 catalog fetch.")
    parser.add_argument("--force", action="store_true", help="Ignore caches and re-query.")
    parser.add_argument("--skip-noirlab", action="store_true", help="Skip optional DESI DR1 and LS DR10 NOIRLab queries.")
    args = parser.parse_args()

    RAW_DIR.mkdir(parents=True, exist_ok=True)
    PROC_DIR.mkdir(parents=True, exist_ok=True)

    vcc = fetch_vcc_full(force=args.force)
    df, n_viz_matched = fetch_gaia_source_enriched(vcc, force=args.force)

    print("[3/6] Fetching Gaia DR3 <=30\" neighbors & halos via GAVO TAP UPLOAD...", flush=True)
    nbs = fetch_gaia_neighbors_30arc(df, force=args.force)

    print("[4/6] Harvard CfA VizieR batch: AllWISE, AAVSO VSX, and GALEX AIS...", flush=True)
    wise = _fetch_harvard_vizier_table(
        df, "II/328/allwise", "_RAJ2000,_DEJ2000,W1mag,W2mag,W3mag,snr1,snr2,snr3", 3.0, 2.0,
        RAW_DIR / "allwise_matched.csv", "AllWISE", _parse_allwise_row, force=args.force,
    )
    vsx = _fetch_harvard_vizier_table(
        df, "B/vsx/vsx", "_RAJ2000,_DEJ2000,Name,Type,Period", 6.0, 5.0,
        RAW_DIR / "vsx_matched.csv", "AAVSO VSX", _parse_vsx_row, force=args.force,
    )
    gal = _fetch_harvard_vizier_table(
        df, "II/335/galex_ais", "_RAJ2000,_DEJ2000,FUVmag,NUVmag", 5.0, 4.0,
        RAW_DIR / "galex_matched.csv", "GALEX AIS", _parse_galex_row, force=args.force,
    )

    print("[5/6] Probing NOIRLab TAP for optional DESI DR1 & Legacy Survey DR10...", flush=True)
    noirlab_ok = False
    desi = pd.DataFrame()
    ls = pd.DataFrame()
    if args.skip_noirlab:
        print("  --skip-noirlab set; skipping optional DESI DR1 & LS DR10.", flush=True)
    else:
        noirlab_ok = _noirlab_is_healthy(timeout=15)
        if noirlab_ok:
            print("  NOIRLab TAP is healthy; fetching DESI DR1 & LS DR10...", flush=True)
            try:
                desi = _run_spatial_batches(
                    df, "DESI DR1", RAW_DIR / "desi_dr1_matched.csv", RAW_DIR / "desi_chunks",
                    lambda sub: (
                        "SELECT targetid, spectype, subtype, z, zwarn, mean_fiber_ra, mean_fiber_dec "
                        f"FROM desi_dr1.zpix WHERE zcat_primary = 't' AND ({_build_box_clause(sub, 'mean_fiber_ra', 'mean_fiber_dec', 2.5)})"
                    ),
                    lambda sub, dfb: _closest_matcher(
                        sub, dfb, "mean_fiber_ra", "mean_fiber_dec", 2.0, "desi_sep_arcsec",
                        {"targetid": "desi_targetid", "spectype": "desi_spectype", "subtype": "desi_subtype", "z": "desi_z", "zwarn": "desi_zwarn"},
                    ),
                    batch_size=40, max_workers=2, force=args.force,
                )
                ls = _run_spatial_batches(
                    df, "LS DR10", RAW_DIR / "ls_dr10_matched.csv", RAW_DIR / "ls10_chunks",
                    lambda sub: f"SELECT ls_id, type, ra, dec, fracflux_r FROM ls_dr10.tractor WHERE {_build_box_clause(sub, 'ra', 'dec', 2.5)}",
                    lambda sub, dfb: _closest_matcher(
                        sub, dfb, "ra", "dec", 2.0, "ls_sep_arcsec",
                        {"ls_id": "ls_id", "type": "ls_type", "fracflux_r": "ls_fracflux_r"},
                    ),
                    batch_size=40, max_workers=2, force=args.force,
                )
            except Exception as exc:
                print(
                    f"  WARNING: NOIRLab TAP failed mid-query ({exc}); proceeding without optional DESI DR1 / LS DR10.",
                    flush=True,
                )
                noirlab_ok = False
                desi = pd.DataFrame()
                ls = pd.DataFrame()
        else:
            print("  WARNING: NOIRLab TAP is currently unhealthy/unreachable; skipping optional DESI DR1 & LS DR10.", flush=True)

    print("[6/6] Merging Phase 1 catalog and writing summary...", flush=True)
    merged = df.copy()
    merged["source_id"] = _parse_source_id_series(merged["source_id"])
    for sub in (desi, wise, ls, nbs, vsx, gal):
        if not sub.empty and "source_id" in sub.columns:
            sc = sub.copy()
            sc["source_id"] = _parse_source_id_series(sc["source_id"])
            merged = merged.merge(sc, on="source_id", how="left")

    for opt_col in ("desi_spectype", "desi_subtype", "desi_z", "desi_zwarn", "ls_type", "ls_fracflux_r"):
        if opt_col not in merged.columns:
            merged[opt_col] = np.nan

    prov_cls = [classify_vsx_compact_type(n, t) for n, t in zip(merged.get("vsx_name", ""), merged.get("vsx_type", ""))]
    merged["vsx_provenance"] = [p[0] for p in prov_cls]
    merged["vsx_class_group"] = [p[1] for p in prov_cls]
    merged["halo_reason"] = merged.get("halo_reason", pd.Series("CLEAN", index=merged.index)).fillna("CLEAN")
    merged["nuv_minus_g"] = pd.to_numeric(merged.get("galex_nuv"), errors="coerce") - pd.to_numeric(merged["phot_g_mean_mag"], errors="coerce")
    merged.to_csv(PROC_DIR / "c011_phase1_catalog.csv", index=False)

    summary = {
        "n_vcc_all_sky": int(len(vcc)),
        "n_vcc_matched_vizier": int(n_viz_matched),
        "n_total": int(len(merged)),
        "noirlab_available": bool(noirlab_ok),
        "n_with_rvs_rv": int(pd.to_numeric(merged["radial_velocity"], errors="coerce").notna().sum()) if "radial_velocity" in merged.columns else 0,
        "n_with_rvs_rv_amp": int(pd.to_numeric(merged["rv_amplitude_robust"], errors="coerce").notna().sum()),
        "rvs_amp_note": "Gaia DR3 publishes rv_amplitude_robust only for G_RVS <= 12.0, brighter than the ZTF-visible 13.0 <= G <= 20.5 sample.",
        "n_mratio_ge_0p5": int((pd.to_numeric(merged["mratio_min"], errors="coerce") >= 0.5).sum()),
        "n_mratio_ge_1p0": int((pd.to_numeric(merged["mratio_min"], errors="coerce") >= 1.0).sum()),
        "n_desi_dr1": int(merged["desi_spectype"].notna().sum()),
        "n_allwise": int(merged["w1mpro"].notna().sum()) if "w1mpro" in merged.columns else 0,
        "n_ls_dr10": int(merged["ls_type"].notna().sum()),
        "n_galex_nuv": int(merged["galex_nuv"].notna().sum()) if "galex_nuv" in merged.columns else 0,
        "halo_reason_counts": merged["halo_reason"].value_counts().to_dict(),
        "vsx_provenance_counts": merged["vsx_provenance"].value_counts().to_dict(),
        "vsx_class_group_counts": merged["vsx_class_group"].value_counts().to_dict(),
    }
    (PROC_DIR / "phase1_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print("\n=== Color #11 Phase 1 Summary ===", flush=True)
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
