"""Phase 1 (Color #16): Fetch Culpan+22 knownhsd, GAVO <=30\" halos, VSX, SNAD ZTF & 3-engine sweep.

Uses polite daytime concurrency (``--dl-workers 10``, ``--cpu-workers 20``) and atomic resumable
checkpoints so the desktop stays responsive while auditing all ~5,226 ZTF-visible confirmed hot
subdwarfs (``sdB/sdOB/sdO``). Outputs ``c016_phase1_metrics.csv`` and ``phase1_summary.json``
strictly without classification columns so Phase 1 and Phase 2 never drift.

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import os

for _env_k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_env_k, "1")

import argparse
import io
import json
import math
import shutil
import sys
import time
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any

import astropy.units as u
import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
from astroquery.vizier import Vizier

SRC_DIR = Path(__file__).resolve().parent
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from hotsd_math import (
    GAIA_DR3_EPOCH_MJD,
    J2000_EPOCH_MJD,
    SAFE_NA_VALUES,
    ZTF_MEAN_EPOCH_MJD,
    analyze_hotsd_ztf_curve,
    angular_sep_arcsec,
    classify_bright_halo_contamination,
    classify_vsx_provenance,
    propagate_ra_dec,
    sanitize_json,
)

REPO_ROOT = Path(__file__).resolve().parents[2]
C016_ROOT = Path(__file__).resolve().parents[1]
RAW_DIR = C016_ROOT / "data" / "raw"
ZTF_DIR = RAW_DIR / "ztf"
PROC_DIR = C016_ROOT / "data" / "processed"

SAMPLE_CSV = RAW_DIR / "culpan22_knownhsd_ztf.csv"
GAVO_CSV = RAW_DIR / "gavo_gaia_halos_c016.csv"
VSX_CSV = RAW_DIR / "vsx_c016_matches.csv"
CHUNK_DIR = RAW_DIR / "chunks"

METRICS_CSV = PROC_DIR / "c016_phase1_metrics.csv"
SUMMARY_JSON = PROC_DIR / "phase1_summary.json"

GAVO_TAP_URL = "https://dc.g-vo.org/tap/sync"
ZTF_SNAD_URL = "https://db.ztf.snad.space/api/v3/data/latest/circle/full/json"


def _parse_int_id(val: Any) -> int:
    """Parse a 64-bit Gaia source_id safely via Python int, returning -1 if missing."""
    if isinstance(val, (int, np.integer)):
        return int(val)
    if val is None:
        return -1
    s = str(val).strip()
    if not s or s.lower() == "nan":
        return -1
    return int(s) if s.isdigit() else -1


def _cell_str(val: Any) -> str:
    """Convert an Astropy table cell safely to stripped text without losing ``'NA'``."""
    if val is None or np.ma.is_masked(val):
        return ""
    if isinstance(val, (bytes, np.bytes_)):
        return val.decode("utf-8", errors="replace").strip()
    if isinstance(val, (float, np.floating)) and not math.isfinite(float(val)):
        return ""
    s = str(val).strip()
    return "" if s.lower() == "nan" else s


def _post_retry(url: str, data: dict[str, Any], timeout: int = 60, retries: int = 4) -> requests.Response:
    """Perform an HTTP POST with exponential backoff retries."""
    last_exc: Exception | None = None
    for attempt in range(1, retries + 1):
        try:
            r = requests.post(url, data=data, timeout=timeout)
            r.raise_for_status()
            return r
        except Exception as exc:
            last_exc = exc
            if attempt < retries:
                time.sleep(2.0 * (2 ** (attempt - 1)))
    raise RuntimeError(f"POST {url} failed after {retries} attempts: {last_exc}") from last_exc


def fetch_culpan_sample() -> pd.DataFrame:
    """Fetch and deduplicate Culpan+2022 ``knownhsd`` (``dec > -28 deg``) from Harvard VizieR."""
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    if SAMPLE_CSV.exists() and SAMPLE_CSV.stat().st_size > 1000:
        df = pd.read_csv(SAMPLE_CSV, dtype={"source_id": str, "name": str, "sp_class": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
        print(f"[1/5] Culpan+22 knownhsd loaded from cache: {len(df)} unique ZTF-visible hot subdwarfs.", flush=True)
        return df

    print("[1/5] Fetching Culpan+22 J/A+A/662/A40/knownhsd from Harvard VizieR...", flush=True)
    viz = Vizier(row_limit=-1, vizier_server="vizier.cfa.harvard.edu", timeout=60)
    tbl = viz.get_catalogs("J/A+A/662/A40/knownhsd")[0]
    rows: list[dict[str, Any]] = []
    for i in range(len(tbl)):
        gid = _cell_str(tbl["GaiaEDR3"][i])
        if not gid.isdigit():
            continue
        rows.append({
            "source_id": gid,
            "name": _cell_str(tbl["Name"][i]),
            "sp_class": _cell_str(tbl["SpClass"][i]),
            "ra_v": pd.to_numeric(_cell_str(tbl["RA_ICRS"][i]), errors="coerce"),
            "dec_v": pd.to_numeric(_cell_str(tbl["DE_ICRS"][i]), errors="coerce"),
            "plx_v": pd.to_numeric(_cell_str(tbl["Plx"][i]), errors="coerce"),
            "gmag_v": pd.to_numeric(_cell_str(tbl["GGAIA"][i]), errors="coerce"),
            "pmra_v": pd.to_numeric(_cell_str(tbl["pmRAGAIA"][i]), errors="coerce"),
            "pmdec_v": pd.to_numeric(_cell_str(tbl["pmDEGAIA"][i]), errors="coerce"),
            "rv_sdss": pd.to_numeric(_cell_str(tbl["RVSDSS"][i]), errors="coerce"),
            "rv_lamost": pd.to_numeric(_cell_str(tbl["RVLAMOST"][i]), errors="coerce"),
            "teff_k": pd.to_numeric(_cell_str(tbl["Teff"][i]), errors="coerce"),
            "logg": pd.to_numeric(_cell_str(tbl["logg"][i]), errors="coerce"),
            "logy": pd.to_numeric(_cell_str(tbl["logY"][i]), errors="coerce"),
            "ebv": pd.to_numeric(_cell_str(tbl["E(B-V)"][i]), errors="coerce"),
        })
    df = pd.DataFrame(rows)
    df["_score"] = df["teff_k"].notna().astype(int) * 2 + df["logg"].notna().astype(int) + df["gmag_v"].notna().astype(int)
    df = df.sort_values("_score", ascending=False).drop_duplicates("source_id", keep="first").drop(columns=["_score"])
    df = df[df["dec_v"] > -28.0].sort_values("source_id").reset_index(drop=True)
    df.to_csv(SAMPLE_CSV, index=False)
    print(f"  Cached {len(df)} unique ZTF-visible confirmed hot subdwarfs.", flush=True)
    return df


def fetch_gavo_gaia_and_halos(df_s: pd.DataFrame) -> pd.DataFrame:
    """Query GAVO ``gaia.dr3lite`` for target Gaia DR3 astrometry + ``<=30\"`` neighbors."""
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    cached = pd.DataFrame()
    done_ids: set[str] = set()
    if GAVO_CSV.exists() and GAVO_CSV.stat().st_size > 100:
        cached = pd.read_csv(GAVO_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
        done_ids = set(cached["source_id"].astype(str).tolist())

    missing = df_s[~df_s["source_id"].astype(str).isin(done_ids)].copy()
    if missing.empty:
        print(f"[2/5] GAVO Gaia+halos all {len(df_s)} cached (0 queries).", flush=True)
        return cached

    print(f"[2/5] Querying GAVO gaia.dr3lite (<=30\" cones) for {len(missing)} stars...", flush=True)
    records = [
        (str(sid), int(sid), float(ra), float(dec), float(gm) if math.isfinite(gm) else float("nan"))
        for sid, ra, dec, gm in zip(
            missing["source_id"],
            pd.to_numeric(missing["ra_v"], errors="coerce"),
            pd.to_numeric(missing["dec_v"], errors="coerce"),
            pd.to_numeric(missing["gmag_v"], errors="coerce"),
        )
    ]
    rad_deg = 30.0 / 3600.0
    severity = {
        "CLEAN": 0,
        "BRIGHT_STAR_HALO_GLARE_30ARC": 1,
        "GAIA_WING_BLEND_6ARC": 2,
        "GAIA_NEIGHBOR_BLEND_2P5ARC": 3,
    }
    batch_size = 25
    out_rows: list[dict[str, Any]] = []
    for start in range(0, len(records), batch_size):
        batch = records[start : start + batch_size]
        clauses = [
            f"1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {rad_deg:.6f}))"
            for _, _, ra, dec, _ in batch
            if math.isfinite(ra) and math.isfinite(dec)
        ]
        q = (
            "SELECT source_id, ra, dec, pmra, pmdec, parallax, parallax_error, "
            "phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, ruwe "
            f"FROM gaia.dr3lite WHERE {' OR '.join(clauses)}"
        )
        r = _post_retry(GAVO_TAP_URL, {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=75)
        cat = pd.read_csv(io.StringIO(r.text), dtype={"source_id": str})
        if cat.empty:
            cat_ints = np.array([], dtype=np.int64)
            cat_ra = cat_dec = cat_pmra = cat_pmdec = cat_plx = cat_plxe = np.array([], dtype=float)
            cat_g = cat_bp = cat_rp = cat_ruwe = np.array([], dtype=float)
        else:
            cat_ints = np.array([_parse_int_id(s) for s in cat["source_id"].tolist()], dtype=np.int64)
            cat_ra = pd.to_numeric(cat["ra"], errors="coerce").to_numpy(float)
            cat_dec = pd.to_numeric(cat["dec"], errors="coerce").to_numpy(float)
            cat_pmra = pd.to_numeric(cat["pmra"], errors="coerce").to_numpy(float)
            cat_pmdec = pd.to_numeric(cat["pmdec"], errors="coerce").to_numpy(float)
            cat_plx = pd.to_numeric(cat["parallax"], errors="coerce").to_numpy(float)
            cat_plxe = pd.to_numeric(cat["parallax_error"], errors="coerce").to_numpy(float)
            cat_g = pd.to_numeric(cat["phot_g_mean_mag"], errors="coerce").to_numpy(float)
            cat_bp = pd.to_numeric(cat["phot_bp_mean_mag"], errors="coerce").to_numpy(float)
            cat_rp = pd.to_numeric(cat["phot_rp_mean_mag"], errors="coerce").to_numpy(float)
            cat_ruwe = pd.to_numeric(cat["ruwe"], errors="coerce").to_numpy(float)

        for sid_s, sid_i, ra_v, dec_v, g_v in batch:
            self_m = cat_ints == sid_i
            if np.any(self_m):
                j0 = int(np.flatnonzero(self_m)[0])
                gaia_matched = True
                ra_t, dec_t = float(cat_ra[j0]), float(cat_dec[j0])
                pmra_t, pmdec_t = float(cat_pmra[j0]), float(cat_pmdec[j0])
                plx_t, plxe_t = float(cat_plx[j0]), float(cat_plxe[j0])
                g_t = float(cat_g[j0])
                bp_rp_t = float(cat_bp[j0] - cat_rp[j0]) if (math.isfinite(cat_bp[j0]) and math.isfinite(cat_rp[j0])) else float("nan")
                ruwe_t = float(cat_ruwe[j0])
            else:
                gaia_matched = False
                ra_t, dec_t, g_t = ra_v, dec_v, g_v
                pmra_t = pmdec_t = plx_t = plxe_t = bp_rp_t = ruwe_t = float("nan")

            not_self = ~self_m
            if np.any(not_self) and math.isfinite(ra_t) and math.isfinite(dec_t):
                seps_all = angular_sep_arcsec(cat_ra[not_self], cat_dec[not_self], ra_t, dec_t)
                m30 = seps_all <= 30.0
                seps = seps_all[m30]
                g_nb = cat_g[not_self][m30]
                px_nb = cat_plx[not_self][m30]
                pxe_nb = cat_plxe[not_self][m30]
            else:
                seps = g_nb = px_nb = pxe_nb = np.array([], dtype=float)

            n30 = int(len(seps))
            nearest_sep = float(np.min(seps)) if n30 else float("nan")
            worst_cls = "CLEAN"
            worst_sep = worst_g = float("nan")
            sirius_like = False
            for s_i, g_i, px_i, pxe_i in zip(seps, g_nb, px_nb, pxe_nb):
                c_i = classify_bright_halo_contamination(g_t, float(s_i), float(g_i))
                if severity[c_i] > severity[worst_cls] or (
                    severity[c_i] == severity[worst_cls]
                    and severity[c_i] > 0
                    and (not math.isfinite(worst_sep) or s_i < worst_sep)
                ):
                    worst_cls = c_i
                    worst_sep = float(s_i)
                    worst_g = float(g_i)
                if (
                    c_i != "CLEAN"
                    and math.isfinite(plx_t) and math.isfinite(plxe_t)
                    and math.isfinite(px_i) and math.isfinite(pxe_i)
                ):
                    ce = math.hypot(plxe_t, pxe_i)
                    if ce > 0.0 and abs(plx_t - px_i) / ce <= 3.0:
                        sirius_like = True

            out_rows.append({
                "source_id": sid_s,
                "gaia_dr3_match": gaia_matched,
                "ra": ra_t,
                "dec": dec_t,
                "pmra": pmra_t,
                "pmdec": pmdec_t,
                "parallax": plx_t,
                "parallax_error": plxe_t,
                "phot_g_mean_mag": g_t,
                "bp_rp": bp_rp_t,
                "ruwe": ruwe_t,
                "n_gaia_nbr_30": n30,
                "nearest_nbr_arcsec": nearest_sep,
                "halo_class": worst_cls,
                "halo_worst_sep_arcsec": worst_sep,
                "halo_worst_gmag": worst_g,
                "has_sirius_like_companion": sirius_like,
            })

        if (start // batch_size + 1) % 20 == 0 or start + batch_size >= len(records):
            print(f"  [GAVO 30\"] {min(start + batch_size, len(records))}/{len(records)} fetched", flush=True)
            cur = pd.concat([cached, pd.DataFrame(out_rows)], ignore_index=True) if not cached.empty else pd.DataFrame(out_rows)
            cur = cur.drop_duplicates("source_id", keep="last").reset_index(drop=True)
            cur.to_csv(GAVO_CSV, index=False)

    merged = pd.read_csv(GAVO_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
    min_sep = float(pd.to_numeric(merged["nearest_nbr_arcsec"], errors="coerce").min())
    assert math.isnan(min_sep) or min_sep > 0.02, f"Self-match detected in GAVO halos: min_sep={min_sep}"
    n_miss = int((~merged["gaia_dr3_match"].astype(str).str.lower().isin(["true", "1", "1.0"])).sum())
    print(f"  GAVO complete: {len(merged)} rows, missing DR3={n_miss}, min_sep={min_sep:.3f}\" (0 self-matches).", flush=True)
    return merged


def fetch_vsx_matches(df_g: pd.DataFrame) -> pd.DataFrame:
    """Query Harvard VizieR ``B/vsx/vsx`` at J2000-propagated positions (preserving ``'NA'``)."""
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    cached = pd.DataFrame()
    done_ids: set[str] = set()
    if VSX_CSV.exists() and VSX_CSV.stat().st_size > 100:
        cached = pd.read_csv(VSX_CSV, dtype=str, keep_default_na=False, na_values=SAFE_NA_VALUES)
        done_ids = set(cached["source_id"].astype(str).tolist())

    missing = df_g[~df_g["source_id"].astype(str).isin(done_ids)].copy()
    if missing.empty:
        print(f"[3/5] VSX all {len(df_g)} cached (0 queries).", flush=True)
        return cached

    print(f"[3/5] Querying Harvard VizieR B/vsx/vsx (J2000) for {len(missing)} stars...", flush=True)
    ra_j, dec_j = propagate_ra_dec(
        pd.to_numeric(missing["ra"], errors="coerce").to_numpy(float),
        pd.to_numeric(missing["dec"], errors="coerce").to_numpy(float),
        pd.to_numeric(missing["pmra"], errors="coerce").fillna(0.0).to_numpy(float),
        pd.to_numeric(missing["pmdec"], errors="coerce").fillna(0.0).to_numpy(float),
        GAIA_DR3_EPOCH_MJD,
        J2000_EPOCH_MJD,
    )
    sids = missing["source_id"].astype(str).tolist()
    viz = Vizier(columns=["Name", "Type", "Period", "RAJ2000", "DEJ2000"], row_limit=-1, vizier_server="vizier.cfa.harvard.edu", timeout=90)
    out_rows: list[dict[str, Any]] = []
    chunk_size = 200
    for start in range(0, len(sids), chunk_size):
        end = min(start + chunk_size, len(sids))
        sc = SkyCoord(ra=ra_j[start:end], dec=dec_j[start:end], unit="deg", frame="icrs")
        tables = None
        last_exc: Exception | None = None
        for attempt in range(1, 5):
            try:
                tables = viz.query_region(sc, radius=5.0 * u.arcsec, catalog="B/vsx/vsx")
                break
            except Exception as exc:
                last_exc = exc
                if attempt < 4:
                    time.sleep(2.0 * (2 ** (attempt - 1)))
        if tables is None:
            raise RuntimeError(f"VizieR VSX chunk [{start}:{end}] failed: {last_exc}")

        grouped: dict[int, list[dict[str, str]]] = {}
        if len(tables) > 0:
            tbl = tables[0]
            cols = tbl.colnames
            q_arr = np.asarray(tbl["_q"], dtype=np.int64)
            for ri in range(len(tbl)):
                grouped.setdefault(int(q_arr[ri]) - 1, []).append({c: _cell_str(tbl[c][ri]) for c in cols if c != "_q"})

        for li in range(end - start):
            ai = start + li
            hits = grouped.get(li, [])
            if not hits:
                out_rows.append({"source_id": sids[ai], "vsx_name": "", "vsx_type": "", "vsx_period_d": "", "vsx_sep_arcsec": "", "vsx_provenance": "NOT_IN_VSX"})
                continue
            ra_c = pd.to_numeric([h.get("RAJ2000", "") for h in hits], errors="coerce")
            dec_c = pd.to_numeric([h.get("DEJ2000", "") for h in hits], errors="coerce")
            seps = angular_sep_arcsec(ra_c, dec_c, float(ra_j[ai]), float(dec_j[ai]))
            provs = [classify_vsx_provenance(h.get("Name", "")) for h in hits]
            indep = [i for i, p in enumerate(provs) if p == "VSX_INDEPENDENT" and math.isfinite(seps[i])]
            bi = min(indep, key=lambda i: seps[i]) if indep else (int(np.nanargmin(seps)) if np.any(np.isfinite(seps)) else 0)
            best = hits[bi]
            nm = best.get("Name", "")
            out_rows.append({
                "source_id": sids[ai],
                "vsx_name": nm,
                "vsx_type": best.get("Type", ""),
                "vsx_period_d": best.get("Period", ""),
                "vsx_sep_arcsec": f"{float(seps[bi]):.3f}" if math.isfinite(seps[bi]) else "",
                "vsx_provenance": classify_vsx_provenance(nm),
            })
        if (start // chunk_size + 1) % 5 == 0 or end == len(sids):
            print(f"  [VSX] {end}/{len(sids)} processed", flush=True)

    merged = pd.concat([cached, pd.DataFrame(out_rows)], ignore_index=True) if not cached.empty else pd.DataFrame(out_rows)
    merged = merged.drop_duplicates("source_id", keep="last").reset_index(drop=True)
    merged.to_csv(VSX_CSV, index=False)
    print(f"  VSX complete: {len(merged)} rows cached.", flush=True)
    return merged


def _build_local_ztf_index() -> dict[str, Path]:
    """Index existing local SNAD ZTF CSVs across prior colors so we never re-download them."""
    idx: dict[str, Path] = {}
    for p in REPO_ROOT.glob("c*/data/raw/ztf/*.csv"):
        if p.parent == ZTF_DIR:
            continue
        sid = p.stem
        if sid.isdigit() and sid not in idx and p.stat().st_size > 20:
            idx[sid] = p
    return idx


def _fetch_one_snad_ztf(args: tuple[str, float, float, float, float]) -> tuple[str, str]:
    """Fetch one unclipped SNAD ZTF DR curve atomically (empty marker CSV on genuine 0 rows)."""
    sid, ra, dec, pmra, pmdec = args
    dest = ZTF_DIR / f"{sid}.csv"
    if dest.exists() and dest.stat().st_size > 0:
        return sid, "cached"
    ra_z, dec_z = propagate_ra_dec(ra, dec, pmra, pmdec, GAIA_DR3_EPOCH_MJD, ZTF_MEAN_EPOCH_MJD)
    params = {"ra": f"{ra_z:.6f}", "dec": f"{dec_z:.6f}", "radius_arcsec": "2.5"}
    last_err = ""
    for attempt in range(1, 5):
        try:
            r = requests.get(ZTF_SNAD_URL, params=params, timeout=35)
            r.raise_for_status()
            payload = r.json()
            rows: list[dict[str, Any]] = []
            if isinstance(payload, dict):
                for oid, obj in payload.items():
                    meta = obj.get("meta", {}) if isinstance(obj, dict) else {}
                    coord = meta.get("coord", {}) if isinstance(meta, dict) else {}
                    fc = str(meta.get("filter", "")).strip()
                    ra_o = coord.get("ra", "")
                    dec_o = coord.get("dec", "")
                    for pt in obj.get("lc", []):
                        rows.append({
                            "oid": str(oid),
                            "filtercode": fc,
                            "ra": ra_o,
                            "dec": dec_o,
                            "mjd": pt.get("mjd"),
                            "mag": pt.get("mag"),
                            "magerr": pt.get("magerr"),
                            "catflags": pt.get("catflags", 0),
                        })
            tmp = dest.with_suffix(".tmp")
            if rows:
                pd.DataFrame(rows).to_csv(tmp, index=False)
            else:
                tmp.write_text("oid,filtercode,ra,dec,mjd,mag,magerr,catflags\n", encoding="utf-8")
            tmp.replace(dest)
            return sid, "ok" if rows else "empty"
        except Exception as exc:
            last_err = str(exc)
            if attempt < 4:
                time.sleep(1.5 * (2 ** (attempt - 1)))
    return sid, f"err:{last_err[:80]}"


def download_all_ztf(df_g: pd.DataFrame, dl_workers: int = 10) -> tuple[int, int, int]:
    """Reuse cached prior-color ZTF CSVs and fetch remaining stars via polite SNAD threads."""
    ZTF_DIR.mkdir(parents=True, exist_ok=True)
    local_idx = _build_local_ztf_index()
    reused = 0
    todo: list[tuple[str, float, float, float, float]] = []
    for sid, ra, dec, pmra, pmdec in zip(
        df_g["source_id"].astype(str),
        pd.to_numeric(df_g["ra"], errors="coerce"),
        pd.to_numeric(df_g["dec"], errors="coerce"),
        pd.to_numeric(df_g["pmra"], errors="coerce").fillna(0.0),
        pd.to_numeric(df_g["pmdec"], errors="coerce").fillna(0.0),
    ):
        dest = ZTF_DIR / f"{sid}.csv"
        if dest.exists() and dest.stat().st_size > 0:
            continue
        if sid in local_idx:
            shutil.copy2(local_idx[sid], dest)
            reused += 1
            continue
        if math.isfinite(ra) and math.isfinite(dec):
            todo.append((sid, float(ra), float(dec), float(pmra), float(pmdec)))

    print(f"[4/5] ZTF DR cache: reused {reused} local files, downloading {len(todo)} from SNAD ({dl_workers} threads)...", flush=True)
    n_ok = n_empty = n_err = 0
    t0 = time.time()
    if todo:
        with ThreadPoolExecutor(max_workers=dl_workers) as pool:
            futs = [pool.submit(_fetch_one_snad_ztf, job) for job in todo]
            for i, fut in enumerate(as_completed(futs), 1):
                _, st = fut.result()
                if st in ("ok", "cached"):
                    n_ok += 1
                elif st == "empty":
                    n_empty += 1
                else:
                    n_err += 1
                if i % 400 == 0 or i == len(todo):
                    dt = time.time() - t0
                    print(f"  [SNAD ZTF] {i}/{len(todo)} ({n_ok} ok, {n_empty} empty, {n_err} err, {dt:.0f}s)", flush=True)
    return reused, n_ok + n_empty, n_err


def _init_worker() -> None:
    """Prevent BLAS thread oversubscription inside multiprocessing workers."""
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["NUMEXPR_NUM_THREADS"] = "1"


def _analyze_worker(args: tuple[str, float, float, float, float, int]) -> dict[str, Any]:
    """Worker running all 3 engines on one cached hot-subdwarf ZTF DR light curve."""
    sid, ra, dec, pmra, pmdec, n_bls = args
    p = ZTF_DIR / f"{sid}.csv"
    df_z = None
    if p.exists() and p.stat().st_size > 60:
        try:
            df_z = pd.read_csv(p, dtype={"oid": str})
        except Exception:
            df_z = None
    res = analyze_hotsd_ztf_curve(df_z, ra, dec, pmra, pmdec, max_sep_arcsec=2.0, n_bls_periods=n_bls)
    res["source_id"] = sid
    return res


def main() -> None:
    """Run complete Phase 1 fetch, neighbor/VSX crossmatch, ZTF download, and 3-engine sweep."""
    parser = argparse.ArgumentParser(description="Color #16 Phase 1: hot subdwarf fetch & 3-engine sweep.")
    parser.add_argument("--dl-workers", type=int, default=10, help="Polite SNAD ZTF download threads.")
    parser.add_argument("--cpu-workers", type=int, default=20, help="Daytime-friendly CPU workers.")
    parser.add_argument("--chunk-size", type=int, default=250, help="Stars per resumable checkpoint chunk.")
    parser.add_argument("--n-bls-periods", type=int, default=60_000, help="Dense log-BLS trial periods.")
    args = parser.parse_args()

    PROC_DIR.mkdir(parents=True, exist_ok=True)
    CHUNK_DIR.mkdir(parents=True, exist_ok=True)
    t_start = time.time()

    df_s = fetch_culpan_sample()
    df_g = fetch_gavo_gaia_and_halos(df_s)
    df_v = fetch_vsx_matches(df_g)
    n_reused, n_dl_ok, n_dl_err = download_all_ztf(df_g, dl_workers=args.dl_workers)

    # Merge base metadata keeping exact 64-bit string source_id.
    base = df_s.merge(df_g, on="source_id", how="left").merge(df_v, on="source_id", how="left")
    assert len(base) == len(df_s), f"Base merge mismatch: {len(base)} != {len(df_s)}"

    n_tot = len(base)
    n_chunks = (n_tot + args.chunk_size - 1) // args.chunk_size
    print(f"[5/5] Running 3-engine sweep across {n_tot} hot subdwarfs ({n_chunks} chunks, {args.cpu_workers} CPU workers)...", flush=True)
    chunk_paths: list[Path] = []
    with ProcessPoolExecutor(max_workers=args.cpu_workers, initializer=_init_worker) as pool:
        for ci in range(n_chunks):
            s = ci * args.chunk_size
            e = min(s + args.chunk_size, n_tot)
            expected = e - s
            cp = CHUNK_DIR / f"chunk_{ci:03d}.csv"
            chunk_paths.append(cp)
            if cp.exists() and cp.stat().st_size > 100:
                try:
                    dc_chk = pd.read_csv(cp, usecols=["source_id"], dtype={"source_id": str})
                    if len(dc_chk) == expected:
                        continue
                except Exception:
                    pass
            sub = base.iloc[s:e]
            jobs = [
                (
                    str(sid),
                    float(ra) if math.isfinite(ra) else float("nan"),
                    float(dec) if math.isfinite(dec) else float("nan"),
                    float(pmra) if math.isfinite(pmra) else 0.0,
                    float(pmdec) if math.isfinite(pmdec) else 0.0,
                    int(args.n_bls_periods),
                )
                for sid, ra, dec, pmra, pmdec in zip(
                    sub["source_id"],
                    pd.to_numeric(sub["ra"], errors="coerce"),
                    pd.to_numeric(sub["dec"], errors="coerce"),
                    pd.to_numeric(sub["pmra"], errors="coerce"),
                    pd.to_numeric(sub["pmdec"], errors="coerce"),
                )
            ]
            tc = time.time()
            rows = list(pool.map(_analyze_worker, jobs, chunksize=4))
            tmp = cp.with_suffix(".tmp")
            pd.DataFrame(rows).to_csv(tmp, index=False)
            tmp.replace(cp)
            print(f"  [Sweep] Chunk {ci + 1:02d}/{n_chunks:02d} [{s}:{e}] done in {time.time() - tc:.1f}s", flush=True)

    df_m = pd.concat([pd.read_csv(cp, dtype={"source_id": str}) for cp in chunk_paths], ignore_index=True)
    assert len(df_m) == n_tot and df_m["source_id"].nunique() == n_tot, "Chunk merge mismatch!"
    merged = base.merge(df_m, on="source_id", how="inner")
    assert len(merged) == n_tot
    merged.to_csv(METRICS_CSV, index=False)

    n_ztf_pos = int((pd.to_numeric(merged["n_ztf_tot"], errors="coerce").fillna(0) > 0).sum())
    n_ztf_ge30 = int((pd.to_numeric(merged["n_ztf_tot"], errors="coerce").fillna(0) >= 30).sum())
    summary = {
        "n_total": int(n_tot),
        "n_gaia_dr3_matched": int(merged["gaia_dr3_match"].astype(str).str.lower().isin(["true", "1", "1.0"]).sum()),
        "n_halo_contaminated": int((merged["halo_class"].astype(str) != "CLEAN").sum()),
        "n_sirius_like_companions": int(merged["has_sirius_like_companion"].astype(str).str.lower().isin(["true", "1", "1.0"]).sum()),
        "n_ztf_reused_local": int(n_reused),
        "n_ztf_downloaded": int(n_dl_ok),
        "n_ztf_download_errors": int(n_dl_err),
        "n_ztf_with_points": n_ztf_pos,
        "n_ztf_ge30_epochs": n_ztf_ge30,
        "n_bls_periods": int(args.n_bls_periods),
        "cpu_workers": int(args.cpu_workers),
        "elapsed_minutes": round((time.time() - t_start) / 60.0, 2),
    }
    SUMMARY_JSON.write_text(json.dumps(sanitize_json(summary), indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"\nColor #16 Phase 1 COMPLETE: {summary}", flush=True)


if __name__ == "__main__":
    main()
