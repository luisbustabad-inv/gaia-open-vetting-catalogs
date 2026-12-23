"""Phase 1 (Color #14): Fetch, cache, and crossmatch all 910 all-sky Gaia DR3 ML 'WD' candidates.

Crossmatches ``gaiadr3.vari_classifier_result`` (``best_class_name = 'WD'``) against:
1. Gaia DR3 (``gaia_source``, ``vari_summary``, ``vari_short_timescale``, ``vari_eclipsing_binary``, ``vari_rotation_modulation``)
2. Gaia DR3 neighbors within 30 arcsec (GAVO ``gaia.dr3lite``) for close blends & Sirius-like wide binaries
3. Gentile Fusillo et al. (2021) ``J/MNRAS/508/3877/maincat`` & ``sdssspec`` (Harvard VizieR)
4. Culpan et al. (2022) ``J/A+A/662/A40/hotsd`` & Geier et al. (2020) ``J/A+A/635/A193/sdcatdr2`` (hot subdwarfs)
5. Guidry et al. (2021) ``J/ApJ/912/125`` ZTF ZZ Ceti catalog (``table5`` & ``table6``)
6. AllWISE (official ESA Gaia DR3 ``allwise_best_neighbour`` join) and AAVSO VSX ``B/vsx/vsx`` (Harvard VizieR; preserves ``Type = "NA"``)
7. Unclipped SNAD ZTF DR light curves for all ``dec > -28 deg`` targets (reusing local ``c008``/``c009`` caches!)

Outputs ``data/processed/c014_phase1_raw_merged.csv`` and ``data/processed/phase1_summary.json``.
"""

from __future__ import annotations

import io
import json
import math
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

from wd_ml_math import (
    GAIA_DR3_EPOCH_MJD,
    J2000_EPOCH_MJD,
    SAFE_NA_VALUES,
    ZTF_MEAN_EPOCH_MJD,
    analyze_ztf_wd_curve,
    angular_sep_arcsec,
    classify_bright_halo_contamination,
    classify_vsx_provenance,
    classify_wd_instability_strip,
    propagate_ra_dec,
    sanitize_json,
)

REPO_ROOT = Path(__file__).resolve().parents[2]
C014_ROOT = Path(__file__).resolve().parents[1]
RAW_DIR = C014_ROOT / "data" / "raw"
ZTF_DIR = RAW_DIR / "ztf"
PROC_DIR = C014_ROOT / "data" / "processed"

C008_ZTF_DIR = REPO_ROOT / "c008_100pc_wd_eclipse_sweep" / "data" / "raw" / "ztf"
C009_ZTF_DIR = REPO_ROOT / "c009_100_200pc_wd_eclipse_sweep" / "data" / "raw" / "ztf"

GAIA_SAMPLE_CSV = RAW_DIR / "gaia_ml_wd_sample.csv"
NEIGHBORS_CSV = RAW_DIR / "gaia_neighbors_30arcsec.csv"
GF21_MAIN_CSV = RAW_DIR / "gf21_maincat_matches.csv"
GF21_SPEC_CSV = RAW_DIR / "gf21_sdssspec_matches.csv"
CULPAN_CSV = RAW_DIR / "culpan22_hotsd_matches.csv"
GEIER_CSV = RAW_DIR / "geier20_sdcat_matches.csv"
GUIDRY_T5_TSV = RAW_DIR / "guidry21_table5.tsv"
GUIDRY_T6_TSV = RAW_DIR / "guidry21_table6.tsv"
GUIDRY_CSV = RAW_DIR / "guidry21_matches.csv"
ALLWISE_CSV = RAW_DIR / "allwise_ml_wd.csv"
VSX_CSV = RAW_DIR / "vsx_ml_wd_matches.csv"
ZTF_METRICS_CSV = RAW_DIR / "ztf_c014_metrics.csv"

MERGED_CSV = PROC_DIR / "c014_phase1_raw_merged.csv"
SUMMARY_JSON = PROC_DIR / "phase1_summary.json"

ESA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
GAVO_TAP = "https://dc.g-vo.org/tap/sync"
VIZIER_HARVARD = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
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
    if s.isdigit() or (s.startswith("-") and s[1:].isdigit()):
        return int(s)
    return -1


def _req_retry(
    method: str,
    url: str,
    *,
    params: dict[str, Any] | None = None,
    data: dict[str, Any] | None = None,
    timeout: int = 45,
    retries: int = 4,
) -> requests.Response:
    """Perform an HTTP request with exponential backoff retries."""
    last_exc: Exception | None = None
    for attempt in range(1, retries + 1):
        try:
            if method == "GET":
                resp = requests.get(url, params=params, timeout=timeout)
            else:
                resp = requests.post(url, data=data, timeout=timeout)
            resp.raise_for_status()
            return resp
        except Exception as exc:
            last_exc = exc
            if attempt < retries:
                time.sleep(2.0 * (2 ** (attempt - 1)))
    raise RuntimeError(f"Failed {method} {url}: {last_exc}") from last_exc


def _parse_vizier_tsv(text: str) -> pd.DataFrame:
    """Parse only the first table in a VizieR ``asu-tsv`` response without corrupting ``'NA'``."""
    lines = []
    tables_seen = 0
    for ln in text.splitlines():
        if ln.startswith("#Table"):
            tables_seen += 1
            if tables_seen > 1:
                break
            continue
        if not ln or ln.startswith("#"):
            continue
        lines.append(ln)
    if len(lines) < 3:
        return pd.DataFrame()
    header = lines[0]
    data_lines = [header] + [ln for ln in lines[3:] if not ln.startswith("---")]
    return pd.read_csv(
        io.StringIO("\n".join(data_lines)),
        sep="\t",
        dtype=str,
        keep_default_na=False,
        na_values=SAFE_NA_VALUES,
    )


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


def _fetch_vizier_batch(
    label: str,
    df: pd.DataFrame,
    out_csv: Path,
    catalog: str,
    radius_arcsec: float,
    use_j2000: bool,
    extract_fn: Any,
    chunk_size: int = 200,
    columns: list[str] | None = None,
) -> pd.DataFrame:
    """Crossmatch all targets against Harvard VizieR in batch chunks via ``astroquery.vizier``."""
    if out_csv.exists() and out_csv.stat().st_size > 200:
        cached = pd.read_csv(out_csv, dtype=str, keep_default_na=False, na_values=SAFE_NA_VALUES)
        err_cols = [c for c in cached.columns if c.endswith("_status")]
        n_err = int(cached[err_cols[0]].astype(str).str.startswith("err:").sum()) if err_cols else 0
        if len(cached) == len(df) and n_err == 0:
            print(f"  [{label}] cached: {len(cached)} rows, 0 errors", flush=True)
            return cached

    ra_col, dec_col = ("ra_j2000", "dec_j2000") if use_j2000 else ("ra", "dec")
    sids = df["source_id"].astype(str).tolist()
    ras = df[ra_col].to_numpy(float)
    decs = df[dec_col].to_numpy(float)

    viz = Vizier(columns=columns or ["*"], row_limit=-1, vizier_server="vizier.cfa.harvard.edu", timeout=90)
    out_rows: list[dict[str, Any]] = []
    n_tot = len(sids)

    for start in range(0, n_tot, chunk_size):
        end = min(start + chunk_size, n_tot)
        sc_chunk = SkyCoord(ra=ras[start:end], dec=decs[start:end], unit="deg", frame="icrs")
        last_exc: Exception | None = None
        tables = None
        for attempt in range(1, 5):
            try:
                tables = viz.query_region(sc_chunk, radius=radius_arcsec * u.arcsec, catalog=catalog)
                break
            except Exception as exc:
                last_exc = exc
                if attempt < 4:
                    time.sleep(2.0 * (2 ** (attempt - 1)))
        if tables is None:
            raise RuntimeError(f"Batch VizieR failed for {label} [{start}:{end}]: {last_exc}")

        grouped: dict[int, list[dict[str, str]]] = {}
        if len(tables) > 0:
            tbl = tables[0]
            cols = tbl.colnames
            q_arr = np.asarray(tbl["_q"], dtype=np.int64)
            for row_idx in range(len(tbl)):
                q_idx = int(q_arr[row_idx]) - 1
                rec = {c: _cell_str(tbl[c][row_idx]) for c in cols if c != "_q"}
                grouped.setdefault(q_idx, []).append(rec)

        for local_i in range(end - start):
            abs_i = start + local_i
            out_rows.append(extract_fn(sids[abs_i], float(ras[abs_i]), float(decs[abs_i]), grouped.get(local_i, [])))

        print(f"  [{label}] {end}/{n_tot} processed", flush=True)

    res = pd.DataFrame(out_rows)
    res.to_csv(out_csv, index=False)
    err_cols = [c for c in res.columns if c.endswith("_status")]
    n_err = int(res[err_cols[0]].astype(str).str.startswith("err:").sum()) if err_cols else 0
    print(f"  [{label}] fetched: {len(res)} rows, {n_err} errors", flush=True)
    return res


def fetch_gaia_ml_wd_sample() -> pd.DataFrame:
    """Fetch and cache all Gaia DR3 ``vari_classifier_result`` ``best_class_name = 'WD'`` stars."""
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    if GAIA_SAMPLE_CSV.exists() and GAIA_SAMPLE_CSV.stat().st_size > 1000:
        df = pd.read_csv(GAIA_SAMPLE_CSV, dtype={"source_id": str})
        print(f"[1/6] Gaia DR3 ML 'WD' sample cached: {len(df)} rows")
        return df

    q_count = "SELECT COUNT(*) AS n FROM gaiadr3.vari_classifier_result WHERE best_class_name = 'WD'"
    rc = _req_retry("POST", ESA_TAP, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_count}, timeout=60)
    expected_n = int(pd.read_csv(io.StringIO(rc.text)).iloc[0, 0])

    q = """
    SELECT v.source_id, v.best_class_score,
           g.ra, g.dec, g.l, g.b, g.pmra, g.pmdec,
           g.parallax, g.parallax_error, g.parallax_over_error,
           g.phot_g_mean_mag, g.bp_rp, g.phot_bp_rp_excess_factor,
           g.ruwe, g.astrometric_excess_noise,
           g.in_qso_candidates, g.in_galaxy_candidates,
           g.non_single_star, g.has_xp_continuous,
           s.num_selected_g_fov, s.median_mag_g_fov,
           s.min_mag_g_fov, s.max_mag_g_fov,
           s.range_mag_g_fov, s.iqr_mag_g_fov,
           s.std_dev_mag_g_fov, s.skewness_mag_g_fov,
           st.frequency AS st_freq, st.amplitude_estimate AS st_amp,
           eb.frequency AS eb_freq, eb.global_ranking AS eb_rank,
           rot.best_rotation_period AS rot_period
    FROM gaiadr3.vari_classifier_result v
    JOIN gaiadr3.gaia_source g ON v.source_id = g.source_id
    LEFT JOIN gaiadr3.vari_summary s ON v.source_id = s.source_id
    LEFT JOIN gaiadr3.vari_short_timescale st ON v.source_id = st.source_id
    LEFT JOIN gaiadr3.vari_eclipsing_binary eb ON v.source_id = eb.source_id
    LEFT JOIN gaiadr3.vari_rotation_modulation rot ON v.source_id = rot.source_id
    WHERE v.best_class_name = 'WD'
    """
    r = _req_retry("POST", ESA_TAP, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=120)
    df = pd.read_csv(io.StringIO(r.text), dtype={"source_id": str})
    df = df.drop_duplicates(subset=["source_id"]).reset_index(drop=True)
    if len(df) != expected_n:
        raise AssertionError(f"Gaia ML WD count mismatch: got {len(df)}, expected {expected_n}")

    ra_j, dec_j = propagate_ra_dec(
        df["ra"].to_numpy(float),
        df["dec"].to_numpy(float),
        df["pmra"].to_numpy(float),
        df["pmdec"].to_numpy(float),
        GAIA_DR3_EPOCH_MJD,
        J2000_EPOCH_MJD,
    )
    df["ra_j2000"] = ra_j
    df["dec_j2000"] = dec_j
    plx = pd.to_numeric(df["parallax"], errors="coerce").to_numpy(float)
    plx_snr = pd.to_numeric(df["parallax_over_error"], errors="coerce").to_numpy(float)
    gmag = pd.to_numeric(df["phot_g_mean_mag"], errors="coerce").to_numpy(float)
    df["dist_pc"] = np.where((plx > 0) & (plx_snr >= 5.0), 1000.0 / plx, np.nan)
    df["abs_mag_g"] = np.where((plx > 0) & (plx_snr >= 5.0), gmag + 5.0 * np.log10(np.clip(plx, 1e-6, None)) - 10.0, np.nan)
    df["in_ztf_footprint"] = df["dec"].to_numpy(float) > -28.0

    df.to_csv(GAIA_SAMPLE_CSV, index=False)
    print(f"[1/6] Gaia DR3 ML 'WD' sample fetched: {len(df)} rows (expected {expected_n})")
    return df


def fetch_gaia_neighbors_30arcsec(df: pd.DataFrame) -> pd.DataFrame:
    """Query GAVO ``gaia.dr3lite`` for all Gaia neighbors within 30 arcsec of each target."""
    if NEIGHBORS_CSV.exists() and NEIGHBORS_CSV.stat().st_size > 200:
        dn = pd.read_csv(NEIGHBORS_CSV, dtype={"source_id": str})
        if len(dn) == len(df):
            min_sep = float(pd.to_numeric(dn["nearest_nbr_arcsec"], errors="coerce").min())
            assert math.isnan(min_sep) or min_sep > 0.02, f"Self-match in cached neighbors: min_sep={min_sep}"
            print(f"[2/6] Gaia 30\" neighbors cached: {len(dn)} rows (min sep={min_sep:.3f}\")")
            return dn

    records = [
        (
            str(sid),
            int(sid),
            float(ra),
            float(dec),
            float(gmag),
            float(plx) if pd.notna(plx) else float("nan"),
            float(plxe) if pd.notna(plxe) else float("nan"),
        )
        for sid, ra, dec, gmag, plx, plxe in zip(
            df["source_id"],
            df["ra"].to_numpy(float),
            df["dec"].to_numpy(float),
            df["phot_g_mean_mag"].to_numpy(float),
            df["parallax"].to_numpy(float),
            df["parallax_error"].to_numpy(float),
        )
    ]

    rad_deg = 30.0 / 3600.0
    out_rows: list[dict[str, Any]] = []
    batch_size = 15
    severity = {"CLEAN": 0, "BRIGHT_STAR_HALO_GLARE_30ARC": 1, "GAIA_WING_BLEND_6ARC": 2, "GAIA_NEIGHBOR_BLEND_2P5ARC": 3}

    for start in range(0, len(records), batch_size):
        batch = records[start : start + batch_size]
        clauses = [
            f"1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {rad_deg:.6f}))"
            for _, _, ra, dec, _, _, _ in batch
        ]
        q = f"SELECT source_id, ra, dec, phot_g_mean_mag, parallax, parallax_error FROM gaia.dr3lite WHERE {' OR '.join(clauses)}"
        r = _req_retry("POST", GAVO_TAP, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=60)
        cat = pd.read_csv(io.StringIO(r.text), dtype={"source_id": str})
        if cat.empty:
            cat_ints = np.array([], dtype=np.int64)
            cat_ra = np.array([], dtype=float)
            cat_dec = np.array([], dtype=float)
            cat_g = np.array([], dtype=float)
            cat_plx = np.array([], dtype=float)
            cat_plxe = np.array([], dtype=float)
        else:
            cat_ints = np.array([_parse_int_id(s) for s in cat["source_id"].tolist()], dtype=np.int64)
            cat_ra = pd.to_numeric(cat["ra"], errors="coerce").to_numpy(float)
            cat_dec = pd.to_numeric(cat["dec"], errors="coerce").to_numpy(float)
            cat_g = pd.to_numeric(cat["phot_g_mean_mag"], errors="coerce").to_numpy(float)
            cat_plx = pd.to_numeric(cat["parallax"], errors="coerce").to_numpy(float)
            cat_plxe = pd.to_numeric(cat["parallax_error"], errors="coerce").to_numpy(float)

        for sid_s, sid_i, ra_t, dec_t, g_t, plx_t, plxe_t in batch:
            if len(cat_ints) == 0:
                seps = np.array([], dtype=float)
                g_nb = np.array([], dtype=float)
                plx_nb = np.array([], dtype=float)
                plxe_nb = np.array([], dtype=float)
            else:
                not_self = cat_ints != sid_i
                seps_all = angular_sep_arcsec(cat_ra[not_self], cat_dec[not_self], ra_t, dec_t)
                m30 = seps_all <= 30.0
                seps = seps_all[m30]
                g_nb = cat_g[not_self][m30]
                plx_nb = cat_plx[not_self][m30]
                plxe_nb = cat_plxe[not_self][m30]

            n2p5 = int(np.sum(seps <= 2.5))
            n6 = int(np.sum(seps <= 6.0))
            n30 = int(len(seps))
            nearest_sep = float(np.min(seps)) if n30 else float("nan")
            nearest_dg = float(g_nb[int(np.argmin(seps))] - g_t) if n30 else float("nan")

            worst_cls = "CLEAN"
            worst_sep = float("nan")
            worst_g = float("nan")
            sirius_like = False
            for s_i, g_i, px_i, pxe_i in zip(seps, g_nb, plx_nb, plxe_nb):
                c_i = classify_bright_halo_contamination(g_t, float(s_i), float(g_i))
                if severity[c_i] > severity[worst_cls] or (
                    severity[c_i] == severity[worst_cls] and severity[c_i] > 0 and (not math.isfinite(worst_sep) or s_i < worst_sep)
                ):
                    worst_cls = c_i
                    worst_sep = float(s_i)
                    worst_g = float(g_i)
                if c_i != "CLEAN" and math.isfinite(plx_t) and math.isfinite(plxe_t) and math.isfinite(px_i) and math.isfinite(pxe_i):
                    comb_e = math.hypot(plxe_t, pxe_i)
                    if comb_e > 0.0 and abs(plx_t - px_i) / comb_e <= 3.0:
                        sirius_like = True

            out_rows.append({
                "source_id": sid_s,
                "n_gaia_nbr_2p5": n2p5,
                "n_gaia_nbr_6": n6,
                "n_gaia_nbr_30": n30,
                "nearest_nbr_arcsec": nearest_sep,
                "nearest_nbr_dg": nearest_dg,
                "halo_class": worst_cls,
                "halo_worst_sep_arcsec": worst_sep,
                "halo_worst_gmag": worst_g,
                "has_sirius_like_companion": sirius_like,
            })

        if (start // batch_size + 1) % 15 == 0 or start + batch_size >= len(records):
            print(f"  [GAVO 30\"] {min(start + batch_size, len(records))}/{len(records)} processed", flush=True)

    dn = pd.DataFrame(out_rows)
    min_sep = float(pd.to_numeric(dn["nearest_nbr_arcsec"], errors="coerce").min())
    assert math.isnan(min_sep) or min_sep > 0.02, f"Self-match detected in Gaia neighbors: min_sep={min_sep}"
    dn.to_csv(NEIGHBORS_CSV, index=False)
    print(f"[2/6] Gaia 30\" neighbors fetched: {len(dn)} rows (min sep={min_sep:.3f}\", halo!=CLEAN: {int((dn['halo_class'] != 'CLEAN').sum())})")
    return dn


def _extract_gf21_main(sid: str, _ra: float, _dec: float, rows: list[dict[str, str]]) -> dict[str, Any]:
    """Extract exact-GaiaEDR3 GF21 maincat match for one star."""
    blank = {
        "source_id": sid, "gf21_match": False, "gf21_wdjname": "", "gf21_pwd": "",
        "gf21_teff_h": "", "gf21_logg_h": "", "gf21_mass_h": "",
        "gf21_teff_he": "", "gf21_logg_he": "", "gf21_mass_he": "", "gf21_status": "ok_none",
    }
    if not rows:
        return blank
    sid_i = _parse_int_id(sid)
    exact = [r for r in rows if _parse_int_id(r.get("GaiaEDR3", "")) == sid_i]
    row = exact[0] if exact else rows[0]
    return {
        "source_id": sid,
        "gf21_match": bool(exact),
        "gf21_wdjname": row.get("WDJname", ""),
        "gf21_pwd": row.get("Pwd", ""),
        "gf21_teff_h": row.get("TeffH", ""),
        "gf21_logg_h": row.get("loggH", ""),
        "gf21_mass_h": row.get("MassH", ""),
        "gf21_teff_he": row.get("TeffHe", ""),
        "gf21_logg_he": row.get("loggHe", ""),
        "gf21_mass_he": row.get("MassHe", ""),
        "gf21_status": "ok_exact" if exact else "ok_nearby_only",
    }


def _extract_gf21_spec(sid: str, _ra: float, _dec: float, rows: list[dict[str, str]]) -> dict[str, Any]:
    """Extract exact-GaiaEDR3 GF21 SDSS spectroscopic classification."""
    blank = {"source_id": sid, "gf21_sdss_class": "", "gf21_sdss_sp": "", "gf21_spec_status": "ok_none"}
    if not rows:
        return blank
    sid_i = _parse_int_id(sid)
    exact = [r for r in rows if _parse_int_id(r.get("GaiaEDR3", "")) == sid_i]
    if not exact:
        return blank
    row = exact[0]
    return {
        "source_id": sid,
        "gf21_sdss_class": row.get("specClass", ""),
        "gf21_sdss_sp": row.get("Sp", ""),
        "gf21_spec_status": "ok_match",
    }


def _extract_culpan(sid: str, _ra: float, _dec: float, rows: list[dict[str, str]]) -> dict[str, Any]:
    """Extract exact-GaiaEDR3 Culpan+22 hot subdwarf candidate flag."""
    sid_i = _parse_int_id(sid)
    hit = any(_parse_int_id(r.get("GaiaEDR3", "")) == sid_i for r in rows)
    return {"source_id": sid, "culpan22_hotsd_match": hit, "culpan_status": "ok_match" if hit else "ok_none"}


def _extract_geier(sid: str, _ra: float, _dec: float, rows: list[dict[str, str]]) -> dict[str, Any]:
    """Extract nearest Geier+20 confirmed hot subdwarf match within 3 arcsec."""
    if not rows:
        return {"source_id": sid, "geier20_match": False, "geier20_name": "", "geier20_spclass": "", "geier_status": "ok_none"}
    row = rows[0]
    return {
        "source_id": sid,
        "geier20_match": True,
        "geier20_name": row.get("Name", ""),
        "geier20_spclass": row.get("SpClass", ""),
        "geier_status": "ok_match",
    }


def _extract_allwise(sid: str, ra_j: float, dec_j: float, rows: list[dict[str, str]]) -> dict[str, Any]:
    """Extract nearest AllWISE + 2MASS photometry match around J2000 coordinates."""
    blank = {
        "source_id": sid, "wise_match_sep_arcsec": "", "w1mpro": "", "w1sigmpro": "",
        "w2mpro": "", "w2sigmpro": "", "w3mpro": "", "j_m_2mass": "", "h_m_2mass": "",
        "k_m_2mass": "", "wise_status": "ok_none",
    }
    if not rows:
        return blank
    ra_c = pd.to_numeric([r.get("RAJ2000", "") for r in rows], errors="coerce")
    dec_c = pd.to_numeric([r.get("DEJ2000", "") for r in rows], errors="coerce")
    seps = angular_sep_arcsec(ra_c, dec_c, ra_j, dec_j)
    i_min = int(np.nanargmin(seps)) if np.any(np.isfinite(seps)) else 0
    row = rows[i_min]
    return {
        "source_id": sid,
        "wise_match_sep_arcsec": f"{float(seps[i_min]):.3f}" if math.isfinite(seps[i_min]) else "",
        "w1mpro": row.get("W1mag", ""),
        "w1sigmpro": row.get("e_W1mag", ""),
        "w2mpro": row.get("W2mag", ""),
        "w2sigmpro": row.get("e_W2mag", ""),
        "w3mpro": row.get("W3mag", ""),
        "j_m_2mass": row.get("Jmag", ""),
        "h_m_2mass": row.get("Hmag", ""),
        "k_m_2mass": row.get("Kmag", ""),
        "wise_status": "ok_match",
    }


def fetch_allwise_esa_tap(df: pd.DataFrame) -> pd.DataFrame:
    """Fetch AllWISE photometry via the official ESA Gaia DR3 integer-PK ``allwise_oid`` join."""
    if ALLWISE_CSV.exists() and ALLWISE_CSV.stat().st_size > 200:
        cached = pd.read_csv(ALLWISE_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
        n_err = int(cached["wise_status"].astype(str).str.startswith("err:").sum()) if "wise_status" in cached.columns else 0
        if len(cached) == len(df) and n_err == 0:
            n_hit = int(pd.to_numeric(cached["w1mpro"], errors="coerce").notna().sum())
            print(f"  [AllWISE ESA TAP] cached: {n_hit}/{len(cached)} matched, 0 errors", flush=True)
            return cached

    q = """
    SELECT v.source_id,
           aw_bn.angular_distance AS wise_match_sep_arcsec,
           aw.w1mpro, aw.w1mpro_error AS w1sigmpro,
           aw.w2mpro, aw.w2mpro_error AS w2sigmpro,
           aw.w3mpro
    FROM gaiadr3.vari_classifier_result v
    JOIN gaiadr3.allwise_best_neighbour aw_bn ON v.source_id = aw_bn.source_id
    JOIN gaiadr1.allwise_original_valid aw ON aw_bn.allwise_oid = aw.allwise_oid
    WHERE v.best_class_name = 'WD'
    """
    r = _req_retry("POST", ESA_TAP, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=90, retries=4)
    dw = pd.read_csv(io.StringIO(r.text), dtype={"source_id": str})
    dw["wise_match_sep_arcsec"] = pd.to_numeric(dw["wise_match_sep_arcsec"], errors="coerce")
    dw = dw.sort_values("wise_match_sep_arcsec").drop_duplicates(subset=["source_id"], keep="first")

    base = pd.DataFrame({"source_id": df["source_id"].astype(str)})
    out = base.merge(dw, on="source_id", how="left")
    out["wise_status"] = np.where(pd.to_numeric(out["w1mpro"], errors="coerce").notna(), "ok_match", "ok_none")
    out.to_csv(ALLWISE_CSV, index=False)
    n_hit = int(pd.to_numeric(out["w1mpro"], errors="coerce").notna().sum())
    print(f"  [AllWISE ESA TAP] fetched: {n_hit}/{len(out)} matched, 0 errors", flush=True)
    return out


def _extract_vsx(sid: str, ra_j: float, dec_j: float, rows: list[dict[str, str]]) -> dict[str, Any]:
    """Extract AAVSO VSX match within 5 arcsec, preferring independent entries over Gaia auto-copies."""
    blank = {
        "source_id": sid, "vsx_name": "", "vsx_type": "", "vsx_period_d": "",
        "vsx_sep_arcsec": "", "vsx_provenance": "NOT_IN_VSX", "vsx_status": "ok_none",
    }
    if not rows:
        return blank
    ra_c = pd.to_numeric([r.get("RAJ2000", "") for r in rows], errors="coerce")
    dec_c = pd.to_numeric([r.get("DEJ2000", "") for r in rows], errors="coerce")
    seps = angular_sep_arcsec(ra_c, dec_c, ra_j, dec_j)
    provs = [classify_vsx_provenance(r.get("Name", "")) for r in rows]
    indep_idx = [i for i, p in enumerate(provs) if p == "VSX_INDEPENDENT" and math.isfinite(seps[i])]
    if indep_idx:
        best_i = min(indep_idx, key=lambda i: seps[i])
    else:
        best_i = int(np.nanargmin(seps)) if np.any(np.isfinite(seps)) else 0
    row = rows[best_i]
    nm = row.get("Name", "")
    return {
        "source_id": sid,
        "vsx_name": nm,
        "vsx_type": row.get("Type", ""),
        "vsx_period_d": row.get("Period", ""),
        "vsx_sep_arcsec": f"{float(seps[best_i]):.3f}" if math.isfinite(seps[best_i]) else "",
        "vsx_provenance": classify_vsx_provenance(nm),
        "vsx_status": "ok_match",
    }


def fetch_guidry21_matches(df: pd.DataFrame) -> pd.DataFrame:
    """Download Guidry+21 (``J/ApJ/912/125`` table5 & table6) once and match all 910 candidates."""
    for path, tbl in ((GUIDRY_T5_TSV, "J/ApJ/912/125/table5"), (GUIDRY_T6_TSV, "J/ApJ/912/125/table6")):
        if not path.exists() or path.stat().st_size < 100:
            r = _req_retry("GET", VIZIER_HARVARD, params={"-source": tbl, "-out.max": "unlimited"}, timeout=60, retries=3)
            path.write_text(r.text, encoding="utf-8")

    g_frames = []
    for path in (GUIDRY_T5_TSV, GUIDRY_T6_TSV):
        t = _parse_vizier_tsv(path.read_text(encoding="utf-8", errors="replace"))
        if not t.empty:
            g_frames.append(t)
    if g_frames:
        cat = pd.concat(g_frames, ignore_index=True)
    else:
        cat = pd.DataFrame()

    g_ra = pd.to_numeric(cat.get("RA_ICRS", pd.Series(dtype=str)), errors="coerce").to_numpy(float) if not cat.empty else np.array([])
    g_dec = pd.to_numeric(cat.get("DE_ICRS", pd.Series(dtype=str)), errors="coerce").to_numpy(float) if not cat.empty else np.array([])
    g_ids = np.array([_parse_int_id(v) for v in cat.get("Gaia", pd.Series(dtype=str)).tolist()], dtype=np.int64) if not cat.empty and "Gaia" in cat.columns else np.array([], dtype=np.int64)

    rows = []
    for sid, ra_g, dec_g in zip(df["source_id"].astype(str), df["ra"].to_numpy(float), df["dec"].to_numpy(float)):
        sid_i = _parse_int_id(sid)
        hit_i = -1
        if len(g_ids):
            eq = np.where(g_ids == sid_i)[0]
            if len(eq):
                hit_i = int(eq[0])
        if hit_i < 0 and len(g_ra):
            seps = angular_sep_arcsec(g_ra, g_dec, ra_g, dec_g)
            ok = np.isfinite(seps)
            if np.any(ok):
                i_min = int(np.nanargmin(seps))
                if seps[i_min] <= 3.0:
                    hit_i = i_min
        if hit_i >= 0:
            r_g = cat.iloc[hit_i]
            rows.append({
                "source_id": sid,
                "guidry21_match": True,
                "guidry21_wd": str(r_g.get("WD", "")).strip(),
                "guidry21_class": str(r_g.get("Class", "")).strip(),
            })
        else:
            rows.append({"source_id": sid, "guidry21_match": False, "guidry21_wd": "", "guidry21_class": ""})

    dg = pd.DataFrame(rows)
    dg.to_csv(GUIDRY_CSV, index=False)
    print(f"  [Guidry+21] matched: {int(dg['guidry21_match'].sum())}/{len(dg)}", flush=True)
    return dg


def _locate_ztf_cache(sid: str) -> tuple[Path | None, str]:
    """Locate an already-downloaded SNAD ZTF CSV in c014, c008, or c009."""
    p14 = ZTF_DIR / f"{sid}.csv"
    if p14.exists() and p14.stat().st_size > 20:
        return p14, "cached"
    p8 = C008_ZTF_DIR / f"{sid}.csv"
    if p8.exists() and p8.stat().st_size > 20:
        return p8, "reused_c008_c009"
    p9 = C009_ZTF_DIR / f"{sid}.csv"
    if p9.exists() and p9.stat().st_size > 20:
        return p9, "reused_c008_c009"
    return None, "missing"


def _download_one_ztf(item: tuple[str, float, float, float, float]) -> tuple[str, str]:
    """Download one missing unclipped SNAD ZTF DR curve to ``c014/data/raw/ztf``."""
    sid, ra_g, dec_g, pmra, pmdec = item
    ra_z, dec_z = propagate_ra_dec(ra_g, dec_g, pmra, pmdec, GAIA_DR3_EPOCH_MJD, ZTF_MEAN_EPOCH_MJD)
    params = {"ra": f"{ra_z:.6f}", "dec": f"{dec_z:.6f}", "radius_arcsec": "3.0"}
    out_p = ZTF_DIR / f"{sid}.csv"
    try:
        r = _req_retry("GET", ZTF_SNAD_URL, params=params, timeout=45, retries=4)
        js = r.json()
        lines = ["oid,mjd,mag,magerr,catflags,filtercode,ra,dec"]
        for oid, obj in js.items():
            meta = obj.get("meta", {})
            filt = str(meta.get("filter", "")).strip()
            coord = meta.get("coord", {})
            o_ra = coord.get("ra", ra_z)
            o_dec = coord.get("dec", dec_z)
            for pt in obj.get("lc", []):
                lines.append(f"{oid},{pt['mjd']},{pt['mag']},{pt['magerr']},0,{filt},{o_ra},{o_dec}")
        tmp = out_p.with_suffix(".tmp")
        tmp.write_text("\n".join(lines) + "\n", encoding="utf-8")
        tmp.replace(out_p)
        return sid, "ok"
    except Exception as exc:
        return sid, f"err:{type(exc).__name__}"


def _analyze_one_ztf_worker(args: tuple[str, str, str, float, float, float, float]) -> dict[str, Any]:
    """Worker process analyzing one cached ZTF CSV curve with dual-regime LS + homoscedastic BLS."""
    sid, path_s, status, ra_g, dec_g, pmra, pmdec = args
    df_z = None
    if path_s:
        p = Path(path_s)
        if p.exists() and p.stat().st_size > 20:
            try:
                df_z = pd.read_csv(p, dtype={"oid": str})
            except Exception:
                df_z = None
    m = analyze_ztf_wd_curve(df_z, ra_g, dec_g, pmra, pmdec, max_sep_arcsec=2.0)
    m["source_id"] = sid
    m["ztf_status"] = status
    return m


def fetch_and_analyze_ztf(df: pd.DataFrame) -> pd.DataFrame:
    """Reuse c008/c009 ZTF caches, fetch missing ``dec > -28`` curves, and analyze with 12 workers."""
    ZTF_DIR.mkdir(parents=True, exist_ok=True)
    if ZTF_METRICS_CSV.exists() and ZTF_METRICS_CSV.stat().st_size > 1000:
        cached = pd.read_csv(ZTF_METRICS_CSV, dtype={"source_id": str})
        n_err = int(cached["ztf_status"].astype(str).str.startswith("err:").sum())
        if len(cached) == len(df) and n_err == 0:
            print(f"[5/6] ZTF metrics cached: {len(cached)} rows, 0 errors")
            return cached

    status_map: dict[str, tuple[str, str]] = {}
    to_download: list[tuple[str, float, float, float, float]] = []
    for sid, ra_g, dec_g, pmra, pmdec in zip(
        df["source_id"].astype(str),
        df["ra"].to_numpy(float),
        df["dec"].to_numpy(float),
        df["pmra"].fillna(0.0).to_numpy(float),
        df["pmdec"].fillna(0.0).to_numpy(float),
    ):
        if dec_g <= -28.0:
            status_map[sid] = ("", "out_of_footprint")
            continue
        p_hit, st = _locate_ztf_cache(sid)
        if p_hit is not None:
            status_map[sid] = (str(p_hit), st)
        else:
            to_download.append((sid, float(ra_g), float(dec_g), float(pmra), float(pmdec)))

    n_reused = sum(1 for _, st in status_map.values() if st == "reused_c008_c009")
    print(f"[5/6] ZTF cache reuse: {n_reused} from c008/c009, {len(to_download)} to fetch from SNAD", flush=True)

    if to_download:
        with ThreadPoolExecutor(max_workers=4) as ex:
            futs = [ex.submit(_download_one_ztf, it) for it in to_download]
            done = 0
            for fut in as_completed(futs):
                sid, st = fut.result()
                p_new = str(ZTF_DIR / f"{sid}.csv") if st == "ok" else ""
                status_map[sid] = (p_new, st)
                done += 1
                if done % 50 == 0 or done == len(to_download):
                    print(f"  [SNAD ZTF] {done}/{len(to_download)} downloaded", flush=True)

    jobs = [
        (
            sid,
            status_map[sid][0],
            status_map[sid][1],
            float(ra_g),
            float(dec_g),
            float(pmra),
            float(pmdec),
        )
        for sid, ra_g, dec_g, pmra, pmdec in zip(
            df["source_id"].astype(str),
            df["ra"].to_numpy(float),
            df["dec"].to_numpy(float),
            df["pmra"].fillna(0.0).to_numpy(float),
            df["pmdec"].fillna(0.0).to_numpy(float),
        )
    ]
    print(f"  [ZTF analyze] Running dual-regime LS + homoscedastic BLS on {len(jobs)} stars (12 workers)...", flush=True)
    t0 = time.time()
    out_rows: list[dict[str, Any]] = []
    with ProcessPoolExecutor(max_workers=12) as pool:
        futs = [pool.submit(_analyze_one_ztf_worker, jb) for jb in jobs]
        done = 0
        for fut in as_completed(futs):
            out_rows.append(fut.result())
            done += 1
            if done % 150 == 0 or done == len(jobs):
                print(f"  [ZTF analyze] {done}/{len(jobs)} done ({time.time() - t0:.1f}s)", flush=True)

    dz = pd.DataFrame(out_rows)
    dz.to_csv(ZTF_METRICS_CSV, index=False)
    n_err = int(dz["ztf_status"].astype(str).str.startswith("err:").sum())
    n_pts = int((dz["n_ztf_tot"] > 0).sum())
    n_in = int((dz["ztf_status"] != "out_of_footprint").sum())
    print(f"[5/6] ZTF DR done: {n_pts}/{n_in} dec>-28 stars with ZTF points, {n_err} errors ({time.time() - t0:.1f}s)", flush=True)
    return dz


def main() -> None:
    """Execute complete Phase 1 fetch, crossmatch, dual-regime ZTF analysis, and forensic summary."""
    PROC_DIR.mkdir(parents=True, exist_ok=True)
    df_g = fetch_gaia_ml_wd_sample()
    df_n = fetch_gaia_neighbors_30arcsec(df_g)

    print("[3/6] Batch-fetching Harvard VizieR reference catalogs (GF21, Culpan+22, Geier+20, Guidry+21, AllWISE, VSX)...", flush=True)
    df_gf_main = _fetch_vizier_batch("GF21 maincat", df_g, GF21_MAIN_CSV, "J/MNRAS/508/3877/maincat", 5.0, False, _extract_gf21_main)
    df_gf_spec = _fetch_vizier_batch("GF21 sdssspec", df_g, GF21_SPEC_CSV, "J/MNRAS/508/3877/sdssspec", 5.0, False, _extract_gf21_spec)
    df_culpan = _fetch_vizier_batch("Culpan+22 hotsd", df_g, CULPAN_CSV, "J/A+A/662/A40/hotsd", 5.0, False, _extract_culpan)
    df_geier = _fetch_vizier_batch("Geier+20 sdcatdr2", df_g, GEIER_CSV, "J/A+A/635/A193/sdcatdr2", 3.0, True, _extract_geier)
    df_guidry = fetch_guidry21_matches(df_g)
    df_wise = fetch_allwise_esa_tap(df_g)
    df_vsx = _fetch_vizier_batch(
        "AAVSO VSX",
        df_g,
        VSX_CSV,
        "B/vsx/vsx",
        5.0,
        True,
        _extract_vsx,
        chunk_size=100,
        columns=["Name", "Type", "Period", "RAJ2000", "DEJ2000"],
    )

    df_z = fetch_and_analyze_ztf(df_g)

    merged = df_g.copy()
    for part in (df_n, df_gf_main, df_gf_spec, df_culpan, df_geier, df_guidry, df_wise, df_vsx, df_z):
        p = part.copy()
        p["source_id"] = p["source_id"].astype(str)
        merged = merged.merge(p, on="source_id", how="left")

    assert len(merged) == len(df_g), f"Merge changed row count: {len(merged)} vs {len(df_g)}"

    # Derived colors & instability strip membership
    for col in ("w1mpro", "w2mpro", "w3mpro", "j_m_2mass", "h_m_2mass", "k_m_2mass", "gf21_pwd", "gf21_teff_h", "gf21_logg_h", "gf21_mass_h", "gf21_teff_he", "gf21_logg_he", "gf21_mass_he"):
        if col in merged.columns:
            merged[col] = pd.to_numeric(merged[col], errors="coerce")
    merged["w1_w2"] = merged["w1mpro"] - merged["w2mpro"]
    merged["g_w1"] = pd.to_numeric(merged["phot_g_mean_mag"], errors="coerce") - merged["w1mpro"]
    if {"j_m_2mass", "k_m_2mass"}.issubset(merged.columns):
        merged["j_k"] = merged["j_m_2mass"] - merged["k_m_2mass"]
    else:
        merged["j_k"] = np.nan
    merged["instability_strip"] = [
        classify_wd_instability_strip(th, the, lh, mg, br)
        for th, the, lh, mg, br in zip(
            merged["gf21_teff_h"],
            merged["gf21_teff_he"],
            merged["gf21_logg_h"],
            merged["abs_mag_g"],
            merged["bp_rp"],
        )
    ]

    merged.to_csv(MERGED_CSV, index=False)

    # Forensic diagnostics
    n_tot = int(len(merged))
    has_ztf = pd.to_numeric(merged["n_ztf_tot"], errors="coerce").fillna(0) >= 30
    chi2_t = pd.to_numeric(merged["ztf_chi2_trim_comb"], errors="coerce")
    chi2_min = pd.to_numeric(merged["ztf_chi2_trim_min_dual"], errors="coerce")
    bls_lono = pd.to_numeric(merged["ztf_bls_snr_lono"], errors="coerce")
    bls_nin = pd.to_numeric(merged["ztf_bls_n_in"], errors="coerce").fillna(0)
    orb_fap = pd.to_numeric(merged["ztf_orb_ls_log10_fap"], errors="coerce")
    puls_fap = pd.to_numeric(merged["ztf_puls_log10_fap"], errors="coerce")
    guidry_m = merged["guidry21_match"].astype(str).str.lower().isin(["true", "1", "1.0"])
    guidry_ztf = guidry_m & has_ztf
    guidry_det_chi2 = int((guidry_ztf & (chi2_t >= 2.0)).sum())
    guidry_det_puls = int((guidry_ztf & (puls_fap <= -2.0)).sum())
    indep_vsx = merged[merged["vsx_provenance"] == "VSX_INDEPENDENT"]

    summary = {
        "n_total": n_tot,
        "fetch_coverage": {
            "gaia_neighbors_30arcsec": int(len(df_n)),
            "gf21_exact_matches": int(merged["gf21_match"].astype(str).str.lower().isin(["true", "1", "1.0"]).sum()),
            "gf21_sdss_spec_matches": int((merged["gf21_sdss_class"].fillna("").astype(str).str.strip() != "").sum()),
            "culpan22_hotsd_matches": int(merged["culpan22_hotsd_match"].astype(str).str.lower().isin(["true", "1", "1.0"]).sum()),
            "geier20_hotsd_matches": int(merged["geier20_match"].astype(str).str.lower().isin(["true", "1", "1.0"]).sum()),
            "guidry21_matches": int(guidry_m.sum()),
            "allwise_matched": int(merged["w1mpro"].notna().sum()),
            "ztf_in_footprint_dec_gt_m28": int((merged["ztf_status"] != "out_of_footprint").sum()),
            "ztf_with_points": int((pd.to_numeric(merged["n_ztf_tot"], errors="coerce").fillna(0) > 0).sum()),
            "ztf_ge30_epochs": int(has_ztf.sum()),
            "ztf_errors": int(merged["ztf_status"].astype(str).str.startswith("err:").sum()),
            "gf21_errors": int(merged["gf21_status"].astype(str).str.startswith("err:").sum()),
            "gf21_spec_errors": int(merged["gf21_spec_status"].astype(str).str.startswith("err:").sum()),
            "culpan_errors": int(merged["culpan_status"].astype(str).str.startswith("err:").sum()),
            "geier_errors": int(merged["geier_status"].astype(str).str.startswith("err:").sum()),
            "wise_errors": int(merged["wise_status"].astype(str).str.startswith("err:").sum()),
            "vsx_errors": int(merged["vsx_status"].astype(str).str.startswith("err:").sum()),
        },
        "vsx_provenance": merged["vsx_provenance"].value_counts().to_dict(),
        "vsx_independent_top_types": indep_vsx["vsx_type"].fillna("").astype(str).value_counts().head(25).to_dict(),
        "gf21_sdss_top_classes": merged["gf21_sdss_class"].fillna("").astype(str).replace("", "(none)").value_counts().head(15).to_dict(),
        "instability_strip_counts": merged["instability_strip"].value_counts().to_dict(),
        "halo_class_counts": merged["halo_class"].value_counts().to_dict(),
        "n_sirius_like_companions": int(merged["has_sirius_like_companion"].astype(str).str.lower().isin(["true", "1", "1.0"]).sum()),
        "n_luminous_outliers_mg_lt_8p5": int((pd.to_numeric(merged["abs_mag_g"], errors="coerce") < 8.5).sum()),
        "n_in_qso_candidates": int(merged["in_qso_candidates"].astype(str).str.lower().isin(["true", "1", "1.0"]).sum()),
        "ztf_variability_diagnostics": {
            "n_ztf_ge30": int(has_ztf.sum()),
            "n_bls_strong_lono10_nin4": int((has_ztf & (bls_lono >= 10.0) & (bls_nin >= 4)).sum()),
            "n_orb_ls_fap_lt_1e6": int((has_ztf & (orb_fap <= -6.0)).sum()),
            "n_puls_ls_fap_lt_1e4": int((has_ztf & (puls_fap <= -4.0)).sum()),
            "n_puls_ls_fap_lt_1e6": int((has_ztf & (puls_fap <= -6.0)).sum()),
            "n_chi2_trim_ge3": int((has_ztf & (chi2_t >= 3.0)).sum()),
            "n_chi2_trim_dual_ge3": int((has_ztf & (chi2_min >= 3.0)).sum()),
            "n_flat_chi2_trim_lt_1p5": int((has_ztf & (chi2_t < 1.5)).sum()),
            "guidry21_in_ztf_ge30": int(guidry_ztf.sum()),
            "guidry21_det_chi2_ge2": guidry_det_chi2,
            "guidry21_det_puls_fap_lt_1e2": guidry_det_puls,
        },
    }
    SUMMARY_JSON.write_text(json.dumps(sanitize_json(summary), indent=2, allow_nan=False) + "\n", encoding="utf-8")

    print("\n=== PHASE 1 FORENSIC SUMMARY (N = 910 ALL-SKY GAIA DR3 ML 'WD') ===")
    print("Fetch coverage:", summary["fetch_coverage"])
    print("VSX provenance:", summary["vsx_provenance"])
    print("Top independent VSX types:", summary["vsx_independent_top_types"])
    print("GF21 SDSS specClass:", summary["gf21_sdss_top_classes"])
    print("Instability strip:", summary["instability_strip_counts"])
    print("Halo classes:", summary["halo_class_counts"])
    print("Sirius-like wide binaries:", summary["n_sirius_like_companions"])
    print("Luminous outliers (M_G < 8.5):", summary["n_luminous_outliers_mg_lt_8p5"])
    print("ZTF variability diagnostics:", summary["ztf_variability_diagnostics"])
    print(f"\nSaved:\n  {MERGED_CSV}\n  {SUMMARY_JSON}")


if __name__ == "__main__":
    main()
