"""Phase 1: Fetch, cache, and crossmatch all 153 all-sky Gaia DR3 ML RCB candidates.

Crossmatches ``gaiadr3.vari_classifier_result`` (``best_class_name = 'RCB'``) against:
1. Gaia DR3 (``gaia_source``, ``vari_summary``, ``vari_long_period_variable``, ``vari_eclipsing_binary``)
2. Gaia DR3 neighbors within 30 arcsec (GAVO ``gaia.dr3lite``) for WISE-blend & halo checks
3. Harvard VizieR AllWISE (``II/328/allwise``) + 2MASS photometry (5 arcsec radius around J2000 coordinates)
4. IRSA 10.5-year NEOWISE-R single-exposure IR light curves (visit-median & LPV LS metrics)
5. Unclipped SNAD ZTF DR optical light curves for ``dec > -28 deg``
6. Tisserand et al. (2020 ``J/A+A/635/A14``, 2022 ``J/A+A/667/A83``) and Harvard VizieR AAVSO VSX

Outputs ``data/processed/c013_phase1_raw_merged.csv`` and ``data/processed/phase1_summary.json``.
"""

from __future__ import annotations

import io
import json
import math
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import requests
from astropy.io import ascii as astro_ascii

from rcb_vetting_math import (
    GAIA_DR3_EPOCH_MJD,
    J2000_EPOCH_MJD,
    ZTF_MEAN_EPOCH_MJD,
    angular_sep_arcsec,
    classify_vsx_provenance,
    compute_neowise_metrics,
    compute_ztf_rcb_metrics,
    in_magellanic_cloud,
    propagate_ra_dec,
    sanitize_json,
)

C013_ROOT = Path(__file__).resolve().parents[1]
RAW_DIR = C013_ROOT / "data" / "raw"
NEO_DIR = RAW_DIR / "neowise"
ZTF_DIR = RAW_DIR / "ztf"
PROC_DIR = C013_ROOT / "data" / "processed"

GAIA_SAMPLE_CSV = RAW_DIR / "gaia_rcb_sample.csv"
NEIGHBORS_CSV = RAW_DIR / "gaia_neighbors_30arcsec.csv"
ALLWISE_CSV = RAW_DIR / "allwise_rcb.csv"
T2020_TSV = RAW_DIR / "tisserand2020.tsv"
T2022_TSV = RAW_DIR / "tisserand2022.tsv"
VSX_CSV = RAW_DIR / "vsx_rcb_matches.csv"

MERGED_CSV = PROC_DIR / "c013_phase1_raw_merged.csv"
SUMMARY_JSON = PROC_DIR / "phase1_summary.json"

ESA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
GAVO_TAP = "https://dc.g-vo.org/tap/sync"
IRSA_GATOR_URL = "https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query"
VIZIER_HARVARD = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
ZTF_SNAD_URL = "https://db.ztf.snad.space/api/v3/data/latest/circle/full/json"
MJD_MID_NEOWISE = 58650.0  # ~2019.5 midpoint of NEOWISE-R
EMPTY_NEO_HEADER = "ra,dec,mjd,w1mpro,w1sigmpro,w2mpro,w2sigmpro,qual_frame,qi_fact,saa_sep,moon_masked,cc_flags\n"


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


def fetch_gaia_rcb_sample() -> pd.DataFrame:
    """Fetch and cache the exact 153-star Gaia DR3 ML RCB sample with variability tables."""
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    if GAIA_SAMPLE_CSV.exists() and GAIA_SAMPLE_CSV.stat().st_size > 1000:
        df = pd.read_csv(GAIA_SAMPLE_CSV, dtype={"source_id": str})
        print(f"[1/6] Gaia DR3 RCB sample cached: {len(df)} rows")
        return df

    q_count = "SELECT COUNT(*) AS n FROM gaiadr3.vari_classifier_result WHERE best_class_name = 'RCB'"
    rc = _req_retry("POST", ESA_TAP, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_count}, timeout=60)
    expected_n = int(pd.read_csv(io.StringIO(rc.text)).iloc[0, 0])

    q = """
    SELECT v.source_id, v.best_class_score,
           g.ra, g.dec, g.l, g.b, g.pmra, g.pmdec,
           g.parallax, g.parallax_over_error,
           g.phot_g_mean_mag, g.bp_rp, g.phot_bp_rp_excess_factor,
           g.ruwe, g.astrometric_excess_noise,
           g.in_qso_candidates, g.in_galaxy_candidates,
           g.non_single_star, g.has_xp_continuous,
           s.num_selected_g_fov, s.median_mag_g_fov,
           s.min_mag_g_fov, s.max_mag_g_fov,
           s.range_mag_g_fov, s.iqr_mag_g_fov,
           s.std_dev_mag_g_fov, s.skewness_mag_g_fov,
           lpv.frequency AS lpv_freq, lpv.frequency_error AS lpv_freq_err,
           lpv.amplitude AS lpv_amp, lpv.is_cstar AS lpv_is_cstar,
           eb.frequency AS eb_freq, eb.global_ranking AS eb_rank
    FROM gaiadr3.vari_classifier_result v
    JOIN gaiadr3.gaia_source g ON v.source_id = g.source_id
    LEFT JOIN gaiadr3.vari_summary s ON v.source_id = s.source_id
    LEFT JOIN gaiadr3.vari_long_period_variable lpv ON v.source_id = lpv.source_id
    LEFT JOIN gaiadr3.vari_eclipsing_binary eb ON v.source_id = eb.source_id
    WHERE v.best_class_name = 'RCB'
    """
    r = _req_retry("POST", ESA_TAP, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=120)
    df = pd.read_csv(io.StringIO(r.text), dtype={"source_id": str})
    df = df.drop_duplicates(subset=["source_id"]).reset_index(drop=True)
    if len(df) != expected_n:
        raise AssertionError(f"Gaia RCB count mismatch: got {len(df)}, expected {expected_n}")

    # Propagate exact J2000 coordinates and compute sky region & absolute G magnitude.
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
    df["sky_region"] = [in_magellanic_cloud(float(a), float(d)) for a, d in zip(df["ra"].to_numpy(float), df["dec"].to_numpy(float))]
    plx = df["parallax"].to_numpy(float)
    gmag = df["phot_g_mean_mag"].to_numpy(float)
    plx_snr = df["parallax_over_error"].to_numpy(float)
    df["dist_pc"] = np.where((plx > 0) & (plx_snr >= 5.0), 1000.0 / plx, np.nan)
    df["abs_mag_g"] = np.where((plx > 0) & (plx_snr >= 5.0), gmag + 5.0 * np.log10(plx) - 10.0, np.nan)

    df.to_csv(GAIA_SAMPLE_CSV, index=False)
    print(f"[1/6] Gaia DR3 RCB sample fetched: {len(df)} rows (expected {expected_n})")
    return df


def fetch_gaia_neighbors_30arcsec(df: pd.DataFrame) -> pd.DataFrame:
    """Query GAVO ``gaia.dr3lite`` for all Gaia neighbors within 30 arcsec of each target."""
    if NEIGHBORS_CSV.exists() and NEIGHBORS_CSV.stat().st_size > 200:
        dn = pd.read_csv(NEIGHBORS_CSV, dtype={"source_id": str})
        if len(dn) == len(df):
            print(f"[2/6] Gaia 30\" neighbors cached: {len(dn)} rows")
            return dn

    records = [
        (
            str(sid),
            int(sid),
            float(ra),
            float(dec),
            float(gmag),
        )
        for sid, ra, dec, gmag in zip(
            df["source_id"], df["ra"].to_numpy(float), df["dec"].to_numpy(float), df["phot_g_mean_mag"].to_numpy(float)
        )
    ]

    rad_deg = 30.0 / 3600.0
    out_rows: list[dict[str, Any]] = []
    batch_size = 15
    for start in range(0, len(records), batch_size):
        batch = records[start : start + batch_size]
        clauses = [f"1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {rad_deg:.6f}))" for _, _, ra, dec, _ in batch]
        q = f"SELECT source_id, ra, dec, phot_g_mean_mag, parallax FROM gaia.dr3lite WHERE {' OR '.join(clauses)}"
        r = _req_retry("POST", GAVO_TAP, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=60)
        cat = pd.read_csv(io.StringIO(r.text), dtype={"source_id": str})
        if cat.empty:
            cat_sids = np.array([], dtype=object)
            cat_ra = np.array([], dtype=float)
            cat_dec = np.array([], dtype=float)
            cat_g = np.array([], dtype=float)
        else:
            cat_sids = cat["source_id"].astype(str).to_numpy()
            cat_ra = pd.to_numeric(cat["ra"], errors="coerce").to_numpy(float)
            cat_dec = pd.to_numeric(cat["dec"], errors="coerce").to_numpy(float)
            cat_g = pd.to_numeric(cat["phot_g_mean_mag"], errors="coerce").to_numpy(float)

        for sid_s, sid_i, ra_t, dec_t, g_t in batch:
            if len(cat_sids) == 0:
                seps = np.array([], dtype=float)
                dgs = np.array([], dtype=float)
            else:
                not_self = np.array([int(s) != sid_i for s in cat_sids], dtype=bool)
                seps = angular_sep_arcsec(cat_ra[not_self], cat_dec[not_self], ra_t, dec_t)
                dgs = cat_g[not_self] - g_t
            m30 = seps <= 30.0
            m6 = seps <= 6.0
            seps30, dgs30 = seps[m30], dgs[m30]
            dgs6 = dgs[m6]
            nearest_sep = float(np.min(seps30)) if len(seps30) else float("nan")
            nearest_dg = float(dgs30[int(np.argmin(seps30))]) if len(seps30) else float("nan")
            b6_dg = float(np.nanmin(dgs6)) if np.any(np.isfinite(dgs6)) else float("nan")
            b30_dg = float(np.nanmin(dgs30)) if np.any(np.isfinite(dgs30)) else float("nan")
            out_rows.append({
                "source_id": sid_s,
                "n_gaia_nbr_6arcsec": int(np.sum(m6)),
                "n_gaia_nbr_30arcsec": int(np.sum(m30)),
                "nearest_nbr_arcsec": nearest_sep,
                "nearest_nbr_dg": nearest_dg,
                "brightest_6arcsec_dg": b6_dg,
                "brightest_30arcsec_dg": b30_dg,
            })

    dn = pd.DataFrame(out_rows)
    dn.to_csv(NEIGHBORS_CSV, index=False)
    print(f"[2/6] Gaia 30\" neighbors fetched: {len(dn)} rows (6\" blends: {int((dn['n_gaia_nbr_6arcsec'] > 0).sum())})")
    return dn


def _fetch_one_allwise(item: tuple[str, float, float]) -> dict[str, Any]:
    """Fetch nearest Harvard VizieR ``II/328/allwise`` (+ 2MASS) row within 5 arcsec of J2000."""
    sid, ra_j, dec_j = item
    blank = {"source_id": sid, "wise_match_sep_arcsec": float("nan")}
    try:
        r = _req_retry(
            "GET",
            VIZIER_HARVARD,
            params={
                "-source": "II/328/allwise",
                "-c": f"{ra_j:.6f} {dec_j:.6f}",
                "-c.rs": "5",
                "-out.max": "5",
                "-out": "AllWISE,RAJ2000,DEJ2000,W1mag,e_W1mag,W2mag,e_W2mag,W3mag,e_W3mag,W4mag,e_W4mag,ccf,ex,qph,Jmag,Hmag,Kmag",
            },
            timeout=30,
            retries=4,
        )
        cat = _parse_vizier_tsv(r.text)
        if cat.empty:
            return blank
        ra_c = pd.to_numeric(cat.get("RAJ2000"), errors="coerce").to_numpy(float)
        dec_c = pd.to_numeric(cat.get("DEJ2000"), errors="coerce").to_numpy(float)
        seps = angular_sep_arcsec(ra_c, dec_c, ra_j, dec_j)
        i_min = int(np.nanargmin(seps)) if np.any(np.isfinite(seps)) else 0
        row = cat.iloc[i_min]
        return {
            "source_id": sid,
            "wise_designation": str(row.get("AllWISE", "")).strip(),
            "wise_match_sep_arcsec": float(seps[i_min]) if math.isfinite(seps[i_min]) else float("nan"),
            "wise_ra": float(ra_c[i_min]) if math.isfinite(ra_c[i_min]) else float("nan"),
            "wise_dec": float(dec_c[i_min]) if math.isfinite(dec_c[i_min]) else float("nan"),
            "w1mpro": row.get("W1mag"),
            "w1sigmpro": row.get("e_W1mag"),
            "w2mpro": row.get("W2mag"),
            "w2sigmpro": row.get("e_W2mag"),
            "w3mpro": row.get("W3mag"),
            "w3sigmpro": row.get("e_W3mag"),
            "w4mpro": row.get("W4mag"),
            "w4sigmpro": row.get("e_W4mag"),
            "wise_cc_flags": str(row.get("ccf", "")).strip(),
            "wise_ext_flg": row.get("ex"),
            "wise_ph_qual": str(row.get("qph", "")).strip(),
            "j_m_2mass": row.get("Jmag"),
            "h_m_2mass": row.get("Hmag"),
            "k_m_2mass": row.get("Kmag"),
        }
    except Exception as exc:
        print(f"  [WARN] AllWISE err {sid}: {exc}", flush=True)
        blank["wise_error"] = type(exc).__name__
        return blank


def fetch_allwise(df: pd.DataFrame) -> pd.DataFrame:
    """Fetch and cache Harvard VizieR AllWISE (``II/328/allwise``) + 2MASS photometry for all 153 candidates."""
    if ALLWISE_CSV.exists() and ALLWISE_CSV.stat().st_size > 200:
        da = pd.read_csv(ALLWISE_CSV, dtype={"source_id": str})
        if len(da) == len(df):
            print(f"[3/6] Harvard VizieR AllWISE (II/328/allwise) cached: {int(da['w1mpro'].notna().sum())}/{len(da)} matched")
            return da

    items = list(zip(df["source_id"].astype(str), df["ra_j2000"].to_numpy(float), df["dec_j2000"].to_numpy(float)))
    rows: list[dict[str, Any]] = []
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(_fetch_one_allwise, it) for it in items]
        for fut in as_completed(futs):
            rows.append(fut.result())
    da = pd.DataFrame(rows)
    for col in ("w1mpro", "w2mpro", "w3mpro", "w4mpro", "j_m_2mass", "h_m_2mass", "k_m_2mass"):
        if col in da.columns:
            da[col] = pd.to_numeric(da[col], errors="coerce")
    da["w1_w2"] = da.get("w1mpro", np.nan) - da.get("w2mpro", np.nan)
    da["w2_w3"] = da.get("w2mpro", np.nan) - da.get("w3mpro", np.nan)
    da["w3_w4"] = da.get("w3mpro", np.nan) - da.get("w4mpro", np.nan)
    da["j_k"] = da.get("j_m_2mass", np.nan) - da.get("k_m_2mass", np.nan)
    da["k_w2"] = da.get("k_m_2mass", np.nan) - da.get("w2mpro", np.nan)
    da.to_csv(ALLWISE_CSV, index=False)
    print(f"[3/6] Harvard VizieR AllWISE (II/328/allwise) fetched: {int(da['w1mpro'].notna().sum())}/{len(da)} matched")
    return da


def _fetch_one_neowise(item: tuple[str, float, float, float, float]) -> dict[str, Any]:
    """Fetch, cache, and summarize one star's 10.5-year IRSA Gator NEOWISE-R light curve."""
    sid, ra_g, dec_g, pmra, pmdec = item
    out_p = NEO_DIR / f"{sid}.csv"
    df_neo = None
    status = "cached"
    if out_p.exists():
        txt = out_p.read_text(encoding="utf-8", errors="replace").strip()
        df_neo = pd.read_csv(io.StringIO(txt)) if txt and "mjd" in txt.splitlines()[0].lower() else pd.DataFrame()
    else:
        ra_m, dec_m = propagate_ra_dec(ra_g, dec_g, pmra, pmdec, GAIA_DR3_EPOCH_MJD, MJD_MID_NEOWISE)
        params = {
            "catalog": "neowiser_p1bs_psd",
            "spatial": "cone",
            "objstr": f"{float(ra_m):.6f} {float(dec_m):+.6f}",
            "radius": "6",
            "radunits": "arcsec",
            "outfmt": "1",
            "selcols": "ra,dec,mjd,w1mpro,w1sigmpro,w2mpro,w2sigmpro,qual_frame,qi_fact,saa_sep,moon_masked,cc_flags",
        }
        try:
            r = _req_retry("GET", IRSA_GATOR_URL, params=params, timeout=50, retries=4)
            txt = r.text
            if "ERROR" in txt[:400] and "\\datatype" not in txt[:400]:
                raise RuntimeError(f"Gator error: {txt[:200]}")
            data_lines = [ln for ln in txt.splitlines() if ln.strip() and not ln.startswith(("\\", "|"))]
            tmp = out_p.with_suffix(".tmp")
            if not data_lines:
                tmp.write_text(EMPTY_NEO_HEADER, encoding="utf-8")
                df_neo = pd.DataFrame()
            else:
                df_neo = astro_ascii.read(txt, format="ipac").to_pandas()
                df_neo.to_csv(tmp, index=False)
            tmp.replace(out_p)
            status = "ok"
        except Exception as exc:
            status = f"err:{type(exc).__name__}"
            df_neo = None

    m = compute_neowise_metrics(
        df_neo,
        ra_g=ra_g,
        dec_g=dec_g,
        pmra=pmra,
        pmdec=pmdec,
        max_sep_arcsec=3.0,
    )
    m["source_id"] = sid
    m["neo_status"] = status
    return m


def fetch_neowise(df: pd.DataFrame) -> pd.DataFrame:
    """Fetch 10.5-year NEOWISE-R light curves via IRSA Gator and compute variability metrics."""
    NEO_DIR.mkdir(parents=True, exist_ok=True)
    items = list(zip(
        df["source_id"].astype(str),
        df["ra"].to_numpy(float),
        df["dec"].to_numpy(float),
        df["pmra"].to_numpy(float),
        df["pmdec"].to_numpy(float),
    ))
    rows: list[dict[str, Any]] = []
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(_fetch_one_neowise, it) for it in items]
        done = 0
        for fut in as_completed(futs):
            rows.append(fut.result())
            done += 1
            if done % 25 == 0 or done == len(items):
                print(f"  [NEOWISE-R] {done}/{len(items)} processed", flush=True)
    dn = pd.DataFrame(rows)
    n_err = int(dn["neo_status"].astype(str).str.startswith("err:").sum())
    n_vis = int((dn["n_neo_visits"] >= 4).sum())
    print(f"[4/6] NEOWISE-R done: {n_vis}/{len(dn)} with >=4 visits, {n_err} errors", flush=True)
    return dn


def _fetch_one_ztf(item: tuple[str, float, float, float, float, float]) -> dict[str, Any]:
    """Fetch unclipped SNAD ZTF DR light curve for one northern candidate and compute metrics."""
    sid, ra_g, dec_g, pmra, pmdec, gmag = item
    if dec_g <= -28.0:
        m = compute_ztf_rcb_metrics(None, ra_g, dec_g, pmra, pmdec)
        m["source_id"] = sid
        m["ztf_status"] = "out_of_footprint"
        m["ztf_bright_saturated"] = bool(gmag < 13.0)
        return m

    out_p = ZTF_DIR / f"{sid}.csv"
    df_z = None
    status = "cached"
    if out_p.exists():
        txt = out_p.read_text(encoding="utf-8", errors="replace").strip()
        df_z = pd.read_csv(io.StringIO(txt)) if txt and len(txt.splitlines()) > 1 else pd.DataFrame()
    else:
        ra_z, dec_z = propagate_ra_dec(ra_g, dec_g, pmra, pmdec, GAIA_DR3_EPOCH_MJD, ZTF_MEAN_EPOCH_MJD)
        params = {"ra": f"{ra_z:.6f}", "dec": f"{dec_z:.6f}", "radius_arcsec": "3.0"}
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
            txt = "\n".join(lines) + "\n"
            tmp = out_p.with_suffix(".tmp")
            tmp.write_text(txt, encoding="utf-8")
            tmp.replace(out_p)
            df_z = pd.read_csv(io.StringIO(txt)) if len(lines) > 1 else pd.DataFrame()
            status = "ok"
        except Exception as exc:
            status = f"err:{type(exc).__name__}"
            df_z = None

    m = compute_ztf_rcb_metrics(df_z, ra_g, dec_g, pmra, pmdec)
    m["source_id"] = sid
    m["ztf_status"] = status
    m["ztf_bright_saturated"] = bool(gmag < 13.0)
    return m


def fetch_ztf(df: pd.DataFrame) -> pd.DataFrame:
    """Fetch unclipped ZTF DR light curves for all ``dec > -28 deg`` candidates."""
    ZTF_DIR.mkdir(parents=True, exist_ok=True)
    items = list(zip(
        df["source_id"].astype(str),
        df["ra"].to_numpy(float),
        df["dec"].to_numpy(float),
        df["pmra"].to_numpy(float),
        df["pmdec"].to_numpy(float),
        df["phot_g_mean_mag"].to_numpy(float),
    ))
    rows: list[dict[str, Any]] = []
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(_fetch_one_ztf, it) for it in items]
        for fut in as_completed(futs):
            rows.append(fut.result())
    dz = pd.DataFrame(rows)
    n_in = int((dz["ztf_status"] != "out_of_footprint").sum())
    n_lc = int((dz["n_ztf_tot"] > 0).sum())
    n_err = int(dz["ztf_status"].astype(str).str.startswith("err:").sum())
    print(f"[5/6] ZTF DR done: {n_lc}/{n_in} dec>-28 stars with ZTF points, {n_err} errors")
    return dz


def _parse_vizier_tsv(text: str) -> pd.DataFrame:
    """Parse only the first table in a VizieR ``asu-tsv`` response, skipping comments and unit rows."""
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
    # lines[0] = header, lines[1] = units, lines[2] = dashes
    header = lines[0]
    data_lines = [header] + [ln for ln in lines[3:] if not ln.startswith("---")]
    # CRITICAL: disable pandas default NA parsing so AAVSO VSX Type="NA" (Fast Classical Nova) is preserved!
    return pd.read_csv(
        io.StringIO("\n".join(data_lines)),
        sep="\t",
        dtype=str,
        keep_default_na=False,
        na_values=["", "null", "NULL", "nan", "NaN"],
    )


def _fetch_one_vsx(item: tuple[str, float, float]) -> dict[str, Any]:
    """Query Harvard VizieR ``B/vsx/vsx`` within 5 arcsec of J2000 coordinates."""
    sid, ra_j, dec_j = item
    blank = {
        "source_id": sid,
        "vsx_name": "",
        "vsx_type": "",
        "vsx_period_d": float("nan"),
        "vsx_sep_arcsec": float("nan"),
        "vsx_status": "ok_none",
    }
    try:
        r = _req_retry(
            "GET",
            VIZIER_HARVARD,
            params={"-source": "B/vsx/vsx", "-c": f"{ra_j:.6f} {dec_j:.6f}", "-c.rs": "5", "-out.max": "5", "-out": "Name,Type,Period,RAJ2000,DEJ2000"},
            timeout=45,
            retries=4,
        )
        cat = _parse_vizier_tsv(r.text)
        if cat.empty:
            return blank
        ra_c = pd.to_numeric(cat.get("RAJ2000"), errors="coerce").to_numpy(float)
        dec_c = pd.to_numeric(cat.get("DEJ2000"), errors="coerce").to_numpy(float)
        seps = angular_sep_arcsec(ra_c, dec_c, ra_j, dec_j)
        # Prefer independent VSX classifications if multiple entries lie within 5 arcsec.
        names = cat["Name"].fillna("").astype(str).str.strip().to_list()
        provs = [classify_vsx_provenance(n) for n in names]
        indep_idx = [i for i, p in enumerate(provs) if p == "VSX_INDEPENDENT" and math.isfinite(seps[i])]
        if indep_idx:
            best_i = min(indep_idx, key=lambda i: seps[i])
        else:
            best_i = int(np.nanargmin(seps)) if np.any(np.isfinite(seps)) else 0
        row = cat.iloc[best_i]
        per_v = pd.to_numeric(row.get("Period"), errors="coerce")
        return {
            "source_id": sid,
            "vsx_name": str(row.get("Name", "")).strip(),
            "vsx_type": str(row.get("Type", "")).strip(),
            "vsx_period_d": float(per_v) if pd.notna(per_v) else float("nan"),
            "vsx_sep_arcsec": float(seps[best_i]) if math.isfinite(seps[best_i]) else float("nan"),
            "vsx_status": "ok_match",
        }
    except Exception as exc:
        blank["vsx_status"] = f"err:{type(exc).__name__}"
        return blank


def fetch_vsx_and_tisserand(df: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Crossmatch all 153 candidates against Tisserand+2020/2022 and Harvard VizieR VSX."""
    # Download Tisserand et al. (2020, 2022) ground-truth tables once.
    for path, cat in ((T2020_TSV, "J/A+A/635/A14"), (T2022_TSV, "J/A+A/667/A83")):
        if not path.exists() or path.stat().st_size < 200:
            r = _req_retry("GET", VIZIER_HARVARD, params={"-source": cat, "-out.max": "unlimited"}, timeout=60, retries=3)
            path.write_text(r.text, encoding="utf-8")

    t20 = _parse_vizier_tsv(T2020_TSV.read_text(encoding="utf-8", errors="replace"))
    t22 = _parse_vizier_tsv(T2022_TSV.read_text(encoding="utf-8", errors="replace"))

    # Parse coordinates of Tisserand 2022 (sexagesimal h:m:s d:m:s) and 2020 (decimal deg).
    t20_ra = pd.to_numeric(t20["RAJ2000"], errors="coerce").to_numpy(float) if not t20.empty and "RAJ2000" in t20.columns else np.array([])
    t20_dec = pd.to_numeric(t20["DEJ2000"], errors="coerce").to_numpy(float) if not t20.empty and "DEJ2000" in t20.columns else np.array([])

    t22_ra, t22_dec = np.array([]), np.array([])
    if not t22.empty and "RAJ2000" in t22.columns and "DEJ2000" in t22.columns:
        from astropy.coordinates import SkyCoord
        import astropy.units as u
        sc22 = SkyCoord(t22["RAJ2000"].astype(str).to_list(), t22["DEJ2000"].astype(str).to_list(), unit=(u.hourangle, u.deg), frame="icrs")
        t22_ra = sc22.ra.deg
        t22_dec = sc22.dec.deg

    t_rows = []
    for sid, ra_j, dec_j in zip(df["source_id"].astype(str), df["ra_j2000"].to_numpy(float), df["dec_j2000"].to_numpy(float)):
        t20_hit, t20_name, t20_type, t20_sp = False, "", "", ""
        if len(t20_ra):
            seps20 = angular_sep_arcsec(t20_ra, t20_dec, ra_j, dec_j)
            i20 = int(np.nanargmin(seps20))
            if seps20[i20] <= 5.0:
                t20_hit = True
                r20 = t20.iloc[i20]
                t20_name = str(r20.get("SName", "")).strip()
                t20_type = str(r20.get("SType", "")).strip()
                t20_sp = str(r20.get("SSpClass", "")).strip()

        t22_hit, t22_name, t22_type = False, "", ""
        if len(t22_ra):
            seps22 = angular_sep_arcsec(t22_ra, t22_dec, ra_j, dec_j)
            i22 = int(np.nanargmin(seps22))
            if seps22[i22] <= 5.0:
                t22_hit = True
                r22 = t22.iloc[i22]
                t22_name = str(r22.get("Name", "")).strip()
                t22_type = str(r22.get("Type", "")).strip()

        t_rows.append({
            "source_id": sid,
            "t2020_match": t20_hit,
            "t2020_sname": t20_name,
            "t2020_stype": t20_type,
            "t2020_sspclass": t20_sp,
            "t2022_match": t22_hit,
            "t2022_name": t22_name,
            "t2022_type": t22_type,
        })
    dt = pd.DataFrame(t_rows)

    if VSX_CSV.exists() and VSX_CSV.stat().st_size > 200:
        dv = pd.read_csv(
            VSX_CSV,
            dtype={"source_id": str, "vsx_name": str, "vsx_type": str, "vsx_provenance": str},
            keep_default_na=False,
            na_values=["", "null", "NULL", "nan", "NaN"],
        )
        n_err = int(dv["vsx_status"].astype(str).str.startswith("err:").sum())
        if len(dv) == len(df) and n_err == 0:
            print(f"[6/6] VSX cached: {int((dv['vsx_status']=='ok_match').sum())}/{len(dv)} matched, 0 errors")
            return dv, dt

    items = list(zip(df["source_id"].astype(str), df["ra_j2000"].to_numpy(float), df["dec_j2000"].to_numpy(float)))
    v_rows = []
    with ThreadPoolExecutor(max_workers=3) as ex:
        futs = [ex.submit(_fetch_one_vsx, it) for it in items]
        done = 0
        for fut in as_completed(futs):
            v_rows.append(fut.result())
            done += 1
            if done % 30 == 0 or done == len(items):
                print(f"  [VSX] {done}/{len(items)} processed")
    dv = pd.DataFrame(v_rows)
    dv["vsx_provenance"] = [classify_vsx_provenance(n) for n in dv["vsx_name"]]
    dv.to_csv(VSX_CSV, index=False)
    n_err = int(dv["vsx_status"].astype(str).str.startswith("err:").sum())
    print(f"[6/6] VSX fetched: {int((dv['vsx_status']=='ok_match').sum())}/{len(dv)} matched, {n_err} errors | T2020={int(dt['t2020_match'].sum())}, T2022={int(dt['t2022_match'].sum())}")
    return dv, dt


def _dist_stats(series: pd.Series) -> dict[str, float | int | None]:
    """Compute count, p10, median, and p90 of a numeric series."""
    vals = pd.to_numeric(series, errors="coerce").dropna().to_numpy(float)
    if len(vals) == 0:
        return {"n": 0, "p10": None, "med": None, "p90": None}
    return {
        "n": int(len(vals)),
        "p10": round(float(np.percentile(vals, 10)), 3),
        "med": round(float(np.median(vals)), 3),
        "p90": round(float(np.percentile(vals, 90)), 3),
    }


def main() -> None:
    """Execute complete Phase 1 fetch, crossmatch, merge, and empirical diagnostic report."""
    PROC_DIR.mkdir(parents=True, exist_ok=True)
    df_g = fetch_gaia_rcb_sample()
    df_n = fetch_gaia_neighbors_30arcsec(df_g)
    df_w = fetch_allwise(df_g)
    df_neo = fetch_neowise(df_g)
    df_z = fetch_ztf(df_g)
    df_v, df_t = fetch_vsx_and_tisserand(df_g)

    merged = df_g.copy()
    for part in (df_n, df_w, df_neo, df_z, df_v, df_t):
        part_c = part.copy()
        part_c["source_id"] = part_c["source_id"].astype(str)
        merged = merged.merge(part_c, on="source_id", how="left")

    assert len(merged) == len(df_g), f"Merge changed row count: {len(merged)} vs {len(df_g)}"
    merged.to_csv(MERGED_CSV, index=False)

    # Categorize ground-truth groups purely for empirical calibration (NEVER trust VSX_GAIA_AUTO!).
    def _gt_group(vtype: Any, prov: Any, t22_hit: Any) -> str:
        vt = str(vtype).upper().strip() if pd.notna(vtype) else ""
        if bool(t22_hit):
            return "CONFIRMED_RCB"
        if prov == "VSX_INDEPENDENT":
            if vt in ("RCB", "RCB:"):
                return "CONFIRMED_RCB"
            if any(k in vt for k in ("M", "SR", "LPV", "L", "IRA", "LB", "LC", "MIRA")):
                if not any(k in vt for k in ("EA", "EB", "EW", "UG", "NL", "CV", "QSO", "BLLAC", "YSO", "TTS", "UXOR", "DYPER")):
                    return "KNOWN_MIRA_SR_LPV"
            return "KNOWN_OTHER_VSX"
        return "UNCLASSIFIED_OR_AUTO"

    merged["gt_group"] = [
        _gt_group(vt, pv, t22)
        for vt, pv, t22 in zip(merged["vsx_type"], merged["vsx_provenance"], merged["t2022_match"])
    ]

    metrics_cols = [
        "w1_w2", "w2_w3", "j_k", "abs_mag_g", "parallax_over_error",
        "range_mag_g_fov", "skewness_mag_g_fov", "neo_w1_range", "neo_w1_max_fade", "neo_ls_r2", "ztf_range_r", "ztf_max_fade_r"
    ]
    gt_breakdown: dict[str, Any] = {}
    for grp_name, sub in merged.groupby("gt_group"):
        gt_breakdown[str(grp_name)] = {
            "count": int(len(sub)),
            "lpv_is_cstar_true": int(sub["lpv_is_cstar"].map(lambda x: str(x).strip().lower() in ("true", "1", "1.0")).sum()),
            "metrics": {mc: _dist_stats(sub[mc]) for mc in metrics_cols if mc in sub.columns},
        }

    vsx_indep = merged[merged["vsx_provenance"] == "VSX_INDEPENDENT"]["vsx_type"].fillna("").astype(str).value_counts().head(25).to_dict()
    summary = {
        "n_total": int(len(merged)),
        "sky_regions": merged["sky_region"].value_counts().to_dict(),
        "fetch_coverage": {
            "gaia_neighbors_30arcsec": int(len(df_n)),
            "allwise_matched": int(pd.to_numeric(merged["w1mpro"], errors="coerce").notna().sum()),
            "neowise_ge4_visits": int((merged["n_neo_visits"] >= 4).sum()),
            "neowise_errors": int(merged["neo_status"].astype(str).str.startswith("err:").sum()),
            "ztf_in_footprint_dec_gt_m28": int((merged["ztf_status"] != "out_of_footprint").sum()),
            "ztf_with_points": int((merged["n_ztf_tot"] > 0).sum()),
            "ztf_errors": int(merged["ztf_status"].astype(str).str.startswith("err:").sum()),
            "vsx_errors": int(merged["vsx_status"].astype(str).str.startswith("err:").sum()),
            "tisserand2020_matches": int(merged["t2020_match"].fillna(False).astype(bool).sum()),
            "tisserand2022_matches": int(merged["t2022_match"].fillna(False).astype(bool).sum()),
        },
        "vsx_provenance": merged["vsx_provenance"].value_counts().to_dict(),
        "vsx_independent_top_types": vsx_indep,
        "ground_truth_breakdown": gt_breakdown,
    }
    SUMMARY_JSON.write_text(json.dumps(sanitize_json(summary), indent=2, allow_nan=False) + "\n", encoding="utf-8")

    print("\n=== PHASE 1 FORENSIC SUMMARY (N = 153 ALL-SKY GAIA DR3 ML RCBs) ===")
    print("Sky regions:", summary["sky_regions"])
    print("Fetch coverage:", summary["fetch_coverage"])
    print("VSX provenance:", summary["vsx_provenance"])
    print("Top independent VSX types:", vsx_indep)
    print("\n--- Ground-truth metric distributions (p10 / median / p90) ---")
    for gname, ginfo in gt_breakdown.items():
        print(f"\n[{gname}] N={ginfo['count']} (lpv_is_cstar={ginfo['lpv_is_cstar_true']})")
        for mc, st in ginfo["metrics"].items():
            if st["n"] > 0:
                print(f"  {mc:<22s} n={st['n']:3d}: {st['p10']:>7} / {st['med']:>7} / {st['p90']:>7}")
    print(f"\nSaved:\n  {MERGED_CSV}\n  {SUMMARY_JSON}")


if __name__ == "__main__":
    main()
