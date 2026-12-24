"""Phase 1 (Color #17): Fetch Gaia DR3 high-f(M) SB1/SB1C, GAVO halos, paramp, VSX & ZTF sweep.

Fetches all ZTF-visible (``dec > -28 deg``) Gaia DR3 single-lined spectroscopic binaries
(``I/357/tbosb1`` + ``I/357/tbosb1c``) with ``f(M) >= 0.15 Msun`` (``~7,460`` orbits),
cross-matches GAVO ``gaia.dr3lite`` (``<=30"`` halos, exact 64-bit IDs), Harvard VizieR
``I/355/paramp`` (exact string ``Source == source_id``), J2000 ``B/vsx/vsx`` (preserving
``"NA"``), downloads SNAD ZTF DR curves politely, and runs the 3-engine forced+blind sweep
across ``44`` CPU workers with atomic resumable chunk checkpoints.

Outputs strictly zero classification columns in ``c017_phase1_metrics.csv`` so Phase 1 and
Phase 2 never drift.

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

from sb1_dark_math import (
    GAIA_DR3_EPOCH_MJD,
    J2000_EPOCH_MJD,
    SAFE_NA_VALUES,
    ZTF_MEAN_EPOCH_MJD,
    analyze_sb1_ztf_curve,
    angular_sep_arcsec,
    classify_bright_halo_contamination,
    classify_vsx_provenance,
    compute_mass_function_msun,
    propagate_ra_dec,
    sanitize_json,
)

REPO_ROOT = Path(__file__).resolve().parents[2]
C017_ROOT = Path(__file__).resolve().parents[1]
RAW_DIR = C017_ROOT / "data" / "raw"
ZTF_DIR = RAW_DIR / "ztf"
CHUNK_DIR = RAW_DIR / "chunks"
PROC_DIR = C017_ROOT / "data" / "processed"

SAMPLE_CSV = RAW_DIR / "gaia_sb1_highfm_ztf.csv"
GAVO_CSV = RAW_DIR / "gavo_gaia_halos_c017.csv"
PARAMP_CSV = RAW_DIR / "paramp_c017.csv"
VSX_CSV = RAW_DIR / "vsx_c017_matches.csv"

METRICS_CSV = PROC_DIR / "c017_phase1_metrics.csv"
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
    return int(s) if (s and s.isdigit()) else -1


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


def _post_retry(url: str, data: dict[str, Any], timeout: int = 75, retries: int = 5) -> requests.Response:
    """Execute HTTP POST with exponential backoff retries."""
    last_exc: Exception | None = None
    for attempt in range(1, retries + 1):
        try:
            r = requests.post(url, data=data, timeout=timeout)
            r.raise_for_status()
            return r
        except Exception as exc:
            last_exc = exc
            if attempt < retries:
                time.sleep(min(30.0, 2.0 * (2 ** (attempt - 1))))
    raise RuntimeError(f"POST {url} failed after {retries} attempts: {last_exc}") from last_exc


def fetch_sb1_sample(fm_min: float = 0.15) -> pd.DataFrame:
    """Fetch and deduplicate ZTF-visible Gaia DR3 ``SB1`` & ``SB1C`` orbits with ``f(M) >= fm_min``."""
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    if SAMPLE_CSV.exists() and SAMPLE_CSV.stat().st_size > 1000:
        df = pd.read_csv(SAMPLE_CSV, dtype={"source_id": str, "nss_model": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
        print(f"[1/6] SB1+SB1C sample loaded from cache: {len(df)} unique orbits (f(M) >= {fm_min}).", flush=True)
        return df

    print(f"[1/6] Fetching Gaia DR3 I/357/tbosb1 + tbosb1c (dec > -28, K1 >= 8.0) from Harvard VizieR...", flush=True)
    cols1 = [
        "Source", "NSSmodel", "RA_ICRS", "DE_ICRS", "Per", "e_Per", "Tperi", "e_Tperi",
        "ecc", "e_ecc", "Vcm", "e_Vcm", "K1", "e_K1", "omega", "NRVp", "NgRVp",
        "goodness", "eff", "Signi", "Flags", "ConfPersp",
    ]
    cols1c = [c for c in cols1 if c not in ("ecc", "e_ecc", "omega")]

    v1 = Vizier(columns=cols1, column_filters={"DE_ICRS": "> -28.0", "K1": ">= 8.0"}, row_limit=-1, vizier_server="vizier.cfa.harvard.edu", timeout=150)
    t_sb1 = v1.get_catalogs("I/357/tbosb1")[0]
    v1c = Vizier(columns=cols1c, column_filters={"DE_ICRS": "> -28.0", "K1": ">= 8.0"}, row_limit=-1, vizier_server="vizier.cfa.harvard.edu", timeout=120)
    t_sb1c = v1c.get_catalogs("I/357/tbosb1c")[0]

    rows: list[dict[str, Any]] = []
    for tbl, has_ecc in ((t_sb1, True), (t_sb1c, False)):
        for i in range(len(tbl)):
            sid = _cell_str(tbl["Source"][i])
            if not sid.isdigit():
                continue
            per = pd.to_numeric(_cell_str(tbl["Per"][i]), errors="coerce")
            eper = pd.to_numeric(_cell_str(tbl["e_Per"][i]), errors="coerce")
            k1 = pd.to_numeric(_cell_str(tbl["K1"][i]), errors="coerce")
            ek1 = pd.to_numeric(_cell_str(tbl["e_K1"][i]), errors="coerce")
            ecc = pd.to_numeric(_cell_str(tbl["ecc"][i]), errors="coerce") if has_ecc else 0.0
            eecc = pd.to_numeric(_cell_str(tbl["e_ecc"][i]), errors="coerce") if has_ecc else 0.0
            omega = pd.to_numeric(_cell_str(tbl["omega"][i]), errors="coerce") if has_ecc else float("nan")
            fm, sfm = compute_mass_function_msun(float(per), float(k1), float(ecc) if pd.notna(ecc) else 0.0, float(eper), float(ek1), float(eecc) if pd.notna(eecc) else 0.0)
            if not math.isfinite(fm) or fm < fm_min:
                continue
            rows.append({
                "source_id": sid,
                "nss_model": _cell_str(tbl["NSSmodel"][i]),
                "ra_v": pd.to_numeric(_cell_str(tbl["RA_ICRS"][i]), errors="coerce"),
                "dec_v": pd.to_numeric(_cell_str(tbl["DE_ICRS"][i]), errors="coerce"),
                "gaia_per_d": float(per),
                "gaia_e_per_d": float(eper) if pd.notna(eper) else float("nan"),
                "gaia_tperi_d": pd.to_numeric(_cell_str(tbl["Tperi"][i]), errors="coerce"),
                "gaia_ecc": float(ecc) if pd.notna(ecc) else 0.0,
                "gaia_e_ecc": float(eecc) if pd.notna(eecc) else 0.0,
                "gaia_vcm_kms": pd.to_numeric(_cell_str(tbl["Vcm"][i]), errors="coerce"),
                "gaia_k1_kms": float(k1),
                "gaia_e_k1_kms": float(ek1) if pd.notna(ek1) else float("nan"),
                "gaia_omega_deg": float(omega) if pd.notna(omega) else float("nan"),
                "gaia_n_rv": pd.to_numeric(_cell_str(tbl["NRVp"][i]), errors="coerce"),
                "gaia_goodness": pd.to_numeric(_cell_str(tbl["goodness"][i]), errors="coerce"),
                "gaia_eff": pd.to_numeric(_cell_str(tbl["eff"][i]), errors="coerce"),
                "gaia_signi": pd.to_numeric(_cell_str(tbl["Signi"][i]), errors="coerce"),
                "gaia_flags": _cell_str(tbl["Flags"][i]),
                "f_mass_msun": fm,
                "f_mass_err_msun": sfm,
            })

    df = pd.DataFrame(rows)
    df = df.sort_values("gaia_signi", ascending=False).drop_duplicates("source_id", keep="first")
    df = df.sort_values("source_id").reset_index(drop=True)
    max_p = float(pd.to_numeric(df["gaia_per_d"], errors="coerce").max())
    assert max_p < 5000.0, f"Unexpected ultra-long SB1 period: {max_p}"
    df.to_csv(SAMPLE_CSV, index=False)
    print(f"  Cached {len(df)} unique high-f(M) SB1/SB1C orbits (f(M)>={fm_min}, max P={max_p:.1f} d).", flush=True)
    return df


def fetch_gavo_gaia_and_halos(df_s: pd.DataFrame) -> pd.DataFrame:
    """Query GAVO ``gaia.dr3lite`` for exact target astrometry and ``<=30"`` neighbor halos."""
    cached = pd.DataFrame()
    done_ids: set[str] = set()
    if GAVO_CSV.exists() and GAVO_CSV.stat().st_size > 100:
        cached = pd.read_csv(GAVO_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
        done_ids = set(cached["source_id"].astype(str).tolist())

    missing = df_s[~df_s["source_id"].astype(str).isin(done_ids)].copy()
    if missing.empty:
        print(f"[2/6] GAVO Gaia+halos all {len(df_s)} cached (0 queries).", flush=True)
        return cached

    print(f"[2/6] Querying GAVO gaia.dr3lite (<=30\" cones) for {len(missing)} stars...", flush=True)
    records = [
        (str(sid), int(sid), float(ra), float(dec))
        for sid, ra, dec in zip(
            missing["source_id"],
            pd.to_numeric(missing["ra_v"], errors="coerce"),
            pd.to_numeric(missing["dec_v"], errors="coerce"),
        )
    ]
    rad_deg = 30.0 / 3600.0
    severity = {"CLEAN": 0, "BRIGHT_STAR_HALO_GLARE_30ARC": 1, "GAIA_WING_BLEND_6ARC": 2, "GAIA_NEIGHBOR_BLEND_2P5ARC": 3}
    batch_size = 25
    out_rows: list[dict[str, Any]] = []
    for start in range(0, len(records), batch_size):
        batch = records[start : start + batch_size]
        clauses = [
            f"1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {rad_deg:.6f}))"
            for _, _, ra, dec in batch if math.isfinite(ra) and math.isfinite(dec)
        ]
        q = (
            "SELECT source_id, ra, dec, pmra, pmdec, parallax, parallax_error, "
            "phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, ruwe "
            f"FROM gaia.dr3lite WHERE {' OR '.join(clauses)}"
        )
        r = _post_retry(GAVO_TAP_URL, {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=90)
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

        for sid_s, sid_i, ra_v, dec_v in batch:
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
                ra_t, dec_t = ra_v, dec_v
                pmra_t = pmdec_t = plx_t = plxe_t = g_t = bp_rp_t = ruwe_t = float("nan")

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
            phys_wide = False
            for s_i, g_i, px_i, pxe_i in zip(seps, g_nb, px_nb, pxe_nb):
                c_i = classify_bright_halo_contamination(g_t, float(s_i), float(g_i))
                if severity[c_i] > severity[worst_cls] or (
                    severity[c_i] == severity[worst_cls] and severity[c_i] > 0
                    and (not math.isfinite(worst_sep) or s_i < worst_sep)
                ):
                    worst_cls, worst_sep, worst_g = c_i, float(s_i), float(g_i)
                if (
                    c_i != "CLEAN" and math.isfinite(plx_t) and math.isfinite(plxe_t)
                    and math.isfinite(px_i) and math.isfinite(pxe_i)
                ):
                    ce = math.hypot(plxe_t, pxe_i)
                    if ce > 0.0 and abs(plx_t - px_i) / ce <= 3.0:
                        phys_wide = True

            out_rows.append({
                "source_id": sid_s,
                "gaia_dr3_match": gaia_matched,
                "ra": ra_t, "dec": dec_t,
                "pmra": pmra_t, "pmdec": pmdec_t,
                "parallax": plx_t, "parallax_error": plxe_t,
                "phot_g_mean_mag": g_t, "bp_rp": bp_rp_t, "ruwe": ruwe_t,
                "n_gaia_nbr_30": n30,
                "nearest_nbr_arcsec": nearest_sep,
                "halo_class": worst_cls,
                "halo_worst_sep_arcsec": worst_sep,
                "halo_worst_gmag": worst_g,
                "has_physical_wide_companion": phys_wide,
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


def fetch_paramp_exact(df_g: pd.DataFrame) -> pd.DataFrame:
    """Fetch Gaia DR3 ``astrophysical_parameters`` FLAME/GSP-Phot via exact ``source_id`` match.

    Queries ESA Gaia TAP (``gaiadr3.astrophysical_parameters``) in 500-star exact-ID batches,
    falling back to Harvard VizieR ``I/355/paramp`` (15-star batches) if ESA TAP is unavailable.
    """
    cached = pd.DataFrame()
    done_ids: set[str] = set()
    if PARAMP_CSV.exists() and PARAMP_CSV.stat().st_size > 100:
        cached = pd.read_csv(PARAMP_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
        done_ids = set(cached["source_id"].astype(str).tolist())

    missing = df_g[~df_g["source_id"].astype(str).isin(done_ids)].copy()
    if missing.empty:
        print(f"[3/6] astrophysical_parameters all {len(df_g)} cached (0 queries).", flush=True)
        return cached

    print(f"[3/6] Querying ESA Gaia DR3 astrophysical_parameters (exact source_id) for {len(missing)} stars...", flush=True)
    sids = missing["source_id"].astype(str).tolist()
    ra_arr = pd.to_numeric(missing["ra"], errors="coerce").to_numpy(float)
    dec_arr = pd.to_numeric(missing["dec"], errors="coerce").to_numpy(float)
    esa_url = "https://gea.esac.esa.int/tap-server/tap/sync"
    out_rows: list[dict[str, Any]] = []
    chunk_size = 500
    for start in range(0, len(sids), chunk_size):
        end = min(start + chunk_size, len(sids))
        sub_sids = sids[start:end]
        in_clause = ",".join(sub_sids)
        adql = (
            "SELECT source_id, teff_gspphot, logg_gspphot, mh_gspphot, ag_gspphot, "
            "ebpminrp_gspphot, radius_flame, lum_flame, mass_flame, age_flame "
            f"FROM gaiadr3.astrophysical_parameters WHERE source_id IN ({in_clause})"
        )
        exact_map: dict[str, dict[str, str]] = {}
        esa_ok = False
        last_exc: Exception | None = None
        for attempt in range(1, 5):
            try:
                resp = requests.post(
                    esa_url,
                    data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
                    timeout=90,
                )
                if resp.status_code == 200 and resp.text.lstrip().startswith("source_id"):
                    sub_df = pd.read_csv(io.StringIO(resp.text), dtype=str, keep_default_na=False)
                    for rec in sub_df.to_dict("records"):
                        src = _cell_str(rec.get("source_id", ""))
                        if src.isdigit():
                            exact_map[src] = {
                                "Teff": _cell_str(rec.get("teff_gspphot", "")),
                                "logg": _cell_str(rec.get("logg_gspphot", "")),
                                "[Fe/H]": _cell_str(rec.get("mh_gspphot", "")),
                                "AG": _cell_str(rec.get("ag_gspphot", "")),
                                "E(BP-RP)": _cell_str(rec.get("ebpminrp_gspphot", "")),
                                "Rad-Flame": _cell_str(rec.get("radius_flame", "")),
                                "Lum-Flame": _cell_str(rec.get("lum_flame", "")),
                                "Mass-Flame": _cell_str(rec.get("mass_flame", "")),
                                "Age-Flame": _cell_str(rec.get("age_flame", "")),
                            }
                    esa_ok = True
                    break
                last_exc = RuntimeError(f"ESA TAP HTTP {resp.status_code}: {resp.text[:160]}")
            except Exception as exc:
                last_exc = exc
            if attempt < 4:
                time.sleep(2.5 * attempt)

        if not esa_ok:
            print(f"  [paramp] ESA chunk [{start}:{end}] failed ({last_exc}); falling back to Harvard VizieR (15-star batches)...", flush=True)
            viz = Vizier(
                columns=["Source", "Teff", "logg", "[Fe/H]", "AG", "E(BP-RP)", "Rad-Flame", "Lum-Flame", "Mass-Flame", "Age-Flame"],
                row_limit=-1, vizier_server="vizier.cfa.harvard.edu", timeout=60,
            )
            for fs in range(start, end, 15):
                fe = min(fs + 15, end)
                sc = SkyCoord(ra=ra_arr[fs:fe], dec=dec_arr[fs:fe], unit="deg", frame="icrs")
                tables = None
                for attempt in range(1, 4):
                    try:
                        tables = viz.query_region(sc, radius=1.5 * u.arcsec, catalog="I/355/paramp")
                        break
                    except Exception as exc:
                        last_exc = exc
                        time.sleep(2.0 * attempt)
                if tables is None:
                    raise RuntimeError(f"Both ESA TAP and VizieR I/355/paramp [{fs}:{fe}] failed: {last_exc}")
                if len(tables) > 0:
                    tbl = tables[0]
                    cols = tbl.colnames
                    for ri in range(len(tbl)):
                        src = _cell_str(tbl["Source"][ri])
                        if src.isdigit():
                            exact_map[src] = {c: _cell_str(tbl[c][ri]) for c in cols if c not in ("_q", "Source")}

        for sid in sub_sids:
            h = exact_map.get(sid, {})
            out_rows.append({
                "source_id": sid,
                "paramp_exact_match": bool(h),
                "teff_gspphot": h.get("Teff", ""),
                "logg_gspphot": h.get("logg", ""),
                "mh_gspphot": h.get("[Fe/H]", ""),
                "ag_gspphot": h.get("AG", ""),
                "ebprp_gspphot": h.get("E(BP-RP)", ""),
                "rad_flame": h.get("Rad-Flame", ""),
                "lum_flame": h.get("Lum-Flame", ""),
                "mass_flame": h.get("Mass-Flame", ""),
                "age_flame": h.get("Age-Flame", ""),
            })
        print(f"  [paramp] {end}/{len(sids)} processed ({'ESA' if esa_ok else 'VizieR'})", flush=True)
        cur = pd.concat([cached, pd.DataFrame(out_rows)], ignore_index=True) if not cached.empty else pd.DataFrame(out_rows)
        cur = cur.drop_duplicates("source_id", keep="last").reset_index(drop=True)
        cur.to_csv(PARAMP_CSV, index=False)

    merged = pd.read_csv(PARAMP_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
    n_ex = int(merged["paramp_exact_match"].astype(str).str.lower().isin(["true", "1", "1.0"]).sum())
    print(f"  paramp complete: {len(merged)} rows, exact Source matches={n_ex}.", flush=True)
    return merged


def fetch_vsx_matches(df_g: pd.DataFrame) -> pd.DataFrame:
    """Query Harvard VizieR ``B/vsx/vsx`` at J2000-propagated positions (preserving ``'NA'``)."""
    cached = pd.DataFrame()
    done_ids: set[str] = set()
    if VSX_CSV.exists() and VSX_CSV.stat().st_size > 100:
        cached = pd.read_csv(VSX_CSV, dtype=str, keep_default_na=False, na_values=SAFE_NA_VALUES)
        done_ids = set(cached["source_id"].astype(str).tolist())

    missing = df_g[~df_g["source_id"].astype(str).isin(done_ids)].copy()
    if missing.empty:
        print(f"[4/6] VSX all {len(df_g)} cached (0 queries).", flush=True)
        return cached

    print(f"[4/6] Querying Harvard VizieR B/vsx/vsx (J2000) for {len(missing)} stars...", flush=True)
    ra_j, dec_j = propagate_ra_dec(
        pd.to_numeric(missing["ra"], errors="coerce").to_numpy(float),
        pd.to_numeric(missing["dec"], errors="coerce").to_numpy(float),
        pd.to_numeric(missing["pmra"], errors="coerce").fillna(0.0).to_numpy(float),
        pd.to_numeric(missing["pmdec"], errors="coerce").fillna(0.0).to_numpy(float),
        GAIA_DR3_EPOCH_MJD, J2000_EPOCH_MJD,
    )
    sids = missing["source_id"].astype(str).tolist()
    viz = Vizier(columns=["Name", "Type", "Period", "RAJ2000", "DEJ2000"], row_limit=-1, vizier_server="vizier.cfa.harvard.edu", timeout=90)
    out_rows: list[dict[str, Any]] = []
    chunk_size = 100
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
            cur = pd.concat([cached, pd.DataFrame(out_rows)], ignore_index=True) if not cached.empty else pd.DataFrame(out_rows)
            cur = cur.drop_duplicates("source_id", keep="last").reset_index(drop=True)
            cur.to_csv(VSX_CSV, index=False)

    merged = pd.read_csv(VSX_CSV, dtype=str, keep_default_na=False, na_values=SAFE_NA_VALUES)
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
                            "oid": str(oid), "filtercode": fc, "ra": ra_o, "dec": dec_o,
                            "mjd": pt.get("mjd"), "mag": pt.get("mag"), "magerr": pt.get("magerr"),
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


def download_all_ztf(df_g: pd.DataFrame, dl_workers: int = 12) -> tuple[int, int, int]:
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

    print(f"[5/6] ZTF DR cache: reused {reused} local files, downloading {len(todo)} from SNAD ({dl_workers} threads)...", flush=True)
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
                if i % 500 == 0 or i == len(todo):
                    dt = time.time() - t0
                    print(f"  [SNAD ZTF] {i}/{len(todo)} ({n_ok} ok, {n_empty} empty, {n_err} err, {dt:.0f}s)", flush=True)
    return reused, n_ok + n_empty, n_err


def _init_worker() -> None:
    """Prevent BLAS thread oversubscription inside multiprocessing workers."""
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["NUMEXPR_NUM_THREADS"] = "1"


def _analyze_worker(args: tuple[str, float, float, float, float, float, float, int]) -> dict[str, Any]:
    """Worker running forced+blind ZTF engines on one high-``f(M)`` Gaia SB1 curve."""
    sid, ra, dec, pmra, pmdec, gaia_per_d, gmag, n_bls = args
    p = ZTF_DIR / f"{sid}.csv"
    df_z = None
    if p.exists() and p.stat().st_size > 60:
        try:
            df_z = pd.read_csv(p, dtype={"oid": str})
        except Exception:
            df_z = None
    sat = math.isfinite(gmag) and gmag < 12.6
    res = analyze_sb1_ztf_curve(
        df_z, ra, dec, pmra, pmdec,
        gaia_per_d=gaia_per_d,
        max_sep_arcsec=2.0,
        n_bls_periods=n_bls,
        skip_heavy_if_saturated=sat,
    )
    res["source_id"] = sid
    return res


def main() -> None:
    """Run complete Phase 1 fetch, neighbor/paramp/VSX crossmatch, ZTF download, and 44-core sweep."""
    parser = argparse.ArgumentParser(description="Color #17 Phase 1: Gaia DR3 SB1 high-f(M) fetch & sweep.")
    parser.add_argument("--fm-min", type=float, default=0.15, help="Minimum mass function f(M) in Msun.")
    parser.add_argument("--dl-workers", type=int, default=12, help="Polite SNAD ZTF download threads.")
    parser.add_argument("--cpu-workers", type=int, default=44, help="CPU workers for ZTF sweep.")
    parser.add_argument("--chunk-size", type=int, default=250, help="Stars per resumable checkpoint chunk.")
    parser.add_argument("--n-bls-periods", type=int, default=45_000, help="Dense log-BLS trial periods.")
    args = parser.parse_args()

    PROC_DIR.mkdir(parents=True, exist_ok=True)
    CHUNK_DIR.mkdir(parents=True, exist_ok=True)
    t_start = time.time()

    df_s = fetch_sb1_sample(fm_min=args.fm_min)
    df_g = fetch_gavo_gaia_and_halos(df_s)
    df_p = fetch_paramp_exact(df_g)
    df_v = fetch_vsx_matches(df_g)
    n_reused, n_dl_ok, n_dl_err = download_all_ztf(df_g, dl_workers=args.dl_workers)

    base = (
        df_s.merge(df_g, on="source_id", how="left")
        .merge(df_p, on="source_id", how="left")
        .merge(df_v, on="source_id", how="left")
    )
    assert len(base) == len(df_s), f"Base merge mismatch: {len(base)} != {len(df_s)}"

    n_tot = len(base)
    n_chunks = (n_tot + args.chunk_size - 1) // args.chunk_size
    print(f"[6/6] Running forced+blind sweep across {n_tot} SB1 orbits ({n_chunks} chunks, {args.cpu_workers} CPU workers)...", flush=True)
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
                    float(per) if math.isfinite(per) else float("nan"),
                    float(gm) if math.isfinite(gm) else float("nan"),
                    int(args.n_bls_periods),
                )
                for sid, ra, dec, pmra, pmdec, per, gm in zip(
                    sub["source_id"],
                    pd.to_numeric(sub["ra"], errors="coerce"),
                    pd.to_numeric(sub["dec"], errors="coerce"),
                    pd.to_numeric(sub["pmra"], errors="coerce"),
                    pd.to_numeric(sub["pmdec"], errors="coerce"),
                    pd.to_numeric(sub["gaia_per_d"], errors="coerce"),
                    pd.to_numeric(sub["phot_g_mean_mag"], errors="coerce"),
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
    n_sat = int((pd.to_numeric(merged["phot_g_mean_mag"], errors="coerce") < 12.6).sum())
    summary = {
        "n_total": int(n_tot),
        "fm_min_msun": float(args.fm_min),
        "n_gaia_dr3_matched": int(merged["gaia_dr3_match"].astype(str).str.lower().isin(["true", "1", "1.0"]).sum()),
        "n_paramp_exact_matched": int(merged["paramp_exact_match"].astype(str).str.lower().isin(["true", "1", "1.0"]).sum()),
        "n_halo_contaminated": int((merged["halo_class"].astype(str) != "CLEAN").sum()),
        "n_physical_wide_companions": int(merged["has_physical_wide_companion"].astype(str).str.lower().isin(["true", "1", "1.0"]).sum()),
        "n_ztf_reused_local": int(n_reused),
        "n_ztf_downloaded": int(n_dl_ok),
        "n_ztf_cached_files": int(len(list(ZTF_DIR.glob("*.csv")))),
        "n_ztf_download_errors": int(n_dl_err),
        "n_ztf_with_points": n_ztf_pos,
        "n_ztf_ge30_epochs": n_ztf_ge30,
        "n_saturated_bright_g12p6": n_sat,
        "n_bls_periods": int(args.n_bls_periods),
        "cpu_workers": int(args.cpu_workers),
        "elapsed_minutes": round((time.time() - t_start) / 60.0, 2),
    }
    SUMMARY_JSON.write_text(json.dumps(sanitize_json(summary), indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"\nColor #17 Phase 1 COMPLETE: {summary}", flush=True)


if __name__ == "__main__":
    main()
