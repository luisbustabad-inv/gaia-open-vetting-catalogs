"""Phase 2 (Color #15): Light-curve vetting, GAVO 30" halo & VSX enrichment, and 5-bucket classification.

Reuses all cached ``c012`` halo/VSX metadata and runs targeted GAVO ``gaia.dr3lite`` (``<= 30"``,
strict 64-bit Python ``int`` self-exclusion) + J2000-propagated Harvard VizieR ``B/vsx/vsx``
queries only for surviving/unvetted non-alias candidates. Zero re-downloads of ZTF light curves.

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import os

for _env_k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_env_k, "1")

import io
import json
import math
import sys
import time
from concurrent.futures import ProcessPoolExecutor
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

from wd_exoplanet_math import (
    BUCKET_CAND_TRANSIT_OR_DIPPER,
    BUCKET_FP_ALIAS_SUBHARM_OR_BLEND,
    BUCKET_LONGP_ROTATOR_OR_REFLECTION,
    BUCKET_QUIET_LONGP,
    BUCKET_STRONG_TRANSIT_OR_ECLIPSER,
    GAIA_DR3_EPOCH_MJD,
    J2000_EPOCH_MJD,
    SAFE_NA_VALUES,
    angular_sep_arcsec,
    classify_bright_halo_contamination,
    classify_c015_candidate,
    classify_vsx_provenance,
    is_extended_long_period_alias,
    propagate_ra_dec,
    sanitize_json,
    vet_candidate_lightcurve,
)

REPO_ROOT = Path(__file__).resolve().parents[2]
C015_ROOT = Path(__file__).resolve().parents[1]
RAW_DIR = C015_ROOT / "data" / "raw"
PROC_DIR = C015_ROOT / "data" / "processed"
REP_DIR = C015_ROOT / "reports"

FULL_48K_CSV = PROC_DIR / "c015_full_48k_exoplanet_metrics.csv"
TOP_CSV = PROC_DIR / "c015_top_exoplanet_and_longp_candidates.csv"
MASTER_CSV = PROC_DIR / "c015_candidates_master.csv"
CLEAN_CSV = PROC_DIR / "c015_clean_discoveries.csv"
SUMMARY_JSON = REP_DIR / "c015_phase2_summary.json"

PARENT_INDEX = REPO_ROOT / "c012_wd_ultrashort_bls_sweep" / "data" / "processed" / "c012_parent_index.csv"
C12_FULL_CSV = REPO_ROOT / "c012_wd_ultrashort_bls_sweep" / "data" / "processed" / "c012_full_48k_metrics.csv"

GAVO_CACHE_CSV = RAW_DIR / "gavo_halos_c015.csv"
VSX_CACHE_CSV = RAW_DIR / "vsx_c015_matches.csv"
GAVO_TAP_URL = "https://dc.g-vo.org/tap/sync"


def _parse_int_id(val: Any) -> int:
    """Parse a 64-bit Gaia DR3 source_id safely via Python int, returning -1 if missing."""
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
            resp = requests.post(url, data=data, timeout=timeout)
            resp.raise_for_status()
            return resp
        except Exception as exc:
            last_exc = exc
            if attempt < retries:
                time.sleep(2.0 * (2 ** (attempt - 1)))
    raise RuntimeError(f"POST {url} failed after {retries} retries: {last_exc}") from last_exc


def _vet_worker(args: tuple[str, str, dict[str, Any]]) -> dict[str, Any]:
    """Worker running raw ZTF transit-core vetting, sub-day check, and LS LONO for one star."""
    sid, ztf_path, row_meta = args
    df_z = None
    if ztf_path:
        p = Path(ztf_path)
        if p.exists() and p.stat().st_size > 20:
            try:
                df_z = pd.read_csv(p, dtype={"oid": str})
            except Exception:
                df_z = None
    res = vet_candidate_lightcurve(df_z, row_meta, max_sep_arcsec=2.0)
    res["source_id"] = sid
    return res


def fetch_gavo_halos(df_need: pd.DataFrame) -> pd.DataFrame:
    """Fetch GAVO ``gaia.dr3lite`` ``<= 30"`` neighbors with strict 64-bit self-exclusion."""
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    cached = pd.DataFrame()
    done_ids: set[str] = set()
    if GAVO_CACHE_CSV.exists() and GAVO_CACHE_CSV.stat().st_size > 50:
        cached = pd.read_csv(GAVO_CACHE_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
        done_ids = set(cached["source_id"].astype(str).tolist())

    missing = df_need[~df_need["source_id"].astype(str).isin(done_ids)].copy()
    if missing.empty:
        print(f"[GAVO 30\"] All {len(df_need)} targeted stars already cached (0 queries).", flush=True)
        return cached

    print(f"[GAVO 30\"] Querying {len(missing)} unvetted candidates (batch_size=20)...", flush=True)
    records = [
        (
            str(sid),
            int(sid),
            float(ra),
            float(dec),
            float(gmag),
        )
        for sid, ra, dec, gmag in zip(
            missing["source_id"],
            pd.to_numeric(missing["ra"], errors="coerce"),
            pd.to_numeric(missing["dec"], errors="coerce"),
            pd.to_numeric(missing["phot_g_mean_mag"], errors="coerce"),
        )
    ]

    rad_deg = 30.0 / 3600.0
    severity = {
        "CLEAN": 0,
        "BRIGHT_STAR_HALO_GLARE_30ARC": 1,
        "GAIA_WING_BLEND_6ARC": 2,
        "GAIA_NEIGHBOR_BLEND_2P5ARC": 3,
    }
    out_rows: list[dict[str, Any]] = []
    batch_size = 20
    for start in range(0, len(records), batch_size):
        batch = records[start : start + batch_size]
        clauses = [
            f"1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {rad_deg:.6f}))"
            for _, _, ra, dec, _ in batch
        ]
        q = (
            "SELECT source_id, ra, dec, phot_g_mean_mag, parallax, parallax_error "
            f"FROM gaia.dr3lite WHERE {' OR '.join(clauses)}"
        )
        r = _post_retry(GAVO_TAP_URL, {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=60)
        cat = pd.read_csv(io.StringIO(r.text), dtype={"source_id": str})
        if cat.empty:
            cat_ints = np.array([], dtype=np.int64)
            cat_ra = cat_dec = cat_g = cat_plx = cat_plxe = np.array([], dtype=float)
        else:
            cat_ints = np.array([_parse_int_id(s) for s in cat["source_id"].tolist()], dtype=np.int64)
            cat_ra = pd.to_numeric(cat["ra"], errors="coerce").to_numpy(float)
            cat_dec = pd.to_numeric(cat["dec"], errors="coerce").to_numpy(float)
            cat_g = pd.to_numeric(cat["phot_g_mean_mag"], errors="coerce").to_numpy(float)
            cat_plx = pd.to_numeric(cat["parallax"], errors="coerce").to_numpy(float)
            cat_plxe = pd.to_numeric(cat["parallax_error"], errors="coerce").to_numpy(float)

        for sid_s, sid_i, ra_t, dec_t, g_t in batch:
            if len(cat_ints) == 0:
                seps = g_nb = plx_nb = plxe_nb = np.array([], dtype=float)
                plx_t = plxe_t = float("nan")
            else:
                self_m = cat_ints == sid_i
                plx_t = float(cat_plx[self_m][0]) if np.any(self_m) else float("nan")
                plxe_t = float(cat_plxe[self_m][0]) if np.any(self_m) else float("nan")
                not_self = ~self_m
                seps_all = angular_sep_arcsec(cat_ra[not_self], cat_dec[not_self], ra_t, dec_t)
                m30 = seps_all <= 30.0
                seps = seps_all[m30]
                g_nb = cat_g[not_self][m30]
                plx_nb = cat_plx[not_self][m30]
                plxe_nb = cat_plxe[not_self][m30]

            n30 = int(len(seps))
            nearest_sep = float(np.min(seps)) if n30 else float("nan")
            worst_cls = "CLEAN"
            worst_sep = float("nan")
            worst_g = float("nan")
            sirius_like = False
            for s_i, g_i, px_i, pxe_i in zip(seps, g_nb, plx_nb, plxe_nb):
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
                    and math.isfinite(plx_t)
                    and math.isfinite(plxe_t)
                    and math.isfinite(px_i)
                    and math.isfinite(pxe_i)
                ):
                    comb_e = math.hypot(plxe_t, pxe_i)
                    if comb_e > 0.0 and abs(plx_t - px_i) / comb_e <= 3.0:
                        sirius_like = True

            out_rows.append({
                "source_id": sid_s,
                "n_gaia_nbr_30": n30,
                "nearest_nbr_arcsec": nearest_sep,
                "halo_class": worst_cls,
                "halo_worst_sep_arcsec": worst_sep,
                "halo_worst_gmag": worst_g,
                "has_sirius_like_companion": sirius_like,
            })

        if (start // batch_size + 1) % 10 == 0 or start + batch_size >= len(records):
            print(f"  [GAVO 30\"] {min(start + batch_size, len(records))}/{len(records)} fetched", flush=True)

    new_df = pd.DataFrame(out_rows)
    merged = pd.concat([cached, new_df], ignore_index=True) if not cached.empty else new_df
    merged = merged.drop_duplicates(subset=["source_id"], keep="last").reset_index(drop=True)
    min_sep = float(pd.to_numeric(merged["nearest_nbr_arcsec"], errors="coerce").min())
    assert math.isnan(min_sep) or min_sep > 0.02, f"Self-match detected in GAVO halos: min_sep={min_sep}"
    merged.to_csv(GAVO_CACHE_CSV, index=False)
    print(f"[GAVO 30\"] Cached {len(merged)} rows (min sep={min_sep:.3f}\", 0 self-matches).", flush=True)
    return merged


def fetch_vsx_matches(df_need: pd.DataFrame) -> pd.DataFrame:
    """Query Harvard VizieR ``B/vsx/vsx`` at J2000-propagated positions (preserving ``'NA'``)."""
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    cached = pd.DataFrame()
    done_ids: set[str] = set()
    if VSX_CACHE_CSV.exists() and VSX_CACHE_CSV.stat().st_size > 50:
        cached = pd.read_csv(VSX_CACHE_CSV, dtype=str, keep_default_na=False, na_values=SAFE_NA_VALUES)
        done_ids = set(cached["source_id"].astype(str).tolist())

    missing = df_need[~df_need["source_id"].astype(str).isin(done_ids)].copy()
    if missing.empty:
        print(f"[VSX] All {len(df_need)} targeted stars already cached (0 queries).", flush=True)
        return cached

    ra_j, dec_j = propagate_ra_dec(
        pd.to_numeric(missing["ra"], errors="coerce").to_numpy(float),
        pd.to_numeric(missing["dec"], errors="coerce").to_numpy(float),
        pd.to_numeric(missing["pmra"], errors="coerce").fillna(0.0).to_numpy(float),
        pd.to_numeric(missing["pmdec"], errors="coerce").fillna(0.0).to_numpy(float),
        GAIA_DR3_EPOCH_MJD,
        J2000_EPOCH_MJD,
    )
    sids = missing["source_id"].astype(str).tolist()
    viz = Vizier(
        columns=["Name", "Type", "Period", "RAJ2000", "DEJ2000"],
        row_limit=-1,
        vizier_server="vizier.cfa.harvard.edu",
        timeout=90,
    )

    out_rows: list[dict[str, Any]] = []
    chunk_size = 150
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
            raise RuntimeError(f"VizieR VSX batch [{start}:{end}] failed: {last_exc}")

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
                out_rows.append({
                    "source_id": sids[ai], "vsx_name": "", "vsx_type": "",
                    "vsx_period_d": "", "vsx_sep_arcsec": "", "vsx_provenance": "NOT_IN_VSX",
                })
                continue
            ra_c = pd.to_numeric([h.get("RAJ2000", "") for h in hits], errors="coerce")
            dec_c = pd.to_numeric([h.get("DEJ2000", "") for h in hits], errors="coerce")
            seps = angular_sep_arcsec(ra_c, dec_c, float(ra_j[ai]), float(dec_j[ai]))
            provs = [classify_vsx_provenance(h.get("Name", "")) for h in hits]
            indep_idx = [i for i, p in enumerate(provs) if p == "VSX_INDEPENDENT" and math.isfinite(seps[i])]
            bi = min(indep_idx, key=lambda i: seps[i]) if indep_idx else (int(np.nanargmin(seps)) if np.any(np.isfinite(seps)) else 0)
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
        print(f"  [VSX] {end}/{len(sids)} processed", flush=True)

    new_df = pd.DataFrame(out_rows)
    merged = pd.concat([cached, new_df], ignore_index=True) if not cached.empty else new_df
    merged = merged.drop_duplicates(subset=["source_id"], keep="last").reset_index(drop=True)
    merged.to_csv(VSX_CACHE_CSV, index=False)
    print(f"[VSX] Cached {len(merged)} rows.", flush=True)
    return merged


def _audit_wd1856(idx_df: pd.DataFrame) -> dict[str, Any]:
    """Audit real SNAD ZTF DR coverage of WD 1856+534 b (Gaia DR3 2146576589564898688)."""
    sid = "2146576589564898688"
    sub = idx_df[idx_df["source_id"] == sid]
    if sub.empty:
        return {"source_id": sid, "present_in_sample": False}
    r = sub.iloc[0]
    p_ztf = Path(str(r["ztf_csv_path"]))
    if not p_ztf.exists():
        return {"source_id": sid, "present_in_sample": True, "ztf_cached": False}
    dz = pd.read_csv(p_ztf, dtype={"oid": str})
    dz = dz[pd.to_numeric(dz["catflags"], errors="coerce") == 0].copy()
    dz["filtercode"] = dz["filtercode"].astype(str).str.strip()
    dz = dz[dz["filtercode"].isin(["zg", "zr"])].copy()
    for col in ("mjd", "mag", "magerr"):
        dz[col] = pd.to_numeric(dz[col], errors="coerce")
    dz = dz[np.isfinite(dz["mjd"]) & np.isfinite(dz["mag"]) & np.isfinite(dz["magerr"]) & (dz["mag"] < 99.0) & (dz["magerr"] > 0.0)].copy()
    grp = dz.groupby(["filtercode", "oid"])["mag"].transform("size")
    dz = dz[grp >= 5].copy()
    dz["y_rel"] = dz["mag"] - dz.groupby(["filtercode", "oid"])["mag"].transform("median")
    t = dz["mjd"].to_numpy(float)
    y = dz["y_rel"].to_numpy(float)
    # Vanderburg+2020 ephemeris: P = 1.4079405 d, T0_BJD = 2458779.3787728 -> MJD ~ 58778.8780
    per = 1.4079405
    t0_mjd = 2458779.3787728 - 2400000.5
    ph_d = ((t - t0_mjd + 0.5 * per) % per) - 0.5 * per
    in_7m = np.abs(ph_d) <= (7.0 / 1440.0)
    return {
        "source_id": sid,
        "present_in_sample": True,
        "n_ztf_clean": int(len(dz)),
        "n_within_7min_of_vanderburg2020": int(np.sum(in_7m)),
        "max_y_rel_in_window_mag": round(float(np.max(y[in_7m])), 3) if np.any(in_7m) else None,
        "max_y_rel_overall_mag": round(float(np.max(y)), 3) if len(y) else None,
        "note": "Deep WD 1856+534 b transit core points are absent from SNAD ZTF DR catflags==0.",
    }


def _clean_str(val: Any) -> str:
    """Return stripped text or empty string for NaN/None."""
    if val is None or (isinstance(val, float) and not math.isfinite(val)):
        return ""
    s = str(val).strip()
    return "" if s.lower() == "nan" else s


def main() -> None:
    """Run complete Phase 2 vetting, enrichment, 5-bucket classification, and summary JSON."""
    PROC_DIR.mkdir(parents=True, exist_ok=True)
    REP_DIR.mkdir(parents=True, exist_ok=True)

    df_idx = pd.read_csv(
        PARENT_INDEX,
        dtype={"source_id": str, "ztf_csv_path": str},
        usecols=["source_id", "pmra", "pmdec", "ztf_csv_path"],
        keep_default_na=False,
        na_values=SAFE_NA_VALUES,
    )
    df_c12 = pd.read_csv(
        C12_FULL_CSV,
        dtype={
            "source_id": str,
            "halo_reason": str,
            "vsx_name": str,
            "vsx_type": str,
            "vsx_provenance": str,
            "final_bucket": str,
        },
        usecols=[
            "source_id", "bls_period_d", "bls_snr", "snr_lono", "ls_period_d",
            "log10_ls_fap", "halo_reason", "vsx_name", "vsx_type",
            "vsx_period_d", "vsx_provenance", "final_bucket",
        ],
        keep_default_na=False,
        na_values=SAFE_NA_VALUES,
    ).rename(columns={
        "bls_period_d": "c12_bls_p",
        "bls_snr": "c12_bls_snr",
        "snr_lono": "c12_snr_lono",
        "ls_period_d": "c12_ls_p",
        "log10_ls_fap": "c12_ls_fap",
        "halo_reason": "c12_halo",
        "vsx_name": "c12_vsx_name",
        "vsx_type": "c12_vsx_type",
        "vsx_period_d": "c12_vsx_p",
        "vsx_provenance": "c12_vsx_prov",
        "final_bucket": "c12_bucket",
    })
    df_top = pd.read_csv(
        TOP_CSV,
        dtype={"source_id": str, "prev_c89_bucket": str, "prev_halo_reason": str, "prev_vsx_name": str, "prev_vsx_type": str},
        keep_default_na=False,
        na_values=SAFE_NA_VALUES,
    )
    df = df_top.merge(df_idx, on="source_id", how="left").merge(df_c12, on="source_id", how="left")
    assert len(df) == len(df_top), f"Merge changed candidate count: {len(df)} != {len(df_top)}"

    print(f"[1/4] Vetting {len(df)} Phase-1 raw candidates directly on unclipped ZTF DR curves (12 workers)...", flush=True)
    t0 = time.time()
    rec_list = df.to_dict(orient="records")
    jobs = [(str(r["source_id"]), _clean_str(r.get("ztf_csv_path")), r) for r in rec_list]
    vet_rows: list[dict[str, Any]] = []
    with ProcessPoolExecutor(max_workers=12) as pool:
        for i, res in enumerate(pool.map(_vet_worker, jobs, chunksize=25), 1):
            vet_rows.append(res)
            if i % 1500 == 0 or i == len(jobs):
                print(f"  [ZTF vet] {i}/{len(jobs)} done ({time.time() - t0:.1f}s)", flush=True)
    df_vet = pd.DataFrame(vet_rows)
    df = df.merge(df_vet, on="source_id", how="left")
    assert len(df) == len(df_top)

    # Combine existing halo knowledge from Color #12 and Colors #8-#9.
    c12_h = df["c12_halo"].map(_clean_str)
    prev_h = df["prev_halo_reason"].map(_clean_str)
    df["halo_class"] = np.where(
        (c12_h != "") & (c12_h != "NOT_CHECKED"),
        c12_h,
        np.where(prev_h != "", prev_h, "NOT_CHECKED"),
    )

    # Targeted enrichment: any star with halo_class == NOT_CHECKED that is a clean-core transit,
    # non-alias dual-band LS rotator, or >=4-night deep dipper.
    tr_lono_s = pd.to_numeric(df["best_tr_lono"], errors="coerce")
    ls_fap_s = pd.to_numeric(df["ls_log10_fap"], errors="coerce")
    ls_dual_s = df["ls_dual_agree"].astype(str).str.lower().isin(["true", "1", "1.0"])
    ls_alias_s = df["ls_is_ext_alias"].astype(str).str.lower().isin(["true", "1", "1.0"])
    dip5_n_s = pd.to_numeric(df["n_dip5_nights"], errors="coerce").fillna(0)
    needs_enrich = (
        (tr_lono_s >= 10.0)
        | ((ls_fap_s <= -6.0) & ls_dual_s & (~ls_alias_s))
        | (dip5_n_s >= 4)
    )
    need_halo_df = df[needs_enrich & (df["halo_class"] == "NOT_CHECKED")].copy()
    print(f"[2/4] Targeted GAVO 30\" & VSX enrichment: {int(needs_enrich.sum())} priority stars ({len(need_halo_df)} missing halo)...", flush=True)

    df_gavo = fetch_gavo_halos(need_halo_df)
    gavo_map = {str(r["source_id"]): r for r in df_gavo.to_dict(orient="records")} if not df_gavo.empty else {}

    new_halo = []
    new_nbr_sep = []
    new_sirius = []
    for sid, cur_h in zip(df["source_id"].astype(str), df["halo_class"].tolist()):
        gm = gavo_map.get(sid)
        if gm is not None:
            new_halo.append(_clean_str(gm.get("halo_class")) or "CLEAN")
            new_nbr_sep.append(gm.get("nearest_nbr_arcsec", float("nan")))
            new_sirius.append(str(gm.get("has_sirius_like_companion", False)).lower() in ("true", "1", "1.0"))
        else:
            new_halo.append(cur_h)
            new_nbr_sep.append(float("nan"))
            new_sirius.append(False)
    df["halo_class"] = new_halo
    df["gavo_nearest_nbr_arcsec"] = new_nbr_sep
    df["gavo_sirius_like"] = new_sirius

    # Enrich VSX for all priority stars missing independent/cached VSX metadata.
    c12_vn = df["c12_vsx_name"].map(_clean_str)
    prev_vn = df["prev_vsx_name"].map(_clean_str)
    df["vsx_name"] = np.where(c12_vn != "", c12_vn, prev_vn)
    df["vsx_type"] = np.where(df["c12_vsx_type"].map(_clean_str) != "", df["c12_vsx_type"].map(_clean_str), df["prev_vsx_type"].map(_clean_str))
    df["vsx_period_d"] = np.where(df["c12_vsx_p"].map(_clean_str) != "", df["c12_vsx_p"].map(_clean_str), df["prev_vsx_period_d"].map(_clean_str))
    df["vsx_provenance"] = [classify_vsx_provenance(n) for n in df["vsx_name"].tolist()]

    need_vsx_df = df[needs_enrich & (df["c12_vsx_prov"].map(_clean_str) == "") & (df["prev_vsx_name"].map(_clean_str) == "")].copy()
    df_vsx = fetch_vsx_matches(need_vsx_df) if not need_vsx_df.empty else pd.DataFrame()
    vsx_map = {str(r["source_id"]): r for r in df_vsx.to_dict(orient="records")} if not df_vsx.empty else {}
    if vsx_map:
        vn_l, vt_l, vp_l, vpr_l = [], [], [], []
        for sid, vn0, vt0, vp0, vpr0 in zip(
            df["source_id"].astype(str),
            df["vsx_name"].tolist(),
            df["vsx_type"].tolist(),
            df["vsx_period_d"].tolist(),
            df["vsx_provenance"].tolist(),
        ):
            vm = vsx_map.get(sid)
            if vm is not None:
                vn_l.append(_clean_str(vm.get("vsx_name")))
                vt_l.append(_clean_str(vm.get("vsx_type")))
                vp_l.append(_clean_str(vm.get("vsx_period_d")))
                vpr_l.append(_clean_str(vm.get("vsx_provenance")) or "NOT_IN_VSX")
            else:
                vn_l.append(vn0)
                vt_l.append(vt0)
                vp_l.append(vp0)
                vpr_l.append(vpr0)
        df["vsx_name"] = vn_l
        df["vsx_type"] = vt_l
        df["vsx_period_d"] = vp_l
        df["vsx_provenance"] = vpr_l

    print("[3/4] Classifying all 6,658 triggered candidates into final 5 buckets...", flush=True)
    fb_list, bc_list, rsn_list = [], [], []
    for rec in df.to_dict(orient="records"):
        fb, bc, rsn = classify_c015_candidate(rec)
        fb_list.append(fb)
        bc_list.append(bc)
        rsn_list.append(rsn)
    df["final_bucket"] = fb_list
    df["blind_class"] = bc_list
    df["decision_reason"] = rsn_list

    # Drop local filesystem path column before writing public CSVs.
    drop_local = [c for c in ("ztf_csv_path",) if c in df.columns]
    df_out = df.drop(columns=drop_local)

    # Attach c008/c009 final_reason for transparent rotator reconciliation.
    c89_reason_map: dict[str, str] = {}
    for c_rel in (
        "c008_100pc_wd_eclipse_sweep/data/processed/color8_100pc_wd_master.csv",
        "c009_100_200pc_wd_eclipse_sweep/data/processed/color9_100_200pc_wd_master.csv",
    ):
        cp = REPO_ROOT / c_rel
        if cp.exists():
            dc = pd.read_csv(cp, dtype={"source_id": str}, usecols=["source_id", "final_reason"], keep_default_na=False, na_values=SAFE_NA_VALUES)
            for s, rsn in zip(dc["source_id"].astype(str), dc["final_reason"].astype(str)):
                c89_reason_map[s] = rsn
    df_out["c89_final_reason"] = df_out["source_id"].astype(str).map(lambda s: c89_reason_map.get(s, ""))

    # Provenance: flag the 265 c008_100pc WDs outside c008 v1.0's strict 3.5*(BP-RP)+9.0 ADQL cut.
    w11_path = REPO_ROOT / "c008_100pc_wd_eclipse_sweep" / "data" / "processed" / "wd_100pc_sample_11391.csv"
    c8_strict_fail: set[str] = set()
    if w11_path.exists():
        dw11 = pd.read_csv(w11_path, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
        plx_w = pd.to_numeric(dw11["parallax"], errors="coerce")
        mg_w = pd.to_numeric(dw11["phot_g_mean_mag"], errors="coerce") + 5.0 * np.log10(np.where(plx_w > 0, plx_w, 1.0)) - 10.0
        bprp_w = pd.to_numeric(dw11["bp_rp"], errors="coerce")
        ok_adql = (
            (plx_w >= 10.0)
            & ((plx_w - 3.0 * pd.to_numeric(dw11["parallax_error"], errors="coerce")) >= 10.0)
            & (pd.to_numeric(dw11["parallax_over_error"], errors="coerce") >= 10.0)
            & (pd.to_numeric(dw11["phot_bp_mean_flux_over_error"], errors="coerce") >= 10.0)
            & (pd.to_numeric(dw11["phot_rp_mean_flux_over_error"], errors="coerce") >= 10.0)
            & (bprp_w >= -0.6) & (bprp_w <= 2.0)
            & (mg_w > (3.5 * bprp_w + 9.0))
        )
        c8_strict_fail = set(dw11.loc[~ok_adql, "source_id"].astype(str).tolist())
    df_out["passes_c008_v1_0_strict_adql"] = ~df_out["source_id"].astype(str).isin(c8_strict_fail)

    df_out.to_csv(MASTER_CSV, index=False)

    # Export v1.0 -> v1.1 label transition ledger if baseline CSV exists.
    base_v10_p = PROC_DIR / "c015_v1_0_baseline_labels.csv"
    trans_csv_p = PROC_DIR / "c015_v1_0_to_v1_1_transitions.csv"
    if base_v10_p.exists():
        dv10 = pd.read_csv(base_v10_p, dtype={"source_id": str}, keep_default_na=False).rename(
            columns={"final_bucket": "v1_0_bucket", "blind_class": "v1_0_class", "decision_reason": "v1_0_reason"}
        )
        dtr = dv10.merge(
            df_out[["source_id", "final_bucket", "blind_class", "decision_reason", "best_tr_perm_fap", "best_tr_perm_trials"]].rename(
                columns={"final_bucket": "v1_1_bucket", "blind_class": "v1_1_class", "decision_reason": "v1_1_reason"}
            ),
            on="source_id",
            how="inner",
        )
        dtr = dtr[(dtr["v1_0_bucket"] != dtr["v1_1_bucket"]) | (dtr["v1_0_class"] != dtr["v1_1_class"])].reset_index(drop=True)
        dtr.to_csv(trans_csv_p, index=False)

    clean_buckets = [
        BUCKET_STRONG_TRANSIT_OR_ECLIPSER,
        BUCKET_CAND_TRANSIT_OR_DIPPER,
        BUCKET_LONGP_ROTATOR_OR_REFLECTION,
    ]
    b_rank = {b: i for i, b in enumerate(clean_buckets)}
    clean_df = df_out[df_out["final_bucket"].isin(clean_buckets)].copy()
    clean_df["_rank"] = clean_df["final_bucket"].map(b_rank)
    clean_df["_sig"] = np.where(
        clean_df["final_bucket"] == BUCKET_LONGP_ROTATOR_OR_REFLECTION,
        -pd.to_numeric(clean_df["ls_log10_fap"], errors="coerce").fillna(0.0),
        pd.to_numeric(clean_df["best_tr_lono"], errors="coerce").fillna(0.0),
    )
    clean_df = clean_df.sort_values(["_rank", "_sig"], ascending=[True, False]).drop(columns=["_rank", "_sig"])
    clean_df.to_csv(CLEAN_CSV, index=False)

    # Update full 48k table with final_bucket & decision_reason (gitignored, local archive).
    df_full = pd.read_csv(FULL_48K_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
    for col in ("final_bucket", "blind_class", "decision_reason"):
        if col in df_full.columns:
            df_full = df_full.drop(columns=[col])
    df_full = df_full.merge(df_out[["source_id", "final_bucket", "blind_class", "decision_reason"]], on="source_id", how="left")
    df_full["final_bucket"] = df_full["final_bucket"].replace("", BUCKET_QUIET_LONGP).fillna(BUCKET_QUIET_LONGP)
    df_full["blind_class"] = df_full["blind_class"].replace("", "BLIND_QUIET").fillna("BLIND_QUIET")
    df_full["decision_reason"] = df_full["decision_reason"].replace("", "BELOW_PHASE1_TRIGGER").fillna("BELOW_PHASE1_TRIGGER")
    df_full.to_csv(FULL_48K_CSV, index=False)

    # Summary statistics (strictly computed from final tables!)
    # Check 0.92-0.96 c/d lunar wing audit.
    best_tr_f = 1.0 / pd.to_numeric(clean_df["best_tr_period_d"], errors="coerce")
    rot_f = 1.0 / pd.to_numeric(clean_df["ls_period_d"], errors="coerce")
    n_092_096_tr = int(((clean_df["final_bucket"] != BUCKET_LONGP_ROTATOR_OR_REFLECTION) & (best_tr_f >= 0.92) & (best_tr_f <= 0.96)).sum())
    n_092_096_rot = int(((clean_df["final_bucket"] == BUCKET_LONGP_ROTATOR_OR_REFLECTION) & (rot_f >= 0.92) & (rot_f <= 0.96)).sum())
    tested_pfaps = [float(v) for v in pd.to_numeric(df_out["best_tr_perm_fap"], errors="coerce").tolist() if math.isfinite(float(v))]

    bucket_order = [
        BUCKET_STRONG_TRANSIT_OR_ECLIPSER,
        BUCKET_CAND_TRANSIT_OR_DIPPER,
        BUCKET_LONGP_ROTATOR_OR_REFLECTION,
        BUCKET_FP_ALIAS_SUBHARM_OR_BLEND,
        BUCKET_QUIET_LONGP,
    ]
    bucket_counts = {b: int((df_full["final_bucket"] == b).sum()) for b in bucket_order}

    fp_df = df_out[df_out["final_bucket"] == BUCKET_FP_ALIAS_SUBHARM_OR_BLEND]
    fp_breakdown = fp_df["blind_class"].value_counts().to_dict()

    n_rescued_c89 = int(clean_df["prev_c89_bucket"].astype(str).str.contains("QUIET", na=False).sum())
    n_rescued_c12 = int((clean_df["c12_bucket"].astype(str) == "QUIET_NO_ULTRASHORT_DETECTION").sum())
    n_absent_indep_vsx = int((clean_df["vsx_provenance"].astype(str) != "VSX_INDEPENDENT").sum())

    # Controls & notable benchmarks
    ctrl_sids = ["847322662964518400", "6045834907766221056", "2428675569186550784", "1545014807135001088"]
    ctrl_rows = []
    for csid in ctrl_sids:
        sub = df_out[df_out["source_id"] == csid]
        if not sub.empty:
            r = sub.iloc[0]
            ctrl_rows.append({
                "source_id": csid,
                "vsx_name": _clean_str(r.get("vsx_name")),
                "vsx_type": _clean_str(r.get("vsx_type")),
                "vsx_period_d": _clean_str(r.get("vsx_period_d")),
                "bls_period_d": round(float(r["bls_period_d"]), 6) if pd.notna(pd.to_numeric(r.get("bls_period_d"), errors="coerce")) else None,
                "exo_period_d": round(float(r["exo_period_d"]), 6) if pd.notna(pd.to_numeric(r.get("exo_period_d"), errors="coerce")) else None,
                "ls_period_d": round(float(r["ls_period_d"]), 6) if pd.notna(pd.to_numeric(r.get("ls_period_d"), errors="coerce")) else None,
                "halo_class": _clean_str(r.get("halo_class")),
                "final_bucket": _clean_str(r.get("final_bucket")),
                "decision_reason": _clean_str(r.get("decision_reason")),
            })

    # Fortnightly lunar beat spike count at f = 1 - 2/P_syn = 0.93227 c/d (P = 1.0726 d)
    ls_dual_mask = (pd.to_numeric(df_out["ls_log10_fap"], errors="coerce") <= -6.0) & (
        df_out["ls_dual_agree"].astype(str).str.lower().isin(["true", "1", "1.0"])
    )
    ls_freqs_raw = 1.0 / pd.to_numeric(df_out.loc[ls_dual_mask, "ls_period_d"], errors="coerce")
    f_lunar_beat = 1.0 - 2.0 / 29.530588
    n_lunar_spike = int((np.abs(ls_freqs_raw - f_lunar_beat) <= 0.006).sum())
    n_ls_alias_total = int(df_out.loc[ls_dual_mask, "ls_is_ext_alias"].astype(str).str.lower().isin(["true", "1", "1.0"]).sum())

    def _serialize_transit(sub_df: pd.DataFrame) -> list[dict[str, Any]]:
        """Serialize transit/eclipser discovery rows cleanly for JSON reports."""
        out_l = []
        for r in sub_df.to_dict(orient="records"):
            out_l.append({
                "source_id": str(r["source_id"]),
                "phot_g_mean_mag": round(float(r["phot_g_mean_mag"]), 2),
                "abs_mag_g": round(float(r["abs_mag_g"]), 2),
                "dist_pc": round(float(r["dist_pc"]), 1),
                "engine": _clean_str(r.get("best_tr_engine")),
                "period_d": round(float(r["best_tr_period_d"]), 6),
                "dur_min": round(float(r["best_tr_dur_min"]), 1),
                "depth_mag": round(float(r["best_tr_depth_mag"]), 2),
                "n_real_dip": int(r["best_tr_n_real_dip"]),
                "n_nights": int(r["best_tr_n_real_dip_nights"]),
                "snr_lono": round(float(r["best_tr_lono"]), 1),
                "perm_fap": round(float(r["best_tr_perm_fap"]), 4) if pd.notna(pd.to_numeric(r.get("best_tr_perm_fap"), errors="coerce")) else None,
                "perm_trials": int(r["best_tr_perm_trials"]) if pd.notna(pd.to_numeric(r.get("best_tr_perm_trials"), errors="coerce")) else 0,
                "perm_hits": int(r["best_tr_perm_hits"]) if pd.notna(pd.to_numeric(r.get("best_tr_perm_hits"), errors="coerce")) else None,
                "perm_hits_200": int(r["best_tr_perm_hits_200"]) if pd.notna(pd.to_numeric(r.get("best_tr_perm_hits_200"), errors="coerce")) else None,
                "near_dip4_frac": round(float(r["best_tr_near_dip4_frac"]), 2),
                "n_dip5_near": int(r["best_tr_n_dip5_near"]),
                "chi2_trim_comb": round(float(r["chi2_trim_comb"]), 2),
                "prev_c89_bucket": _clean_str(r.get("prev_c89_bucket")),
                "c89_final_reason": _clean_str(r.get("c89_final_reason")),
                "c12_bucket": _clean_str(r.get("c12_bucket")),
                "vsx_provenance": _clean_str(r.get("vsx_provenance")),
                "vsx_name": _clean_str(r.get("vsx_name")),
            })
        return out_l

    def _serialize_rot(sub_df: pd.DataFrame) -> list[dict[str, Any]]:
        """Serialize long-period rotator discovery rows cleanly for JSON reports."""
        out_l = []
        for r in sub_df.to_dict(orient="records"):
            out_l.append({
                "source_id": str(r["source_id"]),
                "phot_g_mean_mag": round(float(r["phot_g_mean_mag"]), 2),
                "abs_mag_g": round(float(r["abs_mag_g"]), 2),
                "dist_pc": round(float(r["dist_pc"]), 1),
                "ls_period_d": round(float(r["ls_period_d"]), 6),
                "ls_amp_mag": round(float(r["ls_amp_mag"]), 4),
                "ls_log10_fap": round(float(r["ls_log10_fap"]), 1),
                "ls_lono_log10_fap": round(float(r["ls_lono_log10_fap"]), 1),
                "chi2_trim_comb": round(float(r["chi2_trim_comb"]), 2),
                "prev_c89_bucket": _clean_str(r.get("prev_c89_bucket")),
                "c89_final_reason": _clean_str(r.get("c89_final_reason")),
                "c12_bucket": _clean_str(r.get("c12_bucket")),
                "vsx_provenance": _clean_str(r.get("vsx_provenance")),
                "vsx_name": _clean_str(r.get("vsx_name")),
                "vsx_type": _clean_str(r.get("vsx_type")),
            })
        return out_l

    strong_df = clean_df[clean_df["final_bucket"] == BUCKET_STRONG_TRANSIT_OR_ECLIPSER]
    cand_df = clean_df[clean_df["final_bucket"] == BUCKET_CAND_TRANSIT_OR_DIPPER]
    rot_df = clean_df[clean_df["final_bucket"] == BUCKET_LONGP_ROTATOR_OR_REFLECTION]
    c89_rot_recon = (
        rot_df.groupby(["prev_c89_bucket", "c89_final_reason"]).size().reset_index(name="count").to_dict(orient="records")
        if not rot_df.empty else []
    )

    summary = {
        "version": "1.1",
        "n_total_searched": int(len(df_full)),
        "n_phase1_triggered": int(len(df_out)),
        "final_bucket_counts": bucket_counts,
        "fp_breakdown": fp_breakdown,
        "n_gavo_queried_new": int(len(df_gavo)),
        "n_gavo_sirius_like_new": int(df_gavo["has_sirius_like_companion"].astype(str).str.lower().isin(["true", "1", "1.0"]).sum()) if not df_gavo.empty else 0,
        "n_vsx_queried_new": int(len(df_vsx)),
        "n_ls_dual_raw": int(ls_dual_mask.sum()),
        "n_ls_ext_alias_killed": n_ls_alias_total,
        "n_lunar_fortnightly_spike_1p0726d": n_lunar_spike,
        "n_clean_total": int(len(clean_df)),
        "n_rescued_from_c89_quiet": n_rescued_c89,
        "n_rescued_from_c12_quiet": n_rescued_c12,
        "n_clean_absent_from_indep_vsx": n_absent_indep_vsx,
        "n_flat_core_vetoed_total": int(df_out["had_flat_core_contradiction"].astype(str).str.lower().isin(["true", "1", "1.0"]).sum()),
        "n_subday_subharmonic_vetoed": int((df_out["blind_class"] == "BLIND_FP_SUBDAY_SUBHARMONIC").sum()),
        "n_ls_diurnal_beat_impostors_killed": int(df_out["decision_reason"].astype(str).str.contains("LS_DIURNAL_BEAT_TRUE_P", na=False).sum()),
        "n_c008_query_sensitive_triggered": int((~df_out["passes_c008_v1_0_strict_adql"]).sum()),
        "n_c008_query_sensitive_clean": int((~clean_df["source_id"].astype(str).isin(c8_strict_fail)).eq(False).sum()),
        "n_trap18_tested": int(len(tested_pfaps)),
        "n_trap18_rejected": int((df_out["blind_class"] == "BLIND_FP_CHANCE_DIP_ALIGNMENT").sum()),
        "n_trap18_refined_3000": int((pd.to_numeric(df_out["best_tr_perm_trials"], errors="coerce") >= 3000).sum()),
        "trap18_median_perm_fap": round(float(np.median(tested_pfaps)), 3) if tested_pfaps else None,
        "n_weak_rotators_demoted_lono_gt_m15": int((df_out["blind_class"] == "BLIND_FP_WEAK_LS_LONO").sum()),
        "n_092_096_surviving_transits": n_092_096_tr,
        "n_092_096_surviving_rotators": n_092_096_rot,
        "c89_rotator_reconciliation": c89_rot_recon,
        "wd1856_audit": _audit_wd1856(df_idx),
        "positive_controls": ctrl_rows,
        "top_strong_transits": _serialize_transit(strong_df.head(20)),
        "top_candidate_transits": _serialize_transit(cand_df.head(20)),
        "top_rotators": _serialize_rot(rot_df.head(25)),
    }
    SUMMARY_JSON.write_text(json.dumps(sanitize_json(summary), indent=2, allow_nan=False) + "\n", encoding="utf-8")

    print("\n=== COLOR #15 v1.1 FINAL 5-BUCKET COUNTS (N = 48,487 WDs) ===", flush=True)
    for b, cnt in bucket_counts.items():
        print(f"  {b:<44s}: {cnt:6d} ({100.0 * cnt / len(df_full):6.3f}%)", flush=True)
    print("\n=== FORENSIC FP BREAKDOWN (among 6,658 raw triggers) ===", flush=True)
    for k, v in fp_breakdown.items():
        print(f"  {k:<36s}: {v:5d}", flush=True)
    print(f"\nTrap #18: rejected {summary['n_trap18_rejected']}/{summary['n_trap18_tested']} (median p_chance={summary['trap18_median_perm_fap']})")
    print(f"Weak rotators demoted (LONO > -15): {summary['n_weak_rotators_demoted_lono_gt_m15']}")
    print(f"0.92-0.96 c/d surviving: transits={n_092_096_tr}, rotators={n_092_096_rot}")
    print(f"Clean discoveries: {len(clean_df)} ({len(strong_df)} strong + {len(cand_df)} candidate + {len(rot_df)} rotators)")
    print(f"Rescued from c008/c009 QUIET: {n_rescued_c89} | Rescued from c012 QUIET: {n_rescued_c12} | Absent from indep. VSX: {n_absent_indep_vsx}")
    print(f"Saved:\n  {MASTER_CSV}\n  {CLEAN_CSV}\n  {SUMMARY_JSON}", flush=True)


if __name__ == "__main__":
    main()
