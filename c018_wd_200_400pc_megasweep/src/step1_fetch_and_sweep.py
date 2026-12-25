"""Phase 1 (Color #18): Fetch ~58k 200-400 pc GF21 WDs, GAVO halos, VSX & 4-engine ZTF mega-sweep.

Strictly disjoint from Colors #8-#9 (0-200 pc). Uses live-editable ``workers_config.json`` so
CPU workers start gently (12 threads) and auto-scale to turbo (36 threads) after
``auto_turbo_after_utc``, recycling the process pool every 15 chunks for 24-48 h stability.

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
from datetime import datetime, timezone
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

from wd400_mega_math import (
    GAIA_DR3_EPOCH_MJD,
    J2000_EPOCH_MJD,
    SAFE_NA_VALUES,
    analyze_wd400_curve,
    angular_sep_arcsec,
    classify_bright_halo_contamination,
    classify_vsx_provenance,
    propagate_ra_dec,
    sanitize_json,
)

C18_ROOT = Path(__file__).resolve().parents[1]
REPO_ROOT = C18_ROOT.parent
RAW_DIR = C18_ROOT / "data" / "raw"
ZTF_DIR = RAW_DIR / "ztf"
CHUNK_DIR = RAW_DIR / "chunks"
PROC_DIR = C18_ROOT / "data" / "processed"
CFG_PATH = C18_ROOT / "workers_config.json"

SAMPLE_CSV = RAW_DIR / "gf21_200_400pc_sample.csv"
GAVO_CSV = RAW_DIR / "gavo_gaia_halos_c018.csv"
VSX_CSV = RAW_DIR / "vsx_matches_c018.csv"
MANIFEST_CSV = RAW_DIR / "ztf_dl_manifest.csv"
METRICS_CSV = PROC_DIR / "c018_phase1_full_metrics.csv"
SUMMARY_JSON = PROC_DIR / "phase1_summary.json"
PROGRESS_LOG = PROC_DIR / "sweep_progress.log"

GAVO_TAP_URL = "https://dc.g-vo.org/tap/sync"
SNAD_ZTF_URL = "https://db.ztf.snad.space/api/v3/data/latest/circle/full/json"


def _cell_str(val: Any) -> str:
    """Safely format VizieR/masked values as trimmed strings without 'nan' or 'None'."""
    if val is None or np.ma.is_masked(val):
        return ""
    if isinstance(val, (float, np.floating)) and not math.isfinite(float(val)):
        return ""
    s = str(val).strip()
    return "" if s.lower() in ("nan", "none", "--", "") else s


def _int_id_str(val: Any) -> str:
    """Parse exact 64-bit Gaia source_id via Python int (never float64)."""
    if val is None or np.ma.is_masked(val):
        return ""
    if isinstance(val, (int, np.integer)):
        return str(int(val))
    s = str(val).strip()
    if s.isdigit():
        return str(int(s))
    return ""


def _read_workers_cfg() -> tuple[int, int]:
    """Read live-editable ``workers_config.json`` with automatic turbo schedule."""
    dl_w, cpu_w = 10, 12
    if not CFG_PATH.exists():
        return dl_w, cpu_w
    try:
        cfg = json.loads(CFG_PATH.read_text(encoding="utf-8"))
        dl_w = max(1, min(16, int(cfg.get("dl_workers", 10))))
        cpu_w = max(1, min(56, int(cfg.get("cpu_workers", 12))))
        turbo_utc = str(cfg.get("auto_turbo_after_utc", "") or "").strip()
        turbo_w = max(1, min(56, int(cfg.get("turbo_cpu_workers", cpu_w))))
        if turbo_utc:
            dt_t = datetime.fromisoformat(turbo_utc.replace("Z", "+00:00"))
            if datetime.now(timezone.utc) >= dt_t and turbo_w > cpu_w:
                cpu_w = turbo_w
    except Exception:
        pass
    return dl_w, cpu_w


def _load_c89_ids() -> set[str]:
    """Load all Gaia source_ids from Colors #8 and #9 to enforce strict 200-400 pc disjointness."""
    ids: set[str] = set()
    for rel in (
        "c008_100pc_wd_eclipse_sweep/data/processed/color8_100pc_wd_master.csv",
        "c009_100_200pc_wd_eclipse_sweep/data/processed/color9_100_200pc_wd_master.csv",
    ):
        p = REPO_ROOT / rel
        if p.exists():
            s = pd.read_csv(p, usecols=["source_id"], dtype={"source_id": str})["source_id"]
            ids.update(s.dropna().astype(str).str.strip().tolist())
    return ids


def _fetch_sdssspec_map() -> dict[str, str]:
    """Fetch SDSS spectral classifications (specClass) from J/MNRAS/508/3877/sdssspec."""
    sp_map: dict[str, str] = {}
    wd_prefixes = ("DA", "DB", "DC", "DQ", "DZ", "DO")
    vs = Vizier(columns=["GaiaEDR3", "specClass"], row_limit=-1, vizier_server="vizier.cfa.harvard.edu", timeout=90)
    ts = vs.query_constraints(catalog="J/MNRAS/508/3877/sdssspec", DE_ICRS=">-28.0", Plx=">=2.50 & <5.00")
    if ts and len(ts) > 0:
        stbl = ts[0]
        scol = "specClass" if "specClass" in stbl.colnames else ("SpClass" if "SpClass" in stbl.colnames else "")
        if scol and "GaiaEDR3" in stbl.colnames:
            for ri in range(len(stbl)):
                sid = _int_id_str(stbl["GaiaEDR3"][ri])
                cls_v = _cell_str(stbl[scol][ri])
                if not (sid and cls_v):
                    continue
                prev = sp_map.get(sid, "")
                if not prev:
                    sp_map[sid] = cls_v
                else:
                    prev_wd = prev.upper().startswith(wd_prefixes)
                    cur_wd = cls_v.upper().startswith(wd_prefixes)
                    if cur_wd and not prev_wd:
                        sp_map[sid] = cls_v
    return sp_map


def fetch_gf21_sample() -> tuple[pd.DataFrame, int]:
    """Fetch Gentile Fusillo+21 200-400 pc WDs (P_WD>=0.75, Plx/e>=5, G=13..20, dec>-28)."""
    if SAMPLE_CSV.exists() and SAMPLE_CSV.stat().st_size > 100_000:
        df = pd.read_csv(SAMPLE_CSV, dtype={"source_id": str, "wdj_name": str, "sdss_spclass": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
        need_sp = "sdss_spclass" not in df.columns or (df["sdss_spclass"].fillna("").astype(str).str.strip() == "").all()
        if need_sp:
            try:
                sp_map = _fetch_sdssspec_map()
                if sp_map:
                    df["sdss_spclass"] = df["source_id"].astype(str).map(sp_map).fillna("")
                    df.to_csv(SAMPLE_CSV, index=False)
                    n_hit = int((df["sdss_spclass"].fillna("").astype(str).str.strip() != "").sum())
                    print(f"  [GF21 sdssspec] enriched cached sample with {n_hit} spectroscopic classifications (map={len(sp_map)}).", flush=True)
                else:
                    print("  [GF21 sdssspec] returned 0 rows; keeping existing sample.", flush=True)
            except Exception as exc:
                print(f"  [GF21 sdssspec] enrichment skipped ({exc}); keeping existing sample.", flush=True)
        print(f"[1/5] GF21 200-400 pc sample loaded from cache: {len(df)} unique WDs.", flush=True)
        return df, 0

    print("[1/5] Fetching Gentile Fusillo+21 (J/MNRAS/508/3877) 200-400 pc WDs from Harvard VizieR...", flush=True)
    viz = Vizier(
        columns=[
            "WDJname", "GaiaEDR3", "RA_ICRS", "DE_ICRS", "Plx", "e_Plx",
            "pmRA", "pmDE", "Gmag", "BPmag", "RPmag", "Pwd",
            "TeffH", "loggH", "MassH", "TeffHe", "loggHe", "MassHe", "SDSS12",
        ],
        row_limit=-1, vizier_server="vizier.cfa.harvard.edu", timeout=120,
    )
    # Slice by Plx sub-ranges so each VizieR call stays fast and complete.
    slices = [(2.50, 2.90), (2.90, 3.30), (3.30, 3.70), (3.70, 4.15), (4.15, 4.60), (4.60, 5.00)]
    parts: list[pd.DataFrame] = []
    for lo, hi in slices:
        cond = f">={lo:.2f} & <{hi:.2f}"
        tbls = None
        last_exc: Exception | None = None
        for attempt in range(1, 5):
            try:
                tbls = viz.query_constraints(
                    catalog="J/MNRAS/508/3877/maincat",
                    DE_ICRS=">-28.0", Pwd=">=0.75", Plx=cond, Gmag="13.0..20.0",
                )
                break
            except Exception as exc:
                last_exc = exc
                time.sleep(3.0 * attempt)
        if tbls is None or len(tbls) == 0:
            raise RuntimeError(f"GF21 slice Plx {cond} failed: {last_exc}")
        tbl = tbls[0]
        rows = []
        for ri in range(len(tbl)):
            sid = _int_id_str(tbl["GaiaEDR3"][ri])
            if not sid:
                continue
            plx = float(tbl["Plx"][ri]) if not np.ma.is_masked(tbl["Plx"][ri]) else float("nan")
            eplx = float(tbl["e_Plx"][ri]) if ("e_Plx" in tbl.colnames and not np.ma.is_masked(tbl["e_Plx"][ri])) else float("nan")
            if math.isfinite(eplx) and eplx > 0.0 and (plx / eplx) < 5.0:
                continue
            rows.append({
                "source_id": sid,
                "wdj_name": _cell_str(tbl["WDJname"][ri]),
                "ra_gf21": _cell_str(tbl["RA_ICRS"][ri]),
                "dec_gf21": _cell_str(tbl["DE_ICRS"][ri]),
                "plx_gf21": plx,
                "e_plx_gf21": eplx,
                "pmra_gf21": _cell_str(tbl["pmRA"][ri]),
                "pmdec_gf21": _cell_str(tbl["pmDE"][ri]),
                "gmag_gf21": _cell_str(tbl["Gmag"][ri]),
                "bpmag_gf21": _cell_str(tbl["BPmag"][ri]),
                "rpmag_gf21": _cell_str(tbl["RPmag"][ri]),
                "pwd_gf21": _cell_str(tbl["Pwd"][ri]),
                "teff_h": _cell_str(tbl["TeffH"][ri]),
                "logg_h": _cell_str(tbl["loggH"][ri]),
                "mass_h": _cell_str(tbl["MassH"][ri]),
                "teff_he": _cell_str(tbl["TeffHe"][ri]),
                "logg_he": _cell_str(tbl["loggHe"][ri]),
                "mass_he": _cell_str(tbl["MassHe"][ri]),
                "sdss12": _cell_str(tbl["SDSS12"][ri]),
            })
        print(f"  [GF21] Plx [{lo:.2f}, {hi:.2f}): {len(rows)} rows", flush=True)
        parts.append(pd.DataFrame(rows))

    df = pd.concat(parts, ignore_index=True).drop_duplicates("source_id", keep="first").reset_index(drop=True)

    # Crossmatch SDSS spectral classifications (specClass) from J/MNRAS/508/3877/sdssspec (strict DA/DB rule).
    sp_map: dict[str, str] = {}
    try:
        sp_map = _fetch_sdssspec_map()
        print(f"  [GF21 sdssspec] loaded {len(sp_map)} spectroscopic classifications.", flush=True)
    except Exception as exc:
        print(f"  [GF21 sdssspec] optional table skipped ({exc}); continuing without SDSS specClass.", flush=True)
    df["sdss_spclass"] = df["source_id"].map(sp_map).fillna("")

    c89_ids = _load_c89_ids()
    n_before = len(df)
    df = df[~df["source_id"].isin(c89_ids)].reset_index(drop=True)
    n_excl = n_before - len(df)
    SAMPLE_CSV.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(SAMPLE_CSV, index=False)
    print(f"  GF21 complete: {len(df)} unique 200-400 pc WDs (excluded {n_excl} overlapping c008/c009 IDs).", flush=True)
    return df, n_excl


def fetch_gavo_gaia_and_halos(df_s: pd.DataFrame) -> pd.DataFrame:
    """Query GAVO ``gaia.dr3lite`` for exact DR3 astrometry + <=30\" blend/halo cones."""
    cached = pd.DataFrame()
    done_ids: set[str] = set()
    if GAVO_CSV.exists() and GAVO_CSV.stat().st_size > 100:
        cached = pd.read_csv(GAVO_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
        done_ids = set(cached["source_id"].astype(str).tolist())

    missing = df_s[~df_s["source_id"].astype(str).isin(done_ids)].copy()
    if missing.empty:
        print(f"[2/5] GAVO Gaia+halos all {len(df_s)} cached (0 queries).", flush=True)
        return cached

    print(f"[2/5] Querying GAVO gaia.dr3lite (<=30\" CONTAINS cones, 6 threads) for {len(missing)} WDs...", flush=True)
    records = [
        (str(r["source_id"]), int(str(r["source_id"])), float(r["ra_gf21"]), float(r["dec_gf21"]), str(r["gmag_gf21"]))
        for r in missing[["source_id", "ra_gf21", "dec_gf21", "gmag_gf21"]].to_dict(orient="records")
    ]
    rad_deg = 30.0 / 3600.0
    rank = {"CLEAN": 0, "BRIGHT_STAR_HALO_GLARE_30ARC": 1, "GAIA_WING_BLEND_6ARC": 2, "GAIA_NEIGHBOR_BLEND_2P5ARC": 3}
    batch_size = 25
    batches = [records[i : i + batch_size] for i in range(0, len(records), batch_size)]

    def _fetch_gavo_batch(batch: list[tuple[str, int, float, float, str]]) -> list[dict[str, Any]]:
        clauses = [
            f"1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {rad_deg:.6f}))"
            for _, _, ra, dec, _ in batch if math.isfinite(ra) and math.isfinite(dec)
        ]
        q = (
            "SELECT source_id, ra, dec, pmra, pmdec, parallax, parallax_error, "
            "phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, ruwe "
            f"FROM gaia.dr3lite WHERE {' OR '.join(clauses)}"
        )
        last_e: Exception | None = None
        cat: pd.DataFrame | None = None
        for att in range(1, 7):
            try:
                rr = requests.post(
                    GAVO_TAP_URL,
                    data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q},
                    timeout=90,
                )
                if rr.status_code == 200 and rr.text.lstrip().startswith("source_id"):
                    cat = pd.read_csv(io.StringIO(rr.text), dtype={"source_id": str})
                    break
                last_e = RuntimeError(f"HTTP {rr.status_code}: {rr.text[:160]}")
            except Exception as exc:
                last_e = exc
            time.sleep(min(60.0, 2.5 * (2 ** (att - 1))))
        if cat is None:
            raise RuntimeError(f"GAVO batch failed: {last_e}")

        if cat.empty:
            cat_ints = np.array([], dtype=np.int64)
            cat_ra = cat_dec = cat_pmra = cat_pmdec = cat_plx = cat_plxe = np.array([], dtype=float)
            cat_g = cat_bp = cat_rp = cat_ruwe = np.array([], dtype=float)
        else:
            cat_ints = np.array([int(s) if str(s).strip().isdigit() else -1 for s in cat["source_id"].tolist()], dtype=np.int64)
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

        b_out: list[dict[str, Any]] = []
        for sid, sid_i, ra_gf, dec_gf, gm_gf in batch:
            self_m = cat_ints == sid_i
            if np.any(self_m):
                j0 = int(np.flatnonzero(self_m)[0])
                gaia_ok = True
                ra0, dec0 = float(cat_ra[j0]), float(cat_dec[j0])
                pmra0, pmdec0 = float(cat_pmra[j0]), float(cat_pmdec[j0])
                plx0, plxe0 = float(cat_plx[j0]), float(cat_plxe[j0])
                g0 = float(cat_g[j0])
                bprp0 = float(cat_bp[j0] - cat_rp[j0]) if (math.isfinite(cat_bp[j0]) and math.isfinite(cat_rp[j0])) else float("nan")
                ruwe0 = float(cat_ruwe[j0])
            else:
                gaia_ok = False
                ra0, dec0 = ra_gf, dec_gf
                pmra0 = pmdec0 = plx0 = plxe0 = g0 = bprp0 = ruwe0 = float("nan")

            not_self = ~self_m
            n30 = 0
            nearest_sep = worst_sep = worst_g = float("nan")
            worst_cls, phys_wide = "CLEAN", False
            if np.any(not_self) and math.isfinite(ra0) and math.isfinite(dec0):
                seps_all = angular_sep_arcsec(cat_ra[not_self], cat_dec[not_self], ra0, dec0)
                idx_ns = np.flatnonzero(not_self)
                m30 = np.isfinite(seps_all) & (seps_all <= 30.0)
                n30 = int(np.sum(m30))
                if n30 > 0:
                    nearest_sep = float(np.min(seps_all[m30]))
                    for li in np.flatnonzero(m30):
                        ai = int(idx_ns[li])
                        sp_i, gm_i, px_i = float(seps_all[li]), float(cat_g[ai]), float(cat_plx[ai])
                        c_i = classify_bright_halo_contamination(g0, sp_i, gm_i)
                        if rank[c_i] > rank[worst_cls] or (c_i == worst_cls and c_i != "CLEAN" and (not math.isfinite(worst_sep) or sp_i < worst_sep)):
                            worst_cls, worst_sep, worst_g = c_i, sp_i, gm_i
                        if math.isfinite(plx0) and math.isfinite(px_i) and plx0 > 0.5 and abs(px_i - plx0) / max(plx0, 0.5) <= 0.15:
                            phys_wide = True
            b_out.append({
                "source_id": sid, "gaia_dr3_match": gaia_ok,
                "ra": ra0, "dec": dec0, "pmra": pmra0, "pmdec": pmdec0,
                "parallax": plx0, "parallax_error": plxe0,
                "phot_g_mean_mag": g0 if math.isfinite(g0) else gm_gf,
                "bp_rp": bprp0, "ruwe": ruwe0,
                "n_gaia_nbr_30": n30, "nearest_nbr_arcsec": nearest_sep,
                "halo_class": worst_cls, "halo_worst_sep_arcsec": worst_sep, "halo_worst_gmag": worst_g,
                "has_physical_wide_companion": phys_wide,
            })
        return b_out

    out_rows: list[dict[str, Any]] = []
    done_cnt = 0
    t0_g = time.time()
    with ThreadPoolExecutor(max_workers=6) as pool:
        for bi_s in range(0, len(batches), 20):
            sub_b = batches[bi_s : bi_s + 20]
            futs = [pool.submit(_fetch_gavo_batch, b) for b in sub_b]
            for fut in as_completed(futs):
                out_rows.extend(fut.result())
            done_cnt += sum(len(b) for b in sub_b)
            el_m = (time.time() - t0_g) / 60.0
            eta_m = (len(records) - done_cnt) * (el_m / max(done_cnt, 1))
            print(f"  [GAVO 30\"] {done_cnt}/{len(records)} fetched ({el_m:.1f}m, ETA {eta_m:.1f}m)", flush=True)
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
    cached = pd.DataFrame()
    done_ids: set[str] = set()
    if VSX_CSV.exists() and VSX_CSV.stat().st_size > 100:
        cached = pd.read_csv(VSX_CSV, dtype=str, keep_default_na=False, na_values=SAFE_NA_VALUES)
        done_ids = set(cached["source_id"].astype(str).tolist())

    missing = df_g[~df_g["source_id"].astype(str).isin(done_ids)].copy()
    if missing.empty:
        print(f"[3/5] VSX all {len(df_g)} cached (0 queries).", flush=True)
        return cached

    print(f"[3/5] Querying Harvard VizieR B/vsx/vsx (J2000) for {len(missing)} WDs...", flush=True)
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
        for attempt in range(1, 6):
            try:
                tables = viz.query_region(sc, radius=5.0 * u.arcsec, catalog="B/vsx/vsx")
                break
            except Exception as exc:
                last_exc = exc
                time.sleep(min(60.0, 2.5 * (2 ** (attempt - 1))))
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

        if (start // chunk_size + 1) % 20 == 0 or end == len(sids):
            print(f"  [VSX] {end}/{len(sids)} processed", flush=True)
            cur = pd.concat([cached, pd.DataFrame(out_rows)], ignore_index=True) if not cached.empty else pd.DataFrame(out_rows)
            cur = cur.drop_duplicates("source_id", keep="last").reset_index(drop=True)
            cur.to_csv(VSX_CSV, index=False)

    merged = pd.read_csv(VSX_CSV, dtype=str, keep_default_na=False, na_values=SAFE_NA_VALUES)
    print(f"  VSX complete: {len(merged)} rows cached.", flush=True)
    return merged


def _build_local_ztf_index() -> dict[str, Path]:
    """Index existing cached ZTF DR CSVs across the repository to avoid re-downloading."""
    idx: dict[str, Path] = {}
    for p in REPO_ROOT.glob("c0*/data/raw/ztf*/*.csv"):
        if p.parent.parent.parent.name == C18_ROOT.name:
            continue
        if p.stem.isdigit() and p.stat().st_size > 20:
            idx[p.stem] = p
    return idx


def _download_one_snad(sid: str, ra: float, dec: float) -> tuple[str, str]:
    """Download one SNAD ZTF DR light curve (2.5\" cone around Gaia J2016.0)."""
    dst = ZTF_DIR / f"{sid}.csv"
    last_exc: Exception | None = None
    for attempt in range(1, 7):
        try:
            rr = requests.get(
                SNAD_ZTF_URL,
                params={"ra": f"{ra:.6f}", "dec": f"{dec:.6f}", "radius_arcsec": "2.5"},
                timeout=40,
            )
            if rr.status_code in (429, 500, 502, 503, 504):
                raise RuntimeError(f"HTTP {rr.status_code}")
            if rr.status_code == 404:
                dst.write_text("oid,mjd,mag,magerr,catflags,filtercode,ra,dec\n", encoding="utf-8")
                return sid, "empty"
            rr.raise_for_status()
            payload = rr.json()
            rows: list[dict[str, Any]] = []
            if isinstance(payload, dict):
                for oid, obj in payload.items():
                    if not isinstance(obj, dict):
                        continue
                    meta = obj.get("meta", {}) if isinstance(obj.get("meta"), dict) else {}
                    fc = str(meta.get("filter", "")).strip()
                    coord = meta.get("coord", {}) if isinstance(meta.get("coord"), dict) else {}
                    r_o = coord.get("ra", ra)
                    d_o = coord.get("dec", dec)
                    for pt in obj.get("lc", []) or []:
                        if isinstance(pt, dict):
                            rows.append({
                                "oid": str(oid),
                                "mjd": pt.get("mjd"),
                                "mag": pt.get("mag"),
                                "magerr": pt.get("magerr"),
                                "catflags": pt.get("catflags", 0),
                                "filtercode": fc,
                                "ra": r_o,
                                "dec": d_o,
                            })
            if not rows:
                dst.write_text("oid,mjd,mag,magerr,catflags,filtercode,ra,dec\n", encoding="utf-8")
                return sid, "empty"
            pd.DataFrame(rows).to_csv(dst, index=False)
            return sid, "ok"
        except Exception as exc:
            last_exc = exc
            if attempt < 6:
                time.sleep(min(45.0, 1.5 * (2 ** (attempt - 1))))
    return sid, f"err:{last_exc}"


def download_all_ztf(df_g: pd.DataFrame, dl_workers: int) -> tuple[int, int, int]:
    """Reuse local ZTF caches and politely fetch missing curves from SNAD with 2nd retry pass."""
    ZTF_DIR.mkdir(parents=True, exist_ok=True)
    local_idx = _build_local_ztf_index()
    reused = 0
    todo: list[tuple[str, float, float]] = []

    for r in df_g[["source_id", "ra", "dec"]].to_dict(orient="records"):
        sid = str(r["source_id"])
        dst = ZTF_DIR / f"{sid}.csv"
        if dst.exists() and dst.stat().st_size > 20:
            continue
        if sid in local_idx:
            shutil.copy2(local_idx[sid], dst)
            reused += 1
            continue
        ra_v = float(r["ra"]) if str(r["ra"]).strip() else float("nan")
        dec_v = float(r["dec"]) if str(r["dec"]).strip() else float("nan")
        if math.isfinite(ra_v) and math.isfinite(dec_v):
            todo.append((sid, ra_v, dec_v))

    print(f"[4/5] ZTF DR cache: reused {reused} local files, downloading {len(todo)} from SNAD ({dl_workers} threads)...", flush=True)
    n_ok = n_empty = 0
    errs: list[tuple[str, float, float]] = []
    t0 = time.time()
    if todo:
        with ThreadPoolExecutor(max_workers=dl_workers) as pool:
            futs = {pool.submit(_download_one_snad, sid, ra, dec): (sid, ra, dec) for sid, ra, dec in todo}
            for i, fut in enumerate(as_completed(futs), 1):
                sid, st = fut.result()
                if st == "ok":
                    n_ok += 1
                elif st == "empty":
                    n_empty += 1
                else:
                    errs.append(futs[fut])
                if i % 1000 == 0 or i == len(todo):
                    el = time.time() - t0
                    rate = i / max(el, 1e-3)
                    eta_m = (len(todo) - i) / max(rate, 1e-3) / 60.0
                    print(f"  [SNAD ZTF] {i}/{len(todo)} ({n_ok} ok, {n_empty} empty, {len(errs)} err, {el/60.0:.1f}m, ETA {eta_m:.1f}m)", flush=True)

        if errs:
            print(f"  [SNAD ZTF] Retry pass on {len(errs)} transient errors (4 threads)...", flush=True)
            time.sleep(15.0)
            still_err = 0
            with ThreadPoolExecutor(max_workers=6) as pool:
                futs2 = [pool.submit(_download_one_snad, sid, ra, dec) for sid, ra, dec in errs]
                for fut in as_completed(futs2):
                    _, st = fut.result()
                    if st == "ok":
                        n_ok += 1
                    elif st == "empty":
                        n_empty += 1
                    else:
                        still_err += 1
            n_err = still_err
        else:
            n_err = 0
    else:
        n_err = 0

    return reused, n_ok, n_err


def _init_worker() -> None:
    """Prevent BLAS oversubscription and set BELOW_NORMAL priority on Windows."""
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["NUMEXPR_NUM_THREADS"] = "1"
    if os.name == "nt":
        try:
            import ctypes
            ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x00004000)
        except Exception:
            pass


def _analyze_worker(args: tuple[str, float, float, float, float, int, int, int, int]) -> dict[str, Any]:
    """Worker running unified 4-engine sweep on one 200-400 pc WD light curve."""
    sid, ra, dec, pmra, pmdec, n2a, n2b, n2c, nlong = args
    p = ZTF_DIR / f"{sid}.csv"
    df_z = None
    if p.exists() and p.stat().st_size > 60:
        try:
            df_z = pd.read_csv(p, dtype={"oid": str})
        except Exception:
            df_z = None
    res = analyze_wd400_curve(
        df_z, ra, dec, pmra, pmdec,
        max_sep_arcsec=2.0,
        n_sub_2a=n2a, n_sub_2b=n2b, n_sub_2c=n2c, n_long_bls=nlong,
    )
    res["source_id"] = sid
    return res


def main() -> None:
    """Run complete Color #18 Phase 1 fetch, GAVO/VSX crossmatch, ZTF download & 4-engine sweep."""
    parser = argparse.ArgumentParser(description="Color #18 Phase 1: 200-400 pc WD 4-engine mega-sweep.")
    parser.add_argument("--chunk-size", type=int, default=250)
    parser.add_argument("--n-sub-2a", type=int, default=45_000)
    parser.add_argument("--n-sub-2b", type=int, default=60_000)
    parser.add_argument("--n-sub-2c", type=int, default=40_000)
    parser.add_argument("--n-long-bls", type=int, default=90_000)
    args = parser.parse_args()

    PROC_DIR.mkdir(parents=True, exist_ok=True)
    CHUNK_DIR.mkdir(parents=True, exist_ok=True)
    t_start = time.time()

    dl_w, _ = _read_workers_cfg()
    df_s, n_excl_c89 = fetch_gf21_sample()
    df_g = fetch_gavo_gaia_and_halos(df_s)
    df_v = fetch_vsx_matches(df_g)
    n_reused, n_dl_ok, n_dl_err = download_all_ztf(df_g, dl_workers=dl_w)

    base = df_s.merge(df_g, on="source_id", how="left").merge(df_v, on="source_id", how="left")
    assert len(base) == len(df_s), f"Base merge mismatch: {len(base)} != {len(df_s)}"

    n_tot = len(base)
    n_chunks = (n_tot + args.chunk_size - 1) // args.chunk_size
    chunk_paths = [CHUNK_DIR / f"chunk_{ci:04d}.csv" for ci in range(n_chunks)]
    _, cur_workers = _read_workers_cfg()
    print(f"[5/5] Running unified 4-engine sweep across {n_tot} WDs ({n_chunks} chunks, live workers={cur_workers})...", flush=True)

    pool: ProcessPoolExecutor | None = None
    pool_workers = 0
    chunks_since_recycle = 0
    done_times: list[float] = []

    try:
        for ci in range(n_chunks):
            s = ci * args.chunk_size
            e = min(s + args.chunk_size, n_tot)
            expected = e - s
            cp = chunk_paths[ci]
            if cp.exists() and cp.stat().st_size > 100:
                try:
                    dc_chk = pd.read_csv(cp, usecols=["source_id"], dtype={"source_id": str})
                    if len(dc_chk) == expected:
                        continue
                except Exception:
                    pass

            _, want_workers = _read_workers_cfg()
            if pool is None or want_workers != pool_workers or chunks_since_recycle >= 15:
                if pool is not None:
                    pool.shutdown(wait=True)
                pool = ProcessPoolExecutor(max_workers=want_workers, initializer=_init_worker)
                if want_workers != pool_workers and pool_workers > 0:
                    print(f"  [Pool] Scaled CPU workers: {pool_workers} -> {want_workers}", flush=True)
                pool_workers = want_workers
                chunks_since_recycle = 0

            sub = base.iloc[s:e]
            jobs = [
                (
                    str(sid),
                    float(ra) if math.isfinite(ra) else float("nan"),
                    float(dec) if math.isfinite(dec) else float("nan"),
                    float(pmra) if math.isfinite(pmra) else 0.0,
                    float(pmdec) if math.isfinite(pmdec) else 0.0,
                    int(args.n_sub_2a), int(args.n_sub_2b), int(args.n_sub_2c), int(args.n_long_bls),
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
            dt_c = time.time() - tc
            tmp = cp.with_suffix(".tmp")
            pd.DataFrame(rows).to_csv(tmp, index=False)
            tmp.replace(cp)
            chunks_since_recycle += 1
            done_times.append(dt_c)
            avg_c = float(np.mean(done_times[-10:]))
            rem_c = n_chunks - (ci + 1)
            eta_h = (rem_c * avg_c) / 3600.0
            msg = f"  [Sweep] Chunk {ci + 1:03d}/{n_chunks:03d} [{s}:{e}] ({pool_workers}w) done in {dt_c:.1f}s | ETA {eta_h:.2f}h"
            print(msg, flush=True)
            with PROGRESS_LOG.open("a", encoding="utf-8") as fh:
                fh.write(f"{datetime.now(timezone.utc).isoformat()} {msg}\n")
    finally:
        if pool is not None:
            pool.shutdown(wait=True)

    df_m = pd.concat([pd.read_csv(cp, dtype={"source_id": str}) for cp in chunk_paths], ignore_index=True)
    assert len(df_m) == n_tot and df_m["source_id"].nunique() == n_tot, "Chunk merge mismatch!"
    merged = base.merge(df_m, on="source_id", how="inner")
    assert len(merged) == n_tot
    merged.to_csv(METRICS_CSV, index=False)

    n_ztf_pos = int((pd.to_numeric(merged["n_ztf_tot"], errors="coerce").fillna(0) > 0).sum())
    n_ztf_ge40 = int((pd.to_numeric(merged["n_ztf_tot"], errors="coerce").fillna(0) >= 40).sum())
    if n_reused == 0 and n_dl_ok == 0 and SUMMARY_JSON.exists():
        try:
            prev_s = json.loads(SUMMARY_JSON.read_text(encoding="utf-8"))
            n_reused = int(prev_s.get("n_ztf_reused_local", 0) or 0)
            n_dl_ok = int(prev_s.get("n_ztf_downloaded", 0) or 0)
        except Exception:
            pass
    summary = {
        "n_total": int(n_tot),
        "n_excluded_c89_overlap": int(n_excl_c89),
        "n_gaia_dr3_matched": int(merged["gaia_dr3_match"].astype(str).str.lower().isin(["true", "1", "1.0"]).sum()),
        "n_halo_contaminated": int((merged["halo_class"].astype(str) != "CLEAN").sum()),
        "n_physical_wide_companions": int(merged["has_physical_wide_companion"].astype(str).str.lower().isin(["true", "1", "1.0"]).sum()),
        "n_ztf_reused_local": int(n_reused),
        "n_ztf_downloaded": int(n_dl_ok),
        "n_ztf_cached_files": int(len(list(ZTF_DIR.glob("*.csv")))),
        "n_ztf_download_errors": int(n_dl_err),
        "n_ztf_with_points": n_ztf_pos,
        "n_ztf_ge40_epochs": n_ztf_ge40,
        "elapsed_hours": round((time.time() - t_start) / 3600.0, 2),
    }
    SUMMARY_JSON.write_text(json.dumps(sanitize_json(summary), indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"\nColor #18 Phase 1 COMPLETE: {summary}", flush=True)


if __name__ == "__main__":
    main()
