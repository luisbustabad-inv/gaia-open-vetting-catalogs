"""Phase 1 (Color #19): Fetch Culpan+22 hotsd candidates, IRSA Gaia DR3 <=30" halos, VSX, ZTF & 4-engine mega-sweep.

Strictly disjoint from Color #16's 5,226 confirmed hot subdwarfs (``knownhsd``).
Uses Harvard VizieR (``vizier.cfa.harvard.edu``) for ``J/A+A/662/A40/hotsd`` and ``B/vsx/vsx``,
IRSA ``gaia_dr3_source`` VOTable ``TAP_UPLOAD`` for exact DR3 astrometry + ``ebpminrp_gspphot`` +
``<= 30"`` neighbor cones (with automatic ``Box-OR`` fallback and per-ID retry), and SNAD ZTF DR
(reusing any existing local caches across ``c001``-``c018`` first).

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
from astropy.table import Table
from astroquery.vizier import Vizier

SRC_DIR = Path(__file__).resolve().parent
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from hotsd_cand_math import (
    GAIA_DR3_EPOCH_MJD,
    J2000_EPOCH_MJD,
    SAFE_NA_VALUES,
    analyze_hotsd_cand_curve,
    angular_sep_arcsec,
    classify_bright_halo_contamination,
    classify_vsx_provenance,
    compute_bprp0,
    propagate_ra_dec,
    sanitize_json,
)

C19_ROOT = Path(__file__).resolve().parents[1]
REPO_ROOT = C19_ROOT.parent
RAW_DIR = C19_ROOT / "data" / "raw"
ZTF_DIR = RAW_DIR / "ztf"
CHUNK_DIR = RAW_DIR / "chunks"
PROC_DIR = C19_ROOT / "data" / "processed"
CFG_PATH = C19_ROOT / "workers_config.json"

SAMPLE_CSV = RAW_DIR / "culpan22_hotsd_c019_sample.csv"
FUNNEL_JSON = RAW_DIR / "culpan22_hotsd_funnel.json"
GAIA_CSV = RAW_DIR / "gaia_halos_c019.csv"
VSX_CSV = RAW_DIR / "vsx_matches_c019.csv"
METRICS_CSV = PROC_DIR / "c019_phase1_full_metrics.csv"
SUMMARY_JSON = PROC_DIR / "phase1_summary.json"
PROGRESS_LOG = PROC_DIR / "sweep_progress.log"

HARVARD_ASU_URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
IRSA_TAP_URL = "https://irsa.ipac.caltech.edu/TAP/sync"
SNAD_ZTF_URL = "https://db.ztf.snad.space/api/v3/data/latest/circle/full/json"

C016_MASTER_CSV = REPO_ROOT / "c016_hotsd_compact_binaries" / "data" / "processed" / "color16_hotsd_master.csv"


def _cell_str(val: Any) -> str:
    """Safely format VizieR/masked cells as stripped strings without 'nan'/'None'."""
    if val is None or np.ma.is_masked(val):
        return ""
    if isinstance(val, (bytes, np.bytes_)):
        return val.decode("utf-8", errors="replace").strip()
    if isinstance(val, (float, np.floating)) and not math.isfinite(float(val)):
        return ""
    s = str(val).strip()
    return "" if s.lower() in ("nan", "none", "--", "") else s


def _parse_int_id(val: Any) -> int:
    """Parse exact 64-bit Gaia source_id via Python int (never float64)."""
    if isinstance(val, (int, np.integer)):
        return int(val)
    if val is None:
        return -1
    s = str(val).strip()
    return int(s) if s.isdigit() else -1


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


def _load_c016_ids() -> set[str]:
    """Load all confirmed hot-subdwarf Gaia source_ids from Color #16 for strict disjointness."""
    if not C016_MASTER_CSV.exists():
        raise FileNotFoundError(f"Missing Color #16 master CSV: {C016_MASTER_CSV}")
    df = pd.read_csv(C016_MASTER_CSV, usecols=["source_id"], dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
    return {str(int(s.strip())) for s in df["source_id"].astype(str) if s.strip().isdigit()}


def fetch_hotsd_sample() -> tuple[pd.DataFrame, int, int, int]:
    """Fetch Culpan+22 ``hotsd`` from Harvard VizieR, filter ZTF footprint, exclude Color #16."""
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    c016_ids = _load_c016_ids()
    if SAMPLE_CSV.exists() and SAMPLE_CSV.stat().st_size > 10_000:
        df = pd.read_csv(SAMPLE_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
        overlap = len(set(df["source_id"].astype(str)) & c016_ids)
        assert overlap == 0, f"Cached sample overlaps Color #16 by {overlap} rows!"
        n_raw, n_ztf_all, n_excl = len(df), len(df), 0
        if FUNNEL_JSON.exists():
            try:
                fobj = json.loads(FUNNEL_JSON.read_text(encoding="utf-8"))
                n_raw = int(fobj.get("n_raw_hotsd_allsky", len(df)))
                n_ztf_all = int(fobj.get("n_ztf_visible_before_c016_excl", len(df)))
                n_excl = int(fobj.get("n_excluded_c016_overlap", 0))
            except Exception:
                pass
        print(
            f"[1/5] Culpan+22 hotsd loaded from cache: {len(df):,} unique ZTF-visible candidates "
            f"(funnel: {n_raw:,} -> {n_ztf_all:,} -> -{n_excl:,} c016 -> {len(df):,}, 0 overlap).",
            flush=True,
        )
        return df, n_raw, n_ztf_all, n_excl

    print("[1/5] Fetching Culpan+22 J/A+A/662/A40/hotsd from Harvard VizieR asu-tsv...", flush=True)
    cols = "GaiaEDR3,RA_ICRS,DE_ICRS,GLON,GLAT,Plx,GMAG,Gmag,BP-RP,pmRA,pmDE,RUWE,Rpm,f_Plx"
    last_exc: Exception | None = None
    tsv_text = ""
    for attempt in range(1, 5):
        try:
            r = requests.get(
                HARVARD_ASU_URL,
                params={"-source": "J/A+A/662/A40/hotsd", "-out": cols, "-out.max": "unlimited"},
                timeout=120,
            )
            r.raise_for_status()
            tsv_text = r.text
            break
        except Exception as exc:
            last_exc = exc
            time.sleep(min(45.0, 2.5 * (2 ** (attempt - 1))))
    if not tsv_text:
        raise RuntimeError(f"Harvard VizieR hotsd download failed: {last_exc}")

    lines = [ln for ln in tsv_text.splitlines() if ln and not ln.startswith("#") and not ln.startswith("-")]
    header = [c.strip() for c in lines[0].split("\t")]
    # Skip header + units row (2 lines).
    data_rows: list[dict[str, Any]] = []
    for ln in lines[2:]:
        parts = ln.split("\t")
        if len(parts) < len(header):
            parts.extend([""] * (len(header) - len(parts)))
        rec = dict(zip(header, parts))
        gid = rec.get("GaiaEDR3", "").strip()
        if not gid.isdigit():
            continue
        data_rows.append({
            "source_id": str(int(gid)),
            "ra_v": pd.to_numeric(rec.get("RA_ICRS", "").strip(), errors="coerce"),
            "dec_v": pd.to_numeric(rec.get("DE_ICRS", "").strip(), errors="coerce"),
            "glon_deg": pd.to_numeric(rec.get("GLON", "").strip(), errors="coerce"),
            "glat_deg": pd.to_numeric(rec.get("GLAT", "").strip(), errors="coerce"),
            "plx_v": pd.to_numeric(rec.get("Plx", "").strip(), errors="coerce"),
            "g_abs_v": pd.to_numeric(rec.get("GMAG", "").strip(), errors="coerce"),
            "gmag_v": pd.to_numeric(rec.get("Gmag", "").strip(), errors="coerce"),
            "bp_rp_v": pd.to_numeric(rec.get("BP-RP", "").strip(), errors="coerce"),
            "pmra_v": pd.to_numeric(rec.get("pmRA", "").strip(), errors="coerce"),
            "pmdec_v": pd.to_numeric(rec.get("pmDE", "").strip(), errors="coerce"),
            "ruwe_v": pd.to_numeric(rec.get("RUWE", "").strip(), errors="coerce"),
            "rpm_v": pd.to_numeric(rec.get("Rpm", "").strip(), errors="coerce"),
            "f_plx_v": rec.get("f_Plx", "").strip(),
        })

    df_all = pd.DataFrame(data_rows)
    n_raw = len(df_all)
    assert n_raw >= 60_000, f"Unexpectedly small hotsd download: {n_raw} rows (expected ~61,585)"
    df_all = df_all.drop_duplicates("source_id", keep="first")
    df_ztf = df_all[(df_all["dec_v"] > -28.0) & (df_all["gmag_v"].notna()) & (df_all["gmag_v"] <= 20.0)].copy()
    n_ztf_all = len(df_ztf)
    in_c016 = df_ztf["source_id"].astype(str).isin(c016_ids)
    n_excl_c016 = int(in_c016.sum())
    df_out = df_ztf[~in_c016].sort_values("source_id").reset_index(drop=True)
    assert len(set(df_out["source_id"].astype(str)) & c016_ids) == 0
    tmp = SAMPLE_CSV.with_suffix(".tmp")
    df_out.to_csv(tmp, index=False)
    tmp.replace(SAMPLE_CSV)
    FUNNEL_JSON.write_text(
        json.dumps(
            {
                "n_raw_hotsd_allsky": int(n_raw),
                "n_unique_hotsd_allsky": int(len(df_all)),
                "n_ztf_visible_before_c016_excl": int(n_ztf_all),
                "n_excluded_c016_overlap": int(n_excl_c016),
                "n_total": int(len(df_out)),
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    print(
        f"  Parsed {n_raw:,} total hotsd rows -> {n_ztf_all:,} ZTF-visible (dec>-28, G<=20) -> "
        f"excluded {n_excl_c016:,} in c016 -> {len(df_out):,} strictly disjoint candidates.",
        flush=True,
    )
    return df_out, n_raw, n_ztf_all, n_excl_c016


def _summarize_cone_batch(
    batch: list[tuple[str, int, float, float, float, float]],
    cat: pd.DataFrame,
) -> list[dict[str, Any]]:
    """Extract target Gaia DR3 astrometry, GSP-Phot extinction & ``<= 30"`` neighbor summary."""
    severity = {
        "CLEAN": 0,
        "BRIGHT_STAR_HALO_GLARE_30ARC": 1,
        "GAIA_WING_BLEND_6ARC": 2,
        "GAIA_NEIGHBOR_BLEND_2P5ARC": 3,
    }
    if cat.empty:
        cat_ints = np.array([], dtype=np.int64)
        cat_ra = cat_dec = cat_pmra = cat_pmdec = cat_plx = cat_plxe = np.array([], dtype=float)
        cat_g = cat_bp = cat_rp = cat_ruwe = cat_ebprp = cat_ag = cat_exc = np.array([], dtype=float)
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
        cat_ebprp = pd.to_numeric(cat["ebpminrp_gspphot"], errors="coerce").to_numpy(float)
        cat_ag = pd.to_numeric(cat["ag_gspphot"], errors="coerce").to_numpy(float)
        cat_exc = pd.to_numeric(cat["phot_bp_rp_excess_factor"], errors="coerce").to_numpy(float)

    # Index by exact sid column if present (from TAP_UPLOAD), else compute cones from whole table.
    has_sid = "sid" in cat.columns and not cat.empty
    sid_groups: dict[int, np.ndarray] = {}
    if has_sid:
        sid_vals = pd.to_numeric(cat["sid"], errors="coerce").fillna(-1).to_numpy(dtype=np.int64)
        order = np.argsort(sid_vals, kind="mergesort")
        sv_s = sid_vals[order]
        cuts = np.flatnonzero(np.diff(sv_s)) + 1
        starts = np.concatenate([[0], cuts])
        ends = np.concatenate([cuts, [len(sv_s)]])
        for st, en in zip(starts, ends):
            sid_groups[int(sv_s[st])] = order[st:en]

    out_rows: list[dict[str, Any]] = []
    for li, (sid_s, sid_i, ra_v, dec_v, g_v, glat_v) in enumerate(batch):
        sub_idx = sid_groups.get(li, np.empty(0, dtype=np.int64)) if has_sid else np.arange(len(cat_ints), dtype=np.int64)
        ints_sub = cat_ints[sub_idx]
        self_m = ints_sub == sid_i
        if np.any(self_m):
            j0 = int(sub_idx[int(np.flatnonzero(self_m)[0])])
            gaia_matched = True
            ra_t, dec_t = float(cat_ra[j0]), float(cat_dec[j0])
            pmra_t, pmdec_t = float(cat_pmra[j0]), float(cat_pmdec[j0])
            plx_t, plxe_t = float(cat_plx[j0]), float(cat_plxe[j0])
            g_t = float(cat_g[j0])
            bp_rp_t = float(cat_bp[j0] - cat_rp[j0]) if (math.isfinite(cat_bp[j0]) and math.isfinite(cat_rp[j0])) else float("nan")
            ruwe_t = float(cat_ruwe[j0])
            ebprp_t = float(cat_ebprp[j0])
            ag_t = float(cat_ag[j0])
            exc_t = float(cat_exc[j0])
        else:
            gaia_matched = False
            ra_t, dec_t, g_t = ra_v, dec_v, g_v
            pmra_t = pmdec_t = plx_t = plxe_t = bp_rp_t = ruwe_t = ebprp_t = ag_t = exc_t = float("nan")

        if math.isfinite(ra_t) and math.isfinite(dec_t) and len(sub_idx) > 0:
            seps = angular_sep_arcsec(cat_ra[sub_idx], cat_dec[sub_idx], ra_t, dec_t)
            nbr_m = (ints_sub != sid_i) & (seps <= 30.0) & (seps > 0.0)
        else:
            seps = np.array([], dtype=float)
            nbr_m = np.array([], dtype=bool)

        n_nbr = int(np.sum(nbr_m))
        nearest_sep = float("nan")
        nearest_g = float("nan")
        bright_sep = float("nan")
        bright_g = float("nan")
        worst_halo = "CLEAN"
        has_wide_comp = False
        if n_nbr > 0:
            ni_arr = sub_idx[nbr_m]
            ns_arr = seps[nbr_m]
            j_near = int(np.argmin(ns_arr))
            nearest_sep = float(ns_arr[j_near])
            nearest_g = float(cat_g[ni_arr[j_near]])
            valid_g = np.isfinite(cat_g[ni_arr])
            if np.any(valid_g):
                vg_idx = ni_arr[valid_g]
                vg_sep = ns_arr[valid_g]
                j_br = int(np.argmin(cat_g[vg_idx]))
                bright_g = float(cat_g[vg_idx[j_br]])
                bright_sep = float(vg_sep[j_br])
                for gi, sp in zip(vg_idx, vg_sep):
                    hc = classify_bright_halo_contamination(g_t, float(sp), float(cat_g[gi]))
                    if severity[hc] > severity[worst_halo]:
                        worst_halo = hc
                    if (
                        math.isfinite(plx_t) and math.isfinite(plxe_t) and plxe_t > 0.0 and plx_t / plxe_t >= 5.0
                        and math.isfinite(cat_plx[gi]) and math.isfinite(cat_plxe[gi]) and cat_plxe[gi] > 0.0
                        and abs(cat_plx[gi] - plx_t) <= 3.0 * math.hypot(plxe_t, cat_plxe[gi])
                    ):
                        has_wide_comp = True

        bprp0, bprp0_src = compute_bprp0(bp_rp_t, ebprp_t, glat_v)
        dist_pc = (1000.0 / plx_t) if (math.isfinite(plx_t) and plx_t > 0.0) else float("nan")
        mg_abs = (g_t + 5.0 * math.log10(plx_t / 100.0)) if (math.isfinite(g_t) and math.isfinite(plx_t) and plx_t > 0.0) else float("nan")

        out_rows.append({
            "source_id": sid_s,
            "gaia_dr3_match": gaia_matched,
            "ra": ra_t,
            "dec": dec_t,
            "pmra": pmra_t,
            "pmdec": pmdec_t,
            "parallax": plx_t,
            "parallax_error": plxe_t,
            "dist_pc": dist_pc,
            "phot_g_mean_mag": g_t,
            "mg_abs": mg_abs,
            "bp_rp": bp_rp_t,
            "ebpminrp_gspphot": ebprp_t,
            "ag_gspphot": ag_t,
            "bprp0": bprp0,
            "bprp0_source": bprp0_src,
            "phot_bp_rp_excess_factor": exc_t,
            "ruwe": ruwe_t,
            "n_nbr_30arc": n_nbr,
            "nearest_nbr_arcsec": nearest_sep,
            "nearest_nbr_gmag": nearest_g,
            "brightest_nbr_arcsec": bright_sep,
            "brightest_nbr_gmag": bright_g,
            "halo_class": worst_halo,
            "has_physical_wide_companion": has_wide_comp,
        })
    return out_rows


def _irsa_upload_cone_query(batch: list[tuple[str, int, float, float, float, float]]) -> pd.DataFrame:
    """Query IRSA ``gaia_dr3_source`` for a batch of ``<= 30"`` cones via VOTable ``TAP_UPLOAD``."""
    tbl = Table({
        "sid": list(range(len(batch))),
        "ra": [b[2] for b in batch],
        "dec": [b[3] for b in batch],
    })
    buf = io.BytesIO()
    tbl.write(buf, format="votable")
    vot = buf.getvalue()
    rad_deg = 30.0 / 3600.0
    q = (
        "SELECT u.sid, g.source_id, g.ra, g.dec, g.pmra, g.pmdec, g.parallax, g.parallax_error, "
        "g.phot_g_mean_mag, g.phot_bp_mean_mag, g.phot_rp_mean_mag, g.ruwe, "
        "g.ebpminrp_gspphot, g.ag_gspphot, g.phot_bp_rp_excess_factor "
        "FROM gaia_dr3_source g, TAP_UPLOAD.mytab u "
        f"WHERE 1=CONTAINS(POINT('ICRS', g.ra, g.dec), CIRCLE('ICRS', u.ra, u.dec, {rad_deg:.7f}))"
    )
    last_exc: Exception | None = None
    for attempt in range(1, 6):
        try:
            r = requests.post(
                IRSA_TAP_URL,
                data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "UPLOAD": "mytab,param:mytab", "QUERY": q},
                files={"mytab": ("mytab.xml", vot, "application/x-votable+xml")},
                timeout=120,
            )
            r.raise_for_status()
            if r.text.lstrip().startswith("<"):
                raise RuntimeError(f"IRSA VOTable error: {r.text[:300]}")
            return pd.read_csv(io.StringIO(r.text), dtype={"source_id": str})
        except Exception as exc:
            last_exc = exc
            time.sleep(min(45.0, 2.0 * (2 ** (attempt - 1))))
    raise RuntimeError(f"IRSA UPLOAD batch failed after 5 attempts: {last_exc}")


def _irsa_upload_recursive(batch: list[tuple[str, int, float, float, float, float]]) -> pd.DataFrame:
    """Split IRSA UPLOAD batch in half if row count nears TAP truncation cap (>= 45,000 rows)."""
    cat = _irsa_upload_cone_query(batch)
    if len(cat) >= 45_000 and len(batch) > 10:
        mid = len(batch) // 2
        c1 = _irsa_upload_recursive(batch[:mid])
        c2 = _irsa_upload_recursive(batch[mid:])
        if not c2.empty and "sid" in c2.columns:
            c2 = c2.copy()
            c2["sid"] = pd.to_numeric(c2["sid"], errors="coerce") + mid
        return pd.concat([c1, c2], ignore_index=True)
    return cat


def _irsa_fetch_missing_by_id(missing_ids: list[str]) -> dict[str, dict[str, Any]]:
    """Retry any target missing its own Gaia DR3 row via exact ``source_id IN (...)`` query."""
    found: dict[str, dict[str, Any]] = {}
    for start in range(0, len(missing_ids), 200):
        chunk = missing_ids[start : start + 200]
        q = (
            "SELECT source_id, ra, dec, pmra, pmdec, parallax, parallax_error, "
            "phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, ruwe, "
            "ebpminrp_gspphot, ag_gspphot, phot_bp_rp_excess_factor "
            f"FROM gaia_dr3_source WHERE source_id IN ({','.join(chunk)})"
        )
        r = requests.post(IRSA_TAP_URL, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=60)
        r.raise_for_status()
        if r.text.lstrip().startswith("<"):
            continue
        df = pd.read_csv(io.StringIO(r.text), dtype={"source_id": str})
        for rec in df.to_dict(orient="records"):
            sid = str(rec.get("source_id", "")).strip()
            if sid.isdigit():
                found[sid] = rec
    return found


def fetch_irsa_gaia_and_halos(df_s: pd.DataFrame, batch_size: int = 250) -> pd.DataFrame:
    """Fetch Gaia DR3 astrometry, GSP-Phot extinction & ``<= 30"`` halos via IRSA ``TAP_UPLOAD``."""
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    cached = pd.DataFrame()
    done_ids: set[str] = set()
    if GAIA_CSV.exists() and GAIA_CSV.stat().st_size > 100:
        cached = pd.read_csv(GAIA_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
        done_ids = set(cached["source_id"].astype(str).tolist())

    missing = df_s[~df_s["source_id"].astype(str).isin(done_ids)].copy()
    if missing.empty:
        print(f"[2/5] IRSA Gaia+halos all {len(df_s):,} cached (0 queries).", flush=True)
        return cached

    print(f"[2/5] Querying IRSA gaia_dr3_source TAP_UPLOAD (<=30\" cones) for {len(missing):,} stars (batch={batch_size})...", flush=True)
    records = [
        (
            str(sid), int(sid), float(ra), float(dec),
            float(gm) if math.isfinite(gm) else float("nan"),
            float(gl) if math.isfinite(gl) else float("nan"),
        )
        for sid, ra, dec, gm, gl in zip(
            missing["source_id"],
            pd.to_numeric(missing["ra_v"], errors="coerce"),
            pd.to_numeric(missing["dec_v"], errors="coerce"),
            pd.to_numeric(missing["gmag_v"], errors="coerce"),
            pd.to_numeric(missing["glat_deg"], errors="coerce"),
        )
    ]
    out_rows: list[dict[str, Any]] = []
    n_batches = (len(records) + batch_size - 1) // batch_size
    t0 = time.time()
    for bi, start in enumerate(range(0, len(records), batch_size), 1):
        batch = records[start : start + batch_size]
        cat = _irsa_upload_recursive(batch)
        out_rows.extend(_summarize_cone_batch(batch, cat))
        if bi % 5 == 0 or bi == n_batches:
            el = time.time() - t0
            eta = (n_batches - bi) * (el / bi)
            print(f"  [IRSA Gaia] batch {bi}/{n_batches} ({min(start + batch_size, len(records)):,}/{len(records):,}, {el:.1f}s, ETA {eta/60.0:.1f}m)", flush=True)
            cur = pd.concat([cached, pd.DataFrame(out_rows)], ignore_index=True) if not cached.empty else pd.DataFrame(out_rows)
            cur = cur.drop_duplicates("source_id", keep="last").reset_index(drop=True)
            tmp = GAIA_CSV.with_suffix(".tmp")
            cur.to_csv(tmp, index=False)
            tmp.replace(GAIA_CSV)

    merged = pd.read_csv(GAIA_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
    miss_m = ~merged["gaia_dr3_match"].astype(str).str.lower().isin(["true", "1", "1.0"])
    if int(miss_m.sum()) > 0:
        miss_ids = merged.loc[miss_m, "source_id"].astype(str).tolist()
        print(f"  [IRSA Gaia] Retrying {len(miss_ids)} unmatched targets by exact source_id...", flush=True)
        found = _irsa_fetch_missing_by_id(miss_ids)
        glat_map = dict(zip(df_s["source_id"].astype(str), pd.to_numeric(df_s["glat_deg"], errors="coerce")))
        for idx in merged.index[miss_m]:
            sid = str(merged.at[idx, "source_id"])
            if sid in found:
                rec = found[sid]
                ra_t = float(pd.to_numeric(rec.get("ra"), errors="coerce"))
                dec_t = float(pd.to_numeric(rec.get("dec"), errors="coerce"))
                plx_t = float(pd.to_numeric(rec.get("parallax"), errors="coerce"))
                g_t = float(pd.to_numeric(rec.get("phot_g_mean_mag"), errors="coerce"))
                bp_t = float(pd.to_numeric(rec.get("phot_bp_mean_mag"), errors="coerce"))
                rp_t = float(pd.to_numeric(rec.get("phot_rp_mean_mag"), errors="coerce"))
                bp_rp_t = (bp_t - rp_t) if (math.isfinite(bp_t) and math.isfinite(rp_t)) else float("nan")
                ebprp_t = float(pd.to_numeric(rec.get("ebpminrp_gspphot"), errors="coerce"))
                bprp0, bprp0_src = compute_bprp0(bp_rp_t, ebprp_t, glat_map.get(sid, float("nan")))
                merged.at[idx, "gaia_dr3_match"] = True
                merged.at[idx, "ra"] = ra_t
                merged.at[idx, "dec"] = dec_t
                merged.at[idx, "pmra"] = float(pd.to_numeric(rec.get("pmra"), errors="coerce"))
                merged.at[idx, "pmdec"] = float(pd.to_numeric(rec.get("pmdec"), errors="coerce"))
                merged.at[idx, "parallax"] = plx_t
                merged.at[idx, "parallax_error"] = float(pd.to_numeric(rec.get("parallax_error"), errors="coerce"))
                merged.at[idx, "dist_pc"] = (1000.0 / plx_t) if (math.isfinite(plx_t) and plx_t > 0.0) else float("nan")
                merged.at[idx, "phot_g_mean_mag"] = g_t
                merged.at[idx, "mg_abs"] = (g_t + 5.0 * math.log10(plx_t / 100.0)) if (math.isfinite(g_t) and math.isfinite(plx_t) and plx_t > 0.0) else float("nan")
                merged.at[idx, "bp_rp"] = bp_rp_t
                merged.at[idx, "ebpminrp_gspphot"] = ebprp_t
                merged.at[idx, "ag_gspphot"] = float(pd.to_numeric(rec.get("ag_gspphot"), errors="coerce"))
                merged.at[idx, "bprp0"] = bprp0
                merged.at[idx, "bprp0_source"] = bprp0_src
                merged.at[idx, "phot_bp_rp_excess_factor"] = float(pd.to_numeric(rec.get("phot_bp_rp_excess_factor"), errors="coerce"))
                merged.at[idx, "ruwe"] = float(pd.to_numeric(rec.get("ruwe"), errors="coerce"))
        tmp = GAIA_CSV.with_suffix(".tmp")
        merged.to_csv(tmp, index=False)
        tmp.replace(GAIA_CSV)

    n_match = int(merged["gaia_dr3_match"].astype(str).str.lower().isin(["true", "1", "1.0"]).sum())
    n_halo = int((merged["halo_class"].astype(str) != "CLEAN").sum())
    min_sep = float(pd.to_numeric(merged["nearest_nbr_arcsec"], errors="coerce").min())
    assert not math.isfinite(min_sep) or min_sep > 0.0, f"Self-match detected! min_sep={min_sep}"
    print(f"  IRSA Gaia complete: {n_match:,}/{len(merged):,} DR3 matched, {n_halo:,} blends/halos, min_sep={min_sep:.3f}\".", flush=True)
    return merged


def fetch_vsx_matches(df_g: pd.DataFrame) -> pd.DataFrame:
    """Query Harvard VizieR ``B/vsx/vsx`` using J2000-propagated coords (preserving 'NA')."""
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    cached = pd.DataFrame()
    done_ids: set[str] = set()
    if VSX_CSV.exists() and VSX_CSV.stat().st_size > 50:
        cached = pd.read_csv(VSX_CSV, dtype=str, keep_default_na=False, na_values=SAFE_NA_VALUES)
        done_ids = set(cached["source_id"].astype(str).tolist())

    missing = df_g[~df_g["source_id"].astype(str).isin(done_ids)].copy()
    if missing.empty:
        print(f"[3/5] VSX matches all {len(df_g):,} cached (0 queries).", flush=True)
        return cached

    print(f"[3/5] Querying Harvard VizieR B/vsx/vsx (5\" J2000) for {len(missing):,} stars...", flush=True)
    ra_j, dec_j = propagate_ra_dec(
        pd.to_numeric(missing["ra"], errors="coerce").to_numpy(float),
        pd.to_numeric(missing["dec"], errors="coerce").to_numpy(float),
        pd.to_numeric(missing["pmra"], errors="coerce").to_numpy(float),
        pd.to_numeric(missing["pmdec"], errors="coerce").to_numpy(float),
        GAIA_DR3_EPOCH_MJD,
        J2000_EPOCH_MJD,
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
            print(f"  [VSX] {end:,}/{len(sids):,} processed", flush=True)
            cur = pd.concat([cached, pd.DataFrame(out_rows)], ignore_index=True) if not cached.empty else pd.DataFrame(out_rows)
            cur = cur.drop_duplicates("source_id", keep="last").reset_index(drop=True)
            tmp = VSX_CSV.with_suffix(".tmp")
            cur.to_csv(tmp, index=False)
            tmp.replace(VSX_CSV)

    merged = pd.read_csv(VSX_CSV, dtype=str, keep_default_na=False, na_values=SAFE_NA_VALUES)
    print(f"  VSX complete: {len(merged):,} rows cached.", flush=True)
    return merged


def _build_local_ztf_index() -> dict[str, Path]:
    """Index existing cached ZTF DR CSVs across ``c001``-``c018`` to avoid re-downloading."""
    idx: dict[str, Path] = {}
    for p in REPO_ROOT.glob("c0*/data/raw/ztf*/*.csv"):
        if p.parent.parent.parent.name == C19_ROOT.name:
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

    print(f"[4/5] ZTF DR cache: reused {reused:,} local files, downloading {len(todo):,} from SNAD ({dl_workers} threads)...", flush=True)
    n_ok = n_empty = 0
    errs: list[tuple[str, float, float]] = []
    t0 = time.time()
    if todo:
        with ThreadPoolExecutor(max_workers=dl_workers) as pool:
            futs = {pool.submit(_download_one_snad, sid, ra, dec): (sid, ra, dec) for sid, ra, dec in todo}
            for i, fut in enumerate(as_completed(futs), 1):
                _, st = fut.result()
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
                    print(f"  [SNAD ZTF] {i:,}/{len(todo):,} ({n_ok:,} ok, {n_empty:,} empty, {len(errs)} err, {el/60.0:.1f}m, ETA {eta_m:.1f}m)", flush=True)

        if errs:
            print(f"  [SNAD ZTF] Retry pass on {len(errs)} transient errors (6 threads)...", flush=True)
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

    return reused, n_ok + n_empty, n_err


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
    """Worker running unified 4-engine sweep on one Culpan+22 hotsd candidate."""
    sid, ra, dec, pmra, pmdec, n2a, n2b, n2c, nlong = args
    p = ZTF_DIR / f"{sid}.csv"
    df_z = None
    if p.exists() and p.stat().st_size > 60:
        try:
            df_z = pd.read_csv(p, dtype={"oid": str})
        except Exception:
            df_z = None
    res = analyze_hotsd_cand_curve(
        df_z, ra, dec, pmra, pmdec,
        max_sep_arcsec=2.0,
        n_sub_2a=n2a, n_sub_2b=n2b, n_sub_2c=n2c, n_long_bls=nlong,
    )
    res["source_id"] = sid
    return res


def main() -> None:
    """Run Color #19 Phase 1 fetch, IRSA Gaia/halos, VSX, ZTF download & 4-engine sweep."""
    parser = argparse.ArgumentParser(description="Color #19 Phase 1: Culpan+22 hotsd candidates 4-engine mega-sweep.")
    parser.add_argument("--chunk-size", type=int, default=250)
    parser.add_argument("--max-chunks", type=int, default=0, help="Stop after N chunks (smoke test).")
    parser.add_argument("--skip-sweep", action="store_true", help="Only run stages [1/5]-[4/5] (fetch & cache).")
    parser.add_argument("--n-sub-2a", type=int, default=45_000)
    parser.add_argument("--n-sub-2b", type=int, default=60_000)
    parser.add_argument("--n-sub-2c", type=int, default=40_000)
    parser.add_argument("--n-long-bls", type=int, default=90_000)
    args = parser.parse_args()

    PROC_DIR.mkdir(parents=True, exist_ok=True)
    CHUNK_DIR.mkdir(parents=True, exist_ok=True)
    t_start = time.time()

    dl_w, _ = _read_workers_cfg()
    df_s, n_raw_hotsd, n_ztf_vis_before_excl, n_excl_c016 = fetch_hotsd_sample()
    df_g = fetch_irsa_gaia_and_halos(df_s, batch_size=250)
    df_v = fetch_vsx_matches(df_g)
    n_reused, n_dl_ok, n_dl_err = download_all_ztf(df_g, dl_workers=dl_w)

    if args.skip_sweep:
        print(f"Stages [1/5]-[4/5] complete: reused={n_reused:,}, downloaded={n_dl_ok:,}, err={n_dl_err}.", flush=True)
        return

    base = df_s.merge(df_g, on="source_id", how="left").merge(df_v, on="source_id", how="left")
    assert len(base) == len(df_s), f"Base merge mismatch: {len(base)} != {len(df_s)}"

    n_tot = len(base)
    n_chunks = (n_tot + args.chunk_size - 1) // args.chunk_size
    chunk_paths = [CHUNK_DIR / f"chunk_{ci:04d}.csv" for ci in range(n_chunks)]
    _, cur_workers = _read_workers_cfg()
    print(f"[5/5] Running unified 4-engine sweep across {n_tot:,} candidates ({n_chunks} chunks, live workers={cur_workers})...", flush=True)

    pool: ProcessPoolExecutor | None = None
    pool_workers = 0
    chunks_since_recycle = 0
    done_times: list[float] = []
    chunks_run_this_call = 0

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
            chunks_run_this_call += 1
            done_times.append(dt_c)
            avg_c = float(np.mean(done_times[-10:]))
            rem_c = n_chunks - (ci + 1)
            eta_h = (rem_c * avg_c) / 3600.0
            msg = f"  [Sweep] Chunk {ci + 1:03d}/{n_chunks:03d} [{s}:{e}] ({pool_workers}w) done in {dt_c:.1f}s | ETA {eta_h:.2f}h"
            print(msg, flush=True)
            with PROGRESS_LOG.open("a", encoding="utf-8") as fh:
                fh.write(f"{datetime.now(timezone.utc).isoformat()} {msg}\n")
            if args.max_chunks > 0 and chunks_run_this_call >= args.max_chunks:
                print(f"  [Smoke test] Stopped after --max-chunks {args.max_chunks}.", flush=True)
                return
    finally:
        if pool is not None:
            pool.shutdown(wait=True)

    df_m = pd.concat([pd.read_csv(cp, dtype={"source_id": str}) for cp in chunk_paths], ignore_index=True)
    assert len(df_m) == n_tot and df_m["source_id"].nunique() == n_tot, "Chunk merge mismatch!"
    merged = base.merge(df_m, on="source_id", how="inner")
    assert len(merged) == n_tot
    tmp_m = METRICS_CSV.with_suffix(".tmp")
    merged.to_csv(tmp_m, index=False)
    tmp_m.replace(METRICS_CSV)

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
        "n_raw_hotsd_allsky": int(n_raw_hotsd),
        "n_unique_hotsd_allsky": int(n_raw_hotsd),
        "n_ztf_visible_before_c016_excl": int(n_ztf_vis_before_excl),
        "n_excluded_c016_overlap": int(n_excl_c016),
        "n_total": int(n_tot),
        "n_gaia_dr3_matched": int(merged["gaia_dr3_match"].astype(str).str.lower().isin(["true", "1", "1.0"]).sum()),
        "n_halo_contaminated": int((merged["halo_class"].astype(str) != "CLEAN").sum()),
        "n_physical_wide_companions": int(merged["has_physical_wide_companion"].astype(str).str.lower().isin(["true", "1", "1.0"]).sum()),
        "n_bprp0_gspphot": int((merged["bprp0_source"].astype(str) == "GAIA_GSPPHOT").sum()),
        "n_ztf_reused_local": int(n_reused),
        "n_ztf_downloaded": int(n_dl_ok),
        "n_ztf_cached_files": int(len(list(ZTF_DIR.glob("*.csv")))),
        "n_ztf_download_errors": int(n_dl_err),
        "n_ztf_with_points": n_ztf_pos,
        "n_ztf_ge40_epochs": n_ztf_ge40,
        "elapsed_hours": round((time.time() - t_start) / 3600.0, 2),
    }
    SUMMARY_JSON.write_text(json.dumps(sanitize_json(summary), indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"\nColor #19 Phase 1 COMPLETE: {summary}", flush=True)


if __name__ == "__main__":
    main()
