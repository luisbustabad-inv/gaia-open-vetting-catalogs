"""Phase 1 (Color #20): Fetch Gaia DR4 exoplanet tables, IRSA <=30" cones, VSX, ZTF DR & 3-engine sweep.

Audits 100% of ``gaiadr4.gaia_exoplanet_candidates`` (9,595 candidate rows across 9,581 unique hosts,
including 100% of the 1,007 ``gaiadr4.vari_planetary_transit`` rows) using:
- Polite ESA Gaia DR4 ``async`` TAP queries (reusing local ``dr4_staging/`` seeds when available).
- IRSA ``gaia_dr3_source`` VOTable ``TAP_UPLOAD`` neighbor/halo cones (``<= 30"``) with DR4(2017.5)->DR3(2016.0)
  propagation and split-ID self-match exclusion.
- Harvard VizieR ``B/vsx/vsx`` J2000-propagated cross-match (Trap #13 ``"NA"`` preserved).
- SNAD ZTF DR unclipped dual-band light curves across all 6,432 ``dec > -28 deg`` hosts (0 errors).
- Checkpointed 3-engine sweep (Engine A forced transit + Engine B blind BLS + Engine C blind RFFT+LS).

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

import numpy as np
import pandas as pd
import requests
from astropy.table import Table

SRC_DIR = Path(__file__).resolve().parent
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from dr4_exo_math import (
    GAIA_DR3_EPOCH_YEAR,
    GAIA_DR4_EPOCH_YEAR,
    J2000_EPOCH_YEAR,
    SAFE_NA_VALUES,
    _eval_bls_candidate,
    analyze_dr4_exo_host_curve,
    angular_sep_arcsec,
    audit_forced_gaia_transit,
    classify_bright_halo_contamination,
    classify_vsx_provenance,
    gaia_tref_tcb_to_bjd_tdb,
    hmjd_utc_to_bjd_tdb,
    is_self_match_dr3_neighbor,
    propagate_ra_dec,
    resolve_host_stellar_radius,
    sanitize_json,
)

C20_ROOT = Path(__file__).resolve().parents[1]
REPO_ROOT = C20_ROOT.parent
STAGING_DIR = REPO_ROOT / "dr4_staging"
RAW_DIR = C20_ROOT / "data" / "raw"
ZTF_DIR = RAW_DIR / "ztf"
CHUNK_DIR = RAW_DIR / "chunks"
PROC_DIR = C20_ROOT / "data" / "processed"
CFG_PATH = C20_ROOT / "workers_config.json"

ESA_ASYNC_URL = "https://gea.esac.esa.int/tap-server/tap/async"
IRSA_TAP_URL = "https://irsa.ipac.caltech.edu/TAP/sync"
HARVARD_ASU_URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
SNAD_ZTF_URL = "https://db.ztf.snad.space/api/v3/data/latest/circle/full/json"

CANDS_CSV = RAW_DIR / "gaiadr4_exoplanet_candidates.csv"
TR4_CSV = RAW_DIR / "gaiadr4_vari_planetary_transit.csv"
SRC_CSV = RAW_DIR / "gaiadr4_exo_sources.csv"
NSS_ORB_CSV = RAW_DIR / "gaiadr4_exo_nss_orbit.csv"
NSS_MASS_CSV = RAW_DIR / "gaiadr4_exo_nss_masses.csv"
VARI_EB_CSV = RAW_DIR / "gaiadr4_exo_vari_eb.csv"
TR3_CSV = RAW_DIR / "gaiadr3_exo_vari_transit.csv"
HALOS_CSV = RAW_DIR / "gaia_dr3_halos_c020.csv"
ASTROPHYS_CSV = RAW_DIR / "gaia_dr3_astrophys_c020.csv"
VSX_CSV = RAW_DIR / "vsx_matches_c020.csv"
HOST_METRICS_CSV = PROC_DIR / "c020_phase1_host_metrics.csv"
SUMMARY_JSON = PROC_DIR / "phase1_summary.json"
PROGRESS_LOG = PROC_DIR / "sweep_progress.log"


def _log(msg: str) -> None:
    print(msg, flush=True)
    PROC_DIR.mkdir(parents=True, exist_ok=True)
    with PROGRESS_LOG.open("a", encoding="utf-8") as fh:
        fh.write(msg + "\n")


def _read_workers() -> tuple[int, int]:
    dl_w, cpu_w = 12, 24
    if CFG_PATH.exists():
        try:
            cfg = json.loads(CFG_PATH.read_text(encoding="utf-8"))
            dl_w = max(1, min(16, int(cfg.get("dl_workers", 12))))
            cpu_w = max(1, min(48, int(cfg.get("cpu_workers", 24))))
        except Exception:
            pass
    return dl_w, cpu_w


def _set_below_normal_priority() -> None:
    try:
        import ctypes
        k32 = ctypes.windll.kernel32
        k32.SetPriorityClass(k32.GetCurrentProcess(), 0x00004000)  # BELOW_NORMAL_PRIORITY_CLASS
    except Exception:
        pass


def _to_f(val: Any) -> float:
    try:
        x = float(val)
    except (TypeError, ValueError):
        return float("nan")
    return x if math.isfinite(x) else float("nan")


def _run_esa_async(query: str, label: str, max_retries: int = 8) -> str:
    for attempt in range(1, max_retries + 1):
        try:
            r = requests.post(
                ESA_ASYNC_URL,
                data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "PHASE": "RUN", "QUERY": query},
                allow_redirects=False, timeout=60,
            )
            if r.status_code in (429, 502, 503, 504):
                time.sleep(min(180.0, 10.0 * (1.8 ** (attempt - 1))))
                continue
            r.raise_for_status()
            loc = r.headers.get("Location", "").strip()
            if not loc:
                raise RuntimeError(f"Missing Location header (HTTP {r.status_code})")
            t0 = time.monotonic()
            phase = "PENDING"
            while phase in ("PENDING", "QUEUED", "EXECUTING", "UNKNOWN"):
                time.sleep(3.0)
                rp = requests.get(f"{loc}/phase", timeout=30)
                if rp.status_code in (429, 502, 503, 504):
                    time.sleep(8.0)
                    continue
                phase = rp.text.strip().upper()
                if time.monotonic() - t0 > 1800.0:
                    raise TimeoutError(f"{label} exceeded 30 min")
            if phase != "COMPLETED":
                err = requests.get(f"{loc}/error", timeout=20).text.strip()[:300]
                if "Cannot parse query" in err or "Unresolved" in err:
                    raise ValueError(f"{label} SQL error (no retry): {err}")
                raise RuntimeError(f"{label} phase={phase}: {err}")
            res = requests.get(f"{loc}/results/result", timeout=180)
            res.raise_for_status()
            try:
                requests.delete(loc, timeout=10)
            except Exception:
                pass
            return res.text
        except ValueError:
            raise
        except Exception as exc:
            wait = min(180.0, 12.0 * (1.6 ** (attempt - 1)))
            _log(f"  [ESA] {label} attempt {attempt}/{max_retries} failed ({exc}); sleeping {wait:.0f}s")
            time.sleep(wait)
    raise RuntimeError(f"{label} failed after {max_retries} attempts")


def _ensure_dr4_tables() -> None:
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    # 1. Reuse dr4_staging seeds if available, else fetch from ESA async TAP.
    for dst, stg_name, q in (
        (CANDS_CSV, "gaiadr4_gaia_exoplanet_candidates.csv", "SELECT * FROM gaiadr4.gaia_exoplanet_candidates"),
        (TR4_CSV, "gaiadr4_vari_planetary_transit.csv", "SELECT * FROM gaiadr4.vari_planetary_transit"),
    ):
        if dst.exists() and dst.stat().st_size > 1000:
            continue
        stg = STAGING_DIR / stg_name
        if stg.exists() and stg.stat().st_size > 1000:
            shutil.copy2(stg, dst)
            _log(f"  Copied {stg_name} from dr4_staging/")
        else:
            txt = _run_esa_async(q, dst.stem)
            dst.write_text(txt, encoding="utf-8")
            _log(f"  Fetched {dst.name} from ESA async TAP")

    # 2. Fetch DR4 source astrometry + NSS orbits/masses + vari_eb + DR3 transit ephemerides.
    joins = [
        (
            SRC_CSV,
            "SELECT DISTINCT g.source_id, g.ref_epoch, g.ra, g.dec, g.l, g.b, "
            "g.parallax, g.parallax_error, g.pmra, g.pmdec, g.phot_g_mean_mag, g.bp_rp, g.ruwe "
            "FROM gaiadr4.gaia_source g "
            "JOIN (SELECT DISTINCT source_id FROM gaiadr4.gaia_exoplanet_candidates) e ON g.source_id = e.source_id",
        ),
        (
            NSS_ORB_CSV,
            "SELECT o.source_id, o.solution_type, o.period, o.period_error, o.eccentricity, o.eccentricity_error, "
            "o.inclination, o.semi_amplitude_primary, o.mass_function, o.tuwe, o.gof, o.significance "
            "FROM gaiadr4.nss_two_body_orbit o "
            "JOIN (SELECT DISTINCT source_id FROM gaiadr4.gaia_exoplanet_candidates) e ON o.source_id = e.source_id",
        ),
        (
            NSS_MASS_CSV,
            "SELECT m.source_id, m.m1, m.m1_lower, m.m1_upper, m.m2, m.m2_lower, m.m2_upper, "
            "m.fluxratio, m.exoplanet_candidate_hrd_proba, m.lowmass_candidate_hrd_proba, m.combination_method, m.flag "
            "FROM gaiadr4.nss_masses m "
            "JOIN (SELECT DISTINCT source_id FROM gaiadr4.gaia_exoplanet_candidates) e ON m.source_id = e.source_id",
        ),
        (
            VARI_EB_CSV,
            "SELECT eb.source_id, eb.frequency, eb.global_ranking, eb.model_type "
            "FROM gaiadr4.vari_eclipsing_binary eb "
            "JOIN (SELECT DISTINCT source_id FROM gaiadr4.gaia_exoplanet_candidates) e ON eb.source_id = e.source_id",
        ),
        (
            TR3_CSV,
            "SELECT t3.source_id, t3.transit_reference_time, t3.transit_period, t3.transit_depth, "
            "t3.transit_duration, t3.num_in_transit "
            "FROM gaiadr3.vari_planetary_transit t3 "
            "JOIN (SELECT DISTINCT source_id FROM gaiadr4.gaia_exoplanet_candidates) e ON t3.source_id = e.source_id",
        ),
    ]
    for path, q in joins:
        if path.exists() and path.stat().st_size > 100:
            continue
        _log(f"  Fetching {path.name} from ESA Gaia DR4 async TAP...")
        txt = _run_esa_async(q, path.stem)
        path.write_text(txt, encoding="utf-8")
        n_rows = max(0, txt.count("\n") - 1)
        _log(f"  Saved {path.name}: {n_rows:,} rows")
        time.sleep(1.5)

    # 3. Rescue any DR3-only source_ids absent from gaiadr4.gaia_source (e.g. 9 DR3-origin hosts: WASP-11/26/66/103...).
    df_c = pd.read_csv(CANDS_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
    df_s = pd.read_csv(SRC_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
    missing_ids = sorted(set(df_c["source_id"]) - set(df_s["source_id"]))
    if missing_ids:
        _log(f"  Rescuing {len(missing_ids)} DR3-only source_ids from gaiadr3.gaia_source...")
        id_sql = ",".join(missing_ids)
        q_dr3 = (
            "SELECT source_id, ref_epoch, ra, dec, l, b, parallax, parallax_error, "
            f"pmra, pmdec, phot_g_mean_mag, bp_rp, ruwe FROM gaiadr3.gaia_source WHERE source_id IN ({id_sql})"
        )
        txt3 = _run_esa_async(q_dr3, "rescue_dr3_sources")
        df_s3 = pd.read_csv(io.StringIO(txt3), dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
        df_both = pd.concat([df_s, df_s3], ignore_index=True).drop_duplicates("source_id")
        df_both.to_csv(SRC_CSV, index=False)
        _log(f"  Rescued {len(df_s3)}/{len(missing_ids)} from DR3 -> total unique hosts = {len(df_both):,}")


def _fetch_irsa_halos(df_src: pd.DataFrame) -> None:
    if HALOS_CSV.exists() and HALOS_CSV.stat().st_size > 1000:
        existing = pd.read_csv(HALOS_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
        if len(existing) == len(df_src):
            _log(f"[2/6] IRSA DR3 halos cached ({len(existing):,}/{len(df_src):,}).")
            return

    _log(f"[2/6] Querying IRSA gaia_dr3_source <=30\" neighbor cones for {len(df_src):,} DR4 hosts (propagated to 2016.0)...")
    ra16_list, dec16_list = [], []
    for sid, ra, dec, pmra, pmdec in zip(
        df_src["source_id"], df_src["ra"], df_src["dec"], df_src["pmra"], df_src["pmdec"]
    ):
        r16, d16 = propagate_ra_dec(ra, dec, pmra, pmdec, from_epoch_yr=GAIA_DR4_EPOCH_YEAR, to_epoch_yr=GAIA_DR3_EPOCH_YEAR)
        ra16_list.append(r16)
        dec16_list.append(d16)

    work = pd.DataFrame({
        "source_id": df_src["source_id"].astype(str).tolist(),
        "ra16": ra16_list,
        "dec16": dec16_list,
        "gmag": pd.to_numeric(df_src["phot_g_mean_mag"], errors="coerce").to_numpy(dtype=np.float64),
    })

    results: list[dict[str, Any]] = []
    batch_size = 800
    for st in range(0, len(work), batch_size):
        chunk = work.iloc[st : st + batch_size].copy()
        tab = Table({
            "sid_str": np.array(chunk["source_id"].tolist(), dtype="S24"),
            "ra_u": chunk["ra16"].to_numpy(dtype=np.float64),
            "dec_u": chunk["dec16"].to_numpy(dtype=np.float64),
        })
        buf = io.BytesIO()
        tab.write(buf, format="votable")
        vot_bytes = buf.getvalue()

        adql = (
            "SELECT u.sid_str, u.ra_u, u.dec_u, g.source_id AS nb_sid, g.ra AS nb_ra, g.dec AS nb_dec, "
            "g.phot_g_mean_mag AS nb_g, g.parallax AS nb_plx "
            "FROM gaia_dr3_source g, TAP_UPLOAD.mytab u "
            "WHERE 1=CONTAINS(POINT('ICRS', g.ra, g.dec), CIRCLE('ICRS', u.ra_u, u.dec_u, 0.0083333))"
        )
        csv_txt = ""
        for attempt in range(1, 6):
            try:
                resp = requests.post(
                    IRSA_TAP_URL,
                    data={"QUERY": adql, "LANG": "ADQL", "FORMAT": "csv", "UPLOAD": "mytab,param:mytab"},
                    files={"mytab": ("mytab.xml", vot_bytes, "application/x-votable+xml")},
                    timeout=180,
                )
                resp.raise_for_status()
                csv_txt = resp.text
                break
            except Exception as exc:
                _log(f"  [IRSA] batch {st}:{st+len(chunk)} attempt {attempt}/5 failed ({exc})")
                time.sleep(5 * attempt)
        if not csv_txt:
            raise RuntimeError(f"IRSA batch {st} failed!")

        nb_df = pd.read_csv(io.StringIO(csv_txt), dtype={"sid_str": str, "nb_sid": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
        if "sid_str" not in nb_df.columns:
            raise RuntimeError(f"IRSA returned unexpected response: {csv_txt[:300]}")
        nb_df["sid_str"] = nb_df["sid_str"].str.strip()
        grouped = {str(k): v for k, v in nb_df.groupby("sid_str")} if len(nb_df) else {}
        for sid0, ra0, dec0, g0 in zip(chunk["source_id"], chunk["ra16"], chunk["dec16"], chunk["gmag"]):
            grp = grouped.get(str(sid0))
            nearest_sep = float("nan")
            worst_cls = "CLEAN"
            worst_rank = 0
            bright_sep = float("nan")
            bright_g = float("nan")
            n_nbr = 0
            if grp is not None and len(grp):
                rank_map = {"CLEAN": 0, "BRIGHT_STAR_HALO_GLARE_30ARC": 1, "GAIA_WING_BLEND_6ARC": 2, "GAIA_NEIGHBOR_BLEND_2P5ARC": 3}
                for nb_sid, nb_ra, nb_dec, nb_g in zip(grp["nb_sid"], grp["nb_ra"], grp["nb_dec"], grp["nb_g"]):
                    nr, nd, ng = _to_f(nb_ra), _to_f(nb_dec), _to_f(nb_g)
                    if not (math.isfinite(nr) and math.isfinite(nd)):
                        continue
                    sep = float(angular_sep_arcsec(ra0, dec0, nr, nd))
                    if is_self_match_dr3_neighbor(str(sid0), float(g0), str(nb_sid), ng, sep):
                        continue
                    n_nbr += 1
                    if not math.isfinite(nearest_sep) or sep < nearest_sep:
                        nearest_sep = sep
                    hc = classify_bright_halo_contamination(float(g0), sep, ng)
                    rk = rank_map.get(hc, 0)
                    if rk > worst_rank:
                        worst_rank = rk
                        worst_cls = hc
                        bright_sep = sep
                        bright_g = ng
            results.append({
                "source_id": str(sid0),
                "halo_class": worst_cls,
                "nearest_nbr_arcsec": nearest_sep,
                "halo_nb_sep_arcsec": bright_sep,
                "halo_nb_gmag": bright_g,
                "n_neighbors_30arc": n_nbr,
            })
        _log(f"  [IRSA] processed {min(st + batch_size, len(work)):,}/{len(work):,}")
        time.sleep(0.5)

    out_df = pd.DataFrame(results)
    assert len(out_df) == len(df_src)
    mn = pd.to_numeric(out_df["nearest_nbr_arcsec"], errors="coerce").dropna().min()
    _log(f"  [IRSA] DONE: {(out_df['halo_class'] != 'CLEAN').sum():,} blends/halos | min_sep={mn:.4f}\"")
    assert float(mn) > 0.25, f"Possible DR3/DR4 self-match! min_sep={mn}"
    out_df.to_csv(HALOS_CSV, index=False)


def _fetch_vsx_matches(df_src: pd.DataFrame) -> None:
    if VSX_CSV.exists() and VSX_CSV.stat().st_size > 1000:
        existing = pd.read_csv(VSX_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
        if len(existing) == len(df_src):
            _log(f"[3/6] VSX matches cached ({len(existing):,}/{len(df_src):,}).")
            return

    _log(f"[3/6] Querying Harvard VizieR B/vsx/vsx (<=3.0\", J2000 from 2017.5) for {len(df_src):,} hosts...")
    raj_l, decj_l = [], []
    for ra, dec, pmra, pmdec in zip(df_src["ra"], df_src["dec"], df_src["pmra"], df_src["pmdec"]):
        rj, dj = propagate_ra_dec(ra, dec, pmra, pmdec, from_epoch_yr=GAIA_DR4_EPOCH_YEAR, to_epoch_yr=J2000_EPOCH_YEAR)
        raj_l.append(rj)
        decj_l.append(dj)

    rows_out: list[dict[str, Any]] = []
    batch_size = 500
    sids_all = df_src["source_id"].astype(str).tolist()
    for st in range(0, len(sids_all), batch_size):
        en = min(st + batch_size, len(sids_all))
        sub_sids = sids_all[st:en]
        sub_ra = raj_l[st:en]
        sub_dec = decj_l[st:en]
        coord_buf = "\n".join(f"{r:.6f} {d:+.6f}" for r, d in zip(sub_ra, sub_dec))
        matches_by_idx: dict[int, tuple[float, str, str, str]] = {}

        txt = ""
        for attempt in range(1, 5):
            try:
                resp = requests.post(
                    HARVARD_ASU_URL,
                    data={
                        "-source": "B/vsx/vsx",
                        "-c.rs": "3.0",
                        "-out": "Name,Type,Period,_r,RAJ2000,DEJ2000",
                        "-out.max": "unlimited",
                        "-oc.form": "dec",
                        "-mime": "tsv",
                        "-c.eq": "J2000",
                    },
                    files={"-c": ("coords.txt", coord_buf.encode("ascii"), "text/plain")},
                    timeout=120,
                )
                resp.raise_for_status()
                txt = resp.text
                break
            except Exception as exc:
                _log(f"  [VSX] batch {st}:{en} attempt {attempt}/4 failed ({exc})")
                time.sleep(5 * attempt)

        if txt:
            data_lines = [ln for ln in txt.splitlines() if ln and not ln.startswith("#")]
            if len(data_lines) >= 3:
                hdr = [h.strip() for h in data_lines[0].split("\t")]
                # Skip units & dashed rule lines.
                for ln in data_lines[2:]:
                    parts = ln.split("\t")
                    if len(parts) < len(hdr):
                        continue
                    rec = {h: p.strip() for h, p in zip(hdr, parts)}
                    vr, vd = _to_f(rec.get("RAJ2000")), _to_f(rec.get("DEJ2000"))
                    if not (math.isfinite(vr) and math.isfinite(vd)):
                        continue
                    # Match back to closest target in batch within 3.2".
                    seps = angular_sep_arcsec(vr, vd, np.array(sub_ra), np.array(sub_dec))
                    best_i = int(np.argmin(seps))
                    best_s = float(seps[best_i])
                    if best_s <= 3.2:
                        cur = matches_by_idx.get(best_i)
                        if cur is None or best_s < cur[0]:
                            matches_by_idx[best_i] = (best_s, rec.get("Name", ""), rec.get("Type", ""), rec.get("Period", ""))

        for i_loc, sid0 in enumerate(sub_sids):
            hit = matches_by_idx.get(i_loc)
            if hit is not None:
                vsep, vname, vtype, vper = hit
                rows_out.append({
                    "source_id": sid0,
                    "vsx_name": vname,
                    "vsx_type": vtype,
                    "vsx_period_d": vper,
                    "vsx_sep_arcsec": vsep,
                    "vsx_provenance": classify_vsx_provenance(vname),
                })
            else:
                rows_out.append({
                    "source_id": sid0,
                    "vsx_name": "",
                    "vsx_type": "",
                    "vsx_period_d": "",
                    "vsx_sep_arcsec": float("nan"),
                    "vsx_provenance": "NOT_IN_VSX",
                })
        _log(f"  [VSX] processed {en:,}/{len(sids_all):,}")
        time.sleep(0.4)

    pd.DataFrame(rows_out).to_csv(VSX_CSV, index=False)


def _download_one_snad(args: tuple[str, float, float]) -> tuple[str, str]:
    sid, ra, dec = args
    out = ZTF_DIR / f"{sid}.json"
    if out.exists() and out.stat().st_size > 2:
        return sid, "cached"
    params = {"ra": f"{ra:.6f}", "dec": f"{dec:.6f}", "radius_arcsec": "2.0"}
    for attempt in range(1, 5):
        try:
            r = requests.get(SNAD_ZTF_URL, params=params, timeout=40)
            if r.status_code in (429, 500, 502, 503, 504):
                time.sleep(2.5 * attempt)
                continue
            r.raise_for_status()
            body = r.text.strip()
            if not body:
                body = "{}"
            tmp = out.with_suffix(".json.tmp")
            tmp.write_text(body, encoding="utf-8")
            tmp.replace(out)
            return sid, "ok" if len(body) > 5 else "empty"
        except Exception:
            if attempt < 4:
                time.sleep(2.0 * attempt)
    return sid, "error"


def _download_all_ztf(df_ztf_targets: pd.DataFrame, dl_w: int) -> tuple[int, int, int]:
    ZTF_DIR.mkdir(parents=True, exist_ok=True)
    # Reuse any existing local ZTF JSON cache across c001-c019 first.
    local_idx: dict[str, Path] = {}
    for d in REPO_ROOT.glob("c0*/data/raw/ztf"):
        if d.resolve() == ZTF_DIR.resolve():
            continue
        for fp in d.glob("*.json"):
            local_idx.setdefault(fp.stem, fp)

    reused = 0
    todo: list[tuple[str, float, float]] = []
    for sid, ra, dec, pmra, pmdec in zip(
        df_ztf_targets["source_id"], df_ztf_targets["ra"], df_ztf_targets["dec"],
        df_ztf_targets["pmra"], df_ztf_targets["pmdec"],
    ):
        sid_s = str(sid)
        out = ZTF_DIR / f"{sid_s}.json"
        if out.exists() and out.stat().st_size > 2:
            continue
        if sid_s in local_idx:
            shutil.copy2(local_idx[sid_s], out)
            reused += 1
            continue
        # Propagate DR4 2017.5 -> ~2021.0 mid-ZTF epoch.
        r21, d21 = propagate_ra_dec(ra, dec, pmra, pmdec, from_epoch_yr=GAIA_DR4_EPOCH_YEAR, to_epoch_yr=2021.0)
        todo.append((sid_s, r21, d21))

    _log(f"[4/6] ZTF DR cache: reused {reused} local files, downloading {len(todo):,} from SNAD ({dl_w} threads)...")
    n_ok = n_err = 0
    if todo:
        with ThreadPoolExecutor(max_workers=dl_w) as ex:
            futs = [ex.submit(_download_one_snad, item) for item in todo]
            for i, fut in enumerate(as_completed(futs), 1):
                _, st = fut.result()
                if st == "error":
                    n_err += 1
                else:
                    n_ok += 1
                if i % 500 == 0 or i == len(todo):
                    _log(f"  [ZTF] {i:,}/{len(todo):,} done (ok={n_ok:,}, err={n_err})")
    # Retry any failed downloads once politely.
    if n_err > 0:
        retry_todo = [item for item in todo if not (ZTF_DIR / f"{item[0]}.json").exists()]
        _log(f"  [ZTF] Retrying {len(retry_todo)} failed downloads sequentially...")
        n_err = 0
        for item in retry_todo:
            _, st = _download_one_snad(item)
            if st == "error":
                n_err += 1
            else:
                n_ok += 1
    return reused, n_ok, n_err


def _load_and_align_ztf_bjd(sid: str, ra_deg: float, dec_deg: float) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, float] | None:
    p = ZTF_DIR / f"{sid}.json"
    if not p.exists() or p.stat().st_size <= 5:
        return None
    try:
        raw = json.loads(p.read_text(encoding="utf-8"))
    except Exception:
        return None
    if not isinstance(raw, dict) or not raw:
        return None

    t_parts, y_parts, dy_parts, g_parts, r_parts = [], [], [], [], []
    band_meds: dict[str, list[float]] = {"zg": [], "zr": []}
    for _oid, rec in raw.items():
        if not isinstance(rec, dict):
            continue
        meta = rec.get("meta", {}) if isinstance(rec.get("meta"), dict) else {}
        fc = str(meta.get("filter", "") or rec.get("filtercode", "")).strip()
        if fc not in ("zg", "zr"):
            continue
        lc = rec.get("lc", [])
        if not lc:
            continue
        mjds, mags, errs = [], [], []
        for pt in lc:
            if pt.get("catflags", 0) != 0:
                continue
            tv, mv, ev = _to_f(pt.get("mjd")), _to_f(pt.get("mag")), _to_f(pt.get("magerr"))
            if math.isfinite(tv) and math.isfinite(mv) and math.isfinite(ev) and ev > 0.0:
                mjds.append(tv)
                mags.append(mv)
                errs.append(ev)
        if len(mjds) < 3:
            continue
        ma = np.asarray(mags, dtype=np.float64)
        med = float(np.median(ma))
        band_meds[fc].append(med)
        t_parts.append(np.asarray(mjds, dtype=np.float64))
        y_parts.append(ma - med)
        dy_parts.append(np.asarray(errs, dtype=np.float64))
        g_parts.append(np.full(len(mjds), fc == "zg", dtype=bool))
        r_parts.append(np.full(len(mjds), fc == "zr", dtype=bool))

    if not t_parts:
        return None
    max_off = 0.0
    for fc, meds in band_meds.items():
        if len(meds) >= 2:
            max_off = max(max_off, float(max(meds) - min(meds)))
    hmjd_all = np.concatenate(t_parts)
    bjd_all = hmjd_utc_to_bjd_tdb(hmjd_all, ra_deg, dec_deg)
    return (
        bjd_all,
        np.concatenate(y_parts),
        np.concatenate(dy_parts),
        np.concatenate(g_parts),
        np.concatenate(r_parts),
        float(max_off),
    )


def _sweep_one_host(task: dict[str, Any]) -> dict[str, Any]:
    sid = str(task["source_id"])
    ra = float(task["ra"])
    dec = float(task["dec"])
    out: dict[str, Any] = {
        "source_id": sid,
        "max_oid_offset_mag": float("nan"),
        "n_ztf_tot": 0, "n_ztf_g": 0, "n_ztf_r": 0,
        "ztf_med_err_mmag": float("nan"), "ztf_mad_mmag": float("nan"),
        "chi2_trim_comb": float("nan"), "n_dip5_tot": 0, "dip5_contra_4m": 0, "dip5_confirm_30m": 0, "n_dip4_nights": 0,
        "forced_depth_mmag": float("nan"), "forced_depth_err_mmag": float("nan"),
        "forced_snr": float("nan"), "forced_lono_snr": float("nan"),
        "forced_n_in": 0, "forced_n_in_g": 0, "forced_n_in_r": 0, "forced_n_nights": 0,
        "forced_best_t0_bjd_tdb": float("nan"), "forced_dt0_shift_d": float("nan"),
        "forced_depth_g_mmag": float("nan"), "forced_depth_r_mmag": float("nan"), "forced_chrom_snr": float("nan"),
        "forced_odd_depth_mmag": float("nan"), "forced_even_depth_mmag": float("nan"), "forced_oddeven_snr": float("nan"),
        "forced_sec_depth_mmag": float("nan"), "forced_sec_snr": float("nan"),
        "forced_oot_ellip_amp_mmag": float("nan"), "forced_oot_lono_log10_fap": float("nan"),
        "forced_depth_ratio_ztf_gaia": float("nan"),
        "forced_period_2x_rescued": False, "forced_eff_period_d": float("nan"),
        "bls_period_d": float("nan"), "bls_t0_bjd_tdb": float("nan"), "bls_dur_d": float("nan"),
        "bls_depth_mmag": float("nan"), "bls_n_in": 0, "bls_n_in_g": 0, "bls_n_in_r": 0,
        "bls_n_nights": 0, "bls_n_flat_core": 0, "bls_snr_lono": 0.0,
        "ls_period_d": float("nan"), "ls_amp_mag": float("nan"), "ls_power": float("nan"),
        "ls_log10_fap": float("nan"), "ls_lono_log10_fap": float("nan"),
        "ls_dual_agree": False, "ls_oob_beat_wins": False,
    }
    loaded = _load_and_align_ztf_bjd(sid, ra, dec)
    if loaded is None:
        return out
    t_bjd, y_rel, dy, is_g, is_r, max_off = loaded
    out["max_oid_offset_mag"] = float(max_off)
    if len(t_bjd) < 20:
        out["n_ztf_tot"] = int(len(t_bjd))
        out["n_ztf_g"] = int(np.sum(is_g))
        out["n_ztf_r"] = int(np.sum(is_r))
        return out

    metrics = analyze_dr4_exo_host_curve(
        t_bjd, y_rel, dy, is_g, is_r,
        p_tr_d=_to_f(task.get("transit_period_d")),
        t0_bjd_tdb=_to_f(task.get("tref_bjd_tdb")),
        dur_d=_to_f(task.get("transit_duration_d")),
        gaia_depth_mmag=_to_f(task.get("gaia_depth_mmag")),
        n_bls_short=32000,
        n_bls_long=12000,
    )
    out.update(metrics)
    return out


def _fetch_irsa_astrophys_params(df_src: pd.DataFrame) -> pd.DataFrame:
    """Fetch Gaia DR3 GSP-Phot/FLAME stellar radii from IRSA TAP (batches of 500 source_ids)."""
    if ASTROPHYS_CSV.exists() and ASTROPHYS_CSV.stat().st_size > 1000:
        cached = pd.read_csv(ASTROPHYS_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
        if len(cached) == len(df_src):
            _log(f"  [IRSA-AP] Astrophysical parameters cached ({len(cached):,}/{len(df_src):,}).")
            return cached

    sids_all = df_src["source_id"].astype(str).tolist()
    batch_size = 500
    parts: list[pd.DataFrame] = []
    n_fail = 0
    _log(f"  [IRSA-AP] Querying gaia_dr3_astrophys_param for {len(sids_all):,} unique hosts (batches of {batch_size})...")
    for st in range(0, len(sids_all), batch_size):
        en = min(st + batch_size, len(sids_all))
        sub_sids = sids_all[st:en]
        in_clause = ",".join(sub_sids)
        query = (
            "SELECT source_id, teff_gspphot, radius_gspphot, radius_flame, mass_flame, lum_flame "
            f"FROM gaia_dr3_astrophys_param WHERE source_id IN ({in_clause})"
        )
        ok = False
        for attempt in range(1, 5):
            try:
                resp = requests.post(
                    IRSA_TAP_URL,
                    data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": query},
                    timeout=60,
                )
                resp.raise_for_status()
                txt = resp.content.decode("utf-8")
                if "source_id" in txt.splitlines()[0]:
                    bdf = pd.read_csv(io.StringIO(txt), dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
                    parts.append(bdf)
                    ok = True
                    break
            except Exception as exc:
                _log(f"    [IRSA-AP] batch {st}:{en} attempt {attempt}/4 failed ({exc})")
                time.sleep(3.0 * attempt)
        if not ok:
            n_fail += 1
            _log(f"    [IRSA-AP] WARNING: batch {st}:{en} failed after 4 attempts.")
        if (en % 2000 == 0) or (en == len(sids_all)):
            _log(f"    [IRSA-AP] {en:,}/{len(sids_all):,} queried (failed_batches={n_fail})")
        time.sleep(0.25)

    n_batches = (len(sids_all) + batch_size - 1) // batch_size
    if n_fail > 0.20 * n_batches:
        raise RuntimeError(f"IRSA gaia_dr3_astrophys_param failed {n_fail}/{n_batches} batches (>20%)!")

    base = pd.DataFrame({"source_id": sids_all})
    if parts:
        ap = pd.concat(parts, ignore_index=True).drop_duplicates("source_id")
    else:
        ap = pd.DataFrame(columns=["source_id", "teff_gspphot", "radius_gspphot", "radius_flame", "mass_flame", "lum_flame"])
    out_ap = base.merge(ap, on="source_id", how="left")
    assert len(out_ap) == len(df_src)
    out_ap.to_csv(ASTROPHYS_CSV, index=False)
    _log(
        f"  [IRSA-AP] Saved {ASTROPHYS_CSV.name}: "
        f"FLAME={int(pd.to_numeric(out_ap['radius_flame'], errors='coerce').notna().sum()):,}, "
        f"GSP-Phot={int(pd.to_numeric(out_ap['radius_gspphot'], errors='coerce').notna().sum()):,}, "
        f"failed_batches={n_fail}"
    )
    return out_ap


def _attach_stellar_radii(merged: pd.DataFrame, df_ap: pd.DataFrame) -> pd.DataFrame:
    ap_cols = ["teff_gspphot", "radius_gspphot", "radius_flame", "mass_flame", "lum_flame", "r_star_rsun", "r_star_source", "teff_est_k"]
    drop_existing = [c for c in ap_cols if c in merged.columns]
    if drop_existing:
        merged = merged.drop(columns=drop_existing)
    merged = merged.merge(df_ap, on="source_id", how="left")
    r_vals: list[float] = []
    r_srcs: list[str] = []
    t_vals: list[float] = []
    for rec in merged.to_dict(orient="records"):
        rs, src, teff = resolve_host_stellar_radius(rec)
        r_vals.append(rs)
        r_srcs.append(src)
        t_vals.append(teff)
    add = pd.DataFrame({"r_star_rsun": r_vals, "r_star_source": r_srcs, "teff_est_k": t_vals}, index=merged.index)
    return pd.concat([merged, add], axis=1)


def _refresh_forced_and_radii() -> None:
    """Fast local refresh: fetch Gaia DR3 stellar radii, re-run always-median Engine A & median BLS eval."""
    t0 = time.monotonic()
    _log("[REFRESH] Refreshing Gaia DR3 stellar radii, always-median forced transit audit & median BLS metrics...")
    merged = pd.read_csv(HOST_METRICS_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
    df_ap = _fetch_irsa_astrophys_params(merged[["source_id"]])
    merged = _attach_stellar_radii(merged, df_ap)

    records = merged.to_dict(orient="records")
    n_forced_ref = 0
    n_bls_ref = 0
    n_2x_rescued = 0

    forced_keys = [
        "forced_depth_mmag", "forced_depth_err_mmag", "forced_snr", "forced_lono_snr",
        "forced_n_in", "forced_n_in_g", "forced_n_in_r", "forced_n_nights",
        "forced_best_t0_bjd_tdb", "forced_dt0_shift_d",
        "forced_depth_g_mmag", "forced_depth_r_mmag", "forced_chrom_snr",
        "forced_odd_depth_mmag", "forced_even_depth_mmag", "forced_oddeven_snr",
        "forced_sec_depth_mmag", "forced_sec_snr",
        "forced_oot_ellip_amp_mmag", "forced_oot_lono_log10_fap",
        "forced_depth_ratio_ztf_gaia", "forced_period_2x_rescued", "forced_eff_period_d",
    ]
    forced_cols: dict[str, list[Any]] = {k: [] for k in forced_keys}
    bls_cols: dict[str, list[Any]] = {
        "bls_depth_mmag": [], "bls_n_in": [], "bls_n_in_g": [], "bls_n_in_r": [],
        "bls_n_nights": [], "bls_n_flat_core": [], "bls_snr_lono": [],
    }

    for rec in records:
        sid = str(rec["source_id"])
        ra = _to_f(rec.get("ra"))
        dec = _to_f(rec.get("dec"))
        n_ztf = int(_to_f(rec.get("n_ztf_tot"))) if math.isfinite(_to_f(rec.get("n_ztf_tot"))) else 0
        p_tr = _to_f(rec.get("transit_period_d"))
        tref = _to_f(rec.get("tref_bjd_tdb"))
        dur_tr = _to_f(rec.get("transit_duration_d"))
        gdep = _to_f(rec.get("gaia_depth_mmag"))
        bp = _to_f(rec.get("bls_period_d"))
        bt0 = _to_f(rec.get("bls_t0_bjd_tdb"))
        bdur = _to_f(rec.get("bls_dur_d"))

        need_forced = (n_ztf >= 20) and math.isfinite(p_tr) and p_tr > 0.0 and math.isfinite(tref)
        need_bls = (n_ztf >= 40) and math.isfinite(bp) and bp > 0.0 and math.isfinite(bt0) and math.isfinite(bdur)

        loaded = None
        if need_forced or need_bls:
            loaded = _load_and_align_ztf_bjd(sid, ra, dec)

        if need_forced and loaded is not None:
            t_bjd, y_rel, dy, is_g, is_r, _ = loaded
            order = np.argsort(t_bjd)
            fres = audit_forced_gaia_transit(
                t_bjd[order], y_rel[order], dy[order], is_g[order], is_r[order],
                p_tr_d=p_tr, t0_bjd_tdb=tref, dur_d=dur_tr, gaia_depth_mmag=gdep,
            )
            n_forced_ref += 1
            if fres.get("forced_period_2x_rescued"):
                n_2x_rescued += 1
            for k in forced_keys:
                forced_cols[k].append(fres[k])
        else:
            for k in forced_keys:
                if k == "forced_period_2x_rescued":
                    forced_cols[k].append(False)
                elif k in ("forced_n_in", "forced_n_in_g", "forced_n_in_r", "forced_n_nights"):
                    v = _to_f(rec.get(k))
                    forced_cols[k].append(int(v) if math.isfinite(v) else 0)
                else:
                    forced_cols[k].append(rec.get(k, float("nan")))

        if need_bls and loaded is not None:
            t_bjd, y_rel, dy, is_g, is_r, _ = loaded
            order = np.argsort(t_bjd)
            t_o = t_bjd[order]
            y_o = np.clip(y_rel[order], -0.5, 4.0)
            dy_o = np.maximum(dy[order], 0.003)
            sig_hom = max(float(np.median(dy_o)), 0.005)
            dep, n_in, n_ig, n_ir, n_ng, n_fl, s_lono = _eval_bls_candidate(
                t_o, y_o, is_g[order], is_r[order], sig_hom, bp, bt0, bdur, flat_floor_abs=0.03
            )
            n_bls_ref += 1
            bls_cols["bls_depth_mmag"].append(float(dep * 1000.0))
            bls_cols["bls_n_in"].append(int(n_in))
            bls_cols["bls_n_in_g"].append(int(n_ig))
            bls_cols["bls_n_in_r"].append(int(n_ir))
            bls_cols["bls_n_nights"].append(int(n_ng))
            bls_cols["bls_n_flat_core"].append(int(n_fl))
            bls_cols["bls_snr_lono"].append(float(s_lono))
        else:
            for k in bls_cols:
                bls_cols[k].append(rec.get(k))

    for k, vals in forced_cols.items():
        merged[k] = vals
    for k, vals in bls_cols.items():
        merged[k] = vals

    assert len(merged) == 9581 and merged["source_id"].nunique() == 9581
    merged.to_csv(HOST_METRICS_CSV, index=False)

    p1 = json.loads(SUMMARY_JSON.read_text(encoding="utf-8")) if SUMMARY_JSON.exists() else {}
    p1["n_flame_or_gspphot_radii"] = int(merged["r_star_source"].isin(["FLAME", "GSPPHOT"]).sum())
    p1["n_flame_radii"] = int((merged["r_star_source"] == "FLAME").sum())
    p1["n_gspphot_radii"] = int((merged["r_star_source"] == "GSPPHOT").sum())
    p1["n_cmd_est_radii"] = int((merged["r_star_source"] == "CMD_EST").sum())
    p1["n_no_radii"] = int((merged["r_star_source"] == "NONE").sum())
    p1["n_forced_refreshed_median"] = int(n_forced_ref)
    p1["n_bls_refreshed_median"] = int(n_bls_ref)
    p1["n_forced_2x_period_rescued"] = int(n_2x_rescued)
    SUMMARY_JSON.write_text(json.dumps(sanitize_json(p1), indent=2, allow_nan=False) + "\n", encoding="utf-8")
    _log(
        f"[REFRESH] DONE in {time.monotonic() - t0:.1f}s | forced={n_forced_ref:,} (2x_rescued={n_2x_rescued}) "
        f"| bls={n_bls_ref:,} | FLAME/GSP-Phot={p1['n_flame_or_gspphot_radii']:,} "
        f"| CMD={p1['n_cmd_est_radii']:,} | NONE={p1['n_no_radii']:,}"
    )


def main() -> None:
    parser = argparse.ArgumentParser(description="Color #20 Phase 1 fetcher & 3-engine sweep.")
    parser.add_argument(
        "--refresh-forced-and-radii",
        action="store_true",
        help="Refresh Gaia DR3 stellar radii, always-median forced transit audit & median BLS eval from local ZTF cache.",
    )
    args = parser.parse_args()
    if args.refresh_forced_and_radii:
        _refresh_forced_and_radii()
        return

    _set_below_normal_priority()
    t_start = time.monotonic()
    PROC_DIR.mkdir(parents=True, exist_ok=True)
    CHUNK_DIR.mkdir(parents=True, exist_ok=True)

    _log("[1/6] Ensuring Gaia DR4 & DR3 tables...")
    _ensure_dr4_tables()

    df_src = pd.read_csv(SRC_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
    df_src = df_src.drop_duplicates("source_id").reset_index(drop=True)
    _log(f"  Unique DR4 exoplanet hosts loaded: {len(df_src):,}")

    _fetch_irsa_halos(df_src)
    _fetch_vsx_matches(df_src)

    # Build transit ephemeris lookup per source_id (DR4 preferred, DR3 fallback).
    tr_map: dict[str, dict[str, Any]] = {}
    if TR3_CSV.exists():
        t3 = pd.read_csv(TR3_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
        for r in t3.to_dict(orient="records"):
            sid = str(r["source_id"])
            tref = _to_f(r.get("transit_reference_time"))
            tr_map[sid] = {
                "ephem_source": "DR3_VARI_TRANSIT",
                "transit_period_d": _to_f(r.get("transit_period")),
                "transit_duration_d": _to_f(r.get("transit_duration")),
                "gaia_depth_mmag": _to_f(r.get("transit_depth")),
                "num_in_transit": r.get("num_in_transit"),
                "tref_bjd_tdb": gaia_tref_tcb_to_bjd_tdb(tref) if math.isfinite(tref) else float("nan"),
            }
    t4 = pd.read_csv(TR4_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
    for r in t4.to_dict(orient="records"):
        sid = str(r["source_id"])
        tref = _to_f(r.get("transit_reference_time"))
        tr_map[sid] = {
            "ephem_source": "DR4_VARI_TRANSIT",
            "transit_period_d": _to_f(r.get("transit_period")),
            "transit_duration_d": _to_f(r.get("transit_duration")),
            "gaia_depth_mmag": _to_f(r.get("transit_depth")),
            "num_in_transit": r.get("num_in_transit"),
            "tref_bjd_tdb": gaia_tref_tcb_to_bjd_tdb(tref) if math.isfinite(tref) else float("nan"),
        }

    # ZTF targets: all dec > -28 deg unique hosts (6,432).
    dec_arr = pd.to_numeric(df_src["dec"], errors="coerce")
    df_ztf = df_src[dec_arr > -28.0].reset_index(drop=True)
    dl_w, cpu_w = _read_workers()
    reused, n_ok, n_err = _download_all_ztf(df_ztf, dl_w=dl_w)
    _log(f"  ZTF DR ready: {len(df_ztf):,} hosts (reused={reused}, dl_ok={n_ok}, err={n_err})")

    # [5/6] Checkpointed 3-engine sweep across all dec > -28 deg hosts.
    chunk_size = 250
    n_chunks = (len(df_ztf) + chunk_size - 1) // chunk_size
    _log(f"[5/6] Running 3-engine sweep across {len(df_ztf):,} hosts ({n_chunks} chunks, workers={cpu_w})...")
    tasks_all = []
    for r in df_ztf.to_dict(orient="records"):
        sid = str(r["source_id"])
        tr = tr_map.get(sid, {})
        tasks_all.append({
            "source_id": sid,
            "ra": _to_f(r["ra"]),
            "dec": _to_f(r["dec"]),
            "transit_period_d": tr.get("transit_period_d", float("nan")),
            "tref_bjd_tdb": tr.get("tref_bjd_tdb", float("nan")),
            "transit_duration_d": tr.get("transit_duration_d", float("nan")),
            "gaia_depth_mmag": tr.get("gaia_depth_mmag", float("nan")),
        })

    chunk_dfs: list[pd.DataFrame] = []
    t_sw0 = time.monotonic()
    done_new = 0
    for ci in range(n_chunks):
        st = ci * chunk_size
        en = min(st + chunk_size, len(tasks_all))
        cp = CHUNK_DIR / f"chunk_{ci:03d}.csv"
        if cp.exists() and cp.stat().st_size > 200:
            chunk_dfs.append(pd.read_csv(cp, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES))
            continue
        tc0 = time.monotonic()
        _, cpu_live = _read_workers()
        sub_tasks = tasks_all[st:en]
        with ProcessPoolExecutor(max_workers=cpu_live) as pool:
            rows = list(pool.map(_sweep_one_host, sub_tasks, chunksize=4))
        cdf = pd.DataFrame(rows)
        cdf.to_csv(cp, index=False)
        chunk_dfs.append(cdf)
        done_new += 1
        dt_c = time.monotonic() - tc0
        rem = n_chunks - (ci + 1)
        eta_m = (rem * (time.monotonic() - t_sw0) / done_new) / 60.0
        _log(f"  [Sweep] Chunk {ci+1:03d}/{n_chunks:03d} [{st}:{en}] ({cpu_live}w) in {dt_c:.1f}s | ETA {eta_m:.1f} min")

    _log("[6/6] Merging host-level Phase 1 metrics...")
    ztf_metrics = pd.concat(chunk_dfs, ignore_index=True) if chunk_dfs else pd.DataFrame(columns=["source_id"])
    df_halos = pd.read_csv(HALOS_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
    df_vsx = pd.read_csv(VSX_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)

    # Deduplicate NSS orbit/masses/EB per source_id deterministically.
    df_nss_o = pd.read_csv(NSS_ORB_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
    df_nss_o = df_nss_o.sort_values("significance", ascending=False, na_position="last").drop_duplicates("source_id")
    df_nss_o = df_nss_o.rename(columns={
        "solution_type": "nss_solution_type", "period": "nss_period_d", "period_error": "nss_period_err_d",
        "eccentricity": "nss_ecc", "eccentricity_error": "nss_ecc_err", "inclination": "nss_incl_deg",
        "semi_amplitude_primary": "nss_k1_kms", "mass_function": "nss_f_mass_msun",
    })

    df_nss_m = pd.read_csv(NSS_MASS_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
    df_nss_m = df_nss_m.drop_duplicates("source_id")

    df_eb = pd.read_csv(VARI_EB_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
    eb_sids = set(df_eb["source_id"].astype(str))

    tr_rows = [{"source_id": k, **v} for k, v in tr_map.items()]
    df_tr = pd.DataFrame(tr_rows) if tr_rows else pd.DataFrame(columns=["source_id", "ephem_source"])

    merged = (
        df_src.merge(df_halos, on="source_id", how="left")
        .merge(df_vsx, on="source_id", how="left")
        .merge(df_tr, on="source_id", how="left")
        .merge(df_nss_o, on="source_id", how="left")
        .merge(df_nss_m, on="source_id", how="left")
        .merge(ztf_metrics, on="source_id", how="left")
    )
    df_ap = _fetch_irsa_astrophys_params(df_src[["source_id"]])
    merged = _attach_stellar_radii(merged, df_ap)
    merged["in_dr4_vari_eb"] = merged["source_id"].isin(eb_sids)
    merged["ztf_time_scale"] = "SNAD_HMJD_UTC_MID_TO_BJD_TDB"
    merged["n_ztf_tot"] = pd.to_numeric(merged["n_ztf_tot"], errors="coerce").fillna(0).astype(int)
    assert len(merged) == len(df_src)
    assert merged["source_id"].nunique() == len(df_src)
    merged.to_csv(HOST_METRICS_CSV, index=False)

    summary = {
        "n_unique_hosts": int(len(merged)),
        "n_ztf_vis_dec_gt_m28": int(len(df_ztf)),
        "n_ztf_reused_local": int(reused),
        "n_ztf_downloaded": int(n_ok),
        "n_ztf_download_errors": int(n_err),
        "ztf_time_scale": "SNAD_HMJD_UTC_MID_TO_BJD_TDB",
        "n_ztf_ge40_epochs": int((merged["n_ztf_tot"] >= 40).sum()),
        "n_halo_contaminated": int((merged["halo_class"].fillna("CLEAN") != "CLEAN").sum()),
        "n_dr4_vari_eb_overlap": int(merged["in_dr4_vari_eb"].sum()),
        "n_ephem_dr4": int((merged["ephem_source"] == "DR4_VARI_TRANSIT").sum()),
        "n_ephem_dr3_fallback": int((merged["ephem_source"] == "DR3_VARI_TRANSIT").sum()),
        "n_flame_or_gspphot_radii": int(merged["r_star_source"].isin(["FLAME", "GSPPHOT"]).sum()),
        "n_flame_radii": int((merged["r_star_source"] == "FLAME").sum()),
        "n_gspphot_radii": int((merged["r_star_source"] == "GSPPHOT").sum()),
        "n_cmd_est_radii": int((merged["r_star_source"] == "CMD_EST").sum()),
        "n_no_radii": int((merged["r_star_source"] == "NONE").sum()),
        "min_neighbor_sep_arcsec": round(float(pd.to_numeric(merged["nearest_nbr_arcsec"], errors="coerce").dropna().min()), 4),
        "elapsed_min": round((time.monotonic() - t_start) / 60.0, 2),
    }
    SUMMARY_JSON.write_text(json.dumps(sanitize_json(summary), indent=2, allow_nan=False) + "\n", encoding="utf-8")
    _log(f"Color #20 Phase 1 COMPLETE: {summary}")


if __name__ == "__main__":
    main()
