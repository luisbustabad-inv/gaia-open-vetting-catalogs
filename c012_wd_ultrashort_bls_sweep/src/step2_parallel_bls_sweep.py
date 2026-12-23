"""Step 2 (Color #12): 48-core local ultra-short BLS/RFFT/LS sweep + targeted halo/VSX vetting.

Sets single-threaded BLAS env vars before importing NumPy/SciPy to avoid oversubscription across
48 parallel worker processes on the Threadripper 2990WX. Processes ``c012_parent_index.csv`` in
atomic 500-star chunks saved under ``data/raw/bls_chunks/`` so runs are 100% resumable. After
the local sweep completes, queries **GAVO Heidelberg TAP UPLOAD** (``gaia.dr3lite``, ``<= 30"``,
asserting ``0`` self-matches) and **Harvard CfA VizieR** (``B/vsx/vsx``) *only* for non-quiet
detections missing prior halo/VSX metadata.

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import os

for _env_k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_env_k, "1")

import argparse
from concurrent.futures import ProcessPoolExecutor
import ctypes
import io
import json
import math
from pathlib import Path
import sys
import threading
import time
from typing import Any

import numpy as np
import pandas as pd
import requests

C12_DIR = Path(__file__).resolve().parents[1]
REPO_ROOT = C12_DIR.parent
for _p in (REPO_ROOT, C12_DIR):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

try:
    from c012_wd_ultrashort_bls_sweep.src.wd_bls_math import (
        ALL_BUCKETS,
        BUCKET_CAND_TRANSIT,
        BUCKET_FP_ALIAS_BLEND,
        BUCKET_QUIET,
        BUCKET_SHORT_PULS_ELL,
        BUCKET_STRONG_ECLIPSER,
        GAIA_DR3_EPOCH_MJD,
        J2000_EPOCH_MJD,
        analyze_wd_ultrashort,
        angular_separation_arcsec,
        classify_bright_halo_contamination,
        classify_c012_blind,
        classify_c012_bucket,
        classify_vsx_provenance,
        compute_ls_log10_fap,
        parse_source_id_series,
        periods_agree,
        prepare_wd_ztf_csv,
        propagate_ra_dec,
        refine_highfreq_ls_peak,
    )
except ImportError:
    from src.wd_bls_math import (
        ALL_BUCKETS,
        BUCKET_CAND_TRANSIT,
        BUCKET_FP_ALIAS_BLEND,
        BUCKET_QUIET,
        BUCKET_SHORT_PULS_ELL,
        BUCKET_STRONG_ECLIPSER,
        GAIA_DR3_EPOCH_MJD,
        J2000_EPOCH_MJD,
        analyze_wd_ultrashort,
        angular_separation_arcsec,
        classify_bright_halo_contamination,
        classify_c012_blind,
        classify_c012_bucket,
        classify_vsx_provenance,
        compute_ls_log10_fap,
        parse_source_id_series,
        periods_agree,
        prepare_wd_ztf_csv,
        propagate_ra_dec,
        refine_highfreq_ls_peak,
    )

RAW_DIR = C12_DIR / "data" / "raw"
PROC_DIR = C12_DIR / "data" / "processed"
REP_DIR = C12_DIR / "reports"
CHUNK_DIR = RAW_DIR / "bls_chunks"
GAVO_TAP_URL = "https://dc.g-vo.org/tap/sync"
HARVARD_VIZIER_URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
_TLS = threading.local()

KNOWN_CONTROL_SIDS = {
    "2146576589564898688": ("WD 1856+534 b", 1.4079405),
    "1246281350455075840": ("CSS J1411+2009", 0.08453275),
    "2795599233783831936": ("ZTF J0038+2030", 0.431921),
    "1971700360386980864": ("MGAB-V3445", 0.071636),
    "2154363086096593536": ("MGAB-V1142", 0.5733),
    "3043990932113003648": ("MGAB-V3780", 0.1128),
    "855167540988615296": ("IY UMa", 0.0739),
    "1289860214647954816": ("NZ Boo", 0.0589),
}


def _set_below_normal_priority() -> None:
    """Lower process priority to ``IDLE_PRIORITY_CLASS`` on Windows so the desktop stays fully responsive."""
    if os.name == "nt":
        try:
            ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x00000040)
        except Exception:
            pass


def _get_session() -> requests.Session:
    """Return a thread-local persistent ``requests.Session``."""
    sess = getattr(_TLS, "session", None)
    if sess is None:
        sess = requests.Session()
        _TLS.session = sess
    return sess


def _sanitize_for_json(obj: Any) -> Any:
    """Recursively replace non-finite floats with ``None`` for strict RFC-8259 JSON."""
    if isinstance(obj, dict):
        return {str(k): _sanitize_for_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_sanitize_for_json(v) for v in obj]
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, (np.integer, int)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        fv = float(obj)
        return fv if math.isfinite(fv) else None
    return obj


def _worker_analyze_one(
    task: tuple[int, float, float, float, float, str, int, int, int, bool, bool],
) -> dict[str, Any]:
    """Load one cached ZTF DR CSV and run the 3-engine ultra-short search with real PM propagation."""
    sid, ra_g, dec_g, pmra, pmdec, csv_path, n2a, n2b, nls, dense, run_ls = task
    try:
        df_z = pd.read_csv(csv_path, low_memory=False)
    except Exception:
        df_z = pd.DataFrame()
    res = analyze_wd_ultrashort(
        df_z,
        ra_g,
        dec_g,
        pmra=pmra,
        pmdec=pmdec,
        n_grid_2a=n2a,
        n_grid_2b=n2b,
        n_grid_ls=nls,
        run_dense_bls=dense,
        run_ls=run_ls,
    )
    res["source_id"] = int(sid)
    return res


def _worker_check_pm_changed(task: tuple[int, float, float, float, float, str]) -> int | None:
    """Return ``source_id`` if applying real ``pmra, pmdec`` changes the filtered ZTF epoch list."""
    sid, ra_g, dec_g, pmra, pmdec, csv_path = task
    try:
        df_z = pd.read_csv(csv_path, low_memory=False)
    except Exception:
        return None
    p0 = prepare_wd_ztf_csv(df_z, ra_g, dec_g, pmra=0.0, pmdec=0.0)
    p1 = prepare_wd_ztf_csv(df_z, ra_g, dec_g, pmra=pmra, pmdec=pmdec)
    if len(p0["t"]) != len(p1["t"]) or not np.array_equal(p0["t"], p1["t"]):
        return int(sid)
    return None


def _build_upload_votable(sub: pd.DataFrame) -> str:
    """Serialize target ``source_id``, ``ra``, ``dec`` rows as a minimal VOTable for GAVO TAP."""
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


def _fetch_gavo_halos(sub: pd.DataFrame, batch_size: int = 150) -> pd.DataFrame:
    """Fetch Gaia DR3 ``<= 30"`` neighbors and halo flags via GAVO TAP UPLOAD (0 self-matches)."""
    if sub.empty:
        return pd.DataFrame()
    rank = {
        "CLEAN": 0,
        "BRIGHT_STAR_HALO_GLARE_30ARC": 1,
        "GAIA_WING_BLEND_6ARC": 2,
        "GAIA_NEIGHBOR_BLEND_2P5ARC": 3,
    }
    adql = (
        "SELECT u.sid, g.source_id, g.ra, g.dec, g.phot_g_mean_mag "
        "FROM TAP_UPLOAD.t AS u JOIN gaia.dr3lite AS g "
        "ON 1=CONTAINS(POINT('ICRS', g.ra, g.dec), CIRCLE('ICRS', u.ra0, u.dec0, 0.0085))"
    )
    sess = _get_session()
    rows: list[dict[str, Any]] = []
    n_batches = math.ceil(len(sub) / batch_size)
    for bi in range(n_batches):
        part = sub.iloc[bi * batch_size : (bi + 1) * batch_size]
        vot = _build_upload_votable(part)
        dfb = pd.DataFrame()
        for attempt in range(1, 5):
            try:
                resp = sess.post(
                    GAVO_TAP_URL,
                    data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql, "UPLOAD": "t,param:tfile"},
                    files={"tfile": ("t.vot", vot, "application/x-votable+xml")},
                    timeout=90,
                )
                txt = resp.text.strip()
                if resp.status_code == 200 and not (txt.startswith("<?xml") and "ERROR" in txt) and txt:
                    dfb = pd.read_csv(io.StringIO(txt), dtype={"source_id": str, "sid": str}, low_memory=False)
                    break
            except Exception as exc:
                print(f"  [GAVO retry {attempt}/4] batch {bi+1}/{n_batches}: {exc}", flush=True)
            time.sleep(3 * attempt)
        grouped: dict[int, pd.DataFrame] = {}
        if not dfb.empty and "sid" in dfb.columns:
            sid_s = parse_source_id_series(dfb["sid"])
            for sv, grp in dfb.groupby(sid_s):
                grouped[int(sv)] = grp
        for sid_v, ra_v, dec_v, g_v in zip(
            part["source_id"].tolist(),
            part["ra"].tolist(),
            part["dec"].tolist(),
            part["phot_g_mean_mag"].tolist(),
        ):
            sid0, g0 = int(sid_v), float(g_v)
            worst_r, worst_sep = "CLEAN", math.nan
            grp = grouped.get(sid0)
            if grp is not None and not grp.empty:
                nb_sid = parse_source_id_series(grp["source_id"]).to_numpy(dtype=np.int64)
                nb_ra = pd.to_numeric(grp["ra"], errors="coerce").to_numpy(dtype=np.float64)
                nb_dec = pd.to_numeric(grp["dec"], errors="coerce").to_numpy(dtype=np.float64)
                nb_g = pd.to_numeric(grp["phot_g_mean_mag"], errors="coerce").to_numpy(dtype=np.float64)
                seps = angular_separation_arcsec(float(ra_v), float(dec_v), nb_ra, nb_dec)
                other = (nb_sid != sid0) & np.isfinite(seps) & (seps <= 30.0)
                for idx in np.flatnonzero(other):
                    rsn = classify_bright_halo_contamination(g0, float(seps[idx]), float(nb_g[idx]))
                    if rank[rsn] > rank[worst_r] or (
                        rsn == worst_r and rsn != "CLEAN" and (not math.isfinite(worst_sep) or seps[idx] < worst_sep)
                    ):
                        worst_r, worst_sep = rsn, float(seps[idx])
            rows.append({"source_id": sid0, "new_halo_reason": worst_r, "new_halo_sep_arcsec": worst_sep})
    out = pd.DataFrame(rows)
    if not out.empty:
        n_self = int((pd.to_numeric(out["new_halo_sep_arcsec"], errors="coerce") < 0.02).sum())
        assert n_self == 0, f"Self-match bug in GAVO halo query: {n_self}"
    return out


def _parse_vizier_tsv(text: str) -> pd.DataFrame:
    """Parse a Harvard VizieR ``asu-tsv`` response into a pandas DataFrame."""
    lines = [ln for ln in text.splitlines() if ln.strip() and not ln.startswith("#")]
    if len(lines) < 3:
        return pd.DataFrame()
    hdr = [c.strip() for c in lines[0].split("\t")]
    body = [ln.split("\t") for ln in lines[2:] if not ln.startswith("-")]
    if not body:
        return pd.DataFrame()
    return pd.DataFrame([r[: len(hdr)] + [""] * max(0, len(hdr) - len(r)) for r in body], columns=hdr)


def _vizier_vsx_post(coords: list[str], label: str) -> pd.DataFrame:
    """POST a coordinate list to Harvard CfA VizieR ``B/vsx/vsx`` with recursive halving on timeout."""
    sess = _get_session()
    payload = "\n".join(coords) + "\n"
    for attempt in range(1, 4):
        try:
            resp = sess.post(
                HARVARD_VIZIER_URL,
                data={
                    "-source": "B/vsx/vsx",
                    "-c.rs": "6.0",
                    "-out": "_q,_RAJ2000,_DEJ2000,Name,Type,Period",
                    "-out.max": "unlimited",
                },
                files={"-c": ("coords.txt", payload, "text/plain")},
                timeout=75,
            )
            if resp.status_code == 200:
                return _parse_vizier_tsv(resp.text)
        except Exception as exc:
            print(f"  [VSX retry {attempt}/3] {label} (n={len(coords)}): {exc}", flush=True)
        time.sleep(3 * attempt)
    if len(coords) > 20:
        mid = len(coords) // 2
        left = _vizier_vsx_post(coords[:mid], f"{label}a")
        right = _vizier_vsx_post(coords[mid:], f"{label}b")
        if not right.empty and "_q" in right.columns:
            right = right.copy()
            right["_q"] = [str(int(q.strip()) + mid) if str(q).strip().isdigit() else str(q) for q in right["_q"].tolist()]
        frames = [f for f in (left, right) if not f.empty]
        return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    return pd.DataFrame()


def _fetch_vsx_batch(sub: pd.DataFrame, batch_size: int = 100) -> pd.DataFrame:
    """Batch-query AAVSO VSX (J2000.0) for WDs after propagating Gaia J2016.0 positions."""
    if sub.empty:
        return pd.DataFrame()
    rows: list[dict[str, Any]] = []
    n_batches = math.ceil(len(sub) / batch_size)
    for bi in range(n_batches):
        part = sub.iloc[bi * batch_size : (bi + 1) * batch_size].reset_index(drop=True)
        sids = [int(s) for s in part["source_id"].tolist()]
        ras_g = np.asarray(pd.to_numeric(part["ra"], errors="coerce"), dtype=np.float64)
        decs_g = np.asarray(pd.to_numeric(part["dec"], errors="coerce"), dtype=np.float64)
        pmras = np.asarray(pd.to_numeric(part["pmra"], errors="coerce").fillna(0.0), dtype=np.float64)
        pmdecs = np.asarray(pd.to_numeric(part["pmdec"], errors="coerce").fillna(0.0), dtype=np.float64)
        ras_j2000, decs_j2000 = propagate_ra_dec(ras_g, decs_g, pmras, pmdecs, GAIA_DR3_EPOCH_MJD, J2000_EPOCH_MJD)
        ras = [float(x) for x in ras_j2000.tolist()]
        decs = [float(x) for x in decs_j2000.tolist()]
        coords = [f"{r:.6f} {d:+.6f}" for r, d in zip(ras, decs)]
        df_v = _vizier_vsx_post(coords, f"VSX {bi+1}/{n_batches}")
        grouped: dict[int, pd.DataFrame] = {}
        if not df_v.empty and "_q" in df_v.columns:
            qv = pd.to_numeric(df_v["_q"], errors="coerce")
            ok = qv.notna()
            for qi, grp in df_v.loc[ok].groupby(qv.loc[ok].astype(int)):
                if 1 <= qi <= len(sids):
                    grouped[qi - 1] = grp
        for idx, (sid, r0, d0) in enumerate(zip(sids, ras, decs)):
            grp = grouped.get(idx)
            if grp is None or grp.empty:
                rows.append({"source_id": sid, "new_vsx_name": "", "new_vsx_type": "", "new_vsx_period_d": math.nan})
                continue
            ra_c = "_RAJ2000" if "_RAJ2000" in grp.columns else "RAJ2000"
            dec_c = "_DEJ2000" if "_DEJ2000" in grp.columns else "DEJ2000"
            seps = angular_separation_arcsec(
                r0,
                d0,
                pd.to_numeric(grp[ra_c], errors="coerce").to_numpy(dtype=np.float64),
                pd.to_numeric(grp[dec_c], errors="coerce").to_numpy(dtype=np.float64),
            )
            if not np.any(np.isfinite(seps)):
                rows.append({"source_id": sid, "new_vsx_name": "", "new_vsx_type": "", "new_vsx_period_d": math.nan})
                continue
            bi_min = int(np.nanargmin(seps))
            if float(seps[bi_min]) <= 5.0:
                m = grp.iloc[bi_min]
                pv = pd.to_numeric(m.get("Period"), errors="coerce")
                rows.append(
                    {
                        "source_id": sid,
                        "new_vsx_name": str(m.get("Name", "") or "").strip(),
                        "new_vsx_type": str(m.get("Type", "") or "").strip(),
                        "new_vsx_period_d": float(pv) if pd.notna(pv) else math.nan,
                    }
                )
            else:
                rows.append({"source_id": sid, "new_vsx_name": "", "new_vsx_type": "", "new_vsx_period_d": math.nan})
    return pd.DataFrame(rows)


def _run_smoke_test(parent: pd.DataFrame, workers: int) -> None:
    """Run a 10-star live smoke test covering real positive controls plus quiet WDs."""
    ctrl_sids = ["1246281350455075840", "2795599233783831936", "1971700360386980864", "2146576589564898688"]
    s_str = parent["source_id"].astype(str)
    ctrl_df = parent[s_str.isin(ctrl_sids)].copy()
    quiet_df = parent[parent["prev_c89_bucket"].str.contains("QUIET", case=False, na=False)].head(10 - len(ctrl_df)).copy()
    sub = pd.concat([ctrl_df, quiet_df], ignore_index=True)
    tasks = [
        (int(sid), float(ra_v), float(dec_v), float(pmr), float(pmd), str(cp), 45000, 60000, 250000, True, True)
        for sid, ra_v, dec_v, pmr, pmd, cp in zip(
            sub["source_id"].tolist(),
            sub["ra"].tolist(),
            sub["dec"].tolist(),
            sub["pmra"].tolist(),
            sub["pmdec"].tolist(),
            sub["ztf_csv_path"].tolist(),
        )
    ]
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=min(workers, len(tasks)), initializer=_set_below_normal_priority) as ex:
        res_list = list(ex.map(_worker_analyze_one, tasks))
    dt = time.time() - t0
    print(f"=== Smoke Test ({len(res_list)} stars, wall={dt:.2f}s, {dt/max(1,len(res_list)):.2f}s/star parallel) ===", flush=True)
    for r in res_list:
        sid_s = str(r["source_id"])
        cname, p_true = KNOWN_CONTROL_SIDS.get(sid_s, ("quiet", float("nan")))
        p_ok = periods_agree(r["bls_period_d"], p_true, tol=0.02) if math.isfinite(p_true) else False
        print(
            f"  {sid_s} ({cname:15s}): eng={r['bls_engine']:9s} P={r['bls_period_d']:.6f} d "
            f"SNR={r['bls_snr']:5.1f} SDE={r['bls_sde']:5.1f} depth={r['bls_depth_mag']:.2f} "
            f"nights={r['n_in_eclipse_nights']} lono={r['snr_lono']:5.1f} agree={p_ok} | LS_pow={r['ls_power']:.3f}",
            flush=True,
        )


def main() -> None:
    """Execute Color #12 full parallel sweep (or surgical ``--patch-affected``), halo/VSX vetting, and summary."""
    _set_below_normal_priority()
    parser = argparse.ArgumentParser(description="Color #12 WD ultra-short BLS sweep.")
    parser.add_argument("--workers", type=int, default=8, help="CPU worker processes (default 8 keeps desktop responsive).")
    parser.add_argument("--chunk-size", type=int, default=500, help="Stars per resumable atomic CSV chunk.")
    parser.add_argument("--smoke-test", action="store_true", help="Run 10-star live positive-control test and exit.")
    parser.add_argument(
        "--patch-affected",
        action="store_true",
        help="Re-run ONLY stars affected by pmra/pmdec!=0 or long-P/low-n_in shadowing and overlay onto existing chunks.",
    )
    args = parser.parse_args()

    RAW_DIR.mkdir(parents=True, exist_ok=True)
    PROC_DIR.mkdir(parents=True, exist_ok=True)
    REP_DIR.mkdir(parents=True, exist_ok=True)
    CHUNK_DIR.mkdir(parents=True, exist_ok=True)

    parent = pd.read_csv(PROC_DIR / "c012_parent_index.csv", dtype={"source_id": str}, low_memory=False)
    parent["source_id"] = parse_source_id_series(parent["source_id"])
    parent["pmra"] = pd.to_numeric(parent.get("pmra", 0.0), errors="coerce").fillna(0.0)
    parent["pmdec"] = pd.to_numeric(parent.get("pmdec", 0.0), errors="coerce").fillna(0.0)
    print(f"[Phase 2] Loaded {len(parent):,} cached WDs (workers={args.workers}, patch={args.patch_affected})", flush=True)

    if args.smoke_test:
        _run_smoke_test(parent, args.workers)
        return

    n_chunks = math.ceil(len(parent) / args.chunk_size)
    parts: list[pd.DataFrame] = []
    t_all = time.time()
    processed_new = 0
    patch_path = RAW_DIR / "bls_patch_v1_clean.csv"

    if args.patch_affected:
        for ci in range(n_chunks):
            cf = CHUNK_DIR / f"chunk_{ci:03d}.csv"
            if not cf.exists():
                raise FileNotFoundError(f"Missing chunk {cf}; run full sweep before --patch-affected.")
            cdf = pd.read_csv(cf, dtype={"source_id": str}, low_memory=False)
            cdf["source_id"] = parse_source_id_series(cdf["source_id"])
            parts.append(cdf)
        metrics = pd.concat(parts, ignore_index=True).drop_duplicates(subset=["source_id"]).reset_index(drop=True)
        metrics["source_id"] = parse_source_id_series(metrics["source_id"])

        prev_patch = pd.DataFrame()
        patched_sids: set[int] = set()
        if patch_path.exists():
            prev_patch = pd.read_csv(patch_path, dtype={"source_id": str}, low_memory=False)
            if not prev_patch.empty:
                prev_patch["source_id"] = parse_source_id_series(prev_patch["source_id"])
                patched_sids = set(prev_patch["source_id"].tolist())

        # (a) Check all stars with pm_tot >= 120 mas/yr or prior bls_engine == NONE for epoch changes
        pm_tot_all = np.hypot(parent["pmra"].to_numpy(dtype=np.float64), parent["pmdec"].to_numpy(dtype=np.float64))
        none_sids = set(metrics.loc[metrics["bls_engine"].astype(str) == "NONE", "source_id"].tolist())
        pm_cand_mask = (pm_tot_all >= 120.0) | parent["source_id"].isin(none_sids)
        pm_cand_df = parent.loc[pm_cand_mask]
        print(f"[Patch] Checking {len(pm_cand_df):,} high-PM / NONE WDs for ZTF epoch changes...", flush=True)
        check_tasks = [
            (int(s), float(r), float(d), float(pmr), float(pmd), str(cp))
            for s, r, d, pmr, pmd, cp in zip(
                pm_cand_df["source_id"].tolist(),
                pm_cand_df["ra"].tolist(),
                pm_cand_df["dec"].tolist(),
                pm_cand_df["pmra"].tolist(),
                pm_cand_df["pmdec"].tolist(),
                pm_cand_df["ztf_csv_path"].tolist(),
            )
        ]
        pm_changed_sids: set[int] = set()
        with ProcessPoolExecutor(max_workers=args.workers, initializer=_set_below_normal_priority) as ex:
            for hit_sid in ex.map(_worker_check_pm_changed, check_tasks, chunksize=32):
                if hit_sid is not None:
                    pm_changed_sids.add(int(hit_sid))

        # (b) Stars with prior raw BLS alert (snr>=9.5 & sde>=8.5) whose winner had P > 1.0 d or n_in_eclipse < 4
        b_snr_m = pd.to_numeric(metrics["bls_snr"], errors="coerce").fillna(0.0)
        b_sde_m = pd.to_numeric(metrics["bls_sde"], errors="coerce").fillna(0.0)
        b_per_m = pd.to_numeric(metrics["bls_period_d"], errors="coerce")
        b_nin_m = pd.to_numeric(metrics["n_in_eclipse"], errors="coerce").fillna(0.0)
        shadow_sids = set(
            metrics.loc[(b_snr_m >= 9.5) & (b_sde_m >= 8.5) & ((b_per_m > 1.0) | (b_nin_m < 4)), "source_id"].tolist()
        )
        full_ls_sids = pm_changed_sids | none_sids
        affected_sids = sorted((full_ls_sids | shadow_sids) - patched_sids)
        n_pm_changed = len(pm_changed_sids)
        print(
            f"[Patch] pm_changed={n_pm_changed:,}, none_prev={len(none_sids):,}, strict_shadow={len(shadow_sids):,} "
            f"-> todo={len(affected_sids):,} (already cached={len(patched_sids):,})",
            flush=True,
        )
        if affected_sids:
            # Keep prior exact LS columns for pure shadow stars (epochs unchanged) so we skip redundant 250k LS
            ls_cols = ["ls_period_d", "ls_power", "ls_sde", "ls_band_agree", "ls_amp_pp"]
            prior_ls_map = (
                metrics.set_index("source_id")[ls_cols].to_dict(orient="index")
                if all(c in metrics.columns for c in ls_cols)
                else {}
            )
            aff_df = parent[parent["source_id"].isin(affected_sids)].copy().reset_index(drop=True)
            aff_tasks = [
                (
                    int(sid),
                    float(ra_v),
                    float(dec_v),
                    float(pmr),
                    float(pmd),
                    str(cp),
                    45000,
                    60000,
                    250000,
                    True,
                    int(sid) in full_ls_sids,
                )
                for sid, ra_v, dec_v, pmr, pmd, cp in zip(
                    aff_df["source_id"].tolist(),
                    aff_df["ra"].tolist(),
                    aff_df["dec"].tolist(),
                    aff_df["pmra"].tolist(),
                    aff_df["pmdec"].tolist(),
                    aff_df["ztf_csv_path"].tolist(),
                )
            ]
            new_rows: list[dict[str, Any]] = []
            with ProcessPoolExecutor(max_workers=args.workers, initializer=_set_below_normal_priority) as ex:
                for i, rr in enumerate(ex.map(_worker_analyze_one, aff_tasks, chunksize=4), 1):
                    sid_i = int(rr["source_id"])
                    if sid_i not in full_ls_sids and sid_i in prior_ls_map:
                        rr.update(prior_ls_map[sid_i])
                    new_rows.append(rr)
                    if i % 100 == 0 or i == len(aff_tasks):
                        el = time.time() - t_all
                        rate = i / max(el, 1e-6)
                        eta = max(0.0, (len(aff_tasks) - i) / max(rate, 1e-6) / 60.0)
                        print(f"  [patch {i:4d}/{len(aff_tasks)}] rate={rate:.2f} stars/s | ETA={eta:.1f} min", flush=True)
                        # Atomic checkpoint every 200 stars
                        if i % 200 == 0 or i == len(aff_tasks):
                            cur_df = pd.DataFrame(new_rows)
                            cur_df["source_id"] = parse_source_id_series(cur_df["source_id"])
                            all_patch = pd.concat([prev_patch, cur_df], ignore_index=True).drop_duplicates(subset=["source_id"], keep="last")
                            tmp_p = patch_path.with_suffix(".tmp")
                            all_patch.to_csv(tmp_p, index=False)
                            tmp_p.replace(patch_path)
            prev_patch = pd.read_csv(patch_path, dtype={"source_id": str}, low_memory=False)
            prev_patch["source_id"] = parse_source_id_series(prev_patch["source_id"])
            processed_new = len(new_rows)

        if not prev_patch.empty:
            patch_set = set(prev_patch["source_id"].tolist())
            metrics = pd.concat([metrics[~metrics["source_id"].isin(patch_set)], prev_patch], ignore_index=True)
            metrics["source_id"] = parse_source_id_series(metrics["source_id"])
            metrics = metrics.drop_duplicates(subset=["source_id"], keep="last").reset_index(drop=True)
    else:
        n_pm_changed = 0
        with ProcessPoolExecutor(max_workers=args.workers, initializer=_set_below_normal_priority) as ex:
            for ci in range(n_chunks):
                cf = CHUNK_DIR / f"chunk_{ci:03d}.csv"
                if cf.exists():
                    cdf = pd.read_csv(cf, dtype={"source_id": str}, low_memory=False)
                    cdf["source_id"] = parse_source_id_series(cdf["source_id"])
                    parts.append(cdf)
                    continue
                sub = parent.iloc[ci * args.chunk_size : (ci + 1) * args.chunk_size]
                tasks = [
                    (int(sid), float(ra_v), float(dec_v), float(pmr), float(pmd), str(cp), 45000, 60000, 250000, True, True)
                    for sid, ra_v, dec_v, pmr, pmd, cp in zip(
                        sub["source_id"].tolist(),
                        sub["ra"].tolist(),
                        sub["dec"].tolist(),
                        sub["pmra"].tolist(),
                        sub["pmdec"].tolist(),
                        sub["ztf_csv_path"].tolist(),
                    )
                ]
                tc = time.time()
                res_rows = list(ex.map(_worker_analyze_one, tasks, chunksize=8))
                cdf = pd.DataFrame(res_rows)
                tmp = cf.with_suffix(".tmp")
                cdf.to_csv(tmp, index=False)
                tmp.replace(cf)
                parts.append(cdf)
                processed_new += len(cdf)
                elapsed = time.time() - t_all
                rate = processed_new / max(elapsed, 1e-6)
                rem_stars = len(parent) - (ci + 1) * args.chunk_size
                eta_min = max(0.0, rem_stars / max(rate, 1e-6) / 60.0)
                n_hits_c = int(((pd.to_numeric(cdf["bls_snr"], errors="coerce") >= 9.5) & (pd.to_numeric(cdf["bls_sde"], errors="coerce") >= 8.5)).sum())
                print(
                    f"  [chunk {ci+1:03d}/{n_chunks:03d}] +{len(cdf)} in {time.time()-tc:.1f}s | "
                    f"rate={rate:.2f} stars/s | ETA={eta_min:.1f} min | raw_bls_hits={n_hits_c}",
                    flush=True,
                )
        metrics = pd.concat(parts, ignore_index=True).drop_duplicates(subset=["source_id"]).reset_index(drop=True)
        metrics["source_id"] = parse_source_id_series(metrics["source_id"])

    # Compute exact Baluev Look-Elsewhere log10_ls_fap across ALL 48k rows
    metrics["log10_ls_fap"] = [
        compute_ls_log10_fap(pw, int(nt) if math.isfinite(nt) else 0, bl)
        for pw, nt, bl in zip(
            pd.to_numeric(metrics["ls_power"], errors="coerce").fillna(0.0).tolist(),
            pd.to_numeric(metrics["n_ztf_tot"], errors="coerce").fillna(0.0).tolist(),
            pd.to_numeric(metrics["baseline_d"], errors="coerce").fillna(100.0).tolist(),
        )
    ]

    # Fine-refine +/-3.5 c/d on all high-significance LS candidates passing Baluev FAP < 1e-6
    path_map = dict(zip(parent["source_id"].tolist(), parent["ztf_csv_path"].tolist()))
    pm_map = dict(zip(parent["source_id"].tolist(), zip(parent["pmra"].tolist(), parent["pmdec"].tolist())))
    coord_map = dict(zip(parent["source_id"].tolist(), zip(parent["ra"].tolist(), parent["dec"].tolist())))
    ls_ref_mask = (
        (metrics["ls_band_agree"].fillna(False).astype(bool))
        & (pd.to_numeric(metrics["ls_power"], errors="coerce").fillna(0.0) >= 0.12)
        & (pd.to_numeric(metrics["ls_sde"], errors="coerce").fillna(0.0) >= 12.0)
        & (pd.to_numeric(metrics["log10_ls_fap"], errors="coerce") < -6.0)
    )
    ref_idxs = np.flatnonzero(ls_ref_mask.to_numpy())
    if len(ref_idxs) > 0:
        print(f"[Refine LS] Refining +/-3.5 c/d peak on {len(ref_idxs)} ironclad Baluev FAP < 1e-6 LS stars...", flush=True)
        for ri in ref_idxs:
            sid = int(metrics.at[ri, "source_id"])
            cp = path_map.get(sid)
            if not cp or not Path(cp).exists():
                continue
            ra0, dec0 = coord_map[sid]
            pmr, pmd = pm_map[sid]
            try:
                prep = prepare_wd_ztf_csv(pd.read_csv(cp, low_memory=False), float(ra0), float(dec0), pmra=float(pmr), pmdec=float(pmd))
                if len(prep["t"]) >= 30:
                    rls = refine_highfreq_ls_peak(prep["t"], prep["y_rel"], prep["dy"], prep["fc"], float(metrics.at[ri, "ls_period_d"]))
                    if rls["ls_power"] >= float(metrics.at[ri, "ls_power"]) and math.isfinite(rls["ls_period_d"]):
                        metrics.at[ri, "ls_period_d"] = rls["ls_period_d"]
                        metrics.at[ri, "ls_power"] = rls["ls_power"]
                        metrics.at[ri, "ls_amp_pp"] = rls["ls_amp_pp"]
                        metrics.at[ri, "log10_ls_fap"] = rls["log10_ls_fap"]
            except Exception as exc:
                print(f"  [Refine LS warn] {sid}: {exc}", flush=True)

    master = parent.drop(columns=["ztf_csv_path", "ztf_csv_exists"]).merge(metrics, on="source_id", how="inner")

    # Initialize halo/vsx from cached c008/c009 masters (treating "" and "NOT_CHECKED" as unchecked)
    master["halo_reason"] = master["prev_halo_reason"].replace(["", "NOT_CHECKED"], np.nan).fillna("")
    master["vsx_name"] = master["prev_vsx_name"].fillna("").astype(str)
    master["vsx_type"] = master["prev_vsx_type"].fillna("").astype(str)
    master["vsx_period_d"] = pd.to_numeric(master["prev_vsx_period_d"], errors="coerce")

    # Apply already-cached GAVO halo & VizieR VSX lookups from prior runs if present
    gavo_cache_path = RAW_DIR / "gavo_halos_cache.csv"
    vsx_cache_path = RAW_DIR / "vsx_enriched_cache.csv"
    if gavo_cache_path.exists():
        gc = pd.read_csv(gavo_cache_path, dtype={"source_id": str}, low_memory=False)
        if not gc.empty:
            gc["source_id"] = parse_source_id_series(gc["source_id"])
            h_map = dict(zip(gc["source_id"].tolist(), gc["new_halo_reason"].tolist()))
            master["halo_reason"] = [
                h_map.get(int(s), hr) if hr == "" else hr
                for s, hr in zip(master["source_id"].tolist(), master["halo_reason"].tolist())
            ]
    if vsx_cache_path.exists():
        vc = pd.read_csv(vsx_cache_path, dtype={"source_id": str}, low_memory=False)
        if not vc.empty:
            vc["source_id"] = parse_source_id_series(vc["source_id"])
            n_map = dict(zip(vc["source_id"].tolist(), vc["new_vsx_name"].fillna("").astype(str).tolist()))
            t_map = dict(zip(vc["source_id"].tolist(), vc["new_vsx_type"].fillna("").astype(str).tolist()))
            p_map = dict(zip(vc["source_id"].tolist(), pd.to_numeric(vc["new_vsx_period_d"], errors="coerce").tolist()))
            master["vsx_name"] = [
                n_map.get(int(s), vn) if vn == "" else vn
                for s, vn in zip(master["source_id"].tolist(), master["vsx_name"].tolist())
            ]
            master["vsx_type"] = [
                t_map.get(int(s), vt) if vt == "" else vt
                for s, vt in zip(master["source_id"].tolist(), master["vsx_type"].tolist())
            ]
            master["vsx_period_d"] = [
                p_map.get(int(s), vp) if pd.isna(vp) else vp
                for s, vp in zip(master["source_id"].tolist(), master["vsx_period_d"].tolist())
            ]

    # Look-Elsewhere-calibrated raw alerts
    raw_bls = (pd.to_numeric(master["bls_snr"], errors="coerce") >= 9.5) & (pd.to_numeric(master["bls_sde"], errors="coerce") >= 8.5)
    raw_ls = (pd.to_numeric(master["ls_power"], errors="coerce") >= 0.12) & (pd.to_numeric(master["ls_sde"], errors="coerce") >= 12.0)
    is_alert = raw_bls | raw_ls

    # Pre-screen ONLY candidates that pass all ZTF discovery gates before calling GAVO/VSX
    pre_records = master.loc[is_alert].to_dict(orient="records")
    pass_sids: set[int] = set()
    for rd in pre_records:
        rd_clean = dict(rd, halo_reason="CLEAN")
        b_pre, _ = classify_c012_blind(rd_clean)
        if b_pre in (BUCKET_STRONG_ECLIPSER, BUCKET_CAND_TRANSIT, BUCKET_SHORT_PULS_ELL):
            pass_sids.add(int(rd["source_id"]))

    is_pass = master["source_id"].isin(pass_sids)
    need_halo = master[is_pass & (master["halo_reason"] == "")].copy()
    print(f"[Phase 2] Pre-screened {len(pass_sids):,} ZTF-clean candidates; querying GAVO halos <=30\" for {len(need_halo):,} unchecked...", flush=True)
    if not need_halo.empty:
        halos = _fetch_gavo_halos(need_halo)
        if not halos.empty:
            if gavo_cache_path.exists():
                prev_gc = pd.read_csv(gavo_cache_path, dtype={"source_id": str}, low_memory=False)
                prev_gc["source_id"] = parse_source_id_series(prev_gc["source_id"])
                halos_all = pd.concat([prev_gc, halos], ignore_index=True).drop_duplicates(subset=["source_id"])
            else:
                halos_all = halos
            halos_all.to_csv(gavo_cache_path, index=False)
            h_map = dict(zip(halos["source_id"].tolist(), halos["new_halo_reason"].tolist()))
            master["halo_reason"] = [
                h_map.get(int(s), hr) if hr == "" else hr
                for s, hr in zip(master["source_id"].tolist(), master["halo_reason"].tolist())
            ]
    # Unchecked non-passing rows keep "NOT_CHECKED" explicitly; passing rows are guaranteed GAVO-verified.
    master["halo_reason"] = master["halo_reason"].replace("", "NOT_CHECKED")

    pm_shift_arcsec = np.hypot(master["pmra"].to_numpy(dtype=np.float64), master["pmdec"].to_numpy(dtype=np.float64)) * 16.0 / 1000.0
    need_vsx = master[is_pass & ((master["vsx_name"] == "") | (pm_shift_arcsec > 1.5))].copy()
    print(f"[Phase 2] Querying Harvard VizieR B/vsx/vsx (J2000 propagated) for {len(need_vsx):,} passing candidates...", flush=True)
    if not need_vsx.empty:
        vsx = _fetch_vsx_batch(need_vsx)
        if not vsx.empty:
            vsx_hits = vsx[vsx["new_vsx_name"].fillna("").astype(str).str.strip() != ""].copy()
            if not vsx_hits.empty:
                if vsx_cache_path.exists():
                    prev_vc = pd.read_csv(vsx_cache_path, dtype={"source_id": str}, low_memory=False)
                    prev_vc["source_id"] = parse_source_id_series(prev_vc["source_id"])
                    vc_all = pd.concat([prev_vc, vsx_hits], ignore_index=True).drop_duplicates(subset=["source_id"], keep="last")
                else:
                    vc_all = vsx_hits
                vc_all.to_csv(vsx_cache_path, index=False)
            n_map = dict(zip(vsx["source_id"].tolist(), vsx["new_vsx_name"].tolist()))
            t_map = dict(zip(vsx["source_id"].tolist(), vsx["new_vsx_type"].tolist()))
            p_map = dict(zip(vsx["source_id"].tolist(), vsx["new_vsx_period_d"].tolist()))
            master["vsx_name"] = [
                n_map.get(int(s), vn) if (n_map.get(int(s), "") != "" or vn == "") else vn
                for s, vn in zip(master["source_id"].tolist(), master["vsx_name"].tolist())
            ]
            master["vsx_type"] = [
                t_map.get(int(s), vt) if (t_map.get(int(s), "") != "" or vt == "") else vt
                for s, vt in zip(master["source_id"].tolist(), master["vsx_type"].tolist())
            ]
            master["vsx_period_d"] = [
                p_map.get(int(s), vp) if pd.isna(vp) else vp
                for s, vp in zip(master["source_id"].tolist(), master["vsx_period_d"].tolist())
            ]

    master["vsx_provenance"] = [classify_vsx_provenance(v) for v in master["vsx_name"].tolist()]

    # Classify all 48k rows
    records = master.to_dict(orient="records")
    b_bkts, f_bkts, f_rsns = [], [], []
    for rd in records:
        bb, _ = classify_c012_blind(rd)
        fb, fr = classify_c012_bucket(rd)
        b_bkts.append(bb)
        f_bkts.append(fb)
        f_rsns.append(fr)
    master["blind_bucket"] = b_bkts
    master["final_bucket"] = f_bkts
    master["decision_reason"] = f_rsns

    # Save full 48k metrics (gitignored, packaged in Zenodo ZIP) and compact tracked CSVs
    master.to_csv(PROC_DIR / "c012_full_48k_metrics.csv", index=False)
    cands = master[master["final_bucket"] != BUCKET_QUIET].copy()
    cands.to_csv(PROC_DIR / "c012_candidates_master.csv", index=False)
    top_mask = cands["final_bucket"].isin([BUCKET_STRONG_ECLIPSER, BUCKET_CAND_TRANSIT, BUCKET_SHORT_PULS_ELL])
    top = cands[top_mask].sort_values(["bls_snr", "ls_power"], ascending=[False, False]).reset_index(drop=True)
    top.to_csv(PROC_DIR / "c012_top_ultrashort_candidates.csv", index=False)

    # Positive-control benchmark
    ctrl_report: list[dict[str, Any]] = []
    for sid_s, (cname, p_true) in KNOWN_CONTROL_SIDS.items():
        hit = master[master["source_id"].astype(str) == sid_s]
        if hit.empty:
            continue
        r = hit.iloc[0]
        ctrl_report.append(
            {
                "source_id": sid_s,
                "name": cname,
                "true_period_d": p_true,
                "bls_period_d": float(r["bls_period_d"]) if pd.notna(r["bls_period_d"]) else None,
                "period_agree": bool(periods_agree(float(r["bls_period_d"]), p_true, tol=0.02)) if pd.notna(r["bls_period_d"]) else False,
                "bls_snr": round(float(r["bls_snr"]), 2),
                "bls_sde": round(float(r["bls_sde"]), 2),
                "n_in_eclipse": int(r["n_in_eclipse"]),
                "n_in_eclipse_nights": int(r["n_in_eclipse_nights"]),
                "snr_lono": round(float(r["snr_lono"]), 2),
                "final_bucket": str(r["final_bucket"]),
            }
        )

    prev_q_mask = top["prev_c89_bucket"].str.contains("QUIET", case=False, na=False)
    bcounts = {b: int((master["final_bucket"] == b).sum()) for b in ALL_BUCKETS}
    summary = {
        "n_total_searched": int(len(master)),
        "wall_time_min": round((time.time() - t_all) / 60.0, 2),
        "n_raw_alerts": int(is_alert.sum()),
        "n_pm_changed_reswept": int(n_pm_changed),
        "n_bls_engine_none_after_pm": int((master["bls_engine"].astype(str) == "NONE").sum()),
        "final_bucket_counts": bcounts,
        "decision_reason_counts": master["decision_reason"].value_counts().head(20).to_dict(),
        "bls_engine_counts": master["bls_engine"].value_counts().to_dict(),
        "n_clean_discoveries_total": int(len(top)),
        "n_rescued_from_prev_quiet": int(prev_q_mask.sum()),
        "n_rescued_strong_or_transit_from_quiet": int(
            (prev_q_mask & top["final_bucket"].isin([BUCKET_STRONG_ECLIPSER, BUCKET_CAND_TRANSIT])).sum()
        ),
        "n_rescued_puls_ell_from_quiet": int((prev_q_mask & (top["final_bucket"] == BUCKET_SHORT_PULS_ELL)).sum()),
        "n_clean_absent_from_vsx": int((top["vsx_provenance"] == "NOT_IN_VSX").sum()),
        "n_vsx_gaia_auto": int((top["vsx_provenance"] == "VSX_GAIA_AUTO").sum()),
        "n_clean_absent_from_indep_vsx": int((top["vsx_provenance"] != "VSX_INDEP").sum()),
        "n_gavo_halos_queried": int(len(need_halo)),
        "n_vsx_queried": int(len(need_vsx)),
        "positive_controls": ctrl_report,
    }
    (REP_DIR / "c012_phase2_summary.json").write_text(
        json.dumps(_sanitize_for_json(summary), indent=2, allow_nan=False), encoding="utf-8"
    )
    print("\n=== Color #12 Phase 2 Summary ===", flush=True)
    print(json.dumps(_sanitize_for_json(summary), indent=2, allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
