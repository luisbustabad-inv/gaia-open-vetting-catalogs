"""Color #5 (Phase 1): Independent Multi-Survey Vetting of High-Galactic-Latitude
(|b| > 35 deg, dec > -28 deg) Gaia DR3 Machine-Learning YSO Candidates (N = 533).

How to adapt this script:
- Edit the ADQL `WHERE` clause in `step1_fetch_gaia_and_controls()` to adjust Galactic latitude (`ABS(g.b) > 35.0`),
  declination (`g.dec > -28.0`), or classifier label (`v.best_class_name = 'YSO'`).
- Use `--force` only when intentionally rebuilding local caches in `data/raw/`.

Steps (idempotent & resumable unless --force is passed):
  1. Fetch all 533 Gaia DR3 ML YSO candidates + 15 faint Upper Sco real disk controls.
  2. Fetch close Gaia DR3 neighbors (<= 10") for all 548 targets.
  3. Cross-match against AAVSO VSX (B/vsx/vsx via Harvard VizieR).
  4. Cross-match against AllWISE (II/328/allwise via Harvard VizieR).
  5. Download/extract DESI Legacy Survey DR10-South + DR9-North Tractor brick cones
     from NERSC (15" cones, atomic per-brick CSV cache, never storing raw FITS).
  6. Run deterministic Phase 1 classification into 5 mutually exclusive buckets and
     save processed CSVs + phase1_summary.json.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import io
import json
from pathlib import Path
import shutil
import sys
import time
from typing import Callable

from astropy.io import fits
import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from color5_highlat_yso_vetting.src.yso_vetting_math import (
    ALL_P1_BUCKETS,
    BUCKET_DISK_YSO,
    GAIA_DR3_EPOCH_MJD,
    angular_separation_arcsec,
    classify_highlat_yso_phase1,
    compute_ir_disk_excess,
    delta_mg_from_ms,
    gaia_abs_mag_g,
    nanomaggy_to_ab_mag,
    nanomaggy_to_vega_mag,
    propagate_ra_dec,
    riello_c_star,
    tangential_velocity_km_s,
)

C5_DIR = Path(__file__).resolve().parents[1]
RAW_DIR = C5_DIR / "data" / "raw"
PROC_DIR = C5_DIR / "data" / "processed"
VSX_CACHE_DIR = RAW_DIR / "vsx_cache"
AW_CACHE_DIR = RAW_DIR / "allwise_cache"
LS_CACHE_DIR = RAW_DIR / "ls_bricks_cache"

C4_BRICKS_COPY = ROOT / "color4_debris_disk_vetting" / "data" / "raw" / "survey-bricks.fits.gz"

ESA_GAIA_TAP_URL = "https://gea.esac.esa.int/tap-server/tap/sync"
VIZIER_URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
NERSC_BASE = "https://portal.nersc.gov/cfs/cosmo/data/legacysurvey"
SURVEY_BRICKS_URL = f"{NERSC_BASE}/dr9/survey-bricks.fits.gz"

CONE_RADIUS_GAIA_ARCSEC = 10.0
CONE_RADIUS_LS_ARCSEC = 15.0

TRACTOR_COLS = [
    "brickname", "objid", "brick_primary", "type", "ra", "dec", "ref_cat", "ref_id",
    "pmra", "pmdec", "shape_r", "sersic", "maskbits", "wisemask_w1", "wisemask_w2",
    "flux_g", "flux_ivar_g", "flux_r", "flux_ivar_r", "flux_z", "flux_ivar_z",
    "flux_w1", "flux_ivar_w1", "flux_w2", "flux_ivar_w2",
    "flux_w3", "flux_ivar_w3", "flux_w4", "flux_ivar_w4",
    "fracflux_w1", "fracflux_w2", "fracflux_w3", "fracflux_w4",
    "rchisq_w1", "rchisq_w2", "rchisq_w3", "rchisq_w4",
]

GAIA_NB_COLS = "source_id, ra, dec, phot_g_mean_mag, bp_rp, parallax, parallax_over_error"


def _retry(fn: Callable[[], object], label: str, max_tries: int = 5, base_delay: float = 2.5) -> object:
    """Execute fn() with exponential backoff retries on transient network or service errors."""
    last_err: Exception | None = None
    for attempt in range(1, max_tries + 1):
        try:
            return fn()
        except Exception as exc:
            last_err = exc
            if attempt == max_tries:
                break
            wait = min(base_delay * (2 ** (attempt - 1)), 30.0)
            print(f"  [retry {attempt}/{max_tries}] {label}: {type(exc).__name__}: {exc}; sleeping {wait:.1f}s")
            time.sleep(wait)
    raise RuntimeError(f"{label} failed after {max_tries} attempts: {last_err}") from last_err


def _run_gaia_adql(adql: str, label: str, timeout: int = 90) -> pd.DataFrame:
    """Execute a synchronous ADQL query against ESA Gaia TAP with retry protection."""
    def _post() -> pd.DataFrame:
        """Perform a single HTTP POST query to ESA Gaia TAP and validate CSV output."""
        r = requests.post(
            ESA_GAIA_TAP_URL,
            data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
            timeout=timeout,
        )
        r.raise_for_status()
        txt = r.text
        if txt.lstrip().startswith("<"):
            raise RuntimeError(f"ESA Gaia TAP error: {txt[:300]}")
        if not txt.strip():
            raise RuntimeError("Empty response from ESA Gaia TAP")
        return pd.read_csv(io.StringIO(txt), dtype={"source_id": "Int64"})

    df = _retry(_post, label, max_tries=5, base_delay=3.0)
    assert isinstance(df, pd.DataFrame)
    return df


def _parse_vizier_tsv(text: str) -> pd.DataFrame:
    """Parse a VizieR asu-tsv response (stripping `#` comments, unit row, and dash separator)."""
    lines = [l for l in text.splitlines() if l and not l.startswith("#")]
    if len(lines) < 3:
        return pd.DataFrame()
    hdr = lines[0].split("\t")
    ncols = len(hdr)
    rows = [l.split("\t") for l in lines[3:]]
    rows = [r + [""] * (ncols - len(r)) if len(r) < ncols else r[:ncols] for r in rows]
    return pd.DataFrame(rows, columns=hdr)


def _fetch_vizier_table(source: str, extra_params: dict[str, str] | None = None, timeout: int = 60) -> pd.DataFrame:
    """Download a full VizieR table as a DataFrame via Harvard VizieR with retries."""
    params = {"-source": source, "-out.max": "unlimited", "-out.all": "1"}
    if extra_params:
        params.update(extra_params)

    def _get() -> pd.DataFrame:
        """Perform a single HTTP GET request and parse the TSV payload."""
        r = requests.get(VIZIER_URL, params=params, timeout=timeout)
        r.raise_for_status()
        return _parse_vizier_tsv(r.text)

    df = _retry(_get, f"VizieR {source}", max_tries=5, base_delay=2.0)
    assert isinstance(df, pd.DataFrame)
    return df


def step1_fetch_gaia_and_controls(force: bool = False) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Fetch all 533 high-latitude Gaia DR3 ML YSO candidates and 15 Upper Sco disk controls."""
    yso_path = RAW_DIR / "gaia_highlat_yso_533.csv"
    ctrl_path = RAW_DIR / "controls_usco_yso.csv"

    if yso_path.exists() and not force:
        yso_df = pd.read_csv(yso_path, dtype={"source_id": "Int64"})
        assert len(yso_df) == 533, f"Expected 533 YSO rows, got {len(yso_df)}"
        print(f"[1/6] Using cached Gaia DR3 high-lat YSOs ({len(yso_df)} rows): {yso_path}")
    else:
        print("[1/6] Fetching Gaia DR3 ML YSO candidates (|b| > 35 deg, dec > -28 deg)...")
        adql = """
        SELECT v.source_id, v.best_class_score,
               g.ra, g.dec, g.l, g.b,
               g.parallax, g.parallax_error, g.parallax_over_error,
               g.pmra, g.pmra_error, g.pmdec, g.pmdec_error,
               g.ruwe, g.astrometric_excess_noise, g.astrometric_excess_noise_sig,
               g.ipd_frac_multi_peak, g.non_single_star,
               g.phot_g_mean_mag, g.phot_bp_mean_mag, g.phot_rp_mean_mag,
               g.bp_rp, g.g_rp, g.phot_bp_rp_excess_factor,
               g.in_qso_candidates, g.in_galaxy_candidates,
               s.std_dev_mag_g_fov, s.range_mag_g_fov, s.num_selected_g_fov, s.median_mag_g_fov
        FROM gaiadr3.vari_classifier_result v
        JOIN gaiadr3.gaia_source g ON g.source_id = v.source_id
        LEFT JOIN gaiadr3.vari_summary s ON s.source_id = v.source_id
        WHERE g.phot_variable_flag = 'VARIABLE'
          AND v.best_class_name = 'YSO'
          AND ABS(g.b) > 35.0
          AND g.dec > -28.0
        """.strip()
        yso_df = _run_gaia_adql(adql, "Gaia DR3 high-lat YSOs")
        assert len(yso_df) == 533, f"Expected 533 high-lat YSO rows, got {len(yso_df)}"
        yso_df["source_id"] = yso_df["source_id"].astype("Int64")
        yso_df = yso_df.sort_values("source_id").reset_index(drop=True)
        yso_df.to_csv(yso_path, index=False)
        print(f"  Saved {len(yso_df)} high-lat YSOs -> {yso_path}")

    if ctrl_path.exists() and not force:
        ctrl_df = pd.read_csv(ctrl_path, dtype={"source_id": "Int64"})
        print(f"[1/6] Using cached Upper Sco YSO controls ({len(ctrl_df)} rows): {ctrl_path}")
    else:
        print("[1/6] Fetching 15 faint Upper Sco real M-dwarf YSO disk controls (J/ApJ/758/31/table1)...")
        usco = _fetch_vizier_table("J/ApJ/758/31/table1", extra_params={"-out.add": "_RAJ,_DEJ"})
        for c in ("_RAJ2000", "_DEJ2000", "W1mag", "W2mag", "W3mag"):
            usco[c] = pd.to_numeric(usco[c], errors="coerce")
        usco["SpT_clean"] = usco["SpT"].astype(str).str.strip()
        usco["DType_clean"] = usco["DType"].astype(str).str.strip()
        usco["Name_clean"] = usco["Name"].astype(str).str.strip()
        m_mask = usco["SpT_clean"].str.match(r"^M[2-6](\.|\b)")
        w13 = usco["W1mag"] - usco["W3mag"]
        valid_d = usco["DType_clean"].isin(["full", "evolved", "transitional", "debris/ev trans"])
        cand = usco[m_mask & (usco["W1mag"] >= 11.5) & w13.notna() & (w13 >= 1.5) & valid_d & usco["_RAJ2000"].notna()].copy()
        cand["w1_m_w3"] = cand["W1mag"] - cand["W3mag"]
        prio = {"evolved": 0, "transitional": 1, "debris/ev trans": 2, "full": 3}
        cand["_prio"] = cand["DType_clean"].map(prio).fillna(9)
        cand = cand.sort_values(["_prio", "w1_m_w3"], ascending=[True, False]).head(15).reset_index(drop=True)

        # Match all 15 to Gaia DR3 in one query
        conds = " OR ".join(
            f"1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {float(r['_RAJ2000']):.6f}, {float(r['_DEJ2000']):.6f}, 0.0014))"
            for _, r in cand.iterrows()
        )
        qg = f"""
        SELECT source_id, ra, dec, l, b, parallax, parallax_error, parallax_over_error,
               pmra, pmra_error, pmdec, pmdec_error, ruwe, astrometric_excess_noise,
               astrometric_excess_noise_sig, ipd_frac_multi_peak, non_single_star,
               phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag,
               bp_rp, g_rp, phot_bp_rp_excess_factor,
               in_qso_candidates, in_galaxy_candidates
        FROM gaiadr3.gaia_source
        WHERE {conds}
        """.strip()
        gd = _run_gaia_adql(qg, "Gaia DR3 Upper Sco controls")
        rows = []
        for idx, r in cand.iterrows():
            seps = angular_separation_arcsec(float(r["_RAJ2000"]), float(r["_DEJ2000"]), gd["ra"], gd["dec"])
            bi = int(np.nanargmin(seps))
            bsep = float(seps[bi])
            assert bsep <= 5.0, f"Upper Sco control {r['Name_clean']} Gaia match > 5\" ({bsep:.2f}\")"
            gr = gd.iloc[bi].to_dict()
            gr["target_id"] = f"USCO_{idx+1:02d}"
            gr["name"] = r["Name_clean"]
            gr["spt"] = r["SpT_clean"]
            gr["dtype"] = r["DType_clean"]
            gr["is_control"] = True
            gr["best_class_score"] = np.nan
            gr["std_dev_mag_g_fov"] = np.nan
            gr["range_mag_g_fov"] = np.nan
            gr["num_selected_g_fov"] = np.nan
            gr["median_mag_g_fov"] = np.nan
            rows.append(gr)
        ctrl_df = pd.DataFrame(rows)
        ctrl_df["source_id"] = ctrl_df["source_id"].astype("Int64")
        ctrl_df.to_csv(ctrl_path, index=False)
        print(f"  Saved {len(ctrl_df)} Upper Sco Gaia-matched controls -> {ctrl_path}")

    return yso_df, ctrl_df


def _build_master(yso_df: pd.DataFrame, ctrl_df: pd.DataFrame) -> pd.DataFrame:
    """Combine the 533 YSO candidates and 15 Upper Sco controls into one uniform target table."""
    y = yso_df.copy()
    y["target_id"] = [f"YSO_{int(sid)}" for sid in y["source_id"]]
    y["name"] = [f"Gaia DR3 {int(sid)}" for sid in y["source_id"]]
    y["is_control"] = False
    y["spt"] = ""
    y["dtype"] = ""
    c = ctrl_df.copy()
    c["is_control"] = True
    common = list(y.columns)
    return pd.concat([y[common], c[common]], ignore_index=True)


def step2_fetch_gaia_neighbors(targets: pd.DataFrame, force: bool = False) -> pd.DataFrame:
    """Count and summarize close Gaia DR3 neighbors (<=2.5\", <=6.5\", <=10\") for all targets."""
    out_path = RAW_DIR / "gaia_neighbors_10arcsec.csv"
    if out_path.exists() and not force:
        df = pd.read_csv(out_path, dtype={"source_id": "Int64"})
        print(f"[2/6] Using cached Gaia neighbor counts ({len(df)} rows): {out_path}")
        return df

    print(f"[2/6] Querying ESA Gaia DR3 TAP for close neighbors (<=10\") around {len(targets)} targets...")
    rad_deg = CONE_RADIUS_GAIA_ARCSEC / 3600.0
    batch_size = 35
    cones = []
    for start in range(0, len(targets), batch_size):
        chunk = targets.iloc[start : start + batch_size]
        conds = " OR ".join(
            f"1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {float(r.ra):.6f}, {float(r.dec):.6f}, {rad_deg:.6f}))"
            for r in chunk.itertuples(index=False)
        )
        dfb = _run_gaia_adql(f"SELECT {GAIA_NB_COLS} FROM gaiadr3.gaia_source WHERE {conds}", f"Gaia NB batch {start//batch_size+1}")
        if not dfb.empty:
            cones.append(dfb)
        if ((start // batch_size) + 1) % 5 == 0 or (start + batch_size) >= len(targets):
            print(f"  Gaia NB progress: {min(start+batch_size, len(targets))}/{len(targets)}")

    all_c = pd.concat(cones, ignore_index=True).drop_duplicates(subset=["source_id"]).reset_index(drop=True)
    all_ra = all_c["ra"].to_numpy(dtype=np.float64)
    all_dec = all_c["dec"].to_numpy(dtype=np.float64)
    all_sid = all_c["source_id"].astype("int64").to_numpy()
    all_g = pd.to_numeric(all_c["phot_g_mean_mag"], errors="coerce").to_numpy(dtype=np.float64)

    rows = []
    for r in targets.itertuples(index=False):
        sid0 = int(r.source_id)
        seps = angular_separation_arcsec(float(r.ra), float(r.dec), all_ra, all_dec)
        other = (all_sid != sid0) & (seps <= CONE_RADIUS_GAIA_ARCSEC)
        n25 = int(np.sum(other & (seps <= 2.5)))
        n65 = int(np.sum(other & (seps <= 6.5)))
        if np.any(other):
            o_idx = np.nonzero(other)[0]
            bi = o_idx[int(np.argmin(seps[o_idx]))]
            near_sep = float(seps[bi])
            near_g = float(all_g[bi])
        else:
            near_sep = np.nan
            near_g = np.nan
        rows.append({
            "source_id": sid0,
            "n_gaia_nb_2p5": n25,
            "n_gaia_nb_6p5": n65,
            "nearest_gaia_nb_sep": near_sep,
            "nearest_gaia_nb_g": near_g,
        })
    out_df = pd.DataFrame(rows)
    out_df["source_id"] = out_df["source_id"].astype("Int64")
    out_df.to_csv(out_path, index=False)
    print(f"  Saved Gaia neighbor counts ({len(out_df)} rows, nb<=2.5\"={int((out_df['n_gaia_nb_2p5']>=1).sum())}) -> {out_path}")
    return out_df


def _fetch_vsx_chunk(idx: int, chunk: pd.DataFrame, cache_path: Path) -> tuple[int, int]:
    """Cross-match one 25-star chunk against AAVSO VSX and flag auto-copied 'Gaia DR3 ...' names."""
    session = requests.Session()
    rows = []
    for r in chunk.itertuples(index=False):
        ra0, dec0 = float(r.ra), float(r.dec)
        params = {
            "-source": "B/vsx/vsx",
            "-c": f"{ra0:.6f} {dec0:.6f}",
            "-c.rs": "5.0",
            "-out.max": "5",
            "-out": "Name,RAJ2000,DEJ2000,Type,Period",
        }
        df_v = pd.DataFrame()
        last_err: Exception | None = None
        for attempt in range(1, 5):
            try:
                resp = session.get(VIZIER_URL, params=params, timeout=25)
                resp.raise_for_status()
                df_v = _parse_vizier_tsv(resp.text)
                break
            except Exception as exc:
                last_err = exc
                if attempt < 4:
                    time.sleep(1.5 * attempt)
                else:
                    raise RuntimeError(f"VSX query failed for {r.source_id}: {last_err}") from last_err
        if df_v.empty:
            rows.append({"source_id": int(r.source_id), "in_vsx": False})
            continue
        df_v["RAJ2000"] = pd.to_numeric(df_v["RAJ2000"], errors="coerce")
        df_v["DEJ2000"] = pd.to_numeric(df_v["DEJ2000"], errors="coerce")
        seps = angular_separation_arcsec(ra0, dec0, df_v["RAJ2000"], df_v["DEJ2000"])
        bi = int(np.nanargmin(seps))
        bsep = float(seps[bi])
        if bsep > 3.0:
            rows.append({"source_id": int(r.source_id), "in_vsx": False, "vsx_sep_arcsec": bsep})
            continue
        br = df_v.iloc[bi]
        vname = str(br.get("Name", "")).strip()
        is_gaia_auto = vname.startswith("Gaia DR3 ")
        rows.append({
            "source_id": int(r.source_id),
            "in_vsx": True,
            "vsx_sep_arcsec": bsep,
            "vsx_name": vname,
            "vsx_type": str(br.get("Type", "")).strip(),
            "vsx_period": pd.to_numeric(br.get("Period", np.nan), errors="coerce"),
            "vsx_is_gaia_auto": bool(is_gaia_auto),
            "vsx_is_independent": bool(not is_gaia_auto),
        })
    out_df = pd.DataFrame(rows)
    tmp = cache_path.with_suffix(".tmp")
    out_df.to_csv(tmp, index=False)
    tmp.replace(cache_path)
    return idx, int(out_df["in_vsx"].sum())


def step3_fetch_vsx(yso_df: pd.DataFrame, force: bool = False) -> pd.DataFrame:
    """Run parallel chunked AAVSO VSX cross-matching via Harvard VizieR and cache results."""
    VSX_CACHE_DIR.mkdir(parents=True, exist_ok=True)
    out_path = RAW_DIR / "vsx_xmatch.csv"
    if out_path.exists() and not force:
        df = pd.read_csv(out_path, dtype={"source_id": "Int64"})
        print(f"[3/6] Using cached VSX cross-match ({len(df)} rows, in_vsx={int(df['in_vsx'].sum())}): {out_path}")
        return df

    print(f"[3/6] Cross-matching {len(yso_df)} high-lat YSOs against AAVSO VSX (Harvard VizieR)...")
    chunk_size = 25
    chunks = [yso_df.iloc[i : i + chunk_size] for i in range(0, len(yso_df), chunk_size)]
    todo = [(i, ch, VSX_CACHE_DIR / f"chunk_{i:03d}.csv") for i, ch in enumerate(chunks) if force or not (VSX_CACHE_DIR / f"chunk_{i:03d}.csv").exists()]
    if todo:
        t0 = time.time()
        done = 0
        with ThreadPoolExecutor(max_workers=4) as pool:
            futs = [pool.submit(_fetch_vsx_chunk, i, ch, p) for i, ch, p in todo]
            for fut in as_completed(futs):
                idx, nm = fut.result()
                done += 1
                if done % 6 == 0 or done == len(todo):
                    print(f"  VSX progress: {done}/{len(todo)} chunks ({time.time()-t0:.1f}s, last={idx:03d}:{nm})")

    df = pd.concat([pd.read_csv(VSX_CACHE_DIR / f"chunk_{i:03d}.csv", dtype={"source_id": "Int64"}) for i in range(len(chunks))], ignore_index=True)
    df.to_csv(out_path, index=False)
    print(f"  Saved VSX: in_vsx={int(df['in_vsx'].sum())}, gaia_auto={int(df['vsx_is_gaia_auto'].fillna(False).sum())}, independent={int(df['vsx_is_independent'].fillna(False).sum())}")
    return df


def _fetch_allwise_chunk(idx: int, chunk: pd.DataFrame, cache_path: Path) -> tuple[int, int]:
    """Cross-match one 25-star chunk against AllWISE after propagating Gaia coords to epoch 2010.5."""
    session = requests.Session()
    rows = []
    for r in chunk.itertuples(index=False):
        ra0, dec0 = float(r.ra), float(r.dec)
        # Propagate Gaia J2016 position back to WISE 2010.5 (~5.5 yr earlier)
        pmra = float(r.pmra) if pd.notna(r.pmra) else 0.0
        pmdec = float(r.pmdec) if pd.notna(r.pmdec) else 0.0
        ra_w, dec_w = propagate_ra_dec(ra0, dec0, pmra, pmdec, GAIA_DR3_EPOCH_MJD, 55375.0)
        params = {
            "-source": "II/328/allwise",
            "-c": f"{float(ra_w):.6f} {float(dec_w):.6f}",
            "-c.rs": "5.0",
            "-out.max": "5",
            "-out": "AllWISE,RAJ2000,DEJ2000,W1mag,e_W1mag,W2mag,e_W2mag,W3mag,e_W3mag,W4mag,e_W4mag,Jmag,Hmag,Kmag,ccf,ex",
        }
        df_a = pd.DataFrame()
        last_err: Exception | None = None
        for attempt in range(1, 5):
            try:
                resp = session.get(VIZIER_URL, params=params, timeout=25)
                resp.raise_for_status()
                df_a = _parse_vizier_tsv(resp.text)
                break
            except Exception as exc:
                last_err = exc
                if attempt < 4:
                    time.sleep(1.5 * attempt)
                else:
                    raise RuntimeError(f"AllWISE query failed for {r.source_id}: {last_err}") from last_err
        if df_a.empty:
            rows.append({"source_id": int(r.source_id), "has_aw": False})
            continue
        for c in ("RAJ2000", "DEJ2000", "W1mag", "e_W1mag", "W2mag", "e_W2mag", "W3mag", "e_W3mag", "W4mag", "e_W4mag", "Jmag", "Hmag", "Kmag"):
            if c in df_a.columns:
                df_a[c] = pd.to_numeric(df_a[c], errors="coerce")
        seps = angular_separation_arcsec(float(ra_w), float(dec_w), df_a["RAJ2000"], df_a["DEJ2000"])
        bi = int(np.nanargmin(seps))
        bsep = float(seps[bi])
        if bsep > 3.0:
            rows.append({"source_id": int(r.source_id), "has_aw": False, "aw_sep_arcsec": bsep})
            continue
        br = df_a.iloc[bi]
        e_w3 = float(br["e_W3mag"]) if pd.notna(br["e_W3mag"]) and float(br["e_W3mag"]) > 0 else np.nan
        # Approximate W3 SNR from magnitude error: 1.0857 / e_W3mag (valid when detection has e_W3mag)
        aw_w3snr = (2.5 / np.log(10.0)) / e_w3 if np.isfinite(e_w3) else np.nan
        rows.append({
            "source_id": int(r.source_id),
            "has_aw": True,
            "aw_name": str(br.get("AllWISE", "")).strip(),
            "aw_sep_arcsec": bsep,
            "aw_W1mag": br.get("W1mag", np.nan),
            "aw_e_W1mag": br.get("e_W1mag", np.nan),
            "aw_W2mag": br.get("W2mag", np.nan),
            "aw_e_W2mag": br.get("e_W2mag", np.nan),
            "aw_W3mag": br.get("W3mag", np.nan),
            "aw_e_W3mag": br.get("e_W3mag", np.nan),
            "aw_W3snr": aw_w3snr,
            "aw_W4mag": br.get("W4mag", np.nan),
            "aw_Jmag": br.get("Jmag", np.nan),
            "aw_Hmag": br.get("Hmag", np.nan),
            "aw_Kmag": br.get("Kmag", np.nan),
            "aw_ccf": str(br.get("ccf", "")).strip(),
            "aw_ex": str(br.get("ex", "")).strip(),
        })
    out_df = pd.DataFrame(rows)
    tmp = cache_path.with_suffix(".tmp")
    out_df.to_csv(tmp, index=False)
    tmp.replace(cache_path)
    return idx, int(out_df["has_aw"].sum())


def step4_fetch_allwise(targets: pd.DataFrame, force: bool = False) -> pd.DataFrame:
    """Run parallel chunked AllWISE cross-matching via Harvard VizieR and cache results."""
    AW_CACHE_DIR.mkdir(parents=True, exist_ok=True)
    out_path = RAW_DIR / "allwise_xmatch.csv"
    if out_path.exists() and not force:
        df = pd.read_csv(out_path, dtype={"source_id": "Int64"})
        print(f"[4/6] Using cached AllWISE cross-match ({len(df)} rows, matched={int(df['has_aw'].sum())}): {out_path}")
        return df

    print(f"[4/6] Cross-matching {len(targets)} targets against AllWISE (II/328/allwise, Harvard VizieR)...")
    chunk_size = 25
    chunks = [targets.iloc[i : i + chunk_size] for i in range(0, len(targets), chunk_size)]
    todo = [(i, ch, AW_CACHE_DIR / f"chunk_{i:03d}.csv") for i, ch in enumerate(chunks) if force or not (AW_CACHE_DIR / f"chunk_{i:03d}.csv").exists()]
    if todo:
        t0 = time.time()
        done = 0
        with ThreadPoolExecutor(max_workers=4) as pool:
            futs = [pool.submit(_fetch_allwise_chunk, i, ch, p) for i, ch, p in todo]
            for fut in as_completed(futs):
                idx, nm = fut.result()
                done += 1
                if done % 6 == 0 or done == len(todo):
                    print(f"  AllWISE progress: {done}/{len(todo)} chunks ({time.time()-t0:.1f}s, last={idx:03d}:{nm})")

    df = pd.concat([pd.read_csv(AW_CACHE_DIR / f"chunk_{i:03d}.csv", dtype={"source_id": "Int64"}) for i in range(len(chunks))], ignore_index=True)
    df.to_csv(out_path, index=False)
    print(f"  Saved AllWISE: matched={int(df['has_aw'].sum())}/{len(df)}")
    return df


def _load_bricks() -> pd.DataFrame:
    """Load `survey-bricks.fits.gz`, copying from Color #4 cache if available else downloading from NERSC."""
    bpath = RAW_DIR / "survey-bricks.fits.gz"
    if not bpath.exists():
        if C4_BRICKS_COPY.exists():
            shutil.copy2(C4_BRICKS_COPY, bpath)
            print(f"  Copied survey-bricks.fits.gz from local cache -> {bpath}")
        else:
            def _dl() -> bytes:
                """Download the survey-bricks index bytes from NERSC."""
                r = requests.get(SURVEY_BRICKS_URL, timeout=90)
                r.raise_for_status()
                return r.content
            data = _retry(_dl, "survey-bricks.fits.gz", max_tries=4, base_delay=3.0)
            assert isinstance(data, (bytes, bytearray))
            bpath.write_bytes(data)
    with fits.open(bpath) as hdul:
        d = hdul[1].data
        return pd.DataFrame({
            "brickname": [str(x).strip() for x in d["brickname"]],
            "ra1": np.asarray(d["ra1"], dtype=np.float64),
            "ra2": np.asarray(d["ra2"], dtype=np.float64),
            "dec1": np.asarray(d["dec1"], dtype=np.float64),
            "dec2": np.asarray(d["dec2"], dtype=np.float64),
        })


def _find_bricks(targets: pd.DataFrame, bricks: pd.DataFrame, margin_arcsec: float = 15.0) -> dict[str, list[tuple[int, float, float]]]:
    """Map each Legacy Survey brickname to targets falling within margin_arcsec of its boundary."""
    margin_dec = margin_arcsec / 3600.0
    b_ra1 = bricks["ra1"].to_numpy()
    b_ra2 = bricks["ra2"].to_numpy()
    b_dec1 = bricks["dec1"].to_numpy()
    b_dec2 = bricks["dec2"].to_numpy()
    b_names = bricks["brickname"].to_numpy()
    bmap: dict[str, list[tuple[int, float, float]]] = {}
    for r in targets.itertuples(index=False):
        ra0, dec0 = float(r.ra), float(r.dec)
        margin_ra = margin_dec / max(0.1, float(np.cos(np.radians(dec0))))
        in_dec = (dec0 >= b_dec1 - margin_dec) & (dec0 <= b_dec2 + margin_dec)
        d1 = ((ra0 - b_ra1 + 180.0) % 360.0) - 180.0
        d2 = ((b_ra2 - ra0 + 180.0) % 360.0) - 180.0
        in_ra = (d1 >= -margin_ra) & (d2 >= -margin_ra)
        wrap = b_ra1 > b_ra2
        if np.any(wrap):
            in_ra = np.where(wrap, (ra0 >= b_ra1 - margin_ra) | (ra0 <= b_ra2 + margin_ra), in_ra)
        for bn in b_names[in_dec & in_ra]:
            bmap.setdefault(str(bn), []).append((int(r.source_id), ra0, dec0))
    return bmap


def _fetch_one_brick(brickname: str, tgt_list: list[tuple[int, float, float]], cache_path: Path) -> tuple[str, str, int]:
    """Download one Tractor FITS brick in memory, extract 15\" target cones, and cache only the CSV."""
    ra3 = brickname[:3]
    mean_dec = float(np.mean([t[2] for t in tgt_list]))
    if mean_dec < 32.375:
        candidates = [
            ("dr10_south", f"{NERSC_BASE}/dr10/south/tractor/{ra3}/tractor-{brickname}.fits"),
            ("dr9_south", f"{NERSC_BASE}/dr9/south/tractor/{ra3}/tractor-{brickname}.fits"),
            ("dr9_north", f"{NERSC_BASE}/dr9/north/tractor/{ra3}/tractor-{brickname}.fits"),
        ]
    else:
        candidates = [
            ("dr9_north", f"{NERSC_BASE}/dr9/north/tractor/{ra3}/tractor-{brickname}.fits"),
            ("dr10_south", f"{NERSC_BASE}/dr10/south/tractor/{ra3}/tractor-{brickname}.fits"),
            ("dr9_south", f"{NERSC_BASE}/dr9/south/tractor/{ra3}/tractor-{brickname}.fits"),
        ]

    session = requests.Session()
    for survey, url in candidates:
        for attempt in range(1, 4):
            try:
                r = session.get(url, timeout=60)
                if r.status_code == 404:
                    break
                if r.status_code in (500, 502, 503, 504):
                    raise RuntimeError(f"HTTP {r.status_code}")
                r.raise_for_status()
                with fits.open(io.BytesIO(r.content)) as hdul:
                    dat = hdul[1].data
                    ras = np.asarray(dat["ra"], dtype=np.float64)
                    decs = np.asarray(dat["dec"], dtype=np.float64)
                    col_map = {c.lower(): c for c in hdul[1].columns.names}
                    parts = []
                    for sid0, ra0, dec0 in tgt_list:
                        seps = angular_separation_arcsec(ra0, dec0, ras, decs)
                        m = seps <= CONE_RADIUS_LS_ARCSEC
                        if np.any(m):
                            idx = np.nonzero(m)[0]
                            rec: dict[str, object] = {
                                "source_id": [sid0] * len(idx),
                                "ls_survey": [survey] * len(idx),
                                "cone_sep_arcsec": seps[idx],
                            }
                            for cname in TRACTOR_COLS:
                                real_c = col_map.get(cname)
                                if real_c is None:
                                    rec[cname] = [np.nan] * len(idx)
                                else:
                                    arr = dat[real_c][idx]
                                    if arr.dtype.kind in ("S", "U"):
                                        rec[cname] = [
                                            x.decode("utf-8", errors="replace").strip()
                                            if isinstance(x, (bytes, bytearray))
                                            else str(x).strip()
                                            for x in arr
                                        ]
                                    else:
                                        rec[cname] = np.asarray(arr).astype(arr.dtype.newbyteorder("="), copy=False)
                            parts.append(pd.DataFrame(rec))
                    out_df = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame(
                        columns=["source_id", "ls_survey", "cone_sep_arcsec"] + TRACTOR_COLS
                    )
                    tmp = cache_path.with_suffix(".tmp")
                    out_df.to_csv(tmp, index=False)
                    tmp.replace(cache_path)
                    return brickname, survey, len(out_df)
            except Exception as exc:
                if attempt < 3:
                    time.sleep(2.0 * attempt)
                else:
                    raise RuntimeError(f"Brick {brickname} ({survey}) failed: {exc}") from exc

    sentinel = pd.DataFrame(columns=["source_id", "ls_survey", "cone_sep_arcsec"] + TRACTOR_COLS)
    sentinel.loc[0, "ls_survey"] = "NONE"
    sentinel.loc[0, "brickname"] = brickname
    tmp = cache_path.with_suffix(".tmp")
    sentinel.to_csv(tmp, index=False)
    tmp.replace(cache_path)
    return brickname, "NONE", 0


def step5_fetch_ls_tractor(targets: pd.DataFrame, max_workers: int = 6, force: bool = False) -> pd.DataFrame:
    """Fetch DR10-South / DR9-North Tractor forced photometry cones from NERSC for all targets."""
    LS_CACHE_DIR.mkdir(parents=True, exist_ok=True)
    cones_path = RAW_DIR / "ls_tractor_cones.csv"
    if cones_path.exists() and not force:
        df = pd.read_csv(cones_path, dtype={"source_id": "Int64", "ref_id": str, "brickname": str, "type": str})
        print(f"[5/6] Using cached LS Tractor cones ({len(df)} rows): {cones_path}")
        return df

    print("[5/6] Mapping targets to DESI Legacy Survey bricks (DR10-South / DR9-North)...")
    bricks = _load_bricks()
    bmap = _find_bricks(targets, bricks, margin_arcsec=CONE_RADIUS_LS_ARCSEC)
    unique_bricks = sorted(bmap.keys())
    todo = [bn for bn in unique_bricks if force or not (LS_CACHE_DIR / f"{bn}.csv").exists()]
    print(f"  Unique bricks: {len(unique_bricks)} (cached={len(unique_bricks)-len(todo)}, to fetch={len(todo)}, workers={max_workers})")

    if todo:
        t0 = time.time()
        done = 0
        n_404 = 0
        errors: list[str] = []
        with ThreadPoolExecutor(max_workers=max_workers) as pool:
            futs = [pool.submit(_fetch_one_brick, bn, bmap[bn], LS_CACHE_DIR / f"{bn}.csv") for bn in todo]
            for fut in as_completed(futs):
                try:
                    bn, survey, nrows = fut.result()
                    done += 1
                    if survey == "NONE":
                        n_404 += 1
                    if done % 50 == 0 or done == len(todo):
                        print(f"  LS Tractor progress: {done}/{len(todo)} ({time.time()-t0:.1f}s, 404s={n_404}, last={bn}:{survey}:{nrows})")
                except Exception as exc:
                    errors.append(str(exc))
        if errors:
            print(f"  WARNING: {len(errors)} brick errors; first 3: {errors[:3]}")
            if len(errors) > max(5, int(0.05 * len(todo))):
                raise RuntimeError(f"Too many brick download errors ({len(errors)}/{len(todo)})")

    frames = []
    for bn in unique_bricks:
        p = LS_CACHE_DIR / f"{bn}.csv"
        if p.exists():
            db = pd.read_csv(p, dtype={"source_id": "Int64", "ref_id": str, "brickname": str, "type": str})
            db = db[db["ls_survey"] != "NONE"]
            if not db.empty:
                frames.append(db)
    cones_df = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(
        columns=["source_id", "ls_survey", "cone_sep_arcsec"] + TRACTOR_COLS
    )
    cones_df.to_csv(cones_path, index=False)
    print(f"  Saved {len(cones_df)} LS Tractor cone rows -> {cones_path}")
    return cones_df


def _summarize_ls_target(sid: int, ra0: float, dec0: float, sub: pd.DataFrame) -> dict[str, object]:
    """Select primary Tractor source, deduplicate neighbors within 6.5\", and compute Vega W1-W4 mags."""
    if sub.empty:
        return {"source_id": sid, "has_ls": False, "ls_survey": "NONE"}
    sub = sub[sub["brick_primary"] == 1].copy()
    if sub.empty:
        return {"source_id": sid, "has_ls": False, "ls_survey": "NONE"}

    sub["sep_q"] = angular_separation_arcsec(ra0, dec0, sub["ra"], sub["dec"])
    sub = sub.sort_values("sep_q")

    ref_ids = pd.to_numeric(sub["ref_id"], errors="coerce")
    ref_m = sub[(ref_ids == sid) & (sub["sep_q"] <= 2.5)]
    if not ref_m.empty:
        tgt = ref_m.iloc[0]
        match_mode = "gaia_ref_id"
    else:
        near = sub[sub["sep_q"] <= 2.5]
        if near.empty:
            return {"source_id": sid, "has_ls": False, "ls_survey": str(sub.iloc[0]["ls_survey"])}
        tgt = near.iloc[0]
        match_mode = "nearest_2p5"

    tgt_ra, tgt_dec = float(tgt["ra"]), float(tgt["dec"])
    tgt_brick = str(tgt["brickname"])
    tgt_objid = int(tgt["objid"])

    sep_t = angular_separation_arcsec(tgt_ra, tgt_dec, sub["ra"], sub["dec"])
    is_same = ((sub["brickname"].astype(str) == tgt_brick) & (sub["objid"].astype(int) == tgt_objid)) | (sep_t < 0.25)
    others = sub[~is_same].copy()
    others["sep_tgt"] = sep_t[~is_same]
    others = others.sort_values("sep_tgt")
    if not others.empty:
        keep_idx = []
        kr: list[float] = []
        kd: list[float] = []
        for idx, nr in others.iterrows():
            rn, dn = float(nr["ra"]), float(nr["dec"])
            if kr and float(np.min(angular_separation_arcsec(rn, dn, kr, kd))) < 0.3:
                continue
            keep_idx.append(idx)
            kr.append(rn)
            kd.append(dn)
        others = others.loc[keep_idx]

    n_ls_nb_2p5 = int((others["sep_tgt"] <= 2.5).sum()) if not others.empty else 0
    nb65 = others[others["sep_tgt"] <= 6.5].copy()
    n_ls_nb_6p5 = len(nb65)
    if n_ls_nb_6p5 > 0:
        nb_types = nb65["type"].astype(str).str.strip().str.upper()
        n_ls_ext_nb_6p5 = int((~nb_types.isin(["PSF", "DUP"])).sum())
        nearest_nb_sep = float(nb65.iloc[0]["sep_tgt"])
        nearest_nb_type = str(nb65.iloc[0]["type"]).strip().upper()
        nb_fw3 = pd.to_numeric(nb65["flux_w3"], errors="coerce").to_numpy(dtype=np.float64)
        nb_iv3 = pd.to_numeric(nb65["flux_ivar_w3"], errors="coerce").to_numpy(dtype=np.float64)
        nb_snr3 = np.where(np.isfinite(nb_fw3) & np.isfinite(nb_iv3) & (nb_iv3 > 0), nb_fw3 * np.sqrt(np.maximum(nb_iv3, 0.0)), np.nan)
        nb_max_w3_snr = float(np.nanmax(nb_snr3)) if np.any(np.isfinite(nb_snr3)) else np.nan
        pos_fw3 = nb_fw3[np.isfinite(nb_fw3) & (nb_fw3 > 0.0)]
        nb_w3_sum = float(np.sum(pos_fw3)) if len(pos_fw3) > 0 else 0.0
    else:
        n_ls_ext_nb_6p5 = 0
        nearest_nb_sep = np.nan
        nearest_nb_type = ""
        nb_max_w3_snr = np.nan
        nb_w3_sum = 0.0

    g_ab, _, _ = nanomaggy_to_ab_mag(float(tgt["flux_g"]), float(tgt["flux_ivar_g"]))
    r_ab, _, _ = nanomaggy_to_ab_mag(float(tgt["flux_r"]), float(tgt["flux_ivar_r"]))
    z_ab, _, _ = nanomaggy_to_ab_mag(float(tgt["flux_z"]), float(tgt["flux_ivar_z"]))
    w1_v, w1_e, w1_snr = nanomaggy_to_vega_mag(float(tgt["flux_w1"]), float(tgt["flux_ivar_w1"]), "w1")
    w2_v, w2_e, w2_snr = nanomaggy_to_vega_mag(float(tgt["flux_w2"]), float(tgt["flux_ivar_w2"]), "w2")
    fw3, iv3 = float(tgt["flux_w3"]), float(tgt["flux_ivar_w3"])
    w3_v, w3_e, _ = nanomaggy_to_vega_mag(fw3, iv3, "w3")
    w4_v, w4_e, w4_snr = nanomaggy_to_vega_mag(float(tgt["flux_w4"]), float(tgt["flux_ivar_w4"]), "w4")
    ls_w3_snr_signed = float(fw3 * np.sqrt(iv3)) if (np.isfinite(fw3) and np.isfinite(iv3) and iv3 > 0.0) else np.nan
    nb_w3_flux_ratio = (nb_w3_sum / max(fw3, 1e-6)) if (np.isfinite(fw3) and nb_w3_sum > 0.0) else 0.0

    return {
        "source_id": sid,
        "has_ls": True,
        "ls_survey": str(tgt["ls_survey"]),
        "ls_match_mode": match_mode,
        "ls_brickname": tgt_brick,
        "ls_objid": tgt_objid,
        "ls_sep_arcsec": float(tgt["sep_q"]),
        "ls_type": str(tgt["type"]).strip().upper(),
        "ls_g_ab": g_ab,
        "ls_r_ab": r_ab,
        "ls_z_ab": z_ab,
        "ls_w1_vega": w1_v,
        "ls_w1_err": w1_e,
        "ls_w1_snr": w1_snr,
        "ls_w2_vega": w2_v,
        "ls_w2_err": w2_e,
        "ls_w2_snr": w2_snr,
        "ls_w3_vega": w3_v,
        "ls_w3_err": w3_e,
        "ls_w3_snr": ls_w3_snr_signed,
        "ls_w4_vega": w4_v,
        "ls_w4_err": w4_e,
        "ls_w4_snr": w4_snr,
        "ls_flux_w3": fw3,
        "fracflux_w3": tgt["fracflux_w3"],
        "rchisq_w3": tgt["rchisq_w3"],
        "n_ls_nb_2p5": n_ls_nb_2p5,
        "n_ls_nb_6p5": n_ls_nb_6p5,
        "n_ls_ext_nb_6p5": n_ls_ext_nb_6p5,
        "nearest_ls_nb_sep": nearest_nb_sep,
        "nearest_ls_nb_type": nearest_nb_type,
        "nb_max_w3_snr_6p5": nb_max_w3_snr,
        "nb_w3_flux_ratio": nb_w3_flux_ratio,
    }


def step6_classify_and_save(
    targets: pd.DataFrame,
    gnb: pd.DataFrame,
    vsx_df: pd.DataFrame,
    aw_df: pd.DataFrame,
    cones_df: pd.DataFrame,
) -> dict:
    """Merge all Phase 1 tables, compute IR disk excess and 5-bucket labels, and save CSV/JSON outputs."""
    print("[6/6] Running Phase 1 classification and writing processed outputs...")
    PROC_DIR.mkdir(parents=True, exist_ok=True)

    base = targets.merge(gnb, on="source_id", how="left")
    base = base.merge(vsx_df, on="source_id", how="left")
    base = base.merge(aw_df, on="source_id", how="left")
    base["in_vsx"] = base["in_vsx"].fillna(False).astype(bool)
    base["vsx_is_gaia_auto"] = base["vsx_is_gaia_auto"].fillna(False).astype(bool)
    base["vsx_is_independent"] = base["vsx_is_independent"].fillna(False).astype(bool)
    base["has_aw"] = base["has_aw"].fillna(False).astype(bool)

    cones_by_sid = {int(s): g for s, g in cones_df.groupby("source_id")} if not cones_df.empty else {}
    ls_rows = []
    for r in base.itertuples(index=False):
        sid = int(r.source_id)
        sub = cones_by_sid.get(sid, pd.DataFrame())
        ls_rows.append(_summarize_ls_target(sid, float(r.ra), float(r.dec), sub))
    ls_df = pd.DataFrame(ls_rows)
    ls_df["source_id"] = ls_df["source_id"].astype("Int64")

    merged = base.merge(ls_df, on="source_id", how="left")
    merged["m_g"] = gaia_abs_mag_g(merged["phot_g_mean_mag"], merged["parallax"])
    merged["delta_mg"] = delta_mg_from_ms(merged["m_g"], merged["bp_rp"])
    merged["c_star"] = riello_c_star(merged["bp_rp"], merged["phot_bp_rp_excess_factor"])
    merged["v_tan_km_s"] = tangential_velocity_km_s(merged["parallax"], merged["pmra"], merged["pmdec"])

    # Compute IR disk excess using LS Tractor when covered, falling back to AllWISE outside LS
    ir_rows = []
    for _, r in merged.iterrows():
        if bool(r.get("has_ls", False)):
            ex = compute_ir_disk_excess(
                r.get("ls_w1_vega"), r.get("ls_w1_err"),
                r.get("ls_w2_vega"), r.get("ls_w2_err"),
                r.get("ls_w3_vega"), r.get("ls_w3_err"),
                r.get("ls_w3_snr"), r.get("bp_rp"),
            )
            ex["ir_source"] = "LS_TRACTOR"
        elif bool(r.get("has_aw", False)):
            ex = compute_ir_disk_excess(
                r.get("aw_W1mag"), r.get("aw_e_W1mag"),
                r.get("aw_W2mag"), r.get("aw_e_W2mag"),
                r.get("aw_W3mag"), r.get("aw_e_W3mag"),
                r.get("aw_W3snr"), r.get("bp_rp"),
            )
            ex["ir_source"] = "ALLWISE"
        else:
            ex = compute_ir_disk_excess(np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, r.get("bp_rp"))
            ex["ir_source"] = "NONE"
        ir_rows.append(ex)
    merged = pd.concat([merged.reset_index(drop=True), pd.DataFrame(ir_rows)], axis=1)

    cls_rows = [classify_highlat_yso_phase1(rec) for rec in merged.to_dict(orient="records")]
    cls_df = pd.DataFrame(cls_rows)
    full = pd.concat([merged.reset_index(drop=True), cls_df.reset_index(drop=True)], axis=1)

    yso_out = full[~full["is_control"]].copy().reset_index(drop=True)
    ctrl_out = full[full["is_control"]].copy().reset_index(drop=True)
    assert len(yso_out) == 533, f"Expected 533 YSO rows, got {len(yso_out)}"
    assert yso_out["source_id"].nunique() == 533
    assert yso_out["bucket"].notna().all()

    yso_csv = PROC_DIR / "color5_yso_phase1.csv"
    ctrl_csv = PROC_DIR / "color5_controls_phase1.csv"
    sum_json = PROC_DIR / "phase1_summary.json"
    yso_out.to_csv(yso_csv, index=False)
    ctrl_out.to_csv(ctrl_csv, index=False)

    b_counts = {b: int((yso_out["bucket"] == b).sum()) for b in ALL_P1_BUCKETS}
    b_pcts = {b: round(100.0 * c / len(yso_out), 2) for b, c in b_counts.items()}
    f_cols = [c for c in cls_df.columns if c.startswith("flag_")]
    f_counts = {c: int(yso_out[c].sum()) for c in f_cols}

    n_vsx = int(yso_out["in_vsx"].sum())
    n_vsx_auto = int(yso_out["vsx_is_gaia_auto"].sum())
    n_vsx_ind = int(yso_out["vsx_is_independent"].sum())

    ctrl_ls = ctrl_out[ctrl_out["has_ls"].fillna(False)]
    ctrl_disk = int((ctrl_out["bucket"] == BUCKET_DISK_YSO).sum())
    ctrl_ls_disk = int((ctrl_ls["bucket"] == BUCKET_DISK_YSO).sum())

    summary = {
        "n_yso": int(len(yso_out)),
        "coverage": {
            "gaia_dr3": int(len(yso_out)),
            "allwise": int(yso_out["has_aw"].sum()),
            "allwise_pct": round(100.0 * float(yso_out["has_aw"].sum()) / len(yso_out), 2),
            "ls_tractor": int(yso_out["has_ls"].sum()),
            "ls_tractor_pct": round(100.0 * float(yso_out["has_ls"].sum()) / len(yso_out), 2),
            "ls_survey_counts": yso_out["ls_survey"].fillna("NONE").value_counts().to_dict(),
            "in_vsx": n_vsx,
            "vsx_gaia_auto": n_vsx_auto,
            "vsx_gaia_auto_pct_of_vsx": round(100.0 * n_vsx_auto / n_vsx, 2) if n_vsx > 0 else 0.0,
            "vsx_independent": n_vsx_ind,
        },
        "bucket_counts": b_counts,
        "bucket_pcts": b_pcts,
        "flag_counts": f_counts,
        "disk_yso_with_multiple_flag": int(yso_out.loc[yso_out["bucket"] == BUCKET_DISK_YSO, "flag_multiple_or_blend"].sum()),
        "upper_sco_controls": {
            "n_total": int(len(ctrl_out)),
            "n_ls_covered": int(len(ctrl_ls)),
            "n_disk_yso_all": ctrl_disk,
            "n_disk_yso_ls": ctrl_ls_disk,
            "ls_disk_recovery_pct": round(100.0 * ctrl_ls_disk / len(ctrl_ls), 2) if len(ctrl_ls) > 0 else None,
            "bucket_counts": ctrl_out["bucket"].value_counts().to_dict(),
        },
    }
    sum_json.write_text(json.dumps(summary, indent=2), encoding="utf-8")

    print("\n=== COLOR #5 PHASE 1 SUMMARY (Gaia DR3 High-Lat YSO, |b|>35°, dec>-28°, N=533) ===")
    cov = summary["coverage"]
    print(f"Coverage: Gaia DR3=533/533 (100.0%), AllWISE={cov['allwise']}/533 ({cov['allwise_pct']}%), "
          f"LS Tractor={cov['ls_tractor']}/533 ({cov['ls_tractor_pct']}%)")
    print(f"LS surveys: {cov['ls_survey_counts']}")
    print(f"VSX: {n_vsx}/533 in VSX ({n_vsx_auto} = {cov['vsx_gaia_auto_pct_of_vsx']}% auto-copied 'Gaia DR3 ...', {n_vsx_ind} independent!)")
    print("\nMutually Exclusive 5-Bucket Classification:")
    for b in ALL_P1_BUCKETS:
        print(f"  {b:44s}: {b_counts[b]:3d} ({b_pcts[b]:5.1f}%)")
    print(f"\nSTRONG_DISK_YSO_CANDIDATE with multiple/blend flag: {summary['disk_yso_with_multiple_flag']}/{b_counts[BUCKET_DISK_YSO]}")
    print("\nIndependent (non-exclusive) flags:")
    for k, v in f_counts.items():
        print(f"  {k:32s}: {v:3d}")
    print(f"\nUpper Sco Controls: {summary['upper_sco_controls']}")

    disks = yso_out[yso_out["bucket"] == BUCKET_DISK_YSO].sort_values("sigma_w3", ascending=False)
    if not disks.empty:
        print(f"\nTop {min(15, len(disks))} STRONG_DISK_YSO_CANDIDATE (of {len(disks)}):")
        cols = ["source_id", "b", "phot_g_mean_mag", "bp_rp", "m_g", "delta_mg", "v_tan_km_s", "ruwe", "ir_source", "w1_m_w2", "w1_m_w3", "sigma_w3", "flag_multiple_or_blend"]
        print(disks[cols].head(15).to_string(index=False))

    print(f"\nSaved:\n  {yso_csv}\n  {ctrl_csv}\n  {sum_json}")
    return summary


def main() -> None:
    """CLI entry point to execute all six Color #5 Phase 1 catalog-fetch and vetting steps."""
    parser = argparse.ArgumentParser(description="Color #5 Phase 1 fetch & vetting pipeline.")
    parser.add_argument("--force", action="store_true", help="Re-download all cached data.")
    parser.add_argument("--max-workers", type=int, default=6, help="Workers for NERSC LS Tractor bricks.")
    args = parser.parse_args()

    RAW_DIR.mkdir(parents=True, exist_ok=True)
    PROC_DIR.mkdir(parents=True, exist_ok=True)

    yso_df, ctrl_df = step1_fetch_gaia_and_controls(force=args.force)
    targets = _build_master(yso_df, ctrl_df)
    gnb = step2_fetch_gaia_neighbors(targets, force=args.force)
    vsx_df = step3_fetch_vsx(yso_df, force=args.force)
    aw_df = step4_fetch_allwise(targets, force=args.force)
    cones_df = step5_fetch_ls_tractor(targets, max_workers=args.max_workers, force=args.force)
    step6_classify_and_save(targets, gnb, vsx_df, aw_df, cones_df)


if __name__ == "__main__":
    main()
