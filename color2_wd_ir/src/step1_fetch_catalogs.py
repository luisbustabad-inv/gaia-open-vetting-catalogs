"""Step 1: Fetch and cache Gaia DR3 100 pc WDs, Murillo-Ojeda+26 (SVO wdw7),
NOIRLab Data Lab LS-DR10 Tractor, and CatWISE2020 crossmatches.

Idempotent and resumable: cached files and per-batch checkpoints are reused unless
`--force` is specified.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import io
from pathlib import Path
import sys
import time
from typing import Callable

from astropy.io.votable import parse_single_table
import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from color2_wd_ir.src.wd_ir_math import (
    CATWISE2020_PM_EPOCH_MJD,
    GAIA_DR3_EPOCH_MJD,
    angular_separation_arcsec,
    propagate_ra_dec,
)

C2_DIR = Path(__file__).resolve().parents[1]
RAW_DIR = C2_DIR / "data" / "raw"
BATCH_LS_DIR = RAW_DIR / "batches_ls10"
BATCH_CW_DIR = RAW_DIR / "batches_cw"

SVO_WDW7_URL = "http://svocats.cab.inta-csic.es/wdw7/cs.php?RA=0&DEC=0&SR=180&VERB=2"
ESA_GAIA_TAP_URL = "https://gea.esac.esa.int/tap-server/tap/sync"
DATALAB_TAP_URL = "https://datalab.noirlab.edu/tap/sync"

POSITIVE_CONTROLS: dict[int, str] = {
    2660358032257156736: "G29-38",
    291057843317534464: "WD 0145+234",
    3251748915515143296: "GD 56",
    325899163483416704: "LSPM J0207+3331",
    3796414192429498880: "WD 1145+017",
}

GAIA_COLS_SQL = """
source_id, ra, dec, l, b,
parallax, parallax_error, parallax_over_error,
pmra, pmra_error, pmdec, pmdec_error,
ruwe, astrometric_excess_noise, astrometric_excess_noise_sig,
ipd_frac_multi_peak, non_single_star, has_xp_continuous,
phot_g_mean_mag, phot_g_mean_flux_over_error,
phot_bp_mean_mag, phot_bp_mean_flux_over_error,
phot_rp_mean_mag, phot_rp_mean_flux_over_error,
bp_rp, phot_bp_rp_excess_factor,
phot_bp_n_obs, phot_bp_n_blended_transits,
phot_rp_n_obs, phot_rp_n_blended_transits
""".strip()

GAIA_100PC_ADQL = f"""
SELECT {GAIA_COLS_SQL}
FROM gaiadr3.gaia_source
WHERE parallax >= 10.0
  AND (parallax - 3.0 * parallax_error) >= 10.0
  AND parallax_over_error >= 10.0
  AND phot_bp_mean_flux_over_error >= 10.0
  AND phot_rp_mean_flux_over_error >= 10.0
  AND bp_rp BETWEEN -0.8 AND 2.5
  AND (phot_g_mean_mag + 5.0 * LOG10(parallax) - 10.0) > (6.0 + 5.0 * bp_rp)
""".strip()


def _retry(fn: Callable[[], object], label: str, max_tries: int = 5, base_delay: float = 2.0) -> object:
    """Invoke ``fn`` with exponential backoff up to ``max_tries`` attempts."""
    last_err: Exception | None = None
    for attempt in range(1, max_tries + 1):
        try:
            return fn()
        except Exception as exc:
            last_err = exc
            if attempt == max_tries:
                break
            wait = base_delay * (2 ** (attempt - 1))
            print(f"  [retry {attempt}/{max_tries}] {label} failed ({type(exc).__name__}: {exc}); sleeping {wait:.1f}s")
            time.sleep(wait)
    raise RuntimeError(f"{label} failed after {max_tries} attempts: {last_err}") from last_err


def _decode_votable_strings(df: pd.DataFrame) -> pd.DataFrame:
    """Decode any byte-string object columns returned by VOTable parsing into UTF-8 text."""
    for col in df.columns:
        if df[col].dtype == object:
            df[col] = df[col].apply(
                lambda v: v.decode("utf-8", errors="replace") if isinstance(v, (bytes, bytearray)) else v
            )
    return df


def fetch_svo_murillo2026(force: bool = False) -> pd.DataFrame:
    """Download or load cached Murillo-Ojeda et al. (2026) 456-row SVO wdw7 catalog."""
    xml_path = RAW_DIR / "murillo_ojeda_2026_wdw7.xml"
    csv_path = RAW_DIR / "murillo_ojeda_2026_wdw7.csv"

    if csv_path.exists() and xml_path.exists() and not force:
        df = pd.read_csv(csv_path)
        assert len(df) == 456, f"Cached Murillo-Ojeda+26 row count {len(df)} != 456"
        print(f"[1/5] Using cached SVO wdw7 ({len(df)} rows): {csv_path}")
        return df

    print("[1/5] Downloading Murillo-Ojeda et al. (2026) 100 pc catalog from SVO wdw7...")

    def _download() -> bytes:
        """Fetch raw VOTABLE XML bytes from the SVO wdw7 endpoint and validate header."""
        r = requests.get(SVO_WDW7_URL, timeout=45)
        r.raise_for_status()
        if b"<VOTABLE" not in r.content[:500]:
            raise ValueError(f"Unexpected SVO response header: {r.text[:200]}")
        return r.content

    raw_bytes = _retry(_download, "SVO wdw7 download")
    assert isinstance(raw_bytes, (bytes, bytearray))
    xml_path.write_bytes(raw_bytes)

    tab = parse_single_table(io.BytesIO(raw_bytes)).to_table().to_pandas()
    tab = _decode_votable_strings(tab)
    assert "Gaia_id" in tab.columns, f"Missing Gaia_id in SVO wdw7 columns: {list(tab.columns)}"
    tab["Gaia_id"] = pd.to_numeric(tab["Gaia_id"], errors="raise").astype("int64")
    assert len(tab) == 456, f"Expected 456 rows in SVO wdw7, got {len(tab)}"
    tab.to_csv(csv_path, index=False)
    print(f"  Saved {len(tab)} SVO wdw7 rows -> {csv_path}")
    return tab


def _run_gaia_adql(adql: str, label: str) -> pd.DataFrame:
    """Execute an ADQL query against the ESA Gaia DR3 TAP server with retries."""
    def _query() -> pd.DataFrame:
        """Send a single HTTP POST query to ESA Gaia TAP and parse the CSV response."""
        r = requests.post(
            ESA_GAIA_TAP_URL,
            data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
            timeout=120,
        )
        r.raise_for_status()
        txt = r.text
        if txt.lstrip().startswith("<"):
            raise RuntimeError(f"ESA Gaia TAP error response: {txt[:350]}")
        if not txt.strip():
            raise RuntimeError("Empty response from ESA Gaia TAP")
        return pd.read_csv(io.StringIO(txt))

    df = _retry(_query, label, max_tries=5, base_delay=3.0)
    assert isinstance(df, pd.DataFrame)
    return df


def fetch_gaia_100pc_and_extras(m26_df: pd.DataFrame, force: bool = False) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Fetch the full 100 pc Gaia DR3 WD sample plus any M26/control sources outside the cut."""
    g_100_path = RAW_DIR / "gaia_100pc_wds.csv"
    g_extra_path = RAW_DIR / "gaia_extra_controls_m26.csv"
    union_path = RAW_DIR / "union_gaia_sources.csv"

    if g_100_path.exists() and not force:
        df_100 = pd.read_csv(g_100_path)
        print(f"[2/5] Using cached Gaia DR3 100 pc WDs ({len(df_100)} rows): {g_100_path}")
    else:
        print("[2/5] Querying ESA Gaia DR3 TAP for full 100 pc WD sample...")
        df_100 = _run_gaia_adql(GAIA_100PC_ADQL, "ESA Gaia DR3 100pc WDs")
        df_100["source_id"] = df_100["source_id"].astype("int64")
        df_100.to_csv(g_100_path, index=False)
        print(f"  Saved {len(df_100)} Gaia 100 pc WDs -> {g_100_path}")

    existing_ids = set(df_100["source_id"].astype("int64").tolist())
    m26_ids = set(m26_df["Gaia_id"].astype("int64").tolist())
    ctrl_ids = set(POSITIVE_CONTROLS.keys())
    needed_extra = sorted((m26_ids | ctrl_ids) - existing_ids)

    if g_extra_path.exists() and not force:
        df_extra = pd.read_csv(g_extra_path)
        have_extra = set(df_extra["source_id"].astype("int64").tolist()) if not df_extra.empty else set()
        if set(needed_extra).issubset(have_extra):
            print(f"  Using cached supplementary Gaia rows ({len(df_extra)} rows): {g_extra_path}")
        else:
            df_extra = pd.DataFrame()
    else:
        df_extra = pd.DataFrame()

    if needed_extra and df_extra.empty:
        print(f"  Fetching {len(needed_extra)} supplementary Gaia DR3 rows (controls / M26 outside base cut)...")
        chunks = [needed_extra[i : i + 250] for i in range(0, len(needed_extra), 250)]
        parts = []
        for idx, ch in enumerate(chunks, 1):
            id_str = ",".join(str(x) for x in ch)
            adql = f"SELECT {GAIA_COLS_SQL} FROM gaiadr3.gaia_source WHERE source_id IN ({id_str})"
            parts.append(_run_gaia_adql(adql, f"ESA Gaia supplementary chunk {idx}/{len(chunks)}"))
        df_extra = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame(columns=df_100.columns)
        if not df_extra.empty:
            df_extra["source_id"] = df_extra["source_id"].astype("int64")
        df_extra.to_csv(g_extra_path, index=False)
        print(f"  Saved {len(df_extra)} supplementary Gaia rows -> {g_extra_path}")
    elif not needed_extra and not g_extra_path.exists():
        df_extra = df_100.iloc[0:0].copy()
        df_extra.to_csv(g_extra_path, index=False)

    df_100["in_100pc_sample"] = True
    if not df_extra.empty:
        df_extra["in_100pc_sample"] = False
        union_all = pd.concat([df_100, df_extra], ignore_index=True)
    else:
        union_all = df_100.copy()

    union_all["source_id"] = union_all["source_id"].astype("int64")
    union_all = union_all.drop_duplicates(subset=["source_id"], keep="first").reset_index(drop=True)
    union_all["in_m26"] = union_all["source_id"].isin(m26_ids)
    union_all["control_name"] = union_all["source_id"].map(POSITIVE_CONTROLS).fillna("")
    union_all.to_csv(union_path, index=False)
    print(
        f"  Union Gaia sources: {len(union_all)} unique "
        f"(100pc={int(union_all['in_100pc_sample'].sum())}, M26={int(union_all['in_m26'].sum())}, "
        f"controls={int((union_all['control_name'] != '').sum())})"
    )
    return df_100, df_extra, union_all


def _datalab_query(sql: str, label: str, timeout: int = 45) -> pd.DataFrame:
    """Execute an ADQL query against NOIRLab Data Lab TAP with exponential-backoff retries."""
    def _post() -> pd.DataFrame:
        """Send a single HTTP POST query to NOIRLab Data Lab TAP and parse CSV output."""
        r = requests.post(
            DATALAB_TAP_URL,
            data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": sql},
            timeout=timeout,
        )
        r.raise_for_status()
        txt = r.text
        if txt.lstrip().startswith("<?xml"):
            raise RuntimeError(f"DataLab ADQL error response: {txt[:350]}")
        if not txt.strip():
            raise RuntimeError("Empty response from DataLab")
        return pd.read_csv(io.StringIO(txt))

    df = _retry(_post, label, max_tries=5, base_delay=2.0)
    assert isinstance(df, pd.DataFrame)
    return df


def _run_batched_datalab(
    source_ids: list[int],
    batch_dir: Path,
    sql_template: str,
    batch_size: int = 400,
    max_workers: int = 3,
    force: bool = False,
    label: str = "DataLab",
) -> pd.DataFrame:
    """Query NOIRLab Data Lab in parallel cached ID batches and concatenate all results."""
    batch_dir.mkdir(parents=True, exist_ok=True)
    batches = [source_ids[i : i + batch_size] for i in range(0, len(source_ids), batch_size)]
    n_batches = len(batches)
    print(f"  {label}: {len(source_ids)} IDs across {n_batches} batches (size={batch_size}, workers={max_workers})")

    todo: list[tuple[int, list[int], Path]] = []
    cached_paths: list[Path] = []
    for idx, ch in enumerate(batches):
        bpath = batch_dir / f"batch_{idx:04d}.csv"
        cached_paths.append(bpath)
        if bpath.exists() and not force:
            continue
        todo.append((idx, ch, bpath))

    print(f"    Cached batches: {n_batches - len(todo)}/{n_batches}; remaining: {len(todo)}")

    if todo:
        done_count = 0
        failed: list[tuple[int, str]] = []

        def _worker(item: tuple[int, list[int], Path]) -> tuple[int, int]:
            """Fetch one ID batch from Data Lab and atomically write its cache CSV."""
            b_idx, ch, out_p = item
            id_csv = ",".join(str(x) for x in ch)
            sql = sql_template.format(id_list=id_csv)
            df_b = _datalab_query(sql, f"{label} batch {b_idx:04d}")
            tmp_p = out_p.with_suffix(".tmp")
            df_b.to_csv(tmp_p, index=False)
            tmp_p.replace(out_p)
            return b_idx, len(df_b)

        with ThreadPoolExecutor(max_workers=max_workers) as pool:
            futs = [pool.submit(_worker, item) for item in todo]
            for fut in as_completed(futs):
                try:
                    b_idx, nrows = fut.result()
                    done_count += 1
                    if done_count % 5 == 0 or done_count == len(todo):
                        print(f"    {label} progress: {done_count}/{len(todo)} batches finished (last={b_idx:04d}, rows={nrows})")
                except Exception as exc:
                    failed.append((-1, str(exc)))

        if failed:
            raise RuntimeError(f"{label} had {len(failed)} failed batches; first error: {failed[0][1]}")

    frames = [pd.read_csv(p) for p in cached_paths]
    non_empty = [f for f in frames if not f.empty]
    if not non_empty:
        return frames[0].iloc[0:0].copy() if frames else pd.DataFrame()
    return pd.concat(non_empty, ignore_index=True)


def fetch_ls_dr10_matches(union_df: pd.DataFrame, force: bool = False) -> pd.DataFrame:
    """Cross-match the union Gaia WD sample against LS-DR10 Tractor with high-PM fallback."""
    out_path = RAW_DIR / "ls_dr10_tractor_matches.csv"
    if out_path.exists() and not force:
        df = pd.read_csv(out_path)
        print(f"[3/5] Using cached LS-DR10 Tractor matches ({len(df)} rows): {out_path}")
        return df

    print("[3/5] Querying NOIRLab Data Lab LS-DR10 Tractor matches...")
    sql_tpl = """
    SELECT x.id2 AS source_id, x.distance AS ls_sep_arcsec,
           t.ls_id, t.brickid, t.objid, t.brick_primary, t.type,
           t.ra AS ls_ra, t.dec AS ls_dec, t.ref_cat, t.ref_id,
           t.pmra AS ls_pmra, t.pmdec AS ls_pmdec, t.mjd_min, t.mjd_max,
           t.maskbits, t.wisemask_w1, t.wisemask_w2,
           t.flux_g, t.flux_ivar_g, t.flux_r, t.flux_ivar_r,
           t.flux_i, t.flux_ivar_i, t.flux_z, t.flux_ivar_z,
           t.flux_w1, t.flux_ivar_w1, t.flux_w2, t.flux_ivar_w2,
           t.snr_w1, t.snr_w2, t.nobs_w1, t.nobs_w2,
           t.fracflux_w1, t.fracflux_w2, t.rchisq_w1, t.rchisq_w2
    FROM ls_dr10.x1p5__tractor__gaia_dr3__gaia_source x
    JOIN ls_dr10.tractor t ON t.ls_id = x.id1
    WHERE t.brick_primary = 1 AND x.id2 IN ({id_list})
    """.strip()

    sids = union_df["source_id"].astype("int64").tolist()
    raw_df = _run_batched_datalab(
        sids,
        BATCH_LS_DIR,
        sql_tpl,
        batch_size=400,
        max_workers=3,
        force=force,
        label="LS-DR10 Tractor",
    )
    if not raw_df.empty:
        raw_df["source_id"] = raw_df["source_id"].astype("int64")
        raw_df["ref_id_num"] = pd.to_numeric(raw_df["ref_id"], errors="coerce").fillna(-1).astype("int64")
        raw_df["_not_exact_ref"] = (raw_df["ref_id_num"] != raw_df["source_id"]).astype(int)
        raw_df = raw_df.sort_values(["source_id", "_not_exact_ref", "ls_sep_arcsec"], ascending=[True, True, True])
        raw_df = raw_df.drop_duplicates(subset=["source_id"], keep="first").drop(columns=["_not_exact_ref", "ref_id_num"])
        raw_df["matched_via"] = "x1p5"

    # High-PM fallback (> 1000 mas/yr) missing from x1p5
    matched_ids = set(raw_df["source_id"].tolist()) if not raw_df.empty else set()
    pm_tot = np.hypot(union_df["pmra"].fillna(0.0), union_df["pmdec"].fillna(0.0))
    hipm = union_df[(pm_tot > 1000.0) & (~union_df["source_id"].isin(matched_ids))]
    fallback_rows = []
    if len(hipm) > 0:
        print(f"  Running high-PM LS-DR10 fallback for {len(hipm)} stars (>1000 mas/yr)...")
        for _, row in hipm.iterrows():
            sid = int(row["source_id"])
            ra0, dec0 = float(row["ra"]), float(row["dec"])
            d_ra = 0.002 / max(0.1, abs(np.cos(np.radians(dec0))))
            sql_fb = f"""
            SELECT {sid} AS source_id, 0.0 AS ls_sep_arcsec,
                   t.ls_id, t.brickid, t.objid, t.brick_primary, t.type,
                   t.ra AS ls_ra, t.dec AS ls_dec, t.ref_cat, t.ref_id,
                   t.pmra AS ls_pmra, t.pmdec AS ls_pmdec, t.mjd_min, t.mjd_max,
                   t.maskbits, t.wisemask_w1, t.wisemask_w2,
                   t.flux_g, t.flux_ivar_g, t.flux_r, t.flux_ivar_r,
                   t.flux_i, t.flux_ivar_i, t.flux_z, t.flux_ivar_z,
                   t.flux_w1, t.flux_ivar_w1, t.flux_w2, t.flux_ivar_w2,
                   t.snr_w1, t.snr_w2, t.nobs_w1, t.nobs_w2,
                   t.fracflux_w1, t.fracflux_w2, t.rchisq_w1, t.rchisq_w2
            FROM ls_dr10.tractor t
            WHERE t.brick_primary = 1 AND t.ref_id = {sid}
              AND t.ra BETWEEN {ra0 - d_ra} AND {ra0 + d_ra}
              AND t.dec BETWEEN {dec0 - 0.002} AND {dec0 + 0.002}
            """.strip()
            fb = _datalab_query(sql_fb, f"LS-DR10 high-PM fallback {sid}")
            if not fb.empty:
                fb["ls_sep_arcsec"] = angular_separation_arcsec(ra0, dec0, fb["ls_ra"], fb["ls_dec"])
                fb = fb.sort_values("ls_sep_arcsec").head(1).copy()
                fb["matched_via"] = "high_pm_fallback"
                fallback_rows.append(fb)

    if fallback_rows:
        raw_df = pd.concat([raw_df] + fallback_rows, ignore_index=True)
        print(f"  High-PM fallback recovered {len(fallback_rows)} LS-DR10 matches.")

    raw_df.to_csv(out_path, index=False)
    print(f"  Saved {len(raw_df)} unique LS-DR10 matches -> {out_path}")
    return raw_df


def fetch_catwise_matches(union_df: pd.DataFrame, force: bool = False) -> pd.DataFrame:
    """Cross-match the union Gaia WD sample against CatWISE2020 with high-PM epoch propagation."""
    out_path = RAW_DIR / "catwise2020_matches.csv"
    if out_path.exists() and not force:
        df = pd.read_csv(out_path)
        print(f"[4/5] Using cached CatWISE2020 matches ({len(df)} rows): {out_path}")
        return df

    print("[4/5] Querying NOIRLab Data Lab CatWISE2020 matches...")
    sql_tpl = """
    SELECT x.id2 AS source_id, x.distance AS cw_sep_arcsec,
           c.source_id AS cw_source_id, c.ra AS cw_ra, c.dec AS cw_dec,
           c.ra_pm AS cw_ra_pm, c.dec_pm AS cw_dec_pm,
           c.pmra AS cw_pmra, c.pmdec AS cw_pmdec,
           c.sigpmra AS cw_sigpmra, c.sigpmdec AS cw_sigpmdec,
           c.w1mpro, c.w1sigmpro, c.w2mpro, c.w2sigmpro,
           c.w1mpro_pm, c.w1sigmpro_pm, c.w2mpro_pm, c.w2sigmpro_pm,
           c.w1snr, c.w2snr, c.w1snr_pm, c.w2snr_pm,
           c.w1rchi2, c.w2rchi2, c.ab_flags, c.cc_flags, c.meanobsmjd
    FROM catwise2020.x1p5__main__gaia_dr3__gaia_source x
    JOIN catwise2020.main c ON c.source_id = x.id1
    WHERE x.id2 IN ({id_list})
    """.strip()

    sids = union_df["source_id"].astype("int64").tolist()
    raw_df = _run_batched_datalab(
        sids,
        BATCH_CW_DIR,
        sql_tpl,
        batch_size=400,
        max_workers=3,
        force=force,
        label="CatWISE2020",
    )
    if not raw_df.empty:
        raw_df["source_id"] = raw_df["source_id"].astype("int64")
        raw_df = raw_df.sort_values(["source_id", "cw_sep_arcsec"], ascending=[True, True])
        raw_df = raw_df.drop_duplicates(subset=["source_id"], keep="first").reset_index(drop=True)
        raw_df["matched_via"] = "x1p5"

    # High-PM fallback (> 1000 mas/yr) propagated to CatWISE PM epoch MJD 57170.0
    matched_ids = set(raw_df["source_id"].tolist()) if not raw_df.empty else set()
    pm_tot = np.hypot(union_df["pmra"].fillna(0.0), union_df["pmdec"].fillna(0.0))
    hipm = union_df[(pm_tot > 1000.0) & (~union_df["source_id"].isin(matched_ids))]
    fallback_rows = []
    if len(hipm) > 0:
        print(f"  Running high-PM CatWISE2020 fallback for {len(hipm)} stars (>1000 mas/yr)...")
        for _, row in hipm.iterrows():
            sid = int(row["source_id"])
            ra_cw, dec_cw = propagate_ra_dec(
                float(row["ra"]),
                float(row["dec"]),
                float(row["pmra"]),
                float(row["pmdec"]),
                GAIA_DR3_EPOCH_MJD,
                CATWISE2020_PM_EPOCH_MJD,
            )
            box = 0.002
            d_ra = box / max(0.1, abs(np.cos(np.radians(dec_cw))))
            if ra_cw - d_ra < 0.0 or ra_cw + d_ra >= 360.0:
                ra_cond = f"(c.ra >= {(ra_cw - d_ra) % 360.0} OR c.ra <= {(ra_cw + d_ra) % 360.0})"
            else:
                ra_cond = f"(c.ra BETWEEN {ra_cw - d_ra} AND {ra_cw + d_ra})"

            sql_fb = f"""
            SELECT {sid} AS source_id, 0.0 AS cw_sep_arcsec,
                   c.source_id AS cw_source_id, c.ra AS cw_ra, c.dec AS cw_dec,
                   c.ra_pm AS cw_ra_pm, c.dec_pm AS cw_dec_pm,
                   c.pmra AS cw_pmra, c.pmdec AS cw_pmdec,
                   c.sigpmra AS cw_sigpmra, c.sigpmdec AS cw_sigpmdec,
                   c.w1mpro, c.w1sigmpro, c.w2mpro, c.w2sigmpro,
                   c.w1mpro_pm, c.w1sigmpro_pm, c.w2mpro_pm, c.w2sigmpro_pm,
                   c.w1snr, c.w2snr, c.w1snr_pm, c.w2snr_pm,
                   c.w1rchi2, c.w2rchi2, c.ab_flags, c.cc_flags, c.meanobsmjd
            FROM catwise2020.main c
            WHERE {ra_cond}
              AND c.dec BETWEEN {max(-90.0, dec_cw - box)} AND {min(90.0, dec_cw + box)}
            """.strip()
            fb = _datalab_query(sql_fb, f"CatWISE high-PM fallback {sid}")
            if not fb.empty:
                ra_ref = fb["cw_ra_pm"].where(fb["cw_ra_pm"].notna(), fb["cw_ra"])
                dec_ref = fb["cw_dec_pm"].where(fb["cw_dec_pm"].notna(), fb["cw_dec"])
                fb["cw_sep_arcsec"] = angular_separation_arcsec(ra_cw, dec_cw, ra_ref, dec_ref)
                fb = fb[fb["cw_sep_arcsec"] <= 3.0].sort_values("cw_sep_arcsec").head(1).copy()
                if not fb.empty:
                    fb["matched_via"] = "high_pm_fallback"
                    fallback_rows.append(fb)

    if fallback_rows:
        raw_df = pd.concat([raw_df] + fallback_rows, ignore_index=True)
        print(f"  High-PM fallback recovered {len(fallback_rows)} CatWISE2020 matches.")

    raw_df.to_csv(out_path, index=False)
    print(f"  Saved {len(raw_df)} unique CatWISE2020 matches -> {out_path}")
    return raw_df


def main() -> None:
    """Acquire and cache SVO wdw7, Gaia DR3 100 pc WDs, LS-DR10 Tractor, and CatWISE2020 tables."""
    parser = argparse.ArgumentParser(description="Fetch Color #2 catalogs (SVO, Gaia DR3, LS-DR10, CatWISE2020)")
    parser.add_argument("--force", action="store_true", help="Re-download even if cached files exist")
    args = parser.parse_args()

    RAW_DIR.mkdir(parents=True, exist_ok=True)
    m26_df = fetch_svo_murillo2026(force=args.force)
    _, _, union_df = fetch_gaia_100pc_and_extras(m26_df, force=args.force)
    ls_df = fetch_ls_dr10_matches(union_df, force=args.force)
    cw_df = fetch_catwise_matches(union_df, force=args.force)

    print("[5/5] Phase 1 Data Acquisition Summary:")
    print(f"  SVO wdw7 (Murillo-Ojeda+26): {len(m26_df)}")
    print(f"  Union Gaia sources:          {len(union_df)}")
    print(f"  LS-DR10 Tractor matched:     {len(ls_df)} ({100.0 * len(ls_df) / max(1, len(union_df)):.1f}%)")
    print(f"  CatWISE2020 matched:         {len(cw_df)} ({100.0 * len(cw_df) / max(1, len(union_df)):.1f}%)")


if __name__ == "__main__":
    main()
