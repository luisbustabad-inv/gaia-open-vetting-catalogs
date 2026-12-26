"""Step 1: Fetch and cache Gaia DR3 100 pc WDs (18-slice ESA TAP), Murillo-Ojeda+26 (SVO wdw7),
Legacy Survey DR10 Tractor (+ 17-epoch WISE LCs & 6" neighbors via cat.fits), and CatWISE2020
(via VizieR CfA/IDIA batch POSTs).

Idempotent, resumable, and incremental: existing v1.0 matches and per-batch checkpoints are
reused automatically, and only missing source_ids are fetched for v1.1 (N = 22,932).
All 64-bit ID columns (source_id, ls_id, brickid, objid, ref_id) are stored as pure digit strings.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import datetime
import hashlib
import io
import json
from pathlib import Path
import sys
import threading
import time
from typing import Any, Callable

from astropy.io import fits
from astropy.io.votable import parse_single_table
import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from c002_wd_ir.src.wd_ir_math import (
    CATWISE2020_PM_EPOCH_MJD,
    GAIA_DR3_EPOCH_MJD,
    angular_separation_arcsec,
    propagate_ra_dec,
)

C2_DIR = Path(__file__).resolve().parents[1]
RAW_DIR = C2_DIR / "data" / "raw"
PROC_DIR = C2_DIR / "data" / "processed"
GAIA_SLICES_DIR = RAW_DIR / "gaia_slices"
BATCH_LS_V11_DIR = RAW_DIR / "batches_ls10_v1_1"
BATCH_CW_V11_DIR = RAW_DIR / "batches_cw_v1_1"

SVO_WDW7_URL = "http://svocats.cab.inta-csic.es/wdw7/cs.php?RA=0&DEC=0&SR=180&VERB=2"
ESA_GAIA_TAP_URL = "https://gea.esac.esa.int/tap-server/tap/sync"
VIZIER_CW_URLS = (
    "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
    "https://vizier.idia.ac.za/viz-bin/asu-tsv",
)
LS_CAT_FITS_URL = "https://www.legacysurvey.org/viewer/ls-dr10/cat.fits"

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

GAIA_100PC_WHERE = """
parallax >= 10.0
  AND (parallax - 3.0 * parallax_error) >= 10.0
  AND parallax_over_error >= 10.0
  AND phot_bp_mean_flux_over_error >= 10.0
  AND phot_rp_mean_flux_over_error >= 10.0
  AND bp_rp BETWEEN -0.8 AND 2.5
  AND (phot_g_mean_mag + 5.0 * LOG10(parallax) - 10.0) > (6.0 + 5.0 * bp_rp)
""".strip()

LS_MATCH_COLS = [
    "source_id", "ls_sep_arcsec", "ls_id", "brickid", "objid", "brick_primary", "type",
    "ls_ra", "ls_dec", "ref_cat", "ref_id", "ls_pmra", "ls_pmdec", "mjd_min", "mjd_max",
    "maskbits", "wisemask_w1", "wisemask_w2", "flux_g", "flux_ivar_g", "flux_r", "flux_ivar_r",
    "flux_i", "flux_ivar_i", "flux_z", "flux_ivar_z", "flux_w1", "flux_ivar_w1",
    "flux_w2", "flux_ivar_w2", "snr_w1", "snr_w2", "nobs_w1", "nobs_w2",
    "fracflux_w1", "fracflux_w2", "rchisq_w1", "rchisq_w2", "matched_via",
]
CW_MATCH_COLS = [
    "source_id", "cw_sep_arcsec", "cw_source_id", "cw_ra", "cw_dec", "cw_ra_pm", "cw_dec_pm",
    "cw_pmra", "cw_pmdec", "cw_sigpmra", "cw_sigpmdec", "w1mpro", "w1sigmpro", "w2mpro",
    "w2sigmpro", "w1mpro_pm", "w1sigmpro_pm", "w2mpro_pm", "w2sigmpro_pm", "w1snr", "w2snr",
    "w1snr_pm", "w2snr_pm", "w1rchi2", "w2rchi2", "ab_flags", "cc_flags", "meanobsmjd", "matched_via",
]
NBR_COLS = [
    "source_id", "n_opt_neighbors_6arcsec", "nearest_neighbor_arcsec",
    "nearest_neighbor_type", "max_neighbor_w1_flux", "neighbor_w1_to_target_ratio",
]

_THREAD_LOCAL = threading.local()


def _get_session() -> requests.Session:
    """Return a thread-local HTTP session for pooled keep-alive requests."""
    sess = getattr(_THREAD_LOCAL, "session", None)
    if sess is None:
        sess = requests.Session()
        _THREAD_LOCAL.session = sess
    return sess


def _clean_int_id_str(val: Any) -> str:
    """Normalize an integer ID value into a pure digit string without .0 or scientific notation."""
    if val is None or (isinstance(val, float) and not np.isfinite(val)):
        return ""
    s = str(val).strip()
    if s in ("", "nan", "NaN", "None", "<NA>"):
        return ""
    if s.endswith(".0"):
        s = s[:-2]
    return s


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
            wait = min(base_delay * (2 ** (attempt - 1)), 25.0)
            print(f"  [retry {attempt}/{max_tries}] {label} failed ({type(exc).__name__}: {str(exc)[:100]}); sleeping {wait:.1f}s", flush=True)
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
        df = pd.read_csv(csv_path, dtype={"Gaia_id": str})
        assert len(df) == 456, f"Cached Murillo-Ojeda+26 row count {len(df)} != 456"
        print(f"[1/5] Using cached SVO wdw7 ({len(df)} rows): {csv_path}", flush=True)
        return df

    print("[1/5] Downloading Murillo-Ojeda et al. (2026) 100 pc catalog from SVO wdw7...", flush=True)

    def _download() -> bytes:
        r = requests.get(SVO_WDW7_URL, timeout=45)
        r.raise_for_status()
        if b"<VOTABLE" not in r.content[:500]:
            raise ValueError(f"Unexpected SVO response header: {r.text[:200]}")
        return r.content

    raw_bytes = _retry(_download, "SVO wdw7 download")
    assert isinstance(raw_bytes, (bytes, bytearray))
    xml_path.write_bytes(raw_bytes)
    tab = _decode_votable_strings(parse_single_table(io.BytesIO(raw_bytes)).to_table().to_pandas())
    tab["Gaia_id"] = tab["Gaia_id"].apply(_clean_int_id_str)
    assert len(tab) == 456, f"Expected 456 rows in SVO wdw7, got {len(tab)}"
    tab.to_csv(csv_path, index=False)
    print(f"  Saved {len(tab)} SVO wdw7 rows -> {csv_path}", flush=True)
    return tab


def _run_gaia_adql(adql: str, label: str) -> pd.DataFrame:
    """Execute an ADQL query against the ESA Gaia DR3 TAP server with retries."""
    def _query() -> pd.DataFrame:
        r = requests.post(
            ESA_GAIA_TAP_URL,
            data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "MAXREC": "50000", "QUERY": adql},
            timeout=120,
        )
        r.raise_for_status()
        if r.text.lstrip().startswith("<") or not r.text.strip():
            raise RuntimeError(f"ESA Gaia TAP error response: {r.text[:250]}")
        return pd.read_csv(io.StringIO(r.text), dtype={"source_id": str})

    df = _retry(_query, label, max_tries=8, base_delay=3.0)
    assert isinstance(df, pd.DataFrame)
    return df


def fetch_gaia_100pc_and_extras(m26_df: pd.DataFrame, force: bool = False) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Fetch the complete 18-slice cached Gaia DR3 100 pc WD sample plus any M26/control extras."""
    g_100_path = RAW_DIR / "gaia_100pc_wds.csv"
    g_extra_path = RAW_DIR / "gaia_extra_controls_m26.csv"
    union_path = RAW_DIR / "union_gaia_sources.csv"
    prov_path = PROC_DIR / "c002_query_provenance.json"
    PROC_DIR.mkdir(parents=True, exist_ok=True)

    if g_100_path.exists() and not force:
        df_100 = pd.read_csv(g_100_path, dtype={"source_id": str})
        df_100["source_id"] = df_100["source_id"].apply(_clean_int_id_str)
        print(f"[2/5] Using cached Gaia DR3 100 pc WDs ({len(df_100)} rows): {g_100_path}", flush=True)
    else:
        print("[2/5] Querying ESA Gaia DR3 TAP in 18 cached declination slices...", flush=True)
        GAIA_SLICES_DIR.mkdir(parents=True, exist_ok=True)
        meta_p = GAIA_SLICES_DIR / "slices_meta.json"
        meta = json.loads(meta_p.read_text(encoding="utf-8")) if meta_p.exists() and not force else {}
        parts, slice_counts = [], []
        for lo in range(-90, 90, 10):
            hi = lo + 10
            key = f"{lo:+03d}_{hi:+03d}"
            s_path = GAIA_SLICES_DIR / f"slice_{key}.csv"
            if s_path.exists() and key in meta and not force:
                df_s = pd.read_csv(s_path, dtype={"source_id": str})
                parts.append(df_s)
                slice_counts.append(meta[key])
                continue
            op_hi = "<=" if hi == 90 else "<"
            clause = f"{GAIA_100PC_WHERE} AND dec >= {lo} AND dec {op_hi} {hi}"
            n_exp = int(_run_gaia_adql(f"SELECT COUNT(*) AS n FROM gaiadr3.gaia_source WHERE {clause}", f"count {key}").iloc[0, 0])
            df_s = _run_gaia_adql(f"SELECT {GAIA_COLS_SQL} FROM gaiadr3.gaia_source WHERE {clause}", f"slice {key}")
            assert len(df_s) == n_exp, f"Slice {key} mismatch: {len(df_s)} != {n_exp}"
            df_s["source_id"] = df_s["source_id"].apply(_clean_int_id_str)
            df_s.to_csv(s_path, index=False)
            rec = {"dec_lo": lo, "dec_hi": hi, "expected_n": n_exp, "actual_n": len(df_s), "source": "ESA"}
            meta[key] = rec
            meta_p.write_text(json.dumps(meta, indent=2), encoding="utf-8")
            parts.append(df_s)
            slice_counts.append(rec)
        df_100 = pd.concat(parts, ignore_index=True).sort_values("source_id").reset_index(drop=True)
        assert df_100["source_id"].is_unique, "Duplicate source_ids in Gaia 100pc slices!"
        df_100.to_csv(g_100_path, index=False)
        ids_sorted = sorted(df_100["source_id"].tolist())
        sha_ids = hashlib.sha256(("\n".join(ids_sorted) + "\n").encode("utf-8")).hexdigest()
        m26_in = len(set(m26_df["Gaia_id"].apply(_clean_int_id_str)) & set(ids_sorted))
        prov = {
            "catalog": "c002_wd_ir_v1.1",
            "utc_timestamp": datetime.datetime.now(datetime.timezone.utc).isoformat(),
            "primary_service": ESA_GAIA_TAP_URL,
            "adql_base": f"SELECT {GAIA_COLS_SQL} FROM gaiadr3.gaia_source WHERE {GAIA_100PC_WHERE}",
            "n_slices": len(slice_counts),
            "total_expected": sum(s["expected_n"] for s in slice_counts),
            "total_actual": len(df_100),
            "m26_456_included": m26_in,
            "source_ids_sha256": sha_ids,
            "slices": slice_counts,
        }
        prov_path.write_text(json.dumps(prov, indent=2), encoding="utf-8")

    existing_ids = set(df_100["source_id"].tolist())
    m26_ids = set(m26_df["Gaia_id"].apply(_clean_int_id_str).tolist())
    ctrl_ids = {str(k) for k in POSITIVE_CONTROLS.keys()}
    needed_extra = sorted((m26_ids | ctrl_ids) - existing_ids)

    if g_extra_path.exists() and not force:
        df_extra = pd.read_csv(g_extra_path, dtype={"source_id": str})
        df_extra["source_id"] = df_extra["source_id"].apply(_clean_int_id_str)
        have_extra = set(df_extra["source_id"].tolist()) if not df_extra.empty else set()
        if not set(needed_extra).issubset(have_extra):
            df_extra = pd.DataFrame()
    else:
        df_extra = pd.DataFrame()

    if needed_extra and df_extra.empty:
        print(f"  Fetching {len(needed_extra)} supplementary Gaia DR3 rows...", flush=True)
        chunks = [needed_extra[i : i + 250] for i in range(0, len(needed_extra), 250)]
        parts = [_run_gaia_adql(f"SELECT {GAIA_COLS_SQL} FROM gaiadr3.gaia_source WHERE source_id IN ({','.join(ch)})", f"extra {idx}") for idx, ch in enumerate(chunks, 1)]
        df_extra = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame(columns=df_100.columns)
        df_extra["source_id"] = df_extra["source_id"].apply(_clean_int_id_str)
        df_extra.to_csv(g_extra_path, index=False)
    elif not needed_extra and not g_extra_path.exists():
        df_extra = df_100.iloc[0:0].copy()
        df_extra.to_csv(g_extra_path, index=False)

    df_100["in_100pc_sample"] = True
    if not df_extra.empty:
        df_extra = df_extra[df_extra["source_id"].isin(needed_extra)].copy()
        df_extra["in_100pc_sample"] = False
        union_all = pd.concat([df_100, df_extra], ignore_index=True)
    else:
        union_all = df_100.copy()

    union_all["source_id"] = union_all["source_id"].apply(_clean_int_id_str)
    union_all = union_all.drop_duplicates(subset=["source_id"], keep="first").reset_index(drop=True)
    union_all["in_m26"] = union_all["source_id"].isin(m26_ids)
    ctrl_map_str = {str(k): v for k, v in POSITIVE_CONTROLS.items()}
    union_all["control_name"] = union_all["source_id"].map(ctrl_map_str).fillna("")
    union_all.to_csv(union_path, index=False)
    print(
        f"  Union Gaia sources: {len(union_all)} unique "
        f"(100pc={int(union_all['in_100pc_sample'].sum())}, M26={int(union_all['in_m26'].sum())}, "
        f"controls={int((union_all['control_name'] != '').sum())})",
        flush=True,
    )
    return df_100, df_extra, union_all


def _parse_vizier_tsv(txt: str) -> pd.DataFrame:
    """Parse a VizieR asu-tsv response into a DataFrame, ignoring comment/unit/rule lines."""
    lines = [l for l in txt.splitlines() if l.strip() and not l.startswith("#")]
    if len(lines) < 3:
        return pd.DataFrame()
    header = [h.strip() for h in lines[0].split("\t")]
    data_lines = [l for l in lines[2:] if not l.startswith("---")]
    if not data_lines:
        return pd.DataFrame(columns=header)
    return pd.read_csv(io.StringIO("\n".join([lines[0]] + data_lines)), sep="\t", dtype=str, keep_default_na=False)


def _fetch_cw_batch(batch_idx: int, targets: list[dict[str, Any]], out_p: Path) -> int:
    """Query VizieR CfA/IDIA for one batch of up to 200 PM-propagated CatWISE2020 targets."""
    pos_lines = [f"{t['ra_cw']:.7f} {t['dec_cw']:.7f}" for t in targets]
    pos_blob = "\n".join(pos_lines) + "\n"
    out_cols = [
        "_r", "objID", "RA_ICRS", "DE_ICRS", "RAPMdeg", "DEPMdeg",
        "pmRA", "pmDE", "e_pmRA", "e_pmDE",
        "W1mproPM", "e_W1mproPM", "W2mproPM", "e_W2mproPM",
        "snrW1pm", "snrW2pm", "chi2W1pm", "chi2W2pm",
        "abf", "ccf", "MJD",
    ]
    data = {
        "-source": "II/365/catwise",
        "-c.rs": "3.0",
        "-out": ",".join(out_cols),
        "-out.max": "5000",
        "-oc.form": "dec",
    }
    raw_df = None
    last_err: Exception | None = None
    for attempt in range(1, 7):
        url = VIZIER_CW_URLS[(attempt - 1) % len(VIZIER_CW_URLS)]
        try:
            r = _get_session().post(
                url,
                data=data,
                files={"-c": ("coords.txt", pos_blob, "text/plain")},
                timeout=90,
            )
            r.raise_for_status()
            if "VizieR Astronomical Server" not in r.text[:300] and "#RESOURCE" not in r.text[:2500]:
                raise RuntimeError(f"Unexpected VizieR response from {url}")
            raw_df = _parse_vizier_tsv(r.text)
            break
        except Exception as exc:
            last_err = exc
            time.sleep(min(2.0 * attempt, 15.0))
    if raw_df is None:
        raise RuntimeError(f"CatWISE batch {batch_idx:04d} failed: {last_err}")

    rows: list[dict[str, Any]] = []
    if not raw_df.empty and "RA_ICRS" in raw_df.columns:
        cw_ra_pm = pd.to_numeric(raw_df.get("RAPMdeg", ""), errors="coerce").to_numpy(dtype=np.float64)
        cw_dec_pm = pd.to_numeric(raw_df.get("DEPMdeg", ""), errors="coerce").to_numpy(dtype=np.float64)
        cw_ra = pd.to_numeric(raw_df.get("RA_ICRS", ""), errors="coerce").to_numpy(dtype=np.float64)
        cw_dec = pd.to_numeric(raw_df.get("DE_ICRS", ""), errors="coerce").to_numpy(dtype=np.float64)
        ref_ra = np.where(np.isfinite(cw_ra_pm), cw_ra_pm, cw_ra)
        ref_dec = np.where(np.isfinite(cw_dec_pm), cw_dec_pm, cw_dec)

        for tgt in targets:
            ra0, dec0 = tgt["ra_cw"], tgt["dec_cw"]
            ddec = np.abs(ref_dec - dec0)
            cand_idx = np.flatnonzero(ddec <= 0.0012)
            if len(cand_idx) == 0:
                continue
            seps = angular_separation_arcsec(ra0, dec0, ref_ra[cand_idx], ref_dec[cand_idx])
            j = int(np.argmin(seps))
            sep_min = float(seps[j])
            if not np.isfinite(sep_min) or sep_min > 3.0:
                continue
            r_row = raw_df.iloc[int(cand_idx[j])]

            def _num(col: str) -> float:
                v = str(r_row.get(col, "")).strip()
                try:
                    return float(v) if v != "" else np.nan
                except ValueError:
                    return np.nan

            w1p, e_w1p, snr1p = _num("W1mproPM"), _num("e_W1mproPM"), _num("snrW1pm")
            w2p, e_w2p, snr2p = _num("W2mproPM"), _num("e_W2mproPM"), _num("snrW2pm")
            rows.append({
                "source_id": tgt["source_id"],
                "cw_sep_arcsec": round(sep_min, 5),
                "cw_source_id": str(r_row.get("objID", "")).strip(),
                "cw_ra": _num("RA_ICRS"),
                "cw_dec": _num("DE_ICRS"),
                "cw_ra_pm": _num("RAPMdeg"),
                "cw_dec_pm": _num("DEPMdeg"),
                "cw_pmra": _num("pmRA"),
                "cw_pmdec": _num("pmDE"),
                "cw_sigpmra": _num("e_pmRA"),
                "cw_sigpmdec": _num("e_pmDE"),
                "w1mpro": w1p,
                "w1sigmpro": e_w1p,
                "w2mpro": w2p,
                "w2sigmpro": e_w2p,
                "w1mpro_pm": w1p,
                "w1sigmpro_pm": e_w1p,
                "w2mpro_pm": w2p,
                "w2sigmpro_pm": e_w2p,
                "w1snr": snr1p,
                "w2snr": snr2p,
                "w1snr_pm": snr1p,
                "w2snr_pm": snr2p,
                "w1rchi2": _num("chi2W1pm"),
                "w2rchi2": _num("chi2W2pm"),
                "ab_flags": str(r_row.get("abf", "")).strip(),
                "cc_flags": str(r_row.get("ccf", "")).strip(),
                "meanobsmjd": _num("MJD"),
                "matched_via": "vizier_cfa_3arcsec",
            })

    out_df = pd.DataFrame(rows, columns=CW_MATCH_COLS)
    tmp = out_p.with_suffix(".tmp")
    out_df.to_csv(tmp, index=False)
    tmp.replace(out_p)
    return len(out_df)


def fetch_catwise_incremental(union_df: pd.DataFrame, force: bool = False) -> pd.DataFrame:
    """Incrementally fetch CatWISE2020 matches via VizieR CfA/IDIA for any missing source_ids."""
    out_path = RAW_DIR / "catwise2020_matches.csv"
    v10_ids_p = RAW_DIR / "gaia_100pc_wds_v1_0_16385_ids.txt"
    if out_path.exists():
        existing = pd.read_csv(out_path, dtype={"source_id": str, "cw_source_id": str, "ab_flags": str, "cc_flags": str, "matched_via": str})
        existing["source_id"] = existing["source_id"].apply(_clean_int_id_str)
    else:
        existing = pd.DataFrame(columns=CW_MATCH_COLS)

    # Only query source_ids not yet attempted (i.e. new in v1.1 beyond the v1.0 16,385 census)
    already_queried = set(existing["source_id"].tolist())
    if v10_ids_p.exists() and not force:
        already_queried |= {l.strip() for l in v10_ids_p.read_text(encoding="utf-8").splitlines() if l.strip()}
    missing_df = union_df[~union_df["source_id"].isin(already_queried)].copy().reset_index(drop=True)
    print(f"[4/5] CatWISE2020 incremental: existing={len(existing)}, already_covered={len(already_queried)}, to_query={len(missing_df)}", flush=True)

    if not missing_df.empty:
        BATCH_CW_V11_DIR.mkdir(parents=True, exist_ok=True)
        ra_cw, dec_cw = propagate_ra_dec(
            missing_df["ra"].to_numpy(dtype=np.float64),
            missing_df["dec"].to_numpy(dtype=np.float64),
            missing_df["pmra"].fillna(0.0).to_numpy(dtype=np.float64),
            missing_df["pmdec"].fillna(0.0).to_numpy(dtype=np.float64),
            GAIA_DR3_EPOCH_MJD,
            CATWISE2020_PM_EPOCH_MJD,
        )
        targets = [
            {"source_id": sid, "ra_cw": float(r), "dec_cw": float(d)}
            for sid, r, d in zip(missing_df["source_id"].tolist(), ra_cw, dec_cw)
        ]
        bsize = 200
        batches = [targets[i : i + bsize] for i in range(0, len(targets), bsize)]
        cached_paths: list[Path] = []
        todo: list[tuple[int, list[dict[str, Any]], Path]] = []
        for idx, ch in enumerate(batches):
            bp = BATCH_CW_V11_DIR / f"cw_batch_{idx:04d}.csv"
            cached_paths.append(bp)
            if not (bp.exists() and not force):
                todo.append((idx, ch, bp))
        print(f"  CatWISE batches: {len(batches) - len(todo)}/{len(batches)} cached, {len(todo)} todo", flush=True)
        if todo:
            done = 0
            with ThreadPoolExecutor(max_workers=4) as pool:
                futs = {pool.submit(_fetch_cw_batch, i, ch, bp): i for i, ch, bp in todo}
                for fut in as_completed(futs):
                    fut.result()
                    done += 1
                    if done % 5 == 0 or done == len(todo):
                        print(f"    CatWISE progress: {done}/{len(todo)} batches", flush=True)
        new_frames = [pd.read_csv(p, dtype={"source_id": str, "cw_source_id": str, "ab_flags": str, "cc_flags": str, "matched_via": str}) for p in cached_paths]
        new_nonempty = [f for f in new_frames if not f.empty]
        if new_nonempty:
            merged = pd.concat([existing] + new_nonempty, ignore_index=True)
            merged["source_id"] = merged["source_id"].apply(_clean_int_id_str)
            merged = merged.sort_values(["source_id", "cw_sep_arcsec"], ascending=[True, True])
            merged = merged.drop_duplicates(subset=["source_id"], keep="first").reset_index(drop=True)
            merged.to_csv(out_path, index=False)
            existing = merged
            print(f"  Saved {len(existing)} total CatWISE2020 matches -> {out_path}", flush=True)
    return existing


def _fetch_one_ls10_fits(tgt: dict[str, Any]) -> tuple[dict[str, Any] | None, dict[str, Any], dict[str, Any] | None]:
    """Fetch LS-DR10 cat.fits around one target, returning (match_row, nbr_row, wise_lc_row)."""
    sid = tgt["source_id"]
    ra0, dec0 = tgt["ra"], tgt["dec"]
    pm_tot = tgt["pm_tot"]
    half_box = 6.5 / 3600.0
    d_ra = half_box / max(0.1, abs(np.cos(np.radians(dec0))))
    params = {
        "ralo": f"{ra0 - d_ra:.6f}",
        "rahi": f"{ra0 + d_ra:.6f}",
        "declo": f"{max(-90.0, dec0 - half_box):.6f}",
        "dechi": f"{min(90.0, dec0 + half_box):.6f}",
    }
    raw_bytes = None
    for attempt in range(1, 5):
        try:
            r = _get_session().get(LS_CAT_FITS_URL, params=params, timeout=35)
            if r.status_code == 204 or (r.status_code == 200 and len(r.content) < 500):
                raw_bytes = b""
                break
            r.raise_for_status()
            if r.content[:6] != b"SIMPLE":
                raise RuntimeError(f"Non-FITS response len={len(r.content)}")
            raw_bytes = r.content
            break
        except Exception:
            if attempt < 4:
                time.sleep(1.0 * attempt)

    empty_nbr = {
        "source_id": sid,
        "n_opt_neighbors_6arcsec": 0,
        "nearest_neighbor_arcsec": np.nan,
        "nearest_neighbor_type": "",
        "max_neighbor_w1_flux": np.nan,
        "neighbor_w1_to_target_ratio": np.nan,
    }
    if not raw_bytes:
        return None, empty_nbr, None

    try:
        with fits.open(io.BytesIO(raw_bytes)) as hdul:
            if len(hdul) < 2 or hdul[1].data is None or len(hdul[1].data) == 0:
                return None, empty_nbr, None
            dat = hdul[1].data
            names = set(hdul[1].columns.names or [])
    except Exception:
        return None, empty_nbr, None

    if "brick_primary" in names:
        prim = np.asarray(dat["brick_primary"], dtype=int) == 1
        dat = dat[prim]
    if len(dat) == 0:
        return None, empty_nbr, None

    l_ra = np.asarray(dat["ra"], dtype=np.float64)
    l_dec = np.asarray(dat["dec"], dtype=np.float64)
    seps = angular_separation_arcsec(ra0, dec0, l_ra, l_dec)
    ref_ids = np.asarray(dat["ref_id"], dtype=np.int64) if "ref_id" in names else np.zeros(len(dat), dtype=np.int64)
    sid_int = int(sid)
    exact_ref = ref_ids == sid_int

    max_rad = 3.0 if pm_tot > 1000.0 else 1.5
    if np.any(exact_ref):
        cand_idx = np.flatnonzero(exact_ref)
        best_i = int(cand_idx[np.argmin(seps[cand_idx])])
        matched_via = "catfits_ref_id"
    else:
        cand_idx = np.flatnonzero(seps <= max_rad)
        if len(cand_idx) == 0:
            best_i = -1
            matched_via = ""
        else:
            best_i = int(cand_idx[np.argmin(seps[cand_idx])])
            matched_via = "catfits_high_pm" if pm_tot > 1000.0 else "catfits_1p5"

    def _get(idx: int, col: str, default: Any = np.nan) -> Any:
        if col not in names:
            return default
        v = dat[col][idx]
        return v.decode("utf-8", errors="replace").strip() if isinstance(v, (bytes, bytearray)) else v

    match_row: dict[str, Any] | None = None
    wise_lc_row: dict[str, Any] | None = None
    target_w1_flux = np.nan
    nbr_mask = seps <= 6.0

    if best_i >= 0:
        nbr_mask[best_i] = False
        rel = int(_get(best_i, "release", 10000))
        brk = int(_get(best_i, "brickid", 0))
        obj = int(_get(best_i, "objid", 0))
        ls_id_int = (rel << 40) | (brk << 20) | obj
        ref_val = int(ref_ids[best_i])
        fw1 = float(_get(best_i, "flux_w1", np.nan))
        ivw1 = float(_get(best_i, "flux_ivar_w1", np.nan))
        fw2 = float(_get(best_i, "flux_w2", np.nan))
        ivw2 = float(_get(best_i, "flux_ivar_w2", np.nan))
        target_w1_flux = fw1
        snr_w1 = fw1 * np.sqrt(ivw1) if (np.isfinite(fw1) and np.isfinite(ivw1) and ivw1 > 0) else np.nan
        snr_w2 = fw2 * np.sqrt(ivw2) if (np.isfinite(fw2) and np.isfinite(ivw2) and ivw2 > 0) else np.nan
        match_row = {
            "source_id": sid,
            "ls_sep_arcsec": round(float(seps[best_i]), 5),
            "ls_id": str(ls_id_int),
            "brickid": str(brk),
            "objid": str(obj),
            "brick_primary": 1,
            "type": str(_get(best_i, "type", "")).strip(),
            "ls_ra": float(l_ra[best_i]),
            "ls_dec": float(l_dec[best_i]),
            "ref_cat": str(_get(best_i, "ref_cat", "")).strip(),
            "ref_id": str(ref_val) if ref_val > 0 else "",
            "ls_pmra": float(_get(best_i, "pmra", np.nan)),
            "ls_pmdec": float(_get(best_i, "pmdec", np.nan)),
            "mjd_min": float(_get(best_i, "mjd_min", np.nan)),
            "mjd_max": float(_get(best_i, "mjd_max", np.nan)),
            "maskbits": int(_get(best_i, "maskbits", 0)),
            "wisemask_w1": int(_get(best_i, "wisemask_w1", 0)),
            "wisemask_w2": int(_get(best_i, "wisemask_w2", 0)),
            "flux_g": float(_get(best_i, "flux_g", np.nan)),
            "flux_ivar_g": float(_get(best_i, "flux_ivar_g", np.nan)),
            "flux_r": float(_get(best_i, "flux_r", np.nan)),
            "flux_ivar_r": float(_get(best_i, "flux_ivar_r", np.nan)),
            "flux_i": float(_get(best_i, "flux_i", np.nan)),
            "flux_ivar_i": float(_get(best_i, "flux_ivar_i", np.nan)),
            "flux_z": float(_get(best_i, "flux_z", np.nan)),
            "flux_ivar_z": float(_get(best_i, "flux_ivar_z", np.nan)),
            "flux_w1": fw1,
            "flux_ivar_w1": ivw1,
            "flux_w2": fw2,
            "flux_ivar_w2": ivw2,
            "snr_w1": float(snr_w1),
            "snr_w2": float(snr_w2),
            "nobs_w1": int(_get(best_i, "nobs_w1", 0)),
            "nobs_w2": int(_get(best_i, "nobs_w2", 0)),
            "fracflux_w1": float(_get(best_i, "fracflux_w1", np.nan)),
            "fracflux_w2": float(_get(best_i, "fracflux_w2", np.nan)),
            "rchisq_w1": float(_get(best_i, "rchisq_w1", np.nan)),
            "rchisq_w2": float(_get(best_i, "rchisq_w2", np.nan)),
            "matched_via": matched_via,
        }
        if "lc_flux_w1" in names and "lc_mjd_w1" in names:
            lc_rec: dict[str, Any] = {"ls_id": str(ls_id_int)}
            for band in ("w1", "w2"):
                mjds = np.asarray(dat[f"lc_mjd_{band}"][best_i], dtype=np.float64).ravel()
                flxs = np.asarray(dat[f"lc_flux_{band}"][best_i], dtype=np.float64).ravel()
                ivrs = np.asarray(dat[f"lc_flux_ivar_{band}"][best_i], dtype=np.float64).ravel()
                nobs = np.asarray(dat[f"lc_nobs_{band}"][best_i], dtype=np.float64).ravel()
                for k in range(1, 18):
                    idx_k = k - 1
                    lc_rec[f"lc_mjd_{band}_{k}"] = float(mjds[idx_k]) if idx_k < len(mjds) else np.nan
                    lc_rec[f"lc_flux_{band}_{k}"] = float(flxs[idx_k]) if idx_k < len(flxs) else np.nan
                    lc_rec[f"lc_flux_ivar_{band}_{k}"] = float(ivrs[idx_k]) if idx_k < len(ivrs) else np.nan
                    lc_rec[f"lc_nobs_{band}_{k}"] = float(nobs[idx_k]) if idx_k < len(nobs) else np.nan
            wise_lc_row = lc_rec

    n_idx = np.flatnonzero(nbr_mask)
    if len(n_idx) > 0:
        j_near = int(n_idx[np.argmin(seps[n_idx])])
        nw1 = np.asarray(dat["flux_w1"][n_idx], dtype=np.float64) if "flux_w1" in names else np.array([np.nan])
        max_nw1 = float(np.nanmax(nw1)) if np.any(np.isfinite(nw1)) else np.nan
        ratio = float(max_nw1 / target_w1_flux) if (np.isfinite(max_nw1) and np.isfinite(target_w1_flux) and target_w1_flux > 0) else np.nan
        nbr_row = {
            "source_id": sid,
            "n_opt_neighbors_6arcsec": int(len(n_idx)),
            "nearest_neighbor_arcsec": round(float(seps[j_near]), 5),
            "nearest_neighbor_type": str(_get(j_near, "type", "")).strip(),
            "max_neighbor_w1_flux": max_nw1,
            "neighbor_w1_to_target_ratio": ratio,
        }
    else:
        nbr_row = empty_nbr

    return match_row, nbr_row, wise_lc_row


def fetch_ls_dr10_incremental(union_df: pd.DataFrame, force: bool = False) -> pd.DataFrame:
    """Incrementally fetch LS-DR10 Tractor, 6\" neighbors, and 17-epoch WISE LCs via cat.fits."""
    out_path = RAW_DIR / "ls_dr10_tractor_matches.csv"
    nbr_path = RAW_DIR / "optical_neighbors_6arcsec_cache.csv"
    wise_path = RAW_DIR / "ls_dr10_wise_lcs.csv"
    v10_ids_p = RAW_DIR / "gaia_100pc_wds_v1_0_16385_ids.txt"
    id_dtypes = {"source_id": str, "ls_id": str, "brickid": str, "objid": str, "ref_id": str, "type": str, "ref_cat": str, "matched_via": str}

    if out_path.exists():
        existing = pd.read_csv(out_path, dtype=id_dtypes)
        for c in ("source_id", "ls_id", "brickid", "objid", "ref_id"):
            existing[c] = existing[c].apply(_clean_int_id_str)
    else:
        existing = pd.DataFrame(columns=LS_MATCH_COLS)

    already_queried = set(existing["source_id"].tolist())
    if v10_ids_p.exists() and not force:
        already_queried |= {l.strip() for l in v10_ids_p.read_text(encoding="utf-8").splitlines() if l.strip()}
    missing_df = union_df[~union_df["source_id"].isin(already_queried)].copy().reset_index(drop=True)
    print(f"[3/5] LS-DR10 cat.fits incremental: existing={len(existing)}, already_covered={len(already_queried)}, to_query={len(missing_df)}", flush=True)

    if not missing_df.empty:
        BATCH_LS_V11_DIR.mkdir(parents=True, exist_ok=True)
        pm_tot = np.hypot(missing_df["pmra"].fillna(0.0).to_numpy(dtype=np.float64), missing_df["pmdec"].fillna(0.0).to_numpy(dtype=np.float64))
        targets = [
            {"source_id": s, "ra": float(r), "dec": float(d), "pm_tot": float(p)}
            for s, r, d, p in zip(missing_df["source_id"].tolist(), missing_df["ra"].tolist(), missing_df["dec"].tolist(), pm_tot)
        ]
        bsize = 250
        batches = [targets[i : i + bsize] for i in range(0, len(targets), bsize)]
        m_paths, n_paths, w_paths = [], [], []
        for idx, ch in enumerate(batches):
            mp = BATCH_LS_V11_DIR / f"ls_match_{idx:04d}.csv"
            np_p = BATCH_LS_V11_DIR / f"ls_nbr_{idx:04d}.csv"
            wp = BATCH_LS_V11_DIR / f"ls_wise_{idx:04d}.csv"
            m_paths.append(mp)
            n_paths.append(np_p)
            w_paths.append(wp)
            if mp.exists() and np_p.exists() and wp.exists() and not force:
                continue
            m_rows, n_rows, w_rows = [], [], []
            with ThreadPoolExecutor(max_workers=16) as pool:
                for mr, nr, wr in pool.map(_fetch_one_ls10_fits, ch):
                    if mr is not None:
                        m_rows.append(mr)
                    n_rows.append(nr)
                    if wr is not None:
                        w_rows.append(wr)
            pd.DataFrame(m_rows, columns=LS_MATCH_COLS).to_csv(mp, index=False)
            pd.DataFrame(n_rows, columns=NBR_COLS).to_csv(np_p, index=False)
            pd.DataFrame(w_rows).to_csv(wp, index=False)
            print(f"    LS-DR10 chunk {idx + 1}/{len(batches)}: matched={len(m_rows)}/{len(ch)} wise_lc={len(w_rows)}", flush=True)

        # Merge LS-DR10 Tractor matches
        new_m = [pd.read_csv(p, dtype=id_dtypes) for p in m_paths]
        new_m = [f for f in new_m if not f.empty]
        if new_m:
            merged_m = pd.concat([existing] + new_m, ignore_index=True)
            for c in ("source_id", "ls_id", "brickid", "objid", "ref_id"):
                merged_m[c] = merged_m[c].apply(_clean_int_id_str)
            merged_m = merged_m.drop_duplicates(subset=["source_id"], keep="first").reset_index(drop=True)
            merged_m.to_csv(out_path, index=False)
            existing = merged_m
            print(f"  Saved {len(existing)} total LS-DR10 matches -> {out_path}", flush=True)

        # Merge 6" optical neighbor cache
        ex_nbr = pd.read_csv(nbr_path, dtype={"source_id": str}) if nbr_path.exists() else pd.DataFrame(columns=NBR_COLS)
        new_n = [pd.read_csv(p, dtype={"source_id": str}) for p in n_paths]
        new_n = [f for f in new_n if not f.empty]
        if new_n:
            merged_n = pd.concat([ex_nbr] + new_n, ignore_index=True)
            merged_n["source_id"] = merged_n["source_id"].apply(_clean_int_id_str)
            merged_n = merged_n.drop_duplicates(subset=["source_id"], keep="last").reset_index(drop=True)
            merged_n.to_csv(nbr_path, index=False)
            print(f"  Saved {len(merged_n)} total 6\" neighbor rows -> {nbr_path}", flush=True)

        # Merge 17-epoch WISE LCs
        ex_w = pd.read_csv(wise_path, dtype={"ls_id": str}) if wise_path.exists() else pd.DataFrame()
        if not ex_w.empty:
            ex_w["ls_id"] = ex_w["ls_id"].apply(_clean_int_id_str)
        new_w = [pd.read_csv(p, dtype={"ls_id": str}) for p in w_paths if p.stat().st_size > 5]
        new_w = [f for f in new_w if not f.empty]
        if new_w:
            merged_w = pd.concat([ex_w] + new_w, ignore_index=True)
            merged_w["ls_id"] = merged_w["ls_id"].apply(_clean_int_id_str)
            merged_w = merged_w.drop_duplicates(subset=["ls_id"], keep="first").reset_index(drop=True)
            merged_w.to_csv(wise_path, index=False)
            print(f"  Saved {len(merged_w)} total ls_dr10.wise LC rows -> {wise_path}", flush=True)

    return existing


def main() -> None:
    """Acquire and cache SVO wdw7, Gaia DR3 100 pc WDs (22,932), LS-DR10 Tractor, and CatWISE2020."""
    parser = argparse.ArgumentParser(description="Fetch Color #2 v1.1 catalogs (incremental)")
    parser.add_argument("--force", action="store_true", help="Re-download even if cached files exist")
    args = parser.parse_args()

    RAW_DIR.mkdir(parents=True, exist_ok=True)
    m26_df = fetch_svo_murillo2026(force=args.force)
    _, _, union_df = fetch_gaia_100pc_and_extras(m26_df, force=args.force)
    ls_df = fetch_ls_dr10_incremental(union_df, force=args.force)
    cw_df = fetch_catwise_incremental(union_df, force=args.force)

    print("[5/5] Phase 1 Data Acquisition Summary (v1.1):", flush=True)
    print(f"  SVO wdw7 (Murillo-Ojeda+26): {len(m26_df)}", flush=True)
    print(f"  Union Gaia sources:          {len(union_df)}", flush=True)
    print(f"  LS-DR10 Tractor matched:     {len(ls_df)} ({100.0 * len(ls_df) / max(1, len(union_df)):.1f}%)", flush=True)
    print(f"  CatWISE2020 matched:         {len(cw_df)} ({100.0 * len(cw_df) / max(1, len(union_df)):.1f}%)", flush=True)


if __name__ == "__main__":
    main()
