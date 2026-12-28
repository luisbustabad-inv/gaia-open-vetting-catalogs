"""Phase 1 (Color #22): Fetch all 1,360 Gaia DR4 microlensing orbits & multi-survey archives.

Queries (with explicit UTF-8 decoding, 64-bit string IDs, and zero ``cds.unistra.fr``):
1. ESA Gaia async TAP: ``gaiadr4.vari_microlensing`` (1,360 rows) + 9 DR4 companion tables
   (batched explicit scalar columns) + ``gaiadr3.vari_microlensing`` (DR3->DR4 retention audit).
2. Cambridge Gaia Photometric Science Alerts (``alerts.csv``, name + <=2.0" match).
3. IRSA ``gaia_dr3_source`` <=30" neighbor cones (propagated 2017.5 -> 2016.0, self-match excluded).
4. Harvard VizieR ``B/vsx/vsx`` (<=2.5", Trap #13 ``"NA"`` safe) & ``II/328/allwise`` (<=3.0").
5. IRSA 10.5-yr ``neowiser_p1bs_psd`` (6" cone, filtered <=3.0" per exposure, W2 UL-safe).
6. Unclipped SNAD ZTF DR light curves for all 631 ``dec > -28 deg`` targets (Trap #21).
7. Compute Trap #22, Gould lens mass, NEOWISE-R & ZTF DR metrics -> ``c022_phase1_raw_metrics.csv``.

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import io
import json
import math
import shutil
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import astropy.units as u
import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
from astropy.table import Table

SRC_DIR = Path(__file__).resolve().parent
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from dr4_microlens_math import (
    GAIA_DR3_EPOCH_YEAR,
    GAIA_DR4_EPOCH_YEAR,
    J2000_EPOCH_YEAR,
    SAFE_NA_VALUES,
    _to_float,
    analyze_ztf_microlens_curve,
    angular_sep_arcsec,
    classify_bright_halo_contamination,
    classify_gsa_alert_family,
    classify_vsx_provenance,
    compute_neowise_microlens_metrics,
    evaluate_paczynski_and_lens_physics,
    is_self_match_dr3_neighbor,
    propagate_ra_dec,
    sanitize_json,
)

C22_ROOT = Path(__file__).resolve().parents[1]
REPO_ROOT = C22_ROOT.parent
RAW_DIR = C22_ROOT / "data" / "raw"
COMP_DIR = RAW_DIR / "dr4_companions"
NEO_DIR = RAW_DIR / "neowise"
ZTF_DIR = RAW_DIR / "ztf"
PROC_DIR = C22_ROOT / "data" / "processed"

ML_CSV = RAW_DIR / "gaiadr4_vari_microlensing.csv"
DR3_ML_CSV = RAW_DIR / "gaiadr3_vari_microlensing.csv"
GSA_CSV = RAW_DIR / "gsa_alerts.csv"
HALOS_CSV = RAW_DIR / "gaia_dr3_halos_c022.csv"
VSX_CSV = RAW_DIR / "vsx_matches_c022_checked.csv"
ALLWISE_CSV = RAW_DIR / "allwise_matches_c022_checked.csv"
PHASE1_CSV = PROC_DIR / "c022_phase1_raw_metrics.csv"
PHASE1_JSON = PROC_DIR / "phase1_summary.json"
LOG_PATH = PROC_DIR / "sweep_progress.log"

ESA_ASYNC_URL = "https://gea.esac.esa.int/tap-server/tap/async"
IRSA_TAP_URL = "https://irsa.ipac.caltech.edu/TAP/sync"
HEASARC_TAP_URL = "https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync"
HARVARD_ASU_URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
SNAD_ZTF_URL = "https://db.ztf.snad.space/api/v3/data/latest/circle/full/json"
GSA_ALERTS_URL = "http://gsaweb.ast.cam.ac.uk/alerts/alerts.csv"
UNWISE_EPOCH_YR = 2010.5


def _log(msg: str) -> None:
    PROC_DIR.mkdir(parents=True, exist_ok=True)
    ts = datetime.now(timezone.utc).strftime("%H:%M:%S")
    line = f"[{ts}] {msg}"
    print(line, flush=True)
    with LOG_PATH.open("a", encoding="utf-8") as fh:
        fh.write(line + "\n")


def _run_esa_async_utf8(query: str, label: str, max_retries: int = 5, poll_s: float = 2.0) -> str:
    for attempt in range(1, max_retries + 1):
        try:
            r = requests.post(
                ESA_ASYNC_URL,
                data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "PHASE": "RUN", "QUERY": query},
                allow_redirects=False,
                timeout=45,
            )
            if r.status_code in (429, 502, 503, 504):
                wait = min(120.0, 8.0 * (1.7 ** (attempt - 1)))
                _log(f"  [ESA] {label} HTTP {r.status_code} (attempt {attempt}/{max_retries}); sleep {wait:.0f}s")
                time.sleep(wait)
                continue
            r.raise_for_status()
            loc = r.headers.get("Location", "").strip()
            if not loc:
                raise RuntimeError(f"Missing Location header for {label}")
            phase = "PENDING"
            t0 = time.monotonic()
            while phase in ("PENDING", "QUEUED", "EXECUTING", "UNKNOWN"):
                time.sleep(poll_s)
                rp = requests.get(f"{loc}/phase", timeout=30)
                if rp.status_code in (429, 502, 503, 504):
                    time.sleep(5.0)
                    continue
                phase = rp.text.strip().upper()
                if time.monotonic() - t0 > 600.0:
                    raise TimeoutError(f"{label} exceeded 10 min (phase={phase})")
            if phase != "COMPLETED":
                err = ""
                try:
                    err = requests.get(f"{loc}/error", timeout=20).text[:250]
                except Exception:
                    pass
                raise RuntimeError(f"{label} phase={phase}: {err}")
            res = requests.get(f"{loc}/results/result", timeout=180)
            res.raise_for_status()
            txt = res.content.decode("utf-8", errors="replace")
            try:
                requests.delete(loc, timeout=10)
            except Exception:
                pass
            return txt
        except Exception as exc:
            wait = min(120.0, 8.0 * (1.7 ** (attempt - 1)))
            _log(f"  [ESA] {label} attempt {attempt}/{max_retries} failed ({exc}); sleep {wait:.0f}s")
            time.sleep(wait)
    raise RuntimeError(f"{label} failed after {max_retries} attempts")


def _fetch_batched_companion(
    key: str,
    path: Path,
    select_prefix: str,
    sids: list[str],
    chunk_size: int = 450,
    str_cols: tuple[str, ...] = ("source_id",),
) -> tuple[pd.DataFrame, dict[str, Any]]:
    dtype_map = {c: str for c in str_cols}
    if not path.exists() or path.stat().st_size == 0:
        frames: list[pd.DataFrame] = []
        hdr_saved = ""
        try:
            _log(f"  Fetching gaiadr4 companion '{key}' ({len(sids)} IDs in chunks of {chunk_size})...")
            for st in range(0, len(sids), chunk_size):
                sub = sids[st : st + chunk_size]
                q = f"{select_prefix} WHERE source_id IN ({','.join(sub)})"
                txt = _run_esa_async_utf8(q, f"c022_{key}_{st}", max_retries=4, poll_s=1.5)
                lines = [ln for ln in txt.splitlines() if ln.strip()]
                if not lines:
                    continue
                if not hdr_saved:
                    hdr_saved = lines[0]
                if len(lines) > 1:
                    cdf = pd.read_csv(io.StringIO("\n".join(lines)), dtype=dtype_map, keep_default_na=False, na_values=SAFE_NA_VALUES)
                    for sc in str_cols:
                        if sc in cdf.columns:
                            cdf[sc] = cdf[sc].astype(str).str.strip()
                    frames.append(cdf)
                time.sleep(0.4)
            if frames:
                df_all = pd.concat(frames, ignore_index=True)
                df_all.to_csv(path, index=False, encoding="utf-8")
                _log(f"  Saved {path.name}: {len(df_all)} rows")
            else:
                path.write_text((hdr_saved or "source_id") + "\n", encoding="utf-8")
                _log(f"  Saved {path.name}: 0 rows")
        except Exception as exc:
            _log(f"  [WARN] Companion '{key}' failed ({exc}); writing empty marker.")
            path.write_text("#FAILED_EMPTY_MARKER\n", encoding="utf-8")

    raw_txt = path.read_text(encoding="utf-8").strip()
    lines = raw_txt.splitlines() if raw_txt else []
    hdr_line = lines[0].strip() if lines else ""
    if not raw_txt or len(lines) <= 1:
        status = "failed_empty_marker" if hdr_line in ("", "#FAILED_EMPTY_MARKER") else "ok"
        return pd.DataFrame(columns=list(str_cols)), {"status": status, "rows": 0}
    cdf = pd.read_csv(io.StringIO(raw_txt), dtype=dtype_map, keep_default_na=False, na_values=SAFE_NA_VALUES)
    for sc in str_cols:
        if sc in cdf.columns:
            cdf[sc] = cdf[sc].astype(str).str.strip()
    return cdf, {"status": "ok", "rows": int(len(cdf))}


def _ensure_dr4_and_dr3() -> tuple[pd.DataFrame, dict[str, pd.DataFrame], pd.DataFrame, dict[str, dict[str, Any]]]:
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    COMP_DIR.mkdir(parents=True, exist_ok=True)

    if not (ML_CSV.exists() and ML_CSV.stat().st_size > 100_000):
        _log("[1/7] Fetching gaiadr4.vari_microlensing (1,360 rows) via ESA async TAP...")
        txt = _run_esa_async_utf8("SELECT * FROM gaiadr4.vari_microlensing", "vari_microlensing", max_retries=5)
        ML_CSV.write_text(txt, encoding="utf-8")
        _log(f"  Saved {ML_CSV.name} ({len(txt):,} chars)")

    df_ml = pd.read_csv(ML_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
    df_ml["source_id"] = df_ml["source_id"].astype(str).str.strip()
    assert len(df_ml) == 1360 and df_ml["source_id"].nunique() == 1360, f"Unexpected vari_microlensing size: {len(df_ml)}"
    assert all(s.isdigit() and len(s) >= 15 for s in df_ml["source_id"]), "Corrupted 64-bit source_id!"
    sids = df_ml["source_id"].tolist()

    specs = {
        "gaia_source": (
            COMP_DIR / "gaia_source.csv",
            "SELECT source_id, ref_epoch, ra, dec, l, b, parallax, parallax_error, pmra, pmdec, "
            "phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, bp_rp, ruwe FROM gaiadr4.gaia_source",
        ),
        "vari_summary": (
            COMP_DIR / "vari_summary.csv",
            "SELECT source_id, num_selected_g_fov, mean_mag_g_fov, median_mag_g_fov, "
            "range_mag_g_fov, trimmed_range_mag_g_fov, std_dev_mag_g_fov, iqr_mag_g_fov, abbe_mag_g_fov "
            "FROM gaiadr4.vari_summary",
        ),
        "spurious_signal": (
            COMP_DIR / "spurious_signal.csv",
            "SELECT source_id, astro_scanangle_sig35, astro_scanangle_red_chi2, "
            "phot_g_scanangle_sig24, phot_g_scanangle_red_chi2, phot_g_corr_ipd, phot_g_corr_exf "
            "FROM gaiadr4.spurious_signal",
        ),
        "science_alerts": (COMP_DIR / "science_alerts.csv", "SELECT source_id, name, transit_id FROM gaiadr4.science_alerts"),
        "vari_flaring_star": (COMP_DIR / "vari_flaring_star.csv", "SELECT source_id FROM gaiadr4.vari_flaring_star"),
        "vari_eclipsing_binary": (COMP_DIR / "vari_eclipsing_binary.csv", "SELECT source_id FROM gaiadr4.vari_eclipsing_binary"),
        "vari_agn": (COMP_DIR / "vari_agn.csv", "SELECT source_id FROM gaiadr4.vari_agn"),
        "galaxy_candidates": (COMP_DIR / "galaxy_candidates.csv", "SELECT source_id FROM gaiadr4.galaxy_candidates"),
        "nss_two_body_orbit": (COMP_DIR / "nss_two_body_orbit.csv", "SELECT source_id FROM gaiadr4.nss_two_body_orbit"),
        "nss_acceleration_astro": (
            COMP_DIR / "nss_acceleration_astro.csv",
            "SELECT source_id, solution_type, significance FROM gaiadr4.nss_acceleration_astro",
        ),
        "vari_short_timescale": (COMP_DIR / "vari_short_timescale.csv", "SELECT source_id FROM gaiadr4.vari_short_timescale"),
        "dr3_neighbourhood": (
            COMP_DIR / "dr3_neighbourhood.csv",
            "SELECT source_id, dr3_source_id, angular_distance FROM gaiadr4.dr3_neighbourhood",
        ),
    }
    comps: dict[str, pd.DataFrame] = {}
    comp_status: dict[str, dict[str, Any]] = {}
    for k, (p, q_pre) in specs.items():
        scols = ("source_id", "dr3_source_id") if k == "dr3_neighbourhood" else ("source_id",)
        cdf, st = _fetch_batched_companion(k, p, q_pre, sids, chunk_size=450, str_cols=scols)
        comps[k] = cdf
        comp_status[k] = st

    # Rescue any sources absent from gaiadr4.gaia_source (in_gaia_source=False) from all_source_*.
    gs_df = comps["gaia_source"].copy()
    if "in_gaia_source" not in gs_df.columns:
        gs_df["in_gaia_source"] = True
    else:
        gs_df["in_gaia_source"] = gs_df["in_gaia_source"].astype(str).str.strip().str.lower().isin(("true", "1", "1.0", "yes"))
    missing_gs = sorted(set(sids) - set(gs_df["source_id"].astype(str).str.strip()))
    if missing_gs:
        _log(f"  Rescuing {len(missing_gs)} orphan source(s) absent from gaiadr4.gaia_source via all_source_*: {missing_gs}")
        id_list = ",".join(missing_gs)
        qa = (
            "SELECT source_id, ref_epoch, ra, dec, parallax, parallax_error, pmra, pmdec, "
            f"in_gaia_source, quality_flag FROM gaiadr4.all_source_astrometry WHERE source_id IN ({id_list})"
        )
        qp = (
            "SELECT source_id, phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, bp_rp "
            f"FROM gaiadr4.all_source_photometry WHERE source_id IN ({id_list})"
        )
        ta = _run_esa_async_utf8(qa, "c022_rescue_all_source_astro", max_retries=4, poll_s=1.5)
        tp = _run_esa_async_utf8(qp, "c022_rescue_all_source_phot", max_retries=4, poll_s=1.5)
        dfa = pd.read_csv(io.StringIO(ta), dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
        dfp = pd.read_csv(io.StringIO(tp), dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
        dfa["source_id"] = dfa["source_id"].astype(str).str.strip()
        dfp["source_id"] = dfp["source_id"].astype(str).str.strip()
        rescued = dfa.merge(dfp, on="source_id", how="left")
        sc_gal = SkyCoord(
            ra=pd.to_numeric(rescued["ra"], errors="coerce").to_numpy(dtype=np.float64) * u.deg,
            dec=pd.to_numeric(rescued["dec"], errors="coerce").to_numpy(dtype=np.float64) * u.deg,
            frame="icrs",
        ).galactic
        rescued["l"] = sc_gal.l.deg
        rescued["b"] = sc_gal.b.deg
        rescued["ruwe"] = np.nan
        rescued["in_gaia_source"] = False
        keep_cols = [
            "source_id", "ref_epoch", "ra", "dec", "l", "b", "parallax", "parallax_error",
            "pmra", "pmdec", "phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag",
            "bp_rp", "ruwe", "in_gaia_source",
        ]
        for c in keep_cols:
            if c not in gs_df.columns:
                gs_df[c] = np.nan
            if c not in rescued.columns:
                rescued[c] = np.nan
        gs_df = pd.concat([gs_df[keep_cols], rescued[keep_cols]], ignore_index=True)
        gs_df.to_csv(COMP_DIR / "gaia_source.csv", index=False, encoding="utf-8")
        _log(f"  Updated gaia_source.csv: {len(gs_df)} rows (rescued {len(rescued)} from all_source_*)")
    comps["gaia_source"] = gs_df
    n_in_gs = int(gs_df["in_gaia_source"].astype(bool).sum())
    n_resc = int((~gs_df["in_gaia_source"].astype(bool)).sum())
    comp_status["gaia_source"] = {
        "status": "ok",
        "rows": int(len(gs_df)),
        "n_in_gaia_source": n_in_gs,
        "n_rescued_from_all_source": n_resc,
    }

    if not (DR3_ML_CSV.exists() and DR3_ML_CSV.stat().st_size > 1_000):
        _log("  Fetching gaiadr3.vari_microlensing (DR3->DR4 retention audit)...")
        q3 = (
            "SELECT m.source_id, s.ra, s.dec, s.pmra, s.pmdec, s.phot_g_mean_mag "
            "FROM gaiadr3.vari_microlensing m JOIN gaiadr3.gaia_source s ON m.source_id = s.source_id"
        )
        t3 = _run_esa_async_utf8(q3, "dr3_vari_microlensing", max_retries=4, poll_s=1.5)
        DR3_ML_CSV.write_text(t3, encoding="utf-8")
    df_dr3 = pd.read_csv(DR3_ML_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
    df_dr3["source_id"] = df_dr3["source_id"].astype(str).str.strip()
    _log(f"  DR3 vari_microlensing cached: {len(df_dr3)} rows")
    return df_ml, comps, df_dr3, comp_status


def _match_gsa_alerts(df_base: pd.DataFrame, df_sa: pd.DataFrame) -> pd.DataFrame:
    if not (GSA_CSV.exists() and GSA_CSV.stat().st_size > 100_000):
        _log("[2/7] Fetching Cambridge Gaia Science Alerts catalog (alerts.csv)...")
        for attempt in range(1, 5):
            try:
                r = requests.get(GSA_ALERTS_URL, timeout=60)
                r.raise_for_status()
                GSA_CSV.write_bytes(r.content)
                break
            except Exception as exc:
                _log(f"  [GSA] attempt {attempt}/4 failed ({exc})")
                time.sleep(3 * attempt)
    if not GSA_CSV.exists():
        _log("  [WARN] GSA alerts.csv unavailable; leaving GSA columns empty.")
        return pd.DataFrame({
            "source_id": df_base["source_id"], "gsa_names": "", "gsa_class": "",
            "gsa_comment": "", "gsa_n_alerts": 0, "n_gsa_distinct_episodes": 0,
        })

    gdf = pd.read_csv(GSA_CSV, keep_default_na=False, na_values=SAFE_NA_VALUES)
    gdf.columns = [c.lstrip("#").strip() for c in gdf.columns]
    g_ra = pd.to_numeric(gdf["RaDeg"], errors="coerce").to_numpy(dtype=np.float64)
    g_dec = pd.to_numeric(gdf["DecDeg"], errors="coerce").to_numpy(dtype=np.float64)
    g_name = gdf["Name"].astype(str).str.strip().to_numpy()
    g_cls = gdf["Class"].astype(str).str.strip().to_numpy()
    g_cmt = gdf["Comment"].astype(str).str.strip().to_numpy()
    g_dt = pd.to_datetime(gdf["Date"].astype(str).str.strip(), errors="coerce", utc=True)
    g_mjd = np.where(g_dt.notna(), (g_dt.astype("int64") / 1e9) / 86400.0 + 40587.0, np.nan)
    name_to_idx = {str(nm).lower(): i for i, nm in enumerate(g_name) if nm}

    sa_map: dict[str, list[str]] = {}
    if len(df_sa) and "name" in df_sa.columns:
        for sid, nm in zip(df_sa["source_id"].astype(str), df_sa["name"].astype(str)):
            n_s = nm.strip()
            if n_s and n_s.lower() != "nan":
                sa_map.setdefault(sid, []).append(n_s)

    rows = []
    for sid, ra, dec in zip(df_base["source_id"], df_base["ra"], df_base["dec"]):
        r0, d0 = _to_float(ra), _to_float(dec)
        matched_idx: set[int] = set()
        for nm in sa_map.get(str(sid), []):
            idx = name_to_idx.get(nm.lower())
            if idx is not None:
                matched_idx.add(idx)
        if math.isfinite(r0) and math.isfinite(d0):
            # Fast bounding-box pre-filter before haversine.
            cosd = max(math.cos(math.radians(d0)), 0.05)
            box = (np.abs(g_dec - d0) <= 0.001) & (np.abs((g_ra - r0 + 180.0) % 360.0 - 180.0) <= 0.001 / cosd)
            for idx in np.where(box)[0]:
                if angular_sep_arcsec(r0, d0, g_ra[idx], g_dec[idx]) <= 2.0:
                    matched_idx.add(int(idx))
        if not matched_idx:
            rows.append({
                "source_id": str(sid), "gsa_names": "", "gsa_class": "",
                "gsa_comment": "", "gsa_n_alerts": 0, "n_gsa_distinct_episodes": 0,
            })
            continue
        idxs = sorted(matched_idx)
        names_m = sorted({g_name[i] for i in idxs if g_name[i]})
        classes_m = [g_cls[i] for i in idxs if g_cls[i] and g_cls[i].lower() != "unknown"]
        cls_best = classes_m[0] if classes_m else "unknown"
        cmt_best = " | ".join(sorted({g_cmt[i] for i in idxs if g_cmt[i]}))[:200]
        mjds = np.sort(np.array([g_mjd[i] for i in idxs if math.isfinite(g_mjd[i])], dtype=np.float64))
        n_ep = 0
        if len(mjds):
            n_ep = 1 + int(np.sum(np.diff(mjds) > 90.0))
        rows.append({
            "source_id": str(sid),
            "gsa_names": ",".join(names_m),
            "gsa_class": cls_best,
            "gsa_comment": cmt_best,
            "gsa_n_alerts": len(idxs),
            "n_gsa_distinct_episodes": n_ep,
        })
    out = pd.DataFrame(rows)
    _log(f"  GSA matched: {int((out['gsa_n_alerts'] > 0).sum())}/{len(out)} | multi-episode (>=2): {int((out['n_gsa_distinct_episodes'] >= 2).sum())}")
    return out


def _fetch_irsa_halos(df_base: pd.DataFrame) -> pd.DataFrame:
    if HALOS_CSV.exists() and HALOS_CSV.stat().st_size > 1000:
        ex = pd.read_csv(HALOS_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
        if len(ex) == len(df_base):
            _log(f"[3/7] IRSA DR3 halos cached ({len(ex)}/{len(df_base)}).")
            return ex

    _log(f"[3/7] Querying IRSA gaia_dr3_source <=30\" neighbor cones in batches of 85 ({len(df_base)} stars)...")
    ra16_all, dec16_all = [], []
    for ra, dec, pmra, pmdec in zip(df_base["ra"], df_base["dec"], df_base["pmra"], df_base["pmdec"]):
        r16, d16 = propagate_ra_dec(_to_float(ra), _to_float(dec), _to_float(pmra), _to_float(pmdec),
                                    from_epoch_yr=GAIA_DR4_EPOCH_YEAR, to_epoch_yr=GAIA_DR3_EPOCH_YEAR)
        ra16_all.append(r16)
        dec16_all.append(d16)
    assert np.all(np.isfinite(ra16_all)) and np.all(np.isfinite(dec16_all)), "Non-finite coordinates before IRSA TAP_UPLOAD!"

    rank_map = {"CLEAN_ISOLATED": 0, "BRIGHT_STAR_HALO_GLARE_30ARC": 1, "GAIA_WING_BLEND_6ARC": 2, "GAIA_NEIGHBOR_BLEND_2P5ARC": 3}
    sids_all = df_base["source_id"].astype(str).tolist()
    gs_all = pd.to_numeric(df_base["phot_g_mean_mag"], errors="coerce").tolist()
    all_rows = []
    batch_sz = 85
    for st in range(0, len(sids_all), batch_sz):
        en = min(len(sids_all), st + batch_sz)
        tab = Table({
            "sid_str": np.array(sids_all[st:en], dtype="S24"),
            "ra_u": np.array(ra16_all[st:en], dtype=np.float64),
            "dec_u": np.array(dec16_all[st:en], dtype=np.float64),
        })
        buf = io.BytesIO()
        tab.write(buf, format="votable")
        vot_bytes = buf.getvalue()
        adql = (
            "SELECT u.sid_str, g.source_id AS nb_sid, g.ra AS nb_ra, g.dec AS nb_dec, g.phot_g_mean_mag AS nb_g "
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
                    timeout=(15, 180),
                )
                if resp.status_code in (429, 502, 503, 504):
                    time.sleep(4 * attempt)
                    continue
                resp.raise_for_status()
                csv_txt = resp.content.decode("utf-8")
                first_line = csv_txt.splitlines()[0].strip() if csv_txt.strip() else ""
                if "sid_str" not in first_line:
                    raise RuntimeError(f"IRSA returned non-CSV payload: {csv_txt[:180]}")
                break
            except Exception as exc:
                _log(f"  [IRSA halos {st}:{en}] attempt {attempt}/5 failed ({exc})")
                time.sleep(5 * attempt)
        if not csv_txt:
            raise RuntimeError(f"IRSA halos batch {st}:{en} failed!")
        nb_df = pd.read_csv(io.StringIO(csv_txt), dtype={"sid_str": str, "nb_sid": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
        nb_df["sid_str"] = nb_df["sid_str"].str.strip()
        grouped = {str(k): v for k, v in nb_df.groupby("sid_str")} if len(nb_df) else {}
        for i in range(st, en):
            sid0, ra0, dec0, g0 = sids_all[i], ra16_all[i], dec16_all[i], _to_float(gs_all[i])
            grp = grouped.get(sid0)
            nearest_sep = nearest_g = bright_sep = bright_g = float("nan")
            worst_cls, worst_rank, n_nbr = "CLEAN_ISOLATED", 0, 0
            if grp is not None and len(grp):
                for nb_sid, nb_ra, nb_dec, nb_g in zip(grp["nb_sid"], grp["nb_ra"], grp["nb_dec"], grp["nb_g"]):
                    nr, nd, ng = _to_float(nb_ra), _to_float(nb_dec), _to_float(nb_g)
                    if not (math.isfinite(nr) and math.isfinite(nd)):
                        continue
                    sep = float(angular_sep_arcsec(ra0, dec0, nr, nd))
                    if is_self_match_dr3_neighbor(sid0, g0, str(nb_sid), ng, sep):
                        continue
                    n_nbr += 1
                    if not math.isfinite(nearest_sep) or sep < nearest_sep:
                        nearest_sep, nearest_g = sep, ng
                    if math.isfinite(ng) and (not math.isfinite(bright_g) or ng < bright_g):
                        bright_g, bright_sep = ng, sep
                    cls = classify_bright_halo_contamination(g0, sep, ng)
                    if rank_map.get(cls, 0) > worst_rank:
                        worst_rank, worst_cls = rank_map[cls], cls
            all_rows.append({
                "source_id": sid0, "n_dr3_neighbors_30arc": n_nbr,
                "nearest_nbr_arcsec": nearest_sep, "nearest_nbr_gmag": nearest_g,
                "brightest_nbr_arcsec": bright_sep, "brightest_nbr_gmag": bright_g,
                "halo_class": worst_cls,
            })
        if (en % 340 == 0) or (en == len(sids_all)):
            _log(f"  IRSA halos progress: {en}/{len(sids_all)}")
    out = pd.DataFrame(all_rows)
    out.to_csv(HALOS_CSV, index=False, encoding="utf-8")
    _log(f"  Saved {HALOS_CSV.name}: min nearest_sep={pd.to_numeric(out['nearest_nbr_arcsec']).min():.4f}\"")
    return out


def _dr3_sky_matches(df_base: pd.DataFrame, df_dr3: pd.DataFrame) -> tuple[int, set[str]]:
    """Count distinct matched objects on each side of the positional join (<= 0.5\")."""
    ra = pd.to_numeric(df_base["ra"], errors="coerce").to_numpy(dtype=float)
    dec = pd.to_numeric(df_base["dec"], errors="coerce").to_numpy(dtype=float)
    ids = df_base["source_id"].astype(str).to_numpy()
    matched: set[str] = set()
    retained: set[str] = set()
    for r in df_dr3.itertuples(index=False):
        a, b = _to_float(r.ra), _to_float(r.dec)
        if not (math.isfinite(a) and math.isfinite(b)):
            continue
        sep = angular_sep_arcsec(a, b, ra, dec)
        mask = np.isfinite(sep) & (sep <= 0.5)
        if mask.any():
            retained.add(str(r.source_id))
            matched.update(ids[mask])
    return len(retained), matched


def _dr3_sky_nearest_map(df_base: pd.DataFrame, df_dr3: pd.DataFrame) -> dict[str, str]:
    """Map each DR4 source_id with a DR3 vari_microlensing neighbor <= 0.5\" to its nearest DR3 ID."""
    r3_ra = pd.to_numeric(df_dr3["ra"], errors="coerce").to_numpy(dtype=float)
    r3_dec = pd.to_numeric(df_dr3["dec"], errors="coerce").to_numpy(dtype=float)
    r3_ids = df_dr3["source_id"].astype(str).to_numpy()
    nearest: dict[str, str] = {}
    for row in df_base.itertuples(index=False):
        a, b = _to_float(row.ra), _to_float(row.dec)
        if not (math.isfinite(a) and math.isfinite(b)):
            continue
        sep = angular_sep_arcsec(a, b, r3_ra, r3_dec)
        ok = np.isfinite(sep) & (sep <= 0.5)
        if np.any(ok):
            best_i = int(np.where(ok)[0][int(np.argmin(sep[ok]))])
            nearest[str(row.source_id)] = str(r3_ids[best_i])
    return nearest


def _vizier_cone_one(cat: str, ra_deg: float, dec_deg: float, rad_arcsec: float, cols: str) -> tuple[bool, list[dict[str, str]]]:
    params = {
        "-source": cat, "-c": f"{ra_deg:.6f} {dec_deg:+.6f}", "-c.rs": f"{rad_arcsec:.1f}",
        "-out": cols, "-out.max": "5", "-out.form": "tsv", "-out.add": "_r",
    }
    for attempt in range(1, 5):
        try:
            r = requests.get(HARVARD_ASU_URL, params=params, timeout=30)
            if r.status_code in (429, 502, 503, 504):
                time.sleep(2 * attempt)
                continue
            r.raise_for_status()
            text = r.content.decode("utf-8", errors="replace")
            diag = text.lower()
            if (
                "#info" not in diag
                or "#resource" not in diag
                or any(
                    key in diag
                    for key in (
                        "stdb_err",
                        "error=",
                        "no server is available",
                        "can't connect to referencedirectory",
                        "<html",
                    )
                )
            ):
                raise ValueError("Invalid VizieR response or database error")
            lines = [ln for ln in text.splitlines() if ln.strip() and not ln.startswith("#")]
            data_lines: list[dict[str, str]] = []
            header = None
            for ln in lines:
                if ln.startswith("-"):
                    continue
                parts = ln.split("\t")
                if header is None:
                    header = [p.strip() for p in parts]
                elif len(parts) == len(header):
                    if not data_lines and parts[0].strip().lower() in ("arcsec", "deg", "mag"):
                        continue
                    data_lines.append({h: p.strip() for h, p in zip(header, parts)})
            return True, data_lines
        except Exception:
            time.sleep(1.5 * attempt)
    return False, []


def _vot_cell_str(val: Any) -> str:
    """Decode VOTable cell strictly to UTF-8 string while preserving literal ``\"NA\"`` (Trap #13)."""
    if val is None or isinstance(val, np.ma.core.MaskedConstant):
        return ""
    if isinstance(val, (bytes, np.bytes_)):
        return val.decode("utf-8", errors="replace").strip()
    if isinstance(val, (float, np.floating)):
        return "" if not math.isfinite(float(val)) else str(val)
    return str(val).strip()


def _heasarc_vsx_tap_upload_with_split(
    chunk: list[tuple[str, float, float]],
    *,
    maxrec: int = 50_000,
    split_threshold: int = 45_000,
    label: str = "vsx",
    timeout_s: int = 180,
) -> list[dict[str, Any]]:
    """Query NASA GSFC HEASARC ``aavsovsx`` via ``TAP_UPLOAD`` VOTable (<= 2.5\", ``\"NA\"`` safe)."""
    if not chunk:
        return []
    tab = Table({
        "sid_str": np.array([c[0] for c in chunk], dtype="S24"),
        "ra_u": np.array([c[1] for c in chunk], dtype=np.float64),
        "dec_u": np.array([c[2] for c in chunk], dtype=np.float64),
    })
    buf = io.BytesIO()
    tab.write(buf, format="votable")
    vot_bytes = buf.getvalue()
    adql = (
        "SELECT u.sid_str AS sid_str, v.name AS vsx_name, v.variability_type AS vsx_type, "
        "v.period AS vsx_period_d, v.ra AS vsx_ra, v.dec AS vsx_dec "
        "FROM aavsovsx v, TAP_UPLOAD.mytab u "
        "WHERE 1=CONTAINS(POINT('ICRS', v.ra, v.dec), CIRCLE('ICRS', u.ra_u, u.dec_u, 0.00069445))"
    )
    raw_bytes = b""
    last_exc: Exception | None = None
    for attempt in range(1, 6):
        try:
            resp = requests.post(
                HEASARC_TAP_URL,
                data={
                    "REQUEST": "doQuery",
                    "LANG": "ADQL",
                    "FORMAT": "votable",
                    "MAXREC": str(maxrec),
                    "UPLOAD": "mytab,param:mytab",
                    "QUERY": adql,
                },
                files={"mytab": ("mytab.xml", vot_bytes, "application/x-votable+xml")},
                timeout=(20, timeout_s),
            )
            if resp.status_code in (429, 500, 502, 503, 504):
                last_exc = RuntimeError(f"HTTP {resp.status_code}")
                time.sleep(min(60, 3 * (2 ** (attempt - 1))))
                continue
            resp.raise_for_status()
            txt_head = resp.content[:1500].decode("utf-8", errors="replace")
            if "QUERY_STATUS" in txt_head and 'value="ERROR"' in txt_head:
                raise RuntimeError(f"HEASARC VOTable ERROR: {txt_head[:260]}")
            if "<VOTABLE" not in txt_head.upper():
                raise RuntimeError(f"HEASARC non-VOTable payload: {txt_head[:260]}")
            raw_bytes = resp.content
            break
        except Exception as exc:
            last_exc = exc
            if attempt < 5:
                time.sleep(min(60, 3 * (2 ** (attempt - 1))))

    if not raw_bytes:
        if len(chunk) > 1:
            mid = len(chunk) // 2
            _log(f"  [{label}] HEASARC failed after 5 tries ({last_exc}); splitting {len(chunk)} -> {mid}+{len(chunk)-mid}")
            return (
                _heasarc_vsx_tap_upload_with_split(chunk[:mid], maxrec=maxrec, split_threshold=split_threshold, label=f"{label}_L", timeout_s=timeout_s)
                + _heasarc_vsx_tap_upload_with_split(chunk[mid:], maxrec=maxrec, split_threshold=split_threshold, label=f"{label}_R", timeout_s=timeout_s)
            )
        raise RuntimeError(f"[{label}] HEASARC aavsovsx query failed: {last_exc}")

    try:
        vt = Table.read(io.BytesIO(raw_bytes), format="votable")
    except ValueError as exc:
        txt_all = raw_bytes.decode("utf-8", errors="replace")
        if "QUERY_STATUS" in txt_all and 'value="ERROR"' in txt_all:
            raise RuntimeError(f"[{label}] HEASARC VOTable ERROR: {txt_all[:300]}") from exc
        if "<VOTABLE" in txt_all.upper() and ("No table found" in str(exc)):
            return []
        raise

    if len(vt) >= split_threshold and len(chunk) > 1:
        mid = len(chunk) // 2
        _log(f"  [{label}] HEASARC len={len(vt):,} >= {split_threshold:,}; splitting {len(chunk)} -> {mid}+{len(chunk)-mid}")
        return (
            _heasarc_vsx_tap_upload_with_split(chunk[:mid], maxrec=maxrec, split_threshold=split_threshold, label=f"{label}_L", timeout_s=timeout_s)
            + _heasarc_vsx_tap_upload_with_split(chunk[mid:], maxrec=maxrec, split_threshold=split_threshold, label=f"{label}_R", timeout_s=timeout_s)
        )

    def _pick_col(names: list[str], *cands: str) -> str:
        low_map = {n.lower(): n for n in names}
        for c in cands:
            if c.lower() in low_map:
                return low_map[c.lower()]
        return ""

    cn = list(vt.colnames)
    c_sid = _pick_col(cn, "sid_str", "u_sid_str")
    c_name = _pick_col(cn, "vsx_name", "v_name", "name")
    c_type = _pick_col(cn, "vsx_type", "v_variability_type", "variability_type")
    c_per = _pick_col(cn, "vsx_period_d", "v_period", "period")
    c_ra = _pick_col(cn, "vsx_ra", "v_ra", "ra")
    c_dec = _pick_col(cn, "vsx_dec", "v_dec", "dec")
    if not (c_sid and c_name and c_ra and c_dec):
        raise RuntimeError(f"[{label}] Unexpected HEASARC aavsovsx columns: {cn}")

    out: list[dict[str, Any]] = []
    for row in vt:
        out.append({
            "sid_str": _vot_cell_str(row[c_sid]),
            "vsx_name": _vot_cell_str(row[c_name]),
            "vsx_type": _vot_cell_str(row[c_type]) if c_type else "",
            "vsx_period_d": _to_float(row[c_per]) if c_per else float("nan"),
            "vsx_ra": _to_float(row[c_ra]),
            "vsx_dec": _to_float(row[c_dec]),
        })
    return out


def _irsa_tap_upload_with_split(
    chunk: list[tuple[str, float, float]],
    adql: str,
    *,
    maxrec: int = 50_000,
    split_threshold: int = 45_000,
    label: str = "irsa",
    timeout_s: int = 240,
) -> pd.DataFrame:
    """POST a ``TAP_UPLOAD`` VOTable to IRSA with explicit ``MAXREC`` & recursive half-split."""
    if not chunk:
        return pd.DataFrame()
    tab = Table({
        "sid_str": np.array([c[0] for c in chunk], dtype="S24"),
        "ra_u": np.array([c[1] for c in chunk], dtype=np.float64),
        "dec_u": np.array([c[2] for c in chunk], dtype=np.float64),
    })
    buf = io.BytesIO()
    tab.write(buf, format="votable")
    vot_bytes = buf.getvalue()

    csv_txt = ""
    last_exc: Exception | None = None
    for attempt in range(1, 6):
        try:
            r = requests.post(
                IRSA_TAP_URL,
                data={
                    "QUERY": adql,
                    "LANG": "ADQL",
                    "FORMAT": "csv",
                    "MAXREC": str(maxrec),
                    "UPLOAD": "mytab,param:mytab",
                },
                files={"mytab": ("mytab.xml", vot_bytes, "application/x-votable+xml")},
                timeout=(20, timeout_s),
            )
            if r.status_code in (429, 500, 502, 503, 504):
                last_exc = RuntimeError(f"HTTP {r.status_code}")
                time.sleep(min(60, 4 * (2 ** (attempt - 1))))
                continue
            r.raise_for_status()
            txt_cand = r.content.decode("utf-8")
            first_ln = txt_cand.splitlines()[0].strip() if txt_cand.strip() else ""
            if "sid_str" not in first_ln:
                raise RuntimeError(f"IRSA non-CSV payload: {txt_cand[:200]}")
            csv_txt = txt_cand
            break
        except Exception as exc:
            last_exc = exc
            if attempt < 5:
                time.sleep(min(60, 4 * (2 ** (attempt - 1))))

    if not csv_txt:
        if len(chunk) > 1:
            mid = len(chunk) // 2
            _log(f"  [{label}] IRSA failed after 5 tries ({last_exc}); splitting {len(chunk)} -> {mid}+{len(chunk)-mid}")
            left = _irsa_tap_upload_with_split(chunk[:mid], adql, maxrec=maxrec, split_threshold=split_threshold, label=f"{label}_L", timeout_s=timeout_s)
            right = _irsa_tap_upload_with_split(chunk[mid:], adql, maxrec=maxrec, split_threshold=split_threshold, label=f"{label}_R", timeout_s=timeout_s)
            return pd.concat([left, right], ignore_index=True)
        raise RuntimeError(f"[{label}] IRSA query failed: {last_exc}")

    df = pd.read_csv(io.StringIO(csv_txt), dtype={"sid_str": str}, keep_default_na=False, na_values=SAFE_NA_VALUES, low_memory=False)
    df["sid_str"] = df["sid_str"].astype(str).str.strip()
    if len(df) >= split_threshold and len(chunk) > 1:
        mid = len(chunk) // 2
        _log(f"  [{label}] IRSA len={len(df):,} >= {split_threshold:,}; splitting {len(chunk)} -> {mid}+{len(chunk)-mid}")
        left = _irsa_tap_upload_with_split(chunk[:mid], adql, maxrec=maxrec, split_threshold=split_threshold, label=f"{label}_L", timeout_s=timeout_s)
        right = _irsa_tap_upload_with_split(chunk[mid:], adql, maxrec=maxrec, split_threshold=split_threshold, label=f"{label}_R", timeout_s=timeout_s)
        return pd.concat([left, right], ignore_index=True)
    return df


def _fetch_vsx_and_allwise(df_base: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, int]]:
    errs = {"vsx_errors": 0, "allwise_errors": 0}
    if VSX_CSV.exists() and ALLWISE_CSV.exists():
        dv = pd.read_csv(VSX_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
        da = pd.read_csv(ALLWISE_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
        if len(dv) == len(df_base) and len(da) == len(df_base):
            _log(
                f"[4/7] Checked VSX & AllWISE cached ({len(dv)}/{len(df_base)} | "
                f"VSX={int((dv['vsx_provenance'] != 'NOT_IN_VSX').sum())}, "
                f"AllWISE={int((da['allwise_id'].astype(str).str.len() > 0).sum())})."
            )
            return dv, da, errs

    # 1. NASA GSFC HEASARC TAP aavsovsx (<=2.5" at J2000; 4 sequential batches of 340).
    _log(f"[4/7] Querying NASA GSFC HEASARC aavsovsx (<=2.5\" J2000) for {len(df_base)} stars...")
    vsx_targets: list[tuple[str, float, float]] = []
    for s, r, d, pr, pd_ in zip(df_base["source_id"], df_base["ra"], df_base["dec"], df_base["pmra"], df_base["pmdec"]):
        rj, dj = propagate_ra_dec(_to_float(r), _to_float(d), _to_float(pr), _to_float(pd_), from_epoch_yr=GAIA_DR4_EPOCH_YEAR, to_epoch_yr=J2000_EPOCH_YEAR)
        vsx_targets.append((str(s), float(rj), float(dj)))

    vsx_rows: list[dict[str, Any]] = []
    v_bs = 340
    for bi, st in enumerate(range(0, len(vsx_targets), v_bs)):
        ch = vsx_targets[st : st + v_bs]
        raw_matches = _heasarc_vsx_tap_upload_with_split(ch, label=f"c022_vsx_{bi:02d}")
        by_sid: dict[str, list[dict[str, Any]]] = {}
        for m in raw_matches:
            by_sid.setdefault(m["sid_str"], []).append(m)
        for sid, rj, dj in ch:
            scored = []
            for m in by_sid.get(sid, []):
                sep_a = float(angular_sep_arcsec(rj, dj, _to_float(m["vsx_ra"]), _to_float(m["vsx_dec"])))
                if math.isfinite(sep_a) and sep_a <= 2.5:
                    vn = str(m.get("vsx_name", "") or "")
                    vp = classify_vsx_provenance(vn)
                    prio = 0 if vp == "VSX_INDEPENDENT" else (1 if vp == "VSX_GAIA_ALERT" else 2)
                    scored.append((prio, sep_a, vp, m))
            if not scored:
                vsx_rows.append({
                    "source_id": sid, "vsx_name": "", "vsx_type": "",
                    "vsx_period_d": float("nan"), "vsx_sep_arcsec": float("nan"),
                    "vsx_provenance": "NOT_IN_VSX",
                })
            else:
                scored.sort(key=lambda x: (x[0], x[1]))
                _, sep_b, vp_b, mb = scored[0]
                vsx_rows.append({
                    "source_id": sid,
                    "vsx_name": str(mb.get("vsx_name", "") or ""),
                    "vsx_type": str(mb.get("vsx_type", "") or ""),
                    "vsx_period_d": _to_float(mb.get("vsx_period_d")),
                    "vsx_sep_arcsec": sep_b,
                    "vsx_provenance": vp_b,
                })
        _log(f"  HEASARC VSX progress: {min(st + v_bs, len(vsx_targets))}/{len(vsx_targets)}")

    # 2. IRSA TAP allwise_p3as_psd (<=3.0" at 2010.5; 1 sequential worker, 8 polite batches of 170).
    _log(f"[4/7] Querying IRSA allwise_p3as_psd (<=3.0\" at 2010.5, sequential) for {len(df_base)} stars...")
    aw_targets: list[tuple[str, float, float]] = []
    for s, r, d, pr, pd_ in zip(df_base["source_id"], df_base["ra"], df_base["dec"], df_base["pmra"], df_base["pmdec"]):
        r10, d10 = propagate_ra_dec(_to_float(r), _to_float(d), _to_float(pr), _to_float(pd_), from_epoch_yr=GAIA_DR4_EPOCH_YEAR, to_epoch_yr=UNWISE_EPOCH_YR)
        aw_targets.append((str(s), float(r10), float(d10)))

    aw_adql = (
        "SELECT u.sid_str, w.designation, w.w1mpro, w.w2mpro, w.w3mpro, "
        "w.j_m_2mass, w.h_m_2mass, w.k_m_2mass, w.ra AS w_ra, w.dec AS w_dec "
        "FROM allwise_p3as_psd w, TAP_UPLOAD.mytab u "
        "WHERE 1=CONTAINS(POINT('ICRS', w.ra, w.dec), CIRCLE('ICRS', u.ra_u, u.dec_u, 0.00083334))"
    )
    aw_rows: list[dict[str, Any]] = []
    a_bs = 170
    for bi, st in enumerate(range(0, len(aw_targets), a_bs)):
        ch = aw_targets[st : st + a_bs]
        dfb = _irsa_tap_upload_with_split(ch, aw_adql, maxrec=50_000, split_threshold=45_000, label=f"c022_aw_{bi:02d}", timeout_s=180)
        grouped = {str(k): v for k, v in dfb.groupby("sid_str")} if len(dfb) else {}
        for sid, r0, d0 in ch:
            grp = grouped.get(sid)
            best = None
            best_sep = 999.0
            if grp is not None and len(grp):
                for wr in grp.to_dict("records"):
                    sep = float(angular_sep_arcsec(r0, d0, _to_float(wr.get("w_ra")), _to_float(wr.get("w_dec"))))
                    if math.isfinite(sep) and sep <= 3.0 and sep < best_sep:
                        best_sep, best = sep, wr
            if best is not None:
                aw_rows.append({
                    "source_id": sid,
                    "allwise_id": str(best.get("designation", "") or ""),
                    "allwise_w1": _to_float(best.get("w1mpro")),
                    "allwise_w2": _to_float(best.get("w2mpro")),
                    "allwise_w3": _to_float(best.get("w3mpro")),
                    "twomass_j": _to_float(best.get("j_m_2mass")),
                    "twomass_h": _to_float(best.get("h_m_2mass")),
                    "twomass_k": _to_float(best.get("k_m_2mass")),
                    "allwise_sep_arcsec": best_sep,
                })
            else:
                aw_rows.append({
                    "source_id": sid, "allwise_id": "",
                    "allwise_w1": float("nan"), "allwise_w2": float("nan"), "allwise_w3": float("nan"),
                    "twomass_j": float("nan"), "twomass_h": float("nan"), "twomass_k": float("nan"),
                    "allwise_sep_arcsec": float("nan"),
                })
        _log(f"  IRSA AllWISE progress: {min(st + a_bs, len(aw_targets))}/{len(aw_targets)}")

    dv = pd.DataFrame(vsx_rows)
    da = pd.DataFrame(aw_rows)
    if any(errs.values()) or len(dv) != len(df_base) or len(da) != len(df_base):
        raise RuntimeError(f"VSX/AllWISE incomplete! Skipping cache write. len_v={len(dv)}, len_a={len(da)}, errs={errs}")
    n_vsx_hit = int((dv["vsx_provenance"] != "NOT_IN_VSX").sum())
    n_aw_hit = int((da["allwise_id"].astype(str).str.len() > 0).sum())
    assert n_vsx_hit >= 60, f"Suspiciously low VSX matches: {n_vsx_hit} (expected >= 60 across 1,360 stars)"
    assert n_aw_hit >= 250, f"Suspiciously low AllWISE matches: {n_aw_hit} (expected >= 250 across 1,360 stars; old truncated VizieR had 129)"
    dv.to_csv(VSX_CSV, index=False, encoding="utf-8")
    da.to_csv(ALLWISE_CSV, index=False, encoding="utf-8")
    _log(f"  Saved checked caches: VSX={n_vsx_hit}/{len(dv)} | AllWISE={n_aw_hit}/{len(da)}")
    return dv, da, errs


def _find_cached_neowise(sid: str) -> Path | None:
    p = NEO_DIR / f"{sid}.csv"
    if p.exists() and p.stat().st_size > 20:
        return p
    for pat in (
        f"c021_dr4_bh_candidates_vetting/data/raw/neowise/{sid}.csv",
        f"c013_gaia_rcb_vetting/data/raw/neowise/{sid}.csv",
        f"c007_gaia_syst_vetting/data/raw/neowise/{sid}.csv",
        f"c002_wd_ir/data/raw/neowise/{sid}.csv",
    ):
        cand = REPO_ROOT / pat
        if cand.exists() and cand.stat().st_size > 20:
            return cand
    return None


def _fetch_neowise_one(sid: str, ra: float, dec: float) -> tuple[str, bool]:
    cols_hdr = "ra,dec,mjd,w1mpro,w1sigmpro,w2mpro,w2sigmpro,qual_frame,qi_fact,saa_sep,moon_masked,cc_flags"
    dst = NEO_DIR / f"{sid}.csv"
    adql = (
        f"SELECT {cols_hdr} FROM neowiser_p1bs_psd "
        f"WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.7f}, {dec:+.7f}, 0.0016667))"
    )
    for attempt in range(1, 5):
        try:
            r = requests.get(IRSA_TAP_URL, params={"QUERY": adql, "LANG": "ADQL", "FORMAT": "csv"}, timeout=(15, 120))
            if r.status_code in (429, 502, 503, 504):
                time.sleep(3 * attempt)
                continue
            r.raise_for_status()
            txt = r.content.decode("utf-8")
            dst.write_text(txt if txt.strip() else (cols_hdr + "\n"), encoding="utf-8")
            return sid, True
        except Exception:
            time.sleep(2.5 * attempt)
    return sid, False


def _fetch_neowise_batch(chunk: list[tuple[str, float, float]]) -> tuple[int, list[tuple[str, float, float]]]:
    cols_hdr = "ra,dec,mjd,w1mpro,w1sigmpro,w2mpro,w2sigmpro,qual_frame,qi_fact,saa_sep,moon_masked,cc_flags"
    tab = Table({
        "sid_str": np.array([c[0] for c in chunk], dtype="S24"),
        "ra_u": np.array([c[1] for c in chunk], dtype=np.float64),
        "dec_u": np.array([c[2] for c in chunk], dtype=np.float64),
    })
    buf = io.BytesIO()
    tab.write(buf, format="votable")
    vot_bytes = buf.getvalue()
    adql = (
        "SELECT u.sid_str, n.ra, n.dec, n.mjd, n.w1mpro, n.w1sigmpro, n.w2mpro, n.w2sigmpro, "
        "n.qual_frame, n.qi_fact, n.saa_sep, n.moon_masked, n.cc_flags "
        "FROM neowiser_p1bs_psd n, TAP_UPLOAD.mytab u "
        "WHERE 1=CONTAINS(POINT('ICRS', n.ra, n.dec), CIRCLE('ICRS', u.ra_u, u.dec_u, 0.0016667))"
    )
    csv_txt = ""
    for attempt in range(1, 4):
        try:
            resp = requests.post(
                IRSA_TAP_URL,
                data={"QUERY": adql, "LANG": "ADQL", "FORMAT": "csv", "UPLOAD": "mytab,param:mytab"},
                files={"mytab": ("mytab.xml", vot_bytes, "application/x-votable+xml")},
                timeout=(15, 210),
            )
            if resp.status_code in (429, 502, 503, 504):
                time.sleep(4 * attempt)
                continue
            resp.raise_for_status()
            csv_txt = resp.content.decode("utf-8")
            break
        except Exception as exc:
            _log(f"  [NEOWISE batch] attempt {attempt}/3 failed ({exc})")
            time.sleep(4 * attempt)
    if not csv_txt or "sid_str" not in csv_txt.splitlines()[0]:
        return 0, chunk

    df_b = pd.read_csv(io.StringIO(csv_txt), dtype={"sid_str": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
    df_b["sid_str"] = df_b["sid_str"].astype(str).str.strip()
    grouped = {str(k): v for k, v in df_b.groupby("sid_str")} if len(df_b) else {}
    keep = cols_hdr.split(",")
    for sid, _, _ in chunk:
        dst = NEO_DIR / f"{sid}.csv"
        grp = grouped.get(sid)
        if grp is not None and len(grp):
            grp[[c for c in keep if c in grp.columns]].to_csv(dst, index=False, encoding="utf-8")
        else:
            dst.write_text(cols_hdr + "\n", encoding="utf-8")
    return len(chunk), []


def _fetch_all_neowise(df_base: pd.DataFrame) -> int:
    NEO_DIR.mkdir(parents=True, exist_ok=True)
    _log(f"[5/7] Fetching 10.5-yr IRSA NEOWISE-R (6\" cone, filtered <=3.0\") for {len(df_base)} stars...")
    n_cache = n_fetch = n_err = 0
    todo: list[tuple[str, float, float]] = []
    for sid, ra, dec in zip(df_base["source_id"], df_base["ra"], df_base["dec"]):
        s = str(sid)
        dst = NEO_DIR / f"{s}.csv"
        cached = _find_cached_neowise(s)
        if cached is not None:
            if cached != dst:
                shutil.copy2(cached, dst)
            n_cache += 1
        else:
            r0, d0 = _to_float(ra), _to_float(dec)
            if math.isfinite(r0) and math.isfinite(d0):
                todo.append((s, r0, d0))
            else:
                dst.write_text("ra,dec,mjd,w1mpro,w1sigmpro,w2mpro,w2sigmpro,qual_frame,qi_fact,saa_sep,moon_masked,cc_flags\n", encoding="utf-8")
    _log(f"  NEOWISE cache hits: {n_cache}/{len(df_base)} | TAP_UPLOAD todo: {len(todo)}")

    batch_sz = 40
    chunks = [todo[st : st + batch_sz] for st in range(0, len(todo), batch_sz)]
    fallback: list[tuple[str, float, float]] = []
    if chunks:
        with ThreadPoolExecutor(max_workers=2) as ex:
            futs = [ex.submit(_fetch_neowise_batch, ch) for ch in chunks]
            for i, fut in enumerate(as_completed(futs), 1):
                ok_b, failed = fut.result()
                n_fetch += ok_b
                if failed:
                    fallback.extend(failed)
                if i % 5 == 0 or i == len(chunks):
                    _log(f"  NEOWISE batches done: {i}/{len(chunks)} (fetched={n_fetch}, fallback={len(fallback)})")

    if fallback:
        _log(f"  NEOWISE per-star fallback (3 workers) for {len(fallback)} stars...")
        with ThreadPoolExecutor(max_workers=3) as ex:
            futs = [ex.submit(_fetch_neowise_one, s, r, d) for s, r, d in fallback]
            for fut in as_completed(futs):
                _, ok = fut.result()
                if ok:
                    n_fetch += 1
                else:
                    n_err += 1
    _log(f"  NEOWISE done: cache={n_cache}, fetched={n_fetch}, err={n_err}")
    return n_err


def _find_cached_ztf(sid: str) -> Path | None:
    p = ZTF_DIR / f"{sid}.json"
    if p.exists() and p.stat().st_size >= 2:
        return p
    for pat in (
        f"c021_dr4_bh_candidates_vetting/data/raw/ztf/{sid}.json",
        f"c017_gaia_sb1_dark_companions/data/raw/ztf/{sid}.json",
        f"c019_hotsd_candidates_megasweep/data/raw/ztf/{sid}.json",
        f"c016_hotsd_compact_binaries/data/raw/ztf/{sid}.json",
        f"c013_gaia_rcb_vetting/data/raw/ztf/{sid}.json",
    ):
        cand = REPO_ROOT / pat
        if cand.exists() and cand.stat().st_size >= 2:
            return cand
    return None


def _fetch_ztf_one(sid: str, ra: float, dec: float, pmra: float, pmdec: float) -> tuple[str, bool, str]:
    dst = ZTF_DIR / f"{sid}.json"
    cached = _find_cached_ztf(sid)
    if cached is not None:
        if cached != dst:
            shutil.copy2(cached, dst)
        return sid, True, "cache"
    r_z, d_z = propagate_ra_dec(ra, dec, pmra, pmdec, from_epoch_yr=GAIA_DR4_EPOCH_YEAR, to_epoch_yr=2021.0)
    for attempt in range(1, 5):
        try:
            resp = requests.get(SNAD_ZTF_URL, params={"ra": f"{r_z:.7f}", "dec": f"{d_z:.7f}", "radius_arcsec": "1.5"}, timeout=45)
            if resp.status_code in (429, 502, 503, 504):
                time.sleep(2.5 * attempt)
                continue
            resp.raise_for_status()
            dst.write_text(resp.text if resp.text.strip() else "{}", encoding="utf-8")
            return sid, True, "fetched"
        except Exception:
            time.sleep(2.0 * attempt)
    return sid, False, "error"


def _fetch_all_ztf(df_base: pd.DataFrame) -> int:
    ZTF_DIR.mkdir(parents=True, exist_ok=True)
    vis = df_base[pd.to_numeric(df_base["dec"], errors="coerce") > -28.0]
    _log(f"[6/7] Fetching unclipped SNAD ZTF DR light curves for {len(vis)} dec > -28 deg targets...")
    n_err = n_cache = n_fetch = 0
    with ThreadPoolExecutor(max_workers=10) as ex:
        futs = [
            ex.submit(_fetch_ztf_one, str(s), _to_float(r), _to_float(d), _to_float(pr), _to_float(pd_))
            for s, r, d, pr, pd_ in zip(vis["source_id"], vis["ra"], vis["dec"], vis["pmra"], vis["pmdec"])
        ]
        for i, fut in enumerate(as_completed(futs), 1):
            _, ok, src = fut.result()
            if not ok:
                n_err += 1
            elif src == "cache":
                n_cache += 1
            else:
                n_fetch += 1
            if i % 100 == 0 or i == len(vis):
                _log(f"  ZTF progress: {i}/{len(vis)} (cache={n_cache}, fetched={n_fetch}, err={n_err})")
    return n_err


def _load_ztf_df(sid: str) -> pd.DataFrame:
    p = ZTF_DIR / f"{sid}.json"
    if not p.exists() or p.stat().st_size < 3:
        return pd.DataFrame()
    try:
        data = json.loads(p.read_text(encoding="utf-8"))
    except Exception:
        return pd.DataFrame()
    if not isinstance(data, dict):
        return pd.DataFrame()
    rows = []
    for oid, obj in data.items():
        if not isinstance(obj, dict):
            continue
        meta = obj.get("meta", {}) if isinstance(obj.get("meta"), dict) else {}
        fc = str(meta.get("filter", obj.get("filtercode", ""))).strip().lower()
        for pt in obj.get("lc", []):
            if isinstance(pt, dict):
                rows.append({
                    "oid": str(oid), "filtercode": fc,
                    "mjd": pt.get("mjd"), "mag": pt.get("mag"),
                    "magerr": pt.get("magerr"), "catflags": pt.get("catflags", 0),
                })
    return pd.DataFrame(rows)


def main() -> None:
    t0 = time.monotonic()
    PROC_DIR.mkdir(parents=True, exist_ok=True)
    df_ml, comps, df_dr3, comp_status = _ensure_dr4_and_dr3()

    gs = comps["gaia_source"].drop_duplicates("source_id").copy()
    gs_cols = ["source_id", "ra", "dec", "l", "b", "parallax", "parallax_error", "pmra", "pmdec", "phot_g_mean_mag", "phot_bp_mean_mag", "phot_rp_mean_mag", "bp_rp", "ruwe", "in_gaia_source"]
    df_base = df_ml[["source_id"]].merge(gs[[c for c in gs_cols if c in gs.columns]], on="source_id", how="left")
    assert len(df_base) == 1360
    assert pd.to_numeric(df_base["ra"], errors="coerce").notna().all(), "Missing RA after all_source_* rescue!"
    assert pd.to_numeric(df_base["dec"], errors="coerce").notna().all(), "Missing Dec after all_source_* rescue!"

    df_gsa = _match_gsa_alerts(df_base, comps["science_alerts"])
    df_halo = _fetch_irsa_halos(df_base)
    df_vsx, df_aw, viz_errs = _fetch_vsx_and_allwise(df_base)
    neo_err = _fetch_all_neowise(df_base)
    ztf_err = _fetch_all_ztf(df_base)

    # Official GaiaDR4-ULENS-0001..1360 identifier (ascending paczynski0_g0; 0 ties across 1,360 rows).
    g0_num = pd.to_numeric(df_ml["paczynski0_g0"], errors="raise")
    assert g0_num.nunique() == 1360, f"Unexpected paczynski0_g0 ties: {g0_num.nunique()}/1360"
    sorted_sids = df_ml.assign(_g0=g0_num).sort_values("_g0", ascending=True)["source_id"].astype(str).tolist()
    ulens_id_map = {sid: f"GaiaDR4-ULENS-{i:04d}" for i, sid in enumerate(sorted_sids, 1)}

    # DR3 -> DR4 retention audit (exact ID match + <=0.5" sky match).
    dr4_sids = set(df_ml["source_id"].tolist())
    dr3_exact = int(df_dr3["source_id"].isin(dr4_sids).sum())
    dr3_sky, matched_dr4 = _dr3_sky_matches(df_base, df_dr3)
    dr3_nearest_map = _dr3_sky_nearest_map(df_base, df_dr3)

    _log(f"[7/7] Computing Trap #22, lens mass, NEOWISE-R & unclipped ZTF DR metrics for {len(df_ml)} stars...")
    sp_map = comps["spurious_signal"].drop_duplicates("source_id").set_index("source_id").to_dict(orient="index") if len(comps["spurious_signal"]) else {}
    vs_map = comps["vari_summary"].drop_duplicates("source_id").set_index("source_id").to_dict(orient="index") if len(comps["vari_summary"]) else {}
    fl_ids = set(comps["vari_flaring_star"]["source_id"].astype(str)) if len(comps["vari_flaring_star"]) else set()
    eb_ids = set(comps["vari_eclipsing_binary"]["source_id"].astype(str)) if len(comps["vari_eclipsing_binary"]) else set()
    agn_ids = set(comps["vari_agn"]["source_id"].astype(str)) if len(comps["vari_agn"]) else set()
    gal_ids = set(comps["galaxy_candidates"]["source_id"].astype(str)) if len(comps["galaxy_candidates"]) else set()
    nss_ids = set(comps["nss_two_body_orbit"]["source_id"].astype(str)) if len(comps["nss_two_body_orbit"]) else set()
    accel_ids = set(comps["nss_acceleration_astro"]["source_id"].astype(str)) if len(comps["nss_acceleration_astro"]) else set()
    sts_ids = set(comps["vari_short_timescale"]["source_id"].astype(str)) if len(comps["vari_short_timescale"]) else set()
    dr3_ids = set(df_dr3["source_id"].astype(str))

    gs_map = gs.set_index("source_id").to_dict(orient="index")
    gsa_map = df_gsa.set_index("source_id").to_dict(orient="index")
    halo_map = df_halo.set_index("source_id").to_dict(orient="index")
    vsx_map = df_vsx.set_index("source_id").to_dict(orient="index")
    aw_map = df_aw.set_index("source_id").to_dict(orient="index")

    def _compute_one(r: dict[str, Any]) -> dict[str, Any]:
        sid = str(r["source_id"]).strip()
        rec = dict(r)
        rec.update(gs_map.get(sid, {}))
        rec.update(sp_map.get(sid, {}))
        vs_row = vs_map.get(sid, {})
        for vk in ("num_selected_g_fov", "mean_mag_g_fov", "range_mag_g_fov", "trimmed_range_mag_g_fov", "abbe_mag_g_fov"):
            rec[f"vs_{vk}"] = vs_row.get(vk, float("nan"))
        rec["in_vari_summary"] = sid in vs_map
        rec["in_vari_flaring_star"] = sid in fl_ids
        rec["in_vari_eb"] = sid in eb_ids
        rec["in_vari_agn"] = sid in agn_ids
        rec["in_galaxy_candidates"] = sid in gal_ids
        rec["gaia_dr4_ulens_id"] = ulens_id_map[sid]
        rec["in_nss_two_body_orbit"] = sid in nss_ids
        rec["in_nss_acceleration_astro"] = sid in accel_ids
        rec["in_vari_short_timescale"] = sid in sts_ids
        rec["in_dr3_vari_microlensing"] = sid in dr3_ids  # exact ID match (legacy)
        rec["dr3_ml_sky_0p5arc"] = sid in matched_dr4
        rec["matched_dr3_ml_sid"] = dr3_nearest_map.get(sid, "")
        rec.update(gsa_map.get(sid, {}))
        rec.update(halo_map.get(sid, {}))
        rec.update(vsx_map.get(sid, {}))
        rec.update(aw_map.get(sid, {}))

        pac = evaluate_paczynski_and_lens_physics(rec)
        rec.update(pac)

        ra = _to_float(rec.get("ra"))
        dec = _to_float(rec.get("dec"))
        pmra = _to_float(rec.get("pmra"))
        pmdec = _to_float(rec.get("pmdec"))
        gmag = _to_float(rec.get("phot_g_mean_mag"))
        halo_cls = str(rec.get("halo_class", "CLEAN_ISOLATED") or "CLEAN_ISOLATED")

        neo_path = NEO_DIR / f"{sid}.csv"
        if neo_path.exists() and neo_path.stat().st_size > 25:
            try:
                df_neo = pd.read_csv(neo_path, keep_default_na=False, na_values=SAFE_NA_VALUES)
            except Exception:
                df_neo = pd.DataFrame()
        else:
            df_neo = pd.DataFrame()
        neo_m = compute_neowise_microlens_metrics(
            df_neo, ra_2017p5=ra, dec_2017p5=dec, pmra_masyr=pmra, pmdec_masyr=pmdec,
            tmax_mjd=pac["tmax_mjd_approx"], te_d=pac["te_used_d"], halo_class=halo_cls,
            allwise_w1=_to_float(rec.get("allwise_w1")), max_sep_arcsec=3.0,
        )
        rec.update(neo_m)

        df_ztf = _load_ztf_df(sid) if (math.isfinite(dec) and dec > -28.0) else pd.DataFrame()
        ztf_m = analyze_ztf_microlens_curve(
            df_ztf, ra_deg=ra, dec_deg=dec,
            tmax_bjd_tdb=pac["tmax_bjd_tdb"], te_d=pac["te_used_d"],
            phot_g_mean_mag=gmag, halo_class=halo_cls,
        )
        rec.update(ztf_m)
        return rec

    records = df_ml.to_dict(orient="records")
    out_rows: list[dict[str, Any]] = []
    with ThreadPoolExecutor(max_workers=8) as ex:
        futs = [ex.submit(_compute_one, rec) for rec in records]
        for i, fut in enumerate(as_completed(futs), 1):
            out_rows.append(fut.result())
            if i % 300 == 0 or i == len(records):
                _log(f"  Metrics computed: {i}/{len(records)}")

    df_out = pd.DataFrame(out_rows).sort_values("source_id").reset_index(drop=True)
    df_out.to_csv(PHASE1_CSV, index=False, encoding="utf-8")

    n_comp_ok = sum(1 for v in comp_status.values() if v["status"] == "ok")
    summary = {
        "total_rows": int(len(df_out)),
        "unique_source_ids": int(df_out["source_id"].nunique()),
        "elapsed_s": round(time.monotonic() - t0, 1),
        "companion_tables_status": comp_status,
        "n_companion_tables_ok": int(n_comp_ok),
        "n_companion_tables_attempted": int(len(comp_status)),
        "download_errors": {
            "neowise_errors": int(neo_err),
            "ztf_errors": int(ztf_err),
            "vsx_errors": int(viz_errs["vsx_errors"]),
            "allwise_errors": int(viz_errs["allwise_errors"]),
        },
        "dr3_to_dr4_retention": {
            "dr3_total": int(len(df_dr3)),
            "dr4_exact_id_match": dr3_exact,
            "dr3_sky_match_0p5arc": dr3_sky,
            "dr4_matched_sky_0p5arc": int(len(matched_dr4)),
            "dr4_reassigned_source_ids": int(len(matched_dr4 - dr3_ids)),
            "dr4_without_dr3_ml_0p5arc": int(len(df_out) - len(matched_dr4)),
            "dr4_brand_new": int(len(df_out) - len(matched_dr4)),
        },
        "n_rescued_from_all_source": int((~df_out["in_gaia_source"].astype(bool)).sum()) if "in_gaia_source" in df_out.columns else 0,
        "n_ztf_visible": int((pd.to_numeric(df_out["dec"], errors="coerce") > -28.0).sum()),
        "n_ztf_clean_vettable": int(df_out["ztf_clean_vettable"].astype(bool).sum()),
        "n_neowise_ge6_visits": int((pd.to_numeric(df_out["n_neo_visits"], errors="coerce").fillna(0) >= 6).sum()),
        "n_neowise_ir_vetted": int(df_out["neowise_ir_vetted"].astype(bool).sum()),
        "n_neowise_w1_saturated": int(df_out["neo_w1_saturated"].astype(bool).sum()),
    }
    PHASE1_JSON.write_text(json.dumps(sanitize_json(summary), indent=2, ensure_ascii=False, allow_nan=False), encoding="utf-8")
    _log(f"=== Phase 1 COMPLETE in {summary['elapsed_s']:.1f}s | neo_err={neo_err} ztf_err={ztf_err} vsx_err={viz_errs['vsx_errors']} aw_err={viz_errs['allwise_errors']} ===")


if __name__ == "__main__":
    main()
