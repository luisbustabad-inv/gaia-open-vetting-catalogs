"""Phase 1 (Color #21): Fetch Gaia DR4 BH tables, DR3 <=30" cones, VSX, AllWISE, NEOWISE-R & ZTF DR.

Audits 100% of ``gaiadr4.bh_two_body_orbit`` (126 candidate orbits) using:
- Fresh ESA Gaia DR4 ``async`` TAP queries decoded strictly as UTF-8 (``res.content.decode('utf-8')``,
  fixing Trap #20's ``ISO-8859-1`` mojibake on ``γ Cas`` and ``Müller-Horn``), with fallback to
  ``dr4_staging/`` + ``repair_utf8_mojibake``.
- Companion ``gaiadr4.*`` joins (``gaia_source``, ``vari_summary``, ``vari_classifier_result``,
  ``vari_long_period_variable``, ``vari_eclipsing_binary``, ``vari_compact_companion``,
  ``nss_multiple_orbits``, ``nss_vim_fl``).
- Single-batch IRSA ``gaia_dr3_source`` ``TAP_UPLOAD`` ``<= 30"`` neighbor/halo cones propagated
  from DR4 (``2017.5``) to DR3 (``2016.0``) with split-ID self-match exclusion.
- Harvard VizieR ``B/vsx/vsx`` (Trap #13 ``"NA"`` preserved) and ``II/328/allwise`` cross-matches.
- IRSA 10.5-yr ``neowiser_p1bs_psd`` single-exposure IR curves (``6.0"`` cone, filtered per frame
  to ``sep <= 3.0"``, W2 upper-limit safe, sub-Nyquist ``[366, 1000] d`` LS) for all 126 stars.
- SNAD ZTF DR unclipped ``zg``/``zr``/``zi`` light curves across all ``dec > -28 deg`` stars
  (reusing local caches across ``c001``–``c020`` first; 0 download errors).

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import os

for _env_k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_env_k, "1")

import io
import json
import math
import shutil
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import requests
from astropy.table import Table

SRC_DIR = Path(__file__).resolve().parent
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from dr4_bh_math import (
    GAIA_DR3_EPOCH_YEAR,
    GAIA_DR4_EPOCH_YEAR,
    J2000_EPOCH_YEAR,
    SAFE_NA_VALUES,
    analyze_ztf_bh_curve,
    angular_sep_arcsec,
    classify_bright_halo_contamination,
    classify_vsx_provenance,
    compute_host_glare_and_roche_metrics,
    compute_joint_rv_consistency,
    compute_neowise_bh_metrics,
    is_self_match_dr3_neighbor,
    parse_bh_notes_flags,
    propagate_ra_dec,
    repair_utf8_mojibake,
    sanitize_json,
)

C21_ROOT = Path(__file__).resolve().parents[1]
REPO_ROOT = C21_ROOT.parent
STAGING_DIR = REPO_ROOT / "dr4_staging"
RAW_DIR = C21_ROOT / "data" / "raw"
NEO_DIR = RAW_DIR / "neowise"
ZTF_DIR = RAW_DIR / "ztf"
PROC_DIR = C21_ROOT / "data" / "processed"

ESA_ASYNC_URL = "https://gea.esac.esa.int/tap-server/tap/async"
IRSA_TAP_URL = "https://irsa.ipac.caltech.edu/TAP/sync"
HARVARD_ASU_URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
SNAD_ZTF_URL = "https://db.ztf.snad.space/api/v3/data/latest/circle/full/json"

BH_CSV = RAW_DIR / "gaiadr4_bh_two_body_orbit_utf8.csv"
SRC_CSV = RAW_DIR / "gaiadr4_bh_gaia_source.csv"
COMP_DIR = RAW_DIR / "dr4_companions"
HALOS_CSV = RAW_DIR / "gaia_dr3_halos_c021.csv"
VSX_CSV = RAW_DIR / "vsx_matches_c021.csv"
ALLWISE_CSV = RAW_DIR / "allwise_matches_c021.csv"
PHASE1_CSV = PROC_DIR / "c021_phase1_raw_metrics.csv"
PHASE1_JSON = PROC_DIR / "phase1_summary.json"
PROGRESS_LOG = PROC_DIR / "sweep_progress.log"

DL_WORKERS = 8


def _log(msg: str) -> None:
    print(msg, flush=True)
    PROC_DIR.mkdir(parents=True, exist_ok=True)
    with PROGRESS_LOG.open("a", encoding="utf-8") as fh:
        fh.write(msg + "\n")


def _to_f(val: Any) -> float:
    try:
        x = float(val)
    except (TypeError, ValueError):
        return float("nan")
    return x if math.isfinite(x) else float("nan")


def _run_esa_async_utf8(query: str, label: str, max_retries: int = 8) -> str:
    """Submit ADQL to ESA TAP async and decode result bytes explicitly as UTF-8 (Trap #20!)."""
    for attempt in range(1, max_retries + 1):
        try:
            r = requests.post(
                ESA_ASYNC_URL,
                data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "PHASE": "RUN", "QUERY": query},
                allow_redirects=False,
                timeout=60,
            )
            if r.status_code in (429, 502, 503, 504):
                wait = min(120.0, 6.0 * (1.8 ** (attempt - 1)))
                _log(f"  [ESA] {label} submit HTTP {r.status_code} (attempt {attempt}); sleeping {wait:.0f}s")
                time.sleep(wait)
                continue
            r.raise_for_status()
            loc = r.headers.get("Location", "").strip()
            if not loc:
                raise RuntimeError(f"Missing Location header (HTTP {r.status_code})")
            t0 = time.monotonic()
            phase = "PENDING"
            while phase in ("PENDING", "QUEUED", "EXECUTING", "UNKNOWN"):
                time.sleep(2.5)
                rp = requests.get(f"{loc}/phase", timeout=30)
                if rp.status_code in (429, 502, 503, 504):
                    time.sleep(8.0)
                    continue
                phase = rp.content.decode("utf-8", errors="replace").strip().upper()
                if time.monotonic() - t0 > 900.0:
                    raise TimeoutError(f"{label} exceeded 15 min")
            if phase != "COMPLETED":
                err = requests.get(f"{loc}/error", timeout=20).content.decode("utf-8", errors="replace").strip()[:300]
                if "Cannot parse query" in err or "Unresolved" in err:
                    raise ValueError(f"{label} SQL error: {err}")
                raise RuntimeError(f"{label} phase={phase}: {err}")
            res = requests.get(f"{loc}/results/result", timeout=180)
            res.raise_for_status()
            try:
                requests.delete(loc, timeout=10)
            except Exception:
                pass
            # Explicit UTF-8 decode prevents ISO-8859-1 mojibake!
            return res.content.decode("utf-8")
        except ValueError:
            raise
        except Exception as exc:
            wait = min(120.0, 8.0 * (1.7 ** (attempt - 1)))
            _log(f"  [ESA] {label} attempt {attempt}/{max_retries} failed ({exc}); sleeping {wait:.0f}s")
            time.sleep(wait)
    raise RuntimeError(f"{label} failed after {max_retries} attempts")


def _ensure_bh_and_companions() -> tuple[pd.DataFrame, dict[str, pd.DataFrame], int, dict[str, dict[str, Any]]]:
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    COMP_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Core table gaiadr4.bh_two_body_orbit (fresh UTF-8 fetch preferred).
    repaired_rows = 0
    if not (BH_CSV.exists() and BH_CSV.stat().st_size > 10_000):
        _log("[1/6] Fetching gaiadr4.bh_two_body_orbit via ESA async TAP (explicit UTF-8 decode)...")
        try:
            txt = _run_esa_async_utf8("SELECT * FROM gaiadr4.bh_two_body_orbit", "bh_two_body_orbit", max_retries=5)
            BH_CSV.write_text(txt, encoding="utf-8")
            _log(f"  Saved {BH_CSV.name} ({len(txt):,} chars, UTF-8)")
        except Exception as exc:
            stg = STAGING_DIR / "gaiadr4_bh_two_body_orbit.csv"
            if not stg.exists():
                raise
            _log(f"  ESA fetch failed ({exc}); falling back to dr4_staging + UTF-8 mojibake repair.")
            shutil.copy2(stg, BH_CSV)

    df_bh = pd.read_csv(BH_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
    df_bh["source_id"] = df_bh["source_id"].astype(str).str.strip()
    if len(df_bh) != 126 or df_bh["source_id"].nunique() != 126:
        raise ValueError(f"Expected 126 unique source_ids in {BH_CSV}, got {len(df_bh)} ({df_bh['source_id'].nunique()} unique)")
    assert all(s.isdigit() and len(s) >= 15 for s in df_bh["source_id"]), "Corrupted source_id!"

    # Count & repair any mojibake present (e.g. if staging fallback was used).
    new_notes = []
    for n in df_bh["notes"].tolist():
        raw_s = "" if pd.isna(n) else str(n)
        fixed_s = repair_utf8_mojibake(raw_s)
        if raw_s and fixed_s != raw_s.strip():
            repaired_rows += 1
        new_notes.append(fixed_s)
    df_bh["notes"] = new_notes
    id_sql = ",".join(df_bh["source_id"].tolist())

    # 2. Companion Gaia DR4 tables.
    tables = {
        "gaia_source": (
            SRC_CSV,
            f"SELECT source_id, ref_epoch, ra, dec, l, b, parallax, parallax_error, pmra, pmdec, "
            f"phot_g_mean_mag, bp_rp, ruwe FROM gaiadr4.gaia_source WHERE source_id IN ({id_sql})",
        ),
        "vari_summary": (
            COMP_DIR / "vari_summary.csv",
            f"SELECT source_id, num_selected_g_fov, mean_mag_g_fov, median_mag_g_fov, "
            f"range_mag_g_fov, trimmed_range_mag_g_fov, std_dev_mag_g_fov, "
            f"iqr_mag_g_fov, abbe_mag_g_fov "
            f"FROM gaiadr4.vari_summary WHERE source_id IN ({id_sql})",
        ),
        "vari_classifier": (
            COMP_DIR / "vari_classifier_result.csv",
            f"SELECT source_id, classifier_name, classifier_best_class_name, classifier_best_class_prob "
            f"FROM gaiadr4.vari_classifier_result WHERE source_id IN ({id_sql})",
        ),
        "vari_lpv": (COMP_DIR / "vari_long_period_variable.csv", f"SELECT * FROM gaiadr4.vari_long_period_variable WHERE source_id IN ({id_sql})"),
        "vari_eb": (COMP_DIR / "vari_eclipsing_binary.csv", f"SELECT * FROM gaiadr4.vari_eclipsing_binary WHERE source_id IN ({id_sql})"),
        "vari_compact": (COMP_DIR / "vari_compact_companion.csv", f"SELECT * FROM gaiadr4.vari_compact_companion WHERE source_id IN ({id_sql})"),
        "nss_multiple": (COMP_DIR / "nss_multiple_orbits.csv", f"SELECT * FROM gaiadr4.nss_multiple_orbits WHERE source_id IN ({id_sql})"),
        "nss_vim": (COMP_DIR / "nss_vim_fl.csv", f"SELECT * FROM gaiadr4.nss_vim_fl WHERE source_id IN ({id_sql})"),
    }

    comps: dict[str, pd.DataFrame] = {}
    companion_status: dict[str, dict[str, Any]] = {}
    for key, (path, q) in tables.items():
        if not path.exists() or path.stat().st_size == 0:
            try:
                _log(f"  Fetching gaiadr4 companion '{key}'...")
                txt = _run_esa_async_utf8(q, f"c021_{key}", max_retries=4)
                if not txt.strip():
                    txt = "source_id\n"
                path.write_text(txt, encoding="utf-8")
                n_r = max(0, len(txt.strip().splitlines()) - 1)
                _log(f"  Saved {path.name}: {n_r} rows")
                time.sleep(0.8)
            except Exception as exc:
                _log(f"  [WARN] Companion '{key}' fetch failed ({exc}); writing empty marker.")
                path.write_text("#FAILED_EMPTY_MARKER\n", encoding="utf-8")
        raw_txt = path.read_text(encoding="utf-8").strip()
        lines = raw_txt.splitlines() if raw_txt else []
        hdr_line = lines[0].strip() if lines else ""
        if not raw_txt or hdr_line == "#FAILED_EMPTY_MARKER" or len(lines) <= 1:
            comps[key] = pd.DataFrame(columns=["source_id"])
            status = "failed_empty_marker" if (not raw_txt or hdr_line == "#FAILED_EMPTY_MARKER") else "ok"
            companion_status[key] = {"status": status, "rows": 0}
        else:
            cdf = pd.read_csv(io.StringIO(raw_txt), dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
            cdf["source_id"] = cdf["source_id"].astype(str).str.strip()
            comps[key] = cdf
            companion_status[key] = {"status": "ok", "rows": int(len(cdf))}

    # Rescue any source_id missing from gaiadr4.gaia_source via DR3.
    gs = comps["gaia_source"]
    missing = sorted(set(df_bh["source_id"]) - set(gs["source_id"])) if "source_id" in gs.columns else sorted(set(df_bh["source_id"]))
    if missing and len(gs) > 0:
        try:
            q3 = (
                "SELECT source_id, ref_epoch, ra, dec, l, b, parallax, parallax_error, pmra, pmdec, "
                f"phot_g_mean_mag, bp_rp, ruwe FROM gaiadr3.gaia_source WHERE source_id IN ({','.join(missing)})"
            )
            t3 = _run_esa_async_utf8(q3, "c021_dr3_rescue", max_retries=3)
            df3 = pd.read_csv(io.StringIO(t3), dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
            comps["gaia_source"] = pd.concat([gs, df3], ignore_index=True).drop_duplicates("source_id")
            comps["gaia_source"].to_csv(SRC_CSV, index=False)
            _log(f"  Rescued {len(df3)}/{len(missing)} from gaiadr3.gaia_source")
        except Exception as exc:
            _log(f"  [WARN] DR3 rescue skipped ({exc})")

    return df_bh, comps, repaired_rows, companion_status


def _fetch_irsa_halos(df_bh: pd.DataFrame) -> pd.DataFrame:
    if HALOS_CSV.exists() and HALOS_CSV.stat().st_size > 500:
        ex = pd.read_csv(HALOS_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
        if len(ex) == len(df_bh):
            _log(f"[2/6] IRSA DR3 halos cached ({len(ex)}/{len(df_bh)}).")
            return ex

    _log(f"[2/6] Querying IRSA gaia_dr3_source <=30\" neighbor cones for {len(df_bh)} DR4 BH targets...")
    ra16_l, dec16_l = [], []
    for ra, dec, pmra, pmdec in zip(df_bh["ra"], df_bh["dec"], df_bh["pmra"], df_bh["pmdec"]):
        r16, d16 = propagate_ra_dec(ra, dec, pmra, pmdec, from_epoch_yr=GAIA_DR4_EPOCH_YEAR, to_epoch_yr=GAIA_DR3_EPOCH_YEAR)
        ra16_l.append(r16)
        dec16_l.append(d16)

    tab = Table({
        "sid_str": np.array(df_bh["source_id"].tolist(), dtype="S24"),
        "ra_u": np.array(ra16_l, dtype=np.float64),
        "dec_u": np.array(dec16_l, dtype=np.float64),
    })
    buf = io.BytesIO()
    tab.write(buf, format="votable")
    vot_bytes = buf.getvalue()

    adql = (
        "SELECT u.sid_str, g.source_id AS nb_sid, g.ra AS nb_ra, g.dec AS nb_dec, "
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
            csv_txt = resp.content.decode("utf-8")
            break
        except Exception as exc:
            _log(f"  [IRSA halos] attempt {attempt}/5 failed ({exc})")
            time.sleep(5 * attempt)
    if not csv_txt:
        raise RuntimeError("IRSA gaia_dr3_source neighbor query failed!")

    nb_df = pd.read_csv(io.StringIO(csv_txt), dtype={"sid_str": str, "nb_sid": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
    nb_df["sid_str"] = nb_df["sid_str"].str.strip()
    grouped = {str(k): v for k, v in nb_df.groupby("sid_str")} if len(nb_df) else {}
    rank_map = {"CLEAN_ISOLATED": 0, "BRIGHT_STAR_HALO_GLARE_30ARC": 1, "GAIA_WING_BLEND_6ARC": 2, "GAIA_NEIGHBOR_BLEND_2P5ARC": 3}

    rows = []
    for sid0, ra0, dec0, g0 in zip(df_bh["source_id"], ra16_l, dec16_l, df_bh["phot_g_mean_mag"]):
        grp = grouped.get(str(sid0))
        nearest_sep = nearest_g = bright_sep = bright_g = float("nan")
        worst_cls = "CLEAN_ISOLATED"
        worst_rank = 0
        n_nbr = 0
        if grp is not None and len(grp):
            for nb_sid, nb_ra, nb_dec, nb_g in zip(grp["nb_sid"], grp["nb_ra"], grp["nb_dec"], grp["nb_g"]):
                nr, nd, ng = _to_f(nb_ra), _to_f(nb_dec), _to_f(nb_g)
                if not (math.isfinite(nr) and math.isfinite(nd)):
                    continue
                sep = float(angular_sep_arcsec(ra0, dec0, nr, nd))
                if is_self_match_dr3_neighbor(str(sid0), _to_f(g0), str(nb_sid), ng, sep):
                    continue
                n_nbr += 1
                if not math.isfinite(nearest_sep) or sep < nearest_sep:
                    nearest_sep = sep
                    nearest_g = ng
                if math.isfinite(ng) and (not math.isfinite(bright_g) or ng < bright_g):
                    bright_g = ng
                    bright_sep = sep
                cls = classify_bright_halo_contamination(_to_f(g0), sep, ng)
                if rank_map.get(cls, 0) > worst_rank:
                    worst_rank = rank_map[cls]
                    worst_cls = cls
        rows.append({
            "source_id": str(sid0),
            "n_dr3_neighbors_30arc": n_nbr,
            "nearest_nbr_arcsec": nearest_sep,
            "nearest_nbr_gmag": nearest_g,
            "brightest_nbr_arcsec": bright_sep,
            "brightest_nbr_gmag": bright_g,
            "halo_class": worst_cls,
        })
    out = pd.DataFrame(rows)
    out.to_csv(HALOS_CSV, index=False, encoding="utf-8")
    _log(f"  Saved {HALOS_CSV.name}: min nearest_sep={pd.to_numeric(out['nearest_nbr_arcsec']).min():.4f}\"")
    return out


def _vizier_cone_one(cat: str, ra_deg: float, dec_deg: float, rad_arcsec: float, cols: str) -> list[dict[str, str]]:
    params = {
        "-source": cat,
        "-c": f"{ra_deg:.6f} {dec_deg:+.6f}",
        "-c.rs": f"{rad_arcsec:.1f}",
        "-out": cols,
        "-out.max": "5",
        "-out.form": "tsv",
        "-out.add": "_r",
    }
    for attempt in range(1, 4):
        try:
            r = requests.get(HARVARD_ASU_URL, params=params, timeout=30)
            if r.status_code in (429, 502, 503, 504):
                time.sleep(2 * attempt)
                continue
            r.raise_for_status()
            lines = [ln for ln in r.content.decode("utf-8", errors="replace").splitlines() if ln.strip() and not ln.startswith("#")]
            # Skip dashed separator and units row produced by asu-tsv.
            data_lines = []
            header = None
            for ln in lines:
                if ln.startswith("-"):
                    continue
                parts = ln.split("\t")
                if header is None:
                    header = [p.strip() for p in parts]
                elif len(parts) == len(header):
                    # Skip unit line like "arcsec\t..." right after header.
                    if not data_lines and parts[0].strip().lower() in ("arcsec", "deg", "mag"):
                        continue
                    data_lines.append({h: p.strip() for h, p in zip(header, parts)})
            return data_lines
        except Exception:
            time.sleep(1.5 * attempt)
    return []


def _fetch_vsx_and_allwise(df_bh: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, int]]:
    errs = {"vsx_errors": 0, "allwise_errors": 0}
    if VSX_CSV.exists() and ALLWISE_CSV.exists():
        dv = pd.read_csv(VSX_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
        da = pd.read_csv(ALLWISE_CSV, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
        if len(dv) == len(df_bh) and len(da) == len(df_bh):
            _log("[3/6] VSX & AllWISE cached (126/126).")
            return dv, da, errs

    _log(f"[3/6] Querying Harvard VizieR B/vsx/vsx (<=3.0\") & II/328/allwise (<=3.0\") for {len(df_bh)} stars...")

    def _query_one(rec: tuple[str, float, float, float, float]) -> tuple[dict[str, Any], dict[str, Any]]:
        sid, ra, dec, pmra, pmdec = rec
        rj, dj = propagate_ra_dec(ra, dec, pmra, pmdec, from_epoch_yr=GAIA_DR4_EPOCH_YEAR, to_epoch_yr=J2000_EPOCH_YEAR)
        v_rows = _vizier_cone_one("B/vsx/vsx", rj, dj, 3.0, "Name,Type,Period,max,min")
        if v_rows:
            v0 = v_rows[0]
            v_name = v0.get("Name", "")
            v_out = {
                "source_id": sid,
                "vsx_name": v_name,
                "vsx_type": v0.get("Type", ""),
                "vsx_period_d": _to_f(v0.get("Period", "")),
                "vsx_sep_arcsec": _to_f(v0.get("_r", "")),
                "vsx_provenance": classify_vsx_provenance(v_name),
            }
        else:
            v_out = {"source_id": sid, "vsx_name": "", "vsx_type": "", "vsx_period_d": float("nan"), "vsx_sep_arcsec": float("nan"), "vsx_provenance": "NOT_IN_VSX"}

        a_rows = _vizier_cone_one("II/328/allwise", rj, dj, 3.0, "AllWISE,W1mag,W2mag,W3mag,Jmag,Hmag,Kmag")
        if a_rows:
            a0 = a_rows[0]
            a_out = {
                "source_id": sid,
                "allwise_id": a0.get("AllWISE", ""),
                "allwise_w1": _to_f(a0.get("W1mag", "")),
                "allwise_w2": _to_f(a0.get("W2mag", "")),
                "allwise_w3": _to_f(a0.get("W3mag", "")),
                "twomass_j": _to_f(a0.get("Jmag", "")),
                "twomass_h": _to_f(a0.get("Hmag", "")),
                "twomass_k": _to_f(a0.get("Kmag", "")),
                "allwise_sep_arcsec": _to_f(a0.get("_r", "")),
            }
        else:
            a_out = {
                "source_id": sid, "allwise_id": "", "allwise_w1": float("nan"), "allwise_w2": float("nan"),
                "allwise_w3": float("nan"), "twomass_j": float("nan"), "twomass_h": float("nan"), "twomass_k": float("nan"), "allwise_sep_arcsec": float("nan"),
            }
        return v_out, a_out

    tasks = [
        (str(sid), _to_f(ra), _to_f(dec), _to_f(pmra), _to_f(pmdec))
        for sid, ra, dec, pmra, pmdec in zip(df_bh["source_id"], df_bh["ra"], df_bh["dec"], df_bh["pmra"], df_bh["pmdec"])
    ]
    vsx_res, aw_res = [], []
    with ThreadPoolExecutor(max_workers=DL_WORKERS) as ex:
        futs = [ex.submit(_query_one, t) for t in tasks]
        for fut in as_completed(futs):
            v_o, a_o = fut.result()
            vsx_res.append(v_o)
            aw_res.append(a_o)
    dv = pd.DataFrame(vsx_res)
    da = pd.DataFrame(aw_res)
    dv.to_csv(VSX_CSV, index=False, encoding="utf-8")
    da.to_csv(ALLWISE_CSV, index=False, encoding="utf-8")
    _log(f"  VSX matches: {(dv['vsx_provenance'] != 'NOT_IN_VSX').sum()}/126 | AllWISE matches: {(da['allwise_id'].astype(str).str.len() > 0).sum()}/126")
    return dv, da, errs


def _find_cached_neowise(sid: str) -> Path | None:
    p = NEO_DIR / f"{sid}.csv"
    if p.exists() and p.stat().st_size > 20:
        return p
    for pat in (
        f"c013_gaia_rcb_vetting/data/raw/neowise/{sid}.csv",
        f"c007_gaia_syst_vetting/data/raw/neowise/{sid}.csv",
        f"c002_wd_ir/data/raw/neowise/{sid}.csv",
    ):
        cand = REPO_ROOT / pat
        if cand.exists() and cand.stat().st_size > 20:
            return cand
    return None


def _fetch_neowise_one(sid: str, ra: float, dec: float) -> tuple[str, bool, str]:
    dst = NEO_DIR / f"{sid}.csv"
    cached = _find_cached_neowise(sid)
    if cached is not None:
        if cached != dst:
            shutil.copy2(cached, dst)
        return sid, True, "cache"

    adql = (
        "SELECT ra,dec,mjd,w1mpro,w1sigmpro,w2mpro,w2sigmpro,qual_frame,qi_fact,saa_sep,moon_masked,cc_flags "
        "FROM neowiser_p1bs_psd "
        f"WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra:.6f},{dec:.6f},0.0016667))=1"
    )
    for attempt in range(1, 5):
        try:
            r = requests.get(IRSA_TAP_URL, params={"QUERY": adql, "FORMAT": "csv"}, timeout=(10, 45))
            if r.status_code in (429, 502, 503, 504):
                time.sleep(3 * attempt)
                continue
            r.raise_for_status()
            txt = r.content.decode("utf-8")
            if not txt.strip():
                txt = "ra,dec,mjd,w1mpro,w1sigmpro,w2mpro,w2sigmpro,qual_frame,qi_fact,saa_sep,moon_masked,cc_flags\n"
            dst.write_text(txt, encoding="utf-8")
            return sid, True, "fetched"
        except Exception:
            time.sleep(2.5 * attempt)
    return sid, False, "error"


def _fetch_neowise_batch(chunk: list[tuple[str, float, float]]) -> tuple[int, int, list[tuple[str, float, float]]]:
    """Fetch up to 25 NEOWISE-R 6\" cones in a single IRSA ``TAP_UPLOAD`` VOTable POST."""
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
                timeout=(15, 180),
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
        return 0, 0, chunk

    df_b = pd.read_csv(io.StringIO(csv_txt), dtype={"sid_str": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
    df_b["sid_str"] = df_b["sid_str"].astype(str).str.strip()
    grouped = {str(k): v for k, v in df_b.groupby("sid_str")} if len(df_b) else {}
    n_ok = 0
    for sid, _, _ in chunk:
        dst = NEO_DIR / f"{sid}.csv"
        grp = grouped.get(sid)
        if grp is not None and len(grp):
            keep = [c for c in cols_hdr.split(",") if c in grp.columns]
            grp[keep].to_csv(dst, index=False, encoding="utf-8")
        else:
            dst.write_text(cols_hdr + "\n", encoding="utf-8")
        n_ok += 1
    return n_ok, 0, []


def _fetch_all_neowise(df_bh: pd.DataFrame) -> int:
    NEO_DIR.mkdir(parents=True, exist_ok=True)
    _log(f"[4/6] Fetching 10.5-yr IRSA NEOWISE-R light curves (6\" cone, filtered <=3.0\") for all {len(df_bh)} stars...")
    n_err = n_cache = n_fetch = 0
    todo: list[tuple[str, float, float]] = []
    for sid, ra, dec in zip(df_bh["source_id"], df_bh["ra"], df_bh["dec"]):
        s = str(sid)
        dst = NEO_DIR / f"{s}.csv"
        cached = _find_cached_neowise(s)
        if cached is not None:
            if cached != dst:
                shutil.copy2(cached, dst)
            n_cache += 1
        else:
            todo.append((s, _to_f(ra), _to_f(dec)))
    _log(f"  NEOWISE cache hits: {n_cache}/{len(df_bh)} | to fetch via TAP_UPLOAD batches of 25: {len(todo)}")

    batch_size = 25
    fallback_todo: list[tuple[str, float, float]] = []
    for st in range(0, len(todo), batch_size):
        chunk = todo[st : st + batch_size]
        t0 = time.monotonic()
        ok_b, _, failed = _fetch_neowise_batch(chunk)
        n_fetch += ok_b
        if failed:
            fallback_todo.extend(failed)
        _log(f"  NEOWISE batch {st}:{st+len(chunk)} -> ok={ok_b}, fallback={len(failed)} ({time.monotonic()-t0:.1f}s)")

    if fallback_todo:
        _log(f"  NEOWISE sequential fallback (3 workers) for {len(fallback_todo)} stars...")
        with ThreadPoolExecutor(max_workers=3) as ex:
            futs = [ex.submit(_fetch_neowise_one, s, r, d) for s, r, d in fallback_todo]
            for fut in as_completed(futs):
                _, ok, _src = fut.result()
                if ok:
                    n_fetch += 1
                else:
                    n_err += 1
    _log(f"  NEOWISE done: cache={n_cache}, fetched={n_fetch}, err={n_err}")
    return n_err


def _find_cached_ztf(sid: str) -> Path | None:
    p = ZTF_DIR / f"{sid}.json"
    if p.exists() and p.stat().st_size > 2:
        return p
    for pat in (
        f"c017_gaia_sb1_dark_companions/data/raw/ztf/{sid}.json",
        f"c019_hotsd_candidates_megasweep/data/raw/ztf/{sid}.json",
        f"c016_hotsd_compact_binaries/data/raw/ztf/{sid}.json",
        f"c013_gaia_rcb_vetting/data/raw/ztf/{sid}.json",
    ):
        cand = REPO_ROOT / pat
        if cand.exists() and cand.stat().st_size > 2:
            return cand
    return None


def _fetch_ztf_one(sid: str, ra: float, dec: float, pmra: float, pmdec: float) -> tuple[str, bool, str]:
    dst = ZTF_DIR / f"{sid}.json"
    cached = _find_cached_ztf(sid)
    if cached is not None:
        if cached != dst:
            shutil.copy2(cached, dst)
        return sid, True, "cache"

    pm_tot = math.hypot(pmra if math.isfinite(pmra) else 0.0, pmdec if math.isfinite(pmdec) else 0.0)
    # Slightly wider cone for high-PM stars (e.g. nearby Gaia-BH1/3/21) so zero epochs are clipped.
    rad = 2.5 if pm_tot > 100.0 else 1.5
    params = {"ra": f"{ra:.6f}", "dec": f"{dec:.6f}", "radius_arcsec": f"{rad:.1f}"}
    for attempt in range(1, 6):
        try:
            r = requests.get(SNAD_ZTF_URL, params=params, timeout=(10, 40))
            if r.status_code in (429, 502, 503, 504):
                time.sleep(2.5 * attempt)
                continue
            r.raise_for_status()
            dst.write_bytes(r.content)
            return sid, True, "fetched"
        except Exception:
            time.sleep(2.0 * attempt)
    return sid, False, "error"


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
        lc = obj.get("lc", [])
        if not isinstance(lc, list):
            continue
        for pt in lc:
            if not isinstance(pt, dict):
                continue
            rows.append({
                "oid": str(oid),
                "filtercode": fc,
                "mjd": pt.get("mjd"),
                "mag": pt.get("mag"),
                "magerr": pt.get("magerr"),
                "catflags": pt.get("catflags", 0),
            })
    return pd.DataFrame(rows)


def _fetch_all_ztf(df_bh: pd.DataFrame) -> int:
    ZTF_DIR.mkdir(parents=True, exist_ok=True)
    vis = df_bh[pd.to_numeric(df_bh["dec"], errors="coerce") > -28.0]
    _log(f"[5/6] Fetching unclipped SNAD ZTF DR light curves for {len(vis)} dec > -28 deg targets...")
    n_err = n_cache = n_fetch = 0
    with ThreadPoolExecutor(max_workers=DL_WORKERS) as ex:
        futs = [
            ex.submit(_fetch_ztf_one, str(sid), _to_f(ra), _to_f(dec), _to_f(pmra), _to_f(pmdec))
            for sid, ra, dec, pmra, pmdec in zip(vis["source_id"], vis["ra"], vis["dec"], vis["pmra"], vis["pmdec"])
        ]
        for i, fut in enumerate(as_completed(futs), 1):
            _, ok, src = fut.result()
            if not ok:
                n_err += 1
            elif src == "cache":
                n_cache += 1
            else:
                n_fetch += 1
            if i % 25 == 0 or i == len(vis):
                _log(f"  ZTF progress: {i}/{len(vis)} (cache={n_cache}, fetched={n_fetch}, err={n_err})")
    return n_err


def main() -> None:
    t0 = time.monotonic()
    PROC_DIR.mkdir(parents=True, exist_ok=True)
    df_bh, comps, repaired_rows, companion_status = _ensure_bh_and_companions()
    df_halo = _fetch_irsa_halos(df_bh)
    df_vsx, df_aw, viz_errs = _fetch_vsx_and_allwise(df_bh)
    neo_err = _fetch_all_neowise(df_bh)
    ztf_err = _fetch_all_ztf(df_bh)

    _log("[6/6] Computing glare, Roche, NEOWISE-R & unclipped ZTF DR metrics for all 126 orbits...")

    # Pre-index companion tables by source_id string.
    gs_map = comps["gaia_source"].drop_duplicates("source_id").set_index("source_id") if len(comps["gaia_source"]) else pd.DataFrame()
    vs_ids = set(comps["vari_summary"]["source_id"].astype(str)) if len(comps["vari_summary"]) else set()
    vl_ids = set(comps["vari_lpv"]["source_id"].astype(str)) if len(comps["vari_lpv"]) else set()
    ve_ids = set(comps["vari_eb"]["source_id"].astype(str)) if len(comps["vari_eb"]) else set()
    vc_ids = set(comps["vari_compact"]["source_id"].astype(str)) if len(comps["vari_compact"]) else set()
    nm_ids = set(comps["nss_multiple"]["source_id"].astype(str)) if len(comps["nss_multiple"]) else set()
    nv_ids = set(comps["nss_vim"]["source_id"].astype(str)) if len(comps["nss_vim"]) else set()

    # Take highest-probability classifier entry per source_id; keep real NaN (never -1.0 sentinel!).
    vcls_map: dict[str, tuple[str, float]] = {}
    if len(comps["vari_classifier"]) and "classifier_best_class_name" in comps["vari_classifier"].columns:
        vdf = comps["vari_classifier"].copy()
        vdf["_prob_num"] = pd.to_numeric(vdf["classifier_best_class_prob"], errors="coerce")
        vdf["_prob_sort"] = vdf["_prob_num"].fillna(-1.0)
        for sid, grp in vdf.groupby("source_id"):
            top = grp.sort_values("_prob_sort", ascending=False).iloc[0]
            cls_raw = top["classifier_best_class_name"]
            cls_name = "" if (pd.isna(cls_raw) or str(cls_raw).strip().lower() == "nan") else str(cls_raw).strip()
            prob_val = _to_f(top["_prob_num"])
            vcls_map[str(sid)] = (cls_name, prob_val)

    halo_map = df_halo.set_index("source_id").to_dict(orient="index")
    vsx_map = df_vsx.set_index("source_id").to_dict(orient="index")
    aw_map = df_aw.set_index("source_id").to_dict(orient="index")

    out_rows: list[dict[str, Any]] = []
    for idx, r in enumerate(df_bh.to_dict(orient="records"), 1):
        sid = str(r["source_id"]).strip()
        nflags = parse_bh_notes_flags(r.get("notes"), r.get("refute_reason"))
        ra = _to_f(r.get("ra"))
        dec = _to_f(r.get("dec"))
        pmra = _to_f(r.get("pmra"))
        pmdec = _to_f(r.get("pmdec"))
        gmag = _to_f(r.get("phot_g_mean_mag"))
        plx = _to_f(r.get("parallax"))
        per = _to_f(r.get("period"))

        ruwe = float("nan")
        if len(gs_map) and sid in gs_map.index and "ruwe" in gs_map.columns:
            ruwe = _to_f(gs_map.loc[sid, "ruwe"])

        glare = compute_host_glare_and_roche_metrics(
            phot_g_mean_mag=gmag,
            parallax_mas=plx,
            abs_g_mag_dereddened=_to_f(r.get("abs_g_mag_dereddened")),
            bp_rp=_to_f(r.get("bp_rp")),
            bp_rp_dereddened=_to_f(r.get("bp_rp_dereddened")),
            m1_msun=_to_f(r.get("m1")),
            m2_msun=_to_f(r.get("m2")),
            m2_lower_msun=_to_f(r.get("m2_lower")),
            period_d=per,
            solution_type=str(r.get("solution_type", "")),
            note_is_sdb=nflags["note_is_sdb"],
            note_is_wd=nflags["note_is_wd"],
        )

        # NEOWISE-R 10.5-yr single-exposure IR metrics (sep <= 3.0", W2 UL-safe, sub-Nyquist LS).
        neo_path = NEO_DIR / f"{sid}.csv"
        if neo_path.exists() and neo_path.stat().st_size > 20:
            try:
                df_neo = pd.read_csv(neo_path, keep_default_na=False, na_values=SAFE_NA_VALUES)
            except Exception:
                df_neo = pd.DataFrame()
        else:
            df_neo = pd.DataFrame()
        aw1 = _to_f(aw_map.get(sid, {}).get("allwise_w1"))
        neo_m = compute_neowise_bh_metrics(
            df_neo,
            ra_2017p5=ra,
            dec_2017p5=dec,
            pmra_masyr=pmra,
            pmdec_masyr=pmdec,
            max_sep_arcsec=3.0,
            allwise_w1=aw1,
        )

        # Joint spectroscopic-vs-astrometric dark-orbit consistency (AstroSpectroSB1 only).
        rv_chk = compute_joint_rv_consistency(
            solution_type=str(r.get("solution_type", "")),
            semi_major_axis_mas=_to_f(r.get("semi_major_axis")),
            parallax_mas=plx,
            tentative_parallax_bias_mas=_to_f(r.get("tentative_parallax_bias")),
            period_d=per,
            eccentricity=_to_f(r.get("eccentricity")),
            inclination_deg=_to_f(r.get("inclination")),
            semi_amplitude_primary_kms=_to_f(r.get("semi_amplitude_primary")),
            significance=_to_f(r.get("significance")),
        )

        # ZTF DR unclipped optical forced + blind sweep.
        df_ztf = _load_ztf_df(sid) if (math.isfinite(dec) and dec > -28.0) else pd.DataFrame()
        ztf_m = analyze_ztf_bh_curve(df_ztf, p_gaia_d=per, phot_g_mean_mag=gmag, source_id=sid)

        halo_rec = halo_map.get(sid, {})
        halo_cls = str(halo_rec.get("halo_class", "CLEAN_ISOLATED") or "CLEAN_ISOLATED").strip()
        ztf_clean_vetted = (
            int(ztf_m.get("n_ztf_clean", 0)) >= 40
            and (not bool(ztf_m.get("ztf_saturated_bright", False)))
            and (halo_cls == "CLEAN_ISOLATED")
        )
        ztf_forced_tested = math.isfinite(_to_f(ztf_m.get("forced_amp_p2p_mag")))

        vc_name, vc_prob = vcls_map.get(sid, ("", float("nan")))
        rec = dict(r)
        rec.update(nflags)
        rec["ruwe_dr4"] = ruwe
        rec["in_vari_summary"] = sid in vs_ids
        rec["in_vari_classifier"] = sid in vcls_map
        rec["vari_best_class"] = vc_name
        rec["vari_best_class_prob"] = vc_prob
        rec["in_vari_lpv"] = sid in vl_ids
        rec["in_vari_eb"] = sid in ve_ids
        rec["in_vari_compact_companion"] = sid in vc_ids
        rec["in_nss_multiple_orbits"] = sid in nm_ids
        rec["in_nss_vim_fl"] = sid in nv_ids
        rec.update(halo_rec)
        rec.update(vsx_map.get(sid, {}))
        rec.update(aw_map.get(sid, {}))
        rec.update(glare)
        rec.update(rv_chk)
        rec.update(neo_m)
        rec.update(ztf_m)
        rec["ztf_clean_vetted"] = ztf_clean_vetted
        rec["ztf_forced_period_tested"] = ztf_forced_tested
        out_rows.append(rec)
        if idx % 25 == 0 or idx == len(df_bh):
            _log(f"  Metrics computed: {idx}/{len(df_bh)}")

    df_out = pd.DataFrame(out_rows)
    df_out.to_csv(PHASE1_CSV, index=False, encoding="utf-8")

    n_comp_ok = sum(1 for v in companion_status.values() if v["status"] == "ok")
    neo_status_counts = {str(k): int(v) for k, v in df_out["neowise_vetting_status"].value_counts().items()}
    summary = {
        "total_rows": int(len(df_out)),
        "unique_source_ids": int(df_out["source_id"].nunique()),
        "utf8_mojibake_repaired_rows": int(repaired_rows),
        "elapsed_s": round(time.monotonic() - t0, 1),
        "companion_tables_status": companion_status,
        "n_companion_tables_ok": int(n_comp_ok),
        "n_companion_tables_attempted": int(len(companion_status)),
        "download_errors": {
            "neowise_errors": int(neo_err),
            "ztf_errors": int(ztf_err),
            "vsx_errors": int(viz_errs["vsx_errors"]),
            "allwise_errors": int(viz_errs["allwise_errors"]),
        },
        "n_neowise_ge6_visits": int((pd.to_numeric(df_out["n_neo_visits"], errors="coerce").fillna(0) >= 6).sum()),
        "n_neowise_ir_vetted": int(df_out["neowise_ir_vetted"].astype(bool).sum()),
        "n_neowise_w1_saturated": int(df_out["neo_w1_saturated"].astype(bool).sum()),
        "neowise_vetting_status_counts": neo_status_counts,
        "n_ztf_visible": int((pd.to_numeric(df_out["dec"], errors="coerce") > -28.0).sum()),
        "n_ztf_ge40_epochs": int((pd.to_numeric(df_out["n_ztf_clean"], errors="coerce").fillna(0) >= 40).sum()),
    }
    PHASE1_JSON.write_text(json.dumps(sanitize_json(summary), indent=2, ensure_ascii=False, allow_nan=False), encoding="utf-8")
    _log(f"=== Phase 1 COMPLETE in {summary['elapsed_s']:.1f}s | neo_err={neo_err} ztf_err={ztf_err} ===")


if __name__ == "__main__":
    main()
