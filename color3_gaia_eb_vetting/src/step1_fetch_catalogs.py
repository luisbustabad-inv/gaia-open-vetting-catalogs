"""Step 1 (Color #3): Fetch nearby (d <= 200 pc) Gaia DR3 eclipsing binary candidates,
close optical neighbors (< 6"), Holl+23 scan-angle flags, AAVSO VSX cross-matches,
and Chen et al. (2020) ZTF Periodic Variables cross-matches.

How to adapt this script:
- Edit the ADQL `WHERE` clause in `fetch_gaia_eb_sample()` to change distance (`parallax BETWEEN 5.0 AND 1000.0`),
  sky footprint (`dec > -28.0` for ZTF), or bright saturation limit (`phot_g_mean_mag >= 13.0`).
- Change `radius_deg` in `fetch_gaia_neighbors()` to widen/narrow the close-companion crowding search.
- Delete individual CSVs in `data/raw/` only if you want to force a fresh remote query.

All outputs are cached inside color3_gaia_eb_vetting/data/raw/ so re-runs are instant.
"""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor, as_completed
import io
import json
from pathlib import Path
import sys
import time
from typing import Any

import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from color3_gaia_eb_vetting.src.eb_vetting_math import (
    GAIA_DR3_EPOCH_MJD,
    J2000_EPOCH_MJD,
    ZTF_REF_EPOCH_MJD,
    angular_separation_arcsec,
    compare_periods,
    propagate_gaia_to_epoch,
    riello_c_star_and_sigma,
)

C3_DIR = Path(__file__).resolve().parents[1]
RAW_DIR = C3_DIR / "data" / "raw"
REP_DIR = C3_DIR / "reports"

# --- Configurable endpoints and cache paths ---
ESA_GAIA_TAP_URL = "https://gea.esac.esa.int/tap-server/tap/sync"
VIZIER_HARVARD_URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
VIZIER_FALLBACK_URL = "https://vizier.nao.ac.jp/viz-bin/asu-tsv"

GAIA_CATALOG_CSV = RAW_DIR / "gaia_eb_200pc_ztf.csv"
NEIGHBORS_RAW_CSV = RAW_DIR / "gaia_neighbors_raw.csv"
NEIGHBORS_SUM_CSV = RAW_DIR / "gaia_neighbors_6arcsec.csv"
VSX_CSV = RAW_DIR / "vsx_xmatch.csv"
CHEN20_CSV = RAW_DIR / "chen2020_ztf_xmatch.csv"
SUMMARY_JSON = REP_DIR / "color3_phase1_summary.json"


def _post_gaia_tap(query: str, timeout: int = 120, max_retries: int = 5) -> pd.DataFrame:
    """Execute a synchronous ADQL query against ESA Gaia TAP with exponential backoff retries."""
    last_err: Exception | None = None
    for attempt in range(1, max_retries + 1):
        try:
            r = requests.post(
                ESA_GAIA_TAP_URL,
                data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": query},
                timeout=timeout,
            )
            if r.status_code == 200 and "QUERY_STATUS" not in r.text[:250]:
                return pd.read_csv(io.StringIO(r.text))
            raise RuntimeError(f"HTTP {r.status_code}: {r.text[:250]}")
        except Exception as exc:
            last_err = exc
            if attempt < max_retries:
                wait_s = min(4 * (2 ** (attempt - 1)), 45)
                print(f"  [Gaia TAP retry {attempt}/{max_retries}] {type(exc).__name__}: {exc}; waiting {wait_s}s...")
                time.sleep(wait_s)
    raise RuntimeError(f"Gaia TAP query failed after {max_retries} attempts: {last_err}") from last_err


def fetch_gaia_eb_sample() -> pd.DataFrame:
    """Load or query nearby Gaia DR3 vari_eclipsing_binary candidates with astrometry and Holl+23 flags.

    Adds derived distance (`dist_pc`), absolute magnitude (`M_G`), orbital period (`gaia_period_d`),
    Riello+21 `C*` excess factor, and proper-motion-propagated J2000/J2020 coordinates for cross-matching.
    """
    if GAIA_CATALOG_CSV.exists():
        df = pd.read_csv(GAIA_CATALOG_CSV, dtype={"source_id": "int64"})
        print(f"[1/4] Loaded cached Gaia DR3 EB sample: N={len(df)} ({GAIA_CATALOG_CSV.name})")
        return df

    print("[1/4] Querying ESA Gaia TAP for nearby (d <= 200 pc) vari_eclipsing_binary...")
    q = """
    SELECT
      g.source_id, g.ra, g.dec, g.l, g.b,
      g.parallax, g.parallax_error, g.parallax_over_error,
      g.pmra, g.pmra_error, g.pmdec, g.pmdec_error,
      g.ruwe, g.ipd_frac_multi_peak, g.ipd_gof_harmonic_amplitude,
      g.non_single_star, g.astrometric_excess_noise, g.astrometric_excess_noise_sig,
      g.phot_g_mean_mag, g.phot_g_mean_flux_over_error,
      g.phot_bp_mean_mag, g.phot_rp_mean_mag, g.bp_rp, g.phot_bp_rp_excess_factor,
      g.has_xp_continuous, g.phot_variable_flag,
      eb.global_ranking, eb.reference_time, eb.frequency, eb.frequency_error,
      eb.model_type, eb.num_model_parameters, eb.reduced_chi2 AS eb_reduced_chi2,
      eb.derived_primary_ecl_phase, eb.derived_primary_ecl_duration, eb.derived_primary_ecl_depth,
      eb.derived_secondary_ecl_phase, eb.derived_secondary_ecl_duration, eb.derived_secondary_ecl_depth,
      eb.geom_model_reference_level, eb.geom_model_cosine_half_period_amplitude,
      vs.num_selected_g_fov, vs.num_selected_bp, vs.num_selected_rp,
      vs.range_mag_g_fov, vs.trimmed_range_mag_g_fov, vs.std_dev_mag_g_fov,
      vs.abbe_mag_g_fov, vs.skewness_mag_g_fov, vs.stetson_mag_g_fov,
      vs.in_vari_classification_result, vs.in_vari_rotation_modulation,
      sp.spearman_corr_exf_g_fov, sp.spearman_corr_ipd_g_fov,
      sp.scan_angle_model_ampl_g_fov, sp.scan_angle_model_ampl_sig_g_fov,
      sp.scan_angle_model_f2_g_fov
    FROM gaiadr3.gaia_source AS g
    JOIN gaiadr3.vari_eclipsing_binary AS eb ON g.source_id = eb.source_id
    LEFT JOIN gaiadr3.vari_summary AS vs ON g.source_id = vs.source_id
    LEFT JOIN gaiadr3.vari_spurious_signals AS sp ON g.source_id = sp.source_id
    WHERE g.parallax BETWEEN 5.0 AND 1000.0
      AND g.parallax_over_error >= 10.0
      AND g.dec > -28.0
      AND g.phot_g_mean_mag >= 13.0
      AND g.phot_variable_flag = 'VARIABLE'
    """
    df = _post_gaia_tap(q, timeout=150)
    df["source_id"] = df["source_id"].astype("int64")
    df = df.sort_values("source_id").reset_index(drop=True)

    df["dist_pc"] = 1000.0 / df["parallax"].to_numpy(dtype=np.float64)
    df["M_G"] = df["phot_g_mean_mag"] + 5.0 * np.log10(df["parallax"] / 100.0)
    df["gaia_period_d"] = 1.0 / df["frequency"].to_numpy(dtype=np.float64)
    df["gaia_period_err_d"] = df["frequency_error"] / (df["frequency"] ** 2)
    c_star, sig_c = riello_c_star_and_sigma(df["bp_rp"], df["phot_bp_rp_excess_factor"], df["phot_g_mean_mag"])
    df["c_star"] = c_star
    df["sigma_c_star"] = sig_c

    ra2000, dec2000 = propagate_gaia_to_epoch(
        df["ra"], df["dec"], df["pmra"], df["pmdec"], GAIA_DR3_EPOCH_MJD, J2000_EPOCH_MJD
    )
    ra2020, dec2020 = propagate_gaia_to_epoch(
        df["ra"], df["dec"], df["pmra"], df["pmdec"], GAIA_DR3_EPOCH_MJD, ZTF_REF_EPOCH_MJD
    )
    df["ra_j2000"] = ra2000
    df["dec_j2000"] = dec2000
    df["ra_j2020"] = ra2020
    df["dec_j2020"] = dec2020

    df.to_csv(GAIA_CATALOG_CSV, index=False)
    print(f"  Saved {len(df)} Gaia DR3 EB candidates -> {GAIA_CATALOG_CSV.name}")
    return df


def fetch_gaia_neighbors(df: pd.DataFrame) -> pd.DataFrame:
    """Count and summarize Gaia DR3 optical neighbors within 2\", 3\", and 6\" of each EB candidate.

    Uses batched cone queries (25 targets per ADQL call) bounded by declination to stay fast on ESA TAP.
    """
    if NEIGHBORS_SUM_CSV.exists() and NEIGHBORS_RAW_CSV.exists():
        ns = pd.read_csv(NEIGHBORS_SUM_CSV, dtype={"source_id": "int64"})
        if len(ns) == len(df):
            print(f"[2/4] Loaded cached Gaia close neighbors: N={len(ns)} ({NEIGHBORS_SUM_CSV.name})")
            return ns

    print("[2/4] Querying ESA Gaia TAP for optical neighbors within 6\" around all targets...")
    batch_size = 25
    raw_frames: list[pd.DataFrame] = []
    radius_deg = 6.0 / 3600.0
    n_batches = (len(df) + batch_size - 1) // batch_size

    for b_idx in range(n_batches):
        sub = df.iloc[b_idx * batch_size : (b_idx + 1) * batch_size]
        clauses = []
        for _, r in sub.iterrows():
            ra0, dec0, sid0 = float(r["ra"]), float(r["dec"]), int(r["source_id"])
            clauses.append(
                f"CONTAINS(POINT('ICRS', n.ra, n.dec), CIRCLE('ICRS', {ra0:.7f}, {dec0:.7f}, {radius_deg:.7f})) = 1"
            )
        where_or = " OR ".join(clauses)
        min_dec = float(sub["dec"].min()) - 0.01
        max_dec = float(sub["dec"].max()) + 0.01
        q = f"""
        SELECT n.source_id AS nb_source_id, n.ra AS nb_ra, n.dec AS nb_dec,
               n.phot_g_mean_mag AS nb_gmag, n.bp_rp AS nb_bp_rp
        FROM gaiadr3.gaia_source AS n
        WHERE n.dec BETWEEN {min_dec:.5f} AND {max_dec:.5f}
          AND ({where_or})
        """
        nb_df = _post_gaia_tap(q, timeout=120)
        if not nb_df.empty:
            nb_df["nb_source_id"] = nb_df["nb_source_id"].astype("int64")
            nb_ra = nb_df["nb_ra"].to_numpy(dtype=np.float64)
            nb_dec = nb_df["nb_dec"].to_numpy(dtype=np.float64)
            nb_sid = nb_df["nb_source_id"].to_numpy(dtype=np.int64)
            # Match back each neighbor to its target in sub
            for _, r in sub.iterrows():
                sid0, ra0, dec0, g0 = int(r["source_id"]), float(r["ra"]), float(r["dec"]), float(r["phot_g_mean_mag"])
                seps = angular_separation_arcsec(ra0, dec0, nb_ra, nb_dec)
                hit = (seps <= 6.0) & (nb_sid != sid0)
                if np.any(hit):
                    tmp = nb_df.loc[hit].copy()
                    tmp["target_source_id"] = sid0
                    tmp["sep_arcsec"] = seps[hit]
                    tmp["delta_g_nb_minus_target"] = tmp["nb_gmag"] - g0
                    raw_frames.append(tmp)
        print(f"  Neighbors batch {b_idx + 1}/{n_batches} done (raw pairs so far: {sum(len(x) for x in raw_frames)})")
        time.sleep(0.2)

    if raw_frames:
        raw_all = pd.concat(raw_frames, ignore_index=True)
        raw_all = raw_all.drop_duplicates(subset=["target_source_id", "nb_source_id"]).reset_index(drop=True)
    else:
        raw_all = pd.DataFrame(
            columns=["target_source_id", "nb_source_id", "nb_ra", "nb_dec", "nb_gmag", "nb_bp_rp", "sep_arcsec", "delta_g_nb_minus_target"]
        )
    raw_all.to_csv(NEIGHBORS_RAW_CSV, index=False)

    grouped = raw_all.groupby("target_source_id") if not raw_all.empty else None
    rows = []
    for _, r in df.iterrows():
        sid0 = int(r["source_id"])
        g0 = float(r["phot_g_mean_mag"])
        if grouped is not None and sid0 in grouped.groups:
            g_sub = grouped.get_group(sid0).sort_values("sep_arcsec")
            n2 = int((g_sub["sep_arcsec"] <= 2.0).sum())
            n3 = int((g_sub["sep_arcsec"] <= 3.0).sum())
            n6 = int((g_sub["sep_arcsec"] <= 6.0).sum())
            nearest_sep = float(g_sub["sep_arcsec"].iloc[0])
            nearest_g = float(g_sub["nb_gmag"].iloc[0]) if pd.notna(g_sub["nb_gmag"].iloc[0]) else np.nan
            nearest_dg = nearest_g - g0 if np.isfinite(nearest_g) else np.nan
            brightest_g = float(g_sub["nb_gmag"].min()) if g_sub["nb_gmag"].notna().any() else np.nan
        else:
            n2 = n3 = n6 = 0
            nearest_sep = nearest_g = nearest_dg = brightest_g = np.nan
        rows.append(
            {
                "source_id": sid0,
                "n_gaia_nb_2arcsec": n2,
                "n_gaia_nb_3arcsec": n3,
                "n_gaia_nb_6arcsec": n6,
                "nearest_gaia_nb_arcsec": nearest_sep,
                "nearest_gaia_nb_gmag": nearest_g,
                "nearest_gaia_nb_delta_g": nearest_dg,
                "brightest_nb_6arcsec_gmag": brightest_g,
            }
        )
    ns_df = pd.DataFrame(rows)
    ns_df.to_csv(NEIGHBORS_SUM_CSV, index=False)
    print(f"  Saved {len(raw_all)} neighbor pairs -> {NEIGHBORS_RAW_CSV.name} and summary -> {NEIGHBORS_SUM_CSV.name}")
    return ns_df


def _vizier_cone_single(
    source: str,
    ra_deg: float,
    dec_deg: float,
    radius_arcsec: float,
    out_cols: str,
    max_retries: int = 4,
) -> dict[str, Any]:
    """Run one VizieR TSV cone search (Harvard primary, NAO Japan fallback) and return the nearest hit."""
    params = {
        "-source": source,
        "-c": f"{ra_deg:.6f} {dec_deg:+.6f}",
        "-c.rs": f"{radius_arcsec:.2f}",
        "-out": out_cols,
        "-out.max": "5",
    }
    urls = [VIZIER_HARVARD_URL, VIZIER_FALLBACK_URL]
    last_err: Exception | None = None
    for attempt in range(1, max_retries + 1):
        url = urls[0] if attempt <= 2 else urls[1]
        try:
            r = requests.get(url, params=params, timeout=25)
            if r.status_code != 200:
                raise RuntimeError(f"HTTP {r.status_code}")
            lines = [ln for ln in r.text.splitlines() if not ln.startswith("#") and ln.strip() != ""]
            if len(lines) < 4:
                return {"_ok": True, "_matched": False}
            tbl = pd.read_csv(io.StringIO("\n".join([lines[0]] + lines[3:])), sep="\t", dtype=str)
            if tbl.empty:
                return {"_ok": True, "_matched": False}
            # Sort by _r ascending if present
            if "_r" in tbl.columns:
                tbl["_r_num"] = pd.to_numeric(tbl["_r"], errors="coerce")
                tbl = tbl.sort_values("_r_num")
            rec = {k.strip(): (str(v).strip() if pd.notna(v) else "") for k, v in tbl.iloc[0].to_dict().items() if k != "_r_num"}
            rec["_ok"] = True
            rec["_matched"] = True
            return rec
        except Exception as exc:
            last_err = exc
            if attempt < max_retries:
                time.sleep(min(2 * attempt, 10))
    return {"_ok": False, "_matched": False, "_error": str(last_err)}


def fetch_vizier_xmatch(
    df: pd.DataFrame,
    out_path: Path,
    label: str,
    source: str,
    ra_col: str,
    dec_col: str,
    radius_arcsec: float,
    out_cols: str,
    prefix: str,
    max_workers: int = 4,
) -> pd.DataFrame:
    """Cross-match a target DataFrame against a VizieR table in parallel and cache the result CSV."""
    if out_path.exists():
        cached = pd.read_csv(out_path, dtype={"source_id": "int64"})
        if len(cached) == len(df) and cached.get("_ok", pd.Series(True, index=cached.index)).all():
            print(f"  Loaded cached {label}: N={len(cached)}, matched={int(cached[f'{prefix}matched'].sum())} ({out_path.name})")
            return cached

    print(f"  Querying VizieR {source} for {len(df)} targets (r={radius_arcsec}\", workers={max_workers})...")
    results: dict[int, dict[str, Any]] = {}

    def _work(idx_row: tuple[int, float, float]) -> tuple[int, dict[str, Any]]:
        """Worker wrapper that returns `(source_id, vizier_match_dict)` for ThreadPoolExecutor."""
        sid, ra0, dec0 = idx_row
        res = _vizier_cone_single(source, ra0, dec0, radius_arcsec, out_cols)
        return sid, res

    tasks = [(int(r["source_id"]), float(r[ra_col]), float(r[dec_col])) for _, r in df.iterrows()]
    done_cnt = 0
    with ThreadPoolExecutor(max_workers=max_workers) as pool:
        futs = [pool.submit(_work, t) for t in tasks]
        for fut in as_completed(futs):
            sid, res = fut.result()
            results[sid] = res
            done_cnt += 1
            if done_cnt % 100 == 0 or done_cnt == len(tasks):
                n_m = sum(1 for v in results.values() if v.get("_matched"))
                n_err = sum(1 for v in results.values() if not v.get("_ok"))
                print(f"    {label}: {done_cnt}/{len(tasks)} (matched={n_m}, errors={n_err})")

    out_rows = []
    for _, r in df.iterrows():
        sid = int(r["source_id"])
        rec = results[sid]
        row_out: dict[str, Any] = {
            "source_id": sid,
            f"{prefix}matched": bool(rec.get("_matched", False)),
            "_ok": bool(rec.get("_ok", False)),
        }
        for k, v in rec.items():
            if not k.startswith("_") or k == "_r":
                clean_k = k.lstrip("_").lower().replace("-", "_")
                row_out[f"{prefix}{clean_k}"] = v
        out_rows.append(row_out)

    out_df = pd.DataFrame(out_rows)
    out_df.to_csv(out_path, index=False)
    n_err = int((~out_df["_ok"]).sum())
    n_match = int(out_df[f"{prefix}matched"].sum())
    print(f"  Saved {label}: matched={n_match}/{len(out_df)}, errors={n_err} -> {out_path.name}")
    return out_df


def main() -> None:
    """Run Phase 1 end-to-end: fetch Gaia sample, close neighbors, VSX, Chen+2020, and write JSON summary."""
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    REP_DIR.mkdir(parents=True, exist_ok=True)

    df = fetch_gaia_eb_sample()
    nb = fetch_gaia_neighbors(df)

    print("[3/4] Cross-matching AAVSO VSX (B/vsx/vsx, J2000, r=5\")...")
    vsx = fetch_vizier_xmatch(
        df, VSX_CSV, "AAVSO VSX", "B/vsx/vsx",
        "ra_j2000", "dec_j2000", 5.0,
        "Name,Type,Period,max,min,_r", "vsx_", max_workers=4,
    )

    print("[4/4] Cross-matching Chen et al. (2020) ZTF Periodic Variables (J/ApJS/249/18/table2, J2020, r=3\")...")
    chen = fetch_vizier_xmatch(
        df, CHEN20_CSV, "Chen+2020 ZTF", "J/ApJS/249/18/table2",
        "ra_j2020", "dec_j2020", 3.0,
        "ID,Type,Per,Per-g,Per-r,gAmp,rAmp,Ng,Nr,_r", "chen_", max_workers=4,
    )

    # Combine quick Phase 1 diagnostics
    m = df.merge(nb, on="source_id", how="left").merge(
        vsx.drop(columns=["_ok"]), on="source_id", how="left"
    ).merge(
        chen.drop(columns=["_ok"]), on="source_id", how="left"
    )
    m["vsx_period_d"] = pd.to_numeric(m.get("vsx_period"), errors="coerce")
    m["chen_per_d"] = pd.to_numeric(m.get("chen_per"), errors="coerce")

    vsx_with_p = m[m["vsx_matched"] & m["vsx_period_d"].notna()].copy()
    vsx_rel = [compare_periods(float(pg), float(pv)) for pg, pv in zip(vsx_with_p["gaia_period_d"], vsx_with_p["vsx_period_d"])]
    vsx_rel_counts = pd.Series(vsx_rel).value_counts().to_dict() if vsx_rel else {}

    chen_with_p = m[m["chen_matched"] & m["chen_per_d"].notna()].copy()
    chen_rel = [compare_periods(float(pg), float(pc)) for pg, pc in zip(chen_with_p["gaia_period_d"], chen_with_p["chen_per_d"])]
    chen_rel_counts = pd.Series(chen_rel).value_counts().to_dict() if chen_rel else {}

    # Holl+23 scan-angle flags
    sp_ipd = m["spearman_corr_ipd_g_fov"].abs() >= 0.5
    sp_ampl = m["scan_angle_model_ampl_sig_g_fov"] >= 5.0
    in_holl = m["spearman_corr_ipd_g_fov"].notna() | m["scan_angle_model_ampl_sig_g_fov"].notna()

    summary = {
        "n_total": int(len(m)),
        "n_d_le_100pc": int((m["dist_pc"] <= 100.0).sum()),
        "n_d_100_150pc": int(((m["dist_pc"] > 100.0) & (m["dist_pc"] <= 150.0)).sum()),
        "n_d_150_200pc": int((m["dist_pc"] > 150.0).sum()),
        "n_gal_plane_abs_b_lt_15": int((m["b"].abs() < 15.0).sum()),
        "n_ruwe_ge_1_4": int((m["ruwe"] >= 1.4).sum()),
        "n_ipd_multi_ge_10": int((m["ipd_frac_multi_peak"] >= 10).sum()),
        "n_holl23_entry": int(in_holl.sum()),
        "n_holl23_flag_ipd_or_ampl": int((sp_ipd | sp_ampl).sum()),
        "n_gaia_nb_2arcsec": int((m["n_gaia_nb_2arcsec"] > 0).sum()),
        "n_gaia_nb_3arcsec": int((m["n_gaia_nb_3arcsec"] > 0).sum()),
        "n_gaia_nb_6arcsec": int((m["n_gaia_nb_6arcsec"] > 0).sum()),
        "n_vsx_matched": int(m["vsx_matched"].sum()),
        "n_vsx_with_period": int(len(vsx_with_p)),
        "vsx_period_vs_gaia": vsx_rel_counts,
        "vsx_types_top10": m.loc[m["vsx_matched"], "vsx_type"].astype(str).str.strip().value_counts().head(10).to_dict() if "vsx_type" in m.columns else {},
        "vsx_errors": int((~vsx["_ok"]).sum()),
        "n_chen20_matched": int(m["chen_matched"].sum()),
        "n_chen20_with_period": int(len(chen_with_p)),
        "chen20_period_vs_gaia": chen_rel_counts,
        "chen20_types": m.loc[m["chen_matched"], "chen_type"].astype(str).str.strip().value_counts().to_dict() if "chen_type" in m.columns else {},
        "chen20_errors": int((~chen["_ok"]).sum()),
        "n_not_in_vsx_nor_chen20": int((~m["vsx_matched"] & ~m["chen_matched"]).sum()),
    }
    SUMMARY_JSON.write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    print("\n=== COLOR #3 PHASE 1 SUMMARY ===")
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
