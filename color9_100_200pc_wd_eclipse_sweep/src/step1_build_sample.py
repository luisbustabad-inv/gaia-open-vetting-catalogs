"""Step 1 (Color #9): Fetch all ~42,231 ZTF-visible Gaia DR3 WDs in the 100-200 pc shell.

Strictly disjoint from Color #8 (0-100 pc, parallax >= 10.0 mas) by requiring
``5.0 <= parallax < 10.0`` mas. Queries ESA Gaia DR3 TAP in 4 cached declination slices
with 6 retries and exponential backoff, then writes:
- ``color9_100_200pc_wd_eclipse_sweep/data/processed/wd_100_200pc_sample.csv``
"""

from __future__ import annotations

import argparse
import io
from pathlib import Path
import sys
import time

import numpy as np
import pandas as pd
import requests

C9_DIR = Path(__file__).resolve().parents[1]
REPO_ROOT = C9_DIR.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from color9_100_200pc_wd_eclipse_sweep.src.wd200_math import (
    GAIA_DR3_EPOCH_MJD,
    J2000_EPOCH_MJD,
    propagate_ra_dec,
)

RAW_DIR = C9_DIR / "data" / "raw"
PROC_DIR = C9_DIR / "data" / "processed"
OUT_CSV = PROC_DIR / "wd_100_200pc_sample.csv"
ESA_GAIA_TAP_URL = "https://gea.esac.esa.int/tap-server/tap/sync"

DEC_SLICES = [
    ("s0a_m28_m21", -28.0, -21.0),
    ("s0b_m21_m14", -21.0, -14.0),
    ("s0c_m14_m07", -14.0, -7.0),
    ("s0d_m07_00", -7.0, 0.0),
    ("s1_00_20", 0.0, 20.0),
    ("s2a_20_26", 20.0, 26.0),
    ("s2b_26_32", 26.0, 32.0),
    ("s2c_32_38", 32.0, 38.0),
    ("s2d_38_45", 38.0, 45.0),
    ("s3_45_90", 45.0, 90.0),
]


def _query_slice_count(dec_lo: float, dec_hi: float) -> int:
    """Query exact row count for one declination slice to guard against silent TAP truncation."""
    adql = f"""
    SELECT COUNT(*) AS n
    FROM gaiadr3.gaia_source
    WHERE parallax >= 5.0 AND parallax < 10.0
      AND parallax_over_error >= 10.0
      AND phot_bp_mean_flux_over_error >= 10.0
      AND phot_rp_mean_flux_over_error >= 10.0
      AND dec > {dec_lo} AND dec <= {dec_hi}
      AND phot_g_mean_mag BETWEEN 13.0 AND 20.5
      AND bp_rp BETWEEN -0.6 AND 2.0
      AND (phot_g_mean_mag + 5.0 * LOG10(parallax) - 10.0) > (3.5 * bp_rp + 9.0)
    """.strip()
    last_err: Exception | None = None
    for attempt in range(1, 7):
        try:
            r = requests.post(
                ESA_GAIA_TAP_URL,
                data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
                timeout=120,
            )
            r.raise_for_status()
            if r.text.lstrip().startswith("<") or not r.text.strip():
                raise RuntimeError(f"TAP XML/empty response: {r.text[:200]}")
            return int(r.text.strip().splitlines()[-1])
        except Exception as exc:
            last_err = exc
            if attempt < 6:
                time.sleep(min(5 * (2 ** (attempt - 1)), 45))
    raise RuntimeError(f"Failed COUNT(*) for ({dec_lo}, {dec_hi}]: {last_err}") from last_err


def _fetch_slice(tag: str, dec_lo: float, dec_hi: float, force: bool = False) -> pd.DataFrame:
    """Download one declination slice from ESA Gaia DR3 TAP and verify exact COUNT(*)."""
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    cache_p = RAW_DIR / f"gaia_slice_{tag}.csv"
    if cache_p.exists() and not force:
        df = pd.read_csv(cache_p, dtype={"source_id": "Int64"})
        # Reuse verified existing slices without redundant wait; check if suspiciously truncated (8193).
        if len(df) != 8193:
            print(f"  Using cached {tag}: {len(df)} rows", flush=True)
            return df

    expected_n = _query_slice_count(dec_lo, dec_hi)
    adql = f"""
    SELECT source_id, ra, dec, l, b,
           parallax, parallax_error, parallax_over_error,
           pmra, pmra_error, pmdec, pmdec_error,
           ruwe, astrometric_excess_noise, ipd_frac_multi_peak, non_single_star,
           phot_g_mean_mag, phot_g_mean_flux_over_error,
           phot_bp_mean_mag, phot_bp_mean_flux_over_error,
           phot_rp_mean_mag, phot_rp_mean_flux_over_error,
           bp_rp, phot_bp_rp_excess_factor
    FROM gaiadr3.gaia_source
    WHERE parallax >= 5.0 AND parallax < 10.0
      AND parallax_over_error >= 10.0
      AND phot_bp_mean_flux_over_error >= 10.0
      AND phot_rp_mean_flux_over_error >= 10.0
      AND dec > {dec_lo} AND dec <= {dec_hi}
      AND phot_g_mean_mag BETWEEN 13.0 AND 20.5
      AND bp_rp BETWEEN -0.6 AND 2.0
      AND (phot_g_mean_mag + 5.0 * LOG10(parallax) - 10.0) > (3.5 * bp_rp + 9.0)
    """.strip()

    print(f"  Querying ESA Gaia DR3 TAP slice {tag} ({dec_lo} < dec <= {dec_hi}, expect {expected_n})...", flush=True)
    last_err: Exception | None = None
    for attempt in range(1, 7):
        try:
            r = requests.post(
                ESA_GAIA_TAP_URL,
                data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
                timeout=240,
            )
            r.raise_for_status()
            txt = r.text
            if txt.lstrip().startswith("<") or not txt.strip():
                raise RuntimeError(f"TAP XML/empty response: {txt[:250]}")
            df = pd.read_csv(io.StringIO(txt), dtype={"source_id": "Int64"})
            if len(df) != expected_n:
                raise RuntimeError(f"Silent TAP truncation: got {len(df)} != expected {expected_n}")
            tmp = cache_p.with_suffix(".tmp")
            tmp.write_text(txt, encoding="utf-8")
            tmp.replace(cache_p)
            print(f"    Saved {tag}: {len(df)} rows (exact COUNT(*) verified!)", flush=True)
            return df
        except Exception as exc:
            last_err = exc
            if attempt < 6:
                wait_s = min(5 * (2 ** (attempt - 1)), 60)
                print(f"    Attempt {attempt}/6 failed ({type(exc).__name__}: {exc}); retrying in {wait_s}s...", flush=True)
                time.sleep(wait_s)
    raise RuntimeError(f"Failed fetching slice {tag} after 6 attempts: {last_err}") from last_err


def main() -> None:
    """Fetch all 4 slices, enforce strict disjointness from Color #8, and save sample CSV."""
    parser = argparse.ArgumentParser(description="Build Color #9 100-200 pc Gaia DR3 WD sample.")
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()

    PROC_DIR.mkdir(parents=True, exist_ok=True)
    parts = [_fetch_slice(tag, lo, hi, force=args.force) for tag, lo, hi in DEC_SLICES]
    df = pd.concat(parts, ignore_index=True).drop_duplicates(subset=["source_id"]).sort_values("source_id").reset_index(drop=True)
    assert bool((df["parallax"] < 10.0).all()), "Found parallax >= 10.0 overlap with Color #8!"
    assert bool((df["parallax"] >= 5.0).all()), "Found parallax < 5.0 outside 200 pc shell!"

    ra2000, dec2000 = propagate_ra_dec(df["ra"], df["dec"], df["pmra"], df["pmdec"], GAIA_DR3_EPOCH_MJD, J2000_EPOCH_MJD)
    df["ra_j2000"] = ra2000
    df["dec_j2000"] = dec2000
    df["dist_pc"] = 1000.0 / df["parallax"]
    df["M_G"] = df["phot_g_mean_mag"] + 5.0 * np.log10(df["parallax"]) - 10.0
    df["pm_tot_mas_yr"] = np.hypot(df["pmra"].fillna(0.0), df["pmdec"].fillna(0.0))

    df.to_csv(OUT_CSV, index=False)
    print(f"Saved Color #9 100-200 pc sample: {len(df):,} WDs -> {OUT_CSV}", flush=True)
    print(f"  G median={df['phot_g_mean_mag'].median():.2f}, d median={df['dist_pc'].median():.1f} pc, 0 overlap with Color #8", flush=True)


if __name__ == "__main__":
    main()
