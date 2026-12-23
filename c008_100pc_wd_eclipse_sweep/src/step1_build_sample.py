"""Step 1 (Color #8): Build the volume-complete 100 pc ZTF-visible Gaia DR3 WD sample.

Selects all Gaia DR3 white dwarfs with:
- ``dec > -28.0 deg`` (ZTF visibility)
- ``13.0 <= G <= 20.5`` (avoiding bright saturation and unmeasured faint tail)
- ``parallax >= 10.0 mas``, ``parallax - 3 * parallax_error >= 10.0``
- ``SNR_plx >= 10``, ``SNR_BP >= 10``, ``SNR_RP >= 10``

Reuses ``c002_wd_ir/data/raw/gaia_100pc_wds.csv`` if present locally for instant
reproducibility, and falls back to ESA Gaia DR3 TAP otherwise (or with ``--force``).
Outputs ``c008_100pc_wd_eclipse_sweep/data/processed/wd_100pc_sample_11391.csv``.
"""

from __future__ import annotations

import argparse
import io
from pathlib import Path
import shutil
import sys

import numpy as np
import pandas as pd
import requests

C8_DIR = Path(__file__).resolve().parents[1]
REPO_ROOT = C8_DIR.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from c008_100pc_wd_eclipse_sweep.src.wd_eclipse_math import (
    GAIA_DR3_EPOCH_MJD,
    J2000_EPOCH_MJD,
    propagate_ra_dec,
)

RAW_DIR = C8_DIR / "data" / "raw"
PROC_DIR = C8_DIR / "data" / "processed"
SHARED_GAIA_100PC = REPO_ROOT / "c002_wd_ir" / "data" / "raw" / "gaia_100pc_wds.csv"
LOCAL_GAIA_100PC = RAW_DIR / "gaia_100pc_wds.csv"
OUT_SAMPLE_CSV = PROC_DIR / "wd_100pc_sample_11391.csv"

ESA_GAIA_TAP_URL = "https://gea.esac.esa.int/tap-server/tap/sync"
GAIA_100PC_ADQL = """
SELECT source_id, ra, dec, l, b,
       parallax, parallax_error, parallax_over_error,
       pmra, pmra_error, pmdec, pmdec_error,
       ruwe, astrometric_excess_noise, ipd_frac_multi_peak, non_single_star,
       phot_g_mean_mag, phot_g_mean_flux_over_error,
       phot_bp_mean_mag, phot_bp_mean_flux_over_error,
       phot_rp_mean_mag, phot_rp_mean_flux_over_error,
       bp_rp, phot_bp_rp_excess_factor, has_xp_continuous
FROM gaiadr3.gaia_source
WHERE parallax >= 10.0
  AND (parallax - 3.0 * parallax_error) >= 10.0
  AND parallax_over_error >= 10.0
  AND phot_bp_mean_flux_over_error >= 10.0
  AND phot_rp_mean_flux_over_error >= 10.0
  AND bp_rp BETWEEN -0.6 AND 2.0
  AND (phot_g_mean_mag + 5.0 * LOG10(parallax) - 10.0) > (3.5 * bp_rp + 9.0)
""".strip()


def _load_or_fetch_parent(force: bool = False) -> pd.DataFrame:
    """Load the cached 100 pc Gaia DR3 WD parent table or query ESA Gaia DR3 TAP."""
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    if LOCAL_GAIA_100PC.exists() and not force:
        return pd.read_csv(LOCAL_GAIA_100PC, dtype={"source_id": "Int64"})
    if SHARED_GAIA_100PC.exists() and not force:
        shutil.copy2(SHARED_GAIA_100PC, LOCAL_GAIA_100PC)
        return pd.read_csv(LOCAL_GAIA_100PC, dtype={"source_id": "Int64"})
    print("Querying ESA Gaia DR3 TAP for the full 100 pc white dwarf parent table...")
    r = requests.post(
        ESA_GAIA_TAP_URL,
        data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": GAIA_100PC_ADQL},
        timeout=180,
    )
    r.raise_for_status()
    if r.text.lstrip().startswith("<"):
        raise RuntimeError(f"Gaia TAP error: {r.text[:350]}")
    LOCAL_GAIA_100PC.write_text(r.text, encoding="utf-8")
    return pd.read_csv(io.StringIO(r.text), dtype={"source_id": "Int64"})


def main() -> None:
    """Filter the 100 pc WD parent catalog to ZTF visibility (dec > -28, 13 <= G <= 20.5)."""
    parser = argparse.ArgumentParser(description="Build Color #8 100 pc ZTF-visible white dwarf sample.")
    parser.add_argument("--force", action="store_true", help="Re-query ESA Gaia DR3 TAP even if cached.")
    args = parser.parse_args()

    PROC_DIR.mkdir(parents=True, exist_ok=True)
    df = _load_or_fetch_parent(force=args.force)
    keep = (df["dec"] > -28.0) & df["phot_g_mean_mag"].between(13.0, 20.5)
    sub = df.loc[keep].copy().sort_values("source_id").reset_index(drop=True)

    ra2000, dec2000 = propagate_ra_dec(
        sub["ra"], sub["dec"], sub["pmra"], sub["pmdec"], GAIA_DR3_EPOCH_MJD, J2000_EPOCH_MJD
    )
    sub["ra_j2000"] = ra2000
    sub["dec_j2000"] = dec2000
    sub["dist_pc"] = 1000.0 / sub["parallax"]
    sub["M_G"] = sub["phot_g_mean_mag"] + 5.0 * np.log10(sub["parallax"]) - 10.0
    sub["pm_tot_mas_yr"] = np.hypot(sub["pmra"].fillna(0.0), sub["pmdec"].fillna(0.0))

    sub.to_csv(OUT_SAMPLE_CSV, index=False)
    print(f"Parent 100 pc WDs: {len(df)}")
    print(f"Saved ZTF-visible sample (dec > -28, 13.0 <= G <= 20.5): {len(sub)} rows -> {OUT_SAMPLE_CSV}")
    print(f"  G median={sub['phot_g_mean_mag'].median():.2f}, d median={sub['dist_pc'].median():.1f} pc")


if __name__ == "__main__":
    main()
