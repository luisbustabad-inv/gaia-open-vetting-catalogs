"""Step 1 (Color #8 v1.1): Build the volume-complete 100 pc ZTF-visible Gaia DR3 WD sample.

Selects all Gaia DR3 white dwarfs from the complete 18-slice c002 v1.1 parent (N = 22,932)
with:
- ``dec > -28.0 deg`` (ZTF visibility)
- ``13.0 <= G <= 20.5`` (avoiding bright saturation and unmeasured faint tail)
unioned with any borderline v1.0 IDs (backed up in ``data/raw/wd_100pc_v1_0_11391_ids.txt``).

Also queries ESA Gaia DR3 TAP for the 3-sigma-relaxed 100 pc boundary shell count
(``parallax >= 10.0 AND (parallax - 3*parallax_error) < 10.0``) for provenance reporting.
Outputs ``wd_100pc_sample_14350.csv`` (plus ``c008_query_provenance.json`` and
``c008_v1_1_sample_changelog.csv``).
"""

from __future__ import annotations

import argparse
import datetime
import hashlib
import io
import json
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
V10_SAMPLE_CSV = PROC_DIR / "wd_100pc_sample_11391.csv"
V10_IDS_TXT = RAW_DIR / "wd_100pc_v1_0_11391_ids.txt"
C12_PARENT_CSV = REPO_ROOT / "c012_wd_ultrashort_bls_sweep" / "data" / "processed" / "c012_parent_index.csv"
OUT_SAMPLE_CSV = PROC_DIR / "wd_100pc_sample_14350.csv"
PROV_JSON = PROC_DIR / "c008_query_provenance.json"
CHANGELOG_CSV = PROC_DIR / "c008_v1_1_sample_changelog.csv"

ESA_GAIA_TAP_URL = "https://gea.esac.esa.int/tap-server/tap/sync"
BOUNDARY_SHELL_ADQL = """
SELECT COUNT(*) AS n
FROM gaiadr3.gaia_source
WHERE parallax >= 10.0
  AND (parallax - 3.0 * parallax_error) < 10.0
  AND parallax_over_error >= 10.0
  AND phot_bp_mean_flux_over_error >= 10.0
  AND phot_rp_mean_flux_over_error >= 10.0
  AND bp_rp BETWEEN -0.8 AND 2.5
  AND (phot_g_mean_mag + 5.0 * LOG10(parallax) - 10.0) > (6.0 + 5.0 * bp_rp)
  AND dec > -28.0
  AND phot_g_mean_mag BETWEEN 13.0 AND 20.5
""".strip()


def _query_boundary_shell_count() -> int | None:
    """Query ESA Gaia DR3 TAP for the 3-sigma-relaxed 100 pc boundary shell count."""
    for att in range(1, 5):
        try:
            r = requests.post(
                ESA_GAIA_TAP_URL,
                data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": BOUNDARY_SHELL_ADQL},
                timeout=90,
            )
            if r.status_code == 200 and not r.text.lstrip().startswith("<") and r.text.strip():
                return int(pd.read_csv(io.StringIO(r.text)).iloc[0, 0])
        except Exception:
            pass
    return None


def main() -> None:
    """Build the complete v1.1 N=14,350 ZTF-visible 100 pc Gaia DR3 WD sample."""
    parser = argparse.ArgumentParser(description="Build Color #8 v1.1 100 pc ZTF-visible WD sample.")
    parser.add_argument("--force", action="store_true", help="Refresh local copy from c002 v1.1 parent.")
    args = parser.parse_args()

    RAW_DIR.mkdir(parents=True, exist_ok=True)
    PROC_DIR.mkdir(parents=True, exist_ok=True)

    # Back up v1.0 11,391 IDs once if not yet backed up
    if not V10_IDS_TXT.exists() and V10_SAMPLE_CSV.exists():
        v10_df_bak = pd.read_csv(V10_SAMPLE_CSV, dtype={"source_id": str})
        V10_IDS_TXT.write_text("\n".join(sorted(v10_df_bak["source_id"].str.strip().tolist())) + "\n", encoding="utf-8")
    v10_ids = {l.strip() for l in V10_IDS_TXT.read_text(encoding="utf-8").splitlines() if l.strip()} if V10_IDS_TXT.exists() else set()

    c12_ids: set[str] = set()
    if C12_PARENT_CSV.exists():
        c12_ids = set(pd.read_csv(C12_PARENT_CSV, dtype={"source_id": str})["source_id"].str.strip().tolist())

    # Sync local parent from c002 v1.1 22,932-WD table
    if SHARED_GAIA_100PC.exists() and (args.force or not LOCAL_GAIA_100PC.exists() or len(pd.read_csv(LOCAL_GAIA_100PC, usecols=["source_id"])) < 22000):
        shutil.copy2(SHARED_GAIA_100PC, LOCAL_GAIA_100PC)
    df = pd.read_csv(LOCAL_GAIA_100PC, dtype={"source_id": str})
    df["source_id"] = df["source_id"].str.strip()

    strict_mask = (df["dec"] > -28.0) & df["phot_g_mean_mag"].between(13.0, 20.5)
    sub = df.loc[strict_mask].copy()
    sub["passes_strict_c008_cut"] = True

    # Union any borderline v1.0 WDs absent from strict cut (0 expected for exact c002 v1.1 subset)
    borderline_ids = v10_ids - set(sub["source_id"].tolist())
    if borderline_ids and V10_SAMPLE_CSV.exists():
        v10_df = pd.read_csv(V10_SAMPLE_CSV, dtype={"source_id": str})
        v10_df["source_id"] = v10_df["source_id"].str.strip()
        extra = v10_df[v10_df["source_id"].isin(borderline_ids)].copy()
        extra["passes_strict_c008_cut"] = False
        sub = pd.concat([sub, extra], ignore_index=True)

    sub = sub.drop_duplicates(subset=["source_id"], keep="first").sort_values("source_id").reset_index(drop=True)
    sub["in_v1_0_11391"] = sub["source_id"].isin(v10_ids)
    sub["in_c012_c015_48k"] = sub["source_id"].isin(c12_ids)

    ra2000, dec2000 = propagate_ra_dec(
        sub["ra"], sub["dec"], sub["pmra"], sub["pmdec"], GAIA_DR3_EPOCH_MJD, J2000_EPOCH_MJD
    )
    sub["ra_j2000"] = ra2000
    sub["dec_j2000"] = dec2000
    sub["dist_pc"] = 1000.0 / sub["parallax"]
    sub["M_G"] = sub["phot_g_mean_mag"] + 5.0 * np.log10(sub["parallax"]) - 10.0
    sub["pm_tot_mas_yr"] = np.hypot(sub["pmra"].fillna(0.0), sub["pmdec"].fillna(0.0))

    sub.to_csv(OUT_SAMPLE_CSV, index=False)

    # Changelog CSV
    ch_cols = ["source_id", "ra", "dec", "phot_g_mean_mag", "bp_rp", "dist_pc", "M_G", "in_v1_0_11391", "passes_strict_c008_cut", "in_c012_c015_48k"]
    ch_df = sub[ch_cols].copy()
    ch_df["change_status"] = np.where(ch_df["in_v1_0_11391"], "RETAINED_FROM_V1_0", "ADDED_IN_V1_1")
    ch_df.to_csv(CHANGELOG_CSV, index=False)

    ids_sorted = sorted(sub["source_id"].tolist())
    sha_ids = hashlib.sha256(("\n".join(ids_sorted) + "\n").encode("utf-8")).hexdigest()
    shell_n = _query_boundary_shell_count()

    prov = {
        "catalog": "c008_100pc_wd_eclipse_sweep_v1.1",
        "utc_timestamp": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "parent_100pc_wds": int(len(df)),
        "strict_c008_cut_n": int(strict_mask.sum()),
        "v1_0_11391_retained": int(sub["in_v1_0_11391"].sum()),
        "v1_0_borderline_unioned": int(len(borderline_ids)),
        "v1_1_added_n": int((~sub["in_v1_0_11391"]).sum()),
        "total_v1_1_sample": int(len(sub)),
        "in_c012_c015_48k_n": int(sub["in_c012_c015_48k"].sum()),
        "boundary_shell_3sigma_relaxed_n": shell_n,
        "source_ids_sha256": sha_ids,
        "boundary_shell_adql": BOUNDARY_SHELL_ADQL,
    }
    PROV_JSON.write_text(json.dumps(prov, indent=2), encoding="utf-8")

    print(f"Parent 100 pc WDs (c002 v1.1): {len(df)}")
    print(f"Saved v1.1 ZTF-visible sample: {len(sub)} rows -> {OUT_SAMPLE_CSV}")
    print(f"  v1.0 retained: {prov['v1_0_11391_retained']}, added in v1.1: {prov['v1_1_added_n']}, in c012-c015 48k: {prov['in_c012_c015_48k_n']}")
    print(f"  3-sigma relaxed 100 pc boundary shell count (ESA): {shell_n}")


if __name__ == "__main__":
    main()
