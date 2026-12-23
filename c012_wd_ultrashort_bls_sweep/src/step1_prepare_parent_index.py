"""Step 1 (Color #12): Build the local parent index merging Colors #8 and #9 cached WDs.

Reads ``color8_100pc_wd_master.csv`` and ``color9_100_200pc_wd_master.csv`` strictly preserving
19-digit Gaia DR3 ``source_id`` values as ``int64``, verifies each cached ZTF DR CSV path on
disk, keeps every star with ``>= 60`` cached epochs, and records prior ``c008``/``c009`` bucket,
halo, and VSX metadata so Step 2 can quantify brand-new rescues from ``QUIET`` WDs.

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import json
from pathlib import Path
import sys
from typing import Any

import numpy as np
import pandas as pd

C12_DIR = Path(__file__).resolve().parents[1]
REPO_ROOT = C12_DIR.parent
for _p in (REPO_ROOT, C12_DIR):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

try:
    from c012_wd_ultrashort_bls_sweep.src.wd_bls_math import parse_source_id_series
except ImportError:
    from src.wd_bls_math import parse_source_id_series

PROC_DIR = C12_DIR / "data" / "processed"
C8_MASTER = REPO_ROOT / "c008_100pc_wd_eclipse_sweep" / "data" / "processed" / "color8_100pc_wd_master.csv"
C8_SAMPLE = REPO_ROOT / "c008_100pc_wd_eclipse_sweep" / "data" / "processed" / "wd_100pc_sample_11391.csv"
C8_ZTF_DIR = REPO_ROOT / "c008_100pc_wd_eclipse_sweep" / "data" / "raw" / "ztf"
C9_MASTER = REPO_ROOT / "c009_100_200pc_wd_eclipse_sweep" / "data" / "processed" / "color9_100_200pc_wd_master.csv"
C9_SAMPLE = REPO_ROOT / "c009_100_200pc_wd_eclipse_sweep" / "data" / "processed" / "wd_100_200pc_sample.csv"
C9_ZTF_DIR = REPO_ROOT / "c009_100_200pc_wd_eclipse_sweep" / "data" / "raw" / "ztf"


def _load_one_master(path: Path, ztf_dir: Path, survey_tag: str, n_col: str) -> pd.DataFrame:
    """Load one Color #8/#9 master CSV keeping ``source_id`` exact and mapping local CSV paths."""
    df = pd.read_csv(path, dtype={"source_id": str}, low_memory=False)
    df["source_id"] = parse_source_id_series(df["source_id"])
    df = df[df["source_id"] > 0].drop_duplicates(subset=["source_id"]).reset_index(drop=True)

    sids = df["source_id"].tolist()
    paths: list[str] = []
    exists_flags: list[bool] = []
    for sid in sids:
        p = ztf_dir / f"{int(sid)}.csv"
        paths.append(str(p))
        exists_flags.append(p.exists())

    def _get(col: str, default: Any = np.nan) -> pd.Series:
        """Return column series if present or a constant fallback series."""
        return df[col] if col in df.columns else pd.Series([default] * len(df))

    out = pd.DataFrame(
        {
            "source_id": df["source_id"],
            "origin_color": survey_tag,
            "ra": pd.to_numeric(_get("ra"), errors="coerce"),
            "dec": pd.to_numeric(_get("dec"), errors="coerce"),
            "dist_pc": pd.to_numeric(_get("dist_pc"), errors="coerce"),
            "phot_g_mean_mag": pd.to_numeric(_get("phot_g_mean_mag"), errors="coerce"),
            "bp_rp": pd.to_numeric(_get("bp_rp"), errors="coerce"),
            "abs_mag_g": pd.to_numeric(_get("M_G"), errors="coerce"),
            "ruwe": pd.to_numeric(_get("ruwe"), errors="coerce"),
            "prev_n_ztf": pd.to_numeric(_get(n_col, 0), errors="coerce").fillna(0).astype(np.int64),
            "prev_c89_bucket": _get("final_bucket", "").fillna("").astype(str),
            "prev_halo_reason": _get("halo_reason", "").fillna("").astype(str),
            "prev_vsx_name": _get("vsx_name", "").fillna("").astype(str),
            "prev_vsx_type": _get("vsx_type", "").fillna("").astype(str),
            "prev_vsx_period_d": pd.to_numeric(_get("vsx_period_d"), errors="coerce"),
            "ztf_csv_path": paths,
            "ztf_csv_exists": exists_flags,
        }
    )
    return out


def _load_proper_motions() -> pd.DataFrame:
    """Load exact Gaia DR3 ``pmra, pmdec`` (mas/yr) from Color #8 and #9 sample tables."""
    parts: list[pd.DataFrame] = []
    for path in (C8_SAMPLE, C9_SAMPLE):
        if not path.exists():
            continue
        sdf = pd.read_csv(path, dtype={"source_id": str}, usecols=["source_id", "pmra", "pmdec"], low_memory=False)
        sdf["source_id"] = parse_source_id_series(sdf["source_id"])
        sdf["pmra"] = pd.to_numeric(sdf["pmra"], errors="coerce")
        sdf["pmdec"] = pd.to_numeric(sdf["pmdec"], errors="coerce")
        parts.append(sdf[sdf["source_id"] > 0])
    if not parts:
        return pd.DataFrame(columns=["source_id", "pmra", "pmdec"])
    return pd.concat(parts, ignore_index=True).drop_duplicates(subset=["source_id"]).reset_index(drop=True)


def main() -> None:
    """Build ``c012_parent_index.csv`` and ``phase1_summary.json`` from local Colors #8/#9 caches."""
    PROC_DIR.mkdir(parents=True, exist_ok=True)
    d8 = _load_one_master(C8_MASTER, C8_ZTF_DIR, "c008_100pc", "ztf_n_total")
    d9 = _load_one_master(C9_MASTER, C9_ZTF_DIR, "c009_100_200pc", "oid_n_total")

    combined = pd.concat([d8, d9], ignore_index=True).drop_duplicates(subset=["source_id"]).reset_index(drop=True)
    eligible = combined[(combined["ztf_csv_exists"]) & (combined["prev_n_ztf"] >= 60)].copy().reset_index(drop=True)

    pm_df = _load_proper_motions()
    eligible = eligible.merge(pm_df, on="source_id", how="left")
    n_with_real_pm = int((eligible["pmra"].notna() & eligible["pmdec"].notna()).sum())
    eligible["pmra"] = pd.to_numeric(eligible["pmra"], errors="coerce").fillna(0.0)
    eligible["pmdec"] = pd.to_numeric(eligible["pmdec"], errors="coerce").fillna(0.0)
    pm_tot = np.hypot(eligible["pmra"].to_numpy(dtype=np.float64), eligible["pmdec"].to_numpy(dtype=np.float64))
    n_high_pm_ge_200 = int(np.sum(pm_tot >= 200.0))

    eligible.to_csv(PROC_DIR / "c012_parent_index.csv", index=False)

    n_prev_quiet = int(eligible["prev_c89_bucket"].str.contains("QUIET", case=False, na=False).sum())
    n_with_prev_halo = int((eligible["prev_halo_reason"] != "").sum())
    n_with_prev_vsx = int((eligible["prev_vsx_name"] != "").sum())

    summary = {
        "n_c008_total": int(len(d8)),
        "n_c009_total": int(len(d9)),
        "n_combined_unique": int(len(combined)),
        "n_eligible_ge_60": int(len(eligible)),
        "n_eligible_c008": int((eligible["origin_color"] == "c008_100pc").sum()),
        "n_eligible_c009": int((eligible["origin_color"] == "c009_100_200pc").sum()),
        "n_with_real_pm": n_with_real_pm,
        "n_high_pm_ge_200": n_high_pm_ge_200,
        "n_prev_quiet": n_prev_quiet,
        "n_with_prev_halo_label": n_with_prev_halo,
        "n_with_prev_vsx_name": n_with_prev_vsx,
    }
    (PROC_DIR / "phase1_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print("=== Color #12 Phase 1 Parent Index Summary ===", flush=True)
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
