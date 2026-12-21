"""Step 6 (Phase 2): Parallel Lomb-Scargle + BLS + variability sweep across all 165 ZTF target pieces."""

from __future__ import annotations

import json
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ztf_analysis as za

PROJECT_ROOT = Path(__file__).resolve().parents[1]
RAW_ZTF_DIR = PROJECT_ROOT / "data" / "raw" / "ztf_lc"
PROC_DIR = PROJECT_ROOT / "data" / "processed"

XMATCH_CSV = PROC_DIR / "valley_gold_crossmatched.csv"
MANIFEST_CSV = PROC_DIR / "ztf_download_manifest.csv"
METRICS_CSV = PROC_DIR / "phase2_ztf_metrics.csv"
CANDIDATES_CSV = PROC_DIR / "phase2_strong_candidates.csv"
CUTFLOW_JSON = PROC_DIR / "phase2_cutflow.json"


def analyze_single_target(source_id: int) -> dict[str, object]:
    """Load cached ZTF CSV for one target and compute all variability, LS, and BLS metrics."""
    lc_path = RAW_ZTF_DIR / f"{source_id}.csv"
    if not lc_path.exists():
        return {"source_id": source_id, "lc_file_missing": True, "n_all_clean": 0, "n_zg": 0, "n_zr": 0, "n_comb": 0}

    df_raw = pd.read_csv(lc_path)
    cleaned = za.clean_and_align_ztf(df_raw)
    all_c = cleaned["all_clean"]
    zg = cleaned["zg"]
    zr = cleaned["zr"]
    comb = cleaned["combined"]

    row: dict[str, object] = {
        "source_id": source_id,
        "lc_file_missing": False,
        "n_all_clean": int(len(all_c)),
        "n_zg": int(len(zg)),
        "n_zr": int(len(zr)),
        "n_comb": int(len(comb)),
        "analyzed_ge_30": int(len(comb)) >= 30,
    }

    if len(comb) < 30:
        return row

    # Variability stats on zg, zr, and combined
    for label, sub, y_col in [
        ("zg", zg, "mag"),
        ("zr", zr, "mag"),
        ("comb", comb, "y_rel"),
    ]:
        st = za.compute_variability_stats(
            sub["hjd"].to_numpy(dtype=np.float64),
            sub[y_col].to_numpy(dtype=np.float64),
            sub["magerr"].to_numpy(dtype=np.float64),
        )
        for k, v in st.items():
            row[f"{k}_{label}"] = v

    # Lomb-Scargle on zg, zr, and combined
    for label, sub, y_col in [
        ("zg", zg, "mag"),
        ("zr", zr, "mag"),
        ("comb", comb, "y_rel"),
    ]:
        ls = za.run_lomb_scargle(
            sub["hjd"].to_numpy(dtype=np.float64),
            sub[y_col].to_numpy(dtype=np.float64),
            sub["magerr"].to_numpy(dtype=np.float64),
        )
        for k, v in ls.items():
            row[f"{k}_{label}"] = v

    # Two-regime BLS on combined aligned relative magnitudes
    bls = za.run_bls_eclipses(
        comb["hjd"].to_numpy(dtype=np.float64),
        comb["y_rel"].to_numpy(dtype=np.float64),
        comb["magerr"].to_numpy(dtype=np.float64),
    )
    row.update(bls)
    return row


def main() -> None:
    """Run parallel Lomb-Scargle and BLS period searches across all downloaded ZTF targets."""
    df_man = pd.read_csv(MANIFEST_CSV)
    df_gaia = pd.read_csv(XMATCH_CSV)
    source_ids = df_man["source_id"].astype(int).tolist()
    print(f"Running parallel LS + BLS period search across {len(source_ids)} target pieces...")

    results = []
    with ProcessPoolExecutor(max_workers=12) as ex:
        fut_map = {ex.submit(analyze_single_target, sid): sid for sid in source_ids}
        for i, fut in enumerate(as_completed(fut_map), 1):
            results.append(fut.result())
            if i % 25 == 0 or i == len(source_ids):
                print(f"  Analyzed {i}/{len(source_ids)}", flush=True)

    df_res = pd.DataFrame(results).sort_values("source_id").reset_index(drop=True)

    # Merge essential Gaia metadata
    gaia_cols = [
        "source_id",
        "ra",
        "dec",
        "ra_j2000",
        "dec_j2000",
        "phot_g_mean_mag",
        "bp_rp",
        "M_G",
        "sigma_M_G",
        "c_star_ratio",
        "ruwe",
        "v_tan_kms",
        "phot_variable_flag",
        "in_gaia_vari_summary",
        "in_gaia_nss_two_body",
        "nss_solution_type",
        "period",
        "high_priority_phase2",
        "catalog_status",
        "gf21_wdjname",
        "gf21_pwd",
        "rk_cb_name",
    ]
    df_full = df_res.merge(df_gaia[gaia_cols], on="source_id", how="left")

    # Audit epoch distribution (no silent drops)
    n_zero = int((df_full["n_comb"] == 0).sum())
    n_1_29 = int(((df_full["n_comb"] >= 1) & (df_full["n_comb"] < 30)).sum())
    n_ge_30 = int((df_full["n_comb"] >= 30).sum())

    # Selection classes (defined strictly on analyzed_ge_30 == True)
    ge30 = df_full["analyzed_ge_30"].fillna(False).astype(bool)

    class_a = (
        ge30
        & (df_full["ls_nonalias_fap_comb"] < 1e-6)
        & (df_full["ls_amp_ptp_comb"] >= 0.05)
        & (
            (df_full["ls_nonalias_fap_zg"] < 1e-3)
            | (df_full["ls_nonalias_fap_zr"] < 1e-3)
            | ((df_full["mad_snr_zg"] >= 1.5) & (df_full["mad_snr_zr"] >= 1.5))
        )
    )
    class_b = (
        ge30
        & (df_full["bls_sde"] >= 7.0)
        & (df_full["bls_depth_snr"] >= 6.0)
        & (df_full["bls_n_in_transit"] >= 6)
    )
    class_c = ge30 & (
        ((df_full["n_faint_5sig_comb"] >= 5) & (df_full["max_fade_mag_comb"] >= 0.40))
        | (df_full["max_bright_mag_comb"] >= 0.50)
        | ((df_full["chi2_red_comb"] >= 5.0) & (df_full["mad_snr_comb"] >= 2.5))
    )

    df_full["class_A_periodic_ls"] = class_a
    df_full["class_B_eclipsing_bls"] = class_b
    df_full["class_C_eruptive_or_fades"] = class_c
    df_full["is_strong_candidate"] = class_a | class_b | class_c

    df_full.to_csv(METRICS_CSV, index=False)
    strong = df_full.loc[df_full["is_strong_candidate"]].copy().reset_index(drop=True)
    strong.to_csv(CANDIDATES_CSV, index=False)

    cutflow = {
        "total_phase2_targets": int(len(df_full)),
        "epochs_0": n_zero,
        "epochs_1_to_29": n_1_29,
        "epochs_ge_30_analyzed": n_ge_30,
        "class_A_periodic_ls": int(class_a.sum()),
        "class_B_eclipsing_bls": int(class_b.sum()),
        "class_C_eruptive_or_fades": int(class_c.sum()),
        "total_strong_candidates_union": int(len(strong)),
        "strong_of_which_high_priority_phase2": int(strong["high_priority_phase2"].sum()) if not strong.empty else 0,
    }
    with open(CUTFLOW_JSON, "w", encoding="utf-8") as f:
        json.dump(cutflow, f, indent=2)

    print("Phase 2 cut-flow summary:")
    print(json.dumps(cutflow, indent=2))


if __name__ == "__main__":
    main()
