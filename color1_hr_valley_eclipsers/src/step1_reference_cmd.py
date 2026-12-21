"""Step 1: Query clean local Gaia DR3 reference samples (MS <= 50 pc, WD <= 100 pc)
and empirically construct the valley boundaries in the (G_BP - G_RP, M_G) CMD.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astroquery.gaia import Gaia

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gaia_math as gm

PROJECT_ROOT = Path(__file__).resolve().parents[1]
RAW_DIR = PROJECT_ROOT / "data" / "raw"
PROC_DIR = PROJECT_ROOT / "data" / "processed"
FIG_DIR = PROJECT_ROOT / "figures"

REF_MS_PATH = RAW_DIR / "gaia_ref_50pc.csv"
REF_WD_PATH = RAW_DIR / "gaia_ref_wd_100pc.csv"
BOUNDARIES_PATH = PROC_DIR / "valley_boundaries.json"
FIG_PATH = FIG_DIR / "01_reference_cmd_valley.png"

COMMON_COLS = """
    source_id, ra, dec, l, b,
    parallax, parallax_error, parallax_over_error,
    phot_g_mean_mag, phot_g_mean_flux_over_error,
    phot_bp_mean_mag, phot_bp_mean_flux_over_error,
    phot_rp_mean_mag, phot_rp_mean_flux_over_error,
    bp_rp, phot_bp_rp_excess_factor,
    phot_bp_n_obs, phot_bp_n_blended_transits,
    phot_rp_n_obs, phot_rp_n_blended_transits,
    ruwe, ipd_frac_multi_peak, visibility_periods_used, astrometric_params_solved
"""


def run_gaia_async(
    adql: str, out_csv: Path, force: bool = False, max_retries: int = 4
) -> tuple[pd.DataFrame, dict]:
    """Execute an async Gaia DR3 TAP query with ROW_LIMIT = -1, caching raw CSV and retrying transient HTTP errors."""
    if out_csv.exists() and not force:
        df = pd.read_csv(out_csv)
        meta = {"cached": True, "rows": int(len(df)), "phase": "CACHED"}
        return df, meta

    Gaia.MAIN_GAIA_TABLE = "gaiadr3.gaia_source"
    Gaia.ROW_LIMIT = -1
    last_err: Exception | None = None
    for attempt in range(1, max_retries + 1):
        try:
            job = Gaia.launch_job_async(adql, dump_to_file=False)
            phase = str(job.get_phase())
            if phase != "COMPLETED":
                raise RuntimeError(f"Gaia async job {job.jobid} did not complete cleanly: phase={phase}")
            table = job.get_results()
            df = table.to_pandas()
            if len(df) in (2000, 50000):
                raise RuntimeError(
                    f"Returned exactly {len(df)} rows; refusing to proceed without confirming no silent truncation."
                )
            out_csv.parent.mkdir(parents=True, exist_ok=True)
            df.to_csv(out_csv, index=False)
            meta = {
                "cached": False,
                "jobid": str(job.jobid),
                "phase": phase,
                "rows": int(len(df)),
            }
            return df, meta
        except Exception as exc:
            last_err = exc
            if attempt < max_retries:
                wait_s = 5 * (2 ** (attempt - 1))
                print(f"Gaia TAP attempt {attempt}/{max_retries} failed ({exc}); retrying in {wait_s}s...")
                time.sleep(wait_s)
    raise RuntimeError(f"Gaia TAP query failed after {max_retries} attempts: {last_err}") from last_err


def clean_reference_photometry(df: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    """Apply Riello et al. (2021) C* and blend fraction cleaning to a Gaia sample."""
    n_raw = int(len(df))
    out = df.copy()

    out["c_star"] = gm.corrected_excess_factor(out["phot_bp_rp_excess_factor"], out["bp_rp"])
    out["sigma_c_star"] = gm.sigma_c_star(out["phot_g_mean_mag"])

    with np.errstate(divide="ignore", invalid="ignore"):
        out["bp_blend_frac"] = np.where(
            out["phot_bp_n_obs"] > 0,
            out["phot_bp_n_blended_transits"] / out["phot_bp_n_obs"],
            np.nan,
        )
        out["rp_blend_frac"] = np.where(
            out["phot_rp_n_obs"] > 0,
            out["phot_rp_n_blended_transits"] / out["phot_rp_n_obs"],
            np.nan,
        )

    mag_stats = gm.absolute_magnitude_and_errors(
        out["phot_g_mean_mag"],
        out["phot_g_mean_flux_over_error"],
        out["parallax"],
        out["parallax_error"],
    )
    for k, v in mag_stats.items():
        out[k] = v
    out["sigma_bp_rp"] = gm.color_error(
        out["phot_bp_mean_flux_over_error"],
        out["phot_rp_mean_flux_over_error"],
    )

    cstar_mask = np.isfinite(out["c_star"]) & (np.abs(out["c_star"]) <= 3.0 * out["sigma_c_star"])
    n_cstar = int(cstar_mask.sum())

    blend_mask = (
        cstar_mask
        & np.isfinite(out["bp_blend_frac"])
        & np.isfinite(out["rp_blend_frac"])
        & (out["bp_blend_frac"] < 0.10)
        & (out["rp_blend_frac"] < 0.10)
    )
    n_blend = int(blend_mask.sum())

    cleaned = out.loc[blend_mask].copy().reset_index(drop=True)
    stats = {
        "n_raw": n_raw,
        "n_after_cstar_3sigma": n_cstar,
        "n_after_blend_lt_0p10": n_blend,
    }
    return cleaned, stats


def bootstrap_percentile(
    values: np.ndarray,
    percentile: float,
    n_boot: int = 1000,
    seed: int = 42,
) -> tuple[float, float, float]:
    """Return (point_estimate, ci_low_2p5, ci_high_97p5) via non-parametric bootstrap."""
    rng = np.random.default_rng(seed)
    n = len(values)
    point = float(np.percentile(values, percentile))
    idx = rng.integers(0, n, size=(n_boot, n))
    samples = values[idx]
    boots = np.percentile(samples, percentile, axis=1)
    ci_low, ci_high = np.percentile(boots, [2.5, 97.5])
    return point, float(ci_low), float(ci_high)


def compute_branch_nodes(
    df_branch: pd.DataFrame,
    bin_edges: np.ndarray,
    tail_percentile: float,
    min_count: int = 20,
    seed: int = 42,
) -> list[dict]:
    """Bin a branch in bp_rp and compute median and tail percentile with 95% bootstrap CIs."""
    nodes = []
    c_vals = df_branch["bp_rp"].to_numpy()
    mg_vals = df_branch["M_G"].to_numpy()

    for i in range(len(bin_edges) - 1):
        lo, hi = float(bin_edges[i]), float(bin_edges[i + 1])
        mask = (c_vals >= lo) & (c_vals < hi)
        n_bin = int(mask.sum())
        if n_bin < min_count:
            continue
        sub_mg = mg_vals[mask]
        med, med_lo, med_hi = bootstrap_percentile(sub_mg, 50.0, n_boot=1000, seed=seed + i)
        tail, tail_lo, tail_hi = bootstrap_percentile(
            sub_mg, tail_percentile, n_boot=1000, seed=seed + 1000 + i
        )
        nodes.append(
            {
                "c_min": round(lo, 4),
                "c_max": round(hi, 4),
                "c_center": round(0.5 * (lo + hi), 4),
                "c_median": round(float(np.median(c_vals[mask])), 4),
                "n": n_bin,
                "mg_median": med,
                "mg_median_ci95": [med_lo, med_hi],
                f"mg_p{tail_percentile}": tail,
                f"mg_p{tail_percentile}_ci95": [tail_lo, tail_hi],
            }
        )
    return nodes


def main() -> None:
    """Query local Gaia DR3 reference samples, derive empirical MS/WD loci, and save outputs."""
    parser = argparse.ArgumentParser(description="Build empirical Gaia DR3 valley boundaries.")
    parser.add_argument("--force", action="store_true", help="Re-query Gaia DR3 TAP even if cached.")
    args = parser.parse_args()

    adql_ms = f"""
    SELECT {COMMON_COLS}
    FROM gaiadr3.gaia_source
    WHERE parallax >= 20.0
      AND parallax_over_error >= 20.0
      AND phot_g_mean_flux_over_error >= 50.0
      AND phot_bp_mean_flux_over_error >= 20.0
      AND phot_rp_mean_flux_over_error >= 20.0
      AND ruwe < 1.4
      AND visibility_periods_used >= 10
      AND astrometric_params_solved IN (31, 95)
      AND ipd_frac_multi_peak <= 2
    """

    adql_wd = f"""
    SELECT {COMMON_COLS}
    FROM gaiadr3.gaia_source
    WHERE parallax >= 10.0
      AND parallax_over_error >= 20.0
      AND phot_g_mean_flux_over_error >= 50.0
      AND phot_bp_mean_flux_over_error >= 20.0
      AND phot_rp_mean_flux_over_error >= 20.0
      AND ruwe < 1.4
      AND visibility_periods_used >= 10
      AND astrometric_params_solved IN (31, 95)
      AND ipd_frac_multi_peak <= 2
      AND bp_rp BETWEEN -0.6 AND 2.0
      AND (phot_g_mean_mag + 5.0 * LOG10(parallax) - 10.0) > 8.5
    """

    print("Querying/loading 50 pc local reference sample...")
    raw_ms, meta_ms = run_gaia_async(adql_ms, REF_MS_PATH, force=args.force)
    print(f"50 pc sample: {meta_ms}")

    print("Querying/loading 100 pc WD reference sample...")
    raw_wd, meta_wd = run_gaia_async(adql_wd, REF_WD_PATH, force=args.force)
    print(f"100 pc WD-region sample: {meta_wd}")

    clean_50, stats_50 = clean_reference_photometry(raw_ms)
    clean_100, stats_100 = clean_reference_photometry(raw_wd)
    print(f"Cleaned 50 pc: {stats_50}")
    print(f"Cleaned 100 pc WD-region: {stats_100}")

    # Verify bimodality along D = M_G - (4.0 * C + 7.5) for C < 2.0 in clean_50
    sub_bimod = clean_50[clean_50["bp_rp"] < 2.0].copy()
    d_metric = sub_bimod["M_G"] - (4.0 * sub_bimod["bp_rp"] + 7.5)
    hist_counts, hist_edges = np.histogram(d_metric, bins=np.arange(-8.0, 9.0, 0.5))

    # Separate MS vs WD branches cleanly using D = M_G - (4.0 * C + 7.5)
    ms_branch = clean_50[(clean_50["M_G"] - (4.0 * clean_50["bp_rp"] + 7.5)) < 0.0].copy()
    wd_branch = clean_100[(clean_100["M_G"] - (4.0 * clean_100["bp_rp"] + 7.5)) > 0.0].copy()

    # Bin edges for MS (0.15 mag wide) and WD (0.15 mag wide, falling back to wider blue/red bins if needed)
    ms_edges = np.round(np.arange(-0.15, 3.05, 0.15), 4)
    wd_edges = np.round(np.arange(-0.45, 2.05, 0.15), 4)

    ms_nodes = compute_branch_nodes(ms_branch, ms_edges, tail_percentile=99.5, min_count=20, seed=42)
    wd_nodes = compute_branch_nodes(wd_branch, wd_edges, tail_percentile=0.5, min_count=20, seed=99)

    # Determine common color range where both MS and WD have well-populated empirical nodes
    c_min_ms = min(n["c_center"] for n in ms_nodes)
    c_max_ms = max(n["c_center"] for n in ms_nodes)
    c_min_wd = min(n["c_center"] for n in wd_nodes)
    c_max_wd = max(n["c_center"] for n in wd_nodes)

    c_valley_min = max(c_min_ms, c_min_wd)
    c_valley_max = min(c_max_ms, c_max_wd)

    # Build dense evaluation grid across [c_valley_min, c_valley_max] to inspect separation
    ms_c = np.array([n["c_center"] for n in ms_nodes])
    ms_p50 = np.array([n["mg_median"] for n in ms_nodes])
    ms_p995 = np.array([n["mg_p99.5"] for n in ms_nodes])

    wd_c = np.array([n["c_center"] for n in wd_nodes])
    wd_p50 = np.array([n["mg_median"] for n in wd_nodes])
    wd_p05 = np.array([n["mg_p0.5"] for n in wd_nodes])
    wd_eq_bin = wd_p50 - gm.EQUAL_BINARY_DELTA_MG

    # Conservative upper envelope of WD sequence: min(WD p0.5, WD median - 0.7526 mag)
    wd_upper_env = np.minimum(wd_p05, wd_eq_bin)

    c_grid = np.linspace(c_valley_min, c_valley_max, 200)
    ms_grid = np.interp(c_grid, ms_c, ms_p995)
    wd_grid = np.interp(c_grid, wd_c, wd_upper_env)
    min_gap = float(np.min(wd_grid - ms_grid))

    payload = {
        "references": {
            "ms_50pc_query": meta_ms,
            "ms_50pc_cleaning": stats_50,
            "ms_branch_count": int(len(ms_branch)),
            "wd_100pc_query": meta_wd,
            "wd_100pc_cleaning": stats_100,
            "wd_branch_count": int(len(wd_branch)),
        },
        "bimodality_check_50pc_bp_rp_lt_2": {
            "metric": "D = M_G - (4.0 * bp_rp + 7.5)",
            "bin_edges": [float(x) for x in hist_edges],
            "counts": [int(c) for c in hist_counts],
        },
        "valley_color_domain": {
            "c_min": float(c_valley_min),
            "c_max": float(c_valley_max),
            "min_gap_mg_between_ms_p995_and_wd_upper_env": min_gap,
            "equal_binary_delta_mg": gm.EQUAL_BINARY_DELTA_MG,
        },
        "ms_nodes": ms_nodes,
        "wd_nodes": wd_nodes,
    }

    PROC_DIR.mkdir(parents=True, exist_ok=True)
    with open(BOUNDARIES_PATH, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)
    print(f"Saved empirical boundaries to {BOUNDARIES_PATH}")
    print(
        f"Well-populated overlap color range: C in [{c_valley_min:.3f}, {c_valley_max:.3f}], "
        f"min raw gap = {min_gap:.3f} mag"
    )

    # Plot Figure 1: Reference CMD + empirical valley boundaries
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig, (ax_cmd, ax_hist) = plt.subplots(
        1, 2, figsize=(13.5, 6.2), gridspec_kw={"width_ratios": [2.2, 1.0]}
    )

    ax_cmd.scatter(
        ms_branch["bp_rp"],
        ms_branch["M_G"],
        s=4,
        alpha=0.25,
        color="#3b5b92",
        label=f"MS ref <= 50 pc (N={len(ms_branch)})",
        rasterized=True,
    )
    ax_cmd.scatter(
        wd_branch["bp_rp"],
        wd_branch["M_G"],
        s=8,
        alpha=0.45,
        color="#2a9d8f",
        label=f"WD ref <= 100 pc (N={len(wd_branch)})",
        rasterized=True,
    )

    ax_cmd.plot(ms_c, ms_p50, "-", color="#1d3557", lw=1.8, label="MS median")
    ax_cmd.plot(ms_c, ms_p995, "--", color="#e63946", lw=2.0, label="MS faint 99.5th pct")
    ax_cmd.plot(ms_c, ms_p995 + 0.50, ":", color="#e63946", lw=1.8, label="Valley upper cut (MS p99.5 + 0.50)")

    ax_cmd.plot(wd_c, wd_p50, "-", color="#1b4332", lw=1.8, label="WD median")
    ax_cmd.plot(
        wd_c,
        wd_eq_bin,
        "-.",
        color="#f4a261",
        lw=1.8,
        label=f"WD equal-mass binary (-{gm.EQUAL_BINARY_DELTA_MG:.3f} mag)",
    )
    ax_cmd.plot(wd_c, wd_p05, "--", color="#e76f51", lw=1.8, label="WD bright 0.5th pct")
    ax_cmd.plot(
        c_grid,
        wd_grid - 0.30,
        ":",
        color="#9b2226",
        lw=2.0,
        label="Valley lower cut (min(p0.5, WD+WD) - 0.30)",
    )

    ax_cmd.fill_between(
        c_grid,
        ms_grid + 0.50,
        wd_grid - 0.30,
        where=(wd_grid - 0.30) > (ms_grid + 0.50),
        color="#ffd166",
        alpha=0.22,
        label="Gold valley zone (nominal)",
    )

    ax_cmd.set_xlim(-0.5, 3.2)
    ax_cmd.set_ylim(16.8, -1.0)
    ax_cmd.set_xlabel(r"Color $G_{\mathrm{BP}} - G_{\mathrm{RP}}$ (mag)", fontsize=11)
    ax_cmd.set_ylabel(r"Absolute Magnitude $M_G$ (mag)", fontsize=11)
    ax_cmd.set_title("Gaia DR3 Clean Local Reference CMD & Empirical Valley Boundaries", fontsize=12)
    ax_cmd.grid(True, alpha=0.25)
    ax_cmd.legend(loc="lower left", fontsize=8, framealpha=0.9)

    centers = 0.5 * (hist_edges[:-1] + hist_edges[1:])
    ax_hist.barh(centers, hist_counts, height=0.45, color="#457b9d", edgecolor="#1d3557", alpha=0.85)
    ax_hist.axhline(0.0, color="#e63946", ls="--", lw=1.5, label="D = 0 separation")
    ax_hist.set_xscale("log")
    ax_hist.set_xlabel("Star count (log scale)", fontsize=11)
    ax_hist.set_ylabel(r"Bimodality metric $D = M_G - (4.0\,C + 7.5)$", fontsize=11)
    ax_hist.set_title("50 pc Sample Bimodality (C < 2.0)", fontsize=11)
    ax_hist.grid(True, alpha=0.25, which="both")
    ax_hist.legend(loc="lower right", fontsize=9)

    plt.tight_layout()
    plt.savefig(FIG_PATH, dpi=200)
    plt.close(fig)
    print(f"Saved figure to {FIG_PATH}")


if __name__ == "__main__":
    main()
