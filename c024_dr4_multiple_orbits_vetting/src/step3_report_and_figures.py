"""Phase 3 (Color #24): Generate 4 publication figures, README.md & reports/c024_final_report.md.

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

SRC_DIR = Path(__file__).resolve().parent
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from dr4_multi_math import (
    ALL_BUCKETS,
    KOZAI_LIDOV_CRIT_DEG,
    KOZAI_LIDOV_HIGH_DEG,
    SAFE_NA_VALUES,
    is_true_flag,
    mardling_aarseth_p_ratio_crit,
)

C24_ROOT = Path(__file__).resolve().parents[1]
PROC_DIR = C24_ROOT / "data" / "processed"
REP_DIR = C24_ROOT / "reports"
FIG_DIR = C24_ROOT / "figures"

MASTER_CSV = PROC_DIR / "color24_dr4_multiple_orbits_master.csv"
UNIQUE_CSV = PROC_DIR / "c024_unique_systems_summary.csv"
PHASE2_JSON = REP_DIR / "c024_phase2_summary.json"
PHASE1_JSON = PROC_DIR / "phase1_summary.json"

COLORS = {
    ALL_BUCKETS[0]: "#1b9e77",
    ALL_BUCKETS[1]: "#377eb8",
    ALL_BUCKETS[2]: "#e6ab02",
    ALL_BUCKETS[3]: "#984ea3",
    ALL_BUCKETS[4]: "#d95f02",
}
SHORT_LABELS = {
    ALL_BUCKETS[0]: "B1: Clean 2-Orbit Triples",
    ALL_BUCKETS[1]: "B2: Clean Trend / RV-Multi",
    ALL_BUCKETS[2]: "B3: Supp / Marginal / Blend",
    ALL_BUCKETS[3]: "B4: Pulsator / Var-Dom.",
    ALL_BUCKETS[4]: "B5: Impostor / Pinned / VIM",
}


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    REP_DIR.mkdir(parents=True, exist_ok=True)
    js = json.loads(PHASE2_JSON.read_text(encoding="utf-8"))
    p1 = json.loads(PHASE1_JSON.read_text(encoding="utf-8")) if PHASE1_JSON.exists() else {}
    df = pd.read_csv(MASTER_CSV, dtype={"source_id": str, "solution_uid": str}, keep_default_na=False, na_values=SAFE_NA_VALUES, low_memory=False)

    # Fig 1: 5-bucket breakdown by solution_type.
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.4), gridspec_kw={"width_ratios": [1.0, 1.45]})
    bc_u = [js["bucket_counts_unique_systems"][b] for b in ALL_BUCKETS]
    axes[0].barh([SHORT_LABELS[b] for b in ALL_BUCKETS], bc_u, color=[COLORS[b] for b in ALL_BUCKETS])
    axes[0].invert_yaxis()
    for i, v in enumerate(bc_u):
        axes[0].text(v + max(bc_u) * 0.015, i, f"{v:,}", va="center", fontsize=9, fontweight="bold")
    axes[0].set_title(f"Unique Systems by Vetting Bucket (N = {js['n_unique_systems']:,})", fontsize=11)
    axes[0].set_xlabel("Unique Gaia DR4 source_ids")
    axes[0].grid(axis="x", alpha=0.25)

    st_order = df["solution_type"].value_counts().index.tolist()[:12]
    left = np.zeros(len(st_order))
    for b in ALL_BUCKETS:
        vals = np.array([int(((df["solution_type"] == st) & (df["final_bucket"] == b)).sum()) for st in st_order], dtype=float)
        axes[1].barh(st_order, vals, left=left, color=COLORS[b], label=SHORT_LABELS[b])
        left += vals
    axes[1].invert_yaxis()
    axes[1].set_title("Solution Rows by DR4 solution_type", fontsize=11)
    axes[1].set_xlabel("Solution rows")
    axes[1].legend(fontsize=7.5, loc="lower right")
    axes[1].grid(axis="x", alpha=0.25)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig1_dr4_multiples_5bucket_and_architectures.png", dpi=220)
    plt.close(fig)

    # Fig 2: Stellar MA01 vs Substellar Gladman+93 Hill stability landscape (Trap #24G).
    dbl = df.loc[df["architecture_family"] == "DOUBLE_KEPLERIAN_TRIPLE"].copy()
    dbl["e_out_n"] = pd.to_numeric(dbl["e_out"], errors="coerce")
    dbl["pr_n"] = pd.to_numeric(dbl["p_out_over_p_in"], errors="coerce")
    dbl["is_hill"] = pd.to_numeric(dbl["delta_hill_mut"], errors="coerce").notna()
    dbl = dbl.loc[dbl["pr_n"].notna() & (dbl["pr_n"] > 0.9) & dbl["e_out_n"].notna()]
    stellar = dbl.loc[~dbl["is_hill"]]
    substellar = dbl.loc[dbl["is_hill"]]

    fig, ax = plt.subplots(figsize=(9.8, 6.2))
    for b in (ALL_BUCKETS[4], ALL_BUCKETS[2], ALL_BUCKETS[0]):
        sub = stellar.loc[stellar["final_bucket"] == b]
        if len(sub):
            ax.scatter(sub["e_out_n"], sub["pr_n"], s=14, alpha=0.62, color=COLORS[b], label=f"Stellar {SHORT_LABELS[b]} ({len(sub):,})", edgecolors="none")
    if len(substellar):
        ax.scatter(
            substellar["e_out_n"], substellar["pr_n"],
            s=36, marker="D", alpha=0.92,
            c=[COLORS.get(b, "#555555") for b in substellar["final_bucket"]],
            edgecolors="black", linewidths=0.6,
            label=f"Substellar 2-Planet RVCM (Gladman+93 Hill, {len(substellar):,})",
            zorder=5,
        )
    eg = np.linspace(0.0, 0.90, 200)
    ax.plot(eg, [mardling_aarseth_p_ratio_crit(e, q_out=0.5, i_mut_deg=0.0) for e in eg], "k-", lw=2.0, label="MA01 coplanar (q=0.5, I=0°)")
    ax.plot(eg, [mardling_aarseth_p_ratio_crit(e, q_out=0.0, i_mut_deg=180.0) for e in eg], "k--", lw=1.6, label="MA01 retrograde (q=0, I=180°)")
    ax.set_yscale("log")
    ax.set_ylim(0.85, max(1000.0, float(dbl["pr_n"].quantile(0.99)) * 1.5) if len(dbl) else 1000.0)
    ax.set_xlim(-0.02, 0.95)
    ax.set_xlabel("Outer Orbit Eccentricity $e_{\\mathrm{out}}$", fontsize=11)
    ax.set_ylabel("Period Ratio $P_{\\mathrm{out}} / P_{\\mathrm{in}}$ (after Trap #24A swap)", fontsize=11)
    ax.set_title(f"Dynamical Stability: Stellar MA01 vs. Substellar Hill ({len(dbl):,} 2-Orbit Systems)", fontsize=12)
    ax.legend(fontsize=8.0, loc="upper left")
    ax.grid(True, alpha=0.25)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_mardling_aarseth_stability_landscape.png", dpi=220)
    plt.close(fig)

    # Fig 3: 3D astrometric mutual inclination & Kozai-Lidov window.
    im_df = dbl.loc[pd.to_numeric(dbl["i_mut_min_deg"], errors="coerce").notna()].copy()
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.8))
    if len(im_df):
        imin = pd.to_numeric(im_df["i_mut_min_deg"], errors="coerce").to_numpy()
        imax = pd.to_numeric(im_df["i_mut_max_deg"], errors="coerce").to_numpy()
        axes[0].hist(imin, bins=24, range=(0, 180), alpha=0.6, color="#1b9e77", label="Branch min $I_{\\mathrm{mut}}$")
        axes[0].hist(imax, bins=24, range=(0, 180), alpha=0.45, color="#377eb8", label="Branch max $I_{\\mathrm{mut}}$")
        axes[0].axvspan(KOZAI_LIDOV_CRIT_DEG, KOZAI_LIDOV_HIGH_DEG, color="#e6ab02", alpha=0.18, label="Kozai-Lidov [39.2°, 140.8°]")
        axes[0].set_xlabel("Mutual Inclination $I_{\\mathrm{mut}}$ [deg]")
        axes[0].set_ylabel("Systems")
        axes[0].set_title(f"3D Astrometric $I_{{\\mathrm{{mut}}}}$ Branches (N = {len(im_df):,})")
        axes[0].legend(fontsize=8)
        axes[0].grid(alpha=0.25)
    kl_counts = im_df["kozai_lidov_status"].value_counts() if len(im_df) else pd.Series(dtype=int)
    if len(kl_counts):
        axes[1].bar(kl_counts.index.tolist(), kl_counts.values.tolist(), color=["#1b9e77", "#e6ab02", "#377eb8"][:len(kl_counts)])
        for i, v in enumerate(kl_counts.values.tolist()):
            axes[1].text(i, v + max(kl_counts.values) * 0.02, f"{v:,}", ha="center", fontsize=9, fontweight="bold")
        axes[1].tick_params(axis="x", rotation=18, labelsize=8.5)
    axes[1].set_title("Kozai-Lidov Classification (Both Node Branches)")
    axes[1].set_ylabel("Systems")
    axes[1].grid(axis="y", alpha=0.25)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig3_mutual_inclination_kozai_lidov.png", dpi=220)
    plt.close(fig)

    # Fig 4: Clean/non-impostor (B1-B3) highlights vs total veto counts & cross-catalog overlaps.
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 4.9))
    hi_labels = [
        "vari_eb\n(B1–B3 / All)",
        "ZTF Blind\nBLS Ecl.",
        "Dark ≥1.2 M☉\n(B1–B3 / All)",
        "Bound 4th\nBody (B1–B3)",
        "Boundary\nPinned (rows)",
        "Holl+23\nSpurious (rows)",
    ]
    hi_vals_main = [
        js["n_vari_eb_non_impostor_b1_b3_unique"],
        js["n_ztf_eclipsing_unique"],
        js["n_dark_remnant_clean_b1_b2_unique"] + js["n_dark_remnant_b3_unique"],
        js["n_bound_wide_4th_body_clean_b1_b2_unique"] + js["n_bound_wide_4th_body_b3_unique"],
        js["n_boundary_pinned_rows"],
        js["n_spurious_holl23_rows"],
    ]
    hi_notes = [
        f"{js['n_vari_eb_non_impostor_b1_b3_unique']}/{js['n_vari_eb_unique']}",
        f"{js['n_ztf_eclipsing_unique']}",
        f"{js['n_dark_remnant_clean_b1_b2_unique']+js['n_dark_remnant_b3_unique']}/{js['n_dark_remnant_in_triple_unique']}",
        f"{js['n_bound_wide_4th_body_clean_b1_b2_unique']+js['n_bound_wide_4th_body_b3_unique']:,}",
        f"{js['n_boundary_pinned_rows']}",
        f"{js['n_spurious_holl23_rows']}",
    ]
    axes[0].bar(hi_labels, hi_vals_main, color=["#1b9e77", "#66a61e", "#377eb8", "#984ea3", "#d95f02", "#e6ab02"])
    for i, (v, txt) in enumerate(zip(hi_vals_main, hi_notes)):
        axes[0].text(i, v + max(hi_vals_main + [1]) * 0.02, txt, ha="center", fontsize=8.3, fontweight="bold")
    axes[0].set_title("Bucket-Stratified Highlights (B1–B3) & Hard Veto Counts", fontsize=10.5)
    axes[0].tick_params(axis="x", labelsize=8)
    axes[0].grid(axis="y", alpha=0.25)

    ov = js["cross_catalog_overlaps_unique"]
    ov_k = list(ov.keys())
    ov_v = [ov[k] for k in ov_k]
    axes[1].bar([k.replace("in_", "").upper() for k in ov_k], ov_v, color="#377eb8")
    for i, v in enumerate(ov_v):
        axes[1].text(i, v + max(ov_v + [1]) * 0.02, f"{v:,}", ha="center", fontsize=9, fontweight="bold")
    axes[1].set_title("Cross-Catalog Overlaps (Unique Hosts)", fontsize=10.5)
    axes[1].set_ylabel("Shared source_ids")
    axes[1].grid(axis="y", alpha=0.25)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig4_eclipsing_dark_and_quadruple_highlights.png", dpi=220)
    plt.close(fig)

    bcu = js["bucket_counts_unique_systems"]
    bcr = js["bucket_counts_rows"]
    bench_rows = []
    for b in js.get("benchmarks", []):
        p_out_str = f"{b['p_out_d']:.2f}" if b["p_out_d"] else "—"
        p_in_str = f"{b['p_in_d']:.2f}" if b["p_in_d"] else "—"
        dh_str = f"{b['delta_hill_mut']:.2f}" if b.get("delta_hill_mut") is not None else "—"
        bench_rows.append(
            f"| {b['name']} | `{b['source_id']}` | `{b['solution_type']}` | `{b['final_bucket']}` | `{b['stability_verdict']}` | {p_in_str} | {p_out_str} | {dh_str} |"
        )
    bench_md = "\n".join(bench_rows)

    n_dark_b12 = js["n_dark_remnant_clean_b1_b2_unique"]
    n_dark_b3 = js["n_dark_remnant_b3_unique"]
    n_dark_b5 = js["n_dark_remnant_b5_impostor_unique"]
    n_dark_nonimp = n_dark_b12 + n_dark_b3
    n_kl_b1 = js["kozai_lidov_counts_clean_b1_unique"]

    readme = f"""# Color #24 — All-Sky Multi-Survey & Dynamical Stability Audit of Gaia DR4 Multiple Orbits (`v1.0`)

**Author:** Bustabad Alonso, Luis ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))

Complete all-sky multi-survey audit and dynamical stability vetting of all **{js['n_solution_rows']:,} solution rows ({js['n_unique_systems']:,} unique `source_id`s)** in Gaia DR4's >2-body orbital tables: `gaiadr4.nss_multiple_orbits`, `gaiadr4.nss_multiple_orbits_supp`, and `gaiadr4.rv_constrained_multiple_systems`.

## Key Results (Unique Systems, `N = {js['n_unique_systems']:,}`)

| Bucket | Unique Systems | Solution Rows | Description |
|---|---:|---:|---|
| `{ALL_BUCKETS[0]}` | **{bcu[ALL_BUCKETS[0]]:,}** | {bcr[ALL_BUCKETS[0]]:,} | Clean solved double-Keplerian hierarchical triples & Hill-stable 2-planet systems |
| `{ALL_BUCKETS[1]}` | **{bcu[ALL_BUCKETS[1]]:,}** | {bcr[ALL_BUCKETS[1]]:,} | Clean Keplerian orbit + outer astrometric/RV trend or RV-constrained single-astrom multi-planet |
| `{ALL_BUCKETS[2]}` | **{bcu[ALL_BUCKETS[2]]:,}** | {bcr[ALL_BUCKETS[2]]:,} | Supplementary DR4 table, marginal/retrograde stability, compact/resonant 2-planet (`N-body`), weak trend, or `≤2.5″` blend |
| `{ALL_BUCKETS[3]}` | **{bcu[ALL_BUCKETS[3]]:,}** | {bcr[ALL_BUCKETS[3]]:,} | `PulsationSB1` / `PulsationTrendSB1` (passing B5 quality), Cepheid/RR Lyr/LPV, short-period `DSCT/BCEP` (`P < 1.5 d`), or NEOWISE-R/ZTF variability dominated |
| `{ALL_BUCKETS[4]}` | **{bcu[ALL_BUCKETS[4]]:,}** | {bcr[ALL_BUCKETS[4]]:,} | Strictly unstable (`MA01` / 1:1 / 2:1), Holl+23 scan-angle, RVS scan-angle, pinned (`50,000 d` / `1 d` / `e >= 0.99`), `nss_vim_fl`, or low significance / high GOF |

## Highlights & Trap #24 Empirical Discoveries

- **Trap #24A (`period >= period2` inversion):** **`{js['n_swapped_in_orb_alt_mult']:,}`** `OrbitalAlternativeMultiple` rows (`{js['n_swapped_period_order_rows']:,}` total swapped) store the outer orbit in `period` and inner orbit in `period2`; all paired orbital elements were atomically canonicalized to `p_in_d <= p_out_d`.
- **Trap #24B (Radial pulsators inside multiple-orbit tables):** **`{js['n_pulsation_sb1_rows']:,}`** `PulsationSB1` / `PulsationTrendSB1` rows excluded from 3-body stability: **`{js['n_pulsation_sb1_in_b4']:,}`** in B4 and **`{js['n_pulsation_sb1_in_b5']:,}`** hard-vetoed into B5 (primarily `LOW_SIG`).
- **Trap #24C (Non-unique global `solution_id`) & orphans:** Assigned deterministic unique `solution_uid`; rescued **`{js['n_orphans_rescued']:,}`** `in_gaia_source=False` orphan rows from `all_source_astrometry` + `all_source_photometry`.
- **Trap #24D (`rv_constrained_multiple_systems` units):** Converted radians → degrees, `m/s` → `km/s`, `M_Jup` → `M_sun`, and kept `p_rv1 ≈ period1` as a prior rather than duplicating an orbit.
- **Trap #24E (Boundary pinning & Holl+23):** **`{js['n_boundary_pinned_rows']:,}`** boundary-pinned rows (`50,000 d` / `1 d` / `e >= 0.99`) and **`{js['n_spurious_holl23_rows']:,}`** Holl+23 scan-angle artifacts vetoed into B5.
- **Trap #24F (2-branch 3D Kozai-Lidov inclination):** Across clean B1 unique triples (`N = {js['clean_double_orbit_triples_count']:,}`), Kozai-Lidov status is `{n_kl_b1}`.
- **Trap #24G (Substellar vs. stellar stability regime):** Separating substellar 2-planet `rv_constrained_multiple_systems` (`m2, m3 < 0.08 M☉`, evaluated via **Gladman 1993 Mutual Hill separation `Δ_Hill ≥ 2√3` and apastron–periastron clearance**) from stellar/brown-dwarf triples (**Mardling & Aarseth 2001**) rescues confirmed multi-planet systems (`ups And`, `47 UMa`, `Kepler-48`, `GJ 876`, etc.) from false `MA01` (`q_out = 0.5`) rejections while still flagging unstable brown-dwarf systems like `BD+20 2457` (`113.8 M_Jup`, `P_out/P_in = 1.64`).
- **Dark-Remnant Candidates in Triples (`m2_lower >= 1.2 M☉`, unified per-band `585/860 nm` ZAMS glare floor for single-MS and MS+MS pair):** **`{n_dark_b12}`** clean **B1+B2** (`3553144912618789504` in B1 at `m2_lower = 1.423 M☉` — resolving `c023`'s `ORBITAL_M1` provenance! — and `3059728418141006336` in B2 at `m2_lower = 3.095 M☉`) + **`{n_dark_b3}`** **B3** (`{n_dark_nonimp}` non-impostor; `{js['n_dark_even_if_ms_pair_non_impostor_unique']}` surviving equal-mass MS+MS pair glare) vs. **`{n_dark_b5}`** `LOW_SIG` impostors in **B5** (`{js['n_dark_remnant_in_triple_unique']}` total). Clean B1+B2 hosts with Gaia `nss_mass_flag`: `{js['n_clean_with_nss_mass_flag']:,}`.
- **Eclipsing Triples & Bound Wide 4th Bodies:** Gaia `vari_eclipsing_binary` overlap: **`{js['n_vari_eb_unique']:,}`** unique (**`{js['n_vari_eb_clean_b1_b2_unique']:,}`** clean B1+B2, **`{js['n_vari_eb_non_impostor_b1_b3_unique']:,}`** B1–B3). Blind ZTF DR BLS eclipse triggers (`{js['n_ztf_analyzed_unique']:,}` analyzed, `0` ZTF errors): **`{js['n_ztf_eclipsing_unique']:,}`** unique (**`{js['n_ztf_eclipsing_clean_b1_b3_unique']:,}`** in B1–B3; all 3 currently sit in B4/B5). Kinematics-bound resolved wide 4th bodies (`2–30″`): **`{js['n_bound_wide_4th_body_unique']:,}`** unique (**`{js['n_bound_wide_4th_body_clean_b1_b2_unique']:,}`** clean B1+B2, **`{js['n_bound_wide_4th_body_b3_unique']:,}`** B3).
- **NEOWISE-R IR vetting:** `{js['n_neowise_vetted_unique']:,}` unique hosts vetted across all-sky single-exposure epochs (`177/177` batches).
- **High-frequency pulsator guard:** `DSCT`/`HADS`/`SXPHE`/`BCEP` `VSX_INDEPENDENT` tags only route to B4 when `p_in_d < 1.5 d`, preserving genuine long-period triples hosting δ Sct / β Cep stars.

## Benchmark Multi-Planet & Substellar Systems

| Name | `source_id` | `solution_type` | Bucket | Stability | `p_in_d` | `p_out_d` | `Δ_Hill` |
|---|---|---|---|---|---:|---:|---:|
{bench_md}

## Package Contents

- `data/processed/color24_dr4_multiple_orbits_master.csv` — full `{js['n_solution_rows']:,}`-row catalog
- `data/processed/c024_unique_systems_summary.csv` — `{js['n_unique_systems']:,}` unique hosts
- `data/processed/c024_all_17667_unique_systems_ledger.csv` — compact git-tracked ledger (incl. `nss_m1_ref`, `nss_mass_flag`, `delta_hill_mut`, `peri_out_over_apo_in`)
- `data/processed/c024_clean_double_orbit_triples_targets.csv` — `{js['clean_double_orbit_triples_count']:,}` clean B1 triples & Hill-stable 2-planet systems
- `data/processed/c024_eclipsing_dark_and_quadruple_multiples.csv` — `{js['highlights_ecl_dark_quad_count']:,}` B1–B3 eclipsing / dark-remnant / quadruple targets
- `reports/c024_final_report.md` & `reports/c024_phase2_summary.json`
- `figures/fig1_*.png` .. `figures/fig4_*.png`
- `src/` & `tests/test_dr4_multi_math.py` (`39` unit tests)
- `MANIFEST_SHA256.txt`

## Reproducibility

Built with `gaia_vetting v1.1.0` (unbiased Trap #18 permutation test, `hmjd_utc_to_bjd_tdb`, `CANONICAL_ID_COLS`, `audit_catalog_dir`). Run:

```bash
pytest tests/test_dr4_multi_math.py -v
```
"""
    with (C24_ROOT / "README.md").open("w", encoding="utf-8", newline="\n") as fh:
        fh.write(readme)

    report = f"""# Color #24 Final Report — Gaia DR4 Multiple Orbits & Dynamical Stability (`v1.0`)

**Author:** Bustabad Alonso, Luis (`ORCID: 0009-0007-7015-0353`)

## 1. Sample & Pipeline Summary

- Total solution rows: **{js['n_solution_rows']:,}** (`{js['n_unique_systems']:,}` unique `source_id`s)
- Orphans rescued (`in_gaia_source=False`): **{js['n_orphans_rescued']:,}**
- `PulsationSB1` / `PulsationTrendSB1` split: **`{js['n_pulsation_sb1_in_b4']:,}`** in B4, **`{js['n_pulsation_sb1_in_b5']:,}`** hard-vetoed into B5 (`{js['n_pulsation_sb1_rows']:,}` total)
- ZTF light curves analyzed: **{js['n_ztf_analyzed_unique']:,}** (download errors: `{p1.get('ztf_errors', 0)}`)
- NEOWISE-R IR vetted unique hosts: **{js['n_neowise_vetted_unique']:,}**

![5-bucket and architecture breakdown](../figures/fig1_dr4_multiples_5bucket_and_architectures.png)

## 2. Stability Landscape: Stellar MA01 vs. Substellar Gladman+93 Hill (Trap #24G)

Stability counts across `DOUBLE_KEPLERIAN_TRIPLE` rows: `{js['stability_counts_double_orbit_rows']}`.

![Mardling-Aarseth and Gladman Hill stability landscape](../figures/fig2_mardling_aarseth_stability_landscape.png)

## 3. 3D Mutual Inclination & Kozai-Lidov Window (Trap #24F)

- All `DOUBLE_KEPLERIAN_TRIPLE` rows: `{js['kozai_lidov_counts_double_orbit_rows']}`
- Clean **B1** unique triples (`N = {js['clean_double_orbit_triples_count']:,}`): `{n_kl_b1}`

![Mutual inclination and Kozai-Lidov](../figures/fig3_mutual_inclination_kozai_lidov.png)

## 4. Bucket-Stratified Eclipses, Dark Remnants & Quadruples

- Gaia `vari_eclipsing_binary` overlap: **{js['n_vari_eb_unique']:,}** unique (**{js['n_vari_eb_clean_b1_b2_unique']:,}** clean B1+B2, **{js['n_vari_eb_non_impostor_b1_b3_unique']:,}** B1–B3)
- Blind ZTF DR BLS eclipse triggers: **{js['n_ztf_eclipsing_unique']:,}** unique (**{js['n_ztf_eclipsing_clean_b1_b3_unique']:,}** in B1–B3)
- Dark-remnant candidates (`m2_lower >= 1.2 M☉`, unified per-band ZAMS floor): **{n_dark_b12}** clean B1+B2 (`3553144912618789504` B1, `3059728418141006336` B2) + **{n_dark_b3}** B3 (**{n_dark_nonimp}** non-impostor; **{js['n_dark_even_if_ms_pair_non_impostor_unique']}** surviving MS+MS pair glare) vs. **{n_dark_b5}** B5 `LOW_SIG` impostors (**{js['n_dark_remnant_in_triple_unique']}** total)
- Kinematics-bound resolved wide 4th bodies (`2–30″`): **{js['n_bound_wide_4th_body_unique']:,}** unique (**{js['n_bound_wide_4th_body_clean_b1_b2_unique']:,}** clean B1+B2, **{js['n_bound_wide_4th_body_b3_unique']:,}** B3)
- Cross-catalog overlaps (strictly git-tracked sources + `c020` via `in_gaia_exoplanet_candidates`): `{js['cross_catalog_overlaps_unique']}`

![Highlights and overlaps](../figures/fig4_eclipsing_dark_and_quadruple_highlights.png)

## 5. Benchmark Multi-Planet & Substellar Systems

| Name | `source_id` | `solution_type` | Bucket | Stability | `p_in_d` | `p_out_d` | `Δ_Hill` |
|---|---|---|---|---|---:|---:|---:|
{bench_md}
"""
    with (REP_DIR / "c024_final_report.md").open("w", encoding="utf-8", newline="\n") as fh:
        fh.write(report)
    print("[Phase 3] Generated 4 figures, README.md, and reports/c024_final_report.md", flush=True)


if __name__ == "__main__":
    main()
