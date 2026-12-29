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
        "ZTF Multiband\n(Ref. / All)",
        "Dark ≥1.2 M☉\n(B1–B3 / All)",
        "Wide ≤1× v_esc\n(B1–B3)",
        "Alt. Dyn.\n(B1+B2 / All)",
        "Boundary\nPinned (rows)",
    ]
    hi_vals_main = [
        js["n_vari_eb_non_impostor_b1_b3_unique"],
        js["n_ztf_multiband_confirmed_eclipse_unique"],
        js["n_dark_remnant_clean_b1_b2_unique"] + js["n_dark_remnant_b3_unique"],
        js["n_wide_strict_le_1x_vesc_b1_b3"],
        js["n_alt_dynamics_b1_b2"],
        js["n_boundary_pinned_rows"],
    ]
    hi_notes = [
        f"{js['n_vari_eb_non_impostor_b1_b3_unique']}/{js['n_vari_eb_unique']}",
        f"{js['n_ztf_multiband_confirmed_eclipse_unique']}/{js['n_ztf_eclipsing_unique']}",
        f"{js['n_dark_remnant_clean_b1_b2_unique']+js['n_dark_remnant_b3_unique']}/{js['n_dark_remnant_in_triple_unique']}",
        f"{js['n_wide_strict_le_1x_vesc_b1_b3']:,}",
        f"{js['n_alt_dynamics_b1_b2']}/{js['n_alt_dynamics_unique']}",
        f"{js['n_boundary_pinned_rows']}",
    ]
    axes[0].bar(hi_labels, hi_vals_main, color=["#1b9e77", "#66a61e", "#377eb8", "#984ea3", "#e6ab02", "#d95f02"])
    for i, (v, txt) in enumerate(zip(hi_vals_main, hi_notes)):
        axes[0].text(i, v + max(hi_vals_main + [1]) * 0.02, txt, ha="center", fontsize=8.3, fontweight="bold")
    axes[0].set_title("Bucket-Stratified Highlights & Audit Warning Counts", fontsize=10.5)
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
        alt_str = "strict" if b.get("alternative_strict") else ("warn" if b.get("alternative_dynamics") else "—")
        bench_rows.append(
            f"| {b['name']} | `{b['source_id']}` | `{b['solution_type']}` | `{b['final_bucket']}` | `{b['stability_verdict']}` | {p_in_str} | {p_out_str} | {dh_str} | {alt_str} |"
        )
    bench_md = "\n".join(bench_rows)

    n_dark_b12 = js["n_dark_remnant_clean_b1_b2_unique"]
    n_dark_b3 = js["n_dark_remnant_b3_unique"]
    n_dark_b5 = js["n_dark_remnant_b5_impostor_unique"]
    n_dark_nonimp = n_dark_b12 + n_dark_b3
    n_kl_b1 = js["kozai_lidov_counts_clean_b1_unique"]
    ztf_d = js.get("ztf_eclipse_details", [])
    ztf_lines = []
    for er in ztf_d:
        ztf_lines.append(
            f"  - `{er['source_id']}` (`{er['final_bucket']}`): `P_in = {er['p_in_d']:.3f} d`, "
            f"`P_BLS = {er['ztf_blind_bls_period_d']:.5f} d` → **`P_ref = {er['ztf_refined_period_d']:.6f} d`** "
            f"(`dom = {er['ztf_full_band_depth_mag']:.3f} mag`, `other = {er['ztf_other_band_depth_mag']:.3f} mag`, "
            f"`multiband = {er['ztf_multiband_confirmed_eclipse']}`, `{er['ztf_eclipse_vetting_note']}`)"
        )
    ztf_md = "\n".join(ztf_lines)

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

## Highlights, External Audit Upgrades & Trap #24 Empirical Discoveries

- **Deterministic `solution_key` & Alternative-Solution Warnings:** Added order-independent `solution_key = source_table:source_id:solution_type` (`17,999/17,999` unique; `solution_uid` kept for compatibility). Across the `17,667` unique sources, **`{js['n_alt_dynamics_unique']}`** carry a dynamical warning on a discarded alternative solution (**`{js['n_alt_dynamics_b1_b2']}`** in **B1+B2**, including **`{js['n_alt_strict_b1_b2']}`** with a strict veto on the alternative — e.g. **`BD+20 2457`**, whose chosen single-astrom orbit sits in **B2** while its discarded `113.8 M_Jup` 2-orbit alternative triggers `MA01` strict instability in **B5** and sets `alternative_strict = True`!).
- **Trap #24A (`period >= period2` inversion):** **`{js['n_swapped_in_orb_alt_mult']:,}`** `OrbitalAlternativeMultiple` rows (`{js['n_swapped_period_order_rows']:,}` total swapped) store the outer orbit in `period` and inner orbit in `period2`; all paired orbital elements were atomically canonicalized to `p_in_d <= p_out_d`.
- **Trap #24B (Radial pulsators inside multiple-orbit tables):** **`{js['n_pulsation_sb1_rows']:,}`** `PulsationSB1` / `PulsationTrendSB1` rows excluded from 3-body stability: **`{js['n_pulsation_sb1_in_b4']:,}`** in B4 and **`{js['n_pulsation_sb1_in_b5']:,}`** hard-vetoed into B5 (primarily `LOW_SIG`).
- **Trap #24C (Non-unique global `solution_id`) & orphans:** Rescued **`{js['n_orphans_rescued']:,}`** `in_gaia_source=False` orphan rows from `all_source_astrometry` + `all_source_photometry`.
- **Trap #24D (`rv_constrained_multiple_systems` units):** Converted radians → degrees, `m/s` → `km/s`, `M_Jup` → `M_sun`, and kept `p_rv1 ≈ period1` as a prior rather than duplicating an orbit.
- **Trap #24E (Boundary pinning & Holl+23):** **`{js['n_boundary_pinned_rows']:,}`** boundary-pinned rows (`50,000 d` / `1 d` / `e >= 0.99`) and **`{js['n_spurious_holl23_rows']:,}`** Holl+23 scan-angle artifacts vetoed into B5.
- **Trap #24F (2-branch 3D Kozai-Lidov inclination & sensitivity):** Across clean B1 unique triples (`N = {js['clean_double_orbit_triples_count']:,}`), Kozai-Lidov status is `{n_kl_b1}`. *Sensitivity note:* per-element `±1σ` perturbations shift `135/600` measured B1 systems across Kozai-Lidov boundaries (`35/111` unambiguous), and `e_out + 1σ` moves `57/1,149` B1 MA01 systems below the nominal coplanar threshold.
- **Trap #24G (Substellar vs. stellar stability regime + N-body caveats):** Separating substellar 2-planet `rv_constrained_multiple_systems` (`m2, m3 < 0.08 M☉`, **Gladman 1993 Mutual Hill `Δ_Hill ≥ 2√3` and apastron–periastron clearance**) from stellar/brown-dwarf triples (**Mardling & Aarseth 2001**) rescues confirmed multi-planet systems (`ups And`, `47 UMa`, `Kepler-48` → B1; `GJ 876` → B3) while keeping unstable brown-dwarf rows (`BD+20 2457` `113.8 M_Jup`, `P_out/P_in = 1.64`) vetoed. *External N-body note (REBOUND IAS15, 1,000 inner orbits):* `γ Lib` (`Δ_Hill = 4.25`) and `HD 128311` (`Δ_Hill = 3.76`) experience late close encounters in some nominal configurations and remain in B1 with advisory priority for full-posterior dynamical follow-up.
- **Continuity with `c023` & Mass-Row Provenance (`m2_lower >= 1.2 M☉`):** `nss_masses` selection keeps the highest `m2_lower` per `source_id` (`nss_mass_source_table`, `nss_m1_ref`, `nss_mass_flag`; **`{js['n_clean_with_nss_mass_flag']:,}`** clean B1+B2 hosts carry a Gaia mass flag). Result: **`{n_dark_b12}`** clean **B1+B2** + **`{n_dark_b3}`** **B3** (`{n_dark_nonimp}` non-impostor; **`{js['n_dark_even_if_ms_pair_non_impostor_unique']}`** surviving equal-mass `MS+MS` pair glare, `761109681350773504` in B3 w/ `2.5″` blend risk) vs. **`{n_dark_b5}`** `LOW_SIG` impostors in **B5** (`{js['n_dark_remnant_in_triple_unique']}` total).
  - **`3553144912618789504` (B1, `nss_masses` `m2_lower = 1.423 M☉`):** `c024` resolves the two astrometric orbits (`53.21 d` inner, `6,700.65 d` outer), **but** Gaia Eq. 11.114 gives a zero-flux astrometric mass of `0.767 M☉` (vs. `1.423 M☉` in `nss_masses`). Orbit retained in B1; mass flagged `ASTROM_NOM_0P77_VS_NSS_1P42_REVIEW_PROVENANCE`.
  - **`3059728418141006336` (B2, `nss_masses` `m2_lower = 3.095 M☉`, `flag = M`):** chosen row is `SB1TrendSB1` (`1,046.09 d`) while the `ORBITAL_M1` mass row reflects a different orbital period (`2,361.76 d`, zero-flux astrometric mass `2.007 M☉`). Flagged `MASS_FROM_ORBITAL_M1_VS_CHOSEN_SB1TREND_REVIEW`. Neither target rules out an equal-mass inner `MS+MS` pair.
- **Wide Companion Candidates (`2–30″`, Chosen-Orbit Kinematics):** Recalculated on each solution's own astrometry for multi-solution hosts (`HD 142` B1 chosen orbit drops `Δϖ = 5.85σ > 3`; `2283636417682933760` B3 chosen orbit updates to `1.89 km/s`, `1.31× v_esc`). Total passing initial filter: **`{js['n_bound_wide_4th_body_unique']:,}`** unique (**`{js['n_bound_wide_4th_body_clean_b1_b2_unique']:,}`** B1+B2, **`{js['n_bound_wide_4th_body_b3_unique']:,}`** B3 = **`{js['n_bound_wide_4th_body_clean_b1_b2_unique'] + js['n_bound_wide_4th_body_b3_unique']:,}`** in B1–B3). Kinematic tiers in **B1–B3** (assuming `M_tot = 2.5 M☉`): **`{js['n_wide_strict_le_1x_vesc_b1_b3']:,}`** `STRICT_LE_1X_VESC` (`≤ 1× v_esc`), **`{js['n_wide_mod_1x_2x_vesc_b1_b3']:,}`** `MODERATE_1X_TO_2X_VESC` (`1–2× v_esc`), and **`{js['n_wide_high_gt_2x_vesc_b1_b3']:,}`** `HIGH_DV_GT_2X_VESC` (`> 2× v_esc`, e.g., `2211361841901582336` at `12,664 AU`, `4.32 km/s` = `7.31× v_esc` passing the `5 km/s` floor). Note `5` reciprocal DR3 pairs exist.
- **Eclipses & Full-Band ZTF Refinement (`{js['n_ztf_analyzed_unique']:,}` analyzed, `0` ZTF errors):**
  - Gaia `vari_eclipsing_binary` overlap: **`{js['n_vari_eb_unique']:,}`** unique (**`{js['n_vari_eb_clean_b1_b2_unique']:,}`** B1+B2, **`{js['n_vari_eb_non_impostor_b1_b3_unique']:,}`** B1–B3); **`{js['n_vari_eb_matches_p_in_unique']}/{js['n_vari_eb_unique']}`** match `p_in_d` (`0.5×/1×/2×` within `2%`: **`{js['n_vari_eb_matches_p_in_b1_b2']}/{js['n_vari_eb_clean_b1_b2_unique']}`** in B1+B2, **`{js['n_vari_eb_matches_p_in_b3']}`** in B3).
  - Blind ZTF DR BLS triggers (**`{js['n_ztf_eclipsing_unique']}`** unique, **`{js['n_ztf_multiband_confirmed_eclipse_unique']}`** confirmed multi-band on full unsubsampled curve):
{ztf_md}
- **NEOWISE-R IR vetting:** `{js['n_neowise_vetted_unique']:,}` unique hosts vetted across all-sky single-exposure epochs (`177/177` batches).
- **High-frequency pulsator guard:** `DSCT`/`HADS`/`SXPHE`/`BCEP` `VSX_INDEPENDENT` tags only route to B4 when `p_in_d < 1.5 d`, preserving genuine long-period triples hosting δ Sct / β Cep stars.

## Benchmark Multi-Planet & Substellar Systems

| Name | `source_id` | `solution_type` | Bucket | Stability | `p_in_d` | `p_out_d` | `Δ_Hill` | Alt. Dyn. |
|---|---|---|---|---|---:|---:|---:|---|
{bench_md}

## Package Contents

- `data/processed/color24_dr4_multiple_orbits_master.csv` — full `{js['n_solution_rows']:,}`-row catalog (with `solution_key`)
- `data/processed/c024_unique_systems_summary.csv` — `{js['n_unique_systems']:,}` unique hosts
- `data/processed/c024_all_17667_unique_systems_ledger.csv` — compact git-tracked ledger (incl. `solution_key`, `alternative_dynamics`, `alternative_strict`, `wide_companion_kinematic_tier`, `vari_eb_matches_p_in`, `ztf_refined_period_d`, `dark_remnant_provenance_note`)
- `data/processed/c024_clean_double_orbit_triples_targets.csv` — `{js['clean_double_orbit_triples_count']:,}` clean B1 triples & Hill-stable 2-planet systems
- `data/processed/c024_eclipsing_dark_and_quadruple_multiples.csv` — `{js['highlights_ecl_dark_quad_count']:,}` B1–B3 eclipsing / dark-remnant / wide-companion targets
- `reports/c024_final_report.md` & `reports/c024_phase2_summary.json`
- `figures/fig1_*.png` .. `figures/fig4_*.png`
- `src/` & `tests/` (`45` unit tests: `41` in `test_dr4_multi_math.py` + `4` in `test_selection.py`)
- `MANIFEST_SHA256.txt`

## Reproducibility

Built with `gaia_vetting v1.1.0` (unbiased Trap #18 permutation test, `hmjd_utc_to_bjd_tdb`, `CANONICAL_ID_COLS`, `audit_catalog_dir`). Run:

```bash
pytest tests/ -v
```
"""
    with (C24_ROOT / "README.md").open("w", encoding="utf-8", newline="\n") as fh:
        fh.write(readme)

    report = f"""# Color #24 Final Report — Gaia DR4 Multiple Orbits & Dynamical Stability (`v1.0`)

**Author:** Bustabad Alonso, Luis (`ORCID: 0009-0007-7015-0353`)

## 1. Sample, Identity & Alternative-Solution Warnings

- Total solution rows: **{js['n_solution_rows']:,}** (`{js['n_unique_systems']:,}` unique `source_id`s; **`17,999/17,999`** unique deterministic `solution_key = source_table:source_id:solution_type`)
- Orphans rescued (`in_gaia_source=False`): **{js['n_orphans_rescued']:,}**
- Alternative-solution dynamical warnings: **`{js['n_alt_dynamics_unique']}`** unique (**`{js['n_alt_dynamics_b1_b2']}`** in B1+B2, **`{js['n_alt_strict_b1_b2']}`** strict incl. **`BD+20 2457`** whose B2 chosen row flags `alternative_strict = True` for its discarded unstable 2-orbit alternative)
- `PulsationSB1` / `PulsationTrendSB1` split: **`{js['n_pulsation_sb1_in_b4']:,}`** in B4, **`{js['n_pulsation_sb1_in_b5']:,}`** hard-vetoed into B5 (`{js['n_pulsation_sb1_rows']:,}` total)
- ZTF light curves analyzed: **{js['n_ztf_analyzed_unique']:,}** (download errors: `{p1.get('ztf_errors', 0)}`)
- NEOWISE-R IR vetted unique hosts: **{js['n_neowise_vetted_unique']:,}**

![5-bucket and architecture breakdown](../figures/fig1_dr4_multiples_5bucket_and_architectures.png)

## 2. Stability Landscape: Stellar MA01 vs. Substellar Gladman+93 Hill (Trap #24G)

Stability counts across `DOUBLE_KEPLERIAN_TRIPLE` rows: `{js['stability_counts_double_orbit_rows']}`.

*Sensitivity & N-body caveats:* `e_out + 1σ` shifts `57/1,149` B1 MA01 systems below nominal coplanar stability. In 1,000-orbit REBOUND IAS15 integrations of the 81 substellar RVCM pairs, `γ Lib` (`Δ_Hill = 4.25`) and `HD 128311` (`Δ_Hill = 3.76`) show late close encounters and remain in B1 with advisory priority.

![Mardling-Aarseth and Gladman Hill stability landscape](../figures/fig2_mardling_aarseth_stability_landscape.png)

## 3. 3D Mutual Inclination & Kozai-Lidov Window (Trap #24F)

- All `DOUBLE_KEPLERIAN_TRIPLE` rows: `{js['kozai_lidov_counts_double_orbit_rows']}`
- Clean **B1** unique triples (`N = {js['clean_double_orbit_triples_count']:,}`): `{n_kl_b1}` (`135/600` measured shift under `±1σ` per-element perturbations)

![Mutual inclination and Kozai-Lidov](../figures/fig3_mutual_inclination_kozai_lidov.png)

## 4. Eclipses, Dark Remnants (`c023` Continuity) & Wide Companion Candidates

- Gaia `vari_eclipsing_binary` overlap: **{js['n_vari_eb_unique']:,}** unique (**{js['n_vari_eb_clean_b1_b2_unique']:,}** B1+B2, **{js['n_vari_eb_non_impostor_b1_b3_unique']:,}** B1–B3); **`{js['n_vari_eb_matches_p_in_unique']}/{js['n_vari_eb_unique']}`** match `p_in_d` (`{js['n_vari_eb_matches_p_in_b1_b2']}/{js['n_vari_eb_clean_b1_b2_unique']}` B1+B2).
- Blind ZTF DR BLS triggers (**`{js['n_ztf_eclipsing_unique']}`** unique, **`{js['n_ztf_multiband_confirmed_eclipse_unique']}`** full-band multi-band confirmed):
{ztf_md}
- Dark-remnant candidates (`m2_lower >= 1.2 M☉`, unified per-band ZAMS floor): **{n_dark_b12}** clean B1+B2 (**`3553144912618789504`** B1 `ASTROM_NOM_0P77_VS_NSS_1P42_REVIEW_PROVENANCE`; **`3059728418141006336`** B2 `MASS_FROM_ORBITAL_M1_VS_CHOSEN_SB1TREND_REVIEW`) + **{n_dark_b3}** B3 (**{n_dark_nonimp}** non-impostor; **{js['n_dark_even_if_ms_pair_non_impostor_unique']}** surviving MS+MS pair glare) vs. **{n_dark_b5}** B5 `LOW_SIG` impostors (**{js['n_dark_remnant_in_triple_unique']}** total).
- Wide companion candidates (`2–30″`, recalculated on chosen orbit for multi-solution hosts; **`HD 142`** B1 drops `Δϖ = 5.85σ > 3`, **`2283636417682933760`** B3 updates to `1.89 km/s`): **{js['n_bound_wide_4th_body_unique']:,}** unique (**{js['n_bound_wide_4th_body_clean_b1_b2_unique']:,}** B1+B2, **{js['n_bound_wide_4th_body_b3_unique']:,}** B3; **`{js['n_wide_strict_le_1x_vesc_b1_b3']:,}`** `≤1× v_esc`, **`{js['n_wide_mod_1x_2x_vesc_b1_b3']:,}`** `1–2× v_esc`, **`{js['n_wide_high_gt_2x_vesc_b1_b3']:,}`** `>2× v_esc`).
- Cross-catalog overlaps (strictly git-tracked sources + `c020` via `in_gaia_exoplanet_candidates`): `{js['cross_catalog_overlaps_unique']}`

![Highlights and overlaps](../figures/fig4_eclipsing_dark_and_quadruple_highlights.png)

## 5. Benchmark Multi-Planet & Substellar Systems

| Name | `source_id` | `solution_type` | Bucket | Stability | `p_in_d` | `p_out_d` | `Δ_Hill` | Alt. Dyn. |
|---|---|---|---|---|---:|---:|---:|---|
{bench_md}
"""
    with (REP_DIR / "c024_final_report.md").open("w", encoding="utf-8", newline="\n") as fh:
        fh.write(report)
    print("[Phase 3] Generated 4 figures, README.md, and reports/c024_final_report.md", flush=True)


if __name__ == "__main__":
    main()

