"""Phase 3 (Color #23): Generate 4 publication-grade 300-DPI PNGs, final report & README.md.

Guarantees zero ``../`` escaping links and zero ``| nan |`` markdown cells so that
``step4_build_zenodo_release.py`` and ``gaia_vetting.audit.audit_catalog_dir`` pass cleanly.

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import json
import math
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

from dr4_nss_math import ALL_BUCKETS, SAFE_NA_VALUES, to_finite_float

C23_ROOT = Path(__file__).resolve().parents[1]
PROC_DIR = C23_ROOT / "data" / "processed"
FIG_DIR = C23_ROOT / "figures"
REP_DIR = C23_ROOT / "reports"

HOSTS_CSV = PROC_DIR / "c023_unique_hosts_summary.csv"
NS_BH_CSV = PROC_DIR / "c023_clean_ns_massgap_bh_ge1p4_targets.csv"
PHASE2_JSON = REP_DIR / "c023_phase2_summary.json"
FINAL_MD = REP_DIR / "c023_final_report.md"
README_MD = C23_ROOT / "README.md"

_SHORT_B = {
    ALL_BUCKETS[0]: "B1 Clean\n(ZTF+Glare)",
    ALL_BUCKETS[1]: "B2 Clean\n(South/Bright)",
    ALL_BUCKETS[2]: "B3 Needs\nSpectra/Ext",
    ALL_BUCKETS[3]: "B4 Luminous\n/EB/Triple",
    ALL_BUCKETS[4]: "B5 Refuted\n/LPV/Poor",
}
_COLORS = ["#1b9e77", "#66a61e", "#e6ab02", "#d95f02", "#7570b3"]


def _fmt(v: object, nd: int = 2) -> str:
    x = to_finite_float(v)
    return f"{x:.{nd}f}" if math.isfinite(x) else "—"


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    REP_DIR.mkdir(parents=True, exist_ok=True)

    js = json.loads(PHASE2_JSON.read_text(encoding="utf-8"))
    df_u = pd.read_csv(HOSTS_CSV, dtype={"source_id": str, "solution_id": str, "matched_dr3_sid": str}, keep_default_na=False, na_values=SAFE_NA_VALUES, low_memory=False)
    df_top = pd.read_csv(NS_BH_CSV, dtype={"source_id": str, "solution_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES, low_memory=False)

    # Fig 1: 5-Bucket & Combination-Method breakdown.
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.5, 5.2), dpi=300)
    b_vals = [int(js["bucket_counts_unique_hosts"].get(b, 0)) for b in ALL_BUCKETS]
    ax1.bar([_SHORT_B[b] for b in ALL_BUCKETS], b_vals, color=_COLORS, edgecolor="#222222", linewidth=0.6)
    ax1.set_title("Gaia DR4 nss_masses (m2_lower >= 1.2 Msun)\n5-Bucket Unique-Host Vetting", fontsize=11)
    ax1.set_ylabel("Unique Gaia DR4 hosts")
    for i, v in enumerate(b_vals):
        ax1.text(i, v + max(1, max(b_vals) * 0.015), f"{v:,}", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
    ax1.tick_params(axis="x", labelsize=8)

    cm_items = sorted(js["combination_method_counts_rows"].items(), key=lambda kv: -kv[1])[:8]
    ax2.barh([k for k, _ in cm_items][::-1], [v for _, v in cm_items][::-1], color="#3b7ea1", edgecolor="#222222", linewidth=0.6)
    ax2.set_title("Solution Rows by Combination Method", fontsize=11)
    ax2.set_xlabel("Rows in nss_masses (m2_lower >= 1.2)")
    ax2.tick_params(axis="y", labelsize=8)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig1_dr4_nss_5bucket_and_methods.png", dpi=300)
    plt.close(fig)

    # Fig 2: Host CMD (BP-RP_0 vs M_G,0).
    fig, ax = plt.subplots(figsize=(8.2, 6.2), dpi=300)
    c_num = pd.to_numeric(df_u["bp_rp_dered"], errors="coerce").to_numpy()
    m_num = pd.to_numeric(df_u["abs_g_dered"], errors="coerce").to_numpy()
    ok = np.isfinite(c_num) & np.isfinite(m_num) & (c_num > -1.0) & (c_num < 5.0) & (m_num > -8.0) & (m_num < 16.0)
    for b, col in zip(ALL_BUCKETS[::-1], _COLORS[::-1]):
        mb = ok & (df_u["final_bucket"].to_numpy() == b)
        if np.any(mb):
            sz = 14 if b in ALL_BUCKETS[:2] else 4
            al = 0.75 if b in ALL_BUCKETS[:2] else 0.25
            ax.scatter(c_num[mb], m_num[mb], s=sz, alpha=al, color=col, label=_SHORT_B[b].replace("\n", " "), rasterized=True)
    ax.invert_yaxis()
    ax.set_xlabel(r"$(G_{\mathrm{BP}} - G_{\mathrm{RP}})_0$ (mag)")
    ax.set_ylabel(r"$M_{G,0}$ (mag)")
    ax.set_title("Color-Magnitude Diagram of Audited DR4 Dark Remnant Hosts", fontsize=11)
    ax.legend(fontsize=8, loc="lower left", markerscale=1.4)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_host_cmd_by_bucket.png", dpi=300)
    plt.close(fig)

    # Fig 3: Orbital Period vs m2_lower landscape.
    fig, ax = plt.subplots(figsize=(9.0, 5.6), dpi=300)
    p_num = pd.to_numeric(df_u["orbit_period_d"], errors="coerce").to_numpy()
    m2_num = pd.to_numeric(df_u["m2_lower"], errors="coerce").to_numpy()
    okp = np.isfinite(p_num) & np.isfinite(m2_num) & (p_num > 0.1) & (m2_num >= 1.2) & (m2_num <= 80.0)
    for b, col in zip(ALL_BUCKETS[::-1], _COLORS[::-1]):
        mb = okp & (df_u["final_bucket"].to_numpy() == b)
        if np.any(mb):
            ax.scatter(p_num[mb], m2_num[mb], s=10 if b in ALL_BUCKETS[:2] else 4, alpha=0.7 if b in ALL_BUCKETS[:2] else 0.22, color=col, label=_SHORT_B[b].replace("\n", " "), rasterized=True)
    ax.axhline(1.4, color="#555555", linestyle="--", linewidth=0.8, label="Chandrasekhar (1.4 Msun)")
    ax.axhline(2.2, color="#d95f02", linestyle="--", linewidth=0.8, label="Mass-gap floor (2.2 Msun)")
    ax.axhline(3.0, color="#111111", linestyle=":", linewidth=1.0, label="BH threshold (3.0 Msun)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Orbital Period (days)")
    ax.set_ylabel(r"Lower Companion Mass $m_{2,\mathrm{lower}}$ ($M_\odot$)")
    ax.set_title("Gaia DR4 NSS Dark Remnant Landscape (All-Sky)", fontsize=11)
    ax.legend(fontsize=7.5, loc="upper left", ncol=2)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig3_period_vs_m2_lower_landscape.png", dpi=300)
    plt.close(fig)

    # Fig 4: Clean sub-class mass distribution.
    fig, ax = plt.subplots(figsize=(8.0, 4.8), dpi=300)
    clean_df = df_u[df_u["final_bucket"].isin(ALL_BUCKETS[:2])]
    sub_order = ["MASSIVE_WD_1P2_1P4", "NEUTRON_STAR_1P4_2P2", "MASS_GAP_2P2_3P0", "BLACK_HOLE_GE_3P0"]
    sub_vals = [int((clean_df["sub_class"] == s).sum()) for s in sub_order]
    ax.bar(["Massive WD\n1.2–1.4 M☉", "Neutron Star\n1.4–2.2 M☉", "Mass Gap\n2.2–3.0 M☉", "Black Hole\n≥3.0 M☉"], sub_vals, color=["#6baed6", "#3182bd", "#fd8d3c", "#bd0026"], edgecolor="#222222", linewidth=0.6)
    for i, v in enumerate(sub_vals):
        ax.text(i, v + max(1, max(sub_vals) * 0.02), f"{v:,}", ha="center", va="bottom", fontsize=9, fontweight="bold")
    ax.set_ylabel("Clean unique hosts (B1 + B2)")
    ax.set_title("Clean Dark Compact Remnant Candidates by Mass Sub-Class", fontsize=11)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig4_clean_remnant_mass_subclasses.png", dpi=300)
    plt.close(fig)

    # Top-20 clean Astrometric/Joint vs Pure SB1_M1 target tables (m2_lower >= 1.4 Msun).
    def _mk_table(sub_df: pd.DataFrame) -> str:
        lines = [
            "| Gaia DR4 `source_id` | Method | Bucket | `m2_lower` (M☉) | `P` (d) | `e` | `M_G,0` | `F2/F1` |",
            "|---|---|---|---:|---:|---:|---:|---:|",
        ]
        for r in sub_df.head(20).to_dict("records"):
            lines.append(
                f"| `{r['source_id']}` | `{r['combination_method']}` | `{r['final_bucket']}` | "
                f"{_fmt(r.get('m2_lower'), 2)} | {_fmt(r.get('orbit_period_d'), 2)} | {_fmt(r.get('orbit_eccentricity'), 3)} | "
                f"{_fmt(r.get('abs_g_dered'), 2)} | {_fmt(r.get('f_ratio_eff_single_ms'), 2)} |"
            )
        return "\n".join(lines)

    top_ast_table = _mk_table(df_top[df_top["combination_method"].astype(str) != "SB1_M1"])
    top_sb1_table = _mk_table(df_top[df_top["combination_method"].astype(str) == "SB1_M1"])

    bch = js["bucket_counts_unique_hosts"]
    ov = js["cross_catalog_overlaps_unique_hosts"]
    report_txt = f"""# Color #23 — All-Sky Multi-Survey Audit of Gaia DR4 NSS Dark Remnant Candidates (`m2_lower >= 1.2 Msun`)

**Author:** Bustabad Alonso, Luis (`ORCID: 0009-0007-7015-0353`)

## Summary

- **Input universe:** `{js['n_solution_rows']:,}` solution rows / `{js['n_unique_hosts']:,}` unique `source_id`s from `gaiadr4.nss_masses WHERE m2_lower >= 1.2` (`{js['n_orphans_rescued']:,}` `in_gaia_source = False` orphans rescued via `all_source_astrometry` + `all_source_photometry`). Note: `nss_masses_supp` contains an additional `433` unique hosts with `m2_lower >= 1.2` outside this main-table census.
- **Survey coverage:** `{js['n_ztf_analyzed_hosts']:,}` unique hosts analyzed with unclipped SNAD ZTF DR light curves (`dec > -28°`, `G >= 12.5`), `{js['n_neowise_vetted_hosts']:,}` unique hosts vetted with 10.5-yr NEOWISE-R IR photometry.
- **5-Bucket counts (unique hosts):**
  - `{ALL_BUCKETS[0]}` (B1, ZTF `>=12` pts + glare-vetted): **`{bch.get(ALL_BUCKETS[0], 0):,}`**
  - `{ALL_BUCKETS[1]}` (B2, South, bright, or `<12` usable ZTF pts): **`{bch.get(ALL_BUCKETS[1], 0):,}`** (includes `{js.get('n_clean_ztf_eligible_lt12', 0):,}` ZTF-eligible hosts with `<12` usable ZTF points labeled `CLEAN_ZTF_ELIGIBLE_FEWER_THAN_12_POINTS`)
  - `{ALL_BUCKETS[2]}` (B3, needing spectra / provenance / glare / quality review): **`{bch.get(ALL_BUCKETS[2], 0):,}`**
  - `{ALL_BUCKETS[3]}` (B4, luminous companion / EB / triple): **`{bch.get(ALL_BUCKETS[3], 0):,}`**
  - `{ALL_BUCKETS[4]}` (B5, refuted / spurious / LPV / poor orbit): **`{bch.get(ALL_BUCKETS[4], 0):,}`**
- **Clean target lists:** `{js['clean_ns_massgap_bh_ge1p4_count']:,}` hosts with `m2_lower >= 1.4 Msun`, `{js['clean_massive_wd_1p2_1p4_count']:,}` hosts with `1.2 <= m2_lower < 1.4 Msun`.
  - `{js.get('n_clean_limited_phot_both', 0):,}` clean targets carry `limited_photometric_coverage_flag = True` (neither `>=12` ZTF points nor `>=6` clean NEOWISE-R visits).
  - `{js.get('n_clean_with_nss_mass_flag', 0):,}` clean targets carry a non-empty Gaia DR4 `nss_mass_flag` (`S`, `M`, `MA`, `MS`); `m1_ref`, `nss_mass_flag`, and `nss_masses_row_idx` are preserved in the exported CSVs.
- **DR3+DR4 cross-catalog overlaps (unique hosts):** `c011={ov.get('in_c011', 0):,}`, `c017={ov.get('in_c017', 0):,}`, `c019={ov.get('in_c019', 0):,}`, `c021={ov.get('in_c021', 0):,}`.

## Key Anti-Trap Safeguards & Caveats

1. **Significance-aware `fluxratio` posterior test:** Never vetoes on `NaN` (`ORBITAL_M1`: `1,891` rows inside `m2_lower >= 1.2 Msun`, vs. `7,520` without the mass cut, carry `fluxratio = NaN` yet `fluxratio_lower > 0.05`); requires `F > 0.05` and `SNR_F >= 3.0` for Bucket 4 (`{js['n_fluxratio_b4_rows']:,}` rows flagged).
2. **`ORBITAL_M1` orbit provenance guard (`CHECK_ORBITAL_M1_PROVENANCE`):** Prevents silently pairing an astrometric mass with a sibling `SB1` period (`3553144912618789504` moved `B2 -> B3`, `{js.get('n_orbital_m1_provenance_b3_rows', 0):,}` rows flagged).
3. **Unified per-band ZAMS(`m1_lower`) glare floor & eccentric periastron Roche:** Single-MS and equal-mass MS+MS pair hypotheses use the exact same primary reference independently at `585 nm` and `860 nm`. Added `r1_over_rl1_periastron = (R1/RL1)/(1-e)` and `roche_periastron_warn` (`{js.get('n_clean_roche_periastron_warn', 0):,}` clean eccentric `SB1_M1` binaries warranting periastron tidal review: `5713970515753010944`, `5614797453151031808`).
4. **Pure `SB1_M1` caveats & RVS transit selection:** `{js['n_sb1_missing_wobble_rows']:,}` rows flagged for missing astrometric wobble (`P >= 40 d`). Because `m2_lower` assumes `sin i = 1` and short-period `SB1_M1` orbits dominate the `m2_lower >= 3 Msun` subset (`49/68`, median `P = 11.91 d`), independent RV spectroscopy is required. High-eccentricity (`e >= 0.75`) `SB1_M1` fits can also shift by `>20%` when `rv_invalid_reason = 512` outlier-flagged RVS transits are excluded (e.g. `1948527504290088960`).
5. **Evolution from Color #21 (`c021` -> `c023`):** Of `114` shared `c021` sources, `18` stay in B1/B2, `1` promoted from B3 (`5476577876477650944`), `6` move from B1/B2 to B3 (`Gaia-BH2`/`24`/`25` DR3 neighbor blend, `Gaia-BH4` `GoF=7.9`, `Gaia-BH5` `sig=7.17`, `6907829587034411520` RV deficit), `Gaia-BH15` remains in B3, and all `68` refuted/spurious stay in B5.
6. **Pure `ORBITAL_M1` RVS scatter deficit:** `{js['n_rvs_deficit_rows']:,}` rows flagged via `vari_rad_vel_statistics`.
7. **ZTF eclipses & hierarchical triples:** `{js['n_ztf_eclipse_or_triple_rows']:,}` rows flagged using Trap #14/#15/#17/#18 checks.

## Top 20 Clean Astrometric / Joint Targets (`m2_lower >= 1.4 Msun`)

{top_ast_table}

## Top 20 Clean Pure `SB1_M1` Targets (`m2_lower >= 1.4 Msun`)

{top_sb1_table}

## Figures

![5-Bucket and Methods](../figures/fig1_dr4_nss_5bucket_and_methods.png)
![Host CMD](../figures/fig2_host_cmd_by_bucket.png)
![Period vs m2_lower](../figures/fig3_period_vs_m2_lower_landscape.png)
![Clean Sub-Classes](../figures/fig4_clean_remnant_mass_subclasses.png)
"""
    with FINAL_MD.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write(report_txt)

    # Canonical standalone README.md (identical to zenodo_release/README.md and ZIP README.md).
    readme_txt = f"""# Gaia DR4 All-Sky Multi-Survey Audit of NSS Dark Remnant Candidates (`m2_lower >= 1.2 Msun`, v1.0)

**Author:** Bustabad Alonso, Luis (`ORCID: 0009-0007-7015-0353`)  
**Color:** `#23` | **License:** CC BY 4.0 (data), MIT (code)

Complete all-sky multi-survey vetting of all **`{js['n_solution_rows']:,}`** solution rows (**`{js['n_unique_hosts']:,}`** unique `source_id`s, including `{js['n_orphans_rescued']:,}` `in_gaia_source = False` orphans) in `gaiadr4.nss_masses WHERE m2_lower >= 1.2`, cross-matched against 17 Gaia DR4 companion tables, IRSA Gaia DR3 `<= 30"` neighbor halos, AllWISE, AAVSO VSX (`VSX_INDEPENDENT` prioritized), 10.5-yr NEOWISE-R IR photometry, and unclipped SNAD ZTF DR light curves (`dec > -28°`, `G >= 12.5`).

## 5-Bucket Classification (Unique Hosts)

| Bucket | Unique Hosts | Notes |
|---|---:|---|
| `{ALL_BUCKETS[0]}` | {bch.get(ALL_BUCKETS[0], 0):,} | ZTF `>=12` pts + glare-vetted |
| `{ALL_BUCKETS[1]}` | {bch.get(ALL_BUCKETS[1], 0):,} | South, bright, or `<12` usable ZTF pts (`{js.get('n_clean_ztf_eligible_lt12', 0):,}` eligible w/ `<12` pts) |
| `{ALL_BUCKETS[2]}` | {bch.get(ALL_BUCKETS[2], 0):,} | Needs spectra / provenance (`CHECK_ORBITAL_M1_PROVENANCE`) / glare / quality review |
| `{ALL_BUCKETS[3]}` | {bch.get(ALL_BUCKETS[3], 0):,} | Luminous companion / EB / triple |
| `{ALL_BUCKETS[4]}` | {bch.get(ALL_BUCKETS[4], 0):,} | Refuted / spurious / LPV / poor orbit |

- **Clean Follow-Up Lists:** [`c023_clean_ns_massgap_bh_ge1p4_targets.csv`](data/processed/c023_clean_ns_massgap_bh_ge1p4_targets.csv) (`{js['clean_ns_massgap_bh_ge1p4_count']:,}` hosts) and [`c023_clean_massive_wd_1p2_1p4_targets.csv`](data/processed/c023_clean_massive_wd_1p2_1p4_targets.csv) (`{js['clean_massive_wd_1p2_1p4_count']:,}` hosts). Includes `nss_masses_row_idx`, `m1_ref`, `nss_mass_flag`, `r1_over_rl1_periastron`, `roche_periastron_warn`, and `limited_photometric_coverage_flag`.
- **Compact Unique-Host Ledger (Git-tracked):** [`c023_all_52289_unique_hosts_ledger.csv`](data/processed/c023_all_52289_unique_hosts_ledger.csv) (`{js['n_unique_hosts']:,}` unique hosts).
- **Full Tables (Zenodo Archive):** `color23_dr4_nss_remnants_master.csv` (`{js['n_solution_rows']:,}` solution rows) and `c023_unique_hosts_summary.csv` (`{js['n_unique_hosts']:,}` unique hosts), included inside `gaia_dr4_nss_dark_remnants_v1.0.zip` (all text files normalized to Unix LF line endings for byte-exact cross-platform SHA-256 verification).
- **Full Report:** [`reports/c023_final_report.md`](reports/c023_final_report.md).
- **Checksum Manifest:** `MANIFEST_SHA256.txt` inside the release archive.
"""
    with README_MD.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write(readme_txt)
    print(f"[Phase 3] Generated 4 PNGs, {FINAL_MD.name}, and {README_MD.name}.", flush=True)


if __name__ == "__main__":
    main()
