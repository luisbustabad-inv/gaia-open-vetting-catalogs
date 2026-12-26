# Color #3 — Nearby (`d ≤ 200 pc`) Gaia DR3 Eclipsing Binary Vetting (`v1.1`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))  
**Zenodo DOI:** [10.5281/zenodo.25458152](https://doi.org/10.5281/zenodo.25458152) (`v1.0` published · `v1.1` ready for `--new-version`)  
**Licenses:** Code under [MIT](../LICENSE) · Data, reports & figures under **CC-BY 4.0**

---

## Overview

Audits **all 456** nearby (`d ≤ 200 pc`, `parallax/error ≥ 10`, `dec > -28°`, `G ≥ 13.0`) **Gaia DR3** `vari_eclipsing_binary` candidates (Mowlavi et al. 2023) using unclipped dual-band **ZTF DR** light curves and **AAVSO VSX / Chen et al. (2020)** benchmarks:

| Vetting Class | Count | % |
|---|---:|---:|
| `CONFIRMED_EB_EXACT_PERIOD` | **110** | 24.1% |
| `CONFIRMED_EB_PERIOD_CORRECTED` | **75** | 16.4% |
| `VARIABLE_NON_EB_OR_AMBIGUOUS` | **28** | 6.1% |
| `FALSE_POSITIVE_FLAT_OR_BLENDED` | **145** | 31.8% |
| `INSUFFICIENT_ZTF_DATA` | **98** | 21.5% |

- **Benchmark validation:** **`81/83`** period agreement (exact or `2×/0.5×`) with independent AAVSO VSX controls and **`34/38`** exact agreement with Chen et al. (2020).
- **`v1.1` Upgrades:** Symmetric `2× P_Gaia` guard + secondary-band coherence check restoring **`4463909564008041472` (`ASAS J182611+1212.6`)** to `0.412449 d` (`CONFIRMED_EB_EXACT_PERIOD`, matching `P_VSX = 0.412449 d` exactly with secondary `zg` `R² = 0.573`), plus explicit `ztf_morphology_class`, `has_distinct_ztf_eclipse_dip`, and `sec_r2_at_p/2p/05p` diagnostic columns.

![Color #3 Vetting Overview and Global Ranking](figures/fig1_vetting_overview_and_ranking.png)
![Color #3 Period Corrections Showcase](figures/fig2_period_corrections_showcase.png)

---

## Key Outputs & Reports

- Full report: [reports/color3_final_report.md](reports/color3_final_report.md)
- Primary catalog: `data/processed/color3_eb_vetting_master.csv` (**456 rows**, 144 cols) — includes Gaia astrometry/ranking, ZTF best period & `R²`, `vetting_class`, `vetting_reason`, and VSX / Chen (2020) cross-matches.

---

## Code Guide (`src/` & `tests/`)

| File | Role |
|---|---|
| `src/eb_vetting_math.py` | Pure math: period-ratio classification (`EXACT`, `2X`, `0.5X`, `DAY_ALIAS`), harmonic/odd-even eclipse scoring, 5-bucket `classify_eb`. |
| `src/step1_fetch_catalogs.py` | Queries Gaia DR3 nearby EBs, neighbors, AAVSO VSX, and Chen et al. (2020). |
| `src/step2_ztf_vetting.py` | Downloads ZTF DR light curves, runs blind LS/BLS + Gaia-period tests, writes master CSV. |
| `src/step3_report_and_figures.py` | Generates `fig1`–`fig4` and `reports/color3_final_report.md`. |
| `src/step4_build_zenodo_release.py` & `src/upload_to_zenodo.py` | SHA-256-verified Zenodo release bundler & draft uploader. |

Run unit tests (12 offline tests):

```bash
pytest c003_gaia_eb_vetting/tests -q
```

---

## Resumen en Español

Revisa con curvas reales de **ZTF DR** las **456 candidatas cercanas (`d ≤ 200 pc`) a binarias eclipsantes** de **Gaia DR3**, separando **110** con periodo exacto, **75** con periodo corregido, **28** variables ambiguas/no-EB, **145** falsas alarmas planas o mezcladas y **98** sin suficientes datos en ZTF (`v1.1` listo para actualizar en Zenodo).
