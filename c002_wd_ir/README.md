# Color #2 — 100 pc White Dwarf IR Excess Companion Catalog & Cool-Regime Census (`v1.1`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))  
**Zenodo DOI:** [10.5281/zenodo.25382203](https://doi.org/10.5281/zenodo.25382203) (`v1.0` published · `v1.1` ready)  
**Licenses:** Code under [MIT](../LICENSE) · Data, reports & figures under **CC-BY 4.0**

---

## Overview

A reproducible, unit-tested companion catalog providing a value-added **DESI Legacy Survey DR10 Tractor deblending**, **Gaia DR3 vs. CatWISE2020 proper-motion consistency**, **10.5-year NEOWISE-R (2014–2024) variability & centroid-drift**, and **ZTF DR** vetting layer for **all 456** infrared-excess 100 pc white dwarfs in Murillo-Ojeda et al. (2026), while extending the census across the **complete 18-slice ESA Gaia DR3 100 pc population (`N = 22,932` unique WDs; `in_v1_0_16385` preserved)** — including **`4,406` cool clean WDs** (`BP-RP ≥ 0.86`, `2,976` inside LS-DR10, **`12` `Tier1_Gold_DualBand`**, **`42/44` = `95.5%` apparent CatWISE `≥4σ` rejected**) and **`489` high-RUWE WDs** (`RUWE ≥ 1.4`). Excess incidence fractions are framed explicitly as footprint- and selection-conditioned scenarios inside LS-DR10.

![Empirical 100 pc WD Cooling Loci and Cool-Regime Candidates](figures/fig1_empirical_cooling_locus_and_candidates.png)
![Block 1 Complementary LS-DR10 Deblending and PM Audit](figures/fig2_block1_murillo2026_deblending_audit.png)

---

## Key Outputs & Reports

- Final & Phase 1 reports: [reports/color2_final_report.md](reports/color2_final_report.md) · [reports/color2_phase1_report.md](reports/color2_phase1_report.md)
- Primary catalogs in `data/processed/`:
  - `block1_murillo2026_audit.csv` (**456 rows**, 194 cols) — Tractor deblending, `fracflux_w1`/`w2`, `pm_verdict`, and `audit_class` for every Murillo-Ojeda et al. (2026) target.
  - `phase2_vetting_master.csv` (**146 rows**) — NEOWISE-R 10.5-year variability (`neo_chi2_red_w1`, `neo_stetson_j`), centroid-drift (`neo_f_comoving`, `neo_late_lag_arcsec`), ZTF metrics, and `final_vetting_status`.
  - `c002_query_provenance.json` — full 18-slice ESA Gaia DR3 ADQL provenance & SHA-256 checksum.
  - `empirical_ir_locus.csv`, `block2_cool_wd_candidates.csv`, `block2_cool_wd_rejected_contaminants.csv`, `block2_ultracool_beyond_locus.csv`, `block2_high_ruwe_candidates.csv`.
  - *Note:* the full `22,933`-row table `master_100pc_wds.csv` is excluded from Git (see root [`.gitignore`](../.gitignore)) and archived inside the Zenodo `v1.1` release ZIP.

---

## Code Guide (`src/` & `tests/`)

| File | Role |
|---|---|
| `src/wd_ir_math.py` | Pure deterministic math: nanomaggy→AB/Vega conversions, Riello `C*`, proper-motion consistency, empirical cooling loci, Stetson `J`, NEOWISE visit binning & centroid-drift test. |
| `src/step1_fetch_catalogs.py` | Downloads/caches SVO `wdw7`, Gaia DR3 100 pc WDs, LS-DR10 Tractor, and CatWISE2020 (with high-PM fallbacks). |
| `src/step2_calibrate_and_select.py` | Fits empirical cooling loci, validates 5/5 known dusty WD controls, classifies Block 1, selects tiered Block 2 candidates. |
| `src/step3_variability_and_vetting.py` | Fetches `ls_dr10.wise`, 10.5-year NEOWISE-R, ZTF DR, SIMBAD, and generates dual optical/IR cutouts. |
| `src/step4_report_and_figures.py` | Produces `fig1`–`fig4` and `reports/color2_final_report.md`. |
| `src/step5_build_zenodo_release.py` & `src/upload_to_zenodo.py` | SHA-256-verified Zenodo release bundler & draft uploader. |

Run unit tests (8 offline tests):

```bash
pytest c002_wd_ir/tests -q
```

---

## Resumen en Español

Añade una capa complementaria de desmezclado óptico (**LS-DR10 Tractor**), movimiento propio (**Gaia vs. CatWISE2020**) y variabilidad infrarroja de **10,5 años (NEOWISE-R)** sobre las **456 enanas blancas** de Murillo-Ojeda et al. (2026), y completa en **`v1.1`** el censo íntegro de las **22.932 enanas blancas a 100 pc de Gaia DR3** (18/18 franjas ESA TAP, **4.406 enanas blancas frías** `BP-RP ≥ 0,86`, `12` candidatas `Tier1_Gold_DualBand`, rechazo del `95,5 %` de aparentes excesos CatWISE `≥4σ`).
