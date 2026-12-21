# 100 pc White Dwarf Infrared Excess Companion Catalog & Cool-Regime Census (v1.0)
# Catálogo Complementario de Desmezclado y Censo de Excesos Infrarrojos en Enanas Blancas a 100 pc (v1.0)

**Author / Autor:** Bustabad Alonso, Luis  
**License / Licencia:** CC-BY 4.0  
**Related Work / Trabajo relacionado:** Companion value-added deblending, proper-motion, and time-domain layer for Murillo-Ojeda et al. (2026, *A&A*, `arXiv:2602.10070`), plus cool-regime extension; part of the same open-data series as Color #1 (`10.5281/zenodo.25327086`).

---

## English Overview
This open-data release provides a unit-tested, reproducible value-added companion catalog and cool-white-dwarf discovery census across the **Gaia DR3 100 pc white dwarf population** (`N = 16,385` base WDs; `3,289` cool clean WDs with `BP - RP >= 0.86`; `304` high-`RUWE >= 1.4` WDs):

1. **Block 1 — Value-Added Deblending & Time-Domain Companion Layer (`data/block1_murillo2026_audit.csv`, `data/block1_ls_wise_variability.csv`):**
   Complements all 456 sources of Murillo-Ojeda et al. (2026) with forced optically deblended unWISE photometry from **DESI Legacy Survey DR10 (`ls_dr10.tractor`, `ls_dr10.wise`)**, **Gaia DR3 vs. CatWISE2020 proper-motion consistency**, **10.5-year NEOWISE-R (2014–2024)** light curves & astrometric centroid-drift tests, and **ZTF DR** optical time series for follow-up prioritization, incidence refinement, and empirical corroboration of the authors' caution on cool `non-DA` atmospheric models.
2. **Block 2 — Cool 100 pc White Dwarf Discovery Zone (`data/block2_cool_wd_candidates.csv`, `data/block2_cool_wd_rejected_contaminants.csv`, `data/block2_ultracool_beyond_locus.csv`, `data/block2_high_ruwe_candidates.csv`):**
   Explores the `3,289` cool clean 100 pc WDs (`BP - RP >= 0.86`) outside Murillo-Ojeda et al. (2026), quantifies an ~82% CatWISE-apparent false-positive rejection rate via Tractor + PM, presents **5 visually vetted surviving cool-WD IR excess candidates** (including 2 comoving WD+M/L binaries and 2 isolated single-track excesses), documents 1 bright-star PSF-wing rejection, and exposes **WD J102203.66+824310.00** (`Gaia DR3 1146403741412820864`) as a moving-WD chance alignment via NEOWISE centroid drift.

## Resumen en Español
Este paquete de datos abiertos ofrece un catálogo complementario reproducible y probado unitariamente sobre las **16.385 enanas blancas a 100 pc de Gaia DR3**, combinando desmezclado óptico `LS-DR10 Tractor`, consistencia de movimiento propio `Gaia vs. CatWISE2020`, curvas de luz y deriva astrométrica de centroide en **10,5 años de NEOWISE-R (2014–2024)** y variabilidad óptica en **ZTF DR**. Añade una capa ortogonal de priorización y validación sobre las 456 fuentes de Murillo-Ojeda et al. (2026) (Bloque 1) y realiza el primer censo desmezclado del territorio frío (`BP - RP >= 0.86`, 3.289 estrellas, Bloque 2A) más binarias astrométricas de alto `RUWE` (Bloque 2B).

---

## Archive Contents & Column Dictionary / Contenido y Diccionario de Columnas

- `reports/color2_final_report.md`: Complete bilingual-abstract scientific report with full cut-flows and interpretation.
- `reports/color2_phase1_report.md`, `reports/color2_phase1_summary.json`, `reports/color2_phase2_summary.json`: Machine-readable pipeline summaries.
- `data/empirical_ir_locus.csv`: Binned empirical photospheric cooling loci (`ls_gw1`, `ls_gw2`, `ls_w1w2`, `cw_gw1`, `cw_gw2`, `cw_w1w2`) with `median`, `sigma_mad`, `sigma_intrinsic`, and `upper_sigma` (84th-percentile tail).
- `data/block1_murillo2026_audit.csv`: All 456 Murillo-Ojeda+26 sources with `audit_class`, `sigma_*_ls`, `fracflux_w1/w2`, `pm_verdict`, and 6-arcsec LS-DR10 neighbor counts (`n_opt_neighbors_6arcsec`, `nearest_neighbor_arcsec`).
- `data/block2_cool_wd_candidates.csv`: Automated Tier 1 & Tier 3 cool-WD IR excess candidates (`sigma_gw1_ls_upper`, `sigma_gw2_ls_upper`, `fracflux_w1/w2`, `pm_verdict`, neighbor audit).
- `data/block2_cool_wd_rejected_contaminants.csv`: Apparent CatWISE `>=4 sigma` cool excesses rejected by Tractor deblending or proper-motion consistency.
- `data/block2_ultracool_beyond_locus.csv`: 162 ultracool WDs with `BP - RP > 1.50` preserved without empirical extrapolation.
- `data/block2_high_ruwe_candidates.csv`: Block 2B high-`RUWE >= 1.4` clean-`C*` audit output.
- `data/phase2_vetting_master.csv`: Master Phase 2 table (`138` stars: 5 positive controls + 29 Block 2A + 108 Block 1 confirmed) with full `ls_dr10.wise`, 10.5-year `NEOWISE-R` (`neo_chi2_red_w1`, `neo_stetson_j`, `neo_slope_w1_mag_yr`, `neo_f_comoving`, `neo_late_lag_arcsec`, `neo_ir_variable`), `ZTF DR` (`ztf_chi2_red_g/r`, `ztf_best_period_d`, `ztf_opt_variable`), verified `lit_name`/`lit_class`, and `final_vetting_status`.
- `data/block1_ls_wise_variability.csv`: 17-epoch unWISE (`ls_dr10.wise`) variability summary across all 328 LS-DR10 Block 1/2/control targets.
- `figures/fig1..fig4`: Publication figures; `figures/cutouts/`: Annotated `[Optical LS-DR10 | Infrared unWISE NEO7]` verification stamps.
- `src/` & `tests/`: Complete reproducible pipeline scripts (`step1`..`step5`) and unit tests (`tests/test_wd_ir_math.py`).

## Reproduction / Reproducción
```bash
pytest -v tests/test_wd_ir_math.py
python src/step1_fetch_catalogs.py
python src/step2_calibrate_and_select.py
python src/step3_variability_and_vetting.py
python src/step4_report_and_figures.py
```
