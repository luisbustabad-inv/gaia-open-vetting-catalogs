# Independent Multi-Survey Vetting Catalog of Theissen & West (2017) Extreme Mid-IR Excess M-Dwarf Candidates (v1.0)
# Auditoría Independiente del Catálogo de Excesos Infrarrojos Extremos en Enanas M de Theissen & West (2017) (v1.0)

**Author / Autor:** Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)  
**License / Licencia:** CC-BY 4.0  
**Related Work / Trabajo relacionado:** Independent multi-survey vetting companion to Theissen & West (2017, *AJ* 153, 165); fourth open-data catalog in the same series as Color #1 (`10.5281/zenodo.25327086`), Color #2 (`10.5281/zenodo.25382203`), and Color #3 (`10.5281/zenodo.25458152`).

---

## English Overview
This reproducible, unit-tested open-data catalog simplifies all **584** low-mass field star extreme mid-infrared (`W3`, 12 um) excess candidates from Theissen & West (2017) into **five clear vetting buckets** using **Gaia DR3**, **DESI Legacy Survey DR10-South + DR9-North Tractor** forced photometry, **CatWISE2020** proper motions, **direct `unWISE W3` (12 um) sub-pixel centroiding** (epoch 2010.4), **ZTF DR** optical light curves, and **10.5-year NEOWISE-R** light curves:

- `GOLD_CLEAN_WARM_IR_CANDIDATE`: **184** (31.5%) — `144` quiet MS, `40` variable/young/binary
- `FALSE_POSITIVE_GALAXY_OR_BLEND`: **352** (60.3%)
- `FALSE_POSITIVE_OFFSET_W3_UNSEEN_BG`: **23** (3.9%)
- `FALSE_POSITIVE_W3_VANISHES_OR_ARTIFACT`: **8** (1.4%)
- `NON_MDWARF_OR_OUTSIDE_COVERAGE`: **17** (2.9%)

Validated against **11** real faint M-dwarf disk hosts in Upper Sco (Luhman & Mamajek 2012): `10/11` `W3` excess survival and max `unWISE W3` centroid offset `<= 1.4"` (`0` above `2.0"`).

## Resumen en Español
Este catálogo abierto y reproducible simplifica las **584 enanas rojas** con excesos extremos en infrarrojo medio de *Theissen & West (2017)* en **5 grupos claros**, separando las candidatas limpias de las galaxias y fuentes vecinas visibles e invisibles que contaminaban el haz de `6.5"` de WISE. Incluye las tablas CSV completas, 4 figuras, el informe en castellano (con abstract en inglés) y el código con pruebas unitarias.

---

## Archive Contents / Contenido del Archivo
- `reports/color4_final_report.md`: Bilingual-abstract scientific report (Spanish main text + English abstract).
- `reports/color4_phase2_summary.json`: Machine-readable Phase 2 summary.
- `data/color4_tw17_master.csv`: Master 584-row vetting table with Phase 1 + Phase 2 flags, `final_bucket`, `final_reason`, `gold_subtype`, LS Tractor photometry, `unWISE W3` centroid offsets, ZTF DR & NEOWISE-R variability metrics, and Gaia DR3 astrometry.
- `data/color4_controls_master.csv`: 15 Upper Sco faint M-dwarf disk positive controls.
- `figures/fig1..fig4`: Publication figures including the `[Optical LS | unWISE W3]` proof gallery.
- `src/` & `tests/`: Complete reproducible pipeline (`step1`..`step4`, `debris_vetting_math.py`, `upload_to_zenodo.py`) and unit tests (`tests/test_debris_vetting_math.py`).
