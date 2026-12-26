# 100 pc White Dwarf Infrared Excess Companion Catalog & Cool-Regime Census (v1.1)
# Catálogo Complementario de Desmezclado y Censo de Excesos Infrarrojos en Enanas Blancas a 100 pc (v1.1)

**Author / Autor:** Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)  
**License / Licencia:** CC-BY 4.0  
**Related Work / Trabajo relacionado:** Companion value-added deblending, proper-motion, and time-domain layer for Murillo-Ojeda et al. (2026, *A&A*, `arXiv:2602.10070`), plus cool-regime extension; part of the same open-data series as Color #1 (`10.5281/zenodo.25327086`).

---

## English Overview (v1.1)
Version `v1.1` completes the full 18-slice **ESA Gaia DR3 100 pc white dwarf parent census (`N = 22,932` unique WDs; `in_v1_0_16385` provenance flag preserved)** with full query provenance (`data/c002_query_provenance.json`), bundles the full master catalog (`data/master_100pc_wds.csv`), preserves all 64-bit IDs (`source_id`, `ls_id`, `brickid`, `objid`, `ref_id`) as exact integer strings, and frames excess incidence fractions explicitly as footprint- and selection-conditioned scenarios inside the LS-DR10 Tractor coverage.

1. **Block 1 — Value-Added Deblending & Time-Domain Companion Layer (`data/block1_murillo2026_audit.csv`, `data/block1_ls_wise_variability.csv`):**
   Complements all 456 sources of Murillo-Ojeda et al. (2026) with forced optically deblended unWISE photometry from **DESI Legacy Survey DR10 (`ls_dr10.tractor`, `ls_dr10.wise`)**, **Gaia DR3 vs. CatWISE2020 proper-motion consistency**, **10.5-year NEOWISE-R (2014–2024)** light curves & astrometric centroid-drift tests, and **ZTF DR** optical time series.
2. **Block 2 — Cool 100 pc White Dwarf Discovery Zone (`data/block2_cool_wd_candidates.csv`, `data/block2_cool_wd_rejected_contaminants.csv`, `data/block2_ultracool_beyond_locus.csv`, `data/block2_high_ruwe_candidates.csv`):**
   Explores the cool clean 100 pc WDs (`BP - RP >= 0.86`) outside Murillo-Ojeda et al. (2026) and high-`RUWE >= 1.4` astrometric binaries, exposing **WD J102203.66+824310.00** (`Gaia DR3 1146403741412820864`) as a moving-WD chance alignment via NEOWISE centroid drift.

## Resumen en Español (v1.1)
La versión `v1.1` completa el censo íntegro de las **22.932 enanas blancas a 100 pc en Gaia DR3** (18/18 franjas ESA TAP, con trazabilidad completa en `data/c002_query_provenance.json`, tabla maestra completa `data/master_100pc_wds.csv` y bandera `in_v1_0_16385`), preserva todos los identificadores de 64 bits como enteros exactos, y expresa las fracciones de exceso infrarrojo explícitamente como escenarios condicionados a la huella de `LS-DR10 Tractor` y a la selección fotométrica.

---

## Archive Contents / Contenido
- `reports/color2_final_report.md`, `reports/color2_phase1_report.md`, `reports/color2_phase1_summary.json`, `reports/color2_phase2_summary.json`
- `data/master_100pc_wds.csv` (full 22,932-WD 100 pc census + M26/controls)
- `data/c002_query_provenance.json` (18-slice ESA Gaia DR3 ADQL provenance & SHA-256)
- `data/empirical_ir_locus.csv`, `data/block1_murillo2026_audit.csv`, `data/block2_cool_wd_candidates.csv`, `data/block2_cool_wd_rejected_contaminants.csv`, `data/block2_ultracool_beyond_locus.csv`, `data/block2_high_ruwe_candidates.csv`, `data/phase2_vetting_master.csv`, `data/block1_ls_wise_variability.csv`
- `figures/fig1..fig4` & `figures/cutouts/`
- `src/` & `tests/`
