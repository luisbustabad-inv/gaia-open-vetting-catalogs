# Independent Multi-Survey Vetting of High-Galactic-Latitude (|b| > 35 deg) Gaia DR3 ML YSO Candidates (v1.0)
# Auditoría Independiente de las 533 «Estrellas Bebé» (YSO) de Gaia DR3 Lejos de la Vía Láctea (v1.0)

**Author / Autor:** Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)  
**License / Licencia:** CC-BY 4.0  
**Related Work / Trabajo relacionado:** Companion vetting catalog to Rimoldini et al. (2023, *A&A* 674, A14) and Marton et al. (2023, *A&A* 674, A21); fifth open-data catalog in the same series as Color #1 (`10.5281/zenodo.25327086`), Color #2 (`10.5281/zenodo.25382203`), Color #3 (`10.5281/zenodo.25458152`), and Color #4 (`10.5281/zenodo.25482491`).

---

## English Overview
This reproducible, unit-tested open-data catalog simplifies all **533** high-Galactic-latitude (`|b| > 35 deg`, `dec > -28 deg`) variable Young Stellar Object (`YSO`) candidates from the **Gaia DR3** machine-learning classifier (`517/533` = `97.0%` unvetted `"Gaia DR3 ..."` auto-copies in AAVSO VSX) into **5 clear buckets** using Gaia DR3, AllWISE, DESI Legacy Survey (DR10-South + DR9-North) Tractor photometry, direct `unWISE W3` sub-pixel centroiding, 10.5-year NEOWISE-R light curves, and 6-year ZTF DR periodicity/variability analysis:

- `CONFIRMED_DISK_YSO_CANDIDATE`: **11** (2.1%)
- `FALSE_POSITIVE_PERIODIC_OR_EB`: **31** (5.8%)
- `DISKFREE_ELEVATED_IRREGULAR_OR_UNVETTED`: **233** (43.7%)
- `DISKFREE_MULTIPLE_OR_FIELD_STAR`: **206** (38.6%)
- `FALSE_POSITIVE_FLAT_OR_BLENDED_IR`: **52** (9.8%)

Validated against **11** real faint M-dwarf disk hosts in Upper Sco (`11/11` `unWISE W3` centroids `<= 1.4"`, `0` above `2.0"`).

## Resumen en Español
Este catálogo abierto y reproducible limpia y clasifica en **5 cajas sencillas** las **533 supuestas «estrellas bebé» (YSO)** que el clasificador automático de **Gaia DR3** situó muy lejos de la Vía Láctea (`|b| > 35°`, `dec > -28°`), incluyendo tablas CSV, 4 figuras, informe completo y código con tests unitarios.
