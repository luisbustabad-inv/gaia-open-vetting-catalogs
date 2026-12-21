# Independent Multi-Survey Vetting of Nearby (d <= 500 pc) Gaia DR3 ML Cataclysmic Variable Candidates (v1.0)
# Auditoría Independiente de las 437 «Variables Cataclísmicas» (CV) Cercanas de Gaia DR3 (v1.0)

**Author / Autor:** Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)  
**License / Licencia:** CC-BY 4.0  
**Related Work / Trabajo relacionado:** Companion vetting catalog to Rimoldini et al. (2023, *A&A* 674, A14) and Ritter & Kolb (2003, *A&A* 404, 301); sixth open-data catalog in the same series as Color #1 (`10.5281/zenodo.25327086`), Color #2 (`10.5281/zenodo.25382203`), Color #3 (`10.5281/zenodo.25458152`), Color #4 (`10.5281/zenodo.25482491`), and Color #5 (`10.5281/zenodo.25485637`).

---

## English Overview
This reproducible, unit-tested open-data catalog simplifies all **437** nearby (`d <= 500 pc`, `dec > -28 deg`, `G >= 13.0`, `parallax/err >= 5`) Gaia DR3 machine-learning Cataclysmic Variable (`CV`) candidates into **5 clear buckets** using unclipped dual-band **ZTF DR** light curves, **Gaia DR3**, **AAVSO VSX**, **Ritter & Kolb**, **GALEX AIS UV**, and **DESI Legacy Survey** Tractor photometry:

- `CONFIRMED_CV_ERUPTIVE_OR_STATE_CHANGER`: **292** (66.8%)
- `CANDIDATE_CV_VALLEY_VARIABLE`: **87** (19.9%)
- `NON_CV_MS_EB_ROTATOR_OR_FLARE`: **2** (0.5%)
- `FALSE_POSITIVE_FLAT_BLENDED_OR_EXTENDED`: **28** (6.4%)
- `INSUFFICIENT_ZTF_DATA`: **28** (6.4%)

Ground-truth validation (ZTF >= 30 epochs): **299/300 (99.7%)** known CV recovery; all **7** VSX "non-CV" entries with ZTF >= 30 sit deep in the CV valley (delta_mg = +1.8 to +7.2 mag: 2 EA/WD pre-CVs + 5 deep-valley variables warranting VSX review; 0/7 rejected as MS/flat).

## Resumen en Español
Este catálogo abierto y reproducible revisa una por una las **437 candidatas cercanas a variables cataclísmicas (`CV`)** de **Gaia DR3** (`d ≤ 500 pc`) con 6 años de curvas reales de **ZTF DR** (sin recortar estallidos), **Ritter & Kolb**, **GALEX UV**, **Legacy Survey** y **VSX**, simplificándolas en **5 cajas fáciles de usar**.
