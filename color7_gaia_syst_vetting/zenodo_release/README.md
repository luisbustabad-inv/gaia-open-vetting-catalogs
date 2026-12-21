# Independent Multi-Survey Vetting of Gaia DR3 ML Symbiotic Star Candidates (v1.0)
# Auditoría Independiente de las 302 Estrellas Simbióticas (`SYST`) de Gaia DR3 (v1.0)

**Author / Autor:** Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)  
**License / Licencia:** CC-BY 4.0  
**Related Work / Trabajo relacionado:** Companion vetting catalog to Rimoldini et al. (2023), Akras et al. (2019), and Merc et al. (2019); seventh open-data catalog in the same series as Colors #1–#6 (`10.5281/zenodo.25327086`, `25382203`, `25458152`, `25482491`, `25485637`, `25495738`).

---

## English Overview
This reproducible, unit-tested open-data catalog vets all **302** ZTF-visible (`dec > -28 deg`) Gaia DR3 machine-learning Symbiotic Star (`SYST`) candidates into **5 clear buckets** using unclipped **ZTF DR** light curves (`0` download errors), **10.5-year NEOWISE-R** (`0` download errors), **AllWISE + 2MASS**, **GALEX AIS UV**, **DESI Legacy Survey**, **Akras et al. (2019)**, **Belczynski et al. (2000)**, and **AAVSO VSX**:

- `CONFIRMED_OR_STRONG_SYMBIOTIC`: **155** (51.3%)
- `CANDIDATE_SYMBIOTIC_NEEDS_SPEC`: **63** (20.9%)
- `LIKELY_LPV_MIRA_OR_SR_CONTAMINANT`: **55** (18.2%)
- `FALSE_POSITIVE_FLAT_BLENDED_OR_UNVETTED`: **26** (8.6%)
- `NON_SYMBIOTIC_SHORT_PERIOD_OR_HOT`: **3** (1.0%)

Ground-truth validation: **137/137** known symbiotics preserved; **34/44 (77.3%)** VSX LPV/Mira contaminants separated; **15** unvetted outburst giants highlighted for spectroscopy.

## Resumen en Español
Catálogo abierto y reproducible que revisa una por una las **302 candidatas visibles desde ZTF a estrellas simbióticas (`SYST`)** de **Gaia DR3**, separando simbióticas confirmadas/fuertes, candidatas pendientes de espectroscopía, pulsantes **Mira/SR** y falsos positivos.
