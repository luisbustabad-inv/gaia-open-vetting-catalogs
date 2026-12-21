# Independent ZTF DR Vetting & Period-Cleaning Catalog of Nearby (d <= 200 pc) Gaia DR3 Eclipsing Binary Candidates (v1.0)
# Limpieza y Clasificación Independiente con ZTF DR de las 456 Candidatas a Binarias Eclipsantes Cercanas de Gaia DR3 (v1.0)

**Author / Autor:** Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)  
**License / Licencia:** CC-BY 4.0  
**Related Work / Trabajo relacionado:** Independent ZTF DR vetting companion to Mowlavi et al. (2023, *A&A* 674, A16) and Holl et al. (2023, *A&A* 674, A25); third open-data catalog in the same series as Color #1 (`10.5281/zenodo.25327086`) and Color #2 (`10.5281/zenodo.25382203`).

---

## English Overview
This reproducible, unit-tested open-data catalog simplifies all **456 nearby (`d <= 200 pc`, `parallax/err >= 10`, `dec > -28 deg`, `G >= 13.0`) Gaia DR3 `vari_eclipsing_binary` candidates** into **five clear vetting labels** using unclipped **ZTF DR** light curves (`catflags == 0`, epoch-propagated matching `<= 2.0"`, mid-exposure `BJD_TDB`), Gaia close-neighbor counts (`< 6"`), Holl et al. (2023) scan-angle indicators, and cross-matches against **AAVSO VSX** and **Chen et al. (2020) ZTF**:

- `CONFIRMED_EB_EXACT_PERIOD`: **106**
- `CONFIRMED_EB_PERIOD_CORRECTED`: **78**
- `VARIABLE_NON_EB_OR_AMBIGUOUS`: **29**
- `FALSE_POSITIVE_FLAT_OR_BLENDED`: **145**
- `INSUFFICIENT_ZTF_DATA`: **98**

Validated against independent non-Gaia VSX entries (`81/83` period agreement exact or `2x/0.5x`) and Chen et al. (2020) ZTF (`33/38` exact).

## Resumen en Español
Este catálogo abierto y reproducible simplifica las **456 candidatas a binarias eclipsantes de Gaia DR3 más cercanas (`d <= 200 pc`) visibles desde ZTF** en **5 etiquetas limpias**, tras comprobar que la mayoría de entradas en VSX eran copias automáticas sin verificar. Incluye todas las tablas CSV, 4 figuras, el informe completo y el código con pruebas unitarias.

---

## Archive Contents / Contenido del Archivo
- `reports/color3_final_report.md`: Bilingual-abstract scientific report (Spanish main text + English abstract).
- `reports/color3_phase1_summary.json`, `reports/color3_phase2_summary.json`: Machine-readable summaries.
- `data/color3_eb_vetting_master.csv`: Master 456-row vetting table with `vetting_class`, `vetting_reason`, `gaia_period_d`, `final_period_d`, `period_rel`, `possible_equal_minima_2x_alias`, `gaia_r2`, `final_r2`, `ztf_n_zr/zg`, `prim_chi2_red`, close-neighbor counts, Holl+23 flags, and VSX/Chen20 cross-matches.
- `data/gaia_neighbors_6arcsec.csv`: Close Gaia DR3 neighbor counts (`<2"`, `<3"`, `<6"`) and magnitudes.
- `data/vsx_xmatch.csv`, `data/chen2020_ztf_xmatch.csv`: Independent AAVSO VSX and Chen+2020 ZTF cross-match tables.
- `figures/fig1..fig4`: Publication figures.
- `src/` & `tests/`: Complete reproducible pipeline (`step1`..`step4`, `eb_vetting_math.py`, `upload_to_zenodo.py`) and unit tests (`tests/test_eb_vetting_math.py`).

## Reproduction / Reproducción
```bash
pytest -v tests/test_eb_vetting_math.py
python src/step1_fetch_catalogs.py
python src/step2_ztf_vetting.py
python src/step3_report_and_figures.py
```
