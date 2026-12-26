# Color #4: Auditoría Independiente del Catálogo de Excesos Infrarrojos Extremos en Enanas M de *Theissen & West (2017)* (N = 584)

**Autor:** Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)  
**Licencia:** CC-BY 4.0  
**Serie:** Cuarto catálogo abierto de limpieza y clasificación reproducible (tras Color #1 `10.5281/zenodo.25327086`, Color #2 `10.5281/zenodo.25382203` y Color #3 `10.5281/zenodo.25458152`).

---

## Abstract (English)

We present an independent, reproducible, multi-survey vetting catalog simplifying all **584** low-mass field star extreme mid-infrared (`W3`, 12 um) excess candidates from Theissen & West (2017, *AJ* 153, 165) using **Gaia DR3** (`584/584`), **DESI Legacy Survey DR10-South + DR9-North Tractor** forced photometry (`568/584`: `335` DR10-South, `233` DR9-North), **CatWISE2020** proper motions (`584/584`), **direct `unWISE W3` (12 um) sub-pixel image centroiding** propagated to epoch 2010.4 (`207` cutouts), **ZTF DR** optical light curves (`201` with ≥30 epochs), and **10.5-year NEOWISE-R** light curves (`184` with ≥6 visits). Only **184 / 584 (31.5%)** survive all spatial, deblending, astrometric, and `W3` centroiding checks (`144` quiet main-sequence M dwarfs and `40` variable, young/elevated, or astrometric-binary candidates). The remaining candidates decompose cleanly into **352 (60.3%)** optical/Tractor galaxy or neighbor blends, **23 (3.9%)** shifted `unWISE W3` centroids (`> 2.0"` and `> 4σ`) indicative of unseen background contaminants (median offset `3.63"`, max `9.0"`), **8 (1.4%)** cases where the `W3` excess vanishes or is an artifact, and **17 (2.9%)** distant giants or sources outside Legacy Survey coverage. Validated against **11** real faint M-dwarf disk hosts in Upper Sco (Luhman & Mamajek 2012), the `W3` excess survives in **`10/11`** and all **`11/11`** measured `W3` centroids sit within **`≤ 1.4"`** of the epoch-propagated Gaia position (median `0.22"`, `0` above `2.0"`).

---

## 1. En castellano sencillo (qué hicimos y qué descubrimos)

En 2017, antes de que existieran las imágenes profundas de **DESI Legacy Survey** y los mapas de precisión de **Gaia DR3**, un estudio muy citado (*Theissen & West 2017*) reunió **584 enanas rojas** que parecían brillar muchísimo en infrarrojo medio (`W3`, 12 micras). Como explicación llamativa se propuso que podrían haber sufrido **colisiones gigantes de planetas rocosos**.

El problema es que el telescopio infrarrojo **WISE** ve muy «borroso» en `W3`: una sola estrella ocupa un círculo de unos **6.5 segundos de arco**. Si hay una galaxia lejana justo detrás o al lado de la estrella, todo su calor infrarrojo se mezcla con el de la estrella y parece un «exceso» espectacular.

Nosotros hemos hecho el trabajo de «hormiguita»: revisar **una por una** las **584 estrellas** combinando fotos mucho más nítidas, distancias reales, movimientos y 10.5 años de seguimiento para separar el grano de la paja en **5 cajas fáciles de leer**.

### Resultado final (las 584 estrellas de TW17)

| Grupo final | Estrellas | % | Qué significa |
|---|---:|---:|---|
| `GOLD_CLEAN_WARM_IR_CANDIDATE` | **184** | **31.5%** | **Sobreviven a todos los filtros**: estrella puntual, exceso `W3` real y centrado justo sobre la estrella |
| `FALSE_POSITIVE_GALAXY_OR_BLEND` | **352** | **60.3%** | **Falso positivo visible**: hay una galaxia o vecina cerca dentro del borrón de WISE que se lleva el brillo `W3` |
| `FALSE_POSITIVE_OFFSET_W3_UNSEEN_BG` | **23** | **3.9%** | **Falso positivo invisible**: el brillo `W3` en la foto real de 2010.4 está **desplazado más de 2"** respecto a la estrella (una galaxia de fondo que no se ve ni en óptico) |
| `FALSE_POSITIVE_W3_VANISHES_OR_ARTIFACT` | **8** | **1.4%** | El exceso `W3` desaparece al medirlo bien o es un artefacto |
| `NON_MDWARF_OR_OUTSIDE_COVERAGE` | **17** | **2.9%** | Gigante lejana (`1`: `TW17_446`) o fuera de la huella de Legacy Survey |

Dentro de las **184 candidatas limpias (`GOLD`)**:
- **`144` (`GOLD_QUIET_MS`):** enanas M tranquilas en la secuencia principal (sin señal de variabilidad ni de compañera binaria).
- **`40` (`GOLD_VARIABLE_OR_YOUNG_OR_BINARY`):** presentan variabilidad óptica en **ZTF DR** (`5`), variabilidad infrarroja en **NEOWISE-R** (`3`), `RUWE ≥ 1.4` (`17`), o están ≥0.75 mag por encima de la secuencia principal de campo (`23`).

> **Nota sobre población:** El control interno de `ΔM_G` (`plx/err ≥ 10`) frente a la curva mediana empírica de enanas M de campo confirma mediana `+0.001` mag.

---

## 2. Validación con controles positivos reales (Upper Sco)

Para asegurarnos de que nuestros filtros no «tiran a la basura» discos verdaderos, aplicamos exactamente la misma tubería a **15 enanas M débiles (`M2–M6`, `W1 ≥ 11.5`) con discos reales confirmados en Upper Sco** (Luhman & Mamajek 2012, `J/ApJ/758/31/table1`):
- Cubiertas por DESI Legacy Survey: **`11/15`**.
- Exceso `W3` que sobrevive en Tractor: **`10/11`**.
- Clasificación final `GOLD_CLEAN_WARM_IR_CANDIDATE`: **`7/11`** (*nota: algunas estrellas de Upper Sco tienen un compañero real cercano o polvo difuso en el haz*).
- **Prueba de oro del centroide `unWISE W3` (época 2010.4):** en **`11/11`** discos reales medidos, el centroide `W3` cayó a **`0.22"` (mediana)** y como máximo a **`1.4"`** de la estrella (`0` por encima de `2.0"`). Eso demuestra que los desplazamientos de `2.0"–6"+` que encontramos en **`23`** estrellas de TW17 son reales y delatan contaminantes ocultos.

![Calibración del centroide unWISE W3](../figures/fig2_w3_centroid_calibration.png)

---

## 3. Tablas de resultados destacados

### 3.1 Top 15 candidatas `GOLD_QUIET_MS` (ordenadas por `σ_W3`)
| # | Survey | RA (deg) | Dec (deg) | G | BP-RP | M_G | W3 SNR | E(W1-W3) | σ_W3 | W3 off (") |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 77 | dr10_south | 350.08517 | -10.12635 | 17.68 | 2.23 | 10.44 | 13.6 | 3.43 | 20.2 | 0.36 |
| 526 | dr10_south | 318.25199 | 7.76750 | 16.10 | 1.32 | 6.51 | 14.2 | 2.64 | 15.7 | 1.08 |
| 329 | dr10_south | 129.30090 | 25.40525 | 17.78 | 2.59 | 9.73 | 9.7 | 2.72 | 14.5 | 1.63 |
| 127 | dr10_south | 250.68044 | 1.55462 | 17.10 | 1.78 | 7.82 | 9.1 | 2.68 | 14.0 | 0.79 |
| 421 | dr10_south | 179.00101 | 20.15917 | 16.26 | 1.49 | 7.10 | 11.0 | 2.51 | 14.0 | 0.76 |
| 528 | dr10_south | 341.69332 | 11.32165 | 16.60 | 1.71 | 7.65 | 9.6 | 2.49 | 13.2 | 1.71 |
| 276 | dr9_north | 212.17055 | 38.97477 | 18.16 | 2.50 | 10.52 | 8.3 | 2.51 | 12.6 | 2.11 |
| 534 | dr10_south | 28.76868 | 32.37468 | 17.76 | 2.40 | 9.64 | 8.1 | 2.51 | 12.5 | 1.21 |
| 24 | dr10_south | 140.71985 | -0.26069 | 16.05 | 2.31 | 9.83 | 16.5 | 2.00 | 12.2 | 0.88 |
| 63 | dr10_south | 182.83661 | 1.61885 | 16.25 | 1.45 | 7.24 | 8.3 | 2.35 | 11.8 | 1.92 |
| 25 | dr9_north | 139.99519 | 56.64045 | 17.49 | 2.07 | 8.58 | 8.1 | 2.33 | 11.6 | 1.65 |
| 162 | dr10_south | 21.96439 | 0.27583 | 17.22 | 2.15 | 9.13 | 8.9 | 2.22 | 11.5 | 0.61 |
| 391 | dr10_south | 3.73609 | 24.49735 | 17.34 | 2.76 | 10.57 | 11.3 | 2.04 | 11.5 | 1.53 |
| 235 | dr10_south | 125.67173 | 24.56180 | 16.92 | 2.28 | 8.65 | 8.7 | 2.23 | 11.4 | 1.89 |
| 179 | dr9_north | 139.29591 | 38.57483 | 18.91 | 3.38 | 13.55 | 7.8 | 2.34 | 11.4 | 1.52 |

### 3.2 Top 15 candidatas `GOLD_VARIABLE_OR_YOUNG_OR_BINARY` (ordenadas por `σ_W3`)
| # | RA (deg) | Dec (deg) | BP-RP | ΔM_G | RUWE | σ_W3 | W3 off (") | ZTF var | NEO var |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 443 | 171.21692 | 17.85687 | 2.16 | 0.36 | 1.56 | 15.6 | 1.62 | No | No |
| 58 | 189.39916 | -22.99024 | 2.60 | -0.66 | 2.25 | 13.4 | 0.48 | No | No |
| 268 | 227.58324 | 36.03061 | 3.41 | -0.92 | 0.98 | 12.4 | 0.50 | No | No |
| 530 | 357.56193 | 13.08151 | 2.40 | 0.67 | 1.76 | 11.7 | 1.05 | No | No |
| 543 | 338.94623 | 11.70427 | 3.34 | -0.79 | 1.10 | 11.6 | 0.48 | Sí | No |
| 273 | 183.74794 | 41.30762 | 1.70 | -0.23 | 1.68 | 11.2 | 2.45 | No | No |
| 76 | 330.19482 | 12.73381 | 2.82 | -0.53 | 0.92 | 10.9 | 0.78 | Sí | Sí |
| 213 | 248.65427 | 35.89582 | 1.32 | 1.18 | 5.35 | 10.8 | 1.42 | No | No |
| 124 | 236.59416 | 2.04124 | 1.69 | -1.03 | 1.00 | 10.6 | 1.81 | Sí | Sí |
| 72 | 320.24519 | -7.75250 | 2.73 | -0.98 | 4.97 | 10.5 | 0.49 | No | No |
| 413 | 229.03304 | 17.69970 | 1.63 | 0.25 | 2.96 | 10.3 | 1.81 | No | No |
| 500 | 239.72769 | -18.22349 | 3.72 | -2.50 | 1.04 | 9.8 | 0.43 | Sí | No |
| 44 | 260.23189 | 60.46087 | 2.14 | -0.91 | 0.97 | 9.8 | 0.28 | No | No |
| 492 | 70.07392 | 10.01563 | 2.51 | -1.19 | 1.07 | 9.7 | 0.77 | No | No |
| 112 | 240.65159 | 51.31069 | 2.62 | 0.21 | 1.80 | 8.9 | 0.42 | No | No |

### 3.3 Top 10 falsos positivos `OFFSET_W3_UNSEEN_BG` (ordenadas por `W3 img SNR`)
| # | Survey | RA (deg) | Dec (deg) | Tractor SNR | Img SNR | W3 off (") | off (σ) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 185 | dr9_north | 184.03418 | 60.28475 | 19.9 | 15.4 | 4.70 | 11.9 |
| 378 | dr9_north | 252.23628 | 52.69092 | 21.3 | 13.0 | 2.62 | 6.4 |
| 458 | dr10_south | 35.23110 | 18.18011 | 12.0 | 11.1 | 9.00 | 20.9 |
| 120 | dr9_north | 173.09488 | 63.03984 | 14.4 | 10.2 | 3.53 | 8.0 |
| 344 | dr10_south | 136.15899 | 24.44393 | 14.1 | 8.6 | 2.17 | 4.6 |
| 457 | dr10_south | 29.26078 | 7.17645 | 10.2 | 7.8 | 2.54 | 5.1 |
| 506 | dr10_south | 4.66906 | 2.39991 | 9.9 | 7.4 | 5.16 | 10.1 |
| 448 | dr9_north | 265.86424 | 45.13595 | 9.0 | 7.2 | 3.89 | 7.5 |
| 266 | dr9_north | 203.02774 | 42.87140 | 6.7 | 7.0 | 3.33 | 6.3 |
| 423 | dr10_south | 219.89170 | 17.02440 | 8.1 | 6.1 | 3.38 | 5.9 |

### 3.4 Top 10 falsos positivos `GALAXY_OR_BLEND` con galaxia resuelta cercana
| # | Survey | TW17 SNR | Star SNR | Nb type | Nb sep (") | Nb W3 SNR | fracW3 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 144 | dr9_north | 26.2 | -6.0 | SER | 2.30 | 57.9 | 8.31 |
| 161 | dr10_south | 24.9 | 18.4 | SER | 0.83 | 49.0 | 1.21 |
| 353 | dr10_south | 6.5 | -38.0 | PSF | 0.25 | 46.8 | 1.17 |
| 297 | dr9_north | 6.0 | -14.1 | EXP | 1.34 | 43.0 | 1.57 |
| 303 | dr10_south | 6.1 | -27.4 | PSF | 0.62 | 34.9 | 1.26 |
| 138 | dr9_north | 17.5 | 0.9 | REX | 2.77 | 30.0 | 28.94 |
| 398 | dr10_south | 17.2 | -2.1 | REX | 3.18 | 27.7 | 10.11 |
| 561 | dr10_south | 8.4 | -20.9 | REX | 0.65 | 26.4 | 1.32 |
| 47 | dr9_north | 11.7 | -4.9 | EXP | 1.78 | 24.9 | 152.12 |
| 311 | dr9_north | 14.9 | 5.3 | EXP | 1.91 | 23.0 | 4.04 |

---

## 4. Figuras y prueba visual

- **Resumen de las 5 cajas y modos de fallo:** [fig1_tw17_5bucket_breakdown.png](../figures/fig1_tw17_5bucket_breakdown.png)
- **Calibración del centroide `unWISE W3` frente a Upper Sco:** [fig2_w3_centroid_calibration.png](../figures/fig2_w3_centroid_calibration.png)
- **Diagrama H-R de Gaia DR3 y color-color infrarrojo:** [fig3_gaia_cmd_and_variability.png](../figures/fig3_gaia_cmd_and_variability.png)
- **Galería visual `[Óptico LS | unWISE W3]` (`31.4" × 31.4"`, norte arriba, este izquierda):** [fig4_cutout_gallery.png](../figures/fig4_cutout_gallery.png)

---

## 5. Metodología resumida y reproducibilidad

1. **Catálogo base:** *Theissen & West (2017)* `J/AJ/153/165/table4` (`N = 584`) y cruce de solapamiento con *Theissen & West (2014)* `J/ApJ/794/146/catalog` (`8` estrellas en común, `< 5"`), ambos desde el espejo de Harvard VizieR.
2. **Astrometría y fotometría:** **ESA Gaia DR3 TAP** (conos de `10"`, `qso_candidates`, `galaxy_candidates`), ladrillos oficiales **DESI Legacy Survey DR10-South + DR9-North Tractor** en **NERSC** (`638` ladrillos únicos, conversión nanomaggy → AB → Vega con *Jarrett et al. 2011*: `W1=2.699, W2=3.339, W3=5.174, W4=6.620`), y movimientos propios de **CatWISE2020** (`II/365/catwise`).
3. **Centroide directo `unWISE W3` (12 µm):** recortes FITS (`25×25` px, `2.75"/px`) centrados en la posición Gaia propagada a la época criogénica de WISE `2010.4` (`MJD 55350.0`). Se rechaza si `W3 img SNR < 2.5` o si el centroide se desplaza `> 2.0"` y `> 4σ`.
4. **Variabilidad:** curvas de luz **ZTF DR** (`catflags == 0`, emparejamiento propagado `≤ 2.0"`) en todas las `CLEAN` de Fase 1 (`0` errores de descarga), y curvas de **10.5 años de NEOWISE-R** (`qual_frame > 0, qi_fact > 0, saa_sep > 5, moon_masked == '00'`, agrupadas en visitas de ~6 meses) en las candidatas `GOLD` (`0` errores de descarga).
5. **Regla competitiva en flujo:** una vecina con `W3 SNR ≥ 3` dentro de `6.5"` solo descalifica una estrella brillante si `nb_w3_flux_ratio ≥ 0.30`, `fracflux_w3 ≥ 0.50`, `W3 SNR < 5.0`, flujo nulo/negativo o separación `≤ 2.5"`.
6. **Limitaciones:** Las imágenes `unWISE W3` son de `2010.4` y no tienen seguimiento de 12 µm posterior en WISE; por tanto, un exceso `GOLD` puede deberse tanto a un disco de escombros/colisión planetaria genuino como a una galaxia infrarroja extremadamente roja alineada por casualidad a `< 1.5"` de la estrella (que solo espectroscopía o imagen infrarroja de alta resolución tipo *JWST*/óptica adaptativa puede descartar por completo).

---

## 6. Actualización `v1.1`: Estratificación `W3` y calibración empírica de ruido

- **Niveles `w3_quality_tier` dentro de `GOLD` (`n = 184`):**
  - `TIER_A_STRICT_HIGH_SNR_CENTERED` (`w3_img_snr >= 5.0` y `w3_offset_arcsec <= 2.0"`): **`89`** (incluye **`7/7`** controles reales de Upper Sco medidos).
  - `TIER_B_MODERATE_LOW_SNR_OR_WIDE`: **`95`** (candidatas moderadas con `SNR` entre `2.5` y `5.0`, prioritarias para confirmación infrarroja de mayor resolución).
- **Prueba empírica en blanco fuera de centro (`904` cuadrantes desplazados en `226` recortes `unWISE W3`):** la tasa de falsa confusión baja del **`4.20 %`** (`SNR >= 2.5`) al **`0.22 %`** (`SNR >= 5.0`).
- **Dispersión sintética de centroide PSF:** `1.281"` a `SNR = 3`, `0.637"` a `SNR = 5` y `0.088"` a `SNR = 20`.
- **Higiene de IDs (`64 bits`):** `ls_objid` y `objID` serializados como cadenas enteras exactas (sin sufijos `.0` ni notación científica).
