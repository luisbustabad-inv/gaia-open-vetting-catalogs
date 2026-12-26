# Color #5: Auditoría Independiente de las 533 «Estrellas Bebé» (YSO) de Gaia DR3 Lejos de la Vía Láctea (`|b| > 35°`, `dec > -28°`)

**Autor:** Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)  
**Licencia:** CC-BY 4.0  
**Serie:** Quinto catálogo abierto de limpieza y clasificación reproducible (tras Color #1 `10.5281/zenodo.25327086`, Color #2 `10.5281/zenodo.25382203`, Color #3 `10.5281/zenodo.25458152` y Color #4 `10.5281/zenodo.25482491`).

---

## Abstract (English)

We audit all **533** high-Galactic-latitude (`|b| > 35 deg`, `dec > -28 deg`) variable Young Stellar Object (`YSO`) candidates from the **Gaia DR3** machine-learning classifier (`gaiadr3.vari_classifier_result`; Rimoldini et al. 2023), of which **`517/533` (97.0%)** appear in **AAVSO VSX** as unvetted automatic `"Gaia DR3 ..."` copies. Combining **Gaia DR3** astrometry and close-neighbor counts (`533/533`), **AllWISE** (`528/533`), **DESI Legacy Survey DR10-South + DR9-North Tractor** forced photometry (`511/533`), **direct `unWISE W3` (12 um) sub-pixel centroiding** (epoch 2010.4) and **10.5-year NEOWISE-R** light curves on all 17 Phase 1 disk candidates, and **6-year ZTF DR** light curves (`488` with ≥30 clean epochs), we simplify the entire catalog into **5 clean buckets**: only **`11` (2.1%)** survive as genuine infrared-disk YSO candidates (`{'WARM_W3_EXCESS_ONLY': 8, 'CLASS_II_HOT_DUST': 3}`), while **`31` (5.8%)** are periodic rotators or eclipsing binaries, **`206` (38.6%)** are disk-free astrometric/visual multiples or field stars, **`52` (9.8%)** are flat/constant, blended-IR, or offset-`W3` false positives, and **`233` (43.7%)** remain elevated disk-free irregular or unvetted stars. On **15** real faint Upper Sco M-dwarf disk controls (`11` covered by Legacy Survey), all **`11/11`** measured `unWISE W3` centroids sit within **`≤ 1.4"`** (median `0.22"`, `0` above `2.0"`).

---

## 1. En castellano sencillo

Cuando un ordenador de **Gaia DR3** intentó clasificar millones de estrellas variables por su forma de variar en brillo, puso la etiqueta **`YSO` («estrella bebé»)** a **533 estrellas situadas muy lejos de la Vía Láctea (`|b| > 35°`)** — una zona donde apenas existen nubes de gas formando estrellas nuevas. Más aún: al mirar en **AAVSO VSX**, **`517 / 533` (97.0%)** fueron copiadas automáticamente como `"Gaia DR3 ..."` sin que ningún humano comprobara si de verdad lo son.

Al juntar **Legacy Survey**, **AllWISE**, **centroides reales `unWISE W3` (12 µm)**, **NEOWISE-R (10.5 años)** y **curvas de luz de ZTF (6 años)**, la foto queda cristalina en **5 cajas**:

| Grupo final | Estrellas | % | En castellano sencillo |
|---|---:|---:|---|
| `CONFIRMED_DISK_YSO_CANDIDATE` | **11** | **2.1%** | **Verdaderas candidatas con disco infrarrojo centrado**: las auténticas «estrellas bebé» o jóvenes con polvo alrededor |
| `FALSE_POSITIVE_PERIODIC_OR_EB` | **31** | **5.8%** | **No son erupciones de YSO**: giran con manchas (`PERIODIC_ROTATOR`) o se eclipsan entre sí (`PERIODIC_EB`) |
| `DISKFREE_ELEVATED_IRREGULAR_OR_UNVETTED` | **233** | **43.7%** | Brillantes sobre la secuencia principal y **sin disco**, con variación irregular o sin suficientes datos de ZTF |
| `DISKFREE_MULTIPLE_OR_FIELD_STAR` | **206** | **38.6%** | **Sin disco**: binarias/múltiples sin resolver o estrellas normales/rápidas de campo |
| `FALSE_POSITIVE_FLAT_OR_BLENDED_IR` | **52** | **9.8%** | **Falsos positivos**: planas en ZTF, exceso infrarrojo mezclado con galaxia o centroide `W3` desplazado |

### Desglose de ZTF DR (`515` estrellas con `G ≥ 13.0`, `1` errores)
- `STOCHASTIC_IRREGULAR`: **413**
- `FLAT_CONSTANT`: **33**
- `PERIODIC_ROTATOR`: **29**
- `INSUFFICIENT_ZTF`: **26**
- `SATURATED_OR_NO_ZTF`: **19**
- `FLARE_OR_BURSTER`: **11**
- `PERIODIC_EB`: **2**

---

## 2. Validación con controles reales

- **Discos reales en Upper Sco (`11` en Legacy Survey):** **`8/11`** confirmados como `CONFIRMED_DISK_YSO_CANDIDATE`, y en **`11/11`** el centroide `unWISE W3` quedó a `≤ 1.4"` (mediana `0.22"`, `0` por encima de `2.0"`).
- **Benchmark frente a periodos independientes de AAVSO VSX (`G ≥ 13.0`):**
| Nombre VSX | Tipo VSX | P_VSX (d) | Clase ZTF | P_ZTF (d) | Acuerdo |
| --- | --- | --- | --- | --- | --- |
| ASASSN-V J031008.30+115138.9 | ROT | 4.8616 | PERIODIC_ROTATOR | 4.8596 | EXACT |
| ZTF J160722.19+355834.9 | BY | 1.3337 | FLAT_CONSTANT | — | NO_PERIOD |
| CSS_J223509.0+114141 | EA | 1.3399 | PERIODIC_EB | 0.6691 | 0.5X |
| ZTF J000225.09+173314.3 | BY | 1.9194 | STOCHASTIC_IRREGULAR | — | NO_PERIOD |
| ZTF J153849.70-080212.5 | EW | 0.9066 | PERIODIC_ROTATOR | 0.4533 | 0.5X |

---

## 3. Tablas de resultados

### 3.1 Todas las candidatas `CONFIRMED_DISK_YSO_CANDIDATE` (`n = 11`)
| Gaia DR3 ID | b (°) | G | BP-RP | ΔM_G | v_tan | W1-W2 | W1-W3 | W3 off (") | Subtipo |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 4397045032106451200 | 37.6 | 16.26 | 3.81 | -3.11 | 16.3 | 0.53 | 3.09 | 0.13 | CLASS_II_HOT_DUST |
| 4466400095283726080 | 38.2 | 14.29 | 1.39 | -1.26 | 83.1 | 0.16 | 2.78 | 0.20 | WARM_W3_EXCESS_ONLY |
| 4399158877573028864 | 36.0 | 16.69 | 4.18 | -3.46 | 13.7 | 0.50 | 2.44 | 0.50 | CLASS_II_HOT_DUST |
| 3956929833384043392 | 86.9 | 18.28 | 3.60 | -0.26 | 21.4 | 0.21 | 1.70 | 3.00 | WARM_W3_EXCESS_ONLY |
| 1661884097074797312 | 57.9 | 18.04 | 3.04 | -2.30 | 16.8 | 0.19 | 1.58 | 2.73 | WARM_W3_EXCESS_ONLY |
| 3802151791996508544 | 50.3 | 16.89 | 2.74 | -1.66 | 29.9 | 0.18 | 1.35 | 2.69 | WARM_W3_EXCESS_ONLY |
| 1179855622477294976 | 61.8 | 17.18 | 2.79 | -1.87 | 18.5 | 0.13 | 1.20 | 2.21 | WARM_W3_EXCESS_ONLY |
| 1213831218970359296 | 55.0 | 17.88 | 2.92 | -1.82 | 40.7 | 0.15 | 1.30 | 1.52 | WARM_W3_EXCESS_ONLY |
| 1017447485789241728 | 41.2 | 17.41 | 2.60 | -1.65 | 75.0 | 0.08 | 1.30 | 0.10 | WARM_W3_EXCESS_ONLY |
| 1452863294502191104 | 73.9 | 17.91 | 3.38 | -0.33 | 9.7 | 0.20 | 1.17 | 2.75 | WARM_W3_EXCESS_ONLY |
| 4399971622824372352 | 36.7 | 17.52 | 5.00 | — | 8.3 | 0.47 | 0.57 | 0.11 | CLASS_II_HOT_DUST |

### 3.2 Candidatas de disco de Fase 1 rechazadas por centroide `unWISE W3` desplazado (`n = 6`)
| Gaia DR3 ID | b (°) | v_tan | W1-W3 | W3 SNR | W3 off (") | off (σ) |
| --- | --- | --- | --- | --- | --- | --- |
| 720295049518452864 | 40.5 | 73.3 | 1.47 | 2.5 | 8.38 | 7.2 |
| 2328318229477039872 | -75.7 | 32.2 | 2.16 | 2.0 | 9.89 | 6.9 |
| 2755409227635148160 | -49.9 | 31.0 | 1.69 | 2.1 | 8.69 | 6.4 |
| 2795848410606505728 | -43.0 | 18.5 | 1.56 | 2.2 | 1.02 | 0.8 |
| 3813776099507468672 | 58.0 | 83.9 | 1.82 | 2.5 | 4.60 | 4.0 |
| 6828618737848650368 | -41.9 | 28.0 | 1.28 | 2.5 | 1.84 | 1.6 |

### 3.3 Top binarias eclipsantes (`PERIODIC_EB`) detectadas en ZTF DR
| Gaia DR3 ID | b (°) | G | P (d) | Amp (mag) | Skew | VSX auto |
| --- | --- | --- | --- | --- | --- | --- |
| 2729870806632559872 | -39.0 | 16.97 | 0.6691 | 0.31 | 3.11 | No |
| 2569772670858668416 | -49.6 | 16.16 | 0.8090 | 0.25 | 2.57 | Sí |

---

## 4. Figuras

- [fig1_highlat_yso_5bucket_breakdown.png](../figures/fig1_highlat_yso_5bucket_breakdown.png)
- [fig2_gaia_cmd_and_sky_map.png](../figures/fig2_gaia_cmd_and_sky_map.png)
- [fig3_ztf_lightcurves_showcase.png](../figures/fig3_ztf_lightcurves_showcase.png)
- [fig4_disk_cutout_gallery.png](../figures/fig4_disk_cutout_gallery.png)

---

## 5. Notas de inspección visual

- **Recorte de fulguraciones y alias diurnos en ZTF (`yso_vetting_math.py`):** tras la inspección visual inicial de `fig3`, se incorporó el recorte robusto de erupciones brillantes (`med - mag > max(5·MAD, 0.50)`) antes de Lomb-Scargle y el rechazo estricto de alias diurnos/sidéreos (`0.5 d`, `1.0 d`, `0.99727 d`, etc.). Así, tanto `3625634095033468288` (fulguración ~3.1 mag) como `3931249811604600832` (alias `0.5 d` + destellos puntuales) quedaron correctamente reclasificadas como `FLARE_OR_BURSTER` (`11` en total), sin ningún alias diurno restante entre las `29` `PERIODIC_ROTATOR`.
- **Candidata marginal de mezcla visual en `fig4` (`3956929833384043392`):** presenta un centroide `unWISE W3` a `3.00"` con `SNR = 3.4` (justo por debajo del corte formal `4σ`), y en la imagen óptica coincide visualmente con una vecina tenue al noreste (NE); se documenta aquí como posible mezcla visual marginal.

---

## 6. Actualización `v1.1`: Evidencia IR por bandas, niveles `W3` y cinemática

- **Niveles `w3_association_tier` dentro de las `11` `CONFIRMED_DISK_YSO_CANDIDATE`:**
  - `TIER_A_STRICT` (`w3_img_snr >= 5.0` y `w3_offset_arcsec <= 1.25"`): **`4`** (`4397045032106451200`, `4399158877573028864`, `4399971622824372352` con exceso `W2+W3` y baja `v_tan = 8.3–16.3 km/s`, más **`4466400095283726080`** con `W3 SNR = 38.5`, `offset = 0.20"`, `v_tan = 83.06 km/s`, marcada explícitamente como `HIGH_VTAN_NEEDS_LI_HALPHA_KINEMATIC_CHECK`, candidata a estrella evolucionada / post-AGB o disco de escombros de alta velocidad).
  - `TIER_B_TENTATIVE_W3`: **`7`** (solo exceso `W3` moderado; requieren seguimiento IR/espectroscópico antes de confirmar naturaleza YSO).
- **Cinemática (`youth_kinematic_status`):** **`116`** estrellas tienen `v_tan >= 50 km/s` (`HIGH_VTAN_NEEDS_LI_HALPHA_KINEMATIC_CHECK`), y **`417`** tienen `v_tan < 50 km/s` (`LOW_VTAN_NEEDS_LI_HALPHA_SPEC_AGE`; ninguna tiene edad de litio/Hα confirmada por fotometría sola).
- **Higiene de IDs (`64 bits`):** `ls_objid` serializado como cadena entera exacta (sin `.0` ni notación científica).
