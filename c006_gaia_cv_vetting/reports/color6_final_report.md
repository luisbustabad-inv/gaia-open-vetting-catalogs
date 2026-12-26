# Color #6: Auditoría Independiente de las 437 «Variables Cataclísmicas» (CV) Cercanas de Gaia DR3 (`d ≤ 500 pc`, `dec > -28°`, `G ≥ 13.0`)

**Autor:** Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)  
**Licencia:** CC-BY 4.0  
**Serie:** Sexto catálogo abierto de limpieza y clasificación reproducible (tras Color #1 `10.5281/zenodo.25327086`, Color #2 `10.5281/zenodo.25382203`, Color #3 `10.5281/zenodo.25458152`, Color #4 `10.5281/zenodo.25482491` y Color #5 `10.5281/zenodo.25485637`).

---

## Abstract (English)

We audit all **437** nearby (`d <= 500 pc`, `parallax/err >= 5`, `dec > -28 deg`, `G >= 13.0`) Cataclysmic Variable (`CV`) candidates classified by **Gaia DR3** machine learning (`gaiadr3.vari_classifier_result`; Rimoldini et al. 2023). Cross-matching **Gaia DR3** astrometry/neighbors (`437/437`), **AAVSO VSX** (`373/437`, of which `44` are automatic Gaia copies), **Ritter & Kolb** (`195/437`), **GALEX AIS UV** (`219/437`, `216` UV-excess), **DESI Legacy Survey DR10-South + DR9-North Tractor** (`259/437`), and **unclipped dual-band ZTF DR** light curves (`409/437` with ≥30 clean epochs; bright dwarf-nova outbursts strictly preserved), we simplify the sample into **5 clean buckets**: **`292` (66.8%)** confirmed eruptive, state-changing, or short-period eclipsing CVs; **`87` (19.9%)** variable CV-valley candidates; **`2` (0.5%)** non-CV Main-Sequence eclipsing binaries, rotators, or flare/irregular stars; **`28` (6.4%)** flat or extended low-PM false positives; and **`28` (6.4%)** stars with `< 30` clean ZTF epochs. Critically, we demonstrate that **`162/300`** confirmed ground-truth CVs carry Gaia's `in_qso_candidates` flag (blue accretion disks mimic quasars) and must never be dropped by that flag alone. Against ground truth with ≥30 ZTF epochs, our pipeline recovers **`299/300` (99.7%)** known CVs while all **`7`** VSX "non-CV" entries with ≥30 ZTF epochs sit deep below the Main Sequence (`ΔM_G = +1.8` to `+7.2` mag: 2 `EA/WD` pre-CV binaries and 5 deep-valley variables warranting VSX re-classification; `0/7` rejected as MS/flat).

---

## 1. En castellano sencillo

Una **variable cataclísmica (`CV`)** es una pareja de estrellas tan pegadas que una enana blanca le «roba» gas a su vecina y, de vez en cuando, sufre **estallidos gigantes de brillo** (novas enanas) o eclipses rapidísimos. El ordenador de **Gaia DR3** señaló **437 candidatas cercanas (`d ≤ 500 pc`)** visibles desde ZTF.

Al revisarlas **una por una** con **6 años de ZTF DR** (sin recortar jamás los estallidos brillantes), **Gaia DR3**, **Legacy Survey**, **GALEX UV**, **Ritter & Kolb** y **AAVSO VSX**, quedan ordenadas en **5 cajas**:

| Grupo final | Estrellas | % | Qué significa |
|---|---:|---:|---|
| `CONFIRMED_CV_ERUPTIVE_OR_STATE_CHANGER` | **292** | **66.8%** | **CVs confirmadas en ZTF**: estallidos de nova enana, cambios bruscos de estado o eclipses ultracortos en el valle |
| `CANDIDATE_CV_VALLEY_VARIABLE` | **87** | **19.9%** | **Candidatas en el valle CV**: debajo de la secuencia principal y claramente variables en ZTF |
| `NON_CV_MS_EB_ROTATOR_OR_FLARE` | **2** | **0.5%** | **No son CVs**: binarias eclipsantes, estrellas con manchas o erupciones en la secuencia principal normal |
| `FALSE_POSITIVE_FLAT_BLENDED_OR_EXTENDED` | **28** | **6.4%** | **Falsos positivos**: curvas planas en ZTF o fuentes extendidas/galaxias sin movimiento propio |
| `INSUFFICIENT_ZTF_DATA` | **28** | **6.4%** | Menos de 30 épocas limpias en ZTF |

### Desglose de ZTF DR (`0` errores de descarga)
- `STATE_CHANGER_HIGH_AMP`: **144**
- `DWARF_NOVA_OUTBURST`: **138**
- `FLICKERING_OR_IRREGULAR`: **75**
- `INSUFFICIENT_ZTF`: **28**
- `FLAT_CONSTANT`: **28**
- `PERIODIC_EB`: **11**
- `PERIODIC_ROTATOR`: **11**
- `BRIEF_FLARE_ONLY`: **2**

---

## 2. Hallazgo clave y validación real

- **Por qué NO descartamos `in_qso_candidates`:** en Gaia DR3, **`192/437`** candidatas cercanas llevan la etiqueta automática de «cuásar», incluyendo **`162/300`** de las **CVs reales confirmadas** en *Ritter & Kolb / VSX*. Sus discos de gas azul imitan el color de un cuásar: si alguien filtrase ciegamente esa columna, borraría la mayoría de las CVs auténticas.
- **Recuperación en CVs reales conocidas (`Ritter & Kolb` / `VSX` independiente, ZTF ≥ 30 épocas):** **`299/300` (99.7%)** (`264` directamente en la caja `CONFIRMED_CV`).
- **Auditoría de las `7` entradas etiquetadas «no-CV» en `VSX` independiente (ZTF ≥ 30 épocas):** **`0/7` (0.0%)** descartadas porque todas caen en pleno valle CV (`ΔM_G = +1.8` a `+7.2` mag): son `2` pre-CVs (`EA/WD`) y `5` variables del valle con etiquetas históricas en VSX candidatas a revisión (véase Sección 3.4).

---

## 3. Tablas destacadas

### 3.1 CVs confirmadas sin verificación previa en VSX / Ritter & Kolb (`n = 17`, top 15)
| Gaia DR3 ID | d (pc) | G | BP-RP | ΔM_G | Amp (mag) | Noches | Subtipo |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 4401821649918413056 | 497 | 18.41 | 0.90 | 5.03 | 2.72 | 0 | STATE_CHANGER_NL_OR_POLAR |
| 3825748819061481088 | 486 | 18.58 | 0.27 | 8.21 | 2.59 | 0 | STATE_CHANGER_NL_OR_POLAR |
| 2191758683454051584 | 323 | 16.93 | 1.38 | 2.90 | 1.84 | 0 | STATE_CHANGER_NL_OR_POLAR |
| 3334578455035280128 | 418 | 18.56 | 1.48 | 3.71 | 1.80 | 0 | STATE_CHANGER_NL_OR_POLAR |
| 1755983188397718400 | 405 | 17.73 | 1.35 | 3.29 | 1.79 | 0 | STATE_CHANGER_NL_OR_POLAR |
| 3124976358707851776 | 334 | 18.17 | 1.30 | 4.30 | 1.70 | 0 | STATE_CHANGER_NL_OR_POLAR |
| 4357807993301167104 | 385 | 18.71 | 1.12 | 4.98 | 1.68 | 0 | STATE_CHANGER_NL_OR_POLAR |
| 554757320485019776 | 442 | 19.12 | 0.73 | 6.83 | 1.66 | 0 | STATE_CHANGER_NL_OR_POLAR |
| 1726297924930902400 | 334 | 19.95 | 0.57 | 9.20 | 1.62 | 0 | SHORT_PERIOD_ECLIPSING_CV |
| 5105520847021315712 | 128 | 17.10 | 1.68 | 4.24 | 1.53 | 0 | STATE_CHANGER_NL_OR_POLAR |
| 4180365100259462272 | 367 | 20.19 | 0.75 | 8.15 | 1.43 | 6 | DWARF_NOVA_OUTBURST |
| 4378710224740797312 | 302 | 19.45 | 0.71 | 8.12 | 1.33 | 13 | DWARF_NOVA_OUTBURST |
| 3244886171956393600 | 375 | 19.48 | 0.59 | 8.36 | 1.27 | 7 | DWARF_NOVA_OUTBURST |
| 3510296356072166528 | 259 | 18.13 | 0.74 | 6.92 | 1.17 | 0 | STATE_CHANGER_NL_OR_POLAR |
| 2924954955730613376 | 288 | 18.76 | 0.18 | 9.78 | 1.16 | 10 | DWARF_NOVA_OUTBURST |

### 3.2 Binarias eclipsantes ultracortas en el valle CV (`SHORT_PERIOD_ECLIPSING_CV`)
| Gaia DR3 ID | R&K | VSX | P_ZTF (d) | P_Ref (d) | Acuerdo | ΔM_G |
| --- | --- | --- | --- | --- | --- | --- |
| 2014349389931360768 | J2256+5954 | V1111 Cep | 0.22860 | 0.22861 | EXACT | 2.25 |
| 861540207303947776 | — | LINEAR 23795703 | 0.05707 | 0.11414 | 0.5X | 2.87 |
| 1382549392763335936 | — | V1460 Her | 0.10393 | 0.20785 | 0.5X | 1.64 |
| 2116226254706461568 | DQ Her | DQ Her | 0.08266 | 0.19362 | DISAGREE | 3.55 |
| 3268781381421578112 | — | CSS_J031452.0+020607 | 0.30530 | 0.30530 | EXACT | 6.26 |
| 1963247113132725120 | J2216+4646 | HBHA 4705-03 | 0.34362 | 0.17180 | 2X | 2.74 |
| 1726297924930902400 | — | Gaia DR3 1726297924930902400 | 0.07974 | — | NO_PERIOD | 9.20 |
| 623895200049917184 | — | SDSS J102102.25+174439.9 | 0.14036 | 0.14036 | EXACT | 2.02 |
| 5135582731875096064 | FZ Cet | FZ Cet | 0.31902 | 0.05800 | DISAGREE | 8.30 |
| 580790014913812608 | — | CSS 080502:090812+060421 | 0.14944 | 0.14944 | EXACT | 6.79 |

### 3.3 Estrellas en la secuencia principal (`NON_CV_MS_EB_ROTATOR_OR_FLARE`)
| Gaia DR3 ID | d (pc) | BP-RP | ΔM_G | Clase ZTF | P (d) | VSX |
| --- | --- | --- | --- | --- | --- | --- |
| 1434157822871166464 | 471 | 1.24 | -0.28 | PERIODIC_ROTATOR | 0.4190 | EB |
| 685704418004472832 | 192 | 1.85 | 0.72 | PERIODIC_ROTATOR | 0.3458 | E |

### 3.4 Revisión honesta de las `10` etiquetas «no-CV» en VSX
Todas las **`7`** con `ZTF ≥ 30` épocas situadas debajo de la secuencia principal resultaron ser **`2` binarias pre-CV (`EA/WD`: `CSS 080502:090812+060421`, `SDSS J102102.25+174439.9`)** y **`5` estrellas en pleno valle CV (`ΔM_G = +1.8` a `+7.2` mag) con variaciones de `0.26–1.71` mag** cuyas etiquetas históricas en VSX (`HADS:`, `SR`, `YSO`, `RRAB`, `EW`) merecen revisión espectroscópica. La única entrada de *Ritter & Kolb* fuera del valle es **`V0508 Dra` (`J1714+5851`, `VSX = EB`, `ΔM_G = -0.28`, `P = 0.4190 d`)**.

| Gaia DR3 ID | Nombre VSX | Tipo VSX | ΔM_G | Amp (mag) | Clase ZTF | Caja final |
| --- | --- | --- | --- | --- | --- | --- |
| 2150788814314276736 | ZTF J182246.88+553942.4 | SR | 7.17 | 1.63 | STATE_CHANGER_HIGH_AMP | CONFIRMED_CV_ERUPTIVE_OR_STATE_CHANGER |
| 580790014913812608 | CSS 080502:090812+060421 | EA/WD | 6.79 | 2.20 | PERIODIC_EB | CONFIRMED_CV_ERUPTIVE_OR_STATE_CHANGER |
| 3697668912861183872 | SDSS J121258.25-012310.1 | EA/WD | 6.41 | — | INSUFFICIENT_ZTF | INSUFFICIENT_ZTF_DATA |
| 3323214521326086656 | ZTF J060040.06+080539.3 | EW | 5.33 | 0.26 | PERIODIC_EB | CANDIDATE_CV_VALLEY_VARIABLE |
| 414071753997318272 | ZTF J011242.45+582757.3 | HADS: | 5.24 | 1.38 | STATE_CHANGER_HIGH_AMP | CONFIRMED_CV_ERUPTIVE_OR_STATE_CHANGER |
| 3335057979544055168 | MGAB-V1753 | YSO | 2.96 | 1.23 | STATE_CHANGER_HIGH_AMP | CONFIRMED_CV_ERUPTIVE_OR_STATE_CHANGER |
| 5700170029915310336 | ASASSN-V J081725.19-222149.8 | YSO | 2.76 | — | INSUFFICIENT_ZTF | INSUFFICIENT_ZTF_DATA |
| 623895200049917184 | SDSS J102102.25+174439.9 | EA/WD | 2.02 | 0.89 | PERIODIC_EB | CONFIRMED_CV_ERUPTIVE_OR_STATE_CHANGER |
| 4360321343741358208 | PS1-3PI J172323.10-064826.3 | RRAB | 1.81 | 1.71 | STATE_CHANGER_HIGH_AMP | CONFIRMED_CV_ERUPTIVE_OR_STATE_CHANGER |
| 1434157822871166464 | V0508 Dra | EB | -0.28 | 0.42 | PERIODIC_ROTATOR | NON_CV_MS_EB_ROTATOR_OR_FLARE |

---

## 4. Figuras

- [fig1_cv_5bucket_breakdown.png](../figures/fig1_cv_5bucket_breakdown.png)
- [fig2_gaia_cmd_and_uv_excess.png](../figures/fig2_gaia_cmd_and_uv_excess.png)
- [fig3_confirmed_cv_lightcurves.png](../figures/fig3_confirmed_cv_lightcurves.png)
- [fig4_contaminants_and_benchmark.png](../figures/fig4_contaminants_and_benchmark.png)

---

## 5. Limitaciones documentadas
- Las CVs quiescentes con muy poca actividad durante la ventana de ZTF (~2018–2024) pueden aparecer en `CANDIDATE_CV_VALLEY_VARIABLE` en lugar de `CONFIRMED_CV_ERUPTIVE_OR_STATE_CHANGER`.
- Algunas estrellas en campos muy densos del plano galáctico (`|b| < 15°`) no alcanzan 30 épocas limpias a `≤ 2.0"` en ZTF (`INSUFFICIENT_ZTF_DATA`).
- La confirmación espectroscópica final (líneas de emisión de Balmer/He) siempre es recomendable para las candidatas nuevas del valle.

---

## 6. Actualización `v1.1`: Rutas de entrada transparentes y auditoría de conflictos `VSX`

- **Recuperación estricta vs amplia en las `300` CVs reales conocidas (`ZTF ≥ 30` épocas):**
  - Estricta (`CONFIRMED_CV_ERUPTIVE_OR_STATE_CHANGER`): **`264/300` (88.0%)**.
  - Amplia (`CONFIRMED_CV` + `CANDIDATE_CV_VALLEY_VARIABLE`): **`299/300` (99.7%)**.
- **Nuevas columnas `cv_entry_route` y `vsx_conflict_note`:** documentan explícitamente la vía fotométrica de entrada de cada fila y señalan las **`7`** etiquetas históricas «no-CV» de VSX con `ZTF ≥ 30` épocas situadas en el valle CV — **`2` `EA/WD` pre-CV** (`580790014913812608`, `623895200049917184` marcadas como `DETACHED_PRE_CV_EA_WD_IN_CONFIRMED_BUCKET`) y **`5`** variables del valle con etiquetas `HADS:`, `SR`, `YSO`, `RRAB` o `EW` (`0/7` rechazadas como MS/plana en la tubería ciega; se reporta la solapación real sin inflar métricas).
