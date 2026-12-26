# Color #7: Auditoría Independiente de las 302 «Estrellas Simbióticas» (`SYST`) de Gaia DR3 (`dec > -28°`)

**Autor:** Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)  
**Licencia:** CC-BY 4.0  
**Serie:** Séptimo catálogo abierto de limpieza y clasificación reproducible (tras Colores #1–#6).

---

## Abstract (English)

We audit all **302** ZTF-visible (`dec > -28 deg`) machine-learning Symbiotic Star (`SYST`) candidates from **Gaia DR3** (`gaiadr3.vari_classifier_result`; Rimoldini et al. 2023). Cross-matching **Akras et al. (2019)** (`135` matches, `133` confirmed), **Belczynski et al. (2000)** (`51`), **AAVSO VSX** (`300/302`, of which `124` are unvetted automatic Gaia copies), **AllWISE + 2MASS** (`292/302`), **GALEX AIS UV** (`23/302`, `16` with UV excess), **DESI Legacy Survey** (`21/302`), **unclipped ZTF DR** light curves (`241/302` with ≥30 clean epochs; **`0`** download errors), and **10.5-year NEOWISE-R** (`97/302` with ≥8 visits; **`0`** download errors), we organize all 302 sources into **5 clean buckets**: **`155` (51.3%)** confirmed or strong symbiotic stars (`137` catalogued + **`15`** newly flagged unvetted outburst giants + `3` VSX LPVs showing symbiotic outbursts); **`63` (20.9%)** candidates needing optical spectroscopy; **`55` (18.2%)** likely Mira/SR/LPV contaminants (including **`21`** newly separated unvetted pulsators); **`3` (1.0%)** short-period or hot non-symbiotic stars; and **`26` (8.6%)** flat, crowded-blend, or insufficiently sampled sources.

---

## 1. En castellano sencillo

Una **estrella simbiótica (`SYST`)** es una pareja rarísima formada por una **gigante roja enorme** y una **enana blanca muy caliente** compartiendo gas. En toda la Vía Láctea solo se conocen unos cientos confirmadas. El ordenador de **Gaia DR3** señaló **302 candidatas** visibles desde ZTF, pero las gigantes pulsantes normales (**Miras**) y los campos densos del plano galáctico confunden con facilidad al clasificador.

Revisamos **las 302 una por una** con **ZTF DR** (sin recortar estallidos, **`0` errores**), **10,5 años de NEOWISE-R** (**`0` errores**), **AllWISE + 2MASS**, **GALEX UV**, **Akras (2019)**, **Belczynski (2000)** y **AAVSO VSX**:

| Grupo final | Estrellas | % | Qué significa |
|---|---:|---:|---|
| `CONFIRMED_OR_STRONG_SYMBIOTIC` | **155** | **51.3%** | Simbióticas confirmadas (`137`) o gigantes aisladas con estallidos claros tipo simbiótica (`18`) |
| `CANDIDATE_SYMBIOTIC_NEEDS_SPEC` | **63** | **20.9%** | Candidatas reales que necesitan espectroscopía óptica para confirmar emisión |
| `LIKELY_LPV_MIRA_OR_SR_CONTAMINANT` | **55** | **18.2%** | Probables contaminantes **Mira / SR / LPV** sin exceso UV ni estallido errático |
| `FALSE_POSITIVE_FLAT_BLENDED_OR_UNVETTED` | **26** | **8.6%** | Curvas planas, campos apiñados sin señal UV/estallido o datos insuficientes |
| `NON_SYMBIOTIC_SHORT_PERIOD_OR_HOT` | **3** | **1.0%** | Variables de periodo corto o estrellas calientes sin gigante roja donante |

### Desglose de ZTF DR (`0` errores)
- `SLOW_IRREGULAR_VARIABLE`: **89**
- `SYMBIOTIC_OUTBURST_OR_ERRATIC`: **76**
- `MIRA_OR_SR_PULSATOR`: **51**
- `INSUFFICIENT_ZTF`: **33**
- `SATURATED_BRIGHT_STAR`: **28**
- `FLAT_CONSTANT`: **22**
- `SHORT_PERIOD_NON_SYST`: **3**

---

## 2. Validación y hallazgos clave

- **Simbióticas conocidas (`Akras+19` / `Belczynski+00` / `VSX_KNOWN_SYST`):** **`137/137`** correctamente preservadas en `CONFIRMED_OR_STRONG_SYMBIOTIC`.
- **Contaminantes `VSX_KNOWN_LPV_MIRA`:** **`34/44` (77.3%)** separadas correctamente como Miras/LPVs (`9` con periodicidad confirmada directamente por ZTF o NEOWISE-R).
- **De las `121` estrellas sin verificar** (`VSX_GAIA_AUTO`, `VSX_OTHER`, `NOT_IN_VSX`):
  - **`15`** destacan como **nuevas gigantes aisladas con fuertes estallidos o gran variabilidad errática** (candidatas prioritarias a espectroscopía).
  - **`21`** se reclasifican como **probables pulsantes Mira/SR**.
  - **`3`** quedan descartadas como **no-simbióticas** (`SHORT_PERIOD_NON_SYST` o sin gigante roja).

---

## 3. Tablas destacadas

### 3.1 Nuevas candidatas fuertes sin verificar (`n = 15`)
| Gaia DR3 ID | G | BP-RP | IR SED | N_ZTF | Amp (mag) | Nts OB | W1 Amp |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |
| 4157938533401345920 | 15.34 | 4.18 | S_TYPE_GIANT | 1190 | 2.34 | 41 | — |
| 2030441876521069440 | 15.77 | 4.69 | S_TYPE_GIANT | 911 | 1.72 | 3 | — |
| 4060918314646911360 | 15.43 | 4.00 | S_TYPE_GIANT | 122 | 1.23 | 0 | 0.50 |
| 2033718936571120896 | 14.72 | 4.27 | S_TYPE_GIANT | 110 | 1.22 | 2 | 0.06 |
| 4144709995465485696 | 13.20 | 3.45 | S_TYPE_GIANT | 813 | 1.05 | 0 | — |
| 4061306472210654080 | 15.20 | 4.02 | S_TYPE_GIANT | 144 | 0.91 | 0 | 0.11 |
| 2163480206474053376 | 14.49 | 3.09 | D_TYPE_DUSTY | 1976 | 0.86 | 0 | 1.07 |
| 4119139173305940608 | 14.96 | 4.29 | S_TYPE_GIANT | 622 | 0.82 | 1 | — |
| 5613975155894932096 | 14.87 | 3.15 | S_TYPE_GIANT | 471 | 0.82 | 0 | 0.21 |
| 4061778957354757376 | 15.24 | 4.24 | S_TYPE_GIANT | 132 | 0.82 | 0 | — |
| 2084737272490378496 | 15.15 | 3.31 | S_TYPE_GIANT | 1863 | 0.81 | 0 | 0.23 |
| 4089580001401311360 | 14.56 | 3.35 | S_TYPE_GIANT | 140 | 0.73 | 0 | — |
| 4061464668817045120 | 14.78 | 3.65 | S_TYPE_GIANT | 148 | 0.72 | 0 | — |
| 4061402718202905728 | 14.80 | 3.96 | S_TYPE_GIANT | 145 | 0.72 | 0 | 0.05 |
| 4108064926532657280 | 15.15 | 4.18 | S_TYPE_GIANT | 608 | 0.49 | 0 | — |

### 3.2 Principales pulsantes Mira/SR separadas entre las no verificadas (top 12 por `R²`)
| Gaia DR3 ID | G | IR SED | N_ZTF | Amp (mag) | P_ZTF (d) | R² |
| ---: | ---: | --- | ---: | ---: | ---: | ---: |
| 4065368033805697024 | 13.33 | S_TYPE_GIANT | 558 | 0.63 | 524.2 | 0.868 |
| 2053863982418036224 | 15.38 | S_TYPE_GIANT | 125 | 0.82 | 543.4 | 0.797 |
| 1860635602790300672 | 15.44 | S_TYPE_GIANT | 1960 | 1.11 | 418.8 | 0.776 |
| 4265374494687206656 | 15.06 | S_TYPE_GIANT | 33 | 0.66 | 582.4 | 0.762 |
| 4096094165491487232 | 15.61 | S_TYPE_GIANT | 1101 | 1.06 | 489.4 | 0.737 |
| 2034473094127466368 | 14.77 | S_TYPE_GIANT | 1747 | 0.98 | 570.2 | 0.707 |
| 4116852047304147840 | 13.97 | S_TYPE_GIANT | 407 | 0.70 | 278.7 | 0.707 |
| 4106490941281095936 | 15.78 | S_TYPE_GIANT | 1326 | 0.76 | 534.5 | 0.706 |
| 4146707193941145856 | 15.01 | S_TYPE_GIANT | 942 | 1.14 | 334.3 | 0.694 |
| 4096503763569932032 | 15.57 | S_TYPE_GIANT | 599 | 0.36 | 338.5 | 0.688 |
| 4090890245628174464 | 14.75 | S_TYPE_GIANT | 272 | 0.65 | 166.3 | 0.660 |
| 4110209416519472128 | 15.73 | S_TYPE_GIANT | 538 | 0.83 | 317.9 | 0.654 |

### 3.3 Estrellas descartadas como no-simbióticas (`NON_SYMBIOTIC_SHORT_PERIOD_OR_HOT`)
| Gaia DR3 ID | G | BP-RP | IR SED | Clase ZTF | P (d)* | VSX |
| ---: | ---: | ---: | --- | --- | ---: | --- |
| 961973138439251968 | 16.72 | 1.07 | HOT_OR_NON_GIANT | FLAT_CONSTANT | — | ZAND |
| 4097896088879274496 | 15.25 | 4.23 | S_TYPE_GIANT | SHORT_PERIOD_NON_SYST | 1.1087 | ZAND |
| 4148561623390503808 | 15.61 | 4.41 | S_TYPE_GIANT | SHORT_PERIOD_NON_SYST | 0.9530 | ZAND |

*\*Nota honesta sobre periodos cercanos a `1 d`:* `4097896088879274496` (`P = 1.1087 d`) y `4148561623390503808` (`P = 0.9530 d`) pueden reflejar alias diurnos de periodos de `~10–21 d`, todavía demasiado cortos para una binaria simbiótica típica (por lo que siguen descartadas como no-simbióticas, pero su periodo exacto merece revisión con espectroscopía o fotometría continua). `961973138439251968` (`BP-RP = 1.07`, `HOT_OR_NON_GIANT`) carece directamente de gigante roja donante.

---

## 4. Figuras

- [fig1_syst_5bucket_breakdown.png](../figures/fig1_syst_5bucket_breakdown.png)
- [fig2_ir_sed_and_uv_excess.png](../figures/fig2_ir_sed_and_uv_excess.png)
- [fig3_symbiotic_vs_mira_lightcurves.png](../figures/fig3_symbiotic_vs_mira_lightcurves.png)
- [fig4_benchmark_and_sky_map.png](../figures/fig4_benchmark_and_sky_map.png)

---

## 5. Limitaciones documentadas
- La mayoría de las estrellas simbióticas habitan el **plano galáctico**, lo que explica la baja cobertura de **GALEX UV** (`23/302`) y **DESI Legacy Survey** (`21/302`) y el alto porcentaje de vecinos cercanos en Gaia (`116/302 = 38.4%`).
- Las **`28`** estrellas más brillantes (`G < 12.2`) saturan en ZTF DR; su clasificación se apoya en los catálogos de referencia, el IR y NEOWISE-R.
- Ningún análisis fotométrico sustituye un **espectro óptico** (líneas de emisión Hα, He II λ4686 o O VI λ6825/7082) para confirmar definitivamente una nueva estrella simbiótica.

---

## 6. Actualización `v1.1`: Benchmark ciego sin previos, cobertura `GALEX` y confirmación de *Merc et al. (2026)*

- **Benchmark verdaderamente ciego sobre las `137` simbióticas de referencia (`blind_no_prior_bucket`, con `Akras19=False`, `BMM00=False`, `VSX=NOT_IN_VSX`):**
  - `CONFIRMED_OR_STRONG_SYMBIOTIC`: **`48/137`**
  - `CANDIDATE_SYMBIOTIC_NEEDS_SPECTRA`: **`41/137`**
  - Combinado fuerte + candidata: **`89/137`** (`65.0%`).
  - Desglose completo sin previos: `{'CONFIRMED_OR_STRONG_SYMBIOTIC': 48, 'CANDIDATE_SYMBIOTIC_NEEDS_SPEC': 41, 'FALSE_POSITIVE_FLAT_BLENDED_OR_UNVETTED': 26, 'LIKELY_LPV_MIRA_OR_SR_CONTAMINANT': 19, 'NON_SYMBIOTIC_SHORT_PERIOD_OR_HOT': 3}`.
- **Confirmación espectroscópica independiente (*Merc et al. 2026*, MNRAS, `10.1093/mnras/stag1344`):** `6` coincidencias en `c007`, destacando **`ATO J315.3668+45.9271` (`2163480206474053376`)** — clasificada a ciegas por nuestra tubería como `CONFIRMED_OR_STRONG_SYMBIOTIC` (`SYMBIOTIC_OUTBURST_OR_ERRATIC`) y **confirmada espectroscópicamente como estrella simbiótica**. También coinciden `PN Sa 3-119` (`4062924712807508736`, solo `7` épocas ZTF), `ASASSN-15pg` (`2178988199495779456`), `V3664 Oph` (`4110870983327739008`), `V469 Vul` (`2025674084853852160`, `POSSIBLE_SYMBIOTIC_SPEC`), y `2MASS J20274687+3031193` (`1861714292419512960`, gigante pulsante no simbiótica).
- **Cobertura `GALEX AIS` (`uv_coverage_status`, radio `0.5°` en VizieR `II/335/galex_ais`):** `{'OUTSIDE_GALEX_AIS_FOOTPRINT': 257, 'GALEX_DETECTED': 23, 'GALEX_FOOTPRINT_NONDETECTION': 22}`.
