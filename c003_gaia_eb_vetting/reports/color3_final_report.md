# Limpieza y Clasificación Independiente con ZTF DR de las 456 Candidatas a Binarias Eclipsantes de Gaia DR3 Cercanas (`d <= 200 pc`)

**Autor:** Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
**Versión del paquete:** v1.1

---

## Abstract (English)
We present a reproducible, open-data vetting and period-cleaning catalog for all **456** nearby (`d <= 200 pc`, `parallax/err >= 10`, `dec > -28 deg`, `G >= 13.0`) Gaia DR3 `vari_eclipsing_binary` candidates (Mowlavi et al. 2023) visible to the Zwicky Transient Facility (**ZTF DR**). Cross-matching with **AAVSO VSX** reveals that **365/456 (80.0%)** entries are unvetted auto-ingested copies (`Gaia DR3 ...`). Using epoch-propagated ZTF DR photometry (`catflags == 0`, separation `<= 2.0"`, mid-exposure `BJD_TDB`, unclipped faint epochs), matched-resolution phase-folding (`LS1 + BLS + local LS2`), and odd/even depth-asymmetry testing, we simplify the entire sample into five clean labels: **110 (24.1%)** confirmed exact-period EBs, **75 (16.4%)** confirmed EBs with corrected periods, **28 (6.1%)** non-EB/ambiguous variables, **145 (31.8%)** flat/blended false positives, and **98 (21.5%)** sources with `< 30` clean ZTF epochs. Against independent non-Gaia VSX controls (`N = 86` with `>= 30` epochs), we confirm **83/86** EBs and recover the VSX period (exact or `2x/0.5x` equal-minima convention) in **81/83** cases (**34/38** exact matches against Chen et al. 2020 ZTF).

---

## 1. Objetivo y Utilidad Práctica

El catálogo automático `vari_eclipsing_binary` de **Gaia DR3** (Mowlavi et al. 2023) contiene millones de candidatas generadas por ordenador. Aunque existen catálogos enormes, casi nadie se para a **limpiar y simplificar uno a uno** el subconjunto más cercano al Sol. Al cruzar las **456** candidatas a `d <= 200 pc` visibles desde ZTF con `AAVSO VSX`, comprobamos que **365 (80.0%)** eran simples copias automáticas sin verificación independiente (y entre las `89` que sí tenían otra referencia, **`31`** ya no coincidían con el período de Gaia).

Este trabajo descarga y analiza las **456 curvas de luz reales de ZTF DR** (`0` fallos de descarga) para entregar una única tabla fácil de usar que resume cada estrella en **5 etiquetas claras**.

---

## 2. Metodología y Pruebas Unitarias

Todo el motor matemático reside en `src/eb_vetting_math.py` y pasa **30/30 pruebas unitarias** (`pytest`, incluyendo las 8 del Color #2 y las 12 del Color #1 intactas):
1. **Limpieza astrométrica y temporal de ZTF DR:** Solo épocas limpias (`catflags == 0`), sin recortar puntos débiles, emparejando cada exposición a `<= 2.0"` de la posición de Gaia propagada por movimiento propio a la `MJD` exacta de la toma, con conversión a `BJD_TDB` de punto medio de exposición (`+15 s`).
2. **Búsqueda ciega y desempate de períodos a resolución emparejada:** Combina `Lomb-Scargle` rápido de 1 armónico (`LS1`) + `Box Least Squares` (`BLS`) en magnitudes invertidas + refinamiento local `LS2` + test de asimetría par/impar (`odd/even`) con número de bins emparejado (`P/2` vs `P` vs `2P`), evitando partir artificialmente por la mitad los eclipses estrechos de igual profundidad.
3. **Etiqueta de gemelas de mínimos iguales (`possible_equal_minima_2x_alias`):** Marca **`82`** binarias confirmadas cuyos eclipses primario y secundario son tan parecidos que la fotometría sola permite tanto `P` como `2P` (como el caso clásico de **`GU Boo`**).

---

## 3. Resumen en 5 Etiquetas Limpias (`N = 456`)

| Etiqueta (`vetting_class`) | Estrellas | % del total | Significado práctico |
|---|---:|---:|---|
| `CONFIRMED_EB_EXACT_PERIOD` | 110 | 24.1% | Eclipsante real confirmada; el período de Gaia es correcto. |
| `CONFIRMED_EB_PERIOD_CORRECTED` | 75 | 16.4% | Eclipsante / periódica real confirmada, pero con período corregido por ZTF. |
| `VARIABLE_NON_EB_OR_AMBIGUOUS` | 28 | 6.1% | Estrella claramente variable, pero sin curva de eclipse periódica clara. |
| `FALSE_POSITIVE_FLAT_OR_BLENDED` | 145 | 31.8% | Falsa alarma: plana o contaminada por vecina/ángulo de escaneo en Gaia. |
| `INSUFFICIENT_ZTF_DATA` | 98 | 21.5% | Menos de 30 épocas limpias en ZTF (zona muy congestionada o sin cobertura). |

- **Confirmadas en total:** **185/456 (40.6%)**.
- **Impacto directo de `global_ranking` de Gaia DR3:** con `ranking < 0.5`, **101/233 (43.3%)** son falsos positivos; con `ranking >= 0.6`, **0/31 (0.0%)** lo son.
- **Impacto de vecinas cercanas (`< 2"` en Gaia):** sin vecina, solo **41/272 (15.1%)** son falsos positivos; con vecina a `< 2"`, suben a **104/184 (56.5%)**.
- **En las `365` copias automáticas sin verificar en VSX:** **144** resultaron falsos positivos y **55** tienen un período recién corregido por ZTF.

![Resumen de las 5 etiquetas y desglose por calidad](../figures/fig1_vetting_overview_and_ranking.png)

---

## 4. Validación con Controles Positivos Independientes

| Catálogo de control | Con `>=30` épocas ZTF | Confirmadas EB | Acuerdo exacto | Acuerdo exacto o `2x/0.5x` |
|---|---:|---:|---:|---:|
| `AAVSO VSX` (entradas independientes no-Gaia) | 86 | 83 | 66 | 81 (97.6%) |
| Subconjunto donde `VSX != Gaia DR3` | 28 | 27 | 13 | 25 (92.6%) |
| `Chen et al. (2020)` ZTF | 39 | 38 | 34 (89.5%) | — |

![Diagrama H-R y benchmark frente a VSX](../figures/fig4_vsx_benchmark_and_hr_diagram.png)

---

## 5. Principales Períodos Recién Corregidos (Copias Automáticas de Gaia DR3)

| Gaia DR3 `source_id` | d (pc) | G | `P_Gaia` (d) | `R²_Gaia` | `P_ZTF` (d) | `R²_ZTF` | Relación | Épocas |
|---|---:|---:|---:|---:|---:|---:|---|---:|
| 3025078408697933696 | 135.7 | 15.95 | 0.20494 | 0.158 | 0.13246 | 0.970 | `DIFFERENT_PERIOD` | 383 |
| 1690888977592996352 | 173.2 | 13.33 | 1.19037 | 0.115 | 0.79357 | 0.946 | `DIFFERENT_PERIOD` | 607 |
| 1614417978241188864 | 164.7 | 14.62 | 0.31287 | 0.100 | 1.51413 | 0.900 | `DIFFERENT_PERIOD` | 459 |
| 3599487953339464960 | 158.1 | 14.40 | 1.24440 | 0.263 | 0.91422 | 0.889 | `DIFFERENT_PERIOD` | 389 |
| 4348470051503389568 | 113.3 | 15.19 | 1.25285 | 0.158 | 0.62220 | 0.879 | `HALF_GAIA_0.5X` | 365 |
| 3005560909073317632 | 162.2 | 15.60 | 1.77328 | 0.102 | 0.66296 | 0.877 | `DIFFERENT_PERIOD` | 358 |
| 6868007371823072384 | 151.5 | 16.92 | 0.85903 | 0.109 | 0.23242 | 0.870 | `DIFFERENT_PERIOD` | 435 |
| 5751206606596299008 | 139.6 | 14.39 | 1.93740 | 0.121 | 0.55702 | 0.857 | `DIFFERENT_PERIOD` | 324 |
| 6854777257643012992 | 138.9 | 14.55 | 0.82206 | 0.129 | 0.27402 | 0.846 | `HARMONIC_OTHER` | 286 |
| 4308374951306120960 | 170.0 | 14.36 | 1.66336 | 0.128 | 2.41035 | 0.831 | `DAY_ALIAS` | 1214 |
| 1750015421535758336 | 137.1 | 13.21 | 0.62720 | 0.517 | 1.25444 | 0.822 | `DOUBLE_GAIA_2X` | 927 |
| 1885289642771684992 | 112.0 | 14.82 | 1.00581 | 0.610 | 2.00752 | 0.821 | `DOUBLE_GAIA_2X` | 121 |

![Comparativa de períodos corregidos](../figures/fig2_period_corrections_showcase.png)

---

## 6. Falsos Positivos Más Claros (Curvas Planas en ZTF y Alertas de Escaneo/Mezclado)

| Gaia DR3 `source_id` | d (pc) | G | `global_ranking` | `ipd_multi` (%) | `nb<2"` | `n_ZTF` | `chi2_red` | Razón |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| 1966854198468064128 | 169.1 | 14.88 | 0.496 | 96 | 1 | 2299 | 2.13 | `FLAT_ZTF_SCAN_ANGLE_OR_BLEND` |
| 746103512295574016 | 117.9 | 13.10 | 0.511 | 94 | 1 | 654 | 0.91 | `FLAT_ZTF_SCAN_ANGLE_OR_BLEND` |
| 1523307290804049920 | 131.4 | 14.39 | 0.454 | 94 | 1 | 902 | 0.52 | `FLAT_ZTF_SCAN_ANGLE_OR_BLEND` |
| 3143939292153924608 | 69.9 | 15.88 | 0.460 | 94 | 1 | 647 | 0.93 | `FLAT_ZTF_SCAN_ANGLE_OR_BLEND` |
| 2583085969964864384 | 93.5 | 15.32 | 0.544 | 94 | 1 | 683 | 1.78 | `FLAT_ZTF_SCAN_ANGLE_OR_BLEND` |
| 513797527349757184 | 186.9 | 14.57 | 0.459 | 94 | 1 | 895 | 0.99 | `FLAT_ZTF_SCAN_ANGLE_OR_BLEND` |
| 3738175711501124224 | 110.3 | 14.61 | 0.496 | 94 | 1 | 445 | 1.17 | `FLAT_ZTF_SCAN_ANGLE_OR_BLEND` |
| 1162399127335487232 | 160.8 | 15.28 | 0.490 | 93 | 1 | 784 | 1.09 | `FLAT_ZTF_SCAN_ANGLE_OR_BLEND` |

![Falsos positivos y alertas de escaneo/vecinas](../figures/fig3_false_positives_and_scan_angle.png)

---

## 7. Limitaciones Documentadas
- **Saturación óptica y cielo sur:** El corte `dec > -28°` y `G >= 13.0` corresponde al alcance limpio no saturado de `ZTF DR`; estrellas más brillantes requieren `TESS` o `ASAS-SN`.
- **Campos muy poblados del plano galáctico:** Parte de las estrellas en `INSUFFICIENT_ZTF_DATA` caen en regiones tan densas (`|b| < 15°`) que ZTF no puede aislar de forma limpia la contrapartida dentro de `2.0"`.
- **Ambigüedad `P` vs `2P` en gemelas de mínimos iguales:** Se señalan explícitamente **`82`** estrellas con `possible_equal_minima_2x_alias = True` donde solo velocidades radiales o fotometría de altísima precisión pueden distinguir si el período orbital verdadero es el doble del período fotométrico.

---

## 8. Actualización `v1.1`: Guardia simétrica `2×P_Gaia`, coherencia secundaria y morfología de eclipse
- **Guardia simétrica `2×P_Gaia` y coherencia dual-banda:** se restauró el período verdadero de **`4463909564008041472` (`ASAS J182611+1212.6`)** (`P_final = 0.412449 d`, coincidiendo exactamente con `P_Gaia = 0.412449 d` y `P_VSX = 0.412449 d`, `CONFIRMED_EB_EXACT_PERIOD`), confirmada gracias a su fuerte coherencia en banda secundaria `zg` (`sec_r2_at_p = 0.573` en `852` épocas frente a `0.347` en `zr`). El acuerdo exacto frente a *Chen et al. (2020)* sube a **`34/38`**.
- **Separación morfológica (`ztf_morphology_class` y `has_distinct_ztf_eclipse_dip`):** `{'LOW_SNR_OR_AMBIGUOUS_SHAPE': 230, 'LOCALIZED_ECLIPSE_EQUAL_MINIMA': 212, 'LOCALIZED_ECLIPSE_ASYMMETRIC': 9, 'CONTINUOUS_EW_OR_ELLIPSOIDAL_SINUSOID': 5}`.
- **Diagnóstico de banda secundaria (`sec_r2_at_p`, `sec_r2_at_2p`, `sec_r2_at_05p`):** añadido para auditar objetivamente cualquier ambigüedad de doble período.
