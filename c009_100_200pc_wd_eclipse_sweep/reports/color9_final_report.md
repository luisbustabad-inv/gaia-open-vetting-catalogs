# Color #9 — Unclipped ZTF DR Eclipse & Variability Sweep of 42,231 Gaia DR3 White Dwarfs in the 100–200 pc Shell (v1.1)

**Author:** Bustabad Alonso, Luis (`ORCID: 0009-0007-7015-0353`)  
**Repository:** `gaia-open-vetting-catalogs` (`c009_100_200pc_wd_eclipse_sweep/`)  
**Input archives:** ESA Gaia DR3 (`10.1051/0004-6361/202243940`), ZTF DR via SNAD API (`10.1088/1538-3873/aaecbe`), Harvard VizieR AAVSO VSX (`B/vsx/vsx`).

---

## English Abstract

We extend our volume-complete unclipped ZTF DR white dwarf census (Color #8 `v1.1`: `0–100 pc`, `14,350` WDs) into the strictly disjoint **`100 < d ≤ 200 pc`** shell (`5.0 ≤ parallax < 10.0` mas, `dec > -28°`, `13.0 ≤ G ≤ 20.5`), querying all **`42,231` Gaia DR3 white dwarfs** (verified slice-by-slice against exact `COUNT(*)` to avoid silent TAP truncation) with **`0` download errors** (`39,041` with ≥40 ZTF epochs; **combined `0–200 pc` series: `56,581` WDs**).

All five Color #8 anti-artifact protections were embedded from epoch 1, and Phase 3 added a **6th forensic trap**: **trimmed reduced chi-squared (`χ²ₜᵣᵢₘ`, dropping the 2 largest outlier residuals)**, eliminating **`187` single-frame cosmic-ray/satellite/asteroid glints** (e.g., `Gaia DR3 3414633145035091072`: `χ²ᵣ = 98.6 → χ²ₜᵣᵢₘ = 1.94`) that mimicked extreme outbursts. Out of **`9,620` raw non-flat alerts**, **`9,488` (`98.6%`)** were rejected across six verified ZTF traps—including **`231`** bright-star halos within `30″` (**`152` physical Sirius-like wide binaries** sharing the WD parallax; **`220`** across `0–200 pc`!), **`152`** PSF blends within `2.5″` (catching the sole raw `ECLIPSE_STRONG` candidate `4124193765612826112` at `2.10″`!), and **`4318`** faint-limit heteroscedastic noise alerts.

The resulting ultra-pure catalog isolates **`132` clean active/variable 100–200 pc white dwarfs (`0.31%`, `100` absent from AAVSO VSX!)**: **`89`** deep-dippers and eclipsing CVs (recovering `IY UMa`, `NZ Boo`, `V0745 Hya`, `PT Per`, `V3101 Cyg`, `ZTF18abtzeax`, `QZ Vir`, plus uncatalogued `1656577205419191808` with `98` 5σ dip nights!), **`38`** multi-night `χ²ₜᵣᵢₘ ≥ 3.0` eruptive/CV WDs (recovering `EF Eri`, `SW UMa`, `VY Aqr`, `FL Psc`, `V0406 Vir`, plus uncatalogued `3819282286235442688` and `3451325939703517056`), and **`5`** ultra-clean dual-band periodic WDs (measuring missing periods for `3` VSX `WD` entries plus `2` uncatalogued periodic WDs including ultra-short `P = 0.041108 d = 59.2 min`!).

---

## Resumen en Español (claro y directo)

Durante la noche descargamos y auditamos **una por una las 42,231 enanas blancas entre 100 y 200 pársecs** de **Gaia DR3** visibles desde **ZTF** (`0` errores de descarga). En la Fase 3 añadimos una **6ª trampa anti-artefactos** —el `χ²` recortado (`χ²ₜᵣᵢₘ`, quitando los 2 puntos más extremos)— que eliminó de golpe **187 falsos estallidos provocados por un solo fotograma brillante** (asteroides, satélites o rayos cósmicos), y rescatamos **7 periódicas limpias de baja amplitud** (de las que **5** sobrevivieron al filtro de halos Gaia hasta `30″`).

### Tabla final de las 5 categorías (`N = 42,231`)

| Categoría final | Estrellas | % | Qué significa |
|---|---:|---:|---|
| `QUIET_OR_INSUFFICIENT_ZTF_WD` | **32,611** | 77.22% | Tranquilas o con `< 40` épocas en ZTF (`3,190` insuficientes) |
| `FALSE_POSITIVE_OID_BLEND_OR_FAINT_NOISE` | **9,488** | 22.47% | Falsas alarmas eliminadas por las 6 trampas de ZTF y vecinos Gaia hasta `30″` |
| `CONFIRMED_ECLIPSING_OR_DEEP_DIPPER_WD` | **89** | 0.21% | Eclipsantes/CVs y candidatas limpias con caídas profundas `5σ` en dos colores |
| `CONFIRMED_ERUPTIVE_OR_IRREGULAR_WD` | **38** | 0.09% | Eruptivas multi-noche reales (`χ²ₜᵣᵢₘ ≥ 3.0`), sin destellos de 1 fotograma |
| `CONFIRMED_PERIODIC_VARIABLE_WD` | **5** | 0.01% | Periódicas ultra-limpias confirmadas en `zg` y `zr` |

### Las 6 trampas de ZTF cazadas en las `9,620` alertas brutas

| Motivo | Cantidad | Explicación sencilla |
|---|---:|---|
| `HETEROSCEDASTIC_LIMIT_BIAS` | **4,318** | Sesgo cerca del límite de ZTF (`magerr` encoge al subir el brillo por ruido) |
| `SINGLE_BAND_ARTIFACT` | **3,213** | Solo aparece en un color o `zg` y `zr` no coinciden |
| `FAINT_NOISE_NOT_5SIG` | **656** | Ruido gaussiano débil (`< 5σ`) |
| `LOW_SIGNIFICANCE_RESIDUAL` | **268** | Variación pequeña residual |
| `BRIGHT_STAR_HALO_GLARE_30ARC` | **231** | Halos brillantes en `6″–30″` (**`152` binarias anchas físicas tipo Sirio**) |
| `LOW_R2_OR_ALIAS_RESIDUAL` | **194** | Ajuste periódico débil o alias |
| `SINGLE_FRAME_GLINT_OR_ASTEROID` | **187** | **Nueva trampa #6:** 1 solo fotograma brillante (asteroide/satélite/rayo cósmico) inflando `χ²ᵣ` |
| `OID_ZERO_POINT_OFFSET` | **174** | Salto de calibración entre distintos `OID` de ZTF |
| `GAIA_NEIGHBOR_BLEND_2P5ARC` | **152** | Vecino mezclado a `≤ 2.5″` (incluye la única `ECLIPSE_STRONG` bruta: `4124193765612826112`!) |
| `GAIA_WING_BLEND_6ARC` | **95** | Vecino en el ala de la PSF (`2.5″–6″`) |
| `NONE` (**Confirmadas limpias**) | **132** | **`100` ausentes en VSX**, **`25` independientes en VSX**, **`7` auto-copias Gaia en VSX** |

![Clasificación y embudo de 6 trampas](../figures/fig1_200pc_wd_5bucket_breakdown.png)

---

## Descubrimientos limpios destacados (`N = 132`)

### 1. Todas las variables periódicas confirmadas (`N = 5`)

| Gaia DR3 `source_id` | `G` | `BP-RP` | `d` (pc) | Periodo (d / h) | `LS power` | Amp pp | VSX | Tipo |
|---|---:|---:|---:|---|---:|---:|---|---|
| `381335822504421376` | 17.98 | 0.37 | 145.8 | `1.047965` (25.15 h) | 0.408 | 0.078 | Gaia DR3 381335822504421376 | WD |
| `3770623807170338304` | 16.21 | -0.32 | 186.7 | `0.559370` (13.42 h) | 0.332 | 0.036 | Gaia DR3 3770623807170338304 | WD |
| `6279014454702485632` | 16.94 | -0.32 | 106.0 | `0.088359` (2.12 h) | 0.322 | 0.045 | Gaia DR3 6279014454702485632 | WD |
| `2533306985471073920` | 16.69 | -0.50 | 100.2 | `0.041104` (0.99 h) | 0.265 | 0.043 | — | — |
| `5710564396230491264` | 19.16 | 0.23 | 167.3 | `0.964778` (23.15 h) | 0.170 | 0.664 | — | — |

### 2. Top 12 eruptivas multi-noche (`χ²ₜᵣᵢₘ ≥ 3.0`, `N = 38` total)

| Gaia DR3 `source_id` | `G` | `BP-RP` | `d` (pc) | `χ²ᵣ` | `χ²ₜᵣᵢₘ` | Noches bright | `Δmax` | VSX |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `5099482805904892288` | 18.16 | 0.08 | 160.4 | 9986.7 | 9668.7 | 69 | 4.51 | EF Eri (AM+E) |
| `1030279027003254784` | 16.61 | 0.42 | 161.3 | 552.3 | 486.8 | 49 | 5.52 | SW UMa (UGSU) |
| `6896767366186700416` | 16.82 | 0.57 | 141.8 | 345.4 | 250.6 | 21 | 4.95 | VY Aqr (UGSU) |
| `3819282286235442688` | 17.83 | -0.00 | 162.9 | 277.6 | 238.8 | 26 | 1.58 | — (—) |
| `2754909740118313344` | 17.49 | 0.28 | 158.0 | 221.4 | 200.4 | 69 | 2.40 | FL Psc (UGWZ) |
| `3451325939703517056` | 20.13 | 0.88 | 135.6 | 137.2 | 122.0 | 108 | 2.69 | — (—) |
| `3040699204753290112` | 18.72 | 0.37 | 199.5 | 43.5 | 37.1 | 22 | 1.08 | — (—) |
| `2097941067098661504` | 18.20 | 0.18 | 135.6 | 59.6 | 23.6 | 13 | 2.68 | — (—) |
| `3497387475381510784` | 17.88 | 0.17 | 163.6 | 26.9 | 22.5 | 5 | 0.68 | — (—) |
| `1380731071113101056` | 19.74 | 0.76 | 156.3 | 28.3 | 21.7 | 141 | 2.72 | — (—) |
| `3681313024562519552` | 17.66 | 0.14 | 170.0 | 23.0 | 21.6 | 6 | 0.52 | V0406 Vir (UGWZ) |
| `2508290557613898752` | 19.43 | 0.54 | 142.8 | 29.7 | 19.4 | 18 | 1.99 | — (—) |

### 3. Top 12 `DEEP_DIPPER` / eclipsantes cataclísmicas (`N = 89` total)

| Gaia DR3 `source_id` | `G` | `BP-RP` | `d` (pc) | Noches `5σ` dip | `Δmag` máx | `χ²ᵣ` | VSX |
|---|---:|---:|---:|---:|---:|---:|---|
| `454808969042727168` | 18.31 | 0.54 | 181.1 | 336 | 2.22 | 1178.6 | PT Per (AM) |
| `2163612727665972096` | 17.70 | 0.57 | 108.4 | 231 | 1.85 | 2058.3 | V3101 Cyg (UGWZ) |
| `1951666884868218112` | 17.26 | 0.46 | 199.2 | 230 | 1.93 | 224.1 | TCP J21290156+3631056 (UG) |
| `855167540988615296` | 17.27 | 0.56 | 182.0 | 179 | 3.77 | 1759.8 | IY UMa (UGSU+E) |
| `1289860214647954816` | 17.26 | 0.36 | 186.0 | 153 | 3.67 | 456.0 | NZ Boo (UGSU+E) |
| `461065632581058816` | 18.80 | 0.43 | 189.1 | 132 | 2.65 | 16.9 | ZTF18abtzeax (AM+E) |
| `1656577205419191808` | 19.12 | 0.31 | 146.8 | 98 | 1.22 | 186.5 | — (—) |
| `5665509162794290944` | 16.78 | 0.37 | 181.5 | 84 | 3.15 | 1093.7 | V0745 Hya (UGSU+E) |
| `3800596876396315648` | 15.94 | 0.40 | 126.2 | 42 | 0.70 | 602.7 | QZ Vir (UGSU) |
| `1121123185951605632` | 18.24 | -0.17 | 177.4 | 42 | 0.64 | 23.0 | MGAB-V1226 (CV) |
| `817461778282929664` | 17.43 | -0.06 | 147.3 | 39 | 0.72 | 18.9 | ZTF18aacdxxf (CV) |
| `2723907124282347392` | 19.14 | 0.72 | 111.7 | 38 | 1.45 | 19.9 | — (—) |

---

## Síntesis combinada `0–200 pc` (Color #8 + Color #9)

| Métrica | Color #8 (`0–100 pc`) | Color #9 (`100–200 pc`) | Total combinado (`0–200 pc`) |
|---|---:|---:|---:|
| Enanas blancas Gaia DR3 barridas | 14,350 | 42,231 | **56,581** |
| Errores de descarga ZTF DR | 0 | 0 | **0** |
| Variables / dippers ultra-limpias | 56 | 132 | **188** |
| Binarias anchas tipo Sirio cazadas (`≤ 30″`) | 68 | 152 | **220** |

---

## Figuras de verificación

- ![Diagrama CMD y distribución de periodos](../figures/fig2_wd_cmd_and_volume_comparison.png)
- ![Galería de cataclísmicas recuperadas y descubrimientos nuevos](../figures/fig3_confirmed_discoveries_showcase.png)
- ![Pruebas forenses de trampas de ZTF DR](../figures/fig4_six_artifact_traps_forensics.png)

---

## Actualización `v1.1`: Higiene de IDs de 64 bits, periodos sin alias y separación señal/campo

- **`brightest_halo_sid` exactos (19 dígitos):** reparadas las `553/553` filas de `gaia_neighbors_30arcsec_clean.csv` mediante **ESA Gaia DR3 TAP** (0 notación científica, 0 sufijos `.0`, 0 auto-emparejamientos).
- **Periodos sin alias (`refine_periodic_wd_unaliased` y `solve_narrow_eclipser_period`):** barrido Nyquist `samples_per_peak=10, method="fast"` con duelo de alias en 4 submuestras (`zg`, `zr`, mitad 1, mitad 2) para variables periódicas, y solver BLS homoscedástico / plegado `P/k` (`k=2..5`) para eclipsantes estrechas (marcando `INDETERMINATE_SPARSE_DIPS` con `best_period_d = NaN` cuando no existe periodo único de línea base cero).
- **Columnas desacopladas (`astrophysical_signal_class`, `field_quality_flag`, `period_method`):** preservan la señal fotométrica pre-vecinos junto con el flag exacto de contaminación (p. ej. `ZTF J2212+5347` = `2004624931143291648`: `CONFIRMED_ECLIPSING_WD`, `GAIA_WING_BLEND_6ARC`).
