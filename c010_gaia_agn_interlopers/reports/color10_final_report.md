# Color #10 — Audit of 2,279 Gaia DR3 Variable AGN Candidates with Apparent Galactic Astrometry (v1.1)

**Author:** Bustabad Alonso, Luis (`ORCID: 0009-0007-7015-0353`)  
**Repository:** `gaia-open-vetting-catalogs` (`c010_gaia_agn_interlopers/`)  
**Input archives:** Gaia DR3 via NOIRLab Astro Data Lab TAP (`10.1051/0004-6361/202243940`), ZTF DR via SNAD API (`10.1088/1538-3873/aaecbe`), DESI DR1 (`desi_dr1.zpix`), AllWISE, DESI Legacy Survey DR10, Harvard CfA VizieR AAVSO VSX (`B/vsx/vsx`) and GALEX AIS (`II/335/galex_ais`).

## v1.1 Changelog (External Audit Fixes)
1. **Exact 64-bit string IDs for `desi_targetid` (67 rows) and `ls_id` (982 rows):** Repaired `float64` rounding introduced when nullable ID columns merged with `NaN` rows (e.g., `2534988314843345536` now preserves exact `desi_targetid = 39627791091638583`).
2. **2D covariance-aware proper-motion significance (`pm_chi2_2d`):** Added `Q = mu^T C^-1 mu` using Gaia DR3 `pmra_pmdec_corr` (fetched for all `2,279/2,279` rows) alongside `passes_pm_chi2_3sig` (`Q >= 11.829`, 2-DoF `p = 0.0027`).
3. **Clarified `2534988314843345536` redshift & superposition note:** Both Gaia and DESI classify it as a QSO, but `z = 1.5694` (`ZWARN = 0`) is DESI DR1's redshift while Gaia `QSOC` reports `z = 5.4493` (and Gaia `DSC` assigns `whitedwarf`). Added `post_audit_note` leaving open both a featureless `141 pc` DC WD misfit to `redrock` and a rare `0.131"` chance background-QSO alignment pending direct spectrum inspection.
4. **DESI DR1 benchmark with abstentions & Wilson 95% CIs:** Reports coverage (`11/64 = 17.2%` binary decisions; `40` blended, `13` ambiguous) and Wilson 95% CIs (`81.8%` [52.3%, 94.9%] binary accuracy; `26.3%` end-to-end stellar recall counting abstentions).

---

## English Abstract

We present an independent, reproducible, unit-tested open-data audit bridging extragalactic AGN and Galactic stellar astronomy across **all 2,279 genuine finite `>= 3σ` astrometric outliers** inside Gaia DR3's official variable AGN catalog (`gaia_dr3.qso_candidates`, `vari_best_class_name = 'AGN'`, `astrometric_selection_flag IS NULL OR = 0`, `dec > -28°`, `G >= 13.0`). A raw PostgreSQL/TAP query initially returned **`2,503`** rows because **`224` 2-parameter Gaia solutions with IEEE-754 `NaN` satisfied `parallax_over_error >= 3.0 -> TRUE`** (explicitly removed and documented as a reusable database trap).

Downloading unclipped dual-band ZTF DR light curves yielded **`0` download errors** (`OK=1,852`, `EMPTY=651`, `ERROR=0`; `1,498` with `>= 30` epochs). Applying all six Color #8/#9 anti-artifact gates plus Gaia DR3 `<= 30"` neighbor/halo vetting, AllWISE `W1 - W2`, Legacy Survey DR10 morphology, GALEX UV, AAVSO VSX (splitting `"Gaia DR3 ..."` auto-copies), and **DESI DR1** spectroscopy (`66` spectra with `zwarn == 0`: `39` `QSO`, `19` `STAR`, `8` `GALAXY`) organizes all **`2,279`** sources into 5 clean buckets:

- **`BLENDED_STAR_PLUS_QSO_OR_CROWDED_FIELD`:** **1,181** (`51.8%`) — dominated by **`1,177` (`51.6%`)** Gaia DR3 optical blends or bright-star halos within `30"`!
- **`AMBIGUOUS_OR_INSUFFICIENT_DATA`:** **961** (`42.2%`) — borderline `3σ–5σ` sources without decisive multi-survey proof.
- **`GENUINE_AGN_OR_QSO_WITH_ASTROMETRIC_NOISE`:** **96** (`4.2%`) — genuine extragalactic AGNs/blazars whose astrometry jitters due to jets, extended host galaxies, or noise (incl. **`MRK 501`** at `pm = 13.17σ, RUWE = 2.94`, **`MRK 421`** at `pm = 5.00σ`, and **`NGC 1275`** at `pm = 4.50σ, RUWE = 1.64`).
- **`CONFIRMED_GALACTIC_FIELD_OR_PERIODIC_STAR`:** **28** (`1.2%`) — confirmed Galactic field/periodic stars hiding in `vari_agn` (up to `plx = 122.8σ`, `pm = 364.0σ`!).
- **`CONFIRMED_GALACTIC_EXOTIC_OR_CV_INTERLOPER`:** **13** (`0.6%`; **`12` absent from independent VSX**) — including **`Gaia DR3 2534988314843345536`** (a **`141 pc` cool white dwarf**, `plx = 22.83σ, pm = 135.40σ, RUWE = 1.005, M_G = 13.37`, `863` flat ZTF epochs; classified as `QSO` by both Gaia `qso_candidates` [`QSOC z = 5.4493`, `DSC = whitedwarf`] and DESI DR1 `redrock` [`z = 1.5694`, `ZWARN = 0`, `sep = 0.131"`, `targetid = 39627791091638583`]), **`Gaia DR3 3795715384071564288`** (DESI-confirmed white dwarf `BP-RP = 0.03, M_G = 11.44`), dwarf nova **`ASASSN-17px`** (`UGSU`, `4.42 mag` outburst), and uncatalogued short-period **`Gaia DR3 3343402585604738432`** (`P = 0.1640 d`).

In a strictly zero-leakage **blind DESI DR1 benchmark** (`N_eval = 64`: `40` blended, `13` ambiguous, **`N_decided = 11`** [`17.2%` coverage]), our photometric+astrometric classifier achieved **`81.8%` binary accuracy** (Wilson 95% CI `[52.3%, 94.9%]`), **`83.3%` star precision** (`5/6`, Wilson 95% CI `[43.6%, 97.0%]`), **`83.3%` decided star recall** (**`26.3%` [`5/19`] end-to-end recall including abstentions**), and **`80.0%` extragalactic precision**.

---

## Resumen en Español (para entenderlo sin ser astrofísico)

En el **Color #6** descubrimos que Gaia DR3 confunde estrellas azules activas (variables cataclísmicas) con cuásares. En este **Color #10** le dimos la vuelta al problema para ayudar a **dos comunidades a la vez** (astrónomos de galaxias/cuásares y astrónomos estelares): revisamos **todas las `2.279` fuentes** del catálogo oficial de AGN/cuásares variables de Gaia DR3 (`vari_agn`, cielo de ZTF `dec > -28°`, `G ≥ 13.0`) que muestran **paralaje o movimiento propio real `≥ 3σ`** (algo físicamente imposible para un cuásar lejano).

Además, durante la auditoría cazamos **dos trampas técnicas muy valiosas**:
1. **Trampa PostgreSQL `NaN >= 3.0`:** la consulta SQL inicial devolvió `2.503` filas porque **`224` estrellas con datos `NaN` pasan el filtro `>= 3.0` como verdadero en PostgreSQL**. Se limpiaron explícitamente dejando las **`2.279`** genuinas.
2. **El desacuerdo en `Gaia DR3 2534988314843345536`:** una **enana blanca fría a solo `141 pc`** (`plx = 22,8σ`, `pm = 135,4σ`, `RUWE = 1,005`, `M_G = 13,37`, `863` medidas planas en ZTF) aparece clasificada como **cuásar** tanto por **Gaia DR3** (que en `QSOC` da `z = 5,449` mientras `DSC` la clasifica como `whitedwarf`) como por la tubería automática de **DESI DR1 (`redrock`)**, que da **`z = 1,5694`** (`ZWARN = 0`, `sep = 0,131″`, `targetid = 39627791091638583`). Conviene inspeccionar directamente el espectro para distinguir entre un ajuste erróneo de una enana blanca DC sin líneas o una alineación casual de una estrella cercana delante de un cuásar de fondo.

### Hallazgos clave en cifras
- **Sin errores de descarga ZTF DR:** `OK = 1.852`, `EMPTY = 651`, **`ERROR = 0`**.
- **Más de la mitad son mezclas/halos:** **`1,177 / 2,279` (`51.6%`)** tienen otro objeto o halo brillante en `Gaia DR3 ≤ 30″`.
- **Trampas de ZTF cazadas:** **`52`** falsas alarmas por saltos entre campos (`OID`) y **`50`** destellos de 1 solo fotograma (`SINGLE_FRAME_GLINT`, como `3134666075509617152`: `χ² = 364,5 → χ²_trim = 1,58`). *Nota honesta:* la nova enana real **`ASASSN-17px`** (`UGSU`, estallido de `4,42 mag`) cayó en `SINGLE_FRAME_GLINT` porque ZTF solo pilló 1 noche de supererupción.
- **Blazares famosos con «movimiento propio fantasma»:** `MRK 501` (`pm = 13,2σ`, `RUWE = 2,94`), `MRK 421` (`pm = 5,0σ`) y `NGC 1275` (`pm = 4,5σ`, `RUWE = 1,64`) aparecen mezclados en la misma tabla que estrellas cercanas reales como `1420755291524381056` (**`pm = 364,0σ`**) o `ZTF J195021.01+604750.9` (`BY Dra`, **`pm = 131,7σ`**).

---

## Tablas destacadas

### 1. Todas las `13` estrellas exóticas / enanas blancas / CV escondidas en `vari_agn` (`Bucket 1`)

| Gaia DR3 `source_id` | `G` | `BP-RP` | `plx/err` | `pm/err` | `M_G` | `ztf_class` | VSX / DESI | Reason |
|---|---:|---:|---:|---:|---:|---|---|---|
| `2534988314843345536` | 19.12 | 0.39 | 22.83 | 135.40 | 13.37 | `FLAT_QUIET` | — / QSO HIZ | `ASTRO_WD_OVERRIDES_DESI_REDROCK_QSO` |
| `3795715384071564288` | 19.45 | 0.03 | 6.84 | 38.00 | 11.44 | `STOCHASTIC_IRREGULAR_VAR` | — / STAR WD | `DESI_DR1_STAR_EXOTIC_OR_CV` |
| `482999931779435264` | 17.08 | 0.92 | 1.01 | 6.48 | 5.61 | `DEEP_DIPPER_OR_ECLIPSING` | — / — | `PHOT_ASTRO_GALACTIC_EXOTIC` |
| `1189843208147277952` | 19.39 | 1.34 | 4.89 | 5.08 | 10.90 | `FLAT_QUIET` | — / — | `PHOT_ASTRO_GALACTIC_EXOTIC` |
| `990611155734118016` | 17.40 | 1.11 | 1.18 | 4.97 | 2.56 | `STOCHASTIC_IRREGULAR_VAR` | — / — | `PHOT_ASTRO_GALACTIC_EXOTIC` |
| `2683705264024996608` | 19.94 | 1.32 | 0.84 | 4.61 | 8.99 | `FLAT_QUIET` | — / — | `PHOT_ASTRO_GALACTIC_EXOTIC` |
| `1241620756887159424` | 20.74 | 0.78 | 0.25 | 4.38 | 9.36 | `INSUFFICIENT_ZTF` | — / — | `PHOT_ASTRO_GALACTIC_EXOTIC` |
| `3343402585604738432` | 17.94 | 1.28 | 3.12 | 3.27 | 6.15 | `PERIODIC_SHORT_OR_EB` | — / — | `PHOT_ASTRO_GALACTIC_EXOTIC` |
| `3155445917559318912` | 18.74 | 0.64 | -0.60 | 3.25 | — | `DEEP_DIPPER_OR_ECLIPSING` | — / — | `PHOT_ASTRO_GALACTIC_EXOTIC` |
| `3363863363126457344` | 20.40 | 1.33 | 0.51 | 3.19 | 8.27 | `SINGLE_FRAME_GLINT` | ASASSN-17px / — | `VSX_INDEP_CV_WD` |
| `1104693969675344256` | 18.76 | 1.33 | 3.21 | 2.96 | 7.85 | `FLAT_QUIET` | — / STAR K | `DESI_DR1_STAR_EXOTIC_OR_CV` |
| `141953960533257728` | 18.46 | 1.40 | 3.34 | 2.10 | 7.77 | `DEEP_DIPPER_OR_ECLIPSING` | — / — | `PHOT_ASTRO_GALACTIC_EXOTIC` |
| `686050656792080256` | 20.19 | 0.84 | 3.95 | 1.48 | 12.23 | `FLAT_QUIET` | — / STAR K | `DESI_DR1_STAR_EXOTIC_OR_CV` |

### 2. Top `10` estrellas galácticas de campo / periódicas (`Bucket 2`, ordenadas por `pm/err`)

| Gaia DR3 `source_id` | `G` | `BP-RP` | `plx/err` | `pm/err` | `N_ZTF` | `ztf_class` | VSX / DESI |
|---|---:|---:|---:|---:|---:|---|---|
| `1420755291524381056` | 14.36 | 0.99 | 122.85 | 363.99 | 4099 | `FLAT_QUIET` | — / — |
| `771622524341059328` | 17.70 | 2.55 | 28.87 | 269.36 | 1720 | `FLAT_QUIET` | — / — |
| `4600918745872295680` | 16.56 | 2.49 | 78.01 | 205.33 | 175 | `FLAT_QUIET` | — / — |
| `2237572824715007616` | 14.61 | 0.96 | 84.30 | 131.71 | 2498 | `FLAT_QUIET` | ZTF J195021.01+604750.9 / — |
| `3797393238814432256` | 18.06 | 2.22 | 9.83 | 98.79 | 573 | `FLAT_QUIET` | — / — |
| `1257082742231925248` | 18.18 | 0.72 | 1.61 | 81.45 | 1462 | `FLAT_QUIET` | — / STAR F |
| `3877030797295328896` | 17.69 | 1.09 | 2.67 | 44.08 | 891 | `FLAT_QUIET` | — / STAR K |
| `347285935954780416` | 18.32 | 1.69 | 4.19 | 26.22 | 1952 | `FLAT_QUIET` | — / — |
| `1176412467456071168` | 19.62 | 1.74 | 1.87 | 19.22 | 29 | `INSUFFICIENT_ZTF` | — / — |
| `4419331338231347840` | 19.96 | 1.93 | 0.86 | 7.15 | 414 | `FLAT_QUIET` | — / — |

### 3. Los `5` AGN/blazares limpios con `RUWE ≥ 1.4` (candidatos a chorro/galaxia anfitriona/lente/AGN dual)

| Gaia DR3 `source_id` | `G` | `pm/err` | `RUWE` | `W1-W2` | `LS` | DESI / VSX |
|---|---:|---:|---:|---:|---|---|
| `239421714972514688` | 14.05 | 4.50 | 1.64 | 1.006 | `—` | NGC 1275 |
| `1178582353653379200` | 17.84 | 5.10 | 1.80 | 0.516 | `PSF` | DESI GALAXY z=1.672 |
| `1352838630075616384` | 14.48 | 13.17 | 2.94 | 0.483 | `DUP` | MRK 501 |
| `1880123209431249792` | 17.20 | 4.59 | 1.45 | 0.953 | `DUP` | DESI QSO z=0.088 |
| `2467002693400034560` | 17.69 | 4.01 | 1.69 | 1.342 | `DUP` | — |

---

## Validación ciega contra DESI DR1 (`zwarn == 0`, sin `GALAXY` con `z ≤ 0.005`)

- **Evaluadas con espectro real:** **`64`** (`19` `STAR` + `45` `QSO/GALAXY`)
- **Abstenciones explícitas:** `40` mezcladas (`BLENDED`) + `13` ambiguas (`AMBIGUOUS`)
- **Decididas de forma binaria:** **`11/64`** (`17.2%` de cobertura)
  - `TP_star`: **5** · `FP_star`: **1** (*la única es `2534988314843345536`, WD a `141 pc` vs. QSO a `0,131″`!*)
  - `TN_extragal`: **4** · `FN_star_missed`: **1** (`2259097169279930368`, estrella K con `ls_type = REX`)
  - **Exactitud binaria:** **`81.8%`** (IC Wilson 95% `[52.3%, 94.9%]`) · **Precisión `STAR`:** **`83.3%`** (`[43.6%, 97.0%]`) · **Exhaustividad `STAR` (decididas / total con abstenciones):** **`83.3%`** / **`26.3%`** (`5/19`)

---

## Figuras de verificación

- ![Clasificación en 5 cajas y mezcla Gaia <=30"](../figures/fig1_agn_interlopers_5bucket_breakdown.png)
- ![Diagrama CMD y diagnóstico infrarrojo AllWISE W1-W2](../figures/fig2_cmd_wise_and_astrometry.png)
- ![Galería de curvas de luz ZTF DR sin recortar](../figures/fig3_ztf_lightcurves_showcase.png)
- ![Matriz de confusión ciega DESI DR1 y resumen de trampas](../figures/fig4_desi_blind_benchmark_and_traps.png)

---

## Reproducibilidad

- Pruebas unitarias sin conexión: `pytest c010_gaia_agn_interlopers/tests -q` (**16 pruebas**).
- Pipeline completo:
  1. `src/step1_fetch_catalogs.py` (muestra `N = 2,279` + cruces DESI DR1, AllWISE, LS DR10, Gaia `≤ 30″`, VSX, GALEX)
  2. `src/step2_ztf_sweep.py` (descarga ZTF DR en 12 hilos + 6 trampas + benchmark ciego DESI DR1; admite `--reclassify-only`)
  3. `src/step3_report_and_figures.py` (4 figuras 300 dpi + este informe)
  4. `src/step4_build_zenodo_release.py` (paquete `v1.0` verificado con SHA-256)
