# Color #14 — Complete All-Sky Multi-Survey Audit of Gaia DR3 ML Variable White Dwarf (`WD`) Candidates (`v1.0`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))

## Overview
- **Complete all-sky sample (`gaiadr3.vari_classifier_result`, `best_class_name = 'WD'`):** **910** stars (`774` in ZTF footprint `dec > -28°`).
- **Multi-survey coverage (`0` errors across every survey!):** `910/910` Gaia DR3 + `≤30"` GAVO neighbors (`94` blend/halo hits, `35` Sirius-like wide binaries), `882/910` Gentile Fusillo+21 (`91` SDSS spectra), `52` Culpan+22 + `23` Geier+20 hot subdwarfs, `67` Guidry+21 ZZ Cetis, `419/910` AllWISE (ESA Gaia TAP `allwise_oid` join), `910/910` AAVSO VSX, and **`750/774`** unclipped ZTF DR (`745` with `≥30` epochs; `520` reused from Colors #8–#9 + `254` freshly fetched from SNAD).
- **VSX provenance:** **`772/910` (84.8%)** are unvetted `Gaia DR2/eDR3/DR3` auto-copies (strictly excluded from ground truth!), `132` independent VSX entries, `6` absent from VSX.
- **Trap #7 echo:** `23` stars in this WD catalog carry `in_qso_candidates = True`.

## Final 5-Bucket Classification (`N = 910`)
| Bucket | Count | % |
|---|---:|---:|
| `CONFIRMED_OR_STRONG_WD_PULSATOR` | **237** | 26.0% |
| `CONFIRMED_OR_STRONG_WD_BINARY_ROTATOR_OR_CV` | **105** | 11.5% |
| `LUMINOUS_HOT_SUBDWARF_OR_NON_WD_INTERLOPER` | **88** | 9.7% |
| `BLENDED_HALO_OR_UNCONFIRMED_FLAT_FP` | **359** | 39.5% |
| `LOW_ZTF_SOUTHERN_OR_UNRESOLVED_WD_CANDIDATE` | **121** | 13.3% |

## Blind Physics-Only Benchmark (Zero VSX / Guidry+21 Labels)
- **Guidry+21 ZZ Ceti pulsator recovery (clean, `n_ZTF ≥ 30`):** **`55/65 (84.62%)`** (any ZTF variability: **`64/65 (98.46%)`**)
- **Independent VSX `ZZ*` (`ZZ`, `ZZA`, `ZZB`, `ZZO`) pulsator recovery:** **`38/54 (70.37%)`** (any ZTF variability: **`44/54 (81.48%)`**)
- **Independent VSX WD Binary / CV / Rotator / `DSCT` recovery:** **`26/31 (83.87%)`** orbital/CV/BLS (any ZTF variability: **`30/31 (96.77%)`**)
- **Geier+20 Confirmed Hot Subdwarfs rejected (`LUMINOUS_NON_WD`):** **`23/23 (100.00%)`**

## Top 15 Unvetted Coherent `< 30 min` Pulsator / Ultra-Rapid WD Candidates (`41` total!)
None of these appear in independent AAVSO VSX or Guidry+21 (`table5`/`table6`). Cross-matches with Color #12 (`c012_wd_ultrashort_bls_sweep`) are noted honestly.

| Gaia DR3 `source_id` | `G` | `M_G` | `Teff_H` (K) | Strip | `P` (s) | `amp` | `log₁₀(FAP)` | `χ²_trim` | Color #12 |
|---|---:|---:|---:|---|---:|---:|---:|---:|---|
| `6844375121726139520` | 16.41 | 13.58 | 7,914 | `OFF_STRIP_WD` | 637.7 | 0.044 | -195.8 | 6.11 | `CONFIRMED_SHORT_PERIOD_PULSATOR_OR_ELLIPSOIDAL` |
| `4491980748701631616` | 16.15 | 11.70 | 11,753 | `DAV_ZZ_CETI` | 260.2 | 0.018 | -186.9 | 2.54 | not in c012 |
| `362222801417874816` | 16.31 | 10.75 | 10,486 | `DAV_ZZ_CETI` | 472.4 | 0.016 | -138.2 | 2.29 | `FALSE_POSITIVE_ALIAS_BLEND_OR_SINGLE_NIGHT` |
| `436085007572835072` | 16.30 | 11.78 | 12,058 | `DAV_ZZ_CETI` | 361.8 | 0.021 | -121.1 | 2.99 | `FALSE_POSITIVE_ALIAS_BLEND_OR_SINGLE_NIGHT` |
| `3161618477052648192` | 17.40 | 13.55 | 7,595 | `OFF_STRIP_WD` | 1733.6 | 0.027 | -114.3 | 2.12 | `CONFIRMED_SHORT_PERIOD_PULSATOR_OR_ELLIPSOIDAL` |
| `1747832062024486912` | 16.42 | 11.85 | 11,311 | `DAV_ZZ_CETI` | 305.5 | 0.025 | -104.4 | 4.75 | not in c012 |
| `3937174946624964224` | 16.28 | 11.74 | 12,112 | `DAV_ZZ_CETI` | 257.8 | 0.023 | -101.3 | 3.23 | `FALSE_POSITIVE_ALIAS_BLEND_OR_SINGLE_NIGHT` |
| `1215329685816059520` | 17.20 | 11.79 | 11,289 | `DAV_ZZ_CETI` | 275.0 | 0.021 | -94.9 | 2.17 | `FALSE_POSITIVE_ALIAS_BLEND_OR_SINGLE_NIGHT` |
| `1669095729418204416` | 16.12 | 11.28 | 12,776 | `DAV_ZZ_CETI` | 282.6 | 0.008 | -84.5 | 1.58 | `FALSE_POSITIVE_ALIAS_BLEND_OR_SINGLE_NIGHT` |
| `2861452348130844160` | 16.81 | 11.85 | 23,579 | `DBV_V777_HER` | 1389.2 | 0.032 | -84.0 | 3.35 | not in c012 |
| `4250461749665556224` | 16.46 | 11.90 | 11,389 | `DAV_ZZ_CETI` | 205.7 | 0.014 | -74.8 | 2.22 | not in c012 |
| `2724714646854018048` | 17.50 | 10.42 | 22,135 | `DBV_V777_HER` | 280.3 | 0.019 | -49.6 | 2.01 | not in c012 |
| `3302538209462061696` | 17.07 | 11.30 | 34,058 | `OFF_STRIP_WD` | 1748.0 | 0.075 | -44.1 | 16.09 | `CANDIDATE_SHALLOW_TRANSIT_OR_ECLIPSER` |
| `3166867511205072128` | 17.22 | 11.82 | 11,512 | `DAV_ZZ_CETI` | 453.7 | 0.018 | -40.5 | 3.02 | `FALSE_POSITIVE_ALIAS_BLEND_OR_SINGLE_NIGHT` |
| `192370146377407872` | 17.46 | 11.55 | 11,882 | `DAV_ZZ_CETI` | 301.5 | 0.016 | -33.1 | 1.82 | `FALSE_POSITIVE_ALIAS_BLEND_OR_SINGLE_NIGHT` |

## Four Chen+20 `DSCT`-Mislabeled Periodic White Dwarfs
| Gaia DR3 `source_id` | VSX Name | `M_G` | `BP-RP` | `GF21 Pwd` | `Teff_H` (K) | `P_ZTF` (h) | Halo |
|---|---|---:|---:|---:|---:|---:|---|
| `2043899619620928000` | `ZTF J185924.75+330157.4` | 12.90 | 0.21 | 0.993 | 9,324 | 1.63 | `BRIGHT_STAR_HALO_GLARE_30ARC` |
| `2206722349507123456` | `ZTF J222539.10+655030.7` | 9.80 | -0.33 | 0.998 | 28,314 | 1.60 | `CLEAN` |
| `2191618770599895296` | `ZTF J212738.71+593756.2` | 9.96 | -0.06 | 0.993 | 13,777 | 2.17 | `CLEAN` |
| `2095490942878080256` | `ZTF J183243.43+354518.5` | 9.59 | -0.26 | 0.994 | 24,511 | 1.51 | `CLEAN` |

## Figures
- [fig1_wd_5bucket_breakdown.png](../figures/fig1_wd_5bucket_breakdown.png)
- [fig2_gaia_cmd_and_instability_strip.png](../figures/fig2_gaia_cmd_and_instability_strip.png)
- [fig3_top_new_pulsators_and_periods.png](../figures/fig3_top_new_pulsators_and_periods.png)
- [fig4_blind_benchmark_and_traps.png](../figures/fig4_blind_benchmark_and_traps.png)

## Resumen en Español
Auditoría completa en todo el cielo de las **910 candidatas a enanas blancas variables (`WD`)** del clasificador de *machine learning* de Gaia DR3 (`gaiadr3.vari_classifier_result`), cruzadas con **GAVO `≤30"`**, **Gentile Fusillo+21** (`882` exactas, `91` espectros SDSS), **Culpan+22 (`52`)**, **Geier+20 (`23`)**, **Guidry+21 (`67`)**, **AllWISE (`419`)**, **AAVSO VSX** (`910/910`) y **ZTF DR** (`750/774` en `dec > -28°`, con análisis dual `RFFT+LS` de `120–1800 s` y `BLS 120k`, **`0` errores**).
- **Hallazgo clave en VSX:** el **`84.8%` (`772/910`)** son autocopias automáticas de Gaia sin revisar.
- **Nuevas pulsantes / ultrarrápidas:** **`41`** candidatas coherentes `< 30 min` (`log₁₀FAP ≤ -6`, halo limpio) ausentes en VSX independiente y en `Guidry+21` — destacando **`6844375121726139520`** (`7,914 K`, `P = 637.7 s = 10.6 min`, confirmada también en Color #12) y **`4491980748701631616`** (`11,753 K`, `P = 260.2 s`, ZZ Ceti clásica).
- **Validación ciega:** **`55/65 (84.6%)`** de las ZZ Ceti de `Guidry+21` recuperadas como pulsantes (`98.5%` como variables), y **`23/23 (100.0%)`** de las subenanas calientes de `Geier+20` rechazadas.
- **Limpieza:** **`88`** intrusas luminosas/subenanas calientes, **`94`** mezclas/halos `≤30"` (`35` binarias anchas tipo Sirio), **`285`** falsos positivos planos en ZTF y **`4`** enanas blancas periódicas etiquetadas erróneamente como `DSCT`.
