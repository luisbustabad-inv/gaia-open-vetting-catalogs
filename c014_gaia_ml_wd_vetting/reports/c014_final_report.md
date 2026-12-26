# Color #14 — Complete All-Sky Multi-Survey Audit of Gaia DR3 ML Variable White Dwarf (`WD`) Candidates (`v1.1`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))

## Overview
- **Complete all-sky sample (`gaiadr3.vari_classifier_result`, `best_class_name = 'WD'`):** **910** stars (`774` in ZTF footprint `dec > -28°`).
- **Multi-survey coverage (`0` errors across every survey!):** `910/910` Gaia DR3 + `≤30"` GAVO neighbors (`94` blend/halo hits, `35` Sirius-like wide binaries), `882/910` Gentile Fusillo+21 (`91` SDSS spectra), `52` Culpan+22 + `23` Geier+20 hot subdwarfs, `67` Guidry+21 ZZ Cetis, `419/910` AllWISE (ESA Gaia TAP `allwise_oid` join), `910/910` AAVSO VSX, and **`750/774`** unclipped ZTF DR (`745` with `≥30` epochs; `520` reused from Colors #8–#9 + `254` freshly fetched from SNAD).
- **VSX provenance:** **`772/910` (84.8%)** are unvetted `Gaia DR2/eDR3/DR3` auto-copies (strictly excluded from ground truth!), `132` independent VSX entries, `6` absent from VSX.
- **Trap #7 echo:** `23` stars in this WD catalog carry `in_qso_candidates = True`.

## Final 5-Bucket Classification (`N = 910`)
| Bucket | Count | % |
|---|---:|---:|
| `CONFIRMED_OR_STRONG_WD_PULSATOR` | **227** | 24.9% |
| `CONFIRMED_OR_STRONG_WD_BINARY_ROTATOR_OR_CV` | **110** | 12.1% |
| `LUMINOUS_HOT_SUBDWARF_OR_NON_WD_INTERLOPER` | **88** | 9.7% |
| `BLENDED_HALO_OR_UNCONFIRMED_FLAT_FP` | **360** | 39.6% |
| `LOW_ZTF_SOUTHERN_OR_UNRESOLVED_WD_CANDIDATE` | **125** | 13.7% |

## Blind Physics-Only Benchmark (Zero VSX / Guidry+21 Labels)
- **Guidry+21 ZZ Ceti pulsator recovery (clean, `n_ZTF ≥ 30`):** **`56/65 (86.15%)`** — comprising **`9`** coherent `< 30 min` (`BLIND_COHERENT_PULSATOR`, `LONO log₁₀FAP ≤ -6`) + **`47`** multi-mode instability-strip variables (`BLIND_STRIP_MULTIMODE_PULSATOR`, `χ²_trim ≥ 2.0`) (any ZTF variability: **`64/65 (98.46%)`**)
- **Independent VSX `ZZ*` (`ZZ`, `ZZA`, `ZZB`, `ZZO`) pulsator recovery:** **`37/54 (68.52%)`** (any ZTF variability: **`44/54 (81.48%)`**)
- **Independent VSX WD Binary / CV / Rotator / `DSCT` recovery:** **`26/31 (83.87%)`** orbital/CV/BLS/ultra-rapid (any ZTF variability: **`30/31 (96.77%)`**)
- **Geier+20 Confirmed Hot Subdwarfs rejected (`LUMINOUS_NON_WD`):** **`23/23 (100.00%)`**

### Guidry+21 Breakdown by Subtype (Clean, `n_ZTF ≥ 30`)
| `guidry21_class` | `N` | Coherent | Strip Multimode | Pulsator-Class Total | Orbital/CV | Off-Strip Unres. | Flat |
|---|---:|---:|---:|---:|---:|---:|---:|
| `CV` | 4 | 0 | 1 | **1/4** | 2 | 1 | 0 |
| `TR` | 1 | 0 | 0 | **0/1** | 0 | 1 | 0 |
| `V` | 21 | 0 | 19 | **19/21** | 1 | 0 | 1 |
| `ZZ` | 24 | 6 | 17 | **23/24** | 0 | 1 | 0 |
| `cCV` | 1 | 0 | 0 | **0/1** | 1 | 0 | 0 |
| `cTR` | 1 | 0 | 0 | **0/1** | 1 | 0 | 0 |
| `cZZ` | 13 | 3 | 10 | **13/13** | 0 | 0 | 0 |

## Dual-Regime Time-Series Protocol (Post-Audit)
- **Non-overlapping bands:** Regime A orbital/rotational/BLS strictly `0.2–48.0 c/d` (`P ≥ 1800 s`); Regime B high-frequency strictly `48.05–720.0 c/d` (`P = 120–1798 s`).
- **Anti-alias & multi-night gates in Regime B:** masks integer solar harmonics across `[48.05, 720] c/d` and sidereal harmonics `≤ 100 c/d`, rejects low-frequency red-noise dominance (`ztf_low_freq_power ≥ 0.10` and `> 1.5 × ppow`), and requires **mandatory Leave-One-Night-Out `log₁₀(FAP) ≤ -6.0`**.
- **SDSS atmosphere awareness:** `DBV_V777_HER` is restricted to spectroscopically confirmed He-atmosphere WDs (`DB`, `DBA`, `DBZ`, `DBZA`, `DBQ`); unconfirmed `21–32 kK` stars without spectra receive `DBV_CAND_NO_SPEC` and require a coherent `< 30 min` period (not `χ²_trim ≥ 2.0` alone) to enter `CONFIRMED_OR_STRONG_WD_PULSATOR`.

## Top 15 Unvetted Coherent `< 30 min` WD Pulsator Candidates (DAV / DBV / GW Vir Strips — `31` total!)
None of these appear in independent AAVSO VSX or Guidry+21 (`table5`/`table6`). All pass `log₁₀(FAP) ≤ -6`, `LONO log₁₀(FAP) ≤ -6`, dual-band SNR `≥ 3`, clean halo, and harmonic/red-noise guards. Cross-matches with Color #12 (`c012_wd_ultrashort_bls_sweep`) are noted honestly.

> **Atmosphere caveat (`DBV_CAND_NO_SPEC`):** The 3 `DBV_CAND_NO_SPEC` candidates (`2861452348130844160` at `P = 1389.2 s`, `2724714646854018048` at `P = 280.3 s`, and `1637431649964103040` at `P = 484.4 s`; vs. `28` `DAV_ZZ_CETI`) are **pending spectroscopic confirmation** of a helium (`DB`) atmosphere. If spectroscopy instead shows a hydrogen (`DA`) atmosphere at `Teff_H ≈ 21.1–23.6 kK`, they lie outside all pulsation strips and are rapid rotators or compact binaries (particularly `2861452348130844160`, whose `1389.2 s` period is long for a DBV).

| Gaia DR3 `source_id` | `G` | `M_G` | `Teff_H` (K) | Strip | `P` (s) | `amp` | `log₁₀(FAP)` | `LONO` | `χ²_trim` | Color #12 |
|---|---:|---:|---:|---|---:|---:|---:|---:|---:|---|
| `4491980748701631616` | 16.15 | 11.70 | 11,753 | `DAV_ZZ_CETI` | 260.2 | 0.018 | -186.9 | -172.1 | 2.54 | not in c012 |
| `362222801417874816` | 16.31 | 10.75 | 10,486 | `DAV_ZZ_CETI` | 472.4 | 0.016 | -138.2 | -138.0 | 2.29 | `FALSE_POSITIVE_ALIAS_BLEND_OR_SINGLE_NIGHT` |
| `436085007572835072` | 16.30 | 11.78 | 12,058 | `DAV_ZZ_CETI` | 361.8 | 0.021 | -121.1 | -120.3 | 2.99 | `FALSE_POSITIVE_ALIAS_BLEND_OR_SINGLE_NIGHT` |
| `1747832062024486912` | 16.42 | 11.85 | 11,311 | `DAV_ZZ_CETI` | 305.5 | 0.025 | -104.4 | -88.6 | 4.75 | not in c012 |
| `3937174946624964224` | 16.28 | 11.74 | 12,112 | `DAV_ZZ_CETI` | 257.8 | 0.023 | -101.3 | -101.6 | 3.23 | `FALSE_POSITIVE_ALIAS_BLEND_OR_SINGLE_NIGHT` |
| `1215329685816059520` | 17.20 | 11.79 | 11,289 | `DAV_ZZ_CETI` | 275.0 | 0.021 | -94.9 | -94.0 | 2.17 | `FALSE_POSITIVE_ALIAS_BLEND_OR_SINGLE_NIGHT` |
| `1669095729418204416` | 16.12 | 11.28 | 12,776 | `DAV_ZZ_CETI` | 282.6 | 0.008 | -84.5 | -84.6 | 1.58 | `FALSE_POSITIVE_ALIAS_BLEND_OR_SINGLE_NIGHT` |
| `2861452348130844160` | 16.81 | 11.85 | 23,579 | `DBV_CAND_NO_SPEC` | 1389.2 | 0.032 | -84.0 | -83.9 | 3.35 | not in c012 |
| `4250461749665556224` | 16.46 | 11.90 | 11,389 | `DAV_ZZ_CETI` | 205.7 | 0.014 | -74.8 | -71.6 | 2.22 | not in c012 |
| `2724714646854018048` | 17.50 | 10.42 | 22,135 | `DBV_CAND_NO_SPEC` | 280.3 | 0.019 | -49.6 | -48.7 | 2.01 | not in c012 |
| `3166867511205072128` | 17.22 | 11.82 | 11,512 | `DAV_ZZ_CETI` | 453.7 | 0.018 | -40.5 | -37.3 | 3.02 | `FALSE_POSITIVE_ALIAS_BLEND_OR_SINGLE_NIGHT` |
| `192370146377407872` | 17.46 | 11.55 | 11,882 | `DAV_ZZ_CETI` | 301.5 | 0.016 | -33.1 | -29.1 | 1.82 | `FALSE_POSITIVE_ALIAS_BLEND_OR_SINGLE_NIGHT` |
| `2163427876590946560` | 16.19 | 10.98 | 10,018 | `DAV_ZZ_CETI` | 373.3 | 0.006 | -32.1 | -28.7 | 1.05 | not in c012 |
| `300690454234750208` | 18.62 | 11.72 | 10,745 | `DAV_ZZ_CETI` | 552.4 | 0.031 | -27.1 | -26.6 | 3.03 | not in c012 |
| `3108589752806346112` | 16.84 | 11.96 | 11,266 | `DAV_ZZ_CETI` | 676.9 | 0.021 | -26.2 | -6.3 | 8.43 | `FALSE_POSITIVE_ALIAS_BLEND_OR_SINGLE_NIGHT` |

## Unvetted Ultra-Rapid (`< 30 min`) Off-Strip WD Rotator / Compact Binary Candidates (`4` total)
Coherent multi-night `< 30 min` signals (`log₁₀(FAP) ≤ -6`, `LONO ≤ -6`) located **outside** the DAV/DBV/GW Vir instability strips (e.g., cool magnetic WD rotators or ultra-compact double-WD binaries). Routed cleanly to `CONFIRMED_OR_STRONG_WD_BINARY_ROTATOR_OR_CV` to keep the pulsator bucket pure.

| Gaia DR3 `source_id` | `G` | `M_G` | `Teff_H` (K) | SDSS | `P` (s) | `amp` | `log₁₀(FAP)` | `LONO` | `χ²_trim` | Color #12 Reconciliation |
|---|---:|---:|---:|---|---:|---:|---:|---:|---:|---|
| `6844375121726139520` | 16.41 | 13.58 | 7,914 | — | 637.7 | 0.044 | -195.8 | -194.7 | 6.11 | `CONFIRMED_SHORT_PERIOD_PULSATOR_OR_ELLIPSOIDAL` |
| `3161618477052648192` | 17.40 | 13.55 | 7,595 | — | 1733.6 | 0.027 | -114.3 | -103.5 | 2.12 | `CONFIRMED_SHORT_PERIOD_PULSATOR_OR_ELLIPSOIDAL` |
| `3302538209462061696` | 17.07 | 11.30 | 34,058 | DC | 1748.0 | 0.075 | -44.1 | -44.0 | 16.09 | `CANDIDATE_SHALLOW_TRANSIT_OR_ECLIPSER` |
| `3598424931753893888` | 16.43 | 13.34 | 8,772 | — | 884.7 | 0.024 | -27.0 | -26.3 | 2.06 | `FALSE_POSITIVE_ALIAS_BLEND_OR_SINGLE_NIGHT` |

> **Color #12 reconciliation (`c012_reconciliation_note` column):** Explicit reconciliation notes are recorded in `color14_ml_wd_master.csv` for all 4 off-strip rapid signals (`6844375121726139520` `637.71 s` & `3161618477052648192` `1,733.58 s` concordant `PULS_OR_ELL`, `3302538209462061696` `1,747.99 s` concordant `TRANSIT_CAND`, `3598424931753893888` `884.73 s` `c012` FP vs `c014` LONO-clean).

## Four Chen+20 `DSCT`-Mislabeled Periodic White Dwarfs (`3` clean in Binary/Rot/CV + `1` halo-contaminated)
Three clean periodic WDs sit in `CONFIRMED_OR_STRONG_WD_BINARY_ROTATOR_OR_CV`, while `2043899619620928000` (`G = 17.72`) lies `19.5"` from a `G = 11.99` bright star (`ΔG = 5.7 mag`, Trap #5 halo glare) and is placed in `BLENDED_HALO_OR_UNCONFIRMED_FLAT_FP`.

| Gaia DR3 `source_id` | VSX Name | `M_G` | `BP-RP` | `GF21 Pwd` | `Teff_H` (K) | `P_ZTF` (h) | Halo | Final Bucket |
|---|---|---:|---:|---:|---:|---:|---|---|
| `2043899619620928000` | `ZTF J185924.75+330157.4` | 12.90 | 0.21 | 0.993 | 9,324 | 1.63 | `BRIGHT_STAR_HALO_GLARE_30ARC` | `BLENDED_HALO_OR_UNCONFIRMED_FLAT_FP` |
| `2206722349507123456` | `ZTF J222539.10+655030.7` | 9.80 | -0.33 | 0.998 | 28,314 | 1.60 | `CLEAN` | `CONFIRMED_OR_STRONG_WD_BINARY_ROTATOR_OR_CV` |
| `2191618770599895296` | `ZTF J212738.71+593756.2` | 9.96 | -0.06 | 0.993 | 13,777 | 2.17 | `CLEAN` | `CONFIRMED_OR_STRONG_WD_BINARY_ROTATOR_OR_CV` |
| `2095490942878080256` | `ZTF J183243.43+354518.5` | 9.59 | -0.26 | 0.994 | 24,511 | 1.51 | `CLEAN` | `CONFIRMED_OR_STRONG_WD_BINARY_ROTATOR_OR_CV` |

## Figures
- [fig1_wd_5bucket_breakdown.png](../figures/fig1_wd_5bucket_breakdown.png)
- [fig2_gaia_cmd_and_instability_strip.png](../figures/fig2_gaia_cmd_and_instability_strip.png)
- [fig3_top_new_pulsators_and_periods.png](../figures/fig3_top_new_pulsators_and_periods.png)
- [fig4_blind_benchmark_and_traps.png](../figures/fig4_blind_benchmark_and_traps.png)

## Resumen en Español
Auditoría completa en todo el cielo de las **910 candidatas a enanas blancas variables (`WD`)** del clasificador de *machine learning* de Gaia DR3 (`gaiadr3.vari_classifier_result`), cruzadas con **GAVO `≤30"`**, **Gentile Fusillo+21** (`882` exactas, `91` espectros SDSS), **Culpan+22 (`52`)**, **Geier+20 (`23`)**, **Guidry+21 (`67`)**, **AllWISE (`419`)**, **AAVSO VSX** (`910/910`) y **ZTF DR** (`750/774` en `dec > -28°`, bandas no solapadas `0.2–48 c/d` y `48.05–720 c/d`, máscara de armónicos, guardia de ruido rojo y validación obligatoria `LONO ≤ -6`, **`0` errores**).
- **Hallazgo clave en VSX:** el **`84.8%` (`772/910`)** son autocopias automáticas de Gaia sin revisar.
- **Nuevas pulsantes en franja:** **`31`** candidatas coherentes `< 30 min` (`log₁₀FAP ≤ -6`, `LONO ≤ -6`, halo limpio) dentro de DAV/DBV/GW Vir ausentes en VSX independiente y en `Guidry+21` (`28` `DAV_ZZ_CETI` encabezadas por **`4491980748701631616`** `11,753 K / 260.2 s`, más `3` `DBV_CAND_NO_SPEC` —incluida **`2861452348130844160`** `1389.2 s`, periodo largo para una DBV— **pendientes de confirmación espectroscópica** de atmósfera de He, pues si fuesen DA a `21–24 kK` serían rotadoras o binarias fuera de franja).
- **Ultrarrápidas fuera de franja (`CONFIRMED_OR_STRONG_WD_BINARY_ROTATOR_OR_CV`):** **`4`** rotadoras magnéticas o binarias compactas WD+WD `< 30 min` con `LONO ≤ -6`, encabezadas por **`6844375121726139520`** (`7,914 K`, `P = 637.7 s = 10.6 min`, confirmada también en Color #12).
- **Validación ciega:** **`56/65 (86.2%)`** de las ZZ Ceti de `Guidry+21` recuperadas (`9` coherentes `< 30 min` + `47` multimodo en franja con `χ²_trim ≥ 2.0`; **`98.5%`** como variables), y **`23/23 (100.0%)`** de las subenanas calientes de `Geier+20` rechazadas.
- **Limpieza:** **`88`** intrusas luminosas/subenanas calientes, **`94`** mezclas/halos `≤30"` (`35` binarias anchas tipo Sirio), **`286`** falsos positivos planos en ZTF y **`4`** enanas blancas periódicas etiquetadas como `DSCT` en Chen+20 (**`3`** limpias en el grupo de binarias/rotadoras + **`1`** afectada por el halo de una estrella brillante vecina, Trampa #5).
