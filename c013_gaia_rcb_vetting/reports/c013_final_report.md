# Color #13 — Complete All-Sky Multi-Survey Audit of Gaia DR3 ML R Coronae Borealis (`RCB`) Candidates (`v1.1`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))

## Overview
- **Complete all-sky sample (`gaiadr3.vari_classifier_result`, `best_class_name = 'RCB'`):** **153** stars (`130` Galactic, `21` LMC, `2` SMC)
- **Multi-survey coverage:** `153/153` Gaia DR3 + `<= 30"` GAVO neighbors (`120` with `< 6"` WISE blend neighbors), `145/153` AllWISE + 2MASS (Harvard VizieR `II/328/allwise`), `149/153` with `>= 4` clean 10.5-yr NEOWISE-R visits (`sep <= 3.0"` per exposure, W2 upper-limit safe, sub-Nyquist LS on `[366, 1000] d`, **`0` errors**), `61/69` `dec > -28°` with unclipped ZTF DR (diurnal/rational alias-masked LS, **`0` errors**), `152/153` Harvard VizieR AAVSO VSX (**`0` errors**), `43` Tisserand+2020, `2` Tisserand+2022.
- **VSX provenance:** `141` independent VSX entries, **`11` `Gaia DR2/DR3 ...` auto-copies** (strictly excluded from ground truth!), `1` absent from VSX.
- **Trap #13 discovered & fixed (`pandas` `"NA"` → `NaN`):** Default `pandas.read_csv()` silently converted AAVSO VSX fast classical nova **`Type = "NA"`** labels (`V5667 Sgr`, `V5933 Sgr`; `3` total `NA*` novae) into missing `NaN` values. Fixed with `keep_default_na=False`.

## Final 5-Bucket Classification (`N = 153`)
| Bucket | Count | % |
|---|---:|---:|
| `CONFIRMED_OR_STRONG_RCB` | **107** | 69.9% |
| `CANDIDATE_DUSTY_DYPER_OR_RVB_NEEDING_SPECTRA` | **19** | 12.4% |
| `PERIODIC_LPV_MIRA_OR_SR_CONTAMINANT` | **13** | 8.5% |
| `TRANSIENT_SN_NOVA_OR_YSO_INTERLOPER` | **9** | 5.9% |
| `DUSTFREE_BLENDED_OR_OPTICAL_ARTIFACT` | **5** | 3.3% |

## Blind Physics-Only Benchmark (Zero VSX / Tisserand Labels)
- **Independent VSX `RCB` recovery (all `99`):** **`86/99 (86.87%)`** | **excl. `HH Per` (`98`):** **`86/98 (87.76%)`**
- **Confirmed non-LPV impostors rejected (`SN II`, `SN Ib`, `N`, `NA`, `NA:`, `YSO`, `SR|YSO`, `ROT`, `GCAS:`, `*`):** **`12/12 (100.00%)`**
- **Mira / SR / LPV contaminants rejected (`neo_ls_r2 >= 0.82` / mild dust / low range):** **`8/13 (61.54%)`**
- **Combined non-RCB rejection:** **`20/25 (80.00%)`**
- **`DYPer / RVB` ambiguous cousins (excluded from binary impostor headline):** `4/9` RCB-like vs. `5/9` diverted — spectroscopy required to separate cool carbon cousins from true RCBs.

## Unvetted Strong RCB Candidates by ZTF Coverage (`8` total: `3` with ZTF, `5` no-ZTF southern/outside footprint)
| Gaia DR3 `source_id` | Region | `Dec` | `n_ztf_tot` (`zg`/`zr`) | `has_ztf_coverage` | `W1-W2` | `dW1` | VSX Provenance |
|---|---|---:|---:|---|---:|---:|---|
| `4103018546131501184` | `GALACTIC` | -15.60° | 338 (338/0) | Yes | 1.03 | 1.26 | `VSX_INDEPENDENT` |
| `5283115923663063808` | `LMC` | -67.67° | 0 (0/0) | No | 0.73 | 0.79 | `VSX_GAIA_AUTO` |
| `5962697118452441088` | `GALACTIC` | -36.68° | 0 (0/0) | No | 1.62 | 1.49 | `VSX_GAIA_AUTO` |
| `2083760150252527104` | `GALACTIC` | +47.46° | 1038 (41/997) | Yes | 0.47 | 1.13 | `VSX_INDEPENDENT` |
| `5958492040579687168` | `GALACTIC` | -43.49° | 0 (0/0) | No | 1.78 | 0.98 | `VSX_GAIA_AUTO` |
| `4110411314342811776` | `GALACTIC` | -24.79° | 578 (179/399) | Yes | 0.79 | 1.04 | `VSX_INDEPENDENT` |
| `5845550927709092352` | `GALACTIC` | -67.62° | 0 (0/0) | No | 1.08 | 0.71 | `VSX_GAIA_AUTO` |
| `5963691390536273536` | `GALACTIC` | -45.03° | 0 (0/0) | No | 0.73 | 0.71 | `VSX_INDEPENDENT` |

## Complete Audit of All 11 `VSX_GAIA_AUTO` Auto-Copies
Breakdown: `{'CANDIDATE_DUSTY_DYPER_OR_RVB_NEEDING_SPECTRA': 5, 'CONFIRMED_OR_STRONG_RCB': 4, 'DUSTFREE_BLENDED_OR_OPTICAL_ARTIFACT': 2}`

| Gaia DR3 `source_id` | VSX Auto-Copy | Final Bucket | Blind Class | `W1-W2` | `W2-W3` | `range_G` | `skew_G` | `dW1` | `R²` | T2020 |
|---|---|---|---|---:|---:|---:|---:|---:|---:|---|
| `5239401196775855616` | `Gaia DR3 5239401196775855616` | `CANDIDATE_DUSTY_DYPER_OR_RVB_NEEDING_SPECTRA` | `BLIND_DUSTY_AMBIGUOUS` | -0.03 | 0.12 | 3.27 | 1.16 | 2.28 | 0.09 | — |
| `4070603878208934912` | `Gaia DR3 4070603878208934912` | `CANDIDATE_DUSTY_DYPER_OR_RVB_NEEDING_SPECTRA` | `BLIND_DUSTY_AMBIGUOUS` | 0.60 | 2.11 | 2.44 | 0.37 | 0.49 | 0.46 | — |
| `4047428367726005376` | `Gaia DR3 4047428367726005376` | `CANDIDATE_DUSTY_DYPER_OR_RVB_NEEDING_SPECTRA` | `BLIND_DUSTY_AMBIGUOUS` | 0.95 | 2.38 | 1.19 | 1.09 | 0.49 | 0.47 | — |
| `5255601809101588096` | `Gaia DR3 5255601809101588096` | `CANDIDATE_DUSTY_DYPER_OR_RVB_NEEDING_SPECTRA` | `BLIND_DUSTY_AMBIGUOUS` | 1.24 | 1.92 | 4.67 | 3.87 | 2.05 | 0.14 | — |
| `5982550798063894656` | `Gaia DR3 5982550798063894656` | `CANDIDATE_DUSTY_DYPER_OR_RVB_NEEDING_SPECTRA` | `BLIND_DUSTY_AMBIGUOUS` | — | — | 8.38 | -0.06 | 3.35 | — | — |
| `5283115923663063808` | `Gaia DR3 5283115923663063808` | `CONFIRMED_OR_STRONG_RCB` | `BLIND_RCB_LIKE` | 0.73 | 0.83 | 5.46 | 0.34 | 0.79 | 0.71 | — |
| `5845550927709092352` | `Gaia DR2 5845550927709092352` | `CONFIRMED_OR_STRONG_RCB` | `BLIND_RCB_LIKE` | 1.08 | 1.54 | 6.44 | 3.12 | 0.71 | 0.37 | IRAS_13203-6721 |
| `5962697118452441088` | `Gaia DR2 5962697118452441088` | `CONFIRMED_OR_STRONG_RCB` | `BLIND_RCB_LIKE` | 1.62 | 1.53 | 7.56 | 2.31 | 1.49 | 0.38 | 2MASS_J17355307-3641040 |
| `5958492040579687168` | `Gaia DR2 5958492040579687168` | `CONFIRMED_OR_STRONG_RCB` | `BLIND_RCB_LIKE` | 1.78 | 2.07 | 6.63 | 0.59 | 0.98 | 0.24 | — |
| `4171909821491719680` | `Gaia DR3 4171909821491719680` | `DUSTFREE_BLENDED_OR_OPTICAL_ARTIFACT` | `BLIND_DUSTFREE_NON_RCB` | -0.30 | 3.85 | 4.26 | 0.37 | 0.73 | 0.64 | — |
| `4090248818087957120` | `Gaia DR3 4090248818087957120` | `DUSTFREE_BLENDED_OR_OPTICAL_ARTIFACT` | `BLIND_DUSTFREE_NON_RCB` | -0.04 | 1.36 | 1.88 | 1.39 | 0.61 | 0.25 | — |

## Notable Caught Interlopers & Outliers
| Object | Gaia DR3 `source_id` | VSX Type | Final Bucket | Key Evidence |
|---|---|---|---|---|
| **SN 2016bkv** | `804441434609085824` | `SN II` | `TRANSIENT_SN_NOVA_OR_YSO_INTERLOPER` | Type II supernova caught fading in Gaia DR3; missing AllWISE |
| **MASTER OT J120451.50+265946.6** | `4006644943123933696` | `SN Ib` | `TRANSIENT_SN_NOVA_OR_YSO_INTERLOPER` | Type Ib supernova caught fading in Gaia DR3; flat NEOWISE (`dW1=0.00`) |
| **V2944 Oph** | `4122623903580674432` | `N` | `TRANSIENT_SN_NOVA_OR_YSO_INTERLOPER` | Classical nova; `range_G=10.02`, negative `skew=-1.19`, `W1-W2=-0.19` |
| **V2949 Oph** | `4110373660417720192` | `NA:` | `TRANSIENT_SN_NOVA_OR_YSO_INTERLOPER` | Fast classical nova; negative `skew=-2.07`, missing AllWISE |
| **V5667 Sgr** | `4064698332508537728` | `NA` | `TRANSIENT_SN_NOVA_OR_YSO_INTERLOPER` | Fast classical nova (`NA`); **rescued from pandas `NaN` parsing trap!** |
| **V5933 Sgr** | `4064156754278144128` | `NA` | `TRANSIENT_SN_NOVA_OR_YSO_INTERLOPER` | Fast classical nova (`NA`); **rescued from pandas `NaN` parsing trap!** |
| **ASASSN-V J082415.63-664722.1** | `5272719079135450880` | `ROT` | `DUSTFREE_BLENDED_OR_OPTICAL_ARTIFACT` | `ROT` giant w/ `5.18 mag` Gaia dip, `plx/err=23.5`, flat IR baseline (`W1-W2=0.01`, `dW1=0.15`) **plus a single sharp 5-mag NEOWISE-R dip in 2014.5** (rare long-period eclipsing disk binary!) |
| **Gaia DR3 5255601809101588096** | `5255601809101588096` | `RCB` | `CANDIDATE_DUSTY_DYPER_OR_RVB_NEEDING_SPECTRA` | `VSX_GAIA_AUTO` passing warm-dust cuts, **flagged by `neo_is_eruptive_decay` for its 2014–2015 rise (`10.3→7.5`) followed by unbroken 9-yr monotonic decay** — retained in `CANDIDATE_DUSTY_DYPER_OR_RVB_NEEDING_SPECTRA` for spectroscopy (FUor/slow nova vs. RCB recovery) |
| **HH Per** | `204179897691844096` | `RCB` | `CANDIDATE_DUSTY_DYPER_OR_RVB_NEEDING_SPECTRA` | VSX `RCB` luminosity outlier (`M_G=+3.76`, `plx/err=29.4`, `dW1=0.29`); ZTF shows bumpy 2022–2023 dip typical of UXOR/YSO |

## Figures
- [fig1_rcb_5bucket_breakdown.png](../figures/fig1_rcb_5bucket_breakdown.png)
- [fig2_wise_carbon_dust_and_gaia_skew.png](../figures/fig2_wise_carbon_dust_and_gaia_skew.png)
- [fig3_neowise_10yr_showcase.png](../figures/fig3_neowise_10yr_showcase.png)
- [fig4_ztf_and_blind_benchmark.png](../figures/fig4_ztf_and_blind_benchmark.png)

## Resumen en Español
Auditoría completa en todo el cielo de las **153 candidatas a estrellas R Coronae Borealis (`RCB`)** del clasificador de *machine learning* de Gaia DR3 (`130` galácticas, `21` LMC, `2` SMC), cruzadas con **AllWISE + 2MASS**, **10.5 años de NEOWISE-R** (`149/153` con `≥ 4` visitas limpias a `sep ≤ 3.0"`, manejo seguro de límites superiores en W2 y LS sub-Nyquist en `[366, 1000] d`, `0` errores), **ZTF DR** (`61/69` en `dec > -28°`, LS con máscara de alias diurnos, `0` errores), **Tisserand et al. (2020, 2022)** y **AAVSO VSX** (`0` errores).
- **Recuperación ciega (solo física, sin VSX):** `86/98 (87.8%)` de las `RCB` confirmadas (excluyendo `HH Per`), rechazando **`12/12 (100.0%)`** de los impostores no-LPV (`SN II`, `SN Ib`, novas clásicas, `YSO`, `ROT`, `GCAS:`).
- **11 autocopias `VSX_GAIA_AUTO` auditadas:** separadas estrictamente del *ground truth* — se detectan impostores sin polvo (como `4171909821491719680`, AllWISE `W1-W2 = -0.30` con solo `8/16` visitas detectadas en W2 —el resto límites superiores— y `R² = 0.64` sub-Nyquist), se retiene la erupción con decaimiento monótono `5255601809101588096` para espectroscopía y se recuperan candidatas polvorientas prometedoras.
- **Trampa #13 documentada (`pandas` `"NA"` → `NaN`):** `pandas.read_csv()` convertía silenciosamente el tipo VSX `"NA"` (nova clásica rápida) en `NaN`, afectando a `V5667 Sgr` y `V5933 Sgr`. Corregido con `keep_default_na=False`.
