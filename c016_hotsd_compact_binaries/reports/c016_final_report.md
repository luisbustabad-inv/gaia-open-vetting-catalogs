# Color #16 — Multi-Engine ZTF DR & Gravitational-Wave Progenitor Audit of Confirmed Hot Subdwarfs (`v1.0`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))

## Overview
- **Complete ZTF-visible sample (`Culpan+2022 J/A+A/662/A40/knownhsd`, `dec > -28°`):** **`5,226`** spectroscopically confirmed hot subdwarfs (`sdB/sdOB/sdO`).
- **Coverage:** `5,226/5,226` exact Gaia DR3 astrometry (`<=30"` GAVO neighbors: `277` blends/halos, `141` Sirius-like wide binaries, `0` self-matches); **`4,963`** ZTF DR curves (`4,906` with `>= 30` epochs; `21` reused locally + `5205` newly fetched, **`0`** download errors); `5,226/5,226` J2000 Harvard VizieR AAVSO VSX (`515` unvetted `VSX_GAIA_AUTO` auto-copies excluded from ground truth).
- **Three complementary engines (`120 s` to `30 d`):** high-frequency `sdBV` `RFFT+LS` (`48.05–720 c/d`, low-frequency sideband veto), orbital `RFFT+LS` (`0.0667–48 c/d`, physical `P_ls <= 0.068 d` `DOUBLE_2X` ellipsoidal vs. reflection decomposition + out-of-band diurnal-beat veto + **Trap #15** `k ± m/P_syn` lunar-diurnal beat forest mask killing **`162`** dual-band bright-moon artifacts), and homoscedastic `60k BLS` + `Dip-Pair Harmonic BLS` (`0.035–30 d`, zero-flat-core contradiction veto).
- **Spectroscopist follow-up yield:** **`175`** clean discoveries **absent from independent AAVSO VSX** (`5` ultra-compact `sdB+WD`, `114` `HW Vir`/reflection, `56` `sdBV`/rotators). **`6`** `sdB+WD` candidates merge within a Hubble time (`< 13.8 Gyr`, `5` absent from independent VSX) under canonical `0.47 + 0.55 M☉` masses.

## Final 5-Bucket Classification (`N = 5,226`)
| Bucket | Count | % |
|---|---:|---:|
| `ULTRACOMPACT_SDB_WD_ELLIPSOIDAL_OR_ECLIPSER` | **6** | 0.11% |
| `HW_VIR_ECLIPSER_OR_REFLECTION_BINARY` | **170** | 3.25% |
| `CONFIRMED_SDBV_PULSATOR_OR_SLOW_ROTATOR` | **61** | 1.17% |
| `CONTAMINANT_CV_OUTBURSTER_ALIAS_OR_BLEND` | **1,006** | 19.25% |
| `QUIET_OR_LOW_ZTF_HOT_SUBDWARF` | **3,983** | 76.22% |

## Blind Spectroscopic & Independent VSX Benchmark
- **Independent VSX `HW Vir` / `EA` / `EB` / `ELL` eclipsers & binaries:** **`45/67`** recovered directly in binary buckets (**`47/67`** any variable).
- **Independent VSX `sdBV` (`V361 Hya` / `V1093 Her`) pulsators:** **`7/73`** recovered as variables.
- **Culpan+22 `SpClass` containing `WD` (`sdB+WD`):** **`9/90`** in binary buckets (**`9/90`** any variable).
- **Independent VSX CV / outbursting contaminants rejected:** **`5/13`**.

## Top Unlisted Ultra-Compact `sdB + WD` GW-Progenitor Candidates (Absent from Indep. VSX)
Predicted `K1` and Peters (1964) `τ_GW` assume canonical `M_sdB = 0.47 M☉`, `M_WD = 0.55 M☉`, `i = 60°` — ready for 2m–4m radial-velocity confirmation.

| Gaia DR3 `source_id` | Name | `Sp` | `G` | `P_orb` (h) | `T0_min` (`BJD_TDB`) | `dφ` | `A₁` / `A₂` | `K1` (km/s) | `τ_GW` (Myr) | `f_GW` (mHz) |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `3452646281368418304` | SDSSJ061548.02+344650.2 | `sdB` | 16.04 | 1.9458 | 2459184.97593 | 0.001 | 0.002/0.033 | 231 | 226 | 0.286 |
| `772988976776168320` | FBS1148+444 | `sd` | 14.76 | 0.9406 | 2459229.95348 | 0.001 | 0.001/0.019 | 295 | 32 | 0.591 |
| `599294211494840704` | PTF1J082340.04+081936.5 | `sdB+WD` | 14.68 | 1.4583 | 2459222.89350 | 0.000 | 0.002/0.024 | 255 | 105 | 0.381 |
| `3377315754750660992` | LAMOSTJ062711.95+230910.3 | `sdOB` | 15.92 | 1.8193 | 2458778.09920 | 0.008 | 0.003/0.032 | 236 | 189 | 0.305 |
| `3781719150804887552` | SDSSJ103104.58-021315.9 | `sdB` | 18.76 | 1.6457 | 2459341.78855 | 0.002 | 0.061/0.061 | 244 | 144 | 0.338 |

## Top Unlisted `HW Vir` Eclipsers & Strong Reflection Binaries (Absent from Indep. VSX)
| Gaia DR3 `source_id` | Name | `Sp` | `G` | Class | `P_orb` (h) | `T0_min` (`BJD_TDB`) | `dφ` | `amp/dep` | `K1_dM` (km/s) |
|---|---|---|---:|---|---:|---:|---:|---:|---:|
| `4467130720760209152` | PG1628+181 | `sdB` | 15.37 | `HW_VIR_ECL` | 7.4232 | 2458199.02913 | 0.009 | 0.49 (ecl) | 46 |
| `1858674589447492608` | Feige114 | `sdOB` | 13.49 | `REFL_dM/BD` | 10.3143 | 2459045.62502 | 0.015 | 0.023 | 42 |
| `2262587332720438400` | HS1909+7004 | `sdB` | 15.48 | `REFL_dM/BD` | 8.4886 | 2458955.12276 | 0.003 | 0.041 | 44 |
| `3150707232898463616` | SDSSJ075314.03+111240.1 | `sdB` | 15.59 | `REFL_dM/BD` | 6.3893 | 2458909.76911 | 0.045 | 0.066 | 49 |
| `3373940219694568576` | LAMOSTJ062049.36+191828.9 | `sdB` | 14.94 | `REFL_dM/BD` | 5.1112 | 2460240.60180 | 0.016 | 0.054 | 53 |
| `394991241522199040` | LAMOSTJ001655.34+511349.7 | `sdB` | 16.33 | `REFL_dM/BD` | 6.5032 | 2459063.95753 | 0.003 | 0.077 | 49 |
| `938737498511006592` | LAMOSTJ064136.41+334627.1 | `sdB` | 17.54 | `REFL_dM/BD` | 5.2579 | 2459155.00834 | 0.010 | 0.191 | 52 |
| `999261490450160512` | LAMOSTJ061255.23+575050.8 | `sdB` | 15.79 | `REFL_dM/BD` | 3.0893 | 2458886.71263 | 0.018 | 0.086 | 62 |
| `3378155777335873664` | LAMOSTJ064508.27+211815.0 | `sdB` | 16.13 | `REFL_dM/BD` | 6.7297 | 2459150.09285 | 0.043 | 0.032 | 48 |
| `6876083181649488000` | BPSCS22950-61 | `sdB` | 15.37 | `REFL_dM/BD` | 181.6711 | 2459872.45267 | 0.005 | 0.052 | 16 |
| `1661062937982961664` | PG1348+606 | `He-sdO` | 16.28 | `REFL_dM/BD` | 15.6919 | 2458912.22422 | 0.044 | 0.030 | 36 |
| `4512536977593172864` | SDSSJ184336.23+183541.2 | `sd` | 15.53 | `REFL_dM/BD` | 3.5072 | 2459322.03430 | 0.021 | 0.019 | 60 |
| `1165963744033018496` | PG1528+104 | `sdB+WD` | 13.55 | `REFL_dM/BD` | 4.7759 | 2459730.09418 | 0.020 | 0.026 | 54 |
| `346721341030064640` | FBS0156+439 | `He-sdOB` | 15.30 | `REFL_dM/BD` | 35.0110 | 2459374.52236 | 0.021 | 0.016 | 28 |
| `220091342774317056` | LAMOSTJ035144.09+365216.7 | `sdB` | 16.16 | `REFL_dM/BD` | 14.0867 | 2459251.98023 | 0.052 | 0.025 | 38 |
| `3451217092350738944` | LAMOSTJ055348.85+325601.7 | `sdB` | 14.13 | `REFL_dM/BD` | 8.4744 | 2459906.96216 | 0.049 | 0.065 | 44 |
| `717837610967127424` | FBS0843+364 | `sd` | 15.20 | `REFL_dM/BD` | 49.8674 | 2459275.42376 | 0.016 | 0.016 | 25 |
| `2672261276419753600` | SDSSJ212632.20-041326.1 | `sd` | 14.45 | `REFL_dM/BD` | 4.4845 | 2459543.79430 | 0.041 | 0.018 | 55 |
| `833223213044650240` | PG1022+459 | `sdB` | 15.83 | `REFL_dM/BD` | 58.4436 | 2459279.80561 | 0.060 | 0.018 | 23 |
| `1338462275026502400` | PG1706+357 | `sdOB` | 15.41 | `HW_VIR_ECL` | 198.1603 | 2458204.73142 | — | 0.84 (ecl) | 16 |

## Top Unlisted `sdBV` Pulsators & Slow Rotators (Absent from Indep. VSX)
| Gaia DR3 `source_id` | Name | `Sp` | `G` | Class | Period | `amp` | `LONO log₁₀FAP` |
|---|---|---|---:|---|---:|---:|---:|
| `1479772643298162176` | PG1421+345 | `sdB+K3` | 14.70 | `g/ROT` | 86.921 h | 0.011 | -83.0 |
| `375833419635317888` | FBS0048+432A | `sd` | 14.58 | `g/ROT` | 35.429 h | 0.010 | -80.6 |
| `3394689206697610240` | KUV05053+1628 | `sdOB` | 16.04 | `g/ROT` | 21.345 h | 0.013 | -80.6 |
| `898706032489528064` | LAMOSTJ073124.45+371301.1 | `sdB` | 15.36 | `g/ROT` | 35.262 h | 0.008 | -78.6 |
| `1624316430453434880` | PG1646+607 | `He-sdO` | 16.44 | `g/ROT` | 93.442 h | 0.007 | -74.6 |
| `1394116942282089344` | PG1524+439 | `sdB+K3` | 15.05 | `g/ROT` | 36.630 h | 0.007 | -68.8 |
| `1744785663197396864` | SDSSJ211509.67+105225.1 | `sdB` | 15.47 | `g/ROT` | 21.566 h | 0.007 | -64.3 |
| `1625482634333259904` | GALEXJ16381+6217 | `sdB+MS` | 13.50 | `g/ROT` | 56.569 h | 0.009 | -60.6 |
| `3431631727942970240` | LAMOSTJ060030.98+290855.0 | `He-sdOB` | 13.17 | `g/ROT` | 1.826 h | 0.010 | -50.7 |
| `4526224282435916544` | LAMOSTJ181102.81+173759.8 | `He-sdOB` | 17.07 | `g/ROT` | 9.021 h | 0.012 | -48.7 |
| `1086478463617600256` | GALEXJ07354+6132 | `He-sdO` | 13.96 | `g/ROT` | 17.793 h | 0.009 | -48.4 |
| `6904512841490841472` | GALEXJ20247-1022 | `sdB` | 13.63 | `g/ROT` | 1.391 h | 0.011 | -47.7 |
| `1299249051814304768` | SDSSJ162819.33+240430.2 | `sdB` | 17.29 | `g/ROT` | 31.744 h | 0.009 | -47.7 |
| `2462283211536460288` | KUV02062-0917 | `sdB` | 15.88 | `g/ROT` | 19.647 h | 0.011 | -47.0 |
| `895638532487152128` | SDSSJ073526.09+364529.9 | `sdB+MS` | 17.37 | `g/ROT` | 1.277 h | 0.010 | -44.0 |
| `662146419308286976` | GALEXJ08275+1753 | `sdB` | 14.56 | `g/ROT` | 5.341 h | 0.009 | -42.8 |
| `1320755529316324096` | SDSSJ154859.04+290602.0 | `sdB` | 18.76 | `g/ROT` | 15.888 h | 0.023 | -42.6 |
| `1755143024075390208` | GALEXJ20425+1210 | `sdB` | 14.27 | `g/ROT` | 2.280 h | 0.009 | -42.1 |
| `1904789240973843072` | FBS2238+369 | `sd` | 14.15 | `g/ROT` | 6.849 h | 0.006 | -41.7 |
| `915310139832816256` | PG0825+428 | `sdB+K1` | 15.04 | `g/ROT` | 30.863 h | 0.006 | -41.2 |

## Figures
- [fig1_hotsd_5bucket_and_traps.png](../figures/fig1_hotsd_5bucket_and_traps.png)
- [fig2_ellipsoidal_vs_reflection_and_lisa.png](../figures/fig2_ellipsoidal_vs_reflection_and_lisa.png)
- [fig3_top_sdb_wd_and_hw_vir_showcase.png](../figures/fig3_top_sdb_wd_and_hw_vir_showcase.png)
- [fig4_kiel_cmd_and_blind_benchmark.png](../figures/fig4_kiel_cmd_and_blind_benchmark.png)

## Resumen en Español
Auditoría completa de las **`5,226` subenanas calientes confirmadas por espectro (`sdB/sdOB/sdO`)** de `Culpan+2022` (`knownhsd`, `dec > -28°`) en **ZTF DR** (`4,963` curvas, `0` errores), **Gaia DR3** (`≤30"`, `277` mezclas/halos, `0` auto-emparejamientos) y **AAVSO VSX** (propagado a `J2000`, excluyendo autocopias `VSX_GAIA_AUTO`).
- **Resultados principales:** **`6`** candidatas ultracompactas **`sdB + WD`** (progenitoras de ondas gravitacionales / SN Ia, con **`6`** que fusionan en `< 13.8 Gyr`), **`170`** eclipsantes **`HW Vir`** y binarias de reflexión fuertes, **`61`** pulsantes `sdBV` / rotadoras lentas, y **`1006`** contaminantes/alias/mezclas eliminadas (incluidos **`162`** falsos positivos de la **Trampa #15**: bosque de batidos lunar-diurnos `k ± m/P_syn` en `0.508 d` y `0.964 d`).
- **Dianas listas para espectroscopía (`2m–4m`):** **`175`** sistemas limpios ausentes en VSX independiente, entregados en `c016_spectroscopist_tap_in_targets.csv` con efeméride **`BJD_TDB`**, deriva de fase en 6 años **`dφ`**, amplitud radial esperada **`K1`**, tiempo de fusión **`τ_GW`** y frecuencia **`f_GW`** para LISA.
