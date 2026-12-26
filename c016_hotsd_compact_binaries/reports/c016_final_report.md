# Color #16 — Multi-Engine ZTF DR & Gravitational-Wave Progenitor Audit of Confirmed Hot Subdwarfs (`v1.1`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353)) · **Changelog:** [`../CHANGELOG.md`](../CHANGELOG.md)

## Overview (`v1.1` Errata & Period-Accuracy Upgrade)
- **Complete ZTF-visible sample (`Culpan+2022 J/A+A/662/A40/knownhsd`, `dec > -28°`):** **`5,226`** spectroscopically confirmed hot subdwarfs (`sdB/sdOB/sdO`).
- **Coverage:** `5,226/5,226` exact Gaia DR3 astrometry (`<=30"` GAVO neighbors: `277` blends/halos, `141` Sirius-like wide binaries, `0` self-matches); **`4,963`** ZTF DR curves (`4,906` with `>= 30` epochs; `21` reused locally + `5205` newly fetched, **`0`** download errors); `5,226/5,226` J2000 Harvard VizieR AAVSO VSX (`515` unvetted `VSX_GAIA_AUTO` auto-copies excluded from ground truth).
- **What changed in `v1.1` (external audit fixes):** resolved **`0`** `±1/±2 c/d` diurnal aliases, doubled **`0`** asymmetric `ELL/EB` periods above `0.068 d`, collapsed **`0`** BLS integer multiples (`P/k`, `k = 2..12`), capped pure reflection at **`P <= 1.0 d`**, separated **`5`** Culpan+22 `sdB+WD` companions (assigned `M2 = 0.55 M☉`, never `sdB+dM`), vetoed BLS-only planetary nebula central stars & sparse `P >= 1 d` (`< 5` nights / Trap #18) detections, restricted `merges_within_hubble=True` / `tau_GW` / `f_GW` exclusively to `ULTRACOMPACT_SDB_WD` (**`0`** `HW Vir`/reflection rows flagged), enforced `A₂ >= 1.25 A₁` for pure ellipsoidal `sdB+WD`, routed cool `sdA/SX Phe` mimics (`FBS 1148+444`) to contaminants, and blanked **`0`** unvalidated `puls_period_s` values outside `[120, 1650] s`.
- **Spectroscopist follow-up yield:** **`110`** clean discoveries **absent from independent AAVSO VSX** (`3` ultra-compact `sdB+WD`, `43` `HW Vir`/2×/reflection, `64` `sdBV`/rotators). Among Bucket 1 (`5` ultra-compact `sdB+WD` systems), **`4`** detached point-mass candidates merge within a Hubble time (`< 13.8 Gyr`, `3` absent from independent VSX) under canonical `0.47 + 0.55 M☉` masses, while **`1`** Roche-filling mass-transferring system (`ZTF J2130+4420`, `39.34 min`) is separated into `gw_evolution_regime = MASS_TRANSFER_ROCHE_FILLING` (`tau_gw_myr = NaN`, reference detached value preserved in `tau_gw_detached_hyp_myr`). All `t0_min_bjd_tdb` ephemerides use exact `HMJD_UTC → BJD_TDB` conversion (**Trap #21**), and `c016_v1_0_to_v1_1_transitions.csv` logs every `v1.0 → v1.1` change.

## Final 5-Bucket Classification (`v1.1`, `N = 5,226`)
| Bucket | Count | % |
|---|---:|---:|
| `ULTRACOMPACT_SDB_WD_ELLIPSOIDAL_OR_ECLIPSER` | **5** | 0.10% |
| `HW_VIR_ECLIPSER_OR_REFLECTION_BINARY` | **92** | 1.76% |
| `SDBV_PULSATOR_OR_PERIODIC_ROTATOR` | **69** | 1.32% |
| `CONTAMINANT_CV_OUTBURSTER_ALIAS_OR_BLEND` | **1,029** | 19.69% |
| `QUIET_OR_LOW_ZTF_HOT_SUBDWARF` | **4,031** | 77.13% |

## Blind Spectroscopic & Independent VSX Benchmark
- **Independent VSX `HW Vir` / `EA` / `EB` / `ELL` category recovery:** **`41/67`** in binary buckets (**`43/67`** any variable).
- **Independent VSX exact `1×` binary period match (`|ΔP|/P <= 2%`, all B1+B2 binaries):** **`42/49` (85.7%)** exact `1×` (plus **`4`** symmetric `P/2` or `2P` cases!).
- **Independent VSX `sdBV` (`V361 Hya` / `V1093 Her`) pulsators:** **`6/73`** recovered as variables. *(Note: **`HS 0702+6043 / DW Lyn`** is recovered at **`457.28 s`**, a real secondary mode; its dominant published mode is **`363 s`**.)*
- **Culpan+22 `SpClass` containing `WD` (`sdB+WD`):** **`7/90`** in binary buckets (**`7/90`** any variable; `5` reconciled in Bucket 2 with `M2 = 0.55 M☉`).
- **Independent VSX CV / outbursting contaminants rejected:** **`4/7`**.

## Notable Caveats Verified in `v1.1`
- **`SDSS J103104.58-021315.9` (`3781719150804887552`):** Cataloged as `sdB` in Culpan+22 (`Teff = 33,063 K`, `log g = 5.84`), NOT a confirmed published `sdB+WD` binary. Because `A₁ = 0.0615 ≈ A₂ = 0.0609` (`LONO = -14.7`, `G = 18.76`), `v1.1` moves it out of pure ellipsoidal `ULTRACOMPACT_SDB_WD` into `HW_VIR_ECLIPSER_OR_REFLECTION_BINARY` as `BLIND_COMPACT_BINARY_AMBIGUOUS_A1A2`.
- **`FBS 1148+444` (`772988976776168320`):** Cool `(BP-RP)_0 = +0.192` `sdA/SX Phe` mimic — moved to `CONTAMINANT_CV_OUTBURSTER_ALIAS_OR_BLEND` (`BLIND_SDA_SXPHE_MIMIC`) so it no longer appears in Top Unlisted `sdBV`.
- **`HS 0702+6043 / DW Lyn`:** Recovered at **`457.28 s`** (dominant literature pulsation mode is **`363 s`**).

## Top Unlisted Ultra-Compact `sdB + WD` GW-Progenitor Candidates (Absent from Indep. VSX)
Predicted `K1` and Peters (1964) `τ_GW` assume canonical `M_sdB = 0.47 M☉`, `M_WD = 0.55 M☉`, `i = 60°` — ready for 2m–4m radial-velocity confirmation.

| Gaia DR3 `source_id` | Name | `Sp` | `G` | `P_orb` (h) | `T0_min` (`BJD_TDB`) | `dφ` | `A₁` / `A₂` | `K1` (km/s) | `τ_GW` (Myr) | `f_GW` (mHz) |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `3452646281368418304` | SDSSJ061548.02+344650.2 | `sdB` | 16.04 | 1.9458 | 2459184.97083 | 0.001 | 0.002/0.033 | 231 | 226 | 0.286 |
| `599294211494840704` | PTF1J082340.04+081936.5 | `sdB+WD` | 14.68 | 1.4583 | 2459222.88820 | 0.000 | 0.002/0.024 | 255 | 105 | 0.381 |
| `3377315754750660992` | LAMOSTJ062711.95+230910.3 | `sdOB` | 15.92 | 1.8193 | 2458778.09711 | 0.008 | 0.003/0.032 | 236 | 189 | 0.305 |

## Top Unlisted `HW Vir` Eclipsers & Strong Reflection Binaries (Absent from Indep. VSX)
| Gaia DR3 `source_id` | Name | `Sp` | `G` | Class | `P_orb` (h) | `T0_min` (`BJD_TDB`) | `dφ` | `amp/dep` | `K1_dM` (km/s) |
|---|---|---|---:|---|---:|---:|---:|---:|---:|
| `4467130720760209152` | PG1628+181 | `sdB` | 15.37 | `HW_VIR_ECL` | 7.4232 | 2458199.02701 | 0.009 | 0.49 (ecl) | 46 |
| `1858674589447492608` | Feige114 | `sdOB` | 13.49 | `REFL_dM/BD` | 10.3143 | 2459045.62160 | 0.015 | 0.023 | 42 |
| `2262587332720438400` | HS1909+7004 | `sdB` | 15.48 | `REFL_dM/BD` | 8.4886 | 2458955.12348 | 0.003 | 0.041 | 44 |
| `3150707232898463616` | SDSSJ075314.03+111240.1 | `sdB` | 15.59 | `REFL_dM/BD` | 6.3893 | 2458909.76496 | 0.045 | 0.066 | 49 |
| `3373940219694568576` | LAMOSTJ062049.36+191828.9 | `sdB` | 14.94 | `REFL_dM/BD` | 5.1112 | 2460240.59945 | 0.016 | 0.054 | 53 |
| `394991241522199040` | LAMOSTJ001655.34+511349.7 | `sdB` | 16.33 | `REFL_dM/BD` | 6.5032 | 2459063.95674 | 0.003 | 0.077 | 49 |
| `938737498511006592` | LAMOSTJ064136.41+334627.1 | `sdB` | 17.54 | `REFL_dM/BD` | 5.2579 | 2459155.00549 | 0.010 | 0.191 | 52 |
| `999261490450160512` | LAMOSTJ061255.23+575050.8 | `sdB` | 15.79 | `REFL_dM/BD` | 3.0893 | 2458886.70934 | 0.018 | 0.086 | 62 |
| `3378155777335873664` | LAMOSTJ064508.27+211815.0 | `sdB` | 16.13 | `REFL_dM/BD` | 6.7297 | 2459150.09053 | 0.043 | 0.032 | 48 |
| `1661062937982961664` | PG1348+606 | `He-sdO` | 16.28 | `REFL_dM/BD` | 15.6919 | 2458912.22159 | 0.044 | 0.030 | 36 |
| `4512536977593172864` | SDSSJ184336.23+183541.2 | `sd` | 15.53 | `REFL_dM/BD` | 3.5072 | 2459322.03328 | 0.021 | 0.019 | 60 |
| `1165963744033018496` | PG1528+104 | `sdB+WD` | 13.55 | `REFL_dM/BD` | 4.7759 | 2459730.08938 | 0.020 | 0.026 | 171 |
| `220091342774317056` | LAMOSTJ035144.09+365216.7 | `sdB` | 16.16 | `REFL_dM/BD` | 14.0867 | 2459251.97872 | 0.052 | 0.025 | 38 |
| `3451217092350738944` | LAMOSTJ055348.85+325601.7 | `sdB` | 14.13 | `REFL_dM/BD` | 8.4744 | 2459906.95718 | 0.049 | 0.065 | 44 |
| `2672261276419753600` | SDSSJ212632.20-041326.1 | `sd` | 14.45 | `REFL_dM/BD` | 4.4845 | 2459543.79530 | 0.041 | 0.018 | 55 |
| `1956924886907715072` | SDSSJ221825.87+393823.5 | `sdB` | 15.55 | `REFL_dM/BD` | 18.9805 | 2458800.33941 | 0.002 | 0.014 | 34 |
| `6308561905553812864` | EC15061-1442 | `sdB+dM` | 13.34 | `REFL_dM/BD` | 1.6959 | 2459733.75671 | 0.002 | 0.036 | 76 |
| `2086212232975289472` | O11J200154+490354 | `sd` | 15.96 | `HW_VIR_ECL` | 15.5136 | 2458208.61396 | — | 0.43 (ecl) | 36 |
| `1320994501296458240` | SDSSJ154725.91+295020.7 | `sdB` | 19.94 | `REFL_dM/BD` | 20.4612 | 2459470.67319 | 0.067 | 0.064 | 33 |
| `4075514915539028224` | PPAJ1855-2328 | `O(H)` | 15.27 | `REFL_dM/BD` | 8.3778 | 2458730.96677 | 0.030 | 0.018 | 45 |

## Top Unlisted `sdBV` Pulsators & Periodic Rotators (Absent from Indep. VSX)
| Gaia DR3 `source_id` | Name | `Sp` | `G` | Class | Period | `amp` | `LONO log₁₀FAP` |
|---|---|---|---:|---|---:|---:|---:|
| `6876083181649488000` | BPSCS22950-61 | `sdB` | 15.37 | `ROT/COMP` | 181.671 h | 0.052 | -295.7 |
| `346721341030064640` | FBS0156+439 | `He-sdOB` | 15.30 | `ROT/COMP` | 35.011 h | 0.016 | -192.1 |
| `717837610967127424` | FBS0843+364 | `sd` | 15.20 | `ROT/COMP` | 49.867 h | 0.016 | -143.1 |
| `833223213044650240` | PG1022+459 | `sdB` | 15.83 | `ROT/COMP` | 58.444 h | 0.018 | -123.6 |
| `946065369848575872` | LAMOSTJ070427.11+365445.8 | `sdB` | 15.37 | `ROT/COMP` | 28.078 h | 0.014 | -95.3 |
| `1479772643298162176` | PG1421+345 | `sdB+K3` | 14.70 | `ROT/COMP` | 86.921 h | 0.011 | -83.0 |
| `375833419635317888` | FBS0048+432A | `sd` | 14.58 | `ROT/COMP` | 35.429 h | 0.010 | -80.6 |
| `3394689206697610240` | KUV05053+1628 | `sdOB` | 16.04 | `ROT/COMP` | 21.345 h | 0.013 | -80.6 |
| `898706032489528064` | LAMOSTJ073124.45+371301.1 | `sdB` | 15.36 | `ROT/COMP` | 35.262 h | 0.008 | -78.6 |
| `1624316430453434880` | PG1646+607 | `He-sdO` | 16.44 | `ROT/COMP` | 93.442 h | 0.007 | -74.6 |
| `795998387893409152` | KUV09577+3700 | `sdB` | 16.97 | `ROT/COMP` | 105.045 h | 0.019 | -71.0 |
| `1394116942282089344` | PG1524+439 | `sdB+K3` | 15.05 | `ROT/COMP` | 36.630 h | 0.007 | -68.8 |
| `1744785663197396864` | SDSSJ211509.67+105225.1 | `sdB` | 15.47 | `ROT/COMP` | 21.566 h | 0.007 | -64.3 |
| `1625482634333259904` | GALEXJ16381+6217 | `sdB+MS` | 13.50 | `ROT/COMP` | 56.569 h | 0.009 | -60.6 |
| `3431631727942970240` | LAMOSTJ060030.98+290855.0 | `He-sdOB` | 13.17 | `gMODE?` | 1.826 h | 0.010 | -50.7 |
| `1086478463617600256` | GALEXJ07354+6132 | `He-sdO` | 13.96 | `ROT/COMP` | 17.793 h | 0.009 | -48.4 |
| `6904512841490841472` | GALEXJ20247-1022 | `sdB` | 13.63 | `gMODE?` | 1.391 h | 0.011 | -47.7 |
| `1299249051814304768` | SDSSJ162819.33+240430.2 | `sdB` | 17.29 | `ROT/COMP` | 31.744 h | 0.009 | -47.7 |
| `2462283211536460288` | KUV02062-0917 | `sdB` | 15.88 | `ROT/COMP` | 19.647 h | 0.011 | -47.0 |
| `895638532487152128` | SDSSJ073526.09+364529.9 | `sdB+MS` | 17.37 | `ROT/COMP` | 1.277 h | 0.010 | -44.0 |

## Figures
- [fig1_hotsd_5bucket_and_traps.png](../figures/fig1_hotsd_5bucket_and_traps.png)
- [fig2_ellipsoidal_vs_reflection_and_lisa.png](../figures/fig2_ellipsoidal_vs_reflection_and_lisa.png)
- [fig3_top_sdb_wd_and_hw_vir_showcase.png](../figures/fig3_top_sdb_wd_and_hw_vir_showcase.png)
- [fig4_kiel_cmd_and_blind_benchmark.png](../figures/fig4_kiel_cmd_and_blind_benchmark.png)

## Resumen en Español (`v1.1`)
Actualización **`v1.1`** de la auditoría completa de las **`5,226` subenanas calientes (`sdB/sdOB/sdO`)** de `Culpan+2022` (`knownhsd`, `dec > -28°`) en **ZTF DR**, **Gaia DR3** y **AAVSO VSX** tras corregir todos los puntos de la auditoría externa:
- **Exactitud de periodos y física:** resueltos **`0`** alias diurnos `±1/±2 c/d`, doblados **`0`** periodos asimétricos `ELL/EB > 0.068 d` y colapsados **`0`** múltiplos enteros de BLS (`P/k`); coincidencia exacta **`1×`** en VSX independiente: **`42/49` (85.7%)**. La columna `merges_within_hubble` y `tau_GW` ahora solo aplican a `ULTRACOMPACT_SDB_WD` separados (**`4`** `< 13.8 Gyr`; `ZTF J2130+4420` separado como `MASS_TRANSFER_ROCHE_FILLING` con `tau_gw_myr = NaN`, **`0`** filas `sdB+dM`/`HW Vir` marcadas). Efemérides `t0_min_bjd_tdb` convertidas exactamente de `HMJD_UTC → BJD_TDB` (**Trampa #21**).
- **Resultados principales:** **`5`** candidatas ultracompactas **`sdB + WD`** puramente elipsoidales (`A₂ ≥ 1.25 A₁`), **`92`** eclipsantes `HW Vir`, binarias `2×`/ambiguas (`SDSS J1031`) y de reflexión (`P ≤ 1.0 d`; `5` `sdB+WD` de Culpan+22 conciliadas con `M2 = 0.55 M☉`), **`69`** pulsantes `sdBV` / rotadoras periódicas (`0` ruidos de borde `[1700, 1800] s` limpiados), y **`1029`** contaminantes/alias/PN/mimics (`FBS 1148+444`) eliminados.
