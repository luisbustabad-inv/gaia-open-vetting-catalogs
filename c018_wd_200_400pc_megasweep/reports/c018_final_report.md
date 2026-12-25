# Color #18 — Unified 4-Engine `2 min – 30 d` Mega-Sweep of 200–400 pc Gaia DR3 White Dwarfs (`v1.0`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))

## Overview
- **Strictly disjoint 200–400 pc sample (Gentile Fusillo+21 `P_WD ≥ 0.75`, `Plx ∈ [2.5, 5.0)`, `Plx/e_Plx ≥ 5`, `13 ≤ G ≤ 20`, `dec > -28°`):** **`58,109`** unique WDs (`0` overlapping `c008`/`c009` IDs excluded).
- **Coverage:** `58,109/58,109` exact Gaia DR3 astrometry (`<=30"` GAVO neighbors: `10,560` blends/halos, `6,302` physical wide companions, `0` self-matches); **`58,109`** ZTF DR cached files (`54,802` with `≥ 40` epochs, **`0`** download errors); elapsed `6.74 h`.
- **Clean discoveries:** **`290`** (**`222`** absent from independent VSX), including **`49`** compact sub-day binaries merging within a Hubble time (`< 13.8 Gyr`).
- **Artifact defenses (Traps #1–#17):** `2,440` Gaia `<=30"` blends/halos, `8` non-WD spec/lum contaminants, `165` inverted-duty-cycle BLS / 85 s dither dropouts (**Trap #17**), `49` lunar/diurnal aliases (Trap #14+#15), `12` out-of-band diurnal beats, `15` sub-day subharmonics, and `195` flat-core transit contradictions vetoed.

## Final 5-Bucket Classification (`N = 58,109`)
| Bucket | Count | % |
|---|---:|---:|
| `SUBDAY_ECLIPSER_OR_LISA_COMPACT_WD` | **108** | 0.19% |
| `LONGP_EXOPLANET_TRANSIT_OR_DEBRIS_DIPPER` | **20** | 0.03% |
| `PULSATOR_MAGNETIC_ROTATOR_OR_ERUPTIVE_CV` | **162** | 0.28% |
| `FALSE_POSITIVE_ALIAS_HALO_OR_ARTIFACT` | **8,991** | 15.47% |
| `QUIET_OR_LOW_ZTF_COVERAGE_WD` | **48,828** | 84.03% |

> **Spectroscopic note:** `1` rapid pulsator in `DBV_CAND_NO_SPEC` lacks SDSS spectra — its/their helium-atmosphere DBV status is *pending spectroscopic confirmation* (if H-dominated DA, it/they would be off-strip rapid rotators or compact binaries).

## Blind Independent AAVSO VSX Benchmark (`CLEAN`, `n_ztf ≥ 40`)
- **Eclipsers (`EA/EB/EW/E`) recovered cleanly:** **`24/31`**.
- **CVs / dwarf novae (`UG/CV/NL/AM/...`) recovered cleanly:** **`29/56`**.

## Top Sub-Day Compact & LISA WD Candidates
| Gaia DR3 `source_id` | Class | `G` | `d` (pc) | `P` (min) | `Depth` | `LONO` | `t_GW` (Myr) | VSX |
|---|---|---:|---:|---:|---:|---:|---:|---|
| `6916720061963174016` | `STRONG_SUBDAY_ECLIPSER` | 18.26 | 274.1 | 38.96 | 0.20 | 21.1 | 24.6 | ASASSN-13cg |
| `390419089917348736` | `CAND_SUBDAY_ECLIPSER` | 19.31 | 322.8 | 41.51 | 0.38 | 13.9 | 11.4 | — |
| `1744272633648135296` | `STRONG_SUBDAY_ECLIPSER` | 19.05 | 297.9 | 42.33 | 0.51 | 26.3 | 14.3 | — |
| `3797554252844162688` | `STRONG_SUBDAY_ECLIPSER` | 18.98 | 340.5 | 44.71 | 0.83 | 19.3 | 16.1 | — |
| `210670585410906368` | `ECLIPSING_CV_OR_WD_BINARY` | 19.63 | 338.1 | 46.85 | 0.57 | 46.7 | 24.4 | TCP J05390410+4748030 |
| `1629388752470472704` | `STRONG_SUBDAY_ECLIPSER` | 18.29 | 257.1 | 49.71 | 1.22 | 270.0 | 37.9 | ASASSN-14cn |
| `99768791751203712` | `STRONG_SUBDAY_ECLIPSER` | 19.72 | 340.0 | 53.34 | 0.93 | 25.6 | 20.1 | ZTFJ 022008.6+214155.8 |
| `783403374820430720` | `ECLIPSING_CV_OR_WD_BINARY` | 18.16 | 374.7 | 61.77 | 0.51 | 32.2 | 47.8 | — |
| `1593140224924964864` | `ECLIPSING_CV_OR_WD_BINARY` | 18.15 | 212.1 | 66.61 | 1.43 | 494.3 | 89.3 | OV Boo |
| `1176468611268115200` | `ECLIPSING_CV_OR_WD_BINARY` | 18.55 | 233.3 | 78.11 | 1.76 | 198.7 | 102.9 | SDSS J143317.78+101123.3 |
| `1206052590817661696` | `ECLIPSING_CV_OR_WD_BINARY` | 19.12 | 309.7 | 78.39 | 1.18 | 75.9 | 93.4 | MGAB-V1135 |
| `2698490156365025536` | `STRONG_SUBDAY_ECLIPSER` | 19.00 | 269.3 | 78.76 | 1.77 | 66.1 | 70.6 | SDSS J214140.43+050730.0 |
| `1398189185457847680` | `ULTRACOMPACT_ELLIPSOIDAL_DOUBLE_WD` | 19.20 | 311.9 | 81.25 | 0.15 | 6.3 | 114.8 | SDSS J154459.80+464835.4 |
| `1178961307207633920` | `STRONG_SUBDAY_ECLIPSER` | 19.71 | 263.4 | 82.88 | 0.68 | 24.6 | 109.7 | — |
| `3218565547214437632` | `ULTRACOMPACT_ELLIPSOIDAL_DOUBLE_WD` | 17.82 | 297.4 | 86.08 | 0.22 | 12.0 | 182.9 | PNV J05580574-0011155 |
| `4433651721269127552` | `ECLIPSING_CV_OR_WD_BINARY` | 18.80 | 237.4 | 86.32 | 1.43 | 240.5 | 140.7 | PNV J16271698+0405590 |
| `4032767376599796992` | `ULTRACOMPACT_ELLIPSOIDAL_DOUBLE_WD` | 19.91 | 240.5 | 109.05 | 0.27 | 58.3 | 162.1 | — |
| `3195473019892503552` | `STRONG_SUBDAY_ECLIPSER` | 17.43 | 245.9 | 116.80 | 2.05 | 241.0 | 524.5 | MGAB-V3778 |
| `3490223263775235840` | `ECLIPSING_CV_OR_WD_BINARY` | 18.49 | 224.0 | 118.47 | 0.39 | 18.9 | 142.8 | — |
| `1181968643308319104` | `STRONG_SUBDAY_ECLIPSER` | 18.87 | 205.6 | 132.55 | 1.48 | 64.4 | 321.0 | MGAB-V1145 |

## Top Long-Period (`1.025–30 d`) Transit & Eclipser Candidates
| Gaia DR3 `source_id` | Class | `G` | `d` (pc) | `P` (d) | `Depth` | `LONO` | VSX |
|---|---|---:|---:|---:|---:|---:|---|
| `3978995829163015424` | `GOLD_LONGP_EXOPLANET_OR_ECLIPSER` | 17.67 | 246.8 | 1.74140 | 0.34 | 17.3 | — |
| `4502791280167836416` | `SILVER_LONGP_TRANSIT_OR_DIPPER` | 17.81 | 243.9 | 10.50412 | 0.26 | 16.5 | — |
| `1109280891668186368` | `GOLD_LONGP_EXOPLANET_OR_ECLIPSER` | 18.96 | 282.8 | 1.64505 | 0.42 | 15.5 | — |
| `3632904860485735424` | `SILVER_LONGP_TRANSIT_OR_DIPPER` | 18.59 | 234.3 | 3.11145 | 0.38 | 15.4 | — |
| `4400327035659155456` | `GOLD_LONGP_EXOPLANET_OR_ECLIPSER` | 18.57 | 255.9 | 4.79586 | 0.40 | 15.1 | — |
| `613654967223878528` | `GOLD_LONGP_EXOPLANET_OR_ECLIPSER` | 19.38 | 359.7 | 1.57797 | 0.98 | 14.9 | PMID-V26 |
| `1121901670247231488` | `GOLD_LONGP_EXOPLANET_OR_ECLIPSER` | 19.41 | 255.4 | 4.11790 | 0.83 | 14.9 | — |
| `2967062776441004160` | `SILVER_LONGP_TRANSIT_OR_DIPPER` | 18.08 | 257.0 | 3.07530 | 0.32 | 14.7 | — |
| `142955237669327232` | `GOLD_LONGP_EXOPLANET_OR_ECLIPSER` | 19.06 | 275.4 | 2.08852 | 0.49 | 14.7 | — |
| `4609266096415573120` | `SILVER_LONGP_TRANSIT_OR_DIPPER` | 18.57 | 360.3 | 4.24130 | 0.28 | 14.6 | — |
| `3621516905023769600` | `GOLD_LONGP_EXOPLANET_OR_ECLIPSER` | 18.49 | 243.2 | 1.53196 | 0.33 | 14.2 | — |
| `3727788380340277120` | `SILVER_LONGP_TRANSIT_OR_DIPPER` | 18.37 | 239.7 | 1.36047 | 0.29 | 13.5 | — |
| `2004752676349796992` | `SILVER_LONGP_TRANSIT_OR_DIPPER` | 18.72 | 394.8 | 2.83764 | 0.32 | 13.4 | — |
| `2044750401109470080` | `SILVER_LONGP_TRANSIT_OR_DIPPER` | 18.74 | 356.1 | 8.39945 | 0.28 | 13.0 | — |

## Top Ultra-Short Pulsators & Rapid Rotators (`< 30 min`)
| Gaia DR3 `source_id` | Class | Strip | `G` | `d` (pc) | `P` (s) | `log10(FAP_LONO)` | VSX |
|---|---|---|---:|---:|---:|---:|---|
| `231728432107379712` | `ULTRARAPID_OFFSTRIP_ROTATOR_OR_AMCVN` | `OFF_STRIP_WD` | 19.16 | 363.0 | 1588.85 | -285.3 | — |
| `4512557005011225472` | `ZZ_CETI_OR_STRIP_PULSATOR` | `ZZ_CETI_DAV` | 19.93 | 301.6 | 1780.66 | -106.1 | — |
| `3239709705572840832` | `ULTRARAPID_OFFSTRIP_ROTATOR_OR_AMCVN` | `OFF_STRIP_WD` | 18.31 | 255.6 | 975.00 | -85.2 | — |
| `2220467236989985280` | `ULTRARAPID_OFFSTRIP_ROTATOR_OR_AMCVN` | `OFF_STRIP_WD` | 18.50 | 246.4 | 945.50 | -83.5 | — |
| `2753189558472686464` | `ULTRARAPID_OFFSTRIP_ROTATOR_OR_AMCVN` | `OFF_STRIP_WD` | 19.89 | 241.0 | 1737.13 | -34.7 | — |
| `1313013249470212352` | `ZZ_CETI_OR_STRIP_PULSATOR` | `ZZ_CETI_DAV` | 18.41 | 202.7 | 581.10 | -26.2 | — |
| `371879159209908224` | `ULTRARAPID_OFFSTRIP_ROTATOR_OR_AMCVN` | `OFF_STRIP_WD` | 19.32 | 304.2 | 1703.12 | -15.1 | — |
| `662152977721471488` | `ULTRARAPID_OFFSTRIP_ROTATOR_OR_AMCVN` | `OFF_STRIP_WD` | 19.12 | 201.8 | 1082.63 | -13.8 | — |
| `500698937952111104` | `ULTRARAPID_OFFSTRIP_ROTATOR_OR_AMCVN` | `OFF_STRIP_WD` | 18.57 | 299.2 | 1526.65 | -12.9 | — |
| `2203326026818004736` | `ULTRARAPID_OFFSTRIP_ROTATOR_OR_AMCVN` | `OFF_STRIP_WD` | 18.40 | 243.3 | 684.71 | -12.6 | — |
| `462507367200736512` | `ULTRARAPID_OFFSTRIP_ROTATOR_OR_AMCVN` | `OFF_STRIP_WD` | 19.47 | 277.7 | 689.99 | -12.3 | — |
| `1456442101771449472` | `ZZ_CETI_OR_STRIP_PULSATOR` | `ZZ_CETI_DAV` | 18.35 | 207.9 | 674.47 | -12.3 | — |
| `1637431649964103040` | `ZZ_CETI_OR_STRIP_PULSATOR` | `DBV_CAND_NO_SPEC` | 18.08 | 323.9 | 484.38 | -10.9 | — |
| `1859471387470360320` | `ULTRARAPID_OFFSTRIP_ROTATOR_OR_AMCVN` | `OFF_STRIP_WD` | 19.68 | 249.1 | 642.58 | -8.9 | — |
| `534020187589497088` | `ZZ_CETI_OR_STRIP_PULSATOR` | `ZZ_CETI_DAV` | 18.87 | 252.1 | 509.09 | -8.3 | — |

## Coherent Multi-Exposure Debris-Dipper Candidates (`0` 4-min dropouts, `≥ 2` 30-min confirmations)
| Gaia DR3 `source_id` | `WDJ` | `G` | `d` (pc) | `5σ` dip nights | `3rd dip` (mag) | `30m conf.` | VSX |
|---|---|---:|---:|---:|---:|---:|---|
| `1397068581247122176` | `WDJ155135.76+451058.08` | 18.93 | 263.4 | 17 | 0.67 | 9 | — |
| `1416859236495342208` | `WDJ174232.44+533344.36` | 18.67 | 250.7 | 11 | 0.67 | 2 | — |
| `1826626054568542080` | `WDJ195017.63+211343.37` | 18.59 | 218.5 | 8 | 0.48 | 3 | — |
| `1425362550186379520` | `WDJ162857.58+535430.34` | 18.32 | 291.8 | 8 | 0.50 | 2 | — |
| `4504100935960364160` | `WDJ184331.25+112355.08` | 18.07 | 251.6 | 7 | 0.45 | 2 | — |
| `2729407839222813568` | `WDJ223145.31+105249.57` | 19.26 | 370.2 | 6 | 0.69 | 2 | — |

## Literature Cross-Checks & Honest Notes
- **`2645314612950022400` (`ZTF22aanygxe` / `WDJ232724.85+001942.47`):** blind recovery of van Roestel et al.'s disintegrating-planetesimal `DA` white dwarf (classified in Bucket 1 at `sub_lono = 37.9` with `51` `5σ` dip nights, `0` 4-min contradictions, and `7` 30-min confirmations), motivating the coherent debris-dipper gate above that isolates `6` unlisted cousins.
- **`1397068581247122176` (`WDJ155135.76+451058.08`):** unlisted SDSS `DA` white dwarf (`17` `5σ` dip nights, `9` intra-night multi-exposure confirmations, `0` 4-min contradictions) — prime debris-dipper follow-up cousin of `ZTF22aanygxe`.
- **`1313013249470212352` (`WDJ165427.30+311224.41`):** confirmed `DA` white dwarf; blind ZZ Ceti detection at `P = 581.10 s` (`log10(FAP_LONO) = -26.2`, unlisted in VSX).
- **`4569543730600175744` (`WDJ173021.14+235540.33`):** DESI/Warwick `WD+MS` candidate independently recovered with `4.84 h` eclipses (`LONO = 42.5`, unlisted in VSX).
- **`1637431649964103040` (`DBV_CAND_NO_SPEC`):** *pending spectroscopic confirmation* (no SDSS spectrum; if H-dominated DA, it would be an off-strip rapid rotator or compact binary).

## Figures
- [fig1_wd400_5bucket_and_16traps.png](../figures/fig1_wd400_5bucket_and_16traps.png)
- [fig2_period_depth_and_lisa_gw.png](../figures/fig2_period_depth_and_lisa_gw.png)
- [fig3_top_discoveries_phase_showcase.png](../figures/fig3_top_discoveries_phase_showcase.png)
- [fig4_wd_cmd_strips_and_lunar_forensics.png](../figures/fig4_wd_cmd_strips_and_lunar_forensics.png)

## Resumen en Español
Barrido unificado de 4 motores (`2,0 min – 30,0 d`) sobre las **`58,109` enanas blancas `200–400 pc`** de Gentile Fusillo+21 (100 % disjuntas de `c008`/`c009`), auditadas en **ZTF DR** (`54,802` curvas con `≥ 40` épocas, `0` errores), **Gaia DR3 `≤30"`** (`0` auto-emparejamientos) y **AAVSO VSX** (`J2000`, preservando `"NA"`).
- **Descubrimientos limpios:** **`290`** (**`222`** ausentes de VSX independiente), incluyendo **`108`** eclipsantes sub-día/LISA (**`49`** con `t_GW < 13,8 Gyr`), **`20`** candidatos a tránsito exoplanetario/escombros y **`162`** pulsantes/rotadores/CVs.
