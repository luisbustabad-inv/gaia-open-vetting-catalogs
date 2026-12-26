# Color #18 — Unified 4-Engine `2 min – 30 d` Mega-Sweep of 200–400 pc Gaia DR3 White Dwarfs (`v1.1`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))

## Overview
- **Strictly disjoint 200–400 pc sample (Gentile Fusillo+21 `P_WD ≥ 0.75`, `Plx ∈ [2.5, 5.0)`, `Plx/e_Plx ≥ 5`, `13 ≤ G ≤ 20`, `dec > -28°`):** **`58,109`** unique WDs (`0` overlapping `c008`/`c009` IDs excluded).
- **Coverage:** `58,109/58,109` exact Gaia DR3 astrometry (`<=30"` GAVO neighbors: `10,560` blends/halos, `6,302` physical wide companions, `0` self-matches); **`58,109`** ZTF DR cached files (`54,802` with `≥ 40` epochs, **`0`** download errors); elapsed `6.74 h`.
- **Clean discoveries:** **`278`** (**`211`** absent from independent VSX). After removing eruptive CVs from GW estimates and resolving `P/k` integer multiples (`3` sub-day harmonics resolved, incl. `MGAB-V1236` `5×→1×` & `CSS06653` `4×→1×`, plus `EPIC 212235321` `2×→1×`), **`41`** non-eruptive compact candidates have a *hypothetical* `WD + 0.50 M☉ WD` Peters (1964) merger timescale `< 13.8 Gyr` (upper bound pending IR/spectra: `7` known `EA/WD` `WD+dM`, `6` known `CV`, `28` unlisted).
- **Artifact defenses (Traps #1–#18):** `2,440` Gaia `<=30"` blends/halos, `8` non-WD spec/lum contaminants, `165` inverted-duty-cycle BLS / 85 s dither dropouts (**Trap #17**), **`12`** sparse `1–30 d` chance dip alignments (**Trap #18** permutation null test `p_chance > 0.05`; retiring the earlier `Gold`/`Silver` labels!), `49` lunar/diurnal aliases (Trap #14+#15), `12` out-of-band diurnal beats, `15` sub-day subharmonics, and `195` flat-core transit contradictions vetoed.

## Final 5-Bucket Classification (`N = 58,109`)
| Bucket | Count | % |
|---|---:|---:|
| `SUBDAY_ECLIPSER_OR_LISA_COMPACT_WD` | **106** | 0.18% |
| `LONGP_EXOPLANET_TRANSIT_OR_DEBRIS_DIPPER` | **8** | 0.01% |
| `PULSATOR_MAGNETIC_ROTATOR_OR_ERUPTIVE_CV` | **164** | 0.28% |
| `FALSE_POSITIVE_ALIAS_HALO_OR_ARTIFACT` | **9,003** | 15.49% |
| `QUIET_OR_LOW_ZTF_COVERAGE_WD` | **48,828** | 84.03% |

> **Spectroscopic note:** `1` rapid pulsator in `DBV_CAND_NO_SPEC` lacks SDSS spectra — its/their helium-atmosphere DBV status is *pending spectroscopic confirmation* (if H-dominated DA, it/they would be off-strip rapid rotators or compact binaries).

## Blind Independent AAVSO VSX Benchmark (`CLEAN`, `n_ztf ≥ 40`)
- **Eclipsers (`EA/EB/EW/E`) recovered cleanly:** **`23/31`**.
- **CVs / dwarf novae (`UG/CV/NL/AM/...`) recovered cleanly:** **`29/56`**.

## Top Sub-Day Compact & LISA WD Candidates
| Gaia DR3 `source_id` | Class | `G` | `d` (pc) | `P` (min) | `Depth` | `LONO` | `t_GW` (Myr) | VSX |
|---|---|---:|---:|---:|---:|---:|---:|---|
| `6916720061963174016` | `STRONG_SUBDAY_ECLIPSER` | 18.26 | 274.1 | 38.96 | 0.20 | 21.1 | 24.1 | ASASSN-13cg |
| `390419089917348736` | `CAND_SUBDAY_ECLIPSER` | 19.31 | 322.8 | 41.51 | 0.38 | 13.9 | 11.2 | — |
| `1744272633648135296` | `STRONG_SUBDAY_ECLIPSER` | 19.05 | 297.9 | 42.33 | 0.51 | 26.3 | 14.1 | — |
| `3797554252844162688` | `STRONG_SUBDAY_ECLIPSER` | 18.98 | 340.5 | 44.71 | 0.83 | 19.3 | 15.8 | — |
| `210670585410906368` | `ECLIPSING_CV_OR_WD_BINARY` | 19.63 | 338.1 | 46.85 | 0.57 | 46.7 | — | TCP J05390410+4748030 |
| `1629388752470472704` | `STRONG_SUBDAY_ECLIPSER` | 18.29 | 257.1 | 49.71 | 1.22 | 270.0 | 37.2 | ASASSN-14cn |
| `99768791751203712` | `STRONG_SUBDAY_ECLIPSER` | 19.72 | 340.0 | 53.34 | 0.93 | 25.6 | 19.7 | ZTFJ 022008.6+214155.8 |
| `783403374820430720` | `ECLIPSING_CV_OR_WD_BINARY` | 18.16 | 374.7 | 61.77 | 0.51 | 32.2 | — | — |
| `1593140224924964864` | `ECLIPSING_CV_OR_WD_BINARY` | 18.15 | 212.1 | 66.61 | 1.43 | 494.3 | — | OV Boo |
| `1176468611268115200` | `ECLIPSING_CV_OR_WD_BINARY` | 18.55 | 233.3 | 78.11 | 1.76 | 198.7 | — | SDSS J143317.78+101123.3 |
| `1206052590817661696` | `ECLIPSING_CV_OR_WD_BINARY` | 19.12 | 309.7 | 78.39 | 1.18 | 75.9 | — | MGAB-V1135 |
| `2698490156365025536` | `STRONG_SUBDAY_ECLIPSER` | 19.00 | 269.3 | 78.76 | 1.77 | 66.1 | 69.4 | SDSS J214140.43+050730.0 |
| `1398189185457847680` | `ULTRACOMPACT_ELLIPSOIDAL_DOUBLE_WD` | 19.20 | 311.9 | 81.25 | 0.15 | 6.3 | 112.8 | SDSS J154459.80+464835.4 |
| `1178961307207633920` | `STRONG_SUBDAY_ECLIPSER` | 19.71 | 263.4 | 82.88 | 0.68 | 24.6 | 107.8 | — |
| `3218565547214437632` | `ULTRACOMPACT_ELLIPSOIDAL_DOUBLE_WD` | 17.82 | 297.4 | 86.08 | 0.22 | 12.0 | 179.8 | PNV J05580574-0011155 |
| `4433651721269127552` | `ECLIPSING_CV_OR_WD_BINARY` | 18.80 | 237.4 | 86.32 | 1.43 | 240.5 | — | PNV J16271698+0405590 |
| `1450496114687715968` | `CAND_SUBDAY_ECLIPSER` | 17.58 | 222.6 | 105.50 | 0.16 | 27.7 | 205.4 | — |
| `4032767376599796992` | `ULTRACOMPACT_ELLIPSOIDAL_DOUBLE_WD` | 19.91 | 240.5 | 109.05 | 0.27 | 58.3 | 159.3 | — |
| `3739708911747317248` | `STRONG_SUBDAY_ECLIPSER` | 17.36 | 210.6 | 116.59 | 1.14 | 153.6 | 345.4 | CSS06653 |
| `3195473019892503552` | `STRONG_SUBDAY_ECLIPSER` | 17.43 | 245.9 | 116.80 | 2.05 | 241.0 | 515.6 | MGAB-V3778 |

## Top Long-Period (`1.025–30 d`) Low-FAP Transit & Eclipser Candidates (Trap #18 Vetted)
> **Trap #18 note (v1.1, 3,000-trial null):** `12/14` prior sparse `1.025–30 d` periodic candidates failed the 3,000-trial geometric permutation null test (`p_chance > 0.05`) and were demoted to `BLIND_FP_CHANCE_DIP_ALIGNMENT` (retiring the earlier `Gold`/`Silver` labels). Eliminating the `n_d4_nights < 3` early-exit bug (`k_dip = max(n_d4_nights, n_nights_obs)`, never returning `0.0` for skipped tests), both surviving candidates sit in `BLIND_MOD_FAP_LONGP_TRANSIT_CAND` (`1% < p_chance <= 5%`; independent follow-up is required). All `t0_bjd_tdb` ephemerides use exact `HMJD_UTC -> BJD_TDB` conversion (**Trap #21**), Peters (1964) `t_GW` uses unified CODATA SI constants (`47,108.64 Myr` prefactor), and `sub_bls_n_flat_core` / `sub_bls_had_flat_core` are exported on `P/k` rows for `58,109/58,109` exact round-trip reproducibility.
| Gaia DR3 `source_id` | Class | `G` | `d` (pc) | `P` (d) | `Depth` | `LONO` | `p_chance` | VSX |
|---|---|---:|---:|---:|---:|---:|---:|---|
| `4502791280167836416` | `MOD_FAP_LONGP_TRANSIT_CAND` | 17.81 | 243.9 | 10.50412 | 0.26 | 16.5 | 0.016 | — |
| `4609266096415573120` | `MOD_FAP_LONGP_TRANSIT_CAND` | 18.57 | 360.3 | 4.24130 | 0.28 | 14.6 | 0.018 | — |

## Top Ultra-Short Pulsators & Rapid Rotators (`< 30 min`)
| Gaia DR3 `source_id` | Class | Strip | `G` | `d` (pc) | `P` (s) | `log10(FAP_LONO)` | VSX |
|---|---|---|---:|---:|---:|---:|---|
| `231728432107379712` | `ULTRARAPID_OFFSTRIP_ROTATOR_OR_AMCVN` | `OFF_STRIP_WD` | 19.16 | 363.0 | 1588.85 | -285.3 | — |
| `4512557005011225472` | `ULTRASHORT_PULSATOR_OR_RAPID_BINARY` | `ZZ_CETI_DAV` | 19.93 | 301.6 | 1780.66 | -106.1 | — |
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
- **`4512557005011225472` (`1780.7 s`, `0.138 mag`, `12,785 K`):** relabeled neutrally as `BLIND_ULTRASHORT_PULSATOR_OR_RAPID_BINARY` because high-amplitude ~30 min signals on the hot edge of the ZZ Ceti strip can be rapid rotators or compact binaries (`P_orb < 60 min` ellipsoidal waves sit above `48 c/d` in Engine 3).
- **Residual sub-day period caveats:** `SDSS J011009.09+132616.1` (`0.332687 d = 3.0058 c/d`, masked by the `3 c/d` diurnal alias), `GY Cet` (`UGWZ+ZZ` dwarf nova with outbursts), `IW Eri` (`AM` polar), and `SDSS J105756.93+130703.5` (`4` in-eclipse ZTF points) remain at non-1× periods due to sparse/outbursting cadence or diurnal masking; `MGAB-V1236` (`5×→1×`), `CSS06653` (`4×→1×`), and `EPIC 212235321` (`2×→1×`) all resolved cleanly to exact `1.000×` VSX periods.

## Figures
- [fig1_wd400_5bucket_and_16traps.png](../figures/fig1_wd400_5bucket_and_16traps.png)
- [fig2_period_depth_and_lisa_gw.png](../figures/fig2_period_depth_and_lisa_gw.png)
- [fig3_top_discoveries_phase_showcase.png](../figures/fig3_top_discoveries_phase_showcase.png)
- [fig4_wd_cmd_strips_and_lunar_forensics.png](../figures/fig4_wd_cmd_strips_and_lunar_forensics.png)

## Resumen en Español
Barrido unificado de 4 motores (`2,0 min – 30,0 d`) sobre las **`58,109` enanas blancas `200–400 pc`** de Gentile Fusillo+21 (100 % disjuntas de `c008`/`c009`), auditadas en **ZTF DR** (`54,802` curvas con `≥ 40` épocas, `0` errores), **Gaia DR3 `≤30"`** (`0` auto-emparejamientos) y **AAVSO VSX** (`J2000`, preservando `"NA"`).
- **Descubrimientos limpios:** **`278`** (**`211`** ausentes de VSX independiente), incluyendo **`106`** eclipsantes sub-día/compactas (**`41`** no eruptivas con `t_GW` *hipotético* `WD+WD < 13,8 Gyr` — cota superior pendiente de espectroscopia/IR para excluir `WD+dM` y CVs), **`8`** candidatos a tránsito de bajo FAP/escombros (**`12`** alineaciones por azar rechazadas por **Trampa #18**) y **`164`** pulsantes/rotadores/CVs.
