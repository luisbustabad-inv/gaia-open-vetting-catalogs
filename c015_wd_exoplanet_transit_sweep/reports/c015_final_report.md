# Color #15 — Blind 1.025–30 d Exoplanet Transit, Detached Eclipser & Long-Period Rotator Sweep (`v1.0`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))

## Overview
- **Parent sample:** All **`48,487`** cached `0–200 pc` Gaia DR3 white dwarfs (`n_ZTF >= 60` from Colors #8–#9; `0` errors across `97/97` overnight checkpoint chunks, **`6.05 h`** on 48 cores).
- **Three complementary engines (`1.025–30.0 d`):** (1) dense logarithmic homoscedastic `BoxLeastSquares` (`100,000` periods, `1.025–15 d`, durations `22–137 min`); (2) exact **Dip-Pair Harmonic BLS** (`1.025–30 d`, durations `5.8–28.8 min`, `WD 1856+534 b` regime); and (3) homoscedastic `RFFT+LS` (`1.025–15 d` rotators/reflection binaries).
- **Targeted Phase 2 vetting:** raw unclipped ZTF transit-core check (zero flat-core contradiction veto), direct sub-day `0.12–1.00 d` subharmonic search + exclusion of already-detected `c012` sub-day eclipsers, extended rational & lunar-beat alias mask, out-of-band diurnal-beat LS veto (`31` `0.25–1.025 d` / `> 15 d` beat impostors removed), multi-night `LS` `LONO <= -6.0`, **`885`** fresh GAVO `gaia.dr3lite` `<= 30"` neighbor cones (`0` self-matches, `63` Sirius-like wide binaries), and J2000-propagated Harvard VizieR AAVSO VSX provenance (reused from Color #12 across all priority stars; `VSX_GAIA_AUTO` strictly excluded from ground truth).
- **New discoveries & rescues:** **`218`** clean discoveries (**`216`** absent from independent AAVSO VSX; **`148`** rescued from Colors #8–#9 `QUIET` and **`200`** from Color #12 `QUIET`).

## Final 5-Bucket Classification (`N = 48,487`)
| Bucket | Count | % |
|---|---:|---:|
| `STRONG_LONGP_TRANSIT_OR_ECLIPSER` | **12** | 0.025% |
| `CANDIDATE_LONGP_TRANSIT_OR_DIPPER` | **176** | 0.363% |
| `CONFIRMED_LONGP_ROTATOR_OR_REFLECTION` | **30** | 0.062% |
| `FALSE_POSITIVE_ALIAS_SUBHARMONIC_OR_BLEND` | **6,440** | 13.282% |
| `QUIET_NO_LONGP_DETECTION` | **41,829** | 86.268% |

## Forensic False-Positive Breakdown & Trap #14
Of **`6,658`** raw Phase-1 triggers, Phase 2 cleanly eliminated **`6,440`**:
| Rejection Category | Count |
|---|---:|
| Unphased faint scatter / low LONO | **3,745** |
| `<= 30"` Gaia blend / bright-star halo (Trap #5) | **996** |
| CV / outburst state mimic | **721** |
| Extended lunar / rational alias (incl. **`146`** at `1.0726 d`!) | **641** |
| Flat-core transit contradiction (Trap #14) | **101** |
| Sub-day (`< 1 d`) eclipser subharmonic | **214** |
| Multi-OID offset (`>= 0.15 mag`, Trap #3) | **22** |

- **Trap #14 highlight:** Out of **`357`** raw dual-band `LS` (`FAP <= 10^-6`) detections, **`146`** piled up on the sharp ZTF **fortnightly lunar-diurnal beat** `f = 1 - 2/P_syn = 0.9323 c/d` (`P = 1.0726 d`), and **`179`** total fell inside extended lunar/rational aliases. An additional **`31`** unaliased-looking LS rotators were vetoed by the out-of-band diurnal-beat check as `0.25–1.025 d` or `> 15 d` beats (e.g., `SDSS J121929.46+471522.8`, `EA/WD`, `P_VSX = 1.272 d`, whose `P_orb/2 = 0.6360 d` double-wave beat with `f_sid` at `1.7556 d`, while Engine 1 `BLS` recovered `1.272009 d` directly). Independently, the raw ZTF transit-core check caught **`415`** stars with flat `~0 mag` points directly contradicting sparse-BLS dips!

## Positive Controls & Empirical `WD 1856+534 b` Audit
- **`WD 1856+534 b` (`2146576589564898688`):** `2601` clean SNAD ZTF DR points (`12` within `±7 min` of the Vanderburg+2020 ephemeris), `max Δmag` inside transit window = **`0.035` mag** (overall max = `0.175` mag) — empirically confirming that deep transit cores of `WD 1856+534 b` are absent from SNAD ZTF DR `catflags == 0`!
- **`847322662964518400`** (`Gaia DR3 847322662964518528`, `E`, `P_VSX = 1.1293 d`): `BLS=1.129321`, `EXO=1.129324`, `LS=1.301634`, halo=`GAIA_NEIGHBOR_BLEND_2P5ARC`, bucket=`FALSE_POSITIVE_ALIAS_SUBHARMONIC_OR_BLEND`.
- **`6045834907766221056`** (`Gaia DR3 6045834907766221184`, `E`, `P_VSX = 3.0972 d`): `BLS=2.018608`, `EXO=1.199362`, `LS=3.062962`, halo=`GAIA_NEIGHBOR_BLEND_2P5ARC`, bucket=`FALSE_POSITIVE_ALIAS_SUBHARMONIC_OR_BLEND`.
- **`2428675569186550784`** (`SDSS J000555.90-100213.5`, `ROT/WD`, `P_VSX = 2.11 d`): `BLS=1.305938`, `EXO=None`, `LS=2.109839`, halo=`CLEAN`, bucket=`CONFIRMED_LONGP_ROTATOR_OR_REFLECTION`.
- **`1545014807135001088`** (`SDSS J121929.46+471522.8`, `EA/WD`, `P_VSX = 1.272 d`): `BLS=1.272009`, `EXO=None`, `LS=1.755607`, halo=`CLEAN`, bucket=`FALSE_POSITIVE_ALIAS_SUBHARMONIC_OR_BLEND`.

## Gold: Strong `1.025–30 d` Periodic Transit / Detached Eclipser Candidates (`12` total)
Zero flat-core contradictions, dual-band `zg` + `zr` confirmed dips, `>= 3` nights, `LONO >= 14.0`, `f_4σ >= 0.65` (or `>= 4` nights & `f_4σ >= 0.50`), clean `<= 30"` Gaia halo, non-alias, and absent from `c012` sub-day eclipsers. **Follow-up caveat:** 3-night narrow (`5.8 min`) transit alignments are high-priority follow-up targets; a 4th observed ingress/egress is required to uniquely lock the orbital period against residual aliases.

| Gaia DR3 `source_id` | `G` | `M_G` | `d` (pc) | Eng | `P` (d) | `dur` (m) | `dep` | `n_dip` / `ng` | `LONO` | `f_4σ` | `c89` | VSX |
|---|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---|---|
| `3108543191060840960` | 18.24 | 12.23 | 159.0 | EXO | 1.26386 | 5.8 | 0.39 | 3/3 | 18.9 | 1.00 | `QUIET_OR_INSUFFICIENT_ZTF_WD` | NOT_IN_VSX |
| `2287917327548728192` | 18.22 | 12.06 | 170.7 | EXO | 8.20843 | 10.4 | 0.32 | 3/3 | 18.4 | 1.00 | `QUIET_OR_INSUFFICIENT_ZTF_WD` | NOT_IN_VSX |
| `4194084458455944448` | 18.47 | 15.02 | 49.2 | EXO | 2.04208 | 5.8 | 0.35 | 3/3 | 16.4 | 1.00 | `QUIET_OR_INSUFFICIENT_ZTF_WD` | NOT_IN_VSX |
| `2077260657835540992` | 18.35 | 13.77 | 82.2 | EXO | 5.38014 | 17.3 | 0.37 | 3/3 | 16.1 | 1.00 | `QUIET_OR_INSUFFICIENT_ZTF_WD` | NOT_IN_VSX |
| `1823737951093857280` | 19.70 | 14.68 | 101.0 | EXO | 6.41860 | 10.4 | 0.47 | 4/3 | 15.3 | 0.75 | `QUIET_OR_INSUFFICIENT_ZTF_WD` | NOT_IN_VSX |
| `3295060151707024512` | 18.20 | 12.83 | 118.4 | EXO | 2.11410 | 5.8 | 0.39 | 3/3 | 15.1 | 0.75 | `FALSE_POSITIVE_OID_BLEND_OR_FAINT_NOISE` | NOT_IN_VSX |
| `1787830302180188032` | 18.33 | 12.22 | 166.5 | EXO | 2.82439 | 5.8 | 0.36 | 3/3 | 15.0 | 1.00 | `QUIET_OR_INSUFFICIENT_ZTF_WD` | NOT_IN_VSX |
| `4347485335761990016` | 18.52 | 13.52 | 100.0 | BLS | 3.66742 | 21.6 | 0.35 | 3/3 | 14.8 | 1.00 | `QUIET_OR_INSUFFICIENT_ZTF_WD` | NOT_IN_VSX |
| `3361069508377436672` | 18.62 | 12.29 | 184.7 | EXO | 1.82206 | 10.4 | 0.37 | 3/3 | 14.8 | 0.75 | `QUIET_OR_INSUFFICIENT_ZTF_WD` | NOT_IN_VSX |
| `529870596344748800` | 18.58 | 12.94 | 134.3 | EXO | 10.31792 | 28.8 | 0.40 | 3/3 | 14.3 | 1.00 | `QUIET_OR_INSUFFICIENT_ZTF_WD` | NOT_IN_VSX |
| `3328672703204754176` | 18.45 | 13.17 | 113.6 | EXO | 8.55311 | 17.3 | 0.33 | 3/3 | 14.3 | 0.67 | `QUIET_OR_INSUFFICIENT_ZTF_WD` | NOT_IN_VSX |
| `3957177395299370496` | 18.70 | 13.45 | 112.0 | EXO | 6.83469 | 5.8 | 0.53 | 3/3 | 14.0 | 1.00 | `QUIET_OR_INSUFFICIENT_ZTF_WD` | NOT_IN_VSX |

## Top Silver `1.025–30 d` Candidate Transits / Dippers (`176` total — showing top 15)
| Gaia DR3 `source_id` | `G` | `M_G` | `d` (pc) | Eng | `P` (d) | `dur` (m) | `dep` | `n_dip` / `ng` | `LONO` | `f_4σ` | `c89` |
|---|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---|
| `442497084509645568` | 16.35 | 12.76 | 52.2 | EXO | 1.96034 | 5.8 | 0.90 | 3/3 | 102.7 | 0.50 | `CONFIRMED_ECLIPSING_OR_DEEP_DIPPER_WD` |
| `3927900355589005056` | 18.32 | 14.54 | 56.9 | BLS | 6.75897 | 79.9 | 0.89 | 4/3 | 55.9 | 0.57 | `CONFIRMED_ECLIPSING_OR_DEEP_DIPPER_WD` |
| `129351018954773120` | 16.42 | 12.02 | 75.8 | EXO | 1.92890 | 5.8 | 0.62 | 3/3 | 53.4 | 0.33 | `CONFIRMED_ECLIPSING_OR_DEEP_DIPPER_WD` |
| `4249314752877646208` | 16.38 | 11.46 | 96.3 | EXO | 1.05748 | 5.8 | 0.54 | 3/3 | 46.3 | 0.43 | `CONFIRMED_ECLIPSING_OR_DEEP_DIPPER_WD` |
| `2654170736729886976` | 13.93 | 10.49 | 48.8 | EXO | 6.67089 | 10.4 | 0.49 | 3/3 | 44.1 | 0.38 | `CONFIRMED_ECLIPSING_OR_DEEP_DIPPER_WD` |
| `470639806179201792` | 16.56 | 13.69 | 37.4 | EXO | 1.35312 | 5.8 | 0.46 | 4/3 | 37.4 | 0.50 | `CONFIRMED_ECLIPSING_OR_DEEP_DIPPER_WD` |
| `1842382266652358912` | 16.35 | 10.67 | 136.6 | EXO | 8.40262 | 10.4 | 0.34 | 3/3 | 30.9 | 0.43 | `QUIET_OR_INSUFFICIENT_ZTF_WD` |
| `3796414192429498880` | 17.15 | 11.33 | 145.9 | EXO | 2.74150 | 17.3 | 0.50 | 3/3 | 28.3 | 0.38 | `CONFIRMED_ECLIPSING_OR_DEEP_DIPPER_WD` |
| `1917752684926039296` | 18.52 | 12.05 | 196.7 | EXO | 4.63751 | 5.8 | 0.60 | 3/3 | 22.7 | 0.33 | `CONFIRMED_ECLIPSING_OR_DEEP_DIPPER_WD` |
| `3783141506534958720` | 18.56 | 14.51 | 64.6 | EXO | 1.40605 | 5.8 | 0.70 | 3/3 | 18.8 | 0.50 | `CONFIRMED_ECLIPSING_OR_DEEP_DIPPER_WD` |
| `1548117972546002560` | 18.68 | 14.41 | 71.4 | EXO | 1.92849 | 5.8 | 0.75 | 4/3 | 18.6 | 0.40 | `CONFIRMED_ECLIPSING_OR_DEEP_DIPPER_WD` |
| `1830007362067159808` | 18.48 | 14.37 | 66.2 | EXO | 1.44595 | 5.8 | 0.25 | 3/3 | 17.7 | 0.60 | `QUIET_OR_INSUFFICIENT_ZTF_WD` |
| `1871220493849872512` | 18.51 | 13.70 | 92.0 | EXO | 4.17662 | 10.4 | 0.37 | 3/3 | 16.9 | 0.60 | `QUIET_OR_INSUFFICIENT_ZTF_WD` |
| `297039594594263936` | 18.91 | 13.08 | 146.4 | EXO | 2.57463 | 10.4 | 0.52 | 4/4 | 16.6 | 0.36 | `CONFIRMED_ECLIPSING_OR_DEEP_DIPPER_WD` |
| `339032146979070336` | 18.57 | 13.02 | 128.9 | EXO | 2.08903 | 10.4 | 0.44 | 3/3 | 16.3 | 0.30 | `FALSE_POSITIVE_OID_BLEND_OR_FAINT_NOISE` |

## Top 20 Clean `1.025–15 d` Magnetic WD Rotators / Reflection Binaries (`30` total)
| Gaia DR3 `source_id` | `G` | `M_G` | `d` (pc) | `P` (d) | `amp` | `log₁₀(FAP)` | `LONO` | `χ²_trim` | VSX |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `2737921155893258496` | 16.64 | 13.56 | 41.4 | 2.84978 | 0.017 | -261.5 | -261.1 | 1.94 | NOT_IN_VSX |
| `381335822504421376` | 17.98 | 12.16 | 145.8 | 1.04797 | 0.039 | -233.8 | -230.7 | 2.27 | VSX_GAIA_AUTO |
| `4608235514718975104` | 16.10 | 9.96 | 168.7 | 4.26749 | 0.016 | -217.6 | -217.2 | 2.30 | NOT_IN_VSX |
| `4235280071072332672` | 13.59 | 13.28 | 11.6 | 1.44176 | 0.037 | -177.8 | -121.3 | 6.62 | NOT_IN_VSX |
| `1951870157081161216` | 16.33 | 13.35 | 39.4 | 3.52249 | 0.015 | -176.8 | -172.8 | 1.58 | NOT_IN_VSX |
| `2428675569186550784` | 17.94 | 12.05 | 150.7 | 2.10984 | 0.064 | -139.2 | -137.7 | 3.39 | SDSS J000555.90-100213.5 (ROT/WD) |
| `668317840636534912` | 17.07 | 13.45 | 52.9 | 6.65916 | 0.020 | -96.0 | -89.5 | 1.62 | NOT_IN_VSX |
| `1465214177336901376` | 17.91 | 13.33 | 82.3 | 9.48572 | 0.032 | -95.8 | -93.5 | 1.78 | VSX_GAIA_AUTO |
| `2696907203218467584` | 18.20 | 12.90 | 115.2 | 4.22227 | 0.035 | -79.3 | -78.8 | 1.91 | NOT_IN_VSX |
| `2225895732054349696` | 18.68 | 13.27 | 120.7 | 3.72734 | 0.041 | -71.0 | -67.9 | 1.72 | NOT_IN_VSX |
| `1896240293251838848` | 18.79 | 12.87 | 152.8 | 2.88801 | 0.033 | -63.4 | -63.3 | 2.10 | NOT_IN_VSX |
| `2142214582123560064` | 19.38 | 13.36 | 160.4 | 2.78745 | 0.044 | -56.1 | -58.2 | 1.57 | NOT_IN_VSX |
| `1082953944734686720` | 17.15 | 13.47 | 54.4 | 1.19922 | 0.014 | -55.5 | -53.5 | 1.69 | NOT_IN_VSX |
| `423890216732626304` | 19.31 | 13.21 | 165.7 | 2.93890 | 0.039 | -53.7 | -49.2 | 1.72 | NOT_IN_VSX |
| `2723350492226010880` | 17.70 | 13.04 | 85.5 | 4.40904 | 0.013 | -47.5 | -50.0 | 1.53 | NOT_IN_VSX |
| `313206676129937408` | 16.95 | 11.46 | 125.3 | 2.26596 | 0.015 | -46.8 | -47.0 | 1.52 | VSX_GAIA_AUTO |
| `3442880968845785984` | 18.14 | 13.11 | 101.6 | 8.64642 | 0.026 | -37.7 | -27.1 | 2.04 | NOT_IN_VSX |
| `3935214272577795712` | 18.01 | 12.24 | 142.1 | 1.30988 | 0.019 | -35.7 | -35.6 | 1.76 | NOT_IN_VSX |
| `294344661530404992` | 19.19 | 12.83 | 187.2 | 2.28559 | 0.048 | -34.3 | -34.1 | 1.65 | NOT_IN_VSX |
| `294447495931751424` | 19.47 | 13.21 | 179.0 | 1.40941 | 0.051 | -31.4 | -31.6 | 1.61 | NOT_IN_VSX |

## Figures
- [fig1_c015_5bucket_and_traps.png](../figures/fig1_c015_5bucket_and_traps.png)
- [fig2_transit_purity_and_lunar_alias.png](../figures/fig2_transit_purity_and_lunar_alias.png)
- [fig3_top_longp_transits_and_rotators.png](../figures/fig3_top_longp_transits_and_rotators.png)
- [fig4_wd_cmd_and_period_distribution.png](../figures/fig4_wd_cmd_and_period_distribution.png)

## Resumen en Español
Barrido ciego en tres motores (`1.025–30.0 d`) sobre las **`48,487` enanas blancas a `0–200 pc`** cacheadas en los Colores #8 y #9 (`6.05 h` en 48 núcleos, `97/97` bloques completos, `0` errores), diseñado específicamente para el régimen de tránsitos planetarios tipo `WD 1856+534 b`, eclipses separados y rotadoras magnéticas lentas.
- **Resultados limpios (`218` estrellas, `216` ausentes en VSX independiente):** **`12`** candidatas **Oro** a tránsito/eclipse periódico (`0` puntos planos en el núcleo, dual-band `zg`+`zr`, `LONO >= 14`), **`176`** candidatas **Plata**, y **`30`** rotadoras magnéticas/binarias de reflexión de `1.025–15 d` (`LONO <= -6`).
- **Rescates reales:** **`148`** rescatadas desde `QUIET` en Colores #8–#9 y **`200`** desde `QUIET` en Color #12.
- **Trampa #14 descubierta:** **`146/357`** alertas `RFFT+LS` de doble banda cayeron exactamente sobre el batido lunar quincenal **`f = 1 - 2/P_syn = 0.9323 c/d` (`P = 1.0726 d`)**, y el veto de núcleo plano eliminó **`415`** estrellas donde puntos planos `~0 mag` contradecían directamente al BLS disperso.
- **Auditoría empírica de `WD 1856+534 b`:** de `2601` puntos limpios en SNAD ZTF DR (`12` dentro de `±7 min` de la efeméride de Vanderburg+2020), la caída máxima en ventana es **`0.035` mag**, demostrando que el núcleo profundo del tránsito no sobrevive en `catflags == 0`.
