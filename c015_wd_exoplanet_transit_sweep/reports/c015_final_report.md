# Color #15 — Blind 1.025–30 d Exoplanet Transit, Detached Eclipser & Long-Period Rotator Sweep (`v1.1`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353)) · **Changelog:** [`../CHANGELOG.md`](../CHANGELOG.md)

## Overview (`v1.1` Errata & Trap #18 Upgrade)
- **Parent sample:** All **`48,487`** cached `0–200 pc` Gaia DR3 white dwarfs (`n_ZTF >= 60` from Colors #8–#9; `0` errors across `97/97` overnight checkpoint chunks, **`6.05 h`** on 48 cores).
- **What changed in `v1.1` (addressing external audit):**
  1. **Trap #18 exact geometric permutation null test (adaptive `200 → 3,000` trials):** Evaluated on all **`966`** flat-core-clean `1.025–30 d` transit triggers (**`59`** refined to `3,000` trials when `p_200 ≤ 0.15`; median `p_chance = 0.893`); **`181`** chance alignments (`p_chance > 0.05`) were demoted to `BLIND_FP_CHANCE_DIP_ALIGNMENT`. Retired the overstated `Gold`/`Silver` labels. Exact `v1.0 → v1.1` label transitions exported in `c015_v1_0_to_v1_1_transitions.csv`; `passes_c008_v1_0_strict_adql` flags the **`87`** query-sensitive `c008` WDs triggered (`0` surviving clean).
  2. **Stronger rotator vetting (`LONO log₁₀FAP ≤ -15.0`):** Removed `"CONFIRMED"` from the rotator bucket (`CANDIDATE_LONGP_ROTATOR_OR_REFLECTION`) and demoted **`5`** weak detections (`-15 < LONO ≤ -6`, incl. `4491309836152379264` & `3082984910130769536`).
  3. **`c008`/`c009` rotator reconciliation:** Documented below why `21` prior `v1.0` rotators had been flagged `FALSE_POSITIVE_OID_BLEND_OR_FAINT_NOISE` in `c008`/`c009` (non-alias-masked `oid_ls_period_d`, incl. known `ROT/WD` `SDSS J000555.90-100213.5`!).
  4. **`0.92–0.96 c/d` lunar-wing audit:** Widened `is_extended_long_period_alias` lunar sidebands to `±0.0065 c/d` (both `+` and `-`); surviving clean hits inside `0.92–0.96 c/d`: **`0`** transit(s) and **`2`** rotator(s).
- **New discoveries & rescues:** **`30`** clean discoveries (**`29`** absent from independent AAVSO VSX; **`11`** rescued from Colors #8–#9 `QUIET` and **`22`** from Color #12 `QUIET`).

## Final 5-Bucket Classification (`N = 48,487`)
| Bucket | Count | % |
|---|---:|---:|
| `STRONG_LONGP_TRANSIT_OR_ECLIPSER` | **0** | 0.000% |
| `CANDIDATE_LONGP_TRANSIT_OR_DIPPER` | **6** | 0.012% |
| `CANDIDATE_LONGP_ROTATOR_OR_REFLECTION` | **24** | 0.049% |
| `FALSE_POSITIVE_ALIAS_SUBHARMONIC_OR_BLEND` | **6,628** | 13.670% |
| `QUIET_NO_LONGP_DETECTION` | **41,829** | 86.268% |

## Forensic False-Positive Breakdown & Traps #14 + #18
Of **`6,658`** raw Phase-1 triggers, Phase 2 cleanly eliminated **`6,628`**:
| Rejection Category | Count |
|---|---:|
| Unphased faint scatter / low LONO | **3,740** |
| `<= 30"` Gaia blend / bright-star halo (Trap #5) | **996** |
| CV / outburst state mimic | **721** |
| Extended lunar / rational alias (incl. **`146`** at `1.0726 d`!) | **652** |
| Flat-core transit contradiction (Trap #14) | **96** |
| Sub-day (`< 1 d`) eclipser subharmonic | **215** |
| Chance dip alignment (`p_chance > 0.05`, Trap #18) | **181** |
| Weak rotator (`-15 < LONO ≤ -6`) | **5** |
| Multi-OID offset (`>= 0.15 mag`, Trap #3) | **22** |

## Reconciliation of Rotators vs. Colors #8–#9 (`c008`/`c009`)
Colors #8–#9 did not mask diurnal aliases during `oid_ls_period_d` evaluation, so smooth sinusoidal WD rotators (including the known magnetic rotator **`SDSS J000555.90-100213.5`**, `P_VSX = 2.11 d`) locked onto spurious sub-day aliases (`0.24–0.68 d`) and failed `SINGLE_BAND_ARTIFACT` / `LOW_R2_OR_ALIAS_RESIDUAL` — NOT blend/halo checks:

| `c008`/`c009` Bucket | `c008`/`c009` `final_reason` | Count |
|---|---|---:|
| `CONFIRMED_PERIODIC_VARIABLE_WD` | `NONE` | **1** |
| `FALSE_POSITIVE_OID_BLEND_OR_FAINT_NOISE` | `FAINT_NOISE_NOT_5SIG` | **1** |
| `FALSE_POSITIVE_OID_BLEND_OR_FAINT_NOISE` | `LOW_R2_OR_ALIAS_RESIDUAL` | **8** |
| `FALSE_POSITIVE_OID_BLEND_OR_FAINT_NOISE` | `LOW_SIGNIFICANCE_RESIDUAL` | **4** |
| `FALSE_POSITIVE_OID_BLEND_OR_FAINT_NOISE` | `SINGLE_BAND_ARTIFACT` | **4** |
| `QUIET_OR_INSUFFICIENT_ZTF_WD` | `FLAT_OR_QUIET_WD` | **3** |
| `QUIET_OR_INSUFFICIENT_ZTF_WD` | `QUIET_OR_INSUFF` | **3** |

## Positive Controls & Empirical `WD 1856+534 b` Audit
- **`WD 1856+534 b` (`2146576589564898688`):** `2601` clean SNAD ZTF DR points (`12` within `±7 min` of the Vanderburg+2020 ephemeris), `max Δmag` inside transit window = **`0.035` mag** (overall max = `0.175` mag) — empirically confirming that deep transit cores of `WD 1856+534 b` are absent from SNAD ZTF DR `catflags == 0`!
- **`847322662964518400`** (`Gaia DR3 847322662964518528`, `E`, `P_VSX = 1.1293 d`): `BLS=1.129321`, `EXO=1.129324`, `LS=1.301634`, halo=`GAIA_NEIGHBOR_BLEND_2P5ARC`, bucket=`FALSE_POSITIVE_ALIAS_SUBHARMONIC_OR_BLEND`.
- **`6045834907766221056`** (`Gaia DR3 6045834907766221184`, `E`, `P_VSX = 3.0972 d`): `BLS=2.018608`, `EXO=1.199362`, `LS=3.062962`, halo=`GAIA_NEIGHBOR_BLEND_2P5ARC`, bucket=`FALSE_POSITIVE_ALIAS_SUBHARMONIC_OR_BLEND`.
- **`2428675569186550784`** (`SDSS J000555.90-100213.5`, `ROT/WD`, `P_VSX = 2.11 d`): `BLS=1.305938`, `EXO=None`, `LS=2.109839`, halo=`CLEAN`, bucket=`CANDIDATE_LONGP_ROTATOR_OR_REFLECTION`.
- **`1545014807135001088`** (`SDSS J121929.46+471522.8`, `EA/WD`, `P_VSX = 1.272 d`): `BLS=1.272009`, `EXO=None`, `LS=1.755607`, halo=`CLEAN`, bucket=`FALSE_POSITIVE_ALIAS_SUBHARMONIC_OR_BLEND`.

## Strong `1.025–30 d` Transit / Detached Eclipser Candidates (`0` total)
Zero flat-core contradictions, dual-band `zg` + `zr` confirmed dips, `>= 3` nights, `LONO >= 14.0`, `f_4σ >= 0.65` (or `>= 4` nights & `f_4σ >= 0.50`), **Trap #18 `p_chance <= 0.02`** (or `<= 0.05` & `>= 4` nights), clean `<= 30"` Gaia halo. **Follow-up caveat:** All surviving 3-night narrow alignments (led by `933343603702004352` at `P = 13.421044 d`, `43.2 min` box) require observation of a **4th predicted transit night** to lock the period uniquely.

| Gaia DR3 `source_id` | `G` | `d` (pc) | Eng | `P` (d) | `dur` (m) | `dep` | `n_dip`/`ng` | `LONO` | `p_chance` | `f_4σ` | VSX |
|---|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---|

## Candidate `1.025–30 d` Transits / Dippers (`6` total — showing top 20)
| Gaia DR3 `source_id` | `G` | `d` (pc) | Eng | `P` (d) | `dur` (m) | `dep` | `n_dip`/`ng` | `LONO` | `p_chance` | `f_4σ` |
|---|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|
| `2287917327548728192` | 18.22 | 170.7 | EXO | 8.20843 | 10.4 | 0.32 | 3/3 | 18.4 | 0.034 | 1.00 |
| `1585428628325094400` | 19.03 | 193.5 | BLS | 13.48132 | 43.2 | 0.46 | 3/3 | 13.2 | 0.006 | 0.67 |
| `907833117166674304` | 18.10 | 126.8 | EXO | 2.65303 | 5.8 | 0.30 | 3/3 | 11.8 | 0.050 | 1.00 |
| `933343603702004352` | 18.13 | 126.3 | BLS | 13.42104 | 43.2 | 0.28 | 5/3 | 11.5 | 0.010 | 0.80 |
| `1383292181587562496` | 18.49 | 53.9 | BLS | 6.45168 | 21.6 | 0.26 | 3/3 | 11.4 | 0.007 | 0.67 |
| `4017019380792709376` | 19.11 | 128.7 | BLS | 10.72611 | 21.6 | 0.52 | 3/3 | 11.3 | 0.016 | 0.67 |

## Candidate `1.025–15 d` Magnetic WD Rotators / Reflection Binaries (`24` total, `LONO ≤ -15`)
| Gaia DR3 `source_id` | `G` | `d` (pc) | `P` (d) | `amp` | `LONO` | `χ²_trim` | `c89_reason` | VSX |
|---|---:|---:|---:|---:|---:|---:|---|---|
| `2737921155893258496` | 16.64 | 41.4 | 2.84978 | 0.017 | -261.1 | 1.94 | `QUIET_OR_INSUFF` | NOT_IN_VSX |
| `381335822504421376` | 17.98 | 145.8 | 1.04797 | 0.039 | -230.7 | 2.27 | `NONE` | VSX_GAIA_AUTO |
| `4608235514718975104` | 16.10 | 168.7 | 4.26749 | 0.016 | -217.2 | 2.30 | `FLAT_OR_QUIET_WD` | NOT_IN_VSX |
| `4235280071072332672` | 13.59 | 11.6 | 1.44176 | 0.037 | -121.3 | 6.62 | `QUIET_OR_INSUFF` | NOT_IN_VSX |
| `1951870157081161216` | 16.33 | 39.4 | 3.52249 | 0.015 | -172.8 | 1.58 | `QUIET_OR_INSUFF` | NOT_IN_VSX |
| `2428675569186550784` | 17.94 | 150.7 | 2.10984 | 0.064 | -137.7 | 3.39 | `SINGLE_BAND_ARTIFACT` | SDSS J000555.90-100213.5 (ROT/WD) |
| `668317840636534912` | 17.07 | 52.9 | 6.65916 | 0.020 | -89.5 | 1.62 | `LOW_SIGNIFICANCE_RESIDUAL` | NOT_IN_VSX |
| `1465214177336901376` | 17.91 | 82.3 | 9.48572 | 0.032 | -93.5 | 1.78 | `LOW_SIGNIFICANCE_RESIDUAL` | VSX_GAIA_AUTO |
| `2696907203218467584` | 18.20 | 115.2 | 4.22227 | 0.035 | -78.8 | 1.91 | `SINGLE_BAND_ARTIFACT` | NOT_IN_VSX |
| `2225895732054349696` | 18.68 | 120.7 | 3.72734 | 0.041 | -67.9 | 1.72 | `LOW_R2_OR_ALIAS_RESIDUAL` | NOT_IN_VSX |
| `1896240293251838848` | 18.79 | 152.8 | 2.88801 | 0.033 | -63.3 | 2.10 | `LOW_R2_OR_ALIAS_RESIDUAL` | NOT_IN_VSX |
| `2142214582123560064` | 19.38 | 160.4 | 2.78745 | 0.044 | -58.2 | 1.57 | `FAINT_NOISE_NOT_5SIG` | NOT_IN_VSX |
| `1082953944734686720` | 17.15 | 54.4 | 1.19922 | 0.014 | -53.5 | 1.69 | `LOW_SIGNIFICANCE_RESIDUAL` | NOT_IN_VSX |
| `423890216732626304` | 19.31 | 165.7 | 2.93890 | 0.039 | -49.2 | 1.72 | `LOW_R2_OR_ALIAS_RESIDUAL` | NOT_IN_VSX |
| `2723350492226010880` | 17.70 | 85.5 | 4.40904 | 0.013 | -50.0 | 1.53 | `LOW_R2_OR_ALIAS_RESIDUAL` | NOT_IN_VSX |
| `313206676129937408` | 16.95 | 125.3 | 2.26596 | 0.015 | -47.0 | 1.52 | `LOW_SIGNIFICANCE_RESIDUAL` | VSX_GAIA_AUTO |
| `3442880968845785984` | 18.14 | 101.6 | 8.64642 | 0.026 | -27.1 | 2.04 | `SINGLE_BAND_ARTIFACT` | NOT_IN_VSX |
| `3935214272577795712` | 18.01 | 142.1 | 1.30988 | 0.019 | -35.6 | 1.76 | `LOW_R2_OR_ALIAS_RESIDUAL` | NOT_IN_VSX |
| `294344661530404992` | 19.19 | 187.2 | 2.28559 | 0.048 | -34.1 | 1.65 | `FLAT_OR_QUIET_WD` | NOT_IN_VSX |
| `294447495931751424` | 19.47 | 179.0 | 1.40941 | 0.051 | -31.6 | 1.61 | `SINGLE_BAND_ARTIFACT` | NOT_IN_VSX |
| `4449596804535578624` | 18.56 | 109.3 | 4.30125 | 0.027 | -30.1 | 1.81 | `LOW_R2_OR_ALIAS_RESIDUAL` | NOT_IN_VSX |
| `3656469211440196736` | 17.57 | 63.0 | 1.06106 | 0.020 | -25.7 | 2.03 | `LOW_R2_OR_ALIAS_RESIDUAL` | NOT_IN_VSX |
| `545954527313535488` | 19.44 | 160.9 | 1.46067 | 0.039 | -23.5 | 1.61 | `FLAT_OR_QUIET_WD` | NOT_IN_VSX |
| `894957694270675584` | 17.93 | 72.7 | 4.53553 | 0.012 | -15.1 | 1.70 | `LOW_R2_OR_ALIAS_RESIDUAL` | NOT_IN_VSX |

## Figures
- [fig1_c015_5bucket_and_traps.png](../figures/fig1_c015_5bucket_and_traps.png)
- [fig2_transit_purity_and_lunar_alias.png](../figures/fig2_transit_purity_and_lunar_alias.png)
- [fig3_top_longp_transits_and_rotators.png](../figures/fig3_top_longp_transits_and_rotators.png)
- [fig4_wd_cmd_and_period_distribution.png](../figures/fig4_wd_cmd_and_period_distribution.png)

## Resumen en Español (`v1.1`)
Actualización **`v1.1`** del barrido ciego `1.025–30.0 d` sobre **`48,487` enanas blancas `0–200 pc`** (`6.05 h`, `0` errores) tras incorporar la auditoría externa:
- **Trampa #18 aplicada (test nulo geométrico adaptativo `200 → 3,000` sorteos):** probada sobre las **`966`** candidatas limpias de núcleo plano (**`59`** refinadas a `3,000` sorteos cuando `p_200 ≤ 0.15`; mediana `p_chance = 0.893`); **`181`** alineaciones casuales (`p_chance > 0.05`) fueron degradadas a `BLIND_FP_CHANCE_DIP_ALIGNMENT`. Se retiran las etiquetas `Oro`/`Plata` y `CONFIRMED`. Se incluye la tabla de transiciones `c015_v1_0_to_v1_1_transitions.csv` y la bandera `passes_c008_v1_0_strict_adql` (`87` disparadas, `0` limpias).
- **Resultados limpios `v1.1` (`30` estrellas):** **`0`** tránsitos/eclipsantes fuertes (`p_chance ≤ 0.02`), **`6`** candidatas (`p_chance ≤ 0.05`), y **`24`** rotadoras magnéticas candidatas (`LONO ≤ -15`, tras degradar **`5`** débiles).
- **Conciliación con `c008`/`c009`:** las `21` rotadoras marcadas previamente como `FALSE_POSITIVE_OID_BLEND_OR_FAINT_NOISE` en `c008`/`c009` (incluida **`SDSS J000555.90-100213.5`**) fallaron en `c008`/`c009` porque allí `oid_ls_period_d` no enmascaraba alias diurnos, no por mezcla ni halo.
- **Auditoría `0.92–0.96 c/d`:** tras ampliar las bandas laterales lunares a `±0.0065 c/d` (`+` y `−`), sobreviven **`0`** tránsito(s) y **`2`** rotadora(s).
