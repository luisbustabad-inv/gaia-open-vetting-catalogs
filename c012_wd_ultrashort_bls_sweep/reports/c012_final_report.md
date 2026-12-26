# Color #12 — Blind Sub-Day & Ultra-Short BLS/RFFT/LS Sweep of 0–200 pc Gaia DR3 White Dwarfs (`v1.1`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))

## Overview
- **Cached WDs searched locally (0 ZTF downloads):** **48,487** (`n_ztf >= 60`; Colors #8 + #9, real Gaia DR3 `pmra, pmdec` epoch propagation for **`48,487`** sources)
- **Eligible from Color #8 / #9:** `10,012` (`0–100 pc`) + `38,475` (`100–200 pc`)
- **BLS Engine 2 grid:** `105,000` geometric periods (`45,000` in Band 2A `5–36 min` + `60,000` in Band 2B `36 min–3 h`); **Engine 1 RFFT:** 1-min harmonic-summed (`P = 5 min–5 d`); **Engine 3 LS:** `250,000` uniform frequencies (`P = 2 min–6 h`) with Baluev Look-Elsewhere `log10(FAP) < -6.0` and `+/-3.5 c/d` local refinement
- **Strict anti-artifact gates:** `P_BLS <= 1.0 d`, `n_in_eclipse >= 4` (dual-band `zg >= 1` & `zr >= 1`), `snr_lono >= 8.0` (strong) / `6.0` (cand), rational/diurnal/lunar alias mask incl. `1/6 f_sid` (`5.984 d`) and `10/3 c/d`, GAVO `<= 30"` halos (`0` self-matches), and J2000-propagated AAVSO VSX
- **Raw alerts evaluated:** `5,320` (remaining `bls_engine == NONE` after PM propagation: `0`)
- **New clean detections rescued from prior `QUIET` WDs:** **`162`** (`148` eclipsers/transits + `14` pulsators/ellipsoidals)
- **VSX provenance:** **`238`** completely absent from VSX (`NOT_IN_VSX`), **`11`** `Gaia DR3 ...` auto-copies (`VSX_GAIA_AUTO`), **`249`** absent from independent VSX classifications

## Final 5-Bucket Classification
| Bucket | Count | % |
|---|---:|---:|
| `CONFIRMED_OR_STRONG_ULTRASHORT_ECLIPSER` | **48** | 0.10% |
| `CANDIDATE_SHALLOW_TRANSIT_OR_ECLIPSER` | **201** | 0.41% |
| `CONFIRMED_SHORT_PERIOD_PULSATOR_OR_ELLIPSOIDAL` | **25** | 0.05% |
| `FALSE_POSITIVE_ALIAS_BLEND_OR_SINGLE_NIGHT` | **5,046** | 10.41% |
| `QUIET_NO_ULTRASHORT_DETECTION` | **43,167** | 89.03% |

## Positive-Control Benchmark (`7/8` recovered in clean buckets)
| Target | Gaia DR3 `source_id` | True `P` (d) | Found `P_BLS` (d) | Agree? | `n_in` | Nights | `BLS SNR` | `LONO` | Final Bucket |
|---|---|---:|---:|---|---:|---:|---:|---:|---|
| WD 1856+534 b | `2146576589564898688` | 1.407941 | 0.077802 | No | 50 | 4 | 5.3 | 4.4 | `QUIET_NO_ULTRASHORT_DETECTION` |
| CSS J1411+2009 | `1246281350455075840` | 0.084533 | 0.084533 | Yes | 14 | 14 | 156.2 | 147.7 | `CONFIRMED_OR_STRONG_ULTRASHORT_ECLIPSER` |
| ZTF J0038+2030 | `2795599233783831936` | 0.431921 | 0.431921 | Yes | 5 | 5 | 106.2 | 63.6 | `CONFIRMED_OR_STRONG_ULTRASHORT_ECLIPSER` |
| MGAB-V3445 | `1971700360386980864` | 0.071636 | 0.071591 | Yes | 11 | 9 | 29.0 | 21.9 | `CONFIRMED_OR_STRONG_ULTRASHORT_ECLIPSER` |
| MGAB-V1142 | `2154363086096593536` | 0.573300 | 0.573280 | Yes | 10 | 7 | 53.1 | 36.3 | `CONFIRMED_OR_STRONG_ULTRASHORT_ECLIPSER` |
| MGAB-V3780 | `3043990932113003648` | 0.112800 | 0.338521 | No | 4 | 2 | 84.9 | 46.0 | `CANDIDATE_SHALLOW_TRANSIT_OR_ECLIPSER` |
| IY UMa | `855167540988615296` | 0.073900 | 0.073909 | Yes | 81 | 54 | 518.2 | 499.7 | `CONFIRMED_OR_STRONG_ULTRASHORT_ECLIPSER` |
| NZ Boo | `1289860214647954816` | 0.058900 | 0.058909 | Yes | 140 | 113 | 749.3 | 752.0 | `CONFIRMED_OR_STRONG_ULTRASHORT_ECLIPSER` |

> **Note on `WD 1856+534 b`:** `P = 1.40794 d` and tiny duty cycle `q = 0.004` fall outside the `<= 1.0 d` sub-day eclipse/transit regime targeted by `c012` (Engine 2 stops at `3 h` and Engine 1 `H <= 16` dilutes `q = 0.004`).

## v1.1 Selection Provenance, Known Borderline Cases & Timing Notes
- **Exact `c008` ADQL provenance (`passes_c008_v1_0_strict_adql`):** **`265`** of the `10,012` rows inherited from Color #8 (`c008_100pc`) fail the strict pre-`e07913e` `c008` ADQL cut (`M_G > 3.5 * (BP-RP) + 9.0` and `plx - 3*plx_err >= 10.0 mas`), documented in `data/processed/c012_selection_provenance.json` and flagged per row in `c012_parent_index.csv`, `c012_full_48k_metrics.csv`, and `c012_candidates_master.csv` (without altering blind detections).
- **`ZTFJ0301+5739` (`461065632581058816`):** Recovered at exact period `P_BLS = 0.0627085 d` with huge `BLS SNR = 82.12`, `LONO = 83.68`, but missed solely by the `BLS SDE >= 8.5` gate (`bls_sde = 7.315 < 8.5`).
- **`SDSS J142430.40+440559.2` (`1492836834300292992`):** Watch for potential `2×` orbital-period degeneracy in double-wave / ellipsoidal interpretation (follow-up spectroscopy / secondary-minimum check recommended).
- **`WDJ084055.72+130329.58`:** Borderline half-series watch; confirm coherence with extended baseline before claiming a permanent ephemeris.
- **Timing provenance (Trap #21):** `step6_vsx_6wds_dossier.py` fetches official full-precision **IRSA ZTF DR** light curves (`mjd` = Palomar topocentric `MJD_UTC`), **not** SNAD `HMJD_UTC`, so its published `BJD_TDB` ephemerides are unaffected by Trap #21.

## Top 15 Clean Sub-Day Eclipsers / Transits (`P <= 1.0 d`, `n_in >= 4`, Dual-Band)
| Gaia DR3 `source_id` | Bucket | `P_BLS` (min) | `n_in` | Nights | `BLS SNR` | `SDE` | `LONO` | `VSX` |
|---|---|---:|---:|---:|---:|---:|---:|---|
| `1289860214647954816` | `CONFIRMED_OR_STRONG_ULTRASHORT_ECLIPSER` | 84.83 | 140 | 113 | 749.3 | 54.8 | 752.0 | NZ Boo |
| `855167540988615296` | `CONFIRMED_OR_STRONG_ULTRASHORT_ECLIPSER` | 106.43 | 81 | 54 | 518.2 | 35.1 | 499.7 | IY UMa |
| `5665509162794290944` | `CONFIRMED_OR_STRONG_ULTRASHORT_ECLIPSER` | 94.71 | 43 | 34 | 445.0 | 25.0 | 438.5 | V0745 Hya |
| `454808969042727168` | `CANDIDATE_SHALLOW_TRANSIT_OR_ECLIPSER` | 75.80 | 329 | 156 | 257.6 | 8.8 | 538.0 | PT Per |
| `2943496741862496256` | `CANDIDATE_SHALLOW_TRANSIT_OR_ECLIPSER` | 155.54 | 4 | 2 | 161.8 | 11.1 | 45.2 | Absent |
| `1246281350455075840` | `CONFIRMED_OR_STRONG_ULTRASHORT_ECLIPSER` | 121.73 | 14 | 14 | 156.2 | 26.3 | 147.7 | CSS_J141126.2+200911 |
| `2795599233783831936` | `CONFIRMED_OR_STRONG_ULTRASHORT_ECLIPSER` | 621.97 | 5 | 5 | 106.2 | 21.2 | 63.7 | ZTF J003855.0+203025.5 |
| `3859020040917830400` | `CONFIRMED_OR_STRONG_ULTRASHORT_ECLIPSER` | 82.09 | 13 | 13 | 100.9 | 22.8 | 94.2 | SDSS J103533.03+055158.4 |
| `3043990932113003648` | `CANDIDATE_SHALLOW_TRANSIT_OR_ECLIPSER` | 487.47 | 4 | 2 | 84.9 | 19.6 | 46.0 | MGAB-V3780 |
| `3070712053964938624` | `CONFIRMED_OR_STRONG_ULTRASHORT_ECLIPSER` | 174.21 | 12 | 9 | 81.9 | 18.4 | 60.6 | PMID-V4 |
| `1030279027003254784` | `CANDIDATE_SHALLOW_TRANSIT_OR_ECLIPSER` | 30.00 | 273 | 119 | 68.1 | 10.3 | 59.4 | SW UMa |
| `1545714066473060224` | `CONFIRMED_OR_STRONG_ULTRASHORT_ECLIPSER` | 381.18 | 5 | 3 | 60.0 | 15.3 | 32.5 | Absent |
| `381329740830507392` | `CONFIRMED_OR_STRONG_ULTRASHORT_ECLIPSER` | 169.67 | 23 | 5 | 55.4 | 11.7 | 39.2 | Absent |
| `722446385752579840` | `CANDIDATE_SHALLOW_TRANSIT_OR_ECLIPSER` | 203.98 | 226 | 117 | 55.3 | 30.5 | 63.2 | GH Leo |
| `2488974302977323008` | `CANDIDATE_SHALLOW_TRANSIT_OR_ECLIPSER` | 29.39 | 188 | 99 | 55.1 | 12.8 | 68.0 | ASASSN-14dx |

## All Ironclad Short-Period Pulsators / Magnetic Rotators (`N = 25`, Baluev `log10(FAP) < -6.0`)
| Gaia DR3 `source_id` | `P_LS` (min) | `pow` | `log10(FAP)` | `amp_pp` | `G` | `BP-RP` | `d` (pc) | `VSX` |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `2843374388402149632` | 212.989 | 0.501 | -434.8 | 0.091 | 13.46 | +0.61 | 50.1 | MS Peg |
| `2116343627572365440` | 34.027 | 0.433 | -326.8 | 0.044 | 16.84 | -0.49 | 113.2 | MGAB-V3414 |
| `504240778439455872` | 43.408 | 0.679 | -272.0 | 0.113 | 16.51 | +0.11 | 60.7 | Gaia DR3 504240778439455872 |
| `4479342339285057408` | 2.939 | 0.519 | -266.6 | 0.084 | 17.01 | -0.40 | 75.6 | Absent |
| `2375576682347401216` | 36.315 | 0.460 | -211.3 | 0.062 | 16.89 | +0.31 | 52.7 | Gaia DR3 2375576682347401216 |
| `1492836834300292992` | 80.931 | 0.194 | -197.3 | 0.032 | 17.32 | +0.51 | 60.8 | Absent |
| `6844375121726139520` | 10.629 | 0.700 | -188.3 | 0.086 | 16.41 | +0.38 | 36.7 | Gaia DR3 6844375121726139520 |
| `2377863773908424448` | 65.802 | 0.655 | -152.1 | 0.071 | 14.53 | -0.27 | 31.1 | BV Cet |
| `2951380789991336192` | 267.778 | 0.609 | -117.2 | 0.092 | 16.50 | +0.37 | 43.9 | Gaia DR3 2951380789991336192 |
| `3348649970487797504` | 5.212 | 0.223 | -117.2 | 0.047 | 17.71 | +0.01 | 150.2 | Absent |
| `3161618477052648192` | 28.893 | 0.398 | -114.9 | 0.055 | 17.40 | +0.42 | 58.8 | Gaia DR3 3161618477052648192 |
| `551153263105246208` | 151.871 | 0.349 | -109.7 | 0.038 | 15.81 | +0.30 | 35.0 | NGCA-V30 |
| `611401999180118528` | 276.465 | 0.327 | -108.9 | 0.035 | 15.60 | -0.21 | 72.1 | Absent |
| `2845218578639288576` | 8.647 | 0.278 | -95.9 | 0.039 | 17.29 | +0.51 | 42.9 | Absent |
| `3446909137068558464` | 4.529 | 0.284 | -93.2 | 0.033 | 15.58 | +0.00 | 57.1 | V0361 Aur |
| `633911196927706880` | 63.058 | 0.411 | -91.7 | 0.041 | 16.53 | +0.42 | 36.5 | Absent |
| `1094919590481107968` | 81.968 | 0.289 | -87.8 | 0.033 | 16.72 | +0.48 | 41.2 | Absent |
| `2533306985471073920` | 54.687 | 0.391 | -77.1 | 0.051 | 16.69 | -0.50 | 100.2 | Absent |
| `4438422055545153536` | 5.017 | 0.274 | -71.0 | 0.064 | 17.96 | +0.05 | 163.1 | Absent |
| `2170187399180847872` | 166.287 | 0.125 | -46.8 | 0.034 | 17.75 | -0.00 | 96.9 | MGAB-V3435 |
| `603077562286554368` | 8.413 | 0.160 | -38.9 | 0.041 | 17.19 | +0.03 | 121.9 | Absent |
| `5167109509814546688` | 78.184 | 0.164 | -27.0 | 0.041 | 17.48 | +0.21 | 77.8 | Absent |
| `3236259854698180480` | 199.628 | 0.158 | -26.9 | 0.037 | 17.48 | +0.17 | 81.2 | Gaia DR3 3236259854698180480 |
| `3619959893479408512` | 4.415 | 0.198 | -18.6 | 0.339 | 19.78 | +1.05 | 116.4 | Absent |
| `3494580937593244672` | 4.969 | 0.218 | -14.8 | 0.032 | 16.01 | +0.01 | 68.9 | Gaia DR3 3494580937593244672 |

## Resumen en Español
Barrido ciego **100 % local** (cero descargas nuevas de ZTF) sobre **48,487 enanas blancas a ≤ 200 pc** ya cacheadas en `c008` y `c009`, con propagación real de movimiento propio (`pmra, pmdec`) desde `J2016.0` a cada época ZTF y a `J2000.0` para VSX.
Combina tres motores homocedásticos (**RFFT armónica de 1 min + BLS ultracorta densa de 105.000 periodos + Lomb–Scargle rápida de 250.000 frecuencias con refinamiento local y corte de Baluev `log10(FAP) < -6`**), exigiendo `P <= 1.0 d` y `n_in_eclipse >= 4` en dos bandas para eclipsantes/tránsitos.
Se rescataron **`162` detecciones limpias** que antes figuraban como `QUIET` en `c008`/`c009`; **`249`** carecen de clasificación independiente en AAVSO VSX (`238` ausentes por completo y `11` autocopias `Gaia DR3 ...`).
