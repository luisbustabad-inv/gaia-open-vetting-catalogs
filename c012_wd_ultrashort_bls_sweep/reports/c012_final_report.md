# Color #12 — Blind Ultra-Short BLS/RFFT/LS Sweep of 0–200 pc Gaia DR3 White Dwarfs (`v1.0`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))

## Overview
- **Cached WDs searched locally (0 ZTF downloads):** **48,487** (`n_ztf >= 60`; Colors #8 + #9)
- **Eligible from Color #8 / #9:** `10,012` (`0–100 pc`) + `38,475` (`100–200 pc`)
- **Total sweep wall time:** `4.47` min on local multi-core CPU
- **Raw alerts evaluated:** `6,684`
- **New clean detections rescued from prior `QUIET` WDs:** **`733`** (`632` eclipsers/transits + `101` pulsators/ellipsoidals)
- **Clean detections absent from AAVSO VSX:** **`902`**

## Final 5-Bucket Classification
| Bucket | Count |
|---|---|
| `CONFIRMED_OR_STRONG_ULTRASHORT_ECLIPSER` | **55** |
| `CANDIDATE_SHALLOW_TRANSIT_OR_ECLIPSER` | **781** |
| `CONFIRMED_SHORT_PERIOD_PULSATOR_OR_ELLIPSOIDAL` | **111** |
| `FALSE_POSITIVE_ALIAS_BLEND_OR_SINGLE_NIGHT` | **5,737** |
| `QUIET_NO_ULTRASHORT_DETECTION` | **41,803** |

## Top 15 Clean Ultra-Short Candidates
| Gaia DR3 `source_id` | Bucket | `P_BLS` (min) | `BLS SNR` | `SDE` | `LONO SNR` | `P_LS` (min) | `VSX` |
|---|---|---|---|---|---|---|---|
| `1289860214647954816` | `CONFIRMED_OR_STRONG_ULTRASHORT_ECLIPSER` | 84.83 | 749.3 | 54.8 | 752.0 | 28.79 | NZ Boo |
| `855167540988615296` | `CONFIRMED_OR_STRONG_ULTRASHORT_ECLIPSER` | 106.43 | 518.2 | 35.1 | 499.7 | 4.64 | IY UMa |
| `5665509162794290944` | `CONFIRMED_OR_STRONG_ULTRASHORT_ECLIPSER` | 94.71 | 445.0 | 25.0 | 438.5 | 30.01 | V0745 Hya |
| `2836609093355562496` | `CANDIDATE_SHALLOW_TRANSIT_OR_ECLIPSER` | 6324.34 | 283.1 | 37.2 | 200.3 | 130.81 | Absent |
| `454808969042727168` | `CANDIDATE_SHALLOW_TRANSIT_OR_ECLIPSER` | 75.80 | 257.6 | 8.8 | 538.0 | 68.57 | PT Per |
| `2943496741862496256` | `CANDIDATE_SHALLOW_TRANSIT_OR_ECLIPSER` | 138.54 | 161.8 | 11.1 | 78.1 | 2.43 | Absent |
| `1246281350455075840` | `CONFIRMED_OR_STRONG_ULTRASHORT_ECLIPSER` | 121.73 | 156.2 | 26.3 | 147.7 | 4.22 | CSS_J141126.2+200911 |
| `2795599233783831936` | `CONFIRMED_OR_STRONG_ULTRASHORT_ECLIPSER` | 621.97 | 106.2 | 21.2 | 63.7 | 8.57 | ZTF J003855.0+203025.5 |
| `3859020040917830400` | `CONFIRMED_OR_STRONG_ULTRASHORT_ECLIPSER` | 82.09 | 100.9 | 22.8 | 94.2 | 42.25 | SDSS J103533.03+055158.4 |
| `3043990932113003648` | `CANDIDATE_SHALLOW_TRANSIT_OR_ECLIPSER` | 324.98 | 96.3 | 22.7 | 68.3 | 2.92 | MGAB-V3780 |
| `336814913062739456` | `CANDIDATE_SHALLOW_TRANSIT_OR_ECLIPSER` | 3040.36 | 95.5 | 33.1 | 60.8 | 5.99 | Absent |
| `381329740830507392` | `CONFIRMED_OR_STRONG_ULTRASHORT_ECLIPSER` | 8610.94 | 82.0 | 18.9 | 55.7 | 239.01 | Absent |
| `3070712053964938624` | `CONFIRMED_OR_STRONG_ULTRASHORT_ECLIPSER` | 174.21 | 81.9 | 18.4 | 60.6 | 306.65 | PMID-V4 |
| `442497084509645568` | `CANDIDATE_SHALLOW_TRANSIT_OR_ECLIPSER` | 1236.47 | 73.5 | 22.2 | 31.9 | 9.15 | Absent |
| `657056745624156416` | `CANDIDATE_SHALLOW_TRANSIT_OR_ECLIPSER` | 3172.12 | 71.2 | 21.6 | 46.7 | 8.17 | Gaia DR3 657056745624156416 |

## Resumen en Español
Barrido ciego **100 % local** (cero descargas nuevas de ZTF) sobre **48,487 enanas blancas a ≤ 200 pc** ya cacheadas en `c008` y `c009`, combinando tres motores homocedásticos (**RFFT armónica de 1 min + BLS ultracorta densa de 160.000 periodos + Lomb–Scargle rápida de alta frecuencia**) para derrotar la trampa de ponderación `1/magerr²` en eclipses profundos.
Se rescataron **`733` detecciones limpias** que antes figuraban como `QUIET` en `c008`/`c009`, y **`902`** detecciones limpias no aparecen en AAVSO VSX.
