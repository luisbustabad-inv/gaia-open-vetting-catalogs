# Color #11 — Complete ZTF DR & Multi-Survey Audit of Gaia DR3 Compact Companion Candidates (`I/358/vcc`, v1.0)

**Author:** Bustabad Alonso, Luis (`ORCID: 0009-0007-7015-0353`)  
**Repository:** `gaia-open-vetting-catalogs` (`c011_gaia_compact_companions/`)  
**Input archives:** Harvard VizieR `I/358/vcc` (Gomel et al. 2023, `6,306` all-sky), Gaia DR3 via NOIRLab Astro Data Lab TAP (incl. RVS `rv_amplitude_robust`), SNAD ZTF DR (`0` target errors), DESI DR1, AllWISE, DESI Legacy Survey DR10, AAVSO VSX (`B/vsx/vsx`), GALEX AIS (`II/335/galex_ais`).

---

## English Abstract

We audit **100% of ZTF-visible** (`dec > -28°`, `13.0 <= G <= 20.5`) compact-companion ellipsoidal binary candidates from **Gaia DR3 `vari_compact_companion`** (`I/358/vcc`; **`N = 3,178`** out of `6,306` all-sky). Using unclipped dual-band ZTF DR light curves (`OK=3,050`, `EMPTY=128`, `ERROR=0`), all six anti-artifact protections from Colors #8–#10, and three physics-based ellipsoidal diagnostics (**4-harmonic Fourier decomposition**, **6-year epoch amplitude/phase stability**, and **`zg/zr` chromatic amplitude ratio**), we sort all **`3,178`** sources into 5 clean buckets:

- **`STRONG_COMPACT_COMPANION_CANDIDATE`:** **166** (`5.2%`; **`166`** with `Mratio_min >= 0.5`, **`0`** with Gaia RVS `rv_amplitude_robust`, **`157`** absent from independent VSX!)
- **`LIKELY_ECLIPSING_BINARY_EW_EA_EB`:** **1,266** (`39.8%`)
- **`LIKELY_PULSATOR_OR_SPOTTED_ROTATOR`:** **167** (`5.3%`)
- **`FALSE_POSITIVE_FLAT_BLEND_OR_ARTIFACT`:** **1,414** (`44.5%`)
- **`INSUFFICIENT_ZTF_OR_UNRESOLVED`:** **165** (`5.2%`)

Blind validation against independent AAVSO VSX contaminants (`EW/EA/EB`, pulsators, and rotators) rejected **`1308/1657 (78.94%)`** from the clean `STRONG_COMPACT_COMPANION_CANDIDATE` list!

---

## Resumen en Español

El catálogo oficial **`vari_compact_companion`** de Gaia DR3 reúne **`6,306`** candidatas a estrellas que orbitan un **objeto compacto oscuro** (enana blanca masiva, estrella de neutrones o agujero negro), detectadas por su ligera deformación elipsoidal. En la práctica está muy contaminado por binarias eclipsantes normales (`EW/EA/EB`), pulsantes (`RR/DSCT`), estrellas con manchas (`BY/RS`) y mezclas.

Aquí auditamos **el 100% de las `3,178` visibles desde ZTF** con **4 armónicos de Fourier**, **estabilidad en 6 años**, **razón cromática `zg/zr`**, **Gaia RVS** (`rv_amplitude_robust`), vecinos **`≤ 30″`**, **DESI DR1**, **AllWISE**, **LS DR10**, **GALEX** y **AAVSO VSX** — separando **`166` candidatas elipsoidales ultra-limpias** listas para espectroscopía de velocidad radial (rechazando el **`1308/1657 (78.94%)`** de los contaminantes conocidos de VSX en prueba ciega).

---

## Top 20 `STRONG_COMPACT_COMPANION_CANDIDATE` (por `Mratio_min` y `R²`)

| Gaia DR3 `source_id` | `G` | `P_orb` (d) | `Mratio_min` | `ΔRV` (km/s) | `R²` | `A1/A2` | `A4/A2` | `Ag/Ar` | VSX |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `4383313295810461184` | 17.94 | 0.25979 | 2.30 | — | 0.66 | 0.09 | 0.14 | 1.12 | Gaia DR3 4383313295810461184 |
| `4141860374856674816` | 17.76 | 0.34099 | 1.80 | — | 0.49 | 0.10 | 0.08 | 1.01 | Gaia DR3 4141860374856674816 |
| `3121590000331875456` | 17.02 | 0.39342 | 1.76 | — | 0.80 | 0.11 | 0.06 | 1.05 | Gaia DR3 3121590000331875456 |
| `4175329057832249216` | 18.31 | 1.37605 | 1.67 | — | 0.52 | 0.03 | 0.22 | 1.31 | Gaia DR3 4175329057832249216 |
| `4118098966636199040` | 17.93 | 0.60001 | 1.55 | — | 0.51 | 0.11 | 0.03 | 0.74 | Gaia DR3 4118098966636199040 |
| `4340539514648010368` | 18.39 | 0.25036 | 1.42 | — | 0.58 | 0.08 | 0.02 | 1.16 | Gaia DR3 4340539514648010368 |
| `36226365514930560` | 18.46 | 0.25583 | 1.35 | — | 0.53 | 0.09 | 0.04 | 1.11 | Gaia DR3 36226365514930560 |
| `3414667569197837952` | 18.03 | 0.27973 | 1.34 | — | 0.57 | 0.08 | 0.03 | 1.04 | Gaia DR3 3414667569197837952 |
| `4171896794843833472` | 17.45 | 0.58862 | 1.32 | — | 0.75 | 0.02 | 0.11 | 1.06 | Gaia DR3 4171896794843833472 |
| `4148982422764399104` | 17.39 | 0.97282 | 1.29 | — | 0.50 | 0.06 | 0.10 | 1.28 | Gaia DR3 4148982422764399104 |
| `4295571928665287552` | 18.50 | 0.50871 | 1.16 | — | 0.40 | 0.11 | 0.07 | 0.92 | Gaia DR3 4295571928665287552 |
| `4362138385486428416` | 18.00 | 0.27044 | 1.15 | — | 0.49 | 0.08 | 0.08 | 0.86 | Gaia DR3 4362138385486428416 |
| `2953589738911094784` | 17.88 | 0.28971 | 1.15 | — | 0.54 | 0.19 | 0.04 | 1.02 | Gaia DR3 2953589738911094784 |
| `4327339186065188736` | 17.67 | 0.34703 | 1.13 | — | 0.61 | 0.08 | 0.08 | 0.90 | Gaia DR3 4327339186065188736 |
| `240273565896628480` | 17.04 | 0.25917 | 1.12 | — | 0.84 | 0.11 | 0.05 | 0.96 | Gaia DR3 240273565896628480 |
| `4123306249273351168` | 17.12 | 0.60795 | 1.10 | — | 0.82 | 0.04 | 0.03 | 0.94 | Gaia DR3 4123306249273351168 |
| `4305376170746099584` | 16.98 | 0.40917 | 1.07 | — | 0.88 | 0.13 | 0.08 | 0.96 | Gaia DR3 4305376170746099584 |
| `4107013003158530048` | 16.39 | 0.80296 | 1.05 | — | 0.83 | 0.13 | 0.11 | 1.01 | Gaia DR3 4107013003158530048 |
| `4118299279479430400` | 17.59 | 0.31059 | 1.04 | — | 0.49 | 0.10 | 0.08 | 0.96 | Gaia DR3 4118299279479430400 |
| `4141420256666130432` | 16.85 | 1.15613 | 1.03 | — | 0.81 | 0.03 | 0.07 | 0.96 | Gaia DR3 4141420256666130432 |

---

## Figuras de verificación

- ![Clasificación en 5 cajas y VSX](../figures/fig1_compact_5bucket_breakdown.png)
- ![Espacio de Fourier, estabilidad y cromaticidad](../figures/fig2_fourier_ellipsoidal_diagnostics.png)
- ![Galería de curvas ZTF dobladas en fase](../figures/fig3_top_compact_candidates_showcase.png)
- ![CMD Gaia, RVS y conteo de trampas](../figures/fig4_cmd_rvs_and_traps.png)
