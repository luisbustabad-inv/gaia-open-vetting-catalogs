# Color #11 — Complete ZTF DR & Multi-Survey Audit of Gaia DR3 Compact Companion Candidates (`I/358/vcc`, v1.1)

**Author:** Bustabad Alonso, Luis (`ORCID: 0009-0007-7015-0353`)  
**Repository:** `gaia-open-vetting-catalogs` (`c011_gaia_compact_companions/`)  
**Active archives used:** Harvard VizieR `I/358/vcc` (Gomel et al. 2023, `6,306` all-sky), Gaia DR3 (`I/355/gaiadr3`, `3,198` matched + GAVO `gaia.dr3lite` `<= 30"` halos), SNAD ZTF DR (`0` target errors), AllWISE (`II/328/allwise`, `1,309`), GALEX AIS (`II/335/galex_ais`, `30`), AAVSO VSX (`B/vsx/vsx`).

> **Layer availability note:** Gaia DR3 `rv_amplitude_robust` is `0/3,178` because ESA publishes it only for `G_RVS <= 12.0` (brighter than the ZTF-visible `13.0 <= G <= 20.5` sample; `radial_velocity` exists for `2` source(s)). Optional NOIRLab Astro Data Lab TAP layers (`DESI DR1`: `0/3,178`, `LS DR10`: `0/3,178`) were unavailable during `v1.0` ingestion (`noirlab_available: false`) and remain `NaN` in `c011_master.csv`.

---

## English Abstract

We audit **100% of ZTF-visible** (`dec > -28°`, `13.0 <= G <= 20.5`) compact-companion ellipsoidal binary candidates from **Gaia DR3 `vari_compact_companion`** (`I/358/vcc`; **`N = 3,178`** out of `6,306` all-sky). Using unclipped dual-band ZTF DR light curves (`OK=3,178`, `EMPTY=0`, `ERROR=0`), all six anti-artifact protections from Colors #8–#10 (plus diurnal/rational alias masking catching `301` aliases incl. `10/3 c/d`), and three physics-based ellipsoidal diagnostics (**4-harmonic Fourier decomposition** with active `DOUBLE_2X` period-doubling recovery, **6-year epoch amplitude/phase stability**, and **`zg/zr` chromatic amplitude ratio**), we sort all **`3,178`** sources into 5 clean buckets:

- **`STRONG_COMPACT_COMPANION_CANDIDATE`:** **177** (`5.6%`; **`177`** with `Mratio_min >= 0.5`, **`168`** absent from independent VSX: `167` `Gaia DR3 ...` auto-copies + `1` not in VSX)
- **`LIKELY_ECLIPSING_BINARY_EW_EA_EB`:** **1,144** (`36.0%`)
- **`LIKELY_PULSATOR_OR_SPOTTED_ROTATOR`:** **141** (`4.4%`)
- **`FALSE_POSITIVE_FLAT_BLEND_OR_ARTIFACT`:** **1,583** (`49.8%`)
- **`INSUFFICIENT_ZTF_OR_UNRESOLVED`:** **133** (`4.2%`)

Blind validation against independent AAVSO VSX contaminants (`EW/EA/EB`, pulsators, and rotators) rejected **`1330/1657 (80.27%)`** from the clean `STRONG_COMPACT_COMPANION_CANDIDATE` list.

### Physical Degeneracy Caveat (Photometry vs. RV Spectroscopy)
In the blind VSX confusion matrix, **`304`** independent `EW/EA/EB` binaries still pass the pure-Fourier `CLEAN_ELLIPSOIDAL` filter because **low-inclination contact binaries (`EW`)** produce smooth, nearly sinusoidal, achromatic double-humped light curves indistinguishable from tidal ellipsoidal binaries from photometry alone. Therefore, `STRONG_COMPACT_COMPANION_CANDIDATE` should be treated as a **clean photometric shortlist for radial-velocity (RV) spectroscopic follow-up**, not proof of a dark compact object.

### Post-Blind External RV Benchmark: Nagarajan et al. (2023, `arXiv:2304.07324v3`)
Cross-matching the 14 spectroscopic RV follow-up targets from Nagarajan et al. (2023) **post-blind** (zero label leakage into `blind_bucket` or `final_bucket`; raw table bundled in `data/raw/nagarajan2023_rv_14.csv`):
- **Diverted from Bucket 1 before RV follow-up:** **`13/14`** (`7` `LIKELY_ECLIPSING_BINARY_EW_EA_EB` + `6` `FALSE_POSITIVE_FLAT_BLEND_OR_ARTIFACT`).
- **Sole Bucket-1 survivor:** `4305376170746099584` (`P_orb = 0.409171 d`, `K ~ 17±9 km/s`, `ORDINARY_BINARY_LOW_K_CONTAMINANT_CONTROL`), illustrating why RV spectroscopy remains mandatory even after clean photometric filtering.
- **Notable unlisted `NOT_IN_VSX` candidate:** `2058218735682780800` (`P_orb = 0.432282 d`, `G = 17.73`, `Mratio_min = 0.78`, `R² = 0.49`, `STRONG_COMPACT_COMPANION_CANDIDATE`).

### Timing Provenance Note (Trap #21)
Raw ZTF DR light curves are fetched via SNAD API (`"mjd"` = mid-exposure `HMJD_UTC`, not Palomar topocentric `MJD_UTC`). Color #11 does **not** publish `BJD_TDB` eclipse ephemerides; its 4-harmonic Fourier fitting and 6-year phase-stability diagnostics are relative to `P_orb` (`<= 0.0057 d` annual Roemer modulation is negligible compared to orbital stability gates).

---

## Resumen en Español

El catálogo oficial **`vari_compact_companion`** de Gaia DR3 reúne **`6,306`** candidatas a estrellas que orbitan un **objeto compacto oscuro** (enana blanca masiva, estrella de neutrones o agujero negro), detectadas por su ligera deformación elipsoidal. En la práctica está muy contaminado por binarias eclipsantes normales (`EW/EA/EB`), pulsantes (`RR/DSCT`), estrellas con manchas (`BY/RS`) y mezclas.

Aquí auditamos **el 100% de las `3,178` visibles desde ZTF** con **4 armónicos de Fourier**, **estabilidad en 6 años**, **razón cromática `zg/zr`**, **máscara de alias diurnos/racionales** (incl. `10/3 c/d`), vecinos **`≤ 30″`**, **AllWISE**, **GALEX AIS** y **AAVSO VSX** — separando **`177` candidatas elipsoidales limpias** listas para seguimiento de velocidad radial (rechazando el **`1330/1657 (80.27%)`** de los contaminantes conocidos de VSX en prueba ciega).

*Nota de transparencia (`v1.1`):* `rv_amplitude_robust` de Gaia DR3 es `0/3,178` porque solo se publica para estrellas más brillantes (`G_RVS <= 12.0`); las capas opcionales de NOIRLab TAP (`DESI DR1`, `LS DR10`) no estuvieron accesibles durante la ingesta (`noirlab_available: false`) y quedan como `NaN`. Asimismo, **`304`** binarias `EW/EA/EB` de baja inclinación pasan el filtro puramente fotométrico por degeneración física. En el benchmark externo post-ciego de **Nagarajan et al. (2023, `arXiv:2304.07324v3`)**, **`13/14`** objetivos ordinarios se desviaron antes de la espectroscopía RV (solo sobrevive ``4305376170746099584``, de baja amplitud `K ~ 17±9 km/s`), y se destaca la candidata no listada `2058218735682780800` (`P = 0.432282 d`, `NOT_IN_VSX`).

---

## Top 20 `STRONG_COMPACT_COMPANION_CANDIDATE` (por `Mratio_min` y `R²`)

| Gaia DR3 `source_id` | `G` | `P_orb` (d) | `Mratio_min` | `R²` | `A1/A2` | `A4/A2` | `Ag/Ar` | VSX |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `4383313295810461184` | 17.94 | 0.25979 | 2.30 | 0.66 | 0.09 | 0.14 | 1.12 | Gaia DR3 4383313295810461184 |
| `4141860374856674816` | 17.76 | 0.34099 | 1.80 | 0.49 | 0.10 | 0.08 | 1.01 | Gaia DR3 4141860374856674816 |
| `3121590000331875456` | 17.02 | 0.39342 | 1.76 | 0.80 | 0.11 | 0.06 | 1.05 | Gaia DR3 3121590000331875456 |
| `4175329057832249216` | 18.31 | 1.37605 | 1.67 | 0.52 | 0.03 | 0.22 | 1.31 | Gaia DR3 4175329057832249216 |
| `4114627185522755328` | 18.61 | 0.36082 | 1.38 | 0.48 | 0.20 | 0.08 | 1.13 | Gaia DR3 4114627185522755328 |
| `36226365514930560` | 18.46 | 0.25583 | 1.35 | 0.53 | 0.09 | 0.04 | 1.11 | Gaia DR3 36226365514930560 |
| `3414667569197837952` | 18.03 | 0.27973 | 1.34 | 0.57 | 0.08 | 0.03 | 1.04 | Gaia DR3 3414667569197837952 |
| `4171896794843833472` | 17.45 | 0.58862 | 1.32 | 0.75 | 0.02 | 0.11 | 1.06 | Gaia DR3 4171896794843833472 |
| `4148982422764399104` | 17.39 | 0.97282 | 1.29 | 0.50 | 0.06 | 0.10 | 1.28 | Gaia DR3 4148982422764399104 |
| `4295571928665287552` | 18.50 | 0.50871 | 1.16 | 0.40 | 0.11 | 0.07 | 0.92 | Gaia DR3 4295571928665287552 |
| `4362138385486428416` | 18.00 | 0.27044 | 1.15 | 0.49 | 0.08 | 0.08 | 0.86 | Gaia DR3 4362138385486428416 |
| `2953589738911094784` | 17.88 | 0.28971 | 1.15 | 0.54 | 0.19 | 0.04 | 1.02 | Gaia DR3 2953589738911094784 |
| `4327339186065188736` | 17.67 | 0.34703 | 1.13 | 0.61 | 0.08 | 0.08 | 0.90 | Gaia DR3 4327339186065188736 |
| `240273565896628480` | 17.04 | 0.25917 | 1.12 | 0.84 | 0.11 | 0.05 | 0.96 | Gaia DR3 240273565896628480 |
| `4122106750811628160` | 18.30 | 0.54714 | 1.12 | 0.61 | 0.08 | 0.07 | 1.01 | Gaia DR3 4122106750811628160 |
| `4123306249273351168` | 17.12 | 0.60795 | 1.10 | 0.82 | 0.04 | 0.03 | 0.94 | Gaia DR3 4123306249273351168 |
| `173629657874757632` | 17.30 | 0.61255 | 1.10 | 0.80 | 0.19 | 0.10 | 1.16 | Gaia DR3 173629657874757632 |
| `4305376170746099584` | 16.98 | 0.40917 | 1.07 | 0.88 | 0.13 | 0.08 | 0.96 | Gaia DR3 4305376170746099584 |
| `4118299279479430400` | 17.59 | 0.31059 | 1.04 | 0.49 | 0.10 | 0.08 | 0.96 | Gaia DR3 4118299279479430400 |
| `4141420256666130432` | 16.85 | 1.15613 | 1.03 | 0.81 | 0.03 | 0.07 | 0.96 | Gaia DR3 4141420256666130432 |

---

## Figuras de verificación

- ![Clasificación en 5 cajas y VSX](../figures/fig1_compact_5bucket_breakdown.png)
- ![Espacio de Fourier, estabilidad y cromaticidad](../figures/fig2_fourier_ellipsoidal_diagnostics.png)
- ![Galería de curvas ZTF dobladas en fase](../figures/fig3_top_compact_candidates_showcase.png)
- ![CMD Gaia y conteo de trampas](../figures/fig4_cmd_rvs_and_traps.png)
