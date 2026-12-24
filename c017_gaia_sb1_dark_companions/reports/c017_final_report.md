# Color #17 — Multi-Survey & ZTF DR Audit of High-`f(M)` Gaia DR3 `SB1`/`SB1C` Orbits (`v1.0`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))

## Overview
- **Complete ZTF-visible high-mass-function sample (`I/357/tbosb1` + `tbosb1c`, `dec > -28°`, `f(M) ≥ 0.15 M☉`):** **`7,458`** unique Gaia DR3 spectroscopic orbits.
- **Coverage:** `7,458/7,458` exact Gaia DR3 astrometry (`<=30"` GAVO neighbors: `413` blends/halos, `195` physical wide companions, `0` self-matches); `7,458/7,458` exact **ESA Gaia DR3 `gaiadr3.astrophysical_parameters` + Harvard VizieR `I/355/paramp`** FLAME/GSP-Phot matches; **`7,458`** cached ZTF DR files (`5,354` non-empty curves, `5,269` with `≥ 30` epochs, `5,225` bright `G < 12.6` saturated; **`0`** download errors); `7,458/7,458` J2000 AAVSO VSX (`369` `VSX_GAIA_AUTO` auto-copies excluded from ground truth).
- **Key result:** **`33`** dormant compact-remnant (`BH / NS / massive WD`) candidates (**`25`** absent from independent VSX; **`18`** strictly rule out a single main-sequence companion with `L₂,MS/L₁ ≥ 1.25` and `M₂,min(-1σ) > 1.05 M₁`; tiers: `17` detached `BH/NS`, `9` detached massive-`WD/NS` with MS host, `7` ellipsoidal compact-remnant candidates).
- **LB-1 / HR 6819 luminous-giant glare veto (`L₂,MS / L₁ < 0.50`):** **`105`** massive luminous giants/supergiants were demoted from Bucket 1 to Bucket 2 (`BLIND_LUMINOUS_GIANT_CAN_HIDE_MS_COMPANION`) because a normal B/A-type main-sequence star of mass `M₂,min` would be fainter than `0.50 × L₁` and easily hidden in Gaia RVS glare.
- **Trap #16 catches (RVS/ZTF mimics & triples):** **`0`** Cepheid/pulsator RV-orbit mimics, **`12`** Gaia-vs-ZTF period aliases, **`114`** hierarchical triples (incompatible ZTF period), and **`4`** unresolved high-`RUWE` astrometric triples.

## Final 5-Bucket Classification (`N = 7,458`)
| Bucket | Count | % |
|---|---:|---:|
| `DORMANT_COMPACT_REMNANT_BH_NS_WD_CANDIDATE` | **33** | 0.44% |
| `ECLIPSING_OR_LUMINOUS_HIGH_FM_BINARY` | **1,319** | 17.69% |
| `HIERARCHICAL_TRIPLE_OR_PULSATOR_SB1_MIMIC` | **118** | 1.58% |
| `SPURIOUS_SB1_ORBIT_ALIAS_OR_HALO_BLEND` | **1,631** | 21.87% |
| `LOW_ZTF_COVERAGE_OR_SATURATED_BRIGHT_SB1` | **4,357** | 58.42% |

## Blind Independent AAVSO VSX Benchmark (`CLEAN`, `G ≥ 12.6`, `n_ztf ≥ 30`)
- **Independent VSX detached `EA` eclipsers excluded from dark-remnant bucket:** **`18/19`** (the sole residual is `TIC 193822785` / `1349910664971031680`, a hierarchical triple with an inner `0.967 d` shallow TESS eclipse inside a `547.9 d` outer Gaia SB1 orbit).
- **Independent VSX `EA/EB/EW/E` eclipsers excluded from dark-remnant bucket:** **`28/32`** (**`16/32`** directly caught as eclipsers/triples/aliases). The three `EB`/`EB:` entries remaining in Tier 1C (`2929565719083290240`, `2023931599435158144`, `505438245385791744`) display locked double-wave ZTF modulation (`forced_amp2 = 0.056–0.084 mag`) at `P_VSX ≈ P_Gaia`, reflecting the classic `EB` vs. `ELL` classification degeneracy in automated surveys.
- **Independent VSX Cepheid/RR/DSCT pulsators excluded from dark-remnant bucket:** **`1/1`** (**`1/1`** directly flagged as pulsator mimics/triples).

## Honest Literature Cross-Check (Web Audit; SIMBAD Currently Unavailable)
- **Active `OSU_BHBinaries` high-resolution BH follow-up targets recovered blindly:** `527155253604491392` (`P = 149.16 d`, `f(M) = 3.13 M☉`, `M₂,min = 8.46 M☉`, `L₂,MS/L₁ = 1.41×`) and `461251282546634496` (`P = 457.30 d`, `f(M) = 1.79 M☉`, `M₂,min = 5.98 M☉`, `L₂,MS/L₁ = 0.61×`).
- **Known follow-up targets demonstrating why high-resolution RV spectra remain essential even at `L₂,MS/L₁ >> 1`:** `4341334461557059328` (PEPSI/MagE follow-up classified it as an SB2 despite `L₂,MS/L₁ = 60.5×`), `1010268155897156864` (`TIC 21502513` / G1010, confirmed compact hierarchical triple), `1919455592216723072` (SB2 in Gaia compact-object follow-up), `3331748140308820352` (`ASASSN-V J062052.69+121507.8`, compact-object/mass-transfer follow-up candidate), `1342147666203453312` (`TOI-2121`, TESS follow-up study), and `440218930776209664` (LAMOST OBA emission-line SB1).
- **Priority unlisted spectroscopic "tap-in" targets (zero prior web/VSX entries at time of audit):** `2208323856913151360` (detached giant, `P = 84.99 d`, `f(M) = 2.34 M☉`, `M₂,min = 3.97 M☉`, `L₂,MS/L₁ = 6.26×` — note `GIANT_CANONICAL_1P2` pending extinction/`log g` confirmation), FLAME-vetted MS-host massive-WD/NS candidates `3023937527944768128` (`P = 637.03 d`, `f(M) = 0.52 M☉`, `M₁ = 0.84 M☉`, `M₂,min = 1.36 M☉`, `L₂,MS/L₁ = 4.82×`) and `2087564116881310720` (`P = 189.64 d`, `f(M) = 0.39 M☉`, `M₁ = 0.91 M☉`, `M₂,min = 1.21 M☉`, `L₂,MS/L₁ = 1.58×`), and ellipsoidal `2197954362764248192` (`P = 17.51 d`, `f(M) = 1.47 M☉`, `M₂,min = 2.92 M☉`, `L₂,MS/L₁ = 2.12×`, `GIANT_CANONICAL_1P2`).

## Top Unlisted Dormant Compact-Remnant Candidates (Absent from Indep. VSX)
| Gaia DR3 `source_id` | Tier | Evol. | `G` | `P` (d) | `e` | `f(M)` | `M₁` | `M₂,min` (`-1σ`) | `R/R_L` |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| `461251282546634496` | `DORMANT_BH_OR_NS_DETACHED` | Giant | 12.90 | 457.30 | 0.01 | 1.79 | 4.96 | 5.98 (5.86) | 0.12 |
| `2208323856913151360` | `DORMANT_BH_OR_NS_DETACHED` | Giant | 12.97 | 84.99 | 0.06 | 2.34 | 1.20 | 3.97 (3.67) | 0.21 |
| `2930580813137515520` | `DORMANT_BH_OR_NS_DETACHED` | Giant | 13.16 | 218.29 | 0.06 | 1.04 | 3.56 | 3.86 (3.57) | 0.12 |
| `491004857467631104` | `DORMANT_BH_OR_NS_DETACHED` | Giant | 13.08 | 442.39 | 0.37 | 0.79 | 2.83 | 3.00 (2.92) | 0.06 |
| `4319804924384977792` | `DORMANT_BH_OR_NS_DETACHED` | Giant | 13.66 | 260.18 | 0.04 | 0.67 | 3.20 | 2.92 (2.79) | 0.10 |
| `1985128253516000640` | `DORMANT_BH_OR_NS_DETACHED` | Giant | 12.73 | 994.72 | 0.06 | 0.74 | 3.10 | 3.04 (2.78) | 0.05 |
| `3314905481891113088` | `DORMANT_BH_OR_NS_DETACHED` | Giant | 12.90 | 74.20 | 0.40 | 1.11 | 2.55 | 3.39 (2.77) | 0.25 |
| `2027584142692981504` | `DORMANT_BH_OR_NS_DETACHED` | Giant | 13.34 | 555.78 | 0.02 | 1.39 | 1.20 | 2.82 (2.64) | 0.06 |
| `1964376169830682368` | `DORMANT_BH_OR_NS_DETACHED` | Giant | 12.64 | 358.83 | 0.07 | 0.74 | 2.50 | 2.72 (2.63) | 0.06 |
| `3047786003881272448` | `DORMANT_BH_OR_NS_DETACHED` | Giant | 12.75 | 39.79 | 0.24 | 0.73 | 2.70 | 2.81 (2.57) | 0.36 |
| `2177858451302872448` | `DORMANT_BH_OR_NS_DETACHED` | Giant | 12.99 | 864.59 | 0.17 | 0.76 | 2.50 | 2.75 (2.53) | 0.04 |
| `1215146475395228160` | `DORMANT_BH_OR_NS_DETACHED` | Giant | 12.63 | 767.94 | 0.10 | 0.63 | 2.70 | 2.62 (2.46) | 0.05 |
| `4321282977255958912` | `DORMANT_BH_OR_NS_DETACHED` | Giant | 13.37 | 209.31 | 0.06 | 1.04 | 1.20 | 2.37 (2.29) | 0.12 |
| `1935616523359926272` | `DORMANT_BH_OR_NS_DETACHED` | Giant | 12.69 | 709.83 | 0.20 | 0.50 | 2.70 | 2.32 (2.23) | 0.05 |
| `4341334461557059328` | `DORMANT_BH_OR_NS_DETACHED` | MS/TO | 13.51 | 353.71 | 0.38 | 1.09 | 0.61 | 1.90 (1.71) | 0.01 |
| `440218930776209664` | `ELLIPSOIDAL_COMPACT_REMNANT` | Giant | 13.04 | 47.54 | 0.18 | 2.27 | 4.01 | 6.19 (5.79) | 0.20 |
| `2197954362764248192` | `ELLIPSOIDAL_COMPACT_REMNANT` | Giant | 12.69 | 17.51 | 0.04 | 1.47 | 1.20 | 2.92 (2.64) | 0.60 |
| `1010268155897156864` | `DORMANT_MASSIVE_WD_OR_NS_MS_HOST` | MS/TO | 12.67 | 284.15 | 0.28 | 0.49 | 1.05 | 1.45 (1.29) | 0.02 |
| `1957170078000152064` | `DORMANT_MASSIVE_WD_OR_NS_MS_HOST` | MS/TO | 12.72 | 10.67 | 0.02 | 0.47 | 0.84 | 1.27 (1.26) | 0.09 |
| `1919455592216723072` | `DORMANT_MASSIVE_WD_OR_NS_MS_HOST` | MS/TO | 12.61 | 114.58 | 0.11 | 0.44 | 0.94 | 1.31 (1.19) | 0.03 |
| `3023937527944768128` | `DORMANT_MASSIVE_WD_OR_NS_MS_HOST` | MS/TO | 12.87 | 637.03 | 0.21 | 0.52 | 0.84 | 1.36 (1.17) | 0.01 |
| `2087564116881310720` | `DORMANT_MASSIVE_WD_OR_NS_MS_HOST` | MS/TO | 12.62 | 189.64 | 0.38 | 0.39 | 0.91 | 1.21 (1.06) | 0.03 |
| `668547707285277440` | `DORMANT_MASSIVE_WD_OR_NS_MS_HOST` | MS/TO | 13.01 | 10.30 | 0.02 | 0.40 | 0.66 | 1.06 (1.03) | 0.09 |
| `5742769435400278528` | `DORMANT_MASSIVE_WD_OR_NS_MS_HOST` | MS/TO | 12.94 | 5.59 | 0.17 | 0.35 | 0.82 | 1.08 (0.98) | 0.21 |
| `1342147666203453312` | `DORMANT_MASSIVE_WD_OR_NS_MS_HOST` | MS/TO | 12.72 | 246.31 | 0.33 | 0.32 | 0.71 | 0.97 (0.87) | 0.02 |

## Figures
- [fig1_sb1_5bucket_and_rvs_traps.png](../figures/fig1_sb1_5bucket_and_rvs_traps.png)
- [fig2_mass_function_vs_m2min_and_cmd.png](../figures/fig2_mass_function_vs_m2min_and_cmd.png)
- [fig3_top_dark_remnants_and_eclipsing_triples.png](../figures/fig3_top_dark_remnants_and_eclipsing_triples.png)
- [fig4_eccentricity_period_and_vsx_benchmark.png](../figures/fig4_eccentricity_period_and_vsx_benchmark.png)

## Resumen en Español
Auditoría completa de las **`7,458` binarias espectroscópicas `SB1/SB1C` de Gaia DR3** con alta función de masas (`f(M) ≥ 0.15 M☉`, `dec > -28°`) en **ZTF DR** (`7,458` archivos cacheados, `5,354` curvas no vacías, `0` errores), **Gaia DR3 `≤30"`** (`413` mezclas/halos, `0` auto-emparejamientos), **ESA Gaia DR3 `astrophysical_parameters` + Harvard VizieR `I/355/paramp`** (`7,458` cruces exactos) y **AAVSO VSX** (propagado a `J2000`, excluyendo autocopias `VSX_GAIA_AUTO`).
- **Candidatas a remanente compacto durmiente (`BH / NS / WD masiva`):** **`33`** (`25` ausentes de VSX independiente; `18` descartan estrictamente una estrella de secuencia principal con `L₂,MS/L₁ ≥ 1.25`), tras degradar **`105`** gigantes/supergigantes luminosas por el **veto de deslumbramiento LB-1/HR 6819** (`L₂,MS/L₁ < 0.50`). Separadas de **`1,319`** binarias eclipsantes/luminosas, **`118`** triples jerárquicas o imitadoras pulsantes (**Trampa #16**), **`1,631`** órbitas espurias/alias/mezclas, y **`4,357`** estrellas brillantes saturadas o con baja cobertura ZTF.
