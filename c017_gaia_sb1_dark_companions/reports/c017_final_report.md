# Color #17 — Multi-Survey & ZTF DR Audit of High-`f(M)` Gaia DR3 `SB1`/`SB1C` Orbits (`v1.1`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))

## Overview
- **Complete ZTF-visible high-mass-function sample (`I/357/tbosb1` + `tbosb1c`, `dec > -28°`, `f(M) ≥ 0.15 M☉`):** **`7,458`** unique Gaia DR3 spectroscopic orbits.
- **Coverage:** `7,458/7,458` exact Gaia DR3 astrometry (`<=30"` GAVO neighbors: `413` blends/halos, `195` physical wide companions, `0` self-matches); `7,458/7,458` exact **ESA Gaia DR3 `gaiadr3.astrophysical_parameters` + Harvard VizieR `I/355/paramp`** FLAME/GSP-Phot matches; **`7,458`** cached ZTF DR files (`5,354` non-empty curves, `5,269` with `≥ 30` epochs, `5,225` bright `G < 12.6` saturated; **`0`** download errors); `7,458/7,458` J2000 AAVSO VSX (`369` `VSX_GAIA_AUTO` auto-copies excluded from ground truth).
- **Key result:** **`13`** dormant compact-remnant (`BH / NS / massive WD`) candidates (**`10`** absent from independent VSX; **`8`** FLAME-verified; **`7`** strictly rule out a *single* main-sequence companion at Gaia RVS `860 nm` with `F₂,MS/F₁(860 nm) ≥ 1.0` and `M₂,min(-1σ) > 1.05 M₁`, vs. `13` bolometric; tiers: `1` detached MS/TO, `6` FLAME-vetted massive-`WD/NS` with MS host, `2` FLAME-vetted ellipsoidal, `4` no-FLAME `BC_G`-approximated unconstrained giants).
- **LB-1 / HR 6819 luminous-giant glare veto at Gaia RVS `860 nm` (`F₂,MS / F₁(860 nm) < 0.50`):** **`121`** massive luminous giants/supergiants were demoted from Bucket 1 to Bucket 2 (`BLIND_LUMINOUS_GIANT_CAN_HIDE_MS_COMPANION`) using Planck blackbody surface-brightness ratios at `860 nm` (since hot B/A companions emit far less near-IR flux than cool giants and hide much more easily in RVS glare than bolometric ratios imply).
- **Hierarchical inner-binary caveat:** Ruling out a *single* main-sequence companion of mass `M₂,min` does **not** rule out an unresolved inner `MS+MS` binary (two `M₂/2` stars have `~8×` less luminosity than one `M₂` star for the same total mass), which remains especially relevant for long-period giant hosts (`P = 17–995 d`). High-resolution spectroscopy is therefore always mandatory.
- **Trap #16 catches (RVS/ZTF mimics & triples):** **`0`** Cepheid/pulsator RV-orbit mimics, **`12`** Gaia-vs-ZTF period aliases, **`113`** hierarchical triples (incompatible ZTF period), and **`4`** unresolved high-`RUWE` astrometric triples.

## Final 5-Bucket Classification (`N = 7,458`)
| Bucket | Count | % |
|---|---:|---:|
| `DORMANT_COMPACT_REMNANT_BH_NS_WD_CANDIDATE` | **13** | 0.17% |
| `ECLIPSING_OR_LUMINOUS_HIGH_FM_BINARY` | **1,341** | 17.98% |
| `HIERARCHICAL_TRIPLE_OR_PULSATOR_SB1_MIMIC` | **117** | 1.57% |
| `SPURIOUS_SB1_ORBIT_ALIAS_OR_HALO_BLEND` | **1,624** | 21.78% |
| `LOW_ZTF_COVERAGE_OR_SATURATED_BRIGHT_SB1` | **4,363** | 58.50% |

## Blind Independent AAVSO VSX Benchmark (`CLEAN`, `G ≥ 12.6`, `n_ztf ≥ 30`)
- **Independent VSX detached `EA` eclipsers excluded from dark-remnant bucket:** **`19/19` (`100.0%`)** (including `TIC 193822785` / `1349910664971031680` demoted by the RVS `860 nm` glare veto).
- **Independent VSX `EA/EB/EW/E` eclipsers excluded from dark-remnant bucket:** **`30/32` (`93.8%`)** (**`16/32`** directly caught as eclipsers/triples/aliases). The two `EB`/`EB:` entries remaining in Bucket 1 (`2929565719083290240` FLAME-vetted `F₂/F₁(860)=0.53`, and `505438245385791744` `NO_FLAME_UNCONSTRAINED`) display locked double-wave ZTF modulation at `P_VSX ≈ P_Gaia`, reflecting the classic `EB` vs. `ELL` automated-survey degeneracy.
- **Independent VSX Cepheid/RR/DSCT pulsators excluded from dark-remnant bucket:** **`1/1`** (**`1/1`** directly flagged as pulsator mimics/triples).

## Honest Literature Cross-Check (Web Audit; SIMBAD Currently Unavailable)
- **Active `OSU_BHBinaries` targets audited under RVS `860 nm` vs. bolometric:** `461251282546634496` (`L₂/L₁_bol = 0.61` → **`F₂/F₁_860nm = 0.091`**) and `527155253604491392` (`L₂/L₁_bol = 1.41` → **`F₂/F₁_860nm = 0.466`**) are now properly demoted to `BLIND_LUMINOUS_GIANT_CAN_HIDE_MS_COMPANION` because a hot B/A companion is far fainter than the cool supergiant at Gaia RVS `860 nm` (though they remain valid spectroscopic follow-up targets).
- **Known follow-up targets confirming high-res spectra are still mandatory even at `F₂/F₁_860nm ≥ 1`:** `4341334461557059328` (PEPSI/MagE follow-up classified as SB2 despite `F₂/F₁_860nm = 23.98`, no FLAME, `RUWE = 5.58`), `1919455592216723072` (SB2 in Gaia compact-object follow-up, `F₂/F₁_860nm = 1.16`), `1342147666203453312` (`TOI-2121`, `F₂/F₁_860nm = 1.60`), and `440218930776209664` (`LAMOST J030719.47+523014.2`, `Be*` emission-line OBA SB1, `F₂/F₁_860nm = 1.21`).
- **Complete 13-row Bucket-1 table & Trap #21 timing:** `data/processed/c017_all_13_remnant_candidates.csv` bundles all 13 Bucket-1 candidates (incl. the 3 `VSX_INDEPENDENT` entries `2929565719083290240`, `505438245385791744`, `3331748140308820352`, plus `1957170078000152064` with `F₂/F₁_860 = 5.98`, `RUWE = 1.43`) with explicit `rvs860_contrast_status`, `is_indep_vsx_flagged`, and `lit_spec_note`. All `t0_min_bjd_tdb` epochs now convert SNAD mid-exposure **`HMJD_UTC`** (not Palomar topocentric `MJD_UTC`) directly to `BJD_TDB` (`ztf_time_origin = 'SNAD_HMJD_UTC_MID'`, Trap #21).
- **FLAME-verified unlisted MS-host massive-WD/NS candidates (zero prior web/VSX entries at time of audit):** `3023937527944768128` (`P = 637.03 d`, `f(M) = 0.52 M☉`, `M₁ = 0.84 M☉`, `M₂,min = 1.36 M☉`, `F₂/F₁_860nm = 3.88`) and `2087564116881310720` (`P = 189.64 d`, `f(M) = 0.39 M☉`, `M₁ = 0.91 M☉`, `M₂,min = 1.21 M☉`, `F₂/F₁_860nm = 1.35`).
- **No-FLAME `BC_G`-approximated giants (`BLIND_DORMANT_BH_OR_NS_NO_FLAME_UNCONSTRAINED`, pending extinction/`log g`/spectra):** `3331748140308820352` (`ASASSN-V J062052.69+121507.8`, `L₁ = 74.5 L☉`, `F₂/F₁_860nm = 0.71`), `2208323856913151360` (`P = 84.99 d`, `L₁ = 34.7 L☉`, `F₂/F₁_860nm = 0.79`), `505438245385791744` (`EB:`), and `2197954362764248192` (`P = 17.51 d`, `F₂/F₁_860nm = 0.58`).

## Top Unlisted Dormant Compact-Remnant Candidates (Absent from Indep. VSX)
| Gaia DR3 `source_id` | Tier | FLAME | `G` | `P` (d) | `f(M)` | `M₁` | `M₂,min(-1σ)` | `F₂/F₁ (860 nm)` | `L₂/L₁ (bol)` |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| `4341334461557059328` | `DORMANT_BH_OR_NS_DETACHED` | No | 13.51 | 353.71 | 1.09 | 0.61 | 1.71 | 23.98 | 46.75 |
| `440218930776209664` | `ELLIPSOIDAL_COMPACT_REMNANT` | Yes | 13.04 | 47.54 | 2.27 | 4.01 | 5.79 | 1.21 | 1.36 |
| `1957170078000152064` | `DORMANT_MASSIVE_WD_OR_NS_MS_HOST` | Yes | 12.72 | 10.67 | 0.47 | 0.84 | 1.26 | 5.98 | 7.96 |
| `1919455592216723072` | `DORMANT_MASSIVE_WD_OR_NS_MS_HOST` | Yes | 12.61 | 114.58 | 0.44 | 0.94 | 1.19 | 1.16 | 1.40 |
| `3023937527944768128` | `DORMANT_MASSIVE_WD_OR_NS_MS_HOST` | Yes | 12.87 | 637.03 | 0.52 | 0.84 | 1.17 | 3.88 | 4.82 |
| `2087564116881310720` | `DORMANT_MASSIVE_WD_OR_NS_MS_HOST` | Yes | 12.62 | 189.64 | 0.39 | 0.91 | 1.06 | 1.35 | 1.58 |
| `5742769435400278528` | `DORMANT_MASSIVE_WD_OR_NS_MS_HOST` | Yes | 12.94 | 5.59 | 0.35 | 0.82 | 0.98 | 1.61 | 1.79 |
| `1342147666203453312` | `DORMANT_MASSIVE_WD_OR_NS_MS_HOST` | Yes | 12.72 | 246.31 | 0.32 | 0.71 | 0.87 | 1.60 | 1.73 |
| `2208323856913151360` | `DORMANT_BH_OR_NS_NO_FLAME_UNCONSTRAINED` | No | 12.97 | 84.99 | 2.34 | 1.20 | 3.67 | 0.79 | 3.83 |
| `2197954362764248192` | `DORMANT_BH_OR_NS_NO_FLAME_UNCONSTRAINED` | No | 12.69 | 17.51 | 1.47 | 1.20 | 2.64 | 0.58 | 1.84 |

## Figures
- [fig1_sb1_5bucket_and_rvs_traps.png](../figures/fig1_sb1_5bucket_and_rvs_traps.png)
- [fig2_mass_function_vs_m2min_and_cmd.png](../figures/fig2_mass_function_vs_m2min_and_cmd.png)
- [fig3_top_dark_remnants_and_eclipsing_triples.png](../figures/fig3_top_dark_remnants_and_eclipsing_triples.png)
- [fig4_eccentricity_period_and_vsx_benchmark.png](../figures/fig4_eccentricity_period_and_vsx_benchmark.png)

## Resumen en Español
Auditoría completa de las **`7,458` binarias espectroscópicas `SB1/SB1C` de Gaia DR3** con alta función de masas (`f(M) ≥ 0.15 M☉`, `dec > -28°`) en **ZTF DR** (`7,458` archivos cacheados, `5,354` curvas no vacías, `0` errores), **Gaia DR3 `≤30"`** (`413` mezclas/halos, `0` auto-emparejamientos), **ESA Gaia DR3 `astrophysical_parameters` + Harvard VizieR `I/355/paramp`** (`7,458` cruces exactos) y **AAVSO VSX** (propagado a `J2000`, excluyendo autocopias `VSX_GAIA_AUTO`).
- **Candidatas a remanente compacto durmiente (`BH / NS / WD masiva`):** **`13`** (`10` ausentes de VSX independiente; `8` verificadas con FLAME; `7` descartan estrictamente una *única* estrella de secuencia principal en la banda **RVS `860 nm`** con `F₂,MS/F₁(860 nm) ≥ 1.0`), tras degradar **`121`** gigantes/supergigantes luminosas por el **veto de deslumbramiento LB-1/HR 6819 a `860 nm`** (`F₂,MS/F₁ < 0.50`). Aviso: descartar una MS *simple* no descarta una triple con una binaria interna `MS+MS` (mucho menos luminosa para la misma masa total). Separadas de **`1,341`** binarias eclipsantes/luminosas, **`117`** triples jerárquicas o imitadoras pulsantes (**Trampa #16**), **`1,624`** órbitas espurias/alias/mezclas, y **`4,363`** estrellas brillantes saturadas o con baja cobertura ZTF.
