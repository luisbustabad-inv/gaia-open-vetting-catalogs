# Color #25 — All-Sky Audit of Gaia DR4 `vari_compact_companion` (`v1.0`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))
**License:** Code (`MIT`) · Catalogs, report & figures (`CC-BY 4.0`)

## Executive Summary (EN)

We audited **100% of `gaiadr4.vari_compact_companion` (`N = 6,224` unique all-sky sources)** — a virtually fresh Gaia DR4 sample (`120 / 6,224 = 1.93%` linked to DR3 Color #11 by nearest DR3 neighbour, including 117 with unchanged IDs) — combining 27 Gaia DR4 companion tables (incl. `nss_two_body_orbit`, `nss_masses`, `vari_eclipsing_binary`, `vari_rad_vel_statistics`, `rvs_two_body_orbit`, and `spurious_signal`), `<=30"` Gaia DR3 neighbor halos, AllWISE, 10.5-yr NEOWISE-R (`2,814` un-saturated IR-vetted), unclipped dual-band ZTF DR photometry (`2,679` analyzed with `n >= 30`, `0` download errors, `HMJD_UTC -> BJD_TDB`), and a post-selection comparison with AAVSO VSX (`2,223` matches).

- **Blind 5-bucket classification (zero VSX leakage):**
  - `B1` (`CLEAN_ELLIPSOIDAL_COMPACT_CANDIDATE_ZTF_VETTED`): **130** (`2.1%`; Tier 1A `0`, Tier 1B `21`, Tier 1C `109`)
  - `B2` (`CLEAN_ELLIPSOIDAL_COMPACT_CANDIDATE_SOUTH_OR_BRIGHT`): **692** (`11.1%`)
  - `B3` (`CONTACT_OR_ECLIPSING_BINARY_EW_EA_EB`): **1,550** (`24.9%`)
  - `B4` (`PULSATOR_ROTATOR_OR_UNPHYSICAL_ELLIPSOIDAL`): **76** (`1.2%`)
  - `B5` (`REFUTED_BLEND_HALO_SPURIOUS_ALIAS_OR_FLAT`): **3,776** (`60.7%`)
- **RV follow-up candidates (`B1 + B2`):** **822** (**565** unlisted in independent VSX; Tier 1A `7`, Tier 1B `172`, Tier 1C `643`).
- **Blind VSX contaminant rejection (`EW/EA/EB` + pulsators + rotators/LPV):**
  - All-sky: **`1,756 / 1,982` (`88.60%`, 95% Wilson CI `87.1%–89.9%`)**
  - ZTF-analyzed subset (`n >= 30`): **`1,037 / 1,186` (`87.44%`, 95% Wilson CI `85.4%–89.2%`)**

**Scope of v1.0.** B2 includes 532 targets with zero ZTF points, 16 with 1–29 and 144 with at least 30 but inconclusive morphology. Rejection measures recovery of comparison labels. Of 822 targets, 226 have conflicting VSX labels, 446 have a Gaia-auto match and 119 have no VSX match. The tier ranks a photometric proxy. No dynamical confirmation is implied. The nearest resolved pair is selected by angular distance and separation is converted from mas to arcsec. The all-sky DR3 parent table has 365 links, including the 120 in the restricted Color #11 sample.

## Follow-up context for v1.0

`data/processed/c025_followup_context.csv` is a frozen post-selection supplement keyed by DR4 `source_id` (read identifiers as strings). The first four columns link DR4, DR3, bucket and tier. No flags in the supplement enter classification.

The catalogue comparison uses the unpropagated DR4 coordinates, spherical separation at most 0.5 arcsec and absolute fractional period difference at most 0.02 relative to OGLE. All 388 matches are unique and meet 0.001 as well. The four OGLE fields record identifier, subtype, offset and period. Blank entries mean no match at these cuts. `ogle_eclipsing` flags C (contact, 281) and NC (non-contact, 34). ELL (73) describes ellipsoidal variability. OGLE coverage varies strongly by sky position.

`vsx_conflict` marks the 226 conflicting VSX labels in the selected sample used for the rejection statistic. `followup_flag` is the union with OGLE C/NC (470 sources including 71 in both sets). These labels guide follow-up. Purity remains unknown. `radius_gt_rl` and `tidal_ratio_gt_3` are separate checks on the adopted model, with R1/RL1 above 1 and observed amplitude above three times the C025 reference respectively.

Data from [Soszyński et al. 2026](https://arxiv.org/abs/2611.25024), OGLE Collection of Variable Stars [bulge](https://sirius.astrouw.edu.pl/ogle/ogle4/OCVS/blg/ecl/) and [disk](https://sirius.astrouw.edu.pl/ogle/ogle4/OCVS/gd/ecl/), ident.dat, ecl.dat and ell.dat retrieved 2026-12-30. This snapshot should be regenerated if the selection or comparison catalogues change.

## Trap #25 Empirical Findings (Gaia DR4 `vari_compact_companion`)

1. **Exact 3-harmonic tuple ordering verified (`100.00%`):** across all `6,224` rows, `|a2s| < 1e-10` in `100.00%` of G-band entries, consistent with `(a1c, a2c, a3c, a1s, a2s, a3s)` with `t0` locked to the ellipsoidal double wave.
2. **Massive `vari_eclipsing_binary` & `nss_two_body_orbit` `EclipsingBinary` overlap:** **`5,309`** rows appear in `gaiadr4.vari_eclipsing_binary` and **`3,649`** carry photometric `EclipsingBinary` NSS solutions (vs. `108` dynamical orbits, `105` `nss_masses` rows, `15` with `m2_lower >= 1.2 M_sun`, and `105` glare/flux-ratio vetoed).
3. **Orphans rescued:** **`2`** sources absent from `gaiadr4.gaia_source` recovered from `all_source_astrometry` + `all_source_photometry`.
4. **Unphysical long-period MS tidal amplitudes:** **`56`** well-measured MS stars (`plx SNR >= 5`, `P > 3 d`, `R1/RL1 < 0.25`) exceed `3x` the generous radiative Morris-Naftilan tidal ceiling (`alpha = 2.0`).
5. **Other automated vetoes:** **`0`** flat-RVS refutations, **`144`** Holl+23 scan-angle spurious flags, **`3,262`** `<=30"` Gaia DR3 blend/halo rejections, **`95`** residual-BLS narrow eclipses, **`39`** ZTF `2x` period doublings, and **`1`** bound (`<=1x v_esc`) / **`5`** marginal (`1–2x v_esc`) wide companions.

## Figures

![5-Bucket & Trap #25](../figures/fig1_dr4_vcc_5bucket_and_trap25.png)
![Period vs q_3sigma & Tidal Ceiling](../figures/fig2_period_vs_q3sigma_and_tidal_limit.png)
![Chromaticity & NSS Glare Overlap](../figures/fig3_chromaticity_and_nss_glare_overlap.png)
![Sky Distribution & VSX Validation](../figures/fig4_sky_distribution_and_vsx_validation.png)

## First 15 B1 targets before external checks (`B1` prioritized by `q_3sigma`)

| `source_id` | B | Tier | `G` | `P [d]` | `mod_min_mass_ratio` | `q_3sigma` | `A2_g` | `n_ZTF` | Host | VSX |
|---|---|---|---:|---:|---:|---:|---:|---:|---|---|
| `4157861150955038464` | B1 | `TIER1B_NS_WD_Q3SIG_0P5_1` | 17.55 | 0.4294 | 2.49 | 0.88 | 0.103 | 1186 | MAIN_SEQUENCE | ZTF J181747.60-090354.6 (EW) |
| `5646025816756270592` | B1 | `TIER1B_NS_WD_Q3SIG_0P5_1` | 15.12 | 19.4360 | 2.31 | 0.86 | 0.102 | 267 | RED_GIANT_OR_SUBGIANT | ASASSN-V J084646.77-271258.3 (ROT) |
| `4111727464121092992` | B1 | `TIER1B_NS_WD_Q3SIG_0P5_1` | 17.49 | 0.5739 | 2.16 | 0.79 | 0.100 | 1243 | MAIN_SEQUENCE | UNLISTED |
| `4069609541671823104` | B1 | `TIER1B_NS_WD_Q3SIG_0P5_1` | 17.16 | 0.3646 | 2.45 | 0.78 | 0.103 | 815 | MAIN_SEQUENCE | OGLE-BLG-ECL-319117 (EC) |
| `1381336734517148928` | B1 | `TIER1B_NS_WD_Q3SIG_0P5_1` | 15.84 | 0.2568 | 2.11 | 0.78 | 0.100 | 87 | MAIN_SEQUENCE | CSS_J162237.3+422904 (ELL) |
| `4255212636371076864` | B1 | `TIER1B_NS_WD_Q3SIG_0P5_1` | 16.72 | 0.5296 | 1.96 | 0.75 | 0.098 | 51 | MAIN_SEQUENCE | Gaia DR3 4255212636371076864 (E) |
| `4117363835604759808` | B1 | `TIER1B_NS_WD_Q3SIG_0P5_1` | 16.51 | 0.4697 | 1.95 | 0.74 | 0.098 | 446 | MAIN_SEQUENCE | OGLE-BLG-ECL-065283 (EC) |
| `4251692648643635584` | B1 | `TIER1B_NS_WD_Q3SIG_0P5_1` | 16.14 | 0.7027 | 1.87 | 0.70 | 0.097 | 984 | MAIN_SEQUENCE | ZTF J184311.74-083758.5 (RS) |
| `4099405379117012864` | B1 | `TIER1B_NS_WD_Q3SIG_0P5_1` | 13.35 | 0.5342 | 1.78 | 0.69 | 0.096 | 1417 | MAIN_SEQUENCE | Gaia DR3 4099405379117012864 (E) |
| `2849817006847552256` | B1 | `TIER1B_NS_WD_Q3SIG_0P5_1` | 17.86 | 0.2755 | 2.11 | 0.67 | 0.100 | 217 | MAIN_SEQUENCE | Gaia DR3 2849817006847552256 (E) |
| `4254051930107356544` | B1 | `TIER1B_NS_WD_Q3SIG_0P5_1` | 15.19 | 0.8343 | 1.62 | 0.65 | 0.093 | 296 | MAIN_SEQUENCE | ZTF J185349.58-053824.1 (EW) |
| `4258897237257006464` | B1 | `TIER1B_NS_WD_Q3SIG_0P5_1` | 16.31 | 0.5686 | 1.51 | 0.61 | 0.092 | 100 | MAIN_SEQUENCE | Gaia DR3 4258897237257006464 (E) |
| `4204369290221999872` | B1 | `TIER1B_NS_WD_Q3SIG_0P5_1` | 17.54 | 0.2572 | 1.55 | 0.60 | 0.092 | 1303 | MAIN_SEQUENCE | ZTF J191122.27-080316.5 (EW) |
| `4315160449863528320` | B1 | `TIER1B_NS_WD_Q3SIG_0P5_1` | 14.68 | 0.8333 | 1.41 | 0.58 | 0.090 | 238 | MAIN_SEQUENCE | Gaia DR3 4315160449863528320 (E) |
| `4100644593074187392` | B1 | `TIER1B_NS_WD_Q3SIG_0P5_1` | 18.06 | 0.3151 | 1.50 | 0.57 | 0.092 | 1177 | MAIN_SEQUENCE | Gaia DR3 4100644593074187392 (E) |

## Post-Blind Independent VSX Class Breakdown

| VSX Group | Total | B1+B2 | B3 | B4 | B5 |
|---|---:|---:|---:|---:|---:|
| `VSX_INDEP_EW_EA_EB` | 1740 | 175 | 474 | 18 | 1073 |
| `VSX_INDEP_ROTATOR_LPV` | 201 | 44 | 58 | 6 | 93 |
| `VSX_INDEP_ELL` | 169 | 18 | 20 | 2 | 129 |
| `VSX_INDEP_OTHER` | 72 | 13 | 26 | 0 | 33 |
| `VSX_INDEP_PULSATOR` | 41 | 7 | 9 | 0 | 25 |

---

## Resumen en Español (ES)

El suplemento `data/processed/c025_followup_context.csv` conserva la selección ciega. De los 822 objetivos, 315 coinciden con eclipsantes OGLE y 226 tienen etiquetas VSX discordantes. Hay 71 casos comunes y 470 con algún aviso. Los avisos orientan la revisión espectroscópica. El 88,6 % mide el rechazo de las etiquetas de comparación. B2 incluye 144 curvas inconcluyentes con al menos 30 puntos. La prioridad depende de una estimación fotométrica de razón de masas. Ninguna prioridad confirma la presencia de una compañera compacta.

Auditoría del **100 % de `gaiadr4.vari_compact_companion` (`N = 6,224` fuentes únicas all-sky)** — una muestra prácticamente nueva respecto a DR3 Color #11 (`120 / 6,224 = 1,93 %` por la correspondencia DR3 más cercana, de las que 117 conservan ID). Cruzamos 27 tablas compañeras de Gaia DR4, halos/vecinas Gaia DR3 `<= 30"`, AllWISE, NEOWISE-R (`2,814` con fotometría IR no saturada), curvas ZTF DR sin recortar (`2,679` con `n >= 30`, `0` errores, convertidas a `BJD_TDB`) y validación externa ciega contra AAVSO VSX (`2,223` coincidencias independientes).

- **Rechazo ciego de contaminantes VSX:** **`1,756/1,982` (`88.6%`)** all-sky y **`1,037/1,186` (`87.4%`)** en el subconjunto ZTF.
- **Candidatas para seguimiento RV (`B1+B2`):** **`822`** (`130` en `B1` con morfología ZTF compatible y `692` en `B2` sin confirmación ZTF; `565` no listadas en VSX independiente).
- **Trampa #25:** `5,309` solapan con `vari_eclipsing_binary`, `3,649` con `EclipsingBinary` en NSS, `56` exceden el límite físico de marea de Morris-Naftilan, `0` quedan refutadas por RVS plano y `2` huérfanas fueron rescatadas de `all_source_*`.
