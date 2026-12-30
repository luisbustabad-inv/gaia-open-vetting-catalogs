# Color #25 — All-Sky Audit of Gaia DR4 `vari_compact_companion` (`v1.0`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))
**License:** Code (`MIT`) · Catalogs, report & figures (`CC-BY 4.0`)

## Executive Summary (EN)

We audited **100% of `gaiadr4.vari_compact_companion` (`N = 6,224` unique all-sky sources)** — a virtually fresh Gaia DR4 sample (`120 / 6,224 = 1.93%` linked to DR3 Color #11 by nearest DR3 neighbour, including `117` with unchanged IDs) — combining 27 Gaia DR4 companion tables (incl. `nss_two_body_orbit`, `nss_masses`, `vari_eclipsing_binary`, `vari_rad_vel_statistics`, `gaia_source` RVS transits/errors, `rvs_two_body_orbit`, and `spurious_signal`), `<=30"` Gaia DR3 neighbor halos, AllWISE, 10.5-yr NEOWISE-R (`2,814` un-saturated IR-vetted), unclipped dual-band ZTF DR photometry (`2,679` analyzed with `n >= 30`, `0` download errors, `HMJD_UTC -> BJD_TDB`), Roche-lobe overflow & Morris-Naftilan tidal amplitude ceilings, and post-selection validation against AAVSO VSX (`2,223` independent matches) and OGLE-IV OCVS (`3,935` PM-propagated matches).

- **Blind 5-bucket classification (zero VSX / OGLE leakage):**
  - `B1` (`CLEAN_ELLIPSOIDAL_COMPACT_CANDIDATE_ZTF_VETTED`): **8** (`0.13%`; Tier 1A `0`, Tier 1B `1`, Tier 1C `7`)
  - `B2` (`CLEAN_ELLIPSOIDAL_COMPACT_CANDIDATE_SOUTH_OR_BRIGHT`): **77** (`1.24%`; strictly South/bright/low-ZTF: `72` zero ZTF, `5` with `1–29` ZTF pts, `0` with `>=30` inconclusive ZTF pts)
  - `B3` (`CONTACT_OR_ECLIPSING_BINARY_EW_EA_EB`): **2,078** (`33.4%`)
  - `B4` (`PULSATOR_ROTATOR_OR_UNPHYSICAL_ELLIPSOIDAL`): **144** (`2.3%`)
  - `B5` (`REFUTED_BLEND_HALO_SPURIOUS_ALIAS_OR_FLAT`): **3,917** (`62.9%`)
- **Detached RV follow-up candidates (`B1 + B2`):** **85** (**71** unlisted in independent VSX; Tier 1A `1`, Tier 1B `18`, Tier 1C `66`).
- **Blind VSX contaminant rejection (`EW/EA/EB` + pulsators + rotators/LPV):**
  - All-sky: **`1,971 / 1,982` (`99.45%`, 95% Wilson CI `99.0%–99.7%`)**
  - Isolated stars (`CLEAN_ISOLATED`, excluding angular `<=30"` halo blends): **`1,028 / 1,039` (`98.94%`, 95% Wilson CI `98.1%–99.4%`)**
  - ZTF-analyzed subset (`n >= 30`): **`1,183 / 1,186` (`99.75%`, 95% Wilson CI `99.3%–99.9%`)**
- **Trade-off & physical caveats:**
  - The `<=30"` halo veto also rejects crowded VSX `ELL` systems (`133/169` in `B5`), and the Roche-lobe overflow veto (`R1/RL1 > 1.05` at `parallax_snr >= 5`) intentionally removes low-inclination luminous MS+MS contact binaries whose composite `2x` flux inflates single-star radii above `RL1`, leaving `2/169` VSX `ELL` systems in `B1+B2`.
  - **Sinusoidal `2 x P_rot` degeneracy (`HALF_0P5X`):** A true ellipsoidal double wave at orbital period `P_orb` has its dominant single-sinusoid Lomb–Scargle peak at `P_orb / 2` (`HALF_0P5X`), which is photometrically degenerate with a single-wave spotted rotator or RRc pulsator folded by Gaia at `2 x P_real`. While flat-RVS, tidal-ceiling, chromaticity, and drift vetoes remove most interlopers, spectroscopic RV follow-up remains essential to confirm a dark compact companion.
  - Priority tiers (`Tier 1A/1B/1C`) rank a photometric minimum mass-ratio proxy (`q_3sigma`) and do not imply dynamical confirmation. For `nss_resolved_pair`, the nearest secondary is selected deterministically and separation is converted from `mas` to `arcsec`.

## Reproducible Post-Selection Follow-up Context (`c025_followup_context.csv`)

`data/processed/c025_followup_context.csv` is generated reproducibly by `step1_fetch_and_sweep.py` (Stage 3C) and `step2_classify_and_vet.py` using unified schema columns (`source_id`, `matched_dr3_sid`, `final_bucket`, `compact_tier`, ...). **Zero fields in this table enter the blind classifier.**

- **OGLE-IV OCVS cross-match:** All 6,224 Gaia DR4 coordinates are propagated with proper motion from `2017.5 -> J2000` and matched against [Soszyński et al. (2026)](https://arxiv.org/abs/2611.25024) Galactic Bulge and Disk catalogs ([blg](https://sirius.astrouw.edu.pl/ogle/ogle4/OCVS/blg/ecl/), [gd](https://sirius.astrouw.edu.pl/ogle/ogle4/OCVS/gd/ecl/)) within `sep <= 0.5"` and `|P_Gaia / P_OGLE - 1| <= 0.02` (`3,935` total matches across all `6,224` rows).
- **Selected `B1 + B2` targets (`N = 85`):** `43` have PM-propagated OGLE matches (`18` `ELL`, `12` contact `C`, `13` non-contact `NC`; `B1`: `0` `ELL` / `1` ecl.; `B2`: `18` `ELL` / `24` ecl.), `11` carry conflicting independent VSX labels, and `32` carry `followup_flag = True` (union of `vsx_conflict` and `ogle_eclipsing`, with `4` in both).

## Trap #25 Empirical Findings (Gaia DR4 `vari_compact_companion`)

1. **Exact 3-harmonic tuple ordering verified (`100.00%`):** across all `6,224` rows, `|a2s| < 1e-10` in `100.00%` of G-band entries, consistent with `(a1c, a2c, a3c, a1s, a2s, a3s)` with `t0` locked to the ellipsoidal double wave.
2. **Massive `vari_eclipsing_binary`, `nss_two_body_orbit` `EclipsingBinary` & Roche-lobe overflow contamination:** **`5,309`** rows overlap `gaiadr4.vari_eclipsing_binary`, **`3,649`** carry NSS `EclipsingBinary` solutions, and **`5,138`** stars with `parallax_snr >= 5` overflow their Roche lobe (`R1 / RL1 > 1.05`, characteristic of contact W UMa binaries). Gaia DR4 eclipse vetoes are never bypassed by ZTF 4-harmonic smoothness.
3. **Active flat-RVS refutations (`gaia_source` + `vari_rad_vel_statistics`):** `gaiadr4.vari_rad_vel_statistics` only contains RV-variable stars (`p1 = 70.9 km/s`), so flat-RV checks must query `gaiadr4.gaia_source` (`rv_nb_transits >= 6`, `radial_velocity_error <= 10 km/s`, `radial_velocity_error < 0.15 * 2K1(i=30 deg)`). This actively refutes **`224`** close-compact claims (`224` via `gaia_source`).
4. **Unphysical tidal amplitudes (all non-degenerate hosts):** removing the arbitrary `R1/RL1 < 0.25` cap and covering both main-sequence and giant/subgiant hosts (`parallax_snr >= 5`, `A2_g >= 0.025 mag`, `A2_g > 3 * A2_max_tidal`) catches **`350`** physically impossible ellipsoidal claims.
5. **Other automated vetoes & rescues:** **`2`** orphans rescued from `all_source_*`, **`273`** Holl+23 astrometric + photometric (`phot_g_scanangle_sig24 >= 5`: `163`) scan-angle artifacts, **`3,262`** `<=30"` Gaia DR3 blend/halo rejections, **`6`** well-observed (`n >= 30`) inconclusive ZTF curves routed out of `B2` into `B5`, **`95`** residual-BLS narrow eclipses, **`105`** `nss_masses` (`15` with `m2_lower >= 1.2 M_sun`, `105` glare/flux-ratio vetoed), and **`35`** bound (`<=1x v_esc`) / **`69`** marginal (`1–2x v_esc`) wide companions using best-tier selection and realistic `m1_est_msun`.

## Figures

![5-Bucket & Trap #25](../figures/fig1_dr4_vcc_5bucket_and_trap25.png)
![Period vs q_3sigma & Tidal Ceiling](../figures/fig2_period_vs_q3sigma_and_tidal_limit.png)
![Chromaticity & NSS Glare Overlap](../figures/fig3_chromaticity_and_nss_glare_overlap.png)
![Sky Distribution & VSX Validation](../figures/fig4_sky_distribution_and_vsx_validation.png)

## Top 15 Detached Targets (`B1` prioritized by `q_3sigma`)

| `source_id` | B | Tier | `G` | `P [d]` | `mod_min_mass_ratio` | `q_3sigma` | `A2_g` | `n_ZTF` | Host | VSX |
|---|---|---|---:|---:|---:|---:|---:|---:|---|---|
| `2849817006847552256` | B1 | `TIER1B_NS_WD_Q3SIG_0P5_1` | 17.86 | 0.2755 | 2.11 | 0.67 | 0.100 | 217 | MAIN_SEQUENCE | Gaia DR3 2849817006847552256 (E) |
| `4233349809682885632` | B1 | `TIER1C_LOW_Q_OR_INCLINED` | 17.52 | 0.2670 | 1.16 | 0.47 | 0.086 | 1293 | MAIN_SEQUENCE | ZTF J203724.74+041549.1 (EW) |
| `6274610390941663104` | B1 | `TIER1C_LOW_Q_OR_INCLINED` | 18.00 | 0.2790 | 0.84 | 0.35 | 0.078 | 333 | MAIN_SEQUENCE | Gaia DR3 6274610390941663104 (RS) |
| `4141653421850351104` | B1 | `TIER1C_LOW_Q_OR_INCLINED` | 17.55 | 0.2678 | 0.72 | 0.32 | 0.074 | 991 | MAIN_SEQUENCE | Gaia DR3 4141653421850351104 (E) |
| `4230534402786103936` | B1 | `TIER1C_LOW_Q_OR_INCLINED` | 17.77 | 0.2530 | 0.73 | 0.31 | 0.074 | 1278 | MAIN_SEQUENCE | Gaia DR3 4230534402786103936 (E) |
| `2017877241732470912` | B1 | `TIER1C_LOW_Q_OR_INCLINED` | 16.46 | 43.1989 | 0.67 | 0.31 | 0.072 | 1344 | RED_GIANT_OR_SUBGIANT | ZTF J193223.18+205853.1 (SR) |
| `4515542630080243968` | B1 | `TIER1C_LOW_Q_OR_INCLINED` | 16.69 | 16.8016 | 0.64 | 0.28 | 0.071 | 1891 | RED_GIANT_OR_SUBGIANT | ZTF J192507.17+191106.0 (EB:) |
| `4080312771953124736` | B1 | `TIER1C_LOW_Q_OR_INCLINED` | 16.98 | 0.2567 | 0.55 | 0.26 | 0.068 | 892 | MAIN_SEQUENCE | Gaia DR3 4080312771953124736 (E) |
| `4051086477271735808` | B2 | `TIER1A_BH_NS_Q3SIG_GE_1` | 16.66 | 0.7784 | 4.52 | 1.32 | 0.117 | 0 | MAIN_SEQUENCE | OGLE-BLG-ECL-416784 (E) |
| `4052147712149883776` | B2 | `TIER1B_NS_WD_Q3SIG_0P5_1` | 14.86 | 26.2787 | 3.03 | 0.95 | 0.108 | 0 | RED_GIANT_OR_SUBGIANT | OGLE-BLG-ECL-395701 (E) |
| `4044060190036310144` | B2 | `TIER1B_NS_WD_Q3SIG_0P5_1` | 14.77 | 6.4241 | 3.02 | 0.85 | 0.108 | 0 | RED_GIANT_OR_SUBGIANT | OGLEII BUL-SC22 548283 (BE) |
| `4153636896008374528` | B2 | `TIER1B_NS_WD_Q3SIG_0P5_1` | 16.90 | 0.9930 | 1.99 | 0.74 | 0.098 | 5 | MAIN_SEQUENCE | UNLISTED |
| `4059904358752983296` | B2 | `TIER1B_NS_WD_Q3SIG_0P5_1` | 13.64 | 15.6181 | 2.08 | 0.71 | 0.099 | 13 | RED_GIANT_OR_SUBGIANT | ASASSN-V J172802.63-275634.5 (ROT) |
| `4257516113192367104` | B2 | `TIER1B_NS_WD_Q3SIG_0P5_1` | 17.43 | 10.7449 | 1.85 | 0.70 | 0.097 | 19 | RED_GIANT_OR_SUBGIANT | UNLISTED |
| `5294816307915366016` | B2 | `TIER1B_NS_WD_Q3SIG_0P5_1` | 17.83 | 0.2645 | 2.00 | 0.70 | 0.098 | 0 | MAIN_SEQUENCE | Gaia DR3 5294816307915366016 (E) |

## Post-Blind Independent VSX Class Breakdown

| VSX Group | Total | B1+B2 | B3 | B4 | B5 |
|---|---:|---:|---:|---:|---:|
| `VSX_INDEP_EW_EA_EB` | 1740 | 6 | 596 | 23 | 1115 |
| `VSX_INDEP_ROTATOR_LPV` | 201 | 4 | 83 | 16 | 98 |
| `VSX_INDEP_ELL` | 169 | 2 | 30 | 4 | 133 |
| `VSX_INDEP_OTHER` | 72 | 1 | 36 | 0 | 35 |
| `VSX_INDEP_PULSATOR` | 41 | 1 | 15 | 0 | 25 |

---

## Resumen en Español (ES)

Auditoría del **100 % de `gaiadr4.vari_compact_companion` (`N = 6,224` fuentes únicas all-sky)** — una muestra prácticamente nueva respecto a DR3 Color #11 (`120 / 6,224 = 1,93 %` por enlace DR3 más cercano, `117` con ID sin cambio). Combinamos 27 tablas compañeras de Gaia DR4 (incluyendo `rv_nb_transits`/`radial_velocity_error` de `gaia_source` y `phot_g_scanangle_sig24` de `spurious_signal`), halos/vecinas Gaia DR3 `<= 30"`, AllWISE, NEOWISE-R (`2,814` con fotometría IR no saturada), curvas ZTF DR sin recortar (`2,679` con `n >= 30`, `0` errores, convertidas a `BJD_TDB`), límites físicos de lóbulo de Roche (`R₁/RL₁ <= 1.05`) y marea de Morris-Naftilan, y validación externa post-ciega contra AAVSO VSX (`2,223` coincidencias) y OGLE-IV OCVS con propagación de movimiento propio `2017.5 -> J2000` (`3,935` coincidencias).

- **Rechazo ciego de contaminantes VSX:** **`1,971/1,982` (`99.4%`)** all-sky · **`1,028/1,039` (`98.9%`)** en estrellas aisladas (`CLEAN_ISOLATED`, sin halos) · **`1,183/1,186` (`99.7%`)** en el subconjunto ZTF.
- **Candidatas separadas para seguimiento RV (`B1+B2`):** **`85`** (`8` en `B1` validadas en ZTF y `77` en `B2` estrictamente Sur/brillantes/`<30` épocas ZTF; `71` no listadas en VSX independiente). En el suplemento reproducible [`c025_followup_context.csv`](../data/processed/c025_followup_context.csv), `43` coinciden con OGLE (`18` `ELL`, `12` `C`, `13` `NC`) y `32` llevan aviso de revisión (`followup_flag`).
- **Trampa #25:** `5,309` solapan con `vari_eclipsing_binary`, `5,138` desbordan el lóbulo de Roche (`R₁/RL₁ > 1.05`), `350` superan el límite físico de marea `> 3×`, `224` quedan refutadas por RVS plano (`224` desde `gaia_source`), `273` por señal espuria de barrido (astrométrica + fotométrica) y `2` huérfanas fueron rescatadas de `all_source_*`.
