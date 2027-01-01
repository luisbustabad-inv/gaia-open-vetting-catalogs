# Color #27 — All-Sky Multi-Survey & Cosmic-Distance-Ladder Audit of Gaia DR4 Cepheids (`gaiadr4.vari_cepheid`, v1.0)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))  
**Date:** 2027-01-01 · **License:** Code (`src/`, `tests/`) MIT · Data, report & figures CC-BY 4.0

---

## Executive Summary (English)

This catalog presents a complete, strictly blind (zero VSX / OGLE-IV leakage into `B1`–`B5`), multi-survey triage and forensic audit of **all `N = 19,339` unique sources** in `gaiadr4.vari_cepheid` (**14,839** `DCEP`, **3,119** `T2CEP`, **1,381** `ACEP`; environments: `9,425` Milky Way / field, `5,025` LMC, `4,889` SMC; `21` `in_gaia_source=False` orphans rescued). We integrate **29 distinct Gaia DR4 companion tables (30 extractions**, incl. both roles of `nss_resolved_pair`, `nss_two_body_orbit` separating radial **`Pulsation`** fits from genuine binary Cepheid orbits, `nss_two_body_orbit_supp`, and `nss_multiple_orbits`), unified **`<= 6.0 mag`** Gaia DR3 `<= 2.5"` crowding cones (`<= 30"` halos), AllWISE (`13,099` with W1), 10.5-yr NEOWISE-R (`12,450` `>= 6` visits, `W1 < 7.0` guard), unclipped dual-band SNAD ZTF DR curves (`4,402` analyzed, `0` errors, `y_rel` OID-aligned, Gaia-protected `O(log N)` alias mask, chromatic `A_g/A_r` & `2x P` even/odd EB vetting), and post-blind **AAVSO VSX (`7,749` independent)** + **Warsaw OGLE-IV OCVS (`13,484`)** validation.

> **Scope & Usage Disclaimer:** `B1` is a **blind target-selection tier** identifying Cepheid candidates that clear all internal Gaia DR4, crowding, Leavitt-law, and ZTF/IR screening gates. Membership in `B1` alone does **not** certify an individual distance, prove the absence of unresolved companions, or serve as a standalone Hubble-constant (`H0`) calibration without spectroscopic/kinematic verification and external cross-checks (see [`c027_b1_followup_priorities.csv`](../data/processed/c027_b1_followup_priorities.csv)).

### Blind 5-Bucket Classification (`N = 19,339`)

| Final Bucket | Count | % |
|---|---:|---:|
| `B1_CLEAN_GOLD_DISTANCE_LADDER_CEPHEID` | **12,790** | 66.1% |
| `B2_BINARY_OR_CROWDED_CEPHEID` | **5,180** | 26.8% |
| `B3_RECLASSIFY_MODE_TYPE_OR_RRLYR_OVERLAP` | **708** | 3.7% |
| `B4_BORDERLINE_QUALITY_OR_LOW_AMP_CANDIDATE` | **514** | 2.7% |
| `B5_REFUTED_EB_ROTATOR_BLEND_PL_OUTLIER_OR_SPURIOUS` | **147** | 0.8% |

![Color #27 5-bucket and Trap #27 forensics](../figures/fig1_dr4_cepheid_5bucket_and_trap27.png)

---

## Trap #27 — Distance-Ladder Failure Modes Inside `gaiadr4.vari_cepheid`

1. **NSS `Pulsation` vs. True Binary Cepheids (Pre-Veto vs. Final Counts & Additional NSS Tables):** `1,191` Cepheids appear in `gaiadr4.nss_two_body_orbit`: **`933`** are single-star radial `Pulsation`/`PulsationScanAngleK1` fits (NOT binaries), **`76`** are `SB1` solutions locked within `±5%` of `P_puls`, **`7`** are `EclipsingBinary` impostors (`B5`), and **`175`** are pre-veto true binary candidates (including `11` `OrbitalPoorlyConstrained`), of which **`169`** receive the `B2` reason (the remaining `6` `SB1` rows route first to `B3`). Combined with `27` DR4 Cepheid RV orbits (`source_orbital_period`), `19` accelerations, `32` VIMs, `549` astrometric-only scan-angle unresolved pairs (`544` in `B2`, plus `1` dual phot+astro star), and high-`RUWE`/crowded stars, **`5,180`** real Cepheids sit in `B2`. In addition, we attach two auxiliary DR4 NSS tables outside the blind classifier (`nss_multiple_orbits`: `53` rows — reusing the same Gaia DR4 table audited in Color #24, NOT an independent observation — and `nss_two_body_orbit_supp`: `5` unique sources / `6` rows), flagging **`29`** additional `B1` follow-up alerts (`19` `PulsationSB1`, `8` `PulsationTrendSB1`, and `3` astrometric supplementary orbits: `DX Pyx` [present in both with `P_RV = 1,443.5 d` vs `P_supp = 1,435.4 d`, `0.56%` match], `W Sgr`, and `V0911 Cep`) plus supplementary astrometric orbital periods for bright `B2` calibrators **`FF Aql`** (`1,468.1 / 1,484.5 d`) and **`S Sge`** (`678.7 d`).
2. **Unified `<= 6.0 mag` Inner `<= 2.5"` Crowding Indicator (`Delta m_crowd`) & Ground-Seeing Halos:** Both the IRSA `gaia_dr3_source` SQL cone and `evaluate_cepheid_crowding_and_halo` use a single unified **`Delta G <= 6.0 mag`** faint limit (upgraded from the initial `4.5 mag` cone, which moved `51` stars cleanly from `B1 -> B2` without altering `B3`–`B5`). **`4,289`** Cepheids have `Delta m_crowd >= 0.05 mag` inside `<= 2.5"` (`1,142` total / `1,133` unbound `>= 0.35 mag`, routed to **`B2`** because Gaia's `0.1"` `G` PSF still resolves `99%` of real OGLE Cepheids at `0.5"-2.5"`, reserving `B5` strictly for extreme `<= 0.5"` blends), while `3,917` non-saturating `2.5"-30"` neighbors are preserved in `halo_reason` (`14` comoving wide pairs). *Note:* `Delta m_crowd = 2.5 log10(1 + sum 10^(-0.4 dG))` is a **$G$-band flux-blending indicator**; converting it into exact `BP`/`RP`/Wesenheit bias requires neighbor colors and transit-level window geometry.
3. **Leavitt PL Calibration, `1O/2O` Multi-Mode Fix, Coverage, Centered vs. Zero-Centered MAD & `DF Hyi` Rescue:**
   - **Multi-mode `1O/2O` alignment:** When `mode_best_classification == 'MULTI'`, `predict_leavitt_mwg` selects the relation matching `cep_period_source` (`pf -> F`, `p1_o -> 1O`, `p2_o -> 2O`), eliminating the `-0.480 mag` offset on all **`445`** `1O/2O` double-mode Cepheids (`391` evaluated: median residual **`-0.009 mag`** overall, **`-0.020 mag`** in `B1`).
   - **Coverage & empirical extinction/environment terms:** Inside `B1` (`12,790` stars), **`8,685`** have a Leavitt PL residual (`4,105` lack parallax `S/N >= 5` or cloud membership; `279` lack `RUWE`, of which `7` field stars have PL residuals outside the `RUWE < 1.4` gate). Using `W_G = G - 1.90*(BP-RP)` anchored to LMC Ripepi+23 (plus `+0.11 mag` empirical adjustment in SMC and `-0.25 - 0.37*clip(BP-RP - 0.8, 0, 4.7)` in Milky Way field — effective linear `R_W = 1.53`, not an individual metallicity measurement), `B1` `DCEP` yields:
     - **LMC:** median **`-0.008 mag`**, centered `MAD = 0.051 mag` (`1.4826 × MAD = 0.076 mag`; zero-centered `1.4826 × med(|r|) = 0.078 mag`).
     - **SMC:** median **`-0.028 mag`**, centered `MAD = 0.117 mag` (`1.4826 × MAD = 0.173 mag`).
     - **Milky Way Field:** median **`-0.114 mag`**, centered `MAD = 0.233 mag` (`1.4826 × MAD = 0.345 mag`).
   - **Foreground-dwarf outliers vs. `DF Hyi` rescue:** Requiring clean `RUWE < 1.4` isolates **`47`** faint positive-residual (`+3.58` to `+11.17 mag`) foreground-dwarf/EB impostors in `B5`, while strongly **overluminous negative-residual (`< -3.5 mag`)** stars inside LMC/SMC sky cones (`1` star: **`DF Hyi` / `4698416118397803776`** at `-3.893 mag`, a foreground Galactic Halo `ACEP` with proper motion `(+1.73, -3.86) mas/yr` vs. SMC `(+0.71, -1.23)`) are routed to **`B4` (`MC_CONE_OVERLUMINOUS_CHECK_MEMBERSHIP`)** instead of being falsely refuted in `B5`. Meanwhile **`79`** sit on a different Cepheid ridge, **`514`** unique stars overlap RR Lyrae (`364` `vari_rrlyrae` + `150` `clf=RR`), and **`113`** `T2CEP P > 70 d` overlap LPV/RV Tau (`B3`).
4. **Photometric Scan-Angle Artefacts (`spurious_phot_has_ztf_check`), Trap #7 `qso_candidates` & ZTF Chromatic/Double-Period Forensics:**
   - **Holl+23 photometric vs. astrometric scan-angle separation:** Among `91` low-`chi2` photometric scan-angle flags, `6` are confirmed at `1x P` in ZTF (`B2`) and **`85`** are routed to `B5` (`11` within `±1 d` of Gaia's `46.8 d` precession alias, median `8.63 d`), whereas **`549`** astrometric-only flags route to `B2` (`544` in `B2`, `5` in `B3`, `1` in `B5`). Importantly, **`46` of the `85`** `B5` photometric vetoes sit in the southern hemisphere without ZTF (`spurious_phot_has_ztf_check = False`), so real pulsation can occasionally coexist with Gaia scan-angle contamination (e.g., **`OGLE-SMC-CEP-3071` / `4685900308822279936`**, where OGLE-IV confirms `P = 0.49256 d` and Leavitt residual `+0.024 mag`).
   - **Trap #7 (`qso_candidates`):** `1,432` Cepheids appear in `gaiadr4.qso_candidates` (`167` labeled `quasar` with `P_QSO >= 0.95`). Across the **`97`** analyzed in ZTF, **`97/97`** are confirmed variable (**`90`** matching the Gaia period and **`7`** without match, including `2` aliases) — confirming they must never be blindly vetoed as quasars (`in_vari_agn = 0`).
   - **ZTF chromatic dilution & `2x P` caveats:** Across `4,402` ZTF-analyzed stars (`4,398` variable, `4,019` exact `1x` matches, `0` flat), split-half stability tests confirm high repeatability in typical pulsation (`A_g/A_r >= 1.25`: `91.7%`) but lower stability in the `< 1.15` blue-companion dilution regime (`48.7%`); chromatic dilution is the sole `B2` reason for **`205`** sources, so it should be treated as a color-dilution flag with measurement uncertainty rather than a hard binary proof. Among the **`4`** `2x P` even/odd EB flags (`0.8 <= P <= 12 d`; `2` older Phase 1 marks outside `[0.8, 12] d` are harmonized in both Phase 1 and Phase 2), phase-grid shifts show **`4320716728806210176`** has the strongest corroborating `2P` signal in Gaia DR4 epoch photometry (`ΔBIC > 0` before and after CCD-bit filtering).

![Leavitt PL and Crowding Bias](../figures/fig2_leavitt_pl_and_crowding_bias.png)

### Refutation Reasons (`B5`) & Binary/Crowding Reasons (`B2`)

| `B5` Refutation Reason | Count |
|---|---:|
| `SPURIOUS_PHOT_SCANANGLE_HOLL23` | 85 |
| `LEAVITT_PL_SEVERE_OUTLIER` | 47 |
| `GAIA_DR4_ECLIPSING_BINARY` | 9 |
| `ZTF_2X_EVEN_ODD_ECLIPSER` | 4 |
| `MC_FOREGROUND_INTERLOPER` | 3 |
| `UNBOUND_RESOLVED_PAIR` | 2 |
| `SUB_HALF_ARCSEC_OPTICAL_BLEND` | 2 |

| `B2` Binary / Crowding Reason (Top 12) | Count |
|---|---:|
| `CROWDING_BIAS_LEAVITT_GE_0P05MAG` | 3,121 |
| `SEVERE_CROWDING_BIAS_2P5ARC_GE_0P35MAG` | 1,101 |
| `ASTROMETRIC_SCANANGLE_UNRESOLVED_PAIR` | 544 |
| `HIGH_RUWE_ASTROMETRIC_BINARY` | 402 |
| `ZTF_CHROMATIC_BLUE_COMPANION_DILUTION` | 300 |
| `NSS_BINARY_Orbital` | 96 |
| `RESOLVED_PHYSICAL_COMPANION_2P5ARC` | 64 |
| `NSS_BINARY_SB1` | 57 |
| `NSS_VIM_BINARY` | 31 |
| `GAIA_CEPHEID_RV_ORBIT` | 27 |
| `NSS_ASTROMETRIC_ACCELERATION` | 18 |
| `NSS_BINARY_OrbitalPoorlyConstrained` | 11 |

![ZTF Chromatic and Hertzsprung R21](../figures/fig3_ztf_chromatic_and_hertzsprung_r21.png)

---

## Post-Blind Validation (`AAVSO VSX` & `OGLE-IV OCVS`), Watchlist & Cross-Catalog Overlaps

> **Independence & Metric Caveat:** Gaia DR4 already incorporates OGLE data during Cepheid validation, so post-blind agreement in Phase 2 does **not** constitute historical independence between Gaia and OGLE. Furthermore, `B1+B2` retention of matched OGLE Cepheids (`99.2%` `CEP`, `92.7%` `T2CEP`, `100.0%` `ACEP`) measures retention within matched entries — not all-sky completeness or `B1` purity — and differs from exact same-type agreement (`10,713/11,171` `DCEP`, `1,314/1,716` `T2CEP`, `186/233` `ACEP` in `B1+B2`).
>
> **Post-Blind `B1` Follow-Up Watchlist (`data/processed/c027_b1_followup_priorities.csv`):** Without altering the blind `B1`–`B5` buckets, we publish a dedicated watchlist of **`160`** `B1` stars meriting priority follow-up before precision distance-ladder use: **`29`** carrying auxiliary Gaia DR4 `nss_multiple_orbits` / `nss_two_body_orbit_supp` solutions (`DX Pyx`, `W Sgr`, `V0911 Cep`, `WW Pup`, `V0629 Pup`, `V0423 CMa`, `V0419 Cen`, `AX Aur`, etc.) and **`131`** tight `<= 0.3"` OGLE-IV non-Cepheid family matches (`64` `ECL/ELL`, `62` `RRLYR`, `5` `DSCT`).
>
> **Cross-Catalog Overlap (`c001`–`c026`):** `176` unique sources overlap previous Colors (`90` in `c023`, `53` in `c024`, `32` in `c026`, `3` in `c025`, `2` in `c011`, and `1` in `c010`; overlaps are non-disjoint).

### AAVSO VSX Independent Matrix (excluding `9,337` Gaia-derived rows)

| VSX Group | Total | B1 (Gold) | B2 (Bin./Crowd.) | B3 (Reclass/RRL) | B4 (Bord.) | B5 (Refuted) |
|---|---:|---:|---:|---:|---:|---:|
| `CEP_CLASSICAL` | 4,548 | 3,595 | 881 | 38 | 26 | 8 |
| `CEP_TYPE2` | 1,657 | 951 | 583 | 30 | 76 | 17 |
| `RRLYRAE` | 535 | 236 | 44 | 246 | 8 | 1 |
| `VAR_OTHER` | 358 | 231 | 64 | 48 | 14 | 1 |
| `CEP_ANOMALOUS` | 197 | 166 | 22 | 5 | 4 | 0 |
| `EB_IMPOSTOR` | 170 | 91 | 26 | 13 | 36 | 4 |
| `ROT_YSO_IMPOSTOR` | 163 | 93 | 42 | 10 | 15 | 3 |
| `LPV_IMPOSTOR` | 108 | 41 | 12 | 52 | 3 | 0 |
| `NONE` | 8 | 5 | 2 | 1 | 0 | 0 |
| `DSCT_OTHER_PULS` | 5 | 4 | 1 | 0 | 0 | 0 |

### Warsaw OGLE-IV OCVS Matrix (`LMC + SMC + GD + BLG`)

| OGLE-IV Class | Total | B1 (Gold) | B2 (Bin./Crowd.) | B3 (Reclass/RRL) | B4 (Bord.) | B5 (Refuted) |
|---|---:|---:|---:|---:|---:|---:|
| `CEP` | 11,171 | 7,740 | 3,347 | 46 | 24 | 14 |
| `T2CEP` | 1,716 | 929 | 661 | 11 | 99 | 16 |
| `ACEP` | 233 | 179 | 54 | 0 | 0 | 0 |
| `RRLYR` | 183 | 65 | 34 | 81 | 2 | 1 |
| `ECL` | 165 | 65 | 43 | 5 | 49 | 3 |
| `DSCT` | 15 | 5 | 1 | 1 | 8 | 0 |
| `LPV` | 1 | 0 | 0 | 1 | 0 | 0 |

![Post-blind VSX and OGLE-IV matrices](../figures/fig4_post_blind_vsx_and_ogle4_validation.png)

## Top 15 Brightest Binary / Orbital Cepheid Benchmarks (`B2`)

| `source_id` | Type | G | P_puls (d) | NSS Type | P_NSS (d) | P_Supp (d) | P_CepRV (d) | VSX |
|---|---|---:|---:|---|---:|---:|---:|---|
| `4514145288240593408` | DCEP | 5.17 | 4.471 | - | - | 1468.1 | - | FF Aql |
| `1820309639468685824` | DCEP | 5.42 | 8.382 | - | - | 678.7 | - | S Sge |
| `541716257882226560` | DCEP | 5.75 | 1.949 | Pulsation | 1.9 | - | - | SU Cas |
| `1964855904803120640` | DCEP | 5.75 | 3.333 | Orbital | 1963.3 | - | 1935.1 | V1334 Cyg |
| `5873984023533350400` | DCEP | 5.80 | 5.275 | - | - | - | - | AX Cir |
| `5855852527008107008` | DCEP | 5.90 | 9.660 | Orbital | 505.3 | - | - | S Mus |
| `5855468247702904704` | DCEP | 6.13 | 7.510 | - | - | - | - | R Mus |
| `3324535073449061504` | DCEP | 6.15 | 27.046 | - | - | - | - | T Mon |
| `4207681367143932800` | DCEP | 6.20 | 7.024 | - | - | - | - | U Aql |
| `6054829806275577216` | DCEP | 6.33 | 6.733 | - | - | - | - | T Cru |
| `5952775576537356544` | DCEP | 6.40 | 6.797 | Orbital | 1347.1 | - | - | V0636 Sco |
| `5868451040520413184` | DCEP | 6.46 | 5.624 | - | - | - | - | V0659 Cen |
| `6054935874795049216` | DCEP | 6.57 | 5.826 | Orbital | 238.6 | - | - | R Cru |
| `1825621002188696448` | DCEP | 6.62 | 7.990 | Orbital | 3241.1 | - | - | U Vul |
| `2031776202613700480` | DCEP | 6.72 | 3.846 | Orbital | 550.2 | - | - | SU Cyg |

---

## Resumen Ejecutivo (Español)

Auditoría forense completa, **100 % ciega (sin fuga de VSX ni OGLE-IV en `B1`–`B5`)** y multi-survey de las **`19,339` fuentes únicas** de `gaiadr4.vari_cepheid` (**14,839** `DCEP`, **3,119** `T2CEP`, **1,381** `ACEP`; `9,425` Vía Láctea/campo, `5,025` LMC, `4,889` SMC). Integra **29 tablas compañeras distintas de Gaia DR4 (30 extracciones**, incluidas `nss_two_body_orbit_supp` y `nss_multiple_orbits`), conos Gaia DR3 unificados a **`ΔG ≤ 6,0 mag`** (`≤ 2,5″` indicador de mezcla en banda `G` `Δm_crowd` y halos `≤ 30″`), AllWISE, 10,5 años de NEOWISE-R (`12,450` `≥ 6` visitas), ZTF DR dual sin recorte (`4,402` analizadas, `0` errores) y validación post-ciega frente a **AAVSO VSX (`7,749` independientes)** y **OGLE-IV OCVS (`13,484`)**. *Alcance:* `B1` es un nivel de **selección de objetivos**, no una certificación individual de distancia ni una calibración directa de `H0`.

- **`B1` (Selección oro escalera cósmica):** **`12,790`** (`66.1%`; `8,685` con residuo Leavitt y `4,105` sin distancia evaluable; `DCEP` LMC mediana `-0.008 mag`, `MAD` centrada `0.051 mag` / `1,4826×MAD = 0.076 mag`; `1O/2O` corregidas de `-0,480` a **`-0.009 mag`**). Se entrega aparte la lista prioritaria post-ciega [`c027_b1_followup_priorities.csv`](../data/processed/c027_b1_followup_priorities.csv) (`160` fuentes de `B1`: `29` alertas NSS adicionales + `131` cruces estrechos `≤ 0,3″` con otras familias en OGLE-IV).
- **`B2` (Binarias / congestionadas):** **`5,180`** (`26.8%`; distingue `933` ajustes `Pulsation` no binarios y `76` `SB1` en `P_puls` de `175` candidatas orbitales pre-veto / `169` en `B2`, `549` pares astrométricos y `4,289` casos con `Δm_crowd ≥ 0,05 mag` hasta `ΔG ≤ 6,0 mag`, `+51` transiciones desde `B1` respecto al corte de `4,5 mag`; incluye períodos suplementarios para `FF Aql` y `S Sge`).
- **`B3` (Reclasificación / doble `vari_rrlyrae` / LPV):** **`708`** (`514` solapamientos RR Lyrae, `113` `T2CEP P > 70 d` en transición LPV y `79` saltos de rama Leavitt).
- **`B4` (Calidad límite / riesgo EB/ROT / verificación de pertenencia):** **`514`** (incluye **`DF Hyi` / `4698416118397803776`** rescatada de `B5` por residuo negativo `-3,893 mag` en el cono de la SMC).
- **`B5` (Refutadas de alta pureza):** **`147`** (`85` artefactos fotométricos de ángulo de barrido Holl+23 — `46` sin ZTF austral, documentando `OGLE-SMC-CEP-3071` —, `47` enanas de primer plano `+3,6..+11,2 mag` bajo la ley de Leavitt con `RUWE < 1,4`, eclipsantes DR4/ZTF `2× P` y mezclas `< 0,5″`; en `qso_candidates`, `97/97` analizadas en ZTF son variables: `90` con período compatible y `7` sin coincidencia).
