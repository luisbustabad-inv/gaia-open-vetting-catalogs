# Color #27 — All-Sky Multi-Survey & Cosmic-Distance-Ladder Audit of Gaia DR4 Cepheids (`gaiadr4.vari_cepheid`, v1.0)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))  
**Date:** 2026-12-31 · **License:** Code (`src/`, `tests/`) MIT · Data, report & figures CC-BY 4.0

---

## Executive Summary (English)

This catalog presents the first complete, strictly blind (zero VSX / OGLE-IV leakage), multi-survey cosmic-distance-ladder audit of **all `N = 19,339` unique sources** in `gaiadr4.vari_cepheid` (**14,839** `DCEP`, **3,119** `T2CEP`, **1,381** `ACEP`; environments: `9,425` Milky Way / field, `5,025` LMC, `4,889` SMC; `21` `in_gaia_source=False` orphans rescued). We integrate 24 Gaia DR4 companion tables (explicitly separating Gaia's `nss_two_body_orbit` radial **`Pulsation`** fits from genuine binary Cepheid orbits), `<=30"` Gaia DR3 neighbor cones quantifying exact `<=2.5"` Leavitt-law crowding bias `Delta m_crowd`, AllWISE (`13,099`), 10.5-yr NEOWISE-R (`12,450` >=6 visits, `W1 < 7.0` guard), unclipped dual-band SNAD ZTF DR curves (`4,402` analyzed, `0` errors, `y_rel` OID-aligned, Gaia-protected `O(log N)` alias mask, chromatic `A_g/A_r` & `2x P` even/odd EB vetting), and dual independent post-blind validation against **AAVSO VSX (`7,749`)** and **Warsaw OGLE-IV OCVS (`13,484`)**.

### Blind 5-Bucket Classification (`N = 19,339`)

| Final Bucket | Count | % |
|---|---:|---:|
| `B1_CLEAN_GOLD_DISTANCE_LADDER_CEPHEID` | **12,841** | 66.4% |
| `B2_BINARY_OR_CROWDED_CEPHEID` | **5,129** | 26.5% |
| `B3_RECLASSIFY_MODE_TYPE_OR_RRLYR_OVERLAP` | **708** | 3.7% |
| `B4_BORDERLINE_QUALITY_OR_LOW_AMP_CANDIDATE` | **513** | 2.7% |
| `B5_REFUTED_EB_ROTATOR_BLEND_PL_OUTLIER_OR_SPURIOUS` | **148** | 0.8% |

![Color #27 5-bucket and Trap #27 forensics](../figures/fig1_dr4_cepheid_5bucket_and_trap27.png)

---

## Trap #27 — Distance-Ladder Failure Modes Inside `gaiadr4.vari_cepheid`

1. **NSS `Pulsation` vs. True Binary Cepheids:** `1,191` Cepheids appear in `gaiadr4.nss_two_body_orbit`, of which **`933`** are single-star radial `Pulsation`/`PulsationScanAngleK1` fits (NOT binaries!), **`169`** are genuine binary orbits (`Orbital`, `AstroSpectroSB1`, `SB1` with `P_orb != P_puls`), and **`7`** are `EclipsingBinary` impostors. Combined with `27` DR4 Cepheid RV orbits (`source_orbital_period`), `19` astrometric accelerations, `32` VIMs, `549` astrometric-only scan-angle unresolved pairs, and high-`RUWE` / crowded systems, **`5,129`** real Cepheids sit in `B2` (valuable mass benchmarks that bias `H0` if mixed unflagged into `B1`).
2. **Space-Resolved Gaia `0.1"` G PSF vs. `2.5"` BP/RP Crowding & Ground Seeing Halos:** **`4,234`** Cepheids have `>= 0.05 mag` DR3 flux contamination inside Gaia's `<= 2.5"` BP/RP prism aperture (`1,130` severe `>= 0.35 mag`, routed to **`B2`** because Gaia's `0.1"` G PSF still cleanly resolves 99% of real OGLE Cepheids at `0.5"-2.5"`, reserving `B5` strictly for extreme `<= 0.5"` blends), while `3,917` non-saturating `2.5"-30"` neighbors are preserved in `halo_reason` as ground-based seeing advisories (`14` comoving physical wide pairs).
3. **Leavitt PL Calibration, Nonlinear MW Extinction & Foreground-Dwarf Impostors:** Anchored to the LMC Ripepi+23 Wesenheit ridge (`W_G = G - 1.90*(BP-RP)`), `B1` Classical `DCEP` achieves LMC residual **`-0.012 mag`** (`MAD = 0.080 mag`), SMC **`-0.033 mag`**, and Milky Way **`-0.123 mag`** after accounting for the empirical nonlinear `G`-band extinction drop (`R_W = 1.90 -> 1.52` in reddened Galactic-disk Cepheids). Requiring clean `RUWE < 1.4` isolates **`48`** catastrophic foreground-dwarf/RS CVn/EB impostors (`+4 to +20 mag` too faint — including ~20 foreground disk dwarfs that also fooled OGLE-IV/VSX!), while **`79`** sit on a different Cepheid ridge (`DCEP <-> T2CEP/ACEP`), **`364`** appear in `gaiadr4.vari_rrlyrae` (`+150` additional `vari_classifier_result = RR`, `514` unique), and **`113`** `T2CEP` with `P > 70 d` overlap the LPV/SR/RV Tau regime (`B3`).
4. **Gaia `46.8 d` Photometric Scan-Angle Fake Epidemic & Trap #7 `qso_candidates` Explosion:** Separating Holl+23 **photometric** scan-angle artefacts (`phot_red_chi2 <= 25`, **`85`** refuted in `B5`, 99% unmatched in OGLE and clustered near Gaia's `~46.8 d` scan-law precession alias) from **astrometric-only** scan-angle unresolved pairs (`549` in `B2`, 79% confirmed OGLE Cepheids) prevents hundreds of false refutations. Likewise, **`1,432`** `vari_cepheid` stars appear in `gaiadr4.qso_candidates` (`167` labeled `quasar` with `P_QSO >= 0.95`), yet **97/97 ZTF-analyzed high-probability entries are real periodic pulsators** (0 quasars — Trap #7!). Across `4,402` ZTF-analyzed stars (`4,398` confirmed variable, `4,019` exact `1x` Gaia period matches, `0` flat refutations), `4` show `>= 4.5sigma` even/odd eclipse depth asymmetry at `2 * P_Gaia` (`0.8 <= P <= 12 d`).

![Leavitt PL and Crowding Bias](../figures/fig2_leavitt_pl_and_crowding_bias.png)

### Refutation Reasons (`B5`) & Binary/Crowding Reasons (`B2`)

| `B5` Refutation Reason | Count |
|---|---:|
| `SPURIOUS_PHOT_SCANANGLE_HOLL23` | 85 |
| `LEAVITT_PL_SEVERE_OUTLIER` | 48 |
| `GAIA_DR4_ECLIPSING_BINARY` | 9 |
| `ZTF_2X_EVEN_ODD_ECLIPSER` | 4 |
| `MC_FOREGROUND_INTERLOPER` | 3 |
| `UNBOUND_RESOLVED_PAIR` | 2 |
| `SUB_HALF_ARCSEC_OPTICAL_BLEND` | 2 |

| `B2` Binary / Crowding Reason (Top 12) | Count |
|---|---:|
| `CROWDING_BIAS_LEAVITT_GE_0P05MAG` | 3,069 |
| `SEVERE_CROWDING_BIAS_2P5ARC_GE_0P35MAG` | 1,098 |
| `ASTROMETRIC_SCANANGLE_UNRESOLVED_PAIR` | 544 |
| `HIGH_RUWE_ASTROMETRIC_BINARY` | 402 |
| `ZTF_CHROMATIC_BLUE_COMPANION_DILUTION` | 300 |
| `NSS_BINARY_Orbital` | 96 |
| `RESOLVED_PHYSICAL_COMPANION_2P5ARC` | 63 |
| `NSS_BINARY_SB1` | 57 |
| `NSS_VIM_BINARY` | 31 |
| `GAIA_CEPHEID_RV_ORBIT` | 27 |
| `NSS_ASTROMETRIC_ACCELERATION` | 18 |
| `NSS_BINARY_OrbitalPoorlyConstrained` | 11 |

![ZTF Chromatic and Hertzsprung R21](../figures/fig3_ztf_chromatic_and_hertzsprung_r21.png)

---

## Dual Independent Post-Blind Validation: AAVSO VSX (`N = 7,749`) & OGLE-IV OCVS (`N = 13,484`)

### AAVSO VSX Independent Matrix (excluding `9,337` Gaia-derived rows)

| VSX Group | Total | B1 (Gold) | B2 (Bin./Crowd.) | B3 (Reclass/RRL) | B4 (Bord.) | B5 (Refuted) |
|---|---:|---:|---:|---:|---:|---:|
| `CEP_CLASSICAL` | 4,548 | 3,616 | 860 | 38 | 26 | 8 |
| `CEP_TYPE2` | 1,657 | 956 | 578 | 30 | 76 | 17 |
| `RRLYRAE` | 535 | 236 | 44 | 246 | 8 | 1 |
| `VAR_OTHER` | 358 | 233 | 62 | 48 | 14 | 1 |
| `CEP_ANOMALOUS` | 197 | 166 | 22 | 5 | 3 | 1 |
| `EB_IMPOSTOR` | 170 | 91 | 26 | 13 | 36 | 4 |
| `ROT_YSO_IMPOSTOR` | 163 | 93 | 42 | 10 | 15 | 3 |
| `LPV_IMPOSTOR` | 108 | 42 | 11 | 52 | 3 | 0 |
| `NONE` | 8 | 5 | 2 | 1 | 0 | 0 |
| `DSCT_OTHER_PULS` | 5 | 4 | 1 | 0 | 0 | 0 |

### Warsaw OGLE-IV OCVS Matrix (`LMC + SMC + GD + BLG`)

| OGLE-IV Class | Total | B1 (Gold) | B2 (Bin./Crowd.) | B3 (Reclass/RRL) | B4 (Bord.) | B5 (Refuted) |
|---|---:|---:|---:|---:|---:|---:|
| `CEP` | 11,171 | 7,784 | 3,303 | 46 | 24 | 14 |
| `T2CEP` | 1,716 | 935 | 655 | 11 | 99 | 16 |
| `ACEP` | 233 | 179 | 54 | 0 | 0 | 0 |
| `RRLYR` | 183 | 65 | 34 | 81 | 2 | 1 |
| `ECL` | 165 | 65 | 43 | 5 | 49 | 3 |
| `DSCT` | 15 | 5 | 1 | 1 | 8 | 0 |
| `LPV` | 1 | 0 | 0 | 1 | 0 | 0 |

![Post-blind VSX and OGLE-IV matrices](../figures/fig4_post_blind_vsx_and_ogle4_validation.png)

## Top 15 Brightest Binary / Orbital Cepheid Benchmarks (`B2`)

| `source_id` | Type | G | P_puls (d) | NSS Type | P_NSS (d) | P_CepRV (d) | VSX |
|---|---|---:|---:|---|---:|---:|---|
| `4514145288240593408` | DCEP | 5.17 | 4.471 | - | - | - | FF Aql |
| `1820309639468685824` | DCEP | 5.42 | 8.382 | - | - | - | S Sge |
| `541716257882226560` | DCEP | 5.75 | 1.949 | Pulsation | 1.9 | - | SU Cas |
| `1964855904803120640` | DCEP | 5.75 | 3.333 | Orbital | 1963.3 | 1935.1 | V1334 Cyg |
| `5873984023533350400` | DCEP | 5.80 | 5.275 | - | - | - | AX Cir |
| `5855852527008107008` | DCEP | 5.90 | 9.660 | Orbital | 505.3 | - | S Mus |
| `5855468247702904704` | DCEP | 6.13 | 7.510 | - | - | - | R Mus |
| `3324535073449061504` | DCEP | 6.15 | 27.046 | - | - | - | T Mon |
| `4207681367143932800` | DCEP | 6.20 | 7.024 | - | - | - | U Aql |
| `6054829806275577216` | DCEP | 6.33 | 6.733 | - | - | - | T Cru |
| `5952775576537356544` | DCEP | 6.40 | 6.797 | Orbital | 1347.1 | - | V0636 Sco |
| `5868451040520413184` | DCEP | 6.46 | 5.624 | - | - | - | V0659 Cen |
| `6054935874795049216` | DCEP | 6.57 | 5.826 | Orbital | 238.6 | - | R Cru |
| `1825621002188696448` | DCEP | 6.62 | 7.990 | Orbital | 3241.1 | - | U Vul |
| `2031776202613700480` | DCEP | 6.72 | 3.846 | Orbital | 550.2 | - | SU Cyg |

---

## Resumen Ejecutivo (Español)

Primera auditoría forense completa, **100 % ciega (sin fuga de VSX ni OGLE-IV)** y multi-survey de las **`19,339` fuentes únicas** de `gaiadr4.vari_cepheid` (**14,839** `DCEP`, **3,119** `T2CEP`, **1,381** `ACEP`; `9,425` Vía Láctea/campo, `5,025` LMC, `4,889` SMC). Integro 24 tablas compañeras de DR4, conos Gaia DR3 `<=30"` con sesgo fotométrico exacto `Delta m_crowd` sobre la ley de Leavitt, AllWISE, 10.5 años de NEOWISE-R (`12,450` >=6 visitas), ZTF DR dual (`4,402` analizadas, `0` errores) y validación independiente post-ciega doble contra **AAVSO VSX (`7,749`)** y **OGLE-IV OCVS (`13,484`)**.

- **`B1` (Oro escalera cósmica):** **`12,841`** (`66.4%`; residuo Leavitt `DCEP` en LMC `-0.012 mag`, `MAD = 0.080 mag`).
- **`B2` (Binarias / congestionadas):** **`5,129`** (`26.5%`; separa `933` ajustes `Pulsation` no binarios de `169` órbitas binarias NSS reales, `549` pares sub-arcsec astrométricos y `4,234` casos con `Delta m_crowd >= 0.05 mag` en `<=2.5"`).
- **`B3` (Reclasificación / doble `vari_rrlyrae` / LPV):** **`708`** (`364` `vari_rrlyrae` + `150` adicionales `clf=RR` = `514` únicas, `113` `T2CEP P>70 d` en transición LPV y `79` saltos de rama Leavitt).
- **`B4` (Calidad límite / riesgo EB/ROT simétrico en `T2CEP`):** **`513`**.
- **`B5` (Refutadas de alta pureza):** **`148`** (`85` artefactos fotométricos de ángulo de barrido Holl+23 centrados en el alias de `46.8 d`, `48` enanas/RS CVn de primer plano `+4..+20 mag` bajo la ley de Leavitt con `RUWE < 1.4`, eclipsantes DR4/ZTF `2x P` y mezclas `<0.5"`; se evita el falso veto de las `1,432` cefeidas listadas por error en `qso_candidates`, Trampa #7).
