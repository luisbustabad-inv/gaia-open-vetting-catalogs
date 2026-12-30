# Color #26 — All-Sky Audit of Gaia DR4 Variability-Induced Movers (`gaiadr4.nss_vim_fl`, v1.0)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))  
**Date:** 2026-12-30 · **License:** Code (`src/`, `tests/`) MIT · Data, report & figures CC-BY 4.0

---

## Executive Summary (English)

This catalog presents the first complete, strictly blind (zero VSX leakage), multi-survey forensic audit of **all `N = 3,775` unique sources** in the new Gaia DR4 table `gaiadr4.nss_vim_fl` (**2,841** stationary `VIMF` + **934** linear-derivative `VIML` solutions). We cross-audit 27 Gaia DR4 companion tables (including both primary and secondary roles in `nss_resolved_pair`), `<=30"` Gaia DR3 neighbor cones with **VIM vector position-angle alignment** (`|Delta PA mod 180 deg|`), AllWISE, 10.5-yr NEOWISE-R (`3,236` sources with >=6 visits), unclipped dual-band SNAD ZTF DR curves (`1,878` analyzed, `0` download errors, `HMJD_UTC -> BJD_TDB`), and independent post-blind AAVSO VSX validation (`3,317` independent matches).

### Blind 5-Bucket Classification (`N = 3,775`)

| Final Bucket | Count | % |
|---|---:|---:|
| `CONFIRMED_HIERARCHICAL_TRIPLE_EB_VIM` | **2,581** | 68.4% |
| `CLEAN_PULSATOR_OR_LPV_BINARY_VIM` | **117** | 3.1% |
| `CLEAN_OTHER_OR_YSO_VARIABLE_VIM` | **163** | 4.3% |
| `RESOLVED_WIDE_OR_BORDERLINE_QUALITY_VIM` | **757** | 20.1% |
| `REFUTED_OPTICAL_BLEND_HALO_SPURIOUS_OR_UNBOUND` | **157** | 4.2% |

Clean physical VIM candidates (`B1 + B2 + B3`): **`2,861`** (**`294`** unlisted in independent VSX).

![Color #26 5-bucket and Trap #26 forensics](../figures/fig1_dr4_vim_5bucket_and_trap26.png)

---

## Trap #26 — Failure Modes & Schema Caveats Inside `gaiadr4.nss_vim_fl`

1. **85.5% Eclipsing-Binary Dominance:** `3,229 / 3,775` (`85.5%`) VIMs are in `vari_eclipsing_binary` (predominantly unresolved hierarchical triples where an inner EB shifts the photocentre toward a constant third star — or optical field blends mimicking triples).
2. **Sub-Arcsec IPD Alignment vs. Close Optical Blends & `nss_resolved_pair` Schema Trap:** For strong-IPD VIMs (`ipd_gof_harmonic_amplitude >= 0.20`, `N = 734`), the VIM vector aligns tightly with Gaia's PSF elongation axis (**median `|Delta PA mod 180 deg| = 4.7 deg`**; `6.6 deg` across all `N = 918` with `amp >= 0.05`). Meanwhile `69` sources have a kinematically unbound DR3 neighbor within `<=2.5"` (`Delta G <= 4.0`, `23` PA-aligned within `<=25 deg`), and `10` additional ambiguous-kinematics `<=2.5"` blends (PA-aligned or `Delta G <= 2.5`) are quarantined into `B4`. Critically, `gaiadr4.nss_resolved_pair` (`N = 204`: `91` `BOUND_FIXED`, `70` `BOUND_LINEAR`, `23` `UNBOUND_OPTICAL`) stores `separation` in **milliarcseconds** (`1,070-3,959 mas` = `1.07"-3.96"`) and `physical_flags` as a **multi-element per-parameter boolean tuple** (not a scalar physicality flag), with uniform `|Delta PA|` (median `44.8 deg`) because those wide `>1"` resolved pairs are predominantly outer hierarchical companions rather than the sub-arcsec VIM star!
3. **Scan-Angle Spurious VIMs (Holl+23 / Trap #22 Guard):** Applying the mandatory `red_chi2 <= 25` guard prevents false refutation of real high-amplitude Miras/YSOs (e.g., `IQ Tau`, `UW Vul` with `phot_g_scanangle_red_chi2 = 717-74,037`) and isolates **`4`** genuine low-`chi2` scan-angle spurious VIMs (`phot=0`, `astro=4`).
4. **Wing/Halo Glare vs. Faint-Neighbor & Physical-Wide False Vetoes:** `107` sources have genuine `6"-30"` wing/halo glare (`20` rescued as comoving physical wide companions; `87` refuted in `B5`). Naive `<=2.5"` cuts without brightness contrast would over-flag `444` targets with faint `Delta G > 4` background stars or `NaN`-mag neighbors (`UNKNOWN_NEIGHBOR_DATA`).
5. **VIML Keplerian Bound-Orbit Limit & Short-Timescale Linear Breakdown (`N = 934`):** `790` have `dD` `SNR >= 5` (`200` at `SNR >= 10`). **100% (`934/934`)** satisfy the model-independent conservative `3sigma` Keplerian bound-orbit mass limit (`max M_vim_min_3sig = 1.46 Msun`, `max M_vim_min = 10.37 Msun`, recovering the famous O-type triple `MY Ser / HD 167971` at `psi = 85.4 deg`, `M_min = 8.26 Msun`), while **`140`** have short VIM evolution timescales (`tau_VIM = D/dD < 1.0 yr` at `SNR >= 5`) where Gaia's 5.5-yr linear Taylor expansion breaks down and requires full orbital refitting.
6. **Cross-Table Anomalies & Trap #7 in DR4:** `1` source (`2822460062333791872`) is flagged `phot_variable_flag = NON_VARIABLE` inside a variability-induced mover table (one of only `3` out of `1,878` ZTF-analyzed stars not passing formal ZTF variability thresholds, with OID-aligned `std_g = 0.020 mag` over `2,740` ZTF epochs); `977` carry NSS `flags = 1`; **all `17/17`** `qso_candidates` are Galactic stars with `parallax/error >= 12.1` (confirming Trap #7 in DR4, including Be/GCAS star `3370028397839897728` with `classprob_quasar = 0.999` at `14.5sigma` parallax!); `147` overlap `nss_masses` (`20` with `m2_lower >= 1.2 Msun`, `18` Planck glare-vetoed at `F2/F1 < 1.0`).

![VIML Keplerian mass and PA alignment](../figures/fig2_viml_keplerian_mass_and_pa_alignment.png)

### Refutation Reasons in `B5` (Non-Mutually-Exclusive)

| Veto Reason | Count |
|---|---:|
| `BRIGHT_HALO_GLARE` | 87 |
| `CLOSE_UNBOUND_PSF_BLEND` | 40 |
| `CLOSE_PA_ALIGNED_OPTICAL_BLEND` | 20 |
| `UNBOUND_RESOLVED_PAIR` | 8 |
| `SPURIOUS_SCANANGLE_VIM` | 4 |
| `NON_VARIABLE_HOST` | 1 |

### Chromatic ZTF Dilution & CMD

Dual-band ZTF light curves (`1,878` analyzed, `1,875` variability confirmed, `0` flat refutations, `1,592` matching Gaia periods) directly separate hot-variable + red-companion systems (`A_g/A_r > 1.30`) from red-variable (LPV/Mira/YSO) + hot-companion candidates (`A_g/A_r < 0.77`, incl. symbiotic binaries).

![CMD and ZTF chromatic dilution](../figures/fig3_chromatic_ztf_dilution_and_hr_cmd.png)

---

## Independent Post-Blind AAVSO VSX Validation (`N = 3,317`)

| VSX Group | Total | B1 (Triple EB) | B2 (Puls/LPV) | B3 (Other/YSO) | B4 (Resolv./Bord.) | B5 (Refuted) |
|---|---:|---:|---:|---:|---:|---:|
| `EB_EA_EB_EW` | 2,649 | 2,128 | 2 | 6 | 441 | 72 |
| `VAR_OTHER` | 285 | 168 | 13 | 23 | 64 | 17 |
| `YSO_ROT_BE` | 155 | 7 | 4 | 85 | 55 | 4 |
| `PULS_RRL_CEP_DSCT` | 147 | 21 | 79 | 7 | 35 | 5 |
| `PULS_LPV_MIRA` | 70 | 2 | 12 | 7 | 46 | 3 |
| `CV_SYST_NOVA` | 6 | 0 | 0 | 1 | 4 | 1 |
| `NONE` | 5 | 1 | 0 | 1 | 2 | 1 |

* `VSX_INDEPENDENT` EB recall in clean (`B1+B2+B3`): **`2136 / 2649`** (`2128` specifically in `B1`).
* `VSX_GAIA_DERIVED` entries excluded from independent validation metrics: `301`.

![Galactic sky map and VSX validation](../figures/fig4_sky_distribution_and_vsx_validation.png)

## Top 15 Clean `VIML` Orbital Hierarchical Triples (`B1`)

| `source_id` | G | D (mas) | dD (mas/yr) | dD SNR | M_min,3sig (Msun) | ZTF Chromatic | VSX |
|---|---:|---:|---:|---:|---:|---|---|
| `1063855805717090560` | 12.55 | 4.77 | 2.53 | 48.4 | 0.008 | ACHROMATIC_OR_EQUAL_COLOR | NSVS 2546744 |
| `5619861077848482432` | 12.62 | 5.36 | 0.80 | 22.8 | 0.009 | ACHROMATIC_OR_EQUAL_COLOR | - |
| `2964541703655812992` | 13.07 | 15.59 | 2.34 | 20.8 | 0.056 | ACHROMATIC_OR_EQUAL_COLOR | SSS_J053431.2-223832 |
| `2048802037046624256` | 12.85 | 6.87 | 0.40 | 9.2 | 0.092 | ACHROMATIC_OR_EQUAL_COLOR | HAT 199-39628 |
| `5594119315927170176` | 11.22 | 9.69 | 1.64 | 22.7 | 0.633 | NO_DUAL_BAND | ASAS J075704-3327.2 |
| `3487050416814337920` | 13.30 | 10.05 | 1.40 | 12.7 | 0.022 | ACHROMATIC_OR_EQUAL_COLOR | ASAS J115402-2723.9 |
| `5542452469957641600` | 12.56 | 4.74 | 1.01 | 31.6 | 0.090 | NO_DUAL_BAND | GDS_J0836048-352448 |
| `1720155984259853184` | 13.25 | 3.87 | 0.44 | 14.5 | 0.019 | ACHROMATIC_OR_EQUAL_COLOR | NSVS 908329 |
| `5816838727709168128` | 13.24 | 6.95 | 0.35 | 6.7 | 0.001 | NO_DUAL_BAND | WISE J170445.3-644453 |
| `848085586594234752` | 13.71 | 8.87 | 0.54 | 6.2 | 0.006 | ACHROMATIC_OR_EQUAL_COLOR | V0337 UMa |
| `2072299700058096768` | 14.71 | 6.99 | 0.91 | 13.8 | 0.074 | ACHROMATIC_OR_EQUAL_COLOR | WISE J195726.3+375153 |
| `1103199153555929728` | 13.76 | 10.77 | 0.74 | 10.3 | 0.068 | ACHROMATIC_OR_EQUAL_COLOR | WISE J065002.5+680449 |
| `4566122054711524096` | 14.33 | 4.86 | 1.04 | 17.8 | 0.030 | ACHROMATIC_OR_EQUAL_COLOR | LINEAR 19358765 |
| `1383204426815673728` | 13.47 | 5.21 | 0.74 | 12.6 | 0.013 | ACHROMATIC_OR_EQUAL_COLOR | NSVS 5229062 |
| `5588421509224768512` | 12.98 | 4.53 | 0.76 | 19.7 | 0.020 | NO_DUAL_BAND | ASAS J074154-3511.5 |

## Top 10 PA-Aligned Close Unbound Optical Blends Caught (`B5`)

| `source_id` | Contaminant DR3 | Sep | G_nb | |Delta PA| | VSX |
|---|---|---:|---:|---:|---|
| `4064151600353075840` | `4064151600318780800` | 2.38" | 17.45 | 0.0 deg | OGLE-BLG-ECL-249177 |
| `5242059884625695744` | `5242059884625695616` | 2.38" | 16.75 | 0.3 deg | IL Car |
| `5967421243165811328` | `5967421243195110912` | 1.00" | 16.07 | 1.4 deg | [HHR2012] J164935.4-435342 |
| `1826774149374342144` | `1826774149335816448` | 1.93" | 16.44 | 2.3 deg | Gaia DR3 1826774149374342144 |
| `1861782118545270528` | `1861782118545270400` | 2.28" | 18.74 | 2.4 deg | ZTF J202624.77+304856.2 |
| `2628044656826813952` | `2628044656826814080` | 2.49" | 17.27 | 3.7 deg | V0516 Aqr |
| `4253079583801247872` | `4253079583801247488` | 2.47" | 16.56 | 5.0 deg | GDS_J1839056-061150 |
| `5852828320337939840` | `5852828320275663616` | 1.78" | 18.21 | 6.0 deg | GDS_J1413273-643631 |
| `5876060893578968576` | `5876060897949615616` | 1.65" | 14.58 | 7.9 deg | GDS_J1524486-591600 |
| `5933500759785552384` | `5933500759696045568` | 1.26" | 16.84 | 8.3 deg | ASASSN-V J162915.51-540245.2 |

---

## Resumen Ejecutivo (Español)

Primera auditoría forense completa, **100 % ciega (sin fuga de VSX)** y multi-survey de las **`3,775` fuentes únicas** de la nueva tabla `gaiadr4.nss_vim_fl` de Gaia DR4 (**2,841** `VIMF` estacionarias + **934** `VIML` con derivada temporal del fotocentro). Integro 27 tablas compañeras de DR4 (incluyendo ambos roles en `nss_resolved_pair`), conos Gaia DR3 `<=30"` con alineación angular del vector VIM, AllWISE, 10.5 años de NEOWISE-R (`3,236` con >=6 visitas), ZTF DR dual sin recorte (`1,878` analizadas, `0` errores) y validación independiente post-ciega con AAVSO VSX (`3,317`).

- **Limpias (`B1+B2+B3`):** **`2,861`** (`B1=2,581` triples eclipsantes, `B2=117` pulsantes/LPV binarias, `B3=163` otras/YSO; **`294`** no listadas en VSX independiente).
- **Resueltas / calidad límite (`B4`):** **`757`**.
- **Refutadas (`B5`):** **`157`** (halos `6"-30"`, mezclas ópticas no ligadas `<=2.5"`, `spurious_signal` por ángulo de barrido, pares resueltos no ligados y la anomalía `NON_VARIABLE`; **0** `VIML` hiperbólicas y **0** cuásares reales).
- **Hallazgo central (Trampa #26):** El **`85.5%`** (`3,229/3,775`) son eclipsantes (`vari_eclipsing_binary`); la fase armónica IPD confirma la dirección del vector VIM con **mediana `|Delta PA mod 180 deg| = 4.7 deg`** (`IPD amp >= 0.2`, `N = 734`), mientras el **100 %** de los `934` `VIML` cumplen la cota inferior kepleriana a `3sigma` (incluyendo la triple tipo O **`MY Ser`**, con `140` en régimen de ruptura lineal `tau < 1 año`).
