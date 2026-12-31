# Color #26 — All-Sky Audit of Gaia DR4 Variability-Induced Movers (`gaiadr4.nss_vim_fl`, v1.0)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))  
**Date:** 2026-12-31 · **License:** Code (`src/`, `tests/`) MIT · Data, report & figures CC-BY 4.0

---

## Executive Summary (English)

This catalog presents the first complete, strictly blind (zero VSX leakage), multi-survey forensic audit of **all `N = 3,775` unique sources** in the new Gaia DR4 table `gaiadr4.nss_vim_fl` (**2,841** stationary `VIMF` + **934** linear-derivative `VIML` solutions). We cross-audit 28 Gaia DR4 companion extractions (including both primary and secondary roles in `nss_resolved_pair`, `nss_two_body_orbit_supp`, and full DR4 `correlations`), `<=30"` Gaia DR3 neighbor cones with **VIM vector position-angle alignment** (`|Delta PA mod 180 deg|`), AllWISE, 10.5-yr NEOWISE-R (`3,236` sources with >=6 visits), unclipped dual-band SNAD ZTF DR curves (`1,878` analyzed, `0` download errors, `HMJD_UTC -> BJD_TDB`), and independent post-blind AAVSO VSX validation (`3,317` independent matches).

### Blind 5-Bucket Classification (`N = 3,775`)

| Final Bucket | Observational Interpretation | Count | % |
|---|---|---:|---:|
| `CONFIRMED_HIERARCHICAL_TRIPLE_EB_VIM` | Eclipsing-binary hierarchical-triple candidates (`2,556` in `vari_eb`/NSS + `25` `clf=ECL` only) | **2,581** | 68.4% |
| `CLEAN_PULSATOR_OR_LPV_BINARY_VIM` | Pulsator / LPV VIM binary candidates | **117** | 3.1% |
| `CLEAN_OTHER_OR_YSO_VARIABLE_VIM` | Other / YSO variable VIM candidates | **163** | 4.3% |
| `RESOLVED_WIDE_OR_BORDERLINE_QUALITY_VIM` | Resolved pairs, uncertain-kinematics blends, or borderline quality | **762** | 20.2% |
| `REFUTED_OPTICAL_BLEND_HALO_SPURIOUS_OR_UNBOUND` | Refuted optical blends, bright halos, spurious scan-angle, or `NON_VARIABLE` | **152** | 4.0% |

Clean VIM candidates (`B1 + B2 + B3`): **`2,861`**, of which **`296`** lack independent VSX validation under this catalog's criterion (**`206`** have Gaia-named VSX entries and **`90`** have no VSX match). Note that a VIM photocentre shift confirms additional light displaced from an eclipsing/variable component, making `B1` a high-value **candidate list** for hierarchical triples; physical separation and gravitational binding require spectroscopic or high-angular-resolution follow-up.

![Color #26 5-bucket and Trap #26 forensics](../figures/fig1_dr4_vim_5bucket_and_trap26.png)

---

## Trap #26 — Failure Modes & Schema Caveats Inside `gaiadr4.nss_vim_fl`

1. **85.5% Eclipsing-Binary Dominance (`B1` Candidate Provenance):** `3,229 / 3,775` (`85.5%`) VIMs appear in `vari_eclipsing_binary`. Inside `B1` (`2,581`), **`2,556`** have explicit Gaia `vari_eclipsing_binary` / NSS EB solutions while **`25`** enter solely via `vari_classifier_result` (`ECL`, `P >= 0.70`) — tracked explicitly in `b1_eb_evidence_source` (`CLASSIFIER_ECL_ONLY`) to prioritize light-curve and spectroscopic checks.
2. **Sub-Arcsec IPD Alignment vs. Close Blends & `nss_resolved_pair` Schema Trap:** For strong-IPD VIMs (`ipd_gof_harmonic_amplitude >= 0.20`, `N = 734`), the VIM vector aligns tightly with Gaia's PSF elongation axis (**median `|Delta PA mod 180 deg| = 4.7 deg`**; `6.6 deg` across all `N = 918` with `amp >= 0.05`). Meanwhile **`62`** sources have a DR3 neighbor within `<=2.5"` (`Delta G <= 4.0`) with **explicit kinematic disagreement** (`21` PA-aligned within `<=25 deg`), while **`20`** additional close `<=2.5"` neighbors with indeterminate or incomplete DR3 astrometry (including `<=2.0"`, `Delta G <= 3.0` uncertain-kinematics pairs) are quarantined into `B4` (`CLOSE_AMBIGUOUS_NEIGHBOR_BLEND`, with culprit ID saved in `ambiguous_blend_sid`). Bound-pair protection (`blend_is_bound_rp`) verifies exact partner ID match against `nss_rp_partner_dr3_sid` so an unrelated neighbor at a similar separation is never exonerated. Critically, `gaiadr4.nss_resolved_pair` (`N = 204`: `91` `BOUND_FIXED`, `70` `BOUND_LINEAR`, `23` `UNBOUND_OPTICAL`) and `gaiadr4.dr3_neighbourhood.angular_distance` both store angular separations in **milliarcseconds** (converted to true arcsec here: `dr3_match_sep_arcsec` median `0.000067"`, max `0.001546"`; `nss_rp_sep_arcsec` `1.070"-3.959"`), and `physical_flags` is a multi-element per-parameter boolean tuple.
3. **Scan-Angle Spurious VIMs (Holl+23 / Trap #22 Guard):** Applying the mandatory `red_chi2 <= 25` guard prevents false refutation of real high-amplitude Miras/YSOs (e.g., `IQ Tau`, `UW Vul` with `phot_g_scanangle_red_chi2 = 717-74,037`) and isolates **`4`** genuine low-`chi2` astrometric scan-angle alerts (`phot=0`, `astro=4`).
4. **Wing/Halo Glare vs. `<=2.5"` Neighbor Breakdown:** `107` sources carry `6"-30"` wing/halo glare (`22` comoving wide companions; `85` refuted in `B5`, noting that comoving kinematics does not by itself eliminate photometric contamination). Among the `445` rows with `halo_reason = GAIA_NEIGHBOR_BLEND_2P5ARC`, `309` have a faint brightest culprit (`Delta G > 4`), `129` have `Delta G <= 4` (comoving/resolved/ambiguous/unbound pairs handled explicitly by the close-neighbor rules), and `7` have unknown `G`.
5. **VIML Conservative Mass-Veto Outcome & Linear-Scale Caveat (`N = 934`):** **`0 / 934`** `VIML` solutions trigger the conservative `3sigma` mass veto (`> 25 Msun`, or `> 15 Msun` for `BP-RP > 0.5`), with **`790`** evaluable above the `dD S/N >= 5` signal cut (`200` at `S/N >= 10`) and **`144`** below that signal threshold (`max M_vim_min_3sig = 1.462 Msun`, `max M_vim_min = 10.37 Msun`; e.g., `MY Ser / HD 167971` at `psi = 85.4 deg`, nominal `8.26 Msun`). Passing the conservative veto does **not** prove gravitational binding: under the simple constant-flux model the lower limit scales as `1 / beta^3` with constant-light fraction `beta`. Likewise, **`140`** `VIML` solutions have short linear-change timescales (`tau = D/|dD| < 1.0 yr` at `S/N >= 5`), signaling rapid photocentre variation where a full orbital fit is required.
6. **Cross-Table Anomalies, Covariance Sensitivity & Methodological Notes:**
   - **`NON_VARIABLE` host (`2822460062333791872`):** Flagged `NON_VARIABLE` inside `nss_vim_fl` (refuted in `B5`; Gaia `D` S/N = `0.29`, and ZTF yields `std_g = 0.020 mag` over `2,740` epochs without confirming formal variability).
   - **Trap #7 in DR4 & `nss_masses`:** All **`17/17`** `qso_candidates` are Galactic stars with `plx/err >= 12.1`; `147` overlap `nss_masses` (`20` with `m2_lower >= 1.2 Msun`, `18` Planck glare-vetoed at `F2/F1 < 1.0`); **`2`** sources (`4569960793402141568` `AstroSpectroSB1 P=32.10 d` and `5376245967271638784` `Orbital P=1413.27 d`, both in `B4`) carry supplementary orbits in `nss_two_body_orbit_supp` (`in_nss_two_body_orbit_supp = True`).
   - **Full-covariance S/R (`vim_r_snr_cov`, `dvim_r_snr_cov`):** Published alongside diagonal `vim_r_snr` / `dvim_r_snr` using Gaia DR4 `correlations` (indices 20 & 35). Propagating off-diagonal correlations raises `D S/N >= 5` from `3,363` to `3,430` and `dD S/N >= 5` from `790` to `834` (a sensitivity check shows `73` bucket transitions: `60` entering clean from `B4`, `13` leaving clean to `B4`, and **0 changes in `B5`**).
   - **Gaia `flags == 1` & `B1` sub-tier coverage:** `977` solutions carry `flags = 1` (median `gof = 14.96` vs. `3.64` for `flags != 1`, despite bit 0 being described as a nominal indicator in DR4 docs; our quality rule only penalizes `flags == 1` when `tuwe > 1.35`). Inside `TIER_B1_VIMF_ZTF_OR_RVS`, `VIML` solutions with `dD S/N < 5` fall back to the non-orbital tier and `rvs_var` reflects `num_selected_rv >= 3` coverage rather than significant RV scatter.
   - **ZTF period-match relation & chromatic stability:** Of `1,592` Gaia period matches across `1,878` analyzed ZTF curves (`1,875` confirmed variable, `0` flat refutations), **`50`** are direct `1x` matches, **`1,539`** match at half-period (`0.5x`, expected for symmetric eclipsing binaries), **`3`** at `2x`, `100` disagree, and `186` lack a comparable Gaia period. Split-half chromatic tests show extreme `A_g/A_r` ratios (`>1.30` or `<0.77`) are sensitive to phase coverage and eclipse depth, so `ztf_chromatic_class` serves as an exploratory indicator rather than a standalone temperature measurement.

![VIML Keplerian mass and PA alignment](../figures/fig2_viml_keplerian_mass_and_pa_alignment.png)

### Refutation Reasons in `B5` (Non-Mutually-Exclusive)

| Veto Reason | Count |
|---|---:|
| `BRIGHT_HALO_GLARE` | 85 |
| `CLOSE_UNBOUND_PSF_BLEND` | 38 |
| `CLOSE_PA_ALIGNED_OPTICAL_BLEND` | 19 |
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
| `EB_EA_EB_EW` | 2,649 | 2,127 | 2 | 6 | 444 | 70 |
| `VAR_OTHER` | 285 | 167 | 13 | 23 | 66 | 16 |
| `YSO_ROT_BE` | 155 | 7 | 4 | 85 | 55 | 4 |
| `PULS_RRL_CEP_DSCT` | 147 | 21 | 79 | 7 | 35 | 5 |
| `PULS_LPV_MIRA` | 70 | 2 | 12 | 7 | 46 | 3 |
| `CV_SYST_NOVA` | 6 | 0 | 0 | 1 | 4 | 1 |
| `NONE` | 5 | 1 | 0 | 1 | 2 | 1 |

* `VSX_INDEPENDENT` EB recall in clean (`B1+B2+B3`): **`2135 / 2649`** (`2127` specifically in `B1`).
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
| `1826774149374342144` | `1826774149335816448` | 1.93" | 16.44 | 2.3 deg | Gaia DR3 1826774149374342144 |
| `1861782118545270528` | `1861782118545270400` | 2.28" | 18.74 | 2.4 deg | ZTF J202624.77+304856.2 |
| `2628044656826813952` | `2628044656826814080` | 2.49" | 17.27 | 3.7 deg | V0516 Aqr |
| `4253079583801247872` | `4253079583801247488` | 2.47" | 16.56 | 5.0 deg | GDS_J1839056-061150 |
| `5852828320337939840` | `5852828320275663616` | 1.78" | 18.21 | 6.0 deg | GDS_J1413273-643631 |
| `5876060893578968576` | `5876060897949615616` | 1.65" | 14.58 | 7.9 deg | GDS_J1524486-591600 |
| `5933500759785552384` | `5933500759696045568` | 1.26" | 16.84 | 8.3 deg | ASASSN-V J162915.51-540245.2 |
| `3030659770244444544` | `3030659770244444160` | 2.14" | 18.04 | 9.5 deg | GDS_J0737349-133950 |

---

## Resumen Ejecutivo (Español)

Primera auditoría forense completa, **100 % ciega (sin fuga de VSX)** y multi-survey de las **`3,775` fuentes únicas** de la nueva tabla `gaiadr4.nss_vim_fl` de Gaia DR4 (**2,841** `VIMF` estacionarias + **934** `VIML` con derivada temporal del fotocentro). Integro 27 tablas compañeras de DR4 (incluyendo ambos roles en `nss_resolved_pair`), conos Gaia DR3 `<=30"` con alineación angular del vector VIM, AllWISE, 10.5 años de NEOWISE-R (`3,236` con >=6 visitas), ZTF DR dual sin recorte (`1,878` analizadas, `0` errores) y validación independiente post-ciega con AAVSO VSX (`3,317`).

- **Candidatas limpias (`B1+B2+B3`):** **`2,861`** (`B1=2,581` candidatas a triple eclipsante [`2,556` en `vari_eb`/NSS + `25` solo clasificador `ECL`], `B2=117` pulsantes/LPV binarias, `B3=163` otras/YSO; **`296`** sin validación VSX independiente según el criterio del catálogo: `206` entradas VSX de nombre Gaia y `90` sin coincidencia).
- **Resueltas / mezclas inciertas / calidad límite (`B4`):** **`762`** (incluye `20` mezclas cercanas `<=2.5"` con cinemática indeterminada o incompleta).
- **Refutadas (`B5`):** **`152`** (halos `6"-30"`, `62` mezclas ópticas `<=2.5"` con discrepancia cinemática explícita, `4` alertas astrométricas de barrido, pares resueltos no ligados y la anomalía `NON_VARIABLE`; **0** `VIML` activan el veto de masa y **0** cuásares reales).
- **Hallazgo central (Trampa #26):** El **`85.5%`** (`3,229/3,775`) figuran en `vari_eclipsing_binary`; la fase armónica IPD confirma la dirección del vector VIM con **mediana `|Delta PA mod 180 deg| = 4.7 deg`** (`IPD amp >= 0.2`, `N = 734`); **0 de 934** `VIML` activan el veto conservador de masa a `3sigma` (`790` evaluables a `dD S/R >= 5`, `144` por debajo del corte; `140` con escala lineal `tau < 1 año`); y se publican las S/R con covarianza completa (`vim_r_snr_cov`, `dvim_r_snr_cov`) junto con la relación de periodo ZTF (`50` directos, `1,539` a medio periodo).
