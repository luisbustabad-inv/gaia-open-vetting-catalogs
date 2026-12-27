# Color #21: All-Sky Multi-Survey Audit of All 126 Gaia DR4 Black Hole Candidate Orbits (`v1.0`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))  
**Source catalog:** `gaiadr4.bh_two_body_orbit` (`N = 126` unique `source_id`s: `26` Level 1 `Gaia-BH1..26`, `29` Level 2 unrefuted unnamed, `71` Level 3 officially refuted)  
**License:** MIT (code & tests) · CC-BY 4.0 (catalogs, reports, & figures)

> **CSV Reading Note:** Always load `color21_dr4_bh_master.csv` with `dtype={"source_id": str}` and `keep_default_na=False, na_values=["", "null", "NULL", "nan", "NaN"]` to preserve 19-digit 64-bit Gaia IDs (Trap #11) and legitimate AAVSO VSX `"NA"` Classical Nova tags (Trap #13).

---

## 1. Headline 5-Bucket Breakdown (`N = 126`)

| Final Bucket | Total | Level 1 (`26`) | Level 2 (`29`) | Level 3 (`71`) | Share |
|---|---:|---:|---:|---:|---:|
| `CLEAN_DORMANT_BH_ZTF_VETTED` | **12** | 12 | 0 | 0 | 9.5% |
| `CLEAN_DORMANT_BH_SOUTH_OR_BRIGHT` | **14** | 13 | 1 | 0 | 11.1% |
| `LUMINOUS_HOST_GLARE_OR_MASS_GAP_NEEDING_SPECTRA` | **20** | 1 | 19 | 0 | 15.9% |
| `LPV_PHOTOCENTER_JITTER_EB_OR_TRIPLE_IMPOSTOR` | **8** | 0 | 8 | 0 | 6.3% |
| `GAIA_DR4_REFUTED_OR_SPURIOUS_ORBIT` | **72** | 0 | 1 | 71 | 57.1% |

**Trap #20 Summary (Inside the `55` Unrefuted Level 1 + Level 2 Orbits):**
- Photometrically & glare-unvetoed `M2,lower ≥ 3.0 M☉` dormant BH candidates (Buckets 1 + 2): **`26`** (`25` Level-1 + `1` Level-2 `Gaia-BHOI-123`; separate from the **`27`-row** `c021_clean_dormant_bh_targets.csv`, which appends mass-gap `Gaia-BHOI-099`, `1.97–3.57 M☉`, expected dark `K₁ ≈ 36 km/s`) — **exact optical/IR vetting split:** `9` ZTF+IR vetted, `3` ZTF-only (no clean NEOWISE), `11` South/bright IR-vetted, `3` Gaia+glare-only (neither ZTF nor clean NEOWISE). **All `26/26`** strictly rule out a *single* MS star (`min F₂,MS/F₁ = 7.74`), and **`26`** also rule out an equal-mass inner `MS+MS` binary triple.
- Glare-ambiguous (`F₂/F₁ < 1.0`, or `< 3.0` for luminous `M_G,0 < 0` hosts incl. hot B-stars `BHOI-039`, `BHOI-059`), WISE-saturated giants needing optical/spectral checks (`BHOI-096`, `BHOI-109`), unconstrained mass (`m2_lower = NaN`), mass-gap (`1.4–3.0 M☉`), or modest-amplitude Gaia-LPV (`Gaia-BH15`, `BHOI-057`) needing spectroscopy (Bucket 3): **`20`** (`22` glare-ambiguous, `5` `m2_lower = NaN`, `2` mass-gap `1.4–3.0 M☉`).
- Confirmed/multi-flag LPV photocenter-jitter, `RVB` (`FY Car`), `EB`, `ACYG`, or `PVTELI` impostors (Bucket 4): **`8`**. Note: **`Gaia-BHOI-042`** (`W1` saturated) and **`Gaia-BHOI-098`** (`16` SALT/HRS RVs in An+26) carry spectroscopic orbital backing under review despite lacking usable DR4 `m2` bounds.
- Spurious unrefuted orbits moved to Bucket 5 (`Gaia-BHOI-027`, `e = 0.990`, `sig = 5.35`, only `6/54` valid RV epochs in An+26): **`1`**.
- Official Level-3 refutations carrying any additional flag: **`18 / 71`** = **`7` with external survey indicators** (`BHOI-053, 058, 068, 086, 095, 114, 116`; **`1` with ZTF eclipses**: `BHOI-053` at `3.43912 d` vs. VSX `3.43918 d`, `0/200` permutations, Phipson & Smyth `p_est = 1/201`) + **`11` Gaia/glare-only** (*agreement with each specific formal Gaia refutation reason requires separate evaluation*).
- **Joint RV-vs-Astrometry Diagnostic (`K_Gaia / K₀`, `18` unrefuted `AstroSpectroSB1` orbits):** Comparing Gaia's spectroscopic `K_Gaia` against the dark-companion prediction `K₀ = 2π a₀ sin(i) / (P √(1 − e²))` highlights: (i) **`Gaia-BHOI-123`** (`6907829587034411520`, Level 2, Bucket 2, `P = 125.1 d`, `ΔW1 = 0.010 mag`) has **`K/K₀ = 0.308`** (`25.52` vs. `82.93 km/s`; An+26 §5.6.11) — top diagnostic priority for line blending vs. astrometric bias; (ii) **`Gaia-BH15`** (`4144158418573343744`, Level 1, Bucket 3, `37.4 M☉`) has **`K/K₀ = 0.984`** (`56.81` vs. `57.71 km/s`) plus ground RVs in Gaia Collaboration 2026 — retaining dynamic backing alongside its LPV/glare caution; and (iii) **`Gaia-BHOI-075`** shows excess **`K/K₀ = 1.546`** (secondary-light photocenter dilution).
- **Additional External-Audit Context:** **`Gaia-BH6`** (`482419939396318208`, Bucket 1) carries a LAMOST `sdO` revision (`M₁ ≈ 0.23 M☉, M₂ ≈ 9.39 M☉`). In Bucket 1, **`7 / 12`** orbits have `P ≤ 1,500 d` and baseline `≥ 1.1 P` testable via forced-period ZTF fitting, with **`Gaia-BH14`** exhibiting annual-CV instability (`-41.4%` gain) on its `1,237 d` curve.
- **WISE W1 saturation caution (`W1 < 7.0 mag` or intra-visit IQR ≥ `0.30 mag`):** Bright giants such as **`Gaia-BHOI-096`** (`W1 = 3.25`, `intra-visit IQR = 0.46 mag`) and **`Gaia-BHOI-109`** (`W1 = 5.08`, `intra-visit IQR = 0.53 mag`) sit deep inside WISE's profile-fit saturation regime where artificial `0.5–1.1 mag` scatter mimics LPV variability. They are flagged `NEOWISE_W1_SATURATED`, **never** trigger `neo_lpv_or_ir_var_flag`, and are routed to Bucket 3 (requiring spectra/optical monitoring) rather than falsely labeled confirmed LPV impostors.
- **Glare-model & inner `MS+MS` triple caveats:** Glare ratios use ZAMS mass–luminosity and Planck blackbody approximations at `585` / `860 nm`. To protect against model uncertainty in the LB-1 / HR 6819 stripped-B regime, we enforce `F₂/F₁ ≥ 1.0` for all clean candidates and a **`3.0×` safety margin for luminous `M_G,0 < 0` hosts** (moving `BHOI-039`, `BHOI-059`, `BHOI-065`, and `BHOI-126` into Bucket 3). Both single-MS and equal-mass inner `MS+MS` ratios are published per row.
- **Nuance on `Gaia-BH15` (`Level 1`, `37.4 M☉`, `M_G,0 = -3.16`, `F₂/F₁ = 2.33`, `K/K₀ = 0.984`):** Flagged as an LPV by Gaia DR4 (`score_lpv = 1`, `model_phot_num_frequencies = 0`), yet both unsaturated NEOWISE-R (`ΔW1 = 0.052 mag`) and ZTF DR (`0.098 mag`, `χ²ₜ = 1.54`) show only modest amplitudes, while its Gaia RV amplitude matches the dark-orbit prediction (`K_Gaia = 56.81` vs. `K₀ = 57.71 km/s`, `K/K₀ = 0.984`) alongside ground RVs in Gaia Collaboration 2026. It is therefore placed in Bucket 3 (`GAIA_LPV_FLAGGED_MODEST_AMP_NEEDING_SPECTRA`) pending continued spectroscopic verification rather than declared a confirmed LPV impostor.

![5-bucket and Trap #20 breakdown](../figures/fig1_dr4_bh_5bucket_and_trap20.png)

---

## 2. Survey Coverage & Integrity

- **Gaia DR4 companion tables:** 8 Gaia DR4 companion tables.
- **NEOWISE-R (10.5 yr, `sep ≤ 3.0"` per frame, W2 UL-safe, sub-Nyquist `[366, 1000] d` LS, `W1 < 7.0` saturation guard):** `106 / 126` with `≥ 6` clean visits (`90` unsaturated & IR-vetted, `20` W1-saturated, `55,233` clean exposures; `neowise_errors = 0`). `125 / 126` targets returned raw IRSA exposures (only `Gaia-BH14` has `0` IRSA detections); stars with `< 6` clean visits are limited by `cc_flags` halos/diffraction spikes, crowded neighbors (`sep > 3.0"`), or faintness — status breakdown: `IR_VETTED_GE6_VISITS`: 90, `LIMITED_BY_CC_FLAG_HALO_OR_SPIKE`: 2, `NO_CLEAN_VISITS_CC_FLAG_HALO_OR_SPIKE`: 10, `NO_CLEAN_VISITS_FAINT_OR_SPARSE`: 3, `NO_CLEAN_VISITS_NEIGHBOR_SEP_GT_3ARC`: 3, `NO_NEOWISE_DETECTION`: 1, `SATURATED_W1_LT_7`: 17.
- **ZTF DR unclipped (`dec > -28°`):** `76` visible, `63` with `≥ 40` clean epochs, `41` saturated bright (`G < 12.5`), errors = `0`.
- **Gaia DR3 `≤ 30"` neighbor cones (propagated `2017.5 → 2016.0`, split-ID self-match excluded):** `min(nearest_nbr_arcsec) = 1.3713"` (`0` self-matches!).
- **ESA TAP UTF-8 mojibake rows repaired:** `3`.
- **Prior series overlaps (`c001`–`c020`):** `5` (`121` brand-new unique stars added to the monorepo!):
- `482419939396318208` (Gaia-BH6, Level 1) — overlaps **`c019`** → `CLEAN_DORMANT_BH_ZTF_VETTED`
- `2027584142692981504` (Gaia-BHOI-044, Level 2) — overlaps **`c017`** → `LUMINOUS_HOST_GLARE_OR_MASS_GAP_NEEDING_SPECTRA`
- `2008602689332951808` (Gaia-BHOI-041, Level 2) — overlaps **`c017`** → `LUMINOUS_HOST_GLARE_OR_MASS_GAP_NEEDING_SPECTRA`
- `442992311418593664` (Gaia-BHOI-082, Level 3) — overlaps **`c017`** → `GAIA_DR4_REFUTED_OR_SPURIOUS_ORBIT`
- `2170359438392059776` (Gaia-BHOI-058, Level 3) — overlaps **`c017`** → `GAIA_DR4_REFUTED_OR_SPURIOUS_ORBIT`

---

## 3. Complete Audit of Level 1 (`Gaia-BH1` through `Gaia-BH26`, `N = 26`)

| Name | `source_id` | Solution | Host | `P` (d) | `M₂` (M☉) | `M₂,low` (M☉) | Glare `F₂/F₁` | `K/K₀` | NEO vis | ZTF n | Bucket | Tags |
|---|---|---|---|---:|---:|---:|---:|---:|---:|---:|---|---|
| Gaia-BH1 | `4373465352415301632` | AstroSpectroSB1 | MAIN_SEQUENCE | 185.42 | 8.69 | 8.49 | 339.1 | 0.975 | 21 | 1386 | `CLEAN_DORMANT_BH_ZTF_VETTED` | RV_ASTROM_CONSISTENT |
| Gaia-BH2 | `5870569352746779008` | AstroSpectroSB1 | RED_GIANT_OR_SUBGIANT | 1276.85 | 8.89 | 8.74 | 20.7 | 1.026 | 22 | 0 | `CLEAN_DORMANT_BH_SOUTH_OR_BRIGHT` | RV_ASTROM_CONSISTENT,SOUTH_SKY_OUTSIDE_ZTF |
| Gaia-BH3 | `4318465066420528000` | AstroSpectroSB1 | RED_GIANT_OR_SUBGIANT | 4399.63 | 31.11 | 30.50 | 203.3 | 0.989 | 21 | 0 | `CLEAN_DORMANT_BH_SOUTH_OR_BRIGHT` | RV_ASTROM_CONSISTENT,ZTF_SATURATED_BRIGHT_G_LT_12P5 |
| Gaia-BH4 | `6081751760764752640` | AstroSpectroSB1 | MAIN_SEQUENCE | 1.88 | 8.29 | 8.01 | 138.6 | 1.040 | 22 | 0 | `CLEAN_DORMANT_BH_SOUTH_OR_BRIGHT` | RV_ASTROM_CONSISTENT,SOUTH_SKY_OUTSIDE_ZTF |
| Gaia-BH5 | `269409795101728128` | Orbital | MAIN_SEQUENCE | 1174.46 | 12.84 | 8.04 | 488.5 | — | 21 | 1343 | `CLEAN_DORMANT_BH_ZTF_VETTED` | — |
| Gaia-BH6 | `482419939396318208` | Orbital | HOT_SUBDWARF | 2950.68 | 9.80 | 8.23 | 303.9 | — | 21 | 138 | `CLEAN_DORMANT_BH_ZTF_VETTED` | — |
| Gaia-BH7 | `1107730481491145216` | Orbital | MAIN_SEQUENCE | 1821.13 | 14.30 | 12.73 | 240.9 | — | 21 | 126 | `CLEAN_DORMANT_BH_ZTF_VETTED` | — |
| Gaia-BH8 | `1857856724589659776` | Orbital | MAIN_SEQUENCE | 1828.48 | 11.01 | 10.40 | 125.1 | — | 21 | 3821 | `CLEAN_DORMANT_BH_ZTF_VETTED` | — |
| Gaia-BH9 | `1967933059893033472` | Orbital | MAIN_SEQUENCE | 1333.26 | 10.23 | 7.91 | 139.3 | — | 0 | 163 | `CLEAN_DORMANT_BH_SOUTH_OR_BRIGHT` | NO_CLEAN_NEOWISE_IR_COVERAGE,ZTF_HALO_GAIA_WING_BLEND_6ARC |
| Gaia-BH10 | `2047645660063606144` | Orbital | HOT_SUBDWARF | 1820.08 | 8.88 | 7.38 | 150.6 | — | 0 | 2114 | `CLEAN_DORMANT_BH_ZTF_VETTED` | NO_CLEAN_NEOWISE_IR_COVERAGE |
| Gaia-BH11 | `2078568806098099840` | Orbital | MAIN_SEQUENCE | 164.13 | 7.87 | 6.95 | 365.9 | — | 21 | 1890 | `CLEAN_DORMANT_BH_ZTF_VETTED` | — |
| Gaia-BH12 | `2898663433685425024` | AstroSpectroSB1 | MAIN_SEQUENCE | 1790.25 | 9.40 | 8.98 | 126.2 | 0.971 | 21 | 0 | `CLEAN_DORMANT_BH_SOUTH_OR_BRIGHT` | RV_ASTROM_CONSISTENT,SOUTH_SKY_OUTSIDE_ZTF |
| Gaia-BH13 | `3454703849879783936` | Orbital | MAIN_SEQUENCE | 1147.35 | 6.03 | 4.93 | 20.4 | — | 21 | 1579 | `CLEAN_DORMANT_BH_ZTF_VETTED` | — |
| Gaia-BH14 | `4103755493819511168` | Orbital | MAIN_SEQUENCE | 1236.98 | 9.74 | 9.02 | 24.1 | — | 0 | 1090 | `CLEAN_DORMANT_BH_ZTF_VETTED` | NO_CLEAN_NEOWISE_IR_COVERAGE |
| Gaia-BH15 | `4144158418573343744` | AstroSpectroSB1 | SUPERGIANT_OR_BRIGHT_GIANT | 2620.75 | 37.40 | 35.68 | 2.3 | 0.984 | 21 | 852 | `LUMINOUS_HOST_GLARE_OR_MASS_GAP_NEEDING_SPECTRA` | NOTE_LPV,DR4_VARI_LPV,DR4_ML_LPV,MS_GLARE_AMBIGUOUS,LUMINOUS_HOST_MARGINAL_GLARE,RV_ASTROM_CONSISTENT |
| Gaia-BH16 | `4235627310590648832` | Orbital | MAIN_SEQUENCE | 925.48 | 7.59 | 6.71 | 154.8 | — | 21 | 1421 | `CLEAN_DORMANT_BH_ZTF_VETTED` | — |
| Gaia-BH17 | `4306674419080509312` | AstroSpectroSB1 | MAIN_SEQUENCE | 21.65 | 7.82 | 6.52 | 9.2 | 0.918 | 1 | 1658 | `CLEAN_DORMANT_BH_ZTF_VETTED` | RV_ASTROM_CONSISTENT,NO_CLEAN_NEOWISE_IR_COVERAGE |
| Gaia-BH18 | `4631221011454900864` | Orbital | MAIN_SEQUENCE | 1901.82 | 17.23 | 16.55 | 837.9 | — | 20 | 0 | `CLEAN_DORMANT_BH_SOUTH_OR_BRIGHT` | SOUTH_SKY_OUTSIDE_ZTF |
| Gaia-BH19 | `4649839827835173120` | Orbital | MAIN_SEQUENCE | 621.99 | 7.05 | 6.38 | 478.9 | — | 20 | 0 | `CLEAN_DORMANT_BH_SOUTH_OR_BRIGHT` | SOUTH_SKY_OUTSIDE_ZTF |
| Gaia-BH20 | `4794771545020267136` | Orbital | MAIN_SEQUENCE | 585.95 | 7.82 | 7.10 | 771.0 | — | 21 | 0 | `CLEAN_DORMANT_BH_SOUTH_OR_BRIGHT` | SOUTH_SKY_OUTSIDE_ZTF |
| Gaia-BH21 | `4967649197068254080` | Orbital | WHITE_DWARF | 172.78 | 10.24 | 9.51 | 359547.5 | — | 0 | 0 | `CLEAN_DORMANT_BH_SOUTH_OR_BRIGHT` | NO_CLEAN_NEOWISE_IR_COVERAGE,SOUTH_SKY_OUTSIDE_ZTF |
| Gaia-BH22 | `5318768172295153664` | Orbital | MAIN_SEQUENCE | 104.20 | 12.14 | 10.36 | 446.0 | — | 21 | 0 | `CLEAN_DORMANT_BH_SOUTH_OR_BRIGHT` | SOUTH_SKY_OUTSIDE_ZTF |
| Gaia-BH23 | `5370984769776187008` | Orbital | MAIN_SEQUENCE | 2143.75 | 7.49 | 5.95 | 542.4 | — | 22 | 0 | `CLEAN_DORMANT_BH_SOUTH_OR_BRIGHT` | SOUTH_SKY_OUTSIDE_ZTF |
| Gaia-BH24 | `5599968713481553664` | Orbital | MAIN_SEQUENCE | 2116.83 | 9.16 | 8.03 | 374.3 | — | 0 | 0 | `CLEAN_DORMANT_BH_SOUTH_OR_BRIGHT` | NO_CLEAN_NEOWISE_IR_COVERAGE,SOUTH_SKY_OUTSIDE_ZTF |
| Gaia-BH25 | `5842914917272391424` | Orbital | MAIN_SEQUENCE | 1396.83 | 7.37 | 6.77 | 151.0 | — | 12 | 0 | `CLEAN_DORMANT_BH_SOUTH_OR_BRIGHT` | SOUTH_SKY_OUTSIDE_ZTF |
| Gaia-BH26 | `6905816175086865792` | AstroSpectroSB1 | MAIN_SEQUENCE | 1984.44 | 8.13 | 7.34 | 800.8 | 0.977 | 21 | 639 | `CLEAN_DORMANT_BH_ZTF_VETTED` | RV_ASTROM_CONSISTENT |

![CMD and dual-band glare test](../figures/fig2_host_cmd_and_glare_veto.png)

---

## 4. Complete Audit of Level 2 (Unrefuted Unnamed Candidates, `N = 29`)

| Candidate ID | `source_id` | Solution | `M_G,0` | `P` (d) | `e` | `M₂,low` | Glare `F₂/F₁` | `K/K₀` | `ΔW1` | Bucket | Tags |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---|---|
| Gaia-BHOI-123 | `6907829587034411520` | AstroSpectroSB1 | 2.43 | 125.1 | 0.712 | 3.85 | 7.74 | 0.308 | 0.01 | `CLEAN_DORMANT_BH_SOUTH_OR_BRIGHT` | RV_AMPLITUDE_DEFICIT_ALERT,ZTF_SATURATED_BRIGHT_G_LT_12P5 |
| Gaia-BHOI-027 | `1375023957225438976` | AstroSpectroSB1 | 4.02 | 417.7 | 0.990 | 1.78 | 4.19 | 0.726 | 0.04 | `GAIA_DR4_REFUTED_OR_SPURIOUS_ORBIT` | EXTREME_ECC_LOW_SIG |
| Gaia-BHOI-037 | `1825519537883374080` | AstroSpectroSB1 | -7.05 | 2546.6 | 0.287 | 9.56 | 0.01 | 1.088 | 0.61 | `LPV_PHOTOCENTER_JITTER_EB_OR_TRIPLE_IMPOSTOR` | NOTE_LPV,DR4_VARI_LPV,DR4_ML_LPV,NEOWISE_W1_SATURATED,MS_GLARE_AMBIGUOUS,RV_ASTROM_CONSISTENT |
| Gaia-BHOI-042 | `2013448099637948672` | Orbital | -7.41 | 2093.0 | 0.054 | — | — | — | 0.47 | `LPV_PHOTOCENTER_JITTER_EB_OR_TRIPLE_IMPOSTOR` | NOTE_LPV,DR4_VARI_LPV,NEOWISE_W1_SATURATED |
| Gaia-BHOI-045 | `2068093312135791744` | Orbital | -4.79 | 232.0 | 0.173 | 6.99 | 0.04 | — | — | `LPV_PHOTOCENTER_JITTER_EB_OR_TRIPLE_IMPOSTOR` | NOTE_LPV,DR4_VARI_LPV,DR4_ML_LPV,NEOWISE_W1_SATURATED,VSX_INDEP_LPV_MIRA_SR,MS_GLARE_AMBIGUOUS |
| Gaia-BHOI-075 | `4156798541685865984` | AstroSpectroSB1 | -5.75 | 873.5 | 0.006 | 15.98 | 0.10 | 1.546 | 0.26 | `LPV_PHOTOCENTER_JITTER_EB_OR_TRIPLE_IMPOSTOR` | NOTE_LPV,DR4_VARI_LPV,DR4_ML_LPV,NEOWISE_W1_SATURATED,MS_GLARE_AMBIGUOUS,RV_EXCESS_SECONDARY_LIGHT |
| Gaia-BHOI-085 | `5241913370370766848` | Orbital | -3.04 | 1031.0 | 0.328 | 7.02 | 0.19 | — | 1.06 | `LPV_PHOTOCENTER_JITTER_EB_OR_TRIPLE_IMPOSTOR` | NEOWISE_W1_SATURATED,VSX_INDEP_LPV_MIRA_SR,MS_GLARE_AMBIGUOUS |
| Gaia-BHOI-098 | `5350445548988371456` | Orbital | -5.56 | 221.9 | 0.609 | — | — | — | 0.14 | `LPV_PHOTOCENTER_JITTER_EB_OR_TRIPLE_IMPOSTOR` | NOTE_LPV,DR4_VARI_LPV |
| Gaia-BHOI-107 | `5858879379518839168` | Orbital | -5.68 | 243.0 | 0.399 | 9.68 | 0.04 | — | 0.26 | `LPV_PHOTOCENTER_JITTER_EB_OR_TRIPLE_IMPOSTOR` | NOTE_LPV,DR4_VARI_LPV,MS_GLARE_AMBIGUOUS |
| Gaia-BHOI-108 | `5864966688135985920` | SB1 | -1.40 | 27.0 | 0.075 | 6.10 | 0.31 | — | 0.10 | `LPV_PHOTOCENTER_JITTER_EB_OR_TRIPLE_IMPOSTOR` | VSX_INDEP_ECLIPSER,MS_GLARE_AMBIGUOUS |
| Gaia-BHOI-039 | `2008025716301531392` | Orbital | -1.54 | 2324.4 | 0.472 | 7.37 | 0.94 | — | 0.03 | `LUMINOUS_HOST_GLARE_OR_MASS_GAP_NEEDING_SPECTRA` | MS_GLARE_AMBIGUOUS |
| Gaia-BHOI-041 | `2008602689332951808` | AstroSpectroSB1 | -5.45 | 745.1 | 0.092 | 9.28 | 0.04 | 1.158 | 0.35 | `LUMINOUS_HOST_GLARE_OR_MASS_GAP_NEEDING_SPECTRA` | NEOWISE_W1_SATURATED,MS_GLARE_AMBIGUOUS,RV_ASTROM_CONSISTENT |
| Gaia-BHOI-043 | `2018257256114218752` | Orbital | -4.70 | 1149.6 | 0.320 | 6.27 | 0.03 | — | 0.13 | `LUMINOUS_HOST_GLARE_OR_MASS_GAP_NEEDING_SPECTRA` | NEOWISE_W1_SATURATED,MS_GLARE_AMBIGUOUS |
| Gaia-BHOI-044 | `2027584142692981504` | AstroSpectroSB1 | -5.24 | 550.0 | 0.044 | 9.56 | 0.05 | 1.132 | 0.14 | `LUMINOUS_HOST_GLARE_OR_MASS_GAP_NEEDING_SPECTRA` | MS_GLARE_AMBIGUOUS,RV_ASTROM_CONSISTENT |
| Gaia-BHOI-046 | `2069473267946643200` | AstroSpectroSB1 | 2.62 | 2400.4 | 0.142 | — | — | 1.004 | — | `LUMINOUS_HOST_GLARE_OR_MASS_GAP_NEEDING_SPECTRA` | NEOWISE_W1_SATURATED,RV_ASTROM_CONSISTENT,M2_LOWER_NAN |
| Gaia-BHOI-057 | `2164495910384216064` | AstroSpectroSB1 | -5.58 | 1352.7 | 0.418 | 10.57 | 0.05 | 1.106 | 0.02 | `LUMINOUS_HOST_GLARE_OR_MASS_GAP_NEEDING_SPECTRA` | NOTE_LPV,DR4_VARI_LPV,DR4_ML_LPV,MS_GLARE_AMBIGUOUS,RV_ASTROM_CONSISTENT |
| Gaia-BHOI-059 | `2232326539342829056` | Orbital | -0.72 | 141.6 | 0.359 | 7.60 | 2.13 | — | 0.02 | `LUMINOUS_HOST_GLARE_OR_MASS_GAP_NEEDING_SPECTRA` | MS_GLARE_AMBIGUOUS,LUMINOUS_HOST_MARGINAL_GLARE |
| Gaia-BHOI-065 | `2922533968571295488` | SB1 | -0.21 | 42.5 | 0.007 | 5.40 | 0.96 | — | 0.04 | `LUMINOUS_HOST_GLARE_OR_MASS_GAP_NEEDING_SPECTRA` | MS_GLARE_AMBIGUOUS |
| Gaia-BHOI-072 | `4060423843624457728` | Orbital | -3.84 | 1466.4 | 0.106 | 5.86 | 0.06 | — | 1.07 | `LUMINOUS_HOST_GLARE_OR_MASS_GAP_NEEDING_SPECTRA` | NEOWISE_W1_SATURATED,MS_GLARE_AMBIGUOUS |
| Gaia-BHOI-074 | `4104288482014341760` | Orbital | -3.91 | 546.6 | 0.442 | — | — | — | 0.55 | `LUMINOUS_HOST_GLARE_OR_MASS_GAP_NEEDING_SPECTRA` | NEOWISE_W1_SATURATED,M2_LOWER_NAN |
| Gaia-BHOI-094 | `5308892530675338752` | AstroSpectroSB1 | -3.62 | 186.2 | 0.003 | 9.23 | 0.23 | 1.095 | — | `LUMINOUS_HOST_GLARE_OR_MASS_GAP_NEEDING_SPECTRA` | MS_GLARE_AMBIGUOUS,RV_ASTROM_CONSISTENT |
| Gaia-BHOI-096 | `5334418414698679936` | Orbital | -8.25 | 1186.3 | 0.007 | 28.91 | 0.02 | — | 0.76 | `LUMINOUS_HOST_GLARE_OR_MASS_GAP_NEEDING_SPECTRA` | NEOWISE_W1_SATURATED,MS_GLARE_AMBIGUOUS |
| Gaia-BHOI-097 | `5336782399021286784` | Orbital | -2.64 | 70.0 | 0.220 | 5.53 | 0.19 | — | — | `LUMINOUS_HOST_GLARE_OR_MASS_GAP_NEEDING_SPECTRA` | MS_GLARE_AMBIGUOUS |
| Gaia-BHOI-099 | `5476577876477650944` | Orbital | 12.46 | 101.2 | 0.282 | 1.97 | 8854.82 | — | 0.07 | `LUMINOUS_HOST_GLARE_OR_MASS_GAP_NEEDING_SPECTRA` | MASS_GAP_1P4_TO_3P0_MSUN |
| Gaia-BHOI-104 | `5523827331394385536` | Orbital | -7.23 | 1888.6 | 0.751 | — | — | — | 0.48 | `LUMINOUS_HOST_GLARE_OR_MASS_GAP_NEEDING_SPECTRA` | NEOWISE_W1_SATURATED,M2_LOWER_NAN |
| Gaia-BHOI-109 | `5865791558052015872` | Orbital | -6.56 | 1695.2 | 0.021 | 12.55 | 0.03 | — | 1.06 | `LUMINOUS_HOST_GLARE_OR_MASS_GAP_NEEDING_SPECTRA` | NEOWISE_W1_SATURATED,MS_GLARE_AMBIGUOUS |
| Gaia-BHOI-110 | `5865969992511202048` | Orbital | -5.85 | 517.6 | 0.312 | 8.08 | 0.02 | — | — | `LUMINOUS_HOST_GLARE_OR_MASS_GAP_NEEDING_SPECTRA` | NEOWISE_W1_SATURATED,MS_GLARE_AMBIGUOUS |
| Gaia-BHOI-111 | `5876932703214903296` | Orbital | -6.24 | 1044.1 | 0.806 | 8.89 | 0.02 | — | — | `LUMINOUS_HOST_GLARE_OR_MASS_GAP_NEEDING_SPECTRA` | MS_GLARE_AMBIGUOUS |
| Gaia-BHOI-126 | `4050270953275933440` | AstroSpectroSB1 | -0.72 | 183.7 | 0.390 | 4.82 | 0.70 | 1.074 | 0.05 | `LUMINOUS_HOST_GLARE_OR_MASS_GAP_NEEDING_SPECTRA` | MS_GLARE_AMBIGUOUS,RV_ASTROM_CONSISTENT |

![NEOWISE-R and ZTF DR showcase](../figures/fig3_clean_bhs_vs_impostors_lightcurves.png)

![Orbital period vs BH mass landscape](../figures/fig4_orbital_period_vs_bh_mass_landscape.png)

---

## 5. Resumen en Español

Esta auditoría **Color #21** revisa el **100 %** de las **`126` órbitas candidatas a agujero negro** de **Gaia DR4** (`gaiadr4.bh_two_body_orbit`: `26` de Nivel 1 `Gaia-BH1..26`, `29` de Nivel 2 sin refutar y `71` de Nivel 3 refutadas por Gaia) cruzando **Gaia DR4** (con decodificación UTF-8 explícita y 8 tablas compañeras), conos **Gaia DR3 `≤ 30″`** (sin auto-emparejamientos), **AAVSO VSX**, **AllWISE**, curvas **NEOWISE-R de 10,5 años** (`sep ≤ 3,0″`, sub-Nyquist `[366, 1000] d`, seguras frente a límites superiores en `W2` y con guarda de saturación **`W1 < 7,0 mag`**) y curvas ópticas **ZTF DR sin recortar**:

- **Candidatas a BH latente no vetadas fotométricamente ni por deslumbramiento (`M₂,low ≥ 3,0 M☉`, todas con `F₂/F₁ ≥ 7.74`):** **`12`** en Bucket 1 (`9` con ZTF+IR, `3` solo ZTF; `7/12` comprobables en periodo forzado ZTF, `Gaia-BH14` con inestabilidad anual CV `-41,4%`) y **`14`** en Bucket 2 (`11` con IR limpio y `3` solo Gaia+glare), sumando **`26`** (`25` Nivel 1 + `1` Nivel 2 **`Gaia-BHOI-123`**, alerta de déficit de VR **`K/K₀ = 0,308`**, An+26 §5.6.11). El archivo `c021_clean_dormant_bh_targets.csv` contiene **`27`** filas al añadir la candidata *mass-gap* `Gaia-BHOI-099` (`1,97–3,57 M☉`, `K₁ ≈ 36 km/s`).
- **Necesitan espectroscopia (Bucket 3):** **`20`** sistemas — anfitriones con deslumbramiento/margen insuficiente (`F₂/F₁ < 1,0`, o `< 3,0` para `M_G,0 < 0` como las estrellas B `BHOI-039` y `BHOI-059`), gigantes saturadas en WISE (`BHOI-096`, `BHOI-109`), masas sin acotar (`M₂,low = NaN`), *mass-gap* (`BHOI-099`, `1,97 M☉`) y **`Gaia-BH15`** (marcada como LPV por Gaia DR4, amplitud modesta en NEOWISE `ΔW1 = 0,052` y ZTF `0,098 mag`, pero respaldo dinámico **`K/K₀ = 0,984`** + VR terrestres en Gaia Collaboration 2026).
- **Impostores LPV / RVB / EB / Be (Bucket 4, Trampa #20):** **`8`** (incl. `FY Car` `RVB`, `V0455 Cep` `ACYG`, `V0426 Car` `PVTELI`, `ASAS J133426-6352.4` `EC`; `BHOI-075` muestra exceso `K/K₀ = 1,546` por dilución del fotocentro; nota: `BHOI-042` saturada en `W1` y `BHOI-098` con `16` VR SALT/HRS en An+26 tienen respaldo orbital bajo revisión sin `M₂` utilizable en DR4).
- **Refutadas por Gaia DR4 o artefactos orbitales (`e = 0,990`):** **`72`** (Bucket 5, incl. `BHOI-027` con `6/54` épocas VR válidas en An+26). En Nivel 3, **`18/71`** muestran alguna bandera adicional: **`7` con indicador externo** (`1` con eclipses ZTF: `BHOI-053` a `3,43912 d` vs. VSX `3,43918 d`, `0/200` permutaciones, `p_est = 1/201`) + **`11` solo Gaia/deslumbramiento** (*la concordancia con cada motivo formal de refutación requiere evaluación específica*).
- **Solapamientos con `c001`–`c020`:** **`5`** estrellas compartidas (`121` estrellas nuevas añadidas a la serie; incluye **`Gaia-BH6`**, revisión LAMOST `sdO`: `M₁ ≈ 0,23, M₂ ≈ 9,39 M☉`).
