# Color #24 Final Report — Gaia DR4 Multiple Orbits & Dynamical Stability (`v1.0`)

**Author:** Bustabad Alonso, Luis (`ORCID: 0009-0007-7015-0353`)

## 1. Sample, Identity & Alternative-Solution Warnings

- Total solution rows: **17,999** (`17,667` unique `source_id`s; **`17,999/17,999`** unique deterministic `solution_key = source_table:source_id:solution_type`)
- Orphans rescued (`in_gaia_source=False`): **8**
- Alternative-solution dynamical warnings: **`35`** unique (**`30`** in B1+B2, **`5`** strict incl. **`BD+20 2457`** whose B2 chosen row flags `alternative_strict = True` for its discarded unstable 2-orbit alternative)
- `PulsationSB1` / `PulsationTrendSB1` split: **`89`** in B4, **`188`** hard-vetoed into B5 (`277` total)
- ZTF light curves analyzed: **4,917** (download errors: `0`)
- NEOWISE-R IR vetted unique hosts: **14,549**

![5-bucket and architecture breakdown](../figures/fig1_dr4_multiples_5bucket_and_architectures.png)

## 2. Stability Landscape: Stellar MA01 vs. Substellar Gladman+93 Hill (Trap #24G)

Stability counts across `DOUBLE_KEPLERIAN_TRIPLE` rows: `{'DYNAMICAL_STABLE_HIERARCHICAL': 2178, 'MARGINAL_OR_RETROGRADE_ONLY': 130, 'STRICTLY_UNSTABLE_IMPOSTOR': 130, 'MARGINAL_OR_RESONANT_MULTIPLANET': 20}`.

*Sensitivity & N-body caveats:* `e_out + 1σ` shifts `57/1,149` B1 MA01 systems below nominal coplanar stability. In 1,000-orbit REBOUND IAS15 integrations of the 81 substellar RVCM pairs, `γ Lib` (`Δ_Hill = 4.25`) and `HD 128311` (`Δ_Hill = 3.76`) show late close encounters and remain in B1 with advisory priority.

![Mardling-Aarseth and Gladman Hill stability landscape](../figures/fig2_mardling_aarseth_stability_landscape.png)

## 3. 3D Mutual Inclination & Kozai-Lidov Window (Trap #24F)

- All `DOUBLE_KEPLERIAN_TRIPLE` rows: `{'UNMEASURED': 1268, 'BRANCH_DEPENDENT_KOZAI_LIDOV': 613, 'UNAMBIGUOUS_NON_KOZAI': 298, 'UNAMBIGUOUS_KOZAI_LIDOV': 279}`
- Clean **B1** unique triples (`N = 1,231`): `{'UNMEASURED': 631, 'BRANCH_DEPENDENT_KOZAI_LIDOV': 340, 'UNAMBIGUOUS_NON_KOZAI': 149, 'UNAMBIGUOUS_KOZAI_LIDOV': 111}` (`135/600` measured shift under `±1σ` per-element perturbations)

![Mutual inclination and Kozai-Lidov](../figures/fig3_mutual_inclination_kozai_lidov.png)

## 4. Eclipses, Dark Remnants (`c023` Continuity) & Wide Companion Candidates

- Gaia `vari_eclipsing_binary` overlap: **153** unique (**67** B1+B2, **93** B1–B3); **`95/153`** match `p_in_d` (`42/67` B1+B2).
- Blind ZTF DR BLS triggers (**`3`** unique, **`1`** full-band multi-band confirmed):
  - `2929903204735986304` (`PULSATOR_IN_BINARY_OR_VARIABILITY_DOMINATED`): `P_in = 3.313 d`, `P_BLS = 0.76650 d` → **`P_ref = 0.766503 d`** (`dom = 0.162 mag`, `other = 0.186 mag`, `multiband = False`, `PULSATION_DIURNAL_ALIAS`)
  - `3221904287288279936` (`DYNAMICAL_IMPOSTOR_SPURIOUS_PINNED_OR_VIM`): `P_in = 164.094 d`, `P_BLS = 0.76203 d` → **`P_ref = 0.762023 d`** (`dom = 0.167 mag`, `other = 0.008 mag`, `multiband = False`, `SINGLE_BAND_ZR_ONLY`)
  - `2151512743937824128` (`DYNAMICAL_IMPOSTOR_SPURIOUS_PINNED_OR_VIM`): `P_in = 7.313 d`, `P_BLS = 7.31166 d` → **`P_ref = 7.308985 d`** (`dom = 0.237 mag`, `other = 0.261 mag`, `multiband = True`, `CONFIRMED_MULTIBAND_ECLIPSE`)
- Dark-remnant candidates (`m2_lower >= 1.2 M☉`, unified per-band ZAMS floor): **2** clean B1+B2 (**`3553144912618789504`** B1 `ASTROM_NOM_0P77_VS_NSS_1P42_REVIEW_PROVENANCE`; **`3059728418141006336`** B2 `MASS_FROM_ORBITAL_M1_VS_CHOSEN_SB1TREND_REVIEW`) + **4** B3 (**6** non-impostor; **1** surviving MS+MS pair glare) vs. **6** B5 `LOW_SIG` impostors (**12** total).
- Wide companion candidates (`2–30″`, recalculated on chosen orbit for multi-solution hosts; **`HD 142`** B1 drops `Δϖ = 5.85σ > 3`, **`2283636417682933760`** B3 updates to `1.89 km/s`): **1,745** unique (**579** B1+B2, **529** B3; **`888`** `≤1× v_esc`, **`168`** `1–2× v_esc`, **`52`** `>2× v_esc`).
- Cross-catalog overlaps (strictly git-tracked sources + `c020` via `in_gaia_exoplanet_candidates`): `{'in_c003': 0, 'in_c011': 0, 'in_c017': 30, 'in_c020': 458, 'in_c021': 1, 'in_c023': 386}`

![Highlights and overlaps](../figures/fig4_eclipsing_dark_and_quadruple_highlights.png)

## 5. Benchmark Multi-Planet & Substellar Systems

| Name | `source_id` | `solution_type` | Bucket | Stability | `p_in_d` | `p_out_d` | `Δ_Hill` | Alt. Dyn. |
|---|---|---|---|---|---:|---:|---:|---|
| 55 Cnc | `704967037090946688` | `OrbitalAlternativeMultipleExtRvConstrained` | `CLEAN_DOUBLE_ORBIT_HIERARCHICAL_TRIPLE` | `DYNAMICAL_STABLE_HIERARCHICAL` | 259.88 | 5563.15 | 13.97 | — |
| 14 Her | `1385293808145621504` | `OrbitalAlternativeMultipleExtRvConstrained` | `CLEAN_DOUBLE_ORBIT_HIERARCHICAL_TRIPLE` | `DYNAMICAL_STABLE_HIERARCHICAL` | 1765.05 | 16081.15 | 6.80 | — |
| Kepler-48 | `2075112109039378688` | `OrbitalAlternativeMultipleExtRvConstrained` | `CLEAN_DOUBLE_ORBIT_HIERARCHICAL_TRIPLE` | `DYNAMICAL_STABLE_HIERARCHICAL` | 982.46 | 5219.41 | 6.28 | — |
| 47 UMa | `777254360337133312` | `OrbitalAlternativeMultipleExtRvConstrained` | `CLEAN_DOUBLE_ORBIT_HIERARCHICAL_TRIPLE` | `DYNAMICAL_STABLE_HIERARCHICAL` | 1077.99 | 2393.09 | 5.83 | — |
| ups And | `348020482735930112` | `OrbitalAlternativeMultipleExtRvConstrained` | `CLEAN_DOUBLE_ORBIT_HIERARCHICAL_TRIPLE` | `DYNAMICAL_STABLE_HIERARCHICAL` | 241.26 | 1276.46 | 8.90 | — |
| HD 154857 | `5917212800626605824` | `OrbitalAlternativeMultipleExtRvConstrained` | `CLEAN_DOUBLE_ORBIT_HIERARCHICAL_TRIPLE` | `DYNAMICAL_STABLE_HIERARCHICAL` | 408.60 | 3454.34 | 9.30 | — |
| GJ 876 | `2603090003484152064` | `OrbitalAlternativeMultipleExtRvConstrained` | `SUPPLEMENTARY_MARGINAL_STABILITY_OR_CROWDED_CANDIDATE` | `MARGINAL_OR_RESONANT_MULTIPLANET` | 30.09 | 61.11 | 3.23 | — |
| BD+20 2457 | `625137162857354880` | `OrbitalAlternativeExtRvConstrained` | `CLEAN_ORBIT_PLUS_OUTER_TREND_OR_MULTIPLANET` | `NOT_APPLICABLE` | 379.77 | — | — | strict |
