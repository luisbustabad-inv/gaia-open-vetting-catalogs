# Color #24 — All-Sky Multi-Survey & Dynamical Stability Audit of Gaia DR4 Multiple Orbits (`v1.0`)

**Author:** Bustabad Alonso, Luis ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))

Complete all-sky multi-survey audit and dynamical stability vetting of all **17,999 solution rows (17,667 unique `source_id`s)** in Gaia DR4's >2-body orbital tables: `gaiadr4.nss_multiple_orbits`, `gaiadr4.nss_multiple_orbits_supp`, and `gaiadr4.rv_constrained_multiple_systems`.

## Key Results (Unique Systems, `N = 17,667`)

| Bucket | Unique Systems | Solution Rows | Description |
|---|---:|---:|---|
| `CLEAN_DOUBLE_ORBIT_HIERARCHICAL_TRIPLE` | **1,231** | 1,271 | Clean solved double-Keplerian hierarchical triples & Hill-stable 2-planet systems |
| `CLEAN_ORBIT_PLUS_OUTER_TREND_OR_MULTIPLANET` | **5,635** | 5,721 | Clean Keplerian orbit + outer astrometric/RV trend or RV-constrained single-astrom multi-planet |
| `SUPPLEMENTARY_MARGINAL_STABILITY_OR_CROWDED_CANDIDATE` | **4,614** | 4,715 | Supplementary DR4 table, marginal/retrograde stability, compact/resonant 2-planet (`N-body`), weak trend, or `≤2.5″` blend |
| `PULSATOR_IN_BINARY_OR_VARIABILITY_DOMINATED` | **177** | 177 | `PulsationSB1` / `PulsationTrendSB1` (passing B5 quality), Cepheid/RR Lyr/LPV, short-period `DSCT/BCEP` (`P < 1.5 d`), or NEOWISE-R/ZTF variability dominated |
| `DYNAMICAL_IMPOSTOR_SPURIOUS_PINNED_OR_VIM` | **6,010** | 6,115 | Strictly unstable (`MA01` / 1:1 / 2:1), Holl+23 scan-angle, RVS scan-angle, pinned (`50,000 d` / `1 d` / `e >= 0.99`), `nss_vim_fl`, or low significance / high GOF |

## Highlights, External Audit Upgrades & Trap #24 Empirical Discoveries

- **Deterministic `solution_key` & Alternative-Solution Warnings:** Added order-independent `solution_key = source_table:source_id:solution_type` (`17,999/17,999` unique; `solution_uid` kept for compatibility). Across the `17,667` unique sources, **`35`** carry a dynamical warning on a discarded alternative solution (**`30`** in **B1+B2**, including **`5`** with a strict veto on the alternative — e.g. **`BD+20 2457`**, whose chosen single-astrom orbit sits in **B2** while its discarded `113.8 M_Jup` 2-orbit alternative triggers `MA01` strict instability in **B5** and sets `alternative_strict = True`!).
- **Trap #24A (`period >= period2` inversion):** **`962`** `OrbitalAlternativeMultiple` rows (`962` total swapped) store the outer orbit in `period` and inner orbit in `period2`; all paired orbital elements were atomically canonicalized to `p_in_d <= p_out_d`.
- **Trap #24B (Radial pulsators inside multiple-orbit tables):** **`277`** `PulsationSB1` / `PulsationTrendSB1` rows excluded from 3-body stability: **`89`** in B4 and **`188`** hard-vetoed into B5 (primarily `LOW_SIG`).
- **Trap #24C (Non-unique global `solution_id`) & orphans:** Rescued **`8`** `in_gaia_source=False` orphan rows from `all_source_astrometry` + `all_source_photometry`.
- **Trap #24D (`rv_constrained_multiple_systems` units):** Converted radians → degrees, `m/s` → `km/s`, `M_Jup` → `M_sun`, and kept `p_rv1 ≈ period1` as a prior rather than duplicating an orbit.
- **Trap #24E (Boundary pinning & Holl+23):** **`36`** boundary-pinned rows (`50,000 d` / `1 d` / `e >= 0.99`) and **`158`** Holl+23 scan-angle artifacts vetoed into B5.
- **Trap #24F (2-branch 3D Kozai-Lidov inclination & sensitivity):** Across clean B1 unique triples (`N = 1,231`), Kozai-Lidov status is `{'UNMEASURED': 631, 'BRANCH_DEPENDENT_KOZAI_LIDOV': 340, 'UNAMBIGUOUS_NON_KOZAI': 149, 'UNAMBIGUOUS_KOZAI_LIDOV': 111}`. *Sensitivity note:* per-element `±1σ` perturbations shift `135/600` measured B1 systems across Kozai-Lidov boundaries (`35/111` unambiguous), and `e_out + 1σ` moves `57/1,149` B1 MA01 systems below the nominal coplanar threshold.
- **Trap #24G (Substellar vs. stellar stability regime + N-body caveats):** Separating substellar 2-planet `rv_constrained_multiple_systems` (`m2, m3 < 0.08 M☉`, **Gladman 1993 Mutual Hill `Δ_Hill ≥ 2√3` and apastron–periastron clearance**) from stellar/brown-dwarf triples (**Mardling & Aarseth 2001**) rescues confirmed multi-planet systems (`ups And`, `47 UMa`, `Kepler-48` → B1; `GJ 876` → B3) while keeping unstable brown-dwarf rows (`BD+20 2457` `113.8 M_Jup`, `P_out/P_in = 1.64`) vetoed. *External N-body note (REBOUND IAS15, 1,000 inner orbits):* `γ Lib` (`Δ_Hill = 4.25`) and `HD 128311` (`Δ_Hill = 3.76`) experience late close encounters in some nominal configurations and remain in B1 with advisory priority for full-posterior dynamical follow-up.
- **Continuity with `c023` & Mass-Row Provenance (`m2_lower >= 1.2 M☉`):** `nss_masses` selection keeps the highest `m2_lower` per `source_id` (`nss_mass_source_table`, `nss_m1_ref`, `nss_mass_flag`; **`5,771`** clean B1+B2 hosts carry a Gaia mass flag). Result: **`2`** clean **B1+B2** + **`4`** **B3** (`6` non-impostor; **`1`** surviving equal-mass `MS+MS` pair glare, `761109681350773504` in B3 w/ `2.5″` blend risk) vs. **`6`** `LOW_SIG` impostors in **B5** (`12` total).
  - **`3553144912618789504` (B1, `nss_masses` `m2_lower = 1.423 M☉`):** `c024` resolves the two astrometric orbits (`53.21 d` inner, `6,700.65 d` outer), **but** Gaia Eq. 11.114 gives a zero-flux astrometric mass of `0.767 M☉` (vs. `1.423 M☉` in `nss_masses`). Orbit retained in B1; mass flagged `ASTROM_NOM_0P77_VS_NSS_1P42_REVIEW_PROVENANCE`.
  - **`3059728418141006336` (B2, `nss_masses` `m2_lower = 3.095 M☉`, `flag = M`):** chosen row is `SB1TrendSB1` (`1,046.09 d`) while the `ORBITAL_M1` mass row reflects a different orbital period (`2,361.76 d`, zero-flux astrometric mass `2.007 M☉`). Flagged `MASS_FROM_ORBITAL_M1_VS_CHOSEN_SB1TREND_REVIEW`. Neither target rules out an equal-mass inner `MS+MS` pair.
- **Wide Companion Candidates (`2–30″`, Chosen-Orbit Kinematics):** Recalculated on each solution's own astrometry for multi-solution hosts (`HD 142` B1 chosen orbit drops `Δϖ = 5.85σ > 3`; `2283636417682933760` B3 chosen orbit updates to `1.89 km/s`, `1.31× v_esc`). Total passing initial filter: **`1,745`** unique (**`579`** B1+B2, **`529`** B3 = **`1,108`** in B1–B3). Kinematic tiers in **B1–B3** (assuming `M_tot = 2.5 M☉`): **`888`** `STRICT_LE_1X_VESC` (`≤ 1× v_esc`), **`168`** `MODERATE_1X_TO_2X_VESC` (`1–2× v_esc`), and **`52`** `HIGH_DV_GT_2X_VESC` (`> 2× v_esc`, e.g., `2211361841901582336` at `12,664 AU`, `4.32 km/s` = `7.31× v_esc` passing the `5 km/s` floor). Note `5` reciprocal DR3 pairs exist.
- **Eclipses & Full-Band ZTF Refinement (`4,917` analyzed, `0` ZTF errors):**
  - Gaia `vari_eclipsing_binary` overlap: **`153`** unique (**`67`** B1+B2, **`93`** B1–B3); **`95/153`** match `p_in_d` (`0.5×/1×/2×` within `2%`: **`42/67`** in B1+B2, **`14`** in B3).
  - Blind ZTF DR BLS triggers (**`3`** unique, **`1`** confirmed multi-band on full unsubsampled curve):
  - `2929903204735986304` (`PULSATOR_IN_BINARY_OR_VARIABILITY_DOMINATED`): `P_in = 3.313 d`, `P_BLS = 0.76650 d` → **`P_ref = 0.766503 d`** (`dom = 0.162 mag`, `other = 0.186 mag`, `multiband = False`, `PULSATION_DIURNAL_ALIAS`)
  - `3221904287288279936` (`DYNAMICAL_IMPOSTOR_SPURIOUS_PINNED_OR_VIM`): `P_in = 164.094 d`, `P_BLS = 0.76203 d` → **`P_ref = 0.762023 d`** (`dom = 0.167 mag`, `other = 0.008 mag`, `multiband = False`, `SINGLE_BAND_ZR_ONLY`)
  - `2151512743937824128` (`DYNAMICAL_IMPOSTOR_SPURIOUS_PINNED_OR_VIM`): `P_in = 7.313 d`, `P_BLS = 7.31166 d` → **`P_ref = 7.308985 d`** (`dom = 0.237 mag`, `other = 0.261 mag`, `multiband = True`, `CONFIRMED_MULTIBAND_ECLIPSE`)
- **NEOWISE-R IR vetting:** `14,549` unique hosts vetted across all-sky single-exposure epochs (`177/177` batches).
- **High-frequency pulsator guard:** `DSCT`/`HADS`/`SXPHE`/`BCEP` `VSX_INDEPENDENT` tags only route to B4 when `p_in_d < 1.5 d`, preserving genuine long-period triples hosting δ Sct / β Cep stars.

## Benchmark Multi-Planet & Substellar Systems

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

## Package Contents

- `data/processed/color24_dr4_multiple_orbits_master.csv` — full `17,999`-row catalog (with `solution_key`)
- `data/processed/c024_unique_systems_summary.csv` — `17,667` unique hosts
- `data/processed/c024_all_17667_unique_systems_ledger.csv` — compact git-tracked ledger (incl. `solution_key`, `alternative_dynamics`, `alternative_strict`, `wide_companion_kinematic_tier`, `vari_eb_matches_p_in`, `ztf_refined_period_d`, `dark_remnant_provenance_note`)
- `data/processed/c024_clean_double_orbit_triples_targets.csv` — `1,231` clean B1 triples & Hill-stable 2-planet systems
- `data/processed/c024_eclipsing_dark_and_quadruple_multiples.csv` — `1,199` B1–B3 eclipsing / dark-remnant / wide-companion targets
- `reports/c024_final_report.md` & `reports/c024_phase2_summary.json`
- `figures/fig1_*.png` .. `figures/fig4_*.png`
- `src/` & `tests/` (`45` unit tests: `41` in `test_dr4_multi_math.py` + `4` in `test_selection.py`)
- `MANIFEST_SHA256.txt`

## Reproducibility

Built with `gaia_vetting v1.1.0` (unbiased Trap #18 permutation test, `hmjd_utc_to_bjd_tdb`, `CANONICAL_ID_COLS`, `audit_catalog_dir`). Run:

```bash
pytest tests/ -v
```
