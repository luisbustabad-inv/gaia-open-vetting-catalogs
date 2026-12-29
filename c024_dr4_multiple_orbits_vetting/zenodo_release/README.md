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

## Highlights & Trap #24 Empirical Discoveries

- **Trap #24A (`period >= period2` inversion):** **`962`** `OrbitalAlternativeMultiple` rows (`962` total swapped) store the outer orbit in `period` and inner orbit in `period2`; all paired orbital elements were atomically canonicalized to `p_in_d <= p_out_d`.
- **Trap #24B (Radial pulsators inside multiple-orbit tables):** **`277`** `PulsationSB1` / `PulsationTrendSB1` rows excluded from 3-body stability: **`89`** in B4 and **`188`** hard-vetoed into B5 (primarily `LOW_SIG`).
- **Trap #24C (Non-unique global `solution_id`) & orphans:** Assigned deterministic unique `solution_uid`; rescued **`8`** `in_gaia_source=False` orphan rows from `all_source_astrometry` + `all_source_photometry`.
- **Trap #24D (`rv_constrained_multiple_systems` units):** Converted radians → degrees, `m/s` → `km/s`, `M_Jup` → `M_sun`, and kept `p_rv1 ≈ period1` as a prior rather than duplicating an orbit.
- **Trap #24E (Boundary pinning & Holl+23):** **`36`** boundary-pinned rows (`50,000 d` / `1 d` / `e >= 0.99`) and **`158`** Holl+23 scan-angle artifacts vetoed into B5.
- **Trap #24F (2-branch 3D Kozai-Lidov inclination):** Across clean B1 unique triples (`N = 1,231`), Kozai-Lidov status is `{'UNMEASURED': 631, 'BRANCH_DEPENDENT_KOZAI_LIDOV': 340, 'UNAMBIGUOUS_NON_KOZAI': 149, 'UNAMBIGUOUS_KOZAI_LIDOV': 111}`.
- **Trap #24G (Substellar vs. stellar stability regime):** Separating substellar 2-planet `rv_constrained_multiple_systems` (`m2, m3 < 0.08 M☉`, evaluated via **Gladman 1993 Mutual Hill separation `Δ_Hill ≥ 2√3` and apastron–periastron clearance**) from stellar/brown-dwarf triples (**Mardling & Aarseth 2001**) rescues confirmed multi-planet systems (`ups And`, `47 UMa`, `Kepler-48`, `GJ 876`, etc.) from false `MA01` (`q_out = 0.5`) rejections while still flagging unstable brown-dwarf systems like `BD+20 2457` (`113.8 M_Jup`, `P_out/P_in = 1.64`).
- **Dark-Remnant Candidates in Triples (`m2_lower >= 1.2 M☉`, unified per-band `585/860 nm` ZAMS glare floor for single-MS and MS+MS pair):** **`2`** clean **B1+B2** (`3553144912618789504` in B1 at `m2_lower = 1.423 M☉` — resolving `c023`'s `ORBITAL_M1` provenance! — and `3059728418141006336` in B2 at `m2_lower = 3.095 M☉`) + **`4`** **B3** (`6` non-impostor; `1` surviving equal-mass MS+MS pair glare) vs. **`6`** `LOW_SIG` impostors in **B5** (`12` total). Clean B1+B2 hosts with Gaia `nss_mass_flag`: `5,771`.
- **Eclipsing Triples & Bound Wide 4th Bodies:** Gaia `vari_eclipsing_binary` overlap: **`153`** unique (**`67`** clean B1+B2, **`93`** B1–B3). Blind ZTF DR BLS eclipse triggers (`4,917` analyzed, `0` ZTF errors): **`3`** unique (**`0`** in B1–B3; all 3 currently sit in B4/B5). Kinematics-bound resolved wide 4th bodies (`2–30″`): **`1,746`** unique (**`580`** clean B1+B2, **`529`** B3).
- **NEOWISE-R IR vetting:** `14,549` unique hosts vetted across all-sky single-exposure epochs (`177/177` batches).
- **High-frequency pulsator guard:** `DSCT`/`HADS`/`SXPHE`/`BCEP` `VSX_INDEPENDENT` tags only route to B4 when `p_in_d < 1.5 d`, preserving genuine long-period triples hosting δ Sct / β Cep stars.

## Benchmark Multi-Planet & Substellar Systems

| Name | `source_id` | `solution_type` | Bucket | Stability | `p_in_d` | `p_out_d` | `Δ_Hill` |
|---|---|---|---|---|---:|---:|---:|
| 55 Cnc | `704967037090946688` | `OrbitalAlternativeMultipleExtRvConstrained` | `CLEAN_DOUBLE_ORBIT_HIERARCHICAL_TRIPLE` | `DYNAMICAL_STABLE_HIERARCHICAL` | 259.88 | 5563.15 | 13.97 |
| 14 Her | `1385293808145621504` | `OrbitalAlternativeMultipleExtRvConstrained` | `CLEAN_DOUBLE_ORBIT_HIERARCHICAL_TRIPLE` | `DYNAMICAL_STABLE_HIERARCHICAL` | 1765.05 | 16081.15 | 6.80 |
| Kepler-48 | `2075112109039378688` | `OrbitalAlternativeMultipleExtRvConstrained` | `CLEAN_DOUBLE_ORBIT_HIERARCHICAL_TRIPLE` | `DYNAMICAL_STABLE_HIERARCHICAL` | 982.46 | 5219.41 | 6.28 |
| 47 UMa | `777254360337133312` | `OrbitalAlternativeMultipleExtRvConstrained` | `CLEAN_DOUBLE_ORBIT_HIERARCHICAL_TRIPLE` | `DYNAMICAL_STABLE_HIERARCHICAL` | 1077.99 | 2393.09 | 5.83 |
| ups And | `348020482735930112` | `OrbitalAlternativeMultipleExtRvConstrained` | `CLEAN_DOUBLE_ORBIT_HIERARCHICAL_TRIPLE` | `DYNAMICAL_STABLE_HIERARCHICAL` | 241.26 | 1276.46 | 8.90 |
| HD 154857 | `5917212800626605824` | `OrbitalAlternativeMultipleExtRvConstrained` | `CLEAN_DOUBLE_ORBIT_HIERARCHICAL_TRIPLE` | `DYNAMICAL_STABLE_HIERARCHICAL` | 408.60 | 3454.34 | 9.30 |
| GJ 876 | `2603090003484152064` | `OrbitalAlternativeMultipleExtRvConstrained` | `SUPPLEMENTARY_MARGINAL_STABILITY_OR_CROWDED_CANDIDATE` | `MARGINAL_OR_RESONANT_MULTIPLANET` | 30.09 | 61.11 | 3.23 |
| BD+20 2457 | `625137162857354880` | `OrbitalAlternativeExtRvConstrained` | `CLEAN_ORBIT_PLUS_OUTER_TREND_OR_MULTIPLANET` | `NOT_APPLICABLE` | 379.77 | — | — |

## Package Contents

- `data/processed/color24_dr4_multiple_orbits_master.csv` — full `17,999`-row catalog
- `data/processed/c024_unique_systems_summary.csv` — `17,667` unique hosts
- `data/processed/c024_all_17667_unique_systems_ledger.csv` — compact git-tracked ledger (incl. `nss_m1_ref`, `nss_mass_flag`, `delta_hill_mut`, `peri_out_over_apo_in`)
- `data/processed/c024_clean_double_orbit_triples_targets.csv` — `1,231` clean B1 triples & Hill-stable 2-planet systems
- `data/processed/c024_eclipsing_dark_and_quadruple_multiples.csv` — `1,200` B1–B3 eclipsing / dark-remnant / quadruple targets
- `reports/c024_final_report.md` & `reports/c024_phase2_summary.json`
- `figures/fig1_*.png` .. `figures/fig4_*.png`
- `src/` & `tests/test_dr4_multi_math.py` (`39` unit tests)
- `MANIFEST_SHA256.txt`

## Reproducibility

Built with `gaia_vetting v1.1.0` (unbiased Trap #18 permutation test, `hmjd_utc_to_bjd_tdb`, `CANONICAL_ID_COLS`, `audit_catalog_dir`). Run:

```bash
pytest tests/test_dr4_multi_math.py -v
```
