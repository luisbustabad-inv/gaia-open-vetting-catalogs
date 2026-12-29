# Color #23 — All-Sky Multi-Survey Audit of Gaia DR4 NSS Dark Remnant Candidates (`m2_lower >= 1.2 Msun`)

**Author:** Bustabad Alonso, Luis (`ORCID: 0009-0007-7015-0353`)

## Summary

- **Input universe:** `52,375` solution rows / `52,289` unique `source_id`s from `gaiadr4.nss_masses WHERE m2_lower >= 1.2` (`24` `in_gaia_source = False` orphans rescued via `all_source_astrometry` + `all_source_photometry`). Note: `nss_masses_supp` contains an additional `433` unique hosts with `m2_lower >= 1.2` outside this main-table census.
- **Survey coverage:** `16,860` unique hosts analyzed with unclipped SNAD ZTF DR light curves (`dec > -28°`, `G >= 12.5`), `40,197` unique hosts vetted with 10.5-yr NEOWISE-R IR photometry.
- **5-Bucket counts (unique hosts):**
  - `CLEAN_DARK_COMPACT_REMNANT_ZTF_AND_GLARE_VETTED` (B1, ZTF `>=12` pts + glare-vetted): **`552`**
  - `CLEAN_DARK_COMPACT_REMNANT_SOUTH_OR_BRIGHT` (B2, South, bright, or `<12` usable ZTF pts): **`435`** (includes `18` ZTF-eligible hosts with `<12` usable ZTF points labeled `CLEAN_ZTF_ELIGIBLE_FEWER_THAN_12_POINTS`)
  - `GLARE_EXTINCTION_OR_ORBIT_NEEDING_SPECTRA` (B3, needing spectra / provenance / glare / quality review): **`2,514`**
  - `LUMINOUS_COMPANION_EB_OR_TRIPLE_IMPOSTOR` (B4, luminous companion / EB / triple): **`38,093`**
  - `REFUTED_SPURIOUS_LPV_OR_POOR_ORBIT` (B5, refuted / spurious / LPV / poor orbit): **`10,695`**
- **Clean target lists:** `599` hosts with `m2_lower >= 1.4 Msun`, `388` hosts with `1.2 <= m2_lower < 1.4 Msun`.
  - `69` clean targets carry `limited_photometric_coverage_flag = True` (neither `>=12` ZTF points nor `>=6` clean NEOWISE-R visits).
  - `221` clean targets carry a non-empty Gaia DR4 `nss_mass_flag` (`S`, `M`, `MA`, `MS`); `m1_ref`, `nss_mass_flag`, and `nss_masses_row_idx` are preserved in the exported CSVs.
- **DR3+DR4 cross-catalog overlaps (unique hosts):** `c011=0`, `c017=2,908`, `c019=1`, `c021=114`.

## Key Anti-Trap Safeguards & Caveats

1. **Significance-aware `fluxratio` posterior test:** Never vetoes on `NaN` (`ORBITAL_M1`: `1,891` rows inside `m2_lower >= 1.2 Msun`, vs. `7,520` without the mass cut, carry `fluxratio = NaN` yet `fluxratio_lower > 0.05`); requires `F > 0.05` and `SNR_F >= 3.0` for Bucket 4 (`6,096` rows flagged).
2. **`ORBITAL_M1` orbit provenance guard (`CHECK_ORBITAL_M1_PROVENANCE`):** Prevents silently pairing an astrometric mass with a sibling `SB1` period (`3553144912618789504` moved `B2 -> B3`, `4` rows flagged).
3. **Unified per-band ZAMS(`m1_lower`) glare floor & eccentric periastron Roche:** Single-MS and equal-mass MS+MS pair hypotheses use the exact same primary reference independently at `585 nm` and `860 nm`. Added `r1_over_rl1_periastron = (R1/RL1)/(1-e)` and `roche_periastron_warn` (`2` clean eccentric `SB1_M1` binaries warranting periastron tidal review: `5713970515753010944`, `5614797453151031808`).
4. **Pure `SB1_M1` caveats & RVS transit selection:** `49` rows flagged for missing astrometric wobble (`P >= 40 d`). Because `m2_lower` assumes `sin i = 1` and short-period `SB1_M1` orbits dominate the `m2_lower >= 3 Msun` subset (`49/68`, median `P = 11.91 d`), independent RV spectroscopy is required. High-eccentricity (`e >= 0.75`) `SB1_M1` fits can also shift by `>20%` when `rv_invalid_reason = 512` outlier-flagged RVS transits are excluded (e.g. `1948527504290088960`).
5. **Evolution from Color #21 (`c021` -> `c023`):** Of `114` shared `c021` sources, `18` stay in B1/B2, `1` promoted from B3 (`5476577876477650944`), `6` move from B1/B2 to B3 (`Gaia-BH2`/`24`/`25` DR3 neighbor blend, `Gaia-BH4` `GoF=7.9`, `Gaia-BH5` `sig=7.17`, `6907829587034411520` RV deficit), `Gaia-BH15` remains in B3, and all `68` refuted/spurious stay in B5.
6. **Pure `ORBITAL_M1` RVS scatter deficit:** `28` rows flagged via `vari_rad_vel_statistics`.
7. **ZTF eclipses & hierarchical triples:** `75` rows flagged using Trap #14/#15/#17/#18 checks.

## Top 20 Clean Astrometric / Joint Targets (`m2_lower >= 1.4 Msun`)

| Gaia DR4 `source_id` | Method | Bucket | `m2_lower` (M☉) | `P` (d) | `e` | `M_G,0` | `F2/F1` |
|---|---|---|---:|---:|---:|---:|---:|
| `4318465066420528000` | `ASTROSPECTROSB1_M1` | `CLEAN_DARK_COMPACT_REMNANT_SOUTH_OR_BRIGHT` | 30.94 | 4142.85 | 0.726 | 1.88 | 49.74 |
| `1107730481491145216` | `ORBITAL_M1` | `CLEAN_DARK_COMPACT_REMNANT_ZTF_AND_GLARE_VETTED` | 12.98 | 1821.13 | 0.194 | 3.16 | 184.78 |
| `1857856724589659776` | `ORBITAL_LIA_M1` | `CLEAN_DARK_COMPACT_REMNANT_ZTF_AND_GLARE_VETTED` | 12.72 | 1828.48 | 0.480 | 3.15 | 109.60 |
| `5318768172295153664` | `ORBITAL_M1` | `CLEAN_DARK_COMPACT_REMNANT_SOUTH_OR_BRIGHT` | 10.46 | 104.20 | 0.709 | 4.09 | 306.06 |
| `4967649197068254080` | `ORBITAL_M1` | `CLEAN_DARK_COMPACT_REMNANT_SOUTH_OR_BRIGHT` | 10.01 | 172.78 | 0.030 | 11.80 | 376499.38 |
| `4103755493819511168` | `ORBITAL_M1` | `CLEAN_DARK_COMPACT_REMNANT_ZTF_AND_GLARE_VETTED` | 9.06 | 1236.98 | 0.206 | 1.54 | 15.50 |
| `2898663433685425024` | `ASTROSPECTROSB1_M1` | `CLEAN_DARK_COMPACT_REMNANT_SOUTH_OR_BRIGHT` | 9.00 | 1790.25 | 0.426 | 3.36 | 116.06 |
| `4306674419080509312` | `ORBITAL_M1` | `CLEAN_DARK_COMPACT_REMNANT_ZTF_AND_GLARE_VETTED` | 8.73 | 21.65 | 0.000 | 1.51 | 15.83 |
| `1967933059893033472` | `ORBITAL_M1` | `CLEAN_DARK_COMPACT_REMNANT_ZTF_AND_GLARE_VETTED` | 7.83 | 1333.26 | 0.644 | 3.93 | 83.67 |
| `6905816175086865792` | `ASTROSPECTROSB1_M1` | `CLEAN_DARK_COMPACT_REMNANT_ZTF_AND_GLARE_VETTED` | 7.30 | 1984.44 | 0.340 | 5.79 | 703.57 |
| `4794771545020267136` | `ORBITAL_M1` | `CLEAN_DARK_COMPACT_REMNANT_SOUTH_OR_BRIGHT` | 7.15 | 585.95 | 0.432 | 5.81 | 616.17 |
| `4631221011454900864` | `ORBITAL_LIA_M1` | `CLEAN_DARK_COMPACT_REMNANT_SOUTH_OR_BRIGHT` | 7.13 | 1901.82 | 0.064 | 4.06 | 119.40 |
| `2078568806098099840` | `ORBITAL_M1` | `CLEAN_DARK_COMPACT_REMNANT_ZTF_AND_GLARE_VETTED` | 6.91 | 164.13 | 0.661 | 5.02 | 302.59 |
| `4649839827835173120` | `ORBITAL_M1` | `CLEAN_DARK_COMPACT_REMNANT_SOUTH_OR_BRIGHT` | 6.39 | 621.99 | 0.036 | 5.29 | 260.50 |
| `5370984769776187008` | `ORBITAL_M1` | `CLEAN_DARK_COMPACT_REMNANT_SOUTH_OR_BRIGHT` | 5.96 | 2143.75 | 0.854 | 5.89 | 474.44 |
| `3454703849879783936` | `ORBITAL_M1` | `CLEAN_DARK_COMPACT_REMNANT_ZTF_AND_GLARE_VETTED` | 4.98 | 1147.35 | 0.192 | 2.82 | 20.76 |
| `4373465352415301632` | `ORBITAL_LIA_M1` | `CLEAN_DARK_COMPACT_REMNANT_ZTF_AND_GLARE_VETTED` | 4.75 | 185.33 | 0.466 | 4.54 | 81.35 |
| `3059728418141006336` | `ORBITAL_M1` | `CLEAN_DARK_COMPACT_REMNANT_ZTF_AND_GLARE_VETTED` | 3.10 | 2361.76 | 0.114 | 0.21 | 1.08 |
| `4044526172423743488` | `ORBITAL_M1` | `CLEAN_DARK_COMPACT_REMNANT_SOUTH_OR_BRIGHT` | 3.08 | 62.92 | 0.388 | 1.12 | 2.11 |
| `4235627310590648832` | `ORBITAL_LIA_M1` | `CLEAN_DARK_COMPACT_REMNANT_ZTF_AND_GLARE_VETTED` | 2.81 | 925.48 | 0.905 | 4.03 | 19.06 |

## Top 20 Clean Pure `SB1_M1` Targets (`m2_lower >= 1.4 Msun`)

| Gaia DR4 `source_id` | Method | Bucket | `m2_lower` (M☉) | `P` (d) | `e` | `M_G,0` | `F2/F1` |
|---|---|---|---:|---:|---:|---:|---:|
| `5867379085383813888` | `SB1_M1` | `CLEAN_DARK_COMPACT_REMNANT_SOUTH_OR_BRIGHT` | 34.87 | 11.91 | 0.421 | -1.01 | 13.16 |
| `270565283042812800` | `SB1_M1` | `CLEAN_DARK_COMPACT_REMNANT_ZTF_AND_GLARE_VETTED` | 28.84 | 35.08 | 0.347 | 2.41 | 192.14 |
| `5869152528941072512` | `SB1_M1` | `CLEAN_DARK_COMPACT_REMNANT_SOUTH_OR_BRIGHT` | 15.48 | 35.07 | 0.214 | 2.13 | 76.83 |
| `5859123745978924800` | `SB1_M1` | `CLEAN_DARK_COMPACT_REMNANT_SOUTH_OR_BRIGHT` | 14.12 | 17.41 | 0.248 | 1.90 | 53.74 |
| `5614350948356461056` | `SB1_M1` | `CLEAN_DARK_COMPACT_REMNANT_ZTF_AND_GLARE_VETTED` | 11.90 | 4.96 | 0.222 | 2.30 | 49.05 |
| `212443105530934272` | `SB1_M1` | `CLEAN_DARK_COMPACT_REMNANT_ZTF_AND_GLARE_VETTED` | 10.34 | 5.91 | 0.345 | 2.28 | 39.12 |
| `466865320199281792` | `SB1_M1` | `CLEAN_DARK_COMPACT_REMNANT_ZTF_AND_GLARE_VETTED` | 10.15 | 25.52 | 0.336 | -0.26 | 4.70 |
| `5643336342601266304` | `SB1_M1` | `CLEAN_DARK_COMPACT_REMNANT_SOUTH_OR_BRIGHT` | 8.03 | 3.24 | 0.271 | 1.90 | 16.68 |
| `2284152771534481280` | `SB1_M1` | `CLEAN_DARK_COMPACT_REMNANT_ZTF_AND_GLARE_VETTED` | 6.76 | 3.07 | 0.178 | 1.99 | 16.32 |
| `2020955943008113408` | `SB1_M1` | `CLEAN_DARK_COMPACT_REMNANT_ZTF_AND_GLARE_VETTED` | 6.38 | 3.23 | 0.294 | 2.22 | 14.35 |
| `5698820860433243136` | `SB1_M1` | `CLEAN_DARK_COMPACT_REMNANT_ZTF_AND_GLARE_VETTED` | 6.33 | 20.77 | 0.544 | 2.17 | 14.11 |
| `5879113279608899584` | `SB1_M1` | `CLEAN_DARK_COMPACT_REMNANT_SOUTH_OR_BRIGHT` | 6.31 | 9.77 | 0.509 | 2.71 | 20.04 |
| `393705740630646144` | `SB1_M1` | `CLEAN_DARK_COMPACT_REMNANT_ZTF_AND_GLARE_VETTED` | 6.11 | 25.28 | 0.607 | 2.66 | 16.83 |
| `2020552387878667136` | `SB1_M1` | `CLEAN_DARK_COMPACT_REMNANT_ZTF_AND_GLARE_VETTED` | 5.79 | 3.50 | 0.147 | 2.10 | 10.45 |
| `2027052941134429824` | `SB1_M1` | `CLEAN_DARK_COMPACT_REMNANT_ZTF_AND_GLARE_VETTED` | 5.53 | 14.75 | 0.223 | 0.64 | 2.92 |
| `2932052028416774272` | `SB1_M1` | `CLEAN_DARK_COMPACT_REMNANT_ZTF_AND_GLARE_VETTED` | 5.22 | 2.97 | 0.253 | 1.67 | 6.43 |
| `5517102752640559232` | `SB1_M1` | `CLEAN_DARK_COMPACT_REMNANT_SOUTH_OR_BRIGHT` | 5.02 | 7.92 | 0.255 | 2.16 | 8.83 |
| `5713970515753010944` | `SB1_M1` | `CLEAN_DARK_COMPACT_REMNANT_ZTF_AND_GLARE_VETTED` | 4.82 | 3.46 | 0.667 | 1.79 | 5.94 |
| `191236515529854336` | `SB1_M1` | `CLEAN_DARK_COMPACT_REMNANT_ZTF_AND_GLARE_VETTED` | 4.78 | 12.13 | 0.228 | 0.97 | 2.89 |
| `5256031756821220480` | `SB1_M1` | `CLEAN_DARK_COMPACT_REMNANT_SOUTH_OR_BRIGHT` | 4.75 | 27.40 | 0.286 | 1.18 | 3.13 |

## Figures

![5-Bucket and Methods](../figures/fig1_dr4_nss_5bucket_and_methods.png)
![Host CMD](../figures/fig2_host_cmd_by_bucket.png)
![Period vs m2_lower](../figures/fig3_period_vs_m2_lower_landscape.png)
![Clean Sub-Classes](../figures/fig4_clean_remnant_mass_subclasses.png)
