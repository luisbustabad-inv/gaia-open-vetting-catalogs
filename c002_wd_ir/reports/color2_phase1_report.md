# Color #2 — Phase 1 Report: 100 pc White Dwarf Infrared Excess Census & Deblending Audit

## 1. Gaia DR3 100 pc White Dwarf Census Breakdown
- Total base 100 pc Gaia DR3 white dwarfs (`plx >= 10`, `plx - 3*err >= 10`, `SNR_plx/BP/RP >= 10`): **16385**
  - `cool_clean`: **3289**
  - `cstar_flagged`: **6516**
  - `high_ruwe_clean_cstar`: **304**
  - `warm_clean`: **6276**

## 2. Positive Control Gate (5/5 Known Dusty WDs)
- **PASS (5/5)**: All five known dusty white dwarfs cleanly recovered in LS-DR10 Tractor (`PSF`, `wisemask_w1==0`, `fracflux_w1<0.20`, and all 4 high-PM controls `COMOVING` with 15 mas/yr CatWISE floor).

| Control | Gaia DR3 source_id | BP-RP | W1 (LS Vega) | W2 (LS Vega) | fracflux_W1 | pm_verdict | sigma_GW1_LS | sigma_GW2_LS |
|---|---|---:|---:|---:|---:|---|---:|---:|
| WD 1145+017 | 3796414192429498880 | -0.171 | 16.97 | 16.36 | 0.082 | UNINFORMATIVE | 6.51 | 7.93 |
| GD 56 | 3251748915515143296 | -0.145 | 13.87 | 13.00 | 0.019 | COMOVING | 21.75 | 19.94 |
| WD 0145+234 | 291057843317534464 | -0.058 | 13.56 | 13.24 | 0.026 | COMOVING | 9.01 | 7.62 |
| G29-38 | 2660358032257156736 | 0.030 | 11.55 | 10.75 | 0.007 | COMOVING | 15.69 | 18.36 |
| LSPM J0207+3331 | 325899163483416704 | 0.855 | 15.15 | 14.18 | 0.055 | COMOVING | 7.24 | 9.45 |

## 3. Empirical Cooling Locus (`ls_gw1`, calibration `fracflux_w1 < 0.20`)
- Covered range: `BP-RP` in **[-0.35, 1.50]**
- Cool-WD max `sigma_mad` (`BP-RP >= 0.85`): **0.1429 mag**

| BP-RP | N | Median G-W1 | sigma_MAD | sigma_intrinsic | upper_sigma |
|---:|---:|---:|---:|---:|---:|
| -0.35 | 35 | -0.794 | 0.092 | 0.090 | 0.090 |
| -0.30 | 73 | -0.724 | 0.068 | 0.066 | 0.066 |
| -0.25 | 88 | -0.657 | 0.101 | 0.100 | 0.109 |
| -0.20 | 96 | -0.557 | 0.089 | 0.087 | 0.105 |
| -0.15 | 125 | -0.461 | 0.102 | 0.100 | 0.100 |
| -0.10 | 134 | -0.391 | 0.102 | 0.100 | 0.111 |
| -0.05 | 125 | -0.298 | 0.087 | 0.084 | 0.116 |
| -0.00 | 127 | -0.206 | 0.106 | 0.103 | 0.185 |
| 0.05 | 124 | -0.132 | 0.112 | 0.109 | 0.185 |
| 0.10 | 139 | -0.023 | 0.131 | 0.128 | 0.144 |
| 0.15 | 148 | 0.058 | 0.103 | 0.100 | 0.140 |
| 0.20 | 150 | 0.175 | 0.114 | 0.110 | 0.115 |
| 0.25 | 165 | 0.269 | 0.105 | 0.099 | 0.121 |
| 0.30 | 149 | 0.358 | 0.133 | 0.129 | 0.150 |
| 0.35 | 151 | 0.513 | 0.141 | 0.137 | 0.143 |
| 0.40 | 188 | 0.613 | 0.110 | 0.106 | 0.130 |
| 0.45 | 197 | 0.687 | 0.128 | 0.125 | 0.131 |
| 0.50 | 202 | 0.774 | 0.100 | 0.094 | 0.152 |
| 0.55 | 207 | 0.865 | 0.136 | 0.131 | 0.143 |
| 0.60 | 181 | 0.960 | 0.124 | 0.120 | 0.139 |
| 0.65 | 146 | 1.062 | 0.123 | 0.118 | 0.141 |
| 0.70 | 138 | 1.130 | 0.136 | 0.132 | 0.132 |
| 0.75 | 145 | 1.219 | 0.114 | 0.108 | 0.113 |
| 0.80 | 132 | 1.301 | 0.122 | 0.117 | 0.133 |
| 0.85 | 146 | 1.392 | 0.138 | 0.132 | 0.143 |
| 0.90 | 154 | 1.462 | 0.129 | 0.123 | 0.123 |
| 0.95 | 133 | 1.519 | 0.143 | 0.138 | 0.138 |
| 1.00 | 121 | 1.589 | 0.129 | 0.123 | 0.123 |
| 1.05 | 120 | 1.623 | 0.118 | 0.112 | 0.180 |
| 1.10 | 144 | 1.701 | 0.143 | 0.137 | 0.148 |
| 1.15 | 141 | 1.743 | 0.118 | 0.110 | 0.124 |
| 1.20 | 115 | 1.786 | 0.107 | 0.098 | 0.128 |
| 1.25 | 108 | 1.810 | 0.094 | 0.083 | 0.160 |
| 1.30 | 86 | 1.824 | 0.082 | 0.071 | 0.143 |
| 1.35 | 58 | 1.828 | 0.081 | 0.068 | 0.116 |
| 1.40 | 44 | 1.845 | 0.118 | 0.106 | 0.120 |
| 1.45 | 33 | 1.913 | 0.073 | 0.057 | 0.057 |
| 1.50 | 23 | 1.913 | 0.076 | 0.069 | 0.069 |

## 4. Block 1 Audit — Murillo-Ojeda et al. (2026, 456 sources)
- `OUTSIDE_LS_DR10`: **158**
- `TRACTOR_EXCESS_VANISHES_HEAVY_BLEND`: **82**
- `DEBLENDED_CONFIRMED_CLEAN`: **68**
- `TRACTOR_EXCESS_VANISHES_SUBTLE`: **47**
- `MODERATE_OR_NIR_ONLY`: **45**
- `DEBLENDED_CONFIRMED_CROWDED`: **40**
- `LS_ARTIFACT_OR_MASKED`: **10**
- `PM_STATIC_CONTAMINANT`: **6**

### Sample of Flagged / Refuted Block 1 Sources (first 30)
| Gaia DR3 source_id | m26_type | m26_beg | audit_class | type | fracflux_W1 | sigma_GW1_CW | sigma_GW1_LS | pm_verdict | nb_6arcsec |
|---|---|---|---|:---:|---:|---:|---:|---|---:|
| 5796522295446352000 | tentative | WISE/WISE.W1 | `LS_ARTIFACT_OR_MASKED` | PSF | 3.848 | 5.37 | 0.38 | UNINFORMATIVE | 1 |
| 2610488514148351360 | reliable | WISE/WISE.W1 | `LS_ARTIFACT_OR_MASKED` | PSF | 2.596 | nan | -0.18 | NO_PM | 1 |
| 6739368733323729408 | reliable | WISE/WISE.W1 | `LS_ARTIFACT_OR_MASKED` | PSF | 2.145 | 1.87 | 1.03 | UNINFORMATIVE | 1 |
| 4975675979846660608 | tentative | Paranal/VISTA.J | `LS_ARTIFACT_OR_MASKED` | PSF | 1.387 | nan | 45.17 | NO_PM | 0 |
| 6485572518732377856 | reliable | WISE/WISE.W1 | `LS_ARTIFACT_OR_MASKED` | PSF | 0.897 | 1.11 | -0.12 | TENSION_OTHER | 2 |
| 5805893669263113088 | reliable | Paranal/VISTA.J | `LS_ARTIFACT_OR_MASKED` | PSF | 0.826 | 3.26 | 6.18 | UNINFORMATIVE | 2 |
| 2361264618662161920 | reliable | WISE/WISE.W1 | `LS_ARTIFACT_OR_MASKED` | PSF | 0.573 | 2.12 | 8.24 | UNINFORMATIVE | 0 |
| 4799224635833122304 | tentative | WISE/WISE.W1 | `LS_ARTIFACT_OR_MASKED` | PSF | 0.572 | 1.95 | -0.05 | COMOVING | 4 |
| 4973110338182109440 | reliable | WISE/WISE.W1 | `LS_ARTIFACT_OR_MASKED` | PSF | 0.341 | 3.69 | 4.52 | UNINFORMATIVE | 0 |
| 711744456827031680 | tentative | WISE/WISE.W1 | `LS_ARTIFACT_OR_MASKED` | PSF | 0.332 | 3.47 | 6.37 | COMOVING | 0 |
| 6244685498364060800 | tentative | WISE/WISE.W1 | `PM_STATIC_CONTAMINANT` | PSF | 1836.129 | 4.81 | 4.41 | STATIC_CONTAMINANT | 3 |
| 3083915298828722304 | reliable | WISE/WISE.W1 | `PM_STATIC_CONTAMINANT` | PSF | 4.331 | 2.99 | 4.48 | STATIC_CONTAMINANT | 0 |
| 2754002711744980480 | tentative | UKIRT/UKIDSS.K | `PM_STATIC_CONTAMINANT` | PSF | 3.521 | 4.80 | 0.21 | STATIC_CONTAMINANT | 1 |
| 6594344352209483264 | tentative | WISE/WISE.W1 | `PM_STATIC_CONTAMINANT` | PSF | 3.291 | 7.25 | 7.13 | STATIC_CONTAMINANT | 0 |
| 5478389704134936832 | reliable | OAJ/JPAS.J0670 | `PM_STATIC_CONTAMINANT` | PSF | 0.431 | 4.12 | 12.08 | STATIC_CONTAMINANT | 2 |
| 3744078023062858624 | reliable | WISE/WISE.W1 | `PM_STATIC_CONTAMINANT` | PSF | 0.199 | 0.39 | -0.93 | STATIC_CONTAMINANT | 0 |
| 2770647462363429376 | tentative | WISE/WISE.W1 | `TRACTOR_EXCESS_VANISHES_HEAVY_BLEND` | PSF | 5179.859 | nan | -1.29 | NO_PM | 2 |
| 3547000253230686080 | tentative | WISE/WISE.W1 | `TRACTOR_EXCESS_VANISHES_HEAVY_BLEND` | PSF | 1084.360 | 1.36 | -1.95 | UNINFORMATIVE | 4 |
| 6587987839266863104 | reliable | WISE/WISE.W1 | `TRACTOR_EXCESS_VANISHES_HEAVY_BLEND` | PSF | 576.490 | 2.20 | 0.01 | UNINFORMATIVE | 1 |
| 4851810390042086400 | reliable | WISE/WISE.W1 | `TRACTOR_EXCESS_VANISHES_HEAVY_BLEND` | PSF | 40.627 | 0.28 | 0.47 | UNINFORMATIVE | 2 |
| 6174133517998062720 | tentative | WISE/WISE.W1 | `TRACTOR_EXCESS_VANISHES_HEAVY_BLEND` | PSF | 20.613 | 3.17 | -9.08 | TENSION_OTHER | 1 |
| 5803547624984209792 | reliable | WISE/WISE.W1 | `TRACTOR_EXCESS_VANISHES_HEAVY_BLEND` | PSF | 14.619 | nan | nan | NO_PM | 2 |
| 6881407218815314432 | tentative | WISE/WISE.W1 | `TRACTOR_EXCESS_VANISHES_HEAVY_BLEND` | PSF | 13.878 | nan | 0.14 | NO_PM | 1 |
| 4745205698279549312 | tentative | WISE/WISE.W1 | `TRACTOR_EXCESS_VANISHES_HEAVY_BLEND` | PSF | 13.530 | 2.39 | -0.50 | TENSION_OTHER | 3 |
| 4347700805681797120 | reliable | WISE/WISE.W1 | `TRACTOR_EXCESS_VANISHES_HEAVY_BLEND` | PSF | 10.084 | 4.08 | -1.66 | COMOVING | 0 |
| 6798697422981741056 | tentative | WISE/WISE.W1 | `TRACTOR_EXCESS_VANISHES_HEAVY_BLEND` | PSF | 5.468 | 4.07 | 1.49 | UNINFORMATIVE | 1 |
| 6648299934700892160 | reliable | WISE/WISE.W1 | `TRACTOR_EXCESS_VANISHES_HEAVY_BLEND` | PSF | 5.373 | 1.68 | -1.73 | COMOVING | 3 |
| 6485447625377401984 | reliable | WISE/WISE.W1 | `TRACTOR_EXCESS_VANISHES_HEAVY_BLEND` | PSF | 5.119 | 1.58 | -1.27 | UNINFORMATIVE | 1 |
| 3595757684047181312 | tentative | WISE/WISE.W1 | `TRACTOR_EXCESS_VANISHES_HEAVY_BLEND` | PSF | 5.049 | nan | -1.50 | NO_PM | 3 |
| 5776226341580905600 | tentative | WISE/WISE.W1 | `TRACTOR_EXCESS_VANISHES_HEAVY_BLEND` | PSF | 4.901 | 3.26 | -0.34 | UNINFORMATIVE | 3 |

## 5. Block 2A — Cool Clean 100 pc WDs (`BP-RP >= 0.86`, outside Murillo-Ojeda+26)
- `total_in_stratum`: **3289**
- `beyond_locus_bp_rp`: **162**
- `inside_ls_dr10`: **2252**
- `ls_psf_clean_w1_not_static_in_locus`: **901**
- `clean_w2_snr5`: **482**
- `tier1_gold_dualband`: **6**
- `tier2_redtail_w2`: **0**
- `tier3_watchlist`: **23**
- `cw_apparent_ge4sig_in_ls`: **17**
- `cw_rejected_by_tractor_or_pm`: **14**
- `hruwe_total`: **304**
- `hruwe_tier1`: **0**
- `hruwe_tier2`: **0**
- `hruwe_tier3`: **0**

### Cool WD Tier 1, 2 & 3 Candidates (29 targets; showing top 40)
| Gaia DR3 source_id | Tier | G | BP-RP | d(pc) | W1_LS | W2_LS | sigma_GW1_up | sigma_GW2_up | sigma_W1W2_up | fracflux_W1 | pm_verdict | nb_6arcsec |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|
| 3834915417437497088 | Tier1_Gold_DualBand | 17.50 | 1.021 | 80.1 | 13.89 | 13.70 | 13.69 | 9.61 | 1.06 | 0.010 | COMOVING | 1 |
| 4357309158618673024 | Tier1_Gold_DualBand | 17.97 | 1.260 | 90.7 | 13.97 | 13.81 | 14.00 | 7.09 | 0.39 | 0.022 | COMOVING | 0 |
| 2603586742221130496 | Tier1_Gold_DualBand | 19.10 | 1.058 | 70.7 | 15.59 | 15.44 | 10.66 | 6.25 | 0.67 | 0.000 | NO_PM | 0 |
| 4860937715238641792 | Tier1_Gold_DualBand | 19.06 | 0.901 | 83.4 | 16.99 | 16.59 | 4.71 | 3.93 | 2.41 | 0.328 | UNINFORMATIVE | 1 |
| 655245124121246720 | Tier1_Gold_DualBand | 18.65 | 0.896 | 63.6 | 16.51 | 16.27 | 5.32 | 3.57 | 1.42 | 0.081 | UNINFORMATIVE | 0 |
| 3275979398716956160 | Tier1_Gold_DualBand | 19.60 | 0.898 | 86.2 | 17.35 | 17.05 | 5.73 | 3.57 | 1.22 | 0.000 | UNINFORMATIVE | 0 |
| 1793120808535107072 | Tier3_Watchlist | 18.92 | 1.311 | 57.1 | 16.86 | 15.56 | 1.66 | 5.23 | 7.95 | 0.182 | COMOVING | 1 |
| 6797592203340694016 | Tier3_Watchlist | 19.09 | 0.949 | 92.8 | 17.47 | 16.06 | 0.66 | 4.28 | 5.54 | 0.260 | NO_PM | 0 |
| 2557815649409852544 | Tier3_Watchlist | 19.17 | 1.330 | 63.4 | 17.32 | 16.24 | 0.18 | 3.95 | 5.95 | 0.340 | COMOVING | 2 |
| 3696497653803224704 | Tier3_Watchlist | 19.51 | 0.992 | 85.0 | 17.56 | 16.96 | 2.56 | 3.60 | 2.27 | 0.189 | UNINFORMATIVE | 0 |
| 311899773416896000 | Tier3_Watchlist | 19.23 | 0.948 | 90.3 | 16.87 | 16.54 | 5.93 | 3.25 | 1.17 | 0.180 | UNINFORMATIVE | 1 |
| 2386503766343681152 | Tier3_Watchlist | 19.23 | 1.064 | 79.2 | 16.67 | 16.47 | 5.27 | 3.22 | 0.82 | 0.133 | UNINFORMATIVE | 2 |
| 4347406510222459008 | Tier3_Watchlist | 19.44 | 1.298 | 74.0 | 16.85 | 16.52 | 5.18 | 3.21 | 1.24 | 0.052 | UNINFORMATIVE | 0 |
| 1146403741412820864 | Tier3_Watchlist | 17.90 | 0.890 | 39.8 | 15.72 | 15.66 | 5.69 | 3.15 | 0.41 | 0.024 | TENSION_OTHER | 0 |
| 707408841962407936 | Tier3_Watchlist | 18.49 | 0.904 | 74.8 | 16.45 | 16.21 | 4.42 | 3.11 | 1.47 | 0.253 | UNINFORMATIVE | 0 |
| 3667855139676395520 | Tier3_Watchlist | 19.35 | 1.068 | 87.1 | 17.06 | 16.60 | 3.66 | 3.08 | 1.94 | 0.153 | UNINFORMATIVE | 0 |
| 2784262989728165888 | Tier3_Watchlist | 18.54 | 1.020 | 62.2 | 17.06 | 16.23 | -0.81 | 2.92 | 4.20 | 0.114 | UNINFORMATIVE | 1 |
| 3599875737346093696 | Tier3_Watchlist | 18.00 | 1.148 | 51.0 | 15.68 | 15.43 | 4.55 | 2.72 | 1.26 | 0.143 | TENSION_OTHER | 1 |
| 1055533400343235456 | Tier3_Watchlist | 19.88 | 1.229 | 82.7 | 17.42 | 17.14 | 4.19 | 2.60 | 0.83 | 0.297 | COMOVING | 2 |
| 16599361404800256 | Tier3_Watchlist | 18.88 | 1.104 | 70.8 | 16.63 | 16.18 | 3.66 | 2.55 | 1.88 | 0.000 | UNINFORMATIVE | 0 |
| 1425236724824667520 | Tier3_Watchlist | 17.90 | 1.228 | 41.1 | 15.41 | 15.34 | 4.71 | 2.31 | 0.01 | 0.025 | UNINFORMATIVE | 0 |
| 2742718080312489088 | Tier3_Watchlist | 19.21 | 1.101 | 80.3 | 16.17 | 16.53 | 8.68 | 2.29 | -1.39 | 0.000 | NO_PM | 1 |
| 1097175444739973248 | Tier3_Watchlist | 19.29 | 1.002 | 79.2 | 17.06 | 17.68 | 4.90 | 0.05 | -2.01 | 0.191 | COMOVING | 2 |
| 2480784311444314880 | Tier3_Watchlist | 20.19 | 1.007 | 65.3 | 17.85 | 18.99 | 4.71 | -0.35 | -1.02 | 0.171 | UNINFORMATIVE | 0 |
| 2872720967925458560 | Tier3_Watchlist | 19.06 | 0.930 | 87.0 | 16.47 | 17.94 | 8.20 | -0.79 | -3.61 | 0.048 | UNINFORMATIVE | 0 |
| 3229045645373457280 | Tier3_Watchlist | 19.19 | 1.162 | 70.6 | 16.93 | 17.91 | 3.86 | -1.07 | -2.33 | 0.200 | UNINFORMATIVE | 0 |
| 6801536563865421568 | Tier3_Watchlist | 19.56 | 1.406 | 74.9 | 16.34 | 15.61 | 11.86 | nan | nan | 0.265 | NO_PM | 2 |
| 2868367245477025920 | Tier3_Watchlist | 19.66 | 1.434 | 74.7 | 17.31 | 16.93 | 4.94 | nan | nan | 0.096 | UNINFORMATIVE | 0 |
| 3187955658893497600 | Tier3_Watchlist | 20.28 | 1.443 | 80.3 | 17.86 | 17.67 | 4.84 | nan | nan | 0.179 | UNINFORMATIVE | 1 |

## 6. Block 2B — High-RUWE Clean-C* 100 pc WDs Tier 1 & 2 (0 targets)
