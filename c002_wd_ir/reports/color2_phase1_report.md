# Color #2 — Phase 1 Report: 100 pc White Dwarf Infrared Excess Census & Deblending Audit

## 1. Gaia DR3 100 pc White Dwarf Census Breakdown
- Total base 100 pc Gaia DR3 white dwarfs (`plx >= 10`, `plx - 3*err >= 10`, `SNR_plx/BP/RP >= 10`): **22932**
  - `cool_clean`: **4406**
  - `cstar_flagged`: **9721**
  - `high_ruwe_clean_cstar`: **489**
  - `warm_clean`: **8316**

## 2. Positive Control Gate (5/5 Known Dusty WDs)
- **PASS (5/5)**: All five known dusty white dwarfs cleanly recovered in LS-DR10 Tractor (`PSF`, `wisemask_w1==0`, `fracflux_w1<0.20`, and all 4 high-PM controls `COMOVING` with 15 mas/yr CatWISE floor).

| Control | Gaia DR3 source_id | BP-RP | W1 (LS Vega) | W2 (LS Vega) | fracflux_W1 | pm_verdict | sigma_GW1_LS | sigma_GW2_LS |
|---|---|---:|---:|---:|---:|---|---:|---:|
| WD 1145+017 | 3796414192429498880 | -0.171 | 16.97 | 16.36 | 0.082 | UNINFORMATIVE | 6.54 | 8.12 |
| GD 56 | 3251748915515143296 | -0.145 | 13.87 | 13.00 | 0.019 | COMOVING | 22.93 | 20.12 |
| WD 0145+234 | 291057843317534464 | -0.058 | 13.56 | 13.24 | 0.026 | COMOVING | 9.02 | 8.61 |
| G29-38 | 2660358032257156736 | 0.030 | 11.55 | 10.75 | 0.007 | COMOVING | 15.54 | 17.99 |
| LSPM J0207+3331 | 325899163483416704 | 0.855 | 15.15 | 14.18 | 0.055 | COMOVING | 7.21 | 9.88 |

## 3. Empirical Cooling Locus (`ls_gw1`, calibration `fracflux_w1 < 0.20`)
- Covered range: `BP-RP` in **[-0.35, 1.50]**
- Cool-WD max `sigma_mad` (`BP-RP >= 0.85`): **0.1362 mag**

| BP-RP | N | Median G-W1 | sigma_MAD | sigma_intrinsic | upper_sigma |
|---:|---:|---:|---:|---:|---:|
| -0.35 | 43 | -0.795 | 0.093 | 0.092 | 0.092 |
| -0.30 | 92 | -0.719 | 0.062 | 0.061 | 0.061 |
| -0.25 | 116 | -0.656 | 0.097 | 0.096 | 0.115 |
| -0.20 | 132 | -0.552 | 0.094 | 0.093 | 0.097 |
| -0.15 | 163 | -0.463 | 0.097 | 0.095 | 0.095 |
| -0.10 | 164 | -0.394 | 0.097 | 0.095 | 0.113 |
| -0.05 | 154 | -0.304 | 0.089 | 0.086 | 0.112 |
| -0.00 | 152 | -0.212 | 0.110 | 0.107 | 0.169 |
| 0.05 | 146 | -0.131 | 0.111 | 0.108 | 0.183 |
| 0.10 | 166 | -0.032 | 0.125 | 0.122 | 0.136 |
| 0.15 | 182 | 0.058 | 0.106 | 0.103 | 0.136 |
| 0.20 | 187 | 0.173 | 0.121 | 0.118 | 0.120 |
| 0.25 | 205 | 0.267 | 0.108 | 0.103 | 0.125 |
| 0.30 | 188 | 0.364 | 0.142 | 0.138 | 0.141 |
| 0.35 | 189 | 0.511 | 0.124 | 0.119 | 0.138 |
| 0.40 | 225 | 0.606 | 0.103 | 0.099 | 0.132 |
| 0.45 | 236 | 0.684 | 0.120 | 0.117 | 0.131 |
| 0.50 | 246 | 0.773 | 0.100 | 0.094 | 0.126 |
| 0.55 | 245 | 0.864 | 0.131 | 0.126 | 0.127 |
| 0.60 | 214 | 0.961 | 0.123 | 0.119 | 0.145 |
| 0.65 | 185 | 1.062 | 0.124 | 0.119 | 0.139 |
| 0.70 | 173 | 1.123 | 0.139 | 0.135 | 0.137 |
| 0.75 | 174 | 1.220 | 0.121 | 0.116 | 0.117 |
| 0.80 | 163 | 1.302 | 0.124 | 0.119 | 0.119 |
| 0.85 | 179 | 1.385 | 0.138 | 0.133 | 0.136 |
| 0.90 | 186 | 1.455 | 0.133 | 0.128 | 0.128 |
| 0.95 | 158 | 1.524 | 0.136 | 0.131 | 0.139 |
| 1.00 | 147 | 1.589 | 0.120 | 0.113 | 0.113 |
| 1.05 | 148 | 1.625 | 0.115 | 0.109 | 0.149 |
| 1.10 | 169 | 1.702 | 0.131 | 0.125 | 0.146 |
| 1.15 | 165 | 1.743 | 0.119 | 0.112 | 0.131 |
| 1.20 | 138 | 1.772 | 0.110 | 0.102 | 0.126 |
| 1.25 | 130 | 1.805 | 0.123 | 0.115 | 0.164 |
| 1.30 | 104 | 1.824 | 0.092 | 0.082 | 0.146 |
| 1.35 | 66 | 1.831 | 0.084 | 0.071 | 0.128 |
| 1.40 | 47 | 1.845 | 0.128 | 0.118 | 0.122 |
| 1.45 | 38 | 1.916 | 0.079 | 0.068 | 0.068 |
| 1.50 | 27 | 1.913 | 0.086 | 0.079 | 0.079 |

## 4. Block 1 Audit — Murillo-Ojeda et al. (2026, 456 sources)
- `OUTSIDE_LS_DR10`: **158**
- `TRACTOR_EXCESS_VANISHES_HEAVY_BLEND`: **79**
- `DEBLENDED_CONFIRMED_CLEAN`: **69**
- `TRACTOR_EXCESS_VANISHES_SUBTLE`: **47**
- `MODERATE_OR_NIR_ONLY`: **45**
- `DEBLENDED_CONFIRMED_CROWDED`: **40**
- `LS_ARTIFACT_OR_MASKED`: **10**
- `PM_STATIC_CONTAMINANT`: **8**

### Sample of Flagged / Refuted Block 1 Sources (first 30)
| Gaia DR3 source_id | m26_type | m26_beg | audit_class | type | fracflux_W1 | sigma_GW1_CW | sigma_GW1_LS | pm_verdict | nb_6arcsec |
|---|---|---|---|:---:|---:|---:|---:|---|---:|
| 5796522295446352000 | tentative | WISE/WISE.W1 | `LS_ARTIFACT_OR_MASKED` | PSF | 3.848 | 5.32 | 0.37 | UNINFORMATIVE | 1 |
| 2610488514148351360 | reliable | WISE/WISE.W1 | `LS_ARTIFACT_OR_MASKED` | PSF | 2.596 | — | -0.18 | NO_PM | 1 |
| 6739368733323729408 | reliable | WISE/WISE.W1 | `LS_ARTIFACT_OR_MASKED` | PSF | 2.145 | 1.76 | 0.99 | UNINFORMATIVE | 1 |
| 4975675979846660608 | tentative | Paranal/VISTA.J | `LS_ARTIFACT_OR_MASKED` | PSF | 1.387 | — | 45.61 | NO_PM | 0 |
| 6485572518732377856 | reliable | WISE/WISE.W1 | `LS_ARTIFACT_OR_MASKED` | PSF | 0.897 | 1.08 | -0.11 | TENSION_OTHER | 2 |
| 5805893669263113088 | reliable | Paranal/VISTA.J | `LS_ARTIFACT_OR_MASKED` | PSF | 0.826 | 3.17 | 6.14 | UNINFORMATIVE | 2 |
| 2361264618662161920 | reliable | WISE/WISE.W1 | `LS_ARTIFACT_OR_MASKED` | PSF | 0.573 | 2.18 | 8.55 | UNINFORMATIVE | 0 |
| 4799224635833122304 | tentative | WISE/WISE.W1 | `LS_ARTIFACT_OR_MASKED` | PSF | 0.572 | 1.80 | 0.01 | COMOVING | 4 |
| 4973110338182109440 | reliable | WISE/WISE.W1 | `LS_ARTIFACT_OR_MASKED` | PSF | 0.341 | 3.60 | 4.44 | UNINFORMATIVE | 0 |
| 711744456827031680 | tentative | WISE/WISE.W1 | `LS_ARTIFACT_OR_MASKED` | PSF | 0.332 | 3.44 | 6.11 | COMOVING | 0 |
| 6244685498364060800 | tentative | WISE/WISE.W1 | `PM_STATIC_CONTAMINANT` | PSF | 1836.129 | 4.65 | 4.42 | STATIC_CONTAMINANT | 3 |
| 3083915298828722304 | reliable | WISE/WISE.W1 | `PM_STATIC_CONTAMINANT` | PSF | 4.331 | 2.91 | 4.43 | STATIC_CONTAMINANT | 0 |
| 2754002711744980480 | tentative | UKIRT/UKIDSS.K | `PM_STATIC_CONTAMINANT` | PSF | 3.521 | 4.64 | 0.23 | STATIC_CONTAMINANT | 1 |
| 6594344352209483264 | tentative | WISE/WISE.W1 | `PM_STATIC_CONTAMINANT` | PSF | 3.291 | 7.02 | 7.79 | STATIC_CONTAMINANT | 0 |
| 5771473526474110720 | tentative | WISE/WISE.W1 | `PM_STATIC_CONTAMINANT` | PSF | 3.157 | 4.22 | -1.08 | STATIC_CONTAMINANT | 2 |
| 6356008370617387392 | tentative | WISE/WISE.W1 | `PM_STATIC_CONTAMINANT` | PSF | 1.805 | 4.78 | -0.78 | STATIC_CONTAMINANT | 2 |
| 5478389704134936832 | reliable | OAJ/JPAS.J0670 | `PM_STATIC_CONTAMINANT` | PSF | 0.431 | 4.11 | 12.65 | STATIC_CONTAMINANT | 2 |
| 3744078023062858624 | reliable | WISE/WISE.W1 | `PM_STATIC_CONTAMINANT` | PSF | 0.199 | 0.33 | -0.87 | STATIC_CONTAMINANT | 0 |
| 2770647462363429376 | tentative | WISE/WISE.W1 | `TRACTOR_EXCESS_VANISHES_HEAVY_BLEND` | PSF | 5179.859 | — | -1.27 | NO_PM | 2 |
| 3547000253230686080 | tentative | WISE/WISE.W1 | `TRACTOR_EXCESS_VANISHES_HEAVY_BLEND` | PSF | 1084.360 | 1.33 | -1.98 | UNINFORMATIVE | 4 |
| 6587987839266863104 | reliable | WISE/WISE.W1 | `TRACTOR_EXCESS_VANISHES_HEAVY_BLEND` | PSF | 576.490 | 2.20 | 0.01 | UNINFORMATIVE | 1 |
| 4851810390042086400 | reliable | WISE/WISE.W1 | `TRACTOR_EXCESS_VANISHES_HEAVY_BLEND` | PSF | 40.627 | 0.27 | 0.46 | UNINFORMATIVE | 2 |
| 6174133517998062720 | tentative | WISE/WISE.W1 | `TRACTOR_EXCESS_VANISHES_HEAVY_BLEND` | PSF | 20.613 | 3.08 | -8.96 | TENSION_OTHER | 1 |
| 5803547624984209792 | reliable | WISE/WISE.W1 | `TRACTOR_EXCESS_VANISHES_HEAVY_BLEND` | PSF | 14.619 | 29.55 | — | UNINFORMATIVE | 2 |
| 6881407218815314432 | tentative | WISE/WISE.W1 | `TRACTOR_EXCESS_VANISHES_HEAVY_BLEND` | PSF | 13.878 | 7.78 | 0.11 | UNINFORMATIVE | 1 |
| 4745205698279549312 | tentative | WISE/WISE.W1 | `TRACTOR_EXCESS_VANISHES_HEAVY_BLEND` | PSF | 13.530 | 2.35 | -0.48 | TENSION_OTHER | 3 |
| 4347700805681797120 | reliable | WISE/WISE.W1 | `TRACTOR_EXCESS_VANISHES_HEAVY_BLEND` | PSF | 10.084 | 4.36 | -1.73 | COMOVING | 0 |
| 6798697422981741056 | tentative | WISE/WISE.W1 | `TRACTOR_EXCESS_VANISHES_HEAVY_BLEND` | PSF | 5.468 | 3.93 | 1.52 | UNINFORMATIVE | 1 |
| 6648299934700892160 | reliable | WISE/WISE.W1 | `TRACTOR_EXCESS_VANISHES_HEAVY_BLEND` | PSF | 5.373 | 1.59 | -1.76 | COMOVING | 3 |
| 6485447625377401984 | reliable | WISE/WISE.W1 | `TRACTOR_EXCESS_VANISHES_HEAVY_BLEND` | PSF | 5.119 | 1.41 | -1.22 | UNINFORMATIVE | 1 |

## 5. Block 2A — Cool Clean 100 pc WDs (`BP-RP >= 0.86`, outside Murillo-Ojeda+26)
- `total_in_stratum`: **4406**
- `beyond_locus_bp_rp`: **212**
- `inside_ls_dr10`: **2976**
- `ls_psf_clean_w1_not_static_in_locus`: **1109**
- `clean_w2_snr5`: **634**
- `tier1_gold_dualband`: **12**
- `tier2_redtail_w2`: **0**
- `tier3_watchlist`: **24**
- `cw_apparent_ge4sig_in_ls`: **44**
- `cw_rejected_by_tractor_or_pm`: **42**
- `hruwe_total`: **489**
- `hruwe_tier1`: **0**
- `hruwe_tier2`: **0**
- `hruwe_tier3`: **0**

### Cool WD Tier 1, 2 & 3 Candidates (36 targets; showing top 40)
| Gaia DR3 source_id | Tier | G | BP-RP | d(pc) | W1_LS | W2_LS | sigma_GW1_up | sigma_GW2_up | sigma_W1W2_up | fracflux_W1 | pm_verdict | nb_6arcsec |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|
| 3834915417437497088 | Tier1_Gold_DualBand | 17.50 | 1.021 | 80.1 | 13.89 | 13.70 | 15.66 | 10.18 | 1.11 | 0.010 | COMOVING | 1 |
| 6801536563865421568 | Tier1_Gold_DualBand | 19.56 | 1.406 | 74.9 | 16.34 | 15.61 | 11.53 | 9.98 | 4.77 | 0.265 | NO_PM | 2 |
| 2603586742221130496 | Tier1_Gold_DualBand | 19.10 | 1.058 | 70.7 | 15.59 | 15.44 | 12.49 | 7.14 | 0.75 | 0.000 | NO_PM | 0 |
| 4357309158618673024 | Tier1_Gold_DualBand | 17.97 | 1.260 | 90.7 | 13.97 | 13.81 | 13.65 | 6.48 | 0.43 | 0.022 | COMOVING | 0 |
| 4860937715238641792 | Tier1_Gold_DualBand | 19.06 | 0.901 | 83.4 | 16.99 | 16.59 | 4.59 | 5.17 | 2.44 | 0.328 | UNINFORMATIVE | 1 |
| 655245124121246720 | Tier1_Gold_DualBand | 18.65 | 0.896 | 63.6 | 16.51 | 16.27 | 5.21 | 4.63 | 1.45 | 0.081 | UNINFORMATIVE | 0 |
| 3275979398716956160 | Tier1_Gold_DualBand | 19.60 | 0.898 | 86.2 | 17.35 | 17.05 | 5.61 | 4.25 | 1.24 | 0.000 | UNINFORMATIVE | 0 |
| 1146403741412820864 | Tier1_Gold_DualBand | 17.90 | 0.890 | 39.8 | 15.72 | 15.66 | 5.63 | 4.12 | 0.44 | 0.024 | TENSION_OTHER | 0 |
| 707408841962407936 | Tier1_Gold_DualBand | 18.49 | 0.904 | 74.8 | 16.45 | 16.21 | 4.31 | 4.12 | 1.54 | 0.253 | UNINFORMATIVE | 0 |
| 311899773416896000 | Tier1_Gold_DualBand | 19.23 | 0.948 | 90.3 | 16.87 | 16.54 | 5.87 | 3.94 | 1.50 | 0.180 | UNINFORMATIVE | 1 |
| 5208779965420584064 | Tier1_Gold_DualBand | 19.09 | 0.936 | 84.0 | 17.02 | 16.62 | 4.06 | 3.73 | 2.19 | 0.323 | UNINFORMATIVE | 1 |
| 2386503766343681152 | Tier1_Gold_DualBand | 19.23 | 1.064 | 79.2 | 16.67 | 16.47 | 6.04 | 3.59 | 0.90 | 0.133 | UNINFORMATIVE | 2 |
| 6797592203340694016 | Tier3_Watchlist | 19.09 | 0.949 | 92.8 | 17.47 | 16.06 | 0.63 | 5.26 | 7.01 | 0.260 | NO_PM | 0 |
| 1793120808535107072 | Tier3_Watchlist | 18.92 | 1.311 | 57.1 | 16.86 | 15.56 | 1.60 | 4.96 | 7.23 | 0.182 | COMOVING | 1 |
| 2557815649409852544 | Tier3_Watchlist | 19.17 | 1.330 | 63.4 | 17.32 | 16.24 | 0.15 | 3.81 | 5.79 | 0.340 | COMOVING | 2 |
| 5117131376277304448 | Tier3_Watchlist | 18.53 | 0.876 | 70.3 | 16.65 | 16.21 | 3.40 | 3.81 | 2.44 | 0.058 | UNINFORMATIVE | 2 |
| 3696497653803224704 | Tier3_Watchlist | 19.51 | 0.992 | 85.0 | 17.56 | 16.96 | 2.68 | 3.61 | 2.33 | 0.189 | UNINFORMATIVE | 0 |
| 585802443611673600 | Tier3_Watchlist | 19.77 | 1.030 | 87.6 | 17.89 | 17.09 | 1.63 | 3.59 | 2.97 | 0.000 | UNINFORMATIVE | 0 |
| 3667855139676395520 | Tier3_Watchlist | 19.35 | 1.068 | 87.1 | 17.06 | 16.60 | 4.11 | 3.40 | 2.09 | 0.153 | UNINFORMATIVE | 0 |
| 4975931371483669760 | Tier3_Watchlist | 19.70 | 1.120 | 84.9 | 18.00 | 16.80 | -0.12 | 3.34 | 5.06 | 0.273 | UNINFORMATIVE | 1 |
| 2784262989728165888 | Tier3_Watchlist | 18.54 | 1.020 | 62.2 | 17.06 | 16.23 | -0.92 | 3.05 | 4.40 | 0.114 | UNINFORMATIVE | 1 |
| 2554416547867869056 | Tier3_Watchlist | 19.69 | 1.044 | 86.4 | 17.43 | 17.09 | 4.07 | 3.05 | 1.23 | 0.220 | NO_PM | 0 |
| 4347406510222459008 | Tier3_Watchlist | 19.44 | 1.298 | 74.0 | 16.85 | 16.52 | 5.08 | 3.05 | 1.24 | 0.052 | UNINFORMATIVE | 0 |
| 2868367245477025920 | Tier3_Watchlist | 19.66 | 1.434 | 74.7 | 17.31 | 16.93 | 4.58 | 2.97 | 1.32 | 0.096 | UNINFORMATIVE | 0 |
| 3599875737346093696 | Tier3_Watchlist | 18.00 | 1.148 | 51.0 | 15.68 | 15.43 | 4.33 | 2.82 | 1.31 | 0.143 | TENSION_OTHER | 1 |
| 16599361404800256 | Tier3_Watchlist | 18.88 | 1.104 | 70.8 | 16.63 | 16.18 | 3.69 | 2.67 | 2.02 | 0.000 | UNINFORMATIVE | 0 |
| 1055533400343235456 | Tier3_Watchlist | 19.88 | 1.229 | 82.7 | 17.42 | 17.14 | 4.20 | 2.52 | 0.86 | 0.297 | COMOVING | 2 |
| 2742718080312489088 | Tier3_Watchlist | 19.21 | 1.101 | 80.3 | 16.17 | 16.53 | 8.77 | 2.39 | -1.38 | 0.000 | NO_PM | 1 |
| 1425236724824667520 | Tier3_Watchlist | 17.90 | 1.228 | 41.1 | 15.41 | 15.34 | 4.71 | 2.22 | 0.01 | 0.025 | UNINFORMATIVE | 0 |
| 2523835929748697088 | Tier3_Watchlist | 19.09 | 1.032 | 91.3 | 16.97 | 16.87 | 3.52 | 2.15 | 0.40 | 0.267 | UNINFORMATIVE | 3 |
| 6915782870033442688 | Tier3_Watchlist | 18.75 | 0.996 | 90.8 | 16.69 | 16.67 | 3.96 | 2.13 | 0.02 | 0.172 | UNINFORMATIVE | 1 |
| 3187955658893497600 | Tier3_Watchlist | 20.28 | 1.443 | 80.3 | 17.86 | 17.67 | 4.55 | 1.69 | 0.22 | 0.179 | UNINFORMATIVE | 1 |
| 1097175444739973248 | Tier3_Watchlist | 19.29 | 1.002 | 79.2 | 17.06 | 17.68 | 5.28 | 0.05 | -2.05 | 0.191 | COMOVING | 2 |
| 2480784311444314880 | Tier3_Watchlist | 20.19 | 1.007 | 65.3 | 17.85 | 18.99 | 5.02 | -0.35 | -1.03 | 0.171 | UNINFORMATIVE | 0 |
| 2872720967925458560 | Tier3_Watchlist | 19.06 | 0.930 | 87.0 | 16.47 | 17.94 | 8.06 | -0.86 | -3.72 | 0.048 | UNINFORMATIVE | 0 |
| 3229045645373457280 | Tier3_Watchlist | 19.19 | 1.162 | 70.6 | 16.93 | 17.91 | 3.75 | -1.04 | -2.32 | 0.200 | UNINFORMATIVE | 0 |

## 6. Block 2B — High-RUWE Clean-C* 100 pc WDs Tier 1 & 2 (0 targets)
