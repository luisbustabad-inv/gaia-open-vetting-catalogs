# Color #27 — Gaia DR4 Cepheid Cosmic-Distance-Ladder Audit (`vari_cepheid`, `v1.0`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))  
**License:** Code (`src/`, `tests/`) under **MIT** · Catalogs, report & figures under **CC-BY 4.0**

Complete all-sky, zero-VSX/OGLE-leakage multi-survey triage and cosmic-distance-ladder audit of **all `19,339` unique sources** in `gaiadr4.vari_cepheid` (`14,839` `DCEP`, `3,119` `T2CEP`, `1,381` `ACEP`; `9,425` MW/field + `5,025` LMC + `4,889` SMC), integrating **29 distinct Gaia DR4 companion tables (30 extractions)**, unified **`<= 6.0 mag`** Gaia DR3 `<= 2.5"` crowding (`Delta m_crowd`) & `<= 30"` halos, AllWISE, NEOWISE-R (`12,450` `>= 6` visits), unclipped dual-band SNAD ZTF DR (`4,402` analyzed, `0` errors), and post-blind **AAVSO VSX (`7,749` indep.)** + **OGLE-IV OCVS (`13,484`)** validation. *Scope:* `B1` is a blind target-selection tier, not standalone proof of individual distance or `H0` calibration (see `data/processed/c027_b1_followup_priorities.csv`).

![Color #27 5-bucket and Trap #27 forensics](figures/fig1_dr4_cepheid_5bucket_and_trap27.png)

## 5-Bucket Counts (`N = 19,339`)

| Final Bucket | Count | % |
|---|---:|---:|
| `B1_CLEAN_GOLD_DISTANCE_LADDER_CEPHEID` | **12,790** | 66.1% |
| `B2_BINARY_OR_CROWDED_CEPHEID` | **5,180** | 26.8% |
| `B3_RECLASSIFY_MODE_TYPE_OR_RRLYR_OVERLAP` | **708** | 3.7% |
| `B4_BORDERLINE_QUALITY_OR_LOW_AMP_CANDIDATE` | **514** | 2.7% |
| `B5_REFUTED_EB_ROTATOR_BLEND_PL_OUTLIER_OR_SPURIOUS` | **147** | 0.8% |

- **Trap #27 & Dual-Audited Highlights:** `933` non-binary NSS `Pulsation` fits & `76` `SB1` near `P_puls` separated from `175` pre-veto / `169` `B2` true binary orbits · `445` `1O/2O` multi-mode Cepheids aligned to the `1O` relation (median `-0.009 mag`) · unified `<= 6.0 mag` crowding (`4,289` `>= 0.05 mag` in `<= 2.5"`, `B2`) · `1,432` `qso_candidates` protected (Trap #7; `97/97` ZTF variable, `90` period match) · `85` Holl+23 phot. scan-angle fakes (`B5`; `46` no-ZTF documented) vs `549` astro pairs (`B2`) · `47` `RUWE < 1.4` faint foreground-dwarf PL outliers (`B5`) + **`DF Hyi`** rescued to `B4` (`MC_CONE_OVERLUMINOUS_CHECK_MEMBERSHIP`) · separate post-blind `B1` watchlist (`160` stars in [`data/processed/c027_b1_followup_priorities.csv`](data/processed/c027_b1_followup_priorities.csv): `29` NSS `multiple_orbits`/`supp` + `131` tight `<= 0.3"` OGLE non-Cepheid alerts) · LMC `DCEP` `B1` centered `MAD = 0.051 mag` (`1.4826×MAD = 0.076 mag`)
- **Full bilingual report:** [`reports/c027_final_report.md`](reports/c027_final_report.md)
- **Offline unit tests:** `pytest c027_dr4_cepheid_vetting/tests -q`
