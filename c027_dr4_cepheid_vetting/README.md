# Color #27 — Gaia DR4 Cepheid Cosmic-Distance-Ladder Audit (`vari_cepheid`, `v1.0`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))  
**License:** Code (`src/`, `tests/`) under **MIT** · Catalogs, report & figures under **CC-BY 4.0**

Complete all-sky, zero-VSX/OGLE-leakage multi-survey cosmic-distance-ladder audit of **all `19,339` unique sources** in `gaiadr4.vari_cepheid` (`14,839` `DCEP`, `3,119` `T2CEP`, `1,381` `ACEP`; `9,425` MW/field + `5,025` LMC + `4,889` SMC), integrating 24 Gaia DR4 companion tables, `<=30"` Gaia DR3 crowding bias `Delta m_crowd`, AllWISE, NEOWISE-R (`12,450` >=6 visits), unclipped dual-band SNAD ZTF DR (`4,402` analyzed, `0` errors), and dual independent post-blind **AAVSO VSX (`7,749`)** + **OGLE-IV OCVS (`13,484`)** validation.

![Color #27 5-bucket and Trap #27 forensics](figures/fig1_dr4_cepheid_5bucket_and_trap27.png)

## 5-Bucket Counts (`N = 19,339`)

| Final Bucket | Count | % |
|---|---:|---:|
| `B1_CLEAN_GOLD_DISTANCE_LADDER_CEPHEID` | **12,841** | 66.4% |
| `B2_BINARY_OR_CROWDED_CEPHEID` | **5,129** | 26.5% |
| `B3_RECLASSIFY_MODE_TYPE_OR_RRLYR_OVERLAP` | **708** | 3.7% |
| `B4_BORDERLINE_QUALITY_OR_LOW_AMP_CANDIDATE` | **513** | 2.7% |
| `B5_REFUTED_EB_ROTATOR_BLEND_PL_OUTLIER_OR_SPURIOUS` | **148** | 0.8% |

- **Trap #27 highlights:** `933` non-binary NSS `Pulsation` fits separated from `169` true binary orbits · `4,234` crowded `<=2.5"` (`Delta m_crowd >= 0.05 mag`, `B2`) · `1,432` `qso_candidates` false-positive Cepheids protected (Trap #7) · `85` Holl+23 photometric `~46.8 d` scan-angle fakes (`B5`) separated from `549` astrometric unresolved pairs (`B2`) · `48` `RUWE < 1.4` foreground-dwarf Leavitt outliers (`B5`) · `514` unique RR Lyrae overlaps (`364` `vari_rrlyrae` + `150` `clf=RR`) & `113` `T2CEP P>70 d` (`B3`) · **99.2% OGLE-IV `CEP` (`100.0%` `ACEP`) & 98.4% VSX `DCEP` recall in `B1+B2`**
- **Full bilingual report:** [`reports/c027_final_report.md`](reports/c027_final_report.md)
- **Offline unit tests:** `pytest c027_dr4_cepheid_vetting/tests -q`
