# Color #25 — Gaia DR4 Compact Companion Candidates Audit (`vari_compact_companion`, `v1.0`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))  
**License:** Code (`src/`, `tests/`) under **MIT** · Catalogs, report & figures under **CC-BY 4.0**

Complete all-sky, zero-VSX-leakage multi-survey audit of **all `6,224` unique sources** in `gaiadr4.vari_compact_companion` (only `117 / 6,224 = 1.9%` overlapping DR3 Color #11), integrating 27 Gaia DR4 companion tables, `<=30"` Gaia DR3 neighbor halos, AllWISE, 10.5-yr NEOWISE-R (`2,814` IR-vetted), unclipped dual-band ZTF DR curves (`2,679` analyzed, `0` errors, `HMJD_UTC -> BJD_TDB`), Morris-Naftilan tidal amplitude limits, Gaia RVS flat-RV refutations, and independent post-blind AAVSO VSX validation.

![Color #25 5-bucket and Trap #25 forensics](figures/fig1_dr4_vcc_5bucket_and_trap25.png)

## 5-Bucket Counts (`N = 6,224`)

| Final Bucket | Count | % |
|---|---:|---:|
| `CLEAN_ELLIPSOIDAL_COMPACT_CANDIDATE_ZTF_VETTED` | **130** | 2.1% |
| `CLEAN_ELLIPSOIDAL_COMPACT_CANDIDATE_SOUTH_OR_BRIGHT` | **692** | 11.1% |
| `CONTACT_OR_ECLIPSING_BINARY_EW_EA_EB` | **1,550** | 24.9% |
| `PULSATOR_ROTATOR_OR_UNPHYSICAL_ELLIPSOIDAL` | **76** | 1.2% |
| `REFUTED_BLEND_HALO_SPURIOUS_ALIAS_OR_FLAT` | **3,776** | 60.7% |

- **Blind VSX contaminant rejection:** `1,756/1,982 (88.6%)` all-sky · `1,037/1,186 (87.4%)` ZTF subset
- **Clean RV targets (`B1+B2`):** `822` (`565` unlisted in independent VSX)
- **Trap #25 highlights:** `2` orphans rescued · `5,309` `vari_eclipsing_binary` · `3,649` NSS `EclipsingBinary` · `56` unphysical tidal amps · `0` flat-RVS refutations · `105` `nss_masses` (`15` `m2_lower >= 1.2 Msun`)
- **Full bilingual report:** [`reports/c025_final_report.md`](reports/c025_final_report.md)
- **Offline unit tests:** `pytest c025_dr4_compact_companions/tests -q`
