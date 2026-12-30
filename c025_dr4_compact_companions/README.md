# Color #25 — Gaia DR4 Compact Companion Candidates Audit (`vari_compact_companion`, `v1.0`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))  
**License:** Code (`src/`, `tests/`) under **MIT** · Catalogs, report & figures under **CC-BY 4.0**

## Follow-up context for v1.0

`data/processed/c025_followup_context.csv` is a frozen post-selection supplement keyed by DR4 `source_id` (read identifiers as strings). The first four columns link DR4, DR3, bucket and tier. No flags in the supplement enter classification.

The catalogue comparison uses the unpropagated DR4 coordinates, spherical separation at most 0.5 arcsec and absolute fractional period difference at most 0.02 relative to OGLE. All 388 matches are unique and meet 0.001 as well. The four OGLE fields record identifier, subtype, offset and period. Blank entries mean no match at these cuts. `ogle_eclipsing` flags C (contact, 281) and NC (non-contact, 34). ELL (73) describes ellipsoidal variability. OGLE coverage varies strongly by sky position.

`vsx_conflict` marks the 226 conflicting VSX labels in the selected sample used for the rejection statistic. `followup_flag` is the union with OGLE C/NC (470 sources including 71 in both sets). These labels guide follow-up. Purity remains unknown. `radius_gt_rl` and `tidal_ratio_gt_3` are separate checks on the adopted model, with R1/RL1 above 1 and observed amplitude above three times the C025 reference respectively.

Data from [Soszyński et al. 2026](https://arxiv.org/abs/2611.25024), OGLE Collection of Variable Stars [bulge](https://sirius.astrouw.edu.pl/ogle/ogle4/OCVS/blg/ecl/) and [disk](https://sirius.astrouw.edu.pl/ogle/ogle4/OCVS/gd/ecl/), ident.dat, ecl.dat and ell.dat retrieved 2026-12-30. This snapshot should be regenerated if the selection or comparison catalogues change.

**v1.0 data notes.** B2 includes 144 inconclusive curves with at least 30 ZTF points. Of the 822 targets, 226 carry conflicting VSX labels. The rejection statistic does not measure purity. For resolved pairs the nearest secondary is used, with separation in arcseconds. The all-sky DR3 parent sample has 365 nearest-neighbour links.

Complete all-sky, zero-VSX-leakage multi-survey audit of **all `6,224` unique sources** in `gaiadr4.vari_compact_companion` (`120 / 6,224 = 1.93%` linked to DR3 Color #11 by nearest DR3 neighbour, including 117 with unchanged IDs), integrating 27 Gaia DR4 companion tables, `<=30"` Gaia DR3 neighbor halos, AllWISE, 10.5-yr NEOWISE-R (`2,814` IR-vetted), unclipped dual-band ZTF DR curves (`2,679` analyzed, `0` errors, `HMJD_UTC -> BJD_TDB`), Morris-Naftilan tidal amplitude limits, Gaia RVS flat-RV refutations, and post-selection AAVSO VSX comparison.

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
- **RV follow-up candidates (`B1+B2`):** `822` (`565` unlisted in independent VSX)
- **Trap #25 highlights:** `2` orphans rescued · `5,309` `vari_eclipsing_binary` · `3,649` NSS `EclipsingBinary` · `56` unphysical tidal amps · `0` flat-RVS refutations · `105` `nss_masses` (`15` `m2_lower >= 1.2 Msun`)
- **Full bilingual report:** [`reports/c025_final_report.md`](reports/c025_final_report.md)
- **Offline unit tests:** `pytest c025_dr4_compact_companions/tests -q`
