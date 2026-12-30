# Color #25 — Gaia DR4 Compact Companion Candidates Audit (`vari_compact_companion`, `v1.0`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))  
**License:** Code (`src/`, `tests/`) under **MIT** · Catalogs, report & figures under **CC-BY 4.0**

Complete all-sky, zero-VSX/OGLE-leakage multi-survey audit of **all `6,224` unique sources** in `gaiadr4.vari_compact_companion` (`120 / 6,224 = 1.93%` linked to DR3 Color #11 by nearest DR3 neighbour, including `117` with unchanged IDs), integrating 27 Gaia DR4 companion tables, `gaia_source` flat-RV transits/errors, astrometric + photometric `spurious_signal`, `<=30"` Gaia DR3 neighbor halos & best-tier wide-companion kinematics, AllWISE, 10.5-yr NEOWISE-R (`2,814` IR-vetted), unclipped dual-band ZTF DR curves (`2,679` analyzed, `0` errors, `HMJD_UTC -> BJD_TDB`), Roche-lobe overflow & Morris-Naftilan tidal amplitude limits, and reproducible post-selection AAVSO VSX & PM-propagated OGLE-IV OCVS validation.

![Color #25 5-bucket and Trap #25 forensics](figures/fig1_dr4_vcc_5bucket_and_trap25.png)

## 5-Bucket Counts (`N = 6,224`)

| Final Bucket | Count | % |
|---|---:|---:|
| `CLEAN_ELLIPSOIDAL_COMPACT_CANDIDATE_ZTF_VETTED` | **8** | 0.13% |
| `CLEAN_ELLIPSOIDAL_COMPACT_CANDIDATE_SOUTH_OR_BRIGHT` | **77** | 1.24% |
| `CONTACT_OR_ECLIPSING_BINARY_EW_EA_EB` | **2,078** | 33.4% |
| `PULSATOR_ROTATOR_OR_UNPHYSICAL_ELLIPSOIDAL` | **144** | 2.3% |
| `REFUTED_BLEND_HALO_SPURIOUS_ALIAS_OR_FLAT` | **3,917** | 62.9% |

- **Blind VSX contaminant rejection:** `1,971/1,982 (99.4%)` all-sky · `1,028/1,039 (98.9%)` isolated (`CLEAN_ISOLATED`) · `1,183/1,186 (99.7%)` ZTF subset
- **Detached RV follow-up candidates (`B1+B2`):** `85` (`71` unlisted in independent VSX; `B2` strictly South/bright/`<30` ZTF epochs: `72` zero ZTF, `5` with `1–29` ZTF epochs, `0` inconclusive `>=30` curves)
- **Trap #25 highlights:** `2` orphans rescued · `5,309` `vari_eclipsing_binary` · `5,138` Roche overflow (`R1/RL1 > 1.05`) · `3,649` NSS `EclipsingBinary` · `350` unphysical tidal amps (`>3x`) · `224` flat-RVS refutations · `273` Holl+23/photometric scan-angle flags · `35` bound / `69` marginal wide companions · `105` `nss_masses` (`15` `m2_lower >= 1.2 Msun`)

## Post-Selection Follow-Up Context (`c025_followup_context.csv`)

Generated reproducibly by `src/step1_fetch_and_sweep.py` and `src/step2_classify_and_vet.py` with unified columns (`source_id`, `matched_dr3_sid`, `final_bucket`, `compact_tier`, `vsx_conflict`, `ogle_id`, `ogle_subtype`, `ogle_sep_arcsec`, `ogle_period_d`, `ogle_eclipsing`, `followup_flag`, `radius_gt_rl`, `tidal_ratio_gt_3`). Uses proper-motion propagation (`2017.5 -> J2000`, `sep <= 0.5"`, `|P_Gaia/P_OGLE - 1| <= 0.02`) against [Soszyński et al. (2026)](https://arxiv.org/abs/2611.25024) OGLE-IV OCVS ([bulge](https://sirius.astrouw.edu.pl/ogle/ogle4/OCVS/blg/ecl/) and [disk](https://sirius.astrouw.edu.pl/ogle/ogle4/OCVS/gd/ecl/)). Across the `85` `B1+B2` targets, `43` match OGLE (`18` `ELL`, `12` `C`, `13` `NC`), `11` carry conflicting independent VSX labels, and `32` are marked `followup_flag = True` for spectroscopic review. Priority tiers rank a photometric mass-ratio proxy (`q_3sigma`) and do not imply dynamical confirmation; for `nss_resolved_pair`, the nearest secondary is selected with separation in arcseconds.

- **Full bilingual report:** [`reports/c025_final_report.md`](reports/c025_final_report.md)
- **Offline unit tests:** `pytest c025_dr4_compact_companions/tests -q`
