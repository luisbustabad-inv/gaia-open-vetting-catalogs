# Color #26 — Gaia DR4 Variability-Induced Movers Audit (`nss_vim_fl`, `v1.0`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))  
**License:** Code (`src/`, `tests/`) under **MIT** · Catalogs, report & figures under **CC-BY 4.0**

Complete all-sky, zero-VSX-leakage multi-survey audit of **all `3,775` unique sources** in `gaiadr4.nss_vim_fl` (`2,841` `VIMF` + `934` `VIML` linear-derivative solutions), integrating 27 Gaia DR4 companion tables (both roles of `nss_resolved_pair`), `<=30"` Gaia DR3 cones with VIM position-angle alignment, AllWISE, 10.5-yr NEOWISE-R (`3,236` >=6 visits), unclipped dual-band SNAD ZTF DR curves (`1,878` analyzed, `0` errors, `HMJD_UTC -> BJD_TDB`), and independent post-blind AAVSO VSX validation.

![Color #26 5-bucket and Trap #26 forensics](figures/fig1_dr4_vim_5bucket_and_trap26.png)

## 5-Bucket Counts (`N = 3,775`)

| Final Bucket | Count | % |
|---|---:|---:|
| `CONFIRMED_HIERARCHICAL_TRIPLE_EB_VIM` | **2,581** | 68.4% |
| `CLEAN_PULSATOR_OR_LPV_BINARY_VIM` | **117** | 3.1% |
| `CLEAN_OTHER_OR_YSO_VARIABLE_VIM` | **163** | 4.3% |
| `RESOLVED_WIDE_OR_BORDERLINE_QUALITY_VIM` | **762** | 20.2% |
| `REFUTED_OPTICAL_BLEND_HALO_SPURIOUS_OR_UNBOUND` | **152** | 4.0% |

- **Clean VIM candidates (`B1+B2+B3`):** `2,861` (`296` without independent VSX validation: `206` Gaia-named VSX + `90` unmatched)
- **Trap #26 highlights:** `3,229` (`85.5%`) in `vari_eclipsing_binary` (`B1`: `2,556` `vari_eb`/NSS + `25` `clf=ECL` only) · IPD strong PA alignment median `|Delta PA| = 4.7 deg` (`N=734`) · `62` explicit-disagreement close DR3 blends (`B5`, `21` PA-aligned) + `20` uncertain-kinematics close blends (`B4`) · `4` astrometric scan-angle alerts · `0/934` `VIML` trigger the 3σ mass veto (`790` `dD S/N >= 5`, `144` below cut, `140` short-`tau < 1 yr`) · full-covariance S/R (`vim_r_snr_cov`, `dvim_r_snr_cov`) · `17/17` Galactic `qso_candidates` (Trap #7) · `1` `NON_VARIABLE` anomaly (`2822460062333791872`)
- **Independent VSX (`N = 3,317`):** EB recall in clean = `2135/2649` (`2127` in `B1`)
- **Full bilingual report:** [`reports/c026_final_report.md`](reports/c026_final_report.md)
- **Offline unit tests:** `pytest c026_dr4_vim_vetting/tests -q`
