# Color #10 — Gaia DR3 Variable AGN Astrometric Interlopers (`v1.1`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))  
**Zenodo DOI:** Published `v1.0`: [10.5281/zenodo.25522091](https://doi.org/10.5281/zenodo.25522091) · `v1.1` ready  
**License:** Code (`src/`, `tests/`) under **MIT** · Catalogs, report & figures under **CC-BY 4.0**

Independent, reproducible, unit-tested open-data audit of **all 2,279 genuine finite `>= 3σ` astrometric outliers** inside Gaia DR3's official variable AGN catalog (`gaia_dr3.qso_candidates`, `vari_best_class_name = 'AGN'`, `dec > -28°`, `G >= 13.0`), cross-matched against **DESI DR1**, **AllWISE**, **DESI Legacy Survey DR10**, **Gaia DR3 `≤ 30″` neighbors**, **GALEX AIS**, **AAVSO VSX**, and **unclipped ZTF DR** (`0` download errors). `v1.1` restores exact integer strings for `desi_targetid` (`67` rows, incl. `39627791091638583`) and `ls_id` (`982` rows), adds 2D covariance-aware `pm_chi2_2d` (`Q = μᵀ C⁻¹ μ` from Gaia `pmra_pmdec_corr`), clarifies `2534988314843345536` (`QSOC z = 5.45` vs. `DESI z = 1.569`, `0.131″` superposition alternative), and reports DESI abstentions with Wilson 95% CIs.

![Color #10 5-bucket breakdown](figures/fig1_agn_interlopers_5bucket_breakdown.png)

## 5-Bucket Summary (`N = 2,279`, `224` PostgreSQL `NaN >= 3.0` rows removed)

| Final Bucket | Count | % | Key Highlights |
|---|---:|---:|---|
| `BLENDED_STAR_PLUS_QSO_OR_CROWDED_FIELD` | **1,181** | 51.8% | **`1,177` (`51.6%`)** have Gaia DR3 neighbors or bright-star halos `≤ 30″` |
| `AMBIGUOUS_OR_INSUFFICIENT_DATA` | **961** | 42.2% | Borderline `3σ–5σ` sources without decisive multi-survey proof |
| `GENUINE_AGN_OR_QSO_WITH_ASTROMETRIC_NOISE` | **96** | 4.2% | Real AGNs/blazars w/ bogus PM (`MRK 501`, `MRK 421`, `NGC 1275`) |
| `CONFIRMED_GALACTIC_FIELD_OR_PERIODIC_STAR` | **28** | 1.2% | Galactic stars in `vari_agn` (up to `plx = 122.8σ`, `pm = 364.0σ`!) |
| `CONFIRMED_GALACTIC_EXOTIC_OR_CV_INTERLOPER` | **13** | 0.6% | `2534988314843345536` (`141 pc` WD vs. `QSO` in Gaia [`QSOC z=5.45`, `DSC=whitedwarf`] & DESI [`z=1.569`, `0.131″`]), DESI WD `3795715384071564288`, `ASASSN-17px`, uncatalogued `P = 0.1640 d` star |

- **Blind DESI DR1 validation** (`N_eval = 64`: `40` blended, `13` ambiguous, **`N_decided = 11` [`17.2%` coverage]**): **`81.8%` binary accuracy** (Wilson 95% CI `[52.3%, 94.9%]`), **`83.3%` star precision** (`5/6`, `[43.6%, 97.0%]`), **`83.3%` decided star recall** (**`26.3%` [`5/19`] end-to-end incl. abstentions**), **`80.0%` extragalactic precision**.
- **Full bilingual report:** [`reports/color10_final_report.md`](reports/color10_final_report.md)
- **Offline unit tests:** `pytest c010_gaia_agn_interlopers/tests -q` (**18 tests**)
