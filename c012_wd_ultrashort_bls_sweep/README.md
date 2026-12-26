# Color #12 — Blind Sub-Day & Ultra-Short WD Eclipse, Transit & Pulsator Sweep (`v1.1`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))  
**Licenses:** Code (`src/`, `tests/`) under **MIT** · Catalogs, report & figures under **CC-BY 4.0**

100% local 3-engine blind search across **48,487 Gaia DR3 white dwarfs within 200 pc** (`n_ztf >= 60`, inherited from [Color #8](https://doi.org/10.5281/zenodo.25522074) and [Color #9](https://doi.org/10.5281/zenodo.25522086)) with real Gaia DR3 proper-motion epoch propagation (`pmra, pmdec`), homoscedastic quiescent noise weighting (`med_dy`), **`105,000`** dense ultra-short BLS periods (`5 min–3 h`), 1-min harmonic RFFT (`5 min–5 d`), **`250,000`** high-freq LS frequencies (`2 min–6 h`) gated by Baluev `log10(FAP) < -6.0` + `+/-3.5 c/d` refinement, `P <= 1.0 d` & `n_in_eclipse >= 4` dual-band gates, GAVO `<= 30"` halos (`0` self-matches), and J2000-propagated AAVSO VSX.

![Color #12 5-bucket breakdown and rescues](figures/fig1_c012_5bucket_and_rescues.png)

## 5-Bucket Counts (`N = 48,487`)

| Final Bucket | Count | % |
|---|---:|---:|
| `CONFIRMED_OR_STRONG_ULTRASHORT_ECLIPSER` | **48** | 0.10% |
| `CANDIDATE_SHALLOW_TRANSIT_OR_ECLIPSER` | **201** | 0.41% |
| `CONFIRMED_SHORT_PERIOD_PULSATOR_OR_ELLIPSOIDAL` | **25** | 0.05% |
| `FALSE_POSITIVE_ALIAS_BLEND_OR_SINGLE_NIGHT` | **5,046** | 10.41% |
| `QUIET_NO_ULTRASHORT_DETECTION` | **43,167** | 89.03% |

- **Positive controls recovered:** `7/8` (see [`reports/c012_final_report.md`](reports/c012_final_report.md))
- **Rescued from prior `c008`/`c009` `QUIET` WDs:** **`162`** (`148` eclipsers/transits + `14` pulsators/ellipsoidals)
- **Absent from independent AAVSO VSX:** **`249`** (`238` not in VSX + `11` `Gaia DR3 ...` auto-copies)
- **Full bilingual report:** [`reports/c012_final_report.md`](reports/c012_final_report.md)
- **Top candidates CSV:** [`data/processed/c012_top_ultrashort_candidates.csv`](data/processed/c012_top_ultrashort_candidates.csv)
- **Figures:** [`fig1`](figures/fig1_c012_5bucket_and_rescues.png) · [`fig2`](figures/fig2_bls_snr_sde_and_lono.png) · [`fig3`](figures/fig3_top_ultrashort_phase_gallery.png) · [`fig4`](figures/fig4_wd_cmd_and_period_hist.png)
- **Offline unit tests:** `pytest c012_wd_ultrashort_bls_sweep/tests -q`
