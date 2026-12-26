# Color #11 — Gaia DR3 Compact Companion Candidates Audit (`I/358/vcc`, `v1.1`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))  
**License:** Code (`src/`, `tests/`) under **MIT** · Catalogs, report & figures under **CC-BY 4.0**

Complete, reproducible, unit-tested open-data vetting of **all `3,178` ZTF-visible** (`dec > -28°`, `13.0 <= G <= 20.5`) Gaia DR3 `vari_compact_companion` candidates (`I/358/vcc`; Gomel et al. 2023) using unclipped dual-band ZTF DR light curves (`ERROR=0`), 4-harmonic Fourier fitting (incl. active `DOUBLE_2X` recovery), 6-year epoch stability, `zg/zr` chromaticity, diurnal/rational alias masking (incl. `10/3 c/d`), `<=30"` Gaia DR3 halo vetting, AllWISE, GALEX AIS, and AAVSO VSX.

> **Transparency note:** Gaia DR3 `rv_amplitude_robust` is `0/3,178` because ESA publishes it only for `G_RVS <= 12.0` (brighter than the ZTF-visible `13.0 <= G <= 20.5` sample; `radial_velocity` exists for `2` source(s)). Optional NOIRLab Astro Data Lab TAP layers (`DESI DR1`: `0/3,178`, `LS DR10`: `0/3,178`) were unavailable during `v1.0` ingestion (`noirlab_available: false`) and remain `NaN` in `c011_master.csv`.

![Color #11 5-bucket breakdown](figures/fig1_compact_5bucket_breakdown.png)

## 5-Bucket Counts (`N = 3,178`)

| Final Bucket | Count | % |
|---|---:|---:|
| `STRONG_COMPACT_COMPANION_CANDIDATE` | **177** | 5.6% |
| `LIKELY_ECLIPSING_BINARY_EW_EA_EB` | **1,144** | 36.0% |
| `LIKELY_PULSATOR_OR_SPOTTED_ROTATOR` | **141** | 4.4% |
| `FALSE_POSITIVE_FLAT_BLEND_OR_ARTIFACT` | **1,583** | 49.8% |
| `INSUFFICIENT_ZTF_OR_UNRESOLVED` | **133** | 4.2% |

- **Blind VSX contaminant rejection:** `1330/1657 (80.27%)` (`304` low-inclination `EW/EA/EB` pass the photometric Fourier filter due to physical degeneracy; RV spectroscopy required)
- **Nagarajan+23 RV benchmark (post-blind):** **`13/14`** diverted from Bucket 1 (`7` EW/EA/EB + `6` FP/blend; sole survivor `4305376170746099584`)
- **Full bilingual report:** [`reports/c011_final_report.md`](reports/c011_final_report.md)
- **Offline unit tests:** `pytest c011_gaia_compact_companions/tests -q`
