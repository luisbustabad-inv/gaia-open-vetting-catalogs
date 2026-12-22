# Color #11 — Gaia DR3 Compact Companion Candidates Audit (`I/358/vcc`, `v1.0`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))  
**License:** Code (`src/`, `tests/`) under **MIT** · Catalogs, report & figures under **CC-BY 4.0**

Complete, reproducible, unit-tested open-data vetting of **all `3,178` ZTF-visible** (`dec > -28°`, `13.0 <= G <= 20.5`) Gaia DR3 `vari_compact_companion` candidates (`I/358/vcc`; Gomel et al. 2023) using unclipped dual-band ZTF DR light curves (`ERROR=0`), 4-harmonic Fourier fitting, 6-year epoch stability, `zg/zr` chromaticity, Gaia RVS amplitudes, `<=30"` halo vetting, DESI DR1, AllWISE, LS DR10, GALEX AIS, and AAVSO VSX.

![Color #11 5-bucket breakdown](figures/fig1_compact_5bucket_breakdown.png)

## 5-Bucket Counts (`N = 3,178`)

| Final Bucket | Count | % |
|---|---:|---:|
| `STRONG_COMPACT_COMPANION_CANDIDATE` | **166** | 5.2% |
| `LIKELY_ECLIPSING_BINARY_EW_EA_EB` | **1,266** | 39.8% |
| `LIKELY_PULSATOR_OR_SPOTTED_ROTATOR` | **167** | 5.3% |
| `FALSE_POSITIVE_FLAT_BLEND_OR_ARTIFACT` | **1,414** | 44.5% |
| `INSUFFICIENT_ZTF_OR_UNRESOLVED` | **165** | 5.2% |

- **Blind VSX contaminant rejection:** `1308/1657 (78.94%)`
- **Full bilingual report:** [`reports/c011_final_report.md`](reports/c011_final_report.md)
- **Offline unit tests:** `pytest c011_gaia_compact_companions/tests -q` (**16 tests**)
