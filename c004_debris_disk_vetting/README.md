# Color #4 — Theissen & West (2017) Extreme Mid-IR Excess M-Dwarfs (`v1.1`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))  
**Zenodo DOI:** Published `v1.0`: [10.5281/zenodo.25482491](https://doi.org/10.5281/zenodo.25482491) · `v1.1` ready  
**Licenses:** Code under [MIT](../LICENSE) · Data, reports & figures under **CC-BY 4.0**

---

## Overview

Re-vets **all 584** extreme mid-infrared (*W3*, 12 µm) excess M-dwarf candidates from Theissen & West (2017, *AJ* 153, 165) using **Gaia DR3**, **DESI Legacy Survey DR10-South + DR9-North Tractor** forced photometry, **CatWISE2020** proper motions, direct **unWISE *W3* sub-pixel centroiding** (epoch 2010.4), **ZTF DR** optical curves, and **10.5-year NEOWISE-R** light curves:

| Final Bucket | Count | % |
|---|---:|---:|
| `GOLD_CLEAN_WARM_IR_CANDIDATE` (`144` quiet MS + `40` var/young/binary; **`89` Tier A**, `95` Tier B) | **184** | 31.5% |
| `FALSE_POSITIVE_GALAXY_OR_BLEND` | **352** | 60.3% |
| `FALSE_POSITIVE_OFFSET_W3_UNSEEN_BG` (median offset `3.63″`) | **23** | 3.9% |
| `FALSE_POSITIVE_W3_VANISHES_OR_ARTIFACT` | **8** | 1.4% |
| `NON_MDWARF_OR_OUTSIDE_COVERAGE` | **17** | 2.9% |

- **Upper Sco disk-host validation:** `10/11` *W3* excess survival inside Legacy Survey coverage; all `11` measured *W3* centroids ≤ `1.4″` (median `0.22″`).

![TW17 5-Bucket Vetting Breakdown](figures/fig1_tw17_5bucket_breakdown.png)
![Direct unWISE W3 Centroid Calibration](figures/fig2_w3_centroid_calibration.png)

---

## Key Outputs & Reports

- Full report: [reports/color4_final_report.md](reports/color4_final_report.md)
- Primary catalogs in `data/processed/`:
  - `color4_tw17_master.csv` (**584 rows**, 159 cols) — full multi-survey metrics, `W3` centroid offset, ZTF/NEOWISE variability, `final_bucket`, `gold_subtype`, and `final_reason`.
  - `color4_controls_master.csv` — Upper Sco M-dwarf disk-host control sample.

---

## Code Guide (`src/` & `tests/`)

| File | Role |
|---|---|
| `src/debris_vetting_math.py` | Pure math: astrometry, Tractor/WISE blending ratios, sub-pixel *W3* centroid offsets, 5-bucket classification. |
| `src/step1_fetch_catalogs.py` | Queries TW17, Upper Sco controls, Gaia DR3, DESI LS DR10-S/DR9-N Tractor, and CatWISE2020. |
| `src/step2_phase2_vetting.py` | Measures direct unWISE *W3* centroids plus ZTF DR and 10.5-yr NEOWISE-R light curves. |
| `src/step3_report_and_figures.py` | Generates `fig1`–`fig4` and `reports/color4_final_report.md`. |
| `src/step4_build_zenodo_release.py` & `src/upload_to_zenodo.py` | SHA-256-verified Zenodo release bundler & draft uploader. |

Run unit tests (18 offline tests):

```bash
pytest c004_debris_disk_vetting/tests -q
```

---

## Resumen en Español

Audita las **584 enanas rojas** con excesos infrarrojos extremos (*W3*, 12 µm) de *Theissen & West (2017)*: **352 (60.3%)** eran mezclas con galaxias o vecinos ópticos, **23 (3.9%)** tenían el centroide infrarrojo *W3* desplazado por un contaminante invisible, y **184 (31.5%)** sobreviven limpias como candidatas de oro.
