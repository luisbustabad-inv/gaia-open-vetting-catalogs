# Color #5 — High-Galactic-Latitude (`|b| > 35°`) Gaia DR3 ML YSO Candidates (`v1.1`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))  
**Zenodo DOI:** Published `v1.0`: [10.5281/zenodo.25485637](https://doi.org/10.5281/zenodo.25485637) · `v1.1` ready  
**Licenses:** Code under [MIT](../LICENSE) · Data, reports & figures under **CC-BY 4.0**

---

## Overview

Independently vets **all 533** high-Galactic-latitude (`|b| > 35°`, `dec > -28°`) machine-learning **Young Stellar Object (YSO)** candidates from Gaia DR3 (`gaiadr3.vari_classifier_result`; **`517/533 = 97.0%`** are unvetted auto-copies in AAVSO VSX) using **Gaia DR3**, **AllWISE**, **DESI Legacy Survey DR10-South + DR9-North Tractor**, direct **unWISE *W3* centroiding**, **10.5-year NEOWISE-R**, and **6-year ZTF DR** light curves:

| Final Bucket | Count | % |
|---|---:|---:|
| `CONFIRMED_DISK_YSO_CANDIDATE` (`4` Tier A strict [`3` W2-excess + `4466400095283726080` at `v_tan = 83.1 km/s`], `7` Tier B tentative *W3*) | **11** | 2.1% |
| `FALSE_POSITIVE_PERIODIC_OR_EB` | **31** | 5.8% |
| `FALSE_POSITIVE_FLAT_OR_BLENDED_IR` | **52** | 9.8% |
| `DISKFREE_MULTIPLE_OR_FIELD_STAR` | **206** | 38.6% |
| `DISKFREE_ELEVATED_IRREGULAR_OR_UNVETTED` | **233** | 43.7% |

![High-Latitude YSO 5-Bucket Breakdown](figures/fig1_highlat_yso_5bucket_breakdown.png)
![ZTF DR Light-Curve Showcase](figures/fig3_ztf_lightcurves_showcase.png)

---

## Key Outputs & Reports

- Full report: [reports/color5_final_report.md](reports/color5_final_report.md)
- Primary catalogs in `data/processed/`:
  - `color5_yso_master.csv` (**533 rows**, 159 cols) — Gaia astrometry, IR excesses, *W3* centroid offsets, ZTF periodic/irregular classification, `final_bucket`, `sub_label`, and `final_reason`.
  - `color5_controls_master.csv` — Upper Sco YSO disk control sample (`8/11` LS-covered confirmed disk, all centroids ≤ `1.4″`).

---

## Code Guide (`src/` & `tests/`)

| File | Role |
|---|---|
| `src/yso_vetting_math.py` | Pure math: flare clipping, strict diurnal-alias rejection, LS/BLS periodicity, disk IR classification, 5-bucket logic. |
| `src/step1_fetch_catalogs.py` | Fetches Gaia DR3 ML YSOs, Upper Sco controls, AllWISE, VSX, and LS DR10-S/DR9-N Tractor. |
| `src/step2_phase2_vetting.py` | Runs unWISE *W3* centroiding, NEOWISE-R variability, and 6-year ZTF DR analysis. |
| `src/step3_report_and_figures.py` | Generates `fig1`–`fig4` and `reports/color5_final_report.md`. |
| `src/step4_build_zenodo_release.py` & `src/upload_to_zenodo.py` | SHA-256-verified Zenodo release bundler & draft uploader. |

Run unit tests (18 offline tests):

```bash
pytest c005_highlat_yso_vetting/tests -q
```

---

## Resumen en Español

Revisa las **533 supuestas estrellas bebé (YSO)** señaladas por el ordenador de **Gaia DR3** lejos del plano galáctico (`|b| > 35°`): solo **11 (2.1%)** tienen disco infrarrojo confirmado, mientras que **31** son binarias/rotadores periódicos, **52** falsos positivos planos o mezclados y **439** estrellas sin disco (múltiples, de campo o irregulares sin verificar).
