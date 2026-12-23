# Color #13 — Complete All-Sky Audit of Gaia DR3 ML RCB Candidates (`v1.0`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))

Reproducible, unit-tested open-data catalog auditing all **153** all-sky `gaiadr3.vari_classifier_result` (`best_class_name = 'RCB'`) candidates across **Gaia DR3** (`+ <=30"` neighbors), **AllWISE + 2MASS**, **10.5-year NEOWISE-R**, **ZTF DR** (`dec > -28°`), **Tisserand et al. (2020, 2022)**, and **AAVSO VSX**.

## Key Files
- Final report: [`reports/c013_final_report.md`](reports/c013_final_report.md)
- Master table (`153` rows): [`data/processed/color13_rcb_master.csv`](data/processed/color13_rcb_master.csv)
- Figures: [`figures/`](figures/)
- Pipeline & tests: [`src/`](src/), [`tests/test_rcb_vetting_math.py`](tests/test_rcb_vetting_math.py)

## Quick Run (Offline Tests)
```bash
pytest c013_gaia_rcb_vetting/tests -q
```
