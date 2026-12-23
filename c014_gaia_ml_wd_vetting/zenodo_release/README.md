# Complete All-Sky Multi-Survey Audit of Gaia DR3 ML Variable White Dwarf Candidates (v1.0)

Audits all **910** all-sky `gaiadr3.vari_classifier_result` (`best_class_name = 'WD'`) candidates across Gaia DR3 (`+ <=30"` neighbors), Gentile Fusillo+21 (`maincat` + `sdssspec`), Culpan+22 & Geier+20 hot subdwarfs, Guidry+21 ZZ Cetis, AllWISE (ESA Gaia TAP), AAVSO VSX, and unclipped ZTF DR (`dec > -28°`, dual-regime `RFFT+LS` 120–1800 s & homoscedastic `120k BLS`, `0` errors).

## Important Note When Reading `color14_ml_wd_master.csv` in Python/pandas
Always read Gaia DR3 `source_id` as string and disable default pandas NA parsing so classification labels are never corrupted:
```python
import pandas as pd
df = pd.read_csv(
    "data/processed/color14_ml_wd_master.csv",
    dtype={"source_id": str, "vsx_name": str, "vsx_type": str, "vsx_provenance": str},
    keep_default_na=False,
    na_values=["", "null", "NULL", "nan", "NaN"],
)
```

- Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
- License: CC-BY 4.0 (data, figures, reports) / MIT (code, tests)
