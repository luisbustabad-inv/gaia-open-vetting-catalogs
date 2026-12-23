# Complete All-Sky Multi-Survey Audit of Gaia DR3 ML R Coronae Borealis Candidates (v1.0)

Audits all **153** all-sky `gaiadr3.vari_classifier_result` (`best_class_name = 'RCB'`) candidates across Gaia DR3 (+ `<=30"` neighbors), AllWISE + 2MASS (Harvard VizieR `II/328/allwise`), 10.5-year NEOWISE-R (`sep <= 3.0"` per exposure, W2 upper-limit safe, sub-Nyquist LS on `[366, 1000] d`), unclipped ZTF DR (`dec > -28°`, diurnal alias-masked LS), Tisserand et al. (2020, 2022), and Harvard VizieR AAVSO VSX.

## Important Note When Reading `color13_rcb_master.csv` in Python/pandas
AAVSO VSX uses **`Type = "NA"`** for Fast Classical Novae (`V5667 Sgr` and `V5933 Sgr`). Default `pandas.read_csv()` silently parses `"NA"` as missing `NaN`! Always load the table with:
```python
import pandas as pd
df = pd.read_csv(
    "data/processed/color13_rcb_master.csv",
    dtype={"source_id": str, "vsx_name": str, "vsx_type": str},
    keep_default_na=False,
    na_values=["", "null", "NULL", "nan", "NaN"],
)
```

- Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
- License: CC-BY 4.0 (data, figures, reports) / MIT (code, tests)
