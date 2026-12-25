# Unified 4-Engine 2 min–30 d Mega-Sweep of 200–400 pc Gaia DR3 White Dwarfs (v1.0)

Audits all **58,109** strictly disjoint `200–400 pc` Gentile Fusillo+21 white dwarfs (`dec > -28 deg`, `P_WD >= 0.75`, `13 <= G <= 20`, `Plx/e_Plx >= 5`) using four homoscedastic ZTF DR engines (`2.0 min – 30.0 d`, `6.74 h`, `0` download errors) with all 17 empirical cross-survey trap defenses.

## Important Note When Reading CSV Files in Python/pandas
Always read Gaia DR3 `source_id` as `str` and disable default pandas NA parsing so classification labels like `"NA"` are preserved intact:
```python
import pandas as pd
df = pd.read_csv(
    "data/processed/c018_full_58k_wd400_master.csv",
    dtype={"source_id": str, "vsx_name": str, "vsx_type": str, "vsx_provenance": str},
    keep_default_na=False,
    na_values=["", "null", "NULL", "nan", "NaN"],
)
```

- Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
- License: CC-BY 4.0 (data, figures, reports) / MIT (code, tests)
