# Blind 1.025–30 d Exoplanet Transit & Long-Period Sweep of 0–200 pc Gaia DR3 White Dwarfs (v1.0)

Three-engine homoscedastic search (`100k` log-BLS `1.025–15 d`, exact Dip-Pair Harmonic BLS `1.025–30 d`, and `RFFT+LS` `1.025–15 d`) across all **48,487** cached `0–200 pc` Gaia DR3 white dwarfs (`n_ztf >= 60`, `6.053 h`, `0` errors), vetted with zero-flat-core transit checking, sub-day subharmonic search, fortnightly lunar-beat alias masking (Trap #14), GAVO `<=30"` neighbor cones (`0` self-matches), and J2000 AAVSO VSX crossmatching.

## Important Note When Reading CSV Files in Python/pandas
Always read Gaia DR3 `source_id` as `str` and disable default pandas NA parsing so classification labels like `"NA"` are preserved intact:
```python
import pandas as pd
df = pd.read_csv(
    "data/processed/c015_clean_discoveries.csv",
    dtype={"source_id": str, "vsx_name": str, "vsx_type": str, "vsx_provenance": str},
    keep_default_na=False,
    na_values=["", "null", "NULL", "nan", "NaN"],
)
```

- Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
- License: CC-BY 4.0 (data, figures, reports) / MIT (code, tests)
