# Blind 1.025–30 d Exoplanet Transit & Long-Period Sweep of 0–200 pc Gaia DR3 White Dwarfs (v1.1)

Errata & Trap #18 upgrade (`v1.1`) of the three-engine homoscedastic search across all **48,487** cached `0–200 pc` Gaia DR3 white dwarfs (`n_ztf >= 60`, `6.053 h`, `0` errors). Applies the exact 200-trial geometric zero-flat-core permutation null test (`Trap #18`: `181/966` chance alignments rejected, median `p_chance = 0.893`), widens lunar-beat sidebands (`±0.0065 c/d`, both `+` and `-`), tightens rotators to `LONO log₁₀FAP ≤ -15` (`5` weak demoted), reconciles `21` prior `c008`/`c009` rotator verdicts, and retires `Gold`/`Silver` and `CONFIRMED` labels. See `CHANGELOG.md` and https://github.com/luisbustabad-inv/gaia-open-vetting-catalogs/blob/main/SURVEY_TRAPS_GUIDE.md.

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
