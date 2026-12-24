# Multi-Survey & Unclipped ZTF DR Audit of High-Mass-Function Gaia DR3 SB1/SB1C Orbits (v1.0)

Audits all **7,458** ZTF-visible (`dec > -28 deg`, `f(M) >= 0.15 Msun`) Gaia DR3 `SB1`/`SB1C` spectroscopic orbits (`I/357/tbosb1` + `tbosb1c`) across Gaia DR3 `<=30"` GAVO neighbors (`413` blends/halos, `0` self-matches), ESA Gaia DR3 `astrophysical_parameters` + Harvard VizieR `I/355/paramp` (`7,458` exact matches), J2000 AAVSO VSX (`VSX_GAIA_AUTO` excluded from ground truth), and unclipped dual-band ZTF DR (`7,458` cached files, `5,354` non-empty curves, `0` download errors).

## Important Note When Reading CSV Files in Python/pandas
Always read Gaia DR3 `source_id` as `str` and disable default pandas NA parsing so classification labels like `"NA"` are preserved intact:
```python
import pandas as pd
df = pd.read_csv(
    "data/processed/color17_sb1_master.csv",
    dtype={"source_id": str, "vsx_name": str, "vsx_type": str, "vsx_provenance": str},
    keep_default_na=False,
    na_values=["", "null", "NULL", "nan", "NaN"],
)
```

- Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
- License: CC-BY 4.0 (data, figures, reports) / MIT (code, tests)
