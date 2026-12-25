# Multi-Engine ZTF DR & Gravitational-Wave Progenitor Audit of Confirmed Hot Subdwarfs (v1.1)

Errata & period-accuracy upgrade (`v1.1`) auditing all **5,226** ZTF-visible (`dec > -28 deg`) spectroscopically confirmed hot subdwarfs from Culpan et al. (2022) `knownhsd` across Gaia DR3 (`<=30"` GAVO neighbors, `277` blend/halo hits, `0` self-matches), AAVSO VSX (J2000, `VSX_GAIA_AUTO` excluded from ground truth), and unclipped dual-band ZTF DR (`4,963` with data, `0` download errors). Fixes `±1/±2 c/d` diurnal aliases (`9` cumulative), asymmetric `2P` doubling above `0.068 d` (`24` cumulative), BLS integer multiples `P/k` (`9` cumulative), `P <= 1.0 d` reflection cap, Culpan `sdB+WD` reconciliation (`5`), BLS-only PN & sparse `P >= 1 d` vetoes, `merges_within_hubble` restricted exclusively to `ULTRACOMPACT_SDB_WD` (`0` `sdB+dM`/`HW Vir` rows), `A₂ >= 1.25 A₁` pure ellipsoidal cutoff, and `[120, 1650] s` p-mode range (`4,883` unvalidated/edge-noise values blanked). Exact `1×` VSX period match: `42/49` (`85.7%`). See `CHANGELOG.md` and https://github.com/luisbustabad-inv/gaia-open-vetting-catalogs/blob/main/SURVEY_TRAPS_GUIDE.md.

## Important Note When Reading CSV Files in Python/pandas
Always read Gaia DR3 `source_id` as `str` and disable default pandas NA parsing so classification labels like `"NA"` are preserved intact:
```python
import pandas as pd
df = pd.read_csv(
    "data/processed/color16_hotsd_master.csv",
    dtype={"source_id": str, "vsx_name": str, "vsx_type": str, "vsx_provenance": str, "sp_class": str},
    keep_default_na=False,
    na_values=["", "null", "NULL", "nan", "NaN"],
)
```

- Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
- License: CC-BY 4.0 (data, figures, reports) / MIT (code, tests)
