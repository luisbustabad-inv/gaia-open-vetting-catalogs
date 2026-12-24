# Multi-Engine ZTF DR & Gravitational-Wave Progenitor Audit of Confirmed Hot Subdwarfs (v1.0)

Audits all **5,226** ZTF-visible (`dec > -28 deg`) spectroscopically confirmed hot subdwarfs from Culpan et al. (2022) `knownhsd` across Gaia DR3 (`<=30"` GAVO neighbors, `277` blend/halo hits, `0` self-matches), AAVSO VSX (J2000, `VSX_GAIA_AUTO` excluded from ground truth), and unclipped dual-band ZTF DR (`4,963` with data, `0` download errors) using 3 complementary engines (`120 s` to `30 d`): rapid `sdBV` `RFFT+LS` (low-frequency sideband veto), orbital `RFFT+LS` with physical `DOUBLE_2X` (`P_ls <= 0.068 d`) ellipsoidal/reflection decomposition + out-of-band diurnal-beat veto + **Trap #15** `k ± m/P_syn` lunar-diurnal beat mask (`163` artifacts killed), and homoscedastic `60k BLS` + `Dip-Pair Harmonic BLS` with zero-flat-core veto.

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
