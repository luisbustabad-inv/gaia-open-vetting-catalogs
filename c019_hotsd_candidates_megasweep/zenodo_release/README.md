# Unified 4-Engine 2 min–30 d Mega-Sweep of 26,955 Culpan+22 Hot Subdwarf Candidates (v1.0)

Audits all **26,955** ZTF-visible (`dec > -28 deg`, `G <= 20.0`) hot subdwarf candidates from Culpan et al. (2022) `J/A+A/662/A40/hotsd` strictly disjoint from Color #16 (`61,585` all-sky -> `31,106` ZTF-visible -> `4,151` `c016` overlap excluded -> `26,955`). Uses IRSA Gaia DR3 `<=30"` neighbor cones (`3,248` blends/halos, `0` self-matches, `min_sep = 0.5718"`), J2000 Harvard VizieR AAVSO VSX (`VSX_GAIA_AUTO` excluded from ground truth), and unclipped dual-band SNAD ZTF DR (`25,920` curves, `25,395` w/ `>=40` epochs, **`0` download errors**) across 4 unified homoscedastic engines (`2.0 min - 30.0 d`) with `P/k` submultiple resolution (`7` fixed incl. `UX UMa` exact), **Trap #17** inverted-box/dither veto (`55`), **Trap #14+#15** lunar-beat forest mask (`22`), and **Trap #18** sparse multi-night geometric permutation null test (`16/18` rejected, median `p_chance = 0.398`).

## Honest Notes
- Bucket 1 (`ULTRACOMPACT_SDB_WD_LISA_CANDIDATE`, `N = 16`) is a **blind photometric candidate pool** containing `5` known `IBWD`/AM CVn binaries, `1` `DQ+E` spin mimic (`BG CMi`, `tau_GW = NaN`), `1` `DSCT`, `1` `R:`, and **`8` unvetted candidates pending spectroscopy** (`6` `NOT_IN_VSX` + `2` `VSX_GAIA_AUTO`).
- `tau_gw_sdbwd_hyp_myr` assumes a hypothetical detached `0.47 + 0.55 Msun sdB+WD` binary for Buckets 1 & 2 non-CV sources only (`21` known VSX CVs and all Bucket 3 pulsators/rotators are set to `NaN`).

## Important Note When Reading CSV Files in Python/pandas
Always read Gaia DR3 `source_id` as `str` and disable default pandas NA parsing so classification labels like `"NA"` are preserved intact:
```python
import pandas as pd
df = pd.read_csv(
    "data/processed/color19_hotsd_cand_master.csv",
    dtype={"source_id": str, "vsx_name": str, "vsx_type": str, "vsx_provenance": str},
    keep_default_na=False,
    na_values=["", "null", "NULL", "nan", "NaN"],
)
```

- Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
- License: CC-BY 4.0 (data, figures, report) / MIT (code, tests)
