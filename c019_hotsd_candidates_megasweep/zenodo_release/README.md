# Unified 4-Engine 2 min–30 d Mega-Sweep of 26,955 Culpan+22 Hot Subdwarf Candidates (v1.0)

Audits all **26,955** ZTF-visible (`dec > -28 deg`, `G <= 20.0`) hot subdwarf candidates from Culpan et al. (2022) `J/A+A/662/A40/hotsd` strictly disjoint from Color #16 (`61,585` all-sky -> `31,106` ZTF-visible -> `-4,151` `c016` overlap -> `26,955`). Uses IRSA Gaia DR3 `<=30"` neighbor cones (`3,248` blends/halos, `0` self-matches, `min_sep = 0.5718"`), J2000 Harvard VizieR AAVSO VSX (`VSX_GAIA_AUTO` excluded from ground truth), and unclipped dual-band SNAD ZTF DR (`25,920` curves, `25,395` w/ `>=40` epochs, **`0` download errors**) across 4 unified homoscedastic engines (`2.0 min - 30.0 d`) with `±1..3 c/d` diurnal-alias resolution (`64` fixed incl. `CzeV1431` exact `0.193448 d`), `P/k` submultiple resolution (`78` sub-day + `112` long-P), `2x` odd/even promotions (`89`), **Trap #17** (`55`), **Trap #14+#15** (`28`), and **Trap #18** across all `ng >= 3` (`12/22` rejected, median `p_chance = 0.043`).

## Honest Notes
- Clean discoveries (`N = 389`, `319` absent from independent VSX) pass the hot-subdwarf `2.0 <= M_G <= 7.0` locus, strict blue color gates, CV/flickering veto, and post-benchmark VSX hygiene (`0` known CVs/AM CVns and `0` known classical non-binary variables in `c019_clean_discoveries_master.csv` and `c019_rv_telescope_targets.csv`).
- Bucket 1 (`ULTRACOMPACT_SDB_WD_GW_CANDIDATE`, `N = 2`) contains ONLY pure asymmetry-verified ellipsoidal `sdB+WD` GW candidates (`4470568614447387776` `72.14 m`, `M_G = 5.45`, `VSX_GAIA_AUTO`; `NADA-V123` `108.72 m`, `M_G = 4.19`, `10.4σ` dual-band odd/even asymmetry, VSX `IBWD:` lists `54.36 m`). Blind `roche_2x` doubling was removed (`ES Cet` `10.34 m`, `MGAB-V248` `27.95 m` exact `1x`).
- `tau_gw_sdbwd_hyp_myr`, `lisa_fgw_mhz`, and `merges_within_hubble` are computed **exclusively** for Bucket 1 (`c019_ultracompact_gw_candidates.csv`); all Bucket 2–5 rows and known CVs/AM CVns are set to `NaN`/`False`.
- Period accuracy vs. independent VSX: blind B1+B2 `63/77` (`81.8%`), final clean B1+B2 `54/65` (`83.1%`).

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
