# Color #15 — Blind 1.025–30 d Exoplanet Transit, Detached Eclipser & Long-Period Rotator Sweep (`v1.1`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353)) · **License:** CC-BY 4.0 (data, figures, reports) / MIT (code, tests) · **Concept DOI:** `10.5281/zenodo.25595969` · **Changelog:** [`CHANGELOG.md`](CHANGELOG.md)

Three-engine homoscedastic search (`1.025–30.0 d`) across all **48,487** cached `0–200 pc` Gaia DR3 white dwarfs (`n_ZTF >= 60` from Colors #8–#9; `97/97` overnight checkpoint chunks, **`6.05 h`** on 48 cores, **`0` errors**):
1. **Dense logarithmic homoscedastic `BoxLeastSquares`** (`100,000` periods, `1.025–15.0 d`, durations `22–137 min`).
2. **Exact Dip-Pair Harmonic BLS** (`1.025–30.0 d`, durations `5.8–28.8 min`, targeting the `WD 1856+534 b` exoplanet transit regime).
3. **Homoscedastic `RFFT+LS`** (`1.025–15.0 d` magnetic WD rotators & reflection binaries).

## What Changed in `v1.1` (External Audit & Trap #18 Upgrade)
- **Trap #18 exact geometric permutation null test (`200` trials):** Evaluated on all **`966`** flat-core-clean `1.025–30 d` transit triggers (median `p_chance = 0.893`). Demoted **`182`** chance alignments (`p_chance > 0.05`) to `BLIND_FP_CHANCE_DIP_ALIGNMENT` and retired the overstated `Gold` / `Silver` labels.
- **Stricter rotator vetting (`LONO log₁₀FAP ≤ -15.0`):** Renamed the bucket from `CONFIRMED_...` to `CANDIDATE_LONGP_ROTATOR_OR_REFLECTION` and demoted **`5`** weak detections (`-15 < LONO ≤ -6`, including `4491309836152379264` and `3082984910130769536`).
- **Widened lunar-beat sidebands (`±0.0065 c/d`, both `+` and `-`):** Re-audited the `0.92–0.96 c/d` region (`146/357` raw dual-band LS detections on the fortnightly lunar beat `P = 1.0726 d`, **Trap #14**); **`0`** transit candidates and **`2`** clean rotators (`381335822504421376` and `3656469211440196736`, both well off `0.9323 c/d`) remain.
- **`c008`/`c009` rotator reconciliation:** Documented why `21` prior `v1.0` rotators had been flagged `FALSE_POSITIVE_OID_BLEND_OR_FAINT_NOISE` in `c008`/`c009` (non-alias-masked `oid_ls_period_d`, including known `ROT/WD` `SDSS J000555.90-100213.5` — NOT blends or halos).

See the full repository trap catalog at [SURVEY_TRAPS_GUIDE.md](https://github.com/luisbustabad-inv/gaia-open-vetting-catalogs/blob/main/SURVEY_TRAPS_GUIDE.md).

## Final 5-Bucket Summary (`v1.1`, `N = 48,487`)
| Bucket | `v1.0` | `v1.1` | % (`v1.1`) |
|---|---:|---:|---:|
| `STRONG_LONGP_TRANSIT_OR_ECLIPSER` | 12 *(Gold)* | **0** | 0.000% |
| `CANDIDATE_LONGP_TRANSIT_OR_DIPPER` | 176 *(Silver)* | **5** | 0.010% |
| `CANDIDATE_LONGP_ROTATOR_OR_REFLECTION` *(was `CONFIRMED_...`)* | 30 | **24** | 0.049% |
| `FALSE_POSITIVE_ALIAS_SUBHARMONIC_OR_BLEND` | 6,440 | **6,629** | 13.672% |
| `QUIET_NO_LONGP_DETECTION` | 41,829 | **41,829** | 86.268% |

**Highlights & rescues (`v1.1`):**
- **`29` clean discoveries** (**`28`** absent from independent AAVSO VSX; **`10`** rescued from Colors #8–#9 `QUIET` and **`21`** from Color #12 `QUIET`).
- **Surviving `5` candidate `1.025–30 d` transits/dippers (`p_chance <= 0.05`, all `NOT_IN_VSX`):** `1383292181587562496` (`53.9 pc`, `6.45168 d`, `dur = 21.6 m`, `p = 0.000`), `1585428628325094400` (`13.48132 d`, `dur = 43.2 m`, `p = 0.005`), `4017019380792709376` (`10.72611 d`, `dur = 21.6 m`, `p = 0.010`), `933343603702004352` (`13.42104 d`, `dur = 43.2 m`, `p = 0.020`), and `907833117166674304` (`EXO`, `2.65303 d`, `dur = 5.8 m`, `f_4σ = 1.00`, `p = 0.025`). *(Caveat: 3-night narrow alignments still require a 4th observed ingress/egress to lock the period uniquely.)*
- **Top `1.025–15 d` candidate magnetic WD rotators (`LONO ≤ -15`):** `2737921155893258496` (`41.4 pc`, `2.84978 d`, `LONO = -261.1`), `381335822504421376` (`1.04797 d`, `LONO = -230.7`), `4608235514718975104` (`4.26749 d`, `LONO = -217.2`), `4235280071072332672` (`11.6 pc`, `G = 13.59`, `1.44176 d`), and known `SDSS J000555.90-100213.5` (`ROT/WD`, `P_VSX = 2.11 d` → `2.10984 d`).
- **Empirical `WD 1856+534 b` audit (`2146576589564898688`):** `2,601` clean SNAD ZTF DR points (`12` within `±7 min` of the Vanderburg+2020 ephemeris), `max Δmag = 0.035 mag` in window — confirming its deep transit cores are absent from SNAD ZTF DR `catflags == 0`.

## Important Note When Reading CSV Files in Python/pandas
Always read Gaia DR3 `source_id` as `str` and disable default pandas NA parsing:
```python
import pandas as pd

df = pd.read_csv(
    "data/processed/c015_clean_discoveries.csv",
    dtype={"source_id": str, "vsx_name": str, "vsx_type": str, "vsx_provenance": str},
    keep_default_na=False,
    na_values=["", "null", "NULL", "nan", "NaN"],
)
```

## Key Files
- Errata & changelog: [`CHANGELOG.md`](CHANGELOG.md)
- Final report: [`reports/c015_final_report.md`](reports/c015_final_report.md)
- Clean discoveries (`29` rows): [`data/processed/c015_clean_discoveries.csv`](data/processed/c015_clean_discoveries.csv)
- All Phase-1 triggers vetted (`6,658` rows): [`data/processed/c015_candidates_master.csv`](data/processed/c015_candidates_master.csv)
- Figures: [`figures/`](figures/)
- Pipeline & tests: [`src/`](src/), [`tests/test_wd_exoplanet_math.py`](tests/test_wd_exoplanet_math.py)

## Quick Run (Offline Tests)
```bash
pytest tests/test_wd_exoplanet_math.py -q
```
