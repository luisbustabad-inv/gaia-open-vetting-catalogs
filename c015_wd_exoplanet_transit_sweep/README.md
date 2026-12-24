# Color #15 — Blind 1.025–30 d Exoplanet Transit, Detached Eclipser & Long-Period Rotator Sweep (`v1.0`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353)) · **License:** CC-BY 4.0 (data, figures, reports) / MIT (code, tests)

Three-engine homoscedastic search (`1.025–30.0 d`) across all **48,487** cached `0–200 pc` Gaia DR3 white dwarfs (`n_ZTF >= 60` from Colors #8–#9; `97/97` overnight checkpoint chunks, **`6.05 h`** on 48 cores, **`0` errors**):
1. **Dense logarithmic homoscedastic `BoxLeastSquares`** (`100,000` periods, `1.025–15.0 d`, durations `22–137 min`).
2. **Exact Dip-Pair Harmonic BLS** (`1.025–30.0 d`, durations `5.8–28.8 min`, targeting the `WD 1856+534 b` exoplanet transit regime).
3. **Homoscedastic `RFFT+LS`** (`1.025–15.0 d` magnetic WD rotators & reflection binaries).

Targeted Phase 2 vetting checks every raw unclipped ZTF DR curve for flat-core contradictions (`415` stars vetoed), searches `0.12–1.00 d` subharmonics + excludes already-detected `c012` sub-day eclipsers (`214` subharmonics removed), masks extended lunar/rational aliases (**`146/357`** raw dual-band LS detections caught on the fortnightly lunar beat `P = 1.0726 d` — **Trap #14**), vetoes out-of-band `0.25–1.025 d` / `> 15 d` diurnal-beat LS impostors (`31` killed, incl. `SDSS J121929.46+471522.8` & `MS Peg`), enforces multi-night `LS LONO <= -6.0`, queries **`885`** fresh GAVO `gaia.dr3lite` `<= 30"` neighbor cones (`0` self-matches, `63` Sirius-like wide binaries), and reuses J2000-propagated Harvard VizieR AAVSO VSX provenance (`VSX_GAIA_AUTO` excluded from ground truth).

## Final 5-Bucket Summary (`N = 48,487`)
| Bucket | Count | % |
|---|---:|---:|
| `STRONG_LONGP_TRANSIT_OR_ECLIPSER` | **12** | 0.025% |
| `CANDIDATE_LONGP_TRANSIT_OR_DIPPER` | **176** | 0.363% |
| `CONFIRMED_LONGP_ROTATOR_OR_REFLECTION` | **30** | 0.062% |
| `FALSE_POSITIVE_ALIAS_SUBHARMONIC_OR_BLEND` | **6,440** | 13.282% |
| `QUIET_NO_LONGP_DETECTION` | **41,829** | 86.268% |

**Highlights & rescues:**
- **`218` clean discoveries** (**`216`** absent from independent AAVSO VSX; **`148`** rescued from Colors #8–#9 `QUIET` and **`200`** from Color #12 `QUIET`).
- **Top Gold narrow transit follow-up targets** (zero flat-core contradictions, dual-band `zg`+`zr`, `f_4σ = 1.00`, `NOT_IN_VSX`, previously `QUIET`): `3108543191060840960` (`1.26386 d`), `2287917327548728192` (`8.20843 d`), `4194084458455944448` (`49.2 pc`, `2.04208 d`), and `2077260657835540992` (`82.2 pc`, `5.38014 d`). *(Caveat: 3-night narrow alignments require a 4th observed ingress/egress to lock the period uniquely.)*
- **Top `1.025–15 d` magnetic WD rotators:** `2737921155893258496` (`41.4 pc`, `2.84978 d`, `LONO = -261.1`), `381335822504421376` (`1.04797 d`, `LONO = -230.7`), `4235280071072332672` (`11.6 pc`, `G = 13.59`, `1.44176 d`), and known `SDSS J000555.90-100213.5` (`ROT/WD`, `P_VSX = 2.11 d` → `2.10984 d`).
- **Empirical `WD 1856+534 b` audit (`2146576589564898688`):** `2,601` clean SNAD ZTF DR points (`12` within `±7 min` of the Vanderburg+2020 ephemeris), `max Δmag = 0.035 mag` in window — confirming its deep transit cores are absent from SNAD ZTF DR `catflags == 0`.

## Important Note When Reading CSV Files in Python/pandas
Always read Gaia DR3 `source_id` as `str` and disable default pandas NA parsing:
```python
import pandas as pd

df = pd.read_csv(
    "c015_wd_exoplanet_transit_sweep/data/processed/c015_clean_discoveries.csv",
    dtype={"source_id": str, "vsx_name": str, "vsx_type": str, "vsx_provenance": str},
    keep_default_na=False,
    na_values=["", "null", "NULL", "nan", "NaN"],
)
```

## Key Files
- Final report: [`reports/c015_final_report.md`](reports/c015_final_report.md)
- Clean discoveries (`218` rows): [`data/processed/c015_clean_discoveries.csv`](data/processed/c015_clean_discoveries.csv)
- All Phase-1 triggers vetted (`6,658` rows): [`data/processed/c015_candidates_master.csv`](data/processed/c015_candidates_master.csv)
- Figures: [`figures/`](figures/)
- Pipeline & tests: [`src/`](src/), [`tests/test_wd_exoplanet_math.py`](tests/test_wd_exoplanet_math.py)

## Quick Run (Offline Tests)
```bash
pytest c015_wd_exoplanet_transit_sweep/tests -q
```
