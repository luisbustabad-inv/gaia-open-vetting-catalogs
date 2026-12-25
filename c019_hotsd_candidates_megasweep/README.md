# Color #19 — Unified 4-Engine `2 min – 30 d` Mega-Sweep of 26,955 Culpan+22 Hot Subdwarf Candidates (`v1.0`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353)) · **GitHub:** [@luisbustabad-inv](https://github.com/luisbustabad-inv)  
**License:** **CC-BY 4.0** (tables, report, figures) · **MIT** (code, tests)

## Overview

Reproducible, unit-tested, **4-engine homoscedastic `2.0 min – 30.0 d` ZTF DR mega-sweep** across all **`26,955` ZTF-visible Culpan et al. (2022) `J/A+A/662/A40/hotsd` candidates** strictly disjoint from Color #16 (`61,585` all-sky → `31,106` ZTF-visible → `-4,151` `c016` overlap → `26,955`; **`0` ZTF download errors**, `25,395` curves w/ `≥ 40` epochs, **`min_sep = 0.5718"`**, `0` self-matches).

## Final 5-Bucket Classification (`N = 26,955`)

| Bucket | Count | % | Notes |
|---|---:|---:|---|
| **`ULTRACOMPACT_SDB_WD_GW_CANDIDATE`** | **2** | 0.01% | Pure `ELLIP_2X` `sdB+WD` GW candidates only (`4470568614447387776` `72.14 m`, `NADA-V123` `108.72 m` w/ `10.4σ` odd/even); `roche_2x` removed |
| **`HW_VIR_ECLIPSER_OR_REFLECTION_BINARY`** | **241** | 0.89% | `60` sub-day eclipsers (`37` unlisted), `10` Trap #18-vetted long-P eclipsers, `14` `2×` ellip./EB, `157` reflection (`P ≤ 1.0 d`) |
| **`SDBV_PULSATOR_OR_PERIODIC_ROTATOR`** | **146** | 0.54% | `5` rapid `sdBV_p` (`120–1650 s`), `24` g-mode cands (`P ≤ 0.15 d`), `117` periodic rotators (`P > 0.15 d`) |
| **`CONTAMINANT_CV_OUTBURSTER_ALIAS_OR_BLEND`** | **4,805** | 17.83% | `3,248` Gaia halos, `230` CV/flickering, `82` cool-color, `117` off-`M_G`, `55` Trap #17, `12` Trap #18 |
| **`QUIET_OR_LOW_ZTF_HOTSD_CANDIDATE`** | **21,761** | 80.73% | `20,419` quiet + `1,342` `< 40` ZTF epochs |

- **Clean discoveries:** **`389`** (**`319`** absent from independent AAVSO VSX; **`0` known CVs, `0` classical non-binaries, `0` finite `M_G` outside `[2.0, 7.0]`**).
- **Period accuracy & alias repair:** `64` `±1..3 c/d` diurnal beats resolved (`CzeV1431` exact `0.193448 d`), `78` sub-day `P/k`, `89` `2×` odd/even promotions, `112` long-P `P/k` (`VSSP J220820` `1.1197 d`). Final B1+B2 exact `1.00×` VSX periods: **`54/65` (`83.1%`)**; blind B1+B2: **`63/77` (`81.8%`)**.
- **Strict GW scope:** `tau_gw_sdbwd_hyp_myr`, `lisa_fgw_mhz`, and `merges_within_hubble` are computed **exclusively** for Bucket 1 (`2` rows in `c019_ultracompact_gw_candidates.csv`; `NaN`/`False` for all Bucket 2–5 rows and all CVs/AM CVns).
- **Trap #18 (all `ng ≥ 3`):** `12/22` rejected (incl. `6` tested w/ `ng ≥ 5`, median `p_chance = 0.043`).

## Reading CSVs Safely in Python/pandas

```python
import pandas as pd
df = pd.read_csv(
    "data/processed/c019_clean_discoveries_master.csv",
    dtype={"source_id": str, "vsx_name": str, "vsx_type": str, "vsx_provenance": str},
    keep_default_na=False,
    na_values=["", "null", "NULL", "nan", "NaN"],
)
```

## Files & Reproducibility

- Report: [`reports/c019_final_report.md`](reports/c019_final_report.md)
- Summaries: [`data/processed/phase1_summary.json`](data/processed/phase1_summary.json), [`reports/c019_phase2_summary.json`](reports/c019_phase2_summary.json)
- Tables committed: `data/processed/c019_clean_discoveries_master.csv`, `data/processed/c019_ultracompact_gw_candidates.csv`, `data/processed/c019_rv_telescope_targets.csv` (full 26,955-row `color19_hotsd_cand_master.csv` is gitignored and archived in the Zenodo `.zip`)
- Figures: [`fig1`](figures/fig1_hotsd_cand_5bucket_and_traps.png), [`fig2`](figures/fig2_period_amp_and_hyp_lisa_gw.png), [`fig3`](figures/fig3_top_ultracompact_and_hwvir_showcase.png), [`fig4`](figures/fig4_cmd_dereddening_and_vsx_benchmark.png)
- Offline unit tests (**36 tests**): `pytest c019_hotsd_candidates_megasweep/tests -q`

## Resumen en Español

Barrido de 4 motores (`2 min – 30 d`) sobre **`26,955` candidatas `hotsd`** de Culpan+22 disjuntas de `c016` (embudo verificado: `61,585 → 31,106 → -4,151 → 26,955`, `0` errores ZTF). Encuentra **`389` descubrimientos limpios** (**`319`** ausentes de VSX independiente, **`0` CVs, `0` pulsantes clásicas y `0` `M_G` fuera de `[2, 7]`**): **`2`** candidatas ultracompactas `sdB+WD` de ondas gravitacionales (`4470568614447387776` `72,14 m` y `NADA-V123` `108,72 m`, `c019_ultracompact_gw_candidates.csv`; `τ_GW = NaN` fuera de B1), **`54/65` (`83.1%`)** periodos exactos `1,00×` (`CzeV1431` exacta a `0,193448 d`), y **`12/22`** falsos tránsitos rechazados por la **Trampa #18** (mediana `p_chance = 0.043`).
