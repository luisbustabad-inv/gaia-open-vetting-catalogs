# Color #19 — Unified 4-Engine `2 min – 30 d` Mega-Sweep of 26,955 Culpan+22 Hot Subdwarf Candidates (`v1.0`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353)) · **GitHub:** [@luisbustabad-inv](https://github.com/luisbustabad-inv)  
**License:** **CC-BY 4.0** (tables, report, figures) · **MIT** (code, tests)

## Overview

Reproducible, unit-tested, **4-engine homoscedastic `2.0 min – 30.0 d` ZTF DR mega-sweep** across all **`26,955` ZTF-visible Culpan et al. (2022) `J/A+A/662/A40/hotsd` candidates** strictly disjoint from Color #16 (`61,585` all-sky → `31,106` ZTF-visible → `-4,151` `c016` overlap → `26,955`; **`0` ZTF download errors**, `25,395` curves w/ `≥ 40` epochs, **`min_sep = 0.5718"`**, `0` self-matches).

## Final 5-Bucket Classification (`N = 26,955`)

| Bucket | Count | % | Notes |
|---|---:|---:|---|
| **`ULTRACOMPACT_SDB_WD_GW_CANDIDATE`** | **3** | 0.01% | `4470568614447387776` (`72.14 m`, detached `τ_GW`), `ZTF J2228+4949` (`28.56 m`, `IBWD`), `NADA-V123` (`108.72 m`, `IBWD:`); `τ_GW = NaN` for `IBWD`/`IBWD:` |
| **`HW_VIR_ECLIPSER_OR_REFLECTION_BINARY`** | **242** | 0.90% | `60` sub-day eclipsers (`37` unlisted), `11` Trap #18-vetted long-P eclipsers, `14` `2×` ellip./EB, `157` reflection (`P ≤ 1.0 d`) |
| **`SDBV_PULSATOR_OR_PERIODIC_ROTATOR`** | **146** | 0.54% | `5` rapid `sdBV_p` (`120–1650 s`), `24` g-mode cands (`P ≤ 0.15 d`), `117` periodic rotators (`P > 0.15 d`) |
| **`CONTAMINANT_CV_OUTBURSTER_ALIAS_OR_BLEND`** | **4,803** | 17.82% | `3,248` Gaia halos, `230` CV/flickering, `82` cool-color, `117` off-`M_G`, `55` Trap #17, `12` Trap #18 |
| **`QUIET_OR_LOW_ZTF_HOTSD_CANDIDATE`** | **21,761** | 80.73% | `20,419` quiet + `1,342` `< 40` ZTF epochs |

- **Clean discoveries:** **`391`** (**`320`** absent from independent AAVSO VSX; **`0` known CVs/classical non-binaries *after post-benchmark VSX hygiene*** — `14/85 = 16.5%` removed from known VSX subset, implying an analogous residual contamination among unlisted stars; **`125`** lack `parallax_snr ≥ 2` `M_G`).
- **Period accuracy & alias repair:** `2477` `±1..3 c/d` diurnal beats resolved (`CzeV1431` exact `0.193448 d`), `90` sub-day `P/k`, `79` `2×` odd/even promotions, `112` long-P `P/k` (**`VSSP J220820` `1.1197 d` exact**). Final B1+B2 exact `1.00×` VSX periods: **`56/66` (`84.8%`)**; blind B1+B2: **`64/77` (`83.1%`)**. Symmetric `ORB_REFL` rows also publish `period_2x_doublewave_d`.
- **Strict GW scope:** `lisa_fgw_mhz` is computed **exclusively** for Bucket 1 (`3` rows in `c019_ultracompact_gw_candidates.csv`); Peters (1964) `tau_gw_sdbwd_hyp_myr` / `merges_within_hubble` are set to `NaN`/`False` for all Bucket 2–5 rows **and** for mass-transferring `IBWD`/`IBWD:` systems (`ZTF J2228+4949`, `NADA-V123`).
- **Trap #18 (all `ng ≥ 3`):** `12/24` rejected (incl. `8` tested w/ `ng ≥ 5`, median `p_chance = 0.023`).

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
- Tables committed: `data/processed/c019_clean_discoveries_master.csv`, `data/processed/c019_ultracompact_gw_candidates.csv`, `data/processed/c019_rv_telescope_targets.csv`, `reports/c019_all_26955_decisions_ledger.csv` (compact 26,955-row pre/post-VSX audit ledger with `has_reliable_mg` and Trap #21 `HMJD_UTC -> BJD_TDB` ephemerides; full `color19_hotsd_cand_master.csv` is archived in the Zenodo `.zip`)
- Figures: [`fig1`](figures/fig1_hotsd_cand_5bucket_and_traps.png), [`fig2`](figures/fig2_period_amp_and_ultracompact_gw.png), [`fig3`](figures/fig3_top_ultracompact_and_hwvir_showcase.png), [`fig4`](figures/fig4_cmd_dereddening_and_vsx_benchmark.png)
- Offline unit tests (**36 tests**): `pytest c019_hotsd_candidates_megasweep/tests -q`

## Resumen en Español

Barrido de 4 motores (`2 min – 30 d`) sobre **`26,955` candidatas `hotsd`** de Culpan+22 disjuntas de `c016` (embudo verificado: `61,585 → 31,106 → -4,151 → 26,955`, `0` errores ZTF). Encuentra **`391` descubrimientos limpios** (**`320`** ausentes de VSX independiente; `0` CVs/pulsantes clásicas conocidas *tras higiene VSX post-benchmark*, con `~16.5%` de contaminación residual esperada en no listadas; `125` sin `M_G` por `plx S/N < 2`): **`3`** ultracompactas GW en B1 (`4470568614447387776` `72,14 m`, `ZTF J2228+4949` `28,56 m` `IBWD` y `NADA-V123` `108,72 m` `IBWD:`, `τ_GW = NaN` para `IBWD`/`IBWD:`), **`56/66` (`84.8%`)** periodos exactos `1,00×` (`CzeV1431`, `VSSP J220820`), y **`12/24`** falsos tránsitos rechazados por la **Trampa #18**.
