# Color #19 — Unified 4-Engine `2 min – 30 d` Mega-Sweep of 26,955 Culpan+22 Hot Subdwarf Candidates (`v1.0`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353)) · **GitHub:** [@luisbustabad-inv](https://github.com/luisbustabad-inv)  
**License:** **CC-BY 4.0** (tables, report, figures) · **MIT** (code, tests)

## Overview

Reproducible, unit-tested, **4-engine homoscedastic `2.0 min – 30.0 d` ZTF DR mega-sweep** across all **`26,955` ZTF-visible Culpan et al. (2022) `J/A+A/662/A40/hotsd` candidates** strictly disjoint from Color #16 (`61,585` all-sky → `31,106` ZTF-visible → `4,151` `c016` overlap excluded → `26,955`; **`0` ZTF download errors**, `25,395` curves w/ `≥ 40` epochs, **`min_sep = 0.5718"`**, `0` self-matches).

## Final 5-Bucket Classification (`N = 26,955`)

| Bucket | Count | % | Notes |
|---|---:|---:|---|
| **`ULTRACOMPACT_SDB_WD_LISA_CANDIDATE`** | **16** | 0.06% | `5` known `IBWD`/AM CVn, `1` `DQ+E` (`BG CMi`, `τ_GW = NaN`), `1` `DSCT`, `1` `R:`, **`8` unvetted pending spectra** (`6` `NOT_IN_VSX` + `2` `VSX_GAIA_AUTO`) |
| **`HW_VIR_ECLIPSER_OR_REFLECTION_BINARY`** | **472** | 1.75% | `111` sub-day eclipsers (`7` `P/k` fixed incl. `UX UMa` exact), `12` Trap #18-vetted long-P eclipsers, `349` reflection/EW/R |
| **`SDBV_PULSATOR_ROTATOR_OR_COOL_MIMIC`** | **219** | 0.81% | `4` rapid `sdBV_p` (`2921084...` `7.26 m`, `1869629...` `7.86 m`), `208` g-mode/rotators, `7` cool `sdA/SX Phe` mimics |
| **`CONTAMINANT_CV_OUTBURSTER_ALIAS_OR_BLEND`** | **4,468** | 16.58% | `3,248` Gaia halos, `106` CVs, `70` flat-core, `55` Trap #17, `22` Trap #14/15, **`16` Trap #18** |
| **`QUIET_OR_LOW_ZTF_HOTSD_CANDIDATE`** | **21,780** | 80.80% | `20,438` quiet + `1,342` `< 40` ZTF epochs |

- **Clean discoveries:** **`707`** (**`544`** absent from independent AAVSO VSX).
- **Blind independent VSX benchmark:** **`72/108` (`66.7%`)** eclipsers in B1+B2 (`76/108` any clean); **`186/187`** CVs kept out of B1; **`97/139`** exact `1.00×` periods.
- **Honest `tau_gw_sdbwd_hyp_myr` caveat:** Hypothetical `0.47 + 0.55 M☉` detached `sdB+WD` bound computed for Buckets 1 & 2 non-CV sources only (`15` B1 + `75` B2 sub-day + `211` B2 reflection `< 13.8 Gyr`; `21` known VSX CVs & all Bucket 3 set to `NaN`).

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
- Tables committed: `data/processed/c019_clean_discoveries_master.csv`, `data/processed/c019_lisa_gw_candidates.csv`, `data/processed/c019_rv_telescope_targets.csv` (full 26,955-row `color19_hotsd_cand_master.csv` is gitignored and archived in the Zenodo `.zip`)
- Figures: [`fig1`](figures/fig1_hotsd_cand_5bucket_and_traps.png), [`fig2`](figures/fig2_period_amp_and_hyp_lisa_gw.png), [`fig3`](figures/fig3_top_ultracompact_and_hwvir_showcase.png), [`fig4`](figures/fig4_cmd_dereddening_and_vsx_benchmark.png)
- Offline unit tests (**30 tests**): `pytest c019_hotsd_candidates_megasweep/tests -q`

## Resumen en Español

Barrido de 4 motores (`2 min – 30 d`) sobre **`26.955` candidatas `hotsd`** de Culpan+22 disjuntas de `c016` (`0` errores ZTF, `25.395` curvas con `≥ 40` épocas). Encuentra **`707` descubrimientos limpios** (**`544`** fuera de VSX independiente), incluidos **`16`** objetos en el cubo ultracompacto `sdB+WD`/LISA (`8` sin revisar pendientes de espectro), **`7`** submúltiplos `P/k` corregidos (`UX UMa` exacta a `0,196672 d`), **`16/18`** falsos tránsitos dispersos eliminados por la **Trampa #18** (mediana `p_chance = 0.398`), y **`21` CVs** con `τ_GW = NaN`.
