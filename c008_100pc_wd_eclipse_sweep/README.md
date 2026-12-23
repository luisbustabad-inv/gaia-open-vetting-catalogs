# Color #8 — Unclipped ZTF DR Eclipse & Variability Sweep of 11,391 Nearby (`d ≤ 100 pc`) Gaia DR3 White Dwarfs (`v1.0`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))  
**Zenodo DOI:** [10.5281/zenodo.25522074](https://doi.org/10.5281/zenodo.25522074) (`v1.0` — **Published**)  
**Licenses:** Code under [MIT](../LICENSE) · Data, reports & figures under **CC-BY 4.0**

---

## Overview

Unclipped dual-band **ZTF DR** (`catflags == 0`, **`0` download errors**) time-domain sweep and forensic anti-artifact audit of **all 11,391 ZTF-visible** (`dec > -28°`, `13.0 ≤ G ≤ 20.5`) nearby (`d ≤ 100 pc`) **Gaia DR3 white dwarfs** (`10,143` with ≥40 epochs):

| Final Bucket | Count | % |
|---|---:|---:|
| `QUIET_OR_INSUFFICIENT_ZTF_WD` (`8,524` flat + `1,248` `<40` ZTF epochs) | **9,772** | 85.79% |
| `FALSE_POSITIVE_OID_BLEND_OR_FAINT_NOISE` (5 ZTF artifact traps + Gaia blends/halos ≤30″) | **1,575** | 13.83% |
| `CONFIRMED_ECLIPSING_OR_DEEP_DIPPER_WD` (`0` sharp `mc_fap < 0.02` eclipses; `26` 5σ deep dippers) | **26** | 0.23% |
| `CONFIRMED_ERUPTIVE_OR_IRREGULAR_WD` (`χ²ᵣ ≥ 3.0`, incl. `NSV 25966` & `5135133886317601280`) | **10** | 0.09% |
| `CONFIRMED_PERIODIC_VARIABLE_WD` (exact `GH Leo`, `BV Cet`, `MS Peg`, `2951380789991336192` + 3 uncatalogued) | **8** | 0.07% |

- **97.3% (`1,575 / 1,619`)** of raw non-flat alerts eliminated across **5 verified ZTF artifact traps**: single-band glitches (`455`), `<5σ` faint noise (`300`), low-significance residuals (`298`), **heteroscedastic faint-limit bias** (`231`), **Sirius-like bright-star halo glare ≤30″** (`86`, including **`61` physical wide binaries** sharing the WD parallax!), Gaia PSF/wing blends (`73` ≤2.5″, `34` 2.5″–6″), low-`R²`/alias residuals (`55`), and multi-OID zero-point offsets (`43`).
- **Key VSX validation & anti-contamination win:** exact period matches on `GH Leo` (`0.141659 d` vs. `0.1417 d`) and `Gaia DR3 2951380789991336192` (`0.185960 d` vs. `0.1860 d`), newly measured period for `Gaia DR3 3984115430179696128` (`0.135539 d`), and **caught `6888046005595865472`** as blended with a `DSCT|GDOR|SXPHE` pulsator (`6888046005594685312`) within `2.5″`!

![Color #8 5-Bucket Classification and Anti-Artifact Funnel](figures/fig1_100pc_wd_5bucket_breakdown.png)
![Showcase of Clean Confirmed Periodic and Eruptive 100 pc WDs](figures/fig3_confirmed_variables_showcase.png)
![Forensic Proof of Three Major ZTF DR False-Positive Traps](figures/fig4_artifact_traps_and_vsx_benchmark.png)

---

## Key Outputs & Reports

- Full report: [reports/color8_final_report.md](reports/color8_final_report.md)
- Primary catalog: `data/processed/color8_100pc_wd_master.csv` (**11,391 rows**, `4.34 MB`)
- Ultra-pure active/variable subset: `data/processed/color8_confirmed_variables_and_eclipsers.csv` (**44 rows**)

---

## Code Guide (`src/` & `tests/`)

| File | Role |
|---|---|
| `src/wd_eclipse_math.py` | Pure math: astrometry, diurnal alias guard (`0.5, 1..8 c/d`), Rayleigh dip coherence, 2-stage BLS, per-OID alignment, `1/2 d` sidereal beat-alias agreement, baseline-floored `5σ` bright-side gating, 30″ bright-halo glare classifier, MC FAP, 5-bucket classifier. |
| `src/step1_build_sample.py` | Queries all `11,391` ZTF-visible 100 pc Gaia DR3 white dwarfs. |
| `src/step2_overnight_sweep.py` | Parallel overnight SNAD ZTF DR download (`0` errors) and unclipped Rayleigh/BLS/LS sweep. |
| `src/step3_anti_artifact_vetting.py` | Per-OID re-audit, ESA Gaia DR3 `30″` neighbor/halo vetting, and Harvard VizieR AAVSO VSX cross-match. |
| `src/step4_report_and_figures.py` | Generates `fig1`–`fig4` and `reports/color8_final_report.md`. |
| `src/step5_build_zenodo_release.py` & `src/upload_to_zenodo.py` | SHA-256-verified Zenodo `v1.0` bundler & draft uploader. |

Run unit tests (14 offline tests):

```bash
pytest c008_100pc_wd_eclipse_sweep/tests -q
```

---

## Resumen en Español

Barrido completo en **ZTF DR sin recorte** (`0` errores de descarga) de las **11.391 enanas blancas cercanas (`d ≤ 100 pc`, `dec > -28°`)** de **Gaia DR3**. Al auditar una por una las **1.619 alertas brutas**, descartamos el **97,3% (`1.575`)** cazando **5 trampas reales de ZTF** (artefactos monobanda, ruido `<5σ`, sesgo heterocedástico cerca del límite `G ≥ 19`, saltos entre campos `OID` y deslumbramiento tipo Sirio de **61 binarias anchas físicas** con compañeras brillantes en `6″–30″`). El resultado final aísla **44 objetos limpios** (`26` candidatas de caídas profundas, `10` eruptivas/CV/fulgurantes con `χ²ᵣ ≥ 3.0` incluyendo `NSV 25966` y la candidata `5135133886317601280` de `2.32 mag`, y `8` periódicas confirmadas incluyendo `GH Leo`, `BV Cet` y `MS Peg`).
