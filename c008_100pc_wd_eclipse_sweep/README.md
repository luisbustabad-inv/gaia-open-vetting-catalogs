# Color #8 — Unclipped ZTF DR Eclipse & Variability Sweep of 14,350 Nearby (`d ≤ 100 pc`) Gaia DR3 White Dwarfs (`v1.1`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))  
**Zenodo DOI:** [10.5281/zenodo.25522074](https://doi.org/10.5281/zenodo.25522074) (`v1.0` published · `v1.1` ready)  
**Licenses:** Code under [MIT](../LICENSE) · Data, reports & figures under **CC-BY 4.0**

---

## Overview

Unclipped dual-band **ZTF DR** (`catflags == 0`, **`0` download errors**) time-domain sweep and forensic anti-artifact audit of **all 14,350 ZTF-visible** (`dec > -28°`, `13.0 ≤ G ≤ 20.5`) nearby (`d ≤ 100 pc`) **Gaia DR3 white dwarfs** (upgraded from `v1.0` `11,391` to the complete 18-slice `c002 v1.1` parent; `6,103` additional WDs sit in the `3σ`-relaxed `100 pc` boundary shell, documented in `data/c008_query_provenance.json`):

| Final Bucket | Count | % |
|---|---:|---:|
| `QUIET_OR_INSUFFICIENT_ZTF_WD` | **11,889** | 82.85% |
| `FALSE_POSITIVE_OID_BLEND_OR_FAINT_NOISE` (5 ZTF artifact traps + Gaia blends/halos ≤30″) | **2,405** | 16.76% |
| `CONFIRMED_ECLIPSING_OR_DEEP_DIPPER_WD` (`0` sharp `mc_fap < 0.02` eclipses; `32` 5σ deep dippers) | **32** | 0.22% |
| `CONFIRMED_ERUPTIVE_OR_IRREGULAR_WD` (`χ²ᵣ ≥ 3.0`, incl. `NSV 25966` & `5135133886317601280`) | **14** | 0.10% |
| `CONFIRMED_PERIODIC_VARIABLE_WD` (exact `GH Leo`, `BV Cet`, unaliased `MS Peg` `0.173667 d`, `2951380789991336192`, `3007183101043508608`, `3984115430179696128`) | **10** | 0.07% |

- **97.7% (`2,405 / 2,461`)** of raw non-flat alerts eliminated across **5 verified ZTF artifact traps**: single-band glitches (`790`), `<5σ` faint noise (`496`), **heteroscedastic faint-limit bias** (`292`), low-significance residuals (`259`), low-`R²`/alias residuals (`207`), Gaia PSF/wing blends (`135` ≤2.5″, `51` 2.5″–6″), **Sirius-like bright-star halo glare ≤30″** (`101`, including **`68` physical wide binaries** sharing the WD parallax!), and multi-OID zero-point offsets (`74`).
- **`v1.1` unaliased fine-grid Lomb–Scargle fix:** resolves the `2,000+ d` ZTF baseline (`samples_per_peak=10` + 4-subsample `zg/zr`/half-baseline alias duel), fixing `MS Peg` (`0.173667 d`), `3007183101043508608` (`0.173353 d`), and `3984115430179696128` (`0.186039 d`), and preserves `brightest_halo_sid` as pure integer strings (`0` scientific-notation / `.0` IDs).

![Color #8 5-Bucket Classification and Anti-Artifact Funnel](figures/fig1_100pc_wd_5bucket_breakdown.png)
![Showcase of Clean Confirmed Periodic and Eruptive 100 pc WDs](figures/fig3_confirmed_variables_showcase.png)
![Forensic Proof of Three Major ZTF DR False-Positive Traps](figures/fig4_artifact_traps_and_vsx_benchmark.png)

---

## Key Outputs & Reports

- Full report: [reports/color8_final_report.md](reports/color8_final_report.md)
- Primary catalog: `data/processed/color8_100pc_wd_master.csv` (**14,350 rows**, `5.75 MB`)
- Ultra-pure active/variable subset: `data/processed/color8_confirmed_variables_and_eclipsers.csv` (**56 rows**)
- Provenance & changelog: `data/processed/c008_query_provenance.json`, `data/processed/c008_v1_1_sample_changelog.csv`

---

## Code Guide (`src/` & `tests/`)

| File | Role |
|---|---|
| `src/wd_eclipse_math.py` | Pure math: astrometry, diurnal alias guard (`0.5, 1..8 c/d`), Rayleigh dip coherence, 2-stage BLS, per-OID alignment, `1/2 d` sidereal beat-alias agreement, baseline-floored `5σ` bright-side gating, 30″ bright-halo glare classifier, MC FAP, 5-bucket classifier. |
| `src/step1_build_sample.py` | Queries all `14,350` ZTF-visible 100 pc Gaia DR3 white dwarfs (complete 18-slice `c002 v1.1` parent). |
| `src/step2_overnight_sweep.py` | Parallel overnight SNAD ZTF DR download (`0` errors) and unclipped Rayleigh/BLS/LS sweep. |
| `src/step3_anti_artifact_vetting.py` | Per-OID re-audit, ESA Gaia DR3 `30″` neighbor/halo vetting, and Harvard VizieR AAVSO VSX cross-match. |
| `src/step4_report_and_figures.py` | Generates `fig1`–`fig4` and `reports/color8_final_report.md`. |
| `src/step5_build_zenodo_release.py` & `src/upload_to_zenodo.py` | SHA-256-verified Zenodo `v1.1` bundler & draft uploader. |

Run unit tests (14 offline tests):

```bash
pytest c008_100pc_wd_eclipse_sweep/tests -q
```

---

## Resumen en Español

Barrido completo (`v1.1`) en **ZTF DR sin recorte** (`0` errores de descarga) de las **14.350 enanas blancas cercanas (`d ≤ 100 pc`, `dec > -28°`)** de **Gaia DR3** (ampliado desde las `11.391` de `v1.0` usando el censo completo de `c002 v1.1`). Al auditar una por una las **2.461 alertas brutas**, descartamos el **97,7 % (`2.405`)** cazando **5 trampas reales de ZTF** (artefactos monobanda, ruido `<5σ`, sesgo heterocedástico cerca del límite `G ≥ 19`, saltos entre campos `OID` y deslumbramiento tipo Sirio de **68 binarias anchas físicas** con compañeras brillantes en `6″–30″`). El resultado final aísla **56 objetos limpios** (`32` candidatas de caídas profundas, `14` eruptivas/CV/fulgurantes con `χ²ᵣ ≥ 3.0`, y `10` periódicas confirmadas incluyendo `GH Leo`, `BV Cet` y el periodo corregido sin alias de `MS Peg` = `0,173667 d`).
