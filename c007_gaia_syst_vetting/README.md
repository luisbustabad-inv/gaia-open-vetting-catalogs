# Color #7 — Gaia DR3 ML Symbiotic Star (`SYST`) Vetting (`v1.1`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))  
**Zenodo DOI:** Published `v1.0`: [10.5281/zenodo.25502070](https://doi.org/10.5281/zenodo.25502070) · `v1.1` ready  
**Licenses:** Code under [MIT](../LICENSE) · Data, reports & figures under **CC-BY 4.0**

---

## Overview

Independently vets **all 302** ZTF-visible (`dec > -28°`) machine-learning **Symbiotic Star (`SYST`)** candidates from **Gaia DR3** (`gaiadr3.vari_classifier_result`) using **unclipped ZTF DR** light curves (`0` download errors), **10.5-year NEOWISE-R** (`0` download errors), **AllWISE + 2MASS**, **GALEX AIS UV**, **DESI Legacy Survey**, **Akras et al. (2019)**, **Belczynski et al. (2000)**, and **AAVSO VSX**:

| Final Bucket | Count | % |
|---|---:|---:|
| `CONFIRMED_OR_STRONG_SYMBIOTIC` (`137` known + `15` unvetted outburst giants + `3` VSX LPVs w/ outbursts) | **155** | 51.3% |
| `CANDIDATE_SYMBIOTIC_NEEDS_SPEC` | **63** | 20.9% |
| `LIKELY_LPV_MIRA_OR_SR_CONTAMINANT` (`34` VSX LPVs + `21` unvetted Mira/SR pulsators) | **55** | 18.2% |
| `FALSE_POSITIVE_FLAT_BLENDED_OR_UNVETTED` | **26** | 8.6% |
| `NON_SYMBIOTIC_SHORT_PERIOD_OR_HOT` | **3** | 1.0% |

- **Ground-truth validation:** `137/137` known symbiotics preserved in `CONFIRMED_OR_STRONG_SYMBIOTIC`; `34/44` (`77.3%`) VSX `LPV/Mira` entries cleanly flagged as Mira/SR contaminants.
- **External spectroscopic validation (`v1.1`, Merc et al. 2026, MNRAS `10.1093/mnras/stag1344`):** Strong unvetted candidate **`ATO J315.3668+45.9271` (`2163480206474053376`)** was **spectroscopically confirmed as a real symbiotic star**; `PN Sa 3-119` (`4062924712807508736`, confirmed) had only `7` ZTF epochs. `v1.1` also adds `blind_no_prior_bucket`, `variability_trigger_mode`, and `uv_coverage_status` (separating GALEX AIS non-detections from outside-footprint unknowns).

![Color #7 5-Bucket Breakdown](figures/fig1_syst_5bucket_breakdown.png)
![Infrared SED Regimes and GALEX UV Excess](figures/fig2_ir_sed_and_uv_excess.png)

---

## Key Outputs & Reports

- Full report: [reports/color7_final_report.md](reports/color7_final_report.md)
- Primary catalog: `data/processed/color7_syst_master.csv` (**302 rows**) — Gaia astrometry/neighbors, Akras+19/Belczynski+00/VSX cross-matches, 2MASS/AllWISE IR SED class, GALEX UV excess, unclipped ZTF & NEOWISE-R metrics, `final_bucket`, and `sub_label`.

---

## Code Guide (`src/` & `tests/`)

| File | Role |
|---|---|
| `src/syst_vetting_math.py` | Pure math: astrometry, S/D-type IR SED classification, GALEX UV excess, unclipped ZTF outburst/Mira/short-period analysis, Nyquist-safe NEOWISE-R visit binning, 5-bucket classifier. |
| `src/step1_fetch_catalogs.py` | Fetches Gaia DR3 `SYST` (`N = 302`), neighbors, Akras+19, Belczynski+00, VSX, AllWISE, GALEX, and Legacy Survey Tractor. |
| `src/step2_phase2_vetting.py` | Downloads SNAD ZTF DR + IRSA NEOWISE-R curves (`0` errors) and classifies all 302 stars. |
| `src/step3_report_and_figures.py` | Generates `fig1`–`fig4` and `reports/color7_final_report.md`. |
| `src/step4_build_zenodo_release.py` & `src/upload_to_zenodo.py` | SHA-256-verified Zenodo release bundler & draft uploader. |

Run unit tests (10 offline tests):

```bash
pytest c007_gaia_syst_vetting/tests -q
```

---

## Resumen en Español

Audita una por una las **302 candidatas visibles desde ZTF (`dec > -28°`) a estrellas simbióticas (`SYST`)** de **Gaia DR3** combinando **ZTF DR** (sin recortar estallidos), **10,5 años de NEOWISE-R**, **AllWISE + 2MASS**, **GALEX UV**, **Akras (2019)**, **Belczynski (2000)** y **AAVSO VSX**. Separa **155** simbióticas confirmadas o con estallidos claros (incluyendo **`15` candidatas nuevas sin verificar** como `4157938533401345920`), **63** pendientes de espectroscopía, **55** probables pulsantes **Mira/SR**, **26** planas/mezcladas/insuficientes y **3** no-simbióticas.
