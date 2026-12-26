# Color #6 — Nearby (`d ≤ 500 pc`) Gaia DR3 ML Cataclysmic Variable Candidates (`v1.1`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))  
**Zenodo DOI:** Published `v1.0`: [10.5281/zenodo.25495738](https://doi.org/10.5281/zenodo.25495738) · `v1.1` ready  
**Licenses:** Code under [MIT](../LICENSE) · Data, reports & figures under **CC-BY 4.0**

---

## Overview

Audits **all 437** nearby (`d ≤ 500 pc`, `dec > -28°`, `G ≥ 13.0`, `parallax/error ≥ 5`) **Gaia DR3** machine-learning **Cataclysmic Variable (`CV`)** candidates (`gaiadr3.vari_classifier_result`) using **unclipped dual-band ZTF DR** light curves (bright dwarf-nova outbursts strictly preserved), **Ritter & Kolb**, **AAVSO VSX**, **GALEX AIS UV**, and **DESI Legacy Survey DR10-South + DR9-North Tractor**:

| Final Bucket | Count | % |
|---|---:|---:|
| `CONFIRMED_CV_ERUPTIVE_OR_STATE_CHANGER` | **292** | 66.8% |
| `CANDIDATE_CV_VALLEY_VARIABLE` | **87** | 19.9% |
| `NON_CV_MS_EB_ROTATOR_OR_FLARE` | **2** | 0.5% |
| `FALSE_POSITIVE_FLAT_BLENDED_OR_EXTENDED` | **28** | 6.4% |
| `INSUFFICIENT_ZTF_DATA` | **28** | 6.4% |

- **Ground-truth recovery (`ZTF ≥ 30`):** **`264/300` (88.0%)** strict recovery (`CONFIRMED_CV`); **`299/300` (99.7%)** broad recovery including `CANDIDATE_CV_VALLEY_VARIABLE`. `v1.1` adds `cv_entry_route` separating the 3 confirmation pathways and `vsx_conflict_note` flagging all 7 non-CV VSX entries (explicitly marking detached `EA/WD` eclipsers `580790014913812608` and `623895200049917184`).
- **The `in_qso_candidates` mimic trap:** **`192/437`** nearby candidates — including **`162/300` confirmed known CVs** and **`0/28` flat false positives** — carry Gaia's automatic quasar flag because blue accretion disks mimic QSO colors. Never filter nearby CVs out using that flag alone.
- **Honest note on the 7 VSX “non-CV” entries (`ZTF ≥ 30`):** `0/7` rejected as MS/flat because all 7 sit deep in the CV valley (`ΔM_G = +1.8` to `+7.2 mag`): **2 `EA/WD` pre-CV binaries** and **5 deep-valley variables** warranting spectroscopic/VSX review.
- **17 newly confirmed unvetted CVs**, including ultra-short-period eclipsing CV `1726297924930902400` (`P = 0.079742 d = 1.914 h`).

![Color #6 5-Bucket Breakdown](figures/fig1_cv_5bucket_breakdown.png)
![Gaia CMD and GALEX UV Excess](figures/fig2_gaia_cmd_and_uv_excess.png)

---

## Key Outputs & Reports

- Full report: [reports/color6_final_report.md](reports/color6_final_report.md)
- Primary catalog: `data/processed/color6_cv_master.csv` (**437 rows**, 118 cols) — Gaia astrometry, `in_qso_candidates` flag, Ritter & Kolb / VSX / GALEX / LS cross-matches, unclipped ZTF outburst/state-change/BLS metrics, `final_bucket`, and `sub_label`.

---

## Code Guide (`src/` & `tests/`)

| File | Role |
|---|---|
| `src/cv_vetting_math.py` | Pure math: MS ridge `ΔM_G`, GALEX UV excess, unclipped dwarf-nova outburst/state-change/short-period-EB detection, 5-bucket logic. |
| `src/step1_fetch_catalogs.py` | Fetches Gaia DR3 CVs, Ritter & Kolb, AAVSO VSX, GALEX AIS UV, and LS DR10-S/DR9-N Tractor. |
| `src/step2_ztf_vetting.py` | Fetches ZTF DR light curves via the SNAD ZTF mirror (0 errors) and classifies all 437 sources. |
| `src/step3_report_and_figures.py` | Generates `fig1`–`fig4` and `reports/color6_final_report.md`. |
| `src/step4_build_zenodo_release.py` & `src/upload_to_zenodo.py` | SHA-256-verified Zenodo release bundler & draft uploader. |

Run unit tests (13 offline tests):

```bash
pytest c006_gaia_cv_vetting/tests -q
```

---

## Resumen en Español

Audita una por una las **437 candidatas cercanas (`d ≤ 500 pc`) a variables cataclísmicas (`CV`)** de **Gaia DR3** con **ZTF DR** (sin recortar estallidos): **292 (66.8%)** confirmadas en ZTF, **87 (19.9%)** candidatas variables en el valle CV, **2** en la secuencia principal, **28** falsos positivos planos/extendidos y **28** con pocos datos en ZTF. Recupera el **99.7% (`299/300`)** de las CVs conocidas y demuestra por qué la bandera `in_qso_candidates` marca por error a la mayoría de las CVs azules reales.
