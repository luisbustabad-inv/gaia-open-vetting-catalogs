# Color #9 — Unclipped ZTF DR Eclipse & Variability Sweep of 42,231 Gaia DR3 White Dwarfs (`100–200 pc`, `v1.1`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))  
**Zenodo DOI:** [10.5281/zenodo.25522086](https://doi.org/10.5281/zenodo.25522086) (`v1.0` published · `v1.1` ready for `--new-version`)  
**Licenses:** Code under [MIT](../LICENSE) · Data, reports & figures under **CC-BY 4.0**

---

## Overview

Extends Color #8 (`0–100 pc`, `14,350` WDs in `v1.1`) into the strictly disjoint **`100 < d ≤ 200 pc`** shell (`+7×` cosmic volume): **42,231 ZTF-visible Gaia DR3 white dwarfs** (`5.0 ≤ parallax < 10.0` mas, `dec > -28°`, `13.0 ≤ G ≤ 20.5`; verified slice-by-slice against exact `COUNT(*)`), with **`0` SNAD ZTF DR download errors** (**combined `0–200 pc` series: `56,581` WDs**):

| Final Bucket | Count | % |
|---|---:|---:|
| `QUIET_OR_INSUFFICIENT_ZTF_WD` (`3,190` `<40` ZTF ep. + `29,421` quiet) | **32,611** | 77.22% |
| `FALSE_POSITIVE_OID_BLEND_OR_FAINT_NOISE` (**98.6%** of `9,620` raw alerts rejected via 6 ZTF traps) | **9,488** | 22.47% |
| `CONFIRMED_ECLIPSING_OR_DEEP_DIPPER_WD` (`IY UMa`, `NZ Boo`, `V0745 Hya`, `PT Per`, `1656577205419191808`, etc.) | **89** | 0.21% |
| `CONFIRMED_ERUPTIVE_OR_IRREGULAR_WD` (`χ²ₜᵣᵢₘ ≥ 3.0`: `EF Eri`, `SW UMa`, `VY Aqr`, `FL Psc`, `3819282286235442688`, etc.) | **38** | 0.09% |
| `CONFIRMED_PERIODIC_VARIABLE_WD` (`3` new VSX WD periods + `2` uncatalogued incl. `P = 59.2 min`) | **5** | 0.01% |

- **New 6th ZTF Trap Caught (`SINGLE_FRAME_GLINT_OR_ASTEROID`):** Trimmed reduced chi-squared (`χ²ₜᵣᵢₘ`, dropping the 2 largest outlier residuals) eliminated **187** single-frame bright cosmic-ray/satellite/asteroid glints (e.g., `3414633145035091072`: `χ²ᵣ = 98.6 → χ²ₜᵣᵢₘ = 1.94`).
- **Sirius-like Wide-Binary Halo Glare (`6″–30″`):** **231** alerts eliminated (**152 physical wide binaries** sharing the WD parallax; **220** total across `0–200 pc` w/ Color #8 `v1.1`!), and the sole raw `ECLIPSE_STRONG` candidate (`4124193765612826112`) was caught as a `2.10″` equal-brightness Gaia DR3 blend!
- **100 of 132** confirmed clean active/variable WDs are **absent from AAVSO VSX**!

![Color #9 5-Bucket Classification and 6-Trap Funnel](figures/fig1_200pc_wd_5bucket_breakdown.png)
![Showcase of Recovered VSX CVs and Uncatalogued Discoveries](figures/fig3_confirmed_discoveries_showcase.png)
![Forensic Proof of Key ZTF DR False-Positive Traps](figures/fig4_six_artifact_traps_forensics.png)

---

## Key Outputs & Reports

- Full report: [reports/color9_final_report.md](reports/color9_final_report.md)
- Ultra-pure confirmed catalog (Git-tracked): `data/processed/color9_confirmed_variables_and_eclipsers.csv` (**132 rows**)
- Compact raw-alert summary (Git-tracked): `data/processed/color9_nonquiet_alerts_summary.csv` (**9,620 rows**, `1.85 MB`)
- Full **42,231-row** master table (`20.8 MB`): archived inside the Zenodo `v1.1` ZIP (excluded from Git via `.gitignore`).

---

## Code Guide (`src/` & `tests/`)

| File | Role |
|---|---|
| `src/wd200_math.py` | Pure math: all 5 Color #8 anti-artifact protections + `compute_trimmed_chi2_red` (`n_trim=2`) glint filter + low-amplitude dual-band periodic rescue + 5-bucket classifier. |
| `src/step1_build_sample.py` | Fetches all `42,231` Gaia DR3 WDs (`100–200 pc`) in cached declination slices with exact `COUNT(*)` verification. |
| `src/step2_overnight_sweep.py` | Resumable overnight SNAD ZTF DR sweep (`0` errors, `6h 49m`) + automatic `30″` Gaia halo & AAVSO VSX Phase 2B. |
| `src/step3_phase3_refinement.py` | Trimmed-`χ²` glint rejection, low-amplitude periodic rescue, incremental cross-match, and Color #8-consistent table build. |
| `src/step4_report_and_figures.py` | Generates `fig1`–`fig4` and `reports/color9_final_report.md`. |
| `src/step5_build_zenodo_release.py` & `src/upload_to_zenodo.py` | SHA-256-verified Zenodo `v1.1` bundler & draft uploader. |

Run unit tests (11 offline tests):

```bash
pytest c009_100_200pc_wd_eclipse_sweep/tests -q
```

---

## Resumen en Español

Amplía Color #8 (`0–100 pc`, `14.350` enanas blancas en `v1.1`) al cascarón disjunto **`100–200 pc`** (**`42.231` enanas blancas**, **`56.581`** combinadas hasta `200 pc`, **`0` errores de descarga** en ZTF DR). Elimina el **98,6% (`9.488 / 9.620`)** de las alertas brutas mediante **6 trampas reales de ZTF** (incorporando el `χ²ₜᵣᵢₘ` contra **187** destellos de 1 solo fotograma/asteroides y cazando **152** binarias anchas físicas tipo Sirio; **`220`** en `0–200 pc`). Aísla **132** objetos ultra-limpios (**`100` ausentes en AAVSO VSX**): **`89`** dippers/cataclísmicas eclipsantes (`IY UMa`, `NZ Boo`, `V0745 Hya`, `PT Per`, `1656577205419191808`), **`38`** eruptivas multi-noche (`EF Eri`, `SW UMa`, `VY Aqr`, `FL Psc`, `3819282286235442688`) y **`5`** periódicas limpias (`3` periodos nuevos para entradas VSX + `2` sin catalogar).
