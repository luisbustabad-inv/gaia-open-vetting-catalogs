# Color #1 — Gaia DR3 H-R Diagram Valley Eclipsers (`v1.1`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))  
**Zenodo DOI:** [10.5281/zenodo.25329698](https://doi.org/10.5281/zenodo.25329698) (`v1.1`, concept `10.5281/zenodo.25327086` — **Published**)  
**Licenses:** Code under [MIT](../LICENSE) · Data, reports & figures under **CC-BY 4.0**

---

## Overview

Isolates **312 photometrically and astrometrically clean stars** sitting inside the empirical empty valley between the Main Sequence and the White Dwarf cooling sequence in **Gaia DR3** (`d ≤ 250 pc`, `parallax/error ≥ 15`, `dec > -28°`, `|b| > 20°`, `BP-RP ∈ [0.225, 1.575]`). Using unclipped dual-band **ZTF DR** light curves (`catflags == 0`), **mid-exposure `BJD_TDB`** timing, and zero-baseline consistency-interval period refinement, this catalog confirms **6 deep-valley eclipsing binaries** and validates the pipeline against 5 known VSX controls.

![Valley Candidates in Gaia DR3 CMD](figures/02_valley_candidates_cmd.png)
![Optical Vetting of the 6 Confirmed Deep-Valley Eclipsers](figures/03_eclipsers_optical_vetting.png)

---

## Key Outputs & Reports

- Full Phase 1 & Phase 2 reports: [reports/phase1_report.md](reports/phase1_report.md) · [reports/phase2_report.md](reports/phase2_report.md) · [reports/audit_report.md](reports/audit_report.md)
- Primary catalogs in `data/processed/`:
  - `valley_gold_crossmatched.csv` (**312 rows**, 124 cols) — J2000-propagated Gaia DR3, `M_G`, `σ_M_G`, `C*`, `v_tan`, and cross-matches with AAVSO VSX, Gentile Fusillo et al. (2021), Culpan et al. (2022), and Ritter & Kolb.
  - `phase3_vetted_eclipsers.csv` (**6 rows**, 73 cols) — refined `period_bjd_tdb`, `sigma_period_d`, `period_ci_min_d`/`max_d`, `t0_bjd_tdb`, band-by-band eclipse depths, neighbor checks, and `isolated_clean`.
  - `phase2_positive_controls.csv` — validation benchmark against known VSX eclipsers in the same sample.

---

## Code Guide (`src/` & `tests/`)

| File | Role |
|---|---|
| `src/gaia_math.py` | Pure deterministic Gaia math: Riello `C*`/`σ_C*`, `M_G` & error propagation, J2000 propagation, `v_tan`. |
| `src/ztf_analysis.py` | Unclipped ZTF alignment, diurnal alias flagging, LS/BLS period search, `BJD_TDB` conversion, zero-baseline period refinement. |
| `src/step1_reference_cmd.py` – `step4_report_and_plots.py` | Phase 1: empirical 50/100 pc boundaries, ADQL valley query, cross-matches, Phase 1 plots & report. |
| `src/step5_ztf_controls_and_download.py` – `step10_vetting_and_cutouts.py` | Phase 2: ZTF controls/download, parallel LS+BLS search, novelty audit, period refinement, Phase 2 report & optical vetting. |
| `src/audit_part_a.py` | Independent offline audit: ZTF timing convention, consistency intervals, cadence-preserving Monte Carlo FAP. |
| `src/step11_build_release_package.py` & `src/upload_to_zenodo.py` | Zenodo release builder & API draft uploader (requires `ZENODO_TOKEN`). |

Run unit tests (12 offline tests):

```bash
pytest color1_hr_valley_eclipsers/tests -q
```

---

## Resumen en Español

Aísla **312 estrellas limpias** en el hueco empírico entre la secuencia principal y la rama de enanas blancas en **Gaia DR3** (`d ≤ 250 pc`), y confirma **6 binarias eclipsantes profundas** con curvas reales de **ZTF DR** sin recortar y efemérides precisas en `BJD_TDB` (publicado en Zenodo como `v1.1`).
