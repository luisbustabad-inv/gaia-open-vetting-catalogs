# Color #22: All-Sky Multi-Survey Audit of All 1,360 Gaia DR4 Gravitational Microlensing Candidates (`v1.0`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))  
**Source catalog:** `gaiadr4.vari_microlensing` (`N = 1,360` unique 64-bit `source_id`s; `631` ZTF-visible at `dec > -28.0°`, `1,360` all-sky NEOWISE-R)  
**License:** MIT (code & offline tests) · CC-BY 4.0 (catalogs, reports, & figures)

> **CSV Reading Note:** Always load `color22_dr4_microlensing_master.csv` with `dtype={"source_id": str}` and `keep_default_na=False, na_values=["", "null", "NULL", "nan", "NaN"]` to preserve 19-digit Gaia IDs (Trap #11) and legitimate AAVSO VSX `"NA"` Classical Nova tags (Trap #13).

---

## 1. Headline 5-Bucket Breakdown (`N = 1,360`)

| Final Bucket | Count | Share |
|---|---:|---:|
| `CLEAN_ASTROMETRIC_OR_LONG_TE_DARK_LENS_CANDIDATE` | **103** | 7.6% |
| `CLEAN_STANDARD_PHOTOMETRIC_MICROLENSING_CANDIDATE` | **302** | 22.2% |
| `CROWDED_BLEND_OR_AMBIGUOUS_FIT_NEEDING_FOLLOWUP` | **722** | 53.1% |
| `REPEATING_ERUPTIVE_CV_YSO_AGN_OR_LPV_IMPOSTOR` | **20** | 1.5% |
| `DEGENERATE_FIT_PINNED_BOUNDARY_OR_SCANANGLE_ARTIFACT` | **213** | 15.7% |

**Honest Optical / IR Vetting Coverage Split:**
- `ZTF_AND_NEOWISE`: **`50`**
- `ZTF_ONLY`: **`57`**
- `NEOWISE_ONLY`: **`48`**
- `GAIA_ONLY_NO_CLEAN_OPT_IR`: **`1205`**

![5-bucket and Trap #22 breakdown](figures/fig1_dr4_microlens_5bucket_and_trap22.png)

---

## 2. Trap #22: Hidden Pathologies Inside `gaiadr4.vari_microlensing`

| Trap #22 Pathology | Count | Impact / Recipe |
|---|---:|---|
| Mixed epoch offset (`paczynski2_t0_parallax − paczynski0_tmax`) | **`5197.50 d`** | Convert `tmax` with `+2455197.5` and `t0_parallax` with `+2450000.0` |
| Orphan absent from `gaiadr4.gaia_source` (`in_gaia_source = False`) | **`1 / 1,360`** | Rescue via `gaiadr4.all_source_astrometry` + `all_source_photometry` (`1821196872314044032`) |
| Pinned / 1-ULP parallax `π_E` (`err = 0.0` or IEEE-754 `< 10⁻⁶` when `π_E > 0`) | **`960 / 1150`** | Never compute `M_lens` on zero/1-ULP boundary solutions! |
| Unphysical negative Einstein radius (`θ_E < 0`) | **`298`** | Reject from astrometric dark-lens samples |
| Naive `θ_E ≥ 3σ` vetoed by high `χ²/dof > 3`, bad `ϖ_s`, scan-angle, or blend | **`318 / 380`** | Only **`62`** pass clean astrometric vetting |
| Joint valid isolated lens mass `M_lens = θ_E / (8.14415 π_E)` | **`8`** | Strictly requires BOTH valid Level-2 `π_E` AND valid Level-3 `θ_E` |
| Pinned `u0`/`t_E` (`err = 0` or `< 10⁻⁶`), unphysical `t_E`, `χ² > 15` (incl. binary-lens caustics like `Gaia16aye`), `|u0| > 1.5`, or Holl+23 scan-angle/IPD artifact (`red_χ² ≤ 25`) | **`213`** | Routed to Bucket 5 (`DEGENERATE_FIT_PINNED_BOUNDARY_OR_SCANANGLE_ARTIFACT`) |

- **DR3 → DR4 Retention Audit (`gaiadr3.vari_microlensing` = `363`):** `240` exact `source_id` matches, `246` sky matches (`≤ 0.5″`), **`1114`** brand-new DR4 candidates.

![Galactic sky map and astrometric theta_E audit](figures/fig2_astrometric_theta_e_and_sky_map.png)

---

## 3. Non-Circular Blind Benchmarks & Survey Coverage

*Evaluated with `blind_class` (zero VSX or Cambridge GSA labels used!)*:
- **Independent VSX Microlenses (`OGLE/MOA/KMT`):** **`0 / 0`** blind clean (`0` clean or crowded-blend B3; `0` flagged as impostors).
- **Cambridge GSA Confirmed Microlenses:** **`10 / 24`** blind clean (`20` incl. B3; `0` flagged as impostors).
- **Independent VSX Contaminant Rejection:** **`0 / 6`** caught blindly.
- **Cambridge GSA Contaminant Rejection:** **`0 / 0`** caught blindly.
- **Survey Coverage & Integrity:** `9/9` Gaia DR4 companion tables OK; `min(nearest_nbr_arcsec) = 0.3955"` (`0` self-matches); ZTF clean vettable = `107` (`18` peaks confirmed, `13` repeating outbursts, `0` variable baselines, `0` periodic baselines); NEOWISE IR-vetted = `262` (`3` W1-saturated guarded, `1116` crowded `≤ 6″` guarded, `3` IR impostors); GSA matched = `153` (`0` multi-episode); download errors = `{'neowise_errors': 0, 'ztf_errors': 0, 'vsx_errors': 0, 'allwise_errors': 0}`.
- **Prior series overlaps (`c001`–`c021`):** **`0`** (`1360` brand-new unique stars added!).

---

## 4. Top 15 Dark-Lens / Valid-`θ_E` / Long-`t_E` Candidates (`Bucket 1`)

| `source_id` | Sub-class | Coverage | `t_E` (d) | `u₀` | `θ_E` (mas) | `π_E` | `M_lens` (M☉) | External ID |
|---|---|---|---:|---:|---:|---:|---:|---|
| `4061275548455342080` | `JOINT_MASS_ASTROMETRIC_DARK_LENS_CANDIDATE` | `ZTF_AND_NEOWISE` | 152.4 | 0.821 | 1.72 | 0.167 | 1.27 | — |
| `5860179620698137600` | `JOINT_MASS_ASTROMETRIC_DARK_LENS_CANDIDATE` | `NEOWISE_ONLY` | 109.5 | 0.011 | 0.52 | 0.069 | 0.92 | Gaia19bld |
| `2929944672635931264` | `JOINT_MASS_ASTROMETRIC_DARK_LENS_CANDIDATE` | `ZTF_ONLY` | 83.8 | 0.538 | 2.37 | 0.364 | 0.80 | Gaia18cov |
| `5877538053093722368` | `JOINT_MASS_ASTROMETRIC_DARK_LENS_CANDIDATE` | `GAIA_ONLY_NO_CLEAN_OPT_IR` | 81.5 | 0.839 | 1.82 | 0.849 | 0.26 | — |
| `5836049669868173568` | `JOINT_MASS_ASTROMETRIC_DARK_LENS_CANDIDATE` | `GAIA_ONLY_NO_CLEAN_OPT_IR` | 84.2 | 0.685 | 1.01 | 0.718 | 0.17 | — |
| `5304738163418696192` | `JOINT_MASS_ASTROMETRIC_DARK_LENS_CANDIDATE` | `GAIA_ONLY_NO_CLEAN_OPT_IR` | 92.5 | 0.157 | 0.78 | 1.780 | 0.05 | Gaia18dep |
| `2078420406388651520` | `LONG_TE_GE100D_HEAVY_LENS_CANDIDATE` | `GAIA_ONLY_NO_CLEAN_OPT_IR` | 1122.1 | 0.016 | 7.60 | 0.540 | — | Gaia19duw |
| `5957816455046521472` | `LONG_TE_GE100D_HEAVY_LENS_CANDIDATE` | `GAIA_ONLY_NO_CLEAN_OPT_IR` | 742.9 | 0.020 | 2.56 | 1.289 | — | — |
| `4060931336940814848` | `LONG_TE_GE100D_HEAVY_LENS_CANDIDATE` | `GAIA_ONLY_NO_CLEAN_OPT_IR` | 719.5 | 0.126 | 6.03 | 0.045 | — | — |
| `4063503163420014976` | `LONG_TE_GE100D_HEAVY_LENS_CANDIDATE` | `GAIA_ONLY_NO_CLEAN_OPT_IR` | 563.8 | 0.031 | 0.06 | 0.776 | — | Gaia17ail |
| `4055637222800442496` | `LONG_TE_GE100D_HEAVY_LENS_CANDIDATE` | `GAIA_ONLY_NO_CLEAN_OPT_IR` | 544.8 | 0.014 | -4.63 | 9.939 | — | — |
| `5995134605563805056` | `LONG_TE_GE100D_HEAVY_LENS_CANDIDATE` | `GAIA_ONLY_NO_CLEAN_OPT_IR` | 476.4 | 0.058 | 6.50 | 0.026 | — | Gaia18cbf |
| `6061372587630941952` | `LONG_TE_GE100D_HEAVY_LENS_CANDIDATE` | `GAIA_ONLY_NO_CLEAN_OPT_IR` | 398.5 | 0.060 | 5.20 | 0.200 | — | — |
| `4651390761991393536` | `LONG_TE_GE100D_HEAVY_LENS_CANDIDATE` | `GAIA_ONLY_NO_CLEAN_OPT_IR` | 286.6 | 0.037 | 1.20 | 0.839 | — | Gaia19eie |
| `4254940846504352640` | `LONG_TE_GE100D_HEAVY_LENS_CANDIDATE` | `GAIA_ONLY_NO_CLEAN_OPT_IR` | 282.4 | 0.134 | 0.41 | 0.117 | — | — |

![Clean microlensing peaks vs repeating impostors](figures/fig3_clean_microlens_vs_repeating_impostors.png)

![Timescale vs impact parameter landscape](figures/fig4_timescale_te_vs_magnification_and_mass.png)

---

## 5. Resumen en Español

Esta auditoría **Color #22** revisa el **100 %** de los **`1.360` candidatos a microlente gravitatoria** de **Gaia DR4** (`gaiadr4.vari_microlensing`: `631` visibles en ZTF DR a `dec > -28°` y `1.360` en NEOWISE-R) descubriendo y cuantificando la **Trampa #22**:

- **5 buckets (`N = 1.360`):** **`103`** candidatas a lente oscura / `θ_E` válida / `t_E ≥ 100 d` (Bucket 1), **`302`** microlentes fotométricas limpias (Bucket 2), **`722`** mezclas densas o ajustes ambiguos (Bucket 3), **`20`** impostores repetitivos CV/YSO/AGN/LPV (Bucket 4) y **`213`** ajustes degenerados / clavados en frontera / artefactos de barrido (Bucket 5).
- **Trampa #22 cuantificada:** desplazamiento mixto de época de **`5197.50 d`** entre `paczynski2_t0_parallax` y `paczynski0_tmax`; **`1/1.360`** fuente huérfana ausente en `gaiadr4.gaia_source` (`1821196872314044032`, rescatada desde `all_source_astrometry`/`all_source_photometry`); **`960/1150`** paralajes `π_E` clavadas con error `0,0` o `1-ULP` IEEE-754 (`< 10⁻⁶`); **`298`** radios `θ_E < 0`; **`318/380`** falsos `θ_E ≥ 3σ` vetados por `χ²/dof > 3`, paralaje negativa de la fuente o barrido; quedando **`62`** `θ_E` limpias y **`8`** masas físicas conjuntas `M_lens` (incluyendo la recuperación ciega de la microlente astrométrica `Gaia19bld`). Nota: `POOR_PHOT_CHI2_GT_15` incluye cáusticas de lentes binarias (p. ej. `Gaia16aye`) no modeladas por el ajuste simple de DR4.
- **Retención DR3 → DR4:** `246/363` eventos de DR3 retenidos (`1114` nuevos en DR4).
- **Solapamientos con `c001`–`c021`:** **`0`** (`1360` estrellas nuevas únicas).
