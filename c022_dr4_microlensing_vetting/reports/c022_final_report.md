# Color #22: All-Sky Multi-Survey Audit of All 1,360 Gaia DR4 Gravitational Microlensing Candidates (`v1.0`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))  
**Source catalog:** `gaiadr4.vari_microlensing` (`N = 1,360` unique 64-bit `source_id`s; `631` ZTF-visible at `dec > -28.0°`, `1,360` all-sky NEOWISE-R)  
**External archives:** NASA GSFC HEASARC TAP `aavsovsx` (`≤ 2.5″`, J2000, `"NA"`-safe) & IRSA TAP `allwise_p3as_psd` (`≤ 3.0″`, epoch `2010.5`) — replacing VizieR cones that returned silent HTTP-200 DB errors during the CDS/Harvard outage  
**License:** MIT (code & offline tests) · CC-BY 4.0 (catalogs, reports, & figures)

> **CSV Reading Note:** Always load `color22_dr4_microlensing_master.csv` with `dtype={"source_id": str, "matched_dr3_ml_sid": str}` and `keep_default_na=False, na_values=["", "null", "NULL", "nan", "NaN"]` to preserve 19-digit Gaia IDs (Trap #11) and legitimate AAVSO VSX `"NA"` Classical Nova tags (Trap #13).

---

## 1. Headline 5-Bucket Breakdown (`N = 1,360`)

| Final Bucket | Count | Share |
|---|---:|---:|
| `CLEAN_ASTROMETRIC_OR_LONG_TE_DARK_LENS_CANDIDATE` | **100** | 7.4% |
| `CLEAN_STANDARD_PHOTOMETRIC_MICROLENSING_CANDIDATE` | **292** | 21.5% |
| `CROWDED_BLEND_OR_AMBIGUOUS_FIT_NEEDING_FOLLOWUP` | **719** | 52.9% |
| `REPEATING_ERUPTIVE_CV_YSO_AGN_OR_LPV_IMPOSTOR` | **36** | 2.6% |
| `DEGENERATE_FIT_PINNED_BOUNDARY_OR_SCANANGLE_ARTIFACT` | **213** | 15.7% |

**Honest Optical / IR Vetting Coverage Split:**
- `ZTF_AND_NEOWISE`: **`50`**
- `ZTF_ONLY`: **`57`**
- `NEOWISE_ONLY`: **`48`**
- `GAIA_ONLY_NO_CLEAN_OPT_IR`: **`1205`**

*Note on IR coverage:* `262` stars have `≥ 6` unsaturated NEOWISE-R visits (`98` uncrowded with `ir_clean_coverage = True` and `164` crowded within `≤ 6″`).

![5-bucket and Trap #22 breakdown](../figures/fig1_dr4_microlens_5bucket_and_trap22.png)

---

## 2. Trap #22: Hidden Pathologies Inside `gaiadr4.vari_microlensing`

| Trap #22 Pathology | Count | Impact / Recipe |
|---|---:|---|
| Mixed epoch offset (`paczynski2_t0_parallax − paczynski0_tmax`) | **`5197.50 d`** | Convert `tmax` with `+2455197.5` and `t0_parallax` with `+2450000.0` |
| Orphan absent from `gaiadr4.gaia_source` (`in_gaia_source = False`) | **`1 / 1,360`** | Rescue via `gaiadr4.all_source_astrometry` + `all_source_photometry` (`1821196872314044032`) |
| Pinned / 1-ULP parallax `π_E` (`π_E > 0`, `err = 0.0` or `< 10⁻⁶`) | **`960 / 1150`** (`819` exact `0.0` + `141` `< 10⁻⁶` 1-ULP) | Never compute `M_lens` on zero/1-ULP boundary solutions! |
| Unphysical negative Einstein radius (`θ_E < 0`) | **`298`** | Reject from astrometric dark-lens samples |
| Naive `θ_E ≥ 3σ` vetoed by high `χ²/dof > 3`, bad `ϖ_s`, scan-angle, or `≤ 2.5″` blend (`SEVERE_2ARC_BLEND`) | **`318 / 380`** | Only **`62`** pass clean astrometric vetting (`astrom_theta_e_diagnostic` populates every row) |
| Joint valid isolated lens mass `M_lens = θ_E / (8.14415 π_E)` | **`8`** | Strictly requires BOTH valid Level-2 `π_E` AND valid Level-3 `θ_E` (6 in B1 + 2 in B3; see `c022_direct_gould_masses.csv`) |
| Pinned `u0`/`t_E` (`err = 0` or `< 10⁻⁶`), unphysical `t_E`, `χ² > 15` (incl. binary-lens caustics like `Gaia16aye` & boundary `ULENS-0804`), `|u0| > 1.5`, or Holl+23 scan-angle/IPD artifact (`red_χ² ≤ 25`) | **`213`** | Routed to Bucket 5 (`DEGENERATE_FIT_PINNED_BOUNDARY_OR_SCANANGLE_ARTIFACT`) |
| Close DR3 neighbor (`≤ 2.5″`) missing `G` magnitude (`close_neighbor_missing_g`) | **`8`** | Flagged explicitly (incl. `GaiaDR4-ULENS-0081` & `GaiaDR4-ULENS-0550` at `0.99″`) because halo-blend test lacks neighbor `G` |

- **DR3 → DR4 Retention Audit (`gaiadr3.vari_microlensing` = `363`):** `240` exact `source_id` matches, `246` sky matches (`≤ 0.5″`; `6` reassigned `source_id`s stored in `matched_dr3_ml_sid`), **`1114`** DR4 entries without a counterpart within `0.5″` in `gaiadr3.vari_microlensing` (note: the Gaia DR4 paper counts `482` events uncataloged across all external microlensing surveys).

![Galactic sky map and astrometric theta_E audit](../figures/fig2_astrometric_theta_e_and_sky_map.png)

---

## 3. Non-Circular Blind Benchmarks & Survey Coverage

*Evaluated with `blind_class` (zero VSX or Cambridge GSA labels used!)*:
- **Independent VSX Microlenses (`OGLE/MOA/KMT`):** **`0 / 3`** blind clean (`3` clean or crowded-blend B3; `0` flagged as impostors).
- **Cambridge GSA ULENS Labels:** **`10 / 24`** blind clean (`20` incl. B3; `0` flagged as impostors).
- **Independent VSX Eruptive/LPV/AGN Contaminant Rejection:** **`0 / 20`** caught blindly (`5` smooth periodic variable sources tracked separately because a variable star can be microlensed).
- **Cambridge GSA Contaminant Rejection:** **`0 / 0`** caught blindly.
- **Survey Coverage & Integrity:** `12/12` Gaia DR4 companion tables OK (incl. `nss_acceleration_astro` = `1` [`GaiaDR4-ULENS-0059` positive astrometric control], `vari_short_timescale` = `9`, `nss_two_body_orbit` = `1`); `min(nearest_nbr_arcsec) = 0.3955"` (`0` self-matches); AllWISE matched = `311/1,360`; VSX provenance = `{'NOT_IN_VSX': 1132, 'VSX_GAIA_DR_AUTO': 128, 'VSX_GAIA_ALERT': 69, 'VSX_INDEPENDENT': 31}`; ZTF clean vettable = `107` (`18` peaks confirmed, `13` repeating-night triggers, `3` multi-episode `≥ 2` with `35 d` clustering, `0` variable baselines, `0` periodic baselines); NEOWISE IR-vetted = `262` (`98` uncrowded, `164` crowded `≤ 6″`, `3` W1-saturated guarded, `3` IR impostors); GSA matched = `153` (`0` multi-episode); download errors = `{'neowise_errors': 0, 'ztf_errors': 0, 'vsx_errors': 0, 'allwise_errors': 0}`.
- **Astrophysical Rule Refinement (Uncertain `:` Tags & Variable Sources):** Single-alert Gaia VSX tags carrying `:` (e.g., `GaiaDR4-ULENS-0263` = `Gaia19dae`, `UV:`) are tagged `VSX_UNCERTAIN_GAIA_ALERT_TAG` and NOT demoted to Bucket 4 unless corroborated by ZTF/NEOWISE/GSA; smooth periodic background variables (e.g., `GaiaDR4-ULENS-0323` = `OGLE-BLG-ELL-010538`, `ELL` `P = 73.034 d`) are tagged `VSX_PERIODIC_VARIABLE_SOURCE` and routed to Bucket 3 follow-up rather than Bucket 4 impostors.
- **ZTF Near-Simultaneous Color Pairing (`≤ 12 h`):** `ztf_in_event_paired_color_diff_12h` pairs each in-event `zg` observation with its nearest `zr` point within `12 h` (e.g., `GaiaDR4-ULENS-0815` / `Gaia18cov` drops from `0.382 mag` unpaired to **`0.042 mag`** across `6` pairs).
- **Prior series overlaps (`c001`–`c021`, incl. `c012` & `c015` and `≤ 2.0″` DR3 neighbors):** **`0`** (`1360` unmatched IDs across searched tracked CSVs).

---

## 4. Top 15 Priority Dark-Lens / Valid-`θ_E` Candidates (`Bucket 1`)

*Ordered by `DIRECT_MASS_AND_THETA_E` → `VALID_THETA_E_NO_DIRECT_MASS` (by `θ_E/σ`) → `LONG_TE_ONLY_REVIEW`. This spotlights **`GaiaDR4-ULENS-0826` (Izanamisia, `13.1σ`)**, **`GaiaDR4-ULENS-0059`** (`nss_acceleration_astro` positive control), and **`GaiaDR4-ULENS-0521` (Anubysia, `11.3σ`)** directly inside the Top 15.*

| `gaia_dr4_ulens_id` | `source_id` | Entry Mode | Coverage | `t_E` (d) | `u₀` | `θ_E` (mas) | `θ_E/σ` | `π_E` | `M_lens` (M☉) | Literature / External ID |
|---|---|---|---|---:|---:|---:|---:|---:|---:|---|
| `GaiaDR4-ULENS-0088` | `4061275548455342080` | `DIRECT_MASS_AND_THETA_E` | `ZTF_AND_NEOWISE` | 152.4 | 0.821 | 1.72 | 9.1 | 0.167 | 1.27 | — |
| `GaiaDR4-ULENS-0018` | `5860179620698137600` | `DIRECT_MASS_AND_THETA_E` | `NEOWISE_ONLY` | 109.5 | 0.011 | 0.52 | 8.5 | 0.069 | 0.92 | Gaia19bld |
| `GaiaDR4-ULENS-0815` | `2929944672635931264` | `DIRECT_MASS_AND_THETA_E` | `ZTF_ONLY` | 83.8 | 0.538 | 2.37 | 5.4 | 0.364 | 0.80 | Gaia18cov |
| `GaiaDR4-ULENS-0619` | `5877538053093722368` | `DIRECT_MASS_AND_THETA_E` | `GAIA_ONLY_NO_CLEAN_OPT_IR` | 81.5 | 0.839 | 1.82 | 4.6 | 0.849 | 0.26 | — |
| `GaiaDR4-ULENS-0413` | `5836049669868173568` | `DIRECT_MASS_AND_THETA_E` | `GAIA_ONLY_NO_CLEAN_OPT_IR` | 84.2 | 0.685 | 1.01 | 4.3 | 0.718 | 0.17 | — |
| `GaiaDR4-ULENS-0110` | `5304738163418696192` | `DIRECT_MASS_AND_THETA_E` | `GAIA_ONLY_NO_CLEAN_OPT_IR` | 92.5 | 0.157 | 0.78 | 4.8 | 1.780 | 0.05 | Gaia18dep |
| `GaiaDR4-ULENS-0059` | `5842035376687579904` | `VALID_THETA_E_NO_DIRECT_MASS` | `NEOWISE_ONLY` | 26.5 | 0.221 | 2.89 | 29.3 | 0.559 | — | — |
| `GaiaDR4-ULENS-0826` | `4511290951726598656` | `VALID_THETA_E_NO_DIRECT_MASS` | `NEOWISE_ONLY` | 92.6 | 0.659 | 4.71 | 13.1 | 0.095 | — | Izanamisia / Gaia DR3 4511290951726598656 |
| `GaiaDR4-ULENS-0521` | `5254312773454650880` | `VALID_THETA_E_NO_DIRECT_MASS` | `GAIA_ONLY_NO_CLEAN_OPT_IR` | 86.3 | 0.630 | 3.09 | 11.3 | 0.210 | — | Anubysia / Gaia DR3 5254312773454650880 |
| `GaiaDR4-ULENS-0046` | `4047445345791704576` | `VALID_THETA_E_NO_DIRECT_MASS` | `NEOWISE_ONLY` | 36.3 | 0.881 | 1.07 | 10.9 | 0.578 | — | — |
| `GaiaDR4-ULENS-0015` | `4101936454863286528` | `VALID_THETA_E_NO_DIRECT_MASS` | `ZTF_AND_NEOWISE` | 62.1 | 0.156 | 1.03 | 9.9 | 0.372 | — | — |
| `GaiaDR4-ULENS-0056` | `5892248423489188352` | `VALID_THETA_E_NO_DIRECT_MASS` | `NEOWISE_ONLY` | 54.6 | 0.075 | 0.79 | 9.2 | 0.238 | — | Gaia18bmt |
| `GaiaDR4-ULENS-0772` | `5864320239699873280` | `VALID_THETA_E_NO_DIRECT_MASS` | `GAIA_ONLY_NO_CLEAN_OPT_IR` | 86.6 | 0.210 | 2.61 | 6.6 | 0.803 | — | — |
| `GaiaDR4-ULENS-0089` | `4037665327298357120` | `VALID_THETA_E_NO_DIRECT_MASS` | `GAIA_ONLY_NO_CLEAN_OPT_IR` | 135.8 | 0.218 | 0.70 | 5.4 | 0.178 | — | — |
| `GaiaDR4-ULENS-0216` | `4254983555662524288` | `VALID_THETA_E_NO_DIRECT_MASS` | `GAIA_ONLY_NO_CLEAN_OPT_IR` | 58.5 | 0.191 | 1.76 | 5.4 | 0.008 | — | — |

### 4b. Companion Tables & Review Cautions
- **[`data/processed/c022_direct_gould_masses.csv`](../data/processed/c022_direct_gould_masses.csv) (`8` rows):** All isolated Gould (2000) direct-mass solutions across Buckets 1 & 3 (including `GaiaDR4-ULENS-0091` = `ASASSN-16oe` and `GaiaDR4-ULENS-0051`). Propagates diagonal `(π_E,N, π_E,E)` errors only; note `GaiaDR4-ULENS-0110` (`Gaia18dep`) is flagged `SINGLE_TRANSIT_SENSITIVE_FIT_CAUTION`.
- **[`data/processed/c022_literature_companion_candidates.csv`](../data/processed/c022_literature_companion_candidates.csv) (`28` rows):** Cross-reference of all **28 Gaia DR4 Table B.1** remnant candidates (`4/28` in Bucket 1) and all **8 Kaczmarek+26** (`arXiv:2612.06217`) Gold/Silver/Bronze candidates (`3/8` in Bucket 1: *Izanamisia* `0826`, *Anubysia* `0521`, *Arawnisia* `0263`), explaining the 5 outside Bucket 1 (*Acherysia* `0648` B2, *Velysia* `0323` B3, *Nyxia* `0356` B3, *Asphodelysia* `0555` B3, *Erebysia* `0559` B3) and boundary `0804` (`χ² > 15`).
- **Long-`t_E`-only review cautions (`long_only_review = True`):** `GaiaDR4-ULENS-1246` (`θ_E < 0`, `χ²_3 = 34.5`), `GaiaDR4-ULENS-1280` (unstable L2 evolution), and `GaiaDR4-ULENS-0765` (`t_E = 1122 d`, linear-acceleration alternative) are explicitly tagged in `priority_caution_flags`.

![Clean microlensing peaks vs repeating impostors](../figures/fig3_clean_microlens_vs_repeating_impostors.png)

![Timescale vs impact parameter landscape](../figures/fig4_timescale_te_vs_magnification_and_mass.png)

---

## 5. Resumen en Español

Esta auditoría **Color #22** revisa el **100 %** de los **`1.360` candidatos a microlente gravitatoria** de **Gaia DR4** (`gaiadr4.vari_microlensing`: `631` visibles en ZTF DR a `dec > -28°` y `1.360` en NEOWISE-R), usando **HEASARC TAP `aavsovsx`** (`≤ 2,5″`, seguro frente a `"NA"`) e **IRSA TAP `allwise_p3as_psd`** (`≤ 3,0″`, época `2010.5`) para evitar los errores silenciosos HTTP-200 de VizieR:

- **5 buckets (`N = 1.360`):** **`100`** candidatas a lente oscura / `θ_E` válida / `t_E ≥ 100 d` (Bucket 1), **`292`** microlentes fotométricas limpias (Bucket 2), **`719`** mezclas densas o ajustes ambiguos (Bucket 3), **`36`** impostores repetitivos CV/YSO/AGN/LPV (Bucket 4) y **`213`** ajustes degenerados / clavados en frontera / artefactos de barrido (Bucket 5).
- **Trampa #22 cuantificada:** desplazamiento mixto de época de **`5197.50 d`**; **`1/1.360`** fuente huérfana ausente en `gaiadr4.gaia_source` (`1821196872314044032`, rescatada desde `all_source_*`); **`960/1150`** paralajes `π_E` clavadas (`819` exactas `0,0` + `141` `< 10⁻⁶` `1-ULP`); **`298`** radios `θ_E < 0`; **`318/380`** falsos `θ_E ≥ 3σ` vetados (`SEVERE_2ARC_BLEND` usa corte `≤ 2,5″`), quedando **`62`** `θ_E` limpias y **`8`** masas físicas conjuntas `M_lens` (incluyendo `Gaia19bld`). Destacan en el Top 15 **`GaiaDR4-ULENS-0826` (*Izanamisia*, `13,1σ`)**, **`GaiaDR4-ULENS-0059`** (control positivo `nss_acceleration_astro`) y **`GaiaDR4-ULENS-0521` (*Anubysia*, `11,3σ`)**.
- **Regla astrofísica refinada:** las etiquetas inciertas con `:` en una única alerta de Gaia (p. ej. *Arawnisia* `0263` = `Gaia19dae`, `UV:`) no se degradan a impostores, y las variables periódicas suaves de fondo (p. ej. *Velysia* `0323` = `OGLE-BLG-ELL-010538`, `ELL`) se conservan en Bucket 3 como fuentes variables potencialmente amplificadas por microlente.
- **Retención DR3 → DR4:** `240` coincidencias exactas de ID, `246` por posición `≤ 0,5″` (`6` IDs reasignados) y **`1114`** entradas DR4 sin contrapartida a `0,5″` en `gaiadr3.vari_microlensing` (el artículo de Gaia DR4 cuenta `482` nuevas respecto a todos los sondeos).
- **Solapamientos con `c001`–`c021` (incl. `c012` y `c015` y vecinos DR3 `≤ 2,0″`):** **`0`** (`1360` IDs sin coincidencia en los ficheros revisados).
