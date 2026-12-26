# Changelog — Color #16 (`c016_hotsd_compact_binaries`)

**Concept DOI:** `10.5281/zenodo.25600140` · **Previous published version:** `v1.0` (`10.5281/zenodo.25600141`) · **Author:** Bustabad Alonso, Luis ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))

## `v1.1` (2026-12-25) — Period Accuracy, Companion Reconciliation & Honest Labeling

### English (Errata & Upgrades)
Addresses all 9 findings from the independent external audit of `v1.0`:

1. **Binary period accuracy (`36/53 = 67.9%` → `42/49 = 85.7%` exact `1×` VSX match; mismatches cut from `17` → `7`):**
   - Added `resolve_orbital_diurnal_alias` (`±1, ±2 c/d` solar/sidereal LS + 2-harmonic R² check; cumulative `9` aliases resolved, rescuing `KPD 2215+5037` to `0.30783 d` and `GALEX J07489` to `0.23030 d`).
   - Added `test_double_period_ellipsoidal_or_eb` across `P_ls ≤ 3.0 d` (cumulative `24` asymmetric `ELL/EB` periods doubled, rescuing `HZ 22` to `0.57371 d`, `PM 1-23` to `1.26278 d`, `BPS CS 22893-38` to `4.234 d`).
   - Added `resolve_bls_submultiple_period` (`P/k`, `k = 2..12`; cumulative `9` BLS multiples collapsed) and allowed `orb_ok_snap` against validated orbital LS, fixing `LAMOST J0724` (`12× → 0.09982 d`), `J282.4644-13.6762` (`2× → 0.19795 d`), and `PG 1039-118` (`2× → 0.10751 d`).
   - Added `is_core_diurnal_or_lunar_alias` solely for ironclad (`LONO ≤ -50`, `amp ≥ 0.025`, dual-band) orbital detections to prevent `13/4 = 3.25` from discarding genuine `KPD 2215+5037` (`3.2485 c/d`).
2. **Physical `P ≤ 1.0 d` cap on pure reflection binaries:** Removed the `orb_lono ≤ -12` bypass, reducing unphysical `P > 1.0 d` reflection binaries from **`12` → `0`**.
3. **Culpan+22 `sdB+WD` spectroscopic reconciliation:** Added `spec_companion_class="CULPAN_SDB_WD"`, `spec_reconciled=True`, and `companion_note="SPEC_SDB_WD_OVERRIDE"` across **`5`** Bucket 2 systems (`KPD 2215+5037`, `PG 1528+104`, `KIC 7335517`, `HZ 22`, `EC 13185-2111`), assigning `M2 = 0.55 M☉` (never `sdB+dM` / `0.12 M☉`).
4. **GW merger metrics restricted to `ULTRACOMPACT_SDB_WD` & Roche-filling separation:** `tau_gw_myr`, `lisa_fgw_mhz`, and `merges_within_hubble` are now computed exclusively for pure ellipsoidal `sdB+WD` candidates (**`0`** `HW_VIR_ECLIPSER_OR_REFLECTION_BINARY` rows carry `merges_within_hubble=True`, down from `51`). **`4` detached candidates merge within `< 13.8 Gyr`** (`3` unlisted), while `ZTF J213056.71+442046.5` is labeled `gw_evolution_regime = MASS_TRANSFER_ROCHE_FILLING` (`tau_gw_myr = NaN`, `tau_gw_detached_hyp_myr = 12.4 Myr`, `merges_within_hubble = False`), with explicit `m1_assumed_msun` / `m2_assumed_msun` columns.
9. **Trap #21 (`HMJD_UTC → BJD_TDB`) & transition log:** Switched SNAD mid-exposure timestamp conversion to `hmjd_utc_to_bjd_tdb` (`28` offline tests) and bundled `data/processed/c016_v1_0_to_v1_1_transitions.csv`.
5. **BLS-only planetary nebula & sparse `P ≥ 1.0 d` vetoes:** Cleanly routed all `5` BLS-only PN central stars (`NGC 6720`, `NGC 7354`, `M2-52`, `J320`, `PM1-295`) and sparse `SDSS J1602` (`8.63 d`, `4` nights) to `CONTAMINANT`.
6. **Pure ellipsoidal `A₂ ≥ 1.25 A₁` gate & `SDSS J1031` caveat:** Moved `SDSS J103104.58-021315.9` (`A₁ ≈ A₂ ≈ 0.061`, `LONO = -14.7`, Culpan `sdB` with no published `sdB+WD` confirmation) to `BLIND_COMPACT_BINARY_AMBIGUOUS_A1A2`.
7. **Honest Bucket 3 & `[120, 1650] s` p-mode range:** Renamed `CONFIRMED_SDBV_PULSATOR_OR_SLOW_ROTATOR` → `SDBV_PULSATOR_OR_PERIODIC_ROTATOR`, split `BLIND_SDBV_GMODE_CAND` vs `BLIND_ROTATOR_OR_COMPOSITE_COMPANION`, routed cool `sdA/SX Phe` mimic `FBS 1148+444` to `CONTAMINANT` (`BLIND_SDA_SXPHE_MIMIC`), blanked **`4,883`** unvalidated/edge-noise `puls_period_s` values (`0` remaining in `[1700, 1800] s`), and documented **`HS 0702+6043`** (`457.28 s` secondary mode vs `363 s` dominant literature mode).
8. **Self-contained release links:** Replaced broken `../SURVEY_TRAPS_GUIDE.md` with the absolute GitHub URL.

| Bucket | `v1.0` | `v1.1` | Δ |
|---|---:|---:|---:|
| `ULTRACOMPACT_SDB_WD_ELLIPSOIDAL_OR_ECLIPSER` | 6 | **5** | −1 |
| `HW_VIR_ECLIPSER_OR_REFLECTION_BINARY` | 112 | **92** | −20 |
| `SDBV_PULSATOR_OR_PERIODIC_ROTATOR` *(was `CONFIRMED_...`)* | 62 | **69** | +7 |
| `CONTAMINANT_CV_OUTBURSTER_ALIAS_OR_BLEND` | 1,014 | **1,029** | +15 |
| `QUIET_OR_LOW_ZTF_HOT_SUBDWARF` | 4,032 | **4,031** | −1 |

### Español (Fe de erratas y mejoras)
Corrige los 9 hallazgos de la auditoría externa independiente sobre `v1.0`:

1. **Exactitud de periodos binarios (`36/53 = 67.9%` → `42/49 = 85.7%` coincidencia exacta `1×` con VSX; errores bajados de `17` → `7`):** resolución de alias diurnos `±1/±2 c/d`, doblado `2P` hasta `3.0 d`, colapso de submúltiplos `P/k` de BLS y ajuste contra `orb_period_d` (`KPD 2215+5037`, `HZ 22`, `LAMOST J0724`, `J282.4644-13.6762`, `PG 1039-118`, todos en `1×` exacto).
2. **Tope físico `P ≤ 1.0 d` en reflexión:** de `12` → **`0`** binarias de reflexión no físicas con `P > 1 d`.
3. **Conciliación `sdB+WD` de Culpan+22:** las `5` de Bucket 2 quedan marcadas como `CULPAN_SDB_WD` (`M2 = 0.55 M☉`, nunca `sdB+dM`).
4. **Fusión GW (`merges_within_hubble`, `tau_GW`, `f_GW`) y transferencia de masa:** restringida exclusivamente a `ULTRACOMPACT_SDB_WD` (**`0`** filas `HW Vir`/reflexión marcadas, antes `51`). Quedan **`4` candidatas separadas `< 13.8 Gyr`** (`3` no listadas), mientras `ZTF J213056.71+442046.5` se etiqueta como `MASS_TRANSFER_ROCHE_FILLING` (`tau_gw_myr = NaN`, `tau_gw_detached_hyp_myr = 12.4 Myr`, `merges_within_hubble = False`), con `m1_assumed_msun` / `m2_assumed_msun`.
9. **Trampa #21 (`HMJD_UTC → BJD_TDB`) y registro de cambios:** conversión exacta de SNAD con `hmjd_utc_to_bjd_tdb` (`28` tests offline) y `data/processed/c016_v1_0_to_v1_1_transitions.csv` incluido en el paquete.
5. **Veto a nebulosas planetarias solo-BLS y BLS dispersos `P ≥ 1 d`:** `NGC 6720`, `NGC 7354`, `M2-52`, `J320`, `PM1-295` y `SDSS J1602` enviadas a `CONTAMINANT`.
6. **Criterio elipsoidal puro `A₂ ≥ 1.25 A₁`:** `SDSS J1031` pasa a `BLIND_COMPACT_BINARY_AMBIGUOUS_A1A2` (retirada la mención sin confirmar de `sdB+WD`).
7. **Cubo 3 honesto y banda p-mode `[120, 1650] s`:** `FBS 1148+444` movida a `CONTAMINANT`, `4,883` periodos de ruido/borde limpiados (`0` en `[1700, 1800] s`), y nota explícita en `HS 0702+6043` (`457.28 s` frente al modo dominante `363 s`).
8. **Enlaces autocontenidos:** sustituido `../SURVEY_TRAPS_GUIDE.md` por URL absoluta a GitHub.

## `v1.0` (2026-12-24)
- Initial release (`10.5281/zenodo.25600141`): 3-engine audit of all `5,226` ZTF-visible Culpan+2022 hot subdwarfs.
