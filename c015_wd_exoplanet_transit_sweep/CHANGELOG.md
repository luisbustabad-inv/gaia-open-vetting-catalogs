# Changelog — Color #15 (`c015_wd_exoplanet_transit_sweep`)

**Concept DOI:** `10.5281/zenodo.25595969` · **Previous published version:** `v1.0` (`10.5281/zenodo.25595970`) · **Author:** Bustabad Alonso, Luis ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))

## `v1.1` (2026-12-26) — Trap #18 3,000-Trial Adaptive Null Test, Lunar-Wing Hardening & Rotator Reconciliation

### English (Errata & Upgrades)
Addresses all findings from the independent external audit of `v1.0`:

1. **Trap #18 exact geometric permutation null test (`200 → 3,000` adaptive trials):** Added `compute_longp_permutation_fap` (zero-flat-core rule matching `c015`: `y < max(0.08, 0.25 * dep)`). Tested all **`966`** flat-core-clean `1.025–30 d` transit triggers (median `p_chance = 0.893`), refining all **`59`** borderline triggers (`p_200 ≤ 0.15`) to **`3,000`** trials. Demoted **`181`** chance alignments (`p_chance > 0.05`) to `BLIND_FP_CHANCE_DIP_ALIGNMENT` (leaving **`6`** surviving candidate transits, incl. `2287917327548728192` at `102/3000 = 0.0340` and borderline `907833117166674304` at `150/3000 = 0.0500`).
7. **Transition log & `c008` provenance flag:** Bundled `data/processed/c015_v1_0_to_v1_1_transitions.csv` and flagged `passes_c008_v1_0_strict_adql` (`87` query-sensitive `c008` triggers, `0` clean).
2. **Retired overstated labels:** Removed `Gold` and `Silver` transit labels (`top_strong_transits` / `top_candidate_transits` replace `gold` / `silver` keys) and renamed `CONFIRMED_LONGP_ROTATOR_OR_REFLECTION` → `CANDIDATE_LONGP_ROTATOR_OR_REFLECTION`.
3. **Stronger rotator vetting (`LONO log₁₀FAP ≤ -15.0`):** Demoted **`5`** weak detections (`-15 < LONO ≤ -6`, including `4491309836152379264`, `3082984910130769536`, `3143418840898448640`, `4500606653642440448`, `6622651485224618112`) to `BLIND_FP_WEAK_LS_LONO`.
4. **Widened lunar-beat sidebands (`±0.0065 c/d`, both `+` and `-`):** Re-checked the `0.92–0.96 c/d` window (`146/357` raw dual-band LS detections at `P = 1.0726 d`, **Trap #14**). Surviving clean objects inside `0.92–0.96 c/d`: **`0`** transits (down from `13` in `v1.0`) and **`2`** rotators (`381335822504421376` at `0.95423 c/d`, `LONO = -230.7`; `3656469211440196736` at `0.94245 c/d`, `LONO = -25.7`).
5. **Reconciliation with Colors #8–#9 (`c008`/`c009`):** Recorded `c89_final_reason` directly from `c008`/`c009`. All `21` prior `v1.0` rotators previously flagged `FALSE_POSITIVE_OID_BLEND_OR_FAINT_NOISE` in `c008`/`c009` (including known `ROT/WD` `SDSS J000555.90-100213.5`) failed there because `oid_ls_period_d` lacked diurnal alias masking — NOT because of blends or bright-star halos.
6. **Self-contained release links:** Replaced relative `../` links in release documentation with direct GitHub URLs.

| Bucket | `v1.0` | `v1.1` | Δ |
|---|---:|---:|---:|
| `STRONG_LONGP_TRANSIT_OR_ECLIPSER` | 12 | **0** | −12 |
| `CANDIDATE_LONGP_TRANSIT_OR_DIPPER` | 176 | **6** | −170 |
| `CANDIDATE_LONGP_ROTATOR_OR_REFLECTION` *(was `CONFIRMED_...`)* | 30 | **24** | −6 |
| `FALSE_POSITIVE_ALIAS_SUBHARMONIC_OR_BLEND` | 6,440 | **6,628** | +188 |
| `QUIET_NO_LONGP_DETECTION` | 41,829 | **41,829** | 0 |

### Español (Fe de erratas y mejoras)
Corrige todos los puntos detectados en la auditoría externa independiente sobre la versión `v1.0`:

1. **Test nulo geométrico exacto — Trampa #18 (`200 → 3.000` sorteos adaptativos):** Añadido `compute_longp_permutation_fap` respetando la regla de núcleo plano de `c015`. Evaluado sobre las **`966`** candidatas limpias de núcleo plano (mediana `p_chance = 0.893`, refinando **`59`** fronterizas a `3.000` sorteos): **`181`** alineaciones casuales (`p_chance > 0.05`) pasan a `BLIND_FP_CHANCE_DIP_ALIGNMENT`, sobreviviendo **`6`** candidatas (`907833117166674304` en el borde exacto `150/3000 = 0.0500`).
7. **Trazabilidad y bandera `c008`:** Se incluye `data/processed/c015_v1_0_to_v1_1_transitions.csv` y `passes_c008_v1_0_strict_adql` (`87` disparadores sensibles, `0` limpias).
2. **Etiquetas más honestas:** Se retiran `Gold` / `Silver` y se renombra `CONFIRMED_LONGP_ROTATOR_OR_REFLECTION` → `CANDIDATE_LONGP_ROTATOR_OR_REFLECTION`.
3. **Filtro más estricto en rotadoras (`LONO log₁₀FAP ≤ -15.0`):** **`5`** detecciones débiles degradadas a `BLIND_FP_WEAK_LS_LONO`.
4. **Bandas laterales lunares ampliadas (`±0.0065 c/d`, `+` y `−`):** En `0.92–0.96 c/d` sobreviven **`0`** tránsitos (antes `13`) y **`2`** rotadoras limpias alejadas del pico lunar `0.9323 c/d`.
5. **Conciliación con `c008`/`c009`:** Se añade `c89_final_reason`; las `21` rotadoras que `c008`/`c009` marcaron como `FALSE_POSITIVE_OID_BLEND_OR_FAINT_NOISE` (incluida la conocida `ROT/WD` `SDSS J000555.90-100213.5`) fallaron allí porque `oid_ls_period_d` no enmascaraba alias diurnos, no por mezcla ni halo.
6. **Enlaces autocontenidos:** Los enlaces `../` del paquete Zenodo se reemplazan por URLs absolutas a GitHub.

## `v1.0` (2026-12-24)
- Initial release (`10.5281/zenodo.25595970`): 3-engine homoscedastic `1.025–30.0 d` search across all `48,487` cached `0–200 pc` Gaia DR3 white dwarfs (`6.05 h`, `0` errors).
