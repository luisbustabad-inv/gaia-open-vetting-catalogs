# Color #17 — Multi-Survey & ZTF DR Audit of High-`f(M)` Gaia DR3 `SB1`/`SB1C` Orbits (`v1.1`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))

Reproducible, unit-tested open-data vetting catalog auditing **all `7,458` ZTF-visible (`dec > -28°`) Gaia DR3 single-lined spectroscopic binaries (`I/357/tbosb1` + `tbosb1c`) with high mass function `f(M) ≥ 0.15 M☉`** to isolate dormant compact-remnant candidates (`BH / NS / massive WD`) while removing RVS orbital artifacts, hierarchical triples (**Trap #16**), luminous-giant glare traps (**LB-1 / HR 6819**), and `≤ 30″` PSF/halo blends.

## Final 5-Bucket Classification (`N = 7,458`)

| Bucket | Count | % |
|---|---:|---:|
| `DORMANT_COMPACT_REMNANT_BH_NS_WD_CANDIDATE` | **13** | 0.17% |
| `ECLIPSING_OR_LUMINOUS_HIGH_FM_BINARY` | **1,341** | 17.98% |
| `HIERARCHICAL_TRIPLE_OR_PULSATOR_SB1_MIMIC` | **117** | 1.57% |
| `SPURIOUS_SB1_ORBIT_ALIAS_OR_HALO_BLEND` | **1,624** | 21.78% |
| `LOW_ZTF_COVERAGE_OR_SATURATED_BRIGHT_SB1` | **4,363** | 58.50% |

- **Dormant compact-remnant tiers (`N = 13`, `10` absent from independent VSX; `8` FLAME-verified; `7` strictly rule out a *single* MS companion at Gaia RVS `860 nm` with `F₂,MS/F₁(860 nm) ≥ 1.0` and `M₂,min(-1σ) > 1.05 M₁`, vs. `13` bolometric):**
  - `BLIND_DORMANT_BH_OR_NS_DETACHED`: **1** (`4341334461557059328`, no FLAME; note SB2 in PEPSI/MagE follow-up)
  - `BLIND_DORMANT_MASSIVE_WD_OR_NS_MS_HOST`: **6** (all FLAME-verified, all `F₂/F₁_860nm ≥ 1.16`)
  - `BLIND_ELLIPSOIDAL_COMPACT_REMNANT`: **2** (both FLAME-verified: `2929565719083290240`, `440218930776209664`)
  - `BLIND_DORMANT_BH_OR_NS_NO_FLAME_UNCONSTRAINED`: **4** (`BC_G`-corrected, lacking FLAME `L₁`/`M₁`/`Teff`: `3331748140308820352`, `2208323856913151360`, `505438245385791744`, `2197954362764248192`)
- **Luminous-giant glare veto at Gaia RVS `860 nm` (LB-1 / HR 6819 trap, `F₂,MS / F₁(860 nm) < 0.50`):** **121** massive luminous giants/supergiants demoted from Bucket 1 to Bucket 2 (`BLIND_LUMINOUS_GIANT_CAN_HIDE_MS_COMPANION`) using Planck blackbody surface-brightness ratios at `860 nm` (including `461251282546634496`: `L₂/L₁_bol = 0.61 → F₂/F₁_860nm = 0.091`, and `527155253604491392`: `1.41 → 0.466`).
- **Hierarchical inner-binary caveat:** Ruling out a *single* MS companion of mass `M₂,min` does **not** rule out an unresolved inner `MS+MS` binary (two `M₂/2` stars are `~8×` fainter than one `M₂` star for the same total mass), which remains especially relevant for long-period giant hosts (`P = 17–995 d`).
- **Trap #16 catches (RVS/ZTF mimics & hierarchical triples):** **113** hierarchical triples (incompatible ZTF period), **12** Gaia-vs-ZTF period aliases, **4** unresolved high-`RUWE` astrometric triples, and **0** Cepheid/pulsator RV-orbit mimics.

## Blind Independent AAVSO VSX Benchmark (`CLEAN`, `G ≥ 12.6`, `n_ztf ≥ 30`)

- **Detached `EA` eclipsers excluded from dark-remnant bucket:** **19/19 (100.0%)** (including `TIC 193822785` / `1349910664971031680` demoted by the RVS `860 nm` glare veto).
- **All `EA/EB/EW/E` eclipsers excluded from dark-remnant bucket:** **30/32 (93.8%)** (`16/32` directly caught as eclipsers/triples/aliases). The 2 `EB`/`EB:` entries remaining in Bucket 1 (`2929565719083290240`, `505438245385791744`) show locked double-wave ZTF modulation at `P_VSX ≈ P_Gaia`, reflecting the classic `EB` vs. `ELL` automated-survey degeneracy.
- **Cepheid/RR/DSCT pulsators excluded from dark-remnant bucket:** **1/1 (100.0%)**.

## Data Coverage & Integrity

- **Gaia DR3 orbits:** `7,458/7,458` unique exact 64-bit `source_id` strings (`I/357/tbosb1` + `tbosb1c`, `K1 ≥ 8.0`, `f(M) ≥ 0.15 M☉`).
- **Neighbors & halos (`≤ 30″` GAVO `gaia.dr3lite`):** `7,458/7,458` exact matches (`413` blends/halos, `195` physical wide companions, `min_sep = 0.272"`, `0` self-matches).
- **Astrophysical parameters:** `7,458/7,458` exact `source_id` matches from **ESA Gaia DR3 `gaiadr3.astrophysical_parameters` + Harvard VizieR `I/355/paramp`**, with distant high-S/N supergiant parallaxes (`plx > 0.02 mas`, `S/N ≥ 3`) preserved.
- **ZTF DR photometry (SNAD):** `7,458` cached files (`5,354` non-empty curves, `5,269` with `≥ 30` epochs, `5,225` bright `G < 12.6` saturated, **`0` download errors**).
- **AAVSO VSX (J2000-propagated):** `7,458/7,458` queried; `369` `VSX_GAIA_AUTO` auto-copies excluded from ground truth.

## Honest Literature Cross-Check (Web Audit; SIMBAD Unavailable)

- **Active `OSU_BHBinaries` targets audited under RVS `860 nm` vs. bolometric:** `461251282546634496` (`L₂/L₁_bol = 0.61 → F₂/F₁_860nm = 0.091`) and `527155253604491392` (`1.41 → 0.466`) are properly demoted to `BLIND_LUMINOUS_GIANT_CAN_HIDE_MS_COMPANION` (a hot B/A companion hides far better at `860 nm` behind a cool supergiant, though both remain valuable RV follow-up targets).
- **Known follow-up targets confirming high-res spectra are still mandatory even at `F₂/F₁_860nm ≥ 1`:** `4341334461557059328` (PEPSI/MagE follow-up classified as SB2 despite `F₂/F₁_860nm = 23.98`, no FLAME, `RUWE = 5.58`), `1919455592216723072` (SB2 in Gaia compact-object follow-up, `1.16`), `1342147666203453312` (`TOI-2121`, `1.60`), and `440218930776209664` (`LAMOST J030719.47+523014.2`, `Be*` emission-line OBA SB1, `1.21`).
- **`v1.1` additions (complete 13-row table & Trap #21 timing):** [`data/processed/c017_all_13_remnant_candidates.csv`](data/processed/c017_all_13_remnant_candidates.csv) bundles all 13 Bucket-1 candidates (incl. the 3 `VSX_INDEPENDENT` entries `2929565719083290240`, `505438245385791744`, `3331748140308820352`, plus `1957170078000152064` with `F₂/F₁_860 = 5.98`, `RUWE = 1.43`) with explicit `rvs860_contrast_status`, `is_indep_vsx_flagged`, and `lit_spec_note`. All `t0_min_bjd_tdb` epochs convert SNAD mid-exposure **`HMJD_UTC`** directly to `BJD_TDB` (`ztf_time_origin = 'SNAD_HMJD_UTC_MID'`, Trap #21).
- **FLAME-verified unlisted MS-host massive-WD/NS candidates (zero prior web/VSX entries found):**
  - `3023937527944768128` — `P = 637.03 d`, `f(M) = 0.52 M☉`, `M₁ = 0.84 M☉`, `M₂,min = 1.36 M☉`, `F₂/F₁_860nm = 3.88` (`L₂/L₁_bol = 4.82`).
  - `2087564116881310720` — `P = 189.64 d`, `f(M) = 0.39 M☉`, `M₁ = 0.91 M☉`, `M₂,min = 1.21 M☉`, `F₂/F₁_860nm = 1.35` (`L₂/L₁_bol = 1.58`).
- **No-FLAME `BC_G`-approximated unconstrained giants (`BLIND_DORMANT_BH_OR_NS_NO_FLAME_UNCONSTRAINED`, pending extinction/`log g`/spectra):**
  - `3331748140308820352` (`ASASSN-V J062052.69+121507.8`, `L₁ = 74.5 L☉`, `F₂/F₁_860nm = 0.71`), `2208323856913151360` (`P = 84.99 d`, `L₁ = 34.7 L☉`, `F₂/F₁_860nm = 0.79`), `505438245385791744` (`EB:`), and `2197954362764248192` (`P = 17.51 d`, `F₂/F₁_860nm = 0.58`).

## Important Note When Reading CSV Files in Python/pandas

Always read Gaia DR3 `source_id` as `str` and disable default pandas NA parsing so classification labels like `"NA"` are preserved intact:

```python
import pandas as pd

df = pd.read_csv(
    "data/processed/color17_sb1_master.csv",
    dtype={"source_id": str, "vsx_name": str, "vsx_type": str, "vsx_provenance": str},
    keep_default_na=False,
    na_values=["", "null", "NULL", "nan", "NaN"],
)
```

## Key Files & Reproducibility

- Final report: [`reports/c017_final_report.md`](reports/c017_final_report.md)
- Master catalog (`N = 7,458`): [`data/processed/color17_sb1_master.csv`](data/processed/color17_sb1_master.csv)
- All Bucket-1 candidates (`N = 13`): [`data/processed/c017_all_13_remnant_candidates.csv`](data/processed/c017_all_13_remnant_candidates.csv)
- Unlisted follow-up targets (`N = 10`): [`data/processed/c017_dark_remnant_tap_in_targets.csv`](data/processed/c017_dark_remnant_tap_in_targets.csv)
- Figures: [`fig1`](figures/fig1_sb1_5bucket_and_rvs_traps.png), [`fig2`](figures/fig2_mass_function_vs_m2min_and_cmd.png), [`fig3`](figures/fig3_top_dark_remnants_and_eclipsing_triples.png), [`fig4`](figures/fig4_eccentricity_period_and_vsx_benchmark.png)
- Offline unit tests (**26 tests**): `pytest -q c017_gaia_sb1_dark_companions/tests`

## Licensing

- **Data, tables, figures, and reports:** CC-BY 4.0
- **Source code and tests:** MIT License — © 2026 Luis Bustabad Alonso

## Resumen en Español

Auditoría completa de las **`7,458` binarias espectroscópicas `SB1/SB1C` de Gaia DR3** con alta función de masas (`f(M) ≥ 0.15 M☉`, `dec > -28°`) en **ZTF DR** (`7,458` archivos cacheados, `5,354` curvas no vacías, `0` errores), **Gaia DR3 `≤ 30″`** (`413` mezclas/halos, `0` auto-emparejamientos), **ESA Gaia DR3 `astrophysical_parameters` + Harvard VizieR `I/355/paramp`** (`7,458` cruces exactos) y **AAVSO VSX** (`J2000`, excluyendo `369` autocopias `VSX_GAIA_AUTO`).

- **Candidatas a remanente compacto durmiente (`BH / NS / WD masiva`):** **`13`** (**`10`** ausentes de VSX independiente; **`8`** verificadas con FLAME; **`7`** descartan estrictamente una *única* estrella de secuencia principal en la banda **RVS `860 nm`** con `F₂,MS/F₁(860 nm) ≥ 1.0`, frente a `13` bolométricas), tras aplicar el **veto de deslumbramiento LB-1/HR 6819 a `860 nm`** (`F₂,MS/F₁ < 0.50`, degradando **`121`** gigantes/supergigantes luminosas a Binarias Luminosas). Aviso: descartar una MS *simple* no descarta una triple con binaria interna `MS+MS`.
- **Trampa #16:** **`113`** triples jerárquicas con periodo ZTF incompatible, **`12`** alias de periodo Gaia/ZTF y **`4`** triples astrométricas con `RUWE ≥ 1.6`.
- **Benchmark ciego VSX:** **`19/19` (`100.0 %`)** eclipsantes `EA` separadas y **`30/32` (`93.8 %`)** `EA/EB/EW/E` excluidas del cubo de remanentes oscuros; **`1/1` (`100 %`)** pulsantes excluidas.
