# Color #17 — Multi-Survey & ZTF DR Audit of High-`f(M)` Gaia DR3 `SB1`/`SB1C` Orbits (`v1.0`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))

Reproducible, unit-tested open-data vetting catalog auditing **all `7,458` ZTF-visible (`dec > -28°`) Gaia DR3 single-lined spectroscopic binaries (`I/357/tbosb1` + `tbosb1c`) with high mass function `f(M) ≥ 0.15 M☉`** to isolate dormant compact-remnant candidates (`BH / NS / massive WD`) while removing RVS orbital artifacts, hierarchical triples (**Trap #16**), luminous-giant glare traps (**LB-1 / HR 6819**), and `≤ 30″` PSF/halo blends.

## Final 5-Bucket Classification (`N = 7,458`)

| Bucket | Count | % |
|---|---:|---:|
| `DORMANT_COMPACT_REMNANT_BH_NS_WD_CANDIDATE` | **33** | 0.44% |
| `ECLIPSING_OR_LUMINOUS_HIGH_FM_BINARY` | **1,319** | 17.69% |
| `HIERARCHICAL_TRIPLE_OR_PULSATOR_SB1_MIMIC` | **118** | 1.58% |
| `SPURIOUS_SB1_ORBIT_ALIAS_OR_HALO_BLEND` | **1,631** | 21.87% |
| `LOW_ZTF_COVERAGE_OR_SATURATED_BRIGHT_SB1` | **4,357** | 58.42% |

- **Dormant compact-remnant tiers (`N = 33`, `25` absent from independent VSX; `18` strictly rule out a single MS companion with `L₂,MS/L₁ ≥ 1.25` and `M₂,min(-1σ) > 1.05 M₁`):**
  - `BLIND_DORMANT_BH_OR_NS_DETACHED`: **17**
  - `BLIND_DORMANT_MASSIVE_WD_OR_NS_MS_HOST`: **9**
  - `BLIND_ELLIPSOIDAL_COMPACT_REMNANT`: **7**
- **Luminous-giant glare veto (LB-1 / HR 6819 trap, `L₂,MS / L₁ < 0.50`):** **105** massive luminous giants/supergiants demoted from Bucket 1 to Bucket 2 (`BLIND_LUMINOUS_GIANT_CAN_HIDE_MS_COMPANION`) because a normal B/A-type main-sequence star of mass `M₂,min` would be fainter than `0.50 × L₁` and easily hidden in Gaia RVS glare.
- **Trap #16 catches (RVS/ZTF mimics & hierarchical triples):** **114** hierarchical triples (incompatible ZTF period), **12** Gaia-vs-ZTF period aliases, **4** unresolved high-`RUWE` astrometric triples, and **0** Cepheid/pulsator RV-orbit mimics.

## Blind Independent AAVSO VSX Benchmark (`CLEAN`, `G ≥ 12.6`, `n_ztf ≥ 30`)

- **Detached `EA` eclipsers excluded from dark-remnant bucket:** **18/19 (94.7%)** — sole residual is `TIC 193822785` (`1349910664971031680`), a hierarchical triple with an inner `0.967 d` shallow TESS eclipse inside a `547.9 d` outer Gaia SB1 orbit.
- **All `EA/EB/EW/E` eclipsers excluded from dark-remnant bucket:** **28/32 (87.5%)** (`16/32` directly caught as eclipsers/triples/aliases). The 3 `EB`/`EB:` entries remaining in Tier 1C (`2929565719083290240`, `2023931599435158144`, `505438245385791744`) show locked double-wave ZTF modulation (`forced_amp2 = 0.056–0.084 mag`) at `P_VSX ≈ P_Gaia`, reflecting the classic `EB` vs. `ELL` automated-survey degeneracy.
- **Cepheid/RR/DSCT pulsators excluded from dark-remnant bucket:** **1/1 (100.0%)**.

## Data Coverage & Integrity

- **Gaia DR3 orbits:** `7,458/7,458` unique exact 64-bit `source_id` strings (`I/357/tbosb1` + `tbosb1c`, `K1 ≥ 8.0`, `f(M) ≥ 0.15 M☉`).
- **Neighbors & halos (`≤ 30″` GAVO `gaia.dr3lite`):** `7,458/7,458` exact matches (`413` blends/halos, `195` physical wide companions, `min_sep = 0.272"`, `0` self-matches).
- **Astrophysical parameters:** `7,458/7,458` exact `source_id` matches from **ESA Gaia DR3 `gaiadr3.astrophysical_parameters` + Harvard VizieR `I/355/paramp`**, with distant high-S/N supergiant parallaxes (`plx > 0.02 mas`, `S/N ≥ 3`) preserved.
- **ZTF DR photometry (SNAD):** `7,458` cached files (`5,354` non-empty curves, `5,269` with `≥ 30` epochs, `5,225` bright `G < 12.6` saturated, **`0` download errors**).
- **AAVSO VSX (J2000-propagated):** `7,458/7,458` queried; `369` `VSX_GAIA_AUTO` auto-copies excluded from ground truth.

## Honest Literature Cross-Check (Web Audit; SIMBAD Unavailable)

- **Active `OSU_BHBinaries` high-resolution BH follow-up targets recovered blindly:** `527155253604491392` (`P = 149.16 d`, `f(M) = 3.13 M☉`, `M₂,min = 8.46 M☉`, `L₂,MS/L₁ = 1.41×`) and `461251282546634496` (`P = 457.30 d`, `f(M) = 1.79 M☉`, `M₂,min = 5.98 M☉`, `L₂,MS/L₁ = 0.61×`).
- **Known follow-up targets confirming high-res spectra are still mandatory even at `L₂,MS/L₁ >> 1`:** `4341334461557059328` (PEPSI/MagE follow-up classified as SB2 despite `L₂,MS/L₁ = 60.5×`), `1010268155897156864` (`TIC 21502513` / G1010, compact hierarchical triple), `1919455592216723072` (SB2 in Gaia compact-object follow-up), `3331748140308820352` (`ASASSN-V J062052.69+121507.8`, compact-object/mass-transfer follow-up), `1342147666203453312` (`TOI-2121`, TESS follow-up), and `440218930776209664` (LAMOST OBA emission-line SB1).
- **Priority unlisted spectroscopic "tap-in" candidates (zero prior web/VSX entries found):**
  - `2208323856913151360` — detached giant, `P = 84.99 d`, `f(M) = 2.34 M☉`, `M₂,min = 3.97 M☉`, `L₂,MS/L₁ = 6.26×` (`GIANT_CANONICAL_1P2`, pending extinction/`log g` confirmation).
  - `3023937527944768128` — FLAME-vetted MS-host massive-WD/NS candidate, `P = 637.03 d`, `f(M) = 0.52 M☉`, `M₁ = 0.84 M☉`, `M₂,min = 1.36 M☉`, `L₂,MS/L₁ = 4.82×`.
  - `2087564116881310720` — FLAME-vetted MS-host massive-WD/NS candidate, `P = 189.64 d`, `f(M) = 0.39 M☉`, `M₁ = 0.91 M☉`, `M₂,min = 1.21 M☉`, `L₂,MS/L₁ = 1.58×`.
  - `2197954362764248192` — ellipsoidal giant, `P = 17.51 d`, `f(M) = 1.47 M☉`, `M₂,min = 2.92 M☉`, `L₂,MS/L₁ = 2.12×` (`GIANT_CANONICAL_1P2`).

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
- Unlisted follow-up targets (`N = 25`): [`data/processed/c017_dark_remnant_tap_in_targets.csv`](data/processed/c017_dark_remnant_tap_in_targets.csv)
- Figures: [`fig1`](figures/fig1_sb1_5bucket_and_rvs_traps.png), [`fig2`](figures/fig2_mass_function_vs_m2min_and_cmd.png), [`fig3`](figures/fig3_top_dark_remnants_and_eclipsing_triples.png), [`fig4`](figures/fig4_eccentricity_period_and_vsx_benchmark.png)
- Offline unit tests (**24 tests**): `pytest -q c017_gaia_sb1_dark_companions/tests`

## Licensing

- **Data, tables, figures, and reports:** CC-BY 4.0
- **Source code and tests:** MIT License — © 2026 Luis Bustabad Alonso

## Resumen en Español

Auditoría completa de las **`7,458` binarias espectroscópicas `SB1/SB1C` de Gaia DR3** con alta función de masas (`f(M) ≥ 0.15 M☉`, `dec > -28°`) en **ZTF DR** (`7,458` archivos cacheados, `5,354` curvas no vacías, `0` errores), **Gaia DR3 `≤ 30″`** (`413` mezclas/halos, `0` auto-emparejamientos), **ESA Gaia DR3 `astrophysical_parameters` + Harvard VizieR `I/355/paramp`** (`7,458` cruces exactos) y **AAVSO VSX** (`J2000`, excluyendo `369` autocopias `VSX_GAIA_AUTO`).

- **Candidatas a remanente compacto durmiente (`BH / NS / WD masiva`):** **`33`** (**`25`** ausentes de VSX independiente; **`18`** descartan estrictamente una estrella de secuencia principal con `L₂,MS/L₁ ≥ 1.25`), tras aplicar el **veto de deslumbramiento LB-1/HR 6819** (`L₂,MS/L₁ < 0.50`, degradando **`105`** gigantes/supergigantes luminosas a Binarias Luminosas).
- **Trampa #16:** **`114`** triples jerárquicas con periodo ZTF incompatible, **`12`** alias de periodo Gaia/ZTF y **`4`** triples astrométricas con `RUWE ≥ 1.6`.
- **Benchmark ciego VSX:** **`18/19` (`94.7 %`)** eclipsantes `EA` separadas y **`28/32` (`87.5 %`)** `EA/EB/EW/E` excluidas del cubo de remanentes oscuros; **`1/1` (`100 %`)** pulsantes excluidas.
