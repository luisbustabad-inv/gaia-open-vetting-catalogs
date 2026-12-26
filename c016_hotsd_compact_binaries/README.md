# Color #16 — Multi-Engine ZTF DR & Gravitational-Wave Progenitor Audit of Confirmed Hot Subdwarfs (`v1.1`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353)) · **GitHub:** [@luisbustabad-inv](https://github.com/luisbustabad-inv) · **Concept DOI:** `10.5281/zenodo.25600140` · **Changelog:** [`CHANGELOG.md`](CHANGELOG.md)

Complete, reproducible, unit-tested open-data time-domain audit of **all `5,226` ZTF-visible (`dec > -28°`) spectroscopically confirmed hot subdwarfs (`sdB/sdOB/sdO`)** from Culpan et al. (2022, `J/A+A/662/A40/knownhsd`). Every source is audited across **Gaia DR3** (`≤30″` GAVO neighborhood/halo checks, `0` self-matches), J2000-propagated **AAVSO VSX** (`515` unvetted `VSX_GAIA_AUTO` auto-copies excluded from ground truth), and unclipped dual-band **ZTF DR** (`4,963` curves, `4,906` with `≥ 30` epochs, **`0`** download errors) using **three complementary engines spanning `120 s` to `30 d`**:

1. **Engine A (`48.05–720 c/d`, `120–1650 s` validated p-mode range):** Homoscedastic `RFFT+LS` with solar/sidereal harmonic masking, dual-band SNR, low-frequency leakage & sideband guards, and mandatory Leave-One-Night-Out (`LONO log₁₀FAP ≤ -6`).
2. **Engine B (`0.0667–48.00 c/d`, `30 min–15 d`):** Homoscedastic `RFFT+LS` with `±1/±2 c/d` diurnal alias resolution, unified `1×` vs `2×` asymmetric `ELL/EB` doubling up to `P_ls ≤ 3.0 d`, out-of-band diurnal-beat veto (never vetoing `2 f_orb` ellipsoidal harmonics), **Trap #15** `k ± m/P_syn` lunar-diurnal beat forest masking (**`169`** dual-band bright-moon artifacts killed), dereddened `(BP-RP)_0 ≤ +0.05` hot-subdwarf gate, pure ellipsoidal `A₂ ≥ 1.25 A₁` cutoff, and physical **`P ≤ 1.0 d`** cap on pure reflection binaries.
3. **Engine C (`0.035–30.0 d`):** Dense homoscedastic `60k BLS` + exact `Dip-Pair Harmonic BLS` with zero-flat-core contradiction veto (`±0.30 × dur`), `P/k` (`k = 2..12`) submultiple collapsing, `n_in ≥ 6` sparse-coincidence rejection, BLS-only planetary nebula central-star veto, and Trap #18 sparse `P ≥ 1.0 d` (`< 5` nights) null-test gating.

---

## Final 5-Bucket Classification (`v1.1`, `N = 5,226`)

| Bucket | `v1.0` | `v1.1` | % (`v1.1`) |
|---|---:|---:|---:|
| `ULTRACOMPACT_SDB_WD_ELLIPSOIDAL_OR_ECLIPSER` | 6 | **5** | 0.10% |
| `HW_VIR_ECLIPSER_OR_REFLECTION_BINARY` | 112 | **92** | 1.76% |
| `SDBV_PULSATOR_OR_PERIODIC_ROTATOR` *(was `CONFIRMED_...`)* | 62 | **69** | 1.32% |
| `CONTAMINANT_CV_OUTBURSTER_ALIAS_OR_BLEND` | 1,014 | **1,029** | 19.69% |
| `QUIET_OR_LOW_ZTF_HOT_SUBDWARF` | 4,032 | **4,031** | 77.13% |

- **Spectroscopist follow-up yield:** **`110`** clean discoveries **absent from independent AAVSO VSX** (`3` ultra-compact `sdB+WD`, `43` `HW Vir`/2×/reflection, `64` `sdBV`/periodic rotators), delivered in [`data/processed/c016_spectroscopist_tap_in_targets.csv`](data/processed/c016_spectroscopist_tap_in_targets.csv) with Palomar mid-exposure **`BJD_TDB`** primary-minimum ephemerides, 6-year split-half phase drift **`dφ`**, and predicted RV semi-amplitude **`K1`**.
- **GW merger quantities (`tau_gw_myr`, `tau_gw_detached_hyp_myr`, `gw_evolution_regime`, `lisa_fgw_mhz`, `merges_within_hubble`):** Computed **exclusively** for the **`5`** pure ellipsoidal `ULTRACOMPACT_SDB_WD` candidates (`3` absent from independent VSX): **`4` detached candidates merge within `< 13.8 Gyr`** (`3` unlisted) under canonical `0.47 + 0.55 M☉` masses (`m1_assumed_msun` / `m2_assumed_msun`), while the Roche-filling LISA verification binary **`ZTF J213056.71+442046.5`** is separated as `gw_evolution_regime = MASS_TRANSFER_ROCHE_FILLING` (`tau_gw_myr = NaN`, `tau_gw_detached_hyp_myr = 12.4 Myr`, `merges_within_hubble = False`). **`0`** `HW_VIR_ECLIPSER_OR_REFLECTION_BINARY` rows carry `merges_within_hubble=True`.
- **Trap #21 & audit provenance (`v1.1`):** All `BJD_TDB` ephemerides convert SNAD mid-exposure `HMJD_UTC` directly via `hmjd_utc_to_bjd_tdb` (eliminating the double-applied heliocentric Roemer delay), and `data/processed/c016_v1_0_to_v1_1_transitions.csv` logs every `v1.0 → v1.1` transition.
- **Blind benchmark (`CLEAN`, `n_ztf ≥ 30`):**
  - **Independent VSX `HW Vir / EA / EB / ELL` category recovery:** **`41/67` (61.2%)** in binary buckets (**`43/67 = 64.2%`** any variable).
  - **Independent VSX exact `1×` binary period match (`|ΔP|/P ≤ 2%`, all B1+B2 binaries):** **`42/49` (85.7%)** exact `1×` (up from `36/53 = 67.9%` in `v1.0`; **`4`** symmetric `P/2` or `2P` cases remain!).
  - **Culpan+22 `sdB+WD`:** **`7/90`** recovered in binary buckets (**`5`** in Bucket 2 reconciled with `spec_companion_class="CULPAN_SDB_WD"`, `M2 = 0.55 M☉` — never `sdB+dM`).
  - **Independent VSX `sdBV`:** **`6/73`** recovered as variables. *(Note: **`HS 0702+6043 / DW Lyn`** is recovered at **`457.28 s`**, a real secondary mode; its dominant published pulsation mode is **`363 s`**.)*
  - **Independent VSX CV / outbursting contaminants rejected:** **`4/7` (57.1%)** (**`6/7`** excluded from binary buckets).

---

## Highlighted Targets & Verified Caveats (`v1.1`)

### Recovered Known Benchmarks
- **`ZTF J213056.71+442046.5`** (`1970951356755394688`, `G = 15.44`, `He-sdOB+WD`): Famous **`39.34 min` Roche-filling LISA verification binary** (`P_orb = 0.027320 d`, `gw_evolution_regime = MASS_TRANSFER_ROCHE_FILLING`, `tau_gw_myr = NaN`, `tau_gw_detached_hyp_myr = 12.4 Myr`, `merges_within_hubble = False`, `f_GW = 0.847 mHz`, `K1 ≈ 332 km/s`).
- **`PTF1 J082340.04+081936.5`** (`599294211494840704`, `G = 14.68`, `sdB+WD`, absent from VSX): Known Kupfer+2017 `87.50 min` ellipsoidal `sdB+WD` (`P_orb = 0.060762 d`, `τ_GW = 104.7 Myr`).
- **`LAMOST J054217.00+124950.5`** (`3340527779312131584`, `G = 16.80`, `sdB`): Known `ZTF J0542+1249` `67.17 min` eclipsing `sdB`.
- **`KPD 2215+5037`**, **`HZ 22`**, **`LAMOST J072455.74+125300.2`**, **`J282.4644-13.6762`**, **`PG 1039-118`**: All **`5`** recovered at exact **`1×`** literature periods in `v1.1` (`0.30783 d`, `0.57371 d`, `0.09982 d`, `0.19795 d`, `0.10751 d`).

### Top Candidates Absent from Indep. VSX *(pending RV confirmation)*
- **`SDSS J061548.02+344650.2`** (`3452646281368418304`, `G = 16.04`, `sdB`, `(BP-RP)_0 = -0.315`, `Teff = 25,707 K`) → **`P_orb = 116.75 min`** (`0.081077 d`, `A₂/A₁ = 18×`, `τ_GW ≈ 226 Myr`).
- **`LAMOST J062711.95+230910.3`** (`3377315754750660992`, `G = 15.92`, `sdOB`, `(BP-RP)_0 = -0.417`, `Teff = 39,790 K`) → **`P_orb = 109.16 min`** (`0.075805 d`, `A₂/A₁ = 11×`, `τ_GW ≈ 189 Myr`).
- **`LAMOST J055742.84+274651.0`** (`3430892551190573952`, `G = 15.31`, `He-sdOB`, `(BP-RP)_0 = -0.615`, VSX listed half `0.064421 d`) → **`P_orb = 185.53 min`** (`τ_GW ≈ 777 Myr`).

### Important Caveats Corrected in `v1.1`
- **`SDSS J103104.58-021315.9` (`3781719150804887552`):** Cataloged as `sdB` in Culpan+22 (`Teff = 33,063 K`, `log g = 5.84`), with **no published `sdB+WD` confirmation found**. Because `A₁ = 0.0615 ≈ A₂ = 0.0609` (`LONO = -14.7`, `G = 18.76`), `v1.1` moves it out of pure ellipsoidal `ULTRACOMPACT_SDB_WD` into `HW_VIR_ECLIPSER_OR_REFLECTION_BINARY` (`BLIND_COMPACT_BINARY_AMBIGUOUS_A1A2`).
- **`FBS 1148+444` (`772988976776168320`):** Cool `(BP-RP)_0 = +0.192` `sdA/SX Phe` mimic — moved to `CONTAMINANT_CV_OUTBURSTER_ALIAS_OR_BLEND` (`BLIND_SDA_SXPHE_MIMIC`) and removed from Top Unlisted `sdBV`.
- **`HS 0702+6043 / DW Lyn`:** Recovered at **`457.28 s`** (a secondary pulsation mode; dominant published mode is **`363 s`**).
- **BLS-only planetary nebula central stars (`NGC 6720`, `NGC 7354`, `M2-52`, `J320`, `PM1-295`) & sparse `SDSS J1602`:** Cleanly vetoed to `CONTAMINANT`.

---

## New Empirical Discovery — Trap #15: ZTF `k ± m/P_syn` Lunar-Diurnal Beat Forest

Across bright hot subdwarfs (`median G = 16.09`), bright-moon sky background coherently modulates ZTF `zg` and `zr` over 6 years, creating fake dual-band periodic detections (`LONO log₁₀FAP = -50 to -94`) at **`k · (1.0 or f_sid) ± m / P_syn`** — notably `0.508 d` and `0.964 d`. In `v1.1`, **`169`** dual-band artifacts are cleanly eliminated (`BLIND_FP_LUNAR_BEAT_FOREST`). See [SURVEY_TRAPS_GUIDE.md](https://github.com/luisbustabad-inv/gaia-open-vetting-catalogs/blob/main/SURVEY_TRAPS_GUIDE.md).

---

## Important Note When Reading CSV Files in Python/pandas

Always read Gaia DR3 `source_id` as `str` and disable default pandas NA parsing so classification labels like `"NA"` are preserved intact:

```python
import pandas as pd

df = pd.read_csv(
    "data/processed/color16_hotsd_master.csv",
    dtype={"source_id": str, "vsx_name": str, "vsx_type": str, "vsx_provenance": str, "sp_class": str},
    keep_default_na=False,
    na_values=["", "null", "NULL", "nan", "NaN"],
)
```

---

## Figures & Reports

- Errata & changelog: [`CHANGELOG.md`](CHANGELOG.md)
- Full bilingual report: [`reports/c016_final_report.md`](reports/c016_final_report.md)
- Machine-readable summary: [`reports/c016_phase2_summary.json`](reports/c016_phase2_summary.json)
- [`figures/fig1_hotsd_5bucket_and_traps.png`](figures/fig1_hotsd_5bucket_and_traps.png)
- [`figures/fig2_ellipsoidal_vs_reflection_and_lisa.png`](figures/fig2_ellipsoidal_vs_reflection_and_lisa.png)
- [`figures/fig3_top_sdb_wd_and_hw_vir_showcase.png`](figures/fig3_top_sdb_wd_and_hw_vir_showcase.png)
- [`figures/fig4_kiel_cmd_and_blind_benchmark.png`](figures/fig4_kiel_cmd_and_blind_benchmark.png)

## Licensing

- **Data, tables, reports, and figures:** **CC-BY 4.0**
- **Code & unit tests (`28` offline tests in `tests/test_hotsd_math.py`):** **MIT License** — © 2026 Luis Bustabad Alonso.
