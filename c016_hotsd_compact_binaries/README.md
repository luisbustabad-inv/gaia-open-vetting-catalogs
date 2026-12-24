# Color #16 — Multi-Engine ZTF DR & Gravitational-Wave Progenitor Audit of Confirmed Hot Subdwarfs (`v1.0`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353)) · **GitHub:** [@luisbustabad-inv](https://github.com/luisbustabad-inv)

Complete, reproducible, unit-tested open-data time-domain audit of **all `5,226` ZTF-visible (`dec > -28°`) spectroscopically confirmed hot subdwarfs (`sdB/sdOB/sdO`)** from Culpan et al. (2022, `J/A+A/662/A40/knownhsd`). Every source is audited across **Gaia DR3** (`≤30″` GAVO neighborhood/halo checks, `0` self-matches), J2000-propagated **AAVSO VSX** (`515` unvetted `VSX_GAIA_AUTO` auto-copies excluded from ground truth), and unclipped dual-band **ZTF DR** (`4,963` curves, `4,906` with `≥ 30` epochs, **`0`** download errors) using **three complementary engines spanning `120 s` to `30 d`**:

1. **Engine A (`48.05–720 c/d`, `120–1798 s`):** Homoscedastic `RFFT+LS` with solar/sidereal harmonic masking, dual-band SNR, low-frequency leakage & sideband guards, and mandatory Leave-One-Night-Out (`LONO log₁₀FAP ≤ -6`).
2. **Engine B (`0.0667–48.00 c/d`, `30 min–15 d`):** Homoscedastic `RFFT+LS` with out-of-band diurnal-beat veto (never vetoing `2 f_orb` ellipsoidal harmonics), **Trap #15** `k ± m/P_syn` lunar-diurnal beat forest masking (**`163`** dual-band bright-moon artifacts killed), dereddened `(BP-RP)_0 ≤ +0.05` hot-subdwarf gate, and physical **`DOUBLE_2X` (`P_ls ≤ 0.068 d`)** ellipsoidal vs. reflection decomposition.
3. **Engine C (`0.035–30.0 d`):** Dense homoscedastic `60k BLS` + exact `Dip-Pair Harmonic BLS` with zero-flat-core contradiction veto (`±0.30 × dur`) and `n_in ≥ 6` sparse-coincidence rejection.

---

## Final 5-Bucket Classification (`N = 5,226`)

| Bucket | Count | % |
|---|---:|---:|
| `ULTRACOMPACT_SDB_WD_ELLIPSOIDAL_OR_ECLIPSER` | **6** | 0.11% |
| `HW_VIR_ECLIPSER_OR_REFLECTION_BINARY` | **112** | 2.14% |
| `CONFIRMED_SDBV_PULSATOR_OR_SLOW_ROTATOR` | **62** | 1.19% |
| `CONTAMINANT_CV_OUTBURSTER_ALIAS_OR_BLEND` | **1,014** | 19.40% |
| `QUIET_OR_LOW_ZTF_HOT_SUBDWARF` | **4,032** | 77.15% |

- **Spectroscopist follow-up yield:** **`119`** clean discoveries **absent from independent AAVSO VSX** (`4` ultra-compact `sdB+WD`, `58` `HW Vir`/reflection, `57` `sdBV`/rotators), delivered in [`data/processed/c016_spectroscopist_tap_in_targets.csv`](data/processed/c016_spectroscopist_tap_in_targets.csv) with Palomar mid-exposure **`BJD_TDB`** primary-minimum ephemerides, 6-year split-half phase drift **`dφ`**, predicted RV semi-amplitude **`K1`**, Peters (1964) merger time **`τ_GW`**, and LISA frequency **`f_GW`**.
- **All `6` ultra-compact `sdB+WD` candidates merge within a Hubble time (`τ_GW < 13.8 Gyr`)** under canonical `0.47 + 0.55 M☉` masses (`4` absent from independent VSX, `2` in independent VSX incl. the `39.34 min` LISA verification binary **`ZTF J213056.71+442046.5`**!).
- **Blind benchmark (`CLEAN`, `n_ztf ≥ 30`):** **`45/67` (67.2%)** independent VSX `HW Vir / EA / EB / ELL` recovered directly in binary buckets (**`47/67 = 70.1%`** any variable); **`7/90`** Culpan+22 `sdB+WD` recovered in binary buckets; **`7/73`** independent VSX `sdBV` recovered (incl. **`HS 0702+6043 / DW Lyn`** as the sole rapid `sdBV_p` detection at `457.28 s` after vetoing all 4 fake `48–50 c/d` sidebands); **`4/7` (`57.1%`)** true independent VSX CVs/outbursters rejected (**`6/7`** excluded from binary buckets; `8` `"NON-CV"` quiet entries excluded from denominator).

---

## Highlighted Targets & Literature / SIMBAD Check

> **Note on SIMBAD availability (2026-12-24):** CDS Strasbourg Sesame (`nph-sesame/-oxp/S`) returned empty cache responses and `simbad.harvard.edu` timed out during final packaging. Top discoveries were cross-checked directly against published literature via web search; spectroscopic/RV confirmation and a fresh SIMBAD check are recommended for all unlisted candidates.

### Recovered Known Benchmarks (Validating Blind Recovery)
- **`ZTF J213056.71+442046.5`** (`Gaia DR3 1970951356755394688`, `G = 15.44`, `He-sdOB+WD`, `MGAB-V249`): Famous **`39.34 min` LISA gravitational-wave verification binary** — rescued blindly after ensuring `2 f_orb` is never flagged as an out-of-band diurnal beat (**`P_orb = 0.027320 d`, `τ_GW = 12.4 Myr`, `f_GW = 0.847 mHz`, `K1 ≈ 332 km/s`, `dφ = 0.013`**).
- **`PTF1 J082340.04+081936.5`** (`Gaia DR3 599294211494840704`, `G = 14.68`, `sdB+WD`, absent from VSX): Known Kupfer et al. (2017) `87.50 min` ellipsoidal `sdB+WD` — recovered blindly at **`P_orb = 0.060762 d` (`87.50 min`, `dφ = 0.0001`, `τ_GW = 104.7 Myr`)**.
- **`SDSS J103104.58-021315.9`** (`Gaia DR3 3781719150804887552`, `G = 18.76`, `sdB`, absent from VSX): Literature `sdB+WD` compact binary — recovered blindly at **`P_orb = 0.068571 d` (`98.74 min`, `dφ = 0.0020`)**.
- **`LAMOST J054217.00+124950.5`** (`Gaia DR3 3340527779312131584`, `G = 16.80`, `sdB`, absent from VSX): Literature `ZTF J0542+1249` `67.17 min` eclipsing `sdB` — recovered blindly at **`P_orb = 0.046647 d` (`67.17 min`, `dep = 0.16 mag`, `LONO = 43.6`)**.
- **`PG 1628+181`** (`Gaia DR3 4467130720760209152`, `G = 15.37`, `sdB`): Known `HW Vir` (`P = 0.3094 d`); `VSX_GAIA_AUTO` listed *twice* the period (`0.61861 d`), while our pipeline recovered the exact **`0.309300 d` (`7.423 h`, `dep = 0.49 mag`, `LONO = 364.6`)**.

### Top Candidates with No Published Orbital Period Found in Literature / Indep. VSX *(pending RV confirmation)*
- **`SDSS J061548.02+344650.2`** (`Gaia DR3 3452646281368418304`, `G = 16.04`, `sdB`, `(BP-RP)_0 = -0.315`, `Teff = 25,707 K`, `NOT_IN_VSX`) → **`P_orb = 116.75 min` (`0.081077 d`)**, textbook Doppler-beaming + ellipsoidal double wave (`LONO = -300`, `dφ = 0.0007`), predicted `K1 ≈ 231 km/s`, `τ_GW ≈ 226 Myr`, `f_GW ≈ 0.286 mHz`.
- **`LAMOST J062711.95+230910.3`** (`Gaia DR3 3377315754750660992`, `G = 15.92`, `sdOB`, `(BP-RP)_0 = -0.417`, `Teff = 39,790 K`, `NOT_IN_VSX`) → **`P_orb = 109.16 min` (`0.075805 d`)**, `A₂/A₁ = 11×`, `LONO = -73.8`, `dφ = 0.0078`, predicted `K1 ≈ 237 km/s`, `τ_GW ≈ 189 Myr`.
- **`LAMOST J055742.84+274651.0`** (`Gaia DR3 3430892551190573952`, `G = 15.31`, `He-sdOB`, `(BP-RP)_0 = -0.615`, `VSX_INDEPENDENT` had *half* the period `0.064421 d`!) → **`P_orb = 185.53 min` (`3.0922 h`, `τ_GW ≈ 777 Myr`)**.
- **`Feige 114`** (`Gaia DR3 1858674589447492608`, `G = 13.49`, `sdOB`, `NOT_IN_VSX`) → **`P_orb = 10.3143 h` (`0.429761 d`)**, clean reflection wave (`amp = 0.023 mag`, `LONO = -300`, `dφ = 0.015`).
- **Color-vetted `sdA/SX Phe` mimic (`FBS 1148+444`, `772988976776168320`, `G = 14.76`, `sd`):** Initially triggered `DOUBLE_2X` at `56.43 min`, but dereddened Gaia color **`(BP-RP)_0 = +0.192`** (`M_G = +2.89`, `snr_A1 = 0.87`) reveals a cool A-type pulsator mislabeled `"sd"` in FBS — cleanly routed to `BLIND_SDA_SXPHE_OR_PULSATOR` at its true `1×` period **`P = 28.22 min`**!

---

## New Empirical Discovery — Trap #15: ZTF `k ± m/P_syn` Lunar-Diurnal Beat Forest

Across bright hot subdwarfs (`median G = 16.09`), bright-moon sky background coherently modulates ZTF `zg` and `zr` by `~0.01 mag` over 6 years, creating a dense forest of fake dual-band periodic detections (`LONO log₁₀FAP = -50 to -94`) at **`k · (1.0 or f_sid) ± m / P_syn`** — notably **`f = 1.9675 c/d` (`P = 0.508 d`)** and **`f = 1.0375 c/d` (`P = 0.964 d`)**. Extending our alias mask to both `+` and `-` lunar beats cleanly killed **`163`** dual-band artifacts in Phase 2 (`BLIND_FP_LUNAR_BEAT_FOREST`). See [`../SURVEY_TRAPS_GUIDE.md`](../SURVEY_TRAPS_GUIDE.md).

---

## Important Note When Reading CSV Files in Python/pandas

Always read Gaia DR3 `source_id` as `str` and disable default pandas NA parsing so classification labels like `"NA"` (Fast Classical Nova) are preserved intact:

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

- Full bilingual report: [`reports/c016_final_report.md`](reports/c016_final_report.md)
- Machine-readable summary: [`reports/c016_phase2_summary.json`](reports/c016_phase2_summary.json)
- [`figures/fig1_hotsd_5bucket_and_traps.png`](figures/fig1_hotsd_5bucket_and_traps.png)
- [`figures/fig2_ellipsoidal_vs_reflection_and_lisa.png`](figures/fig2_ellipsoidal_vs_reflection_and_lisa.png)
- [`figures/fig3_top_sdb_wd_and_hw_vir_showcase.png`](figures/fig3_top_sdb_wd_and_hw_vir_showcase.png)
- [`figures/fig4_kiel_cmd_and_blind_benchmark.png`](figures/fig4_kiel_cmd_and_blind_benchmark.png)

## Licensing

- **Data, tables, reports, and figures:** **CC-BY 4.0**
- **Code & unit tests (`24` offline tests in `tests/test_hotsd_math.py`):** **MIT License** — © 2026 Luis Bustabad Alonso.
