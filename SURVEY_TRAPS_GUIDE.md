# Empirical Cross-Survey Traps & Anti-Artifact Recipes (Gaia DR3 + ZTF DR + WISE + Legacy Survey)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353)) · **GitHub:** [@luisbustabad-inv](https://github.com/luisbustabad-inv)  
**License:** CC-BY 4.0 (documentation & figures) · MIT (linked code & tests)  
**Empirical basis:** **173,887 unique audited stars** (**174,996** primary star-catalog audits across [Colors #1–#11](README.md), Color #13, Color #14, and Colors #16–#22, plus `c002 v1.1`'s full `22,932`-WD 100 pc parent / `4,406` cool clean WDs and **`48,487`** `0–200 pc` WDs deepened via 3-engine ultra-short BLS/RFFT/LS in Color #12 and `1.025–30 d` exoplanet/long-period searches in Color #15; `0` SNAD ZTF DR / NEOWISE-R download errors across Colors #8–#11, #13, #14, and #16–#22).

Large public and machine-learning astronomy catalogs maximize recall at the expense of **20%–98.6% false positives**. This standalone guide collects **22 recurring, empirically quantified systematic traps** uncovered while vetting stars one by one across **Gaia DR3**, **Gaia DR4**, **ZTF DR**, **DESI DR1**, **DESI Legacy Survey**, **WISE / unWISE / CatWISE2020 / NEOWISE-R**, **GALEX**, **AAVSO VSX**, Python/pandas 64-bit ID and `"NA"` parsing, heteroscedastic BLS/FFT weighting, fortnightly/diurnal lunar beat forests, high-`f(M)` `SB1` hierarchical triples / luminous-giant glare at RVS `860 nm`, inverted-duty-cycle BLS boxes / `85 s` dither dead-pixel dropouts, sparse multi-night look-elsewhere chance alignments in `1–30 d` Dip-Pair BLS, hidden `REJECTED`/`SB2` flags omitted from `gaiadr4.vari_planetary_transit`, unrefuted LPV/supergiant-glare/extreme-`e` impostors + ESA TAP UTF-8/`³ Cas` encoding issues inside `gaiadr4.bh_two_body_orbit`, the SNAD ZTF API `"mjd"` = mid-exposure `HMJD_UTC` double-Roemer trap, and the mixed epochs / `in_gaia_source = False` orphan / IEEE-754 `1-ULP` pinned `π_E`/`u₀` / inflated astrometric `θ_E` traps inside `gaiadr4.vari_microlensing`—together with the exact, unit-tested recipes that neutralize each trap.

---

## Quick-Reference Summary

| # | Trap | Survey(s) | Measured Impact | Core Fix | Forensic Evidence |
|---|---|---|---|---|---|
| **1** | Heteroscedastic faint-limit bias (`G ≥ 19`) | ZTF DR | **4,610** fake bright alerts (`292` in C8 + `4,318` in C9) | Floor bright-side error with `max(raw_err, med_err)` + `χ²ᵣ ≥ 3.0` | [C8 fig4](c008_100pc_wd_eclipse_sweep/figures/fig4_artifact_traps_and_vsx_benchmark.png), [C9 fig4](c009_100_200pc_wd_eclipse_sweep/figures/fig4_six_artifact_traps_forensics.png) |
| **2** | Single-frame bright glints / asteroids / cosmic rays | ZTF DR | **187** fake outbursts in C9 (e.g., `3414633145035091072`: `98.6 → 1.94`) | Require trimmed reduced chi-squared `χ²ₜᵣᵢₘ ≥ 3.0` (`n_trim = 2`) | [C9 fig4](c009_100_200pc_wd_eclipse_sweep/figures/fig4_six_artifact_traps_forensics.png) |
| **3** | Multi-`OID` zero-point offsets (`0.15–0.82 mag`) | ZTF DR | **248** false alerts (`74` in C8 + `174` in C9) | Per-`(filtercode, oid)` quiescent median subtraction + `offset ≥ 0.15 mag` flag | [C8 fig4](c008_100pc_wd_eclipse_sweep/figures/fig4_artifact_traps_and_vsx_benchmark.png), [C9 fig4](c009_100_200pc_wd_eclipse_sweep/figures/fig4_six_artifact_traps_forensics.png) |
| **4** | Single-band glitches & sidereal 1/2-day beat aliases | ZTF DR | **4,003** single-band / period-mismatch alerts (`790` C8 + `3,213` C9) | Dual-band confirmation + fine-grid LS (`samples_per_peak=10`, `MS Peg` `v1.1` fixed!) + tighter `k ≥ 5` alias mask | [C8 math](c008_100pc_wd_eclipse_sweep/src/wd_eclipse_math.py), [C9 math](c009_100_200pc_wd_eclipse_sweep/src/wd200_math.py) |
| **5** | Close PSF blends (`≤ 6″`) & bright-star halo glare (`6″–30″`) | Gaia DR3 + ZTF DR | **765** blended/glared alerts (**220** physical Sirius-like wide binaries!) | Query Gaia DR3 out to `30″` with separation + `ΔG` + parallax-match check | [C8 fig4](c008_100pc_wd_eclipse_sweep/figures/fig4_artifact_traps_and_vsx_benchmark.png), [C9 fig4](c009_100_200pc_wd_eclipse_sweep/figures/fig4_six_artifact_traps_forensics.png) |
| **6** | Sigma-clipping loss vs. faint Gaussian noise (`< 5σ`) | ZTF DR | **1,152** `< 5σ` noise + **527** low-significance alerts (C8 + C9) | Keep `catflags == 0` **unclipped**; reject faint noise explicitly at `5σ` in `zg` + `zr` | [C1 report](c001_hr_valley_eclipsers/reports/phase2_report.md), [C8 report](c008_100pc_wd_eclipse_sweep/reports/color8_final_report.md) |
| **7** | `in_qso_candidates` blue-CV mimic trap | Gaia DR3 | **162 / 300 (54.0%)** of confirmed CVs flagged as QSOs! (`192/437` overall) | **Never** drop CV/WD candidates solely on `in_qso_candidates`; gate on parallax/PM + ZTF | [C6 fig4](c006_gaia_cv_vetting/figures/fig4_contaminants_and_benchmark.png) |
| **8** | Silent TAP sync truncation (`8,193` rows) & VSX auto-copies | Gaia DR3 TAP + AAVSO VSX | `c002`: `22,932` full 100 pc / `c008`: `14,350`; `c009`: `42,231`; **97.0%** VSX YSO auto-copies (C5) | Slice TAP queries and assert `len(df) == COUNT(*)`; separate `"Gaia DR3 ..."` VSX imports | [C5 report](c005_highlat_yso_vetting/reports/color5_final_report.md), [C9 report](c009_100_200pc_wd_eclipse_sweep/reports/color9_final_report.md) |
| **9** | WISE `W3` (`12 µm`) beam blends & unseen centroid shifts | AllWISE / unWISE + Legacy Survey | **352 / 584 (60.3%)** TW17 blends + **23 / 584 (3.9%)** shifted `W3` centroids | LS-DR10/DR9 Tractor deblending + epoch-2010.4 `unWISE W3` sub-pixel centroiding (`> 2.0″`, `> 4σ`) | [C4 fig2](c004_debris_disk_vetting/figures/fig2_w3_centroid_calibration.png), [C4 fig4](c004_debris_disk_vetting/figures/fig4_cutout_gallery.png) |
| **10** | PostgreSQL `NaN >= 3.0`, blazar PM & `redrock` QSO mislabels | NOIRLab TAP + Gaia + DESI DR1 | **224** `NaN` rows (C10); **`MRK 501` `13.2σ` PM**; **141 pc WD** (`QSOC z=5.45` / `DESI z=1.569`, `0.131″`) | Bound SQL `< 1e9`, use 2D `Q = μᵀ C⁻¹ μ` + `RUWE < 1.4`, sanity-check `M_G` & `plx/pm` vs. `redrock` | [C10 fig4](c010_gaia_agn_interlopers/figures/fig4_desi_blind_benchmark_and_traps.png), [C10 report](c010_gaia_agn_interlopers/reports/color10_final_report.md) |
| **11** | `iterrows()` / `pd.to_numeric` rounding of 19-digit `source_id` | Python / pandas (Gaia DR3) | Pre-run C11: **54%** missed joins & **1,664** self-matches; primary & nullable secondary IDs repaired across `c001`–`c010` (`v1.1`/`v1.2`) | Parse IDs strictly via Python `int`; assert `0` self-matches; avoid `iterrows()` on numeric frames | [C11 step1](c011_gaia_compact_companions/src/step1_fetch_catalogs.py), [C11 report](c011_gaia_compact_companions/reports/c011_final_report.md) |
| **12** | Heteroscedastic `1/magerr²` deep-eclipse crushing & rational aliases | ZTF DR + BLS / FFT | `CSS J1411` `SNR 29 → 156`, `ZTF J0038` `29 → 106` (C12); **7/8** controls; kills `1/6 f_sid` & `10/3 c/d` aliases | Homoscedastic `med_dy` + Baluev `log10(FAP) < -6` + `P ≤ 1 d` & `n_in ≥ 4` + rational/lunar alias mask | [C12 math](c012_wd_ultrashort_bls_sweep/src/wd_bls_math.py), [C12 fig2](c012_wd_ultrashort_bls_sweep/figures/fig2_bls_snr_sde_and_lono.png) |
| **13** | `pandas.read_csv()` `"NA"` → `NaN` Classical Nova trap | Python / pandas + AAVSO VSX | Silently corrupted **`V5667 Sgr`** & **`V5933 Sgr`** (`Type = "NA"`, Fast Classical Nova) into `NaN` (C13) | Pass `keep_default_na=False, na_values=["", "null", "NULL", "nan", "NaN"]` on VSX TSV/CSV reads | [C13 report](c013_gaia_rcb_vetting/reports/c013_final_report.md), [C13 fig1](c013_gaia_rcb_vetting/figures/fig1_rcb_5bucket_breakdown.png) |
| **14** | ZTF fortnightly lunar beat (`1.0726 d`) & sparse-BLS flat-core contradiction | ZTF DR + LS / BLS | **`146 / 357` (40.9%)** dual-band LS hits piled at `f = 1 - 2/P_syn = 0.9323 c/d`; **`407`** flat-core contradictions vetoed (`c015 v1.1`) | Mask `1 - k/P_syn` (`k=1..4`, `±0.0065 c/d`) & `p/q` (`q≤5`) + veto `y < max(0.08, 0.25*dep)` inside `±0.30 × dur` core | [C15 fig2](c015_wd_exoplanet_transit_sweep/figures/fig2_transit_purity_and_lunar_alias.png), [C15 tests](c015_wd_exoplanet_transit_sweep/tests/test_wd_exoplanet_math.py) |
| **15** | ZTF `k ± m/P_syn` lunar-diurnal beat forest (`0.508 d` & `0.964 d`) | ZTF DR + LS | **`169`** artifacts killed in C16 `v1.1` + **`22`** in C19 (Trap #14+#15; note `P/k` uses diurnal-only guard so e.g. `UX UMa` `5.0846 c/d` isn't masked) | Extend lunar alias mask to **both `+` and `-`** (`k=1..10, m=1..2`, plus `k=1, m=3..4`) + veto `48–50 c/d` sidebands | [C16 fig1](c016_hotsd_compact_binaries/figures/fig1_hotsd_5bucket_and_traps.png), [C19 fig1](c019_hotsd_candidates_megasweep/figures/fig1_hotsd_cand_5bucket_and_traps.png) |
| **16** | Hierarchical triples, RVS period aliases & LB-1/HR 6819 luminous-giant glare (`860 nm`) | Gaia DR3 `SB1` + ZTF DR | **`113`** incompatible-period triples, **`12`** period aliases, **`4`** high-`RUWE` triples & **`121`** `F₂,MS/F₁(860 nm) < 0.50` giant-glare impostors vetoed (C17) | Cross-match `P_Gaia` vs. blind ZTF `P`, flag `RUWE ≥ 1.6` w/ tiny wobble, preserve `plx > 0.02` (`S/N ≥ 3`), require Planck `860 nm` `F₂,MS/F₁ ≥ 0.50` on giants, note `MS+MS` triple caveat | [C17 fig1](c017_gaia_sb1_dark_companions/figures/fig1_sb1_5bucket_and_rvs_traps.png), [C17 fig3](c017_gaia_sb1_dark_companions/figures/fig3_top_dark_remnants_and_eclipsing_triples.png) |
| **17** | Inverted-duty-cycle BLS boxes & `85 s` ZTF dither dead-pixel dropouts | ZTF DR + BLS | **`165`** fake boxes/dropouts vetoed in C18 (`LONO = 20–89`) + **`55`** in C19 | Gate `dur/P ≤ 0.20`, `n_in/n_ztf ≤ 0.25`, `near_dip4_frac ≥ 0.50`, and reject `5σ` dips reverting `< 4 min` later | [C18 fig1](c018_wd_200_400pc_megasweep/figures/fig1_wd400_5bucket_and_16traps.png), [C19 fig1](c019_hotsd_candidates_megasweep/figures/fig1_hotsd_cand_5bucket_and_traps.png) |
| **18** | Sparse multi-night look-elsewhere chance alignment (`1–30 d` Dip-Pair BLS) | ZTF DR + BLS | **`182 / 966`** C15 `v1.1` hits (med. **`89.3%`**) + **`12 / 14`** C18 hits (med. **`51.5%`**) + **`12 / 24`** C19 hits (med. **`2.3%`**) + **`207 / 674`** C20 hits rejected | Exact geometric zero-flat-core permutation null test over `max(n_dip4_nights, n_nights_obs)` real nights (`p_chance ≤ 0.05`) | [C18 fig3](c018_wd_200_400pc_megasweep/figures/fig3_top_discoveries_phase_showcase.png), [C19 report](c019_hotsd_candidates_megasweep/reports/c019_final_report.md) |
| **19** | Hidden `REJECTED`/`SB2` flags absent from `gaiadr4.vari_planetary_transit` & `vari_eb` overlap | Gaia DR4 | **`87 / 1,007` (`8.6%`) `REJECTED`** transits hidden + **`32`** `SB2`/`SPURIOUS` (incl. `Gaia-3`)/`DIB`/`SIB` + **`21`** `vari_eb` overlaps (C20) | Join `gaiadr4.gaia_exoplanet_candidates.comments` + `gaiadr4.vari_eclipsing_binary`; use `ref_epoch = 2017.5`, `mmag`, `TCB→BJD_TDB` | [C20 fig1](c020_dr4_exoplanet_transit_vetting/figures/fig1_dr4_exo_5bucket_and_trap19.png), [C20 report](c020_dr4_exoplanet_transit_vetting/reports/c020_final_report.md) |
| **20** | Unrefuted LPV/supergiant-glare/extreme-`e` impostors, negative `fluxratio` posteriors & UTF-8/`³ Cas` encoding | Gaia DR4 `bh_two_body_orbit` + NEOWISE-R | **`12`** impostors (**`Gaia-BH15`** `37.4 M☉` LPV, **`Gaia-BHOI-109`** `ΔW1=1.06 mag`), **`12`** glare/NaN/mass-gap & **`1`** `e=0.990` inside `55` unrefuted orbits; `3` `'³ Cas'` + UTF-8 mojibake (C21) | Decode ESA TAP bytes as UTF-8, repair `'³ Cas'`, treat negative `fluxratio` as zero-light noise, cross-check `10.5-yr` NEOWISE-R (`sep ≤ 3.0″`, `[366,1000] d`), dual-band `585/860 nm` glare w/ `BC_G` | [C21 fig1](c021_dr4_bh_candidates_vetting/figures/fig1_dr4_bh_5bucket_and_trap20.png), [C21 fig3](c021_dr4_bh_candidates_vetting/figures/fig3_clean_bhs_vs_impostors_lightcurves.png) |
| **21** | SNAD ZTF API `"mjd"` is mid-exposure **`HMJD_UTC`**, NOT topocentric Palomar `MJD_UTC` | SNAD ZTF DR API | Empirical **`260 s` median / `≤ 492 s`** double-applied heliocentric Roemer offset vs. IRSA ZTF DR (affects ephemerides in `c016`–`c020`; applied natively in `c022`) | Convert via `hmjd_utc_to_bjd_tdb(hmjd_utc, ra, dec)`: subtract initial heliocentric LTT (`UTC`), then add exact barycentric LTT (`TDB`) | [C16 math](c016_hotsd_compact_binaries/src/hotsd_math.py), [C18 math](c018_wd_200_400pc_megasweep/src/wd400_mega_math.py), [C20 math](c020_dr4_exoplanet_transit_vetting/src/dr4_exo_math.py) |
| **22** | Mixed epoch zero-points (`5,197.5 d`), `in_gaia_source = False` orphan, IEEE-754 `1-ULP` pinned `π_E`/`u₀`, fake `θ_E` & DR4 cross-table blind spot | Gaia DR4 `vari_microlensing` | **`5197.50 d`** offset; **`1/1,360`** orphan (`1821196872314044032`); **`960/1,150`** (`83.5%`) zero/`1-ULP` `π_E`; **`298`** `θ_E < 0`; **`318/380`** `θ_E ≥ 3σ` vetoed (**`8`** valid `M_lens`) | Rescue orphans from `all_source_*`; convert `tmax` (`+2455197.5`) vs. `t0_par` (`+2450000.0`); enforce `err ≥ 1e-6`, `χ²/dof ≤ 3`, Holl+23 `scanangle_red_χ² ≤ 25` | [C22 fig1](c022_dr4_microlensing_vetting/figures/fig1_dr4_microlens_5bucket_and_trap22.png), [C22 fig2](c022_dr4_microlensing_vetting/figures/fig2_astrometric_theta_e_and_sky_map.png) |

---

## Detailed Traps & Neutralization Recipes

### 1. ZTF Heteroscedastic Limiting-Magnitude Bias (`G ≥ 19`)
- **What it looks like:** A faint quiescent white dwarf (`G ≥ 19`) produces repeated `>5σ` bright spikes (`y_rel < -0.45 mag`) in ZTF DR while its overall reduced chi-squared (`χ²ᵣ`) remains close to `1–2`.
- **Root cause:** Near ZTF's detection limit, upward Poisson/background noise fluctuations brighten the measured PSF flux and simultaneously **shrink the reported `magerr`**, inflating `|y_rel| / raw_err > 5`.
- **Measured rate:** **292** false alerts in Color #8 (`0–100 pc`, `v1.1`) and **4,318** in Color #9 (`100–200 pc`) — **`4,610` total** fake bright detections across `56,581` white dwarfs.
- **Recipe** (implemented in `audit_wd_per_oid` inside [`wd_eclipse_math.py`](c008_100pc_wd_eclipse_sweep/src/wd_eclipse_math.py) and [`wd200_math.py`](c009_100_200pc_wd_eclipse_sweep/src/wd200_math.py)):
  ```python
  med_err = float(np.median(raw_err))
  bright_err_ref = np.maximum(np.maximum(raw_err, med_err), 1e-4)
  sig_bright = (y_rel <= -0.45) & ((-y_rel / bright_err_ref) >= 5.0)
  # Also require multi-epoch excess variance: chi2_red >= 3.0 (and trimmed chi2 in Trap #2)
  ```
- **Evidence & tests:** [`fig4_artifact_traps_and_vsx_benchmark.png`](c008_100pc_wd_eclipse_sweep/figures/fig4_artifact_traps_and_vsx_benchmark.png), [`fig4_six_artifact_traps_forensics.png`](c009_100_200pc_wd_eclipse_sweep/figures/fig4_six_artifact_traps_forensics.png), [`test_wd_eclipse_math.py`](c008_100pc_wd_eclipse_sweep/tests/test_wd_eclipse_math.py).

---

### 2. ZTF Single-Frame Bright Glints, Asteroids, Satellites & Cosmic Rays
- **What it looks like:** An otherwise completely flat white dwarf appears to suffer an extreme cataclysmic outburst (`χ²ᵣ = 20–100+`).
- **Root cause:** A single unflagged bright frame (passing asteroid, satellite streak, glint, or cosmic ray surviving `catflags == 0`) contributes a massive squared residual that dominates ordinary `χ²ᵣ`.
- **Measured rate:** **187** fake outbursts eliminated in Color #9 alone. Concrete example: **`Gaia DR3 3414633145035091072`**, where dropping just the 2 largest residuals collapses **`χ²ᵣ = 98.6 → χ²ₜᵣᵢₘ = 1.94`**.
- **Recipe** (`compute_trimmed_chi2_red` in [`wd200_math.py`](c009_100_200pc_wd_eclipse_sweep/src/wd200_math.py)):
  ```python
  def compute_trimmed_chi2_red(y_rel: np.ndarray, dy: np.ndarray, n_trim: int = 2) -> float:
      n = len(y_rel)
      if n <= max(2, int(n_trim) + 1):
          return float("nan")
      med_y = float(np.median(y_rel))
      chi2_i = ((y_rel - med_y) / np.maximum(dy, 1e-4)) ** 2
      s = np.sort(chi2_i)
      keep = s[: n - int(n_trim)] if int(n_trim) > 0 else s
      return float(np.sum(keep) / max(1, len(keep) - 1))
  # Gate eruptive candidates on: chi2_red_trim >= 3.0
  ```
- **Evidence & tests:** [`fig4_six_artifact_traps_forensics.png`](c009_100_200pc_wd_eclipse_sweep/figures/fig4_six_artifact_traps_forensics.png), [`test_wd200_math.py`](c009_100_200pc_wd_eclipse_sweep/tests/test_wd200_math.py).

---

### 3. ZTF Multi-`OID` Zero-Point Offsets (`0.15–0.82 mag`)
- **What it looks like:** Step-like "state changes," long "eclipses," or slow periodic trends in a single ZTF filter (`zg` or `zr`).
- **Root cause:** Overlapping ZTF field/CCD/quadrant observations assign distinct `oid` identifiers to the same star with systematic zero-point offsets of **`0.15–0.82 mag`** inside the same filter.
- **Measured rate:** **74** false alerts in Color #8 (`v1.1`) and **174** in Color #9 (**`248` total**).
- **Recipe** (`prepare_per_oid_ztf` in [`wd_eclipse_math.py`](c008_100pc_wd_eclipse_sweep/src/wd_eclipse_math.py) and [`wd200_math.py`](c009_100_200pc_wd_eclipse_sweep/src/wd200_math.py)):
  ```python
  for band in ("zg", "zr"):
      for oid_val in valid_oids:  # require counts >= min_oid_epochs
          o_idx = b_idx[oid_raw[b_idx] == oid_val]
          o_med = float(np.median(mag[o_idx]))
          y_rel_parts.append(mag[o_idx] - o_med)
      if len(oid_meds) >= 2:
          max_oid_offset = max(max_oid_offset, float(max(oid_meds) - min(oid_meds)))
  # Flag residual jump alerts whenever max_same_band_oid_offset_mag >= 0.15
  ```
- **Evidence & tests:** [`fig4_artifact_traps_and_vsx_benchmark.png`](c008_100pc_wd_eclipse_sweep/figures/fig4_artifact_traps_and_vsx_benchmark.png), [`fig4_six_artifact_traps_forensics.png`](c009_100_200pc_wd_eclipse_sweep/figures/fig4_six_artifact_traps_forensics.png), [`test_wd_eclipse_math.py`](c008_100pc_wd_eclipse_sweep/tests/test_wd_eclipse_math.py).

---

### 4. ZTF Single-Band Glitches & Sidereal 1/2-Day Beat Aliases
- **What it looks like:** Two opposite failures in period searches:
  1. Spurious high-power peaks that appear only in `zg` or only in `zr`, or disagree completely between bands.
  2. Genuine short-period variables (e.g., `BV Cet`, or `P ≈ 0.1432 d` at `6.983 c/d`) being silently rejected because `zg` and `zr` lock onto a `1 d` or `2 d` sidereal beat alias, or because an overly wide `k = 7` diurnal mask (`±0.025 c/d`) swallows real frequencies.
- **Measured rate:** **790** single-band / period-disagreement alerts killed in Color #8 (`v1.1`) and **3,213** in Color #9 (**`4,003` total**). In Color #8 `v1.1`, switching to unaliased fine-grid Lomb–Scargle (`samples_per_peak=10` + 4-subsample alias duel over the `2,000+ d` ZTF baseline) also fixed `MS Peg` (`0.173667 d`), `3007183101043508608` (`0.173353 d`), and `3984115430179696128` (`0.186039 d`).
- **Recipe** (`is_diurnal_alias` and `_periods_agree` in [`wd_eclipse_math.py`](c008_100pc_wd_eclipse_sweep/src/wd_eclipse_math.py) and [`wd200_math.py`](c009_100_200pc_wd_eclipse_sweep/src/wd200_math.py)):
  ```python
  SIDEREAL_FREQ_INV_DAY = 1.002737909350795

  def is_diurnal_alias(f, tol=0.025, multipliers=(0.5, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0)):
      bad = np.zeros_like(f, dtype=bool)
      for k in multipliers:
          t_k = tol if k <= 4.0 else min(tol, 0.008)  # preserve e.g. P=0.1432 d (6.983 c/d)
          bad |= (np.abs(f - k) <= t_k) | (np.abs(f - k * SIDEREAL_FREQ_INV_DAY) <= t_k)
      return bad

  def _periods_agree(p1: float, p2: float, tol: float = 0.02) -> bool:
      if any(abs(p1 / p2 - r) / r <= tol for r in (1.0, 2.0, 0.5)):
          return True
      df = abs(1.0 / p1 - 1.0 / p2)
      return any(abs(df - k) <= tol or abs(df - k * SIDEREAL_FREQ_INV_DAY) <= tol for k in (1.0, 2.0))
  ```
- **Evidence & tests:** [`test_wd_eclipse_math.py`](c008_100pc_wd_eclipse_sweep/tests/test_wd_eclipse_math.py), [`test_wd200_math.py`](c009_100_200pc_wd_eclipse_sweep/tests/test_wd200_math.py).

---

### 5. Gaia DR3 Close PSF Blends (`≤ 6″`) & Bright-Star Halo Glare (`6″–30″`, Sirius-Like Wide Binaries)
- **What it looks like:** A white dwarf appears to eclipse, pulsate, or vary strongly in ZTF DR even though it is photometrically quiet.
- **Root cause:** ZTF's PSF blends neighbors inside `2.5″–6″`, and bright stars (`G = 7–14.5`) throw variable diffraction spikes and halo glare out to **`30″`**. Two dramatic cases we caught:
  - In Color #8, `Gaia DR3 6888046005595865472` mimicked a 61-minute variable WD until neighbor vetting exposed a `≤ 2.5″` blend with the known `DSCT|GDOR|SXPHE` pulsator `6888046005594685312`.
  - In Color #9, the **sole raw `ECLIPSE_STRONG` candidate** (`Gaia DR3 4124193765612826112`) turned out to be a `2.10″` Gaia DR3 blend.
- **Measured rate:** **287** alerts killed in Color #8 (`135` at `≤ 2.5″`, `51` in `2.5″–6″`, `101` in `6″–30″`) and **478** in Color #9 (`152` at `≤ 2.5″`, `95` in `2.5″–6″`, `231` in `6″–30″`) — **`765` total**.
- **Bonus astrophysical yield:** Checking parallax compatibility reveals **`220` physical Sirius-like wide binaries** (`68` in Color #8 `v1.1` + `152` in Color #9) where a bright companion sharing the white dwarf's parallax floods ZTF's aperture from `6″–30″` away.
- **Recipe** (`classify_bright_halo_contamination` in [`wd_eclipse_math.py`](c008_100pc_wd_eclipse_sweep/src/wd_eclipse_math.py) and [`wd200_math.py`](c009_100_200pc_wd_eclipse_sweep/src/wd200_math.py)):
  ```python
  def classify_bright_halo_contamination(wd_gmag: float, nb_sep_arcsec: float, nb_gmag: float) -> str:
      sep, dg = float(nb_sep_arcsec), float(wd_gmag - nb_gmag)
      if sep <= 2.5:
          return "GAIA_NEIGHBOR_BLEND_2P5ARC"
      if sep <= 6.0 and nb_gmag <= wd_gmag + 1.0:
          return "GAIA_WING_BLEND_6ARC"
      if sep <= 12.0 and nb_gmag <= 14.5 and dg >= 3.0:
          return "BRIGHT_STAR_HALO_GLARE_30ARC"
      if sep <= 20.0 and nb_gmag <= 12.5 and dg >= 4.0:
          return "BRIGHT_STAR_HALO_GLARE_30ARC"
      if sep <= 30.0 and nb_gmag <= 10.5 and dg >= 5.0:
          return "BRIGHT_STAR_HALO_GLARE_30ARC"
      return "CLEAN"
  ```
- **Evidence & tests:** [`fig4_artifact_traps_and_vsx_benchmark.png`](c008_100pc_wd_eclipse_sweep/figures/fig4_artifact_traps_and_vsx_benchmark.png), [`fig4_six_artifact_traps_forensics.png`](c009_100_200pc_wd_eclipse_sweep/figures/fig4_six_artifact_traps_forensics.png), [`test_wd_eclipse_math.py`](c008_100pc_wd_eclipse_sweep/tests/test_wd_eclipse_math.py).

---

### 6. Unclipped Photometry vs. Faint Gaussian Noise (`< 5σ`)
- **What it looks like:** Standard outlier-clipping pipelines (`3σ` clipping) silently delete the very eclipses (`+1.5` to `+3.0 mag` dips in Colors #1, #8, #9) and dwarf-nova outbursts (`-2` to `-5.5 mag` in Colors #6, #9) you want to discover. Conversely, keeping raw unclipped curves without a strict significance floor lets faint Gaussian scatter trigger thousands of fake alerts.
- **Measured rate:** Keeping `catflags == 0` strictly unclipped preserved all **6** deep-valley eclipsers in Color #1 and **299 / 300 (99.7%)** known CVs in Color #6, while explicit dual-band `5σ` thresholding cleanly eliminated **1,152** `< 5σ` faint Gaussian noise alerts (`496` C8 `v1.1` + `656` C9) and **527** low-significance residuals (`259` C8 `v1.1` + `268` C9).
- **Recipe:** Filter only on quality flags (`catflags == 0`, epoch-propagated match radius `≤ 2.0″`), never sigma-clip the flux, and require dual-band `5σ` photometric excursions (`y_rel >= 0.35` and `y_rel / raw_err >= 5.0` for dips) alongside `chi2_red` / `chi2_red_trim`.
- **Evidence & tests:** [`phase2_report.md`](c001_hr_valley_eclipsers/reports/phase2_report.md), [`color8_final_report.md`](c008_100pc_wd_eclipse_sweep/reports/color8_final_report.md), [`test_ztf_analysis.py`](c001_hr_valley_eclipsers/tests/test_ztf_analysis.py).

---

### 7. Gaia DR3 `in_qso_candidates` Blue-CV Mimic Trap
- **What it looks like:** Automated stellar/variable vetting pipelines blindly exclude rows with `in_qso_candidates = True` to avoid extragalactic quasar contamination.
- **Root cause:** Hot, blue accretion disks around Cataclysmic Variables (CVs) mimic QSO optical colors in Gaia DR3's classifier.
- **Measured rate:** In Color #6 (`d ≤ 500 pc` Gaia DR3 ML CVs), **`192 / 437`** candidates carry `in_qso_candidates = True`, including **`162 / 300` (54.0%) of confirmed ground-truth CVs** from Ritter & Kolb / AAVSO VSX! Blindly dropping that flag discards more than half of real nearby CVs.
- **Recipe:** **Never** discard nearby variable/WD/CV candidates on `in_qso_candidates` alone. Validate stellar nature with `parallax / parallax_error >= 5`, proper motion, Legacy Survey morphology (`type == 'PSF'`), and unclipped ZTF variability.
- **Evidence & tests:** [`fig4_contaminants_and_benchmark.png`](c006_gaia_cv_vetting/figures/fig4_contaminants_and_benchmark.png), [`color6_final_report.md`](c006_gaia_cv_vetting/reports/color6_final_report.md), [`test_cv_vetting_math.py`](c006_gaia_cv_vetting/tests/test_cv_vetting_math.py).

---

### 8. ESA Gaia DR3 TAP Silent Sync Truncation (`8,193` Rows) & Unvetted VSX Auto-Copies
- **Two database-level pitfalls that silently corrupt "complete" samples and benchmarks:**
  1. **Silent synchronous TAP truncation:** In Color #9, ESA Gaia DR3 TAP synchronous queries returned `408`/`503` instability and silently truncated two declination slices at **`8,193` rows**, returning **`34,250`** white dwarfs instead of the true **`42,231`**! Similarly, completing all 18 declination slices of ESA Gaia DR3 `100 pc` WDs in `c002 v1.1` expanded the parent census to **`22,932` WDs** (`4,406` cool clean) and `c008 v1.1` from `11,391` to **`14,350` ZTF-visible WDs**.
     - **Recipe:** Split large queries into smaller declination bands and assert exact completeness on every slice:
       ```python
       expected_n = run_adql_count(f"SELECT COUNT(*) FROM ... WHERE {slice_clause}")
       df_slice = run_adql_sync(f"SELECT ... FROM ... WHERE {slice_clause}")
       assert len(df_slice) == expected_n, f"Silent TAP truncation: {len(df_slice)} != {expected_n}"
       ```
  2. **Circular "ground truth" in AAVSO VSX:** Bulk automated imports labeled `"Gaia DR3 ..."` in VSX are **unvetted ML copies**, not independent human confirmations:
     - **Color #5 (High-lat Gaia ML YSOs):** **`517 / 533` (97.0%)** in VSX are unvetted `"Gaia DR3 ..."` auto-copies.
     - **Color #7 (Gaia ML Symbiotic Stars):** **`124 / 302` (41.1%)** are unvetted Gaia auto-copies.
     - **Color #6 (Gaia ML CVs):** **`44 / 437`** are unvetted Gaia auto-copies.
     - **Recipe:** Always split VSX matches into `VSX_GAIA_AUTO` (name starts with `"Gaia DR3"`) vs. independent human/survey entries before computing precision/recall benchmarks.
- **Evidence & tests:** [`color5_final_report.md`](c005_highlat_yso_vetting/reports/color5_final_report.md), [`color7_final_report.md`](c007_gaia_syst_vetting/reports/color7_final_report.md), [`color9_final_report.md`](c009_100_200pc_wd_eclipse_sweep/reports/color9_final_report.md).

---

### 9. WISE `W3` (`12 µm`) Beam Blending & Unseen Background Centroid Shifts
- **What it looks like:** Main-sequence M dwarfs or high-latitude YSO candidates exhibit dramatic mid-IR (`W3`, `12 µm`) excesses suggesting extreme planetary-collision debris disks or protoplanetary disks.
- **Root cause:** WISE's `W3` PSF has a ~6.5″ beam; background galaxies or faint red neighbors inside the beam pour thermal IR flux straight onto the foreground star. Even when optical/NIR images look clean, an unseen dusty galaxy can pull the `W3` photocenter several arcseconds away.
- **Measured rate:**
  - **Color #4 (Theissen & West 2017, `N = 584`):** **`352 / 584` (60.3%)** are optical/Tractor galaxy or neighbor blends, and another **`23 / 584` (3.9%)** fail direct epoch-2010.4 `unWISE W3` sub-pixel centroiding (`offset > 2.0″` and `> 4σ`; median `3.63″`, max `9.0″`).
  - **Color #5 (High-lat Gaia ML YSOs):** `6` Phase-1 disk candidates rejected in Phase 2 (`4` shifted `unWISE W3` centroids at `4.60″–9.89″` / `> 4σ`, plus `2` centered at `1.02″` and `1.84″` that failed `w3_img_snr < 2.5`).
  - **Positive-control calibration:** Across **`11 / 11`** real Upper Sco M-dwarf disk hosts (Luhman & Mamajek 2012), every measured `unWISE W3` centroid sits within **`≤ 1.4″`** of the epoch-propagated Gaia DR3 position (median **`0.22″`**, `0` above `2.0″`).
- **Recipe:** Cross-match **DESI Legacy Survey DR10-South + DR9-North Tractor** forced photometry to flag galaxies/neighbors inside the beam, then propagate Gaia DR3 coordinates to **epoch 2010.4** and measure direct `unWISE W3` sub-pixel centroid offsets; reject shifts with `offset > 2.0″` **and** `offset / sigma > 4.0`.
- **Evidence & tests:** [`fig2_w3_centroid_calibration.png`](c004_debris_disk_vetting/figures/fig2_w3_centroid_calibration.png), [`fig4_cutout_gallery.png`](c004_debris_disk_vetting/figures/fig4_cutout_gallery.png), [`test_debris_vetting_math.py`](c004_debris_disk_vetting/tests/test_debris_vetting_math.py).

---

### 10. PostgreSQL `NaN >= 3.0`, Blazar High-`RUWE` Proper Motions & `redrock` White-Dwarf Mislabels
- **Three cross-survey surprises uncovered in Color #10 (`N = 2,279` Gaia DR3 `vari_agn` astrometric outliers):**
  1. **PostgreSQL IEEE-754 `NaN >= 3.0 -> TRUE` trap:** Querying `parallax_over_error >= 3.0` on NOIRLab Astro Data Lab TAP returned **`224` extra 2-parameter Gaia rows** containing `NaN` (inflating `2,279 → 2,503`). Always add finite upper bounds (`< 1e9`) in SQL and re-filter with `np.isfinite(...)` in Python.
  2. **Famous blazars with bogus Gaia DR3 proper motions & AGN outburst mimicry:** **`MRK 501`** (`pm = 13.17σ`, `RUWE = 2.94`), **`MRK 421`** (`pm = 5.00σ`), and **`NGC 1275`** (`pm = 4.50σ`, `RUWE = 1.64`) exhibit spurious proper motions from host-galaxy/jet centroid jitter, while normal `0.9–1.1 mag` AGN red-noise brightening mimics `ERUPTIVE_OR_HIGH_AMP_BURSTER` CV outbursts. Require `RUWE < 1.4` and never treat stochastic brightening alone as stellar proof inside an AGN catalog.
  3. **Featureless WD labeled `QSO` by *both* Gaia DR3 & DESI `redrock`:** **`Gaia DR3 2534988314843345536`** (`141 pc`, `plx = 22.83σ`, `pm = 135.40σ`, `RUWE = 1.005`, `M_G = 13.37`, `863` flat ZTF epochs) sits cleanly inside the WD cooling sequence yet carries Gaia **`QSOC z = 5.45`** (`DSC = whitedwarf`) and **`DESI z = 1.569`**, `zwarn = 0` (`0.131″` superposition alternative). In `c010 v1.1`, proper-motion significance also uses the full 2D Gaia covariance matrix **`Q = μᵀ C⁻¹ μ`** (`pmra_pmdec_corr`). Always cross-check `redrock` QSOs against clean-`RUWE` high-significance parallax/PM + absolute magnitude `M_G`!
- **Evidence & tests:** [`fig4_desi_blind_benchmark_and_traps.png`](c010_gaia_agn_interlopers/figures/fig4_desi_blind_benchmark_and_traps.png), [`color10_final_report.md`](c010_gaia_agn_interlopers/reports/color10_final_report.md), [`test_agn_interloper_math.py`](c010_gaia_agn_interlopers/tests/test_agn_interloper_math.py).

### 11. `pd.DataFrame.iterrows()` / `pd.to_numeric` Silent `float64` Rounding of 19-Digit Gaia DR3 `source_id`s
- **What it looks like:** Exact joins on Gaia DR3 `source_id` silently drop ~50% of matches, and neighbor-cone self-exclusion (`nb_sid != sid0`) fails so stars flag **themselves** as `≤ 2.5″` blends at `sep = 0.00″`.
- **Root cause:** IEEE-754 `float64` has only 53 bits of significand (~15–17 decimal digits), while Gaia DR3 `source_id` values have 19 decimal digits. On any **all-numeric** DataFrame, `pd.DataFrame.iterrows()` upcasts every row Series to `dtype=float64`, silently rounding `1840121906966587520 → 1840121906966587392`. Likewise, `pd.to_numeric(str_series, errors="coerce")` passes strings through `float64` whenever any entry is blank/`NaN`.
- **Measured impact:** Caught pre-run in Color #11 (`VizieR I/355/gaiadr3` dropped from `3,198/3,199` down to `1,458/3,199`, and `1,664` stars self-matched at `sep = 0.0″`). An exhaustive audit confirmed primary `source_id` **100% intact** across all catalogs (`0` self-matches), and the `c001 v1.2` / `c002`–`c010 v1.1` upgrades repaired **every nullable secondary ID column** previously serialized as `float64` (`c002` `ref_id`, `c008`/`c009` `brightest_halo_sid` [`553/553` in C9], `c010` `desi_targetid` [`67` rows] & `ls_id` [`982` rows]).
- **Recipe** (`_parse_source_id_series` in [`step1_fetch_catalogs.py`](c011_gaia_compact_companions/src/step1_fetch_catalogs.py)):
  ```python
  def _parse_source_id_series(series: pd.Series) -> pd.Series:
      out = []
      for v in series.tolist():
          if isinstance(v, (int, np.integer)):
              out.append(int(v))
          else:
              s = "" if v is None else str(v).strip()
              out.append(int(s) if s and s.lstrip("-").isdigit() else -1)
      return pd.Series(out, index=series.index, dtype=np.int64)
  # Always read CSVs with dtype={"source_id": str} and iterate with zip()/itertuples(), never iterrows().
  # In neighbor/halo joins, assert int((out["halo_nb_sep_arcsec"] < 0.02).sum()) == 0.
  ```

### 12. Heteroscedastic `1/magerr²` Deep-Eclipse Crushing in BLS/FFT & Rational Diurnal/Lunar Aliases
- **What it looks like:** Textbook 2–3 mag eclipsing white dwarfs (like `CSS J1411+2009` or `ZTF J0038+2030`) either collapse to weak `SNR ~ 28` detections or lock onto wrong beat periods in standard inverse-variance-weighted `BoxLeastSquares`, while `48,487`-star blind searches flood with fake periods at `0.665 d` (`2/3 d`), `2.995 d` (`3 d`), and `1.035 d` (`1 ± 1/29.53 d`).
- **Root cause:** At the bottom of a deep white-dwarf eclipse, the star drops 2–3.6 mag fainter so its reported `magerr` inflates ~10×, cutting `1/magerr²` weights by **~100×** right inside the eclipse you are trying to detect! Meanwhile, ZTF's nightly + lunar cadence generates sharp rational diurnal and synodic aliases outside integer `1..8 c/d`.
- **Measured impact (Color #12, `N = 48,487` cached `0–200 pc` WDs with real `pmra, pmdec`):** Switching to homoscedastic quiescent `med_dy = median(dy)` weighting + `105,000`-period dense BLS + sub-harmonic RFFT refinement + multi-peak `snr_lono` selection boosted **`CSS J1411+2009`** from `SNR = 29.5` (wrong `P = 1.218 d`) to **`SNR = 156.2`** (`P = 0.084533 d`, **exact to 6 digits**, `14` nights, `LONO = 147.7`), and recovered **7/8** real eclipsing WD positive controls (`NZ Boo` `SNR = 749.3`, `IY UMa` `518.2`, `ZTF J0038` `106.2`, `MGAB-V1142` `53.1`, `MGAB-V3445` `29.0`, `MGAB-V3780` `84.9` at `3×`; `WD 1856+534 b` falls outside the `≤ 1 d` / `q = 0.004` regime). Adding rational (`1/6, 1/5, 1/4, 1/3, 2/3, 4/3, 3/2, 5/3, 5/2, 10/3`) and lunar synodic (`1, 2 ± 1/29.5306 c/d`) masks plus Baluev Look-Elsewhere `log10(FAP) < -6.0` and `P ≤ 1 d` / `n_in ≥ 4` dual-band gates eliminated all 2-point clipped glitches, `5.984 d` aliases, and low-`N` LS noise peaks.
- **Recipe** (`analyze_wd_ultrashort` & `is_diurnal_alias` in [`wd_bls_math.py`](c012_wd_ultrashort_bls_sweep/src/wd_bls_math.py)):
  ```python
  sigma = max(float(np.median(dy)), 0.015)
  dy_hom = np.full_like(y_rel, sigma)
  bls = BoxLeastSquares(t, -np.clip(y_rel, -0.5, 4.0), dy_hom)
  # Score top multi-band peaks by (is_multi_night, snr_lono, bls_snr) instead of raw snr alone!
  ```

### 13. `pandas.read_csv()` Silent `"NA"` → `NaN` Corruption of AAVSO VSX Classical Novae
- **What it looks like:** Confirmed fast classical novae (`Type = "NA"` in AAVSO VSX) silently turn into missing `NaN` labels when loading VSX TSV or CSV files with default `pandas.read_csv()`.
- **Measured impact (Color #13, `N = 153` all-sky Gaia DR3 ML RCBs):** **`V5667 Sgr`** (`Gaia DR3 4064698332508537728`) and **`V5933 Sgr`** (`Gaia DR3 4064156754278144128`) retained `,NA,` intact in raw `vsx_rcb_matches.csv` yet loaded as `NaN` under default `pandas` settings, miscounting real classical novae as unclassified!
- **Recipe:** Always disable pandas default NA strings when reading astronomical classification columns:
  ```python
  df = pd.read_csv(path, dtype={"vsx_type": str}, keep_default_na=False, na_values=["", "null", "NULL", "nan", "NaN"])
  ```

### 14. ZTF Fortnightly Lunar Beat Alias (`1 − 2/P_syn = 1.0726 d`) & Sparse-BLS Flat-Core Contradictions
- **What it looks like:** Blind `1–15 d` dual-band `RFFT+LS` searches suddenly pile up around **`P ≈ 1.0726 d` (`f = 0.9323 c/d`)** with extreme Baluev significance (`log₁₀FAP < -10`), while narrow `5.8–28.8 min` Dip-Pair BLS searches return high-LONO "transits" formed by aligning 2–3 random faint glitches even though quiescent `~0.00 mag` points sit dead-center inside mid-transit!
- **Root cause:** ZTF observes predominantly around dark/gray lunar phases, creating a sharp **fortnightly beat** with the solar day at `f = 1 − 2/29.530588 = 0.93227 c/d`. Separately, sparse BLS objectives evaluate average depth inside the box and can score high even when a single flat frame inside the core proves the star was *not* eclipsing at that epoch.
- **Measured impact (Color #15, `N = 48,487` `0–200 pc` WDs):** **`146 / 357` (40.9%)** of raw dual-band `LS` (`FAP ≤ 10⁻⁶`) detections piled onto `1.0726 d` (**`179`** total inside extended lunar/rational aliases), and raw transit-core vetting caught **`415`** stars with flat `~0.00 mag` points directly inside the `±0.30 × dur` core contradicting the BLS dip.
- **Recipe** (`is_extended_long_period_alias` & `vet_candidate_lightcurve` in [`wd_exoplanet_math.py`](c015_wd_exoplanet_transit_sweep/src/wd_exoplanet_math.py)):
  ```python
  lunar_f = 1.0 / 29.530588
  for k in (1, 2, 3, 4):
      bad |= (np.abs(f - (1.0 - k * lunar_f)) <= 0.005) | (np.abs(f - (f_sid - k * lunar_f)) <= 0.005)
  # Veto any transit model contradicted by a flat quiescent frame in the central ±0.30 * dur core:
  core = np.abs(phase) <= 0.30 * dur_d
  n_flat_core = int(np.sum(core & (y_rel < max(0.10, 0.25 * depth_mag))))
  ```
- **Evidence & tests:** [`fig2_transit_purity_and_lunar_alias.png`](c015_wd_exoplanet_transit_sweep/figures/fig2_transit_purity_and_lunar_alias.png), [`c015_final_report.md`](c015_wd_exoplanet_transit_sweep/reports/c015_final_report.md), [`test_wd_exoplanet_math.py`](c015_wd_exoplanet_transit_sweep/tests/test_wd_exoplanet_math.py).

### 15. ZTF `k ± m/P_syn` Lunar-Diurnal Beat Forest (`0.508 d` & `0.964 d`) & `48–50 c/d` Sidebands
- **What it looks like:** Across bright targets (`median G = 16.09`), dozens of independent stars suddenly report extreme, dual-band-confirmed, Leave-One-Night-Out-surviving (`LONO log₁₀FAP = -50 to -94`) low-amplitude (`~0.01 mag`) periodicities piled right at **`P ≈ 0.50826 d` (`f ≈ 1.9675 c/d` ≈ `2 - 1/P_syn`)** and **`P ≈ 0.96386 d` (`f ≈ 1.0375 c/d` ≈ `f_sid + 1/P_syn`)**, plus secondary solar-harmonic sidebands at **`48–50 c/d` (`1728–1800 s`)** masquerading as rapid `sdBV_p` pulsators!
- **Root cause:** Bright-moon sky background modulates ZTF `zg` and `zr` coherently over 6 years, injecting both `+` and `-` lunar sidebands around solar and sidereal diurnal harmonics `k · (1.0 or f_sid) ± m / P_syn`. Masking only `1 - k/P_syn` (Trap #14) misses `1 + m/P_syn`, `2 - 1/P_syn`, `3 - 1/P_syn`, etc.
- **Measured impact (Color #16, `N = 5,226` confirmed hot subdwarfs):** Extending `is_orbital_alias` to both `+` and `-` lunar beats cleanly eliminated **`163`** dual-band bright-moon artifacts (`BLIND_FP_LUNAR_BEAT_FOREST`) in Phase 2, and guarding Engine A against stronger low-frequency peaks (`orb_fap < puls_fap - 2.0`) removed **4/4** fake `48–50 c/d` `sdBV_p` sidebands while preserving **`HS 0702+6043` (`DW Lyn`, `457.28 s`, `LONO = -19.8`)**.
- **Recipe** (`is_orbital_alias` & `classify_hotsd_candidate` in [`hotsd_math.py`](c016_hotsd_compact_binaries/src/hotsd_math.py)):
  ```python
  lunar_f = 1.0 / 29.530588
  for m in (1, 2, 3, 4):
      tol_m = 0.0065 if m <= 2 else 0.0055
      for base in (1.0, SIDEREAL_FREQ_INV_DAY):
          bad |= (np.abs(f - (base - m * lunar_f)) <= tol_m) | (np.abs(f - (base + m * lunar_f)) <= tol_m)
  for m in (1, 2):
      for k in range(2, 11):
          for base in (float(k), k * SIDEREAL_FREQ_INV_DAY):
              bad |= (np.abs(f - (base - m * lunar_f)) <= 0.0065) | (np.abs(f - (base + m * lunar_f)) <= 0.0065)
  ```
- **Evidence & tests:** [`fig1_hotsd_5bucket_and_traps.png`](c016_hotsd_compact_binaries/figures/fig1_hotsd_5bucket_and_traps.png), [`c016_final_report.md`](c016_hotsd_compact_binaries/reports/c016_final_report.md), [`test_hotsd_math.py`](c016_hotsd_compact_binaries/tests/test_hotsd_math.py).

### 16. Hierarchical Triples, RVS Period Aliases & Luminous-Giant Glare Impostors (`860 nm`) in Gaia DR3 High-`f(M)` `SB1` Orbits
- **What it looks like:** High-mass-function (`f(M) ≥ 0.15 M☉`) Gaia DR3 `SB1` spectroscopic orbits advertise large minimum companion masses (`M₂,min = 2.3–8.5 M☉`), yet multi-survey vetting exposes **four** distinct compact-remnant impostors: (a) a clean ZTF eclipsing/ellipsoidal period (`0.5–5 d`) completely incompatible with a `30–1,000 d` Gaia RVS orbit (hierarchical triple); (b) a `2×/3×`/diurnal alias between `P_Gaia` and `P_ZTF`; (c) unexplained astrometric `RUWE ≥ 1.6` with tiny predicted inner wobble (`< 0.15 mas`) on a short-period orbit; and (d) the classic **LB-1 / HR 6819 luminous-giant glare trap**, where a `3–7 M☉` cool supergiant/giant hides a normal hot B/A main-sequence companion inside its glare — **much worse in Gaia's RVS band (`860 nm`) than bolometrically**, because hot B/A stars emit far less near-IR flux than cool giants.
- **Root cause:** Single-lined RVS orbits measure only the brightest star's reflex motion near `860 nm`; they cannot detect an inner binary orbiting the companion (even an unresolved `MS+MS` inner pair is `~8×` fainter than a single star of the same total mass), a faint MS star outshone by a bright giant at `860 nm`, missing FLAME parameters (`L₁`/`M₁`/`Teff`), or a `plx ≤ 0.1 mas` cutoff that mislabels `10 kpc` supergiants (`M_G,0 < -5`) as `1.20 M☉` giants.
- **Measured impact (Color #17, `N = 7,458` high-`f(M)` `SB1`/`SB1C`):** Caught **`113`** hierarchical triples, **`12`** Gaia-vs-ZTF period aliases, and **`4`** high-`RUWE` astrometric triples, while the Planck **RVS `860 nm` `F₂,MS / F₁(860 nm) < 0.50`** veto demoted **`121`** massive luminous giants out of the dormant-remnant bucket (including `OSU_BHBinaries` targets `461251282546634496`: `L₂/L₁_bol = 0.61 → F₂/F₁_860nm = 0.091` and `527155253604491392`: `1.41 → 0.466`), sharpening Bucket 1 to **`13` candidates** (**`10`** unlisted, **`8`** FLAME-verified, **`7`** strictly ruling out a *single* MS companion at `860 nm` vs. `13` bolometric; `4` no-FLAME evolved hosts separated into `NO_FLAME_UNCONSTRAINED`), with **`19/19` (`100.0%`)** independent VSX `EA` and **`30/32` (`93.8%`)** `EA/EB/EW/E` eclipsers excluded.
- **Recipe** (`planck_ratio_860nm`, `estimate_primary_parameters`, & `classify_sb1_candidate` in [`sb1_dark_math.py`](c017_gaia_sb1_dark_companions/src/sb1_dark_math.py)):
  - Compare `P_Gaia` directly against blind ZTF `RFFT+LS` and `45k`+Dip-Pair `BLS` periods (`EXACT_1X_MATCH`, `ELLIPSOIDAL_2X_MATCH`, alias vs. `INCOMPATIBLE_TRIPLE_OR_SPURIOUS`).
  - Keep distant high-S/N parallaxes (`plx > 0.02 mas`, `S/N ≥ 3.0`) and scale missing supergiant masses (`L₁ ≥ 200 L☉, Teff ≥ 5500 K`) via `(L₁/20)^0.28`.
  - Gate evolved hosts on **RVS `860 nm` Planck flux ratio `F₂,MS(M₂,min, -1σ) / F₁(860 nm) ≥ 0.50`**; route lower-ratio giants to `BLIND_LUMINOUS_GIANT_CAN_HIDE_MS_COMPANION` and separate no-FLAME evolved hosts into `BLIND_DORMANT_BH_OR_NS_NO_FLAME_UNCONSTRAINED`.
  - Always state the **hierarchical inner-binary (`MS+MS`) caveat** alongside any "single MS ruled out" claim.
- **Evidence & tests:** [`fig1_sb1_5bucket_and_rvs_traps.png`](c017_gaia_sb1_dark_companions/figures/fig1_sb1_5bucket_and_rvs_traps.png), [`fig3_top_dark_remnants_and_eclipsing_triples.png`](c017_gaia_sb1_dark_companions/figures/fig3_top_dark_remnants_and_eclipsing_triples.png), [`c017_final_report.md`](c017_gaia_sb1_dark_companions/reports/c017_final_report.md), [`test_sb1_dark_math.py`](c017_gaia_sb1_dark_companions/tests/test_sb1_dark_math.py).

### 17. Inverted-Duty-Cycle BLS Outburst Complements & ZTF `85 s` Dither Dead-Pixel Dropouts
- **What it looks like:** On faint (`G = 18.5–20`) or sparsely sampled white dwarfs, blind ultra-short BLS searches pile fake `LONO = 10–26` "eclipses" at **`P = 5.0–5.8 min`** (`dur = 3.69 min`, placing `78%–95%` of quiescent frames *in eclipse* and a few bright/outburst frames *out of eclipse*, e.g. `ASASSN-18fk` `40/51`, `3541573922829198080` `36/41`). Separately, in high-cadence ZTF fields, back-to-back `~85 s` dithered exposures shift stars onto/off unflagged dead pixels (`+0.44 to +1.55 mag` dropouts returning to `+0.01 mag` `< 90 s` later), which `60,000`-period Dip-Pair BLS aligns across 3 isolated nights (`LONO = 30–89`, `near_dip4_frac = 0.30`).
- **Root cause:** `BoxLeastSquares` maximizes box SNR regardless of duty cycle `q = dur / P` (so `q = 0.70` matches the complement of rare bright spikes), while unflagged dead-pixel dropouts survive `catflags == 0`.
- **Measured impact (Color #18, `N = 58,109` `200–400 pc` WDs):** Vetoed **`165`** inverted-duty-cycle boxes and `85 s` dither-dropout artifacts while rescuing total `2.3–3.8 mag` WD eclipses (`CSS09797`, `SDSS J011009.09+132616.1`, `SDSS J105756.93+130703.5`), lifting blind independent VSX `EA/EB/EW/E` recovery to **`23/31` (`74.2%`)**, blindly recovering `ZTF22aanygxe`, and isolating **`6` unlisted coherent multi-exposure debris dippers**.
- **Recipe** (`audit_dip5_dither_consistency` & `classify_wd400_candidate` in [`wd400_mega_math.py`](c018_wd_200_400pc_megasweep/src/wd400_mega_math.py)):
  - Enforce `dur / P ≤ 0.20` and `n_in / n_ztf ≤ 0.25` for sub-day eclipses (`dur / P ≤ 0.15` for `1.025–30 d` transits).
  - Require `near_dip4_frac ≥ 0.50` (`n_nights ≥ 4`) or `≥ 0.65` (`n_nights == 3, LONO ≥ 14.5, n_dip5_near ≥ 1`) for `1.025–30 d` transits.
  - For aperiodic debris dippers, require `0` back-to-back `≤ 4 min` revert-to-quiescence contradictions and `≥ 2` multi-exposure `≤ 30 min` confirmations.
- **Evidence & tests:** [`fig1_wd400_5bucket_and_16traps.png`](c018_wd_200_400pc_megasweep/figures/fig1_wd400_5bucket_and_16traps.png), [`fig3_top_discoveries_phase_showcase.png`](c018_wd_200_400pc_megasweep/figures/fig3_top_discoveries_phase_showcase.png), [`c018_final_report.md`](c018_wd_200_400pc_megasweep/reports/c018_final_report.md), [`test_wd400_mega_math.py`](c018_wd_200_400pc_megasweep/tests/test_wd400_mega_math.py).

### 18. Sparse Multi-Night Look-Elsewhere Chance Alignment in `1–30 d` Dip-Pair BLS
- **What it looks like:** Across tens of thousands of sparsely sampled white dwarfs (`thousands` having `≥ 3` isolated `4σ` dip nights over 6 years), a dense `1.025–30 d` Dip-Pair BLS search easily finds a period that aligns 3 random real dip nights inside a `~5.8–28.8 min` box with **zero flat quiescent frames inside the central `±0.30 × dur` core** — passing Trap #14's flat-core veto purely by geometric chance.
- **Root cause:** Searching `O(10⁴–10⁵)` pairwise trial periods on only 3–10 discrete dip epochs creates a severe look-elsewhere effect when the only rejection test is "no flat frame landed in the tiny core phase window."
- **Measured impact (Color #18, `N = 58,109` `200–400 pc` WDs; Color #19, `N = 26,955` Culpan+22 `hotsd`; Color #15 `v1.1`, `N = 48,487` `0–200 pc` WDs):** An exact 200-trial geometric permutation null test (randomly picking `k_dip` real nights from each star's observing cadence and searching for a period aligning `≥ n_nights_obs` of them with zero flat core) yielded a **median chance probability of `51.5%`** across `14` prior C18 `Gold`/`Silver` candidates (`12 / 14` rejected, `p_chance = 0.105–0.960`, leaving `4502791280167836416` at `10.5041 d` & `4609266096415573120` at `4.2413 d`, both `0/200`), a **median `4.3%`** across all `22` C19 long-period triggers tested across all `ng ≥ 3` (incl. `6` w/ `ng ≥ 5`; **`12 / 22` rejected**), a **median `89.3%`** across `966` flat-core-clean C15 `v1.1` triggers (**`182` demoted**, retiring `Gold`/`Silver` labels and leaving **`5`** candidate transits at `p_chance ≤ 0.05`), and **`179 / 664`** sparse `ng ≤ 4` triggers rejected in C20 (applied strictly to `ng ≤ 4` where the `≥ 3`-night null matches `n_nights_obs`).
- **Recipe** (`compute_longp_permutation_fap` in [`wd400_mega_math.py`](c018_wd_200_400pc_megasweep/src/wd400_mega_math.py)):
  - Preserve the exact zero-flat-core geometric criterion (no extra SNR or period-cap filters that artificially lower the null).
  - Across `n_trials = 200` random draws of `n_dip4_nights` distinct observing nights from the star's real ZTF cadence, measure the fraction of trials that yield a valid `≥ 3`-night alignment with zero flat frames inside `±0.30 × dur`.
  - Reject any candidate with `long_bls_perm_fap > 0.05` as `BLIND_FP_CHANCE_DIP_ALIGNMENT`.
- **Evidence & tests:** [`fig3_top_discoveries_phase_showcase.png`](c018_wd_200_400pc_megasweep/figures/fig3_top_discoveries_phase_showcase.png), [`c018_final_report.md`](c018_wd_200_400pc_megasweep/reports/c018_final_report.md), [`test_wd400_mega_math.py`](c018_wd_200_400pc_megasweep/tests/test_wd400_mega_math.py).

### 19. Hidden `REJECTED`/`SB2` Flags Absent from `gaiadr4.vari_planetary_transit` & `vari_eclipsing_binary` Overlap
- **What it looks like:** Researchers querying `gaiadr4.vari_planetary_transit` directly (`1,007` rows) receive transit ephemerides with no `comments` column, while Gaia DR4's parent catalog `gaiadr4.gaia_exoplanet_candidates` (`9,595` rows / `9,581` unique hosts; `14` dual-entry hosts) silently marks `8.6%` of those exact transits as `REJECTED` and flags `SB2`/`SPURIOUS` stars (including `Gaia-3` = `Gaia-ASOI-00001`). Separately, `gaiadr4.gaia_exoplanet_candidates` contains `21` unique hosts overlapping official `gaiadr4.vari_eclipsing_binary`, uses `ref_epoch = 2017.5` (not DR3's `2016.0`), stores `transit_depth` in `mmag`, and stores `transit_reference_time` in `BJD_TCB - 2455197.5`.
- **Measured impact (Color #20, `N = 9,595` rows / `9,581` hosts):** **`87 / 1,007` (`8.6%`)** hidden `REJECTED` transits + **`26` `SB2`, `1` `SB2?`, `3` `SPURIOUS` (incl. `Gaia-3`), `1` `DIB`, `1` `SIB`** (`119` comment-vetoed rows total) + **`21` unique hosts** overlapping `gaiadr4.vari_eclipsing_binary` (`CO Ant`, `VZ Cep`, `NSVS 5923209`, `NSVS 3947988`, `V0873 Per`, `WASP-121`, plus `2` `REJECTED` TROIs).
- **Recipe** (`parse_dr4_comment_veto`, `tcb_offset_to_bjd_tdb`, & `mjd_to_bjd_tdb` in [`dr4_exo_math.py`](c020_dr4_exoplanet_transit_vetting/src/dr4_exo_math.py)):
  - Always join `gaiadr4.gaia_exoplanet_candidates.comments` and `gaiadr4.vari_eclipsing_binary` before analyzing `vari_planetary_transit`.
  - Propagate DR4 coordinates from **`ref_epoch = 2017.5`** (`MJD = 57936.375`), scale `transit_depth` from **`mmag`**, and transform `BJD_TCB - 2455197.5 → BJD_TDB`.
  - Use **always-median** forced/BLS depth estimation, **night-aware correlated-noise + MAD error bars** for odd/even & `zg`/`zr` chromaticity (`≥ 3` pts on `≥ 2` nights per arm), **median + multi-night (`≥ 2`) + LONO** secondary-eclipse scanning (`90 → 1` false alarms), **`2× P_Gaia` half-period rescue** (rescues `TOI-5661 b`: `1.41641 → 2.83282 d`), and **never** apply `SAT_DEEP_EB` at `G < 12.6` (saturation dropouts).
  - Note: `Gaia-3` (`HIP 66074`) is an RV-confirmed eccentric planet (Sozzetti et al. 2023) whose DR3 astrometric orbit was tagged `SPURIOUS` by ESA in DR4.
- **Evidence & tests:** [`fig1_dr4_exo_5bucket_and_trap19.png`](c020_dr4_exoplanet_transit_vetting/figures/fig1_dr4_exo_5bucket_and_trap19.png), [`c020_final_report.md`](c020_dr4_exoplanet_transit_vetting/reports/c020_final_report.md), [`test_dr4_exo_math.py`](c020_dr4_exoplanet_transit_vetting/tests/test_dr4_exo_math.py).

### 20. Unrefuted LPV Photocenter-Jitter, Luminous-Host Glare, WISE `W1 < 7.0` Saturation, Unconstrained-Mass & `e → 0.99` Impostors Inside `gaiadr4.bh_two_body_orbit` (+ Negative `fluxratio` & ESA TAP UTF-8/`³ Cas`)
- **What it looks like:** Filtering `gaiadr4.bh_two_body_orbit WHERE refute_reason IS NULL` (`55 / 126` rows, Confidence Levels 1 & 2) still admits: (i) **`8`** confirmed/multi-flag LPV, `RVB` (`FY Car`), `ACYG`, `PVTELI`, and `EC` impostors; (ii) **`20`** systems needing spectroscopic follow-up — glare-ambiguous hosts (`F₂/F₁ < 1.0`, or `< 3.0` for luminous `M_G,0 < 0` stars incl. hot B-stars `BHOI-039`/`059` in the LB-1/HR 6819 regime and giants `BHOI-065`/`126`), **WISE profile-fit saturated giants (`W1 < 7.0 mag` or intra-visit IQR ≥ `0.30 mag`)** such as `Gaia-BHOI-096` (`W1 = 3.25`, `IQR = 0.46 mag`) and `Gaia-BHOI-109` (`W1 = 5.08`, `IQR = 0.53 mag`, artificial `ΔW1 = 1.06 mag` scatter that mimics LPV variability!), unconstrained-mass (`m2_lower = NaN`) stars, clean mass-gap M-dwarf binary **`Gaia-BHOI-099`** (`1.97 M☉`), and modest-amplitude Gaia-flagged LPVs (notably Level-1 **`Gaia-BH15`**: `37.4 M☉` claimed around `M_G,0 = -3.16`, `F₂/F₁ = 2.33`, yet quiet in unsaturated NEOWISE `ΔW1 = 0.052 mag` & ZTF `0.098 mag`); and (iii) **`Gaia-BHOI-027`** (`e = 0.9895, significance = 5.35`). Simultaneously, genuine dark BHs legitimately carry slightly **negative MCMC `fluxratio` posteriors** around `0` (e.g. `Gaia-BH1`: `-0.101 [-0.227, +0.038]`; `Gaia-BH18`: `-0.077`), and ESA TAP `text/csv` responses omit `charset=utf-8` (turning `Müller-Horn` into `MÃ¼ller-Horn` under `resp.text`) while the live DB literally stores `'Be or ³ Cas'` (`U+00B3` instead of `γ`).
- **Measured impact (Color #21, `N = 126`):** **`8 / 55`** unrefuted orbits exposed as LPV/RVB/EB/Be impostors (Bucket 4), **`20 / 55`** glare/WISE-saturated/unconstrained/mass-gap/modest-amp-LPV needing spectroscopy (Bucket 3), and **`1 / 55`** spurious `e = 0.990` artifact (Bucket 5), leaving **`26`** photometrically & glare-unvetoed `M₂,lower ≥ 3.0 M☉` dormant BH candidates (`12` ZTF-vetted: `9` ZTF+IR, `3` ZTF-only; `14` South/bright: `11` IR-vetted, `3` Gaia+glare-only; **all `F₂/F₁ ≥ 7.74`**, `K_Gaia/K₀` flags `BHOI-123` at `0.308` and backs `Gaia-BH15` at `0.984`). **`18 / 71`** official Level-3 refutations carry additional flags (**`7`** external incl. `BHOI-053` `3.43912 d`, `0/200` permutations, `p_est = 1/201` + **`11`** Gaia/glare-only), and **`8 / 8`** Gaia DR4 companion tables retrieved (`vari_summary = 58` rows via explicit scalar columns).
- **Recipe** (`repair_utf8_mojibake`, `compute_host_glare_and_roche_metrics`, `compute_neowise_bh_metrics` in [`dr4_bh_math.py`](c021_dr4_bh_candidates_vetting/src/dr4_bh_math.py)):
  - Always decode ESA TAP bytes via `resp.content.decode("utf-8")` and repair `'Be or ³ Cas' → 'Be or γ Cas'`.
  - Never reject a dark BH solely on a slightly negative `fluxratio` posterior (`[-0.25, +0.15]`); check `eccentricity >= 0.95` with low significance separately.
  - Cross-check all unrefuted BH orbits against `10.5-yr` NEOWISE-R (`sep ≤ 3.0"`, W2 UL-safe, sub-Nyquist `[366, 1000] d` LS, **`W1 < 7.0 mag` / `IQR ≥ 0.30 mag` saturation guard** blocking false LPV flags), unclipped ZTF DR, independent VSX (incl. `RV/RVA/RVB`), and dual-band **`585 nm` + `860 nm`** Planck glare tests requiring **`F₂/F₁ ≥ 1.0`** (`≥ 3.0` for luminous `M_G,0 < 0` hosts).
  - Never label stars with `< 6` clean unsaturated NEOWISE visits as `"IR vetted"`.
- **Evidence & tests:** [`fig1_dr4_bh_5bucket_and_trap20.png`](c021_dr4_bh_candidates_vetting/figures/fig1_dr4_bh_5bucket_and_trap20.png), [`fig3_clean_bhs_vs_impostors_lightcurves.png`](c021_dr4_bh_candidates_vetting/figures/fig3_clean_bhs_vs_impostors_lightcurves.png), [`test_dr4_bh_math.py`](c021_dr4_bh_candidates_vetting/tests/test_dr4_bh_math.py).

### 21. SNAD ZTF API `"mjd"` Double-Roemer Trap (`HMJD_UTC` Mistaken for Palomar Topocentric `MJD_UTC`)
- **What it looks like:** Published eclipse/transit `BJD_TDB` ephemerides derived from SNAD ZTF API light curves (`https://db.ztf.snad.space/api/v3/...`) show a smooth annual sinusoidal offset of **`260 s` median (up to `±492 s`, ~8.2 min)** against official IRSA ZTF DR light curves (`mjd` = topocentric Palomar `MJD_UTC`) or TESS/Gaia DR4 ephemerides — large enough to shift an entire ultra-compact white-dwarf eclipse out of phase (`Δφ > 0.25` for `P < 30 min`).
- **Root cause:** Despite naming the JSON field `"mjd"`, SNAD's ZTF DR mirror actually serves **mid-exposure Heliocentric Modified Julian Date (`HMJD_UTC = HJD_UTC − 2400000.5`)**, not topocentric `MJD_UTC`. Passing SNAD `"mjd"` into Astropy's `Time(t, format="mjd", scale="utc", location=Palomar).tdb + ltt_bary` **double-applies** the Earth-to-Sun Roemer light-travel time!
- **Measured impact:** Affected `BJD_TDB` epoch conversion in `c016 v1.0`, `c017 v1.0`, `c018 v1.0`, `c019 v1.0` draft, and `c020 v1.0` draft (by contrast, `c012`'s `step6_vsx_6wds_dossier.py` queries official **IRSA ZTF DR** directly and is unaffected). Neutralized across `c016 v1.1`, `c017 v1.1`, `c018 v1.1`, `c019 v1.0`, and `c020 v1.0`.
- **Recipe** (`hmjd_utc_to_bjd_tdb` implemented identically across `c016`–`c020`, exact to `< 10 ms`):
  ```python
  sc = SkyCoord(ra=ra_deg * u.deg, dec=dec_deg * u.deg, frame="icrs")
  tm_approx = Time(hmjd_utc, format="mjd", scale="utc", location=PALOMAR_LOC)
  ltt_helio0 = tm_approx.light_travel_time(sc, kind="heliocentric").to_value(u.day)
  tm_obs = Time(hmjd_utc - ltt_helio0, format="mjd", scale="utc", location=PALOMAR_LOC)
  bjd_tdb = tm_obs.tdb.jd + tm_obs.light_travel_time(sc, kind="barycentric").to_value(u.day)
  ```
- **Evidence & tests:** Verified by `test_hmjd_utc_to_bjd_tdb_eliminates_roemer_double_count` in [`test_hotsd_math.py`](c016_hotsd_compact_binaries/tests/test_hotsd_math.py), [`test_sb1_dark_math.py`](c017_gaia_sb1_dark_companions/tests/test_sb1_dark_math.py), [`test_wd400_mega_math.py`](c018_wd_200_400pc_megasweep/tests/test_wd400_mega_math.py), [`test_hotsd_cand_math.py`](c019_hotsd_candidates_megasweep/tests/test_hotsd_cand_math.py), and [`test_dr4_exo_math.py`](c020_dr4_exoplanet_transit_vetting/tests/test_dr4_exo_math.py).

### 22. Mixed Epoch Zero-Points (`5,197.50 d`), `in_gaia_source = False` Orphan, IEEE-754 `1-ULP` Pinned Errors & Inflated Astrometric `θ_E` Inside `gaiadr4.vari_microlensing`
- **What it looks like:** Across the `1,360` official Gaia DR4 gravitational microlensing events, naive SQL joins and posterior checks silently break in six compounding ways:
  1. **`in_gaia_source = False` orphan (`1 / 1,360`):** `source_id = 1821196872314044032` (`quality_flag = 8`, ZTF-visible at `dec = +17.5269°`) is absent from `gaiadr4.gaia_source` (`1,359` rows), `crowded_field_source` (`0`), and `gaiadr3.gaia_source` (`0`), existing **only** in `gaiadr4.all_source_astrometry` and `gaiadr4.all_source_photometry`. A naive `INNER JOIN gaiadr4.gaia_source` silently drops it, and a `LEFT JOIN` injects `NaN` coordinates that crash `TAP_UPLOAD` cones.
  2. **Mixed epoch zero-points (`5,197.50 d` = `14.23 yr`):** `paczynski0/1/2_tmax` are referenced to `BJD_TCB − 2455197.5`, whereas `paczynski2_t0_parallax` uses `JD_TCB − 2450000.0` (`paczynski2_t0_parallax − paczynski0_tmax == 5197.50 d` on all `1,360/1,360` rows).
  3. **Zero and IEEE-754 `1-ULP` (`4.3e-19` to `2.8e-17`) fake uncertainties:** Across all 7 Paczyński error columns, `[1e-8, 3e-4)` is completely empty (`0` rows), yet boundary-pinned parameters emit machine-epsilon roundoff instead of `0.0`. Among `1,150` rows with `π_E > 0`, **`819`** have exact `0.0` error and **`141` more** have `1-ULP` error (`< 1e-8`), totaling **`960 / 1,150 (83.5%)`** pinned — producing fake `π_E / σ_π_E ~ 10^16` if only `err > 0` is checked!
  4. **Unphysical and high-`χ²` astrometric Einstein radii (`θ_E`):** **`298 / 1,360 (21.9%)`** report `θ_E < 0`. Of **`380`** naive `θ_E / σ_θ_E ≥ 3.0` rows, **`318 (83.7%)`** fail clean vetting (`paczynski3_chi2_dof > 3.0`, up to `224.6`; negative source parallax; scan-angle artifacts; or `≤ 2.5″` blends), leaving **`62`** valid `θ_E` detections and **`8`** joint valid Gould (2000) isolated lens masses `M_lens = θ_E / (8.14415 π_E)` (blindly recovering `Gaia19bld`).
  5. **Holl+23 `scanangle_red_chi2` distinction:** Genuine high-amplitude microlenses (`Gaia17aqu`, `Gaia18bmt`, `Gaia17bdk`) trigger `phot_g_scanangle_sig24 ≥ 8` with `phot_g_scanangle_red_chi2 = 2,029–79,092`, whereas true scan-angle artifacts (incl. orphan `1821196872314044032`, `sig24 = 53.65`) fit a scan-angle sinusoid at `red_chi2 ≤ 25` (`4.98`).
  6. **Exclusive DR4 classifier blind spot:** Because DR4 assigns `MICROLENSING` exclusively, `0` rows appear in `vari_flaring_star`, `vari_eclipsing_binary`, `vari_agn`, or `galaxy_candidates` — making external multi-survey time-domain vetting (ZTF DR + 10.5-yr NEOWISE-R + AllWISE + VSX + GSA) the only way to catch repeating impostors.
- **Recipe** (`evaluate_paczynski_and_lens_physics` in [`dr4_microlens_math.py`](c022_dr4_microlensing_vetting/src/dr4_microlens_math.py) & rescue in [`step1_fetch_and_sweep.py`](c022_dr4_microlensing_vetting/src/step1_fetch_and_sweep.py)):
  - Rescue any DR4 IDs missing from `gaiadr4.gaia_source` via `gaiadr4.all_source_astrometry` + `all_source_photometry`, flagging `in_gaia_source = False`.
  - Convert `tmax` with `+2455197.5` and `t0_parallax` with `+2450000.0`, enforce **`MIN_PHYSICAL_PARAM_ERR = 1e-6`** on all Paczyński errors (blocking `0.0` and `1-ULP`), require `phot_g_scanangle_red_chi2 <= 25.0` before calling a scan-angle artifact, and require BOTH valid `π_E` and valid `θ_E` (`χ²/dof ≤ 3.0`) before computing `M_lens`.
- **Evidence & tests:** [`fig1_dr4_microlens_5bucket_and_trap22.png`](c022_dr4_microlensing_vetting/figures/fig1_dr4_microlens_5bucket_and_trap22.png), [`fig2_astrometric_theta_e_and_sky_map.png`](c022_dr4_microlensing_vetting/figures/fig2_astrometric_theta_e_and_sky_map.png), [`test_dr4_microlens_math.py`](c022_dr4_microlensing_vetting/tests/test_dr4_microlens_math.py).

---

### 23. Missing `fluxratio` in `ORBITAL_M1`, Missing Astrometric Wobble & Per-Band ZAMS Glare / Periastron Roche in `gaiadr4.nss_masses`
- **What it looks like:** Across the `52,375` solution rows (`52,289` unique hosts, `24` `in_gaia_source = False` orphans rescued) with `m2_lower >= 1.2 M☉` in `gaiadr4.nss_masses` (Color #23, `v1.0` published as `10.5281/zenodo.25745976`), naive selection produces four failure modes:
  1. **`ORBITAL_M1` missing `fluxratio` & provenance mismatch:** `1,891` `ORBITAL_M1` rows carry `NaN` `fluxratio`; cross-checking `matched_solution_type` caught **`3553144912618789504`** (`CHECK_ORBITAL_M1_PROVENANCE`, moved `B2 → B3`; later resolved in Color #24 as a clean B1 double-orbit hierarchical triple!).
  2. **Extreme `SB1` RVS scatter & missing astrometric wobble:** `314` `SB1` rows display unphysical RVS scatter outliers and `572` astrometric orbits fail Holl+23 scan-angle screening (`sig35 ≥ 8`, `red_χ² ≤ 25`).
  3. **Band-dependent ZAMS(`m1_lower`) glare floor:** Applying a host-flux floor only to the single-MS hypothesis overstates the contrast for an equal-mass inner `MS+MS` pair; applying it independently at `585 nm` (Gaia G) and `860 nm` (RVS) unifies both hypotheses.
  4. **Eccentric periastron Roche overfill:** Evaluating `R₁/RL₁` at mean separation misses close periastron mass transfer; eccentric `SB1` hosts require `r1_over_rl1_periastron = (R₁/RL₁) / (1 − e)`.
- **Recipe:** Record `nss_masses_row_idx`, `m1_ref`, and `nss_mass_flag` (`.fillna("")` before string conversion), verify `matched_solution_type`, unify per-band ZAMS floors across single and pair hypotheses, and flag `roche_periastron_warn`.

---

### 24. Inverted `period ≥ period2`, `PulsationSB1`, Global `solution_id`, Mixed RVCM Units & Stellar MA01 vs. Substellar Hill Stability in Gaia DR4 Multiple Orbits
- **What it looks like:** Across all `17,999` solution rows (`17,667` unique `source_id`s) in `gaiadr4.nss_multiple_orbits` (`16,681`), `nss_multiple_orbits_supp` (`1,153`), and `rv_constrained_multiple_systems` (`165`), seven compounding traps break naive triple-star pipelines (Color #24):
  1. **Trap #24A (`period ≥ period2` inversion):** **`962 / 1,102` (`87.3%`)** `OrbitalAlternativeMultiple` rows store the *outer* dominant astrometric orbit in `period` and the *inner* residual orbit in `period2`.
  2. **Trap #24B (`PulsationSB1` / `PulsationTrendSB1`):** **`277`** rows (`256` + `21`) are radial pulsators (Cepheids/RR Lyr) in binaries/trends, NOT 3-body triples (`89` B4, `188` hard-vetoed into B5).
  3. **Trap #24C (Non-unique global `solution_id` & orphans):** `solution_id` in `nss_multiple_orbits` is a global DPAC run constant (`4329405996008407073`), and **`8`** rows are `in_gaia_source = False` orphans.
  4. **Trap #24D (`rv_constrained_multiple_systems` mixed units & prior):** Angles are in `rad` (vs. `deg`), `k_rv1..4` in `m/s` (vs. `km/s`), companion masses `m2_lower, m3_lower` in `jupiterMass` (vs. `m1` in `solMass`), and `p_rv1 ≈ period1` is a prior rather than a separate orbit.
  5. **Trap #24E (Boundary pinning & Holl+23):** **`36`** rows pin at `50,000 d` / `1.0 d` / `e ≥ 0.99`, and **`158`** fail Holl+23 scan-angle screening.
  6. **Trap #24F (2-branch astrometric mutual inclination):** Pure astrometry carries the `ΔΩ ↔ ΔΩ + 180°` node ambiguity; unambiguous Kozai-Lidov requires **both** branches inside `[39.2315°, 140.7685°]` (**`111`** unambiguous / **`340`** branch-dependent among `1,231` clean B1 unique triples).
  7. **Trap #24G (Stellar MA01 applied to substellar multi-planet pairs):** Applying stellar-triple Mardling & Aarseth (2001, `q_out = 0.5` + 2:1 alias veto) to circumprimary 2-planet systems (`81/88` `OrbitalAlternativeMultipleExtRvConstrained` rows with `m2, m3 < 0.08 M☉`) falsely rejects confirmed multi-planet icons (`ups And`, `47 UMa`, `GJ 876`, `HD 82943`) as unstable impostors. Using **Gladman (1993) Mutual Hill separation** (`Δ_Hill ≥ 2√3` + apastron–periastron clearance `≥ 1.0`) cleanly separates Hill-stable pairs (`55 Cnc`, `14 Her`, `Kepler-48`, `47 UMa`, `ups And`, `HD 154857` → **B1**), resonant/compact pairs needing N-body (`GJ 876` → **B3**), and stellar/brown-dwarf triples kept under MA01 (`BD+20 2457` `113.8 M_Jup` → **B5**).
- **Recipe:** Implemented in [`dr4_multi_math.py`](c024_dr4_multiple_orbits_vetting/src/dr4_multi_math.py) and [`step2_classify_and_vet.py`](c024_dr4_multiple_orbits_vetting/src/step2_classify_and_vet.py) with `45` offline unit tests (`41` in [`test_dr4_multi_math.py`](c024_dr4_multiple_orbits_vetting/tests/test_dr4_multi_math.py) + `4` in [`test_selection.py`](c024_dr4_multiple_orbits_vetting/tests/test_selection.py)).

---

### 25. Contact/Eclipsing Overlap, Unphysical Long-`P` MS Tidal Amplitudes, Crowded-Plane Blends & SNAD `clrcoeff` Trap in `gaiadr4.vari_compact_companion`
- **What it looks like:** Across all `6,224` unique all-sky sources in `gaiadr4.vari_compact_companion` (only `117 / 6,224 = 1.9%` overlapping DR3 Color #11), naive selection conflates true detached ellipsoidal compact-companion binaries with contact/eclipsing binaries, crowded-plane blends, and unphysical long-period rotators/pulsators:
  1. **Massive eclipsing-binary overlap:** **`5,309 / 6,224` (`85.3%`)** appear in `gaiadr4.vari_eclipsing_binary` (`4,732` `TWOGAUSSIANS`, `267` `TWOGAUSSIANS_WITH_ELLIPSOIDAL_ON_ECLIPSE1`, `179` pure `ELLIPSOIDAL`, `88` `ONEGAUSSIAN_WITH_ELLIPSOIDAL`, `43` `TWOGAUSSIANS_WITH_ELLIPSOIDAL_ON_ECLIPSE2`), and **`3,649 / 6,224` (`58.6%`)** carry photometric `EclipsingBinary` rows in `nss_two_body_orbit` (vs. `108` dynamical orbits, `105` `nss_masses` rows incl. `15` with `m2_lower >= 1.2 M☉` — all `15` glare-vetoed with `F₂/F₁ <= 0.506`, incl. hierarchical outer triples `4253141461365526784` and `4096330663585437568`).
  2. **Empirical 3-harmonic tuple ordering:** Verified across `100.00%` of `6,224` rows that `harmonic_model_params_{g,bp,rp} = (a1c, a2c, a3c, a1s, a2s, a3s)` with `|a2s| < 1e-10`.
  3. **Crowded Galactic-plane blending & Holl+23:** **`3,262 / 6,224` (`52.4%`)** fail `<= 30"` Gaia DR3 PSF-blend/halo vetting (`2,540` `<= 2.5"`, `636` `<= 6"`, `86` `<= 30"` glare), **`144`** fail Holl+23 scan-angle screening, and **`2`** `in_gaia_source = False` orphans must be rescued via `all_source_astrometry` + `all_source_photometry`.
  4. **Unphysical long-period MS tidal amplitudes:** **`56`** well-measured main-sequence stars (`plx SNR >= 5`, `P > 3 d`, `R₁/RL₁ < 0.25`) exceed `3x` the generous Morris & Naftilan (1993) radiative tidal ceiling (`alpha = 2.0`), exposing pulsators/spotted rotators.
  5. **Residual-BLS narrow eclipses & SNAD `clrcoeff` pitfall:** Pure smooth ellipsoidal sine waves trigger raw `BoxLeastSquares`; subtracting the smooth `k = 1, 2` harmonic baseline before running negated `-y_resid` BLS cleanly flags **`95`** sharp narrow eclipses and **`39`** `2x` period doublings (achieving **`88.6%` all-sky / `87.4%` ZTF blind VSX contaminant rejection**). Separately, SNAD `/circle/full/json` already filters to `catflags == 0` and omits `catflags` in favor of float `clrcoeff` while storing `oid` as the JSON dict key.
- **Recipe:** Implemented in [`dr4_vcc_math.py`](c025_dr4_compact_companions/src/dr4_vcc_math.py) (`39` offline unit tests in [`test_dr4_vcc_math.py`](c025_dr4_compact_companions/tests/test_dr4_vcc_math.py)).

---

## Reproducing the Tests

Every mathematical gate above is covered by **673 offline unit tests** (`74` in [`gaia_vetting/`](gaia_vetting/) + `599` across all 25 catalogs):

```bash
pip install pytest numpy scipy pandas astropy requests
pytest -q
```

---

## Resumen en Español

Esta guía reúne las **25 trampas sistemáticas reales** descubiertas y cuantificadas al revisar **251.176 auditorías estrella-catálogo primarias** (**246.094 estrellas únicas**, más el censo completo de `c002 v1.1` de **`22.932` enanas blancas a 100 pc** / `4.406` frías limpias y los barridos ultradensos sobre **`48.487`** enanas blancas en Color #12 y `1.025–30 d` en Color #15) entre **Gaia DR3**, **Gaia DR4**, **ZTF DR**, **DESI DR1**, **DESI Legacy Survey**, **WISE / unWISE / CatWISE2020 / NEOWISE-R**, **AAVSO VSX**, el manejo de IDs de 64 bits y etiquetas `"NA"` en `pandas`, la ponderación `1/magerr²` en BLS, el bosque de batidos lunares (`1.0726 d`, `0.508 d`, `0.964 d`), las triples jerárquicas / deslumbramiento de gigantes en banda **RVS `860 nm`** en `SB1`, los ciclos de trabajo invertidos en `BLS` / *dropouts* de *dithering* a `85 s` en ZTF, las alineaciones por azar multi-noche en `BLS` disperso `1–30 d`, las banderas `REJECTED`/`SB2`/`SPURIOUS` ocultas en `gaiadr4.vari_planetary_transit`, los impostores LPV/supergigantes/`e → 0,99` + `fluxratio` negativo + codificación UTF-8/`³ Cas` en `gaiadr4.bh_two_body_orbit`, el doble retardo de Rømer en `"mjd"` (`HMJD_UTC`) de la API de SNAD ZTF, las épocas mixtas / fuente huérfana / `1-ULP` / `θ_E` inflados en `gaiadr4.vari_microlensing`, los `ORBITAL_M1` sin `fluxratio` / Roche en periastro en `gaiadr4.nss_masses`, la inversión `period ≥ period2` / `MA01` frente a **Gladman (1993) Hill** en `gaiadr4.nss_multiple_orbits`, y el solapamiento eclipsante / límite de marea / `clrcoeff` de SNAD en `gaiadr4.vari_compact_companion`, junto con las recetas exactas para neutralizarlas:

1. **Sesgo heterocedástico en el límite de ZTF (`G ≥ 19`):** `4.610` falsas erupciones eliminadas (`292` C8 + `4.318` C9) acotando el error de brillo con `max(raw_err, med_err)` y exigiendo `χ²ᵣ ≥ 3.0`.
2. **Destellos de 1 solo fotograma (asteroides, satélites, rayos cósmicos):** `187` falsos estallidos eliminados en Color #9 con `χ²ₜᵣᵢₘ` (quitando los 2 puntos más extremos).
3. **Saltos de punto cero entre campos (`OID`) de ZTF:** `248` falsas alertas eliminadas (`74` C8 + `174` C9) restando la mediana en reposo por cada par `(filtercode, oid)`.
4. **Artefactos monobanda y alias sidéreos de 1/2 días:** `4.003` alertas descartadas (`790` C8 + `3.213` C9) exigiendo confirmación en `zg` y `zr` + LS de malla fina sin alias (`MS Peg` `0,173667 d` corregido en `v1.1`).
5. **Vecinos mezclados (`≤ 6″`) y halos brillantes tipo Sirio (`6″–30″`):** `765` falsas alertas eliminadas (y **220 binarias anchas físicas** detectadas con la misma paralaje en Gaia: `68` C8 + `152` C9).
6. **Fotometría sin recortar vs. ruido `< 5σ`:** nunca aplicar *sigma-clipping* a ZTF DR (borraría eclipses y erupciones reales); filtrar solo `catflags == 0` y descartar el ruido débil explícitamente a `5σ` (`1.152` ruido + `527` baja sig.).
7. **Trampa `in_qso_candidates` de Gaia DR3:** marca por error como cuásares al **54,0% (`162/300`)** de las variables cataclísmicas azules reales; nunca filtrar por esa bandera en solitario.
8. **Truncado silencioso del TAP de Gaia DR3 (`8.193` filas) y autocopias en VSX:** dividir las consultas por declinación verificando `len(df) == COUNT(*)` (`c002 v1.1`: `22.932` WDs; `c008 v1.1`: `14.350`; `c009 v1.1`: `42.231`) y separar las entradas `"Gaia DR3 ..."` sin revisar en VSX.
9. **Mezclas y desplazamientos de centroide en `WISE W3` (`12 µm`):** el **60,3%** de las enanas M con exceso extremo en TW17 son galaxias/vecinos mezclados y otro **3,9%** muestran centroides `unWISE W3` desplazados (`> 2,0″`, `> 4σ`), frente a `11/11` discos reales de Upper Sco dentro de `≤ 1,4″`.
10. **Trampa PostgreSQL `NaN >= 3.0`, blazares con movimiento propio fantasma y enana blanca etiquetada como cuásar por DESI `redrock`:** Color #10 `v1.1` filtró `224` filas `NaN` de PostgreSQL, incorporó covarianza 2D **`Q = μᵀ C⁻¹ μ`**, demostró que blazares reales como `MRK 501` (`13,2σ`) tienen `PM` espurio con `RUWE ≥ 1,4`, y documentó la enana blanca a `141 pc` **`2534988314843345536`** (`QSOC z = 5,45` vs. `DESI z = 1,569`, alternativa de superposición a `0,131″`).
11. **Redondeo silencioso a `float64` de `source_id` (19 dígitos) con `pandas.DataFrame.iterrows()` / `pd.to_numeric`:** en DataFrames puramente numéricos, `iterrows()` convierte `int64` a `float64` (53 bits), perdiendo el ~54 % de los cruces exactos y provocando auto-emparejamientos (`sep = 0,0″`). Se detectó antes de `c011` y, en **`c001 v1.2` y `c002`–`c010 v1.1`**, también se repararon **todas las columnas secundarias con `NaN`** (`ref_id`, `brightest_halo_sid` [`553/553` en C9], `desi_targetid` [`67`] y `ls_id` [`982`]).
12. **Ponderación `1/magerr²` aplastando eclipses profundos en BLS/FFT y alias racionales/lunares:** en el fondo de un eclipse profundo de una enana blanca, `magerr` se dispara ~10× y reduce su peso `1/magerr²` unas ~100×. Al usar `med_dy` homocedástico + refinamiento sub-armónico + selección por `snr_lono`, `CSS J1411` subió de `SNR = 29,5` (periodo incorrecto) a **`SNR = 156,2` (exacto a 6 decimales)**, recuperando **7/8 controles positivos** (`WD 1856+534 b` queda fuera de la ventana `≤ 1 d`) y eliminando **625 alias racionales/lunares** en Color #12.
13. **Corrupción silenciosa `"NA"` → `NaN` de `pandas.read_csv()` en novas clásicas rápidas de AAVSO VSX:** al leer archivos TSV/CSV de VSX con la configuración por defecto de `pandas`, el tipo legítimo `"NA"` (*Fast Classical Nova*) se convierte en `NaN` (afectando a **`V5667 Sgr`** y **`V5933 Sgr`** en Color #13). Se evita siempre pasando `keep_default_na=False, na_values=["", "null", "NULL", "nan", "NaN"]`.
14. **Batido lunar quincenal (`1.0726 d`) y contradicciones de núcleo plano en BLS disperso:** en Color #15 `v1.1` (`48.487` WDs), **`146/357` (40,9 %)** de las alertas `RFFT+LS` de doble banda se apilaron en `f = 1 − 2/P_syn = 0.9323 c/d` (`P = 1.0726 d`), y la verificación directa del núcleo (`±0.30 × dur`) vetó **`407`** contradicciones de núcleo plano (bandas laterales ampliadas a `±0.0065 c/d`).
15. **Bosque de batidos lunar-diurnos `k ± m/P_syn` (`0.508 d` y `0.964 d`) y bandas laterales `48–50 c/d`:** en Color #16 `v1.1` (`5.226` subenanas calientes brillantes), el fondo de cielo con luna llena moduló `zg` y `zr` en fase generando **`169`** falsas detecciones de doble banda (`LONO log₁₀FAP = -50 a -94`) en `2 − 1/P_syn` (`0.508 d`) y `f_sid + 1/P_syn` (`0.964 d`), además de 4 bandas laterales falsas en `48–50 c/d`; extender la máscara a **`+` y `−`** (`k=1..10, m=1..2`, más `k=1, m=3..4`) y vetar picos de alta frecuencia dominados por baja frecuencia eliminó todos los artefactos manteniendo intacta `HS 0702+6043` (`DW Lyn`, `457.28 s` frente al modo dominante `363 s`).
16. **Triples jerárquicas, alias RVS y deslumbramiento de gigantes luminosas en banda `860 nm` (tipo LB-1/HR 6819) en órbitas `SB1` de alta `f(M)`:** en Color #17 (`7.458` órbitas `SB1`/`SB1C` de Gaia DR3 con `f(M) ≥ 0,15 M☉`), el cruce ciego con ZTF DR detectó **`113`** triples jerárquicas con periodos incompatibles, **`12`** alias de periodo Gaia/ZTF y **`4`** triples astrométricas con `RUWE ≥ 1,6`; además, evaluar el cociente de flujo de Planck en la banda **RVS `860 nm`** (`F₂,MS/F₁(860 nm) ≥ 0,50`) degradó **`121`** gigantes/supergigantes luminosas capaces de ocultar una compañera caliente B/A en su resplandor infrarrojo cercano, dejando **`13` candidatas** (**`10`** no listadas, **`8`** con FLAME y **`7`** descartando estrictamente una MS *simple* a `860 nm`; aviso explícito del hueco de una triple interna `MS+MS`; **`19/19` eclipsantes `EA` y `30/32` `EA/EB/EW/E` de VSX excluidas**).
17. **Ciclos de trabajo invertidos en `BLS` y *dropouts* de *dithering* a `85 s` en ZTF:** en Color #18 (`58.109` enanas blancas `200–400 pc`), las búsquedas `BLS` ultracortas apilaban cajas falsas en `5,0–5,8 min` (`dur/P = 0,67–0,75`, metiendo `78%–95%` de puntos en reposo dentro del "eclipse") y el *dithering* de `85 s` en ZTF producía caídas de `+0,44 a +1,55 mag` que volvían a `+0,01 mag` en `< 90 s`. Acotar `dur/P ≤ 0,20`, `n_in/n_ztf ≤ 0,25`, `near_dip4_frac ≥ 0,50` y exigir `0` contradicciones en `< 4 min` vetó **`165` artefactos**, rescató eclipses totales en `zr` (`23/31 = 74,2 %` en eclipsantes VSX independientes) y aisló **`6` primas no catalogadas de `ZTF22aanygxe`**.
18. **Alineaciones por azar multi-noche (*look-elsewhere*) en `BLS` de pares dispersos `1–30 d`:** un test nulo de permutación geométrica (200 sorteos de `k_dip` noches reales exigiendo únicamente cero puntos planos en el núcleo `±0,30 × dur`) degradó **`182/966`** disparadores en Color #15 `v1.1` (mediana **`89,3 %`**, retirando `Gold`/`Silver`), reveló una mediana del **`51,5 %`** en Color #18 (`12/14` degradadas, sobreviviendo solo **`4502791280167836416`** y **`4609266096415573120`** a `0/200`), rechazó **`12/24`** disparadores en Color #19 (probando todos los `ng ≥ 3`, incluidos `8` con `ng ≥ 5`, mediana **`2,3 %`**), y rechazó **`179/664`** disparadores dispersos (`ng ≤ 4`) en Color #20.
19. **Banderas `REJECTED`/`SB2`/`SPURIOUS` ocultas en `gaiadr4.vari_planetary_transit` y solapamiento con `vari_eclipsing_binary` (Gaia DR4):** en Color #20 (`9.595` filas / `9.581` anfitriones únicos), `gaiadr4.vari_planetary_transit` omite la columna `comments` de `gaiadr4.gaia_exoplanet_candidates`, ocultando **`87/1.007` (`8,6 %`) tránsitos `REJECTED`**, **`26` `SB2`, `1` `SB2?`, `3` `SPURIOUS` (incluida `Gaia-3` / `HIP 66074`, planeta real en VR cuya órbita DR3 fue marcada `SPURIOUS` por ESA en DR4), `1` `DIB`, `1` `SIB`** y **`21` anfitriones únicos** solapados con `gaiadr4.vari_eclipsing_binary`. Hay que cruzar ambas tablas, usar época **`2017.5`**, convertir `mmag` y `TCB → BJD_TDB`, usar **siempre mediana** + errores robustos por noche + rescate **`2× P_Gaia`** (`TOI-5661 b`: `1,41641 → 2,83282 d`), eliminar `SAT_DEEP_EB` (`G < 12,6`) y aplicar **mediana + ≥2 noches + `LONO`** al buscar eclipses secundarios (`90 → 1` falsas alarmas; **`32/32 = 100 %`** especificidad en `TROI` conocidas).
20. **Impostores LPV / gigantes luminosas / saturación WISE `W1 < 7,0` / `e → 0,99` sin refutar en `gaiadr4.bh_two_body_orbit` (+ `fluxratio` negativo y UTF-8/`³ Cas`):** en Color #21 (`126` órbitas, `8/8` tablas compañeras DR4 incl. `vari_summary = 58`), filtrar solo `refute_reason IS NULL` (`55` filas) deja pasar **`8` impostores LPV/RVB/EB/Be** (`FY Car` `RVB`, `V0455 Cep`, `V0426 Car`), **`20` sistemas que necesitan espectroscopia** (deslumbramiento `F₂/F₁ < 1,0` o `< 3,0` para `M_G,0 < 0` incl. estrellas B `BHOI-039`/`059`, gigantes **saturadas en WISE `W1 < 7,0`** como `BHOI-096` `W1 = 3,25` y `BHOI-109` `W1 = 5,08` con dispersión artificial `ΔW1 = 1,06 mag`, `m2_lower = NaN`, *mass-gap* `BHOI-099` `1,97 M☉`, y **`Gaia-BH15`** LPV de Gaia pero modesta en NEOWISE `0,052` y ZTF `0,098 mag`, con respaldo dinámico **`K/K₀ = 0,984`**) y **`1`** artefacto `e = 0,990` (`BHOI-027`), dejando **`26` candidatas no vetadas fotométricamente ni por deslumbramiento `M₂,low ≥ 3,0 M☉`** (todas `F₂/F₁ ≥ 7,74`: `9` ZTF+IR, `3` solo ZTF, `11` sur/brillantes IR, `3` solo Gaia+glare; **`BHOI-123` `K/K₀ = 0,308`**). En Nivel 3, **`18/71`** muestran alguna bandera adicional (**`7` externas** incl. `BHOI-053` `3,43912 d`, `0/200`, `p_est = 1/201` + **`11` solo Gaia/deslumbramiento**). Además, los `fluxratio` ligeramente negativos (`Gaia-BH1`: `-0,101`) son ruido MCMC alrededor de `0` y ESA TAP omite `charset=utf-8` junto con `'Be or ³ Cas'`.
21. **Doble retardo de Rømer en `"mjd"` de la API de SNAD ZTF (`HMJD_UTC` ≠ `MJD_UTC` topocéntrico):** aunque la API JSON de SNAD llama `"mjd"` al campo temporal, en realidad sirve **`HMJD_UTC` en mitad de exposición** (`HJD_UTC − 2400000.5`). Tratarlo como `MJD_UTC` de Palomar duplica la corrección heliocéntrica de Rømer (**`260 s` de mediana, hasta `±492 s`**). Corregido con `hmjd_utc_to_bjd_tdb` en `c016 v1.1`, `c017 v1.1`, `c018 v1.1`, `c019 v1.0`, `c020 v1.0` y aplicado de origen en `c022 v1.0` (`step6` de `c012` usa IRSA ZTF DR oficial y no estaba afectado).
22. **Épocas mixtas (`5.197,50 d`), fuente huérfana `in_gaia_source = False`, errores `1-ULP` IEEE-754 y `θ_E` inflados en `gaiadr4.vari_microlensing`:** en Color #22 (`1.360` microlentes, `9/9` tablas compañeras DR4, `0` errores), (i) **`1821196872314044032`** (`in_gaia_source=False`, `quality_flag=8`) no existe en `gaiadr4.gaia_source` y debe rescatarse desde `all_source_astrometry` + `all_source_photometry`; (ii) `paczynski2_t0_parallax − paczynski0_tmax = 5.197,50 d` (`+2450000,0` frente a `+2455197,5`); (iii) además de `819` paralajes `π_E` con error `0,0`, otras **`141`** traen ruido de redondeo **`1-ULP` (`4,3×10⁻¹⁹`–`2,8×10⁻¹⁷`)**, sumando **`960/1.150` (`83,5 %`)** clavadas (hay que exigir `err ≥ 10⁻⁶` para evitar `SNR ~ 10¹⁶`); (iv) **`298`** dan `θ_E < 0` y **`318/380`** `θ_E ≥ 3σ` fallan `χ²/dof ≤ 3`, paralaje de fuente o mezcla, quedando **`62`** `θ_E` limpias y **`8`** masas conjuntas `M_lens` (recuperando a ciegas `Gaia19bld`); y (v) en Holl+23, las microlentes reales tienen `phot_g_scanangle_red_chi2 = 2.029–79.092` frente a `≤ 25` en artefactos reales de barrido (`1821196872314044032`: `4,98`).
23. **`ORBITAL_M1` sin `fluxratio`, *wobble* ausente, suelo ZAMS por banda y Roche en periastro en `gaiadr4.nss_masses`:** en Color #23 (`52.375` filas / `52.289` anfitriones únicos, `24` huérfanos rescatados, `10.5281/zenodo.25745976`), `1.891` filas `ORBITAL_M1` carecen de `fluxratio`, `314` `SB1` muestran dispersión RVS extrema, `572` fallan Holl+23 y **`3553144912618789504`** pasó de B2 a B3 (`CHECK_ORBITAL_M1_PROVENANCE`, luego confirmada en Color #24 como triple limpia B1). Se añade `m1_ref`, `nss_mass_flag` (con `.fillna("")`), suelo ZAMS(`m1_lower`) unificado por banda (`585/860 nm`) para estrella simple y pareja `MS+MS`, y aviso de Roche en periastro `(R₁/RL₁)/(1−e)`.
24. **Inversión `period ≥ period2`, `PulsationSB1`, `solution_id` global, unidades mixtas RVCM y estabilidad MA01 frente a Gladman (1993) Hill en `gaiadr4.nss_multiple_orbits`:** en Color #24 (`17.999` filas / `17.667` `source_id`s únicos, `8` huérfanos rescatados), **`962/1.102` (`87,3 %`)** filas `OrbitalAlternativeMultiple` invierten `period ≥ period2`, **`277`** son `PulsationSB1`/`PulsationTrendSB1` (`89` B4 / `188` B5), `solution_id` es una constante global DPAC, **`36`** tocan frontera (`50.000 d` / `1 d` / `e ≥ 0,99`) y **`158`** fallan Holl+23. Separar la estabilidad **Gladman (1993) Hill** en los `81/88` pares planetarios subestelares (`m2, m3 < 0,08 M☉`) del criterio estelar **MA01** rescata sistemas confirmados (`55 Cnc`, `14 Her`, `Kepler-48`, `47 UMa`, `ups And`, `HD 154857` → **B1**, `GJ 876` → **B3**) manteniendo `BD+20 2457` (`113,8 M_Jup`) en **B5**.
25. **Solapamiento eclipsante, amplitudes de marea imposibles, mezclas del plano galáctico y `clrcoeff` de SNAD en `gaiadr4.vari_compact_companion`:** en Color #25 (`6.224` fuentes únicas, solo `117/6.224 = 1,9 %` comunes con DR3 Color #11), **`5.309`** (`85,3 %`) solapan con `vari_eclipsing_binary`, **`3.649`** llevan `EclipsingBinary` en NSS (frente a `108` órbitas dinámicas y `15` `nss_masses` con `m2_lower ≥ 1,2 M☉`, todas vetadas por deslumbramiento `F₂/F₁ ≤ 0,506`), **`3.262`** (`52,4 %`) fallan el filtro de vecinos/halos `≤ 30″`, **`144`** fallan Holl+23, **`56`** exceden `3×` el límite de marea de Morris-Naftilan (`P > 3 d`, `R₁/RL₁ < 0,25`), **`95`** muestran eclipses estrechos en el BLS residual (`-y_resid`) y **`2`** huérfanas se rescatan desde `all_source_*`. El rechazo ciego de contaminantes VSX alcanza **`88,6 %` all-sky / `87,4 %` en ZTF**.
