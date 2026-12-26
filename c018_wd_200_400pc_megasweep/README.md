# Color #18 — Unified 4-Engine `2 min – 30 d` Mega-Sweep of 200–400 pc Gaia DR3 White Dwarfs (`v1.1`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353)) · **GitHub:** [@luisbustabad-inv](https://github.com/luisbustabad-inv)  
**License:** **CC-BY 4.0** (data tables, reports, figures) · **MIT** (code, tests)

---

## Overview

A reproducible, unit-tested, **4-engine homoscedastic `2.0 min – 30.0 d` ZTF DR mega-sweep** across all **58,109** strictly disjoint **`200–400 pc` Gentile Fusillo et al. (2021)** white dwarfs (`J/MNRAS/508/3877/maincat`, `P_WD ≥ 0.75`, `2.5 ≤ Plx < 5.0 mas`, `Plx/e_Plx ≥ 5.0`, `13.0 ≤ G ≤ 20.0`, `dec > -28°`, `0` overlap with Colors #8–#9):

- **Exact multi-survey coverage:** `58,109 / 58,109` exact Gaia DR3 astrometry + `<= 30"` GAVO cones (`10,560` blends/halos, `6,302` physical wide companions, **`min_sep = 0.492"`**, `0` self-matches); **`7,017`** SDSS spectroscopic `specClass` classifications (`J/MNRAS/508/3877/sdssspec`); `58,109` J2000-propagated AAVSO VSX cross-matches (`"NA"` preserved); **`58,109`** cached SNAD ZTF DR light curves (`126` reused local + `57,983` downloaded, **`0` download errors**; `55,759` with points, **`54,802` with `≥ 40` epochs**).
- **Four unified engines (6.74 h on 36 CPU cores after 29× interval-mask optimization):**
  1. Sub-day homoscedastic BLS (`5.0 min – 1.00 d`): 1-min harmonic-summed `RFFT` + `45k + 60k + 40k` geometric + up to `25k` Dip-Pair + phase-coherent refinement + **Trap #17A** duty-cycle veto (`q ≤ 0.20`, `n_in/n_ztf ≤ 0.25`) + total-eclipse `zr` sky-limit rescue.
  2. Long-period exoplanet & debris-dipper BLS (`1.025 – 30.0 d`): two-tier lossless `90k` log-BLS + up to `60k` Dip-Pair Harmonic BLS (`WD 1856+534 b` regime), **Trap #14** lunar mask, zero-flat-core veto, Dirichlet `near_dip4_frac` gate, and **Trap #17B** `85 s` dither-dropout consistency (`audit_dip5_dither_consistency`).
  3. Ultra-short pulsator / rapid rotator `RFFT+LS` (`[48.05, 720.0] c/d`, `2.0 – 29.97 min`), solar/sidereal harmonic mask, dual-band agreement, `LONO ≤ -6`, and spectroscopic `DA`/`DB`/`STAR`/`QSO` atmosphere classification.
  4. Orbital / ellipsoidal / long-P rotator `RFFT+LS` (`[0.0667, 48.00] c/d`, `30.0 min – 15.0 d`), **Trap #15** `k ± m/P_syn` lunar-beat forest mask, out-of-band beat check, and `DOUBLE_2X` fitting.

---

## Final 5-Bucket Classification (`N = 58,109`)

| Bucket | Count | % | Key Sub-classes |
|---|---:|---:|---|
| **`SUBDAY_ECLIPSER_OR_LISA_COMPACT_WD`** | **106** | 0.18% | `58` strong, `34` cand, `11` eclipsing CV/WD, `3` ellipsoidal `DOUBLE_2X`; **`41` non-eruptive w/ hypothetical `WD+WD` `t_GW < 13.8 Gyr`** (`7` known `EA/WD`, `6` known `CV`, `28` unlisted; upper bound pending IR/spectra) |
| **`LONGP_EXOPLANET_TRANSIT_OR_DEBRIS_DIPPER`** | **8** | 0.01% | `2` Trap #18 low-FAP `1.025–30 d` transits (`3,000`-trial `p = 0.0157 / 0.0177`) + `6` coherent multi-exposure debris dippers |
| **`PULSATOR_MAGNETIC_ROTATOR_OR_ERUPTIVE_CV`** | **164** | 0.28% | `4` ZZ Ceti/strip (`1` `DBV_CAND_NO_SPEC` pending spectra), `1` ambiguous `~30 min` pulsator/rapid binary (`4512557005011225472`), `10` ultra-rapid off-strip rotators/AM CVn, `76` sub-day rotators, `18` long-P magnetic rotators, `55` eruptive CVs |
| **`FALSE_POSITIVE_ALIAS_HALO_OR_ARTIFACT`** | **9,003** | 15.49% | `2,440` Gaia `<=30"` blends/halos, `8` non-WD spec/lum, **`165` Trap #17 inverted-box/dither dropouts**, **`12` Trap #18 chance dip alignments**, `49` Trap #14+#15 lunar aliases, `12` OOB beats, `15` subharmonics, `195` flat-core, `13` OID offsets, `6,094` scatter/low-LONO |
| **`QUIET_OR_LOW_ZTF_COVERAGE_WD`** | **48,828** | 84.03% | `45,521` quiet (`≥ 40` epochs) + `3,307` low ZTF coverage (`< 40` epochs) |

**Total clean discoveries:** **`278`** (**`211`** absent from independent AAVSO VSX!).

### Blind Independent AAVSO VSX Benchmark (`CLEAN`, non-`LUMINOUS_NON_WD`, `n_ztf ≥ 40`)
- **`EA/EB/EW/E` eclipsers recovered cleanly:** **`23 / 31` (`74.2%`)** (`MGAB-V1236` `5×→1×`, `CSS06653` `4×→1×`, and `EPIC 212235321` `2×→1×` all resolved to exact `1.000×` VSX periods)
- **`UG/CV/NL/AM/...` CVs recovered cleanly:** **`29 / 56` (`51.8%`)**

---

## Highlight Discoveries & Literature Cross-Checks

- **Unlisted `< 85 min` compact/LISA WD binary candidates:** `390419089917348736` (`41.51 min`, `t_GW = 11.4 Myr`), `1744272633648135296` (`42.33 min`, `t_GW = 14.3 Myr`, `LONO = 26.3`), `3797554252844162688` (`44.71 min`, `t_GW = 16.1 Myr`), `783403374820430720` (`61.77 min`, `LONO = 32.2`), `1178961307207633920` (`82.88 min`, `LONO = 24.6`), plus unlisted ellipsoidal `DOUBLE_2X` `4032767376599796992` (`109.05 min`, `log₁₀FAP_LONO = -154.1`).
- **Disintegrating-planetesimal debris dippers:** blindly recovers van Roestel et al.'s `DA` white dwarf **`2645314612950022400` (`ZTF22aanygxe` / `WDJ232724.85+001942.47`)** in Bucket 1 (`sub_lono = 37.9`, `51` `5σ` dip nights, `0` 4-min dropouts, `7` 30-min confirmations) and isolates **`6` unlisted cousins** led by SDSS `DA` **`1397068581247122176` (`WDJ155135.76+451058.08`, `17` `5σ` dip nights, `9` intra-night multi-exposure confirmations, `0` 4-min dropouts)**.
- **Spectroscopically confirmed / Warwick cross-checks:** `1313013249470212352` (`WDJ165427.30+311224.41`, confirmed `DA`, blind ZZ Ceti at `581.10 s`, `log₁₀FAP_LONO = -26.2`, unlisted in VSX); `4569543730600175744` (`WDJ173021.14+235540.33`, DESI/Warwick `WD+MS` candidate recovered with `4.84 h` eclipses, `LONO = 42.5`, unlisted in VSX).
- **Pending spectroscopic confirmation & neutral label caveats:** `1637431649964103040` (`484.38 s`, `DBV_CAND_NO_SPEC`) lacks an SDSS spectrum (if `DA`, off-strip rapid rotator/binary); `4512557005011225472` (`1780.7 s`, `0.138 mag`, `12,785 K`) is neutrally labeled `BLIND_ULTRASHORT_PULSATOR_OR_RAPID_BINARY` because `P_orb < 60 min` ellipsoidal binaries overlap the `> 48 c/d` pulsation band.
- **Trap #18 (`1.025–30 d` sparse dip-pair null test) & `v1.1` hardening:** `12/14` prior periodic candidates failed the geometric permutation test (`p_chance = 0.105–0.960`, median `0.515`) and were demoted to `BLIND_FP_CHANCE_DIP_ALIGNMENT` (retiring earlier `Gold`/`Silver` labels). Surviving `BLIND_MOD_FAP_LONGP_TRANSIT_CAND` candidates refined with **3,000 permutation trials**: `4609266096415573120` (`4.2413 d`, `53/3000`, `p = 0.0177`) and `4502791280167836416` (`10.5041 d`, `47/3000`, `p = 0.0157`). `v1.1` also unifies the CODATA Peters (1964) GW prefactor (`47108.6358 Myr`), exports `sub_bls_n_flat_core`, `sub_bls_had_flat_core`, `m1/m2_assumed_msun`, and `gw_evolution_regime`, converts SNAD `HMJD_UTC → BJD_TDB` via `hmjd_utc_to_bjd_tdb` (**Trap #21**), and passes exact `58,109/58,109` CSV round-trip verification (`0` mismatches).

---

## Important Note When Reading CSV Files in Python/pandas

Always read Gaia DR3 `source_id` as `str` and disable default pandas NA parsing so classification labels like `"NA"` (*Fast Classical Nova*) are preserved intact:

```python
import pandas as pd

df = pd.read_csv(
    "data/processed/c018_clean_discoveries_master.csv",
    dtype={"source_id": str, "vsx_name": str, "vsx_type": str, "vsx_provenance": str},
    keep_default_na=False,
    na_values=["", "null", "NULL", "nan", "NaN"],
)
```

---

## Files & Reproducibility

- Full report: [`reports/c018_final_report.md`](reports/c018_final_report.md)
- Machine-readable summaries: [`data/processed/phase1_summary.json`](data/processed/phase1_summary.json), [`reports/c018_phase2_summary.json`](reports/c018_phase2_summary.json)
- Clean & triggered tables (committed): `data/processed/c018_clean_discoveries_master.csv`, `data/processed/c018_all_triggered_alerts_vetted.csv` (full 58,109-row table `c018_full_58k_wd400_master.csv` is gitignored and archived in the Zenodo `.zip`)
- Figures: [`fig1`](figures/fig1_wd400_5bucket_and_16traps.png), [`fig2`](figures/fig2_period_depth_and_lisa_gw.png), [`fig3`](figures/fig3_top_discoveries_phase_showcase.png), [`fig4`](figures/fig4_wd_cmd_strips_and_lunar_forensics.png)
- Offline unit tests (`40` tests): `pytest c018_wd_200_400pc_megasweep/tests -q`

---

## Resumen en Español

Barrido unificado de 4 motores (`2,0 min – 30,0 d`) sobre las **`58.109` enanas blancas `200–400 pc`** de Gentile Fusillo+21 (100 % disjuntas de `c008`/`c009`), auditadas en **ZTF DR** (`54.802` curvas con `≥ 40` épocas y **`0` errores**), **Gaia DR3 `≤ 30"`** (`0` auto-emparejamientos), **`7.017` espectros SDSS** y **AAVSO VSX** (`J2000`, preservando `"NA"`). Identifica **`278` descubrimientos limpios** (**`211`** ausentes de VSX independiente): **`106`** binarias compactas/eclipsantes sub-día (**`41`** no eruptivas con `t_GW` *hipotético* `WD+WD < 13,8 Gyr` — `7` `EA/WD`, `6` `CV`, `28` no listadas), **`8`** tránsitos de bajo FAP o *debris dippers* coherentes (recuperando `ZTF22aanygxe` + **`6` primas no catalogadas**; **`12`** alineaciones por azar rechazadas por la **Trampa #18**) y **`164`** pulsantes/rotadores/CVs (**`23/31 = 74,2 %`** en eclipsantes VSX independientes). Documenta y neutraliza las **Trampas #17 y #18**.
