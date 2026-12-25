# Color #19 — Unified 4-Engine `2 min – 30 d` Mega-Sweep of 26,955 Culpan+22 Hot Subdwarf Candidates (`v1.0`)

**Author:** Bustabad Alonso, Luis ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353)) · **GitHub:** [@luisbustabad-inv](https://github.com/luisbustabad-inv)
**License:** CC-BY 4.0 (tables, figures, report) · MIT (code, tests)

---

## 1. Sample Funnel & Data Integrity

- **Parent catalog:** Culpan et al. (2022) `J/A+A/662/A40/hotsd` (Harvard VizieR): `61,585` all-sky hot subdwarf candidates → `31,106` ZTF-visible (`dec > -28°`, `G ≤ 20.0`) → `4,151` overlapping Color #16 (`knownhsd`) excluded → **`26,955` strictly disjoint candidates** (`0` overlap with `c016`).
- **Gaia DR3 astrometry & `≤ 30″` neighbor cones (IRSA `TAP_UPLOAD`):** `26,955 / 26,955` exact 64-bit `source_id` matches (`3,248` blends/halos, `4,680` physical wide companions, **`min_sep = 0.5718"`**, `0` self-matches).
- **Extinction-corrected color:** `13,487` targets carry Gaia DR3 `GSPPHOT` `E(BP-RP)` (`bprp0_source = GAIA_GSPPHOT`); remaining sources carry explicit provenance (`UNCORRECTED_HIGH_LAT` / `UNCORRECTED_LOW_LAT`).
- **AAVSO VSX (Harvard VizieR, J2000):** `26,955 / 26,955` queried with `keep_default_na=False` (Trap #13 `"NA"` preserved); `VSX_GAIA_AUTO` rows excluded from independent ground truth.
- **SNAD ZTF DR light curves:** `26,955` cached (`30` reused local + `26,925` downloaded, **`0` download errors**; `25,920` with points, **`25,395` with `≥ 40` epochs**).
- **4-engine sweep runtime:** `3.11 h` on 36 CPU cores (`108/108` chunks, `0` errors).

## 2. Final 5-Bucket Classification (`N = 26,955`)

| Bucket | Count | % |
|---|---:|---:|
| `ULTRACOMPACT_SDB_WD_LISA_CANDIDATE` | **16** | 0.06% |
| `HW_VIR_ECLIPSER_OR_REFLECTION_BINARY` | **472** | 1.75% |
| `SDBV_PULSATOR_ROTATOR_OR_COOL_MIMIC` | **219** | 0.81% |
| `CONTAMINANT_CV_OUTBURSTER_ALIAS_OR_BLEND` | **4,468** | 16.58% |
| `QUIET_OR_LOW_ZTF_HOTSD_CANDIDATE` | **21,780** | 80.80% |

**Total clean discoveries:** **`707`** (**`544`** absent from independent AAVSO VSX: `435` `NOT_IN_VSX` + `109` `VSX_GAIA_AUTO`).

![5-bucket breakdown and empirical traps](../figures/fig1_hotsd_cand_5bucket_and_traps.png)

## 3. All 16 Ultra-Compact `sdB+WD` / LISA Candidate Pool (Bucket 1)

> **Honest spectroscopic caveat:** Because `classify_hotsd_cand` is strictly blind to VSX labels and `bprp0` is uncorrected at low Galactic latitude when `GSPPHOT` is absent, this **photometric candidate pool (`N = 16`)** contains: **5 known `IBWD`/AM CVn ultra-compact binaries** (`PTF J0533+0209`, `ES Cet`, `ZTF J2228+4949`, `MGAB-V248`, `NADA-V123`), **1 `DQ+E` intermediate-polar spin mimic** (`BG CMi`, `τ_GW` explicitly set to `NaN`), **1 `DSCT` pulsator** (`ASASSN-V J072531.69-052307.6`), **1 `R:` reflection system** (`ZTF J195507.54+182913.8`), and **8 unvetted candidates (`6` `NOT_IN_VSX` + `2` `VSX_GAIA_AUTO`) pending spectroscopy**.

| `source_id` | G | `(BP−RP)₀` (source) | `P_orb` (min) | Hyp. `τ_GW` (Myr) | Amp (mag) | Score | Provenance | VSX Name | VSX Type |
|---|---:|---|---:|---:|---:|---:|---|---|---|
| `3223663226718611328` | 19.05 | -0.067 (`UNCORRECTED_LOW_LAT`) | 20.57 | 2.2 | 0.076 | 70.5 | `VSX_INDEPENDENT` | PTF J0533+0209 | IBWD+ELL |
| `2462596293177188480` | 16.80 | -0.312 (`GAIA_GSPPHOT`) | 20.67 | 2.2 | 0.041 | 88.0 | `VSX_INDEPENDENT` | ES Cet | IBWD |
| `3060194160094589184` | 17.92 | -0.199 (`UNCORRECTED_LOW_LAT`) | 22.95 | 3.0 | 0.020 | 7.6 | `NOT_IN_VSX` | — | — |
| `1988156068027106304` | 19.24 | +0.047 (`UNCORRECTED_LOW_LAT`) | 28.56 | 5.3 | 0.059 | 99.0 | `VSX_INDEPENDENT` | ZTF J2228+4949 | IBWD |
| `3161562367602419328` | 14.95 | +0.193 (`UNCORRECTED_LOW_LAT`) | 30.45 | — | 0.111 | 27.7 | `VSX_INDEPENDENT` | BG CMi | DQ+E |
| `3498412078485447552` | 16.27 | -0.326 (`GAIA_GSPPHOT`) | 44.97 | 17.7 | 0.019 | 9.1 | `NOT_IN_VSX` | — | — |
| `2238460783433624832` | 17.95 | -0.384 (`GAIA_GSPPHOT`) | 55.90 | 31.7 | 0.043 | 102.6 | `VSX_INDEPENDENT` | MGAB-V248 | ZZ/GWLIB |
| `2257794114860566016` | 19.55 | -0.549 (`UNCORRECTED_HIGH_LAT`) | 59.46 | 37.4 | 0.023 | 6.8 | `NOT_IN_VSX` | — | — |
| `3676378347657537664` | 16.84 | -0.346 (`GAIA_GSPPHOT`) | 61.31 | 40.5 | 0.031 | 20.3 | `NOT_IN_VSX` | — | — |
| `4470568614447387776` | 16.01 | +0.020 (`UNCORRECTED_LOW_LAT`) | 72.14 | 62.6 | 0.060 | 300.0 | `VSX_GAIA_AUTO` | Gaia DR3 4470568614447387776 | E |
| `3058562901455471616` | 12.97 | -0.327 (`GAIA_GSPPHOT`) | 85.18 | 97.5 | 0.023 | 19.9 | `VSX_INDEPENDENT` | ASASSN-V J072531.69-052307.6 | DSCT |
| `2121530809898644480` | 19.68 | +0.066 (`UNCORRECTED_HIGH_LAT`) | 92.04 | 119.8 | 0.035 | 24.0 | `NOT_IN_VSX` | — | — |
| `4134857413512031232` | 19.46 | +0.065 (`UNCORRECTED_LOW_LAT`) | 101.01 | 153.5 | 0.050 | 10.3 | `NOT_IN_VSX` | — | — |
| `393168831058833536` | 15.06 | -0.106 (`UNCORRECTED_LOW_LAT`) | 108.72 | 186.8 | 0.056 | 300.0 | `VSX_INDEPENDENT` | NADA-V123 | IBWD: |
| `1821409357266706560` | 15.85 | -0.072 (`UNCORRECTED_LOW_LAT`) | 124.38 | 267.4 | 0.031 | 300.0 | `VSX_INDEPENDENT` | ZTF J195507.54+182913.8 | R: |
| `1866796475676061056` | 15.36 | -0.224 (`UNCORRECTED_LOW_LAT`) | 178.15 | 697.2 | 0.083 | 44.8 | `VSX_GAIA_AUTO` | Gaia DR3 1866796475676061056 | E |

> **Caveat on `tau_gw_sdbwd_hyp_myr`:** Computed under the hypothetical detached **`0.47 + 0.55 M☉ sdB+WD`** Peters (1964) assumption for **Buckets 1 & 2 non-CV sources only** (`N = 301` `< 13.8 Gyr`: `15` B1 + `75` B2 sub-day eclipsers + `211` B2 reflection/EW/R; **`21` known VSX CVs suppressed to `NaN`**, and all Bucket 3 pulsators/rotators set to `NaN`). For `sdB+dM`/`EW`/`R` binaries in Bucket 2, `τ_GW` is strictly an illustrative upper/reference bound — mass transfer and lower companion masses govern real evolution.

![Period-amplitude landscape and hypothetical GW bounds](../figures/fig2_period_amp_and_hyp_lisa_gw.png)

## 4. `P/k` Submultiple Fixes & Trap #18 Sparse Long-Period Null Test

### 4.1 Sub-day `P/k` Submultiple Resolution (`7` Fixed)

Using `_is_diurnal_integer_alias` (avoiding lunar-sideband over-masking at `5.0846 c/d` that blocked `UX UMa`), `resolve_bls_submultiple_period` resolved **`7/111`** sub-day BLS detections from `2×` to their fundamental period, increasing exact VSX period matches in B1+B2 from **`94/139` to `97/139`** (`2×` mismatches halved `8 → 4`):

| `source_id` | `div_k` | Resolved `P` | Score | Provenance | VSX Name | VSX Type | VSX `P` (d) |
|---|---:|---|---:|---|---|---|---|
| `404233147851724928` | `2` | 0.088956 d (128.10 m) | 63.3 | `NOT_IN_VSX` | — | — | — |
| `5698268012249950720` | `2` | 0.091148 d (131.25 m) | 75.1 | `VSX_GAIA_AUTO` | Gaia DR3 5698268012249950720 | E | 0.223072 |
| `2219505890166498048` | `2` | 0.162019 d (233.31 m) | 95.1 | `VSX_INDEPENDENT` | CzeV1431 | EA/HW | 0.1934485 |
| `1559987685901122304` | `2` | 0.196672 d (283.21 m) | 482.6 | `VSX_INDEPENDENT` | UX UMa | EA/WD+NL | 0.19667128 |
| `3117155669938231552` | `2` | 0.198790 d (286.26 m) | 217.6 | `VSX_INDEPENDENT` | [SBG2019] J096.6239-02.8462 | EA/HW | 0.198792 |
| `4250217932962860800` | `2` | 0.202335 d (291.36 m) | 164.0 | `VSX_GAIA_AUTO` | Gaia DR3 4250217932962860800 | E | 0.404673 |
| `1131845039229607680` | `2` | 0.234424 d (337.57 m) | 401.7 | `VSX_INDEPENDENT` | BMAM-V538 | EA/HW | 0.2344242 |

### 4.2 Trap #18 Geometric Permutation Null Test (`16/18` Sparse Rejected)

On all **`18`** sparse (`long_bls_n_nights ≤ 4`) `1.025–30 d` `BLIND_LONGP_DETACHED_ECLIPSER` triggers, a 200-trial exact zero-flat-core geometric permutation null test (`k_dip = max(n_dip4_nights, n_nights_obs)`) yielded a **median chance probability of `0.398`**, rejecting **`16`** chance alignments (`BLIND_FP_CHANCE_DIP_ALIGNMENT`, including the `DSCT|GDOR|SXPHE` mimic `509488266409862784`). **`12` clean long-period eclipsers survive** (`2` sparse passing `p_chance ≤ 0.05` + `10` multi-night `ng ≥ 6`):

| `source_id` | `ng` | `P` (d) | Depth (mag) | `LONO` | Trap #18 `p_chance` | Provenance | VSX Name | VSX Type |
|---|---:|---:|---:|---:|---:|---|---|---|
| `2196238712294719232` | 3 | 7.5422 d | 0.407 | 72.4 | 0.050 | `NOT_IN_VSX` | — | — |
| `2293288854167957632` | 3 | 12.4448 d | 0.683 | 55.6 | 0.005 | `NOT_IN_VSX` | — | — |
| `3041891144080677632` | 6 | 1.4226 d | 0.279 | 90.7 | — (`ng ≥ 5`) | `NOT_IN_VSX` | — | — |
| `2388630427989586176` | 10 | 3.3194 d | 0.896 | 40.8 | — (`ng ≥ 5`) | `NOT_IN_VSX` | — | — |
| `3137928983639894656` | 11 | 4.1527 d | 0.372 | 69.7 | — (`ng ≥ 5`) | `VSX_GAIA_AUTO` | Gaia DR3 3137928983639894656 | E |
| `6804593549787682176` | 13 | 1.2359 d | 0.292 | 13.5 | — (`ng ≥ 5`) | `VSX_GAIA_AUTO` | Gaia DR3 6804593549787682176 | E |
| `6838044958407933696` | 16 | 2.8102 d | 0.283 | 88.0 | — (`ng ≥ 5`) | `NOT_IN_VSX` | — | — |
| `2341459424948863232` | 20 | 1.9667 d | 0.328 | 97.9 | — (`ng ≥ 5`) | `NOT_IN_VSX` | — | — |
| `1228926384043772672` | 21 | 1.5295 d | 0.253 | 41.3 | — (`ng ≥ 5`) | `NOT_IN_VSX` | — | — |
| `6844758095371132800` | 21 | 3.1373 d | 0.319 | 115.2 | — (`ng ≥ 5`) | `NOT_IN_VSX` | — | — |
| `2612323938356781568` | 25 | 2.2393 d | 0.775 | 269.7 | — (`ng ≥ 5`) | `VSX_INDEPENDENT` | VSSP J220820.13-130957.2 | EA |
| `3010515995663287424` | 45 | 1.0453 d | 0.258 | 131.5 | — (`ng ≥ 5`) | `VSX_INDEPENDENT` | CSS_J053725.3-104554 | CWB |

![Phase-folded ZTF DR showcase](../figures/fig3_top_ultracompact_and_hwvir_showcase.png)

## 5. Blind Independent AAVSO VSX Benchmark & Trap Counts

- **Eclipsers (`EA/EB/EW/E/HW`, `CLEAN`, `n_ztf ≥ 40`):** **`72/108` (`66.7%`)** in Buckets 1+2 (`76/108` in any clean bucket B1–B3).
- **CVs / novalikes kept out of Bucket 1:** **`186/187`** (`83` explicitly flagged as `BLIND_FP_CV_OUTBURST_CONTAMINANT`).
- **Period ratios (B1+B2 vs. indep. VSX, `N = 139`):** **`97` exact (`1.00× ± 2%`)**, `12` at `0.50×` (classic `EW`/contact binary double-wave LS detection), `4` at `2.00×`.
- **Key empirical trap eliminations:** `3,248` Gaia `≤ 30″` blends/halos (Trap #5), `106` CV outbursters, `70` flat-core contradictions (Trap #14), `55` inverted-box/`85 s` dither dropouts (Trap #17), `30` out-of-band diurnal beats, `26` multi-OID offsets (Trap #3), `22` lunar-beat forest artifacts (Trap #14+#15), and **`16` sparse chance dip alignments (Trap #18)**.

![CMD and blind VSX benchmark](../figures/fig4_cmd_dereddening_and_vsx_benchmark.png)

## 6. Rapid `sdBV_p` Pulsator Highlights (`N = 4`) & Unlisted Sub-Day Eclipsers (`N = 55`)

- **Standout blue rapid pulsator candidates:** `2921084812241684608` (`G = 14.24`, `(BP-RP)₀ = -0.380`, `P = 7.26 min`, `amp = 0.030 mag`, `LONO = -57.5`, `VSX_GAIA_AUTO 'VAR'`) and `1869629264311492352` (`G = 15.69`, `(BP-RP)₀ = -0.334`, `P = 7.86 min`, `amp = 0.009 mag`, `LONO = -56.2`, `NOT_IN_VSX`).
- **Top unlisted sub-day eclipsers:** `3061898441775753216` (`167.4 min`, `116` nights, `LONO = 273.2`, `VSX_GAIA_AUTO`), `4082986745566106368` (`209.9 min`, `122` nights, `LONO = 208.1`, `NOT_IN_VSX`), `5702622559313845632` (`225.3 min`, `1.836 mag` deep, `NOT_IN_VSX`), and `2283172389416472320` (`530.1 min`, `61` nights, `NOT_IN_VSX`).

## 7. Reading the CSV Safely in Python/pandas

```python
import pandas as pd
df = pd.read_csv(
    "data/processed/color19_hotsd_cand_master.csv",
    dtype={"source_id": str, "vsx_name": str, "vsx_type": str, "vsx_provenance": str},
    keep_default_na=False,
    na_values=["", "null", "NULL", "nan", "NaN"],
)
```

---

## Resumen en Español

Barrido unificado de 4 motores (`2,0 min – 30,0 d`) sobre las **`26.955` candidatas a subenanas calientes (`hotsd`)** de Culpan+22 visibles en ZTF y **100 % disjuntas de `c016`** (`61.585` todo el cielo → `31.106` en ZTF → `4.151` excluidas por solapamiento con `c016`), con **`0` errores de descarga ZTF** (`25.395` curvas con `≥ 40` épocas) y `0` auto-emparejamientos Gaia `≤ 30"` (`min_sep = 0,5718"`).

- **Descubrimientos limpios:** **`707`** (**`544`** ausentes de VSX independiente): **`16`** en el cubo ultracompacto `sdB+WD`/LISA (recupera `PTF J0533+0209`, `ES Cet`, `ZTF J2228+4949`, `MGAB-V248`, `NADA-V123`, `1` `DQ+E` `BG CMi` con `τ_GW = NaN`, `1` `DSCT`, `1` `R:` y **`8` no revisadas pendientes de espectro**), **`472`** `HW Vir`/eclipsantes/reflexión (`55` sub-día no listadas), y **`219`** pulsantes `sdBV`/rotadores/imitadoras frías.
- **Mejoras aplicadas desde las auditorías previas:** resolvedor `P/k` (**`7`** fijadas, incluida **`UX UMa`** exacta a `0,196672 d`, `LONO = 482,6`), test nulo **Trampa #18** (**`16/18`** alineaciones dispersas rechazadas, mediana `p_chance = 0.398`), y `tau_gw_sdbwd_hyp_myr` honesto (`NaN` para `21` CVs y todo el cubo 3).
- **Benchmark ciego VSX:** **`72/108` (`66.7%`)** eclipsantes en B1+B2, **`186/187`** CVs fuera de B1, y **`97/139`** periodos exactos (`1,00× ± 2%`).
