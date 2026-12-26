# Color #19 — Unified 4-Engine `2 min – 30 d` Mega-Sweep of 26,955 Culpan+22 Hot Subdwarf Candidates (`v1.0`)

**Author:** Bustabad Alonso, Luis ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353)) · **GitHub:** [@luisbustabad-inv](https://github.com/luisbustabad-inv)
**License:** CC-BY 4.0 (tables, figures, report) · MIT (code, tests)

---

## 1. Verified Sample Funnel & Data Integrity

- **Parent catalog:** Culpan et al. (2022) `J/A+A/662/A40/hotsd` (Harvard VizieR, persisted in `culpan22_hotsd_funnel.json` & `phase1_summary.json`): **`61,585`** all-sky unique candidates → **`31,106`** ZTF-visible (`dec > -28°`, `G ≤ 20.0`) → **`4,151`** overlapping Color #16 (`knownhsd`) excluded → **`26,955` strictly disjoint candidates** (`0` overlap with `c016`).
- **Gaia DR3 astrometry & `≤ 30″` neighbor cones (IRSA `TAP_UPLOAD`):** `26,955 / 26,955` exact 64-bit `source_id` matches (`3,248` blends/halos, `4,680` physical wide companions, **`min_sep = 0.5718"`**, `0` self-matches).
- **Extinction-corrected color & `M_G` coverage:** `13,487` targets carry Gaia DR3 `GSPPHOT` `E(BP-RP)` (`bprp0_source = GAIA_GSPPHOT`); uncorrected high/low Galactic latitude sources use tightened blue color gates (`≤ +0.12` / `≤ +0.22` for Buckets 2–3; `≤ +0.08` / `≤ +0.15` for Bucket 1). **Parallax caveat:** **`125` / `391`** clean discoveries have `parallax_snr < 2.0` (`mg_abs = NaN`, `CONSISTENT_LOW_PLX_SNR_RPM`), so the `2.0 ≤ M_G ≤ 7.0` absolute-magnitude cut only constrains the subset with `parallax_snr ≥ 2.0`.
- **AAVSO VSX (Harvard VizieR, J2000):** `26,955 / 26,955` queried with `keep_default_na=False` (Trap #13 `"NA"` preserved); `VSX_GAIA_AUTO` rows excluded from independent ground truth.
- **SNAD ZTF DR light curves:** `26,955` cached (`30` reused local + `26,925` downloaded, **`0` download errors**; `25,920` with points, **`25,395` with `≥ 40` epochs**).
- **Two-layer hygiene & residual contamination estimate:** `blind_bucket` / `blind_class` are **100% blind to AAVSO VSX** (used strictly to score the VSX benchmark). Post-benchmark catalog hygiene removes **`14` / `85` (`16.5%`)** independent-VSX CVs/non-binary classical variables (`6` CVs + `8` classical). Because this step relies on existing VSX labels, **`0` known CVs/classical non-binaries applies strictly to the VSX-vetted subset** — an analogous **`~16%` residual contamination** may remain among the `320` unlisted candidates awaiting spectroscopy.

## 2. Final 5-Bucket Classification (`N = 26,955`)

| Bucket | Count | % |
|---|---:|---:|
| `ULTRACOMPACT_SDB_WD_GW_CANDIDATE` | **3** | 0.01% |
| `HW_VIR_ECLIPSER_OR_REFLECTION_BINARY` | **242** | 0.90% |
| `SDBV_PULSATOR_OR_PERIODIC_ROTATOR` | **146** | 0.54% |
| `CONTAMINANT_CV_OUTBURSTER_ALIAS_OR_BLEND` | **4,803** | 17.82% |
| `QUIET_OR_LOW_ZTF_HOTSD_CANDIDATE` | **21,761** | 80.73% |

**Total clean discoveries:** **`391`** (**`320`** absent from independent AAVSO VSX: `249` `NOT_IN_VSX` + `71` `VSX_GAIA_AUTO`).
**Clean Bucket breakdown:** B1 `3` ultra-compact GW candidates (`c019_ultracompact_gw_candidates.csv`); B2 `60` `HW Vir`/sub-day eclipsers + `11` Trap #18-vetted long-P eclipsers + `14` `2×` ellipsoidal/EBs + `157` reflection (`P ≤ 1.0 d`); B3 `5` rapid `sdBV_p` (`120–1650 s`) + `24` g-mode candidates (`P ≤ 0.15 d`) + `117` periodic rotators (`P > 0.15 d`).

![5-bucket breakdown and empirical traps](../figures/fig1_hotsd_cand_5bucket_and_traps.png)

## 3. Pure Ultra-Compact GW Candidates (Bucket 1, `N = 3`)

After removing blind `roche_2x` doubling (which previously inflated `ES Cet` `10.34 → 20.67 m` and `MGAB-V248` `27.95 → 55.90 m`), enforcing `orb_lono <= -15.0`, `A₂ ≥ 1.25 A₁`, `S/N(A₁) ≥ 3.8`, strict blue colors, the hot-subdwarf `2.0 ≤ M_G ≤ 7.0` locus, and coherent `IBWD`/`IBWD:` handling, **`3` ultracompact GW candidates populate Bucket 1** (`c019_ultracompact_gw_candidates.csv`):

| `source_id` | G | `M_G` (plx S/N) | `(BP−RP)₀` (source) | `P_orb` | `τ_GW` (Myr) | `f_GW` (mHz) | Amp | Score | Provenance | VSX Name (Type, `P_VSX`) |
|---|---:|---|---|---:|---:|---:|---:|---:|---|---|
| `4470568614447387776` | 16.01 | 5.45 (14.0σ) | +0.020 (`UNCORRECTED_LOW_LAT`) | 72.14 m | 62.57 | 0.462 | 0.060 | 300.0 | `VSX_GAIA_AUTO` | Gaia DR3 4470568614447387776 (`E`, 17986.32 m) |
| `1988156068027106304` | 19.24 | — | +0.047 (`UNCORRECTED_LOW_LAT`) | 28.56 m | — | 1.167 | 0.059 | 99.0 | `VSX_INDEPENDENT` | ZTF J2228+4949 (`IBWD`, 28.56 m) |
| `393168831058833536` | 15.06 | 4.19 (21.5σ) | -0.106 (`UNCORRECTED_LOW_LAT`) | 108.72 m | — | 0.307 | 0.056 | 300.0 | `VSX_INDEPENDENT` | NADA-V123 (`IBWD:`, 54.36 m) |

> **Transparency note on Bucket 1 systems & `τ_GW` scope:**
> - **`4470568614447387776`** (`P_orb = 72.14 min`, `2/P` power `0.831` vs `1/P` `0.004`, `M_G = +5.45` at `14.0σ`, detached `τ_GW = 62.6 Myr`, `f_GW = 0.462 mHz`, `gw_evolution_regime = DETACHED_POINT_MASS_GW_HYPOTHESIS`) is an unvetted **`VSX_GAIA_AUTO`** entry mislabeled `'E'` at a bogus `12.49 d` period — high-priority spectroscopic RV target (sample across the full `72.14 min` orbit to confirm `P` vs `P/2 = 36.07 min` and component masses!).
> - **`ZTF J2228+4949` (`1988156068027106304`)** (`P_orb = 28.56 min` exact `1.000×` VSX, `f_GW = 1.167 mHz`, `IBWD`, known Burdge+20 LISA verification binary) and **`NADA-V123` (`393168831058833536`)** (`P_orb = 108.72 min`, `M_G = +4.19` at `21.5σ`, `10.4σ` odd/even depth asymmetry in both `zg` and `zr`, `f_GW = 0.307 mHz`, VSX `IBWD:` lists `54.36 min`) are both retained coherently in Bucket 1 with **`gw_evolution_regime = MASS_TRANSFERRING_IBWD_NO_DETACHED_TAU_GW`** and **`tau_gw_myr = NaN`, `merges_within_hubble = False`**, because detached Peters (1964) inspiral times do not apply to mass-transferring `IBWD`/`IBWD:` systems.
> - **Removed former Bucket 1 impostors (all verified `tau_gw_myr = NaN`):** `ES Cet` (`10.34 m` exact `1×`, `CV` hygiene), `MGAB-V248` (`27.95 m` exact `1×`, `ZZ/GWLIB` → CV hygiene), `PTF J0533+0209` (`M_G = 8.54`, double WD → `BLIND_NON_HOTSD_WD_LOCUS`), `4134857413512031232` (`M_G = 9.21`), `ASASSN-V J072531.69-052307.6` (`M_G = 0.91`, `DSCT`), `BG CMi` (`DQ+E` → flickering veto), and weak `-6.8` to `-10.3` triggers.

![Period-amplitude landscape and ultra-compact GW bounds](../figures/fig2_period_amp_and_ultracompact_gw.png)

## 4. Period Repair (`±1..3 c/d`, `P/k`, `2×`) & Trap #18 Null Test (All `ng`)

### 4.1 Diurnal Aliases & Sub-Day `P/k` Submultiple Resolution

Phase 2 refined clean triggered curves in parallel: **`2477` orbital `±1..3 c/d` diurnal beats resolved** (rescuing **`CzeV1431`** to **`0.1934475 d`** vs VSX **`0.1934485 d`**, `BMAM-V465`, `STSP J191425`, `2MASS J18452298`, `[SBG2019] J306.4062`, `ZTF J171907`, and checking `WISE J1529` across the narrowed `k ≥ 5` sidereal mask), **`90` sub-day `P/k`** resolved, **`79` odd/even `2×` BLS promotions**, **`2` alias tie-breaks**, and **`112` long-P `P/k`** resolved (including **`VSSP J220820.13-130957.2`** now classified at exact **`1.1197 d`**!). Top 15 `P/k`-resolved clean detections:

> **Symmetric double-wave degeneracy note:** For `ORB_REFL` sinusoids without significant odd/even asymmetry (`< 3.8σ`), photometry alone cannot always distinguish a `1×` irradiated `sdB+dM` reflection binary from a `2×` equal-minima `EW`/ellipsoidal binary. Every `ORB_REFL` row publishes `period_2x_doublewave_d = 2 × primary_period_d` for follow-up RV checks. Note also that `[SBG2019] J088.7202+77.7617` (`dec = +77.76°`) genuinely favors `5.9110 c/d` (`0.1692 d`) over VSX's `4.9089 c/d` (`0.2037 d`) in both ZTF LS (`0.763` vs `0.081`) and BLS (`SNR = 35.0` vs `24.4`).

| `source_id` | `div_k` | Resolved `P` | Score | Provenance | VSX Name | VSX Type | VSX `P` (d) |
|---|---:|---|---:|---|---|---|---|
| `1866796475676061056` | `5` | 0.247436 d | 562.4 | `VSX_GAIA_AUTO` | Gaia DR3 1866796475676061056 | E | 0.456508 |
| `4477915074414082304` | `8` | 0.147070 d | 507.0 | `VSX_INDEPENDENT` | ATO J274.5791+06.8991 | EA/HW | 0.147069 |
| `1131845039229607680` | `2` | 0.234424 d | 401.7 | `VSX_INDEPENDENT` | BMAM-V538 | EA/HW | 0.2344242 |
| `944874014640011648` | `9` | 0.187285 d | 391.1 | `VSX_INDEPENDENT` | Konkoly J064029.1+385652.2 | EA/HW | 0.187284762 |
| `4200455960845144960` | `4` | 0.162290 d | 300.0 | `VSX_INDEPENDENT` | BMAM-V544 | EB: | 0.1622906 |
| `5702622559313845632` | `3` | 0.625961 d | 297.2 | `NOT_IN_VSX` | — | — | — |
| `4372175414820064000` | `6` | 0.344199 d | 234.1 | `VSX_INDEPENDENT` | BMAM-V431 | EA/HW | 0.344199 |
| `3117155669938231552` | `7` | 0.198790 d | 224.2 | `VSX_INDEPENDENT` | [SBG2019] J096.6239-02.8462 | EA/HW | 0.198792 |
| `1776038005611592320` | `2` | 0.218313 d | 193.6 | `NOT_IN_VSX` | — | — | — |
| `4299418535685816448` | `6` | 0.202464 d | 168.4 | `VSX_GAIA_AUTO` | Gaia DR3 4299418535685816448 | E | 0.404927 |
| `4250217932962860800` | `2` | 0.202335 d | 164.0 | `VSX_GAIA_AUTO` | Gaia DR3 4250217932962860800 | E | 0.404673 |
| `3287870754410263936` | `4` | 0.316347 d | 151.7 | `VSX_INDEPENDENT` | VSSP J045326.29+060647.7 | EA/HW | 0.3163463 |
| `1968673301791825920` | `10` | 0.170342 d | 146.6 | `VSX_GAIA_AUTO` | Gaia DR3 1968673301791825920 | E | 0.340684 |
| `4584765988052352768` | `3` | 0.219068 d | 119.8 | `VSX_INDEPENDENT` | BMAM-V696 | R | 0.219067 |
| `2048949573450878336` | `6` | 0.238352 d | 115.6 | `VSX_INDEPENDENT` | BMAM-V434 | EA/HW | 0.23834994 |

### 4.2 Trap #18 Exact Geometric Permutation Null Test (`12/24` Rejected, ALL `ng ≥ 3`)

Unlike the prior run that skipped `ng ≥ 5`, Trap #18 now tests **every** `BLIND_LONGP_DETACHED_ECLIPSER` trigger (`need_ng = min(max(3, ng_obs), k_dip)`, 200 trials, rejecting `p_chance > 0.025` for `ng ≤ 4` and `> 0.05` for `ng ≥ 5`), plus a continuous-sinusoid pulsator box-mimic veto (`harm_r2 ≥ 0.60`, killing the `CWB` Cepheid `CSS_J053725.3-104554`). Across **`24`** tested triggers (incl. `8` with `ng ≥ 5`), **`12`** were rejected (median `p_chance = 0.023`). All **`11`** surviving clean long-period eclipsers (`100%` absent from independent VSX):

| `source_id` | `ng` | `P` (d) | Depth (mag) | `LONO` | Trap #18 `p_chance` | Provenance | VSX Name | VSX Type |
|---|---:|---:|---:|---:|---:|---|---|---|
| `2293288854167957632` | 3 | 12.4448 d | 0.683 | 55.6 | 0.005 | `NOT_IN_VSX` | — | — |
| `4082544024640799232` | 4 | 1.9243 d | 0.270 | 14.2 | 0.010 | `NOT_IN_VSX` | — | — |
| `25359239262404352` | 4 | 4.2130 d | 0.296 | 17.0 | 0.000 | `NOT_IN_VSX` | — | — |
| `4291146390016066048` | 4 | 2.8052 d | 0.307 | 19.2 | 0.005 | `NOT_IN_VSX` | — | — |
| `3041891144080677632` | 6 | 1.4226 d | 0.279 | 90.7 | 0.005 | `NOT_IN_VSX` | — | — |
| `6804593549787682176` | 13 | 1.2359 d | 0.292 | 13.5 | 0.000 | `VSX_GAIA_AUTO` | Gaia DR3 6804593549787682176 | E |
| `2388630427989586176` | 16 | 1.6597 d | 0.894 | 52.5 | 0.000 | `NOT_IN_VSX` | — | — |
| `1228926384043772672` | 21 | 1.5295 d | 0.253 | 41.3 | 0.000 | `NOT_IN_VSX` | — | — |
| `6844758095371132800` | 21 | 3.1373 d | 0.319 | 115.2 | 0.000 | `NOT_IN_VSX` | — | — |
| `6838044958407933696` | 23 | 1.4051 d | 0.296 | 101.1 | 0.000 | `NOT_IN_VSX` | — | — |
| `2612323938356781568` | 42 | 1.1197 d | 0.774 | 346.8 | 0.000 | `VSX_INDEPENDENT` | VSSP J220820.13-130957.2 | EA |

![Phase-folded ZTF DR showcase](../figures/fig3_top_ultracompact_and_hwvir_showcase.png)

## 5. Blind Independent AAVSO VSX Benchmark & Period Accuracy

- **Eclipsers (`EA/EB/EW/E/HW`, `CLEAN`, `n_ztf ≥ 40`):** **`37/108` (`34.3%`)** blindly in B1+B2 (`39/108` any clean B1–B3). Why the other `71/108` are excluded: **`27`** are eclipsing CVs/novalikes (incl. `UX UMa`), **`14`** are cool mimics, **`10`** are `WD`-locus `EA/WD` (`M_G > 7.0`); among the **`57` non-CV hot-subdwarf-locus eclipsers**, blind recovery is **`37/57 (64.9%)`** (note: `DDE 176` `E+R` with `harm_r2 = 0.96` & `max_bright = 0.364` tripped the heavy flickering gate).
- **CVs / novalikes kept out of Bucket 1 (blind):** **`188/188`** (`156` flagged by outburst/flickering gate). **Post-benchmark VSX hygiene:** moved `6` CVs and `8` non-binary classical variables out of `85` blind-clean VSX-independent hits (`~16.5%` residual contamination caveat for unlisted stars).
- **Period accuracy (exact `1.00× ± 2%` vs. indep. VSX):** Blind B1+B2 **`64/77` (`83.1%`)** (`8` `0.5×`, `1` `2×`, `4` other); Final clean B1+B2 **`56/66` (`84.8%`)** (`8` `0.5×` mostly `EW` double-wave, `1` `2×` = `NADA-V123`, `1` other).
- **Band-edge `puls_period_s` cleanup:** **`0`** unvalidated or `[1650, 1800] s` band-edge noise values blanked to `NaN`.
- **Key empirical trap eliminations:** `3,248` Gaia `≤30″` blends/halos (Trap #5), `230` CV outburst/flickering, `82` cool-color mimics, `20` luminous `M_G < 2`, `97` `WD`-locus `M_G > 7`, `61` flat-core (Trap #14), `55` Trap #17, `28` Trap #14/15, `28` OOB beats, `18` OID offsets (Trap #3), and **`12` Trap #18**.

![CMD and blind VSX benchmark](../figures/fig4_cmd_dereddening_and_vsx_benchmark.png)

## 6. Rapid `sdBV_p` Pulsator Candidates (`120–1650 s`, `N = 5`)

| `source_id` | G | `M_G` | `(BP−RP)₀` | `P` (s) | Amp (mag) | `log₁₀(FAP_LONO)` | Provenance | VSX Name |
|---|---:|---:|---:|---:|---:|---:|---|---|
| `2921084812241684608` | 14.24 | 2.93 | -0.380 | 435.5 s | 0.030 | -57.5 | `VSX_GAIA_AUTO` | Gaia DR3 2921084812241684608 |
| `1869629264311492352` | 15.69 | 3.57 | -0.334 | 471.3 s | 0.009 | -56.2 | `NOT_IN_VSX` | — |
| `3060194160094589184` | 17.92 | low S/N | -0.199 | 688.5 s | 0.020 | -7.6 | `NOT_IN_VSX` | — |
| `389379540330182656` | 14.76 | 4.18 | +0.134 | 1126.1 s | 0.010 | -33.9 | `VSX_GAIA_AUTO` | Gaia DR3 389379540330182656 |
| `3498412078485447552` | 16.27 | 3.95 | -0.326 | 1349.1 s | 0.019 | -9.1 | `NOT_IN_VSX` | — |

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

Barrido unificado de 4 motores (`2,0 min – 30,0 d`) sobre las **`26,955` candidatas `hotsd` de Culpan+22** visibles en ZTF y **100 % disjuntas de `c016`** (embudo verificado en `phase1_summary.json`: **`61,585`** → **`31,106`** → `-4,151` → **`26,955`**; `0` errores ZTF, `25,395` curvas con `≥ 40` épocas, `min_sep = 0,5718"`).

- **Descubrimientos limpios:** **`391`** (**`320`** ausentes de VSX independiente; **`0` CVs conocidas, `0` pulsantes clásicas no binarias y `0` filas con `M_G < 2` o `> 7`** tras aplicar el locus astrofísico y la higiene post-benchmark).
- **Cubo 1 ultracompacto (`c019_ultracompact_gw_candidates.csv`, `N = 3`):** eliminado `roche_2x` (`ES Cet` `10,34 m`, `MGAB-V248` `27,95 m`). Sobrevive **`4470568614447387776`** (`72,14 m`, `τ_GW = 62,6 Myr` hipótesis separada), más **`ZTF J2228+4949`** (`28,56 m`, `IBWD`, `f_GW = 1,167 mHz`) y **`NADA-V123`** (`108,72 m`, `IBWD:`, `10,4σ` par/impar, `f_GW = 0,307 mHz`), ambas con **`τ_GW = NaN`** por ser sistemas `IBWD`/`IBWD:` con transferencia de masa.
- **Corrección de periodos y Trampa #18:** `2477` alias diurnos resueltos (incluida **`CzeV1431` exacta a `0,193448 d`**), **`56/66` (`84.8%`)** periodos exactos `1,00×` en B1+B2 final (`64/77` ciego), y **`12/24`** falsos tránsitos rechazados por la **Trampa #18** incluyendo los `ng ≥ 5` (mediana `p_chance = 0.023`).
