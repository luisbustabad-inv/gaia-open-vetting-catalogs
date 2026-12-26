# Color #20 — Independent ZTF DR & Multi-Survey Vetting of All 9,595 Gaia DR4 Exoplanet Candidates (`v1.0`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353)) · **GitHub:** [@luisbustabad-inv](https://github.com/luisbustabad-inv)

## Overview
- **First Gaia DR4 catalog in the series:** Audits all **`9,595`** candidate rows (**`9,581`** unique hosts; **`14`** dual-entry hosts) from `gaiadr4.gaia_exoplanet_candidates` (`8,225` `Gaia-ASOI-*`, `1,309` `Gaia-TROI-*`, `61` `Gaia-RVOI-*`), which contains **`100%`** of `gaiadr4.vari_planetary_transit` (`1,007` rows). Nine DR3-origin `source_id`s absent from `gaiadr4.gaia_source` were rescued from `gaiadr3.gaia_source`.
- **Exact Gaia DR4 epoch & time-scale alignment:** Uses **`ref_epoch = 2017.5`** (`MJD = 57936.375`), converts `transit_depth` from **`mmag`**, transforms `transit_reference_time` from **`BJD_TCB - 2455197.5`** to **`BJD_TDB`**, and transforms SNAD ZTF mid-exposure **`HMJD_UTC`** (`HJD_UTC - 2400000.5`) to **`BJD_TDB`** via `hmjd_utc_to_bjd_tdb` (**Trap #21** fix — eliminating up to `±8.3 min` double-Roemer shift).
- **Zero-error cross-survey coverage:** IRSA `gaia_dr3_source <= 30"` cones (**`753`** blends/halos, `min_sep = 0.633"`, `0` self-matches); IRSA `gaia_dr3_astrophys_param` stellar radii (**`7,865`** FLAME/GSP-Phot + **`1,391`** CMD fallback); Harvard VizieR `B/vsx/vsx` (`J2000`, `NA` preserved, `VSX_GAIA_AUTO` excluded from ground truth); unclipped dual-band SNAD ZTF DR (**`2,390`** curves, **`3,889`** unique hosts with `>=40` epochs, **`0`** download errors, `115.25 min` on 28 workers).
- **Robust median transit auditing & `SAT_DEEP_EB` removal:** Uses **always-median** depth estimation (never switching to `mean` on small samples or BLS boxes), **night-aware correlated-noise + empirical MAD error bars** for odd/even and `zg`/`zr` chromaticity tests (`>= 3` points on `>= 2` distinct nights per arm), **median + multi-night (`>= 2`) + Leave-One-Night-Out** 36-phase secondary-eclipse scanning, and **complete removal of `SAT_DEEP_EB` at `G < 12.6`** (where ZTF saturation dropouts previously misflagged `WASP-157`, `WASP-163`, `TOI-3682`, and `TOI-5194`).
- **Astrometric orbit separation (zero `ASOI`/`RVOI` in Bucket 1):** ZTF photometric quietness does *not* validate an astrometric/RV orbit. All ZTF-quiet `ASOI`/`RVOI` candidates reside in Bucket 2 (`UNRESOLVED_ASTROMETRIC_OR_SHALLOW_TRANSIT_CANDIDATE`), explicitly stratified by the IAU `13 M_Jup` deuterium-burning limit and solution quality: **`20`** well-constrained `m2_upper <= 13 M_Jup` planetary-mass candidates and **`45`** `13–84 M_Jup` brown-dwarf / super-Jupiter candidates.

## Final 5-Bucket Classification (`N = 9,595` candidate rows / `9,581` unique hosts)
| Bucket | Count | % | `ASOI` | `TROI` | `RVOI` |
|---|---:|---:|---:|---:|---:|
| `ZTF_DETECTED_TRANSIT_EXOPLANET_CANDIDATE` | **62** | 0.65% | 0 | 62 | 0 |
| `UNRESOLVED_ASTROMETRIC_OR_SHALLOW_TRANSIT_CANDIDATE` | **2,110** | 21.99% | 1,737 | 372 | 1 |
| `ECLIPSING_BINARY_HIERARCHICAL_TRIPLE_OR_STELLAR_MIMIC` | **152** | 1.58% | 146 | 4 | 2 |
| `GAIA_REJECTED_SB2_ALIAS_OR_HALO_FALSE_POSITIVE` | **598** | 6.23% | 460 | 138 | 0 |
| `SOUTHERN_SKY_LOW_ZTF_OR_SATURATED_BRIGHT_HOST` | **6,673** | 69.55% | 5,882 | 733 | 58 |

### Bucket 1 Breakdown (`62` ZTF-Detected `Gaia-TROI` Transit Candidates — `0` `ASOI`/`RVOI`)
- **By detection tier:** **`34`** strong planetary-radius (`SNR >= 5.0`, `LONO >= 5.0`, `R_p <= 1.8 R_Jup` when known) + **`28`** moderate-SNR or inflated/RV-needed (`1.8 < R_p <= 2.5 R_Jup`).
- **By external literature/VSX status:** **`33`** already-known exoplanets (`known_system`, `gaia_confirmed_id`, or VSX `EP`, incl. `Gaia-TROI-00030`), **`1`** VSX `ROT` host (`Gaia-TROI-00930`), and **`27`** truly unlisted (`NOT_IN_VSX`) ZTF-detected `Gaia-TROI` candidates (**`15`** strong `SNR >= 5, LONO >= 5, R_p <= 1.8 R_Jup`).

## New Empirical Discovery — Trap #19 (Gaia DR4 Exoplanet Tables)
1. **`gaiadr4.vari_planetary_transit` omits the `comments` column** present in `gaiadr4.gaia_exoplanet_candidates`, silently hiding **`87 / 1,007` (`8.6%`) `REJECTED` transits** from anyone querying `vari_planetary_transit` alone.
2. `gaiadr4.gaia_exoplanet_candidates` also contains **`26` `SB2` + `1` `SB2?` + `3` `SPURIOUS` (incl. `Gaia-3` = `Gaia-ASOI-00001`!) + `1` `DIB` + `1` `SIB`** (`119` comment-vetoed rows total).
   - **Note on `Gaia-3` (`HIP 66074`, `source_id = 1712614124767394816`, `G = 9.77`):** `Gaia-3 b` is a literature RV-confirmed eccentric giant planet (Sozzetti et al. 2023), *not* a discredited planet; however, ESA's own `gaiadr4.gaia_exoplanet_candidates` table tags its DR3 astrometric solution as `SPURIOUS` (see also `gaiadr4.spurious_signal` and its omission from `gaiadr4.nss_two_body_orbit`). We flag this explicitly in `is_confirmed_host_with_dr4_spurious_astrometry` while keeping the blind Trap #19 comment veto faithful to DR4's official flag.
3. **`21` unique hosts** overlap official **`gaiadr4.vari_eclipsing_binary`** (`CO Ant`, `VZ Cep`, `NSVS 5923209`, `NSVS 3947988`, `V0873 Per`, `WASP-121`, plus `2` `REJECTED` TROIs).

## Additional Traps Applied
- **Trap #16 (Incompatible-period EB or PSF-blended background eclipser):** **`5`** `Gaia-ASOI`/`RVOI` hosts show crisp, high-duty, multi-night (`bls_n_nights >= 5`, `bls_n_in >= 6`, `>= 2` pts in each band, `dep >= 3.5 × ZTF MAD` & `>= 3.5 × LS_amp`, `bls_n_flat_core == 0`) short-period ZTF eclipsing binaries incompatible with Gaia's long astrometric/RV orbit. Physically, each case is either a **hierarchical triple EB** *or* an **unassociated background EB blended inside ZTF's `~2"` PSF**; `ROT`/erratic `YSO` dippers are routed separately to `BLIND_STELLAR_MASS_OR_ACTIVE_ROTATOR_MIMIC`.
- **Trap #18 (Sparse geometric permutation null test, applied to `bls_ng <= 4` triggers where `>= 3`-night null matches `n_nights_obs`):** **`213/546`** tested flat-core-clean `P >= 1.025 d` BLS triggers rejected as chance dip alignments (median `p_chance = 0.131` across all `ng >= 3` diagnostic runs; veto strictly applied at `bls_ng <= 4`).
- **`P/k` submultiple resolution:** **`50`** BLS harmonic multiples resolved to true `1×` orbital period.
- **Gaia DR4 `0.5×` half-period transit rescues (`2× P_Gaia`):** `TOI-5661` (`P_Gaia = 1.41641 d` → `2.83282 d`, `d_ZTF = 24.3 mmag`, `LONO = 9.6`), `Gaia-TROI-00955` (`P_Gaia = 4.58568 d` → `9.17137 d`, `d_ZTF = 11.0 mmag`, `LONO = 5.2`), `TOI-6166` (`P_Gaia = 0.60068 d` → `1.20136 d`, `d_ZTF = 20.8 mmag`, `LONO = 6.3`)

## Double-Blind Benchmark & `Gaia-1..14` Confirmed Controls
- **Double-blind & NASA Exoplanet Archive (`toi` + `pscomppars` `<= 4"`) benchmark:** Confirmed exoplanet controls (`pscomppars` / `KP` / `CP`, excluding TESS `FP` such as `Gaia-TROI-00543` = `TOI-4000.01`): **`5/5`** non-EB; unconfirmed TESS `PC`/`APC` candidates: **`24/24`** non-EB; `Gaia-TROI` with external `TOI`/planet period-ratio mismatches (`0.5×`, `0.11×`, `0.67×`): **`413`** flagged explicitly in `ext_period_ratio_gaia`! All `known_system` non-`REJECTED` ZTF-detected TROIs: **`31/31` (`100.0%`)** retained without false EB veto.
- **Independent VSX `EA/EB/EW/E` eclipsers:** **`5/10` (`50.0%`, Wilson 95% CI: `23.7%–76.3%`)** caught as EB/blend/rejected. *Sample-size caveat:* `N = 10` ZTF-measurable VSX EBs is a small sample (the uncaught systems are bright `Kepler` shallow/grazing EBs whose Gaia `P_tr` is missing or below ZTF's floor); as a larger negative control, **`21/21` (`100%`)** of all-sky `gaiadr4.vari_eclipsing_binary` overlaps are caught.

| Confirmed ID | Candidate ID | Gaia `source_id` | `G` | `dec` | `d_Gaia` (mmag) | `d_ZTF` (mmag) | `LONO` | Comments | Blind Class |
|---|---|---|---:|---:|---:|---:|---:|---|---|
| `Gaia-1` | `Gaia-TROI-00001` | `3026325426682637824` | 13.01 | -0.6 | 17.31 | 15.66 | 7.01 | — | `BLIND_ZTF_STRONG_PLANETARY_TRANSIT_TROI` |
| `Gaia-10` | `Gaia-ASOI-07745` | `6064303438971713920` | 7.82 | -55.6 | — | — | — | `Gaia-RVOI-00047` | `BLIND_SOUTHERN_DEC_LE_M28` |
| `Gaia-11` | `Gaia-ASOI-07743` | `5245128209236783616` | 7.60 | -67.0 | — | — | — | `Gaia-RVOI-00050` | `BLIND_SOUTHERN_DEC_LE_M28` |
| `Gaia-12` | `Gaia-ASOI-07740` | `5464191469967685504` | 9.02 | -30.0 | — | — | — | `Gaia-RVOI-00049` | `BLIND_SOUTHERN_DEC_LE_M28` |
| `Gaia-13` | `Gaia-ASOI-07739` | `1289189723013472000` | 6.67 | 32.0 | — | — | — | `Gaia-RVOI-00048` | `BLIND_SATURATED_BRIGHT_G12P6` |
| `Gaia-14` | `Gaia-ASOI-07922` | `2421123474787861120` | 8.83 | -12.8 | — | — | — | — | `BLIND_SATURATED_BRIGHT_G12P6` |
| `Gaia-2` | `Gaia-TROI-00002` | `1107980654748582144` | 11.21 | 67.2 | 15.55 | — | — | — | `BLIND_SATURATED_BRIGHT_G12P6` |
| `Gaia-3` | `Gaia-ASOI-00001` | `1712614124767394816` | 9.77 | 75.0 | — | — | — | `SPURIOUS` | `BLIND_FP_DR4_COMMENT_VETO` |
| `Gaia-4` | `Gaia-ASOI-00047` | `1457486023639239296` | 11.93 | 31.7 | — | — | — | — | `BLIND_SATURATED_BRIGHT_G12P6` |
| `Gaia-5` | `Gaia-ASOI-00015` | `2074815898041643520` | 13.23 | 41.9 | — | — | — | — | `BLIND_ZTF_QUIET_BD_OR_SUPERJUP_ORBIT_13_84MJUP` |
| `Gaia-6` | `Gaia-ASOI-00009` | `1610837178107032192` | 8.21 | 57.6 | — | — | — | — | `BLIND_SATURATED_BRIGHT_G12P6` |
| `Gaia-7` | `Gaia-ASOI-02085` | `149005270337201792` | 7.91 | 23.6 | — | — | — | — | `BLIND_SATURATED_BRIGHT_G12P6` |
| `Gaia-8` | `Gaia-ASOI-06437` | `6833477002991093888` | 8.41 | -19.3 | — | — | — | — | `BLIND_SATURATED_BRIGHT_G12P6` |
| `Gaia-9` | `Gaia-ASOI-07830` | `1328866562170960384` | 6.46 | 33.9 | — | — | — | — | `BLIND_SATURATED_BRIGHT_G12P6` |

## Truly Unlisted (`NOT_IN_VSX`) ZTF-Detected `Gaia-TROI` Candidates (`27` total; `15` strong `SNR≥5, LONO≥5, R_p≤1.8 R_J`)
*Note: Already-cataloged exoplanets (`Gaia-TROI-00030` = VSX `EP`) and VSX `ROT` (`Gaia-TROI-00930`) are excluded from this unlisted table. Companion radii `R_p` assume zero third-light dilution and require RV mass confirmation to separate inflated hot Jupiters from grazing EBs or brown dwarfs.*

| Candidate ID | Gaia `source_id` | `G` | `P` (d) | `d_Gaia` | `d_ZTF` | `R_★` (`src`) | `R_p` (`R_J`) | `SNR` | `LONO` | `n_ng` | Tier |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `Gaia-TROI-00956` | `2081921904248304128` | 14.22 | 2.53036 | 16.56 | 19.13 | 1.74 (FLAME) | 2.23 | 15.23 | 14.78 | 46 | `CAND/INFL` |
| `Gaia-TROI-00902` | `1814742056157850112` | 14.33 | 1.78635 | 15.82 | 16.03 | 1.96 (CMD_EST) | 2.30 | 15.05 | 14.30 | 66 | `CAND/INFL` |
| `Gaia-TROI-00957` | `2083888312075947008` | 14.32 | 2.45014 | 19.30 | 15.32 | 1.49 (FLAME) | 1.72 | 14.72 | 13.75 | 60 | `STRONG` |
| `Gaia-TROI-00943` | `2008099972007162368` | 14.00 | 2.75558 | 20.10 | 16.92 | 1.00 (FLAME) | 1.21 | 14.31 | 13.13 | 45 | `STRONG` |
| `Gaia-TROI-00966` | `2124807496284455680` | 14.79 | 3.12852 | 14.19 | 15.01 | 1.15 (FLAME) | 1.31 | 13.43 | 12.75 | 58 | `STRONG` |
| `Gaia-TROI-00960` | `2090769708671011200` | 14.84 | 1.82179 | 18.04 | 22.92 | 0.85 (FLAME) | 1.20 | 12.44 | 11.71 | 27 | `STRONG` |
| `Gaia-TROI-00910` | `1847414559573241088` | 14.14 | 2.41558 | 9.79 | 8.03 | 1.44 (FLAME) | 1.20 | 12.20 | 11.60 | 98 | `STRONG` |
| `Gaia-TROI-01095` | `4599299474482300160` | 14.56 | 6.87663 | 13.04 | 12.59 | 1.04 (FLAME) | 1.09 | 10.01 | 9.37 | 36 | `STRONG` |
| `Gaia-TROI-01067` | `4288889131332101632` | 13.95 | 1.13277 | 15.97 | 15.89 | 1.49 (FLAME) | 1.75 | 9.43 | 8.95 | 70 | `STRONG` |
| `Gaia-TROI-00903` | `1815222370945824768` | 14.12 | 1.89229 | 8.99 | 7.35 | 1.37 (FLAME) | 1.10 | 9.20 | 8.85 | 111 | `STRONG` |
| `Gaia-TROI-01091` | `4575807996243052032` | 13.01 | 2.90006 | 13.35 | 10.41 | 1.38 (FLAME) | 1.31 | 8.61 | 8.57 | 78 | `STRONG` |
| `Gaia-TROI-00906` | `1832979105797142016` | 13.61 | 1.43534 | 9.21 | 10.70 | 2.06 (CMD_EST) | 1.99 | 9.44 | 8.34 | 72 | `CAND/INFL` |
| `Gaia-TROI-00909` | `1844929628936584448` | 14.30 | 2.41575 | 10.74 | 8.33 | 1.59 (FLAME) | 1.35 | 8.54 | 8.20 | 58 | `STRONG` |
| `Gaia-TROI-00946` | `2040054837923556608` | 14.63 | 4.64339 | 18.21 | 10.30 | 1.39 (FLAME) | 1.32 | 7.37 | 7.88 | 34 | `STRONG` |
| `Gaia-TROI-01023` | `3091110404139103104` | 14.20 | 1.37044 | 11.34 | 10.78 | 1.47 (CMD_EST) | 1.42 | 8.50 | 7.72 | 42 | `STRONG` |
| `Gaia-TROI-01210` | `5715437294324068864` | 14.31 | 2.46009 | 14.05 | 10.23 | 1.98 (CMD_EST) | 1.86 | 10.93 | 5.95 | 31 | `CAND/INFL` |
| `Gaia-TROI-01070` | `4297708932554335616` | 13.93 | 1.82422 | 10.46 | 8.54 | 2.08 (CMD_EST) | 1.79 | 6.84 | 5.70 | 66 | `STRONG` |
| `Gaia-TROI-01100` | `4611202821724054656` | 14.52 | 1.95794 | 27.08 | 19.86 | 0.83 (FLAME) | 1.09 | 6.69 | 5.45 | 16 | `STRONG` |
| `Gaia-TROI-00845` | `413428264820304896` | 13.12 | 3.94851 | 16.04 | 16.06 | 1.38 (FLAME) | 1.63 | 6.59 | 5.42 | 22 | `STRONG` |
| `Gaia-TROI-01190` | `5618946769512988800` | 13.89 | 4.62984 | 13.34 | 17.64 | 1.68 (FLAME) | 2.07 | 6.16 | 5.19 | 17 | `CAND/INFL` |
| `Gaia-TROI-00949` | `2046435097748694272` | 14.69 | 7.83024 | 21.80 | 22.01 | 1.57 (FLAME) | 2.17 | 7.90 | 5.08 | 11 | `CAND/INFL` |
| `Gaia-TROI-00851` | `452111454699764736` | 14.25 | 5.59597 | 16.70 | 9.94 | 0.98 (FLAME) | 0.91 | 5.75 | 4.49 | 34 | `CAND/INFL` |
| `Gaia-TROI-01269` | `6261773150310205440` | 12.91 | 1.26494 | 7.19 | 21.69 | 0.92 (FLAME) | 1.26 | 6.12 | 4.19 | 12 | `CAND/INFL` |
| `Gaia-TROI-01050` | `4074489655299745792` | 13.46 | 2.10979 | 9.45 | 11.88 | 1.69 (FLAME) | 1.72 | 10.19 | 4.05 | 37 | `CAND/INFL` |
| `Gaia-TROI-00912` | `1857248110544703232` | 14.56 | 1.30320 | 15.92 | 6.79 | 1.08 (FLAME) | 0.83 | 4.10 | 3.88 | 39 | `CAND/INFL` |
| `Gaia-TROI-01030` | `3234379999051429888` | 14.47 | 0.75631 | 14.60 | 10.76 | 1.07 (FLAME) | 1.03 | 4.75 | 3.85 | 25 | `CAND/INFL` |
| `Gaia-TROI-01058` | `4214863686344381056` | 14.29 | 0.85935 | 14.70 | 8.15 | 0.87 (FLAME) | 0.73 | 4.03 | 3.73 | 29 | `CAND/INFL` |

## Figures
- [fig1_dr4_exo_5bucket_and_trap19.png](../figures/fig1_dr4_exo_5bucket_and_trap19.png)
- [fig2_ztf_vs_gaia_transit_depths_and_masses.png](../figures/fig2_ztf_vs_gaia_transit_depths_and_masses.png)
- [fig3_ztf_confirmed_dr4_transits_and_eb_mimics.png](../figures/fig3_ztf_confirmed_dr4_transits_and_eb_mimics.png)
- [fig4_double_blind_benchmark_and_cmd.png](../figures/fig4_double_blind_benchmark_and_cmd.png)

## Resumen en Español
Primer catálogo **Gaia DR4** de la serie: audita las **`9,595` candidatas a exoplaneta** (**`9,581` anfitriones únicos**; `14` anfitriones con doble entrada) de `gaiadr4.gaia_exoplanet_candidates` (que incluye el `100%` de `gaiadr4.vari_planetary_transit`, `1,007` filas) usando época exacta **`2017.5`**, conversión **`mmag`**, alineación **`TCB → BJD_TDB`**, radios estelares oficiales **Gaia DR3 FLAME/GSP-Phot** (`7,865` anfitriones + fallback CMD), curvas **SNAD ZTF DR** sin recorte sigma (`2,390` descargadas, **`0` errores**), conos **IRSA `≤30"`** (`753` mezclas/halos, `0` auto-emparejamientos) y **AAVSO VSX** (`J2000`, `NA` preservado).
- **Estimador robusto en mediana y separación astrométrica:** todos los estimadores de profundidad usan **mediana** + errores robustos por noche, se eliminó la regla `SAT_DEEP_EB` (`G < 12.6`), y las **`ASOI`/`RVOI`** silenciosas en ZTF salen del cubo 1 al cubo 2 (**`20`** con `m2_upper ≤ 13 M_Jup` y **`45`** en `13–84 M_Jup`, todas con solución bien acotada). Especificidad en `TROI` conocidas detectadas en ZTF: **`31/31` (`100.0%`)**.
- **Trampa #19 descubierta en Gaia DR4:** `gaiadr4.vari_planetary_transit` **no incluye la columna `comments`**, ocultando **`87 / 1,007` (`8.6%`) tránsitos `REJECTED`**, además de **`26` `SB2`, `1` `SB2?`, `3` `SPURIOUS` (incluida `Gaia-3` / `HIP 66074`, planeta real en VR cuya órbita astrométrica DR3 fue marcada `SPURIOUS` por ESA en DR4), `1` `DIB`, `1` `SIB`** y **`21` anfitriones únicos** solapados con `gaiadr4.vari_eclipsing_binary`.
- **Resultados principales:** **`62` `Gaia-TROI` con tránsito detectado en ZTF** (**`34`** fuertes `SNR≥5, LONO≥5, R_p≤1.8 R_Jup`, **`28`** moderadas/infladas `1.8–2.5 R_Jup`; **`27`** verdaderamente no listadas `NOT_IN_VSX`, **`15`** fuertes; **`Gaia-1`** recuperada en **`15.66 mmag`** frente a **`17.31 mmag`** de Gaia DR4); **`5`** EBs de periodo incompatible o mezclas en PSF (`Trap #16`); y **`213/546`** alineaciones casuales descartadas (`Trap #18`).
