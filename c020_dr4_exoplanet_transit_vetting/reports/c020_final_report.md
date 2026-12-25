# Color #20 — Independent ZTF DR & Multi-Survey Vetting of All 9,595 Gaia DR4 Exoplanet Candidates (`v1.0`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353)) · **GitHub:** [@luisbustabad-inv](https://github.com/luisbustabad-inv)

## Overview
- **First Gaia DR4 catalog in the series:** Audits all **`9,595`** candidate rows (**`9,581`** unique hosts; **`14`** dual-entry hosts) from `gaiadr4.gaia_exoplanet_candidates` (`8,225` `Gaia-ASOI-*`, `1,309` `Gaia-TROI-*`, `61` `Gaia-RVOI-*`), which contains **`100%`** of `gaiadr4.vari_planetary_transit` (`1,007` rows). Nine DR3-origin `source_id`s absent from `gaiadr4.gaia_source` were rescued from `gaiadr3.gaia_source`.
- **Exact Gaia DR4 epoch & time-scale alignment:** Uses **`ref_epoch = 2017.5`** (`MJD = 57936.375`), converts `transit_depth` from **`mmag`**, transforms `transit_reference_time` from **`BJD_TCB - 2455197.5`** to **`BJD_TDB`**, and transforms Palomar ZTF mid-exposure `MJD_UTC` to **`BJD_TDB`**.
- **Zero-error cross-survey coverage:** IRSA `gaia_dr3_source <= 30"` cones (**`753`** blends/halos, `min_sep = 0.633"`, `0` self-matches); Harvard VizieR `B/vsx/vsx` (`J2000`, `NA` preserved, `VSX_GAIA_AUTO` excluded from ground truth); unclipped dual-band SNAD ZTF DR (**`6,437`** curves, **`3,889`** unique hosts with `>=40` epochs, **`0`** download errors, `115.25 min` on 28 workers).
- **Calibrated secondary-eclipse scan:** During forensic auditing, we caught that a naive mean-based 36-phase secondary scan produced false EB vetoes from single noisy nights; replacing it with a **median + multi-night (`>= 2` nights) + Leave-One-Night-Out** secondary scan eliminated those false alarms and rescued real confirmed planets (incl. `HAT-P-65`, `TOI-6385`, `TOI-6910`, `TOI-3710`, `TOI-4777`, and unlisted `Gaia-TROI` candidates).

## Final 5-Bucket Classification (`N = 9,595` candidate rows / `9,581` unique hosts)
| Bucket | Count | % | `ASOI` | `TROI` | `RVOI` |
|---|---:|---:|---:|---:|---:|
| `CONFIRMED_OR_ZTF_VALIDATED_EXOPLANET_CANDIDATE` | **118** | 1.23% | 65 | 53 | 0 |
| `UNRESOLVED_ASTROMETRIC_OR_SHALLOW_TRANSIT_CANDIDATE` | **2,041** | 21.27% | 1,673 | 367 | 1 |
| `ECLIPSING_BINARY_HIERARCHICAL_TRIPLE_OR_STELLAR_MIMIC` | **175** | 1.82% | 146 | 27 | 2 |
| `GAIA_REJECTED_SB2_ALIAS_OR_HALO_FALSE_POSITIVE` | **594** | 6.19% | 459 | 135 | 0 |
| `SOUTHERN_SKY_LOW_ZTF_OR_SATURATED_BRIGHT_HOST` | **6,667** | 69.48% | 5,882 | 727 | 58 |

## New Empirical Discovery — Trap #19 (Gaia DR4 Exoplanet Tables)
1. **`gaiadr4.vari_planetary_transit` omits the `comments` column** present in `gaiadr4.gaia_exoplanet_candidates`, silently hiding **`87 / 1,007` (`8.6%`) `REJECTED` transits** from anyone querying `vari_planetary_transit` alone.
2. `gaiadr4.gaia_exoplanet_candidates` also contains **`26` `SB2` + `1` `SB2?` + `3` `SPURIOUS` (incl. `Gaia-3` = `Gaia-ASOI-00001`!) + `1` `DIB` + `1` `SIB`** (`119` comment-vetoed rows total).
3. **`21` unique hosts** overlap official **`gaiadr4.vari_eclipsing_binary`** (`CO Ant`, `VZ Cep`, `NSVS 5923209`, `NSVS 3947988`, `V0873 Per`, `WASP-121`, plus `2` `REJECTED` TROIs).

## Additional Traps Applied
- **Trap #16 (Hierarchical triple EBs):** **`82`** `Gaia-ASOI`/`RVOI` hosts show clean deep short-period ZTF eclipsing binaries incompatible with Gaia's long astrometric/RV orbit (`51/82` with `>= 5` eclipse nights; e.g. `Gaia-ASOI-03889`, `G = 14.33`, `P_NSS = 1,090.7 d` vs `P_ZTF = 3.081 d`, `dep = 367 mmag`, `10` nights, `LONO = 69.9`, and `Gaia-ASOI-01832`, `G = 13.65`, `P_NSS = 1,685.2 d` vs `P_ZTF = 4.486 d`, `13` nights, `LONO = 29.7`).
- **Trap #18 (Sparse geometric permutation null test):** **`209/674`** sparse `P >= 1.025 d`, `n_nights <= 4` BLS triggers rejected as chance dip alignments (median `p_chance = 0.040`).
- **`P/k` submultiple resolution:** **`37`** BLS harmonic multiples resolved to true `1×` orbital period.

## Double-Blind Benchmark & `Gaia-1..14` Confirmed Controls
- **Known `Gaia-TROI` (`dec > -28°`, `G >= 12.6`, `n_ZTF >= 40`, clean halo):** **`23/273`** directly confirmed in ZTF DR (most others have shallow depths below ZTF's `~10–15 mmag` floor); **`11`** flagged by EB/odd-even/chromatic/BLS vetoes.
- **Independent VSX `EA/EB/EW/E` eclipsers:** **`5/10` (`50.0%`)** caught as EB/triple/rejected (the `5` uncaught are bright `Kepler` shallow/grazing EBs whose Gaia `P_tr` is missing or below ZTF floor).

| Confirmed ID | Candidate ID | Gaia `source_id` | `G` | `dec` | `d_Gaia` (mmag) | `d_ZTF` (mmag) | `LONO` | Blind Class |
|---|---|---|---:|---:|---:|---:|---:|---|
| `Gaia-1` | `Gaia-TROI-00001` | `3026325426682637824` | 13.01 | -0.6 | 17.31 | 16.76 | 6.89 | `BLIND_ZTF_TRANSIT_CONFIRMED_TROI` |
| `Gaia-10` | `Gaia-ASOI-07745` | `6064303438971713920` | 7.82 | -55.6 | — | — | — | `BLIND_SOUTHERN_DEC_LE_M28` |
| `Gaia-11` | `Gaia-ASOI-07743` | `5245128209236783616` | 7.60 | -67.0 | — | — | — | `BLIND_SOUTHERN_DEC_LE_M28` |
| `Gaia-12` | `Gaia-ASOI-07740` | `5464191469967685504` | 9.02 | -30.0 | — | — | — | `BLIND_SOUTHERN_DEC_LE_M28` |
| `Gaia-13` | `Gaia-ASOI-07739` | `1289189723013472000` | 6.67 | 32.0 | — | — | — | `BLIND_SATURATED_BRIGHT_G12P6` |
| `Gaia-14` | `Gaia-ASOI-07922` | `2421123474787861120` | 8.83 | -12.8 | — | — | — | `BLIND_SATURATED_BRIGHT_G12P6` |
| `Gaia-2` | `Gaia-TROI-00002` | `1107980654748582144` | 11.21 | 67.2 | 15.55 | — | — | `BLIND_SATURATED_BRIGHT_G12P6` |
| `Gaia-3` | `Gaia-ASOI-00001` | `1712614124767394816` | 9.77 | 75.0 | — | — | — | `BLIND_FP_DR4_COMMENT_VETO` |
| `Gaia-4` | `Gaia-ASOI-00047` | `1457486023639239296` | 11.93 | 31.7 | — | — | — | `BLIND_SATURATED_BRIGHT_G12P6` |
| `Gaia-5` | `Gaia-ASOI-00015` | `2074815898041643520` | 13.23 | 41.9 | — | — | — | `BLIND_ZTF_CLEAN_HIGHPROB_ORBITAL_PLANET` |
| `Gaia-6` | `Gaia-ASOI-00009` | `1610837178107032192` | 8.21 | 57.6 | — | — | — | `BLIND_SATURATED_BRIGHT_G12P6` |
| `Gaia-7` | `Gaia-ASOI-02085` | `149005270337201792` | 7.91 | 23.6 | — | — | — | `BLIND_SATURATED_BRIGHT_G12P6` |
| `Gaia-8` | `Gaia-ASOI-06437` | `6833477002991093888` | 8.41 | -19.3 | — | — | — | `BLIND_SATURATED_BRIGHT_G12P6` |
| `Gaia-9` | `Gaia-ASOI-07830` | `1328866562170960384` | 6.46 | 33.9 | — | — | — | `BLIND_SATURATED_BRIGHT_G12P6` |

## Top 20 Newly ZTF-Validated Unlisted `Gaia-TROI` Transits (`29` total)
| Candidate ID | Gaia `source_id` | `G` | `P` (d) | `d_Gaia` (mmag) | `d_ZTF` (mmag) | `SNR` | `LONO` | `n_ng` | VSX |
|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| `Gaia-TROI-00902` | `1814742056157850112` | 14.33 | 1.78635 | 15.82 | 15.85 | 14.74 | 14.07 | 66 | `NOT_IN_VSX` |
| `Gaia-TROI-00956` | `2081921904248304128` | 14.22 | 2.53036 | 16.56 | 17.80 | 14.17 | 13.59 | 46 | `NOT_IN_VSX` |
| `Gaia-TROI-00966` | `2124807496284455680` | 14.79 | 3.12852 | 14.19 | 15.30 | 13.60 | 13.16 | 58 | `NOT_IN_VSX` |
| `Gaia-TROI-00957` | `2083888312075947008` | 14.32 | 2.45014 | 19.30 | 14.31 | 13.63 | 12.39 | 59 | `NOT_IN_VSX` |
| `Gaia-TROI-00943` | `2008099972007162368` | 14.00 | 2.75558 | 20.10 | 15.60 | 13.19 | 11.69 | 46 | `NOT_IN_VSX` |
| `Gaia-TROI-00960` | `2090769708671011200` | 14.84 | 1.82179 | 18.04 | 20.71 | 11.31 | 10.67 | 27 | `NOT_IN_VSX` |
| `Gaia-TROI-00910` | `1847414559573241088` | 14.14 | 2.41558 | 9.79 | 7.20 | 10.84 | 10.43 | 94 | `NOT_IN_VSX` |
| `Gaia-TROI-01095` | `4599299474482300160` | 14.56 | 6.87663 | 13.04 | 12.90 | 10.26 | 9.49 | 35 | `NOT_IN_VSX` |
| `Gaia-TROI-00909` | `1844929628936584448` | 14.30 | 2.41575 | 10.74 | 9.33 | 9.40 | 8.51 | 54 | `NOT_IN_VSX` |
| `Gaia-TROI-01067` | `4288889131332101632` | 13.95 | 1.13277 | 15.97 | 15.68 | 9.06 | 8.07 | 67 | `NOT_IN_VSX` |
| `Gaia-TROI-00903` | `1815222370945824768` | 14.12 | 1.89229 | 8.99 | 6.64 | 8.36 | 7.94 | 111 | `NOT_IN_VSX` |
| `Gaia-TROI-00906` | `1832979105797142016` | 13.61 | 1.43534 | 9.21 | 9.90 | 8.76 | 7.76 | 72 | `NOT_IN_VSX` |
| `Gaia-TROI-01023` | `3091110404139103104` | 14.20 | 1.37044 | 11.34 | 10.16 | 8.07 | 7.38 | 43 | `NOT_IN_VSX` |
| `Gaia-TROI-00946` | `2040054837923556608` | 14.63 | 4.64339 | 18.21 | 10.07 | 7.39 | 6.93 | 34 | `NOT_IN_VSX` |
| `Gaia-TROI-01100` | `4611202821724054656` | 14.52 | 1.95794 | 27.08 | 23.18 | 7.81 | 6.12 | 16 | `NOT_IN_VSX` |
| `Gaia-TROI-01070` | `4297708932554335616` | 13.93 | 1.82422 | 10.46 | 7.92 | 6.38 | 5.42 | 66 | `NOT_IN_VSX` |
| `Gaia-TROI-00845` | `413428264820304896` | 13.12 | 3.94851 | 16.04 | 12.94 | 5.76 | 4.98 | 26 | `NOT_IN_VSX` |
| `Gaia-TROI-01190` | `5618946769512988800` | 13.89 | 4.62984 | 13.34 | 15.72 | 5.60 | 4.68 | 18 | `NOT_IN_VSX` |
| `Gaia-TROI-00949` | `2046435097748694272` | 14.69 | 7.83024 | 21.80 | 18.39 | 6.39 | 4.58 | 10 | `NOT_IN_VSX` |
| `Gaia-TROI-01210` | `5715437294324068864` | 14.31 | 2.46009 | 14.05 | 10.24 | 10.88 | 4.54 | 31 | `NOT_IN_VSX` |

## Figures
- [fig1_dr4_exo_5bucket_and_trap19.png](../figures/fig1_dr4_exo_5bucket_and_trap19.png)
- [fig2_ztf_vs_gaia_transit_depths_and_masses.png](../figures/fig2_ztf_vs_gaia_transit_depths_and_masses.png)
- [fig3_ztf_confirmed_dr4_transits_and_eb_mimics.png](../figures/fig3_ztf_confirmed_dr4_transits_and_eb_mimics.png)
- [fig4_double_blind_benchmark_and_cmd.png](../figures/fig4_double_blind_benchmark_and_cmd.png)

## Resumen en Español
Primer catálogo **Gaia DR4** de la serie: audita las **`9,595` candidatas a exoplaneta** (**`9,581` anfitriones únicos**; `14` anfitriones con doble entrada) de `gaiadr4.gaia_exoplanet_candidates` (que incluye el `100%` de `gaiadr4.vari_planetary_transit`, `1,007` filas) usando época exacta **`2017.5`**, conversión **`mmag`** y alineación **`TCB → BJD_TDB`** frente a curvas **SNAD ZTF DR** sin recorte sigma (`6,437` descargadas, **`0` errores**), conos **IRSA `≤30"`** (`753` mezclas/halos, `0` auto-emparejamientos) y **AAVSO VSX** (`J2000`, `NA` preservado).
- **Trampa #19 descubierta en Gaia DR4:** `gaiadr4.vari_planetary_transit` **no incluye la columna `comments`**, ocultando **`87 / 1,007` (`8.6%`) tránsitos `REJECTED`**, además de **`26` `SB2`, `1` `SB2?`, `3` `SPURIOUS` (incluida `Gaia-3`), `1` `DIB`, `1` `SIB`** y **`21` anfitriones únicos** solapados con `gaiadr4.vari_eclipsing_binary`.
- **Resultados principales:** **`118`** candidatas validadas (**`53` `TROI` confirmadas en ZTF**, de las que **`29`** no están en `known_system`, más **`65` `ASOI`** silenciosas de masa planetaria); **`82`** triples jerárquicas EB (`Trap #16`); **`209/674`** alineaciones casuales descartadas (`Trap #18`); y **`Gaia-1`** recuperada en ZTF con **`16.76 mmag`** frente a **`17.31 mmag`** de Gaia DR4.
