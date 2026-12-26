# Color #8 — Unclipped ZTF DR Eclipse & Variability Sweep of 14,350 Nearby (d ≤ 100 pc) Gaia DR3 White Dwarfs (v1.1)

**Author:** Bustabad Alonso, Luis (`ORCID: 0009-0007-7015-0353`)  
**Repository:** `gaia-open-vetting-catalogs` (`c008_100pc_wd_eclipse_sweep/`)  
**Input archives:** ESA Gaia DR3 (`10.1051/0004-6361/202243940`), ZTF DR via SNAD API (`10.1088/1538-3873/aaecbe`), Harvard VizieR AAVSO VSX (`B/vsx/vsx`).

---

## English Abstract

We present an independent, reproducible, unit-tested open-data time-domain audit of **all 14,350 ZTF-visible** (`dec > -28°`, `13.0 ≤ G ≤ 20.5`) nearby (`d ≤ 100 pc`) **Gaia DR3 white dwarfs**. Downloading unclipped dual-band (`zg`/`zr`, `catflags == 0`) ZTF DR light curves yielded **0 download errors** across all `14,350` sources (`12,627` with ≥40 epochs). An initial unclipped Rayleigh dip-coherence, two-stage physical-day `BoxLeastSquares`, and non-aliased Lomb–Scargle sweep flagged **2,461 raw non-flat candidates**. Strict Phase 3 anti-artifact auditing eliminated **2,405 / 2,461 (97.7%)** false positives across **five distinct ZTF systematic traps**: (1) single-band glitches or band disagreements (`790`), (2) faint Gaussian noise below 5σ (`496`), (3) low-significance residuals (`259`), (4) **heteroscedastic limiting-magnitude bias** where upward spikes shrink `magerr` at `G ≥ 19` (`292`), (5) **Gaia DR3 PSF blends and Sirius-like bright-star halo glare out to 30″** (`135` within `2.5″`, `51` within `2.5″–6″`, and `101` within `6″–30″`, of which **`68`** are physical wide binaries sharing the WD's parallax!), plus `207` low-`R²`/alias residuals and `74` multi-OID zero-point offsets.

The resulting ultra-pure census isolates **`56` clean active/variable 100 pc white dwarfs (`0.39%`)**: **`10`** confirmed periodic WDs (including exact recoveries of `GH Leo`, `BV Cet`, `MS Peg`, and `Gaia DR3 2951380789991336192`, `ZTF J014635.73+491443.0` (`EW:`, half-period `0.085737 d` vs. `0.1715 d`), newly measured periods for `Gaia DR3 3984115430179696128` (`0.186039 d`) and `Gaia DR3 3857118439852847744` (`1.051746 d`), plus `3` uncatalogued periodic WDs), **`14`** high-`χ²ᵣ ≥ 3.0` eruptive/flaring/CV WDs (recovering novalike `NSV 25966` and highlighting unvetted `2.32 mag` outburst candidate `Gaia DR3 5135133886317601280`), and **`32`** isolated dual-band 5σ deep-dipper candidates — while honestly reporting **`0`** unblended razor-sharp periodic deep eclipsing binaries (`mc_fap < 0.02`) inside 100 pc in ZTF DR.

---

## Resumen en Español (para entenderlo sin ser astrofísico)

### ¿Qué hicimos?
Esta noche dejamos el ordenador descargando y revisando **una por una las 14,350 enanas blancas cercanas (a menos de 100 pársecs, ~326 años luz)** visibles desde el telescopio **ZTF** (`dec > -28°`). No se perdió **ni una sola descarga** (`0` errores en `14,350` estrellas).

La primera pasada automática encontró **`2,461` enanas blancas «raras»** (con posibles eclipses, caídas bruscas, destellos o variaciones periódicas). En la Fase 3 pasamos a esas `2,461` candidatas por una **auditoría forense implacable** y descubrimos algo muy útil para la comunidad astronómica: **el `97.7%` (`2,405` de `2,461`) eran falsas alarmas causadas por 5 trampas reales de ZTF.**

### Tabla final de las 5 categorías (`N = 14,350`)

| Categoría final | Estrellas | % del total | Qué significa |
|---|---:|---:|---|
| `QUIET_OR_INSUFFICIENT_ZTF_WD` | **11,889** | 82.85% | Tranquilas/planas (`10,166`) o con menos de 40 fotos en ZTF (`1,723`) |
| `FALSE_POSITIVE_OID_BLEND_OR_FAINT_NOISE` | **2,405** | 16.76% | Falsas alarmas eliminadas por las 5 trampas de ZTF y vecinos Gaia hasta 30″ |
| `CONFIRMED_ECLIPSING_OR_DEEP_DIPPER_WD` | **32** | 0.22% | Candidatas limpias con ≥4–5 caídas fuertes (`5σ`) en dos colores (`0` eclipses periódicos ultra-nítidos `mc_fap < 0.02`) |
| `CONFIRMED_ERUPTIVE_OR_IRREGULAR_WD` | **14** | 0.10% | Eruptivas / variables cataclísmicas / con fulguraciones (`χ²ᵣ ≥ 3.0`), sin vecinos ni halos |
| `CONFIRMED_PERIODIC_VARIABLE_WD` | **10** | 0.07% | Variables periódicas ultra-limpias confirmadas en banda `g` y `r` (con alias de batido de 1/2 días) |

### Las 5 trampas reales de ZTF que cazamos (de `2,461` alertas)

| Motivo de descarte / resultado | Cantidad | Explicación sencilla |
|---|---:|---|
| `SINGLE_BAND_ARTIFACT` | **790** | Solo aparece en un color (verde `g` o rojo `r`) o los periodos no coinciden |
| `FAINT_NOISE_NOT_5SIG` | **496** | Ruido estadístico normal en estrellas débiles (`< 5σ`) |
| `LOW_SIGNIFICANCE_RESIDUAL` | **259** | Variación demasiado pequeña tras limpiar la curva |
| `HETEROSCEDASTIC_LIMIT_BIAS` | **292** | **Trampa del límite de ZTF:** en estrellas `G ≥ 19`, un golpe de ruido hacia arriba encoge su barra de error (`magerr`), simulando un «estallido >5σ» con `χ²ᵣ` casi plano |
| `BRIGHT_STAR_HALO_GLARE_30ARC` | **101** | **Deslumbramiento tipo Sirio (`6″–30″`):** **`68`** son **binarias anchas reales** (misma paralaje en Gaia) donde una estrella brillante (`G = 7–12`) mete su halo en la medida de la enana blanca |
| `GAIA_NEIGHBOR_BLEND_2P5ARC` | **135** | Estrella pegada a menos de `2.5″` (incluye `6888046005595865472`, contaminada por la pulsante `DSCT|GDOR|SXPHE` `6888046005594685312`!) |
| `LOW_R2_OR_ALIAS_RESIDUAL` | **207** | Ajuste periódico débil (`R²` bajo) o alias residual |
| `OID_ZERO_POINT_OFFSET` | **74** | **Salto entre campos (`OID`) de ZTF:** la misma estrella tiene distinta calibración base (`0.15–0.82 mag`) en dos identificadores distintos |
| `GAIA_WING_BLEND_6ARC` | **51** | Estrella cercana en el ala de la PSF (`2.5″–6″`) |
| `NONE` (**Limpias confirmadas**) | **56** | Sobreviven a todas las pruebas fotométricas y astrométricas |

![Clasificación final y embudo anti-artefactos](../figures/fig1_100pc_wd_5bucket_breakdown.png)

---

## Resultados limpios destacados (`N = 56`)

### 1. Variables periódicas confirmadas (`N = 10`)

| Gaia DR3 `source_id` | `G` | `BP-RP` | `d` (pc) | Periodo (d / h) | `LS power` | Amp pp | VSX | Tipo | `P_VSX` (d) |
|---|---:|---:|---:|---|---:|---:|---|---|---:|
| `2843374388402149632` | 13.46 | 0.61 | 50.1 | `0.173667` (4.17 h) | 0.798 | 0.116 | MS Peg | R | 0.173700 |
| `722446385752579840` | 15.65 | -0.29 | 64.4 | `0.141654` (3.40 h) | 0.778 | 0.173 | GH Leo | ROT/WD | 0.141700 |
| `2951380789991336192` | 16.50 | 0.37 | 43.9 | `0.185960` (4.46 h) | 0.715 | 0.100 | Gaia DR3 2951380789991336192 | WD | 0.186000 |
| `2377863773908424448` | 14.53 | -0.27 | 31.1 | `0.045696` (1.10 h) | 0.658 | 0.071 | BV Cet | ZZ | — |
| `1534384148897669248` | 17.13 | 0.98 | 36.1 | `0.356558` (8.56 h) | 0.647 | 0.109 | — | — | — |
| `3984115430179696128` | 17.18 | 0.42 | 60.1 | `0.186039` (4.46 h) | 0.616 | 0.090 | Gaia DR3 3984115430179696128 | WD | — |
| `357457350520905216` | 16.99 | 0.31 | 56.7 | `0.085737` (2.06 h) | 0.546 | 0.117 | ZTF J014635.73+491443.0 | EW: | 0.171500 |
| `3007183101043508608` | 18.63 | 1.71 | 60.2 | `0.173353` (4.16 h) | 0.492 | 0.202 | — | — | — |
| `3857118439852847744` | 17.41 | 0.38 | 75.1 | `1.051746` (25.24 h) | 0.453 | 0.093 | Gaia DR3 3857118439852847744 | WD | — |
| `2940050734981714432` | 16.87 | 0.51 | 53.6 | `0.326266` (7.83 h) | 0.449 | 0.062 | — | — | — |

- **Validación cruzada impecable:** recuperamos `GH Leo` (`0.141654 d` vs. `0.1417 d` en VSX), `Gaia DR3 2951380789991336192` (`0.185960 d` vs. `0.1860 d` en VSX), `BV Cet` (`ZZ`), `MS Peg` (`R`, `0.173667 d` vs. `0.1737 d` en VSX — corregido desde alias en `v1.1`), `ZTF J014635.73+491443.0` (`EW:`, `0.085737 d` = mitad de `0.1715 d`), medimos los periodos que faltaban en VSX para `Gaia DR3 3984115430179696128` (`0.186039 d`) y `Gaia DR3 3857118439852847744` (`1.051746 d`), e identificamos **3 periódicas ausentes en VSX** (`2940050734981714432`, `1534384148897669248` a `36.1 pc` y `3007183101043508608`).
- **Acierto anti-contaminación:** `6888046005595865472` parecía una enana blanca de 61 minutos, pero nuestro cruce de vecinos `≤2.5″` demostró que está mezclada con `Gaia DR3 6888046005594685312` (`DSCT|GDOR|SXPHE`, `P = 0.0407 d`).

### 2. Eruptivas / variables cataclísmicas / con fulguraciones (`χ²ᵣ ≥ 3.0`, `N = 14`)

| Gaia DR3 `source_id` | `G` | `BP-RP` | `d` (pc) | `b` | Amp `p98-p02` | `χ²ᵣ` | Noches dip / bright | VSX |
|---|---:|---:|---:|---:|---:|---:|---|---|
| `4264666683991076480` | 19.82 | 1.73 | 64.9 | -5.3° | 2.71 | 124.2 | 0 / 43 | — (—) |
| `2208124536065383424` | 16.42 | 0.26 | 80.7 | 3.7° | 0.85 | 113.4 | 5 / 57 | NSV 25966 (NL) |
| `5135133886317601280` | 19.09 | 1.51 | 55.2 | -73.4° | 0.86 | 43.2 | 0 / 9 | — (—) |
| `3185680219579172992` | 19.51 | 1.21 | 77.9 | -34.4° | 0.76 | 11.3 | 0 / 3 | — (—) |
| `1859639307819086208` | 20.40 | 1.24 | 47.1 | -8.1° | 0.56 | 9.9 | 0 / 7 | — (—) |
| `3991207039660969088` | 19.46 | 1.08 | 85.4 | 68.9° | 0.78 | 9.4 | 1 / 73 | — (—) |
| `4238191470482285184` | 19.93 | 1.39 | 70.7 | -10.9° | 0.53 | 9.0 | 0 / 7 | — (—) |
| `2922240944418693888` | 19.67 | 0.82 | 87.8 | -10.6° | 0.64 | 8.5 | 0 / 5 | — (—) |
| `2229836725323067520` | 19.55 | 1.10 | 91.9 | 12.2° | 0.51 | 7.0 | 0 / 9 | — (—) |
| `661504265860547200` | 19.44 | 1.37 | 65.4 | 34.9° | 0.92 | 5.0 | 36 / 4 | — (—) |
| `2019509569813376384` | 19.98 | 1.95 | 49.0 | 1.9° | 0.91 | 4.8 | 0 / 13 | — (—) |
| `2037364775346293632` | 19.18 | 0.89 | 83.9 | 8.8° | 0.42 | 3.9 | 0 / 5 | — (—) |
| `883172235291141376` | 19.05 | 0.74 | 91.6 | 15.5° | 0.42 | 3.7 | 0 / 5 | — (—) |
| `2516856852705968512` | 19.35 | 1.44 | 66.0 | -50.6° | 0.65 | 3.0 | 0 / 9 | — (—) |

- Recuperamos la variable cataclísmica tipo novalike **`NSV 25966`** (`χ²ᵣ = 113.4`) y destacamos **`5135133886317601280`** (`b = -73.4°`, `d = 55.2 pc`, `χ²ᵣ = 43.2`, erupción/fulguración de **`2.32 mag`** en `zr` hasta `16.62 mag` en MJD `59233.11`). Nota honesta: varias candidatas `G ≥ 19` con `BP-RP > 1.2` pueden ser **pares enana blanca + enana roja/subestelar sin resolver** cuya componente fría produce fulguraciones cromosféricas, o variables cataclísmicas débiles; requieren espectroscopía o fotometría de alta cadencia para confirmarlo.

### 3. Top 12 candidatas limpias de caídas profundas (`DEEP_DIPPER`, `N = 32` total)

| Gaia DR3 `source_id` | `G` | `BP-RP` | `d` (pc) | Noches `5σ` dip | `Δmag` máx | `P_cand` (d) | `ray_r` | VSX |
|---|---:|---:|---:|---:|---:|---|---:|---|
| `2541707185587555584` | 18.36 | 0.76 | 68.5 | 4 | 0.69 | `0.042600` | 1.0000 | — |
| `470639806179201792` | 16.56 | 0.43 | 37.4 | 4 | 0.62 | `0.395194` | 0.9999 | — |
| `1521599470071180672` | 18.21 | 0.58 | 69.9 | 4 | 0.86 | `0.964969` | 0.9998 | — |
| `19388307008211584` | 18.07 | 0.70 | 73.2 | 4 | 1.15 | `0.184310` | 0.9998 | — |
| `2025925834322264448` | 19.07 | 0.86 | 88.1 | 4 | 0.61 | `0.106723` | 0.9998 | — |
| `199845171881571456` | 18.43 | 0.69 | 81.3 | 4 | 0.63 | `0.072138` | 0.9997 | — |
| `336814913062739456` | 16.83 | 0.03 | 92.9 | 5 | 1.67 | `0.086358` | 0.9995 | — |
| `5168944835239726080` | 15.76 | -0.15 | 75.1 | 5 | 0.55 | `0.172340` | 0.9995 | — |
| `2654170736729886976` | 13.93 | -0.35 | 48.8 | 5 | 0.52 | `0.057664` | 0.9993 | Gaia DR3 2654170736729886976 |
| `3783141506534958720` | 18.56 | 0.89 | 64.6 | 5 | 0.76 | `0.541097` | 0.9992 | — |
| `6407197852445440` | 16.94 | -0.01 | 92.7 | 5 | 0.67 | `0.101576` | 0.9991 | — |
| `316773766729205632` | 18.83 | 0.72 | 73.8 | 6 | 0.80 | `0.964969` | 0.9990 | — |

### Nota honesta sobre el resultado nulo de eclipses ultra-nítidos en 100 pc
Tras eliminar las 5 trampas anteriores, **ninguna enana blanca aislada de nuestra muestra de `14,350` estrellas dentro de `100 pc` pasó el umbral estricto de eclipse periódico ultra-nítido (`mc_fap < 0.02`) en ZTF DR**. Esto es físicamente coherente: los eclipses profundos y estrechos entre dos enanas blancas (o WD+BD) son intrínsecamente raros (la mayoría de los sistemas famosos como `ZTF J1539+5027` están a `~1–3 kpc`, no a `100 pc`), y la cadencia de ZTF DR puede perder eclipses de solo `3–10 minutos` si no coinciden al menos `4` noches. Las **`32` candidatas `DEEP_DIPPER`** son precisamente la lista limpia y priorizada para seguimiento rápido.

---

## Figuras de verificación

- ![Diagrama CMD y distribución de periodos](../figures/fig2_wd_cmd_and_period_distribution.png)
- ![Galería de variables periódicas y eruptivas confirmadas](../figures/fig3_confirmed_variables_showcase.png)
- ![Pruebas forenses de tres trampas de ZTF DR](../figures/fig4_artifact_traps_and_vsx_benchmark.png)

---

## Reproducibilidad

- Pruebas unitarias sin conexión: `pytest c008_100pc_wd_eclipse_sweep/tests -q` (**14 pruebas**).
- Pipeline completo:
  1. `src/step1_build_sample.py` (muestra Gaia DR3 `N = 14,350`)
  2. `src/step2_overnight_sweep.py` (descarga ZTF DR sin recorte + barrido Rayleigh/BLS/LS)
  3. `src/step3_anti_artifact_vetting.py` (alineación por `oid`, filtro `5σ`, cota de error en reposo, `χ²ᵣ ≥ 3.0`, vecinos/halos Gaia DR3 `≤30″` y cruce AAVSO VSX)
  4. `src/step4_report_and_figures.py` (4 figuras y este informe)
  5. `src/step5_build_zenodo_release.py` (paquete `v1.1` verificado con SHA-256)
