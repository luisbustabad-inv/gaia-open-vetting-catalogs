# Catálogo Complementario de Desmezclado y Censo de Excesos Infrarrojos en Enanas Blancas a 100 pc (Gaia DR3 + LS-DR10 Tractor + CatWISE2020 + NEOWISE-R 2014–2024 + ZTF)

**Autor:** Bustabad Alonso, Luis
**Versión del paquete:** v1.1 (censo completo de 18 franjas Gaia DR3 100 pc; escenarios condicionados a la huella `LS-DR10`)

---

## Abstract (English)
We present a reproducible, open-data value-added companion catalog and cool-white-dwarf census across the local **100 pc** white dwarf population in **Gaia DR3** (*N* = 22,932 base systems; 4,406 cool clean stars with $G_{\mathrm{BP}} - G_{\mathrm{RP}} \ge 0.86$ and 489 high-RUWE systems). Using forced, optically deblended unWISE photometry from **DESI Legacy Survey DR10 (`ls_dr10.tractor`)**, **Gaia DR3 vs. CatWISE2020 proper-motion consistency**, **10.5-year NEOWISE-R (2014–2024)** visit-binned light curves and **astrometric centroid-drift tests**, plus **ZTF DR** optical time series, we build directly upon and complement recent 2024–2026 catalogs (Madurga Favieres et al. 2024; Guidry et al. 2024; Murillo-Ojeda et al. 2026):
1. **Block 1 — Value-Added Deblending, Proper-Motion & Time-Domain Companion Layer for Murillo-Ojeda et al. (2026; 456 sources):** While Murillo-Ojeda et al. (2026, arXiv:2602.10070) deliver an invaluable all-sky VOSA/J-PAS/NIR catalog (including 158/456 sources outside the LS-DR10 footprint and JHK-only excesses), our orthogonal layer inside LS-DR10 (298/456) confirms 109 (36.6%) at $\Sigma \ge 3.5$ after deblending (69 clean with `fracflux_W1 < 0.30`; 40 crowded), flags 126 (42.3%) falling below $2.5\sigma$ (79 heavy blends, 47 subtle empirical-locus-consistent cases), identifies 8 static background sources via proper motion (17 across all 456), and flags 10 WISE maskbit artifacts. This refines the deblended 100 pc IR-excess incidence from `5.9%–9.2%` to `~4.6%–6.2%` excluding firm contamination (`~3.5%–4.8%` also excluding subtle locus-consistent sources) and provides direct empirical confirmation of Murillo-Ojeda et al.'s own caution on cool `non-DA` models (23/24 subtle cases at $G_{\mathrm{BP}} - G_{\mathrm{RP}} \ge 0.6$ are `non-DA` lying directly on the empirical cooling locus). Across the 10.5-yr NEOWISE-R baseline through mid-2024, we also recover strong variability in `GP Com` (`3938156295111047680`), `BW Scl` (`2307289214897332480`), `HE 2221-1630` (`2595728287804350720`), and `JL 234` (`4913589203924379776`).
2. **Block 2 — Cool 100 pc White Dwarf Discovery Zone ($G_{\mathrm{BP}} - G_{\mathrm{RP}} \ge 0.86$; 4,406 stars excluded by Murillo-Ojeda+26, 4,282 fainter than Madurga Favieres+24's $G \le 17$ cut):** Tractor + PM deblending rejects **42/44 (95.5%)** of apparent CatWISE $\ge 4\sigma$ cool excesses. Out of 6 automated Tier 1 dual-band detections, visual inspection confirms **5 clean cool-WD IR-excess candidates** (2 comoving WD+dM/BD pairs, 2 isolated single-track cool IR excesses, and 1 Tier-1B faint-neighbor candidate) and rejects 1 bright-star PSF-wing blend. In addition, the NEOWISE astrometric centroid-drift test exposes **WD J102203.66+824310.00** (`1146403741412820864`, 40 pc) as a classic moving-WD chance alignment (`f_comoving = 0.43`, late lag `1.24"`).

---

## 1. Nicho Científico y Complementariedad con la Literatura (2024–2026)

Los estudios recientes han sentado las bases modernas del censo de excesos infrarrojos en enanas blancas, dejando al mismo tiempo dos direcciones naturales de ampliación y refinamiento:
- **Murillo-Ojeda et al. (2026, *A&A*, `arXiv:2602.10070`)** construyeron el catálogo más completo hasta la fecha de todo el cielo a 100 pc (**456** sistemas en `SVO wdw7`), combinando espectros Gaia DR3, fotometría sintética J-PAS y ajuste SED completo (`VOSA`) desde el NIR hasta *WISE*/*Spitzer*, con limpieza visual en Aladin sobre objetos con `BP - RP < 0.86` (máximo `0.855`) y `RUWE < 1.4`. Nuestro **Bloque 1** aporta sobre su catálogo tres capas observacionales ortogonales para priorización de seguimiento (`LS-DR10 Tractor`, test $\chi^2$ de movimiento propio `Gaia vs. CatWISE2020`, y curvas de luz de 10,5 años en `NEOWISE-R` + `ZTF`).
- **Madurga Favieres et al. (2024, *A&A* 688, A168)** trabajaron hasta `G <= 17.0`, dejando sin explorar el **97%** de las enanas blancas frías de 100 pc.
- **Guidry et al. (2024, *ApJ* 972, 126)** analizaron variabilidad `W1` de `unWISE` antes del cierre final de NEOWISE-R en julio de 2024.

Este proyecto aplica el mismo motor matemático auditable en **dos bloques complementarios**:
- **Bloque 1:** Capa complementaria de desmezclado, movimiento propio y series temporales (`NEOWISE-R` 10,5 años + `ZTF`) sobre las **456** estrellas de Murillo-Ojeda et al. (2026).
- **Bloque 2:** Primer censo de excesos infrarrojos desmezclados con Tractor en las **4,406** enanas blancas frías limpias (`BP - RP >= 0.86`, Bloque 2A) y en las **489** de alto `RUWE >= 1.4` (Bloque 2B), más **5 controles positivos** históricos verificados de extremo a extremo.

---

## 2. Metodología Matemática y Controles Positivos

Todas las fórmulas están implementadas en `src/wd_ir_math.py` y verificadas por **20/20 pruebas unitarias** (`pytest`, incluyendo las 12 del Color #1 intactas):
1. **Fotometría desmezclada sin des-enrojecimiento espurio:** Conversión de flujos brutos de `ls_dr10.tractor` (`nanomaggy`) a magnitudes Vega mediante los ceros oficiales `22.5`, `AB_TO_VEGA_W1 = 2.699` y `AB_TO_VEGA_W2 = 3.339` (Jarrett et al. 2011), evitando `dered_flux_*` para estrellas dentro de la Burbuja Local (`d <= 100 pc`).
2. **Locus empírico fotosférico:** Calibrado con enanas blancas limpias de 100 pc (`PSF`, `wisemask==0`, `fracflux<0.20`, `SNR>=10`), cubriendo `ls_gw1` a lo largo de **`BP-RP` en `[-0.35, 1.50]`** (dispersión máxima fría $\sigma_{\mathrm{MAD}} = 0.1362$ mag) sin extrapolación fuera de rango. Se calcula la significancia conservadora `sigma_*_upper` usando el percentil 84 superior del locus.
3. **Test de movimiento propio Gaia DR3 vs. CatWISE2020:** Compara $\chi^2_{\mathrm{comoving}}$ vs. $\chi^2_{\mathrm{static}}$ aplicando la conversión `arcsec/yr -> mas/yr` y un suelo sistemático en cuadratura de `15.0 mas/yr`.
4. **Variabilidad infrarroja de 10,5 años (`NEOWISE-R` 2014–2024) y deriva de centroide (`f_comoving`):** Exposiciones filtradas propagando la posición de Gaia a la MJD de cada toma (`sep <= 3.0"`), agrupadas por visitas semestrales (`min_exp >= 3`, suelo `0.015 mag`), índice correlacionado **Stetson J** y fracción de desplazamiento del centroide `neo_f_comoving`.
5. **Curvas ópticas `ZTF DR`:** `catflags == 0`, $\chi^2_\nu$, detección de caídas por tránsitos y periodograma Lomb-Scargle excluyendo alias diurnos `1/k d`.

### Verificación de Controles Positivos (5/5 recuperados limpiamente)

| Control | Gaia DR3 source_id | BP-RP | W1_LS | W2_LS | fracW1 | pm_verdict | sigma_GW1 | sigma_GW2 | NEO_chi2_W1 | NEO_J | NEO_var | ZTF_var |
|---|---|---:|---:|---:|---:|---|---:|---:|---:|---:|:---:|:---:|
| WD 1145+017 | 3796414192429498880 | -0.171 | 16.97 | 16.36 | 0.082 | `UNINFORMATIVE` | 6.5 | 8.1 | 0.6 | n/a | `False` | `True` |
| GD 56 | 3251748915515143296 | -0.145 | 13.87 | 13.00 | 0.019 | `COMOVING` | 22.9 | 20.1 | 26.5 | 4.15 | `True` | `True` |
| WD 0145+234 | 291057843317534464 | -0.058 | 13.56 | 13.24 | 0.026 | `COMOVING` | 9.0 | 8.6 | 282.2 | 12.50 | `True` | `False` |
| G29-38 | 2660358032257156736 | 0.030 | 11.55 | 10.75 | 0.007 | `COMOVING` | 15.5 | 18.0 | 7.5 | 2.63 | `True` | `True` |
| LSPM J0207+3331 | 325899163483416704 | 0.855 | 15.15 | 14.18 | 0.055 | `COMOVING` | 7.2 | 9.9 | 1.4 | 0.04 | `False` | `True` |

![Locus empírico de enfriamiento y candidatas](../figures/fig1_empirical_cooling_locus_and_candidates.png)

---

## 3. Bloque 1 — Capa Complementaria de Desmezclado, Movimiento Propio y Variabilidad para Murillo-Ojeda et al. (2026; 456 estrellas)

De las **456** fuentes publicadas dentro de 100 pc, **298** caen dentro de la cobertura de `LS-DR10` (las restantes **158** quedan fuera de la huella de DECaLS/MzLS/BASS):

| Clase complementaria (`audit_class`) | Conteo | % total (456) | % dentro de LS-DR10 (298) |
|---|---:|---:|---:|
| `DEBLENDED_CONFIRMED_CLEAN` | 69 | 15.1% | 23.2% |
| `DEBLENDED_CONFIRMED_CROWDED` | 40 | 8.8% | 13.4% |
| `MODERATE_OR_NIR_ONLY` | 45 | 9.9% | 15.1% |
| `TRACTOR_EXCESS_VANISHES_SUBTLE` | 47 | 10.3% | 15.8% |
| `TRACTOR_EXCESS_VANISHES_HEAVY_BLEND` | 79 | 17.3% | 26.5% |
| `LS_ARTIFACT_OR_MASKED` | 10 | 2.2% | 3.4% |
| `PM_STATIC_CONTAMINANT` | 8 | 1.8% | 2.7% |
| `OUTSIDE_LS_DR10` | 158 | 34.6% | — |

![Capa complementaria Bloque 1 sobre Murillo-Ojeda et al. 2026](../figures/fig2_block1_murillo2026_deblending_audit.png)

### Complementariedad e Impacto Cuantitativo sobre Murillo-Ojeda et al. (2026)

Lejos de invalidar el catálogo de todo el cielo de Murillo-Ojeda et al. (2026), nuestra capa ortogonal permite **priorizar objetivos limpios** y cuantificar con precisión cómo afectan el desmezclado y el locus empírico a sus dos resultados principales:
1. **Acotación constructiva de la tasa de incidencia (escenarios condicionados a la huella `LS-DR10` y a la selección fotométrica: `5.9%–9.2%` $\rightarrow$ `~4.6%–6.2%` o `~3.5%–4.8%`):** Dentro de `LS-DR10`, las fuentes ya conocidas de la literatura (`reliable` con referencia previa, `67`) muestran un respaldo excelente (**55/67 = 82.1%** confirmadas y solo **5/67 = 7.5%** de contaminación dura). En el conjunto de `LS-DR10`, la contaminación dura (`HEAVY_BLEND` + `LS_ARTIFACT` + `PM_STATIC`) supone el **21.6% (41/190)** de las `reliable` (36/123 = 29.3% entre las nuevas) y el **51.9% (56/108)** de las `tentative` (50/99 = 50.5% entre las nuevas; además de `17` fuentes estáticas por movimiento propio en todo el catálogo). Extrapolando bajo la hipótesis de cobertura uniforme sobre su denominador (`4,956` estrellas) —es decir, como escenarios condicionados a la huella `LS-DR10` y no como una fracción absoluta de todo el cielo—, su intervalo publicado (`5.9%–9.2%`) se acota a **`~4.6%–6.2%`** al descontar contaminación dura (o **`~3.5%–4.8%`** si se descuentan también los casos `SUBTLE`), convergiendo hacia el rango clásico de la literatura (`~2%–6%`).
2. **Confirmación empírica de la cautela de Murillo-Ojeda et al. (2026) sobre las `non-DA` frías:** En el catálogo completo de Murillo-Ojeda et al. (2026) con $G_{\mathrm{BP}} - G_{\mathrm{RP}} \ge 0.6$, el **65.0% (91/140)** son `non-DA` ($P_{\mathrm{DA}} < 0.5$; **78.5%** en `reliable`, 73/93), un aumento con el color rojo que los propios autores recomendaron interpretar *con cautela* por posibles incertidumbres en modelos atmosféricos sintéticos IR de helio frío. Nuestros datos verifican directamente esa hipótesis: entre las confirmadas por Tractor a $G_{\mathrm{BP}} - G_{\mathrm{RP}} \ge 0.6$, la fracción `non-DA` cae al **20.0% (3/15)** (1/7 = 14.3% en `DEBLENDED_CONFIRMED_CLEAN`). En cambio, en `TRACTOR_EXCESS_VANISHES_SUBTLE` ($\ge 0.6$), **23/24 (95.8%)** son `non-DA` (`32` `reliable` nuevas totales en `SUBTLE`, `100%` iniciadas en `WISE.W1`), con bajo mezclado (`fracflux_W1` mediano `0.21`) y situadas directamente sobre el locus fotométrico empírico (`ex_gw1_ls` mediano `+0.035` mag, `ex_gw2_ls` mediano `+0.041` mag; $\Sigma_{GW1,\mathrm{CW}}$ mediano `+0.79` en las 32 `SUBTLE non-DA`).

### Sistemas Activos en NEOWISE-R (2014–2024) y ZTF dentro del Bloque 1

Entre las 104 estrellas confirmadas del Bloque 1 analizadas con 10,5 años de `NEOWISE-R` hasta mediados de 2024, destacan cuatro sistemas altamente variables:

| Gaia DR3 source_id | Nombre / Tipo | BP-RP | d (pc) | NEO_vis | NEO_chi2_W1 | dW1/dt (mag/yr) | slope_SNR | Amp W1 (mag) | Stetson J | f_comoving | ZTF_var |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---:|
| 3938156295111047680 | GP Com | 0.021 | 72.8 | 21 | 14.40 | +0.0540 | +12.11 | 0.825 | 1.83 | 1.01 | `True` |
| 2307289214897332480 | BW Scl | 0.171 | 93.6 | 19 | 5.79 | +0.0239 | +7.73 | 0.371 | 1.02 | 0.86 | `False` |
| 2595728287804350720 | HE 2221-1630 | 0.160 | 53.1 | 15 | 4.20 | -0.0331 | -6.15 | 0.460 | 0.85 | 0.98 | `False` |
| 4913589203924379776 | JL 234 (WD 0110-565) | -0.248 | 97.0 | 20 | 4.14 | +0.0196 | +3.75 | 0.502 | 0.05 | n/a | `False` |

- En el dominio óptico **ZTF DR**, **8** estrellas del Bloque 1 muestran $\chi^2_\nu \ge 3$ o $FAP < 0.01$ (incluyendo las pulsaciones ZZ Ceti de `KX Dra`, la variabilidad de `GP Com` a `P = 0.1025 d`, y `Gaia DR3 2673712971070672128` con $\chi^2_{\nu,r} = 31.4$ en campo muy poblado `fracflux_W1 = 11.6`, señal probable de estrella variable vecina).

![Variabilidad NEOWISE-R 2014-2024](../figures/fig3_neowise_10yr_variability_showcase.png)

---

## 4. Bloque 2 — Censo en el Territorio Frío Inexplorado (`BP - RP >= 0.86`) y Alto RUWE

### Flujo de selección y tasa de rechazo de falsos positivos (Bloque 2A: 4,406 enanas blancas frías)
- Total de enanas blancas frías limpias (`BP - RP >= 0.86`, `RUWE < 1.4`, $|C^*| < 3\sigma_{C^*}$, fuera de Murillo-Ojeda+26): **4,406**
  - Ultrafrías con `BP - RP > 1.50` guardadas en tabla aparte sin extrapolación (`block2_ultracool_beyond_locus.csv`): **212**
  - Con contraparte en `LS-DR10 Tractor`: **2,976**
  - Limpias en `W1` (`PSF`, `wisemask_W1==0`, `fracflux_W1<0.35`, `SNR_W1>=10`, no estáticas, dentro del locus): **1109**
  - Con `W2` limpio (`SNR_W2>=5`, `wisemask_W2==0`, `fracflux_W2<0.40`): **634**
- **Poder de filtrado anti-galaxias:** De **44** enanas frías con aparente exceso $\ge 4\sigma$ en CatWISE2020 dentro de LS-DR10, Tractor y movimiento propio rechazan **42 (95.5%)** como mezclas de fondo o fuentes estáticas.
- Candidatas automáticas: **12** `Tier1_Gold_DualBand` + **0** `Tier2_RedTail_W2` + **24** `Tier3_Watchlist`.
- **Bloque 2B (`RUWE >= 1.4`, 489 estrellas):** 0 candidatas Tier 1/2/3 limpias (sin exceso IR desmezclado significativo en las binarias astrométricas dentro de LS-DR10).

### Las 6 Candidatas `Tier 1` del Bloque 2A Tras Inspección Visual de Recortes

| Gaia DR3 source_id | G | BP-RP | d (pc) | sigma_GW1_up | sigma_GW2_up | fracW1 | nb_6" | pm_verdict | Diagnóstico visual y físico final |
|---|---:|---:|---:|---:|---:|---:|---:|---|---|
| 3834915417437497088 | 17.50 | 1.021 | 80.1 | 15.66 | 10.18 | 0.010 | 1 | `COMOVING` | `CONFIRMED_COOL_WD_BINARY_COMOVING` |
| 6801536563865421568 | 19.56 | 1.406 | 74.9 | 11.53 | 9.98 | 0.265 | 2 | `NO_PM` | `nan` |
| 2603586742221130496 | 19.10 | 1.058 | 70.7 | 12.49 | 7.14 | 0.000 | 0 | `NO_PM` | `VISUAL_REJECT_BRIGHT_STAR_WING` |
| 4357309158618673024 | 17.97 | 1.260 | 90.7 | 13.65 | 6.48 | 0.022 | 0 | `COMOVING` | `CONFIRMED_COOL_WD_BINARY_COMOVING` |
| 4860937715238641792 | 19.06 | 0.901 | 83.4 | 4.59 | 5.17 | 0.328 | 1 | `UNINFORMATIVE` | `CANDIDATE_COOL_IR_EXCESS_TIER1B` |
| 655245124121246720 | 18.65 | 0.896 | 63.6 | 5.21 | 4.63 | 0.081 | 0 | `UNINFORMATIVE` | `CANDIDATE_COOL_IR_EXCESS_ISOLATED` |
| 3275979398716956160 | 19.60 | 0.898 | 86.2 | 5.61 | 4.25 | 0.000 | 0 | `UNINFORMATIVE` | `CANDIDATE_COOL_IR_EXCESS_ISOLATED` |
| 1146403741412820864 | 17.90 | 0.890 | 39.8 | 5.63 | 4.12 | 0.024 | 0 | `TENSION_OTHER` | `CHANCE_ALIGNMENT_CENTROID_LAG` |
| 707408841962407936 | 18.49 | 0.904 | 74.8 | 4.31 | 4.12 | 0.253 | 0 | `UNINFORMATIVE` | `nan` |
| 311899773416896000 | 19.23 | 0.948 | 90.3 | 5.87 | 3.94 | 0.180 | 1 | `UNINFORMATIVE` | `nan` |
| 5208779965420584064 | 19.09 | 0.936 | 84.0 | 4.06 | 3.73 | 0.323 | 1 | `UNINFORMATIVE` | `nan` |
| 2386503766343681152 | 19.23 | 1.064 | 79.2 | 6.04 | 3.59 | 0.133 | 2 | `UNINFORMATIVE` | `nan` |

Notas sobre las 6 candidatas `Tier 1`:
- **`3834915417437497088`** y **`4357309158618673024` (`CONFIRMED_COOL_WD_BINARY_COMOVING`):** Exceso fuerte en `W1` y `W2` (`7–14σ`), movimiento propio confirmado `COMOVING` con CatWISE2020 y posición luminosa en Gaia ($M_G \approx 13.0$–$13.2$, $G-z \approx 1.2$, $W1-W2 \approx 0.16$–$0.19$) típica de binarias frías no resueltas `WD + enana M/L` dentro de 100 pc.
- **`655245124121246720`** y **`3275979398716956160` (`CANDIDATE_COOL_IR_EXCESS_ISOLATED`):** Totalmente aisladas en los recortes óptico+IR (cero vecinos a $< 9''$–$10''$, `fracflux_W1 = 0.00–0.08`) con $M_G = 14.6$–$14.9$; excelentes objetivos para espectroscopía NIR o verificación JWST/Spitzer de discos fríos o compañeras subestelares muy frías.
- **`4860937715238641792` (`CANDIDATE_COOL_IR_EXCESS_TIER1B`):** Exceso limpio modelado (`fracflux_W1 = 0.33`), pero con objeto de campo débil a `5.6"` al SO que exige prudencia observacional.
- **`2603586742221130496` (`VISUAL_REJECT_BRIGHT_STAR_WING`):** Rechazada explícitamente en la inspección visual: aunque Tractor reporta `fracflux_W1 = 0.00` sobre el objeto, una estrella saturada con flujo `flux_W1 = 4,508` nanomaggies se sitúa a solo `5.9"` SSE (`ls_lc_chi2_red_w1 = 672`, `neo_n_visits = 0`), contaminando el halo PSF de WISE.

### Caso Destacado de Alineación Fortuita (`Chance Alignment`): WD J102203.66+824310.00 (`1146403741412820864`)

En la lista de seguimiento fría (`Tier3_Watchlist`), la enana blanca DA a `39.8 pc` **`1146403741412820864`** (`pm = 330.1 mas/yr`) parecía mostrar un exceso limpio (`fracflux_W1 = 0.024`) junto con un debilitamiento continuo en `W1` (`slope_SNR = +5.98`, amplitud `0.430 mag`). Sin embargo, el **test de deriva de centroide astrométrico de NEOWISE-R (2014–2024)** demuestra que mientras Gaia desplazó la enana blanca **`2.48"`** hacia el SO entre 2014 y 2024, el centroide IR en NEOWISE solo avanzó **`1.08"`** (`neo_f_comoving = 0.43`, rezago final `1.24"`): la enana blanca pasó directamente por delante de una fuente infrarroja estática invisible en 2014–2016 y al alejarse en 2020–2024 dejó caer el flujo `W1` mezclado. En contraste, `HE 2221-1630` (`2595728287804350720`) sigue fielmente a Gaia (`neo_f_comoving = 0.98`, rezago `0.08"`) mientras su disco aumenta de brillo infrarrojo hasta mayo de 2024.

![Test de deriva astrométrica de centroide NEOWISE-R](../figures/fig4_centroid_drift_chance_alignment.png)

---

## 5. Limitaciones y Alcance Documentado
- **Cobertura de cielo de `LS-DR10`:** Alrededor del 43% del cielo en Gaia DR3 (y 298/456 en el Bloque 1) cae dentro de `LS-DR10`; el resto requiere inspección con encuestas del plano galáctico o del hemisferio sur fuera de DECaLS.
- **Profundidad por exposición individual de `NEOWISE-R`:** Para enanas blancas muy débiles (`W1 > 16.5–17.0`), las exposiciones individuales carecen de señal suficiente aunque la fotometría forzada de `unWISE` (`LS-DR10`) sí las detecte con alta significancia.
- **Disponibilidad temporal de `SIMBAD TAP`:** Durante la ejecución del paso 3, los endpoints TAP de SIMBAD (CDS v1/v2 `404 Not Found` y Harvard `503`) estuvieron caídos, por lo que las identificaciones literarias destacadas (`lit_name`) se verificaron explícitamente y el resto del archivo registra el estado vacío de `simbad_xmatch.csv` sin inventar identificaciones.
- **Halos de estrellas saturadas vecinas:** Incluso con `fracflux_W1 ~ 0` en el modelo de Tractor, una estrella extremadamente brillante a `~6"` puede inyectar luz en las alas de WISE, haciendo imprescindible la inspección visual de recortes como la realizada sobre `2603586742221130496`.
