# Informe Fase 2 — Búsqueda rigurosa de variabilidad y eclipses en ZTF para AAVSO VSX

## 1. Resumen ejecutivo
- **Validación con controles positivos (`KNOWN_VSX`):** **4/5** binarias eclipsantes reales del propio Gold Valley recuperadas con error relativo $< 0.002\%$ en ZTF (la quinta, `IY UMa`, corresponde a una nova enana `UGSU+E` dominada por supererupciones de $+4\text{ mag}$, $\chi^2_\nu = 2978.7$).
- **Muestra analizada:** De las **165** piezas objetivo no-VSX (`high_priority_phase2` $\cup$ valle profundo con cinemática de disco), **6** tuvieron 0 épocas ZTF, **2** tuvieron 1–29 épocas y **157** superaron el mínimo de $\ge 30$ épocas limpias (`catflags == 0`, sin recortar caídas débiles).
- **Barrido inicial LS + BLS + Clase C:** **74** candidatas superaron algún umbral inicial (Clase A periódica LS: **10**; Clase B BLS bruto: **63**; Clase C eruptiva/caídas: **35**).
- **Auditoría multi-catálogo (con SIMBAD TAP operativo en Harvard CfA):** De las 74 candidatas, **1** figura en Chen et al. (2020) ZTF (`3214320405835578240`), **0** en ASAS-SN, **0** en ATLAS y **0** en AAVSO VSX ($\le 5''$). En la revisión posterior de literatura ZTF/WD+MS, ninguna figura en Keller et al. (2022), Brown et al. (2023), Kosakowski et al. (2022) ni Gaia DR3 `vari_eclipsing_binary`, mientras que las 6 confirmadas sí coinciden con entradas del catálogo de **van Roestel (2026, `10.5281/zenodo.15007293`)** (todas todavía ausentes de AAVSO VSX).
- **Hallazgo principal tras refinamiento $\mathrm{BJD}_{\mathrm{TDB}}$ al punto medio de exposición e intervalo de consistencia con 0 puntos de línea base:** Todas las **6 candidatas del valle profundo con $\ge 5$ caídas $>5\sigma$ ($\Delta m > 0.5\text{ mag}$)** bloquean el 100 % de los eclipses profundos con **0 puntos de línea base** en el núcleo (`clean_eclipse_lock == True` en 6/6) y presentan firma cromática compatible con binarias separadas enana blanca + enana roja ($\Delta g > \Delta r$ cuando ambas bandas muestrean la totalidad; en `3575967986576126976` y `3752663151587305728` la banda `zg` cae por debajo del límite de detección de ZTF durante la totalidad y solo registra 1 punto en ingreso). Tres sistemas (`2370288276231298432`, `3575967986576126976`, `3752663151587305728`) siguen ausentes de SIMBAD y VSX (presentes en van Roestel 2026); `2564954125578601472` figura como `PM*` en SIMBAD y binaria de fondo de K2 (`EPIC 220448185`); y `1128036811987813888` y `6765026180753366400` constan en SIMBAD como `EB*` (PCEB) pero faltan en AAVSO VSX.

---

## 2. Validación contra controles positivos reales (`KNOWN_VSX`)
Se descargaron las curvas ZTF de 5 sistemas eclipsantes conocidos dentro de nuestra muestra Gold Valley antes de inspeccionar las candidatas:

| `source_id` | Nombre VSX | Tipo | $P_{\mathrm{VSX}}$ (d) | $N_{\mathrm{comb}}$ | $P_{\mathrm{LS}}$ (d) | $P_{\mathrm{BLS}}$ (d) | `SDE` | Error rel. mínimo | ¿Recuperado? |
| :--- | :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| `855167540988615296` | IY UMa | `UGSU+E` | 0.073909 | 1756 | 81.690550 | 0.502419 | 19.22 | 239.89035 % | No (erupciones $\chi^2_\nu=2979$) |
| `1383821420340997248` | SDSS J154846.00+405728.8 | `EA/WD` | 0.185515 | 2675 | 1.035056 | 0.185513 | 24.28 | 0.00109 % | Sí |
| `1144803397942158208` | Gaia DR3 1144803397942158208 | `E` | 0.292077 | 753 | 0.146041 | 0.146041 | 30.20 | 0.00152 % | Sí |
| `1680466809952508544` | NADA-V176 | `EA/WD` | 0.661909 | 3278 | 0.661914 | 0.132382 | 25.81 | 0.00088 % | Sí |
| `1702389319463842560` | STSP J160234.28+725208.5 | `EA/WD` | 0.201788 | 4764 | 0.201788 | 0.201786 | 43.30 | 0.00000 % | Sí |

Véase la ficha visual del control `SDSS J154846.00+405728.8`: [control_1383821420340997248.png](../figures/candidates/control_1383821420340997248.png) y [refined_1383821420340997248.png](../figures/candidates/refined_1383821420340997248.png).

---

## 3. *Cut-flow* de Fase 2 y auditoría multi-catálogo

| Etapa | Conteo | Observaciones |
| :--- | ---: | :--- |
| Piezas objetivo no-VSX descargadas | **165** | 159 `OK` en IRSA ZTF, 6 `EMPTY` |
| Con 0 épocas limpias / 1–29 épocas | **6** / **2** | Auditadas sin descartes silenciosos |
| Analizadas con LS + BLS ($N \ge 30$) | **157** | Mediana alineada por `(filtercode, oid)` sin recortar caídas |
| Unión de candidatas brutas (A $\cup$ B $\cup$ C) | **74** | A: 10, B: 63, C: 35 |
| Cruzadas contra SIMBAD + Chen+20 + ASAS-SN + ATLAS + VSX | **74** | En Chen+20: 1; en ASAS-SN: 0; en ATLAS: 0; en VSX $\le 5''$: 0 |
| Eclipsantes profundas verificadas del valle (`v1.1`) | **6** | Intervalo de consistencia $\mathrm{BJD}_{\mathrm{TDB}}$ (punto medio) con **0 puntos de línea base** en 6/6 |

---

## 4. Binarias eclipsantes confirmadas del valle profundo (ausentes de AAVSO VSX)

Todas presentan caída estrecha repetida en múltiples ciclos y firma cromática compatible con pares enana blanca + estrella fría ($\Delta g > \Delta r$ cuando ambas bandas muestrean la totalidad; en `3575967986576126976` y `3752663151587305728` la banda `zg` cae por debajo del límite de detección de ZTF durante la totalidad y solo presenta 1 punto en ingreso). El periodo $P$ y su incertidumbre $\sigma_P$ corresponden al punto medio y semiancho del intervalo de consistencia con **0 puntos de línea base** en el núcleo del eclipse (en el control `1383821420340997248`, `P = 0.18551529 ± 1.4e-08 d`, que encierra exactamente $P_{\mathrm{VSX}} = 0.185515296\text{ d}$). La significación estadística se verificó con 500 simulaciones Monte Carlo preservando la cadencia nocturna real de ZTF (`FAP < 0.002` usando solo $R$ en 5/6 objetos; `FAP = 0.010` solo con $R$ en `3752663151587305728` por tener 7 noches, y $P_{\mathrm{veto}} = 9.9\times 10^{-7}$ al exigir 0/539 puntos de línea base dentro del arco de eclipse).

| `source_id` | ID van Roestel (2026) | RA / Dec J2000 (°) | $G$ / $M_G$ | $P \pm \sigma_P$ ($\mathrm{BJD}_{\mathrm{TDB}}$, d) | $T_0$ ($\mathrm{BJD}_{\mathrm{TDB}}$) | Captura | $\Delta g (N)$ / $\Delta r (N)$ (mag) | SIMBAD / Literatura | Ficha |
| :--- | :--- | :---: | :---: | :--- | ---: | :---: | :---: | :--- | :--- |
| `2370288276231298432` | `ZTFJ0041-1639` | 10.34312, -16.65212 | 17.15 / 10.46 | `0.19121862 ± 8.5e-08` | 2459168.74121 | 25/25 | 2.94 (13) / 1.51 (12) | Ausente en VSX, SIMBAD, Chen+20, ASAS-SN, ATLAS; en van Roestel (2026) | [refined_2370288276231298432.png](../figures/candidates/refined_2370288276231298432.png) |
| `3575967986576126976` | `ZTFJ1222-1338` | 185.70062, -13.64892 | 18.24 / 12.22 | `0.07513502 ± 3.8e-08` | 2459709.73944 | 11/12 | 0.48 (1) / 1.69 (10) | Ausente en VSX, SIMBAD, Chen+20, ASAS-SN, ATLAS; en van Roestel (2026) | [refined_3575967986576126976.png](../figures/candidates/refined_3575967986576126976.png) |
| `3752663151587305728` | `ZTFJ1014-1515` | 153.65654, -15.25554 | 18.87 / 11.97 | `0.24102713 ± 3.2e-07` | 2460372.44899 | 8/8 | 0.42 (1) / 1.30 (7) | Ausente en VSX, SIMBAD, Chen+20, ASAS-SN, ATLAS; en van Roestel (2026) | [refined_3752663151587305728.png](../figures/candidates/refined_3752663151587305728.png) |
| `2564954125578601472` | `ZTFJ0133+0538` | 23.30245, 5.64537 | 18.41 / 11.74 | `0.36432454 ± 2.3e-07` | 2459280.61672 | 21/21 | 2.43 (8) / 1.18 (13) | SIMBAD `PM*`; K2 `EPIC 220448185` (fondo); en van Roestel (2026); falta en VSX | [refined_2564954125578601472.png](../figures/candidates/refined_2564954125578601472.png) |
| `1128036811987813888` | `ZTFJ1020+7716` | 155.08771, 77.28246 | 17.50 / 11.16 | `1.38205105 ± 7.0e-06` | 2459153.88623 | 19/19 | 2.69 (7) / 1.20 (12) | SIMBAD `EB*` (`2MASS J10202102+7716569`, PCEB); van Roestel (2026); falta en VSX | [refined_1128036811987813888.png](../figures/candidates/refined_1128036811987813888.png) |
| `6765026180753366400` | `ZTFJ1936-2755` | 294.13368, -27.92091 | 17.77 / 11.34 | `0.08386421 ± 6.3e-08` | 2460562.69013 | 9/9 | 0.60 (4) / 0.57 (5) | SIMBAD `EB*` (PCEB); en van Roestel (2026); falta en VSX | [refined_6765026180753366400.png](../figures/candidates/refined_6765026180753366400.png) |

### Detalle físico observado en la inspección visual (`v1.1`)
- **`2370288276231298432` / `ZTFJ0041-1639`** ($P = 0.19121862 \pm 8.5\times 10^{-8}\text{ d} = 4.58925\text{ h}$, $P_{\mathrm{vR26}} = 0.191218617\text{ d}$): 25/25 caídas alineadas en una totalidad de fondo plano de $\sim 10.0\text{ min}$ con **0 puntos de línea base**, caída en azul $\Delta g \approx 2.94\text{ mag}$ ($N=13$) y en rojo $\Delta r \approx 1.51\text{ mag}$ ($N=12$) (la hipótesis $2P$ cae a 12/25 e introduce 55 puntos de línea base). Ausente en VSX y SIMBAD.
- **`3575967986576126976` / `ZTFJ1222-1338`** ($P = 0.07513502 \pm 3.8\times 10^{-8}\text{ d} = 1.80324\text{ h}$, $P_{\mathrm{vR26}} = 0.075134942\text{ d}$): 11/12 caídas capturadas con **0 puntos de línea base** ($\Delta r \approx 1.69\text{ mag}$, $N=10$; en `zg` solo 1 punto en ingreso con $+0.48\text{ mag}$ al caer la totalidad bajo el límite de detección; el único punto excluido a `y_rel = 0.414` en MJD 60396 corresponde a un frame de baja profundidad `limitmag = 19.43`). Ausente en VSX y SIMBAD.
- **`3752663151587305728` / `ZTFJ1014-1515`** ($P = 0.24102713 \pm 3.2\times 10^{-7}\text{ d} = 5.78465\text{ h}$, $P_{\mathrm{vR26}} = 0.241026742\text{ d}$): 8/8 caídas capturadas en 7 noches con **0/539 puntos de línea base** en el núcleo ($\Delta r \approx 1.30\text{ mag}$, $N=7$; 1 punto de ingreso en `zg` con $+0.42\text{ mag}$). Significación estadística confirmada por veto conjunto ($P_{\mathrm{veto}} = 9.9\times 10^{-7}$; único pico en $[0.05, 15]\text{ d}$ con $\le 2$ puntos de línea base). Ausente en VSX y SIMBAD.
- **`2564954125578601472` / `ZTFJ0133+0538`** ($P = 0.36432454 \pm 2.3\times 10^{-7}\text{ d} = 8.74379\text{ h}$, $P_{\mathrm{vR26}} = 0.364324537\text{ d}$, coincidente a $0.17\text{ ms}$): 21/21 caídas capturadas con **0 puntos de línea base** y marcada asimetría cromática ($\Delta g \approx 2.43\text{ mag}$ con $N=8$, $\Delta r \approx 1.18\text{ mag}$ con $N=13$). En SIMBAD figura como `PM*` y en la literatura de K2 se identifica como la binaria eclipsante de fondo detrás de `EPIC 220448185`; falta en VSX.
- **`1128036811987813888` / `ZTFJ1020+7716`** ($P = 1.38205105 \pm 7.0\times 10^{-6}\text{ d} = 33.16923\text{ h}$, $P_{\mathrm{vR26}} = 1.382052198\text{ d}$): 19/19 caídas bloqueadas con **0 puntos de línea base**, $\Delta g = 2.69\text{ mag}$ ($N=7$) y $\Delta r = 1.20\text{ mag}$ ($N=12$). Ya conocida como PCEB/`EB*` en SIMBAD y literatura CSIC; pendiente de alta en VSX.
- **`6765026180753366400` / `ZTFJ1936-2755`** ($P = 0.08386421 \pm 6.3\times 10^{-8}\text{ d} = 2.01274\text{ h}$, $P_{\mathrm{vR26}} = 0.083864177\text{ d}$): el solucionador resuelve inequívocamente el alias sidéreo de 1 día entre $0.08386421\text{ d}$ (**9/9 eclipses, 0 puntos de línea base**) y $0.091564\text{ d}$ (5/9 eclipses, 30 puntos de línea base), con $\Delta g = 0.60\text{ mag}$ ($N=4$) y $\Delta r = 0.57\text{ mag}$ ($N=5$). Figura en SIMBAD como `EB*` y en van Roestel (2026); falta en VSX.

---

## 5. Descartes y falsos positivos limpiados manualmente
La inspección visual y el análisis de artefactos descartaron los siguientes falsos positivos del barrido automático bruto:
1. **Cajas BLS con ciclo de trabajo irreal (`dur/P > 0.25`) o alias lunares/diurnos:** Picos alrededor de $P \approx 0.5079\text{ d}$, $1.035\text{ d}$ ($1 - 1/29.53\text{ d}^{-1}$) y $29.5\text{ d}$ producidos por la ventana observacional y el ciclo lunar sobre curvas planas.
2. **Erupciones o noches aisladas confundidas con periodos:**
   - `Gaia DR3 1293077557469962112` (`GALEX J144921.2+352431`, `WD*` en SIMBAD): presenta **una única erupción de $\sim 1.3\text{ mag}$** alrededor de MJD 58280 (no un periodo de $1.5356\text{ d}$). Véase [cand_02_1293077557469962112.png](../figures/candidates/cand_02_1293077557469962112.png).
   - `Gaia DR3 4493890188081406720` (`G 139-45`, binaria orbital Gaia de $162.5\text{ d}$): solo presenta **una única noche débil** (MJD ~ 59315) en ZTF, insuficiente para establecer periodo eclipsante en ZTF. Véase [cand_11_4493890188081406720.png](../figures/candidates/cand_11_4493890188081406720.png).
   - `Gaia DR3 975233175654585600` (`SDSS J073721.36+464136.9`, `**`): variabilidad real continua e irregular ($\chi^2_\nu = 8.23$, $\mathrm{MAD\text{-}SNR} = 2.20$), pero el periodo LS de $17.40\text{ d}$ no muestra una fase limpia. Véase [cand_04_975233175654585600.png](../figures/candidates/cand_04_975233175654585600.png).

---

## 6. Propuesta de «Pieza #1» para AAVSO VSX
Dado que una cuenta nueva de AAVSO VSX solo puede enviar **1 objeto inicial** hasta su revisión y aprobación humana, la candidata más sólida y limpia para inaugurar el historial es:

- **Candidata #1 recomendada: `Gaia DR3 2370288276231298432` (`ZTFJ0041-1639`)**
  - **Por qué:** **25 de 25 eclipses** capturados en 21 ciclos durante 7.03 años de ZTF (`zg` y `zr`), profundidad enorme y cromática de libro ($\Delta g \approx 2.94\text{ mag}$, $\Delta r \approx 1.51\text{ mag}$), periodo orbital ultracerrado y sin ambigüedad ($P = 0.19121862 \pm 8.5\times 10^{-8}\text{ d}$ en $\mathrm{BJD}_{\mathrm{TDB}}$, totalidad plana de $\sim 10.0\text{ min}$ con **0 puntos de línea base**), excelente astrometría Gaia (`RUWE = 1.08`, $M_G = 10.46 \pm 0.05$, $d \approx 218\text{ pc}$) y **ausencia en AAVSO VSX y SIMBAD** (catalogada como `ZTFJ0041-1639` en van Roestel 2026).
  - **Alternativa de respaldo igualmente ausente de VSX y SIMBAD:** **`Gaia DR3 3575967986576126976` (`ZTFJ1222-1338`)** ($P = 0.07513502 \pm 3.8\times 10^{-8}\text{ d}$, eclipses de $\Delta r \approx 1.69\text{ mag}$).

---

## 7. Nota de actualización `v1.2` (cotas binomiales MC 95 % e higiene de identificadores)
- **Cotas superiores binomiales unilaterales al 95 % (500 ensayos MC preservando cadencia nocturna real):** para los 6 sistemas con `0/500` excedencias (`mc_fap_est = 1/501 = 0.001996`), la cota superior exacta Clopper-Pearson unilateral al 95 % es **`mc_fap_ul95_onesided = 0.005974`** (`Beta(1, 500)`); para `3752663151587305728` (`ZTFJ1014-1515`, `4/500` excedencias, `mc_fap_est = 5/501 = 0.009980`), la cota unilateral al 95 % es **`0.018213`** (`Beta(5, 496)`), reforzada por `P_veto = 9.9e-7` con `0/539` puntos de línea base en el núcleo.
- **Definición geométrica del intervalo de periodo:** `period_interval_type = GEOMETRIC_ZERO_BASELINE_CONSISTENCY` aclara que `[period_ci_min_d, period_ci_max_d]` es un intervalo geométrico de consistencia con 0 puntos de línea base en el núcleo, no un intervalo de verosimilitud gaussiano.
- **Higiene de IDs (`vsx_oid`):** eliminados los sufijos `.0` de serialización `float64` en `valley_gold_crossmatched.csv`.
