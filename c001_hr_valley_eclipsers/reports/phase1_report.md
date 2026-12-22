# Informe Fase 1 — Censo riguroso del «valle vacío» del diagrama H-R en Gaia DR3

## 1. Resumen ejecutivo
- **Muestra Gold Valley obtenida (`N4`):** **312** objetos reales en Gaia DR3 ($d \le 250\text{ pc}$, $\varpi/\sigma_\varpi \ge 15$, $\delta > -28^\circ$, $|b| > 20^\circ$, dominio de color $G_{\mathrm{BP}} - G_{\mathrm{RP}} \in [0.225, 1.575]$).
- **Integridad de descarga:** Consulta asíncrona contra `gaiadr3.gaia_source` verificada contra el servidor (`COUNT(*) = 7227`, filas descargadas `= 7227`, cero truncamiento).
- **Desglose astrométrico (`RUWE`):** **280** fuentes con `RUWE <= 1.4` y **32** con `RUWE > 1.4` (retenidas explícitamente como candidatas a binarias con perturbación orbital).
- **Cinemática tangencial ($v_{\mathrm{tan}}$):** **95** fuentes con $v_{\mathrm{tan}} \ge 150\text{ km/s}$ (halo/subenanas pobres en metales) y **217** con cinemática de disco ($v_{\mathrm{tan}} < 150\text{ km/s}$). En el **valle profundo** ($\ge 2.0\text{ mag}$ bajo el corte superior de secuencia principal), hay **176** estrellas, de las cuales **173** tienen cinemática de disco y **148** no figuran en VSX ni en los catálogos especializados consultados.
- **Estado del cruce VSX / catálogos:** **33** ya en AAVSO VSX ($\le 3.0''$), **2** en catálogos especializados fuera de VSX y **277** sin registro en VSX ni en dichos catálogos (`UNCATALOGUED_NOT_VSX`).
- **Prioridad máxima para Fase 2 (`high_priority_phase2`, fuera de VSX):** **26** piezas con señal explícita en Gaia (`vari_summary`, `nss_two_body_orbit` o `RUWE > 1.4`).

---

## 2. Formulaciones matemáticas exactas y referencias
Todas las magnitudes derivadas se calculan en [gaia_math.py](file:///d:/Scripts/Astronomia-antigravity/src/gaia_math.py) y se verifican mediante pruebas unitarias en [test_gaia_math.py](file:///d:/Scripts/Astronomia-antigravity/tests/test_gaia_math.py):

1. **Factor de exceso BP/RP corregido $C^*$ y envolvente $\sigma_{C^*}(G)$** — Riello et al. (2021, *A&A* 649, A3, Tabla 2 y Ec. 18):
   $$C^* = \text{phot\_bp\_rp\_excess\_factor} - f(G_{\mathrm{BP}} - G_{\mathrm{RP}})$$
   $$f(x) = \begin{cases} 1.154360 + 0.033772\,x + 0.032277\,x^2 & x < 0.5 \\ 1.162004 + 0.011464\,x + 0.049255\,x^2 - 0.005879\,x^3 & 0.5 \le x < 4.0 \\ 1.057572 + 0.140537\,x & x \ge 4.0 \end{cases}$$
   $$\sigma_{C^*}(G) = 0.0059898 + 8.817481 \times 10^{-12} \cdot G^{7.618399}$$
2. **Propagación formal de errores fotométricos y de magnitud absoluta** (válida en el régimen $\varpi/\sigma_\varpi \ge 15$, donde el sesgo por inversión de paralaje es $\lesssim 0.4\%$):
   $$\sigma_m = \frac{2.5}{\ln 10}\frac{1}{\mathrm{SNR}}, \qquad M_G = G + 5\log_{10}(\varpi/\mathrm{mas}) - 10$$
   $$\sigma_{M_G} = \sqrt{\sigma_G^2 + \left(\frac{5}{\ln 10}\frac{\sigma_\varpi}{\varpi}\right)^2}, \qquad |\Delta M_{G,\mathrm{zp}}| = \left|5\log_{10}\left(\frac{\varpi + 0.017}{\varpi}\right)\right|$$
   El piso sistemático de calibración fotométrica de Gaia DR3 es $\sim 2.8\text{–}3.8\text{ mmag}$ (Riello et al. 2021) y la escala del punto cero global de paralaje es $|\varpi_{\mathrm{zp}}| \approx 0.017\text{ mas}$ (Lindegren et al. 2021, *A&A* 649, A4).
3. **Desplazamiento teórico de binaria de igual brillo:** $\Delta M_{G,\mathrm{eq}} = 2.5\log_{10}(2) \approx 0.752575\text{ mag}$.
4. **Propagación astrométrica J2016.0 $\rightarrow$ J2000.0:** Movimiento espacial completo en ICRS con `astropy.coordinates.SkyCoord.apply_space_motion` usando $(\alpha, \delta, \varpi, \mu_{\alpha^*}, \mu_\delta)$ de Gaia DR3 (y $v_r = 0$ cuando falta, ya que la aceleración perspectiva en 16 años a $d > 10\text{ pc}$ es despreciable).
5. **Velocidad tangencial exacta:** $v_{\mathrm{tan}} = k\,\mu/\varpi$ con $k = 1\,\mathrm{AU} / 1\,\mathrm{yr} = 4.740470464\text{ km s}^{-1}\text{ yr}^{-1}\text{ pc}^{-1}$ y propagación formal $\sigma_{v_{\mathrm{tan}}}$.

---

## 3. Fronteras empíricas del valle (muestras locales de referencia)
- **Referencia Secuencia Principal ($d \le 50\text{ pc}$, $\varpi/\sigma_\varpi \ge 20$):** 27243 descargadas $\rightarrow$ 26597 tras $|C^*| \le 3\sigma_{C^*}$ $\rightarrow$ **22598** limpias (rama MS: **20909**).
- **Referencia Enanas Blancas ($d \le 100\text{ pc}$, $\varpi/\sigma_\varpi \ge 20$):** 14601 descargadas $\rightarrow$ 14199 tras $|C^*| \le 3\sigma_{C^*}$ $\rightarrow$ **12496** limpias (rama WD: **11085**).
- **Bimodalidad verificada ($C < 2.0$ en $50\text{ pc}$):** El hueco central en $D = M_G - (4.0\,C + 7.5) \in [-3.5, +0.5]$ contiene exactamente **0 estrellas**.
- **Dominio de color común bien poblado ($N \ge 20$ por bin en ambas ramas):** $C \in [0.225, 1.575]$, con una brecha mínima de **6.586 mag** entre $M_{G,\mathrm{MS,99.5}}(C)$ y $\min(M_{G,\mathrm{WD,0.5}}, M_{G,\mathrm{WD,50}} - 2.5\log_{10} 2)$. Véase [01_reference_cmd_valley.png](file:///d:/Scripts/Astronomia-antigravity/figures/01_reference_cmd_valley.png).

---

## 4. Auditoría secuencial (*Cut-flow*) de la muestra del valle

| Paso | Criterio aplicado | Estrellas restantes |
| :--- | :--- | ---: |
| **N0** | ADQL two-segment linear envelope (d<=250 pc, plx/err>=15, dec>-28, |b|>20, 0.225<=BP-RP<=1.575; >=0.38 mag MS & >=0.68 mag WD margins) | **7227** |
| **N1** | Inside empirical valley (3*sigma_M_G margin from MS_p995+0.50 and WD_upper-0.30) | **1235** |
| **N2** | Riello et al. (2021) photometric excess |C*| <= 3*sigma_C*(G) | **391** |
| **N3** | BP and RP blended transit fraction < 0.10 | **339** |
| **N4** | Gold Valley: ipd_frac_multi_peak <= 2 | **312** |

- **Extinción `ag_gspphot` en `N4`:** disponible en 94/312 objetos (mediana `0.1254 mag`, máximo `0.5293 mag`), confirmando el régimen de baja extinción esperado para $|b| > 20^\circ$ y $d \le 250\text{ pc}$.

---

## 5. Cruce astrométrico J2000 contra catálogos públicos
- **Servidor VizieR utilizado:** `vizier.idia.ac.za` (espejo oficial V7.6.1).
- **Estado de SIMBAD durante la ejecución:** `SIMBAD unavailable during run (https://simbad.cds.unistra.fr/simbad/sim-tap/sync -> HTTP 404; https://simbad.cfa.harvard.edu/simbad/sim-tap/sync -> ReadTimeout)` (se documenta con total transparencia; no se ha asumido ni inventado ningún dato de SIMBAD).

| Categoría / Catálogo | Conteo (sobre 312) | Notas |
| :--- | ---: | :--- |
| `KNOWN_VSX` ($\le 3.0''$ J2000) | **33** | Diagnóstico $3.0''\text{–}5.0''$: 0 |
| `KNOWN_CATALOG_NOT_VSX` | **2** | En GF21 ($P_{\mathrm{WD}} \ge 0.75$), Culpan22 o Ritter & Kolb, fuera de VSX |
| `UNCATALOGUED_NOT_VSX` | **277** | Sin entrada en VSX ni en los catálogos especializados anteriores |
| Gentile Fusillo et al. (2021) | **97** | 3 con $P_{\mathrm{WD}} \ge 0.75$ |
| Culpan et al. (2022) subenanas calientes | **0** | El dominio $C \ge 0.225$ queda al rojo de las sdB aisladas |
| Ritter & Kolb (`B/cb/cbdata`, $\le 3.0''$) | **9** | Variables cataclísmicas conocidas |
| Gaia DR3 `vari_summary` / `VARIABLE` | **22** / **19** | `vari_classifier_result`: 18 |
| Gaia DR3 `nss_two_body_orbit` | **5** | 2 de ellas ausentes de VSX |
| Prioridad Fase 2 (`high_priority_phase2`) | **26** | Ausentes en VSX con señal de variabilidad, NSS o `RUWE > 1.4` |

- **Validación física con las 33 piezas `KNOWN_VSX`:** `ROT` (7), `EA/WD` (6), `UGSU` (4), `UGSU+E` (3), `E` (2), `VAR` (2), `EW` (2), `AM` (1), `ELL` (1), `UGWZ/DQ+E+ZZ/GWLIB` (1), `WD` (1), `EA` (1), `ZZA` (1), `UG:` (1). El 100 % corresponde a sistemas exóticos reales del valle (novas enanas, binarias eclipsantes con enana blanca, polares, elipsoidales y rotadores activos).
- **Distribución visual:** Véase [02_valley_candidates_cmd.png](file:///d:/Scripts/Astronomia-antigravity/figures/02_valley_candidates_cmd.png).

---

## 6. Top 20 piezas prioritarias para Fase 2 (`high_priority_phase2`, fuera de VSX)
Ordenadas por presencia de variabilidad/órbita en Gaia (`vari_summary` o `nss_two_body_orbit`), amplitud `range_mag_g_fov` y profundidad bajo el borde de la secuencia principal:

| `source_id` (Gaia DR3) | RA J2000 (°) | Dec J2000 (°) | $G$ | $C$ | $M_G \pm \sigma_{M_G}$ | $|C^*|/\sigma_{C^*}$ | `RUWE` | $v_{\mathrm{tan}}$ (km/s) | `ag_gspphot` | Indicador Gaia / Catálogo |
| :--- | ---: | ---: | ---: | ---: | :---: | ---: | ---: | ---: | ---: | :--- |
| `369003493921600128` | 11.834091 | 40.727215 | 15.811 | 1.565 | 9.211 ± 0.020 | 0.41 | 1.07 | 323.7 | — | vari_summary (dG=0.122) |
| `379359102453525376` | 6.637961 | 39.151213 | 15.789 | 0.630 | 11.774 ± 0.007 | 2.31 | 1.07 | 58.1 | — | vari_summary (dG=0.040), GF21(Pwd=0.26) |
| `381150829667344768` | 9.923173 | 40.915972 | 15.637 | 1.547 | 8.754 ± 0.017 | 0.00 | 0.96 | 106.3 | — | vari_summary (dG=0.015) |
| `5760633956731841920` | 132.257218 | -5.288582 | 13.381 | 0.858 | 6.459 ± 0.037 | 0.10 | 3.20 | 108.2 | — | NSS:Orbital P=733.2d, RUWE>1.4 |
| `4493890188081406720` | 262.883106 | 12.100390 | 13.683 | 1.433 | 7.932 ± 0.014 | 0.21 | 2.92 | 166.1 | 0.271 | NSS:Orbital P=162.5d, RUWE>1.4 |
| `6831162080042369920` | 321.882043 | -19.503836 | 17.192 | 0.276 | 10.831 ± 0.054 | 1.89 | 1.53 | 46.6 | — | RUWE>1.4, GF21(Pwd=0.75) |
| `4407358068921428224` | 245.833280 | -0.895794 | 18.060 | 1.170 | 11.370 ± 0.139 | 2.93 | 2.14 | 12.5 | — | RUWE>1.4 |
| `3214320405835578240` | 80.286254 | -2.010441 | 18.572 | 1.498 | 11.631 ± 0.138 | 1.36 | 1.45 | 1.6 | — | RUWE>1.4 |
| `2745376119609131136` | 0.143233 | 6.193294 | 17.114 | 1.255 | 10.525 ± 0.125 | 2.18 | 3.32 | 4.7 | — | RUWE>1.4 |
| `3595274693501937792` | 179.336947 | -6.732032 | 17.257 | 1.498 | 10.893 ± 0.091 | 0.61 | 2.04 | 21.3 | — | RUWE>1.4 |
| `5692173930379673600` | 147.583131 | -10.866184 | 17.782 | 1.532 | 10.832 ± 0.142 | 1.58 | 2.40 | 7.5 | — | RUWE>1.4 |
| `4566301481265552768` | 253.518225 | 23.124531 | 16.925 | 1.521 | 10.728 ± 0.142 | 1.94 | 7.18 | 9.0 | — | RUWE>1.4 |
| `1106809640505951872` | 95.600464 | 68.695934 | 16.748 | 1.276 | 9.975 ± 0.120 | 2.75 | 4.45 | 19.0 | — | RUWE>1.4 |
| `1047438452143062784` | 156.154509 | 59.260773 | 16.621 | 1.434 | 9.744 ± 0.108 | 1.57 | 4.50 | 6.3 | — | RUWE>1.4 |
| `2961676616871440640` | 78.632639 | -22.185405 | 15.277 | 1.002 | 8.434 ± 0.110 | 1.64 | 10.37 | 7.9 | — | RUWE>1.4 |
| `2858723192767001600` | 7.385210 | 29.427664 | 13.386 | 0.836 | 7.026 ± 0.112 | 0.64 | 23.64 | 6.8 | — | RUWE>1.4 |
| `2849989359591366144` | 0.991360 | 24.595810 | 14.968 | 1.301 | 8.536 ± 0.093 | 2.28 | 8.79 | 8.1 | — | RUWE>1.4 |
| `3611061172214489344` | 200.164565 | -12.435912 | 12.653 | 1.122 | 7.788 ± 0.028 | 0.27 | 7.78 | 134.0 | — | RUWE>1.4 |
| `1178595620807235200` | 220.254919 | 12.084207 | 13.829 | 1.431 | 8.308 ± 0.022 | 0.39 | 2.22 | 13.9 | — | RUWE>1.4 |
| `6193227980522691328` | 201.361771 | -24.847794 | 13.960 | 1.043 | 7.227 ± 0.025 | 0.99 | 2.11 | 87.6 | — | RUWE>1.4 |

---

## 7. Siguiente paso recomendado (Fase 2 — ZTF + AAVSO VSX)
1. Descargar las curvas de luz reales de **ZTF** (`irsa.ipac.caltech.edu`, bandas `zg` y `zr`) no solo para las **26 piezas `high_priority_phase2`**, sino también para las **146 piezas `UNCATALOGUED_NOT_VSX` del valle profundo con cinemática de disco** ($M_G - M_{G,\mathrm{MS,99.5}} \ge 2.5\text{ mag}$, $v_{\mathrm{tan}} < 150\text{ km/s}$), ya que las binarias eclipsantes cerradas ($P < 1\text{ d}$) tienen `RUWE ~ 1.0` y suelen escapar al muestreo disperso de Gaia.
2. Ejecutar periodogramas **Lomb-Scargle** y **Box Least Squares (BLS)** con cálculo riguroso de **False Alarm Probability (FAP)**, filtro de alias sidéreos/diurnos ($P \approx 1\text{ d}, 0.5\text{ d}$), y ajuste de fase por bandadas (`zg` vs `zr`).
3. Empaquetar cualquier variable nueva verificada en el formato exacto que exige la moderación humana de **AAVSO VSX**.
