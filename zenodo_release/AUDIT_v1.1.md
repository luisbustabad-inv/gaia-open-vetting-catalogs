# Informe de Auditoría Técnica y Metodológica (`v1` $\rightarrow$ `v1.1`)

**Registro auditado:** `10.5281/zenodo.25327087` (`v1`, Concept DOI `10.5281/zenodo.25327086`)  
**Fecha:** 2026-12-17  
**Veredicto general:** La selección astrométrica y fotométrica en **Gaia DR3** (Fase 1, 312 estrellas) y las **6 detecciones de binarias eclipsantes** en **ZTF DR** son **100 % reales y científicamente sólidas** (0 falsos positivos). Sin embargo, la auditoría detectó **3 hallazgos de severidad ALTA**, **4 de severidad MEDIA** y **5 de severidad BAJA** en las efemérides, las incertidumbres, la redacción de novedad bibliográfica y la higiene del paquete `v1`. Todos han sido corregidos y verificados en la versión **`v1.1`**.

---

## 1. Hallazgos detectados en `v1` y correcciones aplicadas en `v1.1`

### Severidad ALTA
1. **Novedad bibliográfica incompleta respecto a van Roestel (2026) y K2 (`EPIC 220448185`):**
   - **Hallazgo:** Ninguna de las 6 estrellas figura en AAVSO VSX, Gaia DR3 `vari_eclipsing_binary`, Chen et al. (2020) ZTF, ASAS-SN, ATLAS, Keller et al. (2022), Brown et al. (2023) ni Kosakowski et al. (2022), y tres (`2370288276231298432`, `3575967986576126976`, `3752663151587305728`) carecen de entrada en SIMBAD. Sin embargo, el cruce contra el catálogo de **Jan van Roestel (2026-04-29, `10.5281/zenodo.15007293`, `janvanroestel.github.io/eclipsingWD-explorer`)** demostró que **las 6 ya estaban catalogadas allí** (`ZTFJ0041-1639`, `ZTFJ1222-1338`, `ZTFJ1014-1515`, `ZTFJ0133+0538`, `ZTFJ1020+7716`, `ZTFJ1936-2755`), y `2564954125578601472` constaba además en la literatura K2 como la binaria eclipsante de fondo detrás de `EPIC 220448185`.
   - **Corrección (`v1.1`):** Se incorporan las columnas `vanroestel26_name`, `vanroestel26_period_d`, `vanroestel26_tags`, `vanroestel26_doi` y `other_literature_ref` en [phase3_vetted_eclipsers.csv](file:///d:/Scripts/Astronomia-antigravity/data/processed/phase3_vetted_eclipsers.csv), y se actualizan [README.md](file:///d:/Scripts/Astronomia-antigravity/zenodo_release/README.md), [phase2_report.md](file:///d:/Scripts/Astronomia-antigravity/reports/phase2_report.md), [VSX_SUBMISSION_PIECE1.md](file:///d:/Scripts/Astronomia-antigravity/reports/VSX_SUBMISSION_PIECE1.md) y los metadatos de [upload_to_zenodo.py](file:///d:/Scripts/Astronomia-antigravity/src/upload_to_zenodo.py).
2. **Sesgo sistemático de $-15.0\text{ s}$ en `t0_bjd_tdb` (`mjd` inicio vs. punto medio de exposición):**
   - **Hallazgo:** La comprobación directa de marcas temporales ZTF muestra que `hjd` de IRSA ya está en el **punto medio de exposición**, mientras `mjd` es el **inicio de exposición**: $\mathrm{mediana}(\mathrm{HJD}_{\text{IRSA}} - \mathrm{HJD}(\mathrm{MJD})) = +15.000\text{ s}$ para `exptime = 30 s` (con desviación en tomas aisladas de 300–600 s). `step10` convertía `mjd` a $\mathrm{BJD}_{\mathrm{TDB}}$ sin sumar `0.5 * exptime / 86400`, adelantando $T_0$ sistemáticamente 15 s.
   - **Corrección (`v1.1`):** Nueva función verificada [`ztf_mjd_to_bjd_tdb_mid`](file:///d:/Scripts/Astronomia-antigravity/src/ztf_analysis.py) (+ pruebas unitarias en [test_ztf_analysis.py](file:///d:/Scripts/Astronomia-antigravity/tests/test_ztf_analysis.py)), usada consistentemente en [step8_refine_eclipsers.py](file:///d:/Scripts/Astronomia-antigravity/src/step8_refine_eclipsers.py) y [step10_vetting_and_cutouts.py](file:///d:/Scripts/Astronomia-antigravity/src/step10_vetting_and_cutouts.py).
3. **Rejilla de frecuencias gruesa (241/401 puntos) e incertidumbre $\sigma_P$ subestimada (`2.5×`–`12.2×`):**
   - **Hallazgo:** En `v1`, `step8` refinaba sobre 241 frecuencias (paso más grueso que $\sigma_P$), `step10` re-evaluaba 401 puntos atascándose en `P_bjd == P_hjd` en 4/6 objetos, y maximizar $R(f)$ sin veto de línea base desplazaba los periodos hasta `-6.3σ` (`2564954125578601472`) respecto a `P_vR` introduciendo 8 puntos de línea base en el núcleo (`-4.8σ` respecto a VSX en el control `1383821420340997248`).
   - **Corrección (`v1.1`):** Implementado [`refine_eclipse_consistency_interval`](file:///d:/Scripts/Astronomia-antigravity/src/ztf_analysis.py) sobre 80,001 frecuencias en $\mathrm{BJD}_{\mathrm{TDB}}$ (punto medio), tomando el punto medio y semiancho exacto del intervalo con contaminación mínima (`0` puntos de línea base en las **6/6** confirmadas + control `1383821420340997248`, donde `P = 0.185515285 ± 1.37e-8 d` encierra `P_VSX = 0.185515296 d`).

### Severidad MEDIA
1. **Profundidad cromática $\Delta g = -0.012\text{ mag}$ en `3575967986576126976` y afirmación generalizada `Δg > Δr`:** En `v1`, `step8` incluía puntos de línea base dentro de `core_half` al calcular `delta_g_mag`. En `v1.1` se restringe a puntos en eclipse (`y_rel > 0.30`, dando $\Delta g = +0.48\text{ mag}$ con $N=1$ en ingreso) y se especifica explícitamente que en `3575967986576126976` y `3752663151587305728` la banda `zg` cae por debajo del límite de detección de ZTF durante la totalidad.
2. **Dos objetos marcados con `clean_eclipse_lock = False` y rutas locales Windows en el CSV:** En `v1`, `3575967986576126976` y `2564954125578601472` tenían `clean_eclipse_lock = False` y `confirmed_valley_eclipsers_6.csv` exponía rutas `D:\Scripts\...`. En `v1.1`, **6/6** alcanzan `n_baseline_in_core == 0` y `clean_eclipse_lock == True`, y `cutout_path` se sustituye por el nombre portable `cutout_file`.
3. **Salto de 1 ciclo en `t0_bjd_tdb` en `6765026180753366400` (`-7186 s` respecto a `t0_hjd`):** En `v1.1`, `t0_bjd_tdb` se ancla al ciclo más cercano a la mediana de eclipses y `t0_hjd` se alinea al mismo ciclo entero.
4. **Cuantificación Monte Carlo de `3752663151587305728` (7 noches):** En 500 ensayos Monte Carlo preservando la cadencia real (`audit_part_a.py`), 5/6 objetos + control obtienen `0/500` falsas alarmas (`FAP < 0.0020` solo con $R$), mientras `3752663151587305728` obtiene `4/500` (`FAP = 0.0100`) usando solo $R$, pero con **0/539** puntos de línea base en el arco de `2.53 %` ($P_{\text{veto}} = (1 - 0.0253)^{539} = 9.9\times 10^{-7}$), siendo el **único pico** en $[0.05, 15]\text{ d}$ con $\le 2$ puntos de línea base.

### Severidad BAJA
1. Corrección de llaves dobles LaTeX erróneas en comandos `\text` y `\sigma` de [step4_report_and_plots.py](file:///d:/Scripts/Astronomia-antigravity/src/step4_report_and_plots.py) y [step11_build_release_package.py](file:///d:/Scripts/Astronomia-antigravity/src/step11_build_release_package.py).
2. Preservación de `server_count = 7227` y `jobid` al ejecutar [step2_query_valley.py](file:///d:/Scripts/Astronomia-antigravity/src/step2_query_valley.py) en modo caché, actualización de la descripción `N0` y comentario del margen WD (`>= 0.68 mag` real), y eliminación de código muerto (`build_piecewise_adql_case`).
3. Consistencia exacta de conteo entre `step8` y `step10` (`n_eclipse_epochs_vetted == n_faint_captured` en los 6 objetos, corrigiendo `9` vs `10` en `6765026180753366400`).
4. Corrección de `"Bustabad, Luis"` $\rightarrow$ `"Bustabad Alonso, Luis"` y soporte `--new-version-of <RECORD_ID>` en [upload_to_zenodo.py](file:///d:/Scripts/Astronomia-antigravity/src/upload_to_zenodo.py), más alineación del nombre de ZIP `gaia_hr_valley_eclipsers_v1.1.zip`.
5. Sustitución de `ProcessPoolExecutor(max_workers=48)` por `ThreadPoolExecutor(max_workers=8)` en [audit_part_a.py](file:///d:/Scripts/Astronomia-antigravity/src/audit_part_a.py) (evitando agotamiento de memoria en Windows).

---

## 2. Comparativa cuantitativa `v1` vs. `v1.1` vs. referencia externa

| `source_id` | Ref. externa | $P_{\text{ref}}$ (d) | $P_{\text{v1, BJD}}$ (d) | $P_{\text{v1.1, BJD}} \pm \sigma_P$ (d) | Dif. `v1.1` $-$ `ref` | Base en núcleo (`v1` $\rightarrow$ `v1.1`) | `FAP` MC solo $R$ (500) / $P_{\text{veto}}$ |
| :--- | :--- | ---: | ---: | :--- | ---: | :---: | :---: |
| `1383821420340997248` *(ctrl)* | VSX `SDSS J1548+4057` | `0.185515296` | `0.185515178` *(HJD)* | `0.185515285 ± 1.4e-08` | `-1.1e-08` (`-0.8σ`) | `21` $\rightarrow$ **`0`** | `< 0.0020` / `1.1e-44` |
| `2370288276231298432` | vR26 `ZTFJ0041-1639` | `0.191218617` | `0.191218608` *(HJD `.814`)* | `0.191218624 ± 8.5e-08` | `+7.0e-09` (`+0.1σ`) | `2` $\rightarrow$ **`0`** | `< 0.0020` / `4.8e-11` |
| `3575967986576126976` | vR26 `ZTFJ1222-1338` | `0.075134942` | `0.075134998` | `0.075135024 ± 3.8e-08` | `+8.2e-08` (`+2.2σ`)\* | `4` $\rightarrow$ **`0`** | `< 0.0020` / `3.9e-11` |
| `3752663151587305728` | vR26 `ZTFJ1014-1515` | `0.241026742` | `0.241026986` | `0.241027129 ± 3.2e-07` | `+3.9e-07` (`+1.2σ`)\* | `0` $\rightarrow$ **`0`** | `0.0100` / `9.9e-07` |
| `2564954125578601472` | vR26 `ZTFJ0133+0538` | `0.364324537` | `0.364323949` | `0.364324535 ± 2.3e-07` | `-1.8e-09` (`-0.01σ`) | `8` $\rightarrow$ **`0`** | `< 0.0020` / `2.9e-12` |
| `1128036811987813888` | vR26 `ZTFJ1020+7716` | `1.382052198` | `1.382056807` | `1.382051048 ± 7.0e-06` | `-1.2e-06` (`-0.2σ`) | `1` $\rightarrow$ **`0`** | `< 0.0020` / `4.3e-07` |
| `6765026180753366400` | vR26 `ZTFJ1936-2755` | `0.083864177` | `0.083864206` | `0.083864213 ± 6.3e-08` | `+3.7e-08` (`+0.6σ`) | `0` $\rightarrow$ **`0`** | `< 0.0020` / `5.5e-04` |

*\*Nota:* Con nuestra línea base ZTF extendida (hasta 2025), las efemérides `v1.1` logran **0 puntos de línea base** en los 7 sistemas (incluidos `3575967986576126976` y `3752663151587305728`), mientras que el periodo anterior de van Roestel (2026) incluía 2 puntos de línea base recientes en esos dos objetos.

---

## 3. Verificaciones independientes que pasaron sin fallos

- **Matemática de Fase 1 ([gaia_math.py](file:///d:/Scripts/Astronomia-antigravity/src/gaia_math.py)):** Coeficientes de Riello et al. (2021) verificados dígito a dígito; recomputación completa de `M_G`, `sigma_M_G`, `c_star` y `v_tan_kms` en las 312 filas con error numérico $< 10^{-6}$, 0 duplicados y 0 `NaN`.
- **Completitud ADQL (`step2_query_valley.py`):** `COUNT(*) = 7227` exacto sin truncamiento y márgenes positivos en todo el dominio de color `[0.225, 1.575]` (`+0.3797 mag` en el lado MS, `+0.6800 mag` en el lado WD).
- **Cruce astrométrico VizieR:** Confirmado que VizieR indexa Gentile Fusillo et al. (2021) en J2016.0 (`0.030"` en J2016 vs. `4.684"` en J2000 en estrellas de alto movimiento propio; 0 estrellas perdidas en las 84 fuentes con $\mu > 200\text{ mas/yr}$).
- **Controles positivos y pruebas unitarias:** `4/5` controles eclipsantes VSX recuperados a $< 0.0016\%$ (5.º es la nova enana eruptiva `IY UMa`), división equilibrada en $2P$ (descartando el doble periodo en las 6), recortes ópticos LS-DR10 limpios y **`12/12` pruebas unitarias superadas (`pytest -v`)**.
