# Ficha lista para AAVSO VSX — Pieza #1 (`Gaia DR3 2370288276231298432` / `ZTFJ0041-1639`)

Puedes usar esta ficha tanto cuando tu cuenta se replique en el formulario de **Submit** de VSX como para abrir directamente un hilo en el **VSX Forum** de AAVSO (`https://www.aavso.org/forums`). Valores actualizados y verificados en la auditoría `v1.1` (efemérides $\mathrm{BJD}_{\mathrm{TDB}}$ al punto medio de exposición e intervalo de consistencia con 0 puntos de línea base).

## Campos exactos para VSX
| Campo VSX | Valor exacto | Notas |
| :--- | :--- | :--- |
| **Primary Name** | `Gaia DR3 2370288276231298432` | Designación en van Roestel (2026): `ZTFJ0041-1639` (ausente de VSX y SIMBAD) |
| **Coordinates (J2000.0)** | `00 41 22.35 -16 39 07.6` | En grados: `10.343117, -16.652125` (propagadas desde Gaia J2016.0) |
| **Variability Type** | `EA/WD` | Eclipsante separada con componente enana blanca (caída cromática $\Delta g > \Delta r$) |
| **Max magnitude (band)** | `17.42` (`zg`) / `17.42` (`zr`) | Mediana fuera de eclipse en ZTF DR; $G = 17.15$ |
| **Min magnitude (band)** | `20.36` (`zg`, p90 `20.52`) / `18.93` (`zr`, p90 `19.09`) | Totalidad plana; $\Delta g \approx 2.94\text{ mag}$ ($N=13$), $\Delta r \approx 1.51\text{ mag}$ ($N=12$) |
| **Epoch ($T_0$)** | `2459168.74121` (`BJD_TDB`, punto medio) | Equivalente en `HJD`: `2459168.74044`; mínimo primario observado en ZTF |
| **Period (days)** | `0.19121862` (± `8.5e-08`) | $4.589247\text{ h}$; **25/25** épocas de eclipse en **21 ciclos distintos** durante **7.03 años** con **0 puntos de línea base** en el núcleo |
| **Eclipse Duration (`D`)** | `3.6 %` (~`10.0 min`) | Ancho completo mínimo del arco de eclipse (`arc_width`) |

## Texto listo para el campo *Remarks* (en inglés estándar de VSX)
```text
Detached WD+M eclipsing binary identified in the Gaia DR3 H-R diagram valley (M_G = 10.46 +/- 0.05, BP-RP = 0.950, RUWE = 1.08) and vetted with archival ZTF DR photometry (catflags == 0, mid-exposure BJD_TDB; dataset DOI 10.5281/zenodo.25327086). Zero-baseline consistency refinement locks all 25/25 eclipse detections across 21 distinct orbital cycles over a 7.03-year baseline (P = 0.19121862 +/- 8.5e-08 d, T0 = 2459168.74121 BJD_TDB) with 0 baseline contaminants in the ~10.0-min eclipse core and strong chromatic depth (delta_zg = 2.94 mag, N=13; delta_zr = 1.51 mag, N=12). Isolated optical source in DESI Legacy Survey DR10 with 0 Gaia DR3 neighbors within 10 arcsec. Crossmatched as ZTFJ0041-1639 in van Roestel (2026, 10.5281/zenodo.15007293); not yet listed in AAVSO VSX or SIMBAD.
```

## Imágenes de respaldo que puedes adjuntar
- Curva de luz y zoom del eclipse: [refined_2370288276231298432.png](file:///d:/Scripts/Astronomia-antigravity/figures/candidates/refined_2370288276231298432.png)
- Recorte óptico limpio (sin vecinos en $10''$): [03_eclipsers_optical_vetting.png](file:///d:/Scripts/Astronomia-antigravity/figures/03_eclipsers_optical_vetting.png)
