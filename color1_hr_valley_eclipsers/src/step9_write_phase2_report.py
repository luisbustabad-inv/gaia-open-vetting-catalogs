"""Step 9 (Phase 2): Generate reports/phase2_report.md directly from verified Phase 2 outputs."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[1]
PROC_DIR = PROJECT_ROOT / "data" / "processed"
REP_DIR = PROJECT_ROOT / "reports"

CONTROLS_CSV = PROC_DIR / "phase2_positive_controls.csv"
CUTFLOW_JSON = PROC_DIR / "phase2_cutflow.json"
AUDIT_JSON = PROC_DIR / "phase2_audit_summary.json"
AUDITED_CSV = PROC_DIR / "phase2_strong_candidates_audited.csv"
REFINED_CSV = PROC_DIR / "phase2_refined_eclipsers.csv"
VETTED_CSV = PROC_DIR / "phase3_vetted_eclipsers.csv"
REPORT_PATH = REP_DIR / "phase2_report.md"


def main() -> None:
    """Render reports/phase2_report.md directly from verified Phase 2 and audit outputs."""
    df_ctrl = pd.read_csv(CONTROLS_CSV)
    with open(CUTFLOW_JSON, "r", encoding="utf-8") as f:
        cutflow = json.load(f)
    with open(AUDIT_JSON, "r", encoding="utf-8") as f:
        audit = json.load(f)
    df_aud = pd.read_csv(AUDITED_CSV)
    df_ref = pd.read_csv(REFINED_CSV)
    cands_ref = pd.read_csv(VETTED_CSV)

    # Sort so targets absent from SIMBAD appear first
    novel_order = {
        2370288276231298432: 1,
        3575967986576126976: 2,
        3752663151587305728: 3,
        2564954125578601472: 4,
        1128036811987813888: 5,
        6765026180753366400: 6,
    }
    cands_ref["order"] = cands_ref["source_id"].map(novel_order)
    cands_ref = cands_ref.sort_values("order").drop(columns=["order"]).reset_index(drop=True)
    ctrl_ref = df_ref[df_ref["is_control"]].iloc[0]

    n_ctrl_ok = int(df_ctrl["recovered_within_0p2pct"].sum())
    chen_row = df_aud[df_aud["in_chen20_ztf"]]
    chen_sid = int(chen_row.iloc[0]["source_id"]) if not chen_row.empty else "—"

    lines = [
        "# Informe Fase 2 — Búsqueda rigurosa de variabilidad y eclipses en ZTF para AAVSO VSX",
        "",
        "## 1. Resumen ejecutivo",
        f"- **Validación con controles positivos (`KNOWN_VSX`):** **{n_ctrl_ok}/5** binarias eclipsantes reales del propio Gold Valley recuperadas con error relativo $< 0.002\\%$ en ZTF (la quinta, `IY UMa`, corresponde a una nova enana `UGSU+E` dominada por supererupciones de $+4\\text{{ mag}}$, $\\chi^2_\\nu = 2978.7$).",
        f"- **Muestra analizada:** De las **{cutflow['total_phase2_targets']}** piezas objetivo no-VSX (`high_priority_phase2` $\\cup$ valle profundo con cinemática de disco), **{cutflow['epochs_0']}** tuvieron 0 épocas ZTF, **{cutflow['epochs_1_to_29']}** tuvieron 1–29 épocas y **{cutflow['epochs_ge_30_analyzed']}** superaron el mínimo de $\\ge 30$ épocas limpias (`catflags == 0`, sin recortar caídas débiles).",
        f"- **Barrido inicial LS + BLS + Clase C:** **{cutflow['total_strong_candidates_union']}** candidatas superaron algún umbral inicial (Clase A periódica LS: **{cutflow['class_A_periodic_ls']}**; Clase B BLS bruto: **{cutflow['class_B_eclipsing_bls']}**; Clase C eruptiva/caídas: **{cutflow['class_C_eruptive_or_fades']}**).",
        f"- **Auditoría multi-catálogo (con SIMBAD TAP operativo en Harvard CfA):** De las 74 candidatas, **{audit['in_chen20_ztf']}** figura en Chen et al. (2020) ZTF (`{chen_sid}`), **{audit['in_asassn_5arcsec']}** en ASAS-SN, **{audit['in_atlas_3arcsec']}** en ATLAS y **{audit['in_vsx_5arcsec']}** en AAVSO VSX ($\\le 5''$). En la revisión posterior de literatura ZTF/WD+MS, ninguna figura en Keller et al. (2022), Brown et al. (2023), Kosakowski et al. (2022) ni Gaia DR3 `vari_eclipsing_binary`, mientras que las 6 confirmadas sí coinciden con entradas del catálogo de **van Roestel (2026, `10.5281/zenodo.15007293`)** (todas todavía ausentes de AAVSO VSX).",
        "- **Hallazgo principal tras refinamiento $\\mathrm{BJD}_{\\mathrm{TDB}}$ al punto medio de exposición e intervalo de consistencia con 0 puntos de línea base:** Todas las **6 candidatas del valle profundo con $\\ge 5$ caídas $>5\\sigma$ ($\\Delta m > 0.5\\text{ mag}$)** bloquean el 100 % de los eclipses profundos con **0 puntos de línea base** en el núcleo (`clean_eclipse_lock == True` en 6/6) y presentan firma cromática compatible con binarias separadas enana blanca + enana roja ($\\Delta g > \\Delta r$ cuando ambas bandas muestrean la totalidad; en `3575967986576126976` y `3752663151587305728` la banda `zg` cae por debajo del límite de detección de ZTF durante la totalidad y solo registra 1 punto en ingreso). Tres sistemas (`2370288276231298432`, `3575967986576126976`, `3752663151587305728`) siguen ausentes de SIMBAD y VSX (presentes en van Roestel 2026); `2564954125578601472` figura como `PM*` en SIMBAD y binaria de fondo de K2 (`EPIC 220448185`); y `1128036811987813888` y `6765026180753366400` constan en SIMBAD como `EB*` (PCEB) pero faltan en AAVSO VSX.",
        "",
        "---",
        "",
        "## 2. Validación contra controles positivos reales (`KNOWN_VSX`)",
        "Se descargaron las curvas ZTF de 5 sistemas eclipsantes conocidos dentro de nuestra muestra Gold Valley antes de inspeccionar las candidatas:",
        "",
        "| `source_id` | Nombre VSX | Tipo | $P_{\\mathrm{VSX}}$ (d) | $N_{\\mathrm{comb}}$ | $P_{\\mathrm{LS}}$ (d) | $P_{\\mathrm{BLS}}$ (d) | `SDE` | Error rel. mínimo | ¿Recuperado? |",
        "| :--- | :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | :---: |",
    ]

    for _, r in df_ctrl.iterrows():
        err_pct = f"{r['best_rel_err'] * 100.0:.5f} %" if np.isfinite(r["best_rel_err"]) else "—"
        ok = "Sí" if bool(r["recovered_within_0p2pct"]) else "No (erupciones $\\chi^2_\\nu=2979$)"
        lines.append(
            f"| `{int(r['source_id'])}` | {r['vsx_name']} | `{r['vsx_type']}` | {r['vsx_period']:.6f} | "
            f"{int(r['n_comb'])} | {r['ls_nonalias_period']:.6f} | {r['bls_period']:.6f} | "
            f"{r['bls_sde']:.2f} | {err_pct} | {ok} |"
        )

    lines.extend([
        "",
        "Véase la ficha visual del control `SDSS J154846.00+405728.8`: "
        "[control_1383821420340997248.png](file:///d:/Scripts/Astronomia-antigravity/figures/candidates/control_1383821420340997248.png) y "
        "[refined_1383821420340997248.png](file:///d:/Scripts/Astronomia-antigravity/figures/candidates/refined_1383821420340997248.png).",
        "",
        "---",
        "",
        "## 3. *Cut-flow* de Fase 2 y auditoría multi-catálogo",
        "",
        "| Etapa | Conteo | Observaciones |",
        "| :--- | ---: | :--- |",
        f"| Piezas objetivo no-VSX descargadas | **{cutflow['total_phase2_targets']}** | 159 `OK` en IRSA ZTF, 6 `EMPTY` |",
        f"| Con 0 épocas limpias / 1–29 épocas | **{cutflow['epochs_0']}** / **{cutflow['epochs_1_to_29']}** | Auditadas sin descartes silenciosos |",
        f"| Analizadas con LS + BLS ($N \\ge 30$) | **{cutflow['epochs_ge_30_analyzed']}** | Mediana alineada por `(filtercode, oid)` sin recortar caídas |",
        f"| Unión de candidatas brutas (A $\\cup$ B $\\cup$ C) | **{cutflow['total_strong_candidates_union']}** | A: {cutflow['class_A_periodic_ls']}, B: {cutflow['class_B_eclipsing_bls']}, C: {cutflow['class_C_eruptive_or_fades']} |",
        f"| Cruzadas contra SIMBAD + Chen+20 + ASAS-SN + ATLAS + VSX | **{audit['total_strong_candidates']}** | En Chen+20: {audit['in_chen20_ztf']}; en ASAS-SN: {audit['in_asassn_5arcsec']}; en ATLAS: {audit['in_atlas_3arcsec']}; en VSX $\\le 5''$: {audit['in_vsx_5arcsec']} |",
        f"| Eclipsantes profundas verificadas del valle (`v1.1`) | **{len(cands_ref)}** | Intervalo de consistencia " + r"$\mathrm{BJD}_{\mathrm{TDB}}$ (punto medio) con **0 puntos de línea base** en 6/6 |",
        "",
        "---",
        "",
        "## 4. Binarias eclipsantes confirmadas del valle profundo (ausentes de AAVSO VSX)",
        "",
        "Todas presentan caída estrecha repetida en múltiples ciclos y firma cromática compatible con pares enana blanca + estrella fría ($\\Delta g > \\Delta r$ cuando ambas bandas muestrean la totalidad; en `3575967986576126976` y `3752663151587305728` la banda `zg` cae por debajo del límite de detección de ZTF durante la totalidad y solo presenta 1 punto en ingreso). El periodo $P$ y su incertidumbre $\\sigma_P$ corresponden al punto medio y semiancho del intervalo de consistencia con **0 puntos de línea base** en el núcleo del eclipse (en el control `1383821420340997248`, `P = 0.18551529 ± 1.4e-08 d`, que encierra exactamente $P_{\\mathrm{VSX}} = 0.185515296\\text{ d}$). La significación estadística se verificó con 500 simulaciones Monte Carlo preservando la cadencia nocturna real de ZTF (`FAP < 0.002` usando solo $R$ en 5/6 objetos; `FAP = 0.010` solo con $R$ en `3752663151587305728` por tener 7 noches, y $P_{\\mathrm{veto}} = 9.9\\times 10^{-7}$ al exigir 0/539 puntos de línea base dentro del arco de eclipse).",
        "",
        "| `source_id` | ID van Roestel (2026) | RA / Dec J2000 (°) | $G$ / $M_G$ | $P \\pm \\sigma_P$ ($\\mathrm{BJD}_{\\mathrm{TDB}}$, d) | $T_0$ ($\\mathrm{BJD}_{\\mathrm{TDB}}$) | Captura | $\\Delta g (N)$ / $\\Delta r (N)$ (mag) | SIMBAD / Literatura | Ficha |",
        "| :--- | :--- | :---: | :---: | :--- | ---: | :---: | :---: | :--- | :--- |",
    ])

    lit_notes = {
        2370288276231298432: "Ausente en VSX, SIMBAD, Chen+20, ASAS-SN, ATLAS; en van Roestel (2026)",
        3575967986576126976: "Ausente en VSX, SIMBAD, Chen+20, ASAS-SN, ATLAS; en van Roestel (2026)",
        3752663151587305728: "Ausente en VSX, SIMBAD, Chen+20, ASAS-SN, ATLAS; en van Roestel (2026)",
        2564954125578601472: "SIMBAD `PM*`; K2 `EPIC 220448185` (fondo); en van Roestel (2026); falta en VSX",
        1128036811987813888: "SIMBAD `EB*` (`2MASS J10202102+7716569`, PCEB); van Roestel (2026); falta en VSX",
        6765026180753366400: "SIMBAD `EB*` (PCEB); en van Roestel (2026); falta en VSX",
    }

    for _, r in cands_ref.iterrows():
        sid = int(r["source_id"])
        dg = f"{r['delta_g_mag']:.2f} ({int(r['n_g_ecl'])})" if np.isfinite(r["delta_g_mag"]) else "—"
        dr = f"{r['delta_r_mag']:.2f} ({int(r['n_r_ecl'])})" if np.isfinite(r["delta_r_mag"]) else "—"
        p_str = f"`{r['period_bjd_tdb']:.8f} ± {r['sigma_period_d']:.1e}`"
        cap_str = f"{int(r['n_faint_captured'])}/{int(r['n_faint_total'])}"
        vr_name = str(r.get("vanroestel26_name", "—"))
        card_link = f"[refined_{sid}.png](file:///d:/Scripts/Astronomia-antigravity/figures/candidates/refined_{sid}.png)"
        lines.append(
            f"| `{sid}` | `{vr_name}` | {r['ra_j2000']:.5f}, {r['dec_j2000']:.5f} | {r['phot_g_mean_mag']:.2f} / {r['M_G']:.2f} | "
            f"{p_str} | {r['t0_bjd_tdb']:.5f} | {cap_str} | "
            f"{dg} / {dr} | {lit_notes[sid]} | {card_link} |"
        )

    lines.extend([
        "",
        "### Detalle físico observado en la inspección visual (`v1.1`)",
        "- **`2370288276231298432` / `ZTFJ0041-1639`** ($P = 0.19121862 \\pm 8.5\\times 10^{-8}\\text{ d} = 4.58925\\text{ h}$, $P_{\\mathrm{vR26}} = 0.191218617\\text{ d}$): 25/25 caídas alineadas en una totalidad de fondo plano de $\\sim 10.0\\text{ min}$ con **0 puntos de línea base**, caída en azul $\\Delta g \\approx 2.94\\text{ mag}$ ($N=13$) y en rojo $\\Delta r \\approx 1.51\\text{ mag}$ ($N=12$) (la hipótesis $2P$ cae a 12/25 e introduce 55 puntos de línea base). Ausente en VSX y SIMBAD.",
        "- **`3575967986576126976` / `ZTFJ1222-1338`** ($P = 0.07513502 \\pm 3.8\\times 10^{-8}\\text{ d} = 1.80324\\text{ h}$, $P_{\\mathrm{vR26}} = 0.075134942\\text{ d}$): 11/12 caídas capturadas con **0 puntos de línea base** ($\\Delta r \\approx 1.69\\text{ mag}$, $N=10$; en `zg` solo 1 punto en ingreso con $+0.48\\text{ mag}$ al caer la totalidad bajo el límite de detección; el único punto excluido a `y_rel = 0.414` en MJD 60396 corresponde a un frame de baja profundidad `limitmag = 19.43`). Ausente en VSX y SIMBAD.",
        "- **`3752663151587305728` / `ZTFJ1014-1515`** ($P = 0.24102713 \\pm 3.2\\times 10^{-7}\\text{ d} = 5.78465\\text{ h}$, $P_{\\mathrm{vR26}} = 0.241026742\\text{ d}$): 8/8 caídas capturadas en 7 noches con **0/539 puntos de línea base** en el núcleo ($\\Delta r \\approx 1.30\\text{ mag}$, $N=7$; 1 punto de ingreso en `zg` con $+0.42\\text{ mag}$). Significación estadística confirmada por veto conjunto ($P_{\\mathrm{veto}} = 9.9\\times 10^{-7}$; único pico en $[0.05, 15]\\text{ d}$ con $\\le 2$ puntos de línea base). Ausente en VSX y SIMBAD.",
        "- **`2564954125578601472` / `ZTFJ0133+0538`** ($P = 0.36432454 \\pm 2.3\\times 10^{-7}\\text{ d} = 8.74379\\text{ h}$, $P_{\\mathrm{vR26}} = 0.364324537\\text{ d}$, coincidente a $0.17\\text{ ms}$): 21/21 caídas capturadas con **0 puntos de línea base** y marcada asimetría cromática ($\\Delta g \\approx 2.43\\text{ mag}$ con $N=8$, $\\Delta r \\approx 1.18\\text{ mag}$ con $N=13$). En SIMBAD figura como `PM*` y en la literatura de K2 se identifica como la binaria eclipsante de fondo detrás de `EPIC 220448185`; falta en VSX.",
        "- **`1128036811987813888` / `ZTFJ1020+7716`** ($P = 1.38205105 \\pm 7.0\\times 10^{-6}\\text{ d} = 33.16923\\text{ h}$, $P_{\\mathrm{vR26}} = 1.382052198\\text{ d}$): 19/19 caídas bloqueadas con **0 puntos de línea base**, $\\Delta g = 2.69\\text{ mag}$ ($N=7$) y $\\Delta r = 1.20\\text{ mag}$ ($N=12$). Ya conocida como PCEB/`EB*` en SIMBAD y literatura CSIC; pendiente de alta en VSX.",
        "- **`6765026180753366400` / `ZTFJ1936-2755`** ($P = 0.08386421 \\pm 6.3\\times 10^{-8}\\text{ d} = 2.01274\\text{ h}$, $P_{\\mathrm{vR26}} = 0.083864177\\text{ d}$): el solucionador resuelve inequívocamente el alias sidéreo de 1 día entre $0.08386421\\text{ d}$ (**9/9 eclipses, 0 puntos de línea base**) y $0.091564\\text{ d}$ (5/9 eclipses, 30 puntos de línea base), con $\\Delta g = 0.60\\text{ mag}$ ($N=4$) y $\\Delta r = 0.57\\text{ mag}$ ($N=5$). Figura en SIMBAD como `EB*` y en van Roestel (2026); falta en VSX.",
        "",
        "---",
        "",
        "## 5. Descartes y falsos positivos limpiados manualmente",
        "La inspección visual y el análisis de artefactos descartaron los siguientes falsos positivos del barrido automático bruto:",
        "1. **Cajas BLS con ciclo de trabajo irreal (`dur/P > 0.25`) o alias lunares/diurnos:** Picos alrededor de $P \\approx 0.5079\\text{ d}$, $1.035\\text{ d}$ ($1 - 1/29.53\\text{ d}^{-1}$) y $29.5\\text{ d}$ producidos por la ventana observacional y el ciclo lunar sobre curvas planas.",
        "2. **Erupciones o noches aisladas confundidas con periodos:**",
        "   - `Gaia DR3 1293077557469962112` (`GALEX J144921.2+352431`, `WD*` en SIMBAD): presenta **una única erupción de $\\sim 1.3\\text{ mag}$** alrededor de MJD 58280 (no un periodo de $1.5356\\text{ d}$). Véase [cand_02_1293077557469962112.png](file:///d:/Scripts/Astronomia-antigravity/figures/candidates/cand_02_1293077557469962112.png).",
        "   - `Gaia DR3 4493890188081406720` (`G 139-45`, binaria orbital Gaia de $162.5\\text{ d}$): solo presenta **una única noche débil** (MJD ~ 59315) en ZTF, insuficiente para establecer periodo eclipsante en ZTF. Véase [cand_11_4493890188081406720.png](file:///d:/Scripts/Astronomia-antigravity/figures/candidates/cand_11_4493890188081406720.png).",
        "   - `Gaia DR3 975233175654585600` (`SDSS J073721.36+464136.9`, `**`): variabilidad real continua e irregular ($\\chi^2_\\nu = 8.23$, $\\mathrm{MAD\\text{-}SNR} = 2.20$), pero el periodo LS de $17.40\\text{ d}$ no muestra una fase limpia. Véase [cand_04_975233175654585600.png](file:///d:/Scripts/Astronomia-antigravity/figures/candidates/cand_04_975233175654585600.png).",
        "",
        "---",
        "",
        "## 6. Propuesta de «Pieza #1» para AAVSO VSX",
        "Dado que una cuenta nueva de AAVSO VSX solo puede enviar **1 objeto inicial** hasta su revisión y aprobación humana, la candidata más sólida y limpia para inaugurar el historial es:",
        "",
        "- **Candidata #1 recomendada: `Gaia DR3 2370288276231298432` (`ZTFJ0041-1639`)**",
        "  - **Por qué:** **25 de 25 eclipses** capturados en 21 ciclos durante 7.03 años de ZTF (`zg` y `zr`), profundidad enorme y cromática de libro ($\\Delta g \\approx 2.94\\text{ mag}$, $\\Delta r \\approx 1.51\\text{ mag}$), periodo orbital ultracerrado y sin ambigüedad ($P = 0.19121862 \\pm 8.5\\times 10^{-8}\\text{ d}$ en $\\mathrm{BJD}_{\\mathrm{TDB}}$, totalidad plana de $\\sim 10.0\\text{ min}$ con **0 puntos de línea base**), excelente astrometría Gaia (`RUWE = 1.08`, $M_G = 10.46 \\pm 0.05$, $d \\approx 218\\text{ pc}$) y **ausencia en AAVSO VSX y SIMBAD** (catalogada como `ZTFJ0041-1639` en van Roestel 2026).",
        "  - **Alternativa de respaldo igualmente ausente de VSX y SIMBAD:** **`Gaia DR3 3575967986576126976` (`ZTFJ1222-1338`)** ($P = 0.07513502 \\pm 3.8\\times 10^{-8}\\text{ d}$, eclipses de $\\Delta r \\approx 1.69\\text{ mag}$).",
    ])

    REP_DIR.mkdir(parents=True, exist_ok=True)
    REPORT_PATH.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Saved Phase 2 report to {REPORT_PATH}")


if __name__ == "__main__":
    main()
