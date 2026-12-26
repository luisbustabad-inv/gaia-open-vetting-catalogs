"""Step 11 (Phase 3): Build self-contained Zenodo release package + ZIP archive,
Zenodo upload guide, and ready-to-submit AAVSO VSX card for Piece #1 (Gaia DR3 2370288276231298432).
"""

from __future__ import annotations

import hashlib
import json
import shutil
import zipfile
from pathlib import Path

import pandas as pd
from astropy import units as u
from astropy.coordinates import SkyCoord

PROJECT_ROOT = Path(__file__).resolve().parents[1]
PROC_DIR = PROJECT_ROOT / "data" / "processed"
FIG_DIR = PROJECT_ROOT / "figures"
FIG_CAND_DIR = FIG_DIR / "candidates"
REP_DIR = PROJECT_ROOT / "reports"
REL_DIR = PROJECT_ROOT / "zenodo_release"

ZIP_NAME = "gaia_hr_valley_eclipsers_v1.2.zip"
MANIFEST_NAME = "MANIFEST_SHA256.txt"
META_NAME = "zenodo_metadata_v1.2.json"


def _sha256_file(path: Path) -> str:
    """Compute streaming SHA-256 hex digest of a file."""
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def build_metadata(df_gold: pd.DataFrame, df_vet: pd.DataFrame) -> dict:
    """Construct validated Zenodo deposit metadata JSON for Color #1 v1.2."""
    desc = (
        f"v1.2 — Reproducible open-data catalog and vetting package isolating {len(df_gold)} photometrically "
        f"and astrometrically clean stars inside the empirical valley between the Main Sequence and the White "
        f"Dwarf cooling sequence in Gaia DR3 (d <= 250 pc, parallax/err >= 15, dec > -28 deg, |b| > 20 deg, "
        f"BP-RP in [0.225, 1.575]). Analyzing unclipped ZTF DR light curves (catflags == 0) confirms "
        f"{len(df_vet)} detached deep-valley eclipsing binaries absent from AAVSO VSX (all 6 crossmatch "
        f"van Roestel 2026, 10.5281/zenodo.15007293; 0 baseline contaminants in the eclipse core; <0.10 s "
        f"period agreement). v1.2 adds MANIFEST_SHA256.txt checksums, exact integer vsx_oid formatting, "
        f"explicit fixed-ephemeris Monte Carlo estimator (k+1)/(N+1) plus one-sided 95% binomial upper bound "
        f"(0.00597 for 0/500; 0.01821 for 4/500 on J1014), clarifies that sigma_period_d is the half-width of "
        f"the deterministic zero-baseline geometric consistency interval (not a Gaussian 1-sigma error), and "
        f"documents the 1-source IRSA 3-decimal phot_bp_rp_excess_factor rounding boundary (1.373 vs 1.3729024)."
    )
    return {
        "metadata": {
            "title": "Clean Census of the Gaia DR3 H-R Diagram Valley and Six Confirmed Deep-Valley Eclipsing Binaries from ZTF (v1.2)",
            "upload_type": "dataset",
            "version": "1.2",
            "publication_date": "2026-12-26",
            "description": desc,
            "creators": [{"name": "Bustabad Alonso, Luis", "orcid": "0009-0007-7015-0353"}],
            "access_right": "open",
            "license": "cc-by-4.0",
            "keywords": [
                "astronomy",
                "Gaia DR3",
                "ZTF",
                "eclipsing binaries",
                "white dwarfs",
                "post-common-envelope binaries",
                "H-R diagram",
                "open data",
            ],
        }
    }


def build_readme(df_gold: pd.DataFrame, df_vet: pd.DataFrame, cut1: dict, cut2: dict) -> str:
    """Create technical README.md for the Zenodo v1.1 dataset release."""
    lines = [
        "# Clean Census of the Gaia DR3 H-R Diagram Valley and Six Confirmed Deep-Valley Eclipsing Binaries (ZTF) — v1.2",
        "",
        "## Overview (English)",
        f"This reproducible dataset provides a high-purity census of **{len(df_gold)}** stars located strictly inside the empirical valley between the Main Sequence (MS) and the White Dwarf (WD) cooling sequence in Gaia DR3 ($d \\le 250\\text{{ pc}}$, $\\varpi/\\sigma_\\varpi \\ge 15$, $\\delta > -28^\\circ$, $|b| > 20^\\circ$, $G_{{\\mathrm{{BP}}}} - G_{{\\mathrm{{RP}}}} \\in [0.225, 1.575]$), together with ZTF DR time-series vetting that confirms **{len(df_vet)}** detached deep-valley eclipsing binaries absent from AAVSO VSX.",
        "",
        "### Resumen (Español)",
        f"Conjunto reproducible con **{len(df_gold)}** objetos limpios situados estrictamente en el valle empírico entre la secuencia principal y las enanas blancas en Gaia DR3, junto con el análisis de curvas de luz ZTF que confirma **{len(df_vet)}** binarias eclipsantes separadas del valle profundo (con firma cromática compatible con pares enana blanca + enana roja, $\\Delta g > \\Delta r$ cuando ambas bandas muestrean la totalidad; en dos sistemas débiles la banda `zg` cae bajo el límite de detección de ZTF durante la totalidad). Ninguna de las 6 figura en AAVSO VSX, Gaia DR3 `vari_eclipsing_binary`, Chen et al. (2020), ASAS-SN ni ATLAS; tres siguen ausentes de SIMBAD (`2370288276231298432`, `3575967986576126976`, `3752663151587305728`), `2564954125578601472` consta en SIMBAD como `PM*` y en la literatura K2 como binaria de fondo de `EPIC 220448185`, y todas coinciden con detecciones del catálogo ZTF de van Roestel (2026, `10.5281/zenodo.15007293`).",
        "",
        "## Version v1.2 Changelog (External Audit Fixes over v1.1)",
        "1. **Monte Carlo estimator & 95% one-sided binomial upper limit:** Added `mc_n_exceed`, `mc_fap_est = (k + 1) / (N + 1)` (`1/501 = 0.0020` for `k = 0`; `5/501 = 0.0100` for `J1014`), and exact Clopper-Pearson one-sided 95% upper bound `mc_fap_ul95_onesided` (`0.00597` for `0/500`; `0.01821` for `4/500` on `J1014`). Note that this fixed-ephemeris circular-concentration `R` Monte Carlo test does not incorporate full look-elsewhere search trials or the separate basal-point core veto.",
        "2. **Geometric consistency-interval nomenclature:** Explicitly labeled `sigma_period_d` (`period_interval_type = GEOMETRIC_ZERO_BASELINE_CONSISTENCY`) as the **half-width of the deterministic zero-baseline consistency interval**, NOT a calibrated Gaussian `1σ` error. All 6 periods agree with van Roestel (2026) within `< 0.10 s` (`J1222` and `J1014` correspond to `2.19` and `1.20` geometric half-widths).",
        "3. **Schema & manifest integrity:** Formatted `vsx_oid` as exact integer strings (`3193354`, no `.0` suffix), documented the single boundary source differing between IRSA 3-decimal rounding (`1.373`) and ESA (`1.3729024`) on `phot_bp_rp_excess_factor`, and added full `MANIFEST_SHA256.txt` + `zenodo_metadata_v1.2.json`.",
        "",
        "## Version v1.1 Changelog (Audit & Errata Fixes over v1)",
        "1. **Mid-exposure `BJD_TDB` ephemerides:** Corrected ZTF `mjd` start-of-exposure timestamps by adding `+0.5 * exptime / 86400` (`+15.0 s` for standard 30 s ZTF exposures) prior to barycentric light-travel correction (removing a systematic `-15 s` shift in all `v1` `t0_bjd_tdb` values), and aligned `t0_hjd` to the same cycle near the median eclipse epoch.",
        "2. **Zero-baseline consistency-interval periods & uncertainties:** Replaced the discrete 241/401-point `R(f)` grids with an 80,001-point zero-baseline consistency solver (`minimal_circular_arcs`) yielding `0` baseline points in the eclipse core across all 6 discoveries + control (`SDSS J1548+4057`), honest bracket uncertainties `sigma_period_d`, and cadence-preserving 500-trial Monte Carlo FAP (`data/audit_v1.1_verification.json`).",
        "3. **Clean chromatic depths & schema hygiene:** Computed `delta_g_mag`/`delta_r_mag` strictly on in-eclipse epochs (`y_rel > 0.30`, fixing `delta_g_mag = -0.012` on `3575967986576126976`), qualified the `Δg > Δr` statement for deep totalities below ZTF `zg` detection limit, replaced local Windows `cutout_path` strings with portable `cutout_file` filenames, and added explicit cross-identifications to van Roestel (2026, `10.5281/zenodo.15007293`) and K2 `EPIC 220448185`.",
        "",
        "---",
        "",
        "## Methodology & Exact Equations",
        "1. **Photometric quality cleaning — Riello et al. (2021, A&A 649, A3, Table 2 & Eq. 18):**",
        "   - Corrected BP/RP excess factor $C^* = C - f(G_{\\mathrm{BP}} - G_{\\mathrm{RP}})$ with $|C^*| \\le 3\\sigma_{C^*}(G)$, where $\\sigma_{C^*}(G) = 0.0059898 + 8.817481 \\times 10^{-12} G^{7.618399}$.",
        "   - Blended transit fractions $< 0.10$ in both BP and RP, and `ipd_frac_multi_peak <= 2`.",
        "2. **Empirical valley boundaries:** Built from clean local Gaia DR3 reference samples (MS $\\le 50\\text{ pc}$, $N=22,598$ cleaned; WD $\\le 100\\text{ pc}$, $N=12,496$ cleaned), requiring a $3\\sigma_{M_G}$ safety margin inside $M_{G,\\mathrm{MS,99.5}}(C) + 0.50\\text{ mag}$ and $\\min(M_{G,\\mathrm{WD,0.5}}(C), M_{G,\\mathrm{WD,50}}(C) - 2.5\\log_{10} 2) - 0.30\\text{ mag}$.",
        "3. **Parallax zero-point note:** Gaia DR3 global parallax zero-point scale $|\\varpi_{\\mathrm{zp}}| \\approx 0.017\\text{ mas}$ (Lindegren et al. 2021, A&A 649, A4); sensitivity $|\\Delta M_{G,\\mathrm{zp}}|$ is tabulated per star.",
        "4. **ZTF light-curve analysis:** Only `catflags == 0` epochs retained with **no faint-outlier clipping** so narrow eclipses are preserved. Periods were detected with Lomb-Scargle + two-regime Box Least Squares (Astropy) and refined in mid-exposure $\\mathrm{BJD}_{\\mathrm{TDB}}$ (Palomar Observatory) via zero-baseline consistency intervals.",
        "",
        "---",
        "",
        "## Package Contents",
        "- `data/gold_valley_gaia_dr3_312.csv`: Full 312-source Gold Valley catalog with propagated J2000 coordinates, error bounds, tangential velocities $v_{\\mathrm{tan}}$, and crossmatches (AAVSO VSX, Gentile Fusillo et al. 2021, Culpan et al. 2022, Ritter & Kolb).",
        "- `data/confirmed_valley_eclipsers_6.csv`: Vetted parameters (`period_bjd_tdb`, `sigma_period_d`, `period_ci_min_d`, `period_ci_max_d`, `t0_bjd_tdb`, $\\Delta g$, $\\Delta r$, distinct cycles, MC FAP, baseline veto probability, Gaia neighbor isolation, ZTF frame quality medians, van Roestel 2026 cross-IDs, and cutout filenames) for the 6 confirmed eclipsing binaries.",
        "- `data/valley_boundaries_50pc_100pc.json`: Empirical MS and WD percentile nodes with 95% bootstrap confidence intervals.",
        "- `data/cutflow_phase1.json` & `data/phase2_cutflow.json`: Exact non-truncated cut-flow counts.",
        "- `data/phase2_positive_controls.csv`: Validation benchmark against 5 `KNOWN_VSX` eclipsers in the same sample (4/5 recovered within $<0.002\\%$; 5th is dwarf nova IY UMa).",
        "- `data/audit_v1.1_verification.json` & `AUDIT_v1.1.md`: Complete quantitative audit verification (`audit_part_a.py` output + Spanish audit report).",
        "- `figures/`: Diagnostic CMD plots, optical field vetting mosaic (`03_eclipsers_optical_vetting.png`), positive control card, and 4-panel zoomed eclipse cards (`refined_*.png`).",
        "- `code/`: Full Python source code (`src/`), unit tests (`tests/`), and pinned `requirements.txt`.",
        "",
        "---",
        "",
        "## Key Column Dictionary (`confirmed_valley_eclipsers_6.csv`)",
        "- `source_id`: Gaia DR3 unique source identifier.",
        "- `ra_j2000`, `dec_j2000`: ICRS coordinates propagated from Gaia J2016.0 to J2000.0 (deg).",
        "- `period_bjd_tdb`, `sigma_period_d`, `period_ci_min_d`, `period_ci_max_d`: Midpoint and half-width / bounds of the zero-baseline eclipse consistency interval in mid-exposure $\\mathrm{BJD}_{\\mathrm{TDB}}$ (days).",
        "- `t0_bjd_tdb`: Mid-exposure primary minimum epoch in $\\mathrm{BJD}_{\\mathrm{TDB}}$ anchored near median eclipse time (days).",
        "- `duration_pct_of_period`: Full minimal eclipse arc width expressed as percentage of orbital period (`D %`).",
        "- `n_faint_captured`, `n_faint_total`, `n_baseline_in_core`, `n_distinct_eclipse_cycles`: Eclipse points locked in phase core (`n_baseline_in_core == 0` for all 6) and distinct orbital cycles observed.",
        "- `delta_g_mag`, `delta_r_mag`, `n_g_ecl`, `n_r_ecl`: Clean in-eclipse median fade depth and sample size (`y_rel > 0.30`) in `zg` / `zr`.",
        "- `mc_fap_r_only`, `baseline_veto_prob`: 500-trial cadence-preserving Monte Carlo FAP (circular concentration `R`-only) and Poisson probability `(1 - arc_width)^n_base` of 0 baseline contaminants.",
        "- `zg_base_med`, `zg_ecl_med`, `zr_base_med`, `zr_ecl_med`: Observed ZTF `zg`/`zr` baseline and in-eclipse medians (mag).",
        "- `n_neighbors_10arcsec`, `n_neighbors_4arcsec`: Gaia DR3 neighbor counts around J2016.0 position.",
        "- `chi_ecl_med`, `chi_base_med`, `sharp_ecl_med`, `sharp_base_med`: ZTF PSF quality medians inside vs. outside eclipse.",
        "- `vanroestel26_name`, `vanroestel26_period_d`, `vanroestel26_tags`, `vanroestel26_doi`, `other_literature_ref`: Cross-identifications in van Roestel (2026) and prior literature.",
        "- `cutout_survey`, `cutout_file`: Optical cutout survey and portable image filename.",
        "",
        "---",
        "",
        "## Acknowledgements",
        "- **ESA Gaia:** This work presents results from the European Space Agency (ESA) space mission Gaia (https://www.cosmos.esa.int/gaia), processed by the Gaia Data Processing and Analysis Consortium (DPAC).",
        "- **ZTF / IRSA:** Based on observations obtained with the Samuel Oschin Telescope 48-inch and the 60-inch Telescope at the Palomar Observatory as part of the Zwicky Transient Facility (ZTF) project, served via NASA/IPAC IRSA.",
        "- **CDS / VizieR / SIMBAD:** This research made use of the VizieR catalogue access tool (via official mirror `vizier.idia.ac.za`) and the SIMBAD database, operated at CDS, Strasbourg, France.",
        "- **DESI Legacy Imaging Surveys:** Optical field cutouts (`LS-DR10`) used public data from the DESI Legacy Imaging Surveys (https://www.legacysurvey.org/).",
    ]
    return "\n".join(lines) + "\n"


def write_zenodo_guide(df_gold: pd.DataFrame, df_vet: pd.DataFrame) -> Path:
    """Write step-by-step Spanish Zenodo upload guide with copy-paste metadata."""
    guide_path = REP_DIR / "ZENODO_UPLOAD_GUIDE.md"
    zip_path = REL_DIR / ZIP_NAME

    lines = [
        "# Guía paso a paso para publicar el paquete en Zenodo (CERN)",
        "",
        "Todo el material verificado está reunido en un único archivo listo para subir:",
        f"- **Archivo ZIP listo para subir:** [`{ZIP_NAME}`](file:///{zip_path.as_posix()}) (también tienes los archivos sueltos en [zenodo_release](file:///{REL_DIR.as_posix()})).",
        "",
        "## Pasos en la web de Zenodo",
        "1. Inicia sesión en [https://zenodo.org/](https://zenodo.org/) o usa `src/upload_to_zenodo.py --new-version-of 25327087` para crear el borrador `v1.1` bajo el mismo Concept DOI (`10.5281/zenodo.25327086`).",
        f"2. **Files:** Arrastra únicamente el archivo **`{ZIP_NAME}`** (tras borrar el `v1.zip` heredado en el borrador).",
        "3. **Version:** `1.1` (y **DOI** asignado automáticamente para la nueva versión).",
        "4. **Resource type:** `Dataset`.",
        "5. **Title:**",
        "   ```text",
        "   Clean Census of the Gaia DR3 H-R Diagram Valley and Six Confirmed Deep-Valley Eclipsing Binaries from ZTF",
        "   ```",
        "6. **Publication date:** Fecha actual (`2026-12-17`).",
        "7. **Creators:** `Bustabad Alonso, Luis`.",
        "8. **Description:** Copia y pega el texto siguiente:",
        "   ```text",
        f"   v1.1 — Reproducible open-data catalog and vetting package isolating {len(df_gold)} photometrically and astrometrically clean stars inside the empirical valley between the Main Sequence and the White Dwarf cooling sequence in Gaia DR3 (d <= 250 pc, parallax/err >= 15, dec > -28 deg, |b| > 20 deg, BP-RP in [0.225, 1.575]).",
        "",
        f"   By analyzing unclipped ZTF DR light curves (catflags == 0) across 157 targets with >= 30 clean epochs via Lomb-Scargle, Box Least Squares, and zero-baseline consistency-interval refinement in mid-exposure BJD_TDB, we confirm {len(df_vet)} detached deep-valley eclipsing binaries absent from AAVSO VSX (consistent with WD+M binaries showing delta_g > delta_r where both bands sample totality; in two fainter systems zg falls below ZTF detection in totality). None are in AAVSO VSX, Gaia DR3 vari_eclipsing_binary, Chen+2020 ZTF, ASAS-SN, ATLAS, Keller+2022, Brown+2023, or Kosakowski+2022; three (Gaia DR3 2370288276231298432, 3575967986576126976, 3752663151587305728) are absent from SIMBAD, while all 6 crossmatch entries in van Roestel (2026, 10.5281/zenodo.15007293) and 2564954125578601472 corresponds to the K2 EPIC 220448185 background binary.",
        "",
        "   All 6 systems have 0 baseline points inside the eclipse core, pass 10-arcsec Gaia DR3 neighbor checks, DESI Legacy Survey DR10 cutout inspection, and cadence-preserving Monte Carlo verification. v1.1 corrects a -15 s start- vs mid-exposure BJD_TDB offset, upgrades periods/uncertainties via zero-baseline consistency intervals, removes local paths, and adds van Roestel (2026) / K2 attributions.",
        "   ```",
        "9. **Licenses:** `Creative Commons Attribution 4.0 International (CC-BY-4.0)`.",
        "10. **Keywords:** `astronomy`, `Gaia DR3`, `ZTF`, `eclipsing binaries`, `white dwarfs`, `post-common-envelope binaries`, `H-R diagram`, `open data`.",
        "11. Haz clic en **Save draft** primero y luego en **Publish** tras verificar la vista previa.",
        "",
        "> **Nota importante:** En Zenodo, publicar una `v1.1` conserva intacta `v1` (`10.5281/zenodo.25327087`) y apunta el Concept DOI (`10.5281/zenodo.25327086`) a la última versión verificada.",
    ]
    guide_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return guide_path


def write_vsx_piece1(df_vet: pd.DataFrame) -> Path:
    """Write ready-to-submit AAVSO VSX / VSX Forum sheet for Piece #1 (Gaia DR3 2370288276231298432)."""
    r = df_vet[df_vet["source_id"].astype(str) == "2370288276231298432"].iloc[0]
    coord = SkyCoord(ra=float(r["ra_j2000"]) * u.deg, dec=float(r["dec_j2000"]) * u.deg, frame="icrs")
    ra_hms = coord.ra.to_string(unit=u.hour, sep=" ", precision=2, pad=True)
    dec_dms = coord.dec.to_string(unit=u.deg, sep=" ", precision=1, pad=True, alwayssign=True)
    vr_name = str(r.get("vanroestel26_name", "ZTFJ0041-1639"))

    out_path = REP_DIR / "VSX_SUBMISSION_PIECE1.md"
    lines = [
        f"# Ficha lista para AAVSO VSX — Pieza #1 (`Gaia DR3 2370288276231298432` / `{vr_name}`)",
        "",
        "Puedes usar esta ficha tanto cuando tu cuenta se replique en el formulario de **Submit** de VSX como para abrir directamente un hilo en el **VSX Forum** de AAVSO (`https://www.aavso.org/forums`). Valores actualizados y verificados en la auditoría `v1.1` (efemérides $\\mathrm{BJD}_{\\mathrm{TDB}}$ al punto medio de exposición e intervalo de consistencia con 0 puntos de línea base).",
        "",
        "## Campos exactos para VSX",
        "| Campo VSX | Valor exacto | Notas |",
        "| :--- | :--- | :--- |",
        f"| **Primary Name** | `Gaia DR3 2370288276231298432` | Designación en van Roestel (2026): `{vr_name}` (ausente de VSX y SIMBAD) |",
        f"| **Coordinates (J2000.0)** | `{ra_hms} {dec_dms}` | En grados: `{r['ra_j2000']:.6f}, {r['dec_j2000']:.6f}` (propagadas desde Gaia J2016.0) |",
        "| **Variability Type** | `EA/WD` | Eclipsante separada con componente enana blanca (caída cromática $\\Delta g > \\Delta r$) |",
        f"| **Max magnitude (band)** | `{r['zg_base_med']:.2f}` (`zg`) / `{r['zr_base_med']:.2f}` (`zr`) | Mediana fuera de eclipse en ZTF DR; $G = {r['phot_g_mean_mag']:.2f}$ |",
        f"| **Min magnitude (band)** | `{r['zg_ecl_med']:.2f}` (`zg`, p90 `{r['zg_ecl_p90']:.2f}`) / `{r['zr_ecl_med']:.2f}` (`zr`, p90 `{r['zr_ecl_p90']:.2f}`) | Totalidad plana; $\\Delta g \\approx {r['delta_g_mag']:.2f}\\text{{ mag}}$ ($N={int(r['n_g_ecl'])}$), $\\Delta r \\approx {r['delta_r_mag']:.2f}\\text{{ mag}}$ ($N={int(r['n_r_ecl'])}$) |",
        f"| **Epoch ($T_0$)** | `{r['t0_bjd_tdb']:.5f}` (`BJD_TDB`, punto medio) | Equivalente en `HJD`: `{r['t0_hjd']:.5f}`; mínimo primario observado en ZTF |",
        f"| **Period (days)** | `{r['period_bjd_tdb']:.8f}` (± `{r['sigma_period_d']:.1e}`) | $4.589247\\text{{ h}}$; **25/25** épocas de eclipse en **21 ciclos distintos** durante **{r['eclipse_time_span_yr']:.2f} años** con **0 puntos de línea base** en el núcleo |",
        f"| **Eclipse Duration (`D`)** | `{r['duration_pct_of_period']:.1f} %` (~`{r['core_full_dur_min']:.1f} min`) | Ancho completo mínimo del arco de eclipse (`arc_width`) |",
        "",
        "## Texto listo para el campo *Remarks* (en inglés estándar de VSX)",
        "```text",
        f"Detached WD+M eclipsing binary identified in the Gaia DR3 H-R diagram valley (M_G = {r['M_G']:.2f} +/- {r['sigma_M_G']:.2f}, BP-RP = {r['bp_rp']:.3f}, RUWE = {r['ruwe']:.2f}) and vetted with archival ZTF DR photometry (catflags == 0, mid-exposure BJD_TDB; dataset DOI 10.5281/zenodo.25327086). Zero-baseline consistency refinement locks all 25/25 eclipse detections across 21 distinct orbital cycles over a 7.03-year baseline (P = {r['period_bjd_tdb']:.8f} +/- {r['sigma_period_d']:.1e} d, T0 = {r['t0_bjd_tdb']:.5f} BJD_TDB) with 0 baseline contaminants in the ~10.0-min eclipse core and strong chromatic depth (delta_zg = {r['delta_g_mag']:.2f} mag, N=13; delta_zr = {r['delta_r_mag']:.2f} mag, N=12). Isolated optical source in DESI Legacy Survey DR10 with 0 Gaia DR3 neighbors within 10 arcsec. Crossmatched as {vr_name} in van Roestel (2026, 10.5281/zenodo.15007293); not yet listed in AAVSO VSX or SIMBAD.",
        "```",
        "",
        "## Imágenes de respaldo que puedes adjuntar",
        "- Curva de luz y zoom del eclipse: [refined_2370288276231298432.png](../figures/candidates/refined_2370288276231298432.png)",
        "- Recorte óptico limpio (sin vecinos en $10''$): [03_eclipsers_optical_vetting.png](../figures/03_eclipsers_optical_vetting.png)",
    ]
    out_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out_path


def main() -> None:
    """Assemble the Color #1 v1.1 Zenodo release directory, README, metadata, and ZIP archive."""
    req_path = PROJECT_ROOT / "requirements.txt"
    if not req_path.exists():
        req_path = PROJECT_ROOT.parent / "requirements.txt"
    required_inputs = [
        PROC_DIR / "valley_gold_crossmatched.csv",
        PROC_DIR / "phase3_vetted_eclipsers.csv",
        PROC_DIR / "cutflow_phase1.json",
        PROC_DIR / "phase2_cutflow.json",
        PROC_DIR / "valley_boundaries.json",
        PROC_DIR / "phase2_positive_controls.csv",
        PROC_DIR / "audit_part_a.json",
        req_path,
    ]
    missing = [str(p) for p in required_inputs if not p.exists()]
    if missing:
        raise FileNotFoundError(f"Missing required Color #1 release inputs: {missing}")

    if REL_DIR.exists():
        shutil.rmtree(REL_DIR)
    (REL_DIR / "data").mkdir(parents=True, exist_ok=True)
    (REL_DIR / "figures").mkdir(parents=True, exist_ok=True)
    (REL_DIR / "code" / "src").mkdir(parents=True, exist_ok=True)
    (REL_DIR / "code" / "tests").mkdir(parents=True, exist_ok=True)

    df_gold = pd.read_csv(
        PROC_DIR / "valley_gold_crossmatched.csv",
        dtype={"source_id": str, "vsx_oid": str},
        keep_default_na=False,
        na_values=["", "null", "NULL", "nan", "NaN"],
    )
    if "vsx_oid" in df_gold.columns:
        df_gold["vsx_oid"] = df_gold["vsx_oid"].apply(
            lambda v: ""
            if pd.isna(v) or str(v).strip().lower() in ("", "nan", "none")
            else (str(v).strip()[:-2] if str(v).strip().endswith(".0") else str(v).strip())
        )
    df_vet = pd.read_csv(
        PROC_DIR / "phase3_vetted_eclipsers.csv",
        dtype={"source_id": str, "nearest_neighbor_id": str},
        keep_default_na=False,
        na_values=["", "null", "NULL", "nan", "NaN"],
    )
    with open(PROC_DIR / "cutflow_phase1.json", "r", encoding="utf-8") as f:
        cut1 = json.load(f)
    with open(PROC_DIR / "phase2_cutflow.json", "r", encoding="utf-8") as f:
        cut2 = json.load(f)

    # Ensure exact string/integer preservation on confirmed eclipsers
    for col in ["n_neighbors_10arcsec", "n_neighbors_4arcsec"]:
        if col in df_vet.columns:
            df_vet[col] = pd.array(df_vet[col], dtype="Int64")

    df_gold.to_csv(REL_DIR / "data" / "gold_valley_gaia_dr3_312.csv", index=False)
    df_vet.to_csv(REL_DIR / "data" / "confirmed_valley_eclipsers_6.csv", index=False)

    shutil.copy2(PROC_DIR / "valley_boundaries.json", REL_DIR / "data" / "valley_boundaries_50pc_100pc.json")
    shutil.copy2(PROC_DIR / "cutflow_phase1.json", REL_DIR / "data" / "cutflow_phase1.json")
    shutil.copy2(PROC_DIR / "phase2_cutflow.json", REL_DIR / "data" / "phase2_cutflow.json")
    shutil.copy2(PROC_DIR / "phase2_positive_controls.csv", REL_DIR / "data" / "phase2_positive_controls.csv")
    shutil.copy2(PROC_DIR / "audit_part_a.json", REL_DIR / "data" / "audit_v1.1_verification.json")
    if (REP_DIR / "audit_report.md").exists():
        audit_txt = (REP_DIR / "audit_report.md").read_text(encoding="utf-8")
        # Rewrite dev-repo links to match the portable ZIP layout (0 broken relative links).
        for old_lnk, new_lnk in [
            ("../src/", "code/src/"),
            ("../tests/", "code/tests/"),
            ("../zenodo_release/README.md", "README.md"),
            ("../data/processed/phase3_vetted_eclipsers.csv", "data/confirmed_valley_eclipsers_6.csv"),
        ]:
            audit_txt = audit_txt.replace(old_lnk, new_lnk)
        audit_txt = audit_txt.replace("[phase2_report.md](phase2_report.md)", "`phase2_report.md`")
        audit_txt = audit_txt.replace("[VSX_SUBMISSION_PIECE1.md](VSX_SUBMISSION_PIECE1.md)", "`VSX_SUBMISSION_PIECE1.md`")
        (REL_DIR / "AUDIT_v1.1.md").write_text(audit_txt, encoding="utf-8")

    for png in [
        FIG_DIR / "01_reference_cmd_valley.png",
        FIG_DIR / "02_valley_candidates_cmd.png",
        FIG_DIR / "03_eclipsers_optical_vetting.png",
        FIG_CAND_DIR / "control_1383821420340997248.png",
    ]:
        shutil.copy2(png, REL_DIR / "figures" / png.name)

    for png in sorted(FIG_CAND_DIR.glob("refined_*.png")):
        shutil.copy2(png, REL_DIR / "figures" / png.name)

    for pyf in sorted((PROJECT_ROOT / "src").glob("*.py")):
        shutil.copy2(pyf, REL_DIR / "code" / "src" / pyf.name)
    for pyf in sorted((PROJECT_ROOT / "tests").glob("*.py")):
        shutil.copy2(pyf, REL_DIR / "code" / "tests" / pyf.name)
    shutil.copy2(req_path, REL_DIR / "code" / "requirements.txt")

    (REL_DIR / "README.md").write_text(build_readme(df_gold, df_vet, cut1, cut2), encoding="utf-8")
    meta_path = REL_DIR / META_NAME
    meta_path.write_text(json.dumps(build_metadata(df_gold, df_vet), indent=2, ensure_ascii=False), encoding="utf-8")

    # Build SHA-256 manifest first, then pack all release files + manifest inside the ZIP archive.
    zip_path = REL_DIR / ZIP_NAME
    manifest_path = REL_DIR / MANIFEST_NAME
    files_to_pack = sorted(
        p for p in REL_DIR.rglob("*") if p.is_file() and p not in (zip_path, manifest_path)
    )
    manifest_lines = [
        f"{_sha256_file(p)}  {p.relative_to(REL_DIR).as_posix()}" for p in files_to_pack
    ]
    manifest_path.write_text("\n".join(manifest_lines) + "\n", encoding="utf-8")

    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for file_path in files_to_pack:
            zf.write(file_path, arcname=file_path.relative_to(REL_DIR).as_posix())
        zf.write(manifest_path, arcname=MANIFEST_NAME)

    guide_path = write_zenodo_guide(df_gold, df_vet)
    vsx_path = write_vsx_piece1(df_vet)

    print(f"Built Zenodo release folder at {REL_DIR}")
    print(f"Created ZIP archive {zip_path} ({zip_path.stat().st_size / (1024*1024):.2f} MB, {len(files_to_pack)} files)")
    print(f"Saved SHA-256 manifest to {manifest_path} ({len(manifest_lines)} entries)")
    print(f"Saved metadata to {meta_path}")
    print(f"Saved Zenodo upload guide to {guide_path}")
    print(f"Saved VSX Piece #1 sheet to {vsx_path}")


if __name__ == "__main__":
    main()
