"""Step 5: Assemble and audit the portable Zenodo v1.0 release package for Color #2.

Builds README.md, zenodo_metadata_v1.0.json, MANIFEST_SHA256.txt, and
gaia_100pc_wd_ir_excess_v1.0.zip inside color2_wd_ir/zenodo_release/, and
enforces automated portability, LaTeX, and SHA-256 integrity checks.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import shutil
import tempfile
import zipfile

C2_DIR = Path(__file__).resolve().parents[1]
PROC_DIR = C2_DIR / "data" / "processed"
FIG_DIR = C2_DIR / "figures"
CUTOUT_DIR = FIG_DIR / "cutouts"
REP_DIR = C2_DIR / "reports"
SRC_DIR = C2_DIR / "src"
TEST_DIR = C2_DIR / "tests"
REL_DIR = C2_DIR / "zenodo_release"

ZIP_NAME = "gaia_100pc_wd_ir_excess_v1.0.zip"

README_TEXT = """# 100 pc White Dwarf Infrared Excess Companion Catalog & Cool-Regime Census (v1.0)
# Catálogo Complementario de Desmezclado y Censo de Excesos Infrarrojos en Enanas Blancas a 100 pc (v1.0)

**Author / Autor:** Bustabad Alonso, Luis  
**License / Licencia:** CC-BY 4.0  
**Related Work / Trabajo relacionado:** Companion value-added deblending, proper-motion, and time-domain layer for Murillo-Ojeda et al. (2026, *A&A*, `arXiv:2602.10070`), plus cool-regime extension; part of the same open-data series as Color #1 (`10.5281/zenodo.25327086`).

---

## English Overview
This open-data release provides a unit-tested, reproducible value-added companion catalog and cool-white-dwarf discovery census across the **Gaia DR3 100 pc white dwarf population** (`N = 16,385` base WDs; `3,289` cool clean WDs with `BP - RP >= 0.86`; `304` high-`RUWE >= 1.4` WDs):

1. **Block 1 — Value-Added Deblending & Time-Domain Companion Layer (`data/block1_murillo2026_audit.csv`, `data/block1_ls_wise_variability.csv`):**
   Complements all 456 sources of Murillo-Ojeda et al. (2026) with forced optically deblended unWISE photometry from **DESI Legacy Survey DR10 (`ls_dr10.tractor`, `ls_dr10.wise`)**, **Gaia DR3 vs. CatWISE2020 proper-motion consistency**, **10.5-year NEOWISE-R (2014–2024)** light curves & astrometric centroid-drift tests, and **ZTF DR** optical time series for follow-up prioritization, incidence refinement, and empirical corroboration of the authors' caution on cool `non-DA` atmospheric models.
2. **Block 2 — Cool 100 pc White Dwarf Discovery Zone (`data/block2_cool_wd_candidates.csv`, `data/block2_cool_wd_rejected_contaminants.csv`, `data/block2_ultracool_beyond_locus.csv`, `data/block2_high_ruwe_candidates.csv`):**
   Explores the `3,289` cool clean 100 pc WDs (`BP - RP >= 0.86`) outside Murillo-Ojeda et al. (2026), quantifies an ~82% CatWISE-apparent false-positive rejection rate via Tractor + PM, presents **5 visually vetted surviving cool-WD IR excess candidates** (including 2 comoving WD+M/L binaries and 2 isolated single-track excesses), documents 1 bright-star PSF-wing rejection, and exposes **WD J102203.66+824310.00** (`Gaia DR3 1146403741412820864`) as a moving-WD chance alignment via NEOWISE centroid drift.

## Resumen en Español
Este paquete de datos abiertos ofrece un catálogo complementario reproducible y probado unitariamente sobre las **16.385 enanas blancas a 100 pc de Gaia DR3**, combinando desmezclado óptico `LS-DR10 Tractor`, consistencia de movimiento propio `Gaia vs. CatWISE2020`, curvas de luz y deriva astrométrica de centroide en **10,5 años de NEOWISE-R (2014–2024)** y variabilidad óptica en **ZTF DR**. Añade una capa ortogonal de priorización y validación sobre las 456 fuentes de Murillo-Ojeda et al. (2026) (Bloque 1) y realiza el primer censo desmezclado del territorio frío (`BP - RP >= 0.86`, 3.289 estrellas, Bloque 2A) más binarias astrométricas de alto `RUWE` (Bloque 2B).

---

## Archive Contents & Column Dictionary / Contenido y Diccionario de Columnas

- `reports/color2_final_report.md`: Complete bilingual-abstract scientific report with full cut-flows and interpretation.
- `reports/color2_phase1_report.md`, `reports/color2_phase1_summary.json`, `reports/color2_phase2_summary.json`: Machine-readable pipeline summaries.
- `data/empirical_ir_locus.csv`: Binned empirical photospheric cooling loci (`ls_gw1`, `ls_gw2`, `ls_w1w2`, `cw_gw1`, `cw_gw2`, `cw_w1w2`) with `median`, `sigma_mad`, `sigma_intrinsic`, and `upper_sigma` (84th-percentile tail).
- `data/block1_murillo2026_audit.csv`: All 456 Murillo-Ojeda+26 sources with `audit_class`, `sigma_*_ls`, `fracflux_w1/w2`, `pm_verdict`, and 6-arcsec LS-DR10 neighbor counts (`n_opt_neighbors_6arcsec`, `nearest_neighbor_arcsec`).
- `data/block2_cool_wd_candidates.csv`: Automated Tier 1 & Tier 3 cool-WD IR excess candidates (`sigma_gw1_ls_upper`, `sigma_gw2_ls_upper`, `fracflux_w1/w2`, `pm_verdict`, neighbor audit).
- `data/block2_cool_wd_rejected_contaminants.csv`: Apparent CatWISE `>=4 sigma` cool excesses rejected by Tractor deblending or proper-motion consistency.
- `data/block2_ultracool_beyond_locus.csv`: 162 ultracool WDs with `BP - RP > 1.50` preserved without empirical extrapolation.
- `data/block2_high_ruwe_candidates.csv`: Block 2B high-`RUWE >= 1.4` clean-`C*` audit output.
- `data/phase2_vetting_master.csv`: Master Phase 2 table (`138` stars: 5 positive controls + 29 Block 2A + 108 Block 1 confirmed) with full `ls_dr10.wise`, 10.5-year `NEOWISE-R` (`neo_chi2_red_w1`, `neo_stetson_j`, `neo_slope_w1_mag_yr`, `neo_f_comoving`, `neo_late_lag_arcsec`, `neo_ir_variable`), `ZTF DR` (`ztf_chi2_red_g/r`, `ztf_best_period_d`, `ztf_opt_variable`), verified `lit_name`/`lit_class`, and `final_vetting_status`.
- `data/block1_ls_wise_variability.csv`: 17-epoch unWISE (`ls_dr10.wise`) variability summary across all 328 LS-DR10 Block 1/2/control targets.
- `figures/fig1..fig4`: Publication figures; `figures/cutouts/`: Annotated `[Optical LS-DR10 | Infrared unWISE NEO7]` verification stamps.
- `src/` & `tests/`: Complete reproducible pipeline scripts (`step1`..`step5`) and unit tests (`tests/test_wd_ir_math.py`).

## Reproduction / Reproducción
```bash
pytest -v tests/test_wd_ir_math.py
python src/step1_fetch_catalogs.py
python src/step2_calibrate_and_select.py
python src/step3_variability_and_vetting.py
python src/step4_report_and_figures.py
```
"""


def _sha256_file(path: Path) -> str:
    """Compute the streaming SHA-256 hex digest of a file."""
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _md5_file(path: Path) -> str:
    """Compute the streaming MD5 hex digest of a file for Zenodo bucket verification."""
    h = hashlib.md5()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _select_curated_cutouts() -> list[Path]:
    """Select controls, Tier-1 cool WDs, chance-alignment proof, and showcase blends for release."""
    selected: list[Path] = []
    # 1. All 5 controls + all 6 Block 2A Tier 1 + chance alignment 1146403741412820864
    must_sids = [
        2660358032257156736,
        291057843317534464,
        3251748915515143296,
        325899163483416704,
        3796414192429498880,
        3834915417437497088,
        4357309158618673024,
        655245124121246720,
        3275979398716956160,
        4860937715238641792,
        2603586742221130496,
        1146403741412820864,
        3938156295111047680,
        2307289214897332480,
        2595728287804350720,
        4913589203924379776,
    ]
    all_pngs = sorted(CUTOUT_DIR.glob("*.png"))
    for p in all_pngs:
        if any(f"_{sid}.png" in p.name for sid in must_sids):
            selected.append(p)

    # Top 6 Block 1 showcase blends/static
    blend_pngs = [p for p in all_pngs if p.name.startswith(("B1_STATIC_", "B1_BLEND_")) and p not in selected]
    selected.extend(blend_pngs[:6])
    return sorted(set(selected))


def _audit_packaged_text(path: Path) -> None:
    """Reject unescaped template braces or absolute local machine paths in packaged text files."""
    txt = path.read_text(encoding="utf-8")
    if "{{" in txt:
        raise ValueError(f"Unescaped double brace '{{{{' found in {path.name}")
    for forbidden in ("D:\\", "C:\\", "D:/Scripts", "C:/Users"):
        if forbidden in txt:
            raise ValueError(f"Local machine path '{forbidden}' found in {path.name}")


def main() -> None:
    """Build README, Zenodo metadata JSON, SHA-256 manifest, and verified release ZIP."""
    REL_DIR.mkdir(parents=True, exist_ok=True)
    p1_sum = json.loads((REP_DIR / "color2_phase1_summary.json").read_text(encoding="utf-8"))
    p2_sum = json.loads((REP_DIR / "color2_phase2_summary.json").read_text(encoding="utf-8"))

    readme_path = REL_DIR / "README.md"
    readme_path.write_text(README_TEXT, encoding="utf-8")

    desc_html = (
        f"<p><strong>100 pc White Dwarf Infrared Excess Companion Catalog &amp; Cool-Regime Census (v1.0)</strong></p>"
        f"<p>Reproducible, unit-tested open-data companion catalog providing a value-added Tractor deblending, "
        f"proper-motion, and 10.5-year time-domain layer for all 456 infrared-excess 100 pc white dwarfs from "
        f"Murillo-Ojeda et al. (2026, arXiv:2602.10070), while extending the census into the cool white dwarf "
        f"regime (BP-RP &gt;= 0.86, N = {p1_sum['stratum_counts']['cool_clean']} stars) and high-RUWE regime "
        f"(N = {p1_sum['stratum_counts']['high_ruwe_clean_cstar']} stars) out of {p1_sum['total_100pc_wds']} "
        f"Gaia DR3 white dwarfs within 100 pc.</p>"
        f"<p>Combines optically deblended unWISE forced photometry from DESI Legacy Survey DR10 (ls_dr10.tractor &amp; ls_dr10.wise), "
        f"Gaia DR3 vs. CatWISE2020 proper-motion consistency, 10.5-year NEOWISE-R (2014–2024) light curves and "
        f"astrometric centroid-drift tests, and ZTF DR optical variability.</p>"
        f"<p><em>Español:</em> Catálogo abierto, reproducible y complementario de excesos infrarrojos en enanas blancas "
        f"a 100 pc combinando desmezclado Tractor de LS-DR10, movimiento propio Gaia vs. CatWISE2020, 10,5 años de "
        f"NEOWISE-R (2014–2024) y ZTF DR. Añade capas de priorización y validación sobre las 456 fuentes de "
        f"Murillo-Ojeda et al. (2026) y explora las 3.289 enanas blancas frías complementarias (BP-RP &gt;= 0.86).</p>"
    )

    meta = {
        "metadata": {
            "title": "100 pc White Dwarf Infrared Excess Companion Catalog & Cool-Regime Census (Gaia DR3 + LS-DR10 + CatWISE2020 + NEOWISE-R + ZTF)",
            "upload_type": "dataset",
            "publication_date": "2026-12-18",
            "access_right": "open",
            "prereserve_doi": True,
            "description": desc_html,
            "creators": [{"name": "Bustabad Alonso, Luis"}],
            "license": "cc-by-4.0",
            "language": "spa",
            "version": "1.0.0",
            "keywords": [
                "astronomy",
                "white dwarfs",
                "infrared excess",
                "debris disks",
                "Gaia DR3",
                "WISE",
                "NEOWISE",
                "Legacy Survey DR10",
                "ZTF",
            ],
            "related_identifiers": [
                {
                    "identifier": "arXiv:2602.10070",
                    "relation": "references",
                    "resource_type": "publication-article",
                },
                {
                    "identifier": "10.5281/zenodo.25327086",
                    "relation": "references",
                    "resource_type": "dataset",
                },
            ],
        }
    }
    meta_path = REL_DIR / "zenodo_metadata_v1.0.json"
    meta_path.write_text(json.dumps(meta, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    # Stage portable directory inside a temporary folder, generate MANIFEST_SHA256, audit, and zip
    stage_entries: list[tuple[Path, str]] = [
        (readme_path, "README.md"),
        (REP_DIR / "color2_final_report.md", "reports/color2_final_report.md"),
        (REP_DIR / "color2_phase1_report.md", "reports/color2_phase1_report.md"),
        (REP_DIR / "color2_phase1_summary.json", "reports/color2_phase1_summary.json"),
        (REP_DIR / "color2_phase2_summary.json", "reports/color2_phase2_summary.json"),
        (PROC_DIR / "empirical_ir_locus.csv", "data/empirical_ir_locus.csv"),
        (PROC_DIR / "block1_murillo2026_audit.csv", "data/block1_murillo2026_audit.csv"),
        (PROC_DIR / "block2_cool_wd_candidates.csv", "data/block2_cool_wd_candidates.csv"),
        (PROC_DIR / "block2_cool_wd_rejected_contaminants.csv", "data/block2_cool_wd_rejected_contaminants.csv"),
        (PROC_DIR / "block2_ultracool_beyond_locus.csv", "data/block2_ultracool_beyond_locus.csv"),
        (PROC_DIR / "block2_high_ruwe_candidates.csv", "data/block2_high_ruwe_candidates.csv"),
        (PROC_DIR / "phase2_vetting_master.csv", "data/phase2_vetting_master.csv"),
        (PROC_DIR / "block1_ls_wise_variability.csv", "data/block1_ls_wise_variability.csv"),
        (FIG_DIR / "fig1_empirical_cooling_locus_and_candidates.png", "figures/fig1_empirical_cooling_locus_and_candidates.png"),
        (FIG_DIR / "fig2_block1_murillo2026_deblending_audit.png", "figures/fig2_block1_murillo2026_deblending_audit.png"),
        (FIG_DIR / "fig3_neowise_10yr_variability_showcase.png", "figures/fig3_neowise_10yr_variability_showcase.png"),
        (FIG_DIR / "fig4_centroid_drift_chance_alignment.png", "figures/fig4_centroid_drift_chance_alignment.png"),
        (SRC_DIR / "__init__.py", "src/__init__.py"),
        (SRC_DIR / "wd_ir_math.py", "src/wd_ir_math.py"),
        (SRC_DIR / "step1_fetch_catalogs.py", "src/step1_fetch_catalogs.py"),
        (SRC_DIR / "step2_calibrate_and_select.py", "src/step2_calibrate_and_select.py"),
        (SRC_DIR / "step3_variability_and_vetting.py", "src/step3_variability_and_vetting.py"),
        (SRC_DIR / "step4_report_and_figures.py", "src/step4_report_and_figures.py"),
        (SRC_DIR / "step5_build_zenodo_release.py", "src/step5_build_zenodo_release.py"),
        (TEST_DIR / "test_wd_ir_math.py", "tests/test_wd_ir_math.py"),
    ]
    for cp in _select_curated_cutouts():
        stage_entries.append((cp, f"figures/cutouts/{cp.name}"))

    # Audit metadata JSON & all packaged markdown/json text files
    _audit_packaged_text(meta_path)
    for src_p, arc_rel in stage_entries:
        if not src_p.exists():
            raise FileNotFoundError(f"Missing release input: {src_p}")
        if arc_rel.endswith((".md", ".json")):
            _audit_packaged_text(src_p)

    manifest_lines = []
    for src_p, arc_rel in sorted(stage_entries, key=lambda x: x[1]):
        manifest_lines.append(f"{_sha256_file(src_p)}  {arc_rel}")
    manifest_path = REL_DIR / "MANIFEST_SHA256.txt"
    manifest_path.write_text("\n".join(manifest_lines) + "\n", encoding="utf-8")

    zip_path = REL_DIR / ZIP_NAME
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for src_p, arc_rel in stage_entries:
            zf.write(src_p, arc_rel)
        zf.write(manifest_path, "MANIFEST_SHA256.txt")

    # Roundtrip ZIP extraction + SHA-256 verification
    with tempfile.TemporaryDirectory() as tmpd:
        tmp_root = Path(tmpd)
        with zipfile.ZipFile(zip_path, "r") as zf:
            zf.extractall(tmp_root)
            names = zf.namelist()
        parsed_manifest = (tmp_root / "MANIFEST_SHA256.txt").read_text(encoding="utf-8").strip().splitlines()
        for line in parsed_manifest:
            expected_sha, rel = line.split("  ", 1)
            actual_sha = _sha256_file(tmp_root / rel)
            if actual_sha != expected_sha:
                raise AssertionError(f"SHA256 mismatch in extracted ZIP for {rel}: {actual_sha} != {expected_sha}")

    size_mb = zip_path.stat().st_size / (1024.0 * 1024.0)
    md5_zip = _md5_file(zip_path)
    print(f"Release audit PASS!")
    print(f"  ZIP:     {zip_path}")
    print(f"  Entries: {len(names)} ({len(parsed_manifest)} manifest-verified)")
    print(f"  Size:    {zip_path.stat().st_size:,} bytes ({size_mb:.2f} MB)")
    print(f"  MD5:     {md5_zip}")
    print(f"  Meta:    {meta_path} (valid JSON, zero '{{{{', zero local paths)")


if __name__ == "__main__":
    main()
