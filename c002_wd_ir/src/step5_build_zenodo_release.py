"""Step 5: Assemble and audit the portable Zenodo v1.0 release package for Color #2.

Builds README.md, zenodo_metadata_v1.0.json, MANIFEST_SHA256.txt, and
gaia_100pc_wd_ir_excess_v1.0.zip inside c002_wd_ir/zenodo_release/, and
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

ZIP_NAME = "gaia_100pc_wd_ir_excess_v1.1.zip"

README_TEXT = """# 100 pc White Dwarf Infrared Excess Companion Catalog & Cool-Regime Census (v1.1)
# Catálogo Complementario de Desmezclado y Censo de Excesos Infrarrojos en Enanas Blancas a 100 pc (v1.1)

**Author / Autor:** Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)  
**License / Licencia:** CC-BY 4.0  
**Related Work / Trabajo relacionado:** Companion value-added deblending, proper-motion, and time-domain layer for Murillo-Ojeda et al. (2026, *A&A*, `arXiv:2602.10070`), plus cool-regime extension; part of the same open-data series as Color #1 (`10.5281/zenodo.25327086`).

---

## English Overview (v1.1)
Version `v1.1` completes the full 18-slice **ESA Gaia DR3 100 pc white dwarf parent census (`N = 22,932` unique WDs; `in_v1_0_16385` provenance flag preserved)** with full query provenance (`data/c002_query_provenance.json`), bundles the full master catalog (`data/master_100pc_wds.csv`), preserves all 64-bit IDs (`source_id`, `ls_id`, `brickid`, `objid`, `ref_id`) as exact integer strings, and frames excess incidence fractions explicitly as footprint- and selection-conditioned scenarios inside the LS-DR10 Tractor coverage.

1. **Block 1 — Value-Added Deblending & Time-Domain Companion Layer (`data/block1_murillo2026_audit.csv`, `data/block1_ls_wise_variability.csv`):**
   Complements all 456 sources of Murillo-Ojeda et al. (2026) with forced optically deblended unWISE photometry from **DESI Legacy Survey DR10 (`ls_dr10.tractor`, `ls_dr10.wise`)**, **Gaia DR3 vs. CatWISE2020 proper-motion consistency**, **10.5-year NEOWISE-R (2014–2024)** light curves & astrometric centroid-drift tests, and **ZTF DR** optical time series.
2. **Block 2 — Cool 100 pc White Dwarf Discovery Zone (`data/block2_cool_wd_candidates.csv`, `data/block2_cool_wd_rejected_contaminants.csv`, `data/block2_ultracool_beyond_locus.csv`, `data/block2_high_ruwe_candidates.csv`):**
   Explores the cool clean 100 pc WDs (`BP - RP >= 0.86`) outside Murillo-Ojeda et al. (2026) and high-`RUWE >= 1.4` astrometric binaries, exposing **WD J102203.66+824310.00** (`Gaia DR3 1146403741412820864`) as a moving-WD chance alignment via NEOWISE centroid drift.

## Resumen en Español (v1.1)
La versión `v1.1` completa el censo íntegro de las **22.932 enanas blancas a 100 pc en Gaia DR3** (18/18 franjas ESA TAP, con trazabilidad completa en `data/c002_query_provenance.json`, tabla maestra completa `data/master_100pc_wds.csv` y bandera `in_v1_0_16385`), preserva todos los identificadores de 64 bits como enteros exactos, y expresa las fracciones de exceso infrarrojo explícitamente como escenarios condicionados a la huella de `LS-DR10 Tractor` y a la selección fotométrica.

---

## Archive Contents / Contenido
- `reports/color2_final_report.md`, `reports/color2_phase1_report.md`, `reports/color2_phase1_summary.json`, `reports/color2_phase2_summary.json`
- `data/master_100pc_wds.csv` (full 22,932-WD 100 pc census + M26/controls)
- `data/c002_query_provenance.json` (18-slice ESA Gaia DR3 ADQL provenance & SHA-256)
- `data/empirical_ir_locus.csv`, `data/block1_murillo2026_audit.csv`, `data/block2_cool_wd_candidates.csv`, `data/block2_cool_wd_rejected_contaminants.csv`, `data/block2_ultracool_beyond_locus.csv`, `data/block2_high_ruwe_candidates.csv`, `data/phase2_vetting_master.csv`, `data/block1_ls_wise_variability.csv`
- `figures/fig1..fig4` & `figures/cutouts/`
- `src/` & `tests/`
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
        f"<p><strong>100 pc White Dwarf Infrared Excess Companion Catalog &amp; Cool-Regime Census (v1.1)</strong></p>"
        f"<p>Version v1.1 completes the full 18-slice ESA Gaia DR3 100 pc white dwarf parent census "
        f"(N = {p1_sum['total_100pc_wds']:,} unique WDs; cool clean BP-RP &gt;= 0.86: "
        f"{p1_sum['stratum_counts']['cool_clean']:,}; high-RUWE &gt;= 1.4: "
        f"{p1_sum['stratum_counts']['high_ruwe_clean_cstar']:,}) with full query provenance "
        f"(c002_query_provenance.json), bundled master_100pc_wds.csv, in_v1_0_16385 flag, exact 64-bit integer IDs, "
        f"and footprint-/selection-conditioned excess incidence scenarios.</p>"
        f"<p>Provides a value-added Tractor deblending (LS-DR10), CatWISE2020 proper-motion consistency, "
        f"10.5-year NEOWISE-R (2014–2024) centroid-drift/variability, and ZTF DR layer for all 456 "
        f"infrared-excess 100 pc white dwarfs from Murillo-Ojeda et al. (2026, arXiv:2602.10070).</p>"
        f"<p><em>Español (v1.1):</em> Completa el censo íntegro de {p1_sum['total_100pc_wds']:,} enanas blancas a 100 pc "
        f"en Gaia DR3 (18/18 franjas ESA TAP), incluye master_100pc_wds.csv y trazabilidad ADQL completa, "
        f"y expresa las incidencias de exceso infrarrojo como escenarios condicionados a la huella LS-DR10.</p>"
    )

    meta = {
        "metadata": {
            "title": "100 pc White Dwarf Infrared Excess Companion Catalog & Cool-Regime Census (Gaia DR3 + LS-DR10 + CatWISE2020 + NEOWISE-R + ZTF, v1.1)",
            "upload_type": "dataset",
            "publication_date": "2026-12-26",
            "access_right": "open",
            "prereserve_doi": True,
            "description": desc_html,
            "creators": [{"name": "Bustabad Alonso, Luis", "orcid": "0009-0007-7015-0353"}],
            "license": "cc-by-4.0",
            "language": "spa",
            "version": "1.1.0",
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
    meta_path = REL_DIR / "zenodo_metadata_v1.1.json"
    meta_path.write_text(json.dumps(meta, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    # Stage portable directory inside a temporary folder, generate MANIFEST_SHA256, audit, and zip
    stage_entries: list[tuple[Path, str]] = [
        (readme_path, "README.md"),
        (REP_DIR / "color2_final_report.md", "reports/color2_final_report.md"),
        (REP_DIR / "color2_phase1_report.md", "reports/color2_phase1_report.md"),
        (REP_DIR / "color2_phase1_summary.json", "reports/color2_phase1_summary.json"),
        (REP_DIR / "color2_phase2_summary.json", "reports/color2_phase2_summary.json"),
        (PROC_DIR / "master_100pc_wds.csv", "data/master_100pc_wds.csv"),
        (PROC_DIR / "c002_query_provenance.json", "data/c002_query_provenance.json"),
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
