"""Step 4 (Color #4): Assemble and SHA-256 audit the portable Zenodo v1.0 release package.

How to adapt this script:
- Update `ZIP_NAME`, `creators` (including ORCID), `keywords`, and `related_identifiers` for a new release.
- Never bundle raw bulk caches; keep only final CSVs, reports, figures, source code, and unit tests.

Builds README.md, zenodo_metadata_v1.0.json, MANIFEST_SHA256.txt, and
tw17_mdwarf_mir_excess_vetting_v1.0.zip inside c004_debris_disk_vetting/zenodo_release/.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import tempfile
import zipfile

C4_DIR = Path(__file__).resolve().parents[1]
PROC_DIR = C4_DIR / "data" / "processed"
FIG_DIR = C4_DIR / "figures"
REP_DIR = C4_DIR / "reports"
SRC_DIR = C4_DIR / "src"
TEST_DIR = C4_DIR / "tests"
REL_DIR = C4_DIR / "zenodo_release"

ZIP_NAME = "tw17_mdwarf_mir_excess_vetting_v1.1.zip"


def _sha256_file(path: Path) -> str:
    """Compute the streaming SHA-256 hex digest of a file."""
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _md5_file(path: Path) -> str:
    """Compute the streaming MD5 hex digest of a file (used to verify Zenodo bucket checksums)."""
    h = hashlib.md5()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _audit_packaged_text(path: Path) -> None:
    """Reject unescaped template braces or local absolute machine paths in release text files."""
    txt = path.read_text(encoding="utf-8")
    if "{{" in txt:
        raise ValueError(f"Unescaped double brace '{{{{' found in {path.name}")
    for forbidden in ("D:\\", "C:\\", "D:/Scripts", "C:/Users"):
        if forbidden in txt:
            raise ValueError(f"Local machine path '{forbidden}' found in {path.name}")


def main() -> None:
    """Generate README/metadata, run portability audits, write MANIFEST_SHA256.txt, and verify ZIP."""
    REL_DIR.mkdir(parents=True, exist_ok=True)
    p2 = json.loads((REP_DIR / "color4_phase2_summary.json").read_text(encoding="utf-8"))
    fc = p2["final_bucket_counts"]
    fp = p2["final_bucket_pcts"]
    gs = p2["gold_subtype_counts"]
    uc = p2["upper_sco_controls"]

    readme_text = f"""# Independent Multi-Survey Vetting Catalog of Theissen & West (2017) Extreme Mid-IR Excess M-Dwarf Candidates (v1.0)
# Auditoría Independiente del Catálogo de Excesos Infrarrojos Extremos en Enanas M de Theissen & West (2017) (v1.0)

**Author / Autor:** Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)  
**License / Licencia:** CC-BY 4.0  
**Related Work / Trabajo relacionado:** Independent multi-survey vetting companion to Theissen & West (2017, *AJ* 153, 165); fourth open-data catalog in the same series as Color #1 (`10.5281/zenodo.25327086`), Color #2 (`10.5281/zenodo.25382203`), and Color #3 (`10.5281/zenodo.25458152`).

---

## English Overview
This reproducible, unit-tested open-data catalog simplifies all **584** low-mass field star extreme mid-infrared (`W3`, 12 um) excess candidates from Theissen & West (2017) into **five clear vetting buckets** using **Gaia DR3**, **DESI Legacy Survey DR10-South + DR9-North Tractor** forced photometry, **CatWISE2020** proper motions, **direct `unWISE W3` (12 um) sub-pixel centroiding** (epoch 2010.4), **ZTF DR** optical light curves, and **10.5-year NEOWISE-R** light curves:

- `GOLD_CLEAN_WARM_IR_CANDIDATE`: **{fc['GOLD_CLEAN_WARM_IR_CANDIDATE']}** ({fp['GOLD_CLEAN_WARM_IR_CANDIDATE']:.1f}%) — `{gs.get('GOLD_QUIET_MS', 0)}` quiet MS, `{gs.get('GOLD_VARIABLE_OR_YOUNG_OR_BINARY', 0)}` variable/young/binary
- `FALSE_POSITIVE_GALAXY_OR_BLEND`: **{fc['FALSE_POSITIVE_GALAXY_OR_BLEND']}** ({fp['FALSE_POSITIVE_GALAXY_OR_BLEND']:.1f}%)
- `FALSE_POSITIVE_OFFSET_W3_UNSEEN_BG`: **{fc['FALSE_POSITIVE_OFFSET_W3_UNSEEN_BG']}** ({fp['FALSE_POSITIVE_OFFSET_W3_UNSEEN_BG']:.1f}%)
- `FALSE_POSITIVE_W3_VANISHES_OR_ARTIFACT`: **{fc['FALSE_POSITIVE_W3_VANISHES_OR_ARTIFACT']}** ({fp['FALSE_POSITIVE_W3_VANISHES_OR_ARTIFACT']:.1f}%)
- `NON_MDWARF_OR_OUTSIDE_COVERAGE`: **{fc['NON_MDWARF_OR_OUTSIDE_COVERAGE']}** ({fp['NON_MDWARF_OR_OUTSIDE_COVERAGE']:.1f}%)

Validated against **{uc['n_ls_covered']}** real faint M-dwarf disk hosts in Upper Sco (Luhman & Mamajek 2012): `{uc['n_w3_excess_survive']}/{uc['n_ls_covered']}` `W3` excess survival and max `unWISE W3` centroid offset `<= {uc['w3_max_offset_arcsec']}"` (`0` above `2.0"`).

## Resumen en Español
Este catálogo abierto y reproducible simplifica las **584 enanas rojas** con excesos extremos en infrarrojo medio de *Theissen & West (2017)* en **5 grupos claros**, separando las candidatas limpias de las galaxias y fuentes vecinas visibles e invisibles que contaminaban el haz de `6.5"` de WISE. Incluye las tablas CSV completas, 4 figuras, el informe en castellano (con abstract en inglés) y el código con pruebas unitarias.

---

## Archive Contents / Contenido del Archivo
- `reports/color4_final_report.md`: Bilingual-abstract scientific report (Spanish main text + English abstract).
- `reports/color4_phase2_summary.json`: Machine-readable Phase 2 summary.
- `data/color4_tw17_master.csv`: Master 584-row vetting table with Phase 1 + Phase 2 flags, `final_bucket`, `final_reason`, `gold_subtype`, LS Tractor photometry, `unWISE W3` centroid offsets, ZTF DR & NEOWISE-R variability metrics, and Gaia DR3 astrometry.
- `data/color4_controls_master.csv`: 15 Upper Sco faint M-dwarf disk positive controls.
- `figures/fig1..fig4`: Publication figures including the `[Optical LS | unWISE W3]` proof gallery.
- `src/` & `tests/`: Complete reproducible pipeline (`step1`..`step4`, `debris_vetting_math.py`, `upload_to_zenodo.py`) and unit tests (`tests/test_debris_vetting_math.py`).
"""
    readme_path = REL_DIR / "README.md"
    readme_path.write_text(readme_text, encoding="utf-8")

    description_html = (
        f"<p><strong>English:</strong> Reproducible, unit-tested open-data vetting catalog simplifying all "
        f"<strong>584</strong> extreme mid-infrared (<em>W3</em>, 12 &mu;m) excess M-dwarf candidates from "
        f"Theissen &amp; West (2017, <em>AJ</em> 153, 165) using Gaia DR3, DESI Legacy Survey DR10-South + "
        f"DR9-North Tractor forced photometry, CatWISE2020 proper motions, direct unWISE <em>W3</em> sub-pixel "
        f"centroiding (epoch 2010.4), ZTF DR optical light curves, and 10.5-year NEOWISE-R light curves. "
        f"<strong>Final 5-bucket classification:</strong> "
        f"{fc['GOLD_CLEAN_WARM_IR_CANDIDATE']} ({fp['GOLD_CLEAN_WARM_IR_CANDIDATE']:.1f}%) clean gold warm-IR candidates "
        f"({gs.get('GOLD_QUIET_MS', 0)} quiet MS; {gs.get('GOLD_VARIABLE_OR_YOUNG_OR_BINARY', 0)} variable/young/binary), "
        f"{fc['FALSE_POSITIVE_GALAXY_OR_BLEND']} ({fp['FALSE_POSITIVE_GALAXY_OR_BLEND']:.1f}%) optical/Tractor galaxy or neighbor blends, "
        f"{fc['FALSE_POSITIVE_OFFSET_W3_UNSEEN_BG']} ({fp['FALSE_POSITIVE_OFFSET_W3_UNSEEN_BG']:.1f}%) shifted unWISE <em>W3</em> centroids (unseen background contaminants), "
        f"{fc['FALSE_POSITIVE_W3_VANISHES_OR_ARTIFACT']} ({fp['FALSE_POSITIVE_W3_VANISHES_OR_ARTIFACT']:.1f}%) vanished <em>W3</em> or artifacts, and "
        f"{fc['NON_MDWARF_OR_OUTSIDE_COVERAGE']} ({fp['NON_MDWARF_OR_OUTSIDE_COVERAGE']:.1f}%) distant giants or outside Legacy Survey coverage. "
        f"Validated on {uc['n_ls_covered']} real Upper Sco M-dwarf disk hosts "
        f"({uc['n_w3_excess_survive']}/{uc['n_ls_covered']} <em>W3</em> excess survival; all centroids &le; {uc['w3_max_offset_arcsec']}&Prime;). "
        f"v1.1 adds <code>w3_quality_tier</code> (<strong>89</strong> Tier A: S/N &ge; 5 &amp; sep &le; 2&Prime;; <strong>95</strong> Tier B), "
        f"empirical off-center blank-control confusion rates (4.20% at S/N &ge; 2.5 vs. 0.22% at S/N &ge; 5.0), "
        f"synthetic Gaussian PSF injection scatter vs. S/N, and exact integer <code>ls_objid</code> formatting.</p>"
        f"<p><strong>Espa&ntilde;ol:</strong> Cat&aacute;logo abierto y reproducible que limpia y clasifica en 5 grupos "
        f"las <strong>584 enanas rojas</strong> con excesos infrarrojos extremos de <em>Theissen &amp; West (2017)</em> "
        f"combinando Gaia DR3, DESI Legacy Survey (DR10-South / DR9-North), CatWISE2020, centroides directos unWISE <em>W3</em>, "
        f"ZTF DR y 10.5 a&ntilde;os de NEOWISE-R. Cuarto cat&aacute;logo de la serie tras "
        f"10.5281/zenodo.25327086, 10.5281/zenodo.25382203 y 10.5281/zenodo.25458152.</p>"
    )

    metadata = {
        "metadata": {
            "title": "Independent Multi-Survey Vetting Catalog of Theissen & West (2017) Extreme Mid-IR Excess M-Dwarf Candidates (v1.1)",
            "upload_type": "dataset",
            "version": "1.1",
            "publication_date": "2026-12-26",
            "description": description_html,
            "creators": [{"name": "Bustabad Alonso, Luis", "orcid": "0009-0007-7015-0353"}],
            "access_right": "open",
            "license": "cc-by-4.0",
            "keywords": [
                "astronomy",
                "M dwarfs",
                "debris disks",
                "mid-infrared excess",
                "WISE",
                "unWISE",
                "Gaia DR3",
                "DESI Legacy Survey",
                "Tractor",
                "ZTF",
                "NEOWISE-R",
                "false positives",
                "open data",
                "reproducible catalog",
            ],
            "related_identifiers": [
                {"identifier": "10.3847/1538-3881/aa6343", "relation": "isSupplementTo", "scheme": "doi"},
                {"identifier": "10.5281/zenodo.25327086", "relation": "references", "scheme": "doi"},
                {"identifier": "10.5281/zenodo.25382203", "relation": "references", "scheme": "doi"},
                {"identifier": "10.5281/zenodo.25458152", "relation": "references", "scheme": "doi"},
            ],
        }
    }
    meta_path = REL_DIR / "zenodo_metadata_v1.1.json"
    meta_path.write_text(json.dumps(metadata, indent=2, ensure_ascii=False), encoding="utf-8")

    # Collect archive members (src_path -> arcname)
    members: list[tuple[Path, str]] = [
        (readme_path, "README.md"),
        (meta_path, "zenodo_metadata_v1.1.json"),
        (REP_DIR / "color4_final_report.md", "reports/color4_final_report.md"),
        (REP_DIR / "color4_phase2_summary.json", "reports/color4_phase2_summary.json"),
        (PROC_DIR / "color4_tw17_master.csv", "data/color4_tw17_master.csv"),
        (PROC_DIR / "color4_controls_master.csv", "data/color4_controls_master.csv"),
    ]
    for fig_p in sorted(FIG_DIR.glob("fig*.png")):
        members.append((fig_p, f"figures/{fig_p.name}"))
    for src_p in sorted(SRC_DIR.glob("*.py")):
        members.append((src_p, f"src/{src_p.name}"))
    for test_p in sorted(TEST_DIR.glob("*.py")):
        members.append((test_p, f"tests/{test_p.name}"))

    # Portability audit on packaged text/markdown/json/report files
    for src_p, arcname in members:
        if not src_p.exists():
            raise FileNotFoundError(f"Missing required archive file: {src_p}")
        if src_p.suffix.lower() in (".md", ".json"):
            _audit_packaged_text(src_p)
        elif src_p.suffix.lower() == ".py" and src_p.name != "step4_build_zenodo_release.py":
            txt = src_p.read_text(encoding="utf-8")
            for forbidden in ("D:\\", "C:\\", "D:/Scripts", "C:/Users"):
                if forbidden in txt:
                    raise ValueError(f"Local machine path '{forbidden}' found in {src_p.name}")

    # Write MANIFEST_SHA256.txt
    manifest_lines = []
    expected_sha: dict[str, str] = {}
    for src_p, arcname in members:
        digest = _sha256_file(src_p)
        expected_sha[arcname] = digest
        manifest_lines.append(f"{digest}  {arcname}")
    manifest_path = REL_DIR / "MANIFEST_SHA256.txt"
    manifest_path.write_text("\n".join(manifest_lines) + "\n", encoding="utf-8")

    # Build ZIP
    zip_path = REL_DIR / ZIP_NAME
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for src_p, arcname in members:
            zf.write(src_p, arcname=arcname)
        zf.write(manifest_path, arcname="MANIFEST_SHA256.txt")

    # Verify ZIP integrity by extracting to temp dir and checking every SHA-256
    with tempfile.TemporaryDirectory() as tmpd:
        with zipfile.ZipFile(zip_path, "r") as zf:
            bad = zf.testzip()
            if bad is not None:
                raise RuntimeError(f"ZIP integrity check failed on {bad}")
            zf.extractall(tmpd)
        tmp_root = Path(tmpd)
        for arcname, digest in expected_sha.items():
            actual = _sha256_file(tmp_root / arcname)
            if actual != digest:
                raise RuntimeError(f"SHA-256 mismatch for {arcname}: {actual} != {digest}")

    size_mb = zip_path.stat().st_size / (1024 * 1024)
    print(f"Built & SHA-256 verified {zip_path.name}: {size_mb:.2f} MB, {len(members)+1} files, md5={_md5_file(zip_path)}")


if __name__ == "__main__":
    main()
