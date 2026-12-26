"""Step 4 (Color #3): Assemble and SHA-256 audit the portable Zenodo v1.0 release package.

How to adapt this script:
- Update `ZIP_NAME`, `creators` (including ORCID), `keywords`, and `related_identifiers` for a new release.
- Never publish or upload raw large caches; include only final CSVs, reports, figures, source code, and tests.

Builds README.md, zenodo_metadata_v1.0.json, MANIFEST_SHA256.txt, and
gaia_dr3_200pc_eb_ztf_vetting_v1.0.zip inside c003_gaia_eb_vetting/zenodo_release/.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import tempfile
import zipfile

C3_DIR = Path(__file__).resolve().parents[1]
RAW_DIR = C3_DIR / "data" / "raw"
PROC_DIR = C3_DIR / "data" / "processed"
FIG_DIR = C3_DIR / "figures"
REP_DIR = C3_DIR / "reports"
SRC_DIR = C3_DIR / "src"
TEST_DIR = C3_DIR / "tests"
REL_DIR = C3_DIR / "zenodo_release"

ZIP_NAME = "gaia_dr3_200pc_eb_ztf_vetting_v1.1.zip"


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
    """Generate README/metadata, audit inputs, write MANIFEST_SHA256.txt, and verify the final ZIP."""
    REL_DIR.mkdir(parents=True, exist_ok=True)
    p2 = json.loads((REP_DIR / "color3_phase2_summary.json").read_text(encoding="utf-8"))
    vc = p2["vetting_class_counts"]
    pc = p2["positive_control_benchmark"]

    readme_text = f"""# Independent ZTF DR Vetting & Period-Cleaning Catalog of Nearby (d <= 200 pc) Gaia DR3 Eclipsing Binary Candidates (v1.1)
# Limpieza y Clasificación Independiente con ZTF DR de las 456 Candidatas a Binarias Eclipsantes Cercanas de Gaia DR3 (v1.1)

**Author / Autor:** Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)  
**License / Licencia:** CC-BY 4.0  
**Related Work / Trabajo relacionado:** Independent ZTF DR vetting companion to Mowlavi et al. (2023, *A&A* 674, A16) and Holl et al. (2023, *A&A* 674, A25); third open-data catalog in the same series as Color #1 (`10.5281/zenodo.25327086`) and Color #2 (`10.5281/zenodo.25382203`).

---

## English Overview
This reproducible, unit-tested open-data catalog simplifies all **456 nearby (`d <= 200 pc`, `parallax/err >= 10`, `dec > -28 deg`, `G >= 13.0`) Gaia DR3 `vari_eclipsing_binary` candidates** into **five clear vetting labels** using unclipped **ZTF DR** light curves (`catflags == 0`, epoch-propagated matching `<= 2.0"`, mid-exposure `BJD_TDB`), Gaia close-neighbor counts (`< 6"`), Holl et al. (2023) scan-angle indicators, and cross-matches against **AAVSO VSX** and **Chen et al. (2020) ZTF**:

- `CONFIRMED_EB_EXACT_PERIOD`: **{vc.get('CONFIRMED_EB_EXACT_PERIOD', 0)}**
- `CONFIRMED_EB_PERIOD_CORRECTED`: **{vc.get('CONFIRMED_EB_PERIOD_CORRECTED', 0)}**
- `VARIABLE_NON_EB_OR_AMBIGUOUS`: **{vc.get('VARIABLE_NON_EB_OR_AMBIGUOUS', 0)}**
- `FALSE_POSITIVE_FLAT_OR_BLENDED`: **{vc.get('FALSE_POSITIVE_FLAT_OR_BLENDED', 0)}**
- `INSUFFICIENT_ZTF_DATA`: **{vc.get('INSUFFICIENT_ZTF_DATA', 0)}**

Validated against independent non-Gaia VSX entries (`{pc['ind_vsx_agree_exact_or_2x05']}/{pc['ind_vsx_confirmed_eb']}` period agreement exact or `2x/0.5x`) and Chen et al. (2020) ZTF (`{pc['chen20_agree_exact']}/{pc['chen20_confirmed_eb']}` exact).

## Resumen en Español
Este catálogo abierto y reproducible simplifica las **456 candidatas a binarias eclipsantes de Gaia DR3 más cercanas (`d <= 200 pc`) visibles desde ZTF** en **5 etiquetas limpias**, tras comprobar que la mayoría de entradas en VSX eran copias automáticas sin verificar. Incluye todas las tablas CSV, 4 figuras, el informe completo y el código con pruebas unitarias.

---

## Archive Contents / Contenido del Archivo
- `reports/color3_final_report.md`: Bilingual-abstract scientific report (Spanish main text + English abstract).
- `reports/color3_phase1_summary.json`, `reports/color3_phase2_summary.json`: Machine-readable summaries.
- `data/color3_eb_vetting_master.csv`: Master 456-row vetting table with `vetting_class`, `vetting_reason`, `gaia_period_d`, `final_period_d`, `period_rel`, `possible_equal_minima_2x_alias`, `gaia_r2`, `final_r2`, `ztf_n_zr/zg`, `prim_chi2_red`, close-neighbor counts, Holl+23 flags, and VSX/Chen20 cross-matches.
- `data/gaia_neighbors_6arcsec.csv`: Close Gaia DR3 neighbor counts (`<2"`, `<3"`, `<6"`) and magnitudes.
- `data/vsx_xmatch.csv`, `data/chen2020_ztf_xmatch.csv`: Independent AAVSO VSX and Chen+2020 ZTF cross-match tables.
- `figures/fig1..fig4`: Publication figures.
- `src/` & `tests/`: Complete reproducible pipeline (`step1`..`step4`, `eb_vetting_math.py`, `upload_to_zenodo.py`) and unit tests (`tests/test_eb_vetting_math.py`).

## Reproduction / Reproducción
```bash
pytest -v tests/test_eb_vetting_math.py
python src/step1_fetch_catalogs.py
python src/step2_ztf_vetting.py
python src/step3_report_and_figures.py
```
"""
    readme_path = REL_DIR / "README.md"
    readme_path.write_text(readme_text, encoding="utf-8")

    desc_html = (
        f"<p><strong>Independent ZTF DR Vetting &amp; Period-Cleaning Catalog of Nearby (d &lt;= 200 pc) Gaia DR3 Eclipsing Binary Candidates (v1.1)</strong></p>"
        f"<p>Reproducible, unit-tested open-data catalog that simplifies all <strong>456</strong> nearby (d &lt;= 200 pc, "
        f"parallax/err &gt;= 10, dec &gt; -28 deg, G &gt;= 13.0) Gaia DR3 <code>vari_eclipsing_binary</code> candidates "
        f"(Mowlavi et al. 2023) into five clear ZTF DR vetting labels: "
        f"<strong>{vc.get('CONFIRMED_EB_EXACT_PERIOD', 0)}</strong> confirmed exact-period EBs, "
        f"<strong>{vc.get('CONFIRMED_EB_PERIOD_CORRECTED', 0)}</strong> confirmed period-corrected EBs, "
        f"<strong>{vc.get('VARIABLE_NON_EB_OR_AMBIGUOUS', 0)}</strong> non-EB/ambiguous variables, "
        f"<strong>{vc.get('FALSE_POSITIVE_FLAT_OR_BLENDED', 0)}</strong> flat/blended false positives, and "
        f"<strong>{vc.get('INSUFFICIENT_ZTF_DATA', 0)}</strong> with &lt;30 clean ZTF epochs.</p>"
        f"<p>v1.1 adds a symmetric odd/even guard on BLIND 2x P_Gaia doubling (restoring 4463909564008041472 to 0.412449 d), "
        f"separates ZTF periodicity from localized eclipse morphology (ztf_morphology_class, has_distinct_ztf_eclipse_dip), "
        f"and adds cross-band sec_r2_at_p/2p/05p audit columns.</p>"
        f"<p>Validated against independent AAVSO VSX controls ({pc['ind_vsx_agree_exact_or_2x05']}/{pc['ind_vsx_confirmed_eb']} "
        f"period agreement exact or 2x/0.5x) and Chen et al. (2020) ZTF ({pc['chen20_agree_exact']}/{pc['chen20_confirmed_eb']} exact; note Chen+2020 also uses ZTF).</p>"
        f"<p><em>Español:</em> Catálogo abierto y reproducible que limpia, verifica con curvas reales de ZTF DR "
        f"y simplifica en 5 etiquetas claras las 456 candidatas a binarias eclipsantes de Gaia DR3 más cercanas "
        f"(d &lt;= 200 pc), separando confirmadas, períodos corregidos y falsas alarmas por mezclado o ángulo de escaneo.</p>"
    )

    meta = {
        "metadata": {
            "title": "Independent ZTF DR Vetting & Period-Cleaning Catalog of Nearby (d <= 200 pc) Gaia DR3 Eclipsing Binary Candidates (v1.1)",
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
                "eclipsing binaries",
                "Gaia DR3",
                "ZTF",
                "variability vetting",
                "period cleaning",
                "AAVSO VSX",
                "open data",
            ],
            "related_identifiers": [
                {
                    "identifier": "10.1051/0004-6361/202245330",
                    "relation": "references",
                    "resource_type": "publication-article",
                },
                {
                    "identifier": "10.1051/0004-6361/202245353",
                    "relation": "references",
                    "resource_type": "publication-article",
                },
                {
                    "identifier": "10.5281/zenodo.25327086",
                    "relation": "references",
                    "resource_type": "dataset",
                },
                {
                    "identifier": "10.5281/zenodo.25382203",
                    "relation": "references",
                    "resource_type": "dataset",
                },
            ],
        }
    }
    meta_path = REL_DIR / "zenodo_metadata_v1.1.json"
    meta_path.write_text(json.dumps(meta, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    stage_entries: list[tuple[Path, str]] = [
        (readme_path, "README.md"),
        (REP_DIR / "color3_final_report.md", "reports/color3_final_report.md"),
        (REP_DIR / "color3_phase1_summary.json", "reports/color3_phase1_summary.json"),
        (REP_DIR / "color3_phase2_summary.json", "reports/color3_phase2_summary.json"),
        (PROC_DIR / "color3_eb_vetting_master.csv", "data/color3_eb_vetting_master.csv"),
        (RAW_DIR / "gaia_neighbors_6arcsec.csv", "data/gaia_neighbors_6arcsec.csv"),
        (RAW_DIR / "vsx_xmatch.csv", "data/vsx_xmatch.csv"),
        (RAW_DIR / "chen2020_ztf_xmatch.csv", "data/chen2020_ztf_xmatch.csv"),
        (FIG_DIR / "fig1_vetting_overview_and_ranking.png", "figures/fig1_vetting_overview_and_ranking.png"),
        (FIG_DIR / "fig2_period_corrections_showcase.png", "figures/fig2_period_corrections_showcase.png"),
        (FIG_DIR / "fig3_false_positives_and_scan_angle.png", "figures/fig3_false_positives_and_scan_angle.png"),
        (FIG_DIR / "fig4_vsx_benchmark_and_hr_diagram.png", "figures/fig4_vsx_benchmark_and_hr_diagram.png"),
        (SRC_DIR / "__init__.py", "src/__init__.py"),
        (SRC_DIR / "eb_vetting_math.py", "src/eb_vetting_math.py"),
        (SRC_DIR / "step1_fetch_catalogs.py", "src/step1_fetch_catalogs.py"),
        (SRC_DIR / "step2_ztf_vetting.py", "src/step2_ztf_vetting.py"),
        (SRC_DIR / "step3_report_and_figures.py", "src/step3_report_and_figures.py"),
        (SRC_DIR / "step4_build_zenodo_release.py", "src/step4_build_zenodo_release.py"),
        (SRC_DIR / "upload_to_zenodo.py", "src/upload_to_zenodo.py"),
        (TEST_DIR / "test_eb_vetting_math.py", "tests/test_eb_vetting_math.py"),
    ]

    _audit_packaged_text(meta_path)
    for src_p, arc_rel in stage_entries:
        if not src_p.exists():
            raise FileNotFoundError(f"Missing release input: {src_p}")
        if arc_rel.endswith((".md", ".json")):
            _audit_packaged_text(src_p)

    manifest_lines = [f"{_sha256_file(src_p)}  {arc_rel}" for src_p, arc_rel in sorted(stage_entries, key=lambda x: x[1])]
    manifest_path = REL_DIR / "MANIFEST_SHA256.txt"
    manifest_path.write_text("\n".join(manifest_lines) + "\n", encoding="utf-8")

    zip_path = REL_DIR / ZIP_NAME
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for src_p, arc_rel in stage_entries:
            zf.write(src_p, arc_rel)
        zf.write(manifest_path, "MANIFEST_SHA256.txt")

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
    print("Release audit PASS!")
    print(f"  ZIP:     {zip_path}")
    print(f"  Entries: {len(names)} ({len(parsed_manifest)} manifest-verified)")
    print(f"  Size:    {zip_path.stat().st_size:,} bytes ({size_mb:.2f} MB)")
    print(f"  MD5:     {md5_zip}")
    print(f"  Meta:    {meta_path} (valid JSON, zero '{{{{', zero local paths)")


if __name__ == "__main__":
    main()
