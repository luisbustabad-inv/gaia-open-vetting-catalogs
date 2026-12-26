"""Step 4 (Color #5): Assemble and SHA-256 audit the portable Zenodo v1.0 release package.

How to adapt this script:
- Update `ZIP_NAME`, `creators` (including ORCID), `keywords`, and `related_identifiers` for a new release.
- Never bundle raw bulk caches; keep only final CSVs, reports, figures, source code, and unit tests.

Builds README.md, zenodo_metadata_v1.0.json, MANIFEST_SHA256.txt, and
gaia_dr3_highlat_yso_vetting_v1.0.zip inside c005_highlat_yso_vetting/zenodo_release/.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import tempfile
import zipfile

C5_DIR = Path(__file__).resolve().parents[1]
PROC_DIR = C5_DIR / "data" / "processed"
FIG_DIR = C5_DIR / "figures"
REP_DIR = C5_DIR / "reports"
SRC_DIR = C5_DIR / "src"
TEST_DIR = C5_DIR / "tests"
REL_DIR = C5_DIR / "zenodo_release"

ZIP_NAME = "gaia_dr3_highlat_yso_vetting_v1.1.zip"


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
    p2 = json.loads((REP_DIR / "color5_phase2_summary.json").read_text(encoding="utf-8"))
    fc = p2["final_bucket_counts"]
    fp = p2["final_bucket_pcts"]
    cov = p2["phase1_coverage"]
    uc = p2["upper_sco_controls"]

    readme_text = f"""# Independent Multi-Survey Vetting of High-Galactic-Latitude (|b| > 35 deg) Gaia DR3 ML YSO Candidates (v1.0)
# Auditoría Independiente de las 533 «Estrellas Bebé» (YSO) de Gaia DR3 Lejos de la Vía Láctea (v1.0)

**Author / Autor:** Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)  
**License / Licencia:** CC-BY 4.0  
**Related Work / Trabajo relacionado:** Companion vetting catalog to Rimoldini et al. (2023, *A&A* 674, A14) and Marton et al. (2023, *A&A* 674, A21); fifth open-data catalog in the same series as Color #1 (`10.5281/zenodo.25327086`), Color #2 (`10.5281/zenodo.25382203`), Color #3 (`10.5281/zenodo.25458152`), and Color #4 (`10.5281/zenodo.25482491`).

---

## English Overview
This reproducible, unit-tested open-data catalog simplifies all **533** high-Galactic-latitude (`|b| > 35 deg`, `dec > -28 deg`) variable Young Stellar Object (`YSO`) candidates from the **Gaia DR3** machine-learning classifier (`{cov['vsx_gaia_auto']}/533` = `{cov['vsx_gaia_auto_pct_of_vsx']:.1f}%` unvetted `"Gaia DR3 ..."` auto-copies in AAVSO VSX) into **5 clear buckets** using Gaia DR3, AllWISE, DESI Legacy Survey (DR10-South + DR9-North) Tractor photometry, direct `unWISE W3` sub-pixel centroiding, 10.5-year NEOWISE-R light curves, and 6-year ZTF DR periodicity/variability analysis:

- `CONFIRMED_DISK_YSO_CANDIDATE`: **{fc['CONFIRMED_DISK_YSO_CANDIDATE']}** ({fp['CONFIRMED_DISK_YSO_CANDIDATE']:.1f}%)
- `FALSE_POSITIVE_PERIODIC_OR_EB`: **{fc['FALSE_POSITIVE_PERIODIC_OR_EB']}** ({fp['FALSE_POSITIVE_PERIODIC_OR_EB']:.1f}%)
- `DISKFREE_ELEVATED_IRREGULAR_OR_UNVETTED`: **{fc['DISKFREE_ELEVATED_IRREGULAR_OR_UNVETTED']}** ({fp['DISKFREE_ELEVATED_IRREGULAR_OR_UNVETTED']:.1f}%)
- `DISKFREE_MULTIPLE_OR_FIELD_STAR`: **{fc['DISKFREE_MULTIPLE_OR_FIELD_STAR']}** ({fp['DISKFREE_MULTIPLE_OR_FIELD_STAR']:.1f}%)
- `FALSE_POSITIVE_FLAT_OR_BLENDED_IR`: **{fc['FALSE_POSITIVE_FLAT_OR_BLENDED_IR']}** ({fp['FALSE_POSITIVE_FLAT_OR_BLENDED_IR']:.1f}%)

Validated against **{uc['n_ls_covered']}** real faint M-dwarf disk hosts in Upper Sco (`{uc['w3_measured_n']}/{uc['w3_measured_n']}` `unWISE W3` centroids `<= {uc['w3_max_offset_arcsec']}"`, `0` above `2.0"`).

## Resumen en Español
Este catálogo abierto y reproducible limpia y clasifica en **5 cajas sencillas** las **533 supuestas «estrellas bebé» (YSO)** que el clasificador automático de **Gaia DR3** situó muy lejos de la Vía Láctea (`|b| > 35°`, `dec > -28°`), incluyendo tablas CSV, 4 figuras, informe completo y código con tests unitarios.
"""
    readme_path = REL_DIR / "README.md"
    readme_path.write_text(readme_text, encoding="utf-8")

    description_html = (
        f"<p><strong>English:</strong> Reproducible, unit-tested open-data vetting catalog simplifying all "
        f"<strong>533</strong> high-Galactic-latitude (|b| &gt; 35&deg;, dec &gt; -28&deg;) variable YSO candidates "
        f"from the Gaia DR3 machine-learning classifier (<em>gaiadr3.vari_classifier_result</em>; "
        f"{cov['vsx_gaia_auto']}/533 = {cov['vsx_gaia_auto_pct_of_vsx']:.1f}% unvetted auto-copies in AAVSO VSX). "
        f"Using Gaia DR3, AllWISE, DESI Legacy Survey DR10-South + DR9-North Tractor photometry, direct unWISE "
        f"<em>W3</em> centroiding (epoch 2010.4), 10.5-year NEOWISE-R light curves, and 6-year ZTF DR periodicity/variability "
        f"analysis, the catalog cleanly separates: "
        f"{fc['CONFIRMED_DISK_YSO_CANDIDATE']} ({fp['CONFIRMED_DISK_YSO_CANDIDATE']:.1f}%) confirmed disk YSO candidates, "
        f"{fc['FALSE_POSITIVE_PERIODIC_OR_EB']} ({fp['FALSE_POSITIVE_PERIODIC_OR_EB']:.1f}%) periodic rotators or eclipsing binaries, "
        f"{fc['DISKFREE_ELEVATED_IRREGULAR_OR_UNVETTED']} ({fp['DISKFREE_ELEVATED_IRREGULAR_OR_UNVETTED']:.1f}%) disk-free elevated irregular/unvetted stars, "
        f"{fc['DISKFREE_MULTIPLE_OR_FIELD_STAR']} ({fp['DISKFREE_MULTIPLE_OR_FIELD_STAR']:.1f}%) disk-free multiples or field stars, and "
        f"{fc['FALSE_POSITIVE_FLAT_OR_BLENDED_IR']} ({fp['FALSE_POSITIVE_FLAT_OR_BLENDED_IR']:.1f}%) flat, blended-IR, or offset-<em>W3</em> false positives. "
        f"v1.1 separates IR excess, W3 association tier (4 Tier A strict: 3 W2-excess + 4466400095283726080 at S/N=38.5, 0.20&Prime;, v_tan=83.1 km/s; 7 Tier B), "
        f"and kinematic/youth follow-up status (<code>ir_excess_support</code>, <code>w3_association_tier</code>, <code>v_tan_kms</code>, <code>youth_kinematic_status</code>), "
        f"plus exact integer <code>ls_objid</code> formatting.</p>"
        f"<p><strong>Espa&ntilde;ol:</strong> Cat&aacute;logo abierto y reproducible que revisa una a una las "
        f"<strong>533 supuestas estrellas beb&eacute; (YSO)</strong> de Gaia DR3 lejos de la V&iacute;a L&aacute;ctea "
        f"(|b| &gt; 35&deg;, dec &gt; -28&deg;) y las simplifica en 5 grupos claros.</p>"
    )

    metadata = {
        "metadata": {
            "title": "Independent Multi-Survey Vetting of High-Galactic-Latitude (|b| > 35 deg) Gaia DR3 ML YSO Candidates (v1.1)",
            "upload_type": "dataset",
            "version": "1.1",
            "publication_date": "2026-12-26",
            "description": description_html,
            "creators": [{"name": "Bustabad Alonso, Luis", "orcid": "0009-0007-7015-0353"}],
            "access_right": "open",
            "license": "cc-by-4.0",
            "keywords": [
                "astronomy",
                "Gaia DR3",
                "YSO",
                "young stellar objects",
                "high galactic latitude",
                "ZTF",
                "DESI Legacy Survey",
                "unWISE",
                "NEOWISE-R",
                "eclipsing binaries",
                "open data",
                "reproducible catalog",
            ],
            "related_identifiers": [
                {"identifier": "10.1051/0004-6361/202245591", "relation": "isSupplementTo", "scheme": "doi"},
                {"identifier": "10.1051/0004-6361/202244101", "relation": "isSupplementTo", "scheme": "doi"},
                {"identifier": "10.5281/zenodo.25327086", "relation": "references", "scheme": "doi"},
                {"identifier": "10.5281/zenodo.25382203", "relation": "references", "scheme": "doi"},
                {"identifier": "10.5281/zenodo.25458152", "relation": "references", "scheme": "doi"},
                {"identifier": "10.5281/zenodo.25482491", "relation": "references", "scheme": "doi"},
            ],
        }
    }
    meta_path = REL_DIR / "zenodo_metadata_v1.1.json"
    meta_path.write_text(json.dumps(metadata, indent=2, ensure_ascii=False), encoding="utf-8")

    members: list[tuple[Path, str]] = [
        (readme_path, "README.md"),
        (meta_path, "zenodo_metadata_v1.1.json"),
        (REP_DIR / "color5_final_report.md", "reports/color5_final_report.md"),
        (REP_DIR / "color5_phase2_summary.json", "reports/color5_phase2_summary.json"),
        (PROC_DIR / "color5_yso_master.csv", "data/color5_yso_master.csv"),
        (PROC_DIR / "color5_controls_master.csv", "data/color5_controls_master.csv"),
    ]
    for fig_p in sorted(FIG_DIR.glob("fig*.png")):
        members.append((fig_p, f"figures/{fig_p.name}"))
    for src_p in sorted(SRC_DIR.glob("*.py")):
        members.append((src_p, f"src/{src_p.name}"))
    for test_p in sorted(TEST_DIR.glob("*.py")):
        members.append((test_p, f"tests/{test_p.name}"))

    for src_p, _ in members:
        if not src_p.exists():
            raise FileNotFoundError(f"Missing required archive file: {src_p}")
        if src_p.suffix.lower() in (".md", ".json"):
            _audit_packaged_text(src_p)
        elif src_p.suffix.lower() == ".py" and src_p.name != "step4_build_zenodo_release.py":
            txt = src_p.read_text(encoding="utf-8")
            for forbidden in ("D:\\", "C:\\", "D:/Scripts", "C:/Users"):
                if forbidden in txt:
                    raise ValueError(f"Local machine path '{forbidden}' found in {src_p.name}")

    manifest_lines = []
    expected_sha: dict[str, str] = {}
    for src_p, arcname in members:
        digest = _sha256_file(src_p)
        expected_sha[arcname] = digest
        manifest_lines.append(f"{digest}  {arcname}")
    manifest_path = REL_DIR / "MANIFEST_SHA256.txt"
    manifest_path.write_text("\n".join(manifest_lines) + "\n", encoding="utf-8")

    zip_path = REL_DIR / ZIP_NAME
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for src_p, arcname in members:
            zf.write(src_p, arcname=arcname)
        zf.write(manifest_path, arcname="MANIFEST_SHA256.txt")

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
