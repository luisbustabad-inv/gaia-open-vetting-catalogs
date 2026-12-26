"""Step 4 (Color #7): Assemble and SHA-256 audit the portable Zenodo v1.0 release package.

Builds README.md, zenodo_metadata_v1.0.json, MANIFEST_SHA256.txt, and
gaia_dr3_syst_vetting_v1.0.zip inside c007_gaia_syst_vetting/zenodo_release/.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import tempfile
import zipfile

C7_DIR = Path(__file__).resolve().parents[1]
PROC_DIR = C7_DIR / "data" / "processed"
FIG_DIR = C7_DIR / "figures"
REP_DIR = C7_DIR / "reports"
SRC_DIR = C7_DIR / "src"
TEST_DIR = C7_DIR / "tests"
REL_DIR = C7_DIR / "zenodo_release"

ZIP_NAME = "gaia_dr3_syst_vetting_v1.1.zip"


def _sha256_file(path: Path) -> str:
    """Compute the streaming SHA-256 hex digest of a file."""
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _md5_file(path: Path) -> str:
    """Compute the streaming MD5 hex digest of a file for Zenodo bucket checksum verification."""
    h = hashlib.md5()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _audit_packaged_text(path: Path) -> None:
    """Reject unescaped template braces or local machine paths in packaged text files."""
    txt = path.read_text(encoding="utf-8")
    if "{{" in txt:
        raise ValueError(f"Unescaped double brace '{{{{' found in {path.name}")
    for forbidden in ("D:\\", "C:\\", "D:/Scripts", "C:/Users"):
        if forbidden in txt:
            raise ValueError(f"Local machine path '{forbidden}' found in {path.name}")


def main() -> None:
    """Generate README, Zenodo metadata JSON, SHA-256 manifest, and verified release ZIP."""
    REL_DIR.mkdir(parents=True, exist_ok=True)
    p2 = json.loads((REP_DIR / "color7_phase2_summary.json").read_text(encoding="utf-8"))
    fc = p2["final_bucket_counts"]
    fp = p2["final_bucket_pcts"]
    p1 = p2["phase1_summary"]
    gt = p2["ground_truth_validation"]
    unv = p2["unvetted_stats"]

    readme_text = f"""# Independent Multi-Survey Vetting of Gaia DR3 ML Symbiotic Star Candidates (v1.0)
# Auditoría Independiente de las 302 Estrellas Simbióticas (`SYST`) de Gaia DR3 (v1.0)

**Author / Autor:** Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)  
**License / Licencia:** CC-BY 4.0  
**Related Work / Trabajo relacionado:** Companion vetting catalog to Rimoldini et al. (2023), Akras et al. (2019), and Merc et al. (2019); seventh open-data catalog in the same series as Colors #1–#6 (`10.5281/zenodo.25327086`, `25382203`, `25458152`, `25482491`, `25485637`, `25495738`).

---

## English Overview
This reproducible, unit-tested open-data catalog vets all **302** ZTF-visible (`dec > -28 deg`) Gaia DR3 machine-learning Symbiotic Star (`SYST`) candidates into **5 clear buckets** using unclipped **ZTF DR** light curves (`0` download errors), **10.5-year NEOWISE-R** (`0` download errors), **AllWISE + 2MASS**, **GALEX AIS UV**, **DESI Legacy Survey**, **Akras et al. (2019)**, **Belczynski et al. (2000)**, and **AAVSO VSX**:

- `CONFIRMED_OR_STRONG_SYMBIOTIC`: **{fc['CONFIRMED_OR_STRONG_SYMBIOTIC']}** ({fp['CONFIRMED_OR_STRONG_SYMBIOTIC']:.1f}%)
- `CANDIDATE_SYMBIOTIC_NEEDS_SPEC`: **{fc['CANDIDATE_SYMBIOTIC_NEEDS_SPEC']}** ({fp['CANDIDATE_SYMBIOTIC_NEEDS_SPEC']:.1f}%)
- `LIKELY_LPV_MIRA_OR_SR_CONTAMINANT`: **{fc['LIKELY_LPV_MIRA_OR_SR_CONTAMINANT']}** ({fp['LIKELY_LPV_MIRA_OR_SR_CONTAMINANT']:.1f}%)
- `FALSE_POSITIVE_FLAT_BLENDED_OR_UNVETTED`: **{fc['FALSE_POSITIVE_FLAT_BLENDED_OR_UNVETTED']}** ({fp['FALSE_POSITIVE_FLAT_BLENDED_OR_UNVETTED']:.1f}%)
- `NON_SYMBIOTIC_SHORT_PERIOD_OR_HOT`: **{fc['NON_SYMBIOTIC_SHORT_PERIOD_OR_HOT']}** ({fp['NON_SYMBIOTIC_SHORT_PERIOD_OR_HOT']:.1f}%)

Ground-truth validation: **{gt['known_syst_in_confirmed']}/{gt['known_syst_total']}** known symbiotics preserved; **{gt['known_lpv_flagged_as_mira']}/{gt['known_lpv_total']} ({gt['known_lpv_mira_detection_pct']:.1f}%)** VSX LPV/Mira contaminants separated; **{unv['unvetted_strong_new_syst']}** unvetted outburst giants highlighted for spectroscopy.

## Resumen en Español
Catálogo abierto y reproducible que revisa una por una las **302 candidatas visibles desde ZTF a estrellas simbióticas (`SYST`)** de **Gaia DR3**, separando simbióticas confirmadas/fuertes, candidatas pendientes de espectroscopía, pulsantes **Mira/SR** y falsos positivos.
"""
    readme_path = REL_DIR / "README.md"
    readme_path.write_text(readme_text, encoding="utf-8")

    description_html = (
        f"<p><strong>English:</strong> Reproducible, unit-tested open-data vetting catalog auditing all "
        f"<strong>302</strong> ZTF-visible (dec &gt; -28&deg;) Gaia DR3 machine-learning Symbiotic Star (SYST) candidates "
        f"(<em>gaiadr3.vari_classifier_result</em>; {p1['in_akras19']} in Akras et al. 2019, {p1['in_belczynski00']} in Belczynski et al. 2000, "
        f"{p1['in_vsx']}/302 in AAVSO VSX) using unclipped ZTF DR light curves, 10.5-year NEOWISE-R, AllWISE+2MASS, GALEX AIS UV, and DESI Legacy Survey. "
        f"<strong>5-bucket classification:</strong> "
        f"{fc['CONFIRMED_OR_STRONG_SYMBIOTIC']} ({fp['CONFIRMED_OR_STRONG_SYMBIOTIC']:.1f}%) confirmed/strong symbiotics, "
        f"{fc['CANDIDATE_SYMBIOTIC_NEEDS_SPEC']} ({fp['CANDIDATE_SYMBIOTIC_NEEDS_SPEC']:.1f}%) candidates needing spectroscopy, "
        f"{fc['LIKELY_LPV_MIRA_OR_SR_CONTAMINANT']} ({fp['LIKELY_LPV_MIRA_OR_SR_CONTAMINANT']:.1f}%) likely LPV/Mira/SR contaminants, "
        f"{fc['FALSE_POSITIVE_FLAT_BLENDED_OR_UNVETTED']} ({fp['FALSE_POSITIVE_FLAT_BLENDED_OR_UNVETTED']:.1f}%) flat/blended/insufficient, and "
        f"{fc['NON_SYMBIOTIC_SHORT_PERIOD_OR_HOT']} ({fp['NON_SYMBIOTIC_SHORT_PERIOD_OR_HOT']:.1f}%) short-period/hot non-symbiotics. "
        f"v1.1 adds frozen catalog-free ablation (<code>blind_no_prior_bucket</code>), separates discrete outbursts from erratic variability "
        f"(<code>variability_trigger_mode</code>), distinguishes non-detection inside GALEX AIS footprint from missing UV coverage "
        f"(<code>uv_coverage_status</code>), and incorporates external spectroscopic validation from Merc et al. (2026, MNRAS, 10.1093/mnras/stag1344) "
        f"confirming strong candidate ATO J315.3668+45.9271 (Gaia DR3 2163480206474053376) as a real symbiotic star.</p>"
        f"<p><strong>Espa&ntilde;ol:</strong> Cat&aacute;logo abierto y reproducible que audita y ordena en 5 grupos las "
        f"<strong>302 candidatas a estrellas simbi&oacute;ticas (SYST)</strong> de Gaia DR3 visibles desde ZTF combinando "
        f"ZTF DR, NEOWISE-R (10,5 a&ntilde;os), AllWISE+2MASS, GALEX UV, Legacy Survey, Akras+19, Belczynski+00 y VSX.</p>"
    )

    metadata = {
        "metadata": {
            "title": "Independent Multi-Survey Vetting of Gaia DR3 ML Symbiotic Star Candidates (v1.1)",
            "upload_type": "dataset",
            "version": "1.1",
            "publication_date": "2026-12-26",
            "description": description_html,
            "creators": [{"name": "Bustabad Alonso, Luis", "orcid": "0009-0007-7015-0353"}],
            "access_right": "open",
            "license": "cc-by-4.0",
            "keywords": [
                "astronomy",
                "symbiotic stars",
                "Gaia DR3",
                "ZTF",
                "NEOWISE-R",
                "AllWISE",
                "GALEX",
                "Mira variables",
                "AAVSO VSX",
                "open data",
                "reproducible catalog",
                "data vetting",
                "time-domain astronomy",
                "Gaia ML vetting",
                "contaminant rejection",
            ],
            "related_identifiers": [
                {"identifier": "10.1051/0004-6361/202245591", "relation": "isSupplementTo", "scheme": "doi"},
                {"identifier": "10.3847/1538-4365/aaf88c", "relation": "references", "scheme": "doi"},
                {"identifier": "10.3847/2515-5172/ab0429", "relation": "references", "scheme": "doi"},
                {"identifier": "10.1051/0004-6361/202245353", "relation": "references", "scheme": "doi"},
                {"identifier": "10.1093/mnras/stag1344", "relation": "isSupplementedBy", "scheme": "doi"},
                {"identifier": "10.5281/zenodo.25327086", "relation": "references", "scheme": "doi"},
                {"identifier": "10.5281/zenodo.25382203", "relation": "references", "scheme": "doi"},
                {"identifier": "10.5281/zenodo.25458152", "relation": "references", "scheme": "doi"},
                {"identifier": "10.5281/zenodo.25482491", "relation": "references", "scheme": "doi"},
                {"identifier": "10.5281/zenodo.25485637", "relation": "references", "scheme": "doi"},
                {"identifier": "10.5281/zenodo.25495738", "relation": "references", "scheme": "doi"},
            ],
        }
    }
    meta_path = REL_DIR / "zenodo_metadata_v1.1.json"
    meta_path.write_text(json.dumps(metadata, indent=2, ensure_ascii=False), encoding="utf-8")

    members: list[tuple[Path, str]] = [
        (readme_path, "README.md"),
        (meta_path, "zenodo_metadata_v1.1.json"),
        (REP_DIR / "color7_final_report.md", "reports/color7_final_report.md"),
        (REP_DIR / "color7_phase2_summary.json", "reports/color7_phase2_summary.json"),
        (PROC_DIR / "color7_syst_master.csv", "data/color7_syst_master.csv"),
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
    print(f"Built & SHA-256 verified {zip_path.name}: {size_mb:.2f} MB, {len(members) + 1} files, md5={_md5_file(zip_path)}")


if __name__ == "__main__":
    main()
