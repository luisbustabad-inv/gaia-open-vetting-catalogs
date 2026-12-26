"""Step 4 (Color #6): Assemble and SHA-256 audit the portable Zenodo v1.0 release package.

How to adapt this script:
- Update `ZIP_NAME`, `creators` (including ORCID), `keywords`, and `related_identifiers` for a new release.
- Never bundle raw bulk caches; keep only final CSVs, reports, figures, source code, and unit tests.

Builds README.md, zenodo_metadata_v1.0.json, MANIFEST_SHA256.txt, and
gaia_dr3_500pc_cv_vetting_v1.0.zip inside c006_gaia_cv_vetting/zenodo_release/.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import tempfile
import zipfile

C6_DIR = Path(__file__).resolve().parents[1]
PROC_DIR = C6_DIR / "data" / "processed"
FIG_DIR = C6_DIR / "figures"
REP_DIR = C6_DIR / "reports"
SRC_DIR = C6_DIR / "src"
TEST_DIR = C6_DIR / "tests"
REL_DIR = C6_DIR / "zenodo_release"

ZIP_NAME = "gaia_dr3_500pc_cv_vetting_v1.1.zip"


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
    p2 = json.loads((REP_DIR / "color6_phase2_summary.json").read_text(encoding="utf-8"))
    fc = p2["final_bucket_counts"]
    fp = p2["final_bucket_pcts"]
    p1 = p2["phase1_summary"]
    gt = p2["ground_truth_validation"]

    readme_text = f"""# Independent Multi-Survey Vetting of Nearby (d <= 500 pc) Gaia DR3 ML Cataclysmic Variable Candidates (v1.0)
# Auditoría Independiente de las 437 «Variables Cataclísmicas» (CV) Cercanas de Gaia DR3 (v1.0)

**Author / Autor:** Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)  
**License / Licencia:** CC-BY 4.0  
**Related Work / Trabajo relacionado:** Companion vetting catalog to Rimoldini et al. (2023, *A&A* 674, A14) and Ritter & Kolb (2003, *A&A* 404, 301); sixth open-data catalog in the same series as Color #1 (`10.5281/zenodo.25327086`), Color #2 (`10.5281/zenodo.25382203`), Color #3 (`10.5281/zenodo.25458152`), Color #4 (`10.5281/zenodo.25482491`), and Color #5 (`10.5281/zenodo.25485637`).

---

## English Overview
This reproducible, unit-tested open-data catalog simplifies all **437** nearby (`d <= 500 pc`, `dec > -28 deg`, `G >= 13.0`, `parallax/err >= 5`) Gaia DR3 machine-learning Cataclysmic Variable (`CV`) candidates into **5 clear buckets** using unclipped dual-band **ZTF DR** light curves, **Gaia DR3**, **AAVSO VSX**, **Ritter & Kolb**, **GALEX AIS UV**, and **DESI Legacy Survey** Tractor photometry:

- `CONFIRMED_CV_ERUPTIVE_OR_STATE_CHANGER`: **{fc['CONFIRMED_CV_ERUPTIVE_OR_STATE_CHANGER']}** ({fp['CONFIRMED_CV_ERUPTIVE_OR_STATE_CHANGER']:.1f}%)
- `CANDIDATE_CV_VALLEY_VARIABLE`: **{fc['CANDIDATE_CV_VALLEY_VARIABLE']}** ({fp['CANDIDATE_CV_VALLEY_VARIABLE']:.1f}%)
- `NON_CV_MS_EB_ROTATOR_OR_FLARE`: **{fc['NON_CV_MS_EB_ROTATOR_OR_FLARE']}** ({fp['NON_CV_MS_EB_ROTATOR_OR_FLARE']:.1f}%)
- `FALSE_POSITIVE_FLAT_BLENDED_OR_EXTENDED`: **{fc['FALSE_POSITIVE_FLAT_BLENDED_OR_EXTENDED']}** ({fp['FALSE_POSITIVE_FLAT_BLENDED_OR_EXTENDED']:.1f}%)
- `INSUFFICIENT_ZTF_DATA`: **{fc['INSUFFICIENT_ZTF_DATA']}** ({fp['INSUFFICIENT_ZTF_DATA']:.1f}%)

Ground-truth validation (ZTF >= 30 epochs): **{gt['known_cv_confirmed_or_valley']}/{gt['known_cv_ztf_ge30']} ({gt['known_cv_recovery_pct']:.1f}%)** known CV recovery; all **{gt['known_non_cv_ztf_ge30']}** VSX "non-CV" entries with ZTF >= 30 sit deep in the CV valley (delta_mg = +1.8 to +7.2 mag: 2 EA/WD pre-CVs + 5 deep-valley variables warranting VSX review; {gt['known_non_cv_rejected_as_non_cv']}/{gt['known_non_cv_ztf_ge30']} rejected as MS/flat).

## Resumen en Español
Este catálogo abierto y reproducible revisa una por una las **437 candidatas cercanas a variables cataclísmicas (`CV`)** de **Gaia DR3** (`d ≤ 500 pc`) con 6 años de curvas reales de **ZTF DR** (sin recortar estallidos), **Ritter & Kolb**, **GALEX UV**, **Legacy Survey** y **VSX**, simplificándolas en **5 cajas fáciles de usar**.
"""
    readme_path = REL_DIR / "README.md"
    readme_path.write_text(readme_text, encoding="utf-8")

    description_html = (
        f"<p><strong>English:</strong> Reproducible, unit-tested open-data vetting catalog simplifying all "
        f"<strong>437</strong> nearby (d &le; 500 pc, dec &gt; -28&deg;, G &ge; 13.0, parallax/err &ge; 5) "
        f"Gaia DR3 machine-learning Cataclysmic Variable (CV) candidates (<em>gaiadr3.vari_classifier_result</em>; "
        f"{p1['in_vsx']}/437 in AAVSO VSX, {p1['in_rkcat']} in Ritter &amp; Kolb) using unclipped dual-band "
        f"ZTF DR light curves, Gaia DR3, GALEX AIS UV, and DESI Legacy Survey DR10-South/DR9-North Tractor photometry. "
        f"<strong>5-bucket classification:</strong> "
        f"{fc['CONFIRMED_CV_ERUPTIVE_OR_STATE_CHANGER']} ({fp['CONFIRMED_CV_ERUPTIVE_OR_STATE_CHANGER']:.1f}%) confirmed eruptive/state-changing/short-period eclipsing CVs, "
        f"{fc['CANDIDATE_CV_VALLEY_VARIABLE']} ({fp['CANDIDATE_CV_VALLEY_VARIABLE']:.1f}%) variable CV-valley candidates, "
        f"{fc['NON_CV_MS_EB_ROTATOR_OR_FLARE']} ({fp['NON_CV_MS_EB_ROTATOR_OR_FLARE']:.1f}%) non-CV main-sequence variables, "
        f"{fc['FALSE_POSITIVE_FLAT_BLENDED_OR_EXTENDED']} ({fp['FALSE_POSITIVE_FLAT_BLENDED_OR_EXTENDED']:.1f}%) flat/extended false positives, and "
        f"{fc['INSUFFICIENT_ZTF_DATA']} ({fp['INSUFFICIENT_ZTF_DATA']:.1f}%) with &lt;30 clean ZTF epochs. "
        f"Validated on ground truth (ZTF &ge; 30 epochs): {gt['known_cv_confirmed_or_valley']}/{gt['known_cv_ztf_ge30']} ({gt['known_cv_recovery_pct']:.1f}%) known CV recovery; "
        f"all {gt['known_non_cv_ztf_ge30']} VSX &ldquo;non-CV&rdquo; entries sit deep below the Main Sequence (+1.8 to +7.2 mag: 2 EA/WD pre-CVs and 5 deep-valley variables warranting VSX review; "
        f"{gt['known_non_cv_rejected_as_non_cv']}/{gt['known_non_cv_ztf_ge30']} rejected as MS/flat). "
        f"v1.1 adds <code>cv_entry_route</code> separating the 3 confirmation pathways, explicit <code>vsx_conflict_note</code> flags on all 7 non-CV VSX entries (highlighting detached EA/WD eclipsers 580790014913812608 and 623895200049917184), "
        f"and reports both strict (264/300 = 88.0%) and broad (299/300 = 99.7%) recovery side-by-side.</p>"
        f"<p><strong>Espa&ntilde;ol:</strong> Cat&aacute;logo abierto y reproducible que limpia y clasifica en 5 grupos "
        f"las <strong>437 candidatas cercanas a variables catacl&iacute;smicas (CV)</strong> de Gaia DR3 (d &le; 500 pc) "
        f"combinando ZTF DR, Gaia DR3, GALEX UV, Ritter &amp; Kolb, Legacy Survey y VSX.</p>"
    )

    metadata = {
        "metadata": {
            "title": "Independent Multi-Survey Vetting of Nearby (d <= 500 pc) Gaia DR3 ML Cataclysmic Variable Candidates (v1.1)",
            "upload_type": "dataset",
            "version": "1.1",
            "publication_date": "2026-12-26",
            "description": description_html,
            "creators": [{"name": "Bustabad Alonso, Luis", "orcid": "0009-0007-7015-0353"}],
            "access_right": "open",
            "license": "cc-by-4.0",
            "keywords": [
                "astronomy",
                "cataclysmic variables",
                "dwarf novae",
                "Gaia DR3",
                "ZTF",
                "GALEX",
                "Ritter and Kolb",
                "AAVSO VSX",
                "DESI Legacy Survey",
                "open data",
                "reproducible catalog",
            ],
            "related_identifiers": [
                {"identifier": "10.1051/0004-6361/202245591", "relation": "isSupplementTo", "scheme": "doi"},
                {"identifier": "10.1051/0004-6361/202245353", "relation": "references", "scheme": "doi"},
                {"identifier": "10.1051/0004-6361:20030330", "relation": "references", "scheme": "doi"},
                {"identifier": "10.5281/zenodo.25327086", "relation": "references", "scheme": "doi"},
                {"identifier": "10.5281/zenodo.25382203", "relation": "references", "scheme": "doi"},
                {"identifier": "10.5281/zenodo.25458152", "relation": "references", "scheme": "doi"},
                {"identifier": "10.5281/zenodo.25482491", "relation": "references", "scheme": "doi"},
                {"identifier": "10.5281/zenodo.25485637", "relation": "references", "scheme": "doi"},
            ],
        }
    }
    meta_path = REL_DIR / "zenodo_metadata_v1.1.json"
    meta_path.write_text(json.dumps(metadata, indent=2, ensure_ascii=False), encoding="utf-8")

    members: list[tuple[Path, str]] = [
        (readme_path, "README.md"),
        (meta_path, "zenodo_metadata_v1.1.json"),
        (REP_DIR / "color6_final_report.md", "reports/color6_final_report.md"),
        (REP_DIR / "color6_phase2_summary.json", "reports/color6_phase2_summary.json"),
        (PROC_DIR / "color6_cv_master.csv", "data/color6_cv_master.csv"),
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
