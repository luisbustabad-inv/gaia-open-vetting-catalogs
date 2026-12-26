"""Step 4 (Color #10): Build the SHA-256-verified Zenodo v1.0 release archive and metadata.

Bundles reproducible source code, unit tests, processed summary catalogs, all four figures,
the bilingual final report, and a SHA-256 manifest into:
- ``zenodo_release/gaia_dr3_agn_galactic_interlopers_v1.0.zip``
- ``zenodo_release/MANIFEST_SHA256.txt``
- ``zenodo_release/README.md``
- ``zenodo_release/zenodo_metadata_v1.0.json``

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import zipfile

C10_DIR = Path(__file__).resolve().parents[1]
REL_DIR = C10_DIR / "zenodo_release"
ZIP_PATH = REL_DIR / "gaia_dr3_agn_galactic_interlopers_v1.1.zip"
MANIFEST_PATH = REL_DIR / "MANIFEST_SHA256.txt"
REL_README_PATH = REL_DIR / "README.md"
META_PATH = REL_DIR / "zenodo_metadata_v1.1.json"
P1_JSON = C10_DIR / "data" / "processed" / "phase1_summary.json"
P2_JSON = C10_DIR / "reports" / "color10_phase2_summary.json"


def sha256_file(path: Path) -> str:
    """Compute the streaming SHA-256 hex digest of a local file."""
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def md5_file(path: Path) -> str:
    """Compute the streaming MD5 hex digest of a local file for Zenodo verification."""
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def audit_packaged_text(path: Path) -> None:
    """Reject unescaped template braces or local machine paths inside packaged text files."""
    txt = path.read_text(encoding="utf-8")
    if "{{" in txt:
        raise ValueError(f"Unescaped double brace found in {path.name}")
    for forb in ("D:\\", "C:\\", "D:/Scripts", "C:/Users"):
        if forb in txt:
            raise ValueError(f"Local machine path '{forb}' found in {path.name}")


def build_bundle_files() -> list[tuple[Path, str]]:
    """Return ordered list of ``(local_path, archive_arcname)`` tuples to bundle in v1.0."""
    items: list[tuple[Path, str]] = [
        (C10_DIR / "data" / "processed" / "color10_master.csv", "data/color10_master.csv"),
        (C10_DIR / "data" / "processed" / "color10_exotic_and_interesting.csv", "data/color10_exotic_and_interesting.csv"),
        (C10_DIR / "data" / "processed" / "phase1_summary.json", "reports/phase1_summary.json"),
        (C10_DIR / "reports" / "color10_phase2_summary.json", "reports/color10_phase2_summary.json"),
        (C10_DIR / "reports" / "color10_final_report.md", "reports/color10_final_report.md"),
        (C10_DIR / "figures" / "fig1_agn_interlopers_5bucket_breakdown.png", "figures/fig1_agn_interlopers_5bucket_breakdown.png"),
        (C10_DIR / "figures" / "fig2_cmd_wise_and_astrometry.png", "figures/fig2_cmd_wise_and_astrometry.png"),
        (C10_DIR / "figures" / "fig3_ztf_lightcurves_showcase.png", "figures/fig3_ztf_lightcurves_showcase.png"),
        (C10_DIR / "figures" / "fig4_desi_blind_benchmark_and_traps.png", "figures/fig4_desi_blind_benchmark_and_traps.png"),
        (C10_DIR / "src" / "__init__.py", "src/__init__.py"),
        (C10_DIR / "src" / "agn_interloper_math.py", "src/agn_interloper_math.py"),
        (C10_DIR / "src" / "step1_fetch_catalogs.py", "src/step1_fetch_catalogs.py"),
        (C10_DIR / "src" / "step2_ztf_sweep.py", "src/step2_ztf_sweep.py"),
        (C10_DIR / "src" / "step3_report_and_figures.py", "src/step3_report_and_figures.py"),
        (C10_DIR / "src" / "step4_build_zenodo_release.py", "src/step4_build_zenodo_release.py"),
        (C10_DIR / "src" / "upload_to_zenodo.py", "src/upload_to_zenodo.py"),
        (C10_DIR / "tests" / "test_agn_interloper_math.py", "tests/test_agn_interloper_math.py"),
    ]
    for src, arc in items:
        if not src.exists():
            raise FileNotFoundError(f"Missing release asset for {arc}: {src.name}")
    return items


def build_metadata(p1: dict, p2: dict) -> dict:
    """Construct validated Zenodo deposit metadata JSON with SEO keywords and DOIs."""
    bc = p2["final_bucket_counts"]
    bench = p2["blind_desi_benchmark"]
    desc = (
        f"English: Reproducible, unit-tested open-data audit of all {p2['n_total']:,} genuine finite >=3-sigma "
        f"astrometric outliers inside Gaia DR3's official variable AGN catalog (gaia_dr3.qso_candidates, "
        f"vari_best_class_name = 'AGN', dec > -28 deg, G >= 13.0; 224 PostgreSQL NaN >= 3.0 rows explicitly removed). "
        f"Cross-matched against DESI DR1 spectroscopy (66 zwarn==0 spectra), AllWISE, DESI Legacy Survey DR10, "
        f"Gaia DR3 <=30\" optical neighbors/halos, GALEX AIS UV, AAVSO VSX, and unclipped dual-band ZTF DR "
        f"light curves (0 SNAD download errors; 1,498 with >=30 epochs). "
        f"Key findings: 1,177/2,279 (51.6%) have Gaia DR3 blends/halos <=30\"; famous blazars carry bogus "
        f"proper motions (MRK 501 pm=13.2s RUWE=2.94, MRK 421 pm=5.0s, NGC 1275 pm=4.5s); and Gaia DR3 "
        f"2534988314843345536 (141 pc WD, plx=22.8s, pm=135.4s, M_G=13.37; QSO in both Gaia [QSOC z=5.45, DSC=whitedwarf] "
        f"and DESI DR1 [z=1.569, sep=0.131 arcsec, targetid=39627791091638583] pending direct spectrum check). "
        f"v1.1 restores exact integer string IDs for desi_targetid (67 rows) and ls_id (982 rows), adds 2D covariance-aware "
        f"pm_chi2_2d (Q = mu^T C^-1 mu from Gaia pmra_pmdec_corr), and reports DESI abstentions and Wilson 95% CIs. "
        f"5-bucket counts: {bc['BLENDED_STAR_PLUS_QSO_OR_CROWDED_FIELD']:,} blended/crowded, "
        f"{bc['AMBIGUOUS_OR_INSUFFICIENT_DATA']:,} ambiguous/insufficient, "
        f"{bc['GENUINE_AGN_OR_QSO_WITH_ASTROMETRIC_NOISE']:,} genuine AGN/QSO with astrometric noise, "
        f"{bc['CONFIRMED_GALACTIC_FIELD_OR_PERIODIC_STAR']:,} Galactic field/periodic stars, and "
        f"{bc['CONFIRMED_GALACTIC_EXOTIC_OR_CV_INTERLOPER']:,} exotic/WD/CV interlopers (12 absent from VSX). "
        f"Blind DESI DR1 benchmark ({bench['n_decided_binary']}/{bench['n_desi_eval']} decided binary; "
        f"{bench.get('n_abstained_blended', 0)} blend, {bench.get('n_abstained_ambiguous', 0)} ambig): "
        f"accuracy={100*bench['accuracy_decided']:.1f}%, star precision={100*bench['star_precision_decided']:.1f}%, "
        f"star recall incl. abstentions={100*bench.get('star_recall_incl_abstentions', 0):.1f}%."
    )
    return {
        "metadata": {
            "title": "Independent Multi-Survey Audit of 2,279 Gaia DR3 Variable AGN Candidates with Apparent Galactic Astrometry (v1.1)",
            "upload_type": "dataset",
            "version": "1.1",
            "publication_date": "2026-12-26",
            "description": desc,
            "creators": [{"name": "Bustabad Alonso, Luis", "orcid": "0009-0007-7015-0353"}],
            "access_right": "open",
            "license": "cc-by-4.0",
            "keywords": [
                "active galactic nuclei",
                "quasars",
                "blazars",
                "Gaia DR3",
                "ZTF",
                "DESI DR1",
                "white dwarfs",
                "cataclysmic variables",
                "astrometric interlopers",
                "data vetting",
                "anti-artifact vetting",
                "time-domain astronomy",
                "open data",
                "AAVSO VSX",
            ],
            "related_identifiers": [
                {"identifier": "10.1051/0004-6361/202243940", "relation": "isDerivedFrom", "resource_type": "publication-article", "scheme": "doi"},
                {"identifier": "10.1088/1538-3873/aaecbe", "relation": "isDerivedFrom", "resource_type": "publication-article", "scheme": "doi"},
                {"identifier": "10.5281/zenodo.25327086", "relation": "isSupplementTo", "resource_type": "dataset", "scheme": "doi"},
                {"identifier": "10.5281/zenodo.25382203", "relation": "isSupplementTo", "resource_type": "dataset", "scheme": "doi"},
                {"identifier": "10.5281/zenodo.25458152", "relation": "isSupplementTo", "resource_type": "dataset", "scheme": "doi"},
                {"identifier": "10.5281/zenodo.25482491", "relation": "isSupplementTo", "resource_type": "dataset", "scheme": "doi"},
                {"identifier": "10.5281/zenodo.25485637", "relation": "isSupplementTo", "resource_type": "dataset", "scheme": "doi"},
                {"identifier": "10.5281/zenodo.25495738", "relation": "isSupplementTo", "resource_type": "dataset", "scheme": "doi"},
            ],
        }
    }


def main() -> None:
    """Assemble and SHA-256 verify the portable Zenodo v1.0 release package for Color #10."""
    REL_DIR.mkdir(parents=True, exist_ok=True)
    p1 = json.loads(P1_JSON.read_text(encoding="utf-8"))
    p2 = json.loads(P2_JSON.read_text(encoding="utf-8"))
    bc = p2["final_bucket_counts"]

    readme_text = (
        "# Color #10 — Audit of 2,279 Gaia DR3 Variable AGN Astrometric Interlopers (v1.1)\n\n"
        "**Author:** Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)\n"
        "**Licenses:** Code (`src/`, `tests/`) under MIT · Data, report & figures under CC-BY 4.0\n\n"
        "## 5-Bucket Counts (N = 2,279)\n\n"
        f"- `BLENDED_STAR_PLUS_QSO_OR_CROWDED_FIELD`: **{bc['BLENDED_STAR_PLUS_QSO_OR_CROWDED_FIELD']:,}**\n"
        f"- `AMBIGUOUS_OR_INSUFFICIENT_DATA`: **{bc['AMBIGUOUS_OR_INSUFFICIENT_DATA']:,}**\n"
        f"- `GENUINE_AGN_OR_QSO_WITH_ASTROMETRIC_NOISE`: **{bc['GENUINE_AGN_OR_QSO_WITH_ASTROMETRIC_NOISE']:,}**\n"
        f"- `CONFIRMED_GALACTIC_FIELD_OR_PERIODIC_STAR`: **{bc['CONFIRMED_GALACTIC_FIELD_OR_PERIODIC_STAR']:,}**\n"
        f"- `CONFIRMED_GALACTIC_EXOTIC_OR_CV_INTERLOPER`: **{bc['CONFIRMED_GALACTIC_EXOTIC_OR_CV_INTERLOPER']:,}**\n"
    )
    REL_README_PATH.write_text(readme_text, encoding="utf-8")
    META_PATH.write_text(json.dumps(build_metadata(p1, p2), indent=2, ensure_ascii=False), encoding="utf-8")

    members = build_bundle_files() + [
        (REL_README_PATH, "README.md"),
        (META_PATH, "zenodo_metadata_v1.1.json"),
    ]
    for src, _ in members:
        if src.suffix in (".md", ".json"):
            audit_packaged_text(src)

    manifest_lines = [f"{sha256_file(src)}  {arc}" for src, arc in members]
    MANIFEST_PATH.write_text("\n".join(manifest_lines) + "\n", encoding="utf-8")

    with zipfile.ZipFile(ZIP_PATH, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for src, arc in members:
            zf.write(src, arcname=arc)
        zf.write(MANIFEST_PATH, arcname="MANIFEST_SHA256.txt")

    size_mb = ZIP_PATH.stat().st_size / (1024 * 1024)
    print(f"Release ZIP built OK: {ZIP_PATH.name} ({size_mb:.2f} MB, {len(members)} files, md5={md5_file(ZIP_PATH)})")
    print(f"Manifest saved: {MANIFEST_PATH.name} ({len(manifest_lines)} entries)")
    print(f"Metadata saved: {META_PATH.name}")


if __name__ == "__main__":
    main()
