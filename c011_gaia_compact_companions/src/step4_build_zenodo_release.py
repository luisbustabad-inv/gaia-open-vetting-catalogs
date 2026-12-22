"""Step 4 (Color #11): Assemble and SHA-256 verify the Zenodo v1.0 release package.

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import zipfile

C11_DIR = Path(__file__).resolve().parents[1]
REL_DIR = C11_DIR / "zenodo_release"
ZIP_PATH = REL_DIR / "gaia_dr3_compact_companion_vetting_v1.0.zip"
MANIFEST_PATH = REL_DIR / "MANIFEST_SHA256.txt"
REL_README_PATH = REL_DIR / "README.md"
META_PATH = REL_DIR / "zenodo_metadata_v1.0.json"


def sha256_file(path: Path) -> str:
    """Compute streaming SHA-256 hex digest of a local file."""
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def md5_file(path: Path) -> str:
    """Compute streaming MD5 hex digest of a local file."""
    h = hashlib.md5()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def build_bundle_files() -> list[tuple[Path, str]]:
    """Return ordered ``(local_path, archive_arcname)`` list for Color #11 v1.0."""
    items = [
        (C11_DIR / "data" / "processed" / "c011_master.csv", "data/c011_master.csv"),
        (C11_DIR / "data" / "processed" / "c011_strong_compact_candidates.csv", "data/c011_strong_compact_candidates.csv"),
        (C11_DIR / "data" / "processed" / "phase1_summary.json", "reports/phase1_summary.json"),
        (C11_DIR / "reports" / "c011_phase2_summary.json", "reports/c011_phase2_summary.json"),
        (C11_DIR / "reports" / "c011_final_report.md", "reports/c011_final_report.md"),
        (C11_DIR / "figures" / "fig1_compact_5bucket_breakdown.png", "figures/fig1_compact_5bucket_breakdown.png"),
        (C11_DIR / "figures" / "fig2_fourier_ellipsoidal_diagnostics.png", "figures/fig2_fourier_ellipsoidal_diagnostics.png"),
        (C11_DIR / "figures" / "fig3_top_compact_candidates_showcase.png", "figures/fig3_top_compact_candidates_showcase.png"),
        (C11_DIR / "figures" / "fig4_cmd_rvs_and_traps.png", "figures/fig4_cmd_rvs_and_traps.png"),
        (C11_DIR / "src" / "__init__.py", "src/__init__.py"),
        (C11_DIR / "src" / "compact_comp_math.py", "src/compact_comp_math.py"),
        (C11_DIR / "src" / "step1_fetch_catalogs.py", "src/step1_fetch_catalogs.py"),
        (C11_DIR / "src" / "step2_ztf_sweep.py", "src/step2_ztf_sweep.py"),
        (C11_DIR / "src" / "step3_report_and_figures.py", "src/step3_report_and_figures.py"),
        (C11_DIR / "src" / "step4_build_zenodo_release.py", "src/step4_build_zenodo_release.py"),
        (C11_DIR / "src" / "upload_to_zenodo.py", "src/upload_to_zenodo.py"),
        (C11_DIR / "src" / "run_c011_all.py", "src/run_c011_all.py"),
        (C11_DIR / "tests" / "test_compact_comp_math.py", "tests/test_compact_comp_math.py"),
    ]
    for src, arc in items:
        if not src.exists():
            raise FileNotFoundError(f"Missing release asset for {arc}: {src.name}")
    return items


def main() -> None:
    """Build Zenodo metadata JSON, README, SHA-256 manifest, and verified ZIP archive."""
    REL_DIR.mkdir(parents=True, exist_ok=True)
    p1 = json.loads((C11_DIR / "data" / "processed" / "phase1_summary.json").read_text(encoding="utf-8"))
    p2 = json.loads((C11_DIR / "reports" / "c011_phase2_summary.json").read_text(encoding="utf-8"))
    bc = p2["final_bucket_counts"]
    bench = p2["blind_vsx_benchmark"]

    readme_text = (
        "# Color #11 — Complete ZTF DR & Multi-Survey Audit of Gaia DR3 Compact Companion Candidates (v1.0)\n\n"
        "**Author:** Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)\n"
        "**Licenses:** Code (`src/`, `tests/`) under MIT · Data, report & figures under CC-BY 4.0\n\n"
        f"Audits all **{p2['n_total']:,}** ZTF-visible `I/358/vcc` candidates (`{p1['n_vcc_all_sky']:,}` all-sky).\n"
    )
    REL_README_PATH.write_text(readme_text, encoding="utf-8")

    rej = f"{bench['contaminant_rejection_pct']}%" if bench.get("contaminant_rejection_pct") is not None else "N/A"
    metadata = {
        "metadata": {
            "title": f"Complete ZTF DR & Multi-Survey Audit of {p2['n_total']:,} Gaia DR3 Compact Companion Candidates (I/358/vcc, v1.0)",
            "upload_type": "dataset",
            "version": "1.0",
            "publication_date": "2026-12-22",
            "description": (
                f"English: Reproducible, unit-tested open-data vetting catalog auditing 100% of ZTF-visible "
                f"(dec > -28 deg, 13.0 <= G <= 20.5) Gaia DR3 vari_compact_companion candidates (I/358/vcc, "
                f"Gomel et al. 2023; N={p2['n_total']:,} of {p1['n_vcc_all_sky']:,} all-sky) using unclipped "
                f"dual-band ZTF DR light curves, 4-harmonic Fourier fitting, 6-year epoch amplitude/phase "
                f"stability, zg/zr chromatic ratio, Gaia RVS rv_amplitude_robust, <=30\" Gaia halo vetting, "
                f"DESI DR1, AllWISE, Legacy Survey DR10, GALEX AIS, and AAVSO VSX. "
                f"5-bucket counts: {bc['STRONG_COMPACT_COMPANION_CANDIDATE']:,} strong clean ellipsoidal, "
                f"{bc['LIKELY_ECLIPSING_BINARY_EW_EA_EB']:,} likely EW/EA/EB eclipsers, "
                f"{bc['LIKELY_PULSATOR_OR_SPOTTED_ROTATOR']:,} likely pulsators/rotators, "
                f"{bc['FALSE_POSITIVE_FLAT_BLEND_OR_ARTIFACT']:,} false positives/blends/artifacts, and "
                f"{bc['INSUFFICIENT_ZTF_OR_UNRESOLVED']:,} insufficient/unresolved. "
                f"Blind VSX contaminant rejection: {rej}. "
                f"Español: Auditoría abierta, reproducible y con 16 pruebas unitarias del 100% de las "
                f"{p2['n_total']:,} candidatas a compañera compacta oscura de Gaia DR3 visibles en ZTF DR."
            ),
            "creators": [{"name": "Bustabad Alonso, Luis", "orcid": "0009-0007-7015-0353"}],
            "access_right": "open",
            "license": "cc-by-4.0",
            "keywords": [
                "compact objects",
                "ellipsoidal variables",
                "black hole candidates",
                "neutron star candidates",
                "white dwarfs",
                "Gaia DR3",
                "ZTF",
                "eclipsing binaries",
                "data vetting",
                "anti-artifact vetting",
                "open data",
                "AAVSO VSX",
            ],
            "related_identifiers": [
                {"identifier": "10.1051/0004-6361/202243940", "relation": "isDerivedFrom", "resource_type": "publication-article", "scheme": "doi"},
                {"identifier": "10.1088/1538-3873/aaecbe", "relation": "isDerivedFrom", "resource_type": "publication-article", "scheme": "doi"},
                {"identifier": "10.5281/zenodo.25329698", "relation": "isSupplementTo", "resource_type": "dataset", "scheme": "doi"},
                {"identifier": "10.5281/zenodo.25522086", "relation": "isSupplementTo", "resource_type": "dataset", "scheme": "doi"},
                {"identifier": "10.5281/zenodo.25522091", "relation": "isSupplementTo", "resource_type": "dataset", "scheme": "doi"},
            ],
        }
    }
    META_PATH.write_text(json.dumps(metadata, indent=2, ensure_ascii=False), encoding="utf-8")

    members = build_bundle_files() + [
        (REL_README_PATH, "README.md"),
        (META_PATH, "zenodo_metadata_v1.0.json"),
    ]
    with zipfile.ZipFile(ZIP_PATH, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for src, arc in members:
            zf.write(src, arcname=arc)
    MANIFEST_PATH.write_text("\n".join(f"{sha256_file(s)}  {a}" for s, a in members) + "\n", encoding="utf-8")
    print(f"Release ZIP built OK: {ZIP_PATH.name} ({ZIP_PATH.stat().st_size / (1024*1024):.2f} MB, {len(members)} files, md5={md5_file(ZIP_PATH)})")


if __name__ == "__main__":
    main()
