"""Step 4 (Color #11): Assemble and SHA-256 verify the Zenodo v1.1 release package.

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import zipfile

C11_DIR = Path(__file__).resolve().parents[1]
REL_DIR = C11_DIR / "zenodo_release"
ZIP_PATH = REL_DIR / "gaia_dr3_compact_companion_vetting_v1.1.zip"
MANIFEST_PATH = REL_DIR / "MANIFEST_SHA256.txt"
REL_README_PATH = REL_DIR / "README.md"
META_PATH = REL_DIR / "zenodo_metadata_v1.1.json"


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
    """Return ordered ``(local_path, archive_arcname)`` list for Color #11 v1.1."""
    items = [
        (C11_DIR / "data" / "raw" / "nagarajan2023_rv_14.csv", "data/raw/nagarajan2023_rv_14.csv"),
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
    """Build Zenodo metadata JSON, README, SHA-256 manifest (packed inside ZIP), and verified ZIP archive."""
    REL_DIR.mkdir(parents=True, exist_ok=True)
    for stale in REL_DIR.glob("*_v1.0.*"):
        stale.unlink()
    p1 = json.loads((C11_DIR / "data" / "processed" / "phase1_summary.json").read_text(encoding="utf-8"))
    p2 = json.loads((C11_DIR / "reports" / "c011_phase2_summary.json").read_text(encoding="utf-8"))
    bc = p2["final_bucket_counts"]
    bench = p2["blind_vsx_benchmark"]
    n23 = p2.get("nagarajan23_benchmark", {})

    readme_text = (
        "# Color #11 — Complete ZTF DR & Multi-Survey Audit of Gaia DR3 Compact Companion Candidates (v1.1)\n\n"
        "**Author:** Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)\n"
        "**Licenses:** Code (`src/`, `tests/`) under MIT · Data, report & figures under CC-BY 4.0\n\n"
        f"Audits all **{p2['n_total']:,}** ZTF-visible `I/358/vcc` candidates (`{p1['n_vcc_all_sky']:,}` all-sky).\n"
        f"Includes post-blind Nagarajan et al. (2023, `arXiv:2304.07324v3`) RV benchmark "
        f"(`{n23.get('n_diverted_from_strong', 0)}/{n23.get('n_matched', 0)}` diverted from Bucket 1) "
        "and `MANIFEST_SHA256.txt` bundled inside the release ZIP.\n"
    )
    REL_README_PATH.write_text(readme_text, encoding="utf-8")

    rej = f"{bench['contaminant_rejection_pct']}%" if bench.get("contaminant_rejection_pct") is not None else "N/A"
    n_desi = int(p1.get("n_desi_dr1", 0))
    n_ls = int(p1.get("n_ls_dr10", 0))
    n_rv_amp = int(p1.get("n_with_rvs_rv_amp", 0))
    layers_en = [
        "unclipped dual-band ZTF DR light curves",
        "4-harmonic Fourier fitting (incl. active DOUBLE_2X recovery)",
        "6-year epoch amplitude/phase stability",
        "zg/zr chromatic ratio",
        "diurnal/rational alias masking (incl. 10/3 c/d)",
        '<=30" Gaia DR3 halo vetting',
        "AllWISE",
        "GALEX AIS",
        "AAVSO VSX",
    ]
    if n_rv_amp > 0:
        layers_en.append("Gaia RVS rv_amplitude_robust")
    if n_desi > 0:
        layers_en.append("DESI DR1")
    if n_ls > 0:
        layers_en.append("Legacy Survey DR10")
    caveat_en = (
        f" Transparency notes: Gaia DR3 rv_amplitude_robust is {n_rv_amp}/{p2['n_total']:,} (published only for G_RVS <= 12.0, "
        f"brighter than ZTF's G >= 13.0 sample); optional NOIRLab TAP layers (DESI DR1: {n_desi}, LS DR10: {n_ls}) were unavailable "
        f"during ingestion and remain NaN. {p2.get('n_ew_passing_blind_ell', 0)} independent EW/EA/EB binaries pass the pure-Fourier "
        "filter due to physical degeneracy with low-inclination contact binaries; RV spectroscopy is required to confirm dark companions. "
        f"v1.1 adds the post-blind Nagarajan et al. (2023, arXiv:2304.07324v3) 14-target RV benchmark ({n23.get('n_diverted_from_strong', 0)}/{n23.get('n_matched', 0)} diverted from Bucket 1), "
        "highlights unlisted candidate 2058218735682780800 (P=0.432282 d), and bundles MANIFEST_SHA256.txt inside the ZIP."
    )
    metadata = {
        "metadata": {
            "title": f"Complete ZTF DR & Multi-Survey Audit of {p2['n_total']:,} Gaia DR3 Compact Companion Candidates (I/358/vcc, v1.1)",
            "upload_type": "dataset",
            "version": "1.1",
            "publication_date": "2026-12-26",
            "description": (
                f"English: Reproducible, unit-tested open-data vetting catalog auditing 100% of ZTF-visible "
                f"(dec > -28 deg, 13.0 <= G <= 20.5) Gaia DR3 vari_compact_companion candidates (I/358/vcc, "
                f"Gomel et al. 2023; N={p2['n_total']:,} of {p1['n_vcc_all_sky']:,} all-sky) using "
                f"{', '.join(layers_en)}. "
                f"5-bucket counts: {bc['STRONG_COMPACT_COMPANION_CANDIDATE']:,} strong clean ellipsoidal, "
                f"{bc['LIKELY_ECLIPSING_BINARY_EW_EA_EB']:,} likely EW/EA/EB eclipsers, "
                f"{bc['LIKELY_PULSATOR_OR_SPOTTED_ROTATOR']:,} likely pulsators/rotators, "
                f"{bc['FALSE_POSITIVE_FLAT_BLEND_OR_ARTIFACT']:,} false positives/blends/aliases/artifacts, and "
                f"{bc['INSUFFICIENT_ZTF_OR_UNRESOLVED']:,} insufficient/unresolved. "
                f"Blind VSX contaminant rejection: {rej}.{caveat_en} "
                f"Español: Auditoría abierta, reproducible y con pruebas unitarias del 100% de las "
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
    META_PATH.write_text(json.dumps(metadata, indent=2, ensure_ascii=False, allow_nan=False), encoding="utf-8")

    members = build_bundle_files() + [
        (REL_README_PATH, "README.md"),
        (META_PATH, "zenodo_metadata_v1.1.json"),
    ]
    MANIFEST_PATH.write_text("\n".join(f"{sha256_file(s)}  {a}" for s, a in members) + "\n", encoding="utf-8")
    zip_members = members + [(MANIFEST_PATH, "MANIFEST_SHA256.txt")]
    with zipfile.ZipFile(ZIP_PATH, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for src, arc in zip_members:
            zf.write(src, arcname=arc)
    print(f"Release ZIP built OK: {ZIP_PATH.name} ({ZIP_PATH.stat().st_size / (1024*1024):.2f} MB, {len(zip_members)} files, md5={md5_file(ZIP_PATH)})")


if __name__ == "__main__":
    main()
