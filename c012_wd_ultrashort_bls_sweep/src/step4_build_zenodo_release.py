"""Step 4 (Color #12): Build SHA-256 verified Zenodo release ZIP and metadata JSON (v1.1).

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import zipfile

C12_DIR = Path(__file__).resolve().parents[1]
REL_DIR = C12_DIR / "zenodo_release"
ZIP_NAME = "gaia_dr3_200pc_wd_ultrashort_bls_v1.1.zip"


def _sha256_file(path: Path) -> str:
    """Return hex SHA-256 digest of a file."""
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _md5_file(path: Path) -> str:
    """Return hex MD5 digest of a file."""
    h = hashlib.md5()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    """Assemble ``gaia_dr3_200pc_wd_ultrashort_bls_v1.1.zip`` with manifest and metadata."""
    REL_DIR.mkdir(parents=True, exist_ok=True)
    for stale in REL_DIR.glob("*_v1.0.*"):
        stale.unlink()
    p2 = json.loads((C12_DIR / "reports" / "c012_phase2_summary.json").read_text(encoding="utf-8"))

    rel_readme = [
        "# Blind Ultra-Short BLS/RFFT/LS Sweep of 0–200 pc Gaia DR3 White Dwarfs (v1.1)",
        "",
        f"Searched **{p2['n_total_searched']:,}** cached Gaia DR3 white dwarfs within 200 pc (`n_ztf >= 60`) across three homoscedastic period-finding engines (1-min harmonic RFFT + dense ultra-short Cython BLS + fast-NFFT high-freq Lomb–Scargle).",
        "",
        "- Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)",
        "- License: CC-BY 4.0 (data, figures, reports) / MIT (code, tests)",
    ]
    (REL_DIR / "README.md").write_text("\n".join(rel_readme) + "\n", encoding="utf-8")

    bc = p2["final_bucket_counts"]
    meta = {
        "metadata": {
            "title": "Blind Sub-Day & Ultra-Short-Period BLS, Harmonic-RFFT, and Lomb-Scargle Sweep of 0-200 pc Gaia DR3 White Dwarfs in ZTF DR (v1.1)",
            "upload_type": "dataset",
            "version": "1.1",
            "publication_date": "2026-12-26",
            "description": (
                f"Reproducible open-data catalog from a 100% local three-engine blind search for sub-day and ultra-short-period white dwarf eclipses, "
                f"planetary transits, and short-period pulsators/rotators (P = 2 min to 24 h; Engine 2 dense BLS 105,000 periods on 5 min-3 h, "
                f"Engine 1 harmonic RFFT on 5 min-5 d, Engine 3 high-freq Lomb-Scargle 250,000 frequencies on 2 min-6 h with Baluev log10(FAP) < -6.0 "
                f"and +/-3.5 c/d refinement) across all {p2['n_total_searched']:,} cached 0-200 pc Gaia DR3 white dwarfs (n_ztf >= 60) from Colors #8 and #9, "
                f"with real Gaia DR3 proper-motion epoch propagation (pmra, pmdec). Using homoscedastic quiescent noise weighting to defeat the "
                f"1/magerr^2 deep-eclipse down-weighting trap, n_in_eclipse >= 4 dual-band gating, leave-one-night-out (snr_lono) glint rejection, "
                f"rational/diurnal/lunar alias masking (incl. 1/6 f_sid and 10/3 c/d), GAVO Gaia DR3 <=30\" halo vetting (0 self-matches), and "
                f"J2000-propagated Harvard VizieR AAVSO VSX cross-matching: {bc.get('CONFIRMED_OR_STRONG_ULTRASHORT_ECLIPSER', 0)} strong eclipsers, "
                f"{bc.get('CANDIDATE_SHALLOW_TRANSIT_OR_ECLIPSER', 0)} candidate shallow transits/eclipsers, "
                f"{bc.get('CONFIRMED_SHORT_PERIOD_PULSATOR_OR_ELLIPSOIDAL', 0)} ironclad short-period pulsators/rotators (Baluev FAP < 1e-6), "
                f"{bc.get('FALSE_POSITIVE_ALIAS_BLEND_OR_SINGLE_NIGHT', 0)} rejected aliases/blends/FAP/single-night FPs, and "
                f"{bc.get('QUIET_NO_ULTRASHORT_DETECTION', 0)} quiet WDs ({p2['n_rescued_from_prev_quiet']} clean detections rescued from prior QUIET WDs). "
                f"v1.1 adds c012_selection_provenance.json and passes_c008_v1_0_strict_adql flags ({p2.get('n_fail_c008_v1_0_strict_adql', 265)} query-sensitive c008 rows), "
                "documents ZTFJ0301+5739 (461065632581058816, SDE=7.315<8.5), SDSS J142430.40+440559.2 (2x degeneracy), WDJ084055.72+130329.58 (half-series watch), and confirms step6 uses IRSA ZTF DR (not SNAD)."
            ),
            "creators": [
                {
                    "name": "Bustabad Alonso, Luis",
                    "orcid": "0009-0007-7015-0353",
                }
            ],
            "access_right": "open",
            "license": "cc-by-4.0",
            "keywords": [
                "Gaia DR3",
                "ZTF",
                "white dwarfs",
                "Box Least Squares",
                "ultrashort eclipsing binaries",
                "planetary transits",
                "ZZ Ceti",
                "LISA verification binaries",
                "open data",
            ],
            "related_identifiers": [
                {
                    "identifier": "10.5281/zenodo.25522074",
                    "relation": "isDerivedFrom",
                    "resource_type": "dataset",
                    "scheme": "doi",
                },
                {
                    "identifier": "10.5281/zenodo.25522086",
                    "relation": "isDerivedFrom",
                    "resource_type": "dataset",
                    "scheme": "doi",
                },
                {
                    "identifier": "https://github.com/luisbustabad-inv/gaia-open-vetting-catalogs",
                    "relation": "isSupplementedBy",
                    "resource_type": "software",
                },
            ],
        }
    }
    meta_path = REL_DIR / "zenodo_metadata_v1.1.json"
    meta_path.write_text(json.dumps(meta, indent=2, allow_nan=False), encoding="utf-8")

    files_to_pack = [
        C12_DIR / "README.md",
        C12_DIR / "data" / "processed" / "phase1_summary.json",
        C12_DIR / "data" / "processed" / "c012_selection_provenance.json",
        C12_DIR / "data" / "processed" / "c012_full_48k_metrics.csv",
        C12_DIR / "data" / "processed" / "c012_candidates_master.csv",
        C12_DIR / "data" / "processed" / "c012_top_ultrashort_candidates.csv",
        C12_DIR / "reports" / "c012_phase2_summary.json",
        C12_DIR / "reports" / "c012_final_report.md",
        C12_DIR / "figures" / "fig1_c012_5bucket_and_rescues.png",
        C12_DIR / "figures" / "fig2_bls_snr_sde_and_lono.png",
        C12_DIR / "figures" / "fig3_top_ultrashort_phase_gallery.png",
        C12_DIR / "figures" / "fig4_wd_cmd_and_period_hist.png",
        C12_DIR / "src" / "__init__.py",
        C12_DIR / "src" / "wd_bls_math.py",
        C12_DIR / "src" / "step1_prepare_parent_index.py",
        C12_DIR / "src" / "step2_parallel_bls_sweep.py",
        C12_DIR / "src" / "step3_report_and_figures.py",
        C12_DIR / "src" / "step4_build_zenodo_release.py",
        C12_DIR / "src" / "upload_to_zenodo.py",
        C12_DIR / "src" / "run_c012_all.py",
        C12_DIR / "tests" / "test_wd_bls_math.py",
        REL_DIR / "README.md",
        meta_path,
    ]
    existing = [p for p in files_to_pack if p.exists()]
    manifest_lines = [f"{_sha256_file(p)}  {p.relative_to(C12_DIR).as_posix()}" for p in existing]
    manifest_path = REL_DIR / "MANIFEST_SHA256.txt"
    manifest_path.write_text("\n".join(manifest_lines) + "\n", encoding="utf-8")
    existing.append(manifest_path)

    zip_path = REL_DIR / ZIP_NAME
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for p in existing:
            zf.write(p, arcname=p.relative_to(C12_DIR).as_posix())
    print(
        f"Release ZIP built OK: {ZIP_NAME} ({zip_path.stat().st_size / (1024*1024):.2f} MB, "
        f"{len(existing)} files, md5={_md5_file(zip_path)})",
        flush=True,
    )


if __name__ == "__main__":
    main()
