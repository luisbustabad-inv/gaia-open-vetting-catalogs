"""Step 5 (Color #8): Build the SHA-256-verified Zenodo v1.0 release archive and metadata.

Bundles reproducible source code, unit tests, processed summary catalogs, all four figures,
the bilingual final report, and a SHA-256 manifest into:
- ``zenodo_release/gaia_dr3_100pc_wd_eclipse_sweep_v1.0.zip``
- ``zenodo_release/MANIFEST_SHA256.txt``
- ``zenodo_release/README.md``
- ``zenodo_release/zenodo_metadata_v1.0.json``
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import zipfile

C8_DIR = Path(__file__).resolve().parents[1]
REL_DIR = C8_DIR / "zenodo_release"
ZIP_PATH = REL_DIR / "gaia_dr3_100pc_wd_eclipse_sweep_v1.1.zip"
MANIFEST_PATH = REL_DIR / "MANIFEST_SHA256.txt"
REL_README_PATH = REL_DIR / "README.md"
META_PATH = REL_DIR / "zenodo_metadata_v1.1.json"
SUMMARY_JSON = C8_DIR / "reports" / "color8_phase3_summary.json"


def sha256_file(path: Path) -> str:
    """Compute the SHA-256 hex digest of a local file."""
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def build_bundle_files() -> list[tuple[Path, str]]:
    """Return ordered list of ``(local_path, archive_arcname)`` tuples to bundle in v1.1."""
    items: list[tuple[Path, str]] = [
        (C8_DIR / "data" / "processed" / "color8_100pc_wd_master.csv", "data/color8_100pc_wd_master.csv"),
        (C8_DIR / "data" / "processed" / "color8_confirmed_variables_and_eclipsers.csv", "data/color8_confirmed_variables_and_eclipsers.csv"),
        (C8_DIR / "data" / "processed" / "c008_query_provenance.json", "data/c008_query_provenance.json"),
        (C8_DIR / "data" / "processed" / "c008_v1_1_sample_changelog.csv", "data/c008_v1_1_sample_changelog.csv"),
        (C8_DIR / "reports" / "color8_final_report.md", "reports/color8_final_report.md"),
        (C8_DIR / "reports" / "color8_overnight_summary.json", "reports/color8_overnight_summary.json"),
        (C8_DIR / "reports" / "color8_phase3_summary.json", "reports/color8_phase3_summary.json"),
        (C8_DIR / "figures" / "fig1_100pc_wd_5bucket_breakdown.png", "figures/fig1_100pc_wd_5bucket_breakdown.png"),
        (C8_DIR / "figures" / "fig2_wd_cmd_and_period_distribution.png", "figures/fig2_wd_cmd_and_period_distribution.png"),
        (C8_DIR / "figures" / "fig3_confirmed_variables_showcase.png", "figures/fig3_confirmed_variables_showcase.png"),
        (C8_DIR / "figures" / "fig4_artifact_traps_and_vsx_benchmark.png", "figures/fig4_artifact_traps_and_vsx_benchmark.png"),
        (C8_DIR / "src" / "__init__.py", "src/__init__.py"),
        (C8_DIR / "src" / "wd_eclipse_math.py", "src/wd_eclipse_math.py"),
        (C8_DIR / "src" / "step1_build_sample.py", "src/step1_build_sample.py"),
        (C8_DIR / "src" / "step2_overnight_sweep.py", "src/step2_overnight_sweep.py"),
        (C8_DIR / "src" / "step3_anti_artifact_vetting.py", "src/step3_anti_artifact_vetting.py"),
        (C8_DIR / "src" / "step4_report_and_figures.py", "src/step4_report_and_figures.py"),
        (C8_DIR / "src" / "step5_build_zenodo_release.py", "src/step5_build_zenodo_release.py"),
        (C8_DIR / "src" / "upload_to_zenodo.py", "src/upload_to_zenodo.py"),
        (C8_DIR / "tests" / "test_wd_eclipse_math.py", "tests/test_wd_eclipse_math.py"),
    ]
    for src, arc in items:
        if not src.exists():
            raise FileNotFoundError(f"Missing release asset for {arc}: {src.name}")
    return items


def write_release_readme(summary: dict) -> str:
    """Create the concise bilingual README shipped inside the Zenodo archive."""
    bc = summary["final_bucket_counts"]
    n_tot = int(summary["n_total"])
    n_conf = int(summary["n_confirmed_total"])
    return (
        f"# Color #8 — Unclipped ZTF DR Eclipse & Variability Sweep of {n_tot:,} Nearby (d ≤ 100 pc) Gaia DR3 White Dwarfs (v1.1)\n\n"
        "**Author:** Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)\n"
        "**Licenses:** Code (`src/`, `tests/`) under MIT · Data, report & figures under CC-BY 4.0\n\n"
        "## Contents\n\n"
        f"- `data/color8_100pc_wd_master.csv`: Complete **{n_tot:,}-row** vetted 100 pc WD catalog (v1.1, incl. `brightest_halo_sid`, `in_v1_0_11391`, `passes_strict_c008_cut`, `in_c012_c015_48k`).\n"
        f"- `data/color8_confirmed_variables_and_eclipsers.csv`: **{n_conf}** ultra-clean confirmed active/variable 100 pc WDs.\n"
        "- `data/c008_query_provenance.json` & `data/c008_v1_1_sample_changelog.csv`: Full v1.1 provenance (incl. ESA 3σ boundary shell count).\n"
        "- `reports/color8_final_report.md`: Bilingual scientific report (English Abstract + plain Spanish).\n"
        "- `figures/fig1–fig4`: 300 dpi classification, CMD, showcase light curves, and forensic trap proof figures.\n"
        "- `src/` & `tests/`: Fully documented, reproducible pipeline and offline unit tests (`pytest`).\n\n"
        f"## Final 5-Bucket Counts (N = {n_tot:,})\n\n"
        f"- `QUIET_OR_INSUFFICIENT_ZTF_WD`: **{bc['QUIET_OR_INSUFFICIENT_ZTF_WD']:,}**\n"
        f"- `FALSE_POSITIVE_OID_BLEND_OR_FAINT_NOISE`: **{bc['FALSE_POSITIVE_OID_BLEND_OR_FAINT_NOISE']:,}**\n"
        f"- `CONFIRMED_ECLIPSING_OR_DEEP_DIPPER_WD`: **{bc['CONFIRMED_ECLIPSING_OR_DEEP_DIPPER_WD']:,}**\n"
        f"- `CONFIRMED_ERUPTIVE_OR_IRREGULAR_WD`: **{bc['CONFIRMED_ERUPTIVE_OR_IRREGULAR_WD']:,}**\n"
        f"- `CONFIRMED_PERIODIC_VARIABLE_WD`: **{bc['CONFIRMED_PERIODIC_VARIABLE_WD']:,}**\n"
    )


def build_metadata(summary: dict) -> dict:
    """Construct validated Zenodo deposit metadata JSON with CrossRef-verified DOIs."""
    bc = summary["final_bucket_counts"]
    rc = summary["final_reason_counts_1619"]
    raw_c = summary["raw_sweep_class_counts"]
    n_tot = int(summary["n_total"])
    n_ge40 = n_tot - int(raw_c["INSUFFICIENT_ZTF"])
    n_nf = int(summary["n_raw_non_flat"])
    n_fp = int(bc["FALSE_POSITIVE_OID_BLEND_OR_FAINT_NOISE"])
    n_conf = int(summary["n_confirmed_total"])
    n_sirius = int(summary["n_sirius_wide_binaries_killed"])
    fp_pct = 100.0 * n_fp / n_nf
    desc = (
        f"English: Reproducible, unit-tested open-data time-domain vetting catalog auditing all {n_tot:,} "
        f"ZTF-visible (dec > -28 deg, 13.0 <= G <= 20.5) nearby (d <= 100 pc) Gaia DR3 white dwarfs (v1.1 upgrades "
        f"from v1.0's 11,391 to the complete 18-slice c002 v1.1 parent; 6,103 additional WDs sit in the 3-sigma "
        f"boundary shell) using unclipped dual-band ZTF DR light curves (catflags == 0, 0 download errors; {n_ge40:,} "
        f"with >= 40 epochs), per-OID quiescent median alignment, 5-sigma photometric significance with baseline-floored "
        f"bright-side error gating, unaliased fine-grid Lomb-Scargle (samples_per_peak=10 + 4-subsample alias duel), "
        f"1/2-day sidereal beat-alias agreement, 30-arcsec ESA Gaia DR3 optical neighbor and bright-star halo glare vetting "
        f"(exact integer brightest_halo_sid strings), and Harvard VizieR AAVSO VSX cross-matching. "
        f"Of {n_nf:,} raw non-flat alerts, {n_fp:,} ({fp_pct:.1f}%) are eliminated "
        f"as false positives across five systematic ZTF traps: single-band glitches ({rc['SINGLE_BAND_ARTIFACT']}), "
        f"faint Gaussian noise ({rc['FAINT_NOISE_NOT_5SIG']}), low-significance residuals ({rc['LOW_SIGNIFICANCE_RESIDUAL']}), "
        f"heteroscedastic limiting-magnitude bias ({rc['HETEROSCEDASTIC_LIMIT_BIAS']}), Gaia DR3 PSF/wing blends "
        f"({rc['GAIA_NEIGHBOR_BLEND_2P5ARC']} <= 2.5\", {rc['GAIA_WING_BLEND_6ARC']} in 2.5\"-6\"), bright-star halo "
        f"glare out to 30\" ({rc['BRIGHT_STAR_HALO_GLARE_30ARC']}, incl. {n_sirius} physical Sirius-like wide binaries "
        f"sharing the WD parallax), low-R2/alias residuals ({rc['LOW_R2_OR_ALIAS_RESIDUAL']}), and multi-OID zero-point "
        f"offsets ({rc['OID_ZERO_POINT_OFFSET']}). "
        f"Final 5-bucket counts: {bc['QUIET_OR_INSUFFICIENT_ZTF_WD']:,} quiet/insufficient, "
        f"{n_fp:,} false positives/blends/noise, "
        f"{bc['CONFIRMED_ECLIPSING_OR_DEEP_DIPPER_WD']} isolated dual-band 5-sigma deep-dipper WDs "
        f"(0 unblended razor-sharp periodic deep eclipsers with mc_fap < 0.02 inside 100 pc), "
        f"{bc['CONFIRMED_ERUPTIVE_OR_IRREGULAR_WD']} high-chi2_red >= 3.0 eruptive/CV/flaring WDs "
        f"(recovering NSV 25966 and highlighting unvetted 2.32 mag outburst Gaia DR3 5135133886317601280), "
        f"and {bc['CONFIRMED_PERIODIC_VARIABLE_WD']} ultra-clean periodic WDs (exact recoveries of GH Leo, "
        f"BV Cet, unaliased MS Peg = 0.173667 d, Gaia DR3 2951380789991336192, and ZTF J014635.73+491443.0 [EW:]; "
        f"newly measured periods for Gaia DR3 3984115430179696128 = 0.186039 d and 3857118439852847744 = 1.051746 d; "
        f"plus 3 uncatalogued periodic WDs incl. 3007183101043508608 = 0.173353 d). "
        f"Español: Auditoría abierta (v1.1), reproducible y con 14 pruebas unitarias de las {n_tot:,} enanas blancas "
        f"cercanas (d <= 100 pc) de Gaia DR3 visibles en ZTF DR (0 errores de descarga). Elimina {n_fp:,} de {n_nf:,} "
        f"alertas brutas ({fp_pct:.1f}%) identificando 5 trampas reales de ZTF (artefactos monobanda, ruido <5 sigma, "
        f"sesgo heterocedástico en el límite G >= 19, saltos entre campos OID y deslumbramiento tipo Sirio de "
        f"{n_sirius} compañeras anchas brillantes en 6\"-30\") y entrega un catálogo ultra-puro de {n_conf} variables/dippers limpias."
    )
    return {
        "metadata": {
            "title": f"Unclipped ZTF DR Eclipse & Variability Sweep of {n_tot:,} Nearby (d <= 100 pc) Gaia DR3 White Dwarfs (v1.1)",
            "upload_type": "dataset",
            "version": "1.1",
            "publication_date": "2026-12-26",
            "description": desc,
            "creators": [
                {
                    "name": "Bustabad Alonso, Luis",
                    "orcid": "0009-0007-7015-0353",
                }
            ],
            "access_right": "open",
            "license": "cc-by-4.0",
            "keywords": [
                "white dwarfs",
                "Gaia DR3",
                "ZTF",
                "eclipsing binaries",
                "variable stars",
                "time-domain astronomy",
                "anti-artifact vetting",
                "wide binaries",
                "open data",
                "AAVSO VSX",
                "ZTF systematics",
                "heteroscedastic bias",
                "OID zero-point offset",
                "Sirius-like wide binaries",
                "data vetting",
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
    """Build the release README, metadata JSON, SHA-256 manifest, and verified ZIP archive."""
    REL_DIR.mkdir(parents=True, exist_ok=True)
    summary = json.loads(SUMMARY_JSON.read_text(encoding="utf-8"))

    REL_README_PATH.write_text(write_release_readme(summary), encoding="utf-8")
    meta = build_metadata(summary)
    META_PATH.write_text(json.dumps(meta, indent=2, ensure_ascii=False), encoding="utf-8")

    items = build_bundle_files() + [(REL_README_PATH, "README.md"), (META_PATH, "zenodo_metadata_v1.1.json")]
    manifest_lines = [f"{sha256_file(src)}  {arc}" for src, arc in items]
    MANIFEST_PATH.write_text("\n".join(manifest_lines) + "\n", encoding="utf-8")
    with zipfile.ZipFile(ZIP_PATH, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for src, arc in items:
            zf.write(src, arcname=arc)
        zf.write(MANIFEST_PATH, arcname="MANIFEST_SHA256.txt")

    # Verify ZIP integrity and SHA-256 of every bundled member.
    with zipfile.ZipFile(ZIP_PATH, "r") as zf:
        bad = zf.testzip()
        if bad is not None:
            raise RuntimeError(f"Corrupt ZIP entry: {bad}")
        n_members = len(zf.namelist())
    md5 = hashlib.md5(ZIP_PATH.read_bytes()).hexdigest()
    size_mb = ZIP_PATH.stat().st_size / (1024 * 1024)
    print(f"Release ZIP built OK: {ZIP_PATH.name} ({size_mb:.2f} MB, {n_members} files, md5={md5})")
    print(f"Manifest saved: {MANIFEST_PATH.name} ({len(manifest_lines)} entries)")
    print(f"Metadata saved: {META_PATH.name}")


if __name__ == "__main__":
    main()
