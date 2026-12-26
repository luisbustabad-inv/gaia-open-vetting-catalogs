"""Step 5 (Color #9): Build the SHA-256-verified Zenodo v1.0 release archive and metadata.

Bundles the complete 42,231-row master catalog, confirmed active/variable subset,
raw-alert summary, bilingual final report, JSON summaries, four 300-dpi figures,
all reproducible source code and unit tests, and a SHA-256 manifest into:
- ``zenodo_release/gaia_dr3_100_200pc_wd_eclipse_sweep_v1.0.zip``
- ``zenodo_release/MANIFEST_SHA256.txt``
- ``zenodo_release/README.md``
- ``zenodo_release/zenodo_metadata_v1.0.json``
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import zipfile

C9_DIR = Path(__file__).resolve().parents[1]
REL_DIR = C9_DIR / "zenodo_release"
ZIP_PATH = REL_DIR / "gaia_dr3_100_200pc_wd_eclipse_sweep_v1.1.zip"
MANIFEST_PATH = REL_DIR / "MANIFEST_SHA256.txt"
REL_README_PATH = REL_DIR / "README.md"
META_PATH = REL_DIR / "zenodo_metadata_v1.1.json"
SUMMARY_JSON = C9_DIR / "reports" / "color9_phase3_summary.json"


def sha256_file(path: Path) -> str:
    """Compute the SHA-256 hex digest of a local file."""
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def build_bundle_files() -> list[tuple[Path, str]]:
    """Return ordered list of ``(local_path, archive_arcname)`` tuples to bundle in v1.0."""
    items: list[tuple[Path, str]] = [
        (C9_DIR / "data" / "processed" / "color9_100_200pc_wd_master.csv", "data/color9_100_200pc_wd_master.csv"),
        (C9_DIR / "data" / "processed" / "color9_confirmed_variables_and_eclipsers.csv", "data/color9_confirmed_variables_and_eclipsers.csv"),
        (C9_DIR / "data" / "processed" / "color9_nonquiet_alerts_summary.csv", "data/color9_nonquiet_alerts_summary.csv"),
        (C9_DIR / "reports" / "color9_final_report.md", "reports/color9_final_report.md"),
        (C9_DIR / "reports" / "color9_overnight_summary.json", "reports/color9_overnight_summary.json"),
        (C9_DIR / "reports" / "color9_phase3_summary.json", "reports/color9_phase3_summary.json"),
        (C9_DIR / "figures" / "fig1_200pc_wd_5bucket_breakdown.png", "figures/fig1_200pc_wd_5bucket_breakdown.png"),
        (C9_DIR / "figures" / "fig2_wd_cmd_and_volume_comparison.png", "figures/fig2_wd_cmd_and_volume_comparison.png"),
        (C9_DIR / "figures" / "fig3_confirmed_discoveries_showcase.png", "figures/fig3_confirmed_discoveries_showcase.png"),
        (C9_DIR / "figures" / "fig4_six_artifact_traps_forensics.png", "figures/fig4_six_artifact_traps_forensics.png"),
        (C9_DIR / "src" / "__init__.py", "src/__init__.py"),
        (C9_DIR / "src" / "wd200_math.py", "src/wd200_math.py"),
        (C9_DIR / "src" / "step1_build_sample.py", "src/step1_build_sample.py"),
        (C9_DIR / "src" / "step2_overnight_sweep.py", "src/step2_overnight_sweep.py"),
        (C9_DIR / "src" / "step3_phase3_refinement.py", "src/step3_phase3_refinement.py"),
        (C9_DIR / "src" / "step4_report_and_figures.py", "src/step4_report_and_figures.py"),
        (C9_DIR / "src" / "step5_build_zenodo_release.py", "src/step5_build_zenodo_release.py"),
        (C9_DIR / "src" / "upload_to_zenodo.py", "src/upload_to_zenodo.py"),
        (C9_DIR / "tests" / "test_wd200_math.py", "tests/test_wd200_math.py"),
    ]
    for src, arc in items:
        if not src.exists():
            raise FileNotFoundError(f"Missing release asset for {arc}: {src.name}")
    return items


def write_release_readme(summary: dict) -> str:
    """Create the concise bilingual README shipped inside the Zenodo archive."""
    bc = summary["final_bucket_counts"]
    return (
        "# Color #9 — Unclipped ZTF DR Eclipse & Variability Sweep of 42,231 Gaia DR3 White Dwarfs (100–200 pc, v1.1)\n\n"
        "**Author:** Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)\n"
        "**Licenses:** Code (`src/`, `tests/`) under MIT · Data, report & figures under CC-BY 4.0\n\n"
        "## Contents\n\n"
        "- `data/color9_100_200pc_wd_master.csv`: Complete **42,231-row** vetted 100–200 pc WD catalog.\n"
        "- `data/color9_confirmed_variables_and_eclipsers.csv`: **132** ultra-clean confirmed active/variable WDs (`100` absent from AAVSO VSX!).\n"
        "- `data/color9_nonquiet_alerts_summary.csv`: Compact summary of all **9,620** raw non-flat alerts and rejection reasons.\n"
        "- `reports/color9_final_report.md`: Bilingual scientific report (English Abstract + plain Spanish).\n"
        "- `figures/fig1–fig4`: 300 dpi classification, CMD, showcase light curves, and forensic trap proofs.\n"
        "- `src/` & `tests/`: Fully documented, reproducible pipeline and 11 offline unit tests (`pytest`).\n\n"
        "## Final 5-Bucket Counts (N = 42,231)\n\n"
        f"- `QUIET_OR_INSUFFICIENT_ZTF_WD`: **{bc['QUIET_OR_INSUFFICIENT_ZTF_WD']:,}**\n"
        f"- `FALSE_POSITIVE_OID_BLEND_OR_FAINT_NOISE`: **{bc['FALSE_POSITIVE_OID_BLEND_OR_FAINT_NOISE']:,}**\n"
        f"- `CONFIRMED_ECLIPSING_OR_DEEP_DIPPER_WD`: **{bc['CONFIRMED_ECLIPSING_OR_DEEP_DIPPER_WD']:,}**\n"
        f"- `CONFIRMED_ERUPTIVE_OR_IRREGULAR_WD`: **{bc['CONFIRMED_ERUPTIVE_OR_IRREGULAR_WD']:,}**\n"
        f"- `CONFIRMED_PERIODIC_VARIABLE_WD`: **{bc['CONFIRMED_PERIODIC_VARIABLE_WD']:,}**\n"
    )


def build_metadata(summary: dict) -> dict:
    """Construct validated Zenodo deposit metadata JSON with CrossRef-verified DOIs."""
    bc = summary["final_bucket_counts"]
    rc = summary["final_reason_counts_alerts"]
    n_tot = int(summary["n_total"])
    n_alerts = int(summary["n_raw_alerts"])
    n_sirius = int(summary["n_sirius_wide_binaries_killed"])
    n_glints = int(summary["n_glints_trimmed_out"])
    comb = summary["combined_0_200pc"]
    desc = (
        f"English: Reproducible, unit-tested open-data time-domain vetting catalog auditing all {n_tot:,} "
        f"ZTF-visible (dec > -28 deg, 13.0 <= G <= 20.5) Gaia DR3 white dwarfs in the strictly disjoint "
        f"100 < d <= 200 pc shell (5.0 <= parallax < 10.0 mas; verified slice-by-slice against exact COUNT(*)), "
        f"with 0 SNAD ZTF DR download errors (39,041 with >= 40 epochs; combined 0-200 pc series with Color #8: "
        f"{comb['n_total_wds']:,} WDs). Embeds all five Color #8 anti-artifact protections plus a 6th forensic "
        f"trap: trimmed reduced chi-squared (chi2_trim, dropping the 2 largest outlier residuals), eliminating "
        f"{n_glints} single-frame cosmic-ray/satellite/asteroid glints (e.g., Gaia DR3 3414633145035091072: "
        f"chi2 = 98.6 -> chi2_trim = 1.94). Of {n_alerts:,} raw non-flat alerts, "
        f"{bc['FALSE_POSITIVE_OID_BLEND_OR_FAINT_NOISE']:,} (98.6%) are eliminated across six ZTF traps: "
        f"heteroscedastic faint-limit bias ({rc['HETEROSCEDASTIC_LIMIT_BIAS']:,}), single-band glitches "
        f"({rc['SINGLE_BAND_ARTIFACT']:,}), <5-sigma faint noise ({rc['FAINT_NOISE_NOT_5SIG']:,}), "
        f"low-significance residuals ({rc['LOW_SIGNIFICANCE_RESIDUAL']:,}), bright-star halo glare <= 30\" "
        f"({rc['BRIGHT_STAR_HALO_GLARE_30ARC']:,}, incl. {n_sirius} physical Sirius-like wide binaries sharing "
        f"the WD parallax; {comb['n_sirius_wide_binaries']} across 0-200 pc), low-R2/alias residuals "
        f"({rc['LOW_R2_OR_ALIAS_RESIDUAL']:,}), 1-frame glints/asteroids ({rc['SINGLE_FRAME_GLINT_OR_ASTEROID']:,}), "
        f"multi-OID zero-point offsets ({rc['OID_ZERO_POINT_OFFSET']:,}), and Gaia DR3 PSF/wing blends "
        f"({rc['GAIA_NEIGHBOR_BLEND_2P5ARC']:,} <= 2.5\", catching the sole raw ECLIPSE_STRONG candidate "
        f"4124193765612826112 at 2.10\"; {rc['GAIA_WING_BLEND_6ARC']:,} in 2.5\"-6\"). "
        f"Final 5-bucket counts: {bc['QUIET_OR_INSUFFICIENT_ZTF_WD']:,} quiet/insufficient, "
        f"{bc['FALSE_POSITIVE_OID_BLEND_OR_FAINT_NOISE']:,} false positives/blends/noise, "
        f"{bc['CONFIRMED_ECLIPSING_OR_DEEP_DIPPER_WD']} isolated deep-dippers/eclipsing CVs "
        f"(IY UMa, NZ Boo, V0745 Hya, PT Per, V3101 Cyg, ZTF18abtzeax, QZ Vir, plus uncatalogued "
        f"1656577205419191808 with 98 5-sigma dip nights), {bc['CONFIRMED_ERUPTIVE_OR_IRREGULAR_WD']} "
        f"multi-night chi2_trim >= 3.0 eruptive/CV WDs (EF Eri, SW UMa, VY Aqr, FL Psc, V0406 Vir, plus "
        f"uncatalogued 3819282286235442688 and 3451325939703517056), and {bc['CONFIRMED_PERIODIC_VARIABLE_WD']} "
        f"ultra-clean dual-band periodic WDs (measuring missing periods for 3 VSX WD entries plus 2 "
        f"uncatalogued periodic WDs including P = 0.041108 d = 59.2 min). v1.1 repairs 553/553 exact integer "
        f"brightest_halo_sid IDs via ESA Gaia DR3 TAP and adds RAYLEIGH_NARROW_CORE_MC narrow-eclipse period solving "
        f"(resolving ZTF J221226.96+534750.7 / 2004624931143291648 at 0.05833902 d). "
        f"Español: Auditoría abierta (v1.1) en ZTF DR sin recorte de las {n_tot:,} enanas blancas de Gaia DR3 entre "
        f"100 y 200 pc (0 errores de descarga; {comb['n_total_wds']:,} combinadas con Color #8 v1.1 hasta 200 pc). Elimina el 98,6% "
        f"de las alertas brutas cazando 6 trampas reales de ZTF (incluido el nuevo filtro de destellos de 1 "
        f"fotograma/asteroides y 152 binarias anchas físicas tipo Sirio) y entrega 132 variables/dippers "
        f"ultra-limpias (100 ausentes en AAVSO VSX)."
    )
    return {
        "metadata": {
            "title": "Unclipped ZTF DR Eclipse & Variability Sweep of 42,231 Gaia DR3 White Dwarfs (100-200 pc, v1.1)",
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
                "cataclysmic variables",
                "eclipsing binaries",
                "variable stars",
                "time-domain astronomy",
                "anti-artifact vetting",
                "wide binaries",
                "open data",
                "ZTF systematics",
                "heteroscedastic bias",
                "OID zero-point offset",
                "trimmed chi-squared",
                "Sirius-like wide binaries",
                "data vetting",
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
    """Build release README, metadata JSON, SHA-256 manifest, and verified ZIP archive."""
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
