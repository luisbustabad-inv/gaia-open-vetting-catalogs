"""Step 4 (Color #14): Build SHA-256 verified Zenodo release ZIP and metadata JSON (v1.1).

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import hashlib
import json
import zipfile
from pathlib import Path

C14_DIR = Path(__file__).resolve().parents[1]
REL_DIR = C14_DIR / "zenodo_release"
ZIP_NAME = "gaia_dr3_allsky_ml_wd_vetting_v1.1.zip"


def _sha256_file(path: Path) -> str:
    """Return hex SHA-256 digest of a local file."""
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _md5_file(path: Path) -> str:
    """Return hex MD5 digest of a local file."""
    h = hashlib.md5()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    """Assemble ``gaia_dr3_allsky_ml_wd_vetting_v1.1.zip`` with manifest and metadata."""
    REL_DIR.mkdir(parents=True, exist_ok=True)
    for stale in REL_DIR.glob("*_v1.0.*"):
        stale.unlink()
    p1 = json.loads((C14_DIR / "data" / "processed" / "phase1_summary.json").read_text(encoding="utf-8"))
    p2 = json.loads((C14_DIR / "reports" / "c014_phase2_summary.json").read_text(encoding="utf-8"))
    fc = p1["fetch_coverage"]
    bc = p2["final_bucket_counts"]
    bb = p2["blind_benchmark"]
    uv = p2["unvetted_discoveries"]

    rel_readme = [
        "# Complete All-Sky Multi-Survey Audit of Gaia DR3 ML Variable White Dwarf Candidates (v1.1)",
        "",
        f"Audits all **{p2['n_total']}** all-sky `gaiadr3.vari_classifier_result` (`best_class_name = 'WD'`) candidates across Gaia DR3 (`+ <=30\"` neighbors), Gentile Fusillo+21 (`maincat` + `sdssspec`), Culpan+22 & Geier+20 hot subdwarfs, Guidry+21 ZZ Cetis, AllWISE (ESA Gaia TAP), AAVSO VSX, and unclipped ZTF DR (`dec > -28°`, non-overlapping `0.2–48 c/d` & `48.05–720 c/d` `RFFT+LS` with high-frequency harmonic mask, red-noise guard, mandatory `LONO <= -6`, and homoscedastic `120k BLS`, `0` errors).",
        "",
        "## Important Note When Reading `color14_ml_wd_master.csv` in Python/pandas",
        "Always read Gaia DR3 `source_id` as string and disable default pandas NA parsing so classification labels are never corrupted:",
        "```python",
        "import pandas as pd",
        "df = pd.read_csv(",
        "    \"data/processed/color14_ml_wd_master.csv\",",
        "    dtype={\"source_id\": str, \"vsx_name\": str, \"vsx_type\": str, \"vsx_provenance\": str},",
        "    keep_default_na=False,",
        "    na_values=[\"\", \"null\", \"NULL\", \"nan\", \"NaN\"],",
        ")",
        "```",
        "",
        "- Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)",
        "- License: CC-BY 4.0 (data, figures, reports) / MIT (code, tests)",
    ]
    (REL_DIR / "README.md").write_text("\n".join(rel_readme) + "\n", encoding="utf-8")

    meta = {
        "metadata": {
            "title": "Complete All-Sky Multi-Survey Audit of 910 Gaia DR3 ML Variable White Dwarf (WD) Candidates (v1.1)",
            "upload_type": "dataset",
            "version": "1.1",
            "publication_date": "2026-12-26",
            "description": (
                f"Reproducible open-data vetting catalog auditing all {p2['n_total']} all-sky Gaia DR3 machine-learning "
                f"variable white dwarf candidates (gaiadr3.vari_classifier_result, best_class_name = 'WD') using Gaia DR3 "
                f"astrometry and <=30\" GAVO neighbor/halo checks ({p2['n_halo_contaminated_total']} blend/halo hits, "
                f"{p2['n_sirius_like_companions']} Sirius-like wide binaries), Gentile Fusillo et al. (2021) ({fc['gf21_exact_matches']} exact, "
                f"{fc['gf21_sdss_spec_matches']} SDSS spectra; DBV_V777_HER restricted to confirmed He-atmosphere spectra), "
                f"Culpan et al. (2022) ({fc['culpan22_hotsd_matches']}) and Geier et al. (2020) ({fc['geier20_hotsd_matches']}) hot subdwarfs, "
                f"Guidry et al. (2021) ({fc['guidry21_matches']} ZZ Cetis), AllWISE via ESA Gaia TAP ({fc['allwise_matched']}), "
                f"AAVSO VSX ({p2['vsx_provenance'].get('VSX_GAIA_AUTO', 0)} unvetted Gaia auto-copies excluded from ground truth), "
                f"and unclipped ZTF DR non-overlapping dual-regime RFFT+LS (0.2-48.0 c/d & 48.05-720.0 c/d with high-frequency harmonic masking, "
                f"low-frequency red-noise guard, mandatory Leave-One-Night-Out log10(FAP) <= -6) plus homoscedastic 120k BLS "
                f"({fc['ztf_with_points']}/{fc['ztf_in_footprint_dec_gt_m28']} dec>-28 deg, 0 errors). "
                f"Separates: {bc.get('CONFIRMED_OR_STRONG_WD_PULSATOR', 0)} confirmed/strong WD pulsators (incl. {uv['n_unvetted_coherent_pulsators']} unvetted coherent <30 min strip discoveries: 28 DAV + 3 DBV-cand pending spectroscopic confirmation), "
                f"{bc.get('CONFIRMED_OR_STRONG_WD_BINARY_ROTATOR_OR_CV', 0)} WD binaries/rotators/CVs (incl. {uv['n_unvetted_ultrarapid_offstrip']} unvetted ultra-rapid <30 min off-strip rotators/DWDs and {p2['n_dsct_clean_in_binary_bucket']} clean Chen+20 DSCT-mislabeled periodic WDs; the 4th DSCT WD lies in the halo/FP bucket due to a bright neighbor at 19.5 arcsec), "
                f"{bc.get('LUMINOUS_HOT_SUBDWARF_OR_NON_WD_INTERLOPER', 0)} luminous hot subdwarf/non-WD interlopers, "
                f"{bc.get('BLENDED_HALO_OR_UNCONFIRMED_FLAT_FP', 0)} blended/halo or ZTF-flat false positives, and "
                f"{bc.get('LOW_ZTF_SOUTHERN_OR_UNRESOLVED_WD_CANDIDATE', 0)} low-ZTF/southern/unresolved candidates. "
                f"Blind physics-only benchmark: {bb['guidry21_puls_recovered']}/{bb['guidry21_n']} ({bb['guidry21_puls_pct']:.1f}%) Guidry+21 ZZ Ceti pulsator recovery "
                f"({bb['guidry21_coherent_recovered']} coherent <30 min + {bb['guidry21_strip_multimode_recovered']} strip multimode; {bb['guidry21_var_pct']:.1f}% any variability) and "
                f"{bb['geier20_hotsd_rejected']}/{bb['geier20_hotsd_n']} ({bb['geier20_hotsd_pct']:.1f}%) Geier+20 hot subdwarf rejection. "
                "v1.1 adds guidry21_by_subtype crosstab (ZZ: 23/24, cZZ: 13/13) and c012_reconciliation_note for all 4 off-strip rapid <30 min signals."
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
                "white dwarf",
                "ZZ Ceti",
                "DAV",
                "DBV",
                "ZTF",
                "hot subdwarf",
                "AAVSO VSX",
                "variable stars",
                "open data",
            ],
            "related_identifiers": [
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
        C14_DIR / "README.md",
        C14_DIR / "data" / "processed" / "phase1_summary.json",
        C14_DIR / "data" / "processed" / "c014_phase1_raw_merged.csv",
        C14_DIR / "data" / "processed" / "color14_ml_wd_master.csv",
        C14_DIR / "reports" / "c014_phase2_summary.json",
        C14_DIR / "reports" / "c014_final_report.md",
        C14_DIR / "figures" / "fig1_wd_5bucket_breakdown.png",
        C14_DIR / "figures" / "fig2_gaia_cmd_and_instability_strip.png",
        C14_DIR / "figures" / "fig3_top_new_pulsators_and_periods.png",
        C14_DIR / "figures" / "fig4_blind_benchmark_and_traps.png",
        C14_DIR / "src" / "__init__.py",
        C14_DIR / "src" / "wd_ml_math.py",
        C14_DIR / "src" / "step1_fetch_catalogs.py",
        C14_DIR / "src" / "step2_classify_and_vet.py",
        C14_DIR / "src" / "step3_report_and_figures.py",
        C14_DIR / "src" / "step4_build_zenodo_release.py",
        C14_DIR / "src" / "upload_to_zenodo.py",
        C14_DIR / "tests" / "test_wd_ml_math.py",
        REL_DIR / "README.md",
        meta_path,
    ]
    existing = [p for p in files_to_pack if p.exists()]
    manifest_lines = [f"{_sha256_file(p)}  {p.relative_to(C14_DIR).as_posix()}" for p in existing]
    manifest_path = REL_DIR / "MANIFEST_SHA256.txt"
    manifest_path.write_text("\n".join(manifest_lines) + "\n", encoding="utf-8")
    existing.append(manifest_path)

    zip_path = REL_DIR / ZIP_NAME
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for p in existing:
            zf.write(p, arcname=p.relative_to(C14_DIR).as_posix())
    print(
        f"Release ZIP built OK: {ZIP_NAME} ({zip_path.stat().st_size / (1024*1024):.2f} MB, "
        f"{len(existing)} files, md5={_md5_file(zip_path)})",
        flush=True,
    )


if __name__ == "__main__":
    main()
