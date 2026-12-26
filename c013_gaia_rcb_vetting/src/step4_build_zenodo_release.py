"""Step 4 (Color #13): Build SHA-256 verified Zenodo release ZIP and metadata JSON (v1.1).

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import hashlib
import json
import zipfile
from pathlib import Path

C13_DIR = Path(__file__).resolve().parents[1]
REL_DIR = C13_DIR / "zenodo_release"
ZIP_NAME = "gaia_dr3_allsky_rcb_vetting_v1.1.zip"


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
    """Assemble ``gaia_dr3_allsky_rcb_vetting_v1.1.zip`` with manifest and metadata."""
    REL_DIR.mkdir(parents=True, exist_ok=True)
    for stale in REL_DIR.glob("*_v1.0.*"):
        stale.unlink()
    p1 = json.loads((C13_DIR / "data" / "processed" / "phase1_summary.json").read_text(encoding="utf-8"))
    p2 = json.loads((C13_DIR / "reports" / "c013_phase2_summary.json").read_text(encoding="utf-8"))
    fc = p1["fetch_coverage"]
    bc = p2["final_bucket_counts"]
    bb = p2["blind_benchmark"]

    rel_readme = [
        "# Complete All-Sky Multi-Survey Audit of Gaia DR3 ML R Coronae Borealis Candidates (v1.1)",
        "",
        f"Audits all **{p2['n_total']}** all-sky `gaiadr3.vari_classifier_result` (`best_class_name = 'RCB'`) candidates across Gaia DR3 (+ `<=30\"` neighbors), AllWISE + 2MASS (Harvard VizieR `II/328/allwise`), 10.5-year NEOWISE-R (`sep <= 3.0\"` per exposure, W2 upper-limit safe, sub-Nyquist LS on `[366, 1000] d`), unclipped ZTF DR (`dec > -28°`, diurnal alias-masked LS), Tisserand et al. (2020, 2022), and Harvard VizieR AAVSO VSX.",
        "",
        "## Important Note When Reading `color13_rcb_master.csv` in Python/pandas",
        "AAVSO VSX uses **`Type = \"NA\"`** for Fast Classical Novae (`V5667 Sgr` and `V5933 Sgr`). Default `pandas.read_csv()` silently parses `\"NA\"` as missing `NaN`! Always load the table with:",
        "```python",
        "import pandas as pd",
        "df = pd.read_csv(",
        "    \"data/processed/color13_rcb_master.csv\",",
        "    dtype={\"source_id\": str, \"vsx_name\": str, \"vsx_type\": str},",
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
            "title": "Complete All-Sky Multi-Survey Audit of 153 Gaia DR3 ML R Coronae Borealis (RCB) Candidates (v1.1)",
            "upload_type": "dataset",
            "version": "1.1",
            "publication_date": "2026-12-26",
            "description": (
                f"Reproducible open-data vetting catalog auditing all {p2['n_total']} all-sky Gaia DR3 machine-learning "
                f"R Coronae Borealis (RCB) candidates (gaiadr3.vari_classifier_result; {p2['sky_regions'].get('GALACTIC', 0)} Galactic, "
                f"{p2['sky_regions'].get('LMC', 0)} LMC, {p2['sky_regions'].get('SMC', 0)} SMC) using Gaia DR3 astrometry and "
                f"<=30\" neighbor blends, AllWISE + 2MASS colors, 10.5-year NEOWISE-R visit-median light curves "
                f"(sep <= 3.0\" per exposure, W2 upper-limit safe, sub-Nyquist LS on [366, 1000] d; {fc['neowise_ge4_visits']}/{p2['n_total']} with >=4 visits, 0 errors), unclipped ZTF DR photometry for dec > -28 deg ({fc['ztf_with_points']}/{fc['ztf_in_footprint_dec_gt_m28']} with data, diurnal alias-masked LS, 0 errors), "
                f"Tisserand et al. (2020, 2022), and Harvard VizieR AAVSO VSX (strictly excluding 11 VSX_GAIA_AUTO auto-copies from ground truth). "
                f"Separates: {bc.get('CONFIRMED_OR_STRONG_RCB', 0)} confirmed/strong RCBs, "
                f"{bc.get('CANDIDATE_DUSTY_DYPER_OR_RVB_NEEDING_SPECTRA', 0)} dusty DYPer/RVB/ambiguous candidates needing spectra (incl. HH Per luminosity outlier), "
                f"{bc.get('PERIODIC_LPV_MIRA_OR_SR_CONTAMINANT', 0)} periodic Mira/SR/LPV contaminants, "
                f"{bc.get('TRANSIENT_SN_NOVA_OR_YSO_INTERLOPER', 0)} transient SN/Nova/YSO interlopers (incl. SN 2016bkv, SN Ib, V2944 Oph, V2949 Oph, and V5667/V5933 Sgr rescued from the pandas 'NA'->NaN trap), "
                f"and {bc.get('DUSTFREE_BLENDED_OR_OPTICAL_ARTIFACT', 0)} dust-free/optical-only impostors. "
                f"Blind physics-only benchmark: {bb['indep_rcb_all_recovered']}/{bb['indep_rcb_all_n']} ({bb['indep_rcb_all_pct']:.1f}%) all indep. RCB recovery "
                f"({bb['indep_rcb_clean_recovered']}/{bb['indep_rcb_clean_n']}, {bb['indep_rcb_clean_pct']:.1f}% excl. HH Per), "
                f"{bb['impostors_non_lpv_rejected']}/{bb['impostors_non_lpv_n']} ({bb['impostors_non_lpv_pct']:.1f}%) non-LPV impostor rejection, "
                f"and {bb['miras_lpv_rejected']}/{bb['miras_lpv_n']} ({bb['miras_lpv_pct']:.1f}%) Mira/SR/LPV rejection. "
                f"v1.1 adds explicit has_ztf_coverage split among the {p2.get('n_unvetted_strong_rcb_discoveries', 0)} unvetted strong RCB candidates "
                f"({p2.get('n_unvetted_strong_with_ztf', 0)} with ZTF coverage, {p2.get('n_unvetted_strong_no_ztf', 0)} southern/no-ZTF) and reports DYPer/RVB cousins separately."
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
                "R Coronae Borealis",
                "RCB",
                "NEOWISE",
                "AllWISE",
                "ZTF",
                "AAVSO VSX",
                "carbon stars",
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
        C13_DIR / "README.md",
        C13_DIR / "data" / "processed" / "phase1_summary.json",
        C13_DIR / "data" / "processed" / "c013_phase1_raw_merged.csv",
        C13_DIR / "data" / "processed" / "color13_rcb_master.csv",
        C13_DIR / "reports" / "c013_phase2_summary.json",
        C13_DIR / "reports" / "c013_final_report.md",
        C13_DIR / "figures" / "fig1_rcb_5bucket_breakdown.png",
        C13_DIR / "figures" / "fig2_wise_carbon_dust_and_gaia_skew.png",
        C13_DIR / "figures" / "fig3_neowise_10yr_showcase.png",
        C13_DIR / "figures" / "fig4_ztf_and_blind_benchmark.png",
        C13_DIR / "src" / "__init__.py",
        C13_DIR / "src" / "rcb_vetting_math.py",
        C13_DIR / "src" / "step1_fetch_catalogs.py",
        C13_DIR / "src" / "step2_classify_and_vet.py",
        C13_DIR / "src" / "step3_report_and_figures.py",
        C13_DIR / "src" / "step4_build_zenodo_release.py",
        C13_DIR / "src" / "upload_to_zenodo.py",
        C13_DIR / "tests" / "test_rcb_vetting_math.py",
        REL_DIR / "README.md",
        meta_path,
    ]
    existing = [p for p in files_to_pack if p.exists()]
    manifest_lines = [f"{_sha256_file(p)}  {p.relative_to(C13_DIR).as_posix()}" for p in existing]
    manifest_path = REL_DIR / "MANIFEST_SHA256.txt"
    manifest_path.write_text("\n".join(manifest_lines) + "\n", encoding="utf-8")
    existing.append(manifest_path)

    zip_path = REL_DIR / ZIP_NAME
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for p in existing:
            zf.write(p, arcname=p.relative_to(C13_DIR).as_posix())
    print(
        f"Release ZIP built OK: {ZIP_NAME} ({zip_path.stat().st_size / (1024*1024):.2f} MB, "
        f"{len(existing)} files, md5={_md5_file(zip_path)})",
        flush=True,
    )


if __name__ == "__main__":
    main()
