"""Phase 4 (Color #26): Package standalone LF-clean Zenodo ZIP + strict self-audit.

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import hashlib
import json
import shutil
import zipfile
from pathlib import Path

from gaia_vetting.audit import audit_catalog_dir

C26_ROOT = Path(__file__).resolve().parents[1]
REPO_README = C26_ROOT / "README.md"
REL_DIR = C26_ROOT / "zenodo_release"
ZIP_PATH = REL_DIR / "gaia_dr4_vim_vetting_v1.0.zip"
META_PATH = REL_DIR / "zenodo_metadata_v1.0.json"
MANIFEST_PATH = REL_DIR / "MANIFEST_SHA256.txt"
REL_README = REL_DIR / "README.md"
PHASE2_JSON = C26_ROOT / "reports" / "c026_phase2_summary.json"


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def main() -> None:
    REL_DIR.mkdir(parents=True, exist_ok=True)
    readme_txt = REPO_README.read_text(encoding="utf-8")
    if "](../" in readme_txt:
        raise ValueError("Canonical README.md contains escaping '../' links!")
    shutil.copyfile(REPO_README, REL_README)

    js = json.loads(PHASE2_JSON.read_text(encoding="utf-8"))
    bcs = js["bucket_counts"]

    include_rel = [
        "zenodo_release/README.md",
        "data/processed/color26_dr4_vim_vetting_master.csv",
        "data/processed/c026_all_3775_ledger.csv",
        "data/processed/c026_clean_hierarchical_triples_and_binaries.csv",
        "data/processed/c026_viml_orbital_and_unbound_audit.csv",
        "data/processed/phase1_summary.json",
        "reports/c026_final_report.md",
        "reports/c026_phase2_summary.json",
        "figures/fig1_dr4_vim_5bucket_and_trap26.png",
        "figures/fig2_viml_keplerian_mass_and_pa_alignment.png",
        "figures/fig3_chromatic_ztf_dilution_and_hr_cmd.png",
        "figures/fig4_sky_distribution_and_vsx_validation.png",
        "src/__init__.py",
        "src/dr4_vim_math.py",
        "src/step1_fetch_and_sweep.py",
        "src/step2_classify_and_vet.py",
        "src/step3_report_and_figures.py",
        "src/step4_build_zenodo_release.py",
        "src/upload_to_zenodo.py",
        "src/run_c026_pipeline.py",
        "tests/test_dr4_vim_math.py",
    ]
    manifest_lines: list[str] = []
    entries: list[tuple[str, bytes]] = []
    for rel in include_rel:
        fp = C26_ROOT / rel
        if not fp.exists():
            raise FileNotFoundError(f"Missing release file: {fp}")
        arcname = "README.md" if rel == "zenodo_release/README.md" else rel
        data = fp.read_bytes()
        if fp.suffix.lower() in (".py", ".md", ".json", ".csv", ".txt"):
            data = data.replace(b"\r\n", b"\n")
        entries.append((arcname, data))
        manifest_lines.append(f"{_sha256_bytes(data)}  {arcname}")

    manifest_txt = "\n".join(manifest_lines) + "\n"
    with MANIFEST_PATH.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write(manifest_txt)

    with zipfile.ZipFile(ZIP_PATH, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for arcname, data in entries:
            zf.writestr(arcname, data)
        zf.writestr("MANIFEST_SHA256.txt", manifest_txt.encode("utf-8"))

    meta = {
        "metadata": {
            "title": "All-Sky Multi-Survey and Astrometric-Photometric Audit of Gaia DR4 Variability-Induced Movers (v1.0)",
            "upload_type": "dataset",
            "version": "1.0",
            "publication_date": "2026-12-31",
            "creators": [
                {
                    "name": "Bustabad Alonso, Luis",
                    "orcid": "0009-0007-7015-0353",
                }
            ],
            "description": (
                f"Complete all-sky, zero-VSX-leakage multi-survey forensic audit of all {js['n_total']:,} unique sources "
                f"in gaiadr4.nss_vim_fl ({js['n_vimf']:,} VIMF + {js['n_viml']:,} VIML linear-derivative solutions). "
                "Integrates 28 Gaia DR4 companion extractions (including both primary and secondary roles in nss_resolved_pair, "
                "nss_two_body_orbit_supp, and full DR4 covariance correlations), <=30 arcsec Gaia DR3 neighbor cones with VIM "
                "position-angle alignment, AllWISE, 10.5-yr NEOWISE-R, unclipped dual-band SNAD ZTF DR light curves "
                "(HMJD_UTC to BJD_TDB), VIML conservative mass-veto diagnostics, and independent post-blind AAVSO VSX validation. "
                f"Clean candidates: {js['n_clean_total']:,} ({bcs['CONFIRMED_HIERARCHICAL_TRIPLE_EB_VIM']:,} eclipsing-binary "
                f"hierarchical-triple candidates, {bcs['CLEAN_PULSATOR_OR_LPV_BINARY_VIM']:,} pulsator/LPV binary candidates, "
                f"{bcs['CLEAN_OTHER_OR_YSO_VARIABLE_VIM']:,} other/YSO variable candidates), "
                f"{bcs['RESOLVED_WIDE_OR_BORDERLINE_QUALITY_VIM']:,} resolved/uncertain-blend/borderline, and "
                f"{bcs['REFUTED_OPTICAL_BLEND_HALO_SPURIOUS_OR_UNBOUND']:,} refuted. "
                "Documents Trap #26. Code: MIT; catalogs/report/figures: CC-BY 4.0."
            ),
            "access_right": "open",
            "license": "cc-by-4.0",
            "related_identifiers": [
                {
                    "identifier": "https://github.com/luisbustabad-inv/gaia-open-vetting-catalogs",
                    "relation": "isSupplementedBy",
                    "resource_type": "software",
                    "scheme": "url",
                }
            ],
            "keywords": [
                "Gaia DR4",
                "variability-induced movers",
                "nss_vim_fl",
                "hierarchical triples",
                "eclipsing binaries",
                "astrometry",
                "ZTF",
                "NEOWISE",
            ],
        }
    }
    with META_PATH.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write(json.dumps(meta, indent=2, ensure_ascii=False) + "\n")

    crlf_count = 0
    with zipfile.ZipFile(ZIP_PATH, "r") as zf:
        for info in zf.infolist():
            if info.filename.endswith((".py", ".md", ".json", ".csv", ".txt")):
                if b"\r\n" in zf.read(info.filename):
                    crlf_count += 1

    md5 = hashlib.md5(ZIP_PATH.read_bytes()).hexdigest()
    print(f"Packaged {ZIP_PATH.name}: {ZIP_PATH.stat().st_size / 1e6:.2f} MB, md5={md5}, files={len(entries) + 1}, crlf_files={crlf_count}")

    rep = audit_catalog_dir(C26_ROOT, repo_root=C26_ROOT.parent, check_zip=True, strict=True)
    print(f"Strict self-audit: passed={rep.passed}, errors={len(rep.errors)}, warnings={len(rep.warnings)}")
    for f in rep.errors + rep.warnings:
        print(f"  [{f.severity}] {f.code} ({f.target}): {f.message}")
    if crlf_count > 0 or not rep.passed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
