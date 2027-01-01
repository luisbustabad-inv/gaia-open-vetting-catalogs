"""Phase 4 (Color #27): Package standalone LF-clean Zenodo ZIP + strict self-audit.

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import hashlib
import json
import shutil
import zipfile
from pathlib import Path

from gaia_vetting.audit import audit_catalog_dir

C27_ROOT = Path(__file__).resolve().parents[1]
REPO_README = C27_ROOT / "README.md"
REL_DIR = C27_ROOT / "zenodo_release"
ZIP_PATH = REL_DIR / "gaia_dr4_cepheid_vetting_v1.0.zip"
META_PATH = REL_DIR / "zenodo_metadata_v1.0.json"
MANIFEST_PATH = REL_DIR / "MANIFEST_SHA256.txt"
REL_README = REL_DIR / "README.md"
PHASE2_JSON = C27_ROOT / "reports" / "c027_phase2_summary.json"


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
        "data/processed/color27_dr4_cepheid_vetting_master.csv",
        "data/processed/c027_all_19339_ledger.csv",
        "data/processed/c027_gold_distance_ladder_cepheids.csv",
        "data/processed/c027_binary_and_crowded_cepheids.csv",
        "data/processed/c027_b1_followup_priorities.csv",
        "data/processed/phase1_summary.json",
        "reports/c027_final_report.md",
        "reports/c027_phase2_summary.json",
        "figures/fig1_dr4_cepheid_5bucket_and_trap27.png",
        "figures/fig2_leavitt_pl_and_crowding_bias.png",
        "figures/fig3_ztf_chromatic_and_hertzsprung_r21.png",
        "figures/fig4_post_blind_vsx_and_ogle4_validation.png",
        "src/__init__.py",
        "src/dr4_cepheid_math.py",
        "src/step1_fetch_and_sweep.py",
        "src/step2_classify_and_vet.py",
        "src/step3_report_and_figures.py",
        "src/step4_build_zenodo_release.py",
        "src/upload_to_zenodo.py",
        "src/run_c027_pipeline.py",
        "tests/test_dr4_cepheid_math.py",
    ]
    manifest_lines: list[str] = []
    entries: list[tuple[str, bytes]] = []
    for rel in include_rel:
        fp = C27_ROOT / rel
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
            "title": "All-Sky Multi-Survey and Cosmic-Distance-Ladder Audit of Gaia DR4 Cepheids (v1.0)",
            "upload_type": "dataset",
            "version": "1.0",
            "publication_date": "2027-01-01",
            "creators": [
                {
                    "name": "Bustabad Alonso, Luis",
                    "orcid": "0009-0007-7015-0353",
                }
            ],
            "description": (
                f"Complete all-sky, zero-VSX/OGLE-leakage multi-survey triage and cosmic-distance-ladder audit of all "
                f"{js['n_total']:,} unique sources in gaiadr4.vari_cepheid across the Milky Way, LMC, and SMC. "
                "Integrates 29 distinct Gaia DR4 companion tables (30 extractions, separating non-binary NSS Pulsation "
                "fits from true binary Cepheid orbits, plus auxiliary nss_multiple_orbits and nss_two_body_orbit_supp), "
                "unified <=6.0 mag Gaia DR3 <=2.5 arcsec G-band flux-blending cones (Delta m_crowd) and <=30 arcsec halos, "
                "AllWISE, 10.5-yr NEOWISE-R (W1<7.0 guard), unclipped dual-band SNAD ZTF DR curves (HMJD_UTC to BJD_TDB, "
                "y_rel OID alignment, 2x P even/odd EB check), mode-matched 1O/2O Leavitt PL residuals, post-blind AAVSO VSX "
                "and Warsaw OGLE-IV OCVS validation, and a separate post-blind B1 follow-up watchlist "
                "(c027_b1_followup_priorities.csv). Buckets: "
                f"{bcs['B1_CLEAN_GOLD_DISTANCE_LADDER_CEPHEID']:,} B1 target-selection gold Cepheids, "
                f"{bcs['B2_BINARY_OR_CROWDED_CEPHEID']:,} B2 binary/crowded Cepheids, "
                f"{bcs['B3_RECLASSIFY_MODE_TYPE_OR_RRLYR_OVERLAP']:,} B3 reclassification/RR Lyrae overlaps, "
                f"{bcs['B4_BORDERLINE_QUALITY_OR_LOW_AMP_CANDIDATE']:,} B4 borderline/membership-check (incl. DF Hyi), and "
                f"{bcs['B5_REFUTED_EB_ROTATOR_BLEND_PL_OUTLIER_OR_SPURIOUS']:,} B5 refuted. "
                "Documents Trap #27. Code: MIT; catalogs/report/figures: CC-BY 4.0."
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
                "Cepheids",
                "vari_cepheid",
                "Leavitt Law",
                "cosmic distance ladder",
                "crowding bias",
                "ZTF",
                "NEOWISE",
                "OGLE-IV",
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

    rep = audit_catalog_dir(C27_ROOT, repo_root=C27_ROOT.parent, check_zip=True, strict=True)
    print(f"Strict self-audit: passed={rep.passed}, errors={len(rep.errors)}, warnings={len(rep.warnings)}")
    for f in rep.errors + rep.warnings:
        print(f"  [{f.severity}] {f.code} ({f.target}): {f.message}")
    if crlf_count > 0 or not rep.passed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
