"""Phase 4 (Color #25): Package standalone LF-clean Zenodo ZIP + strict self-audit.

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import csv
import hashlib
import json
import shutil
import zipfile
from pathlib import Path

from gaia_vetting.audit import audit_catalog_dir

C25_ROOT = Path(__file__).resolve().parents[1]
REPO_README = C25_ROOT / "README.md"
REL_DIR = C25_ROOT / "zenodo_release"
ZIP_PATH = REL_DIR / "gaia_dr4_compact_companions_v1.0.zip"
META_PATH = REL_DIR / "zenodo_metadata_v1.0.json"
MANIFEST_PATH = REL_DIR / "MANIFEST_SHA256.txt"
REL_README = REL_DIR / "README.md"
PHASE2_JSON = C25_ROOT / "reports" / "c025_phase2_summary.json"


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

    # A frozen follow-up supplement is valid for this target list only.
    def key_pairs(name: str) -> dict[str, str]:
        with (C25_ROOT / "data" / "processed" / name).open(encoding="utf-8", newline="") as stream:
            rows = list(csv.DictReader(stream))
        pairs = {r["source_id"]: r.get("dr3_source_id", r.get("matched_dr3_sid", "")) for r in rows}
        if len(pairs) != len(rows) or len(pairs) != 822:
            raise ValueError("Check v1.0 follow-up context uniqueness and size")
        return pairs

    if key_pairs("c025_clean_compact_candidates_targets.csv") != key_pairs("c025_followup_context.csv"):
        raise ValueError("Rebuild follow-up context for these target IDs")

    # Ensure report links work inside standalone ZIP too (no escaping links inside README).
    include_rel = [
        "zenodo_release/README.md",
        "data/processed/color25_dr4_compact_companions_master.csv",
        "data/processed/c025_all_6224_ledger.csv",
        "data/processed/c025_clean_compact_candidates_targets.csv",
        "data/processed/c025_nss_orbit_and_rvs_overlap_audit.csv",
        "data/processed/phase1_summary.json",
        "data/processed/c025_followup_context.csv",
        "reports/c025_final_report.md",
        "reports/c025_phase2_summary.json",
        "figures/fig1_dr4_vcc_5bucket_and_trap25.png",
        "figures/fig2_period_vs_q3sigma_and_tidal_limit.png",
        "figures/fig3_chromaticity_and_nss_glare_overlap.png",
        "figures/fig4_sky_distribution_and_vsx_validation.png",
        "src/__init__.py",
        "src/dr4_vcc_math.py",
        "src/step1_fetch_and_sweep.py",
        "src/step2_classify_and_vet.py",
        "src/step3_report_and_figures.py",
        "src/step4_build_zenodo_release.py",
        "src/upload_to_zenodo.py",
        "src/run_c025_pipeline.py",
        "tests/test_dr4_vcc_math.py",
    ]
    manifest_lines: list[str] = []
    entries: list[tuple[str, bytes]] = []
    for rel in include_rel:
        fp = C25_ROOT / rel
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
            "title": "All-Sky Multi-Survey and Orbital-Photometric Audit of Gaia DR4 Compact Companion Candidates (v1.0)",
            "upload_type": "dataset",
            "version": "1.0",
            "description": (
                f"Complete all-sky zero-VSX-leakage multi-survey vetting of all {js['n_total']:,} unique sources in "
                f"gaiadr4.vari_compact_companion (120 nearest DR3 links to Color #11, 117 unchanged IDs), integrating 27 Gaia DR4 companion "
                f"tables, <=30 arcsec Gaia DR3 neighbor halos, AllWISE, 10.5-yr NEOWISE-R, unclipped dual-band ZTF DR "
                f"curves (HMJD_UTC -> BJD_TDB), Morris-Naftilan tidal amplitude limits, Gaia RVS flat-RV refutations, "
                f"and a post-selection comparison with VSX and OGLE. A supplement marks 470 of 822 targets for review. Buckets: {bcs}."
            ),
            "creators": [{"name": "Bustabad Alonso, Luis", "orcid": "0009-0007-7015-0353"}],
            "license": "cc-by-4.0",
            "keywords": [
                "Gaia DR4", "ellipsoidal variables", "compact companions", "black holes",
                "neutron stars", "white dwarfs", "ZTF", "NEOWISE-R", "open data",
            ],
        }
    }
    META_PATH.write_text(json.dumps(meta, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    # Verify LF cleanliness inside ZIP.
    crlf_count = 0
    with zipfile.ZipFile(ZIP_PATH, "r") as zf:
        for info in zf.infolist():
            if info.filename.endswith((".py", ".md", ".json", ".csv", ".txt")):
                if b"\r\n" in zf.read(info.filename):
                    crlf_count += 1

    rep = audit_catalog_dir(C25_ROOT, repo_root=C25_ROOT.parent, check_zip=True, strict=True)
    print(f"[Phase 4] ZIP={ZIP_PATH.name} ({ZIP_PATH.stat().st_size/1e6:.2f} MB, crlf_files={crlf_count})")
    print(f"[Phase 4] strict audit: passed={rep.passed}, errors={len(rep.errors)}, warnings={len(rep.warnings)}")
    for f in rep.errors + rep.warnings:
        print(f"  [{f.severity}] {f.code} ({f.target}): {f.message}")
    if crlf_count > 0 or not rep.passed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
