"""Phase 4 (Color #24): Package standalone LF-clean Zenodo ZIP + strict self-audit via ``gaia_vetting.audit``.

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import hashlib
import json
import shutil
import zipfile
from pathlib import Path

from gaia_vetting.audit import audit_catalog_dir

C24_ROOT = Path(__file__).resolve().parents[1]
REPO_README = C24_ROOT / "README.md"
REL_DIR = C24_ROOT / "zenodo_release"
ZIP_PATH = REL_DIR / "gaia_dr4_multiple_orbits_vetting_v1.0.zip"
META_PATH = REL_DIR / "zenodo_metadata_v1.0.json"
MANIFEST_PATH = REL_DIR / "MANIFEST_SHA256.txt"
REL_README = REL_DIR / "README.md"
PHASE2_JSON = C24_ROOT / "reports" / "c024_phase2_summary.json"


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def main() -> None:
    REL_DIR.mkdir(parents=True, exist_ok=True)
    readme_txt = REPO_README.read_text(encoding="utf-8")
    if "](../" in readme_txt:
        raise ValueError("Canonical README.md contains escaping '../' links!")
    shutil.copyfile(REPO_README, REL_README)

    js = json.loads(PHASE2_JSON.read_text(encoding="utf-8"))
    bcu = js["bucket_counts_unique_systems"]

    include_rel = [
        "zenodo_release/README.md",
        "data/processed/color24_dr4_multiple_orbits_master.csv",
        "data/processed/c024_unique_systems_summary.csv",
        "data/processed/c024_all_17667_unique_systems_ledger.csv",
        "data/processed/c024_clean_double_orbit_triples_targets.csv",
        "data/processed/c024_eclipsing_dark_and_quadruple_multiples.csv",
        "data/processed/phase1_summary.json",
        "reports/c024_final_report.md",
        "reports/c024_phase2_summary.json",
        "figures/fig1_dr4_multiples_5bucket_and_architectures.png",
        "figures/fig2_mardling_aarseth_stability_landscape.png",
        "figures/fig3_mutual_inclination_kozai_lidov.png",
        "figures/fig4_eclipsing_dark_and_quadruple_highlights.png",
        "src/__init__.py",
        "src/dr4_multi_math.py",
        "src/step1_fetch_and_sweep.py",
        "src/step2_classify_and_vet.py",
        "src/step3_report_and_figures.py",
        "src/step4_build_zenodo_release.py",
        "src/upload_to_zenodo.py",
        "src/run_c024_pipeline.py",
        "tests/test_dr4_multi_math.py",
        "tests/test_selection.py",
    ]
    manifest_lines = []
    entries: list[tuple[str, bytes]] = []
    for rel in include_rel:
        fp = C24_ROOT / rel
        if not fp.exists():
            raise FileNotFoundError(f"Missing release file: {fp}")
        arcname = "README.md" if rel == "zenodo_release/README.md" else rel
        data = fp.read_bytes()
        entries.append((arcname, data))
        manifest_lines.append(f"{_sha256_bytes(data)}  {arcname}")

    manifest_txt = "\n".join(manifest_lines) + "\n"
    with MANIFEST_PATH.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write(manifest_txt)

    with zipfile.ZipFile(ZIP_PATH, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for arcname, data in entries:
            zf.writestr(arcname, data)
        zf.writestr("MANIFEST_SHA256.txt", manifest_txt.encode("utf-8"))

    with zipfile.ZipFile(ZIP_PATH, "r") as zf:
        bad = zf.testzip()
        if bad is not None:
            raise RuntimeError(f"Corrupted ZIP entry: {bad}")
        for line in manifest_txt.strip().splitlines():
            exp_h, arcname = line.split("  ", 1)
            if _sha256_bytes(zf.read(arcname)) != exp_h:
                raise RuntimeError(f"SHA-256 mismatch for {arcname}")
        assert zf.read("README.md") == REPO_README.read_bytes()
        crlf_files = [
            nm for nm in zf.namelist()
            if nm.lower().endswith((".csv", ".json", ".md", ".txt", ".py")) and b"\r\n" in zf.read(nm)
        ]
        if crlf_files:
            raise RuntimeError(f"CRLF line endings found in ZIP entries: {crlf_files}")

    meta = {
        "metadata": {
            "title": "All-Sky Multi-Survey and Dynamical Stability Audit of Gaia DR4 Solved Multiple-Star Orbits (v1.0)",
            "upload_type": "dataset",
            "version": "1.0",
            "description": (
                f"Complete all-sky multi-survey vetting and stellar Mardling & Aarseth (2001) / substellar Gladman (1993) "
                f"Hill stability audit of {js['n_solution_rows']:,} solution rows ({js['n_unique_systems']:,} unique source_ids) across "
                f"gaiadr4.nss_multiple_orbits, nss_multiple_orbits_supp, and rv_constrained_multiple_systems. "
                f"Unique-system buckets: {bcu}."
            ),
            "creators": [{"name": "Bustabad Alonso, Luis", "orcid": "0009-0007-7015-0353"}],
            "license": "cc-by-4.0",
            "keywords": [
                "Gaia DR4", "triple stars", "multiple stars", "hierarchical triples",
                "Kozai-Lidov", "Mardling-Aarseth stability", "Gladman Hill stability", "ZTF", "NEOWISE-R", "open data",
            ],
        }
    }
    with META_PATH.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write(json.dumps(meta, indent=2, ensure_ascii=False) + "\n")

    rep = audit_catalog_dir(C24_ROOT, repo_root=C24_ROOT.parent, strict=True)
    print(f"[Phase 4] Built {ZIP_PATH.name} ({ZIP_PATH.stat().st_size / (1024*1024):.2f} MB) | crlf_files=0 | audit errors={len(rep.errors)} warnings={len(rep.warnings)}", flush=True)
    if not rep.passed:
        for f in rep.errors:
            print(f"  [AUDIT ERROR] {f.code} ({f.target}): {f.message}", flush=True)
        raise SystemExit(1)


if __name__ == "__main__":
    main()
