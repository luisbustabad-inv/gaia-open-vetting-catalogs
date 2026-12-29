"""Phase 4 (Color #23): Package standalone Zenodo ZIP + self-audit via ``gaia_vetting.audit``.

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import hashlib
import json
import shutil
import zipfile
from pathlib import Path

from gaia_vetting.audit import audit_catalog_dir

C23_ROOT = Path(__file__).resolve().parents[1]
REPO_README = C23_ROOT / "README.md"
REL_DIR = C23_ROOT / "zenodo_release"
ZIP_PATH = REL_DIR / "gaia_dr4_nss_dark_remnants_v1.0.zip"
META_PATH = REL_DIR / "zenodo_metadata_v1.0.json"
MANIFEST_PATH = REL_DIR / "MANIFEST_SHA256.txt"
REL_README = REL_DIR / "README.md"
PHASE2_JSON = C23_ROOT / "reports" / "c023_phase2_summary.json"


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def main() -> None:
    REL_DIR.mkdir(parents=True, exist_ok=True)
    readme_txt = REPO_README.read_text(encoding="utf-8")
    if "](../" in readme_txt:
        raise ValueError("Canonical README.md contains escaping '../' links!")
    shutil.copyfile(REPO_README, REL_README)

    js = json.loads(PHASE2_JSON.read_text(encoding="utf-8"))
    bch = js["bucket_counts_unique_hosts"]

    include_rel = [
        "zenodo_release/README.md",
        "data/processed/color23_dr4_nss_remnants_master.csv",
        "data/processed/c023_unique_hosts_summary.csv",
        "data/processed/c023_all_52289_unique_hosts_ledger.csv",
        "data/processed/c023_clean_ns_massgap_bh_ge1p4_targets.csv",
        "data/processed/c023_clean_massive_wd_1p2_1p4_targets.csv",
        "data/processed/c023_phase1_raw_metrics.csv",
        "data/processed/phase1_summary.json",
        "reports/c023_final_report.md",
        "reports/c023_phase2_summary.json",
        "figures/fig1_dr4_nss_5bucket_and_methods.png",
        "figures/fig2_host_cmd_by_bucket.png",
        "figures/fig3_period_vs_m2_lower_landscape.png",
        "figures/fig4_clean_remnant_mass_subclasses.png",
        "src/__init__.py",
        "src/dr4_nss_math.py",
        "src/step1_fetch_and_sweep.py",
        "src/step2_classify_and_vet.py",
        "src/step3_report_and_figures.py",
        "src/step4_build_zenodo_release.py",
        "src/upload_to_zenodo.py",
        "src/run_c023_pipeline.py",
        "tests/test_dr4_nss_math.py",
    ]
    manifest_lines = []
    entries: list[tuple[str, bytes]] = []
    for rel in include_rel:
        fp = C23_ROOT / rel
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

    meta = {
        "metadata": {
            "title": "All-Sky Multi-Survey Audit of Gaia DR4 NSS Dark Remnant Candidates (m2_lower >= 1.2 Msun, v1.0)",
            "upload_type": "dataset",
            "version": "1.0",
            "description": (
                f"Complete all-sky multi-survey vetting of {js['n_solution_rows']:,} solution rows "
                f"({js['n_unique_hosts']:,} unique source_ids) from gaiadr4.nss_masses WHERE m2_lower >= 1.2. "
                f"Clean targets: {js['clean_ns_massgap_bh_ge1p4_count']:,} with m2_lower >= 1.4 Msun and "
                f"{js['clean_massive_wd_1p2_1p4_count']:,} with 1.2 <= m2_lower < 1.4 Msun. "
                f"Unique-host buckets: {bch}."
            ),
            "creators": [
                {"name": "Bustabad Alonso, Luis", "orcid": "0009-0007-7015-0353"}
            ],
            "license": "cc-by-4.0",
            "keywords": [
                "Gaia DR4", "black holes", "neutron stars", "massive white dwarfs",
                "non-single stars", "ZTF", "NEOWISE-R", "open data",
            ],
        }
    }
    with META_PATH.open("w", encoding="utf-8", newline="\n") as fh:
        fh.write(json.dumps(meta, indent=2, ensure_ascii=False) + "\n")

    # Run gaia_vetting forensic self-audit (must report 0 errors!).
    rep = audit_catalog_dir(C23_ROOT)
    print(f"[Phase 4] Built {ZIP_PATH.name} ({ZIP_PATH.stat().st_size / (1024*1024):.2f} MB) | audit errors={len(rep.errors)} warnings={len(rep.warnings)}", flush=True)
    if not rep.passed:
        for f in rep.errors:
            print(f"  [AUDIT ERROR] {f.code} ({f.target}): {f.message}", flush=True)
        raise SystemExit(1)


if __name__ == "__main__":
    main()
