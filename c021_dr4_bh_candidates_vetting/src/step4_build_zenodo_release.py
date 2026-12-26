"""Phase 4 (Color #21): Package verified standalone Zenodo release ZIP (`v1.0`).

Builds:
- ``zenodo_release/README.md`` (zero ``../`` links escaping the archive!)
- ``zenodo_release/zenodo_metadata_v1.0.json`` (strict RFC-8259 JSON)
- ``zenodo_release/MANIFEST_SHA256.txt``
- ``zenodo_release/gaia_dr4_bh_candidates_vetting_v1.0.zip``

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import hashlib
import json
import zipfile
from pathlib import Path

C21_ROOT = Path(__file__).resolve().parents[1]
REL_DIR = C21_ROOT / "zenodo_release"
ZIP_PATH = REL_DIR / "gaia_dr4_bh_candidates_vetting_v1.0.zip"
META_PATH = REL_DIR / "zenodo_metadata_v1.0.json"
MANIFEST_PATH = REL_DIR / "MANIFEST_SHA256.txt"
REL_README = REL_DIR / "README.md"
PHASE2_JSON = C21_ROOT / "reports" / "c021_phase2_summary.json"


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def main() -> None:
    REL_DIR.mkdir(parents=True, exist_ok=True)
    js = json.loads(PHASE2_JSON.read_text(encoding="utf-8"))
    bc = js["bucket_counts"]
    t20 = js["trap20_unrefuted_audit"]

    rel_readme = f"""# Complete All-Sky Multi-Survey Audit of All 126 Gaia DR4 Black Hole Candidate Orbits (v1.0)

**Author:** Luis Bustabad Alonso (ORCID: 0009-0007-7015-0353)  
**Licenses:** MIT (Python code & offline unit tests) · CC-BY 4.0 (catalogs, reports, figures)

This standalone open-data release audits 100% of `gaiadr4.bh_two_body_orbit` (126 candidate rows:
26 Confidence Level 1 `Gaia-BH1..26`, 29 Level 2 unrefuted unnamed, 71 Level 3 officially refuted)
across Gaia DR4 companion tables, Gaia DR3 `<= 30"` neighbor cones (propagated from `2017.5` to
`2016.0`, zero self-matches), AAVSO VSX, AllWISE, 10.5-year NEOWISE-R (`sep <= 3.0"` per exposure,
W2 upper-limit safe, sub-Nyquist `[366, 1000] d` LS), and unclipped dual-band SNAD ZTF DR light curves.

## Summary Counts

- **Clean dormant BH candidates (ZTF + IR vetted):** {bc['CLEAN_DORMANT_BH_ZTF_AND_IR_VETTED']}
- **Clean dormant BH candidates (South/Bright, IR vetted):** {bc['CLEAN_DORMANT_BH_SOUTH_OR_BRIGHT_IR_VETTED']}
- **Glare-ambiguous / unconstrained mass / mass-gap (1.4–3.0 Msun):** {bc['LUMINOUS_HOST_GLARE_OR_MASS_GAP_NEEDING_SPECTRA']}
- **LPV / EB / Be / triple impostors (incl. Gaia-BH15):** {bc['LPV_PHOTOCENTER_JITTER_EB_OR_TRIPLE_IMPOSTOR']}
- **Gaia DR4 refuted / spurious extreme-e orbits:** {bc['GAIA_DR4_REFUTED_OR_SPURIOUS_ORBIT']}
- **Trap #20 unrefuted LPV/EB/Be/triple impostors:** {t20['unrefuted_lpv_eb_triple_impostors_b4']}

## CSV Loading Warning

Always load CSV tables with `dtype={{"source_id": str}}` and
`keep_default_na=False, na_values=["", "null", "NULL", "nan", "NaN"]` to preserve 19-digit Gaia
`source_id` integers and legitimate AAVSO VSX `"NA"` (Fast Classical Nova) classifications.

## Offline Verification

```bash
pytest tests -q
```

Verify checksums against `MANIFEST_SHA256.txt` before reuse.
"""
    REL_README.write_text(rel_readme, encoding="utf-8")

    # Collect files to pack cleanly into ZIP.
    include_rel = [
        "zenodo_release/README.md",
        "data/processed/color21_dr4_bh_master.csv",
        "data/processed/c021_clean_dormant_bh_targets.csv",
        "data/processed/c021_phase1_raw_metrics.csv",
        "data/processed/phase1_summary.json",
        "reports/c021_final_report.md",
        "reports/c021_phase2_summary.json",
        "figures/fig1_dr4_bh_5bucket_and_trap20.png",
        "figures/fig2_host_cmd_and_glare_veto.png",
        "figures/fig3_clean_bhs_vs_impostors_lightcurves.png",
        "figures/fig4_orbital_period_vs_bh_mass_landscape.png",
        "src/__init__.py",
        "src/dr4_bh_math.py",
        "src/step1_fetch_and_sweep.py",
        "src/step2_classify_and_vet.py",
        "src/step3_report_and_figures.py",
        "src/step4_build_zenodo_release.py",
        "src/upload_to_zenodo.py",
        "tests/test_dr4_bh_math.py",
    ]
    manifest_lines = []
    entries: list[tuple[str, bytes]] = []
    for rel in include_rel:
        fp = C21_ROOT / rel
        if not fp.exists():
            raise FileNotFoundError(f"Missing expected release file: {fp}")
        arcname = "README.md" if rel == "zenodo_release/README.md" else rel
        data = fp.read_bytes()
        entries.append((arcname, data))
        manifest_lines.append(f"{_sha256_bytes(data)}  {arcname}")

    manifest_txt = "\n".join(manifest_lines) + "\n"
    MANIFEST_PATH.write_text(manifest_txt, encoding="utf-8")

    with zipfile.ZipFile(ZIP_PATH, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for arcname, data in entries:
            zf.writestr(arcname, data)
        zf.writestr("MANIFEST_SHA256.txt", manifest_txt.encode("utf-8"))

    # Verify ZIP CRC & SHA-256 parity immediately.
    with zipfile.ZipFile(ZIP_PATH, "r") as zf:
        bad = zf.testzip()
        if bad is not None:
            raise RuntimeError(f"Corrupted ZIP entry: {bad}")
        for line in manifest_txt.strip().splitlines():
            exp_h, arcname = line.split("  ", 1)
            got_h = _sha256_bytes(zf.read(arcname))
            if got_h != exp_h:
                raise RuntimeError(f"SHA-256 mismatch for {arcname}")

    zip_bytes = ZIP_PATH.read_bytes()
    zip_md5 = hashlib.md5(zip_bytes).hexdigest()

    meta = {
        "metadata": {
            "title": "Complete All-Sky Multi-Survey Audit of All 126 Gaia DR4 Black Hole Candidate Orbits (v1.0)",
            "upload_type": "dataset",
            "version": "1.0",
            "publication_date": "2026-12-26",
            "description": (
                f"<p>Reproducible, unit-tested open-data multi-survey vetting catalog auditing 100% of "
                f"<code>gaiadr4.bh_two_body_orbit</code> (N = 126 unique Gaia DR4 source_ids: 26 Level-1 "
                f"Gaia-BH1..26, 29 Level-2 unrefuted unnamed, 71 Level-3 officially refuted) using Gaia DR4 "
                f"companion tables (explicit UTF-8 decode), Gaia DR3 &le;30&Prime; neighbor cones (ref_epoch "
                f"2017.5 &rarr; 2016.0, zero self-matches), AAVSO VSX, AllWISE, 10.5-year NEOWISE-R "
                f"(sep &le; 3.0&Prime; per exposure, W2 upper-limit safe, sub-Nyquist [366, 1000] d Lomb-Scargle), "
                f"and unclipped dual-band SNAD ZTF DR light curves.</p>"
                f"<p><b>5-Bucket Summary:</b> {bc['CLEAN_DORMANT_BH_ZTF_AND_IR_VETTED']} clean dormant BHs "
                f"(ZTF+IR vetted), {bc['CLEAN_DORMANT_BH_SOUTH_OR_BRIGHT_IR_VETTED']} clean dormant BHs "
                f"(South/bright, IR vetted), {bc['LUMINOUS_HOST_GLARE_OR_MASS_GAP_NEEDING_SPECTRA']} "
                f"glare-ambiguous/unconstrained/mass-gap (1.4&ndash;3.0 Msun), "
                f"{bc['LPV_PHOTOCENTER_JITTER_EB_OR_TRIPLE_IMPOSTOR']} LPV/EB/Be/triple impostors "
                f"(incl. Level-1 Gaia-BH15, 37.4 Msun claimed around an M_G,0 = -3.16 LPV), and "
                f"{bc['GAIA_DR4_REFUTED_OR_SPURIOUS_ORBIT']} Gaia DR4 refuted or spurious extreme-e orbits.</p>"
            ),
            "creators": [{"name": "Bustabad Alonso, Luis", "orcid": "0009-0007-7015-0353"}],
            "access_right": "open",
            "license": "cc-by-4.0",
            "keywords": [
                "Gaia DR4", "black holes", "dormant black holes", "astrometric binaries",
                "NEOWISE-R", "ZTF", "AAVSO VSX", "open data", "vetting catalog",
                "LPV photocenter jitter",
            ],
            "related_identifiers": [
                {
                    "identifier": "https://github.com/luisbustabad-inv/gaia-open-vetting-catalogs",
                    "relation": "isSupplementTo",
                    "resource_type": "software",
                }
            ],
        }
    }
    META_PATH.write_text(json.dumps(meta, indent=2, ensure_ascii=False, allow_nan=False), encoding="utf-8")
    print(f"Built {ZIP_PATH.name}: {len(zip_bytes)/(1024*1024):.2f} MB, md5={zip_md5}, {len(entries)} files + manifest (100% SHA-256 verified).")


if __name__ == "__main__":
    main()
