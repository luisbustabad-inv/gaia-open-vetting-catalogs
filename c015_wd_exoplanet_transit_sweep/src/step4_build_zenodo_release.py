"""Step 4 (Color #15): Build SHA-256 verified Zenodo release ZIP and metadata JSON.

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import hashlib
import json
import zipfile
from pathlib import Path

C15_DIR = Path(__file__).resolve().parents[1]
REL_DIR = C15_DIR / "zenodo_release"
ZIP_NAME = "gaia_dr3_200pc_wd_exoplanet_longp_v1.1.zip"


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
    """Assemble ``gaia_dr3_200pc_wd_exoplanet_longp_v1.0.zip`` with manifest and metadata."""
    REL_DIR.mkdir(parents=True, exist_ok=True)
    p1 = json.loads((C15_DIR / "data" / "processed" / "phase1_summary.json").read_text(encoding="utf-8"))
    p2 = json.loads((C15_DIR / "reports" / "c015_phase2_summary.json").read_text(encoding="utf-8"))
    bc = p2["final_bucket_counts"]

    rel_readme = [
        "# Blind 1.025–30 d Exoplanet Transit & Long-Period Sweep of 0–200 pc Gaia DR3 White Dwarfs (v1.1)",
        "",
        f"Errata & Trap #18 upgrade (`v1.1`) of the three-engine homoscedastic search across all **{p2['n_total_searched']:,}** cached `0–200 pc` Gaia DR3 white dwarfs (`n_ztf >= 60`, `{p1['elapsed_hours']} h`, `0` errors). Applies the exact 200-trial geometric zero-flat-core permutation null test (`Trap #18`: `{p2['n_trap18_rejected']}/{p2['n_trap18_tested']}` chance alignments rejected, median `p_chance = {p2['trap18_median_perm_fap']}`), widens lunar-beat sidebands (`±0.0065 c/d`, both `+` and `-`), tightens rotators to `LONO log₁₀FAP ≤ -15` (`{p2['n_weak_rotators_demoted_lono_gt_m15']}` weak demoted), reconciles `21` prior `c008`/`c009` rotator verdicts, and retires `Gold`/`Silver` and `CONFIRMED` labels. See `CHANGELOG.md` and https://github.com/luisbustabad-inv/gaia-open-vetting-catalogs/blob/main/SURVEY_TRAPS_GUIDE.md.",
        "",
        "## Important Note When Reading CSV Files in Python/pandas",
        "Always read Gaia DR3 `source_id` as `str` and disable default pandas NA parsing so classification labels like `\"NA\"` are preserved intact:",
        "```python",
        "import pandas as pd",
        "df = pd.read_csv(",
        "    \"data/processed/c015_clean_discoveries.csv\",",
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
            "title": "Blind 1.025-30 Day White Dwarf Exoplanet Transit, Detached Eclipser & Long-Period Rotator Sweep (0-200 pc Gaia DR3 + ZTF DR, v1.1)",
            "upload_type": "dataset",
            "version": "1.1",
            "publication_date": "2026-12-25",
            "description": (
                f"v1.1 errata & Trap #18 upgrade of the reproducible 3-engine homoscedastic 1.025-30.0 d search across all "
                f"{p2['n_total_searched']:,} cached 0-200 pc Gaia DR3 white dwarfs (n_ztf >= 60; 97/97 chunks, "
                f"{p1['elapsed_hours']} h, 0 errors). Adds the exact 200-trial zero-flat-core geometric permutation null test "
                f"(Trap #18: {p2['n_trap18_rejected']}/{p2['n_trap18_tested']} chance alignments rejected, median p_chance = "
                f"{p2['trap18_median_perm_fap']}), widens lunar-beat sidebands (+/-0.0065 c/d, both + and -), tightens rotators "
                f"to LONO log10FAP <= -15 ({p2['n_weak_rotators_demoted_lono_gt_m15']} weak detections demoted), reconciles "
                f"21 prior c008/c009 rotator verdicts, and retires Gold/Silver and CONFIRMED overclaims (see CHANGELOG.md). "
                f"Final v1.1 counts: "
                f"{bc.get('STRONG_LONGP_TRANSIT_OR_ECLIPSER', 0)} strong periodic transits/eclipsers (p_chance <= 0.02), "
                f"{bc.get('CANDIDATE_LONGP_TRANSIT_OR_DIPPER', 0)} candidate transits/dippers (p_chance <= 0.05), "
                f"{bc.get('CANDIDATE_LONGP_ROTATOR_OR_REFLECTION', 0)} candidate 1.025-15 d WD rotators/reflection binaries, "
                f"{bc.get('FALSE_POSITIVE_ALIAS_SUBHARMONIC_OR_BLEND', 0):,} rejected FPs/aliases/chance-dips/blends, and "
                f"{bc.get('QUIET_NO_LONGP_DETECTION', 0):,} quiet WDs."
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
                "ZTF",
                "white dwarfs",
                "exoplanet transits",
                "WD 1856+534 b",
                "Box Least Squares",
                "magnetic white dwarfs",
                "eclipsing binaries",
                "lunar alias",
                "open data",
            ],
            "related_identifiers": [
                {
                    "identifier": "10.5281/zenodo.25522074",
                    "relation": "isDerivedFrom",
                    "resource_type": "dataset",
                    "scheme": "doi",
                },
                {
                    "identifier": "10.5281/zenodo.25522086",
                    "relation": "isDerivedFrom",
                    "resource_type": "dataset",
                    "scheme": "doi",
                },
                {
                    "identifier": "10.5281/zenodo.25558495",
                    "relation": "isDerivedFrom",
                    "resource_type": "dataset",
                    "scheme": "doi",
                },
                {
                    "identifier": "https://github.com/luisbustabad-inv/gaia-open-vetting-catalogs",
                    "relation": "isSupplementedBy",
                    "resource_type": "software",
                },
            ],
        }
    }
    meta_path = REL_DIR / "zenodo_metadata_v1.1.json"
    meta_path.write_text(json.dumps(meta, indent=2), encoding="utf-8")

    files_to_pack = [
        C15_DIR / "README.md",
        C15_DIR / "CHANGELOG.md",
        C15_DIR / "data" / "processed" / "phase1_summary.json",
        C15_DIR / "data" / "processed" / "c015_top_exoplanet_and_longp_candidates.csv",
        C15_DIR / "data" / "processed" / "c015_candidates_master.csv",
        C15_DIR / "data" / "processed" / "c015_clean_discoveries.csv",
        C15_DIR / "data" / "processed" / "c015_v1_0_to_v1_1_transitions.csv",
        C15_DIR / "reports" / "c015_phase2_summary.json",
        C15_DIR / "reports" / "c015_final_report.md",
        C15_DIR / "figures" / "fig1_c015_5bucket_and_traps.png",
        C15_DIR / "figures" / "fig2_transit_purity_and_lunar_alias.png",
        C15_DIR / "figures" / "fig3_top_longp_transits_and_rotators.png",
        C15_DIR / "figures" / "fig4_wd_cmd_and_period_distribution.png",
        C15_DIR / "src" / "__init__.py",
        C15_DIR / "src" / "wd_exoplanet_math.py",
        C15_DIR / "src" / "step1_run_exoplanet_sweep.py",
        C15_DIR / "src" / "step2_vet_and_classify.py",
        C15_DIR / "src" / "step3_report_and_figures.py",
        C15_DIR / "src" / "step4_build_zenodo_release.py",
        C15_DIR / "src" / "upload_to_zenodo.py",
        C15_DIR / "tests" / "test_wd_exoplanet_math.py",
        REL_DIR / "README.md",
        meta_path,
    ]
    existing = [p for p in files_to_pack if p.exists()]
    for stale in REL_DIR.glob("*_v1.0.*"):
        stale.unlink()
    manifest_lines = [f"{_sha256_file(p)}  {p.relative_to(C15_DIR).as_posix()}" for p in existing]
    manifest_path = REL_DIR / "MANIFEST_SHA256.txt"
    manifest_path.write_text("\n".join(manifest_lines) + "\n", encoding="utf-8")
    existing.append(manifest_path)

    zip_path = REL_DIR / ZIP_NAME
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for p in existing:
            zf.write(p, arcname=p.relative_to(C15_DIR).as_posix())
    print(
        f"Release ZIP built OK: {ZIP_NAME} ({zip_path.stat().st_size / (1024*1024):.2f} MB, "
        f"{len(existing)} files, md5={_md5_file(zip_path)})",
        flush=True,
    )


if __name__ == "__main__":
    main()
