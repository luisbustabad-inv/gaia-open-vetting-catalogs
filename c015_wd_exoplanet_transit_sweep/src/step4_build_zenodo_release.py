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
ZIP_NAME = "gaia_dr3_200pc_wd_exoplanet_longp_v1.0.zip"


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
        "# Blind 1.025–30 d Exoplanet Transit & Long-Period Sweep of 0–200 pc Gaia DR3 White Dwarfs (v1.0)",
        "",
        f"Three-engine homoscedastic search (`100k` log-BLS `1.025–15 d`, exact Dip-Pair Harmonic BLS `1.025–30 d`, and `RFFT+LS` `1.025–15 d`) across all **{p2['n_total_searched']:,}** cached `0–200 pc` Gaia DR3 white dwarfs (`n_ztf >= 60`, `{p1['elapsed_hours']} h`, `0` errors), vetted with zero-flat-core transit checking, sub-day subharmonic search, fortnightly lunar-beat alias masking (Trap #14), GAVO `<=30\"` neighbor cones (`0` self-matches), and J2000 AAVSO VSX crossmatching.",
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
            "title": "Blind 1.025-30 Day White Dwarf Exoplanet Transit, Detached Eclipser & Long-Period Rotator Sweep (0-200 pc Gaia DR3 + ZTF DR, v1.0)",
            "upload_type": "dataset",
            "version": "1.0",
            "publication_date": "2026-12-24",
            "description": (
                f"Reproducible open-data catalog from a 3-engine homoscedastic 1.025-30.0 d search across all "
                f"{p2['n_total_searched']:,} cached 0-200 pc Gaia DR3 white dwarfs (n_ztf >= 60 from Colors #8-#9; "
                f"97/97 chunks, {p1['elapsed_hours']} h on 48 cores, 0 errors): dense 100k logarithmic BLS (1.025-15 d), "
                f"exact Dip-Pair Harmonic BLS (1.025-30 d, 5.8-28.8 min WD 1856+534 b regime), and RFFT+LS (1.025-15 d). "
                f"Vetted via raw ZTF DR flat-core contradiction veto ({p2['n_flat_core_vetoed_total']} stars vetoed), "
                f"direct 0.12-1.00 d subharmonic search ({p2['n_subday_subharmonic_vetoed']} subharmonics rejected), "
                f"extended lunar/rational alias mask catching {p2['n_lunar_fortnightly_spike_1p0726d']}/{p2['n_ls_dual_raw']} "
                f"fortnightly lunar beats at f = 1 - 2/P_syn = 0.9323 c/d (P = 1.0726 d, Trap #14), out-of-band diurnal-beat LS veto ({p2.get('n_ls_diurnal_beat_impostors_killed', 0)} impostors removed), mandatory LS LONO <= -6, "
                f"GAVO <=30\" Gaia DR3 neighbor cones ({p2['n_gavo_queried_new']} newly queried, 0 self-matches), and "
                f"J2000 Harvard VizieR AAVSO VSX crossmatching. Yields: "
                f"{bc.get('STRONG_LONGP_TRANSIT_OR_ECLIPSER', 0)} Gold strong periodic transits/eclipsers, "
                f"{bc.get('CANDIDATE_LONGP_TRANSIT_OR_DIPPER', 0)} Silver candidate transits/dippers, "
                f"{bc.get('CONFIRMED_LONGP_ROTATOR_OR_REFLECTION', 0)} confirmed 1.025-15 d magnetic WD rotators/reflection binaries, "
                f"{bc.get('FALSE_POSITIVE_ALIAS_SUBHARMONIC_OR_BLEND', 0):,} rejected FPs/aliases/blends, and "
                f"{bc.get('QUIET_NO_LONGP_DETECTION', 0):,} quiet WDs ({p2['n_clean_absent_from_indep_vsx']} clean discoveries absent from indep. VSX; "
                f"{p2['n_rescued_from_c89_quiet']} rescued from Colors #8-#9 QUIET and {p2['n_rescued_from_c12_quiet']} from Color #12 QUIET)."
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
    meta_path = REL_DIR / "zenodo_metadata_v1.0.json"
    meta_path.write_text(json.dumps(meta, indent=2), encoding="utf-8")

    files_to_pack = [
        C15_DIR / "README.md",
        C15_DIR / "data" / "processed" / "phase1_summary.json",
        C15_DIR / "data" / "processed" / "c015_top_exoplanet_and_longp_candidates.csv",
        C15_DIR / "data" / "processed" / "c015_candidates_master.csv",
        C15_DIR / "data" / "processed" / "c015_clean_discoveries.csv",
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
