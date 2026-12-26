"""Step 4 (Color #18): Build SHA-256 verified Zenodo release ZIP and metadata JSON.

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import hashlib
import json
import zipfile
from pathlib import Path

C18_DIR = Path(__file__).resolve().parents[1]
REL_DIR = C18_DIR / "zenodo_release"
ZIP_NAME = "gaia_dr3_200_400pc_wd_megasweep_v1.1.zip"


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _md5_file(path: Path) -> str:
    h = hashlib.md5()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    """Assemble ``gaia_dr3_200_400pc_wd_megasweep_v1.0.zip`` with manifest and metadata."""
    REL_DIR.mkdir(parents=True, exist_ok=True)
    p1 = json.loads((C18_DIR / "data" / "processed" / "phase1_summary.json").read_text(encoding="utf-8"))
    p2 = json.loads((C18_DIR / "reports" / "c018_phase2_summary.json").read_text(encoding="utf-8"))
    bc = p2["final_bucket_counts"]

    rel_readme = [
        "# Unified 4-Engine 2 min–30 d Mega-Sweep of 200–400 pc Gaia DR3 White Dwarfs (v1.1)",
        "",
        f"Audits all **{p2['n_total']:,}** strictly disjoint `200–400 pc` Gentile Fusillo+21 white dwarfs (`dec > -28 deg`, `P_WD >= 0.75`, `13 <= G <= 20`, `Plx/e_Plx >= 5`) using four homoscedastic ZTF DR engines (`2.0 min – 30.0 d`, `{p1['elapsed_hours']} h`, `{p1['n_ztf_download_errors']}` download errors) with all 17 empirical cross-survey trap defenses.",
        "",
        "## Important Note When Reading CSV Files in Python/pandas",
        "Always read Gaia DR3 `source_id` as `str` and disable default pandas NA parsing so classification labels like `\"NA\"` are preserved intact:",
        "```python",
        "import pandas as pd",
        "df = pd.read_csv(",
        "    \"data/processed/c018_full_58k_wd400_master.csv\",",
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
            "title": f"Unified 4-Engine 2 min-30 d ZTF DR Mega-Sweep of {p2['n_total']:,} Gaia DR3 White Dwarfs (200-400 pc, v1.1)",
            "upload_type": "dataset",
            "version": "1.1",
            "publication_date": "2026-12-26",
            "description": (
                f"Reproducible open-data catalog from a unified 4-engine homoscedastic 2.0 min-30.0 d ZTF DR search "
                f"across all {p2['n_total']:,} strictly disjoint 200-400 pc Gentile Fusillo+21 white dwarfs "
                f"(P_WD >= 0.75, Plx in [2.5, 5.0) mas, Plx/e_Plx >= 5, dec > -28 deg; {p1['elapsed_hours']} h, "
                f"{p1['n_ztf_download_errors']} download errors). Integrates all 18 empirical cross-survey trap defenses "
                f"(GAVO <=30\" halos, Trap #14 fortnightly lunar beat, Trap #15 k +/- m/P_syn lunar forest, Trap #17 inverted "
                f"BLS duty-cycle & 85 s dither-dropout vetoes, Trap #18 permutation-FAP null test for sparse 1-30 d dip pairs, "
                f"P/k submultiple resolution, zero-flat-core transit vetting, sub-day subharmonic veto, "
                f"and spectroscopic DBV classification, plus v1.1 Trap #18 3,000-trial null fix (no n_d4<3 early exit), "
                f"Trap #21 HMJD_UTC->BJD_TDB conversion, CODATA Peters (1964) GW constant unification, and P/k flat-core CSV export sync). Separates: "
                f"{bc.get('SUBDAY_ECLIPSER_OR_LISA_COMPACT_WD', 0):,} sub-day eclipsers/compact binaries "
                f"({p2['n_lisa_hubble_mergers']} non-eruptive with hypothetical WD+WD t_GW < 13.8 Gyr, incl. "
                f"{p2.get('dwd_hyp_lt_hubble_vsx_breakdown', {}).get('known_vsx_ea_wd_dM', 0)} known EA/WD and "
                f"{p2.get('dwd_hyp_lt_hubble_vsx_breakdown', {}).get('known_vsx_cv', 0)} known CVs), "
                f"{bc.get('LONGP_EXOPLANET_TRANSIT_OR_DEBRIS_DIPPER', 0):,} Trap #18-vetted 1.025-30 d transits/debris dippers "
                f"({p2.get('n_trap18_chance_dip_rejected', 0)} chance alignments rejected), "
                f"{bc.get('PULSATOR_MAGNETIC_ROTATOR_OR_ERUPTIVE_CV', 0):,} pulsators/magnetic rotators/eruptive CVs, "
                f"{bc.get('FALSE_POSITIVE_ALIAS_HALO_OR_ARTIFACT', 0):,} rejected FPs/aliases/blends, and "
                f"{bc.get('QUIET_OR_LOW_ZTF_COVERAGE_WD', 0):,} quiet/low-ZTF WDs "
                f"({p2['n_clean_absent_indep_vsx']:,} clean discoveries absent from indep. VSX)."
            ),
            "creators": [{"name": "Bustabad Alonso, Luis", "orcid": "0009-0007-7015-0353"}],
            "access_right": "open",
            "license": "cc-by-4.0",
            "keywords": [
                "Gaia DR3", "white dwarfs", "ZTF", "LISA", "exoplanet transits",
                "WD 1856+534 b", "ZZ Ceti", "magnetic white dwarfs", "Box Least Squares", "open data",
            ],
            "related_identifiers": [
                {"identifier": "https://github.com/luisbustabad-inv/gaia-open-vetting-catalogs", "relation": "isSupplementedBy", "resource_type": "software"},
            ],
        }
    }
    meta_path = REL_DIR / "zenodo_metadata_v1.1.json"
    meta_path.write_text(json.dumps(meta, indent=2, allow_nan=False) + "\n", encoding="utf-8")

    files_to_pack = [
        C18_DIR / "README.md",
        C18_DIR / "workers_config.json",
        C18_DIR / "data" / "processed" / "phase1_summary.json",
        C18_DIR / "data" / "processed" / "c018_full_58k_wd400_master.csv",
        C18_DIR / "data" / "processed" / "c018_clean_discoveries_master.csv",
        C18_DIR / "data" / "processed" / "c018_all_triggered_alerts_vetted.csv",
        C18_DIR / "reports" / "c018_phase2_summary.json",
        C18_DIR / "reports" / "c018_final_report.md",
        C18_DIR / "figures" / "fig1_wd400_5bucket_and_16traps.png",
        C18_DIR / "figures" / "fig2_period_depth_and_lisa_gw.png",
        C18_DIR / "figures" / "fig3_top_discoveries_phase_showcase.png",
        C18_DIR / "figures" / "fig4_wd_cmd_strips_and_lunar_forensics.png",
        C18_DIR / "src" / "__init__.py",
        C18_DIR / "src" / "wd400_mega_math.py",
        C18_DIR / "src" / "step1_fetch_and_sweep.py",
        C18_DIR / "src" / "step2_classify_and_vet.py",
        C18_DIR / "src" / "step3_report_and_figures.py",
        C18_DIR / "src" / "step4_build_zenodo_release.py",
        C18_DIR / "src" / "upload_to_zenodo.py",
        C18_DIR / "tests" / "test_wd400_mega_math.py",
        REL_DIR / "README.md",
        meta_path,
    ]
    existing = [p for p in files_to_pack if p.exists()]
    for stale in REL_DIR.glob("*_v1.0.*"):
        stale.unlink()
    manifest_lines = [f"{_sha256_file(p)}  {p.relative_to(C18_DIR).as_posix()}" for p in existing]
    manifest_path = REL_DIR / "MANIFEST_SHA256.txt"
    manifest_path.write_text("\n".join(manifest_lines) + "\n", encoding="utf-8")
    existing.append(manifest_path)

    zip_path = REL_DIR / ZIP_NAME
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for p in existing:
            zf.write(p, arcname=p.relative_to(C18_DIR).as_posix())
    print(f"Release ZIP built OK: {ZIP_NAME} ({zip_path.stat().st_size / (1024*1024):.2f} MB, {len(existing)} files, md5={_md5_file(zip_path)})", flush=True)


if __name__ == "__main__":
    main()
