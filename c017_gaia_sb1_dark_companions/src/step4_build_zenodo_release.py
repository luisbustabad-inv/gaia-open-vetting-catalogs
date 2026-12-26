"""Step 4 (Color #17): Build SHA-256 verified Zenodo release ZIP and metadata JSON (v1.1).

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import hashlib
import json
import zipfile
from pathlib import Path

C17_DIR = Path(__file__).resolve().parents[1]
REL_DIR = C17_DIR / "zenodo_release"
ZIP_NAME = "gaia_dr3_sb1_dark_companions_v1.1.zip"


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
    """Assemble ``gaia_dr3_sb1_dark_companions_v1.1.zip`` with manifest and metadata."""
    REL_DIR.mkdir(parents=True, exist_ok=True)
    for stale in REL_DIR.glob("*_v1.0.*"):
        stale.unlink()
    p1 = json.loads((C17_DIR / "data" / "processed" / "phase1_summary.json").read_text(encoding="utf-8"))
    p2 = json.loads((C17_DIR / "reports" / "c017_phase2_summary.json").read_text(encoding="utf-8"))
    bc = p2["final_bucket_counts"]
    bb = p2["blind_benchmark"]

    rel_readme = [
        "# Multi-Survey & Unclipped ZTF DR Audit of High-Mass-Function Gaia DR3 SB1/SB1C Orbits (v1.1)",
        "",
        f"Audits all **{p2['n_total']:,}** ZTF-visible (`dec > -28 deg`, `f(M) >= {p1['fm_min_msun']:.2f} Msun`) Gaia DR3 `SB1`/`SB1C` spectroscopic orbits (`I/357/tbosb1` + `tbosb1c`) across Gaia DR3 `<=30\"` GAVO neighbors (`{p1['n_halo_contaminated']:,}` blends/halos, `0` self-matches), ESA Gaia DR3 `astrophysical_parameters` + Harvard VizieR `I/355/paramp` (`{p1['n_paramp_exact_matched']:,}` exact matches), J2000 AAVSO VSX (`VSX_GAIA_AUTO` excluded from ground truth), and unclipped dual-band ZTF DR (`{p1.get('n_ztf_cached_files', p1['n_ztf_with_points']):,}` cached files, `{p1['n_ztf_with_points']:,}` non-empty curves, `{p1['n_ztf_download_errors']}` download errors).",
        "",
        "## Important Note When Reading CSV Files in Python/pandas",
        "Always read Gaia DR3 `source_id` as `str` and disable default pandas NA parsing so classification labels like `\"NA\"` are preserved intact:",
        "```python",
        "import pandas as pd",
        "df = pd.read_csv(",
        "    \"data/processed/color17_sb1_master.csv\",",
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
            "title": f"Complete Multi-Survey & ZTF DR Audit of {p2['n_total']:,} High-f(M) Gaia DR3 SB1/SB1C Orbits: Dormant BH/NS/WD Candidates & Mimic Rejection (v1.1)",
            "upload_type": "dataset",
            "version": "1.1",
            "publication_date": "2026-12-26",
            "description": (
                f"Reproducible, unit-tested open-data catalog auditing all {p2['n_total']:,} ZTF-visible (dec > -28 deg) "
                f"Gaia DR3 SB1/SB1C spectroscopic orbits with mass function f(M) >= {p1['fm_min_msun']:.2f} Msun "
                f"(I/357/tbosb1 + tbosb1c) using Gaia DR3 <=30\" GAVO neighbor/halo checks ({p1['n_halo_contaminated']:,} blends/halos, "
                f"0 self-matches), exact ESA Gaia DR3 astrophysical_parameters + Harvard VizieR I/355/paramp primary parameters ({p1['n_paramp_exact_matched']:,} exact), "
                f"J2000 AAVSO VSX (VSX_GAIA_AUTO excluded from ground truth), and unclipped dual-band ZTF DR "
                f"({p1.get('n_ztf_cached_files', p1['n_ztf_with_points']):,} cached files, {p1['n_ztf_with_points']:,} non-empty curves, {p1['n_ztf_download_errors']} download errors) with forced P_Gaia "
                f"harmonics/BLS, blind RFFT+LS (Trap #14+#15 lunar-beat masked), and dense 45k + Dip-Pair BLS. "
                f"Separates: {bc.get('DORMANT_COMPACT_REMNANT_BH_NS_WD_CANDIDATE', 0)} dormant compact-remnant (BH/NS/massive WD) candidates "
                f"({p2['n_dark_remnant_tap_in_unlisted']} absent from indep. VSX; {p2.get('n_dark_remnant_flame_verified', 0)} FLAME-verified; "
                f"{p2.get('n_strict_single_ms_ruled_out', 0)} strictly rule out a single MS companion at Gaia RVS 860 nm with F2_MS/F1_860 >= 1.0; "
                f"unresolved inner MS+MS binaries remain possible), "
                f"{bc.get('ECLIPSING_OR_LUMINOUS_HIGH_FM_BINARY', 0):,} eclipsing/luminous binaries (incl. {p2.get('n_luminous_giant_glare_vetoed', 0)} massive giants demoted by the LB-1/HR 6819 RVS 860 nm F2_MS/F1 < 0.50 glare veto), "
                f"{bc.get('HIERARCHICAL_TRIPLE_OR_PULSATOR_SB1_MIMIC', 0):,} hierarchical triples/pulsator RV-mimics (Trap #16), "
                f"{bc.get('SPURIOUS_SB1_ORBIT_ALIAS_OR_HALO_BLEND', 0):,} spurious orbits/aliases/blends, and "
                f"{bc.get('LOW_ZTF_COVERAGE_OR_SATURATED_BRIGHT_SB1', 0):,} saturated/low-ZTF bright stars. "
                f"Blind VSX benchmark: {bb.get('indep_vsx_ea_excluded_from_remnant', 0)}/{bb.get('indep_vsx_ea_n', 0)} detached EA eclipsers, "
                f"{bb.get('indep_vsx_ecl_excluded_from_remnant', 0)}/{bb.get('indep_vsx_ecl_n', 0)} EA/EB/EW/E eclipsers, "
                f"and {bb.get('indep_vsx_puls_excluded_from_remnant', 0)}/{bb.get('indep_vsx_puls_n', 0)} pulsators excluded from remnant bucket. "
                "v1.1 fixes Trap #21 (SNAD HMJD_UTC -> BJD_TDB without double Roemer shift), exports c017_all_13_remnant_candidates.csv, "
                "and adds rvs860_contrast_status, is_indep_vsx_flagged, and lit_spec_note (incl. LAMOST J030719.47+523014.2 Be*)."
            ),
            "creators": [{"name": "Bustabad Alonso, Luis", "orcid": "0009-0007-7015-0353"}],
            "access_right": "open",
            "license": "cc-by-4.0",
            "keywords": [
                "Gaia DR3",
                "SB1",
                "dormant black holes",
                "neutron stars",
                "compact objects",
                "spectroscopic binaries",
                "ZTF",
                "hierarchical triples",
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
        C17_DIR / "README.md",
        C17_DIR / "data" / "processed" / "phase1_summary.json",
        C17_DIR / "data" / "processed" / "c017_phase1_metrics.csv",
        C17_DIR / "data" / "processed" / "color17_sb1_master.csv",
        C17_DIR / "data" / "processed" / "c017_dark_remnant_tap_in_targets.csv",
        C17_DIR / "data" / "processed" / "c017_all_13_remnant_candidates.csv",
        C17_DIR / "reports" / "c017_phase2_summary.json",
        C17_DIR / "reports" / "c017_final_report.md",
        C17_DIR / "figures" / "fig1_sb1_5bucket_and_rvs_traps.png",
        C17_DIR / "figures" / "fig2_mass_function_vs_m2min_and_cmd.png",
        C17_DIR / "figures" / "fig3_top_dark_remnants_and_eclipsing_triples.png",
        C17_DIR / "figures" / "fig4_eccentricity_period_and_vsx_benchmark.png",
        C17_DIR / "src" / "__init__.py",
        C17_DIR / "src" / "sb1_dark_math.py",
        C17_DIR / "src" / "step1_fetch_and_sweep.py",
        C17_DIR / "src" / "step2_classify_and_vet.py",
        C17_DIR / "src" / "step3_report_and_figures.py",
        C17_DIR / "src" / "step4_build_zenodo_release.py",
        C17_DIR / "src" / "upload_to_zenodo.py",
        C17_DIR / "tests" / "test_sb1_dark_math.py",
        REL_DIR / "README.md",
        meta_path,
    ]
    existing = [p for p in files_to_pack if p.exists()]
    manifest_lines = [f"{_sha256_file(p)}  {p.relative_to(C17_DIR).as_posix()}" for p in existing]
    manifest_path = REL_DIR / "MANIFEST_SHA256.txt"
    manifest_path.write_text("\n".join(manifest_lines) + "\n", encoding="utf-8")
    existing.append(manifest_path)

    zip_path = REL_DIR / ZIP_NAME
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for p in existing:
            zf.write(p, arcname=p.relative_to(C17_DIR).as_posix())
    print(
        f"Release ZIP built OK: {ZIP_NAME} ({zip_path.stat().st_size / (1024*1024):.2f} MB, "
        f"{len(existing)} files, md5={_md5_file(zip_path)})",
        flush=True,
    )


if __name__ == "__main__":
    main()
