"""Step 4 (Color #16): Build SHA-256 verified Zenodo release ZIP and metadata JSON.

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import hashlib
import json
import zipfile
from pathlib import Path

C16_DIR = Path(__file__).resolve().parents[1]
REL_DIR = C16_DIR / "zenodo_release"
ZIP_NAME = "gaia_dr3_hotsd_compact_binaries_v1.1.zip"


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
    """Assemble ``gaia_dr3_hotsd_compact_binaries_v1.0.zip`` with manifest and metadata."""
    REL_DIR.mkdir(parents=True, exist_ok=True)
    p1 = json.loads((C16_DIR / "data" / "processed" / "phase1_summary.json").read_text(encoding="utf-8"))
    p2 = json.loads((C16_DIR / "reports" / "c016_phase2_summary.json").read_text(encoding="utf-8"))
    bc = p2["final_bucket_counts"]
    bb = p2["blind_benchmark"]

    rel_readme = [
        "# Multi-Engine ZTF DR & Gravitational-Wave Progenitor Audit of Confirmed Hot Subdwarfs (v1.1)",
        "",
        f"Errata & period-accuracy upgrade (`v1.1`) auditing all **{p2['n_total']:,}** ZTF-visible (`dec > -28 deg`) spectroscopically confirmed hot subdwarfs from Culpan et al. (2022) `knownhsd` across Gaia DR3 (`<=30\"` GAVO neighbors, `{p1['n_halo_contaminated']}` blend/halo hits, `0` self-matches), AAVSO VSX (J2000, `VSX_GAIA_AUTO` excluded from ground truth), and unclipped dual-band ZTF DR (`{p1['n_ztf_with_points']:,}` with data, `{p1['n_ztf_download_errors']}` download errors). Fixes `±1/±2 c/d` diurnal aliases (`9` cumulative), asymmetric `2P` doubling above `0.068 d` (`24` cumulative), BLS integer multiples `P/k` (`9` cumulative), `P <= 1.0 d` reflection cap, Culpan `sdB+WD` reconciliation (`{p2.get('n_culpan_sdb_wd_reconciled', 0)}`), BLS-only PN & sparse `P >= 1 d` vetoes, `merges_within_hubble` restricted exclusively to `ULTRACOMPACT_SDB_WD` (`{p2.get('n_hw_vir_merges_within_hubble', 0)}` `sdB+dM`/`HW Vir` rows), `A₂ >= 1.25 A₁` pure ellipsoidal cutoff, and `[120, 1650] s` p-mode range (`4,883` unvalidated/edge-noise values blanked). Exact `1×` VSX period match: `{bb.get('indep_vsx_binary_period_exact_1x', 0)}/{bb.get('indep_vsx_binary_period_n', 0)}` (`{bb.get('indep_vsx_binary_period_exact_pct', 0)}%`). See `CHANGELOG.md` and https://github.com/luisbustabad-inv/gaia-open-vetting-catalogs/blob/main/SURVEY_TRAPS_GUIDE.md.",
        "",
        "## Important Note When Reading CSV Files in Python/pandas",
        "Always read Gaia DR3 `source_id` as `str` and disable default pandas NA parsing so classification labels like `\"NA\"` are preserved intact:",
        "```python",
        "import pandas as pd",
        "df = pd.read_csv(",
        "    \"data/processed/color16_hotsd_master.csv\",",
        "    dtype={\"source_id\": str, \"vsx_name\": str, \"vsx_type\": str, \"vsx_provenance\": str, \"sp_class\": str},",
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
            "title": "Complete ZTF DR Multi-Engine & Gravitational-Wave Progenitor Audit of 5,226 Confirmed Hot Subdwarfs (sdB/sdO, v1.1)",
            "upload_type": "dataset",
            "version": "1.1",
            "publication_date": "2026-12-25",
            "description": (
                f"v1.1 errata & period-accuracy upgrade auditing all {p2['n_total']:,} ZTF-visible (dec > -28 deg) "
                f"spectroscopically confirmed hot subdwarfs from Culpan et al. (2022) J/A+A/662/A40/knownhsd across Gaia DR3 "
                f"astrometry (<=30\" GAVO checks, {p1['n_halo_contaminated']} blends/halos, 0 self-matches), J2000 AAVSO VSX "
                f"(VSX_GAIA_AUTO excluded from ground truth), and unclipped dual-band ZTF DR ({p1['n_ztf_with_points']:,} curves, "
                f"{p1['n_ztf_download_errors']} errors). Fixes +/-1 and +/-2 c/d diurnal aliases (9 cumulative), "
                f"asymmetric 2P doubling above 0.068 d (24 cumulative), BLS integer multiples P/k "
                f"(9 cumulative), P <= 1.0 d reflection cap, Culpan+22 sdB+WD reconciliation "
                f"({p2.get('n_culpan_sdb_wd_reconciled', 0)} rows assigned M2=0.55 Msun), BLS-only PN central-star and sparse "
                f"P >= 1 d (Trap #18) vetoes, merges_within_hubble/tau_GW restricted exclusively to ULTRACOMPACT_SDB_WD "
                f"({p2.get('n_hw_vir_merges_within_hubble', 0)} HW Vir/reflection rows flagged), A2 >= 1.25*A1 pure ellipsoidal cutoff, "
                f"cool sdA/SX Phe mimic removal (FBS 1148+444), and [120, 1650] s p-mode range (4,883 unvalidated/edge-noise values blanked). "
                f"Final v1.1 counts: {bc.get('ULTRACOMPACT_SDB_WD_ELLIPSOIDAL_OR_ECLIPSER', 0)} pure ellipsoidal sdB+WD GW-progenitor candidates, "
                f"{bc.get('HW_VIR_ECLIPSER_OR_REFLECTION_BINARY', 0)} HW Vir/2x/ambiguous/reflection binaries, "
                f"{bc.get('SDBV_PULSATOR_OR_PERIODIC_ROTATOR', 0)} sdBV pulsators/periodic rotators, "
                f"{bc.get('CONTAMINANT_CV_OUTBURSTER_ALIAS_OR_BLEND', 0)} contaminants/outbursters/aliases/PN/blends, and "
                f"{bc.get('QUIET_OR_LOW_ZTF_HOT_SUBDWARF', 0):,} quiet/low-ZTF stars. "
                f"Exact 1x VSX binary period match: {bb.get('indep_vsx_binary_period_exact_1x', 0)}/{bb.get('indep_vsx_binary_period_n', 0)} "
                f"({bb.get('indep_vsx_binary_period_exact_pct', 0)}%; category recovery {bb.get('indep_hw_vir_ea_eb_recovered', 0)}/{bb.get('indep_hw_vir_ea_eb_n', 0)})."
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
                "hot subdwarfs",
                "sdB",
                "sdB+WD",
                "HW Virginis",
                "LISA",
                "gravitational waves",
                "Gaia DR3",
                "ZTF",
                "eclipsing binaries",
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
    meta_path.write_text(json.dumps(meta, indent=2), encoding="utf-8")

    files_to_pack = [
        C16_DIR / "README.md",
        C16_DIR / "CHANGELOG.md",
        C16_DIR / "data" / "processed" / "phase1_summary.json",
        C16_DIR / "data" / "processed" / "c016_phase1_metrics.csv",
        C16_DIR / "data" / "processed" / "color16_hotsd_master.csv",
        C16_DIR / "data" / "processed" / "c016_spectroscopist_tap_in_targets.csv",
        C16_DIR / "data" / "processed" / "c016_v1_0_to_v1_1_transitions.csv",
        C16_DIR / "reports" / "c016_phase2_summary.json",
        C16_DIR / "reports" / "c016_final_report.md",
        C16_DIR / "figures" / "fig1_hotsd_5bucket_and_traps.png",
        C16_DIR / "figures" / "fig2_ellipsoidal_vs_reflection_and_lisa.png",
        C16_DIR / "figures" / "fig3_top_sdb_wd_and_hw_vir_showcase.png",
        C16_DIR / "figures" / "fig4_kiel_cmd_and_blind_benchmark.png",
        C16_DIR / "src" / "__init__.py",
        C16_DIR / "src" / "hotsd_math.py",
        C16_DIR / "src" / "step1_fetch_and_sweep.py",
        C16_DIR / "src" / "step2_classify_and_ephemerides.py",
        C16_DIR / "src" / "step3_report_and_figures.py",
        C16_DIR / "src" / "step4_build_zenodo_release.py",
        C16_DIR / "src" / "upload_to_zenodo.py",
        C16_DIR / "tests" / "test_hotsd_math.py",
        REL_DIR / "README.md",
        meta_path,
    ]
    existing = [p for p in files_to_pack if p.exists()]
    for stale in REL_DIR.glob("*_v1.0.*"):
        stale.unlink()
    manifest_lines = [f"{_sha256_file(p)}  {p.relative_to(C16_DIR).as_posix()}" for p in existing]
    manifest_path = REL_DIR / "MANIFEST_SHA256.txt"
    manifest_path.write_text("\n".join(manifest_lines) + "\n", encoding="utf-8")
    existing.append(manifest_path)

    zip_path = REL_DIR / ZIP_NAME
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for p in existing:
            zf.write(p, arcname=p.relative_to(C16_DIR).as_posix())
    print(
        f"Release ZIP built OK: {ZIP_NAME} ({zip_path.stat().st_size / (1024*1024):.2f} MB, "
        f"{len(existing)} files, md5={_md5_file(zip_path)})",
        flush=True,
    )


if __name__ == "__main__":
    main()
