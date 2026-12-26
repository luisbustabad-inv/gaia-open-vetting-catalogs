"""Step 4 (Color #20): Build SHA-256 verified Zenodo release ZIP and metadata JSON.

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import hashlib
import json
import sys
import zipfile
from pathlib import Path

SRC_DIR = Path(__file__).resolve().parent
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from dr4_exo_math import (
    BUCKET_EB_TRIPLE_OR_MIMIC,
    BUCKET_GAIA_REJ_ALIAS_OR_HALO,
    BUCKET_SOUTH_LOWZTF_OR_BRIGHT,
    BUCKET_UNRESOLVED_CAND,
    BUCKET_VALIDATED_EXOPLANET,
)

C20_DIR = Path(__file__).resolve().parents[1]
REL_DIR = C20_DIR / "zenodo_release"
ZIP_NAME = "gaia_dr4_exoplanet_transit_vetting_v1.0.zip"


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
    REL_DIR.mkdir(parents=True, exist_ok=True)
    p1 = json.loads((C20_DIR / "data" / "processed" / "phase1_summary.json").read_text(encoding="utf-8"))
    p2 = json.loads((C20_DIR / "reports" / "c020_phase2_summary.json").read_text(encoding="utf-8"))
    bc = p2["bucket_counts"]
    bb = p2["double_blind_benchmark"]

    rel_readme = [
        "# Independent ZTF DR & Multi-Survey Vetting of All 9,595 Gaia DR4 Exoplanet Candidates (v1.0)",
        "",
        (
            f"First Gaia DR4 catalog in the open-vetting series. Audits all **{p2['n_candidate_rows']:,}** candidate rows "
            f"(**{p2['n_unique_hosts']:,}** unique hosts; `{p2['n_multi_entry_hosts']}` dual-entry hosts) from "
            f"`gaiadr4.gaia_exoplanet_candidates` (which strictly contains `100%` of `gaiadr4.vari_planetary_transit`, "
            f"`1,007` rows) joined with `gaiadr4.nss_two_body_orbit`, `gaiadr4.nss_acceleration_astro` / companion masses, "
            f"`gaiadr4.vari_eclipsing_binary`, `gaiadr3.vari_planetary_transit`, IRSA Gaia `<=30\"` neighbor cones "
            f"(`min_sep = {p1.get('min_neighbor_sep_arcsec', 0.0):.3f}\"`, `0` self-matches), J2000 Harvard VizieR AAVSO VSX "
            f"(`NA` preserved; `VSX_GAIA_AUTO` excluded from ground truth), and unclipped dual-band SNAD ZTF DR "
            f"(`{p2['n_ztf_ge40_unique_hosts']:,}` unique hosts with `>=40` epochs, **`0` download errors**) using "
            f"`ref_epoch = 2017.5`, exact `TCB -> BJD_TDB` and `MJD_UTC -> BJD_TDB` conversions, official Gaia DR3 FLAME/GSP-Phot stellar radii (`{p1.get('n_flame_or_gspphot_radii', 0):,}` + `{p1.get('n_cmd_est_radii', 0):,}` CMD fallback), "
            f"always-median forced/BLS depths with night-aware odd/even & chromatic errors (`SAT_DEEP_EB` removed), `P/k` submultiple resolution "
            f"(`{p2['n_pk_resolved']}` fixed), **Trap #16** incompatible-period EB / PSF-blend flagging (`{p2['n_trap16_hier_triples']}`), "
            f"**Trap #18** sparse geometric permutation null test (`{p2['n_trap18_rejected']}/{p2['n_trap18_tested']}` sparse `ng <= 4` rejected), "
            f"and **Trap #19** hidden Gaia DR4 comment/flag vetting (`{p2['n_trap19_comment_vetoed']}` comment-vetoed, incl. "
            f"`{p2['n_trap19_troi_rejected']}` hidden `REJECTED` transits, plus `{bb['dr4_vari_eb_allsky_unique_hosts']}` unique `vari_eclipsing_binary` overlaps)."
        ),
        "",
        "## Trap #19 — Hidden Gaia DR4 `REJECTED` / `SB2` Flags",
        "`gaiadr4.vari_planetary_transit` omits the `comments` column present in `gaiadr4.gaia_exoplanet_candidates`, silently hiding `87 / 1,007` (`8.6%`) `REJECTED` transits along with `SB2`/`SPURIOUS` (`Gaia-3` = `HIP 66074`, RV-confirmed planet whose DR3 astrometric orbit is tagged `SPURIOUS` in DR4)/`DIB`/`SIB` flags and `21` unique hosts overlapping `gaiadr4.vari_eclipsing_binary`. See the full guide at https://github.com/luisbustabad-inv/gaia-open-vetting-catalogs/blob/main/SURVEY_TRAPS_GUIDE.md.",
        "",
        "## Important Note When Reading CSV Files in Python/pandas",
        "Always read Gaia `source_id` as `str` and disable default pandas NA parsing so classification labels like `\"NA\"` are preserved intact:",
        "```python",
        "import pandas as pd",
        "df = pd.read_csv(",
        "    \"data/processed/color20_dr4_exoplanet_master.csv\",",
        "    dtype={\"source_id\": str, \"gaia_candidate_id\": str, \"vsx_name\": str, \"vsx_type\": str, \"vsx_provenance\": str},",
        "    keep_default_na=False,",
        "    na_values=[\"\", \"null\", \"NULL\", \"nan\", \"NaN\"],",
        ")",
        "```",
        "",
        "- Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)",
        "- License: CC-BY 4.0 (data, figures, report) / MIT (code, tests)",
    ]
    (REL_DIR / "README.md").write_text("\n".join(rel_readme) + "\n", encoding="utf-8")

    meta = {
        "metadata": {
            "title": "Independent ZTF DR & Multi-Survey Vetting of All 9,595 Gaia DR4 Exoplanet Candidates (v1.0)",
            "upload_type": "dataset",
            "version": "1.0",
            "publication_date": "2026-12-26",
            "description": (
                f"Reproducible, unit-tested open-data vetting catalog auditing all {p2['n_candidate_rows']:,} candidate rows "
                f"({p2['n_unique_hosts']:,} unique hosts; {p2['n_multi_entry_hosts']} dual-entry hosts) in "
                f"gaiadr4.gaia_exoplanet_candidates (containing 100% of gaiadr4.vari_planetary_transit, 1,007 rows) "
                f"using exact Gaia DR4 ref_epoch=2017.5 astrometry, TCB->BJD_TDB & SNAD HMJD_UTC->BJD_TDB alignment (Trap #21), "
                f"NASA Exoplanet Archive toi/pscomppars disposition cross-match (separating confirmed KP/CP/pscomppars from TESS PC and FP), "
                f"official Gaia DR3 FLAME/GSP-Phot stellar radii ({p1.get('n_flame_or_gspphot_radii', 0):,} + {p1.get('n_cmd_est_radii', 0):,} CMD fallback), "
                f"IRSA <=30\" neighbor cones (0 self-matches), J2000 Harvard VizieR AAVSO VSX ('NA' preserved; "
                f"VSX_GAIA_AUTO excluded from ground truth), and unclipped dual-band SNAD ZTF DR "
                f"({p2['n_ztf_ge40_unique_hosts']:,} unique hosts >=40 epochs, 0 download errors). "
                f"Uses always-median transit/BLS depths, night-aware odd/even & chromatic error bars, SAT_DEEP_EB removal, "
                f"and strict separation of ZTF-quiet astrometric orbits into Bucket 2 ({p2['n_ztf_quiet_planetary_mass_asoi_le_13mjup']} well-constrained m2_upper <= 13 M_Jup). "
                f"Documents Trap #19: gaiadr4.vari_planetary_transit lacks a comments column, hiding 87/1,007 (8.6%) "
                f"REJECTED transits plus SB2/SPURIOUS (incl. Gaia-3)/DIB/SIB flags and {bb['dr4_vari_eb_allsky_unique_hosts']} unique hosts overlapping gaiadr4.vari_eclipsing_binary. "
                f"Also applies Trap #16 incompatible-period EB / PSF-blend flagging ({p2['n_trap16_hier_triples']}), "
                f"P/k submultiple resolution ({p2['n_pk_resolved']}), and Trap #18 sparse permutation null test "
                f"({p2['n_trap18_rejected']}/{p2['n_trap18_tested']} sparse ng <= 4 rejected). "
                f"Final 5-bucket classification: "
                f"{bc.get(BUCKET_VALIDATED_EXOPLANET, 0)} ZTF-detected Gaia-TROI transit candidates (0 ASOI/RVOI; "
                f"{p2['n_ztf_detected_strong_planetary_troi']} strong SNR>=5/LONO>=5/Rp<=1.8 R_Jup, "
                f"{p2['n_ztf_detected_unlisted_new_troi']} truly unlisted NOT_IN_VSX), "
                f"{bc.get(BUCKET_EB_TRIPLE_OR_MIMIC, 0)} EBs/incompatible blends/rotator mimics, "
                f"{bc.get(BUCKET_GAIA_REJ_ALIAS_OR_HALO, 0)} Gaia-rejected/alias/halo FPs, "
                f"{bc.get(BUCKET_UNRESOLVED_CAND, 0):,} unresolved/ZTF-quiet candidates, and "
                f"{bc.get(BUCKET_SOUTH_LOWZTF_OR_BRIGHT, 0):,} southern/low-ZTF/saturated hosts. "
                f"Double-blind benchmark: {bb['known_troi_ztf_confirmed']}/{bb['known_troi_ztf_measurable']} "
                f"({bb['known_troi_non_eb_specificity_pct']}%) ZTF-detected known TROIs retained without false EB veto; "
                f"{bb['vsx_indep_eclipsers_caught_eb_or_rej']}/{bb['vsx_indep_eclipsers_total']} "
                f"({bb['vsx_indep_eclipsers_caught_pct']}%, small N=10 sample) independent VSX EBs caught."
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
                "Gaia DR4",
                "exoplanets",
                "vari_planetary_transit",
                "ZTF",
                "eclipsing binaries",
                "hierarchical triples",
                "open data",
                "catalog vetting",
                "BJD_TDB",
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
    meta_path = REL_DIR / "zenodo_metadata_v1.0.json"
    meta_path.write_text(json.dumps(meta, indent=2, allow_nan=False) + "\n", encoding="utf-8")

    files_to_pack = [
        C20_DIR / "README.md",
        C20_DIR / "workers_config.json",
        C20_DIR / "data" / "processed" / "phase1_summary.json",
        C20_DIR / "data" / "processed" / "color20_dr4_exoplanet_master.csv",
        C20_DIR / "data" / "processed" / "c020_validated_exoplanets_master.csv",
        C20_DIR / "data" / "processed" / "c020_eb_triples_and_rejected_master.csv",
        C20_DIR / "reports" / "c020_phase2_summary.json",
        C20_DIR / "reports" / "c020_all_9595_decisions_ledger.csv",
        C20_DIR / "reports" / "c020_final_report.md",
        C20_DIR / "figures" / "fig1_dr4_exo_5bucket_and_trap19.png",
        C20_DIR / "figures" / "fig2_ztf_vs_gaia_transit_depths_and_masses.png",
        C20_DIR / "figures" / "fig3_ztf_confirmed_dr4_transits_and_eb_mimics.png",
        C20_DIR / "figures" / "fig4_double_blind_benchmark_and_cmd.png",
        C20_DIR / "src" / "__init__.py",
        C20_DIR / "src" / "dr4_exo_math.py",
        C20_DIR / "src" / "step1_fetch_and_sweep.py",
        C20_DIR / "src" / "step2_classify_and_vet.py",
        C20_DIR / "src" / "step3_report_and_figures.py",
        C20_DIR / "src" / "step4_build_zenodo_release.py",
        C20_DIR / "src" / "upload_to_zenodo.py",
        C20_DIR / "tests" / "test_dr4_exo_math.py",
        REL_DIR / "README.md",
        meta_path,
    ]
    existing = [p for p in files_to_pack if p.exists()]
    manifest_lines = [f"{_sha256_file(p)}  {p.relative_to(C20_DIR).as_posix()}" for p in existing]
    manifest_path = REL_DIR / "MANIFEST_SHA256.txt"
    manifest_path.write_text("\n".join(manifest_lines) + "\n", encoding="utf-8")
    existing.append(manifest_path)

    zip_path = REL_DIR / ZIP_NAME
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for p in existing:
            zf.write(p, arcname=p.relative_to(C20_DIR).as_posix())
    print(
        f"Release ZIP built OK: {ZIP_NAME} ({zip_path.stat().st_size / (1024*1024):.2f} MB, "
        f"{len(existing)} files, md5={_md5_file(zip_path)})",
        flush=True,
    )


if __name__ == "__main__":
    main()
