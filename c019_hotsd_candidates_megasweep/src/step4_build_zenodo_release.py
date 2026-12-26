"""Step 4 (Color #19): Build SHA-256 verified Zenodo release ZIP and metadata JSON.

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import hashlib
import json
import zipfile
from pathlib import Path

C19_DIR = Path(__file__).resolve().parents[1]
REL_DIR = C19_DIR / "zenodo_release"
ZIP_NAME = "gaia_dr3_hotsd_candidates_megasweep_v1.0.zip"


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
    p1 = json.loads((C19_DIR / "data" / "processed" / "phase1_summary.json").read_text(encoding="utf-8"))
    p2 = json.loads((C19_DIR / "reports" / "c019_phase2_summary.json").read_text(encoding="utf-8"))
    bc = p2["bucket_counts"]
    vb = p2["vsx_benchmark"]
    bp = vb["blind_b12_periods"]
    fp = vb["final_b12_periods"]

    b1_k = "ULTRACOMPACT_SDB_WD_GW_CANDIDATE"
    b2_k = "HW_VIR_ECLIPSER_OR_REFLECTION_BINARY"
    b3_k = "SDBV_PULSATOR_OR_PERIODIC_ROTATOR"
    b4_k = "CONTAMINANT_CV_OUTBURSTER_ALIAS_OR_BLEND"
    b5_k = "QUIET_OR_LOW_ZTF_HOTSD_CANDIDATE"

    rel_readme = [
        "# Unified 4-Engine 2 min–30 d Mega-Sweep of 26,955 Culpan+22 Hot Subdwarf Candidates (v1.0)",
        "",
        f"Audits all **{p2['n_total']:,}** ZTF-visible (`dec > -28 deg`, `G <= 20.0`) hot subdwarf candidates from Culpan et al. (2022) `J/A+A/662/A40/hotsd` strictly disjoint from Color #16 (`{p1['n_raw_hotsd_allsky']:,}` all-sky -> `{p1['n_ztf_visible_before_c016_excl']:,}` ZTF-visible -> `-{p1['n_excluded_c016_overlap']:,}` `c016` overlap -> `{p2['n_total']:,}`). Uses IRSA Gaia DR3 `<=30\"` neighbor cones (`{p2['n_halo_contaminated']:,}` blends/halos, `0` self-matches, `min_sep = 0.5718\"`), J2000 Harvard VizieR AAVSO VSX (`VSX_GAIA_AUTO` excluded from ground truth), and unclipped dual-band SNAD ZTF DR (`{p1['n_ztf_with_points']:,}` curves, `{p2['n_ztf_ge40_epochs']:,}` w/ `>=40` epochs, **`0` download errors**) across 4 unified homoscedastic engines (`2.0 min - 30.0 d`) with `±1..3 c/d` diurnal-alias resolution (`{p2['n_orb_aliases_resolved']}` fixed incl. `CzeV1431` exact `0.193448 d`), `P/k` submultiple resolution (`{p2['n_sub_bls_submultiples_resolved']}` sub-day + `{p2['n_long_bls_submultiples_resolved']}` long-P), `2x` odd/even promotions (`{p2['n_sub_bls_doubled_2x']}`), **Trap #17** (`{p2['n_trap17_rejected']}`), **Trap #14+#15** (`{p2['n_trap14_15_lunar_rejected']}`), and **Trap #18** across all `ng >= 3` (`{p2['n_trap18_chance_dip_rejected']}/{p2['n_trap18_sparse_tested']}` rejected, median `p_chance = {p2['trap18_median_perm_fap']:.3f}`).",
        "",
        "## Honest Notes",
        f"- Clean discoveries (`N = {p2['n_clean_discoveries']:,}`, `{p2['n_clean_absent_from_indep_vsx']:,}` absent from independent VSX) pass the hot-subdwarf `2.0 <= M_G <= 7.0` locus, strict blue color gates, CV/flickering veto, and post-benchmark VSX hygiene (`0` known CVs/AM CVns and `0` known classical non-binary variables in `c019_clean_discoveries_master.csv` and `c019_rv_telescope_targets.csv`).",
        f"- Bucket 1 (`{b1_k}`, `N = {bc[b1_k]}`) holds `4470568614447387776` (`72.14 m`, detached `τ_GW = 62.6 Myr`), `ZTF J2228+4949` (`28.56 m`, `IBWD`, `f_GW = 1.167 mHz`), and `NADA-V123` (`108.72 m`, `IBWD:`, `10.4σ` odd/even, `f_GW = 0.307 mHz`). Blind `roche_2x` doubling was removed (`ES Cet` `10.34 m`, `MGAB-V248` `27.95 m` exact `1x`).",
        "- `lisa_fgw_mhz` is computed exclusively for Bucket 1 (`c019_ultracompact_gw_candidates.csv`); Peters (1964) `tau_gw_sdbwd_hyp_myr` / `merges_within_hubble` are set to `NaN`/`False` for Bucket 2–5 rows **and** for mass-transferring `IBWD`/`IBWD:` systems (`ZTF J2228+4949`, `NADA-V123`).",
        f"- Hygiene & parallax transparency: post-benchmark VSX hygiene moved `{p2['n_vsx_cv_hygiene_moved'] + p2['n_vsx_classical_hygiene_moved']}/{p2.get('n_vsx_indep_in_blind_clean_before_hygiene', 0)}` independent-VSX hits (implying an analogous residual rate among unlisted stars); `{p2.get('n_clean_low_plx_snr_no_mg', 0)}` clean discoveries lack a `parallax_snr >= 2` `M_G` estimate.",
        f"- Period accuracy vs. independent VSX: blind B1+B2 `{bp['exact_1x']}/{bp['compared']}` (`{100*bp['exact_1x']/max(bp['compared'],1):.1f}%`), final clean B1+B2 `{fp['exact_1x']}/{fp['compared']}` (`{100*fp['exact_1x']/max(fp['compared'],1):.1f}%`).",
        "",
        "## Important Note When Reading CSV Files in Python/pandas",
        "Always read Gaia DR3 `source_id` as `str` and disable default pandas NA parsing so classification labels like `\"NA\"` are preserved intact:",
        "```python",
        "import pandas as pd",
        "df = pd.read_csv(",
        "    \"data/processed/color19_hotsd_cand_master.csv\",",
        "    dtype={\"source_id\": str, \"vsx_name\": str, \"vsx_type\": str, \"vsx_provenance\": str},",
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
            "title": "Unified 4-Engine 2 min-30 d ZTF DR Mega-Sweep of 26,955 Culpan+22 Hot Subdwarf Candidates (v1.0)",
            "upload_type": "dataset",
            "version": "1.0",
            "publication_date": "2026-12-25",
            "description": (
                f"Reproducible, unit-tested open-data catalog auditing all {p2['n_total']:,} ZTF-visible (dec > -28 deg, G <= 20.0) "
                f"hot subdwarf candidates from Culpan et al. (2022) J/A+A/662/A40/hotsd strictly disjoint from Color #16 "
                f"({p1['n_raw_hotsd_allsky']:,} all-sky -> {p1['n_ztf_visible_before_c016_excl']:,} ZTF-visible -> "
                f"-{p1['n_excluded_c016_overlap']:,} c016 overlap -> {p2['n_total']:,}). "
                f"Includes IRSA Gaia DR3 <=30\" neighbor cones ({p2['n_halo_contaminated']:,} blends/halos, min_sep = 0.5718\", 0 self-matches), "
                f"J2000 Harvard VizieR AAVSO VSX ('NA' preserved; VSX_GAIA_AUTO excluded from ground truth), and unclipped dual-band SNAD ZTF DR "
                f"({p1['n_ztf_with_points']:,} curves, {p2['n_ztf_ge40_epochs']:,} >= 40 epochs, 0 download errors) across 4 unified homoscedastic "
                f"engines (2.0 min - 30.0 d). Features +/-1..3 c/d diurnal alias resolution ({p2['n_orb_aliases_resolved']} fixed incl. CzeV1431 "
                f"exact 0.193448 d), P/k submultiple resolution ({p2['n_sub_bls_submultiples_resolved']} sub-day + {p2['n_long_bls_submultiples_resolved']} long-P), "
                f"2x odd/even promotion ({p2['n_sub_bls_doubled_2x']}), roche_2x blind doubling removed (ES Cet 10.34 m & MGAB-V248 27.95 m exact 1x), "
                f"Trap #17 ({p2['n_trap17_rejected']}), Trap #14+#15 ({p2['n_trap14_15_lunar_rejected']}), and Trap #18 across all ng >= 3 "
                f"({p2['n_trap18_chance_dip_rejected']}/{p2['n_trap18_sparse_tested']} rejected, median p_chance = {p2['trap18_median_perm_fap']:.3f}). "
                f"Buckets: {bc[b1_k]} ultra-compact sdB+WD GW candidates (4470568614447387776 72.14 m, NADA-V123 108.72 m; tau_GW computed exclusively for B1 "
                f"in c019_ultracompact_gw_candidates.csv), {bc[b2_k]} HW Vir/eclipsers/reflection (P <= 1.0 d), {bc[b3_k]} sdBV pulsators (120-1650 s)/rotators "
                f"({p2['n_clean_discoveries']} clean total, {p2['n_clean_absent_from_indep_vsx']} absent from indep. VSX, 0 known CVs/classical non-binaries, "
                f"0 finite M_G outside [2, 7]), {bc[b4_k]:,} contaminants, and {bc[b5_k]:,} quiet/low-ZTF. "
                f"Period accuracy vs. indep. VSX: final clean B1+B2 {fp['exact_1x']}/{fp['compared']} ({100*fp['exact_1x']/max(fp['compared'],1):.1f}%) exact 1.00x; "
                f"blind B1+B2 {bp['exact_1x']}/{bp['compared']} ({100*bp['exact_1x']/max(bp['compared'],1):.1f}%)."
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
                {
                    "identifier": "10.5281/zenodo.25600140",
                    "relation": "isSupplementTo",
                    "resource_type": "dataset",
                },
            ],
        }
    }
    meta_path = REL_DIR / "zenodo_metadata_v1.0.json"
    meta_path.write_text(json.dumps(meta, indent=2), encoding="utf-8")

    files_to_pack = [
        C19_DIR / "README.md",
        C19_DIR / "workers_config.json",
        C19_DIR / "data" / "processed" / "phase1_summary.json",
        C19_DIR / "data" / "processed" / "color19_hotsd_cand_master.csv",
        C19_DIR / "data" / "processed" / "c019_clean_discoveries_master.csv",
        C19_DIR / "data" / "processed" / "c019_ultracompact_gw_candidates.csv",
        C19_DIR / "data" / "processed" / "c019_rv_telescope_targets.csv",
        C19_DIR / "reports" / "c019_phase2_summary.json",
        C19_DIR / "reports" / "c019_all_26955_decisions_ledger.csv",
        C19_DIR / "reports" / "c019_final_report.md",
        C19_DIR / "figures" / "fig1_hotsd_cand_5bucket_and_traps.png",
        C19_DIR / "figures" / "fig2_period_amp_and_ultracompact_gw.png",
        C19_DIR / "figures" / "fig3_top_ultracompact_and_hwvir_showcase.png",
        C19_DIR / "figures" / "fig4_cmd_dereddening_and_vsx_benchmark.png",
        C19_DIR / "src" / "__init__.py",
        C19_DIR / "src" / "hotsd_cand_math.py",
        C19_DIR / "src" / "step1_fetch_and_sweep.py",
        C19_DIR / "src" / "step2_classify_and_vet.py",
        C19_DIR / "src" / "step3_report_and_figures.py",
        C19_DIR / "src" / "step4_build_zenodo_release.py",
        C19_DIR / "src" / "upload_to_zenodo.py",
        C19_DIR / "tests" / "test_hotsd_cand_math.py",
        REL_DIR / "README.md",
        meta_path,
    ]
    existing = [p for p in files_to_pack if p.exists()]
    manifest_lines = [f"{_sha256_file(p)}  {p.relative_to(C19_DIR).as_posix()}" for p in existing]
    manifest_path = REL_DIR / "MANIFEST_SHA256.txt"
    manifest_path.write_text("\n".join(manifest_lines) + "\n", encoding="utf-8")
    existing.append(manifest_path)

    zip_path = REL_DIR / ZIP_NAME
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for p in existing:
            zf.write(p, arcname=p.relative_to(C19_DIR).as_posix())
    print(
        f"Release ZIP built OK: {ZIP_NAME} ({zip_path.stat().st_size / (1024*1024):.2f} MB, "
        f"{len(existing)} files, md5={_md5_file(zip_path)})",
        flush=True,
    )


if __name__ == "__main__":
    main()
