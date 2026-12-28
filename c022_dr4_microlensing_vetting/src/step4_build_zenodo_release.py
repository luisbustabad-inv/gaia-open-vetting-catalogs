"""Phase 4 (Color #22): Package verified standalone Zenodo release ZIP (`v1.0`).

Guarantees byte-for-byte parity across ``c022/README.md``, ``zenodo_release/README.md``,
and the ZIP's internal ``README.md``.

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import hashlib
import json
import shutil
import zipfile
from pathlib import Path

C22_ROOT = Path(__file__).resolve().parents[1]
REPO_README = C22_ROOT / "README.md"
REL_DIR = C22_ROOT / "zenodo_release"
ZIP_PATH = REL_DIR / "gaia_dr4_microlensing_vetting_v1.0.zip"
META_PATH = REL_DIR / "zenodo_metadata_v1.0.json"
MANIFEST_PATH = REL_DIR / "MANIFEST_SHA256.txt"
REL_README = REL_DIR / "README.md"
PHASE2_JSON = C22_ROOT / "reports" / "c022_phase2_summary.json"


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def main() -> None:
    REL_DIR.mkdir(parents=True, exist_ok=True)
    readme_txt = REPO_README.read_text(encoding="utf-8")
    if "](../" in readme_txt:
        raise ValueError("Canonical c022/README.md contains '../' links escaping the standalone ZIP!")
    shutil.copyfile(REPO_README, REL_README)

    js = json.loads(PHASE2_JSON.read_text(encoding="utf-8"))
    bc = js["bucket_counts"]
    t22 = js["trap22_audit"]
    ztf_vis = js["survey_coverage"]["ztf_visible_dec_gt_m28"]
    n_comp_ok = js["survey_coverage"].get("n_companion_tables_ok", 12)
    n_comp_att = js["survey_coverage"].get("n_companion_tables_attempted", 12)
    n_pi_ex0 = t22.get("pinned_pi_e_exact_zero_error", 0)
    n_pi_ulp = t22.get("pinned_pi_e_sub_1e6_error", 0)
    n_ir_clean = js["survey_coverage"].get("neowise_ir_clean_uncrowded", 0)

    include_rel = [
        "zenodo_release/README.md",
        "data/processed/color22_dr4_microlensing_master.csv",
        "data/processed/c022_dark_lens_and_astrometric_candidates.csv",
        "data/processed/c022_direct_gould_masses.csv",
        "data/processed/c022_literature_companion_candidates.csv",
        "data/processed/c022_phase1_raw_metrics.csv",
        "data/processed/phase1_summary.json",
        "reports/c022_final_report.md",
        "reports/c022_phase2_summary.json",
        "figures/fig1_dr4_microlens_5bucket_and_trap22.png",
        "figures/fig2_astrometric_theta_e_and_sky_map.png",
        "figures/fig3_clean_microlens_vs_repeating_impostors.png",
        "figures/fig4_timescale_te_vs_magnification_and_mass.png",
        "src/__init__.py",
        "src/dr4_microlens_math.py",
        "src/step1_fetch_and_sweep.py",
        "src/step2_classify_and_vet.py",
        "src/step3_report_and_figures.py",
        "src/step4_build_zenodo_release.py",
        "src/upload_to_zenodo.py",
        "tests/test_dr4_microlens_math.py",
        "tests/test_c022_audit.py",
    ]
    manifest_lines = []
    entries: list[tuple[str, bytes]] = []
    for rel in include_rel:
        fp = C22_ROOT / rel
        if not fp.exists():
            raise FileNotFoundError(f"Missing release file: {fp}")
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

    with zipfile.ZipFile(ZIP_PATH, "r") as zf:
        bad = zf.testzip()
        if bad is not None:
            raise RuntimeError(f"Corrupted ZIP entry: {bad}")
        for line in manifest_txt.strip().splitlines():
            exp_h, arcname = line.split("  ", 1)
            if _sha256_bytes(zf.read(arcname)) != exp_h:
                raise RuntimeError(f"SHA-256 mismatch for {arcname}")
        assert zf.read("README.md") == REPO_README.read_bytes(), "README parity check failed!"

    zip_bytes = ZIP_PATH.read_bytes()
    zip_md5 = hashlib.md5(zip_bytes).hexdigest()

    meta = {
        "metadata": {
            "title": "All-Sky Multi-Survey Audit of All 1,360 Gaia DR4 Gravitational Microlensing Candidates (v1.0)",
            "upload_type": "dataset",
            "version": "1.0",
            "publication_date": "2026-12-28",
            "description": (
                f"<p>Reproducible, unit-tested open-data multi-survey vetting catalog auditing 100% of "
                f"<code>gaiadr4.vari_microlensing</code> (N = 1,360 unique 64-bit source_ids; {ztf_vis} ZTF-visible "
                f"at dec &gt; -28&deg;, 1,360 all-sky NEOWISE-R) against {n_comp_ok}/{n_comp_att} Gaia DR4 companion tables "
                f"(incl. <code>nss_acceleration_astro</code> &amp; <code>vari_short_timescale</code>), "
                f"<code>gaiadr3.vari_microlensing</code>, Cambridge Gaia Science Alerts, IRSA DR3 &le;30&Prime; "
                f"neighbor cones, NASA GSFC HEASARC TAP AAVSO VSX (<code>aavsovsx</code>, &le;2.5&Prime;, &quot;NA&quot;-safe), "
                f"IRSA TAP AllWISE (<code>allwise_p3as_psd</code>, &le;3.0&Prime; at 2010.5), "
                f"10.5-year NEOWISE-R ({n_ir_clean} uncrowded IR-vetted; W1 &lt; 7.0 saturation &amp; &le;6&Prime; crowding guards), "
                f"and unclipped SNAD ZTF DR light curves (HMJD_UTC &rarr; BJD_TDB, 12h color pairing, 35d episode clustering).</p>"
                f"<p><b>5-Bucket Summary:</b> {bc['CLEAN_ASTROMETRIC_OR_LONG_TE_DARK_LENS_CANDIDATE']} "
                f"dark-lens / valid-&theta;_E / t_E&ge;100 d candidates (spotlighting <code>GaiaDR4-ULENS-0826</code> "
                f"Izanamisia at 13.1&sigma;, <code>GaiaDR4-ULENS-0059</code>, and <code>GaiaDR4-ULENS-0521</code> Anubysia), "
                f"{bc['CLEAN_STANDARD_PHOTOMETRIC_MICROLENSING_CANDIDATE']} clean standard microlensing events, "
                f"{bc['CROWDED_BLEND_OR_AMBIGUOUS_FIT_NEEDING_FOLLOWUP']} crowded/ambiguous fits, "
                f"{bc['REPEATING_ERUPTIVE_CV_YSO_AGN_OR_LPV_IMPOSTOR']} repeating CV/YSO/AGN/LPV impostors, "
                f"and {bc['DEGENERATE_FIT_PINNED_BOUNDARY_OR_SCANANGLE_ARTIFACT']} degenerate/pinned/scan-angle "
                f"artifacts. <b>Trap #22:</b> 5197.5 d mixed epoch offset, "
                f"{t22.get('missing_from_gaia_source_all_source_only', 0)}/1,360 <code>in_gaia_source=False</code> orphan "
                f"rescued from <code>all_source_astrometry</code>/<code>all_source_photometry</code>, "
                f"{t22['pinned_pi_e_zero_error']}/{t22['pi_e_positive_total']} zero/1-ULP error &pi;_E "
                f"({n_pi_ex0} exact 0.0 + {n_pi_ulp} &lt;1e-6), "
                f"{t22['theta_e_negative']} negative &theta;_E, "
                f"{t22['theta_e_naive_3sig_vetoed']}/{t22['theta_e_naive_3sig']} naive &theta;_E&ge;3&sigma; vetoed "
                f"({t22['joint_valid_m_lens_count']} joint valid M_lens, incl. Gaia19bld). "
                f"Includes companion tables <code>c022_direct_gould_masses.csv</code> (8 rows) and "
                f"<code>c022_literature_companion_candidates.csv</code> (28 Gaia DR4 Table B.1 / 8 Kaczmarek+26).</p>"
            ),
            "creators": [{"name": "Bustabad Alonso, Luis", "orcid": "0009-0007-7015-0353"}],
            "access_right": "open",
            "license": "cc-by-4.0",
            "keywords": [
                "Gaia DR4", "microlensing", "gravitational microlensing", "isolated black holes",
                "astrometric microlensing", "NEOWISE-R", "ZTF", "open data", "vetting catalog",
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
