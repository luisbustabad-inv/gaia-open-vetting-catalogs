"""Offline checks for positional matches, service failures, and external-audit upgrades."""

from __future__ import annotations

import math
import sys
from pathlib import Path
from unittest.mock import Mock, patch

import numpy as np
import pandas as pd
import pytest

C22_ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = C22_ROOT / "src"
REPO_ROOT = C22_ROOT.parent
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

import dr4_microlens_math as mm
import step1_fetch_and_sweep as sw


def test_id_change_and_many_to_one() -> None:
    new = pd.DataFrame(dict(source_id=["x", "y"], ra=[2.0, 9.0], dec=[-20.0, 0.0]))
    old = pd.DataFrame(dict(source_id=["a", "b", "z"], ra=[2.0, 2.00001, 9.1], dec=[-20.0, -20.0, 0.0]))
    assert sw._dr3_sky_matches(new, old) == (2, {"x"})


def _request(content: bytes) -> tuple[bool, list[dict[str, str]]]:
    reply = Mock(status_code=200, content=content)
    with patch.object(sw.requests, "get", return_value=reply), patch.object(sw.time, "sleep"):
        return sw._vizier_cone_one("B/vsx/vsx", 1.0, 1.0, 2.5, "Name,Type,Period")


def test_hidden_server_error() -> None:
    assert _request(b"#INFO\tError=STDB_ERR\n#RESOURCE=\n") == (False, [])
    assert _request(b"#INFO\tserver\n# Report from: stdb_conn_dbms, Status: STDB_ERR\n#RESOURCE=\n") == (False, [])
    assert _request(b"<html>not available</html>") == (False, [])


def test_empty_and_valid_vizier() -> None:
    assert _request(b"#INFO\tserver\n#RESOURCE=\n#Name:\n#Title:\n") == (True, [])
    assert _request(b"#INFO\tserver\n#RESOURCE=test\n_r\tName\tType\narcsec\t \t \n---\t----\t----\n0.1\tN\tNA\n") == (
        True,
        [{"_r": "0.1", "Name": "N", "Type": "NA"}],
    )


def _base_valid_theta_row(**over: object) -> dict[str, object]:
    d: dict[str, object] = {
        "paczynski0_u0": 0.63, "paczynski0_u0_error": 0.04,
        "paczynski0_te": 80.0, "paczynski0_te_error": 4.5,
        "paczynski0_tmax": 2800.0, "paczynski0_chi2_dof": 0.05,
        "paczynski1_u0": 0.638, "paczynski1_u0_error": 0.04,
        "paczynski1_te": 79.3, "paczynski1_te_error": 4.5,
        "paczynski1_tmax": 2800.0, "paczynski1_chi2_dof": 0.05,
        "paczynski1_fs_g": 0.90,
        "paczynski2_parallax_north": 0.02, "paczynski2_parallax_north_error": 0.0,
        "paczynski2_parallax_east": 0.02, "paczynski2_parallax_east_error": 0.0,
        "paczynski2_t0_parallax": 2800.0 + 5197.5,
        "paczynski3_einstein_radius": 2.1, "paczynski3_einstein_radius_error": 0.45,
        "paczynski3_chi2_dof": 1.2, "paczynski3_varpi_source": 0.15, "paczynski3_varpi_source_error": 0.08,
        "phot_g_scanangle_sig24": 1.0, "phot_g_corr_ipd": 0.05, "astro_scanangle_sig35": 1.0,
        "halo_class": "CLEAN_ISOLATED",
        "ztf_clean_vettable": True,
        "neowise_ir_vetted": True,
        "neo_crowded_6arc": False,
    }
    d.update(over)
    return d


def test_uncertain_gaia_alert_uv_colon_preserves_bucket1_arawnisia() -> None:
    raw = _base_valid_theta_row(
        vsx_name="Gaia19dae",
        vsx_type="UV:",
        vsx_provenance="VSX_GAIA_ALERT",
    )
    ev = mm.evaluate_paczynski_and_lens_physics(raw)
    b, sc, _, tags = mm.classify_dr4_microlens_candidate(dict(raw, **ev))
    assert b == mm.BUCKET_CLEAN_ASTROMETRIC_OR_LONG_TE_DARK_LENS
    assert sc == "CLEAN_ASTROMETRIC_THETA_E_CANDIDATE"
    assert "VSX_UNCERTAIN_GAIA_ALERT_TAG" in tags

    # A firm non-uncertain CV tag on a Gaia alert must still route to Bucket 4.
    raw_cv = dict(raw, vsx_type="CV")
    b_cv, _, _, _ = mm.classify_dr4_microlens_candidate(dict(raw_cv, **ev))
    assert b_cv == mm.BUCKET_REPEATING_ERUPTIVE_OR_VARIABLE_IMPOSTOR


def test_periodic_ell_variable_source_not_impostor_velysia() -> None:
    raw = _base_valid_theta_row(
        paczynski1_te=128.3, paczynski1_te_error=2.9, paczynski1_u0=0.43,
        paczynski3_chi2_dof=4.58,
        halo_class="GAIA_NEIGHBOR_BLEND_2P5ARC",
        ztf_clean_vettable=False,
        neowise_ir_vetted=False,
        neo_crowded_6arc=True,
        vsx_name="OGLE-BLG-ELL-010538",
        vsx_type="ELL",
        vsx_provenance="VSX_INDEPENDENT",
    )
    ev = mm.evaluate_paczynski_and_lens_physics(raw)
    b, sc, _, tags = mm.classify_dr4_microlens_candidate(dict(raw, **ev))
    assert b == mm.BUCKET_CROWDED_BLEND_OR_AMBIGUOUS_FOLLOWUP
    assert sc == "SEVERE_2P5ARC_NEIGHBOR_BLEND"
    assert "VSX_PERIODIC_VARIABLE_SOURCE" in tags

    # Even when completely isolated and Gaia-only, a smooth ELL variable goes to Bucket 3, NOT Bucket 4!
    raw_iso = dict(raw, halo_class="CLEAN_ISOLATED", paczynski3_chi2_dof=1.1, neo_crowded_6arc=False)
    ev_iso = mm.evaluate_paczynski_and_lens_physics(raw_iso)
    b_iso, sc_iso, _, _ = mm.classify_dr4_microlens_candidate(dict(raw_iso, **ev_iso))
    assert b_iso == mm.BUCKET_CROWDED_BLEND_OR_AMBIGUOUS_FOLLOWUP
    assert sc_iso == "VARIABLE_SOURCE_NEEDS_BASELINE_MODEL"


def test_ztf_episode_clustering_35d_and_paired_12h_color() -> None:
    rng = np.random.default_rng(7)
    t_base = np.sort(rng.uniform(58300.0, 59900.0, 100))
    fc_base = np.where(np.arange(100) % 2 == 0, "zg", "zr")
    mag_base = 18.0 + rng.normal(0.0, 0.02, 100)
    # Two separate out-of-event outburst episodes separated by > 35 d (>= 2 nights each)
    # plus in-event simultaneous zg/zr pairs near tmax (59000.5 BJD ~ 59000.0 MJD).
    t_extra = np.array([58500.1, 58505.1, 59600.1, 59604.1, 58999.0, 58999.1, 59001.0, 59001.1, 59003.0, 59003.1])
    fc_extra = np.array(["zg", "zr", "zg", "zr", "zg", "zr", "zg", "zr", "zg", "zr"])
    mag_extra = np.array([16.0, 16.1, 16.2, 16.3, 17.0, 17.03, 16.8, 16.84, 17.1, 17.12])
    df_z = pd.DataFrame({
        "oid": np.where(np.concatenate([fc_base, fc_extra]) == "zg", "1", "2"),
        "filtercode": np.concatenate([fc_base, fc_extra]),
        "mjd": np.concatenate([t_base, t_extra]),
        "mag": np.concatenate([mag_base, mag_extra]),
        "magerr": [0.02] * (len(t_base) + len(t_extra)),
        "catflags": [0] * (len(t_base) + len(t_extra)),
    })
    res = mm.analyze_ztf_microlens_curve(df_z, ra_deg=270.0, dec_deg=15.0, tmax_bjd_tdb=2459000.5, te_d=25.0, phot_g_mean_mag=18.0)
    assert res["ztf_repeating_outburst_flag"] is True
    assert res["ztf_n_outburst_episodes_35d"] == 2
    assert res["ztf_in_event_n_pairs_12h"] >= 3
    assert math.isfinite(res["ztf_in_event_paired_color_diff_12h"])
    assert res["ztf_in_event_paired_color_diff_12h"] < 0.08


def test_pinned_pi_e_exact_zero_vs_sub_1e6_split_and_theta_diagnostic() -> None:
    ev_zero = mm.evaluate_paczynski_and_lens_physics(_base_valid_theta_row(
        paczynski2_parallax_north=0.1, paczynski2_parallax_north_error=0.0,
        paczynski2_parallax_east=0.1, paczynski2_parallax_east_error=0.0,
    ))
    assert ev_zero["pinned_pi_e_zero_error"] is True
    assert ev_zero["pinned_pi_e_exact_zero_error"] is True
    assert ev_zero["pinned_pi_e_sub_1e6_error"] is False
    assert ev_zero["astrom_theta_e_diagnostic"] == "VALID_CLEAN_THETA_E"

    ev_ulp = mm.evaluate_paczynski_and_lens_physics(_base_valid_theta_row(
        paczynski2_parallax_north=0.1, paczynski2_parallax_north_error=4.3e-19,
        paczynski2_parallax_east=0.1, paczynski2_parallax_east_error=4.3e-19,
        paczynski3_einstein_radius=-1.2, paczynski3_einstein_radius_error=0.5,
    ))
    assert ev_ulp["pinned_pi_e_zero_error"] is True
    assert ev_ulp["pinned_pi_e_exact_zero_error"] is False
    assert ev_ulp["pinned_pi_e_sub_1e6_error"] is True
    assert "NEGATIVE_THETA_E" in ev_ulp["astrom_theta_e_diagnostic"]


def test_companion_csvs_and_ulens_ids_and_forensic_audit_when_present() -> None:
    master_p = C22_ROOT / "data" / "processed" / "color22_dr4_microlensing_master.csv"
    dark_p = C22_ROOT / "data" / "processed" / "c022_dark_lens_and_astrometric_candidates.csv"
    dm_p = C22_ROOT / "data" / "processed" / "c022_direct_gould_masses.csv"
    lit_p = C22_ROOT / "data" / "processed" / "c022_literature_companion_candidates.csv"
    if not (master_p.exists() and dark_p.exists() and dm_p.exists() and lit_p.exists()):
        pytest.skip("c022 upgraded outputs not generated yet.")

    df = pd.read_csv(master_p, dtype={"source_id": str, "matched_dr3_ml_sid": str}, keep_default_na=False, na_values=mm.SAFE_NA_VALUES)
    assert len(df) == 1360
    assert df["gaia_dr4_ulens_id"].nunique() == 1360
    assert df["gaia_dr4_ulens_id"].str.startswith("GaiaDR4-ULENS-").all()

    # Exact pi_E split check: 819 + 141 = 960.
    ex0 = int(df["pinned_pi_e_exact_zero_error"].astype(str).str.lower().isin(("true", "1")).sum())
    ulp = int(df["pinned_pi_e_sub_1e6_error"].astype(str).str.lower().isin(("true", "1")).sum())
    tot = int(df["pinned_pi_e_zero_error"].astype(str).str.lower().isin(("true", "1")).sum())
    assert ex0 + ulp == tot

    # Key astrophysical benchmarks.
    by_sid = df.set_index("source_id")
    assert by_sid.loc["1863548552693642496", "final_bucket"] == mm.BUCKET_CLEAN_ASTROMETRIC_OR_LONG_TE_DARK_LENS  # Arawnisia 0263
    assert by_sid.loc["4055680099471023616", "final_bucket"] == mm.BUCKET_CROWDED_BLEND_OR_AMBIGUOUS_FOLLOWUP  # Velysia 0323
    assert str(by_sid.loc["5842035376687579904", "in_nss_acceleration_astro"]).lower() in ("true", "1")  # ULENS-0059

    dark_df = pd.read_csv(dark_p, dtype={"source_id": str}, keep_default_na=False, na_values=mm.SAFE_NA_VALUES)
    assert "4511290951726598656" in set(dark_df.head(15)["source_id"])  # Izanamisia 0826 in Top 15!

    dm_df = pd.read_csv(dm_p, dtype={"source_id": str}, keep_default_na=False, na_values=mm.SAFE_NA_VALUES)
    assert len(dm_df) == 8

    lit_df = pd.read_csv(lit_p, dtype={"source_id": str}, keep_default_na=False, na_values=mm.SAFE_NA_VALUES)
    assert len(lit_df) == 28

    # Forensic self-audit check (0 errors, 0 broken links, 0 non-raw-ULP warnings).
    sys.path.insert(0, str(REPO_ROOT))
    from gaia_vetting.audit import audit_catalog_dir

    rep = audit_catalog_dir(C22_ROOT, repo_root=REPO_ROOT, check_zip=True)
    assert rep.passed, f"Forensic audit failed: {rep.errors}"
    non_ulp_warns = [w for w in rep.warnings if w.code != "SUSPECTED_1ULP_ERROR"]
    assert not non_ulp_warns, f"Unexpected audit warnings: {non_ulp_warns}"
