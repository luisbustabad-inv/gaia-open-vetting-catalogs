"""Offline unit tests for Color #22 (``c022_dr4_microlensing_vetting``)."""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

C22_ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = C22_ROOT / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from dr4_microlens_math import (
    ALL_BUCKETS,
    BUCKET_CLEAN_ASTROMETRIC_OR_LONG_TE_DARK_LENS,
    BUCKET_CLEAN_STANDARD_PHOTOMETRIC_MICROLENS,
    BUCKET_CROWDED_BLEND_OR_AMBIGUOUS_FOLLOWUP,
    BUCKET_DEGENERATE_PINNED_OR_SCANANGLE_ARTIFACT,
    BUCKET_REPEATING_ERUPTIVE_OR_VARIABLE_IMPOSTOR,
    GAIA_DR4_EPOCH_YEAR,
    KAPPA_MAS_PER_MSUN,
    SAFE_NA_VALUES,
    align_ztf_out_of_event,
    analyze_ztf_microlens_curve,
    angular_sep_arcsec,
    classify_blind_microlens,
    classify_bright_halo_contamination,
    classify_dr4_microlens_candidate,
    classify_gsa_alert_family,
    classify_vsx_microlens_family,
    classify_vsx_provenance,
    compute_neowise_microlens_metrics,
    compute_trimmed_chi2_red,
    evaluate_paczynski_and_lens_physics,
    gaia_t0_parallax_to_bjd_tdb,
    gaia_tmax_to_bjd_tdb,
    hmjd_utc_to_bjd_tdb,
    is_lunar_or_diurnal_alias,
    is_self_match_dr3_neighbor,
    propagate_ra_dec,
    sanitize_json,
)


def _clean_pac_row(**over: object) -> dict[str, object]:
    d: dict[str, object] = {
        "paczynski0_u0": 0.35, "paczynski0_u0_error": 0.03,
        "paczynski0_te": 45.0, "paczynski0_te_error": 3.0,
        "paczynski0_tmax": 2800.0, "paczynski0_chi2_dof": 0.9,
        "paczynski1_u0": 0.34, "paczynski1_u0_error": 0.035,
        "paczynski1_te": 46.0, "paczynski1_te_error": 3.5,
        "paczynski1_tmax": 2800.1, "paczynski1_chi2_dof": 0.85,
        "paczynski1_fs_g": 0.92,
        "paczynski2_parallax_north": 0.0, "paczynski2_parallax_north_error": 0.0,
        "paczynski2_parallax_east": 0.0, "paczynski2_parallax_east_error": 0.0,
        "paczynski2_t0_parallax": 2800.0 + 5197.5,
        "paczynski3_einstein_radius": 0.5, "paczynski3_einstein_radius_error": 0.6,
        "paczynski3_chi2_dof": 1.1, "paczynski3_varpi_source": 0.2, "paczynski3_varpi_source_error": 0.1,
        "phot_g_scanangle_sig24": 1.2, "phot_g_corr_ipd": 0.1, "astro_scanangle_sig35": 1.0,
        "halo_class": "CLEAN_ISOLATED",
    }
    d.update(over)
    return d


def test_mixed_epoch_zeropoint_5197p5_parity() -> None:
    tmax_g = 2740.322361
    t0_par = tmax_g + 5197.5
    bjd1 = gaia_tmax_to_bjd_tdb(tmax_g)
    bjd2 = gaia_t0_parallax_to_bjd_tdb(t0_par)
    assert math.isclose(bjd1, bjd2, abs_tol=1e-7)


def test_hmjd_utc_to_bjd_tdb_offline_single_roemer() -> None:
    from astropy.coordinates import SkyCoord
    from astropy.time import Time
    import astropy.units as u
    from dr4_microlens_math import PALOMAR_LOC

    ra, dec = 270.0, 20.0
    mjd_obs = 59000.25
    tm = Time(mjd_obs, format="mjd", scale="utc", location=PALOMAR_LOC)
    sc = SkyCoord(ra=ra * u.deg, dec=dec * u.deg, frame="icrs")
    hmjd_true = mjd_obs + tm.light_travel_time(sc, kind="heliocentric").to_value(u.day)
    bjd_true = tm.tdb.jd + tm.light_travel_time(sc, kind="barycentric").to_value(u.day)
    bjd_got = hmjd_utc_to_bjd_tdb(hmjd_true, ra, dec)
    assert abs((bjd_got - bjd_true) * 86400.0) < 0.05  # < 50 ms!


def test_pinned_u0_and_unphysical_te_degenerate_veto() -> None:
    r_pin = evaluate_paczynski_and_lens_physics(_clean_pac_row(
        paczynski0_u0=1e-6, paczynski0_u0_error=0.0, paczynski1_u0=1e-6, paczynski1_u0_error=0.0,
    ))
    assert r_pin["pinned_u0_zero_error"] is True
    assert r_pin["degenerate_fit_veto"] is True

    r_te = evaluate_paczynski_and_lens_physics(_clean_pac_row(paczynski1_te=9904.2, paczynski0_te=9904.2))
    assert r_te["unphysical_te"] is True
    assert r_te["degenerate_fit_veto"] is True


def test_scanangle_ipd_artifact_triggers_veto() -> None:
    r = evaluate_paczynski_and_lens_physics(_clean_pac_row(phot_g_scanangle_sig24=11.0, phot_g_corr_ipd=0.72))
    assert r["scanangle_ipd_artifact"] is True
    assert r["degenerate_fit_veto"] is True


def test_pinned_pi_e_zero_error_blocks_lens_mass() -> None:
    r = evaluate_paczynski_and_lens_physics(_clean_pac_row(
        paczynski2_parallax_north=0.25, paczynski2_parallax_north_error=0.0,
        paczynski2_parallax_east=0.15, paczynski2_parallax_east_error=0.0,
        paczynski3_einstein_radius=5.0, paczynski3_einstein_radius_error=0.5,
        paczynski3_chi2_dof=1.1,
    ))
    assert r["pinned_pi_e_zero_error"] is True
    assert r["parallax_pi_e_valid"] is False
    assert r["astrom_theta_e_valid"] is True
    assert math.isnan(r["m_lens_msun"])


def test_negative_theta_e_and_high_chi2_do_not_demote_clean_photometry() -> None:
    r = _clean_pac_row(
        paczynski3_einstein_radius=12.4, paczynski3_einstein_radius_error=1.3,
        paczynski3_chi2_dof=224.6, paczynski3_varpi_source=-1.6, paczynski3_varpi_source_error=0.25,
    )
    ev = evaluate_paczynski_and_lens_physics(r)
    assert ev["theta_e_naive_3sig"] is True
    assert ev["astrom_theta_e_valid"] is False
    assert "HIGH_ASTROM_CHI2_DOF" in ev["theta_e_veto_reason"]
    assert "NEGATIVE_OR_EXTREME_SOURCE_PARALLAX" in ev["theta_e_veto_reason"]
    assert ev["degenerate_fit_veto"] is False
    row = dict(r, **ev, ztf_clean_vettable=True, neowise_ir_vetted=True, neo_crowded_6arc=False)
    b, _, cov, _ = classify_dr4_microlens_candidate(row)
    assert b == BUCKET_CLEAN_STANDARD_PHOTOMETRIC_MICROLENS
    assert cov == "ZTF_AND_NEOWISE"


def test_negative_theta_e_flag() -> None:
    ev = evaluate_paczynski_and_lens_physics(_clean_pac_row(paczynski3_einstein_radius=-0.7, paczynski3_einstein_radius_error=0.4))
    assert ev["theta_e_negative"] is True
    assert ev["astrom_theta_e_valid"] is False


def test_gould_lens_mass_exact_when_both_l2_and_l3_valid() -> None:
    ev = evaluate_paczynski_and_lens_physics(_clean_pac_row(
        paczynski2_parallax_north=0.06, paczynski2_parallax_north_error=0.01,
        paczynski2_parallax_east=0.08, paczynski2_parallax_east_error=0.01,
        paczynski3_einstein_radius=4.0, paczynski3_einstein_radius_error=0.4,
        paczynski3_chi2_dof=1.05, paczynski3_varpi_source=0.12, paczynski3_varpi_source_error=0.05,
    ))
    assert ev["parallax_pi_e_valid"] is True
    assert ev["astrom_theta_e_valid"] is True
    exp_m = 4.0 / (KAPPA_MAS_PER_MSUN * 0.10)
    assert math.isclose(ev["m_lens_msun"], exp_m, rel_tol=1e-6)
    assert math.isclose(ev["m_lens_lower_1sig_msun"], ev["m_lens_msun"] - ev["m_lens_err_msun"], rel_tol=1e-6)
    row = dict(_clean_pac_row(), **ev)
    b, sc, _, _ = classify_dr4_microlens_candidate(row)
    assert b == BUCKET_CLEAN_ASTROMETRIC_OR_LONG_TE_DARK_LENS
    assert sc == "JOINT_MASS_ASTROMETRIC_DARK_LENS_CANDIDATE"


def test_long_te_dark_lens_bucket1() -> None:
    ev = evaluate_paczynski_and_lens_physics(_clean_pac_row(paczynski1_te=160.0, paczynski1_te_error=15.0, paczynski1_u0=0.40))
    row = dict(_clean_pac_row(), **ev)
    b, sc, _, _ = classify_dr4_microlens_candidate(row)
    assert b == BUCKET_CLEAN_ASTROMETRIC_OR_LONG_TE_DARK_LENS
    assert sc == "LONG_TE_GE100D_HEAVY_LENS_CANDIDATE"


def test_vsx_provenance_and_na_classical_nova_preservation() -> None:
    assert classify_vsx_provenance("OGLE-2019-BLG-0001") == "VSX_INDEPENDENT"
    assert classify_vsx_provenance("Gaia19bld") == "VSX_GAIA_ALERT"
    assert classify_vsx_provenance("Gaia DR3 4068945230539348736") == "VSX_GAIA_DR_AUTO"
    assert classify_vsx_provenance("") == "NOT_IN_VSX"
    assert classify_vsx_microlens_family("NA") == "CV_NOVA"
    assert classify_vsx_microlens_family("ML") == "MICROLENS"
    assert classify_vsx_microlens_family("YSO") == "YSO_OR_FUOR"
    assert classify_vsx_microlens_family("SRB") == "LPV_MIRA_SR"


def test_gsa_class_strict_ignores_speculative_comments() -> None:
    assert classify_gsa_alert_family("unknown", "Possible CV or microlensing event") == "UNKNOWN"
    assert classify_gsa_alert_family("Microlensing", "") == "MICROLENS"
    assert classify_gsa_alert_family("CV", "") == "CV_NOVA"
    assert classify_gsa_alert_family("SN Ia", "") == "AGN_QSO_SN"


def test_dr3_self_match_and_halo_classifier() -> None:
    assert is_self_match_dr3_neighbor("123456789012345678", 16.0, "999999999999999999", 16.1, 0.10) is True
    assert is_self_match_dr3_neighbor("123456789012345678", 16.0, "999999999999999999", 19.5, 0.25) is False
    assert classify_bright_halo_contamination(17.0, 1.5, 18.0) == "GAIA_NEIGHBOR_BLEND_2P5ARC"
    assert classify_bright_halo_contamination(17.0, 4.5, 17.5) == "GAIA_WING_BLEND_6ARC"
    assert classify_bright_halo_contamination(17.0, 15.0, 11.5) == "BRIGHT_STAR_HALO_GLARE_30ARC"
    assert classify_bright_halo_contamination(17.0, 18.0, 16.0) == "CLEAN_ISOLATED"


def test_neowise_crowding_and_saturation_guards() -> None:
    rows = []
    for v in range(12):
        tv = 56700.0 + v * 182.6
        w1 = 5.0 + 0.5 * math.sin(2.0 * math.pi * v / 4.0)
        for k in range(4):
            rows.append({
                "ra": 266.0, "dec": -28.0, "mjd": tv + 0.05 * k,
                "w1mpro": w1 + (k - 1.5) * 0.25, "w1sigmpro": 0.04,
                "w2mpro": 4.8, "w2sigmpro": "",  # W2 upper limit safe!
                "qual_frame": 5, "qi_fact": 1, "saa_sep": 20, "moon_masked": "00", "cc_flags": "0000",
            })
    m_sat = compute_neowise_microlens_metrics(pd.DataFrame(rows), ra_2017p5=266.0, dec_2017p5=-28.0, tmax_mjd=58000.0, te_d=30.0)
    assert m_sat["neo_w1_saturated"] is True
    assert m_sat["neo_impostor_var_flag"] is False

    # Now make it unsaturated (W1 ~ 12) but crowded <=6" Bulge blend -> guarded!
    rows_c = [dict(r, w1mpro=12.0 + 0.6 * (i // 4 % 2)) for i, r in enumerate(rows)]
    m_crd = compute_neowise_microlens_metrics(
        pd.DataFrame(rows_c), ra_2017p5=266.0, dec_2017p5=-28.0, tmax_mjd=58000.0, te_d=30.0, halo_class="GAIA_WING_BLEND_6ARC",
    )
    assert m_crd["neo_crowded_6arc"] is True
    assert m_crd["neo_impostor_var_flag"] is False

    # Isolated unsaturated repeating IR variable -> flagged!
    m_iso = compute_neowise_microlens_metrics(
        pd.DataFrame(rows_c), ra_2017p5=266.0, dec_2017p5=-28.0, tmax_mjd=58000.0, te_d=30.0, halo_class="CLEAN_ISOLATED",
    )
    assert m_iso["neowise_ir_vetted"] is True
    assert m_iso["neo_impostor_var_flag"] is True


def test_ztf_out_of_event_detects_repeating_dwarf_nova_but_ignores_glint() -> None:
    rng = np.random.default_rng(11)
    t = np.sort(rng.uniform(58300.0, 59900.0, 120))
    fc = np.where(np.arange(120) % 2 == 0, "zg", "zr")
    mag = 18.0 + rng.normal(0.0, 0.02, 120)
    # Single 1-frame glint far from tmax -> ignored!
    mag[10] = 16.5
    df_glint = pd.DataFrame({"oid": np.where(fc == "zg", "1", "2"), "filtercode": fc, "mjd": t, "mag": mag, "magerr": [0.02] * 120, "catflags": [0] * 120})
    rg = analyze_ztf_microlens_curve(df_glint, ra_deg=270.0, dec_deg=15.0, tmax_bjd_tdb=2459000.0, te_d=30.0, phot_g_mean_mag=18.0)
    assert rg["ztf_repeating_outburst_flag"] is False

    # Add 2-night dwarf-nova outburst far outside 4*t_E!
    t2 = np.concatenate([t, [59700.1, 59702.1, 59704.1]])
    fc2 = np.concatenate([fc, ["zg", "zr", "zg"]])
    mag2 = np.concatenate([mag, [16.0, 16.2, 16.3]])
    df_dn = pd.DataFrame({"oid": np.where(fc2 == "zg", "1", "2"), "filtercode": fc2, "mjd": t2, "mag": mag2, "magerr": [0.02] * len(t2), "catflags": [0] * len(t2)})
    rd = analyze_ztf_microlens_curve(df_dn, ra_deg=270.0, dec_deg=15.0, tmax_bjd_tdb=2459000.0, te_d=30.0, phot_g_mean_mag=18.0)
    assert rd["ztf_repeating_outburst_flag"] is True


def test_blind_classifier_ignores_external_labels() -> None:
    ev = evaluate_paczynski_and_lens_physics(_clean_pac_row())
    row = dict(_clean_pac_row(), **ev, vsx_provenance="VSX_INDEPENDENT", vsx_type="CV", gsa_class="CV")
    assert classify_blind_microlens(row) == BUCKET_CLEAN_STANDARD_PHOTOMETRIC_MICROLENS
    b_full, _, _, _ = classify_dr4_microlens_candidate(row)
    assert b_full == BUCKET_REPEATING_ERUPTIVE_OR_VARIABLE_IMPOSTOR


def test_ztf_out_of_event_alignment_preserves_peak_and_alias_mask() -> None:
    t = np.linspace(58800.0, 59400.0, 80)
    mag = np.where(np.abs(t - 59000.0) < 20.0, 16.0, 18.0)
    df = pd.DataFrame({"oid": ["1"] * 80, "filtercode": ["zg"] * 80, "mjd": t, "mag": mag, "magerr": [0.02] * 80, "catflags": [0] * 80})
    al = align_ztf_out_of_event(df, ra_deg=270.0, dec_deg=15.0, tmax_bjd_tdb=2459000.5, te_d=25.0)
    assert al["y_rel"].min() < -1.8
    assert bool(is_lunar_or_diurnal_alias(np.array([1.0 - 2.0 / 29.530588]))[0]) is True


def test_propagate_wraparound_and_trimmed_chi2_and_sanitize_json() -> None:
    assert abs(angular_sep_arcsec(359.99, 0.0, 0.01, 0.0) - 72.0) < 0.05
    r16, d16 = propagate_ra_dec(100.0, 0.0, 100.0, -50.0, from_epoch_yr=GAIA_DR4_EPOCH_YEAR, to_epoch_yr=2016.0)
    assert math.isclose((d16 - 0.0) * 3600.0, 0.075, abs_tol=1e-5)
    y = np.zeros(40)
    y[5] = -2.0
    assert compute_trimmed_chi2_red(y, np.full(40, 0.05), n_trim=2) < 0.01
    txt = json.dumps(sanitize_json({"x": float("nan"), "y": np.bool_(True), "z": np.int64(7)}), allow_nan=False)
    assert '"x": null' in txt and '"z": 7' in txt


def test_ieee754_ulp_machine_epsilon_errors_and_holl23_scanangle_chi2() -> None:
    # 1-ULP IEEE-754 machine-epsilon pi_E error (~4.3e-19) must be blocked just like exact 0.0!
    r_ulp = evaluate_paczynski_and_lens_physics(_clean_pac_row(
        paczynski2_parallax_north=0.25, paczynski2_parallax_north_error=4.336809e-19,
        paczynski2_parallax_east=0.15, paczynski2_parallax_east_error=4.336809e-19,
        paczynski3_einstein_radius=5.0, paczynski3_einstein_radius_error=0.5,
        paczynski3_chi2_dof=1.1,
    ))
    assert r_ulp["pinned_pi_e_zero_error"] is True
    assert r_ulp["parallax_pi_e_valid"] is False
    assert math.isnan(r_ulp["pi_e_snr"])
    assert math.isnan(r_ulp["m_lens_msun"])

    # Holl+23 scanangle_red_chi2 <= 25 distinguishes genuine artifacts from real microlensing peaks.
    r_art = evaluate_paczynski_and_lens_physics(_clean_pac_row(
        phot_g_scanangle_sig24=53.65, phot_g_corr_ipd=-0.76, phot_g_scanangle_red_chi2=4.98,
    ))
    assert r_art["scanangle_ipd_artifact"] is True
    r_real = evaluate_paczynski_and_lens_physics(_clean_pac_row(
        phot_g_scanangle_sig24=10.35, phot_g_corr_ipd=-0.55, phot_g_scanangle_red_chi2=3448.0,
    ))
    assert r_real["scanangle_ipd_artifact"] is False


def test_master_catalog_and_zenodo_parity_when_present() -> None:
    master = C22_ROOT / "data" / "processed" / "color22_dr4_microlensing_master.csv"
    sum_p = C22_ROOT / "reports" / "c022_phase2_summary.json"
    rep_p = C22_ROOT / "reports" / "c022_final_report.md"
    if not (master.exists() and sum_p.exists() and rep_p.exists()):
        pytest.skip("c022 outputs not generated yet.")
    df = pd.read_csv(master, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
    assert len(df) == 1360
    assert df["source_id"].nunique() == 1360
    assert all(s.isdigit() and len(s) >= 15 for s in df["source_id"])
    assert "1821196872314044032" in set(df["source_id"])
    assert pd.to_numeric(df["ra"], errors="coerce").notna().all()
    assert pd.to_numeric(df["dec"], errors="coerce").notna().all()
    assert pd.to_numeric(df["nearest_nbr_arcsec"], errors="coerce").min() > 0.35
    assert set(df["final_bucket"].unique()).issubset(set(ALL_BUCKETS))
    js = json.loads(sum_p.read_text(encoding="utf-8"))
    for b in ALL_BUCKETS:
        assert js["bucket_counts"][b] == int((df["final_bucket"] == b).sum())
    # No zero-error or 1-ULP pi_E may ever yield a finite M_lens or bogus 10^16 SNR!
    bad_pi = df["pinned_pi_e_zero_error"].astype(str).str.lower().isin(("true", "1"))
    assert pd.to_numeric(df.loc[bad_pi, "m_lens_msun"], errors="coerce").isna().all()
    assert (pd.to_numeric(df["pi_e_snr"], errors="coerce").dropna() < 1e6).all()
    # Report hygiene & README parity.
    assert "| nan |" not in rep_p.read_text(encoding="utf-8").lower()
    rel_rm = C22_ROOT / "zenodo_release" / "README.md"
    if rel_rm.exists():
        assert (C22_ROOT / "README.md").read_bytes() == rel_rm.read_bytes()
