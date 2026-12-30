"""Offline unit tests for the modular ``gaia_vetting`` v1.0.0 library & ``vetting-audit`` CLI."""

from __future__ import annotations

import hashlib
import json
import math
import zipfile
from pathlib import Path

import astropy.units as u
import numpy as np
import pandas as pd
import pytest
from astropy.coordinates import SkyCoord
from astropy.time import Time

import gaia_vetting as gv
from gaia_vetting.cli import main as cli_main


def test_to_finite_float_and_is_true_flag() -> None:
    assert gv.to_finite_float("3.14") == pytest.approx(3.14)
    assert math.isnan(gv.to_finite_float(True))
    assert math.isnan(gv.to_finite_float(float("inf")))
    assert math.isnan(gv.to_finite_float("not_a_number"))
    assert gv.is_true_flag("True") is True
    assert gv.is_true_flag("1.0") is True
    assert gv.is_true_flag("false") is False


def test_is_finite_above_blocks_postgres_nan() -> None:
    assert gv.is_finite_above(5.2, 3.0) is True
    assert gv.is_finite_above(float("nan"), 3.0) is False
    assert gv.is_finite_above(float("inf"), 3.0) is False
    assert gv.is_finite_above(1e12, 3.0, upper_bound=1e9) is False
    assert gv.is_finite_above(2.9, 3.0) is False


def test_validate_gaia_source_ids_valid_and_duplicates() -> None:
    ids = [str(4373465352415301632 + i) for i in range(5)]
    r_ok = gv.validate_gaia_source_ids(ids)
    assert r_ok["valid"] is True and r_ok["duplicate_count"] == 0
    r_dup = gv.validate_gaia_source_ids(ids + [ids[0]], allow_duplicates=False)
    assert r_dup["valid"] is False and r_dup["duplicate_count"] == 1
    assert gv.validate_gaia_source_ids(ids + [ids[0]], allow_duplicates=True)["valid"] is True


def test_validate_gaia_source_ids_detects_corrupt_and_float64() -> None:
    assert gv.validate_gaia_source_ids(["4.37e+18"])["valid"] is False
    assert gv.validate_gaia_source_ids(["4373465352415301632.0"])["valid"] is False
    rounded = [str(int(float(4373465352415301632 + 1024 * i))) for i in range(25)]
    r_f64 = gv.validate_gaia_source_ids(rounded)
    assert r_f64["suspected_float64_rounding"] is True
    assert r_f64["valid"] is False


def test_parse_nullable_int64_str_exact_and_rejections() -> None:
    s = pd.Series(["", None, "4373465352415301632", 1234567890123456789])
    out = gv.parse_nullable_int64_str(s)
    assert out.tolist() == ["", "", "4373465352415301632", "1234567890123456789"]
    with pytest.raises(ValueError):
        gv.parse_nullable_int64_str(pd.Series(["4.37e+18"]))
    with pytest.raises(ValueError):
        gv.parse_nullable_int64_str(pd.Series(["4373465352415301632.0"]))


def test_read_astro_csv_preserves_vsx_na_and_64bit_ids(tmp_path: Path) -> None:
    cp = tmp_path / "sample.csv"
    cp.write_text("source_id,vsx_type\n4064698332508537728,NA\n4064156754278144128,EA\n", encoding="utf-8")
    df = gv.read_astro_csv(cp)
    assert df["source_id"].tolist() == ["4064698332508537728", "4064156754278144128"]
    assert df["vsx_type"].tolist() == ["NA", "EA"]


def test_classify_vsx_provenance() -> None:
    assert gv.classify_vsx_provenance("Gaia DR3 4373465352415301632") == "VSX_GAIA_AUTO"
    assert gv.classify_vsx_provenance("Gaia DR4 123456") == "VSX_GAIA_AUTO"
    assert gv.classify_vsx_provenance("V0873 Per") == "VSX_INDEPENDENT"
    assert gv.classify_vsx_provenance("") == "NOT_IN_VSX"
    assert gv.classify_vsx_provenance(float("nan")) == "NOT_IN_VSX"


def test_repair_utf8_mojibake_and_gamma_cas() -> None:
    assert gv.repair_utf8_mojibake("MÃ¼ller-Horn et al. (2025)") == "Müller-Horn et al. (2025)"
    assert gv.repair_utf8_mojibake("Classified as Be or Â³ Cas-type") == "Classified as Be or γ Cas-type"
    assert gv.repair_utf8_mojibake("Be or ³ Cas") == "Be or γ Cas"


def test_dumps_strict_json_sanitizes_nan_inf_numpy() -> None:
    txt = gv.dumps_strict_json({"a": float("nan"), "b": float("inf"), "c": np.int64(7), "d": np.bool_(True)})
    parsed = json.loads(txt, parse_constant=lambda x: (_ for _ in ()).throw(ValueError(x)))
    assert parsed == {"a": None, "b": None, "c": 7, "d": True}


def test_epoch_conversions_dr3_dr4() -> None:
    assert gv.epoch_year_to_mjd(2016.0) == pytest.approx(gv.GAIA_DR3_REF_MJD, abs=1e-6)
    assert gv.epoch_year_to_mjd(2017.5) == pytest.approx(gv.GAIA_DR4_REF_MJD, abs=1e-6)
    assert gv.mjd_to_epoch_year(gv.GAIA_DR4_REF_MJD) == pytest.approx(2017.5, abs=1e-9)


def test_propagate_ra_dec_scalar_and_vector() -> None:
    r16, d16 = gv.propagate_ra_dec(100.0, 60.0, 100.0, -50.0, from_epoch_yr=2017.5, to_epoch_yr=2016.0)
    assert (d16 - 60.0) * 3600.0 == pytest.approx(0.075, abs=1e-5)
    assert (r16 - 100.0) * math.cos(math.radians(60.0)) * 3600.0 == pytest.approx(-0.15, abs=1e-5)
    ra_v, dec_v = gv.propagate_ra_dec(np.array([10.0, 20.0]), np.array([0.0, 0.0]), np.array([3600.0, 0.0]), np.array([0.0, -3600.0]), from_epoch_yr=2016.0, to_epoch_yr=2017.0)
    assert ra_v[0] == pytest.approx(10.0 + 1.0 / 1000.0, abs=1e-6)
    assert dec_v[1] == pytest.approx(-1.0 / 1000.0, abs=1e-6)


def test_angular_sep_arcsec_wraparound() -> None:
    assert gv.angular_sep_arcsec(359.99, 0.0, 0.01, 0.0) == pytest.approx(72.0, abs=0.05)
    assert gv.angular_sep_arcsec(120.0, -45.0, 120.0, -45.0) == pytest.approx(0.0, abs=1e-9)


def test_hmjd_utc_to_bjd_tdb_eliminates_double_roemer() -> None:
    ra, dec = 270.0, 0.0
    sc = SkyCoord(ra=ra * u.deg, dec=dec * u.deg, frame="icrs")
    mjd_true = np.linspace(59000.0, 59365.0, 12)
    tm = Time(mjd_true, format="mjd", scale="utc", location=gv.PALOMAR_LOC)
    hmjd_snad = mjd_true + tm.light_travel_time(sc, kind="heliocentric").to_value(u.day)
    bjd_ref = gv.mjd_utc_to_bjd_tdb(mjd_true, ra, dec)
    bjd_fixed = gv.hmjd_utc_to_bjd_tdb(hmjd_snad, ra, dec)
    bjd_buggy = gv.mjd_utc_to_bjd_tdb(hmjd_snad, ra, dec)
    assert np.max(np.abs(bjd_fixed - bjd_ref)) * 86400.0 < 0.05
    assert np.max(np.abs(bjd_buggy - bjd_ref)) * 86400.0 > 450.0


def test_gaia_tcb_mixed_offsets_5197p5_days() -> None:
    t_b1 = gv.gaia_tcb_offset_to_bjd_tdb(1000.0)
    t_b2 = gv.gaia_microlens_t0_par_to_bjd_tdb(6197.5)
    assert t_b1 == pytest.approx(t_b2, abs=1e-9)
    assert math.isnan(gv.gaia_tcb_offset_to_bjd_tdb(float("nan")))


def test_is_self_match_neighbor_split_id() -> None:
    assert gv.is_self_match_neighbor("1234567890123456789", 14.0, "9999999999999999999", 14.1, 0.12) is True
    assert gv.is_self_match_neighbor("1234567890123456789", 14.0, "9999999999999999999", 18.0, 0.25) is False
    assert gv.is_self_match_neighbor("1234567890123456789", 14.0, "1234567890123456789", 14.0, 1.5) is True


def test_classify_bright_halo_contamination_all_regimes() -> None:
    assert gv.classify_bright_halo_contamination(16.0, 2.0, 17.0) == "GAIA_NEIGHBOR_BLEND_2P5ARC"
    assert gv.classify_bright_halo_contamination(16.0, 5.0, 16.5) == "GAIA_WING_BLEND_6ARC"
    assert gv.classify_bright_halo_contamination(16.0, 18.0, 11.5) == "BRIGHT_STAR_HALO_GLARE_30ARC"
    assert gv.classify_bright_halo_contamination(14.0, 18.0, 15.0) == "CLEAN_ISOLATED"


def test_is_comoving_sirius_like_binary() -> None:
    assert gv.is_comoving_sirius_like_binary(10.0, 0.1, 10.2, 0.1) is True
    assert gv.is_comoving_sirius_like_binary(10.0, 0.1, 2.0, 0.1) is False
    assert gv.is_comoving_sirius_like_binary(-1.0, 0.1, -1.0, 0.1) is False


def test_proper_motion_chi2_2d_with_correlation() -> None:
    q0, s0 = gv.proper_motion_chi2_2d(3.0, 1.0, 4.0, 1.0, 0.0)
    assert q0 == pytest.approx(25.0) and s0 == pytest.approx(5.0)
    qc, sc = gv.proper_motion_chi2_2d(3.0, 1.0, 4.0, 1.0, 0.8)
    assert qc < q0 and sc > 0.0
    assert math.isnan(gv.proper_motion_chi2_2d(1.0, 0.0, 1.0, 1.0)[0])


def test_is_shifted_wise_w3_centroid() -> None:
    assert gv.is_shifted_wise_w3_centroid(3.5, 5.5, w3_img_snr=8.0) is True
    assert gv.is_shifted_wise_w3_centroid(0.5, 1.2, w3_img_snr=8.0) is False
    assert gv.is_shifted_wise_w3_centroid(0.5, 1.0, w3_img_snr=1.8) is True


def test_microlens_posterior_blocks_zero_and_1ulp_and_computes_mlens() -> None:
    pinned = gv.evaluate_microlens_posterior_hygiene(
        pi_e=0.25, pi_e_err=1.2e-17, theta_e_mas=2.0, theta_e_err_mas=0.2,
    )
    assert pinned["pi_e_pinned_or_1ulp"] is True
    assert pinned["pi_e_valid_3sig"] is False
    assert pinned["joint_valid_lens_mass"] is False

    zero_err = gv.evaluate_microlens_posterior_hygiene(
        pi_e=0.25, pi_e_err=0.0, theta_e_mas=-1.5, theta_e_err_mas=0.2,
    )
    assert zero_err["pi_e_pinned_or_1ulp"] is True
    assert zero_err["theta_e_negative"] is True
    assert zero_err["joint_valid_lens_mass"] is False

    clean = gv.evaluate_microlens_posterior_hygiene(
        pi_e=0.10, pi_e_err=0.01, theta_e_mas=8.14415 * 0.5, theta_e_err_mas=0.1,
        paczynski3_chi2_dof=1.1, source_parallax_mas=0.2,
    )
    assert clean["joint_valid_lens_mass"] is True
    assert clean["lens_mass_msun"] == pytest.approx(5.0, abs=1e-4)


def test_microlens_holl23_scanangle_distinction() -> None:
    real_ml = gv.evaluate_microlens_posterior_hygiene(
        pi_e=0.1, pi_e_err=0.01, theta_e_mas=1.0, theta_e_err_mas=0.1,
        scanangle_sig24=50.0, scanangle_red_chi2=2500.0,
    )
    assert real_ml["holl23_scanangle_artifact"] is False
    assert real_ml["joint_valid_lens_mass"] is True

    artifact = gv.evaluate_microlens_posterior_hygiene(
        pi_e=0.1, pi_e_err=0.01, theta_e_mas=1.0, theta_e_err_mas=0.1,
        scanangle_sig24=53.65, scanangle_red_chi2=4.98,
    )
    assert artifact["holl23_scanangle_artifact"] is True
    assert artifact["joint_valid_lens_mass"] is False


def test_align_ztf_per_oid_removes_offsets() -> None:
    df = pd.DataFrame({
        "oid": ["1"] * 10 + ["2"] * 10,
        "filtercode": ["zg"] * 20,
        "mjd": np.linspace(58500.0, 59500.0, 20),
        "mag": [15.0] * 10 + [15.45] * 10,
        "magerr": [0.02] * 20,
        "catflags": [0] * 20,
    })
    aligned, max_off = gv.align_ztf_per_oid(df)
    assert len(aligned) == 20
    assert max_off == pytest.approx(0.45, abs=1e-6)
    assert np.allclose(aligned["y_rel"].to_numpy(), 0.0)


def test_bright_side_floored_errors_and_trimmed_chi2() -> None:
    y = np.array([-0.5, 0.0, 0.0, 0.0, 0.2])
    e = np.array([0.005, 0.05, 0.05, 0.05, 0.05])
    ef = gv.bright_side_floored_errors(y, e)
    assert ef[0] == pytest.approx(0.05)
    assert ef[-1] == pytest.approx(0.05)
    y_glint = np.zeros(40)
    y_glint[5] = -2.0
    assert gv.compute_trimmed_chi2_red(y_glint, np.full(40, 0.05), n_trim=2) < 0.01


def test_is_lunar_or_diurnal_alias_covers_traps_12_14_15() -> None:
    freqs = np.array([1.0 - 2.0 / 29.530588, 2.0 - 1.0 / 29.530588, 1.002738, 10.0 / 3.0, 3.14159])
    mask = gv.is_lunar_or_diurnal_alias(freqs)
    assert list(mask.astype(bool)) == [True, True, True, True, False]


def test_periods_agree_with_beat_aliases() -> None:
    assert gv.periods_agree_with_beat_aliases(1.0, 1.005) is True
    assert gv.periods_agree_with_beat_aliases(1.0, 2.0) is True
    assert gv.periods_agree_with_beat_aliases(1.0 / 2.5, 1.0 / 3.5) is True
    assert gv.periods_agree_with_beat_aliases(10.0, 1.25) is False


def test_vet_bls_candidate_catches_trap14_and_trap17() -> None:
    t = np.linspace(58300.0, 58350.0, 50)
    y = np.zeros(50)
    e = np.full(50, 0.02)
    r_duty = gv.vet_bls_candidate(t, y, e, period_d=1.0, t0_d=58300.0, dur_d=0.5, depth_mag=0.5, snr=15.0)
    assert r_duty["veto_reason"] == "TRAP17_INVERTED_DUTY_CYCLE"

    # Flat core contradiction
    t2 = np.array([58300.0, 58300.01, 58305.0, 58310.0] + list(np.linspace(58300.5, 58340.0, 40)))
    y2 = np.zeros(len(t2))
    y2[2] = 0.6
    y2[3] = 0.6
    e2 = np.full(len(t2), 0.02)
    r_flat = gv.vet_bls_candidate(t2, y2, e2, period_d=5.0, t0_d=58300.0, dur_d=0.1, depth_mag=0.6, snr=12.0)
    assert r_flat["veto_reason"] == "TRAP14_FLAT_CORE_CONTRADICTION"

    # 85 s dither dead-pixel dropout (< 4 min reversion), out-of-eclipse points away from phase 0.
    oof = np.array([58301.0 + 0.71 * k for k in range(50)])
    oof = oof[np.abs(((oof - 58300.0) / 5.0 + 0.5) % 1.0 - 0.5) * 5.0 > 0.2]
    t3 = np.concatenate([[58300.0, 58300.001, 58305.0, 58305.001, 58310.0, 58310.001], oof])
    y3 = np.zeros(len(t3))
    y3[[0, 2, 4]] = 0.8
    e3 = np.full(len(t3), 0.02)
    r_dith = gv.vet_bls_candidate(t3, y3, e3, period_d=5.0, t0_d=58300.0, dur_d=0.05, depth_mag=0.8, snr=15.0)
    assert r_dith["veto_reason"] in ("TRAP14_FLAT_CORE_CONTRADICTION", "TRAP17_85S_DITHER_DROPOUT")


def test_phipson_smyth_mc_pvalue_and_sparse_permutation() -> None:
    p0 = gv.phipson_smyth_mc_pvalue(0, 200)
    assert p0["p_est"] == pytest.approx(1.0 / 201.0)
    assert p0["p_ul95_onesided"] == pytest.approx(0.0148, abs=1e-3)
    rng = np.random.default_rng(7)
    t = np.sort(rng.uniform(58300.0, 59500.0, 60))
    y = rng.normal(0.0, 0.01, 60)
    y[[5, 19, 41]] = 0.30
    res = gv.compute_sparse_dip_permutation_pvalue(t, y, np.full(60, 0.01), dep_mag=0.30, dur_d=0.06, n_nights_obs=3, n_trials=40, seed=42)
    assert 0.0 < res["p_est"] <= 1.0 and res["n_trials"] == 40


def test_neowise_subnyquist_w2_ul_safe_and_sep_cut() -> None:
    rows = []
    for v in range(12):
        tv = 56700.0 + v * 182.6
        w1 = 9.0 + 0.55 * math.sin(2.0 * math.pi * (tv - 56700.0) / 480.0)
        for k in range(5):
            rows.append({"ra": 180.0, "dec": 10.0, "mjd": tv + 0.05 * k, "w1mpro": w1, "w1sigmpro": 0.03, "w2mpro": 8.5, "w2sigmpro": "", "qual_frame": 5, "qi_fact": 1, "saa_sep": 20, "moon_masked": "00", "cc_flags": "0000"})
        rows.append({"ra": 180.0 + 4.5 / 3600.0, "dec": 10.0, "mjd": tv + 0.5, "w1mpro": 14.0, "w1sigmpro": 0.03, "w2mpro": 13.5, "w2sigmpro": 0.05, "qual_frame": 5, "qi_fact": 1, "saa_sep": 20, "moon_masked": "00", "cc_flags": "0000"})
    m = gv.compute_neowise_visit_metrics(pd.DataFrame(rows), ra_deg=180.0, dec_deg=10.0)
    assert m["n_neo_clean_frames"] == 60
    assert m["n_neo_visits"] == 12
    assert abs(m["neo_ls_period_d"] - 480.0) < 25.0
    assert m["neo_lpv_or_ir_var_flag"] is True


def test_neowise_w1_saturation_guard_blocks_false_lpv() -> None:
    rows = []
    for v in range(12):
        tv = 56700.0 + v * 182.6
        base = 4.5 + 0.45 * math.sin(2.0 * math.pi * (tv - 56700.0) / 700.0)
        for k, off in enumerate((-0.30, -0.22, 0.0, 0.22, 0.30)):
            rows.append({"ra": 180.0, "dec": -30.0, "mjd": tv + 0.05 * k, "w1mpro": base + off, "w1sigmpro": 0.04, "w2mpro": 4.2, "w2sigmpro": 0.04, "qual_frame": 5, "qi_fact": 1, "saa_sep": 20, "moon_masked": "00", "cc_flags": "0000"})
    m = gv.compute_neowise_visit_metrics(pd.DataFrame(rows), ra_deg=180.0, dec_deg=-30.0, allwise_w1=5.1)
    assert m["neo_w1_saturated"] is True
    assert m["neowise_ir_vetted"] is False
    assert m["neo_lpv_or_ir_var_flag"] is False


def test_dual_band_glare_single_ms_bstar_and_inner_pair() -> None:
    g_bh1 = gv.compute_dual_band_glare_metrics(abs_g_mag_dereddened=4.64, bp_rp_dereddened=0.80, m1_msun=0.93, m2_lower_msun=8.49, period_d=185.4, solution_type="AstroSpectroSB1")
    assert g_bh1["fails_ms_glare_veto"] is False and g_bh1["rules_out_inner_ms_ms_triple"] is True
    g_bstar = gv.compute_dual_band_glare_metrics(abs_g_mag_dereddened=-0.72, bp_rp_dereddened=-0.18, m1_msun=6.0, m2_lower_msun=6.8, period_d=180.0)
    assert g_bstar["host_type"] == "LUMINOUS_OB_STAR" and g_bstar["fails_ms_glare_veto"] is True


def test_compute_joint_rv_consistency_deficit_backing_excess() -> None:
    r123 = gv.compute_joint_rv_consistency(solution_type="AstroSpectroSB1", semi_major_axis_mas=1.315, parallax_mas=1.9625, period_d=125.112, eccentricity=0.0, inclination_deg=90.0, semi_amplitude_primary_kms=25.52, significance=30.0)
    assert r123["rv_astrom_status"] == "RV_DEFICIT_ALERT" and r123["rv_k_over_k0_dark"] < 0.65
    r75 = gv.compute_joint_rv_consistency(solution_type="AstroSpectroSB1", semi_major_axis_mas=0.861, parallax_mas=0.3776, period_d=873.53, eccentricity=0.0, inclination_deg=90.0, semi_amplitude_primary_kms=43.61, significance=20.0)
    assert r75["rv_astrom_status"] == "RV_EXCESS_SECONDARY_LIGHT" and r75["rv_k_over_k0_dark"] > 1.35
    ro = gv.compute_joint_rv_consistency(solution_type="Orbital", semi_major_axis_mas=1.0, parallax_mas=1.0, period_d=100.0, eccentricity=0.2, inclination_deg=60.0, semi_amplitude_primary_kms=50.0)
    assert ro["rv_astrom_status"] == "NOT_APPLICABLE"


def test_peters_gw_merger_time_detached_vs_cv() -> None:
    t_det = gv.peters_gw_merger_time_myr(0.05, 0.5, 0.5, is_detached=True)
    t_ecc = gv.peters_gw_merger_time_myr(0.05, 0.5, 0.5, eccentricity=0.5, is_detached=True)
    assert 0.0 < t_ecc < t_det
    assert math.isnan(gv.peters_gw_merger_time_myr(0.05, 0.5, 0.1, is_detached=False))


def test_parse_dr4_exoplanet_comment_veto() -> None:
    assert gv.parse_dr4_exoplanet_comment_veto("REJECTED; low SNR") == (True, "REJECTED")
    assert gv.parse_dr4_exoplanet_comment_veto("SB2? blend") == (True, "SB2?")
    assert gv.parse_dr4_exoplanet_comment_veto("REVIEW Gaia-1") == (False, "")


def test_traps_registry_complete_25_and_filterable() -> None:
    assert len(gv.TRAPS_REGISTRY) == 25
    assert [t.number for t in gv.TRAPS_REGISTRY] == list(range(1, 26))
    assert gv.get_trap(21).first_catalog == "c016"
    assert gv.get_trap(25).first_catalog == "c025"
    assert len(gv.list_traps("DR4")) >= 8


def test_audit_catches_matched_dr3_sid_float64_corruption(tmp_path: Path) -> None:
    csv_p = tmp_path / "dr3_bad.csv"
    csv_p.write_text(
        "source_id,matched_dr3_sid,custom_partner_sid\n"
        "4157861150955038464,4.1578611509550387e+18,4157861150955038464\n"
        "4157861150955038592,,\n",
        encoding="utf-8",
    )
    errs, _, _ = gv.audit_csv_file(csv_p)
    assert any(f.code == "SECONDARY_ID_CORRUPT" and "matched_dr3_sid" in f.target for f in errs)


def test_audit_detects_synthetic_corrupted_catalog(tmp_path: Path) -> None:
    cat = tmp_path / "c999_broken_demo"
    (cat / "data" / "processed").mkdir(parents=True)
    (cat / "reports").mkdir(parents=True)
    (cat / "zenodo_release").mkdir(parents=True)
    (cat / "data" / "processed" / "master.csv").write_text(
        "source_id,vari_prob,nearest_nbr_arcsec,pi_e_error\n4.37e+18,-1.0,0.00,1e-17\n",
        encoding="utf-8",
    )
    (cat / "data" / "processed" / "bad.json").write_text('{"x": NaN}', encoding="utf-8")
    (cat / "README.md").write_text("# Demo\n| nan |\n", encoding="utf-8")
    (cat / "zenodo_release" / "README.md").write_text("[escape](../foo.md)\n", encoding="utf-8")
    zp = cat / "zenodo_release" / "demo_v1.0.zip"
    with zipfile.ZipFile(zp, "w") as zf:
        zf.writestr("README.md", b"hello")
    bad_hash = hashlib.sha256(b"wrong").hexdigest()
    (cat / "zenodo_release" / "MANIFEST_SHA256.txt").write_text(f"{bad_hash}  README.md\n", encoding="utf-8")

    rep = gv.audit_catalog_dir(cat)
    codes = {f.code for f in rep.errors}
    wcodes = {f.code for f in rep.warnings}
    assert "PRIMARY_ID_CORRUPT" in codes
    assert "PROB_MINUS1_SENTINEL" in codes
    assert "SELF_MATCH_SEP" in codes
    assert "INVALID_JSON" in codes
    assert "MD_NAN_CELL" in codes
    assert "RELEASE_README_ESCAPES_ZIP" in codes
    assert "ZIP_SHA256_MISMATCH" in codes
    assert "SUSPECTED_1ULP_ERROR" in wcodes


def test_audit_valid_synthetic_catalog_strict_and_cli_smoke(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    cat = tmp_path / "c900_clean_demo"
    (cat / "data" / "processed").mkdir(parents=True)
    (cat / "reports").mkdir(parents=True)
    (cat / "zenodo_release").mkdir(parents=True)

    # Real 7-bit-aligned Gaia-like 19-digit IDs (all % 128 == 0, NOT float64-rounded!).
    ids = [str((4373465352415301632 + 128 * i)) for i in range(25)]
    csv_lines = ["source_id,vari_prob,nearest_nbr_arcsec,ztf_bls_perm_fap"]
    for i, sid in enumerate(ids):
        csv_lines.append(f"{sid},{0.5 if i % 2 == 0 else ''},1.85,{1.0 / 201.0:.6f}")
    csv_p = cat / "data" / "processed" / "master.csv"
    csv_p.write_text("\n".join(csv_lines) + "\n", encoding="utf-8")

    (cat / "data" / "processed" / "summary.json").write_text(
        gv.dumps_strict_json({"ok": True, "count": len(ids)}), encoding="utf-8"
    )
    (cat / "reports" / "report.md").write_text("# Clean Report\n| a | b |\n|---|---|\n| 1 | 2 |\n", encoding="utf-8")
    readme_bytes = b"# Clean Demo\nSee [report](reports/report.md) and [csv](data/processed/master.csv).\n"
    (cat / "README.md").write_bytes(readme_bytes)
    (cat / "zenodo_release" / "README.md").write_bytes(readme_bytes)
    (cat / "zenodo_release" / "zenodo_metadata_v1.0.json").write_text(
        gv.dumps_strict_json({
            "metadata": {
                "title": "Clean Demo Catalog (v1.0)",
                "version": "1.0",
                "description": "Synthetic clean fixture",
                "creators": [{"name": "Bustabad Alonso, Luis"}],
                "license": "cc-by-4.0",
            }
        }),
        encoding="utf-8",
    )
    zp = cat / "zenodo_release" / "clean_demo_v1.0.zip"
    entries = {
        "README.md": readme_bytes,
        "data/processed/master.csv": csv_p.read_bytes(),
    }
    manifest_lines = []
    with zipfile.ZipFile(zp, "w") as zf:
        for arc, data in entries.items():
            zf.writestr(arc, data)
            manifest_lines.append(f"{hashlib.sha256(data).hexdigest()}  {arc}")
        mtxt = "\n".join(manifest_lines) + "\n"
        zf.writestr("MANIFEST_SHA256.txt", mtxt.encode("utf-8"))
    (cat / "zenodo_release" / "MANIFEST_SHA256.txt").write_text(mtxt, encoding="utf-8")

    assert cli_main(["traps", "--json"]) == 0
    assert len(json.loads(capsys.readouterr().out)) == 25

    assert cli_main(["check-csv", str(csv_p)]) == 0
    assert "errors=0, warnings=0" in capsys.readouterr().out

    assert cli_main(["audit", str(cat), "--strict"]) == 0
    assert "errors=0, warnings=0" in capsys.readouterr().out


def test_sparse_dip_permutation_no_self_veto_irregular_20_nights() -> None:
    idx = (1, 8, 15)
    t = 59000.0 + np.arange(20, dtype=float)
    offset = np.random.default_rng(99).uniform(-0.1, 0.1, 20)
    offset[list(idx)] = 0.0
    t += 0.25 + offset
    y = np.zeros(20)
    y[list(idx)] = 0.30
    e = np.full(20, 0.02)

    unbiased = gv.compute_sparse_dip_permutation_pvalue(
        t, y, e, dep_mag=0.30, dur_d=0.05, n_nights_obs=3, n_trials=2000, seed=42,
    )
    legacy_fixed = gv.compute_sparse_dip_permutation_pvalue(
        t, y, e, dep_mag=0.30, dur_d=0.05, n_nights_obs=3, n_trials=2000, seed=42,
        exclude_injected_nights=False,
    )
    # Exact enumeration over C(20,3)=1140 gives 108/1140 (~0.0947) unbiased vs 1/1140 (~0.00088) fixed.
    assert unbiased["p_est"] > 0.06
    assert legacy_fixed["p_est"] < 0.01


def test_microlens_posterior_blocks_pinned_u0_and_splits_zero_pi_e() -> None:
    u0_pinned = gv.evaluate_microlens_posterior_hygiene(
        pi_e=0.2, pi_e_err=0.03, theta_e_mas=2.0, theta_e_err_mas=0.2,
        u0=0.25, u0_err=0.0,
    )
    assert u0_pinned["u0_pinned_or_1ulp"] is True
    assert u0_pinned["joint_valid_lens_mass"] is False
    assert math.isnan(u0_pinned["lens_mass_msun"])
    assert u0_pinned["algebraic_lens_mass_msun"] == pytest.approx(2.0 / (8.14415 * 0.2), rel=1e-6)

    zero_abs = gv.evaluate_microlens_posterior_hygiene(
        pi_e=0.0, pi_e_err=float("nan"), theta_e_mas=2.0, theta_e_err_mas=0.2,
    )
    assert zero_abs["pi_e_zero_absent"] is True
    assert zero_abs["pi_e_pinned_or_1ulp"] is True
    assert zero_abs["pi_e_positive_pinned_or_1ulp"] is False

    c22_mode = gv.evaluate_microlens_posterior_hygiene(
        pi_e=0.10, pi_e_err=0.039, theta_e_mas=2.0, theta_e_err_mas=0.2,
        source_parallax_mas=-0.02, source_parallax_err_mas=0.07,
        min_pi_e_snr=2.5, allow_2sigma_negative_source_parallax=True,
    )
    assert c22_mode["joint_valid_lens_mass"] is True
    assert c22_mode["pi_e_valid_3sig"] is False


def test_peters_gw_merger_time_exact_coupled_eccentric_integral() -> None:
    from scipy.integrate import quad

    t0 = gv.peters_gw_merger_time_myr(1.0, 1.0, 1.0, eccentricity=0.0)
    for e in (0.0, 1e-6, 0.5, 0.9):
        t_exact = gv.peters_gw_merger_time_myr(1.0, 1.0, 1.0, eccentricity=e)
        if e == 0.0:
            assert t_exact == pytest.approx(t0, rel=1e-12)
            continue
        c0 = (1.0 - e * e) * (e ** (-12.0 / 19.0)) * ((1.0 + 121.0 * e * e / 304.0) ** (-870.0 / 2299.0))
        val, _ = quad(
            lambda x: (x ** (29.0 / 19.0)) * ((1.0 + 121.0 * x * x / 304.0) ** (1181.0 / 2299.0)) / ((1.0 - x * x) ** 1.5),
            0.0,
            e,
            epsabs=0.0,
            epsrel=1e-12,
        )
        ref = t0 * (48.0 / 19.0) * (c0 ** 4) * val
        assert t_exact == pytest.approx(ref, rel=1e-9)
        if e >= 0.5:
            t_inst = gv.peters_gw_merger_time_myr(1.0, 1.0, 1.0, eccentricity=e, integrate_eccentricity=False)
            assert t_exact > t_inst


def test_audit_release_markdown_resolves_manifest_entries_and_strict_no_double_count(tmp_path: Path) -> None:
    cat = tmp_path / "c950_manifest_links"
    (cat / "data" / "processed").mkdir(parents=True)
    (cat / "zenodo_release").mkdir(parents=True)
    (cat / "data" / "processed" / "master.csv").write_text(
        "source_id,pi_e_error\n4061275548455342080,1e-17\n", encoding="utf-8",
    )
    (cat / "zenodo_release" / "AUDIT_v1.1.md").write_text(
        "# Audit\nSee [data](data/confirmed.csv) and [code](code/src/run.py).\n",
        encoding="utf-8",
    )
    h = hashlib.sha256(b"x").hexdigest()
    (cat / "zenodo_release" / "MANIFEST_SHA256.txt").write_text(
        f"{h}  data/confirmed.csv\n{h}  code/src/run.py\n", encoding="utf-8",
    )

    rep_norm = gv.audit_catalog_dir(cat, strict=False)
    assert rep_norm.passed is True
    assert len(rep_norm.warnings) == 1
    assert rep_norm.stats["strict_promoted_warnings"] == 0

    rep_strict = gv.audit_catalog_dir(cat, strict=True)
    assert rep_strict.passed is False
    assert len(rep_strict.errors) == 1
    assert len(rep_strict.warnings) == 0
    assert rep_strict.stats["strict_promoted_warnings"] == 1
