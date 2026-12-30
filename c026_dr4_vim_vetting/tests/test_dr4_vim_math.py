"""Offline unit tests for Color #26 (c026_dr4_vim_vetting) core math & blind classifier."""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

SRC_DIR = Path(__file__).resolve().parents[1] / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from dr4_vim_math import (
    BUCKET_B1_TRIPLE_EB,
    BUCKET_B2_PULS_LPV,
    BUCKET_B3_OTHER_YSO,
    BUCKET_B4_RESOLVED_OR_BORDERLINE,
    BUCKET_B5_REFUTED,
    TIER_B1_VIMF_GAIA_ONLY,
    TIER_B1_VIMF_ZTF_OR_RVS,
    TIER_B1_VIML_ORBITAL,
    TIER_B2_CEPHEID_BINARY,
    TIER_B2_LPV_SYMBIOTIC,
    TIER_B2_RRLYRAE_BINARY,
    analyze_ztf_vim_lightcurve,
    classify_c026_vim,
    classify_vsx_vim,
    compute_position_angle_deg,
    compute_vim_geometry_and_kinematics,
    evaluate_nss_masses_glare_overlap,
    evaluate_nss_resolved_pair_kinematics,
    evaluate_spurious_scanangle_vim,
    evaluate_vim_neighbor_and_halo,
    load_ztf_curve_any,
    pa_diff_mod180_deg,
)


def _base_clean_row(**overrides):
    row = {
        "phot_variable_flag": "VARIABLE",
        "spurious_vim_flag": False,
        "close_unbound_blend_flag": False,
        "close_pa_aligned_blend_flag": False,
        "halo_reason": "CLEAN_ISOLATED",
        "halo_is_physical_wide_companion": False,
        "in_nss_resolved_pair": False,
        "nss_rp_physical_bool": "",
        "resolved_physical_vim_pair_flag": False,
        "viml_unbound_flag": False,
        "in_qso_candidates": False,
        "in_vari_agn": False,
        "plx_snr": 20.0,
        "qso_classprob_quasar": float("nan"),
        "ztf_flat_refutation": False,
        "ztf_var_confirmed": False,
        "vim_r_snr": 15.0,
        "significance": 12.0,
        "tuwe": 1.0,
        "efficiency": 0.90,
        "flags": 0,
        "solution_type": "VIMF",
        "dvim_r_snr": float("nan"),
        "num_selected_rv": float("nan"),
        "in_vari_eb": False,
        "in_vari_lpv": False,
        "in_vari_rrlyrae": False,
        "in_vari_cepheid": False,
        "nss_orb_solution_type": "",
        "vari_clf_best_class": "",
        "vari_clf_best_prob": float("nan"),
        "neowise_ir_lpv_flag": False,
    }
    row.update(overrides)
    return row


def test_pa_diff_mod180_wraparound():
    assert pa_diff_mod180_deg(1.0, 179.0) == pytest.approx(2.0, abs=1e-6)
    assert pa_diff_mod180_deg(10.0, 190.0) == pytest.approx(0.0, abs=1e-6)
    assert pa_diff_mod180_deg(0.0, 90.0) == pytest.approx(90.0, abs=1e-6)
    assert math.isnan(pa_diff_mod180_deg(float("nan"), 15.0))


def test_position_angle_east_of_north():
    assert compute_position_angle_deg(10.0, 0.0, 10.0, 0.001) == pytest.approx(0.0, abs=0.1)
    assert compute_position_angle_deg(10.0, 0.0, 10.001, 0.0) == pytest.approx(90.0, abs=0.1)
    assert compute_position_angle_deg(10.0, 0.0, 10.0, -0.001) == pytest.approx(180.0, abs=0.1)
    assert compute_position_angle_deg(10.0, 0.0, 9.999, 0.0) == pytest.approx(270.0, abs=0.1)


def test_vim_geometry_vimf_basic():
    res = compute_vim_geometry_and_kinematics(
        solution_type="VIMF",
        vim_d_ra=3.0, vim_d_ra_error=0.1,
        vim_d_dec=4.0, vim_d_dec_error=0.1,
        vim_parallax=2.0, vim_parallax_error=0.05,
        gs_parallax=2.2, gs_parallax_error=0.05,
        ref_flux_g=1000.0, phot_g_mean_flux=1000.0,
        ipd_gof_harmonic_amplitude=0.10,
        ipd_gof_harmonic_phase=math.degrees(math.atan2(3.0, 4.0)),
    )
    assert res["vim_r_mas"] == pytest.approx(5.0, rel=1e-6)
    assert res["vim_r_snr"] == pytest.approx(50.0, rel=1e-6)
    assert res["a_min_au"] == pytest.approx(2.5, rel=1e-6)
    assert res["plx_diff_sigma"] == pytest.approx(0.2 / math.hypot(0.05, 0.05), rel=1e-5)
    assert res["vim_ipd_pa_diff_deg"] == pytest.approx(0.0, abs=1e-5)
    assert res["ref_flux_ratio"] == pytest.approx(1.0, rel=1e-6)
    assert res["has_viml_derivative"] is False
    assert res["viml_unbound_flag"] is False


def test_viml_bound_keplerian_triple():
    # D = 10 mas, dD = 1 mas/yr, plx = 5 mas -> M_min = (10 * 1) / (8*pi^2 * 125) = 0.001 M_sun
    res = compute_vim_geometry_and_kinematics(
        solution_type="VIML",
        vim_d_ra=10.0, vim_d_ra_error=0.2,
        vim_d_dec=0.0, vim_d_dec_error=0.2,
        derivative_vim_d_ra=0.0, derivative_vim_d_ra_error=0.05,
        derivative_vim_d_dec=1.0, derivative_vim_d_dec_error=0.05,
        vim_parallax=5.0, vim_parallax_error=0.05,
        bp_rp=0.8,
    )
    assert res["has_viml_derivative"] is True
    assert res["viml_angle_deg"] == pytest.approx(90.0, abs=1e-5)
    assert res["viml_timescale_yr"] == pytest.approx(10.0, rel=1e-5)
    assert res["m_vim_min_msun"] < 0.01
    assert res["viml_unbound_flag"] is False


def test_viml_hyperbolic_unbound_flagged():
    # D = 10 mas, dD = 10 mas/yr, plx = 0.5 mas -> M_min ~ 1000 / (78.96 * 0.125) ~ 101 M_sun
    res = compute_vim_geometry_and_kinematics(
        solution_type="VIML",
        vim_d_ra=10.0, vim_d_ra_error=0.1,
        vim_d_dec=0.0, vim_d_dec_error=0.1,
        derivative_vim_d_ra=10.0, derivative_vim_d_ra_error=0.2,
        derivative_vim_d_dec=0.0, derivative_vim_d_dec_error=0.2,
        vim_parallax=0.5, vim_parallax_error=0.01,
        bp_rp=1.1,
    )
    assert res["viml_angle_deg"] == pytest.approx(0.0, abs=1e-5)
    assert res["m_vim_min_3sig_msun"] > 50.0
    assert res["viml_unbound_flag"] is True


def test_neighbor_pa_aligned_unbound_optical_blend():
    res = evaluate_vim_neighbor_and_halo(
        target_sid="1000000000000000001",
        target_ra_dr3=180.0, target_dec_dr3=0.0, target_g=14.0,
        target_plx=3.0, target_plx_err=0.05,
        target_pmra=10.0, target_pmra_err=0.05, target_pmdec=-5.0, target_pmdec_err=0.05,
        vim_pa_deg=90.0,
        neighbors=[
            # Self match should be ignored
            {"source_id": "1000000000000000001", "ra": 180.0, "dec": 0.0, "phot_g_mean_mag": 14.0, "sep_arcsec": 0.0},
            # Unbound East contaminant at 1.2" -> PA=90 deg matches VIM PA=90 deg
            {
                "source_id": "2000000000000000002", "ra": 180.0 + 1.2 / 3600.0, "dec": 0.0,
                "phot_g_mean_mag": 15.5, "sep_arcsec": 1.2,
                "parallax": 0.4, "parallax_error": 0.08,
                "pmra": -2.0, "pmra_error": 0.08, "pmdec": 1.0, "pmdec_error": 0.08,
            },
        ],
    )
    assert res["n_dr3_neighbors_30arcsec"] == 1
    assert res["close_unbound_blend_flag"] is True
    assert res["close_pa_aligned_blend_flag"] is True
    assert res["resolved_physical_vim_pair_flag"] is False
    assert res["closest_blend_vim_pa_diff_deg"] == pytest.approx(0.0, abs=0.5)


def test_neighbor_comoving_physical_pair_and_halo_rescue():
    res = evaluate_vim_neighbor_and_halo(
        target_sid="1000000000000000001",
        target_ra_dr3=180.0, target_dec_dr3=0.0, target_g=14.0,
        target_plx=5.0, target_plx_err=0.05,
        target_pmra=10.0, target_pmra_err=0.05, target_pmdec=-5.0, target_pmdec_err=0.05,
        vim_pa_deg=92.0,
        neighbors=[
            {
                "source_id": "3000000000000000003", "ra": 180.0 + 1.8 / 3600.0, "dec": 0.0,
                "phot_g_mean_mag": 13.0, "sep_arcsec": 1.8,
                "parallax": 5.02, "parallax_error": 0.05,
                "pmra": 10.1, "pmra_error": 0.06, "pmdec": -4.9, "pmdec_error": 0.06,
            },
        ],
    )
    assert res["close_unbound_blend_flag"] is False
    assert res["resolved_physical_vim_pair_flag"] is True
    assert res["halo_is_physical_wide_companion"] is True


def test_neighbor_bright_optical_halo_glare():
    res = evaluate_vim_neighbor_and_halo(
        target_sid="1000000000000000001",
        target_ra_dr3=180.0, target_dec_dr3=0.0, target_g=14.5,
        target_plx=2.0, target_plx_err=0.05,
        target_pmra=0.0, target_pmra_err=0.1, target_pmdec=0.0, target_pmdec_err=0.1,
        vim_pa_deg=45.0,
        neighbors=[
            {
                "source_id": "4000000000000000004", "ra": 180.0 + 10.0 / 3600.0, "dec": 0.0,
                "phot_g_mean_mag": 8.0, "sep_arcsec": 10.0,
                "parallax": 15.0, "parallax_error": 0.05,
                "pmra": 40.0, "pmra_error": 0.05, "pmdec": -30.0, "pmdec_error": 0.05,
            },
        ],
    )
    assert res["halo_reason"] != "CLEAN_ISOLATED"
    assert res["halo_is_physical_wide_companion"] is False
    assert res["brightest_halo_sid"] == "4000000000000000004"


def test_spurious_scanangle_vim():
    clean = evaluate_spurious_scanangle_vim(astro_scanangle_sig35=1.5, phot_g_scanangle_sig24=2.0, phot_g_corr_ipd=0.1)
    assert clean["spurious_vim_flag"] is False
    phot_bad = evaluate_spurious_scanangle_vim(astro_scanangle_sig35=2.0, phot_g_scanangle_sig24=7.0, phot_g_corr_ipd=-0.6)
    assert phot_bad["spurious_phot_scanangle_flag"] is True
    assert phot_bad["spurious_vim_flag"] is True
    astro_bad = evaluate_spurious_scanangle_vim(astro_scanangle_sig35=12.0, phot_g_scanangle_sig24=5.0, phot_g_corr_ipd=0.1)
    assert astro_bad["spurious_astro_scanangle_flag"] is True
    assert astro_bad["spurious_vim_flag"] is True


def test_load_ztf_curve_any_snad_clrcoeff_and_dict_oid(tmp_path: Path):
    payload = {
        "1234567890123": {
            "meta": {"filter": "zg", "coord": {"ra": 180.0, "dec": 20.0}},
            "lc": [
                {"mjd": 59000.1, "mag": 14.0, "magerr": 0.02, "clrcoeff": 0.08},
                {"mjd": 59001.1, "mag": 14.2, "magerr": 0.02, "clrcoeff": -0.05},
            ],
        }
    }
    jp = tmp_path / "curve.json"
    jp.write_text(json.dumps(payload), encoding="utf-8")
    df = load_ztf_curve_any(jp)
    assert df is not None and len(df) == 2
    assert (df["catflags"] == 0).all()
    assert (df["oid"].astype(str) == "1234567890123").all()
    assert (df["filtercode"] == "zg").all()


def test_analyze_ztf_chromatic_and_period_recovery():
    rng = np.random.default_rng(42)
    t_g = np.sort(rng.uniform(58500.0, 59500.0, 120))
    t_r = np.sort(rng.uniform(58500.0, 59500.0, 120))
    p_true = 3.21
    # Hot variable diluted by red companion: A_g = 0.30, A_r = 0.12 -> A_g/A_r ~ 2.5
    mag_g = 14.5 + 0.15 * np.sin(2.0 * np.pi * t_g / p_true) + rng.normal(0.0, 0.012, len(t_g))
    mag_r = 14.0 + 0.06 * np.sin(2.0 * np.pi * t_r / p_true) + rng.normal(0.0, 0.012, len(t_r))
    df = pd.DataFrame({
        "oid": [1] * len(t_g) + [2] * len(t_r),
        "filtercode": ["zg"] * len(t_g) + ["zr"] * len(t_r),
        "mjd": np.concatenate([t_g, t_r]),
        "mag": np.concatenate([mag_g, mag_r]),
        "magerr": np.full(len(t_g) + len(t_r), 0.012),
        "catflags": 0,
    })
    res = analyze_ztf_vim_lightcurve(df, ra_deg=180.0, dec_deg=25.0, gaia_periods_d=[p_true])
    assert res["ztf_analyzed"] is True
    assert res["ztf_var_confirmed"] is True
    assert res["ztf_flat_refutation"] is False
    assert res["ztf_period_matches_gaia"] is True
    assert res["ztf_amp_g_over_r"] > 1.8
    assert res["ztf_chromatic_class"] == "HOT_VAR_RED_COMPANION"


def test_analyze_ztf_flat_refutation():
    rng = np.random.default_rng(7)
    t_g = np.sort(rng.uniform(58500.0, 59500.0, 60))
    t_r = np.sort(rng.uniform(58500.0, 59500.0, 60))
    df = pd.DataFrame({
        "oid": [1] * len(t_g) + [2] * len(t_r),
        "filtercode": ["zg"] * len(t_g) + ["zr"] * len(t_r),
        "mjd": np.concatenate([t_g, t_r]),
        "mag": np.concatenate([14.5 + rng.normal(0.0, 0.008, len(t_g)), 14.0 + rng.normal(0.0, 0.008, len(t_r))]),
        "magerr": np.full(len(t_g) + len(t_r), 0.012),
        "catflags": 0,
    })
    res = analyze_ztf_vim_lightcurve(df, ra_deg=180.0, dec_deg=25.0)
    assert res["ztf_analyzed"] is True
    assert res["ztf_var_confirmed"] is False
    assert res["ztf_flat_refutation"] is True


def test_evaluate_nss_masses_glare_overlap():
    # Massive 3 Msun companion around a 1 Msun solar primary -> F2/F1 >> 1 (dark remnant allowed!)
    res = evaluate_nss_masses_glare_overlap(
        in_nss_masses=True, combination_method="AstroSpectroSB1",
        m1=1.0, m1_lower=0.9, m2_lower=3.0,
        mg0_mag=4.7, bp_rp0_mag=0.82,
    )
    assert res["nss_masses_dark_cand"] is True
    assert res["nss_masses_f2f1_eff"] > 10.0
    assert res["nss_masses_glare_veto"] is False

    # 1.5 Msun companion around a luminous 5 Msun B-star -> F2/F1 << 0.5 (host glare hides MS star -> veto!)
    res_d = evaluate_nss_masses_glare_overlap(
        in_nss_masses=True, combination_method="SB1_M1",
        m1=5.0, m1_lower=4.0, m2_lower=1.5,
        mg0_mag=-1.5, bp_rp0_mag=-0.1, teff_est_k=15000.0, radius_flame=3.0,
    )
    assert res_d["nss_masses_dark_cand"] is True
    assert res_d["nss_masses_f2f1_eff"] < 0.50
    assert res_d["nss_masses_glare_veto"] is True


def test_classify_vsx_vim_groups():
    p1, g1 = classify_vsx_vim("V1234 Cyg", "EA/SD")
    assert g1 == "EB_EA_EB_EW"
    p2, g2 = classify_vsx_vim("R Leo", "M")
    assert g2 == "PULS_LPV_MIRA"
    p3, g3 = classify_vsx_vim("RR Lyr", "RRAB")
    assert g3 == "PULS_RRL_CEP_DSCT"
    p4, g4 = classify_vsx_vim("Z And", "ZAND")
    assert g4 == "CV_SYST_NOVA"
    p5, g5 = classify_vsx_vim("T Tau", "INT")
    assert g5 == "YSO_ROT_BE"


def test_classify_c026_all_5_buckets_and_subtiers():
    # B5 checks
    assert classify_c026_vim(_base_clean_row(phot_variable_flag="NON_VARIABLE"))["final_bucket"] == BUCKET_B5_REFUTED
    assert classify_c026_vim(_base_clean_row(spurious_vim_flag=True))["final_bucket"] == BUCKET_B5_REFUTED
    r_pa = classify_c026_vim(_base_clean_row(close_unbound_blend_flag=True, close_pa_aligned_blend_flag=True))
    assert r_pa["final_bucket"] == BUCKET_B5_REFUTED and "CLOSE_PA_ALIGNED_OPTICAL_BLEND" in r_pa["veto_reasons"]
    assert classify_c026_vim(_base_clean_row(halo_reason="BRIGHT_HALO_10ARCSEC", halo_is_physical_wide_companion=False))["final_bucket"] == BUCKET_B5_REFUTED
    assert classify_c026_vim(_base_clean_row(in_nss_resolved_pair=True, nss_rp_physical_bool=False))["final_bucket"] == BUCKET_B5_REFUTED
    assert classify_c026_vim(_base_clean_row(viml_unbound_flag=True))["final_bucket"] == BUCKET_B5_REFUTED
    assert classify_c026_vim(_base_clean_row(in_qso_candidates=True, plx_snr=1.5))["final_bucket"] == BUCKET_B5_REFUTED
    assert classify_c026_vim(_base_clean_row(ztf_flat_refutation=True))["final_bucket"] == BUCKET_B5_REFUTED

    # B4 checks
    assert classify_c026_vim(_base_clean_row(resolved_physical_vim_pair_flag=True))["final_bucket"] == BUCKET_B4_RESOLVED_OR_BORDERLINE
    assert classify_c026_vim(_base_clean_row(in_nss_resolved_pair=True, nss_rp_physical_bool=True))["final_bucket"] == BUCKET_B4_RESOLVED_OR_BORDERLINE
    assert classify_c026_vim(_base_clean_row(vim_r_snr=4.2))["final_bucket"] == BUCKET_B4_RESOLVED_OR_BORDERLINE
    assert classify_c026_vim(_base_clean_row(flags=1, tuwe=1.5))["final_bucket"] == BUCKET_B4_RESOLVED_OR_BORDERLINE
    assert classify_c026_vim(_base_clean_row(ztf_flat_refutation=True, in_vari_eb=True))["final_bucket"] == BUCKET_B4_RESOLVED_OR_BORDERLINE

    # B1 sub-tiers
    r_b1l = classify_c026_vim(_base_clean_row(in_vari_eb=True, solution_type="VIML", dvim_r_snr=7.0))
    assert r_b1l["final_bucket"] == BUCKET_B1_TRIPLE_EB and r_b1l["sub_tier"] == TIER_B1_VIML_ORBITAL
    r_b1z = classify_c026_vim(_base_clean_row(in_vari_eb=True, ztf_var_confirmed=True))
    assert r_b1z["final_bucket"] == BUCKET_B1_TRIPLE_EB and r_b1z["sub_tier"] == TIER_B1_VIMF_ZTF_OR_RVS
    r_b1g = classify_c026_vim(_base_clean_row(vari_clf_best_class="ECL", vari_clf_best_prob=0.85))
    assert r_b1g["final_bucket"] == BUCKET_B1_TRIPLE_EB and r_b1g["sub_tier"] == TIER_B1_VIMF_GAIA_ONLY

    # B2 sub-tiers
    r_lpv = classify_c026_vim(_base_clean_row(in_vari_lpv=True))
    assert r_lpv["final_bucket"] == BUCKET_B2_PULS_LPV and r_lpv["sub_tier"] == TIER_B2_LPV_SYMBIOTIC
    r_cep = classify_c026_vim(_base_clean_row(in_vari_cepheid=True))
    assert r_cep["final_bucket"] == BUCKET_B2_PULS_LPV and r_cep["sub_tier"] == TIER_B2_CEPHEID_BINARY
    r_rr = classify_c026_vim(_base_clean_row(in_vari_rrlyrae=True))
    assert r_rr["final_bucket"] == BUCKET_B2_PULS_LPV and r_rr["sub_tier"] == TIER_B2_RRLYRAE_BINARY

    # B3
    assert classify_c026_vim(_base_clean_row(vari_clf_best_class="YSO", vari_clf_best_prob=0.9))["final_bucket"] == BUCKET_B3_OTHER_YSO


def test_classify_c026_zero_vsx_leakage():
    a = classify_c026_vim(_base_clean_row(in_vari_eb=True, vsx_name="Algol", vsx_type="EA", vsx_class_group="EB_EA_EB_EW", vsx_provenance="VSX_INDEPENDENT"))
    b = classify_c026_vim(_base_clean_row(in_vari_eb=True, vsx_name="FAKE", vsx_type="QSO", vsx_class_group="NONE", vsx_provenance=""))
    assert a == b


def test_unknown_neighbor_data_and_faint_2p5_not_refuted():
    # Missing neighbor G_mag produces UNKNOWN_NEIGHBOR_DATA in gaia_vetting -> must NOT be refuted.
    ev = evaluate_vim_neighbor_and_halo(
        target_sid="1000000000000000001",
        target_ra_dr3=180.0, target_dec_dr3=0.0, target_g=13.5,
        target_plx=2.0, target_plx_err=0.05,
        target_pmra=1.0, target_pmra_err=0.1, target_pmdec=-1.0, target_pmdec_err=0.1,
        vim_pa_deg=30.0,
        neighbors=[{"source_id": "9000000000000000009", "ra": 180.0 + 15.0 / 3600.0, "dec": 0.0, "phot_g_mean_mag": float("nan"), "sep_arcsec": 15.0}],
    )
    assert ev["halo_reason"] == "CLEAN_ISOLATED"
    # Faint DeltaG > 4 background star at 2.3" should not cause BRIGHT_HALO_GLARE refutation.
    res = classify_c026_vim(_base_clean_row(in_vari_eb=True, halo_reason="GAIA_NEIGHBOR_BLEND_2P5ARC", close_unbound_blend_flag=False))
    assert res["final_bucket"] == BUCKET_B1_TRIPLE_EB


def test_nss_resolved_pair_mas_conversion_and_kinematic_binding():
    # ResolvedPairFixed with sep=2170 mas -> 2.17 arcsec, BOUND_FIXED -> B4 (not B5!)
    k_fix = evaluate_nss_resolved_pair_kinematics(solution_type="ResolvedPairFixed", sep_raw=2170.0, sep_au=900.0, plx_mas=2.4)
    assert k_fix["nss_rp_sep_arcsec"] == pytest.approx(2.17, rel=1e-4)
    assert k_fix["nss_rp_kinematic_status"] == "BOUND_FIXED"
    r_b4 = classify_c026_vim(_base_clean_row(in_vari_eb=True, in_nss_resolved_pair=True, nss_rp_sep_arcsec=2.17, nss_rp_kinematic_status="BOUND_FIXED"))
    assert r_b4["final_bucket"] == BUCKET_B4_RESOLVED_OR_BORDERLINE

    # Wide bound pair (sep=3.4") stays clean B1 (outer quadruple companion!)
    r_wide = classify_c026_vim(_base_clean_row(in_vari_eb=True, in_nss_resolved_pair=True, nss_rp_sep_arcsec=3.40, nss_rp_kinematic_status="BOUND_FIXED"))
    assert r_wide["final_bucket"] == BUCKET_B1_TRIPLE_EB

    # Unbound fast optical flyby (dpm=50 mas/yr at 1 kpc -> v_rel=237 km/s >> v_esc) at 1.8" -> B5
    k_unb = evaluate_nss_resolved_pair_kinematics(solution_type="ResolvedPairLinear", sep_raw=1800.0, sep_au=1800.0, pmra_diff=40.0, pmdec_diff=30.0, plx_mas=1.0)
    assert k_unb["nss_rp_kinematic_status"] == "UNBOUND_OPTICAL"
    r_b5 = classify_c026_vim(_base_clean_row(in_vari_eb=True, in_nss_resolved_pair=True, nss_rp_sep_arcsec=1.80, nss_rp_kinematic_status="UNBOUND_OPTICAL"))
    assert r_b5["final_bucket"] == BUCKET_B5_REFUTED and "UNBOUND_RESOLVED_PAIR" in r_b5["veto_reasons"]


def test_dk_tau_bound_visual_binary_protected_from_optical_blend_b5():
    r = classify_c026_vim(_base_clean_row(
        in_nss_resolved_pair=True, nss_rp_sep_arcsec=2.38, nss_rp_kinematic_status="BOUND_LINEAR",
        close_unbound_blend_flag=True, close_pa_aligned_blend_flag=True, closest_blend_sep_arcsec=2.38,
    ))
    assert r["final_bucket"] == BUCKET_B4_RESOLVED_OR_BORDERLINE


def test_trap7_galactic_star_in_qso_candidates_not_vetoed():
    # Galactic Be/GCAS star with plx_snr=14.5 and qso_classprob_quasar=0.999 MUST NOT be called a QSO!
    r = classify_c026_vim(_base_clean_row(in_qso_candidates=True, plx_snr=14.5, qso_classprob_quasar=0.999))
    assert r["final_bucket"] == BUCKET_B3_OTHER_YSO


def test_viml_linear_breakdown_and_aperiodic_yso_ztf_confirm():
    res_vl = compute_vim_geometry_and_kinematics(
        solution_type="VIML",
        vim_d_ra=1.0, vim_d_ra_error=0.05, vim_d_dec=0.0, vim_d_dec_error=0.05,
        derivative_vim_d_ra=0.0, derivative_vim_d_ra_error=0.05,
        derivative_vim_d_dec=2.0, derivative_vim_d_dec_error=0.05,
        vim_parallax=4.0, vim_parallax_error=0.05,
    )
    assert res_vl["viml_timescale_yr"] == pytest.approx(0.5, rel=1e-4)
    assert res_vl["viml_linear_breakdown_flag"] is True
    assert res_vl["viml_unbound_flag"] is False

    # Extreme aperiodic YSO (DK Tau-like, p95_p05 > 1 mag, large MAD) confirmed by ZTF
    rng = np.random.default_rng(11)
    t_g = np.sort(rng.uniform(58500.0, 59500.0, 80))
    mag_g = 13.0 + rng.uniform(-0.8, 0.8, len(t_g))
    df = pd.DataFrame({"oid": 1, "filtercode": "zg", "mjd": t_g, "mag": mag_g, "magerr": 0.02, "catflags": 0})
    z = analyze_ztf_vim_lightcurve(df, ra_deg=67.0, dec_deg=26.0)
    assert z["ztf_analyzed"] is True
    assert z["ztf_var_confirmed"] is True
    assert z["ztf_flat_refutation"] is False
