"""Offline unit tests for Color #27 (c027_dr4_cepheid_vetting) core math & blind classifier."""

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

from dr4_cepheid_math import (
    BUCKET_B1_GOLD_CEPHEID,
    BUCKET_B2_BINARY_OR_CROWDED,
    BUCKET_B3_RECLASS_OR_RRL_OVERLAP,
    BUCKET_B4_BORDERLINE_QUALITY,
    BUCKET_B5_REFUTED,
    LMC_MU_MAG,
    SMC_MU_MAG,
    TIER_B1_ACEP_CLEAN,
    TIER_B1_DCEP_GOLD,
    TIER_B1_T2CEP_CLEAN,
    TIER_B2_BINARY_ORBIT_OR_RV,
    TIER_B2_CHROMATIC_BLUE_COMP,
    TIER_B2_CROWDING_BIASED,
    _fast_alias_mask_sorted,
    analyze_ztf_cepheid_lightcurve,
    classify_c027_cepheid,
    classify_host_environment,
    classify_vsx_cepheid,
    dr3_neighbourhood_mas_to_arcsec,
    evaluate_cepheid_crowding_and_halo,
    evaluate_leavitt_pl_consistency,
    evaluate_nss_resolved_pair_kinematics,
    evaluate_spurious_scanangle_cepheid,
    load_ztf_curve_any,
    parse_nss_rp_physical_flags,
    predict_leavitt_mwg,
    primary_cepheid_period_d,
)
from gaia_vetting import is_lunar_or_diurnal_alias


def _base_clean_cepheid(**overrides):
    row = {
        "type_best_classification": "DCEP",
        "mode_best_classification": "FUNDAMENTAL",
        "cep_period_d": 5.37,
        "phot_variable_flag": "VARIABLE",
        "in_vari_eb": False,
        "in_nss_eclipsing_binary": False,
        "in_vari_rrlyrae": False,
        "in_vari_lpv": False,
        "in_vari_yso": False,
        "in_vari_compact_companion": False,
        "in_vari_rotation_modulation": False,
        "in_vari_ms_oscillator": False,
        "in_vari_agn": False,
        "in_qso_candidates": False,
        "qso_classlabel_dsc": "",
        "qso_classprob_quasar": float("nan"),
        "in_mc_sky_cone": False,
        "plx_snr": 25.0,
        "spurious_phot_scanangle_flag": False,
        "spurious_astro_scanangle_flag": False,
        "spurious_scanangle_flag": False,
        "ztf_analyzed": False,
        "ztf_var_confirmed": False,
        "ztf_flat_refutation": False,
        "ztf_eb_double_period_flag": False,
        "ztf_even_odd_2p_sigma": float("nan"),
        "ztf_chromatic_class": "NO_DUAL_BAND",
        "ztf_period_match": "NO_MATCH",
        "ztf_is_alias": False,
        "pl_severe_outlier_flag": False,
        "pl_ridge_mismatch_flag": False,
        "mc_foreground_plx_flag": False,
        "halo_reason": "CLEAN_ISOLATED",
        "halo_6_30_is_physical_wide": False,
        "brightest_halo_g": float("nan"),
        "nearest_nb_sep_arcsec": float("nan"),
        "crowding_delta_mag_2p5arc": 0.0,
        "crowding_delta_mag_unbound_2p5arc": 0.0,
        "has_comoving_close_2p5arc": False,
        "in_nss_resolved_pair": False,
        "nss_rp_kinematic_status": "NONE",
        "nss_rp_sep_arcsec": float("nan"),
        "nss_orb_solution_type": "",
        "nss_orb_period_d": float("nan"),
        "source_orbital_period": float("nan"),
        "in_nss_acceleration_astro": False,
        "in_nss_non_linear_spectro": False,
        "in_nss_vim_fl": False,
        "vari_clf_best_class": "CEP",
        "phi_rise": 0.30,
        "r21_g": 0.35,
        "peak_to_peak_g": 0.55,
        "ruwe": 1.02,
        "num_clean_epochs_g": 45,
    }
    row.update(overrides)
    return row


def test_primary_cepheid_period_priority():
    assert primary_cepheid_period_d(pf=5.366, p1_o=3.8) == (pytest.approx(5.366), "pf")
    assert primary_cepheid_period_d(pf=float("nan"), p1_o=2.46) == (pytest.approx(2.46), "p1_o")
    assert primary_cepheid_period_d(pf=float("nan"), p1_o=float("nan"), p2_o=0.61) == (pytest.approx(0.61), "p2_o")
    assert primary_cepheid_period_d(fund_freq1=0.25) == (pytest.approx(4.0), "inv_fund_freq1")


def test_host_environment_lmc_smc_and_foreground():
    lmc = classify_host_environment(80.9, -69.8, plx_mas=0.02, plx_err_mas=0.03, g_mag=14.5, ruwe=1.05)
    assert lmc["host_environment"] == "LMC"
    assert lmc["dist_mod_mag"] == pytest.approx(LMC_MU_MAG)
    assert lmc["mc_foreground_plx_flag"] is False

    smc = classify_host_environment(13.2, -72.8, plx_mas=0.01, plx_err_mas=0.03, g_mag=15.5, ruwe=1.02)
    assert smc["host_environment"] == "SMC"
    assert smc["dist_mod_mag"] == pytest.approx(SMC_MU_MAG)

    # Corrupted astrometry (RUWE=NaN or RUWE=5.0) inside LMC cone MUST NOT falsely eject a real LMC Cepheid!
    lmc_bad_ruwe = classify_host_environment(80.9, -69.8, plx_mas=0.80, plx_err_mas=0.08, g_mag=15.5, ruwe=5.06)
    assert lmc_bad_ruwe["host_environment"] == "LMC"
    assert lmc_bad_ruwe["mc_foreground_plx_flag"] is False
    lmc_nan_ruwe = classify_host_environment(80.9, -69.8, plx_mas=0.80, plx_err_mas=0.08, g_mag=15.5, ruwe=float("nan"))
    assert lmc_nan_ruwe["host_environment"] == "LMC"

    # Genuine clean-RUWE foreground MW halo/dwarf star inside LMC cone (plx=0.22 mas, SNR=33, RUWE=1.05) -> MW foreground!
    fg = classify_host_environment(80.9, -69.8, plx_mas=0.22, plx_err_mas=0.0067, g_mag=13.3, ruwe=1.05)
    assert fg["host_environment"] == "MILKY_WAY_FIELD"
    assert fg["mc_foreground_plx_flag"] is True
    assert fg["dist_mod_mag"] == pytest.approx(10.0 - 5.0 * math.log10(0.22))


def test_leavitt_pl_consistency_gold_mismatch_and_outlier():
    # Classical delta Cep-like star (P = 5.37 d, M_W,G ~ -4.89 on LMC ridge) at LMC mu = 18.477 -> W_G ~ 13.59
    ev_gold = evaluate_leavitt_pl_consistency(
        cep_type="DCEP", cep_mode="FUNDAMENTAL", period_d=5.37,
        int_g=15.49, int_bp=16.09, int_rp=15.09, dist_mod_mag=LMC_MU_MAG, host_environment="LMC",
    )
    assert abs(ev_gold["pl_resid_mag"]) < 0.1
    assert ev_gold["pl_severe_outlier_flag"] is False
    assert ev_gold["pl_ridge_mismatch_flag"] is False

    # Type II Cepheid (M_W,G ~ -2.89 at P=5.37 d) mislabeled as DCEP -> ridge mismatch!
    ev_mis = evaluate_leavitt_pl_consistency(
        cep_type="DCEP", cep_mode="FUNDAMENTAL", period_d=5.37,
        int_g=17.49, int_bp=18.09, int_rp=17.09, dist_mod_mag=LMC_MU_MAG, host_environment="LMC",
    )
    assert ev_mis["pl_ridge_mismatch_flag"] is True
    assert ev_mis["pl_best_ridge"] == "T2CEP"
    assert ev_mis["pl_severe_outlier_flag"] is False

    # Foreground M-dwarf / contact binary with clean RUWE=1.02 at M_W,G = +3.5 -> severe PL outlier!
    ev_out = evaluate_leavitt_pl_consistency(
        cep_type="DCEP", cep_mode="FUNDAMENTAL", period_d=5.37,
        int_g=11.0, int_bp=11.6, int_rp=10.6, dist_mod_mag=5.6,
        plx_mas=7.58, plx_err_mas=0.05, host_environment="MILKY_WAY_FIELD", ruwe=1.02,
    )
    assert ev_out["pl_severe_outlier_flag"] is True

    # Corrupted RUWE=4.74 MW parallax MUST NOT fire pl_severe_outlier_flag!
    ev_bad = evaluate_leavitt_pl_consistency(
        cep_type="DCEP", cep_mode="FUNDAMENTAL", period_d=5.37,
        int_g=11.0, int_bp=11.6, int_rp=10.6, dist_mod_mag=5.6,
        plx_mas=7.58, plx_err_mas=0.05, host_environment="MILKY_WAY_FIELD", ruwe=4.74,
    )
    assert ev_bad["pl_severe_outlier_flag"] is False


def test_crowding_delta_mag_and_halo_glare():
    # Neighbor 2.0 mag fainter at 1.5" -> flux ratio = 10^(-0.8) = 0.1585 -> Delta m_crowd = 0.160 mag!
    ev = evaluate_cepheid_crowding_and_halo(
        target_sid="1000000000000000001", target_ra_dr3=80.0, target_dec_dr3=-69.0, target_g=14.0,
        target_plx=0.02, target_plx_err=0.03, target_pmra=1.8, target_pmra_err=0.05, target_pmdec=0.3, target_pmdec_err=0.05,
        neighbors=[
            {"source_id": "1000000000000000001", "ra": 80.0, "dec": -69.0, "phot_g_mean_mag": 14.0, "sep_arcsec": 0.0},
            {"source_id": "2000000000000000002", "ra": 80.0 + 1.5 / 3600.0, "dec": -69.0, "phot_g_mean_mag": 16.0, "sep_arcsec": 1.5},
        ],
    )
    assert ev["n_dr3_neighbors_2p5arcsec"] == 1
    assert ev["crowding_delta_mag_2p5arc"] == pytest.approx(2.5 * math.log10(1.0 + 10.0 ** -0.8), rel=1e-4)
    assert ev["halo_reason"] == "CLEAN_ISOLATED"

    # Bright 8.0 mag star at 10" from G=14.5 target -> halo glare!
    ev_h = evaluate_cepheid_crowding_and_halo(
        target_sid="1000000000000000001", target_ra_dr3=180.0, target_dec_dr3=0.0, target_g=14.5,
        target_plx=0.5, target_plx_err=0.03, target_pmra=0.0, target_pmra_err=0.05, target_pmdec=0.0, target_pmdec_err=0.05,
        neighbors=[{
            "source_id": "3000000000000000003", "ra": 180.0 + 10.0 / 3600.0, "dec": 0.0,
            "phot_g_mean_mag": 8.0, "sep_arcsec": 10.0,
            "parallax": 15.0, "parallax_error": 0.05, "pmra": 30.0, "pmra_error": 0.05, "pmdec": -20.0, "pmdec_error": 0.05,
        }],
    )
    assert ev_h["halo_reason"] != "CLEAN_ISOLATED"
    assert ev_h["halo_6_30_is_physical_wide"] is False


def test_spurious_scanangle_holl23_red_chi2_guard():
    # High-amplitude real Cepheid with phot_g_scanangle_red_chi2=50,000 MUST NOT be refuted!
    real_cep = evaluate_spurious_scanangle_cepheid(
        astro_scanangle_sig35=1.5, astro_scanangle_red_chi2=1.2,
        phot_g_scanangle_sig24=18.0, phot_g_scanangle_red_chi2=50000.0, phot_g_corr_ipd=0.6,
    )
    assert real_cep["spurious_scanangle_flag"] is False

    # True low-chi2 astrometric scan-angle artefact -> flagged!
    art = evaluate_spurious_scanangle_cepheid(
        astro_scanangle_sig35=9.2, astro_scanangle_red_chi2=2.5,
        phot_g_scanangle_sig24=2.1, phot_g_scanangle_red_chi2=1200.0, phot_g_corr_ipd=0.1,
    )
    assert art["spurious_astro_scanangle_flag"] is True
    assert art["spurious_scanangle_flag"] is True


def test_ztf_cepheid_chromatic_oid_align_and_double_period_eb():
    rng = np.random.default_rng(27)
    t_g = np.sort(rng.uniform(58500.0, 59500.0, 140))
    t_r = np.sort(rng.uniform(58500.0, 59500.0, 140))
    p_cep = 4.25
    # Realistic sawtooth Cepheid with stronger g amplitude (A_g/A_r ~ 1.6) + 0.35 mag OID offset!
    ph_g = 2.0 * np.pi * t_g / p_cep
    ph_r = 2.0 * np.pi * t_r / p_cep
    mag_g = 14.2 + np.where(np.arange(len(t_g)) < 70, 0.0, 0.35) + 0.32 * np.cos(ph_g) + 0.10 * np.cos(2 * ph_g + 0.7) + rng.normal(0.0, 0.012, len(t_g))
    mag_r = 13.5 + 0.20 * np.cos(ph_r) + 0.06 * np.cos(2 * ph_r + 0.7) + rng.normal(0.0, 0.012, len(t_r))
    df = pd.DataFrame({
        "oid": [10] * 70 + [11] * 70 + [20] * len(t_r),
        "filtercode": ["zg"] * len(t_g) + ["zr"] * len(t_r),
        "mjd": np.concatenate([t_g, t_r]),
        "mag": np.concatenate([mag_g, mag_r]),
        "magerr": np.full(len(t_g) + len(t_r), 0.012),
        "catflags": 0,
    })
    res = analyze_ztf_cepheid_lightcurve(df, ra_deg=290.0, dec_deg=25.0, gaia_period_d=p_cep)
    assert res["ztf_analyzed"] is True
    assert res["ztf_period_match"] == "MATCH_1X"
    assert res["ztf_is_alias"] is False
    assert res["ztf_amp_g_over_r"] == pytest.approx(1.6, rel=0.12)
    assert res["ztf_chromatic_class"] == "TYPICAL_PULSATION_CHROMATIC"
    assert res["ztf_eb_double_period_flag"] is False
    assert res["ztf_var_confirmed"] is True

    # Eclipsing binary with P_orb = 2.40 d (primary 0.45 mag, secondary 0.15 mag) mis-folded by Gaia at P_Gaia = 1.20 d!
    t_eb = np.sort(rng.uniform(58500.0, 59500.0, 240))
    p_orb = 2.40
    ph_eb = ((t_eb - t_eb[0]) / p_orb) % 1.0
    dip1 = 0.45 * np.exp(-0.5 * (np.minimum(ph_eb, 1.0 - ph_eb) / 0.04) ** 2)
    dip2 = 0.15 * np.exp(-0.5 * (np.abs(ph_eb - 0.5) / 0.04) ** 2)
    df_eb = pd.DataFrame({
        "oid": 1, "filtercode": "zr", "mjd": t_eb,
        "mag": 14.0 + dip1 + dip2 + rng.normal(0.0, 0.01, len(t_eb)),
        "magerr": 0.01, "catflags": 0,
    })
    res_eb = analyze_ztf_cepheid_lightcurve(df_eb, ra_deg=290.0, dec_deg=25.0, gaia_period_d=1.20)
    assert res_eb["ztf_even_odd_2p_sigma"] >= 4.5
    assert res_eb["ztf_eb_double_period_flag"] is True


def test_fast_alias_mask_parity_and_flat_multi_oid():
    grid = np.linspace(1.0 / 300.0, 12.5, 40000)
    assert np.array_equal(_fast_alias_mask_sorted(grid), is_lunar_or_diurnal_alias(grid))

    rng = np.random.default_rng(5)
    t1 = np.sort(rng.uniform(58500.0, 59000.0, 40))
    t2 = np.sort(rng.uniform(59050.0, 59550.0, 40))
    df = pd.DataFrame({
        "oid": [1] * 40 + [2] * 40, "filtercode": ["zg"] * 80,
        "mjd": np.concatenate([t1, t2]),
        "mag": np.concatenate([14.0 + rng.normal(0.0, 0.006, 40), 14.45 + rng.normal(0.0, 0.006, 40)]),
        "magerr": 0.012, "catflags": 0,
    })
    res = analyze_ztf_cepheid_lightcurve(df, ra_deg=290.0, dec_deg=25.0)
    assert res["ztf_flat_refutation"] is True
    assert res["ztf_var_confirmed"] is False


def test_nss_resolved_pair_and_vsx_regex_boundaries():
    p_tup = parse_nss_rp_physical_flags("(false, false)")
    assert p_tup["is_tuple"] is True and p_tup["scalar_bool"] is None and p_tup["any_flag_true"] is False
    kin = evaluate_nss_resolved_pair_kinematics(solution_type="ResolvedPairFixed", sep_raw=1850.0, sep_au=900.0, plx_mas=2.0)
    assert kin["nss_rp_sep_arcsec"] == pytest.approx(1.85)
    assert kin["nss_rp_kinematic_status"] == "BOUND_FIXED"

    assert classify_vsx_cepheid("delta Cep", "DCEP")[1] == "CEP_CLASSICAL"
    assert classify_vsx_cepheid("W Vir", "CWA")[1] == "CEP_TYPE2"
    assert classify_vsx_cepheid("XZ Cet", "ACEP")[1] == "CEP_ANOMALOUS"
    assert classify_vsx_cepheid("RR Lyr", "RRAB")[1] == "RRLYRAE"
    assert classify_vsx_cepheid("W UMa", "EW")[1] == "EB_IMPOSTOR"
    assert classify_vsx_cepheid("V1234", "RS")[1] == "ROT_YSO_IMPOSTOR"
    assert classify_vsx_cepheid("WISE J123", "MISC")[1] == "VAR_OTHER"


def test_classify_c027_all_5_buckets_and_pulsation_vs_binary_trap():
    # Single DCEP with Gaia NSS "Pulsation" solution MUST stay B1 GOLD (NOT mislabeled as binary B2!)
    r_puls = classify_c027_cepheid(_base_clean_cepheid(nss_orb_solution_type="Pulsation", nss_orb_period_d=5.37))
    assert r_puls["final_bucket"] == BUCKET_B1_GOLD_CEPHEID and r_puls["sub_tier"] == TIER_B1_DCEP_GOLD

    # DCEP with SB1 locked on P_puls MUST also stay B1 (not confused with binary!), while P_orb=520 d -> B2!
    r_sb1_p = classify_c027_cepheid(_base_clean_cepheid(nss_orb_solution_type="SB1", nss_orb_period_d=5.38))
    assert r_sb1_p["final_bucket"] == BUCKET_B1_GOLD_CEPHEID
    r_sb1_b = classify_c027_cepheid(_base_clean_cepheid(nss_orb_solution_type="SB1", nss_orb_period_d=520.0))
    assert r_sb1_b["final_bucket"] == BUCKET_B2_BINARY_OR_CROWDED and r_sb1_b["sub_tier"] == TIER_B2_BINARY_ORBIT_OR_RV

    # T2CEP and ACEP clean -> B1 sub-tiers
    assert classify_c027_cepheid(_base_clean_cepheid(type_best_classification="T2CEP"))["sub_tier"] == TIER_B1_T2CEP_CLEAN
    assert classify_c027_cepheid(_base_clean_cepheid(type_best_classification="ACEP"))["sub_tier"] == TIER_B1_ACEP_CLEAN

    # B2: crowding >= 0.05 mag (including severe 0.45 mag at >0.5"), astrometric scan-angle pair, chromatic blue companion, Orbital binary, Gaia Cepheid RV orbit
    assert classify_c027_cepheid(_base_clean_cepheid(crowding_delta_mag_2p5arc=0.12))["sub_tier"] == TIER_B2_CROWDING_BIASED
    assert classify_c027_cepheid(_base_clean_cepheid(crowding_delta_mag_unbound_2p5arc=0.45, nearest_nb_sep_arcsec=1.2))["final_bucket"] == BUCKET_B2_BINARY_OR_CROWDED
    assert classify_c027_cepheid(_base_clean_cepheid(spurious_astro_scanangle_flag=True))["final_bucket"] == BUCKET_B2_BINARY_OR_CROWDED
    assert classify_c027_cepheid(_base_clean_cepheid(ztf_analyzed=True, ztf_period_match="MATCH_1X", ztf_chromatic_class="DILUTED_OR_ACHROMATIC_BLUE_COMP_OR_EB"))["sub_tier"] == TIER_B2_CHROMATIC_BLUE_COMP
    assert classify_c027_cepheid(_base_clean_cepheid(source_orbital_period=850.0))["final_bucket"] == BUCKET_B2_BINARY_OR_CROWDED

    # B3: dual Cepheid + RR Lyrae overlap, vari_clf_best_class=RR, T2CEP P>70 d, or Leavitt PL ridge mismatch
    assert classify_c027_cepheid(_base_clean_cepheid(in_vari_rrlyrae=True))["final_bucket"] == BUCKET_B3_RECLASS_OR_RRL_OVERLAP
    assert classify_c027_cepheid(_base_clean_cepheid(vari_clf_best_class="RR"))["final_bucket"] == BUCKET_B3_RECLASS_OR_RRL_OVERLAP
    assert classify_c027_cepheid(_base_clean_cepheid(type_best_classification="T2CEP", cep_period_d=85.0))["final_bucket"] == BUCKET_B3_RECLASS_OR_RRL_OVERLAP
    assert classify_c027_cepheid(_base_clean_cepheid(pl_ridge_mismatch_flag=True))["final_bucket"] == BUCKET_B3_RECLASS_OR_RRL_OVERLAP

    # B4: soft rotation/MS-oscillator conflict, symmetric low-amp T2CEP EB/ROT risk, or ZTF period mismatch
    assert classify_c027_cepheid(_base_clean_cepheid(in_vari_rotation_modulation=True))["final_bucket"] == BUCKET_B4_BORDERLINE_QUALITY
    assert classify_c027_cepheid(_base_clean_cepheid(type_best_classification="T2CEP", phi_rise=0.50, r21_g=0.14, peak_to_peak_g=0.18))["final_bucket"] == BUCKET_B4_BORDERLINE_QUALITY
    assert classify_c027_cepheid(_base_clean_cepheid(ztf_analyzed=True, ztf_period_match="NO_MATCH"))["final_bucket"] == BUCKET_B4_BORDERLINE_QUALITY

    # B5: NSS EclipsingBinary, ZTF 2x EB (0.8-12 d), severe PL outlier, sub-0.5" blend, Holl+23 phot scan-angle fake
    assert classify_c027_cepheid(_base_clean_cepheid(in_nss_eclipsing_binary=True))["final_bucket"] == BUCKET_B5_REFUTED
    assert classify_c027_cepheid(_base_clean_cepheid(ztf_eb_double_period_flag=True, cep_period_d=4.5))["final_bucket"] == BUCKET_B5_REFUTED
    # RV Tau alternating minima at P=20 d MUST NOT trigger ZTF 2x EB refutation!
    assert classify_c027_cepheid(_base_clean_cepheid(ztf_eb_double_period_flag=True, cep_period_d=20.0))["final_bucket"] == BUCKET_B1_GOLD_CEPHEID
    assert classify_c027_cepheid(_base_clean_cepheid(pl_severe_outlier_flag=True))["final_bucket"] == BUCKET_B5_REFUTED
    assert classify_c027_cepheid(_base_clean_cepheid(crowding_delta_mag_unbound_2p5arc=0.85, nearest_nb_sep_arcsec=0.4))["final_bucket"] == BUCKET_B5_REFUTED
    assert classify_c027_cepheid(_base_clean_cepheid(spurious_phot_scanangle_flag=True))["final_bucket"] == BUCKET_B5_REFUTED
    # Phot scan-angle flag confirmed at exact 1x period in ZTF -> routed to B2, NOT B5!
    assert classify_c027_cepheid(_base_clean_cepheid(spurious_phot_scanangle_flag=True, ztf_analyzed=True, ztf_period_match="MATCH_1X"))["final_bucket"] == BUCKET_B2_BINARY_OR_CROWDED

    # Trap #7: distant/Magellanic Cepheid in qso_candidates (even plx_snr=0.5 & label=star/quasar) MUST NOT be blindly refuted!
    assert classify_c027_cepheid(_base_clean_cepheid(in_qso_candidates=True, plx_snr=0.5, qso_classlabel_dsc="star"))["final_bucket"] == BUCKET_B1_GOLD_CEPHEID
    assert classify_c027_cepheid(_base_clean_cepheid(in_qso_candidates=True, plx_snr=0.5, qso_classlabel_dsc="quasar", qso_classprob_quasar=0.99, in_mc_sky_cone=True))["final_bucket"] == BUCKET_B1_GOLD_CEPHEID
    # Non-saturating 4" GAIA_WING_BLEND_6ARC is ground-seeing advisory, NOT a Gaia space-PSF refutation!
    assert classify_c027_cepheid(_base_clean_cepheid(halo_reason="GAIA_WING_BLEND_6ARC", brightest_halo_g=14.0))["final_bucket"] == BUCKET_B1_GOLD_CEPHEID
    assert classify_c027_cepheid(_base_clean_cepheid(halo_reason="BRIGHT_STAR_HALO_GLARE_30ARC", brightest_halo_g=7.2))["final_bucket"] == BUCKET_B2_BINARY_OR_CROWDED


def test_classify_c027_zero_vsx_and_ogle_leakage():
    a = classify_c027_cepheid(_base_clean_cepheid(vsx_name="delta Cep", vsx_type="DCEP", vsx_class_group="CEP_CLASSICAL", ogle_id="OGLE-LMC-CEP-0001", ogle_class="CEP"))
    b = classify_c027_cepheid(_base_clean_cepheid(vsx_name="FAKE", vsx_type="EA", vsx_class_group="EB_IMPOSTOR", ogle_id="OGLE-LMC-ECL-9999", ogle_class="ECL"))
    assert a == b


def test_dr3_neighbourhood_mas_to_arcsec_conversion():
    # gaiadr4.dr3_neighbourhood.angular_distance is stored in milliarcseconds (mas).
    assert dr3_neighbourhood_mas_to_arcsec(48.2) == pytest.approx(0.0482, rel=1e-9)
    assert dr3_neighbourhood_mas_to_arcsec(0.0) == pytest.approx(0.0)
    assert math.isnan(dr3_neighbourhood_mas_to_arcsec(-1.0))
    assert math.isnan(dr3_neighbourhood_mas_to_arcsec(""))


def test_multimode_1o2o_leavitt_relation_and_smc_overluminous_fg_rescue():
    # Test all three MULTI-mode period_source branches (pf -> F, p1_o -> 1O, p2_o -> 2O)!
    p_test = 1.25
    assert predict_leavitt_mwg("DCEP", "MULTI", p_test, period_source="pf") == pytest.approx(
        predict_leavitt_mwg("DCEP", "FUNDAMENTAL", p_test), rel=1e-9
    )
    mw_1o = predict_leavitt_mwg("DCEP", "FIRST_OVERTONE", p_test)
    assert predict_leavitt_mwg("DCEP", "MULTI", p_test, period_source="p1_o") == pytest.approx(mw_1o, rel=1e-9)
    assert predict_leavitt_mwg("DCEP", "MULTI", p_test, period_source="p2_o") == pytest.approx(
        predict_leavitt_mwg("DCEP", "SECOND_OVERTONE", p_test), rel=1e-9
    )
    ev_1o2o = evaluate_leavitt_pl_consistency(
        cep_type="DCEP", cep_mode="MULTI", period_d=p_test, period_source="p1_o",
        int_g=LMC_MU_MAG + mw_1o + 1.90 * 0.6, int_bp=LMC_MU_MAG + mw_1o + 1.90 * 0.6 + 0.3,
        int_rp=LMC_MU_MAG + mw_1o + 1.90 * 0.6 - 0.3, dist_mod_mag=LMC_MU_MAG, host_environment="LMC",
    )
    assert abs(ev_1o2o["pl_resid_mag"]) < 0.01

    # DF Hyi-like foreground Halo ACEP inside SMC sky cone (resid ~ -3.9 mag): MUST route to B4, NOT B5!
    ev_df = evaluate_leavitt_pl_consistency(
        cep_type="ACEP", cep_mode="FUNDAMENTAL", period_d=1.1226, period_source="pf",
        int_g=14.4, int_bp=14.7, int_rp=14.1,
        dist_mod_mag=SMC_MU_MAG, host_environment="SMC", ruwe=1.05,
    )
    assert ev_df["pl_cloud_overluminous_fg_flag"] is True
    assert ev_df["pl_severe_outlier_flag"] is False
    r_df = classify_c027_cepheid(_base_clean_cepheid(pl_cloud_overluminous_fg_flag=True, pl_severe_outlier_flag=False))
    assert r_df["final_bucket"] == BUCKET_B4_BORDERLINE_QUALITY
    assert "MC_CONE_OVERLUMINOUS_CHECK_MEMBERSHIP" in r_df["veto_reasons"]
