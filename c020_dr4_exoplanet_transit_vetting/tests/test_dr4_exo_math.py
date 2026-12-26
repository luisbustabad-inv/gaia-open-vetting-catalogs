"""Offline unit tests for Color #20 (Gaia DR4 Exoplanet & Planetary-Transit Vetting)."""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest

SRC_DIR = Path(__file__).resolve().parents[1] / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

import dr4_exo_math as dm


def test_gaia_dr4_epoch_and_propagation():
    assert dm.epoch_year_to_mjd(2017.5) == pytest.approx(57936.375, abs=1e-6)
    ra_j, dec_j = dm.propagate_ra_dec(180.0, 0.0, 100.0, -200.0, from_epoch_yr=2017.5, to_epoch_yr=2000.0)
    # -17.5 yr * 100 mas/yr = -1.75 arcsec in RA; +3.50 arcsec in Dec.
    assert (ra_j - 180.0) * 3600.0 == pytest.approx(-1.75, abs=1e-4)
    assert (dec_j - 0.0) * 3600.0 == pytest.approx(+3.50, abs=1e-4)


def test_angular_sep_and_dr3_dr4_self_match_guard():
    assert dm.angular_sep_arcsec(10.0, 20.0, 10.0, 20.0 + 1.0 / 3600.0) == pytest.approx(1.0, abs=1e-4)
    assert dm.is_self_match_dr3_neighbor("1234567890123456789", 15.0, "1234567890123456789", 15.0, 0.01) is True
    # Split/re-ID'd source at sep=0.12" and |dG|=0.15 mag -> excluded!
    assert dm.is_self_match_dr3_neighbor("1234567890123456789", 15.0, "9999999999999999999", 15.15, 0.12) is True
    # Genuine close neighbor at sep=1.20" -> kept as blend!
    assert dm.is_self_match_dr3_neighbor("1234567890123456789", 15.0, "9999999999999999999", 15.5, 1.20) is False


def test_trap19_comment_veto_parser():
    assert dm.parse_dr4_comment_veto("REJECTED") == (True, "REJECTED")
    assert dm.parse_dr4_comment_veto("SB2") == (True, "SB2")
    assert dm.parse_dr4_comment_veto("SB2?") == (True, "SB2?")
    assert dm.parse_dr4_comment_veto("REVIEW;REJECTED") == (True, "REJECTED")
    assert dm.parse_dr4_comment_veto("SPURIOUS") == (True, "SPURIOUS")
    assert dm.parse_dr4_comment_veto("DIB") == (True, "DIB")
    assert dm.parse_dr4_comment_veto("REVIEW") == (False, "")
    assert dm.parse_dr4_comment_veto("REVIEW;Gaia-RVOI-00055") == (False, "")
    assert dm.parse_dr4_comment_veto("Gaia-ASOI-07740") == (False, "")
    assert dm.parse_dr4_comment_veto("SB1") == (False, "")
    assert dm.parse_dr4_comment_veto("") == (False, "")


def test_gaia_tref_tcb_to_bjd_tdb_and_mjd_conversion():
    bjd = dm.gaia_tref_tcb_to_bjd_tdb(2660.68843)
    # Gaia DR4 epoch ~ JD 2457858 (2017); TCB - TDB is ~20 seconds (~0.00023 d).
    assert bjd == pytest.approx(2455197.5 + 2660.68843, abs=0.001)
    assert bjd < 2455197.5 + 2660.68843
    ztf_bjd = dm.mjd_to_bjd_tdb(58500.25, 100.0, 20.0)
    assert ztf_bjd == pytest.approx(2458500.75, abs=0.01)


def test_vsx_provenance_and_halo_classifier():
    assert dm.classify_vsx_provenance("Gaia DR3 12345") == "VSX_GAIA_AUTO"
    assert dm.classify_vsx_provenance("Gaia DR4 98765") == "VSX_GAIA_AUTO"
    assert dm.classify_vsx_provenance("Gaia-1 b") == "VSX_INDEPENDENT"
    assert dm.classify_vsx_provenance("WASP-74") == "VSX_INDEPENDENT"
    assert dm.classify_vsx_provenance("") == "NOT_IN_VSX"
    assert dm.classify_bright_halo_contamination(15.0, 2.0, 17.0) == "GAIA_NEIGHBOR_BLEND_2P5ARC"
    assert dm.classify_bright_halo_contamination(16.0, 18.0, 11.0) == "BRIGHT_STAR_HALO_GLARE_30ARC"
    assert dm.classify_bright_halo_contamination(16.0, 25.0, 15.0) == "CLEAN"


def test_forced_transit_recovers_hot_jupiter_and_flags_eb_secondary():
    rng = np.random.default_rng(42)
    p = 3.0526
    t0 = 2458200.5
    dur = 0.084
    t = np.sort(rng.uniform(2458200.0, 2459400.0, 700))
    ph = ((t - t0 + 0.5 * p) % p) - 0.5 * p
    y = rng.normal(0.0, 0.008, len(t))
    y[np.abs(ph) <= 0.5 * dur] += 0.017  # 17 mmag hot Jupiter!
    dy = np.full(len(t), 0.008)
    is_g = rng.random(len(t)) < 0.45
    is_r = ~is_g

    res = dm.audit_forced_gaia_transit(t, y, dy, is_g, is_r, p, t0, dur, gaia_depth_mmag=17.0)
    assert res["forced_snr"] >= 6.0
    assert res["forced_lono_snr"] >= 5.0
    assert res["forced_depth_mmag"] == pytest.approx(17.0, abs=4.5)
    assert res["forced_sec_snr"] < 3.5
    assert res["forced_oddeven_snr"] < 3.0
    assert res["forced_chrom_snr"] < 3.0

    # Inject a strong 30 mmag secondary eclipse at phase 0.5!
    ph_sec = ((t - (t0 + 0.5 * p) + 0.5 * p) % p) - 0.5 * p
    y_eb = y.copy()
    y_eb[np.abs(ph_sec) <= 0.5 * dur] += 0.030
    res_eb = dm.audit_forced_gaia_transit(t, y_eb, dy, is_g, is_r, p, t0, dur, gaia_depth_mmag=17.0)
    assert res_eb["forced_sec_snr"] >= 4.0


def test_forced_transit_detects_odd_even_mismatch():
    rng = np.random.default_rng(11)
    p = 2.50
    t0 = 2458300.0
    dur = 0.10
    t = np.sort(rng.uniform(2458300.0, 2459400.0, 900))
    ph = ((t - t0 + 0.5 * p) % p) - 0.5 * p
    in_m = np.abs(ph) <= 0.5 * dur
    ep = np.rint((t - t0) / p).astype(np.int64)
    y = rng.normal(0.0, 0.007, len(t))
    y[in_m & (np.abs(ep) % 2 == 0)] += 0.032
    y[in_m & (np.abs(ep) % 2 == 1)] += 0.008
    dy = np.full(len(t), 0.007)
    is_g = rng.random(len(t)) < 0.5
    res = dm.audit_forced_gaia_transit(t, y, dy, is_g, ~is_g, p, t0, dur, gaia_depth_mmag=20.0)
    assert res["forced_oddeven_snr"] >= 3.5


def test_compare_gaia_ztf_periods():
    assert dm.compare_gaia_ztf_periods(3.05, 3.052) == "EXACT_1X_MATCH"
    assert dm.compare_gaia_ztf_periods(2.00, 4.01) == "HALF_OR_2X_HARMONIC"
    assert dm.compare_gaia_ztf_periods(2.00, 1.00) == "HALF_OR_2X_HARMONIC"
    assert dm.compare_gaia_ztf_periods(45.0, 1.85) == "INCOMPATIBLE_HIERARCHICAL_TRIPLE"


def test_classifier_trap19_and_vari_eb_allsky():
    b, c, r = dm.classify_dr4_exo_candidate({"gaia_candidate_id": "Gaia-TROI-00099", "comments": "REJECTED", "dec": -60.0})
    assert b == dm.BUCKET_GAIA_REJ_ALIAS_OR_HALO and c == "BLIND_FP_DR4_COMMENT_VETO" and "REJECTED" in r

    b, c, _ = dm.classify_dr4_exo_candidate({"gaia_candidate_id": "Gaia-ASOI-00100", "comments": "SB2", "dec": -50.0})
    assert b == dm.BUCKET_GAIA_REJ_ALIAS_OR_HALO and c == "BLIND_FP_DR4_COMMENT_VETO"

    b, c, _ = dm.classify_dr4_exo_candidate({"gaia_candidate_id": "Gaia-TROI-00101", "in_dr4_vari_eb": True, "dec": -45.0})
    assert b == dm.BUCKET_EB_TRIPLE_OR_MIMIC and c == "BLIND_DR4_VARI_EB_OVERLAP"


def test_classifier_troi_confirmed_vs_eb_vs_shallow():
    base = {
        "gaia_candidate_id": "Gaia-TROI-00001", "dec": 20.0, "phot_g_mean_mag": 14.5,
        "halo_class": "CLEAN", "n_ztf_tot": 400, "transit_period_d": 3.05, "gaia_depth_mmag": 17.3,
        "forced_depth_mmag": 17.0, "forced_snr": 9.5, "forced_lono_snr": 8.0,
        "forced_n_nights": 6, "forced_n_in_g": 4, "forced_n_in_r": 5,
        "forced_sec_snr": 1.2, "forced_oddeven_snr": 0.9, "forced_chrom_snr": 0.8,
    }
    b, c, _ = dm.classify_dr4_exo_candidate(base)
    assert b == dm.BUCKET_VALIDATED_EXOPLANET and c == "BLIND_ZTF_STRONG_PLANETARY_TRANSIT_TROI"

    # Secondary eclipse -> EB!
    b, c, _ = dm.classify_dr4_exo_candidate(dict(base, forced_sec_snr=5.2))
    assert b == dm.BUCKET_EB_TRIPLE_OR_MIMIC and c == "BLIND_TROI_DEEP_OR_SECONDARY_EB"

    # Below ZTF noise floor -> unresolved shallow!
    b, c, _ = dm.classify_dr4_exo_candidate(dict(base, forced_snr=1.5, forced_lono_snr=1.1, forced_depth_mmag=3.0))
    assert b == dm.BUCKET_UNRESOLVED_CAND and c == "BLIND_SHALLOW_TROI_BELOW_ZTF_FLOOR"

    # Inflated / moderate-SNR TROI -> candidate/inflated tier inside Bucket 1!
    b, c, _ = dm.classify_dr4_exo_candidate(dict(base, forced_snr=4.4, forced_lono_snr=3.9))
    assert b == dm.BUCKET_VALIDATED_EXOPLANET and c == "BLIND_ZTF_CANDIDATE_OR_INFLATED_TRANSIT_TROI"
    b, c, _ = dm.classify_dr4_exo_candidate(dict(base, rp_est_rjup=2.15, r_star_source="FLAME"))
    assert b == dm.BUCKET_VALIDATED_EXOPLANET and c == "BLIND_ZTF_CANDIDATE_OR_INFLATED_TRANSIT_TROI"

    # R_p > 2.5 R_Jup with official FLAME/GSPPHOT radius -> EB mimic!
    b, c, r = dm.classify_dr4_exo_candidate(dict(base, rp_est_rjup=2.85, r_star_source="FLAME"))
    assert b == dm.BUCKET_EB_TRIPLE_OR_MIMIC and c == "BLIND_TROI_DEEP_OR_SECONDARY_EB" and "LARGE_RP_EB" in r


def test_classifier_asoi_planet_vs_blend_vs_stellar():
    base = {
        "gaia_candidate_id": "Gaia-ASOI-00500", "dec": 15.0, "phot_g_mean_mag": 14.0,
        "halo_class": "CLEAN", "n_ztf_tot": 300, "solution_type": "Orbital",
        "m2": 0.008, "m2_lower": 0.005, "m2_upper": 0.012, "tuwe": 1.05, "exoplanet_candidate_hrd_proba": 0.92,
        "nss_period_d": 450.0, "ztf_mad_mmag": 12.0, "ls_amp_mag": 0.003,
    }
    # ZTF-quiet ASOI orbits NEVER enter Bucket 1; m2_upper <= 13 MJup -> Bucket 2 planetary-mass tier!
    b, c, _ = dm.classify_dr4_exo_candidate(base)
    assert b == dm.BUCKET_UNRESOLVED_CAND and c == "BLIND_ZTF_QUIET_PLANETARY_MASS_ORBIT_LE_13MJUP"

    # 13 < m2_upper <= 84 MJup -> brown-dwarf / super-Jupiter tier in Bucket 2!
    b, c, _ = dm.classify_dr4_exo_candidate(dict(base, m2=0.015, m2_upper=0.029))
    assert b == dm.BUCKET_UNRESOLVED_CAND and c == "BLIND_ZTF_QUIET_BD_OR_SUPERJUP_ORBIT_13_84MJUP"

    # Alternative / PoorlyConstrained solutions NEVER pass well-constrained mass gate!
    for bad_sol in ("OrbitalAlternative", "OrbitalPoorlyConstrained", "DR3 OrbitalTargetedSearch"):
        b, c, _ = dm.classify_dr4_exo_candidate(dict(base, solution_type=bad_sol))
        assert b == dm.BUCKET_UNRESOLVED_CAND and c == "BLIND_ZTF_QUIET_ORBITAL_CAND_NEEDS_RV"

    # Incompatible-period EB or PSF-blended background eclipser (Trap #16, strict ng>=5 & p<=0.005)!
    triple = dict(
        base, bls_period_d=2.14, bls_dur_d=0.11, bls_depth_mmag=220.0, bls_n_in=15,
        bls_n_in_g=7, bls_n_in_r=8, bls_n_nights=6, bls_n_flat_core=0, bls_snr_lono=45.0,
        bls_perm_fap=0.0,
    )
    b, c, r = dm.classify_dr4_exo_candidate(triple)
    assert b == dm.BUCKET_EB_TRIPLE_OR_MIMIC and c == "BLIND_ASOI_RVOI_INCOMPATIBLE_EB_OR_PSF_BLEND" and "TRAP16" in r

    # Sparse 4-night trigger must NOT enter BLIND_ASOI_RVOI_INCOMPATIBLE_EB_OR_PSF_BLEND!
    b4, c4, _ = dm.classify_dr4_exo_candidate(dict(triple, bls_n_nights=4))
    assert c4 != "BLIND_ASOI_RVOI_INCOMPATIBLE_EB_OR_PSF_BLEND"

    # Erratic YSO/dipper scatter routes to active rotator / erratic mimic, NOT EB!
    b_yso, c_yso, _ = dm.classify_dr4_exo_candidate(dict(triple, ztf_mad_mmag=95.0, chi2_trim_comb=8.5))
    assert b_yso == dm.BUCKET_EB_TRIPLE_OR_MIMIC and c_yso == "BLIND_STELLAR_MASS_OR_ACTIVE_ROTATOR_MIMIC"

    # Stellar-mass companion!
    b, c, _ = dm.classify_dr4_exo_candidate(dict(base, m2_lower=0.18, m2=0.25, m2_upper=0.35))
    assert b == dm.BUCKET_EB_TRIPLE_OR_MIMIC and c == "BLIND_STELLAR_MASS_BINARY"


def test_classifier_trap18_and_southern_and_bright():
    row_t18 = {
        "gaia_candidate_id": "Gaia-TROI-00444", "dec": 10.0, "phot_g_mean_mag": 15.0, "halo_class": "CLEAN",
        "n_ztf_tot": 250, "bls_period_d": 4.2, "bls_n_nights": 3, "bls_snr_lono": 12.0, "bls_perm_fap": 0.65,
    }
    b, c, _ = dm.classify_dr4_exo_candidate(row_t18)
    assert b == dm.BUCKET_GAIA_REJ_ALIAS_OR_HALO and c == "BLIND_FP_CHANCE_DIP_ALIGNMENT"

    assert dm.classify_dr4_exo_candidate({"gaia_candidate_id": "Gaia-ASOI-1", "dec": -40.0, "phot_g_mean_mag": 15.0})[1] == "BLIND_SOUTHERN_DEC_LE_M28"
    assert dm.classify_dr4_exo_candidate({"gaia_candidate_id": "Gaia-ASOI-2", "dec": 10.0, "phot_g_mean_mag": 10.2})[1] == "BLIND_SATURATED_BRIGHT_G12P6"
    assert dm.classify_dr4_exo_candidate({"gaia_candidate_id": "Gaia-ASOI-3", "dec": 10.0, "phot_g_mean_mag": 14.5, "n_ztf_tot": 12})[1] == "BLIND_LOW_ZTF_COVERAGE"


def test_resolve_bls_submultiple_recovers_exact_period():
    rng = np.random.default_rng(7)
    p_true = 1.4321
    t = np.sort(rng.uniform(0.0, 450.0, 650))
    ph = ((t - 10.0 + 0.5 * p_true) % p_true) - 0.5 * p_true
    y = rng.normal(0.0, 0.012, len(t))
    y[np.abs(ph) <= 0.04] += 0.25
    is_g = rng.random(len(t)) < 0.45
    pk, _, _, _, _, _, _, _, nflk, _, div_k = dm.resolve_bls_submultiple_period(
        t, y, is_g, ~is_g, 0.012, 2.0 * p_true, 10.0, 0.08, max_k=6, flat_floor_abs=0.04
    )
    assert div_k == 2
    assert abs(pk - p_true) / p_true < 0.01
    assert nflk == 0


def test_trap18_permutation_fap_deterministic():
    rng = np.random.default_rng(99)
    t = np.sort(rng.uniform(0.0, 500.0, 200))
    y = rng.normal(0.0, 0.01, len(t))
    dy = np.full(len(t), 0.01)
    f1, h1 = dm.compute_longp_permutation_fap(t, y, dy, 0.01, 0.06, 3, n_trials=40, seed=42)
    f2, h2 = dm.compute_longp_permutation_fap(t, y, dy, 0.01, 0.06, 3, n_trials=40, seed=42)
    assert f1 == f2 and h1 == h2 and 0.0 <= f1 <= 1.0


def test_sanitize_json_strict_rfc8259():
    raw = {"x": float("nan"), "y": float("inf"), "z": np.float64(2.5), "i": np.int64(9), "b": np.bool_(False)}
    txt = json.dumps(dm.sanitize_json(raw), allow_nan=False)
    assert json.loads(txt) == {"x": None, "y": None, "z": 2.5, "i": 9, "b": False}


def test_trimmed_chi2_rejects_single_frame_glint():
    rng = np.random.default_rng(5)
    y = rng.normal(0.0, 0.01, 80)
    y[10] = -0.80
    dy = np.full(80, 0.01)
    assert dm.compute_trimmed_chi2_red(y, dy, n_trim=2) < 2.0


def test_dither_consistency_trap17():
    t = np.array([100.0, 100.0 + 85.0 / 86400.0, 105.0, 105.0 + 600.0 / 86400.0])
    y = np.array([0.85, 0.01, 0.70, 0.65])
    dy = np.full(4, 0.05)
    c4, conf30 = dm.audit_dip5_dither_consistency(t, y, dy)
    assert c4 == 1 and conf30 == 2


def test_lunar_alias_masks_trap14_and_15():
    assert dm.is_extended_long_period_alias(1.0726) is True
    assert dm.is_orbital_alias(2.0 - 1.0 / dm.SYNODIC_MONTH_D) is True
    assert dm.is_orbital_alias(dm.SIDEREAL_FREQ_INV_DAY + 1.0 / dm.SYNODIC_MONTH_D) is True
    assert dm.is_orbital_alias(1.0 / 3.0526) is False
    assert dm._is_diurnal_integer_alias(5.0846) is False


def test_periods_agree_with_alias_variants():
    assert dm.periods_agree_with_alias(0.25, 0.50) is True
    assert dm.periods_agree_with_alias(0.20, 1.0 / (1.0 / 0.20 + 1.0)) is True
    assert dm.periods_agree_with_alias(0.20, 0.37) is False


def test_forced_transit_detects_chromatic_blend():
    rng = np.random.default_rng(21)
    p, t0, dur = 2.8, 2458250.0, 0.09
    t = np.sort(rng.uniform(2458250.0, 2459400.0, 800))
    ph = ((t - t0 + 0.5 * p) % p) - 0.5 * p
    in_m = np.abs(ph) <= 0.5 * dur
    is_g = rng.random(len(t)) < 0.5
    y = rng.normal(0.0, 0.007, len(t))
    y[in_m & is_g] += 0.045
    y[in_m & (~is_g)] += 0.012
    res = dm.audit_forced_gaia_transit(t, y, np.full(len(t), 0.007), is_g, ~is_g, p, t0, dur, gaia_depth_mmag=25.0)
    assert res["forced_chrom_snr"] >= 3.5


def test_classifier_chrom_oot_ellip_and_solved_ephem():
    base = {
        "gaia_candidate_id": "Gaia-TROI-00999", "dec": 20.0, "phot_g_mean_mag": 14.5,
        "halo_class": "CLEAN", "n_ztf_tot": 400, "transit_period_d": 3.05, "gaia_depth_mmag": 17.0,
        "forced_depth_mmag": 17.0, "forced_snr": 9.0, "forced_lono_snr": 7.5,
        "forced_n_nights": 6, "forced_n_in_g": 4, "forced_n_in_r": 4,
    }
    assert dm.classify_dr4_exo_candidate(dict(base, forced_chrom_snr=4.2))[1] == "BLIND_TROI_DEEP_OR_SECONDARY_EB"
    assert dm.classify_dr4_exo_candidate(dict(base, forced_oot_ellip_amp_mmag=22.0, forced_oot_lono_log10_fap=-12.0))[1] == "BLIND_TROI_DEEP_OR_SECONDARY_EB"
    solved = {
        "gaia_candidate_id": "Gaia-TROI-00777", "dec": 20.0, "phot_g_mean_mag": 14.5,
        "halo_class": "CLEAN", "n_ztf_tot": 400, "bls_period_d": 2.41, "bls_dur_d": 0.09,
        "bls_depth_mmag": 22.0, "bls_n_in": 18, "bls_n_in_g": 8, "bls_n_in_r": 10,
        "bls_n_nights": 6, "bls_n_flat_core": 0, "bls_snr_lono": 10.5, "bls_perm_fap": 0.0,
    }
    assert dm.classify_dr4_exo_candidate(solved)[1] == "BLIND_ZTF_SOLVED_EPHEM_TROI"


def test_classifier_oid_offset_and_halo_and_deep_troi():
    assert dm.classify_dr4_exo_candidate({
        "gaia_candidate_id": "Gaia-TROI-00010", "dec": 15.0, "phot_g_mean_mag": 15.0,
        "halo_class": "GAIA_NEIGHBOR_BLEND_2P5ARC", "n_ztf_tot": 200,
    })[1] == "BLIND_FP_HALO_OR_BLEND"
    assert dm.classify_dr4_exo_candidate({
        "gaia_candidate_id": "Gaia-ASOI-00010", "dec": 15.0, "phot_g_mean_mag": 15.0,
        "halo_class": "CLEAN", "n_ztf_tot": 200, "max_oid_offset_mag": 0.25,
    })[1] == "BLIND_FP_OID_OFFSET"
    assert dm.classify_dr4_exo_candidate({
        "gaia_candidate_id": "Gaia-TROI-00011", "dec": 15.0, "phot_g_mean_mag": 14.0,
        "halo_class": "CLEAN", "n_ztf_tot": 300, "transit_period_d": 2.0, "gaia_depth_mmag": 20.0,
        "forced_depth_mmag": 120.0, "forced_snr": 25.0, "forced_lono_snr": 20.0,
        "forced_n_nights": 8, "forced_n_in_g": 4, "forced_n_in_r": 4,
    })[1] == "BLIND_TROI_DEEP_OR_SECONDARY_EB"


def test_classifier_active_rotator_and_unresolved_asoi():
    base = {
        "gaia_candidate_id": "Gaia-ASOI-00888", "dec": 25.0, "phot_g_mean_mag": 14.0,
        "halo_class": "CLEAN", "n_ztf_tot": 250, "solution_type": "OrbitalPoorlyConstrained",
    }
    assert dm.classify_dr4_exo_candidate(base)[1] == "BLIND_ZTF_QUIET_ORBITAL_CAND_NEEDS_RV"
    rot = dict(base, ls_period_d=3.45, ls_amp_mag=0.055, ls_log10_fap=-30.0, ls_lono_log10_fap=-25.0, ls_dual_agree=True)
    assert dm.classify_dr4_exo_candidate(rot)[1] == "BLIND_STELLAR_MASS_OR_ACTIVE_ROTATOR_MIMIC"


def test_classifier_sat_deep_eb_removed():
    row = {
        "gaia_candidate_id": "Gaia-TROI-00333", "dec": 20.0, "phot_g_mean_mag": 11.8,
        "n_ztf_tot": 200, "bls_depth_mmag": 1240.0, "bls_snr_lono": 85.0, "bls_n_flat_core": 0,
    }
    b, c, _ = dm.classify_dr4_exo_candidate(row)
    assert b == dm.BUCKET_SOUTH_LOWZTF_OR_BRIGHT and c == "BLIND_SATURATED_BRIGHT_G12P6"


def test_analyze_dr4_exo_host_curve_smoke():
    rng = np.random.default_rng(1)
    t = np.sort(rng.uniform(2458200.0, 2458900.0, 180))
    y = rng.normal(0.0, 0.01, len(t))
    dy = np.full(len(t), 0.01)
    is_g = rng.random(len(t)) < 0.5
    out = dm.analyze_dr4_exo_host_curve(t, y, dy, is_g, ~is_g, n_bls_short=400, n_bls_long=200)
    assert out["n_ztf_tot"] == 180
    assert math.isfinite(out["chi2_trim_comb"])


def test_forced_sec_snr_ignores_single_night_outlier():
    """A single noisy night at phase ~0.45 must NOT trigger a secondary-eclipse EB veto."""
    rng = np.random.default_rng(77)
    p, t0, dur = 2.45, 2459000.0, 0.08
    t_bg = 2458200.0 + np.sort(rng.uniform(0.0, 1400.0, size=500))
    ph_bg = ((t_bg - t0 + 0.5 * p) % p) - 0.5 * p
    t_bg = t_bg[np.abs(ph_bg) > 1.2 * dur]
    y_bg = rng.normal(0.0, 0.008, size=len(t_bg))
    t_tr = t0 + np.array([10, 25, 42, 61, 83, 105, 130, 155]) * p
    y_tr = np.full(len(t_tr), 0.016) + rng.normal(0.0, 0.004, size=len(t_tr))
    t_sp = t0 + 50.45 * p + np.linspace(-0.008, 0.008, 4)
    y_sp = np.full(4, 0.140)
    t = np.concatenate([t_bg, t_tr, t_sp])
    yv = np.concatenate([y_bg, y_tr, y_sp])
    dy = np.full(len(t), 0.008)
    is_g = (np.arange(len(t)) % 2) == 0
    ord_i = np.argsort(t)
    res = dm.audit_forced_gaia_transit(t[ord_i], yv[ord_i], dy[ord_i], is_g[ord_i], ~is_g[ord_i], p, t0, dur, 16.0)
    assert res["forced_sec_snr"] < 4.5
    assert res["forced_lono_snr"] > 3.2


def test_forced_median_resists_single_extreme_outlier():
    """A single 1500 mmag saturation dropout inside transit must NOT corrupt median depth, odd/even, or chrom SNR."""
    rng = np.random.default_rng(123)
    p, t0, dur = 3.602, 2458200.0, 0.11
    t = np.sort(rng.uniform(2458200.0, 2459400.0, 900))
    ph = ((t - t0 + 0.5 * p) % p) - 0.5 * p
    in_m = np.abs(ph) <= 0.5 * dur
    y = rng.normal(0.0, 0.008, len(t))
    y[in_m] += 0.011  # 11 mmag hot Jupiter
    in_idx = np.flatnonzero(in_m)
    assert len(in_idx) >= 12
    y[in_idx[0]] = 1.50  # catastrophic 1500 mmag outlier frame!
    is_g = (np.arange(len(t)) % 2) == 0
    res = dm.audit_forced_gaia_transit(t, y, np.full(len(t), 0.008), is_g, ~is_g, p, t0, dur, 11.0)
    assert res["forced_depth_mmag"] == pytest.approx(11.0, abs=4.0)
    assert (not math.isfinite(res["forced_oddeven_snr"])) or res["forced_oddeven_snr"] < 3.5
    assert (not math.isfinite(res["forced_chrom_snr"])) or res["forced_chrom_snr"] < 3.5


def test_forced_transit_rescues_toi5661_half_period():
    """When Gaia reports 0.5 * P_true (one arm clean transit, alternate arm flat), rescue 2x period."""
    rng = np.random.default_rng(5661)
    p_true = 2.83282
    p_gaia = 0.5 * p_true
    t0_true = 2458250.2
    dur = 0.09
    t = np.sort(rng.uniform(2458200.0, 2459500.0, 1400))
    ph_true = ((t - t0_true + 0.5 * p_true) % p_true) - 0.5 * p_true
    y = rng.normal(0.0, 0.007, len(t))
    y[np.abs(ph_true) <= 0.5 * dur] += 0.022  # 22 mmag transit only at even epochs of p_gaia!
    is_g = (np.arange(len(t)) % 2) == 0
    res = dm.audit_forced_gaia_transit(t, y, np.full(len(t), 0.007), is_g, ~is_g, p_gaia, t0_true, dur, 17.4)
    assert res["forced_period_2x_rescued"] is True
    assert res["forced_eff_period_d"] == pytest.approx(p_true, abs=1e-5)
    assert res["forced_lono_snr"] >= 4.0
    assert res["forced_depth_mmag"] == pytest.approx(22.0, abs=4.5)


def test_stellar_and_companion_radius_math():
    # Sun-like star at 100 pc (plx = 10 mas, G = 9.74, BP-RP = 0.82) -> ~1 R_sun.
    r_sun, teff = dm.estimate_stellar_radius_cmd(9.74, 10.0, 0.05, 0.82)
    assert 0.75 <= r_sun <= 1.30
    assert 5200.0 <= teff <= 6200.0
    # Poor parallax S/N < 3 rejected.
    r_bad, _ = dm.estimate_stellar_radius_cmd(14.0, 0.5, 0.3, 0.9)
    assert not math.isfinite(r_bad)
    # Priority order: FLAME > GSPPHOT > CMD_EST.
    assert dm.resolve_host_stellar_radius({"radius_flame": 1.25, "radius_gspphot": 1.40, "phot_g_mean_mag": 14.0, "parallax": 1.0, "bp_rp": 0.9})[1] == "FLAME"
    assert dm.resolve_host_stellar_radius({"radius_gspphot": 1.40, "phot_g_mean_mag": 14.0, "parallax": 1.0, "bp_rp": 0.9})[1] == "GSPPHOT"
    assert dm.resolve_host_stellar_radius({"phot_g_mean_mag": 14.0, "parallax": 1.0, "bp_rp": 0.9})[1] == "CMD_EST"
    # Companion radius: 10 mmag transit across 1.0 R_sun star ~ 0.93 R_Jup!
    rp, reg = dm.compute_companion_radius_rjup(1.0, 10.0)
    assert rp == pytest.approx(0.932, abs=0.02) and reg == "PLANETARY_LE_1P8RJ"
    rp_i, reg_i = dm.compute_companion_radius_rjup(1.74, 17.8)
    assert 1.80 < rp_i <= 2.50 and reg_i == "INFLATED_HJ_OR_BD_1P8_2P5RJ"
    rp_s, reg_s = dm.compute_companion_radius_rjup(2.0, 40.0)
    assert rp_s > 2.50 and reg_s == "STELLAR_EB_GT_2P5RJ"


def test_hmjd_utc_to_bjd_tdb_eliminates_roemer_double_count():
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    from astropy.time import Time

    ra, dec, mjd_obs = 210.0, 32.0, 58800.3
    sc = SkyCoord(ra=ra * u.deg, dec=dec * u.deg, frame="icrs")
    tm = Time(mjd_obs, format="mjd", scale="utc", location=dm.PALOMAR_LOC)
    ltt_h = float(tm.light_travel_time(sc, kind="heliocentric").to_value(u.day))
    hmjd_snad = mjd_obs + ltt_h
    bjd_true = dm.mjd_to_bjd_tdb(mjd_obs, ra, dec)
    bjd_fixed = dm.hmjd_utc_to_bjd_tdb(hmjd_snad, ra, dec)
    assert abs(bjd_fixed - bjd_true) * 86400.0 < 0.01
    # Verify vector input matches scalar output.
    vec = dm.hmjd_utc_to_bjd_tdb(np.array([hmjd_snad, hmjd_snad + 180.0]), ra, dec)
    assert vec.shape == (2,) and abs(vec[0] - bjd_fixed) * 86400.0 < 1e-6


def test_master_catalog_auditor_invariants_when_present():
    import pandas as pd

    root = Path(__file__).resolve().parents[1]
    master = root / "data" / "processed" / "color20_dr4_exoplanet_master.csv"
    ledger = root / "reports" / "c020_all_9595_decisions_ledger.csv"
    summary_p = root / "reports" / "c020_phase2_summary.json"
    src_csv = master if master.exists() else ledger
    assert src_csv.exists() and summary_p.exists(), "Missing c020 decisions ledger or summary!"
    df = pd.read_csv(src_csv, dtype={"source_id": str, "gaia_candidate_id": str}, keep_default_na=False, na_values=dm.SAFE_NA_VALUES)
    p2 = json.loads(summary_p.read_text(encoding="utf-8"))
    assert len(df) == 9595
    assert df["source_id"].nunique() == 9581
    assert df["source_id"].str.fullmatch(r"\d{15,19}").all()
    b1 = df[df["final_bucket"] == dm.BUCKET_VALIDATED_EXOPLANET]
    assert len(b1) > 0
    assert (b1["cand_prefix"] == "Gaia-TROI").all(), "Zero ASOI/RVOI allowed in Bucket 1!"
    assert not any(r.get("vsx_provenance") != "NOT_IN_VSX" for r in p2["top_new_validated_troi"])
    tr16 = df[df["blind_class"] == "BLIND_ASOI_RVOI_INCOMPATIBLE_EB_OR_PSF_BLEND"]
    assert not tr16["vsx_type"].fillna("").astype(str).str.contains("ROT|YSO", regex=True).any()
    assert not df["decision_reason"].fillna("").astype(str).str.contains("SAT_DEEP_EB").any()
    assert p2["n_trap19_vari_eb_unique_hosts_allsky"] == 21
    assert p2["n_trap19_troi_rejected"] == 87

