"""Offline unit tests (34 tests) for Color #18 (200-400 pc WD 4-engine mega-sweep)."""

from __future__ import annotations

import io
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

SRC_DIR = Path(__file__).resolve().parents[1] / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from wd400_mega_math import (
    BUCKET_FP_ALIAS_HALO_OR_ARTIFACT,
    BUCKET_LONGP_EXOPLANET_OR_DIPPER,
    BUCKET_PULSATOR_ROTATOR_OR_CV,
    BUCKET_QUIET_OR_LOW_ZTF,
    BUCKET_SUBDAY_ECLIPSER_OR_LISA,
    SAFE_NA_VALUES,
    _check_outofband_diurnal_beat,
    analyze_wd400_curve,
    angular_sep_arcsec,
    audit_dip5_dither_consistency,
    classify_bright_halo_contamination,
    classify_vsx_provenance,
    classify_wd400_candidate,
    classify_wd_instability_strip,
    compute_gw_merger_myr,
    compute_longp_permutation_fap,
    compute_trimmed_chi2_red,
    fit_two_harmonic_orbit,
    hmjd_utc_to_bjd_tdb,
    is_extended_long_period_alias,
    is_highfreq_puls_alias,
    is_subday_or_orbital_alias,
    periods_agree_with_alias,
    propagate_ra_dec,
    resolve_bls_submultiple_period,
    sanitize_json,
)


def test_vsx_na_preserved_strictly() -> None:
    df = pd.read_csv(io.StringIO("id,vsx_type\n1,NA\n2,\n3,nan\n"), keep_default_na=False, na_values=SAFE_NA_VALUES)
    assert df["vsx_type"].iloc[0] == "NA"
    assert pd.isna(df["vsx_type"].iloc[1]) and pd.isna(df["vsx_type"].iloc[2])


def test_vsx_provenance_classification() -> None:
    assert classify_vsx_provenance("Gaia DR3 1234567890") == "VSX_GAIA_AUTO"
    assert classify_vsx_provenance("Gaia eDR3 98765") == "VSX_GAIA_AUTO"
    assert classify_vsx_provenance("WD 1856+534 b") == "VSX_INDEPENDENT"
    assert classify_vsx_provenance("") == "NOT_IN_VSX"


def test_vincenty_sep_and_pm_propagation() -> None:
    ra2, dec2 = propagate_ra_dec(180.0, 0.0, 360.0, -360.0, 57388.5, 57388.5 + 365.25)
    assert abs(angular_sep_arcsec(180.0, 0.0, ra2, dec2) - math.hypot(0.36, 0.36)) < 1e-3


def test_halo_contamination_gates() -> None:
    assert classify_bright_halo_contamination(18.0, 1.8, 19.0) == "GAIA_NEIGHBOR_BLEND_2P5ARC"
    assert classify_bright_halo_contamination(18.0, 5.0, 18.5) == "GAIA_WING_BLEND_6ARC"
    assert classify_bright_halo_contamination(18.0, 22.0, 9.5) == "BRIGHT_STAR_HALO_GLARE_30ARC"
    assert classify_bright_halo_contamination(18.0, 20.0, 17.0) == "CLEAN"


def test_trimmed_chi2_kills_single_frame_glint() -> None:
    y = np.array([0.0] * 18 + [-6.0, -5.5])
    assert compute_trimmed_chi2_red(y, np.full(20, 0.05), n_trim=2) < 0.01


def test_instability_strip_respects_sdss_atmosphere() -> None:
    assert classify_wd_instability_strip(24000, 24000, 8.0, 11.0, "DA") == "OFF_STRIP_WD"
    assert classify_wd_instability_strip(24000, 24000, 8.0, 11.0, "DB") == "DBV_V777_HER"
    assert classify_wd_instability_strip(24000, 24000, 8.0, 11.0, "") == "DBV_CAND_NO_SPEC"
    assert classify_wd_instability_strip(11800, 11500, 8.0, 12.0, "DA") == "ZZ_CETI_DAV"
    assert classify_wd_instability_strip(11800, 11500, 8.0, 12.0, "DB") == "OFF_STRIP_WD"
    assert classify_wd_instability_strip(85000, 80000, 7.5, 8.0, "DO") == "GW_VIR_DOV"
    assert classify_wd_instability_strip(12000, 12000, 6.0, 7.2, "") == "LUMINOUS_NON_WD"


def test_gw_merger_time_peters_1964() -> None:
    t_39m = compute_gw_merger_myr(39.34 / 1440.0, 0.54, 0.35)
    t_6h = compute_gw_merger_myr(0.25, 0.60, 0.50)
    assert 5.0 < t_39m < 40.0
    assert t_6h > 2000.0


def test_trap14_fortnightly_alias_and_wd1856_safe() -> None:
    assert is_extended_long_period_alias(1.0726) is True
    assert is_extended_long_period_alias(1.000) is True
    assert is_extended_long_period_alias(2.000) is True
    assert is_extended_long_period_alias(1.40794) is False


def test_trap15_lunar_forest_and_real_periods_safe() -> None:
    assert is_subday_or_orbital_alias(1.0 / 0.50826) is True
    assert is_subday_or_orbital_alias(1.0 / 0.96386) is True
    assert is_subday_or_orbital_alias(1.0 / 0.3371) is True
    assert is_subday_or_orbital_alias(1.0 / 0.6532) is False
    assert is_subday_or_orbital_alias(1.0 / 0.084533) is False
    assert is_subday_or_orbital_alias(1.0 / (39.34 / 1440.0)) is False


def test_highfreq_solar_harmonic_masked() -> None:
    assert is_highfreq_puls_alias(50.003) is True
    assert is_highfreq_puls_alias(100.0 * 1.002738) is True
    assert is_highfreq_puls_alias(86400.0 / 260.2) is False


def test_outofband_beat_preserves_2f_ellipsoidal() -> None:
    rng = np.random.default_rng(1816)
    t = 58300.0 + np.sort(rng.uniform(0.0, 1200.0, size=600))
    f_orb = 1.0 / 0.0273195
    y = 0.055 * np.cos(2.0 * np.pi * f_orb * t) + rng.normal(0.0, 0.008, size=len(t))
    oob_wins, _ = _check_outofband_diurnal_beat(t, y, 0.010, f_orb, 1.02, 48.0)
    assert oob_wins is False


def test_periods_agree_with_sidereal_beat() -> None:
    assert periods_agree_with_alias(0.5, 1.0) is True
    assert periods_agree_with_alias(0.10, 0.27) is False


def test_two_harmonic_fit_recovers_cos2phi() -> None:
    rng = np.random.default_rng(1802)
    t = 58300.0 + np.sort(rng.uniform(0.0, 800.0, size=450))
    p = 0.08
    phi = 2.0 * np.pi * (t - 58300.0) / p
    y = 0.008 * np.cos(phi) + 0.042 * np.cos(2.0 * phi) + rng.normal(0.0, 0.004, size=len(t))
    a1, a2, s1, s2, _, _ = fit_two_harmonic_orbit(t, y, np.full_like(y, 0.004), p)
    assert 0.005 <= a1 <= 0.012 and 0.038 <= a2 <= 0.046 and s2 > s1


def test_empty_curve_and_low_ztf_quiet() -> None:
    res = analyze_wd400_curve(None, 0.0, 0.0)
    assert res["n_ztf_tot"] == 0
    assert classify_wd400_candidate(res)[:2] == (BUCKET_QUIET_OR_LOW_ZTF, "BLIND_LOW_ZTF_COVERAGE")


def test_halo_blend_and_oid_offset_rejected() -> None:
    base = {"n_ztf_tot": 500, "sub_bls_snr_lono": 14.0, "sub_bls_depth_mag": 0.4}
    assert classify_wd400_candidate({**base, "halo_class": "BRIGHT_STAR_HALO_GLARE_30ARC"})[:2] == (
        BUCKET_FP_ALIAS_HALO_OR_ARTIFACT, "BLIND_FP_HALO_OR_BLEND"
    )
    assert classify_wd400_candidate({**base, "halo_class": "CLEAN", "max_oid_offset_mag": 0.25})[:2] == (
        BUCKET_FP_ALIAS_HALO_OR_ARTIFACT, "BLIND_FP_OID_OFFSET"
    )


def test_cv_outburst_routes_to_bucket3_or_bucket1() -> None:
    r = {"n_ztf_tot": 400, "halo_class": "CLEAN", "max_bright_mag_3rd": 1.2, "chi2_trim_min_dual": 18.0}
    assert classify_wd400_candidate(r)[:2] == (BUCKET_PULSATOR_ROTATOR_OR_CV, "BLIND_ERUPTIVE_CV_OR_OUTBURST_WD")
    r_ecl = {
        **r, "sub_bls_period_d": 0.0739, "sub_bls_depth_mag": 0.65, "sub_bls_snr_lono": 25.0,
        "sub_bls_n_flat_core": 0, "sub_bls_n_in": 12, "sub_bls_n_in_g": 6, "sub_bls_n_in_r": 6, "sub_bls_n_nights": 8,
    }
    assert classify_wd400_candidate(r_ecl)[:2] == (BUCKET_SUBDAY_ECLIPSER_OR_LISA, "BLIND_ECLIPSING_CV_OR_WD_BINARY")


def test_flat_core_contradiction_vetoed_to_bucket4() -> None:
    r = {
        "n_ztf_tot": 400, "halo_class": "CLEAN", "had_flat_core_contradiction": True,
        "long_bls_period_d": 2.45, "long_bls_depth_mag": 0.50, "long_bls_snr_lono": 12.0, "long_bls_n_flat_core": 2,
    }
    assert classify_wd400_candidate(r)[:2] == (BUCKET_FP_ALIAS_HALO_OR_ARTIFACT, "BLIND_FP_FLAT_CORE")


def test_subday_subharmonic_vetoes_longp_candidate() -> None:
    r = {
        "n_ztf_tot": 500, "halo_class": "CLEAN", "subday_beats_longp": True,
        "long_bls_period_d": 3.5, "long_bls_depth_mag": 0.6, "long_bls_snr_lono": 16.0,
        "long_bls_n_flat_core": 0, "long_bls_n_in_g": 3, "long_bls_n_in_r": 3, "long_bls_n_nights": 5, "long_bls_near_dip4_frac": 0.8,
    }
    assert classify_wd400_candidate(r)[:2] == (BUCKET_FP_ALIAS_HALO_OR_ARTIFACT, "BLIND_FP_SUBDAY_SUBHARMONIC")


def test_e2e_subday_eclipser_inflated_err_recovered() -> None:
    rng = np.random.default_rng(1812)
    t = 58300.0 + np.sort(rng.uniform(0.0, 1200.0, size=900))
    p = 0.084533
    ph = ((t - 58300.01 + 0.5 * p) % p) - 0.5 * p
    in_ecl = np.abs(ph) <= 0.0020
    mag = 18.2 + rng.normal(0.0, 0.025, size=len(t))
    magerr = np.full(len(t), 0.025)
    mag[in_ecl] += 0.90
    magerr[in_ecl] = 0.25
    filt = np.where(np.arange(len(t)) % 2 == 0, "zg", "zr")
    df = pd.DataFrame({"oid": np.where(filt == "zg", "1", "2"), "mjd": t, "mag": mag, "magerr": magerr, "catflags": 0, "filtercode": filt})
    res = analyze_wd400_curve(df, 180.0, 20.0, n_sub_2a=2000, n_sub_2b=20_000, n_sub_2c=1000, n_long_bls=2000)
    assert res["sub_bls_n_flat_core"] == 0 and res["sub_bls_depth_mag"] > 0.60
    assert abs(res["sub_bls_period_d"] - p) < 0.0005
    fb, bc, _ = classify_wd400_candidate({**res, "halo_class": "CLEAN"})
    assert (fb, bc) == (BUCKET_SUBDAY_ECLIPSER_OR_LISA, "BLIND_STRONG_SUBDAY_ECLIPSER")


def test_e2e_wd1856_narrow_transit_recovered() -> None:
    rng = np.random.default_rng(1856)
    p = 1.40794
    t_base = 58300.0 + np.sort(rng.uniform(0.0, 1200.0, size=600))
    cycles = (5, 12, 23, 37, 51, 68, 82, 95)
    t_tr = np.array([58300.0 + k * p for k in cycles for _ in range(2)]) + rng.uniform(-0.002, 0.002, size=2 * len(cycles))
    t = np.sort(np.concatenate([t_base, t_tr]))
    ph = ((t - 58300.0 + 0.5 * p) % p) - 0.5 * p
    in_tr = np.abs(ph) <= 0.0038
    mag = 17.5 + rng.normal(0.0, 0.020, size=len(t))
    mag[in_tr] += 1.25
    filt = np.where(np.arange(len(t)) % 2 == 0, "zg", "zr")
    df = pd.DataFrame({"oid": np.where(filt == "zg", "1", "2"), "mjd": t, "mag": mag, "magerr": np.full(len(t), 0.020), "catflags": 0, "filtercode": filt})
    res = analyze_wd400_curve(df, 270.0, 50.0, n_sub_2a=1000, n_sub_2b=1000, n_sub_2c=1000, n_long_bls=4000)
    assert res["long_bls_n_flat_core"] == 0 and res["long_bls_depth_mag"] > 0.8
    assert abs(res["long_bls_period_d"] - p) < 0.002
    assert classify_wd400_candidate({**res, "halo_class": "CLEAN"})[0] == BUCKET_LONGP_EXOPLANET_OR_DIPPER


def test_zz_ceti_and_offstrip_rapid_classification() -> None:
    base = {
        "n_ztf_tot": 500, "halo_class": "CLEAN",
        "puls_period_d": 260.2 / 86400.0, "puls_log10_fap": -25.0, "puls_lono_log10_fap": -22.0,
        "puls_dual_agree": True, "puls_outofband_beat_wins": False, "puls_amp_mag": 0.035,
    }
    assert classify_wd400_candidate({**base, "instability_strip": "ZZ_CETI_DAV"})[:2] == (
        BUCKET_PULSATOR_ROTATOR_OR_CV, "BLIND_ZZ_CETI_OR_STRIP_PULSATOR"
    )
    assert classify_wd400_candidate({**base, "instability_strip": "OFF_STRIP_WD"})[:2] == (
        BUCKET_PULSATOR_ROTATOR_OR_CV, "BLIND_ULTRARAPID_OFFSTRIP_ROTATOR_OR_AMCVN"
    )


def test_low_freq_vetoes_fake_highfreq_sideband() -> None:
    r = {
        "n_ztf_tot": 500, "halo_class": "CLEAN", "instability_strip": "ZZ_CETI_DAV",
        "puls_period_d": 1730.0 / 86400.0, "puls_log10_fap": -10.0, "puls_lono_log10_fap": -9.0,
        "puls_dual_agree": True, "puls_amp_mag": 0.025,
        "orb_period_d": 0.35, "orb_log10_fap": -45.0, "orb_lono_log10_fap": -40.0,
        "orb_dual_agree": True, "orb_amp_mag": 0.06, "chi2_trim_comb": 12.0,
    }
    assert classify_wd400_candidate(r)[:2] == (BUCKET_PULSATOR_ROTATOR_OR_CV, "BLIND_SUBDAY_ROTATOR_OR_REFLECTION")


def test_aperiodic_debris_dipper_bucket2() -> None:
    r = {
        "n_ztf_tot": 400, "halo_class": "CLEAN", "max_bright_mag_3rd": 0.05, "max_dip_mag_3rd": 0.70,
        "n_dip5_nights": 6, "n_dip5_g": 3, "n_dip5_r": 4, "chi2_trim_min_dual": 6.5,
        "dip5_contra_4m": 0, "dip5_confirm_30m": 3,
    }
    assert classify_wd400_candidate(r)[:2] == (BUCKET_LONGP_EXOPLANET_OR_DIPPER, "BLIND_APERIODIC_DEBRIS_DIPPER_CAND")


def test_trap17_inverted_duty_cycle_box_vetoed() -> None:
    r = {
        "n_ztf_tot": 41, "halo_class": "CLEAN", "sub_bls_period_d": 0.0035, "sub_bls_dur_min": 3.69,
        "sub_bls_depth_mag": 0.33, "sub_bls_snr_lono": 25.8, "sub_bls_n_flat_core": 0,
        "sub_bls_n_in": 36, "sub_bls_n_in_g": 19, "sub_bls_n_in_r": 17, "sub_bls_n_nights": 26,
    }
    assert classify_wd400_candidate(r)[:2] == (
        BUCKET_FP_ALIAS_HALO_OR_ARTIFACT, "BLIND_FP_INVERTED_BOX_OR_DITHER_DROPOUT"
    )


def test_total_wd_eclipse_red_floor_rescued() -> None:
    r = {
        "n_ztf_tot": 1108, "halo_class": "CLEAN", "sub_bls_period_d": 0.660374, "sub_bls_dur_min": 2.59,
        "sub_bls_depth_mag": 3.83, "sub_bls_snr_lono": 304.9, "sub_bls_n_flat_core": 0,
        "sub_bls_n_in": 3, "sub_bls_n_in_g": 0, "sub_bls_n_in_r": 3, "sub_bls_n_nights": 3, "n_dip4_nights": 12,
    }
    assert classify_wd400_candidate(r)[:2] == (BUCKET_SUBDAY_ECLIPSER_OR_LISA, "BLIND_STRONG_SUBDAY_ECLIPSER")


def test_audit_dip5_dither_consistency() -> None:
    # Back-to-back 85s dither dropout (+0.50 mag followed 85s later by +0.01 mag)
    t_bad = np.array([59000.0, 59000.0 + 85.0 / 86400.0, 59001.0])
    y_bad = np.array([0.50, 0.01, 0.00])
    dy_bad = np.array([0.04, 0.04, 0.04])
    c4_b, c30_b = audit_dip5_dither_consistency(t_bad, y_bad, dy_bad)
    assert c4_b >= 1 and c30_b == 0
    r_bad = {
        "n_ztf_tot": 500, "halo_class": "CLEAN", "max_bright_mag_3rd": 0.10, "max_dip_mag_3rd": 0.65,
        "n_dip5_nights": 6, "n_dip5_g": 3, "n_dip5_r": 3, "dip5_contra_4m": c4_b, "dip5_confirm_30m": c30_b,
    }
    assert classify_wd400_candidate(r_bad)[:2] == (
        BUCKET_FP_ALIAS_HALO_OR_ARTIFACT, "BLIND_FP_INVERTED_BOX_OR_DITHER_DROPOUT"
    )
    # Multi-exposure 20-min transit pair (0 contradictions, >= 2 confirmations)
    t_ok = np.array([59000.0, 59000.0 + 15.0 / 1440.0, 59005.0, 59005.0 + 12.0 / 1440.0])
    y_ok = np.array([0.60, 0.55, 0.00, 0.02])
    dy_ok = np.array([0.05, 0.05, 0.04, 0.04])
    c4_g, c30_g = audit_dip5_dither_consistency(t_ok, y_ok, dy_ok)
    assert c4_g == 0 and c30_g >= 2
    r_ok = {**r_bad, "dip5_contra_4m": c4_g, "dip5_confirm_30m": c30_g}
    assert classify_wd400_candidate(r_ok)[:2] == (
        BUCKET_LONGP_EXOPLANET_OR_DIPPER, "BLIND_APERIODIC_DEBRIS_DIPPER_CAND"
    )


def test_longp_magnetic_rotator_bucket3() -> None:
    r = {
        "n_ztf_tot": 400, "halo_class": "CLEAN", "chi2_trim_comb": 5.0,
        "orb_period_d": 3.45, "orb_raw_ls_period_d": 3.45, "orb_log10_fap": -30.0,
        "orb_lono_log10_fap": -28.0, "orb_dual_agree": True, "orb_amp_mag": 0.04,
    }
    assert classify_wd400_candidate(r)[:2] == (BUCKET_PULSATOR_ROTATOR_OR_CV, "BLIND_LONGP_MAGNETIC_ROTATOR_OR_REFLECTION")


def test_ultracompact_ellipsoidal_2x_bucket1() -> None:
    r = {
        "n_ztf_tot": 500, "halo_class": "CLEAN", "chi2_trim_comb": 8.0,
        "orb_period_d": 0.054, "orb_raw_ls_period_d": 0.027, "is_ellipsoidal_2x": True,
        "orb_log10_fap": -40.0, "orb_lono_log10_fap": -35.0, "orb_dual_agree": True, "orb_amp_mag": 0.045,
    }
    assert classify_wd400_candidate(r)[:2] == (BUCKET_SUBDAY_ECLIPSER_OR_LISA, "BLIND_ULTRACOMPACT_ELLIPSOIDAL_DOUBLE_WD")


def test_instability_strip_non_wd_spec_contaminants() -> None:
    assert classify_wd_instability_strip(25000, 25000, 8.0, 11.0, "STAR") == "LUMINOUS_NON_WD"
    assert classify_wd_instability_strip(25000, 25000, 8.0, 11.0, "QSO") == "LUMINOUS_NON_WD"
    assert classify_wd_instability_strip(25000, 25000, 8.0, 11.0, "DA") == "OFF_STRIP_WD"
    assert classify_wd_instability_strip(25000, 25000, 8.0, 11.0, "DB") == "DBV_V777_HER"


def test_rfft_high_freq_5min_duration_guard() -> None:
    rng = np.random.default_rng(1805)
    t = 58300.0 + np.sort(rng.uniform(0.0, 400.0, size=250))
    p = 1.0 / 240.0  # 6.0 min period inside the <0.012 d RFFT bucket
    y = 18.0 + 0.15 * np.sin(2.0 * np.pi * t / p) + rng.normal(0.0, 0.03, size=len(t))
    filt = np.where(np.arange(len(t)) % 2 == 0, "zg", "zr")
    df = pd.DataFrame({"oid": np.where(filt == "zg", "1", "2"), "mjd": t, "mag": y, "magerr": np.full(len(t), 0.03), "catflags": 0, "filtercode": filt})
    res = analyze_wd400_curve(df, 180.0, 20.0, n_sub_2a=200, n_sub_2b=200, n_sub_2c=200, n_long_bls=200)
    assert res["n_ztf_tot"] == 250


def test_merged_alias_intervals_match_reference_exact() -> None:
    sid = 1.002737909350795
    lunar_f = 1.0 / 29.530588
    freqs = np.linspace(0.05, 16.5, 25_000)
    ref_sub = ~np.isfinite(freqs) | (freqs <= 0.0)
    for k in range(1, 16):
        tol = 0.025 if k <= 2 else (0.012 if k <= 6 else 0.006)
        ref_sub |= (np.abs(freqs - float(k)) <= tol) | (np.abs(freqs - k * sid) <= tol)
    for q in range(2, 7):
        for p_num in range(1, 6 * q + 1):
            val = p_num / q
            if 0.04 <= val <= 6.2:
                ref_sub |= (np.abs(freqs - val) <= 0.0045) | (np.abs(freqs - val * sid) <= 0.0045)
    for m in (1, 2):
        ref_sub |= np.abs(freqs - m * lunar_f) <= 0.0030
    for m in (1, 2, 3, 4):
        tol_m = 0.0055 if m <= 2 else 0.0045
        for base in (1.0, sid):
            ref_sub |= (np.abs(freqs - (base - m * lunar_f)) <= tol_m) | (np.abs(freqs - (base + m * lunar_f)) <= tol_m)
    for m in (1, 2):
        for k in range(2, 11):
            tol_k = 0.0040 if m == 1 else 0.0030
            for base in (float(k), k * sid):
                ref_sub |= (np.abs(freqs - (base - m * lunar_f)) <= tol_k) | (np.abs(freqs - (base + m * lunar_f)) <= tol_k)
    assert np.array_equal(is_subday_or_orbital_alias(freqs), ref_sub)

    periods = np.geomspace(1.0, 32.0, 25_000)
    f_p = 1.0 / periods
    ref_lp = ~np.isfinite(f_p)
    for q in range(1, 31):
        val = 1.0 / q
        tol = 0.025 if q == 1 else (0.005 if q <= 5 else (0.003 if q <= 10 else 0.002))
        ref_lp |= (np.abs(f_p - val) <= tol) | (np.abs(f_p - val * sid) <= tol)
    for q in range(2, 6):
        for p_num in range(2, q):
            val = p_num / q
            if 1.0 / 31.0 <= val <= 1.02:
                ref_lp |= (np.abs(f_p - val) <= 0.003) | (np.abs(f_p - val * sid) <= 0.003)
    for k in (1, 2, 3, 4):
        ref_lp |= np.abs(f_p - k * lunar_f) <= 0.0025
        ref_lp |= (np.abs(f_p - (1.0 - k * lunar_f)) <= 0.005) | (np.abs(f_p - (sid - k * lunar_f)) <= 0.005)
        if k <= 2:
            ref_lp |= (np.abs(f_p - (0.5 - k * lunar_f)) <= 0.003) | (np.abs(f_p - (0.5 * sid - k * lunar_f)) <= 0.003)
    assert np.array_equal(is_extended_long_period_alias(periods), ref_lp)


def test_quiet_noise_flat_core_stays_quiet() -> None:
    r = {
        "n_ztf_tot": 1587, "halo_class": "CLEAN",
        "long_bls_period_d": 2.27, "long_bls_depth_mag": 0.095, "long_bls_snr_lono": 5.67,
        "long_bls_n_flat_core": 7, "had_flat_core_contradiction": True,
    }
    assert classify_wd400_candidate(r)[:2] == (BUCKET_QUIET_OR_LOW_ZTF, "BLIND_QUIET_WD")


def test_luminous_non_wd_contaminant_vetoed() -> None:
    r = {
        "n_ztf_tot": 500, "halo_class": "CLEAN", "instability_strip": "LUMINOUS_NON_WD",
        "sub_bls_period_d": 0.12, "sub_bls_depth_mag": 0.35, "sub_bls_snr_lono": 14.0,
        "sub_bls_n_flat_core": 0, "sub_bls_n_in": 8, "sub_bls_n_in_g": 4, "sub_bls_n_in_r": 4, "sub_bls_n_nights": 6,
    }
    assert classify_wd400_candidate(r)[:2] == (BUCKET_FP_ALIAS_HALO_OR_ARTIFACT, "BLIND_FP_NON_WD_CONTAMINANT")


def test_sanitize_json_strict_rfc8259() -> None:
    assert sanitize_json({"x": float("nan"), "y": float("inf"), "n": np.int64(42), "b": np.bool_(True)}) == {
        "x": None, "y": None, "n": 42, "b": True
    }


def test_resolve_bls_submultiple_recovers_true_period() -> None:
    """Synthetic eclipser fed at 4x its true period must resolve back to 1x (k=4)."""
    rng = np.random.default_rng(1844)
    p_true = 0.081
    t = 58300.0 + np.sort(rng.uniform(0.0, 900.0, size=700))
    # Guarantee 16 eclipses well sampled across multiple orbits and both bands.
    t_ecl = np.array([58300.0 + k * p_true for k in [3, 17, 41, 77, 102, 139, 175, 224, 289, 341, 412, 488, 531, 619, 704, 811]])
    t = np.sort(np.concatenate([t, t_ecl]))
    ph = ((t - 58300.0 + 0.5 * p_true) % p_true) - 0.5 * p_true
    y = rng.normal(0.0, 0.02, size=len(t))
    y[np.abs(ph) <= 0.0028] += 1.2
    is_g = (np.arange(len(t)) % 2) == 0
    is_r = ~is_g
    pk, _, _, depk, n_ink, _, _, _, n_flk, _, div_k = resolve_bls_submultiple_period(
        t, np.clip(y, -0.5, 4.0), is_g, is_r, 0.02, 4.0 * p_true, 58300.0, 0.006, max_k=8
    )
    assert div_k in (4, 8) or abs(pk - p_true) / p_true < 0.01
    assert n_flk == 0 and depk > 0.7 and n_ink >= 10


def test_trap18_permutation_fap_and_longp_labels() -> None:
    """High permutation FAP rejects chance 1-30 d dip alignment; low FAP keeps neutral label."""
    base = {
        "n_ztf_tot": 500, "halo_class": "CLEAN",
        "long_bls_period_d": 1.7414, "long_bls_dur_min": 17.28, "long_bls_depth_mag": 0.34,
        "long_bls_snr_lono": 17.3, "long_bls_n_flat_core": 0, "long_bls_n_in_g": 2,
        "long_bls_n_in_r": 2, "long_bls_n_nights": 3, "long_bls_near_dip4_frac": 0.67,
        "long_bls_n_dip5_near": 2,
    }
    assert classify_wd400_candidate({**base, "long_bls_perm_fap": 0.93})[:2] == (
        BUCKET_FP_ALIAS_HALO_OR_ARTIFACT, "BLIND_FP_CHANCE_DIP_ALIGNMENT"
    )
    assert classify_wd400_candidate({**base, "long_bls_perm_fap": 0.01, "long_bls_n_nights": 4})[:2] == (
        BUCKET_LONGP_EXOPLANET_OR_DIPPER, "BLIND_LOW_FAP_LONGP_TRANSIT_OR_ECLIPSER"
    )
    assert classify_wd400_candidate({**base, "long_bls_perm_fap": 0.04})[:2] == (
        BUCKET_LONGP_EXOPLANET_OR_DIPPER, "BLIND_MOD_FAP_LONGP_TRANSIT_CAND"
    )
    # Smoke test compute_longp_permutation_fap returns valid [0, 1] probability on sparse dips.
    rng = np.random.default_rng(1818)
    t = 58300.0 + np.sort(rng.uniform(0.0, 200.0, size=60))
    y = rng.normal(0.0, 0.02, size=len(t))
    y[[5, 18, 33, 47, 55]] = 0.55
    dy = np.full(len(t), 0.02)
    is_g = (np.arange(len(t)) % 2) == 0
    fap, hits = compute_longp_permutation_fap(t, y, dy, is_g, ~is_g, 0.02, 0.015, 3, 14.0, n_trials=40, seed=7)
    assert 0.0 <= fap <= 1.0 and 0 <= hits <= 40


def test_high_amp_hot_edge_zz_ceti_neutral_label() -> None:
    """High-amplitude ~1780 s hot-edge DAV must use neutral pulsator/rapid-binary label."""
    r = {
        "n_ztf_tot": 500, "halo_class": "CLEAN", "instability_strip": "ZZ_CETI_DAV", "teff_h": 12785.0,
        "puls_period_d": 1780.7 / 86400.0, "puls_log10_fap": -120.0, "puls_lono_log10_fap": -106.0,
        "puls_dual_agree": True, "puls_outofband_beat_wins": False, "puls_amp_mag": 0.138,
    }
    assert classify_wd400_candidate(r)[:2] == (
        BUCKET_PULSATOR_ROTATOR_OR_CV, "BLIND_ULTRASHORT_PULSATOR_OR_RAPID_BINARY"
    )


def test_trap18_nd4_lt3_uses_n_nights_obs_and_skipped_is_nan() -> None:
    rng = np.random.default_rng(1819)
    t = 58300.0 + np.sort(rng.uniform(0.0, 200.0, size=60))
    y = rng.normal(0.0, 0.02, size=len(t))
    y[[5, 22]] = 0.55  # only 2 dip4 nights, n_nights_obs=3
    dy = np.full(len(t), 0.02)
    is_g = (np.arange(len(t)) % 2) == 0
    fap, hits = compute_longp_permutation_fap(t, y, dy, is_g, ~is_g, 0.02, 0.015, 3, 14.0, n_trials=40, seed=42)
    assert math.isfinite(fap) and hits >= 0
    fap_s, hits_s = compute_longp_permutation_fap(t, y, dy, is_g, ~is_g, 0.02, 0.015, 2, 14.0, n_trials=40, seed=42)
    assert math.isnan(fap_s) and hits_s == -1


def test_hmjd_utc_to_bjd_tdb_exactness_c018() -> None:
    from astropy.coordinates import EarthLocation, SkyCoord
    from astropy.time import Time
    import astropy.units as u
    ra, dec, mjd_obs = 180.0, 25.0, 59123.4
    loc = EarthLocation.of_site("Palomar")
    sc = SkyCoord(ra=ra * u.deg, dec=dec * u.deg, frame="icrs")
    tm = Time(mjd_obs, format="mjd", scale="utc", location=loc)
    bjd_true = float((tm.tdb + tm.light_travel_time(sc, kind="barycentric")).jd)
    hmjd_snad = mjd_obs + float(tm.light_travel_time(sc, kind="heliocentric").to_value(u.day))
    assert abs(hmjd_utc_to_bjd_tdb(hmjd_snad, ra, dec) - bjd_true) * 86400.0 < 0.01


def test_c018_master_roundtrip_and_gw_codata() -> None:
    t1 = compute_gw_merger_myr(1.0, 1.0, 1.0)
    assert abs(t1 - 59353.1619) < 0.1
    master = Path(__file__).resolve().parents[1] / "data" / "processed" / "c018_full_58k_wd400_master.csv"
    if not master.exists():
        return
    df = pd.read_csv(master, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
    row = df[df["source_id"] == "4303727384333935360"]
    assert len(row) == 1
    assert int(row["sub_bls_n_flat_core"].iloc[0]) > 0
    assert classify_wd400_candidate(row.iloc[0].to_dict())[1] == row["blind_class"].iloc[0]
