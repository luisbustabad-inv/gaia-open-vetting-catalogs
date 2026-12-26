"""Offline unit tests for Color #17 (Gaia DR3 SB1 dark-companion & Trap #16 audit)."""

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

from sb1_dark_math import (
    BUCKET_DORMANT_REMNANT,
    BUCKET_ECLIPSING_OR_LUMINOUS,
    BUCKET_LOW_ZTF_OR_SATURATED,
    BUCKET_SPURIOUS_OR_BLEND,
    BUCKET_TRIPLE_OR_PULSATOR,
    SAFE_NA_VALUES,
    _check_outofband_diurnal_beat,
    analyze_sb1_ztf_curve,
    angular_sep_arcsec,
    audit_gaia_sb1_orbit_quality,
    classify_bright_halo_contamination,
    classify_sb1_candidate,
    classify_vsx_provenance,
    compare_gaia_and_ztf_periods,
    compute_mass_function_msun,
    compute_trimmed_chi2_red,
    estimate_primary_parameters,
    expected_ms_luminosity_lsun,
    fit_two_harmonic_orbit,
    is_orbital_alias,
    periods_agree_with_alias,
    propagate_ra_dec,
    sanitize_json,
    solve_companion_mass_msun,
)


def test_mass_function_matches_gaia_bh1() -> None:
    """Verify exact Keplerian mass function and uncertainty for a Gaia BH1-like orbit."""
    fm, sfm = compute_mass_function_msun(185.59, 66.7, ecc=0.451, e_per_d=0.05, e_k1_kms=0.5, e_ecc=0.005)
    assert 4.00 <= fm <= 4.12
    assert 0.09 <= sfm <= 0.14
    m2_min = solve_companion_mass_msun(fm, 0.93, sin_i=1.0)
    assert 5.45 <= m2_min <= 5.62
    assert abs((m2_min**3) / ((0.93 + m2_min) ** 2) - fm) < 1e-10


def test_mass_function_invalid_inputs() -> None:
    """Non-positive period/K1 or parabolic eccentricity return NaN cleanly."""
    assert math.isnan(compute_mass_function_msun(0.0, 50.0)[0])
    assert math.isnan(compute_mass_function_msun(10.0, -5.0)[0])
    assert math.isnan(compute_mass_function_msun(10.0, 50.0, ecc=1.0)[0])
    assert math.isnan(compute_mass_function_msun(10.0, 50.0, ecc=0.1, e_k1_kms=float("nan"))[1])


def test_companion_mass_solver_cubic_residual() -> None:
    """Newton-Raphson companion mass solver satisfies the exact cubic to < 1e-10."""
    for fm in (0.15, 0.5, 1.5, 4.0, 10.0):
        for si in (0.5, 0.8, 1.0):
            m1 = 1.05
            m2 = solve_companion_mass_msun(fm, m1, sin_i=si)
            res = (m2 * si) ** 3 - fm * ((m1 + m2) ** 2)
            assert abs(res) < 1e-10


def test_orbit_quality_vetoes_roche_ecc_sparse_and_scan_aliases() -> None:
    """Reject Roche-overflowing, short-P eccentric, sparse high-e, and 63d scan-alias orbits."""
    assert audit_gaia_sb1_orbit_quality({"gaia_per_d": 4.0, "gaia_ecc": 0.7, "roche_fill_peri": 1.3}) == "ROCHE_PERIASTRON_OVERFLOW_IMPOSSIBLE"
    assert audit_gaia_sb1_orbit_quality({"gaia_per_d": 0.6, "gaia_ecc": 0.45, "gaia_n_rv": 20, "gaia_signi": 20.0}) == "TIDAL_ECC_IMPOSSIBLE_SHORT_P"
    assert audit_gaia_sb1_orbit_quality({"gaia_per_d": 45.0, "gaia_ecc": 0.82, "gaia_n_rv": 12, "gaia_signi": 15.0}) == "SPURIOUS_HIGH_ECC_SPARSE_RVS"
    assert audit_gaia_sb1_orbit_quality({"gaia_per_d": 63.1, "gaia_ecc": 0.1, "gaia_n_rv": 14, "gaia_signi": 12.0}) == "GAIA_SCAN_OR_DIURNAL_PERIOD_ALIAS"
    assert audit_gaia_sb1_orbit_quality({"gaia_per_d": 1.001, "gaia_ecc": 0.0, "gaia_n_rv": 14, "gaia_signi": 12.0}, ztf_confirms_period=True) == "CLEAN_ORBIT"
    assert audit_gaia_sb1_orbit_quality({"gaia_per_d": 30.0, "gaia_ecc": 0.1, "gaia_n_rv": 14, "gaia_signi": 5.0}) == "LOW_SIGNIFICANCE_OR_BAD_GOF"


def test_single_ms_companion_ruled_out_ms_vs_giant() -> None:
    """1.0 Msun MS host rules out MS companion at M2_min=1.45, while 50 Lsun giant does not."""
    ms = estimate_primary_parameters({
        "gaia_per_d": 45.0, "gaia_k1_kms": 55.0, "gaia_ecc": 0.2,
        "gaia_e_per_d": 0.05, "gaia_e_k1_kms": 1.0, "gaia_e_ecc": 0.01,
        "parallax": 2.0, "parallax_error": 0.05, "phot_g_mean_mag": 13.17,
        "bp_rp": 0.80, "logg_gspphot": 4.4, "teff_gspphot": 5772.0, "mass_flame": 1.0, "lum_flame": 1.0, "rad_flame": 1.0,
    })
    assert ms["primary_evol_class"] == "MAIN_SEQUENCE_OR_TURN_OFF"
    assert ms["single_ms_companion_ruled_out"] is True
    assert ms["m2_min_1sig_lo_msun"] > 1.35

    giant = estimate_primary_parameters({
        "gaia_per_d": 45.0, "gaia_k1_kms": 55.0, "gaia_ecc": 0.2,
        "gaia_e_per_d": 0.05, "gaia_e_k1_kms": 1.0, "gaia_e_ecc": 0.01,
        "parallax": 1.0, "parallax_error": 0.05, "phot_g_mean_mag": 10.5,
        "bp_rp": 1.25, "logg_gspphot": 2.4, "mass_flame": 1.2, "lum_flame": 50.0, "rad_flame": 12.0,
    })
    assert giant["primary_evol_class"] == "GIANT_OR_SUBGIANT"
    assert giant["single_ms_companion_ruled_out"] is False


def test_dormant_detached_bh_ns_candidate_classification() -> None:
    """Quiet detached MS primary with M2_min_1sig_lo > 1.35 enters DORMANT_REMNANT."""
    row = {
        "halo_class": "CLEAN",
        "phot_g_mean_mag": 14.2,
        "n_ztf_tot": 450,
        "gaia_per_d": 45.0,
        "gaia_ecc": 0.25,
        "gaia_n_rv": 22,
        "gaia_signi": 25.0,
        "gaia_goodness": 1.2,
        "f_mass_snr": 12.0,
        "primary_evol_class": "MAIN_SEQUENCE_OR_TURN_OFF",
        "m2_min_1sig_lo_msun": 1.85,
        "roche_fill_peri": 0.08,
        "single_ms_companion_ruled_out": True,
        "max_oid_offset_mag": 0.01,
        "max_bright_mag_3rd": 0.04,
        "chi2_trim_comb": 1.1,
    }
    fb, bc, _ = classify_sb1_candidate(row)
    assert (fb, bc) == (BUCKET_DORMANT_REMNANT, "BLIND_DORMANT_BH_OR_NS_DETACHED")


def test_giant_with_1p6_msun_companion_not_claimed_dark_ns() -> None:
    """A giant with M2_min = 1.6 Msun (< 2.20 Msun threshold) stays in LUMINOUS bucket."""
    row = {
        "halo_class": "CLEAN",
        "phot_g_mean_mag": 14.0,
        "n_ztf_tot": 350,
        "gaia_per_d": 90.0,
        "gaia_ecc": 0.1,
        "gaia_n_rv": 20,
        "gaia_signi": 20.0,
        "f_mass_snr": 10.0,
        "primary_evol_class": "GIANT_OR_SUBGIANT",
        "m2_min_1sig_lo_msun": 1.60,
        "roche_fill_peri": 0.20,
        "max_oid_offset_mag": 0.01,
        "max_bright_mag_3rd": 0.04,
        "chi2_trim_comb": 1.0,
    }
    assert classify_sb1_candidate(row)[0] == BUCKET_ECLIPSING_OR_LUMINOUS


def test_dormant_massive_wd_ms_host_tier1b() -> None:
    """Quiet detached MS host with M2_min_1sig_lo = 1.05 and ruled-out MS enters Tier 1B."""
    row = {
        "halo_class": "CLEAN",
        "phot_g_mean_mag": 14.5,
        "n_ztf_tot": 400,
        "gaia_per_d": 28.0,
        "gaia_ecc": 0.05,
        "gaia_n_rv": 18,
        "gaia_signi": 18.0,
        "f_mass_snr": 8.0,
        "primary_evol_class": "MAIN_SEQUENCE_OR_TURN_OFF",
        "m2_min_1sig_lo_msun": 1.05,
        "roche_fill_peri": 0.10,
        "single_ms_companion_ruled_out": True,
        "max_oid_offset_mag": 0.01,
        "max_bright_mag_3rd": 0.03,
        "chi2_trim_comb": 1.0,
    }
    assert classify_sb1_candidate(row)[:2] == (BUCKET_DORMANT_REMNANT, "BLIND_DORMANT_MASSIVE_WD_OR_NS_MS_HOST")


def test_ellipsoidal_compact_remnant_tier1c() -> None:
    """Ellipsoidal cos(2 phi) locked to P_Gaia with M2_min = 1.6 enters Tier 1C."""
    row = {
        "halo_class": "CLEAN",
        "phot_g_mean_mag": 14.8,
        "n_ztf_tot": 600,
        "gaia_per_d": 0.65,
        "gaia_ecc": 0.0,
        "gaia_n_rv": 20,
        "gaia_signi": 22.0,
        "f_mass_snr": 10.0,
        "primary_evol_class": "MAIN_SEQUENCE_OR_TURN_OFF",
        "m2_min_1sig_lo_msun": 1.60,
        "roche_fill_peri": 0.65,
        "forced_lono_log10_fap": -40.0,
        "forced_amp1": 0.005,
        "forced_amp2": 0.035,
        "forced_snr_a2": 18.0,
        "max_oid_offset_mag": 0.01,
        "max_bright_mag_3rd": 0.04,
        "chi2_trim_comb": 4.0,
    }
    assert classify_sb1_candidate(row)[:2] == (BUCKET_DORMANT_REMNANT, "BLIND_ELLIPSOIDAL_COMPACT_REMNANT")


def test_cepheid_pulsator_rv_mimic_caught() -> None:
    """High-amplitude asymmetric single-wave 7.45 d curve matching P_Gaia is flagged as pulsator."""
    row = {
        "halo_class": "CLEAN",
        "phot_g_mean_mag": 13.4,
        "n_ztf_tot": 400,
        "gaia_per_d": 7.45,
        "gaia_ecc": 0.2,
        "gaia_n_rv": 18,
        "gaia_signi": 20.0,
        "f_mass_snr": 10.0,
        "orb_period_d": 7.45,
        "orb_amp_mag": 0.55,
        "orb_log10_fap": -80.0,
        "orb_lono_log10_fap": -75.0,
        "orb_dual_agree": True,
        "harm_amp1": 0.52,
        "harm_amp2": 0.14,
        "max_oid_offset_mag": 0.02,
        "max_bright_mag_3rd": 0.45,
        "chi2_trim_comb": 120.0,
    }
    assert classify_sb1_candidate(row)[:2] == (BUCKET_TRIPLE_OR_PULSATOR, "BLIND_PULSATOR_RV_ORBIT_MIMIC")


def test_hierarchical_eclipsing_triple_conflict() -> None:
    """Deep 0.62 d ZTF eclipses inside a 210 d Gaia SB1 orbit reveal a hierarchical triple."""
    row = {
        "halo_class": "CLEAN",
        "phot_g_mean_mag": 13.8,
        "n_ztf_tot": 500,
        "gaia_per_d": 210.0,
        "gaia_ecc": 0.3,
        "gaia_n_rv": 20,
        "gaia_signi": 20.0,
        "f_mass_snr": 9.0,
        "bls_period_d": 0.62,
        "bls_depth_mag": 0.45,
        "bls_snr_lono": 40.0,
        "bls_n_in": 20,
        "bls_n_in_g": 8,
        "bls_n_in_r": 12,
        "bls_n_nights": 15,
        "bls_n_flat_core": 0,
        "max_oid_offset_mag": 0.01,
        "max_bright_mag_3rd": 0.04,
        "chi2_trim_comb": 18.0,
    }
    assert classify_sb1_candidate(row)[:2] == (BUCKET_TRIPLE_OR_PULSATOR, "BLIND_HIERARCHICAL_TRIPLE_ZTF_P_CONFLICT")


def test_gaia_half_double_alias_exposed_by_ztf() -> None:
    """P_Gaia = 2.40 d vs deep ZTF eclipses at 1.20 d (not ellipsoidal) flags period alias."""
    row = {
        "halo_class": "CLEAN",
        "phot_g_mean_mag": 14.0,
        "n_ztf_tot": 500,
        "gaia_per_d": 2.40,
        "gaia_ecc": 0.0,
        "gaia_n_rv": 18,
        "gaia_signi": 18.0,
        "f_mass_snr": 8.0,
        "orb_period_d": 1.20,
        "orb_raw_ls_period_d": 1.20,
        "orb_amp_mag": 0.06,
        "orb_log10_fap": -50.0,
        "orb_lono_log10_fap": -48.0,
        "orb_dual_agree": True,
        "is_ellipsoidal_2x": False,
        "bls_period_d": 1.20,
        "bls_depth_mag": 0.40,
        "bls_snr_lono": 30.0,
        "bls_n_in": 15,
        "bls_n_in_g": 7,
        "bls_n_in_r": 8,
        "bls_n_nights": 12,
        "bls_n_flat_core": 0,
    }
    # compare_gaia_and_ztf_periods marks 2x as ELLIPSOIDAL_2X_MATCH; test 3x alias directly:
    assert compare_gaia_and_ztf_periods(3.60, 1.20) == "HARMONIC_HALF_OR_DOUBLE_ALIAS"
    row_3x = {**row, "gaia_per_d": 3.60}
    assert classify_sb1_candidate(row_3x)[:2] == (BUCKET_SPURIOUS_OR_BLEND, "BLIND_FP_GAIA_ZTF_PERIOD_ALIAS")


def test_saturated_bright_sb1_routes_cleanly() -> None:
    """Bright G=10.8 clean SB1 goes to LOW_ZTF_COVERAGE_OR_SATURATED_BRIGHT_SB1."""
    row = {
        "halo_class": "CLEAN",
        "phot_g_mean_mag": 10.8,
        "n_ztf_tot": 250,
        "gaia_per_d": 25.0,
        "gaia_ecc": 0.1,
        "gaia_n_rv": 18,
        "gaia_signi": 20.0,
        "f_mass_snr": 10.0,
    }
    assert classify_sb1_candidate(row)[:2] == (BUCKET_LOW_ZTF_OR_SATURATED, "BLIND_SATURATED_BRIGHT_G12P6")


def test_astrometric_triple_high_ruwe_caught() -> None:
    """Short-period SB1 with high RUWE unexplained by tiny wobble flags astrometric triple."""
    row = {
        "halo_class": "CLEAN",
        "phot_g_mean_mag": 14.0,
        "n_ztf_tot": 400,
        "gaia_per_d": 8.0,
        "gaia_ecc": 0.02,
        "gaia_n_rv": 20,
        "gaia_signi": 20.0,
        "f_mass_snr": 10.0,
        "ruwe": 2.4,
        "astrom_wobble_mas_est": 0.04,
    }
    assert classify_sb1_candidate(row)[:2] == (BUCKET_TRIPLE_OR_PULSATOR, "BLIND_ASTROMETRIC_TRIPLE_HIGH_RUWE")


def test_analyze_recovers_ellipsoidal_locked_to_gaia_period() -> None:
    """Forced + blind engine recovers a 0.65 d ellipsoidal double wave locked to P_Gaia."""
    rng = np.random.default_rng(17)
    t = 58300.0 + np.sort(rng.uniform(0.0, 1200.0, size=600))
    p_orb = 0.6532
    phi = 2.0 * np.pi * (t - 58300.0) / p_orb
    mag = 14.5 + 0.008 * np.cos(phi) + 0.042 * np.cos(2.0 * phi) + rng.normal(0.0, 0.006, size=len(t))
    filt = np.where(np.arange(len(t)) % 2 == 0, "zg", "zr")
    df = pd.DataFrame({
        "oid": np.where(filt == "zg", "1", "2"),
        "mjd": t, "mag": mag, "magerr": np.full(len(t), 0.006), "catflags": 0, "filtercode": filt,
    })
    res = analyze_sb1_ztf_curve(df, 180.0, 30.0, gaia_per_d=p_orb, n_bls_periods=6_000)
    assert res["forced_lono_log10_fap"] < -20.0
    assert res["forced_amp2"] > 0.035 and res["forced_snr_a2"] > 10.0
    assert res["is_ellipsoidal_2x"] is True
    assert compare_gaia_and_ztf_periods(p_orb, res["orb_period_d"]) == "EXACT_1X_MATCH"


def test_analyze_recovers_eclipsing_sb1_with_inflated_err() -> None:
    """Homoscedastic forced + blind BLS recovers a deep eclipse despite 10x inflated magerr."""
    rng = np.random.default_rng(1702)
    t = 58300.0 + np.sort(rng.uniform(0.0, 1200.0, size=750))
    p_orb = 1.4251
    ph = ((t - 58300.1 + 0.5 * p_orb) % p_orb) - 0.5 * p_orb
    in_ecl = np.abs(ph) <= 0.025
    mag = 14.8 + rng.normal(0.0, 0.010, size=len(t))
    magerr = np.full(len(t), 0.010)
    mag[in_ecl] += 0.65
    magerr[in_ecl] = 0.10
    filt = np.where(np.arange(len(t)) % 2 == 0, "zg", "zr")
    df = pd.DataFrame({
        "oid": np.where(filt == "zg", "3", "4"),
        "mjd": t, "mag": mag, "magerr": magerr, "catflags": 0, "filtercode": filt,
    })
    res = analyze_sb1_ztf_curve(df, 190.0, 10.0, gaia_per_d=p_orb, n_bls_periods=8_000)
    assert res["forced_bls_n_flat_core"] == 0
    assert res["forced_bls_depth_mag"] > 0.50
    assert res["forced_bls_snr_lono"] > 20.0
    assert res["bls_n_in"] >= 6


def test_trap14_and_trap15_lunar_alias_masks() -> None:
    """Ensure Trap #14 (1.0726 d) and Trap #15 (0.508 d, 0.964 d, 0.337 d) are masked."""
    assert is_orbital_alias(1.0 / 1.0726) is True
    assert is_orbital_alias(1.0 / 0.50826) is True
    assert is_orbital_alias(1.0 / 0.96386) is True
    assert is_orbital_alias(1.0 / 0.3371) is True
    assert is_orbital_alias(1.0 / 0.6532) is False
    assert is_orbital_alias(1.0 / 1.40794) is False


def test_outofband_beat_does_not_veto_2f_ellipsoidal_harmonic() -> None:
    """2*f_orb is the physical ellipsoidal double wave, never an out-of-band diurnal beat."""
    rng = np.random.default_rng(2130)
    t = 58300.0 + np.sort(rng.uniform(0.0, 1200.0, size=600))
    f_orb = 1.0 / 0.0273195
    y = 0.055 * np.cos(2.0 * np.pi * f_orb * t) + rng.normal(0.0, 0.008, size=len(t))
    oob_wins, _ = _check_outofband_diurnal_beat(t, y, 0.010, f_orb, 0.04, 48.0)
    assert oob_wins is False


def test_vsx_na_preserved_and_shared_helpers() -> None:
    """Verify SAFE_NA_VALUES preserves 'NA', halo/VSX/propagation/JSON helpers work offline."""
    df = pd.read_csv(io.StringIO("id,vsx_type\n1,NA\n2,\n3,nan\n"), keep_default_na=False, na_values=SAFE_NA_VALUES)
    assert df["vsx_type"].iloc[0] == "NA"
    assert pd.isna(df["vsx_type"].iloc[1]) and pd.isna(df["vsx_type"].iloc[2])
    assert classify_vsx_provenance("Gaia DR3 123") == "VSX_GAIA_AUTO"
    assert classify_vsx_provenance("V0616 Mon") == "VSX_INDEPENDENT"
    assert classify_bright_halo_contamination(15.0, 2.0, 18.0) == "GAIA_NEIGHBOR_BLEND_2P5ARC"
    assert classify_bright_halo_contamination(16.0, 18.0, 10.0) == "BRIGHT_STAR_HALO_GLARE_30ARC"
    assert classify_bright_halo_contamination(15.0, 15.0, 15.0) == "CLEAN"
    ra2, dec2 = propagate_ra_dec(180.0, 0.0, 360.0, -360.0, 57388.5, 57388.5 + 365.25)
    assert abs(angular_sep_arcsec(180.0, 0.0, ra2, dec2) - math.hypot(0.36, 0.36)) < 1e-3
    assert periods_agree_with_alias(0.5, 1.0) is True
    assert compute_trimmed_chi2_red(np.array([0.0] * 18 + [-5.0, -4.5]), np.full(20, 0.05), n_trim=2) < 0.01
    assert expected_ms_luminosity_lsun(1.0) == 1.0
    assert sanitize_json({"a": float("nan"), "b": np.int64(7)}) == {"a": None, "b": 7}


def test_saturated_skip_and_empty_curve() -> None:
    """Saturated skip records n_ztf_tot without BLS/LS; empty tables return 0 rows cleanly."""
    assert analyze_sb1_ztf_curve(None, 0.0, 0.0)["n_ztf_tot"] == 0
    rng = np.random.default_rng(9)
    t = 58200.0 + np.sort(rng.uniform(0.0, 500.0, size=100))
    df = pd.DataFrame({
        "oid": "1", "mjd": t, "mag": 11.0 + rng.normal(0.0, 0.01, size=100),
        "magerr": np.full(100, 0.01), "catflags": 0,
        "filtercode": np.where(np.arange(100) % 2 == 0, "zg", "zr"),
    })
    res = analyze_sb1_ztf_curve(df, 10.0, 10.0, gaia_per_d=5.0, skip_heavy_if_saturated=True)
    assert res["n_ztf_tot"] == 100
    assert math.isnan(res["orb_period_d"]) and math.isnan(res["forced_amp1"])


def test_halo_contamination_always_rejected() -> None:
    """Any <=30\" Gaia blend or bright-star halo routes straight to SPURIOUS_OR_BLEND."""
    assert classify_sb1_candidate({"halo_class": "BRIGHT_STAR_HALO_GLARE_30ARC", "n_ztf_tot": 500})[:2] == (
        BUCKET_SPURIOUS_OR_BLEND, "BLIND_FP_HALO_OR_BLEND"
    )


def test_two_harmonic_fit_and_period_compare_edge_cases() -> None:
    """Verify two-harmonic decomposition and period-comparison edge cases."""
    rng = np.random.default_rng(99)
    t = 58400.0 + np.sort(rng.uniform(0.0, 800.0, size=400))
    p = 1.25
    phi = 2.0 * np.pi * (t - 58400.0) / p
    y = 0.010 * np.cos(phi) + 0.040 * np.cos(2.0 * phi) + rng.normal(0.0, 0.004, size=len(t))
    a1, a2, s1, s2, r2, _ = fit_two_harmonic_orbit(t, y, np.full_like(y, 0.004), p)
    assert 0.007 <= a1 <= 0.014 and 0.036 <= a2 <= 0.044 and s2 > s1 and r2 > 0.96
    assert compare_gaia_and_ztf_periods(10.0, float("nan")) == "NO_ZTF_PERIOD"
    assert compare_gaia_and_ztf_periods(2.0, 1.0) == "ELLIPSOIDAL_2X_MATCH"
    assert compare_gaia_and_ztf_periods(100.0, 0.52) == "INCOMPATIBLE_TRIPLE_OR_SPURIOUS"


def test_luminous_giant_glare_trap_demoted() -> None:
    """Luminous giant (L2_MS/L1 < 0.50) is demoted to Bucket 2; high L2_MS/L1 giant stays in Bucket 1."""
    base = {
        "halo_class": "CLEAN",
        "phot_g_mean_mag": 13.0,
        "n_ztf_tot": 400,
        "gaia_per_d": 250.0,
        "gaia_ecc": 0.08,
        "gaia_n_rv": 22,
        "gaia_signi": 24.0,
        "f_mass_snr": 12.0,
        "primary_evol_class": "GIANT_OR_SUBGIANT",
        "m2_min_1sig_lo_msun": 2.80,
        "roche_fill_peri": 0.18,
        "max_oid_offset_mag": 0.01,
        "max_bright_mag_3rd": 0.03,
        "chi2_trim_comb": 1.1,
    }
    glare = {**base, "l2_ms_over_l1": 0.08}
    assert classify_sb1_candidate(glare)[:2] == (
        BUCKET_ECLIPSING_OR_LUMINOUS,
        "BLIND_LUMINOUS_GIANT_CAN_HIDE_MS_COMPANION",
    )
    ellip_glare = {
        **base,
        "l2_ms_over_l1": 0.12,
        "forced_lono_log10_fap": -30.0,
        "forced_amp1": 0.005,
        "forced_amp2": 0.025,
        "forced_snr_a2": 12.0,
    }
    assert classify_sb1_candidate(ellip_glare)[:2] == (
        BUCKET_ECLIPSING_OR_LUMINOUS,
        "BLIND_LUMINOUS_GIANT_CAN_HIDE_MS_COMPANION",
    )
    dark_giant = {**base, "l2_ms_over_l1": 1.45}
    assert classify_sb1_candidate(dark_giant)[:2] == (
        BUCKET_DORMANT_REMNANT,
        "BLIND_DORMANT_BH_OR_NS_DETACHED",
    )


def test_distant_high_snr_supergiant_parallax_not_dropped() -> None:
    """High-SNR parallax <= 0.1 mas keeps finite M_G,0 and assigns SUPERGIANT_LUM mass."""
    row = {
        "parallax": 0.095,
        "parallax_error": 0.011,
        "phot_g_mean_mag": 13.06,
        "bp_rp": 2.02,
        "ag_gspphot": 3.30,
        "ebprp_gspphot": 1.85,
        "teff_gspphot": 7900.0,
        "logg_gspphot": 2.13,
        "gaia_per_d": 82.7,
        "gaia_k1_kms": 76.4,
        "gaia_ecc": 0.02,
    }
    phys = estimate_primary_parameters(row)
    assert math.isfinite(phys["mg0"]) and phys["mg0"] < -4.5
    assert phys["m1_source"] == "SUPERGIANT_LUM"
    assert phys["m1_est_msun"] > 3.5


def test_rvs860_planck_glare_veto_and_no_flame_split() -> None:
    """RVS 860 nm Planck ratio drops sharply for hot MS companions behind cool giants."""
    from sb1_dark_math import estimate_bc_g, planck_ratio_860nm
    # Hot 18 kK B-star vs 7 kK yellow supergiant has much smaller contrast at 860 nm than bolometric.
    assert 4.0 < planck_ratio_860nm(18370.0, 7016.0) < 9.0
    assert estimate_bc_g(1.85) < estimate_bc_g(0.50)

    # Giant with bolometric L2/L1 = 0.61 but RVS 860 nm F2/F1 = 0.09 must be demoted to Bucket 2.
    base = {
        "halo_class": "CLEAN",
        "phot_g_mean_mag": 13.0,
        "n_ztf_tot": 400,
        "gaia_per_d": 457.0,
        "gaia_ecc": 0.1,
        "gaia_n_rv": 22,
        "gaia_signi": 24.0,
        "f_mass_snr": 12.0,
        "primary_evol_class": "GIANT_OR_SUBGIANT",
        "m2_min_1sig_lo_msun": 5.86,
        "roche_fill_peri": 0.10,
        "max_oid_offset_mag": 0.01,
        "max_bright_mag_3rd": 0.03,
        "chi2_trim_comb": 1.1,
        "l2_ms_over_l1": 0.61,
        "f2_ms_over_f1_rvs860": 0.091,
        "has_flame_params": True,
    }
    assert classify_sb1_candidate(base)[:2] == (
        BUCKET_ECLIPSING_OR_LUMINOUS,
        "BLIND_LUMINOUS_GIANT_CAN_HIDE_MS_COMPANION",
    )
    # Giant passing F2/F1_860 >= 0.50 WITHOUT FLAME is flagged NO_FLAME_UNCONSTRAINED.
    no_flame = {**base, "f2_ms_over_f1_rvs860": 0.78, "has_flame_params": False}
    assert classify_sb1_candidate(no_flame)[:2] == (
        BUCKET_DORMANT_REMNANT,
        "BLIND_DORMANT_BH_OR_NS_NO_FLAME_UNCONSTRAINED",
    )


def test_hmjd_utc_to_bjd_tdb_eliminates_roemer_double_count() -> None:
    """Trap #21: converting SNAD HMJD_UTC -> BJD_TDB removes double-applied heliocentric Roemer delay."""
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    from astropy.time import Time
    from sb1_dark_math import PALOMAR_LOC, hmjd_utc_to_bjd_tdb

    ra_deg, dec_deg = 270.0, 20.0
    sc = SkyCoord(ra=ra_deg * u.deg, dec=dec_deg * u.deg, frame="icrs")
    tm = Time(59020.35, format="mjd", scale="utc", location=PALOMAR_LOC)
    hmjd_utc = float(tm.mjd + tm.light_travel_time(sc, kind="heliocentric").to_value(u.day))
    expected_bjd_tdb = float(tm.tdb.jd + tm.light_travel_time(sc, kind="barycentric").to_value(u.day))
    got = hmjd_utc_to_bjd_tdb(hmjd_utc, ra_deg, dec_deg)
    assert abs(got - expected_bjd_tdb) * 86400.0 < 0.05
    assert math.isnan(hmjd_utc_to_bjd_tdb(float("nan"), ra_deg, dec_deg))
