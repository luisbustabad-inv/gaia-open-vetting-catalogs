"""Offline unit tests for Color #16 (hot subdwarf compact binaries & GW progenitors)."""

from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

SRC_DIR = Path(__file__).resolve().parents[1] / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from hotsd_math import (
    BUCKET_CONTAMINANT_ALIAS_OR_BLEND,
    BUCKET_HW_VIR_OR_REFLECTION,
    BUCKET_QUIET_OR_LOW_ZTF,
    BUCKET_SDBV_PULSATOR_OR_ROT,
    BUCKET_ULTRACOMPACT_SDB_WD,
    analyze_hotsd_ztf_curve,
    angular_sep_arcsec,
    classify_bright_halo_contamination,
    classify_hotsd_candidate,
    classify_vsx_provenance,
    compute_sdb_wd_physics,
    compute_trimmed_chi2_red,
    fit_two_harmonic_orbit,
    is_high_freq_diurnal_harmonic,
    is_orbital_alias,
    periods_agree_with_alias,
    propagate_ra_dec,
    sanitize_json,
)


def test_peters_gw_timescale_matches_cd30_11223() -> None:
    """Verify Peters (1964) merger timescale for CD-30 11223 (P=70.53 min, 0.54+0.79 Msun ~ 46 Myr)."""
    res = compute_sdb_wd_physics(0.04898, m1_msun=0.54, m2_msun=0.79, incl_deg=82.9)
    assert 35.0 <= res["tau_gw_myr"] <= 58.0
    assert res["merges_within_hubble"] is True
    assert 150.0 <= res["k1_pred_kms"] <= 450.0
    assert 0.40 <= res["lisa_fgw_mhz"] <= 0.55


def test_kepler_physics_invalid_period() -> None:
    """Non-positive or NaN orbital period returns NaNs cleanly."""
    res = compute_sdb_wd_physics(0.0)
    assert math.isnan(res["tau_gw_myr"])
    assert res["merges_within_hubble"] is False


def test_alias_masks_block_diurnal_rational_and_lunar_beats() -> None:
    """Ensure Trap #14 lunar beat, solar/sidereal harmonics, and rationals are masked."""
    assert is_orbital_alias(1.0) is True
    assert is_orbital_alias(1.002738) is True
    assert is_orbital_alias(1.0 / 1.0726) is True  # Trap #14 fortnightly lunar beat!
    assert is_orbital_alias(2.0 / 3.0) is True
    assert is_orbital_alias(10.0 / 3.0) is True
    assert is_orbital_alias(1.0 / 0.04898) is False  # CD-30 11223
    assert is_orbital_alias(1.0 / 0.1167) is False  # HW Vir (2.80 h)
    assert is_orbital_alias(1.0 / 1.40794) is False  # WD 1856+534 b

    assert is_high_freq_diurnal_harmonic(144.0) is True
    assert is_high_freq_diurnal_harmonic(288.0) is True
    assert is_high_freq_diurnal_harmonic(96.0 * 1.00273790935) is True
    assert is_high_freq_diurnal_harmonic(287.17) is False  # ~300.8 s sdBV mode


def test_two_harmonic_orbit_separates_ellipsoidal_and_reflection() -> None:
    """A cos(2 phi) + small beaming curve yields A2 >> A1 and accurate primary minimum epoch."""
    rng = np.random.default_rng(30)
    t = 58500.0 + np.sort(rng.uniform(0.0, 1200.0, size=600))
    p_orb = 0.04898
    phi = 2.0 * np.pi * (t - 58500.0) / p_orb
    y = 0.008 * np.cos(phi) + 0.042 * np.cos(2.0 * phi) + rng.normal(0.0, 0.004, size=len(t))
    dy = np.full_like(y, 0.004)
    a1, a2, s1, s2, r2, t0 = fit_two_harmonic_orbit(t, y, dy, p_orb)
    assert 0.005 <= a1 <= 0.012
    assert 0.038 <= a2 <= 0.046
    assert s1 >= 5.0 and s2 >= 20.0
    assert r2 > 0.96
    ph_t0 = ((t0 - 58500.0) / p_orb) % 1.0
    assert min(ph_t0, 1.0 - ph_t0) < 0.05  # primary maximum magnitude near phi=0


def test_analyze_recovers_ultracompact_sdb_wd_double_2x() -> None:
    """An asymmetric ellipsoidal sdB+WD (P_orb = 0.068 d) must promote from P_ls = 0.034 d to 2x."""
    rng = np.random.default_rng(2026)
    t = 58300.0 + np.sort(rng.uniform(0.0, 1500.0, size=650))
    p_orb = 0.06812
    phi = 2.0 * np.pi * (t - 58300.0) / p_orb
    mag = 15.8 + 0.012 * np.cos(phi) + 0.055 * np.cos(2.0 * phi) + rng.normal(0.0, 0.007, size=len(t))
    filt = np.where(np.arange(len(t)) % 2 == 0, "zg", "zr")
    df = pd.DataFrame({
        "oid": np.where(filt == "zg", "11", "22"),
        "mjd": t, "mag": mag, "magerr": np.full(len(t), 0.007), "catflags": 0, "filtercode": filt,
    })
    res = analyze_hotsd_ztf_curve(df, 180.0, 30.0, n_bls_periods=8_000)
    assert res["is_ellipsoidal_2x"] is True
    assert abs(res["orb_period_d"] - p_orb) < 5e-4
    assert res["orb_dual_agree"] is True
    assert res["orb_lono_log10_fap"] < -20.0
    fb, bc, _ = classify_hotsd_candidate({**res, "halo_class": "CLEAN"})
    assert (fb, bc) == (BUCKET_ULTRACOMPACT_SDB_WD, "BLIND_ULTRACOMPACT_SDB_WD")


def test_analyze_recovers_symmetric_sub30m_ellipsoidal_sdb_wd() -> None:
    """A symmetric 52 min (P_ls = 26 min, amp = 0.045 mag) sdB+WD promotes to 2x via Roche floor."""
    rng = np.random.default_rng(52)
    t = 58400.0 + np.sort(rng.uniform(0.0, 1400.0, size=700))
    p_orb = 52.11 / 1440.0  # f_ls = 55.268 c/d, cleanly off solar harmonic 55.0 c/d
    phi = 2.0 * np.pi * (t - 58400.0) / p_orb
    mag = 16.2 + 0.045 * np.cos(2.0 * phi) + rng.normal(0.0, 0.008, size=len(t))
    filt = np.where(np.arange(len(t)) % 2 == 0, "zg", "zr")
    df = pd.DataFrame({
        "oid": np.where(filt == "zg", "3", "4"),
        "mjd": t, "mag": mag, "magerr": np.full(len(t), 0.008), "catflags": 0, "filtercode": filt,
    })
    res = analyze_hotsd_ztf_curve(df, 100.0, 20.0, n_bls_periods=5_000)
    assert res["is_ellipsoidal_2x"] is True
    assert abs(res["orb_period_d"] - p_orb) < 5e-4
    fb, bc, _ = classify_hotsd_candidate({**res, "halo_class": "CLEAN"})
    assert (fb, bc) == (BUCKET_ULTRACOMPACT_SDB_WD, "BLIND_ULTRACOMPACT_SDB_WD")


def test_analyze_recovers_hw_vir_eclipser_with_inflated_err() -> None:
    """Homoscedastic BLS must recover a deep HW Vir eclipser even when minimum magerr inflates 10x."""
    rng = np.random.default_rng(116)
    t = 58300.0 + np.sort(rng.uniform(0.0, 1200.0, size=900))
    p_orb = 0.1167195
    ph = ((t - 58300.02 + 0.5 * p_orb) % p_orb) - 0.5 * p_orb
    in_ecl = np.abs(ph) <= 0.0045
    mag = 15.2 + 0.04 * np.cos(2.0 * np.pi * (t - 58300.02) / p_orb) + rng.normal(0.0, 0.010, size=len(t))
    magerr = np.full(len(t), 0.010)
    mag[in_ecl] += 0.90
    magerr[in_ecl] = 0.12
    filt = np.where(np.arange(len(t)) % 2 == 0, "zg", "zr")
    df = pd.DataFrame({
        "oid": np.where(filt == "zg", "5", "6"),
        "mjd": t, "mag": mag, "magerr": magerr, "catflags": 0, "filtercode": filt,
    })
    res = analyze_hotsd_ztf_curve(df, 190.0, -8.0, n_bls_periods=18_000)
    assert math.isfinite(res["bls_period_d"])
    assert abs(res["bls_period_d"] - p_orb) < 5e-4 or abs(res["bls_period_d"] - 2.0 * p_orb) < 1e-3
    assert res["bls_n_flat_core"] == 0
    assert res["bls_snr_lono"] >= 15.0
    fb, _, _ = classify_hotsd_candidate({**res, "halo_class": "CLEAN"})
    assert fb == BUCKET_HW_VIR_OR_REFLECTION


def test_analyze_recovers_rapid_sdbv_pmode_pulsator() -> None:
    """Rapid low-amplitude 311.3 s sdBV p-mode pulsation must enter pulsator bucket (not sdB+WD)."""
    rng = np.random.default_rng(311)
    t = 58400.0 + np.sort(rng.uniform(0.0, 1400.0, size=750))
    p_s = 311.3
    mag = 15.4 + 0.011 * np.sin(2.0 * np.pi * t * 86400.0 / p_s) + rng.normal(0.0, 0.005, size=len(t))
    filt = np.where(np.arange(len(t)) % 2 == 0, "zg", "zr")
    df = pd.DataFrame({
        "oid": np.where(filt == "zg", "7", "8"),
        "mjd": t, "mag": mag, "magerr": np.full(len(t), 0.005), "catflags": 0, "filtercode": filt,
    })
    res = analyze_hotsd_ztf_curve(df, 210.0, 40.0, n_bls_periods=5_000)
    assert math.isfinite(res["puls_period_s"])
    assert abs(res["puls_period_s"] - p_s) < 0.2
    assert res["is_ellipsoidal_2x"] is False
    fb, bc, _ = classify_hotsd_candidate({**res, "halo_class": "CLEAN"})
    assert (fb, bc) == (BUCKET_SDBV_PULSATOR_OR_ROT, "BLIND_SDBV_PMODE_PULSATOR")


def test_outofband_diurnal_beat_veto_catches_1p75d_alias() -> None:
    """Nightly ZTF cadence aliasing of P = 0.025 d (<30 min) or >15 d is flagged by beat veto."""
    rng = np.random.default_rng(1219)
    nights = np.sort(rng.choice(np.arange(58200, 60300), size=420, replace=False))
    t = nights.astype(np.float64) + ((-nights * 0.00273790935) % 0.28 - 0.14) + rng.uniform(-0.02, 0.02, size=len(nights))
    p_true = 19.26
    mag = 16.0 + 0.035 * np.sin(2.0 * np.pi * t / p_true) + rng.normal(0.0, 0.007, size=len(t))
    filt = np.where(np.arange(len(t)) % 2 == 0, "zg", "zr")
    df = pd.DataFrame({
        "oid": np.where(filt == "zg", "10", "20"),
        "mjd": t, "mag": mag, "magerr": np.full(len(t), 0.007), "catflags": 0, "filtercode": filt,
    })
    res = analyze_hotsd_ztf_curve(df, 180.0, 20.0, n_bls_periods=4_000)
    assert res["orb_outofband_beat_wins"] is True
    assert res["orb_true_unaliased_period_d"] > 15.0
    fb, bc, _ = classify_hotsd_candidate({**res, "halo_class": "CLEAN"})
    assert (fb, bc) == (BUCKET_CONTAMINANT_ALIAS_OR_BLEND, "BLIND_FP_DIURNAL_BEAT_ALIAS")


def test_reflection_binary_routes_to_hw_vir_bucket() -> None:
    """A strong single-wave 0.28 d reflection modulation routes to HW_VIR_ECLIPSER_OR_REFLECTION_BINARY."""
    row = {
        "halo_class": "CLEAN",
        "n_ztf_tot": 500,
        "max_bright_mag_3rd": 0.08,
        "max_oid_offset_mag": 0.02,
        "chi2_trim_comb": 6.5,
        "orb_period_d": 0.281,
        "orb_amp_mag": 0.045,
        "orb_log10_fap": -80.0,
        "orb_lono_log10_fap": -76.0,
        "orb_dual_agree": True,
        "orb_outofband_beat_wins": False,
        "is_ellipsoidal_2x": False,
    }
    fb, bc, _ = classify_hotsd_candidate(row)
    assert (fb, bc) == (BUCKET_HW_VIR_OR_REFLECTION, "BLIND_REFLECTION_SDB_DM_BD")


def test_contaminant_halo_cv_oid_and_quiet_rules() -> None:
    """Verify halo, CV outburst, multi-OID jump, low-ZTF, and quiet gates."""
    assert classify_hotsd_candidate({"halo_class": "GAIA_NEIGHBOR_BLEND_2P5ARC", "n_ztf_tot": 400})[1] == "BLIND_FP_HALO_OR_BLEND"
    assert classify_hotsd_candidate({"halo_class": "CLEAN", "n_ztf_tot": 12}) == (BUCKET_QUIET_OR_LOW_ZTF, "BLIND_LOW_ZTF_COVERAGE", "LOW_ZTF_N=12")
    assert classify_hotsd_candidate({"halo_class": "CLEAN", "n_ztf_tot": 300, "max_bright_mag_3rd": 1.2, "chi2_trim_comb": 12.0})[1] == "BLIND_FP_CV_OUTBURST_CONTAMINANT"
    assert classify_hotsd_candidate({"halo_class": "CLEAN", "n_ztf_tot": 300, "max_oid_offset_mag": 0.35})[1] == "BLIND_FP_OID_OFFSET"
    assert classify_hotsd_candidate({"halo_class": "CLEAN", "n_ztf_tot": 300, "max_bright_mag_3rd": 0.05, "chi2_trim_comb": 1.0})[0] == BUCKET_QUIET_OR_LOW_ZTF


def test_helpers_halo_vsx_trim_prop_sep_and_json() -> None:
    """Verify shared astrometric, VSX provenance, halo, trimmed chi2, and RFC-8259 helpers."""
    assert classify_vsx_provenance("") == "NOT_IN_VSX"
    assert classify_vsx_provenance("Gaia DR3 123456") == "VSX_GAIA_AUTO"
    assert classify_vsx_provenance("HW Vir") == "VSX_INDEPENDENT"
    assert classify_bright_halo_contamination(15.0, 2.0, 18.0) == "GAIA_NEIGHBOR_BLEND_2P5ARC"
    assert classify_bright_halo_contamination(16.0, 18.0, 11.0) == "BRIGHT_STAR_HALO_GLARE_30ARC"
    assert classify_bright_halo_contamination(16.0, 18.0, 15.0) == "CLEAN"
    ra2, dec2 = propagate_ra_dec(180.0, 0.0, 360.0, -360.0, 57388.5, 57388.5 + 365.25)
    assert abs(angular_sep_arcsec(180.0, 0.0, ra2, dec2) - math.hypot(0.36, 0.36)) < 1e-3
    assert periods_agree_with_alias(0.5, 1.0) is True
    assert periods_agree_with_alias(0.28, 0.45) is False
    y_glint = np.array([0.0] * 18 + [-5.0, -4.5])
    assert compute_trimmed_chi2_red(y_glint, np.full(20, 0.05), n_trim=2) < 0.01
    assert sanitize_json({"a": float("nan"), "b": np.int64(7)}) == {"a": None, "b": 7}


def test_empty_and_flat_curve_stability() -> None:
    """Empty or tiny ZTF tables return clean zero-count outputs without exceptions."""
    assert analyze_hotsd_ztf_curve(None, 0.0, 0.0)["n_ztf_tot"] == 0
    assert analyze_hotsd_ztf_curve(pd.DataFrame(), 0.0, 0.0)["n_ztf_tot"] == 0


def test_flat_core_contradiction_veto_blocks_fake_eclipser() -> None:
    """A flat-baseline frame sitting inside ±0.30*dur must trigger flat-core veto."""
    rng = np.random.default_rng(77)
    t = 58300.0 + np.sort(rng.uniform(0.0, 800.0, size=500))
    mag = 16.0 + rng.normal(0.0, 0.01, size=len(t))
    # Inject 3 random unphased dips (not a real periodic eclipse).
    mag[[50, 210, 390]] += 0.65
    filt = np.where(np.arange(len(t)) % 2 == 0, "zg", "zr")
    df = pd.DataFrame({
        "oid": np.where(filt == "zg", "1", "2"),
        "mjd": t, "mag": mag, "magerr": np.full(len(t), 0.01), "catflags": 0, "filtercode": filt,
    })
    res = analyze_hotsd_ztf_curve(df, 120.0, 10.0, n_bls_periods=4_000)
    assert math.isnan(res["bls_period_d"]) or res["bls_snr_lono"] < 11.0


def test_high_amplitude_multi_oid_offset_flagged_when_not_ironclad() -> None:
    """A 0.30 mag jump between OIDs in the same band flags BLIND_FP_OID_OFFSET."""
    row = {
        "halo_class": "CLEAN",
        "n_ztf_tot": 250,
        "max_bright_mag_3rd": 0.1,
        "max_oid_offset_mag": 0.30,
        "chi2_trim_comb": 1.8,
        "orb_lono_log10_fap": -8.0,
    }
    assert classify_hotsd_candidate(row)[1] == "BLIND_FP_OID_OFFSET"


def test_low_freq_red_noise_guard_blocks_fake_pmode() -> None:
    """High low-frequency power suppresses spurious rapid p-mode pulsator classifications."""
    row = {
        "halo_class": "CLEAN",
        "n_ztf_tot": 400,
        "max_bright_mag_3rd": 0.1,
        "max_oid_offset_mag": 0.01,
        "chi2_trim_comb": 1.2,
        "low_freq_power": 0.45,
        "puls_period_s": 250.0,
        "puls_power": 0.20,
        "puls_log10_fap": -10.0,
        "puls_lono_log10_fap": -9.0,
        "puls_dual_snr_min": 4.0,
    }
    fb, _, _ = classify_hotsd_candidate(row)
    assert fb != BUCKET_SDBV_PULSATOR_OR_ROT


def test_vsx_na_preserved_in_safe_na_parse() -> None:
    """Confirm SAFE_NA_VALUES preserves 'NA' while clearing blanks and literal 'nan'."""
    import io
    from hotsd_math import SAFE_NA_VALUES
    df = pd.read_csv(io.StringIO("id,vsx_type\n1,NA\n2,\n3,nan\n"), keep_default_na=False, na_values=SAFE_NA_VALUES)
    assert df["vsx_type"].iloc[0] == "NA"
    assert pd.isna(df["vsx_type"].iloc[1])
    assert pd.isna(df["vsx_type"].iloc[2])


def test_gmode_slow_rotator_routes_cleanly() -> None:
    """Low-amplitude (<0.012 mag) validated orbital/g-mode signal goes to pulsator/rotator bucket."""
    row = {
        "halo_class": "CLEAN",
        "n_ztf_tot": 600,
        "max_bright_mag_3rd": 0.04,
        "max_oid_offset_mag": 0.01,
        "chi2_trim_comb": 1.4,
        "orb_period_d": 0.85,
        "orb_amp_mag": 0.008,
        "orb_log10_fap": -14.0,
        "orb_lono_log10_fap": -12.0,
        "orb_dual_agree": True,
        "orb_outofband_beat_wins": False,
        "is_ellipsoidal_2x": False,
    }
    fb, bc, _ = classify_hotsd_candidate(row)
    assert fb == BUCKET_SDBV_PULSATOR_OR_ROT and bc == "BLIND_ROTATOR_OR_COMPOSITE_COMPANION"


def test_hmjd_utc_to_bjd_tdb_c016() -> None:
    from astropy.coordinates import EarthLocation, SkyCoord
    from astropy.time import Time
    import astropy.units as u
    from hotsd_math import hmjd_utc_to_bjd_tdb
    ra, dec, mjd_obs = 290.0, 44.0, 59050.3
    loc = EarthLocation.of_site("Palomar")
    sc = SkyCoord(ra=ra * u.deg, dec=dec * u.deg, frame="icrs")
    tm = Time(mjd_obs, format="mjd", scale="utc", location=loc)
    bjd_true = float((tm.tdb + tm.light_travel_time(sc, kind="barycentric")).jd)
    hmjd_snad = mjd_obs + float(tm.light_travel_time(sc, kind="heliocentric").to_value(u.day))
    assert abs(hmjd_utc_to_bjd_tdb(hmjd_snad, ra, dec) - bjd_true) * 86400.0 < 0.01


def test_grazing_equal_eclipse_plus_ellipsoidal_promotes_to_sdb_wd() -> None:
    """A grazing sub-8.4h eclipser with strong cos(2 phi) promotes to ULTRACOMPACT_SDB_WD."""
    row = {
        "halo_class": "CLEAN",
        "n_ztf_tot": 800,
        "max_bright_mag_3rd": 0.05,
        "max_oid_offset_mag": 0.01,
        "chi2_trim_comb": 8.0,
        "bls_period_d": 0.089,
        "bls_depth_mag": 0.18,
        "bls_snr_lono": 22.0,
        "bls_n_flat_core": 0,
        "bls_n_nights": 6,
        "bls_n_in_g": 4,
        "bls_n_in_r": 4,
        "orb_period_d": 0.089,
        "orb_log10_fap": -50.0,
        "orb_lono_log10_fap": -48.0,
        "orb_dual_agree": True,
        "orb_outofband_beat_wins": False,
        "is_ellipsoidal_2x": False,
        "harm_amp1": 0.006,
        "harm_amp2": 0.028,
    }
    fb, bc, _ = classify_hotsd_candidate(row)
    assert (fb, bc) == (BUCKET_ULTRACOMPACT_SDB_WD, "BLIND_ULTRACOMPACT_SDB_WD")


def test_period_range_boundary_and_sigma_clip_free() -> None:
    """Confirm positive-definite deep dips survive without sigma clipping."""
    rng = np.random.default_rng(42)
    t = 58200.0 + np.sort(rng.uniform(0.0, 500.0, size=200))
    mag = 16.0 + rng.normal(0.0, 0.01, size=200)
    mag[[20, 80, 140]] += 2.2  # extreme deep eclipses must remain!
    df = pd.DataFrame({
        "oid": "1", "mjd": t, "mag": mag, "magerr": np.full(200, 0.01), "catflags": 0,
        "filtercode": np.where(np.arange(200) % 2 == 0, "zg", "zr"),
    })
    res = analyze_hotsd_ztf_curve(df, 10.0, 10.0, n_bls_periods=2_000)
    assert res["n_ztf_tot"] == 200
    assert res["max_dip_mag_3rd"] > 2.0


def test_trap15_lunar_beat_forest_0p508d_and_0p964d_masked() -> None:
    """Trap #15 lunar-diurnal beat forest k*(1 or f_sid) +- m/P_syn must be masked and vetoed."""
    assert is_orbital_alias(1.0 / 0.50826) is True  # 2 - 1/P_syn
    assert is_orbital_alias(1.0 / 0.96386) is True  # f_sid + 1/P_syn
    assert is_orbital_alias(1.0 / 0.3371) is True   # 3 - 1/P_syn
    assert is_orbital_alias(1.0 / 0.11017) is False  # Lanning 30 (UVEX J0328+5035)
    assert is_orbital_alias(1.0 / 0.1167) is False   # HW Vir
    row = {
        "halo_class": "CLEAN",
        "n_ztf_tot": 600,
        "max_bright_mag_3rd": 0.04,
        "max_oid_offset_mag": 0.01,
        "chi2_trim_comb": 2.0,
        "orb_period_d": 0.50826,
        "orb_raw_ls_period_d": 0.50826,
        "orb_amp_mag": 0.015,
        "orb_log10_fap": -62.0,
        "orb_lono_log10_fap": -60.0,
        "orb_dual_agree": True,
        "orb_outofband_beat_wins": False,
        "is_ellipsoidal_2x": False,
    }
    fb, bc, _ = classify_hotsd_candidate(row)
    assert (fb, bc) == (BUCKET_CONTAMINANT_ALIAS_OR_BLEND, "BLIND_FP_LUNAR_BEAT_FOREST")


def test_sdb_dm_reflection_above_0p068d_not_doubled_and_pmode_sideband_vetoed() -> None:
    """P_ls > 0.068 d must never enter DOUBLE_2X sdB+WD, and low-freq sidebands veto sdBV_p."""
    refl_row = {
        "halo_class": "CLEAN",
        "n_ztf_tot": 650,
        "max_bright_mag_3rd": 0.05,
        "max_oid_offset_mag": 0.01,
        "chi2_trim_comb": 9.0,
        "orb_raw_ls_period_d": 0.09603,
        "orb_period_d": 0.19206,
        "orb_amp_mag": 0.06,
        "orb_log10_fap": -120.0,
        "orb_lono_log10_fap": -115.0,
        "orb_dual_agree": True,
        "orb_outofband_beat_wins": False,
        "is_ellipsoidal_2x": True,
        "harm_amp1": 0.004,
        "harm_amp2": 0.06,
    }
    fb1, _, _ = classify_hotsd_candidate(refl_row)
    assert fb1 != BUCKET_ULTRACOMPACT_SDB_WD

    sb_row = {
        "halo_class": "CLEAN",
        "n_ztf_tot": 500,
        "max_bright_mag_3rd": 0.05,
        "max_oid_offset_mag": 0.01,
        "chi2_trim_comb": 2.0,
        "low_freq_power": 0.08,
        "orb_period_d": 0.50826,
        "orb_raw_ls_period_d": 0.50826,
        "orb_log10_fap": -50.0,
        "orb_lono_log10_fap": -48.0,
        "orb_dual_agree": True,
        "puls_period_s": 1729.0,  # ~49.97 c/d solar-harmonic sideband!
        "puls_power": 0.10,
        "puls_log10_fap": -8.0,
        "puls_lono_log10_fap": -7.0,
        "puls_dual_snr_min": 4.0,
    }
    fb2, bc2, _ = classify_hotsd_candidate(sb_row)
    assert fb2 != BUCKET_SDBV_PULSATOR_OR_ROT
    assert bc2 == "BLIND_FP_LUNAR_BEAT_FOREST"


def test_outofband_beat_does_not_veto_2f_ellipsoidal_harmonic() -> None:
    """2*f_orb is the physical ellipsoidal double-wave harmonic, never an out-of-band diurnal beat."""
    from hotsd_math import _check_outofband_diurnal_beat

    rng = np.random.default_rng(2130)
    t = 58300.0 + np.sort(rng.uniform(0.0, 1200.0, size=700))
    f_orb = 1.0 / 0.0273195  # ~36.60 c/d (ZTF J2130+4420 regime; 2*f_orb = 73.21 c/d > 48 c/d)
    y = 0.055 * np.cos(2.0 * np.pi * f_orb * t) + rng.normal(0.0, 0.008, size=len(t))
    oob_wins, _ = _check_outofband_diurnal_beat(t, y, 0.010, f_orb, 1.0 / 15.0, 48.0)
    assert oob_wins is False


def test_cool_dereddened_bprp_vetoes_sda_sxphe_from_sdb_wd_and_bls_nin6_gate() -> None:
    """(BP-RP)_0 > +0.05 routes to sdA/SX Phe pulsator; reddened He-sdOB stays sdB+WD; n_in=3 rejected."""
    base_uc = {
        "halo_class": "CLEAN",
        "n_ztf_tot": 2000,
        "max_bright_mag_3rd": 0.05,
        "max_oid_offset_mag": 0.01,
        "chi2_trim_comb": 2.5,
        "orb_raw_ls_period_d": 0.0196,
        "orb_period_d": 0.0392,
        "orb_amp_mag": 0.019,
        "orb_log10_fap": -180.0,
        "orb_lono_log10_fap": -170.0,
        "orb_dual_agree": True,
        "orb_outofband_beat_wins": False,
        "is_ellipsoidal_2x": True,
        "harm_amp1": 0.0005,
        "harm_amp2": 0.019,
    }
    cool = {**base_uc, "bp_rp": 0.214, "ebv": 0.017}  # (BP-RP)_0 = +0.192 (FBS 1148+444-like)
    assert classify_hotsd_candidate(cool)[:2] == (BUCKET_CONTAMINANT_ALIAS_OR_BLEND, "BLIND_SDA_SXPHE_MIMIC")

    reddened_hot = {**base_uc, "bp_rp": 0.145, "ebv": 0.584}  # (BP-RP)_0 = -0.614 (LAMOST J0557+2746-like)
    assert classify_hotsd_candidate(reddened_hot)[:2] == (BUCKET_ULTRACOMPACT_SDB_WD, "BLIND_ULTRACOMPACT_SDB_WD")

    sparse_bls = {
        "halo_class": "CLEAN",
        "n_ztf_tot": 500,
        "max_bright_mag_3rd": 0.05,
        "max_oid_offset_mag": 0.01,
        "chi2_trim_comb": 1.8,
        "bls_period_d": 3.5,
        "bls_depth_mag": 0.45,
        "bls_snr_lono": 25.0,
        "bls_n_flat_core": 0,
        "bls_n_in": 3,
        "bls_n_in_g": 1,
        "bls_n_in_r": 2,
        "bls_n_nights": 3,
    }
    assert classify_hotsd_candidate(sparse_bls)[1] != "BLIND_HW_VIR_ECLIPSER"


def test_v11_diurnal_alias_resolution_and_double_period_wide() -> None:
    """v1.1: ±1 c/d diurnal alias swap and asymmetric 2P doubling above 0.068 d."""
    from hotsd_math import resolve_orbital_diurnal_alias, test_double_period_ellipsoidal_or_eb

    rng = np.random.default_rng(1601)
    nights = np.sort(rng.choice(np.arange(58200, 60100), size=420, replace=False))
    t = nights.astype(np.float64) + ((-nights * 0.00273790935) % 0.25 - 0.12) + rng.uniform(-0.02, 0.02, size=len(nights))
    p_true = 0.3145  # f_true = 3.17965 c/d, cleanly off 13/4 = 3.25 and 16/5 = 3.20
    f_true = 1.0 / p_true
    y = 0.045 * np.cos(2.0 * np.pi * f_true * t) + rng.normal(0.0, 0.008, size=len(t))
    dy = np.full_like(y, 0.008)
    p_alias = 1.0 / (f_true - 1.0)  # -1 c/d alias ~ 0.459 d
    p_best, _, _, changed = resolve_orbital_diurnal_alias(t, y, dy, p_alias)
    assert changed is True
    assert abs(p_best - p_true) / p_true < 0.005

    # Asymmetric eclipsing/ellipsoidal binary with P_orb = 1.2627 d (LS sees P/2 = 0.63135 d).
    t2 = 58300.0 + np.sort(rng.uniform(0.0, 1400.0, size=600))
    p_eb = 1.26273
    phi = 2.0 * np.pi * (t2 - 58300.0) / p_eb
    y2 = 0.055 * np.cos(phi) + 0.12 * np.cos(2.0 * phi) + rng.normal(0.0, 0.008, size=len(t2))
    dy2 = np.full_like(y2, 0.008)
    is_2x, p_out, _ = test_double_period_ellipsoidal_or_eb(t2, y2, dy2, 0.5 * p_eb, 0.12)
    assert is_2x is True
    assert abs(p_out - p_eb) / p_eb < 1e-4


def test_v11_bls_submultiple_and_pn_sparse_veto() -> None:
    """v1.1: BLS P/k submultiple recovery, BLS-only PN veto, and sparse P>=1 d ng=4 veto."""
    from hotsd_math import is_pn_central_star, resolve_bls_submultiple_period

    assert is_pn_central_star("NGC6720", "O(H)") is True
    assert is_pn_central_star("M2-52", "[WR]") is True
    assert is_pn_central_star("SDSS J061548+344650", "sdB") is False

    rng = np.random.default_rng(1602)
    t = 58300.0 + np.sort(rng.uniform(0.0, 1000.0, size=900))
    p_true = 0.199
    ph = ((t - 58300.05 + 0.5 * p_true) % p_true) - 0.5 * p_true
    y = rng.normal(0.0, 0.010, size=len(t))
    y[np.abs(ph) <= 0.008] += 0.65
    is_g = np.arange(len(t)) % 2 == 0
    is_r = ~is_g
    pk, _, _, _, _, n_fl, _, s_lono, k_best = resolve_bls_submultiple_period(
        t, y, is_g, is_r, 0.010, 3.0 * p_true, 58300.05, 0.016, max_k=6
    )
    assert k_best == 3
    assert abs(pk - p_true) < 1e-4
    assert n_fl == 0 and s_lono >= 15.0

    pn_bls_only = {
        "name": "NGC6720",
        "sp_class": "O(H)",
        "halo_class": "CLEAN",
        "n_ztf_tot": 500,
        "max_bright_mag_3rd": 0.05,
        "max_oid_offset_mag": 0.01,
        "chi2_trim_comb": 2.0,
        "bls_period_d": 3.726,
        "bls_depth_mag": 0.55,
        "bls_snr_lono": 79.0,
        "bls_n_flat_core": 0,
        "bls_n_in": 7,
        "bls_n_in_g": 3,
        "bls_n_in_r": 4,
        "bls_n_nights": 7,
    }
    assert classify_hotsd_candidate(pn_bls_only)[:2] == (BUCKET_CONTAMINANT_ALIAS_OR_BLEND, "BLIND_FP_PN_NEBULAR_CONTAMINATION")

    sparse_long = {
        **pn_bls_only,
        "name": "SDSSJ160231.61+384440",
        "sp_class": "sdO",
        "bls_period_d": 8.63,
        "bls_n_nights": 4,
        "bls_n_in": 7,
    }
    assert classify_hotsd_candidate(sparse_long)[:2] == (BUCKET_CONTAMINANT_ALIAS_OR_BLEND, "BLIND_FP_SPARSE_BLS_OR_CHANCE_DIP")


def test_v11_reflection_1d_cap_and_sdss1031_a1a2_and_pmode_edge() -> None:
    """v1.1: P>1 d reflection cap, A2>=1.25*A1 pure ellipsoidal gate, 1650 s p-mode edge, and helpers."""
    from hotsd_math import is_composite_sp_class, is_culpan_sdb_wd

    assert BUCKET_SDBV_PULSATOR_OR_ROT == "SDBV_PULSATOR_OR_PERIODIC_ROTATOR"
    assert is_culpan_sdb_wd("sdB+WD") is True
    assert is_culpan_sdb_wd("He-sdOB+WD") is True
    assert is_culpan_sdb_wd("sdB+dM") is False
    assert is_composite_sp_class("sdB+MS") is True
    assert is_composite_sp_class("sdBV+K*") is True
    assert is_composite_sp_class("sdB") is False

    # Reflection at P = 2.1 d with extreme LONO must NOT enter reflection bucket!
    refl_long = {
        "halo_class": "CLEAN",
        "n_ztf_tot": 600,
        "max_bright_mag_3rd": 0.05,
        "max_oid_offset_mag": 0.01,
        "chi2_trim_comb": 4.0,
        "orb_period_d": 2.1,
        "orb_raw_ls_period_d": 2.1,
        "orb_amp_mag": 0.05,
        "orb_log10_fap": -200.0,
        "orb_lono_log10_fap": -190.0,
        "orb_dual_agree": True,
        "orb_outofband_beat_wins": False,
        "is_ellipsoidal_2x": False,
    }
    assert classify_hotsd_candidate(refl_long)[:2] == (BUCKET_SDBV_PULSATOR_OR_ROT, "BLIND_ROTATOR_OR_COMPOSITE_COMPANION")

    # Equal A1 ~ A2 compact binary (SDSS J1031-like) stays out of pure ellipsoidal ULTRACOMPACT_SDB_WD!
    ambig_a1a2 = {
        "halo_class": "CLEAN",
        "n_ztf_tot": 400,
        "max_bright_mag_3rd": 0.05,
        "max_oid_offset_mag": 0.01,
        "chi2_trim_comb": 2.5,
        "bp_rp": -0.2,
        "ebv": 0.02,
        "orb_raw_ls_period_d": 0.0343,
        "orb_period_d": 0.0686,
        "orb_amp_mag": 0.06,
        "orb_log10_fap": -20.0,
        "orb_lono_log10_fap": -14.7,
        "orb_dual_agree": True,
        "orb_outofband_beat_wins": False,
        "is_ellipsoidal_2x": True,
        "harm_amp1": 0.0615,
        "harm_amp2": 0.0609,
    }
    assert classify_hotsd_candidate(ambig_a1a2)[:2] == (BUCKET_HW_VIR_OR_REFLECTION, "BLIND_COMPACT_BINARY_AMBIGUOUS_A1A2")

    # Search-edge 1750 s signal must NOT enter BLIND_SDBV_PMODE_PULSATOR!
    edge_pmode = {
        "halo_class": "CLEAN",
        "n_ztf_tot": 500,
        "max_bright_mag_3rd": 0.05,
        "max_oid_offset_mag": 0.01,
        "chi2_trim_comb": 1.2,
        "low_freq_power": 0.02,
        "puls_period_s": 1750.0,
        "puls_power": 0.08,
        "puls_log10_fap": -10.0,
        "puls_lono_log10_fap": -9.0,
        "puls_dual_snr_min": 4.0,
    }
    assert classify_hotsd_candidate(edge_pmode)[1] != "BLIND_SDBV_PMODE_PULSATOR"
