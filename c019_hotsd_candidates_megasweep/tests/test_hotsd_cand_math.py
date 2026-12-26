"""Deterministic offline unit tests for Color #19 (Culpan+22 hotsd candidates mega-sweep)."""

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

import hotsd_cand_math as hm


def _make_ztf_df(
    t: np.ndarray,
    mag: np.ndarray,
    err: np.ndarray | None = None,
    *,
    band_split: str = "alternate",
    oid_g: str = "1001",
    oid_r: str = "2001",
) -> pd.DataFrame:
    n = len(t)
    if err is None:
        err = np.full(n, 0.025, dtype=np.float64)
    if band_split == "alternate":
        fc = np.where((np.arange(n) % 2) == 0, "zg", "zr")
    else:
        fc = np.full(n, band_split)
    oid = np.where(fc == "zg", oid_g, oid_r)
    return pd.DataFrame({
        "mjd": t,
        "mag": mag,
        "magerr": err,
        "filtercode": fc,
        "catflags": np.zeros(n, dtype=np.int64),
        "oid": oid,
    })


def test_source_id_and_na_preservation():
    """Verify 64-bit integer Gaia source_id and Trap #13 'NA' string survival."""
    sid_str = "6905816175086865792"
    df = pd.read_csv(
        pd.io.common.StringIO(f"source_id,vsx_type\n{sid_str},NA\n1234567890123456789,NA:\n"),
        dtype={"source_id": str, "vsx_type": str},
        keep_default_na=False,
        na_values=hm.SAFE_NA_VALUES,
    )
    assert df["source_id"].iloc[0] == sid_str
    assert int(df["source_id"].iloc[0]) == 6905816175086865792
    assert df["vsx_type"].tolist() == ["NA", "NA:"]


def test_vsx_provenance_split():
    assert hm.classify_vsx_provenance("") == "NOT_IN_VSX"
    assert hm.classify_vsx_provenance(float("nan")) == "NOT_IN_VSX"
    assert hm.classify_vsx_provenance("Gaia DR3 1234567890123456") == "VSX_GAIA_AUTO"
    assert hm.classify_vsx_provenance("Gaia EDR3 999999999") == "VSX_GAIA_AUTO"
    assert hm.classify_vsx_provenance("Gaia DR2 42") == "VSX_GAIA_AUTO"
    assert hm.classify_vsx_provenance("ZTF J213056.71+442046.5") == "VSX_INDEPENDENT"
    assert hm.classify_vsx_provenance("HW Vir") == "VSX_INDEPENDENT"


def test_angular_sep_and_propagate_ra_dec():
    assert hm.angular_sep_arcsec(180.0, 0.0, 180.0, 1.0 / 3600.0) == pytest.approx(1.0, rel=1e-4)
    assert hm.angular_sep_arcsec(180.0, 0.0, 180.0, 0.0) == pytest.approx(0.0, abs=1e-9)
    ra2, dec2 = hm.propagate_ra_dec(100.0, 60.0, 3600.0, -3600.0, 57388.5, 57388.5 + 365.25)
    assert dec2 == pytest.approx(59.999, abs=1e-6)
    assert ra2 == pytest.approx(100.002, abs=1e-5)


def test_bright_halo_contamination_gates():
    assert hm.classify_bright_halo_contamination(17.5, 2.0, 18.0) == "GAIA_NEIGHBOR_BLEND_2P5ARC"
    assert hm.classify_bright_halo_contamination(17.5, 4.5, 18.0) == "GAIA_WING_BLEND_6ARC"
    assert hm.classify_bright_halo_contamination(17.5, 10.0, 13.5) == "BRIGHT_STAR_HALO_GLARE_30ARC"
    assert hm.classify_bright_halo_contamination(17.5, 18.0, 12.0) == "BRIGHT_STAR_HALO_GLARE_30ARC"
    assert hm.classify_bright_halo_contamination(17.5, 27.0, 10.0) == "BRIGHT_STAR_HALO_GLARE_30ARC"
    assert hm.classify_bright_halo_contamination(16.0, 25.0, 17.5) == "CLEAN"


def test_trimmed_chi2_kills_single_glint():
    rng = np.random.default_rng(7)
    y = rng.normal(0.0, 0.02, 120)
    dy = np.full(120, 0.02)
    y[10] = 2.0
    assert hm.compute_trimmed_chi2_red(y, dy, n_trim=2) < 2.0


def test_bprp0_dereddening_and_sources():
    c0, src = hm.compute_bprp0(0.18, 0.25, 3.0)
    assert src == "GAIA_GSPPHOT"
    assert c0 == pytest.approx(-0.07, abs=1e-6)
    c1, src1 = hm.compute_bprp0(-0.20, float("nan"), 45.0)
    assert src1 == "UNCORRECTED_HIGH_LAT"
    assert c1 == pytest.approx(-0.20, abs=1e-6)
    c2, src2 = hm.compute_bprp0(0.20, float("nan"), 5.0)
    assert src2 == "UNCORRECTED_LOW_LAT"
    assert c2 == pytest.approx(0.20, abs=1e-6)
    c3, src3 = hm.compute_bprp0(float("nan"), 0.1, 45.0)
    assert src3 == "MISSING" and math.isnan(c3)


def test_peters_gw_merger_ztf_j2130_benchmark():
    """ZTF J2130+4420 (P_orb = 39.34 min) must yield ~12.4 Myr GW merger timescale."""
    p_orb_d = 39.34 / 1440.0
    phys = hm.compute_sdb_wd_physics(p_orb_d, m1_msun=0.47, m2_msun=0.55, incl_deg=60.0)
    assert 5.0 < phys["tau_gw_myr"] < 20.0
    assert phys["merges_within_hubble"] is True
    assert phys["lisa_fgw_mhz"] == pytest.approx(2000.0 / (p_orb_d * 86400.0), rel=1e-6)
    assert hm.peters_gw_merger_myr(p_orb_d) == pytest.approx(phys["tau_gw_myr"], rel=1e-9)
    assert hm.compute_sdb_wd_physics(5.0)["merges_within_hubble"] is False


def test_mjd_to_bjd_tdb_palomar():
    bjd = hm.mjd_to_bjd_tdb(59215.0, 212.95, 44.34)
    assert math.isfinite(bjd)
    assert abs(bjd - (59215.0 + 2400000.5)) < 0.01  # within light-travel time (~500 s) + TT-UTC


def test_alias_masks_scalar_and_vector_trap14_15():
    """Scalar and vector masks must catch diurnal, rational, and +/- lunar beats."""
    lunar_f = 1.0 / hm.SYNODIC_MONTH_D
    bad_freqs = np.array([
        1.0,
        hm.SIDEREAL_FREQ_INV_DAY,
        10.0 / 3.0,
        1.0 - 2.0 * lunar_f,      # Trap #14: 1.0726 d
        2.0 - lunar_f,            # Trap #15: ~0.508 d
        hm.SIDEREAL_FREQ_INV_DAY + lunar_f,  # Trap #15: ~0.964 d
        48.0,
        50.0,
    ])
    res_vec = hm.is_orbital_alias(bad_freqs)
    assert bool(np.all(res_vec))
    for f in bad_freqs:
        assert hm.is_orbital_alias(float(f)) is True

    # Genuine ultra-compact binary frequency (P = 39.34 min => 36.60 c/d) must pass.
    clean_f = 1440.0 / 39.34
    assert hm.is_orbital_alias(clean_f) is False
    assert hm.is_extended_long_period_alias(1.0726) is True
    assert hm.is_extended_long_period_alias(np.array([1.0726, 2.3456])).tolist() == [True, False]
    assert hm.is_high_freq_diurnal_harmonic(100.0) is True
    assert hm.is_high_freq_diurnal_harmonic(100.0 * hm.SIDEREAL_FREQ_INV_DAY) is True
    assert hm.is_high_freq_diurnal_harmonic(188.9) is False


def test_in_merged_intervals_scalar_guard():
    lo, hi = hm._merge_intervals([(1.0, 2.0), (1.5, 2.5), (4.0, 5.0)])
    assert hm._in_merged_intervals(np.float64(1.7), lo, hi) == True  # noqa: E712
    assert hm._in_merged_intervals(np.float64(3.0), lo, hi) == False  # noqa: E712
    arr = np.array([0.5, 2.5, 3.0, 4.5, np.nan])
    assert hm._in_merged_intervals(arr, lo, hi).tolist() == [False, True, False, True, True]


def test_periods_agree_with_alias():
    assert hm.periods_agree_with_alias(0.25, 0.251) is True
    assert hm.periods_agree_with_alias(0.25, 0.501) is True
    assert hm.periods_agree_with_alias(0.25, 1.0 / (4.0 + hm.SIDEREAL_FREQ_INV_DAY)) is True
    assert hm.periods_agree_with_alias(0.25, 0.37) is False


def test_rfft_high_freq_5min_duration_guard():
    """Synthetic ~5-min eclipsing binary must run cleanly with zero ValueError."""
    rng = np.random.default_rng(11)
    p_d = 5.4 / 1440.0
    t = np.sort(rng.uniform(58500.0, 59500.0, 320))
    ph = ((t - 58500.0) % p_d) / p_d
    mag = 17.5 + np.where(ph < 0.08, 0.45, 0.0) + rng.normal(0.0, 0.02, len(t))
    df = _make_ztf_df(t, mag)
    m = hm.analyze_hotsd_cand_curve(df, 210.0, 40.0, n_sub_2a=2000, n_sub_2b=2000, n_sub_2c=2000, n_long_bls=3000)
    assert m["n_ztf_tot"] == 320
    assert math.isfinite(m["sub_bls_period_d"]) or math.isfinite(m["puls_period_s"])


def test_synthetic_double_2x_ellipsoidal_recovery():
    """Synthetic asymmetric ellipsoidal sdB+WD (P_orb = 78.6 min) must trigger DOUBLE_2X + Bucket 1."""
    rng = np.random.default_rng(42)
    p_orb = 78.6 / 1440.0
    t = np.sort(rng.uniform(58500.0, 60000.0, 480))
    ph = 2.0 * np.pi * (t - 58500.0) / p_orb
    mag = 16.2 + 0.022 * np.cos(ph) + 0.065 * np.cos(2.0 * ph) + rng.normal(0.0, 0.015, len(t))
    df = _make_ztf_df(t, mag, np.full(len(t), 0.015))
    m = hm.analyze_hotsd_cand_curve(df, 210.0, 40.0, n_sub_2a=1500, n_sub_2b=1500, n_sub_2c=1500, n_long_bls=2500)
    assert m["is_ellipsoidal_2x"] is True
    assert abs(m["orb_period_d"] - p_orb) / p_orb < 0.01
    row = dict(m, halo_class="CLEAN", bp_rp=-0.30, ebpminrp_gspphot=0.05, glat_deg=35.0)
    bkt, cls, _ = hm.classify_hotsd_cand(row)
    assert bkt == hm.BUCKET_ULTRACOMPACT_SDB_WD
    assert cls == "BLIND_ULTRACOMPACT_SDB_WD"


def test_synthetic_reflection_binary_bucket2():
    """Synthetic single-wave reflection binary (P = 0.273 d) must land in Bucket 2."""
    rng = np.random.default_rng(99)
    p_orb = 0.2734
    t = np.sort(rng.uniform(58500.0, 60000.0, 420))
    mag = 15.8 + 0.075 * np.cos(2.0 * np.pi * (t - 58500.0) / p_orb) + rng.normal(0.0, 0.015, len(t))
    df = _make_ztf_df(t, mag, np.full(len(t), 0.015))
    m = hm.analyze_hotsd_cand_curve(df, 200.0, 35.0, n_sub_2a=1000, n_sub_2b=1000, n_sub_2c=1500, n_long_bls=2000)
    assert abs(m["orb_period_d"] - p_orb) / p_orb < 0.01
    assert m["is_ellipsoidal_2x"] is False
    row = dict(m, halo_class="CLEAN", bp_rp=-0.28, ebpminrp_gspphot=0.04, glat_deg=40.0)
    bkt, cls, _ = hm.classify_hotsd_cand(row)
    assert bkt == hm.BUCKET_HW_VIR_OR_REFLECTION
    assert cls == "BLIND_REFLECTION_SDB_DM_BD"


def test_synthetic_sdbv_rapid_pulsator_bucket3():
    """Synthetic 457 s sdBV p-mode pulsator must be recovered in Bucket 3."""
    rng = np.random.default_rng(123)
    p_sec = 457.3
    p_d = p_sec / 86400.0
    t = np.sort(rng.uniform(58500.0, 59800.0, 450))
    mag = 15.2 + 0.040 * np.sin(2.0 * np.pi * (t - 58500.0) / p_d) + rng.normal(0.0, 0.012, len(t))
    df = _make_ztf_df(t, mag, np.full(len(t), 0.012))
    m = hm.analyze_hotsd_cand_curve(df, 150.0, 50.0, n_sub_2a=1000, n_sub_2b=1000, n_sub_2c=1000, n_long_bls=1500)
    assert abs(m["puls_period_s"] - p_sec) < 1.5
    assert m["puls_lono_log10_fap"] <= -6.0
    row = dict(m, halo_class="CLEAN", bp_rp=-0.35, ebpminrp_gspphot=0.02, glat_deg=50.0)
    bkt, cls, _ = hm.classify_hotsd_cand(row)
    assert bkt == hm.BUCKET_SDBV_PULSATOR_OR_ROT
    assert cls == "BLIND_SDBV_PMODE_PULSATOR"


def test_synthetic_hw_vir_eclipse_bucket2():
    """Synthetic detached HW Vir eclipse (P = 0.193 d) must land in Bucket 2."""
    rng = np.random.default_rng(202)
    p_orb = 0.1932
    t = np.sort(rng.uniform(58500.0, 60000.0, 450))
    # Guarantee 14 well-sampled eclipses across multiple nights & both bands.
    t_ecl = np.array([58500.0 + p_orb * k for k in [10, 47, 103, 189, 255, 412, 533, 681, 822, 954, 1105, 1301, 1488, 1650]])
    t = np.sort(np.concatenate([t, t_ecl]))
    ph = ((t - 58500.0 + 0.5 * p_orb) % p_orb) - 0.5 * p_orb
    mag = 16.0 + np.where(np.abs(ph) <= 0.004, 0.75, 0.0) + rng.normal(0.0, 0.02, len(t))
    df = _make_ztf_df(t, mag, np.full(len(t), 0.02))
    m = hm.analyze_hotsd_cand_curve(df, 180.0, 30.0, n_sub_2a=1000, n_sub_2b=2000, n_sub_2c=4000, n_long_bls=2000)
    assert abs(m["sub_bls_period_d"] - p_orb) / p_orb < 0.005
    assert m["sub_bls_n_flat_core"] == 0
    row = dict(m, halo_class="CLEAN", bp_rp=-0.25, ebpminrp_gspphot=0.05, glat_deg=30.0)
    bkt, cls, _ = hm.classify_hotsd_cand(row)
    assert bkt == hm.BUCKET_HW_VIR_OR_REFLECTION
    assert cls == "BLIND_HW_VIR_SUBDAY_ECLIPSER"


def test_trap17_dither_dropout_audit_and_veto():
    """Back-to-back 85 s reverted 5-sigma dips must be flagged and vetoed."""
    t = np.array([59000.0, 59000.0 + 85.0 / 86400.0, 59010.0, 59010.0 + 85.0 / 86400.0, 59020.0, 59020.0 + 85.0 / 86400.0])
    y = np.array([0.85, 0.01, 0.90, 0.00, 0.78, -0.02])
    dy = np.full(len(t), 0.05)
    c4, c30 = hm.audit_dip5_dither_consistency(t, y, dy)
    assert c4 == 3
    assert c30 == 0
    row = {
        "halo_class": "CLEAN", "n_ztf_tot": 250, "bp_rp": -0.25, "bprp0": -0.28, "bprp0_source": "GAIA_GSPPHOT",
        "sub_bls_period_d": 0.1432, "sub_bls_dur_min": 10.0, "sub_bls_depth_mag": 0.65, "sub_bls_snr_lono": 22.0,
        "sub_bls_n_flat_core": 0, "sub_bls_n_in": 8, "sub_bls_n_in_g": 4, "sub_bls_n_in_r": 4, "sub_bls_n_nights": 5,
        "sub_bls_near_dip4_frac": 0.8, "n_dip5_tot": 4, "dip5_contra_4m": 3, "chi2_trim_comb": 1.5,
    }
    bkt, cls, _ = hm.classify_hotsd_cand(row)
    assert bkt == hm.BUCKET_CONTAMINANT_ALIAS_OR_BLEND
    assert cls == "BLIND_FP_INVERTED_BOX_OR_DITHER_DROPOUT"


def test_trap17_inverted_duty_cycle_veto():
    row = {
        "halo_class": "CLEAN", "n_ztf_tot": 200, "bp_rp": -0.25, "bprp0": -0.25, "bprp0_source": "GAIA_GSPPHOT",
        "sub_bls_period_d": 0.005, "sub_bls_dur_min": 4.0, "sub_bls_depth_mag": 0.40, "sub_bls_snr_lono": 30.0,
        "sub_bls_n_flat_core": 0, "sub_bls_n_in": 80, "sub_bls_n_in_g": 40, "sub_bls_n_in_r": 40, "sub_bls_n_nights": 40,
        "sub_bls_near_dip4_frac": 0.9, "chi2_trim_comb": 1.5,
    }
    bkt, cls, _ = hm.classify_hotsd_cand(row)
    assert bkt == hm.BUCKET_CONTAMINANT_ALIAS_OR_BLEND
    assert cls == "BLIND_FP_INVERTED_BOX_OR_DITHER_DROPOUT"


def test_total_eclipse_red_floor_rescue():
    """Deep single-band total eclipse (zr dropped out or zg dropped out) with LONO >= 35 is rescued."""
    row = {
        "halo_class": "CLEAN", "n_ztf_tot": 300, "bp_rp": -0.22, "bprp0": -0.25, "bprp0_source": "GAIA_GSPPHOT",
        "sub_bls_period_d": 0.660374, "sub_bls_dur_min": 35.0, "sub_bls_depth_mag": 1.85, "sub_bls_snr_lono": 42.0,
        "sub_bls_n_flat_core": 0, "sub_bls_n_in": 4, "sub_bls_n_in_g": 0, "sub_bls_n_in_r": 4, "sub_bls_n_nights": 4,
        "sub_bls_near_dip4_frac": 1.0, "chi2_trim_comb": 1.3,
    }
    bkt, cls, _ = hm.classify_hotsd_cand(row)
    assert bkt == hm.BUCKET_HW_VIR_OR_REFLECTION
    assert cls == "BLIND_HW_VIR_SUBDAY_ECLIPSER"


def test_cool_color_mimic_blocked_from_bucket1():
    """Un-dereddened red star (bp_rp > 0.22) must be routed to Bucket 4 non-hotsd cool-color mimic."""
    row = {
        "halo_class": "CLEAN", "n_ztf_tot": 300, "bp_rp": 0.48, "ebpminrp_gspphot": float("nan"), "glat_deg": 40.0,
        "orb_period_d": 0.082, "orb_raw_ls_period_d": 0.041, "orb_log10_fap": -25.0, "orb_lono_log10_fap": -20.0,
        "orb_amp_mag": 0.05, "orb_dual_agree": True, "orb_outofband_beat_wins": False, "is_ellipsoidal_2x": True,
        "chi2_trim_comb": 3.0,
    }
    bkt, cls, _ = hm.classify_hotsd_cand(row)
    assert bkt == hm.BUCKET_CONTAMINANT_ALIAS_OR_BLEND
    assert cls == "BLIND_NON_HOTSD_COOL_COLOR_MIMIC"


def test_low_lat_uncorrected_red_star_blocked_from_bucket1():
    row = {
        "halo_class": "CLEAN", "n_ztf_tot": 300, "bp_rp": 0.42, "ebpminrp_gspphot": float("nan"), "glat_deg": 4.0,
        "orb_period_d": 0.082, "orb_raw_ls_period_d": 0.041, "orb_log10_fap": -25.0, "orb_lono_log10_fap": -20.0,
        "orb_amp_mag": 0.05, "orb_dual_agree": True, "orb_outofband_beat_wins": False, "is_ellipsoidal_2x": True,
        "chi2_trim_comb": 3.0,
    }
    bkt, cls, _ = hm.classify_hotsd_cand(row)
    assert bkt == hm.BUCKET_CONTAMINANT_ALIAS_OR_BLEND
    assert cls == "BLIND_NON_HOTSD_COOL_COLOR_MIMIC"


def test_gspphot_dereddened_low_lat_sdb_allowed_in_bucket1():
    row = {
        "halo_class": "CLEAN", "n_ztf_tot": 300, "bp_rp": 0.48, "ebpminrp_gspphot": 0.72, "glat_deg": 3.0,
        "orb_period_d": 0.082, "orb_raw_ls_period_d": 0.041, "orb_log10_fap": -25.0, "orb_lono_log10_fap": -20.0,
        "orb_amp_mag": 0.05, "orb_dual_agree": True, "orb_outofband_beat_wins": False, "is_ellipsoidal_2x": True,
        "harm_amp1": 0.015, "harm_amp2": 0.052, "harm_snr_a1": 7.5,
        "chi2_trim_comb": 3.0,
    }
    bkt, cls, _ = hm.classify_hotsd_cand(row)
    assert bkt == hm.BUCKET_ULTRACOMPACT_SDB_WD
    assert cls == "BLIND_ULTRACOMPACT_SDB_WD"


def test_halo_and_cv_outburst_and_oid_gates():
    base = {"n_ztf_tot": 200, "bp_rp": -0.25, "bprp0": -0.25, "bprp0_source": "GAIA_GSPPHOT"}
    assert hm.classify_hotsd_cand(dict(base, halo_class="GAIA_NEIGHBOR_BLEND_2P5ARC"))[0] == hm.BUCKET_CONTAMINANT_ALIAS_OR_BLEND
    assert hm.classify_hotsd_cand(dict(base, halo_class="CLEAN", max_bright_mag_3rd=1.2, chi2_trim_comb=8.0, chi2_trim_min_dual=5.0))[1] == "BLIND_FP_CV_OUTBURST_OR_FLICKERING"
    assert hm.classify_hotsd_cand(dict(base, halo_class="CLEAN", max_oid_offset_mag=0.30, orb_lono_log10_fap=-8.0))[1] == "BLIND_FP_OID_OFFSET"


def test_low_ztf_coverage_and_quiet():
    assert hm.classify_hotsd_cand({"halo_class": "CLEAN", "n_ztf_tot": 39})[1] == "BLIND_LOW_ZTF_COVERAGE"
    assert hm.classify_hotsd_cand({"halo_class": "CLEAN", "n_ztf_tot": 180, "chi2_trim_comb": 1.05})[1] == "BLIND_QUIET_HOTSD_CAND"


def test_lunar_beat_alias_veto_in_classifier():
    row = {
        "halo_class": "CLEAN", "n_ztf_tot": 250, "bp_rp": -0.25, "bprp0": -0.25, "bprp0_source": "GAIA_GSPPHOT",
        "orb_period_d": 1.0726, "orb_raw_ls_period_d": 1.0726, "orb_log10_fap": -18.0, "orb_lono_log10_fap": -16.0,
        "orb_amp_mag": 0.04, "orb_dual_agree": True, "orb_outofband_beat_wins": False, "is_ellipsoidal_2x": False,
    }
    bkt, cls, _ = hm.classify_hotsd_cand(row)
    assert bkt == hm.BUCKET_CONTAMINANT_ALIAS_OR_BLEND
    assert cls == "BLIND_FP_LUNAR_BEAT_FOREST"


def test_flat_core_and_oob_veto_in_classifier():
    base = {"halo_class": "CLEAN", "n_ztf_tot": 250, "bp_rp": -0.25, "bprp0": -0.25, "bprp0_source": "GAIA_GSPPHOT"}
    assert hm.classify_hotsd_cand(dict(base, sub_bls_had_flat_core=True))[1] == "BLIND_FP_FLAT_CORE"
    assert hm.classify_hotsd_cand(dict(base, orb_outofband_beat_wins=True, orb_log10_fap=-12.0, orb_dual_agree=True))[1] == "BLIND_FP_DIURNAL_BEAT_ALIAS"


def test_trap18_chance_dip_alignment_demotes_sparse_longp():
    # Trap #18 regression: sparse long-period dip-pair with high permutation FAP is demoted.
    row = {
        "halo_class": "CLEAN", "n_ztf_tot": 300, "bp_rp": -0.25, "bprp0": -0.25, "bprp0_source": "GAIA_GSPPHOT",
        "long_bls_period_d": 3.7365, "long_bls_dur_min": 18.0, "long_bls_depth_mag": 0.45,
        "long_bls_snr_lono": 26.2, "long_bls_n_flat_core": 0, "long_bls_n_in_g": 2, "long_bls_n_in_r": 2,
        "long_bls_n_nights": 3, "long_bls_near_dip4_frac": 0.80, "long_bls_n_dip5_near": 2,
        "long_bls_perm_fap": 0.77,
    }
    bkt, cls, rsn = hm.classify_hotsd_cand(row)
    assert bkt == hm.BUCKET_CONTAMINANT_ALIAS_OR_BLEND
    assert cls == "BLIND_FP_CHANCE_DIP_ALIGNMENT"
    assert "TRAP18" in rsn

    # Passing Trap #18 (fap <= 0.05) stays in Bucket 2.
    row_ok = dict(row, long_bls_perm_fap=0.00)
    bkt2, cls2, _ = hm.classify_hotsd_cand(row_ok)
    assert bkt2 == hm.BUCKET_HW_VIR_OR_REFLECTION
    assert cls2 == "BLIND_LONGP_DETACHED_ECLIPSER"


def test_resolve_bls_submultiple_recovers_true_period():
    rng = np.random.default_rng(7)
    p_true = 0.196671
    t = np.sort(rng.uniform(0.0, 220.0, 500))
    phase = ((t - 10.0 + 0.5 * p_true) % p_true) - 0.5 * p_true
    y = rng.normal(0.0, 0.025, len(t))
    y[np.abs(phase) <= 0.010] += 1.25
    is_g = rng.random(len(t)) < 0.45
    is_r = ~is_g
    pk, _, _, _, _, _, _, _, nflk, _, div_k = hm.resolve_bls_submultiple_period(
        t, y, is_g, is_r, 0.025, 2.0 * p_true, 10.0, 0.020, max_k=8
    )
    assert div_k == 2
    assert abs(pk - p_true) / p_true < 0.01
    assert nflk == 0


def test_compute_longp_permutation_fap_bounds_and_determinism():
    rng = np.random.default_rng(123)
    t = np.sort(rng.uniform(0.0, 400.0, 220))
    y = rng.normal(0.0, 0.03, len(t))
    dy = np.full(len(t), 0.03)
    f1, h1 = hm.compute_longp_permutation_fap(t, y, dy, 0.03, 0.015, 3, n_trials=40, seed=42)
    f2, h2 = hm.compute_longp_permutation_fap(t, y, dy, 0.03, 0.015, 3, n_trials=40, seed=42)
    assert f1 == f2 and h1 == h2
    assert 0.0 <= f1 <= 1.0


def test_sanitize_json_strict_rfc8259():
    raw = {"a": float("nan"), "b": float("inf"), "c": np.float64(1.25), "d": np.int64(7), "e": np.bool_(True), "f": [np.nan, 2]}
    clean = hm.sanitize_json(raw)
    txt = json.dumps(clean, allow_nan=False)
    assert json.loads(txt) == {"a": None, "b": None, "c": 1.25, "d": 7, "e": True, "f": [None, 2]}


def test_hmjd_utc_to_bjd_tdb_exactness():
    from astropy.coordinates import EarthLocation, SkyCoord
    from astropy.time import Time
    import astropy.units as u
    ra, dec, mjd_obs = 140.0, 28.0, 59100.25
    loc = EarthLocation.from_geodetic(lon=hm.PALOMAR_LON_DEG * u.deg, lat=hm.PALOMAR_LAT_DEG * u.deg, height=hm.PALOMAR_HEIGHT_M * u.m)
    sc = SkyCoord(ra=ra * u.deg, dec=dec * u.deg, frame="icrs")
    tm = Time(mjd_obs, format="mjd", scale="utc", location=loc)
    hmjd_snad = mjd_obs + float(tm.light_travel_time(sc, kind="heliocentric").to_value(u.day))
    assert abs(hm.hmjd_utc_to_bjd_tdb(hmjd_snad, ra, dec) - hm.mjd_to_bjd_tdb(mjd_obs, ra, dec)) * 86400.0 < 0.01


def test_roche_2x_removed_symmetric_ultrashort_stays_1x():
    """Symmetric 10.34-min AM CVn / ES Cet analog must NOT be blindly doubled to 20.67 min."""
    rng = np.random.default_rng(77)
    p_true = 10.34 / 1440.0
    t = np.sort(rng.uniform(58500.0, 59900.0, 420))
    mag = 16.8 + 0.041 * np.cos(2.0 * np.pi * (t - 58500.0) / p_true) + rng.normal(0.0, 0.015, len(t))
    df = _make_ztf_df(t, mag, np.full(len(t), 0.015))
    m = hm.analyze_hotsd_cand_curve(df, 20.0, -9.0, n_sub_2a=800, n_sub_2b=800, n_sub_2c=800, n_long_bls=1000)
    assert m["is_ellipsoidal_2x"] is False
    assert abs(m["orb_period_d"] - p_true) / p_true < 0.01


def test_mg_locus_gates_reject_luminous_dsct_and_double_wd():
    """Luminous DSCT (M_G=0.91) and faint double-WD (M_G=8.54) must be routed to Bucket 4."""
    base = {
        "halo_class": "CLEAN", "n_ztf_tot": 300, "bp_rp": -0.25, "bprp0": -0.25, "bprp0_source": "GAIA_GSPPHOT",
        "orb_period_d": 0.059, "orb_raw_ls_period_d": 0.0295, "orb_log10_fap": -25.0, "orb_lono_log10_fap": -22.0,
        "orb_amp_mag": 0.03, "orb_dual_agree": True, "orb_outofband_beat_wins": False, "is_ellipsoidal_2x": True,
        "harm_amp1": 0.012, "harm_amp2": 0.030, "harm_snr_a1": 6.5, "chi2_trim_comb": 4.0,
    }
    b_lum, c_lum, _ = hm.classify_hotsd_cand(dict(base, phot_g_mean_mag=15.0, parallax=0.15, parallax_error=0.015, mg_abs=0.91))
    assert b_lum == hm.BUCKET_CONTAMINANT_ALIAS_OR_BLEND and c_lum == "BLIND_NON_HOTSD_LUMINOUS_STAR"
    b_wd, c_wd, _ = hm.classify_hotsd_cand(dict(base, phot_g_mean_mag=18.5, parallax=1.02, parallax_error=0.31, mg_abs=8.54))
    assert b_wd == hm.BUCKET_CONTAMINANT_ALIAS_OR_BLEND and c_wd == "BLIND_NON_HOTSD_WD_LOCUS"


def test_cv_flickering_gate_keeps_detached_hw_vir():
    """Erratic accretion flickering fails CV gate; deep non-flickering HW Vir survives."""
    cv_row = {
        "halo_class": "CLEAN", "n_ztf_tot": 300, "bp_rp": -0.20, "bprp0": -0.20, "bprp0_source": "GAIA_GSPPHOT",
        "max_bright_mag_3rd": 0.32, "chi2_trim_comb": 18.0, "harm_r2": 0.12,
        "orb_period_d": 0.18, "orb_raw_ls_period_d": 0.18, "orb_log10_fap": -20.0, "orb_lono_log10_fap": -18.0,
        "orb_amp_mag": 0.05, "orb_dual_agree": True,
    }
    assert hm.classify_hotsd_cand(cv_row)[1] == "BLIND_FP_CV_OUTBURST_OR_FLICKERING"
    hw_row = {
        "halo_class": "CLEAN", "n_ztf_tot": 300, "bp_rp": -0.20, "bprp0": -0.20, "bprp0_source": "GAIA_GSPPHOT",
        "max_bright_mag_3rd": 0.08, "chi2_trim_comb": 2.5,
        "sub_bls_period_d": 0.145, "sub_bls_dur_min": 14.0, "sub_bls_depth_mag": 0.72, "sub_bls_snr_lono": 25.0,
        "sub_bls_n_flat_core": 0, "sub_bls_n_in": 12, "sub_bls_n_in_g": 6, "sub_bls_n_in_r": 6, "sub_bls_n_nights": 8,
        "sub_bls_near_dip4_frac": 0.90,
    }
    assert hm.classify_hotsd_cand(hw_row)[1] == "BLIND_HW_VIR_SUBDAY_ECLIPSER"


def test_resolve_orbital_diurnal_alias_rescues_czev1431_freq():
    """resolve_orbital_diurnal_alias must recover 5.1693 c/d (near 31/6) from a +1 c/d beat."""
    rng = np.random.default_rng(19)
    f_true = 1.0 / 0.1934485  # 5.16933 c/d
    nights = np.sort(rng.uniform(0.0, 900.0, 420))
    t = np.floor(nights) + rng.normal(0.25, 0.06, len(nights))
    t = np.sort(t)
    y = 0.065 * np.cos(2.0 * np.pi * f_true * t) + rng.normal(0.0, 0.015, len(t))
    dy = np.full_like(y, 0.015)
    p_res, _, _ = hm.resolve_orbital_diurnal_alias(t, y, dy, 1.0 / (f_true + hm.SIDEREAL_FREQ_INV_DAY), max_k_beat=3)
    assert abs(p_res - 0.1934485) / 0.1934485 < 0.002
    assert hm.is_core_diurnal_or_lunar_alias(f_true) is False


def test_reflection_p_cap_and_bucket3_split_and_edge_noise():
    """P = 2.4 d reflection routes to BLIND_PERIODIC_ROTATOR; 1750 s edge noise is rejected."""
    base = {
        "halo_class": "CLEAN", "n_ztf_tot": 300, "bp_rp": -0.25, "bprp0": -0.25, "bprp0_source": "GAIA_GSPPHOT",
        "chi2_trim_comb": 4.0,
    }
    rot_row = dict(
        base, orb_period_d=2.40, orb_raw_ls_period_d=2.40, orb_log10_fap=-45.0, orb_lono_log10_fap=-40.0,
        orb_amp_mag=0.05, orb_dual_agree=True, is_ellipsoidal_2x=False,
    )
    assert hm.classify_hotsd_cand(rot_row) == (hm.BUCKET_SDBV_PULSATOR_OR_ROT, "BLIND_PERIODIC_ROTATOR", "ROT_P=2.40000d_LONOFAP=-40.0")
    g_row = dict(rot_row, orb_period_d=0.1145, orb_raw_ls_period_d=0.1145, orb_amp_mag=0.008)
    assert hm.classify_hotsd_cand(g_row)[1] == "BLIND_SDBV_GMODE_CAND"
    edge_row = dict(
        base, puls_period_s=1750.0, puls_log10_fap=-15.0, puls_lono_log10_fap=-12.0, puls_dual_snr_min=4.5,
    )
    assert hm.classify_hotsd_cand(edge_row)[0] != hm.BUCKET_SDBV_PULSATOR_OR_ROT


def test_trap18_strict_sparse_cutoff_and_cepheid_box_mimic():
    """ng=4 with perm_fap=0.050 (>0.025) is demoted; sinusoidal Cepheid box mimic is vetoed."""
    base_lp = {
        "halo_class": "CLEAN", "n_ztf_tot": 300, "bp_rp": -0.25, "bprp0": -0.25, "bprp0_source": "GAIA_GSPPHOT",
        "long_bls_period_d": 3.7365, "long_bls_dur_min": 18.0, "long_bls_depth_mag": 0.45,
        "long_bls_snr_lono": 26.2, "long_bls_n_flat_core": 0, "long_bls_n_in_g": 2, "long_bls_n_in_r": 2,
        "long_bls_n_nights": 4, "long_bls_near_dip4_frac": 0.80, "long_bls_n_dip5_near": 2,
        "long_bls_perm_fap": 0.050,
    }
    assert hm.classify_hotsd_cand(base_lp)[1] == "BLIND_FP_CHANCE_DIP_ALIGNMENT"
    assert hm.classify_hotsd_cand(dict(base_lp, long_bls_n_nights=5, long_bls_perm_fap=0.050))[1] == "BLIND_LONGP_DETACHED_ECLIPSER"
    assert hm.classify_hotsd_cand(dict(base_lp, long_bls_n_nights=5, long_bls_perm_fap=0.080))[1] == "BLIND_FP_CHANCE_DIP_ALIGNMENT"
    ceph = dict(base_lp, long_bls_perm_fap=0.0, harm_r2=0.78, orb_amp_mag=0.35, long_bls_depth_mag=0.45)
    assert hm.classify_hotsd_cand(ceph)[1] == "BLIND_FP_PULSATOR_BOX_MIMIC"


def test_long_bls_pk_resolved_skips_lunar_wing_veto():
    """Strong P/k-resolved long-P eclipser (VSSP J220820 analog at 1.1197 d) must survive."""
    vssp = {
        "halo_class": "CLEAN", "n_ztf_tot": 250, "bp_rp": -0.17, "bprp0": -0.17, "bprp0_source": "GAIA_GSPPHOT",
        "long_bls_period_d": 1.119666, "long_bls_dur_min": 77.9, "long_bls_depth_mag": 0.774,
        "long_bls_snr_lono": 346.8, "long_bls_n_flat_core": 0, "long_bls_n_in_g": 29, "long_bls_n_in_r": 22,
        "long_bls_n_nights": 42, "long_bls_near_dip4_frac": 0.53, "long_bls_n_dip5_near": 36,
        "long_bls_divisor_k": 2, "long_bls_perm_fap": 0.0,
    }
    bkt, cls, _ = hm.classify_hotsd_cand(vssp)
    assert bkt == hm.BUCKET_HW_VIR_OR_REFLECTION and cls == "BLIND_LONGP_DETACHED_ECLIPSER"
