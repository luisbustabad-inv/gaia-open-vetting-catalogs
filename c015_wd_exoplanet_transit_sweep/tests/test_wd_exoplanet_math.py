"""Offline unit tests for Color #15 (1.025-30 d WD exoplanet transit & long-period sweep)."""

from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

SRC_DIR = Path(__file__).resolve().parents[1] / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from wd_exoplanet_math import (
    BUCKET_CAND_TRANSIT_OR_DIPPER,
    BUCKET_FP_ALIAS_SUBHARM_OR_BLEND,
    BUCKET_LONGP_ROTATOR_OR_REFLECTION,
    BUCKET_STRONG_TRANSIT_OR_ECLIPSER,
    analyze_wd_exoplanet_and_long_period,
    angular_sep_arcsec,
    classify_bright_halo_contamination,
    classify_c015_candidate,
    classify_vsx_provenance,
    is_extended_long_period_alias,
    is_long_period_alias,
    propagate_ra_dec,
    sanitize_json,
    vet_candidate_lightcurve,
)


def test_dip_pair_harmonic_bls_recovers_5point_wd1856_exoplanet() -> None:
    """Exact Dip-Pair Harmonic BLS must recover a 5-point WD 1856+534 b-like transit with inflated errors."""
    rng = np.random.default_rng(1856)
    t_bg = 58200.0 + np.sort(rng.uniform(0.0, 2200.0, size=995))
    p_true = 1.4079405
    t0_true = 58778.875
    k_orb = np.array([12, 187, 451, 912, 1320])
    t_tr = t0_true + k_orb * p_true + rng.uniform(-0.002, 0.002, size=5)
    t = np.sort(np.concatenate([t_bg, t_tr]))
    is_tr = np.isin(t, t_tr)
    mag = 16.9 + rng.normal(0.0, 0.025, size=len(t))
    magerr = np.full(len(t), 0.025)
    mag[is_tr] += 0.85
    magerr[is_tr] = 0.25  # inflated in-transit uncertainty (Trap #12!)
    filt = np.where(np.arange(len(t)) % 2 == 0, "zg", "zr")
    df = pd.DataFrame({
        "oid": np.where(filt == "zg", 1, 2),
        "mjd": t, "mag": mag, "magerr": magerr, "catflags": 0, "filtercode": filt,
    })
    res = analyze_wd_exoplanet_and_long_period(df, 284.4, 53.5, 0.0, 0.0, n_bls_periods=15_000)
    assert math.isfinite(res["exo_period_d"])
    assert abs(res["exo_period_d"] - p_true) < 1e-4
    assert res["exo_n_nights"] == 5
    assert res["exo_snr_lono"] > 20.0
    assert res["exo_depth_mag"] > 0.6


def test_dense_bls_recovers_4p25d_detached_wd_eclipser() -> None:
    """Dense log BLS must recover a synthetic 4.25 d detached WD+M eclipser (45 min duration)."""
    rng = np.random.default_rng(42)
    t = 58200.0 + np.sort(rng.uniform(0.0, 1500.0, size=1200))
    p_true = 4.25
    phase = ((t - 58200.0 + 0.5 * p_true) % p_true) - 0.5 * p_true
    in_ecl = np.abs(phase) <= 0.0156  # 45 min total width
    assert int(np.sum(in_ecl)) >= 8
    mag = 17.2 + rng.normal(0.0, 0.025, size=len(t))
    magerr = np.full(len(t), 0.025)
    mag[in_ecl] += 1.2
    magerr[in_ecl] = 0.15
    filt = np.where(np.arange(len(t)) % 2 == 0, "zg", "zr")
    df = pd.DataFrame({
        "oid": np.where(filt == "zg", 10, 20),
        "mjd": t, "mag": mag, "magerr": magerr, "catflags": 0, "filtercode": filt,
    })
    res = analyze_wd_exoplanet_and_long_period(df, 150.0, 30.0, 0.0, 0.0, n_bls_periods=15_000)
    assert math.isfinite(res["bls_period_d"])
    assert abs(res["bls_period_d"] - p_true) < 0.01
    assert res["bls_snr_lono"] > 15.0


def test_rfft_ls_recovers_3p7d_magnetic_rotator_with_dual_agree() -> None:
    """RFFT+LS must recover a synthetic 3.70 d magnetic WD rotator across both zg and zr bands."""
    rng = np.random.default_rng(77)
    t = 58200.0 + np.sort(rng.uniform(0.0, 1500.0, size=600))
    p_true = 3.70
    mag = 16.5 + 0.08 * np.sin(2.0 * np.pi * t / p_true) + rng.normal(0.0, 0.02, size=len(t))
    filt = np.where(np.arange(len(t)) % 2 == 0, "zg", "zr")
    df = pd.DataFrame({
        "oid": np.where(filt == "zg", 5, 6),
        "mjd": t, "mag": mag, "magerr": 0.02, "catflags": 0, "filtercode": filt,
    })
    res = analyze_wd_exoplanet_and_long_period(df, 120.0, 40.0, 0.0, 0.0, n_bls_periods=15_000)
    assert abs(res["ls_period_d"] - p_true) < 0.02
    assert res["ls_log10_fap"] < -10.0
    assert res["ls_dual_agree"] is True


def test_is_long_period_alias_masks_cadence_and_lunar() -> None:
    """Mask 1 d, 2 d, 3 d, lunar 29.53 d, and 14.765 d while preserving real periods."""
    masked_p = np.array([1.0, 2.0, 3.0, 29.530588, 14.765294])
    clean_p = np.array([1.40794, 3.70, 7.123])
    assert bool(np.all(is_long_period_alias(1.0 / masked_p)))
    assert bool(np.all(~is_long_period_alias(1.0 / clean_p)))


def test_multi_oid_offset_and_single_glint_stay_quiet() -> None:
    """A 0.45 mag OID offset plus one deep glitch must yield quiet trimmed chi2 and no exoplanet."""
    rng = np.random.default_rng(13)
    t1 = 58200.0 + np.linspace(0.0, 800.0, 60)
    t2 = 58203.0 + np.linspace(0.0, 800.0, 60)
    m1 = 17.0 + rng.normal(0.0, 0.025, size=60)
    m2 = 17.45 + rng.normal(0.0, 0.025, size=60)
    m1[15] = 20.0  # single faint glitch
    df = pd.DataFrame({
        "oid": [101] * 60 + [102] * 60,
        "mjd": np.concatenate([t1, t2]),
        "mag": np.concatenate([m1, m2]),
        "magerr": 0.025,
        "catflags": 0,
        "filtercode": "zr",
    })
    res = analyze_wd_exoplanet_and_long_period(df, 100.0, 20.0, 0.0, 0.0, n_bls_periods=15_000)
    assert math.isclose(res["max_oid_offset_mag"], 0.45, abs_tol=0.06)
    assert res["n_dip4_nights"] <= 1
    assert res["chi2_trim_comb"] < 2.0
    assert math.isnan(res["exo_period_d"])


def test_propagate_ra_dec_and_angular_sep() -> None:
    """Linear proper-motion propagation and Haversine separation must match analytical offsets."""
    ra1, dec1 = propagate_ra_dec(100.0, 60.0, 1000.0, -500.0, 51544.5, 51544.5 + 365.25)
    assert math.isclose(ra1 - 100.0, (1000.0 / 3_600_000.0) / math.cos(math.radians(60.0)), rel_tol=1e-6)
    assert math.isclose(dec1 - 60.0, -500.0 / 3_600_000.0, rel_tol=1e-6)
    assert math.isclose(angular_sep_arcsec(10.0, 60.0, 10.0 + 2.0 / 3600.0, 60.0), 1.0, rel_tol=1e-4)


def test_empty_ztf_returns_zero_counts() -> None:
    """Empty ZTF table returns zero counts and NaN periods cleanly."""
    res = analyze_wd_exoplanet_and_long_period(pd.DataFrame(), 0.0, 0.0, 0.0, 0.0, n_bls_periods=5000)
    assert res["n_ztf_tot"] == 0
    assert math.isnan(res["bls_period_d"])
    assert math.isnan(res["exo_period_d"])


def test_sanitize_json_strict() -> None:
    """Non-finite floats and numpy scalars convert cleanly to strict RFC-8259 values."""
    out = sanitize_json({"a": np.float64(float("nan")), "b": np.int64(9), "c": [float("inf"), 2.5]})
    assert out == {"a": None, "b": 9, "c": [None, 2.5]}


def test_is_extended_long_period_alias_catches_lunar_and_rational() -> None:
    """Mask 1.07261 d fortnightly lunar beat and rational subharmonics while preserving real periods."""
    masked = np.array([1.07261, 1.0695, 2.4963, 6.986, 7.991])
    clean = np.array([1.26386, 1.40794, 2.10984, 2.84978, 5.38014])
    assert bool(np.all(is_extended_long_period_alias(masked)))
    assert bool(np.all(~is_extended_long_period_alias(clean)))


def test_vet_candidate_lightcurve_rejects_flat_core_contradiction() -> None:
    """Two faint glitches plus two flat 0.00 mag points inside the transit core must be vetoed."""
    rng = np.random.default_rng(101)
    p_true, t0_true = 2.27, 58500.0
    t_bg = 58200.0 + np.sort(rng.uniform(0.0, 1000.0, size=240))
    # Remove any accidental background points inside the core
    ph_bg = ((t_bg - t0_true + 0.5 * p_true) % p_true) - 0.5 * p_true
    t_bg = t_bg[np.abs(ph_bg) > 0.02]
    # Inject 2 dipped points and 2 flat points right at mid-transit!
    t_dips = t0_true + np.array([10, 40]) * p_true
    t_flat = t0_true + np.array([25, 60]) * p_true
    t = np.concatenate([t_bg, t_dips, t_flat])
    mag = 17.5 + rng.normal(0.0, 0.02, size=len(t))
    mag[len(t_bg) : len(t_bg) + 2] += 0.85
    mag[len(t_bg) + 2 :] = 17.5
    order = np.argsort(t)
    df = pd.DataFrame({
        "oid": np.where(np.arange(len(t)) % 2 == 0, 1, 2),
        "mjd": t[order],
        "mag": mag[order],
        "magerr": 0.025,
        "catflags": 0,
        "filtercode": np.where(np.arange(len(t)) % 2 == 0, "zg", "zr"),
    })
    meta = {
        "exo_period_d": p_true, "exo_t0_mjd": t0_true, "exo_dur_min": 14.4,
        "exo_snr_lono": 22.0, "exo_depth_mag": 0.85,
    }
    res = vet_candidate_lightcurve(df, meta)
    assert math.isnan(res["best_tr_period_d"])
    assert res["had_flat_core_contradiction"] is True


def test_vet_candidate_lightcurve_confirms_clean_4night_narrow_transit() -> None:
    """Clean 4-night dual-band 1.85 d narrow transit must pass with zero flat-core points."""
    rng = np.random.default_rng(202)
    p_true, t0_true = 1.85, 58500.0
    t_bg = 58200.0 + np.sort(rng.uniform(0.0, 1000.0, size=300))
    ph_bg = ((t_bg - t0_true + 0.5 * p_true) % p_true) - 0.5 * p_true
    t_bg = t_bg[np.abs(ph_bg) > 0.03]
    t_tr = t0_true + np.array([15, 70, 140, 210]) * p_true
    t = np.concatenate([t_bg, t_tr])
    mag = 17.8 + rng.normal(0.0, 0.02, size=len(t))
    mag[-4:] += 0.65
    filt = np.where(np.arange(len(t)) % 2 == 0, "zg", "zr")
    filt[-4:] = np.array(["zg", "zr", "zg", "zr"])
    order = np.argsort(t)
    df = pd.DataFrame({
        "oid": np.where(filt[order] == "zg", 1, 2),
        "mjd": t[order], "mag": mag[order], "magerr": 0.025,
        "catflags": 0, "filtercode": filt[order],
    })
    meta = {
        "exo_period_d": p_true, "exo_t0_mjd": t0_true, "exo_dur_min": 10.4,
        "exo_snr_lono": 18.0, "exo_depth_mag": 0.65,
    }
    res = vet_candidate_lightcurve(df, meta)
    assert math.isclose(res["best_tr_period_d"], p_true, abs_tol=1e-6)
    assert res["best_tr_n_flat_core"] == 0
    assert res["best_tr_n_real_dip_nights"] == 4
    assert math.isclose(res["best_tr_near_dip4_frac"], 1.0, abs_tol=1e-6)
    assert res["subday_beats_longp"] is False


def test_vet_candidate_lightcurve_flags_subday_subharmonic() -> None:
    """A 1.50 d candidate built from a real 0.30 d eclipser must trigger subday_beats_longp."""
    rng = np.random.default_rng(303)
    p_sub, t0_true = 0.308, 58500.0
    p_alias = 5.0 * p_sub  # 1.54 d subharmonic (off 2/3 rational alias)
    t_bg = 58200.0 + np.sort(rng.uniform(0.0, 600.0, size=400))
    ph_bg = ((t_bg - t0_true + 0.5 * p_sub) % p_sub) - 0.5 * p_sub
    t_bg = t_bg[np.abs(ph_bg) > 0.02]
    # 4 dips at 5x alias AND 4 additional dips at intermediate true 0.30 d phases
    ks = np.array([10, 25, 45, 70, 11, 27, 46, 73])
    t_tr = t0_true + ks * p_sub
    t = np.concatenate([t_bg, t_tr])
    mag = 17.5 + rng.normal(0.0, 0.02, size=len(t))
    mag[-len(t_tr):] += 0.90
    filt = np.where(np.arange(len(t)) % 2 == 0, "zg", "zr")
    filt[-len(t_tr):] = np.array(["zg", "zr"] * 4)
    order = np.argsort(t)
    df = pd.DataFrame({
        "oid": np.where(filt[order] == "zg", 1, 2),
        "mjd": t[order], "mag": mag[order], "magerr": 0.025,
        "catflags": 0, "filtercode": filt[order],
    })
    meta = {
        "exo_period_d": p_alias, "exo_t0_mjd": t0_true, "exo_dur_min": 10.4,
        "exo_snr_lono": 16.0, "exo_depth_mag": 0.90,
    }
    res = vet_candidate_lightcurve(df, meta)
    assert res["subday_beats_longp"] is True
    assert abs(res["subday_best_period_d"] - p_sub) < 0.01


def test_vet_candidate_lightcurve_ls_lono_single_vs_multinight() -> None:
    """LS LONO must confirm a multi-night 2.85 d rotator and reject a 1-night concentration."""
    rng = np.random.default_rng(404)
    t = 58200.0 + np.sort(rng.uniform(0.0, 1200.0, size=360))
    mag = 16.6 + 0.06 * np.sin(2.0 * np.pi * t / 2.85) + rng.normal(0.0, 0.015, size=360)
    filt = np.where(np.arange(360) % 2 == 0, "zg", "zr")
    df_multi = pd.DataFrame({
        "oid": np.where(filt == "zg", 1, 2), "mjd": t, "mag": mag,
        "magerr": 0.018, "catflags": 0, "filtercode": filt,
    })
    res_m = vet_candidate_lightcurve(df_multi, {"ls_period_d": 2.85, "ls_log10_fap": -40.0})
    assert res_m["ls_lono_log10_fap"] < -10.0

    # Single dense night wave + flat multi-year baseline
    t1 = 58800.0 + np.linspace(0.05, 0.30, 220)
    m1 = 16.6 + 0.12 * np.sin(2.0 * np.pi * t1 / 2.85) + rng.normal(0.0, 0.015, size=220)
    t_fl = 58300.0 + np.arange(180, dtype=float) * 5.0
    t_fl = t_fl[np.floor(t_fl) != 58800.0]
    m_fl = 16.6 + rng.normal(0.0, 0.015, size=len(t_fl))
    tt = np.concatenate([t1, t_fl])
    mm = np.concatenate([m1, m_fl])
    ord2 = np.argsort(tt)
    df_1n = pd.DataFrame({
        "oid": np.where(np.arange(len(tt)) % 2 == 0, 1, 2), "mjd": tt[ord2], "mag": mm[ord2],
        "magerr": 0.018, "catflags": 0, "filtercode": np.where(np.arange(len(tt)) % 2 == 0, "zg", "zr"),
    })
    res_1 = vet_candidate_lightcurve(df_1n, {"ls_period_d": 2.85, "ls_log10_fap": -15.0})
    assert res_1["ls_lono_log10_fap"] > -2.0


def test_classify_bright_halo_tiers() -> None:
    """Verify all 4 Trap #5 close-blend and bright-star halo glare tiers."""
    assert classify_bright_halo_contamination(17.0, 1.9, 19.0) == "GAIA_NEIGHBOR_BLEND_2P5ARC"
    assert classify_bright_halo_contamination(17.0, 4.5, 17.5) == "GAIA_WING_BLEND_6ARC"
    assert classify_bright_halo_contamination(18.0, 10.0, 13.5) == "BRIGHT_STAR_HALO_GLARE_30ARC"
    assert classify_bright_halo_contamination(18.0, 18.0, 12.0) == "BRIGHT_STAR_HALO_GLARE_30ARC"
    assert classify_bright_halo_contamination(18.0, 26.0, 10.0) == "BRIGHT_STAR_HALO_GLARE_30ARC"
    assert classify_bright_halo_contamination(17.0, 15.0, 16.5) == "CLEAN"


def test_classify_vsx_provenance_variants() -> None:
    """Verify VSX automated Gaia copy detection vs independent catalog entries."""
    assert classify_vsx_provenance(None) == "NOT_IN_VSX"
    assert classify_vsx_provenance("Gaia DR3 847322662964518528") == "VSX_GAIA_AUTO"
    assert classify_vsx_provenance("Gaia eDR3 123456") == "VSX_GAIA_AUTO"
    assert classify_vsx_provenance("SDSS J000555.90-100213.5") == "VSX_INDEPENDENT"


def _base_c015_row(**overrides: object) -> dict[str, object]:
    """Return a clean baseline candidate row dictionary for classifier unit tests."""
    row: dict[str, object] = {
        "max_bright_mag_3rd": 0.08,
        "prev_c89_bucket": "QUIET_OR_INSUFFICIENT_ZTF_WD",
        "vsx_provenance": "NOT_IN_VSX",
        "vsx_type": "",
        "halo_class": "CLEAN",
        "max_oid_offset_mag": 0.01,
        "best_tr_engine": "EXO",
        "best_tr_period_d": float("nan"),
        "best_tr_lono": float("nan"),
        "best_tr_depth_mag": float("nan"),
        "best_tr_n_flat_core": 0,
        "best_tr_n_real_dip_nights": 0,
        "best_tr_n_real_dip_g": 0,
        "best_tr_n_real_dip_r": 0,
        "best_tr_near_dip4_frac": float("nan"),
        "best_tr_n_dip5_near": 0,
        "c12_bucket": "QUIET_NO_ULTRASHORT_DETECTION",
        "c12_snr_lono": 4.0,
        "c12_ls_fap": -0.5,
        "subday_beats_longp": False,
        "ls_period_d": float("nan"),
        "ls_dual_agree": False,
        "ls_log10_fap": -0.3,
        "ls_lono_log10_fap": -0.3,
        "ls_amp_mag": 0.005,
        "chi2_trim_comb": 1.2,
        "had_flat_core_contradiction": False,
        "had_transit_alias": False,
    }
    row.update(overrides)
    return row


def test_classify_c015_gold_silver_and_rotator() -> None:
    """Verify Gold transit, Silver transit, and Long-Period Rotator buckets."""
    gold = _base_c015_row(
        best_tr_period_d=5.38014, best_tr_lono=16.1, best_tr_depth_mag=0.37,
        best_tr_n_real_dip_nights=3, best_tr_n_real_dip_g=2, best_tr_n_real_dip_r=1,
        best_tr_near_dip4_frac=1.0, best_tr_n_dip5_near=3,
    )
    assert classify_c015_candidate(gold)[0] == BUCKET_STRONG_TRANSIT_OR_ECLIPSER

    silver = _base_c015_row(
        best_tr_period_d=4.1234, best_tr_lono=12.0, best_tr_depth_mag=0.28,
        best_tr_n_real_dip_nights=3, best_tr_n_real_dip_g=1, best_tr_n_real_dip_r=2,
        best_tr_near_dip4_frac=0.40, best_tr_n_dip5_near=1,
    )
    assert classify_c015_candidate(silver)[0] == BUCKET_CAND_TRANSIT_OR_DIPPER

    rot = _base_c015_row(
        ls_period_d=2.84978, ls_dual_agree=True, ls_log10_fap=-261.5,
        ls_lono_log10_fap=-250.0, ls_amp_mag=0.017, chi2_trim_comb=1.94,
    )
    assert classify_c015_candidate(rot)[0] == BUCKET_LONGP_ROTATOR_OR_REFLECTION


def test_classify_c015_rejects_alias_flat_core_subharmonic_cv_and_oid() -> None:
    """Verify all five forensic FP rejection rules."""
    lunar = _base_c015_row(
        ls_period_d=1.07261, ls_dual_agree=True, ls_log10_fap=-15.0,
        ls_lono_log10_fap=-14.0, ls_amp_mag=0.03, chi2_trim_comb=2.0,
    )
    assert classify_c015_candidate(lunar) == (
        BUCKET_FP_ALIAS_SUBHARM_OR_BLEND, "BLIND_FP_LUNAR_OR_RATIONAL_ALIAS", "FORTNIGHTLY_LUNAR_OR_RATIONAL_ALIAS"
    )
    flat_c = _base_c015_row(had_flat_core_contradiction=True)
    assert classify_c015_candidate(flat_c)[2] == "FLAT_CORE_CONTRADICTION"

    subh = _base_c015_row(subday_beats_longp=True, best_tr_period_d=1.50, best_tr_lono=15.0)
    assert classify_c015_candidate(subh)[2] == "SUBDAY_ECLIPSER_SUBHARMONIC"

    cv_mimic = _base_c015_row(max_bright_mag_3rd=1.25)
    assert classify_c015_candidate(cv_mimic)[2] == "OUTBURST_CV_STATE_MIMIC"

    oid_j = _base_c015_row(max_oid_offset_mag=0.35)
    assert classify_c015_candidate(oid_j)[1] == "BLIND_FP_OID_OFFSET"


def test_classify_c015_keeps_blended_vsx_auto_copy_in_fp() -> None:
    """A blended positive control carrying only a VSX_GAIA_AUTO copy stays in FP."""
    blended = _base_c015_row(
        halo_class="GAIA_NEIGHBOR_BLEND_2P5ARC",
        vsx_provenance="VSX_GAIA_AUTO",
        vsx_type="E",
        best_tr_period_d=1.12932,
        best_tr_lono=68.3,
        best_tr_depth_mag=0.90,
        best_tr_n_real_dip_nights=10,
        best_tr_n_real_dip_g=5,
        best_tr_n_real_dip_r=5,
        best_tr_near_dip4_frac=1.0,
        best_tr_n_dip5_near=10,
    )
    fb, bc, _ = classify_c015_candidate(blended)
    assert fb == BUCKET_FP_ALIAS_SUBHARM_OR_BLEND
    assert bc == "BLIND_FP_HALO_OR_BLEND"


def test_outofband_subday_diurnal_beat_impostor_rejected() -> None:
    """A sub-day sinusoid beating into [1.025, 15] d via ZTF nightly cadence must be vetoed."""
    rng = np.random.default_rng(1219)
    nights = np.sort(rng.choice(np.arange(58200, 60300), size=420, replace=False))
    # Simulate realistic ZTF nightly window with seasonal sidereal drift (like SDSS J121929.46+471522.8).
    t = nights.astype(np.float64) + ((-nights * 0.00273790935) % 0.28 - 0.14) + rng.uniform(-0.02, 0.02, size=len(nights))
    p_true = 0.6360
    mag = 17.5 + 0.04 * np.sin(2.0 * np.pi * t / p_true) + rng.normal(0.0, 0.008, size=len(t))
    filt = np.where(np.arange(len(t)) % 2 == 0, "zg", "zr")
    df = pd.DataFrame({
        "oid": np.where(filt == "zg", 10, 20),
        "mjd": t,
        "mag": mag,
        "magerr": np.full(len(t), 0.008),
        "catflags": 0,
        "filtercode": filt,
    })
    meta = analyze_wd_exoplanet_and_long_period(df, 180.0, 20.0, 0.0, 0.0, n_bls_periods=5_000)
    vet = vet_candidate_lightcurve(df, {**meta, "ra": 180.0, "dec": 20.0, "pmra": 0.0, "pmdec": 0.0})
    assert vet["ls_outofband_beat_wins"] is True
    assert abs(vet["ls_true_unaliased_period_d"] - p_true) < 0.005
    fb, bc, rsn = classify_c015_candidate({**meta, **vet, "halo_class": "CLEAN"})
    assert (fb, bc) == (BUCKET_FP_ALIAS_SUBHARM_OR_BLEND, "BLIND_FP_SUBDAY_SUBHARMONIC")
    assert rsn.startswith("SUBDAY_LS_DIURNAL_BEAT_TRUE_P=")


def test_c015_v11_trap18_and_weak_rotator_and_lunar_wings() -> None:
    """v1.1 regression: Trap #18 rejects chance dips, LONO>-15 demotes weak rotators, lunar wings masked."""
    from wd_exoplanet_math import compute_longp_permutation_fap

    assert BUCKET_LONGP_ROTATOR_OR_REFLECTION == "CANDIDATE_LONGP_ROTATOR_OR_REFLECTION"
    assert bool(is_extended_long_period_alias(1.0 / 0.935)) is True
    assert bool(is_extended_long_period_alias(1.0 / (1.0 + 1.0 / 29.530588))) is True

    chance = _base_c015_row(
        best_tr_period_d=5.38014, best_tr_lono=16.1, best_tr_depth_mag=0.37,
        best_tr_n_real_dip_nights=3, best_tr_n_real_dip_g=2, best_tr_n_real_dip_r=1,
        best_tr_near_dip4_frac=1.0, best_tr_n_dip5_near=3, best_tr_perm_fap=0.27,
    )
    assert classify_c015_candidate(chance)[:2] == (BUCKET_FP_ALIAS_SUBHARM_OR_BLEND, "BLIND_FP_CHANCE_DIP_ALIGNMENT")

    weak_rot = _base_c015_row(
        ls_period_d=2.0365, ls_dual_agree=True, ls_log10_fap=-12.0,
        ls_lono_log10_fap=-6.1, ls_amp_mag=0.032, chi2_trim_comb=2.21,
    )
    assert classify_c015_candidate(weak_rot)[:2] == (BUCKET_FP_ALIAS_SUBHARM_OR_BLEND, "BLIND_FP_WEAK_LS_LONO")

    rng = np.random.default_rng(15)
    t = np.sort(rng.uniform(58200.0, 58800.0, 220))
    y = rng.normal(0.0, 0.02, len(t))
    f1, h1 = compute_longp_permutation_fap(t, y, np.full(len(t), 0.02), 0.02, 0.008, 3, n_trials=25, seed=42)
    f2, h2 = compute_longp_permutation_fap(t, y, np.full(len(t), 0.02), 0.02, 0.008, 3, n_trials=25, seed=42)
    assert f1 == f2 and h1 == h2 and 0.0 <= f1 <= 1.0

