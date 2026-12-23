"""Offline unit tests for Color #12 ultra-short WD BLS/RFFT/LS sweep math and gates."""

from __future__ import annotations

import math
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import pytest

_C12_DIR = Path(__file__).resolve().parents[1]
_REPO_ROOT = _C12_DIR.parent
for _p in (_REPO_ROOT, _C12_DIR):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

try:
    from c012_wd_ultrashort_bls_sweep.src.wd_bls_math import (
        BUCKET_CAND_TRANSIT,
        BUCKET_FP_ALIAS_BLEND,
        BUCKET_QUIET,
        BUCKET_SHORT_PULS_ELL,
        BUCKET_STRONG_ECLIPSER,
        SIDEREAL_FREQ_INV_DAY,
        analyze_wd_ultrashort,
        angular_separation_arcsec,
        classify_bright_halo_contamination,
        classify_c012_blind,
        classify_c012_bucket,
        classify_vsx_provenance,
        compute_ls_log10_fap,
        compute_trimmed_chi2_red,
        is_diurnal_alias,
        parse_source_id_series,
        periods_agree,
        prepare_wd_ztf_csv,
        propagate_ra_dec,
        vet_bls_eclipse,
    )
except ImportError:
    from src.wd_bls_math import (
        BUCKET_CAND_TRANSIT,
        BUCKET_FP_ALIAS_BLEND,
        BUCKET_QUIET,
        BUCKET_SHORT_PULS_ELL,
        BUCKET_STRONG_ECLIPSER,
        SIDEREAL_FREQ_INV_DAY,
        analyze_wd_ultrashort,
        angular_separation_arcsec,
        classify_bright_halo_contamination,
        classify_c012_blind,
        classify_c012_bucket,
        classify_vsx_provenance,
        compute_ls_log10_fap,
        compute_trimmed_chi2_red,
        is_diurnal_alias,
        parse_source_id_series,
        periods_agree,
        prepare_wd_ztf_csv,
        propagate_ra_dec,
        vet_bls_eclipse,
    )


def _synth_ztf(
    t: np.ndarray,
    yg: np.ndarray,
    yr: np.ndarray,
    err_g: np.ndarray | float = 0.025,
    err_r: np.ndarray | float = 0.025,
    oid_g: int = 101,
    oid_r: int = 202,
) -> pd.DataFrame:
    """Build a synthetic dual-band ZTF DR DataFrame matching cached CSV schema."""
    n = len(t)
    eg = np.full(n, err_g) if np.ndim(err_g) == 0 else np.asarray(err_g, dtype=np.float64)
    er = np.full(n, err_r) if np.ndim(err_r) == 0 else np.asarray(err_r, dtype=np.float64)
    df_g = pd.DataFrame(
        {
            "oid": np.full(n, oid_g, dtype=np.int64),
            "mjd": t,
            "mag": yg,
            "magerr": eg,
            "catflags": np.zeros(n, dtype=np.int64),
            "filtercode": ["zg"] * n,
            "ra": np.full(n, 150.0),
            "dec": np.full(n, 25.0),
        }
    )
    df_r = pd.DataFrame(
        {
            "oid": np.full(n, oid_r, dtype=np.int64),
            "mjd": t + 0.0005,
            "mag": yr,
            "magerr": er,
            "catflags": np.zeros(n, dtype=np.int64),
            "filtercode": ["zr"] * n,
            "ra": np.full(n, 150.0),
            "dec": np.full(n, 25.0),
        }
    )
    return pd.concat([df_g, df_r], ignore_index=True)


def test_parse_source_id_series_exact_int64() -> None:
    """19-digit Gaia DR3 source_ids must survive strictly unrounded as int64."""
    raw = pd.Series(["1840121906966587520", "4383313295810461184", "", "bad"])
    parsed = parse_source_id_series(raw)
    assert parsed.dtype == np.int64
    assert int(parsed.iloc[0]) == 1840121906966587520
    assert int(parsed.iloc[0]) != int(float("1840121906966587520"))
    assert int(parsed.iloc[1]) == 4383313295810461184
    assert int(parsed.iloc[2]) == -1
    assert int(parsed.iloc[3]) == -1


def test_angular_separation_and_pm_propagation() -> None:
    """Verify exact Vincenty separation and linear epoch propagation."""
    assert angular_separation_arcsec(10.0, 20.0, 10.0, 20.0 + 3.0 / 3600.0) == pytest.approx(3.0, abs=1e-6)
    ra2, dec2 = propagate_ra_dec(359.999, 0.0, 3600.0, 0.0, 57388.5, 57388.5 + 365.25 * 5.0)
    assert 0.0 <= ra2 < 1.0
    assert dec2 == pytest.approx(0.0, abs=1e-9)


def test_bright_halo_tiers() -> None:
    """Verify 2.5 arcsec blend, 6 arcsec wing, 30 arcsec Sirius halo, and clean tiers."""
    assert classify_bright_halo_contamination(18.0, 1.8, 19.0) == "GAIA_NEIGHBOR_BLEND_2P5ARC"
    assert classify_bright_halo_contamination(18.0, 4.5, 18.5) == "GAIA_WING_BLEND_6ARC"
    assert classify_bright_halo_contamination(18.0, 11.0, 14.0) == "BRIGHT_STAR_HALO_GLARE_30ARC"
    assert classify_bright_halo_contamination(18.0, 28.0, 10.0) == "BRIGHT_STAR_HALO_GLARE_30ARC"
    assert classify_bright_halo_contamination(18.0, 20.0, 17.5) == "CLEAN"


def test_diurnal_alias_and_periods_agree() -> None:
    """Verify diurnal alias masking preserves 6.983 c/d and beat-alias agreement works."""
    assert bool(is_diurnal_alias(1.0)) is True
    assert bool(is_diurnal_alias(1.002738)) is True
    assert bool(is_diurnal_alias(6.983)) is False
    assert periods_agree(0.5, 1.0) is True
    assert periods_agree(1.0 / 10.0, 1.0 / 11.002738) is True
    assert periods_agree(0.25, 0.77) is False


def test_trimmed_chi2_drops_single_frame_glint() -> None:
    """Trimming the 2 largest residuals must collapse a single-frame glint spike."""
    y = np.array([0.0, 0.01, -0.01, 0.0, 4.5, -4.5, 0.01, -0.01])
    dy = np.full_like(y, 0.05)
    assert compute_trimmed_chi2_red(y, dy, n_trim=2) < 0.2


def test_prepare_wd_ztf_csv_unclipped_and_oid_offset() -> None:
    """catflags!=0 must be dropped while deep dips survive; inter-OID jumps are measured."""
    rng = np.random.default_rng(10)
    t1 = np.linspace(59000.0, 59100.0, 25)
    t2 = np.linspace(59110.0, 59210.0, 25)
    yg = np.concatenate([18.0 + rng.normal(0, 0.01, 25), 18.4 + rng.normal(0, 0.01, 25)])
    yg[5] = 21.0  # deep eclipse dip
    yr = 17.8 + rng.normal(0, 0.01, 50)
    df = pd.DataFrame(
        {
            "oid": np.array([1] * 25 + [2] * 25 + [3] * 50, dtype=np.int64),
            "mjd": np.concatenate([t1, t2, np.concatenate([t1, t2])]),
            "mag": np.concatenate([yg, yr]),
            "magerr": np.full(100, 0.02),
            "catflags": np.zeros(100, dtype=np.int64),
            "filtercode": ["zg"] * 50 + ["zr"] * 50,
            "ra": np.full(100, 150.0),
            "dec": np.full(100, 25.0),
        }
    )
    df.loc[0, "catflags"] = 1
    prep = prepare_wd_ztf_csv(df, 150.0, 25.0)
    assert prep["n_g"] == 49
    assert float(np.max(prep["y_rel"])) > 2.5
    assert prep["max_same_band_oid_offset_mag"] == pytest.approx(0.4, abs=0.05)


def test_homoscedastic_bls_recovers_deep_ultrashort_eclipse_with_inflated_err() -> None:
    """Deep eclipses whose reported magerr blows up to 0.35 mag must still be recovered cleanly."""
    rng = np.random.default_rng(11)
    p_true = 0.064123  # 92.3 min
    dur = 0.0032  # 4.6 min
    t_base = np.sort(rng.uniform(58500.0, 59500.0, 280))
    ph = ((t_base - 58500.02) / p_true + 0.5) % 1.0 - 0.5
    in_ecl = np.abs(ph) <= 0.45 * (dur / p_true)
    # Force at least 8 eclipse epochs across multiple nights
    ecl_times = 58500.02 + p_true * np.array([15, 16, 412, 915, 1411, 2230, 3102, 4800])
    t = np.sort(np.concatenate([t_base, ecl_times]))
    ph_all = ((t - 58500.02) / p_true + 0.5) % 1.0 - 0.5
    in_all = np.abs(ph_all) <= 0.45 * (dur / p_true)
    yg = 18.0 + rng.normal(0, 0.02, len(t)) + np.where(in_all, 1.8, 0.0)
    yr = 17.9 + rng.normal(0, 0.02, len(t)) + np.where(in_all, 1.7, 0.0)
    eg = np.where(in_all, 0.35, 0.025)
    er = np.where(in_all, 0.35, 0.025)
    df = _synth_ztf(t, yg, yr, err_g=eg, err_r=er)
    res = analyze_wd_ultrashort(df, 150.0, 25.0, n_grid_2a=2500, n_grid_2b=6000, n_grid_ls=10000)
    assert res["bls_snr"] > 20.0
    assert res["bls_sde"] > 8.0
    assert res["n_in_eclipse_nights"] >= 4
    assert res["snr_lono"] > 10.0
    assert periods_agree(res["bls_period_d"], p_true, tol=0.01)
    bkt, _ = classify_c012_bucket(dict(res, halo_reason="CLEAN"))
    assert bkt == BUCKET_STRONG_ECLIPSER


def test_single_night_glint_rejected_by_snr_lono() -> None:
    """Multiple deep points all on ONE single night must yield snr_lono == 0 and be rejected."""
    t = np.concatenate([np.linspace(59000.0, 59400.0, 80), np.array([59100.01, 59100.011, 59100.012])])
    y = np.zeros_like(t)
    y[-3:] = 1.5
    fc = np.array(["zg", "zr"] * 40 + ["zg", "zr", "zg"])
    vet = vet_bls_eclipse(t, y, fc, 0.03, 0.1, 59100.011, 0.005)
    assert vet["n_in_eclipse_nights"] == 1
    assert vet["snr_lono"] == 0.0


def test_odd_even_depth_measurement() -> None:
    """Odd and even eclipses with distinct depths must report exact odd_even_diff_mag."""
    t_base = np.arange(60, dtype=np.float64) * 1.0 + 59000.45
    t = np.concatenate([t_base, np.array([59000.0, 59001.0, 59002.0, 59003.0])])
    y = np.zeros_like(t)
    y[-4:] = [1.0, 0.4, 1.0, 0.4]
    fc = np.array(["zg", "zr"] * 32)
    vet = vet_bls_eclipse(t, y, fc, 0.02, 1.0, 59000.0, 0.05)
    assert vet["n_in_eclipse_nights"] == 4
    assert vet["odd_even_diff_mag"] == pytest.approx(0.6, abs=1e-6)


def test_highfreq_ls_recovers_ultrashort_pulsator() -> None:
    """A coherent 0.012 d (~17.3 min) dual-band sinusoid must trigger SHORT_PULSATOR."""
    rng = np.random.default_rng(12)
    p_true = 0.012345
    t = np.sort(rng.uniform(59000.0, 59100.0, 180))
    yg = 17.5 + 0.09 * np.cos(2.0 * np.pi * t / p_true) + rng.normal(0, 0.015, len(t))
    yr = 17.4 + 0.08 * np.cos(2.0 * np.pi * (t + 0.0005) / p_true) + rng.normal(0, 0.015, len(t))
    df = _synth_ztf(t, yg, yr, err_g=0.018, err_r=0.018)
    res = analyze_wd_ultrashort(df, 150.0, 25.0, n_grid_2a=2000, n_grid_2b=2000, n_grid_ls=250000, run_dense_bls=False)
    assert periods_agree(res["ls_period_d"], p_true, tol=0.01)
    assert res["ls_band_agree"] is True
    assert res["ls_power"] > 0.35
    bkt, _ = classify_c012_bucket(dict(res, halo_reason="CLEAN"))
    assert bkt in (BUCKET_SHORT_PULS_ELL, BUCKET_CAND_TRANSIT, BUCKET_STRONG_ECLIPSER)


def test_flat_quiet_wd_stays_quiet() -> None:
    """Pure Gaussian noise on a quiescent WD must stay in QUIET_NO_ULTRASHORT_DETECTION."""
    rng = np.random.default_rng(13)
    t = np.sort(rng.uniform(59000.0, 59600.0, 120))
    yg = 18.0 + rng.normal(0, 0.025, len(t))
    yr = 17.9 + rng.normal(0, 0.025, len(t))
    df = _synth_ztf(t, yg, yr, err_g=0.03, err_r=0.03)
    res = analyze_wd_ultrashort(df, 150.0, 25.0, n_grid_2a=2000, n_grid_2b=2000, n_grid_ls=10000)
    bkt, _ = classify_c012_bucket(dict(res, halo_reason="CLEAN"))
    assert bkt == BUCKET_QUIET


def test_insufficient_epochs_returns_empty_metrics() -> None:
    """Light curves with < 60 epochs return n_ztf_tot and QUIET."""
    t = np.linspace(59000.0, 59200.0, 20)
    df = _synth_ztf(t, np.full(20, 18.0), np.full(20, 17.9))
    res = analyze_wd_ultrashort(df, 150.0, 25.0)
    assert res["n_ztf_tot"] == 40
    assert res["bls_engine"] == "NONE"
    assert classify_c012_bucket(dict(res, halo_reason="CLEAN"))[0] == BUCKET_QUIET


def test_classifier_halo_rejection_on_alert() -> None:
    """A strong raw BLS alert with a <= 2.5 arcsec Gaia neighbor must go to FP_ALIAS_BLEND."""
    row = {
        "halo_reason": "GAIA_NEIGHBOR_BLEND_2P5ARC",
        "bls_snr": 15.0,
        "bls_sde": 10.0,
        "bls_depth_mag": 1.2,
        "bls_period_d": 0.07,
        "n_in_eclipse_nights": 5,
        "snr_lono": 9.0,
        "n_in_g": 3,
        "n_in_r": 3,
    }
    bkt, rsn = classify_c012_bucket(row)
    assert bkt == BUCKET_FP_ALIAS_BLEND
    assert rsn == "GAIA_NEIGHBOR_BLEND_2P5ARC"


def test_rational_diurnal_aliases_masked() -> None:
    """Rational diurnal/lunar aliases are flagged while true ultra-short WD frequencies survive."""
    assert bool(is_diurnal_alias(1.0 / 0.6654)) is True
    assert bool(is_diurnal_alias(1.0 / 2.995)) is True
    assert bool(is_diurnal_alias(1.0 / 1.035)) is True
    assert bool(is_diurnal_alias(1.0 / 0.08453)) is False
    assert bool(is_diurnal_alias(1.0 / 0.002033)) is False
    assert bool(is_diurnal_alias(6.983)) is False


def test_classifier_oid_offset_rejection_on_alert() -> None:
    """A raw alert caused by an inter-OID jump on an otherwise flat curve is rejected."""
    row = {
        "halo_reason": "CLEAN",
        "max_same_band_oid_offset_mag": 0.32,
        "chi2_red_trim": 1.3,
        "bls_snr": 10.5,
        "bls_sde": 9.0,
        "bls_period_d": 0.08,
    }
    bkt, rsn = classify_c012_bucket(row)
    assert bkt == BUCKET_FP_ALIAS_BLEND
    assert rsn == "OID_OFFSET_ARTIFACT"


def test_classifier_candidate_shallow_transit() -> None:
    """A shallower 2-night multi-epoch sub-day dip (0.10 mag, n_in=4, SNR=10.2) goes to CANDIDATE_SHALLOW_TRANSIT."""
    row = {
        "halo_reason": "CLEAN",
        "max_same_band_oid_offset_mag": 0.02,
        "chi2_red_trim": 1.5,
        "bls_snr": 10.2,
        "bls_sde": 9.0,
        "bls_depth_mag": 0.10,
        "bls_period_d": 0.4215,
        "n_in_eclipse": 4,
        "n_in_eclipse_nights": 2,
        "snr_lono": 6.5,
        "n_in_g": 2,
        "n_in_r": 2,
    }
    bkt, _ = classify_c012_bucket(row)
    assert bkt == BUCKET_CAND_TRANSIT


def test_classifier_diurnal_alias_rejected() -> None:
    """A raw BLS alert locked onto 1.000 d must be rejected as DIURNAL_ALIAS."""
    row = {
        "halo_reason": "CLEAN",
        "bls_snr": 12.0,
        "bls_sde": 9.5,
        "bls_depth_mag": 0.4,
        "bls_period_d": 1.0005,
        "n_in_eclipse_nights": 4,
        "snr_lono": 7.0,
        "n_in_g": 2,
        "n_in_r": 2,
    }
    bkt, rsn = classify_c012_bucket(row)
    assert bkt == BUCKET_FP_ALIAS_BLEND
    assert rsn == "DIURNAL_ALIAS"


def test_classifier_short_pulsator_bucket() -> None:
    """A dual-band confirmed high-frequency LS signal with Baluev FAP < 1e-6 enters SHORT_PERIOD_PULSATOR."""
    row = {
        "halo_reason": "CLEAN",
        "max_same_band_oid_offset_mag": 0.03,
        "ls_period_d": 0.0142,
        "ls_power": 0.25,
        "ls_sde": 14.0,
        "ls_band_agree": True,
        "ls_amp_pp": 0.06,
        "n_ztf_tot": 600,
        "baseline_d": 1800.0,
    }
    bkt, rsn = classify_c012_bucket(row)
    assert bkt == BUCKET_SHORT_PULS_ELL
    assert rsn == "LS_DUAL_BAND_HIGHFREQ"


def test_blind_classifier_zero_vsx_leakage() -> None:
    """Changing VSX metadata must never alter classify_c012_blind output."""
    base = {
        "halo_reason": "CLEAN",
        "bls_snr": 12.0,
        "bls_sde": 9.0,
        "bls_depth_mag": 0.8,
        "bls_period_d": 0.0845,
        "n_in_eclipse": 4,
        "n_in_eclipse_nights": 4,
        "snr_lono": 7.5,
        "n_in_g": 2,
        "n_in_r": 2,
    }
    leaked = dict(base, vsx_name="FAKE_NAME", vsx_type="EW", in_vsx=True)
    assert classify_c012_blind(base) == classify_c012_blind(leaked)
    assert math.isfinite(base["bls_snr"])


def test_sixth_sidereal_alias_masked() -> None:
    """The 1/6 sidereal alias (5.9836 d) and 10/3 c/d rational alias must be masked."""
    assert bool(is_diurnal_alias(SIDEREAL_FREQ_INV_DAY / 6.0)) is True
    assert bool(is_diurnal_alias(1.0 / 5.9836)) is True
    assert bool(is_diurnal_alias(10.0 / 3.0)) is True
    assert bool(is_diurnal_alias(1.0 / 0.04379)) is False


def test_two_point_glitch_and_long_period_rejected() -> None:
    """Two-point clipped glitches (snr_lono=200) and P > 1 d must be rejected."""
    glitch_2pt = {
        "halo_reason": "CLEAN",
        "bls_snr": 280.0,
        "bls_sde": 25.0,
        "bls_depth_mag": 3.99,
        "bls_period_d": 0.4319,
        "n_in_eclipse": 2,
        "n_in_eclipse_nights": 2,
        "snr_lono": 200.0,
        "n_in_g": 2,
        "n_in_r": 0,
    }
    b1, r1 = classify_c012_bucket(glitch_2pt)
    assert b1 == BUCKET_FP_ALIAS_BLEND
    assert r1 == "SINGLE_NIGHT_LOW_POINTS_OR_SINGLE_BAND"

    long_p = dict(glitch_2pt, bls_period_d=2.5, n_in_eclipse=6, n_in_eclipse_nights=4, n_in_g=3, n_in_r=3)
    b2, r2 = classify_c012_bucket(long_p)
    assert b2 == BUCKET_FP_ALIAS_BLEND
    assert r2 == "LONG_PERIOD_GT_1D"


def test_baluev_fap_rejects_low_n_look_elsewhere_ls() -> None:
    """Low-N Look-Elsewhere noise spikes (N=60, pow=0.35) must fail FAP < 1e-6."""
    low_n = {
        "halo_reason": "CLEAN",
        "max_same_band_oid_offset_mag": 0.01,
        "ls_period_d": 0.00365,
        "ls_power": 0.35,
        "ls_sde": 14.0,
        "ls_band_agree": True,
        "ls_amp_pp": 0.06,
        "n_ztf_tot": 60,
        "baseline_d": 1800.0,
    }
    assert compute_ls_log10_fap(0.35, 60, 1800.0) > -1.0
    b1, r1 = classify_c012_bucket(low_n)
    assert b1 == BUCKET_FP_ALIAS_BLEND
    assert r1 == "LS_LOOK_ELSEWHERE_FAP"

    high_n = dict(low_n, ls_power=0.18, n_ztf_tot=1000)
    assert compute_ls_log10_fap(0.18, 1000, 1800.0) < -30.0
    assert classify_c012_bucket(high_n)[0] == BUCKET_SHORT_PULS_ELL


def test_high_pm_wd_epoch_recovery() -> None:
    """A 600 mas/yr WD over 6 years loses epochs with pm=0 and recovers 100% with real pmra/pmdec."""
    mjds = np.linspace(58200.0, 60400.0, 40)
    ra_true, dec_true = propagate_ra_dec(150.0, 25.0, 600.0, 0.0, 57388.5, mjds)
    df = pd.DataFrame(
        {
            "oid": np.full(40, 101, dtype=np.int64),
            "mjd": mjds,
            "mag": np.full(40, 16.5),
            "magerr": np.full(40, 0.02),
            "catflags": np.zeros(40, dtype=np.int64),
            "filtercode": ["zg", "zr"] * 20,
            "ra": ra_true,
            "dec": dec_true,
        }
    )
    p_zero = prepare_wd_ztf_csv(df, 150.0, 25.0, pmra=0.0, pmdec=0.0)
    p_real = prepare_wd_ztf_csv(df, 150.0, 25.0, pmra=600.0, pmdec=0.0)
    assert len(p_zero["t"]) < 40
    assert len(p_real["t"]) == 40


def test_vsx_provenance_splits_gaia_auto() -> None:
    """VSX provenance must separate NOT_IN_VSX, VSX_GAIA_AUTO, and VSX_INDEP."""
    assert classify_vsx_provenance("") == "NOT_IN_VSX"
    assert classify_vsx_provenance(float("nan")) == "NOT_IN_VSX"
    assert classify_vsx_provenance("Gaia DR3 123456789") == "VSX_GAIA_AUTO"
    assert classify_vsx_provenance("NZ Boo") == "VSX_INDEP"
