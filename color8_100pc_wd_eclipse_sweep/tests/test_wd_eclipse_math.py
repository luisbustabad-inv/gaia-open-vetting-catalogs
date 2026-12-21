"""Unit tests for color8_100pc_wd_eclipse_sweep.src.wd_eclipse_math."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from color8_100pc_wd_eclipse_sweep.src.wd_eclipse_math import (
    FINAL_ECLIPSING_OR_DIPPER,
    FINAL_ERUPTIVE_OR_IRREG_WD,
    FINAL_FP_OID_OR_NOISE,
    FINAL_PERIODIC_WD,
    FINAL_QUIET_OR_INSUFF,
    _periods_agree,
    angular_separation_arcsec,
    audit_wd_per_oid,
    classify_bright_halo_contamination,
    classify_color8_final_bucket,
    is_bright_halo_contaminated,
    is_diurnal_alias,
    prepare_per_oid_ztf,
    prepare_unclipped_ztf,
    propagate_ra_dec,
    sweep_single_wd_lightcurve,
    verify_eclipse_monte_carlo,
)


def _sim_ztf_times(n: int = 450, baseline_d: float = 1500.0, seed: int = 10) -> np.ndarray:
    """Generate realistic nightly-sampled ZTF MJD timestamps with diurnal gaps."""
    rng = np.random.default_rng(seed)
    days = np.floor(rng.uniform(0.0, baseline_d, size=n))
    frac = rng.uniform(0.0, 0.25, size=n)
    return np.sort(58200.0 + days + frac)


def test_astrometry_and_diurnal_alias() -> None:
    """Verify spherical separation, PM propagation, and diurnal alias detection."""
    ra2, dec2 = propagate_ra_dec(359.999, 0.0, 3600.0, -3600.0, 57388.5, 57388.5 + 365.25)
    assert 0.0 <= ra2 < 0.01
    assert dec2 == pytest.approx(-0.001, abs=1e-9)
    assert angular_separation_arcsec(359.999, 0.0, ra2, dec2) == pytest.approx(np.hypot(3.6, 3.6), abs=1e-3)
    assert is_diurnal_alias(1.0)
    assert is_diurnal_alias(0.5)
    assert not is_diurnal_alias(1.0 / 0.1432)


def test_prepare_unclipped_ztf_preserves_deep_eclipse() -> None:
    """Verify prepare_unclipped_ztf preserves 2.5 mag eclipses while dropping bad flags and neighbors."""
    t = 59215.0 + np.arange(10, dtype=np.float64)
    rows = []
    for i, mjd in enumerate(t):
        mag = 19.5 if i == 5 else 17.0  # 2.5 mag deep eclipse
        rows.append({"mjd": mjd, "mag": mag, "magerr": 0.03, "catflags": 0, "filtercode": "zr", "ra": 180.0, "dec": 20.0})
    # Bad catflags point and distant neighbor > 2.0" must be dropped
    rows.append({"mjd": 59216.5, "mag": 21.0, "magerr": 0.05, "catflags": 32768, "filtercode": "zr", "ra": 180.0, "dec": 20.0})
    rows.append({"mjd": 59217.5, "mag": 14.0, "magerr": 0.02, "catflags": 0, "filtercode": "zr", "ra": 180.002, "dec": 20.0})
    t_out, y_rel, _, ng, nr, _, med_r = prepare_unclipped_ztf(pd.DataFrame(rows), 180.0, 20.0)
    assert len(t_out) == 10 and ng == 0 and nr == 10
    assert med_r == pytest.approx(17.0)
    assert float(np.max(y_rel)) == pytest.approx(2.5)


def test_narrow_6min_wd_eclipse_detected() -> None:
    """Verify a narrow 6-minute WD eclipse (P = 0.1432 d, dur = 0.004 d) is strongly recovered."""
    t = _sim_ztf_times(n=600, baseline_d=1400.0, seed=42)
    rng = np.random.default_rng(43)
    true_p = 0.1432
    true_dur = 0.004
    t0 = 58200.05
    dphi = np.abs(((t - t0) / true_p + 0.5) % 1.0 - 0.5)
    in_ecl = dphi <= 0.5 * (true_dur / true_p)
    assert int(in_ecl.sum()) >= 8
    y_rel = np.where(in_ecl, 1.2, 0.0) + rng.normal(0.0, 0.03, size=len(t))
    dy = np.full_like(t, 0.03)
    res = sweep_single_wd_lightcurve(t, y_rel, dy, n_g=300, n_r=300)
    assert res["sweep_class"] == "STRONG_ECLIPSE_CANDIDATE"
    ratios = [abs(res["bls_period_d"] / true_p - r) / r for r in (1.0, 2.0, 0.5)]
    assert min(ratios) < 1e-3


def test_periodic_variable_wd_detected() -> None:
    """Verify a sinusoidal rotating/reflection WD (P = 0.312 d) returns PERIODIC_VARIABLE_WD."""
    t = _sim_ztf_times(n=350, baseline_d=1200.0, seed=55)
    rng = np.random.default_rng(56)
    true_p = 0.312
    y_rel = 0.22 * np.sin(2.0 * np.pi * t / true_p) + rng.normal(0.0, 0.03, size=len(t))
    dy = np.full_like(t, 0.03)
    res = sweep_single_wd_lightcurve(t, y_rel, dy, n_g=175, n_r=175)
    assert res["sweep_class"] == "PERIODIC_VARIABLE_WD"
    assert res["ls_fap"] < 1e-6


def test_flat_white_noise_and_insufficient_ztf() -> None:
    """Verify constant noise is classified FLAT_CONSTANT_WD and sparse data INSUFFICIENT_ZTF."""
    t = _sim_ztf_times(n=250, baseline_d=1000.0, seed=65)
    rng = np.random.default_rng(66)
    y_flat = rng.normal(0.0, 0.025, size=len(t))
    dy = np.full_like(t, 0.03)
    assert sweep_single_wd_lightcurve(t, y_flat, dy, 125, 125)["sweep_class"] == "FLAT_CONSTANT_WD"
    assert sweep_single_wd_lightcurve(t[:20], y_flat[:20], dy[:20], 10, 10)["sweep_class"] == "INSUFFICIENT_ZTF"


def test_sparse_deep_dipper_flagged() -> None:
    """Verify >= 3 non-periodic deep dips trigger CANDIDATE_DIPPER_OR_SPARSE_ECLIPSE."""
    t = _sim_ztf_times(n=220, baseline_d=1200.0, seed=75)
    rng = np.random.default_rng(76)
    y = rng.normal(0.0, 0.03, size=len(t))
    # Inject 3 isolated non-periodic deep dips > 0.8 mag on distinct nights.
    for idx in (20, 95, 170):
        y[idx] = 1.1
    res = sweep_single_wd_lightcurve(t, y, np.full_like(t, 0.03), 110, 110)
    assert res["sweep_class"] in ("CANDIDATE_DIPPER_OR_SPARSE_ECLIPSE", "STRONG_ECLIPSE_CANDIDATE")
    assert res["n_deep_dip_nights"] >= 3


def test_verify_eclipse_monte_carlo_synthetic() -> None:
    """Verify Monte Carlo coherence and consistency interval bracket the true eclipse period."""
    rng = np.random.default_rng(91)
    true_p = 0.213456
    t0 = 59000.1
    base_t = 58200.0 + np.sort(rng.uniform(0.0, 1800.0, size=500))
    ph_b = np.abs(((base_t - t0) / true_p + 0.5) % 1.0 - 0.5)
    base_t = base_t[ph_b > 0.03][:320]
    cycles = np.sort(rng.choice(np.arange(0, 8000), size=14, replace=False))
    ecl_t = t0 + cycles * true_p + rng.uniform(-0.002, 0.002, size=14)
    t_all = np.concatenate([base_t, ecl_t])
    y_rel = np.concatenate([rng.normal(0.0, 0.02, size=len(base_t)), rng.uniform(0.9, 1.5, size=14)])
    order = np.argsort(t_all)
    res = verify_eclipse_monte_carlo(t_all[order], y_rel[order], p_cand=true_p + 3e-7, thr=0.35, n_trials=60, seed=7)
    assert res["mc_p_ci_min_d"] <= true_p <= res["mc_p_ci_max_d"]
    assert res["mc_n_base_in_arc"] == 0
    assert res["mc_fap"] < 0.05


def _make_ztf_df_two_oids(
    t1: np.ndarray,
    y1: np.ndarray,
    t2: np.ndarray,
    y2: np.ndarray,
    oid1: int = 1001,
    oid2: int = 1002,
    band: str = "zr",
    magerr: float = 0.025,
) -> pd.DataFrame:
    """Build a synthetic ZTF DR DataFrame spanning two OIDs in the same filter."""
    rows = []
    for mjd, mag in zip(t1, y1):
        rows.append({"oid": oid1, "mjd": mjd, "mag": mag, "magerr": magerr, "catflags": 0, "filtercode": band, "ra": 180.0, "dec": 20.0})
    for mjd, mag in zip(t2, y2):
        rows.append({"oid": oid2, "mjd": mjd, "mag": mag, "magerr": magerr, "catflags": 0, "filtercode": band, "ra": 180.0, "dec": 20.0})
    return pd.DataFrame(rows)


def test_fake_two_oid_offset_rejected() -> None:
    """Verify a 0.60 mag inter-OID zero-point jump is flagged and rejected as FP_OID_OR_NOISE."""
    rng = np.random.default_rng(101)
    t1 = _sim_ztf_times(n=140, baseline_d=1200.0, seed=102)
    t2 = _sim_ztf_times(n=140, baseline_d=1200.0, seed=103)
    df = _make_ztf_df_two_oids(
        t1, 17.00 + rng.normal(0.0, 0.02, size=len(t1)),
        t2, 17.60 + rng.normal(0.0, 0.02, size=len(t2)),
    )
    res = audit_wd_per_oid(df, 180.0, 20.0, raw_sweep_class="STRONG_ECLIPSE_CANDIDATE", n_mc_trials=60, seed=1)
    assert res["max_same_band_oid_offset_mag"] == pytest.approx(0.60, abs=0.05)
    assert res["phot_class"] == "FP_OID_OR_NOISE"
    assert res["fp_reason"] == "OID_ZERO_POINT_OFFSET"


def test_real_eclipse_across_two_offset_oids_recovered() -> None:
    """Verify a real 1.2 mag eclipse across two OIDs with a 0.50 mag zero-point offset is recovered."""
    rng = np.random.default_rng(111)
    true_p = 0.1432
    t0 = 58200.05
    t_all = _sim_ztf_times(n=550, baseline_d=1400.0, seed=112)
    dphi = np.abs(((t_all - t0) / true_p + 0.5) % 1.0 - 0.5)
    in_ecl = dphi <= 0.5 * (0.004 / true_p)
    assert int(in_ecl.sum()) >= 8
    half = len(t_all) // 2
    y1 = 17.00 + np.where(in_ecl[:half], 1.2, 0.0) + rng.normal(0.0, 0.025, size=half)
    y2 = 17.50 + np.where(in_ecl[half:], 1.2, 0.0) + rng.normal(0.0, 0.025, size=len(t_all) - half)
    df = _make_ztf_df_two_oids(t_all[:half], y1, t_all[half:], y2)
    res = audit_wd_per_oid(df, 180.0, 20.0, raw_sweep_class="STRONG_ECLIPSE_CANDIDATE", n_mc_trials=80, seed=2)
    assert res["max_same_band_oid_offset_mag"] == pytest.approx(0.50, abs=0.05)
    assert res["phot_class"] == "ECLIPSE_STRONG"
    ratios = [abs(res["best_period_d"] / true_p - r) / r for r in (1.0, 2.0, 0.5)]
    assert min(ratios) < 1e-3


def test_diurnal_alias_k5_rejected() -> None:
    """Verify k = 5..8 c/d diurnal harmonics (e.g. 0.20 d = 1/5 d) are flagged as aliases."""
    assert is_diurnal_alias(5.0)
    assert is_diurnal_alias(1.0 / 0.1998)
    assert is_diurnal_alias(6.0 * 1.002737909350795)
    assert is_diurnal_alias(8.0)
    assert not is_diurnal_alias(5.37)


def test_all_five_final_buckets_reachable() -> None:
    """Verify classify_color8_final_bucket maps inputs cleanly to all 5 Color #8 labels."""
    assert classify_color8_final_bucket("FLAT_CONSTANT_WD") == FINAL_QUIET_OR_INSUFF
    assert classify_color8_final_bucket("INSUFFICIENT_ZTF") == FINAL_QUIET_OR_INSUFF
    assert classify_color8_final_bucket("STRONG_ECLIPSE_CANDIDATE", "ECLIPSE_STRONG", 0) == FINAL_ECLIPSING_OR_DIPPER
    assert classify_color8_final_bucket("CANDIDATE_DIPPER_OR_SPARSE_ECLIPSE", "DEEP_DIPPER", 0) == FINAL_ECLIPSING_OR_DIPPER
    assert classify_color8_final_bucket("PERIODIC_VARIABLE_WD", "PERIODIC", 0) == FINAL_PERIODIC_WD
    assert classify_color8_final_bucket("OUTBURST_OR_IRREGULAR_WD", "ERUPTIVE_OR_IRREG", 0) == FINAL_ERUPTIVE_OR_IRREG_WD
    assert classify_color8_final_bucket("STRONG_ECLIPSE_CANDIDATE", "ECLIPSE_STRONG", 1) == FINAL_FP_OID_OR_NOISE
    assert classify_color8_final_bucket("PERIODIC_VARIABLE_WD", "FP_OID_OR_NOISE", 0) == FINAL_FP_OID_OR_NOISE
    # Ensure prepare_per_oid_ztf drops orphan OIDs with < 10 epochs when a main OID exists.
    t_main = 59000.0 + np.arange(15, dtype=np.float64)
    df_orphan = _make_ztf_df_two_oids(t_main, np.full(15, 18.0), t_main[:3] + 0.5, np.full(3, 19.5))
    prep = prepare_per_oid_ztf(df_orphan, 180.0, 20.0)
    assert prep["n_r"] == 15 and prep["n_dropped_small_oid"] == 3


def test_bright_halo_and_sirius_like_glare() -> None:
    """Verify all 5 PSF-blend and Sirius-like bright-star halo glare regimes out to 30 arcsec."""
    # Direct PSF blend <= 2.5"
    assert classify_bright_halo_contamination(18.0, 2.0, 19.5) == "GAIA_NEIGHBOR_BLEND_2P5ARC"
    # PSF wing blend 2.5"-6.0" with nb <= wd + 1.0
    assert classify_bright_halo_contamination(18.0, 4.5, 18.8) == "GAIA_WING_BLEND_6ARC"
    assert classify_bright_halo_contamination(18.0, 4.5, 19.8) == "CLEAN"
    # Bright-star glare regimes 6"-12", 12"-20", 20"-30"
    assert classify_bright_halo_contamination(17.5, 9.6, 11.9) == "BRIGHT_STAR_HALO_GLARE_30ARC"
    assert classify_bright_halo_contamination(18.4, 14.1, 8.6) == "BRIGHT_STAR_HALO_GLARE_30ARC"
    assert classify_bright_halo_contamination(18.0, 25.0, 9.8) == "BRIGHT_STAR_HALO_GLARE_30ARC"
    # Isolated faint neighbor at 10" must stay CLEAN
    assert classify_bright_halo_contamination(18.0, 10.0, 18.0) == "CLEAN"
    assert not is_bright_halo_contaminated(18.0, np.array([10.0, 25.0]), np.array([18.0, 13.0]))
    assert is_bright_halo_contaminated(18.0, np.array([10.0, 14.0]), np.array([18.0, 8.5]))
    assert classify_color8_final_bucket("PERIODIC_VARIABLE_WD", "PERIODIC", 0, True) == FINAL_FP_OID_OR_NOISE


def test_sidereal_beat_alias_band_agreement() -> None:
    """Verify exact 1-day/2-day solar and sidereal beat aliases agree across zg and zr."""
    # Real 61.1-min WD (6888046005595865472): P_g=0.042438 d, P_r=0.044324 d (1.0027 c/d beat)
    assert _periods_agree(0.042438, 0.044324)
    assert _periods_agree(0.185960, 0.185960)
    assert _periods_agree(0.100000, 0.200000)
    # Unrelated periods must fail
    assert not _periods_agree(0.042438, 0.663960)
    assert not _periods_agree(0.141659, float("nan"))


def test_heteroscedastic_faint_limit_bias_rejected() -> None:
    """Verify upward noise spikes with shrunk magerr on a faint curve are rejected, not eruptive."""
    rng = np.random.default_rng(202)
    t_g = _sim_ztf_times(n=120, baseline_d=1200.0, seed=203)
    t_r = _sim_ztf_times(n=120, baseline_d=1200.0, seed=204)
    rows = []
    for band, ts, med in (("zg", t_g, 20.1), ("zr", t_r, 19.6)):
        mags = med + rng.normal(0.0, 0.14, size=len(ts))
        errs = np.full(len(ts), 0.16)
        # Inject 2 mild upward spikes (~0.58 mag brighter) with artificially shrunk magerr = 0.08.
        # Under raw per-epoch magerr they look >7 sigma; under baseline-floored error they are ~3.6 sigma!
        for k in (15, 75):
            mags[k] = med - 0.58
            errs[k] = 0.08
        for mjd, mag, err in zip(ts, mags, errs):
            rows.append({"oid": 5001 if band == "zg" else 5002, "mjd": mjd, "mag": mag, "magerr": err, "catflags": 0, "filtercode": band, "ra": 180.0, "dec": 20.0})
    res = audit_wd_per_oid(pd.DataFrame(rows), 180.0, 20.0, raw_sweep_class="OUTBURST_OR_IRREGULAR_WD", n_mc_trials=40, seed=3)
    assert res["n_sig_bright_nights"] == 0
    assert res["phot_class"] == "FP_OID_OR_NOISE"
    assert res["fp_reason"] == "HETEROSCEDASTIC_LIMIT_BIAS"
