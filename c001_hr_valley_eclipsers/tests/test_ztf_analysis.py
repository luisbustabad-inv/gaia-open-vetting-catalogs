"""Unit tests for src/ztf_analysis.py covering LS, BLS sign convention, aliases, and white noise."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import ztf_analysis as za


def _simulate_ztf_times(n_epochs: int = 400, baseline_d: float = 1500.0, seed: int = 7) -> np.ndarray:
    """Generate realistic nightly-cadence observation times with diurnal visibility gaps."""
    rng = np.random.default_rng(seed)
    nights = rng.uniform(0.0, baseline_d, size=n_epochs)
    night_int = np.floor(nights)
    # Observations occur only in a ~5 hour nightly window (creates 1-day aliases)
    hour_frac = rng.uniform(0.0, 0.22, size=n_epochs)
    return np.sort(58200.0 + night_int + hour_frac)


def test_lomb_scargle_sinusoid_with_diurnal_gaps() -> None:
    """Verify non-aliased Lomb-Scargle recovers a synthetic sinusoid under nightly gaps."""
    t = _simulate_ztf_times(n_epochs=350, baseline_d=1200.0, seed=11)
    true_p = 0.17345
    rng = np.random.default_rng(12)
    err = np.full_like(t, 0.03)
    mag = 17.0 + 0.18 * np.sin(2.0 * np.pi * t / true_p) + rng.normal(0.0, err)

    res = za.run_lomb_scargle(t, mag, err)
    assert res["ls_nonalias_fap"] < 1e-10
    rel_err = abs(float(res["ls_nonalias_period"]) - true_p) / true_p
    assert rel_err < 1e-3


def test_bls_narrow_eclipse_in_magnitudes() -> None:
    """Verify BLS recovers period, positive eclipse depth, and SDE in magnitude units."""
    t = _simulate_ztf_times(n_epochs=450, baseline_d=1500.0, seed=21)
    true_p = 0.2345
    true_dur = 0.012
    true_depth = 0.80
    t0 = 58200.1

    phase = np.abs(((t - t0 + 0.5 * true_p) % true_p) - 0.5 * true_p)
    in_eclipse = phase <= (0.5 * true_dur)
    # Ensure at least ~15 epochs fall in eclipse for clean synthetic check
    assert int(in_eclipse.sum()) >= 12

    rng = np.random.default_rng(22)
    err = np.full_like(t, 0.03)
    y_rel = np.where(in_eclipse, true_depth, 0.0) + rng.normal(0.0, err)

    res = za.run_bls_eclipses(t, y_rel, err)
    rec_p = float(res["bls_period"])
    # Check recovery at P, 2P, or P/2, prioritizing exact P
    ratios = [abs(rec_p / true_p - r) / r for r in (1.0, 2.0, 0.5)]
    assert min(ratios) < 1e-3
    assert float(res["bls_depth_mag"]) == pytest.approx(true_depth, abs=0.15)
    assert float(res["bls_sde"]) > 7.0
    assert int(res["bls_n_in_transit"]) >= 10


def test_white_noise_baseline() -> None:
    """Verify pure Gaussian noise yields reduced chi2 near 1 and non-significant LS FAPs."""
    t = _simulate_ztf_times(n_epochs=300, baseline_d=1200.0, seed=31)
    err = np.full_like(t, 0.04)
    faps = []
    for s in (32, 33, 34, 35, 36):
        rng = np.random.default_rng(s)
        mag = 17.5 + rng.normal(0.0, err)
        stats = za.compute_variability_stats(t, mag, err)
        assert 0.7 <= stats["chi2_red"] <= 1.3
        res = za.run_lomb_scargle(t, mag, err)
        fap = float(res["ls_nonalias_fap"])
        assert fap > 1e-3
        faps.append(fap)
    assert float(np.median(faps)) > 0.05


def test_diurnal_alias_detector() -> None:
    """Verify solar/sidereal diurnal alias frequencies are flagged while genuine ones pass."""
    assert za.is_diurnal_alias(1.0)
    assert za.is_diurnal_alias(za.SIDEREAL_FREQ_INV_DAY)
    assert za.is_diurnal_alias(2.0 * za.SIDEREAL_FREQ_INV_DAY)
    assert za.is_diurnal_alias(0.5)
    assert not za.is_diurnal_alias(1.0 / 0.185515)


def test_ztf_mjd_to_bjd_tdb_mid_exposure_offset() -> None:
    """Verify mid-exposure BJD_TDB conversion adds exptime/2 within barycentric LTT tolerance."""
    mjd = np.array([59000.25, 59500.30, 60000.15], dtype=np.float64)
    bjd_start = za.ztf_mjd_to_bjd_tdb_mid(mjd, 0.0, 10.343117, -16.652125)
    bjd_30 = za.ztf_mjd_to_bjd_tdb_mid(mjd, 30.0, 10.343117, -16.652125)
    bjd_300 = za.ztf_mjd_to_bjd_tdb_mid(mjd, 300.0, 10.343117, -16.652125)

    # Earth's orbital velocity (~30 km/s ~ 1e-4 c) changes barycentric LTT by <= 1.5 ms over 15 s
    # and <= 15 ms over 150 s, so mid-exposure BJD_TDB offset matches exptime/2 within 20 ms.
    np.testing.assert_allclose((bjd_30 - bjd_start) * 86400.0, 15.0, atol=0.02)
    np.testing.assert_allclose((bjd_300 - bjd_start) * 86400.0, 150.0, atol=0.02)


def test_refine_eclipse_consistency_interval_synthetic() -> None:
    """Verify zero-baseline consistency interval brackets the true period and eclipse phase."""
    rng = np.random.default_rng(101)
    true_p = 0.213456
    true_dur = 0.008
    t0_true = 59000.1

    base_t = 58200.0 + np.sort(rng.uniform(0.0, 2000.0, size=600))
    ph_b = np.abs(((base_t - t0_true) / true_p + 0.5) % 1.0 - 0.5)
    base_t = base_t[ph_b > 0.03][:400]

    cycles = np.sort(rng.choice(np.arange(0, 9000), size=15, replace=False))
    ecl_t = t0_true + cycles * true_p + rng.uniform(-0.35 * true_dur, 0.35 * true_dur, size=15)

    t_all = np.concatenate([base_t, ecl_t])
    y_rel = np.concatenate([rng.normal(0.0, 0.02, size=len(base_t)), rng.uniform(1.0, 2.0, size=15)])
    order = np.argsort(t_all)
    t_all = t_all[order]
    y_rel = y_rel[order]

    p_init = true_p + 4.0e-7
    res = za.refine_eclipse_consistency_interval(t_all, y_rel, p_init=p_init, t0_init=t0_true, thr=0.40)

    assert res["period_ci_min_d"] <= true_p <= res["period_ci_max_d"]
    assert res["n_baseline_in_core"] == 0
    assert res["n_faint_captured"] == 15
    assert abs(((res["t0_mid"] - t0_true) / true_p + 0.5) % 1.0 - 0.5) < 0.01


def test_c001_v1_2_vsx_oid_and_mc_ul95() -> None:
    """Verify exact integer vsx_oid strings and exact Clopper-Pearson MC UL95 bounds."""
    import pandas as pd
    pg = Path(__file__).resolve().parents[1] / "data" / "processed" / "valley_gold_crossmatched.csv"
    pv = Path(__file__).resolve().parents[1] / "data" / "processed" / "phase3_vetted_eclipsers.csv"
    if not pg.exists() or not pv.exists():
        pytest.skip("Processed CSVs absent in standalone ZIP test")
    dfg = pd.read_csv(pg, dtype=str, keep_default_na=False)
    if "vsx_oid" in dfg.columns:
        vals = [v for v in dfg["vsx_oid"].tolist() if v]
        assert all(v.isdigit() for v in vals), f"Non-integer vsx_oid values found: {vals[:5]}"
    dfv = pd.read_csv(pv, dtype={"source_id": str})
    assert "mc_fap_ul95_onesided" in dfv.columns
    assert "mc_fap_est" in dfv.columns
    k0 = dfv[dfv["mc_n_exceed"] == 0]
    assert len(k0) == 5
    assert float(k0.iloc[0]["mc_fap_est"]) == pytest.approx(1.0 / 501.0, abs=1e-6)
    assert float(k0.iloc[0]["mc_fap_ul95_onesided"]) == pytest.approx(0.005974, abs=1e-4)
