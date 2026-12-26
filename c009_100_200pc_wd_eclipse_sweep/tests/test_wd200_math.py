"""Unit tests for c009_100_200pc_wd_eclipse_sweep.src.wd200_math."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from c009_100_200pc_wd_eclipse_sweep.src.wd200_math import (
    FINAL_ECLIPSING_OR_DIPPER,
    FINAL_ERUPTIVE_OR_IRREG_WD,
    FINAL_FP_OID_OR_NOISE,
    FINAL_PERIODIC_WD,
    FINAL_QUIET_OR_INSUFF,
    _periods_agree,
    angular_separation_arcsec,
    audit_wd_per_oid,
    classify_bright_halo_contamination,
    classify_color9_final_bucket,
    compute_trimmed_chi2_red,
    is_bright_halo_contaminated,
    is_diurnal_alias,
    prepare_per_oid_ztf,
    propagate_ra_dec,
)


def _sim_ztf_times(n: int = 450, baseline_d: float = 1500.0, seed: int = 10) -> np.ndarray:
    """Generate realistic nightly-sampled ZTF MJD timestamps with diurnal gaps."""
    rng = np.random.default_rng(seed)
    days = np.floor(rng.uniform(0.0, baseline_d, size=n))
    frac = rng.uniform(0.0, 0.25, size=n)
    return np.sort(58200.0 + days + frac)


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


def test_astrometry_and_diurnal_aliases() -> None:
    """Verify spherical separation, PM propagation, and refined diurnal alias rejection."""
    ra2, dec2 = propagate_ra_dec(359.999, 0.0, 3600.0, -3600.0, 57388.5, 57388.5 + 365.25)
    assert 0.0 <= ra2 < 0.01
    assert dec2 == pytest.approx(-0.001, abs=1e-9)
    assert angular_separation_arcsec(359.999, 0.0, ra2, dec2) == pytest.approx(np.hypot(3.6, 3.6), abs=1e-3)
    assert is_diurnal_alias(1.0)
    assert is_diurnal_alias(1.0 / 0.1998)
    assert is_diurnal_alias(6.0 * 1.002737909350795)
    assert not is_diurnal_alias(1.0 / 0.1432)


def test_flat_and_sparse_fast_exit() -> None:
    """Verify flat constant curves and <40 epoch curves fast-exit cleanly into QUIET_OR_INSUFF."""
    t = _sim_ztf_times(n=200, baseline_d=1200.0, seed=11)
    rng = np.random.default_rng(12)
    df_flat = pd.DataFrame({
        "oid": 1001, "mjd": t, "mag": 18.0 + rng.normal(0.0, 0.02, size=len(t)),
        "magerr": 0.03, "catflags": 0, "filtercode": "zr", "ra": 180.0, "dec": 20.0,
    })
    res_flat = audit_wd_per_oid(df_flat, 180.0, 20.0, n_mc_trials=30, seed=1)
    assert res_flat["phot_class"] == "QUIET_OR_INSUFF"
    assert res_flat["fp_reason"] == "FLAT_CONSTANT_WD"

    res_sparse = audit_wd_per_oid(df_flat.iloc[:20], 180.0, 20.0, n_mc_trials=30, seed=1)
    assert res_sparse["phot_class"] == "QUIET_OR_INSUFF"
    assert res_sparse["fp_reason"] == "INSUFFICIENT_ZTF"


def test_fake_two_oid_offset_rejected() -> None:
    """Verify a 0.60 mag inter-OID zero-point jump is flagged and rejected via fast-exit."""
    rng = np.random.default_rng(101)
    t1 = _sim_ztf_times(n=140, baseline_d=1200.0, seed=102)
    t2 = _sim_ztf_times(n=140, baseline_d=1200.0, seed=103)
    df = _make_ztf_df_two_oids(
        t1, 17.00 + rng.normal(0.0, 0.02, size=len(t1)),
        t2, 17.60 + rng.normal(0.0, 0.02, size=len(t2)),
    )
    res = audit_wd_per_oid(df, 180.0, 20.0, n_mc_trials=40, seed=1)
    assert res["max_same_band_oid_offset_mag"] == pytest.approx(0.60, abs=0.05)
    assert res["phot_class"] == "FP_OID_OR_NOISE"
    assert res["fp_reason"] == "OID_ZERO_POINT_OFFSET"


def test_real_eclipse_across_two_offset_oids_recovered() -> None:
    """Verify a real 6-min, 1.2 mag WD eclipse across two offset OIDs is recovered cleanly."""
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
    res = audit_wd_per_oid(df, 180.0, 20.0, n_mc_trials=80, seed=2)
    assert res["phot_class"] == "ECLIPSE_STRONG"
    ratios = [abs(res["best_period_d"] / true_p - r) / r for r in (1.0, 2.0, 0.5)]
    assert min(ratios) < 1e-3


def test_periodic_dual_band_wd_detected() -> None:
    """Verify a clean dual-band periodic WD is recovered with exact period."""
    rng = np.random.default_rng(141)
    t_g = _sim_ztf_times(n=180, baseline_d=1200.0, seed=142)
    t_r = _sim_ztf_times(n=180, baseline_d=1200.0, seed=143)
    true_p = 0.18596
    df_g = pd.DataFrame({
        "oid": 2001, "mjd": t_g, "mag": 17.0 + 0.06 * np.sin(2.0 * np.pi * t_g / true_p) + rng.normal(0.0, 0.02, len(t_g)),
        "magerr": 0.02, "catflags": 0, "filtercode": "zg", "ra": 180.0, "dec": 20.0,
    })
    df_r = pd.DataFrame({
        "oid": 2002, "mjd": t_r, "mag": 16.9 + 0.06 * np.sin(2.0 * np.pi * t_r / true_p) + rng.normal(0.0, 0.02, len(t_r)),
        "magerr": 0.02, "catflags": 0, "filtercode": "zr", "ra": 180.0, "dec": 20.0,
    })
    res = audit_wd_per_oid(pd.concat([df_g, df_r], ignore_index=True), 180.0, 20.0, n_mc_trials=30, seed=4)
    assert res["phot_class"] == "PERIODIC"
    assert abs(res["best_period_d"] - true_p) / true_p < 1e-3


def test_sidereal_beat_alias_band_agreement() -> None:
    """Verify exact 1-day/2-day solar and sidereal beat aliases agree across zg and zr."""
    assert _periods_agree(0.042438, 0.044324)
    assert _periods_agree(0.185960, 0.185960)
    assert _periods_agree(0.100000, 0.200000)
    assert not _periods_agree(0.042438, 0.663960)


def test_heteroscedastic_faint_limit_bias_rejected() -> None:
    """Verify upward spikes with shrunk magerr on a faint curve are rejected, not eruptive."""
    rng = np.random.default_rng(202)
    t_g = _sim_ztf_times(n=120, baseline_d=1200.0, seed=203)
    t_r = _sim_ztf_times(n=120, baseline_d=1200.0, seed=204)
    rows = []
    for band, ts, med in (("zg", t_g, 20.1), ("zr", t_r, 19.6)):
        mags = med + rng.normal(0.0, 0.14, size=len(ts))
        errs = np.full(len(ts), 0.16)
        for k in (15, 75):
            mags[k] = med - 0.58
            errs[k] = 0.08
        for mjd, mag, err in zip(ts, mags, errs):
            rows.append({"oid": 5001 if band == "zg" else 5002, "mjd": mjd, "mag": mag, "magerr": err, "catflags": 0, "filtercode": band, "ra": 180.0, "dec": 20.0})
    res = audit_wd_per_oid(pd.DataFrame(rows), 180.0, 20.0, n_mc_trials=30, seed=3)
    assert res["n_sig_bright_nights"] == 0
    assert res["phot_class"] == "FP_OID_OR_NOISE"


def test_bright_halo_and_five_buckets() -> None:
    """Verify Sirius-like bright-halo glare regimes and all five final bucket mappings."""
    assert classify_bright_halo_contamination(18.0, 2.0, 19.5) == "GAIA_NEIGHBOR_BLEND_2P5ARC"
    assert classify_bright_halo_contamination(18.0, 4.5, 18.8) == "GAIA_WING_BLEND_6ARC"
    assert classify_bright_halo_contamination(18.4, 14.1, 8.6) == "BRIGHT_STAR_HALO_GLARE_30ARC"
    assert classify_bright_halo_contamination(18.0, 10.0, 18.0) == "CLEAN"
    assert is_bright_halo_contaminated(18.0, np.array([10.0, 14.0]), np.array([18.0, 8.5]))
    assert classify_color9_final_bucket("QUIET_OR_INSUFF") == FINAL_QUIET_OR_INSUFF
    assert classify_color9_final_bucket("ECLIPSE_STRONG", 0, False) == FINAL_ECLIPSING_OR_DIPPER
    assert classify_color9_final_bucket("PERIODIC", 0, False) == FINAL_PERIODIC_WD
    assert classify_color9_final_bucket("ERUPTIVE_OR_IRREG", 0, False) == FINAL_ERUPTIVE_OR_IRREG_WD
    assert classify_color9_final_bucket("PERIODIC", 0, True) == FINAL_FP_OID_OR_NOISE
    # Verify orphan OIDs (< 10 epochs) are dropped when a main OID exists.
    t_main = 59000.0 + np.arange(15, dtype=np.float64)
    prep = prepare_per_oid_ztf(_make_ztf_df_two_oids(t_main, np.full(15, 18.0), t_main[:3] + 0.5, np.full(3, 19.5)), 180.0, 20.0)
    assert prep["n_r"] == 15 and prep["n_dropped_small_oid"] == 3


def test_single_frame_asteroid_glint_rejected() -> None:
    """Verify two single-frame 5.5 mag cosmic-ray/asteroid glints are trimmed and rejected."""
    rng = np.random.default_rng(301)
    t_g = _sim_ztf_times(n=140, baseline_d=1200.0, seed=302)
    t_r = _sim_ztf_times(n=140, baseline_d=1200.0, seed=303)
    rows = []
    for band, ts, oid in (("zg", t_g, 6001), ("zr", t_r, 6002)):
        mags = 20.0 + rng.normal(0.0, 0.08, size=len(ts))
        errs = np.full(len(ts), 0.10)
        # Inject one 5.5 mag bright glint per band (2 total) plus mild dips so eruptive_base triggers.
        mags[10] = 14.5
        for idx in (40, 80, 120):
            mags[idx] = 19.3
        for mjd, mag, err in zip(ts, mags, errs):
            rows.append({"oid": oid, "mjd": mjd, "mag": mag, "magerr": err, "catflags": 0, "filtercode": band, "ra": 180.0, "dec": 20.0})
    df = pd.DataFrame(rows)
    res = audit_wd_per_oid(df, 180.0, 20.0, n_mc_trials=30, seed=9)
    assert res["oid_chi2_red"] > 20.0
    assert res["oid_chi2_red_trim"] < 3.0
    assert res["phot_class"] == "FP_OID_OR_NOISE"
    assert res["fp_reason"] == "SINGLE_FRAME_GLINT_OR_ASTEROID"
    assert compute_trimmed_chi2_red(np.array([0.0, 0.0, 0.0, 0.0, 10.0, 10.0]), np.full(6, 0.1), n_trim=2) == pytest.approx(0.0)


def test_low_amplitude_dual_band_periodic_rescued() -> None:
    """Verify a bright WD with amp_pp=0.048 mag and FAP<1e-12 across both bands is PERIODIC."""
    rng = np.random.default_rng(401)
    t_g = _sim_ztf_times(n=260, baseline_d=1400.0, seed=402)
    t_r = _sim_ztf_times(n=260, baseline_d=1400.0, seed=403)
    true_p = 0.22374
    df_g = pd.DataFrame({
        "oid": 7001, "mjd": t_g, "mag": 16.7 + 0.024 * np.sin(2.0 * np.pi * t_g / true_p) + rng.normal(0.0, 0.016, len(t_g)),
        "magerr": 0.017, "catflags": 0, "filtercode": "zg", "ra": 180.0, "dec": 20.0,
    })
    df_r = pd.DataFrame({
        "oid": 7002, "mjd": t_r, "mag": 16.6 + 0.024 * np.sin(2.0 * np.pi * t_r / true_p) + rng.normal(0.0, 0.016, len(t_r)),
        "magerr": 0.017, "catflags": 0, "filtercode": "zr", "ra": 180.0, "dec": 20.0,
    })
    res = audit_wd_per_oid(pd.concat([df_g, df_r], ignore_index=True), 180.0, 20.0, n_mc_trials=30, seed=11)
    assert res["phot_class"] == "PERIODIC"
    assert abs(res["best_period_d"] - true_p) / true_p < 1e-3


def test_v1_1_unaliased_ls_and_decoupled_classes() -> None:
    """Verify Nyquist-resolved LS alias duel, sparse dipper indeterminate flag, and decoupled signal class."""
    from c009_100_200pc_wd_eclipse_sweep.src.wd200_math import (
        classify_astrophysical_signal_class,
        refine_periodic_wd_unaliased,
        solve_narrow_eclipser_period,
    )

    assert classify_astrophysical_signal_class("ECLIPSE_STRONG") == "CONFIRMED_ECLIPSING_WD"
    assert classify_astrophysical_signal_class("DEEP_DIPPER") == "CANDIDATE_DIPPER_WD"
    assert classify_astrophysical_signal_class("PERIODIC") == "CONFIRMED_PERIODIC_WD"
    assert classify_astrophysical_signal_class("FP_OID_OR_NOISE") == "NONE_OR_ARTIFACT"

    rng = np.random.default_rng(909)
    t = _sim_ztf_times(n=280, baseline_d=1600.0, seed=910)
    true_p = 0.559375
    y = 0.14 * np.sin(2.0 * np.pi * t / true_p) + rng.normal(0.0, 0.02, len(t))
    dy = np.full(len(t), 0.025)
    fc = np.where(np.arange(len(t)) % 2 == 0, "zg", "zr")
    ref = refine_periodic_wd_unaliased(t, y, dy, fc, p_min=0.04, p_max=5.0, samples_per_peak=8)
    assert abs(ref["best_period_d"] - true_p) < 0.001

    p_ind, meth_ind = solve_narrow_eclipser_period(t, np.zeros_like(t), dy, np.zeros(len(t), dtype=bool))
    assert np.isnan(p_ind) and meth_ind == "INDETERMINATE_SPARSE_DIPS"
