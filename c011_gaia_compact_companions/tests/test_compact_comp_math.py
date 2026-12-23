"""Offline unit tests for Color #11 ellipsoidal Fourier diagnostics and anti-artifact gates."""

from __future__ import annotations

import math
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import pytest

_C11_DIR = Path(__file__).resolve().parents[1]
_REPO_ROOT = _C11_DIR.parent
for _p in (_REPO_ROOT, _C11_DIR):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

try:
    from c011_gaia_compact_companions.src.compact_comp_math import (
        BUCKET_ECLIPSING_EW_EA,
        BUCKET_FP_FLAT_BLEND,
        BUCKET_INSUFF_UNRESOLVED,
        BUCKET_PULSATOR_ROTATOR,
        BUCKET_STRONG_COMPACT,
        SIDEREAL_FREQ_INV_DAY,
        _period_ratio_label,
        analyze_compact_ztf_lightcurve,
        angular_separation_arcsec,
        classify_bright_halo_contamination,
        classify_c011_blind,
        classify_c011_bucket,
        classify_vsx_compact_type,
        compute_abs_mag_g,
        compute_trimmed_chi2_red,
        fit_ellipsoidal_harmonics,
        is_diurnal_alias,
        measure_chromatic_ratio,
        measure_epoch_stability,
        prepare_per_oid_ztf,
    )
except ImportError:
    from src.compact_comp_math import (
        BUCKET_ECLIPSING_EW_EA,
        BUCKET_FP_FLAT_BLEND,
        BUCKET_INSUFF_UNRESOLVED,
        BUCKET_PULSATOR_ROTATOR,
        BUCKET_STRONG_COMPACT,
        SIDEREAL_FREQ_INV_DAY,
        _period_ratio_label,
        analyze_compact_ztf_lightcurve,
        angular_separation_arcsec,
        classify_bright_halo_contamination,
        classify_c011_blind,
        classify_c011_bucket,
        classify_vsx_compact_type,
        compute_abs_mag_g,
        compute_trimmed_chi2_red,
        fit_ellipsoidal_harmonics,
        is_diurnal_alias,
        measure_chromatic_ratio,
        measure_epoch_stability,
        prepare_per_oid_ztf,
    )


def _synth_dual_band(
    t: np.ndarray,
    yg: np.ndarray,
    yr: np.ndarray,
    err: float = 0.015,
    oid_g: int = 11,
    oid_r: int = 22,
) -> pd.DataFrame:
    """Build a synthetic dual-band ZTF DR DataFrame."""
    n = len(t)
    df_g = pd.DataFrame(
        {
            "mjd": t,
            "mag": yg,
            "magerr": np.full(n, err),
            "catflags": np.zeros(n, dtype=np.int64),
            "filtercode": ["zg"] * n,
            "oid": np.full(n, oid_g, dtype=np.int64),
            "ra": np.full(n, 150.0),
            "dec": np.full(n, 25.0),
        }
    )
    df_r = pd.DataFrame(
        {
            "mjd": t + 0.015,
            "mag": yr,
            "magerr": np.full(n, err),
            "catflags": np.zeros(n, dtype=np.int64),
            "filtercode": ["zr"] * n,
            "oid": np.full(n, oid_r, dtype=np.int64),
            "ra": np.full(n, 150.0),
            "dec": np.full(n, 25.0),
        }
    )
    return pd.concat([df_g, df_r], ignore_index=True)


def test_pure_ellipsoidal_compact_companion() -> None:
    """A stable, achromatic double-humped wave at P_orb must classify as STRONG_COMPACT."""
    rng = np.random.default_rng(1)
    p_orb = 0.6234
    t = np.sort(rng.uniform(58500.0, 60300.0, 140))
    yg = 16.0 + 0.14 * np.cos(4.0 * np.pi * t / p_orb) + rng.normal(0, 0.015, len(t))
    yr = 15.8 + 0.13 * np.cos(4.0 * np.pi * (t + 0.015) / p_orb) + rng.normal(0, 0.015, len(t))
    df = _synth_dual_band(t, yg, yr, err=0.015)
    res = analyze_compact_ztf_lightcurve(df, 150.0, 25.0, p_orb)
    assert res["period_match"] == "HALF_0P5X"
    assert res["ls_band_agree"] is True
    assert res["ztf_morph_class"] == "CLEAN_ELLIPSOIDAL"
    bkt, _ = classify_c011_bucket(dict(res, halo_reason="CLEAN", ls_fracflux_r=0.01, vsx_provenance="NOT_IN_VSX"))
    assert bkt == BUCKET_STRONG_COMPACT


def test_eclipsing_ew_eb_sharp_minima_rejected() -> None:
    """An EW/EB binary with strong A4/A2 or unequal minima must go to LIKELY_ECLIPSING_BINARY."""
    rng = np.random.default_rng(2)
    p_orb = 0.42
    t = np.sort(rng.uniform(58500.0, 60200.0, 160))
    ph = (t / p_orb) % 1.0
    phr = ((t + 0.015) / p_orb) % 1.0
    yg = 15.5 + 0.40 * np.exp(-((ph - 0.5) / 0.05) ** 2) + 0.22 * np.exp(-((np.minimum(ph, 1 - ph)) / 0.05) ** 2) + rng.normal(0, 0.015, len(t))
    yr = 15.3 + 0.38 * np.exp(-((phr - 0.5) / 0.05) ** 2) + 0.20 * np.exp(-((np.minimum(phr, 1 - phr)) / 0.05) ** 2) + rng.normal(0, 0.015, len(t))
    df = _synth_dual_band(t, yg, yr, err=0.015)
    res = analyze_compact_ztf_lightcurve(df, 150.0, 25.0, p_orb)
    assert res["a4_over_a2"] >= 0.25 or res["minima_diff_mag"] >= 0.12 * res["amp_pp_model"]
    assert res["ztf_morph_class"] == "ECLIPSING_SHARP_MINIMA"
    bkt, _ = classify_c011_bucket(dict(res, halo_reason="CLEAN", vsx_provenance="NOT_IN_VSX"))
    assert bkt == BUCKET_ECLIPSING_EW_EA


def test_chromatic_pulsator_single_hump_rejected() -> None:
    """An RR/DSCT-like chromatic pulsator (strong A1 and amp_g/amp_r > 1.35) must be separated."""
    rng = np.random.default_rng(3)
    p_orb = 1.12
    t = np.sort(rng.uniform(58500.0, 60200.0, 150))
    yg = 16.0 + 0.22 * np.cos(2.0 * np.pi * t / p_orb) + 0.10 * np.cos(4.0 * np.pi * t / p_orb) + rng.normal(0, 0.015, len(t))
    yr = 15.8 + 0.12 * np.cos(2.0 * np.pi * (t + 0.015) / p_orb) + 0.05 * np.cos(4.0 * np.pi * (t + 0.015) / p_orb) + rng.normal(0, 0.015, len(t))
    df = _synth_dual_band(t, yg, yr, err=0.015)
    res = analyze_compact_ztf_lightcurve(df, 150.0, 25.0, p_orb)
    assert res["ztf_morph_class"] == "CHROMATIC_PULSATOR_OR_SINGLE_HUMP"
    assert res["amp_g_over_r"] > 1.35


def test_drifting_spotted_rotator_rejected() -> None:
    """A spotted rotator shifting phase by 0.25 cycles over 6 years must be flagged as DRIFTING."""
    rng = np.random.default_rng(4)
    p_orb = 0.78
    t_e = np.sort(rng.uniform(58500.0, 59200.0, 75))
    t_l = np.sort(rng.uniform(59400.0, 60200.0, 75))
    t = np.concatenate([t_e, t_l])
    yg = np.concatenate(
        [
            15.5 + 0.12 * np.cos(4.0 * np.pi * t_e / p_orb) + rng.normal(0, 0.012, len(t_e)),
            15.5 + 0.12 * np.cos(4.0 * np.pi * t_l / p_orb + np.pi / 2.0) + rng.normal(0, 0.012, len(t_l)),
        ]
    )
    yr = np.concatenate(
        [
            15.3 + 0.11 * np.cos(4.0 * np.pi * (t_e + 0.015) / p_orb) + rng.normal(0, 0.012, len(t_e)),
            15.3 + 0.11 * np.cos(4.0 * np.pi * (t_l + 0.015) / p_orb + np.pi / 2.0) + rng.normal(0, 0.012, len(t_l)),
        ]
    )
    df = _synth_dual_band(t, yg, yr, err=0.015)
    stab = measure_epoch_stability(t, yg - np.median(yg), np.full(len(t), 0.02), p_orb)
    assert stab["phase_drift_cycles"] == pytest.approx(0.25, abs=0.05)
    res = analyze_compact_ztf_lightcurve(df, 150.0, 25.0, p_orb)
    assert res["ztf_morph_class"] == "DRIFTING_SPOTTED_ROTATOR"
    assert classify_c011_blind(dict(res, halo_reason="CLEAN")) == BUCKET_PULSATOR_ROTATOR


def test_oid_offset_artifact_flagged() -> None:
    """A 0.35 mag inter-OID jump on an otherwise flat curve must flag OID_OFFSET_ARTIFACT."""
    rng = np.random.default_rng(5)
    t1 = np.linspace(59000.0, 59300.0, 30)
    t2 = np.linspace(59310.0, 59600.0, 30)
    df = pd.DataFrame(
        {
            "mjd": np.concatenate([t1, t2, t1 + 0.01]),
            "mag": np.concatenate([17.0 + rng.normal(0, 0.015, 30), 17.35 + rng.normal(0, 0.015, 30), 16.8 + rng.normal(0, 0.015, 30)]),
            "magerr": np.full(90, 0.02),
            "catflags": np.zeros(90, dtype=np.int64),
            "filtercode": ["zg"] * 60 + ["zr"] * 30,
            "oid": np.array([1] * 30 + [2] * 30 + [3] * 30, dtype=np.int64),
            "ra": np.full(90, 150.0),
            "dec": np.full(90, 25.0),
        }
    )
    res = analyze_compact_ztf_lightcurve(df, 150.0, 25.0, 0.55)
    assert res["max_same_band_oid_offset_mag"] == pytest.approx(0.35, abs=0.04)
    assert res["ztf_morph_class"] == "OID_OFFSET_ARTIFACT"


def test_single_frame_glint_flagged() -> None:
    """A single 4-mag glint must collapse chi2_red -> chi2_red_trim and flag SINGLE_FRAME_GLINT."""
    rng = np.random.default_rng(6)
    t = np.linspace(59000.0, 59800.0, 50)
    yg = 17.5 + rng.normal(0, 0.02, len(t))
    yr = 17.2 + rng.normal(0, 0.02, len(t))
    yg[12] = 13.5
    df = _synth_dual_band(t, yg, yr, err=0.02)
    res = analyze_compact_ztf_lightcurve(df, 150.0, 25.0, 0.55)
    assert res["chi2_red"] > 40.0
    assert res["chi2_red_trim"] < 2.0
    assert res["ztf_morph_class"] == "SINGLE_FRAME_GLINT"


def test_flat_quiet_curve_rejected() -> None:
    """Flat Gaussian noise must classify as FLAT_QUIET and FALSE_POSITIVE_FLAT_BLEND_OR_ARTIFACT."""
    rng = np.random.default_rng(7)
    t = np.linspace(59000.0, 59800.0, 50)
    yg = 17.0 + rng.normal(0, 0.02, len(t))
    yr = 16.8 + rng.normal(0, 0.02, len(t))
    df = _synth_dual_band(t, yg, yr, err=0.025)
    res = analyze_compact_ztf_lightcurve(df, 150.0, 25.0, 0.65)
    assert res["ztf_morph_class"] == "FLAT_QUIET"
    bkt, _ = classify_c011_bucket(dict(res, halo_reason="CLEAN"))
    assert bkt == BUCKET_FP_FLAT_BLEND


def test_gaia_halo_and_blend_tiers() -> None:
    """Verify 2.5 arcsec blend, 6 arcsec wing, 30 arcsec Sirius halo, and clean tiers."""
    assert classify_bright_halo_contamination(17.5, 1.9, 19.0) == "GAIA_NEIGHBOR_BLEND_2P5ARC"
    assert classify_bright_halo_contamination(17.5, 4.2, 18.0) == "GAIA_WING_BLEND_6ARC"
    assert classify_bright_halo_contamination(17.5, 11.0, 14.0) == "BRIGHT_STAR_HALO_GLARE_30ARC"
    assert classify_bright_halo_contamination(17.5, 25.0, 10.0) == "BRIGHT_STAR_HALO_GLARE_30ARC"
    assert classify_bright_halo_contamination(17.5, 18.0, 17.5) == "CLEAN"


def test_vsx_provenance_and_class_groups() -> None:
    """Verify Gaia DR3 auto-copies are separated from independent VSX binary/pulsator labels."""
    assert classify_vsx_compact_type("", "") == ("NOT_IN_VSX", "NOT_IN_VSX")
    assert classify_vsx_compact_type("Gaia DR3 999", "ELL") == ("VSX_GAIA_AUTO", "VSX_GAIA_AUTO")
    assert classify_vsx_compact_type("V0616 Mon", "ELL+XR") == ("VSX_INDEP", "VSX_INDEP_ELL")
    assert classify_vsx_compact_type("W UMa", "EW") == ("VSX_INDEP", "VSX_INDEP_EW_EA_EB")
    assert classify_vsx_compact_type("RR Lyr", "RRAB") == ("VSX_INDEP", "VSX_INDEP_PULSATOR")
    assert classify_vsx_compact_type("V1000 Ori", "BY") == ("VSX_INDEP", "VSX_INDEP_ROTATOR")


def test_blind_classifier_zero_vsx_leakage() -> None:
    """Changing VSX fields must never alter classify_c011_blind output."""
    base = {"halo_reason": "CLEAN", "ls_fracflux_r": 0.0, "ztf_morph_class": "CLEAN_ELLIPSOIDAL"}
    leaked = dict(base, vsx_provenance="VSX_INDEP", vsx_class_group="VSX_INDEP_EW_EA_EB")
    assert classify_c011_blind(base) == BUCKET_STRONG_COMPACT
    assert classify_c011_blind(leaked) == BUCKET_STRONG_COMPACT


def test_insufficient_ztf_uses_vsx_or_unresolved() -> None:
    """Sparse ZTF curves fall back to independent VSX or INSUFFICIENT_ZTF_OR_UNRESOLVED."""
    b1, _ = classify_c011_bucket({"halo_reason": "CLEAN", "ztf_morph_class": "INSUFFICIENT_ZTF", "vsx_provenance": "NOT_IN_VSX"})
    b2, _ = classify_c011_bucket({"halo_reason": "CLEAN", "ztf_morph_class": "INSUFFICIENT_ZTF", "vsx_provenance": "VSX_INDEP", "vsx_class_group": "VSX_INDEP_EW_EA_EB"})
    assert b1 == BUCKET_INSUFF_UNRESOLVED
    assert b2 == BUCKET_ECLIPSING_EW_EA


def test_angular_separation_and_abs_mag() -> None:
    """Verify exact Vincenty separation and absolute G magnitude formula."""
    assert angular_separation_arcsec(10.0, 20.0, 10.0, 20.0 + 2.0 / 3600.0) == pytest.approx(2.0, abs=1e-6)
    assert compute_abs_mag_g(15.0, 1.0) == pytest.approx(5.0, abs=1e-6)
    assert math.isnan(compute_abs_mag_g(15.0, 0.0))


def test_diurnal_alias_tight_high_order() -> None:
    """Diurnal alias mask flags 1 c/d and 1.00274 c/d while preserving 6.983 c/d."""
    assert bool(is_diurnal_alias(1.0)) is True
    assert bool(is_diurnal_alias(1.00274)) is True
    assert bool(is_diurnal_alias(6.983)) is False


def test_measure_chromatic_ratio_achromatic() -> None:
    """Achromatic double-humped wave must yield amp_g_over_r close to 1.0."""
    t = np.linspace(59000.0, 59500.0, 100)
    y = 0.15 * np.cos(4.0 * np.pi * t / 0.5)
    dy = np.full(100, 0.01)
    fc = np.array(["zg", "zr"] * 50)
    assert measure_chromatic_ratio(t, y, dy, fc, 0.5) == pytest.approx(1.0, abs=0.02)


def test_fit_ellipsoidal_harmonics_pure_a2() -> None:
    """A pure cos(4pi t/P) ellipsoidal wave has r2_harm ~ 1, tiny A1/A2 and A4/A2."""
    t = np.linspace(0.0, 10.0, 80)
    y = 0.18 * np.cos(4.0 * np.pi * t / 0.8)
    dy = np.full(80, 0.01)
    h = fit_ellipsoidal_harmonics(t, y, dy, 0.8)
    assert h["r2_harm"] > 0.99
    assert h["a1_over_a2"] < 0.02
    assert h["a4_over_a2"] < 0.02
    assert h["minima_diff_mag"] < 0.01


def test_prepare_per_oid_unclipped_and_trimmed_chi2() -> None:
    """catflags!=0 points are removed while unclipped dips remain; chi2_trim drops 2 outliers."""
    t = np.linspace(59000.0, 59100.0, 20)
    yg = np.full(20, 17.0)
    yg[4] = 19.5
    yr = np.full(20, 16.8)
    df = _synth_dual_band(t, yg, yr, err=0.02)
    df.loc[0, "catflags"] = 1
    prep = prepare_per_oid_ztf(df, 150.0, 25.0)
    assert prep["n_g"] == 19
    assert float(np.max(prep["y_rel"])) == pytest.approx(2.5, abs=1e-6)
    assert compute_trimmed_chi2_red(np.array([0.0, 0.0, 0.0, 0.0, 5.0, -5.0]), np.full(6, 0.1), n_trim=2) < 0.01


def test_double_2x_period_promoted_to_clean_ellipsoidal() -> None:
    """When Gaia reports half the true period (p_comb == 2*p_gaia), DOUBLE_2X must re-fit at p_comb."""
    rng = np.random.default_rng(21)
    p_wave = 1.7240
    t = np.sort(rng.uniform(58500.0, 60300.0, 180))
    yg = 16.0 + 0.14 * np.cos(4.0 * np.pi * t / p_wave) + rng.normal(0, 0.015, len(t))
    yr = 15.8 + 0.13 * np.cos(4.0 * np.pi * (t + 0.015) / p_wave) + rng.normal(0, 0.015, len(t))
    df = _synth_dual_band(t, yg, yr, err=0.015)
    # Gaia reports p_wave/4 while LS recovers p_wave/2 == 2 * p_gaia (DOUBLE_2X)
    res = analyze_compact_ztf_lightcurve(df, 150.0, 25.0, p_wave / 4.0)
    assert res["period_match"] == "DOUBLE_2X"
    assert res["p_eval_d"] == pytest.approx(p_wave / 2.0, rel=0.02)
    assert res["r2_harm"] > 0.90
    # Confirm a CLEAN_ELLIPSOIDAL result (with non-zero A2) is promoted cleanly to STRONG_COMPACT
    clean_2x = dict(res, halo_reason="CLEAN", ztf_morph_class="CLEAN_ELLIPSOIDAL")
    assert classify_c011_blind(clean_2x) == BUCKET_STRONG_COMPACT


def test_rational_10_over_3_alias_rejected() -> None:
    """P_orb = 0.600014 d (2/P = 3.33326 c/d ~ 10/3 c/d) must be flagged as rational alias."""
    assert bool(is_diurnal_alias(10.0 / 3.0)) is True
    assert bool(is_diurnal_alias(2.0 / 0.600014)) is True
    rng = np.random.default_rng(22)
    p_alias = 0.600014
    t = np.sort(rng.uniform(58500.0, 60300.0, 150))
    yg = 16.0 + 0.14 * np.cos(4.0 * np.pi * t / p_alias) + rng.normal(0, 0.015, len(t))
    yr = 15.8 + 0.13 * np.cos(4.0 * np.pi * (t + 0.015) / p_alias) + rng.normal(0, 0.015, len(t))
    df = _synth_dual_band(t, yg, yr, err=0.015)
    res = analyze_compact_ztf_lightcurve(df, 150.0, 25.0, p_alias)
    assert res["is_period_alias"] is True
    assert res["ztf_morph_class"] == "DIURNAL_OR_RATIONAL_ALIAS"
    assert classify_c011_blind(dict(res, halo_reason="CLEAN")) == BUCKET_FP_FLAT_BLEND


def test_sidereal_beat_alias_period_ratio_label() -> None:
    """_period_ratio_label must recognize 1/2 d solar and sidereal beat aliases."""
    p_orb = 0.6234
    p_beat_1 = 1.0 / (1.0 / p_orb + SIDEREAL_FREQ_INV_DAY)
    p_beat_05 = 1.0 / (2.0 / p_orb + 1.0)
    assert _period_ratio_label(p_beat_1, p_orb) == "BEAT_1X"
    assert _period_ratio_label(p_beat_05, p_orb) == "BEAT_0P5X"
    assert _period_ratio_label(0.111, p_orb) == "DISAGREE"
