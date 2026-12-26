"""Unit tests for c007_gaia_syst_vetting.src.syst_vetting_math."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from c007_gaia_syst_vetting.src.syst_vetting_math import (
    FINAL_CANDIDATE_SYST,
    FINAL_CONFIRMED_OR_STRONG_SYST,
    FINAL_FP_FLAT_OR_INSUFF,
    FINAL_LPV_MIRA_CONTAMINANT,
    FINAL_NON_SYST_SHORT_OR_HOT,
    GAIA_DR3_EPOCH_MJD,
    analyze_syst_ztf_lightcurve,
    angular_separation_arcsec,
    bin_and_analyze_neowise,
    classify_ir_sed,
    classify_syst_candidate,
    classify_vsx_symbiotic_type,
    compute_symbiotic_uv_excess,
    gaia_abs_mag_g,
    propagate_ra_dec,
    riello_c_star,
    riello_sigma_c_star,
)


def _ztf_times(n: int = 320, baseline_d: float = 1800.0, seed: int = 1) -> np.ndarray:
    """Generate realistic nightly-sampled ZTF MJD timestamps with diurnal visibility gaps."""
    rng = np.random.default_rng(seed)
    days = np.floor(rng.uniform(0.0, baseline_d, size=n))
    frac = rng.uniform(0.0, 0.22, size=n)
    return np.sort(58200.0 + days + frac)


def test_astrometry_and_gaia_helpers() -> None:
    """Verify angular separation across RA wrap, PM propagation, M_G, and Riello C*."""
    ra2, dec2 = propagate_ra_dec(359.999, 0.0, 1000.0, -500.0, GAIA_DR3_EPOCH_MJD, GAIA_DR3_EPOCH_MJD + 3652.5)
    assert 0.0 < ra2 < 0.01
    assert dec2 == pytest.approx(-5.0 / 3600.0, abs=1e-9)
    assert angular_separation_arcsec(359.999, 0.0, ra2, dec2) == pytest.approx(np.hypot(10.0, 5.0), abs=1e-3)
    assert gaia_abs_mag_g(15.0, 10.0) == pytest.approx(10.0)
    assert np.isnan(gaia_abs_mag_g(15.0, 0.0))
    assert riello_c_star(0.0, 1.154360) == pytest.approx(0.0, abs=1e-12)
    assert riello_sigma_c_star(12.0) == pytest.approx(0.0059898 + 8.817481e-12 * (12.0**7.618399), rel=1e-12)


def test_classify_ir_sed_types() -> None:
    """Verify D-type dusty, S-type cool giant, hot/non-giant, and insufficient IR classifications."""
    d_type = classify_ir_sed(12.0, 10.5, 9.0, 7.2, 6.2, 4.5, 2.5)
    assert d_type["ir_sed_class"] == "D_TYPE_DUSTY"
    assert d_type["h_k"] == pytest.approx(1.5)
    assert d_type["w1_w2"] == pytest.approx(1.0)

    s_type = classify_ir_sed(10.0, 9.1, 8.7, 8.4, 8.2, 8.0, 7.8)
    assert s_type["ir_sed_class"] == "S_TYPE_GIANT"

    hot = classify_ir_sed(13.0, 12.8, 12.7, 12.6, 12.6, np.nan, np.nan)
    assert hot["ir_sed_class"] == "HOT_OR_NON_GIANT"

    insuff = classify_ir_sed(np.nan, np.nan, np.nan, 12.0, 11.8, np.nan, np.nan)
    assert insuff["ir_sed_class"] == "INSUFFICIENT_IR"


def test_compute_symbiotic_uv_excess() -> None:
    """Verify GALEX FUV/NUV excess detects hot ionizing companions in red giants only."""
    hit_fuv = compute_symbiotic_uv_excess(13.0, 2.8, 19.0, np.nan)
    assert hit_fuv["has_uv_excess"] is True

    hit_nuv = compute_symbiotic_uv_excess(13.0, 2.8, np.nan, 18.0)
    assert hit_nuv["has_uv_excess"] is True

    no_uv = compute_symbiotic_uv_excess(13.0, 2.8, 24.0, 21.5)
    assert no_uv["has_uv_excess"] is False

    blue_star = compute_symbiotic_uv_excess(13.0, 0.8, 14.0, 13.5)
    assert blue_star["has_uv_excess"] is False


def test_classify_vsx_symbiotic_type() -> None:
    """Verify VSX symbiotic, LPV/Mira, non-symbiotic, Gaia auto-copy, and absent labels."""
    assert classify_vsx_symbiotic_type("Z And", "ZAND") == "VSX_KNOWN_SYST"
    assert classify_vsx_symbiotic_type("AG Dra", "ZAND+EA") == "VSX_KNOWN_SYST"
    assert classify_vsx_symbiotic_type("R Aqr", "M:") == "VSX_KNOWN_LPV_MIRA"
    assert classify_vsx_symbiotic_type("OG-1", "SRA") == "VSX_KNOWN_LPV_MIRA"
    assert classify_vsx_symbiotic_type("V123", "EW") == "VSX_KNOWN_OTHER_NON_SYST"
    assert classify_vsx_symbiotic_type("Gaia DR3 123456", "SYST") == "VSX_GAIA_AUTO"
    assert classify_vsx_symbiotic_type("", "") == "NOT_IN_VSX"


def test_ztf_mira_pulsator_detected() -> None:
    """Verify a smooth 310-day Mira-like pulsation is flagged as MIRA_OR_SR_PULSATOR."""
    t = _ztf_times(n=300, baseline_d=1800.0, seed=10)
    rng = np.random.default_rng(11)
    true_p = 310.0
    m_g = 14.5 + 1.2 * np.sin(2.0 * np.pi * t / true_p) + rng.normal(0.0, 0.03, size=len(t))
    m_r = 13.2 + 1.15 * np.sin(2.0 * np.pi * t / true_p) + rng.normal(0.0, 0.03, size=len(t))
    df = pd.concat(
        [
            pd.DataFrame({"mjd": t, "mag": m_g, "magerr": 0.03, "catflags": 0, "filtercode": "zg"}),
            pd.DataFrame({"mjd": t + 0.05, "mag": m_r, "magerr": 0.03, "catflags": 0, "filtercode": "zr"}),
        ],
        ignore_index=True,
    )
    res = analyze_syst_ztf_lightcurve(df, g_mag=14.0)
    assert res["ztf_var_class"] == "MIRA_OR_SR_PULSATOR"
    assert abs(res["ztf_long_period_d"] - true_p) / true_p < 0.05


def test_ztf_symbiotic_outburst_preserved_unclipped() -> None:
    """Verify bright Z And-like multi-night outbursts are never clipped away."""
    t = _ztf_times(n=300, baseline_d=1800.0, seed=20)
    rng = np.random.default_rng(21)
    m_g = 14.8 + rng.normal(0.0, 0.04, size=len(t))
    m_r = 13.0 + rng.normal(0.0, 0.04, size=len(t))
    # Inject a 1.8 mag brightening outburst lasting ~120 days in zg and 1.1 mag in zr.
    ob = (t >= 58900.0) & (t <= 59020.0)
    assert int(ob.sum()) >= 5
    m_g[ob] -= 1.8
    m_r[ob] -= 1.1
    df = pd.concat(
        [
            pd.DataFrame({"mjd": t, "mag": m_g, "magerr": 0.03, "catflags": 0, "filtercode": "zg"}),
            pd.DataFrame({"mjd": t + 0.05, "mag": m_r, "magerr": 0.03, "catflags": 0, "filtercode": "zr"}),
        ],
        ignore_index=True,
    )
    res = analyze_syst_ztf_lightcurve(df, g_mag=14.2)
    assert res["ztf_var_class"] == "SYMBIOTIC_OUTBURST_OR_ERRATIC"
    assert res["ztf_n_outburst_nights"] >= 5


def test_ztf_short_period_non_symbiotic_detected() -> None:
    """Verify a short-period (P = 0.62 d) variable is rejected from symbiotic status."""
    t = _ztf_times(n=320, baseline_d=1200.0, seed=30)
    rng = np.random.default_rng(31)
    true_p = 0.6234
    mag = 14.5 + 0.30 * np.sin(2.0 * np.pi * t / true_p) + rng.normal(0.0, 0.02, size=len(t))
    df = pd.DataFrame({"mjd": t, "mag": mag, "magerr": 0.02, "catflags": 0, "filtercode": "zr"})
    res = analyze_syst_ztf_lightcurve(df, g_mag=14.5)
    assert res["ztf_var_class"] == "SHORT_PERIOD_NON_SYST"
    # Accept exact period or its +/- 1 c/d diurnal beat alias caused by nightly ZTF sampling.
    f_rec = 1.0 / res["ztf_short_period_d"]
    f_true = 1.0 / true_p
    beat_err = min(abs(f_rec - f_true), abs(abs(f_rec - 1.0) - f_true), abs(f_rec - 1.0 - f_true))
    assert beat_err < 0.02


def test_ztf_flat_and_saturated_cases() -> None:
    """Verify constant curves return FLAT_CONSTANT and bright missing stars return SATURATED_BRIGHT_STAR."""
    t = _ztf_times(n=120, baseline_d=1000.0, seed=40)
    rng = np.random.default_rng(41)
    df_flat = pd.DataFrame({"mjd": t, "mag": 14.0 + rng.normal(0.0, 0.02, size=len(t)), "magerr": 0.02, "catflags": 0, "filtercode": "zr"})
    assert analyze_syst_ztf_lightcurve(df_flat, g_mag=14.0)["ztf_var_class"] == "FLAT_CONSTANT"
    assert analyze_syst_ztf_lightcurve(None, g_mag=10.5)["ztf_var_class"] == "SATURATED_BRIGHT_STAR"
    assert analyze_syst_ztf_lightcurve(None, g_mag=14.5)["ztf_var_class"] == "INSUFFICIENT_ZTF"


def test_neowise_mira_periodicity_detected() -> None:
    """Verify semi-annual NEOWISE-R visit binning detects a 440-day Mira IR pulsation below Nyquist."""
    visit_mjds = 56700.0 + np.arange(16) * 182.6
    true_p = 440.0
    rows = []
    for vm in visit_mjds:
        for k in range(4):
            t_exp = vm + 0.1 * k
            mag = 9.5 + 0.65 * np.sin(2.0 * np.pi * t_exp / true_p)
            rows.append(
                {
                    "mjd": t_exp,
                    "ra": 180.0,
                    "dec": 20.0,
                    "w1mpro": mag,
                    "w1sigmpro": 0.02,
                    "qual_frame": 10,
                    "qi_fact": 1,
                    "saa_sep": 20,
                    "moon_masked": "00",
                }
            )
    res = bin_and_analyze_neowise(pd.DataFrame(rows), ra0=180.0, dec0=20.0)
    assert res["neo_n_visits"] == 16
    assert res["neo_is_variable"] is True
    assert res["neo_is_mira_periodic"] is True
    assert abs(res["neo_best_period_d"] - true_p) / true_p < 0.08


def test_classify_syst_all_five_buckets() -> None:
    """Verify every one of the 5 deterministic output buckets is reachable and accurately tagged."""
    b1, _, _ = classify_syst_candidate(True, False, "NOT_IN_VSX", "S_TYPE_GIANT", False, "INSUFFICIENT_ZTF", False, False, 0, 3.2)
    assert b1 == FINAL_CONFIRMED_OR_STRONG_SYST

    b1_new, sub_new, _ = classify_syst_candidate(False, False, "NOT_IN_VSX", "D_TYPE_DUSTY", True, "SLOW_IRREGULAR_VARIABLE", False, True, 0, 3.6)
    assert b1_new == FINAL_CONFIRMED_OR_STRONG_SYST and sub_new == "NEW_STRONG_UV_GIANT"

    b2, _, _ = classify_syst_candidate(False, False, "NOT_IN_VSX", "S_TYPE_GIANT", False, "SLOW_IRREGULAR_VARIABLE", False, True, 0, 3.5)
    assert b2 == FINAL_CANDIDATE_SYST

    b3, _, _ = classify_syst_candidate(False, False, "VSX_KNOWN_LPV_MIRA", "S_TYPE_GIANT", False, "MIRA_OR_SR_PULSATOR", True, True, 0, 3.8)
    assert b3 == FINAL_LPV_MIRA_CONTAMINANT

    b4, _, _ = classify_syst_candidate(False, False, "NOT_IN_VSX", "S_TYPE_GIANT", False, "SHORT_PERIOD_NON_SYST", False, True, 0, 2.5)
    assert b4 == FINAL_NON_SYST_SHORT_OR_HOT

    b4_hot, _, _ = classify_syst_candidate(False, False, "NOT_IN_VSX", "HOT_OR_NON_GIANT", False, "SLOW_IRREGULAR_VARIABLE", False, False, 0, 0.8)
    assert b4_hot == FINAL_NON_SYST_SHORT_OR_HOT

    b5, _, _ = classify_syst_candidate(False, False, "NOT_IN_VSX", "S_TYPE_GIANT", False, "FLAT_CONSTANT", False, False, 0, 3.1)
    assert b5 == FINAL_FP_FLAT_OR_INSUFF


def test_v1_1_merc2026_uv_and_trigger_helpers() -> None:
    """Verify Merc et al. (2026) lookup, UV coverage status, and trigger mode tags."""
    from c007_gaia_syst_vetting.src.syst_vetting_math import (
        MERC_2026_SPEC,
        classify_uv_coverage_status,
        classify_variability_trigger_mode,
    )

    assert len(MERC_2026_SPEC) == 6
    assert MERC_2026_SPEC["2163480206474053376"][0] == "CONFIRMED_SYMBIOTIC_SPEC"
    assert MERC_2026_SPEC["1861714292419512960"][0] == "CONFIRMED_PULSATING_GIANT_NON_SYST_SPEC"
    assert classify_uv_coverage_status(True, True) == "GALEX_DETECTED"
    assert classify_uv_coverage_status(False, True) == "GALEX_FOOTPRINT_NONDETECTION"
    assert classify_uv_coverage_status(False, False) == "OUTSIDE_GALEX_AIS_FOOTPRINT"
    assert classify_variability_trigger_mode(True, "SYMBIOTIC_OUTBURST_OR_ERRATIC", True, False) == "UV_EXCESS+ZTF_OUTBURST_ERRATIC+NEO_VAR"
    assert classify_variability_trigger_mode(False, "FLAT_CONSTANT", False, False) == "NONE_OR_INSUFF"
