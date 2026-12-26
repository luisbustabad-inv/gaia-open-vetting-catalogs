"""Offline unit tests for Color #10 deterministic math and anti-artifact classifiers."""

from __future__ import annotations

import math

import numpy as np
import pandas as pd
import pytest

from c010_gaia_agn_interlopers.src.agn_interloper_math import (
    BUCKET_AMBIGUOUS_INSUFF,
    BUCKET_BLENDED_CROWDED,
    BUCKET_GALACTIC_EXOTIC_CV,
    BUCKET_GALACTIC_FIELD_STAR,
    BUCKET_GENUINE_AGN_NOISE,
    GAIA_DR3_EPOCH_MJD,
    J2000_EPOCH_MJD,
    _periods_agree,
    analyze_agn_ztf_lightcurve,
    angular_separation_arcsec,
    classify_blind_phot_astro,
    classify_bright_halo_contamination,
    classify_color10_final,
    classify_vsx_source,
    classify_wise_ir_regime,
    compute_abs_mag_g,
    compute_pm_chi2_2d,
    compute_pm_snr,
    compute_trimmed_chi2_red,
    is_diurnal_alias,
    is_in_cv_wd_valley,
    prepare_per_oid_ztf,
    propagate_ra_dec,
)


def _make_ztf_df(
    t: np.ndarray,
    mag_g: np.ndarray,
    mag_r: np.ndarray,
    err: float = 0.03,
    oid_g: int = 101,
    oid_r: int = 202,
    ra: float = 180.0,
    dec: float = 30.0,
) -> pd.DataFrame:
    """Build a synthetic dual-band ZTF DR DataFrame for unit testing."""
    n = len(t)
    rows_g = pd.DataFrame(
        {
            "mjd": t,
            "mag": mag_g,
            "magerr": np.full(n, err),
            "catflags": np.zeros(n, dtype=np.int64),
            "filtercode": ["zg"] * n,
            "oid": np.full(n, oid_g, dtype=np.int64),
            "ra": np.full(n, ra),
            "dec": np.full(n, dec),
        }
    )
    rows_r = pd.DataFrame(
        {
            "mjd": t + 0.02,
            "mag": mag_r,
            "magerr": np.full(n, err),
            "catflags": np.zeros(n, dtype=np.int64),
            "filtercode": ["zr"] * n,
            "oid": np.full(n, oid_r, dtype=np.int64),
            "ra": np.full(n, ra),
            "dec": np.full(n, dec),
        }
    )
    return pd.concat([rows_g, rows_r], ignore_index=True)


def test_angular_separation_and_propagation() -> None:
    """Verify exact Vincenty separation and RA/Dec proper-motion propagation with wrap."""
    assert angular_separation_arcsec(180.0, 0.0, 180.0, 1.0 / 3600.0) == pytest.approx(1.0, abs=1e-6)
    assert angular_separation_arcsec(10.0, 45.0, 10.0, 45.0) == pytest.approx(0.0, abs=1e-9)
    ra_p, dec_p = propagate_ra_dec(359.9999, 0.0, 3600.0, -3600.0, GAIA_DR3_EPOCH_MJD, J2000_EPOCH_MJD)
    assert 0.0 <= ra_p < 360.0
    assert dec_p > 0.0  # propagating backward in time reverses negative pmdec


def test_astrometric_helpers_and_valley() -> None:
    """Check PM SNR, absolute magnitude G, and sub-Main-Sequence WD/CV valley membership."""
    assert compute_pm_snr(10.0, 1.2, 1.6) == pytest.approx(5.0, abs=1e-6)
    assert math.isnan(compute_pm_snr(10.0, 0.0, 0.0))
    assert compute_abs_mag_g(15.0, 10.0) == pytest.approx(10.0, abs=1e-6)
    assert math.isnan(compute_abs_mag_g(15.0, -0.5))
    assert is_in_cv_wd_valley(11.5, 0.1) is True
    assert is_in_cv_wd_valley(5.0, 0.7) is False
    assert is_in_cv_wd_valley(float("nan"), 0.2) is False


def test_classify_wise_ir_regime() -> None:
    """Verify Stern+2012-style mid-IR W1-W2 regime splits and low-SNR handling."""
    assert classify_wise_ir_regime(14.0, 13.0, 20.0, 15.0) == "STRONG_AGN_W1W2"
    assert classify_wise_ir_regime(14.0, 13.35, 10.0, 8.0) == "WARM_TRANSITIONAL_W1W2"
    assert classify_wise_ir_regime(14.0, 13.9, 10.0, 8.0) == "STELLAR_PHOTOSPHERE_W1W2"
    assert classify_wise_ir_regime(14.0, 12.0, 3.0, 10.0) == "NO_RELIABLE_WISE"


def test_bright_halo_contamination_tiers() -> None:
    """Verify 2.5 arcsec blend, 6 arcsec wing, 30 arcsec Sirius halo, and clean tiers."""
    assert classify_bright_halo_contamination(18.0, 1.8, 19.5) == "GAIA_NEIGHBOR_BLEND_2P5ARC"
    assert classify_bright_halo_contamination(18.0, 4.5, 18.8) == "GAIA_WING_BLEND_6ARC"
    assert classify_bright_halo_contamination(18.0, 10.0, 14.0) == "BRIGHT_STAR_HALO_GLARE_30ARC"
    assert classify_bright_halo_contamination(18.0, 18.0, 12.0) == "BRIGHT_STAR_HALO_GLARE_30ARC"
    assert classify_bright_halo_contamination(18.0, 28.0, 10.0) == "BRIGHT_STAR_HALO_GLARE_30ARC"
    assert classify_bright_halo_contamination(18.0, 15.0, 17.5) == "CLEAN"


def test_classify_vsx_source_provenance() -> None:
    """Verify Gaia DR3 auto-copies are separated from independent VSX ground truth."""
    assert classify_vsx_source("", "") == ("NOT_IN_VSX", "NOT_IN_VSX")
    assert classify_vsx_source("Gaia DR3 123456", "AGN") == ("VSX_GAIA_AUTO", "VSX_GAIA_AUTO")
    assert classify_vsx_source("IY UMa", "UGSU+E") == ("VSX_INDEP", "VSX_INDEP_CV_WD")
    assert classify_vsx_source("ASASSN-V J01+02", "EA") == ("VSX_INDEP", "VSX_INDEP_PERIODIC")
    assert classify_vsx_source("PG 0003+199", "QSO") == ("VSX_INDEP", "VSX_INDEP_QSO_AGN")


def test_diurnal_alias_and_period_agreement() -> None:
    """Verify diurnal alias masking preserves k>=5 real periods and checks sidereal beats."""
    assert bool(is_diurnal_alias(1.0)) is True
    assert bool(is_diurnal_alias(1.00274)) is True
    assert bool(is_diurnal_alias(6.983)) is False  # P ~ 0.1432 d preserved
    assert _periods_agree(0.20, 0.201) is True
    assert _periods_agree(0.20, 0.402) is True
    # 1-day sidereal beat alias check
    p1 = 0.1417
    p2 = 1.0 / (1.0 / p1 + 1.0027379)
    assert _periods_agree(p1, p2) is True
    assert _periods_agree(0.20, 0.37) is False


def test_oid_zero_point_offset_neutralized() -> None:
    """Ensure a 0.40 mag jump between overlapping ZTF OIDs is subtracted and flagged."""
    rng = np.random.default_rng(1)
    t1 = np.linspace(59000.0, 59300.0, 40)
    t2 = np.linspace(59310.0, 59600.0, 40)
    df = pd.DataFrame(
        {
            "mjd": np.concatenate([t1, t2, t1 + 0.01]),
            "mag": np.concatenate([18.0 + rng.normal(0, 0.02, 40), 18.4 + rng.normal(0, 0.02, 40), 17.8 + rng.normal(0, 0.02, 40)]),
            "magerr": np.full(120, 0.025),
            "catflags": np.zeros(120, dtype=np.int64),
            "filtercode": ["zg"] * 80 + ["zr"] * 40,
            "oid": np.array([1] * 40 + [2] * 40 + [3] * 40, dtype=np.int64),
            "ra": np.full(120, 180.0),
            "dec": np.full(120, 30.0),
        }
    )
    res = analyze_agn_ztf_lightcurve(df, 180.0, 30.0)
    assert res["max_same_band_oid_offset_mag"] == pytest.approx(0.40, abs=0.05)
    assert res["ztf_class"] == "OID_OFFSET_ARTIFACT"
    assert res["chi2_red_trim"] < 2.0


def test_trimmed_chi2_kills_single_frame_glint() -> None:
    """A single 5-mag cosmic-ray/asteroid glint must collapse chi2_red -> chi2_red_trim."""
    rng = np.random.default_rng(7)
    t = np.linspace(59000.0, 60000.0, 60)
    mag_g = 18.5 + rng.normal(0, 0.03, len(t))
    mag_r = 18.2 + rng.normal(0, 0.03, len(t))
    mag_g[25] = 13.5  # single extreme bright glint surviving catflags==0
    df = _make_ztf_df(t, mag_g, mag_r, err=0.03)
    res = analyze_agn_ztf_lightcurve(df, 180.0, 30.0)
    assert res["chi2_red"] > 50.0
    assert res["chi2_red_trim"] < 2.0
    assert res["ztf_class"] == "SINGLE_FRAME_GLINT"


def test_heteroscedastic_faint_limit_bias_rejected() -> None:
    """Faint upward spikes with artificially shrunk magerr must not trigger 5-sigma outbursts."""
    rng = np.random.default_rng(11)
    t = np.linspace(59000.0, 60000.0, 50)
    mag_g = 19.8 + rng.normal(0, 0.12, len(t))
    mag_r = 19.5 + rng.normal(0, 0.12, len(t))
    df = _make_ztf_df(t, mag_g, mag_r, err=0.14)
    # Inject upward noise fluctuation with shrunken magerr (0.04 vs median 0.14)
    df.loc[5, "mag"] = 19.30  # -0.50 mag bright -> >12 sigma raw, <4 sigma baseline-floored!
    df.loc[5, "magerr"] = 0.04
    res = analyze_agn_ztf_lightcurve(df, 180.0, 30.0)
    assert res["n_sig_bright"] == 0


def test_genuine_cv_outburst_and_periodic_short_p() -> None:
    """Multi-night dwarf-nova outbursts and short-P variables must be recovered cleanly."""
    rng = np.random.default_rng(21)
    t = np.linspace(59000.0, 60000.0, 80)
    mag_g = 18.5 + rng.normal(0, 0.03, len(t))
    mag_r = 18.2 + rng.normal(0, 0.03, len(t))
    for idx in (10, 11, 35, 36, 60):
        mag_g[idx] -= 2.2
        mag_r[idx] -= 1.8
    df_cv = _make_ztf_df(t, mag_g, mag_r, err=0.03)
    res_cv = analyze_agn_ztf_lightcurve(df_cv, 180.0, 30.0)
    assert res_cv["chi2_red_trim"] >= 3.0
    assert res_cv["n_sig_bright_nights"] >= 3
    assert res_cv["ztf_class"] == "ERUPTIVE_OR_HIGH_AMP_BURSTER"

    p_true = 0.18596
    t_p = np.sort(rng.uniform(59000.0, 60000.0, 120))
    phase = 2.0 * np.pi * t_p / p_true
    mg_p = 17.5 + 0.18 * np.sin(phase) + rng.normal(0, 0.02, len(t_p))
    mr_p = 17.2 + 0.16 * np.sin(phase) + rng.normal(0, 0.02, len(t_p))
    df_p = _make_ztf_df(t_p, mg_p, mr_p, err=0.02)
    res_p = analyze_agn_ztf_lightcurve(df_p, 180.0, 30.0)
    assert res_p["ls_band_agree"] is True
    assert res_p["ls_period_d"] == pytest.approx(p_true, rel=0.01)
    assert res_p["ztf_class"] == "PERIODIC_SHORT_OR_EB"


def test_blind_classifier_has_zero_desi_or_vsx_leakage() -> None:
    """Changing DESI DR1 or VSX fields must never alter classify_blind_phot_astro output."""
    base = {
        "halo_reason": "CLEAN",
        "ls_fracflux_r": 0.02,
        "parallax_over_error": 3.4,
        "pm_snr": 2.1,
        "wise_regime": "STRONG_AGN_W1W2",
        "ls_type": "PSF",
        "ztf_class": "STOCHASTIC_IRREGULAR_VAR",
        "abs_mag_g": float("nan"),
        "bp_rp": 0.4,
        "ls_period_d": float("nan"),
        "nuv_minus_g": float("nan"),
    }
    leaked = dict(
        base,
        desi_spectype="STAR",
        desi_subtype="CV",
        desi_zwarn=0,
        desi_z=0.0,
        vsx_provenance="VSX_INDEP",
        vsx_class_group="VSX_INDEP_CV_WD",
    )
    assert classify_blind_phot_astro(base) == BUCKET_GENUINE_AGN_NOISE
    assert classify_blind_phot_astro(leaked) == BUCKET_GENUINE_AGN_NOISE


def test_final_five_buckets_all_reachable() -> None:
    """Verify every one of the 5 canonical buckets is reachable via classify_color10_final."""
    # Bucket 4: blend/halo
    b4, _ = classify_color10_final({"halo_reason": "GAIA_NEIGHBOR_BLEND_2P5ARC"})
    assert b4 == BUCKET_BLENDED_CROWDED

    # Bucket 3: DESI confirmed QSO
    b3, _ = classify_color10_final(
        {"halo_reason": "CLEAN", "ls_fracflux_r": 0.05, "desi_spectype": "QSO", "desi_zwarn": 0, "desi_z": 1.42}
    )
    assert b3 == BUCKET_GENUINE_AGN_NOISE

    # Bucket 1: DESI confirmed STAR with WD/CV valley
    b1, _ = classify_color10_final(
        {
            "halo_reason": "CLEAN",
            "ls_fracflux_r": 0.01,
            "desi_spectype": "STAR",
            "desi_zwarn": 0,
            "desi_z": 0.0001,
            "desi_subtype": "WD",
            "abs_mag_g": 11.2,
            "bp_rp": 0.1,
        }
    )
    assert b1 == BUCKET_GALACTIC_EXOTIC_CV

    # Bucket 2: DESI confirmed field star
    b2, _ = classify_color10_final(
        {
            "halo_reason": "CLEAN",
            "ls_fracflux_r": 0.01,
            "desi_spectype": "STAR",
            "desi_zwarn": 0,
            "desi_z": 0.0002,
            "desi_subtype": "K",
            "abs_mag_g": 5.5,
            "bp_rp": 1.1,
            "ztf_class": "FLAT_QUIET",
        }
    )
    assert b2 == BUCKET_GALACTIC_FIELD_STAR

    # Bucket 5: borderline 3-sigma without WISE/LS/DESI proof
    b5, _ = classify_color10_final(
        {
            "halo_reason": "CLEAN",
            "ls_fracflux_r": 0.05,
            "parallax_over_error": 3.2,
            "pm_snr": 1.5,
            "wise_regime": "NO_RELIABLE_WISE",
            "ls_type": "PSF",
            "ztf_class": "INSUFFICIENT_ZTF",
        }
    )
    assert b5 == BUCKET_AMBIGUOUS_INSUFF


def test_prepare_per_oid_drops_flagged_and_keeps_unclipped_dips() -> None:
    """Confirm catflags!=0 rows are excluded while deep unclipped dips remain intact."""
    t = np.linspace(59000.0, 59100.0, 20)
    mg = np.full(20, 18.0)
    mg[3] = 21.0  # +3.0 mag eclipse dip must NOT be clipped
    mr = np.full(20, 17.8)
    df = _make_ztf_df(t, mg, mr, err=0.03)
    df.loc[0, "catflags"] = 32768
    prep = prepare_per_oid_ztf(df, 180.0, 30.0)
    assert prep["n_g"] == 19
    assert float(np.max(prep["y_rel"])) == pytest.approx(3.0, abs=1e-6)


def test_compute_trimmed_chi2_preserves_multinight_variable() -> None:
    """Trimming 2 points must keep chi2_red_trim high for a genuine multi-night variable."""
    rng = np.random.default_rng(3)
    y = rng.normal(0.0, 0.25, 60)
    dy = np.full(60, 0.04)
    assert compute_trimmed_chi2_red(y, dy, n_trim=2) > 10.0
    assert math.isnan(compute_trimmed_chi2_red(np.array([0.0, 0.1]), np.array([0.02, 0.02]), n_trim=2))


def test_high_ruwe_eruptive_blazar_not_called_blind_star() -> None:
    """MRK-501-like blazar (high RUWE, bogus PM, eruptive brightening) must not be a blind STAR."""
    blazar_row = {
        "halo_reason": "CLEAN",
        "ls_fracflux_r": 0.02,
        "parallax_over_error": 1.26,
        "pm_snr": 13.17,
        "ruwe": 2.94,
        "wise_regime": "STELLAR_PHOTOSPHERE_W1W2",
        "ls_type": "PSF",
        "ztf_class": "ERUPTIVE_OR_HIGH_AMP_BURSTER",
        "abs_mag_g": float("nan"),
        "bp_rp": 0.85,
        "ls_period_d": float("nan"),
        "nuv_minus_g": float("nan"),
    }
    pred = classify_blind_phot_astro(blazar_row)
    assert pred not in (BUCKET_GALACTIC_EXOTIC_CV, BUCKET_GALACTIC_FIELD_STAR)
    assert pred == BUCKET_AMBIGUOUS_INSUFF


def test_clean_wd_overrides_desi_redrock_qso() -> None:
    """A 141 pc clean-RUWE WD in the cooling valley overrides a bogus DESI redrock QSO label."""
    wd_row = {
        "halo_reason": "CLEAN",
        "ls_fracflux_r": 0.0,
        "parallax_over_error": 22.83,
        "pm_snr": 135.40,
        "ruwe": 1.005,
        "abs_mag_g": 13.37,
        "bp_rp": 0.39,
        "ls_type": "PSF",
        "wise_regime": "NO_RELIABLE_WISE",
        "ztf_class": "FLAT_QUIET",
        "desi_spectype": "QSO",
        "desi_zwarn": 0,
        "desi_z": 1.569,
    }
    bucket, reason = classify_color10_final(wd_row)
    assert bucket == BUCKET_GALACTIC_EXOTIC_CV
    assert reason == "ASTRO_WD_OVERRIDES_DESI_REDROCK_QSO"


def test_compute_pm_chi2_2d_with_covariance() -> None:
    """Verify 2D Mahalanobis Q = mu^T C^-1 mu reduces to z_a^2 + z_d^2 at rho=0 and accounts for rho."""
    # Uncorrelated: (3, 4) -> 9 + 16 = 25
    assert compute_pm_chi2_2d(3.0, 4.0, 1.0, 1.0, 0.0) == pytest.approx(25.0, abs=1e-9)
    # Positively correlated same-sign motion reduces Q relative to uncorrelated
    q_pos = compute_pm_chi2_2d(3.0, 3.0, 1.0, 1.0, 0.6)
    assert q_pos == pytest.approx((9.0 + 9.0 - 2.0 * 0.6 * 9.0) / 0.64, abs=1e-9)
    assert q_pos < compute_pm_chi2_2d(3.0, 3.0, 1.0, 1.0, 0.0)
    # Opposite-sign motion with positive correlation increases Q
    assert compute_pm_chi2_2d(3.0, -3.0, 1.0, 1.0, 0.6) > 18.0
    # Degenerate |rho| >= 1 or NaN rho falls back to diagonal
    assert compute_pm_chi2_2d(3.0, 4.0, 1.0, 1.0, float("nan")) == pytest.approx(25.0, abs=1e-9)
    assert compute_pm_chi2_2d(3.0, 4.0, 1.0, 1.0, 1.0) == pytest.approx(25.0, abs=1e-9)
    assert math.isnan(compute_pm_chi2_2d(3.0, 4.0, 0.0, 1.0, 0.0))


def test_exact_integer_id_csv_roundtrip_c010() -> None:
    """Verify processed Color #10 CSVs preserve exact integer ID strings if present."""
    from pathlib import Path
    p_raw = Path(__file__).resolve().parents[1] / "data" / "raw" / "desi_dr1_matched.csv"
    if not p_raw.exists():
        pytest.skip("Raw DESI cache absent in standalone ZIP test")
    df_raw = pd.read_csv(p_raw, dtype=str, keep_default_na=False)
    hit = df_raw[df_raw["source_id"] == "2534988314843345536"]
    assert len(hit) == 1
    assert hit.iloc[0]["desi_targetid"] == "39627791091638583"
    p_master = Path(__file__).resolve().parents[1] / "data" / "processed" / "color10_master.csv"
    if p_master.exists():
        df_m = pd.read_csv(p_master, dtype=str, keep_default_na=False)
        for col in ("source_id", "desi_targetid", "ls_id"):
            if col in df_m.columns:
                vals = [v for v in df_m[col].tolist() if v]
                assert all(v.isdigit() for v in vals), f"Non-integer formatting found in {col}"
        m_hit = df_m[df_m["source_id"] == "2534988314843345536"]
        assert m_hit.iloc[0]["desi_targetid"] == "39627791091638583"
