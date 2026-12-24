"""Offline unit tests for Color #14 (Gaia DR3 ML 'WD' vetting) math and ZTF time-series engine."""

from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

SRC_DIR = Path(__file__).resolve().parents[1] / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from wd_ml_math import (
    BUCKET_BINARY_ROT_CV,
    BUCKET_BLENDED_OR_FLAT_FP,
    BUCKET_LUMINOUS_NON_WD,
    BUCKET_PULSATOR,
    BUCKET_UNRESOLVED_OR_SOUTH,
    analyze_ztf_wd_curve,
    angular_sep_arcsec,
    classify_blind_wd_physics,
    classify_bright_halo_contamination,
    classify_final_wd_bucket,
    classify_vsx_provenance,
    classify_wd_instability_strip,
    compute_trimmed_chi2_red,
    is_diurnal_alias,
    is_high_freq_diurnal_harmonic,
    periods_agree_with_alias,
    propagate_ra_dec,
    sanitize_json,
)


def test_propagate_ra_dec_cos_dec_and_nan_pm() -> None:
    """Linear propagation must divide pmra by cos(dec) and treat NaN PM as zero."""
    ra1, dec1 = propagate_ra_dec(120.0, 60.0, 1000.0, -500.0, 51544.5, 51544.5 + 365.25)
    assert math.isclose(ra1 - 120.0, (1000.0 / 3_600_000.0) / math.cos(math.radians(60.0)), rel_tol=1e-6)
    assert math.isclose(dec1 - 60.0, -500.0 / 3_600_000.0, rel_tol=1e-6)
    ra2, dec2 = propagate_ra_dec(200.0, -30.0, float("nan"), float("nan"), 57388.5, 51544.5)
    assert math.isclose(ra2, 200.0, abs_tol=1e-9)
    assert math.isclose(dec2, -30.0, abs_tol=1e-9)


def test_angular_sep_arcsec_exact() -> None:
    """Spherical Haversine separation should match exact arcsecond offsets."""
    assert math.isclose(angular_sep_arcsec(10.0, 20.0, 10.0, 20.0 + 2.0 / 3600.0), 2.0, rel_tol=1e-4)
    assert math.isclose(angular_sep_arcsec(10.0, 60.0, 10.0 + 2.0 / 3600.0, 60.0), 1.0, rel_tol=1e-4)


def test_classify_vsx_provenance_variants() -> None:
    """Separate independent VSX entries from automated Gaia DR2/eDR3/DR3 copies."""
    assert classify_vsx_provenance(None) == "NOT_IN_VSX"
    assert classify_vsx_provenance("") == "NOT_IN_VSX"
    assert classify_vsx_provenance("Gaia DR3 1234567890") == "VSX_GAIA_AUTO"
    assert classify_vsx_provenance("Gaia DR2 1234567890") == "VSX_GAIA_AUTO"
    assert classify_vsx_provenance("Gaia eDR3 1234567890") == "VSX_GAIA_AUTO"
    assert classify_vsx_provenance("HL Tau 76") == "VSX_INDEPENDENT"


def test_classify_bright_halo_contamination_tiers() -> None:
    """Verify all four Trap #5 blend and bright-star halo contamination tiers."""
    assert classify_bright_halo_contamination(16.5, 1.8, 19.0) == "GAIA_NEIGHBOR_BLEND_2P5ARC"
    assert classify_bright_halo_contamination(16.5, 4.2, 17.0) == "GAIA_WING_BLEND_6ARC"
    assert classify_bright_halo_contamination(17.5, 10.0, 13.0) == "BRIGHT_STAR_HALO_GLARE_30ARC"
    assert classify_bright_halo_contamination(17.5, 18.0, 12.0) == "BRIGHT_STAR_HALO_GLARE_30ARC"
    assert classify_bright_halo_contamination(17.5, 25.0, 9.8) == "BRIGHT_STAR_HALO_GLARE_30ARC"
    assert classify_bright_halo_contamination(16.5, 15.0, 16.0) == "CLEAN"


def test_classify_wd_instability_strip_classes() -> None:
    """Verify DAV ZZ Ceti, DBV_CAND_NO_SPEC, confirmed DBV, GW Vir priority, luminous interloper, and off-strip."""
    assert classify_wd_instability_strip(11800.0, float("nan"), 8.0, 11.7, 0.02) == "DAV_ZZ_CETI"
    assert classify_wd_instability_strip(float("nan"), float("nan"), float("nan"), 11.8, 0.05) == "DAV_ZZ_CETI"
    assert classify_wd_instability_strip(float("nan"), 25000.0, float("nan"), 10.4, -0.25, sdss_class="DB") == "DBV_V777_HER"
    assert classify_wd_instability_strip(float("nan"), 25000.0, float("nan"), 10.4, -0.25, sdss_class="") == "DBV_CAND_NO_SPEC"
    assert classify_wd_instability_strip(85000.0, float("nan"), 7.0, 6.5, -0.5) == "GW_VIR_DOV"
    assert classify_wd_instability_strip(float("nan"), float("nan"), float("nan"), 6.2, -0.45) == "LUMINOUS_NON_WD"
    assert classify_wd_instability_strip(18000.0, float("nan"), 8.0, 10.9, -0.15) == "OFF_STRIP_WD"


def test_is_diurnal_alias_masks_rational_and_lunar() -> None:
    """Diurnal, rational 10/3, and lunar synodic aliases must be masked while genuine freqs survive."""
    f = np.array([1.0, 1.002738, 10.0 / 3.0, 1.0 + 1.0 / 29.530588, 2.0 - 1.0 / 29.530588, 0.42, 8.35])
    assert list(is_diurnal_alias(f)) == [True, True, True, True, True, False, False]


def test_periods_agree_with_alias_cases() -> None:
    """Verify exact, 2x harmonic, 1-day sidereal beat, and mismatch cases."""
    assert periods_agree_with_alias(0.25, 0.251)
    assert periods_agree_with_alias(0.25, 0.50)
    assert periods_agree_with_alias(0.20, 1.0 / (5.0 - 1.002737909350795))
    assert not periods_agree_with_alias(0.25, 0.37)


def test_compute_trimmed_chi2_red_rejects_glint() -> None:
    """Trimming the 2 largest residuals must crush a single-frame bright glint."""
    rng = np.random.default_rng(7)
    y = rng.normal(0.0, 0.02, size=80)
    dy = np.full(80, 0.02)
    y[10] = -4.5  # single-frame glint
    c2_trim = compute_trimmed_chi2_red(y, dy, n_trim=2)
    assert 0.5 <= c2_trim <= 1.5


def test_analyze_ztf_recovers_zz_ceti_600s_pulsator() -> None:
    """High-frequency LS band must recover a synthetic 612.3 s (141.11 c/d) ZZ Ceti pulsator."""
    rng = np.random.default_rng(12)
    n = 320
    t = 58500.0 + np.sort(rng.uniform(0.0, 900.0, size=n))
    period_s = 612.3
    freq_cd = 86400.0 / period_s
    y = 15.8 + 0.07 * np.sin(2.0 * np.pi * freq_cd * t) + rng.normal(0.0, 0.015, size=n)
    filt = np.where(np.arange(n) % 2 == 0, "zg", "zr")
    df = pd.DataFrame({
        "oid": np.where(filt == "zg", 1, 2),
        "mjd": t, "mag": y, "magerr": 0.018, "catflags": 0, "filtercode": filt,
    })
    res = analyze_ztf_wd_curve(df, 100.0, 20.0, 0.0, 0.0)
    assert res["n_ztf_tot"] == n
    assert math.isfinite(res["ztf_puls_period_s"])
    assert abs(res["ztf_puls_period_s"] - period_s) < 2.0
    assert res["ztf_puls_log10_fap"] < -4.0
    assert res["ztf_puls_lono_log10_fap"] < -4.0


def test_analyze_ztf_recovers_0p12d_eclipsing_wd() -> None:
    """Homoscedastic BLS must recover a synthetic 0.12 d eclipsing white dwarf with high LONO SNR."""
    rng = np.random.default_rng(99)
    n = 420
    t = 58500.0 + np.sort(rng.uniform(0.0, 1100.0, size=n))
    period_d = 0.12
    phase = ((t - 58500.0 + 0.5 * period_d) % period_d) - 0.5 * period_d
    in_ecl = np.abs(phase) <= 0.004
    mag = 16.5 + rng.normal(0.0, 0.02, size=n)
    magerr = np.full(n, 0.02)
    # Inject deep eclipse with inflated error bar (Trap #12 test!)
    mag[in_ecl] += 2.0
    magerr[in_ecl] = 0.25
    filt = np.where(np.arange(n) % 2 == 0, "zg", "zr")
    df = pd.DataFrame({
        "oid": np.where(filt == "zg", 10, 20),
        "mjd": t, "mag": mag, "magerr": magerr, "catflags": 0, "filtercode": filt,
    })
    res = analyze_ztf_wd_curve(df, 100.0, 20.0, 0.0, 0.0)
    assert res["ztf_bls_n_in"] >= 10
    assert abs(res["ztf_bls_period_d"] - period_d) < 0.001
    assert res["ztf_bls_snr_lono"] > 10.0


def test_analyze_ztf_multi_oid_offset_and_single_glint_flat() -> None:
    """Flat star with 0.4 mag OID offset + 1-frame glint must stay flat after alignment and trimming."""
    rng = np.random.default_rng(21)
    t1 = 58500.0 + np.linspace(0, 600, 60)
    t2 = 58502.0 + np.linspace(0, 600, 60)
    m1 = 17.0 + rng.normal(0.0, 0.03, size=60)
    m2 = 17.4 + rng.normal(0.0, 0.03, size=60)  # +0.4 mag OID offset
    m1[12] = 12.5  # single-frame bright glint
    df = pd.DataFrame({
        "oid": [101] * 60 + [102] * 60,
        "mjd": np.concatenate([t1, t2]),
        "mag": np.concatenate([m1, m2]),
        "magerr": 0.03,
        "catflags": 0,
        "filtercode": "zr",
    })
    res = analyze_ztf_wd_curve(df, 100.0, 20.0, 0.0, 0.0)
    assert math.isclose(res["ztf_max_oid_offset_mag"], 0.4, abs_tol=0.05)
    assert res["ztf_chi2_trim_comb"] < 2.0
    assert res["n_dip_5sig_r"] == 0


def test_sanitize_json_replaces_nonfinite() -> None:
    """Non-finite floats and numpy scalars convert cleanly to strict RFC-8259 values."""
    out = sanitize_json({"a": np.float64(float("nan")), "b": np.int64(7), "c": [float("inf"), 1.5]})
    assert out == {"a": None, "b": 7, "c": [None, 1.5]}


def _base_wd_row(**overrides: object) -> dict[str, object]:
    """Return a clean baseline WD row dict for classifier unit tests."""
    row: dict[str, object] = {
        "abs_mag_g": 11.7,
        "gf21_pwd": 0.99,
        "instability_strip": "DAV_ZZ_CETI",
        "halo_class": "CLEAN",
        "gf21_sdss_class": "",
        "culpan22_hotsd_match": False,
        "geier20_match": False,
        "guidry21_match": False,
        "vsx_provenance": "VSX_GAIA_AUTO",
        "vsx_type": "WD",
        "n_ztf_tot": 400,
        "ztf_chi2_trim_comb": 1.1,
        "ztf_puls_log10_fap": -0.2,
        "ztf_puls_lono_log10_fap": -0.2,
        "ztf_puls_power": 0.02,
        "ztf_puls_dual_snr": 1.5,
        "ztf_orb_ls_log10_fap": -0.2,
        "ztf_orb_ls_power": 0.02,
        "ztf_low_freq_power": 0.02,
        "ztf_orb_dual_agree": False,
        "ztf_bls_snr_lono": 4.0,
        "ztf_bls_n_in": 2,
        "ztf_bls_n_nights": 1,
        "ztf_bls_depth_mag": 0.05,
        "max_dip_mag_comb": 0.12,
        "max_bright_mag_comb": 0.12,
        "n_bright_5sig_g": 0,
        "n_bright_5sig_r": 0,
        "n_dip_5sig_g": 0,
        "n_dip_5sig_r": 0,
    }
    row.update(overrides)
    return row


def test_blind_classifier_pulsators_and_orbital_cv_wds() -> None:
    """Blind classifier should distinguish coherent pulsators, strip multimode, orb/BLS/CV, and flat."""
    assert (
        classify_blind_wd_physics(
            _base_wd_row(ztf_puls_log10_fap=-25.0, ztf_puls_lono_log10_fap=-22.0, ztf_puls_power=0.35, ztf_puls_dual_snr=12.0)
        )[0]
        == "BLIND_COHERENT_PULSATOR"
    )
    assert classify_blind_wd_physics(_base_wd_row(ztf_chi2_trim_comb=3.2))[0] == "BLIND_STRIP_MULTIMODE_PULSATOR"
    assert classify_blind_wd_physics(_base_wd_row(ztf_orb_ls_log10_fap=-15.0, ztf_orb_ls_power=0.45, ztf_orb_dual_agree=True))[0] == "BLIND_ORBITAL_ECL_ROT_OR_CV"
    assert classify_blind_wd_physics(_base_wd_row(ztf_bls_snr_lono=14.0, ztf_bls_n_in=8, ztf_bls_n_nights=4, ztf_bls_depth_mag=0.8))[0] == "BLIND_ORBITAL_ECL_ROT_OR_CV"
    assert classify_blind_wd_physics(_base_wd_row(max_bright_mag_comb=1.5, n_bright_5sig_g=4, n_bright_5sig_r=4, ztf_chi2_trim_comb=9.0))[0] == "BLIND_ORBITAL_ECL_ROT_OR_CV"
    assert classify_blind_wd_physics(_base_wd_row())[0] == "BLIND_FLAT_NON_VARIABLE"


def test_blind_classifier_separates_hot_subdwarfs_and_blends() -> None:
    """Hot subdwarfs, luminous stars, low Pwd, halos, and low-ZTF rows must route cleanly."""
    assert classify_blind_wd_physics(_base_wd_row(culpan22_hotsd_match=True))[0] == "BLIND_LUMINOUS_NON_WD"
    assert classify_blind_wd_physics(_base_wd_row(geier20_match=True))[0] == "BLIND_LUMINOUS_NON_WD"
    assert classify_blind_wd_physics(_base_wd_row(abs_mag_g=6.0))[0] == "BLIND_LUMINOUS_NON_WD"
    assert classify_blind_wd_physics(_base_wd_row(gf21_pwd=0.20))[0] == "BLIND_LUMINOUS_NON_WD"
    assert classify_blind_wd_physics(_base_wd_row(halo_class="GAIA_NEIGHBOR_BLEND_2P5ARC"))[0] == "BLIND_BLENDED_OR_HALO"
    assert classify_blind_wd_physics(_base_wd_row(n_ztf_tot=12))[0] == "BLIND_LOW_OR_NO_ZTF"


def test_blind_classifier_high_amp_zz_ceti_not_misclassified_as_cv() -> None:
    """A high-amplitude ZZ Ceti (max_bright=0.35 mag) must stay in strip pulsator, not CV."""
    zz = _base_wd_row(ztf_chi2_trim_comb=4.5, max_bright_mag_comb=0.35, n_bright_5sig_g=3, n_bright_5sig_r=3)
    assert classify_blind_wd_physics(zz)[0] == "BLIND_STRIP_MULTIMODE_PULSATOR"


def test_final_classifier_ignores_vsx_gaia_auto_on_flat_and_blended() -> None:
    """VSX_GAIA_AUTO labels must never promote flat or blended stars."""
    assert classify_final_wd_bucket(_base_wd_row(vsx_provenance="VSX_GAIA_AUTO", vsx_type="WD"))[0] == BUCKET_BLENDED_OR_FLAT_FP
    assert classify_final_wd_bucket(_base_wd_row(vsx_provenance="VSX_GAIA_AUTO", vsx_type="ZZ", halo_class="GAIA_WING_BLEND_6ARC"))[0] == BUCKET_BLENDED_OR_FLAT_FP


def test_final_classifier_recovers_dsct_mislabeled_wd_and_zzo_pre_wd() -> None:
    """Chen+20 DSCT-mislabeled periodic WDs map to binary/rotator; ZZO stays in pulsator."""
    dsct = _base_wd_row(
        vsx_provenance="VSX_INDEPENDENT",
        vsx_type="DSCT",
        instability_strip="OFF_STRIP_WD",
        ztf_orb_ls_log10_fap=-20.0,
        ztf_orb_ls_power=0.55,
        ztf_orb_dual_agree=True,
    )
    fb, _, rsn = classify_final_wd_bucket(dsct)
    assert fb == BUCKET_BINARY_ROT_CV
    assert "MISLABELED_PERIODIC_WD" in rsn

    zzo = _base_wd_row(vsx_provenance="VSX_INDEPENDENT", vsx_type="ZZO", abs_mag_g=6.5, instability_strip="GW_VIR_DOV")
    assert classify_final_wd_bucket(zzo)[0] == BUCKET_PULSATOR


def test_final_classifier_promotes_unvetted_coherent_pulsator() -> None:
    """Clean unvetted multi-night coherent <30 min strip pulsator enters CONFIRMED_OR_STRONG_WD_PULSATOR."""
    row = _base_wd_row(
        instability_strip="DAV_ZZ_CETI",
        ztf_puls_log10_fap=-186.9,
        ztf_puls_lono_log10_fap=-172.1,
        ztf_puls_power=0.397,
        ztf_puls_dual_snr=25.0,
        ztf_chi2_trim_comb=3.5,
    )
    assert classify_final_wd_bucket(row)[0] == BUCKET_PULSATOR
    assert classify_final_wd_bucket(_base_wd_row(n_ztf_tot=5))[0] == BUCKET_UNRESOLVED_OR_SOUTH


def test_instability_strip_respects_sdss_atmosphere_classes() -> None:
    """SDSS DA/hotDQ/CV/DZBA must never be mislabeled DBV_V777_HER or DAV_ZZ_CETI."""
    assert classify_wd_instability_strip(24600.0, 28500.0, 8.0, 10.4, -0.2, sdss_class="DA") == "OFF_STRIP_WD"
    assert classify_wd_instability_strip(25700.0, 31500.0, 8.0, 12.0, -0.2, sdss_class="hotDQ") == "OFF_STRIP_WD"
    assert classify_wd_instability_strip(21400.0, 24300.0, 8.0, 10.6, -0.2, sdss_class="DB") == "DBV_V777_HER"
    assert classify_wd_instability_strip(20755.0, 22534.0, 8.0, 10.8, -0.2, sdss_class="DBA") == "DBV_V777_HER"
    assert classify_wd_instability_strip(23579.0, 26742.0, 8.0, 10.4, -0.25, sdss_class="") == "DBV_CAND_NO_SPEC"
    assert classify_wd_instability_strip(float("nan"), float("nan"), float("nan"), 7.38, -0.5, sdss_class="PG1159") == "GW_VIR_DOV"
    assert classify_wd_instability_strip(11500.0, 11500.0, 8.0, 11.6, 0.02, sdss_class="CV") == "OFF_STRIP_WD"
    assert classify_wd_instability_strip(12575.0, 12270.0, 8.0, 11.87, 0.0, sdss_class="DZBA") == "OFF_STRIP_WD"


def test_dbv_cand_no_spec_requires_coherent_period_for_pulsator() -> None:
    """Unconfirmed DBV_CAND_NO_SPEC must not enter PULSATOR on chi2_trim alone, only with coherent <30 min peak."""
    no_coh = _base_wd_row(instability_strip="DBV_CAND_NO_SPEC", ztf_chi2_trim_comb=2.3)
    assert classify_blind_wd_physics(no_coh)[0] == "BLIND_OFFSTRIP_VAR_UNRESOLVED"
    assert classify_final_wd_bucket(no_coh)[0] == BUCKET_UNRESOLVED_OR_SOUTH

    with_coh = _base_wd_row(
        instability_strip="DBV_CAND_NO_SPEC",
        ztf_chi2_trim_comb=3.3,
        ztf_puls_log10_fap=-84.0,
        ztf_puls_lono_log10_fap=-83.9,
        ztf_puls_power=0.586,
        ztf_puls_dual_snr=20.0,
    )
    assert classify_blind_wd_physics(with_coh)[0] == "BLIND_COHERENT_PULSATOR"
    assert classify_final_wd_bucket(with_coh)[0] == BUCKET_PULSATOR

    conf_dbv = _base_wd_row(instability_strip="DBV_V777_HER", gf21_sdss_class="DB", ztf_chi2_trim_comb=2.2)
    assert classify_blind_wd_physics(conf_dbv)[0] == "BLIND_STRIP_MULTIMODE_PULSATOR"


def test_high_freq_harmonic_mask_and_red_noise_dominance_guard() -> None:
    """Regime B harmonic mask catches solar/low-sidereal aliases while preserving real ZZ Ceti peaks."""
    f = np.array([49.0036, 50.0032, 51.0057, 93.2615, 289.8000, 332.0598, 135.4844])
    assert list(is_high_freq_diurnal_harmonic(f)) == [True, True, True, True, False, False, False]

    # Low-frequency red-noise dominance blocks weak high-freq peak (e.g. DA/CV at ~50 c/d).
    red_dom = _base_wd_row(
        instability_strip="DAV_ZZ_CETI",
        ztf_puls_log10_fap=-9.1,
        ztf_puls_lono_log10_fap=-9.7,
        ztf_puls_power=0.061,
        ztf_puls_dual_snr=5.0,
        ztf_low_freq_power=0.322,
    )
    assert classify_blind_wd_physics(red_dom)[0] != "BLIND_COHERENT_PULSATOR"


def test_analyze_ztf_puls_lono_rejects_single_night_concentration() -> None:
    """A strong high-freq wave concentrated entirely inside 1 dense night must fail the LONO gate."""
    rng = np.random.default_rng(31)
    # 220 epochs on 1 single night carrying a strong 121.37 c/d wave (off integer solar harmonic)
    t_dense = 58800.0 + np.linspace(0.05, 0.25, 220)
    y_dense = 16.5 + 0.09 * np.sin(2.0 * np.pi * 121.37 * t_dense) + rng.normal(0.0, 0.015, size=220)
    # 200 flat epochs spread over 100 other nights
    t_flat = 58500.0 + np.arange(200, dtype=float) * 4.3
    t_flat = t_flat[np.floor(t_flat) != 58800.0]
    y_flat = 16.5 + rng.normal(0.0, 0.015, size=len(t_flat))

    t = np.concatenate([t_dense, t_flat])
    y = np.concatenate([y_dense, y_flat])
    order = np.argsort(t)
    t, y = t[order], y[order]
    filt = np.where(np.arange(len(t)) % 2 == 0, "zg", "zr")
    df = pd.DataFrame({
        "oid": np.where(filt == "zg", 1, 2),
        "mjd": t, "mag": y, "magerr": 0.018, "catflags": 0, "filtercode": filt,
    })
    res = analyze_ztf_wd_curve(df, 100.0, 20.0, 0.0, 0.0)
    assert res["ztf_puls_log10_fap"] < -10.0
    assert res["ztf_puls_lono_log10_fap"] > -2.0


def test_offstrip_ultrarapid_routes_to_binary_rot_cv() -> None:
    """Clean multi-night <30 min OFF_STRIP_WD detection routes to BUCKET_BINARY_ROT_CV."""
    row = _base_wd_row(
        instability_strip="OFF_STRIP_WD",
        ztf_puls_log10_fap=-195.8,
        ztf_puls_lono_log10_fap=-194.7,
        ztf_puls_power=0.716,
        ztf_puls_dual_snr=35.9,
        ztf_chi2_trim_comb=6.11,
    )
    fb, bc, _ = classify_final_wd_bucket(row)
    assert bc == "BLIND_ULTRARAPID_OFFSTRIP_ROT_OR_BIN"
    assert fb == BUCKET_BINARY_ROT_CV
