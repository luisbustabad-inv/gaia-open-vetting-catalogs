"""Unit tests for Color #6 CV vetting mathematical core and 5-bucket classifier."""

from __future__ import annotations

import math
import numpy as np
import pytest

from c006_gaia_cv_vetting.src.cv_vetting_math import (
    AB_TO_VEGA,
    ALL_FINAL_BUCKETS,
    DAYS_PER_JULIAN_YEAR,
    FINAL_CANDIDATE_VALLEY,
    FINAL_CONFIRMED_CV,
    FINAL_FP_FLAT_OR_EXT,
    FINAL_INSUFF_ZTF,
    FINAL_NON_CV_MS,
    GAIA_DR3_EPOCH_MJD,
    VTAN_CONST,
    analyze_cv_ztf_lightcurve,
    angular_separation_arcsec,
    classify_cv_candidate,
    compute_uv_excess,
    delta_mg_from_ms,
    gaia_abs_mag_g,
    is_diurnal_alias,
    ms_mg_locus,
    nanomaggy_to_ab_mag,
    nanomaggy_to_vega_mag,
    propagate_ra_dec,
    riello_c_star,
    tangential_velocity_km_s,
)


def test_nanomaggy_to_ab_and_vega():
    """Verify AB zero-point (22.5), Vega offsets for W1-W4, and invalid-flux NaN handling."""
    ab, err, snr = nanomaggy_to_ab_mag(1.0, 100.0)
    assert ab == pytest.approx(22.5, abs=1e-12)
    assert snr == pytest.approx(10.0, abs=1e-12)
    assert err == pytest.approx((2.5 / math.log(10.0)) / 10.0, rel=1e-12)
    for b, off in AB_TO_VEGA.items():
        mv, _, sv = nanomaggy_to_vega_mag(1.0, 16.0, b)
        assert mv == pytest.approx(22.5 - off, abs=1e-12)
        assert sv == pytest.approx(4.0, abs=1e-12)
    mv0, me0, sv0 = nanomaggy_to_vega_mag(-2.0, 16.0, "w1")
    assert math.isnan(mv0) and math.isnan(me0) and math.isnan(sv0)


def test_angular_separation_and_propagation():
    """Verify Haversine separation across RA 0/360 wrap and linear proper-motion propagation."""
    assert angular_separation_arcsec(359.9999, 0.0, 0.0001, 0.0) == pytest.approx(0.72, abs=1e-4)
    ra1, dec1 = propagate_ra_dec(10.0, 0.0, 360.0, -180.0, GAIA_DR3_EPOCH_MJD, GAIA_DR3_EPOCH_MJD + 10.0 * DAYS_PER_JULIAN_YEAR)
    assert angular_separation_arcsec(10.0, 0.0, ra1, dec1) == pytest.approx(math.hypot(3.6, 1.8), rel=1e-5)
    # NaN proper motions treated as zero displacement
    ra_n, dec_n = propagate_ra_dec(120.0, 15.0, np.nan, np.nan, GAIA_DR3_EPOCH_MJD, GAIA_DR3_EPOCH_MJD + 1000.0)
    assert ra_n == pytest.approx(120.0, abs=1e-10)
    assert dec_n == pytest.approx(15.0, abs=1e-10)


def test_gaia_abs_mag_vtan_and_cstar():
    """Verify Gaia M_G, tangential velocity formula, and Riello+21 C* polynomial."""
    assert gaia_abs_mag_g(15.0, 10.0) == pytest.approx(10.0, abs=1e-12)
    assert math.isnan(gaia_abs_mag_g(15.0, -1.0))
    assert tangential_velocity_km_s(10.0, 60.0, 80.0) == pytest.approx(10.0 * VTAN_CONST, rel=1e-10)
    assert riello_c_star(2.0, 1.162004 + 0.011464 * 2.0 + 0.049255 * 4.0 - 0.005879 * 8.0) == pytest.approx(0.0, abs=1e-10)


def test_ms_locus_and_valley_sign_convention():
    """Verify Main-Sequence ridge knots and that delta_mg > 0 sits BELOW the MS (CV valley)."""
    assert ms_mg_locus(0.0) == pytest.approx(1.20, abs=1e-12)
    assert ms_mg_locus(0.5) == pytest.approx(2.70, abs=1e-12)
    assert ms_mg_locus(2.5) == pytest.approx(9.95, abs=1e-12)
    assert ms_mg_locus(4.5) == pytest.approx(15.70, abs=1e-12)
    assert math.isnan(ms_mg_locus(-0.5))
    assert math.isnan(ms_mg_locus(5.2))
    # Typical CV at BP-RP=0.5 (MS=2.70) has M_G=10.5 -> delta_mg = +7.8 (deep in CV valley!)
    assert delta_mg_from_ms(10.5, 0.5) == pytest.approx(7.80, abs=1e-12)


def test_compute_uv_excess():
    """Verify GALEX UV excess detection for hot CV accretion disks vs. normal cool stars."""
    cv_uv = compute_uv_excess(nuv_mag=18.2, fuv_mag=18.4, g_mag=18.0, bp_rp=0.5)
    assert cv_uv["has_uv_excess"] is True
    assert cv_uv["nuv_m_g"] == pytest.approx(0.2, abs=1e-10)

    cool_star = compute_uv_excess(nuv_mag=23.5, fuv_mag=float("nan"), g_mag=16.5, bp_rp=1.2)
    assert cool_star["has_uv_excess"] is False
    assert cool_star["nuv_m_g"] == pytest.approx(7.0, abs=1e-10)


def test_is_diurnal_alias():
    """Verify diurnal and sidereal sampling alias flagging vs. true orbital periods."""
    assert is_diurnal_alias(1.002) is True
    assert is_diurnal_alias(0.499) is True
    assert is_diurnal_alias(0.99727) is True
    assert is_diurnal_alias(2.01) is True
    assert is_diurnal_alias(0.05826) is False  # WX Cet orbital period
    assert is_diurnal_alias(3.41) is False


def test_dwarf_nova_outburst_detected():
    """Verify a multi-night 2.5-mag dwarf-nova outburst is classified as DWARF_NOVA_OUTBURST."""
    rng = np.random.default_rng(10)
    t = np.sort(rng.uniform(58200.0, 58200.0 + 1800.0, 260))
    e = np.full(len(t), 0.04)
    m = 18.8 + rng.normal(0.0, 0.06, size=len(t))
    # Guarantee at least 4 points inside each multi-night superoutburst (~6 d each, -2.8 mag)
    t[40:44] = [58501.0, 58502.0, 58504.0, 58506.0]
    t[140:144] = [59101.0, 59102.0, 59104.0, 59106.0]
    m[40:44] = [16.0, 16.1, 16.4, 16.9]
    m[140:144] = [15.9, 16.2, 16.5, 17.0]
    order = np.argsort(t)
    t, m = t[order], m[order]
    res = analyze_cv_ztf_lightcurve(t, m, e)
    assert res["ztf_var_class"] == "DWARF_NOVA_OUTBURST"
    assert res["ztf_has_dn_outburst"] is True
    assert res["ztf_n_outburst_nights"] >= 4
    assert res["ztf_n_outburst_events"] >= 2


def test_brief_flare_not_mistaken_for_dwarf_nova():
    """Verify a single-night 1-hour M-dwarf flare becomes BRIEF_FLARE_ONLY, not a dwarf nova."""
    rng = np.random.default_rng(20)
    t = np.sort(rng.uniform(58200.0, 58200.0 + 1800.0, 260))
    e = np.full(len(t), 0.03)
    m = 17.5 + rng.normal(0.0, 0.04, size=len(t))
    # Two rapid observations within 1 hour on a single night
    t[100] = 58800.20
    t[101] = 58800.23
    m[100] = 15.8
    m[101] = 16.4
    order = np.argsort(t)
    res = analyze_cv_ztf_lightcurve(t[order], m[order], e)
    assert res["ztf_has_dn_outburst"] is False
    assert res["ztf_var_class"] == "BRIEF_FLARE_ONLY"


def test_state_changer_polar_detected():
    """Verify a bimodal high/low-state light curve classifies as STATE_CHANGER_HIGH_AMP."""
    rng = np.random.default_rng(30)
    t = np.sort(rng.uniform(58200.0, 58200.0 + 1800.0, 240))
    e = np.full(len(t), 0.03)
    # High state (~16.5) for first half, low state (~18.3) for second half
    m = np.where(t < 59100.0, 16.5, 18.3) + rng.normal(0.0, 0.08, size=len(t))
    res = analyze_cv_ztf_lightcurve(t, m, e)
    assert res["ztf_has_state_change"] is True
    assert res["ztf_var_class"] == "STATE_CHANGER_HIGH_AMP"


def test_short_period_eclipsing_cv_detected():
    """Verify an ultra-short-period (P=0.085 d = 2.04 h) eclipsing CV recovers its exact period."""
    rng = np.random.default_rng(40)
    t = np.sort(rng.uniform(58200.0, 58200.0 + 1200.0, 280))
    e = np.full(len(t), 0.025)
    p_true = 0.085
    phi = (t / p_true) % 1.0
    m = 17.8 + np.where(np.abs(phi - 0.5) < 0.045, 0.85, 0.0) + rng.normal(0.0, 0.03, size=len(t))
    res = analyze_cv_ztf_lightcurve(t, m, e)
    assert res["ztf_var_class"] == "PERIODIC_EB"
    assert res["ztf_best_period_d"] == pytest.approx(p_true, abs=0.002)


def test_flat_constant_and_insufficient_ztf():
    """Verify white-noise baseline becomes FLAT_CONSTANT and <30 points becomes INSUFFICIENT_ZTF."""
    rng = np.random.default_rng(50)
    t = np.sort(rng.uniform(58200.0, 58200.0 + 1500.0, 200))
    e = np.full(len(t), 0.02)
    m = 17.0 + rng.normal(0.0, 0.02, size=len(t))
    assert analyze_cv_ztf_lightcurve(t, m, e)["ztf_var_class"] == "FLAT_CONSTANT"
    assert analyze_cv_ztf_lightcurve(t[:12], m[:12], e[:12])["ztf_var_class"] == "INSUFFICIENT_ZTF"


def test_diurnal_alias_rejected_on_nightly_cadence():
    """Verify nightly-sampled slow variation never emits a 0.5/1.0 d diurnal alias."""
    rng = np.random.default_rng(60)
    nights = np.arange(0, 260, dtype=np.float64)
    t = 58200.0 + nights + rng.uniform(-0.08, 0.08, size=len(nights))
    e = np.full(len(t), 0.02)
    m = 16.5 + 0.14 * np.sin(2.0 * np.pi * t / 75.0) + rng.normal(0.0, 0.02, size=len(t))
    res = analyze_cv_ztf_lightcurve(t, m, e)
    if res["ztf_var_class"] == "PERIODIC_ROTATOR":
        assert not is_diurnal_alias(res["ztf_best_period_d"])


def test_classify_cv_candidate_all_five_buckets_and_qso_mimic():
    """Exercise all 5 final buckets and verify Gaia in_qso_candidates does NOT reject a blue CV."""
    base_cv = {
        "m_g": 10.8,
        "bp_rp": 0.45,
        "delta_mg": 8.4,
        "pmra": 25.0,
        "pmdec": -12.0,
        "ruwe": 1.05,
        "ipd_frac_multi_peak": 0.0,
        "n_gaia_nb_2p5": 0,
        "ls_type": "PSF",
        "in_qso_candidates": True,  # Must NOT reject nearby blue CV!
        "has_uv_excess": True,
        "ztf_n_ep": 220,
        "ztf_var_class": "DWARF_NOVA_OUTBURST",
        "ztf_best_period_d": np.nan,
    }
    r1 = classify_cv_candidate(base_cv)
    assert r1["final_bucket"] == FINAL_CONFIRMED_CV
    assert r1["sub_label"] == "DWARF_NOVA_OUTBURST"
    assert r1["flag_gaia_qso_blue_mimic"] is True

    r1b = classify_cv_candidate({**base_cv, "ztf_var_class": "STATE_CHANGER_HIGH_AMP"})
    assert r1b["final_bucket"] == FINAL_CONFIRMED_CV and r1b["sub_label"] == "STATE_CHANGER_NL_OR_POLAR"

    r1c = classify_cv_candidate({**base_cv, "ztf_var_class": "PERIODIC_EB", "ztf_best_period_d": 0.085})
    assert r1c["final_bucket"] == FINAL_CONFIRMED_CV and r1c["sub_label"] == "SHORT_PERIOD_ECLIPSING_CV"

    r2 = classify_cv_candidate({**base_cv, "ztf_var_class": "FLICKERING_OR_IRREGULAR"})
    assert r2["final_bucket"] == FINAL_CANDIDATE_VALLEY

    r3 = classify_cv_candidate({
        **base_cv, "m_g": 5.5, "bp_rp": 1.1, "delta_mg": -0.25, "has_uv_excess": False,
        "ztf_var_class": "PERIODIC_ROTATOR", "ztf_best_period_d": 2.4,
    })
    assert r3["final_bucket"] == FINAL_NON_CV_MS and r3["sub_label"] == "MS_PERIODIC_ROTATOR"

    r4 = classify_cv_candidate({**base_cv, "ztf_var_class": "FLAT_CONSTANT"})
    assert r4["final_bucket"] == FINAL_FP_FLAT_OR_EXT

    r4_gal = classify_cv_candidate({
        **base_cv, "ls_type": "EXP", "pmra": 1.0, "pmdec": 1.0, "ztf_var_class": "FLICKERING_OR_IRREGULAR",
    })
    assert r4_gal["final_bucket"] == FINAL_FP_FLAT_OR_EXT and r4_gal["sub_label"] == "EXTENDED_GALAXY_LOW_PM"

    r5 = classify_cv_candidate({**base_cv, "ztf_n_ep": 10, "ztf_var_class": "INSUFFICIENT_ZTF"})
    assert r5["final_bucket"] == FINAL_INSUFF_ZTF and r5["sub_label"] == "UNVETTED_IN_CV_VALLEY"
    assert len(ALL_FINAL_BUCKETS) == 5


def test_v1_1_cv_audit_tags():
    """Verify v1.1 entry-route tagging and explicit VSX EA/WD conflict notes."""
    from c006_gaia_cv_vetting.src.cv_vetting_math import classify_cv_v1_1_audit_tags

    t_eawd = classify_cv_v1_1_audit_tags({
        "final_bucket": FINAL_CONFIRMED_CV,
        "sub_label": "SHORT_PERIOD_ECLIPSING_CV",
        "in_rkcat": False,
        "vsx_cv_group": "VSX_KNOWN_NON_CV",
        "vsx_type": "EA/WD",
        "ztf_n_ep": 200,
    })
    assert t_eawd["cv_entry_route"] == "PHOTOMETRIC_SHORT_PERIOD_EB_VALLEY"
    assert t_eawd["vsx_conflict_note"] == "DETACHED_PRE_CV_EA_WD_IN_CONFIRMED_BUCKET"

    t_rk = classify_cv_v1_1_audit_tags({
        "final_bucket": FINAL_CONFIRMED_CV,
        "sub_label": "DWARF_NOVA_OUTBURST",
        "in_rkcat": True,
        "vsx_cv_group": "VSX_KNOWN_NON_CV",
        "vsx_type": "EB",
        "ztf_n_ep": 300,
    })
    assert t_rk["cv_entry_route"] == "PHOTOMETRIC_OUTBURST"
    assert t_rk["vsx_conflict_note"] == ""
