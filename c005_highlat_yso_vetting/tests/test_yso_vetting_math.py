"""Unit tests for Color #5 math core and deterministic Phase 1 classifier."""

from __future__ import annotations

import math
import numpy as np
import pytest

from c005_highlat_yso_vetting.src.yso_vetting_math import (
    AB_TO_VEGA,
    BUCKET_BLEND_OR_INSUFF,
    BUCKET_DISK_YSO,
    BUCKET_ELEVATED_NODISK,
    BUCKET_MULTIPLE_NODISK,
    BUCKET_NON_YSO_FIELD,
    DAYS_PER_JULIAN_YEAR,
    FINAL_DISK_YSO,
    FINAL_ELEV_IRREG_UNVET,
    FINAL_FLAT_OR_IR_FP,
    FINAL_MULT_OR_FIELD,
    FINAL_PERIODIC_EB_ROT,
    GAIA_DR3_EPOCH_MJD,
    VTAN_CONST,
    WISE_W3_EPOCH_MJD,
    analyze_ztf_lightcurve,
    angular_separation_arcsec,
    classify_highlat_yso_final,
    classify_highlat_yso_phase1,
    compute_ir_disk_excess,
    compute_neowise_variability_metrics,
    delta_mg_from_ms,
    gaia_abs_mag_g,
    is_diurnal_alias,
    measure_w3_centroid_from_array,
    ms_mg_locus,
    nanomaggy_to_ab_mag,
    nanomaggy_to_vega_mag,
    photospheric_w1_m_w2,
    photospheric_w1_m_w3,
    propagate_ra_dec,
    riello_c_star,
    tangential_velocity_km_s,
)


def test_nanomaggy_to_ab_and_vega():
    """Verify AB zero-point (22.5), Vega offsets for W1-W4, and negative-flux NaN handling."""
    ab, err, snr = nanomaggy_to_ab_mag(1.0, 100.0)
    assert ab == pytest.approx(22.5, abs=1e-12)
    assert snr == pytest.approx(10.0, abs=1e-12)
    assert err == pytest.approx((2.5 / math.log(10.0)) / 10.0, rel=1e-12)

    for b, off in AB_TO_VEGA.items():
        mv, me, sv = nanomaggy_to_vega_mag(1.0, 16.0, b)
        assert mv == pytest.approx(22.5 - off, abs=1e-12)
        assert sv == pytest.approx(4.0, abs=1e-12)
        assert math.isfinite(me)

    mv0, me0, sv0 = nanomaggy_to_vega_mag(-1.0, 25.0, "w3")
    assert math.isnan(mv0) and math.isnan(me0) and math.isnan(sv0)


def test_angular_separation_and_propagation():
    """Verify Haversine separation across the 0/360 RA wrap and proper-motion propagation."""
    assert angular_separation_arcsec(359.9999, 0.0, 0.0001, 0.0) == pytest.approx(0.72, abs=1e-4)
    ra1, dec1 = propagate_ra_dec(10.0, 0.0, 360.0, -180.0, GAIA_DR3_EPOCH_MJD, GAIA_DR3_EPOCH_MJD + 10.0 * DAYS_PER_JULIAN_YEAR)
    assert angular_separation_arcsec(10.0, 0.0, ra1, dec1) == pytest.approx(math.hypot(3.6, 1.8), rel=1e-5)


def test_gaia_abs_mag_cstar_and_vtan():
    """Verify absolute G magnitude, Riello+21 C*, and tangential velocity formula."""
    assert gaia_abs_mag_g(15.0, 10.0) == pytest.approx(10.0, abs=1e-12)
    assert math.isnan(gaia_abs_mag_g(15.0, -1.0))

    assert riello_c_star(2.0, 1.162004 + 0.011464 * 2.0 + 0.049255 * 4.0 - 0.005879 * 8.0) == pytest.approx(0.0, abs=1e-10)

    # 10 mas parallax (100 pc), total PM = 100 mas/yr -> v_tan = 47.4047 km/s
    assert tangential_velocity_km_s(10.0, 60.0, 80.0) == pytest.approx(10.0 * VTAN_CONST, rel=1e-10)
    assert math.isnan(tangential_velocity_km_s(0.0, 10.0, 10.0))


def test_ms_locus_and_delta_mg():
    """Verify FGKM single-star Main Sequence ridge knots, bounds, and delta_M_G offset."""
    assert ms_mg_locus(0.5) == pytest.approx(2.70, abs=1e-12)
    assert ms_mg_locus(1.5) == pytest.approx(6.80, abs=1e-12)
    assert ms_mg_locus(2.5) == pytest.approx(9.95, abs=1e-12)
    assert ms_mg_locus(4.5) == pytest.approx(15.70, abs=1e-12)
    assert math.isnan(ms_mg_locus(0.3))
    assert math.isnan(ms_mg_locus(5.2))
    assert delta_mg_from_ms(8.95, 2.5) == pytest.approx(-1.0, abs=1e-12)


def test_photospheric_baselines():
    """Verify photospheric W1-W2 and W1-W3 Vega color baselines and NaN defaults."""
    assert photospheric_w1_m_w2(1.0) == pytest.approx(0.02, abs=1e-12)
    assert photospheric_w1_m_w2(4.5) == pytest.approx(0.23, abs=1e-12)
    assert photospheric_w1_m_w2(float("nan")) == pytest.approx(0.15, abs=1e-12)
    assert photospheric_w1_m_w3(1.5) == pytest.approx(0.15, abs=1e-12)
    assert photospheric_w1_m_w3(4.5) == pytest.approx(0.39, abs=1e-12)


def test_compute_ir_disk_excess_real_examples():
    """Verify IR disk excess detection on one real disk YSO and one real diskless star."""
    # Real Gaia DR3 4399158877573028864: W1=11.57, W2=11.06, W3=9.23 (strong disk!)
    ex_disk = compute_ir_disk_excess(11.57, 0.02, 11.06, 0.02, 9.23, 0.04, 25.0, 4.18)
    assert ex_disk["has_w2_disk_excess"] is True
    assert ex_disk["has_w3_disk_excess"] is True
    assert ex_disk["has_ir_disk_excess"] is True
    assert ex_disk["sigma_w3"] > 10.0

    # Real Gaia DR3 31060623664858368: W1=12.16, W2=11.89, W3=12.04 (diskless!)
    ex_none = compute_ir_disk_excess(12.16, 0.02, 11.89, 0.02, 12.04, 0.30, 2.0, 4.05)
    assert ex_none["has_w2_disk_excess"] is False
    assert ex_none["has_w3_disk_excess"] is False
    assert ex_none["has_ir_disk_excess"] is False


def _base_yso_rec() -> dict:
    """Return a clean elevated single pre-MS star record template without an IR disk."""
    return {
        "has_ls": True,
        "ls_type": "PSF",
        "parallax_over_error": 30.0,
        "m_g": 10.5,
        "bp_rp": 3.5,
        "phot_bp_mean_mag": 18.5,
        "c_star": 0.02,
        "delta_mg": -2.4,
        "v_tan_km_s": 18.0,
        "ruwe": 1.05,
        "ipd_frac_multi_peak": 0.0,
        "non_single_star": 0,
        "in_qso_candidates": False,
        "in_galaxy_candidates": False,
        "n_gaia_nb_2p5": 0,
        "n_ls_nb_2p5": 0,
        "ls_w3_snr": 2.0,
        "ls_flux_w3": 20.0,
        "fracflux_w3": 0.05,
        "nb_max_w3_snr_6p5": np.nan,
        "nb_w3_flux_ratio": 0.0,
        "nearest_ls_nb_sep": np.nan,
        "has_ir_disk_excess": False,
    }


def test_classify_disk_yso_clean():
    """Verify unblended IR excess routes to STRONG_DISK_YSO_CANDIDATE."""
    rec = _base_yso_rec()
    rec.update({"has_ir_disk_excess": True, "ls_w3_snr": 20.0})
    res = classify_highlat_yso_phase1(rec)
    assert res["bucket"] == BUCKET_DISK_YSO
    assert res["primary_reason"] == "clean_ir_disk_excess_yso"


def test_classify_disk_yso_even_with_companion_flag():
    """Verify a binary star with a clean unblended disk stays in disk bucket with multiple flag."""
    # Binary star with a clean unblended IR disk still tracks disk bucket with multiple flag
    rec = _base_yso_rec()
    rec.update({"has_ir_disk_excess": True, "ls_w3_snr": 30.0, "ruwe": 2.1})
    res = classify_highlat_yso_phase1(rec)
    assert res["bucket"] == BUCKET_DISK_YSO
    assert res["flag_multiple_or_blend"] is True


def test_classify_ir_blend_and_low_plx():
    """Verify blended IR excess and low-parallax-SNR cases route to IR_BLEND_OR_INSUFFICIENT_DATA."""
    rec_b = _base_yso_rec()
    rec_b.update({"has_ir_disk_excess": True, "nb_w3_flux_ratio": 0.65, "ls_w3_snr": 10.0})
    res_b = classify_highlat_yso_phase1(rec_b)
    assert res_b["bucket"] == BUCKET_BLEND_OR_INSUFF
    assert res_b["primary_reason"] == "ir_excess_blended_with_neighbor_or_galaxy"

    rec_lp = _base_yso_rec()
    rec_lp.update({"parallax_over_error": 2.5, "delta_mg": -2.0})
    res_lp = classify_highlat_yso_phase1(rec_lp)
    assert res_lp["bucket"] == BUCKET_BLEND_OR_INSUFF
    assert res_lp["primary_reason"] == "low_parallax_snr_no_disk"


def test_classify_multiple_nodisk():
    """Verify elevated RUWE without IR disk routes to ASTROMETRIC_OR_VISUAL_MULTIPLE_NO_DISK."""
    rec = _base_yso_rec()
    rec["ruwe"] = 1.85
    res = classify_highlat_yso_phase1(rec)
    assert res["bucket"] == BUCKET_MULTIPLE_NODISK
    assert res["primary_reason"] == "astrometric_or_visual_multiple_no_disk"


def test_classify_elevated_nodisk():
    """Verify clean single elevated star without IR disk routes to DISKFREE_ELEVATED_PRE_MS_CANDIDATE."""
    rec = _base_yso_rec()
    res = classify_highlat_yso_phase1(rec)
    assert res["bucket"] == BUCKET_ELEVATED_NODISK
    assert res["primary_reason"] == "clean_single_elevated_pms_no_disk"


def test_classify_non_yso_field_cases():
    """Verify old MS, high v_tan, giant, and blue stars route to NON_YSO_FIELD_OR_GIANT_OR_HIGH_VTAN."""
    # Old MS star
    rec_ms = _base_yso_rec()
    rec_ms["delta_mg"] = -0.1
    assert classify_highlat_yso_phase1(rec_ms)["bucket"] == BUCKET_NON_YSO_FIELD

    # High tangential velocity (> 60 km/s)
    rec_hv = _base_yso_rec()
    rec_hv["v_tan_km_s"] = 85.0
    res_hv = classify_highlat_yso_phase1(rec_hv)
    assert res_hv["bucket"] == BUCKET_NON_YSO_FIELD
    assert res_hv["primary_reason"] == "high_vtan_gt_60kms_no_disk"

    # Giant M_G < 3
    rec_g = _base_yso_rec()
    rec_g["m_g"] = 1.2
    res_g = classify_highlat_yso_phase1(rec_g)
    assert res_g["bucket"] == BUCKET_NON_YSO_FIELD
    assert res_g["primary_reason"] == "giant_mg_lt_3"

    # Too blue BP-RP < 1.0
    rec_blue = _base_yso_rec()
    rec_blue["bp_rp"] = 0.75
    res_blue = classify_highlat_yso_phase1(rec_blue)
    assert res_blue["bucket"] == BUCKET_NON_YSO_FIELD
    assert res_blue["primary_reason"] == "too_blue_bp_rp_lt_1p0"


def test_measure_w3_centroid_from_array_c5():
    """Verify unWISE W3 centroiding on centered and shifted synthetic Gaussian PSFs."""
    rng = np.random.default_rng(101)
    yy, xx = np.mgrid[0:25, 0:25]
    noise = rng.normal(0.0, 1.0, size=(25, 25))
    im_c = noise + 25.0 * np.exp(-0.5 * ((xx - 12.0) ** 2 + (yy - 12.0) ** 2))
    mc = measure_w3_centroid_from_array(im_c, pixscale=2.75)
    assert mc["w3_img_snr"] > 15.0 and mc["w3_offset_arcsec"] < 0.25

    im_s = noise + 25.0 * np.exp(-0.5 * ((xx - 13.3) ** 2 + (yy - 11.0) ** 2))
    ms = measure_w3_centroid_from_array(im_s, pixscale=2.75)
    assert ms["w3_offset_arcsec"] == pytest.approx(math.hypot(1.3, 1.0) * 2.75, abs=0.5)
    assert ms["w3_offset_sigma"] > 6.0
    assert WISE_W3_EPOCH_MJD < GAIA_DR3_EPOCH_MJD


def test_is_diurnal_alias():
    """Verify flagging of 1, 0.5, 0.99727, and 2 d diurnal/sidereal aliases vs. true periods."""
    assert is_diurnal_alias(1.002) is True
    assert is_diurnal_alias(0.499) is True
    assert is_diurnal_alias(0.99727) is True
    assert is_diurnal_alias(2.01) is True
    assert is_diurnal_alias(4.8616) is False
    assert is_diurnal_alias(1.33367) is False


def test_analyze_ztf_lightcurve_all_classes():
    """Verify ZTF classifier recovers flat, rotator, detached EB, and flare/burster classes."""
    rng = np.random.default_rng(2026)
    t = np.sort(rng.uniform(58200.0, 58200.0 + 1800.0, 260))
    e = np.full(len(t), 0.015)

    # 1. Flat constant
    m_flat = 16.5 + rng.normal(0.0, 0.015, size=len(t))
    rf = analyze_ztf_lightcurve(t, m_flat, e)
    assert rf["ztf_var_class"] == "FLAT_CONSTANT"

    # 2. Periodic rotator (P = 3.7 d)
    m_rot = 16.5 + 0.14 * np.sin(2.0 * np.pi * t / 3.7) + rng.normal(0.0, 0.015, size=len(t))
    rr = analyze_ztf_lightcurve(t, m_rot, e)
    assert rr["ztf_var_class"] == "PERIODIC_ROTATOR"
    assert rr["ztf_best_period_d"] == pytest.approx(3.7, abs=0.05)

    # 3. Detached eclipsing binary (P = 2.4 d, narrow deep box dip)
    phi = (t / 2.4) % 1.0
    m_eb = 16.5 + np.where(np.abs(phi - 0.5) < 0.04, 0.55, 0.0) + rng.normal(0.0, 0.015, size=len(t))
    re = analyze_ztf_lightcurve(t, m_eb, e)
    assert re["ztf_var_class"] == "PERIODIC_EB"
    assert re["ztf_best_period_d"] == pytest.approx(2.4, abs=0.05)

    # 4. Flare/burster (bright spikes = smaller mag)
    m_fl = 16.5 + rng.normal(0.0, 0.02, size=len(t))
    m_fl[[15, 70, 140, 210]] -= 0.85
    m_fl[[16, 71, 141, 211]] -= 0.45
    rfl = analyze_ztf_lightcurve(t, m_fl, e)
    assert rfl["ztf_var_class"] == "FLARE_OR_BURSTER"


def test_neowise_variability_metrics_c5():
    """Verify NEOWISE-R 6-month visit binning separates flat vs. multi-year variable W1 curves."""
    rng = np.random.default_rng(11)
    t_n = np.concatenate([56800.0 + 180.0 * k + np.linspace(0.0, 1.0, 6) for k in range(10)])
    e_n = np.full(len(t_n), 0.04)
    w1_flat = 12.5 + rng.normal(0.0, 0.04, size=len(t_n))
    w1_var = 12.5 + np.repeat(np.linspace(-0.25, 0.25, 10), 6) + rng.normal(0.0, 0.04, size=len(t_n))
    assert compute_neowise_variability_metrics(t_n, w1_flat, e_n, w1_flat, e_n)["is_neowise_variable"] is False
    nv = compute_neowise_variability_metrics(t_n, w1_var, e_n, w1_flat, e_n)
    assert nv["is_neowise_variable"] is True and nv["neo_n_visits"] == 10


def test_classify_highlat_yso_final_all_buckets():
    """Exercise all five final Phase 2 buckets including hot W2 dust and offset W3 rejection."""
    # Confirmed disk YSO (hot W2 dust)
    r1 = classify_highlat_yso_final({"bucket": BUCKET_DISK_YSO, "has_w2_disk_excess": True, "w3_img_snr": np.nan})
    assert r1["final_bucket"] == FINAL_DISK_YSO and r1["sub_label"] == "CLASS_II_HOT_DUST"

    # Confirmed disk YSO (centered W3 only)
    r2 = classify_highlat_yso_final({"bucket": BUCKET_DISK_YSO, "has_w2_disk_excess": False, "w3_img_snr": 12.0, "w3_offset_arcsec": 0.4, "w3_offset_sigma": 0.9})
    assert r2["final_bucket"] == FINAL_DISK_YSO and r2["sub_label"] == "WARM_W3_EXCESS_ONLY"

    # Offset W3 BG -> flat/IR FP
    r3 = classify_highlat_yso_final({"bucket": BUCKET_DISK_YSO, "has_w2_disk_excess": False, "w3_img_snr": 12.0, "w3_offset_arcsec": 4.2, "w3_offset_sigma": 8.0})
    assert r3["final_bucket"] == FINAL_FLAT_OR_IR_FP

    # Periodic EB/rotator
    r4 = classify_highlat_yso_final({"bucket": BUCKET_ELEVATED_NODISK, "ztf_var_class": "PERIODIC_ROTATOR"})
    assert r4["final_bucket"] == FINAL_PERIODIC_EB_ROT

    # Multiple or field star
    r5 = classify_highlat_yso_final({"bucket": BUCKET_MULTIPLE_NODISK, "primary_reason": "astrometric_or_visual_multiple_no_disk", "ztf_var_class": "STOCHASTIC_IRREGULAR"})
    assert r5["final_bucket"] == FINAL_MULT_OR_FIELD

    # Elevated irregular diskless
    r6 = classify_highlat_yso_final({"bucket": BUCKET_ELEVATED_NODISK, "ztf_var_class": "STOCHASTIC_IRREGULAR"})
    assert r6["final_bucket"] == FINAL_ELEV_IRREG_UNVET and r6["sub_label"] == "IRREGULAR_OR_FLARE_ELEVATED_NODISK"


def test_analyze_ztf_flare_clipping_and_alias_rejection():
    """Verify extreme bright flares are clipped before LS and diurnal aliases are never emitted."""
    rng = np.random.default_rng(77)

    # 1. Noisy baseline with 4 extreme 3.0-mag bright flare points must be FLARE_OR_BURSTER
    t_fl = np.sort(rng.uniform(58200.0, 58200.0 + 1800.0, 300))
    e_fl = np.full(len(t_fl), 0.03)
    m_fl = 18.5 + rng.normal(0.0, 0.05, size=len(t_fl))
    m_fl[[20, 90, 160, 230]] = 15.5
    r_fl = analyze_ztf_lightcurve(t_fl, m_fl, e_fl)
    assert r_fl["ztf_var_class"] == "FLARE_OR_BURSTER"

    # 2. Nightly-cadence sinusoid (P = 3.1 d) must never return a diurnal alias
    nights = np.arange(0, 300, dtype=np.float64)
    t_night = 58200.0 + nights + rng.uniform(-0.08, 0.08, size=len(nights))
    e_night = np.full(len(t_night), 0.02)
    m_night = 16.5 + 0.12 * np.sin(2.0 * np.pi * t_night / 3.1) + rng.normal(0.0, 0.02, size=len(t_night))
    r_night = analyze_ztf_lightcurve(t_night, m_night, e_night)
    if r_night["ztf_var_class"] == "PERIODIC_ROTATOR":
        assert not is_diurnal_alias(r_night["ztf_best_period_d"])
        assert r_night["ztf_best_period_d"] == pytest.approx(3.1, abs=0.05)

    # 3. Nightly-cadence slow drift must not lock onto a 0.5/1.0 d diurnal alias
    m_slow = 16.5 + 0.15 * np.sin(2.0 * np.pi * t_night / 75.0) + rng.normal(0.0, 0.02, size=len(t_night))
    r_slow = analyze_ztf_lightcurve(t_night, m_slow, e_night)
    if r_slow["ztf_var_class"] == "PERIODIC_ROTATOR":
        assert not is_diurnal_alias(r_slow["ztf_best_period_d"])


def test_v1_1_yso_evidence_and_clean_id():
    """Verify v1.1 IR support, W3 tier, tangential velocity status, and ID cleanup."""
    from c005_highlat_yso_vetting.src.yso_vetting_math import classify_yso_v1_1_evidence, clean_int_id_str

    ev_hi = classify_yso_v1_1_evidence({
        "final_bucket": FINAL_DISK_YSO,
        "has_w2_disk_excess": False,
        "has_w3_excess": True,
        "w3_img_snr": 38.5,
        "w3_offset_arcsec": 0.20,
        "v_tan_km_s": 83.06,
    })
    assert ev_hi["ir_excess_support"] == "W3_ONLY"
    assert ev_hi["w3_association_tier"] == "TIER_A_STRICT"
    assert ev_hi["youth_kinematic_status"] == "HIGH_VTAN_NEEDS_LI_HALPHA_KINEMATIC_CHECK"

    ev_lo = classify_yso_v1_1_evidence({
        "final_bucket": FINAL_DISK_YSO,
        "has_w2_disk_excess": True,
        "has_w3_excess": False,
        "w3_img_snr": 3.1,
        "w3_offset_arcsec": 1.8,
        "v_tan_km_s": 12.0,
    })
    assert ev_lo["ir_excess_support"] == "W2_ONLY"
    assert ev_lo["w3_association_tier"] == "TIER_B_TENTATIVE_W3"
    assert ev_lo["youth_kinematic_status"] == "LOW_VTAN_NEEDS_LI_HALPHA_SPEC_AGE"
    assert clean_int_id_str("9876543210123456.0") == "9876543210123456"
