"""Unit tests for Color #4 math core and deterministic classifier."""

from __future__ import annotations

import math
import numpy as np
import pytest

from c004_debris_disk_vetting.src.debris_vetting_math import (
    AB_TO_VEGA,
    BUCKET_CLEAN,
    BUCKET_GALAXY_BLEND,
    BUCKET_NON_MDWARF,
    BUCKET_OUTSIDE,
    BUCKET_W3_VANISHES,
    CATWISE2020_PM_EPOCH_MJD,
    DAYS_PER_JULIAN_YEAR,
    FINAL_GOLD,
    FINAL_NON_MD_OR_OUT,
    FINAL_OFFSET_BG,
    FINAL_OPT_BLEND,
    FINAL_W3_VANISH,
    GAIA_DR3_EPOCH_MJD,
    WISE_W3_EPOCH_MJD,
    angular_separation_arcsec,
    catwise_gaia_pm_chi2,
    classify_phase2_final,
    classify_tw17_target,
    compute_neowise_variability_metrics,
    compute_w3_excess,
    compute_ztf_variability_metrics,
    delta_mg_from_ms,
    flux_upper_limit_vega,
    gaia_abs_mag_g,
    is_stationary_catwise_contaminant,
    mdwarf_ms_mg_locus,
    measure_w3_centroid_from_array,
    nanomaggy_to_ab_mag,
    nanomaggy_to_vega_mag,
    photospheric_w1_m_w3,
    propagate_ra_dec,
    riello_c_star,
)


def test_nanomaggy_to_ab_and_vega_offsets():
    """Verify exact AB zero-point (22.5), Vega offsets for W1-W4, NaN handling, and invalid band error."""
    # 1 nanomaggy = 22.5 AB exactly
    mag_ab, mag_err, snr = nanomaggy_to_ab_mag(1.0, 100.0)
    assert mag_ab == pytest.approx(22.5, abs=1e-12)
    assert snr == pytest.approx(10.0, abs=1e-12)
    assert mag_err == pytest.approx((2.5 / math.log(10.0)) / 10.0, rel=1e-12)

    for band, offset in AB_TO_VEGA.items():
        mv, me, sv = nanomaggy_to_vega_mag(1.0, 25.0, band)
        assert mv == pytest.approx(22.5 - offset, abs=1e-12)
        assert sv == pytest.approx(5.0, abs=1e-12)
        assert math.isfinite(me)

    # Non-positive flux or ivar -> NaN
    mag_bad, err_bad, snr_bad = nanomaggy_to_vega_mag(0.0, 100.0, "w3")
    assert math.isnan(mag_bad) and math.isnan(err_bad) and math.isnan(snr_bad)
    mag_bad2, err_bad2, snr_bad2 = nanomaggy_to_vega_mag(5.0, 0.0, "w1")
    assert math.isnan(mag_bad2) and math.isnan(err_bad2) and math.isnan(snr_bad2)

    with pytest.raises(ValueError):
        nanomaggy_to_vega_mag(1.0, 1.0, "w5")


def test_flux_upper_limit_vega():
    """Verify n-sigma Vega upper limits for negative, positive, and invalid-ivar fluxes."""
    # Negative flux clamped to 0: flux_ul = 2 / sqrt(4) = 1.0 nmag -> 22.5 - 5.174
    ul_neg = flux_upper_limit_vega(-3.0, 4.0, "w3", n_sigma=2.0)
    assert ul_neg == pytest.approx(22.5 - AB_TO_VEGA["w3"], abs=1e-12)

    # Positive flux adds n_sigma / sqrt(ivar): 3 + 2/sqrt(1) = 5.0 nmag
    ul_pos = flux_upper_limit_vega(3.0, 1.0, "w3", n_sigma=2.0)
    assert ul_pos == pytest.approx(22.5 - 2.5 * math.log10(5.0) - AB_TO_VEGA["w3"], abs=1e-12)

    # Zero/negative ivar -> NaN
    assert math.isnan(flux_upper_limit_vega(1.0, 0.0, "w3"))
    assert math.isnan(flux_upper_limit_vega(1.0, -2.0, "w3"))


def test_angular_separation_and_propagation():
    """Verify Haversine separation (including RA wrap) and linear proper-motion propagation."""
    assert angular_separation_arcsec(10.0, 20.0, 10.0, 20.0) == pytest.approx(0.0, abs=1e-12)
    # 1 arcsec in Dec
    assert angular_separation_arcsec(150.0, 30.0, 150.0, 30.0 + 1.0 / 3600.0) == pytest.approx(1.0, abs=1e-6)
    # 1 arcsec in RA at equator and wrap-around 359.9999 -> 0.0001
    assert angular_separation_arcsec(359.9999, 0.0, 0.0001, 0.0) == pytest.approx(0.72, abs=1e-4)

    ra1, dec1 = propagate_ra_dec(100.0, 60.0, 360.0, -180.0, GAIA_DR3_EPOCH_MJD, GAIA_DR3_EPOCH_MJD + 10.0 * DAYS_PER_JULIAN_YEAR)
    assert dec1 == pytest.approx(60.0 - 1.8 / 3600.0, abs=1e-9)
    assert angular_separation_arcsec(100.0, 60.0, ra1, dec1) == pytest.approx(math.hypot(3.6, 1.8), rel=1e-5)
    assert CATWISE2020_PM_EPOCH_MJD < GAIA_DR3_EPOCH_MJD


def test_gaia_abs_mag_and_riello_c_star():
    """Verify Gaia absolute G magnitude and all three Riello et al. (2021) C* polynomial branches."""
    # At 100 pc (plx=10 mas), M_G == G - 5
    assert gaia_abs_mag_g(15.0, 10.0) == pytest.approx(10.0, abs=1e-12)
    assert math.isnan(gaia_abs_mag_g(15.0, 0.0))
    assert math.isnan(gaia_abs_mag_g(15.0, -2.5))

    # Spot-check Riello+21 3 branches
    c_blue = riello_c_star(0.0, 1.154360)
    c_mid = riello_c_star(2.0, 1.162004 + 0.011464 * 2.0 + 0.049255 * 4.0 - 0.005879 * 8.0)
    c_red = riello_c_star(4.5, 1.057572 + 0.140537 * 4.5)
    assert c_blue == pytest.approx(0.0, abs=1e-10)
    assert c_mid == pytest.approx(0.0, abs=1e-10)
    assert c_red == pytest.approx(0.0, abs=1e-10)


def test_mdwarf_ms_locus_and_delta_mg():
    """Verify field M-dwarf M_G ridge interpolation, bounds, binary offset, and epoch ordering."""
    assert mdwarf_ms_mg_locus(1.5) == pytest.approx(6.80, abs=1e-12)
    assert mdwarf_ms_mg_locus(2.5) == pytest.approx(9.95, abs=1e-12)
    assert mdwarf_ms_mg_locus(4.5) == pytest.approx(15.70, abs=1e-12)
    # Midpoint between 2.2 (9.05) and 2.5 (9.95)
    assert mdwarf_ms_mg_locus(2.35) == pytest.approx(9.50, abs=1e-12)
    # Out of range -> NaN
    assert math.isnan(mdwarf_ms_mg_locus(1.2))
    assert math.isnan(mdwarf_ms_mg_locus(5.1))
    # Equal-mass binary sits ~0.75 mag brighter (negative delta_mg)
    assert delta_mg_from_ms(9.20, 2.5) == pytest.approx(-0.75, abs=1e-12)
    assert WISE_W3_EPOCH_MJD < CATWISE2020_PM_EPOCH_MJD < GAIA_DR3_EPOCH_MJD


def test_photospheric_and_w3_excess():
    """Verify photospheric W1-W3 baseline and excess/SNR calculation for normal and dusty M dwarfs."""
    assert photospheric_w1_m_w3(1.5) == pytest.approx(0.15, abs=1e-12)
    assert photospheric_w1_m_w3(4.5) == pytest.approx(0.39, abs=1e-12)
    assert photospheric_w1_m_w3(float("nan")) == pytest.approx(0.25, abs=1e-12)

    # Normal photospheric M dwarf (BP-RP = 2.5 -> base = 0.23)
    w13, ex, sig = compute_w3_excess(13.5, 0.03, 13.27, 0.15, 2.5, phot_scatter=0.15)
    assert w13 == pytest.approx(0.23, abs=1e-12)
    assert ex == pytest.approx(0.0, abs=1e-12)
    assert sig == pytest.approx(0.0, abs=1e-12)

    # Strong warm-IR excess M dwarf
    w13_d, ex_d, sig_d = compute_w3_excess(13.5, 0.03, 11.2, 0.10, 2.5, phot_scatter=0.15)
    assert w13_d == pytest.approx(2.30, abs=1e-12)
    assert ex_d == pytest.approx(2.07, abs=1e-12)
    assert sig_d > 10.0


def test_catwise_pm_chi2_and_stationary_contaminant():
    """Verify Gaia-vs-CatWISE2020 proper-motion chi2 flags stationary background contaminants."""
    # Comoving M dwarf -> False
    assert catwise_gaia_pm_chi2(-50.0, 0.1, 30.0, 0.1, -48.0, 5.0, 32.0, 5.0) == pytest.approx(0.32, abs=1e-3)
    assert not is_stationary_catwise_contaminant(-50.0, 0.1, 30.0, 0.1, -48.0, 5.0, 32.0, 5.0)

    # High-PM star (50 mas/yr) with stationary CatWISE IR centroid (0 +/- 5) -> True
    assert is_stationary_catwise_contaminant(50.0, 0.2, 0.0, 0.2, 1.0, 5.0, -1.0, 5.0)

    # Low-PM star (< 15 mas/yr) -> False
    assert not is_stationary_catwise_contaminant(8.0, 0.1, 5.0, 0.1, 0.0, 2.0, 0.0, 2.0)

    # Missing/NaN CatWISE -> False
    assert not is_stationary_catwise_contaminant(50.0, 0.1, 0.0, 0.1, float("nan"), 5.0, 0.0, 5.0)


def _base_clean_record() -> dict:
    """Return a minimal TW17 Star #25-like record passing all Phase 1 cleanliness checks."""
    return {
        "has_ls": True,
        "has_gaia": True,
        "ls_type": "PSF",
        "parallax_over_error": 25.0,
        "m_g": 10.4,
        "bp_rp": 2.49,
        "delta_mg": 0.0,
        "pmra_g": 20.0,
        "pmra_g_err": 0.2,
        "pmdec_g": -15.0,
        "pmdec_g_err": 0.2,
        "in_qso_candidates": False,
        "in_galaxy_candidates": False,
        "ruwe": 1.02,
        "non_single_star": 0,
        "ls_w3_snr": 8.1,
        "fracflux_w3": 0.41,
        "rchisq_w3": 1.23,
        "e_w1_m_w3": 2.1,
        "sigma_w3": 7.5,
        "nb_max_w3_snr_6p5": np.nan,
        "nb_w3_flux_ratio": 0.0,
        "n_ls_ext_nb_6p5": 0,
        "n_gaia_nb_2p5": 0,
        "fWcc": "0000",
        "wisemask_w1": 0,
        "wisemask_w2": 0,
        "cw_pmra": 18.0,
        "cw_pmra_err": 6.0,
        "cw_pmdec": -14.0,
        "cw_pmdec_err": 6.0,
    }


def test_classify_tw17_star25_clean():
    """Verify isolated PSF Star #25-like record classifies as CLEAN_WARM_IR_EXCESS_CANDIDATE."""
    # Real TW17 Star #25 parameters: isolated PSF, SNR_W3=8.1, fracW3=0.41, rchisq=1.23
    res = classify_tw17_target(_base_clean_record())
    assert res["bucket"] == BUCKET_CLEAN
    assert not res["flag_galaxy_or_blend"]
    assert not res["flag_w3_vanishes"]
    assert not res["flag_non_mdwarf"]


def test_classify_tw17_star1_galaxy_blend():
    """Verify Star #1-like resolved galaxy neighbor classifies as FALSE_POSITIVE_GALAXY_OR_BLEND."""
    # Real TW17 Star #1 parameters: PSF target + 1.24" EXP galaxy with SNR_W3=7.6, fracW3=0.90
    rec = _base_clean_record()
    rec.update({
        "fracflux_w3": 0.90,
        "nb_max_w3_snr_6p5": 7.6,
        "nb_w3_flux_ratio": 0.95,
        "n_ls_ext_nb_6p5": 2,
    })
    res = classify_tw17_target(rec)
    assert res["bucket"] == BUCKET_GALAXY_BLEND
    assert res["flag_ls_w3_blend"] is True
    assert res["flag_galaxy_or_blend"] is True


def test_classify_extended_target_and_stationary_ir():
    """Verify extended LS morphology and stationary CatWISE IR centroid trigger galaxy/blend flags."""
    rec_ext = _base_clean_record()
    rec_ext["ls_type"] = "EXP"
    res_ext = classify_tw17_target(rec_ext)
    assert res_ext["bucket"] == BUCKET_GALAXY_BLEND
    assert res_ext["flag_target_extended"] is True

    rec_stat = _base_clean_record()
    rec_stat.update({"pmra_g": 45.0, "pmdec_g": 0.0, "cw_pmra": 0.5, "cw_pmra_err": 5.0, "cw_pmdec": 0.0, "cw_pmdec_err": 5.0})
    res_stat = classify_tw17_target(rec_stat)
    assert res_stat["bucket"] == BUCKET_GALAXY_BLEND
    assert res_stat["flag_stationary_ir"] is True


def test_classify_non_mdwarf_giant_and_qso():
    """Verify luminous giants and Gaia QSO candidates classify as NON_MDWARF_GIANT_OR_EXTRAGALACTIC."""
    rec_giant = _base_clean_record()
    rec_giant["m_g"] = 1.5
    res_giant = classify_tw17_target(rec_giant)
    assert res_giant["bucket"] == BUCKET_NON_MDWARF
    assert res_giant["flag_non_mdwarf"] is True

    rec_qso = _base_clean_record()
    rec_qso["in_qso_candidates"] = True
    res_qso = classify_tw17_target(rec_qso)
    assert res_qso["bucket"] == BUCKET_NON_MDWARF
    assert res_qso["primary_reason"] == "gaia_qso_candidate"


def test_classify_w3_vanishes_and_artifact():
    """Verify vanished Tractor W3 flux and bad WISE contamination flags trigger W3-vanishes bucket."""
    rec_van = _base_clean_record()
    rec_van.update({"ls_w3_snr": 1.2, "e_w1_m_w3": 0.3, "sigma_w3": 0.8})
    res_van = classify_tw17_target(rec_van)
    assert res_van["bucket"] == BUCKET_W3_VANISHES
    assert res_van["flag_w3_vanishes"] is True

    rec_art = _base_clean_record()
    rec_art["fWcc"] = "00H0"
    res_art = classify_tw17_target(rec_art)
    assert res_art["bucket"] == BUCKET_W3_VANISHES
    assert res_art["flag_artifact"] is True


def test_classify_outside_ls_and_no_gaia():
    """Verify missing Legacy Survey coverage and missing Gaia matches route to OUTSIDE bucket."""
    rec_nols = _base_clean_record()
    rec_nols["has_ls"] = False
    res_nols = classify_tw17_target(rec_nols)
    assert res_nols["bucket"] == BUCKET_OUTSIDE
    assert res_nols["flag_no_ls"] is True

    rec_nogaia = _base_clean_record()
    rec_nogaia.update({"has_gaia": False, "parallax_over_error": np.nan, "m_g": np.nan, "bp_rp": np.nan})
    res_nogaia = classify_tw17_target(rec_nogaia)
    assert res_nogaia["bucket"] == BUCKET_OUTSIDE
    assert res_nogaia["flag_no_gaia"] is True


def test_flux_competitive_blend_rule():
    """Verify bright real disks survive faint distant neighbors (>2.5\") but flag close ones (<=2.5\")."""
    # Real Upper Sco strong disk (SNR=37.8) + faint background neighbor (SNR=4.8, ratio=0.13) at 3.7" -> CLEAN
    rec_usco = _base_clean_record()
    rec_usco.update({
        "ls_w3_snr": 37.8,
        "ls_flux_w3": 100.0,
        "fracflux_w3": 0.05,
        "nb_max_w3_snr_6p5": 4.8,
        "nb_w3_flux_ratio": 0.13,
        "nearest_ls_nb_sep": 3.7,
        "n_ls_ext_nb_6p5": 1,
    })
    res_u = classify_tw17_target(rec_usco)
    assert res_u["bucket"] == BUCKET_CLEAN
    assert res_u["flag_ls_w3_blend"] is False

    # Same faint neighbor but closer (<= 2.5") -> BLEND
    rec_close = dict(rec_usco)
    rec_close["nearest_ls_nb_sep"] = 2.0
    assert classify_tw17_target(rec_close)["bucket"] == BUCKET_GALAXY_BLEND


def test_distant_giant_mg_upper_bound():
    """Verify 3-sigma distant-giant bound catches clean-RUWE giants while sparing bad-RUWE stars."""
    # recno 446-like: clean RUWE=1.00, G=16.12, plx=0.17, plx_err=0.047 -> plx+3*err=0.31 -> M_G_upper=3.58 < 5.0
    rec_g = _base_clean_record()
    rec_g.update({
        "phot_g_mean_mag": 16.12,
        "parallax": 0.17,
        "parallax_error": 0.047,
        "parallax_over_error": 3.6,
        "m_g": 2.27,
        "bp_rp": 1.47,
        "ruwe": 1.00,
    })
    res_g = classify_tw17_target(rec_g)
    assert res_g["bucket"] == BUCKET_NON_MDWARF
    assert res_g["primary_reason"] == "distant_giant_mg_upper_lt_5"

    # Bad astrometry RUWE=5.66 (recno 203-like) must NOT trigger distant_giant_mg_upper_lt_5
    rec_bad_ruwe = dict(rec_g)
    rec_bad_ruwe.update({"parallax": -3.06, "parallax_error": 0.62, "parallax_over_error": -4.9, "m_g": np.nan, "ruwe": 5.66})
    res_bad = classify_tw17_target(rec_bad_ruwe)
    assert res_bad["bucket"] == BUCKET_CLEAN


def test_measure_w3_centroid_from_array():
    """Verify unWISE W3 sub-pixel centroiding on centered and shifted synthetic Gaussian PSFs."""
    rng = np.random.default_rng(42)
    yy, xx = np.mgrid[0:25, 0:25]
    noise = rng.normal(0.0, 1.0, size=(25, 25))
    # Centered bright Gaussian (sigma=1.0 pix, peak=25)
    im_center = noise + 25.0 * np.exp(-0.5 * ((xx - 12.0) ** 2 + (yy - 12.0) ** 2))
    mc = measure_w3_centroid_from_array(im_center, pixscale=2.75)
    assert mc["w3_img_snr"] > 15.0
    assert mc["w3_offset_arcsec"] < 0.25

    # Shifted bright Gaussian by (dx=+1.3, dy=-1.0) pixels -> offset ~ 4.51" (small discrete-threshold bias < 0.5")
    im_shift = noise + 25.0 * np.exp(-0.5 * ((xx - 13.3) ** 2 + (yy - 11.0) ** 2))
    ms = measure_w3_centroid_from_array(im_shift, pixscale=2.75)
    assert ms["w3_img_snr"] > 15.0
    assert ms["w3_offset_arcsec"] == pytest.approx(math.hypot(1.3, 1.0) * 2.75, abs=0.5)
    assert ms["w3_offset_sigma"] > 6.0


def test_ztf_and_neowise_variability_metrics():
    """Verify flat vs. variable detection for ZTF optical and 6-month-binned NEOWISE-R light curves."""
    rng = np.random.default_rng(7)
    t_z = np.linspace(58200.0, 58200.0 + 5.0 * DAYS_PER_JULIAN_YEAR, 80)
    e_z = np.full(80, 0.02)
    m_flat = 17.5 + rng.normal(0.0, 0.02, size=80)
    m_var = 17.5 + 0.25 * np.sin(2.0 * np.pi * t_z / 4.2) + rng.normal(0.0, 0.02, size=80)
    assert compute_ztf_variability_metrics(t_z, m_flat, e_z)["is_ztf_variable"] is False
    mv = compute_ztf_variability_metrics(t_z, m_var, e_z)
    assert mv["is_ztf_variable"] is True
    assert mv["n_ep"] == 80

    # NEOWISE: 10 visits spaced by 180 days, 6 exposures each
    t_n = np.concatenate([56800.0 + 180.0 * k + np.linspace(0.0, 1.0, 6) for k in range(10)])
    e_n = np.full(len(t_n), 0.04)
    w1_flat = 13.5 + rng.normal(0.0, 0.04, size=len(t_n))
    w1_var = 13.5 + np.repeat(np.linspace(-0.25, 0.25, 10), 6) + rng.normal(0.0, 0.04, size=len(t_n))
    assert compute_neowise_variability_metrics(t_n, w1_flat, e_n, w1_flat, e_n)["is_neowise_variable"] is False
    nv = compute_neowise_variability_metrics(t_n, w1_var, e_n, w1_flat, e_n)
    assert nv["is_neowise_variable"] is True
    assert nv["n_visits"] == 10


def test_classify_phase2_final_all_buckets():
    """Exercise all five final Phase 2 buckets and both GOLD subtypes."""
    base = {
        "bucket": BUCKET_CLEAN,
        "primary_reason": "clean_isolated_psf_w3_excess",
        "w3_img_snr": 10.0,
        "w3_offset_arcsec": 0.6,
        "w3_offset_sigma": 1.2,
        "is_ztf_variable": False,
        "is_neowise_variable": False,
        "flag_elevated_binary_or_pms": False,
    }
    r_quiet = classify_phase2_final(base)
    assert r_quiet["final_bucket"] == FINAL_GOLD
    assert r_quiet["gold_subtype"] == "GOLD_QUIET_MS"

    r_var = classify_phase2_final({**base, "is_ztf_variable": True})
    assert r_var["final_bucket"] == FINAL_GOLD
    assert r_var["gold_subtype"] == "GOLD_VARIABLE_OR_YOUNG_OR_BINARY"

    r_off = classify_phase2_final({**base, "w3_offset_arcsec": 4.2, "w3_offset_sigma": 8.5})
    assert r_off["final_bucket"] == FINAL_OFFSET_BG

    r_dim = classify_phase2_final({**base, "w3_img_snr": 1.8})
    assert r_dim["final_bucket"] == FINAL_W3_VANISH

    r_gal = classify_phase2_final({**base, "bucket": BUCKET_GALAXY_BLEND, "primary_reason": "ls_neighbor_w3_competitive"})
    assert r_gal["final_bucket"] == FINAL_OPT_BLEND

    r_out = classify_phase2_final({**base, "bucket": BUCKET_NON_MDWARF, "primary_reason": "distant_giant_mg_upper_lt_5"})
    assert r_out["final_bucket"] == FINAL_NON_MD_OR_OUT


def test_v1_1_w3_quality_tier_and_clean_id():
    """Verify v1.1 W3 quality tier thresholds and trailing '.0' ID cleanup."""
    from c004_debris_disk_vetting.src.debris_vetting_math import classify_w3_quality_tier, clean_int_id_str

    assert classify_w3_quality_tier(FINAL_GOLD, 6.2, 0.8) == "TIER_A_STRICT_HIGH_SNR_CENTERED"
    assert classify_w3_quality_tier(FINAL_GOLD, 4.9, 0.8) == "TIER_B_MODERATE_LOW_SNR_OR_WIDE"
    assert classify_w3_quality_tier(FINAL_GOLD, 8.0, 2.2) == "TIER_B_MODERATE_LOW_SNR_OR_WIDE"
    assert classify_w3_quality_tier(FINAL_OFFSET_BG, 12.0, 0.5) == "NOT_GOLD"
    assert clean_int_id_str("123456789012345678.0") == "123456789012345678"
    assert clean_int_id_str(float("nan")) == ""
