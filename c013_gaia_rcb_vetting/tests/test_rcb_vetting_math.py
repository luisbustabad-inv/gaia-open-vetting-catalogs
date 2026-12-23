"""Offline unit tests for Color #13 (Gaia DR3 ML RCB vetting) math and classification logic."""

from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

SRC_DIR = Path(__file__).resolve().parents[1] / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from rcb_vetting_math import (
    BUCKET_CANDIDATE_DUSTY_SPECTRA,
    BUCKET_CONFIRMED_STRONG_RCB,
    BUCKET_DUSTFREE_BLENDED_ARTIFACT,
    BUCKET_PERIODIC_LPV_MIRA,
    BUCKET_TRANSIENT_SN_NOVA_YSO,
    angular_sep_arcsec,
    classify_blind_rcb_physics,
    classify_final_rcb_bucket,
    classify_vsx_provenance,
    compute_neowise_metrics,
    compute_ztf_rcb_metrics,
    in_magellanic_cloud,
    is_diurnal_alias,
    propagate_ra_dec,
    sanitize_json,
)


def test_propagate_ra_dec_cos_dec_and_nan_pm() -> None:
    """Linear propagation must divide pmra by cos(dec) and treat NaN proper motion as zero."""
    ra1, dec1 = propagate_ra_dec(100.0, 60.0, 1000.0, -500.0, 51544.5, 51544.5 + 365.25)
    assert math.isclose(ra1 - 100.0, (1000.0 / 3_600_000.0) / math.cos(math.radians(60.0)), rel_tol=1e-6)
    assert math.isclose(dec1 - 60.0, -500.0 / 3_600_000.0, rel_tol=1e-6)

    ra2, dec2 = propagate_ra_dec(200.0, -30.0, float("nan"), float("nan"), 57388.5, 51544.5)
    assert math.isclose(ra2, 200.0, abs_tol=1e-9)
    assert math.isclose(dec2, -30.0, abs_tol=1e-9)


def test_angular_sep_arcsec_exact() -> None:
    """Spherical Haversine separation should match exact arcsecond offsets."""
    assert math.isclose(angular_sep_arcsec(10.0, 20.0, 10.0, 20.0 + 1.0 / 3600.0), 1.0, rel_tol=1e-4)
    assert math.isclose(angular_sep_arcsec(10.0, 60.0, 10.0 + 2.0 / 3600.0, 60.0), 1.0, rel_tol=1e-4)


def test_in_magellanic_cloud_regions() -> None:
    """Classify LMC, SMC, and Galactic coordinates cleanly."""
    assert in_magellanic_cloud(80.894, -69.756) == "LMC"
    assert in_magellanic_cloud(13.187, -72.829) == "SMC"
    assert in_magellanic_cloud(237.082, 28.156) == "GALACTIC"


def test_classify_vsx_provenance_variants() -> None:
    """Separate independent VSX classifications from automated Gaia DR2/DR3 copies."""
    assert classify_vsx_provenance(None) == "NOT_IN_VSX"
    assert classify_vsx_provenance("") == "NOT_IN_VSX"
    assert classify_vsx_provenance("Gaia DR3 5255601809101588096") == "VSX_GAIA_AUTO"
    assert classify_vsx_provenance("Gaia DR2 5962697118452441088") == "VSX_GAIA_AUTO"
    assert classify_vsx_provenance("R CrB") == "VSX_INDEPENDENT"
    assert classify_vsx_provenance("V5667 Sgr") == "VSX_INDEPENDENT"


def test_neowise_metrics_filters_moon_masked_and_detects_mira() -> None:
    """NEOWISE analyzer should drop moon-masked frames and recover a sub-Nyquist Mira sinusoid."""
    rows = []
    mjds_base = 57000.0 + np.arange(14) * 182.625
    period = 420.0
    for mv in mjds_base:
        val = 8.0 + 1.1 * np.sin(2.0 * np.pi * (mv - 57000.0) / period)
        for k in range(4):
            rows.append({
                "mjd": mv + k * 0.05,
                "w1mpro": val,
                "w1sigmpro": 0.03,
                "w2mpro": val - 1.2,
                "w2sigmpro": 0.03,
                "qual_frame": 5,
                "qi_fact": 1,
                "saa_sep": 20,
                "moon_masked": "00",
            })
        # Inject one bad moon-masked outlier frame that must be ignored.
        rows.append({
            "mjd": mv + 0.3,
            "w1mpro": 14.0,
            "w1sigmpro": 0.03,
            "w2mpro": 13.0,
            "w2sigmpro": 0.03,
            "qual_frame": 5,
            "qi_fact": 1,
            "saa_sep": 20,
            "moon_masked": "11",
        })
    res = compute_neowise_metrics(pd.DataFrame(rows))
    assert res["n_neo_obs"] == 14 * 4
    assert res["n_neo_visits"] == 14
    assert 366.0 <= res["neo_ls_period_d"] <= 1000.0
    assert res["neo_ls_r2"] > 0.90
    assert math.isclose(res["neo_w1w2_med"], 1.2, abs_tol=0.05)


def test_neowise_metrics_empty_and_short() -> None:
    """Empty or tiny NEOWISE tables should return zero counts without raising."""
    res = compute_neowise_metrics(pd.DataFrame())
    assert res["n_neo_obs"] == 0
    assert res["n_neo_visits"] == 0
    assert math.isnan(res["neo_ls_r2"])


def test_ztf_metrics_resists_single_frame_glint() -> None:
    """3rd-faintest fade metric must ignore a single spurious faint outlier frame."""
    mjds = 58200.0 + np.linspace(0, 1200, 30)
    mags = np.full(30, 15.0)
    mags[5] = 20.5  # single glitch
    mags[15] = 19.8  # 2nd glitch
    mags[20] = 15.2  # real 3rd-faintest baseline point
    df = pd.DataFrame({
        "oid": 1,
        "mjd": mjds,
        "mag": mags,
        "magerr": 0.03,
        "catflags": 0,
        "filtercode": "zr",
    })
    res = compute_ztf_rcb_metrics(df, 100.0, 20.0, 0.0, 0.0)
    assert res["n_ztf_r"] == 30
    assert res["ztf_max_fade_r"] < 0.5


def test_blind_classifier_true_rcb_and_impostors() -> None:
    """Blind physics classifier should separate true dusty RCBs from SN/Nova/Mira/ROT/UXOR."""
    rcb = {
        "w1_w2": 1.25, "w2_w3": 1.60, "neo_w1w2_med": 1.20, "neo_w1_range": 1.15,
        "neo_ls_r2": 0.55, "n_neo_visits": 16, "range_mag_g_fov": 5.2, "skewness_mag_g_fov": 1.1,
        "ztf_max_fade_r": 4.0, "parallax_over_error": 1.5, "abs_mag_g": float("nan"),
    }
    assert classify_blind_rcb_physics(rcb)[0] == "BLIND_RCB_LIKE"

    nova = dict(rcb, range_mag_g_fov=9.5, skewness_mag_g_fov=-1.2)
    assert classify_blind_rcb_physics(nova)[0] == "BLIND_TRANSIENT_SN_NOVA"

    sn = dict(rcb, w1_w2=float("nan"), n_neo_visits=2, neo_w1w2_med=0.1)
    assert classify_blind_rcb_physics(sn)[0] == "BLIND_TRANSIENT_SN_NOVA"

    rot = dict(rcb, w1_w2=0.01, neo_w1w2_med=0.0, neo_w1_range=0.14)
    assert classify_blind_rcb_physics(rot)[0] == "BLIND_DUSTFREE_NON_RCB"

    mira = dict(rcb, neo_ls_r2=0.92)
    assert classify_blind_rcb_physics(mira)[0] == "BLIND_PERIODIC_LPV"

    hh_per = dict(rcb, parallax_over_error=29.4, abs_mag_g=3.76, neo_w1_range=0.29)
    assert classify_blind_rcb_physics(hh_per)[0] == "BLIND_NEARBY_YSO_OR_DWARF"


def test_final_classifier_ignores_vsx_gaia_auto_and_preserves_na_nova() -> None:
    """VSX_GAIA_AUTO must never override bad physics, and VSX 'NA' must map to transient bucket."""
    auto_impostor = {
        "vsx_provenance": "VSX_GAIA_AUTO", "vsx_type": "RCB", "t2022_match": False,
        "w1_w2": -0.30, "w2_w3": 3.85, "neo_w1w2_med": 0.25, "neo_w1_range": 0.95,
        "neo_ls_r2": 0.99, "n_neo_visits": 15, "range_mag_g_fov": 4.2, "skewness_mag_g_fov": 0.36,
    }
    fb, bc, _ = classify_final_rcb_bucket(auto_impostor)
    assert bc == "BLIND_DUSTFREE_NON_RCB"
    assert fb == BUCKET_DUSTFREE_BLENDED_ARTIFACT

    nova_na = {
        "vsx_provenance": "VSX_INDEPENDENT", "vsx_type": "NA", "t2022_match": False,
        "w1_w2": float("nan"), "neo_w1w2_med": 0.48, "neo_w1_range": 3.55,
        "n_neo_visits": 10, "range_mag_g_fov": 4.5, "skewness_mag_g_fov": -0.8,
    }
    assert classify_final_rcb_bucket(nova_na)[0] == BUCKET_TRANSIENT_SN_NOVA_YSO


def test_final_classifier_flags_hh_per_outlier_and_promotes_strong_auto_rcb() -> None:
    """HH Per luminosity outlier moves to spectra bucket; dusty aperiodic auto-copy becomes strong RCB."""
    hh_per = {
        "vsx_provenance": "VSX_INDEPENDENT", "vsx_type": "RCB", "t2022_match": False,
        "w1_w2": 0.84, "w2_w3": 2.60, "neo_w1w2_med": 0.79, "neo_w1_range": 0.29,
        "neo_ls_r2": 0.56, "n_neo_visits": 16, "range_mag_g_fov": 0.55, "skewness_mag_g_fov": 0.35,
        "parallax_over_error": 29.4, "abs_mag_g": 3.76,
    }
    fb, _, rsn = classify_final_rcb_bucket(hh_per)
    assert fb == BUCKET_CANDIDATE_DUSTY_SPECTRA
    assert "UXOR_SUSPECT" in rsn

    strong_auto = {
        "vsx_provenance": "VSX_GAIA_AUTO", "vsx_type": "RCB", "t2022_match": False,
        "w1_w2": 1.62, "w2_w3": 1.53, "neo_w1w2_med": 1.36, "neo_w1_range": 1.51,
        "neo_ls_r2": 0.60, "n_neo_visits": 18, "range_mag_g_fov": 7.56, "skewness_mag_g_fov": 2.31,
        "parallax_over_error": -0.2, "abs_mag_g": float("nan"),
    }
    assert classify_final_rcb_bucket(strong_auto)[0] == BUCKET_CONFIRMED_STRONG_RCB


def test_final_classifier_periodic_mira_bucket() -> None:
    """Known Miras and periodic unvetted auto-copies map to PERIODIC_LPV_MIRA bucket."""
    mira = {
        "vsx_provenance": "VSX_INDEPENDENT", "vsx_type": "M", "t2022_match": False,
        "w1_w2": 0.85, "neo_w1w2_med": 0.82, "neo_w1_range": 1.1, "neo_ls_r2": 0.81,
        "n_neo_visits": 14, "range_mag_g_fov": 3.2, "skewness_mag_g_fov": 0.5,
    }
    assert classify_final_rcb_bucket(mira)[0] == BUCKET_PERIODIC_LPV_MIRA


def test_sanitize_json_replaces_nonfinite() -> None:
    """Non-finite floats and numpy scalars convert cleanly to strict RFC-8259 values."""
    out = sanitize_json({"a": np.float64(float("nan")), "b": np.int64(7), "c": [float("inf"), 1.5]})
    assert out == {"a": None, "b": 7, "c": [None, 1.5]}


def test_neowise_uses_cos_correct_single_visit_exclusion() -> None:
    """Visits with fewer than 3 frames must be excluded from visit medians."""
    df = pd.DataFrame({
        "mjd": [57000.0, 57000.1, 57200.0, 57200.1, 57200.2],
        "w1mpro": [8.0, 8.1, 9.0, 9.1, 9.2],
        "w1sigmpro": [0.02] * 5,
        "w2mpro": [7.0, 7.1, 7.8, 7.9, 8.0],
        "w2sigmpro": [0.02] * 5,
        "qual_frame": 5, "qi_fact": 1, "saa_sep": 20, "moon_masked": "00",
    })
    res = compute_neowise_metrics(df)
    assert res["n_neo_obs"] == 5
    assert res["n_neo_visits"] == 1
    assert math.isclose(res["neo_w1_med"], 9.1, abs_tol=1e-6)


def test_ztf_empty_returns_zero_counts() -> None:
    """Empty ZTF curve returns zero observation counts cleanly."""
    res = compute_ztf_rcb_metrics(pd.DataFrame(), 0.0, 0.0, 0.0, 0.0)
    assert res["n_ztf_tot"] == 0
    assert math.isnan(res["ztf_max_fade_r"])


def test_neowise_metrics_rejects_outer_cone_neighbors_gt_3arcsec() -> None:
    """Per-exposure sep <= 3.0 arcsec filter must reject outer-cone neighbors after PM propagation."""
    ra_g, dec_g, pmra, pmdec = 150.0, -30.0, 120.0, -80.0
    rows = []
    for mv in (57000.0, 57200.0, 57400.0, 57600.0):
        ra_e, dec_e = propagate_ra_dec(ra_g, dec_g, pmra, pmdec, 57388.5, mv)
        # Target detections within 1.0 arcsec (W1 = 8.5)
        for k in range(4):
            rows.append({
                "ra": ra_e + (0.6 / 3600.0) / math.cos(math.radians(dec_e)),
                "dec": dec_e,
                "mjd": mv + k * 0.05,
                "w1mpro": 8.5, "w1sigmpro": 0.02,
                "w2mpro": 7.5, "w2sigmpro": 0.02,
                "qual_frame": 5, "qi_fact": 1, "saa_sep": 20, "moon_masked": "00",
            })
        # Outer-cone neighbor at 4.5 arcsec (W1 = 15.0) must be discarded.
        rows.append({
            "ra": ra_e,
            "dec": dec_e + 4.5 / 3600.0,
            "mjd": mv + 0.5,
            "w1mpro": 15.0, "w1sigmpro": 0.05,
            "w2mpro": 14.0, "w2sigmpro": 0.05,
            "qual_frame": 5, "qi_fact": 1, "saa_sep": 20, "moon_masked": "00",
        })
    res = compute_neowise_metrics(
        pd.DataFrame(rows), ra_g=ra_g, dec_g=dec_g, pmra=pmra, pmdec=pmdec, max_sep_arcsec=3.0
    )
    assert res["n_neo_obs"] == 16
    assert res["n_neo_visits"] == 4
    assert math.isclose(res["neo_w1_med"], 8.5, abs_tol=1e-6)


def test_neowise_metrics_w2_upper_limit_censoring_preserves_w1_visits() -> None:
    """W2 upper limits must not drop clean W1 visits or bias dust classification when AllWISE is dust-free."""
    rows = []
    for i in range(16):
        mv = 57000.0 + i * 182.625
        has_w2_det = i < 8
        for k in range(4):
            rows.append({
                "mjd": mv + k * 0.05,
                "w1mpro": 12.0 if not has_w2_det else 11.2,
                "w1sigmpro": 0.03,
                "w2mpro": 11.5 if not has_w2_det else 10.7,
                "w2sigmpro": float("nan") if not has_w2_det else 0.04,
                "qual_frame": 5, "qi_fact": 1, "saa_sep": 20, "moon_masked": "00",
            })
    res = compute_neowise_metrics(pd.DataFrame(rows))
    assert res["n_neo_visits"] == 16
    assert res["n_neo_w2_visits"] == 8
    assert math.isclose(res["neo_w2_det_frac"], 0.5, abs_tol=1e-6)
    assert math.isclose(res["neo_w1w2_med"], 0.5, abs_tol=1e-6)
    row = dict(
        res,
        w1_w2=-0.30,
        w2_w3=3.85,
        range_mag_g_fov=4.2,
        skewness_mag_g_fov=0.36,
    )
    assert classify_blind_rcb_physics(row)[0] == "BLIND_DUSTFREE_NON_RCB"


def test_neowise_eruptive_decay_blocks_strong_rcb_promotion() -> None:
    """A one-shot IR rise followed by unbroken multi-year monotonic decay must stay in spectra bucket."""
    mags = [10.3, 9.2, 7.5] + list(np.linspace(7.55, 8.55, 15))
    rows = []
    for i, w1 in enumerate(mags):
        mv = 56700.0 + i * 182.625
        for k in range(4):
            rows.append({
                "mjd": mv + k * 0.05,
                "w1mpro": w1, "w1sigmpro": 0.02,
                "w2mpro": w1 - 1.1, "w2sigmpro": 0.02,
                "qual_frame": 5, "qi_fact": 1, "saa_sep": 20, "moon_masked": "00",
            })
    res = compute_neowise_metrics(pd.DataFrame(rows))
    assert res["neo_is_eruptive_decay"] is True
    auto_erupt = dict(
        res,
        vsx_provenance="VSX_GAIA_AUTO",
        vsx_type="RCB",
        t2022_match=False,
        w1_w2=1.24,
        w2_w3=1.55,
        range_mag_g_fov=4.67,
        skewness_mag_g_fov=3.87,
        parallax_over_error=0.5,
        abs_mag_g=float("nan"),
    )
    fb, bc, _ = classify_final_rcb_bucket(auto_erupt)
    assert bc == "BLIND_DUSTY_AMBIGUOUS"
    assert fb == BUCKET_CANDIDATE_DUSTY_SPECTRA


def test_ztf_metrics_masks_diurnal_aliases() -> None:
    """Diurnal alias mask should flag solar/sidereal aliases while preserving genuine frequencies."""
    test_f = np.array([1.0 / 3.0, 0.5, 1.0, 1.002738, 2.0, 0.15, 4.35])
    masked = is_diurnal_alias(test_f)
    assert list(masked) == [True, True, True, True, True, False, False]

    rng = np.random.default_rng(42)
    t = 58500.0 + np.arange(80) + rng.uniform(-0.02, 0.02, size=80)
    y = 16.0 + 0.4 * np.sin(2.0 * np.pi * 1.0 * t)
    df = pd.DataFrame({"oid": 1, "mjd": t, "mag": y, "magerr": 0.03, "catflags": 0, "filtercode": "zr"})
    res = compute_ztf_rcb_metrics(df, 100.0, 20.0, 0.0, 0.0)
    assert math.isfinite(res["ztf_ls_period_d"])
    assert not bool(is_diurnal_alias(np.array([1.0 / res["ztf_ls_period_d"]]))[0])
