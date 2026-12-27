"""Offline unit tests for Color #21 (``c021_dr4_bh_candidates_vetting``)."""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

C21_ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = C21_ROOT / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from dr4_bh_math import (
    ALL_BUCKETS,
    BUCKET_CLEAN_DORMANT_BH_ZTF_VETTED,
    BUCKET_DORMANT_BH_SOUTH_OR_BRIGHT,
    BUCKET_GAIA_DR4_REFUTED_OR_SPURIOUS_ORBIT,
    BUCKET_GLARE_OR_MASS_GAP_NEEDING_SPECTRA,
    BUCKET_LPV_JITTER_EB_OR_TRIPLE_IMPOSTOR,
    GAIA_DR4_EPOCH_YEAR,
    GAIA_DR4_REF_MJD,
    SAFE_NA_VALUES,
    align_ztf_per_oid,
    analyze_ztf_bh_curve,
    angular_sep_arcsec,
    classify_bright_halo_contamination,
    classify_dr4_bh_candidate,
    classify_vsx_provenance,
    classify_vsx_type_family,
    compute_host_glare_and_roche_metrics,
    compute_longp_permutation_fap,
    compute_neowise_bh_metrics,
    compute_trimmed_chi2_red,
    eggleton_roche_lobe_frac,
    epoch_year_to_mjd,
    estimate_bc_g_from_teff,
    is_lunar_or_diurnal_alias,
    is_self_match_dr3_neighbor,
    parse_bh_notes_flags,
    planck_brightness_ratio,
    propagate_ra_dec,
    repair_utf8_mojibake,
    sanitize_json,
)


def test_repair_utf8_mojibake_and_notes_flags() -> None:
    assert repair_utf8_mojibake("MÃ¼ller-Horn et al. (2025)") == "Müller-Horn et al. (2025)"
    assert repair_utf8_mojibake("Classified as Be or Â³ Cas-type variable") == "Classified as Be or γ Cas-type variable"
    f1 = parse_bh_notes_flags("Classified as Be or Â³ Cas-type variable by the Gaia variability pipeline.", "")
    assert f1["note_is_be_gcas"] is True
    assert f1["is_gaia_refuted"] is False
    f2 = parse_bh_notes_flags("Identified as stripped-star with a Be companion in MÃ¼ller-Horn et al. (2025).", "refuted in literature")
    assert f2["note_is_stripped_be"] is True
    assert f2["is_gaia_refuted"] is True
    f3 = parse_bh_notes_flags("Classified as long period variable by the Gaia variability pipeline.", "")
    assert f3["note_is_lpv"] is True


def test_dr4_epoch_and_coordinate_propagation() -> None:
    assert math.isclose(epoch_year_to_mjd(2017.5), GAIA_DR4_REF_MJD, abs_tol=1e-6)
    r16, d16 = propagate_ra_dec(100.0, 60.0, 100.0, -50.0, from_epoch_yr=GAIA_DR4_EPOCH_YEAR, to_epoch_yr=2016.0)
    # dt = -1.5 yr -> ddec = -(-75 mas) = +0.075"
    assert math.isclose((d16 - 60.0) * 3600.0, 0.075, abs_tol=1e-5)
    # dra * cos(dec) = -150 mas = -0.15"
    assert math.isclose((r16 - 100.0) * math.cos(math.radians(60.0)) * 3600.0, -0.15, abs_tol=1e-5)


def test_split_id_self_match_and_halo_classifier() -> None:
    assert is_self_match_dr3_neighbor("123456789012345678", 14.0, "999999999999999999", 14.1, 0.12) is True
    assert is_self_match_dr3_neighbor("123456789012345678", 14.0, "999999999999999999", 18.0, 0.25) is False
    assert is_self_match_dr3_neighbor("123456789012345678", 14.0, "123456789012345678", 14.0, 1.2) is True
    assert classify_bright_halo_contamination(16.0, 2.0, 17.0) == "GAIA_NEIGHBOR_BLEND_2P5ARC"
    assert classify_bright_halo_contamination(16.0, 18.0, 11.5) == "BRIGHT_STAR_HALO_GLARE_30ARC"
    assert classify_bright_halo_contamination(14.0, 18.0, 15.0) == "CLEAN_ISOLATED"


def test_vsx_provenance_and_na_preservation() -> None:
    assert classify_vsx_provenance("Gaia DR3 4373465352415301632") == "VSX_GAIA_AUTO"
    assert classify_vsx_provenance("V0873 Per") == "VSX_INDEPENDENT"
    assert classify_vsx_provenance("") == "NOT_IN_VSX"
    assert classify_vsx_type_family("NA") == "CV_NOVA"
    assert classify_vsx_type_family("EA/WD") == "ECLIPSER"
    assert classify_vsx_type_family("SRB") == "LPV_MIRA_SR"
    assert classify_vsx_type_family("RVB") == "LPV_MIRA_SR"
    assert classify_vsx_type_family("GCAS:") == "BE_GCAS"


def test_dual_band_glare_solar_bh_vs_supergiant_vs_wd() -> None:
    # Gaia-BH1-like solar-type star + 8.5 Msun BH: companion MS would utterly dominate in G & RVS.
    g_bh1 = compute_host_glare_and_roche_metrics(
        phot_g_mean_mag=13.79, parallax_mas=2.0, abs_g_mag_dereddened=4.64, bp_rp=0.9, bp_rp_dereddened=0.80,
        m1_msun=0.93, m2_msun=8.69, m2_lower_msun=8.49, period_d=185.4, solution_type="AstroSpectroSB1",
    )
    assert g_bh1["host_type"] == "MAIN_SEQUENCE"
    assert g_bh1["fails_ms_glare_veto"] is False
    assert g_bh1["rules_out_single_ms"] is True
    assert g_bh1["rules_out_inner_ms_ms_triple"] is True
    assert g_bh1["roche_overfill_flag"] is False

    # Cool supergiant (M_G,0 = -7.5) with M2 = 6 Msun: B-star easily hides in supergiant's glare!
    g_sg = compute_host_glare_and_roche_metrics(
        phot_g_mean_mag=11.0, parallax_mas=0.3, abs_g_mag_dereddened=-7.5, bp_rp=1.8, bp_rp_dereddened=1.6,
        m1_msun=15.0, m2_msun=float("nan"), m2_lower_msun=6.0, period_d=800.0, solution_type="Orbital",
    )
    assert g_sg["host_type"] == "SUPERGIANT_OR_BRIGHT_GIANT"
    assert g_sg["bc_g_est_mag"] < -0.5  # Cool giant BC_G must be negative!
    assert g_sg["fails_ms_glare_veto"] is True
    assert g_sg["rules_out_single_ms"] is False

    # Exotic WD host (Gaia-BH21-like): rules out single MS and inner MS+MS pair by >1000x!
    g_wd = compute_host_glare_and_roche_metrics(
        phot_g_mean_mag=18.3, parallax_mas=5.0, abs_g_mag_dereddened=11.79, bp_rp=0.32, bp_rp_dereddened=0.32,
        m1_msun=0.37, m2_msun=10.24, m2_lower_msun=9.51, period_d=172.8, solution_type="Orbital", note_is_wd=True,
    )
    assert g_wd["host_type"] == "WHITE_DWARF"
    assert g_wd["fails_ms_glare_veto"] is False
    assert g_wd["eff_single_ms_glare_ratio"] > 1000.0
    assert g_wd["rules_out_inner_ms_ms_triple"] is True


def test_bc_g_planck_and_eggleton_roche() -> None:
    assert estimate_bc_g_from_teff(3000.0) < -1.5
    assert abs(estimate_bc_g_from_teff(5772.0)) < 0.2
    # Hotter star is brighter per unit area at 585 nm than at 860 nm relative to a cool star.
    assert planck_brightness_ratio(15000.0, 4000.0, 585.0) > planck_brightness_ratio(15000.0, 4000.0, 860.0)
    # Equal-mass binary Eggleton Roche lobe is ~0.379.
    assert math.isclose(eggleton_roche_lobe_frac(1.0), 0.3789, abs_tol=0.005)


def test_neowise_subnyquist_w2_ul_safe_and_sep_cut() -> None:
    # Build 12 semi-annual visits (~182 d apart) of a P=480 d LPV + 1 contaminating neighbor at 4.5".
    rows = []
    mjd0 = 56700.0
    for v in range(12):
        t_v = mjd0 + v * 182.6
        w1 = 9.0 + 0.55 * math.sin(2.0 * math.pi * (t_v - mjd0) / 480.0)
        for k in range(5):
            # Intentionally leave w2sigmpro blank (upper limit!) to prove W1 visits are NOT dropped.
            rows.append({
                "ra": 180.0, "dec": 10.0, "mjd": t_v + 0.05 * k,
                "w1mpro": w1, "w1sigmpro": 0.03,
                "w2mpro": 8.5, "w2sigmpro": "",
                "qual_frame": 5, "qi_fact": 1, "saa_sep": 20, "moon_masked": "00", "cc_flags": "0000",
            })
        # Distant 4.5" neighbor frame must be dropped by sep <= 3.0"!
        rows.append({
            "ra": 180.0 + 4.5 / 3600.0 / math.cos(math.radians(10.0)), "dec": 10.0, "mjd": t_v + 0.5,
            "w1mpro": 14.0, "w1sigmpro": 0.03, "w2mpro": 13.5, "w2sigmpro": 0.05,
            "qual_frame": 5, "qi_fact": 1, "saa_sep": 20, "moon_masked": "00", "cc_flags": "0000",
        })
    m = compute_neowise_bh_metrics(pd.DataFrame(rows), ra_2017p5=180.0, dec_2017p5=10.0, max_sep_arcsec=3.0)
    assert m["n_neo_clean_frames"] == 60  # 12 distant 4.5" frames cleanly dropped!
    assert m["n_neo_visits"] == 12
    assert 366.0 <= m["neo_ls_period_d"] <= 1000.0
    assert abs(m["neo_ls_period_d"] - 480.0) < 25.0
    assert m["neo_lpv_or_ir_var_flag"] is True


def test_lunar_diurnal_alias_mask_and_oid_alignment() -> None:
    f_arr = np.array([1.0 - 2.0 / 29.530588, 2.0 - 1.0 / 29.530588, 1.002738, 3.14159])
    mask = is_lunar_or_diurnal_alias(f_arr)
    assert bool(mask[0]) is True  # Trap #14 1.0726 d lunar beat
    assert bool(mask[1]) is True  # Trap #15 0.508 d lunar beat
    assert bool(mask[2]) is True  # Sidereal diurnal
    assert bool(mask[3]) is False  # Clean frequency

    # Per-OID zero-point alignment removes 0.5 mag offset cleanly (Trap #3).
    df = pd.DataFrame({
        "oid": ["1"] * 10 + ["2"] * 10,
        "filtercode": ["zg"] * 10 + ["zr"] * 10,
        "mjd": np.linspace(58500.0, 59500.0, 20),
        "mag": [15.0] * 10 + [15.5] * 10,
        "magerr": [0.02] * 20,
        "catflags": [0] * 20,
    })
    aligned = align_ztf_per_oid(df)
    assert len(aligned) == 20
    assert np.allclose(aligned["y_rel"].to_numpy(), 0.0)


def test_trimmed_chi2_kills_single_frame_glint() -> None:
    y = np.zeros(50)
    y[10] = -1.5  # 1-frame asteroid/glint
    e = np.full(50, 0.05)
    assert compute_trimmed_chi2_red(y, e, n_trim=2) < 0.01


def test_ztf_curve_recovers_quiet_vs_eclipse() -> None:
    rng = np.random.default_rng(7)
    t = np.sort(rng.uniform(58300.0, 59900.0, 140))
    fc = np.where(np.arange(140) % 2 == 0, "zg", "zr")
    df_quiet = pd.DataFrame({
        "oid": np.where(fc == "zg", "1", "2"),
        "filtercode": fc,
        "mjd": t,
        "mag": 14.8 + rng.normal(0.0, 0.015, 140),
        "magerr": np.full(140, 0.015),
        "catflags": np.zeros(140, dtype=int),
    })
    rq = analyze_ztf_bh_curve(df_quiet, p_gaia_d=185.4, phot_g_mean_mag=14.8, source_id="123456789")
    assert rq["ztf_ls_valid"] is False
    assert rq["ztf_bls_valid"] is False
    assert rq["ztf_chi2_trim"] < 2.0

    # Synthetic 1.25 d eclipsing binary (incompatible with P_Gaia=185.4 d).
    ph = ((t - 58300.1) / 1.25 + 0.5) % 1.0 - 0.5
    mag_eb = 14.8 + np.where(np.abs(ph) < 0.025, 0.65, 0.0) + rng.normal(0.0, 0.012, 140)
    # Add 18 clustered in-eclipse epochs across 6 nights.
    t_ex = np.array([58300.1 + 1.25 * k for k in (10, 18, 25, 42, 60, 77)])
    t_all = np.concatenate([t, t_ex])
    fc_all = np.concatenate([fc, ["zg", "zr", "zg", "zr", "zg", "zr"]])
    mag_all = np.concatenate([mag_eb, np.full(6, 15.45)])
    df_eb = pd.DataFrame({
        "oid": np.where(fc_all == "zg", "1", "2"),
        "filtercode": fc_all,
        "mjd": t_all,
        "mag": mag_all,
        "magerr": np.full(len(t_all), 0.015),
        "catflags": np.zeros(len(t_all), dtype=int),
    })
    re = analyze_ztf_bh_curve(df_eb, p_gaia_d=185.4, phot_g_mean_mag=14.8, source_id="987654321")
    assert re["ztf_bls_valid"] is True or re["ztf_ls_valid"] is True


def test_longp_permutation_fap_bounds() -> None:
    rng = np.random.default_rng(1)
    t = np.sort(rng.uniform(58300.0, 59500.0, 60))
    y = rng.normal(0.0, 0.01, 60)
    e = np.full(60, 0.01)
    y[[5, 19, 41]] = 0.25
    pfap = compute_longp_permutation_fap(t, y, e, dep_mag=0.25, dur_d=0.06, n_nights_obs=3, n_trials=40, seed=42)
    assert 0.0 < pfap <= 1.0


def test_all_5_buckets_classification() -> None:
    base = {
        "is_gaia_refuted": False, "refute_reason_clean": "", "in_nss_vim_fl": False,
        "eccentricity": 0.4, "significance": 25.0, "fluxratio": float("nan"), "m2_lower": 8.5,
        "phot_g_mean_mag": 14.0, "nearest_nbr_arcsec": 6.0, "nearest_nbr_gmag": 17.0,
        "note_is_lpv": False, "in_vari_lpv": False, "note_is_eb": False, "in_vari_eb": False,
        "note_is_be_gcas": False, "note_is_stripped_be": False, "vari_best_class": "",
        "vari_best_class_prob": float("nan"), "neo_lpv_or_ir_var_flag": False,
        "neo_w1_saturated": False, "neowise_ir_vetted": True, "n_neo_visits": 20, "neo_w1_range": 0.03,
        "n_ztf_clean": 120, "ztf_saturated_bright": False, "halo_class": "CLEAN_ISOLATED",
        "host_type": "MAIN_SEQUENCE", "ztf_bls_valid": False, "ztf_ls_valid": False,
        "ztf_chi2_trim": 1.1, "ztf_mag_range_98_02": 0.05, "gaia_vs_ztf_period_match": "NO_ZTF_PERIOD",
        "roche_overfill_flag": False, "vsx_provenance": "NOT_IN_VSX", "vsx_type": "",
        "fails_ms_glare_veto": False, "luminous_host_marginal_glare": False,
        "note_is_published_bh": False, "dec": 15.0,
    }
    # Bucket 1
    b1, _, _ = classify_dr4_bh_candidate(base)
    assert b1 == BUCKET_CLEAN_DORMANT_BH_ZTF_VETTED
    # Bucket 2 (southern sky)
    r2 = dict(base, dec=-45.0, n_ztf_clean=0)
    b2, _, _ = classify_dr4_bh_candidate(r2)
    assert b2 == BUCKET_DORMANT_BH_SOUTH_OR_BRIGHT
    # Bucket 3a (supergiant glare)
    r3a = dict(base, host_type="SUPERGIANT_OR_BRIGHT_GIANT", fails_ms_glare_veto=True)
    b3a, sc3a, _ = classify_dr4_bh_candidate(r3a)
    assert b3a == BUCKET_GLARE_OR_MASS_GAP_NEEDING_SPECTRA and "GLARE" in sc3a
    # Bucket 3b (mass-gap M-dwarf 1.97 Msun)
    r3b = dict(base, m2_lower=1.97)
    b3b, sc3b, _ = classify_dr4_bh_candidate(r3b)
    assert b3b == BUCKET_GLARE_OR_MASS_GAP_NEEDING_SPECTRA and "MASS_GAP" in sc3b
    # Bucket 3c (m2_lower = NaN)
    r3c = dict(base, m2_lower=float("nan"))
    b3c, _, _ = classify_dr4_bh_candidate(r3c)
    assert b3c == BUCKET_GLARE_OR_MASS_GAP_NEEDING_SPECTRA
    # Bucket 4 (LPV impostor corroborated by unsaturated IR variability)
    r4 = dict(base, note_is_lpv=True, neo_lpv_or_ir_var_flag=True)
    b4, sc4, tags4 = classify_dr4_bh_candidate(r4)
    assert b4 == BUCKET_LPV_JITTER_EB_OR_TRIPLE_IMPOSTOR and "LPV" in sc4 and "NOTE_LPV" in tags4
    # Bucket 5a (official Gaia refutation)
    r5a = dict(base, is_gaia_refuted=True, refute_reason_clean="bad bootstrap")
    b5a, _, _ = classify_dr4_bh_candidate(r5a)
    assert b5a == BUCKET_GAIA_DR4_REFUTED_OR_SPURIOUS_ORBIT
    # Bucket 5b (extreme e=0.990 + low sig artifact)
    r5b = dict(base, eccentricity=0.9895, significance=5.35, fluxratio=-0.23)
    b5b, _, _ = classify_dr4_bh_candidate(r5b)
    assert b5b == BUCKET_GAIA_DR4_REFUTED_OR_SPURIOUS_ORBIT
    # Negative fluxratio posterior alone (e.g. Gaia-BH1: -0.10 [-0.23, +0.04]) is noise around 0, NOT spurious!
    r1_neg = dict(base, fluxratio=-0.101)
    assert classify_dr4_bh_candidate(r1_neg)[0] == BUCKET_CLEAN_DORMANT_BH_ZTF_VETTED


def test_sanitize_json_strict() -> None:
    obj = {"a": float("nan"), "b": float("inf"), "c": np.int64(42), "d": np.bool_(True)}
    txt = json.dumps(sanitize_json(obj), allow_nan=False)
    assert '"a": null' in txt and '"b": null' in txt and '"c": 42' in txt


def test_master_catalog_invariants_when_present() -> None:
    master = C21_ROOT / "data" / "processed" / "color21_dr4_bh_master.csv"
    summary_p = C21_ROOT / "reports" / "c021_phase2_summary.json"
    if not (master.exists() and summary_p.exists()):
        pytest.skip("Master catalog not generated yet.")
    df = pd.read_csv(master, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
    assert len(df) == 126
    assert df["source_id"].nunique() == 126
    assert all(s.isdigit() and len(s) >= 15 for s in df["source_id"])
    assert pd.to_numeric(df["nearest_nbr_arcsec"], errors="coerce").min() > 0.35
    assert set(df["final_bucket"].unique()).issubset(set(ALL_BUCKETS))
    # Verify Gaia-BH15 (37.4 Msun, Gaia-flagged LPV but modest IR+ZTF amplitude) is in Bucket 3 needing spectra.
    bh15 = df[df["source_id"] == "4144158418573343744"]
    assert len(bh15) == 1
    assert bh15.iloc[0]["final_bucket"] == BUCKET_GLARE_OR_MASS_GAP_NEEDING_SPECTRA
    assert bh15.iloc[0]["sub_class"] == "GAIA_LPV_FLAGGED_MODEST_AMP_NEEDING_SPECTRA"
    # Verify strict RFC-8259 JSON summary matches master table counts.
    js = json.loads(summary_p.read_text(encoding="utf-8"))
    for b in ALL_BUCKETS:
        assert js["bucket_counts"][b] == int((df["final_bucket"] == b).sum())
    # Verify Gaia-BH1, BH2, BH3 land in clean dormant BH Buckets 1 or 2.
    for bname in ("Gaia-BH1", "Gaia-BH2", "Gaia-BH3"):
        row = df[df["gaia_black_hole_name"] == bname]
        assert len(row) == 1
        assert row.iloc[0]["final_bucket"] in (BUCKET_CLEAN_DORMANT_BH_ZTF_VETTED, BUCKET_DORMANT_BH_SOUTH_OR_BRIGHT)
    # Audit invariants: 100% of clean B1+B2 targets rule out single MS with ratio >= 3.0,
    # ZERO saturated W1<7.0 stars carry neo_lpv_or_ir_var_flag=True, and README parity holds.
    clean_b12 = df[df["final_bucket"].isin((BUCKET_CLEAN_DORMANT_BH_ZTF_VETTED, BUCKET_DORMANT_BH_SOUTH_OR_BRIGHT))]
    assert (clean_b12["rules_out_single_ms"].astype(str).str.lower().isin(("true", "1"))).all()
    assert (pd.to_numeric(clean_b12["eff_single_ms_glare_ratio"], errors="coerce") >= 3.0).all()
    sat_rows = df[df["neo_w1_saturated"].astype(str).str.lower().isin(("true", "1"))]
    assert int(sat_rows["neo_lpv_or_ir_var_flag"].astype(str).str.lower().isin(("true", "1")).sum()) == 0
    rel_readme = C21_ROOT / "zenodo_release" / "README.md"
    if rel_readme.exists():
        assert (C21_ROOT / "README.md").read_bytes() == rel_readme.read_bytes()


def test_ms_star_params_scaling_across_regimes() -> None:
    from dr4_bh_math import ms_star_params
    l_m, t_m, r_m = ms_star_params(0.3)
    l_sun, t_sun, r_sun = ms_star_params(1.0)
    l_b, t_b, r_b = ms_star_params(8.0)
    l_o, t_o, r_o = ms_star_params(25.0)
    assert l_m < l_sun < l_b < l_o
    assert t_m < t_sun < t_b < t_o
    assert r_m < r_sun < r_b < r_o
    assert math.isclose(l_sun, 1.0, abs_tol=1e-6)
    assert math.isnan(ms_star_params(-1.0)[0])


def test_roche_overfill_flag_triggers_for_giant_in_tight_orbit() -> None:
    g_over = compute_host_glare_and_roche_metrics(
        phot_g_mean_mag=12.0, parallax_mas=0.5, abs_g_mag_dereddened=-3.5, bp_rp=1.4, bp_rp_dereddened=1.3,
        m1_msun=1.0, m2_msun=5.0, m2_lower_msun=5.0, period_d=2.0, solution_type="SB1",
    )
    assert g_over["roche_overfill_flag"] is True
    assert g_over["r1_over_rl1"] > 1.05


def test_compare_gaia_ztf_period_all_relations() -> None:
    from dr4_bh_math import _compare_gaia_ztf_period
    assert _compare_gaia_ztf_period(10.0, 10.1) == "EXACT_1X"
    assert _compare_gaia_ztf_period(10.0, 5.02) == "ELLIPSOIDAL_HALF_P"
    assert _compare_gaia_ztf_period(10.0, 20.1) == "HARMONIC_2X"
    assert _compare_gaia_ztf_period(2.0, 1.0 / 1.5) == "DIURNAL_BEAT"
    assert _compare_gaia_ztf_period(185.4, 1.25) == "INCOMPATIBLE_INNER_TRIPLE"
    assert _compare_gaia_ztf_period(185.4, float("nan")) == "NO_ZTF_PERIOD"


def test_neowise_quiet_and_short_visit_rejection() -> None:
    rows = []
    for v in range(10):
        t_v = 56700.0 + v * 182.6
        for k in range(5):
            rows.append({
                "ra": 90.0, "dec": 20.0, "mjd": t_v + 0.05 * k,
                "w1mpro": 10.5, "w1sigmpro": 0.02, "w2mpro": 10.4, "w2sigmpro": 0.02,
                "qual_frame": 5, "qi_fact": 1, "saa_sep": 20, "moon_masked": "00", "cc_flags": "0000",
            })
    m = compute_neowise_bh_metrics(pd.DataFrame(rows), ra_2017p5=90.0, dec_2017p5=20.0)
    assert m["n_neo_visits"] == 10
    assert m["neo_lpv_or_ir_var_flag"] is False
    assert m["neo_w1_range"] < 0.05
    # Visits with < 3 frames are ignored.
    df_short = pd.DataFrame(rows[:2])
    assert compute_neowise_bh_metrics(df_short, ra_2017p5=90.0, dec_2017p5=20.0)["n_neo_visits"] == 0


def test_neowise_drops_moon_and_cc_flagged_frames() -> None:
    rows = [
        {"ra": 10.0, "dec": 10.0, "mjd": 57000.0 + 0.05 * k, "w1mpro": 10.0, "w1sigmpro": 0.02,
         "w2mpro": 10.0, "w2sigmpro": 0.02, "qual_frame": 5, "qi_fact": 1, "saa_sep": 20,
         "moon_masked": "11" if k == 0 else "00", "cc_flags": "D000" if k == 1 else "0000"}
        for k in range(5)
    ]
    m = compute_neowise_bh_metrics(pd.DataFrame(rows), ra_2017p5=10.0, dec_2017p5=10.0)
    assert m["n_neo_clean_frames"] == 3
    assert m["n_neo_visits"] == 1


def test_resolve_bls_submultiples_divides_double_period() -> None:
    from dr4_bh_math import _resolve_bls_submultiples
    t = np.linspace(58300.0, 58600.0, 600)
    ph = ((t - 58300.0) / 1.5 + 0.5) % 1.0 - 0.5
    y = np.where(np.abs(ph) < 0.02, 0.5, 0.0)
    dy = np.full_like(y, 0.02)
    p_res = _resolve_bls_submultiples(t, y, dy, 3.0, 58300.0, 0.05)
    assert abs(p_res - 1.5) < 0.05


def test_high_pm_angular_sep_and_wraparound() -> None:
    assert abs(angular_sep_arcsec(359.99, 0.0, 0.01, 0.0) - 72.0) < 0.05
    assert abs(angular_sep_arcsec(120.0, -45.0, 120.0, -45.0)) < 1e-9


def test_estimate_teff_compact_hosts_and_fallback() -> None:
    from dr4_bh_math import estimate_teff_from_bprp0
    assert estimate_teff_from_bprp0(-0.45, "HOT_SUBDWARF") >= 25000.0
    assert 6000.0 <= estimate_teff_from_bprp0(0.32, "WHITE_DWARF") <= 10000.0
    assert math.isnan(estimate_teff_from_bprp0(float("nan")))


def test_ztf_saturated_bright_skips_timing() -> None:
    t = np.linspace(58300.0, 59500.0, 80)
    df = pd.DataFrame({
        "oid": ["1"] * 80, "filtercode": ["zg"] * 40 + ["zr"] * 40,
        "mjd": t, "mag": 11.2 + 0.3 * np.sin(t), "magerr": [0.02] * 80, "catflags": [0] * 80,
    })
    res = analyze_ztf_bh_curve(df, p_gaia_d=10.0, phot_g_mean_mag=11.2, source_id="1")
    assert res["ztf_saturated_bright"] is True
    assert res["ztf_ls_valid"] is False
    assert res["ztf_bls_valid"] is False


def test_clean_targets_csv_and_report_hygiene() -> None:
    clean_p = C21_ROOT / "data" / "processed" / "c021_clean_dormant_bh_targets.csv"
    rep_p = C21_ROOT / "reports" / "c021_final_report.md"
    if not (clean_p.exists() and rep_p.exists()):
        pytest.skip("Outputs not generated yet.")
    dfc = pd.read_csv(clean_p, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
    assert len(dfc) >= 25
    assert dfc["source_id"].nunique() == len(dfc)
    assert "4144158418573343744" not in set(dfc["source_id"])  # Gaia-BH15 excluded!
    txt = rep_p.read_text(encoding="utf-8")
    assert "| nan |" not in txt.lower()
    assert "Müller-Horn" in txt or "Gaia-BH15" in txt


def test_utf8_notes_and_zero_refuted_leaks_in_clean_table() -> None:
    master_p = C21_ROOT / "data" / "processed" / "color21_dr4_bh_master.csv"
    if not master_p.exists():
        pytest.skip("Master catalog not generated yet.")
    df = pd.read_csv(master_p, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
    all_notes = " ".join(df["notes_clean"].fillna("").astype(str).tolist())
    assert "MÃ¼ller" not in all_notes
    assert "Â³ Cas" not in all_notes
    assert "Müller-Horn" in all_notes
    assert "γ Cas" in all_notes
    clean_sub = df[df["final_bucket"].isin((BUCKET_CLEAN_DORMANT_BH_ZTF_VETTED, BUCKET_DORMANT_BH_SOUTH_OR_BRIGHT))]
    assert int(clean_sub["is_gaia_refuted"].astype(str).str.lower().isin(("true", "1")).sum()) == 0
    assert (pd.to_numeric(clean_sub["m2_lower"], errors="coerce") >= 3.0).all()


def test_glare_veto_rejects_ratio_below_1_and_luminous_bstar_below_3() -> None:
    # Hot B-star host with ratio < 1.0 must fail glare veto (no gap in [0.5, 1.0)).
    g_b39 = compute_host_glare_and_roche_metrics(
        phot_g_mean_mag=12.32, parallax_mas=0.17, abs_g_mag_dereddened=-1.54,
        bp_rp=0.1, bp_rp_dereddened=-0.29,
        m1_msun=10.0, m2_msun=7.0, m2_lower_msun=6.5, period_d=120.0, solution_type="Orbital",
    )
    assert g_b39["host_type"] == "LUMINOUS_OB_STAR"
    assert g_b39["eff_single_ms_glare_ratio"] < 3.0
    assert g_b39["fails_ms_glare_veto"] is True

    # Slightly sub-unit giant ratio (0.7-0.96) must ALSO fail glare veto!
    g_sub = compute_host_glare_and_roche_metrics(
        phot_g_mean_mag=12.6, parallax_mas=0.22, abs_g_mag_dereddened=-0.72,
        bp_rp=1.2, bp_rp_dereddened=1.16,
        m1_msun=4.0, m2_msun=4.5, m2_lower_msun=4.2, period_d=250.0, solution_type="Orbital",
    )
    assert g_sub["fails_ms_glare_veto"] is True

    # Luminous B-star with 1.0 <= ratio < 3.0 must fail via 3.0x safety margin & set marginal flag.
    g_b59 = compute_host_glare_and_roche_metrics(
        phot_g_mean_mag=11.57, parallax_mas=0.35, abs_g_mag_dereddened=-0.72,
        bp_rp=0.0, bp_rp_dereddened=-0.18,
        m1_msun=6.0, m2_msun=7.0, m2_lower_msun=6.8, period_d=180.0, solution_type="Orbital",
    )
    assert g_b59["host_type"] == "LUMINOUS_OB_STAR"
    assert g_b59["fails_ms_glare_veto"] is True

    # Main-sequence F/G star with ratio > 3.0 must pass cleanly.
    g_ms = compute_host_glare_and_roche_metrics(
        phot_g_mean_mag=11.5, parallax_mas=1.5, abs_g_mag_dereddened=2.43,
        bp_rp=0.70, bp_rp_dereddened=0.67,
        m1_msun=1.4, m2_msun=4.5, m2_lower_msun=4.0, period_d=90.0, solution_type="Orbital",
    )
    assert g_ms["fails_ms_glare_veto"] is False
    assert g_ms["rules_out_single_ms"] is True


def test_wise_w1_saturation_blocks_false_lpv_flag() -> None:
    rows = []
    mjd0 = 56700.0
    for v in range(12):
        t_v = mjd0 + v * 182.6
        # Synthetic bright saturated giant (W1 ~ 4.5 mag) with 0.9 mag fake scatter & IQR ~ 0.45.
        w1_base = 4.5 + 0.45 * math.sin(2.0 * math.pi * (t_v - mjd0) / 700.0)
        for k, off in enumerate((-0.30, -0.22, 0.0, 0.22, 0.30)):
            rows.append({
                "ra": 180.0, "dec": -30.0, "mjd": t_v + 0.05 * k,
                "w1mpro": w1_base + off, "w1sigmpro": 0.04,
                "w2mpro": 4.2, "w2sigmpro": 0.04,
                "qual_frame": 5, "qi_fact": 1, "saa_sep": 20, "moon_masked": "00", "cc_flags": "0000",
            })
    m = compute_neowise_bh_metrics(pd.DataFrame(rows), ra_2017p5=180.0, dec_2017p5=-30.0, allwise_w1=5.1)
    assert m["neo_w1_saturated"] is True
    assert m["neowise_ir_vetted"] is False
    assert m["neo_lpv_or_ir_var_flag"] is False
    assert m["neowise_vetting_status"] == "SATURATED_W1_LT_7"
    assert m["neo_w1_intra_visit_iqr_med"] >= 0.30


def test_clean_bh_without_neowise_gets_no_ir_tag_not_false_ir_label() -> None:
    row = {
        "is_gaia_refuted": False, "refute_reason_clean": "", "in_nss_vim_fl": False,
        "eccentricity": 0.3, "significance": 20.0, "fluxratio": float("nan"), "m2_lower": 8.0,
        "phot_g_mean_mag": 14.5, "nearest_nbr_arcsec": 6.0, "nearest_nbr_gmag": 18.0,
        "note_is_lpv": False, "in_vari_lpv": False, "note_is_eb": False, "in_vari_eb": False,
        "note_is_be_gcas": False, "note_is_stripped_be": False, "vari_best_class": "",
        "vari_best_class_prob": float("nan"), "neo_lpv_or_ir_var_flag": False,
        "neo_w1_saturated": False, "neowise_ir_vetted": False, "n_neo_visits": 0,
        "n_ztf_clean": 120, "ztf_saturated_bright": False, "halo_class": "CLEAN_ISOLATED",
        "host_type": "MAIN_SEQUENCE", "ztf_bls_valid": False, "ztf_ls_valid": False,
        "ztf_chi2_trim": 1.0, "ztf_mag_range_98_02": 0.05, "gaia_vs_ztf_period_match": "NO_ZTF_PERIOD",
        "roche_overfill_flag": False, "vsx_provenance": "NOT_IN_VSX", "vsx_type": "",
        "fails_ms_glare_veto": False, "luminous_host_marginal_glare": False,
        "note_is_published_bh": False, "dec": 15.0,
    }
    b, _, tags = classify_dr4_bh_candidate(row)
    assert b == BUCKET_CLEAN_DORMANT_BH_ZTF_VETTED
    assert "NO_CLEAN_NEOWISE_IR_COVERAGE" in tags


def test_gaia_lpv_flagged_modest_amp_routes_to_bucket3_while_vsx_rvb_routes_to_bucket4() -> None:
    base = {
        "is_gaia_refuted": False, "refute_reason_clean": "", "in_nss_vim_fl": False,
        "eccentricity": 0.3, "significance": 25.0, "fluxratio": float("nan"), "m2_lower": 35.7,
        "phot_g_mean_mag": 12.9, "nearest_nbr_arcsec": 6.0, "nearest_nbr_gmag": 18.0,
        "note_is_lpv": True, "in_vari_lpv": True, "note_is_eb": False, "in_vari_eb": False,
        "note_is_be_gcas": False, "note_is_stripped_be": False, "vari_best_class": "LPV",
        "vari_best_class_prob": 0.8, "neo_lpv_or_ir_var_flag": False,
        "neo_w1_saturated": False, "neowise_ir_vetted": True, "n_neo_visits": 21, "neo_w1_range": 0.052,
        "n_ztf_clean": 852, "ztf_saturated_bright": False, "halo_class": "CLEAN_ISOLATED",
        "host_type": "SUPERGIANT_OR_BRIGHT_GIANT", "ztf_bls_valid": False, "ztf_ls_valid": False,
        "ztf_chi2_trim": 1.54, "ztf_mag_range_98_02": 0.098, "gaia_vs_ztf_period_match": "NO_ZTF_PERIOD",
        "roche_overfill_flag": False, "vsx_provenance": "NOT_IN_VSX", "vsx_type": "",
        "fails_ms_glare_veto": True, "luminous_host_marginal_glare": True,
        "note_is_published_bh": False, "dec": 10.0,
    }
    b_bh15, sc_bh15, _ = classify_dr4_bh_candidate(base)
    assert b_bh15 == BUCKET_GLARE_OR_MASS_GAP_NEEDING_SPECTRA
    assert sc_bh15 == "GAIA_LPV_FLAGGED_MODEST_AMP_NEEDING_SPECTRA"

    r_rvb = dict(
        base, note_is_lpv=False, in_vari_lpv=False, vari_best_class="", vari_best_class_prob=float("nan"),
        neo_w1_saturated=True, neowise_ir_vetted=False, n_ztf_clean=0,
        vsx_provenance="VSX_INDEPENDENT", vsx_type="RVB", dec=-59.0,
    )
    b_rvb, sc_rvb, tags_rvb = classify_dr4_bh_candidate(r_rvb)
    assert b_rvb == BUCKET_LPV_JITTER_EB_OR_TRIPLE_IMPOSTOR
    assert "LPV" in sc_rvb and "VSX_INDEP_LPV_MIRA_SR" in tags_rvb


def test_joint_rv_consistency_bhoi123_deficit_bh15_backing_and_bhoi075_excess() -> None:
    from dr4_bh_math import compute_joint_rv_consistency
    # Gaia-BHOI-123: K_Gaia=25.52 vs K0~82.93 -> K/K0~0.308 RV deficit alert.
    r123 = compute_joint_rv_consistency(
        solution_type="AstroSpectroSB1",
        semi_major_axis_mas=1.315, parallax_mas=1.9625, tentative_parallax_bias_mas=0.0,
        period_d=125.112, eccentricity=0.0, inclination_deg=90.0,
        semi_amplitude_primary_kms=25.52, significance=30.0,
    )
    assert r123["rv_astrom_status"] == "RV_DEFICIT_ALERT"
    assert r123["rv_k_over_k0_dark"] < 0.65

    # Gaia-BH15: K_Gaia=56.81 vs K0~57.71 -> consistent dark-orbit dynamic backing.
    r15 = compute_joint_rv_consistency(
        solution_type="AstroSpectroSB1",
        semi_major_axis_mas=4.602, parallax_mas=0.3694, tentative_parallax_bias_mas=0.0,
        period_d=2620.75, eccentricity=0.0, inclination_deg=90.0,
        semi_amplitude_primary_kms=56.81, significance=30.0,
    )
    # Approximate check (exact i, e from CSV tested in hygiene test below).
    assert r15["k0_dark_pred_kms"] > 0.0 and math.isfinite(r15["rv_k_over_k0_dark"])

    # Gaia-BHOI-075: K_Gaia=43.61 vs K0=28.20 -> excess secondary light alert.
    r75 = compute_joint_rv_consistency(
        solution_type="AstroSpectroSB1",
        semi_major_axis_mas=0.861, parallax_mas=0.3776, tentative_parallax_bias_mas=0.0,
        period_d=873.53, eccentricity=0.0, inclination_deg=90.0,
        semi_amplitude_primary_kms=43.61, significance=20.0,
    )
    assert r75["rv_astrom_status"] == "RV_EXCESS_SECONDARY_LIGHT"
    assert r75["rv_k_over_k0_dark"] > 1.35

    # Orbital-only solution -> NOT_APPLICABLE.
    ro = compute_joint_rv_consistency(
        solution_type="Orbital",
        semi_major_axis_mas=1.0, parallax_mas=1.0, period_d=100.0,
        eccentricity=0.2, inclination_deg=60.0, semi_amplitude_primary_kms=50.0,
    )
    assert ro["rv_astrom_status"] == "NOT_APPLICABLE"


def test_audit_hygiene_no_minus1_prob_finite_mc_fap_5_overlaps_and_18_7_split() -> None:
    master_p = C21_ROOT / "data" / "processed" / "color21_dr4_bh_master.csv"
    summary_p = C21_ROOT / "reports" / "c021_phase2_summary.json"
    if not (master_p.exists() and summary_p.exists()):
        pytest.skip("Outputs not generated yet.")
    df = pd.read_csv(master_p, dtype={"source_id": str}, keep_default_na=False, na_values=SAFE_NA_VALUES)
    js = json.loads(summary_p.read_text(encoding="utf-8"))

    # Zero -1.0 sentinels in vari_best_class_prob.
    probs = pd.to_numeric(df["vari_best_class_prob"], errors="coerce")
    assert int((probs == -1.0).sum()) == 0

    # Zero exact 0.0 Monte Carlo permutation p-values (Phipson & Smyth 2010: >= 1/(n+1)).
    pfaps = pd.to_numeric(df["ztf_bls_perm_fap"], errors="coerce").dropna()
    assert len(pfaps) >= 1 and (pfaps > 0.0).all()

    # Exact 5 prior overlaps (incl. Gaia-BH6 in c019 ledger).
    assert js["prior_series_overlap_count"] == 5
    assert js["new_unique_stars"] == 121
    ov_ids = {o["source_id"] for o in js["prior_series_overlaps"]}
    assert "482419939396318208" in ov_ids

    # Exact 18/71 = 7 external (incl. 1 ZTF EB) + 11 Gaia/glare-only Level-3 split.
    br = js["benchmark_refuted_level3"]
    assert br["refuted_with_any_additional_flag"] == 18
    assert br["refuted_with_external_survey_indicator"] == 7
    assert br["refuted_with_ztf_eclipses"] == 1
    assert br["refuted_gaia_or_glare_only"] == 11

    # Exact K/K0 checks on master CSV rows.
    b123 = df[df["gaia_black_hole_candidate_id"] == "Gaia-BHOI-123"].iloc[0]
    assert b123["rv_astrom_status"] == "RV_DEFICIT_ALERT"
    assert abs(float(b123["rv_k_over_k0_dark"]) - 0.308) < 0.01
    b15 = df[df["gaia_black_hole_name"] == "Gaia-BH15"].iloc[0]
    assert b15["rv_astrom_status"] == "CONSISTENT_DARK_ORBIT"
    assert abs(float(b15["rv_k_over_k0_dark"]) - 0.984) < 0.01
    b75 = df[df["gaia_black_hole_candidate_id"] == "Gaia-BHOI-075"].iloc[0]
    assert b75["rv_astrom_status"] == "RV_EXCESS_SECONDARY_LIGHT"
    assert abs(float(b75["rv_k_over_k0_dark"]) - 1.546) < 0.01
