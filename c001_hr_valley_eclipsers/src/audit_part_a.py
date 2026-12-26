"""Audit part A (offline, uses cached data only):
1. ZTF time-stamp convention test (mjd vs hjd) and correct mid-exposure BJD_TDB.
2. Period "consistency interval" (all deep-eclipse epochs inside one arc, minimal baseline contamination).
3. Monte Carlo false-alarm probability of the eclipse phase coherence (cadence-preserving null).
4. P vs 2P split check and per-band (zg/zr) content of the eclipse window.
5. Completeness margins of the two-segment ADQL pre-filter envelope.
"""

from __future__ import annotations

import json
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from astropy import units as u
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gaia_math as gm
import ztf_analysis as za

ROOT = Path(__file__).resolve().parents[1]
RAW_ZTF = ROOT / "data" / "raw" / "ztf_lc"
PROC = ROOT / "data" / "processed"
OUT_JSON = PROC / "audit_part_a.json"

CONTROL_SID = 1383821420340997248
CONTROL_VSX_P = 0.185515296
TARGETS = [
    CONTROL_SID,
    2370288276231298432,
    3575967986576126976,
    3752663151587305728,
    2564954125578601472,
    1128036811987813888,
    6765026180753366400,
]
N_MC = 500


def load_comb(sid: int) -> tuple[pd.DataFrame, dict]:
    """Load and clean the cached ZTF DR light curve for a Gaia source ID."""
    cleaned = za.clean_and_align_ztf(pd.read_csv(RAW_ZTF / f"{sid}.csv"))
    return cleaned["combined"], cleaned


def eclipse_and_base_times_bjd(
    comb: pd.DataFrame, ra_deg: float, dec_deg: float, p_init: float, t0_init: float, thr: float
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Convert ZTF epochs to mid-exposure BJD_TDB and split into eclipse and baseline times."""
    ex = (
        pd.to_numeric(comb["exptime"], errors="coerce").fillna(30.0).to_numpy(float)
        if "exptime" in comb.columns
        else np.full(len(comb), 30.0)
    )
    bjd_mid = za.ztf_mjd_to_bjd_tdb_mid(comb["mjd"].to_numpy(float), ex, ra_deg, dec_deg)
    y = comb["y_rel"].to_numpy(float)
    dph_init = ((bjd_mid - t0_init) / p_init + 0.5) % 1.0 - 0.5
    # Restrict eclipse epochs near the initial ephemeris; fall back to all deep points if sparse.
    ecl_mask = (y > thr) & (np.abs(dph_init) <= 0.06)
    if int(ecl_mask.sum()) < 3:
        ecl_mask = y > thr
    ecl = np.sort(bjd_mid[ecl_mask])
    base = np.sort(bjd_mid[np.abs(y) < 0.15])
    return ecl, base, bjd_mid


def night_groups(t_sorted: np.ndarray, gap: float = 0.3) -> list[np.ndarray]:
    """Partition sorted timestamps into distinct observing nights separated by ``gap`` days."""
    if len(t_sorted) == 0:
        return []
    cuts = np.flatnonzero(np.diff(t_sorted) > gap) + 1
    return np.split(t_sorted, cuts)


# ---------------------------------------------------------------- 1. timing
def timing_test(sid: int, ra: float, dec: float) -> dict:
    """Compare IRSA's reported HJD column against UTC-based HJD recomputed from MJD."""
    df = pd.read_csv(RAW_ZTF / f"{sid}.csv")
    df = df[(df["catflags"] == 0) & df["filtercode"].isin(["zg", "zr"])].copy()
    loc = EarthLocation.of_site("Palomar")
    coord = SkyCoord(ra * u.deg, dec * u.deg, frame="icrs")
    t = Time(df["mjd"].to_numpy(float), format="mjd", scale="utc", location=loc)
    ltt_h = t.light_travel_time(coord, kind="heliocentric").to_value(u.day)
    hjd_from_mjd = t.jd + ltt_h  # UTC-based HJD computed from the 'mjd' stamp
    delta_s = (df["hjd"].to_numpy(float) - hjd_from_mjd) * 86400.0
    exptime = float(df["exptime"].median()) if "exptime" in df.columns else np.nan
    return {
        "hjd_minus_hjd_from_mjd_median_s": float(np.median(delta_s)),
        "hjd_minus_hjd_from_mjd_std_s": float(np.std(delta_s)),
        "exptime_median_s": exptime,
    }


def bjd_tdb_mid(mjd: np.ndarray, exptime_s: np.ndarray, ra: float, dec: float) -> np.ndarray:
    """Convert exposure-start UTC MJD stamps to mid-exposure BJD_TDB at Palomar Observatory."""
    loc = EarthLocation.of_site("Palomar")
    coord = SkyCoord(ra * u.deg, dec * u.deg, frame="icrs")
    t_mid = Time(mjd + 0.5 * exptime_s / 86400.0, format="mjd", scale="utc", location=loc)
    ltt_b = t_mid.light_travel_time(coord, kind="barycentric").to_value(u.day)
    return t_mid.tdb.jd + ltt_b


# ------------------------------------------------------ 2. consistency interval
def minimal_arcs(ph: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """ph: (nf, n) phases in [0,1). Return arc start and width of the minimal arc containing all."""
    p = np.sort(ph, axis=1)
    wrap = p[:, :1] + 1.0
    gaps = np.diff(np.concatenate([p, wrap], axis=1), axis=1)
    k = np.argmax(gaps, axis=1)
    n = p.shape[1]
    start = p[np.arange(p.shape[0]), (k + 1) % n]
    width = 1.0 - gaps[np.arange(p.shape[0]), k]
    return start, width


def consistency_interval(ecl: np.ndarray, base: np.ndarray, p0: float, baseline_d: float) -> dict:
    """Find the contiguous period interval minimizing baseline points inside the eclipse arc."""
    f0 = 1.0 / p0
    # Dense scan spanning +/- 3 Rayleigh resolution elements around f0 = 1 / p0.
    freqs = np.linspace(f0 - 3.0 / baseline_d, f0 + 3.0 / baseline_d, 60001)
    nbase = np.empty(len(freqs), dtype=int)
    widths = np.empty(len(freqs))
    t_ref = ecl[0]
    for i in range(0, len(freqs), 2000):
        fb = freqs[i : i + 2000]
        ph_e = np.mod(np.outer(fb, ecl - t_ref), 1.0)
        start, width = minimal_arcs(ph_e)
        ph_b = np.mod(np.outer(fb, base - t_ref), 1.0)
        d = np.mod(ph_b - start[:, None], 1.0)
        nbase[i : i + 2000] = np.sum(d <= width[:, None], axis=1)
        widths[i : i + 2000] = width
    i0 = int(np.argmin(np.abs(freqs - f0)))
    nmin_local = int(nbase.min())
    # contiguous run around the best local minimum closest to f0
    cand = np.flatnonzero(nbase == nmin_local)
    ib = int(cand[np.argmin(np.abs(cand - i0))])
    lo = ib
    while lo - 1 >= 0 and nbase[lo - 1] == nmin_local:
        lo -= 1
    hi = ib
    while hi + 1 < len(freqs) and nbase[hi + 1] == nmin_local:
        hi += 1
    p_lo, p_hi = 1.0 / freqs[hi], 1.0 / freqs[lo]
    return {
        "n_base_in_arc_at_published_P": int(nbase[i0]),
        "arc_width_at_published_P": float(widths[i0]),
        "n_base_in_arc_min": nmin_local,
        "consistency_P_min": float(p_lo),
        "consistency_P_max": float(p_hi),
        "consistency_P_mid": float(0.5 * (p_lo + p_hi)),
        "consistency_half_range_d": float(0.5 * (p_hi - p_lo)),
        "published_P_inside": bool(p_lo <= p0 <= p_hi),
    }


# ------------------------------------------------------------- 3. Monte Carlo
def rmax_over_grid(times: np.ndarray, freqs: np.ndarray, non_alias: np.ndarray) -> float:
    """Compute the maximum Rayleigh phase-coherence statistic R across non-aliased frequencies."""
    trel = times - times[0]
    best = 0.0
    for i in range(0, len(freqs), 50000):
        m = non_alias[i : i + 50000]
        if not np.any(m):
            continue
        fb = freqs[i : i + 50000][m]
        ph = 2.0 * np.pi * np.outer(fb, trel)
        r = np.hypot(np.cos(ph).mean(axis=1), np.sin(ph).mean(axis=1))
        val = float(r.max())
        if val > best:
            best = val
    return best


def main() -> None:
    """Run all offline Part-A audit checks on the 6 confirmed eclipsers and VSX control."""
    ref = pd.read_csv(PROC / "phase2_refined_eclipsers.csv")
    results: dict[str, dict] = {}

    for sid in TARGETS:
        r = ref[ref["source_id"] == sid].iloc[0]
        comb, cleaned = load_comb(sid)
        p_pub = float(r["period_bjd_tdb"])
        t0_bjd = float(r["t0_bjd_tdb"])
        sig_pub = float(r["sigma_period_d"])
        thr = float(r["eclipse_threshold_mag"]) if "eclipse_threshold_mag" in r and pd.notna(r["eclipse_threshold_mag"]) else 0.40
        ecl, base, bjd_mid = eclipse_and_base_times_bjd(
            comb, float(r["ra_j2000"]), float(r["dec_j2000"]), p_pub, t0_bjd, thr
        )
        t_all_bjd = np.sort(bjd_mid)
        baseline_d = float(t_all_bjd[-1] - t_all_bjd[0])
        res: dict = {
            "published_P_bjd_tdb": p_pub,
            "published_P_hjd": float(r["period_d"]),
            "published_sigma_P": sig_pub,
            "ecl_threshold": thr,
        }

        # 1. timing (IRSA hjd - Astropy hjd(mjd) ~ +exptime/2 = +15.0 s)
        res.update(timing_test(sid, float(r["ra_j2000"]), float(r["dec_j2000"])))

        # 2. consistency interval directly on mid-exposure BJD_TDB
        res.update(consistency_interval(ecl, base, p_pub, baseline_d))
        res["understatement_factor"] = res["consistency_half_range_d"] / sig_pub
        res["baseline_veto_prob"] = float((1.0 - res["arc_width_at_published_P"]) ** len(base))
        if sid == CONTROL_SID:
            res["control_vsx_P"] = CONTROL_VSX_P
            res["control_vsx_inside_consistency"] = bool(
                res["consistency_P_min"] <= CONTROL_VSX_P <= res["consistency_P_max"]
            )
            res["control_published_minus_vsx_d"] = p_pub - CONTROL_VSX_P

        # 4a. P vs 2P split of deep-eclipse nights
        reps = np.array([g[0] for g in night_groups(ecl)])
        ph2 = np.mod((reps - reps[0]) / (2.0 * p_pub), 1.0)
        near0 = int(np.sum((ph2 < 0.1) | (ph2 > 0.9)))
        near5 = int(np.sum(np.abs(ph2 - 0.5) < 0.1))
        res["n_eclipse_nights"] = int(len(reps))
        res["fold2P_nights_near_phase0"] = near0
        res["fold2P_nights_near_phase0p5"] = near5

        # 4b. band content inside the published eclipse core (using BJD_TDB + OID-aligned y_rel)
        core = float(r["core_half_phase"])
        fc_arr = comb["filtercode"].astype(str).to_numpy()
        y_comb = comb["y_rel"].to_numpy(float)
        for band in ("zg", "zr"):
            bm = fc_arr == band
            if not np.any(bm):
                res[f"{band}_core_total"] = 0
                res[f"{band}_core_faint"] = 0
                res[f"{band}_core_baselevel"] = 0
                continue
            tb = bjd_mid[bm]
            dm = y_comb[bm]
            dph = np.mod((tb - t0_bjd) / p_pub + 0.5, 1.0) - 0.5
            inc = np.abs(dph) <= core
            res[f"{band}_core_total"] = int(inc.sum())
            res[f"{band}_core_faint"] = int(np.sum(inc & (dm > 0.30)))
            res[f"{band}_core_baselevel"] = int(np.sum(inc & (np.abs(dm) < 0.15)))
            res[f"{band}_core_baselevel_dphi"] = [round(float(x), 4) for x in dph[inc & (np.abs(dm) < 0.15)]]

        # 3. Monte Carlo FAP (cadence-preserving null, one epoch per night, Windows-safe ThreadPoolExecutor)
        freqs_mc = np.arange(1.0 / 15.0, 1.0 / 0.05, 1.0 / (15.0 * baseline_d), dtype=np.float64)
        non_alias_mc = ~np.asarray(za.is_diurnal_alias(freqs_mc, multipliers=(0.5, 1.0, 2.0, 3.0, 4.0)), dtype=bool)
        r_obs = rmax_over_grid(reps, freqs_mc, non_alias_mc)
        nights_all = night_groups(t_all_bjd)
        n_eff = len(reps)
        seeds = np.arange(N_MC) + 1000 * (TARGETS.index(sid) + 1)

        def one_trial(s: int) -> float:
            """Draw n_eff distinct nights at random and return their peak non-aliased R statistic."""
            rng = np.random.default_rng(int(s))
            idx = rng.choice(len(nights_all), size=n_eff, replace=False)
            times = np.sort(np.array([nights_all[j][rng.integers(len(nights_all[j]))] for j in idx]))
            return rmax_over_grid(times, freqs_mc, non_alias_mc)

        with ThreadPoolExecutor(max_workers=8) as ex_pool:
            nulls = np.array(list(ex_pool.map(one_trial, seeds)), dtype=np.float64)

        n_ge = int(np.sum(nulls >= r_obs))
        from scipy.stats import beta as _beta_dist
        res["mc_R_obs"] = r_obs
        res["mc_null_R_median"] = float(np.median(nulls))
        res["mc_null_R_p99"] = float(np.percentile(nulls, 99))
        res["mc_null_R_max"] = float(nulls.max())
        res["mc_n_trials"] = int(N_MC)
        res["mc_n_ge"] = n_ge
        res["mc_fap"] = float((n_ge + 1) / (N_MC + 1))
        res["mc_fap_ul95_onesided"] = 1.0 if n_ge >= int(N_MC) else float(_beta_dist.ppf(0.95, n_ge + 1, int(N_MC) - n_ge))
        res["mc_fap_is_upper_limit"] = bool(n_ge == 0)

        results[str(sid)] = res
        print(
            f"{sid}: P_in={res['published_P_inside']} | nbase_pub={res['n_base_in_arc_at_published_P']} | "
            f"underst={res['understatement_factor']:.2f}x | R_obs={r_obs:.4f} (null_max={nulls.max():.4f}, FAP={res['mc_fap']:.4f})",
            flush=True,
        )

    # 5. ADQL envelope completeness margins
    bounds = json.loads((PROC / "valley_boundaries.json").read_text(encoding="utf-8"))
    ms_c = np.array([n["c_center"] for n in bounds["ms_nodes"]])
    ms_p = np.array([n["mg_p99.5"] for n in bounds["ms_nodes"]])
    wd_c = np.array([n["c_center"] for n in bounds["wd_nodes"]])
    wd_up = np.minimum(
        np.array([n["mg_p0.5"] for n in bounds["wd_nodes"]]),
        np.array([n["mg_median"] for n in bounds["wd_nodes"]]) - gm.EQUAL_BINARY_DELTA_MG,
    )
    cg = np.linspace(0.225, 1.575, 5001)
    env_lo = np.where(cg < 0.825, 5.11 * cg + 1.08, 3.55 * cg + 2.37)
    env_hi = 2.6 * cg + 11.5
    margin_ms = (np.interp(cg, ms_c, ms_p) + 0.50) - env_lo
    margin_wd = env_hi - (np.interp(cg, wd_c, wd_up) - 0.30)
    cut = json.loads((PROC / "cutflow_phase1.json").read_text(encoding="utf-8"))
    results["adql_envelope"] = {
        "min_margin_ms_side_mag": float(margin_ms.min()),
        "color_at_min_ms": float(cg[np.argmin(margin_ms)]),
        "min_margin_wd_side_mag": float(margin_wd.min()),
        "color_at_min_wd": float(cg[np.argmin(margin_wd)]),
        "complete": bool(margin_ms.min() > 0 and margin_wd.min() > 0),
        "published_N0_description": cut["cutflow"][0]["description"],
    }

    OUT_JSON.write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
