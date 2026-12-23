"""Pure deterministic 3-engine math for Color #12: ultra-short WD BLS/RFFT/LS sweep.

Searches cached unclipped dual-band ZTF DR light curves of ~48,487 Gaia DR3 white dwarfs
within 200 pc (``n_ztf >= 60``, inherited from Colors #8 and #9) using three complementary
period-finding engines with homoscedastic quiescent noise weighting (defeating the
``1/magerr^2`` deep-eclipse down-weighting trap):

1. **Engine 1 — 1-minute homoscedastic harmonic-summed RFFT** (``P in [5 min, 5 d]``):
   bins per-OID aligned residuals into 1-min slots (``f_nyq = 720 c/d``), computes
   harmonic sums ``H = 1, 2, 4, 8, 16`` on dip-rectified SNR and ``H = 1, 2, 4`` on
   signed SNR, masks solar/sidereal diurnal aliases, and refines top peaks (plus ``0.5x``,
   ``2x``, and ``+/- 1.002738 c/d`` beat aliases) with exact homoscedastic Cython BLS.
2. **Engine 2 — Dense blind ultra-short Cython BLS** (``P in [5.0 min, 3.0 h]``):
   evaluates 105,000 geometric periods (45,000 in Band 2A ``5-36 min`` + 60,000 in
   Band 2B ``36 min-3 h``), computing ``bls_snr`` and ``bls_sde`` directly against the
   dense spectrum with diurnal/rational/lunar alias masking.
3. **Engine 3 — Fast-NFFT high-frequency Lomb-Scargle** (``P in [2.0 min, 6.0 h]``):
   evaluates 250,000 uniform frequencies (``4-720 c/d``) to catch sinusoidal ZZ Ceti
   pulsators and ultra-compact ellipsoidal binaries, with independent ``zg/zr`` band
   confirmation (allowing ``1/2 d`` sidereal beat aliases), Baluev Look-Elsewhere
   ``log10_ls_fap < -6.0`` gating, and fine local frequency refinement.

Every winning BLS eclipse undergoes forensic leave-one-night-out (``snr_lono``) glint
vetting, odd/even depth comparison, ``P <= 1.0 d`` sub-day regime gating, and
``n_in_eclipse >= 4`` dual-band verification. All 19-digit Gaia DR3 ``source_id`` values
are handled strictly via Python ``int`` (never ``float64``).

Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
"""

from __future__ import annotations

import math
from typing import Any

from astropy.timeseries import BoxLeastSquares, LombScargle
import numpy as np
import pandas as pd
from scipy.fft import rfft, rfftfreq

GAIA_DR3_EPOCH_MJD = 57388.5  # J2016.0
J2000_EPOCH_MJD = 51544.5  # J2000.0
DAYS_PER_JULIAN_YEAR = 365.25
SIDEREAL_FREQ_INV_DAY = 1.002737909350795

# Five canonical vetting buckets for Color #12.
BUCKET_STRONG_ECLIPSER = "CONFIRMED_OR_STRONG_ULTRASHORT_ECLIPSER"
BUCKET_CAND_TRANSIT = "CANDIDATE_SHALLOW_TRANSIT_OR_ECLIPSER"
BUCKET_SHORT_PULS_ELL = "CONFIRMED_SHORT_PERIOD_PULSATOR_OR_ELLIPSOIDAL"
BUCKET_FP_ALIAS_BLEND = "FALSE_POSITIVE_ALIAS_BLEND_OR_SINGLE_NIGHT"
BUCKET_QUIET = "QUIET_NO_ULTRASHORT_DETECTION"

ALL_BUCKETS = (
    BUCKET_STRONG_ECLIPSER,
    BUCKET_CAND_TRANSIT,
    BUCKET_SHORT_PULS_ELL,
    BUCKET_FP_ALIAS_BLEND,
    BUCKET_QUIET,
)


def _to_finite_float(val: Any) -> float:
    """Convert an arbitrary scalar to finite ``float`` or return ``nan``."""
    if val is None:
        return float("nan")
    try:
        f = float(val)
    except (TypeError, ValueError):
        return float("nan")
    return f if math.isfinite(f) else float("nan")


def parse_source_id_series(series: pd.Series) -> pd.Series:
    """Parse Gaia DR3 ``source_id`` values strictly through Python ``int`` (never ``float64``)."""
    out: list[int] = []
    for v in series.tolist():
        if v is None:
            out.append(-1)
            continue
        if isinstance(v, (int, np.integer)):
            out.append(int(v))
            continue
        s = str(v).strip()
        if s and s.lstrip("-").isdigit():
            out.append(int(s))
        else:
            out.append(-1)
    return pd.Series(out, index=series.index, dtype=np.int64)


def angular_separation_arcsec(ra1: Any, dec1: Any, ra2: Any, dec2: Any) -> Any:
    """Compute exact spherical angular separation in arcseconds via the Vincenty formula."""
    was_scalar = all(np.ndim(v) == 0 for v in (ra1, dec1, ra2, dec2))
    r1 = np.radians(np.asarray(ra1, dtype=np.float64))
    d1 = np.radians(np.asarray(dec1, dtype=np.float64))
    r2 = np.radians(np.asarray(ra2, dtype=np.float64))
    d2 = np.radians(np.asarray(dec2, dtype=np.float64))
    dr = r2 - r1
    sin_d1, cos_d1 = np.sin(d1), np.cos(d1)
    sin_d2, cos_d2 = np.sin(d2), np.cos(d2)
    num = np.hypot(cos_d2 * np.sin(dr), cos_d1 * sin_d2 - sin_d1 * cos_d2 * np.cos(dr))
    den = sin_d1 * sin_d2 + cos_d1 * cos_d2 * np.cos(dr)
    sep = np.degrees(np.arctan2(num, den)) * 3600.0
    return float(sep.item()) if was_scalar else sep


def propagate_ra_dec(
    ra_deg: Any,
    dec_deg: Any,
    pmra_mas_yr: Any,
    pmdec_mas_yr: Any,
    mjd_from: float,
    mjd_to: Any,
) -> tuple[Any, Any]:
    """Linearly propagate equatorial coordinates across epochs with RA wrap and ``cos(dec)`` scaling."""
    was_scalar = all(np.ndim(v) == 0 for v in (ra_deg, dec_deg, pmra_mas_yr, pmdec_mas_yr, mjd_to))
    ra = np.asarray(ra_deg, dtype=np.float64)
    dec = np.asarray(dec_deg, dtype=np.float64)
    pmra = np.where(np.isfinite(pmra_mas_yr), np.asarray(pmra_mas_yr, dtype=np.float64), 0.0)
    pmdec = np.where(np.isfinite(pmdec_mas_yr), np.asarray(pmdec_mas_yr, dtype=np.float64), 0.0)
    dt_yr = (np.asarray(mjd_to, dtype=np.float64) - float(mjd_from)) / DAYS_PER_JULIAN_YEAR
    new_dec = np.clip(dec + (pmdec * dt_yr) / 3.6e6, -90.0, 90.0)
    cos_dec = np.maximum(np.cos(np.radians(dec)), 1e-6)
    new_ra = np.mod(ra + (pmra * dt_yr) / (3.6e6 * cos_dec), 360.0)
    if was_scalar:
        return float(new_ra.item()), float(new_dec.item())
    return new_ra, new_dec


def classify_bright_halo_contamination(
    target_gmag: float,
    nb_sep_arcsec: float,
    nb_gmag: float,
) -> str:
    """Return the PSF-blend or Sirius-like bright-star halo rejection reason, or ``'CLEAN'``."""
    g_t = _to_finite_float(target_gmag)
    sep = _to_finite_float(nb_sep_arcsec)
    g_n = _to_finite_float(nb_gmag)
    if not (math.isfinite(g_t) and math.isfinite(sep) and math.isfinite(g_n)):
        return "CLEAN"
    dg = g_t - g_n
    if sep <= 2.5:
        return "GAIA_NEIGHBOR_BLEND_2P5ARC"
    if sep <= 6.0 and g_n <= g_t + 1.0:
        return "GAIA_WING_BLEND_6ARC"
    if sep <= 12.0 and g_n <= 14.5 and dg >= 3.0:
        return "BRIGHT_STAR_HALO_GLARE_30ARC"
    if sep <= 20.0 and g_n <= 12.5 and dg >= 4.0:
        return "BRIGHT_STAR_HALO_GLARE_30ARC"
    if sep <= 30.0 and g_n <= 10.5 and dg >= 5.0:
        return "BRIGHT_STAR_HALO_GLARE_30ARC"
    return "CLEAN"


def is_diurnal_alias(
    freq_inv_day: Any,
    tol: float = 0.025,
    multipliers: tuple[float, ...] = (0.5, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0),
) -> Any:
    """Flag frequencies close to solar/sidereal diurnal, rational, or lunar synodic aliases."""
    was_scalar = np.ndim(freq_inv_day) == 0
    f = np.asarray(freq_inv_day, dtype=np.float64)
    bad = np.zeros(f.shape, dtype=bool)
    for k in multipliers:
        t_k = tol if k <= 4.0 else min(tol, 0.008)
        bad |= np.abs(f - k) <= t_k
        bad |= np.abs(f - k * SIDEREAL_FREQ_INV_DAY) <= t_k
    for r in (
        1.0 / 6.0,
        1.0 / 5.0,
        1.0 / 4.0,
        1.0 / 3.0,
        2.0 / 3.0,
        4.0 / 3.0,
        3.0 / 2.0,
        5.0 / 3.0,
        5.0 / 2.0,
        10.0 / 3.0,
    ):
        bad |= np.abs(f - r) <= 0.012
        bad |= np.abs(f - r * SIDEREAL_FREQ_INV_DAY) <= 0.012
    lunar_f = 1.0 / 29.5306
    for k in (1.0, 2.0):
        bad |= np.abs(f - (k + lunar_f)) <= 0.008
        bad |= np.abs(f - (k - lunar_f)) <= 0.008
    return bool(bad.item()) if was_scalar else bad


def classify_vsx_provenance(vsx_name: Any) -> str:
    """Separate AAVSO VSX Gaia auto-copies from independent catalog classifications."""
    if vsx_name is None or (isinstance(vsx_name, float) and math.isnan(vsx_name)):
        return "NOT_IN_VSX"
    name = str(vsx_name).strip()
    if not name or name.lower() == "nan":
        return "NOT_IN_VSX"
    if name.lower().startswith("gaia dr3"):
        return "VSX_GAIA_AUTO"
    return "VSX_INDEP"


def compute_ls_log10_fap(
    ls_power: float,
    n_points: int,
    baseline_d: float,
    f_max: float = 720.0,
) -> float:
    """Compute an analytical Baluev-like Look-Elsewhere ``log10(FAP)`` upper bound for LS."""
    p = _to_finite_float(ls_power)
    if not (math.isfinite(p) and 0.0 < p < 1.0 and int(n_points) >= 10):
        return float("nan")
    n_eff = max(100.0, 2.0 * float(f_max) * max(_to_finite_float(baseline_d) if math.isfinite(_to_finite_float(baseline_d)) else 100.0, 100.0))
    return float(math.log10(n_eff) + 0.5 * max(1.0, float(n_points) - 3.0) * math.log10(max(1e-15, 1.0 - p)))


def periods_agree(p1: float, p2: float, tol: float = 0.02) -> bool:
    """Return True if two periods match at 1x, 2x, 0.5x, or a 1/2-day solar/sidereal beat alias."""
    if not (np.isfinite(p1) and np.isfinite(p2) and p1 > 0.0 and p2 > 0.0):
        return False
    if any(abs(p1 / p2 - r) / r <= tol for r in (1.0, 2.0, 0.5)):
        return True
    df = abs(1.0 / p1 - 1.0 / p2)
    return any(abs(df - k) <= tol or abs(df - k * SIDEREAL_FREQ_INV_DAY) <= tol for k in (1.0, 2.0))


def _count_distinct_nights(mjds: np.ndarray, gap_days: float = 0.35) -> int:
    """Count distinct observing nights separated by more than ``gap_days``."""
    if len(mjds) == 0:
        return 0
    s = np.sort(mjds)
    return int(1 + np.sum(np.diff(s) > gap_days))


def compute_trimmed_chi2_red(y_rel: np.ndarray, dy: np.ndarray, n_trim: int = 2) -> float:
    """Compute reduced chi-squared after dropping the ``n_trim`` largest squared residuals."""
    n = len(y_rel)
    if n <= max(2, int(n_trim) + 1):
        return float("nan")
    med_y = float(np.median(y_rel))
    chi2_i = ((y_rel - med_y) / np.maximum(dy, 1e-4)) ** 2
    s = np.sort(chi2_i)
    keep = s[: n - int(n_trim)] if int(n_trim) > 0 else s
    return float(np.sum(keep) / max(1, len(keep) - 1))


def _mad_std(arr: np.ndarray) -> float:
    """Compute robust standard deviation estimate ``1.4826 * MAD`` over finite entries."""
    fin = arr[np.isfinite(arr)]
    if len(fin) == 0:
        return 0.0
    med = float(np.median(fin))
    return float(1.4826 * np.median(np.abs(fin - med)))


def prepare_wd_ztf_csv(
    df_ztf: pd.DataFrame | None,
    ra_g: float,
    dec_g: float,
    pmra: float = 0.0,
    pmdec: float = 0.0,
    max_sep_arcsec: float = 2.0,
    min_oid_epochs: int = 5,
) -> dict[str, Any]:
    """Filter cached ZTF DR epochs unclipped (``catflags == 0``) and align each ``(filtercode, oid)``.

    Returns positive ``y_rel = mag - median_oid`` so dips/eclipses are positive magnitudes.
    """
    empty: dict[str, Any] = {
        "t": np.array([], dtype=np.float64),
        "y_rel": np.array([], dtype=np.float64),
        "dy": np.array([], dtype=np.float64),
        "raw_err": np.array([], dtype=np.float64),
        "fc": np.array([], dtype=str),
        "n_g": 0,
        "n_r": 0,
        "med_g": float("nan"),
        "med_r": float("nan"),
        "med_dy": float("nan"),
        "max_same_band_oid_offset_mag": 0.0,
    }
    if df_ztf is None or len(df_ztf) == 0:
        return empty
    req = ("mjd", "mag", "magerr", "catflags", "filtercode")
    if any(c not in df_ztf.columns for c in req):
        return empty

    mjd = pd.to_numeric(df_ztf["mjd"], errors="coerce").to_numpy(dtype=np.float64)
    mag = pd.to_numeric(df_ztf["mag"], errors="coerce").to_numpy(dtype=np.float64)
    magerr = pd.to_numeric(df_ztf["magerr"], errors="coerce").to_numpy(dtype=np.float64)
    catflags = pd.to_numeric(df_ztf["catflags"], errors="coerce").fillna(-1).to_numpy(dtype=np.int64)
    fc_raw = df_ztf["filtercode"].astype(str).to_numpy()
    oid_raw = (
        parse_source_id_series(df_ztf["oid"]).to_numpy(dtype=np.int64)
        if "oid" in df_ztf.columns
        else np.zeros(len(df_ztf), dtype=np.int64)
    )

    good = (
        np.isfinite(mjd)
        & np.isfinite(mag)
        & np.isfinite(magerr)
        & (magerr > 0.0)
        & (magerr < 1.5)
        & (catflags == 0)
        & ((fc_raw == "zg") | (fc_raw == "zr"))
    )
    if "ra" in df_ztf.columns and "dec" in df_ztf.columns:
        ra_z = pd.to_numeric(df_ztf["ra"], errors="coerce").to_numpy(dtype=np.float64)
        dec_z = pd.to_numeric(df_ztf["dec"], errors="coerce").to_numpy(dtype=np.float64)
        ra_p, dec_p = propagate_ra_dec(ra_g, dec_g, pmra, pmdec, GAIA_DR3_EPOCH_MJD, mjd)
        sep = angular_separation_arcsec(ra_z, dec_z, ra_p, dec_p)
        good &= np.isfinite(sep) & (sep <= float(max_sep_arcsec))
    if not np.any(good):
        return empty

    mjd, mag, magerr, fc, oid_raw = mjd[good], mag[good], magerr[good], fc_raw[good], oid_raw[good]
    kept_idx: list[np.ndarray] = []
    y_rel_parts: list[np.ndarray] = []
    max_oid_offset = 0.0
    band_meds: dict[str, float] = {"zg": float("nan"), "zr": float("nan")}

    for band in ("zg", "zr"):
        b_idx = np.flatnonzero(fc == band)
        if len(b_idx) == 0:
            continue
        band_meds[band] = float(np.median(mag[b_idx]))
        u_oids, counts = np.unique(oid_raw[b_idx], return_counts=True)
        valid_oids = u_oids[counts >= int(min_oid_epochs)]
        if len(valid_oids) == 0:
            if len(u_oids) == 1:
                kept_idx.append(b_idx)
                y_rel_parts.append(mag[b_idx] - float(np.median(mag[b_idx])))
            continue
        oid_meds: list[float] = []
        for oid_val in valid_oids:
            o_idx = b_idx[oid_raw[b_idx] == oid_val]
            o_med = float(np.median(mag[o_idx]))
            oid_meds.append(o_med)
            kept_idx.append(o_idx)
            y_rel_parts.append(mag[o_idx] - o_med)
        if len(oid_meds) >= 2:
            max_oid_offset = max(max_oid_offset, float(max(oid_meds) - min(oid_meds)))

    if not kept_idx:
        empty["max_same_band_oid_offset_mag"] = max_oid_offset
        return empty

    all_idx = np.concatenate(kept_idx)
    t_out = mjd[all_idx]
    y_rel = np.concatenate(y_rel_parts)
    err_out = magerr[all_idx]
    dy_out = np.hypot(err_out, 0.015)
    fc_out = fc[all_idx]
    order = np.argsort(t_out)
    fc_s = fc_out[order]
    dy_s = dy_out[order]
    return {
        "t": t_out[order],
        "y_rel": y_rel[order],
        "dy": dy_s,
        "raw_err": err_out[order],
        "fc": fc_s,
        "n_g": int(np.sum(fc_s == "zg")),
        "n_r": int(np.sum(fc_s == "zr")),
        "med_g": band_meds["zg"],
        "med_r": band_meds["zr"],
        "med_dy": float(np.median(dy_s)),
        "max_same_band_oid_offset_mag": max_oid_offset,
    }


def _extract_rfft_candidate_freqs(
    t: np.ndarray,
    y_rel: np.ndarray,
    med_dy: float,
    f_min: float = 0.2,
    f_max: float = 288.0,
) -> tuple[list[float], float]:
    """Engine 1: 1-minute homoscedastic harmonic-summed RFFT peak finder (``P in [5 min, 5 d]``)."""
    dt_bin = 1.0 / 1440.0
    baseline = float(t[-1] - t[0])
    n_bins = int(np.ceil(baseline / dt_bin)) + 1
    n_fft = min(1 << 23, 1 << int(np.ceil(np.log2(max(n_bins * 2, 2048)))))
    if n_bins * 2 > n_fft:
        dt_bin = baseline / max(1, (n_fft // 2 - 2))

    sigma = max(float(med_dy), 0.015)
    z_dip = np.clip(y_rel / sigma, -2.5, 15.0)
    val_dip = np.where(z_dip > 1.5, z_dip, 0.0)
    val_dip = val_dip - float(np.mean(val_dip))
    val_raw = z_dip - float(np.mean(z_dip))

    idx = np.clip(np.round((t - t[0]) / dt_bin).astype(np.int64), 0, n_fft - 1)
    freqs = rfftfreq(n_fft, d=dt_bin)
    df_f = float(freqs[1] - freqs[0])
    i_min = max(1, int(np.ceil(f_min / df_f)))
    i_max = min(len(freqs) - 1, int(np.floor(f_max / df_f)))
    if i_max <= i_min + 20:
        return [], df_f

    cand_freqs: list[float] = []
    for vec, h_list in ((val_dip, (1, 2, 4, 8, 16)), (val_raw, (1, 2, 4))):
        grid = np.zeros(n_fft, dtype=np.float32)
        np.add.at(grid, idx, vec.astype(np.float32))
        amp = np.abs(rfft(grid))
        pwr = amp * amp
        for h_ord in h_list:
            i_hi = min(i_max, (len(pwr) - 1) // h_ord)
            if i_hi <= i_min + 10:
                continue
            base_idx = np.arange(i_min, i_hi, dtype=np.int64)
            hsum = np.zeros(i_hi - i_min, dtype=np.float32)
            for k in range(1, h_ord + 1):
                hsum += pwr[base_idx * k]
            f_h = freqs[i_min:i_hi]
            hsum[is_diurnal_alias(f_h, tol=0.018)] = 0.0
            k_top = min(30, len(hsum))
            top_i = np.argpartition(hsum, -k_top)[-k_top:]
            top_i = top_i[np.argsort(hsum[top_i])[::-1]]
            picked: list[float] = []
            for ti in top_i:
                fv = float(f_h[ti])
                if all(abs(fv - pv) > 0.004 for pv in picked):
                    picked.append(fv)
                    cand_freqs.append(fv)
                if len(picked) >= 5:
                    break
    return cand_freqs, df_f


def _run_bls_on_grid(
    bls: BoxLeastSquares,
    periods: np.ndarray,
    durs: list[float],
    mask_aliases: bool = True,
) -> dict[str, Any]:
    """Evaluate Cython homoscedastic BLS on ``periods`` and return peak metrics plus noise scale."""
    valid_durs = [d for d in durs if d < float(np.min(periods)) * 0.95]
    if len(periods) == 0 or not valid_durs:
        return {
            "snr": -1.0,
            "sde": 0.0,
            "period_d": float("nan"),
            "t0_mjd": float("nan"),
            "dur_d": float("nan"),
            "depth_mag": float("nan"),
            "med_pwr": 0.0,
            "mad_pwr": 0.0,
        }
    res = bls.power(periods, valid_durs, objective="snr")
    pwr = np.asarray(res.power, dtype=np.float64)
    if mask_aliases:
        alias = is_diurnal_alias(1.0 / periods)
        pwr_use = np.where(alias, np.nan, pwr)
    else:
        pwr_use = pwr
    fin = pwr_use[np.isfinite(pwr_use)]
    if len(fin) == 0:
        return {
            "snr": -1.0,
            "sde": 0.0,
            "period_d": float("nan"),
            "t0_mjd": float("nan"),
            "dur_d": float("nan"),
            "depth_mag": float("nan"),
            "med_pwr": 0.0,
            "mad_pwr": 0.0,
        }
    ib = int(np.nanargmax(pwr_use))
    best_snr = float(pwr_use[ib])
    med_p = float(np.median(fin))
    mad_p = _mad_std(fin)
    sde = (best_snr - med_p) / max(mad_p, 1e-6)
    return {
        "snr": best_snr,
        "sde": float(sde),
        "period_d": float(res.period[ib]),
        "t0_mjd": float(res.transit_time[ib]),
        "dur_d": float(res.duration[ib]),
        "depth_mag": float(res.depth[ib]),
        "med_pwr": med_p,
        "mad_pwr": mad_p,
    }


def vet_bls_eclipse(
    t: np.ndarray,
    y_rel: np.ndarray,
    fc: np.ndarray,
    med_dy: float,
    period_d: float,
    t0_mjd: float,
    dur_d: float,
) -> dict[str, Any]:
    """Forensically vet a candidate BLS eclipse via night counts, ``snr_lono``, and odd/even depth."""
    empty = {
        "n_in_eclipse": 0,
        "n_in_g": 0,
        "n_in_r": 0,
        "n_in_eclipse_nights": 0,
        "mean_in_depth_mag": float("nan"),
        "snr_lono": 0.0,
        "odd_even_diff_mag": float("nan"),
    }
    if not (math.isfinite(period_d) and period_d > 0.0 and math.isfinite(t0_mjd) and math.isfinite(dur_d) and dur_d > 0.0):
        return empty
    sigma = max(float(med_dy), 0.015)
    y_box = np.clip(y_rel, -0.5, 4.0)
    cyc = (t - t0_mjd) / period_d
    ph = (cyc + 0.5) % 1.0 - 0.5  # in [-0.5, 0.5)
    half_w = 0.55 * (dur_d / period_d)
    in_ecl = np.abs(ph) <= half_w
    n_in = int(np.sum(in_ecl))
    if n_in == 0:
        return empty
    n_in_g = int(np.sum(in_ecl & (fc == "zg")))
    n_in_r = int(np.sum(in_ecl & (fc == "zr")))
    t_in = t[in_ecl]
    y_in = y_box[in_ecl]
    sig_mask = y_in >= 2.5 * sigma
    n_nights = _count_distinct_nights(t_in[sig_mask]) if np.any(sig_mask) else 0
    mean_in = float(np.mean(y_in))

    # Leave-one-night-out box SNR: group in-eclipse epochs into nights (gap > 0.35 d)
    order = np.argsort(t_in)
    t_s = t_in[order]
    y_s = y_in[order]
    night_id = np.zeros(len(t_s), dtype=np.int64)
    if len(t_s) > 1:
        night_id[1:] = np.cumsum(np.diff(t_s) > 0.35)
    u_nights = np.unique(night_id)
    if len(u_nights) < 2:
        snr_lono = 0.0
    else:
        night_means = [float(np.mean(y_s[night_id == nid])) for nid in u_nights]
        worst_nid = u_nights[int(np.argmax(night_means))]
        rem = y_s[night_id != worst_nid]
        mean_out = float(np.median(y_box[~in_ecl])) if np.any(~in_ecl) else 0.0
        snr_lono = float(max(0.0, (float(np.mean(rem)) - mean_out) * math.sqrt(len(rem)) / sigma))

    # Odd vs even eclipse mean depth difference
    epoch_num = np.floor(cyc + 0.5).astype(np.int64)
    in_even = in_ecl & ((epoch_num % 2) == 0)
    in_odd = in_ecl & ((epoch_num % 2) != 0)
    if np.any(in_even) and np.any(in_odd):
        oe_diff = float(abs(float(np.mean(y_box[in_even])) - float(np.mean(y_box[in_odd]))))
    else:
        oe_diff = float("nan")

    return {
        "n_in_eclipse": n_in,
        "n_in_g": n_in_g,
        "n_in_r": n_in_r,
        "n_in_eclipse_nights": n_nights,
        "mean_in_depth_mag": mean_in,
        "snr_lono": snr_lono,
        "odd_even_diff_mag": oe_diff,
    }


def _weighted_sinusoid_amp_pp(t: np.ndarray, y: np.ndarray, dy: np.ndarray, period_d: float) -> float:
    """Fit ``a + b cos(2pi t/P) + c sin(2pi t/P)`` and return peak-to-peak amplitude."""
    if len(t) < 10 or not (math.isfinite(period_d) and period_d > 0.0):
        return 0.0
    w = 1.0 / np.maximum(dy, 1e-4) ** 2
    sw = np.sqrt(w)
    ph = 2.0 * np.pi * (t / period_d)
    design = np.column_stack([np.ones_like(ph), np.cos(ph), np.sin(ph)])
    try:
        beta, *_ = np.linalg.lstsq(design * sw[:, None], y * sw, rcond=None)
    except np.linalg.LinAlgError:
        return 0.0
    return float(2.0 * np.hypot(beta[1], beta[2]))


def _run_highfreq_ls(
    t: np.ndarray,
    y_rel: np.ndarray,
    dy: np.ndarray,
    fc: np.ndarray,
    f_min: float = 4.0,
    f_max: float = 720.0,
    n_grid: int = 250000,
    band_n_grid: int = 120000,
) -> dict[str, Any]:
    """Engine 3: fast-NFFT Lomb-Scargle over ``P in [2.0 min, 6.0 h]`` with dual-band check."""
    empty = {
        "ls_period_d": float("nan"),
        "ls_power": 0.0,
        "ls_sde": 0.0,
        "ls_band_agree": False,
        "ls_amp_pp": 0.0,
    }
    if len(t) < 30:
        return empty
    freqs = np.linspace(f_min, f_max, int(n_grid))
    try:
        pwr = np.asarray(LombScargle(t, y_rel, dy).power(freqs, method="fast"), dtype=np.float64)
    except Exception:
        return empty
    keep = ~is_diurnal_alias(freqs)
    freqs_k = freqs[keep]
    pwr_k = pwr[keep]
    fin = pwr_k[np.isfinite(pwr_k)]
    if len(fin) < 20:
        return empty
    ib = int(np.nanargmax(pwr_k))
    best_p = float(1.0 / freqs_k[ib])
    best_pow = float(pwr_k[ib])
    med_p = float(np.median(fin))
    mad_p = _mad_std(fin)
    sde = float((best_pow - med_p) / max(mad_p, 1e-6))

    band_agree = False
    amp_pp = 0.0
    if best_pow >= 0.08 and sde >= 7.5:
        amp_pp = _weighted_sinusoid_amp_pp(t, y_rel, dy, best_p)
        mg, mr = fc == "zg", fc == "zr"
        if int(np.sum(mg)) >= 20 and int(np.sum(mr)) >= 20:
            fg = np.linspace(f_min, f_max, int(band_n_grid))
            kg = ~is_diurnal_alias(fg)
            try:
                pg_all = np.asarray(LombScargle(t[mg], y_rel[mg], dy[mg]).power(fg, method="fast"), dtype=np.float64)
                pr_all = np.asarray(LombScargle(t[mr], y_rel[mr], dy[mr]).power(fg, method="fast"), dtype=np.float64)
                pg_k, pr_k = pg_all[kg], pr_all[kg]
                fg_k = fg[kg]
                if np.any(np.isfinite(pg_k)) and np.any(np.isfinite(pr_k)):
                    ig = int(np.nanargmax(pg_k))
                    ir = int(np.nanargmax(pr_k))
                    p_g, pow_g = float(1.0 / fg_k[ig]), float(pg_k[ig])
                    p_r, pow_r = float(1.0 / fg_k[ir]), float(pr_k[ir])
                    med_g, mad_g = float(np.nanmedian(pg_k)), _mad_std(pg_k)
                    med_r, mad_r = float(np.nanmedian(pr_k)), _mad_std(pr_k)
                    sde_g = (pow_g - med_g) / max(mad_g, 1e-6)
                    sde_r = (pow_r - med_r) / max(mad_r, 1e-6)
                    if sde_g >= 5.0 and sde_r >= 5.0 and periods_agree(p_g, p_r):
                        band_agree = True
            except Exception:
                band_agree = False
    return {
        "ls_period_d": best_p,
        "ls_power": best_pow,
        "ls_sde": sde,
        "ls_band_agree": bool(band_agree),
        "ls_amp_pp": float(amp_pp),
    }


def refine_highfreq_ls_peak(
    t: np.ndarray,
    y_rel: np.ndarray,
    dy: np.ndarray,
    fc: np.ndarray,
    coarse_period_d: float,
    half_width_cpd: float = 3.5,
    f_max_ref: float = 720.0,
) -> dict[str, Any]:
    """Locally refine a high-frequency LS peak across ``+/- half_width_cpd`` to fix ``+/-1 c/d`` hops."""
    p0 = _to_finite_float(coarse_period_d)
    if len(t) < 30 or not (math.isfinite(p0) and p0 > 0.0):
        return {
            "ls_period_d": p0,
            "ls_power": 0.0,
            "ls_amp_pp": 0.0,
            "ls_band_agree": False,
            "log10_ls_fap": float("nan"),
        }
    baseline = float(t[-1] - t[0]) if len(t) >= 2 else 100.0
    f0 = 1.0 / p0
    f_lo = max(2.0, f0 - float(half_width_cpd))
    f_hi = min(float(f_max_ref), f0 + float(half_width_cpd))
    df = 1.0 / (5.0 * max(baseline, 100.0))
    n_pts = int(min(120000, max(2000, math.ceil((f_hi - f_lo) / df))))
    f_fine = np.linspace(f_lo, f_hi, n_pts)
    keep = ~is_diurnal_alias(f_fine)
    if int(np.sum(keep)) < 20:
        return {
            "ls_period_d": p0,
            "ls_power": 0.0,
            "ls_amp_pp": 0.0,
            "ls_band_agree": False,
            "log10_ls_fap": float("nan"),
        }
    fk = f_fine[keep]
    try:
        pw = np.asarray(LombScargle(t, y_rel, dy).power(fk, method="fast"), dtype=np.float64)
    except Exception:
        return {
            "ls_period_d": p0,
            "ls_power": 0.0,
            "ls_amp_pp": 0.0,
            "ls_band_agree": False,
            "log10_ls_fap": float("nan"),
        }
    ib = int(np.nanargmax(pw))
    best_f = float(fk[ib])
    best_p = 1.0 / best_f
    best_pow = float(pw[ib])
    amp_pp = _weighted_sinusoid_amp_pp(t, y_rel, dy, best_p)
    log10_fap = compute_ls_log10_fap(best_pow, len(t), baseline, f_max=f_max_ref)

    mg, mr = fc == "zg", fc == "zr"
    band_agree = False
    if int(np.sum(mg)) >= 20 and int(np.sum(mr)) >= 20:
        try:
            pg_val = float(LombScargle(t[mg], y_rel[mg], dy[mg]).power(best_f))
            pr_val = float(LombScargle(t[mr], y_rel[mr], dy[mr]).power(best_f))
            fap_g = compute_ls_log10_fap(pg_val, int(np.sum(mg)), baseline, f_max=10.0)
            fap_r = compute_ls_log10_fap(pr_val, int(np.sum(mr)), baseline, f_max=10.0)
            if math.isfinite(fap_g) and math.isfinite(fap_r) and fap_g < -1.5 and fap_r < -1.5:
                band_agree = True
        except Exception:
            band_agree = False
    return {
        "ls_period_d": best_p,
        "ls_power": best_pow,
        "ls_amp_pp": float(amp_pp),
        "ls_band_agree": bool(band_agree),
        "log10_ls_fap": log10_fap,
    }


def _extract_top_bls_peaks(
    bls: BoxLeastSquares,
    periods: np.ndarray,
    durs: list[float],
    mask_aliases: bool = True,
    n_peaks: int = 3,
    sep_frac: float = 0.015,
) -> tuple[list[dict[str, Any]], float, float]:
    """Evaluate Cython BLS and return up to ``n_peaks`` well-separated peaks plus ``(med, mad)``."""
    valid_durs = [d for d in durs if d < float(np.min(periods)) * 0.95]
    if len(periods) == 0 or not valid_durs:
        return [], 0.0, 0.0
    res = bls.power(periods, valid_durs, objective="snr")
    pwr = np.asarray(res.power, dtype=np.float64)
    if mask_aliases:
        pwr_use = np.where(is_diurnal_alias(1.0 / periods), np.nan, pwr)
    else:
        pwr_use = pwr
    fin = pwr_use[np.isfinite(pwr_use)]
    if len(fin) == 0:
        return [], 0.0, 0.0
    med_p = float(np.median(fin))
    mad_p = _mad_std(fin)
    safe = np.where(np.isfinite(pwr_use), pwr_use, -np.inf)
    k_cand = min(400, len(safe))
    top_idx = np.argpartition(safe, -k_cand)[-k_cand:]
    top_idx = top_idx[np.argsort(safe[top_idx])[::-1]]

    peaks: list[dict[str, Any]] = []
    for ib in top_idx:
        if not math.isfinite(float(safe[ib])):
            break
        pv = float(res.period[ib])
        if all(abs(pv - pk["period_d"]) / max(pk["period_d"], 1e-6) > sep_frac for pk in peaks):
            best_snr = float(safe[ib])
            peaks.append(
                {
                    "snr": best_snr,
                    "sde": float((best_snr - med_p) / max(mad_p, 1e-6)),
                    "period_d": pv,
                    "t0_mjd": float(res.transit_time[ib]),
                    "dur_d": float(res.duration[ib]),
                    "depth_mag": float(res.depth[ib]),
                }
            )
            if len(peaks) >= n_peaks:
                break
    return peaks, med_p, mad_p


def analyze_wd_ultrashort(
    df_ztf: pd.DataFrame | None,
    ra_g: float,
    dec_g: float,
    pmra: float = 0.0,
    pmdec: float = 0.0,
    n_grid_2a: int = 45000,
    n_grid_2b: int = 60000,
    n_grid_ls: int = 250000,
    run_dense_bls: bool = True,
    run_ls: bool = True,
) -> dict[str, Any]:
    """Run all 3 engines (1-min RFFT + dense ultra-short BLS + fast-NFFT LS) on one WD curve."""
    prep = prepare_wd_ztf_csv(df_ztf, ra_g, dec_g, pmra=pmra, pmdec=pmdec)
    t, y_rel, dy, fc = prep["t"], prep["y_rel"], prep["dy"], prep["fc"]
    med_dy = float(prep["med_dy"])
    n_tot = len(t)
    baseline = float(t[-1] - t[0]) if n_tot >= 2 else 0.0

    out: dict[str, Any] = {
        "n_ztf_tot": int(n_tot),
        "n_ztf_g": int(prep["n_g"]),
        "n_ztf_r": int(prep["n_r"]),
        "med_g": float(prep["med_g"]),
        "med_r": float(prep["med_r"]),
        "med_dy": med_dy,
        "baseline_d": baseline,
        "max_same_band_oid_offset_mag": float(prep["max_same_band_oid_offset_mag"]),
        "chi2_red": float("nan"),
        "chi2_red_trim": float("nan"),
        "bls_engine": "NONE",
        "bls_period_d": float("nan"),
        "bls_t0_mjd": float("nan"),
        "bls_dur_d": float("nan"),
        "bls_depth_mag": float("nan"),
        "bls_snr": 0.0,
        "bls_sde": 0.0,
        "n_in_eclipse": 0,
        "n_in_g": 0,
        "n_in_r": 0,
        "n_in_eclipse_nights": 0,
        "mean_in_depth_mag": float("nan"),
        "snr_lono": 0.0,
        "odd_even_diff_mag": float("nan"),
        "ls_period_d": float("nan"),
        "ls_power": 0.0,
        "ls_sde": 0.0,
        "ls_band_agree": False,
        "ls_amp_pp": 0.0,
        "log10_ls_fap": float("nan"),
        "is_alias_flag": False,
    }
    if n_tot < 60 or baseline < 20.0:
        return out

    med_y = float(np.median(y_rel))
    out["chi2_red"] = float(np.sum(((y_rel - med_y) / dy) ** 2) / max(1, n_tot - 1))
    out["chi2_red_trim"] = compute_trimmed_chi2_red(y_rel, dy, n_trim=2)

    sigma = max(med_dy, 0.015)
    dy_hom = np.full_like(y_rel, sigma)
    bls = BoxLeastSquares(t, -np.clip(y_rel, -0.5, 4.0), dy_hom)

    # Engine 1: 1-min harmonic-summed RFFT -> sub-harmonics + coherent BLS refinement
    cand_freqs, df_f = _extract_rfft_candidate_freqs(t, y_rel, sigma)
    candidates: list[tuple[str, dict[str, Any]]] = []
    ref_med, ref_mad = 0.0, 0.0
    if cand_freqs:
        test_chunks: list[np.ndarray] = []
        for fv in cand_freqs:
            for f_base in (
                fv,
                fv / 2.0,
                fv / 3.0,
                fv / 4.0,
                2.0 * fv,
                fv + SIDEREAL_FREQ_INV_DAY,
                fv - SIDEREAL_FREQ_INV_DAY,
            ):
                if 0.15 <= f_base <= 288.0:
                    f_loc = np.linspace(max(0.15, f_base - 1.2 * df_f), min(288.0, f_base + 1.2 * df_f), 41)
                    test_chunks.append(1.0 / f_loc)
        if test_chunks:
            p_grid = np.unique(np.concatenate(test_chunks))
            for durs, mask in (
                ([0.0009, 0.0016, 0.0028], p_grid < 0.05),
                ([0.0018, 0.0035, 0.0070, 0.014, 0.025], p_grid >= 0.05),
            ):
                pg = p_grid[mask]
                if len(pg) == 0:
                    continue
                pks, m_p, s_p = _extract_top_bls_peaks(bls, pg, durs, mask_aliases=True, n_peaks=3)
                if m_p > 0.0 and ref_mad == 0.0:
                    ref_med, ref_mad = m_p, s_p
                for pk in pks:
                    candidates.append(("RFFT_BLS", pk))

    # Engine 2: Dense blind ultra-short Cython BLS (5.0 min - 3.0 h)
    if run_dense_bls:
        p_2a = np.geomspace(5.0 / 1440.0, 0.025, int(n_grid_2a))
        pks_2a, med_2a, mad_2a = _extract_top_bls_peaks(bls, p_2a, [0.0008, 0.0015, 0.0026], mask_aliases=True, n_peaks=3)
        p_2b = np.geomspace(0.025, 0.125, int(n_grid_2b))
        pks_2b, med_2b, mad_2b = _extract_top_bls_peaks(bls, p_2b, [0.0015, 0.0030, 0.0055, 0.0100], mask_aliases=True, n_peaks=3)
        ref_med = float(0.5 * (med_2a + med_2b))
        ref_mad = max(float(0.5 * (mad_2a + mad_2b)), 1e-6)
        for pk in pks_2a + pks_2b:
            candidates.append(("DENSE_BLS", pk))

    # Score every candidate peak prioritizing genuine sub-day multi-point eclipsers over 2-pt/long-P glitches
    best_tuple: tuple[int, int, float, float] = (-1, -1, -1.0, -1.0)
    winner: dict[str, Any] | None = None
    winner_vet: dict[str, Any] | None = None
    engine = "NONE"

    for eng_name, pk in candidates:
        if not (math.isfinite(pk["period_d"]) and pk["period_d"] > 0.0):
            continue
        if ref_mad > 0.0:
            pk = dict(pk)
            pk["sde"] = float((pk["snr"] - ref_med) / ref_mad)
        vet = vet_bls_eclipse(t, y_rel, fc, sigma, pk["period_d"], pk["t0_mjd"], pk["dur_d"])
        subday_multi = (
            1
            if (pk["period_d"] <= 1.0 and vet["n_in_eclipse"] >= 4 and vet["n_in_eclipse_nights"] >= 2 and vet["snr_lono"] >= 4.5)
            else 0
        )
        multi_ok = 1 if (vet["n_in_eclipse"] >= 3 and vet["n_in_eclipse_nights"] >= 2 and vet["snr_lono"] >= 4.5) else 0
        score = (subday_multi, multi_ok, float(vet["snr_lono"]), float(pk["snr"]))
        if score > best_tuple:
            best_tuple = score
            winner = pk
            winner_vet = vet
            engine = eng_name

    if winner is not None and winner_vet is not None and math.isfinite(winner["period_d"]) and winner["period_d"] > 0.0:
        pw = float(winner["period_d"])
        half_span = max(0.0003 * pw, 0.5 * df_f * pw * pw)
        p_ref = np.linspace(max(0.003, pw - half_span), pw + half_span, 61)
        rr = _run_bls_on_grid(bls, p_ref, [float(winner["dur_d"])], mask_aliases=False)
        if rr["snr"] >= winner["snr"] and math.isfinite(rr["period_d"]):
            rv = vet_bls_eclipse(t, y_rel, fc, sigma, rr["period_d"], rr["t0_mjd"], rr["dur_d"])
            rr_subday = (
                1
                if (rr["period_d"] <= 1.0 and rv["n_in_eclipse"] >= 4 and rv["n_in_eclipse_nights"] >= 2 and rv["snr_lono"] >= 4.5)
                else 0
            )
            rr_multi = 1 if (rv["n_in_eclipse"] >= 3 and rv["n_in_eclipse_nights"] >= 2 and rv["snr_lono"] >= 4.5) else 0
            if (rr_subday, rr_multi, float(rv["snr_lono"]), float(rr["snr"])) >= best_tuple:
                rr["sde"] = float((rr["snr"] - ref_med) / max(ref_mad, 1e-6)) if ref_mad > 0.0 else float(winner["sde"])
                winner = rr
                winner_vet = rv
        out.update(
            {
                "bls_engine": engine,
                "bls_period_d": float(winner["period_d"]),
                "bls_t0_mjd": float(winner["t0_mjd"]),
                "bls_dur_d": float(winner["dur_d"]),
                "bls_depth_mag": float(winner["depth_mag"]),
                "bls_snr": float(winner["snr"]),
                "bls_sde": float(winner["sde"]),
                **winner_vet,
            }
        )

    # Engine 3: Fast-NFFT high-frequency Lomb-Scargle (2.0 min - 6.0 h) + Baluev FAP & local refinement
    if run_ls:
        ls_res = _run_highfreq_ls(t, y_rel, dy, fc, n_grid=n_grid_ls)
        out.update(ls_res)
        out["log10_ls_fap"] = compute_ls_log10_fap(out["ls_power"], n_tot, baseline)
        if (
            out["ls_band_agree"]
            and out["ls_power"] >= 0.12
            and out["ls_sde"] >= 12.0
            and math.isfinite(out["log10_ls_fap"])
            and out["log10_ls_fap"] < -6.0
        ):
            ref_ls = refine_highfreq_ls_peak(t, y_rel, dy, fc, out["ls_period_d"])
            if ref_ls["ls_power"] >= out["ls_power"] and math.isfinite(ref_ls["ls_period_d"]):
                out["ls_period_d"] = ref_ls["ls_period_d"]
                out["ls_power"] = ref_ls["ls_power"]
                out["ls_amp_pp"] = ref_ls["ls_amp_pp"]
                out["log10_ls_fap"] = ref_ls["log10_ls_fap"]
                if ref_ls["ls_band_agree"]:
                    out["ls_band_agree"] = True

    bls_alias = bool(is_diurnal_alias(1.0 / out["bls_period_d"])) if math.isfinite(out["bls_period_d"]) and out["bls_period_d"] > 0 else False
    ls_alias = bool(is_diurnal_alias(1.0 / out["ls_period_d"])) if math.isfinite(out["ls_period_d"]) and out["ls_period_d"] > 0 else False
    out["is_alias_flag"] = bls_alias or (ls_alias and out["ls_power"] >= 0.08)
    return out


def _is_raw_alert(row: dict[str, Any]) -> bool:
    """Return True if a star triggered any Look-Elsewhere-calibrated BLS or high-freq LS alert."""
    bls_snr = _to_finite_float(row.get("bls_snr"))
    bls_sde = _to_finite_float(row.get("bls_sde"))
    ls_pow = _to_finite_float(row.get("ls_power"))
    ls_sde = _to_finite_float(row.get("ls_sde"))
    return (
        (math.isfinite(bls_snr) and bls_snr >= 9.5 and math.isfinite(bls_sde) and bls_sde >= 8.5)
        or (math.isfinite(ls_pow) and ls_pow >= 0.12 and math.isfinite(ls_sde) and ls_sde >= 12.0)
    )


def classify_c012_blind(row: dict[str, Any]) -> tuple[str, str]:
    """Classify one WD into 5 buckets using only Gaia halos and ZTF metrics (zero VSX leakage)."""
    raw_alert = _is_raw_alert(row)
    halo = str(row.get("halo_reason", "CLEAN") or "CLEAN").strip()
    if halo not in ("CLEAN", "", "NOT_CHECKED"):
        return (BUCKET_FP_ALIAS_BLEND, halo) if raw_alert else (BUCKET_QUIET, "QUIET")

    oid_off = _to_finite_float(row.get("max_same_band_oid_offset_mag"))
    chi2_t = _to_finite_float(row.get("chi2_red_trim"))
    if math.isfinite(oid_off) and oid_off >= 0.15 and math.isfinite(chi2_t) and chi2_t < 2.0:
        return (BUCKET_FP_ALIAS_BLEND, "OID_OFFSET_ARTIFACT") if raw_alert else (BUCKET_QUIET, "QUIET")

    bls_p = _to_finite_float(row.get("bls_period_d"))
    bls_snr = _to_finite_float(row.get("bls_snr"))
    bls_sde = _to_finite_float(row.get("bls_sde"))
    bls_depth = _to_finite_float(row.get("bls_depth_mag"))
    n_nights = int(_to_finite_float(row.get("n_in_eclipse_nights")) or 0) if math.isfinite(_to_finite_float(row.get("n_in_eclipse_nights"))) else 0
    n_in_g = int(_to_finite_float(row.get("n_in_g")) or 0) if math.isfinite(_to_finite_float(row.get("n_in_g"))) else 0
    n_in_r = int(_to_finite_float(row.get("n_in_r")) or 0) if math.isfinite(_to_finite_float(row.get("n_in_r"))) else 0
    n_in_raw = _to_finite_float(row.get("n_in_eclipse"))
    n_in = int(n_in_raw) if math.isfinite(n_in_raw) else (n_in_g + n_in_r)
    snr_lono = _to_finite_float(row.get("snr_lono"))
    bls_alias = bool(is_diurnal_alias(1.0 / bls_p)) if math.isfinite(bls_p) and bls_p > 0 else False
    bls_subday = math.isfinite(bls_p) and 0.0 < bls_p <= 1.0

    if (
        bls_subday
        and math.isfinite(bls_snr)
        and bls_snr >= 12.0
        and math.isfinite(bls_sde)
        and bls_sde >= 10.0
        and math.isfinite(bls_depth)
        and bls_depth >= 0.15
        and n_in >= 4
        and n_nights >= 3
        and math.isfinite(snr_lono)
        and snr_lono >= 8.0
        and n_in_g >= 1
        and n_in_r >= 1
        and not bls_alias
    ):
        return BUCKET_STRONG_ECLIPSER, "BLS_STRONG_DUAL_BAND"

    if (
        bls_subday
        and math.isfinite(bls_snr)
        and bls_snr >= 9.5
        and math.isfinite(bls_sde)
        and bls_sde >= 8.5
        and math.isfinite(bls_depth)
        and bls_depth >= 0.08
        and n_in >= 4
        and n_nights >= 2
        and math.isfinite(snr_lono)
        and snr_lono >= 6.0
        and n_in_g >= 1
        and n_in_r >= 1
        and not bls_alias
    ):
        return BUCKET_CAND_TRANSIT, "BLS_CANDIDATE_MULTI_NIGHT"

    ls_p = _to_finite_float(row.get("ls_period_d"))
    ls_pow = _to_finite_float(row.get("ls_power"))
    ls_sde = _to_finite_float(row.get("ls_sde"))
    ls_amp = _to_finite_float(row.get("ls_amp_pp"))
    ls_agree = bool(row.get("ls_band_agree", False))
    ls_alias = bool(is_diurnal_alias(1.0 / ls_p)) if math.isfinite(ls_p) and ls_p > 0 else False
    log10_fap = _to_finite_float(row.get("log10_ls_fap"))
    if not math.isfinite(log10_fap) and math.isfinite(ls_pow) and ls_pow > 0.0:
        n_ztf_v = _to_finite_float(row.get("n_ztf_tot"))
        base_v = _to_finite_float(row.get("baseline_d"))
        if math.isfinite(n_ztf_v) and n_ztf_v >= 10:
            log10_fap = compute_ls_log10_fap(ls_pow, int(n_ztf_v), base_v if math.isfinite(base_v) else 1500.0)
        else:
            log10_fap = float("nan")

    if (
        math.isfinite(ls_pow)
        and ls_pow >= 0.12
        and math.isfinite(ls_sde)
        and ls_sde >= 12.0
        and ls_agree
        and math.isfinite(ls_amp)
        and ls_amp >= 0.03
        and not ls_alias
        and (not math.isfinite(oid_off) or oid_off < 0.15)
        and math.isfinite(log10_fap)
        and log10_fap < -6.0
    ):
        return BUCKET_SHORT_PULS_ELL, "LS_DUAL_BAND_HIGHFREQ"

    if raw_alert:
        if bls_alias or ls_alias:
            return BUCKET_FP_ALIAS_BLEND, "DIURNAL_ALIAS"
        if math.isfinite(bls_snr) and bls_snr >= 9.5 and math.isfinite(bls_p) and bls_p > 1.0:
            return BUCKET_FP_ALIAS_BLEND, "LONG_PERIOD_GT_1D"
        if math.isfinite(bls_snr) and bls_snr >= 9.5 and (
            n_in < 4 or n_nights < 2 or not math.isfinite(snr_lono) or snr_lono < 6.0 or n_in_g < 1 or n_in_r < 1
        ):
            return BUCKET_FP_ALIAS_BLEND, "SINGLE_NIGHT_LOW_POINTS_OR_SINGLE_BAND"
        if math.isfinite(ls_pow) and ls_pow >= 0.12 and not ls_agree:
            return BUCKET_FP_ALIAS_BLEND, "SINGLE_BAND_LS_GLITCH"
        if math.isfinite(ls_pow) and ls_pow >= 0.12 and (not math.isfinite(log10_fap) or log10_fap >= -6.0):
            return BUCKET_FP_ALIAS_BLEND, "LS_LOOK_ELSEWHERE_FAP"
        return BUCKET_FP_ALIAS_BLEND, "FAILED_VETTING_GATE"

    return BUCKET_QUIET, "QUIET"


def classify_c012_bucket(row: dict[str, Any]) -> tuple[str, str]:
    """Classify one WD into the final 5 buckets (wraps ``classify_c012_blind`` cleanly)."""
    return classify_c012_blind(row)
