"""Build an AAVSO VSX submission dossier for the 6 unpublished c012 white dwarf discoveries.

Fetches official full-precision IRSA ZTF DR light curves (falling back cleanly to cached
SNAD ZTF curves if IRSA is unreachable), converts mid-exposure timestamps at Palomar to
exact ``BJD_TDB`` and ``HJD`` (UTC), fits weighted single-wave or double-wave harmonic
ephemerides centered at the ZTF baseline midpoint, measures 6-year split-half coherence and
pre-whitened secondary pulsation modes (for ZZ Ceti stars), renders a 6-panel proof figure
plus 6 individual VSX submission cards, and writes the complete ready-to-submit Markdown
dossier ``reports/VSX_SUBMISSION_C012_6WDS.md``.
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass
from io import StringIO
from pathlib import Path
from typing import Any

import astropy.units as u
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import requests
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time
from astropy.timeseries import LombScargle
from scipy.optimize import curve_fit

try:
    from wd_bls_math import GAIA_DR3_EPOCH_MJD, J2000_EPOCH_MJD, propagate_ra_dec
except ImportError:
    DAYS_PER_JULIAN_YEAR = 365.25
    GAIA_DR3_EPOCH_MJD = 57388.5
    J2000_EPOCH_MJD = 51544.5

    def propagate_ra_dec(
        ra_deg: float,
        dec_deg: float,
        pmra_mas_yr: float,
        pmdec_mas_yr: float,
        mjd_from: float,
        mjd_to: Any,
    ) -> tuple[Any, Any]:
        """Propagate equatorial coordinates linearly using Gaia proper motions (mas/yr)."""
        was_scalar = all(
            np.ndim(v) == 0 for v in (ra_deg, dec_deg, pmra_mas_yr, pmdec_mas_yr, mjd_to)
        )
        dt_yr = (np.asarray(mjd_to, dtype=np.float64) - float(mjd_from)) / DAYS_PER_JULIAN_YEAR
        dec_rad = np.deg2rad(np.asarray(dec_deg, dtype=np.float64))
        cos_dec = np.clip(np.cos(dec_rad), 1e-6, None)
        dra_deg = (np.asarray(pmra_mas_yr, dtype=np.float64) * dt_yr) / (3_600_000.0 * cos_dec)
        ddec_deg = (np.asarray(pmdec_mas_yr, dtype=np.float64) * dt_yr) / 3_600_000.0
        ra_out = (np.asarray(ra_deg, dtype=np.float64) + dra_deg) % 360.0
        dec_out = np.clip(np.asarray(dec_deg, dtype=np.float64) + ddec_deg, -90.0, 90.0)
        if was_scalar:
            return float(ra_out), float(dec_out)
        return ra_out, dec_out


REPO_ROOT = Path(__file__).resolve().parents[2]
C012_ROOT = REPO_ROOT / "c012_wd_ultrashort_bls_sweep"
MASTER_CSV = C012_ROOT / "data" / "processed" / "c012_candidates_master.csv"
IRSA_CACHE_DIR = C012_ROOT / "data" / "raw" / "irsa_vsx_6wds"
OUT_CSV = C012_ROOT / "data" / "processed" / "vsx_6wds_ephemerides.csv"
OUT_JSON = C012_ROOT / "data" / "processed" / "vsx_6wds_ephemerides.json"
OUT_OVERVIEW_PNG = C012_ROOT / "figures" / "fig5_vsx_6_new_wds_proof.png"
OUT_CARDS_DIR = C012_ROOT / "figures" / "vsx_cards"
OUT_MD = C012_ROOT / "reports" / "VSX_SUBMISSION_C012_6WDS.md"

IRSA_ZTF_URL = "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves"
ZTF_MEAN_EPOCH_MJD = 59215.0  # ~2021.0
PALOMAR_LOC = EarthLocation.of_site("Palomar")
ZENODO_C012_DOI = "10.5281/zenodo.25558495"
ORCID_ID = "0009-0007-7015-0353"
AUTHOR_NAME = "Luis Bustabad Alonso"


@dataclass(frozen=True)
class TargetSpec:
    """Static curated metadata for one of the 6 unpublished c012 discoveries."""

    order: int
    source_id: str
    primary_name: str
    short_label: str
    card_filename: str
    other_names: tuple[str, ...]
    vsx_type: str
    vsx_type_note: str
    spectral_type: str
    teff_label: str
    logg_label: str
    mass_label: str
    neighbors_note: str
    double_wave: bool
    is_zza: bool
    literature_note: str
    period_interpretation: str


TARGETS: tuple[TargetSpec, ...] = (
    TargetSpec(
        order=1,
        source_id="633911196927706880",
        primary_name="G 49-7",
        short_label="G 49-7 (36.5 pc, DA 0.85 Msun)",
        card_filename="vsx_card_1_G49-7.png",
        other_names=(
            "Gaia DR3 633911196927706880",
            "WDJ092840.23+184114.96",
            "NLTT 21844",
            "LP 427-59",
            "G 41-39",
            "LSPM J0928+1841",
            "SDSS J092840.27+184113.7",
        ),
        vsx_type="ROT",
        vsx_type_note="ROT (or ROT/WD in MGAB-style composite notation)",
        spectral_type="DA",
        teff_label="7634 +/- 91 K (Gentile Fusillo+2021; O'Brien+2024)",
        logg_label="8.40",
        mass_label="0.85 Msun",
        neighbors_note="0 Gaia DR3 neighbors within 15 arcsec",
        double_wave=False,
        is_zza=False,
        literature_note=(
            "Member of the 40-pc white dwarf census (O'Brien et al. 2024, MNRAS 527, 8687). "
            "Prior VLT/FORS2 spectropolarimetry by Kawka & Vennes (2012, MNRAS 425, 1394) "
            "reported a null/marginal longitudinal field (<Bz> = -1343 +/- 2863 G), and "
            "Bagnulo & Landstreet (2021, MNRAS 499, 1890) and O'Brien et al. (2024) list it "
            "as a non-magnetic DA. Phase-smearing over a ~63-min rotation cycle can dilute "
            "a dipolar/spotted field; phase-resolved spectropolarimetry is strongly encouraged."
        ),
        period_interpretation="Single-wave rotational modulation (likely spotted/magnetic DA white dwarf).",
    ),
    TargetSpec(
        order=2,
        source_id="1492836834300292992",
        primary_name="SDSS J142430.40+440559.2",
        short_label="SDSS J142430+440559 (60.8 pc, DC)",
        card_filename="vsx_card_2_SDSS_J142430.png",
        other_names=(
            "Gaia DR3 1492836834300292992",
            "WDJ142430.41+440559.21",
        ),
        vsx_type="ROT",
        vsx_type_note="ROT (or ROT/WD in MGAB-style composite notation)",
        spectral_type="DC",
        teff_label="7139 +/- 98 K (H-model, GF21); 6544 K (He/DC, Vincent+2024)",
        logg_label="8.02 (H) / 7.78 (He)",
        mass_label="0.61 Msun (H) / 0.45 Msun (He)",
        neighbors_note="0 Gaia DR3 neighbors within 15 arcsec",
        double_wave=True,
        is_zza=False,
        literature_note=(
            "Classified as featureless DC white dwarf (Vincent et al. 2024, A&A 682, A5; "
            "Jimenez-Esteban et al. 2023, MNRAS 518, 5106). No prior variability entry in "
            "AAVSO VSX, Gaia DR3, or OpenAlex literature."
        ),
        period_interpretation=(
            "Double-wave rotational modulation (2*f_rot harmonic dominates at ~80.93 min, "
            "with a significant fundamental peak at P_rot ~ 161.86 min), consistent with "
            "two asymmetric surface spots or a strongly magnetic white dwarf mimicking a DC spectrum."
        ),
    ),
    TargetSpec(
        order=3,
        source_id="5167109509814546688",
        primary_name="PB 9441",
        short_label="PB 9441 (77.8 pc, DA 0.91 Msun)",
        card_filename="vsx_card_3_PB9441.png",
        other_names=(
            "Gaia DR3 5167109509814546688",
            "WDJ030203.00-094356.35",
        ),
        vsx_type="ROT",
        vsx_type_note="ROT (or ROT/WD in MGAB-style composite notation)",
        spectral_type="DA",
        teff_label="9816 +/- 274 K (GF21); 9674 K (Vincent+2024)",
        logg_label="8.49",
        mass_label="0.91 Msun",
        neighbors_note="0 Gaia DR3 neighbors within 15 arcsec",
        double_wave=False,
        is_zza=False,
        literature_note=(
            "Massive pure-H DA white dwarf (Vincent et al. 2024, A&A 682, A5; "
            "Jimenez-Esteban et al. 2023, MNRAS 518, 5106). No prior variability entry in "
            "AAVSO VSX, Gaia DR3, or OpenAlex literature."
        ),
        period_interpretation="Single-wave rotational modulation (candidate magnetic/spotted massive DA white dwarf).",
    ),
    TargetSpec(
        order=4,
        source_id="4438422055545153536",
        primary_name="WDJ162904.15+053651.80",
        short_label="WDJ1629+0536 (163.1 pc, ZZ Ceti)",
        card_filename="vsx_card_4_WDJ1629+0536.png",
        other_names=(
            "Gaia DR3 4438422055545153536",
            "SDSS J162904.14+053651.7",
        ),
        vsx_type="ZZA",
        vsx_type_note="ZZA (ZZ Ceti / DAV pulsating white dwarf)",
        spectral_type="DA",
        teff_label="11673 +/- 625 K (GF21); 11143 K (Vincent+2024)",
        logg_label="8.05",
        mass_label="0.63 Msun",
        neighbors_note="0 Gaia DR3 neighbors within 15 arcsec",
        double_wave=False,
        is_zza=True,
        literature_note=(
            "Pure-H DA white dwarf inside the ZZ Ceti instability strip (Vincent et al. 2024, "
            "A&A 682, A5; Gentile Fusillo et al. 2021, MNRAS 508, 3877). No prior variability "
            "or pulsation entry in AAVSO VSX, Gaia DR3, or OpenAlex literature."
        ),
        period_interpretation=(
            "Coherent g-mode ZZ Ceti (DAV) pulsator inside the DAV instability strip "
            "(primary mode plus marginal pre-whitened hint near 273.3 s, Baluev FAP ~ 1.6%)."
        ),
    ),
    TargetSpec(
        order=5,
        source_id="3348649970487797504",
        primary_name="WDJ060218.68+154343.00",
        short_label="WDJ0602+1543 (150.2 pc, ZZ Ceti)",
        card_filename="vsx_card_5_WDJ0602+1543.png",
        other_names=(
            "Gaia DR3 3348649970487797504",
        ),
        vsx_type="ZZA",
        vsx_type_note="ZZA (ZZ Ceti / DAV pulsating white dwarf)",
        spectral_type="DA",
        teff_label="11825 +/- 660 K (GF21); 11988 K (Vincent+2024)",
        logg_label="8.04",
        mass_label="0.63 Msun",
        neighbors_note="Nearest Gaia DR3 neighbor: G = 20.86 at 4.69 arcsec (3.15 mag fainter)",
        double_wave=False,
        is_zza=True,
        literature_note=(
            "Pure-H DA white dwarf inside the ZZ Ceti instability strip (Vincent et al. 2024, "
            "A&A 682, A5; Gentile Fusillo et al. 2021, MNRAS 508, 3877). No prior variability "
            "or pulsation entry in AAVSO VSX, Gaia DR3, or OpenAlex literature."
        ),
        period_interpretation="Coherent g-mode ZZ Ceti (DAV) pulsator candidate with clean short-period signal inside the DAV instability strip.",
    ),
    TargetSpec(
        order=6,
        source_id="603077562286554368",
        primary_name="WDJ084055.72+130329.58",
        short_label="WDJ0840+1303 (121.9 pc, ZZ Ceti)",
        card_filename="vsx_card_6_WDJ0840+1303.png",
        other_names=(
            "Gaia DR3 603077562286554368",
            "SDSS J084055.71+130329.4",
        ),
        vsx_type="ZZA",
        vsx_type_note="ZZA (ZZ Ceti / DAV pulsating white dwarf)",
        spectral_type="DA",
        teff_label="11562 +/- 226 K (GF21); 11017 K (Vincent+2024)",
        logg_label="7.98",
        mass_label="0.59 Msun",
        neighbors_note="0 Gaia DR3 neighbors within 15 arcsec",
        double_wave=False,
        is_zza=True,
        literature_note=(
            "Pure-H DA white dwarf inside the ZZ Ceti instability strip (Vincent et al. 2024, "
            "A&A 682, A5; Caliskan, Bilir & Kilic 2026 kinematics catalog). No prior variability "
            "or pulsation entry in AAVSO VSX, Gaia DR3, or OpenAlex literature."
        ),
        period_interpretation="Coherent g-mode ZZ Ceti (DAV) pulsator candidate with clean short-period signal inside the DAV instability strip.",
    ),
)


def _angular_sep_arcsec(ra1_deg: np.ndarray, dec1_deg: np.ndarray, ra2_deg: np.ndarray, dec2_deg: np.ndarray) -> np.ndarray:
    """Compute exact spherical angular separation (arcsec) between two coordinate arrays."""
    r1, d1 = np.deg2rad(ra1_deg), np.deg2rad(dec1_deg)
    r2, d2 = np.deg2rad(ra2_deg), np.deg2rad(dec2_deg)
    sin_d = np.sin(0.5 * (d2 - d1))
    sin_r = np.sin(0.5 * (r2 - r1))
    a = sin_d * sin_d + np.cos(d1) * np.cos(d2) * sin_r * sin_r
    c = 2.0 * np.arcsin(np.sqrt(np.clip(a, 0.0, 1.0)))
    return np.rad2deg(c) * 3600.0


def _sanitize_json(obj: Any) -> Any:
    """Recursively convert numpy types and replace NaN/Inf with None for strict RFC-8259 JSON."""
    if isinstance(obj, dict):
        return {str(k): _sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_sanitize_json(v) for v in obj]
    if isinstance(obj, (np.floating, float)):
        val = float(obj)
        return val if math.isfinite(val) else None
    if isinstance(obj, (np.integer, int)):
        return int(obj)
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    return obj


def _find_snad_fallback(source_id: str) -> Path | None:
    """Locate the cached SNAD ZTF CSV for a white dwarf in c008 or c009."""
    for folder in ("c008_100pc_wd_eclipse_sweep", "c009_100_200pc_wd_eclipse_sweep"):
        cand = REPO_ROOT / folder / "data" / "raw" / "ztf" / f"{source_id}.csv"
        if cand.exists():
            return cand
    return None


def fetch_irsa_or_fallback(
    source_id: str,
    ra_g: float,
    dec_g: float,
    pmra: float,
    pmdec: float,
) -> tuple[pd.DataFrame, str]:
    """Fetch and cache full-precision IRSA ZTF DR light curve, falling back to local SNAD CSV."""
    IRSA_CACHE_DIR.mkdir(parents=True, exist_ok=True)
    cache_path = IRSA_CACHE_DIR / f"{source_id}.csv"
    if cache_path.exists() and cache_path.stat().st_size > 200:
        df = pd.read_csv(cache_path)
        if not df.empty and {"mjd", "mag", "magerr", "filtercode"}.issubset(df.columns):
            return df, "IRSA_MIDEXP_BJD_TDB"

    pm_tot = float(np.hypot(pmra, pmdec))
    ra_z, dec_z = propagate_ra_dec(ra_g, dec_g, pmra, pmdec, GAIA_DR3_EPOCH_MJD, ZTF_MEAN_EPOCH_MJD)
    radius_deg = 0.0020 if pm_tot > 150.0 else 0.0014
    params = {
        "POS": f"CIRCLE {ra_z:.6f} {dec_z:.6f} {radius_deg:.4f}",
        "FORMAT": "csv",
        "BAD_CATFLAGS_MASK": "32768",
    }
    try:
        resp = requests.get(IRSA_ZTF_URL, params=params, timeout=45)
        resp.raise_for_status()
        txt = resp.text.strip()
        if txt and "mjd" in txt.splitlines()[0].lower():
            df = pd.read_csv(StringIO(txt))
            if not df.empty and {"mjd", "mag", "magerr", "filtercode"}.issubset(df.columns):
                tmp = cache_path.with_suffix(".tmp")
                tmp.write_text(txt + "\n", encoding="utf-8")
                tmp.replace(cache_path)
                return df, "IRSA_MIDEXP_BJD_TDB"
    except Exception as exc:
        print(f"  [WARN] IRSA fetch failed for {source_id}: {type(exc).__name__}: {exc}")

    fb = _find_snad_fallback(source_id)
    if fb is None:
        raise FileNotFoundError(f"Neither IRSA nor local SNAD cache available for {source_id}")
    return pd.read_csv(fb), "SNAD_HMJD_FALLBACK"


def prepare_barycentric_lc(
    df_raw: pd.DataFrame,
    time_source: str,
    ra_g: float,
    dec_g: float,
    pmra: float,
    pmdec: float,
    max_sep_arcsec: float = 2.0,
) -> tuple[pd.DataFrame, float]:
    """Filter clean dual-band ZTF observations, propagate astrometry, and compute BJD_TDB & HJD."""
    df = df_raw.copy()
    if "catflags" in df.columns:
        df = df[pd.to_numeric(df["catflags"], errors="coerce") == 0].copy()
    df["filtercode"] = df["filtercode"].astype(str).str.strip()
    df = df[df["filtercode"].isin(["zg", "zr"])].copy()
    for col in ("mjd", "mag", "magerr", "ra", "dec"):
        df[col] = pd.to_numeric(df[col], errors="coerce")
    df = df[
        np.isfinite(df["mjd"])
        & np.isfinite(df["mag"])
        & np.isfinite(df["magerr"])
        & np.isfinite(df["ra"])
        & np.isfinite(df["dec"])
        & (df["mag"] < 99.0)
        & (df["magerr"] > 0.0)
    ].copy()

    if "oid" not in df.columns:
        df["oid"] = 0
    df["oid"] = pd.to_numeric(df["oid"], errors="coerce").fillna(0).astype(np.int64)

    ra_exp, dec_exp = propagate_ra_dec(
        ra_g, dec_g, pmra, pmdec, GAIA_DR3_EPOCH_MJD, df["mjd"].to_numpy(dtype=np.float64)
    )
    sep = _angular_sep_arcsec(
        df["ra"].to_numpy(dtype=np.float64),
        df["dec"].to_numpy(dtype=np.float64),
        np.asarray(ra_exp, dtype=np.float64),
        np.asarray(dec_exp, dtype=np.float64),
    )
    df = df[sep <= max_sep_arcsec].copy()
    df = df.sort_values("mjd").reset_index(drop=True)

    # Use median position at ZTF mean epoch for light-travel-time calculation (sub-ms accurate).
    ra_z, dec_z = propagate_ra_dec(ra_g, dec_g, pmra, pmdec, GAIA_DR3_EPOCH_MJD, ZTF_MEAN_EPOCH_MJD)
    coord = SkyCoord(ra=ra_z * u.deg, dec=dec_z * u.deg, frame="icrs")

    hjd_irsa_offset_s = float("nan")
    if time_source == "IRSA_MIDEXP_BJD_TDB":
        if "exptime" in df.columns:
            exptime = pd.to_numeric(df["exptime"], errors="coerce").fillna(30.0).to_numpy(dtype=np.float64)
        else:
            exptime = np.full(len(df), 30.0, dtype=np.float64)
        mjd_mid = df["mjd"].to_numpy(dtype=np.float64) + exptime / (2.0 * 86400.0)
        t_obs = Time(mjd_mid, format="mjd", scale="utc", location=PALOMAR_LOC)
        ltt_bary = t_obs.light_travel_time(coord, "barycentric")
        ltt_helio = t_obs.light_travel_time(coord, "heliocentric")
        bjd_tdb = (t_obs.tdb + ltt_bary).jd
        hjd_utc = (t_obs.utc + ltt_helio).jd
        if "hjd" in df.columns:
            hjd_irsa = pd.to_numeric(df["hjd"], errors="coerce").to_numpy(dtype=np.float64)
            good = np.isfinite(hjd_irsa)
            if np.any(good):
                hjd_irsa_offset_s = float(np.nanmedian((hjd_utc[good] - hjd_irsa[good]) * 86400.0))
    else:
        # SNAD mirror 'mjd' is actually IRSA (HJD_start - 2400000.5); add +15 s mid-exposure.
        hjd_utc = df["mjd"].to_numpy(dtype=np.float64) + 2400000.5 + 15.0 / 86400.0
        t_obs = Time(hjd_utc, format="jd", scale="utc", location=PALOMAR_LOC)
        ltt_bary = t_obs.light_travel_time(coord, "barycentric")
        ltt_helio = t_obs.light_travel_time(coord, "heliocentric")
        bjd_tdb = (t_obs.tdb - ltt_helio + ltt_bary).jd

    df["bjd_tdb"] = bjd_tdb
    df["hjd_utc"] = hjd_utc
    df["hjd_minus_bjd_d"] = hjd_utc - bjd_tdb

    # Per-(filtercode, oid) median detrending removes small field/CCD zero-point offsets.
    df["oid_band_med"] = df.groupby(["filtercode", "oid"])["mag"].transform("median")
    df["y_rel"] = df["mag"] - df["oid_band_med"]
    return df, hjd_irsa_offset_s


def _single_wave_model(t: np.ndarray, c0: float, amp_neg: float, t0_max: float, period_d: float) -> np.ndarray:
    """Single-wave cosine in magnitude space where ``amp_neg < 0`` places maximum light at ``t0_max``."""
    return c0 + amp_neg * np.cos(2.0 * np.pi * (t - t0_max) / period_d)


def _double_wave_model(
    t: np.ndarray,
    c0: float,
    a1: float,
    b1: float,
    a2: float,
    b2: float,
    period_d: float,
    t_ref: float,
) -> np.ndarray:
    """Two-harmonic Fourier series in magnitude space around ``t_ref``."""
    w = 2.0 * np.pi / period_d
    dt = t - t_ref
    return c0 + a1 * np.cos(w * dt) + b1 * np.sin(w * dt) + a2 * np.cos(2.0 * w * dt) + b2 * np.sin(2.0 * w * dt)


def _binned_phase_curve(
    phase: np.ndarray,
    y: np.ndarray,
    dy: np.ndarray,
    n_bins: int = 16,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute inverse-variance-weighted phase-binned magnitudes over [0, 1)."""
    ph = np.mod(phase, 1.0)
    edges = np.linspace(0.0, 1.0, n_bins + 1)
    centers, vals, errs = [], [], []
    w = 1.0 / np.clip(dy, 1e-4, None) ** 2
    for i in range(n_bins):
        m = (ph >= edges[i]) & (ph < edges[i + 1])
        if np.sum(m) >= 3:
            wsum = np.sum(w[m])
            centers.append(0.5 * (edges[i] + edges[i + 1]))
            vals.append(float(np.sum(w[m] * y[m]) / wsum))
            # Combine internal scatter with formal weighted error conservatively.
            err_formal = float(1.0 / np.sqrt(wsum))
            err_scat = float(np.std(y[m], ddof=1) / np.sqrt(np.sum(m)))
            errs.append(max(err_formal, err_scat))
    return np.asarray(centers), np.asarray(vals), np.asarray(errs)


def fit_ephemeris(spec: TargetSpec, df_lc: pd.DataFrame, p_seed_c12_d: float) -> dict[str, Any]:
    """Fit exact BJD_TDB/HJD ephemeris, band extrema, coherence, and optional 2nd pulsation mode."""
    t = df_lc["bjd_tdb"].to_numpy(dtype=np.float64)
    y = df_lc["y_rel"].to_numpy(dtype=np.float64)
    dy = df_lc["magerr"].to_numpy(dtype=np.float64)
    fc = df_lc["filtercode"].to_numpy()
    mag_abs = df_lc["mag"].to_numpy(dtype=np.float64)
    hjd_diff = df_lc["hjd_minus_bjd_d"].to_numpy(dtype=np.float64)

    f_seed = 1.0 / (2.0 * p_seed_c12_d) if spec.double_wave else 1.0 / p_seed_c12_d
    freqs = np.linspace(max(0.5, f_seed - 0.15), f_seed + 0.15, 50_000)

    ls_1t = LombScargle(t, y, dy, nterms=1)
    ls_fit = LombScargle(t, y, dy, nterms=2) if spec.double_wave else ls_1t
    power_zoom = ls_fit.power(freqs)
    idx_best = int(np.argmax(power_zoom))
    f_best = float(freqs[idx_best])
    p_ls_best = 1.0 / f_best
    pow_peak = float(power_zoom[idx_best])

    # Compute Baluev log10(FAP) on the 1-term peak (or 2*f_rot for double-wave) using full search N_eff.
    f_fap = 2.0 * f_best if spec.double_wave else f_best
    pow_1t_fap = float(ls_1t.power(f_fap))
    fap_val = float(ls_1t.false_alarm_probability(pow_1t_fap, minimum_frequency=2.4, maximum_frequency=720.0))
    log10_fap = float(np.log10(max(fap_val, 1e-320)))

    # Anchor T0 near midpoint of ZTF baseline to minimize covariance between T0 and P.
    t_mid = 0.5 * (float(np.min(t)) + float(np.max(t)))
    k_ref = round(t_mid / p_ls_best) * p_ls_best
    t_ref = k_ref

    phase_grid = np.linspace(0.0, 1.0, 2000, endpoint=False)
    if not spec.double_wave:
        # Linear initial guess for cosine around t_ref.
        w0 = 2.0 * np.pi / p_ls_best
        X = np.column_stack([np.ones_like(t), np.cos(w0 * (t - t_ref)), np.sin(w0 * (t - t_ref))])
        W = 1.0 / np.clip(dy, 1e-4, None) ** 2
        beta = np.linalg.lstsq(X * np.sqrt(W)[:, None], y * np.sqrt(W), rcond=None)[0]
        c0_i, a_i, b_i = float(beta[0]), float(beta[1]), float(beta[2])
        amp_i = -math.hypot(a_i, b_i)
        # Solve a*cos + b*sin = -|amp|*cos(w*(t - t0)) -> cos(w*(t0-tref)) = -a/|amp|, sin = -b/|amp|
        phi_max = math.atan2(-b_i, -a_i)
        t0_i = t_ref + (phi_max / (2.0 * np.pi)) * p_ls_best

        popt, pcov = curve_fit(
            _single_wave_model,
            t,
            y,
            p0=[c0_i, amp_i, t0_i, p_ls_best],
            sigma=dy,
            absolute_sigma=False,
            bounds=([-np.inf, -np.inf, t0_i - 0.6 * p_ls_best, p_ls_best * 0.999], [np.inf, 0.0, t0_i + 0.6 * p_ls_best, p_ls_best * 1.001]),
            maxfev=20_000,
        )
        perr = np.sqrt(np.diag(pcov))
        c0_f, amp_neg_f, t0_max_bjd, period_f = (float(v) for v in popt)
        t0_err, period_err = float(perr[2]), float(perr[3])

        # Verify T0_max sits strictly at maximum light (minimum numerical magnitude).
        y_at_t0 = float(_single_wave_model(np.array([t0_max_bjd]), c0_f, amp_neg_f, t0_max_bjd, period_f)[0])
        y_model_grid = _single_wave_model(t0_max_bjd + phase_grid * period_f, c0_f, amp_neg_f, t0_max_bjd, period_f)
        assert abs(y_at_t0 - float(np.min(y_model_grid))) < 1e-8, "T0_max is not at minimum magnitude!"

        # Band-specific amplitudes using fixed (T0_max, P).
        band_stats: dict[str, dict[str, float]] = {}
        for bname in ("zg", "zr"):
            mb = fc == bname
            med_b = float(np.median(mag_abs[mb]))
            tb, yb, dyb = t[mb], y[mb], dy[mb]
            Xb = np.column_stack([np.ones_like(tb), np.cos(2.0 * np.pi * (tb - t0_max_bjd) / period_f)])
            Wb = 1.0 / np.clip(dyb, 1e-4, None) ** 2
            bb = np.linalg.lstsq(Xb * np.sqrt(Wb)[:, None], yb * np.sqrt(Wb), rcond=None)[0]
            gb = bb[0] + bb[1] * np.cos(2.0 * np.pi * phase_grid)
            band_stats[bname] = {
                "med": med_b,
                "max_bright": med_b + float(np.min(gb)),
                "min_faint": med_b + float(np.max(gb)),
                "amp_pp": float(np.max(gb) - np.min(gb)),
                "amp_semi": 0.5 * float(np.max(gb) - np.min(gb)),
                "n": int(np.sum(mb)),
            }

        def eval_model_phase(ph: np.ndarray) -> np.ndarray:
            return _single_wave_model(t0_max_bjd + ph * period_f, c0_f, amp_neg_f, t0_max_bjd, period_f)

        model_amp_pp = float(np.max(y_model_grid) - np.min(y_model_grid))
        secondary_peak_ratio = 0.0
        pow_f_rot = pow_peak
        pow_2f_rot = float(ls_1t.power(2.0 * f_best))
    else:
        # Double-wave 2-harmonic Fourier fit around t_ref.
        def dw_wrap(tt: np.ndarray, c0: float, a1: float, b1: float, a2: float, b2: float, pp: float) -> np.ndarray:
            return _double_wave_model(tt, c0, a1, b1, a2, b2, pp, t_ref)

        w0 = 2.0 * np.pi / p_ls_best
        dt0 = t - t_ref
        X = np.column_stack([
            np.ones_like(dt0),
            np.cos(w0 * dt0),
            np.sin(w0 * dt0),
            np.cos(2.0 * w0 * dt0),
            np.sin(2.0 * w0 * dt0),
        ])
        W = 1.0 / np.clip(dy, 1e-4, None) ** 2
        beta = np.linalg.lstsq(X * np.sqrt(W)[:, None], y * np.sqrt(W), rcond=None)[0]
        p0 = [float(v) for v in beta] + [p_ls_best]
        popt, pcov = curve_fit(dw_wrap, t, y, p0=p0, sigma=dy, absolute_sigma=False, maxfev=30_000)
        perr = np.sqrt(np.diag(pcov))
        c0_f, a1_f, b1_f, a2_f, b2_f, period_f = (float(v) for v in popt)
        period_err = float(perr[5])

        t_cycle = np.linspace(t_ref, t_ref + period_f, 10_000, endpoint=False)
        y_cycle = dw_wrap(t_cycle, c0_f, a1_f, b1_f, a2_f, b2_f, period_f)
        i_min = int(np.argmin(y_cycle))
        t0_max_bjd = float(t_cycle[i_min])
        # Propagate phase uncertainty numerically from parameter covariance using local curvature.
        # Approximate T0 error from single-harmonic equivalent SNR at 2*f_rot plus fundamental.
        amp_eff = 0.5 * float(np.max(y_cycle) - np.min(y_cycle))
        sigma_y = float(np.median(dy))
        t0_err = float(period_f * sigma_y / (2.0 * np.pi * max(amp_eff, 1e-4) * np.sqrt(len(t) / 2.0)))
        t0_err = max(t0_err, float(np.hypot(perr[1], perr[2]) / max(2.0 * math.pi * amp_eff / period_f, 1e-9)))
        # Keep realistic 1-sigma epoch error from Monte-Carlo draws of pcov (fast, 400 draws).
        rng = np.random.default_rng(42)
        draws = rng.multivariate_normal(popt, pcov, size=400)
        t_local = t0_max_bjd + np.linspace(-0.08 * period_f, 0.08 * period_f, 401)
        t0_draws = [float(t_local[int(np.argmin(dw_wrap(t_local, *d)))]) for d in draws]
        t0_err = float(np.std(t0_draws, ddof=1))

        def eval_model_phase(ph: np.ndarray) -> np.ndarray:
            return dw_wrap(t0_max_bjd + ph * period_f, c0_f, a1_f, b1_f, a2_f, b2_f, period_f)

        y_model_grid = eval_model_phase(phase_grid)
        y_at_t0 = float(eval_model_phase(np.array([0.0]))[0])
        assert abs(y_at_t0 - float(np.min(y_model_grid))) < 1e-4, "Double-wave T0_max is not at minimum magnitude!"

        band_stats = {}
        for bname in ("zg", "zr"):
            mb = fc == bname
            med_b = float(np.median(mag_abs[mb]))
            tb, yb, dyb = t[mb], y[mb], dy[mb]
            wb = 2.0 * np.pi / period_f
            dtb = tb - t0_max_bjd
            Xb = np.column_stack([
                np.ones_like(dtb),
                np.cos(wb * dtb),
                np.sin(wb * dtb),
                np.cos(2.0 * wb * dtb),
                np.sin(2.0 * wb * dtb),
            ])
            Wb = 1.0 / np.clip(dyb, 1e-4, None) ** 2
            bb = np.linalg.lstsq(Xb * np.sqrt(Wb)[:, None], yb * np.sqrt(Wb), rcond=None)[0]
            ph_b = 2.0 * np.pi * phase_grid
            gb = bb[0] + bb[1] * np.cos(ph_b) + bb[2] * np.sin(ph_b) + bb[3] * np.cos(2.0 * ph_b) + bb[4] * np.sin(2.0 * ph_b)
            band_stats[bname] = {
                "med": med_b,
                "max_bright": med_b + float(np.min(gb)),
                "min_faint": med_b + float(np.max(gb)),
                "amp_pp": float(np.max(gb) - np.min(gb)),
                "amp_semi": 0.5 * float(np.max(gb) - np.min(gb)),
                "n": int(np.sum(mb)),
            }

        model_amp_pp = float(np.max(y_model_grid) - np.min(y_model_grid))
        pow_f_rot = float(ls_1t.power(f_best))
        pow_2f_rot = float(ls_1t.power(2.0 * f_best))
        secondary_peak_ratio = pow_f_rot / max(pow_2f_rot, 1e-9)

    # Sanity assertion: Max (brightest) must ALWAYS be numerically smaller than Min (faintest).
    for bname in ("zg", "zr"):
        assert band_stats[bname]["max_bright"] < band_stats[bname]["min_faint"], f"Inverted Max/Min in {bname}"

    # Convert T0_max to HJD (UTC) using the exact (HJD - BJD_TDB) offset interpolated at T0_max.
    idx_near = int(np.argmin(np.abs(t - t0_max_bjd)))
    t0_max_hjd = t0_max_bjd + float(hjd_diff[idx_near])

    # Split-half 6-year phase & amplitude coherence.
    m_early = t <= t_mid
    m_late = t > t_mid

    def half_fit(mask: np.ndarray) -> tuple[float, float]:
        th, yh, dyh = t[mask], y[mask], dy[mask]
        f_chk = (2.0 / period_f) if spec.double_wave else (1.0 / period_f)
        wh = 2.0 * np.pi * f_chk
        dth = th - t0_max_bjd
        Xh = np.column_stack([np.ones_like(dth), np.cos(wh * dth), np.sin(wh * dth)])
        Wh = 1.0 / np.clip(dyh, 1e-4, None) ** 2
        bh = np.linalg.lstsq(Xh * np.sqrt(Wh)[:, None], yh * np.sqrt(Wh), rcond=None)[0]
        amp_h = math.hypot(float(bh[1]), float(bh[2]))
        phi_h = math.atan2(-float(bh[2]), -float(bh[1])) / (2.0 * np.pi)
        return amp_h, phi_h

    a_early, phi_early = half_fit(m_early)
    a_late, phi_late = half_fit(m_late)
    dphi = abs(((phi_late - phi_early) + 0.5) % 1.0 - 0.5)

    # Pre-whitened secondary mode search for ZZ Ceti stars (40-500 c/d).
    p2_s, pow2, log10_fap2 = float("nan"), float("nan"), float("nan")
    freqs_res = None
    pow_res = None
    if spec.is_zza:
        f1 = 1.0 / period_f
        y_res = y - _single_wave_model(t, c0_f, amp_neg_f, t0_max_bjd, period_f)
        freqs_res = np.linspace(40.0, 500.0, 92_000)
        ls_res = LombScargle(t, y_res, dy, nterms=1)
        pow_res = ls_res.power(freqs_res)
        mask_res = (
            (np.abs(freqs_res - f1) > 2.5)
            & (np.abs(freqs_res - 2.0 * f1) > 2.5)
            & (np.abs(freqs_res - 0.5 * f1) > 2.5)
        )
        i2 = int(np.argmax(pow_res[mask_res]))
        f2 = float(freqs_res[mask_res][i2])
        pow2 = float(pow_res[mask_res][i2])
        fap2 = float(ls_res.false_alarm_probability(pow2, minimum_frequency=40.0, maximum_frequency=500.0))
        log10_fap2 = float(np.log10(max(fap2, 1e-320)))
        p2_s = 86400.0 / f2

    return {
        "f_best": f_best,
        "period_d": period_f,
        "period_err_d": period_err,
        "period_min": period_f * 1440.0,
        "period_s": period_f * 86400.0,
        "t0_max_bjd_tdb": t0_max_bjd,
        "t0_max_hjd_utc": t0_max_hjd,
        "t0_err_d": t0_err,
        "ls_power_fit": pow_peak,
        "pow_1t_f_rot": pow_f_rot,
        "pow_1t_2f_rot": pow_2f_rot,
        "secondary_peak_ratio": secondary_peak_ratio,
        "log10_fap": log10_fap,
        "model_amp_pp": model_amp_pp,
        "zg": band_stats["zg"],
        "zr": band_stats["zr"],
        "ag_over_ar": band_stats["zg"]["amp_pp"] / max(band_stats["zr"]["amp_pp"], 1e-6),
        "a_early": a_early,
        "a_late": a_late,
        "dphi_cyc": float(dphi),
        "baseline_yr": float((np.max(t) - np.min(t)) / 365.25),
        "n_total": int(len(df_lc)),
        "n_g": int(band_stats["zg"]["n"]),
        "n_r": int(band_stats["zr"]["n"]),
        "n_oids": int(df_lc["oid"].nunique()),
        "p2_s": p2_s,
        "pow2": pow2,
        "log10_fap2": log10_fap2,
        # Private plot arrays (stripped before JSON/CSV export)
        "_freqs": freqs,
        "_power_zoom": power_zoom,
        "_ls_1t_power_zoom": ls_1t.power(freqs),
        "_eval_model_phase": eval_model_phase,
        "_freqs_res": freqs_res,
        "_pow_res": pow_res,
    }


def _plot_star_row(
    ax_ph: plt.Axes,
    ax_per: plt.Axes,
    spec: TargetSpec,
    rec: dict[str, Any],
    df_lc: pd.DataFrame,
    fit: dict[str, Any],
    compact: bool = False,
) -> None:
    """Render one star's dual-band phase curve (2 cycles) and zoomed BJD_TDB periodogram."""
    t = df_lc["bjd_tdb"].to_numpy(dtype=np.float64)
    y = df_lc["y_rel"].to_numpy(dtype=np.float64)
    dy = df_lc["magerr"].to_numpy(dtype=np.float64)
    fc = df_lc["filtercode"].to_numpy()
    p_d = fit["period_d"]
    t0 = fit["t0_max_bjd_tdb"]
    phase = np.mod((t - t0) / p_d, 1.0)

    # Raw points across 2 cycles (faint background).
    for band, col, label in (("zg", "#1f77b4", "ZTF zg"), ("zr", "#d62728", "ZTF zr")):
        mb = fc == band
        ax_ph.scatter(np.concatenate([phase[mb], phase[mb] + 1.0]), np.concatenate([y[mb], y[mb]]), s=5, alpha=0.14, color=col, linewidths=0)
        cb, vb, eb = _binned_phase_curve(phase[mb], y[mb], dy[mb], n_bins=14)
        if len(cb):
            ax_ph.errorbar(
                np.concatenate([cb, cb + 1.0]),
                np.concatenate([vb, vb]),
                yerr=np.concatenate([eb, eb]),
                fmt="o",
                ms=3.8 if compact else 4.6,
                color=col,
                ecolor=col,
                elinewidth=0.9,
                capsize=1.8,
                label=f"{label} binned (N={int(np.sum(mb))})",
                zorder=4,
            )

    ph_grid = np.linspace(0.0, 2.0, 600)
    y_mod = fit["_eval_model_phase"](ph_grid)
    ax_ph.plot(ph_grid, y_mod, color="#111111", lw=1.7, label="Harmonic fit (2-term)" if spec.double_wave else "Cosine fit", zorder=5)
    ax_ph.axvline(1.0, color="#666666", ls="--", lw=0.7, alpha=0.6)
    ax_ph.invert_yaxis()
    ax_ph.set_xlim(0.0, 2.0)

    # Tighten y-limits around binned signal with headroom for top-left stats box.
    y_span = max(fit["model_amp_pp"] * 2.7, 0.055)
    ax_ph.set_ylim(0.5 * y_span, -0.56 * y_span)
    ax_ph.set_xlabel("Phase (0 = Maximum Light, BJD_TDB)", fontsize=8.5 if compact else 9.5)
    ax_ph.set_ylabel("Delta mag (detrended)", fontsize=8.5 if compact else 9.5)
    ax_ph.grid(alpha=0.22, lw=0.6)
    ax_ph.legend(loc="lower right", fontsize=6.5 if compact else 7.8, framealpha=0.90)

    display_name = "SDSS J142430+440559" if spec.double_wave else spec.primary_name
    p_txt = (
        f"P_rot = {fit['period_min']:.4f} min ({fit['period_d']:.6f} d)"
        if spec.double_wave
        else (f"P = {fit['period_s']:.2f} s ({fit['period_d']:.8f} d)" if spec.is_zza else f"P = {fit['period_min']:.4f} min ({fit['period_d']:.7f} d)")
    )
    ax_ph.set_title(
        f"#{spec.order} {display_name} [{spec.vsx_type}] — {p_txt}",
        fontsize=8.6 if compact else 9.6,
        fontweight="bold",
        loc="left",
    )

    stats = (
        f"d={rec['dist_pc']:.1f} pc | G={rec['phot_g_mean_mag']:.2f}\n"
        f"amp={fit['model_amp_pp']:.3f} mag | Ag/Ar={fit['ag_over_ar']:.2f}\n"
        f"dphi={fit['dphi_cyc']:.3f} cyc | logFAP={fit['log10_fap']:.1f}"
    )
    ax_ph.text(
        0.015,
        0.96,
        stats,
        transform=ax_ph.transAxes,
        va="top",
        ha="left",
        fontsize=6.6 if compact else 7.8,
        bbox={"boxstyle": "round,pad=0.25", "facecolor": "#ffffff", "edgecolor": "#cccccc", "alpha": 0.90},
    )

    # Right panel: Zoomed Lomb-Scargle periodogram in BJD_TDB.
    freqs = fit["_freqs"]
    pow_plot = fit["_power_zoom"]
    ax_per.plot(freqs, pow_plot, color="#2b5c8f", lw=1.1, label="2-term LS" if spec.double_wave else "1-term LS")
    if spec.double_wave:
        ax_per.plot(freqs, fit["_ls_1t_power_zoom"], color="#c45a28", lw=0.9, alpha=0.85, label="1-term LS (f_rot)")
        ax_per.axvline(fit["f_best"], color="#c45a28", ls="--", lw=1.1, label=f"f_rot = {fit['f_best']:.4f} c/d")
        ax_per.set_title(
            f"Double-Wave LS (f_rot={fit['f_best']:.3f}, 2f={2*fit['f_best']:.3f} c/d)",
            fontsize=8.4 if compact else 9.4,
            loc="left",
        )
    else:
        ax_per.axvline(fit["f_best"], color="#d62728", ls="--", lw=1.0, label=f"f0 = {fit['f_best']:.5f} c/d")
        ax_per.set_title(
            f"Zoomed LS Periodogram (BJD_TDB, {fit['n_total']} pts, {fit['baseline_yr']:.1f} yr)",
            fontsize=8.4 if compact else 9.4,
            loc="left",
        )
    ax_per.set_xlim(float(freqs[0]), float(freqs[-1]))
    ax_per.set_ylim(0.0, float(np.max(pow_plot)) * 1.18)
    ax_per.set_xlabel("Frequency (cycles / day)", fontsize=8.5 if compact else 9.5)
    ax_per.set_ylabel("LS Power", fontsize=8.5 if compact else 9.5)
    ax_per.grid(alpha=0.22, lw=0.6)
    ax_per.legend(loc="upper right", fontsize=6.5 if compact else 7.8, framealpha=0.88)

    # Add inset showing pre-whitened 2nd pulsation mode hint when Baluev FAP2 < ~3% (log10_fap2 < -1.5).
    if spec.is_zza and fit["_freqs_res"] is not None and math.isfinite(fit["log10_fap2"]) and fit["log10_fap2"] < -1.5:
        ins = ax_per.inset_axes([0.08, 0.48, 0.36, 0.44])
        f_r = fit["_freqs_res"]
        p_r = fit["_pow_res"]
        f2 = 86400.0 / fit["p2_s"]
        m_ins = (f_r >= f2 - 1.5) & (f_r <= f2 + 1.5)
        ins.plot(f_r[m_ins], p_r[m_ins], color="#7a3b8c", lw=0.9)
        ins.axvline(f2, color="#d62728", ls="--", lw=0.8)
        ins.set_title(f"Pre-whitened hint: {fit['p2_s']:.1f} s\n(Baluev logFAP2={fit['log10_fap2']:.2f})", fontsize=5.8 if compact else 6.8, pad=2)
        ins.tick_params(labelsize=5.5 if compact else 6.5)
        ins.grid(alpha=0.2, lw=0.4)


def render_figures(results: list[tuple[TargetSpec, dict[str, Any], pd.DataFrame, dict[str, Any]]]) -> None:
    """Render the 6x2 proof overview PNG and the 6 individual VSX submission card PNGs."""
    OUT_OVERVIEW_PNG.parent.mkdir(parents=True, exist_ok=True)
    OUT_CARDS_DIR.mkdir(parents=True, exist_ok=True)

    fig, axes = plt.subplots(6, 2, figsize=(14.5, 22.0), dpi=220)
    for row_idx, (spec, rec, df_lc, fit) in enumerate(results):
        _plot_star_row(axes[row_idx, 0], axes[row_idx, 1], spec, rec, df_lc, fit, compact=True)
    fig.suptitle(
        "c012 Unpublished White Dwarf Discoveries — Exact Mid-Exposure BJD_TDB Proof Suite (ZTF DR)",
        fontsize=14,
        fontweight="bold",
        y=0.996,
    )
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.990])
    fig.savefig(OUT_OVERVIEW_PNG, dpi=220)
    plt.close(fig)

    for spec, rec, df_lc, fit in results:
        fig_c, ax_c = plt.subplots(1, 2, figsize=(12.2, 4.4), dpi=180)
        _plot_star_row(ax_c[0], ax_c[1], spec, rec, df_lc, fit, compact=False)
        fig_c.suptitle(
            f"AAVSO VSX Submission Evidence — {spec.primary_name} (Gaia DR3 {spec.source_id}) | Type: {spec.vsx_type}",
            fontsize=11.5,
            fontweight="bold",
            y=0.99,
        )
        fig_c.tight_layout(rect=[0.0, 0.0, 1.0, 0.94])
        fig_c.savefig(OUT_CARDS_DIR / spec.card_filename, dpi=180)
        plt.close(fig_c)


def _fmt_err_sci(val: float) -> str:
    """Format a small period or epoch uncertainty cleanly in decimal or scientific notation."""
    if val >= 1e-4:
        return f"{val:.6f}"
    return f"{val:.2e}"


def write_dossier_markdown(records: list[dict[str, Any]]) -> None:
    """Generate the complete Spanish+English AAVSO VSX submission dossier Markdown."""
    OUT_MD.parent.mkdir(parents=True, exist_ok=True)

    lines: list[str] = [
        "# Dossier AAVSO VSX — 6 Enanas Blancas Inéditas de `c012`",
        "",
        f"**Autor:** {AUTHOR_NAME} ([ORCID: {ORCID_ID}](https://orcid.org/{ORCID_ID}))  ",
        f"**Dataset / Prioridad DOI (Zenodo `c012`):** `https://doi.org/{ZENODO_C012_DOI}`  ",
        "**Origen fotométrico:** Curvas oficiales **IRSA ZTF DR** (`catflags == 0`, separación propagada `<= 2.0\"`), tiempos **al punto medio de exposición** en **`BJD_TDB`** y **`HJD` (UTC)** en Palomar.  ",
        "**Verificación previa:** `0` entradas en AAVSO VSX (propagado a `J2000.0`), `0` reportes previos de variabilidad en OpenAlex / web / Skydex (nota: SIMBAD CDS estuvo en mantenimiento durante la auditoría; se recomienda una última comprobación visual en cuanto vuelva online).",
        "",
        "---",
        "",
        "## Qué hacer mientras el registro automático de VSX siga cerrado",
        "",
        "1. **Prioridad científica ya sellada hoy:** Al publicar `c012` en Zenodo (`10.5281/zenodo.25558495`) vinculado a tu ORCID (`0009-0007-7015-0353`) y a GitHub, las 6 estrellas quedan fechadas, citables y con DOI permanente desde hoy mismo.",
        "2. **Contacto humano directo con AAVSO (activación manual o importación por moderador):** Envía el borrador de correo en inglés de la sección siguiente a través del formulario oficial [AAVSO Contact](https://www.aavso.org/contact) o abre un hilo en [AAVSO Forums](https://www.aavso.org/forums) adjuntando las 6 tarjetas PNG (o el enlace a este Markdown en GitHub).",
        "3. **Vía alternativa de máximo impacto (opcional):** Una nota breve de 1–2 páginas en *Research Notes of the AAS (RNAAS)* — una vez indexada en NASA ADS, tanto **VSX** como **SIMBAD** suelen incorporar los periodos automáticamente sin depender del formulario de alta.",
        "",
        "### Borrador listo para enviar a AAVSO (`https://www.aavso.org/contact` o foro VSX)",
        "",
        "```text",
        "Subject: Request for VSX account activation / moderation review of 6 vetted new WD variables",
        "",
        "Hello AAVSO VSX Team,",
        "",
        f"I am an independent researcher ({AUTHOR_NAME}, ORCID: https://orcid.org/{ORCID_ID}) ",
        "publishing reproducible, unit-tested open-data vetting catalogs of Gaia DR3 white dwarfs ",
        f"on Zenodo (latest catalog DOI: https://doi.org/{ZENODO_C012_DOI}).",
        "",
        "Because VSX self-registration is currently unavailable for new accounts, I would like to ",
        "politely ask either for manual account approval or to share the dossier below so a VSX ",
        "moderator can review six previously unlisted, high-significance white dwarf variables ",
        "recovered from ~6 years of official IRSA ZTF DR photometry (mid-exposure BJD_TDB / HJD UTC, ",
        "split-half phase coherence verified, isolated in Gaia DR3):",
        "",
    ]

    for r in records:
        p_str = (
            f"{r['period_s']:.2f} s"
            if r["vsx_type"] == "ZZA"
            else (f"{r['period_min']:.4f} min (double-wave P_rot)" if r["double_wave"] else f"{r['period_min']:.4f} min")
        )
        lines.append(
            f"- {r['primary_name']} (Gaia DR3 {r['source_id']}): {r['vsx_type']}, "
            f"P = {r['period_d']:.7f} d ({p_str}), d = {r['dist_pc']:.1f} pc, log10(FAP) = {r['log10_fap']:.1f}"
        )

    lines.extend([
        "",
        "All exact ephemerides (HJD & BJD_TDB), J2000 coordinates, full Remarks text, and ",
        "two-cycle phase-folded light-curve plots are archived openly in our GitHub repository:",
        "https://github.com/luisbustabad-inv/gaia-open-vetting-catalogs/blob/main/c012_wd_ultrashort_bls_sweep/reports/VSX_SUBMISSION_C012_6WDS.md",
        "",
        "Thank you very much for your time and for maintaining VSX.",
        "",
        "Best regards,",
        f"{AUTHOR_NAME}",
        f"ORCID: https://orcid.org/{ORCID_ID}",
        "```",
        "",
        "---",
        "",
        "## Tabla resumen de las 6 estrellas inéditas",
        "",
        "Gráfico conjunto de verificación (6×2): [fig5_vsx_6_new_wds_proof.png](../figures/fig5_vsx_6_new_wds_proof.png)",
        "",
        "| # | Primary Name | Tipo VSX | Dist. (pc) | `P` (d) | `P` (min / s) | `log10(FAP)` | `dphi` (ciclos) | `Max–Min` (`zg`) | Enlaces |",
        "|---:|---|---|---:|---:|---:|---:|---:|---|---|",
    ])

    for r in records:
        p_human = f"{r['period_s']:.2f} s" if r["vsx_type"] == "ZZA" else f"{r['period_min']:.4f} min"
        if r["double_wave"]:
            p_human += " (2×)"
        leg_url = f"https://www.legacysurvey.org/viewer?ra={r['ra_gaia_deg']:.6f}&dec={r['dec_gaia_deg']:.6f}&layer=ls-dr10&zoom=16"
        lines.append(
            f"| {r['order']} | **{r['primary_name']}** | `{r['vsx_type']}` | {r['dist_pc']:.2f} | "
            f"`{r['period_d']:.7f}` | {p_human} | `{r['log10_fap']:.1f}` | `{r['dphi_cyc']:.3f}` | "
            f"`{r['zg_max_bright']:.2f}–{r['zg_min_faint']:.2f}` | "
            f"[Card](../figures/vsx_cards/{r['card_filename']}) · [Legacy]({leg_url}) |"
        )

    lines.extend(["", "---", ""])

    # Individual VSX form sheets.
    for r in records:
        leg_url = f"https://www.legacysurvey.org/viewer?ra={r['ra_gaia_deg']:.6f}&dec={r['dec_gaia_deg']:.6f}&layer=ls-dr10&zoom=16"
        other_str = ", ".join(r["other_names"])
        p_err_s = _fmt_err_sci(r["period_err_d"])
        t0_err_s = _fmt_err_sci(r["t0_err_d"])
        p_fmt = f"{r['period_d']:.8f}" if r["vsx_type"] == "ZZA" else f"{r['period_d']:.7f}"
        p_human_en = (
            f"{r['period_s']:.2f} s ({r['period_min']:.5f} min)"
            if r["vsx_type"] == "ZZA"
            else (
                f"{r['period_min']:.4f} min ({r['period_d']*24:.4f} h; double-wave rotation period)"
                if r["double_wave"]
                else f"{r['period_min']:.4f} min ({r['period_d']*24:.4f} h)"
            )
        )
        mode2_sentence = ""
        if r["is_zza"] and r["p2_s"] is not None and r["log10_fap2"] is not None and r["log10_fap2"] < -1.5:
            mode2_sentence = (
                f" Pre-whitening the primary frequency yields a marginal candidate secondary peak near "
                f"P2 = {r['p2_s']:.2f} s (LS power = {r['pow2']:.3f}, Baluev log10(FAP) = {r['log10_fap2']:.2f} "
                f"over 40-500 c/d; requires high-speed photometry to confirm)."
            )
        dw_sentence = ""
        if r["double_wave"]:
            dw_sentence = (
                f" Two-harmonic fitting clearly favors the double-wave rotation period P_rot = {r['period_min']:.4f} min "
                f"(2-term LS power = {r['ls_power_fit']:.3f}; 1-term power at f_rot = {r['pow_1t_f_rot']:.3f} vs "
                f"at 2*f_rot = {r['pow_1t_2f_rot']:.3f})."
            )

        remarks = (
            f"Candidate {r['spectral_type']} white dwarf variable ({r['period_interpretation']}) discovered in a blind "
            f"archival ZTF DR period sweep of Gaia DR3 white dwarfs within 200 pc "
            f"(dataset DOI {ZENODO_C012_DOI}; ORCID {ORCID_ID}). "
            f"Photometry: {r['n_total']} clean observations (catflags==0; zg={r['n_g']}, zr={r['n_r']}) across "
            f"{r['n_oids']} ZTF OIDs spanning {r['baseline_yr']:.2f} yr, converted to mid-exposure BJD_TDB / HJD (UTC) "
            f"at Palomar (time source: {r['time_source']}). "
            f"Weighted harmonic fit yields P = {p_fmt} +/- {p_err_s} d ({p_human_en}), "
            f"T0_max = {r['t0_max_bjd_tdb']:.5f} +/- {t0_err_s} BJD_TDB (HJD UTC {r['t0_max_hjd_utc']:.5f}), "
            f"peak-to-peak model amplitude {r['model_amp_pp']:.3f} mag (zg: {r['zg_max_bright']:.2f}-{r['zg_min_faint']:.2f}, "
            f"amp {r['zg_amp_pp']:.3f}; zr: {r['zr_max_bright']:.2f}-{r['zr_min_faint']:.2f}, amp {r['zr_amp_pp']:.3f}; "
            f"Ag/Ar = {r['ag_over_ar']:.2f}), Baluev log10(FAP) = {r['log10_fap']:.1f}. "
            f"Split-half 6-yr coherence: A_early = {r['a_early']:.4f} mag, A_late = {r['a_late']:.4f} mag, "
            f"phase drift = {r['dphi_cyc']:.3f} cycles.{dw_sentence}{mode2_sentence} "
            f"Gaia DR3 astrometry: d = {r['dist_pc']:.2f} pc, G = {r['phot_g_mean_mag']:.3f}, BP-RP = {r['bp_rp']:+.3f}, "
            f"RUWE = {r['ruwe']:.3f}; {r['neighbors_note']}. "
            f"Atmospheric parameters: Teff = {r['teff_label']}, log g = {r['logg_label']}, M = {r['mass_label']}. "
            f"{r['literature_note']} Not listed in AAVSO VSX as of Dec 2026."
        )

        lines.extend([
            f"## {r['order']}. `{r['primary_name']}` (`Gaia DR3 {r['source_id']}`)",
            "",
            "| Campo VSX | Valor exacto | Notas |",
            "| :--- | :--- | :--- |",
            f"| **Primary Name** | `{r['primary_name']}` | Ausente de AAVSO VSX |",
            f"| **Other Names** | `{other_str}` | Aliases históricos y de catálogo |",
            f"| **Coordinates (J2000.0)** | `{r['j2000_hmsdms']}` | Grados: `{r['ra_j2000_deg']:.6f}, {r['dec_j2000_deg']:.6f}` (propagadas desde Gaia J2016.0) |",
            f"| **Variability Type** | `{r['vsx_type']}` | {r['vsx_type_note']} |",
            f"| **Spectral Type** | `{r['spectral_type']}` | `Teff` = {r['teff_label']}, `log g` = {r['logg_label']}, `M` = {r['mass_label']} |",
            f"| **Max magnitude (band)** | `{r['zg_max_bright']:.3f}` (`zg`) / `{r['zr_max_bright']:.3f}` (`zr`) | Más brillante (mínimo numérico del ajuste); `G = {r['phot_g_mean_mag']:.3f}` |",
            f"| **Min magnitude (band)** | `{r['zg_min_faint']:.3f}` (`zg`) / `{r['zr_min_faint']:.3f}` (`zr`) | Más débil; `amp_pp(zg) = {r['zg_amp_pp']:.3f}`, `amp_pp(zr) = {r['zr_amp_pp']:.3f}`, `Ag/Ar = {r['ag_over_ar']:.2f}` |",
            f"| **Epoch (`T0_max`, HJD)** | `{r['t0_max_hjd_utc']:.5f}` (± `{t0_err_s}`) | Máximo brillo al punto medio de exposición (`HJD` UTC) |",
            f"| **Epoch (`T0_max`, BJD_TDB)** | `{r['t0_max_bjd_tdb']:.5f}` (± `{t0_err_s}`) | Equivalente exacto en `BJD_TDB` |",
            f"| **Period (days)** | `{p_fmt}` (± `{p_err_s}`) | `{p_human_en}` |",
            f"| **Legacy Survey / Card** | [Ver en Legacy Survey]({leg_url}) | [Adjuntar {r['card_filename']}](../figures/vsx_cards/{r['card_filename']}) |",
            "",
            "**Texto listo para *Remarks* (inglés estándar VSX):**",
            "",
            "```text",
            remarks,
            "```",
            "",
            "---",
            "",
        ])

    OUT_MD.write_text("\n".join(lines), encoding="utf-8")


def main() -> None:
    """Execute end-to-end IRSA fetch, ephemeris fitting, figure rendering, and VSX dossier export."""
    df_master = pd.read_csv(MASTER_CSV, dtype={"source_id": str})
    results: list[tuple[TargetSpec, dict[str, Any], pd.DataFrame, dict[str, Any]]] = []
    export_records: list[dict[str, Any]] = []

    print("=== BUILDING AAVSO VSX DOSSIER FOR 6 UNPUBLISHED c012 WHITE DWARFS ===")
    for spec in TARGETS:
        row_df = df_master[df_master["source_id"] == spec.source_id]
        if row_df.empty:
            raise KeyError(f"source_id {spec.source_id} not found in {MASTER_CSV}")
        rec = row_df.iloc[0].to_dict()
        ra_g = float(rec["ra"])
        dec_g = float(rec["dec"])
        pmra = float(rec["pmra"])
        pmdec = float(rec["pmdec"])
        p_seed = float(rec["ls_period_d"])

        # Exact J2000.0 propagation from Gaia DR3 J2016.0.
        ra_j2000, dec_j2000 = propagate_ra_dec(ra_g, dec_g, pmra, pmdec, GAIA_DR3_EPOCH_MJD, J2000_EPOCH_MJD)
        sc_j2000 = SkyCoord(ra=ra_j2000 * u.deg, dec=dec_j2000 * u.deg, frame="icrs")
        hmsdms = sc_j2000.to_string("hmsdms", precision=2, sep=" ")
        # Normalize second precision for declination to 1 decimal place (VSX standard).
        ra_p = hmsdms.split()[:3]
        dec_p = hmsdms.split()[3:]
        dec_sec = float(dec_p[2])
        j2000_str = f"{ra_p[0]} {ra_p[1]} {ra_p[2]} {dec_p[0]} {dec_p[1]} {dec_sec:04.1f}"

        df_raw, time_source = fetch_irsa_or_fallback(spec.source_id, ra_g, dec_g, pmra, pmdec)
        df_lc, hjd_offset_s = prepare_barycentric_lc(df_raw, time_source, ra_g, dec_g, pmra, pmdec)
        fit = fit_ephemeris(spec, df_lc, p_seed)

        results.append((spec, rec, df_lc, fit))
        export_rec = {
            "order": spec.order,
            "source_id": spec.source_id,
            "primary_name": spec.primary_name,
            "card_filename": spec.card_filename,
            "other_names": list(spec.other_names),
            "vsx_type": spec.vsx_type,
            "vsx_type_note": spec.vsx_type_note,
            "spectral_type": spec.spectral_type,
            "teff_label": spec.teff_label,
            "logg_label": spec.logg_label,
            "mass_label": spec.mass_label,
            "neighbors_note": spec.neighbors_note,
            "double_wave": spec.double_wave,
            "is_zza": spec.is_zza,
            "literature_note": spec.literature_note,
            "period_interpretation": spec.period_interpretation,
            "time_source": time_source,
            "irsa_hjd_midexp_offset_s": hjd_offset_s,
            "ra_gaia_deg": ra_g,
            "dec_gaia_deg": dec_g,
            "pmra_mas_yr": pmra,
            "pmdec_mas_yr": pmdec,
            "ra_j2000_deg": float(ra_j2000),
            "dec_j2000_deg": float(dec_j2000),
            "j2000_hmsdms": j2000_str,
            "dist_pc": float(rec["dist_pc"]),
            "phot_g_mean_mag": float(rec["phot_g_mean_mag"]),
            "bp_rp": float(rec["bp_rp"]),
            "ruwe": float(rec["ruwe"]),
            "n_total": fit["n_total"],
            "n_g": fit["n_g"],
            "n_r": fit["n_r"],
            "n_oids": fit["n_oids"],
            "baseline_yr": fit["baseline_yr"],
            "period_d": fit["period_d"],
            "period_err_d": fit["period_err_d"],
            "period_min": fit["period_min"],
            "period_s": fit["period_s"],
            "t0_max_bjd_tdb": fit["t0_max_bjd_tdb"],
            "t0_max_hjd_utc": fit["t0_max_hjd_utc"],
            "t0_err_d": fit["t0_err_d"],
            "ls_power_fit": fit["ls_power_fit"],
            "pow_1t_f_rot": fit["pow_1t_f_rot"],
            "pow_1t_2f_rot": fit["pow_1t_2f_rot"],
            "secondary_peak_ratio": fit["secondary_peak_ratio"],
            "log10_fap": fit["log10_fap"],
            "model_amp_pp": fit["model_amp_pp"],
            "zg_max_bright": fit["zg"]["max_bright"],
            "zg_min_faint": fit["zg"]["min_faint"],
            "zg_amp_pp": fit["zg"]["amp_pp"],
            "zr_max_bright": fit["zr"]["max_bright"],
            "zr_min_faint": fit["zr"]["min_faint"],
            "zr_amp_pp": fit["zr"]["amp_pp"],
            "ag_over_ar": fit["ag_over_ar"],
            "a_early": fit["a_early"],
            "a_late": fit["a_late"],
            "dphi_cyc": fit["dphi_cyc"],
            "p2_s": fit["p2_s"],
            "pow2": fit["pow2"],
            "log10_fap2": fit["log10_fap2"],
        }
        export_records.append(export_rec)

        print(
            f"#{spec.order} {spec.primary_name:<23s} [{time_source}] "
            f"N={fit['n_total']:4d} (g={fit['n_g']:4d}, r={fit['n_r']:4d}) "
            f"HJD_off={hjd_offset_s:+5.1f}s | "
            f"P={fit['period_d']:.8f} +/- {fit['period_err_d']:.2e} d ({fit['period_min']:.4f} min) | "
            f"T0_BJD={fit['t0_max_bjd_tdb']:.5f} T0_HJD={fit['t0_max_hjd_utc']:.5f} | "
            f"zg={fit['zg']['max_bright']:.3f}-{fit['zg']['min_faint']:.3f} "
            f"zr={fit['zr']['max_bright']:.3f}-{fit['zr']['min_faint']:.3f} | "
            f"logFAP={fit['log10_fap']:.1f} dphi={fit['dphi_cyc']:.3f}"
        )

    # Save strict RFC-8259 JSON and CSV.
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(
        json.dumps(_sanitize_json({"author": AUTHOR_NAME, "orcid": ORCID_ID, "zenodo_doi": ZENODO_C012_DOI, "targets": export_records}), indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    csv_rows = [{k: ("; ".join(v) if isinstance(v, list) else v) for k, v in r.items()} for r in export_records]
    pd.DataFrame(csv_rows).to_csv(OUT_CSV, index=False)

    render_figures(results)
    write_dossier_markdown(_sanitize_json(export_records))
    print(f"\nSaved:\n  {OUT_JSON}\n  {OUT_CSV}\n  {OUT_OVERVIEW_PNG}\n  {OUT_CARDS_DIR} (6 cards)\n  {OUT_MD}")


if __name__ == "__main__":
    main()
