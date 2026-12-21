"""Color #4 (Phase 1): Fetch and cache Theissen & West (2017) (N=584), TW14 overlap,
Upper Sco faint M-dwarf disk positive controls, ESA Gaia DR3 matches/neighbors/
extragalactic flags, DESI Legacy Survey DR10-South + DR9-North Tractor brick cones
from NERSC, and CatWISE2020 proper motions from Harvard VizieR.

How to adapt this script:
- Replace `step1_fetch_tw17_and_tw14()` with any target catalog having `(target_id, ra_ref, dec_ref)`.
- Adjust `CONE_RADIUS_LS_ARCSEC` / `CONE_RADIUS_GAIA_ARCSEC` for wider/tighter blend searches.
- Use `--force` only when you intentionally want to re-download cached remote catalogs/bricks.

Computes deterministic Phase 1 classification into 5 mutually exclusive buckets.
Strictly idempotent and resumable unless `--force` is specified.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import io
import json
from pathlib import Path
import sys
import time
from typing import Callable

from astropy.io import fits
import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from color4_debris_disk_vetting.src.debris_vetting_math import (
    ALL_BUCKETS,
    BUCKET_CLEAN,
    BUCKET_GALAXY_BLEND,
    CATWISE2020_PM_EPOCH_MJD,
    DAYS_PER_JULIAN_YEAR,
    GAIA_DR3_EPOCH_MJD,
    angular_separation_arcsec,
    classify_tw17_target,
    compute_w3_excess,
    delta_mg_from_ms,
    flux_upper_limit_vega,
    gaia_abs_mag_g,
    nanomaggy_to_ab_mag,
    nanomaggy_to_vega_mag,
    propagate_ra_dec,
    riello_c_star,
)

C4_DIR = Path(__file__).resolve().parents[1]
RAW_DIR = C4_DIR / "data" / "raw"
PROC_DIR = C4_DIR / "data" / "processed"
LS_CACHE_DIR = RAW_DIR / "ls_bricks_cache"
CW_CACHE_DIR = RAW_DIR / "catwise_cache"

VIZIER_URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
ESA_GAIA_TAP_URL = "https://gea.esac.esa.int/tap-server/tap/sync"
NERSC_BASE = "https://portal.nersc.gov/cfs/cosmo/data/legacysurvey"
SURVEY_BRICKS_URL = f"{NERSC_BASE}/dr9/survey-bricks.fits.gz"

# SDSS imaging mean epoch (~2004.5) and approximate LS imaging epoch (~2017.5)
SDSS_MEAN_MJD = 53188.0  # ~2004.5
LS_MEAN_MJD = 57936.0    # ~2017.5

CONE_RADIUS_LS_ARCSEC = 15.0
CONE_RADIUS_GAIA_ARCSEC = 10.0

TRACTOR_COLS = [
    "brickname", "objid", "brick_primary", "type", "ra", "dec", "ref_cat", "ref_id",
    "pmra", "pmdec", "shape_r", "sersic", "maskbits", "wisemask_w1", "wisemask_w2",
    "flux_g", "flux_ivar_g", "flux_r", "flux_ivar_r", "flux_z", "flux_ivar_z",
    "flux_w1", "flux_ivar_w1", "flux_w2", "flux_ivar_w2",
    "flux_w3", "flux_ivar_w3", "flux_w4", "flux_ivar_w4",
    "fracflux_w1", "fracflux_w2", "fracflux_w3", "fracflux_w4",
    "rchisq_w1", "rchisq_w2", "rchisq_w3", "rchisq_w4",
]

GAIA_COLS_SQL = """
source_id, ra, dec, l, b,
parallax, parallax_error, parallax_over_error,
pmra, pmra_error, pmdec, pmdec_error,
ruwe, astrometric_excess_noise, astrometric_excess_noise_sig,
ipd_frac_multi_peak, non_single_star,
phot_g_mean_mag, bp_rp, phot_bp_rp_excess_factor
""".strip()


def _retry(fn: Callable[[], object], label: str, max_tries: int = 5, base_delay: float = 2.0) -> object:
    """Execute fn() with exponential backoff retries on transient network or service errors."""
    last_err: Exception | None = None
    for attempt in range(1, max_tries + 1):
        try:
            return fn()
        except Exception as exc:
            last_err = exc
            if attempt == max_tries:
                break
            wait = min(base_delay * (2 ** (attempt - 1)), 30.0)
            print(f"  [retry {attempt}/{max_tries}] {label}: {type(exc).__name__}: {exc}; sleeping {wait:.1f}s")
            time.sleep(wait)
    raise RuntimeError(f"{label} failed after {max_tries} attempts: {last_err}") from last_err


def _parse_vizier_tsv(text: str) -> pd.DataFrame:
    """Parse a VizieR asu-tsv response (stripping `#` comments, unit row, and dash separator)."""
    lines = [l for l in text.splitlines() if l and not l.startswith("#")]
    if len(lines) < 3:
        return pd.DataFrame()
    header = lines[0].split("\t")
    # Skip units (line 1) and dashes (line 2)
    rows = [l.split("\t") for l in lines[3:]]
    # Pad short rows safely
    ncols = len(header)
    fixed_rows = [r + [""] * (ncols - len(r)) if len(r) < ncols else r[:ncols] for r in rows]
    return pd.DataFrame(fixed_rows, columns=header)


def _fetch_vizier_table(source: str, extra_params: dict[str, str] | None = None, timeout: int = 60) -> pd.DataFrame:
    """Download a full VizieR table as a DataFrame via Harvard VizieR with retries."""
    params = {"-source": source, "-out.max": "unlimited", "-out.all": "1"}
    if extra_params:
        params.update(extra_params)

    def _get() -> pd.DataFrame:
        """Perform a single HTTP GET request and parse the TSV payload."""
        r = requests.get(VIZIER_URL, params=params, timeout=timeout)
        r.raise_for_status()
        return _parse_vizier_tsv(r.text)

    df = _retry(_get, f"VizieR {source}", max_tries=5, base_delay=2.0)
    assert isinstance(df, pd.DataFrame)
    return df


def _run_gaia_adql(adql: str, label: str, timeout: int = 120) -> pd.DataFrame:
    """Execute a synchronous ADQL query against ESA Gaia TAP with retry protection."""
    def _post() -> pd.DataFrame:
        """Perform a single HTTP POST query to ESA Gaia TAP and validate non-XML CSV output."""
        r = requests.post(
            ESA_GAIA_TAP_URL,
            data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
            timeout=timeout,
        )
        r.raise_for_status()
        txt = r.text
        if txt.lstrip().startswith("<"):
            raise RuntimeError(f"ESA Gaia TAP error: {txt[:350]}")
        if not txt.strip():
            raise RuntimeError("Empty response from ESA Gaia TAP")
        return pd.read_csv(io.StringIO(txt), dtype={"source_id": "Int64"})

    df = _retry(_post, label, max_tries=5, base_delay=3.0)
    assert isinstance(df, pd.DataFrame)
    return df


def step1_fetch_tw17_and_tw14(force: bool = False) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Fetch and cache Theissen & West (2017, N=584) and (2014) catalogs, flagging <5\" overlaps."""
    tw17_path = RAW_DIR / "tw17_table4.csv"
    tw14_path = RAW_DIR / "tw14_catalog.csv"

    if tw14_path.exists() and not force:
        tw14 = pd.read_csv(tw14_path, dtype={"objID": str})
        print(f"[1/6] Using cached TW14 ({len(tw14)} rows): {tw14_path}")
    else:
        print("[1/6] Fetching Theissen & West (2014) J/ApJ/794/146/catalog from Harvard VizieR...")
        tw14 = _fetch_vizier_table("J/ApJ/794/146/catalog")
        tw14["objID"] = tw14["objID"].astype(str).str.strip()
        for c in ("RAJ2000", "DEJ2000"):
            tw14[c] = pd.to_numeric(tw14[c], errors="coerce")
        tw14.to_csv(tw14_path, index=False)
        print(f"  Saved TW14 ({len(tw14)} rows) -> {tw14_path}")

    if tw17_path.exists() and not force:
        tw17 = pd.read_csv(tw17_path, dtype={"objID": str, "fWcc": str, "QW": str})
        assert len(tw17) == 584, f"Expected 584 TW17 rows, got {len(tw17)}"
        print(f"[1/6] Using cached TW17 ({len(tw17)} rows): {tw17_path}")
    else:
        print("[1/6] Fetching Theissen & West (2017) J/AJ/153/165/table4 from Harvard VizieR...")
        tw17 = _fetch_vizier_table("J/AJ/153/165/table4")
        assert len(tw17) == 584, f"Expected 584 rows in J/AJ/153/165/table4, got {len(tw17)}"
        tw17["objID"] = tw17["objID"].astype(str).str.strip()
        tw17["fWcc"] = tw17["fWcc"].astype(str).str.strip().str.zfill(4)
        tw17["QW"] = tw17["QW"].astype(str).str.strip()
        tw17["SimbadName"] = tw17["SimbadName"].astype(str).str.strip()

        num_cols = [
            "recno", "RAJ2000", "DEJ2000", "rmag", "gmag", "imag", "zmag",
            "Jmag", "Hmag", "Kmag",
            "W1mag", "e_W1mag", "W1SNR", "W1chi",
            "W2mag", "e_W2mag", "W2SNR", "W2chi",
            "W3mag", "e_W3mag", "W3SNR", "W3chi",
            "W4mag", "e_W4mag", "W4SNR", "W4chi",
            "pmRA", "pmDE", "e_pmRA", "e_pmDE",
            "Qual", "Dist", "Z", "sigP", "Temp", "logg",
            "chi12", "chi22", "Lir", "Rd", "Md", "Td",
        ]
        for c in num_cols:
            if c in tw17.columns:
                tw17[c] = pd.to_numeric(tw17[c], errors="coerce")
        tw17["recno"] = tw17["recno"].astype(int)

        # Mark TW14 overlap (sep < 5.0")
        ra14 = tw14["RAJ2000"].to_numpy(dtype=np.float64)
        de14 = tw14["DEJ2000"].to_numpy(dtype=np.float64)
        in_tw14 = []
        for _, r in tw17.iterrows():
            seps = angular_separation_arcsec(float(r["RAJ2000"]), float(r["DEJ2000"]), ra14, de14)
            in_tw14.append(bool(np.nanmin(seps) < 5.0))
        tw17["in_tw14"] = in_tw14

        tw17.to_csv(tw17_path, index=False)
        print(f"  Saved TW17 ({len(tw17)} rows, in_tw14={int(tw17['in_tw14'].sum())}) -> {tw17_path}")

    return tw17, tw14


def step2_fetch_positive_controls(force: bool = False) -> pd.DataFrame:
    """Fetch 15 faint (W1 >= 11.5) M2-M6 Upper Sco disk hosts (Luhman & Mamajek 2012) as positive controls."""
    out_path = RAW_DIR / "positive_controls_usco.csv"
    if out_path.exists() and not force:
        df = pd.read_csv(out_path, dtype={"fWcc": str})
        print(f"[2/6] Using cached Upper Sco positive controls ({len(df)} rows): {out_path}")
        return df

    print("[2/6] Fetching Upper Sco faint M-dwarf disk controls (J/ApJ/758/31/table1)...")
    usco = _fetch_vizier_table("J/ApJ/758/31/table1", extra_params={"-out.add": "_RAJ,_DEJ"})
    for c in ("_RAJ2000", "_DEJ2000", "W1mag", "e_W1mag", "W2mag", "W3mag", "e_W3mag", "W4mag"):
        if c in usco.columns:
            usco[c] = pd.to_numeric(usco[c], errors="coerce")
    usco["SpT_clean"] = usco["SpT"].astype(str).str.strip()
    usco["DType_clean"] = usco["DType"].astype(str).str.strip()
    usco["Name_clean"] = usco["Name"].astype(str).str.strip()

    m_mask = usco["SpT_clean"].str.match(r"^M[2-6](\.|\b)")
    w13 = usco["W1mag"] - usco["W3mag"]
    valid_disk = usco["DType_clean"].isin(["full", "evolved", "transitional", "debris/ev trans"])
    cand = usco[
        m_mask
        & (usco["W1mag"] >= 11.5)
        & w13.notna()
        & (w13 >= 1.5)
        & valid_disk
        & usco["_RAJ2000"].notna()
        & usco["_DEJ2000"].notna()
    ].copy()
    cand["w1_m_w3"] = cand["W1mag"] - cand["W3mag"]
    # Prefer evolved/transitional/debris first, then strong full disks, cap at 15
    priority = {"evolved": 0, "transitional": 1, "debris/ev trans": 2, "full": 3}
    cand["_prio"] = cand["DType_clean"].map(priority).fillna(9)
    cand = cand.sort_values(["_prio", "w1_m_w3"], ascending=[True, False]).head(15).reset_index(drop=True)

    ctrl = pd.DataFrame({
        "target_id": [f"USCO_{i+1:02d}" for i in range(len(cand))],
        "name": cand["Name_clean"],
        "is_control": True,
        "spt": cand["SpT_clean"],
        "dtype": cand["DType_clean"],
        "ra_ref": cand["_RAJ2000"].astype(float),
        "dec_ref": cand["_DEJ2000"].astype(float),
        "tw_W1mag": cand["W1mag"].astype(float),
        "tw_W2mag": cand["W2mag"].astype(float),
        "tw_W3mag": cand["W3mag"].astype(float),
        "tw_W3SNR": np.nan,
        "fWcc": "0000",
    })
    ctrl.to_csv(out_path, index=False)
    print(f"  Saved {len(ctrl)} Upper Sco faint M-dwarf disk controls -> {out_path}")
    return ctrl


def _build_master_targets(tw17: pd.DataFrame, ctrl: pd.DataFrame) -> pd.DataFrame:
    """Combine TW17 candidates and Upper Sco positive controls into one uniform target table."""
    t1 = pd.DataFrame({
        "target_id": [f"TW17_{int(r):03d}" for r in tw17["recno"]],
        "recno": tw17["recno"].astype(int),
        "name": tw17["SimbadName"].astype(str),
        "is_control": False,
        "ra_ref": tw17["RAJ2000"].astype(float),
        "dec_ref": tw17["DEJ2000"].astype(float),
        "tw_W1mag": tw17["W1mag"].astype(float),
        "tw_W2mag": tw17["W2mag"].astype(float),
        "tw_W3mag": tw17["W3mag"].astype(float),
        "tw_W3SNR": tw17["W3SNR"].astype(float),
        "fWcc": tw17["fWcc"].astype(str),
    })
    t2 = ctrl[["target_id", "name", "is_control", "ra_ref", "dec_ref", "tw_W1mag", "tw_W2mag", "tw_W3mag", "tw_W3SNR", "fWcc"]].copy()
    t2["recno"] = -1
    return pd.concat([t1, t2], ignore_index=True)


def step3_fetch_gaia(targets: pd.DataFrame, force: bool = False) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Query ESA Gaia DR3 10\" cones, close neighbors, and QSO/galaxy candidate flags for all targets."""
    m_path = RAW_DIR / "gaia_dr3_matches.csv"
    nb_path = RAW_DIR / "gaia_neighbors_10arcsec.csv"
    eg_path = RAW_DIR / "gaia_extragalactic_flags.csv"

    if m_path.exists() and nb_path.exists() and eg_path.exists() and not force:
        gm = pd.read_csv(m_path, dtype={"source_id": "Int64"})
        gnb = pd.read_csv(nb_path, dtype={"source_id": "Int64"})
        geg = pd.read_csv(eg_path, dtype={"source_id": "Int64"})
        print(f"[3/6] Using cached Gaia DR3 ({len(gm)} matches, {len(gnb)} cone rows, {len(geg)} extragal flags)")
        return gm, gnb, geg

    print(f"[3/6] Querying ESA Gaia DR3 TAP (10\" cones) for {len(targets)} targets...")
    rad_deg = CONE_RADIUS_GAIA_ARCSEC / 3600.0
    batch_size = 35
    all_cone_frames: list[pd.DataFrame] = []

    for start in range(0, len(targets), batch_size):
        chunk = targets.iloc[start : start + batch_size]
        conds = " OR ".join(
            f"1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {float(r.ra_ref):.6f}, {float(r.dec_ref):.6f}, {rad_deg:.6f}))"
            for r in chunk.itertuples(index=False)
        )
        adql = f"SELECT {GAIA_COLS_SQL} FROM gaiadr3.gaia_source WHERE {conds}"
        dfb = _run_gaia_adql(adql, f"Gaia DR3 cone batch {start // batch_size + 1}")
        if not dfb.empty:
            all_cone_frames.append(dfb)
        if ((start // batch_size) + 1) % 5 == 0 or (start + batch_size) >= len(targets):
            print(f"  Gaia DR3 progress: {min(start + batch_size, len(targets))}/{len(targets)}")

    cones = pd.concat(all_cone_frames, ignore_index=True) if all_cone_frames else pd.DataFrame()
    if not cones.empty:
        cones["source_id"] = cones["source_id"].astype("Int64")
        cones = cones.drop_duplicates(subset=["source_id"]).reset_index(drop=True)

    # Match each target to its best Gaia primary (min of J2016 sep and PM-propagated J2004.5 sep <= 3.5")
    g_ra = cones["ra"].to_numpy(dtype=np.float64)
    g_dec = cones["dec"].to_numpy(dtype=np.float64)
    g_pmra = pd.to_numeric(cones["pmra"], errors="coerce").fillna(0.0).to_numpy(dtype=np.float64)
    g_pmdec = pd.to_numeric(cones["pmdec"], errors="coerce").fillna(0.0).to_numpy(dtype=np.float64)
    g_ra_2004, g_dec_2004 = propagate_ra_dec(g_ra, g_dec, g_pmra, g_pmdec, GAIA_DR3_EPOCH_MJD, SDSS_MEAN_MJD)

    match_rows: list[dict] = []
    nb_rows: list[pd.DataFrame] = []

    for r in targets.itertuples(index=False):
        ra0, dec0 = float(r.ra_ref), float(r.dec_ref)
        sep_2016 = angular_separation_arcsec(ra0, dec0, g_ra, g_dec)
        sep_2004 = angular_separation_arcsec(ra0, dec0, g_ra_2004, g_dec_2004)
        sep_best = np.minimum(sep_2016, sep_2004)
        in_cone = sep_best <= CONE_RADIUS_GAIA_ARCSEC
        sub = cones.loc[in_cone].copy()
        if not sub.empty:
            sub["target_id"] = r.target_id
            sub["sep_2016_arcsec"] = sep_2016[in_cone]
            sub["sep_2004_arcsec"] = sep_2004[in_cone]
            sub["sep_best_arcsec"] = sep_best[in_cone]
            nb_rows.append(sub)

        cand = sub[sub["sep_best_arcsec"] <= 3.5].sort_values("sep_best_arcsec")
        if cand.empty:
            match_rows.append({
                "target_id": r.target_id,
                "has_gaia": False,
                "source_id": pd.NA,
                "n_gaia_nb_2p5": 0,
                "n_gaia_nb_6p5": 0,
            })
            continue

        prim = cand.iloc[0]
        prim_sid = int(prim["source_id"])
        prim_ra = float(prim["ra"])
        prim_dec = float(prim["dec"])
        others = sub[sub["source_id"].astype("int64") != prim_sid].copy()
        if not others.empty:
            others["sep_from_prim"] = angular_separation_arcsec(prim_ra, prim_dec, others["ra"], others["dec"])
            n_nb_2p5 = int((others["sep_from_prim"] <= 2.5).sum())
            n_nb_6p5 = int((others["sep_from_prim"] <= 6.5).sum())
        else:
            n_nb_2p5 = 0
            n_nb_6p5 = 0

        d = prim.to_dict()
        d["target_id"] = r.target_id
        d["has_gaia"] = True
        d["n_gaia_nb_2p5"] = n_nb_2p5
        d["n_gaia_nb_6p5"] = n_nb_6p5
        d["gaia_sep_arcsec"] = float(prim["sep_best_arcsec"])
        # Rename columns cleanly to avoid collisions
        row_out = {
            "target_id": r.target_id,
            "has_gaia": True,
            "source_id": prim_sid,
            "gaia_ra": float(prim["ra"]),
            "gaia_dec": float(prim["dec"]),
            "gaia_l": float(prim["l"]),
            "gaia_b": float(prim["b"]),
            "gaia_sep_arcsec": float(prim["sep_best_arcsec"]),
            "parallax": prim["parallax"],
            "parallax_error": prim["parallax_error"],
            "parallax_over_error": prim["parallax_over_error"],
            "pmra_g": prim["pmra"],
            "pmra_g_err": prim["pmra_error"],
            "pmdec_g": prim["pmdec"],
            "pmdec_g_err": prim["pmdec_error"],
            "ruwe": prim["ruwe"],
            "astrometric_excess_noise": prim["astrometric_excess_noise"],
            "astrometric_excess_noise_sig": prim["astrometric_excess_noise_sig"],
            "ipd_frac_multi_peak": prim["ipd_frac_multi_peak"],
            "non_single_star": prim["non_single_star"],
            "phot_g_mean_mag": prim["phot_g_mean_mag"],
            "bp_rp": prim["bp_rp"],
            "phot_bp_rp_excess_factor": prim["phot_bp_rp_excess_factor"],
            "n_gaia_nb_2p5": n_nb_2p5,
            "n_gaia_nb_6p5": n_nb_6p5,
        }
        match_rows.append(row_out)

    gm = pd.DataFrame(match_rows)
    gm["source_id"] = gm["source_id"].astype("Int64")
    gnb = pd.concat(nb_rows, ignore_index=True) if nb_rows else pd.DataFrame()
    if not gnb.empty:
        gnb["source_id"] = gnb["source_id"].astype("Int64")

    # Query gaiadr3.qso_candidates and gaiadr3.galaxy_candidates
    matched_sids = sorted({int(x) for x in gm.loc[gm["has_gaia"], "source_id"].dropna().tolist()})
    qso_ids: set[int] = set()
    gal_ids: set[int] = set()
    for i in range(0, len(matched_sids), 300):
        ch = matched_sids[i : i + 300]
        id_csv = ",".join(str(x) for x in ch)
        df_q = _run_gaia_adql(f"SELECT source_id FROM gaiadr3.qso_candidates WHERE source_id IN ({id_csv})", f"Gaia QSO chunk {i // 300 + 1}")
        if not df_q.empty:
            qso_ids.update(int(x) for x in df_q["source_id"].dropna().tolist())
        df_g = _run_gaia_adql(f"SELECT source_id FROM gaiadr3.galaxy_candidates WHERE source_id IN ({id_csv})", f"Gaia Galaxy chunk {i // 300 + 1}")
        if not df_g.empty:
            gal_ids.update(int(x) for x in df_g["source_id"].dropna().tolist())

    geg = pd.DataFrame({
        "source_id": pd.Series(matched_sids, dtype="Int64"),
        "in_qso_candidates": [s in qso_ids for s in matched_sids],
        "in_galaxy_candidates": [s in gal_ids for s in matched_sids],
    })

    gm.to_csv(m_path, index=False)
    gnb.to_csv(nb_path, index=False)
    geg.to_csv(eg_path, index=False)
    print(
        f"  Saved Gaia DR3: {int(gm['has_gaia'].sum())}/{len(gm)} matched, "
        f"{len(qso_ids)} QSO flags, {len(gal_ids)} galaxy flags."
    )
    return gm, gnb, geg


def _download_survey_bricks() -> pd.DataFrame:
    """Download/load the DESI Legacy Survey `survey-bricks.fits.gz` sky-tile index from NERSC."""
    bpath = RAW_DIR / "survey-bricks.fits.gz"
    if not bpath.exists():
        print(f"  Downloading {SURVEY_BRICKS_URL} ...")

        def _dl() -> bytes:
            """Download the survey-bricks index bytes from NERSC."""
            r = requests.get(SURVEY_BRICKS_URL, timeout=90)
            r.raise_for_status()
            return r.content

        data = _retry(_dl, "survey-bricks.fits.gz", max_tries=4, base_delay=3.0)
        assert isinstance(data, (bytes, bytearray))
        bpath.write_bytes(data)
        print(f"  Saved survey-bricks.fits.gz ({len(data)/1e6:.2f} MB)")

    with fits.open(bpath) as hdul:
        d = hdul[1].data
        df = pd.DataFrame({
            "brickname": [str(x).strip() for x in d["brickname"]],
            "ra": np.asarray(d["ra"], dtype=np.float64),
            "dec": np.asarray(d["dec"], dtype=np.float64),
            "ra1": np.asarray(d["ra1"], dtype=np.float64),
            "ra2": np.asarray(d["ra2"], dtype=np.float64),
            "dec1": np.asarray(d["dec1"], dtype=np.float64),
            "dec2": np.asarray(d["dec2"], dtype=np.float64),
        })
    return df


def _find_bricks_for_targets(targets_xy: pd.DataFrame, bricks: pd.DataFrame, margin_arcsec: float = 15.0) -> dict[str, list[tuple[str, float, float]]]:
    """Return mapping brickname -> list of (target_id, ra, dec) within margin of brick."""
    margin_dec = margin_arcsec / 3600.0
    b_ra1 = bricks["ra1"].to_numpy()
    b_ra2 = bricks["ra2"].to_numpy()
    b_dec1 = bricks["dec1"].to_numpy()
    b_dec2 = bricks["dec2"].to_numpy()
    b_names = bricks["brickname"].to_numpy()

    brick_map: dict[str, list[tuple[str, float, float]]] = {}
    for r in targets_xy.itertuples(index=False):
        ra0, dec0 = float(r.ra_q), float(r.dec_q)
        cosd = max(0.1, float(np.cos(np.radians(dec0))))
        margin_ra = margin_dec / cosd
        in_dec = (dec0 >= b_dec1 - margin_dec) & (dec0 <= b_dec2 + margin_dec)
        # Handle RA wrap near 0/360 cleanly
        d1 = ((ra0 - b_ra1 + 180.0) % 360.0) - 180.0
        d2 = ((b_ra2 - ra0 + 180.0) % 360.0) - 180.0
        in_ra = (d1 >= -margin_ra) & (d2 >= -margin_ra)
        # Guard wrap-around bricks (where ra1 > ra2)
        wrap = b_ra1 > b_ra2
        if np.any(wrap):
            in_ra_wrap = (ra0 >= b_ra1 - margin_ra) | (ra0 <= b_ra2 + margin_ra)
            in_ra = np.where(wrap, in_ra_wrap, in_ra)
        hits = b_names[in_dec & in_ra]
        for bn in hits:
            bn_s = str(bn)
            brick_map.setdefault(bn_s, []).append((r.target_id, ra0, dec0))
    return brick_map


def _fetch_one_brick_extract(
    brickname: str,
    target_list: list[tuple[str, float, float]],
    cache_path: Path,
) -> tuple[str, str, int]:
    """Download one Tractor FITS brick into memory, extract rows within 15\" of targets, cache CSV."""
    ra3 = brickname[:3]
    mean_dec = float(np.mean([t[2] for t in target_list]))
    if mean_dec < 32.375:
        candidates = [
            ("dr10_south", f"{NERSC_BASE}/dr10/south/tractor/{ra3}/tractor-{brickname}.fits"),
            ("dr9_south", f"{NERSC_BASE}/dr9/south/tractor/{ra3}/tractor-{brickname}.fits"),
            ("dr9_north", f"{NERSC_BASE}/dr9/north/tractor/{ra3}/tractor-{brickname}.fits"),
        ]
    else:
        candidates = [
            ("dr9_north", f"{NERSC_BASE}/dr9/north/tractor/{ra3}/tractor-{brickname}.fits"),
            ("dr10_south", f"{NERSC_BASE}/dr10/south/tractor/{ra3}/tractor-{brickname}.fits"),
            ("dr9_south", f"{NERSC_BASE}/dr9/south/tractor/{ra3}/tractor-{brickname}.fits"),
        ]

    session = requests.Session()
    last_err: Exception | None = None
    for survey, url in candidates:
        for attempt in range(1, 4):
            try:
                r = session.get(url, timeout=60)
                if r.status_code == 404:
                    break  # Try next release
                if r.status_code in (500, 502, 503, 504):
                    raise RuntimeError(f"HTTP {r.status_code}")
                r.raise_for_status()
                with fits.open(io.BytesIO(r.content)) as hdul:
                    dat = hdul[1].data
                    ras = np.asarray(dat["ra"], dtype=np.float64)
                    decs = np.asarray(dat["dec"], dtype=np.float64)
                    col_names_lower = {c.lower(): c for c in hdul[1].columns.names}
                    parts = []
                    for tid, ra0, dec0 in target_list:
                        seps = angular_separation_arcsec(ra0, dec0, ras, decs)
                        m = seps <= CONE_RADIUS_LS_ARCSEC
                        if np.any(m):
                            idx = np.nonzero(m)[0]
                            rec: dict[str, object] = {
                                "target_id": [tid] * len(idx),
                                "ls_survey": [survey] * len(idx),
                                "cone_sep_arcsec": seps[idx],
                            }
                            for cname in TRACTOR_COLS:
                                real_c = col_names_lower.get(cname)
                                if real_c is None:
                                    rec[cname] = [np.nan] * len(idx)
                                else:
                                    arr = dat[real_c][idx]
                                    if arr.dtype.kind in ("S", "U"):
                                        rec[cname] = [
                                            x.decode("utf-8", errors="replace").strip()
                                            if isinstance(x, (bytes, bytearray))
                                            else str(x).strip()
                                            for x in arr
                                        ]
                                    else:
                                        # Cast big-endian FITS arrays to native dtype cleanly
                                        rec[cname] = np.asarray(arr).astype(arr.dtype.newbyteorder("="), copy=False)
                            parts.append(pd.DataFrame(rec))
                    out_df = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame(
                        columns=["target_id", "ls_survey", "cone_sep_arcsec"] + TRACTOR_COLS
                    )
                    tmp = cache_path.with_suffix(".tmp")
                    out_df.to_csv(tmp, index=False)
                    tmp.replace(cache_path)
                    return brickname, survey, len(out_df)
            except Exception as exc:
                last_err = exc
                if attempt < 3:
                    time.sleep(2.0 * attempt)
                else:
                    # Only raise on non-404 errors after trying all attempts on this release
                    raise RuntimeError(f"Brick {brickname} ({survey}) failed: {exc}") from exc

    # All 3 releases returned HTTP 404 -> save empty sentinel so reruns skip cleanly
    sentinel = pd.DataFrame(columns=["target_id", "ls_survey", "cone_sep_arcsec"] + TRACTOR_COLS)
    sentinel.loc[0, "ls_survey"] = "NONE"
    sentinel.loc[0, "brickname"] = brickname
    tmp = cache_path.with_suffix(".tmp")
    sentinel.to_csv(tmp, index=False)
    tmp.replace(cache_path)
    return brickname, "NONE", 0


def step4_fetch_ls_tractor(
    targets: pd.DataFrame,
    gm: pd.DataFrame,
    max_workers: int = 6,
    force: bool = False,
) -> pd.DataFrame:
    """Map targets to Legacy Survey bricks, fetch Tractor forced photometry from NERSC, and cache cones."""
    LS_CACHE_DIR.mkdir(parents=True, exist_ok=True)
    cones_path = RAW_DIR / "ls_tractor_cones.csv"

    # Build query coordinates (prefer Gaia J2016 position when available)
    t_xy = targets[["target_id", "ra_ref", "dec_ref"]].merge(
        gm[["target_id", "has_gaia", "gaia_ra", "gaia_dec"]], on="target_id", how="left"
    )
    t_xy["ra_q"] = np.where(t_xy["has_gaia"].fillna(False), t_xy["gaia_ra"], t_xy["ra_ref"])
    t_xy["dec_q"] = np.where(t_xy["has_gaia"].fillna(False), t_xy["gaia_dec"], t_xy["dec_ref"])

    if cones_path.exists() and not force:
        cones_df = pd.read_csv(cones_path, dtype={"ref_id": str, "brickname": str, "type": str})
        print(f"[4/6] Using cached LS Tractor cones ({len(cones_df)} rows): {cones_path}")
        return cones_df

    print("[4/6] Mapping targets to DESI Legacy Survey bricks (DR10-South / DR9-North)...")
    bricks = _download_survey_bricks()
    brick_map = _find_bricks_for_targets(t_xy, bricks, margin_arcsec=CONE_RADIUS_LS_ARCSEC)
    unique_bricks = sorted(brick_map.keys())
    todo = [bn for bn in unique_bricks if force or not (LS_CACHE_DIR / f"{bn}.csv").exists()]
    print(f"  Unique bricks: {len(unique_bricks)} (cached={len(unique_bricks)-len(todo)}, to fetch={len(todo)}, workers={max_workers})")

    if todo:
        t0 = time.time()
        done = 0
        n_404 = 0
        errors: list[str] = []
        with ThreadPoolExecutor(max_workers=max_workers) as pool:
            futs = [
                pool.submit(_fetch_one_brick_extract, bn, brick_map[bn], LS_CACHE_DIR / f"{bn}.csv")
                for bn in todo
            ]
            for fut in as_completed(futs):
                try:
                    bn, survey, nrows = fut.result()
                    done += 1
                    if survey == "NONE":
                        n_404 += 1
                    if done % 50 == 0 or done == len(todo):
                        elapsed = time.time() - t0
                        print(f"  LS Tractor progress: {done}/{len(todo)} bricks ({elapsed:.1f}s, 404s={n_404}, last={bn}:{survey}:{nrows})")
                except Exception as exc:
                    errors.append(str(exc))

        if errors:
            print(f"  WARNING: {len(errors)} brick errors; first 3: {errors[:3]}")
            if len(errors) > max(5, int(0.05 * len(todo))):
                raise RuntimeError(f"Too many LS Tractor brick download errors ({len(errors)}/{len(todo)})")

    frames = []
    for bn in unique_bricks:
        p = LS_CACHE_DIR / f"{bn}.csv"
        if p.exists():
            df_b = pd.read_csv(p, dtype={"ref_id": str, "brickname": str, "type": str})
            df_b = df_b[df_b["ls_survey"] != "NONE"]
            if not df_b.empty:
                frames.append(df_b)
    cones_df = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(
        columns=["target_id", "ls_survey", "cone_sep_arcsec"] + TRACTOR_COLS
    )
    cones_df.to_csv(cones_path, index=False)
    print(f"  Saved {len(cones_df)} LS Tractor cone rows -> {cones_path}")
    return cones_df


def _fetch_catwise_chunk(chunk_idx: int, chunk: pd.DataFrame, cache_path: Path) -> tuple[int, int]:
    """Query CatWISE2020 (II/365/catwise) for one 25-star chunk and convert PMs from arcsec/yr to mas/yr."""
    session = requests.Session()
    rows_out: list[dict] = []
    for r in chunk.itertuples(index=False):
        ra0, dec0 = float(r.ra_q), float(r.dec_q)
        params = {
            "-source": "II/365/catwise",
            "-c": f"{ra0:.6f} {dec0:.6f}",
            "-c.rs": "4.0",
            "-out.max": "5",
            "-out": "Name,RA_ICRS,DE_ICRS,RAPMdeg,DEPMdeg,pmRA,e_pmRA,pmDE,e_pmDE,W1mpro,e_W1mpro,W2mpro,e_W2mpro,abf,ccf",
        }
        last_err: Exception | None = None
        df_c = pd.DataFrame()
        for attempt in range(1, 5):
            try:
                resp = session.get(VIZIER_URL, params=params, timeout=25)
                resp.raise_for_status()
                df_c = _parse_vizier_tsv(resp.text)
                break
            except Exception as exc:
                last_err = exc
                if attempt < 4:
                    time.sleep(1.5 * attempt)
                else:
                    raise RuntimeError(f"CatWISE query failed for {r.target_id}: {last_err}") from last_err

        if df_c.empty:
            rows_out.append({"target_id": r.target_id, "has_cw": False})
            continue

        for c in ("RA_ICRS", "DE_ICRS", "RAPMdeg", "DEPMdeg", "pmRA", "e_pmRA", "pmDE", "e_pmDE", "W1mpro", "e_W1mpro", "W2mpro", "e_W2mpro"):
            if c in df_c.columns:
                df_c[c] = pd.to_numeric(df_c[c], errors="coerce")

        # Prefer RAPMdeg/DEPMdeg if present, else RA_ICRS/DE_ICRS
        cw_ra = df_c["RAPMdeg"].fillna(df_c["RA_ICRS"]).to_numpy(dtype=np.float64)
        cw_dec = df_c["DEPMdeg"].fillna(df_c["DE_ICRS"]).to_numpy(dtype=np.float64)
        seps = angular_separation_arcsec(ra0, dec0, cw_ra, cw_dec)
        best_i = int(np.nanargmin(seps))
        best_sep = float(seps[best_i])
        if best_sep > 3.0:
            rows_out.append({"target_id": r.target_id, "has_cw": False, "cw_sep_arcsec": best_sep})
            continue
        br = df_c.iloc[best_i]
        # VizieR II/365/catwise reports pmRA, pmDE in arcsec/yr -> convert to mas/yr!
        pmra_mas = float(br["pmRA"]) * 1000.0 if pd.notna(br["pmRA"]) else np.nan
        e_pmra_mas = float(br["e_pmRA"]) * 1000.0 if pd.notna(br["e_pmRA"]) else np.nan
        pmdec_mas = float(br["pmDE"]) * 1000.0 if pd.notna(br["pmDE"]) else np.nan
        e_pmdec_mas = float(br["e_pmDE"]) * 1000.0 if pd.notna(br["e_pmDE"]) else np.nan
        rows_out.append({
            "target_id": r.target_id,
            "has_cw": True,
            "cw_name": str(br.get("Name", "")).strip(),
            "cw_sep_arcsec": best_sep,
            "cw_pmra": pmra_mas,
            "cw_pmra_err": e_pmra_mas,
            "cw_pmdec": pmdec_mas,
            "cw_pmdec_err": e_pmdec_mas,
            "cw_w1mpro": br.get("W1mpro", np.nan),
            "cw_w2mpro": br.get("W2mpro", np.nan),
            "cw_ab_flags": str(br.get("abf", "")).strip(),
            "cw_cc_flags": str(br.get("ccf", "")).strip(),
        })

    out_df = pd.DataFrame(rows_out)
    tmp = cache_path.with_suffix(".tmp")
    out_df.to_csv(tmp, index=False)
    tmp.replace(cache_path)
    return chunk_idx, int(out_df["has_cw"].sum())


def step5_fetch_catwise(targets: pd.DataFrame, gm: pd.DataFrame, force: bool = False) -> pd.DataFrame:
    """Fetch and cache CatWISE2020 proper motions for all targets in parallel 25-star chunks."""
    CW_CACHE_DIR.mkdir(parents=True, exist_ok=True)
    out_path = RAW_DIR / "catwise2020_matches.csv"
    if out_path.exists() and not force:
        df = pd.read_csv(out_path)
        print(f"[5/6] Using cached CatWISE2020 ({len(df)} rows, matched={int(df['has_cw'].sum())}): {out_path}")
        return df

    print("[5/6] Querying CatWISE2020 proper motions via Harvard VizieR (II/365/catwise)...")
    t_xy = targets[["target_id", "ra_ref", "dec_ref"]].merge(
        gm[["target_id", "has_gaia", "gaia_ra", "gaia_dec"]], on="target_id", how="left"
    )
    t_xy["ra_q"] = np.where(t_xy["has_gaia"].fillna(False), t_xy["gaia_ra"], t_xy["ra_ref"])
    t_xy["dec_q"] = np.where(t_xy["has_gaia"].fillna(False), t_xy["gaia_dec"], t_xy["dec_ref"])

    chunk_size = 25
    chunks = [t_xy.iloc[i : i + chunk_size] for i in range(0, len(t_xy), chunk_size)]
    todo = [(i, ch, CW_CACHE_DIR / f"chunk_{i:03d}.csv") for i, ch in enumerate(chunks) if force or not (CW_CACHE_DIR / f"chunk_{i:03d}.csv").exists()]
    print(f"  CatWISE chunks: {len(chunks)} (cached={len(chunks)-len(todo)}, to fetch={len(todo)})")

    if todo:
        t0 = time.time()
        done = 0
        with ThreadPoolExecutor(max_workers=4) as pool:
            futs = [pool.submit(_fetch_catwise_chunk, i, ch, p) for i, ch, p in todo]
            for fut in as_completed(futs):
                idx, n_m = fut.result()
                done += 1
                if done % 6 == 0 or done == len(todo):
                    print(f"  CatWISE progress: {done}/{len(todo)} chunks ({time.time()-t0:.1f}s, last={idx:03d}:{n_m})")

    parts = [pd.read_csv(CW_CACHE_DIR / f"chunk_{i:03d}.csv") for i in range(len(chunks))]
    cw_df = pd.concat(parts, ignore_index=True)
    cw_df.to_csv(out_path, index=False)
    print(f"  Saved CatWISE2020 ({len(cw_df)} rows, matched={int(cw_df['has_cw'].sum())}) -> {out_path}")
    return cw_df


def _summarize_ls_for_target(
    tid: str,
    ra_q: float,
    dec_q: float,
    gaia_sid: int | None,
    bp_rp: float,
    sub: pd.DataFrame,
) -> dict[str, object]:
    """Select the primary Tractor source, deduplicate neighbors within 6.5\", and compute Vega W1-W4/excess."""
    if sub.empty:
        return {"target_id": tid, "has_ls": False, "ls_survey": "NONE"}

    sub = sub[sub["brick_primary"] == 1].copy()
    if sub.empty:
        return {"target_id": tid, "has_ls": False, "ls_survey": "NONE"}

    # Prefer dr10_south over dr9_south/dr9_north if duplicate brick overlap exists, and match exact ref_id
    sub["sep_q"] = angular_separation_arcsec(ra_q, dec_q, sub["ra"], sub["dec"])
    sub = sub.sort_values("sep_q")

    # Match target
    ref_match = pd.DataFrame()
    if gaia_sid is not None:
        ref_ids = pd.to_numeric(sub["ref_id"], errors="coerce")
        ref_match = sub[(ref_ids == gaia_sid) & (sub["sep_q"] <= 2.5)]
    if not ref_match.empty:
        tgt = ref_match.iloc[0]
        match_mode = "gaia_ref_id"
    else:
        near = sub[sub["sep_q"] <= 2.5]
        if near.empty:
            return {"target_id": tid, "has_ls": False, "ls_survey": str(sub.iloc[0]["ls_survey"])}
        tgt = near.iloc[0]
        match_mode = "nearest_2p5"

    tgt_ra, tgt_dec = float(tgt["ra"]), float(tgt["dec"])
    tgt_brick = str(tgt["brickname"])
    tgt_objid = int(tgt["objid"])

    # Exclude target itself AND cross-brick duplicates of the exact same object (< 0.25")
    sep_from_tgt = angular_separation_arcsec(tgt_ra, tgt_dec, sub["ra"], sub["dec"])
    is_same = ((sub["brickname"].astype(str) == tgt_brick) & (sub["objid"].astype(int) == tgt_objid)) | (sep_from_tgt < 0.25)
    others = sub[~is_same].copy()
    others["sep_tgt"] = sep_from_tgt[~is_same]
    # Deduplicate overlapping bricks among neighbors (within 0.3")
    others = others.sort_values("sep_tgt")
    if not others.empty:
        keep_idx = []
        kept_ra: list[float] = []
        kept_dec: list[float] = []
        for idx, nr in others.iterrows():
            r_n, d_n = float(nr["ra"]), float(nr["dec"])
            if kept_ra and float(np.min(angular_separation_arcsec(r_n, d_n, kept_ra, kept_dec))) < 0.3:
                continue
            keep_idx.append(idx)
            kept_ra.append(r_n)
            kept_dec.append(d_n)
        others = others.loc[keep_idx]

    nb65 = others[others["sep_tgt"] <= 6.5].copy()
    n_ls_nb_6p5 = len(nb65)
    if n_ls_nb_6p5 > 0:
        nb_types = nb65["type"].astype(str).str.strip().str.upper()
        n_ls_ext_nb_6p5 = int((~nb_types.isin(["PSF", "DUP"])).sum())
        nearest_nb_sep = float(nb65.iloc[0]["sep_tgt"])
        nearest_nb_type = str(nb65.iloc[0]["type"]).strip().upper()
        nb_fw3 = pd.to_numeric(nb65["flux_w3"], errors="coerce").to_numpy(dtype=np.float64)
        nb_iv3 = pd.to_numeric(nb65["flux_ivar_w3"], errors="coerce").to_numpy(dtype=np.float64)
        nb_snr3 = np.where((np.isfinite(nb_fw3)) & (np.isfinite(nb_iv3)) & (nb_iv3 > 0), nb_fw3 * np.sqrt(np.maximum(nb_iv3, 0.0)), np.nan)
        nb_max_w3_snr = float(np.nanmax(nb_snr3)) if np.any(np.isfinite(nb_snr3)) else np.nan
        pos_fw3 = nb_fw3[np.isfinite(nb_fw3) & (nb_fw3 > 0.0)]
        nb_w3_flux_sum = float(np.sum(pos_fw3)) if len(pos_fw3) > 0 else 0.0
    else:
        n_ls_ext_nb_6p5 = 0
        nearest_nb_sep = np.nan
        nearest_nb_type = ""
        nb_max_w3_snr = np.nan
        nb_w3_flux_sum = 0.0

    # Target photometry
    fg, ivg = float(tgt["flux_g"]), float(tgt["flux_ivar_g"])
    fr, ivr = float(tgt["flux_r"]), float(tgt["flux_ivar_r"])
    fz, ivz = float(tgt["flux_z"]), float(tgt["flux_ivar_z"])
    g_ab, _, _ = nanomaggy_to_ab_mag(fg, ivg)
    r_ab, _, _ = nanomaggy_to_ab_mag(fr, ivr)
    z_ab, _, _ = nanomaggy_to_ab_mag(fz, ivz)

    fw1, iv1 = float(tgt["flux_w1"]), float(tgt["flux_ivar_w1"])
    fw2, iv2 = float(tgt["flux_w2"]), float(tgt["flux_ivar_w2"])
    fw3, iv3 = float(tgt["flux_w3"]), float(tgt["flux_ivar_w3"])
    fw4, iv4 = float(tgt["flux_w4"]), float(tgt["flux_ivar_w4"])

    w1_v, w1_e, w1_snr = nanomaggy_to_vega_mag(fw1, iv1, "w1")
    w2_v, w2_e, w2_snr = nanomaggy_to_vega_mag(fw2, iv2, "w2")
    w3_v, w3_e, w3_snr = nanomaggy_to_vega_mag(fw3, iv3, "w3")
    w4_v, w4_e, w4_snr = nanomaggy_to_vega_mag(fw4, iv4, "w4")
    # Preserve signed SNR even for zero/negative flux_w3
    ls_w3_snr_signed = float(fw3 * np.sqrt(iv3)) if (np.isfinite(fw3) and np.isfinite(iv3) and iv3 > 0.0) else np.nan
    w3_ul = flux_upper_limit_vega(fw3, iv3, "w3", n_sigma=2.0)

    w1_m_w3, e_w1_m_w3, sigma_w3 = compute_w3_excess(w1_v, w1_e, w3_v, w3_e, bp_rp)
    nb_w3_flux_ratio = (nb_w3_flux_sum / max(fw3, 1e-6)) if (np.isfinite(fw3) and nb_w3_flux_sum > 0.0) else 0.0

    return {
        "target_id": tid,
        "has_ls": True,
        "ls_survey": str(tgt["ls_survey"]),
        "ls_match_mode": match_mode,
        "ls_brickname": tgt_brick,
        "ls_objid": tgt_objid,
        "ls_sep_arcsec": float(tgt["sep_q"]),
        "ls_ra": tgt_ra,
        "ls_dec": tgt_dec,
        "ls_type": str(tgt["type"]).strip().upper(),
        "ls_shape_r": tgt["shape_r"],
        "ls_sersic": tgt["sersic"],
        "ls_maskbits": tgt["maskbits"],
        "wisemask_w1": tgt["wisemask_w1"],
        "wisemask_w2": tgt["wisemask_w2"],
        "ls_g_ab": g_ab,
        "ls_r_ab": r_ab,
        "ls_z_ab": z_ab,
        "ls_w1_vega": w1_v,
        "ls_w1_err": w1_e,
        "ls_w1_snr": w1_snr,
        "ls_w2_vega": w2_v,
        "ls_w2_err": w2_e,
        "ls_w2_snr": w2_snr,
        "ls_w3_vega": w3_v,
        "ls_w3_err": w3_e,
        "ls_w3_snr": ls_w3_snr_signed,
        "ls_w3_ul": w3_ul,
        "ls_w4_vega": w4_v,
        "ls_w4_err": w4_e,
        "ls_w4_snr": w4_snr,
        "ls_flux_w3": fw3,
        "ls_w1_m_w3": w1_m_w3,
        "e_w1_m_w3": e_w1_m_w3,
        "sigma_w3": sigma_w3,
        "fracflux_w1": tgt["fracflux_w1"],
        "fracflux_w2": tgt["fracflux_w2"],
        "fracflux_w3": tgt["fracflux_w3"],
        "fracflux_w4": tgt["fracflux_w4"],
        "rchisq_w1": tgt["rchisq_w1"],
        "rchisq_w2": tgt["rchisq_w2"],
        "rchisq_w3": tgt["rchisq_w3"],
        "rchisq_w4": tgt["rchisq_w4"],
        "n_ls_nb_6p5": n_ls_nb_6p5,
        "n_ls_ext_nb_6p5": n_ls_ext_nb_6p5,
        "nearest_ls_nb_sep": nearest_nb_sep,
        "nearest_ls_nb_type": nearest_nb_type,
        "nb_max_w3_snr_6p5": nb_max_w3_snr,
        "nb_w3_flux_sum_6p5": nb_w3_flux_sum,
        "nb_w3_flux_ratio": nb_w3_flux_ratio,
    }


def step6_classify_and_save(
    tw17: pd.DataFrame,
    ctrl: pd.DataFrame,
    targets: pd.DataFrame,
    gm: pd.DataFrame,
    geg: pd.DataFrame,
    cones_df: pd.DataFrame,
    cw_df: pd.DataFrame,
) -> dict:
    """Merge all Phase 1 tables, run deterministic 5-bucket classification, and write CSV/JSON outputs."""
    print("[6/6] Running Phase 1 classification and writing processed outputs...")
    PROC_DIR.mkdir(parents=True, exist_ok=True)

    # Merge Gaia + extragalactic flags + CatWISE
    base = targets.merge(gm, on="target_id", how="left")
    base = base.merge(geg, on="source_id", how="left")
    base["in_qso_candidates"] = base["in_qso_candidates"].fillna(False).astype(bool)
    base["in_galaxy_candidates"] = base["in_galaxy_candidates"].fillna(False).astype(bool)
    base["m_g"] = gaia_abs_mag_g(base["phot_g_mean_mag"], base["parallax"])
    base["delta_mg"] = delta_mg_from_ms(base["m_g"], base["bp_rp"])
    base["c_star"] = riello_c_star(base["bp_rp"], base["phot_bp_rp_excess_factor"])
    base["ra_q"] = np.where(base["has_gaia"].fillna(False), base["gaia_ra"], base["ra_ref"])
    base["dec_q"] = np.where(base["has_gaia"].fillna(False), base["gaia_dec"], base["dec_ref"])

    base = base.merge(cw_df, on="target_id", how="left")

    # Group LS cone rows by target_id
    cones_by_tid = {tid: g for tid, g in cones_df.groupby("target_id")} if not cones_df.empty else {}
    ls_rows = []
    for r in base.itertuples(index=False):
        tid = str(r.target_id)
        sub = cones_by_tid.get(tid, pd.DataFrame())
        gsid = int(r.source_id) if pd.notna(r.source_id) else None
        bp_rp = float(r.bp_rp) if pd.notna(r.bp_rp) else float("nan")
        ls_rows.append(_summarize_ls_for_target(tid, float(r.ra_q), float(r.dec_q), gsid, bp_rp, sub))
    ls_df = pd.DataFrame(ls_rows)

    merged = base.merge(ls_df, on="target_id", how="left")

    # Classify every target deterministically
    cls_rows = [classify_tw17_target(rec) for rec in merged.to_dict(orient="records")]
    cls_df = pd.DataFrame(cls_rows)
    full = pd.concat([merged.reset_index(drop=True), cls_df.reset_index(drop=True)], axis=1)

    # Split TW17 and Upper Sco controls
    tw_out = full[~full["is_control"]].copy()
    tw_extra = tw17[["recno", "objID", "rmag", "Dist", "Temp", "logg", "chi12", "chi22", "Lir", "Qual", "in_tw14"]].copy()
    tw_out = tw_out.merge(tw_extra, on="recno", how="left").sort_values("recno").reset_index(drop=True)
    assert len(tw_out) == 584, f"Expected 584 TW17 rows, got {len(tw_out)}"
    assert tw_out["recno"].nunique() == 584
    assert tw_out["bucket"].notna().all()

    ctrl_out = full[full["is_control"]].copy()
    ctrl_out = ctrl_out.merge(ctrl[["target_id", "spt", "dtype"]], on="target_id", how="left").reset_index(drop=True)

    tw_csv = PROC_DIR / "tw17_phase1_vetted.csv"
    ctrl_csv = PROC_DIR / "controls_phase1_vetted.csv"
    sum_json = PROC_DIR / "phase1_summary.json"

    tw_out.to_csv(tw_csv, index=False)
    ctrl_out.to_csv(ctrl_csv, index=False)

    # Build summary JSON strictly from tw_out and ctrl_out
    bucket_counts = {b: int((tw_out["bucket"] == b).sum()) for b in ALL_BUCKETS}
    bucket_pcts = {b: round(100.0 * c / len(tw_out), 2) for b, c in bucket_counts.items()}
    flag_cols = [c for c in cls_df.columns if c.startswith("flag_")]
    flag_counts = {c: int(tw_out[c].sum()) for c in flag_cols}
    survey_counts = tw_out["ls_survey"].fillna("NONE").value_counts().to_dict()

    in_tw14_sub = tw_out[tw_out["in_tw14"].fillna(False)]
    tw14_buckets = {b: int((in_tw14_sub["bucket"] == b).sum()) for b in ALL_BUCKETS}

    # Control stats
    ctrl_ls = ctrl_out[ctrl_out["has_ls"].fillna(False)]
    ctrl_w3_survive = int((ctrl_ls["flag_w3_vanishes"] == False).sum()) if len(ctrl_ls) > 0 else 0
    ctrl_buckets = ctrl_out["bucket"].value_counts().to_dict()

    # Clean subset breakdown by binary/PMS flag
    clean_sub = tw_out[tw_out["bucket"] == BUCKET_CLEAN]
    summary = {
        "n_tw17": int(len(tw_out)),
        "gaia_matched": int(tw_out["has_gaia"].sum()),
        "gaia_matched_pct": round(100.0 * float(tw_out["has_gaia"].sum()) / len(tw_out), 2),
        "ls_matched": int(tw_out["has_ls"].sum()),
        "ls_matched_pct": round(100.0 * float(tw_out["has_ls"].sum()) / len(tw_out), 2),
        "cw_matched": int(tw_out["has_cw"].fillna(False).sum()),
        "cw_matched_pct": round(100.0 * float(tw_out["has_cw"].fillna(False).sum()) / len(tw_out), 2),
        "ls_survey_counts": survey_counts,
        "bucket_counts": bucket_counts,
        "bucket_pcts": bucket_pcts,
        "flag_counts": flag_counts,
        "clean_with_binary_or_pms_flag": int(clean_sub["flag_elevated_binary_or_pms"].sum()),
        "tw14_overlap_n": int(len(in_tw14_sub)),
        "tw14_bucket_counts": tw14_buckets,
        "controls_n": int(len(ctrl_out)),
        "controls_ls_covered": int(len(ctrl_ls)),
        "controls_w3_excess_survive": ctrl_w3_survive,
        "controls_w3_excess_survive_pct": round(100.0 * ctrl_w3_survive / len(ctrl_ls), 2) if len(ctrl_ls) > 0 else None,
        "controls_bucket_counts": ctrl_buckets,
    }
    sum_json.write_text(json.dumps(summary, indent=2), encoding="utf-8")

    # Print clear summary
    print("\n=== COLOR #4 PHASE 1 SUMMARY (TW17, N=584) ===")
    print(f"Coverage: Gaia DR3 = {summary['gaia_matched']}/584 ({summary['gaia_matched_pct']}%), "
          f"LS Tractor = {summary['ls_matched']}/584 ({summary['ls_matched_pct']}%), "
          f"CatWISE2020 = {summary['cw_matched']}/584 ({summary['cw_matched_pct']}%)")
    print(f"LS surveys: {survey_counts}")
    print("\nMutually Exclusive 5-Bucket Classification:")
    for b in ALL_BUCKETS:
        print(f"  {b:42s}: {bucket_counts[b]:3d} ({bucket_pcts[b]:5.1f}%)")
    print(f"\nClean candidates with binary/pre-MS flag (RUWE>=1.4 / NSS / delta_MG<-0.75): {summary['clean_with_binary_or_pms_flag']}/{len(clean_sub)}")
    print("\nIndependent (non-exclusive) flags:")
    for k, v in flag_counts.items():
        print(f"  {k:32s}: {v:3d}")
    print(f"\nTW14 overlap (n={summary['tw14_overlap_n']}): {tw14_buckets}")
    print(f"\nUpper Sco Positive Controls (n={summary['controls_n']}): LS-covered={summary['controls_ls_covered']}, "
          f"W3 excess survives={ctrl_w3_survive}/{summary['controls_ls_covered']} "
          f"({summary['controls_w3_excess_survive_pct']}%)")
    print(f"  Control buckets: {ctrl_buckets}")

    if not clean_sub.empty:
        print("\nTop 15 Surviving CLEAN_WARM_IR_EXCESS_CANDIDATE (by sigma_w3):")
        top_clean = clean_sub.sort_values("sigma_w3", ascending=False).head(15)
        cols_show = ["recno", "ls_survey", "phot_g_mean_mag", "bp_rp", "m_g", "ls_w3_snr", "fracflux_w3", "e_w1_m_w3", "sigma_w3", "ruwe", "flag_elevated_binary_or_pms"]
        print(top_clean[cols_show].to_string(index=False))

    gal_sub = tw_out[tw_out["bucket"] == BUCKET_GALAXY_BLEND]
    if not gal_sub.empty:
        print("\nTop 10 Dramatic FALSE_POSITIVE_GALAXY_OR_BLEND (by nb_max_w3_snr_6p5):")
        top_gal = gal_sub.sort_values(["nb_max_w3_snr_6p5", "fracflux_w3"], ascending=[False, False]).head(10)
        cols_gal = ["recno", "ls_survey", "ls_type", "primary_reason", "nearest_ls_nb_sep", "nearest_ls_nb_type", "nb_max_w3_snr_6p5", "fracflux_w3", "ls_w3_snr"]
        print(top_gal[cols_gal].to_string(index=False))

    print(f"\nSaved:\n  {tw_csv}\n  {ctrl_csv}\n  {sum_json}")
    return summary


def main() -> None:
    """CLI entry point to execute all six Phase 1 catalog-fetch and vetting steps."""
    parser = argparse.ArgumentParser(description="Color #4 Phase 1 fetch & vetting pipeline.")
    parser.add_argument("--force", action="store_true", help="Re-download all cached data.")
    parser.add_argument("--max-workers", type=int, default=6, help="Parallel workers for NERSC brick fetches.")
    args = parser.parse_args()

    RAW_DIR.mkdir(parents=True, exist_ok=True)
    PROC_DIR.mkdir(parents=True, exist_ok=True)

    tw17, _tw14 = step1_fetch_tw17_and_tw14(force=args.force)
    ctrl = step2_fetch_positive_controls(force=args.force)
    targets = _build_master_targets(tw17, ctrl)
    gm, _gnb, geg = step3_fetch_gaia(targets, force=args.force)
    cones_df = step4_fetch_ls_tractor(targets, gm, max_workers=args.max_workers, force=args.force)
    cw_df = step5_fetch_catwise(targets, gm, force=args.force)
    step6_classify_and_save(tw17, ctrl, targets, gm, geg, cones_df, cw_df)


if __name__ == "__main__":
    main()
