# `gaia-vetting` (`v1.2.0`)

Offline, reproducible, zero-telemetry Python toolkit and read-only forensic catalog auditor packaging **25 empirically quantified cross-survey traps** uncovered across **246,094 distinct Gaia `source_id`s** (**251,176** primary star-catalog participations across `c001`–`c025`) in **Gaia DR3**, **Gaia DR4**, **ZTF DR**, **DESI DR1**, **Legacy Survey**, **WISE / unWISE / NEOWISE-R**, and **AAVSO VSX** ([`gaia-open-vetting-catalogs`](https://github.com/luisbustabad-inv/gaia-open-vetting-catalogs)).

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353)) · **License:** MIT

## Installation

Until the first PyPI release is published, install directly from the pinned GitHub tag:

```bash
pip install "gaia-vetting @ git+https://github.com/luisbustabad-inv/gaia-vetting.git@v1.2.0"
```

*(Once published to PyPI via GitHub Release, `pip install gaia-vetting` will also be available.)*

For local development:

```bash
git clone https://github.com/luisbustabad-inv/gaia-vetting.git
cd gaia-vetting
pip install -e ".[test]"
pytest -q
```

## Modules & Trap Coverage

| Module | Traps Covered | Key Functions |
|---|---|---|
| `gaia_vetting.ids_and_io` | #7, #8, #10, #11, #13, #20 | `validate_gaia_source_ids`, `parse_nullable_int64_str`, `read_astro_csv`, `CANONICAL_ID_COLS`, `classify_vsx_provenance`, `repair_utf8_mojibake`, `dumps_strict_json` |
| `gaia_vetting.timescales` | #19, #21, #22 | `propagate_ra_dec`, `angular_sep_arcsec`, `hmjd_utc_to_bjd_tdb`, `mjd_utc_to_bjd_tdb`, `gaia_tcb_offset_to_bjd_tdb`, `gaia_microlens_t0_par_to_bjd_tdb` |
| `gaia_vetting.astrometry` | #5, #9, #10, #22 | `is_self_match_neighbor`, `classify_bright_halo_contamination`, `is_comoving_sirius_like_binary`, `proper_motion_chi2_2d`, `is_shifted_wise_w3_centroid`, `evaluate_microlens_posterior_hygiene` |
| `gaia_vetting.ztf` | #1–#4, #6, #12, #14, #15, #17, #18 | `align_ztf_per_oid`, `bright_side_floored_errors`, `compute_trimmed_chi2_red`, `is_lunar_or_diurnal_alias`, `vet_bls_candidate`, `phipson_smyth_mc_pvalue`, `compute_sparse_dip_permutation_pvalue` |
| `gaia_vetting.neowise` | #20 | `compute_neowise_visit_metrics` (`sep <= 3.0"`, W2 UL-safe, sub-Nyquist `[366, 1000] d`, `W1 < 7.0` saturation guard) |
| `gaia_vetting.binaries` | #16, #19, #20, #23 | `compute_dual_band_glare_metrics` (`585/860 nm`), `compute_joint_rv_consistency` (`K_Gaia / K₀`), `peters_gw_merger_time_myr`, `parse_dr4_exoplanet_comment_veto` |
| `gaia_vetting.traps` | #1–#25 | `TRAPS_REGISTRY`, `get_trap`, `list_traps` |
| `gaia_vetting.audit` / `cli` | #11, #24, #25 QA | `audit_csv_file` (checks all `*_sid` nullable ID columns incl. `matched_dr3_sid`), `audit_catalog_dir`, `audit_monorepo` |

## CLI Quickstart (`vetting-audit` / `gaia-vet`)

```bash
# List all 25 documented traps (or filter by survey)
vetting-audit traps
vetting-audit traps --survey DR4 --json

# Check any CSV for float64 ID rounding, -1.0 probs, self-matches & 1-ULP errors
vetting-audit check-csv path/to/catalog.csv

# Read-only forensic audit of a catalog directory (or entire monorepo with --all)
vetting-audit audit path/to/catalog_dir --strict
vetting-audit audit path/to/monorepo --all --exclude c022
```

> **Normal vs. `--strict` audit mode:** Published catalogs may legitimately carry informational warnings such as `SUSPECTED_1ULP_ERROR` on raw upstream Gaia DR4 `1-ULP` uncertainty columns (preserved faithfully for auditability). In `--strict` mode, every warning is promoted into `errors` (prefixed `STRICT_`) and cleared from `warnings` so counts are never double-counted; the number promoted is recorded in `strict_promoted_warnings` (`total_strict_promoted_warnings` in `--all` JSON output). Release Markdown files under `zenodo_release/*.md` are checked against both the catalog tree and `zenodo_release/MANIFEST_SHA256.txt` so clean Git clones without local `.zip` archives still validate cleanly.

## Python Quickstart

```python
import gaia_vetting as gv

# Trap #11 & #13: read CSV safely preserving 64-bit IDs and VSX "NA" Classical Novae
df = gv.read_astro_csv("catalog.csv")
assert gv.validate_gaia_source_ids(df["source_id"])["valid"]

# Trap #21: fix SNAD ZTF API HMJD_UTC -> BJD_TDB offline (eliminates up to 492 s Roemer error)
bjd_tdb = gv.hmjd_utc_to_bjd_tdb(hmjd_arr, ra_deg=270.0, dec_deg=0.0)

# Trap #20: joint RV vs. astrometry dark-companion consistency (AstroSpectroSB1)
rv_check = gv.compute_joint_rv_consistency(
    solution_type="AstroSpectroSB1",
    semi_major_axis_mas=1.315,
    parallax_mas=1.9625,
    period_d=125.112,
    eccentricity=0.0,
    inclination_deg=90.0,
    semi_amplitude_primary_kms=25.52,
)
```

## Zero Telemetry & Open-Science Metrics

`gaia-vetting` sends **zero telemetry** and runs **100 % offline**. Community adoption is tracked openly via PyPI download statistics (`pypistats.org` / `pepy.tech`), Zenodo COUNTER metrics, GitHub Insights (`Traffic` / `Used by`), and citations indexed in ASCL.net / NASA ADS.

## Companion Empirical Catalogs

All 25 externally audited open-data catalogs (`c001`–`c025`) and the full illustrated trap guide are hosted at [`luisbustabad-inv/gaia-open-vetting-catalogs`](https://github.com/luisbustabad-inv/gaia-open-vetting-catalogs). Try the interactive 25-trap simulator & offline CSV explorer live at [**`gaia-vetting-studio`**](https://luisbustabad-inv.github.io/gaia-vetting-studio/) ([source](https://github.com/luisbustabad-inv/gaia-vetting-studio)).

---

## Resumen en Español

`gaia-vetting` (`v1.2.0`) es la librería Python independiente (licencia **MIT**, **100 % offline**, **sin telemetría**) que reúne las **25 trampas sistemáticas** detectadas en **Gaia DR3/DR4**, **ZTF DR**, **WISE/NEOWISE-R**, **Legacy Survey** y **AAVSO VSX** junto con el auto-auditor de solo lectura **`vetting-audit`** (`traps`, `check-csv`, `audit`, incluyendo protección de columnas secundarias `*_sid` como `matched_dr3_sid`). Los catálogos empíricos que respaldan estas reglas viven en [`gaia-open-vetting-catalogs`](https://github.com/luisbustabad-inv/gaia-open-vetting-catalogs).
