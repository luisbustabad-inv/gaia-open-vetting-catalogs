# `gaia_vetting` (`v1.0.0`) & `vetting-audit` CLI

Reusable, **100 % offline**, unit-tested Python toolkit packaging all **22 empirical cross-survey traps** uncovered across Colors #1–#22 ([`SURVEY_TRAPS_GUIDE.md`](../SURVEY_TRAPS_GUIDE.md)) alongside a read-only forensic self-auditor (`vetting-audit`).

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353)) · **License:** MIT

## Modules

| Module | Traps Covered | Key Functions |
|---|---|---|
| `gaia_vetting.ids_and_io` | #8, #10, #11, #13, #20 | `validate_gaia_source_ids`, `parse_nullable_int64_str`, `read_astro_csv`, `classify_vsx_provenance`, `repair_utf8_mojibake`, `dumps_strict_json` |
| `gaia_vetting.timescales` | #19, #21, #22 | `propagate_ra_dec`, `angular_sep_arcsec`, `hmjd_utc_to_bjd_tdb`, `mjd_utc_to_bjd_tdb`, `gaia_tcb_offset_to_bjd_tdb`, `gaia_microlens_t0_par_to_bjd_tdb` |
| `gaia_vetting.astrometry` | #5, #9, #10, #22 | `is_self_match_neighbor`, `classify_bright_halo_contamination`, `is_comoving_sirius_like_binary`, `proper_motion_chi2_2d`, `is_shifted_wise_w3_centroid`, `evaluate_microlens_posterior_hygiene` |
| `gaia_vetting.ztf` | #1–#4, #6, #12, #14, #15, #17, #18 | `align_ztf_per_oid`, `bright_side_floored_errors`, `compute_trimmed_chi2_red`, `is_lunar_or_diurnal_alias`, `vet_bls_candidate`, `phipson_smyth_mc_pvalue`, `compute_sparse_dip_permutation_pvalue` |
| `gaia_vetting.neowise` | #20 | `compute_neowise_visit_metrics` (`sep <= 3.0"`, W2 UL-safe, sub-Nyquist `[366, 1000] d`, `W1 < 7.0` saturation guard) |
| `gaia_vetting.binaries` | #16, #19, #20 | `compute_dual_band_glare_metrics` (`585/860 nm`), `compute_joint_rv_consistency` (`K_Gaia / K₀`), `peters_gw_merger_time_myr`, `parse_dr4_exoplanet_comment_veto` |
| `gaia_vetting.traps` | #1–#22 | `TRAPS_REGISTRY`, `get_trap`, `list_traps` |
| `gaia_vetting.audit` / `cli` | Automated QA | `audit_csv_file`, `audit_catalog_dir`, `audit_monorepo` |

## Quickstart (100 % Offline)

```bash
# List all 22 documented traps (or filter by survey)
python -m gaia_vetting traps
python -m gaia_vetting traps --survey DR4 --json

# Read-only forensic audit across all published catalogs
python -m gaia_vetting audit --all --exclude c022

# Strict zero-warning audit on a single catalog
python -m gaia_vetting audit c021_dr4_bh_candidates_vetting --strict

# Check any CSV for float64 ID rounding, -1.0 probs, self-matches & 1-ULP errors
python -m gaia_vetting check-csv path/to/catalog.csv

# Run offline unit tests
pytest gaia_vetting/tests -q
```

## Measuring Open-Science Adoption (Zero Telemetry)

`gaia_vetting` contains **no phone-home telemetry** so it stays reproducible and offline-safe. Once released on PyPI/GitHub/Zenodo/ASCL, adoption is tracked openly via:
- **PyPI (`pypistats.org` / `pepy.tech`):** anonymized install trends from official BigQuery download logs.
- **Zenodo COUNTER metrics + ASCL.net / NASA ADS:** standardized dataset/software downloads and paper citations.
- **GitHub Insights (`Traffic` & `Used by`):** clones, stars, issues, and downstream dependent repositories.

---

## Resumen en Español

`gaia_vetting` (`v1.0.0`) empaqueta en una librería Python modular y **100 % offline** las **22 trampas sistemáticas** detectadas en los catálogos `c001`–`c022` junto con el auto-auditor de solo lectura **`vetting-audit`** (`python -m gaia_vetting audit --all`, `check-csv`, `traps`). No envía ninguna telemetría; tras publicarla en PyPI, GitHub, Zenodo y ASCL/NASA ADS se puede seguir su uso real mediante descargas anónimas, estadísticas COUNTER y citas en artículos.
