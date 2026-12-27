# Color #22 — Gaia DR4 Gravitational Microlensing Multi-Survey Audit (`v1.0`)

Complete, reproducible, unit-tested open-data audit of **all 1,360 official Gaia DR4 gravitational microlensing candidates** (`gaiadr4.vari_microlensing`: `631` ZTF-visible at `dec > -28°`, `1,360` all-sky NEOWISE-R) using `9/9` Gaia DR4 companion tables, `gaiadr3.vari_microlensing` retention audit, Cambridge Gaia Photometric Science Alerts, DR3 `≤ 30″` neighbor cones, Harvard VizieR **AAVSO VSX** (`"NA"` safe) & **AllWISE**, **10.5-year NEOWISE-R** (`sep ≤ 3.0″`, W1 `< 7.0` saturation & `≤ 6″` crowding guards), and unclipped dual-band **SNAD ZTF DR** light curves (`HMJD_UTC → BJD_TDB`, Trap #21).

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353)) · **License:** MIT (code) / CC-BY 4.0 (data, figures, reports)

## Headline Results (`N = 1,360`)

| Bucket | Count | Share |
|---|---:|---:|
| `CLEAN_ASTROMETRIC_OR_LONG_TE_DARK_LENS_CANDIDATE` | **103** | 7.6% |
| `CLEAN_STANDARD_PHOTOMETRIC_MICROLENSING_CANDIDATE` | **302** | 22.2% |
| `CROWDED_BLEND_OR_AMBIGUOUS_FIT_NEEDING_FOLLOWUP` | **722** | 53.1% |
| `REPEATING_ERUPTIVE_CV_YSO_AGN_OR_LPV_IMPOSTOR` | **20** | 1.5% |
| `DEGENERATE_FIT_PINNED_BOUNDARY_OR_SCANANGLE_ARTIFACT` | **213** | 15.7% |

- **Trap #22:** **`5197.50 d`** mixed epoch zero-point offset, **`1/1,360`** `in_gaia_source = False` orphan (`1821196872314044032`, rescued from `all_source_astrometry`/`all_source_photometry`), **`960/1150`** zero/1-ULP (`< 10⁻⁶`) error `π_E`, **`298`** negative `θ_E`, **`318/380`** naive `θ_E ≥ 3σ` vetoed (`62` valid `θ_E`, **`8`** joint valid `M_lens`, blindly recovering `Gaia19bld`).
- **Full report (EN + ES):** [`reports/c022_final_report.md`](reports/c022_final_report.md)
- **Data tables:** [`data/processed/color22_dr4_microlensing_master.csv`](data/processed/color22_dr4_microlensing_master.csv) (`1,360` rows) & [`data/processed/c022_dark_lens_and_astrometric_candidates.csv`](data/processed/c022_dark_lens_and_astrometric_candidates.csv) (Bucket 1 priority dark-lens list).
- **CSV loading note:** Always pass `dtype={"source_id": str}` and `keep_default_na=False, na_values=["", "null", "NULL", "nan", "NaN"]`.

## Reproducing Offline Unit Tests

```bash
pytest tests -q
```
(From monorepo root: `pytest c022_dr4_microlensing_vetting/tests -q`.)
