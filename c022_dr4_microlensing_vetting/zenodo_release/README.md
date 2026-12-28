# Color #22 — Gaia DR4 Gravitational Microlensing Multi-Survey Audit (`v1.0`)

Complete, reproducible, unit-tested open-data audit of **all 1,360 official Gaia DR4 gravitational microlensing candidates** (`gaiadr4.vari_microlensing`: `631` ZTF-visible at `dec > -28°`, `1,360` all-sky NEOWISE-R) using `12/12` Gaia DR4 companion tables (incl. `nss_acceleration_astro` & `vari_short_timescale`), `gaiadr3.vari_microlensing` retention audit, Cambridge Gaia Photometric Science Alerts, DR3 `≤ 30″` neighbor cones, **NASA GSFC HEASARC TAP AAVSO VSX** (`aavsovsx`, `≤ 2.5″`, `"NA"` safe), **IRSA TAP AllWISE** (`allwise_p3as_psd`, `≤ 3.0″` at `2010.5`), **10.5-year NEOWISE-R** (`sep ≤ 3.0″`, W1 `< 7.0` saturation & `≤ 6″` crowding guards), and unclipped dual-band **SNAD ZTF DR** light curves (`HMJD_UTC → BJD_TDB`, Trap #21).

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353)) · **License:** MIT (code) / CC-BY 4.0 (data, figures, reports)

## Headline Results (`N = 1,360`)

| Bucket | Count | Share |
|---|---:|---:|
| `CLEAN_ASTROMETRIC_OR_LONG_TE_DARK_LENS_CANDIDATE` | **100** | 7.4% |
| `CLEAN_STANDARD_PHOTOMETRIC_MICROLENSING_CANDIDATE` | **292** | 21.5% |
| `CROWDED_BLEND_OR_AMBIGUOUS_FIT_NEEDING_FOLLOWUP` | **719** | 52.9% |
| `REPEATING_ERUPTIVE_CV_YSO_AGN_OR_LPV_IMPOSTOR` | **36** | 2.6% |
| `DEGENERATE_FIT_PINNED_BOUNDARY_OR_SCANANGLE_ARTIFACT` | **213** | 15.7% |

- **Trap #22:** **`5197.50 d`** mixed epoch zero-point offset, **`1/1,360`** `in_gaia_source = False` orphan (`1821196872314044032`), **`960/1150`** zero/1-ULP error `π_E` (`819` exact `0.0` + `141` `< 10⁻⁶`), **`298`** negative `θ_E`, **`318/380`** naive `θ_E ≥ 3σ` vetoed (`62` valid `θ_E`, **`8`** joint valid `M_lens`, incl. `Gaia19bld`).
- **Top Literature Highlights:** **`GaiaDR4-ULENS-0826`** (*Izanamisia*, Kaczmarek+26 Gold, `θ_E` at `13.1σ`), **`GaiaDR4-ULENS-0059`** (`nss_acceleration_astro` positive control), **`GaiaDR4-ULENS-0521`** (*Anubysia*, Silver `11.3σ`), **`GaiaDR4-ULENS-0263`** (*Arawnisia*, preserved in Bucket 1), and **`GaiaDR4-ULENS-0323`** (*Velysia* / `OGLE-BLG-ELL-010538`, preserved in Bucket 3).
- **Full report (EN + ES):** [`reports/c022_final_report.md`](reports/c022_final_report.md)
- **Data tables:**
  - [`data/processed/color22_dr4_microlensing_master.csv`](data/processed/color22_dr4_microlensing_master.csv) (`1,360` rows, incl. `gaia_dr4_ulens_id`)
  - [`data/processed/c022_dark_lens_and_astrometric_candidates.csv`](data/processed/c022_dark_lens_and_astrometric_candidates.csv) (Bucket 1 priority list ordered by direct mass → valid `θ_E` → long-`t_E`-only review)
  - [`data/processed/c022_direct_gould_masses.csv`](data/processed/c022_direct_gould_masses.csv) (`8` direct Gould masses across Buckets 1 & 3)
  - [`data/processed/c022_literature_companion_candidates.csv`](data/processed/c022_literature_companion_candidates.csv) (`28` Gaia DR4 Table B.1 / `8` Kaczmarek+26 cross-reference)
- **CSV loading note:** Always pass `dtype={"source_id": str, "matched_dr3_ml_sid": str}` and `keep_default_na=False, na_values=["", "null", "NULL", "nan", "NaN"]`.

## Scope of the Priority List & Companion Tables

- Bucket 1 is a follow-up list; a long event alone (`long_only_review = True`) does not establish a heavy or dark lens.
- Use `ir_clean_coverage` for uncrowded infrared coverage (`98` of `262` IR-vetted stars).
- The legacy `in_dr3_vari_microlensing` flag is an exact ID match (`240`); use `dr3_ml_sky_0p5arc` (`246`) and `matched_dr3_ml_sid` for positional DR3→DR4 continuity.
- `ztf_repeating_outburst_flag` can be triggered by two bright nights within a single episode; consult `ztf_n_outburst_episodes_35d` for distinct `35 d`-separated episodes.
- Bucket 4 flags likely eruptive/extragalactic/LPV contaminants for review; uncertain single-alert `:` VSX tags and smooth periodic background variables are NOT automatically demoted to Bucket 4.
- Bucket 5 flags model limitations (incl. binary-lens caustics and boundary `χ² > 15` fits); `SEVERE_2ARC_BLEND` uses a `≤ 2.5″` DR3 neighbor cut.

## Reproducing Offline Unit Tests

```bash
pytest tests -q
```
(From monorepo root: `pytest c022_dr4_microlensing_vetting/tests -q`.)
