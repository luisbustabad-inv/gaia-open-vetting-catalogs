# Color #21 — Gaia DR4 Black Hole Candidate Orbits Multi-Survey Audit (`v1.0`)

Complete, reproducible, unit-tested open-data audit of **all 126 official Gaia DR4 black hole candidate orbits** (`gaiadr4.bh_two_body_orbit`: `26` Level-1 `Gaia-BH1..26`, `29` Level-2 unrefuted unnamed, `71` Level-3 officially refuted) using 8 Gaia DR4 companion tables, DR3 `≤ 30″` neighbor cones, Harvard VizieR **AAVSO VSX** & **AllWISE**, **10.5-year NEOWISE-R** (`sep ≤ 3.0″`, sub-Nyquist `[366, 1000] d`, W2 upper-limit safe, WISE `W1 < 7.0` saturation guard), and unclipped dual-band **SNAD ZTF DR** light curves.

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353)) · **License:** MIT (code) / CC-BY 4.0 (data, figures, reports)

## Headline Results (`N = 126`)

| Bucket | Count | Share |
|---|---:|---:|
| `CLEAN_DORMANT_BH_ZTF_VETTED` | **12** | 9.5% |
| `CLEAN_DORMANT_BH_SOUTH_OR_BRIGHT` | **14** | 11.1% |
| `LUMINOUS_HOST_GLARE_OR_MASS_GAP_NEEDING_SPECTRA` | **20** | 15.9% |
| `LPV_PHOTOCENTER_JITTER_EB_OR_TRIPLE_IMPOSTOR` | **8** | 6.3% |
| `GAIA_DR4_REFUTED_OR_SPURIOUS_ORBIT` | **72** | 57.1% |

- **Photometrically & glare-unvetoed dormant BHs (`26` selected = `25` L1 + `1` L2 `BHOI-123`, all `F₂/F₁ ≥ 7.74`):** `9` ZTF+IR vetted, `3` ZTF-only (no clean NEOWISE), `11` South/bright IR-vetted, `3` Gaia+glare-only. Joint `K_Gaia/K₀` flags **`Gaia-BHOI-123`** (`K/K₀ = 0.308` RV deficit, An+26 §5.6.11) as top diagnostic priority; follow-up CSV has `27` rows (`+` mass-gap `BHOI-099`, `1.97–3.57 M☉`).
- **Trap #20, Level-3 split & saturation audit:** Inside `55` unrefuted L1+L2 orbits: **`8`** LPV/RVB/EB/Be impostors (`BHOI-075` `K/K₀ = 1.546`), **`20`** needing spectra (glare-ambiguous incl. B-stars `BHOI-039`/`059`, WISE-saturated giants `BHOI-096`/`109`, `m2_lower = NaN`, mass-gap `BHOI-099`, & modest-amp Gaia-LPV **`Gaia-BH15`** with `K/K₀ = 0.984` dynamic backing), and **`1`** spurious extreme-`e` orbit (`BHOI-027`). Level-3 flagged: **`18/71`** (`7` external incl. `1` ZTF EB `BHOI-053` `3.43912 d`, `0/200`, `p_est = 1/201` + `11` Gaia/glare-only).
- **Full report (EN + ES):** [`reports/c021_final_report.md`](reports/c021_final_report.md)
- **Data tables:** [`data/processed/color21_dr4_bh_master.csv`](data/processed/color21_dr4_bh_master.csv) (`126` rows) & [`data/processed/c021_clean_dormant_bh_targets.csv`](data/processed/c021_clean_dormant_bh_targets.csv) (clean follow-up priority list).
- **CSV loading note:** Always pass `dtype={"source_id": str}` and `keep_default_na=False, na_values=["", "null", "NULL", "nan", "NaN"]`.

## Reproducing Offline Unit Tests

```bash
pytest tests -q
```
(From monorepo root: `pytest c021_dr4_bh_candidates_vetting/tests -q`.)
