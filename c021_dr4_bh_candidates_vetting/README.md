# Color #21 — Gaia DR4 Black Hole Candidate Orbits Multi-Survey Audit (`v1.0`)

Complete, reproducible, unit-tested open-data audit of **all 126 official Gaia DR4 black hole candidate orbits** (`gaiadr4.bh_two_body_orbit`: `26` Level-1 `Gaia-BH1..26`, `29` Level-2 unrefuted unnamed, `71` Level-3 officially refuted) using Gaia DR4 companion tables, DR3 `≤ 30″` neighbor cones, Harvard VizieR **AAVSO VSX** & **AllWISE**, **10.5-year NEOWISE-R** (`sep ≤ 3.0″`, sub-Nyquist `[366, 1000] d`, W2 upper-limit safe), and unclipped dual-band **SNAD ZTF DR** light curves.

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353)) · **License:** MIT (code) / CC-BY 4.0 (data, figures, reports)

## Headline Results (`N = 126`)

| Bucket | Count | Share |
|---|---:|---:|
| `CLEAN_DORMANT_BH_ZTF_AND_IR_VETTED` | **12** | 9.5% |
| `CLEAN_DORMANT_BH_SOUTH_OR_BRIGHT_IR_VETTED` | **18** | 14.3% |
| `LUMINOUS_HOST_GLARE_OR_MASS_GAP_NEEDING_SPECTRA` | **12** | 9.5% |
| `LPV_PHOTOCENTER_JITTER_EB_OR_TRIPLE_IMPOSTOR` | **12** | 9.5% |
| `GAIA_DR4_REFUTED_OR_SPURIOUS_ORBIT` | **72** | 57.1% |

- **Trap #20 exposed inside the `55` unrefuted Level 1+2 orbits:** **`12`** LPV/EB/Be/triple impostors (including Level-1 **`Gaia-BH15`**!), **`12`** glare/unconstrained/mass-gap systems (`17` glare-ambiguous, `5` `m2_lower = NaN`, `2` mass-gap `1.4–3.0 M☉`), and **`1`** spurious extreme-`e`/negative-`fluxratio` orbits — leaving **`30`** clean `M₂,lower ≥ 3.0 M☉` dormant BH candidates.
- **Full report (EN + ES):** [`reports/c021_final_report.md`](reports/c021_final_report.md)
- **Data tables:** [`data/processed/color21_dr4_bh_master.csv`](data/processed/color21_dr4_bh_master.csv) (`126` rows) & [`data/processed/c021_clean_dormant_bh_targets.csv`](data/processed/c021_clean_dormant_bh_targets.csv) (clean follow-up priority list).
- **CSV loading note:** Always pass `dtype={"source_id": str}` and `keep_default_na=False, na_values=["", "null", "NULL", "nan", "NaN"]`.

## Reproducing Offline Unit Tests

```bash
pytest c021_dr4_bh_candidates_vetting/tests -q
```
