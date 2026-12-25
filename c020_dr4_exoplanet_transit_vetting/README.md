# Color #20 — Independent ZTF DR & Multi-Survey Vetting of All 9,595 Gaia DR4 Exoplanet Candidates (`v1.0`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353)) · **GitHub:** [@luisbustabad-inv](https://github.com/luisbustabad-inv)

First **Gaia DR4** catalog in the open-vetting series. Audits all **`9,595`** candidate rows (**`9,581`** unique hosts) from `gaiadr4.gaia_exoplanet_candidates` (`100%` superset of `gaiadr4.vari_planetary_transit`, `1,007` rows) with exact `ref_epoch = 2017.5`, `mmag` conversion, `TCB -> BJD_TDB` & `MJD_UTC -> BJD_TDB` alignment, IRSA `<=30"` Gaia cones (`min_sep = 0.633"`, `0` self-matches), J2000 Harvard VizieR AAVSO VSX (`NA` preserved), and unclipped dual-band SNAD ZTF DR (`3,889` unique hosts `>=40` epochs, **`0` download errors**).

## Final 5-Bucket Classification (`N = 9,595` rows / `9,581` unique hosts)
| Bucket | Count | % |
|---|---:|---:|
| `CONFIRMED_OR_ZTF_VALIDATED_EXOPLANET_CANDIDATE` | **118** | 1.23% |
| `UNRESOLVED_ASTROMETRIC_OR_SHALLOW_TRANSIT_CANDIDATE` | **2,041** | 21.27% |
| `ECLIPSING_BINARY_HIERARCHICAL_TRIPLE_OR_STELLAR_MIMIC` | **175** | 1.82% |
| `GAIA_REJECTED_SB2_ALIAS_OR_HALO_FALSE_POSITIVE` | **594** | 6.19% |
| `SOUTHERN_SKY_LOW_ZTF_OR_SATURATED_BRIGHT_HOST` | **6,667** | 69.48% |

## Key Findings
- **Trap #19 (New Gaia DR4 Trap):** `gaiadr4.vari_planetary_transit` omits the `comments` column, hiding `87/1,007` (`8.6%`) `REJECTED` transits plus `SB2`/`SPURIOUS` (`Gaia-3`!)/`DIB`/`SIB` flags and `21` unique hosts overlapping `gaiadr4.vari_eclipsing_binary`. Full guide: https://github.com/luisbustabad-inv/gaia-open-vetting-catalogs/blob/main/SURVEY_TRAPS_GUIDE.md
- **Validated yield:** **`118`** clean candidates (**`29`** newly ZTF-validated unlisted `Gaia-TROI` transits + **`65`** ZTF-quiet planetary-mass `Gaia-ASOI` orbits; **`Gaia-1`** recovered at `16.76 mmag` vs Gaia's `17.31 mmag`).
- **Hierarchical triples & traps:** **`82`** `ASOI`/`RVOI` hierarchical triple EBs (**Trap #16**), **`209/674`** chance dip alignments rejected (**Trap #18**), and **`37`** BLS `P/k` submultiples fixed.

## Important Note When Reading CSV Files in Python/pandas
```python
import pandas as pd
df = pd.read_csv(
    "data/processed/color20_dr4_exoplanet_master.csv",
    dtype={"source_id": str, "gaia_candidate_id": str, "vsx_name": str, "vsx_type": str, "vsx_provenance": str},
    keep_default_na=False,
    na_values=["", "null", "NULL", "nan", "NaN"],
)
```

## Figures & Reports
- Full bilingual report: [`reports/c020_final_report.md`](reports/c020_final_report.md)
- Machine-readable summary: [`reports/c020_phase2_summary.json`](reports/c020_phase2_summary.json)
- [`figures/fig1_dr4_exo_5bucket_and_trap19.png`](figures/fig1_dr4_exo_5bucket_and_trap19.png)
- [`figures/fig2_ztf_vs_gaia_transit_depths_and_masses.png`](figures/fig2_ztf_vs_gaia_transit_depths_and_masses.png)
- [`figures/fig3_ztf_confirmed_dr4_transits_and_eb_mimics.png`](figures/fig3_ztf_confirmed_dr4_transits_and_eb_mimics.png)
- [`figures/fig4_double_blind_benchmark_and_cmd.png`](figures/fig4_double_blind_benchmark_and_cmd.png)

## Licensing
- **Data, tables, reports, and figures:** **CC-BY 4.0**
- **Code & unit tests (`26` offline tests in `tests/test_dr4_exo_math.py`):** **MIT License** — © 2026 Luis Bustabad Alonso.
