# Color #20 — Independent ZTF DR & Multi-Survey Vetting of All 9,595 Gaia DR4 Exoplanet Candidates (`v1.0`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353)) · **GitHub:** [@luisbustabad-inv](https://github.com/luisbustabad-inv)

First **Gaia DR4** catalog in the open-vetting series. Audits all **`9,595`** candidate rows (**`9,581`** unique hosts) from `gaiadr4.gaia_exoplanet_candidates` (`100%` superset of `gaiadr4.vari_planetary_transit`, `1,007` rows) with exact `ref_epoch = 2017.5`, `mmag` conversion, `TCB -> BJD_TDB` & **`SNAD HMJD_UTC -> BJD_TDB` (Trap #21)** alignment, official Gaia DR3 FLAME/GSP-Phot stellar radii (`7,865` + `1,391` CMD fallback), IRSA `<=30"` Gaia cones (`min_sep = 0.633"`, `0` self-matches), J2000 Harvard VizieR AAVSO VSX (`NA` preserved), NASA Exoplanet Archive `toi`/`pscomppars` disposition cross-match (`<=4"`), and unclipped dual-band SNAD ZTF DR (`3,889` unique hosts `>=40` epochs, **`0` download errors**).

## Final 5-Bucket Classification (`N = 9,595` rows / `9,581` unique hosts)
| Bucket | Count | % |
|---|---:|---:|
| `ZTF_DETECTED_TRANSIT_EXOPLANET_CANDIDATE` | **62** | 0.65% |
| `UNRESOLVED_ASTROMETRIC_OR_SHALLOW_TRANSIT_CANDIDATE` | **2,110** | 21.99% |
| `ECLIPSING_BINARY_HIERARCHICAL_TRIPLE_OR_STELLAR_MIMIC` | **152** | 1.58% |
| `GAIA_REJECTED_SB2_ALIAS_OR_HALO_FALSE_POSITIVE` | **598** | 6.23% |
| `SOUTHERN_SKY_LOW_ZTF_OR_SATURATED_BRIGHT_HOST` | **6,673** | 69.55% |

## Key Findings
- **Trap #19 (New Gaia DR4 Trap):** `gaiadr4.vari_planetary_transit` omits the `comments` column, hiding `87/1,007` (`8.6%`) `REJECTED` transits plus `SB2`/`SPURIOUS` (`Gaia-3` = `HIP 66074`, RV-confirmed planet whose DR3 orbit is flagged `SPURIOUS` by DR4)/`DIB`/`SIB` flags and `21` unique hosts overlapping `gaiadr4.vari_eclipsing_binary`. Full guide: https://github.com/luisbustabad-inv/gaia-open-vetting-catalogs/blob/main/SURVEY_TRAPS_GUIDE.md
- **ZTF-detected `Gaia-TROI` yield (Bucket 1 — `0` `ASOI`/`RVOI`):** **`62`** transit candidates (**`34`** strong `SNR≥5, LONO≥5, R_p≤1.8 R_Jup`, **`28`** moderate/inflated `1.8–2.5 R_Jup`; **`27`** truly unlisted `NOT_IN_VSX` incl. **`15`** strong; **`33`** known planets incl. `Gaia-TROI-00030` VSX `EP`; **`Gaia-1`** recovered at `15.66` vs `17.31 mmag`). ZTF-quiet astrometric/RV orbits reside in Bucket 2 (**`20`** well-constrained `m2_up ≤ 13 M_Jup`, **`45`** `13–84 M_Jup`).
- **Robustness & traps:** Always-median forced/BLS depths + night-aware error bars + `SAT_DEEP_EB` removal lift known-planet non-EB specificity to **`31/31` (`100.0%`)**; **`5`** incompatible-period EBs / PSF-blended eclipsers (**Trap #16**); **`213/546`** chance dip alignments rejected (**Trap #18**, veto applied to sparse `ng ≤ 4`); **`50`** BLS `P/k` submultiples fixed.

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
- **Code & unit tests (`tests/test_dr4_exo_math.py`):** **MIT License** — © 2026 Luis Bustabad Alonso.
