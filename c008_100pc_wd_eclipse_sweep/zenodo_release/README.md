# Color #8 — Unclipped ZTF DR Eclipse & Variability Sweep of 14,350 Nearby (d ≤ 100 pc) Gaia DR3 White Dwarfs (v1.1)

**Author:** Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
**Licenses:** Code (`src/`, `tests/`) under MIT · Data, report & figures under CC-BY 4.0

## Contents

- `data/color8_100pc_wd_master.csv`: Complete **14,350-row** vetted 100 pc WD catalog (v1.1, incl. `brightest_halo_sid`, `in_v1_0_11391`, `passes_strict_c008_cut`, `in_c012_c015_48k`).
- `data/color8_confirmed_variables_and_eclipsers.csv`: **56** ultra-clean confirmed active/variable 100 pc WDs.
- `data/c008_query_provenance.json` & `data/c008_v1_1_sample_changelog.csv`: Full v1.1 provenance (incl. ESA 3σ boundary shell count).
- `reports/color8_final_report.md`: Bilingual scientific report (English Abstract + plain Spanish).
- `figures/fig1–fig4`: 300 dpi classification, CMD, showcase light curves, and forensic trap proof figures.
- `src/` & `tests/`: Fully documented, reproducible pipeline and offline unit tests (`pytest`).

## Final 5-Bucket Counts (N = 14,350)

- `QUIET_OR_INSUFFICIENT_ZTF_WD`: **11,889**
- `FALSE_POSITIVE_OID_BLEND_OR_FAINT_NOISE`: **2,405**
- `CONFIRMED_ECLIPSING_OR_DEEP_DIPPER_WD`: **32**
- `CONFIRMED_ERUPTIVE_OR_IRREGULAR_WD`: **14**
- `CONFIRMED_PERIODIC_VARIABLE_WD`: **10**
