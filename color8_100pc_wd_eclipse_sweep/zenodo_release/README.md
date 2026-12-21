# Color #8 — Unclipped ZTF DR Eclipse & Variability Sweep of 11,391 Nearby (d ≤ 100 pc) Gaia DR3 White Dwarfs (v1.0)

**Author:** Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
**Licenses:** Code (`src/`, `tests/`) under MIT · Data, report & figures under CC-BY 4.0

## Contents

- `data/color8_100pc_wd_master.csv`: Complete **11,391-row** vetted 100 pc WD catalog.
- `data/color8_confirmed_variables_and_eclipsers.csv`: **44** ultra-clean confirmed active/variable 100 pc WDs.
- `reports/color8_final_report.md`: Bilingual scientific report (English Abstract + plain Spanish).
- `figures/fig1–fig4`: 300 dpi classification, CMD, showcase light curves, and forensic trap proof figures.
- `src/` & `tests/`: Fully documented, reproducible pipeline and 14 offline unit tests (`pytest`).

## Final 5-Bucket Counts (N = 11,391)

- `QUIET_OR_INSUFFICIENT_ZTF_WD`: **9,772**
- `FALSE_POSITIVE_OID_BLEND_OR_FAINT_NOISE`: **1,575**
- `CONFIRMED_ECLIPSING_OR_DEEP_DIPPER_WD`: **26**
- `CONFIRMED_ERUPTIVE_OR_IRREGULAR_WD`: **10**
- `CONFIRMED_PERIODIC_VARIABLE_WD`: **8**
