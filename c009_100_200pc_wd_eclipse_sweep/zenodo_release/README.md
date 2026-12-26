# Color #9 — Unclipped ZTF DR Eclipse & Variability Sweep of 42,231 Gaia DR3 White Dwarfs (100–200 pc, v1.1)

**Author:** Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
**Licenses:** Code (`src/`, `tests/`) under MIT · Data, report & figures under CC-BY 4.0

## Contents

- `data/color9_100_200pc_wd_master.csv`: Complete **42,231-row** vetted 100–200 pc WD catalog.
- `data/color9_confirmed_variables_and_eclipsers.csv`: **132** ultra-clean confirmed active/variable WDs (`100` absent from AAVSO VSX!).
- `data/color9_nonquiet_alerts_summary.csv`: Compact summary of all **9,620** raw non-flat alerts and rejection reasons.
- `reports/color9_final_report.md`: Bilingual scientific report (English Abstract + plain Spanish).
- `figures/fig1–fig4`: 300 dpi classification, CMD, showcase light curves, and forensic trap proofs.
- `src/` & `tests/`: Fully documented, reproducible pipeline and 11 offline unit tests (`pytest`).

## Final 5-Bucket Counts (N = 42,231)

- `QUIET_OR_INSUFFICIENT_ZTF_WD`: **32,611**
- `FALSE_POSITIVE_OID_BLEND_OR_FAINT_NOISE`: **9,488**
- `CONFIRMED_ECLIPSING_OR_DEEP_DIPPER_WD`: **89**
- `CONFIRMED_ERUPTIVE_OR_IRREGULAR_WD`: **38**
- `CONFIRMED_PERIODIC_VARIABLE_WD`: **5**
