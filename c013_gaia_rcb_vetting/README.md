# Color #13 — Complete All-Sky Audit of Gaia DR3 ML RCB Candidates (`v1.1`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353)) · **License:** CC-BY 4.0 (data, figures, reports) / MIT (code, tests)  
**Zenodo DOI:** [10.5281/zenodo.25565850](https://doi.org/10.5281/zenodo.25565850)

Reproducible, unit-tested open-data catalog auditing all **153** all-sky `gaiadr3.vari_classifier_result` (`best_class_name = 'RCB'`) candidates across **Gaia DR3** (`+ <=30"` neighbors), **AllWISE + 2MASS** (Harvard VizieR `II/328/allwise`), **10.5-year NEOWISE-R** (`149/153` with `>= 4` clean visits at `sep <= 3.0"` per exposure, W2 upper-limit safe, sub-Nyquist LS on `[366, 1000] d`, `0` errors), **ZTF DR** (`61/69` `dec > -28°`, diurnal/rational alias-masked LS, `0` errors), **Tisserand et al. (2020, 2022)**, and **AAVSO VSX** (`0` errors; `11` `VSX_GAIA_AUTO` auto-copies excluded from ground truth).

## Final 5-Bucket Summary (`N = 153`)
| Bucket | Count | % |
|---|---:|---:|
| `CONFIRMED_OR_STRONG_RCB` | **107** | 69.9% |
| `CANDIDATE_DUSTY_DYPER_OR_RVB_NEEDING_SPECTRA` | **19** | 12.4% |
| `PERIODIC_LPV_MIRA_OR_SR_CONTAMINANT` | **13** | 8.5% |
| `TRANSIENT_SN_NOVA_OR_YSO_INTERLOPER` | **9** | 5.9% |
| `DUSTFREE_BLENDED_OR_OPTICAL_ARTIFACT` | **5** | 3.3% |

**Blind physics-only benchmark (zero VSX / Tisserand labels):** **`86/99 (86.9%)`** all independent `RCB` recovery (**`86/98 = 87.8%`** excl. `HH Per`), **`12/12 (100.0%)`** non-LPV impostor rejection, **`8/13 (61.5%)`** Mira/SR/LPV rejection, and **`DYPer / RVB` cousins reported separately** (`4/9` RCB-like vs. `5/9` diverted — spectroscopy required).

**`v1.1` additions:** Added `has_ztf_coverage` (`n_ztf_tot >= 20`) splitting the `8` unvetted strong RCB candidates into **`3` with ZTF coverage** (`2083760150252527104` dual-band `1,038` pts, `4110411314342811776` dual-band `578` pts, `4103018546131501184` `zg`-only `338` pts) and **`5` southern/out-of-footprint (`n_ztf_tot = 0`)**.

## Important Note When Reading `color13_rcb_master.csv` in Python/pandas
AAVSO VSX legitimately uses **`Type = "NA"`** for Fast Classical Novae (`V5667 Sgr` and `V5933 Sgr`). Default `pandas.read_csv()` silently converts `"NA"` into missing `NaN`! Always read the CSV with:
```python
import pandas as pd

df = pd.read_csv(
    "c013_gaia_rcb_vetting/data/processed/color13_rcb_master.csv",
    dtype={"source_id": str, "vsx_name": str, "vsx_type": str, "vsx_provenance": str},
    keep_default_na=False,
    na_values=["", "null", "NULL", "nan", "NaN"],
)
```

## Key Files
- Final report: [`reports/c013_final_report.md`](reports/c013_final_report.md)
- Master table (`153` rows): [`data/processed/color13_rcb_master.csv`](data/processed/color13_rcb_master.csv)
- Figures: [`figures/`](figures/)
- Pipeline & tests: [`src/`](src/), [`tests/test_rcb_vetting_math.py`](tests/test_rcb_vetting_math.py)

## Quick Run (Offline Tests)
```bash
pytest c013_gaia_rcb_vetting/tests -q
```
