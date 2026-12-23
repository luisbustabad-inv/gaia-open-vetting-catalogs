# Color #14 — Complete All-Sky Audit of Gaia DR3 ML Variable White Dwarf (`WD`) Candidates (`v1.0`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353)) · **License:** CC-BY 4.0 (data, figures, reports) / MIT (code, tests)

Reproducible, unit-tested open-data catalog auditing all **910** all-sky `gaiadr3.vari_classifier_result` (`best_class_name = 'WD'`) candidates across **Gaia DR3** (`+ <=30"` GAVO neighbors; `94` blends/halos, `35` Sirius-like wide binaries), **Gentile Fusillo+21** (`882` exact, `91` SDSS spectra), **Culpan+22 (`52`)** & **Geier+20 (`23`)** hot subdwarfs, **Guidry+21 (`67`)** ZZ Cetis, **AllWISE** (`419`, ESA Gaia TAP `allwise_oid`), **AAVSO VSX** (`772/910 = 84.8%` unvetted `VSX_GAIA_AUTO` auto-copies excluded from ground truth), and unclipped **ZTF DR** (`750/774` `dec > -28°`, dual-regime `RFFT+LS` `120–1800 s` & homoscedastic `120k BLS`, **`0` errors** across all surveys).

## Final 5-Bucket Summary (`N = 910`)
| Bucket | Count | % |
|---|---:|---:|
| `CONFIRMED_OR_STRONG_WD_PULSATOR` | **237** | 26.0% |
| `CONFIRMED_OR_STRONG_WD_BINARY_ROTATOR_OR_CV` | **105** | 11.5% |
| `LUMINOUS_HOT_SUBDWARF_OR_NON_WD_INTERLOPER` | **88** | 9.7% |
| `BLENDED_HALO_OR_UNCONFIRMED_FLAT_FP` | **359** | 39.5% |
| `LOW_ZTF_SOUTHERN_OR_UNRESOLVED_WD_CANDIDATE` | **121** | 13.3% |

**Blind physics-only benchmark (zero VSX / Guidry+21 labels):**
- **`Guidry+21` ZZ Ceti (clean, `n_ZTF ≥ 30`):** **`55/65 (84.6%)`** pulsators (**`64/65 = 98.5%`** any ZTF variability)
- **Independent VSX `ZZ*`:** **`38/54 (70.4%)`** pulsators (**`44/54 = 81.5%`** any ZTF variability)
- **Independent VSX WD Binary / CV / Rotator / `DSCT`:** **`26/31 (83.9%)`** orbital/CV/BLS (**`30/31 = 96.8%`** any ZTF variability)
- **`Geier+20` confirmed hot subdwarfs:** **`23/23 (100.0%)`** rejected as `LUMINOUS_NON_WD`

**Notable discoveries:** **`41`** unvetted coherent `< 30 min` pulsator / ultra-rapid WD candidates (`log₁₀FAP ≤ -6`, clean halo, absent from independent VSX and `Guidry+21`, incl. `6844375121726139520` `7,914 K / 637.7 s` and `4491980748701631616` `11,753 K / 260.2 s`), plus **`4`** Chen+20 `DSCT`-mislabeled periodic white dwarfs.

## Important Note When Reading `color14_ml_wd_master.csv` in Python/pandas
Always read Gaia DR3 `source_id` as `str` and disable default pandas NA parsing:
```python
import pandas as pd

df = pd.read_csv(
    "c014_gaia_ml_wd_vetting/data/processed/color14_ml_wd_master.csv",
    dtype={"source_id": str, "vsx_name": str, "vsx_type": str, "vsx_provenance": str},
    keep_default_na=False,
    na_values=["", "null", "NULL", "nan", "NaN"],
)
```

## Key Files
- Final report: [`reports/c014_final_report.md`](reports/c014_final_report.md)
- Master table (`910` rows): [`data/processed/color14_ml_wd_master.csv`](data/processed/color14_ml_wd_master.csv)
- Figures: [`figures/`](figures/)
- Pipeline & tests: [`src/`](src/), [`tests/test_wd_ml_math.py`](tests/test_wd_ml_math.py)

## Quick Run (Offline Tests)
```bash
pytest c014_gaia_ml_wd_vetting/tests -q
```
