# Color #14 — Complete All-Sky Audit of Gaia DR3 ML Variable White Dwarf (`WD`) Candidates (`v1.1`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353)) · **License:** CC-BY 4.0 (data, figures, reports) / MIT (code, tests)

Reproducible, unit-tested open-data catalog auditing all **910** all-sky `gaiadr3.vari_classifier_result` (`best_class_name = 'WD'`) candidates across **Gaia DR3** (`+ <=30"` GAVO neighbors; `94` blends/halos, `35` Sirius-like wide binaries), **Gentile Fusillo+21** (`882` exact, `91` SDSS spectra; `DBV_V777_HER` restricted to confirmed He-atmosphere spectra), **Culpan+22 (`52`)** & **Geier+20 (`23`)** hot subdwarfs, **Guidry+21 (`67`)** ZZ Cetis, **AllWISE** (`419`, ESA Gaia TAP `allwise_oid`), **AAVSO VSX** (`772/910 = 84.8%` unvetted `VSX_GAIA_AUTO` auto-copies excluded from ground truth), and unclipped **ZTF DR** (`750/774` `dec > -28°`, non-overlapping `0.2–48.0 c/d` & `48.05–720.0 c/d` `RFFT+LS` with high-frequency harmonic masking, low-frequency red-noise guard, mandatory Leave-One-Night-Out `log₁₀(FAP) ≤ -6`, and homoscedastic `120k BLS`, **`0` errors** across all surveys).

## Final 5-Bucket Summary (`N = 910`)
| Bucket | Count | % |
|---|---:|---:|
| `CONFIRMED_OR_STRONG_WD_PULSATOR` | **227** | 24.9% |
| `CONFIRMED_OR_STRONG_WD_BINARY_ROTATOR_OR_CV` | **110** | 12.1% |
| `LUMINOUS_HOT_SUBDWARF_OR_NON_WD_INTERLOPER` | **88** | 9.7% |
| `BLENDED_HALO_OR_UNCONFIRMED_FLAT_FP` | **360** | 39.6% |
| `LOW_ZTF_SOUTHERN_OR_UNRESOLVED_WD_CANDIDATE` | **125** | 13.7% |

**Blind physics-only benchmark (zero VSX / Guidry+21 labels):**
- **`Guidry+21` ZZ Ceti (clean, `n_ZTF ≥ 30`):** **`56/65 (86.2%)`** pulsators (`9` coherent `< 30 min` + `47` multi-mode strip variability with `χ²_trim ≥ 2.0`; **`64/65 = 98.5%`** any ZTF variability)
- **Independent VSX `ZZ*`:** **`37/54 (68.5%)`** pulsators (**`44/54 = 81.5%`** any ZTF variability)
- **Independent VSX WD Binary / CV / Rotator / `DSCT`:** **`26/31 (83.9%)`** orbital/CV/BLS/ultra-rapid (**`30/31 = 96.8%`** any ZTF variability)
- **`Geier+20` confirmed hot subdwarfs:** **`23/23 (100.0%)`** rejected as `LUMINOUS_NON_WD`

**Notable discoveries:**
- **`31`** unvetted coherent `< 30 min` **instability-strip WD pulsator candidates** (`28` `DAV_ZZ_CETI` + `3` `DBV_CAND_NO_SPEC`, `log₁₀FAP ≤ -6`, `LONO ≤ -6`, clean halo, absent from independent VSX and `Guidry+21`; led by `4491980748701631616` `11,753 K / 260.2 s`). The 3 `DBV_CAND_NO_SPEC` candidates (`2861452348130844160` at `1389.2 s`, `2724714646854018048` at `280.3 s`, and `1637431649964103040` at `484.4 s`) are **pending spectroscopic confirmation** of a He atmosphere—if DA at `Teff_H ≈ 21.1–23.6 kK`, they lie outside all pulsation strips and would be off-strip rotators or compact binaries (especially `2861452348130844160`, as `1389.2 s` is long for a DBV).
- **`4`** unvetted **ultra-rapid `< 30 min` off-strip WD rotator / compact double-WD candidates** (routed to `CONFIRMED_OR_STRONG_WD_BINARY_ROTATOR_OR_CV`; led by `6844375121726139520` `7,914 K / 637.7 s = 10.6 min`, `3161618477052648192` `7,595 K / 28.9 min`, and hot DC `3302538209462061696` `34,058 K / 29.1 min`).
- **`4`** Chen+20 `DSCT`-mislabeled periodic white dwarfs (`3` clean in `CONFIRMED_OR_STRONG_WD_BINARY_ROTATOR_OR_CV` + `1` [`2043899619620928000`] in `BLENDED_HALO_OR_UNCONFIRMED_FLAT_FP` due to a `G = 11.99` bright star at `19.5"`, Trap #5 halo glare).

**`v1.1` additions:** Added `guidry21_by_subtype` breakdown (`ZZ: 23/24` pulsator-class = `6` coherent + `17` strip multimode; `cZZ: 13/13` = `3` coherent + `10` strip multimode; `V: 19/21`) in `reports/c014_phase2_summary.json` and explicit `c012_reconciliation_note` column in `color14_ml_wd_master.csv` for all `4` off-strip rapid `< 30 min` signals (`6844375121726139520`, `3598424931753893888`, `3161618477052648192`, `3302538209462061696`).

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
