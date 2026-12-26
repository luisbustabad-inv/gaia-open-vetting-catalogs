# Independent ZTF DR & Multi-Survey Vetting of All 9,595 Gaia DR4 Exoplanet Candidates (v1.0)

First Gaia DR4 catalog in the open-vetting series. Audits all **9,595** candidate rows (**9,581** unique hosts; `14` dual-entry hosts) from `gaiadr4.gaia_exoplanet_candidates` (which strictly contains `100%` of `gaiadr4.vari_planetary_transit`, `1,007` rows) joined with `gaiadr4.nss_two_body_orbit`, `gaiadr4.nss_acceleration_astro` / companion masses, `gaiadr4.vari_eclipsing_binary`, `gaiadr3.vari_planetary_transit`, IRSA Gaia `<=30"` neighbor cones (`min_sep = 0.633"`, `0` self-matches), J2000 Harvard VizieR AAVSO VSX (`NA` preserved; `VSX_GAIA_AUTO` excluded from ground truth), and unclipped dual-band SNAD ZTF DR (`3,889` unique hosts with `>=40` epochs, **`0` download errors**) using `ref_epoch = 2017.5`, exact `TCB -> BJD_TDB` and `MJD_UTC -> BJD_TDB` conversions, official Gaia DR3 FLAME/GSP-Phot stellar radii (`7,865` + `1,391` CMD fallback), always-median forced/BLS depths with night-aware odd/even & chromatic errors (`SAT_DEEP_EB` removed), `P/k` submultiple resolution (`50` fixed), **Trap #16** incompatible-period EB / PSF-blend flagging (`5`), **Trap #18** sparse geometric permutation null test (`213/546` sparse `ng <= 4` rejected), and **Trap #19** hidden Gaia DR4 comment/flag vetting (`119` comment-vetoed, incl. `87` hidden `REJECTED` transits, plus `21` unique `vari_eclipsing_binary` overlaps).

## Trap #19 — Hidden Gaia DR4 `REJECTED` / `SB2` Flags
`gaiadr4.vari_planetary_transit` omits the `comments` column present in `gaiadr4.gaia_exoplanet_candidates`, silently hiding `87 / 1,007` (`8.6%`) `REJECTED` transits along with `SB2`/`SPURIOUS` (`Gaia-3` = `HIP 66074`, RV-confirmed planet whose DR3 astrometric orbit is tagged `SPURIOUS` in DR4)/`DIB`/`SIB` flags and `21` unique hosts overlapping `gaiadr4.vari_eclipsing_binary`. See the full guide at https://github.com/luisbustabad-inv/gaia-open-vetting-catalogs/blob/main/SURVEY_TRAPS_GUIDE.md.

## Important Note When Reading CSV Files in Python/pandas
Always read Gaia `source_id` as `str` and disable default pandas NA parsing so classification labels like `"NA"` are preserved intact:
```python
import pandas as pd
df = pd.read_csv(
    "data/processed/color20_dr4_exoplanet_master.csv",
    dtype={"source_id": str, "gaia_candidate_id": str, "vsx_name": str, "vsx_type": str, "vsx_provenance": str},
    keep_default_na=False,
    na_values=["", "null", "NULL", "nan", "NaN"],
)
```

- Author: Bustabad Alonso, Luis (ORCID: 0009-0007-7015-0353)
- License: CC-BY 4.0 (data, figures, report) / MIT (code, tests)
