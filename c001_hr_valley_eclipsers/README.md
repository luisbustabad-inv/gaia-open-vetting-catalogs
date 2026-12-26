# Color #1 — Gaia DR3 H-R Diagram Valley Eclipsers (`v1.2`)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))  
**Zenodo DOI:** Published `v1.1`: [10.5281/zenodo.25329698](https://doi.org/10.5281/zenodo.25329698) (concept: `10.5281/zenodo.25327086`) · `v1.2` ready  
**License:** Code (`src/`, `tests/`) under **MIT** · Catalogs, report & figures under **CC-BY 4.0**

Clean census of **312** photometrically and astrometrically vetted stars inside the empirical valley between the Main Sequence and White Dwarf cooling sequence in Gaia DR3 (`d ≤ 250 pc`, `ϖ/σ_ϖ ≥ 15`, `dec > -28°`, `|b| > 20°`, `BP-RP ∈ [0.225, 1.575]`), isolating **6 confirmed detached deep-valley eclipsing binaries** absent from AAVSO VSX (all 6 crossmatch van Roestel 2026, `10.5281/zenodo.15007293`, with `< 0.10 s` period agreement and `0` baseline contaminants in the eclipse core).

- **`v1.2` highlights (external audit fixes):** Added `MANIFEST_SHA256.txt`, exact integer `vsx_oid` formatting, explicit fixed-ephemeris Monte Carlo estimator `mc_fap_est = (k+1)/(N+1)` + one-sided 95% binomial upper bound `mc_fap_ul95_onesided` (`0.00597` for `0/500`, `0.01821` for `4/500` on `J1014`), clarified that `sigma_period_d` is the half-width of the deterministic **geometric zero-baseline consistency interval** (not a Gaussian `1σ` error), and documented the single boundary star differing between IRSA 3-decimal rounding (`1.373`) and ESA (`1.3729024`) on `phot_bp_rp_excess_factor`.
- **Full phase reports:** [`reports/phase1_report.md`](reports/phase1_report.md) · [`reports/phase2_report.md`](reports/phase2_report.md) · [`reports/audit_report.md`](reports/audit_report.md)
- **Offline unit tests:** `pytest c001_hr_valley_eclipsers/tests -q` (**13 tests**)
