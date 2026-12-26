# Clean Census of the Gaia DR3 H-R Diagram Valley and Six Confirmed Deep-Valley Eclipsing Binaries (ZTF) — v1.2

## Overview (English)
This reproducible dataset provides a high-purity census of **312** stars located strictly inside the empirical valley between the Main Sequence (MS) and the White Dwarf (WD) cooling sequence in Gaia DR3 ($d \le 250\text{ pc}$, $\varpi/\sigma_\varpi \ge 15$, $\delta > -28^\circ$, $|b| > 20^\circ$, $G_{\mathrm{BP}} - G_{\mathrm{RP}} \in [0.225, 1.575]$), together with ZTF DR time-series vetting that confirms **6** detached deep-valley eclipsing binaries absent from AAVSO VSX.

### Resumen (Español)
Conjunto reproducible con **312** objetos limpios situados estrictamente en el valle empírico entre la secuencia principal y las enanas blancas en Gaia DR3, junto con el análisis de curvas de luz ZTF que confirma **6** binarias eclipsantes separadas del valle profundo (con firma cromática compatible con pares enana blanca + enana roja, $\Delta g > \Delta r$ cuando ambas bandas muestrean la totalidad; en dos sistemas débiles la banda `zg` cae bajo el límite de detección de ZTF durante la totalidad). Ninguna de las 6 figura en AAVSO VSX, Gaia DR3 `vari_eclipsing_binary`, Chen et al. (2020), ASAS-SN ni ATLAS; tres siguen ausentes de SIMBAD (`2370288276231298432`, `3575967986576126976`, `3752663151587305728`), `2564954125578601472` consta en SIMBAD como `PM*` y en la literatura K2 como binaria de fondo de `EPIC 220448185`, y todas coinciden con detecciones del catálogo ZTF de van Roestel (2026, `10.5281/zenodo.15007293`).

## Version v1.2 Changelog (External Audit Fixes over v1.1)
1. **Monte Carlo estimator & 95% one-sided binomial upper limit:** Added `mc_n_exceed`, `mc_fap_est = (k + 1) / (N + 1)` (`1/501 = 0.0020` for `k = 0`; `5/501 = 0.0100` for `J1014`), and exact Clopper-Pearson one-sided 95% upper bound `mc_fap_ul95_onesided` (`0.00597` for `0/500`; `0.01821` for `4/500` on `J1014`). Note that this fixed-ephemeris circular-concentration `R` Monte Carlo test does not incorporate full look-elsewhere search trials or the separate basal-point core veto.
2. **Geometric consistency-interval nomenclature:** Explicitly labeled `sigma_period_d` (`period_interval_type = GEOMETRIC_ZERO_BASELINE_CONSISTENCY`) as the **half-width of the deterministic zero-baseline consistency interval**, NOT a calibrated Gaussian `1σ` error. All 6 periods agree with van Roestel (2026) within `< 0.10 s` (`J1222` and `J1014` correspond to `2.19` and `1.20` geometric half-widths).
3. **Schema & manifest integrity:** Formatted `vsx_oid` as exact integer strings (`3193354`, no `.0` suffix), documented the single boundary source differing between IRSA 3-decimal rounding (`1.373`) and ESA (`1.3729024`) on `phot_bp_rp_excess_factor`, and added full `MANIFEST_SHA256.txt` + `zenodo_metadata_v1.2.json`.

## Version v1.1 Changelog (Audit & Errata Fixes over v1)
1. **Mid-exposure `BJD_TDB` ephemerides:** Corrected ZTF `mjd` start-of-exposure timestamps by adding `+0.5 * exptime / 86400` (`+15.0 s` for standard 30 s ZTF exposures) prior to barycentric light-travel correction (removing a systematic `-15 s` shift in all `v1` `t0_bjd_tdb` values), and aligned `t0_hjd` to the same cycle near the median eclipse epoch.
2. **Zero-baseline consistency-interval periods & uncertainties:** Replaced the discrete 241/401-point `R(f)` grids with an 80,001-point zero-baseline consistency solver (`minimal_circular_arcs`) yielding `0` baseline points in the eclipse core across all 6 discoveries + control (`SDSS J1548+4057`), honest bracket uncertainties `sigma_period_d`, and cadence-preserving 500-trial Monte Carlo FAP (`data/audit_v1.1_verification.json`).
3. **Clean chromatic depths & schema hygiene:** Computed `delta_g_mag`/`delta_r_mag` strictly on in-eclipse epochs (`y_rel > 0.30`, fixing `delta_g_mag = -0.012` on `3575967986576126976`), qualified the `Δg > Δr` statement for deep totalities below ZTF `zg` detection limit, replaced local Windows `cutout_path` strings with portable `cutout_file` filenames, and added explicit cross-identifications to van Roestel (2026, `10.5281/zenodo.15007293`) and K2 `EPIC 220448185`.

---

## Methodology & Exact Equations
1. **Photometric quality cleaning — Riello et al. (2021, A&A 649, A3, Table 2 & Eq. 18):**
   - Corrected BP/RP excess factor $C^* = C - f(G_{\mathrm{BP}} - G_{\mathrm{RP}})$ with $|C^*| \le 3\sigma_{C^*}(G)$, where $\sigma_{C^*}(G) = 0.0059898 + 8.817481 \times 10^{-12} G^{7.618399}$.
   - Blended transit fractions $< 0.10$ in both BP and RP, and `ipd_frac_multi_peak <= 2`.
2. **Empirical valley boundaries:** Built from clean local Gaia DR3 reference samples (MS $\le 50\text{ pc}$, $N=22,598$ cleaned; WD $\le 100\text{ pc}$, $N=12,496$ cleaned), requiring a $3\sigma_{M_G}$ safety margin inside $M_{G,\mathrm{MS,99.5}}(C) + 0.50\text{ mag}$ and $\min(M_{G,\mathrm{WD,0.5}}(C), M_{G,\mathrm{WD,50}}(C) - 2.5\log_{10} 2) - 0.30\text{ mag}$.
3. **Parallax zero-point note:** Gaia DR3 global parallax zero-point scale $|\varpi_{\mathrm{zp}}| \approx 0.017\text{ mas}$ (Lindegren et al. 2021, A&A 649, A4); sensitivity $|\Delta M_{G,\mathrm{zp}}|$ is tabulated per star.
4. **ZTF light-curve analysis:** Only `catflags == 0` epochs retained with **no faint-outlier clipping** so narrow eclipses are preserved. Periods were detected with Lomb-Scargle + two-regime Box Least Squares (Astropy) and refined in mid-exposure $\mathrm{BJD}_{\mathrm{TDB}}$ (Palomar Observatory) via zero-baseline consistency intervals.

---

## Package Contents
- `data/gold_valley_gaia_dr3_312.csv`: Full 312-source Gold Valley catalog with propagated J2000 coordinates, error bounds, tangential velocities $v_{\mathrm{tan}}$, and crossmatches (AAVSO VSX, Gentile Fusillo et al. 2021, Culpan et al. 2022, Ritter & Kolb).
- `data/confirmed_valley_eclipsers_6.csv`: Vetted parameters (`period_bjd_tdb`, `sigma_period_d`, `period_ci_min_d`, `period_ci_max_d`, `t0_bjd_tdb`, $\Delta g$, $\Delta r$, distinct cycles, MC FAP, baseline veto probability, Gaia neighbor isolation, ZTF frame quality medians, van Roestel 2026 cross-IDs, and cutout filenames) for the 6 confirmed eclipsing binaries.
- `data/valley_boundaries_50pc_100pc.json`: Empirical MS and WD percentile nodes with 95% bootstrap confidence intervals.
- `data/cutflow_phase1.json` & `data/phase2_cutflow.json`: Exact non-truncated cut-flow counts.
- `data/phase2_positive_controls.csv`: Validation benchmark against 5 `KNOWN_VSX` eclipsers in the same sample (4/5 recovered within $<0.002\%$; 5th is dwarf nova IY UMa).
- `data/audit_v1.1_verification.json` & `AUDIT_v1.1.md`: Complete quantitative audit verification (`audit_part_a.py` output + Spanish audit report).
- `figures/`: Diagnostic CMD plots, optical field vetting mosaic (`03_eclipsers_optical_vetting.png`), positive control card, and 4-panel zoomed eclipse cards (`refined_*.png`).
- `code/`: Full Python source code (`src/`), unit tests (`tests/`), and pinned `requirements.txt`.

---

## Key Column Dictionary (`confirmed_valley_eclipsers_6.csv`)
- `source_id`: Gaia DR3 unique source identifier.
- `ra_j2000`, `dec_j2000`: ICRS coordinates propagated from Gaia J2016.0 to J2000.0 (deg).
- `period_bjd_tdb`, `sigma_period_d`, `period_ci_min_d`, `period_ci_max_d`: Midpoint and half-width / bounds of the zero-baseline eclipse consistency interval in mid-exposure $\mathrm{BJD}_{\mathrm{TDB}}$ (days).
- `t0_bjd_tdb`: Mid-exposure primary minimum epoch in $\mathrm{BJD}_{\mathrm{TDB}}$ anchored near median eclipse time (days).
- `duration_pct_of_period`: Full minimal eclipse arc width expressed as percentage of orbital period (`D %`).
- `n_faint_captured`, `n_faint_total`, `n_baseline_in_core`, `n_distinct_eclipse_cycles`: Eclipse points locked in phase core (`n_baseline_in_core == 0` for all 6) and distinct orbital cycles observed.
- `delta_g_mag`, `delta_r_mag`, `n_g_ecl`, `n_r_ecl`: Clean in-eclipse median fade depth and sample size (`y_rel > 0.30`) in `zg` / `zr`.
- `mc_fap_r_only`, `baseline_veto_prob`: 500-trial cadence-preserving Monte Carlo FAP (circular concentration `R`-only) and Poisson probability `(1 - arc_width)^n_base` of 0 baseline contaminants.
- `zg_base_med`, `zg_ecl_med`, `zr_base_med`, `zr_ecl_med`: Observed ZTF `zg`/`zr` baseline and in-eclipse medians (mag).
- `n_neighbors_10arcsec`, `n_neighbors_4arcsec`: Gaia DR3 neighbor counts around J2016.0 position.
- `chi_ecl_med`, `chi_base_med`, `sharp_ecl_med`, `sharp_base_med`: ZTF PSF quality medians inside vs. outside eclipse.
- `vanroestel26_name`, `vanroestel26_period_d`, `vanroestel26_tags`, `vanroestel26_doi`, `other_literature_ref`: Cross-identifications in van Roestel (2026) and prior literature.
- `cutout_survey`, `cutout_file`: Optical cutout survey and portable image filename.

---

## Acknowledgements
- **ESA Gaia:** This work presents results from the European Space Agency (ESA) space mission Gaia (https://www.cosmos.esa.int/gaia), processed by the Gaia Data Processing and Analysis Consortium (DPAC).
- **ZTF / IRSA:** Based on observations obtained with the Samuel Oschin Telescope 48-inch and the 60-inch Telescope at the Palomar Observatory as part of the Zwicky Transient Facility (ZTF) project, served via NASA/IPAC IRSA.
- **CDS / VizieR / SIMBAD:** This research made use of the VizieR catalogue access tool (via official mirror `vizier.idia.ac.za`) and the SIMBAD database, operated at CDS, Strasbourg, France.
- **DESI Legacy Imaging Surveys:** Optical field cutouts (`LS-DR10`) used public data from the DESI Legacy Imaging Surveys (https://www.legacysurvey.org/).
