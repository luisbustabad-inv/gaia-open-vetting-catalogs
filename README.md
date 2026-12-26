# Gaia DR3 & DR4 Open-Data Multi-Survey Vetting Catalogs

![Unit Tests](https://github.com/luisbustabad-inv/gaia-open-vetting-catalogs/actions/workflows/tests.yml/badge.svg)

**Author:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353)) · **GitHub:** [@luisbustabad-inv](https://github.com/luisbustabad-inv)

Independent, reproducible, unit-tested open-data astronomy catalogs built with a **"puzzle-color" methodology**: auditing manageable, noisy public or machine-learning astronomical catalogs **one source at a time** across multi-survey archives (**Gaia DR3**, **Gaia DR4**, **ZTF DR**, **DESI Legacy Survey**, **AllWISE / CatWISE2020 / unWISE / NEOWISE-R**, **GALEX**, **AAVSO VSX**, and **Ritter & Kolb**) to turn them into clean, well-documented classification tables ready for reuse by the community.

---

## Catalog Series

| # | Directory | Catalog & Sample | Key Highlights | Zenodo DOI / Status |
|---|---|---|---|---|
| **1** | [`c001_hr_valley_eclipsers/`](c001_hr_valley_eclipsers/) | **Gaia DR3 H-R Valley Eclipsers** (`v1.2`, `N = 312` clean valley stars) | Isolates 312 photometrically & astrometrically clean stars between the Main Sequence and WD cooling track; **6 confirmed deep-valley eclipsing binaries** with unclipped ZTF DR ephemerides; `v1.2`: `MANIFEST_SHA256.txt`, `mc_fap_est = (k+1)/(N+1)` + `mc_fap_ul95_onesided`, deterministic `sigma_period_d` clarified | Published `v1.1`: [10.5281/zenodo.25329698](https://doi.org/10.5281/zenodo.25329698) · `v1.2` ready (concept: `10.5281/zenodo.25327086`) |
| **2** | [`c002_wd_ir/`](c002_wd_ir/) | **100 pc White Dwarf IR Excess Companion Catalog & Cool-Regime Census** (`v1.1`, `N = 456` audited + `22,932` full 100 pc parent / `4,406` cool clean WDs) | Adds LS-DR10 Tractor deblending, Gaia vs. CatWISE2020 proper-motion checks, 10.5-yr NEOWISE-R centroid-drift tests, and ZTF variability on Murillo-Ojeda+26; `v1.1`: complete 18-slice ESA Gaia DR3 100 pc census (`12` `Tier1_Gold_DualBand`, `42/44 = 95.5%` apparent CatWISE `≥4σ` rejected, `489` high-RUWE) | Published `v1.0`: [10.5281/zenodo.25382203](https://doi.org/10.5281/zenodo.25382203) · `v1.1` ready |
| **3** | [`c003_gaia_eb_vetting/`](c003_gaia_eb_vetting/) | **Nearby (`d ≤ 200 pc`) Gaia DR3 Eclipsing Binary Candidates** (`v1.1`, `N = 456`) | **110** exact-period & **75** period-corrected EBs (`4463909564008041472` restored to `0.412449 d`), **28** non-EB/ambiguous variables, **145** flat/blended false positives, and **98** `<30` ZTF epochs; validated against AAVSO VSX & Chen+20 | Published `v1.0`: [10.5281/zenodo.25458152](https://doi.org/10.5281/zenodo.25458152) · `v1.1` ready |
| **4** | [`c004_debris_disk_vetting/`](c004_debris_disk_vetting/) | **Theissen & West (2017) Extreme Mid-IR Excess M-Dwarfs** (`v1.1`, `N = 584`) | **184** clean gold warm-IR candidates, **352** optical/Tractor galaxy or neighbor blends, **23** shifted unWISE *W3* centroids, **8** vanished *W3*/artifacts, **17** giants/outside footprint | Published `v1.0`: [10.5281/zenodo.25482491](https://doi.org/10.5281/zenodo.25482491) · `v1.1` ready |
| **5** | [`c005_highlat_yso_vetting/`](c005_highlat_yso_vetting/) | **High-Galactic-Latitude (\|b\| > 35°) Gaia DR3 ML YSO Candidates** (`v1.1`, `N = 533`) | **11** confirmed disk YSO candidates, **31** periodic rotators/EBs, **233** disk-free elevated irregular/unvetted stars, **206** disk-free multiples/field stars, **52** flat/blended/offset-*W3* FPs | Published `v1.0`: [10.5281/zenodo.25485637](https://doi.org/10.5281/zenodo.25485637) · `v1.1` ready |
| **6** | [`c006_gaia_cv_vetting/`](c006_gaia_cv_vetting/) | **Nearby (`d ≤ 500 pc`) Gaia DR3 ML Cataclysmic Variable Candidates** (`v1.1`, `N = 437`) | **292** confirmed eruptive/state-changing/short-period eclipsing CVs, **87** valley candidates, **88.0%** (`264/300`) strict / **99.7%** (`299/300`) broad recovery (`7` known non-CVs flagged incl. `2` `EA/WD`), proves **`in_qso_candidates`** blue-CV mimic trap (`162/300` CVs flagged!) | Published `v1.0`: [10.5281/zenodo.25495738](https://doi.org/10.5281/zenodo.25495738) · `v1.1` ready |
| **7** | [`c007_gaia_syst_vetting/`](c007_gaia_syst_vetting/) | **Gaia DR3 ML Symbiotic Star Candidates** (`v1.1`, `N = 302`, `dec > -28°`) | **155** confirmed/strong symbiotics (`48` strong + `41` cand on blind 137-ref; `6` Merc+26 spec matches), **63** needing spectroscopy, **55** likely Mira/SR contaminants, **26** flat/blended/insufficient, **3** short-P/hot non-symbiotics | Published `v1.0`: [10.5281/zenodo.25502070](https://doi.org/10.5281/zenodo.25502070) · `v1.1` ready |
| **8** | [`c008_100pc_wd_eclipse_sweep/`](c008_100pc_wd_eclipse_sweep/) | **100 pc Gaia DR3 White Dwarf Unclipped ZTF DR Sweep** (`v1.1`, `N = 14,350`) | **0** errors (`+2,959` WDs from `c002 v1.1`; `6,103` in `3σ` shell); kills **97.7%** (`2,405/2,461`) via 5 ZTF traps (incl. **68 Sirius-like wide-binary halos ≤30″**); **32** dippers, **14** eruptive/CV (`NSV 25966`, `5135133886317601280`), **10** periodic WDs (`MS Peg = 0.173667 d` unaliased, `GH Leo`, `BV Cet`, `ZTF J014635.73+491443.0`) | Published `v1.0`: [10.5281/zenodo.25522074](https://doi.org/10.5281/zenodo.25522074) · `v1.1` ready |
| **9** | [`c009_100_200pc_wd_eclipse_sweep/`](c009_100_200pc_wd_eclipse_sweep/) | **100–200 pc Gaia DR3 White Dwarf Unclipped ZTF DR Sweep** (`v1.1`, `N = 42,231`; **`56,581` w/ Color #8 `v1.1`**) | **0** errors; kills **98.6%** (`9,488/9,620`) via **6 ZTF traps** (**187** glints + **152** Sirius-like wide binaries); `v1.1`: `553/553` `brightest_halo_sid` repaired + `RAYLEIGH_NARROW_CORE_MC` (`ZTF J221226.96+534750.7 = 0.05833902 d`); **132** clean WDs (**100 unlisted**) | Published `v1.0`: [10.5281/zenodo.25522086](https://doi.org/10.5281/zenodo.25522086) · `v1.1` ready |
| **10** | [`c010_gaia_agn_interlopers/`](c010_gaia_agn_interlopers/) | **Gaia DR3 Variable AGN Astrometric Interlopers** (`v1.1`, `N = 2,279` finite `≥3σ`) | **0** ZTF errors; drops **224** PostgreSQL `NaN >= 3.0`; **51.6%** (`1,177/2,279`) `≤30″` blends/halos; `v1.1`: exact integer `desi_targetid`/`ls_id`, 2D covariance `Q = μᵀ C⁻¹ μ`, `2534988314843345536` (`QSOC z=5.45` vs. `DESI z=1.569`, `0.131″`), DESI Wilson CIs (`81.8%` acc, `83.3%` prec, `26.3%` e2e recall) | Published `v1.0`: [10.5281/zenodo.25522091](https://doi.org/10.5281/zenodo.25522091) · `v1.1` ready |
| **11** | [`c011_gaia_compact_companions/`](c011_gaia_compact_companions/) | **Gaia DR3 Compact Companion Candidates (`I/358/vcc`)** (`v1.0`, `N = 3,178` ZTF-visible of `6,306` all-sky) | **0** ZTF errors; **177** clean ellipsoidal compact-companion candidates (**168** absent from indep. VSX: `1` not in VSX + `167` Gaia auto-copies), **1,144** `EW/EA/EB` eclipsers, **141** pulsators/rotators, **1,583** blends/halos/aliases/FPs (**301** diurnal/rational aliases incl. `10/3 c/d`), **133** unresolved; **80.27%** (`1,330/1,657`) blind VSX contaminant rejection | Published: [10.5281/zenodo.25558480](https://doi.org/10.5281/zenodo.25558480) |
| **12** | [`c012_wd_ultrashort_bls_sweep/`](c012_wd_ultrashort_bls_sweep/) | **0–200 pc WD Blind Sub-Day & Ultra-Short BLS/RFFT/LS Sweep** (`v1.0`, `N = 48,487` cached `n ≥ 60` WDs from C8+C9) | 100% local 3-engine search w/ real `pmra, pmdec` (**0** dropped); **`7/8`** controls recovered (`6` exact + `MGAB-V3780` `3×`; `WD 1856+534 b` outside `≤ 1 d` gate); **48** strong sub-day eclipsers (`P ≤ 1 d, n_in ≥ 4` dual-band), **201** candidate transits/eclipsers, **25** ironclad Baluev `FAP < 10⁻⁶` short-period pulsators/rotators (**162** rescued from prior `QUIET`, **249/274** absent from indep. VSX, incl. **G 49-7** `36.5 pc / 63.06 min` & **5 more unpublished WDs** in [VSX dossier](c012_wd_ultrashort_bls_sweep/reports/VSX_SUBMISSION_C012_6WDS.md)); kills **5,046** FPs | Published: [10.5281/zenodo.25558495](https://doi.org/10.5281/zenodo.25558495) |
| **13** | [`c013_gaia_rcb_vetting/`](c013_gaia_rcb_vetting/) | **All-Sky Gaia DR3 ML R Coronae Borealis (`RCB`) Candidates** (`v1.0`, `N = 153`: `130` Gal, `21` LMC, `2` SMC) | `0` NEOWISE/ZTF/VSX errors (`sep ≤ 3.0″`, sub-Nyquist `[366, 1000] d` LS, W2 UL-safe, ZTF alias-masked); **107** confirmed/strong RCBs, **19** dusty DYPer/RVB/spectra (incl. `HH Per` `M_G=+3.76`, `5255601809101588096` eruptive decay), **13** Miras/SR/LPVs, **9** transients (`SN II`, `SN Ib`, `V2944/V2949 Oph`, `V5667/V5933 Sgr`), **5** dust-free (`J082415` 2014 5-mag dip, `4171909821491719680`); blind **`87.8%` (`86/98`)** RCB recovery & **`100%` (`12/12`)** non-LPV rejection; **`pandas` `"NA"` → `NaN` trap** | Published: [10.5281/zenodo.25565850](https://doi.org/10.5281/zenodo.25565850) (concept: `10.5281/zenodo.25565849`) |
| **14** | [`c014_gaia_ml_wd_vetting/`](c014_gaia_ml_wd_vetting/) | **All-Sky Gaia DR3 ML Variable White Dwarf (`WD`) Candidates** (`v1.0`, `N = 910`) | `0` errors across all surveys (`750/774` ZTF DR non-overlapping `0.2–48` / `48.05–720 c/d` `RFFT+LS`, harmonic mask, `LONO ≤ -6`, & `120k BLS`); **`772/910` (84.8%) `VSX_GAIA_AUTO`**; **227** WD pulsators (**31** unvetted `<30 min` strip pulsators, incl. `4491980748701631616` `260.2 s` & `2861452348130844160` `DBV-cand` pending spectra), **110** binaries/rotators/CVs (**4** ultra-rapid off-strip incl. `6844375121726139520` `637.7 s` + **3** clean Chen+20 `'DSCT'` WDs; 4th halo-blended), **88** hot sd/non-WD (**`23/23` Geier+20 rejected**), **360** blended/halo/flat FPs, **125** low-ZTF/unresolved; blind **`86.2%` (`56/65`)** Guidry+21 (`9` coh + `47` strip; **`98.5%`** any var!) | Published: [10.5281/zenodo.25568795](https://doi.org/10.5281/zenodo.25568795) (concept: `10.5281/zenodo.25568794`) |
| **15** | [`c015_wd_exoplanet_transit_sweep/`](c015_wd_exoplanet_transit_sweep/) | **0–200 pc WD Blind `1.025–30 d` Exoplanet Transit & Rotator Sweep** (`v1.1`, `N = 48,487` cached `n ≥ 60` WDs from C8+C9) | 3-engine homoscedastic sweep (`6.05 h` on 48 cores, `0` errors) + **Trap #18** exact 200-trial null test (`182/966` rejected, med. `p_chance = 0.893`; `Gold`/`Silver` retired): **0** strong (`p ≤ 0.02`), **5** candidate transits/dippers (`p ≤ 0.05`, all `NOT_IN_VSX`), **24** candidate `1–15 d` magnetic WD rotators (`LONO ≤ -15`, `5` weak demoted, `21` `c008`/`c009` verdicts reconciled), **`28/29`** unlisted; kills **6,629** FPs (**146/357** `1.0726 d` lunar beats + widened `±0.0065 c/d` wings + **407** flat-core vetoes); `WD 1856+534 b` SNAD ZTF audit (`max Δmag = 0.035`) | Published `v1.0`: [10.5281/zenodo.25595970](https://doi.org/10.5281/zenodo.25595970) · `v1.1` ready (concept: `10.5281/zenodo.25595969`) |
| **16** | [`c016_hotsd_compact_binaries/`](c016_hotsd_compact_binaries/) | **Confirmed Hot Subdwarfs (`sdB/sdOB/sdO`) Multi-Engine & GW-Progenitor Audit** (`v1.1`, `N = 5,226` ZTF-visible Culpan+22 `knownhsd`) | `0` ZTF errors (`4,963` curves, `3` engines `120 s–30 d`, `±1/±2 c/d` alias resolution, `2P ≤ 3 d`, `BLS P/k`, `P ≤ 1 d` refl. cap, `A₂ ≥ 1.25 A₁`, `[120, 1650] s` p-mode range): **5** pure ellipsoidal `sdB+WD` (**all 5 `< 13.8 Gyr`** GW mergers; `0` `HW Vir`/refl. flagged), **92** `HW Vir`/`2×`/ambig. (`SDSS J1031`)/refl. (`5` Culpan `sdB+WD` reconciled `M2 = 0.55 M☉`, `KPD 2215`/`HZ 22`/`LAMOST J0724`/`J282`/`PG 1039` exact `1×`!), **69** `sdBV`/rotators (`HS 0702+6043` `457.3 s` vs `363 s` dom.), **1,029** rejected (**169 Trap #15**, `7` PN, `FBS 1148` mimic); **110** `BJD_TDB` targets; **`42/49` (`85.7%`) exact `1×` VSX periods!** | Published `v1.0`: [10.5281/zenodo.25600141](https://doi.org/10.5281/zenodo.25600141) · `v1.1` ready (concept: `10.5281/zenodo.25600140`) |
| **17** | [`c017_gaia_sb1_dark_companions/`](c017_gaia_sb1_dark_companions/) | **High-`f(M)` Gaia DR3 `SB1`/`SB1C` Dark-Companion Audit** (`v1.0`, `N = 7,458` ZTF-visible, `f(M) ≥ 0.15 M☉`) | `0` ZTF errors (`7,458` cached, `5,354` curves, `7,458` exact GAVO `≤30″` & ESA/VizieR `paramp`); **13** dormant `BH/NS/WD` candidates (**10** unlisted in indep. VSX, **8** FLAME-verified, **7** strictly ruling out a *single* MS companion at RVS `860 nm`, w/ inner `MS+MS` triple caveat), **1,341** eclipsing/luminous (**121** LB-1/HR 6819 RVS `860 nm` glare-vetoed giants), **117** hierarchical/astrometric triples (**Trap #16**: `113` ZTF-period conflicts, `4` high-`RUWE`), **1,624** spurious/aliases/blends (`12` period aliases), **4,363** saturated/low-ZTF; blind **`19/19` (`100.0%`)** `EA` & **`30/32` (`93.8%`)** `EA/EB/EW/E` excluded | Published: [10.5281/zenodo.25604419](https://doi.org/10.5281/zenodo.25604419) (concept: `10.5281/zenodo.25604418`) |
| **18** | [`c018_wd_200_400pc_megasweep/`](c018_wd_200_400pc_megasweep/) | **Unified 4-Engine `2 min–30 d` Mega-Sweep of 200–400 pc Gaia DR3 WDs** (`v1.0`, `N = 58,109` disjoint GF21 WDs) | `0` ZTF errors (`54,802` w/ `≥40` epochs, `7,017` SDSS `specClass`, `6.74 h` on 36 cores); **106** sub-day eclipsers/LISA (**41** non-eruptive `<13.8 Gyr` hyp. `WD+0.50 M☉ WD`, `t_GW = NaN` for CVs; `P/k` fixes `MGAB-V1236` & `CSS06653`), **8** `1.025–30 d` transits/debris dippers (`2` **Trap #18** `0/200` transits `4502791280167836416` & `4609266096415573120` + **`6` unlisted debris dippers** + blind `ZTF22aanygxe`), **164** pulsators/rotators/CVs (`211/278` unlisted in indep. VSX); kills **9,003** FPs (**165 Trap #17** + **12 Trap #18** chance dip alignments, median `p_chance = 51.5%`); blind **`23/31` (`74.2%`)** `EA/EB/EW/E` | Published: [10.5281/zenodo.25626130](https://doi.org/10.5281/zenodo.25626130) (concept: `10.5281/zenodo.25626129`) |
| **19** | [`c019_hotsd_candidates_megasweep/`](c019_hotsd_candidates_megasweep/) | **Unified 4-Engine `2 min–30 d` Mega-Sweep of Culpan+22 `hotsd` Candidates** (`v1.0`, `N = 26,955` disjoint from `c016`) | `0` ZTF errors (`25,395` w/ `≥40` epochs, verified `61,585 → 31,106 → -4,151 → 26,955`, `0` self-matches; `roche_2x` removed); **3** B1 GW cands (`4470568614447387776` `72.14 m` detached `τ_GW = 62.6 Myr`, **`ZTF J2228+4949`** `28.56 m` `IBWD` `1.167 mHz`, `NADA-V123` `108.72 m` `IBWD:` w/ `10.4σ` odd/even; `τ_GW = NaN` for `IBWD`/`IBWD:`), **242** `HW Vir`/eclipsers/refl. `≤ 1 d`, **146** `sdBV`/rotators; **`391` clean (`320` unlisted; `0` known CVs/classical *after post-bench VSX hygiene*, `125` lack `plx S/N ≥ 2` `M_G`)**; **`56/66` (`84.8%`) exact `1×` periods** (`CzeV1431`, `VSSP J220820` `1.1197 d`, `WISE J1529` fixed); **`12/24` Trap #18** (`med. 2.3%`) | Draft ready for Zenodo (`v1.0`) |
| **20** | [`c020_dr4_exoplanet_transit_vetting/`](c020_dr4_exoplanet_transit_vetting/) | **First Gaia DR4 Catalog — Exoplanet Candidates (`gaia_exoplanet_candidates`)** (`v1.0`, `N = 9,595` rows / `9,581` unique hosts) | `0` ZTF/IRSA errors (`3,889` w/ `≥40` epochs, `7,865` FLAME/GSP-Phot radii + `1,391` CMD, always-median forced/BLS depths, `SAT_DEEP_EB` removed, `ref_epoch=2017.5`, `TCB→BJD_TDB`); **Trap #19**: `vari_planetary_transit` hides **`87/1,007`** `REJECTED` + **`32`** `SB2`/`SPURIOUS` (incl. `Gaia-3` RV planet w/ DR4 `SPURIOUS` orbit) + **`21`** `vari_eb`; **62** ZTF-detected `TROI`s (`0` `ASOI`/`RVOI` in B1! `34` strong `≤1.8 R_J`, `26` unlisted `NOT_IN_VSX`, **`Gaia-1`** `16.47` vs `17.31 mmag`, **`TOI-5661 b`** `2× P_Gaia` rescued!); B2 quiet orbits: **`21`** `≤13 M_Jup`, **`45`** `13–84 M_Jup`; **`9`** Trap #16 EBs/PSF blends, **`179/664`** Trap #18 (`ng≤4`), **`46`** `P/k`; **`32/32` (`100%`)** known `TROI` non-EB, **`5/10`** VSX EBs (small `N`) | Draft ready for Zenodo (`v1.0`) |
| **21** | [`c021_dr4_bh_candidates_vetting/`](c021_dr4_bh_candidates_vetting/) | **All-Sky Audit of All 126 Gaia DR4 Black Hole Candidate Orbits (`bh_two_body_orbit`)** (`v1.0`, `N = 126`: `26` L1, `29` L2, `71` L3) | `0` NEOWISE-R (`126/126`, `55,233` frames) & ZTF DR (`76/76`) errors (`ref_epoch = 2017.5`, `min_sep = 1.371″`, UTF-8/`'³ Cas'` repaired); **12** ZTF+IR & **18** South/bright IR vetted dormant BHs (`25/26` L1 incl. `Gaia-BH1/2/3`, `BH4` `1.88 d`, `BH21` `WD+BH`, `BH6/10` `sdB+BH` + `5` L2), **12** glare/NaN/mass-gap (`Gaia-BHOI-099` M-dwarf `1.97 M☉`), **12** LPV/EB/RVB impostors (**`Gaia-BH15`** `37.4 M☉` LPV, **`Gaia-BHOI-109`** `ΔW1=1.06 mag, 726.8 d, R²=0.817`, **`FY Car`** `RVB`), **72** refuted/extreme-`e` (`71/71` L3 + `Gaia-BHOI-027` `e=0.990`; `17/71` indep. corroborated) | Draft ready for Zenodo (`v1.0`) |

> **Machine-readable index:** See [`catalogs_index.json`](catalogs_index.json) for structured metadata (`color`, `directory`, `version`, `sample_size`, `status`, `zenodo_doi`, `unit_tests`) across all 21 catalogs.

---

## Empirical Survey Traps & Anti-Artifact Recipes

Across all **172,527 unique audited stars** (**173,636** primary star-catalog audits across `c001`–`c011`, `c013`, `c014`, and `c016`–`c021`, plus `c002 v1.1`'s full `22,932`-WD 100 pc parent / `4,406` cool clean WDs and **`48,487`** WDs deepened with 3-engine ultra-short BLS/RFFT/LS in `c012` and `1.025–30 d` exoplanet/long-period searches in `c015`), we documented and unit-tested **20 recurring systematic traps** that silently inject 20%–98.6% false positives (or silent ID/label/signal loss) into public **Gaia DR3**, **Gaia DR4**, **ZTF DR**, **DESI DR1**, **WISE**, and **AAVSO VSX** pipelines. **Full guide with formulas, Python/SQL snippets, and forensic figures:** [**`SURVEY_TRAPS_GUIDE.md`**](SURVEY_TRAPS_GUIDE.md).

| Trap | Survey(s) | Measured Impact | Quick Fix |
|---|---|---|---|
| **Heteroscedastic faint-limit bias (`G ≥ 19`)** | ZTF DR | **4,610** fake bright alerts (`292` C8 + `4,318` C9) | Floor bright-side error with `max(raw_err, med_err)` + `χ²ᵣ ≥ 3.0` |
| **1-frame glints / asteroids / cosmic rays** | ZTF DR | **187** fake outbursts in C9 (`3414633145035091072`: `98.6 → 1.94`) | Gate on trimmed `χ²ₜᵣᵢₘ ≥ 3.0` (`n_trim = 2`) |
| **Multi-`OID` zero-point offsets (`0.15–0.82 mag`)** | ZTF DR | **248** false alerts (`74` C8 + `174` C9) | Per-`(filtercode, oid)` quiescent median alignment |
| **Single-band glitches & 1/2-d beat aliases** | ZTF DR | **4,003** mismatch alerts (`790` C8 + `3,213` C9) | Dual-band check allowing `1/2 d` sidereal beat aliases + fine-grid LS (`MS Peg` `v1.1` fixed!) |
| **PSF blends (`≤ 6″`) & Sirius-like halos (`6″–30″`)** | Gaia DR3 + ZTF DR | **765** alerts killed (**220** physical wide binaries!) | Query Gaia DR3 neighbors to `30″` (`sep`, `ΔG`, parallax match) |
| **Unclipped photometry vs. `< 5σ` noise** | ZTF DR | **1,152** `< 5σ` noise + **527** low-sig alerts (C8 + C9) | Never sigma-clip `catflags == 0`; enforce explicit dual-band `5σ` |
| **`in_qso_candidates` blue-CV mimic trap** | Gaia DR3 | **162 / 300 (54.0%)** of confirmed CVs flagged as QSOs! | Never drop CVs/WDs solely on `in_qso_candidates` |
| **Silent TAP truncation (`8,193` rows) & VSX auto-copies** | Gaia TAP + VSX | `c002`: `22,932` full 100 pc / `c008`: `14,350`; `c009`: `42,231`; **97.0%** VSX YSO auto-copies (C5) | Slice TAP + assert `len(df) == COUNT(*)`; split `"Gaia DR3 ..."` VSX rows |
| **`WISE W3` (`12 µm`) blends & shifted centroids** | WISE / Legacy | **352 / 584 (60.3%)** TW17 blends + **23 (3.9%)** shifted `W3` | LS Tractor deblending + epoch-2010.4 `unWISE W3` centroid (`> 2.0″`, `> 4σ`) |
| **PostgreSQL `NaN >= 3.0`, blazar PM & `redrock` QSO** | NOIRLab TAP + Gaia + DESI | **224** `NaN` rows (C10); **`MRK 501` `13.2σ` PM**; **141 pc WD** (`QSOC z=5.45` / `DESI z=1.57`, `0.131″`) | Bound SQL `< 1e9`, `Q = μᵀ C⁻¹ μ`, `RUWE < 1.4`, cross-check `M_G` & `plx/pm` vs. `redrock` |
| **`iterrows()` / `float64` rounding of 19-digit `source_id`** | Python / pandas (Gaia DR3) | Caught pre-run in C11 (**54%** missed joins, **1,664** self-matches); primary & secondary IDs repaired across `c001`–`c010` (`v1.1`/`v1.2`) | Parse IDs strictly as Python `int`/strings, never `iterrows()` on numeric DataFrames |
| **`1/magerr²` deep-eclipse crushing & rational aliases** | ZTF DR + BLS / FFT | `CSS J1411` `SNR 29 → 156`, `ZTF J0038` `29 → 106` (C12); **7/8** controls; kills `1/6 f_sid` & `10/3 c/d` aliases | Homoscedastic `med_dy` + Baluev `log10(FAP) < -6` + `P ≤ 1 d` & `n_in ≥ 4` + rational/lunar alias mask |
| **`pandas.read_csv` `"NA"` → `NaN` Classical Nova trap** | Python / pandas + AAVSO VSX | Silently erased **`V5667 Sgr`** & **`V5933 Sgr`** (`Type = "NA"`, Fast Classical Nova) in C13 | Always pass `keep_default_na=False, na_values=["", "null", "NULL", "nan", "NaN"]` on VSX tables |
| **Fortnightly lunar beat (`1.0726 d`) & sparse-BLS flat-core contradiction** | ZTF DR + LS / BLS | **`146 / 357` (40.9%)** dual-band LS hits piled at `f = 1 - 2/P_syn = 0.9323 c/d`; **`415`** flat-core contradictions vetoed (C15) | Mask `1 - k/P_syn` (`k=1..4`) & `p/q` (`q≤5`) + veto `y < max(0.10, 0.25*dep)` inside `±0.30 × dur` core |
| **Lunar-diurnal beat forest (`k ± m/P_syn`, `0.508 d` & `0.964 d`)** | ZTF DR + LS | **`169`** dual-band bright-moon artifacts killed in C16 `v1.1` (`LONO log₁₀FAP = -50 to -94` at `2 - 1/P_syn` & `f_sid + 1/P_syn`!) | Extend lunar alias mask to **both `+` and `-`** (`k=1..10, m=1..2`, plus `k=1, m=3..4`) + veto `48–50 c/d` sidebands |
| **Hierarchical triples, RVS aliases & LB-1/HR 6819 giant glare (`860 nm`)** | Gaia DR3 `SB1` + ZTF DR | **`113`** incompatible-period triples, **`12`** period aliases, **`4`** high-`RUWE` triples & **`121`** `F₂,MS/F₁(860 nm) < 0.50` giant-glare impostors vetoed in C17 | Cross-match `P_Gaia` vs. blind ZTF `P`, gate high `RUWE`/tiny wobble, require Planck `860 nm` `F₂,MS/F₁ ≥ 0.50` on evolved hosts, and note inner `MS+MS` triple caveat |
| **Inverted-duty-cycle BLS & `85 s` dither dead-pixel dropouts** | ZTF DR + BLS | **`165`** fake boxes/dropouts vetoed in C18 (`23/31 = 74.2%` VSX) + **`55`** in C19 | Gate `dur/P ≤ 0.20`, `n_in/n_ztf ≤ 0.25`, `near_dip4_frac ≥ 0.50`, and reject `5σ` dips reverting `< 4 min` later |
| **Sparse multi-night look-elsewhere chance alignment (`1–30 d` Dip-Pair BLS)** | ZTF DR + BLS | **`182 / 966`** C15 `v1.1` hits (med. **`89.3%`**) + **`12 / 14`** C18 hits (med. **`51.5%`**) + **`12 / 24`** C19 hits (med. **`2.3%`**) + **`179 / 664`** C20 (`ng ≤ 4`) hits rejected | Exact zero-flat-core geometric permutation null test over `max(n_dip4_nights, n_nights_obs)` real nights (`p_chance ≤ 0.05` on sparse `ng ≤ 4`) |
| **Hidden `REJECTED`/`SB2` flags absent from `gaiadr4.vari_planetary_transit` & `vari_eb` overlap** | Gaia DR4 | **`87 / 1,007` (`8.6%`) `REJECTED`** transits hidden + **`32`** `SB2`/`SPURIOUS` (incl. `Gaia-3`)/`DIB`/`SIB` + **`21`** `vari_eb` overlaps (C20) | Always join `gaiadr4.gaia_exoplanet_candidates.comments` + `gaiadr4.vari_eclipsing_binary`, use `ref_epoch = 2017.5`, `mmag`, `TCB→BJD_TDB` |
| **Unrefuted LPV/supergiant-glare/`e → 0.99` impostors, negative `fluxratio` & UTF-8/`³ Cas`** | Gaia DR4 + NEOWISE-R | **`12`** impostors (**`Gaia-BH15`** LPV, **`Gaia-BHOI-109`** `ΔW1=1.06 mag`), **`12`** glare/NaN/mass-gap & **`1`** `e=0.990` in `55` unrefuted BH orbits (C21) | Decode TAP bytes as UTF-8, repair `'³ Cas'`, keep negative `fluxratio` noise, cross-check NEOWISE-R `[366,1000] d` & `585/860 nm` glare |

---

## Repository Structure

```text
.
├── SURVEY_TRAPS_GUIDE.md              # Standalone guide to all 20 empirical cross-survey traps
├── c001_hr_valley_eclipsers/        # Color #1: Gaia DR3 H-R valley eclipsers (13 tests)
├── c002_wd_ir/                      # Color #2: 100 pc WD IR excess (8 tests)
├── c003_gaia_eb_vetting/            # Color #3: d <= 200 pc Gaia DR3 EBs (12 tests)
├── c004_debris_disk_vetting/        # Color #4: TW17 extreme mid-IR M-dwarfs (19 tests)
├── c005_highlat_yso_vetting/        # Color #5: |b| > 35 deg Gaia DR3 ML YSOs (19 tests)
├── c006_gaia_cv_vetting/            # Color #6: d <= 500 pc Gaia DR3 ML CVs (14 tests)
├── c007_gaia_syst_vetting/          # Color #7: Gaia DR3 ML symbiotic stars (11 tests)
├── c008_100pc_wd_eclipse_sweep/     # Color #8: 0-100 pc WD ZTF sweep (14 tests)
├── c009_100_200pc_wd_eclipse_sweep/ # Color #9: 100-200 pc WD ZTF sweep (11 tests)
├── c010_gaia_agn_interlopers/      # Color #10: Gaia DR3 variable AGN interlopers (18 tests)
├── c011_gaia_compact_companions/    # Color #11: Gaia DR3 compact companions I/358/vcc (19 tests)
├── c012_wd_ultrashort_bls_sweep/    # Color #12: 48,487 WD ultra-short BLS/RFFT/LS (24 tests)
├── c013_gaia_rcb_vetting/           # Color #13: 153 all-sky Gaia DR3 ML RCBs (18 tests)
├── c014_gaia_ml_wd_vetting/         # Color #14: 910 all-sky Gaia DR3 ML WDs (23 tests)
├── c015_wd_exoplanet_transit_sweep/ # Color #15: 48,487 WD 1.025-30 d exoplanet/long-P (20 tests)
├── c016_hotsd_compact_binaries/     # Color #16: 5,226 confirmed hot subdwarfs (sdB/sdO, 27 tests)
├── c017_gaia_sb1_dark_companions/   # Color #17: 7,458 high-f(M) Gaia DR3 SB1/SB1C (25 tests)
├── c018_wd_200_400pc_megasweep/       # Color #18: 58,109 200-400 pc WDs, 2 min-30 d (37 tests)
├── c019_hotsd_candidates_megasweep/   # Color #19: 26,955 Culpan+22 hotsd cands, 2 min-30 d (37 tests)
├── c020_dr4_exoplanet_transit_vetting/# Color #20: 9,595 Gaia DR4 exoplanet cands (30 tests)
├── c021_dr4_bh_candidates_vetting/    # Color #21: 126 Gaia DR4 BH candidate orbits (25 tests)
├── pytest.ini                         # Discovers all 424 offline unit tests across 21 colors
├── catalogs_index.json                # Machine-readable catalog series index (JSON)
├── CITATION.cff                 # Standard software citation metadata
├── CONTRIBUTING.md              # Contribution & offline test guidelines (EN/ES)
├── LICENSE                      # MIT License (code)
├── LICENSE-DATA                 # CC-BY 4.0 License (catalogs, reports, figures)
├── pyproject.toml               # Cross-platform project & optional dependencies
└── requirements.txt             # Pinned Windows environment snapshot
```

> **Note on data files:** Raw survey download caches (`data/raw/`), large intermediate/full parent tables (`c002_wd_ir/data/processed/master_100pc_wds.csv`, `c009_100_200pc_wd_eclipse_sweep/data/processed/color9_100_200pc_wd_master.csv`), and release `.zip` archives are excluded from Git via [`.gitignore`](.gitignore). Every processed summary catalog, figure, report, and reproducible pipeline script is included here; full archival snapshots are hosted on Zenodo.

---

## Quickstart & Running Unit Tests

All **424 mathematical and classification unit tests** across all 21 catalogs run completely offline:

```bash
python -m venv .venv
# Linux/macOS: source .venv/bin/activate
# Windows PowerShell: .venv\Scripts\Activate.ps1

pip install pytest numpy scipy pandas astropy
pytest -q
```

To re-run a catalog's data-fetching or figure-generation pipeline (`step1`–`step4`), also install `astroquery`, `pyvo`, `matplotlib`, `requests`, and `pillow`. Each `upload_to_zenodo.py` script expects a temporary `ZENODO_TOKEN` environment variable and is never invoked with stored credentials.

---

## Licensing

- **Source code** (`src/`, `tests/`, scripts): [MIT License](LICENSE) — © 2026 Luis Bustabad Alonso.
- **Published catalogs, tables, reports, and figures** (also archived on Zenodo): [**CC-BY 4.0**](LICENSE-DATA).

---

## Citation

See [`CITATION.cff`](CITATION.cff) for software citation metadata, or cite the individual Zenodo dataset DOI from the table above.

---

## Community & Requests

Have a noisy catalog you'd like vetted next, or spectroscopic follow-up on one of the candidates? Open a GitHub **Issue** using the templates (`Propose a Catalog / Color` or `Object Feedback / Spectroscopy Update`) — in English or Spanish. See [`CONTRIBUTING.md`](CONTRIBUTING.md) for guidelines and test setup. If enabled on the repository, **Discussions** can also be used for open questions and ideas.

---

## Resumen en Español

Este repositorio reúne una serie de **21 catálogos abiertos, independientes y reproducibles** que revisan **estrella por estrella** listados públicos o automáticos de **Gaia DR3**, **Gaia DR4** y otros sondeos (**ZTF DR**, **DESI DR1**, **DESI Legacy Survey**, **WISE / unWISE / NEOWISE-R**, **GALEX**, **AAVSO VSX**, **GF21**, **Culpan+22**, **Geier+20**, **Guidry+21**, **Tisserand+20/22**, **Akras+19**, **Belczynski+00** y **Ritter & Kolb**), ordenándolos en etiquetas claras y fáciles de reutilizar por otros investigadores y aficionados.

- **Guía de trampas sistemáticas:** [`SURVEY_TRAPS_GUIDE.md`](SURVEY_TRAPS_GUIDE.md) recopila y cuantifica las **20 trampas reales** detectadas en **Gaia DR3**, **Gaia DR4**, **ZTF DR**, **DESI DR1**, **WISE / Legacy Survey**, **AAVSO VSX**, `pandas` (`float64` y `"NA"` → `NaN`), ponderación `1/magerr²` en BLS, batidos lunares (`1.0726 d`, `0.508 d`, `0.964 d`), triples jerárquicas / deslumbramiento de gigantes en banda RVS `860 nm` en `SB1`, ciclos de trabajo invertidos en `BLS` / *dropouts* de *dithering* a `85 s`, alineaciones por azar multi-noche en `BLS` disperso `1–30 d`, banderas `REJECTED`/`SB2`/`SPURIOUS` ocultas en `gaiadr4.vari_planetary_transit` e impostores LPV/supergigantes/`e → 0,99` + codificación UTF-8/`³ Cas` en `gaiadr4.bh_two_body_orbit` (con fórmulas, fragmentos de código y figuras forenses).
- El código está bajo licencia **MIT** y las tablas, informes y figuras bajo **CC-BY 4.0**.
- Las **424 pruebas unitarias** se ejecutan sin conexión con `pytest -q` (y se verifican automáticamente en GitHub Actions).
- Las cachés crudas (`data/raw/`) y los `.zip` de Zenodo no se suben a Git para mantener el repositorio ligero; las versiones definitivas con DOI están archivadas en Zenodo.
