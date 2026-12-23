# Dossier AAVSO VSX — 6 Enanas Blancas Inéditas de `c012`

**Autor:** Luis Bustabad Alonso ([ORCID: 0009-0007-7015-0353](https://orcid.org/0009-0007-7015-0353))  
**Dataset / Prioridad DOI (Zenodo `c012`):** `https://doi.org/10.5281/zenodo.25558495`  
**Origen fotométrico:** Curvas oficiales **IRSA ZTF DR** (`catflags == 0`, separación propagada `<= 2.0"`), tiempos **al punto medio de exposición** en **`BJD_TDB`** y **`HJD` (UTC)** en Palomar.  
**Verificación previa:** `0` entradas en AAVSO VSX (propagado a `J2000.0`), `0` reportes previos de variabilidad en OpenAlex / web / Skydex (nota: SIMBAD CDS estuvo en mantenimiento durante la auditoría; se recomienda una última comprobación visual en cuanto vuelva online).

---

## Qué hacer mientras el registro automático de VSX siga cerrado

1. **Prioridad científica ya sellada hoy:** Al publicar `c012` en Zenodo (`10.5281/zenodo.25558495`) vinculado a tu ORCID (`0009-0007-7015-0353`) y a GitHub, las 6 estrellas quedan fechadas, citables y con DOI permanente desde hoy mismo.
2. **Contacto humano directo con AAVSO (activación manual o importación por moderador):** Envía el borrador de correo en inglés de la sección siguiente a través del formulario oficial [AAVSO Contact](https://www.aavso.org/contact) o abre un hilo en [AAVSO Forums](https://www.aavso.org/forums) adjuntando las 6 tarjetas PNG (o el enlace a este Markdown en GitHub).
3. **Vía alternativa de máximo impacto (opcional):** Una nota breve de 1–2 páginas en *Research Notes of the AAS (RNAAS)* — una vez indexada en NASA ADS, tanto **VSX** como **SIMBAD** suelen incorporar los periodos automáticamente sin depender del formulario de alta.

### Borrador listo para enviar a AAVSO (`https://www.aavso.org/contact` o foro VSX)

```text
Subject: Request for VSX account activation / moderation review of 6 vetted new WD variables

Hello AAVSO VSX Team,

I am an independent researcher (Luis Bustabad Alonso, ORCID: https://orcid.org/0009-0007-7015-0353) 
publishing reproducible, unit-tested open-data vetting catalogs of Gaia DR3 white dwarfs 
on Zenodo (latest catalog DOI: https://doi.org/10.5281/zenodo.25558495).

Because VSX self-registration is currently unavailable for new accounts, I would like to 
politely ask either for manual account approval or to share the dossier below so a VSX 
moderator can review six previously unlisted, high-significance white dwarf variables 
recovered from ~6 years of official IRSA ZTF DR photometry (mid-exposure BJD_TDB / HJD UTC, 
split-half phase coherence verified, isolated in Gaia DR3):

- G 49-7 (Gaia DR3 633911196927706880): ROT, P = 0.0437902 d (63.0579 min), d = 36.5 pc, log10(FAP) = -91.5
- SDSS J142430.40+440559.2 (Gaia DR3 1492836834300292992): ROT, P = 0.1124050 d (161.8631 min (double-wave P_rot)), d = 60.8 pc, log10(FAP) = -198.3
- PB 9441 (Gaia DR3 5167109509814546688): ROT, P = 0.0542944 d (78.1839 min), d = 77.8 pc, log10(FAP) = -26.2
- WDJ162904.15+053651.80 (Gaia DR3 4438422055545153536): ZZA, P = 0.0034842 d (301.03 s), d = 163.1 pc, log10(FAP) = -71.7
- WDJ060218.68+154343.00 (Gaia DR3 3348649970487797504): ZZA, P = 0.0036196 d (312.73 s), d = 150.2 pc, log10(FAP) = -121.4
- WDJ084055.72+130329.58 (Gaia DR3 603077562286554368): ZZA, P = 0.0058424 d (504.79 s), d = 121.9 pc, log10(FAP) = -39.6

All exact ephemerides (HJD & BJD_TDB), J2000 coordinates, full Remarks text, and 
two-cycle phase-folded light-curve plots are archived openly in our GitHub repository:
https://github.com/luisbustabad-inv/gaia-open-vetting-catalogs/blob/main/c012_wd_ultrashort_bls_sweep/reports/VSX_SUBMISSION_C012_6WDS.md

Thank you very much for your time and for maintaining VSX.

Best regards,
Luis Bustabad Alonso
ORCID: https://orcid.org/0009-0007-7015-0353
```

---

## Tabla resumen de las 6 estrellas inéditas

Gráfico conjunto de verificación (6×2): [fig5_vsx_6_new_wds_proof.png](../figures/fig5_vsx_6_new_wds_proof.png)

| # | Primary Name | Tipo VSX | Dist. (pc) | `P` (d) | `P` (min / s) | `log10(FAP)` | `dphi` (ciclos) | `Max–Min` (`zg`) | Enlaces |
|---:|---|---|---:|---:|---:|---:|---:|---|---|
| 1 | **G 49-7** | `ROT` | 36.48 | `0.0437902` | 63.0579 min | `-91.5` | `0.003` | `16.65–16.70` | [Card](../figures/vsx_cards/vsx_card_1_G49-7.png) · [Legacy](https://www.legacysurvey.org/viewer?ra=142.168346&dec=18.686387&layer=ls-dr10&zoom=16) |
| 2 | **SDSS J142430.40+440559.2** | `ROT` | 60.81 | `0.1124050` | 161.8631 min (2×) | `-198.3` | `0.004` | `17.49–17.54` | [Card](../figures/vsx_cards/vsx_card_2_SDSS_J142430.png) · [Legacy](https://www.legacysurvey.org/viewer?ra=216.126570&dec=44.099843&layer=ls-dr10&zoom=16) |
| 3 | **PB 9441** | `ROT` | 77.79 | `0.0542944` | 78.1839 min | `-26.2` | `0.014` | `17.48–17.53` | [Card](../figures/vsx_cards/vsx_card_3_PB9441.png) · [Legacy](https://www.legacysurvey.org/viewer?ra=45.512451&dec=-9.732845&layer=ls-dr10&zoom=16) |
| 4 | **WDJ162904.15+053651.80** | `ZZA` | 163.11 | `0.0034842` | 301.03 s | `-71.7` | `0.002` | `17.88–17.95` | [Card](../figures/vsx_cards/vsx_card_4_WDJ1629+0536.png) · [Legacy](https://www.legacysurvey.org/viewer?ra=247.267368&dec=5.614355&layer=ls-dr10&zoom=16) |
| 5 | **WDJ060218.68+154343.00** | `ZZA` | 150.19 | `0.0036196` | 312.73 s | `-121.4` | `0.007` | `17.64–17.70` | [Card](../figures/vsx_cards/vsx_card_5_WDJ0602+1543.png) · [Legacy](https://www.legacysurvey.org/viewer?ra=90.577847&dec=15.728346&layer=ls-dr10&zoom=16) |
| 6 | **WDJ084055.72+130329.58** | `ZZA` | 121.93 | `0.0058424` | 504.79 s | `-39.6` | `0.015` | `17.12–17.17` | [Card](../figures/vsx_cards/vsx_card_6_WDJ0840+1303.png) · [Legacy](https://www.legacysurvey.org/viewer?ra=130.232210&dec=13.058159&layer=ls-dr10&zoom=16) |

---

## 1. `G 49-7` (`Gaia DR3 633911196927706880`)

| Campo VSX | Valor exacto | Notas |
| :--- | :--- | :--- |
| **Primary Name** | `G 49-7` | Ausente de AAVSO VSX |
| **Other Names** | `Gaia DR3 633911196927706880, WDJ092840.23+184114.96, NLTT 21844, LP 427-59, G 41-39, LSPM J0928+1841, SDSS J092840.27+184113.7` | Aliases históricos y de catálogo |
| **Coordinates (J2000.0)** | `09 28 40.23 +18 41 15.0` | Grados: `142.167606, 18.687489` (propagadas desde Gaia J2016.0) |
| **Variability Type** | `ROT` | ROT (or ROT/WD in MGAB-style composite notation) |
| **Spectral Type** | `DA` | `Teff` = 7634 +/- 91 K (Gentile Fusillo+2021; O'Brien+2024), `log g` = 8.40, `M` = 0.85 Msun |
| **Max magnitude (band)** | `16.653` (`zg`) / `16.543` (`zr`) | Más brillante (mínimo numérico del ajuste); `G = 16.526` |
| **Min magnitude (band)** | `16.699` (`zg`) / `16.582` (`zr`) | Más débil; `amp_pp(zg) = 0.046`, `amp_pp(zr) = 0.039`, `Ag/Ar = 1.18` |
| **Epoch (`T0_max`, HJD)** | `2459160.73798` (± `0.001973`) | Máximo brillo al punto medio de exposición (`HJD` UTC) |
| **Epoch (`T0_max`, BJD_TDB)** | `2459160.73883` (± `0.001973`) | Equivalente exacto en `BJD_TDB` |
| **Period (days)** | `0.0437902` (± `2.87e-08`) | `63.0579 min (1.0510 h)` |
| **Legacy Survey / Card** | [Ver en Legacy Survey](https://www.legacysurvey.org/viewer?ra=142.168346&dec=18.686387&layer=ls-dr10&zoom=16) | [Adjuntar vsx_card_1_G49-7.png](../figures/vsx_cards/vsx_card_1_G49-7.png) |

**Texto listo para *Remarks* (inglés estándar VSX):**

```text
Candidate DA white dwarf variable (Single-wave rotational modulation (likely spotted/magnetic DA white dwarf).) discovered in a blind archival ZTF DR period sweep of Gaia DR3 white dwarfs within 200 pc (dataset DOI 10.5281/zenodo.25558495; ORCID 0009-0007-7015-0353). Photometry: 856 clean observations (catflags==0; zg=273, zr=583) across 4 ZTF OIDs spanning 5.25 yr, converted to mid-exposure BJD_TDB / HJD (UTC) at Palomar (time source: IRSA_MIDEXP_BJD_TDB). Weighted harmonic fit yields P = 0.0437902 +/- 2.87e-08 d (63.0579 min (1.0510 h)), T0_max = 2459160.73883 +/- 0.001973 BJD_TDB (HJD UTC 2459160.73798), peak-to-peak model amplitude 0.041 mag (zg: 16.65-16.70, amp 0.046; zr: 16.54-16.58, amp 0.039; Ag/Ar = 1.18), Baluev log10(FAP) = -91.5. Split-half 6-yr coherence: A_early = 0.0208 mag, A_late = 0.0204 mag, phase drift = 0.003 cycles. Gaia DR3 astrometry: d = 36.48 pc, G = 16.526, BP-RP = +0.419, RUWE = 1.034; 0 Gaia DR3 neighbors within 15 arcsec. Atmospheric parameters: Teff = 7634 +/- 91 K (Gentile Fusillo+2021; O'Brien+2024), log g = 8.40, M = 0.85 Msun. Member of the 40-pc white dwarf census (O'Brien et al. 2024, MNRAS 527, 8687). Prior VLT/FORS2 spectropolarimetry by Kawka & Vennes (2012, MNRAS 425, 1394) reported a null/marginal longitudinal field (<Bz> = -1343 +/- 2863 G), and Bagnulo & Landstreet (2021, MNRAS 499, 1890) and O'Brien et al. (2024) list it as a non-magnetic DA. Phase-smearing over a ~63-min rotation cycle can dilute a dipolar/spotted field; phase-resolved spectropolarimetry is strongly encouraged. Not listed in AAVSO VSX as of Dec 2026.
```

---

## 2. `SDSS J142430.40+440559.2` (`Gaia DR3 1492836834300292992`)

| Campo VSX | Valor exacto | Notas |
| :--- | :--- | :--- |
| **Primary Name** | `SDSS J142430.40+440559.2` | Ausente de AAVSO VSX |
| **Other Names** | `Gaia DR3 1492836834300292992, WDJ142430.41+440559.21` | Aliases históricos y de catálogo |
| **Coordinates (J2000.0)** | `14 24 30.41 +44 05 59.2` | Grados: `216.126698, 44.099781` (propagadas desde Gaia J2016.0) |
| **Variability Type** | `ROT` | ROT (or ROT/WD in MGAB-style composite notation) |
| **Spectral Type** | `DC` | `Teff` = 7139 +/- 98 K (H-model, GF21); 6544 K (He/DC, Vincent+2024), `log g` = 8.02 (H) / 7.78 (He), `M` = 0.61 Msun (H) / 0.45 Msun (He) |
| **Max magnitude (band)** | `17.488` (`zg`) / `17.300` (`zr`) | Más brillante (mínimo numérico del ajuste); `G = 17.318` |
| **Min magnitude (band)** | `17.544` (`zg`) / `17.338` (`zr`) | Más débil; `amp_pp(zg) = 0.056`, `amp_pp(zr) = 0.038`, `Ag/Ar = 1.47` |
| **Epoch (`T0_max`, HJD)** | `2459561.35565` (± `0.000354`) | Máximo brillo al punto medio de exposición (`HJD` UTC) |
| **Epoch (`T0_max`, BJD_TDB)** | `2459561.35647` (± `0.000354`) | Equivalente exacto en `BJD_TDB` |
| **Period (days)** | `0.1124050` (± `3.73e-08`) | `161.8631 min (2.6977 h; double-wave rotation period)` |
| **Legacy Survey / Card** | [Ver en Legacy Survey](https://www.legacysurvey.org/viewer?ra=216.126570&dec=44.099843&layer=ls-dr10&zoom=16) | [Adjuntar vsx_card_2_SDSS_J142430.png](../figures/vsx_cards/vsx_card_2_SDSS_J142430.png) |

**Texto listo para *Remarks* (inglés estándar VSX):**

```text
Candidate DC white dwarf variable (Double-wave rotational modulation (2*f_rot harmonic dominates at ~80.93 min, with a significant fundamental peak at P_rot ~ 161.86 min), consistent with two asymmetric surface spots or a strongly magnetic white dwarf mimicking a DC spectrum.) discovered in a blind archival ZTF DR period sweep of Gaia DR3 white dwarfs within 200 pc (dataset DOI 10.5281/zenodo.25558495; ORCID 0009-0007-7015-0353). Photometry: 4354 clean observations (catflags==0; zg=2108, zr=2246) across 4 ZTF OIDs spanning 7.46 yr, converted to mid-exposure BJD_TDB / HJD (UTC) at Palomar (time source: IRSA_MIDEXP_BJD_TDB). Weighted harmonic fit yields P = 0.1124050 +/- 3.73e-08 d (161.8631 min (2.6977 h; double-wave rotation period)), T0_max = 2459561.35647 +/- 0.000354 BJD_TDB (HJD UTC 2459561.35565), peak-to-peak model amplitude 0.045 mag (zg: 17.49-17.54, amp 0.056; zr: 17.30-17.34, amp 0.038; Ag/Ar = 1.47), Baluev log10(FAP) = -198.3. Split-half 6-yr coherence: A_early = 0.0161 mag, A_late = 0.0151 mag, phase drift = 0.004 cycles. Two-harmonic fitting clearly favors the double-wave rotation period P_rot = 161.8631 min (2-term LS power = 0.304; 1-term power at f_rot = 0.106 vs at 2*f_rot = 0.196). Gaia DR3 astrometry: d = 60.81 pc, G = 17.318, BP-RP = +0.507, RUWE = 1.049; 0 Gaia DR3 neighbors within 15 arcsec. Atmospheric parameters: Teff = 7139 +/- 98 K (H-model, GF21); 6544 K (He/DC, Vincent+2024), log g = 8.02 (H) / 7.78 (He), M = 0.61 Msun (H) / 0.45 Msun (He). Classified as featureless DC white dwarf (Vincent et al. 2024, A&A 682, A5; Jimenez-Esteban et al. 2023, MNRAS 518, 5106). No prior variability entry in AAVSO VSX, Gaia DR3, or OpenAlex literature. Not listed in AAVSO VSX as of Dec 2026.
```

---

## 3. `PB 9441` (`Gaia DR3 5167109509814546688`)

| Campo VSX | Valor exacto | Notas |
| :--- | :--- | :--- |
| **Primary Name** | `PB 9441` | Ausente de AAVSO VSX |
| **Other Names** | `Gaia DR3 5167109509814546688, WDJ030203.00-094356.35` | Aliases históricos y de catálogo |
| **Coordinates (J2000.0)** | `03 02 03.00 -09 43 56.3` | Grados: `45.512488, -9.732317` (propagadas desde Gaia J2016.0) |
| **Variability Type** | `ROT` | ROT (or ROT/WD in MGAB-style composite notation) |
| **Spectral Type** | `DA` | `Teff` = 9816 +/- 274 K (GF21); 9674 K (Vincent+2024), `log g` = 8.49, `M` = 0.91 Msun |
| **Max magnitude (band)** | `17.484` (`zg`) / `17.548` (`zr`) | Más brillante (mínimo numérico del ajuste); `G = 17.481` |
| **Min magnitude (band)** | `17.530` (`zg`) / `17.583` (`zr`) | Más débil; `amp_pp(zg) = 0.045`, `amp_pp(zr) = 0.035`, `Ag/Ar = 1.30` |
| **Epoch (`T0_max`, HJD)** | `2459646.03126` (± `0.004780`) | Máximo brillo al punto medio de exposición (`HJD` UTC) |
| **Epoch (`T0_max`, BJD_TDB)** | `2459646.03203` (± `0.004780`) | Equivalente exacto en `BJD_TDB` |
| **Period (days)** | `0.0542944` (± `5.23e-08`) | `78.1839 min (1.3031 h)` |
| **Legacy Survey / Card** | [Ver en Legacy Survey](https://www.legacysurvey.org/viewer?ra=45.512451&dec=-9.732845&layer=ls-dr10&zoom=16) | [Adjuntar vsx_card_3_PB9441.png](../figures/vsx_cards/vsx_card_3_PB9441.png) |

**Texto listo para *Remarks* (inglés estándar VSX):**

```text
Candidate DA white dwarf variable (Single-wave rotational modulation (candidate magnetic/spotted massive DA white dwarf).) discovered in a blind archival ZTF DR period sweep of Gaia DR3 white dwarfs within 200 pc (dataset DOI 10.5281/zenodo.25558495; ORCID 0009-0007-7015-0353). Photometry: 863 clean observations (catflags==0; zg=436, zr=427) across 6 ZTF OIDs spanning 7.20 yr, converted to mid-exposure BJD_TDB / HJD (UTC) at Palomar (time source: IRSA_MIDEXP_BJD_TDB). Weighted harmonic fit yields P = 0.0542944 +/- 5.23e-08 d (78.1839 min (1.3031 h)), T0_max = 2459646.03203 +/- 0.004780 BJD_TDB (HJD UTC 2459646.03126), peak-to-peak model amplitude 0.041 mag (zg: 17.48-17.53, amp 0.045; zr: 17.55-17.58, amp 0.035; Ag/Ar = 1.30), Baluev log10(FAP) = -26.2. Split-half 6-yr coherence: A_early = 0.0203 mag, A_late = 0.0209 mag, phase drift = 0.014 cycles. Gaia DR3 astrometry: d = 77.79 pc, G = 17.481, BP-RP = +0.208, RUWE = 1.112; 0 Gaia DR3 neighbors within 15 arcsec. Atmospheric parameters: Teff = 9816 +/- 274 K (GF21); 9674 K (Vincent+2024), log g = 8.49, M = 0.91 Msun. Massive pure-H DA white dwarf (Vincent et al. 2024, A&A 682, A5; Jimenez-Esteban et al. 2023, MNRAS 518, 5106). No prior variability entry in AAVSO VSX, Gaia DR3, or OpenAlex literature. Not listed in AAVSO VSX as of Dec 2026.
```

---

## 4. `WDJ162904.15+053651.80` (`Gaia DR3 4438422055545153536`)

| Campo VSX | Valor exacto | Notas |
| :--- | :--- | :--- |
| **Primary Name** | `WDJ162904.15+053651.80` | Ausente de AAVSO VSX |
| **Other Names** | `Gaia DR3 4438422055545153536, SDSS J162904.14+053651.7` | Aliases históricos y de catálogo |
| **Coordinates (J2000.0)** | `16 29 04.15 +05 36 51.8` | Grados: `247.267274, 5.614391` (propagadas desde Gaia J2016.0) |
| **Variability Type** | `ZZA` | ZZA (ZZ Ceti / DAV pulsating white dwarf) |
| **Spectral Type** | `DA` | `Teff` = 11673 +/- 625 K (GF21); 11143 K (Vincent+2024), `log g` = 8.05, `M` = 0.63 Msun |
| **Max magnitude (band)** | `17.881` (`zg`) / `18.059` (`zr`) | Más brillante (mínimo numérico del ajuste); `G = 17.965` |
| **Min magnitude (band)** | `17.955` (`zg`) / `18.117` (`zr`) | Más débil; `amp_pp(zg) = 0.073`, `amp_pp(zr) = 0.059`, `Ag/Ar = 1.25` |
| **Epoch (`T0_max`, HJD)** | `2459574.79368` (± `0.000171`) | Máximo brillo al punto medio de exposición (`HJD` UTC) |
| **Epoch (`T0_max`, BJD_TDB)** | `2459574.79448` (± `0.000171`) | Equivalente exacto en `BJD_TDB` |
| **Period (days)** | `0.00348417` (± `7.22e-10`) | `301.03 s (5.01720 min)` |
| **Legacy Survey / Card** | [Ver en Legacy Survey](https://www.legacysurvey.org/viewer?ra=247.267368&dec=5.614355&layer=ls-dr10&zoom=16) | [Adjuntar vsx_card_4_WDJ1629+0536.png](../figures/vsx_cards/vsx_card_4_WDJ1629+0536.png) |

**Texto listo para *Remarks* (inglés estándar VSX):**

```text
Candidate DA white dwarf variable (Coherent g-mode ZZ Ceti (DAV) pulsator inside the DAV instability strip (primary mode plus marginal pre-whitened hint near 273.3 s, Baluev FAP ~ 1.6%).) discovered in a blind archival ZTF DR period sweep of Gaia DR3 white dwarfs within 200 pc (dataset DOI 10.5281/zenodo.25558495; ORCID 0009-0007-7015-0353). Photometry: 1121 clean observations (catflags==0; zg=440, zr=681) across 4 ZTF OIDs spanning 7.53 yr, converted to mid-exposure BJD_TDB / HJD (UTC) at Palomar (time source: IRSA_MIDEXP_BJD_TDB). Weighted harmonic fit yields P = 0.00348417 +/- 7.22e-10 d (301.03 s (5.01720 min)), T0_max = 2459574.79448 +/- 0.000171 BJD_TDB (HJD UTC 2459574.79368), peak-to-peak model amplitude 0.065 mag (zg: 17.88-17.95, amp 0.073; zr: 18.06-18.12, amp 0.059; Ag/Ar = 1.25), Baluev log10(FAP) = -71.7. Split-half 6-yr coherence: A_early = 0.0323 mag, A_late = 0.0328 mag, phase drift = 0.002 cycles. Pre-whitening the primary frequency yields a marginal candidate secondary peak near P2 = 273.31 s (LS power = 0.035, Baluev log10(FAP) = -1.79 over 40-500 c/d; requires high-speed photometry to confirm). Gaia DR3 astrometry: d = 163.11 pc, G = 17.965, BP-RP = +0.047, RUWE = 1.029; 0 Gaia DR3 neighbors within 15 arcsec. Atmospheric parameters: Teff = 11673 +/- 625 K (GF21); 11143 K (Vincent+2024), log g = 8.05, M = 0.63 Msun. Pure-H DA white dwarf inside the ZZ Ceti instability strip (Vincent et al. 2024, A&A 682, A5; Gentile Fusillo et al. 2021, MNRAS 508, 3877). No prior variability or pulsation entry in AAVSO VSX, Gaia DR3, or OpenAlex literature. Not listed in AAVSO VSX as of Dec 2026.
```

---

## 5. `WDJ060218.68+154343.00` (`Gaia DR3 3348649970487797504`)

| Campo VSX | Valor exacto | Notas |
| :--- | :--- | :--- |
| **Primary Name** | `WDJ060218.68+154343.00` | Ausente de AAVSO VSX |
| **Other Names** | `Gaia DR3 3348649970487797504` | Aliases históricos y de catálogo |
| **Coordinates (J2000.0)** | `06 02 18.68 +15 43 43.0` | Grados: `90.577817, 15.728615` (propagadas desde Gaia J2016.0) |
| **Variability Type** | `ZZA` | ZZA (ZZ Ceti / DAV pulsating white dwarf) |
| **Spectral Type** | `DA` | `Teff` = 11825 +/- 660 K (GF21); 11988 K (Vincent+2024), `log g` = 8.04, `M` = 0.63 Msun |
| **Max magnitude (band)** | `17.643` (`zg`) / `17.825` (`zr`) | Más brillante (mínimo numérico del ajuste); `G = 17.709` |
| **Min magnitude (band)** | `17.703` (`zg`) / `17.868` (`zr`) | Más débil; `amp_pp(zg) = 0.059`, `amp_pp(zr) = 0.044`, `Ag/Ar = 1.35` |
| **Epoch (`T0_max`, HJD)** | `2459587.79124` (± `0.000144`) | Máximo brillo al punto medio de exposición (`HJD` UTC) |
| **Epoch (`T0_max`, BJD_TDB)** | `2459587.79206` (± `0.000144`) | Equivalente exacto en `BJD_TDB` |
| **Period (days)** | `0.00361957` (± `5.89e-10`) | `312.73 s (5.21219 min)` |
| **Legacy Survey / Card** | [Ver en Legacy Survey](https://www.legacysurvey.org/viewer?ra=90.577847&dec=15.728346&layer=ls-dr10&zoom=16) | [Adjuntar vsx_card_5_WDJ0602+1543.png](../figures/vsx_cards/vsx_card_5_WDJ0602+1543.png) |

**Texto listo para *Remarks* (inglés estándar VSX):**

```text
Candidate DA white dwarf variable (Coherent g-mode ZZ Ceti (DAV) pulsator candidate with clean short-period signal inside the DAV instability strip.) discovered in a blind archival ZTF DR period sweep of Gaia DR3 white dwarfs within 200 pc (dataset DOI 10.5281/zenodo.25558495; ORCID 0009-0007-7015-0353). Photometry: 2259 clean observations (catflags==0; zg=515, zr=1744) across 6 ZTF OIDs spanning 7.56 yr, converted to mid-exposure BJD_TDB / HJD (UTC) at Palomar (time source: IRSA_MIDEXP_BJD_TDB). Weighted harmonic fit yields P = 0.00361957 +/- 5.89e-10 d (312.73 s (5.21219 min)), T0_max = 2459587.79206 +/- 0.000144 BJD_TDB (HJD UTC 2459587.79124), peak-to-peak model amplitude 0.047 mag (zg: 17.64-17.70, amp 0.059; zr: 17.82-17.87, amp 0.044; Ag/Ar = 1.35), Baluev log10(FAP) = -121.4. Split-half 6-yr coherence: A_early = 0.0228 mag, A_late = 0.0244 mag, phase drift = 0.007 cycles. Gaia DR3 astrometry: d = 150.19 pc, G = 17.709, BP-RP = +0.008, RUWE = 1.083; Nearest Gaia DR3 neighbor: G = 20.86 at 4.69 arcsec (3.15 mag fainter). Atmospheric parameters: Teff = 11825 +/- 660 K (GF21); 11988 K (Vincent+2024), log g = 8.04, M = 0.63 Msun. Pure-H DA white dwarf inside the ZZ Ceti instability strip (Vincent et al. 2024, A&A 682, A5; Gentile Fusillo et al. 2021, MNRAS 508, 3877). No prior variability or pulsation entry in AAVSO VSX, Gaia DR3, or OpenAlex literature. Not listed in AAVSO VSX as of Dec 2026.
```

---

## 6. `WDJ084055.72+130329.58` (`Gaia DR3 603077562286554368`)

| Campo VSX | Valor exacto | Notas |
| :--- | :--- | :--- |
| **Primary Name** | `WDJ084055.72+130329.58` | Ausente de AAVSO VSX |
| **Other Names** | `Gaia DR3 603077562286554368, SDSS J084055.71+130329.4` | Aliases históricos y de catálogo |
| **Coordinates (J2000.0)** | `08 40 55.72 +13 03 29.6` | Grados: `130.232153, 13.058216` (propagadas desde Gaia J2016.0) |
| **Variability Type** | `ZZA` | ZZA (ZZ Ceti / DAV pulsating white dwarf) |
| **Spectral Type** | `DA` | `Teff` = 11562 +/- 226 K (GF21); 11017 K (Vincent+2024), `log g` = 7.98, `M` = 0.59 Msun |
| **Max magnitude (band)** | `17.125` (`zg`) / `17.305` (`zr`) | Más brillante (mínimo numérico del ajuste); `G = 17.192` |
| **Min magnitude (band)** | `17.169` (`zg`) / `17.344` (`zr`) | Más débil; `amp_pp(zg) = 0.045`, `amp_pp(zr) = 0.039`, `Ag/Ar = 1.14` |
| **Epoch (`T0_max`, HJD)** | `2459587.84484` (± `0.000413`) | Máximo brillo al punto medio de exposición (`HJD` UTC) |
| **Epoch (`T0_max`, BJD_TDB)** | `2459587.84569` (± `0.000413`) | Equivalente exacto en `BJD_TDB` |
| **Period (days)** | `0.00584244` (± `1.03e-09`) | `504.79 s (8.41312 min)` |
| **Legacy Survey / Card** | [Ver en Legacy Survey](https://www.legacysurvey.org/viewer?ra=130.232210&dec=13.058159&layer=ls-dr10&zoom=16) | [Adjuntar vsx_card_6_WDJ0840+1303.png](../figures/vsx_cards/vsx_card_6_WDJ0840+1303.png) |

**Texto listo para *Remarks* (inglés estándar VSX):**

```text
Candidate DA white dwarf variable (Coherent g-mode ZZ Ceti (DAV) pulsator candidate with clean short-period signal inside the DAV instability strip.) discovered in a blind archival ZTF DR period sweep of Gaia DR3 white dwarfs within 200 pc (dataset DOI 10.5281/zenodo.25558495; ORCID 0009-0007-7015-0353). Photometry: 1206 clean observations (catflags==0; zg=416, zr=790) across 4 ZTF OIDs spanning 7.56 yr, converted to mid-exposure BJD_TDB / HJD (UTC) at Palomar (time source: IRSA_MIDEXP_BJD_TDB). Weighted harmonic fit yields P = 0.00584244 +/- 1.03e-09 d (504.79 s (8.41312 min)), T0_max = 2459587.84569 +/- 0.000413 BJD_TDB (HJD UTC 2459587.84484), peak-to-peak model amplitude 0.042 mag (zg: 17.12-17.17, amp 0.045; zr: 17.30-17.34, amp 0.039; Ag/Ar = 1.14), Baluev log10(FAP) = -39.6. Split-half 6-yr coherence: A_early = 0.0216 mag, A_late = 0.0192 mag, phase drift = 0.015 cycles. Gaia DR3 astrometry: d = 121.93 pc, G = 17.192, BP-RP = +0.026, RUWE = 0.997; 0 Gaia DR3 neighbors within 15 arcsec. Atmospheric parameters: Teff = 11562 +/- 226 K (GF21); 11017 K (Vincent+2024), log g = 7.98, M = 0.59 Msun. Pure-H DA white dwarf inside the ZZ Ceti instability strip (Vincent et al. 2024, A&A 682, A5; Caliskan, Bilir & Kilic 2026 kinematics catalog). No prior variability or pulsation entry in AAVSO VSX, Gaia DR3, or OpenAlex literature. Not listed in AAVSO VSX as of Dec 2026.
```

---
