# Gaia DR4 All-Sky Multi-Survey Audit of NSS Dark Remnant Candidates (`m2_lower >= 1.2 Msun`, v1.0)

**Author:** Bustabad Alonso, Luis (`ORCID: 0009-0007-7015-0353`)  
**Color:** `#23` | **License:** CC BY 4.0 (data), MIT (code)

Complete all-sky multi-survey vetting of all **`52,375`** solution rows (**`52,289`** unique `source_id`s, including `24` `in_gaia_source = False` orphans) in `gaiadr4.nss_masses WHERE m2_lower >= 1.2`, cross-matched against 17 Gaia DR4 companion tables, IRSA Gaia DR3 `<= 30"` neighbor halos, AllWISE, AAVSO VSX (`VSX_INDEPENDENT` prioritized), 10.5-yr NEOWISE-R IR photometry, and unclipped SNAD ZTF DR light curves (`dec > -28°`, `G >= 12.5`).

## 5-Bucket Classification (Unique Hosts)

| Bucket | Unique Hosts | Notes |
|---|---:|---|
| `CLEAN_DARK_COMPACT_REMNANT_ZTF_AND_GLARE_VETTED` | 552 | ZTF `>=12` pts + glare-vetted |
| `CLEAN_DARK_COMPACT_REMNANT_SOUTH_OR_BRIGHT` | 435 | South, bright, or `<12` usable ZTF pts (`18` eligible w/ `<12` pts) |
| `GLARE_EXTINCTION_OR_ORBIT_NEEDING_SPECTRA` | 2,514 | Needs spectra / provenance (`CHECK_ORBITAL_M1_PROVENANCE`) / glare / quality review |
| `LUMINOUS_COMPANION_EB_OR_TRIPLE_IMPOSTOR` | 38,093 | Luminous companion / EB / triple |
| `REFUTED_SPURIOUS_LPV_OR_POOR_ORBIT` | 10,695 | Refuted / spurious / LPV / poor orbit |

- **Clean Follow-Up Lists:** [`c023_clean_ns_massgap_bh_ge1p4_targets.csv`](data/processed/c023_clean_ns_massgap_bh_ge1p4_targets.csv) (`599` hosts) and [`c023_clean_massive_wd_1p2_1p4_targets.csv`](data/processed/c023_clean_massive_wd_1p2_1p4_targets.csv) (`388` hosts). Includes `nss_masses_row_idx`, `m1_ref`, `nss_mass_flag`, `r1_over_rl1_periastron`, `roche_periastron_warn`, and `limited_photometric_coverage_flag`.
- **Compact Unique-Host Ledger (Git-tracked):** [`c023_all_52289_unique_hosts_ledger.csv`](data/processed/c023_all_52289_unique_hosts_ledger.csv) (`52,289` unique hosts).
- **Full Tables (Zenodo Archive):** `color23_dr4_nss_remnants_master.csv` (`52,375` solution rows) and `c023_unique_hosts_summary.csv` (`52,289` unique hosts), included inside `gaia_dr4_nss_dark_remnants_v1.0.zip` (all text files normalized to Unix LF line endings for byte-exact cross-platform SHA-256 verification).
- **Full Report:** [`reports/c023_final_report.md`](reports/c023_final_report.md).
- **Checksum Manifest:** `MANIFEST_SHA256.txt` inside the release archive.
