# Complete All-Sky Multi-Survey Audit of All 126 Gaia DR4 Black Hole Candidate Orbits (v1.0)

**Author:** Luis Bustabad Alonso (ORCID: 0009-0007-7015-0353)  
**Licenses:** MIT (Python code & offline unit tests) · CC-BY 4.0 (catalogs, reports, figures)

This standalone open-data release audits 100% of `gaiadr4.bh_two_body_orbit` (126 candidate rows:
26 Confidence Level 1 `Gaia-BH1..26`, 29 Level 2 unrefuted unnamed, 71 Level 3 officially refuted)
across Gaia DR4 companion tables, Gaia DR3 `<= 30"` neighbor cones (propagated from `2017.5` to
`2016.0`, zero self-matches), AAVSO VSX, AllWISE, 10.5-year NEOWISE-R (`sep <= 3.0"` per exposure,
W2 upper-limit safe, sub-Nyquist `[366, 1000] d` LS), and unclipped dual-band SNAD ZTF DR light curves.

## Summary Counts

- **Clean dormant BH candidates (ZTF + IR vetted):** 12
- **Clean dormant BH candidates (South/Bright, IR vetted):** 18
- **Glare-ambiguous / unconstrained mass / mass-gap (1.4–3.0 Msun):** 12
- **LPV / EB / Be / triple impostors (incl. Gaia-BH15):** 12
- **Gaia DR4 refuted / spurious extreme-e orbits:** 72
- **Trap #20 unrefuted LPV/EB/Be/triple impostors:** 12

## CSV Loading Warning

Always load CSV tables with `dtype={"source_id": str}` and
`keep_default_na=False, na_values=["", "null", "NULL", "nan", "NaN"]` to preserve 19-digit Gaia
`source_id` integers and legitimate AAVSO VSX `"NA"` (Fast Classical Nova) classifications.

## Offline Verification

```bash
pytest tests -q
```

Verify checksums against `MANIFEST_SHA256.txt` before reuse.
