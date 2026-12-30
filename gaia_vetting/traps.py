"""Structured registry of all 25 empirical cross-survey traps documented across Colors #1–#25."""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class TrapSpec:
    """Machine-readable description of one empirically quantified cross-survey trap."""

    number: int
    name: str
    surveys: tuple[str, ...]
    first_catalog: str
    impact_summary: str
    fix_summary: str
    module_func: str


TRAPS_REGISTRY: tuple[TrapSpec, ...] = (
    TrapSpec(1, "Heteroscedastic faint-limit bias (G >= 19)", ("ZTF DR",), "c008", "4,610 fake bright alerts (292 C8 + 4,318 C9)", "Floor bright-side error with max(raw_err, med_err) + chi2_red >= 3.0", "gaia_vetting.ztf.bright_side_floored_errors"),
    TrapSpec(2, "Single-frame glints / asteroids / cosmic rays", ("ZTF DR",), "c009", "187 fake outbursts in C9 (chi2_red 98.6 -> 1.94)", "Gate on trimmed chi2_red_trim >= 3.0 (n_trim = 2)", "gaia_vetting.ztf.compute_trimmed_chi2_red"),
    TrapSpec(3, "Multi-OID zero-point offsets (0.15-0.82 mag)", ("ZTF DR",), "c008", "248 false alerts (74 C8 + 174 C9)", "Subtract per-(filtercode, oid) quiescent median", "gaia_vetting.ztf.align_ztf_per_oid"),
    TrapSpec(4, "Single-band glitches & sidereal 1/2-d beat aliases", ("ZTF DR",), "c008", "4,003 mismatch alerts (790 C8 + 3,213 C9)", "Dual-band period match allowing 1/2-d sidereal beats", "gaia_vetting.ztf.periods_agree_with_beat_aliases"),
    TrapSpec(5, "Close PSF blends (<=6\") & Sirius-like halos (6\"-30\")", ("Gaia DR3", "Gaia DR4", "ZTF DR"), "c008", "765 alerts killed (220 physical wide binaries)", "Query Gaia neighbors out to 30\" with sep/dG/plx checks", "gaia_vetting.astrometry.classify_bright_halo_contamination"),
    TrapSpec(6, "Sigma-clipping loss vs. <5sigma Gaussian noise", ("ZTF DR",), "c001", "1,152 <5sigma noise + 527 low-sig alerts (C8+C9)", "Keep catflags==0 unclipped; enforce explicit 5sigma cuts", "gaia_vetting.ztf.align_ztf_per_oid"),
    TrapSpec(7, "in_qso_candidates blue-CV mimic trap", ("Gaia DR3",), "c006", "162/300 (54.0%) confirmed CVs flagged as QSOs", "Never drop CVs/WDs solely on in_qso_candidates", "gaia_vetting.ids_and_io.is_finite_above"),
    TrapSpec(8, "Silent TAP truncation (8,193 rows) & VSX Gaia auto-copies", ("Gaia DR3", "AAVSO VSX"), "c005", "97.0% VSX YSO auto-copies (C5); truncated TAP slices (C9)", "Slice TAP & assert COUNT(*); separate VSX_GAIA_AUTO", "gaia_vetting.ids_and_io.classify_vsx_provenance"),
    TrapSpec(9, "WISE W3 (12 um) blends & shifted centroids", ("WISE", "Legacy Survey"), "c004", "352/584 (60.3%) blends + 23 shifted W3 centroids", "Tractor deblending + epoch-2010.4 unWISE W3 centroid (>2\", >4sig)", "gaia_vetting.astrometry.is_shifted_wise_w3_centroid"),
    TrapSpec(10, "PostgreSQL NaN>=3.0, blazar PM & redrock WD mislabels", ("NOIRLab TAP", "Gaia DR3", "DESI DR1"), "c010", "224 NaN rows; MRK 501 13.2sig PM; 141 pc WD QSO", "Bound SQL <1e9; 2D PM covariance Q; check M_G/RUWE", "gaia_vetting.astrometry.proper_motion_chi2_2d"),
    TrapSpec(11, "iterrows()/float64 rounding of 19-digit source_id", ("Python", "pandas", "Gaia DR3", "Gaia DR4"), "c011", "54% missed joins & 1,664 self-matches caught pre-run", "Read IDs as str/Python int; never iterrows() on numeric frames", "gaia_vetting.ids_and_io.validate_gaia_source_ids"),
    TrapSpec(12, "1/magerr^2 deep-eclipse crushing & rational aliases", ("ZTF DR",), "c012", "CSS J1411 SNR 29.5 -> 156.2; 7/8 controls", "Homoscedastic med_dy + rational/lunar alias mask", "gaia_vetting.ztf.is_lunar_or_diurnal_alias"),
    TrapSpec(13, "pandas.read_csv 'NA' -> NaN Classical Nova trap", ("Python", "pandas", "AAVSO VSX"), "c013", "Erased V5667 Sgr & V5933 Sgr (Type='NA')", "Pass keep_default_na=False, na_values=SAFE_NA_VALUES", "gaia_vetting.ids_and_io.read_astro_csv"),
    TrapSpec(14, "Fortnightly lunar beat (1.0726 d) & sparse-BLS flat core", ("ZTF DR",), "c015", "146/357 (40.9%) piled at 1.0726 d; 407 flat-core vetoes", "Mask 1-k/P_syn + veto flat points inside +/-0.30*dur core", "gaia_vetting.ztf.vet_bls_candidate"),
    TrapSpec(15, "k +/- m/P_syn lunar-diurnal beat forest (0.508 d, 0.964 d)", ("ZTF DR",), "c016", "169 dual-band bright-moon artifacts killed (C16 v1.1)", "Mask both + and - lunar beats around k=1..10", "gaia_vetting.ztf.is_lunar_or_diurnal_alias"),
    TrapSpec(16, "Hierarchical triples & LB-1/HR 6819 giant glare (860 nm)", ("Gaia DR3", "ZTF DR"), "c017", "113 triples, 12 aliases, 121 RVS 860 nm glare vetoes", "Cross-match P_Gaia vs ZTF P + Planck 860 nm glare test", "gaia_vetting.binaries.compute_dual_band_glare_metrics"),
    TrapSpec(17, "Inverted-duty-cycle BLS & 85 s dither dropouts", ("ZTF DR",), "c018", "165 fake boxes/dropouts vetoed (C18) + 55 (C19)", "Gate dur/P<=0.20, n_in/N<=0.25, <4 min reversion check", "gaia_vetting.ztf.vet_bls_candidate"),
    TrapSpec(18, "Sparse multi-night chance dip alignment (1-30 d BLS)", ("ZTF DR",), "c015", "182/966 C15, 12/14 C18, 12/24 C19, 179/664 C20 rejected", "Zero-flat-core permutation null test (Phipson-Smyth p)", "gaia_vetting.ztf.compute_sparse_dip_permutation_pvalue"),
    TrapSpec(19, "Hidden REJECTED/SB2 comments & vari_eb overlap", ("Gaia DR4",), "c020", "87/1,007 REJECTED + 32 SB2/SPURIOUS + 21 vari_eb", "Join gaia_exoplanet_candidates.comments + vari_eb", "gaia_vetting.binaries.parse_dr4_exoplanet_comment_veto"),
    TrapSpec(20, "Unrefuted LPV/glare/WISE-sat./e->0.99 & UTF-8/'³ Cas'", ("Gaia DR4", "NEOWISE-R"), "c021", "8 impostors, 20 needing spectra, 1 e=0.990 in 55 BHs", "UTF-8 decode, W1<7 sat. guard, F2/F1>=1 (3 for M_G<0), K/K0", "gaia_vetting.neowise.compute_neowise_visit_metrics"),
    TrapSpec(21, "SNAD ZTF API 'mjd' = HMJD_UTC double-Roemer offset", ("ZTF DR",), "c016", "260 s median / <=492 s annual offset vs IRSA ZTF DR", "Subtract helio LTT (UTC) then add bary LTT (TDB)", "gaia_vetting.timescales.hmjd_utc_to_bjd_tdb"),
    TrapSpec(22, "Mixed epochs, orphan ID, 1-ULP pi_E & fake theta_E", ("Gaia DR4",), "c022", "5197.5 d offset; 1 orphan; 960/1,150 pinned pi_E; 318/380 theta_E veto", "Rescue all_source_*; err>=1e-6; Holl+23 red_chi2<=25", "gaia_vetting.astrometry.evaluate_microlens_posterior_hygiene"),
    TrapSpec(23, "ORBITAL_M1 missing fluxratio, SB1 wobble, ZAMS floor & periastron Roche", ("Gaia DR4", "ZTF DR", "NEOWISE-R"), "c023", "1,891 ORBITAL_M1 NaN fluxratio; 24 orphans; 314 SB1 RVS outliers; 572 Holl+23", "Never veto NaN fluxratio; check m1_ref/flag; per-band ZAMS floor & periastron Roche", "gaia_vetting.binaries.compute_dual_band_glare_metrics"),
    TrapSpec(24, "Inverted period>=period2, PulsationSB1, global solution_id & Hill vs MA01", ("Gaia DR4", "ZTF DR", "NEOWISE-R"), "c024", "962/1,102 (87.3%) inverted; 277 PulsationSB1; 8 orphans; 81 substellar RVCM pairs", "Swap to p_in<=p_out; unique solution_uid; Gladman+93 Hill for substellar vs MA01 stellar", "gaia_vetting.audit.audit_csv_file"),
    TrapSpec(25, "EB overlap, unphysical tidal amps, crowded blends, mas pairs & SNAD clrcoeff", ("Gaia DR4", "ZTF DR"), "c025", "5,309 vari_eb; 3,649 NSS EB; 3,262 halos; 56 unphys. tidal; 95 res.-BLS; mas->arcsec pairs", "Residual -y_resid BLS after k=1,2 subtraction; Morris-Naftilan ceiling; SNAD catflags=0; str *_sid", "gaia_vetting.audit.audit_csv_file"),
)


def get_trap(number: int) -> TrapSpec:
    """Return the :class:`TrapSpec` for trap ``number`` (``1``–``25``)."""
    for t in TRAPS_REGISTRY:
        if t.number == int(number):
            return t
    raise KeyError(f"Unknown trap number: {number!r} (expected 1..{len(TRAPS_REGISTRY)})")


def list_traps(survey: str | None = None) -> list[TrapSpec]:
    """List all traps, optionally filtered case-insensitively by survey name."""
    if not survey:
        return list(TRAPS_REGISTRY)
    needle = survey.strip().lower()
    return [t for t in TRAPS_REGISTRY if any(needle in s.lower() for s in t.surveys)]
