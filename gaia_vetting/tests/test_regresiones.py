"""Small deterministic counterexamples for the maintenance patch."""
import hashlib
import json
import math
import warnings
import zipfile
from unittest.mock import patch

import numpy as np
import pandas as pd
import pytest
from astropy.utils import iers
import gaia_vetting as gv
from gaia_vetting.cli import main


@pytest.mark.parametrize("sep", [",", ";"])
def test_secondary_id_roundtrip(tmp_path, sep):
    f = tmp_path / "input.csv"
    f.write_text(("ls_id,source_id,vsx_type\n9907740731379575,4061275548455342080,NA\n"
                  ",4373465352415301632,EA\n").replace(",", sep))
    frame = gv.read_astro_csv(f, sep=sep)
    assert frame.loc[0, "ls_id"] == "9907740731379575"
    assert frame.loc[0, "vsx_type"] == "NA"
    assert frame.loc[0, "source_id"] == "4061275548455342080"


def test_nullable_and_fractional_values():
    assert gv.parse_nullable_int64_str(pd.Series([pd.NA], dtype="Int64")).tolist() == [""]
    with pytest.raises(ValueError):
        gv.parse_nullable_int64_str(pd.Series([1.9]))


def test_repeated_photometry():
    assert gv.validate_gaia_source_ids(["4061275548455342080"] * 20, allow_duplicates=True)["valid"]


@pytest.mark.parametrize("items", [[], ["99999999999999999999"]])
def test_bad_identifiers(items):
    assert not gv.validate_gaia_source_ids(items)["valid"]


def test_alert_is_not_independent():
    assert gv.classify_vsx_provenance("Gaia18bmt") == "VSX_GAIA_ALERT"
    assert gv.classify_vsx_provenance(pd.NA) == "NOT_IN_VSX"


def test_missing_neighbors():
    assert not gv.is_self_match_neighbor("", 15, "", 20, 20)
    assert gv.classify_bright_halo_contamination(15, 1, np.nan) == "GAIA_NEIGHBOR_BLEND_2P5ARC"


@pytest.mark.parametrize("change", [{"period_d": 0.0}, {"depth_mag": np.nan}, {"snr": np.nan}])
def test_bls_invalid_inputs(change):
    t = np.arange(20) + 59000.
    y = np.zeros(20)
    y[[1, 8, 15]] = .3
    opts = dict(period_d=7., t0_d=t[1], dur_d=.05, depth_mag=.3, snr=12.)
    with pytest.raises(ValueError):
        gv.vet_bls_candidate(t, y, np.full(20, .02), **{**opts, **change})


def test_w2_contamination_is_band_specific():
    times = 57000. + 180 * np.repeat(np.arange(6), 4) + .1 * np.tile(np.arange(4), 6)
    d = pd.DataFrame(dict(ra=10., dec=5., mjd=times, w1mpro=12., w1sigmpro=.03,
                          w2mpro=9., w2sigmpro=.03, cc_flags="0h00"))
    a = gv.compute_neowise_visit_metrics(d, ra_deg=10., dec_deg=5.)
    assert a["n_neo_visits"] == 6 and math.isnan(a["neo_w1w2_med"])
    d["cc_flags"] = "0000"
    assert gv.compute_neowise_visit_metrics(d, ra_deg=10., dec_deg=5.)["neo_w1w2_med"] == 3.


@pytest.mark.parametrize("fn", [gv.hmjd_utc_to_bjd_tdb, gv.mjd_utc_to_bjd_tdb])
def test_offline_restores_config(fn):
    from astropy.time import Time
    observed = []
    orig = Time.light_travel_time

    def inspect_config(*args, **kwargs):
        observed.append(iers.conf.auto_download)
        return orig(*args, **kwargs)

    with iers.conf.set_temp("auto_download", True), patch.object(Time, "light_travel_time", inspect_config), \
         patch("astropy.utils.iers.iers.download_file", side_effect=OSError("offline")):
        assert math.isfinite(fn(59000., 270., 0.))
        assert iers.conf.auto_download
        assert observed and not any(observed)


@pytest.mark.parametrize("kind", ["missing", "empty", "header"])
def test_cli_no_real_rows(tmp_path, kind):
    d = tmp_path / "demo"
    if kind != "missing":
        d.mkdir()
    if kind == "header":
        p = d / "data" / "processed"
        p.mkdir(parents=True)
        (p / "a.csv").write_text("source_id\n")
    assert main(["audit", str(d), "--strict"]) == 1


@pytest.mark.parametrize("doc", [None, "{", "[]", '{"catalogs":[],"total_unit_tests":0,"total_catalogs":0}',
                                  '{"catalogs":[{"id":"c001"}],"total_catalogs":1,"total_unit_tests":0}'])
def test_bad_index(tmp_path, doc, capsys):
    if doc is not None:
        (tmp_path / "catalogs_index.json").write_text(doc)
    assert main(["audit", str(tmp_path), "--all"]) == 1
    capsys.readouterr()
    assert main(["audit", str(tmp_path), "--all", "--json"]) == 1
    payload = json.loads(capsys.readouterr().out)
    assert payload["total_errors"] and payload["catalogs_audited"] == 0


@pytest.mark.parametrize("case", ["missing", "empty", "malformed", "extra", "duplicate", "internal",
                                 "several", "spaces", "valid", "bad_hash"])
def test_manifest_contract(tmp_path, case):
    p = tmp_path / "data" / "processed"
    p.mkdir(parents=True)
    (p / "a.csv").write_text("source_id\n4061275548455342080\n")
    rel = tmp_path / "zenodo_release"
    rel.mkdir()
    name = "a b" if case == "spaces" else "a"
    manifest = hashlib.sha256(b"abc").hexdigest() + "  " + name + "\n"
    if case != "missing":
        (rel / "MANIFEST_SHA256.txt").write_text({"empty": "", "malformed": "bad"}.get(case, manifest),
                                                encoding="utf-8", newline="")
    with warnings.catch_warnings(), zipfile.ZipFile(rel / "z.zip", "w") as z:
        warnings.simplefilter("ignore", UserWarning)
        if case in ("duplicate", "extra"):
            z.writestr("a" if case == "duplicate" else "x", "other")
        z.writestr(name, "xyz" if case == "bad_hash" else "abc")
        z.writestr("MANIFEST_SHA256.txt", "wrong" if case == "internal" else manifest)
    if case == "several":
        with zipfile.ZipFile(rel / "a.zip", "w") as z:
            z.writestr("a", "bad")
    assert gv.audit_catalog_dir(tmp_path, strict=True).passed == (case in {"valid", "spaces"})


@pytest.mark.parametrize("prefix", ["", "zenodo_release/"])
def test_real_manifest_layouts(tmp_path, prefix):
    p = tmp_path / "data" / "processed"
    p.mkdir(parents=True)
    (p / "a.csv").write_text("source_id\n4061275548455342080\n")
    rel = tmp_path / "zenodo_release"
    rel.mkdir()
    manifest = hashlib.sha256(b"abc").hexdigest() + "  a"
    (rel / "MANIFEST_SHA256.txt").write_bytes((manifest + "\n").encode())
    with zipfile.ZipFile(rel / "z.zip", "w") as z:
        z.writestr("a", "abc")
        z.writestr(prefix + "MANIFEST_SHA256.txt", manifest + "\r\n")
    assert gv.audit_catalog_dir(tmp_path, strict=True).passed
