"""Regression tests for the deterministic C024 system ledger."""
import sys
from pathlib import Path
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from step2_classify_and_vet import ALL_BUCKETS, add_solution_keys, select_with_alternatives


def sample():
    return pd.DataFrame([
        ["625137162857354880", "rv", "single", "NOT_APPLICABLE", ALL_BUCKETS[1], None],
        ["625137162857354880", "rv", "double", "STRICTLY_UNSTABLE_IMPOSTOR", ALL_BUCKETS[4], 20],
        ["300", "ma", "a", "MARGINAL_OR_RETROGRADE_ONLY", ALL_BUCKETS[2], 15],
        ["300", "ma", "b", "DYNAMICAL_STABLE_HIERARCHICAL", ALL_BUCKETS[2], 17],
        ["400", "rv", "a", "MARGINAL_OR_RESONANT_MULTIPLANET", ALL_BUCKETS[2], 2],
        ["400", "rv", "b", "NOT_APPLICABLE", ALL_BUCKETS[2], 2],
    ], columns=["source_id", "source_table", "solution_type", "stability_verdict", "final_bucket", "orbit_significance"])


def test_discarded_only():
    res = select_with_alternatives(add_solution_keys(sample())).set_index("source_id")
    assert res.iloc[0].solution_type == "single"
    assert res.alternative_strict.tolist() == [True, False, False]
    assert res.alternative_dynamics.tolist() == [True, True, False]
    assert res.n_solutions.tolist() == [2, 2, 2]


def test_permutation_and_tie():
    d = sample()
    f = lambda x: select_with_alternatives(add_solution_keys(x)).reset_index(drop=True)
    pd.testing.assert_frame_equal(f(d), f(d.iloc[::-1].reset_index(drop=True)))
    assert f(d).iloc[-1].solution_type == "a"


def test_repeated_key():
    with pytest.raises(ValueError):
        add_solution_keys(pd.concat([sample(), sample()]))


def test_empty_key():
    d = sample()
    d.loc[1, "solution_type"] = None
    with pytest.raises(ValueError):
        add_solution_keys(d)
