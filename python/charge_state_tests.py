"""Tests for select_charge_states (read.py). Run: pytest python/charge_state_tests.py"""
import pandas as pd

from read import select_charge_states


def _rows(spec):
    """spec: list of (exposure, z, inten) for one peptide in one state."""
    return pd.DataFrame(
        [{"State": "S", "Start": 1, "End": 5, "Exposure": t, "z": z, "Inten": i}
         for t, z, i in spec]
    )


def test_strongest_charge_kept_at_every_time_point():
    # z=2 is stronger on average (mean 200 vs 100), so z=2 is kept everywhere
    df = _rows([(0, 2, 300), (0, 3, 100), (1, 2, 100), (1, 3, 100)])
    out = select_charge_states(df)
    assert set(out["z"]) == {2}
    assert len(out) == 2


def test_missing_top_charge_falls_back_only_at_that_time_point():
    # z=2 ranks first (mean 200) but has no row at t=1; z=3 is used there only
    df = _rows([(0, 2, 300), (0, 3, 100), (1, 3, 100), (2, 2, 100)])
    out = select_charge_states(df)
    assert sorted(zip(out["Exposure"], out["z"])) == [(0, 2), (1, 3), (2, 2)]


def test_single_charge_state_is_unchanged():
    df = _rows([(0, 4, 50), (1, 4, 60)])
    out = select_charge_states(df)
    assert len(out) == 2 and set(out["z"]) == {4}


def test_missing_intensity_ranks_last():
    # z=3 has no intensity values, so z=2 wins even though its rows are fewer
    df = _rows([(0, 2, 10), (0, 3, None), (1, 3, None), (1, 2, 10)])
    out = select_charge_states(df)
    assert set(out["z"]) == {2}
