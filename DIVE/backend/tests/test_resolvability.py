"""
DIVE - tests for the "why is a residue not determined" analysis.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    Synthetic cases pin down each test on data whose answer is known by
    construction: the labelling-window limits are where 95% and 5% of the
    label has exchanged, and a swap of two rates is recognised as a
    reassignment and a genuine change is not. On GR1 the end-to-end analysis
    must recover the reassignments and the back-exchange loss that the
    ensemble study found by hand.
"""
from __future__ import annotations

import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

BACKEND = Path(__file__).resolve().parents[1]
if str(BACKEND) not in sys.path:
    sys.path.insert(0, str(BACKEND))

from core import identifiability as ident  # noqa: E402
from core import resolvability as rv  # noqa: E402
from core.loaders import is_run_folder, load_run  # noqa: E402

PROJECT_ROOT = BACKEND.parents[1]
GR1 = (PROJECT_ROOT / "results" / "analysis_distrubution_22_09_2026" / "all_software" / "expfact_v2_inputs"
       / "GR1" / "anneal_bx_maxd" / "stage4")
requires_gr1 = pytest.mark.skipif(not is_run_folder(GR1), reason="GR1 benchmark run not present")


def test_window_limits_are_the_95_and_5_percent_points():
    kint, t1, tn = np.array([300.0]), np.array([0.01]), np.array([16.0])
    lo, hi = rv.measurable_range(kint, t1, tn)
    r_lo = kint / (np.exp(lo) + 1)
    r_hi = kint / (np.exp(hi) + 1)
    assert np.allclose(1 - np.exp(-r_lo * t1), 0.95)
    assert np.allclose(1 - np.exp(-r_hi * tn), 0.05)
    assert rv.window_side(lo[0] - 0.1, lo[0], hi[0]) == "fast"
    assert rv.window_side(hi[0] + 0.1, lo[0], hi[0]) == "slow"
    assert rv.window_side(0.5 * (lo[0] + hi[0]), lo[0], hi[0]) == "inside"


def test_window_has_no_fast_limit_when_even_an_unprotected_residue_is_slow():
    lo, hi = rv.measurable_range(np.array([1.0]), np.array([0.01]), np.array([16.0]))
    assert np.isneginf(lo[0]) and np.isfinite(hi[0])


def _fake(values: np.ndarray, labels: dict) -> SimpleNamespace:
    reps = SimpleNamespace(lnp=values, cost=np.ones(len(values)))
    return SimpleNamespace(reps=reps, basis=np.arange(len(values)), labels=labels)


def test_a_rate_swap_is_a_reassignment():
    n = 200
    x = np.zeros((n, 2))
    x[: n // 2] = [3.0, 6.0]
    x[n // 2:] = [6.0, 3.0]
    lab = np.r_[np.zeros(n // 2, int), np.ones(n // 2, int)]
    a = _fake(x, {0: lab, 1: 1 - lab})
    kint = np.array([100.0, 100.0])
    out = rv.reassignment(a, np.array([0, 1]), kint, np.array([0.01, 0.01]), np.array([16.0, 16.0]))
    c = out["comparisons"][0]
    assert c["reassignment"] and c["set_gap"] < 1e-9 and c["assignment_gap"] > 2.5


def test_a_genuine_change_is_not_a_reassignment():
    n = 200
    x = np.zeros((n, 2))
    x[: n // 2] = [3.0, 6.0]
    x[n // 2:] = [5.0, 8.0]
    lab = np.r_[np.zeros(n // 2, int), np.ones(n // 2, int)]
    a = _fake(x, {0: lab, 1: lab})
    out = rv.reassignment(a, np.array([0, 1]), np.array([100.0, 100.0]), np.array([0.01, 0.01]),
                          np.array([16.0, 16.0]))
    assert not out["comparisons"][0]["reassignment"]


def test_rates_beyond_the_window_cannot_be_ordered():
    # both values far below the fast limit: the data cannot tell them apart, so no reassignment is claimed
    lr = rv._clipped_ln_rates(np.array([0.0, 0.5]), np.array([1e5, 1e5]), 0.01, 16.0)
    assert lr[0] == lr[1]


@requires_gr1
def test_gr1_reassignments_and_back_exchange_loss():
    a = ident.analyse(load_run(str(GR1)), keep_p=0.05, runs="all")
    d = rv.diagnose(a, ident.coupling(a))
    rows = {r["residue"]: r for r in d["residues"]}
    # residues 42 and 45 trade the same two rates within block 42-46
    blk = next(b for b in d["blocks"] if 42 in b["residues"])
    assert any(c["reassignment"] and {42, 45} <= set(c["moved"]) for c in blk["comparisons"])
    # 13 and 15 sit in different blocks and swap their rates
    assert 15 in rows[13]["swapped_with"]
    # S2 loses its label to back-exchange in every peptide that reports it
    assert "back-exchange" in rows[2]["causes"]
    # the main reason: back-exchange outranks the block for S2, W37 sits below its window, E47 is unprotected
    assert rows[2]["main_cause"] == "back-exchange" and rows[2]["family"] == "out_of_reach"
    assert rows[37]["main_cause"] == "window"
    assert rows[47]["main_cause"] == "unprotected" and rows[47]["family"] == "real"
    assert rows[12]["main_cause"] is None                      # determined: nothing to explain
    # every undetermined residue gets a cause; at most a few stay unexplained
    assert d["cause_counts"]["unexplained"] <= 2
