"""
Tests for services.progress: counting replicate files and estimating the time left.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Run with:  python -m pytest fletApp/tests -q
"""
from __future__ import annotations

import os
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from services.progress import (  # noqa: E402
    AnnealWatcher, FitWatcher, estimate_remaining, format_eta,
)

REAL_RUN = Path(__file__).resolve().parents[2] / "results" / "test_fletapp"


def _touch(path: str, t: float) -> None:
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    open(path, "w").close()
    os.utime(path, (t, t))


def test_estimate_constant_speed():
    finishes = [10.0 * (i + 1) for i in range(8)]          # one replicate every 10 s
    assert abs(estimate_remaining(finishes, 12, 0.0) - 120.0) < 1e-6


def test_estimate_no_data_and_done():
    assert estimate_remaining([], 5, 0.0) is None
    assert estimate_remaining([1.0], 0, 0.0) == 0.0


def test_format():
    assert format_eta(None) == "estimating…"
    assert format_eta(30) == "less than a minute left"
    assert format_eta(240) == "about 4 min left"
    assert format_eta(3 * 3600) == "about 3.0 h left"


def test_fit_counts_pfact_of_this_run_only():
    d = tempfile.mkdtemp()
    t0 = 1_000_000.0
    _touch(os.path.join(d, "out1.pfact"), t0 - 500)        # earlier run: ignored
    _touch(os.path.join(d, "out2.pfact"), t0 + 5)
    _touch(os.path.join(d, "out3.pfact"), t0 + 9)
    _touch(os.path.join(d, "out9.pfact"), t0 + 9)          # beyond n_rep = 5
    _touch(os.path.join(d, "other2.pfact"), t0 + 9)        # other prefix
    _touch(os.path.join(d, "out_all_scores.csv"), t0 + 9)  # not a replicate
    snap = FitWatcher(d, "out", 5, t0).snapshot(as_of=t0 + 10)
    assert (snap.done, snap.total) == (2, 5)


def test_fit_counts_grow_with_cut_off():
    d = tempfile.mkdtemp()
    t0 = 1_000_000.0
    for i, dt in ((1, 10), (2, 12), (3, 30)):
        _touch(os.path.join(d, f"out{i}.pfact"), t0 + dt)
    w = FitWatcher(d, "out", 4, t0)
    assert w.snapshot(as_of=t0 + 11).done == 1
    assert w.snapshot(as_of=t0 + 20).done == 2
    assert w.snapshot(as_of=t0 + 40).done == 3


def test_eta_waits_for_first_batch():
    d = tempfile.mkdtemp()
    t0 = 1_000_000.0
    _touch(os.path.join(d, "out1.pfact"), t0 + 60)
    w = FitWatcher(d, "out", 10, t0, cores=4)               # 1 done, batch of 4 not finished
    assert w.snapshot(as_of=t0 + 61).eta_seconds is None


def test_fit_single_replicate_is_indeterminate():
    snap = FitWatcher(tempfile.mkdtemp(), "out", 1, 0.0).snapshot(as_of=5.0)
    assert not snap.determinate and snap.fraction is None


def test_no_files_note_after_timeout():
    d = tempfile.mkdtemp()
    snap = FitWatcher(d, "out", 4, 0.0).snapshot(as_of=200.0)
    assert "no replicate files" in snap.note


def test_annealing_custom_prefix_and_stage_timing():
    d = tempfile.mkdtemp()
    t0 = 1_000_000.0
    stages = [{"rep": 2}, {"rep": 3}]
    # stage 1 is slow (random search): 2 replicates at +60 s and +120 s
    _touch(os.path.join(d, "stage1", "test_flet_app_s1_1.pfact"), t0 + 60)
    _touch(os.path.join(d, "stage1", "test_flet_app_s1_2.pfact"), t0 + 120)
    _touch(os.path.join(d, "stage1", "test_flet_app_s1_1.diff"), t0 + 60)   # not a pfact: ignored
    _touch(os.path.join(d, "stage1", "average.pfact"), t0 + 121)           # not replicate: ignored
    w = AnnealWatcher(d, stages, t0, prefix="test_flet_app_")
    snap = w.snapshot(as_of=t0 + 130)
    assert snap.label == "Stage 2 of 2" and (snap.done, snap.total) == (2, 5)
    # stage 2: 30 s per replicate, 3 replicates left
    for i, dt in ((1, 150), (2, 180), (3, 210)):
        _touch(os.path.join(d, "stage2", f"test_flet_app_s2_{i}.pfact"), t0 + dt)
    assert w.snapshot(as_of=t0 + 300).done == 5


def test_annealing_later_stage_ignores_stage1_rate():
    d = tempfile.mkdtemp()
    t0 = 1_000_000.0
    stages = [{"rep": 2}, {"rep": 4}, {"rep": 4}]
    _touch(os.path.join(d, "stage1", "run_s1_1.pfact"), t0 + 100)
    _touch(os.path.join(d, "stage1", "run_s1_2.pfact"), t0 + 200)   # stage 1: 100 s per replicate
    _touch(os.path.join(d, "stage2", "run_s2_1.pfact"), t0 + 230)   # stage 2: 30 s per replicate
    snap = AnnealWatcher(d, stages, t0, prefix="run_").snapshot(as_of=t0 + 240)
    assert snap.label == "Stage 2 of 3" and snap.done == 3
    # 3 left in stage 2 + 4 in stage 3, all at stage 2's 30 s (not stage 1's 100 s)
    assert abs(snap.eta_seconds - 7 * 30) < 1e-6


def test_annealing_stage1_shows_only_its_own_time_left():
    d = tempfile.mkdtemp()
    t0 = 1_000_000.0
    stages = [{"rep": 4}, {"rep": 4}]
    _touch(os.path.join(d, "stage1", "run_s1_1.pfact"), t0 + 100)
    snap = AnnealWatcher(d, stages, t0, prefix="run_").snapshot(as_of=t0 + 110)
    assert snap.label == "Stage 1 of 2 (this stage only)"
    assert abs(snap.eta_seconds - 3 * 100) < 1e-6
    assert "until stage 2" in snap.note


def test_real_annealing_run_replay():
    """Replay whatever annealing run is in results/test_fletapp (skipped if absent): every replicate
    is counted, stage 1 shows only its own time left, and later stages always get an estimate."""
    import json
    import re
    import pytest
    cfg = REAL_RUN / "reg_annealing_config.json"
    last = REAL_RUN / "stage4" / "average.pfact"
    if not (cfg.is_file() and last.is_file()):
        pytest.skip("real annealing run not present")
    stages = json.loads(cfg.read_text())["stages"]
    name = next((n for n in os.listdir(REAL_RUN / "stage4") if re.match(r".+s4_\d+\.pfact$", n)), None)
    if name is None:
        pytest.skip("no replicate files in the real run")
    prefix = re.sub(r"s4_\d+\.pfact$", "", name)
    start, end = os.path.getmtime(cfg) - 1, os.path.getmtime(last)
    w = AnnealWatcher(str(REAL_RUN), stages, start, prefix=prefix)
    assert w.snapshot(as_of=end + 1).done == w.total
    first = w.snapshot(as_of=start + 0.05 * (end - start))
    if first.label.startswith("Stage 1"):
        assert "this stage only" in first.label
    for f in (0.7, 0.8):
        snap = w.snapshot(as_of=start + f * (end - start))
        if not snap.label.startswith("Stage 1"):
            assert snap.eta_seconds is not None and "this stage only" not in snap.label


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("ok", name)
