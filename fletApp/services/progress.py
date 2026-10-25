"""
Progress and time-left estimates for long-running fits.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    exPfact.py writes one .pfact file per replicate, named <prefix><i>.pfact
    (or <prefix>.pfact for a single replicate). Those files are counted, and
    only the ones written since the run started are used, so older results in
    the same folder are ignored. The finish times give the progress and the
    time left:

        time left = remaining replicates × average time per replicate so far

    Replicates run `cores` at a time, so this average already includes the
    batching; the estimate is shown only once a full batch has finished.

    An annealing run has one set of replicates per stage, and stage 1 (random
    search) is much slower than the rest, so each stage gets its own rate.
    Later stages are estimated from stages 2 and up only; while stage 1 runs,
    only stage 1's own time left is shown.

Inputs:  the run's output folder, its --out prefix, the replicate count and the
         start time of the run.
Outputs: Progress snapshots for the UI (done, total, time left, label).
"""

from __future__ import annotations

import json
import os
import re
import time
from dataclasses import dataclass
from typing import List, Optional, Sequence, Tuple

NO_FILES_AFTER = 90.0   # seconds before saying that no replicate files were found


@dataclass
class Progress:
    done: int
    total: int
    eta_seconds: Optional[float]     # None until a full batch has finished
    label: str = ""                  # e.g. "Stage 2 of 4"
    determinate: bool = True         # False: nothing to count (single replicate)
    note: str = ""                   # shown instead of "estimating…" when something is wrong

    @property
    def fraction(self) -> Optional[float]:
        if not self.determinate or not self.total:
            return None
        return min(1.0, self.done / self.total)


def estimate_remaining(finish_times: Sequence[float], remaining: int, start: float) -> Optional[float]:
    """Seconds left for *remaining* replicates, from the average time per replicate so far.

    Averaged over the whole run, so the batching by `cores` is already included. The most
    recent finishes are blended in so a slowdown or speed-up shows up after a few batches.
    """
    done = len(finish_times)
    if done == 0:
        return None
    if remaining <= 0:
        return 0.0
    finish_times = sorted(finish_times)
    per_unit = (finish_times[-1] - start) / done
    if done >= 6:
        recent = finish_times[-6:]
        recent_gap = (recent[-1] - recent[0]) / (len(recent) - 1)
        per_unit = 0.5 * per_unit + 0.5 * recent_gap
    return max(0.0, remaining * per_unit)


def format_eta(seconds: Optional[float]) -> str:
    if seconds is None:
        return "estimating…"
    if seconds < 45:
        return "less than a minute left"
    minutes = seconds / 60
    if minutes < 90:
        return f"about {round(minutes)} min left"
    return f"about {minutes / 60:.1f} h left"


def _replicate_finishes(folder: str, prefix: str, n_rep: int, start: float,
                        as_of: float) -> Tuple[List[float], bool]:
    """(finish times of this run's replicates, whether any file with the prefix exists at all)."""
    stem = os.path.basename(prefix)
    directory = os.path.join(folder, os.path.dirname(prefix))
    pattern = re.compile(rf"^{re.escape(stem)}(\d+)\.pfact$")
    try:
        names = os.listdir(directory)
    except OSError:
        return [], False
    any_file = False
    found = {}
    for name in names:
        m = pattern.match(name)
        if not m:
            continue
        any_file = True
        i = int(m.group(1))
        if not 1 <= i <= n_rep:
            continue
        mtime = os.path.getmtime(os.path.join(directory, name))
        if start - 1 <= mtime <= as_of:              # written by this run, up to the cut-off
            found[i] = mtime
    return list(found.values()), any_file


class FitWatcher:
    """Replicates of one exPfact fit, counted from their .pfact files."""

    def __init__(self, folder: str, prefix: str, n_rep: int, start: float, cores: int = 1):
        self.folder, self.prefix = folder, prefix
        self.n_rep = max(1, int(n_rep))
        self.cores = max(1, int(cores))
        self.start = start

    def snapshot(self, as_of: Optional[float] = None) -> Progress:
        as_of = time.time() if as_of is None else as_of
        if self.n_rep == 1:
            return Progress(0, 1, None, determinate=False)
        finish, any_file = _replicate_finishes(self.folder, self.prefix, self.n_rep, self.start, as_of)
        done = len(finish)
        note = ""
        if done == 0 and not any_file and as_of - self.start > NO_FILES_AFTER:
            note = f"no replicate files found for prefix '{os.path.basename(self.prefix)}'"
        eta = estimate_remaining(finish, self.n_rep - done, self.start) if done >= min(self.cores, self.n_rep) else None
        return Progress(done, self.n_rep, eta, label="replicates", note=note)


class AnnealWatcher:
    """Stages of an annealing run: stage k writes <prefix>s<k>_<i>.pfact into <base_dir>/stage<k>/."""

    def __init__(self, base_dir: str, stages: Sequence[dict], start: float, prefix: str, cores: int = 1):
        self.base_dir = base_dir
        self.start = start
        self.cores = max(1, int(cores))
        self.stage_reps = [max(1, int(s.get("rep", 1))) for s in stages]
        self.prefix = prefix
        self.total = sum(self.stage_reps)

    @classmethod
    def from_config(cls, config_path: str, start: float, prefix: str, cores: int = 1,
                    base_dir: Optional[str] = None) -> Optional["AnnealWatcher"]:
        """*base_dir*, when given, overrides the config's base_dir (exPfact.py --base does the same)."""
        try:
            with open(config_path, encoding="utf-8") as fh:
                cfg = json.load(fh)
            return cls(base_dir or cfg["base_dir"], cfg["stages"], start, prefix, cores)
        except (OSError, KeyError, ValueError, TypeError):
            return None

    def _stage_start(self, prev_end: Optional[float]) -> float:
        """When a stage began: when the previous stage's last replicate finished, or the start of the run."""
        return max(self.start, prev_end) if prev_end else self.start

    def snapshot(self, as_of: Optional[float] = None) -> Progress:
        as_of = time.time() if as_of is None else as_of
        n = len(self.stage_reps)
        stage_finish: List[List[float]] = []
        stage_start: List[float] = []
        any_file = False
        prev_end: Optional[float] = None
        current = None
        done_total = 0
        for k in range(1, n + 1):
            folder = os.path.join(self.base_dir, f"stage{k}")
            reps = self.stage_reps[k - 1]
            finish, seen = _replicate_finishes(folder, f"{self.prefix}s{k}_", reps, self.start, as_of)
            any_file = any_file or seen
            begin = self._stage_start(prev_end)
            stage_finish.append(finish)
            stage_start.append(begin)
            done_total += len(finish)
            if len(finish) < reps:
                current = k
                break
            prev_end = max(finish)                      # stage finished: its last replicate
        if current is None:
            return Progress(self.total, self.total, 0.0, label=f"Stage {n} of {n}")

        k = current
        done_here = len(stage_finish[k - 1])
        reps_here = self.stage_reps[k - 1]
        eta_here = None
        if done_here >= min(self.cores, reps_here):
            eta_here = estimate_remaining(stage_finish[k - 1], reps_here - done_here, stage_start[k - 1])
        # Later stages are estimated only from stages 2 and up: stage 1 runs a random search and is
        # much slower, so its rate would overestimate the rest of the run.
        later = sum(self.stage_reps[k:])
        rate_stages = [j for j in range(1, k - 1) if stage_finish[j]]   # finished stages, 2 and up
        eta_later = 0.0
        note = ""
        if later:
            if rate_stages:                             # most recent finished stage (2 and up)
                j = rate_stages[-1]
                rate = (max(stage_finish[j]) - stage_start[j]) / len(stage_finish[j])
            elif k >= 2 and done_here:                  # current stage (2 and up), its own rate
                rate = (max(stage_finish[k - 1]) - stage_start[k - 1]) / done_here
            else:
                rate = None
            if rate is None:
                eta_later = None
                note = "rest of run unknown until stage 2 starts"
            else:
                eta_later = later * rate
        if eta_later is None:                           # show the current stage's own time left
            eta = eta_here
        else:
            eta = None if eta_here is None else eta_here + eta_later
        label = f"Stage {k} of {n}"
        if eta_later is None:
            label += " (this stage only)"
        if done_total == 0 and not any_file and as_of - self.start > NO_FILES_AFTER:
            note = f"no replicate files found for prefix '{self.prefix}'"
        return Progress(done_total, self.total, eta, label=label, note=note)
