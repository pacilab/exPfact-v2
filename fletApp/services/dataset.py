"""
HDX dataset loading and summary statistics for the data overview panel.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Loads uptake data the same way exPfact.py does (legacy .dexp + .ass via
    read_dexp/read_assignments, or a DynamX CSV via read_dynamix /
    read_dynamix_state) and computes the numbers shown on the fitting page:
    peptide count, time points, sequence coverage, redundancy, gaps,
    peptide lengths and missing values. Pure functions, no GUI code.
"""

from __future__ import annotations

import os
from dataclasses import dataclass, field
from typing import List, Optional, Tuple

import numpy as np

import services.paths  # noqa: F401  (puts python/ on sys.path)


@dataclass
class Dataset:
    dexp: np.ndarray                 # (n_peptides, n_times)
    times: np.ndarray                # (n_times,)
    assignments: np.ndarray          # (n_peptides, 3): idx, start, end (1-based)
    sequence: Optional[str] = None
    source: str = ""                 # "dexp" or "dynamx"
    source_label: str = ""
    time_unit: str = "hr"
    uptake_unit: str = "fraction"    # "fraction" or "Da"
    state: Optional[str] = None
    csv_format: Optional[str] = None  # "cluster" / "state" for DynamX
    n_states: int = 0
    notes: List[str] = field(default_factory=list)
    issues: List[str] = field(default_factory=list)   # problems that block a fit

    @property
    def is_fit_ready(self) -> bool:
        return not self.issues

    @property
    def n_peptides(self) -> int:
        return int(self.dexp.shape[0])

    @property
    def n_times(self) -> int:
        return int(self.dexp.shape[1])

    def peptide_seq(self, i: int) -> str:
        if not self.sequence:
            return ""
        _, s, e = self.assignments[i]
        return self.sequence[int(s) - 1:int(e)]


@dataclass
class Summary:
    n_peptides: int
    n_used: int
    n_times: int
    times: np.ndarray
    seq_len: int
    seq_len_known: bool
    covered: int
    coverage_pct: float
    redundancy: np.ndarray           # per residue, length seq_len
    mean_redundancy: float
    max_redundancy: int
    gaps: List[Tuple[int, int]]
    pep_len_min: int
    pep_len_mean: float
    pep_len_max: int
    n_missing: int
    n_values: int
    uptake_min: float
    uptake_max: float
    n_prolines: int
    excluded: int = 0


# ── loading ─────────────────────────────────────────────────────────────────

def detect_csv_format(csv_path: str) -> str:
    """'cluster' (Center/z columns) or 'state' (Uptake column) DynamX CSV."""
    from read import detect_dynamix_format
    return detect_dynamix_format(csv_path)


def _check(ds: "Dataset", n_term_exclude: int = 1) -> "Dataset":
    """Run the same content checks exPfact.py runs, recording blockers and warnings."""
    from validation import InputError, validate_dataset
    try:
        ds.notes.extend(validate_dataset(ds.dexp, ds.times, ds.assignments, ds.sequence,
                                         n_term_exclude=n_term_exclude))
    except InputError as exc:
        ds.issues.append(str(exc))
    return ds


def read_sequence(path: str) -> Optional[str]:
    if not path or not os.path.isfile(path):
        return None
    from read import read_seq
    return read_seq(path)


def load_dexp(dexp_path: str, ass_path: str, seq_path: str = "", n_term_exclude: int = 1) -> Dataset:
    from read import read_assignments, read_dexp
    dexp, times = read_dexp(dexp_path)
    ass = read_assignments(ass_path)
    if dexp.shape[0] != ass.shape[0]:
        raise ValueError(
            f"The .dexp file has {dexp.shape[0]} peptide columns but the assignments "
            f"file lists {ass.shape[0]} peptides."
        )
    finite = dexp[np.isfinite(dexp)]
    unit = "fraction" if finite.size and finite.max() <= 1.0 + 1e-9 else "Da"
    notes = []
    if unit == "fraction":
        notes.append("Every uptake value is at most 1, so this looks like fractional (0–1) uptake. "
                     "The uptake scale is set to 'Fraction', so the fit rescales it to Da by each "
                     "peptide's amide count; switch it to 'Da' if these are really daltons.")
    return _check(Dataset(
        dexp=dexp, times=times, assignments=ass, sequence=read_sequence(seq_path),
        source="dexp", source_label=os.path.basename(dexp_path),
        time_unit="hr", uptake_unit=unit, notes=notes,
    ), n_term_exclude)


def load_dynamx(csv_path: str, state: str, norm_method: str, d2o_perc: Optional[float],
                input_time_unit: str, seq_path: str = "", n_term_exclude: int = 1) -> Dataset:
    from read import get_dynamix_states, read_dynamix, read_dynamix_state
    fmt = detect_csv_format(csv_path)
    states = get_dynamix_states(csv_path)
    reader = read_dynamix if fmt == "cluster" else read_dynamix_state
    dexp, times, ass, _ = reader(csv_path, state, norm_method, d2o_perc, input_time_unit, "hr")
    notes = []
    if norm_method == "2":
        notes.append("Normalization 2 uses the last timepoint as the fully deuterated "
                     "reference, so it is not shown as a labeling time.")
    return _check(Dataset(
        dexp=dexp, times=times, assignments=ass, sequence=read_sequence(seq_path),
        source="dynamx", source_label=os.path.basename(csv_path),
        time_unit="hr", uptake_unit="Da" if norm_method == "3" else "fraction",
        state=state, csv_format=fmt, n_states=len(states), notes=notes,
    ), n_term_exclude)


# ── summary ─────────────────────────────────────────────────────────────────

def summarize(ds: Dataset, excluded: Optional[List[int]] = None) -> Summary:
    """Summary of the peptides in the fit: excluded peptides (1-based indices) are left out
    of coverage, redundancy, lengths, missing values and uptake range."""
    ass = ds.assignments
    excl = set(int(i) for i in (excluded or []))
    keep = np.array([int(a[0]) not in excl for a in ass], dtype=bool)
    used_ass = ass[keep]
    starts, ends = used_ass[:, 1].astype(int), used_ass[:, 2].astype(int)
    seq_len_known = bool(ds.sequence)
    # the sequence length is a property of the protein, so it still uses every peptide
    seq_len = len(ds.sequence) if ds.sequence else int(ass[:, 2].max()) if len(ass) else 0
    seq_len = max(seq_len, int(ass[:, 2].max()) if len(ass) else 0)

    red = np.zeros(seq_len, dtype=int)
    for s, e in zip(starts, ends):
        if 1 <= s <= e:
            red[s - 1:min(e, seq_len)] += 1
    covered = int((red > 0).sum())
    gaps = _runs(red == 0)

    lengths = ends - starts + 1
    dexp_used = ds.dexp[keep] if len(keep) == ds.dexp.shape[0] else ds.dexp
    finite = dexp_used[np.isfinite(dexp_used)]
    n_pro = ds.sequence.upper().count("P") if ds.sequence else 0
    return Summary(
        n_peptides=ds.n_peptides, n_used=int(keep.sum()), n_times=ds.n_times, times=ds.times,
        seq_len=seq_len, seq_len_known=seq_len_known,
        covered=covered, coverage_pct=100.0 * covered / seq_len if seq_len else 0.0,
        redundancy=red,
        mean_redundancy=float(red[red > 0].mean()) if covered else 0.0,
        max_redundancy=int(red.max()) if seq_len else 0,
        gaps=gaps,
        pep_len_min=int(lengths.min()) if len(lengths) else 0,
        pep_len_mean=float(lengths.mean()) if len(lengths) else 0.0,
        pep_len_max=int(lengths.max()) if len(lengths) else 0,
        n_missing=int(np.isnan(dexp_used).sum()), n_values=int(dexp_used.size),
        uptake_min=float(finite.min()) if finite.size else float("nan"),
        uptake_max=float(finite.max()) if finite.size else float("nan"),
        n_prolines=n_pro, excluded=len(excluded or []),
    )


def _runs(mask: np.ndarray) -> List[Tuple[int, int]]:
    """1-based inclusive (start, end) runs where mask is True."""
    runs, start = [], None
    for i, v in enumerate(mask):
        if v and start is None:
            start = i
        elif not v and start is not None:
            runs.append((start + 1, i))
            start = None
    if start is not None:
        runs.append((start + 1, len(mask)))
    return runs


def fmt_time(t: float) -> str:
    if t == 0:
        return "0"
    if abs(t) < 0.01 or abs(t) >= 1000:
        return f"{t:.2e}"
    return f"{t:.3g}"


def fmt_ranges(runs: List[Tuple[int, int]], limit: int = 6) -> str:
    parts = [f"{a}" if a == b else f"{a}–{b}" for a, b in runs[:limit]]
    if len(runs) > limit:
        parts.append(f"+{len(runs) - limit} more")
    return ", ".join(parts)
