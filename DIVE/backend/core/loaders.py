"""
DIVE - run-folder artifact loaders.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    Reads every artifact an ExPfact run writes (all.sp, average/median/
    minmax.pfact, diff.list, per-replicate .Dpred/.diff, _all_scores.csv,
    .tau, .bx_pct.csv, _settings.txt) and reconstructs the experimental
    uptake matrix the fit was actually performed against by replaying the
    documented preprocessing chain recorded in the settings file.

    Nothing here re-implements ExPfact science: file parsing is delegated
    to python/read.py wherever a reader exists, and the preprocessing
    replay mirrors python/exPfact.py step for step.

Inputs:
    A path to an ExPfact result folder.

Outputs:
    A cached RunBundle carrying numpy arrays, provenance and an explicit
    list of warnings describing anything that could not be reconstructed.
"""
from __future__ import annotations

import csv
import json
import math
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np

from . import bridge
from .cache import LRUCache
from .units import NON_EXCHANGEABLE

# ── file-name conventions ────────────────────────────────────────────────────
ALL_SP = "all.sp"
DIFF_LIST = "diff.list"
AVERAGE_PFACT = "average.pfact"
MEDIAN_PFACT = "median.pfact"
MINMAX_PFACT = "minmax.pfact"

#: Files whose presence marks a directory as an ExPfact result folder.
RUN_MARKERS = (DIFF_LIST, ALL_SP, AVERAGE_PFACT)


class RunLoadError(RuntimeError):
    """Raised when a directory cannot be interpreted as an ExPfact run."""


# ─────────────────────────────────────────────────────────────────────────────
# Small parsers for formats python/read.py does not expose directly
# ─────────────────────────────────────────────────────────────────────────────

def read_all_sp(path: Path) -> np.ndarray:
    """
    Read all.sp: the accepted top-scoring solution ensemble.

    Rows are ordered by ascending cost (descriptive_statistics.py sorts the
    .diff leaderboard before writing), so row 0 is the best solution.
    """
    rows: list[list[float]] = []
    with open(path) as fh:
        for line in fh:
            parts = line.split()
            if parts:
                rows.append([float(v) for v in parts])
    if not rows:
        raise RunLoadError(f"{path} is empty")
    widths = {len(r) for r in rows}
    if len(widths) != 1:
        raise RunLoadError(
            f"{path} has ragged rows (residue counts {sorted(widths)}); the file is corrupt"
        )
    return np.asarray(rows, dtype=float)


def read_two_column(path: Path) -> np.ndarray:
    """Read a `<index> <value>` file (median.pfact, .tau, .diff) as a 1D array."""
    vals: list[float] = []
    with open(path) as fh:
        for line in fh:
            parts = line.split()
            if len(parts) >= 2:
                vals.append(float(parts[1]))
            elif len(parts) == 1:
                vals.append(float(parts[0]))
    return np.asarray(vals, dtype=float)


def read_three_column(path: Path) -> tuple[np.ndarray, np.ndarray]:
    """Read a `<index> <a> <b>` file (average.pfact, minmax.pfact)."""
    a: list[float] = []
    b: list[float] = []
    with open(path) as fh:
        for line in fh:
            parts = line.split()
            if len(parts) >= 3:
                a.append(float(parts[1]))
                b.append(float(parts[2]))
    return np.asarray(a, dtype=float), np.asarray(b, dtype=float)


def read_diff_list(path: Path) -> list[tuple[str, float]]:
    """Read the diff.list leaderboard as ``[(replicate_stem, mean_cost), ...]``."""
    entries: list[tuple[str, float]] = []
    with open(path) as fh:
        for line in fh:
            parts = line.split()
            if len(parts) >= 2:
                entries.append((Path(parts[0]).stem, float(parts[1])))
    return entries


def read_matrix_file(path: Path) -> tuple[np.ndarray, np.ndarray]:
    """
    Read a `.Dpred`/`.dexp` style matrix: first column time, rest peptides.

    Returns ``(matrix[n_peptides, n_times], times[n_times])``.
    """
    times: list[float] = []
    rows: list[list[float]] = []
    with open(path) as fh:
        for line in fh:
            tokens = line.split()
            if len(tokens) >= 2:
                times.append(float(tokens[0]))
                rows.append([float(v) for v in tokens[1:]])
    if not rows:
        raise RunLoadError(f"{path} contains no data rows")
    return np.asarray(rows, dtype=float).T, np.asarray(times, dtype=float)


def read_scores_csv(path: Path) -> dict[str, list[float]]:
    """
    Read `<prefix>_all_scores.csv` (Replicate, Cost_with_harm, Cost_no_harm).

    Replicates whose Status is failed or not_converged wrote no files and are
    left out; older files without a Status column are read whole.
    """
    replicate: list[float] = []
    with_harm: list[float] = []
    no_harm: list[float] = []
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            if row.get("Status") in ("failed", "not_converged"):
                continue
            replicate.append(float(row.get("Replicate", "nan")))
            with_harm.append(float(row.get("Cost_with_harm", "nan")))
            no_harm.append(float(row.get("Cost_no_harm", "nan")))
    return {
        "replicate": replicate,
        "cost_with_harm": with_harm,
        "cost_no_harm": no_harm,
    }


def read_bx_pct(path: Path) -> dict[str, list[float]]:
    """Read a `.bx_pct.csv` (peptide, start, end, tau_hr, N_amides, D_max_Da, BX_pct)."""
    out: dict[str, list[float]] = {
        "peptide": [], "start": [], "end": [],
        "tau_hr": [], "n_amides": [], "d_max_da": [], "bx_pct": [],
    }
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            out["peptide"].append(float(row["peptide"]))
            out["start"].append(float(row["start"]))
            out["end"].append(float(row["end"]))
            out["tau_hr"].append(float(row["tau_hr"]))
            out["n_amides"].append(float(row["N_amides"]))
            out["d_max_da"].append(float(row["D_max_Da"]))
            out["bx_pct"].append(float(row["BX_pct"]))
    return out


# ─────────────────────────────────────────────────────────────────────────────
# Experimental-data reconstruction
# ─────────────────────────────────────────────────────────────────────────────

def _resolve_input_path(raw: str | None, run_dir: Path, base_dir: str | None) -> Path | None:
    """
    Locate an input file recorded in a settings file.

    Result folders are routinely copied between machines, so the absolute
    path stored at fit time may be stale. Search the recorded location, the
    recorded base directory, the run folder and its parents before giving up.
    """
    if not raw:
        return None
    candidate = Path(raw)
    if candidate.is_file():
        return candidate
    name = candidate.name
    search: list[Path] = []
    if base_dir:
        search.append(Path(base_dir) / name)
    search.append(run_dir / name)
    for parent in list(run_dir.parents)[:4]:
        search.append(parent / name)
    for path in search:
        if path.is_file():
            return path
    return None


def _is_dynamx_state_format(csv_path: Path) -> bool:
    """
    Distinguish a DynamX *state* export from a *cluster* export.

    State exports carry an aggregated ``Uptake`` column; cluster exports
    instead carry the per-charge-state ``Center``/``z`` columns from which
    ExPfact computes uptake itself.
    """
    with open(csv_path, newline="") as fh:
        header = next(csv.reader(fh), [])
    cols = {c.strip() for c in header}
    if "Uptake" in cols and "Center" not in cols:
        return True
    return False


@dataclass
class ExperimentalData:
    """The uptake matrix a run was fitted against, plus how it was derived."""

    dexp: np.ndarray                     # [n_peptides, n_times]
    times_hr: np.ndarray                 # [n_times], hours
    assignments: np.ndarray              # [n_peptides, 3] -> idx, start, end
    max_uptake: np.ndarray | None        # per-peptide denominator, if normalised
    scale: str                           # 'fraction' | 'Da'
    source: str                          # human-readable provenance
    steps: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)
    weights: np.ndarray | None = None    # fit weights, same shape as dexp, when the run used them

    def sq_residuals(self, pred: np.ndarray) -> np.ndarray:
        """(pred - dexp)^2 weighted as in the fit's cost, 0 where dexp is missing."""
        valid = ~np.isnan(self.dexp)
        sq = np.where(valid, (pred - np.nan_to_num(self.dexp)) ** 2, 0.0)
        return sq * self.weights if self.weights is not None else sq


def reconstruct_experimental(
    settings: dict[str, Any],
    run_dir: Path,
) -> ExperimentalData | None:
    """
    Rebuild the experimental uptake matrix that was fed to the optimiser.

    Replays, in order, the preprocessing exPfact.py applies: DynamX
    normalisation (or a plain .dexp read), peptide exclusion, and the
    last-timepoint removal performed by BX 'maxd' mode and by BX joint mode
    with drop-last. Every applied step is recorded so the UI can show the
    user exactly what was reproduced.
    """
    base = settings.get("base")
    steps: list[str] = []
    warnings: list[str] = []

    dynamix_raw = settings.get("dynamix_file")
    dexp_raw = settings.get("dexp_file")

    dexp: np.ndarray
    times: np.ndarray
    assignments: np.ndarray | None
    max_uptake: np.ndarray | None = None
    norm_method = settings.get("dynamix_norm_method")

    if dynamix_raw:
        csv_path = _resolve_input_path(dynamix_raw, run_dir, base)
        if csv_path is None:
            return None
        state = settings.get("dynamix_state")
        d2o = settings.get("dynamix_d2o_perc")
        in_unit = settings.get("dynamix_input_time_unit") or "min"
        reader = (
            bridge.read_dynamix_state
            if _is_dynamx_state_format(csv_path)
            else bridge.read_dynamix
        )
        dexp, times, assignments, max_uptake = reader(
            csv_path, state, norm_method, d2o, in_unit, "hr"
        )
        fmt = "state" if reader is bridge.read_dynamix_state else "cluster"
        source = f"DynamX {fmt} CSV: {csv_path.name} [state={state}, norm={norm_method}]"
        steps.append(f"Parsed DynamX {fmt} export, normalisation method {norm_method}")
        if norm_method == "2":
            steps.append("Last timepoint consumed as the fully-deuterated reference")
    elif dexp_raw:
        dexp_path = _resolve_input_path(dexp_raw, run_dir, base)
        if dexp_path is None:
            return None
        dexp, times = bridge.read_dexp(dexp_path)
        source = f".dexp file: {dexp_path.name}"
        steps.append("Read uptake matrix from .dexp")
        ass_path = _resolve_input_path(settings.get("assignments"), run_dir, base)
        assignments = bridge.read_assignments(ass_path) if ass_path else None
        norm_method = None
    else:
        return None

    scale = "Da" if (norm_method in (None, "3")) else "fraction"
    if not dynamix_raw and settings.get("dexp_scale") == "fraction":
        scale = "fraction"   # a legacy 0-1 .dexp the fit rescaled by N_j (--dexp-scale fraction)

    # ── fit weights (exPfact.py --weights): same rows/columns as the uptake ──
    weights = None
    if settings.get("weights_file"):
        w_path = _resolve_input_path(settings.get("weights_file"), run_dir, base)
        if w_path is None:
            warnings.append(
                "The fit used a weights file that cannot be found; residuals are shown "
                "unweighted and will not reproduce the fit's cost."
            )
        else:
            weights, _ = bridge.read_dexp(w_path)
            if weights.shape != dexp.shape:
                warnings.append(
                    f"The weights file {w_path.name} has shape {weights.shape}, the uptake data "
                    f"{dexp.shape}; weights are ignored."
                )
                weights = None
            else:
                steps.append(f"Fit weights read from {w_path.name}")

    # ── peptide exclusion (exPfact.py: read.filter_peptides) ─────────────────
    exclude = settings.get("exclude")
    if exclude:
        idx = [int(x) for x in str(exclude).split(",") if str(x).strip()]
        if assignments is not None and idx:
            keep = np.array([int(a[0]) not in set(idx) for a in assignments])
            dexp = dexp[keep]
            assignments = assignments[keep]
            if weights is not None:
                weights = weights[keep]
            steps.append(f"Excluded {len(idx)} peptide(s) recorded in the settings file")

    # ── fraction -> daltons by N_j (exPfact.py, absolute-uptake refactor) ────
    # Newer fits scale a normalised fraction back to daltons before fitting and
    # record it only as free text in the settings file, which read.py ignores.
    if scale == "fraction" and _fit_rescaled_by_nj(run_dir):
        nj = _amides_per_peptide(settings, assignments, run_dir)
        if nj is None:
            warnings.append(
                "The fit rescaled fractional uptake to daltons by each peptide's amide "
                "count, but the sequence needed to recount them is unavailable; measured "
                "uptake is shown as a fraction and will not match the predictions."
            )
        else:
            dexp = dexp * nj[:, None]
            scale = "Da"
            steps.append(
                f"Fraction rescaled to daltons by each peptide's exchangeable-amide "
                f"count N_j ({nj.min():.0f}–{nj.max():.0f}), as the fit did"
            )

    # ── last-timepoint removal performed by the BX pathways ──────────────────
    if settings.get("bx_correct"):
        mode = (settings.get("bx_mode") or "").lower()
        if mode == "maxd" and not settings.get("maxd_file"):
            dexp = dexp[:, :-1]
            times = times[:-1]
            weights = weights[:, :-1] if weights is not None else None
            steps.append("BX 'maxd' mode: last timepoint used as MaxD and removed from the fit")
        elif mode == "joint" and settings.get("bx_joint_drop_last"):
            dexp = dexp[:, :-1]
            times = times[:-1]
            weights = weights[:, :-1] if weights is not None else None
            steps.append("BX joint mode with drop-last: last timepoint removed from the fit")

    if settings.get("interpolate"):
        warnings.append(
            "The fit used PCHIP interpolation of missing points; the reconstructed "
            "matrix shows the measured values, not the interpolated ones."
        )
    if settings.get("kinetic_fill"):
        warnings.append(
            "The fit used 1-phase kinetic gap filling; the reconstructed matrix "
            "shows the measured values, not the filled ones."
        )

    if assignments is None:
        assignments = np.array(
            [[i + 1, 0, 0] for i in range(dexp.shape[0])], dtype=int
        )
        warnings.append(
            "No peptide assignments were recorded for this run; peptide residue "
            "ranges are unknown and residue-anchored plots are unavailable."
        )

    return ExperimentalData(
        dexp=dexp,
        times_hr=times,
        assignments=np.asarray(assignments, dtype=int),
        max_uptake=max_uptake,
        scale=scale,
        source=source,
        steps=steps,
        warnings=warnings,
        weights=weights,
    )


# ─────────────────────────────────────────────────────────────────────────────
# The run bundle
# ─────────────────────────────────────────────────────────────────────────────

@dataclass
class RunBundle:
    """Everything DIVE knows about one ExPfact result folder."""

    path: Path
    prefix: str
    settings: dict[str, Any]
    warnings: list[str]

    sequence: str | None
    n_residues: int

    ensemble: np.ndarray | None          # all.sp [n_solutions, n_residues]
    mean_lnp: np.ndarray | None
    sd_lnp: np.ndarray | None
    median_lnp: np.ndarray | None
    min_lnp: np.ndarray | None
    max_lnp: np.ndarray | None

    leaderboard: list[tuple[str, float]]
    scores: dict[str, list[float]] | None

    tau_hr: np.ndarray | None
    bx_pct: dict[str, list[float]] | None

    experimental: ExperimentalData | None
    best_dpred: np.ndarray | None        # [n_peptides, n_times]
    best_dpred_times_hr: np.ndarray | None
    best_diff: np.ndarray | None         # per-peptide residual of the best run

    # ── convenience accessors ────────────────────────────────────────────────
    @property
    def best_lnp(self) -> np.ndarray | None:
        """Best solution: row 0 of all.sp (diff.list is sorted ascending by cost)."""
        if self.ensemble is None or self.ensemble.size == 0:
            return None
        return self.ensemble[0]

    @property
    def best_replicate(self) -> str | None:
        """Stem of the top-ranked replicate, e.g. ``no_bx_no_reg69``."""
        return self.leaderboard[0][0] if self.leaderboard else None

    @property
    def assignments(self) -> np.ndarray | None:
        return self.experimental.assignments if self.experimental else None

    @property
    def n_peptides(self) -> int:
        if self.experimental is not None:
            return int(self.experimental.dexp.shape[0])
        if self.best_dpred is not None:
            return int(self.best_dpred.shape[0])
        return 0

    @property
    def temperature(self) -> float | None:
        return self.settings.get("temperature")

    @property
    def uptake_scale(self) -> str:
        """'Da' when the fit ran on raw daltons, 'fraction' when normalised."""
        if self.experimental is not None:
            return self.experimental.scale
        norm = self.settings.get("dynamix_norm_method")
        return "Da" if norm in (None, "3") else "fraction"

    def coverage_mask(self) -> np.ndarray:
        """
        Boolean mask of residues covered by at least one peptide, honouring
        the run's own n_term_exclude (the first amide of a peptide cannot
        report, so it is not 'covered' in the sense that matters for a fit).
        """
        mask = np.zeros(self.n_residues, dtype=bool)
        ass = self.assignments
        if ass is None:
            return mask
        skip = int(self.settings.get("n_term_exclude", 1) or 0)
        for _, start, end in ass:
            lo = max(int(start) + skip - 1, 0)
            hi = min(int(end), self.n_residues)
            if hi > lo:
                mask[lo:hi] = True
        return mask

    def replicate_pfact_path(self, stem: str) -> Path:
        return self.path / f"{stem}.pfact"

    def replicate_dpred_path(self, stem: str) -> Path:
        return self.path / f"{stem}.Dpred"

    def replicate_diff_path(self, stem: str) -> Path:
        return self.path / f"{stem}.diff"

    @property
    def per_replicate_tau(self) -> bool:
        """Joint BX mode fits one tau vector per replicate."""
        return bool(self.settings.get("bx_correct")) and \
            (self.settings.get("bx_mode") or "").lower() == "joint"

    def tau_for(self, stem: str | None) -> np.ndarray | None:
        """The tau belonging to replicate *stem* (its own .tau in joint mode), else the run's."""
        if stem:
            own = self.path / f"{stem}.tau"
            if own.is_file():
                return read_two_column(own)
        return self.tau_hr


def _fit_rescaled_by_nj(run_dir: Path) -> bool:
    """Whether the fit rescaled a fraction to daltons by N_j: from <prefix>_run.json
    when the run wrote one, else from the settings file's text (older runs)."""
    for manifest in sorted(run_dir.glob("*_run.json")):
        try:
            model = json.loads(manifest.read_text()).get("model", {})
        except (OSError, ValueError):
            continue
        if "uptake_scale_input" in model:
            return str(model["uptake_scale_input"]).startswith("fraction")
    path = _find_settings(run_dir)
    if path is None:
        return False
    try:
        text = path.read_text(errors="replace")
    except OSError:
        return False
    return any(
        line.startswith("Uptake scale fitted:") and "N_j" in line
        for line in text.splitlines()
    )


def _amides_per_peptide(
    settings: dict[str, Any], assignments: np.ndarray | None, run_dir: Path,
) -> np.ndarray | None:
    """Exchangeable amides per peptide, counted exactly as the forward model counts them."""
    seq_path = _resolve_input_path(settings.get("sequence_file"), run_dir, settings.get("base"))
    temp, ph = settings.get("temperature"), settings.get("pH")
    if assignments is None or seq_path is None or temp is None or ph is None:
        return None
    seq = bridge.read_seq(seq_path)
    kint, _ = bridge.calculate_kint_for_sequence(1, len(seq), seq, float(temp), float(ph))
    kint = np.asarray(kint, float)
    nte = int(settings.get("n_term_exclude", 1) or 0)
    out = np.zeros(len(assignments))
    for i, (_, start, end) in enumerate(assignments):
        out[i] = sum(1 for j in range(int(start) + nte - 1, int(end))
                     if 0 <= j < len(kint) and kint[j] >= 0)
    return out


def _find_settings(run_dir: Path) -> Path | None:
    candidates = sorted(run_dir.glob("*_settings.txt"))
    return candidates[0] if candidates else None


def _infer_prefix(run_dir: Path, leaderboard: list[tuple[str, float]]) -> str:
    settings_file = _find_settings(run_dir)
    if settings_file:
        return settings_file.name[: -len("_settings.txt")]
    if leaderboard:
        return leaderboard[0][0].rstrip("0123456789")
    return run_dir.name


def _load_global_tau(run_dir: Path) -> np.ndarray | None:
    """
    Load the run-level tau: the fallback when the best replicate has no
    ``<stem>.tau`` of its own (MaxD mode, where tau is shared by every
    replicate). It is the ``.tau`` file whose stem does not match a .pfact.
    exPfact.py rewrites it with the best replicate's tau after a
    multi-replicate run; older joint-mode runs stored replicate 1's tau
    there, which is why load_run prefers ``<best stem>.tau``.
    """
    pfact_stems = {p.stem for p in run_dir.glob("*.pfact")}
    tau_files = sorted(run_dir.glob("*.tau"))
    globals_ = [f for f in tau_files if f.stem not in pfact_stems]
    if globals_:
        return read_two_column(globals_[0])
    return None


def is_run_folder(path: Path) -> bool:
    """True when *path* looks like an ExPfact result folder."""
    return path.is_dir() and any((path / marker).is_file() for marker in RUN_MARKERS)


# module-level cache: resolved path -> (signature, bundle)
_CACHE = LRUCache(16)     # path -> (signature, RunBundle)


def _signature(run_dir: Path) -> tuple:
    """Cheap fingerprint so an edited run folder is reloaded automatically."""
    parts = []
    for name in (DIFF_LIST, ALL_SP, AVERAGE_PFACT):
        f = run_dir / name
        parts.append(f.stat().st_mtime_ns if f.is_file() else 0)
    settings = _find_settings(run_dir)
    parts.append(settings.stat().st_mtime_ns if settings else 0)
    return tuple(parts)


def load_run(path: str | Path, use_cache: bool = True) -> RunBundle:
    """Load (and cache) every artifact of the ExPfact run folder at *path*."""
    run_dir = Path(path).expanduser().resolve()
    with _CACHE.key_lock(str(run_dir)):   # concurrent requests for one run load it once
        return _load_run(run_dir, use_cache)


def _load_run(run_dir: Path, use_cache: bool) -> RunBundle:
    if not run_dir.is_dir():
        raise RunLoadError(f"{run_dir} is not a directory")
    if not is_run_folder(run_dir):
        raise RunLoadError(
            f"{run_dir} does not look like an ExPfact result folder "
            f"(expected one of {', '.join(RUN_MARKERS)})"
        )

    key = str(run_dir)
    sig = _signature(run_dir)
    if use_cache and key in _CACHE and _CACHE[key][0] == sig:
        return _CACHE[key][1]

    warnings: list[str] = []

    # ── leaderboard and settings ─────────────────────────────────────────────
    leaderboard: list[tuple[str, float]] = []
    if (run_dir / DIFF_LIST).is_file():
        leaderboard = read_diff_list(run_dir / DIFF_LIST)
    else:
        warnings.append("diff.list is missing; the best replicate cannot be identified.")

    prefix = _infer_prefix(run_dir, leaderboard)
    settings_file = _find_settings(run_dir)
    if settings_file:
        settings = bridge.read_fitting_settings(settings_file)
    else:
        settings = {}
        warnings.append(
            "No *_settings.txt found; fit provenance (temperature, pH, "
            "normalisation, back-exchange) is unknown and unit conversions "
            "that need it are disabled."
        )

    # ── solution ensemble and its summaries ──────────────────────────────────
    ensemble = read_all_sp(run_dir / ALL_SP) if (run_dir / ALL_SP).is_file() else None
    if ensemble is None:
        warnings.append("all.sp is missing; ensemble uncertainty is unavailable.")

    mean_lnp = sd_lnp = median_lnp = min_lnp = max_lnp = None
    if (run_dir / AVERAGE_PFACT).is_file():
        mean_lnp, sd_lnp = read_three_column(run_dir / AVERAGE_PFACT)
    if (run_dir / MEDIAN_PFACT).is_file():
        median_lnp = read_two_column(run_dir / MEDIAN_PFACT)
    if (run_dir / MINMAX_PFACT).is_file():
        min_lnp, max_lnp = read_three_column(run_dir / MINMAX_PFACT)

    n_residues = 0
    for arr in (ensemble[0] if ensemble is not None else None, mean_lnp, median_lnp):
        if arr is not None:
            n_residues = len(arr)
            break

    # ── sequence ─────────────────────────────────────────────────────────────
    sequence = None
    seq_path = _resolve_input_path(
        settings.get("sequence_file"), run_dir, settings.get("base")
    )
    if seq_path:
        sequence = bridge.read_seq(seq_path)
        if n_residues and len(sequence) != n_residues:
            warnings.append(
                f"Sequence length ({len(sequence)}) does not match the fitted "
                f"residue count ({n_residues}); the sequence file may not belong "
                f"to this run."
            )
    if n_residues == 0 and sequence:
        n_residues = len(sequence)

    # ── back-exchange artifacts ──────────────────────────────────────────────
    tau_hr = None
    best_stem = leaderboard[0][0] if leaderboard else None
    if best_stem and (run_dir / f"{best_stem}.tau").is_file():
        tau_hr = read_two_column(run_dir / f"{best_stem}.tau")
    else:
        tau_hr = _load_global_tau(run_dir)

    bx_pct = None
    bx_files = sorted(run_dir.glob("*.bx_pct.csv"))
    if bx_files:
        bx_pct = read_bx_pct(bx_files[0])

    # ── replicate cost distribution ──────────────────────────────────────────
    scores = None
    score_files = sorted(run_dir.glob("*_all_scores.csv"))
    if score_files:
        scores = read_scores_csv(score_files[0])

    # ── best replicate predictions ───────────────────────────────────────────
    best_dpred = best_times = best_diff = None
    if best_stem:
        dpred_path = run_dir / f"{best_stem}.Dpred"
        if dpred_path.is_file():
            best_dpred, best_times = read_matrix_file(dpred_path)
        else:
            warnings.append(f"{dpred_path.name} is missing; predicted uptake is unavailable.")
        diff_path = run_dir / f"{best_stem}.diff"
        if diff_path.is_file():
            best_diff = read_two_column(diff_path)

    # ── experimental data ────────────────────────────────────────────────────
    experimental = None
    if settings:
        try:
            experimental = reconstruct_experimental(settings, run_dir)
        except Exception as exc:  # a bad source file must not kill the run
            warnings.append(f"Experimental data could not be reconstructed: {exc}")
        if experimental is None:
            warnings.append(
                "The experimental source recorded in the settings file could not "
                "be located, so measured uptake cannot be shown for this run."
            )
        else:
            warnings.extend(experimental.warnings)

    # ── consistency check: reconstructed dexp vs the run's own predictions ───
    if experimental is not None and best_dpred is not None:
        exp_shape = experimental.dexp.shape
        pred_shape = best_dpred.shape
        if exp_shape != pred_shape:
            warnings.append(
                f"Reconstructed measured uptake {exp_shape} does not match the "
                f"predicted matrix {pred_shape}. Measured and predicted values are "
                f"not aligned and must not be compared for this run."
            )
        elif best_times is not None and len(best_times) == len(experimental.times_hr):
            drift = np.max(np.abs(best_times - experimental.times_hr))
            scale = max(float(np.max(np.abs(best_times))), 1e-12)
            if drift / scale > 1e-3:
                warnings.append(
                    f"Reconstructed timepoints differ from the predicted ones by up "
                    f"to {drift:.4g} hr; check that the recorded input time unit is correct."
                )

    bundle = RunBundle(
        path=run_dir,
        prefix=prefix,
        settings=settings,
        warnings=warnings,
        sequence=sequence,
        n_residues=int(n_residues),
        ensemble=ensemble,
        mean_lnp=mean_lnp,
        sd_lnp=sd_lnp,
        median_lnp=median_lnp,
        min_lnp=min_lnp,
        max_lnp=max_lnp,
        leaderboard=leaderboard,
        scores=scores,
        tau_hr=tau_hr,
        bx_pct=bx_pct,
        experimental=experimental,
        best_dpred=best_dpred,
        best_dpred_times_hr=best_times,
        best_diff=best_diff,
    )
    _CACHE[key] = (sig, bundle)
    return bundle


def clear_cache() -> None:
    """Drop every cached run (used by the explicit 'reload' action)."""
    _CACHE.clear()
