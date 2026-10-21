"""
DIVE - the full replicate ensemble and a gated forward-model scorer.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    ExPfact writes one ``<stem>.pfact`` / ``<stem>.Dpred`` pair per
    replicate, but ``all.sp`` keeps only the best quarter. Which quarter is
    an arbitrary cut on a cost curve that is usually flat across it, so the
    ensemble analyses read every replicate instead.

    Every replicate is scored from its own stored prediction: the
    per-peptide sum of squared residuals (SSR) against the reconstructed
    measurement. Summing and dividing by the peptide count must give back
    the optimiser's own recorded cost; the check is reported, and a run
    whose predictions do not reproduce it is refused rather than analysed.

    Profiles that are not runs (a mean, a median) are scored by pushing
    them through the forward model. That path is gated too: it must
    reproduce the best run's stored prediction before its numbers are used.

Inputs:  A RunBundle.
Outputs: A cached ReplicateSet and a NativePredictor.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from . import recompute as rc
from .cache import LRUCache
from .loaders import RunBundle, read_two_column
from .units import NON_EXCHANGEABLE

#: Relative disagreement between the recomputed and the recorded optimiser
#: cost above which a run's stored predictions are not trusted. .Dpred is
#: written with ~7 significant digits, so agreement is ~1e-6 when all is well.
COST_TOLERANCE = 1e-3

#: Relative disagreement between a forward-model prediction and the stored
#: .Dpred above which the forward-model scorer is disabled.
PREDICTION_TOLERANCE = 1e-3


class ReplicateError(RuntimeError):
    """Raised when a run folder cannot supply a usable replicate ensemble."""


def _fast_matrix(path: Path) -> np.ndarray:
    """Whitespace-separated numeric file -> 2-D array, without np.loadtxt's overhead."""
    with open(path) as fh:
        lines = [ln.split() for ln in fh if ln.strip()]
    return np.asarray(lines, dtype=float)


def _read_dpred(path: Path) -> np.ndarray:
    """A .Dpred file as [n_peptides, n_times] (same layout as loaders.read_matrix_file)."""
    raw = _fast_matrix(path)
    if raw.ndim != 2 or raw.shape[1] < 2:
        raise ReplicateError(f"{path.name} is not a prediction matrix")
    return raw[:, 1:].T


def _replicate_stems(bundle: RunBundle) -> list[str]:
    """Every replicate the run wrote, in leaderboard order when there is one."""
    stems = [name for name, _ in bundle.leaderboard]
    if stems:
        return stems
    prefix = re.escape(bundle.prefix or "")
    pattern = re.compile(rf"^{prefix}(\d+)\.pfact$")
    found = [p.stem for p in bundle.path.glob("*.pfact") if pattern.match(p.name)]
    return sorted(found, key=lambda s: int(re.search(r"(\d+)$", s).group(1)))


# ─────────────────────────────────────────────────────────────────────────────
# Native-scale forward model
# ─────────────────────────────────────────────────────────────────────────────

@dataclass
class NativePredictor:
    """
    The forward model expressed in the scale the fit was run on.

    ExPfact has fitted fractions, daltons, and fractions rescaled to daltons
    by each peptide's amide count. Rather than reproduce that decision tree,
    the model's raw output is calibrated per peptide against the best run's
    own stored prediction; the calibration is accepted only when it makes
    the two agree to PREDICTION_TOLERANCE.
    """

    bundle: RunBundle
    ctx: rc.KineticContext
    scale: np.ndarray                  # per-peptide factor, raw model -> native scale
    residual: float                    # max relative disagreement after calibration
    calibrated: bool                   # scale differs from 1 somewhere
    notes: list[str] = field(default_factory=list)

    def raw(self, lnp: np.ndarray, times_hr: np.ndarray, tau_hr: np.ndarray | None = None) -> np.ndarray:
        bundle, ctx = self.bundle, self.ctx
        ass = bundle.assignments
        if bundle.settings.get("bx_correct") and ctx.kback is not None:
            tau = bundle.tau_hr if tau_hr is None else tau_hr
            return rc.predict_da_bx(lnp, tau, ctx, ass, times_hr)
        return rc.predict_fraction(lnp, ctx, ass, times_hr)

    def predict(self, lnp: np.ndarray, times_hr: np.ndarray, tau_hr: np.ndarray | None = None) -> np.ndarray:
        return self.raw(lnp, times_hr, tau_hr) * self.scale[:, None]


def native_predictor(bundle: RunBundle, kint_reference: str | None = None) -> NativePredictor:
    """Build and validate the forward model for *bundle*; raises RecomputeError if it cannot be trusted."""
    exp = bundle.experimental
    if exp is None or bundle.assignments is None:
        raise rc.RecomputeError("Measured uptake and peptide assignments are required.")
    if bundle.best_dpred is None or bundle.best_lnp is None:
        raise rc.RecomputeError("The best run's stored prediction is needed to validate the model.")

    bx = bool(bundle.settings.get("bx_correct")) and bundle.tau_hr is not None
    ctx = rc.build_context(bundle, kint_reference=kint_reference, need_kback=bx)
    stored = bundle.best_dpred
    times = exp.times_hr
    if stored.shape[1] != len(times):
        raise rc.RecomputeError("Stored predictions and measured timepoints do not align.")

    probe = NativePredictor(bundle, ctx, np.ones(stored.shape[0]), np.inf, False)
    raw = probe.raw(bundle.best_lnp, times)

    # Least-squares factor per peptide; a peptide predicted as all-zero keeps 1.
    num = np.nansum(raw * stored, axis=1)
    den = np.nansum(raw * raw, axis=1)
    scale = np.where(den > 0, num / np.where(den > 0, den, 1.0), 1.0)
    # Snap factors that are 1 to within noise, so an uncalibrated model reads as such.
    scale = np.where(np.abs(scale - 1.0) < 1e-4, 1.0, scale)
    calibrated_pred = raw * scale[:, None]
    ref = max(float(np.nanmax(np.abs(stored))), 1e-12)
    residual = float(np.nanmax(np.abs(calibrated_pred - stored)) / ref)
    if residual > PREDICTION_TOLERANCE:
        raise rc.RecomputeError(
            f"The forward model does not reproduce this run's stored prediction "
            f"(relative disagreement {residual:.2g}); profiles that are not runs "
            f"cannot be scored."
        )
    calibrated = bool(np.any(scale != 1.0))
    notes = list(ctx.notes)
    if calibrated:
        notes.append(
            "The fit's uptake scale was recovered per peptide from the best run's "
            "stored prediction (e.g. a fraction rescaled to daltons by the amide count)."
        )
    return NativePredictor(bundle, ctx, scale, residual, calibrated, notes)


# ─────────────────────────────────────────────────────────────────────────────
# Replicate set
# ─────────────────────────────────────────────────────────────────────────────

@dataclass
class ReplicateSet:
    """Every replicate of a run: its profile, its per-peptide misfit and its predictions."""

    stems: list[str]
    lnp: np.ndarray                    # [n_runs, n_residues]
    ssr: np.ndarray                    # [n_runs, n_peptides], Da² or fraction²
    cost: np.ndarray                   # [n_runs] = ssr.sum(1) / n_peptides
    predictions: np.ndarray            # [n_runs, n_peptides, n_times]
    recorded_cost: np.ndarray | None   # optimiser's own record, when available
    cost_check: float | None           # max relative |recomputed − recorded|
    skipped: list[str]
    n_points: int                      # valid (peptide, time) cells
    lower_bound: float
    upper_bound: float

    @property
    def n_runs(self) -> int:
        return int(self.lnp.shape[0])

    @property
    def n_peptides(self) -> int:
        return int(self.ssr.shape[1])

    @property
    def best(self) -> int:
        return int(np.argmin(self.cost))


_CACHE = LRUCache(16)     # path -> (signature, ReplicateSet)


def _recorded_costs(bundle: RunBundle, stems: list[str]) -> np.ndarray | None:
    """Optimiser cost per stem, from ``*_all_scores.csv`` (without the harmonic term)."""
    scores = bundle.scores
    if not scores or "replicate" not in scores:
        return None
    column = scores.get("cost_no_harm") or scores.get("cost_with_harm")
    if column is None:
        return None
    by_id = {int(r): float(c) for r, c in zip(scores["replicate"], column)}
    out = np.full(len(stems), np.nan)
    for i, stem in enumerate(stems):
        m = re.search(r"(\d+)$", stem)
        if m and int(m.group(1)) in by_id:
            out[i] = by_id[int(m.group(1))]
    return out if np.isfinite(out).any() else None


def load_replicates(bundle: RunBundle) -> ReplicateSet:
    """Read (and cache) every replicate of *bundle*."""
    with _CACHE.key_lock(str(bundle.path)):
        return _load_replicates(bundle)


def _load_replicates(bundle: RunBundle) -> ReplicateSet:
    key = str(bundle.path)
    sig = (len(bundle.leaderboard), bundle.leaderboard[0] if bundle.leaderboard else None,
           bundle.path.stat().st_mtime_ns)
    hit = _CACHE.get(key)
    if hit and hit[0] == sig:
        return hit[1]

    exp = bundle.experimental
    if exp is None:
        raise ReplicateError(
            "Measured uptake could not be reconstructed for this run, so replicates "
            "cannot be scored against the data."
        )
    stems = _replicate_stems(bundle)
    if len(stems) < 10:
        raise ReplicateError(
            f"Only {len(stems)} replicate(s) found; ensemble analysis needs at least 10."
        )

    dexp = exp.dexp
    valid = ~np.isnan(dexp)
    n_pep = dexp.shape[0]

    profiles, ssr, preds, kept, skipped = [], [], [], [], []
    for stem in stems:
        pf, dp = bundle.replicate_pfact_path(stem), bundle.replicate_dpred_path(stem)
        if not (pf.is_file() and dp.is_file()):
            skipped.append(stem)
            continue
        pred = _read_dpred(dp)
        if pred.shape != dexp.shape:
            skipped.append(stem)
            continue
        prof = _fast_matrix(pf)
        profiles.append(prof[:, 1])
        preds.append(pred)
        ssr.append(exp.sq_residuals(pred).sum(axis=1))   # weighted like the fit's cost
        kept.append(stem)

    if len(kept) < 10:
        raise ReplicateError(
            f"Only {len(kept)} replicate(s) have both a .pfact and a .Dpred matching "
            f"the measured data; ensemble analysis needs at least 10."
        )

    widths = {p.size for p in profiles}
    if len(widths) != 1:
        raise ReplicateError("Replicate profiles have different residue counts.")

    ssr_arr = np.asarray(ssr)
    cost = ssr_arr.sum(axis=1) / n_pep
    order = np.argsort(cost, kind="stable")
    stems_sorted = [kept[i] for i in order]
    recorded = _recorded_costs(bundle, stems_sorted)
    cost_sorted = cost[order]

    check = None
    if recorded is not None:
        ok = np.isfinite(recorded) & (recorded > 0)
        if ok.any():
            check = float(np.max(np.abs(cost_sorted[ok] - recorded[ok]) / recorded[ok]))
            if check > COST_TOLERANCE:
                raise ReplicateError(
                    f"Scoring the stored predictions against the reconstructed data does "
                    f"not reproduce the optimiser's recorded cost (relative disagreement "
                    f"{check:.2g}). The measured data DIVE rebuilt are not the data this "
                    f"run was fitted to, so its ensemble cannot be analysed."
                )

    settings = bundle.settings
    result = ReplicateSet(
        stems=stems_sorted,
        lnp=np.asarray(profiles)[order],
        ssr=ssr_arr[order],
        cost=cost_sorted,
        predictions=np.asarray(preds)[order],
        recorded_cost=recorded,
        cost_check=check,
        skipped=skipped,
        n_points=int(valid.sum()),
        lower_bound=float(settings.get("lower_bound") or 0.0),
        upper_bound=float(settings.get("upper_bound") or 20.0),
    )
    _CACHE[key] = (sig, result)
    return result


def replicate_tau(bundle: RunBundle, stem: str) -> np.ndarray | None:
    """A replicate's own fitted τ (joint back-exchange mode), if it wrote one."""
    path = bundle.path / f"{stem}.tau"
    return read_two_column(path) if path.is_file() else None


def free_residues(bundle: RunBundle, lnp: np.ndarray) -> np.ndarray:
    """Residues the fit actually optimised: exchangeable and covered by a peptide."""
    covered = bundle.coverage_mask()
    if covered.size != lnp.shape[1]:
        covered = np.ones(lnp.shape[1], dtype=bool)
    return (lnp[0] != NON_EXCHANGEABLE) & covered


def clear_cache() -> None:
    _CACHE.clear()
