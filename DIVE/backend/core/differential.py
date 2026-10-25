"""
DIVE - differential HDX-MS analysis.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    Comparison of two or more states, at two levels:

    * Peptide-level differential uptake - the classical Woods plot, built
      from replicate-resolved measurements and judged by the hybrid
      significance test. This needs no fit and works on raw DynamX exports.

    * Residue-level differential protection - the difference of two ln(P)
      profiles with a non-parametric interval from the two solution
      ensembles. This is what ExPfact adds over peptide-level software,
      and it is only as trustworthy as the peptide coverage underneath it,
      so coverage travels with the result.

    Two states are only differenced when they are actually comparable.
    Mismatched normalisation, back-exchange treatment or uptake scale
    raises rather than silently producing a difference of incommensurable
    numbers; the caller is told exactly what differs and what the options
    are.

Inputs:
    State specifications - ExPfact run folders and/or plain DynamX exports.

Outputs:
    Plot-ready differential payloads with explicit significance verdicts.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Literal, Sequence

import numpy as np

from . import dynamx, recompute as rc, stats
from .loaders import RunBundle, load_run
from .units import (
    NON_EXCHANGEABLE,
    convert_protection,
    hours_to_time,
    protection_label,
    protection_scale_factor,
    time_label,
    uptake_label,
)
from .util import quiet_nan

MatchMode = Literal["range", "sequence"]
TimeMode = Literal["strict", "nearest", "interpolate"]


class IncompatibleStatesError(ValueError):
    """
    Raised when states cannot be differenced as they stand.

    Carries a structured description of every conflict plus the resolutions
    the app can offer, so the user decides how to reconcile them instead of
    the app guessing.
    """

    def __init__(self, message: str, conflicts: list[dict[str, Any]], options: list[dict[str, Any]]):
        super().__init__(message)
        self.conflicts = conflicts
        self.options = options


@dataclass
class StateSource:
    """One state in a comparison, with its uptake resolved to a common form."""

    key: str
    label: str
    kind: str                              # 'run' | 'dataset'
    peptides: list[dynamx.Peptide]
    times_hr: np.ndarray
    uptake: np.ndarray                     # [n_pep, n_times, n_rep]
    scale: str                             # 'fraction' | 'Da'
    replicate_kind: str
    source: str
    bundle: RunBundle | None = None
    norm_method: str | None = None
    bx_correct: bool = False
    warnings: list[str] = field(default_factory=list)

    @property
    def n_peptides(self) -> int:
        return len(self.peptides)

    def descriptor(self) -> dict[str, Any]:
        return {
            "key": self.key,
            "label": self.label,
            "kind": self.kind,
            "scale": self.scale,
            "norm_method": self.norm_method,
            "bx_correct": self.bx_correct,
            "replicate_kind": self.replicate_kind,
            "n_peptides": self.n_peptides,
            "n_timepoints": int(len(self.times_hr)),
            "source": self.source,
            "warnings": self.warnings,
        }


# ─────────────────────────────────────────────────────────────────────────────
# Resolving state sources
# ─────────────────────────────────────────────────────────────────────────────

def resolve_state(spec: dict[str, Any]) -> StateSource:
    """
    Turn a state specification into replicate-resolved uptake.

    A state is either an ExPfact run folder - in which case the DynamX
    source, state name, normalisation and timepoint handling are all read
    back from the run's own settings so the comparison matches the fit - or
    a plain DynamX export, which allows differential analysis before any
    fitting has been done.
    """
    kind = spec.get("kind", "run")
    label = spec.get("label")

    if kind == "run":
        path = Path(spec["path"])
        bundle = load_run(path)
        settings = bundle.settings
        csv_raw = settings.get("dynamix_file")
        if not csv_raw:
            return _source_from_bundle_matrix(bundle, label or path.name)

        csv_path = _locate(csv_raw, path, settings.get("base"))
        if csv_path is None:
            return _source_from_bundle_matrix(bundle, label or path.name)

        norm = settings.get("dynamix_norm_method")
        drop_last = _fit_drops_last(settings)
        data = dynamx.read_replicates(
            csv_path,
            settings.get("dynamix_state"),
            settings.get("dynamix_input_time_unit") or "min",
            drop_last_timepoint=drop_last,
        )
        uptake, _ = dynamx.normalise(data, norm, settings.get("dynamix_d2o_perc"))
        return StateSource(
            key=str(bundle.path),
            label=label or f"{settings.get('dynamix_state') or path.name}",
            kind="run",
            peptides=data.peptides,
            times_hr=data.times_hr,
            uptake=uptake,
            scale="Da" if norm in (None, "3") else "fraction",
            replicate_kind=data.replicate_kind,
            source=data.source,
            bundle=bundle,
            norm_method=norm,
            bx_correct=bool(settings.get("bx_correct")),
        )

    if kind == "dataset":
        csv_path = Path(spec["path"])
        state = spec["state"]
        norm = str(spec.get("norm_method", "3"))
        data = dynamx.read_replicates(
            csv_path,
            state,
            spec.get("time_unit", "min"),
            drop_last_timepoint=bool(spec.get("drop_last_timepoint", norm == "2")),
        )
        uptake, _ = dynamx.normalise(data, norm, spec.get("d2o_perc"))
        return StateSource(
            key=f"{csv_path}::{state}",
            label=label or state,
            kind="dataset",
            peptides=data.peptides,
            times_hr=data.times_hr,
            uptake=uptake,
            scale="Da" if norm == "3" else "fraction",
            replicate_kind=data.replicate_kind,
            source=data.source,
            norm_method=norm,
        )

    raise ValueError(f"Unknown state kind {kind!r}; expected 'run' or 'dataset'.")


def _fit_drops_last(settings: dict[str, Any]) -> bool:
    """Whether the fit consumed the longest exposure as a reference."""
    if settings.get("bx_correct"):
        mode = (settings.get("bx_mode") or "").lower()
        if mode == "maxd" and not settings.get("maxd_file"):
            return True
        if mode == "joint" and settings.get("bx_joint_drop_last"):
            return True
    # Normalisation method 2 consumes the longest exposure as the
    # fully-deuterated reference, so it is not a labelling point either.
    if str(settings.get("dynamix_norm_method")) == "2":
        return True
    return False


def _locate(raw: str, run_dir: Path, base: str | None) -> Path | None:
    candidate = Path(raw)
    if candidate.is_file():
        return candidate
    for parent in ([Path(base)] if base else []) + [run_dir, *list(run_dir.parents)[:4]]:
        probe = parent / candidate.name
        if probe.is_file():
            return probe
    return None


def _source_from_bundle_matrix(bundle: RunBundle, label: str) -> StateSource:
    """
    Fall back to a run's reconstructed uptake matrix when no DynamX source
    is reachable. Replicate spread is then unavailable, so only a
    fixed-threshold significance rule can be applied downstream.
    """
    exp = bundle.experimental
    if exp is None:
        raise ValueError(
            f"No experimental uptake could be recovered for {bundle.path.name}, "
            f"so it cannot take part in a differential comparison."
        )
    seq = bundle.sequence
    peptides = [
        dynamx.Peptide(
            index=int(idx), start=int(s), end=int(e),
            sequence=seq[int(s) - 1:int(e)] if seq and 0 < s <= e <= len(seq) else "",
            max_uptake=float("nan"), mhp=float("nan"),
        )
        for idx, s, e in exp.assignments
    ]
    return StateSource(
        key=str(bundle.path),
        label=label,
        kind="run",
        peptides=peptides,
        times_hr=exp.times_hr,
        uptake=exp.dexp[:, :, None],
        scale=exp.scale,
        replicate_kind="none",
        source=exp.source,
        bundle=bundle,
        norm_method=bundle.settings.get("dynamix_norm_method"),
        bx_correct=bool(bundle.settings.get("bx_correct")),
        warnings=[
            "The original DynamX export could not be reached, so replicate "
            "spread is unavailable for this state and only a fixed-threshold "
            "significance rule can be applied."
        ],
    )


# ─────────────────────────────────────────────────────────────────────────────
# Compatibility
# ─────────────────────────────────────────────────────────────────────────────

def check_compatibility(sources: Sequence[StateSource], allow: dict[str, Any] | None = None) -> None:
    """
    Refuse to difference states that are not on the same footing.

    Uptake normalised against a fully deuterated control and raw daltons
    are different quantities; so are back-exchange-corrected and
    uncorrected uptake. Differencing them produces a number with no
    physical meaning, so this raises unless the caller has explicitly said
    how to reconcile the difference.
    """
    allow = allow or {}
    conflicts: list[dict[str, Any]] = []

    scales = {s.scale for s in sources}
    if len(scales) > 1 and not allow.get("scale"):
        conflicts.append({
            "field": "scale",
            "message": "States are on different uptake scales.",
            "values": {s.label: s.scale for s in sources},
        })

    norms = {str(s.norm_method) for s in sources}
    if len(norms) > 1 and not allow.get("norm_method"):
        conflicts.append({
            "field": "norm_method",
            "message": "States were normalised by different methods.",
            "values": {s.label: s.norm_method for s in sources},
        })

    bx = {s.bx_correct for s in sources}
    if len(bx) > 1 and not allow.get("bx_correct"):
        conflicts.append({
            "field": "bx_correct",
            "message": (
                "Some states were back-exchange corrected and others were not."
            ),
            "values": {s.label: s.bx_correct for s in sources},
        })

    if not conflicts:
        return

    options = [
        {
            "id": "convert_to_fraction",
            "label": "Convert every state to fractional uptake",
            "detail": (
                "Divides each state by its own per-peptide denominator. Valid "
                "when each state has a usable fully-deuterated reference; the "
                "resulting difference is a difference of fractions, not daltons."
            ),
        },
        {
            "id": "convert_to_da",
            "label": "Convert every state to absolute uptake (Da)",
            "detail": (
                "Multiplies fractional states by their own denominator. Keeps "
                "the difference in daltons, which is what a Woods plot "
                "conventionally shows."
            ),
        },
        {
            "id": "override",
            "label": "Compare as they are (not recommended)",
            "detail": (
                "Proceeds without reconciliation. Only defensible when you know "
                "the states are numerically comparable despite the recorded "
                "difference."
            ),
        },
    ]
    summary = "; ".join(c["message"] for c in conflicts)
    raise IncompatibleStatesError(
        f"These states cannot be compared directly: {summary}",
        conflicts=conflicts,
        options=options,
    )


def harmonise_scale(sources: list[StateSource], target: str) -> list[str]:
    """
    Bring every state onto *target* ('fraction' or 'Da'), in place.

    Each state is converted with its own denominator - the fitted D_max for
    a back-exchange run, the empirical MaxD otherwise - because the
    denominators genuinely differ between states and using a shared one
    would fabricate a difference.
    """
    notes: list[str] = []
    for source in sources:
        if source.scale == target:
            continue
        denominator = _state_denominator(source)
        if denominator is None:
            raise IncompatibleStatesError(
                f"State '{source.label}' has no usable per-peptide denominator, "
                f"so it cannot be expressed in {target}.",
                conflicts=[{"field": "denominator", "message": "no denominator", "values": {}}],
                options=[],
            )
        denom = denominator.reshape(-1, 1, 1)
        with np.errstate(divide="ignore", invalid="ignore"):
            if target == "Da":
                source.uptake = source.uptake * denom
            else:
                source.uptake = np.where(denom != 0, source.uptake / denom, np.nan)
        notes.append(f"'{source.label}' converted from {source.scale} to {target}.")
        source.scale = target
    return notes


def _state_denominator(source: StateSource) -> np.ndarray | None:
    """The per-peptide ceiling for unit conversion of one state."""
    if source.bundle is not None and source.bundle.bx_pct is not None:
        return np.asarray(source.bundle.bx_pct["d_max_da"], dtype=float)
    exp = source.bundle.experimental if source.bundle is not None else None
    if exp is not None and exp.max_uptake is not None and np.isfinite(exp.max_uptake).any():
        return np.asarray(exp.max_uptake, dtype=float)
    theoretical = np.array([p.max_uptake for p in source.peptides], dtype=float)
    return theoretical if np.isfinite(theoretical).any() else None


# ─────────────────────────────────────────────────────────────────────────────
# Peptide and timepoint alignment
# ─────────────────────────────────────────────────────────────────────────────

@dataclass
class PeptideAlignment:
    """Which peptides are shared between states and which belong to one only."""

    keys: list[tuple]                       # matched peptide keys, in reference order
    common: list[dict[str, Any]]            # descriptor per matched peptide
    unique: dict[str, list[dict[str, Any]]] # state label -> peptides only it has
    index: dict[str, list[int]]             # state key -> row index per matched peptide
    mode: MatchMode


def match_peptides(
    sources: Sequence[StateSource],
    mode: MatchMode = "range",
    reference: int = 0,
) -> PeptideAlignment:
    """
    Find the peptides every state has in common.

    Matching by residue range is the default because that is what anchors a
    peptide to the sequence; matching by sequence instead is offered for
    comparisons across constructs whose numbering is offset. Peptides that
    only one state reports are kept and returned separately so the UI can
    show them greyed out - hiding them would misrepresent the coverage the
    comparison actually rests on.
    """
    def key_of(p: dynamx.Peptide) -> tuple:
        return (p.sequence,) if mode == "sequence" else (p.start, p.end)

    per_state: list[dict[tuple, int]] = []
    for source in sources:
        mapping: dict[tuple, int] = {}
        for row, pep in enumerate(source.peptides):
            mapping.setdefault(key_of(pep), row)
        per_state.append(mapping)

    shared = set(per_state[0])
    for mapping in per_state[1:]:
        shared &= set(mapping)

    ref_source = sources[reference]
    ordered = [
        key_of(p) for p in ref_source.peptides if key_of(p) in shared
    ]
    seen: set[tuple] = set()
    keys = [k for k in ordered if not (k in seen or seen.add(k))]

    common: list[dict[str, Any]] = []
    for k in keys:
        pep = ref_source.peptides[per_state[reference][k]]
        common.append({
            "key": list(k),
            "start": pep.start,
            "end": pep.end,
            "sequence": pep.sequence,
            "length": pep.end - pep.start + 1,
        })

    unique: dict[str, list[dict[str, Any]]] = {}
    for source, mapping in zip(sources, per_state):
        extras = [
            {
                "key": list(k),
                "start": source.peptides[row].start,
                "end": source.peptides[row].end,
                "sequence": source.peptides[row].sequence,
                "length": source.peptides[row].end - source.peptides[row].start + 1,
            }
            for k, row in mapping.items() if k not in shared
        ]
        unique[source.label] = sorted(extras, key=lambda d: (d["start"], d["end"]))

    index = {
        source.key: [mapping[k] for k in keys]
        for source, mapping in zip(sources, per_state)
    }
    return PeptideAlignment(keys=keys, common=common, unique=unique, index=index, mode=mode)


@dataclass
class TimeAlignment:
    """The common time axis and how each state was mapped onto it."""

    times_hr: np.ndarray
    mode: TimeMode
    per_state: dict[str, dict[str, Any]]
    warnings: list[str]


def align_times(
    sources: Sequence[StateSource],
    mode: TimeMode = "strict",
    reference: int = 0,
    tolerance: float = 0.05,
) -> TimeAlignment:
    """
    Put every state on one time axis.

    'strict' keeps only exposures every state measured, and is the default
    because it introduces nothing. 'nearest' pairs each reference exposure
    with the closest one in the other states, within a relative tolerance.
    'interpolate' evaluates the other states at the reference exposures by
    linear interpolation in log time, which is appropriate for HDX kinetics
    but is an inference, not a measurement - it is reported as such.
    """
    ref_times = np.asarray(sources[reference].times_hr, dtype=float)
    warnings: list[str] = []
    per_state: dict[str, dict[str, Any]] = {}

    if mode == "strict":
        common = ref_times.copy()
        for source in sources:
            other = np.asarray(source.times_hr, float)
            keep = []
            for t in common:
                rel = np.abs(other - t) / np.maximum(np.abs(t), 1e-12)
                if rel.min() <= tolerance:
                    keep.append(t)
            common = np.array(keep, dtype=float)
        if common.size == 0:
            raise ValueError(
                "No labelling time is shared by all states within the matching "
                "tolerance. Choose nearest-timepoint matching or interpolation."
            )
        for source in sources:
            other = np.asarray(source.times_hr, float)
            idx = [int(np.argmin(np.abs(other - t))) for t in common]
            per_state[source.key] = {"indices": idx, "kind": "measured"}
        dropped = len(ref_times) - len(common)
        if dropped > 0:
            warnings.append(
                f"{dropped} exposure(s) present in the reference state are not "
                f"shared by every state and were dropped."
            )
        return TimeAlignment(common, mode, per_state, warnings)

    if mode == "nearest":
        common = ref_times.copy()
        for source in sources:
            other = np.asarray(source.times_hr, float)
            idx, gaps = [], []
            for t in common:
                j = int(np.argmin(np.abs(other - t)))
                idx.append(j)
                gaps.append(abs(other[j] - t) / max(abs(t), 1e-12))
            per_state[source.key] = {"indices": idx, "kind": "measured", "max_relative_gap": max(gaps)}
            if max(gaps) > tolerance:
                warnings.append(
                    f"State '{source.label}' was matched to exposures differing by "
                    f"up to {max(gaps) * 100:.0f}% from the reference."
                )
        return TimeAlignment(common, mode, per_state, warnings)

    if mode == "interpolate":
        common = ref_times.copy()
        for source in sources:
            other = np.asarray(source.times_hr, float)
            exact = len(other) == len(common) and np.allclose(other, common, rtol=1e-6)
            per_state[source.key] = {
                "kind": "measured" if exact else "interpolated",
                "source_times_hr": other.tolist(),
            }
            if not exact:
                warnings.append(
                    f"State '{source.label}' was interpolated onto the reference "
                    f"exposures; those points are inferred, not measured."
                )
        return TimeAlignment(common, mode, per_state, warnings)

    raise ValueError(f"Unknown time alignment mode {mode!r}")


def _resample(
    source: StateSource,
    alignment: TimeAlignment,
    rows: list[int],
) -> np.ndarray:
    """Extract a state's uptake on the aligned peptide and time grid."""
    plan = alignment.per_state[source.key]
    data = source.uptake[rows]
    if plan["kind"] == "interpolated":
        src_times = np.asarray(source.times_hr, float)
        target = np.asarray(alignment.times_hr, float)
        # Interpolate in log time: HDX uptake is close to linear in log t
        # over an exposure series, and the series is log-spaced by design.
        floor = max(np.min(src_times[src_times > 0]) / 10.0, 1e-9) if np.any(src_times > 0) else 1e-9
        ls = np.log10(np.maximum(src_times, floor))
        lt = np.log10(np.maximum(target, floor))
        out = np.full((data.shape[0], len(target), data.shape[2]), np.nan)
        for i in range(data.shape[0]):
            for r in range(data.shape[2]):
                y = data[i, :, r]
                ok = np.isfinite(y)
                if ok.sum() >= 2:
                    out[i, :, r] = np.interp(lt, ls[ok], y[ok], left=np.nan, right=np.nan)
        return out
    idx = plan["indices"]
    return data[:, idx, :]


# ─────────────────────────────────────────────────────────────────────────────
# Differential uptake
# ─────────────────────────────────────────────────────────────────────────────

def differential_uptake(
    specs: Sequence[dict[str, Any]],
    reference: int = 0,
    match_mode: MatchMode = "range",
    time_mode: TimeMode = "strict",
    time_tolerance: float = 0.05,
    scale: str | None = None,
    allow_mismatch: dict[str, Any] | None = None,
    significance: str = "auto",
    confidence: float = 0.98,
    alpha: float = 0.05,
    threshold: float | None = None,
    sum_over_time: bool = True,
    time_unit: str = "min",
    include_fitted: bool = True,
) -> dict[str, Any]:
    """
    Peptide-level differential uptake between a reference state and the rest.

    Produces, for each comparison state, the difference from the reference
    with a significance verdict, on both the summed and per-timepoint
    statistics. When the states come from ExPfact runs, the difference of
    the fitted predictions is returned alongside the measured difference so
    the model can be judged against the data it claims to explain.
    """
    sources = [resolve_state(s) for s in specs]
    if len(sources) < 2:
        raise ValueError("A differential comparison needs at least two states.")
    if not 0 <= reference < len(sources):
        raise IndexError(f"Reference index {reference} is out of range.")

    notes: list[str] = []
    if scale:
        check_compatibility(sources, allow={"scale": True, "norm_method": True, "bx_correct": True})
        notes.extend(harmonise_scale(sources, scale))
    else:
        check_compatibility(sources, allow_mismatch)
    working_scale = sources[reference].scale

    peptides = match_peptides(sources, match_mode, reference)
    if not peptides.keys:
        raise ValueError(
            "The states share no peptides under the chosen matching rule. "
            "Try matching by sequence if the constructs are numbered differently."
        )
    times = align_times(sources, time_mode, reference, time_tolerance)
    notes.extend(times.warnings)

    aligned = {
        s.key: _resample(s, times, peptides.index[s.key]) for s in sources
    }
    ref_source = sources[reference]
    ref_uptake = aligned[ref_source.key]

    has_replicates = all(
        s.replicate_kind == "acquisitions" and s.uptake.shape[2] > 1 for s in sources
    )
    method = significance
    if significance == "auto":
        method = "hybrid" if has_replicates else "threshold"
    if method == "hybrid" and not has_replicates:
        raise ValueError(
            "The hybrid significance test needs replicate acquisitions in every "
            "state; at least one state has none. Use a fixed threshold instead."
        )
    if method == "threshold" and threshold is None:
        raise ValueError("A fixed-threshold test requires an explicit threshold value.")

    comparisons: list[dict[str, Any]] = []
    for i, source in enumerate(sources):
        if i == reference:
            continue
        other = aligned[source.key]

        if method == "hybrid":
            summed = stats.hybrid_significance(
                ref_uptake, other, confidence=confidence, alpha=alpha, sum_over_time=True
            )
            per_time = stats.hybrid_significance(
                ref_uptake, other, confidence=confidence, alpha=alpha, sum_over_time=False
            )
        else:
            with quiet_nan():
                mean_ref = np.nanmean(ref_uptake, axis=2)
                mean_other = np.nanmean(other, axis=2)
            delta_t = mean_other - mean_ref
            usable = np.isfinite(delta_t)
            delta_sum = np.where(
                usable.any(axis=1),
                np.nansum(np.where(usable, delta_t, 0.0), axis=1),
                np.nan,
            )
            summed = stats.threshold_significance(delta_sum, threshold)
            per_time = stats.threshold_significance(delta_t, threshold)

        entry: dict[str, Any] = {
            "state": source.descriptor(),
            "label": f"{source.label} − {ref_source.label}",
            "summed": summed.as_dict(),
            "per_timepoint": per_time.as_dict(),
        }
        if per_time.p_value is not None:
            entry["per_timepoint"]["p_adjusted"] = stats.benjamini_hochberg(per_time.p_value)

        if include_fitted:
            fitted = _fitted_difference(ref_source, source, peptides, times)
            if fitted is not None:
                entry["fitted"] = fitted
        comparisons.append(entry)

    return {
        "reference": ref_source.descriptor(),
        "states": [s.descriptor() for s in sources],
        "scale": working_scale,
        "y_label": uptake_label(working_scale, delta=True),
        "time_unit": time_unit,
        "x_label": time_label(time_unit),
        "times": hours_to_time(times.times_hr, time_unit),
        "time_mode": times.mode,
        "peptides": peptides.common,
        "unique_peptides": peptides.unique,
        "match_mode": match_mode,
        "significance_method": method,
        "confidence": confidence if method == "hybrid" else None,
        "alpha": alpha if method == "hybrid" else None,
        "threshold": threshold if method == "threshold" else None,
        "sum_over_time": sum_over_time,
        "comparisons": comparisons,
        "notes": notes + [w for s in sources for w in s.warnings],
    }


def _fitted_difference(
    ref: StateSource,
    other: StateSource,
    peptides: PeptideAlignment,
    times: TimeAlignment,
) -> dict[str, Any] | None:
    """
    Difference of the two runs' fitted predictions on the shared grid.

    Only produced when both states carry an ExPfact fit whose prediction
    matrix lines up with the peptides being compared; otherwise the panel
    is simply absent rather than approximated.
    """
    if ref.bundle is None or other.bundle is None:
        return None
    if ref.bundle.best_dpred is None or other.bundle.best_dpred is None:
        return None

    def series(source: StateSource) -> np.ndarray | None:
        bundle = source.bundle
        rows = peptides.index[source.key]
        pred = bundle.best_dpred
        if pred.shape[0] <= max(rows):
            return None
        plan = times.per_state[source.key]
        pred = pred[rows]
        if plan["kind"] == "interpolated":
            src = np.asarray(bundle.best_dpred_times_hr, float)
            floor = max(np.min(src[src > 0]) / 10.0, 1e-9) if np.any(src > 0) else 1e-9
            ls, lt = np.log10(np.maximum(src, floor)), np.log10(np.maximum(times.times_hr, floor))
            return np.vstack([np.interp(lt, ls, row) for row in pred])
        idx = plan["indices"]
        if max(idx) >= pred.shape[1]:
            return None
        return pred[:, idx]

    a, b = series(ref), series(other)
    if a is None or b is None or a.shape != b.shape:
        return None
    delta = b - a
    return {
        "per_timepoint": delta,
        "summed": np.nansum(delta, axis=1),
        "scale_note": (
            "Difference of the two runs' best-fit predictions, on the same "
            "peptide and time grid as the measured difference."
        ),
    }


# ─────────────────────────────────────────────────────────────────────────────
# Differential protection
# ─────────────────────────────────────────────────────────────────────────────

def differential_protection(
    specs: Sequence[dict[str, Any]],
    reference: int = 0,
    unit: str = "lnP",
    method: str = "bootstrap",
    n_boot: int = 2000,
    ci_level: float = 0.95,
    effect_floor: float = 0.0,
    seed: int = 0,
    unresolved_iqr: float = 5.0,
) -> dict[str, Any]:
    """
    Residue-level differential protection between ExPfact runs.

    The interval comes from resampling the two accepted-solution ensembles,
    so it answers the question that matters for a sparse-data method: given
    the range of profiles that fit each dataset, is the difference at this
    residue robust? Residues that either run cannot constrain are flagged
    and excluded from the significance verdict rather than being reported
    as confident differences.
    """
    bundles: list[RunBundle] = []
    labels: list[str] = []
    for spec in specs:
        if spec.get("kind", "run") != "run":
            raise ValueError(
                "Residue-level differential protection requires ExPfact runs; "
                "a raw DynamX export carries no ln(P) profile."
            )
        bundle = load_run(Path(spec["path"]))
        bundles.append(bundle)
        labels.append(spec.get("label") or bundle.path.name)

    if len(bundles) < 2:
        raise ValueError("A differential comparison needs at least two runs.")

    n_res = {b.n_residues for b in bundles}
    if len(n_res) > 1:
        raise IncompatibleStatesError(
            f"The runs cover different residue counts ({sorted(n_res)}); their "
            f"protection profiles are not on a common axis.",
            conflicts=[{
                "field": "n_residues",
                "message": "Different sequence lengths.",
                "values": {l: b.n_residues for l, b in zip(labels, bundles)},
            }],
            options=[],
        )

    temps = {b.temperature for b in bundles if b.temperature is not None}
    notes: list[str] = []
    if unit.startswith("dG") and len(temps) > 1:
        raise IncompatibleStatesError(
            "The runs were fitted at different temperatures, so their protection "
            "factors cannot share a single free-energy axis.",
            conflicts=[{
                "field": "temperature",
                "message": "Different fitting temperatures.",
                "values": {l: b.temperature for l, b in zip(labels, bundles)},
            }],
            options=[{
                "id": "use_lnp",
                "label": "Compare as ln(P) instead",
                "detail": "ln(P) is temperature-independent as reported by the fit.",
            }],
        )
    temperature = next(iter(temps)) if temps else None
    scale = protection_scale_factor(unit, temperature)

    ref_bundle = bundles[reference]
    ref_label = labels[reference]
    n = ref_bundle.n_residues

    comparisons: list[dict[str, Any]] = []
    for i, (bundle, label) in enumerate(zip(bundles, labels)):
        if i == reference:
            continue
        unresolved = _unresolved_mask(ref_bundle, unresolved_iqr) | _unresolved_mask(bundle, unresolved_iqr)
        uncovered = ~(ref_bundle.coverage_mask() & bundle.coverage_mask())

        if method == "bootstrap":
            if ref_bundle.ensemble is None or bundle.ensemble is None:
                raise ValueError(
                    f"'{label}' or '{ref_label}' has no all.sp ensemble, so the "
                    f"bootstrap interval cannot be computed. Use the normal "
                    f"approximation instead."
                )
            result = stats.bootstrap_ensemble_delta(
                ref_bundle.ensemble, bundle.ensemble,
                n_boot=n_boot, ci_level=ci_level,
                effect_floor=effect_floor / max(abs(scale), 1e-12), seed=seed,
            )
            delta, lo, hi = result.delta, result.ci_low, result.ci_high
            p_value = result.p_two_sided
            significant = result.significant
            method_label = f"ensemble bootstrap ({n_boot} resamples, {ci_level:.0%} interval)"
        elif method == "gaussian":
            if ref_bundle.mean_lnp is None or bundle.mean_lnp is None:
                raise ValueError("average.pfact is required for the normal approximation.")
            g = stats.gaussian_delta(
                ref_bundle.mean_lnp, ref_bundle.sd_lnp, _n_solutions(ref_bundle),
                bundle.mean_lnp, bundle.sd_lnp, _n_solutions(bundle),
                ci_level=ci_level,
            )
            delta, lo, hi = g["delta"], g["ci_low"], g["ci_high"]
            p_value = g["p_value"]
            significant = ((lo > 0) | (hi < 0)) & (np.abs(delta) * abs(scale) >= effect_floor)
            method_label = f"normal approximation ({ci_level:.0%} interval)"
        else:
            raise ValueError(f"Unknown method {method!r}; expected 'bootstrap' or 'gaussian'.")

        reportable = ~(unresolved | uncovered)
        significant = np.asarray(significant, bool) & reportable

        comparisons.append({
            "label": f"{label} − {ref_label}",
            "state": {"key": str(bundle.path), "label": label},
            "delta": np.asarray(delta, float) * scale,
            "ci_low": np.asarray(lo, float) * scale,
            "ci_high": np.asarray(hi, float) * scale,
            "p_value": p_value,
            "significant": significant,
            "reportable": reportable,
            "unresolved": unresolved,
            "uncovered": uncovered,
            "method": method_label,
            "n_significant": int(np.count_nonzero(significant)),
            "n_reportable": int(np.count_nonzero(reportable)),
        })
        notes.extend(
            w for w in (bundle.warnings if i != reference else []) if w not in notes
        )

    return {
        "residues": list(range(1, n + 1)),
        "sequence": list(ref_bundle.sequence) if ref_bundle.sequence else None,
        "unit": unit,
        "y_label": protection_label(unit, delta=True),
        "temperature": temperature,
        "reference": {"key": str(ref_bundle.path), "label": ref_label},
        "states": [{"key": str(b.path), "label": l} for b, l in zip(bundles, labels)],
        "profiles": {
            l: convert_protection(
                b.mean_lnp if b.mean_lnp is not None else b.best_lnp, unit, b.temperature
            )
            for b, l in zip(bundles, labels)
            if (b.mean_lnp is not None or b.best_lnp is not None)
        },
        "comparisons": comparisons,
        "effect_floor": effect_floor,
        "notes": notes,
    }


def _n_solutions(bundle: RunBundle) -> int:
    return int(bundle.ensemble.shape[0]) if bundle.ensemble is not None else 1


def _unresolved_mask(bundle: RunBundle, threshold: float) -> np.ndarray:
    """Residues whose accepted solutions disagree by more than *threshold*."""
    n = bundle.n_residues
    if bundle.ensemble is None or bundle.ensemble.shape[0] < 4:
        return np.zeros(n, dtype=bool)
    masked = np.where(bundle.ensemble == NON_EXCHANGEABLE, np.nan, bundle.ensemble)
    with quiet_nan():
        iqr = np.nanpercentile(masked, 75, axis=0) - np.nanpercentile(masked, 25, axis=0)
    return np.isfinite(iqr) & (iqr > threshold)


def protection_matrix(
    specs: Sequence[dict[str, Any]],
    unit: str = "lnP",
    statistic: str = "mean",
) -> dict[str, Any]:
    """
    Residue x state protection matrix, for comparing more than two states at once.

    Ordering follows the order the states were supplied, so a titration or
    a time course reads left to right as the experiment was designed.
    """
    rows: list[np.ndarray] = []
    labels: list[str] = []
    temps: list[float | None] = []
    for spec in specs:
        bundle = load_run(Path(spec["path"]))
        source = {
            "mean": bundle.mean_lnp,
            "median": bundle.median_lnp,
            "best": bundle.best_lnp,
        }.get(statistic)
        if source is None:
            raise ValueError(f"Statistic {statistic!r} is unavailable for {bundle.path.name}.")
        rows.append(convert_protection(source, unit, bundle.temperature))
        labels.append(spec.get("label") or bundle.path.name)
        temps.append(bundle.temperature)

    widths = {len(r) for r in rows}
    if len(widths) > 1:
        raise IncompatibleStatesError(
            f"States cover different residue counts ({sorted(widths)}).",
            conflicts=[{"field": "n_residues", "message": "Different lengths.", "values": {}}],
            options=[],
        )

    matrix = np.vstack(rows)
    return {
        "states": labels,
        "residues": list(range(1, matrix.shape[1] + 1)),
        "matrix": matrix,
        "unit": unit,
        "value_label": protection_label(unit),
        "statistic": statistic,
        "temperatures": temps,
    }
