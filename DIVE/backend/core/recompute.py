"""
DIVE - on-demand recomputation with the ExPfact forward model.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    Rebuilds intrinsic exchange rates, back-exchange rates and predicted
    uptake for a loaded run, using the same kernels the fit used
    (kint.py, kback.py, calc_dpred). This is what lets the app draw
    continuous kinetic curves on an arbitrary time grid instead of only
    connecting the handful of measured points, and what makes uptake
    convertible between fractional and absolute units.

Inputs:
    A RunBundle plus optional parameter overrides.

Outputs:
    A KineticContext (rates and the provenance of every parameter used)
    and predicted-uptake matrices.
"""
from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np

from . import bridge
from .loaders import RunBundle
from .units import time_to_hours

#: exPfact.py's own CLI default, used when a run does not record its choice.
DEFAULT_KINT_REFERENCE = "3Ala"
DEFAULT_QUENCH_PH = 2.5
DEFAULT_QUENCH_TEMP = 273.15


class RecomputeError(RuntimeError):
    """Raised when a run lacks the inputs a recomputation needs."""


@dataclass
class KineticContext:
    """Rates and parameters needed to evaluate the forward model for a run."""

    kint: np.ndarray                      # [n_residues], hr^-1, -1 = non-exchangeable
    prolines: list[int]
    temperature: float
    pH: float
    kint_reference: str
    kint_reference_source: str            # 'settings' | 'annealing_config' | 'user' | 'assumed'
    n_term_exclude: int
    kback: np.ndarray | None = None       # [n_peptides, n_residues], hr^-1
    quench_pH: float | None = None
    quench_temp: float | None = None
    notes: list[str] = field(default_factory=list)

    def as_dict(self) -> dict[str, Any]:
        """Provenance summary for display next to any recomputed figure."""
        return {
            "temperature": self.temperature,
            "pH": self.pH,
            "kint_reference": self.kint_reference,
            "kint_reference_source": self.kint_reference_source,
            "n_term_exclude": self.n_term_exclude,
            "quench_pH": self.quench_pH,
            "quench_temp": self.quench_temp,
            "has_kback": self.kback is not None,
            "notes": self.notes,
        }


def _annealing_kint_reference(run_dir: Path) -> str | None:
    """
    Recover the kint reference from a regularization-annealing config.

    exPfact's settings writer does not persist ``kint_reference``, but the
    annealing driver does record it in reg_annealing_config.json, so stage
    folders can recover the true value instead of assuming one.
    """
    for candidate in (run_dir, *list(run_dir.parents)[:2]):
        cfg = candidate / "reg_annealing_config.json"
        if cfg.is_file():
            try:
                return json.loads(cfg.read_text()).get("kint_reference")
            except (json.JSONDecodeError, OSError):
                return None
    return None


#: References exPfact can use for intrinsic-rate calculation.
KINT_REFERENCES = ("3Ala", "PDLA")

#: A reference is accepted as inferred when it reproduces the run's own
#: stored predictions to better than this, in the run's own uptake units.
_INFERENCE_TOLERANCE = 1e-3


def infer_kint_reference(bundle: RunBundle) -> tuple[str | None, float | None]:
    """
    Determine which kint reference a run actually used, from its own output.

    Older runs do not record the reference model (newer settings files do),
    but the choice is recoverable: re-evaluating the forward model with the correct
    reference reproduces the run's stored .Dpred to numerical precision,
    while the wrong reference does not. This tests both references against
    the run's own best prediction and returns the winner when it is
    unambiguous.

    Returns ``(reference, residual)``, or ``(None, None)`` when the run
    lacks the artifacts needed to decide.
    """
    if (
        not bundle.sequence
        or bundle.best_lnp is None
        or bundle.best_dpred is None
        or bundle.best_dpred_times_hr is None
        or bundle.assignments is None
    ):
        return None, None
    try:   # never evaluate the bounds-unchecked kernel on out-of-range peptides
        bridge.validate_assignments(bundle.assignments, len(bundle.sequence),
                                    int(bundle.settings.get("n_term_exclude", 1) or 0))
    except bridge.InputError:
        return None, None

    settings = bundle.settings
    temp, ph = settings.get("temperature"), settings.get("pH")
    if temp is None or ph is None:
        return None, None

    is_bx = bool(settings.get("bx_correct")) and bundle.tau_hr is not None

    residuals: dict[str, float] = {}
    for ref in KINT_REFERENCES:
        try:
            ctx = _raw_context(bundle, ref, float(temp), float(ph), need_kback=is_bx)
            if is_bx:
                pred = predict_da_bx(
                    bundle.best_lnp, bundle.tau_hr, ctx,
                    bundle.assignments, bundle.best_dpred_times_hr,
                )
            else:
                pred = predict_fraction(
                    bundle.best_lnp, ctx, bundle.assignments, bundle.best_dpred_times_hr,
                )
            if pred.shape != bundle.best_dpred.shape:
                return None, None
            residuals[ref] = float(np.nanmax(np.abs(pred - bundle.best_dpred)))
        except (RecomputeError, ValueError, IndexError):
            continue

    if not residuals:
        return None, None
    best_ref = min(residuals, key=residuals.get)
    best_res = residuals[best_ref]
    if best_res > _INFERENCE_TOLERANCE:
        return None, None
    others = [v for k, v in residuals.items() if k != best_ref]
    if others and min(others) <= _INFERENCE_TOLERANCE:
        # Both references reproduce the output; the choice does not matter here.
        return best_ref, best_res
    return best_ref, best_res


def _raw_context(
    bundle: RunBundle,
    reference: str,
    temperature: float,
    pH: float,
    need_kback: bool,
) -> KineticContext:
    """Build a context for an explicit reference, without provenance logic."""
    seq = bundle.sequence or ""
    kint, prolines = bridge.calculate_kint_for_sequence(
        1, len(seq), seq, temperature, pH, reference=reference
    )
    kback = None
    q_ph = bundle.settings.get("quench_pH") or DEFAULT_QUENCH_PH
    q_temp = bundle.settings.get("quench_temp") or DEFAULT_QUENCH_TEMP
    if need_kback:
        if bundle.assignments is None:
            raise RecomputeError("Peptide assignments are required to build kback.")
        kback = bridge.build_kback_matrix(seq, bundle.assignments, float(q_temp), float(q_ph))
    return KineticContext(
        kint=np.asarray(kint, dtype=float),
        prolines=list(prolines),
        temperature=temperature,
        pH=pH,
        kint_reference=reference,
        kint_reference_source="probe",
        n_term_exclude=int(bundle.settings.get("n_term_exclude", 1) or 0),
        kback=kback,
        quench_pH=float(q_ph),
        quench_temp=float(q_temp),
    )


def build_context(
    bundle: RunBundle,
    kint_reference: str | None = None,
    temperature: float | None = None,
    pH: float | None = None,
    quench_pH: float | None = None,
    quench_temp: float | None = None,
    need_kback: bool = False,
) -> KineticContext:
    """
    Assemble the rate constants needed to evaluate the forward model.

    Parameters not recorded by the run can be supplied by the caller; each
    one's origin is reported so a figure can never silently depend on an
    assumed value.
    """
    if not bundle.sequence:
        raise RecomputeError(
            "This run has no sequence file available, so intrinsic exchange "
            "rates cannot be recomputed."
        )

    settings = bundle.settings
    notes: list[str] = []
    n_term_exclude = int(settings.get("n_term_exclude", 1) or 0)
    if bundle.assignments is not None:
        # Peptide ranges index the rate array inside the compiled kernel, which
        # does no bounds checking. Checked first, before anything (including the
        # kint-reference inference below) evaluates the forward model.
        try:
            bridge.validate_assignments(bundle.assignments, len(bundle.sequence), n_term_exclude)
        except bridge.InputError as exc:
            raise RecomputeError(f"The run's peptide assignments do not fit its sequence: {exc}") from exc

    temp = temperature if temperature is not None else settings.get("temperature")
    ph = pH if pH is not None else settings.get("pH")
    if temp is None or ph is None:
        raise RecomputeError(
            "Temperature and pH are required to recompute intrinsic exchange "
            "rates and were not recorded for this run."
        )

    if kint_reference:
        ref, ref_source = kint_reference, "user"
    elif settings.get("kint_reference_recorded") and settings.get("kint_reference"):
        # newer runs record the reference in the settings file (and run.json)
        ref, ref_source = settings["kint_reference"], "settings"
    else:
        # older runs did not record the reference model, so recover it from
        # the run's own output before falling back to weaker evidence.
        inferred, residual = infer_kint_reference(bundle)
        recovered = _annealing_kint_reference(bundle.path)
        if inferred:
            ref, ref_source = inferred, "inferred"
            notes.append(
                f"kint reference '{inferred}' was inferred from this run's own "
                f"predictions (they are reproduced to {residual:.2g})."
            )
            if recovered and recovered != inferred:
                notes.append(
                    f"The annealing config records '{recovered}', which does not "
                    f"reproduce the stored predictions; '{inferred}' was used."
                )
        elif recovered:
            ref, ref_source = recovered, "annealing_config"
        else:
            ref, ref_source = DEFAULT_KINT_REFERENCE, "assumed"
            notes.append(
                f"The kint reference model is not recorded in this run's settings "
                f"file and could not be inferred from its output; "
                f"'{DEFAULT_KINT_REFERENCE}' (exPfact's default) was assumed. "
                f"Override it if the fit used a different reference."
            )

    seq = bundle.sequence
    kint, prolines = bridge.calculate_kint_for_sequence(
        1, len(seq), seq, float(temp), float(ph), reference=ref
    )
    kint = np.asarray(kint, dtype=float)

    kback = None
    q_ph = q_temp = None
    if need_kback:
        ass = bundle.assignments
        if ass is None:
            raise RecomputeError(
                "Peptide assignments are unavailable, so back-exchange rates "
                "cannot be built for this run."
            )
        q_ph = quench_pH if quench_pH is not None else settings.get("quench_pH")
        q_temp = quench_temp if quench_temp is not None else settings.get("quench_temp")
        if q_ph is None:
            q_ph = DEFAULT_QUENCH_PH
            notes.append(f"Quench pH not recorded; assumed {DEFAULT_QUENCH_PH}.")
        if q_temp is None:
            q_temp = DEFAULT_QUENCH_TEMP
            notes.append(f"Quench temperature not recorded; assumed {DEFAULT_QUENCH_TEMP} K.")
        kback = bridge.build_kback_matrix(seq, ass, float(q_temp), float(q_ph))

    return KineticContext(
        kint=kint,
        prolines=list(prolines),
        temperature=float(temp),
        pH=float(ph),
        kint_reference=ref,
        kint_reference_source=ref_source,
        n_term_exclude=n_term_exclude,
        kback=kback,
        quench_pH=None if q_ph is None else float(q_ph),
        quench_temp=None if q_temp is None else float(q_temp),
        notes=notes,
    )


# ─────────────────────────────────────────────────────────────────────────────
# Forward model
# ─────────────────────────────────────────────────────────────────────────────

def _rates(lnp: np.ndarray, kint: np.ndarray) -> np.ndarray:
    """Per-residue observed exchange rate k_int / (P + 1); -1 marks 'no exchange'."""
    non_exchangeable = (kint == -1) | (lnp == -1)
    safe = np.where(non_exchangeable, 0.0, lnp)
    return np.where(non_exchangeable, -1.0, kint / (np.exp(safe) + 1.0))


_KERNEL_DALTONS: bool | None = None


def _kernel_returns_daltons() -> bool:
    """
    Whether the compiled ``calculate_dpred`` returns daltons or a fraction.

    The kernel's convention has changed between exPfact versions (the
    absolute-uptake refactor made it return N_j − Σ exp(−r·t)). A two-amide
    probe peptide answers the question once: at infinite time a fraction
    saturates at 1, daltons at 2.
    """
    global _KERNEL_DALTONS
    if _KERNEL_DALTONS is None:
        kernel = bridge.cython_dpred()
        probe = kernel(
            np.zeros(3), np.array([1e9]), np.array([-1.0, 1.0, 1.0]),
            np.array([[1, 1, 3]], dtype=np.int64), 1,
        )
        _KERNEL_DALTONS = bool(np.asarray(probe)[0, 0] > 1.5)
    return _KERNEL_DALTONS


def predict_fraction(
    lnp: np.ndarray,
    ctx: KineticContext,
    assignments: np.ndarray,
    times_hr: np.ndarray,
) -> np.ndarray:
    """
    Fractional uptake D(t) per peptide, without back-exchange.

    Uses the compiled kernel when available and an identical vectorised
    NumPy implementation otherwise.
    """
    kernel = bridge.cython_dpred()
    if kernel is not None:
        out = np.asarray(
            kernel(
                np.asarray(lnp, dtype=np.float64),
                np.asarray(times_hr, dtype=np.float64),
                np.asarray(ctx.kint, dtype=np.float64),
                np.asarray(assignments, dtype=np.int64),
                ctx.n_term_exclude,
            )
        )
        if _kernel_returns_daltons():
            n_ex = n_exchangeable(np.asarray(lnp, float), ctx, assignments)
            out = out / np.where(n_ex > 0, n_ex, 1.0)[:, None]
        return out

    rates = _rates(np.asarray(lnp, float), ctx.kint)
    out = np.zeros((len(assignments), len(times_hr)), dtype=float)
    for i, (_, start, end) in enumerate(assignments):
        window = range(int(start) + ctx.n_term_exclude - 1, int(end))
        idx = [j for j in window if 0 <= j < len(rates) and rates[j] >= 0]
        if not idx:
            continue
        decay = np.exp(-np.outer(rates[idx], times_hr))
        out[i] = (len(idx) - decay.sum(axis=0)) / len(idx)
    return out


def predict_da_bx(
    lnp: np.ndarray,
    tau_hr: np.ndarray,
    ctx: KineticContext,
    assignments: np.ndarray,
    times_hr: np.ndarray,
) -> np.ndarray:
    """
    Absolute uptake (Da) per peptide under the back-exchange-corrected model.

    D(t) = Σ_i (1 − exp(−r_i·t)) · exp(−k_back[j,i]·τ_j)
    """
    if ctx.kback is None:
        raise RecomputeError("Back-exchange rates were not built for this context.")

    kernel = bridge.cython_dpred_bx()
    if kernel is not None:
        return np.asarray(
            kernel(
                np.asarray(lnp, dtype=np.float64),
                np.asarray(tau_hr, dtype=np.float64),
                np.asarray(times_hr, dtype=np.float64),
                np.asarray(ctx.kint, dtype=np.float64),
                np.asarray(ctx.kback, dtype=np.float64),
                np.asarray(assignments, dtype=np.int64),
                ctx.n_term_exclude,
            )
        )

    rates = _rates(np.asarray(lnp, float), ctx.kint)
    out = np.zeros((len(assignments), len(times_hr)), dtype=float)
    for i, (_, start, end) in enumerate(assignments):
        for j in range(int(start) + ctx.n_term_exclude - 1, int(end)):
            if j >= len(rates):
                break
            r, kb = rates[j], ctx.kback[i, j]
            if r < 0 or kb < 0:
                continue
            out[i] += (1.0 - np.exp(-r * times_hr)) * np.exp(-kb * tau_hr[i])
    return out


def n_exchangeable(
    lnp: np.ndarray,
    ctx: KineticContext,
    assignments: np.ndarray,
) -> np.ndarray:
    """Theoretical exchangeable-amide count per peptide (the N_ex denominator)."""
    non_exchangeable = (ctx.kint == -1) | (np.asarray(lnp, float) == -1)
    counts = np.zeros(len(assignments), dtype=float)
    for i, (_, start, end) in enumerate(assignments):
        window = range(int(start) + ctx.n_term_exclude - 1, int(end))
        counts[i] = sum(
            1 for j in window if 0 <= j < len(non_exchangeable) and not non_exchangeable[j]
        )
    return counts


def dense_time_grid(
    t_min: float, t_max: float, n_points: int, unit: str = "hr"
) -> tuple[np.ndarray, np.ndarray]:
    """
    Build a log-spaced time grid.

    Returns ``(grid_in_unit, grid_in_hours)`` so plots can label the axis in
    the user's unit while the model is always evaluated in hours.
    """
    if t_min <= 0 or t_max <= t_min:
        raise ValueError("Require 0 < t_min < t_max for a logarithmic time grid.")
    grid = np.logspace(np.log10(t_min), np.log10(t_max), int(n_points))
    return grid, time_to_hours(grid, unit)


# ─────────────────────────────────────────────────────────────────────────────
# Fractional <-> absolute conversion
# ─────────────────────────────────────────────────────────────────────────────

@dataclass
class Denominator:
    """The per-peptide factor linking fractional and absolute uptake."""

    values: np.ndarray
    kind: str        # 'empirical_maxd' | 'bx_dmax' | 'theoretical_nex'
    description: str


def uptake_denominator(
    bundle: RunBundle,
    ctx: KineticContext | None = None,
    lnp: np.ndarray | None = None,
) -> Denominator:
    """
    Choose the correct per-peptide denominator for unit conversion.

    Preference order, most to least faithful:

    1. ``D_max_Da`` from a back-exchange run's .bx_pct.csv — the fitted
       ceiling, which already accounts for back-exchange loss.
    2. The empirical MaxD recovered from the DynamX source for a run
       normalised with method 1 or 2 — the exact denominator the fit used.
    3. The theoretical exchangeable-amide count N_ex — correct only in the
       absence of back-exchange, so it is reported as such.
    """
    if bundle.bx_pct is not None and bundle.bx_pct["d_max_da"]:
        return Denominator(
            values=np.asarray(bundle.bx_pct["d_max_da"], dtype=float),
            kind="bx_dmax",
            description="Fitted back-exchange ceiling D_max (Da) from .bx_pct.csv",
        )

    exp = bundle.experimental
    if exp is not None and exp.max_uptake is not None and np.isfinite(exp.max_uptake).any():
        norm = bundle.settings.get("dynamix_norm_method")
        label = {
            "1": "theoretical MaxUptake x D2O%",
            "2": "fully-deuterated reference minus control",
        }.get(str(norm), "empirical MaxD")
        return Denominator(
            values=np.asarray(exp.max_uptake, dtype=float),
            kind="empirical_maxd",
            description=f"Empirical MaxD from the DynamX source ({label})",
        )

    if ctx is None or lnp is None or bundle.assignments is None:
        raise RecomputeError(
            "No empirical denominator is available for this run and the "
            "theoretical fallback needs a kinetic context and an ln(P) vector."
        )
    return Denominator(
        values=n_exchangeable(lnp, ctx, bundle.assignments),
        kind="theoretical_nex",
        description=(
            "Theoretical exchangeable-amide count N_ex — ignores back-exchange "
            "loss, so absolute values are upper bounds"
        ),
    )


def convert_uptake(
    matrix: np.ndarray,
    from_scale: str,
    to_scale: str,
    denominator: Denominator | None,
) -> np.ndarray:
    """Convert an uptake matrix between 'fraction' and 'Da'."""
    if from_scale == to_scale:
        return matrix
    if denominator is None:
        raise RecomputeError(
            f"Converting uptake from {from_scale} to {to_scale} needs a "
            f"per-peptide denominator, which is unavailable for this run."
        )
    denom = np.asarray(denominator.values, dtype=float).reshape(-1, 1)
    if denom.shape[0] != matrix.shape[0]:
        raise RecomputeError(
            f"Denominator has {denom.shape[0]} peptides but the uptake matrix "
            f"has {matrix.shape[0]}."
        )
    with np.errstate(divide="ignore", invalid="ignore"):
        if from_scale == "fraction" and to_scale == "Da":
            return matrix * denom
        if from_scale == "Da" and to_scale == "fraction":
            return np.where(denom != 0, matrix / denom, np.nan)
    raise ValueError(f"Unsupported uptake conversion {from_scale!r} -> {to_scale!r}")
