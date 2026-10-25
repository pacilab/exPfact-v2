"""
DIVE - predicted isotopic envelopes.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    Predicts the isotopic distribution of a peptide as it takes up
    deuterium, from the fitted ln(P) values of the residues it contains.
    The natural-abundance envelope comes from the ExPfact core
    (Hisotope.fully_protonated_envelope); the deuteration distribution is
    computed here as a Poisson binomial.

    The reference implementation in isenv_functions.py enumerates every
    subset of exchanging residues, which costs O(2^n) and is impractical
    beyond very short peptides. Convolving the per-residue Bernoulli
    distributions gives the identical distribution in O(n^2), and the two
    are checked against each other in the test suite.

Inputs:
    A loaded run, a peptide, a charge state and labelling times.

Outputs:
    Per-timepoint m/z sticks with absolute and relative intensities.
"""
from __future__ import annotations

from typing import Any

import numpy as np

from . import bridge, recompute as rc  # noqa: F401  (bridge sets up sys.path)
from .loaders import RunBundle
from .units import hours_to_time, time_to_hours

#: Mass difference between deuterium and hydrogen, in daltons.
DEUTERIUM_MASS_SHIFT = 1.006277


def poisson_binomial(probabilities: np.ndarray) -> np.ndarray:
    """
    Distribution of the number of successes among independent Bernoulli trials.

    Each exchangeable amide is an independent trial whose success
    probability is its own extent of exchange at time t. Convolving the
    trials one at a time yields the exact distribution of the total number
    of deuterons.
    """
    dist = np.array([1.0])
    for p in np.asarray(probabilities, dtype=float):
        p = min(max(float(p), 0.0), 1.0)
        shifted = np.zeros(len(dist) + 1)
        shifted[:-1] += dist * (1.0 - p)
        shifted[1:] += dist * p
        dist = shifted
    return dist


def exchange_probabilities(
    lnp: np.ndarray,
    kint: np.ndarray,
    t_hours: float,
) -> np.ndarray:
    """
    Per-residue probability of having exchanged by time *t*.

    Residues flagged as non-exchangeable (kint or ln(P) of -1: prolines and
    the first amide of the peptide) are excluded rather than assigned a
    probability of zero, so they do not pad the distribution with residues
    that were never in play.
    """
    lnp = np.asarray(lnp, dtype=float)
    kint = np.asarray(kint, dtype=float)
    usable = (kint > 0) & (lnp != -1)
    rates = np.zeros(lnp.shape)
    with np.errstate(over="ignore"):
        rates[usable] = kint[usable] / (np.exp(lnp[usable]) + 1.0)
    return 1.0 - np.exp(-rates[usable] * t_hours)


def peptide_envelope(
    bundle: RunBundle,
    peptide_row: int,
    charge: int = 1,
    times: list[float] | None = None,
    time_unit: str = "min",
    source: str = "best",
    kint_reference: str | None = None,
) -> dict[str, Any]:
    """
    Predicted isotopic envelopes for one peptide across a labelling series.

    The envelope at each time is the natural-abundance distribution of the
    undeuterated peptide convolved with the Poisson-binomial distribution
    of deuterons taken up, placed on the m/z axis for the requested charge.
    """
    ass = bundle.assignments
    if ass is None:
        raise ValueError("This run has no peptide assignments.")
    if not 0 <= peptide_row < len(ass):
        raise IndexError(f"Peptide row {peptide_row} is out of range.")
    if not bundle.sequence:
        raise ValueError("A sequence is required to predict isotopic envelopes.")

    ctx = rc.build_context(bundle, kint_reference=kint_reference)
    _, start, end = ass[peptide_row]
    start, end = int(start), int(end)

    lnp_full = bundle.best_lnp if source == "best" else bundle.mean_lnp
    if lnp_full is None:
        lnp_full = bundle.best_lnp if bundle.best_lnp is not None else bundle.mean_lnp
    if lnp_full is None:
        raise ValueError("This run has no ln(P) profile to predict an envelope from.")

    # The first n_term_exclude amides of a peptide cannot report, matching
    # the convention used throughout the fit.
    lo = start + ctx.n_term_exclude - 1
    window = slice(lo, end)
    lnp = np.asarray(lnp_full, float)[window]
    kint = np.asarray(ctx.kint, float)[window]
    peptide_seq = bundle.sequence[start - 1:end]

    from Hisotope import fully_protonated_envelope  # ExPfact core, via bridge's sys.path

    pi0 = fully_protonated_envelope(peptide_seq, int(charge), write=False)
    if not pi0:
        raise ValueError(f"Could not compute a natural-abundance envelope for {peptide_seq}.")
    mz0 = np.array(list(pi0.keys()), dtype=float)
    intensity0 = np.array(list(pi0.values()), dtype=float)

    if times is None:
        if bundle.experimental is not None:
            times_hr = np.asarray(bundle.experimental.times_hr, float)
        elif bundle.best_dpred_times_hr is not None:
            times_hr = np.asarray(bundle.best_dpred_times_hr, float)
        else:
            raise ValueError("No labelling times are available for this run.")
        display_times = hours_to_time(times_hr, time_unit)
    else:
        display_times = np.asarray(times, dtype=float)
        times_hr = time_to_hours(display_times, time_unit)

    n_exchangeable = int(np.count_nonzero((kint > 0) & (lnp != -1)))
    # Extend the m/z axis far enough to hold every possible deuteration state.
    n_sticks = len(mz0) + n_exchangeable
    step = DEUTERIUM_MASS_SHIFT / max(int(charge), 1)
    mz_axis = mz0[0] + step * np.arange(n_sticks)

    frames: list[dict[str, Any]] = []
    for t_display, t_hr in zip(display_times, times_hr):
        probs = exchange_probabilities(lnp, kint, float(t_hr))
        deuteration = poisson_binomial(probs)
        spectrum = np.convolve(intensity0, deuteration)[:n_sticks]
        total = spectrum.sum()
        normalised = spectrum / total * 100.0 if total > 0 else spectrum
        peak = normalised.max() if normalised.size else 0.0
        centroid = (
            float(np.sum(mz_axis * normalised) / np.sum(normalised))
            if normalised.sum() > 0 else None
        )
        frames.append({
            "time": float(t_display),
            "time_hr": float(t_hr),
            "intensity": normalised,
            "relative": normalised / peak * 100.0 if peak > 0 else normalised,
            "centroid_mz": centroid,
            "mean_deuterons": float(np.sum(np.arange(len(deuteration)) * deuteration)),
        })

    return {
        "peptide": {
            "row": peptide_row,
            "start": start,
            "end": end,
            "sequence": peptide_seq,
            "n_exchangeable": n_exchangeable,
            "n_term_exclude": ctx.n_term_exclude,
        },
        "charge": int(charge),
        "mz": mz_axis,
        "undeuterated": np.pad(intensity0, (0, n_sticks - len(intensity0)))
        / max(intensity0.sum(), 1e-12) * 100.0,
        "time_unit": time_unit,
        "frames": frames,
        "source": source,
        "context": ctx.as_dict(),
    }
