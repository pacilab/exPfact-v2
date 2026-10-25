"""
Input Validation for exPfact

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    One place that checks the content of exPfact inputs before they reach
    the fitting engine or the Cython kernel (which runs without bounds
    checking). Every check raises InputError with a message that names the
    file, row or value at fault, so a bad input stops with a clear reason
    instead of a traceback, a silent zero or an out-of-range memory read.

Inputs:
    Arrays and strings already read by read.py (assignments, times,
    sequence, uptake matrix, weights, ln(P) profile) plus the labeling
    conditions.

Outputs:
    None on success; InputError on failure. validate_dataset() also
    returns a list of non-fatal warnings (e.g. peptides with no data).
"""

from typing import List, Optional

import numpy as np

#: One-letter codes the intrinsic-rate tables understand ('B' = cis proline).
VALID_RESIDUES = set("ACDEFGHIKLMNPQRSTVWY") | {"B"}


class InputError(ValueError):
    """Raised when an input file or value cannot be used by exPfact."""


def validate_sequence(seq: str) -> None:
    """Sequence must be non-empty and use only the supported one-letter codes."""
    if not seq:
        raise InputError("The sequence is empty.")
    bad = sorted({c for c in seq if c not in VALID_RESIDUES})
    if bad:
        pos = next(i for i, c in enumerate(seq, 1) if c in bad)
        raise InputError(
            f"The sequence contains unsupported characters {bad} (first at position {pos}). "
            f"Use one-letter amino-acid codes only (B = cis proline)."
        )


def validate_assignments(assignments: np.ndarray, seq_len: Optional[int] = None,
                         n_term_exclude: int = 1) -> None:
    """
    Every peptide must satisfy 1 <= start <= end <= len(sequence), and its
    window must keep at least one residue after the N-terminal exclusion.
    """
    if int(n_term_exclude) != n_term_exclude or n_term_exclude < 0:
        # the uptake kernel indexes residues from start + n_term_exclude - 1 without bounds checks
        raise InputError(f"The N-terminal exclusion must be a whole number >= 0; got {n_term_exclude}.")
    ass = np.asarray(assignments)
    if ass.size == 0:
        raise InputError("The assignments file lists no peptides.")
    if ass.ndim != 2 or ass.shape[1] < 3:
        raise InputError("Assignments must have three columns: index, start, end.")
    for row in ass:
        idx, start, end = int(row[0]), int(row[1]), int(row[2])
        if start < 1:
            raise InputError(f"Peptide {idx}: start residue {start} is below 1.")
        if end < start:
            raise InputError(f"Peptide {idx}: end residue {end} is before start residue {start}.")
        if seq_len is not None and end > seq_len:
            raise InputError(
                f"Peptide {idx}: end residue {end} is beyond the sequence length ({seq_len})."
            )
        if end - start + 1 <= n_term_exclude:
            raise InputError(
                f"Peptide {idx} ({start}-{end}) has no residues left after excluding "
                f"{n_term_exclude} N-terminal residue(s)."
            )
    idx = ass[:, 0].astype(int)
    if len(set(idx.tolist())) != len(idx):
        dup = sorted({i for i in idx.tolist() if (idx == i).sum() > 1})
        raise InputError(f"Duplicate peptide indices in the assignments: {dup}.")


def validate_times(times: np.ndarray) -> None:
    """Times must be finite, non-negative and strictly increasing."""
    t = np.atleast_1d(np.asarray(times, dtype=float))
    if t.size == 0:
        raise InputError("No labeling time points were found.")
    if not np.all(np.isfinite(t)):
        raise InputError("Labeling times contain non-finite values (nan/inf).")
    if np.any(t < 0):
        raise InputError(f"Labeling times must be non-negative; got {t[t < 0].tolist()}.")
    if np.any(np.diff(t) <= 0):
        raise InputError(
            "Labeling times must be strictly increasing (no duplicates); "
            f"got {t.tolist()}."
        )


def validate_conditions(temperature: Optional[float], pH: Optional[float]) -> None:
    """Temperature in Kelvin must be positive; pH must be a finite number in 0-14."""
    if temperature is not None:
        if not np.isfinite(temperature) or temperature <= 0:
            raise InputError(f"Temperature must be a positive value in Kelvin; got {temperature}.")
        if temperature < 200:
            raise InputError(
                f"Temperature {temperature} looks like Celsius; exPfact expects Kelvin "
                f"(e.g. 298.15 for 25 degC)."
            )
    if pH is not None and (not np.isfinite(pH) or pH < 0 or pH > 14):
        raise InputError(f"pH must be between 0 and 14; got {pH}.")


def validate_uptake(dexp: np.ndarray, times: np.ndarray,
                    n_peptides: Optional[int] = None) -> List[str]:
    """
    The uptake matrix must match the peptide and time counts and contain at
    least one measured value. Returns warnings for peptides with no data.
    """
    d = np.asarray(dexp, dtype=float)
    if d.ndim != 2 or d.size == 0:
        raise InputError("The uptake matrix is empty.")
    t = np.atleast_1d(times)
    if d.shape[1] != t.size:
        raise InputError(
            f"The uptake matrix has {d.shape[1]} time columns but {t.size} time points."
        )
    if n_peptides is not None and d.shape[0] != n_peptides:
        raise InputError(
            f"The uptake data has {d.shape[0]} peptides but the assignments list {n_peptides}."
        )
    if np.isinf(d).any():
        raise InputError("The uptake matrix contains infinite values.")
    if not np.isfinite(d).any():
        raise InputError("The uptake matrix contains no measured values (all missing).")
    empty = [i + 1 for i in range(d.shape[0]) if not np.isfinite(d[i]).any()]
    warnings = []
    if empty:
        warnings.append(
            f"{len(empty)} peptide(s) have no measured values and do not constrain the fit: {empty}"
        )
    return warnings


def validate_weights(weights: np.ndarray, dexp_shape) -> None:
    """Weights must match the uptake matrix shape and be finite and non-negative."""
    w = np.asarray(weights, dtype=float)
    if w.shape != tuple(dexp_shape):
        raise InputError(
            f"The weights matrix has shape {w.shape} but the uptake data has shape {tuple(dexp_shape)}."
        )
    if not np.all(np.isfinite(w)):
        raise InputError("Weights must be finite numbers (no nan/inf).")
    if np.any(w < 0):
        raise InputError("Weights must be non-negative.")


def validate_pfacts(lnp: np.ndarray, seq_len: Optional[int] = None) -> None:
    """A ln(P) profile must be finite and, if a sequence is known, cover it exactly."""
    p = np.asarray(lnp, dtype=float)
    if p.size == 0:
        raise InputError("The protection-factor file is empty.")
    if not np.all(np.isfinite(p)):
        raise InputError("The protection-factor file contains non-finite values.")
    if seq_len is not None and p.size != seq_len:
        raise InputError(
            f"The protection-factor file has {p.size} residues but the sequence has {seq_len}."
        )


def validate_dataset(dexp: np.ndarray, times: np.ndarray, assignments: np.ndarray,
                     sequence: Optional[str] = None, n_term_exclude: int = 1,
                     weights: Optional[np.ndarray] = None,
                     temperature: Optional[float] = None, pH: Optional[float] = None) -> List[str]:
    """Run every check a fit needs; return non-fatal warnings."""
    if sequence is not None:
        validate_sequence(sequence)
    validate_assignments(assignments, len(sequence) if sequence else None, n_term_exclude)
    validate_times(times)
    warnings = validate_uptake(dexp, times, len(np.asarray(assignments)))
    if weights is not None:
        validate_weights(weights, np.asarray(dexp).shape)
    validate_conditions(temperature, pH)
    return warnings
