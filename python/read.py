"""
File Readers for HDX-MS Input Files

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Collection of file-reading utilities shared across the exPfact
    suite: peptide assignments, protein sequences, MaxD (fully
    deuterated control) values, protection factors, intrinsic exchange
    rates, labeling time points, experimental uptake (.dexp/DynamX),
    and fitting-settings files.

Inputs:
    Paths to the various exPfact file formats (.ass, .seq, .pfact,
    .kint, .dexp, MaxD files, DynamX CSV exports, settings files).

Outputs:
    Return values only (numpy arrays, strings, dicts) — this module
    performs no file writing.
"""

import ast
import os
import numpy as np
from pathlib import Path
from scipy.interpolate import PchipInterpolator
from scipy.optimize import curve_fit
from typing import Any, Dict, List, Tuple, Union


def read_assignments(assignment_file: Union[str, Path]) -> np.ndarray:
    """
    Reads peptide assignment data.

    Parameters
    ----------
    assignment_file : str or Path
        Path to the assignment file.

    Returns
    -------
    np.ndarray
        2D array of assignments [index, start, end].
    """
    assignments = []
    with open(assignment_file, 'r') as f:
        for line in f:
            parts = line.strip().split()
            if len(parts) >= 3:
                assignments.append([int(parts[0]), int(parts[1]), int(parts[2])])
    return np.array(assignments, dtype=int)


def read_seq(seq_file: Union[str, Path]) -> str:
    """
    Reads a protein sequence from a file.

    Parameters
    ----------
    seq_file : str or Path
        Path to the sequence file.

    Returns
    -------
    str
        Amino acid sequence as a string. FASTA header lines ('>...') are
        skipped and wrapped lines are joined, so a FASTA file reads the
        same as a one-line .seq file.
    """
    with open(seq_file, 'r') as f:
        lines = [ln.strip() for ln in f if not ln.lstrip().startswith(">")]
    return "".join("".join(lines).split())


def read_maxd(maxd_file: Union[str, Path]) -> np.ndarray:
    """
    Read a MaxD (fully-deuterated control) file.

    File format: one floating-point value per line (or whitespace-separated
    on a single line), giving the measured absolute uptake (Da) of the
    fully-deuterated control for each peptide, in the SAME order as the
    rows of the .dexp / assignments file.

    Lines may optionally be prefixed by the 1-based peptide index, in which
    case the first column is the index and the second column is the value.

    Parameters
    ----------
    maxd_file : str or Path
        Path to the MaxD file.

    Returns
    -------
    np.ndarray
        1D array of MaxD uptake values (Da), one per peptide.
    """
    values: List[float] = []
    with open(maxd_file, "r") as f:
        for raw in f:
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) == 1:
                values.append(float(parts[0]))
            elif len(parts) >= 2:
                # peptide_idx value  (we trust order; idx is just a label)
                values.append(float(parts[1]))
    return np.asarray(values, dtype=float)


def read_pfact(pfact_file: Union[str, Path]) -> np.ndarray:
    """
    Reads protection factors.

    Parameters
    ----------
    pfact_file : str or Path
        Path to the protection factor file.

    Returns
    -------
    np.ndarray
        1D array of ln(P) values, index i holding residue i + 1. -1 marks a
        non-exchangeable residue (proline, N-terminus, not fitted); every
        other value, 0 included, is a real ln(P).

    Raises
    ------
    InputError
        If a line has fewer than two columns or the residue numbers are not
        1, 2, 3, ... with no gaps, duplicates or reordering (values are
        positional, so a gap would shift every later residue).
    """
    from validation import InputError

    values = []
    with open(pfact_file, 'r') as f:
        for line_no, line in enumerate(f, 1):
            parts = line.split()
            if not parts or parts[0].startswith('#'):
                continue
            if len(parts) < 2:
                raise InputError(f"{pfact_file}, line {line_no}: expected '<residue> <ln(P)>', "
                                 f"got '{line.strip()}'.")
            try:
                resnum = float(parts[0])
                val = float(parts[1])
            except ValueError:
                raise InputError(f"{pfact_file}, line {line_no}: '{line.strip()}' is not numeric.") from None
            expected = len(values) + 1
            if resnum != expected:
                raise InputError(
                    f"{pfact_file}, line {line_no}: residue {parts[0]} found where residue {expected} "
                    f"was expected. Residues must be numbered 1, 2, 3, ... with no gaps; "
                    f"write -1 for residues without a value.")
            values.append(val)
    return np.array(values, dtype=float)


def read_kint(kint_file: Union[str, Path]) -> np.ndarray:
    """
    Reads intrinsic exchange rates.

    Parameters
    ----------
    kint_file : str or Path
        Path to the kint file.

    Returns
    -------
    np.ndarray
        1D array of intrinsic rates.
    """
    values = []
    with open(kint_file, 'r') as f:
        for line in f:
            parts = line.strip().split()
            if len(parts) >= 2:
                values.append(float(parts[1]))
    return np.array(values, dtype=float)


def read_time_points(time_points_file: Union[str, Path]) -> np.ndarray:
    """
    Reads time points from a text file.

    Parameters
    ----------
    time_points_file : str or Path

    Returns
    -------
    np.ndarray
        1D array of time points (also for a file holding a single time).
    """
    return np.atleast_1d(np.loadtxt(time_points_file, dtype=float))


def read_dexp(dexp_file: Union[str, Path]) -> Tuple[np.ndarray, np.ndarray]:
    """
    Reads D-uptake values and associated time points from a .dexp file.

    Parameters
    ----------
    dexp_file : str or Path

    Returns
    -------
    Tuple[np.ndarray, np.ndarray]
        Transposed uptake matrix [peptides x timepoints],
        and corresponding 1D array of time points.
    """
    uptake_data = []
    time_data = []

    with open(dexp_file, 'r') as f:
        for lineno, line in enumerate(f, 1):
            tokens = line.strip().split()
            if len(tokens) >= 2 and not tokens[0].startswith("#"):
                try:
                    values = [float(val) for val in tokens]
                except ValueError as exc:
                    raise ValueError(f"{dexp_file}, line {lineno}: {exc}") from None
                if uptake_data and len(values) - 1 != len(uptake_data[0]):
                    raise ValueError(
                        f"{dexp_file}, line {lineno}: {len(values) - 1} uptake values, but the "
                        f"first row has {len(uptake_data[0])}. Every row needs one value per "
                        f"peptide (use nan for a missing measurement)."
                    )
                time_data.append(values[0])
                uptake_data.append(values[1:])

    return np.array(uptake_data, dtype=float).T, np.array(time_data, dtype=float)


def interpolate_dexp(
    dexp: np.ndarray,
    times: np.ndarray,
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Fill NaN values in the experimental uptake matrix using PCHIP
    interpolation per peptide.

    PCHIP (Piecewise Cubic Hermite Interpolating Polynomial) is used
    because it preserves monotonicity between data points, which matches
    the physical behaviour of HDX uptake curves.

    For each peptide (row of *dexp*):

    * **Interpolation** — NaN values that fall *between* the first and
      last valid time points are filled by evaluating the PCHIP
      interpolant built from the valid observations.
    * **Extrapolation** — NaN values that fall *after* the last valid
      time point are clamped to the last measured value (conservative
      plateau assumption).  NaN values *before* the first valid point
      are clamped to the first measured value.
    * **Clamping** — Interpolated values are clipped at 0 from below only;
      uptake in Da runs up to the peptide's amide count, so there is no
      upper clip.
    * **Skip condition** — Peptides with fewer than 2 valid (non-NaN)
      points are left untouched; the existing NaN-masking in the cost
      function will handle them.

    Parameters
    ----------
    dexp : np.ndarray
        Experimental uptake matrix of shape (n_peptides, n_timepoints).
        May contain NaN for unmeasured peptide/time-point combinations.
    times : np.ndarray
        1-D array of time points with length n_timepoints.

    Returns
    -------
    Tuple[np.ndarray, np.ndarray]
        filled_dexp : np.ndarray
            Copy of *dexp* with NaN values replaced by interpolated /
            extrapolated estimates.  Original measured values are never
            modified.
        interp_mask : np.ndarray
            Boolean array of the same shape as *dexp*.  True where a
            value was filled by interpolation or extrapolation, False
            where the original measurement was kept.
    """
    filled = dexp.copy()
    interp_mask = np.zeros_like(dexp, dtype=bool)
    n_peptides, n_times = dexp.shape

    n_interpolated = 0
    n_extrapolated = 0
    n_skipped_peptides = 0

    for i in range(n_peptides):
        row = dexp[i, :]
        nan_mask = np.isnan(row)

        # Nothing to do if no NaN values in this peptide
        if not nan_mask.any():
            continue

        valid_idx = np.where(~nan_mask)[0]

        # Need at least 2 valid points for PCHIP
        if len(valid_idx) < 2:
            n_skipped_peptides += 1
            continue

        t_valid = times[valid_idx]
        v_valid = row[valid_idx]

        # Build PCHIP interpolant (extrapolate=False → NaN outside range)
        pchip = PchipInterpolator(t_valid, v_valid, extrapolate=False)

        nan_idx = np.where(nan_mask)[0]
        interpolated_values = pchip(times[nan_idx])

        # Separate interior interpolation from boundary extrapolation
        first_valid = valid_idx[0]
        last_valid = valid_idx[-1]
        last_value = row[last_valid]
        first_value = row[first_valid]

        for j, idx in enumerate(nan_idx):
            if np.isnan(interpolated_values[j]):
                # Outside the valid range — clamp
                if idx > last_valid:
                    filled[i, idx] = last_value
                else:
                    filled[i, idx] = first_value
                n_extrapolated += 1
            else:
                filled[i, idx] = interpolated_values[j]
                n_interpolated += 1
            interp_mask[i, idx] = True

        # Uptake is non-negative, but its upper bound is the peptide's amide
        # count, not 1: ExPfact 2 works in daltons throughout. Clamping at 1
        # here would destroy absolute-uptake data, so only the floor is applied.
        filled[i, nan_idx] = np.clip(filled[i, nan_idx], 0.0, None)

    # Import logger here to avoid circular imports at module level
    from logger import log
    total_nan = np.isnan(dexp).sum()
    total_filled = interp_mask.sum()
    remaining_nan = np.isnan(filled).sum()
    log.info(
        f"PCHIP interpolation: {total_nan} NaN values found, "
        f"{n_interpolated} interpolated, {n_extrapolated} extrapolated "
        f"(clamped), {n_skipped_peptides} peptides skipped (<2 valid "
        f"points), {remaining_nan} NaN remaining"
    )

    return filled, interp_mask


def _one_phase_hdx(t: np.ndarray, a: float, k: float) -> np.ndarray:
    """One-phase HDX exponential association model."""
    return a * (1.0 - np.exp(-k * t))


def fill_dexp_kinetic_1phase(
    dexp: np.ndarray,
    times: np.ndarray,
    *,
    kint: np.ndarray = None,
    assignments: np.ndarray = None,
    a_upper_cap: float = 1.0,
    maxfev: int = 20000,
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Fill NaN values in the experimental uptake matrix by fitting each peptide
    uptake curve to a one-phase HDX kinetic model.

    The model is:

        y(t) = A * (1 - exp(-k * t))

    where A is the plateau uptake (a fraction or Da, the scale of *dexp*)
    and k is the effective exchange rate.

    When *kint* and *assignments* are provided the fit is physically constrained:
      - A is bounded to [0, a_upper], where a_upper is a_upper_cap (1 for
        fractional data), lifted to 1.05 x the largest observed value when the
        data exceed it (uptake in Da).
      - k is bounded to [0, kint_avg] where kint_avg is the mean intrinsic
        exchange rate of exchangeable residues in the peptide.  This enforces
        the HDX constraint that the observed rate cannot exceed the intrinsic
        (unprotected) rate.  The initial guess for k is kint_avg (pfact = 1).

    Parameters
    ----------
    dexp : np.ndarray
        Experimental uptake matrix of shape (n_peptides, n_timepoints).
        May contain NaN for unmeasured peptide/time-point combinations.
    times : np.ndarray
        1-D array of time points with length n_timepoints.
    kint : np.ndarray, optional
        Per-residue intrinsic exchange rates (hr^-1), length = n_residues.
        Values of -1 indicate non-exchangeable positions (prolines, N-terminus).
    assignments : np.ndarray, optional
        Peptide assignment array of shape (n_peptides, 3): [index, start, end]
        with 1-based residue numbers.
    a_upper_cap : float, optional
        Ceiling for A when the data stay below it. Default is 1.0 (fractional
        uptake); for data above it (Da) the ceiling is lifted automatically to
        1.05 x the peptide's largest observed value.
    maxfev : int, optional
        Maximum number of function evaluations for the non-linear fit.

    Returns
    -------
    Tuple[np.ndarray, np.ndarray]
        filled_dexp : np.ndarray
            Copy of *dexp* with NaN values replaced by model predictions.
            Original measured values are never modified.
        fill_mask : np.ndarray
            Boolean array of the same shape as *dexp*. True where a value was
            filled (originally NaN), False where the original measurement was kept.
    """
    filled = dexp.copy()
    fill_mask = np.zeros_like(dexp, dtype=bool)
    n_peptides, _ = dexp.shape

    n_found_nan = int(np.isnan(dexp).sum())
    n_filled = 0
    n_fit_ok = 0
    n_fit_fail = 0
    n_skipped = 0

    for i in range(n_peptides):
        row = dexp[i, :]
        nan_mask = np.isnan(row)

        if not nan_mask.any():
            continue

        valid_mask = ~nan_mask
        if valid_mask.sum() < 2:
            n_skipped += 1
            continue

        t_valid = times[valid_mask]
        y_valid = row[valid_mask]

        # A is the plateau uptake, bounded below by what was actually observed.
        # The default cap of 1.0 suits fractional data; uptake in daltons runs to
        # the peptide's amide count, so the cap is lifted to the observed maximum
        # whenever the data exceed it rather than silently truncating the fit.
        a_upper = max(float(a_upper_cap), float(np.nanmax(y_valid)) * 1.05)

        # Initial guess for A: max observed, clipped to a_upper.
        a0 = min(max(float(np.nanmax(y_valid)), 1e-6), a_upper)

        # Per-peptide intrinsic rate: mean kint of exchangeable residues.
        # This sets the physical upper bound on k (pfact >= 1 always).
        k_upper = np.inf
        if kint is not None and assignments is not None and i < len(assignments):
            start = int(assignments[i, 1])
            end = int(assignments[i, 2])
            pep_kints = kint[start - 1:end]
            valid_kints = pep_kints[pep_kints > 0]
            if len(valid_kints) > 0:
                k_upper = float(np.mean(valid_kints))

        # Initial guess for k: always estimated from the measured data.
        # Starting k0 at k_upper (the boundary) causes TRF to converge poorly
        # for protected peptides where the true rate << kint.
        positive_time_mask = t_valid > 0
        if np.any(positive_time_mask) and a0 > 0:
            t_min = float(np.min(t_valid[positive_time_mask]))
            idx_min = np.where((times == t_min) & valid_mask)[0]
            y_min = float(row[idx_min[0]]) if len(idx_min) else float(y_valid[positive_time_mask][0])
            frac = 1.0 - (y_min / a0) if a0 > 0 else 0.5
            if 0.0 < frac < 1.0:
                k0 = -np.log(frac) / max(t_min, 1e-8)
            else:
                k0 = 1.0 / max(t_min, 1e-6)
        else:
            k0 = 1.0

        # Clip k0 into the allowed range — k_upper is a physical ceiling, not a target.
        k0 = min(k0, k_upper) if k_upper < np.inf else k0

        try:
            popt, _ = curve_fit(
                _one_phase_hdx,
                t_valid,
                y_valid,
                p0=(a0, k0),
                bounds=([0.0, 0.0], [a_upper, k_upper]),
                maxfev=maxfev,
            )
            a_hat, k_hat = float(popt[0]), float(popt[1])
            nan_indices = np.where(nan_mask)[0]
            y_pred = _one_phase_hdx(times[nan_indices], a_hat, k_hat)

            # Apply local constraints so filled values stay within the envelope
            # of surrounding measured points (helps when measured data are noisy).
            valid_indices = np.where(~nan_mask)[0]
            for j, idx in enumerate(nan_indices):
                model_val = float(y_pred[j])

                prev_candidates = valid_indices[valid_indices < idx]
                if len(prev_candidates) > 0:
                    min_val = float(row[prev_candidates[-1]])
                else:
                    min_val = 0.0

                next_candidates = valid_indices[valid_indices > idx]
                if len(next_candidates) > 0:
                    max_val = float(row[next_candidates[0]])
                else:
                    max_val = float(a_upper)

                # Defensive bounds: uptake should not be negative.
                min_val = max(0.0, min_val)

                # If noise makes data non-monotone (prev > next), prevent drops.
                if min_val > max_val:
                    max_val = min_val

                filled_val = float(np.clip(model_val, min_val, max_val))
                # Final safety clamp to physical-ish range
                filled_val = float(np.clip(filled_val, 0.0, a_upper))

                filled[i, idx] = filled_val
                fill_mask[i, idx] = True

            n_filled += int(len(nan_indices))
            n_fit_ok += 1
        except Exception:
            # Leave NaNs as-is; NaN-masking in the cost function still works.
            n_fit_fail += 1

    from logger import log
    remaining_nan = int(np.isnan(filled).sum())
    log.info(
        f"Kinetic fill (1-phase): {n_found_nan} NaN values found, {n_filled} filled, "
        f"fits ok={n_fit_ok}, fits failed={n_fit_fail}, peptides skipped(<2 points)={n_skipped}, "
        f"NaN remaining={remaining_nan}"
    )

    return filled, fill_mask


def filter_peptides(
    dexp: np.ndarray,
    assignments: np.ndarray,
    exclude_indices: List[int],
    weights: np.ndarray = None
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, List[int]]:
    """
    Filter out specified peptides from dexp, assignments, and optionally weights.

    Parameters
    ----------
    dexp : np.ndarray
        Experimental uptake matrix [peptides x timepoints].
    assignments : np.ndarray
        2D array of assignments [index, start, end].
    exclude_indices : List[int]
        1-based peptide indices to exclude (matching first column of assignments).
    weights : np.ndarray, optional
        Weights matrix with same shape as dexp.

    Returns
    -------
    Tuple[np.ndarray, np.ndarray, np.ndarray, List[int]]
        Filtered dexp, assignments, weights (or None), and list of excluded indices that were found.
    """
    if not exclude_indices:
        return dexp, assignments, weights, []

    exclude_set = set(exclude_indices)
    keep_mask = np.array([int(ass[0]) not in exclude_set for ass in assignments])
    found_indices = [int(ass[0]) for ass in assignments if int(ass[0]) in exclude_set]

    filtered_dexp = dexp[keep_mask]
    filtered_assignments = assignments[keep_mask]
    filtered_weights = weights[keep_mask] if weights is not None else None

    return filtered_dexp, filtered_assignments, filtered_weights, found_indices


def read_fitting_settings(settings_file: Union[str, Path]) -> Dict[str, Any]:
    """
    Parse a _settings.txt file produced by write_fitting_settings()
    and return a config dict compatible with main().

    Parameters
    ----------
    settings_file : str or Path
        Path to the settings txt file.

    Returns
    -------
    Dict[str, Any]
        Configuration dictionary with file paths and parameters.
        Data arrays (dexp, weights, sequence) are NOT loaded here.
    """
    section = None
    raw: Dict[str, Dict[str, str]] = {}

    with open(settings_file, 'r') as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("=") or line.startswith("ExPfact") or line.startswith("Generated"):
                continue
            if line.startswith("[") and line.endswith("]"):
                section = line[1:-1]
                raw[section] = {}
                continue
            if section and ":" in line:
                key, _, value = line.partition(":")
                raw[section][key.strip()] = value.strip()

    def _none(val: str):
        """Return None for sentinel strings, otherwise the string."""
        if val in ("None", "Not specified"):
            return None
        return val

    def _float_or_none(val: str):
        v = _none(val)
        return float(v) if v is not None else None

    # --- INPUT FILES ---
    inp = raw.get("INPUT FILES", {})
    dexp_file = _none(inp.get("Experimental uptake"))
    assignments_file = _none(inp.get("Assignments"))
    sequence_file = _none(inp.get("Sequence"))
    pfact_file = _none(inp.get("Initial pfact"))
    weights_file = _none(inp.get("Weights"))
    dexp_scale = inp.get("Input uptake scale", "Da")

    # --- DYNAMIX INPUT ---
    dyn = raw.get("DYNAMIX INPUT", {})
    dynamix_file = _none(dyn.get("DynamX CSV"))
    dynamix_state = _none(dyn.get("State"))
    norm_raw = dyn.get("Normalization method")
    dynamix_norm_method = norm_raw.split()[0] if norm_raw else None
    dynamix_d2o_perc = _float_or_none(dyn.get("D2O%", "None"))
    dynamix_input_time_unit = dyn.get("Input time unit", "min")
    dynamix_format = dyn.get("Export format", "auto")

    # --- GENERAL SETTINGS ---
    gen = raw.get("GENERAL SETTINGS", {})

    temp_str = gen.get("Temperature", "Not specified")
    if temp_str.endswith(" K"):
        temperature = float(temp_str[:-2])
    else:
        temperature = _float_or_none(temp_str)

    pH = _float_or_none(gen.get("pH", "Not specified"))
    harmonic_factor = float(gen.get("Harmonic penalty", "0.0"))
    n_term_exclude = int(gen.get("N-terminal exclude", "1"))
    kint_reference_recorded = "kint reference" in gen
    kint_reference = gen.get("kint reference", "3Ala")
    seed_str = _none(gen.get("Base seed", "None"))
    seed = int(seed_str) if seed_str is not None else None
    output_prefix = gen.get("Output prefix", "output")
    n_rep = int(gen.get("Replicates", "1"))
    n_cores = int(gen.get("Cores", "1"))

    base_dir_str = gen.get("Base directory", "Current working directory")
    base_dir = os.getcwd() if base_dir_str == "Current working directory" else base_dir_str

    interpolate = gen.get("PCHIP interpolation", "No") == "Yes"
    kinetic_fill = gen.get("Kinetic fill (1-phase)", "No") == "Yes"

    # Excluded peptides: stored as e.g. "[1, 5, 12]"
    exclude_str = gen.get("Excluded peptides")
    if exclude_str:
        exclude_list = ast.literal_eval(exclude_str)
        exclude = ",".join(str(x) for x in exclude_list)
    else:
        exclude = None

    # --- INITIALIZATION ---
    init = raw.get("INITIALIZATION", {})
    strategy = init.get("Strategy", "Default initialization")

    random_search_steps = 0
    perturb_std = None
    perturb_dist = "normal"

    if "Random search" in strategy:
        random_search_steps = int(init.get("Random search steps", "0"))
    if "pfact file" in strategy:
        # pfact_file already parsed from INPUT FILES section
        if "perturbation" in strategy:
            perturb_std = _float_or_none(init.get("Perturbation std", "None"))
            perturb_dist = init.get("Perturbation distribution", "normal")

    # --- OPTIMIZER ---
    opt = raw.get("OPTIMIZER", {})
    method = opt.get("Method", "L-BFGS-B")
    tolerance = float(opt.get("Tolerance", "1e-8"))

    # --- BOUNDS ---
    bounds = raw.get("BOUNDS", {})
    lower_bound = _float_or_none(bounds.get("Lower bound (ln P)", "None"))
    upper_bound = _float_or_none(bounds.get("Upper bound (ln P)", "None"))

    # --- BACK-EXCHANGE CORRECTION ---
    def _first_token_or_none(val):
        """Strip a trailing unit (e.g. '273.15 K', 'None hr') and parse the first token."""
        return _float_or_none(val.split()[0]) if val else None

    bx = raw.get("BACK-EXCHANGE CORRECTION", {})
    bx_correct = bx.get("Enabled", "No") == "Yes"
    bx_mode = bx.get("Strategy") if bx_correct else None
    quench_pH = _float_or_none(bx.get("Quench pH", "None")) if bx_correct else None
    quench_temp = _first_token_or_none(bx.get("Quench temperature", "None")) if bx_correct else None
    maxd_file = _none(bx.get("MaxD file", "None")) if bx_correct else None
    tau_lower = _first_token_or_none(bx.get("Tau lower bound", "None")) if bx_correct else None
    tau_upper = _first_token_or_none(bx.get("Tau upper bound", "None")) if bx_correct else None
    bx_joint_drop_last = bx.get("Joint drop last timepoint", "No") == "Yes"

    config: Dict[str, Any] = {
        "base": base_dir,
        "assignments": assignments_file,
        "dexp_file": dexp_file,
        "weights_file": weights_file,
        "sequence_file": sequence_file,
        "pfact": pfact_file,
        "temperature": temperature,
        "pH": pH,
        "harmonic_factor": harmonic_factor,
        "n_term_exclude": n_term_exclude,
        "output": output_prefix,
        "n_rep": n_rep,
        "n_cores": n_cores,
        "random_search_steps": random_search_steps,
        "perturb_std": perturb_std,
        "perturb_dist": perturb_dist,
        "method": method,
        "tolerance": tolerance,
        "lower_bound": lower_bound,
        "upper_bound": upper_bound,
        "exclude": exclude,
        "interpolate": interpolate,
        "kinetic_fill": kinetic_fill,
        "dynamix_file": dynamix_file,
        "dynamix_state": dynamix_state,
        "dynamix_norm_method": dynamix_norm_method,
        "dynamix_d2o_perc": dynamix_d2o_perc,
        "dynamix_input_time_unit": dynamix_input_time_unit,
        "dynamix_format": dynamix_format,
        "kint_reference": kint_reference,
        "kint_reference_recorded": kint_reference_recorded,
        "dexp_scale": dexp_scale,
        "seed": seed,
        "bx_correct": bx_correct,
        "bx_mode": bx_mode,
        "quench_pH": quench_pH,
        "quench_temp": quench_temp,
        "maxd_file": maxd_file,
        "tau_lower": tau_lower,
        "tau_upper": tau_upper,
        "bx_joint_drop_last": bx_joint_drop_last,
    }
    return config


def get_dynamix_states(csv_path: Union[str, Path]) -> List[str]:
    """
    Return the sorted list of unique State labels found in a DynamX cluster CSV.

    Parameters
    ----------
    csv_path : str or Path
        Path to the DynamX cluster CSV file.

    Returns
    -------
    List[str]
        Sorted list of state names.
    """
    import pandas as pd
    df = pd.read_csv(csv_path)
    return sorted(set(str(s) for s in df["State"] if pd.notna(s)))


def read_dynamix_peptides(csv_path: Union[str, Path], state: str) -> List[Tuple[int, int]]:
    """
    Extract unique (start, end) peptide spans for a given state from a
    DynamX CSV file.

    Works for both the cluster format (raw per-charge-state data) and the
    state format (already-aggregated Uptake column) -- both share the
    Start/End/State columns this only reads, so no format flag is needed.

    Parameters
    ----------
    csv_path : str or Path
        Path to the DynamX CSV file (cluster or state format).
    state : str
        State name to extract (must match a value in the 'State' column).

    Returns
    -------
    List[Tuple[int, int]]
        Unique (start, end) peptide spans, in order of first appearance.
    """
    import pandas as pd

    df = pd.read_csv(csv_path)
    data = df[df["State"].astype(str) == str(state)]
    if data.empty:
        available = sorted(set(str(s) for s in df["State"] if pd.notna(s)))
        raise ValueError(
            f"State '{state}' not found in DynamX file. "
            f"Available states: {available}"
        )

    peptides: List[Tuple[int, int]] = []
    for start, end in zip(data["Start"], data["End"]):
        pair = (int(start), int(end))
        if pair not in peptides:
            peptides.append(pair)
    return peptides


def select_charge_states(df):
    """
    Keep one charge state per peptide per state, chosen by intensity.

    For each (State, Start, End) the charge states are ranked by their mean
    ``Inten`` over all rows of that peptide (all time points and replicates).
    At each time point the highest-ranked charge state that has data there is
    kept, so a missing top charge falls back to the next-highest one.

    Parameters
    ----------
    df : pandas.DataFrame
        DynamX cluster-format rows with State, Start, End, Exposure, z, Inten.

    Returns
    -------
    pandas.DataFrame
        The kept rows (original index and columns).
    """
    import pandas as pd

    keys = ["State", "Start", "End"]
    work = df[keys + ["Exposure", "z"]].copy()
    work["Inten"] = pd.to_numeric(df["Inten"], errors="coerce")
    work["t"] = work["Exposure"].round(2)

    # rank 0 = strongest charge state of the peptide (ties: lower z first)
    means = (work.groupby(keys + ["z"])["Inten"].mean().reset_index()
             .sort_values(keys + ["Inten", "z"], ascending=[True] * 3 + [False, True],
                          na_position="last"))
    means["rank"] = means.groupby(keys).cumcount()
    rank = means.set_index(keys + ["z"])["rank"]
    work["rank"] = rank.reindex(pd.MultiIndex.from_frame(work[keys + ["z"]])).to_numpy()

    # per peptide and time point, keep the best-ranked charge state present
    best = work.groupby(keys + ["t"])["rank"].transform("min")
    keep = (work["rank"] == best).to_numpy()

    kept = work[keep]
    kept_rank = kept.groupby(keys + ["t"])["rank"].first()
    print(f"Charge state selection: {len(kept_rank)} peptide-time points, "
          f"{int((kept_rank > 0).sum())} used a lower-ranked charge state (top charge missing).")
    return df[keep].copy()


def read_dynamix(
    csv_path: Union[str, Path],
    state: str,
    norm_method: str,
    d2o_perc: float = None,
    input_time_unit: str = "min",
    output_time_unit: str = "hr",
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Parse a DynamX cluster CSV file and return dexp, times, and assignments
    as in-memory arrays — no intermediate files are written.

    Parameters
    ----------
    csv_path : str or Path
        Path to the DynamX cluster CSV file.
    state : str
        State name to extract (must match a value in the 'State' column).
    norm_method : str
        Normalization method: '1' = theoretical MaxUptake × D2O%;
        '2' = fully deuterated reference (last timepoint);
        '3' = no normalization (raw Da — required when fitting with --bx-correct).
    d2o_perc : float, optional
        D2O percentage of the labeling buffer. Required when norm_method='1'.
    input_time_unit : str
        Time unit used in the DynamX CSV ('sec', 'min', or 'hr'). Default 'min'.
    output_time_unit : str
        Time unit for the returned times array ('sec', 'min', or 'hr'). Default 'hr'.

    Returns
    -------
    dexp : np.ndarray, shape (n_peptides, n_times)
        Normalized deuterium uptake matrix.
    times : np.ndarray, shape (n_times,)
        Labeling time points in output_time_unit.
    assignments : np.ndarray, shape (n_peptides, 3)
        Assignment matrix [[1-based_idx, start_res, end_res], ...].
    max_uptake : np.ndarray, shape (n_peptides,)
        Per-peptide denominator actually used to build the fraction
        (norm_method 1: d2o_perc/100 x MaxUptake; norm_method 2: fd - control,
        the empirical fully-deuterated ceiling). NaN for norm_method 3 (no
        normalization applied). Multiplying a fitted fraction by this value
        reverses the normalization exactly — unlike the theoretical
        exchangeable-amide count (N_ex), which ignores back-exchange loss.

        Note that ExPfact 2 fits absolute uptake: methods 1 and 2 return a
        fraction here, and exPfact.py rescales it by N_j (Eq. 8) before
        fitting, so the value fitted is in daltons either way.
    """
    import pandas as pd

    def _convert_time(t: float, from_unit: str, to_unit: str) -> float:
        to_sec = {"sec": 1.0, "min": 60.0, "hr": 3600.0}
        from_sec = {"sec": 1.0, "min": 1.0 / 60.0, "hr": 1.0 / 3600.0}
        return t * to_sec[from_unit] * from_sec[to_unit]

    alldata = pd.read_csv(csv_path)
    required = ["State", "Start", "End", "Sequence", "Center", "z", "Exposure", "Inten"]
    if norm_method == "1":
        required.append("MaxUptake")
    missing = [c for c in required if c not in alldata.columns]
    if missing:
        hint = (" This looks like a DynamX state export; use --dynamix-format state."
                if "Uptake" in alldata.columns else "")
        raise ValueError(f"DynamX cluster file is missing required columns: {missing}.{hint}")
    # One charge state per peptide per state (see select_charge_states).
    alldata = select_charge_states(alldata).reset_index(drop=True)
    alldata["Dt"] = alldata["Center"] * alldata["z"] - alldata["z"]
    # Every comparison below uses this rounded column, never the raw Exposure,
    # so exposures stored with more than two decimals still match.
    alldata["Time"] = alldata["Exposure"].round(2)

    times_raw = np.sort(alldata["Time"].dropna().unique())

    data = alldata[alldata["State"].astype(str) == str(state)].reset_index(drop=True)
    if data.empty:
        available = sorted(set(str(s) for s in alldata["State"] if pd.notna(s)))
        raise ValueError(
            f"State '{state}' not found in DynamX file. "
            f"Available states: {available}"
        )

    # Collect unique peptides in order of first appearance
    peptides: List[Tuple[int, int]] = []
    for i in range(len(data)):
        pair = (int(data["Start"][i]), int(data["End"][i]))
        if pair not in peptides:
            peptides.append(pair)

    # Method 2: estimate average back-exchange from last timepoint across all peptides
    back_ex_perc = 0.0
    if norm_method == "2":
        final_time = times_raw[-1]
        back_exs = []
        for seq in set(alldata["Sequence"]):
            sub = alldata[(alldata["Sequence"] == seq) & (alldata["Time"] == final_time)]
            if ("MHP" in sub and "MaxUptake" in sub and not sub.empty
                    and sub["MHP"].notna().all() and sub["MaxUptake"].notna().all()):
                fd = sub["Dt"].dropna().mean()
                mhp = sub["MHP"].dropna().mean()
                maxu = sub["MaxUptake"].dropna().mean()
                if maxu != 0:
                    back_exs.append((fd - mhp) / maxu)
        if back_exs:
            back_ex_perc = float(np.mean(back_exs)) * 100.0

    # Method 2 excludes the last timepoint (used only as reference)
    output_times = times_raw[:-1] if norm_method == "2" else times_raw
    converted_times = np.array(
        [_convert_time(t, input_time_unit, output_time_unit) for t in output_times],
        dtype=float,
    )

    dexp_arr = np.zeros((len(peptides), len(output_times)), dtype=float)
    max_uptake_arr = np.full(len(peptides), np.nan, dtype=float)

    for i, (start, end) in enumerate(peptides):
        sub = data[(data["Start"] == start) & (data["End"] == end)]
        control = float(sub[sub["Time"] == times_raw[0]]["Dt"].mean())

        denom = None  # method 3: no normalization
        if norm_method == "1":
            denom = (d2o_perc / 100.0) * float(sub["MaxUptake"].iloc[0])
            max_uptake_arr[i] = denom
        elif norm_method == "2":
            fd = float(sub[sub["Time"] == times_raw[-1]]["Dt"].mean(skipna=True))
            if np.isnan(fd):
                maxu = float(sub["MaxUptake"].iloc[0]) if "MaxUptake" in sub else np.nan
                fd = (back_ex_perc / 100.0) * maxu
            denom = fd - control
            max_uptake_arr[i] = denom
        if denom is not None and not (np.isfinite(denom) and denom > 0):
            # A zero or missing reference cannot normalize: keep the peptide as
            # missing data rather than dividing by zero or inventing a value.
            print(f"Warning: peptide {start}-{end}: normalization reference is {denom} "
                  f"(needs > 0); its uptake is treated as missing.")
            dexp_arr[i, :] = np.nan
            continue

        for j, t in enumerate(output_times):
            data_t = sub[sub["Time"] == t]
            if not data_t.empty:
                if norm_method == "1":
                    dt = (float(data_t["Dt"].mean()) - control) / denom
                elif norm_method == "2":
                    dt = float(((data_t["Dt"] - control) / denom).mean())
                else:
                    dt = float(data_t["Dt"].mean()) - control

                if norm_method in ("1", "2") and not np.isnan(dt):
                    dt = min(max(dt, 0.0), 1.0)
                dexp_arr[i, j] = dt
            else:
                dexp_arr[i, j] = np.nan

    assignments_arr = np.array(
        [[i + 1, start, end] for i, (start, end) in enumerate(peptides)],
        dtype=int,
    )

    return dexp_arr, converted_times, assignments_arr, max_uptake_arr


def read_dynamix_state(
    csv_path: Union[str, Path],
    state: str,
    norm_method: str,
    d2o_perc: float = None,
    input_time_unit: str = "min",
    output_time_unit: str = "hr",
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Parse a DynamX *state*-format CSV file (already-aggregated, mean-uptake
    data with a plain "Uptake" column) and return dexp, times, and
    assignments as in-memory arrays -- no intermediate files are written.

    This is the state-format counterpart to read_dynamix(), which parses
    the raw *cluster*-format CSV instead (Center/z/MHP columns).

    Parameters
    ----------
    csv_path : str or Path
        Path to the DynamX state-format CSV file.
    state : str
        State name to extract (must match a value in the 'State' column).
    norm_method : str
        Normalization method: '1' = theoretical MaxUptake x D2O%;
        '2' = fully deuterated reference (last timepoint, excluded from the
        returned timepoints/dexp -- used only to compute the per-peptide
        ceiling, matching read_dynamix's cluster-format behavior);
        '3' = no normalization (raw Da).
    d2o_perc : float, optional
        D2O percentage of the labeling buffer. Required when norm_method='1'.
    input_time_unit : str
        Time unit used in the CSV ('sec', 'min', or 'hr'). Default 'min'.
    output_time_unit : str
        Time unit for the returned times array ('sec', 'min', or 'hr'). Default 'hr'.

    Returns
    -------
    dexp : np.ndarray, shape (n_peptides, n_times)
        Normalized deuterium uptake matrix. Missing peptide/timepoint
        combinations are NaN.
    times : np.ndarray, shape (n_times,)
        Labeling time points in output_time_unit.
    assignments : np.ndarray, shape (n_peptides, 3)
        Assignment matrix [[1-based_idx, start_res, end_res], ...].
    max_uptake : np.ndarray, shape (n_peptides,)
        Per-peptide denominator used to normalize (NaN for norm_method 3).
    """
    import pandas as pd

    def _convert_time(t: float, from_unit: str, to_unit: str) -> float:
        to_sec = {"sec": 1.0, "min": 60.0, "hr": 3600.0}
        from_sec = {"sec": 1.0, "min": 1.0 / 60.0, "hr": 1.0 / 3600.0}
        return t * to_sec[from_unit] * from_sec[to_unit]

    df = pd.read_csv(csv_path)
    required_cols = ["Start", "End", "Sequence", "State", "Exposure", "Uptake"]
    missing_cols = [col for col in required_cols if col not in df.columns]
    if missing_cols:
        raise ValueError(f"DynamX state file missing required columns: {missing_cols}")

    data = df[df["State"].astype(str) == str(state)].reset_index(drop=True)
    if data.empty:
        available = sorted(set(str(s) for s in df["State"] if pd.notna(s)))
        raise ValueError(
            f"State '{state}' not found in DynamX file. "
            f"Available states: {available}"
        )

    times_raw = np.sort(data["Exposure"].dropna().unique())

    # Method 2 excludes the last timepoint (used only as reference)
    output_times = times_raw[:-1] if norm_method == "2" else times_raw

    converted_times = np.array(
        [_convert_time(t, input_time_unit, output_time_unit) for t in output_times],
        dtype=float,
    )

    # Collect unique peptides in order of first appearance
    peptides: List[Tuple[int, int]] = []
    for i in range(len(data)):
        pair = (int(data["Start"][i]), int(data["End"][i]))
        if pair not in peptides:
            peptides.append(pair)

    dexp_arr = np.zeros((len(peptides), len(output_times)), dtype=float)
    max_uptake_arr = np.full(len(peptides), np.nan, dtype=float)

    for i, (start, end) in enumerate(peptides):
        sub = data[(data["Start"] == start) & (data["End"] == end)]

        if norm_method == "1":
            if d2o_perc is None:
                raise ValueError("d2o_perc is required when using norm_method 1")
            if "MaxUptake" in sub.columns and not pd.isna(sub["MaxUptake"].iloc[0]) and sub["MaxUptake"].iloc[0] != 0:
                max_ref = (d2o_perc / 100.0) * float(sub["MaxUptake"].iloc[0])
            else:
                max_ref = float(sub["Uptake"].max())
            max_uptake_arr[i] = max_ref
            if not (np.isfinite(max_ref) and max_ref > 0):
                print(f"Warning: peptide {start}-{end}: normalization reference is {max_ref} "
                      f"(needs > 0); its uptake is treated as missing.")
                dexp_arr[i, :] = np.nan
                continue
        elif norm_method == "2":
            max_ref = float(sub["Uptake"].max())
            if max_ref == 0 or np.isnan(max_ref):
                max_ref = 1.0
            max_uptake_arr[i] = max_ref
        else:
            max_ref = None  # method 3: no normalization

        for j, t in enumerate(output_times):
            time_data = sub[sub["Exposure"] == t]
            if time_data.empty:
                dexp_arr[i, j] = np.nan
                continue

            uptake = float(time_data["Uptake"].iloc[0])
            if norm_method == "3":
                dexp_arr[i, j] = uptake
            else:
                dexp_arr[i, j] = min(max(uptake / max_ref, 0.0), 1.0)

    assignments_arr = np.array(
        [[i + 1, start, end] for i, (start, end) in enumerate(peptides)],
        dtype=int,
    )

    return dexp_arr, converted_times, assignments_arr, max_uptake_arr


def detect_dynamix_format(csv_path: Union[str, Path]) -> str:
    """Return 'cluster' (Center/z columns) or 'state' (Uptake column) for a DynamX CSV."""
    import pandas as pd
    cols = set(pd.read_csv(csv_path, nrows=0).columns)
    if {"Center", "z"} <= cols:
        return "cluster"
    if "Uptake" in cols:
        return "state"
    raise ValueError(
        f"{csv_path} is not a DynamX CSV: expected Center/z (cluster export) "
        f"or Uptake (state export) columns."
    )


def load_dynamix(
    csv_path: Union[str, Path],
    state: str,
    norm_method: str,
    d2o_perc: float = None,
    input_time_unit: str = "min",
    output_time_unit: str = "hr",
    fmt: str = "auto",
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, str]:
    """
    Read a DynamX cluster or state export, choosing the parser from *fmt*
    ('cluster', 'state' or 'auto' = detect from the columns). Returns the
    four arrays of read_dynamix() plus the format actually used.
    """
    if fmt == "auto":
        fmt = detect_dynamix_format(csv_path)
    reader = read_dynamix if fmt == "cluster" else read_dynamix_state
    dexp, times, ass, maxu = reader(csv_path, state, norm_method, d2o_perc,
                                    input_time_unit, output_time_unit)
    return dexp, times, ass, maxu, fmt
