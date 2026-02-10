"""
File readers for HDX-MS input files.

Includes utilities to read assignment files, sequences, protection factors,
intrinsic exchange rates, time points, and configuration files.

Copyright (C) 2019–2020 Emanuele Paci, Simon P. Skinner, Michele Stofella
Upgraded by Mahmoud Shalash
Licensed under GPL-2.0
"""

import ast
import json
import os
import numpy as np
from pathlib import Path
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
        Amino acid sequence as a string.
    """
    with open(seq_file, 'r') as f:
        return f.read().strip()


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
        1D array of ln(P) values. Proline residues (represented as 0 or -1
        in the file) are normalized to -1.
    """
    values = []
    with open(pfact_file, 'r') as f:
        for line in f:
            parts = line.strip().split()
            if len(parts) >= 2:
                val = float(parts[1])
                # Normalize proline representation: both 0 and -1 mean "not optimized"
                if val == 0:
                    val = -1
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
        1D array of time points.
    """
    return np.loadtxt(time_points_file, dtype=float)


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
        for line in f:
            tokens = line.strip().split()
            if len(tokens) >= 2:
                time_data.append(float(tokens[0]))
                uptake_values = [float(val) for val in tokens[1:]]
                uptake_data.append(uptake_values)

    return np.array(uptake_data).T, np.array(time_data, dtype=float)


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
    output_prefix = gen.get("Output prefix", "output")
    n_rep = int(gen.get("Replicates", "1"))
    n_cores = int(gen.get("Cores", "1"))

    base_dir_str = gen.get("Base directory", "Current working directory")
    base_dir = os.getcwd() if base_dir_str == "Current working directory" else base_dir_str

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
    backend = opt.get("Backend", "scipy")
    use_torch = (backend == "pytorch")

    method = "trust-constr"
    tolerance = 1e-8
    torch_opts = {}

    if use_torch:
        torch_opts = {}
        for setting_key, dict_key in [
            ("Device", "device"),
            ("n_outer", "n_outer"),
            ("L", "L"),
            ("lr", "lr"),
            ("eta", "eta"),
            ("grad_clip_value", "grad_clip_value"),
            ("gamma schedule", "gamma_schedule"),
        ]:
            val = opt.get(setting_key)
            if val is not None and val != "default":
                # Try to convert numeric values
                try:
                    torch_opts[dict_key] = int(val)
                except ValueError:
                    try:
                        torch_opts[dict_key] = float(val)
                    except ValueError:
                        torch_opts[dict_key] = val
    else:
        method = opt.get("Method", "trust-constr")
        tolerance = float(opt.get("Tolerance", "1e-8"))

    # --- BOUNDS ---
    bounds = raw.get("BOUNDS", {})
    lower_bound = _float_or_none(bounds.get("Lower bound (ln P)", "None"))
    upper_bound = _float_or_none(bounds.get("Upper bound (ln P)", "None"))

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
        "use_torch": use_torch,
        "torch_opts": torch_opts,
        "method": method,
        "tolerance": tolerance,
        "lower_bound": lower_bound,
        "upper_bound": upper_bound,
        "exclude": exclude,
    }
    return config


def read_configuration(config_file: Union[str, Path]) -> Dict[str, Any]:
    """
    Reads a JSON config file and loads associated data files.

    Parameters
    ----------
    config_file : str or Path
        Path to a configuration JSON file.

    Returns
    -------
    Dict[str, Any]
        Dictionary containing loaded configuration and data arrays.
    """
    with open(config_file, 'r') as f:
        config_json = json.load(f)

    base_path = Path(config_json['base'])
    get_path = lambda key: base_path / config_json[key]

    config: Dict[str, Any] = {
        'base': str(base_path),
        'assignments': read_assignments(get_path('assignments_file')),
        'dexp': None,
        'times': None,
        'harmonic_factor': config_json['harmonic_term'],
        'kint': read_kint(get_path('kint_file')),
        'output': config_json['output_file'],
        'pfact': '',
        'predict': config_json['predict'],
        'random_search': config_json['do_random_search'],
        'random_search_steps': config_json['random_search_steps'],
        'time_points': config_json['time_points_file'],
        'tolerance': config_json['tolerance']
    }

    config['dexp'], config['times'] = read_dexp(get_path('dexp_file'))

    if config_json.get('pfact_file'):
        config['pfact'] = read_pfact(get_path('pfact_file'))

    return config
