"""
Write Utility Functions for exPfact Outputs

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Handles writing of exPfact output files: protection factors,
    per-peptide effective back-exchange times, back-exchange percentage
    diagnostics, predicted deuterium uptake, and pooled/combined
    replicate results for HDX-MS data analysis.

Inputs:
    Numpy arrays/values computed elsewhere in the exPfact suite (ln P,
    tau, kback, dpred, assignments, timepoints), plus an output
    filename prefix.

Outputs:
    .pfact, .tau, .bx_pct.csv, .Dpred (absolute uptake in daltons),
    and combined-replicate files,
    depending on which write_* function is called.
"""

import numpy as np
from datetime import datetime
from typing import List, Optional


def write_pfact(fout_name: str, params: np.ndarray) -> None:
    """
    Write protection factor array to a .pfact file.

    Parameters
    ----------
    fout_name : str
        Output filename prefix (no extension).
    params : np.ndarray
        Array of ln(P) values.
    """
    # Ensure fout_name is a string and handle potential double extension
    base_name = str(fout_name)
    if base_name.endswith('.pfact'):
        base_name = base_name[:-6]
    
    with open(base_name + '.pfact', 'w') as f:
        for i, value in enumerate(params):
            f.write(f"{i + 1} {value}\n")


def write_tau(fout_name: str, tau: np.ndarray) -> None:
    """
    Write per-peptide effective back-exchange times to a .tau file.

    File format: ``<peptide_index_1based> <tau_hours>`` per line.
    """
    base_name = str(fout_name)
    if base_name.endswith(".tau"):
        base_name = base_name[:-4]
    with open(base_name + ".tau", "w") as f:
        for i, value in enumerate(tau):
            f.write(f"{i + 1} {value:.8e}\n")


def write_bx_pct(
    fout_name: str,
    tau: np.ndarray,
    kback: np.ndarray,
    assignments: np.ndarray,
    n_term_exclude: int = 1,
) -> None:
    """
    Write per-peptide back-exchange diagnostic as a CSV file (.bx_pct.csv).

    For each peptide j:
        BX%_j = 100 * (1 - sum_i exp(-kback[j,i] * tau_j) / N_j)
    where N_j is the number of exchangeable amides (i.e., kback[j,i] >= 0
    within the peptide window, after skipping the first amide).

    Columns: ``peptide,start,end,tau_hr,N_amides,D_max_Da,BX_pct``
    """
    base_name = str(fout_name)
    if base_name.endswith(".bx_pct.csv"):
        base_name = base_name[:-11]
    elif base_name.endswith(".bx_pct"):
        base_name = base_name[:-7]
    n_pep = len(assignments)
    with open(base_name + ".bx_pct.csv", "w") as f:
        f.write("peptide,start,end,tau_hr,N_amides,D_max_Da,BX_pct\n")
        for j in range(n_pep):
            start = int(assignments[j, 1])
            end = int(assignments[j, 2])
            d_max = 0.0
            n_amides = 0
            for k in range(start + n_term_exclude - 1, end):
                kb = kback[j, k]
                if kb < 0:
                    continue
                n_amides += 1
                d_max += float(np.exp(-kb * tau[j]))
            bx_pct = 100.0 * (1.0 - d_max / n_amides) if n_amides > 0 else 0.0
            f.write(
                f"{j + 1},{start},{end},{tau[j]:.6e},{n_amides},"
                f"{d_max:.6e},{bx_pct:.3f}\n"
            )


def write_dpred(
    output_file: str,
    dpred: np.ndarray,
    times: List[float],
    eps: float = 0.0,
    suffix: str = ".Dpred",
    upper=None,
) -> None:
    """
    Write predicted deuterium uptake to file.

    Parameters
    ----------
    output_file : str
        Output filename prefix.
    dpred : np.ndarray
        Predicted uptake matrix (peptides × timepoints).
    times : List[float]
        List of timepoints.
    eps : float, optional
        Gaussian noise std for simulation. Default is 0.
    suffix : str, optional
        File suffix. Default is '.Dpred'.
    upper : float or np.ndarray, optional
        Physical ceiling applied after noise is added: 1.0 for fractional
        output, or the per-peptide exchangeable-amide count (one value per
        row of *dpred*) for absolute output in Da. None leaves the values
        unbounded above. Noisy values are always clipped at 0 from below.
    """
    output_array = np.insert(dpred, 0, times, axis=0)
    if eps > 0:
        noise = np.random.normal(scale=eps, size=output_array[1:].shape)
        output_array[1:] += noise
        ceiling = None
        if upper is not None:
            ceiling = np.asarray(upper, dtype=float)
            if ceiling.ndim == 1:
                ceiling = ceiling[:, np.newaxis]
        np.clip(output_array[1:], 0, ceiling, out=output_array[1:])
    np.savetxt(output_file + suffix, output_array.T, fmt='%.7g')


def write_diff(outfile: str, dpred: np.ndarray, dexp: np.ndarray,
               weights: Optional[np.ndarray] = None) -> None:
    """
    Write per-peptide mean squared difference between prediction and experiment.

    NaN values in *dexp* (missing measurements) are skipped so that
    only observed time points contribute to each peptide's error. When
    *weights* are given, each squared residual is weighted exactly as in
    the optimizer's cost (calculate_rms), so rankings built from .diff
    files agree with the fit.

    Parameters
    ----------
    outfile : str
        Output file prefix.
    dpred : np.ndarray
        Predicted uptake array (peptides × timepoints).
    dexp : np.ndarray
        Experimental uptake array (peptides × timepoints).  May contain
        NaN for unmeasured peptide/time-point combinations.
    weights : np.ndarray, optional
        Weight matrix with the same shape as *dexp*.
    """
    sq = (np.asarray(dpred, dtype=float) - np.asarray(dexp, dtype=float)) ** 2
    if weights is not None:
        sq = sq * np.asarray(weights, dtype=float)
    with open(outfile + '.diff', 'w') as f:
        for i, row in enumerate(sq):
            cost = np.nanmean(row) if np.isfinite(row).any() else np.nan
            f.write(f"{i + 1} {cost:.8e}\n")


def write_combined_replicates(files: List[str], out: str) -> None:
    """
    Combine multiple .Dpred replicate files by averaging.

    Parameters
    ----------
    files : List[str]
        List of .Dpred filenames.
    out : str
        Output filename prefix.
    """
    dpred_arrays = [np.loadtxt(f) for f in files]
    comb = np.mean(dpred_arrays, axis=0)

    # Calculate pooled standard deviation across replicates
    all_weights = np.array([arr[:, 1:] for arr in dpred_arrays])  # shape: (replicates, peptides, timepoints)
    pooled_std = np.sqrt(np.mean(np.var(all_weights, axis=0)))
    print(f"Pooled std: {pooled_std:.5f}")

    np.savetxt(out + '.Dpred', comb, fmt='%.7g')


def write_fitting_settings(
    output_path: str,
    dexp_file: Optional[str],
    assignments_file: Optional[str],
    sequence_file: Optional[str],
    pfact_file: Optional[str],
    weights_file: Optional[str],
    temperature: Optional[float],
    pH: Optional[float],
    harmonic_factor: float,
    n_term_exclude: int,
    output_prefix: str,
    n_rep: int,
    n_cores: int,
    base_dir: Optional[str],
    random_search_steps: int,
    perturb_std: Optional[float],
    perturb_dist: str,
    method: str,
    tolerance: float,
    lower_bound: Optional[float],
    upper_bound: Optional[float],
    default_lower_bound: float,
    default_upper_bound: float,
    excluded_peptides: Optional[List[int]] = None,
    interpolate: bool = False,
    kinetic_fill: bool = False,
    dynamix_file: Optional[str] = None,
    dynamix_state: Optional[str] = None,
    dynamix_norm_method: Optional[str] = None,
    dynamix_d2o_perc: Optional[float] = None,
    dynamix_input_time_unit: Optional[str] = None,
    bx_correct: bool = False,
    bx_mode: Optional[str] = None,
    quench_pH: Optional[float] = None,
    quench_temp: Optional[float] = None,
    maxd_file: Optional[str] = None,
    maxd_source: Optional[str] = None,
    tau_lower: Optional[float] = None,
    tau_upper: Optional[float] = None,
    bx_joint_drop_last: bool = False,
    kint_reference: str = "3Ala",
    dexp_scale: str = "Da",
    dynamix_format: Optional[str] = None,
    base_seed: Optional[int] = None,
) -> None:
    """
    Write all fitting settings to a plain text file.

    Parameters
    ----------
    output_path : str
        Full path to the output settings file.
    dexp_file : Optional[str]
        Path to experimental uptake file.
    assignments_file : Optional[str]
        Path to assignments file.
    sequence_file : Optional[str]
        Path to sequence file.
    pfact_file : Optional[str]
        Path to initial protection factors file.
    weights_file : Optional[str]
        Path to weights file.
    temperature : Optional[float]
        Temperature in Kelvin.
    pH : Optional[float]
        pH value.
    harmonic_factor : float
        Harmonic penalty factor.
    n_term_exclude : int
        Number of N-terminal residues to exclude.
    output_prefix : str
        Output file prefix.
    n_rep : int
        Number of replicates.
    n_cores : int
        Number of cores for parallel processing.
    base_dir : Optional[str]
        Base directory for files.
    random_search_steps : int
        Number of random search steps (0 if not used).
    perturb_std : Optional[float]
        Standard deviation for perturbation.
    perturb_dist : str
        Distribution for perturbation ('normal' or 'uniform').
    method : str
        SciPy optimizer method.
    tolerance : float
        Optimizer tolerance.
    lower_bound : Optional[float]
        User-specified lower bound for ln(P).
    upper_bound : Optional[float]
        User-specified upper bound for ln(P).
    default_lower_bound : float
        Default lower bound value.
    default_upper_bound : float
        Default upper bound value.
    excluded_peptides : Optional[List[int]]
        List of excluded peptide indices (1-based).
    interpolate : bool
        Whether PCHIP interpolation was applied to fill NaN values.
    kinetic_fill : bool
        Whether 1-phase kinetic filling was applied to fill NaN values.
    kint_reference : str
        Intrinsic-rate reference model ('3Ala' or 'PDLA').
    dexp_scale : str
        Scale of a --dexp input ('Da' or 'fraction'); ignored for DynamX input.
    dynamix_format : Optional[str]
        DynamX export format actually parsed ('cluster' or 'state').
    base_seed : Optional[int]
        Base random seed the replicate seeds were derived from.
    """
    timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    separator = "=" * 80

    # Determine effective bounds
    eff_lower = lower_bound if lower_bound is not None else default_lower_bound
    eff_upper = upper_bound if upper_bound is not None else default_upper_bound

    # Determine initialization strategy
    if pfact_file:
        if perturb_std is not None:
            init_strategy = "Initial pfact file with perturbation"
        else:
            init_strategy = "Initial pfact file"
    elif random_search_steps > 0:
        init_strategy = "Random search"
    else:
        init_strategy = "Default initialization"

    with open(output_path, 'w') as f:
        f.write(f"{separator}\n")
        f.write("ExPfact Fitting Settings\n")
        f.write(f"Generated: {timestamp}\n")
        f.write(f"{separator}\n\n")

        # Input Files Section
        f.write("[INPUT FILES]\n")
        f.write(f"Experimental uptake: {dexp_file or 'Not specified'}\n")
        f.write(f"Assignments: {assignments_file or 'Not specified'}\n")
        f.write(f"Sequence: {sequence_file or 'Not specified'}\n")
        f.write(f"Initial pfact: {pfact_file or 'None'}\n")
        f.write(f"Weights: {weights_file or 'None'}\n")
        if not dynamix_file:
            f.write(f"Input uptake scale: {dexp_scale}\n")
            f.write("Uptake scale fitted: absolute (Da)"
                    + (" - rescaled from the normalized fraction by N_j\n"
                       if dexp_scale == "fraction" else "\n"))
        f.write("\n")

        # DynamX Input Section (only written when DynamX mode was used)
        if dynamix_file:
            norm_labels = {"1": "Theoretical MaxUptake x D2O%", "2": "Fully Deuterated Reference", "3": "No Normalization (raw Da)"}
            f.write("[DYNAMIX INPUT]\n")
            f.write(f"DynamX CSV: {dynamix_file}\n")
            f.write(f"State: {dynamix_state or 'Not specified'}\n")
            if dynamix_format:
                f.write(f"Export format: {dynamix_format}\n")
            f.write(f"Normalization method: {dynamix_norm_method} ({norm_labels.get(dynamix_norm_method, 'unknown')})\n")
            # ExPfact 2 fits absolute uptake throughout; methods 1 and 2 are
            # rescaled by the exchangeable-amide count before the fit.
            f.write("Uptake scale fitted: absolute (Da)"
                    + (" - rescaled from the normalized fraction by N_j\n"
                       if dynamix_norm_method in ("1", "2") else "\n"))
            if dynamix_norm_method == "1":
                f.write(f"D2O%: {dynamix_d2o_perc}\n")
            f.write(f"Input time unit: {dynamix_input_time_unit or 'min'}\n")
            f.write("\n")

        # General Settings Section
        f.write("[GENERAL SETTINGS]\n")
        f.write(f"Temperature: {temperature} K\n" if temperature else "Temperature: Not specified\n")
        f.write(f"pH: {pH}\n" if pH else "pH: Not specified\n")
        f.write(f"Harmonic penalty: {harmonic_factor}\n")
        f.write(f"N-terminal exclude: {n_term_exclude}\n")
        f.write(f"kint reference: {kint_reference}\n")
        f.write(f"Output prefix: {output_prefix}\n")
        f.write(f"Replicates: {n_rep}\n")
        f.write(f"Cores: {n_cores}\n")
        f.write(f"Base directory: {base_dir or 'Current working directory'}\n")
        f.write(f"PCHIP interpolation: {'Yes' if interpolate else 'No'}\n")
        f.write(f"Kinetic fill (1-phase): {'Yes' if kinetic_fill else 'No'}\n")
        if base_seed is not None:
            f.write(f"Base seed: {base_seed}\n")
        if excluded_peptides:
            f.write(f"Excluded peptides: {excluded_peptides}\n")
            f.write(f"Number excluded: {len(excluded_peptides)}\n")
        f.write("\n")

        # Initialization Section
        f.write("[INITIALIZATION]\n")
        f.write(f"Strategy: {init_strategy}\n")
        if random_search_steps > 0:
            f.write(f"Random search steps: {random_search_steps}\n")
        if pfact_file:
            f.write(f"Initial pfact file: {pfact_file}\n")
            if perturb_std is not None:
                f.write(f"Perturbation std: {perturb_std}\n")
                f.write(f"Perturbation distribution: {perturb_dist}\n")
        f.write("\n")

        # Optimizer Section
        f.write("[OPTIMIZER]\n")
        f.write(f"Method: {method}\n")
        f.write(f"Tolerance: {tolerance}\n")
        f.write("\n")

        # Bounds Section
        f.write("[BOUNDS]\n")
        f.write(f"Lower bound (ln P): {eff_lower}\n")
        f.write(f"Upper bound (ln P): {eff_upper}\n")
        f.write("\n")

        # Back-exchange correction section
        f.write("[BACK-EXCHANGE CORRECTION]\n")
        f.write(f"Enabled: {'Yes' if bx_correct else 'No'}\n")
        if bx_correct:
            f.write(f"Strategy: {bx_mode or 'auto'}\n")
            f.write(f"Quench pH: {quench_pH}\n")
            f.write(f"Quench temperature: {quench_temp} K\n")
            f.write(f"MaxD file: {maxd_file or 'None'}\n")
            if maxd_source:
                _src_label = {
                    "file": "MaxD file provided by user",
                    "last_timepoint": "Last labeled timepoint of dexp",
                }.get(maxd_source, maxd_source)
                f.write(f"MaxD source: {_src_label}\n")
            f.write(f"Tau lower bound: {tau_lower if tau_lower is not None else 'None'} hr\n")
            f.write(f"Tau upper bound: {tau_upper if tau_upper is not None else 'None'} hr\n")
            if bx_mode == "joint":
                f.write(f"Joint drop last timepoint: {'Yes' if bx_joint_drop_last else 'No'}\n")
        f.write("\n")

        f.write(f"{separator}\n")
