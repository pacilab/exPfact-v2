import os, sys, time, argparse, json, random
from multiprocessing import Pool
import numpy as np
import torch

from calc_dpred import calculate_dpred
from calculate import cost_function, do_random_search, fit_pfact, PFACT_LOWER_BOUND, PFACT_UPPER_BOUND
from kint import calculate_kint_for_sequence
from read import (
    read_assignments,
    read_configuration,
    read_dexp,
    read_fitting_settings,
    read_pfact,
    read_seq,
    filter_peptides,
    interpolate_dexp,
    fill_dexp_kinetic_1phase,
)
from write import write_diff, write_dpred, write_pfact, write_fitting_settings
from logger import log

def init_worker():
    """
    Initialize worker process with proper CPU affinity.
    This fixes the 'Core 0 jail' issue where all processes get pinned to CPU 0.
    """
    try:
        os.sched_setaffinity(0, list(range(os.cpu_count())))
    except AttributeError:
        pass

def build_assignment_matrix(assignments_list, num_residues, n_term_exclude=1):
    num_peptides = len(assignments_list)
    pep_map = np.zeros((num_peptides, num_residues), dtype=np.float32)
    for i, row in enumerate(assignments_list):
        start_res_idx = int(row[1]) + n_term_exclude - 1
        end_res_idx = int(row[2])
        if start_res_idx >= 0 and end_res_idx <= num_residues:
            pep_map[i, start_res_idx:end_res_idx] = 1.0
    return pep_map

def run(base_dir, dexp, assignments, pfact, random_steps, time_points,
        harmonic_term, output_file, tolerance, weights, pH, temperature,
        seq, res1, resn, use_torch, torch_opts, method='trust-constr', n_term_exclude=1,
        perturb_std=None, perturb_dist='normal', lower_bound=None, upper_bound=None,
        rep_num=1, seed=None):
    # Set random seeds at the start for reproducibility
    if seed is not None:
        np.random.seed(seed)
        if use_torch:
            torch.manual_seed(seed)
        log.info(f"Random seed set to {seed}")

    # Use provided bounds or fall back to defaults
    pfact_lower = lower_bound if lower_bound is not None else PFACT_LOWER_BOUND
    pfact_upper = upper_bound if upper_bound is not None else PFACT_UPPER_BOUND
    log.info(f"Using bounds: lower={pfact_lower}, upper={pfact_upper}")

    log.info(f"Running ExPfact, output name: {output_file}")
    if use_torch:
        log.info(f"Using PyTorch backend on device: {torch_opts.get('device', 'cpu')}")

    pfactor_filter = {x for ass in assignments for x in range(int(ass[1] + 1), int(ass[2]) + 1)}
    for ass in assignments:
        if ass[1] < min(pfactor_filter, default=1):
            pfactor_filter.add(ass[1])
    kint, prolines = calculate_kint_for_sequence(res1, resn, seq, temperature, pH)
    num_residues = len(kint)
    if not pfact:
        if random_steps:
            rand_output = do_random_search(kint, random_steps, pfactor_filter, dexp, time_points, assignments, harmonic_term, prolines, weights, n_term_exclude, seed=seed, lower_bound=pfact_lower, upper_bound=pfact_upper)
            init_array = rand_output[min(rand_output.keys())]
        else:
            init_array = [1 if i not in prolines or i == 0 or i + 1 in pfactor_filter else -1 for i in range(num_residues)]
    else:
        init_array = read_pfact(pfact)
        if perturb_std is not None:
            log.info(f"Perturbing initial pfact values with std={perturb_std}, dist={perturb_dist}")
            for i in range(len(init_array)):
                if init_array[i] >= 0:  # Only perturb non-proline residues
                    if perturb_dist == 'normal':
                        perturbation = np.random.normal(0, perturb_std)
                    else:  # uniform
                        perturbation = np.random.uniform(-perturb_std, perturb_std)
                    init_array[i] = np.clip(init_array[i] + perturbation, pfact_lower, pfact_upper)
    bounds = [(pfact_lower, pfact_upper) if x >= 0 else (-1, -1) for x in init_array]
    if use_torch:
        assignment_arg = build_assignment_matrix(assignments, num_residues, n_term_exclude)
    else:
        assignment_arg = assignments
    pfit = fit_pfact(init_array, dexp, time_points, assignment_arg, harmonic_term, kint, bounds, tolerance, weights, use_torch=use_torch, torch_opts=torch_opts, method=method, n_term_exclude=n_term_exclude)
    write_pfact(output_file, pfit.x)
    dpred_numpy = calculate_dpred(pfit.x, time_points, kint, assignments, n_term_exclude)
    write_dpred(output_file, dpred_numpy, time_points)
    write_diff(output_file, dpred_numpy, dexp)
    score_harm = cost_function(pfit.x, dexp, time_points, assignments, harmonic_term, kint, weights, n_term_exclude)
    score_no_harm = cost_function(pfit.x, dexp, time_points, assignments, 0.0, kint, weights, n_term_exclude)
    print(f"Final cost function (with harm): {score_harm}")
    print(f"Final cost function (no harm): {score_no_harm}")
    return (rep_num, score_harm, score_no_harm)


def main(argv):
    log.info("Running exPfact.py")
    parser = argparse.ArgumentParser()
    parser.add_argument("--base")
    parser.add_argument("--dexp")
    parser.add_argument("--ass")
    parser.add_argument("--pfact")
    parser.add_argument("--weights")
    parser.add_argument("--out")
    parser.add_argument("--times")
    parser.add_argument("--tol")
    parser.add_argument("--harm")
    parser.add_argument("--rand")
    parser.add_argument("--temp")
    parser.add_argument("--pH")
    parser.add_argument("--seq")
    parser.add_argument("--rep")
    parser.add_argument("--ncores")
    parser.add_argument("--method", type=str, default="trust-constr", help="Scipy optimizer method (trust-constr, L-BFGS-B, Powell, etc.)")
    parser.add_argument("--torch", action="store_true", help="Use PyTorch Entropy-SGD optimiser")
    parser.add_argument("--torch_opts", type=str, help="JSON string of Entropy-SGD hyper-params")
    parser.add_argument("--force-cpu", action="store_true", help="Force CPU usage even if a GPU is available")
    parser.add_argument("--n-term-exclude", type=int, default=1, help="Number of N-terminal residues to exclude from each peptide (default=1)")
    parser.add_argument("--perturb-std", type=float, default=None, help="Standard deviation for perturbing initial pfact values (requires --pfact)")
    parser.add_argument("--perturb-dist", type=str, choices=["normal", "uniform"], default="normal", help="Distribution for perturbation: 'normal' (Gaussian) or 'uniform' (default=normal)")
    parser.add_argument("--lower-bound", type=float, default=None, help="Lower bound for protection factors (default: 1e-5)")
    parser.add_argument("--upper-bound", type=float, default=None, help="Upper bound for protection factors (default: 16.0)")
    parser.add_argument("--exclude", type=str, default=None, help="Comma-separated list of 1-based peptide indices to exclude (e.g., '1,5,12')")
    parser.add_argument("--interpolate", action="store_true", help="Fill missing (NaN) dexp values using PCHIP interpolation before fitting")
    parser.add_argument("--kinetic-fill", action="store_true", help="Fill missing (NaN) dexp values using a 1-phase HDX kinetic fit before fitting")
    parser.add_argument("--dynamix", type=str, default=None, help="Path to DynamX cluster CSV file (replaces --dexp + --ass)")
    parser.add_argument("--state", type=str, default=None, help="State name to use from DynamX file (required with --dynamix)")
    parser.add_argument("--norm_method", choices=["1", "2", "3"], default=None, help="Normalization method for DynamX: 1=theoretical MaxUptake×D2O%%, 2=fully deuterated reference, 3=no normalization (raw Da)")
    parser.add_argument("--d2o_perc", type=float, default=None, help="D2O%% of labeling buffer (required for --norm_method 1)")
    parser.add_argument("--input_time_unit", choices=["sec", "min", "hr"], default="min", help="Time unit in DynamX CSV (default: min)")
    parser.add_argument("--anneal-config", type=str, default=None, help="Path to annealing stages JSON. Runs multi-stage regularization annealing pipeline instead of a single fit.")

    if len(argv) > 0 and argv[0].endswith(".json"):
        with open(argv[0], 'r') as f:
            config = json.load(f)
        opts = None
    elif len(argv) > 0 and argv[0].endswith("_settings.txt"):
        config = read_fitting_settings(argv[0])
        opts = None
        # Load data files from the parsed paths (same pattern as CLI mode)
        if config.get("dexp_file"):
            dexp_data, times_data = read_dexp(config["dexp_file"])
            config["dexp"] = dexp_data
            config["times"] = times_data
        if config.get("weights_file"):
            config["weights"] = read_dexp(config["weights_file"])[0]
        else:
            config["weights"] = None
        if config.get("sequence_file"):
            config["sequence"] = read_seq(config["sequence_file"])
            config["res1"] = 1
            config["resn"] = len(config["sequence"])
    else:
        opts = parser.parse_args(argv)

        if opts.anneal_config:
            from regularizationAnnealing import run_pipeline as _anneal_pipeline
            with open(opts.anneal_config) as _f:
                _anneal_cfg = json.load(_f)
            _full_cfg = {
                "base_dir":      _anneal_cfg["base_dir"],
                "stages":        _anneal_cfg["stages"],
                "out_prefix":    opts.out or "run_",
                "seq":           opts.seq,
                "temp":          float(opts.temp) if opts.temp else None,
                "pH":            float(opts.pH) if opts.pH else None,
                "method":        opts.method or "L-BFGS-B",
                "ncores":        int(opts.ncores) if opts.ncores else 1,
                "n_term_exclude": int(opts.n_term_exclude),
                "tol":           float(opts.tol) if opts.tol else 1e-8,
                "lower_bound":   opts.lower_bound,
                "upper_bound":   opts.upper_bound,
            }
            if opts.exclude:
                _full_cfg["exclude"] = opts.exclude
            if opts.dynamix:
                _full_cfg["dynamix"]         = opts.dynamix
                _full_cfg["norm_method"]     = opts.norm_method
                _full_cfg["state"]           = opts.state
                _full_cfg["d2o_perc"]        = opts.d2o_perc
                _full_cfg["input_time_unit"] = opts.input_time_unit or "min"
            else:
                if opts.dexp:
                    _full_cfg["dexp"] = opts.dexp
                if opts.ass:
                    _full_cfg["ass"]  = opts.ass
            _anneal_pipeline(_full_cfg)
            return

        config = { "base": opts.base or os.getcwd(), "assignments": opts.ass, "temperature": float(opts.temp) if opts.temp else None, "pH": float(opts.pH) if opts.pH else None, "pfact": opts.pfact, "output": opts.out, "random_search_steps": int(opts.rand) if opts.rand else 0, "tolerance": float(opts.tol) if opts.tol else 1e-8, "harmonic_factor": float(opts.harm) if opts.harm else 0.0, "n_rep": int(opts.rep) if opts.rep else 1, "n_cores": int(opts.ncores) if opts.ncores else 1, "method": opts.method if opts.method else "trust-constr", "n_term_exclude": int(opts.n_term_exclude) if hasattr(opts, 'n_term_exclude') else 1, "perturb_std": opts.perturb_std, "perturb_dist": opts.perturb_dist, "lower_bound": opts.lower_bound, "upper_bound": opts.upper_bound, "exclude": opts.exclude, "interpolate": opts.interpolate, "kinetic_fill": opts.kinetic_fill, }
        # Store file paths for settings export
        config["dexp_file"] = opts.dexp
        config["weights_file"] = opts.weights
        config["sequence_file"] = opts.seq
        if opts.dynamix:
            # --- DynamX mode: parse CSV in-memory, no intermediate files ---
            if not opts.norm_method:
                raise ValueError("--norm_method is required when using --dynamix")
            if opts.norm_method == "1" and opts.d2o_perc is None:
                raise ValueError("--d2o_perc is required when using --norm_method 1")
            from read import read_dynamix, get_dynamix_states
            state = opts.state
            if not state:
                available = get_dynamix_states(opts.dynamix)
                if len(available) == 1:
                    state = available[0]
                    log.info(f"DynamX: auto-selected single state '{state}'")
                else:
                    raise ValueError(
                        f"--state is required when the DynamX file contains multiple states: {available}"
                    )
            dexp_data, times_data, assignments_arr = read_dynamix(
                opts.dynamix, state, opts.norm_method,
                opts.d2o_perc, opts.input_time_unit or "min", "hr",
            )
            config["dexp"] = dexp_data
            config["times"] = times_data
            config["assignments"] = assignments_arr  # store array directly
            config["dexp_file"] = None
            config["assignments_file"] = None
            config["dynamix_file"] = opts.dynamix
            config["dynamix_state"] = state
            config["norm_method"] = opts.norm_method
            config["d2o_perc"] = opts.d2o_perc
            config["input_time_unit"] = opts.input_time_unit or "min"
            log.info(f"DynamX mode: loaded state '{opts.state}' from '{opts.dynamix}' "
                     f"({dexp_data.shape[0]} peptides, {dexp_data.shape[1]} timepoints)")
        elif opts.dexp:
            dexp_data, times_data = read_dexp(opts.dexp)
            config["dexp"] = dexp_data
            config["times"] = times_data
        if opts.weights:
            config["weights"] = read_dexp(opts.weights)[0]
        else:
            config["weights"] = None
        if opts.seq:
            config["sequence"] = read_seq(opts.seq)
            config["res1"] = 1
            config["resn"] = len(config["sequence"])

    if opts:
        config["use_torch"] = bool(opts.torch)
        config["torch_opts"] = json.loads(opts.torch_opts) if opts.torch_opts else {}
        config["force_cpu"] = bool(opts.force_cpu)
    else:
        config.setdefault("use_torch", False)
        config.setdefault("torch_opts", {})
        config.setdefault("force_cpu", False)
        config.setdefault("n_term_exclude", 1)
        config.setdefault("perturb_std", None)
        config.setdefault("perturb_dist", "normal")
        config.setdefault("lower_bound", None)
        config.setdefault("upper_bound", None)
        config.setdefault("exclude", None)
        config.setdefault("interpolate", False)
        config.setdefault("kinetic_fill", False)


    if config["use_torch"]:
        if not config["force_cpu"] and torch.cuda.is_available():
            device = "cuda"
            log.info("CUDA is available. The PyTorch backend will run on the GPU.")
        else:
            device = "cpu"
            log.info("The PyTorch backend will run on the CPU.")
        

        config["torch_opts"].setdefault("device", device)

    if config.get("interpolate", False) and config.get("kinetic_fill", False):
        raise ValueError("Please choose only one missing-data fill method: --interpolate OR --kinetic-fill")

    # Apply kinetic fit fill (1-phase) to fill NaN values if requested
    if config.get("kinetic_fill", False) and config.get("dexp") is not None:
        log.info("Applying 1-phase kinetic fit to fill missing dexp values")

        # Compute kint from sequence/pH/temperature so the filler can apply
        # physical constraints (A <= 1, k <= kint_peptide_avg).
        _kint_arr = None
        _assignments_arr = None
        _has_physics = (
            config.get("sequence")
            and config.get("pH") is not None
            and config.get("temperature") is not None
            and config.get("res1") is not None
            and config.get("resn") is not None
            and config.get("assignments")
        )
        if _has_physics:
            _assignments_arr = config["assignments"] if isinstance(config.get("assignments"), np.ndarray) else read_assignments(config["assignments"])
            _kint_arr, _ = calculate_kint_for_sequence(
                config["res1"], config["resn"],
                config["sequence"],
                config["temperature"], config["pH"],
            )
            log.info("Kinetic fill: using kint constraints (A <= 1, k <= kint_peptide_avg)")
        else:
            log.warning("Kinetic fill: sequence/pH/temperature not available — fitting k freely (no physical constraint)")

        config["dexp"], config["kinfit_mask"] = fill_dexp_kinetic_1phase(
            config["dexp"], config["times"],
            kint=_kint_arr,
            assignments=_assignments_arr,
        )
        kinfit_file = f"{config['output']}_kinfit.dexp"
        kinfit_output = np.vstack([config["times"], config["dexp"]])
        np.savetxt(kinfit_file, kinfit_output.T, fmt='%.6f')
        log.info(f"Kinetic-fit dexp saved to {kinfit_file}")

    # Apply PCHIP interpolation to fill NaN values if requested
    if config.get("interpolate", False) and config.get("dexp") is not None:
        log.info("Applying PCHIP interpolation to fill missing dexp values")
        config["dexp"], config["interp_mask"] = interpolate_dexp(
            config["dexp"], config["times"]
        )
        # Save the interpolated dexp so the user can inspect or reuse it
        interp_dexp_file = f"{config['output']}_interpolated.dexp"
        interp_output = np.vstack([config["times"], config["dexp"]])
        np.savetxt(interp_dexp_file, interp_output.T, fmt='%.6f')
        log.info(f"Interpolated dexp saved to {interp_dexp_file}")

    assignments = config["assignments"] if isinstance(config.get("assignments"), np.ndarray) else read_assignments(config["assignments"])

    # Apply peptide exclusion filter if specified
    excluded_peptides = []
    if config.get("exclude"):
        try:
            exclude_indices = [int(x.strip()) for x in config["exclude"].split(",")]
        except ValueError as e:
            log.error(f"Invalid --exclude format: {config['exclude']}")
            raise ValueError(f"Invalid --exclude format: {e}")

        original_count = len(assignments)
        config["dexp"], assignments, config["weights"], excluded_peptides = filter_peptides(
            config["dexp"], assignments, exclude_indices, config.get("weights")
        )

        if excluded_peptides:
            log.info(f"Excluded {len(excluded_peptides)} peptides: {excluded_peptides}")
            log.info(f"Peptides remaining: {len(assignments)} (was {original_count})")

            # Save filtered dexp and assignments to disk
            numbers_str = "_".join(str(x) for x in sorted(excluded_peptides))
            filtered_dexp_file = f"{config['output']}_filteredPeptide_{numbers_str}.dexp"
            filtered_output = np.vstack([config["times"], config["dexp"]])
            np.savetxt(filtered_dexp_file, filtered_output.T, fmt='%.5f')
            log.info(f"Filtered dexp saved to {filtered_dexp_file}")

            # Save filtered assignments with sequential renumbering
            filtered_ass_file = f"{config['output']}_filteredPeptide_{numbers_str}.ass"
            with open(filtered_ass_file, 'w') as f:
                for i, row in enumerate(assignments):
                    f.write(f"{i + 1} {row[1]} {row[2]}\n")
            log.info(f"Filtered assignments saved to {filtered_ass_file}")

        not_found = set(exclude_indices) - set(excluded_peptides)
        if not_found:
            log.warning(f"Exclude indices not found in assignments: {sorted(not_found)}")

        if len(assignments) == 0:
            raise ValueError("All peptides were excluded - no data remaining")

    # Write fitting settings to file before starting the fit
    settings_file = f"{config['output']}_settings.txt"
    write_fitting_settings(
        output_path=settings_file,
        dexp_file=config.get("dexp_file"),
        assignments_file=None if isinstance(config.get("assignments"), np.ndarray) else config.get("assignments"),
        sequence_file=config.get("sequence_file"),
        pfact_file=config.get("pfact"),
        weights_file=config.get("weights_file"),
        temperature=config.get("temperature"),
        pH=config.get("pH"),
        harmonic_factor=config.get("harmonic_factor", 0.0),
        n_term_exclude=config.get("n_term_exclude", 1),
        output_prefix=config.get("output"),
        n_rep=config.get("n_rep", 1),
        n_cores=config.get("n_cores", 1),
        base_dir=config.get("base"),
        random_search_steps=config.get("random_search_steps", 0),
        perturb_std=config.get("perturb_std"),
        perturb_dist=config.get("perturb_dist", "normal"),
        use_torch=config.get("use_torch", False),
        method=config.get("method", "trust-constr"),
        tolerance=config.get("tolerance", 1e-8),
        torch_opts=config.get("torch_opts"),
        lower_bound=config.get("lower_bound"),
        upper_bound=config.get("upper_bound"),
        default_lower_bound=PFACT_LOWER_BOUND,
        default_upper_bound=PFACT_UPPER_BOUND,
        excluded_peptides=excluded_peptides,
        interpolate=config.get("interpolate", False),
        kinetic_fill=config.get("kinetic_fill", False),
        dynamix_file=config.get("dynamix_file"),
        dynamix_state=config.get("dynamix_state"),
        dynamix_norm_method=config.get("norm_method"),
        dynamix_d2o_perc=config.get("d2o_perc"),
        dynamix_input_time_unit=config.get("input_time_unit"),
    )
    log.info(f"Fitting settings written to {settings_file}")

    args = []
    for i in range(1, config["n_rep"] + 1):
        out_name = f"{config['output']}{i}" if config["n_rep"] > 1 else config["output"]
        args.append((
            config.get("base"), config.get("dexp"), assignments, config.get("pfact"),
            config.get("random_search_steps"), config.get("times"), config.get("harmonic_factor"),
            out_name, config.get("tolerance"), config.get("weights"), config.get("pH"),
            config.get("temperature"), config.get("sequence"), config.get("res1"),
            config.get("resn"), config.get("use_torch"), config.get("torch_opts"),
            config.get("method", "trust-constr"), config.get("n_term_exclude", 1),
            config.get("perturb_std"), config.get("perturb_dist", "normal"),
            config.get("lower_bound"), config.get("upper_bound"),
            i, random.randint(0, 2**31 - 1),
        ))

    tic = time.time()
    log.info("ExPfact starts")
    if config["use_torch"] and config["torch_opts"].get("device") == "cuda":
        torch.multiprocessing.set_start_method('spawn', force=True)

    with Pool(config["n_cores"], initializer=init_worker) as pool:
        results = pool.starmap(run, args)

    # Write all scores to a single CSV file
    results_sorted = sorted(results, key=lambda x: x[0])  # Sort by replicate number
    scores_file = f"{config['output']}_all_scores.csv"
    with open(scores_file, "w") as f:
        f.write("Replicate,Cost_with_harm,Cost_no_harm\n")
        for rep, score_harm, score_no_harm in results_sorted:
            f.write(f"{rep},{score_harm},{score_no_harm}\n")
    log.info(f"All scores written to {scores_file}")
    log.info(f"ExPfact ends, total time: {time.time() - tic:.3f} s")

if __name__ == "__main__":
    if len(sys.argv) == 1:
        print(__doc__)
        sys.exit(1)
    main(sys.argv[1:])
