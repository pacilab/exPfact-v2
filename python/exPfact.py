"""
ExPfact: HDX-MS Protection Factor Fitting Engine

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Core fitting engine of the exPfact suite. Given experimental deuterium
    uptake data (peptide-resolved, .dexp or DynamX CSV) and peptide
    assignments, fits per-residue protection factors ln(P) by minimizing
    the weighted residual mean square between predicted and experimental
    uptake, optionally with harmonic-smoothness regularization. Supports
    the standard (non-BX) forward model as well as an optional
    back-exchange-corrected (BX) fitting mode (MaxD pre-fit, global-tau
    pre-fit, or joint tau/lnP fit), multi-replicate runs via
    multiprocessing, and multi-stage regularization annealing.

Inputs:
    --dexp/--dynamix   experimental deuterium uptake (peptide-resolved
                       .dexp file, or a DynamX cluster CSV + --state)
    --ass              peptide assignment (.ass/.list) file
    --seq              protein sequence file
    --temp/--pH        experimental temperature (K) and pH
    --pfact            optional initial ln(P) values to warm-start the fit
    --harm/--rand/--method/--tol/--rep/--ncores  regularization strength,
                       random-search steps, optimizer method, tolerance,
                       replicate count, and worker count
    --bx-correct and related --bx-mode/--quench-ph/--quench-temp/--maxd/
                       --tau-lower/--tau-upper  back-exchange correction options
    (see the argparse block below for the full set of options)

Outputs:
    <out>.pfact (fitted ln(P) per residue), <out>.Dpred (predicted uptake
    curves), <out>.diff (per-peptide fit residuals), and, in BX mode,
    <out>.tau/<out>.bx_pct; final cost-function values are also printed.
"""

import os, sys, time, argparse, json, random, csv, hashlib, platform, subprocess
from multiprocessing import Pool
import numpy as np

from calc_dpred import calculate_dpred, calculate_dpred_bx
from calculate import (
    cost_function, do_random_search, fit_pfact,
    fit_pfact_bx_maxd, fit_pfact_bx_joint, fit_global_tau, solve_tau_maxd,
    PFACT_LOWER_BOUND, PFACT_UPPER_BOUND, TAU_LOWER_BOUND, TAU_UPPER_BOUND,
)
from kint import calculate_kint_for_sequence
from kback import build_kback_matrix
from read import (
    read_assignments,
    read_dexp,
    read_fitting_settings,
    read_maxd,
    read_pfact,
    read_seq,
    filter_peptides,
    interpolate_dexp,
    fill_dexp_kinetic_1phase,
)
from write import write_diff, write_dpred, write_pfact, write_fitting_settings, write_tau, write_bx_pct
from validation import validate_dataset, validate_pfacts
from logger import log


def _fit_status(pfit, x, rep_num, seed):
    """
    Summarise a SciPy result for _all_scores.csv. Only a converged replicate
    writes output files: a non-finite cost or profile is a failed replicate,
    and a finite result the optimizer did not flag as converged is dropped.
    Both stay listed in _all_scores.csv with their status and message.
    """
    fun = float(getattr(pfit, "fun", np.nan))
    finite = bool(np.isfinite(fun) and np.all(np.isfinite(np.asarray(x, dtype=float))))
    info = {
        "seed": seed,
        "finite": finite,
        "converged": bool(getattr(pfit, "success", True)),
        "nfev": int(getattr(pfit, "nfev", 0) or 0),
        "message": str(getattr(pfit, "message", "")).replace("\n", " ").strip(),
    }
    if not finite:
        log.error(f"Replicate {rep_num}: optimizer returned a non-finite result "
                  f"({info['message']}); no output files are written for it.")
    elif not info["converged"]:
        log.warning(f"Replicate {rep_num}: optimizer reports no convergence "
                    f"({info['message']}); dropped, no output files are written for it.")
    return info

def init_worker():
    """
    Initialize worker process with proper CPU affinity.
    This fixes the 'Core 0 jail' issue where all processes get pinned to CPU 0.
    """
    try:
        os.sched_setaffinity(0, list(range(os.cpu_count())))
    except AttributeError:
        pass

def run_bx(base_dir, dexp, assignments, pfact, random_steps, time_points,
           harmonic_term, output_file, tolerance, weights, pH, temperature,
           seq, res1, resn, method, n_term_exclude,
           perturb_std, perturb_dist, lower_bound, upper_bound,
           bx_mode, quench_pH, quench_temp, maxd, maxd_source,
           rep_num, seed, kint_reference="3Ala",
           tau_lower=None, tau_upper=None, base_output=None):
    """
    BX-corrected fit. Mirrors run() but uses absolute-uptake forward model
    (calculate_dpred_bx) and writes .tau + .bx_pct outputs.

    bx_mode : "maxd" or "joint"
    maxd    : 1-D array of per-peptide MaxD uptake (Da), or None for joint mode.
    """
    if seed is not None:
        np.random.seed(seed)
        log.info(f"[BX] Random seed set to {seed}")

    pfact_lower = lower_bound if lower_bound is not None else PFACT_LOWER_BOUND
    pfact_upper = upper_bound if upper_bound is not None else PFACT_UPPER_BOUND
    tau_lo = tau_lower if tau_lower is not None else TAU_LOWER_BOUND
    tau_hi = tau_upper if tau_upper is not None else TAU_UPPER_BOUND
    log.info(f"[BX] Bounds: lnP in ({pfact_lower}, {pfact_upper}); "
             f"tau in ({tau_lo}, {tau_hi})")
    log.info(f"[BX] Strategy: {bx_mode}; quench pH={quench_pH}, T={quench_temp} K")
    log.info(f"[BX] Running ExPfact (BX), output name: {output_file}")

    pfactor_filter = {x for ass in assignments for x in range(int(ass[1] + 1), int(ass[2]) + 1)}
    for ass in assignments:
        if ass[1] < min(pfactor_filter, default=1):
            pfactor_filter.add(ass[1])

    kint, prolines = calculate_kint_for_sequence(res1, resn, seq, temperature, pH, reference=kint_reference)
    num_residues = len(kint)

    # Build kback matrix at quench conditions.
    kback = build_kback_matrix(seq, assignments, quench_temp, quench_pH)
    log.info(f"[BX] kback matrix built: shape {kback.shape}")

    # Initial lnP (same logic as the legacy run).
    if not pfact:
        if random_steps:
            rand_output = do_random_search(
                kint, random_steps, pfactor_filter, dexp, time_points, assignments,
                0.0, prolines, weights, n_term_exclude,
                seed=seed, lower_bound=pfact_lower, upper_bound=pfact_upper,
            )
            init_array = rand_output[min(rand_output.keys())]
        else:
            init_array = [1 if (i + 1) in pfactor_filter and (i + 1) not in prolines and i != 0 else -1
                          for i in range(num_residues)]
    else:
        init_array = read_pfact(pfact)
        if perturb_std is not None:
            log.info(f"[BX] Perturbing initial pfact (std={perturb_std}, dist={perturb_dist})")
            for i in range(len(init_array)):
                if init_array[i] >= 0:
                    if perturb_dist == "normal":
                        perturbation = np.random.normal(0, perturb_std)
                    else:
                        perturbation = np.random.uniform(-perturb_std, perturb_std)
                    init_array[i] = np.clip(init_array[i] + perturbation, pfact_lower, pfact_upper)

    init_array = np.asarray(init_array, dtype=float)
    bounds_lnP = [(pfact_lower, pfact_upper) if x >= 0 else (-1, -1) for x in init_array]

    # --- Strategy dispatch ---
    if bx_mode == "maxd":
        if maxd is None:
            raise ValueError("BX mode 'maxd' requires a MaxD array (--maxd) or a fallback source.")
        if len(maxd) != len(assignments):
            raise ValueError(
                f"MaxD length ({len(maxd)}) does not match number of peptides ({len(assignments)})."
            )
        # For the last-timepoint fallback, default missing-data tau to 0 (no BX);
        # for an explicit file, pin to the upper bound (conservative).
        nan_default = "zero" if maxd_source == "last_timepoint" else "upper"
        tau = solve_tau_maxd(
            np.asarray(maxd, dtype=float), kback, assignments, n_term_exclude,
            tau_lower=tau_lo, tau_upper=tau_hi,
            nan_default=nan_default,
        )
        log.info(
            f"[BX] MaxD pre-fit (source={maxd_source}): tau range "
            f"[{tau.min():.4e}, {tau.max():.4e}] hr (median {np.median(tau):.4e} hr)"
        )
        pfit = fit_pfact_bx_maxd(
            init_array, tau, dexp, time_points, assignments,
            harmonic_term, kint, kback, bounds_lnP, tolerance, weights,
            method=method, n_term_exclude=n_term_exclude,
        )
        lnP_final = pfit.x
        tau_final = tau

    elif bx_mode == "joint":
        # Seed all tau with a single global value first.
        log.info("[BX] Joint mode: pre-fitting a single global tau as seed")
        _, tau_global = fit_global_tau(
            init_array, dexp, time_points, assignments, kint, kback,
            bounds_lnP, weights, tol=max(tolerance, 1e-6),
            n_term_exclude=n_term_exclude, method="L-BFGS-B",
            tau_lower=tau_lo, tau_upper=tau_hi,
        )
        log.info(f"[BX] Global tau seed: {tau_global:.4e} hr")
        init_tau = np.full(len(assignments), tau_global, dtype=float)
        pfit, n_residues = fit_pfact_bx_joint(
            init_array, init_tau, dexp, time_points, assignments,
            harmonic_term, kint, kback, bounds_lnP, tolerance, weights,
            method=method, n_term_exclude=n_term_exclude,
            tau_lower=tau_lo, tau_upper=tau_hi,
        )
        lnP_final = pfit.x[:n_residues]
        tau_final = pfit.x[n_residues:]
    else:
        raise ValueError(f"Unknown bx_mode: {bx_mode!r} (expected 'maxd' or 'joint')")

    info = _fit_status(pfit, pfit.x, rep_num, seed)
    if not info["finite"]:
        return (rep_num, float("nan"), float("nan"), None, info)

    dpred_da = calculate_dpred_bx(
        np.asarray(lnP_final, dtype=float),
        np.asarray(tau_final, dtype=float),
        time_points, kint, kback, assignments, n_term_exclude,
    )

    # Cost summaries (absolute-Da residuals).
    from calculate import calculate_rms, harmonic_score
    rms_no_harm = calculate_rms(dpred_da, dexp, len(assignments), weights)
    score_harm = rms_no_harm + (
        harmonic_score(list(lnP_final), harmonic_term, n=len(lnP_final))
        if harmonic_term > 0 else 0.0
    )
    print(f"[BX] Final cost (with harm, Da^2): {score_harm}")
    print(f"[BX] Final cost (no harm,   Da^2): {rms_no_harm}")
    if not info["converged"]:
        return (rep_num, score_harm, rms_no_harm, None, info)

    # --- Outputs ---
    write_pfact(output_file, lnP_final)
    # maxd mode: tau is identical across all replicas → write once under the base name.
    # joint mode: tau is unique per replica → also write per-run so the best run's
    #   tau can be recovered later (e.g. by plot_kinetic_curves.py).
    if bx_mode == "joint":
        write_tau(output_file, tau_final)
    if rep_num == 1:
        tau_out = base_output if base_output is not None else output_file
        write_tau(tau_out, tau_final)
        write_bx_pct(tau_out, tau_final, kback, assignments, n_term_exclude=n_term_exclude)

    write_dpred(output_file, dpred_da, time_points)
    write_diff(output_file, dpred_da, dexp, weights)
    return (rep_num, score_harm, rms_no_harm, tau_final, info)


def run(base_dir, dexp, assignments, pfact, random_steps, time_points,
        harmonic_term, output_file, tolerance, weights, pH, temperature,
        seq, res1, resn, method='L-BFGS-B', n_term_exclude=1,
        perturb_std=None, perturb_dist='normal', lower_bound=None, upper_bound=None,
        rep_num=1, seed=None, kint_reference="3Ala"):
    # Set random seeds at the start for reproducibility
    if seed is not None:
        np.random.seed(seed)
        log.info(f"Random seed set to {seed}")

    # Use provided bounds or fall back to defaults
    pfact_lower = lower_bound if lower_bound is not None else PFACT_LOWER_BOUND
    pfact_upper = upper_bound if upper_bound is not None else PFACT_UPPER_BOUND
    log.info(f"Using bounds: lower={pfact_lower}, upper={pfact_upper}")

    log.info(f"Running ExPfact, output name: {output_file}")

    pfactor_filter = {x for ass in assignments for x in range(int(ass[1] + 1), int(ass[2]) + 1)}
    for ass in assignments:
        if ass[1] < min(pfactor_filter, default=1):
            pfactor_filter.add(ass[1])
    kint, prolines = calculate_kint_for_sequence(res1, resn, seq, temperature, pH, reference=kint_reference)
    num_residues = len(kint)
    if not pfact:
        if random_steps:
            rand_output = do_random_search(kint, random_steps, pfactor_filter, dexp, time_points, assignments, harmonic_term, prolines, weights, n_term_exclude, seed=seed, lower_bound=pfact_lower, upper_bound=pfact_upper)
            init_array = rand_output[min(rand_output.keys())]
        else:
            init_array = [1 if (i + 1) in pfactor_filter and (i + 1) not in prolines and i != 0 else -1 for i in range(num_residues)]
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
    assignment_arg = assignments
    pfit = fit_pfact(init_array, dexp, time_points, assignment_arg, harmonic_term, kint, bounds, tolerance, weights, method=method, n_term_exclude=n_term_exclude)
    info = _fit_status(pfit, pfit.x, rep_num, seed)
    if not info["finite"]:
        return (rep_num, float("nan"), float("nan"), None, info)
    score_harm = cost_function(pfit.x, dexp, time_points, assignments, harmonic_term, kint, weights, n_term_exclude)
    score_no_harm = cost_function(pfit.x, dexp, time_points, assignments, 0.0, kint, weights, n_term_exclude)
    print(f"Final cost function (with harm): {score_harm}")
    print(f"Final cost function (no harm): {score_no_harm}")
    if not info["converged"]:
        return (rep_num, score_harm, score_no_harm, None, info)
    write_pfact(output_file, pfit.x)
    dpred_numpy = calculate_dpred(pfit.x, time_points, kint, assignments, n_term_exclude)
    write_dpred(output_file, dpred_numpy, time_points)
    write_diff(output_file, dpred_numpy, dexp, weights)
    return (rep_num, score_harm, score_no_harm, None, info)


def main(argv):
    log.info("Running exPfact.py")
    _MANIFEST["path"] = None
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
    parser.add_argument("--pH", help="pH of the labeling buffer. Used as-is (no D2O/pD correction applied internally) -- if your pH-meter reading needs correction (e.g. pD = pH_read + 0.4), apply it before passing this value.")
    parser.add_argument("--seq")
    parser.add_argument("--rep")
    parser.add_argument("--ncores")
    parser.add_argument("--method", type=str, default="L-BFGS-B", help="Scipy optimizer method (trust-constr, L-BFGS-B, Powell, etc.)")
    parser.add_argument("--n-term-exclude", type=int, default=1, help="Number of N-terminal residues to exclude from each peptide (default=1)")
    parser.add_argument("--perturb-std", type=float, default=None, help="Standard deviation for perturbing initial pfact values (requires --pfact)")
    parser.add_argument("--perturb-dist", type=str, choices=["normal", "uniform"], default="normal", help="Distribution for perturbation: 'normal' (Gaussian) or 'uniform' (default=normal)")
    parser.add_argument("--lower-bound", type=float, default=None, help="Lower bound for ln(P) (default: 1e-5)")
    parser.add_argument("--upper-bound", type=float, default=None, help="Upper bound for ln(P) (default: 20.0)")
    parser.add_argument("--exclude", type=str, default=None, help="Comma-separated list of 1-based peptide indices to exclude (e.g., '1,5,12')")
    parser.add_argument("--interpolate", action="store_true", help="Fill missing (NaN) dexp values using PCHIP interpolation before fitting")
    parser.add_argument("--kinetic-fill", action="store_true", help="Fill missing (NaN) dexp values using a 1-phase HDX kinetic fit before fitting")
    parser.add_argument("--dynamix", type=str, default=None, help="Path to DynamX cluster CSV file (replaces --dexp + --ass)")
    parser.add_argument("--state", type=str, default=None, help="State name to use from DynamX file (required with --dynamix)")
    parser.add_argument("--norm_method", choices=["1", "2", "3"], default=None, help="Normalization method for DynamX: 1=theoretical MaxUptake×D2O%%, 2=fully deuterated reference, 3=no normalization (raw Da)")
    parser.add_argument("--d2o_perc", type=float, default=None, help="D2O%% of labeling buffer (required for --norm_method 1)")
    parser.add_argument("--input_time_unit", choices=["sec", "min", "hr"], default="min", help="Time unit in DynamX CSV (default: min)")
    parser.add_argument("--anneal-config", type=str, default=None, help="Path to annealing stages JSON. Runs multi-stage regularization annealing pipeline instead of a single fit.")
    parser.add_argument("--bx-correct", action="store_true", help="Enable back-exchange correction (Eq. 7 of exPfact 2.0). Requires absolute-uptake input (raw Da).")
    parser.add_argument("--bx-mode", choices=["auto", "maxd", "joint"], default="auto", help="BX strategy. 'maxd' uses a MaxD pre-fit: if --maxd is given it is used, otherwise the last timepoint of dexp is used as the MaxD control. 'joint' fits tau jointly with lnP (no MaxD needed). 'auto' (default) = 'maxd'.")
    parser.add_argument("--quench-ph", type=float, default=2.5, help="Quench pH for back-exchange rate calculation (default: 2.5).")
    parser.add_argument("--quench-temp", type=float, default=273.15, help="Quench temperature in Kelvin (default: 273.15 = 0 degC).")
    parser.add_argument("--maxd", type=str, default=None, help="Path to a MaxD file (one absolute-uptake value per peptide, in Da, matching .dexp row order). Optional: if omitted in maxd mode, the last labeled timepoint of dexp is used as an approximate MaxD substitute.")
    parser.add_argument("--tau-lower", type=float, default=None, help=f"Lower bound for tau (back-exchange time, in hours). Default: {TAU_LOWER_BOUND} hr.")
    parser.add_argument("--tau-upper", type=float, default=None, help=f"Upper bound for tau (back-exchange time, in hours). Default: {TAU_UPPER_BOUND} hr. For a standard LC/MS pipeline of 15 min, 0.5 is a physically realistic ceiling.")
    parser.add_argument("--bx-joint-drop-last", action="store_true", default=False, help="Joint BX mode only: exclude the last timepoint from the kinetic fit. Useful when the final timepoint is near saturation and would dominate the tau estimate.")
    parser.add_argument("--kint-reference", choices=["PDLA", "3Ala"], default="3Ala", help="Reference model for kint calculation. '3Ala' (default) uses the Bai 1993 alanine-tripeptide rates. 'PDLA' uses the Nguyen 2018 corrected rates.")
    parser.add_argument("--dexp-scale", choices=["Da", "fraction"], default="Da", help="Scale of the values in --dexp. 'Da' (default): absolute deuterium uptake, the scale ExPfact 2 fits. 'fraction': normalized 0-1 uptake (legacy files); it is rescaled to Da by each peptide's exchangeable-amide count before fitting. Ignored with --dynamix, where --norm_method decides.")
    parser.add_argument("--dynamix-format", choices=["auto", "cluster", "state"], default="auto", help="DynamX export format for --dynamix (default: auto-detect from the columns).")
    parser.add_argument("--seed", type=int, default=None, help="Base random seed. Each replicate's seed is derived from it deterministically and recorded in <out>_all_scores.csv; omit for a fresh random base seed (also recorded).")

    if len(argv) > 0 and argv[0].endswith(".json"):
        with open(argv[0], 'r') as f:
            config = json.load(f)
        opts = None
    elif len(argv) > 0 and argv[0].endswith("_settings.txt"):
        config = read_fitting_settings(argv[0])
        opts = None
        # Rebuild the inputs exactly as the original run read them, so a
        # settings file replays its own fit (DynamX runs included).
        if config.get("dynamix_file"):
            from read import load_dynamix
            config["norm_method"] = config.get("dynamix_norm_method")
            config["d2o_perc"] = config.get("dynamix_d2o_perc")
            config["input_time_unit"] = config.get("dynamix_input_time_unit") or "min"
            dexp_data, times_data, assignments_arr, _, fmt = load_dynamix(
                config["dynamix_file"], config.get("dynamix_state"), config["norm_method"],
                config["d2o_perc"], config["input_time_unit"], "hr",
                config.get("dynamix_format") or "auto",
            )
            config["dexp"] = dexp_data
            config["times"] = times_data
            config["assignments"] = assignments_arr
            config["dynamix_format"] = fmt
        elif config.get("dexp_file"):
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
                # --base, when given, places the stage folders (the GUI passes
                # the per-run folder); otherwise the config file's base_dir.
                "base_dir":      opts.base or _anneal_cfg["base_dir"],
                "stages":        _anneal_cfg["stages"],
                "out_prefix":    opts.out or "run_",
                # Stages run in their own folders, so input paths must be absolute.
                "seq":           os.path.abspath(opts.seq) if opts.seq else None,
                "temp":          float(opts.temp) if opts.temp else None,
                "pH":            float(opts.pH) if opts.pH else None,
                "method":        opts.method or "L-BFGS-B",
                "ncores":        int(opts.ncores) if opts.ncores else 1,
                "n_term_exclude": int(opts.n_term_exclude),
                "tol":           float(opts.tol) if opts.tol else 1e-8,
                "lower_bound":   opts.lower_bound,
                "upper_bound":   opts.upper_bound,
                # Every fit-affecting option the single-stage path honours
                # must reach each stage too.
                "kint_reference": opts.kint_reference,
                "weights":       os.path.abspath(opts.weights) if opts.weights else None,
                "interpolate":   bool(opts.interpolate),
                "kinetic_fill":  bool(opts.kinetic_fill),
                "dexp_scale":    opts.dexp_scale,
                "dynamix_format": opts.dynamix_format,
                "seed":          opts.seed,
            }
            if opts.exclude:
                _full_cfg["exclude"] = opts.exclude
            if opts.dynamix:
                _full_cfg["dynamix"]         = os.path.abspath(opts.dynamix)
                _full_cfg["norm_method"]     = opts.norm_method
                _full_cfg["state"]           = opts.state
                _full_cfg["d2o_perc"]        = opts.d2o_perc
                _full_cfg["input_time_unit"] = opts.input_time_unit or "min"
            else:
                if opts.dexp:
                    _full_cfg["dexp"] = os.path.abspath(opts.dexp)
                if opts.ass:
                    _full_cfg["ass"]  = os.path.abspath(opts.ass)
            if opts.bx_correct:
                _full_cfg["bx_correct"]  = True
                _full_cfg["bx_mode"]     = opts.bx_mode or "maxd"
                _full_cfg["quench_ph"]   = float(opts.quench_ph)
                _full_cfg["quench_temp"] = float(opts.quench_temp)
                if opts.maxd:
                    _full_cfg["maxd"] = os.path.abspath(opts.maxd)
                if opts.tau_lower is not None:
                    _full_cfg["tau_lower"] = opts.tau_lower
                if opts.tau_upper is not None:
                    _full_cfg["tau_upper"] = opts.tau_upper
                if opts.bx_joint_drop_last:
                    _full_cfg["bx_joint_drop_last"] = True
            _anneal_pipeline(_full_cfg)
            return

        config = { "base": opts.base or os.getcwd(), "assignments": opts.ass, "temperature": float(opts.temp) if opts.temp else None, "pH": float(opts.pH) if opts.pH else None, "pfact": opts.pfact, "output": opts.out, "random_search_steps": int(opts.rand) if opts.rand else 0, "tolerance": float(opts.tol) if opts.tol else 1e-8, "harmonic_factor": float(opts.harm) if opts.harm else 0.0, "n_rep": int(opts.rep) if opts.rep else 1, "n_cores": int(opts.ncores) if opts.ncores else 1, "method": opts.method if opts.method else "L-BFGS-B", "n_term_exclude": int(opts.n_term_exclude) if hasattr(opts, 'n_term_exclude') else 1, "perturb_std": opts.perturb_std, "perturb_dist": opts.perturb_dist, "lower_bound": opts.lower_bound, "upper_bound": opts.upper_bound, "exclude": opts.exclude, "interpolate": opts.interpolate, "kinetic_fill": opts.kinetic_fill,
                   "bx_correct": bool(opts.bx_correct),
                   "bx_mode": opts.bx_mode,
                   "quench_pH": float(opts.quench_ph),
                   "quench_temp": float(opts.quench_temp),
                   "maxd_file": opts.maxd,
                   "tau_lower": opts.tau_lower,
                   "tau_upper": opts.tau_upper,
                   "bx_joint_drop_last": bool(opts.bx_joint_drop_last),
                   "kint_reference": opts.kint_reference,
                   "dexp_scale": opts.dexp_scale,
                   "seed": opts.seed,
                 }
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
            from read import load_dynamix, get_dynamix_states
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
            dexp_data, times_data, assignments_arr, _, fmt = load_dynamix(
                opts.dynamix, state, opts.norm_method,
                opts.d2o_perc, opts.input_time_unit or "min", "hr",
                opts.dynamix_format,
            )
            config["dynamix_format"] = fmt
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
            log.info(f"DynamX mode ({fmt} export): loaded state '{state}' from '{opts.dynamix}' "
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

    if not opts:
        config.setdefault("n_term_exclude", 1)
        config.setdefault("perturb_std", None)
        config.setdefault("perturb_dist", "normal")
        config.setdefault("lower_bound", None)
        config.setdefault("upper_bound", None)
        config.setdefault("exclude", None)
        config.setdefault("interpolate", False)
        config.setdefault("kinetic_fill", False)
        config.setdefault("bx_correct", False)
        config.setdefault("bx_mode", "auto")
        config.setdefault("quench_pH", 2.5)
        config.setdefault("quench_temp", 273.15)
        config.setdefault("maxd_file", None)
        config.setdefault("tau_lower", None)
        config.setdefault("tau_upper", None)
        config.setdefault("bx_joint_drop_last", False)
        config.setdefault("kint_reference", "3Ala")
        config.setdefault("dexp_scale", "Da")
        config.setdefault("seed", None)

    # ---------------- Uptake-scale validation ----------------
    # ---------------- Back-exchange (BX) validation ----------------
    if config.get("dynamix_file") and config.get("dexp_scale") == "fraction":
        log.warning("--dexp-scale applies to --dexp input only; with --dynamix the "
                    "normalization method decides the scale.")
        config["dexp_scale"] = "Da"
    if config.get("bx_correct", False):
        if config.get("dexp_scale") == "fraction":
            raise ValueError(
                "--bx-correct requires absolute uptake (Da); a fractional .dexp "
                "(--dexp-scale fraction) already hides the label lost to back-exchange."
            )
        # BX must use raw Da input (norm_method=3 in DynamX mode).
        nm = config.get("norm_method")
        if nm is not None and str(nm) != "3":
            raise ValueError(
                f"--bx-correct requires raw-Da input (--norm_method 3). "
                f"Got --norm_method {nm}, which assumes a pre-applied BX correction "
                f"and would lead to double-counting."
            )
        # Resolve auto -> maxd (since we now extract the last time point if no file is given).
        if config.get("bx_mode", "auto") == "auto":
            config["bx_mode"] = "maxd"
            log.info(f"[BX] auto-selected mode: {config['bx_mode']}")

        if config["bx_mode"] == "maxd":
            if config.get("maxd_file"):
                config["maxd"] = read_maxd(config["maxd_file"])
                config["maxd_source"] = "file"
                log.info(f"[BX] Loaded MaxD: {len(config['maxd'])} peptides from {config['maxd_file']}")
            else:
                # No MaxD file: the last labelled timepoint is used as the control,
                # the same convention as DynamX norm_method=2.
                log.info(
                    "[BX] No MaxD file supplied; using the last timepoint of dexp "
                    "as the MaxD control."
                )
                config["maxd"] = np.copy(config["dexp"][:, -1])
                # NaN at the last timepoint -> peptide has no MaxD signal; tau=0.
                n_nan = int(np.isnan(config["maxd"]).sum())
                if n_nan:
                    log.warning(
                        f"[BX] {n_nan} peptide(s) have NaN at the last timepoint; "
                        f"tau will be set to 0 (no BX assumed) for those."
                    )
                config["dexp"] = config["dexp"][:, :-1]
                config["times"] = config["times"][:-1]
                if config.get("weights") is not None:
                    config["weights"] = config["weights"][:, :-1]
                config["maxd_source"] = "last_timepoint"
                log.info(
                    f"[BX] MaxD set from last time point. "
                    f"Remaining timepoints used for kinetic fit: {len(config['times'])}"
                )
        else:
            config["maxd"] = None
            config["maxd_source"] = None
            if config.get("bx_joint_drop_last", False):
                config["dexp"] = config["dexp"][:, :-1]
                config["times"] = config["times"][:-1]
                if config.get("weights") is not None:
                    config["weights"] = config["weights"][:, :-1]
                log.info(
                    f"[BX] Joint mode: last timepoint dropped. "
                    f"Remaining timepoints used for kinetic fit: {len(config['times'])}"
                )




    if config.get("interpolate", False) and config.get("kinetic_fill", False):
        raise ValueError("Please choose only one missing-data fill method: --interpolate OR --kinetic-fill")

    _dexp_copies = []   # (path, matrix, peptide rows, format, label), written below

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
            and config.get("assignments") is not None
        )
        if _has_physics:
            _assignments_arr = config["assignments"] if isinstance(config.get("assignments"), np.ndarray) else read_assignments(config["assignments"])
            _kint_arr, _ = calculate_kint_for_sequence(
                config["res1"], config["resn"],
                config["sequence"],
                config["temperature"], config["pH"],
                reference=config.get("kint_reference", "3Ala"),
            )
            log.info("Kinetic fill: using kint constraints (A <= 1, k <= kint_peptide_avg)")
        else:
            log.warning("Kinetic fill: sequence/pH/temperature not available — fitting k freely (no physical constraint)")

        config["dexp"], config["kinfit_mask"] = fill_dexp_kinetic_1phase(
            config["dexp"], config["times"],
            kint=_kint_arr,
            assignments=_assignments_arr,
        )
        _dexp_copies.append((f"{config['output']}_kinfit.dexp", np.array(config["dexp"], dtype=float),
                             "all", "%.6f", "Kinetic-fit dexp"))

    # Apply PCHIP interpolation to fill NaN values if requested
    if config.get("interpolate", False) and config.get("dexp") is not None:
        log.info("Applying PCHIP interpolation to fill missing dexp values")
        config["dexp"], config["interp_mask"] = interpolate_dexp(
            config["dexp"], config["times"]
        )
        # Saved (in Da) once the uptake scale is known, so the user can inspect or reuse it
        _dexp_copies.append((f"{config['output']}_interpolated.dexp", np.array(config["dexp"], dtype=float),
                             "all", "%.6f", "Interpolated dexp"))

    if config.get("assignments") is None:
        raise ValueError("No peptide assignments: supply --ass (or --dynamix).")
    if config.get("dexp") is None:
        raise ValueError("No uptake data: supply --dexp (or --dynamix).")
    assignments = config["assignments"] if isinstance(config.get("assignments"), np.ndarray) else read_assignments(config["assignments"])
    for _w in validate_dataset(
        config["dexp"], config["times"], assignments, config.get("sequence"),
        config.get("n_term_exclude", 1), config.get("weights"),
        config.get("temperature"), config.get("pH"),
    ):
        log.warning(_w)
    if config.get("pfact"):
        # the initial profile goes straight into the optimizer: refuse nan/inf or a wrong length
        _n_res = (config["resn"] - config["res1"] + 1) if config.get("resn") and config.get("res1") else None
        validate_pfacts(read_pfact(config["pfact"]), _n_res)

    # Apply peptide exclusion filter if specified
    _all_assignments = assignments
    excluded_peptides = []
    if config.get("exclude"):
        try:
            exclude_indices = [int(x.strip()) for x in config["exclude"].split(",")]
        except ValueError as e:
            log.error(f"Invalid --exclude format: {config['exclude']}")
            raise ValueError(f"Invalid --exclude format: {e}")

        original_count = len(assignments)
        keep_mask = np.array([int(a[0]) not in set(exclude_indices) for a in assignments])
        config["dexp"], assignments, config["weights"], excluded_peptides = filter_peptides(
            config["dexp"], assignments, exclude_indices, config.get("weights")
        )
        # The MaxD array is built per peptide before this point (from an explicit
        # file or from the final timepoint), so it must be filtered alongside dexp
        # or the back-exchange pre-fit sees a length mismatch.
        if config.get("maxd") is not None and len(config["maxd"]) == original_count:
            config["maxd"] = np.asarray(config["maxd"])[keep_mask]

        if excluded_peptides:
            log.info(f"Excluded {len(excluded_peptides)} peptides: {excluded_peptides}")
            log.info(f"Peptides remaining: {len(assignments)} (was {original_count})")

            # Save filtered dexp (in Da, below) and assignments to disk
            numbers_str = "_".join(str(x) for x in sorted(excluded_peptides))
            _dexp_copies.append((f"{config['output']}_filteredPeptide_{numbers_str}.dexp",
                                 np.array(config["dexp"], dtype=float), "kept", "%.5f", "Filtered dexp"))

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

    # ExPfact 2 works in absolute uptake (daltons) throughout: the forward model of
    # Eq. (5) returns daltons, as does the back-exchange model of Eq. (9).
    # Normalization methods 1 and 2 produce a fraction, so it is scaled back by the
    # peptide's exchangeable-amide count N_j (Eq. 8) before fitting. Method 3 is
    # already in daltons. N_j is counted from kint exactly as the forward model
    # counts it, and after peptide exclusion, so the two always agree.
    _nm = str(config.get("norm_method") or "")
    _fraction_in = _nm in ("1", "2") or (
        not config.get("dynamix_file") and config.get("dexp_scale") == "fraction")
    if _fraction_in and config.get("dexp") is not None:
        if not (config.get("sequence") and config.get("temperature")
                and config.get("pH") is not None):
            raise ValueError(
                "Fractional uptake (--norm_method 1/2 or --dexp-scale fraction) must be "
                "scaled to daltons by the exchangeable-amide count before fitting. That "
                "count needs the sequence, temperature and pH: supply --seq, "
                "--temp and --pH, or pass absolute uptake in Da."
            )
        from calculate import n_amides_per_peptide
        _kint, _ = calculate_kint_for_sequence(
            config["res1"], config["resn"], config["sequence"],
            config["temperature"], config["pH"],
            reference=config.get("kint_reference", "3Ala"),
        )
        _nj = n_amides_per_peptide(_kint, assignments, config.get("n_term_exclude", 1))
        config["dexp"] = np.asarray(config["dexp"], dtype=float) * _nj[:, None]
        _src = f"norm_method {_nm}" if _nm in ("1", "2") else "--dexp-scale fraction"
        log.info(
            f"[scale] {_src}: fractional uptake rescaled to daltons by "
            f"N_j ({_nj.min():.0f}-{_nj.max():.0f} amides per peptide)"
        )

    # The .dexp copies (kinetic fill, interpolation, peptide exclusion) are written
    # in Da, the scale that is fitted, so any of them can be refitted as it is.
    for _path, _mat, _rows, _fmt, _what in _dexp_copies:
        if _fraction_in:
            _scale = _nj if _rows == "kept" else n_amides_per_peptide(
                _kint, _all_assignments, config.get("n_term_exclude", 1))
            _mat = _mat * _scale[:, None]
        np.savetxt(_path, np.vstack([config["times"], _mat]).T, fmt=_fmt)
        log.info(f"{_what} saved to {_path} (uptake in Da)")

    # Replicate seeds come from one recorded base seed, so a run can be
    # reproduced from its settings file (which stores the base seed).
    base_seed = config.get("seed")
    if base_seed is None:
        base_seed = random.SystemRandom().randint(0, 2**31 - 1)
    _seed_rng = random.Random(int(base_seed))
    rep_seeds = [_seed_rng.randint(0, 2**31 - 1) for _ in range(int(config.get("n_rep", 1)))]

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
        method=config.get("method", "L-BFGS-B"),
        tolerance=config.get("tolerance", 1e-8),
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
        bx_correct=config.get("bx_correct", False),
        bx_mode=config.get("bx_mode") if config.get("bx_correct") else None,
        quench_pH=config.get("quench_pH") if config.get("bx_correct") else None,
        quench_temp=config.get("quench_temp") if config.get("bx_correct") else None,
        maxd_file=config.get("maxd_file") if config.get("bx_correct") else None,
        maxd_source=config.get("maxd_source") if config.get("bx_correct") else None,
        tau_lower=config.get("tau_lower") if config.get("bx_correct") else None,
        tau_upper=config.get("tau_upper") if config.get("bx_correct") else None,
        bx_joint_drop_last=config.get("bx_joint_drop_last", False) if config.get("bx_correct") else False,
        kint_reference=config.get("kint_reference", "3Ala"),
        dexp_scale=config.get("dexp_scale", "Da"),
        dynamix_format=config.get("dynamix_format"),
        base_seed=base_seed,
    )
    log.info(f"Fitting settings written to {settings_file}")

    args = []
    bx_on = config.get("bx_correct", False)
    for i in range(1, config["n_rep"] + 1):
        out_name = f"{config['output']}{i}" if config["n_rep"] > 1 else config["output"]
        if bx_on:
            args.append((
                config.get("base"), config.get("dexp"), assignments, config.get("pfact"),
                config.get("random_search_steps"), config.get("times"), config.get("harmonic_factor"),
                out_name, config.get("tolerance"), config.get("weights"), config.get("pH"),
                config.get("temperature"), config.get("sequence"), config.get("res1"),
                config.get("resn"),
                config.get("method", "L-BFGS-B"), config.get("n_term_exclude", 1),
                config.get("perturb_std"), config.get("perturb_dist", "normal"),
                config.get("lower_bound"), config.get("upper_bound"),
                config.get("bx_mode"), config.get("quench_pH"), config.get("quench_temp"),
                config.get("maxd"), config.get("maxd_source"),
                i, rep_seeds[i - 1],
                config.get("kint_reference", "3Ala"),
                config.get("tau_lower"), config.get("tau_upper"),
                config["output"],
            ))
        else:
            args.append((
                config.get("base"), config.get("dexp"), assignments, config.get("pfact"),
                config.get("random_search_steps"), config.get("times"), config.get("harmonic_factor"),
                out_name, config.get("tolerance"), config.get("weights"), config.get("pH"),
                config.get("temperature"), config.get("sequence"), config.get("res1"),
                config.get("resn"),
                config.get("method", "L-BFGS-B"), config.get("n_term_exclude", 1),
                config.get("perturb_std"), config.get("perturb_dist", "normal"),
                config.get("lower_bound"), config.get("upper_bound"),
                i, rep_seeds[i - 1],
                config.get("kint_reference", "3Ala"),
            ))

    tic = time.time()
    log.info("ExPfact starts" + (" (BX correction ON)" if bx_on else ""))

    manifest_file = f"{config['output']}_run.json"
    manifest = _run_manifest(config, argv, base_seed, rep_seeds, settings_file)
    _write_json(manifest_file, manifest)
    _MANIFEST["path"] = manifest_file

    with Pool(config["n_cores"], initializer=init_worker) as pool:
        results = pool.starmap(run_bx if bx_on else run, args)

    # Write all scores to a single CSV file, with each replicate's seed and
    # optimizer status so a failed or dropped (unconverged) replicate is visible.
    results_sorted = sorted(results, key=lambda x: x[0])  # Sort by replicate number
    scores_file = f"{config['output']}_all_scores.csv"
    with open(scores_file, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["Replicate", "Cost_with_harm", "Cost_no_harm", "Seed",
                    "Status", "Nfev", "Message"])
        for rep, score_harm, score_no_harm, _tau, info in results_sorted:
            status = ("failed" if not info["finite"]
                      else "converged" if info["converged"] else "not_converged")
            w.writerow([rep, score_harm, score_no_harm, info["seed"], status,
                        info["nfev"], info["message"]])
    log.info(f"All scores written to {scores_file}")

    ok = [r for r in results if r[4]["finite"] and r[4]["converged"]]
    n_failed = sum(1 for r in results if not r[4]["finite"])
    n_unconv = len(results) - len(ok) - n_failed
    manifest["status"] = "failed" if not ok else "completed"
    manifest["replicates"] = {
        "requested": len(results), "kept": len(ok),
        "failed": n_failed, "not_converged": n_unconv,
    }
    manifest["outputs"]["scores"] = scores_file
    manifest["finished"] = time.strftime("%Y-%m-%dT%H:%M:%S")
    _write_json(manifest_file, manifest)
    if not ok:
        raise RuntimeError(
            f"No replicate converged ({n_failed} failed, {n_unconv} did not converge "
            f"out of {len(results)}); no fit was written. See {scores_file}."
        )
    if n_failed or n_unconv:
        msg = (f"{len(results) - len(ok)} of {len(results)} replicate(s) dropped "
               f"({n_failed} failed, {n_unconv} did not converge) and wrote no files; "
               f"{len(ok)} kept. See the Status column of {scores_file}.")
        log.warning(msg)
        print(msg)

    # Overwrite the shared .tau and bx_pct.csv with the best run's tau so they
    # reflect the best solution rather than replica 1 (which may be far from
    # optimal, and in joint mode has its own tau).
    if bx_on and config.get("n_rep", 1) > 1:
        best = min(ok, key=lambda x: x[1])   # lowest cost (with harmonics)
        best_rep, _, _, best_tau, _ = best
        seq  = config.get("sequence")
        kback_final = build_kback_matrix(
            seq, assignments,
            config.get("quench_temp", 273.15),
            config.get("quench_pH",   2.5),
        )
        shared_out = os.path.join(config.get("base", "."), config["output"])
        write_tau(shared_out, best_tau)
        write_bx_pct(
            shared_out, best_tau, kback_final, assignments,
            n_term_exclude=config.get("n_term_exclude", 1),
        )
        log.info(f"[BX] .tau and bx_pct.csv updated with best run (rep {best_rep}) tau.")

    log.info(f"ExPfact ends, total time: {time.time() - tic:.3f} s")


def _sha256(path):
    """SHA-256 of a file, or None when the path is missing."""
    if not path or not os.path.isfile(path):
        return None
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _git_commit():
    """The exPfact source commit (with a '+dirty' mark), or None outside git."""
    here = os.path.dirname(os.path.abspath(__file__))
    try:
        commit = subprocess.run(["git", "rev-parse", "HEAD"], cwd=here, capture_output=True,
                                text=True, timeout=5).stdout.strip()
        dirty = subprocess.run(["git", "status", "--porcelain", "--", "."], cwd=here,
                               capture_output=True, text=True, timeout=5).stdout.strip()
        return (commit + ("+dirty" if dirty else "")) or None
    except (OSError, subprocess.SubprocessError):
        return None


# Path of this process's <out>_run.json once main() has written it.
_MANIFEST = {"path": None}


def _record_error(argv, exc):
    """
    Record why a run stopped in <out>_run.json: status "failed" when the run had
    started fitting, "rejected" when it stopped before (bad input or options).
    """
    if any(a == "--anneal-config" or a.startswith("--anneal-config=") for a in argv):
        return   # each annealing stage is its own exPfact run with its own record
    path = _MANIFEST["path"]
    if path and os.path.isfile(path):
        with open(path) as f:
            manifest = json.load(f)
        manifest.update(status="failed", finished=time.strftime("%Y-%m-%dT%H:%M:%S"))
    else:
        out = None
        for i, a in enumerate(argv):
            if a == "--out" and i + 1 < len(argv):
                out = argv[i + 1]
            elif a.startswith("--out="):
                out = a[len("--out="):]
        if out is None and argv and os.path.isfile(argv[0]):
            try:
                if argv[0].endswith(".json"):
                    with open(argv[0]) as f:
                        out = json.load(f).get("output")
                elif argv[0].endswith("_settings.txt"):
                    out = read_fitting_settings(argv[0]).get("output")
            except Exception:
                out = None
        if not out:
            return
        path = f"{out}_run.json"
        if os.path.exists(path):
            # never replace the record of an earlier run whose files are still here
            path = f"{out}_run.rejected.json"
        manifest = {
            "schema": 1,
            "status": "rejected",
            "finished": time.strftime("%Y-%m-%dT%H:%M:%S"),
            "expfact": {"git": _git_commit()},
            "python": platform.python_version(),
            "command": [os.path.basename(sys.executable), "exPfact.py", *argv],
            "cwd": os.getcwd(),
        }
    message = str(exc) if not isinstance(exc, SystemExit) else "invalid command-line options (see the output)"
    manifest["error"] = {"type": type(exc).__name__, "message": message}
    try:
        _write_json(path, manifest)
    except OSError:
        pass


def _write_json(path, data):
    tmp = f"{path}.tmp"
    with open(tmp, "w") as f:
        json.dump(data, f, indent=2, default=str)
    os.replace(tmp, path)


def _run_manifest(config, argv, base_seed, rep_seeds, settings_file):
    """Machine-readable record of one run: inputs, model, seeds, environment."""
    import scipy
    inputs = {}
    for key, path in (("dexp", config.get("dexp_file")),
                      ("assignments", None if isinstance(config.get("assignments"), np.ndarray)
                       else config.get("assignments")),
                      ("sequence", config.get("sequence_file")),
                      ("weights", config.get("weights_file")),
                      ("pfact", config.get("pfact")),
                      ("dynamix", config.get("dynamix_file")),
                      ("maxd", config.get("maxd_file"))):
        if path:
            inputs[key] = {"path": os.path.abspath(path), "sha256": _sha256(path)}
    out = config["output"]
    n_rep = int(config.get("n_rep", 1))
    stems = [f"{out}{i}" if n_rep > 1 else out for i in range(1, n_rep + 1)]
    return {
        "schema": 1,
        "status": "running",
        "started": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "expfact": {"git": _git_commit()},
        "python": platform.python_version(),
        "packages": {"numpy": np.__version__, "scipy": scipy.__version__},
        "command": [os.path.basename(sys.executable), "exPfact.py", *argv],
        "cwd": os.getcwd(),
        "inputs": inputs,
        "model": {
            "uptake_scale_input": (f"fraction (norm_method {config.get('norm_method')})"
                                   if str(config.get("norm_method")) in ("1", "2")
                                   else config.get("dexp_scale", "Da")),
            "uptake_scale_fitted": "Da",
            "kint_reference": config.get("kint_reference", "3Ala"),
            "temperature": config.get("temperature"),
            "pH": config.get("pH"),
            "n_term_exclude": config.get("n_term_exclude", 1),
            "harmonic": config.get("harmonic_factor", 0.0),
            "method": config.get("method"),
            "tolerance": config.get("tolerance"),
            "weights": bool(config.get("weights_file")),
            "dynamix": ({"state": config.get("dynamix_state"), "norm_method": config.get("norm_method"),
                         "format": config.get("dynamix_format")} if config.get("dynamix_file") else None),
            "bx": ({"mode": config.get("bx_mode"), "maxd_source": config.get("maxd_source"),
                    "quench_pH": config.get("quench_pH"), "quench_temp": config.get("quench_temp"),
                    "tau_lower": config.get("tau_lower"), "tau_upper": config.get("tau_upper")}
                   if config.get("bx_correct") else None),
        },
        "base_seed": int(base_seed),
        "seeds": {stem: int(sd) for stem, sd in zip(stems, rep_seeds)},
        "outputs": {"settings": settings_file, "replicates": stems},
    }

if __name__ == "__main__":
    if len(sys.argv) == 1:
        print(__doc__)
        sys.exit(1)
    try:
        main(sys.argv[1:])
    except SystemExit as exc:   # argparse rejects bad options this way
        if exc.code not in (0, None):
            _record_error(sys.argv[1:], exc)
        raise
    except Exception as exc:
        _record_error(sys.argv[1:], exc)
        raise
