# calculate.py
"""
Core calculation functions for ExPfact with Torch backend support.
This module acts as an interface to the selected optimization backend.
"""

import numpy as np
from scipy import optimize
from typing import List, Dict, Tuple, Optional
from logger import log
from calc_dpred import calculate_dpred

# Global constants for protection factor bounds
PFACT_LOWER_BOUND = 1e-5
PFACT_UPPER_BOUND = 16.0


def calculate_rms(dpred: np.ndarray, dexp: np.ndarray, nj: int, weights: Optional[np.ndarray] = None) -> float:
    """
    Calculate the weighted residual mean square between predicted and
    experimental deuterium uptake.

    NaN values in *dexp* (missing measurements) are silently skipped so
    that only observed data points contribute to the cost.

    Parameters
    ----------
    dpred : np.ndarray
        Predicted uptake matrix (peptides × timepoints).
    dexp : np.ndarray
        Experimental uptake matrix (peptides × timepoints).  May contain
        NaN for unmeasured peptide/time-point combinations.
    nj : int
        Number of peptides (used as the divisor for normalisation).
    weights : np.ndarray, optional
        Weight matrix with the same shape as *dexp*.

    Returns
    -------
    float
        Weighted residual mean square.  Returns 0.0 when no valid
        observations exist.
    """
    valid_mask = ~np.isnan(dexp)
    n_valid = valid_mask.sum()
    if n_valid == 0:
        return 0.0
    diff_sq = np.where(valid_mask, (dpred - dexp) ** 2, 0.0)
    if weights is not None:
        diff_sq *= weights
    return diff_sq.sum() / nj

def harmonic_score(params: List[float], k: float) -> float:
    score = 0.0
    for i in range(1, len(params) - 1):
        if params[i - 1] >= 0 and params[i] >= 0 and params[i + 1] >= 0:
            score += k * (params[i - 1] - 2 * params[i] + params[i + 1])**2
    return score

def cost_function(params: List[float], *args) -> float:
    dexp, time_points, assignments, harmonic_term, kint, weights, n_term_exclude = args
    dpred = calculate_dpred(np.asarray(params), time_points, kint, assignments, n_term_exclude)
    rms = calculate_rms(dpred, dexp, len(assignments), weights)
    return rms + harmonic_score(params, harmonic_term) if harmonic_term > 0.0 else rms

def do_random_search(kint: np.ndarray, search_steps: int, pfactor_filter: set, dexp: np.ndarray, time_points: np.ndarray, assignments: np.ndarray, harmonic_term: float, prolines: set, weights: Optional[np.ndarray], n_term_exclude: int = 1, seed: Optional[int] = None, lower_bound: Optional[float] = None, upper_bound: Optional[float] = None) -> Dict[float, List[float]]:
    if seed is None and search_steps == 1: np.random.seed(42)
    elif seed is not None: np.random.seed(seed)
    # Use provided bounds or fall back to defaults
    pfact_lower = lower_bound if lower_bound is not None else PFACT_LOWER_BOUND
    pfact_upper = upper_bound if upper_bound is not None else PFACT_UPPER_BOUND
    results = {}
    log.info(f"Starting random search with {search_steps} trials (bounds: {pfact_lower} to {pfact_upper})")
    for trial in range(search_steps):
        init = [np.random.uniform(pfact_lower, pfact_upper) if (i + 1) in pfactor_filter and (i + 1) not in prolines and i != 0 else -1 for i in range(len(kint))]
        score = cost_function(init, dexp, time_points, assignments, harmonic_term, kint, weights, n_term_exclude)
        results[score] = init
        if (trial + 1) % 1000 == 0: log.info(f"  Random trial {trial+1}/{search_steps}, best cost so far: {min(results.keys()):.6f}")
    log.info(f"Random search complete. Best cost: {min(results.keys()):.6f}")
    return results

def predict_dexp(pfact: List[float], time_points: np.ndarray, kint: np.ndarray, assignments: np.ndarray, n_term_exclude: int = 1) -> np.ndarray:
    return calculate_dpred(np.asarray(pfact), time_points, kint, assignments, n_term_exclude)

def fit_pfact(
    init_array: List[float],
    dexp: np.ndarray,
    time_points: np.ndarray,
    assignments: np.ndarray,
    harmonic_term: float,
    kint: np.ndarray,
    bounds: List[Tuple[float, float]],
    tol: float,
    weights: Optional[np.ndarray],
    *,
    use_torch: bool = False,
    torch_opts: Optional[dict] = None,
    method: str = 'L-BFGS-B',
    n_term_exclude: int = 1,
):
    """
    Fit protection factors using either the scipy or PyTorch backend.
    """

    if not use_torch:
        log.info(f"Using scipy backend with {method} optimizer")

        # Different optimizers have different option names
        if method == 'trust-constr':
            options = {'xtol': tol, 'gtol': tol, 'verbose': 0, 'maxiter': 1_000_000_000}
        elif method == 'Powell':
            options = {'ftol': tol, 'disp': False, 'maxfev': 1_000_000_000, 'maxiter': 1_000_000_000}
        else:
            options = {'ftol': tol, 'disp': False, 'maxfun': 1_000_000_000, 'maxiter': 1_000_000_000}

        result = optimize.minimize(
            fun=cost_function, x0=init_array,
            args=(dexp, time_points, assignments, harmonic_term, kint, weights, n_term_exclude),
            method=method, bounds=bounds,
            options=options
        )
        log.info(f"  Scipy optimization complete: {result.message} (Final cost: {result.fun:.6f})")
        return result
    
    else:
        
        from torch_backend import fit_pfact_torch
        
        return fit_pfact_torch(
            init_array=init_array,
            dexpt=dexp,
            times=time_points,
            pep_map=assignments,
            k_int=kint,
            weights=weights,
            bounds=bounds,
            harmonic_term=harmonic_term,
            torch_opts=torch_opts  # Pass the entire dictionary
        )