# calculate.py

from typing import List, Dict, Tuple, Optional
import numpy as np
from scipy.optimize import minimize, OptimizeResult

from calc_dpred import calculate_dpred
from torch_backend import fit_pfact_torch

# Original NumPy functions (unchanged)
def calculate_rms(dpred: np.ndarray, dexp: np.ndarray, nj: int, weights: Optional[np.ndarray] = None) -> float:
    diff_sq = (dpred - dexp) ** 2
    if weights is not None:
        diff_sq *= weights
    return diff_sq.sum() / nj
def harmonic_score(params: List[float], k: float) -> float:
    return sum(k * (params[i - 1] - 2 * params[i] + params[i + 1]) ** 2 for i in range(1, len(params) - 1) if params[i - 1] >= 0 and params[i] >= 0 and params[i + 1] >= 0)
def cost_function(params: List[float], *args) -> float:
    dexp, time_points, assignments, k, kint, weights = args
    dpred = calculate_dpred(np.asarray(params), time_points, kint, assignments)
    rms = calculate_rms(dpred, dexp, len(assignments), weights)
    return rms + harmonic_score(params, k)
def do_random_search(kint: np.ndarray, search_steps: int, pfactor_filter: set, dexp: np.ndarray, time_points: np.ndarray, assignments: np.ndarray, harmonic_term: float, prolines: set, weights: Optional[np.ndarray], seed: Optional[int] = None) -> Dict[float, List[float]]:
    if seed is None and search_steps == 1: np.random.seed(42)
    results = {}
    for _ in range(search_steps):
        init = [np.random.uniform(0.01, 30.0) if (i + 1) in pfactor_filter and (i + 1) not in prolines and i != 0 else -1 for i in range(len(kint))]
        score = cost_function(init, dexp, time_points, assignments, harmonic_term, kint, weights)
        results[score] = init
    return results
def predict_dexp(pfact: List[float], time_points: np.ndarray, kint: np.ndarray, assignments: np.ndarray) -> np.ndarray:
    return calculate_dpred(np.asarray(pfact), time_points, kint, assignments)

# Main optimizer wrapper (the switch)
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
):
    if not use_torch:
        return minimize(
            cost_function, init_array,
            args=(dexp, time_points, assignments, harmonic_term, kint, weights),
            method="L-BFGS-B", bounds=bounds, tol=tol,
            options={"disp": False, "maxfun": 1_000_000_000, "maxiter": 1_000_000_000},
        )

    # PyTorch path
    # --- NEW, TUNED DEFAULTS FOR BETTER PERFORMANCE ---
    defaults = dict(
        n_outer=4000,
        L=15,
        lr=5e-4,
        gamma=1e-3,
        eta=5e-3,
        noise_scale=1.0,
        grad_clip_value=1.0,
        device="cpu",
    )
    if torch_opts:
        defaults.update(torch_opts)

    return fit_pfact_torch(
        init_array, dexp, time_points, assignments, kint, weights, bounds,
        harmonic_term, **defaults,
    )