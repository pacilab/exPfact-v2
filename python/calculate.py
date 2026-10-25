"""
ExPfact Core Optimization Library

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Core calculation functions used by the exPfact fitting pipeline: the
    residual-mean-square cost function, the harmonic smoothness
    regularization term, random-search initialization, and the scipy-based
    protection-factor optimizer. Also includes the back-exchange correction
    (BX) fitting path (MaxD pre-fit, global-tau pre-fit, joint fit). Acts as
    an interface to the selected optimization backend.

Inputs:
    Predicted/experimental uptake arrays, time points, peptide assignments,
    intrinsic exchange rates (kint), regularization strength, and optimizer
    bounds/tolerances, supplied by callers such as exPfact.py.

Outputs:
    Fitted protection factor (and, when BX is enabled, back-exchange
    parameter) arrays, plus optimizer result objects; no files are written
    directly by this module.
"""

import numpy as np
from scipy import optimize
from typing import List, Dict, Tuple, Optional
from logger import log
from calc_dpred import calculate_dpred, calculate_dpred_bx, compute_max_uptake_bx

# Global constants for protection factor bounds
PFACT_LOWER_BOUND = 1e-5
PFACT_UPPER_BOUND = 20.0

# BX (tau) bounds, in hours
TAU_LOWER_BOUND = 1e-4
TAU_UPPER_BOUND = 10.0


def n_amides_per_peptide(kint, assignments, n_term_exclude: int = 1):
    """Exchangeable amides per peptide, counted exactly as the forward model does.

    Mirrors the loop in calc_dpred.compute_peptide_uptake: residues are counted
    from ``start + n_term_exclude - 1`` to ``end``, skipping anything the
    intrinsic rate marks non-exchangeable (prolines, and the N-terminal amide).
    This is the N_j of Eqs. (5) and (8), and is what converts a normalized
    uptake fraction back to daltons.
    """
    kint = np.asarray(kint, dtype=float)
    assignments = np.asarray(assignments)
    out = np.zeros(len(assignments), dtype=float)
    for i, ass in enumerate(assignments):
        start, end = int(ass[1]), int(ass[2])
        out[i] = sum(1 for j in range(start + n_term_exclude - 1, end)
                     if j < len(kint) and kint[j] >= 0)
    return out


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
        Weighted residual mean square. NaN when no valid observations
        exist: an empty dataset has no cost, not a perfect one, so a fit
        on it ends as a failed (non-finite) replicate.
    """
    valid_mask = ~np.isnan(dexp)
    n_valid = valid_mask.sum()
    if n_valid == 0:
        return float("nan")
    diff_sq = np.where(valid_mask, (dpred - dexp) ** 2, 0.0)
    if weights is not None:
        diff_sq *= weights
    return diff_sq.sum() / nj

def harmonic_score(params: List[float], k: float, n: Optional[int] = None) -> float:
    """
    Harmonic-smoothness penalty along the residue dimension only.

    Parameters
    ----------
    params : full parameter vector (may include tau block at the end).
    k      : regularization strength.
    n      : number of leading residue entries to penalize. If None, the
             full array is used (back-compatible with the non-BX path).
    """
    score = 0.0
    upper = len(params) if n is None else n
    for i in range(1, upper - 1):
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
    method: str = 'L-BFGS-B',
    n_term_exclude: int = 1,
):
    """
    Fit protection factors using the scipy backend.
    """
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


# ---------------------------------------------------------------------------
# Back-exchange correction (BX): MaxD pre-fit, global-tau pre-fit, joint fit
# ---------------------------------------------------------------------------

def solve_tau_maxd(
    maxd: np.ndarray,
    kback: np.ndarray,
    assignments: np.ndarray,
    n_term_exclude: int = 1,
    tau_lower: float = TAU_LOWER_BOUND,
    tau_upper: float = TAU_UPPER_BOUND,
    nan_default: str = "upper",
) -> np.ndarray:
    """
    Pre-fit tau per peptide from a MaxD sample by solving Eq. (8):
        D_exp_j(inf) = sum_i exp(-kback[j,i] * tau_j)

    Right-hand side is monotonically decreasing in tau, so a 1-D root finder
    converges in milliseconds per peptide.

    Parameters
    ----------
    maxd : (n_peptides,) measured uptake in Da of the MaxD (fully-deuterated) sample.
    kback : (n_peptides, n_residues) back-exchange rates, -1 sentinel outside window.
    assignments : (n_peptides, 3) peptide assignment matrix.
    n_term_exclude : N-terminal residues skipped per peptide (default 1).
    tau_lower, tau_upper : bracket for the root finder, in hours.
    nan_default : how to set tau when the MaxD value is NaN / non-positive.
        - "upper" (default): pin to tau_upper. Conservative for an explicit MaxD
          file (peptide likely back-exchanged fully).
        - "zero":  set to 0 (no BX assumed). Sensible for the last-timepoint
          fallback, where NaN just means "no measurement".

    Returns
    -------
    tau : (n_peptides,) effective back-exchange times in hours.
    """
    n_pep = len(assignments)
    tau = np.zeros(n_pep, dtype=np.float64)

    # Per-peptide N (number of exchangeable amides) is the value of the
    # RHS at tau=0, so we can read it off from compute_max_uptake_bx.
    zero_tau = np.zeros(n_pep)
    n_amides = compute_max_uptake_bx(kback, zero_tau, assignments.astype(np.int64), n_term_exclude)

    nan_pin = 0.0 if nan_default == "zero" else tau_upper

    for j in range(n_pep):
        target = float(maxd[j])
        N_j = float(n_amides[j])
        if N_j <= 0:
            tau[j] = 0.0
            log.warning(f"MaxD pre-fit: peptide {j+1} has 0 exchangeable amides; tau set to 0")
            continue
        if not np.isfinite(target) or target <= 0:
            log.warning(
                f"MaxD pre-fit: peptide {j+1} MaxD={target} not positive; "
                f"tau pinned to {nan_pin} (nan_default={nan_default!r})"
            )
            tau[j] = nan_pin
            continue
        if target >= N_j:
            # No measurable back-exchange (or noise-driven over-saturation): tau=0
            tau[j] = 0.0
            continue

        def f(t, j=j, target=target):
            arr = np.array([t])
            ass1 = assignments[j:j+1].astype(np.int64)
            kb1 = kback[j:j+1]
            return compute_max_uptake_bx(kb1, arr, ass1, n_term_exclude)[0] - target

        # f(tau_lower) > 0 (less BX -> higher uptake), f(tau_upper) < 0 typically
        f_lo = f(tau_lower)
        f_hi = f(tau_upper)
        if f_lo * f_hi > 0:
            # No sign change in the bracket: target is outside the achievable range.
            if f_lo < 0:
                tau[j] = tau_lower
            else:
                tau[j] = tau_upper
            log.warning(f"MaxD pre-fit: peptide {j+1} root not bracketed (f_lo={f_lo:.3g}, f_hi={f_hi:.3g}); tau pinned")
            continue
        try:
            tau[j] = optimize.brentq(f, tau_lower, tau_upper, xtol=1e-6, maxiter=200)
        except Exception as e:
            log.warning(f"MaxD pre-fit: peptide {j+1} Brent failed ({e}); tau pinned to upper bound")
            tau[j] = tau_upper

    return tau


def cost_function_bx_pfixed(
    lnP: np.ndarray,
    dexp: np.ndarray,
    time_points: np.ndarray,
    assignments: np.ndarray,
    harmonic_term: float,
    kint: np.ndarray,
    kback: np.ndarray,
    tau: np.ndarray,
    weights: Optional[np.ndarray],
    n_term_exclude: int,
) -> float:
    """Cost function with tau frozen (used by the MaxD path)."""
    dpred = calculate_dpred_bx(
        np.asarray(lnP), np.asarray(tau), time_points, kint, kback,
        assignments, n_term_exclude,
    )
    rms = calculate_rms(dpred, dexp, len(assignments), weights)
    if harmonic_term > 0.0:
        rms += harmonic_score(list(lnP), harmonic_term, n=len(lnP))
    return rms


def cost_function_bx_joint(
    params: np.ndarray,
    dexp: np.ndarray,
    time_points: np.ndarray,
    assignments: np.ndarray,
    harmonic_term: float,
    kint: np.ndarray,
    kback: np.ndarray,
    weights: Optional[np.ndarray],
    n_term_exclude: int,
    n_residues: int,
) -> float:
    """Cost function for joint fit of [lnP..., tau...]."""
    lnP = np.asarray(params[:n_residues])
    tau = np.asarray(params[n_residues:])
    dpred = calculate_dpred_bx(
        lnP, tau, time_points, kint, kback, assignments, n_term_exclude,
    )
    rms = calculate_rms(dpred, dexp, len(assignments), weights)
    if harmonic_term > 0.0:
        # Penalize only the residue block.
        rms += harmonic_score(list(params), harmonic_term, n=n_residues)
    return rms


def _cost_function_bx_globaltau(
    params: np.ndarray,
    dexp: np.ndarray,
    time_points: np.ndarray,
    assignments: np.ndarray,
    harmonic_term: float,
    kint: np.ndarray,
    kback: np.ndarray,
    weights: Optional[np.ndarray],
    n_term_exclude: int,
    n_residues: int,
) -> float:
    """Cost function with a single tau shared across all peptides.

    Parameter packing is [lnP_1...lnP_N, tau_global] (length n_residues+1).
    """
    n_pep = assignments.shape[0]
    lnP = np.asarray(params[:n_residues])
    tau = np.full(n_pep, params[n_residues], dtype=np.float64)
    dpred = calculate_dpred_bx(
        lnP, tau, time_points, kint, kback, assignments, n_term_exclude,
    )
    rms = calculate_rms(dpred, dexp, len(assignments), weights)
    if harmonic_term > 0.0:
        rms += harmonic_score(list(params), harmonic_term, n=n_residues)
    return rms


def fit_global_tau(
    init_lnP: np.ndarray,
    dexp: np.ndarray,
    time_points: np.ndarray,
    assignments: np.ndarray,
    kint: np.ndarray,
    kback: np.ndarray,
    bounds_lnP: List[Tuple[float, float]],
    weights: Optional[np.ndarray],
    *,
    tol: float = 1e-6,
    n_term_exclude: int = 1,
    method: str = "L-BFGS-B",
    tau_init: float = 0.05,
    tau_lower: float = TAU_LOWER_BOUND,
    tau_upper: float = TAU_UPPER_BOUND,
) -> Tuple[np.ndarray, float]:
    """
    Joint fit of [lnP..., tau_global] (single tau shared by all peptides).

    Used as a seed for the per-peptide joint fit.
    """
    n_residues = len(init_lnP)
    tau_init_clamped = float(np.clip(tau_init, tau_lower, tau_upper))
    x0 = np.concatenate([np.asarray(init_lnP, dtype=float), [tau_init_clamped]])
    bounds = list(bounds_lnP) + [(tau_lower, tau_upper)]
    res = optimize.minimize(
        fun=_cost_function_bx_globaltau, x0=x0,
        args=(dexp, time_points, assignments, 0.0, kint, kback, weights, n_term_exclude, n_residues),
        method=method, bounds=bounds,
        options={"ftol": tol, "maxiter": 200000, "maxfun": 200000},
    )
    return res.x[:n_residues], float(res.x[n_residues])


def fit_pfact_bx_maxd(
    init_array: np.ndarray,
    tau: np.ndarray,
    dexp: np.ndarray,
    time_points: np.ndarray,
    assignments: np.ndarray,
    harmonic_term: float,
    kint: np.ndarray,
    kback: np.ndarray,
    bounds: List[Tuple[float, float]],
    tol: float,
    weights: Optional[np.ndarray],
    *,
    method: str = "L-BFGS-B",
    n_term_exclude: int = 1,
):
    """Fit only lnP, with tau frozen (MaxD path)."""
    log.info(f"BX MaxD path: fitting {len(init_array)} lnP with tau frozen ({method})")
    if method == "trust-constr":
        options = {"xtol": tol, "gtol": tol, "verbose": 0, "maxiter": 1_000_000_000}
    elif method == "Powell":
        options = {"ftol": tol, "disp": False, "maxfev": 1_000_000_000, "maxiter": 1_000_000_000}
    else:
        options = {"ftol": tol, "disp": False, "maxfun": 1_000_000_000, "maxiter": 1_000_000_000}
    res = optimize.minimize(
        fun=cost_function_bx_pfixed, x0=init_array,
        args=(dexp, time_points, assignments, harmonic_term, kint, kback, tau, weights, n_term_exclude),
        method=method, bounds=bounds,
        options=options,
    )
    log.info(f"  BX MaxD optimization complete: {res.message} (Final cost: {res.fun:.6f})")
    return res


def fit_pfact_bx_joint(
    init_lnP: np.ndarray,
    init_tau: np.ndarray,
    dexp: np.ndarray,
    time_points: np.ndarray,
    assignments: np.ndarray,
    harmonic_term: float,
    kint: np.ndarray,
    kback: np.ndarray,
    bounds_lnP: List[Tuple[float, float]],
    tol: float,
    weights: Optional[np.ndarray],
    *,
    method: str = "L-BFGS-B",
    n_term_exclude: int = 1,
    tau_lower: float = TAU_LOWER_BOUND,
    tau_upper: float = TAU_UPPER_BOUND,
):
    """Joint fit of [lnP..., tau_j...]."""
    n_residues = len(init_lnP)
    n_pep = assignments.shape[0]
    x0 = np.concatenate([np.asarray(init_lnP, dtype=float), np.asarray(init_tau, dtype=float)])
    bounds = list(bounds_lnP) + [(tau_lower, tau_upper)] * n_pep
    log.info(f"BX joint path: fitting {n_residues} lnP + {n_pep} tau ({method})")
    if method == "trust-constr":
        options = {"xtol": tol, "gtol": tol, "verbose": 0, "maxiter": 1_000_000_000}
    elif method == "Powell":
        options = {"ftol": tol, "disp": False, "maxfev": 1_000_000_000, "maxiter": 1_000_000_000}
    else:
        options = {"ftol": tol, "disp": False, "maxfun": 1_000_000_000, "maxiter": 1_000_000_000}
    res = optimize.minimize(
        fun=cost_function_bx_joint, x0=x0,
        args=(dexp, time_points, assignments, harmonic_term, kint, kback, weights, n_term_exclude, n_residues),
        method=method, bounds=bounds,
        options=options,
    )
    log.info(f"  BX joint optimization complete: {res.message} (Final cost: {res.fun:.6f})")
    return res, n_residues