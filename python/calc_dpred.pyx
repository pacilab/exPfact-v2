# cython: boundscheck=False, wraparound=False, cdivision=True

from math import exp
import numpy as np
cimport numpy as cnp

# Ensure numpy memory views are declared properly
ctypedef cnp.double_t DTYPE_t
ctypedef cnp.int64_t ITYPE_t


def get_residue_rates(cnp.ndarray[DTYPE_t, ndim=1] kint,
                      cnp.ndarray[DTYPE_t, ndim=1] lnP) -> cnp.ndarray:
    """
    Calculate exchange rate per residue as kint / exp(P)
    - If kint[i] == -1, that residue is skipped (e.g., Prolines)

    Parameters
    ----------
    kint : array of intrinsic exchange rates
    lnP  : array of log protection factors

    Returns
    -------
    rates : array of actual exchange rates per residue
    """
    cdef int n_residues = kint.shape[0]
    cdef cnp.ndarray[DTYPE_t, ndim=1] rates = np.zeros(n_residues)

    cdef int i
    for i in range(n_residues):
        if kint[i] == -1:
            rates[i] = -1.0
        else:
            rates[i] = kint[i] / (exp(lnP[i]) + 1) 

    return rates


def compute_peptide_uptake(cnp.ndarray[DTYPE_t, ndim=1] residue_rates,
                           cnp.ndarray[ITYPE_t, ndim=2] assignments,
                           cnp.ndarray[DTYPE_t, ndim=1] time_points,
                           int n_term_exclude=1,
                           bint normalize=1) -> cnp.ndarray:
    """
    Calculate deuterium uptake for each peptide at each time point.

    Parameters
    ----------
    residue_rates : array of per-residue exchange rates
    assignments    : [n_fragments x 3] array with [index, start, end] per peptide
    time_points    : exposure times in hours (or seconds)
    n_term_exclude : number of N-terminal residues to exclude (default=1)
    normalize      : if 1 (default), return fractional uptake in [0, 1] by
                     dividing by the number of exchangeable amides N_j; if 0,
                     return absolute uptake in daltons. The absolute form is
                     Eq. (7) with tau = 0, i.e. no back-exchange loss, and is
                     the form to use when fitting unnormalized (raw Da) data
                     without back-exchange correction.

    Returns
    -------
    dpred : 2D array of predicted uptake [n_peptides x n_timepoints],
            fractional if normalize else absolute (Da)
    """
    cdef int n_peptides = assignments.shape[0]
    cdef int n_times = time_points.shape[0]

    cdef cnp.ndarray[DTYPE_t, ndim=2] dpred = np.zeros((n_peptides, n_times))
    cdef cnp.ndarray[DTYPE_t, ndim=1] n_amides = np.zeros(n_peptides)

    cdef int i, j, k, start, end

    # Count exchangeable amides for each peptide
    for i in range(n_peptides):
        start = assignments[i, 1]
        end = assignments[i, 2]
        for j in range(start + n_term_exclude - 1, end):
            if residue_rates[j] >= 0:
                n_amides[i] += 1

    # Compute uptake for each peptide/time
    for i in range(n_peptides):
        start = assignments[i, 1]
        end = assignments[i, 2]
        for k in range(n_times):
            for j in range(start + n_term_exclude - 1, end):
                if residue_rates[j] >= 0:
                    dpred[i, k] += exp(-residue_rates[j] * time_points[k])
            dpred[i, k] = n_amides[i] - dpred[i, k]
            if normalize:
                dpred[i, k] = dpred[i, k] / n_amides[i]

    return dpred


def calculate_dpred(cnp.ndarray[DTYPE_t, ndim=1] lnP,
                    cnp.ndarray[DTYPE_t, ndim=1] time_points,
                    cnp.ndarray[DTYPE_t, ndim=1] kint,
                    cnp.ndarray[ITYPE_t, ndim=2] assignments,
                    int n_term_exclude=1,
                    bint normalize=1) -> cnp.ndarray:
    """
    Main function to compute predicted uptake matrix.

    Parameters
    ----------
    lnP         : natural log protection factors
    time_points : array of exposure times
    kint        : intrinsic exchange rates
    assignments : peptide fragment assignment matrix
    n_term_exclude : number of N-terminal residues to exclude (default=1)
    normalize   : 1 (default) for fractional uptake, 0 for absolute (Da)

    Returns
    -------
    dpred : predicted D-uptake per peptide per time point
    """
    cdef cnp.ndarray[DTYPE_t, ndim=1] rates = get_residue_rates(kint, lnP)
    cdef cnp.ndarray[DTYPE_t, ndim=2] dpred = compute_peptide_uptake(rates, assignments, time_points, n_term_exclude, normalize)
    return dpred


def compute_peptide_uptake_bx(cnp.ndarray[DTYPE_t, ndim=1] residue_rates,
                              cnp.ndarray[DTYPE_t, ndim=2] kback,
                              cnp.ndarray[DTYPE_t, ndim=1] tau,
                              cnp.ndarray[ITYPE_t, ndim=2] assignments,
                              cnp.ndarray[DTYPE_t, ndim=1] time_points,
                              int n_term_exclude=1) -> cnp.ndarray:
    """
    Absolute uptake (Da) per peptide per time point, with back-exchange.

    Implements Eq. (7) of exPfact 2.0:
        D_hat_j(t) = sum_i (1 - exp(-r_i * t)) * exp(-kback[j,i] * tau_j)

    Residues with kint == -1 (proline / non-exchangeable) or kback < 0
    (outside the peptide window, proline, or first amide) are skipped.

    Parameters
    ----------
    residue_rates : per-residue forward exchange rates (kint / (1+P)),
                    with -1 sentinels at non-exchangeable positions.
    kback         : [n_peptides, n_residues] back-exchange rates (hr^-1),
                    -1 outside the peptide window or at non-exchangeable positions.
    tau           : [n_peptides] effective back-exchange times (hr).
    assignments   : [n_peptides, 3] [idx, start_1based, end_1based].
    time_points   : exposure times (same units as 1/r and 1/kback).
    n_term_exclude: number of N-terminal residues to skip per peptide (default 1).

    Returns
    -------
    dpred : [n_peptides, n_times] absolute uptake (Da).
    """
    cdef int n_peptides = assignments.shape[0]
    cdef int n_times = time_points.shape[0]
    cdef cnp.ndarray[DTYPE_t, ndim=2] dpred = np.zeros((n_peptides, n_times))

    cdef int i, j, k, start, end
    cdef double d_ij, r, kb, t, bx_factor

    for i in range(n_peptides):
        start = assignments[i, 1]
        end = assignments[i, 2]
        for k in range(n_times):
            t = time_points[k]
            for j in range(start + n_term_exclude - 1, end):
                r = residue_rates[j]
                if r < 0:
                    continue
                kb = kback[i, j]
                if kb < 0:
                    continue
                d_ij = 1.0 - exp(-r * t)
                bx_factor = exp(-kb * tau[i])
                dpred[i, k] += d_ij * bx_factor
    return dpred


def calculate_dpred_bx(cnp.ndarray[DTYPE_t, ndim=1] lnP,
                       cnp.ndarray[DTYPE_t, ndim=1] tau,
                       cnp.ndarray[DTYPE_t, ndim=1] time_points,
                       cnp.ndarray[DTYPE_t, ndim=1] kint,
                       cnp.ndarray[DTYPE_t, ndim=2] kback,
                       cnp.ndarray[ITYPE_t, ndim=2] assignments,
                       int n_term_exclude=1) -> cnp.ndarray:
    """
    Forward model with back-exchange correction (absolute uptake, Da).

    Parameters
    ----------
    lnP            : natural log protection factors (length n_residues).
    tau            : per-peptide effective back-exchange times (length n_peptides).
    time_points    : array of exposure times.
    kint           : intrinsic forward exchange rates (length n_residues).
    kback          : [n_peptides, n_residues] back-exchange rates (hr^-1).
    assignments    : peptide assignment matrix.
    n_term_exclude : number of N-terminal residues to skip per peptide (default 1).

    Returns
    -------
    dpred : [n_peptides, n_times] absolute uptake (Da).
    """
    cdef cnp.ndarray[DTYPE_t, ndim=1] rates = get_residue_rates(kint, lnP)
    cdef cnp.ndarray[DTYPE_t, ndim=2] dpred = compute_peptide_uptake_bx(
        rates, kback, tau, assignments, time_points, n_term_exclude
    )
    return dpred


def compute_max_uptake_bx(cnp.ndarray[DTYPE_t, ndim=2] kback,
                          cnp.ndarray[DTYPE_t, ndim=1] tau,
                          cnp.ndarray[ITYPE_t, ndim=2] assignments,
                          int n_term_exclude=1) -> cnp.ndarray:
    """
    Predicted maximum uptake per peptide (Eq. 8) for a given tau vector:
        D_max_j = sum_i exp(-kback[j,i] * tau_j)
    Used by the MaxD pre-fit (Brent root finder).
    """
    cdef int n_peptides = assignments.shape[0]
    cdef cnp.ndarray[DTYPE_t, ndim=1] out = np.zeros(n_peptides)
    cdef int i, j, start, end
    cdef double kb
    for i in range(n_peptides):
        start = assignments[i, 1]
        end = assignments[i, 2]
        for j in range(start + n_term_exclude - 1, end):
            kb = kback[i, j]
            if kb < 0:
                continue
            out[i] += exp(-kb * tau[i])
    return out
