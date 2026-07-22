"""
Intrinsic Back-Exchange Rate (kback) Calculator for HDX-MS

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Computes intrinsic back-exchange rates (kback) for deuterated
    peptides/proteins in H2O under quench conditions, following the
    method of Bai et al. (1993), Connelly et al. (1993), and Nguyen
    et al. (2018). Provides both per-peptide and whole-sequence
    back-exchange rate calculations, including terminal corrections.

Inputs:
    Peptide/protein sequence, peptide assignment matrix, quench
    temperature (K), and quench pH.

Outputs:
    Return values only (kback arrays, in hr^-1, with -1 sentinels for
    prolines and the lost first amide) — this module performs no file I/O.
"""

from math import log10
import numpy as np
from typing import List, Tuple, Sequence
import constants_DH as cst


def calculate_kback_for_peptide(
    peptide_seq: str,
    quench_temp: float,
    quench_pH: float,
) -> np.ndarray:
    """
    Per-peptide intrinsic back-exchange rates (in H2O, quench conditions).

    Terminal corrections are applied locally: the N-terminal effect lands on
    local residue 2 and the C-terminal effect on the last residue of the
    peptide. The first residue of the peptide (i_j) is lost on digestion and
    is returned as -1. Prolines are returned as -1.

    Parameters
    ----------
    peptide_seq : str
        Subsequence of the peptide (one-letter codes), length N_j + 1.
    quench_temp : float
        Quench temperature in Kelvin (e.g. 273.15).
    quench_pH : float
        Quench pH (e.g. 2.5).

    Returns
    -------
    np.ndarray
        kback array of length len(peptide_seq) (hr^-1). -1 for the first
        amide and for prolines.
    """
    L = len(peptide_seq)
    kback = np.full(L, -1.0)
    res1 = ""
    for local_pos, res2 in enumerate(peptide_seq, start=1):
        if not res1:
            res1 = res2
            continue
        if res2 in {"P", "B"}:
            kback[local_pos - 1] = -1.0
        else:
            kback[local_pos - 1] = calculate_kback_per_residue(
                res1, res2, local_pos, L, quench_temp, quench_pH
            )
        res1 = res2
    return kback


def build_kback_matrix(
    seq: str,
    assignments: Sequence[Sequence[int]],
    quench_temp: float,
    quench_pH: float,
) -> np.ndarray:
    """
    Build the [n_peptides, n_residues] back-exchange-rate matrix.

    Each row holds the per-residue back-exchange rates for one peptide,
    with -1 outside the peptide window, at the first amide (i_j), and at
    prolines. The kernel in calc_dpred.pyx interprets any entry < 0 as
    "skip the BX factor".

    Parameters
    ----------
    seq : str
        Full protein sequence (one-letter codes).
    assignments : sequence of (idx, start_1based, end_1based)
        Peptide assignment matrix (same shape used elsewhere in the code).
    quench_temp : float
        Quench temperature in Kelvin.
    quench_pH : float
        Quench pH.

    Returns
    -------
    np.ndarray, shape (n_peptides, n_residues)
        Back-exchange rate matrix (hr^-1) with -1 sentinels.
    """
    n_pep = len(assignments)
    n_res = len(seq)
    kback = np.full((n_pep, n_res), -1.0, dtype=np.float64)
    for i, row in enumerate(assignments):
        start = int(row[1])
        end = int(row[2])
        peptide_seq = seq[start - 1:end]
        local = calculate_kback_for_peptide(peptide_seq, quench_temp, quench_pH)
        # Place local rates at global 0-based indices start-1 .. end-1.
        for local_idx in range(len(peptide_seq)):
            global_idx = start - 1 + local_idx
            kback[i, global_idx] = local[local_idx]
    return kback


def calculate_kback_for_sequence(
    first_residue: int,
    last_residue: int,
    seq: str,
    temperature: float,
    pH: float
) -> Tuple[np.ndarray, List[int]]:
    """
    Calculate intrinsic back-exchange rates (kback) for a sequence in H2O.

    Parameters
    ----------
    first_residue : int
        Index of the first residue in the sequence.
    last_residue : int
        Index of the last residue in the sequence.
    seq : str
        Amino acid sequence (one-letter code).
    temperature : float
        Temperature in Kelvin.
    pH : float
        Quench pH. Used as-is in the rate equations below -- no D2O/pD
        correction is applied internally. If your pH-meter reading needs
        correction, apply it before calling this function.

    Returns
    -------
    Tuple[np.ndarray, List[int]]
        kback : array of exchange rates (hr⁻¹), -1 for prolines.
        prolines : list of residue indices corresponding to prolines.
    """
    kback = np.full(last_residue, -1.0)
    prolines: List[int] = []

    res1 = ""
    for idx, res in enumerate(seq, start=1):
        if res1:
            if idx - first_residue == 0:
                kback[idx - 1] = -1
            elif res in {"P", "B"}:
                kback[idx - 1] = -1
                prolines.append(first_residue + idx - 1)
            else:
                kback[idx - 1] = calculate_kback_per_residue(
                    res1, res, idx, len(seq), temperature, pH
                )
        res1 = res

    return kback, prolines


def calculate_kback_per_residue(
    residue1: str,
    residue2: str,
    num: int,
    length: int,
    temperature: float,
    pH: float
) -> float:
    """
    Compute kback for a single residue pair.

    Parameters
    ----------
    residue1 : str
        Residue at position i-1.
    residue2 : str
        Residue at position i.
    num : int
        Position of the current residue.
    length : int
        Length of the full sequence.
    temperature : float
        Temperature in Kelvin.
    pH : float
        Quench pH. Used as-is -- no D2O/pD correction is applied
        internally. If your pH-meter reading needs correction, apply it
        before calling this function.

    Returns
    -------
    float
        Back-exchange rate for the residue (hr⁻¹).
    """
    lamb1 = acid(residue2, temperature, pH, "lamb")
    rho1 = acid(residue1, temperature, pH, "rho")

    if num == 2:
        rho1 += cst.rho_Nterm_acid
    elif num == length:
        lamb1 += cst.lamb_Cterm_acid

    Fa = 10**(lamb1 + rho1)

    lamb2 = base(residue2, temperature, pH, "lamb")
    rho2 = base(residue1, temperature, pH, "rho")

    if num == 2:
        rho2 += cst.rho_Nterm_base
    elif num == length:
        lamb2 += cst.lamb_Cterm_base

    Fb = 10**(lamb2 + rho2)

    # Convert from s⁻¹ to hr⁻¹ by multiplying with 3600
    kback = (
        Fa * cst.ka * cst.get_D(pH) * cst.get_Fta(temperature) * 3600 +
        Fb * cst.kb * cst.get_OD(pH) * cst.get_Ftb(temperature) * 3600 +
        Fb * cst.kw * cst.get_Ftw(temperature) * 3600
    )
    return kback


def acid(residue: str, temperature: float, pH: float, value: str) -> float:
    """
    Retrieve acid-catalyzed kinetic parameter for a residue.

    Parameters
    ----------
    residue : str
    temperature : float
    pH : float
    value : str
        Either "lamb" or "rho"

    Returns
    -------
    float
        Corresponding kinetic modifier
    """
    if residue == "H":
        pK = cst.get_pK_his(temperature)
        lamb = log10((10**(-0.80 - pH) + 10**(0.00 - pK)) / (10**(-pK) + 10**(-pH)))
        rho = log10((10**(-0.51 - pH) + 10**(0.00 - pK)) / (10**(-pK) + 10**(-pH)))
    elif residue == "D":
        pK = cst.get_pK_asp(temperature)
        lamb = log10((10**(-0.90 - pH) + 10**(0.90 - pK)) / (10**(-pK) + 10**(-pH)))
        rho = log10((10**(-0.12 - pH) + 10**(0.58 - pK)) / (10**(-pK) + 10**(-pH)))
    elif residue == "E":
        pK = cst.get_pK_glu(temperature)
        lamb = log10((10**(-0.60 - pH) + 10**(-0.90 - pK)) / (10**(-pK) + 10**(-pH)))
        rho = log10((10**(-0.27 - pH) + 10**(0.31 - pK)) / (10**(-pK) + 10**(-pH)))
    else:
        lamb, rho = cst.para[residue][:2]

    return lamb if value == "lamb" else rho


def base(residue: str, temperature: float, pH: float, value: str) -> float:
    """
    Retrieve base-catalyzed kinetic parameter for a residue.

    Parameters
    ----------
    residue : str
    temperature : float
    pH : float
    value : str
        Either "lamb" or "rho"

    Returns
    -------
    float
        Corresponding kinetic modifier
    """
    if residue == "H":
        pK = cst.get_pK_his(temperature)
        lamb = log10((10**(0.80 - pH) + 10**(-0.10 - pK)) / (10**(-pK) + 10**(-pH)))
        rho = log10((10**(0.83 - pH) + 10**(0.14 - pK)) / (10**(-pK) + 10**(-pH)))
    elif residue == "D":
        pK = cst.get_pK_asp(temperature)
        lamb = log10((10**(0.69 - pH) + 10**(0.10 - pK)) / (10**(-pK) + 10**(-pH)))
        rho = log10((10**(0.60 - pH) + 10**(-0.18 - pK)) / (10**(-pK) + 10**(-pH)))
    elif residue == "E":
        pK = cst.get_pK_glu(temperature)
        lamb = log10((10**(0.24 - pH) + 10**(-0.11 - pK)) / (10**(-pK) + 10**(-pH)))
        rho = log10((10**(0.39 - pH) + 10**(-0.15 - pK)) / (10**(-pK) + 10**(-pH)))
    else:
        lamb, rho = cst.para[residue][2:]

    return lamb if value == "lamb" else rho
