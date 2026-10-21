"""
Protection Factor to Deuterium Uptake Prediction

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Calculates predicted deuterium uptake (Dpred) from protection
    factors (ln P) and intrinsic exchange rates (kint/kback), for each
    peptide at each labeling time point. Supports generating multiple
    noisy replicates, absolute vs. normalized (0-1) output, and optional
    back-exchange correction via a per-peptide effective back-exchange
    time (.tau file).

Inputs:
    --ass: peptide assignment file.
    --pfact: protection factor (.pfact) file.
    --times: labeling time points file.
    --temp/--pH: labeling temperature (K) and pH.
    --seq: protein sequence file.
    --nrep/--eps: number of replicates and Gaussian noise std.
    --n-term-exclude: N-terminal residues excluded per peptide.
    --absolute: output absolute (Da) instead of normalized uptake.
    --tau: optional per-peptide back-exchange time file.
    --quench-ph/--quench-temp: quench conditions for kback.

Outputs:
    <out>.Dpred file(s) - predicted deuterium uptake per peptide/time
    point (one per replicate), plus a combined-replicates file when
    nrep > 1.
"""

import os
import argparse
import numpy as np
from typing import Dict, List, Optional

from calc_dpred import calculate_dpred, calculate_dpred_bx
from kint import calculate_kint_for_sequence
from kback import build_kback_matrix
from read import read_assignments, read_pfact, read_seq, read_time_points
from write import write_dpred, write_combined_replicates
from logger import log


def read_tau(tau_file: str) -> np.ndarray:
    """Read a .tau file (idx tau per line) and return the tau values."""
    vals: List[float] = []
    with open(tau_file, "r") as f:
        for raw in f:
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) == 1:
                vals.append(float(parts[0]))
            else:
                vals.append(float(parts[1]))
    return np.asarray(vals, dtype=float)


def calculate_n_amides(assignments: np.ndarray, kint: np.ndarray, n_term_exclude: int = 1) -> np.ndarray:
    """
    Calculate the number of exchangeable amide hydrogens for each peptide.

    Parameters
    ----------
    assignments : np.ndarray
        Peptide assignment matrix [n_peptides x 3] with [index, start, end].
    kint : np.ndarray
        Intrinsic exchange rates per residue (kint = -1 for non-exchangeable).
    n_term_exclude : int
        Number of N-terminal residues to exclude from each peptide (default=1).

    Returns
    -------
    np.ndarray
        Array of exchangeable amide counts per peptide.
    """
    n_amides = []
    for ass in assignments:
        start = int(ass[1])
        end = int(ass[2])
        count = 0
        for j in range(start + n_term_exclude - 1, end):
            if j < len(kint) and kint[j] >= 0:  # Exchangeable (not proline, etc.)
                count += 1
        n_amides.append(count)
    return np.array(n_amides, dtype=float)


def run_pfact2dpred(
    base: str = ".",
    ass_file: str = "",
    pfact_file: str = "",
    times_file: str = "",
    temp: float = 298.15,
    pH: float = 7.0,
    seq_file: str = "",
    out: Optional[str] = None,
    nrep: int = 1,
    eps: float = 0.0,
    n_term_exclude: int = 1,
    absolute: bool = False,
    tau_file: Optional[str] = None,
    quench_pH: float = 2.5,
    quench_temp: float = 273.15,
) -> None:
    """
    Run the protection factor to deuterium uptake prediction process.

    Parameters
    ----------
    base : str
        Base directory where files are located.
    ass_file : str
        Assignment file path.
    pfact_file : str
        Path to the protection factor file.
    times_file : str
        Path to file with labeling times.
    temp : float
        Temperature in Kelvin.
    pH : float
        pH of the solution.
    seq_file : str
        File with amino acid sequence.
    out : str
        Output prefix (without extension).
    nrep : int
        Number of replicates to generate.
    eps : float
        Standard deviation of Gaussian noise to add (0 disables).
    n_term_exclude : int
        Number of N-terminal residues to exclude from each peptide (default=1).
    absolute : bool
        If True, output absolute deuterium counts instead of normalized (0-1) values (default=False).
    """
    log.info("Running pfact2dpred")
    if absolute:
        log.info("Output mode: absolute deuterium counts (Da) - the model's native scale")
    else:
        log.info("Output mode: normalized (0-1) fractional uptake")

    # Read input files
    pfact = read_pfact(pfact_file)
    assignments = read_assignments(ass_file)
    sequence = read_seq(seq_file)
    times = read_time_points(times_file)
    res1, resn = 1, len(sequence)

    kint, prolines = calculate_kint_for_sequence(
        res1, resn, sequence, temp, pH
    )

    # BX-correction path: requires a .tau file and quench conditions; output is absolute Da.
    bx_on = tau_file is not None
    if bx_on:
        log.info(f"BX path: tau file = {tau_file}, quench pH = {quench_pH}, T = {quench_temp} K")
        tau = read_tau(tau_file)
        if len(tau) != len(assignments):
            raise ValueError(
                f"tau length ({len(tau)}) does not match number of peptides ({len(assignments)})."
            )
        kback = build_kback_matrix(sequence, assignments, quench_temp, quench_pH)

    # The forward model returns absolute uptake (Da). n_amides is therefore
    # needed only to divide it back down when fractional output is requested.
    n_amides = None
    if not absolute and not bx_on:
        n_amides = calculate_n_amides(assignments, kint, n_term_exclude)
        log.info(f"Calculated exchangeable amides: min={n_amides.min():.0f}, max={n_amides.max():.0f}, mean={n_amides.mean():.1f}")

    outfiles: List[str] = []
    for i in range(1, nrep + 1):
        outfile = f"{out}{i}" if nrep > 1 else out
        if bx_on:
            dpred = calculate_dpred_bx(
                np.asarray(pfact, dtype=float),
                np.asarray(tau, dtype=float),
                times, kint, kback, assignments, n_term_exclude,
            )
        else:
            dpred = calculate_dpred(pfact, times, kint, assignments, n_term_exclude)
            if not absolute and n_amides is not None:
                # model output is already in Da; divide for 0-1 output
                with np.errstate(divide="ignore", invalid="ignore"):
                    dpred = np.where(n_amides[:, np.newaxis] > 0,
                                     dpred / n_amides[:, np.newaxis], 0.0)

        write_dpred(outfile, dpred, times, eps)
        outfiles.append(f"{outfile}.Dpred")

    if nrep > 1:
        write_combined_replicates(outfiles, out=out)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(
        description="Predict D-uptake from protection factors and assignments."
    )

    parser.add_argument("--base", type=str, default=".")
    parser.add_argument("--ass", required=True)
    parser.add_argument("--pfact", required=True)
    parser.add_argument("--times", required=True)
    parser.add_argument("--temp", required=True, type=float)
    parser.add_argument("--pH", required=True, type=float, help="pH of the labeling buffer. Used as-is (no D2O/pD correction applied internally) -- if your pH-meter reading needs correction (e.g. pD = pH_read + 0.4), apply it before passing this value.")
    parser.add_argument("--seq", required=True)
    parser.add_argument("--out", required=False, default="dpred")
    parser.add_argument("--nrep", type=int, default=1)
    parser.add_argument("--eps", type=float, default=0.0)
    parser.add_argument("--n-term-exclude", type=int, default=1, help="Number of N-terminal residues to exclude from each peptide (default=1)")
    parser.add_argument("--absolute", action="store_true", help="Output absolute deuterium counts instead of normalized (0-1) fractional uptake")
    parser.add_argument("--tau", type=str, default=None, help="Path to a .tau file (per-peptide effective back-exchange times). When set, the forward model uses Eq. (7) and outputs absolute uptake (Da).")
    parser.add_argument("--quench-ph", type=float, default=2.5, help="Quench pH for k_back (default: 2.5).")
    parser.add_argument("--quench-temp", type=float, default=273.15, help="Quench temperature in Kelvin (default: 273.15).")

    args = parser.parse_args()

    run_pfact2dpred(
        base=args.base,
        ass_file=args.ass,
        pfact_file=args.pfact,
        times_file=args.times,
        temp=args.temp,
        pH=args.pH,
        seq_file=args.seq,
        out=args.out,
        nrep=args.nrep,
        eps=args.eps,
        n_term_exclude=getattr(args, 'n_term_exclude', 1),
        absolute=args.absolute,
        tau_file=args.tau,
        quench_pH=args.quench_ph,
        quench_temp=args.quench_temp,
    )
