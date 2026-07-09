"""
MD2Pfact - Protection Factors from a Molecular Dynamics Trajectory

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Calculates per-residue protection factors from a Molecular Dynamics
    trajectory using the Best-Vendruscolo model:

        < ln(P) > = beta_c * < N_c > + beta_h * < N_h >

    where N_c is the number of heavy atom contacts and N_h is the number
    of hydrogen bonds around each backbone amide, averaged over
    trajectory frames.

Usage:
    python MD2Pfact.py --pdb input.pdb --dcd input.dcd --out output_folder
                       [--bc beta_c --bh beta_h --step step --no-plot]

Inputs:
    --pdb: input PDB topology file.
    --dcd: input DCD trajectory file.
    --out: output filename prefix.
    --step: trajectory frame stride (default 100).
    --bc/--bh: heavy-contact/hydrogen-bond coefficients (defaults 0.35/2.00).
    --no-plot: suppress the summary plot.
    --json-output: emit results as JSON for GUI integration.

Outputs:
    <PDB>.seq            - derived protein sequence
    <out>_all.txt         - per-frame protection factors
    <out>_avg.txt         - per-residue mean and std protection factors
    Optional matplotlib plot of average ln(P) per residue.
"""

import os
import argparse
import time
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import MDAnalysis
from MDAnalysis.analysis.distances import distance_array
from Bio.SeqUtils import IUPACData
from typing import Tuple, List
import json

def contacts_smooth_function(dist: np.ndarray) -> np.ndarray:
    """Smooth sigmoid function for heavy atom contacts"""
    return 1 / (1 + np.exp(5 * (dist - 6.5)))

def hydrogen_bonds_smooth_function(dist: np.ndarray) -> np.ndarray:
    """Smooth sigmoid function for hydrogen bond distances"""
    return 1 / (1 + np.exp(10 * (dist - 2.4)))

def evaluate_pfact(Nc: float, Nh: float, A: float = 0.35, B: float = 2.00) -> float:
    return A * Nc + B * Nh

def calculate_pfact_from_trajectory(
    PDB: str,
    DCD: str,
    OUT: str,
    step: int = 100,
    bh: float = 2.00,
    bc: float = 0.35
) -> Tuple[List[int], np.ndarray, np.ndarray, np.ndarray]:
    """
    Calculate protection factors from a trajectory using the Best-Vendruscolo model.
    """
    u = MDAnalysis.Universe(PDB, DCD)
    chains = list(set(u.select_atoms("protein").segids))
    monomer = len(chains) == 1
    residues_data = sorted(set(u.select_atoms("protein").residues.resnums))
    sequence = u.select_atoms("protein").residues.resnames
    seq = "".join(IUPACData.protein_letters_3to1.get(res if res != "HSD" else "HIS", "X") for res in sequence)

    with open(PDB.replace(".pdb", ".seq"), 'w') as f:
        f.write(seq)

    pfact = []

    for ts in u.trajectory[::step]:
        pfact_t = []
        for chain in chains:
            for r in residues_data:
                try:
                    amide_nitrogen = u.select_atoms(f"protein and segid {chain} and name N and resid {r}")
                    exclude = u.select_atoms(
                        f"not resid {r} and not resid {r - 1} and not resid {r + 1} and "
                        f"not resid {r - 2} and not resid {r + 2}"
                    )
                    O_list = exclude.select_atoms("type O")
                    H_list = exclude.select_atoms("not type H")

                    dist_O = distance_array(amide_nitrogen, O_list)[0]
                    dist_H = distance_array(amide_nitrogen, H_list)[0]

                    Nc = np.sum(contacts_smooth_function(dist_H))
                    Nh = np.sum(hydrogen_bonds_smooth_function(dist_O))

                    pfact_t.append(evaluate_pfact(Nc, Nh, bc, bh))
                except Exception:
                    pfact_t.append(0.0)
        pfact.append(pfact_t)

    p_all = np.array(pfact)
    p_avg = np.mean(p_all, axis=0)
    p_std = np.std(p_all, axis=0)

    np.savetxt(f"{OUT}_all.txt", p_all, fmt="%.5e")

    if not monomer:
        residues_indices = list(range(len(residues_data) * len(chains)))
    else:
        residues_indices = [i for i in range(len(p_avg))]
    
    with open(f"{OUT}_avg.txt", 'w') as f:
        for i in range(len(residues_indices)):
            f.write(f"{residues_indices[i] + 1} {p_avg[i]:.4f} {p_std[i]:.4f}\n")
    
    return residues_indices, p_avg, p_std, p_all


def main():
    parser = argparse.ArgumentParser(description="Calculate ln(P) from MD trajectory.")
    parser.add_argument("--pdb", required=True, help="Input PDB file.")
    parser.add_argument("--dcd", required=True, help="Input DCD trajectory.")
    parser.add_argument("--out", required=True, help="Output filename prefix.")
    parser.add_argument("--step", type=int, default=100, help="Step size in trajectory frames.")
    parser.add_argument("--bc", type=float, default=0.35, help="Coefficient for heavy contacts.")
    parser.add_argument("--bh", type=float, default=2.00, help="Coefficient for hydrogen bonds.")
    parser.add_argument("--no-plot", action="store_true", help="Suppress final plot.")
    parser.add_argument("--json-output", action="store_true", help="Output results as a JSON string for GUI integration.")

    args = parser.parse_args()

    start = time.time()
    residues, p_avg, p_std, _ = calculate_pfact_from_trajectory(
        PDB=args.pdb, DCD=args.dcd, OUT=args.out,
        step=args.step, bh=args.bh, bc=args.bc
    )
    end = time.time()

    if args.json_output:
        output_data = {
            "residues": [int(r) for r in residues],
            "p_avg": p_avg.tolist(),
            "p_std": p_std.tolist(),
            "dcd_filename": os.path.basename(args.dcd)
        }
        print(json.dumps(output_data))
    else:
        print(f"Elapsed time: {end - start:.2f} s")
        if not args.no_plot:
            fig, ax = plt.subplots()
            ax.set_title(f"Protection Factors from {os.path.basename(args.dcd)}", fontsize=15)
            ax.errorbar(residues, p_avg, p_std, fmt='o-', color='black', capsize=2)
            ax.set_xlabel("Residue Index", fontsize=15)
            ax.set_ylabel("<ln(P)>", fontsize=15)
            ax.set_ylim(-1, 21)
            ax.xaxis.set_major_locator(MaxNLocator(integer=True))
            plt.tight_layout()
            plt.savefig(f"{args.out}_avg.png", dpi=300)
            print(f"Plot saved to {args.out}_avg.png")

if __name__ == '__main__':
    main()