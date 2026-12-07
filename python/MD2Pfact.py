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
    <out>.pfact / <out>.seq  - mean ln(P) and sequence (one pair per chain,
                               <out>_<chain>.*, for multi-chain systems)
    <out>_all.txt         - per-frame protection factors
    <out>_avg.txt         - chain, PDB residue number, mean and std ln(P)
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

# Protonation and disulfide variants used by MD force fields (CHARMM, Amber)
MD_RESIDUE_ALIASES = {"HSD": "H", "HSE": "H", "HSP": "H", "HID": "H", "HIE": "H", "HIP": "H",
                      "CYX": "C", "CYM": "C", "ASH": "D", "GLH": "E", "LYN": "K", "HYP": "P"}


def _one_letter(resname: str):
    """One-letter code of a residue name, or None when it has none."""
    name = resname.upper()
    if name in MD_RESIDUE_ALIASES:
        return MD_RESIDUE_ALIASES[name]
    return IUPACData.protein_letters_3to1.get(name.capitalize())


def calculate_pfact_from_trajectory(
    PDB: str,
    DCD: str,
    OUT: str,
    step: int = 100,
    bh: float = 2.00,
    bc: float = 0.35
) -> Tuple[List[Tuple[str, int]], np.ndarray, np.ndarray, np.ndarray]:
    """
    Calculate protection factors from a trajectory using the Best-Vendruscolo model.

    Only protein atoms count as contacts or hydrogen-bond partners (water,
    ions and lipids are left out), and the five residues around the amide
    are excluded within its own chain only. Prolines and each chain's
    first residue have no amide hydrogen: they are reported as -1
    (non-exchangeable). A residue whose selection fails is NaN and counted
    in a warning, never a fabricated ln(P) = 0.

    Returns
    -------
    keys : list of (chain, PDB residue number), one per output row
    p_avg, p_std : per-residue mean and std of ln(P) over frames
    p_all : per-frame values [n_frames, n_rows]
    """
    u = MDAnalysis.Universe(PDB, DCD)
    protein = u.select_atoms("protein")
    chains = sorted(set(protein.segids))

    keys: List[Tuple[str, int]] = []
    resnames: List[str] = []
    for chain in chains:
        for res in protein.select_atoms(f"segid {chain}").residues:
            keys.append((chain, int(res.resnum)))
            resnames.append(res.resname)
    letters = [_one_letter(rn) for rn in resnames]
    unknown = sorted({rn for rn, l in zip(resnames, letters) if l is None})
    if unknown:
        raise ValueError(f"Residue name(s) with no one-letter code: {', '.join(unknown)}. "
                         f"Rename them in the PDB (e.g. to the standard amino acid) and rerun.")
    first_of_chain = {}
    for chain, r in keys:
        first_of_chain.setdefault(chain, r)
    non_exch = [rn in ("PRO", "HYP") or r == first_of_chain[c] for (c, r), rn in zip(keys, resnames)]

    pfact = []
    failed = set()
    for ts in u.trajectory[::step]:
        pfact_t = []
        for k, (chain, r) in enumerate(keys):
            if non_exch[k]:
                pfact_t.append(-1.0)
                continue
            try:
                amide_nitrogen = protein.select_atoms(f"segid {chain} and resid {r} and name N")
                if len(amide_nitrogen) != 1:
                    raise ValueError(f"{len(amide_nitrogen)} amide N atoms")
                amide_h = protein.select_atoms(f"segid {chain} and resid {r} and name H HN")
                if len(amide_h) != 1:
                    raise ValueError(f"{len(amide_h)} amide H atoms")
                exclude = protein.select_atoms(f"not (segid {chain} and resid {r - 2}:{r + 2})")
                O_list = exclude.select_atoms("type O")
                heavy = exclude.select_atoms("not type H")

                # H-bond distance is amide H to O (Best & Vendruscolo 2006), not N to O
                dist_OH = distance_array(amide_h.positions, O_list.positions)[0]
                dist_heavy = distance_array(amide_nitrogen.positions, heavy.positions)[0]

                Nc = np.sum(contacts_smooth_function(dist_heavy))
                Nh = np.sum(hydrogen_bonds_smooth_function(dist_OH))

                pfact_t.append(evaluate_pfact(Nc, Nh, bc, bh))
            except Exception:
                failed.add((chain, r))
                pfact_t.append(np.nan)
        pfact.append(pfact_t)

    if failed:
        shown = ", ".join(f"{c}:{r}" for c, r in sorted(failed)[:20])
        print(f"Warning: {len(failed)} residue(s) could not be evaluated and are left as NaN "
              f"(also in .pfact, so exPfact.py and pfact2dpred.py refuse the file until they are resolved): "
              f"{shown}{' ...' if len(failed) > 20 else ''}")

    p_all = np.array(pfact, dtype=float)
    p_avg = np.mean(p_all, axis=0)
    p_std = np.std(p_all, axis=0)

    out_dir = os.path.dirname(os.path.abspath(OUT))
    os.makedirs(out_dir, exist_ok=True)
    np.savetxt(f"{OUT}_all.txt", p_all, fmt="%.5e")

    with open(f"{OUT}_avg.txt", 'w') as f:
        f.write("# chain resnum lnP_mean lnP_std  (-1 = non-exchangeable, nan = failed)\n")
        for (chain, r), avg, std in zip(keys, p_avg, p_std):
            f.write(f"{chain or '-'} {r} {avg:.4f} {std:.4f}\n")

    # One .seq/.pfact pair per chain, numbered 1..n along that chain's sequence
    # (the ExPfact convention), so the profile feeds Pfact -> Dpred directly.
    multi = len(chains) > 1
    for chain in chains:
        rows = [k for k, (c, _) in enumerate(keys) if c == chain]
        stem = f"{OUT}_{chain}" if multi else OUT
        seq = "".join(letters[k] for k in rows)
        with open(f"{stem}.seq", "w") as f:
            f.write(seq)
        with open(f"{stem}.pfact", "w") as f:
            for pos, k in enumerate(rows, 1):
                # -1 marks non-exchangeable; a failed residue stays nan rather than
                # posing as non-exchangeable
                v = -1.0 if non_exch[k] else p_avg[k]
                f.write(f"{pos} {v:.4f}\n" if np.isfinite(v) else f"{pos} nan\n")
        print(f"Wrote {stem}.pfact and {stem}.seq ({len(rows)} residues, chain {chain or '-'})")

    return keys, p_avg, p_std, p_all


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
            "residues": [int(r) for _, r in residues],
            "chains": [c for c, _ in residues],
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
            x = np.arange(1, len(residues) + 1)
            ax.errorbar(x, p_avg, p_std, fmt='o-', color='black', capsize=2)
            ax.set_xlabel("Residue Index", fontsize=15)
            ax.set_ylabel("<ln(P)>", fontsize=15)
            ax.set_ylim(-1, 21)
            ax.xaxis.set_major_locator(MaxNLocator(integer=True))
            plt.tight_layout()
            plt.savefig(f"{args.out}_avg.png", dpi=300)
            print(f"Plot saved to {args.out}_avg.png")

if __name__ == '__main__':
    main()