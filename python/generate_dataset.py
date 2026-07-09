"""
Synthetic Dataset Generator for ExPfact Testing

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Generates a random synthetic dataset for exercising and testing the
    exPfact pipeline: a random protein sequence, ground-truth ln(P) values
    (random or fixed, NaN for prolines), and a peptide list (either
    randomly sampled or exhaustively overlapping at a fixed length).

Inputs:
    --length          protein sequence length (default: 100)
    --seed            random seed (optional)
    --peptide_length  generate overlapping peptides of a fixed length (optional)
    --fixed_lnp       fixed ln(p) value for all non-proline residues (optional)
    --min_len/--max_len  peptide length range for random mode
    --num_pep/--pep_ratio  exact peptide count or ratio of sequence length

Outputs:
    A timestamped output directory containing config.txt (generation
    settings), sequence.seq, a ground-truth ln(p) CSV, and a .ass peptide
    assignment file.
"""

import argparse
import os
import random
import numpy as np
import pandas as pd
from datetime import datetime

def generate_random_protein_sequence(length: int, seed: int = None) -> str:
    amino_acids = 'ACDEFGHIKLMNQRSPTVWY'
    if seed is not None:
        random.seed(seed)
    return ''.join(random.choice(amino_acids) for _ in range(length))

def assign_ln_p(sequence: str, seed: int = None, fixed_value: float = None) -> pd.DataFrame:
    """Assigns ln(p) values, either randomly or as a fixed value, with NaN for Prolines."""
    ln_p_values = np.full(len(sequence), np.nan)
    non_proline_mask = np.array([res != 'P' for res in sequence])

    if fixed_value is not None:
        ln_p_values[non_proline_mask] = fixed_value
    else:
        if seed is not None:
            np.random.seed(seed)
        num_non_prolines = np.sum(non_proline_mask)
        random_values = np.random.uniform(0, 20, num_non_prolines)
        ln_p_values[non_proline_mask] = random_values
    
    df = pd.DataFrame({'Residue': list(sequence), 'ln(p)': ln_p_values})
    df.index += 1 
    return df
    
def generate_random_peptides(sequence: str, num_peptides: int, min_length: int, max_length: int, seed: int = None) -> pd.DataFrame:
    """Generates a set of unique random peptides from the sequence."""
    if seed is not None:
        random.seed(seed)
    peptides = set()
    max_attempts = num_peptides * 100 
    attempts = 0
    while len(peptides) < num_peptides and attempts < max_attempts:
        start_idx = random.randint(1, len(sequence) - min_length + 1)
        max_possible_length = min(max_length, len(sequence) - start_idx + 1)
        if max_possible_length < min_length:
            attempts += 1
            continue
        length = random.randint(min_length, max_possible_length)
        end_idx = start_idx + length - 1
        peptide = sequence[start_idx - 1:end_idx]
        peptides.add((start_idx, end_idx, peptide))
        attempts += 1

    if len(peptides) < num_peptides:
        print(f"Warning: Only generated {len(peptides)} unique peptides out of the {num_peptides} requested.")

    df = pd.DataFrame(list(peptides), columns=['Start', 'End', 'Sequence'])
    df = df.sort_values(by=['Start', 'End']).reset_index(drop=True)
    df.index += 1 
    return df

def generate_overlapping_peptides(sequence: str, peptide_length: int) -> pd.DataFrame:
    """Generates all possible overlapping peptides of a given length from the sequence."""
    if len(sequence) < peptide_length:
        return pd.DataFrame(columns=['Start', 'End', 'Sequence'])
    
    data = [(i + 1, i + peptide_length, sequence[i:i+peptide_length]) for i in range(len(sequence) - peptide_length + 1)]
    df = pd.DataFrame(data, columns=['Start', 'End', 'Sequence'])
    df.index += 1
    return df

def main():
    parser = argparse.ArgumentParser(description="Generate a random dataset for ExPfact testing.")
    parser.add_argument("--length", type=int, default=100, help="Length of the protein sequence.")
    parser.add_argument("--seed", type=int, help="Random seed for reproducibility. (Optional)")
    parser.add_argument("--peptide_length", type=int, help="Generate overlapping peptides of a specific length. (Optional)")
    parser.add_argument("--fixed_lnp", type=float, help="Set a fixed ln(p) value for all non-proline residues. (Optional)")
    parser.add_argument("--min_len", type=int, default=5, help="Min peptide length for random mode.")
    parser.add_argument("--max_len", type=int, default=15, help="Max peptide length for random mode.")
    parser.add_argument("--num_pep", type=int, help="Exact number of peptides for random mode. (Optional)")
    parser.add_argument("--pep_ratio", type=float, help="Ratio/percentage of sequence length for peptide count (e.g., 0.7 for 70%%, 1.2 for 120%%). (Optional)")
    
    args = parser.parse_args()

    if not args.peptide_length:  
        if args.num_pep is not None and args.pep_ratio is not None:
            parser.error("Cannot specify both --num_pep and --pep_ratio. Please use only one.")
        elif args.num_pep is None and args.pep_ratio is None:
            args.num_pep = 100
            peptide_count_mode = "default"
        elif args.pep_ratio is not None:
            if args.pep_ratio <= 0:
                parser.error("--pep_ratio must be a positive number.")
            calculated_num_pep = int(args.pep_ratio * args.length)
            if calculated_num_pep < 1:
                parser.error(f"--pep_ratio {args.pep_ratio} results in {calculated_num_pep} peptides. Must be at least 1.")
            peptide_count_mode = "ratio"
            peptide_ratio_input = args.pep_ratio
            args.num_pep = calculated_num_pep
        else:
            if args.num_pep < 1:
                parser.error("--num_pep must be at least 1.")
            peptide_count_mode = "exact"

    generation_time = datetime.now()
    config = {
        "Generation Time": generation_time.strftime('%Y-%m-%d %H:%M:%S'),
        "Sequence Length": args.length,
        "Random Seed": args.seed if args.seed is not None else "None (random)",
    }
    
    if args.peptide_length:
        config["Peptide Generation Mode"] = "Overlapping"
        config["Peptide Length"] = args.peptide_length
    else:
        config["Peptide Generation Mode"] = "Random"
        config["Min Peptide Length"] = args.min_len
        config["Max Peptide Length"] = args.max_len
        if peptide_count_mode == "ratio":
            config["Peptide Count Mode"] = "Ratio/Percentage"
            config["Peptide Ratio Input"] = f"{peptide_ratio_input} ({peptide_ratio_input * 100:.1f}%)"
            config["Calculated Number of Peptides"] = args.num_pep
        elif peptide_count_mode == "exact":
            config["Peptide Count Mode"] = "Exact Count"
            config["Number of Peptides"] = args.num_pep
        else:  
            config["Peptide Count Mode"] = "Default"
            config["Number of Peptides"] = args.num_pep

    if args.fixed_lnp is not None:
        config["ln(p) Mode"] = "Fixed"
        config["Fixed ln(p) Value"] = args.fixed_lnp
    else:
        config["ln(p) Mode"] = "Random"

    sequence = generate_random_protein_sequence(config["Sequence Length"], args.seed)
    out_dir = f"random_dataset_{generation_time.strftime('%Y-%m-%d_%H-%M-%S')}"
    os.makedirs(out_dir, exist_ok=True)
    print(f"Generating dataset in directory: {os.path.abspath(out_dir)}")

    config_path = os.path.join(out_dir, 'config.txt')
    with open(config_path, 'w') as f:
        f.write("--- Data Generation Configuration ---\n")
        for key, value in config.items():
            f.write(f"{key}: {value}\n")
    
    with open(os.path.join(out_dir, 'sequence.seq'), 'w') as f:
        f.write(sequence)

    ln_p_df = assign_ln_p(sequence, args.seed, fixed_value=args.fixed_lnp)
    ln_p_df.to_csv(
        os.path.join(out_dir, 'ln_p_values.pfact'), 
        index=True, 
        header=False, 
        columns=['ln(p)'], 
        sep=' ',
        na_rep='nan'
    )

    if args.peptide_length:
        pep_df = generate_overlapping_peptides(sequence, args.peptide_length)
        # Ensure Start and End are integers in the .ass file
        pep_df['Start'] = pep_df['Start'].astype(int)
        pep_df['End'] = pep_df['End'].astype(int)
        pep_df.to_csv(os.path.join(out_dir, f'overlapping_peptides_len_{args.peptide_length}.ass'), index=True, header=False, sep=' ')
    else:
        pep_df = generate_random_peptides(
            sequence,
            args.num_pep,
            args.min_len,
            args.max_len,
            args.seed
        )
        # Ensure Start and End are integers in the .ass file
        pep_df['Start'] = pep_df['Start'].astype(int)
        pep_df['End'] = pep_df['End'].astype(int)
        pep_df.to_csv(os.path.join(out_dir, 'random_peptides.ass'), index=True, header=False, sep=' ')
        
    print("Dataset generation complete.")

if __name__ == '__main__':
    main()
