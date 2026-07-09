"""
Peptide Coverage Map Generator

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Generates and saves two coverage maps for an HDX-MS peptide list: an
    amino-acid coverage plot showing how many peptides cover each residue,
    and a peptide coverage plot showing each peptide as a horizontal line
    spanning its start-end range along the protein sequence.

Inputs:
    sequence_file   .seq file with the protein sequence (positional)
    peptide_file    peptide assignment file, format "N start end peptide" (positional)
    --aa_out        output filename for the amino acid coverage plot (default: amino_acid_coverage.png)
    --pep_out       output filename for the peptide coverage plot (default: peptide_coverage.png)

Outputs:
    Two PNG plots (300 DPI) saved to the specified output filenames.
"""

import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np
import argparse
import os

def read_sequence(seq_file):
    """Reads a protein sequence from a .seq file."""
    with open(seq_file, 'r') as f:
        sequence = f.read().strip()
    return sequence

def read_peptides(peptide_file):
    """Reads peptides from a file and returns a list of dictionaries."""
    peptides = []
    with open(peptide_file, 'r') as f:
        for line in f:
            parts = line.strip().split()
            if len(parts) == 4:
                peptides.append({
                    'id': int(parts[0]),
                    'start': int(parts[1]),
                    'end': int(parts[2]),
                    'sequence': parts[3]
                })
    return peptides

def plot_amino_acid_coverage(sequence, peptides, sequence_file, output_filename):
    """
    Calculates and saves the amino acid coverage plot.

    The plot shows the number of times each amino acid in the sequence
    is covered by the provided peptides.
    """
    coverage = np.zeros(len(sequence))
    for peptide in peptides:
        # Adjust for 0-based indexing in the coverage array
        start_index = peptide['start'] - 1
        end_index = peptide['end']
        if start_index >= 0 and end_index <= len(sequence):
            coverage[start_index:end_index] += 1

    fig, ax = plt.subplots(figsize=(15, 6))
    ax.plot(range(1, len(sequence) + 1), coverage, color='b')
    ax.set_xlabel('Amino Acid Position')
    ax.set_ylabel('Number of Occurrences')
    ax.set_title(f'Amino Acid Coverage Map for {os.path.basename(sequence_file)}')
    ax.grid(True, linestyle='--', alpha=0.6)
    ax.set_xlim(0, len(sequence) + 1)
    ax.xaxis.set_major_locator(MaxNLocator(integer=True))
    ax.yaxis.set_major_locator(MaxNLocator(integer=True))

    # Save the figure to the specified file
    plt.savefig(output_filename, bbox_inches='tight', dpi=300)
    plt.close(fig) # Close the figure to free memory
    print(f"Amino acid coverage plot saved to: {output_filename}")


def plot_peptide_coverage(sequence, peptides, sequence_file, output_filename):
    """
    Saves the peptide coverage plot as horizontal lines.

    Each horizontal line represents a peptide, spanning from its start
    to its end position on the protein sequence. Peptide 1 is at the bottom.
    """
    fig, ax = plt.subplots(figsize=(15, 8))
    for peptide in peptides:
        # Using peptide 'id' for y-axis to keep original numbering
        ax.hlines(y=peptide['id'], xmin=peptide['start'], xmax=peptide['end'], linewidth=2)

    ax.set_xlabel('Amino Acid Position')
    ax.set_ylabel('Peptide Index')
    ax.set_title(f'Peptide Coverage Map for {os.path.basename(sequence_file)}')

    # Set y-ticks to match the peptide IDs if they are not too dense
    if len(peptides) <= 50:
         ax.set_yticks([p['id'] for p in peptides])

    ax.set_ylim(0, max(p['id'] for p in peptides) + 1)
    ax.set_xlim(0, len(sequence) + 1)
    ax.grid(True, axis='x', linestyle='--', alpha=0.6)
    ax.xaxis.set_major_locator(MaxNLocator(integer=True))
    ax.yaxis.set_major_locator(MaxNLocator(integer=True))

    # By default, matplotlib places y=1 at the bottom, so no inversion is needed.

    # Save the figure to the specified file
    plt.savefig(output_filename, bbox_inches='tight', dpi=300)
    plt.close(fig) # Close the figure to free memory
    print(f"Peptide coverage plot saved to: {output_filename}")


if __name__ == '__main__':
    # --- Set up the argument parser ---
    parser = argparse.ArgumentParser(
        description='Generate and save amino acid and peptide coverage maps.',
        formatter_class=argparse.RawTextHelpFormatter # For better help text formatting
    )
    # --- Required Arguments ---
    parser.add_argument('sequence_file', type=str, help='The path to the .seq file containing the protein sequence.')
    parser.add_argument('peptide_file', type=str, help='The path to the text file containing the peptide data.\nFormat: N start end peptide')
    
    # --- Optional Arguments ---
    parser.add_argument('--aa_out', type=str, default='amino_acid_coverage.png', help='Output filename for the amino acid coverage plot.\n(default: amino_acid_coverage.png)')
    parser.add_argument('--pep_out', type=str, default='peptide_coverage.png', help='Output filename for the peptide coverage plot.\n(default: peptide_coverage.png)')
    
    args = parser.parse_args()

    # --- Use the parsed arguments ---
    try:
        protein_sequence = read_sequence(args.sequence_file)
        peptide_data = read_peptides(args.peptide_file)

        print(f"Successfully read sequence from '{args.sequence_file}' (Length: {len(protein_sequence)})")
        print(f"Successfully read {len(peptide_data)} peptides from '{args.peptide_file}'")

        # Generate and save the plots
        print("\nGenerating plots...")
        plot_amino_acid_coverage(protein_sequence, peptide_data, args.sequence_file, args.aa_out)
        plot_peptide_coverage(protein_sequence, peptide_data, args.sequence_file, args.pep_out)
        print("\nDone.")

    except FileNotFoundError as e:
        print(f"Error: File not found - {e}. Please check the file paths.")
    except Exception as e:
        print(f"An error occurred: {e}")