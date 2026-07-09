"""
Proteolytic Digestion Analyzer

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Backend script to analyze and compare proteolytic digestion efficiency.
    Computes sequence coverage, redundancy, peptide length distribution,
    and cleavage-site amino acid preferences for one or more peptide lists
    against a master protein sequence.

Inputs:
    --sequence  master protein sequence file (.seq or .fasta)
    --peptides  one or more peptide assignment files (.ass)

Outputs:
    A single JSON object printed to stdout, keyed by peptide-file basename,
    containing coverage data, redundancy data, length distribution,
    cleavage preferences/counts, and summary statistics.
"""

import argparse
import json
import numpy as np
from collections import Counter
import os

def read_sequence(seq_file: str) -> str:
    """Reads a protein sequence from a .seq or .fasta file, cleaning all whitespace."""
    with open(seq_file, 'r') as f:
        lines = f.readlines()
        if lines and lines[0].startswith('>'):
            full_sequence = "".join(line.strip() for line in lines[1:])
        else:
            full_sequence = "".join(line.strip() for line in lines)
        return "".join(full_sequence.split())

def read_assignments(assignment_file: str) -> list:
    """Reads peptide assignments from a .ass file into a list of tuples."""
    peptides = []
    with open(assignment_file, 'r') as f:
        for line in f:
            parts = line.strip().split()
            if len(parts) >= 3:
                try:
                    start, end = int(parts[1]), int(parts[2])
                    peptides.append((start, end))
                except (ValueError, IndexError):
                    continue
    return peptides

def analyze_peptides(sequence: str, peptides: list) -> dict:
    """Performs all analyses for a single peptide list."""
    
    seq_len = len(sequence)
    redundancy = np.zeros(seq_len, dtype=int)
    for start, end in peptides:
        if 1 <= start <= end <= seq_len:
            redundancy[start-1:end] += 1

    bins = {"1-5": 0, "6-10": 0, "11-15": 0, "16-20": 0, "21-25": 0, ">25": 0}
    lengths = []
    for start, end in peptides:
        length = end - start + 1
        lengths.append(length)
        if 1 <= length <= 5: bins["1-5"] += 1
        elif 6 <= length <= 10: bins["6-10"] += 1
        elif 11 <= length <= 15: bins["11-15"] += 1
        elif 16 <= length <= 20: bins["16-20"] += 1
        elif 21 <= length <= 25: bins["21-25"] += 1
        else: bins[">25"] += 1

    amino_acids = "ACDEFGHIKLMNPQRSTVWY"
    cleavage_counts = Counter()
    for start, end in peptides:
        if start > 1 and start <= seq_len:
            p1_residue = sequence[start - 2]
            if p1_residue in amino_acids:
                cleavage_counts[p1_residue] += 1
    
    total_cleavages = sum(cleavage_counts.values())
    cleavage_freq = {aa: (cleavage_counts.get(aa, 0) / total_cleavages if total_cleavages > 0 else 0) for aa in amino_acids}
    final_cleavage_counts = {aa: cleavage_counts.get(aa, 0) for aa in amino_acids}

    return {
        "coverage_data": peptides,
        "redundancy_data": redundancy.tolist(),
        "length_distribution": bins,
        "cleavage_preferences": cleavage_freq,
        "cleavage_counts": final_cleavage_counts,
        "statistics": {
            "peptide_count": len(peptides),
            "sequence_coverage_percent": (np.count_nonzero(redundancy) / seq_len) * 100 if seq_len > 0 else 0,
            "average_redundancy": np.mean(redundancy[redundancy > 0]) if np.any(redundancy > 0) else 0,
            "average_length": np.mean(lengths) if lengths else 0
        }
    }

def main():
    parser = argparse.ArgumentParser(description="Analyze proteolytic digestion against a protein sequence.")
    parser.add_argument("--sequence", required=True, help="Path to the master protein sequence file (.seq or .fasta).")
    parser.add_argument("--peptides", required=True, nargs='+', help="Path to one or more peptide assignment files (.ass).")
    args = parser.parse_args()

    try:
        sequence = read_sequence(args.sequence)
    except FileNotFoundError:
        print(json.dumps({"error": f"Sequence file not found: {args.sequence}"}))
        return

    all_results = {}
    for peptide_file in args.peptides:
        try:
            peptides = read_assignments(peptide_file)
            analysis_results = analyze_peptides(sequence, peptides)
            filename_key = os.path.basename(peptide_file)
            all_results[filename_key] = analysis_results
        except FileNotFoundError:
            all_results[os.path.basename(peptide_file)] = {"error": f"Peptide file not found: {peptide_file}"}
        except Exception as e:
            all_results[os.path.basename(peptide_file)] = {"error": f"An error occurred processing {peptide_file}: {str(e)}"}
    
    all_results["protein_sequence_length"] = len(sequence)
    all_results["protein_sequence"] = sequence

    print(json.dumps(all_results))

if __name__ == "__main__":
    main()