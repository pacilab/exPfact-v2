#!/usr/bin/env python3
"""
Verify CSV total costs can be reconstructed from .diff files

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Checks the mathematical relationship
    total_cost = mean(.diff values) x num_timepoints
    by loading all .diff files and the aggregate CSV file from the
    thousand_rep results directory, recomputing the total cost from each
    .diff file, and comparing it against the corresponding CSV value.

Inputs:
    results/1ubq_FDS/Ubiquitin_UBQ15N.dexp (for the timepoint count), all
    *.diff files under results/1ubq_FDS/thousand_rep/, and
    1ubq_FDS_all_scores.csv in that same directory.

Outputs:
    A printed comparison table of calculated vs. CSV costs per replicate, a
    mismatch summary, and a formula verification example. Exits with status
    0 if all costs match within tolerance, 1 otherwise.
"""

import numpy as np
import pandas as pd
from pathlib import Path
import sys


def load_diff_file(diff_path: Path) -> np.ndarray:
    """Load a .diff file and return the cost values (second column)."""
    data = np.loadtxt(diff_path)
    return data[:, 1]  # Second column contains the costs


def load_dexp_file(dexp_path: Path) -> int:
    """Load a .dexp file and return the number of timepoints."""
    data = np.loadtxt(dexp_path)
    return data.shape[0]


def extract_replicate_number(filename: str) -> int:
    """Extract replicate number from filename like '1ubq_FDS100.diff' -> 100."""
    # Remove extension and get the number at the end
    stem = Path(filename).stem
    # Find where digits start at the end
    i = len(stem) - 1
    while i >= 0 and stem[i].isdigit():
        i -= 1
    return int(stem[i + 1:])


def main():
    # Paths
    base_dir = Path(__file__).parent.parent / "results" / "1ubq_FDS"
    thousand_rep_dir = base_dir / "thousand_rep"
    dexp_path = base_dir / "Ubiquitin_UBQ15N.dexp"
    csv_path = thousand_rep_dir / "1ubq_FDS_all_scores.csv"

    # Verify paths exist
    if not thousand_rep_dir.exists():
        print(f"ERROR: Directory not found: {thousand_rep_dir}")
        sys.exit(1)
    if not dexp_path.exists():
        print(f"ERROR: .dexp file not found: {dexp_path}")
        sys.exit(1)
    if not csv_path.exists():
        print(f"ERROR: CSV file not found: {csv_path}")
        sys.exit(1)

    # Load number of timepoints from .dexp file
    num_timepoints = load_dexp_file(dexp_path)
    print(f"Number of timepoints from .dexp file: {num_timepoints}")

    # Load CSV file
    csv_df = pd.read_csv(csv_path)
    print(f"CSV file loaded: {len(csv_df)} replicates")
    print(f"CSV columns: {csv_df.columns.tolist()}")

    # Get all .diff files
    diff_files = sorted(thousand_rep_dir.glob("*.diff"))
    print(f"Found {len(diff_files)} .diff files")

    # Calculate total cost from each .diff file
    calculated_costs = {}
    for diff_file in diff_files:
        rep_num = extract_replicate_number(diff_file.name)
        diff_values = load_diff_file(diff_file)

        # Formula: total_cost = mean(.diff) × num_timepoints
        total_cost = np.mean(diff_values) * num_timepoints
        calculated_costs[rep_num] = total_cost

    # Compare with CSV values
    print("\n" + "=" * 70)
    print("COMPARISON: Calculated from .diff vs CSV file")
    print("=" * 70)

    # Use 'Cost_no_harm' column (or 'Cost_with_harm' - they appear to be the same)
    cost_column = 'Cost_no_harm'

    errors = []
    matches = 0
    tolerance = 1e-10  # Floating point tolerance

    print(f"\n{'Replicate':<12} {'From .diff':<20} {'From CSV':<20} {'Difference':<15} {'Match?'}")
    print("-" * 70)

    # Show first 10 and last 5 for brevity
    replicates_to_show = list(range(1, 11)) + list(range(996, 1001))

    for idx, row in csv_df.iterrows():
        rep_num = int(row['Replicate'])
        csv_cost = row[cost_column]

        if rep_num in calculated_costs:
            calc_cost = calculated_costs[rep_num]
            diff = abs(calc_cost - csv_cost)
            is_match = diff < tolerance

            if is_match:
                matches += 1
            else:
                errors.append((rep_num, calc_cost, csv_cost, diff))

            # Print selected replicates
            if rep_num in replicates_to_show:
                match_str = "✓" if is_match else "✗"
                print(f"{rep_num:<12} {calc_cost:<20.15f} {csv_cost:<20.15f} {diff:<15.2e} {match_str}")
        else:
            print(f"{rep_num:<12} {'NOT FOUND':<20} {csv_cost:<20.15f}")

    if len(csv_df) > 15:
        print(f"... ({len(csv_df) - 15} rows not shown) ...")

    # Summary
    print("\n" + "=" * 70)
    print("SUMMARY")
    print("=" * 70)
    print(f"Total replicates in CSV:     {len(csv_df)}")
    print(f"Total .diff files found:     {len(diff_files)}")
    print(f"Matching costs (tol={tolerance}): {matches}/{len(csv_df)}")

    if errors:
        print(f"\nMismatches found: {len(errors)}")
        print("\nFirst 5 mismatches:")
        for rep, calc, csv, diff in errors[:5]:
            print(f"  Replicate {rep}: calculated={calc:.15f}, csv={csv:.15f}, diff={diff:.2e}")
    else:
        print("\n✓ ALL COSTS MATCH! CSV can be perfectly reconstructed from .diff files.")

    # Verify the formula
    print("\n" + "=" * 70)
    print("FORMULA VERIFICATION")
    print("=" * 70)
    print(f"Formula: total_cost = mean(.diff values) × num_timepoints")
    print(f"         total_cost = mean(.diff values) × {num_timepoints}")

    # Show example calculation for first replicate
    first_diff = diff_files[0]
    first_rep = extract_replicate_number(first_diff.name)
    first_diff_values = load_diff_file(first_diff)
    first_csv_cost = csv_df[csv_df['Replicate'] == first_rep][cost_column].values[0]

    print(f"\nExample for replicate {first_rep}:")
    print(f"  .diff file: {first_diff.name}")
    print(f"  Number of peptides: {len(first_diff_values)}")
    print(f"  Sum of .diff values: {np.sum(first_diff_values):.15f}")
    print(f"  Mean of .diff values: {np.mean(first_diff_values):.15f}")
    print(f"  Calculated cost (mean × {num_timepoints}): {np.mean(first_diff_values) * num_timepoints:.15f}")
    print(f"  CSV cost: {first_csv_cost:.15f}")

    # Return exit code
    return 0 if not errors else 1


if __name__ == "__main__":
    sys.exit(main())
