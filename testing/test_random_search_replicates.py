#!/usr/bin/env python
"""
Test that random search gives each replicate its own initial guess

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Runs python/exPfact.py with multiple replicates and random search
    enabled on the validation "moprp" dataset, then verifies that the
    replicates' resulting protection factors diverge (indicating each
    replicate started from an independent random initial guess rather than
    sharing one).

Inputs:
    validation/moprp.dexp, validation/moprp.ass, and validation/moprp.seq,
    run through exPfact_main() with a small number of replicates and random
    search steps; output is written to a temporary directory.

Outputs:
    Printed per-replicate protection factor summaries and pairwise
    difference statistics. Raises an AssertionError (test failure) if
    replicates turn out nearly identical.
"""

import sys
import os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'python'))

import numpy as np
import tempfile
import shutil
from pathlib import Path

# Import ExPfact modules
from exPfact import main as exPfact_main
from read import read_pfact

def test_random_search_independence():
    """
    Test that each replicate performs independent random search.

    If replicates were using the same initial guess, their final results
    would be identical (or very similar). Independent random searches
    should produce diverse results.
    """

    print("=" * 70)
    print("Testing: Do replicates get independent random search initial guesses?")
    print("=" * 70)
    print()

    # Use validation dataset
    validation_dir = Path(__file__).parent.parent / "validation"

    # Create temporary output directory
    temp_dir = tempfile.mkdtemp(prefix="expfact_test_")
    print(f"Using temporary directory: {temp_dir}")
    print()

    try:
        # Prepare output path
        output_base = os.path.join(temp_dir, "test_replicate")

        # Run ExPfact with 3 replicates and 100 random search steps
        # Using small number of random steps for speed
        n_replicates = 5
        random_steps = 100

        print(f"Running ExPfact with:")
        print(f"  - Replicates: {n_replicates}")
        print(f"  - Random search steps: {random_steps}")
        print(f"  - Dataset: moprp (validation)")
        print()

        # Build command-line arguments for ExPfact
        args = [
            "--dexp", str(validation_dir / "moprp.dexp"),
            "--ass", str(validation_dir / "moprp.ass"),
            "--seq", str(validation_dir / "moprp.seq"),
            "--out", output_base,
            "--temp", "293",
            "--pH", "7.0",
            "--harm", "0.0",
            "--tol", "1e-4",  # Relaxed tolerance for faster testing
            "--rand", str(random_steps),
            "--rep", str(n_replicates),
            "--ncores", "1",  # Sequential for reproducibility
            "--method", "Powell",  # Fast optimizer for testing
        ]

        print("Starting optimization...")
        exPfact_main(args)
        print()
        print("Optimization complete!")
        print()

        # Read the protection factors from each replicate
        pfact_files = [f"{output_base}{i}.pfact" for i in range(1, n_replicates + 1)]
        pfact_arrays = []

        print("Reading protection factor results:")
        for i, pfact_file in enumerate(pfact_files, 1):
            if not os.path.exists(pfact_file):
                raise FileNotFoundError(f"Expected output file not found: {pfact_file}")

            pfact = read_pfact(pfact_file)
            pfact_arrays.append(pfact)
            print(f"  Replicate {i}: {len(pfact)} residues, mean ln(P) = {np.mean([p for p in pfact if p > 0]):.3f}")

        print()

        # Compare replicates to check for differences
        print("Comparing replicates:")
        print("-" * 70)

        all_identical = True
        for i in range(len(pfact_arrays)):
            for j in range(i + 1, len(pfact_arrays)):
                # Compare only non-proline residues (positive values)
                mask = (np.array(pfact_arrays[i]) > 0) & (np.array(pfact_arrays[j]) > 0)
                diff = np.abs(np.array(pfact_arrays[i])[mask] - np.array(pfact_arrays[j])[mask])

                max_diff = np.max(diff)
                mean_diff = np.mean(diff)

                print(f"Replicate {i+1} vs Replicate {j+1}:")
                print(f"  Max difference: {max_diff:.6f}")
                print(f"  Mean difference: {mean_diff:.6f}")

                # If replicates used same initial guess, differences should be tiny
                # (essentially just numerical noise)
                # If they used different guesses, differences should be substantial
                if max_diff > 0.01:  # Threshold for "different"
                    all_identical = False
                    print(f"  → DIFFERENT results (independent initial guesses)")
                else:
                    print(f"  → Nearly identical results (same initial guess?)")
                print()

        print("=" * 70)
        print("TEST RESULTS:")
        print("=" * 70)

        if not all_identical:
            print("✓ PASS: Replicates produced DIFFERENT results")
            print("  → Each replicate used its own independent random search")
            print("  → Each replicate found its own initial guess")
            print()
            print("This is the EXPECTED behavior!")
        else:
            print("✗ FAIL: Replicates produced IDENTICAL results")
            print("  → This suggests all replicates used the same initial guess")
            print("  → Random search may not be independent between replicates")
            print()
            raise AssertionError("Replicates should produce different results with independent random searches")

        print("=" * 70)

    finally:
        # Clean up temporary directory
        if os.path.exists(temp_dir):
            shutil.rmtree(temp_dir)
            print(f"\nCleaned up temporary directory: {temp_dir}")

if __name__ == '__main__':
    test_random_search_independence()
