#!/usr/bin/env python
"""
Test the n_term_exclude parameter in calculate_dpred

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Verifies that both n_term_exclude=1 and n_term_exclude=2 work correctly
    in python/calc_dpred.py, by checking that excluding fewer N-terminal
    residues yields higher predicted uptake (more exchangeable residues
    contribute) for both a short and a longer synthetic peptide.

Inputs:
    Hard-coded synthetic protection factors, intrinsic exchange rates, and
    peptide assignments defined in the script (no external files).

Outputs:
    Printed test progress and assertion results (pass/fail).
"""

import sys
import os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'python'))

import numpy as np
from calc_dpred import calculate_dpred

def test_n_term_exclude():
    """
    Test n_term_exclude with a simple example.

    For a peptide covering residues 1-3 (1-based):
    - n_term_exclude=1: should use residues at indices [1, 2] (2nd and 3rd residues)
    - n_term_exclude=2: should use only residue at index [2] (3rd residue)
    """

    # Create simple test data
    # Protein with 5 residues
    n_residues = 5

    # Protection factors (all same for simplicity)
    lnP = np.array([0.0, 0.0, 0.0, 0.0, 0.0], dtype=np.float64)

    # Intrinsic exchange rates (all same for simplicity, no prolines)
    kint = np.array([1.0, 1.0, 1.0, 1.0, 1.0], dtype=np.float64)

    # One peptide covering residues 1-3 (1-based numbering)
    # Index, Start, End
    assignments = np.array([[0, 1, 3]], dtype=np.int64)

    # Single time point
    time_points = np.array([1.0], dtype=np.float64)

    print("Testing n_term_exclude parameter")
    print("=" * 60)
    print(f"Peptide assignment: residues 1-3 (1-based)")
    print(f"Protection factors: {lnP}")
    print(f"Intrinsic rates: {kint}")
    print(f"Time point: {time_points[0]}")
    print()

    # Test n_term_exclude=1 (default, exclude only first residue)
    dpred_1 = calculate_dpred(lnP, time_points, kint, assignments, n_term_exclude=1)
    print(f"n_term_exclude=1 (exclude 1st AA only):")
    print(f"  Predicted uptake: {dpred_1[0, 0]:.6f}")
    print(f"  Should include 2 residues (indices 1, 2)")
    print()

    # Test n_term_exclude=2 (exclude first two residues)
    dpred_2 = calculate_dpred(lnP, time_points, kint, assignments, n_term_exclude=2)
    print(f"n_term_exclude=2 (exclude 1st and 2nd AA):")
    print(f"  Predicted uptake: {dpred_2[0, 0]:.6f}")
    print(f"  Should include 1 residue (index 2)")
    print()

    # Verify the results make sense
    # With n_term_exclude=1, we should have more exchange (2 residues vs 1)
    # So dpred_1 should be greater than dpred_2
    assert dpred_1[0, 0] > dpred_2[0, 0], \
        f"Expected dpred_1 ({dpred_1[0, 0]}) > dpred_2 ({dpred_2[0, 0]})"

    print("✓ Test passed: n_term_exclude=1 gives higher uptake than n_term_exclude=2")
    print("✓ Both exclusion modes are working correctly!")
    print()

    # Test with a longer peptide
    print("Testing with longer peptide (residues 1-5):")
    print("-" * 60)
    assignments_long = np.array([[0, 1, 5]], dtype=np.int64)

    dpred_long_1 = calculate_dpred(lnP, time_points, kint, assignments_long, n_term_exclude=1)
    dpred_long_2 = calculate_dpred(lnP, time_points, kint, assignments_long, n_term_exclude=2)

    print(f"n_term_exclude=1: {dpred_long_1[0, 0]:.6f} (4 residues: indices 1,2,3,4)")
    print(f"n_term_exclude=2: {dpred_long_2[0, 0]:.6f} (3 residues: indices 2,3,4)")
    print()

    assert dpred_long_1[0, 0] > dpred_long_2[0, 0], \
        f"Expected dpred_long_1 ({dpred_long_1[0, 0]}) > dpred_long_2 ({dpred_long_2[0, 0]})"

    print("✓ Long peptide test passed!")
    print()
    print("=" * 60)
    print("All tests passed successfully! ✓")

if __name__ == '__main__':
    test_n_term_exclude()
