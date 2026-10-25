#!/usr/bin/env python3
"""
Test ln(P) <= 5 filtering logic in comparison scripts

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Verifies that residues with ln(P) <= 5 (and NaN residues) are properly
    excluded from comparison metrics in both python/compare_pfact_files.py
    and python/compare_results.py, and that the two implementations agree.
    Also checks behavior with no threshold and with a custom threshold.

Inputs:
    Hard-coded synthetic true/predicted ln(P) arrays defined in the script
    (no external files).

Outputs:
    Printed test progress and assertion results (pass/fail) for each
    filtering scenario.
"""

import numpy as np
import sys
from pathlib import Path

# Add parent directory to path to import modules
sys.path.insert(0, str(Path(__file__).parent.parent / 'python'))

from compare_pfact_files import calculate_metrics as calc_metrics_pfact
from compare_results import calculate_metrics as calc_metrics_results


def test_filtering():
    """Test that ln(P) <= 5 values are correctly excluded."""
    print("="*80)
    print("Testing ln(P) <= 5 filtering logic")
    print("="*80)

    # Create test data
    # Residues: [NaN, 5.0, 4.5, 6.0, 7.5, 3.0, 8.2, 5.0, 9.1, 2.1]
    true_values = np.array([np.nan, 5.0, 4.5, 6.0, 7.5, 3.0, 8.2, 5.0, 9.1, 2.1])
    pred_values = np.array([5.5, 5.1, 4.6, 6.1, 7.6, 3.1, 8.3, 5.1, 9.2, 2.2])

    print(f"\nTest Data:")
    print(f"  True values: {true_values}")
    print(f"  Pred values: {pred_values}")
    print(f"\nExpected filtering:")
    print(f"  Residue 1: NaN -> EXCLUDED (NaN)")
    print(f"  Residue 2: 5.0 -> EXCLUDED (ln(P) <= 5)")
    print(f"  Residue 3: 4.5 -> EXCLUDED (ln(P) <= 5)")
    print(f"  Residue 4: 6.0 -> INCLUDED")
    print(f"  Residue 5: 7.5 -> INCLUDED")
    print(f"  Residue 6: 3.0 -> EXCLUDED (ln(P) <= 5)")
    print(f"  Residue 7: 8.2 -> INCLUDED")
    print(f"  Residue 8: 5.0 -> EXCLUDED (ln(P) <= 5)")
    print(f"  Residue 9: 9.1 -> INCLUDED")
    print(f"  Residue 10: 2.1 -> EXCLUDED (ln(P) <= 5)")

    # Expected results
    expected_excluded_count = 6  # Residues 1, 2, 3, 6, 8, 10
    expected_excluded_positions = [2, 3, 6, 8, 10]  # Excluding NaN (residue 1)
    expected_valid_count = 4  # Residues 4, 5, 7, 9

    # Test compare_pfact_files version
    print("\n" + "-"*80)
    print("Testing compare_pfact_files.calculate_metrics() with threshold=5:")
    print("-"*80)
    metrics_pfact = calc_metrics_pfact(true_values, pred_values, exclude_threshold=5)

    print(f"\nResults:")
    print(f"  Total residues:           {metrics_pfact['total_count']}")
    print(f"  Valid residues (usable):  {metrics_pfact['valid_count']}")
    print(f"  Excluded (ln(P) <= 5):    {metrics_pfact['excluded_fast_count']}")
    print(f"  Excluded positions:       {list(metrics_pfact['excluded_fast_positions'])}")

    # Verify results
    assert metrics_pfact['total_count'] == 10, f"Expected 10 total, got {metrics_pfact['total_count']}"
    assert metrics_pfact['valid_count'] == expected_valid_count, \
        f"Expected {expected_valid_count} valid, got {metrics_pfact['valid_count']}"
    assert metrics_pfact['excluded_fast_count'] == 5, \
        f"Expected 5 excluded (ln(P)<=5, not NaN), got {metrics_pfact['excluded_fast_count']}"
    assert list(metrics_pfact['excluded_fast_positions']) == expected_excluded_positions, \
        f"Expected positions {expected_excluded_positions}, got {list(metrics_pfact['excluded_fast_positions'])}"

    print("\n✓ compare_pfact_files filtering works correctly!")

    # Test compare_results version
    print("\n" + "-"*80)
    print("Testing compare_results.calculate_metrics() with threshold=5:")
    print("-"*80)
    metrics_results = calc_metrics_results(true_values, pred_values, exclude_threshold=5)

    print(f"\nResults:")
    print(f"  Total residues:           {metrics_results['total_count']}")
    print(f"  Valid residues (usable):  {metrics_results['valid_count']}")
    print(f"  Excluded (ln(P) <= 5):    {metrics_results['excluded_fast_count']}")
    print(f"  Excluded positions:       {list(metrics_results['excluded_fast_positions'])}")

    # Verify results
    assert metrics_results['total_count'] == 10, f"Expected 10 total, got {metrics_results['total_count']}"
    assert metrics_results['valid_count'] == expected_valid_count, \
        f"Expected {expected_valid_count} valid, got {metrics_results['valid_count']}"
    assert metrics_results['excluded_fast_count'] == 5, \
        f"Expected 5 excluded (ln(P)<=5, not NaN), got {metrics_results['excluded_fast_count']}"
    assert list(metrics_results['excluded_fast_positions']) == expected_excluded_positions, \
        f"Expected positions {expected_excluded_positions}, got {list(metrics_results['excluded_fast_positions'])}"

    print("\n✓ compare_results filtering works correctly!")

    # Verify metrics are computed only on valid data
    print("\n" + "-"*80)
    print("Verifying metrics computation:")
    print("-"*80)

    # Manual calculation on valid residues (4, 5, 7, 9)
    valid_true = np.array([6.0, 7.5, 8.2, 9.1])
    valid_pred = np.array([6.1, 7.6, 8.3, 9.2])
    expected_mae = np.mean(np.abs(valid_pred - valid_true))
    expected_rmse = np.sqrt(np.mean((valid_pred - valid_true)**2))

    print(f"  Valid true values: {valid_true}")
    print(f"  Valid pred values: {valid_pred}")
    print(f"  Expected MAE:  {expected_mae:.6f}")
    print(f"  Computed MAE:  {metrics_pfact['mean_abs_error']:.6f}")
    print(f"  Expected RMSE: {expected_rmse:.6f}")
    print(f"  Computed RMSD: {metrics_pfact['rmsd']:.6f}")

    # Allow small floating point differences
    assert abs(metrics_pfact['mean_abs_error'] - expected_mae) < 1e-10, \
        f"MAE mismatch: expected {expected_mae}, got {metrics_pfact['mean_abs_error']}"
    assert abs(metrics_pfact['rmsd'] - expected_rmse) < 1e-10, \
        f"RMSE mismatch: expected {expected_rmse}, got {metrics_pfact['rmsd']}"

    print("\n✓ Metrics are computed correctly on filtered data!")

    print("\n" + "="*80)
    print("ALL TESTS PASSED! ✓")
    print("="*80)
    print("\nSummary:")
    print(f"  - Residues with ln(P) <= 5 are correctly excluded")
    print(f"  - Excluded positions are correctly reported (1-based indexing)")
    print(f"  - Metrics are computed only on valid residues")
    print(f"  - Both comparison scripts have consistent behavior")

    # Test with no threshold (None)
    print("\n" + "="*80)
    print("Testing with threshold = None (no filtering):")
    print("="*80)
    metrics_no_filter = calc_metrics_pfact(true_values, pred_values, exclude_threshold=None)
    print(f"  Valid residues (no filter): {metrics_no_filter['valid_count']}")
    print(f"  Excluded count: {metrics_no_filter['excluded_fast_count']}")
    assert metrics_no_filter['valid_count'] == 9, f"Expected 9 valid (excluding only NaN), got {metrics_no_filter['valid_count']}"
    assert metrics_no_filter['excluded_fast_count'] == 0, f"Expected 0 excluded, got {metrics_no_filter['excluded_fast_count']}"
    print("\n✓ No filtering works correctly when threshold=None!")

    # Test with custom threshold
    print("\n" + "="*80)
    print("Testing with custom threshold = 7.0:")
    print("="*80)
    metrics_custom = calc_metrics_pfact(true_values, pred_values, exclude_threshold=7.0)
    print(f"  Valid residues: {metrics_custom['valid_count']}")
    print(f"  Excluded count: {metrics_custom['excluded_fast_count']}")
    expected_valid_custom = 3  # residues 5(7.5), 7(8.2), 9(9.1)
    assert metrics_custom['valid_count'] == expected_valid_custom, f"Expected {expected_valid_custom} valid, got {metrics_custom['valid_count']}"
    print(f"  Excluded positions: {list(metrics_custom['excluded_fast_positions'])}")
    print("\n✓ Custom threshold filtering works correctly!")

    print("\n" + "="*80)
    print("ALL EXTENDED TESTS PASSED! ✓")
    print("="*80)


if __name__ == "__main__":
    test_filtering()
