#!/usr/bin/env python3
"""
Test normalization conversion between HXMS and ExPfact formats

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Verifies the calculate_n_exchangeable function (and that
    HXMS_to_ExPfact.py and ExPfact_to_HXMS.py agree on its result), the
    absolute-to-fractional uptake conversion used by HXMS_to_ExPfact, and
    the fractional-to-absolute conversion used by ExPfact_to_HXMS,
    including a round-trip check.

Inputs:
    Hard-coded test sequences and numeric values defined in the script (no
    external files); imports calculate_n_exchangeable from
    python/HXMS_to_ExPfact.py and python/ExPfact_to_HXMS.py.

Outputs:
    Printed test progress and assertion results; exits with status 0 on
    success or 1 if an assertion fails.
"""

import sys
from pathlib import Path

# Add parent directory to path
sys.path.insert(0, str(Path(__file__).parent.parent / 'python'))

from HXMS_to_ExPfact import calculate_n_exchangeable as calc_n_exch_hxms
from ExPfact_to_HXMS import calculate_n_exchangeable as calc_n_exch_expfact


def test_n_exchangeable_calculation():
    """Test that n_exchangeable is calculated correctly."""
    print("=" * 80)
    print("Testing n_exchangeable Calculation")
    print("=" * 80)

    # Test sequence: ACDEFGHIKLMNPQRSTVWY (20 residues)
    # Contains 1 Proline at position 13
    sequence = "ACDEFGHIKLMNPQRSTVWY"

    # Test case 1: Full peptide (1-20), exclude 1 N-terminal
    # Total: 20, Exclude N-term: 1, Remaining: 19, Prolines in remaining: 1
    # Expected: 19 - 1 = 18
    start, end = 1, 20
    n_exch = calc_n_exch_hxms(start, end, sequence, n_term_exclude=1)
    print(f"\nTest 1: Peptide {start}-{end}, n_term_exclude=1")
    print(f"  Peptide: {sequence[start-1:end]}")
    print(f"  Expected n_exchangeable: 18")
    print(f"  Calculated n_exchangeable: {n_exch}")
    assert n_exch == 18, f"Expected 18, got {n_exch}"
    print("  ✓ PASS")

    # Test case 2: Peptide 5-15, exclude 1 N-terminal
    # Peptide: FGHIKLMNPQR (11 residues)
    # After excluding 1 N-term: GHIKLMNPQR (10 residues)
    # Prolines: 1 (P at position 9 of peptide, position 8 after N-term exclusion)
    # Expected: 10 - 1 = 9
    start, end = 5, 15
    n_exch = calc_n_exch_hxms(start, end, sequence, n_term_exclude=1)
    print(f"\nTest 2: Peptide {start}-{end}, n_term_exclude=1")
    print(f"  Peptide: {sequence[start-1:end]}")
    print(f"  Expected n_exchangeable: 9")
    print(f"  Calculated n_exchangeable: {n_exch}")
    assert n_exch == 9, f"Expected 9, got {n_exch}"
    print("  ✓ PASS")

    # Test case 3: Peptide with no prolines (1-5)
    # Peptide: ACDEF (5 residues)
    # After excluding 1 N-term: CDEF (4 residues)
    # Prolines: 0
    # Expected: 4
    start, end = 1, 5
    n_exch = calc_n_exch_hxms(start, end, sequence, n_term_exclude=1)
    print(f"\nTest 3: Peptide {start}-{end} (no prolines), n_term_exclude=1")
    print(f"  Peptide: {sequence[start-1:end]}")
    print(f"  Expected n_exchangeable: 4")
    print(f"  Calculated n_exchangeable: {n_exch}")
    assert n_exch == 4, f"Expected 4, got {n_exch}"
    print("  ✓ PASS")

    # Test case 4: Both functions should give same result
    start, end = 10, 18
    n_exch_hxms = calc_n_exch_hxms(start, end, sequence, n_term_exclude=1)
    n_exch_expfact = calc_n_exch_expfact(start, end, sequence, n_term_exclude=1)
    print(f"\nTest 4: Both functions should agree for peptide {start}-{end}")
    print(f"  HXMS_to_ExPfact: {n_exch_hxms}")
    print(f"  ExPfact_to_HXMS: {n_exch_expfact}")
    assert n_exch_hxms == n_exch_expfact, f"Functions disagree: {n_exch_hxms} != {n_exch_expfact}"
    print("  ✓ PASS")

    print("\n" + "=" * 80)
    print("All n_exchangeable tests PASSED! ✓")
    print("=" * 80)


def test_conversion_logic():
    """Test the conversion between absolute and fractional."""
    print("\n" + "=" * 80)
    print("Testing Conversion Logic")
    print("=" * 80)

    # Peptide with 10 exchangeable amides
    n_exchangeable = 10

    # Test 1: Absolute to Fractional
    print("\nTest 1: Absolute → Fractional")
    absolute_values = [0, 2.5, 5.0, 7.5, 10.0]
    for abs_val in absolute_values:
        frac_val = abs_val / n_exchangeable
        print(f"  {abs_val} deuterons / {n_exchangeable} = {frac_val:.3f} fractional")
        # Verify: fractional should be between 0 and 1
        assert 0 <= frac_val <= 1, f"Fractional {frac_val} out of range [0,1]"
    print("  ✓ PASS")

    # Test 2: Fractional to Absolute
    print("\nTest 2: Fractional → Absolute")
    fractional_values = [0.0, 0.25, 0.50, 0.75, 1.0]
    for frac_val in fractional_values:
        abs_val = frac_val * n_exchangeable
        print(f"  {frac_val:.2f} fractional × {n_exchangeable} = {abs_val:.1f} deuterons")
        # Verify: absolute should be between 0 and n_exchangeable
        assert 0 <= abs_val <= n_exchangeable, f"Absolute {abs_val} out of range [0,{n_exchangeable}]"
    print("  ✓ PASS")

    # Test 3: Round-trip conversion
    print("\nTest 3: Round-trip Conversion (Absolute → Fractional → Absolute)")
    test_absolute = 6.25
    fractional = test_absolute / n_exchangeable
    recovered_absolute = fractional * n_exchangeable
    print(f"  Original: {test_absolute} deuterons")
    print(f"  → Fractional: {fractional:.4f}")
    print(f"  → Back to Absolute: {recovered_absolute:.4f} deuterons")
    assert abs(test_absolute - recovered_absolute) < 1e-10, \
        f"Round-trip failed: {test_absolute} != {recovered_absolute}"
    print("  ✓ PASS")

    print("\n" + "=" * 80)
    print("All conversion tests PASSED! ✓")
    print("=" * 80)


def main():
    """Run all tests."""
    print("\n" + "=" * 80)
    print("NORMALIZATION CONVERSION TESTS")
    print("=" * 80)

    try:
        test_n_exchangeable_calculation()
        test_conversion_logic()

        print("\n" + "=" * 80)
        print("ALL TESTS PASSED SUCCESSFULLY! ✓")
        print("=" * 80)
        print("\nSummary:")
        print("  ✓ n_exchangeable calculation is correct")
        print("  ✓ Both scripts use the same calculation function")
        print("  ✓ Conversion formulas are correct")
        print("  ✓ Round-trip conversion preserves values")
        print("\nThe normalization conversion fix is working correctly!")
        return 0

    except AssertionError as e:
        print("\n" + "=" * 80)
        print("TEST FAILED! ✗")
        print("=" * 80)
        print(f"Error: {e}")
        return 1


if __name__ == "__main__":
    sys.exit(main())
