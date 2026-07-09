"""
Unit Tests for kback.py (Intrinsic Back-Exchange Rates)

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Pytest suite validating the intrinsic back-exchange rate
    calculations in kback.py. Checks per-residue and per-peptide rates
    against reference values from the Englander group spreadsheet,
    correct handling of prolines, and correct placement of N-/C-terminal
    corrections within a peptide.

Inputs:
    None from the command line; test cases are parametrized inline with
    hard-coded sequences and expected rate values.

Outputs:
    Pytest assertions/results (pass/fail); no files written.
"""

import pytest
import numpy as np
import math

from kback import (
    calculate_kback_for_sequence,
    calculate_kback_for_peptide,
    calculate_kback_per_residue,
    build_kback_matrix,
)
import constants_DH as cst

##############################################################################
#
# Testing intrinsic exchange rates calculations
# Scripts: kback.py
#
##############################################################################

@pytest.mark.parametrize("seq, kback_englander",
    [("SAMPLE", np.array([-1.0, 6.7e+06, 7.9e+04, -1.0, 1.2e+04, 6.1e+02])),
     ("SICILY", np.array([-1.0, 1.2e+06, 2.0e+06, 5.3e+04, 1.3e+04, 4.2e+02])),
     ("RIVENDELL", np.array([-1.0, 1.0e+06, 9.4e+03, 4.5e+04, 1.8e+05,
                             2.1e+05, 4.1e+04, 1.5e+04, 2.1e+02]))
    ])
def test_backward_intrinsic_rates(seq, kback_englander):
    """ Checks that backward intrinsic exchange rates are correctly calculated
    by the script kback.py. The results are tested against the rates obtained
    for the same sequence by the Englander group excel spreadsheet """
    # intrinsic exchange rates calculated by kback.py
    kback, pro = calculate_kback_for_sequence(1,len(seq),seq,300,7)
    for i in range(len(seq)):
        assert np.abs(kback[i]/kback_englander[i]-1) < 1


@pytest.mark.parametrize("seq, expected_prolines",
    [("AAPAAPAAPAA", [3, 6, 9]),
     ("APAPAPAPAPA", [2, 4, 6, 8, 10])])
def test_prolines_kback(seq, expected_prolines):
    """ Check that the script kback.py correctly identifies prolines along
    the sequence of the peptide and that the intrinsic exchange rate at those
    residue is set to -1.0 """
    kback, prolines = calculate_kback_for_sequence(1,len(seq),seq,300,7)
    assert len(prolines) == len(expected_prolines)
    for i in range(len(prolines)):
        assert prolines[i] == expected_prolines[i]
        assert kback[prolines[i]-1] < 0


##############################################################################
#
# Per-peptide back-exchange rates (calculate_kback_for_peptide)
# These tests verify the new wrapper used by --bx-correct.
#
##############################################################################


def test_kback_for_peptide_first_amide_is_minus_one():
    """The first residue of a peptide (i_j) is lost on digestion and must be -1."""
    seq = "AGVLST"
    out = calculate_kback_for_peptide(seq, 273.15, 2.5)
    assert out[0] == -1.0
    # All other residues should be positive (no prolines in this seq).
    assert (out[1:] > 0).all()


def test_kback_for_peptide_prolines_skipped():
    """Prolines inside the peptide return -1 (the residue's amide is gone)."""
    seq = "AGPLST"   # P at local position 3
    out = calculate_kback_for_peptide(seq, 273.15, 2.5)
    assert out[0] == -1.0    # first amide
    assert out[2] == -1.0    # proline
    assert (out[[1, 3, 4, 5]] > 0).all()


def test_kback_for_peptide_nterm_lands_on_local_residue_2():
    """The N-terminal correction must apply to local residue 2 (i_j+1), not residue 1."""
    seq = "AGVLST"
    T = 273.15
    pH = 2.5
    out = calculate_kback_for_peptide(seq, T, pH)

    # Recompute residue 2 (local pos 2) with terminal flag explicitly on
    # via calculate_kback_per_residue (which adds rho_Nterm when num==2).
    expected_pos2 = calculate_kback_per_residue("A", "G", 2, len(seq), T, pH)
    # And without the terminal correction (num=3 of a longer fake peptide of same length)
    expected_no_term = calculate_kback_per_residue("A", "G", 3, len(seq) + 1, T, pH)
    assert out[1] == pytest.approx(expected_pos2, rel=1e-12)
    # And the rate with N-term boost should differ from the rate without it
    assert out[1] != pytest.approx(expected_no_term, rel=1e-12)


def test_kback_for_peptide_cterm_lands_on_last_residue():
    """The C-terminal correction must apply to the last residue (i_j+N_j)."""
    seq = "AGVLST"   # length 6
    T = 273.15
    pH = 2.5
    out = calculate_kback_for_peptide(seq, T, pH)
    L = len(seq)
    # Last residue uses num == length flag in calculate_kback_per_residue,
    # so it adds lamb_Cterm.
    expected_last = calculate_kback_per_residue("S", "T", L, L, T, pH)
    assert out[-1] == pytest.approx(expected_last, rel=1e-12)


def test_kback_for_peptide_middle_residues_have_no_terminal_correction():
    """Internal residues (not pos 2 and not last) must have neither correction."""
    seq = "AGVLST"
    T = 273.15
    pH = 2.5
    out = calculate_kback_for_peptide(seq, T, pH)
    # Local pos 3 (V) — internal
    expected_v = calculate_kback_per_residue("G", "V", 3, len(seq), T, pH)
    assert out[2] == pytest.approx(expected_v, rel=1e-12)


##############################################################################
#
# build_kback_matrix : 2D matrix used by the BX kernel
#
##############################################################################


def test_build_kback_matrix_shape_and_sentinels():
    seq = "ACDEFGHIK"   # 9 residues
    assignments = np.array([
        [1, 1, 5],   # peptide 1: residues 1..5
        [2, 4, 9],   # peptide 2: residues 4..9
    ], dtype=int)
    kback = build_kback_matrix(seq, assignments, 273.15, 2.5)
    assert kback.shape == (2, len(seq))

    # Outside each peptide window the entries are -1.
    # Peptide 1 spans 0-based indices [0..4]; everything else (5..8) is -1.
    assert (kback[0, 5:] == -1).all()
    # Peptide 2 spans 0-based indices [3..8]; positions [0..2] are -1.
    assert (kback[1, :3] == -1).all()

    # First amide of each peptide is -1.
    assert kback[0, 0] == -1
    assert kback[1, 3] == -1

    # Inside the peptide window (and not first amide / not proline) values are > 0.
    assert (kback[0, 1:5] > 0).all()
    assert (kback[1, 4:9] > 0).all()


def test_build_kback_matrix_proline_within_peptide():
    """A proline inside a peptide produces -1 at that residue."""
    seq = "AGPLST"
    assignments = np.array([[1, 1, 6]], dtype=int)
    kback = build_kback_matrix(seq, assignments, 273.15, 2.5)
    # Local layout: A G P L S T -> indices 0 1 2 3 4 5
    assert kback[0, 0] == -1   # first amide
    assert kback[0, 2] == -1   # proline
    for k in (1, 3, 4, 5):
        assert kback[0, k] > 0
