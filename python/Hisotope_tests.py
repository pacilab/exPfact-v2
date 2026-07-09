"""
Hisotope Isotopic Envelope Unit Tests

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Pytest unit tests for fully_protonated_envelope() in Hisotope.py.
    Validates computed isotopic envelopes for several peptide
    sequence/charge combinations against reference values from the online
    MS-Isotope tool (https://prospector.ucsf.edu/prospector/).

Inputs:
    None from the command line; test cases (sequence, charge state,
    expected envelope) are defined inline via pytest.mark.parametrize.

Outputs:
    Pytest pass/fail results; no files are written.
"""

import pytest
import numpy as np

from Hisotope import fully_protonated_envelope

##############################################################################
#
# Testing isotopic envelope calculations
# Scripts: Hisotope.py
#
##############################################################################


@pytest.mark.parametrize("sequence, z, expected", [
    ("SAMPLE",
    3,
    {216.4: 66.71,
     216.8: 22.88,
     217.1: 8.12,
     217.4: 1.87,
     217.8: 0.36}),
    ("SICILY",
    1,
    {711.4: 62.47,
     712.4: 25.68,
     713.4: 9.06,
     714.4: 2.26,
     715.4: 0.45,
     716.4: 0.07,
     717.4: 0.01}),
    ("RIVENDELL",
    2,
    {550.8: 53.67,
     551.3: 31.64,
     551.8: 11.10,
     552.3: 2.86,
     552.8: 0.60,
     553.3: 0.11,
     553.8: 0.02})
    ])
def test_fully_protonated_envelope(sequence, z, expected):
    """ Checks the accuracy of the calculation of the fully protonated envelope;
    the results are parametrized following the online software MS-Isotope
    (link: https://prospector.ucsf.edu/prospector/) """
    env = fully_protonated_envelope(sequence, z, write=False)
    for i in range(len(expected)):
        assert list(expected.keys())[i] == round(list(env.keys())[i], 1)
        assert np.abs(list(expected.values())[i]-list(env.values())[i]) < 1
