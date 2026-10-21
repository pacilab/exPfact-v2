"""
DIVE - small shared utilities.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    Helpers with no scientific content of their own. Chiefly a context
    manager for the all-NaN slices that are normal in HDX data - prolines,
    uncovered residues and missing timepoints are genuinely absent, so
    NumPy's warnings about them are noise rather than signal.

Inputs / Outputs:
    See the individual helpers.
"""
from __future__ import annotations

import warnings
from contextlib import contextmanager


@contextmanager
def quiet_nan():
    """Suppress NumPy's warnings about empty or all-NaN slices."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        yield
