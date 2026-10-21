"""
DIVE - bridge into the ExPfact scientific core.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    DIVE never re-implements ExPfact science. This module puts the
    project's ``python/`` directory on ``sys.path`` and re-exports the
    canonical readers, rate calculators and forward-model kernels so that
    every number the web app shows is produced by exactly the same code
    that produced the fit.

Inputs:
    None (import side effect only).

Outputs:
    Re-exported ExPfact callables plus capability flags describing which
    optional components (Cython kernel, pandas, scipy) are available.
"""
from __future__ import annotations

import sys
from pathlib import Path
from typing import Any, Callable

# ── locate the project root: DIVE/backend/core/bridge.py -> 3 levels up ──
_HERE = Path(__file__).resolve()
PROJECT_ROOT = _HERE.parents[3]
EXPFACT_PYTHON = PROJECT_ROOT / "python"

if not EXPFACT_PYTHON.is_dir():  # pragma: no cover - defensive
    raise RuntimeError(
        f"ExPfact core not found at {EXPFACT_PYTHON}. DIVE must live "
        f"inside the exPfact-v2 project tree."
    )

if str(EXPFACT_PYTHON) not in sys.path:
    sys.path.insert(0, str(EXPFACT_PYTHON))

# ── canonical ExPfact readers ────────────────────────────────────────────────
from validation import InputError, validate_assignments  # noqa: E402
from read import (  # noqa: E402
    read_assignments,
    read_seq,
    read_pfact,
    read_kint,
    read_dexp,
    read_maxd,
    read_fitting_settings,
    read_dynamix,
    read_dynamix_state,
    get_dynamix_states,
    read_dynamix_peptides,
    interpolate_dexp,
)
from kint import calculate_kint_for_sequence  # noqa: E402
from kback import build_kback_matrix  # noqa: E402

# ── optional: compiled forward model ─────────────────────────────────────────
try:
    from calc_dpred import calculate_dpred as _cy_dpred  # type: ignore
    from calc_dpred import calculate_dpred_bx as _cy_dpred_bx  # type: ignore

    HAS_CYTHON = True
except ImportError:  # pragma: no cover - falls back to numpy
    _cy_dpred = None
    _cy_dpred_bx = None
    HAS_CYTHON = False

# ── optional: isotopic envelope machinery ────────────────────────────────────
try:
    import isenv_functions as _isenv  # type: ignore

    HAS_ISENV = True
except ImportError:  # pragma: no cover
    _isenv = None
    HAS_ISENV = False


def isenv() -> Any:
    """Return the ``isenv_functions`` module, raising a clear error if absent."""
    if _isenv is None:
        raise RuntimeError(
            "isenv_functions could not be imported from the ExPfact core; "
            "isotopic-envelope features are unavailable."
        )
    return _isenv


def cython_dpred() -> Callable | None:
    """Return the compiled non-BX forward model, or None."""
    return _cy_dpred


def cython_dpred_bx() -> Callable | None:
    """Return the compiled BX-corrected forward model, or None."""
    return _cy_dpred_bx


def capabilities() -> dict:
    """Report which optional ExPfact components this install provides."""
    return {
        "project_root": str(PROJECT_ROOT),
        "expfact_python": str(EXPFACT_PYTHON),
        "cython_forward_model": HAS_CYTHON,
        "isotopic_envelopes": HAS_ISENV,
    }


__all__ = [
    "PROJECT_ROOT",
    "EXPFACT_PYTHON",
    "read_assignments",
    "validate_assignments",
    "InputError",
    "read_seq",
    "read_pfact",
    "read_kint",
    "read_dexp",
    "read_maxd",
    "read_fitting_settings",
    "read_dynamix",
    "read_dynamix_state",
    "get_dynamix_states",
    "read_dynamix_peptides",
    "interpolate_dexp",
    "calculate_kint_for_sequence",
    "build_kback_matrix",
    "cython_dpred",
    "cython_dpred_bx",
    "isenv",
    "capabilities",
    "HAS_CYTHON",
    "HAS_ISENV",
]
