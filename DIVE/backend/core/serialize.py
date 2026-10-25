"""
DIVE - JSON-safe serialisation helpers.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    NaN and infinity are not valid JSON, and silently coercing them to 0
    would turn "not measured" into "measured as zero" - the single most
    dangerous rounding error an HDX viewer could make. Everything crossing
    the API boundary passes through here, where non-finite values become
    null and the client renders them as gaps.

Inputs:
    Arbitrary nested structures containing numpy scalars and arrays.

Outputs:
    The same structure using only JSON-representable types.
"""
from __future__ import annotations

import math
from typing import Any

import numpy as np


def clean_float(value: Any) -> float | None:
    """Return a finite float, or None for NaN/inf/unparseable input."""
    try:
        f = float(value)
    except (TypeError, ValueError):
        return None
    return f if math.isfinite(f) else None


def clean_array(values: Any) -> list:
    """Convert an array-like to a list with non-finite entries as None."""
    arr = np.asarray(values)
    if arr.dtype.kind == "b":
        return arr.tolist()
    if arr.dtype.kind in "iu":
        return arr.tolist()
    arr = arr.astype(float)
    return [None if not math.isfinite(v) else float(v) for v in arr.ravel().tolist()] \
        if arr.ndim <= 1 else [clean_array(row) for row in arr]


def jsonable(obj: Any) -> Any:
    """Recursively convert *obj* into JSON-representable types."""
    if obj is None or isinstance(obj, (str, bool, int)):
        return obj
    if isinstance(obj, float):
        return clean_float(obj)
    if isinstance(obj, (np.floating, np.integer, np.bool_)):
        return jsonable(obj.item())
    if isinstance(obj, np.ndarray):
        return clean_array(obj)
    if isinstance(obj, dict):
        return {str(k): jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple, set)):
        return [jsonable(v) for v in obj]
    if hasattr(obj, "as_dict"):
        return jsonable(obj.as_dict())
    return str(obj)
