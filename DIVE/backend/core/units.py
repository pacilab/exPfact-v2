"""
DIVE - unit conversions and display conventions.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    Central definitions for every unit the UI can display: protection
    expressed as ln(P), log10(P) or free energy, labelling time in
    sec/min/hr, and deuterium uptake as a fraction or in daltons. Keeping
    these in one place guarantees axis labels and values never drift apart.

Inputs:
    Numeric arrays plus a target unit token.

Outputs:
    Converted arrays and their canonical axis labels.
"""
from __future__ import annotations

import math
from typing import Iterable

import numpy as np

# Gas constant in kJ mol^-1 K^-1 and the kcal conversion.
R_KJ = 8.314462618e-3
KJ_PER_KCAL = 4.184

LN10 = math.log(10.0)

#: ExPfact writes -1 for residues that are not optimised (proline, first
#: amide of every peptide, or residues with no peptide coverage).
NON_EXCHANGEABLE = -1.0

PROTECTION_UNITS = ("lnP", "log10P", "dG_kJ", "dG_kcal")
TIME_UNITS = ("sec", "min", "hr")
UPTAKE_UNITS = ("fraction", "Da")

_TIME_TO_HOURS = {"sec": 1.0 / 3600.0, "min": 1.0 / 60.0, "hr": 1.0}

PROTECTION_LABELS = {
    "lnP": "ln(P)",
    "log10P": "log₁₀(P)",
    "dG_kJ": "ΔG (kJ·mol⁻¹)",
    "dG_kcal": "ΔG (kcal·mol⁻¹)",
}

PROTECTION_DELTA_LABELS = {
    "lnP": "Δln(P)",
    "log10P": "Δlog₁₀(P)",
    "dG_kJ": "ΔΔG (kJ·mol⁻¹)",
    "dG_kcal": "ΔΔG (kcal·mol⁻¹)",
}

TIME_LABELS = {"sec": "Time (s)", "min": "Time (min)", "hr": "Time (hr)"}

UPTAKE_LABELS = {"fraction": "Fractional uptake", "Da": "Uptake (Da)"}

UPTAKE_DELTA_LABELS = {
    "fraction": "Δ fractional uptake",
    "Da": "Δ uptake (Da)",
}


def time_to_hours(values: np.ndarray | Iterable[float], unit: str) -> np.ndarray:
    """Convert *values* expressed in *unit* into hours (ExPfact's internal unit)."""
    if unit not in _TIME_TO_HOURS:
        raise ValueError(f"Unknown time unit {unit!r}; expected one of {TIME_UNITS}")
    return np.asarray(values, dtype=float) * _TIME_TO_HOURS[unit]


def hours_to_time(values: np.ndarray | Iterable[float], unit: str) -> np.ndarray:
    """Convert *values* expressed in hours into *unit*."""
    if unit not in _TIME_TO_HOURS:
        raise ValueError(f"Unknown time unit {unit!r}; expected one of {TIME_UNITS}")
    return np.asarray(values, dtype=float) / _TIME_TO_HOURS[unit]


def convert_protection(
    lnp: np.ndarray | Iterable[float],
    unit: str,
    temperature: float | None = None,
) -> np.ndarray:
    """
    Convert ln(P) values into the requested protection unit.

    Free-energy units require the temperature the fit was performed at;
    DIVE always passes the run's own fitted temperature so that two
    runs measured at different temperatures are never silently mixed on a
    single ΔG axis.

    Non-exchangeable sentinels (-1) are propagated as NaN, because a
    sentinel is not a measurement and must never be drawn as one.
    """
    arr = np.asarray(lnp, dtype=float)
    out = np.where(arr == NON_EXCHANGEABLE, np.nan, arr)

    if unit == "lnP":
        return out
    if unit == "log10P":
        return out / LN10
    if unit in ("dG_kJ", "dG_kcal"):
        if temperature is None:
            raise ValueError(
                "A temperature is required to express protection as a free energy."
            )
        dg = R_KJ * float(temperature) * out
        return dg if unit == "dG_kJ" else dg / KJ_PER_KCAL
    raise ValueError(f"Unknown protection unit {unit!r}; expected one of {PROTECTION_UNITS}")


def protection_scale_factor(unit: str, temperature: float | None = None) -> float:
    """
    Return the multiplicative factor mapping ln(P) onto *unit*.

    Differences transform with the same factor as absolute values because
    every supported protection unit is a linear function of ln(P) through
    the origin, so this is also the correct factor for Δln(P), standard
    deviations and confidence-interval half-widths.
    """
    if unit == "lnP":
        return 1.0
    if unit == "log10P":
        return 1.0 / LN10
    if unit in ("dG_kJ", "dG_kcal"):
        if temperature is None:
            raise ValueError(
                "A temperature is required to express protection as a free energy."
            )
        factor = R_KJ * float(temperature)
        return factor if unit == "dG_kJ" else factor / KJ_PER_KCAL
    raise ValueError(f"Unknown protection unit {unit!r}; expected one of {PROTECTION_UNITS}")


def protection_label(unit: str, delta: bool = False) -> str:
    """Axis label for a protection *unit*, in absolute or difference form."""
    table = PROTECTION_DELTA_LABELS if delta else PROTECTION_LABELS
    try:
        return table[unit]
    except KeyError:
        raise ValueError(f"Unknown protection unit {unit!r}") from None


def uptake_label(unit: str, delta: bool = False) -> str:
    """Axis label for an uptake *unit*, in absolute or difference form."""
    table = UPTAKE_DELTA_LABELS if delta else UPTAKE_LABELS
    try:
        return table[unit]
    except KeyError:
        raise ValueError(f"Unknown uptake unit {unit!r}") from None


def time_label(unit: str) -> str:
    """Axis label for a time *unit*."""
    try:
        return TIME_LABELS[unit]
    except KeyError:
        raise ValueError(f"Unknown time unit {unit!r}") from None
