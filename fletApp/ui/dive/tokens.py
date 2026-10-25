"""
DIVE visual tokens for the Flet GUI.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    Python copy of DIVE/frontend/src/lib/theme.ts: the same categorical
    slots, ramps, status and residue-class colours, labels and hints, so a
    figure means the same thing in the web app and in the desktop app.

    The colours themselves come from the palette chosen in Settings
    (services.palettes); "Classic" is the web app's set.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List

from services import palettes

SEQUENTIAL = ["#eef7f6", "#d4ecea", "#b2dcda", "#8ac8c7", "#62b1b3", "#3f979d", "#277d88", "#186472",
              "#114e5d", "#0c3a48", "#082936", "#051b25"]
DIVERGING_MID = {"light": "#f3f0e8", "dark": "#16252d"}
CLASSIC_COST = ["#fde725", "#5ec962", "#21918c", "#3b528b", "#440154"]
STATUS = {"good": "#1f8a70", "warning": "#d7a21a", "serious": "#e07a4f", "critical": "#c93a3a"}

CLASS_ORDER = ["determined", "split", "pinned", "broad", "uncovered", "non_exchangeable"]
FITTED = ["determined", "split", "pinned", "broad"]
CLASS_LABEL = {
    "determined": "Determined", "split": "Split into groups", "pinned": "Pinned to a bound",
    "broad": "Undetermined", "uncovered": "No coverage", "non_exchangeable": "Non-exchangeable",
}
CLASS_HINT = {
    "determined": "At least 70% of runs agree on one value (within ±1 ln unit of the main group).",
    "split": "Runs fall into two or more groups (each ≥ 10% of runs, ≥ 1 ln unit apart) that fit equally well.",
    "pinned": "A group sitting on a bound holds more than 70% of runs; report a bound, not a value.",
    "broad": "No group the runs agree on: fewer than 70% of runs within ±1 ln unit of the main group.",
    "uncovered": "No peptide reports this residue.",
    "non_exchangeable": "Proline or N-terminal amide: nothing to measure.",
}
NOT_FITTED_COLOURS = {"light": {"uncovered": "#dcd7cc", "non_exchangeable": "#ece8e0"},
                      "dark": {"uncovered": "#3c4d56", "non_exchangeable": "#23323a"}}
STATUS_LABEL = {"resolved": "Resolved", "unresolved": "Solutions disagree", "uncovered": "No peptide coverage",
                "non_exchangeable": "Non-exchangeable"}


@dataclass(frozen=True)
class Tokens:
    mode: str
    surface: str
    surface_raised: str
    surface_sunken: str
    border: str
    grid: str
    axis: str
    text: str
    text2: str
    muted: str
    accent: str
    warm: str
    categorical: List[str]
    diverging: tuple
    classes: Dict[str, str]
    inactive: str
    band: tuple          # (rgb hex, alpha)
    band_inner: tuple
    cursor: tuple
    sequential: List[str]   # low -> high; low is the light end on a light background
    cost: List[str]         # run cost colour map, low cost (best) first
    caution: tuple          # (solutions disagree, no coverage)


def _sample(cmap_name: str, n: int) -> List[str]:
    import matplotlib
    from matplotlib.colors import to_hex
    cmap = matplotlib.colormaps[cmap_name]
    return [to_hex(cmap(i / (n - 1))) for i in range(n)]


_SURFACES = {   # mode -> surface, raised, sunken, border, grid, axis, text, text2, muted, inactive
    "light": ("#f6f4ef", "#fffefb", "#eeebe3", "#e0dbd0", "#ece8df", "#c3bdb0", "#0f1e28", "#47535e", "#7c8690",
              "#b6b0a3"),
    "dark": ("#0a151b", "#0f1d24", "#071116", "#1d2f38", "#15262e", "#2c434f", "#e5eef0", "#a6b6bd", "#6d838d",
             "#3e515b"),
}


def build_tokens(mode: str, key: str) -> Tokens:
    p = palettes.PALETTES[key]
    surface, raised, sunken, border, grid, axis, text, text2, muted, inactive = _SURFACES[mode]
    accent, warm = p.accent[mode], p.warm[mode]
    if p.sequential == "dive":
        seq = list(reversed(SEQUENTIAL)) if mode == "dark" else SEQUENTIAL
    else:   # light end first on a light background, dark end first on a dark one
        seq = _sample(p.sequential + ("_r" if mode == "light" else ""), 12)
    cost = CLASSIC_COST if p.cost == "dive_cost" else _sample(p.cost, 5)
    classes = {**p.classes, **NOT_FITTED_COLOURS[mode]}
    return Tokens(mode, surface, raised, sunken, border, grid, axis, text, text2, muted, accent, warm,
                  p.categorical[mode], (p.diverging[0], DIVERGING_MID[mode], p.diverging[1]), classes, inactive,
                  (accent, 0.12), (accent, 0.22 if mode == "light" else 0.24), (warm, 0.30), seq, cost, p.caution)


class _TokenTable:
    """TOKENS["light"|"dark"] for the palette chosen in Settings (built once per palette)."""

    def __init__(self):
        self._cache: Dict[tuple, Tokens] = {}

    def __getitem__(self, mode: str) -> Tokens:
        key = (mode, palettes.current_key())
        if key not in self._cache:
            self._cache[key] = build_tokens(*key)
        return self._cache[key]


TOKENS = _TokenTable()


def print_tokens() -> Tokens:
    """Tokens for exported figures: the light palette on pure white with black text, whatever the app theme."""
    from dataclasses import replace
    return replace(TOKENS["light"], surface="#ffffff", surface_raised="#ffffff", surface_sunken="#f2f2f2",
                   text="#000000", text2="#222222", axis="#444444", grid="#e8e8e8", muted="#555555")


def ink_on(bg: str) -> str:
    """Dark or white text, whichever reads better on the colour *bg* (e.g. a class colour)."""
    r, g, b = (int(bg[i:i + 2], 16) / 255 for i in (1, 3, 5))
    lum = 0.2126 * r + 0.7152 * g + 0.0722 * b
    return "#071116" if lum > 0.5 else "#ffffff"


def series_color(t: Tokens, index: int) -> str:
    return t.categorical[index] if index < len(t.categorical) else t.inactive


def fmt(v, digits: int = 2) -> str:
    try:
        if v is None or v != v or v in (float("inf"), float("-inf")):
            return "—"
        return f"{v:.{digits}f}"
    except TypeError:
        return "—"


def pct(v, digits: int = 0) -> str:
    if v is None or v != v:
        return "—"
    return f"{v * 100:.{digits}f}%"


def signed_pct(v, digits: int = 1) -> str:
    if v is None or v != v:
        return "—"
    return f"{'+' if v >= 0 else ''}{v:.{digits}f}%"


def basis_phrase(runs: str, n: int) -> str:
    return f"all {n} runs"
