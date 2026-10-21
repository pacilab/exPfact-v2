"""
Colour palettes for the app and its plots.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    One place that decides every colour a plot uses: residue classes, data
    series, the highlight colours, and the sequential / diverging / cost
    colour maps. The default is colour-blind safe (Okabe & Ito, 2008); "Tol
    bright" (Paul Tol) is a second safe set; "Classic" keeps the original
    DIVE colours (the green/red classes of ensemble_tables.py).

    The accent is the app's interface colour (buttons, selection, icons).

    The choice is stored in settings.json under flet_ui (palette, accent)
    and read at start-up; set_current() switches it at run time.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Tuple

ACCENTS: Dict[str, Tuple[str, str]] = {          # key -> (label, seed colour)
    "indigo": ("Indigo", "#3E63DD"),
    "teal": ("Teal", "#0E7C86"),
    "purple": ("Purple", "#7048E8"),
    "green": ("Green", "#2F9E44"),
    "orange": ("Orange", "#E8590C"),
    "slate": ("Slate", "#5C6B7A"),
}


@dataclass(frozen=True)
class Palette:
    label: str
    note: str
    categorical: Dict[str, List[str]]            # mode -> series colours
    classes: Dict[str, str]                      # determined / split / pinned / broad
    accent: Dict[str, str]                       # mode -> main line / band colour
    warm: Dict[str, str]                         # mode -> highlight (cursor, pin, selection)
    sequential: str                              # matplotlib colormap name, or "dive" (original ramp)
    diverging: Tuple[str, str]                   # (low, high); the middle is the plot background
    cost: str                                    # colormap for run cost (low cost = bright)
    caution: Tuple[str, str]                     # (solutions disagree, no coverage)
    uptake: str                                  # colormap for uptake heatmaps on the Fit page


PALETTES: Dict[str, Palette] = {
    "cb": Palette(
        "Colour-blind safe (Okabe–Ito)",
        "Distinguishable with every common colour-vision deficiency.",
        {"light": ["#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9", "#D55E00", "#8C8C00", "#000000"],
         "dark": ["#56B4E9", "#E69F00", "#009E73", "#CC79A7", "#0072B2", "#D55E00", "#F0E442", "#BBBBBB"]},
        {"determined": "#0072B2", "split": "#E69F00", "pinned": "#CC79A7", "broad": "#BBBBBB"},
        {"light": "#0072B2", "dark": "#56B4E9"},
        {"light": "#D55E00", "dark": "#E69F00"},
        "cividis", ("#0072B2", "#D55E00"), "cividis_r", ("#E69F00", "#CC79A7"), "cividis",
    ),
    "tol": Palette(
        "Tol bright",
        "Paul Tol's colour-blind safe qualitative set.",
        {"light": ["#4477AA", "#EE6677", "#228833", "#CCBB44", "#66CCEE", "#AA3377", "#BBBBBB"],
         "dark": ["#66CCEE", "#EE6677", "#228833", "#CCBB44", "#4477AA", "#AA3377", "#BBBBBB"]},
        {"determined": "#4477AA", "split": "#EE6677", "pinned": "#AA3377", "broad": "#BBBBBB"},
        {"light": "#4477AA", "dark": "#66CCEE"},
        {"light": "#EE6677", "dark": "#EE6677"},
        "viridis", ("#4477AA", "#EE6677"), "viridis_r", ("#CCBB44", "#AA3377"), "viridis",
    ),
    "classic": Palette(
        "Classic",
        "The original DIVE colours (green / red classes, as in ensemble_tables.py). Hard to read with "
        "red–green colour blindness.",
        {"light": ["#0e7c86", "#d9623b", "#3a4fb8", "#c28a0c", "#b8457e", "#4c8a2e", "#6b5bd1", "#c93a3a"],
         "dark": ["#3cc2c0", "#f08a62", "#8193f0", "#e3b23c", "#e07aab", "#7fc15a", "#a497f5", "#ef6b6b"]},
        {"determined": "#2ca02c", "split": "#d62728", "pinned": "#9467bd", "broad": "#bbbbbb"},
        {"light": "#0e7c86", "dark": "#3cc2c0"},
        {"light": "#d9623b", "dark": "#f08a62"},
        "dive", ("#0e7c86", "#d9623b"), "dive_cost", ("#fab219", "#d03b3b"), "viridis",
    ),
}

DEFAULT_PALETTE = "cb"
DEFAULT_ACCENT = "indigo"

_current = {"palette": DEFAULT_PALETTE, "accent": DEFAULT_ACCENT}


def set_current(palette: str | None = None, accent: str | None = None) -> None:
    if palette in PALETTES:
        _current["palette"] = palette
    if accent in ACCENTS:
        _current["accent"] = accent


def current() -> Palette:
    return PALETTES[_current["palette"]]


def current_key() -> str:
    return _current["palette"]


def accent_key() -> str:
    return _current["accent"]


def accent_seed() -> str:
    return ACCENTS[_current["accent"]][1]


def load_from(settings) -> None:
    """Apply the palette and accent saved in *settings* (services.settings.Settings)."""
    set_current(settings.ui_get("palette", DEFAULT_PALETTE), settings.ui_get("accent", DEFAULT_ACCENT))
