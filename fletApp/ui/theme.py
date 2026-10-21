"""
Theme and design tokens for the Flet GUI.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.
"""

import flet as ft

SEED = "#3E63DD"
ACCENT = "#E8590C"
OK = "#2F9E44"
WARN = "#E67700"
ERR = "#E03131"
FILLED = "#E8A400"   # auto-filled values in the gap-filling grid

RADIUS = 14
GAP = 14
MONO = "monospace"

C = ft.Colors


def build_theme() -> ft.Theme:
    """The app theme. Light and dark schemes both come from the accent seed:
    Flet derives the brightness from the slot (page.theme / page.dark_theme)."""
    from services import palettes
    return ft.Theme(
        color_scheme_seed=palettes.accent_seed(),
        visual_density=ft.VisualDensity.COMPACT,
    )


def tint(color: str, opacity: float) -> str:
    return ft.Colors.with_opacity(opacity, color)
