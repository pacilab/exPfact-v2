"""
In-app help for the DIVE cards: a "?" on a card opens a window that explains it.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    The Results view is used by people new to HDX-MS and to ExPfact, so every
    card can explain itself: what it shows, how to read it, how to interpret
    it and what to watch out for. The texts live in one module per tab
    (overview.py, quality.py, …), keyed by card, as Markdown; the cards only
    name their key.

    * HELP[key] — {"title", "body" (Markdown), "classes": "top" | "end" (where to show the class colour key)}
    * help_button(key, small=False) — the "?" button that opens HELP[key]
    * show_help(page, key) — open the window directly
"""

from __future__ import annotations

import flet as ft

from ui.dive.tokens import CLASS_HINT, CLASS_LABEL, CLASS_ORDER, TOKENS
from ui.theme import C

# the texts, one module per Results tab
from ui.dive.help import (clusters, coupling, coverage, envelope, inspector, overview, quality, reference,
                          resolution, residues, uptake)

HELP: dict = {}
for _m in (overview, quality, residues, resolution, uptake, coverage, coupling, clusters, reference, envelope,
           inspector):
    HELP.update(_m.HELP)


def _class_key(page) -> ft.Control:
    """The class colours of the palette in use, each with its rule."""
    dark = getattr(page, "theme_mode", None) == ft.ThemeMode.DARK
    t = TOKENS["dark" if dark else "light"]
    rows = []
    for c in CLASS_ORDER:
        rows.append(ft.Row([
            ft.Container(width=14, height=14, border_radius=3, bgcolor=t.classes[c], margin=ft.Margin.only(top=3)),
            ft.Text(spans=[ft.TextSpan(CLASS_LABEL[c] + ": ", style=ft.TextStyle(weight=ft.FontWeight.W_600)),
                           ft.TextSpan(CLASS_HINT[c])], size=14, expand=True),
        ], spacing=8, vertical_alignment=ft.CrossAxisAlignment.START))
    return ft.Container(ft.Column([ft.Text("Colour key", size=15, weight=ft.FontWeight.W_600, color=C.PRIMARY),
                                   *rows], spacing=5),
                        padding=12, border_radius=10, bgcolor=C.SURFACE_CONTAINER,
                        border=ft.Border.all(1, C.OUTLINE_VARIANT))


def _markdown(text: str) -> ft.Markdown:
    head = ft.TextStyle(size=16, weight=ft.FontWeight.W_600, color=C.PRIMARY)
    body = ft.TextStyle(size=14.5)
    text = text.strip().replace(" %", "\u00a0%").replace(" 000", "\u00a0000")    # no line break in "70 %"
    return ft.Markdown(
        text, selectable=True, extension_set=ft.MarkdownExtensionSet.GITHUB_FLAVORED,
        md_style_sheet=ft.MarkdownStyleSheet(
            p_text_style=body, h3_text_style=head, list_bullet_text_style=body,
            strong_text_style=ft.TextStyle(size=14.5, weight=ft.FontWeight.W_700),
            h3_padding=ft.Padding.only(top=10), block_spacing=8))


def show_help(page, key: str):
    h = HELP[key]
    parts = [_markdown(h["body"])]
    if h.get("classes") == "top":
        parts.insert(0, _class_key(page))
    elif h.get("classes"):
        parts.append(_class_key(page))

    def close(e=None):
        try:
            page.pop_dialog()
        except Exception:
            pass

    page.show_dialog(ft.AlertDialog(
        title=ft.Row([ft.Icon(ft.Icons.HELP_OUTLINE, color=C.PRIMARY), ft.Text(h["title"], size=20, expand=True)],
                     spacing=10),
        content=ft.Container(ft.Column(parts, spacing=12, tight=True), width=660),
        actions=[ft.FilledButton("Close", on_click=close)], scrollable=True, modal=False,
        shape=ft.RoundedRectangleBorder(radius=18)))


def help_button(key: str, small: bool = False) -> ft.IconButton:
    """The "?" of a card (or, *small*, of a tile); opens HELP[key]."""
    return ft.IconButton(
        ft.Icons.HELP_OUTLINE, icon_size=16 if small else 20, icon_color=C.ON_SURFACE_VARIANT,
        tooltip=f"What is \"{HELP[key]['title']}\" and how to read it",
        width=22 if small else None, height=22 if small else None,
        style=ft.ButtonStyle(padding=ft.Padding.all(0)) if small else None,
        on_click=lambda e: show_help(e.control.page, key))
