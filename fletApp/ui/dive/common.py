"""
Shared pieces of the DIVE views: page head, display controls, small stats.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).
"""

from __future__ import annotations

import math
from typing import List, Optional, Sequence

import flet as ft
import numpy as np

from ui.dive.widgets import chips
from ui.theme import C
from ui.widgets import Choice, Toggle


def page_head(kicker: str, title: str, path: str | None, chip_pairs: Sequence[tuple], tabs=None,
              aside: ft.Control | None = None) -> ft.Control:
    """The dataset bar at the top of a DIVE view: dataset name and key numbers, then the section tabs.

    *kicker* (the view name) is shown in the app header, so it is not repeated here; the folder path is
    the name's tooltip."""
    name = ft.Row([ft.Icon(ft.Icons.DATASET_OUTLINED, size=18, color=C.PRIMARY),
                   ft.Text(title, size=17, weight=ft.FontWeight.W_600, selectable=True, tooltip=path)],
                  spacing=8, tight=True)
    top = ft.Row([name] + ([chips(chip_pairs)] if chip_pairs else []) + ([ft.Container(expand=True), aside]
                                                                         if aside is not None else []),
                 spacing=16, wrap=True, run_spacing=8, vertical_alignment=ft.CrossAxisAlignment.CENTER)
    if tabs is None:
        return top
    return ft.Column([top, tabs], spacing=12)


class DisplayControls:
    """The global filter row: one row scopes every panel below it."""

    def __init__(self, ctx, protection=True, uptake=True, time=True, extra: Sequence[ft.Control] = ()):
        st = ctx.state
        d = st.display
        self.prot = Choice([("lnP", "ln(P)"), ("log10P", "log₁₀(P)"), ("dG_kJ", "ΔG kJ"), ("dG_kcal", "ΔG kcal")],
                           d.protection_unit, label_text="Protection",
                           on_change=lambda v: st.set_display(protection_unit=v))
        self.upt = Choice([("native", "As fitted"), ("Da", "Daltons"), ("fraction", "Fraction")], d.uptake_scale,
                          label_text="Uptake", on_change=lambda v: st.set_display(uptake_scale=v))
        self.tu = Choice([("sec", "s"), ("min", "min"), ("hr", "hr")], d.time_unit, label_text="Time",
                         on_change=lambda v: st.set_display(time_unit=v))
        self.log = Toggle("log time axis", d.log_time, on_change=lambda v: st.set_display(log_time=v))
        self.tables = Toggle("show tables", d.show_tables, on_change=lambda v: st.set_display(show_tables=v))
        self.row = ft.Row(spacing=18, wrap=True, run_spacing=10, vertical_alignment=ft.CrossAxisAlignment.END)
        self.extra = list(extra)
        from ui.dive.help import help_button
        self.help = help_button("display")
        self.control = ft.Container(self.row, padding=12, border_radius=12, bgcolor=C.SURFACE_CONTAINER,
                                    border=ft.Border.all(1, C.OUTLINE_VARIANT))
        self.configure(protection, uptake, time, extra)

    def configure(self, protection: bool, uptake: bool, time: bool, extra: Sequence[ft.Control] = ()):
        parts = []
        if protection:
            parts.append(self.prot.control)
        if uptake:
            parts.append(self.upt.control)
        if time:
            parts += [self.tu.control, self.log.control]
        parts += list(extra)
        parts += [self.tables.control, self.help]
        self.row.controls = parts


def column_mean(rows: List[list]) -> list:
    if not rows:
        return []
    a = np.array([[np.nan if v is None else v for v in r] for r in rows], dtype=float)
    with np.errstate(all="ignore"):
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")      # residues with no value in any row -> None below
            m = np.nanmean(a, axis=0)
    return [None if not np.isfinite(v) else float(v) for v in m]


def column_median(rows: List[list]) -> list:
    if not rows:
        return []
    a = np.array([[np.nan if v is None else v for v in r] for r in rows], dtype=float)
    with np.errstate(all="ignore"):
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            m = np.nanmedian(a, axis=0)
    return [None if not np.isfinite(v) else float(v) for v in m]


def _pearson(a, b) -> Optional[float]:
    n = len(a)
    if n < 3:
        return None
    a, b = np.asarray(a), np.asarray(b)
    da, db = a - a.mean(), b - b.mean()
    saa, sbb = (da ** 2).sum(), (db ** 2).sum()
    return float((da * db).sum() / math.sqrt(saa * sbb)) if saa > 0 and sbb > 0 else None


def _ranks(v):
    order = sorted(range(len(v)), key=lambda i: v[i])
    out = [0.0] * len(v)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and v[order[j + 1]] == v[order[i]]:
            j += 1
        for k in range(i, j + 1):
            out[order[k]] = (i + j) / 2 + 1
        i = j + 1
    return out


def agreement(values: list, reference: list) -> dict:
    """Same as DIVE lib/stats.ts agreement()."""
    a, b = [], []
    for v, r in zip(values, reference):
        if v is not None and r is not None and math.isfinite(v) and math.isfinite(r):
            a.append(v)
            b.append(r)
    n = len(a)
    if not n:
        return {"n": 0, "pearson": None, "spearman": None, "mae": None, "rmse": None, "bias": None}
    d = [x - y for x, y in zip(a, b)]
    return {"n": n, "pearson": _pearson(a, b), "spearman": _pearson(_ranks(a), _ranks(b)),
            "mae": sum(abs(x) for x in d) / n, "rmse": math.sqrt(sum(x * x for x in d) / n), "bias": sum(d) / n}


def empty(title: str, text: str, action: ft.Control | None = None) -> ft.Control:
    return ft.Container(ft.Column([ft.Icon(ft.Icons.INBOX_OUTLINED, size=40, color=C.OUTLINE),
                                   ft.Text(title, size=18, weight=ft.FontWeight.W_600),
                                   ft.Text(text, size=14, color=C.ON_SURFACE_VARIANT, text_align=ft.TextAlign.CENTER)]
                                  + ([action] if action else []),
                                  horizontal_alignment=ft.CrossAxisAlignment.CENTER, spacing=8),
                        padding=40, alignment=ft.Alignment.CENTER, border_radius=14,
                        border=ft.Border.all(1, C.OUTLINE_VARIANT))


def loading_line(text: str = "") -> ft.Control:
    return ft.Column([ft.ProgressBar(height=3)] + ([ft.Text(text, size=14, color=C.ON_SURFACE_VARIANT)] if text else []),
                     spacing=6)
