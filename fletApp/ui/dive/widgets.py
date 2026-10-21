"""
DIVE building blocks for the Flet GUI.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    Panels, verdict boxes, stat tiles, data tables with clickable rows, the
    sequence ribbon (hover = focus residue everywhere, click = inspect) and
    the residue inspector - the Flet counterparts of DIVE's React
    components (Panel, DataTable, SequenceRibbon, ResidueInspector).
"""

from __future__ import annotations

import csv
import io
from typing import Callable, List, Optional, Sequence

import flet as ft

from ui.dive.tokens import CLASS_HINT, CLASS_LABEL, CLASS_ORDER, fmt
from ui.theme import RADIUS, WARN, C, tint
from ui.widgets import _safe_update, callout


# Card and tile icons, picked from the title (first match wins), so DIVE cards look like the rest of the GUI.
_ICONS = [
    (("add expfact", "add a dynamx", "loaded"), ft.Icons.FOLDER_OPEN_OUTLINED),
    (("cluster", "families", "pca"), ft.Icons.BUBBLE_CHART_OUTLINED),
    (("correlation", "pairs", "linked", "locked", "cramér", "partner", "same block", "sum spread"), ft.Icons.HUB_OUTLINED),
    (("reference", "against", "bias", "rmse", "band", "r²"), ft.Icons.COMPARE_ARROWS),
    (("split-half", "reproduc", "stability", "stable", "between halves", "shares move", "same main"), ft.Icons.REPEAT),
    (("cost", "optimiser", "residual", "solutions kept"), ft.Icons.BAR_CHART),
    (("uptake", "isotopic", "back-exchange", "measured"), ft.Icons.WATER_DROP_OUTLINED),
    (("coverage", "redundancy", "peptide length", "resolution"), ft.Icons.DONUT_LARGE),
    (("class map", "group table", "where the runs", "determined", "inside a reported"), ft.Icons.GRID_VIEW),
    (("protection", "profile", "branching", "medoid", "median"), ft.Icons.SHOW_CHART),
    (("significance", "selection", "states"), ft.Icons.RULE),
    (("runs", "noise", "shuffled"), ft.Icons.STACKED_LINE_CHART),
]


def icon_for(title: str, default=ft.Icons.INSIGHTS_OUTLINED):
    low = title.lower()
    return next((icon for keys, icon in _ICONS if any(k in low for k in keys)), default)


def panel(title: str, body: Sequence[ft.Control], *, description: str | ft.Control | None = None,
          actions: Sequence[ft.Control] = (), visible: bool = True, icon=None, help: str | None = None) -> ft.Container:
    """A DIVE card, drawn like the GUI's own section cards (icon badge, title, subtitle).
    *help*: a key of ui.dive.help.HELP; adds the "?" that explains the card."""
    head = [ft.Text(title, size=17, weight=ft.FontWeight.W_600)]
    if description:
        head.append(description if isinstance(description, ft.Control)
                    else ft.Text(description, size=14, color=C.ON_SURFACE_VARIANT))
    badge = ft.Container(ft.Icon(icon or icon_for(title), size=18, color=C.PRIMARY), width=32, height=32,
                         border_radius=9, bgcolor=C.PRIMARY_CONTAINER, alignment=ft.Alignment.CENTER)
    return ft.Container(
        ft.Column([
            ft.Row([badge, ft.Column(head, spacing=2, expand=True), *actions, *_help(help)],
                   vertical_alignment=ft.CrossAxisAlignment.START, spacing=10),
            *body,
        ], spacing=12),
        padding=16, border_radius=RADIUS, bgcolor=C.SURFACE_CONTAINER_LOW,
        border=ft.Border.all(1, C.OUTLINE_VARIANT), visible=visible,
    )


def _help(key: str | None, small: bool = False) -> list:
    if not key:
        return []
    from ui.dive.help import help_button
    return [help_button(key, small)]


def subhead(text: str) -> ft.Text:
    """A small heading inside a card."""
    return ft.Text(text, size=15, weight=ft.FontWeight.W_600)


def notice(text: str, kind: str = "info") -> ft.Container:
    return callout(text, {"warning": "warn"}.get(kind, kind))


def verdict(spans: Sequence[ft.TextSpan] | str, warm: bool = False) -> ft.Container:
    """The take-home message of a card, drawn like the GUI's callouts."""
    color = WARN if warm else ft.Colors.PRIMARY
    content = ft.Text(spans if isinstance(spans, str) else None, spans=None if isinstance(spans, str) else list(spans),
                      size=15, expand=True)
    return ft.Container(
        ft.Row([ft.Icon(ft.Icons.WARNING_AMBER_ROUNDED if warm else ft.Icons.LIGHTBULB_OUTLINE, size=18, color=color),
                content], spacing=10, vertical_alignment=ft.CrossAxisAlignment.START),
        padding=ft.Padding.symmetric(horizontal=14, vertical=11), border_radius=10,
        bgcolor=tint(color, 0.08), border=ft.Border.all(1, tint(color, 0.30)))


def b(text) -> ft.TextSpan:
    return ft.TextSpan(str(text), style=ft.TextStyle(weight=ft.FontWeight.W_700))


def s(text) -> ft.TextSpan:
    return ft.TextSpan(str(text))


def mono(text) -> ft.TextSpan:
    return ft.TextSpan(str(text), style=ft.TextStyle(font_family="monospace"))


def tile(label: str, value: str, note: str = "", unit: str = "", icon=None, help: str | None = None) -> ft.Container:
    """A number tile, drawn like the GUI's StatTile (icon + title, value, note); *help* as in panel()."""
    return ft.Container(
        ft.Column([
            ft.Row([ft.Icon(icon or icon_for(label), size=16, color=C.PRIMARY),
                    ft.Text(label, size=13, color=C.ON_SURFACE_VARIANT, weight=ft.FontWeight.W_500, expand=True),
                    *_help(help, small=True)],
                   spacing=6),
            ft.Row([ft.Text(value, size=23, weight=ft.FontWeight.W_700),
                    ft.Text(unit, size=14, color=C.ON_SURFACE_VARIANT)], spacing=6,
                   vertical_alignment=ft.CrossAxisAlignment.END),
            ft.Text(note, size=13, color=C.ON_SURFACE_VARIANT),
        ], spacing=3),
        padding=ft.Padding.symmetric(horizontal=14, vertical=11), border_radius=12, bgcolor=C.SURFACE_CONTAINER,
        border=ft.Border.all(1, C.OUTLINE_VARIANT), col={"xs": 12, "md": 6, "xl": 3},
    )


def tiles(*items) -> ft.ResponsiveRow:
    return ft.ResponsiveRow(list(items), spacing=10, run_spacing=10)


def chips(pairs: Sequence[tuple]) -> ft.Row:
    return ft.Row([ft.Container(ft.Text(spans=[ft.TextSpan(f"{k} ", style=ft.TextStyle(color=C.ON_SURFACE_VARIANT)),
                                               b(v)], size=13),
                                padding=ft.Padding.symmetric(horizontal=10, vertical=4), border_radius=20,
                                bgcolor=C.SURFACE_CONTAINER_HIGH) for k, v in pairs], wrap=True, spacing=6,
                  run_spacing=6)


def legend_key(items: Sequence[tuple]) -> ft.Row:
    return ft.Row([ft.Row([ft.Container(width=12, height=12, border_radius=3, bgcolor=c),
                           ft.Text(t, size=13, color=C.ON_SURFACE_VARIANT)], spacing=5, tight=True) for c, t in items],
                  wrap=True, spacing=14)


class DataTable:
    """Scrollable table; columns = [(key, label, digits|None)]; rows = list of dicts."""

    def __init__(self, app, columns: Sequence[tuple], rows: List[dict], *, on_row_click: Callable | None = None,
                 caption: str | None = None, max_rows: int = 400, height: float | None = 320,
                 selected: Optional[int] = None, export_name: str = "table"):
        self.app = app
        self.columns, self.rows = list(columns), rows
        self.export_name = export_name
        shown = rows[:max_rows]
        dt = ft.DataTable(
            columns=[ft.DataColumn(ft.Text(lab, size=13, weight=ft.FontWeight.W_600),
                                   numeric=dig is not None) for _, lab, dig in self.columns],
            rows=[ft.DataRow(
                cells=[ft.DataCell(ft.Text(self._fmt(r.get(k), dig), size=14, selectable=True,
                                           font_family="monospace" if dig is not None else None))
                       for k, _, dig in self.columns],
                selected=(i == selected), on_select_change=(lambda e, i=i: on_row_click(i)) if on_row_click else None,
            ) for i, r in enumerate(shown)],
            heading_row_height=34, data_row_min_height=28, data_row_max_height=40, column_spacing=18,
            horizontal_margin=10, divider_thickness=0.5, show_checkbox_column=False,
        )
        foot = []
        if caption:
            foot.append(ft.Text(caption, size=13, color=C.ON_SURFACE_VARIANT, expand=True))
        if len(rows) > max_rows:
            foot.append(ft.Text(f"showing {max_rows} of {len(rows)} rows", size=13, color=C.ON_SURFACE_VARIANT))
        foot.append(ft.TextButton("CSV", icon=ft.Icons.DOWNLOAD_OUTLINED, on_click=self._export))
        self.control = ft.Column([
            ft.Container(ft.Column([ft.Row([dt], scroll=ft.ScrollMode.AUTO)], scroll=ft.ScrollMode.AUTO),
                         height=min(height, 40 + 32 * len(shown)) if height else None, border_radius=10,
                         border=ft.Border.all(1, C.OUTLINE_VARIANT)),
            ft.Row(foot, vertical_alignment=ft.CrossAxisAlignment.CENTER),
        ], spacing=4)

    @staticmethod
    def _fmt(v, digits) -> str:
        if v is None:
            return "—"
        if isinstance(v, bool):
            return "yes" if v else "no"
        if digits is not None and isinstance(v, (int, float)):
            return fmt(v, digits) if isinstance(v, float) else str(v)
        return str(v)

    async def _export(self, e=None):
        buf = io.StringIO()
        w = csv.writer(buf)
        w.writerow([lab for _, lab, _ in self.columns])
        for r in self.rows:
            w.writerow(["" if r.get(k) is None else r.get(k) for k, _, _ in self.columns])
        await save_bytes(self.app, buf.getvalue().encode(), f"{self.export_name}.csv")


async def save_bytes(app, data: bytes, name: str) -> None:
    ext = name.rsplit(".", 1)[-1] if "." in name else None
    path = await app.pick("save", title=f"Save {name}", file_name=name, exts=[ext] if ext else None)
    if path:
        try:
            with open(path, "wb") as f:
                f.write(data)
        except OSError as exc:
            app.toast(f"Could not save {path}: {exc}", "error")
            return
        app.saved(path)


# ── sequence ribbon ─────────────────────────────────────────────────────────

class Ribbon:
    def __init__(self, ctx, sequence: Optional[str], classes: List[str], title: str = "Sequence", note: str = "",
                 help: str | None = None):
        self.ctx = ctx
        self.sequence, self.classes = sequence, classes
        t = ctx.tokens
        n = len(classes)
        tick = 25 if n > 150 else 10 if n > 60 else 5
        self.head_info = ft.Text(note, size=13, color=C.ON_SURFACE_VARIANT)
        counts = {c: classes.count(c) for c in CLASS_ORDER if classes.count(c)}
        self._swatches: list = []      # (container, class): recoloured when the palette changes

        def swatch(cls, **kw):
            box = ft.Container(bgcolor=t.classes[cls], **kw)
            self._swatches.append((box, cls))
            return box
        key = ft.Row([ft.Row([swatch(c, width=10, height=10, border_radius=3),
                              ft.Text(f"{CLASS_LABEL[c]} ", size=13, color=C.ON_SURFACE_VARIANT),
                              ft.Text(str(k), size=13, weight=ft.FontWeight.W_700)], spacing=4,
                             tooltip=CLASS_HINT[c], tight=True) for c, k in counts.items()], spacing=12, wrap=True)
        self.cells = []
        for i, cls in enumerate(classes):
            r = i + 1
            aa = sequence[i] if sequence and i < len(sequence) else "·"
            cell = ft.Container(
                ft.Column([
                    swatch(cls, height=14, border_radius=3),
                    ft.Text(aa if n <= 220 else "", size=12, font_family="monospace", text_align=ft.TextAlign.CENTER),
                    ft.Text(str(r) if (r == 1 or r % tick == 0) else "", size=12, color=C.ON_SURFACE_VARIANT,
                            text_align=ft.TextAlign.CENTER, no_wrap=True),
                ], spacing=1, horizontal_alignment=ft.CrossAxisAlignment.CENTER),
                width=15, padding=ft.Padding.symmetric(horizontal=1, vertical=2), border_radius=4,
                tooltip=f"{aa}{r} — {CLASS_LABEL[cls]}",
                on_hover=lambda e, r=r: ctx.state.set_focus(r if e.data in (True, "true") else None, "ribbon"),
                on_click=lambda e, r=r: ctx.state.set_pinned(None if ctx.state.pinned == r else r),
            )
            self.cells.append(cell)
        self.control = ft.Container(
            ft.Column([
                ft.Row([ft.Text(title, size=15, weight=ft.FontWeight.W_600),
                        ft.Container(self.head_info, expand=True), *_help(help)], spacing=12),
                key,
                ft.Row(self.cells, spacing=1, scroll=ft.ScrollMode.AUTO),
            ], spacing=6),
            padding=12, border_radius=12, bgcolor=C.SURFACE_CONTAINER_LOW, border=ft.Border.all(1, C.OUTLINE_VARIANT),
        )
        self._last = (None, None)
        self.note = note
        ctx.state.on("focus", self._refresh)
        ctx.state.on("theme", self._recolour)

    def _recolour(self):
        t = self.ctx.tokens
        for box, cls in self._swatches:
            box.bgcolor = t.classes[cls]
        _safe_update(self.control)

    def _refresh(self):
        st = self.ctx.state
        cur = (st.focus, st.pinned)
        if cur == self._last:
            return
        changed = set(x for x in (*self._last, *cur) if x)
        self._last = cur
        for r in changed:
            if 1 <= r <= len(self.cells):
                c = self.cells[r - 1]
                warm = self.ctx.tokens.warm
                c.bgcolor = tint(warm, 0.25) if r == st.focus else None
                c.border = ft.Border.all(1.5, warm) if r == st.pinned else None
                _safe_update(c)
        f = st.focus
        if f and 1 <= f <= len(self.classes):
            aa = self.sequence[f - 1] if self.sequence else ""
            self.head_info.value = f"{aa}{f} · {CLASS_LABEL[self.classes[f - 1]]}"
        else:
            self.head_info.value = self.note
        _safe_update(self.head_info)
