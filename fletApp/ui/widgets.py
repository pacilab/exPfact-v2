"""
Reusable form widgets for the Flet GUI.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Small composition wrappers around Flet controls: section cards, file
    pickers with validation, numeric fields with range checks, dropdowns,
    segmented choices, switches, stat tiles and an editable path list.
    Each wrapper exposes `.control` (the Flet control to place in a layout)
    and a `.value` property.
"""

from __future__ import annotations

import inspect
import os
from typing import Callable, Iterable, List, Optional, Sequence, Tuple

import flet as ft

from ui.theme import C, RADIUS, tint


async def _call(cb: Optional[Callable], *args) -> None:
    if cb is None:
        return
    res = cb(*args)
    if inspect.isawaitable(res):
        await res


def is_live(c) -> bool:
    """True if *c* is on the page now. Flet keeps a removed control's parent link, so walking parents
    is not enough; the session's index holds exactly the controls the window knows."""
    try:
        return c.page.session.index.get(c._i) is c
    except (RuntimeError, AttributeError):
        return False


def _safe_update(*controls) -> None:
    for c in controls:
        if not is_live(c):
            continue  # not mounted yet, or already removed from the page
        try:
            c.update()
        except RuntimeError:
            pass


# ── layout ──────────────────────────────────────────────────────────────────

def section(title: str, icon, controls: Sequence[ft.Control], *, subtitle: str | None = None,
            trailing: ft.Control | None = None, expand=None, visible: bool = True,
            padding: int = 16) -> ft.Container:
    header = ft.Row(
        [
            ft.Container(ft.Icon(icon, size=18, color=C.PRIMARY), width=32, height=32,
                         border_radius=9, bgcolor=C.PRIMARY_CONTAINER,
                         alignment=ft.Alignment.CENTER),
            ft.Column([ft.Text(title, size=16, weight=ft.FontWeight.W_600)]
                      + ([ft.Text(subtitle, size=13, color=C.ON_SURFACE_VARIANT)] if subtitle else []),
                      spacing=0, expand=True),
        ] + ([trailing] if trailing else []),
        spacing=10, vertical_alignment=ft.CrossAxisAlignment.CENTER,
    )
    return ft.Container(
        content=ft.Column([header, *controls], spacing=12),
        padding=padding, border_radius=RADIUS, bgcolor=C.SURFACE_CONTAINER_LOW,
        border=ft.Border.all(1, C.OUTLINE_VARIANT), expand=expand, visible=visible,
    )


def hint(text: str, *, icon=ft.Icons.INFO_OUTLINE, color=None, visible: bool = True) -> ft.Row:
    return ft.Row(
        [ft.Icon(icon, size=15, color=color or C.ON_SURFACE_VARIANT),
         ft.Text(text, size=14, color=color or C.ON_SURFACE_VARIANT, expand=True)],
        spacing=6, vertical_alignment=ft.CrossAxisAlignment.START, visible=visible,
    )


def callout(text: str, kind: str = "info", visible: bool = True) -> ft.Container:
    color = {"info": C.PRIMARY, "warn": "#E67700", "error": "#E03131", "ok": "#2F9E44"}[kind]
    icon = {"info": ft.Icons.INFO_OUTLINE, "warn": ft.Icons.WARNING_AMBER_ROUNDED,
            "error": ft.Icons.ERROR_OUTLINE, "ok": ft.Icons.CHECK_CIRCLE_OUTLINE}[kind]
    txt = ft.Text(text, size=14, expand=True)
    box = ft.Container(
        ft.Row([ft.Icon(icon, size=16, color=color), txt], spacing=8,
               vertical_alignment=ft.CrossAxisAlignment.START),
        padding=ft.Padding.symmetric(horizontal=12, vertical=9), border_radius=10,
        bgcolor=tint(color, 0.10), border=ft.Border.all(1, tint(color, 0.35)), visible=visible,
    )
    box.data = txt
    return box


def row(*controls, spacing: int = 12, align_top: bool = True) -> ft.Row:
    return ft.Row(list(controls), spacing=spacing,
                  vertical_alignment=ft.CrossAxisAlignment.START if align_top else ft.CrossAxisAlignment.CENTER)


def label(text: str) -> ft.Text:
    return ft.Text(text, size=14, weight=ft.FontWeight.W_500, color=C.ON_SURFACE_VARIANT)


# ── inputs ──────────────────────────────────────────────────────────────────

class FileField:
    """Path text field with a browse button and existence check."""

    def __init__(self, app, label_text: str, *, exts: Iterable[str] | None = None,
                 mode: str = "file", value: str = "", hint_text: str | None = None,
                 tooltip: str | None = None, on_change: Callable | None = None,
                 must_exist: bool = True, dialog_title: str | None = None, save_name: str | None = None):
        self.app = app
        self.mode = mode
        self.exts = list(exts) if exts else None
        self.on_change = on_change
        self.must_exist = must_exist and mode != "save"
        self.dialog_title = dialog_title or label_text
        self.save_name = save_name
        icon = ft.Icons.FOLDER_OPEN_OUTLINED if mode == "dir" else (
            ft.Icons.SAVE_AS_OUTLINED if mode == "save" else ft.Icons.UPLOAD_FILE_OUTLINED)
        self.tf = ft.TextField(
            label=label_text, value=value, dense=True, expand=True, text_size=15,
            hint_text=hint_text, tooltip=tooltip, on_blur=self._typed, on_submit=self._typed,
        )
        self.btn = ft.IconButton(icon, tooltip="Browse…", on_click=self._browse,
                                 style=ft.ButtonStyle(shape=ft.RoundedRectangleBorder(radius=10)))
        self.control = ft.Row([self.tf, self.btn], spacing=4,
                              vertical_alignment=ft.CrossAxisAlignment.START)
        self._last = value

    @property
    def value(self) -> str:
        return (self.tf.value or "").strip()

    @value.setter
    def value(self, v: str) -> None:
        self.tf.value = v or ""
        self._last = self.tf.value
        self._validate()
        _safe_update(self.tf)

    @property
    def disabled(self) -> bool:
        return bool(self.tf.disabled)

    @disabled.setter
    def disabled(self, v: bool) -> None:
        self.tf.disabled = v
        self.btn.disabled = v
        _safe_update(self.tf, self.btn)

    def _validate(self) -> bool:
        v = self.value
        ok = True
        if v and self.must_exist:
            ok = os.path.isdir(v) if self.mode == "dir" else os.path.isfile(v)
        self.tf.error = None if ok else ("Folder not found" if self.mode == "dir" else "File not found")
        return ok

    async def _typed(self, e=None):
        self._validate()
        _safe_update(self.tf)
        if self.value != self._last:
            self._last = self.value
            await _call(self.on_change, self.value)

    async def _browse(self, e=None):
        path = await self.app.pick(self.mode, title=self.dialog_title, exts=self.exts,
                                   file_name=self.save_name)
        if path:
            self.tf.value = path
            self._validate()
            _safe_update(self.tf)
            self._last = path
            await _call(self.on_change, path)


class NumberField:
    """Numeric text field with type and range validation."""

    def __init__(self, label_text: str, value: float | int, *, integer: bool = False,
                 min_value: float | None = None, max_value: float | None = None,
                 suffix: str | None = None, tooltip: str | None = None, width: float | None = None,
                 fmt: str | None = None, on_change: Callable | None = None, expand=None,
                 allow_text: Sequence[str] = ()):
        self.integer = integer
        self.min_value, self.max_value = min_value, max_value
        self.fmt = fmt
        self.on_change = on_change
        self.allow_text = tuple(allow_text)
        self.tf = ft.TextField(
            label=label_text, value=self._format(value), dense=True, text_size=15,
            suffix=suffix, tooltip=tooltip, width=width, expand=expand if width is None else None,
            keyboard_type=ft.KeyboardType.NUMBER, on_change=self._changed,
        )
        self.control = self.tf

    def _format(self, v) -> str:
        if isinstance(v, str):
            return v
        if self.fmt:
            return format(v, self.fmt)
        return str(int(v)) if self.integer else f"{v:g}"

    def _parse(self) -> Tuple[Optional[float], Optional[str]]:
        raw = (self.tf.value or "").strip()
        if raw.lower() in self.allow_text:
            return None, None
        try:
            v = int(raw) if self.integer else float(raw)
        except ValueError:
            return None, "Enter a whole number" if self.integer else "Enter a number"
        if self.min_value is not None and v < self.min_value:
            return None, f"Must be ≥ {self.min_value:g}"
        if self.max_value is not None and v > self.max_value:
            return None, f"Must be ≤ {self.max_value:g}"
        return v, None

    async def _changed(self, e=None):
        _, err = self._parse()
        self.tf.error = err
        _safe_update(self.tf)
        if err is None:
            await _call(self.on_change, self.text)

    @property
    def valid(self) -> bool:
        return self._parse()[1] is None

    @property
    def value(self):
        v, err = self._parse()
        if err:
            raise ValueError(f"{self.tf.label}: {err}")
        return v

    @value.setter
    def value(self, v) -> None:
        self.tf.value = self._format(v)
        self.tf.error = None
        _safe_update(self.tf)

    @property
    def text(self) -> str:
        return (self.tf.value or "").strip()

    @property
    def disabled(self) -> bool:
        return bool(self.tf.disabled)

    @disabled.setter
    def disabled(self, v: bool) -> None:
        self.tf.disabled = v
        _safe_update(self.tf)


class TextInput:
    def __init__(self, label_text: str, value: str = "", *, hint_text: str | None = None,
                 tooltip: str | None = None, on_change: Callable | None = None, width=None,
                 expand=None, multiline: bool = False):
        self.on_change = on_change
        self.tf = ft.TextField(label=label_text, value=value, dense=True, text_size=15,
                               hint_text=hint_text, tooltip=tooltip, width=width,
                               expand=expand if width is None else None, multiline=multiline,
                               on_change=self._changed)
        self.control = self.tf

    async def _changed(self, e=None):
        await _call(self.on_change, self.value)

    @property
    def value(self) -> str:
        return (self.tf.value or "").strip()

    @value.setter
    def value(self, v: str) -> None:
        self.tf.value = v or ""
        _safe_update(self.tf)


class Select:
    """Dropdown keyed by value; options are (key, text) pairs or plain strings."""

    def __init__(self, label_text: str, options: Sequence, value: str | None = None, *,
                 on_change: Callable | None = None, width=None, expand=None, tooltip: str | None = None):
        self.on_change = on_change
        self.dd = ft.Dropdown(label=label_text, options=self._opts(options), dense=True,
                              text_size=15, width=width, expand=expand if width is None else None,
                              tooltip=tooltip, on_select=self._changed)
        self.dd.value = value if value is not None else (self.dd.options[0].key if self.dd.options else None)
        self.control = self.dd

    @staticmethod
    def _opts(options) -> List[ft.DropdownOption]:
        out = []
        for o in options:
            k, t = (o, o) if isinstance(o, str) else o
            out.append(ft.DropdownOption(key=k, text=t))
        return out

    def set_options(self, options, value: str | None = None) -> None:
        self.dd.options = self._opts(options)
        keys = [o.key for o in self.dd.options]
        self.dd.value = value if value in keys else (keys[0] if keys else None)
        _safe_update(self.dd)

    async def _changed(self, e=None):
        await _call(self.on_change, self.value)

    @property
    def value(self) -> str:
        return self.dd.value or ""

    @value.setter
    def value(self, v: str) -> None:
        self.dd.value = v
        _safe_update(self.dd)

    @property
    def disabled(self) -> bool:
        return bool(self.dd.disabled)

    @disabled.setter
    def disabled(self, v: bool) -> None:
        self.dd.disabled = v
        _safe_update(self.dd)


class Choice:
    """Single-select segmented button."""

    def __init__(self, options: Sequence, value: str, *, on_change: Callable | None = None,
                 label_text: str | None = None, icons: dict | None = None):
        self.on_change = on_change
        segs = []
        for o in options:
            k, t = (o, o) if isinstance(o, str) else o
            segs.append(ft.Segment(value=k, label=ft.Text(t, size=14),
                                   icon=(icons or {}).get(k)))
        self.sb = ft.SegmentedButton(segments=segs, selected=[value], show_selected_icon=False,
                                     on_change=self._changed,
                                     style=ft.ButtonStyle(visual_density=ft.VisualDensity.COMPACT,
                                                          shape=ft.RoundedRectangleBorder(radius=10)))
        self.control = ft.Column([label(label_text), self.sb], spacing=6) if label_text else self.sb

    async def _changed(self, e=None):
        await _call(self.on_change, self.value)

    @property
    def value(self) -> str:
        return self.sb.selected[0] if self.sb.selected else ""

    @value.setter
    def value(self, v: str) -> None:
        self.sb.selected = [v]
        _safe_update(self.sb)

    @property
    def disabled(self) -> bool:
        return bool(self.sb.disabled)

    @disabled.setter
    def disabled(self, v: bool) -> None:
        self.sb.disabled = v
        _safe_update(self.sb)


class TabStrip:
    """Tabs as pills that wrap onto a second line when they do not fit (same interface as Choice)."""

    def __init__(self, options: Sequence, value: str, *, on_change: Callable | None = None):
        self.on_change = on_change
        self._value = value
        self.pills = {}
        for k, text in options:
            t = ft.Text(text, size=14, weight=ft.FontWeight.W_500)
            self.pills[k] = (ft.Container(t, padding=ft.Padding.symmetric(horizontal=14, vertical=7),
                                          border_radius=18, on_click=self._handler(k)), t)
        self.control = ft.Row([p for p, _ in self.pills.values()], wrap=True, spacing=6, run_spacing=6)
        self._paint()

    def _paint(self):
        for k, (pill, t) in self.pills.items():
            on = k == self._value
            pill.bgcolor = C.SECONDARY_CONTAINER if on else None
            pill.border = ft.Border.all(1, C.OUTLINE if on else C.OUTLINE_VARIANT)
            t.weight = ft.FontWeight.W_700 if on else ft.FontWeight.W_500
            t.color = C.ON_SECONDARY_CONTAINER if on else C.ON_SURFACE_VARIANT

    def _handler(self, k):
        async def clicked(e):          # an async handler, so Flet awaits it (a lambda would drop the coroutine)
            await self._clicked(k)
        return clicked

    async def _clicked(self, k):
        if k == self._value:
            return
        self.value = k
        await _call(self.on_change, k)

    @property
    def value(self) -> str:
        return self._value

    @value.setter
    def value(self, v: str) -> None:
        self._value = v
        self._paint()
        _safe_update(self.control)


class Toggle:
    def __init__(self, label_text: str, value: bool = False, *, on_change: Callable | None = None,
                 tooltip: str | None = None):
        self.on_change = on_change
        self.sw = ft.Switch(label=label_text, value=value, on_change=self._changed, tooltip=tooltip,
                            label_text_style=ft.TextStyle(size=15))
        self.control = self.sw

    async def _changed(self, e=None):
        await _call(self.on_change, self.value)

    @property
    def value(self) -> bool:
        return bool(self.sw.value)

    @value.setter
    def value(self, v: bool) -> None:
        self.sw.value = bool(v)
        _safe_update(self.sw)

    @property
    def disabled(self) -> bool:
        return bool(self.sw.disabled)

    @disabled.setter
    def disabled(self, v: bool) -> None:
        self.sw.disabled = v
        _safe_update(self.sw)


class Check:
    def __init__(self, label_text: str, value: bool = False, *, on_change: Callable | None = None,
                 tooltip: str | None = None):
        self.on_change = on_change
        self.cb = ft.Checkbox(label=label_text, value=value, on_change=self._changed, tooltip=tooltip,
                              label_style=ft.TextStyle(size=15))
        self.control = self.cb

    async def _changed(self, e=None):
        await _call(self.on_change, self.value)

    @property
    def value(self) -> bool:
        return bool(self.cb.value)

    @value.setter
    def value(self, v: bool) -> None:
        self.cb.value = bool(v)
        _safe_update(self.cb)

    @property
    def disabled(self) -> bool:
        return bool(self.cb.disabled)

    @disabled.setter
    def disabled(self, v: bool) -> None:
        self.cb.disabled = v
        _safe_update(self.cb)


def set_visible(visible: bool, *controls) -> None:
    for c in controls:
        c.visible = visible
    _safe_update(*controls)


# ── display ─────────────────────────────────────────────────────────────────

class StatTile:
    def __init__(self, title: str, icon, *, tooltip: str | None = None):
        self.value_t = ft.Text("—", size=23, weight=ft.FontWeight.W_700)
        self.sub_t = ft.Text("", size=13, color=C.ON_SURFACE_VARIANT, max_lines=2,
                             overflow=ft.TextOverflow.ELLIPSIS)
        self.icon = ft.Icon(icon, size=16, color=C.PRIMARY)
        self.control = ft.Container(
            ft.Column([
                ft.Row([self.icon, ft.Text(title, size=13, color=C.ON_SURFACE_VARIANT,
                                           weight=ft.FontWeight.W_500)], spacing=6),
                self.value_t, self.sub_t,
            ], spacing=2),
            padding=ft.Padding.symmetric(horizontal=14, vertical=11), border_radius=12,
            bgcolor=C.SURFACE_CONTAINER, border=ft.Border.all(1, C.OUTLINE_VARIANT),
            tooltip=tooltip, expand=True,
        )

    def set(self, value: str, sub: str = "", color: str | None = None) -> None:
        self.value_t.value = value
        self.value_t.color = color
        self.sub_t.value = sub
        _safe_update(self.value_t, self.sub_t)


class PathList:
    """Editable list of (path, label) entries for result folders / pfact files."""

    def __init__(self, app, *, mode: str = "dir", exts: Iterable[str] | None = None,
                 add_text: str = "Add folder", empty_text: str = "Nothing added yet",
                 ask_label: bool = True, dialog_title: str = "Select"):
        self.app = app
        self.mode = mode
        self.exts = list(exts) if exts else None
        self.ask_label = ask_label
        self.dialog_title = dialog_title
        self.items: List[Tuple[str, str]] = []
        self.list = ft.Column(spacing=6)
        self.empty = ft.Container(
            ft.Row([ft.Icon(ft.Icons.INBOX_OUTLINED, size=18, color=C.ON_SURFACE_VARIANT),
                    ft.Text(empty_text, size=14, color=C.ON_SURFACE_VARIANT)], spacing=8),
            padding=12, border_radius=10, border=ft.Border.all(1, C.OUTLINE_VARIANT),
        )
        add_icon = ft.Icons.CREATE_NEW_FOLDER_OUTLINED if mode == "dir" else ft.Icons.NOTE_ADD_OUTLINED
        self.add_btn = ft.FilledTonalButton(add_text, icon=add_icon, on_click=self._add)
        self.clear_btn = ft.TextButton("Clear all", icon=ft.Icons.CLEAR_ALL, on_click=self._clear)
        self.control = ft.Column([self.empty, self.list, ft.Row([self.add_btn, self.clear_btn])],
                                 spacing=8)

    @property
    def paths(self) -> List[str]:
        return [p for p, _ in self.items]

    @property
    def labels(self) -> List[str]:
        return [l for _, l in self.items]

    def _render(self) -> None:
        self.list.controls = [self._tile(i, p, l) for i, (p, l) in enumerate(self.items)]
        self.empty.visible = not self.items
        _safe_update(self.list, self.empty)

    def _tile(self, i: int, path: str, lab: str) -> ft.Control:
        return ft.Container(
            ft.Row([
                ft.Icon(ft.Icons.FOLDER_OUTLINED if self.mode == "dir" else ft.Icons.DESCRIPTION_OUTLINED,
                        size=18, color=C.PRIMARY),
                ft.Column([ft.Text(lab, size=15, weight=ft.FontWeight.W_600),
                           ft.Text(path, size=13, color=C.ON_SURFACE_VARIANT, max_lines=1,
                                   overflow=ft.TextOverflow.ELLIPSIS, tooltip=path)],
                          spacing=0, expand=True),
                ft.IconButton(ft.Icons.EDIT_OUTLINED, icon_size=17, tooltip="Edit label",
                              on_click=lambda e, i=i: self.app.page.run_task(self._edit, i)),
                ft.IconButton(ft.Icons.CLOSE, icon_size=17, tooltip="Remove",
                              on_click=lambda e, i=i: self._remove(i)),
            ], spacing=8),
            padding=ft.Padding.only(left=12, right=4, top=4, bottom=4), border_radius=10,
            bgcolor=C.SURFACE_CONTAINER, border=ft.Border.all(1, C.OUTLINE_VARIANT),
        )

    async def _add(self, e=None):
        if self.mode == "dir":
            path = await self.app.pick("dir", title=self.dialog_title,
                                       initial=self.app.settings.results_dir)
            paths = [path] if path else []
        else:
            paths = await self.app.pick("files", title=self.dialog_title, exts=self.exts,
                                        initial=self.app.settings.results_dir) or []
        for path in paths:
            if path in self.paths:
                self.app.toast(f"Already in the list: {os.path.basename(path)}", "warn")
                continue
            default = os.path.basename(path.rstrip("/")) if self.mode == "dir" else \
                os.path.splitext(os.path.basename(path))[0]
            lab = default
            if self.ask_label:
                lab = await self.app.prompt("Set label", "Label used in plot legends", default)
                if not lab:
                    continue
            self.items.append((path, lab))
        self._render()

    async def _edit(self, i: int):
        path, old = self.items[i]
        new = await self.app.prompt("Edit label", path, old)
        if new:
            self.items[i] = (path, new)
            self._render()

    def _remove(self, i: int) -> None:
        self.items.pop(i)
        self._render()

    def _clear(self, e=None) -> None:
        self.items.clear()
        self._render()

    def add_raw(self, path: str, lab: str | None = None) -> None:
        self.items.append((path, lab or os.path.basename(path)))
        self._render()


def run_button(text: str, on_click, icon=ft.Icons.PLAY_ARROW_ROUNDED) -> ft.FilledButton:
    return ft.FilledButton(
        text, icon=icon, on_click=on_click, height=44,
        style=ft.ButtonStyle(shape=ft.RoundedRectangleBorder(radius=12),
                             padding=ft.Padding.symmetric(horizontal=22)),
    )


def action_bar(*controls, note: ft.Control | None = None) -> ft.Container:
    return ft.Container(
        ft.Row(([note] if note else []) + [ft.Container(expand=True), *controls],
               vertical_alignment=ft.CrossAxisAlignment.CENTER, spacing=10),
        padding=ft.Padding.symmetric(horizontal=20, vertical=12),
        border=ft.Border.only(top=ft.BorderSide(1, C.OUTLINE_VARIANT)),
        bgcolor=C.SURFACE_CONTAINER_LOW,
    )


class ImageView:
    """PNG viewer with a placeholder state and an enlarge-on-click dialog."""

    def __init__(self, app, placeholder: str = "Nothing to show yet", height: float | None = None,
                 icon=ft.Icons.INSERT_CHART_OUTLINED):
        self.app = app
        self.png: Optional[bytes] = None
        self.title = ""
        self.img = ft.Image(src=b"", fit=ft.BoxFit.CONTAIN, visible=False, gapless_playback=True)
        self.ph_text = ft.Text(placeholder, size=15, color=C.ON_SURFACE_VARIANT,
                               text_align=ft.TextAlign.CENTER)
        self.ph = ft.Column([ft.Icon(icon, size=42, color=C.OUTLINE), self.ph_text],
                            horizontal_alignment=ft.CrossAxisAlignment.CENTER,
                            alignment=ft.MainAxisAlignment.CENTER, spacing=8)
        self.ring = ft.ProgressRing(width=26, height=26, stroke_width=3, visible=False)
        self.control = ft.Container(
            ft.Stack([
                ft.Container(self.ph, alignment=ft.Alignment.CENTER, expand=True),
                ft.Container(self.img, alignment=ft.Alignment.CENTER, expand=True,
                             on_click=self._enlarge, tooltip="Click to enlarge"),
                ft.Container(self.ring, alignment=ft.Alignment.TOP_RIGHT, padding=8),
            ], expand=True),
            height=height, expand=height is None, border_radius=12,
        )

    def busy(self, on: bool) -> None:
        self.ring.visible = on
        _safe_update(self.ring)

    def show(self, png: Optional[bytes], title: str = "") -> None:
        self.png = png
        self.title = title
        if png:
            self.img.src = png
            self.img.visible = True
            self.ph.visible = False
        else:
            self.img.visible = False
            self.ph.visible = True
        _safe_update(self.img, self.ph)

    def placeholder(self, text: str) -> None:
        self.ph_text.value = text
        self.show(None)

    async def _enlarge(self, e=None):
        if self.png:
            await self.app.show_image(self.png, self.title)


def tool_layout(form: Sequence[ft.Control], side: Sequence[ft.Control], bar: ft.Control,
                form_width: int = 560) -> ft.Column:
    """Two-column page: scrolling form on the left, results on the right, action bar below."""
    left = ft.Container(ft.Column(list(form), spacing=14, scroll=ft.ScrollMode.AUTO), width=form_width,
                        padding=ft.Padding.only(left=20, right=10, top=16, bottom=16))
    right = ft.Container(ft.Column(list(side), spacing=14, scroll=ft.ScrollMode.AUTO), expand=True,
                         padding=ft.Padding.only(left=18, right=22, top=16, bottom=16))
    return ft.Column([
        ft.Row([left, ft.VerticalDivider(width=1, color=C.OUTLINE_VARIANT), right], expand=True, spacing=0,
               vertical_alignment=ft.CrossAxisAlignment.START),
        bar,
    ], spacing=0, expand=True)


def about_card(title: str, lines: Sequence[str], icon=ft.Icons.LIGHTBULB_OUTLINE) -> ft.Container:
    return ft.Container(
        ft.Column([ft.Row([ft.Icon(icon, size=18, color=C.TERTIARY),
                           ft.Text(title, size=15, weight=ft.FontWeight.W_600)], spacing=8)]
                  + [ft.Row([ft.Text("•", size=14, color=C.ON_SURFACE_VARIANT),
                             ft.Text(l, size=14, color=C.ON_SURFACE_VARIANT, expand=True)], spacing=6,
                            vertical_alignment=ft.CrossAxisAlignment.START) for l in lines], spacing=6),
        padding=16, border_radius=14, bgcolor=tint("#7048E8", 0.06), border=ft.Border.all(1, C.OUTLINE_VARIANT),
    )
