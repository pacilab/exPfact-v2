"""
Console panel for the Flet GUI.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Collapsible bottom panel showing streamed script output. Lines are
    buffered and flushed to the UI at most ~10 times a second so verbose
    scripts do not flood the Flet connection.
"""

from __future__ import annotations

import asyncio
import os
from datetime import datetime
from typing import List, Tuple

import flet as ft

from ui.theme import ACCENT, C, ERR, MONO, OK, WARN

MAX_LINES = 4000
COLORS = {"cmd": ACCENT, "err": ERR, "ok": OK, "warn": WARN, "info": None, "out": None}


class Console:
    def __init__(self, app):
        self.app = app
        self.lines: List[Tuple[str, str]] = []
        self._pending: List[Tuple[str, str]] = []
        self._flush_scheduled = False
        self.expanded = False
        self.height = 240

        self.view = ft.ListView(expand=True, spacing=1, auto_scroll=True,
                                padding=ft.Padding.symmetric(horizontal=14, vertical=8))
        self.count = ft.Text("", size=13, color=C.ON_SURFACE_VARIANT)
        self.toggle_btn = ft.IconButton(ft.Icons.KEYBOARD_ARROW_UP, icon_size=18, tooltip="Show / hide console",
                                        on_click=lambda e: self.toggle())
        self.unread = ft.Container(width=8, height=8, border_radius=4, bgcolor=ACCENT, visible=False)
        header = ft.Container(
            ft.Row([
                ft.Icon(ft.Icons.TERMINAL, size=16, color=C.PRIMARY),
                ft.Text("Console", size=15, weight=ft.FontWeight.W_600),
                self.unread, self.count,
                ft.Container(expand=True),
                ft.IconButton(ft.Icons.SAVE_OUTLINED, icon_size=17, tooltip="Save session to logs folder",
                              on_click=self._save),
                ft.IconButton(ft.Icons.DELETE_SWEEP_OUTLINED, icon_size=17, tooltip="Clear console",
                              on_click=self._clear),
                self.toggle_btn,
            ], spacing=6, vertical_alignment=ft.CrossAxisAlignment.CENTER),
            padding=ft.Padding.only(left=14, right=6, top=2, bottom=2),
            on_click=lambda e: self.toggle() if not self.expanded else None,
        )
        self.body = ft.Container(self.view, height=0, animate=ft.Animation(220, ft.AnimationCurve.EASE_OUT),
                                 bgcolor=C.SURFACE_CONTAINER_LOWEST)
        self.control = ft.Container(
            ft.Column([header, self.body], spacing=0),
            border=ft.Border.only(top=ft.BorderSide(1, C.OUTLINE_VARIANT)),
            bgcolor=C.SURFACE_CONTAINER_LOW,
        )
        self._update_count()

    # ── public ──────────────────────────────────────────────────────────────
    def write(self, text: str, kind: str = "out") -> None:
        for line in str(text).splitlines() or [""]:
            self._pending.append((line, kind))
        if len(self._pending) > MAX_LINES:     # a burst larger than the view keeps only its tail
            del self._pending[: len(self._pending) - MAX_LINES]
        if not self._flush_scheduled:
            self._flush_scheduled = True
            self.app.page.run_task(self._flush_later)

    def toggle(self, show: bool | None = None) -> None:
        self.expanded = (not self.expanded) if show is None else show
        self.body.height = self.height if self.expanded else 0
        self.toggle_btn.icon = ft.Icons.KEYBOARD_ARROW_DOWN if self.expanded else ft.Icons.KEYBOARD_ARROW_UP
        if self.expanded:
            self.unread.visible = False
        self.control.update()

    # ── internals ───────────────────────────────────────────────────────────
    async def _flush_later(self):
        await asyncio.sleep(0.1)
        self._flush_scheduled = False
        batch, self._pending = self._pending, []
        if not batch:
            return
        self.lines.extend(batch)
        self.view.controls.extend(self._line(t, k) for t, k in batch)
        overflow = len(self.view.controls) - MAX_LINES
        if overflow > 0:
            del self.view.controls[:overflow]
            del self.lines[:overflow]
        if not self.expanded:
            self.unread.visible = True
        self._update_count()
        self.control.update()

    def _line(self, text: str, kind: str) -> ft.Text:
        color = COLORS.get(kind)
        weight = ft.FontWeight.W_600 if kind in ("cmd", "ok") else None
        return ft.Text(text, font_family=MONO, size=14, color=color, weight=weight, selectable=True,
                       no_wrap=False)

    def _update_count(self) -> None:
        n = len(self.lines)
        self.count.value = f"{n} line{'s' if n != 1 else ''}"

    def _clear(self, e=None) -> None:
        self.lines.clear()
        self.view.controls.clear()
        self._update_count()
        self.control.update()

    def _save(self, e=None) -> None:
        if not self.lines:
            self.app.toast("The console is empty.", "info")
            return
        save_dir = self.app.settings.logs_dir
        os.makedirs(save_dir, exist_ok=True)
        path = os.path.join(save_dir, f"session_{datetime.now():%Y%m%d_%H%M%S}.txt")
        try:
            with open(path, "w", encoding="utf-8") as f:
                f.write("\n".join(t for t, _ in self.lines))
            self.app.toast(f"Session saved to {path}", "ok")
        except OSError as exc:
            self.app.toast(f"Could not save session: {exc}", "error")
