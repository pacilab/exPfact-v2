"""
Application shell for the Flet GUI.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Builds the landscape layout (navigation rail on the left, page header,
    page body, collapsible console at the bottom) and provides the services
    every page uses: file/folder pickers, dialogs and toasts, the shared
    settings object and the single-slot script runner.
"""

from __future__ import annotations

import asyncio
import logging
import os
import traceback
import weakref
from typing import List, Optional, Sequence

import flet as ft

from services import palettes
from services.progress import format_eta
from services.runner import JobResult, ScriptRunner, fmt_elapsed
from services.settings import Settings
from ui.console import Console
from ui.theme import ACCENT, C, ERR, OK, WARN, build_theme, tint
from ui.widgets import _safe_update

log = logging.getLogger("expfact.gui")

APP_TITLE = "ExPfact 2"

# Every open window (one per browser session in --web mode). The event loop has a
# single exception handler, so it routes each failed task to the App it belongs to.
_LIVE_APPS: "weakref.WeakSet[App]" = weakref.WeakSet()


def _route_task_error(loop, context) -> None:
    """Loop exception handler: report a failed background task in its own window."""
    def current_page():
        try:
            return ft.context.page
        except Exception:
            return None

    # The failed task's (or callback's) own context says which window it belongs
    # to; the ambient context may be another window's. On Python 3.12+ the loop
    # may already run this handler inside that context, which cannot be entered
    # twice; then the ambient page is the task's own.
    page = None
    thing = context.get("task") or context.get("future") or context.get("handle")
    if thing is not None and hasattr(thing, "get_context"):
        try:
            page = thing.get_context().run(current_page)
        except RuntimeError:   # that context is the one already running
            page = current_page()
    else:
        page = current_page()
    apps = list(_LIVE_APPS)
    targets = [a for a in apps if a.page is page] if page is not None else []
    if not targets and len(apps) == 1:
        targets = apps            # the desktop app: there is only one window
    if not targets:
        log.error(f"[GUI] background task (no window): {context.get('message')} {context.get('exception')!r}")
        return
    for app in targets:
        app._on_task_error(loop, context)


def safe_file_name(name: str) -> str:
    """A file name from a dataset label: only its last part, file-system safe.

    "GR1/anneal_bx_maxd · stage4_peptide_residuals.png" -> "stage4_peptide_residuals.png"."""
    import re
    last = re.split(r"[/\\]", name)[-1]
    last = last.split("·")[-1].strip()
    return re.sub(r"_+\.", ".", re.sub(r"[^\w.\-]+", "_", last)).strip("_") or "export"


class App:
    def __init__(self, page: ft.Page):
        self.page = page
        self.settings = Settings()
        self.run_buttons: List[ft.Control] = []
        self._blocked: dict = {}       # id(run button) -> why it is disabled
        self.pages = []
        self.current = 0
        self.progress = None           # object with .snapshot() -> Progress, while a fit runs
        os.makedirs(self.settings.results_dir, exist_ok=True)
        os.chdir(self.settings.results_dir)

        self.dark = self.settings.ui_get("theme", "light") == "dark"
        palettes.load_from(self.settings)
        page.title = APP_TITLE
        page.theme = build_theme()
        page.dark_theme = build_theme()
        page.theme_mode = ft.ThemeMode.DARK if self.dark else ft.ThemeMode.LIGHT
        page.padding = 0
        page.spacing = 0
        page.window.width = 1480
        page.window.height = 920
        page.window.min_width = 1100
        page.window.min_height = 680
        page.on_keyboard_event = self._on_key
        # Closing the window must not leave a fit running headless.
        page.window.prevent_close = True
        page.window.on_event = self._on_window_event
        page.on_error = self._on_client_error
        _LIVE_APPS.add(self)
        try:
            loop = asyncio.get_running_loop()
            if loop.get_exception_handler() is not _route_task_error:
                loop.set_exception_handler(_route_task_error)
        except RuntimeError:
            pass

        self.file_picker = ft.FilePicker()
        self.console = Console(self)
        self.runner = ScriptRunner(on_line=self.console.write, on_state=self._on_runner_state,
                                   log_dir=self.settings.logs_dir)

    # ── layout ──────────────────────────────────────────────────────────────
    def mount(self, pages: Sequence) -> None:
        self.pages = list(pages)
        main_pages = [p for p in self.pages if not getattr(p, "pinned_bottom", False)]
        self.bottom_pages = [p for p in self.pages if getattr(p, "pinned_bottom", False)]

        self.rail_extended = self.settings.ui_get("rail_extended", True)
        self.rail = ft.NavigationRail(
            selected_index=0, extended=self.rail_extended, min_width=76, min_extended_width=212,
            label_type=ft.NavigationRailLabelType.NONE if self.rail_extended else ft.NavigationRailLabelType.ALL,
            group_alignment=-0.85, bgcolor=C.SURFACE_CONTAINER_LOW,
            destinations=[ft.NavigationRailDestination(icon=p.icon, selected_icon=p.selected_icon,
                                                       label=p.nav_label) for p in main_pages]
            + [ft.NavigationRailDestination(icon=p.icon, selected_icon=p.selected_icon,
                                            label=p.nav_label) for p in self.bottom_pages],
            leading=self._rail_leading(),
            trailing=self._rail_trailing(),
            on_change=self._on_nav,
        )
        self.pages = main_pages + self.bottom_pages

        self.title_t = ft.Text("", size=22, weight=ft.FontWeight.W_700)
        self.subtitle_t = ft.Text("", size=14, color=C.ON_SURFACE_VARIANT)
        self.status = self._status_pill()
        self.header_slot = ft.Container()      # page-specific controls (e.g. DIVE's view switch)
        self.theme_btn = ft.IconButton(ft.Icons.DARK_MODE_OUTLINED if not self.dark else ft.Icons.LIGHT_MODE_OUTLINED,
                                       tooltip="Toggle light / dark", on_click=self._toggle_theme)
        header = ft.Container(
            ft.Row([
                ft.Column([self.title_t, self.subtitle_t], spacing=0, expand=True),
                self.header_slot,
                self.status,
                ft.IconButton(ft.Icons.FOLDER_OPEN_OUTLINED, tooltip="Open results folder",
                              on_click=lambda e: self.open_folder(self.settings.results_dir)),
                ft.IconButton(ft.Icons.TERMINAL, tooltip="Show / hide console  (Ctrl+`)",
                              on_click=lambda e: self.console.toggle()),
                self.theme_btn,
            ], vertical_alignment=ft.CrossAxisAlignment.CENTER, spacing=4),
            padding=ft.Padding.only(left=24, right=14, top=14, bottom=12),
            border=ft.Border.only(bottom=ft.BorderSide(1, C.OUTLINE_VARIANT)),
        )

        self.body = ft.Stack([ft.Container(p.control, expand=True, visible=(i == 0))
                              for i, p in enumerate(self.pages)], expand=True)
        right = ft.Column([header, self.body, self.console.control], spacing=0, expand=True)
        self.page.add(ft.Row([self.rail, ft.VerticalDivider(width=1, color=C.OUTLINE_VARIANT), right],
                             spacing=0, expand=True))
        self._show(0)
        self.console.write(f"{APP_TITLE} ready. Working directory: {self.settings.results_dir}", "info")
        if getattr(self.page, "web", False):
            self.console.write("Development web mode: no authentication, Browse buttons cannot return server "
                               "paths (type them), and all browser sessions share this working directory.", "err")
        if self.settings.load_error:
            self.console.write(self.settings.load_error, "err")
            self.page.run_task(self.alert, "Settings file could not be read",
                               self.settings.load_error + "\n\nIt will not be overwritten until you change "
                               "a setting on the Settings page.", "warn")
        elif self.settings.ignored:
            self.console.write("Settings with invalid values were ignored (defaults used): "
                               + ", ".join(self.settings.ignored), "err")

    def _rail_leading(self) -> ft.Control:
        self.brand_text = ft.Column([
            ft.Text("ExPfact", size=19, weight=ft.FontWeight.W_800),
            ft.Text("HDX-MS protection factors", size=12, color=C.ON_SURFACE_VARIANT),
        ], spacing=0, visible=self.rail_extended)
        logo = ft.Container(
            ft.Text("2", size=20, weight=ft.FontWeight.W_800, color=C.ON_PRIMARY),
            width=38, height=38, border_radius=11, alignment=ft.Alignment.CENTER,
            gradient=ft.LinearGradient(begin=ft.Alignment.TOP_LEFT, end=ft.Alignment.BOTTOM_RIGHT,
                                       colors=["#3E63DD", "#7048E8"]),
        )
        self.menu_btn = ft.IconButton(ft.Icons.MENU_OPEN if self.rail_extended else ft.Icons.MENU,
                                      tooltip="Collapse / expand", on_click=self._toggle_rail)
        return ft.Container(
            ft.Column([ft.Row([logo, self.brand_text], spacing=10), self.menu_btn], spacing=6,
                      horizontal_alignment=ft.CrossAxisAlignment.START),
            padding=ft.Padding.only(left=6, top=14, bottom=10),
        )

    def _rail_trailing(self) -> ft.Control:
        self.footer = ft.Text("PACI Lab · Univ. of Bologna", size=12, color=C.ON_SURFACE_VARIANT,
                              visible=self.rail_extended)
        return ft.Container(self.footer, padding=ft.Padding.only(top=20, left=8))

    def _toggle_rail(self, e=None):
        self.rail_extended = not self.rail_extended
        self.rail.extended = self.rail_extended
        self.rail.label_type = (ft.NavigationRailLabelType.NONE if self.rail_extended
                                else ft.NavigationRailLabelType.ALL)
        self.brand_text.visible = self.rail_extended
        self.footer.visible = self.rail_extended
        self.menu_btn.icon = ft.Icons.MENU_OPEN if self.rail_extended else ft.Icons.MENU
        self.settings.ui_set("rail_extended", self.rail_extended)
        self.rail.update()

    def refresh_header(self, page) -> None:
        """Re-read the title and subtitle of *page* if it is the one shown."""
        if self.pages[self.current] is not page:
            return
        self.title_t.value, self.subtitle_t.value = page.title, page.subtitle
        _safe_update(self.title_t, self.subtitle_t)

    def _on_nav(self, e):
        self._show(e.control.selected_index)

    def _show(self, idx: int) -> None:
        self.current = idx
        for i, c in enumerate(self.body.controls):
            c.visible = i == idx
        p = self.pages[idx]
        self.title_t.value = p.title
        self.subtitle_t.value = p.subtitle
        self.header_slot.content = getattr(p, "header_control", None)
        if self.rail.selected_index != idx:
            self.rail.selected_index = idx
        self.page.update()
        hook = getattr(p, "on_show", None)
        if hook:
            hook()

    def go(self, page_obj) -> None:
        self._show(self.pages.index(page_obj))

    def set_colours(self, palette: str | None = None, accent: str | None = None) -> None:
        """Switch the plot palette and/or the interface accent, save the choice, and redraw everything."""
        palettes.set_current(palette, accent)
        if palette:
            self.settings.ui_set("palette", palettes.current_key())
        if accent:
            self.settings.ui_set("accent", palettes.accent_key())
        self.page.theme = build_theme()
        self.page.dark_theme = build_theme()
        self.page.update()
        self._theme_hooks()

    def _theme_hooks(self) -> None:
        for p in self.pages:
            hook = getattr(p, "on_theme_changed", None)
            if hook:
                self.page.run_task(hook) if asyncio.iscoroutinefunction(hook) else hook()

    def _toggle_theme(self, e=None):
        self.dark = not self.dark
        self.page.theme_mode = ft.ThemeMode.DARK if self.dark else ft.ThemeMode.LIGHT
        self.theme_btn.icon = ft.Icons.LIGHT_MODE_OUTLINED if self.dark else ft.Icons.DARK_MODE_OUTLINED
        self.settings.ui_set("theme", "dark" if self.dark else "light")
        self.page.update()
        self._theme_hooks()

    async def _on_key(self, e: ft.KeyboardEvent):
        if e.ctrl and e.key in ("`", "Backquote"):
            self.console.toggle()
        elif e.ctrl and e.key == "Enter":
            action = getattr(self.pages[self.current], "primary_action", None)
            if action and not self.runner.busy:
                await action()

    # ── status / runner ─────────────────────────────────────────────────────
    def _status_pill(self) -> ft.Container:
        self.status_ring = ft.ProgressRing(width=14, height=14, stroke_width=2)
        self.status_icon = ft.Icon(ft.Icons.CHECK_CIRCLE, size=16, color=OK, visible=False)
        self.status_text = ft.Text("", size=14, weight=ft.FontWeight.W_500)
        self.stop_btn = ft.IconButton(ft.Icons.STOP_CIRCLE_OUTLINED, icon_size=18, icon_color=ERR,
                                      tooltip="Stop the running process", on_click=self._stop)
        return ft.Container(
            ft.Row([self.status_ring, self.status_icon, self.status_text, self.stop_btn], spacing=8,
                   vertical_alignment=ft.CrossAxisAlignment.CENTER),
            padding=ft.Padding.only(left=12, right=2), height=36, border_radius=18,
            bgcolor=tint(ACCENT, 0.12), visible=False, margin=ft.Margin.only(right=8),
            on_click=lambda e: self.console.toggle(True),
        )

    def set_run_blocked(self, button: ft.Control, reason: Optional[str]) -> None:
        """Keep *button* disabled (with *reason* as tooltip) until called again with None."""
        if reason:
            self._blocked[id(button)] = reason
        else:
            self._blocked.pop(id(button), None)
        button.disabled = self.runner.busy or bool(reason)
        button.tooltip = reason
        _safe_update(button)

    def _on_runner_state(self) -> None:
        busy = self.runner.busy
        for b in self.run_buttons:
            b.disabled = busy or id(b) in self._blocked
        if busy:
            self.status.visible = True
            self.status.bgcolor = tint(ACCENT, 0.12)
            self.status_ring.visible = True
            self.status_icon.visible = False
            self.stop_btn.visible = True
            self.status_text.value = f"Running {self.runner.job.script} · 00:00"
            self.page.run_task(self._tick)
        self.page.update()

    async def _tick(self):
        while self.runner.busy:
            job = self.runner.job
            if job is None:
                break
            script, elapsed = job.script, fmt_elapsed(self.runner.elapsed())
            try:
                snap = self.progress.snapshot() if self.progress else None
            except Exception as exc:   # a broken progress watcher must not freeze the status pill
                self._report_error("progress", str(exc))
                self.progress, snap = None, None
            if snap is not None and snap.determinate:
                self.status_ring.value = snap.fraction or 0
                text = f"{snap.label} · {snap.done} / {snap.total}" if snap.label else f"{snap.done} / {snap.total}"
                if snap.eta_seconds is not None:
                    text += f" · {format_eta(snap.eta_seconds)}"
                else:
                    text += f" · {snap.note}" if snap.note else " · estimating…"
                self.status_text.value = f"{text} · {elapsed}"
                try:
                    self.page.window.progress_bar = snap.fraction
                except Exception:
                    pass
            else:
                self.status_ring.value = None
                self.status_text.value = f"Running {script} · {elapsed}"
            self.status.update()
            await asyncio.sleep(1)

    def _stop(self, e=None):
        self.runner.stop()

    async def _on_window_event(self, e):
        if e.type != ft.WindowEventType.CLOSE:
            return
        if self.runner.busy:
            if not await self.confirm("A process is running",
                                      "Stop the running process and quit? Its partial output stays on disk.",
                                      yes="Stop and quit"):
                return
            await self.runner.stop_and_wait()
        for p in self.pages:
            hook = getattr(p, "on_app_close", None)
            if hook:
                try:
                    hook()
                except Exception as exc:   # closing must not be blocked by a page
                    log.error(f"[GUI] {type(p).__name__}.on_app_close: {exc}")
        await self.page.window.destroy()

    def _report_error(self, where: str, detail: str) -> None:
        """Last-resort error reporting: console line, log entry and a toast, never silence."""
        log.error(f"[GUI] {where}: {detail}")
        try:
            self.console.write(f"Internal error ({where}): {detail}", "err")
            self.toast(f"Something went wrong: {detail.splitlines()[-1] if detail else where}", "error")
        except Exception:
            pass

    def _on_client_error(self, e) -> None:
        self._report_error("client", str(getattr(e, "data", e)))

    def _on_task_error(self, loop, context) -> None:
        exc = context.get("exception")
        if isinstance(exc, (asyncio.CancelledError, KeyboardInterrupt)):
            return
        detail = "".join(traceback.format_exception(exc)) if exc else str(context.get("message"))
        self._report_error("background task", detail)

    def register_run_button(self, *buttons) -> None:
        self.run_buttons.extend(buttons)

    def run_script(self, script: str, args: List[str], on_finish=None, show_console: bool = True,
                   progress=None, cwd: str | None = None) -> None:
        """Start a python/ script in the background (*cwd*, default the results directory).

        *progress* is an optional watcher (services.progress) whose snapshot() drives the header pill.
        """
        if self.runner.busy:
            self.toast("Another process is already running.", "warn")
            return
        if show_console and not self.console.expanded:
            self.console.toggle(True)
        self.progress = progress
        if progress is not None and hasattr(progress, "snapshot"):
            first = progress.snapshot()
            if first.determinate and first.total:
                self.console.write(f"Progress: counting {first.total} replicate files "
                                   f"({first.label or 'replicates'}), time left is shown once a batch has finished.",
                                   "info")

        async def finished(result: JobResult):
            self.progress = None
            try:
                self.page.window.progress_bar = None
            except Exception:
                pass
            self.status_ring.value = None
            self.status_ring.visible = False
            self.stop_btn.visible = False
            self.status_icon.visible = True
            self.status_icon.icon = ft.Icons.CHECK_CIRCLE if result.ok else ft.Icons.ERROR
            self.status_icon.color = OK if result.ok else ERR
            self.status.bgcolor = tint(OK if result.ok else ERR, 0.12)
            self.status_text.value = (f"{script} finished · {fmt_elapsed(result.elapsed)}" if result.ok
                                      else f"{script}: {result.message}")
            self.page.update()
            self.toast(f"{script}: {result.message}", "ok" if result.ok else "error")
            if on_finish:
                res = on_finish(result)
                if asyncio.iscoroutine(res):
                    await res

        self.page.run_task(self.runner.run, script, args, cwd or self.settings.results_dir, finished)

    def on_settings_changed(self) -> None:
        self.runner.log_dir = self.settings.logs_dir
        os.makedirs(self.settings.results_dir, exist_ok=True)
        os.chdir(self.settings.results_dir)
        self.console.write(f"Settings updated. Working directory: {self.settings.results_dir}", "info")
        for p in self.pages:
            hook = getattr(p, "on_settings_changed", None)
            if hook:
                hook()

    # ── services ────────────────────────────────────────────────────────────
    async def pick(self, mode: str = "file", *, title: str = "Select", exts=None,
                   initial: str | None = None, file_name: str | None = None):
        """mode: file | files | dir | save. Returns a path, list of paths, or None.

        "save" uses the in-app save dialog: GNOME opens the system save dialog as a separate window that
        can land behind the app, so saving looked like it did nothing."""
        if mode == "save":
            return await self._save_dialog(title, file_name, initial, exts)
        initial = initial or os.getcwd()
        ftype = ft.FilePickerFileType.CUSTOM if exts else ft.FilePickerFileType.ANY
        try:
            if mode == "dir":
                return await self.file_picker.get_directory_path(dialog_title=title, initial_directory=initial)
            files = await self.file_picker.pick_files(dialog_title=title, initial_directory=initial,
                                                      file_type=ftype, allowed_extensions=exts,
                                                      allow_multiple=(mode == "files"))
        except Exception as exc:
            self.toast(f"File dialog failed: {exc}", "error")
            return None
        paths = [f.path for f in (files or []) if f.path]
        if mode == "files":
            return paths
        return paths[0] if paths else None

    def toast(self, message: str, kind: str = "info", action: tuple | None = None) -> None:
        """*action* = (label, callback) adds a button to the message, e.g. ("Open folder", fn)."""
        color = {"ok": OK, "error": ERR, "warn": WARN}.get(kind)
        icon = {"ok": ft.Icons.CHECK_CIRCLE, "error": ft.Icons.ERROR, "warn": ft.Icons.WARNING_AMBER_ROUNDED}.get(
            kind, ft.Icons.INFO)
        self.page.show_dialog(ft.SnackBar(
            ft.Row([ft.Icon(icon, color=color or C.ON_INVERSE_SURFACE, size=18),
                    ft.Text(message, color=C.ON_INVERSE_SURFACE, expand=True)], spacing=10),
            behavior=ft.SnackBarBehavior.FLOATING, width=640, show_close_icon=True,
            duration=ft.Duration(seconds=5 if kind == "error" or action else 3),
            action=ft.SnackBarAction(action[0], on_click=lambda e: action[1]()) if action else None,
        ))

    def saved(self, path: str) -> None:
        """Report a written file, with a button that opens its folder."""
        self.toast(f"Saved {path}", "ok", action=("Open folder", lambda: self.open_folder(os.path.dirname(path))))

    async def _save_dialog(self, title: str, file_name: str | None, initial: str | None,
                           exts) -> Optional[str]:
        """Ask for a folder and a file name inside the app window; returns the full path or None."""
        file_name = safe_file_name(file_name) if file_name else file_name
        folder = (initial if initial and os.path.isdir(initial) else None) \
            or self.settings.ui_get("last_save_dir") or os.path.join(self.settings.results_dir, "exports")
        name = file_name or ""
        while True:
            folder_f = ft.TextField(value=folder, label="Folder", dense=True, expand=True)
            name_f = ft.TextField(value=name, label="File name", dense=True, autofocus=True)

            async def browse(e):
                d = await self.file_picker.get_directory_path(dialog_title="Choose a folder",
                                                              initial_directory=folder_f.value or None)
                if d:
                    folder_f.value = d
                    folder_f.update()

            content = ft.Column([
                ft.Row([folder_f, ft.OutlinedButton("Browse…", icon=ft.Icons.FOLDER_OPEN_OUTLINED,
                                                    on_click=browse)], spacing=8),
                name_f,
                ft.Text("The folder is created if it does not exist.", size=13, color=C.ON_SURFACE_VARIANT),
            ], tight=True, spacing=12)
            res = await self._dialog(title, content, [("Cancel", None, False), ("Save", "ok", True)],
                                     icon=ft.Icons.SAVE_ALT, width=640)
            if res != "ok":
                return None
            folder = os.path.expanduser((folder_f.value or "").strip()) or os.getcwd()
            name = (name_f.value or "").strip()
            if not name:
                await self.alert("No file name", "Type a file name to save.", "warn")
                continue
            name = name.replace("/", "_").replace("\\", "_")     # a name, never a sub-folder
            if exts and not os.path.splitext(name)[1]:
                name += f".{exts[0]}"
            path = os.path.join(folder, name)
            try:
                os.makedirs(folder, exist_ok=True)
            except OSError as exc:
                await self.alert("Cannot use this folder", f"{folder}\n{exc}", "error")
                continue
            if os.path.exists(path) and not await self.confirm(
                    "Replace file?", f"{path} already exists. Replace it?", yes="Replace"):
                continue
            self.settings.ui_set("last_save_dir", folder)
            return path

    async def _dialog(self, title: str, content: ft.Control, actions: list, *, icon=None,
                      width: float = 460, scrollable: bool = False, modal: bool = False):
        """*modal*: only the buttons close it (edit dialogs, so an outside click cannot drop edits)."""
        fut: asyncio.Future = asyncio.get_running_loop().create_future()

        def finish(value):
            if not fut.done():
                fut.set_result(value)
            try:
                self.page.pop_dialog()
            except Exception:
                pass

        buttons = []
        for text, value, primary in actions:
            cls = ft.FilledButton if primary else ft.TextButton
            buttons.append(cls(text, on_click=lambda e, v=value: finish(v)))
        dlg = ft.AlertDialog(
            title=ft.Row(([ft.Icon(icon, color=C.PRIMARY)] if icon else []) + [ft.Text(title, size=20)],
                         spacing=10),
            content=ft.Container(content, width=width), actions=buttons, modal=modal,
            scrollable=scrollable, on_dismiss=lambda e: (not fut.done()) and fut.set_result(None),
            shape=ft.RoundedRectangleBorder(radius=18),
        )
        self.page.show_dialog(dlg)
        return await fut

    async def alert(self, title: str, message: str, kind: str = "info") -> None:
        icon = {"error": ft.Icons.ERROR_OUTLINE, "warn": ft.Icons.WARNING_AMBER_ROUNDED}.get(kind, ft.Icons.INFO_OUTLINE)
        await self._dialog(title, ft.Text(message, size=15, selectable=True), [("OK", True, True)], icon=icon)

    async def confirm(self, title: str, message: str, yes: str = "Continue", no: str = "Cancel",
                      kind: str = "warn") -> bool:
        icon = ft.Icons.WARNING_AMBER_ROUNDED if kind == "warn" else ft.Icons.HELP_OUTLINE
        res = await self._dialog(title, ft.Text(message, size=15), [(no, False, False), (yes, True, True)],
                                 icon=icon)
        return bool(res)

    async def ask(self, title: str, message: str, options: Sequence[tuple]) -> Optional[str]:
        """Free-form choice dialog; options = [(text, value, primary)]."""
        return await self._dialog(title, ft.Text(message, size=15), list(options),
                                  icon=ft.Icons.HELP_OUTLINE, width=520)

    async def prompt(self, title: str, message: str, default: str = "") -> Optional[str]:
        tf = ft.TextField(value=default, autofocus=True, dense=True)
        content = ft.Column([ft.Text(message, size=14, color=C.ON_SURFACE_VARIANT), tf], tight=True,
                            spacing=10)
        fut_value = await self._dialog(title, content, [("Cancel", None, False), ("OK", "ok", True)],
                                       icon=ft.Icons.EDIT_OUTLINED)
        return (tf.value or "").strip() if fut_value == "ok" else None

    async def show_image(self, png: bytes, title: str = "") -> None:
        content = ft.InteractiveViewer(ft.Image(src=png, fit=ft.BoxFit.CONTAIN), min_scale=0.5,
                                       max_scale=6, boundary_margin=ft.Margin.all(200))
        await self._dialog(title or "Figure", ft.Container(content, height=720), [("Close", None, True)],
                           icon=ft.Icons.ZOOM_IN, width=1200)

    def open_folder(self, path: str) -> None:
        import subprocess
        import sys
        if not os.path.isdir(path):
            self.toast(f"Folder not found: {path}", "error")
            return
        opener = "open" if sys.platform == "darwin" else "xdg-open"
        try:
            subprocess.Popen([opener, path], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        except OSError as exc:
            self.toast(f"Could not open folder: {exc}", "error")

    def plot_dark(self) -> bool:
        return self.dark
