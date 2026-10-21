"""
Outputs panel: files produced by the last run of a page.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    After a script finishes, lists the files it wrote (anything modified
    since the run started, up to two folder levels below the watched
    directories), previews PNG figures as clickable thumbnails and offers
    to open other files or their folder with the system viewer.
"""

from __future__ import annotations

import asyncio
import os
import time
from typing import Iterable, List

import flet as ft

from ui.theme import C
from ui.widgets import _safe_update

IMAGE_EXT = {".png", ".jpg", ".jpeg"}
ICONS = {".pdf": ft.Icons.PICTURE_AS_PDF_OUTLINED, ".csv": ft.Icons.TABLE_CHART_OUTLINED,
         ".txt": ft.Icons.ARTICLE_OUTLINED, ".json": ft.Icons.DATA_OBJECT, ".pfact": ft.Icons.TIMELINE,
         ".log": ft.Icons.RECEIPT_LONG_OUTLINED}


def files_since(dirs: Iterable[str], since: float, max_depth: int = 2, limit: int = 400) -> List[str]:
    out = []

    def walk(d: str, depth: int):
        try:
            with os.scandir(d) as it:
                for entry in it:
                    if len(out) >= limit:
                        return
                    try:
                        if entry.is_file(follow_symlinks=False):
                            if entry.stat().st_mtime >= since - 1:
                                out.append(entry.path)
                        elif entry.is_dir(follow_symlinks=False) and depth < max_depth:
                            walk(entry.path, depth + 1)
                    except OSError:
                        continue
        except OSError:
            return

    for d in dict.fromkeys(dirs):
        if d and os.path.isdir(d):
            walk(d, 0)
    out = sorted(set(out), key=lambda p: (os.path.splitext(p)[1] not in IMAGE_EXT, p))
    return out


MAX_THUMB_BYTES = 8 * 1024 * 1024   # larger images are listed, not previewed


def _read(path: str) -> bytes:
    try:
        if os.path.getsize(path) > MAX_THUMB_BYTES:
            return b""
        with open(path, "rb") as f:
            return f.read()
    except OSError:
        return b""


class OutputsPanel:
    def __init__(self, app, intro: str = "Files written by the last run appear here."):
        self.app = app
        self.started = 0.0
        self.title = ft.Text("Outputs", size=16, weight=ft.FontWeight.W_600)
        self.sub = ft.Text(intro, size=14, color=C.ON_SURFACE_VARIANT)
        self.gallery = ft.GridView(runs_count=2, max_extent=380, child_aspect_ratio=1.35, spacing=10,
                                   run_spacing=10, visible=False, height=0)
        self.files = ft.Column(spacing=2)
        self.extra = ft.Column(spacing=10)
        self.control = ft.Container(
            ft.Column([
                ft.Row([ft.Container(ft.Icon(ft.Icons.FOLDER_SPECIAL_OUTLINED, size=18, color=C.PRIMARY), width=32,
                                     height=32, border_radius=9, bgcolor=C.PRIMARY_CONTAINER,
                                     alignment=ft.Alignment.CENTER),
                        ft.Column([self.title, self.sub], spacing=0, expand=True),
                        ft.IconButton(ft.Icons.FOLDER_OPEN_OUTLINED, tooltip="Open results folder",
                                      on_click=lambda e: app.open_folder(app.settings.results_dir))],
                       spacing=10),
                self.extra, self.gallery, self.files,
            ], spacing=12),
            padding=16, border_radius=14, bgcolor=C.SURFACE_CONTAINER_LOW,
            border=ft.Border.all(1, C.OUTLINE_VARIANT),
        )

    def start(self) -> None:
        self.started = time.time()
        self.sub.value = "Running…"
        _safe_update(self.sub)

    def finish(self, result, dirs: Iterable[str]) -> None:
        """Scan for new files and read thumbnails in a worker thread, then show them."""
        self.sub.value = "Collecting outputs…"
        _safe_update(self.sub)
        self.app.page.run_task(self._finish, result, list(dirs))

    async def _finish(self, result, dirs: List[str]) -> None:
        paths = await asyncio.to_thread(files_since, dirs, self.started) if self.started else []
        imgs = [p for p in paths if os.path.splitext(p)[1].lower() in IMAGE_EXT]
        others = [p for p in paths if p not in imgs]
        thumbs = await asyncio.to_thread(lambda: [(p, _read(p)) for p in imgs[:24]])
        status = "finished" if result.ok else "failed"
        self.sub.value = (f"Run {status}. {len(paths)} file{'s' if len(paths) != 1 else ''} written"
                          + (f", {len(imgs)} figure{'s' if len(imgs) != 1 else ''}" if imgs else "") + ".")
        self.gallery.controls = [self._thumb(p, data) for p, data in thumbs if data]
        rows = (len(self.gallery.controls) + 1) // 2
        self.gallery.height = rows * 285 if rows else 0
        self.gallery.visible = bool(imgs)
        self.files.controls = [self._file_row(p) for p in others[:80]]
        _safe_update(self.control)

    def _thumb(self, path: str, data: bytes) -> ft.Control:
        name = os.path.basename(path)

        async def enlarge(e):
            await self.app.show_image(data, name)

        return ft.Container(
            ft.Column([
                ft.Container(ft.Image(src=data, fit=ft.BoxFit.CONTAIN), expand=True, bgcolor="#FFFFFF",
                             border_radius=8, padding=4),
                ft.Text(name, size=13, max_lines=1, overflow=ft.TextOverflow.ELLIPSIS, tooltip=path),
            ], spacing=6),
            padding=8, border_radius=12, bgcolor=C.SURFACE_CONTAINER, on_click=enlarge,
            border=ft.Border.all(1, C.OUTLINE_VARIANT), tooltip="Click to enlarge",
        )

    def _file_row(self, path: str) -> ft.Control:
        ext = os.path.splitext(path)[1].lower()
        try:
            size = os.path.getsize(path)
            size_s = f"{size / 1024:.1f} kB" if size < 1024 ** 2 else f"{size / 1024 ** 2:.1f} MB"
        except OSError:
            size_s = ""
        return ft.Container(
            ft.Row([
                ft.Icon(ICONS.get(ext, ft.Icons.INSERT_DRIVE_FILE_OUTLINED), size=17, color=C.ON_SURFACE_VARIANT),
                ft.Text(os.path.relpath(path, self.app.settings.results_dir) if path.startswith(
                    self.app.settings.results_dir) else path, size=14, expand=True, max_lines=1,
                    overflow=ft.TextOverflow.ELLIPSIS, tooltip=path),
                ft.Text(size_s, size=13, color=C.ON_SURFACE_VARIANT),
                ft.IconButton(ft.Icons.OPEN_IN_NEW, icon_size=16, tooltip="Open",
                              on_click=lambda e, p=path: self.app.open_folder(p) if os.path.isdir(p)
                              else self._open(p)),
            ], spacing=8),
            padding=ft.Padding.only(left=8), border_radius=8,
        )

    def _open(self, path: str) -> None:
        import subprocess
        import sys
        opener = "open" if sys.platform == "darwin" else "xdg-open"
        try:
            subprocess.Popen([opener, path], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        except OSError as exc:
            self.app.toast(f"Could not open file: {exc}", "error")
