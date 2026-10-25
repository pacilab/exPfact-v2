"""
Interactive chart for the DIVE pages.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    A live Matplotlib canvas (flet-charts' WebAgg-based MatplotlibChart)
    with the interactions the DIVE web charts offer:
      * hover readout that follows the pointer (drawn as a Flet overlay, so
        moving the mouse does not re-render the figure),
      * linked residue cursor: hovering a residue in any residue-axis chart
        marks it in every other one; tapping pins it in the inspector,
      * zoom (drag a box), pan, home/back, and PNG / SVG export,
      * tapping a legend entry shows or hides that series.

    A chart in a hidden tab, view or page is not redrawn: Flutter drops hidden
    canvases, so a frame sent to one is never acknowledged (flet-charts then
    waits 5 s and logs "frame ack not received"). The latest drawing is kept
    and made when the chart is shown again (the "shown" event).
"""

from __future__ import annotations

import asyncio
import io
import itertools
from typing import Callable, List, Optional, Tuple

import flet as ft
import matplotlib
from flet_charts import MatplotlibChart
from flet_charts.matplotlib_backends.backend_flet_agg import FigureCanvasFletAgg, FigureManagerFletAgg
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.colors import to_rgba
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle

from services.plots import MPL_LOCK
from ui.dive.tokens import Tokens, print_tokens
from ui.widgets import is_live

_ids = itertools.count(1)


class _Manager(FigureManagerFletAgg):
    """A chart can be unmounted before its first draw registered it; don't fail then."""

    def remove_web_socket(self, web_socket):
        self.web_sockets.discard(web_socket)
@ft.control(kw_only=True, isolated=True)
class _MplChart(MatplotlibChart):
    """MatplotlibChart that stops its message loop when it leaves the page.

    flet-charts starts the loop on the first canvas resize and never stops it, so every discarded
    chart left a pending task behind ("Task was destroyed but it is pending!").
    """

    async def _receive_loop(self):
        self._loop_task = asyncio.current_task()
        await super()._receive_loop()

    def will_unmount(self):
        super().will_unmount()
        task = getattr(self, "_loop_task", None)
        if task is not None and not task.done():
            task.cancel()
        self._loop_task = None
        self._MatplotlibChart__started = False      # if mounted again, the next resize restarts it


HoverFn = Callable[[object], Optional[Tuple[str, Optional[int]]]]   # event -> (text, residue)


def rgba(hex_alpha) -> tuple:
    c, a = hex_alpha
    return to_rgba(c, a)


def rc_for(t: Tokens) -> dict:
    return {
        "font.size": 12, "font.family": "DejaVu Sans",
        "axes.edgecolor": t.axis, "axes.labelcolor": t.text2, "axes.facecolor": t.surface_raised,
        "axes.titlecolor": t.text, "axes.grid": True, "grid.color": t.grid, "grid.linewidth": 0.8,
        "xtick.color": t.text2, "ytick.color": t.text2, "xtick.labelcolor": t.text2,
        "ytick.labelcolor": t.text2, "text.color": t.text, "figure.facecolor": t.surface_raised,
        "legend.frameon": False, "legend.fontsize": 11.5, "axes.spines.top": False,
        "axes.spines.right": False, "axes.axisbelow": True, "lines.solid_capstyle": "round",
    }


HEIGHT_SCALE = 1.25   # every chart is drawn this much taller than the height its view asks for
PRINT_WIDTH_IN = 8.0  # exported figures: width in inches (height keeps the on-screen proportions)
PRINT_DPI = 600       # exported PNG resolution
PRINT_SAVE = dict(dpi=PRINT_DPI, facecolor="#ffffff", bbox_inches="tight", pad_inches=0.06)


class Chart:
    """A DIVE chart. Fill it with draw(builder); builder(fig, tokens) returns a hover function."""

    def __init__(self, ctx, *, height: float = 380, residue_axis: bool = False, name: str = "figure",
                 on_pick_x: Optional[Callable[[float], None]] = None,
                 on_pick_xy: Optional[Callable[[float, float, object], None]] = None,
                 on_pick_tick: Optional[Callable[[str, str], None]] = None,
                 on_export: Optional[Callable] = None):
        """*on_export*: async callable that replaces the format menu of the download button (the chart's
        owner then asks what to save, e.g. the uptake panel's current view / all / chosen peptides)."""
        self.ctx = ctx
        self.id = f"chart{next(_ids)}"
        self.name = name
        self.residue_axis = residue_axis
        self.on_pick_x = on_pick_x
        self.on_pick_xy = on_pick_xy        # 2-D charts: tap -> (x, y, axes) in data units
        self.on_pick_tick = on_pick_tick    # tap on a tick label -> ("x" | "y", label text)
        self.hover_fn: Optional[HoverFn] = None
        self.cursors: List[Tuple[Rectangle, object]] = []
        height = height * HEIGHT_SCALE
        self._builder = None
        self._draw_pending = False   # a draw() arrived while the chart was hidden
        self.fig = Figure(figsize=(8, height / 100), dpi=100)
        _Manager(FigureCanvasFletAgg(self.fig), next(_ids))
        self.fig.canvas.mpl_connect("motion_notify_event", self._motion)
        self.fig.canvas.mpl_connect("figure_leave_event", self._leave)
        self.fig.canvas.mpl_connect("resize_event", lambda e: self._fit_legends())
        self._legends: list = []     # legends above the axes, re-wrapped to fit the current width
        self.mpl = _MplChart(figure=self.fig, expand=True)
        self.mpl.on_tap_down = self._tap
        self.readout_t = ft.Text("", size=13, color=ft.Colors.ON_INVERSE_SURFACE)
        self.readout = ft.Container(self.readout_t, visible=False, left=0, top=0, padding=ft.Padding.symmetric(horizontal=8, vertical=5),
                                    border_radius=8, bgcolor=ft.Colors.with_opacity(0.92, ft.Colors.INVERSE_SURFACE),
                                    ignore_interactions=True)
        self.loading = ft.ProgressBar(height=2, visible=False)
        self.mode = None
        self.pan_btn = self._tool(ft.Icons.OPEN_WITH, "Pan (drag to move)", self._pan)
        self.zoom_btn = self._tool(ft.Icons.ZOOM_IN, "Zoom (drag a box)", self._zoom)
        self.toolbar = ft.Row([
            self._tool(ft.Icons.HOME_OUTLINED, "Reset view", lambda e: self.mpl.home()),
            self._tool(ft.Icons.UNDO, "Previous view", lambda e: self.mpl.back()),
            self.zoom_btn, self.pan_btn,
            (ft.IconButton(ft.Icons.DOWNLOAD_OUTLINED, tooltip="Export figure…", icon_size=17,
                           on_click=lambda e: self.ctx.app.page.run_task(on_export)) if on_export else
             ft.PopupMenuButton(icon=ft.Icons.DOWNLOAD_OUTLINED, tooltip="Export figure", icon_size=17,
                                items=[ft.PopupMenuItem(content=label, on_click=lambda e, f=fmt: self._export(f))
                                       for fmt, label in (("svg", "SVG (vector)"), ("png", "PNG"), ("pdf", "PDF"))])),
        ], spacing=0, tight=True)
        self.canvas_box = ft.Container(ft.Stack([self.mpl, self.readout], expand=True), height=height)
        self.control = ft.Column([
            ft.Row([ft.Container(expand=True), self.toolbar], spacing=0),
            self.loading, self.canvas_box,
        ], spacing=0)
        self._stale = False          # focus/pin changed while the chart was hidden
        ctx.state.on("shown", self._on_shown)
        if residue_axis:
            ctx.state.on("focus", self._external_focus)

    # ── toolbar ─────────────────────────────────────────────────────────────
    @staticmethod
    def _tool(icon, tip, cb):
        return ft.IconButton(icon, icon_size=17, tooltip=tip, on_click=cb,
                             style=ft.ButtonStyle(visual_density=ft.VisualDensity.COMPACT))

    def _pan(self, e=None):
        self.mpl.pan()
        self.mode = None if self.mode == "pan" else "pan"
        self._mark_tools()

    def _zoom(self, e=None):
        self.mpl.zoom()
        self.mode = None if self.mode == "zoom" else "zoom"
        self._mark_tools()

    def _mark_tools(self):
        for btn, m in ((self.pan_btn, "pan"), (self.zoom_btn, "zoom")):
            btn.icon_color = ft.Colors.PRIMARY if self.mode == m else None
            btn.bgcolor = ft.Colors.PRIMARY_CONTAINER if self.mode == m else None
        self.toolbar.update()

    def _export(self, fmt: str) -> None:
        self.ctx.app.page.run_task(self._save, fmt)    # _save is async: it must run as a task

    def print_figure(self, fmt: str) -> bytes:
        """The chart re-drawn for publication: white background, print colours, 8 in wide (same proportions as on
        screen), PNG at 600 dpi (SVG / PDF vector), tight margins, no hover cursor or pin. The app theme does not
        matter."""
        fig = self._print_fig()
        if fig is None:
            return self.mpl.download(fmt)
        buf = io.BytesIO()
        fig.savefig(buf, format=fmt, **PRINT_SAVE)
        return buf.getvalue()

    def _print_fig(self):
        """The publication figure, built (not yet rendered): drawing the artists is quick, rendering at 600 dpi
        is the slow part and happens in the export process."""
        if self._builder is None:
            return None
        w, h = self.fig.bbox.width, self.fig.bbox.height
        width = PRINT_WIDTH_IN
        height = min(10.0, max(3.0, width * h / w)) if w and h else 4.5
        t = print_tokens()
        fig = Figure(figsize=(width, height), dpi=100)
        FigureCanvasAgg(fig)
        prev, self.ctx.token_override = self.ctx.token_override, t   # builders that read ctx.tokens get these too
        try:
            with MPL_LOCK, matplotlib.rc_context(rc_for(t)):
                fig.set_facecolor("#ffffff")
                self._builder(fig, t)
        finally:
            self.ctx.token_override = prev
        return fig

    async def _save(self, fmt: str):
        import pickle
        from ui.dive import render_proc
        path = await self.ctx.app.pick("save", title=f"Export figure as {fmt.upper()}",
                                       file_name=f"{self.name}.{fmt}", exts=[fmt])
        if not path:
            return
        self.busy(True)
        try:
            fig = self._print_fig()
            if fig is None:
                data = self.mpl.download(fmt)
                with open(path, "wb") as f:
                    f.write(data)
            else:
                try:
                    blob = pickle.dumps(fig)
                except Exception:              # an artist that cannot be pickled: render in a thread instead
                    blob = None
                if blob is not None:
                    await render_proc.run(render_proc.save_figure, blob, path, fmt, PRINT_SAVE)
                else:
                    await asyncio.to_thread(fig.savefig, path, format=fmt, **PRINT_SAVE)
        except OSError as exc:
            self.ctx.app.toast(f"Could not save {path}: {exc}", "error")
            return
        finally:
            self.busy(False)
        self.ctx.app.saved(path)

    # ── drawing ─────────────────────────────────────────────────────────────
    def set_height(self, h: float) -> None:
        self.canvas_box.height = h * HEIGHT_SCALE

    def busy(self, on: bool) -> None:
        self.loading.visible = on
        try:
            self.loading.update()
        except RuntimeError:
            pass

    def draw(self, builder: Callable[[Figure, Tokens], Optional[HoverFn]]) -> None:
        self._builder = builder              # kept so the figure can be re-drawn for export
        if self._is_hidden():
            self._draw_pending = True        # drawn by _on_shown when the chart is visible again
            return
        self._draw_pending = self._stale = False
        t = self.ctx.tokens
        with MPL_LOCK, matplotlib.rc_context(rc_for(t)):
            self.fig.clear()
            self.fig.set_facecolor(t.surface_raised)
            self.hover_fn = builder(self.fig, t)
            self.cursors = []
            if self.residue_axis:
                for ax in self.fig.axes:
                    if getattr(ax, "_dive_residue", True) is False or ax.get_label() == "<colorbar>":
                        continue
                    span = Rectangle((0, 0), 1, 1, transform=ax.get_xaxis_transform(), facecolor=rgba(t.cursor),
                                     edgecolor="none", visible=False, zorder=0.5)
                    ax.add_patch(span)
                    pin = ax.axvline(0, color=t.warm, lw=1.4, ls=":", visible=False, zorder=6)
                    self.cursors.append((span, pin))
                self._apply_focus()
            self._capture_legends()
            self._fit_legends(draw=False)
        self.fig.canvas.draw_idle()

    # ── legends above the plot: wrap onto more rows when they are wider than the chart ──
    def _capture_legends(self) -> None:
        self._legends = []
        for ax in self.fig.axes:
            leg = ax.get_legend()
            if leg is None or leg._loc != 3 or getattr(leg, "_bbox_to_anchor", None) is None:
                continue     # only "lower left" legends anchored on top of the axes
            texts = leg.get_texts()
            self._legends.append(dict(ax=ax, handles=list(leg.legend_handles),
                                      labels=[t.get_text() for t in texts], ncol=leg._ncols,
                                      fontsize=texts[0].get_fontsize() if texts else None,
                                      anchor=leg.get_bbox_to_anchor().transformed(ax.transAxes.inverted()).p0))
        self._top = self.fig.subplotpars.top

    def _fit_legends(self, draw: bool = True) -> None:
        if not self._legends:
            return
        try:
            r = self.fig.canvas.get_renderer()
            fw, fh = self.fig.bbox.width, self.fig.bbox.height
            self.fig.subplots_adjust(top=self._top)
            overflow = 0.0
            for spec in self._legends:
                for ncol in range(min(spec["ncol"], len(spec["labels"])), 0, -1):
                    leg = spec["ax"].legend(spec["handles"], spec["labels"], loc="lower left",
                                            bbox_to_anchor=tuple(spec["anchor"]), ncol=ncol,
                                            fontsize=spec["fontsize"], borderaxespad=0.2)
                    if leg.get_window_extent(r).x1 <= fw - 2 or ncol == 1:
                        break
                overflow = max(overflow, leg.get_window_extent(r).y1 - (fh - 2))
            if overflow > 0:
                self.fig.subplots_adjust(top=max(0.3, self._top - overflow / fh))
        except Exception:
            return
        if draw:
            self.fig.canvas.draw_idle()

    def clear(self, message: str = "") -> None:
        t = self.ctx.tokens

        def b(fig, _):
            if message:
                fig.text(0.5, 0.5, message, ha="center", va="center", color=t.muted, fontsize=13, wrap=True)
            return None
        self.draw(b)

    # ── interaction ─────────────────────────────────────────────────────────
    def _dpr(self) -> float:
        try:
            return self.ctx.app.page.media.device_pixel_ratio or 1.0
        except Exception:
            return 1.0

    def _motion(self, event):
        if event.inaxes is None or self.hover_fn is None or self.mode:
            self._hide_readout()
            return
        try:
            res = self.hover_fn(event)
        except Exception:
            res = None
        if not res:
            self._hide_readout()
            if self.residue_axis:
                self.ctx.state.set_focus(None, self.id)
            return
        text, residue = res
        dpr = self._dpr()
        h = self.fig.bbox.height / dpr
        w = self.fig.bbox.width / dpr
        x, y = event.x / dpr, h - event.y / dpr
        self.readout_t.value = text
        self.readout.left = x + 14 if x < w - 230 else max(0, x - 230)
        self.readout.top = y + 14 if y < h - 90 else max(0, y - 80)
        self.readout.visible = True
        try:
            self.readout.update()
        except RuntimeError:
            pass
        if self.residue_axis and residue is not None:
            self.ctx.state.set_focus(int(residue), self.id)

    def _leave(self, event=None):
        self._hide_readout()
        if self.residue_axis or getattr(self, "publishes_focus", False):
            self.ctx.state.set_focus(None, None)

    def _hide_readout(self):
        if self.readout.visible:
            self.readout.visible = False
            try:
                self.readout.update()
            except RuntimeError:
                pass

    def _tap(self, e: ft.TapEvent):
        if self.mode:
            return
        dpr = self._dpr()
        px, py = e.local_position.x * dpr, self.fig.bbox.height - e.local_position.y * dpr
        # legend toggling
        for ax in self.fig.axes:
            leg = ax.get_legend()
            if leg is None:
                continue
            for text, handle in zip(leg.get_texts(), leg.legend_handles):
                if text.get_window_extent().contains(px, py) or (
                        handle is not None and handle.get_window_extent().contains(px, py)):
                    label = text.get_text()
                    for artist in ax.get_children():
                        if getattr(artist, "get_label", None) and artist.get_label() == label:
                            artist.set_visible(not artist.get_visible())
                    text.set_alpha(0.35 if text.get_alpha() in (None, 1.0) else 1.0)
                    self.fig.canvas.draw_idle()
                    return
        if self.on_pick_tick:
            for ax in self.fig.axes:
                if ax.get_label() == "<colorbar>":
                    continue
                for which, labels in (("x", ax.get_xticklabels()), ("y", ax.get_yticklabels())):
                    for lab in labels:
                        if lab.get_visible() and lab.get_text() and lab.get_window_extent().contains(px, py):
                            self.on_pick_tick(which, lab.get_text())
                            return
        for ax in self.fig.axes:
            if ax.bbox.contains(px, py) and ax.get_label() != "<colorbar>":
                x, y = ax.transData.inverted().transform((px, py))
                if self.on_pick_xy:
                    self.on_pick_xy(x, y, ax)
                    return
                if self.residue_axis:
                    r = int(round(x))
                    self.ctx.state.set_pinned(None if self.ctx.state.pinned == r else r)
                if self.on_pick_x:
                    self.on_pick_x(x)
                return

    def _is_shown(self) -> bool:
        """True if the chart is on the page and no parent is hidden (a hidden tab, view or panel)."""
        c = self.control
        if not is_live(c):
            return False                 # never mounted, or removed with its panel
        while c is not None:
            if getattr(c, "visible", True) is False:
                return False
            c = c.parent
        return True

    def _is_hidden(self) -> bool:
        """On the page but inside a hidden tab/view/panel (a chart not mounted yet draws as usual)."""
        return is_live(self.control) and not self._is_shown()

    def _external_focus(self):
        # Hidden charts skip the redraw: each one costs a full frame (draw + PNG + send), and every
        # opened tab stays mounted, so redrawing them all on each hover made the app sluggish.
        if not self._is_shown():
            self._stale = True
            return
        self._stale = False
        if self._apply_focus():
            self.fig.canvas.draw_idle()

    def _on_shown(self):
        if self._draw_pending and self._builder is not None and self._is_shown():
            self.draw(self._builder)
        elif self._stale:
            self._external_focus()

    def _apply_focus(self) -> bool:
        st = self.ctx.state
        focus = None if st.focus_source == self.id else st.focus
        changed = False
        for span, pin in self.cursors:
            vis = focus is not None
            if vis != span.get_visible() or (vis and span.get_x() != focus - 0.5):
                span.set_visible(vis)
                if vis:
                    span.set_x(focus - 0.5)
                changed = True
            pvis = st.pinned is not None
            if pvis != pin.get_visible() or (pvis and pin.get_xdata()[0] != st.pinned):
                pin.set_visible(pvis)
                if pvis:
                    pin.set_xdata([st.pinned, st.pinned])
                changed = True
        return changed


def nearest(seq, x) -> int:
    """Index of the value in seq nearest to x."""
    best, bi = None, 0
    for i, v in enumerate(seq):
        if v is None:
            continue
        d = abs(v - x)
        if best is None or d < best:
            best, bi = d, i
    return bi


def nan(v):
    return float("nan") if v is None else v


def arr(values):
    import numpy as np
    return np.array([nan(v) for v in values], dtype=float)
