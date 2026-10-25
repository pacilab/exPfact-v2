"""
DIVE page — Deuterium Interactive Visualization Engine, inside the GUI.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    Replaces the old Analysis page. Four views over one workspace, as in the
    DIVE web app: Workspace, Single result, Replicate ensemble and
    Differential, plus the dataset drawer (active dataset, comparison set,
    reference state) and the residue inspector. All numbers come from the
    DIVE backend, called in-process (ui/dive/api.py).
"""

from __future__ import annotations

import flet as ft

from ui.dive.state import DiveState
from ui.dive.tokens import TOKENS, series_color
from ui.theme import C
from ui.widgets import Choice, _safe_update

VIEWS = [("workspace", "Workspace"), ("results", "Results"),
         ("differential", "Differential")]


class DiveCtx:
    def __init__(self, app, state):
        self.app = app
        self.state = state
        self.token_override = None     # set while a figure is re-drawn for export (white, print colours)

    @property
    def tokens(self):
        return self.token_override or TOKENS["dark" if self.app.dark else "light"]


class DivePage:
    nav_label = "DIVE"
    title = "DIVE"
    icon = ft.Icons.SCUBA_DIVING_OUTLINED
    selected_icon = ft.Icons.SCUBA_DIVING

    def __init__(self, app):
        from ui.dive.differential import DifferentialView
        from ui.dive.inspector import Inspector
        from ui.dive.results import ResultsView
        from ui.dive.workspace import WorkspaceView

        self.app = app
        self.state = DiveState(app.page)
        self.ctx = DiveCtx(app, self.state)
        st = self.state
        self.views = {"workspace": WorkspaceView(self.ctx), "results": ResultsView(self.ctx),
                      "differential": DifferentialView(self.ctx)}
        self.switch = Choice(VIEWS, "workspace", on_change=lambda v: st.set_view(v),
                             icons={"workspace": ft.Icons.DASHBOARD_OUTLINED, "results": ft.Icons.SHOW_CHART,
                                    "differential": ft.Icons.COMPARE_ARROWS})
        self.stack = ft.Stack([ft.Container(v.control, visible=k == "workspace", left=0, right=0, top=0, bottom=0,
                                            padding=ft.Padding.only(left=20, right=20, top=16, bottom=16))
                               for k, v in self.views.items()], expand=True)
        self.drawer_list = ft.Column(spacing=6, scroll=ft.ScrollMode.AUTO, expand=True)
        self.drawer_count = ft.Text("Datasets (0)", size=14, weight=ft.FontWeight.W_600)
        self.drawer = ft.Container(
            ft.Column([self.drawer_count, self.drawer_list], spacing=8, expand=True), width=290,
            padding=ft.Padding.only(left=14, right=10, top=12, bottom=12), bgcolor=C.SURFACE_CONTAINER_LOW,
            border=ft.Border.only(right=ft.BorderSide(1, C.OUTLINE_VARIANT)))
        self.drawer_btn = ft.IconButton(ft.Icons.VIEW_SIDEBAR_OUTLINED, tooltip="Show / hide datasets",
                                        on_click=self._toggle_drawer)
        self.inspector = Inspector(self.ctx)
        # the view switch lives in the app's own header, like any other page control
        self.header_control = ft.Row([
            self.drawer_btn, self.switch.control,
            ft.IconButton(ft.Icons.REFRESH, on_click=self._reload,
                          tooltip="Reload from disk (drop cached runs so edited folders are re-read)"),
        ], spacing=4, vertical_alignment=ft.CrossAxisAlignment.CENTER)
        self.control = ft.Row([self.drawer, self.stack, self.inspector.control], expand=True, spacing=0,
                              vertical_alignment=ft.CrossAxisAlignment.STRETCH)
        st.on("view", self._view_changed)
        st.on("active", lambda: self.app.refresh_header(self))
        st.on("datasets", self._render_drawer)
        self._render_drawer()

    @property
    def subtitle(self) -> str:
        view = dict(VIEWS)[self.state.view]
        ds = self.state.active
        return f"{view} · {ds.label}" if ds is not None and self.state.view != "workspace" else \
            f"{view} · Deuterium Interactive Visualization Engine"

    def _toggle_drawer(self, e=None):
        self.drawer.visible = not self.drawer.visible
        self.drawer.update()

    async def _reload(self, e=None):
        from ui.dive import api
        await api.reload()
        self.state.clear_cache()
        self.views["results"].rebuild()
        self.state.emit("active")
        self.app.toast("Cached runs dropped; views re-read their folders.", "ok")

    def _view_changed(self):
        v = self.state.view
        if self.switch.value != v:
            self.switch.value = v
        for (k, _), c in zip(self.views.items(), self.stack.controls):
            c.visible = k == v
        self.app.refresh_header(self)
        hook = getattr(self.views[v], "on_show", None)
        if hook:
            hook()
        _safe_update(self.stack)
        self.state.shown()

    def on_show(self):
        """Back on the DIVE page: charts redrawn while it was hidden (e.g. a palette change) draw now."""
        self.state.shown()

    def _render_drawer(self):
        st, t = self.state, self.ctx.tokens
        self.drawer_count.value = f"Datasets ({len(st.datasets)})"
        if not st.datasets:
            self.drawer_list.controls = [ft.Text("Nothing loaded yet. Open the workspace and point DIVE at a results "
                                                 "directory.", size=14, color=C.ON_SURFACE_VARIANT)]
        else:
            items = []
            for d in st.datasets:
                in_cmp = d.id in st.comparison_ids
                meta = (f"{(d.details or {}).get('n_peptides', '?')} peptides · "
                        f"{(d.details or {}).get('n_replicates', '?')} runs" if d.kind == "run" else "DynamX state")
                if d.warnings:
                    meta += f" · {len(d.warnings)} warning{'s' if len(d.warnings) > 1 else ''}"
                items.append(ft.Container(
                    ft.Row([
                        ft.Container(width=5, height=44, border_radius=3, bgcolor=series_color(t, d.color_index)),
                        ft.Column([
                            ft.Text(d.label, size=14, weight=ft.FontWeight.W_600, max_lines=1,
                                    overflow=ft.TextOverflow.ELLIPSIS, tooltip=d.id),
                            ft.Text(meta, size=12, color=C.ON_SURFACE_VARIANT),
                            ft.Row([
                                ft.Checkbox(label="compare", value=in_cmp, label_style=ft.TextStyle(size=13),
                                            visual_density=ft.VisualDensity.COMPACT,
                                            on_change=lambda e, i=d.id: st.toggle_comparison(i)),
                                ft.Radio(value=d.id, label="reference", label_style=ft.TextStyle(size=13),
                                         visual_density=ft.VisualDensity.COMPACT, visible=in_cmp),
                            ], spacing=0),
                        ], spacing=1, expand=True),
                    ], spacing=8),
                    padding=ft.Padding.only(left=6, right=4, top=6, bottom=4), border_radius=10,
                    bgcolor=C.SECONDARY_CONTAINER if d.id == st.active_id else C.SURFACE_CONTAINER,
                    on_click=lambda e, i=d.id: st.set_active(i),
                ))
            self.drawer_list.controls = [ft.RadioGroup(ft.Column(items, spacing=6), value=st.reference_id,
                                                       on_change=lambda e: st.set_reference_state(e.control.value))]
        _safe_update(self.drawer)

    def on_theme_changed(self):
        self.state.emit("theme")
        self._render_drawer()

    async def primary_action(self):
        pass
