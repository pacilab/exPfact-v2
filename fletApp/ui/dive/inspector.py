"""
DIVE residue inspector.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    Side panel for the pinned residue: its ln P distribution across the
    runs, its groups with their shares (largest first) and which group holds the
    middle run and the best run, the middle and best run values, bound
    occupancy, reporting peptides and resolution block. Arrow buttons step
    along the sequence. Drag the left edge to resize (double-click resets);
    the width is remembered. Port of DIVE's ResidueInspector.tsx.
"""

from __future__ import annotations

import flet as ft
import numpy as np

from ui.dive.chart import Chart, nearest
from ui.dive.help import help_button
from ui.dive.tokens import CLASS_HINT, CLASS_LABEL
from ui.theme import C
from ui.widgets import _safe_update


DEFAULT_WIDTH, MIN_WIDTH, MAX_WIDTH = 400, 300, 900     # px; also at most 70 % of the window


class Inspector:
    def __init__(self, ctx):
        self.ctx = ctx
        self.data = None
        self.title = ft.Text("", size=28, weight=ft.FontWeight.W_700)
        self.cls = ft.Text("", size=14, color=C.ON_SURFACE_VARIANT)
        self.hint = ft.Row([], spacing=6, vertical_alignment=ft.CrossAxisAlignment.START)
        self.chart = Chart(ctx, height=190, name="residue")
        self.body = ft.Column(spacing=8)
        nav = ft.Row([
            ft.Text("Residue Inspector", size=15, weight=ft.FontWeight.W_600,
                    expand=True),
            ft.IconButton(ft.Icons.CHEVRON_LEFT, icon_size=18, tooltip="Previous residue",
                          on_click=lambda e: self._step(-1)),
            ft.IconButton(ft.Icons.CHEVRON_RIGHT, icon_size=18, tooltip="Next residue",
                          on_click=lambda e: self._step(1)),
            help_button("inspector"),
            ft.IconButton(ft.Icons.CLOSE, icon_size=18, tooltip="Close", on_click=lambda e: ctx.state.set_pinned(None)),
        ], spacing=0)
        # drag handle on the left edge: drag to resize, double-click to reset; the width is remembered
        self.grip = ft.Container(width=6, bgcolor=ft.Colors.TRANSPARENT)
        handle = ft.GestureDetector(
            content=self.grip, mouse_cursor=ft.MouseCursor.RESIZE_LEFT_RIGHT, drag_interval=16,
            on_horizontal_drag_start=self._drag_start, on_horizontal_drag_update=self._drag,
            on_horizontal_drag_end=self._drag_end, on_double_tap=self._reset_width,
            on_enter=lambda e: self._grip_hover(True), on_exit=lambda e: self._grip_hover(False))
        self.control = ft.Container(
            ft.Row([handle, ft.Container(
                ft.Column([nav, ft.Row([self.title, self.cls], vertical_alignment=ft.CrossAxisAlignment.END),
                           self.hint, self.chart.control, self.body], spacing=8, scroll=ft.ScrollMode.AUTO),
                padding=ft.Padding.only(left=8, top=14, right=14, bottom=14), expand=True)],
                spacing=0, vertical_alignment=ft.CrossAxisAlignment.STRETCH),
            width=self._saved_width(), visible=False, bgcolor=C.SURFACE_CONTAINER_LOW,
            border=ft.Border.only(left=ft.BorderSide(1, C.OUTLINE_VARIANT)),
        )
        self._drag_from = None
        ctx.state.on("pinned", self._changed)
        ctx.state.on("ensemble", self._changed)
        ctx.state.on("active", self._changed)

    # ── width ───────────────────────────────────────────────────────────────
    def _settings(self):
        return getattr(self.ctx.app, "settings", None)

    def _saved_width(self) -> float:
        st = self._settings()
        try:
            w = float(st.ui_get("inspector_width", DEFAULT_WIDTH)) if st else DEFAULT_WIDTH
        except (TypeError, ValueError):
            w = DEFAULT_WIDTH
        return self._clamp(w)

    def _clamp(self, w: float) -> float:
        page_w = None
        try:
            page_w = self.ctx.app.page.width
        except Exception:
            pass
        hi = min(MAX_WIDTH, 0.7 * page_w) if page_w else MAX_WIDTH
        return max(MIN_WIDTH, min(w, max(hi, MIN_WIDTH)))

    def _grip_hover(self, on: bool):
        self.grip.bgcolor = ft.Colors.with_opacity(0.35, C.PRIMARY) if on or self._drag_from else ft.Colors.TRANSPARENT
        _safe_update(self.grip)

    def _drag_start(self, e):
        self._drag_from = (e.global_position.x, self.control.width or DEFAULT_WIDTH)

    def _drag(self, e):
        if self._drag_from is None:
            return
        x0, w0 = self._drag_from
        w = self._clamp(w0 + (x0 - e.global_position.x))      # the panel is on the right: drag left = wider
        if w != self.control.width:
            self.control.width = w
            _safe_update(self.control)

    def _drag_end(self, e=None):
        self._drag_from = None
        self._grip_hover(False)
        st = self._settings()
        if st:
            st.ui_set("inspector_width", round(self.control.width or DEFAULT_WIDTH))

    def _reset_width(self, e=None):
        self.control.width = DEFAULT_WIDTH
        _safe_update(self.control)
        self._drag_end()

    def _step(self, d: int):
        st = self.ctx.state
        n = len(self.data["residues"]) if self.data else 10 ** 6
        if st.pinned is not None:
            st.set_pinned(int(min(max(1, st.pinned + d), n)))

    async def _changed(self):
        st = self.ctx.state
        ds = st.active
        if st.pinned is None or ds is None or ds.kind != "run":
            self.control.visible = False
            _safe_update(self.control)
            return
        self.control.visible = True
        self.title.value = f"{st.pinned}"
        _safe_update(self.control)
        try:
            self.data = await st.overview(ds.id)
        except Exception as exc:
            self.body.controls = [ft.Text(str(exc), color="#c93a3a", size=14)]
            _safe_update(self.body)
            return
        self._render()

    def _render(self):
        st, data, t = self.ctx.state, self.data, self.ctx.tokens
        r = st.pinned
        if r is None or not (1 <= r <= len(data["table"])):
            return
        row = data["table"][r - 1]
        cls = row["class"]
        self.title.value = f"{row.get('aa') or ''}{r}"
        self.cls.value = CLASS_LABEL[cls]
        self.hint.controls = [ft.Container(width=10, height=10, border_radius=3, bgcolor=t.classes[cls],
                                           margin=ft.Margin.only(top=3)),
                              ft.Text(CLASS_HINT[cls], size=14, color=C.ON_SURFACE_VARIANT, expand=True)]
        dens = data["density"]
        z = [bins[r - 1] for bins in dens["z"]]
        colours = [t.accent, t.warm] + t.categorical[2:]
        # groups biggest first; a group's colour follows that rank, in the list and in the chart's bands
        modes = sorted(row.get("modes") or [], key=lambda m: -m["share"])
        # the overall best (lowest-cost) run is in the group whose own lowest-cost run it is
        best_run = data.get("best_run")
        best_est = next((e for e in data.get("estimators") or [] if e.get("key") == "best"), None)
        best_v = best_est["profile"][r - 1] if best_est and r - 1 < len(best_est["profile"]) else None
        if all(v is None for v in z):
            self.chart.clear("No distribution: nothing to fit at this residue.")
        else:
            lb, ub = data["bounds"]

            def build(fig, tt):
                ax = fig.add_subplot(111)
                fig.subplots_adjust(left=0.04, right=0.98, top=0.95, bottom=0.25)
                cen = np.array(dens["centres"])
                vals = np.array([0 if v is None else v for v in z])
                w = (cen[1] - cen[0]) * 0.9 if len(cen) > 1 else 0.3
                ax.bar(cen, vals, width=w, color=tt.accent, alpha=0.85)
                for k, m in enumerate(modes):
                    ax.axvspan(m["q25"], m["q75"], color=colours[k % len(colours)], alpha=0.14, lw=0)
                if row.get("medoid") is not None:
                    ax.axvline(row["medoid"], color=tt.text, lw=1.3, ls=":")
                ax.set_xlim(min(lb, 0) - 0.3, ub + 0.3)
                ax.set_yticks([])
                ax.grid(False)
                ax.set_xlabel("ln P across all runs" if data["runs"] == "all" else "ln P across indistinguishable runs")

                def hover(ev):
                    i = nearest(list(cen), ev.xdata)
                    return f"ln P {cen[i]:.2f}\nrelative density {vals[i]:.2f}", None
                return hover
            self.chart.draw(build)

        body = []
        if row.get("bound_statement"):
            body.append(ft.Container(ft.Text(spans=[ft.TextSpan("Report as a bound: ", style=ft.TextStyle(
                weight=ft.FontWeight.W_700)), ft.TextSpan(row["bound_statement"] + ".")], size=14), padding=10,
                border_radius=8, bgcolor=ft.Colors.with_opacity(0.1, t.warm)))
        if modes:
            body.append(ft.Text(f"{len(modes)} groups" if len(modes) > 1 else "One group", size=15,
                                weight=ft.FontWeight.W_600))
            for k, m in enumerate(modes):
                col = colours[k % len(colours)]
                wall = "≤ bound " if m.get("wall") == "lower" else "≥ bound " if m.get("wall") == "upper" else ""
                body.append(ft.Row([
                    ft.Container(width=10, height=10, border_radius=5, bgcolor=col, margin=ft.Margin.only(top=4)),
                    ft.Column([
                        ft.Text(spans=[ft.TextSpan(f"{wall}{m['centre']:.2f}", style=ft.TextStyle(font_family="monospace")),
                                       ft.TextSpan(f" ln P · IQR {m['q25']:.2f}–{m['q75']:.2f}",
                                                   style=ft.TextStyle(color=C.ON_SURFACE_VARIANT))]
                                + ([ft.TextSpan("  middle run", style=ft.TextStyle(color=t.accent, weight=ft.FontWeight.W_700))]
                                   if m.get("holds_medoid") else [])
                                + ([ft.TextSpan("  best run", style=ft.TextStyle(color=t.text2, weight=ft.FontWeight.W_700))]
                                   if best_run and m.get("best_run") == best_run else []), size=14),
                        ft.ProgressBar(value=m["share"], color=col, bgcolor=C.SURFACE_CONTAINER_HIGHEST, height=5,
                                       border_radius=3),
                    ], spacing=4, expand=True),
                    ft.Column([ft.Text(f"{m['share'] * 100:.0f}%", size=14, font_family="monospace"),
                               ft.Text(f"{m['n_runs']} runs", size=12, color=C.ON_SURFACE_VARIANT)],
                              spacing=0, horizontal_alignment=ft.CrossAxisAlignment.END),
                ], vertical_alignment=ft.CrossAxisAlignment.START))
            if (row.get("other") or 0) >= 0.005:
                body.append(ft.Text(f"Other: {row['other'] * 100:.0f}% of runs sit in piles too small to be a group "
                                    "(under 10% of runs each).", size=13, color=C.ON_SURFACE_VARIANT))
            if len(modes) > 1:
                body.append(ft.Text("Best cost per group: " + " vs ".join(f"{m['best_cost']:.4g}" for m in modes)
                                    + (". The data do not choose between groups; read their shares, not a single "
                                       "value." if cls == "split" else "."), size=13, color=C.ON_SURFACE_VARIANT))
        mates = [x["residue"] for x in data["table"] if row.get("block") is not None and x.get("block") == row["block"]]

        def p(v):
            return f"{(v or 0) * 100:.0f}%"
        kv = [("Middle run profile", "—" if row.get("medoid") is None else f"{row['medoid']:.2f}"),
              ("Best run profile", "—" if best_v is None or row.get("medoid") is None else f"{best_v:.2f}"),
              ("Median · IQR", f"{row.get('median') or 0:.2f} · {row.get('iqr') or 0:.2f}"
               if row.get("median") is not None else "—"),
              ("On lower / upper bound", f"{p(row.get('at_lower'))} / {p(row.get('at_upper'))}"),
              ("Reporting peptides", str(row.get("n_peptides"))),
              ("Resolution block", f"{mates[0]}–{mates[-1]} ({len(mates)} residues)" if len(mates) > 1
               else "single residue" if mates else "—")]
        body.append(ft.Divider(height=8))
        body += [ft.Row([ft.Text(k, size=14, color=C.ON_SURFACE_VARIANT, width=150), ft.Text(v, size=14)])
                 for k, v in kv]
        if len(mates) > 1:
            body.append(ft.Text("Residues in one block are seen by exactly the same peptides; the data fix their "
                                "combined exchange, not which residue carries which value.", size=13,
                                color=C.ON_SURFACE_VARIANT))
        self.body.controls = body
        _safe_update(self.control)
