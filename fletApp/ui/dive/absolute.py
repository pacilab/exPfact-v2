"""
DIVE single-result view.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    The fit panels of the Results view (ui/dive/results.py), from the web
    app's AbsoluteView: protection profile (every run, summaries, percentile
    band, reference overlay and agreement), uptake per peptide (measured,
    predicted, continuous model), fit quality, coverage, back-exchange and
    predicted isotopic envelopes.
"""

from __future__ import annotations

import math
from typing import Optional

import flet as ft
import numpy as np
from matplotlib.collections import LineCollection

from ui.dive import api
from ui.dive.chart import Chart, arr, nearest, rgba
from ui.dive.common import agreement, column_mean, loading_line
from ui.dive.block_steps import RouteFinder, block_steps, draw_route, headline, reporting, route_text
from ui.dive.tokens import CLASS_LABEL, FITTED, STATUS_LABEL
from ui.dive.uptake_plot import draw_uptake, uptake_hover
from ui.dive.widgets import DataTable, legend_key, notice, panel, save_bytes, tile, tiles
from ui.theme import C
from ui.widgets import Choice, FileField, NumberField, Select, Toggle, _safe_update

def _legend_top(ax, ncol=4):
    h, l = ax.get_legend_handles_labels()
    if h:
        ax.legend(loc="lower left", bbox_to_anchor=(0, 1.0), ncol=ncol, fontsize=11.5, handlelength=1.8,
                  borderaxespad=0.2)


class _Panel:
    """Base: a panel that (re)loads from the backend and redraws."""

    def __init__(self, view):
        self.view = view
        self.ctx = view.ctx
        self.ds = view.ds
        self._gen = 0

    def reload(self):
        self._gen += 1
        self.ctx.app.page.run_task(self._load_guarded, self._gen)

    async def _load_guarded(self, gen):
        if self.view.ds is not self.ds:
            return
        try:
            await self.load(gen)
        except Exception as exc:   # every failure ends the spinner and is shown, never swallowed
            if gen != self._gen:
                return   # a newer load owns the spinner and the panel
            self._end_busy()
            msg = str(exc) if isinstance(exc, api.DiveError) else f"{type(exc).__name__}: {exc}"
            try:
                self.show_error(msg)
            except Exception:
                pass
            if not isinstance(exc, api.DiveError):
                self.ctx.app.console.write(f"DIVE panel failed: {msg}", "err")

    def _end_busy(self):
        for name in ("chart", "diff_chart", "map"):
            widget = getattr(self, name, None)
            if widget is not None and hasattr(widget, "busy"):
                try:
                    widget.busy(False)
                except Exception:
                    pass

    def show_error(self, msg):
        self.ctx.app.toast(msg, "error")


# ════════════════════════════════════════════════════════════════════════════
# Protection profile
# ════════════════════════════════════════════════════════════════════════════

class ProfilePanel(_Panel):
    def __init__(self, view):
        super().__init__(view)
        ctx, st = self.ctx, self.ctx.state
        self.data = None
        self.scope = Choice([("all", "All"), ("topN", "Top N"), ("topPct", "Top %")], "all", label_text="Runs",
                            on_change=lambda v: self._scope_changed())
        self.top_n = NumberField("N runs", 10, integer=True, min_value=1, width=110, on_change=lambda v: self.redraw())
        self.top_pct = NumberField("Top", 30, min_value=0.1, max_value=100, suffix="%", width=110,
                                   on_change=lambda v: self.redraw())
        self.top_n.tf.visible = self.top_pct.tf.visible = False
        self.show_runs = Toggle("show runs", True, on_change=lambda v: self.redraw())
        self.show_band = Toggle("percentile band", False, on_change=lambda v: self.redraw())
        self.shown = {"medoid": True, "best": False, "average": False}
        self.checks = ft.Row(spacing=4)
        self.ref = FileField(ctx.app, "Reference profile (.pfact from NMR, MD or a known answer)",
                             exts=["pfact", "txt"], value=st.references.get(self.ds.id, ""))
        self.chart = Chart(ctx, height=430, residue_axis=True, name=f"{self.ds.label}_protection_profile")
        self.errors = ft.Column()
        self.caption = ft.Text("", size=13, color=C.ON_SURFACE_VARIANT)
        self.extra = ft.Column(spacing=12)
        self.control = panel("Protection profile", [
            ft.Row([self.scope.control, self.top_n.control, self.top_pct.control, self.show_runs.control,
                    ft.Column([ft.Text("Summary lines", size=14, weight=ft.FontWeight.W_500,
                                       color=C.ON_SURFACE_VARIANT), self.checks], spacing=2),
                    self.show_band.control], spacing=18, wrap=True, vertical_alignment=ft.CrossAxisAlignment.END),
            ft.Row([ft.Container(self.ref.control, expand=True),
                    ft.OutlinedButton("Overlay", on_click=self._apply_ref),
                    ft.TextButton("Clear", on_click=self._clear_ref)], vertical_alignment=ft.CrossAxisAlignment.START),
            self.errors, self.chart.control, self.caption, self.extra,
        ], description="Every run drawn as a faint line, with the summary profiles you choose on top. Narrow the runs "
                       "to the best N or best % by cost, or hide them. Markers are coloured by residue class; hover "
                       "to trace a residue across charts, tap to inspect it, drag with the zoom tool to zoom.",
            actions=[ft.OutlinedButton("CSV", icon=ft.Icons.DOWNLOAD_OUTLINED, on_click=self._csv),
                     ft.OutlinedButton("Report", icon=ft.Icons.DESCRIPTION_OUTLINED, on_click=self._report)],
            help="profile")
        st.on("display", self.reload)
        st.on("reference", self.reload)
        st.on("theme", self.redraw)

    def _scope_changed(self):
        v = self.scope.value
        self.top_n.tf.visible, self.top_pct.tf.visible = v == "topN", v == "topPct"
        _safe_update(self.top_n.tf, self.top_pct.tf)
        self.redraw()

    def _apply_ref(self, e=None):
        self.ctx.state.set_reference_profile(self.ds.id, self.ref.value)

    def _clear_ref(self, e=None):
        self.ref.value = ""
        self.ctx.state.set_reference_profile(self.ds.id, "")

    async def _csv(self, e=None):
        data, name = await api.export_profile_csv(self.ds.id, self.ctx.state.display.protection_unit)
        await save_bytes(self.ctx.app, data, name)

    async def _report(self, e=None):
        data, name = await api.export_run_report(self.ds.id)
        await save_bytes(self.ctx.app, data, name)

    def show_error(self, msg):
        self.errors.controls = [notice(msg, "error")]
        _safe_update(self.errors)

    async def load(self, gen):
        st = self.ctx.state
        self.chart.busy(True)
        data = await api.profile(path=self.ds.id, unit=st.display.protection_unit,
                                 reference_pfact=st.references.get(self.ds.id) or None)
        if gen != self._gen:
            return
        self.chart.busy(False)
        self.data = data
        msgs = [notice(data["reference_error"], "error")] if data.get("reference_error") else []
        self.errors.controls = msgs
        _safe_update(self.errors)
        self.redraw()

    # ── selection & summaries ──
    def _selection(self):
        runs = self.data.get("runs") if self.data else None
        n = len(runs["profiles"]) if runs else 0
        if not n:
            return [], 0, ""
        scope = self.scope.value
        try:
            if scope == "topN":
                k = max(1, min(n, round(float(self.top_n.value or 1))))
            elif scope == "topPct":
                p = max(0.1, min(100, float(self.top_pct.value or 100)))
                k = max(1, round(n * p / 100))
            else:
                k = n
        except ValueError:
            k = n
        label = (f"all {n} runs" if scope == "all" else f"top {k} run{'s' if k != 1 else ''}" if scope == "topN"
                 else f"top {self.top_pct.text}% ({k} runs)")
        return runs["profiles"][:k], n, label

    def _summaries(self, selected, label):
        p, out = self.data, {}
        runs = p.get("runs")
        if p["series"].get("medoid"):
            run = p["identifiability"].get("medoid_run")
            out["medoid"] = (p["series"]["medoid"], f"Middle run ({run})" if run else "Middle run")
        if p["series"].get("best"):
            out["best"] = (p["series"]["best"], f"Best run ({runs['stems'][runs['best_index']]})" if runs else "Best run")
        if selected:
            out["average"] = (column_mean(selected), f"Average of {label}")
        elif p["series"].get("mean"):
            out["average"] = (p["series"]["mean"], "Average (average.pfact)")
        return out

    def _publish_selection(self, k, label):
        """Tell the Results view which runs the average uses (Which profile to report, cost landscape)."""
        if k is None or (getattr(self.view, "avg_k", None), getattr(self.view, "avg_label", None)) == (k, label):
            return
        setter = getattr(self.view, "set_average_runs", None)
        if setter:
            setter(k, label)

    def redraw(self):
        if not self.data:
            return
        t = self.ctx.tokens
        p = self.data
        classes = p["identifiability"].get("classes")
        selected, n_runs, sel_label = self._selection()
        summ = self._summaries(selected, sel_label)
        colour = {"medoid": t.accent, "best": t.categorical[2], "average": t.warm}
        order = [k for k in ("medoid", "best", "average") if k in summ]
        self._publish_selection(len(selected) if selected else None, sel_label)
        self.checks.controls = [
            ft.Checkbox(label="Middle run" if k == "medoid" else k.capitalize(), value=self.shown[k], tooltip=summ[k][1],
                        fill_color={ft.ControlState.SELECTED: colour[k]}, label_style=ft.TextStyle(size=14),
                        on_change=lambda e, k=k: (self.shown.__setitem__(k, e.control.value), self.redraw()))
            for k in order]
        _safe_update(self.checks)
        ticked = [k for k in order if self.shown[k]]
        x = np.array(p["residues"], dtype=float)
        seq = p.get("sequence") or []
        status = p["identifiability"]["status"]
        ref = p.get("reference")

        def build(fig, tt):
            ax = fig.add_subplot(111)
            fig.subplots_adjust(left=0.07, right=0.99, top=0.88, bottom=0.12)
            if classes:
                for i, c in enumerate(classes):
                    if c in ("uncovered", "non_exchangeable"):
                        ax.axvspan(x[i] - 0.5, x[i] + 0.5, color=tt.classes[c], alpha=0.35, lw=0, zorder=0)
            else:
                shade = {"uncovered": (tt.caution[1], 0.09), "unresolved": (tt.caution[0], 0.10),
                         "non_exchangeable": ("#84827b", 0.10)}
                for i, sname in enumerate(status):
                    if sname in shade:
                        c, a = shade[sname]
                        ax.axvspan(x[i] - 0.5, x[i] + 0.5, color=c, alpha=a, lw=0, zorder=0)
            if self.show_band.value and p["bands"].get("p10") and p["bands"].get("p90"):
                ax.fill_between(x, arr(p["bands"]["p10"]), arr(p["bands"]["p90"]), color=rgba(tt.band), lw=0,
                                label="10th–90th percentile")
                ax.fill_between(x, arr(p["bands"]["p25"]), arr(p["bands"]["p75"]), color=rgba(tt.band_inner), lw=0,
                                label="25th–75th percentile")
            if self.show_runs.value and selected:
                segs = [np.column_stack([x, arr(y)]) for y in selected]
                alpha = min(0.5, max(0.035, 1.5 / math.sqrt(len(selected))))
                ax.add_collection(LineCollection(segs, colors=tt.muted, linewidths=1, alpha=alpha,
                                                 label=f"Runs: {sel_label}"))
            for k in reversed(ticked):
                y, lab = summ[k]
                ax.plot(x, arr(y), color=colour[k], lw=2.6 if k == "medoid" else 2,
                        ls="-", label=lab, zorder=4)
            if ticked and classes:
                y0 = arr(summ[ticked[0]][0])
                ax.scatter(x, y0, s=26, c=[tt.classes[c] for c in classes], edgecolors=tt.surface_raised,
                           linewidths=0.8, zorder=5)
            if ref:
                ax.scatter(x, arr(ref), s=46, facecolors=tt.surface_raised, edgecolors=tt.warm, linewidths=1.8,
                           zorder=6, label="Reference profile")
            ax.set_xlabel("Residue")
            ax.set_ylabel(p.get("y_label") or "Protection")
            ax.set_xlim(x.min() - 1, x.max() + 1)
            _legend_top(ax)

            def hover(ev):
                i = nearest(list(x), ev.xdata)
                r = int(x[i])
                aa = seq[i] if i < len(seq) else ""
                cls = CLASS_LABEL[classes[i]] if classes else STATUS_LABEL.get(status[i], status[i])
                lines = [f"{aa}{r} · {cls}"]
                for k in ticked:
                    v = summ[k][0][i]
                    lines.append(f"{k:<8} {'—' if v is None else f'{v:.2f}'}")
                if ref and ref[i] is not None:
                    lines.append(f"reference {ref[i]:.2f}")
                return "\n".join(lines), r
            return hover
        self.chart.draw(build)
        runs = p.get("runs")
        if runs:
            self.caption.value = (f"Runs: {sel_label}{'' if self.show_runs.value else ' (lines hidden)'}, ranked by "
                                  f"{runs['ranked_by']}"
                                  + (" — only the all.sp solutions are available for this run" if runs["source"] == "all.sp"
                                     else "") + ". The average is taken over the selected runs."
                                  + (f" Band: {p['band_source']}." if self.show_band.value and p.get("band_source") else ""))
        else:
            self.caption.value = "This run has no solution ensemble; only its summary profiles are shown."
        extra = []
        counts = p["identifiability"].get("counts")
        if counts and not classes:
            extra.append(legend_key([(self.ctx.tokens.caution[0], f"Solutions disagree — {counts['unresolved']} residues (IQR > "
                                                 f"{p['identifiability']['unresolved_iqr_threshold']})"),
                                     (self.ctx.tokens.caution[1], f"No coverage — {counts['uncovered']}"),
                                     ("#7c8690", f"Non-exchangeable — {counts['non_exchangeable']}")]))
        if ref and ticked:
            rows = [{"series": summ[k][1], **agreement(summ[k][0], ref)} for k in ticked]
            extra.append(ft.Text("Agreement with the reference", size=15, weight=ft.FontWeight.W_600))
            extra.append(DataTable(self.ctx.app, [("series", "Profile", None), ("n", "Residues", None),
                                                  ("pearson", "Pearson r", 3), ("spearman", "Spearman ρ", 3),
                                                  ("rmse", "RMSE", 3), ("mae", "MAE", 3), ("bias", "Bias", 3)], rows,
                                   caption="Over residues present in both; follows the summary lines ticked above. For "
                                           "a censoring-aware comparison use the Reference section of the ensemble view.",
                                   export_name="agreement").control)
        if self.ctx.state.display.show_tables:
            rows = []
            for i, r in enumerate(p["residues"]):
                row = {"residue": r, "aa": seq[i] if i < len(seq) else "",
                       "status": CLASS_LABEL[classes[i]] if classes else STATUS_LABEL.get(status[i]),
                       "reference": ref[i] if ref else None}
                for k in ticked:
                    row[k] = summ[k][0][i]
                rows.append(row)
            extra.append(DataTable(self.ctx.app, [("residue", "Residue", None), ("aa", "AA", None),
                                                  ("status", "Class", None)]
                                   + [(k, summ[k][1], 3) for k in ticked] + [("reference", "Reference", 3)], rows,
                                   max_rows=2000, export_name="protection_values").control)
        self.extra.controls = extra
        _safe_update(self.caption, self.extra)


# ════════════════════════════════════════════════════════════════════════════
# Uptake
# ════════════════════════════════════════════════════════════════════════════

PAGE = 12


class UptakePanel(_Panel):
    def __init__(self, view):
        super().__init__(view)
        st = self.ctx.state
        self.page_i = 0
        self.selected: Optional[list] = None
        self.data = None
        self.curves = Toggle("continuous prediction", False, on_change=lambda v: self.reload())
        self.t_min = NumberField("Time from", "", min_value=0, width=130, allow_text=("",),
                                 on_change=lambda v: self.reload())
        self.t_max = NumberField("to", "", min_value=0, width=130, allow_text=("",), on_change=lambda v: self.reload())
        self.pager = ft.Text("", size=14, font_family="monospace", color=C.ON_SURFACE_VARIANT)
        self.prev = ft.IconButton(ft.Icons.CHEVRON_LEFT, on_click=lambda e: self._page(-1))
        self.next = ft.IconButton(ft.Icons.CHEVRON_RIGHT, on_click=lambda e: self._page(1))
        self.all_btn = ft.TextButton("Show all", visible=False, on_click=lambda e: self.select(None))
        self.notes = ft.Column()
        self.chart = Chart(self.ctx, height=640, name=f"{self.ds.label}_uptake", on_export=self._export_dialog)
        self.values_box = ft.Column()          # "show tables": every peptide's values at its measured times
        self._all = None                       # (key, uptake of all peptides) behind that table
        self.control = panel("Deuterium uptake per peptide", [
            ft.Row([self.curves.control, self.t_min.control, self.t_max.control,
                    ft.Text("Leave blank to bracket the measured range automatically.", size=13,
                            color=C.ON_SURFACE_VARIANT)], spacing=16, wrap=True,
                   vertical_alignment=ft.CrossAxisAlignment.CENTER),
            self.notes, self.chart.control, self.values_box,
        ], description="Points are measured; the dashed line is this run's prediction at the measured exposures. "
                       "Each title gives the fit of that peptide: R², Pearson r, Spearman ρ and RMSE of measured "
                       "against predicted. Switch on 'continuous prediction' for the forward model on a dense time "
                       "grid. The download button asks whether to save this view, all peptides or chosen ones.",
            actions=[self.prev, self.pager, self.next, self.all_btn], help="uptake.panel")
        st.on("display", self.reload)
        st.on("theme", self.redraw)

    def _n(self):
        return len(self.view.peptides) or (self.ds.details or {}).get("n_peptides", 0)

    def _rows(self):
        if self.selected:
            return self.selected
        start = self.page_i * PAGE
        return list(range(start, min(start + PAGE, self._n())))

    def _page(self, d):
        pages = max(1, math.ceil(self._n() / PAGE))
        self.page_i = min(max(0, self.page_i + d), pages - 1)
        self.reload()

    def select(self, rows: Optional[list]):
        self.selected = rows
        self.reload()

    def peptides_ready(self):
        self._values_table()

    async def load(self, gen):
        st = self.ctx.state
        d = st.display
        rows = self._rows()
        pages = max(1, math.ceil(self._n() / PAGE))
        self.pager.value = f"{len(self.selected)} selected" if self.selected else f"{self.page_i + 1} / {pages}"
        self.prev.disabled = bool(self.selected) or self.page_i == 0
        self.next.disabled = bool(self.selected) or self.page_i >= pages - 1
        self.all_btn.visible = bool(self.selected)
        _safe_update(self.pager, self.prev, self.next, self.all_btn)
        if not rows:
            return
        self.chart.busy(True)
        tmin = self.t_min.text or None
        tmax = self.t_max.text or None
        data = await api.uptake(path=self.ds.id, peptide_rows=rows,
                                scale=None if d.uptake_scale == "native" else d.uptake_scale, time_unit=d.time_unit,
                                dense=self.curves.value, t_min=float(tmin) if tmin else None,
                                t_max=float(tmax) if tmax else None)
        if gen != self._gen:
            return
        self.chart.busy(False)
        self.data = data
        notes = [notice(n, "info") for n in data.get("notes", []) if "kint reference" not in n]
        if data["scale"] != data["native_scale"]:
            notes.append(notice(f"This run was fitted on the {'absolute' if data['native_scale'] == 'Da' else 'fractional'} "
                                f"scale; values are shown converted to {'daltons' if data['scale'] == 'Da' else 'fractions'}.",
                                "warning"))
        self.notes.controls = notes
        _safe_update(self.notes)
        self.redraw()

    def redraw(self):
        u = self.data
        if not u:
            return
        log = self.ctx.state.display.log_time
        peps = u["peptides"]
        n = len(peps)
        cols = 3 if n > 1 else 1
        nrows = math.ceil(n / cols)
        self.chart.set_height(max(300, 270 * nrows))
        _safe_update(self.chart.canvas_box)
        curves = self.curves.value

        def build(fig, t):
            amap = draw_uptake(fig, u, list(range(n)), t, log=log, cols=cols, curves=curves)
            h = max(fig.get_figheight() * fig.dpi, 1)          # px: room for the 3-line titles and the x label
            fig.subplots_adjust(left=0.07, right=0.99, top=1 - 70 / h, bottom=55 / h, hspace=0.8, wspace=0.22)
            return uptake_hover(u, amap, curves)
        self.chart.draw(build)
        self._values_table()

    def _values_table(self):
        """With "show tables" on: one table of every peptide × measured time (click a row to plot that peptide)."""
        if not self.ctx.state.display.show_tables:
            self.values_box.controls = []
            _safe_update(self.values_box)
            return
        d = self.ctx.state.display
        key = (d.uptake_scale, d.time_unit, len(self.view.peptides))
        if self._all and self._all[0] == key:
            self._fill_values(self._all[1])
            return
        self.values_box.controls = [loading_line("Loading the values of every peptide…")]
        _safe_update(self.values_box)
        self.ctx.app.page.run_task(self._load_all, key)

    async def _load_all(self, key):
        d = self.ctx.state.display
        try:
            u = await api.uptake(path=self.ds.id, peptide_rows=list(range(self._n())),
                                 scale=None if d.uptake_scale == "native" else d.uptake_scale, time_unit=d.time_unit,
                                 dense=False)
        except api.DiveError as exc:
            self.values_box.controls = [notice(str(exc), "error")]
            _safe_update(self.values_box)
            return
        self._all = (key, u)
        if self.ctx.state.display.show_tables:
            self._fill_values(u)

    def _fill_values(self, u):
        T, rows = u.get("measured_times") or [], []
        resid = {p["index"]: p.get("residual") for p in self.view.peptides}
        for i, pep in enumerate(u["peptides"]):
            meas = u["measured"][i] if u.get("measured") else []
            fit = u["fitted"][i] if u.get("fitted") else [None] * len(T)
            for k, m in enumerate(meas):
                if m is None or not T[k]:
                    continue
                f = fit[k] if k < len(fit) else None
                rows.append({"peptide": pep["index"], "range": f"{pep['start']}–{pep['end']}",
                             "sequence": pep.get("sequence") or "", "residual": resid.get(pep["index"]),
                             "time": T[k], "measured": m, "predicted": f, "diff": None if f is None else m - f,
                             "_row": pep["row"]})
        unit = u.get("scale") or ""
        self.values_box.controls = [
            ft.Text("Peptides and uptake values — click a row to plot that peptide on its own", size=15,
                    weight=ft.FontWeight.W_600),
            DataTable(self.ctx.app, [("peptide", "Peptide", None), ("range", "Range", None),
                                     ("sequence", "Sequence", None), ("residual", "Fit residual", 3),
                                     ("time", f"Time ({u.get('time_unit', '')})", 3),
                                     ("measured", f"Measured ({unit})", 3), ("predicted", f"Predicted ({unit})", 3),
                                     ("diff", "Measured − predicted", 3)],
                      rows, max_rows=5000, height=420,
                      on_row_click=lambda k: self.select([rows[k]["_row"]]),
                      caption=f"All {len(u['peptides'])} peptides at the times they were measured; "
                              "'Show all' (top right) goes back to the pages.",
                      export_name=f"{self.ds.label}_uptake_values").control]
        _safe_update(self.values_box)

    # ── export: this view, all peptides or chosen ones ──
    async def _export_dialog(self):
        app = self.ctx.app
        peps = self.view.peptides or (self.data or {}).get("peptides") or []
        if not peps:
            return
        shown = set(self._rows())
        pages = max(1, math.ceil(self._n() / PAGE))
        view_label = (f"Current view ({len(self.selected)} selected peptide{'s' if len(self.selected) != 1 else ''})"
                      if self.selected else f"Current view (page {self.page_i + 1}/{pages}, {len(shown)} peptides)")
        what = ft.RadioGroup(value="view", content=ft.Column([
            ft.Radio(value="view", label=view_label),
            ft.Radio(value="all", label=f"All peptides ({len(peps)})"),
            ft.Radio(value="choose", label="Choose peptides…")], spacing=0))
        boxes = [ft.Checkbox(label=f"{p['index']}: {p['start']}–{p['end']}  {p.get('sequence') or ''}",
                             value=p["row"] in shown, data=p["row"]) for p in peps]
        search = ft.TextField(label="Filter", dense=True, prefix_icon=ft.Icons.SEARCH, width=260)
        count = ft.Text("", size=13, color=C.ON_SURFACE_VARIANT)
        listing = ft.Column(boxes, spacing=0, scroll=ft.ScrollMode.AUTO, height=260)

        def refresh_count(e=None):
            count.value = f"{sum(b.value for b in boxes)} chosen"
            _safe_update(count)

        def set_all(v):
            for b in boxes:
                if b.visible:
                    b.value = v
            _safe_update(listing)
            refresh_count()

        def filt(e=None):
            q = (search.value or "").strip().lower()
            for b in boxes:
                b.visible = not q or q in b.label.lower()
            _safe_update(listing)

        for b in boxes:
            b.on_change = refresh_count
        search.on_change = filt
        chooser = ft.Column([ft.Row([search, ft.TextButton("All", on_click=lambda e: set_all(True)),
                                     ft.TextButton("None", on_click=lambda e: set_all(False)), count],
                                    vertical_alignment=ft.CrossAxisAlignment.CENTER), listing],
                            spacing=6, visible=False)

        def changed(e=None):
            chooser.visible = what.value == "choose"
            _safe_update(chooser)
        what.on_change = changed
        refresh_count()
        fmt = Choice([("pdf", "PDF"), ("png", "PNG (600 dpi)"), ("svg", "SVG")], "pdf")
        content = ft.Column([what, chooser, ft.Text("Format", size=14, weight=ft.FontWeight.W_600), fmt.control,
                             ft.Text("Pages of 5 × 5 peptides on a white background; a PDF holds every page, "
                                     "PNG and SVG save one file per page.", size=13, color=C.ON_SURFACE_VARIANT)],
                            tight=True, spacing=10)
        res = await app._dialog("Export uptake plots", content, [("Cancel", None, False), ("Export", "ok", True)],
                                icon=ft.Icons.DOWNLOAD_OUTLINED, width=620)
        if res != "ok":
            return
        rows = (sorted(shown) if what.value == "view" else [p["row"] for p in peps] if what.value == "all"
                else [b.data for b in boxes if b.value])
        if not rows:
            await app.alert("Nothing to export", "Choose at least one peptide.", "warn")
            return
        await self._export(rows, fmt.value)

    async def _export(self, rows, fmt):
        """Fetch the chosen peptides, then build and render the pages in the export process (never blocks the UI)."""
        from ui.dive import render_proc
        from ui.dive.chart import PRINT_DPI
        from ui.dive.tokens import print_tokens
        app, d = self.ctx.app, self.ctx.state.display
        path = await app.pick("save", title=f"Save uptake plots as {fmt.upper()}",
                              file_name=f"{self.ds.label}_uptake.{fmt}", exts=[fmt])
        if not path:
            return
        pages = math.ceil(len(rows) / 25)
        app.toast(f"Exporting {len(rows)} peptide{'s' if len(rows) != 1 else ''} "
                  f"({pages} page{'s' if pages != 1 else ''})… you can keep working.", "info")
        self.chart.busy(True)
        try:
            tmin, tmax = self.t_min.text or None, self.t_max.text or None
            u = await api.uptake(path=self.ds.id, peptide_rows=rows,
                                 scale=None if d.uptake_scale == "native" else d.uptake_scale, time_unit=d.time_unit,
                                 dense=self.curves.value, t_min=float(tmin) if tmin else None,
                                 t_max=float(tmax) if tmax else None)
            outs = await render_proc.run(render_proc.uptake_pages, u, print_tokens(), d.log_time, self.curves.value,
                                         self.ds.label, fmt, path, PRINT_DPI)
        except (api.DiveError, OSError) as exc:
            app.toast(f"Could not export: {exc}", "error")
            return
        finally:
            self.chart.busy(False)
        app.saved(outs[0] if len(outs) == 1 else f"{outs[0]} (+{len(outs) - 1} more)")


# ════════════════════════════════════════════════════════════════════════════
# Fit quality
# ════════════════════════════════════════════════════════════════════════════

class QualityPanel(_Panel):
    def __init__(self, view):
        super().__init__(view)
        self.res_chart = Chart(self.ctx, height=310, name=f"{self.ds.label}_peptide_residuals",
                               on_pick_x=self._pick_bar)
        # every run's per-peptide residuals from the *.diff files (the xmgrace *.diff view)
        self.diff_chart = Chart(self.ctx, height=340, name=f"{self.ds.label}_all_runs_diff")
        self.diff_band = Toggle("median and 25–75 % band", False, on_change=lambda v: self._draw_diffs())
        self.diff_log = Toggle("log y axis", False, on_change=lambda v: self._draw_diffs())
        self.diff_note = ft.Column()
        self.diffs = None
        self.par_chart = Chart(self.ctx, height=320, name=f"{self.ds.label}_parity")
        self.cost_chart = Chart(self.ctx, height=320, name=f"{self.ds.label}_replicate_costs")
        self.tiles = ft.Container()
        self.worst = ft.Column()
        self.cost_box = ft.Column([self.cost_chart.control])
        self.lb = ft.Column()
        self.order = []
        self.control = ft.Column([
            self.tiles,
            panel("Per-peptide residuals of every run (*.diff)", [
                ft.Row([self.diff_band.control, self.diff_log.control], spacing=16, wrap=True),
                self.diff_note, self.diff_chart.control],
                  description="The RMS difference between predicted and measured uptake of each peptide, one thin "
                              "line per run, read from the run folder's .diff files (as xmgrace *.diff). Lines are "
                              "coloured by how well the run fits overall (best dark, on top); the best run is solid, "
                              "the middle run dashed. A high, tight bundle = a peptide no run can fit; a wide "
                              "spread = runs disagree there.", help="quality.diff"),
            panel("Per-peptide fit residuals", [self.res_chart.control, self.worst],
                  description="Ranked worst first. The five largest are highlighted — a fit whose cost is dominated by "
                              "a handful of peptides is telling you about those peptides, not about the protein. Tap "
                              "a bar to open its uptake curve.", help="quality.residuals"),
            ft.ResponsiveRow([
                par_box := ft.Container(panel("Measured against predicted", [self.par_chart.control],
                                              description="Every peptide at every exposure. Systematic departure from "
                                                          "the diagonal is a model problem; scatter about it is noise.",
                                              help="quality.parity"),
                                        col={"xs": 12, "lg": 6}),
                cost_card := ft.Container(panel("Optimiser cost across replicates", [self.cost_box, self.lb],
                                   description="Each replicate starts from a different point. A long tail or several "
                                               "modes means the landscape has many acceptable answers — read the "
                                               "cost landscape next.",
                                   help="quality.cost_hist"), col={"xs": 12, "lg": 6},
                                   visible=self.view.ens_state == "none"),
            ], spacing=14, run_spacing=14),
        ], spacing=14)
        self.par_box, self.cost_card = par_box, cost_card
        self.ctx.state.on("theme", self.redraw)
        self.ctx.state.on("display", self.redraw)

    async def load(self, gen):
        self.view.quality_ready.append(lambda: self.redraw())
        self.redraw()
        import asyncio
        from ui.dive.diff_plot import load_diffs
        self.diff_chart.busy(True)
        d = await asyncio.to_thread(load_diffs, self.ds.id)
        if gen != self._gen:
            return
        self.diff_chart.busy(False)
        self.diffs = d
        if d is None:
            self.diff_note.controls = [notice("No .diff files in this run folder.", "info")]
            self.diff_chart.control.visible = False
            _safe_update(self.diff_note, self.diff_chart.control)
            return
        self._draw_diffs()

    def _draw_diffs(self):
        from ui.dive.diff_plot import draw_diffs
        d = self.diffs
        if not d:
            return
        ens = self.view.data if self.view.ensemble_available else None
        best = ens.get("best_run") if ens else None
        middle = ens.get("medoid_run") if ens else None
        spans = [f"{p['start']}–{p['end']}" for p in self.view.peptides] \
            if len(self.view.peptides) == len(d["peptides"]) else None
        n = len(d["stems"])
        self.diff_note.controls = [ft.Text(f"{n} run{'s' if n != 1 else ''} · {len(d['peptides'])} peptides",
                                           size=13, color=C.ON_SURFACE_VARIANT)]
        band, log = self.diff_band.value, self.diff_log.value
        self.diff_chart.draw(lambda fig, t: draw_diffs(fig, d, t, best=best, middle=middle, band=band, log=log,
                                                       spans=spans))
        _safe_update(self.diff_note)

    def _pick_bar(self, x):
        if self.order:
            i = int(round(x))
            if 0 <= i < len(self.order):
                self.view.open_peptide(self.order[i]["row"])

    def redraw(self):
        self._draw_diffs()                 # theme change, or the ensemble arrived (best / middle run known)
        q = self.view.quality
        if not q:
            return
        m = q["parity"].get("metrics") or {}
        sc = q["parity"].get("scale")
        self.tiles.content = tiles(
            tile("RMSE", "—" if m.get("rmse") is None else f"{m['rmse']:.4f}", "measured vs predicted uptake",
                 "Da" if sc == "Da" else "", help="quality.rmse"),
            tile("R²", "—" if m.get("r2") is None else f"{m['r2']:.4f}", f"{m.get('n_valid', 0)} peptide × timepoint values",
                 help="quality.r2"),
            tile("Bias", "—" if m.get("bias") is None else f"{m['bias']:+.4f}", "predicted − measured",
                 help="quality.bias"),
            tile("Solutions kept", str(q["n_accepted"]), f"of {q['n_replicates']} replicates", help="quality.kept"))
        if q.get("residuals"):
            order = sorted(({"p": p, "v": q["residuals"][i], "row": p["row"]} for i, p in enumerate(q["peptides"])),
                           key=lambda o: -(o["v"] if o["v"] is not None else -1e300))
            self.order = order

            def build(fig, tt):
                ax = fig.add_subplot(111)
                fig.subplots_adjust(left=0.07, right=0.99, top=0.95, bottom=0.3)
                xs = np.arange(len(order))
                ax.bar(xs, [o["v"] or 0 for o in order], color=[tt.warm if i < 5 else tt.categorical[0]
                                                                for i in range(len(order))], width=0.75)
                ax.set_xticks(xs)
                ax.set_xticklabels([f"{o['p']['start']}–{o['p']['end']}" for o in order], rotation=90, fontsize=9.5)
                ax.set_xlim(-0.6, len(order) - 0.4)
                ax.set_xlabel("Peptide (residue range)")
                ax.set_ylabel("Residual")
                ax.grid(axis="x", visible=False)

                def hover(ev):
                    i = int(round(ev.xdata))
                    if not 0 <= i < len(order):
                        return None
                    o = order[i]
                    return (f"Peptide {o['p']['index']} ({o['p']['start']}–{o['p']['end']})\n"
                            f"{o['p'].get('sequence') or ''}\nresidual {o['v']:.5f}"), None
                return hover
            self.res_chart.draw(build)
        if q.get("worst_peptides"):
            self.worst.controls = [DataTable(self.ctx.app, [("rank", "Rank", None), ("index", "Peptide", None),
                                                            ("start", "Start", None), ("end", "End", None),
                                                            ("sequence", "Sequence", None), ("residual", "Residual", 5)],
                                             q["worst_peptides"],
                                             on_row_click=lambda i: self.view.open_peptide(q["worst_peptides"][i]["row"]),
                                             caption="Click a row to inspect that peptide's uptake curve.",
                                             export_name="worst_peptides").control]
        obs, pred = q["parity"].get("observed"), q["parity"].get("predicted")
        if obs and pred:
            o, pr = arr(obs), arr(pred)

            def build_p(fig, tt):
                ax = fig.add_subplot(111)
                fig.subplots_adjust(left=0.13, right=0.97, top=0.95, bottom=0.14)
                lo, hi = min(np.nanmin(o), 0), np.nanmax(o)
                ax.plot([lo, hi], [lo, hi], color=tt.axis, lw=1, label="Perfect agreement")
                ax.scatter(o, pr, s=12, color=tt.categorical[0], alpha=0.5, lw=0, label="Peptide × timepoint")
                ax.set_xlabel(f"Measured ({sc})")
                ax.set_ylabel(f"Predicted ({sc})")
                _legend_top(ax, 2)

                def hover(ev):
                    d = (o - ev.xdata) ** 2 + (pr - ev.ydata) ** 2
                    if not np.isfinite(d).any():
                        return None
                    k = int(np.nanargmin(d))
                    return f"measured {o[k]:.3f}\npredicted {pr[k]:.3f}", None
                return hover
            self.par_chart.draw(build_p)
        # with a replicate ensemble, the re-scored cost landscape below replaces this card; it stays hidden
        # while the ensemble loads, so it is not drawn and then hidden mid-frame
        no_ens = self.view.ens_state == "none"
        self.cost_card.visible = no_ens
        self.par_box.col = {"xs": 12, "lg": 6} if no_ens else {"xs": 12}
        _safe_update(self.cost_card, self.par_box)
        self.ctx.state.shown()
        if not no_ens:
            pass
        elif q.get("scores"):
            costs = arr(q["scores"]["cost_no_harm"])

            def build_c(fig, tt):
                ax = fig.add_subplot(111)
                fig.subplots_adjust(left=0.12, right=0.97, top=0.95, bottom=0.14)
                cnt, edges, _ = ax.hist(costs[np.isfinite(costs)], bins=40, color=tt.categorical[0],
                                        edgecolor=tt.surface_raised)
                ax.set_xlabel("Cost (without harmonic term)")
                ax.set_ylabel("Replicates")

                def hover(ev):
                    k = int(np.clip(np.searchsorted(edges, ev.xdata) - 1, 0, len(cnt) - 1))
                    return f"cost {edges[k]:.4g}–{edges[k + 1]:.4g}\n{int(cnt[k])} replicates", None
                return hover
            self.cost_box.controls = [self.cost_chart.control]
            self.cost_chart.draw(build_c)
        else:
            self.cost_box.controls = [notice("This run has no _all_scores.csv, so the replicate cost distribution is "
                                             "unavailable.", "info")]
        self.lb.controls = [DataTable(self.ctx.app, [("replicate", "Replicate", None), ("cost", "Mean cost", 6)],
                                      q["leaderboard"], caption="The leaderboard from diff.list, best first.",
                                      export_name="leaderboard").control] if self.ctx.state.display.show_tables else []
        _safe_update(self.control)


# ════════════════════════════════════════════════════════════════════════════
# Coverage
# ════════════════════════════════════════════════════════════════════════════

class CoveragePanel(_Panel):
    def __init__(self, view):
        super().__init__(view)
        self.data = None
        self.tiles = ft.Container()
        self.gaps = ft.Column()
        self.map = Chart(self.ctx, height=420, residue_axis=True, name=f"{self.ds.label}_coverage_map")
        self.red = Chart(self.ctx, height=270, residue_axis=True, name=f"{self.ds.label}_redundancy")
        self.table = ft.Column()
        # the pinned residue's resolution block and the peptide routes that isolate it
        self.steps = Chart(self.ctx, height=200, name=f"{self.ds.label}_resolution_route")
        self.steps_title = ft.Text("", size=15, weight=ft.FontWeight.W_600, expand=True)
        self.steps_text = ft.Text("", size=14)
        self.route_btns = ft.Row(spacing=6, wrap=True)
        self.route_eq = ft.Text("", size=15, font_family="monospace", weight=ft.FontWeight.W_600)
        self.route_note = ft.Text("A route shows that the data can single this out. The value itself comes from "
                                  "the fit, which uses all peptides at all time points at once (and corrects "
                                  "back-exchange residue by residue, so peptides cannot simply be subtracted).",
                                  size=13, color=C.ON_SURFACE_VARIANT, visible=False)
        self.steps_note = ft.Column()
        self.steps.control.visible = False
        self.steps_body = ft.Column([self.steps_text, self.route_btns, self.steps.control, self.route_eq,
                                     self.route_note, self.steps_note], spacing=8,
                                    visible=False)       # shown once a residue is pinned
        self._finder, self._finder_key, self._finder_busy = None, None, False
        self._route_cache = {}
        self._route_sel = (None, 0)                      # (block, chosen route)
        self.steps_hint = ft.Text("Tap a residue in the coverage map (or pin one anywhere in DIVE) to see how its "
                                  "block is found.", size=14, color=C.ON_SURFACE_VARIANT, italic=True)
        self.control = ft.Column([
            self.tiles, self.gaps,
            panel("Coverage map", [self.map.control],
                  description="One row per peptide, positioned along the sequence. Tap a residue: peptides that "
                              "report it are drawn bold (their first, non-reporting amide faint), peptides that only "
                              "cover it (it is their excluded first amide) dashed, and its resolution block shaded.",
                  help="coverage.map"),
            panel("Resolution Block", [
                ft.Row([self.steps_title,
                        ft.IconButton(ft.Icons.CHEVRON_LEFT, icon_size=18, tooltip="Previous residue",
                                      on_click=lambda e: self._step(-1)),
                        ft.IconButton(ft.Icons.CHEVRON_RIGHT, icon_size=18, tooltip="Next residue",
                                      on_click=lambda e: self._step(1))], spacing=0),
                self.steps_hint, self.steps_body],
                  description="Each peptide measures one number: the total deuterium of the residues it reports. "
                              "Adding (+) and subtracting (−) whole peptides can leave a single residue, or a block "
                              "of residues that are always measured together. Each route below is one such "
                              "combination; one is enough, several are independent checks. Bold teal = residues a "
                              "peptide reports, faint = its first amide (covered, not reported), green = the result.",
                  help="coverage.block"),
            panel("Redundancy per residue", [self.red.control, self.table],
                  description="Faint bars count the peptides covering a residue; solid bars those that report it "
                              "(covering minus the peptides for which it is the excluded first amide). Colours as in "
                              "the coverage map.", help="coverage.redundancy"),
        ], spacing=14)
        self.ctx.state.on("theme", self.redraw)
        self.ctx.state.on("display", self.redraw)
        self.ctx.state.on("pinned", self._pinned)

    async def load(self, gen):
        self.map.busy(True)
        data = await api.coverage(self.ds.id)
        if gen != self._gen:
            return
        self.map.busy(False)
        self.data = data
        self.redraw()

    def show_error(self, msg):
        self.gaps.controls = [notice(msg, "error")]
        _safe_update(self.gaps)

    def redraw(self):
        c = self.data
        if not c:
            return
        sm = c["summary"]
        self.tiles.content = tiles(
            tile("Coverage", f"{sm['coverage_percent']:.1f}", "residues under at least one peptide", "%",
                 help="coverage.tile_cov"),
            tile("Reporting coverage", f"{sm['reporting_coverage_percent']:.1f}",
                 f"first {c.get('n_term_exclude', 1)} amide(s) excluded", "%", help="coverage.tile_rep"),
            tile("Mean redundancy", f"{sm['mean_redundancy']:.1f}", f"max {sm['max_redundancy']}",
                 help="coverage.tile_red"),
            tile("Peptide length", f"{sm['mean_length']:.1f}", f"range {sm['min_length']}–{sm['max_length']}",
                 help="coverage.tile_len"))
        self.gaps.controls = [notice("No peptide covers " + ", ".join(f"{a}" if a == b else f"{a}–{b}"
                                                                      for a, b in sm["gaps"])
                                     + ". Protection at those residues is not determined by these data.", "warning")] \
            if sm["gaps"] else []
        self._draw_map()
        x = np.array(c["residues"])

        def build_red(fig, t):
            ax = fig.add_subplot(111)
            fig.subplots_adjust(left=0.06, right=0.99, top=0.86, bottom=0.17)
            # same code as the coverage map: solid teal = reports, faint teal = covers (incl. the first amide)
            ax.bar(x, c["redundancy"], width=0.9, color=t.categorical[0], alpha=0.3, lw=0, label="Peptides covering")
            ax.bar(x, c["reporting_redundancy"], width=0.9, color=t.categorical[0], lw=0, label="Peptides reporting")
            ax.set_xlabel("Residue")
            ax.set_ylabel("Peptides")
            _legend_top(ax)

            def hover(ev):
                i = nearest(list(x), ev.xdata)
                aa = (c.get("sequence") or [""] * len(x))[i]
                return (f"{aa}{x[i]}\n{c['redundancy'][i]} peptides covering\n"
                        f"{c['reporting_redundancy'][i]} reporting"), int(x[i])
            return hover
        self.red.draw(build_red)
        if self.ctx.state.display.show_tables:
            seq = c.get("sequence") or [""] * len(x)
            self.table.controls = [DataTable(self.ctx.app, [("residue", "Residue", None), ("aa", "AA", None),
                                                            ("covering", "Covering", None),
                                                            ("reporting", "Reporting", None)],
                                             [{"residue": int(r), "aa": seq[i], "covering": c["redundancy"][i],
                                               "reporting": c["reporting_redundancy"][i]} for i, r in enumerate(x)],
                                             max_rows=2000, export_name="redundancy").control]
        else:
            self.table.controls = []
        self._draw_steps()
        _safe_update(self.control)

    # ── residue selection: highlight its peptides and build its block ──
    def _free(self) -> list:
        """Fitted residues: from the ensemble's classes when loaded, else exchangeable (not Pro, not the
        N-terminus) and covered."""
        c = self.data
        if self.view.ensemble_available and self.view.data:
            return [row["class"] in FITTED for row in self.view.data["table"]]
        seq = c.get("sequence") or [""] * len(c["residues"])
        return [r > 1 and seq[i] != "P" and c["redundancy"][i] > 0 for i, r in enumerate(c["residues"])]

    def _block_of(self, r):
        c = self.data
        if not c or r is None or not 1 <= r <= len(c["residues"]):
            return None
        return block_steps(c["peptides"], r, c.get("n_term_exclude", 1), self._free())

    def _pinned(self):
        if self.data:
            self._draw_map()
            self._draw_steps()
            _safe_update(self.control)

    def _step(self, d: int):
        c, st = self.data, self.ctx.state
        if not c:
            return
        r = st.pinned if st.pinned is not None else (1 if d > 0 else len(c["residues"]) + 1)
        st.set_pinned(int(min(max(1, r + d), len(c["residues"]))))

    def _draw_map(self):
        c = self.data
        nte = c.get("n_term_exclude", 1)
        seq = c.get("sequence") or [""] * len(c["residues"])
        peps = sorted(c["peptides"], key=lambda p: (p["start"], p["end"]))
        self.map.set_height(min(520, 120 + len(peps) * 3.4))
        res = self._block_of(self.ctx.state.pinned)
        rep_ids = {p["index"] for p in res["reporters"]} if res else set()
        cov_ids = {p["index"] for p in res["covers_only"]} if res else set()

        def build_map(fig, t):
            from matplotlib.lines import Line2D
            ax = fig.add_subplot(111)
            fig.subplots_adjust(left=0.04, right=0.99, top=0.97 if not res else 0.9, bottom=0.12)

            def segs(sel, part="all"):
                out = []
                for i, p in enumerate(peps):
                    if sel(p):
                        s, e = reporting(p, nte) if part == "report" else (p["start"], p["end"])
                        if s <= e:
                            out.append([(s - 0.45, i), (e + 0.45, i)])
                return out
            if not res:
                ax.add_collection(LineCollection(segs(lambda p: True), colors=t.categorical[0], linewidths=3,
                                                 alpha=0.85))
            else:
                r = res["residue"]
                if res["block"]:
                    lo, hi = res["block"]
                    ax.axvspan(lo - 0.5, hi + 0.5, color=t.classes["determined"], alpha=0.16, lw=0, zorder=0)
                ax.add_collection(LineCollection(segs(lambda p: p["index"] not in rep_ids | cov_ids),
                                                 colors=t.inactive, linewidths=2.5, alpha=0.55))
                ax.add_collection(LineCollection(segs(lambda p: p["index"] in rep_ids), colors=t.categorical[0],
                                                 linewidths=3, alpha=0.3))
                ax.add_collection(LineCollection(segs(lambda p: p["index"] in rep_ids, "report"),
                                                 colors=t.categorical[0], linewidths=4.2))
                ax.add_collection(LineCollection(segs(lambda p: p["index"] in cov_ids), colors=t.warm,
                                                 linewidths=2.6, linestyles=(0, (2.5, 1.5))))
                name = f"{seq[r - 1]}{r}"
                handles = [Line2D([], [], color=t.categorical[0], lw=4.2, label=f"reports {name} ({len(rep_ids)})"),
                           Line2D([], [], color=t.categorical[0], lw=3, alpha=0.3,
                                  label="first amide (covered, not reported)"),
                           Line2D([], [], color=t.warm, lw=2.6, ls=(0, (2.5, 1.5)),
                                  label=f"covers {name}, does not report it ({len(cov_ids)})"),
                           Line2D([], [], color=t.inactive, lw=2.5, alpha=0.55, label="other peptides")]
                if res["block"]:
                    lo, hi = res["block"]
                    handles.append(ax.fill_between([], [], color=t.classes["determined"], alpha=0.16,
                                                   label=f"block {lo}–{hi}" if hi > lo else f"block {lo}"))
                ax.legend(handles=handles, loc="lower left", bbox_to_anchor=(0, 1.0), ncol=3, fontsize=10,
                          borderaxespad=0.2)
            ax.set_xlim(0.5, len(c["residues"]) + 0.5)
            ax.set_ylim(-1, len(peps))              # first peptide at the bottom left
            ax.set_yticks([])
            ax.set_ylabel("Peptide")
            ax.set_xlabel("Residue")
            ax.grid(axis="y", visible=False)

            def hover(ev):
                i = int(round(ev.ydata))
                r = int(round(ev.xdata))
                if 0 <= i < len(peps) and peps[i]["start"] - 0.5 <= ev.xdata <= peps[i]["end"] + 0.5:
                    p = peps[i]
                    s, e = reporting(p, nte)
                    role = ("\nreports the selected residue" if p["index"] in rep_ids else
                            "\ncovers the selected residue, does not report it" if p["index"] in cov_ids else "")
                    return (f"Peptide {p['index']}: {p['start']}–{p['end']} (reports {s}–{e})\n"
                            f"{p.get('sequence') or ''}{role}"), r
                return f"Residue {r}", r
            return hover
        self.map.draw(build_map)

    def _ensure_finder(self):
        """Index the peptide combinations once per dataset (and again when the fitted residues change)."""
        key = tuple(self._free())
        if key == self._finder_key or self._finder_busy:
            return
        self._finder_busy = True
        self.ctx.app.page.run_task(self._build_finder, key)

    async def _build_finder(self, key):
        import asyncio
        c = self.data
        try:
            finder = await asyncio.to_thread(RouteFinder, c["peptides"], c.get("n_term_exclude", 1), list(key))
        finally:
            self._finder_busy = False
        self._finder, self._finder_key, self._route_cache = finder, key, {}
        if key != tuple(self._free()):
            self._ensure_finder()
            return
        self._draw_steps()
        _safe_update(self.control)

    def _routes(self, lo, hi):
        k = (lo, hi)
        if k not in self._route_cache:
            self._route_cache[k] = self._finder.routes(lo, hi)
        return self._route_cache[k]

    def _pick_route(self, block, k):
        self._route_sel = (block, k)
        self._draw_steps()
        _safe_update(self.control)

    def _draw_steps(self):
        c = self.data
        seq = c.get("sequence") or [""] * len(c["residues"])
        nte = c.get("n_term_exclude", 1)
        res = self._block_of(self.ctx.state.pinned)
        self.steps_hint.visible = res is None
        self.steps_body.visible = res is not None
        if res is None:
            self.steps_title.value = ""
            return
        r = res["residue"]
        self.steps_title.value = f"Resolution block of {seq[r - 1]}{r}"
        self.route_btns.controls, self.route_eq.value = [], ""
        self.steps.control.visible = self.route_note.visible = False
        note = []
        if res["block"] and self.view.ensemble_available and self.view.data:
            from ui.dive.ensemble import block_ranges
            row = self.view.data["table"][r - 1]
            exp = block_ranges(self.view.data["table"]).get(row.get("block"))
            if exp and tuple(exp[:2]) != tuple(res["block"]):
                note.append(notice(f"DIVE's own block for this residue is {exp[0]}–{exp[1]}; this card gives "
                                   f"{res['block'][0]}–{res['block'][1]}.", "warning"))
        self.steps_note.controls = note
        if not res["block"]:
            self.steps_text.value = headline(res, seq, 0)
            return
        lo, hi = res["block"]
        if self._finder is None or self._finder_key != tuple(self._free()):
            self.steps_text.value = headline(res, seq, None) + " Finding the peptide combinations that isolate it…"
            self._ensure_finder()
            return
        routes = self._routes(lo, hi)
        self.steps_text.value = headline(res, seq, len(routes))
        if not routes:
            return
        sel_block, k = self._route_sel
        k = k if sel_block == (lo, hi) and k < len(routes) else 0
        self._route_sel = ((lo, hi), k)
        self.route_btns.controls = [
            (ft.FilledTonalButton if i == k else ft.OutlinedButton)(
                f"Route {i + 1}", tooltip=route_text(rt, lo, hi, seq),
                on_click=lambda e, i=i: self._pick_route((lo, hi), i))
            for i, rt in enumerate(routes)] if len(routes) > 1 else []
        terms = routes[k]
        self.route_eq.value = route_text(terms, lo, hi, seq)
        self.route_note.visible = True
        self.steps.control.visible = True                  # set before drawing: never draw into a hidden canvas
        self.steps.set_height(60 + 46 * (len(terms) + 1))

        def build(fig, t):
            ax = fig.add_subplot(111)
            h = fig.get_figheight() * 100
            fig.subplots_adjust(left=0.02, right=0.98, top=1 - min(0.25, 12 / h), bottom=min(0.4, 48 / h))
            draw_route(ax, terms, (lo, hi), nte, seq, t)
            return None
        self.steps.draw(build)


# ════════════════════════════════════════════════════════════════════════════
# Back-exchange
# ════════════════════════════════════════════════════════════════════════════

class BackExchangePanel(_Panel):
    def __init__(self, view):
        super().__init__(view)
        self.data = None
        self.desc = ft.Text("", size=14, color=C.ON_SURFACE_VARIANT)
        self.notes = ft.Column()
        self.chart = Chart(self.ctx, height=310, name=f"{self.ds.label}_back_exchange")
        self.table = ft.Column()
        self.control = panel("Fitted back-exchange", [self.desc, self.notes, self.chart.control, self.table],
                             help="quality.bx")
        self.ctx.state.on("theme", self.redraw)

    async def load(self, gen):
        data = await api.back_exchange(self.ds.id)
        if gen != self._gen:
            return
        self.data = data
        self.redraw()

    def show_error(self, msg):
        self.control.content.controls = [ft.Text("Back-exchange", size=17, weight=ft.FontWeight.W_600),
                                         notice(msg, "info")]
        _safe_update(self.control)

    def redraw(self):
        d = self.data
        if not d:
            return
        self.desc.value = (f"Deuterium lost between quench and detection, per peptide, from the fitted effective "
                           f"post-labelling time τ. Mode: {d.get('mode') or '—'}"
                           + (f", quench pH {d['quench_pH']}" if d.get("quench_pH") is not None else "")
                           + (f", {d['quench_temp']} K" if d.get("quench_temp") is not None else "") + ".")
        lo, hi = (d.get("tau_bounds") or [None, None])
        tau = d.get("tau_hr") or []
        at_bound = {i for i, v in enumerate(tau) if v is not None and (
            (lo is not None and abs(v - lo) < 1e-6) or (hi is not None and abs(v - hi) < 1e-6))}
        self.notes.controls = [notice(f"{len(at_bound)} peptide(s) have τ resting on the permitted bound ({lo} – {hi} hr). "
                                      "A parameter at its bound has not been determined by the data; treat those "
                                      "peptides' back-exchange as unconstrained.", "warning")] if at_bound else []
        peps = d["peptides"]
        yv = d.get("bx_percent") or tau

        def build(fig, t):
            ax = fig.add_subplot(111)
            fig.subplots_adjust(left=0.07, right=0.99, top=0.95, bottom=0.3)
            xs = np.arange(len(peps))
            ax.bar(xs, arr(yv), color=[t.warm if i in at_bound else t.categorical[0] for i in xs], width=0.75)
            ax.set_xticks(xs)
            ax.set_xticklabels([f"{p['start']}–{p['end']}" for p in peps], rotation=90, fontsize=9.5)
            ax.set_xlim(-0.6, len(peps) - 0.4)
            ax.set_xlabel("Peptide (residue range)")
            ax.set_ylabel("Back-exchange (%)" if d.get("bx_percent") else "τ (hr)")
            ax.grid(axis="x", visible=False)

            def hover(ev):
                i = int(round(ev.xdata))
                if not 0 <= i < len(peps):
                    return None
                p = peps[i]

                def g(key, f):
                    v = (d.get(key) or [None] * len(peps))[i]
                    return "—" if v is None else format(v, f)
                return (f"{p['start']}–{p['end']} {p.get('sequence') or ''}\nback-exchange {g('bx_percent', '.1f')}%\n"
                        f"τ = {g('tau_hr', '.3f')} hr\nD_max = {g('d_max_da', '.2f')} Da\n{g('n_amides', '')} amides"), None
            return hover
        self.chart.draw(build)

        def col(key, i):
            v = d.get(key)
            return v[i] if v else None
        self.table.controls = [DataTable(self.ctx.app, [("peptide", "Peptide", None), ("range", "Range", None),
                                                        ("sequence", "Sequence", None), ("tau", "τ (hr)", 4),
                                                        ("amides", "Amides", None), ("dmax", "D_max (Da)", 3),
                                                        ("bx", "Back-exchange (%)", 1)],
                                         [{"peptide": p["index"], "range": f"{p['start']}–{p['end']}",
                                           "sequence": p.get("sequence") or "", "tau": col("tau_hr", i),
                                           "amides": col("n_amides", i), "dmax": col("d_max_da", i),
                                           "bx": col("bx_percent", i)} for i, p in enumerate(peps)],
                                         export_name="back_exchange").control]
        _safe_update(self.control)


# ════════════════════════════════════════════════════════════════════════════
# Envelopes
# ════════════════════════════════════════════════════════════════════════════

class EnvelopePanel(_Panel):
    def __init__(self, view):
        super().__init__(view)
        self.data = None
        self.pep = Select("Peptide", [], expand=True, on_change=lambda v: self._pep(v))
        self.charge = NumberField("Charge", 2, integer=True, min_value=1, max_value=10, width=100,
                                  on_change=lambda v: self.reload())
        self.mode = Choice([("stacked", "Stacked by exposure"), ("overlay", "Overlaid")], "stacked",
                           label_text="Display", on_change=lambda v: self.redraw())
        self.errors = ft.Column()
        self.chart = Chart(self.ctx, height=420, name=f"{self.ds.label}_envelope")
        self.caption = ft.Text("", size=13, color=C.ON_SURFACE_VARIANT)
        self.table = ft.Column()
        self.control = panel("Predicted isotopic envelope", [
            ft.Row([self.pep.control, self.charge.control, self.mode.control], spacing=14,
                   vertical_alignment=ft.CrossAxisAlignment.END),
            self.errors, self.chart.control, self.caption, self.table,
        ], description="Computed from the fitted ln(P) of the residues in this peptide, convolved with its "
                       "natural-abundance distribution. A distribution that broadens and shifts is uncorrelated (EX2) "
                       "exchange; one that splits into two populations is correlated (EX1) — a distinction the "
                       "centroid alone cannot make.", help="envelope.panel")
        self.ctx.state.on("display", self.reload)
        self.ctx.state.on("theme", self.redraw)

    def _pep(self, v):
        self.view.peptide_row = int(v)
        self.reload()

    def peptides_ready(self):
        self.pep.set_options([(str(p["row"]), f"{p['start']}–{p['end']}  {p.get('sequence') or ''}")
                              for p in self.view.peptides], str(self.view.peptide_row))

    def show_error(self, msg):
        self.errors.controls = [notice(msg, "error")]
        _safe_update(self.errors)

    async def load(self, gen):
        if not self.view.peptides:
            return
        self.peptides_ready()
        try:
            charge = int(self.charge.value)
        except ValueError:
            return
        self.chart.busy(True)
        data = await api.envelope(path=self.ds.id, peptide_row=self.view.peptide_row, charge=charge,
                                  time_unit=self.ctx.state.display.time_unit)
        if gen != self._gen:
            return
        self.chart.busy(False)
        self.errors.controls = []
        self.data = data
        self.redraw()

    def redraw(self):
        e = self.data
        if not e:
            return
        frames = e["frames"]
        mz = np.array(e["mz"])
        stacked = self.mode.value == "stacked"

        def build(fig, t):
            ax = fig.add_subplot(111)
            fig.subplots_adjust(left=0.08, right=0.98, top=0.95, bottom=0.12)
            ramp = t.sequential
            for i, f in enumerate(frames):
                pos = len(ramp) - 1 if len(frames) <= 1 else round(i / (len(frames) - 1) * (len(ramp) - 1))
                col = ramp[min(max(pos, 0), len(ramp) - 1)]
                y = np.array([0 if v is None else v for v in f["relative"]])
                if stacked:
                    ax.plot(mz, y * 0.85 + i * 100, color=col, lw=1.6)
                else:
                    ax.plot(mz, y, color=col, lw=1.6, label=f"{f['time']:.3g} {e['time_unit']}")
            ax.set_xlabel("m/z")
            if stacked:
                ax.set_yticks([i * 100 for i in range(len(frames))])
                ax.set_yticklabels([f"{f['time']:.3g}" for f in frames])
                ax.set_ylabel(f"Exposure ({e['time_unit']})")
                ax.grid(axis="y", visible=False)
            else:
                ax.set_ylabel("Relative intensity (%)")
                ax.legend(fontsize=10, ncol=2)

            def hover(ev):
                k = nearest(list(mz), ev.xdata)
                fi = int(np.clip(round(ev.ydata / 100), 0, len(frames) - 1)) if stacked else None
                if fi is None:
                    vals = [f["relative"][k] or 0 for f in frames]
                    fi = int(np.argmin([abs(v - ev.ydata) for v in vals]))
                f = frames[fi]
                return (f"{f['time']:.3g} {e['time_unit']}\nm/z {mz[k]:.3f}\n{(f['relative'][k] or 0):.1f}%\n"
                        f"centroid {f.get('centroid_mz') or 0:.4f}"), None
            return hover
        self.chart.draw(build)
        p = e["peptide"]
        self.caption.value = (f"Peptide {p['start']}–{p['end']} {p.get('sequence') or ''} · {p['n_exchangeable']} "
                              f"exchangeable amides at charge {e['charge']} · the first {p['n_term_exclude']} amide(s) "
                              "are excluded, as in the fit.")
        self.table.controls = [DataTable(self.ctx.app, [("time", f"Exposure ({e['time_unit']})", None),
                                                        ("centroid", "Centroid m/z", 4),
                                                        ("deuterons", "Mean deuterons", 3)],
                                         [{"time": f"{f['time']:.4g}", "centroid": f.get("centroid_mz"),
                                           "deuterons": f.get("mean_deuterons")} for f in frames],
                                         export_name="envelope").control] if self.ctx.state.display.show_tables else []
        _safe_update(self.caption, self.table)


