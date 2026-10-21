"""
DIVE differential view.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    States compared against a reference, as in the web app's
    DifferentialView: peptide uptake (Woods plot with the hybrid or
    threshold significance test, difference map, CSV export), residue
    protection (Δ with ensemble-bootstrap intervals) and the all-states
    protection matrix. When states cannot be compared as they stand the
    backend's reconciliation choices are offered in a dialog.
"""

from __future__ import annotations

import flet as ft
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.collections import LineCollection

from ui.dive import api
from ui.dive.chart import Chart, arr, nearest, rgba
from ui.dive.common import DisplayControls, empty, loading_line, page_head
from ui.dive.widgets import DataTable, legend_key, notice, panel, save_bytes
from ui.theme import C
from ui.widgets import Choice, NumberField, Select, Toggle, _safe_update

LEVELS = [("uptake", "Peptide uptake"), ("protection", "Residue protection"), ("matrix", "All states")]


def _div(t):
    lo, mid, hi = t.diverging
    return LinearSegmentedColormap.from_list("dive_div", [lo, mid, hi])


def _seq(t):
    return LinearSegmentedColormap.from_list("dive_seq", t.sequential)


class DifferentialView:
    def __init__(self, ctx):
        self.ctx = ctx
        st = ctx.state
        self.level = "uptake"
        self.cmp_index = 0
        self.forced_scale = None
        self.override = False
        self.uptake = None
        self.protection = None
        self.matrix = None
        self._gen = 0
        # uptake options
        self.match = Select("Match peptides by", [("range", "Residue range"), ("sequence", "Sequence")], "range",
                            width=170, on_change=lambda v: self.reload())
        self.time_mode = Select("Exposure matching", [("strict", "Strict — shared only"),
                                                      ("nearest", "Nearest within tolerance"),
                                                      ("interpolate", "Interpolate onto reference")], "strict",
                                width=230, on_change=lambda v: self._time_mode())
        self.tol = NumberField("Tolerance", 5, min_value=0, max_value=100, suffix="%", width=110,
                               on_change=lambda v: self.reload())
        self.scale = Select("Uptake scale", [("native", "As fitted"), ("Da", "Convert to daltons"),
                                             ("fraction", "Convert to fraction")], "native", width=190,
                            on_change=lambda v: self._scale(v))
        self.sig = Choice([("auto", "Automatic"), ("hybrid", "Hybrid (replicates)"), ("threshold", "Fixed threshold")],
                          "auto", label_text="Test", on_change=lambda v: self._sig())
        self.conf = NumberField("Pooled limit", 98, min_value=50, max_value=99.9, suffix="%", width=130,
                                on_change=lambda v: self.reload())
        self.alpha = NumberField("Test α", 0.05, min_value=0.001, max_value=0.5, width=110, on_change=lambda v: self.reload())
        self.thr = NumberField("Threshold", 0.5, min_value=0, width=120, on_change=lambda v: self.reload())
        # protection options
        self.method = Select("Interval", [("bootstrap", "Ensemble bootstrap"), ("gaussian", "Normal approximation")],
                             "bootstrap", width=200, on_change=lambda v: self._method())
        self.nboot = NumberField("Resamples", 2000, integer=True, min_value=100, max_value=20000, width=120,
                                 on_change=lambda v: self.reload())
        self.ci = NumberField("Confidence", 95, min_value=50, max_value=99.9, suffix="%", width=120,
                              on_change=lambda v: self.reload())
        self.floor = NumberField("Effect floor", 0, min_value=0, width=120, on_change=lambda v: self.reload())
        self.uiqr = NumberField("Unresolved IQR", 5, min_value=0, width=130, on_change=lambda v: self.reload())
        # matrix options
        self.mview = Choice([("absolute", "Absolute"), ("difference", "Difference from first")], "absolute",
                            label_text="View", on_change=lambda v: self._draw_matrix())
        self.mstat = Choice([("mean", "Mean"), ("median", "Median"), ("best", "Best")], "mean", label_text="Statistic",
                            on_change=lambda v: self.reload())
        self.tabs = Choice(LEVELS, "uptake", on_change=self._level)
        self.display = DisplayControls(ctx)
        self.head = ft.Container()
        self.sig_panel_box = ft.Column()
        self.notes = ft.Column()
        self.cmp_select = Select("Comparison", [], width=320, on_change=lambda v: self._cmp(v))
        self.cmp_row = ft.Row([self.cmp_select.control], visible=False)
        self.body = ft.Column(spacing=14)
        # charts
        self.woods_stat = Select("Statistic", [("sum", "Summed over all exposures")], "sum", width=260,
                                 on_change=lambda v: self._draw_uptake())
        self.invert = Toggle("invert (protection up)", False, on_change=lambda v: self._draw_uptake())
        self.show_fit = Toggle("show fitted difference", True, on_change=lambda v: self._draw_uptake())
        self.woods = Chart(ctx, height=410, name="woods")
        self.heat = Chart(ctx, height=400, name="difference_map")
        self.delta = Chart(ctx, height=390, residue_axis=True, name="delta_protection")
        self.mchart = Chart(ctx, height=260, residue_axis=True, name="protection_matrix")
        self.control = ft.Column([self.head, self.display.control, self.sig_panel_box, self.notes, self.cmp_row,
                                  self.body], spacing=14, scroll=ft.ScrollMode.AUTO, expand=True)
        st.on("comparison", self.on_show)
        st.on("datasets", self._maybe)
        st.on("display", self._display_changed)
        st.on("theme", self._redraw)
        self._time_mode(reload=False)
        self._sig(reload=False)
        self._method(reload=False)

    # ── option reactions ────────────────────────────────────────────────────
    def _time_mode(self, reload=True):
        self.tol.tf.visible = self.time_mode.value != "interpolate"
        _safe_update(self.tol.tf)
        if reload:
            self.reload()

    def _scale(self, v):
        self.forced_scale = None if v == "native" else v
        self.reload()

    def _sig(self, reload=True):
        v = self.sig.value
        self.conf.tf.visible = self.alpha.tf.visible = v != "threshold"
        self.thr.tf.visible = v != "hybrid"
        _safe_update(self.conf.tf, self.alpha.tf, self.thr.tf)
        if reload:
            self.reload()

    def _method(self, reload=True):
        self.nboot.tf.visible = self.method.value == "bootstrap"
        _safe_update(self.nboot.tf)
        if reload:
            self.reload()

    def _level(self, v):
        self.level = v
        self.on_show()

    def _cmp(self, v):
        self.cmp_index = int(v)
        self._redraw()

    def _display_changed(self):
        if self.ctx.state.view == "differential":
            self.reload()

    def _maybe(self):
        if self.ctx.state.view == "differential":
            self.on_show()

    # ── layout ──────────────────────────────────────────────────────────────
    def on_show(self):
        st = self.ctx.state
        if st.view != "differential":
            return
        dss = st.comparison()
        if len(dss) < 2:
            self.head.content = None
            self.display.control.visible = False
            self.sig_panel_box.controls, self.notes.controls = [], []
            self.cmp_row.visible = False
            self.body.controls = [empty("Select two or more states",
                                        "Tick 'compare' beside at least two datasets in the drawer and mark one as the "
                                        "reference. Everything is then reported as a difference from that state.",
                                        ft.OutlinedButton("Go to workspace", on_click=lambda e: st.set_view("workspace")))]
            _safe_update(self.control)
            return
        title = ", ".join(d.label for d in dss[1:]) + "  vs  " + dss[0].label
        self.head.content = page_head("Differential", title,
                                      f"{dss[0].label} is the reference; every difference is “other minus reference”.",
                                      [], tabs=self.tabs.control)
        self.display.control.visible = True
        lvl = self.level
        if lvl == "uptake":
            self.display.configure(False, False, True, [self.match.control, self.time_mode.control, self.tol.control,
                                                        self.scale.control])
        elif lvl == "protection":
            self.display.configure(True, False, False, [self.method.control, self.nboot.control, self.ci.control,
                                                        self.floor.control, self.uiqr.control])
        else:
            self.display.configure(True, False, False)
        self._sig_panel()
        self.reload()

    def _sig_panel(self):
        if self.level != "uptake":
            self.sig_panel_box.controls = []
            _safe_update(self.sig_panel_box)
            return
        thr = self.sig.value == "threshold"
        body = [ft.Row([self.sig.control, self.conf.control, self.alpha.control, self.thr.control], spacing=14,
                       vertical_alignment=ft.CrossAxisAlignment.END)]
        if self.override:
            body.append(ft.Row([notice("Scale, normalisation and back-exchange differences between these states are "
                                       "being ignored. The differences shown may not be physically meaningful — say "
                                       "so explicitly if you report them.", "warning"),
                                ft.TextButton("Re-enable the check", on_click=self._reenable)]))
        self.sig_info = ft.Text("", size=13, color=C.ON_SURFACE_VARIANT)
        body.append(self.sig_info)
        self.sig_panel_box.controls = [panel("Significance rule", body, description=(
            "No replicate statistics are being used; a difference counts when it exceeds the threshold you set. State "
            "that threshold in any figure caption." if thr else
            "The hybrid test accepts a difference only when it exceeds a globally pooled confidence limit and passes "
            "its own two-sample test — the convention that keeps false positives in check across hundreds of "
            "simultaneous peptide comparisons."))]
        _safe_update(self.sig_panel_box)

    def _reenable(self, e=None):
        self.override = False
        self._sig_panel()
        self.reload()

    # ── requests ────────────────────────────────────────────────────────────
    def _specs(self):
        return [dict(d.spec) for d in self.ctx.state.comparison()]

    def _uptake_body(self):
        d = self.ctx.state.display
        return {"states": self._specs(), "reference": 0, "match_mode": self.match.value,
                "time_mode": self.time_mode.value, "time_tolerance": float(self.tol.value or 5) / 100,
                "scale": self.forced_scale,
                "allow_mismatch": {"scale": True, "norm_method": True, "bx_correct": True} if self.override else None,
                "significance": self.sig.value, "confidence": float(self.conf.value or 98) / 100,
                "alpha": float(self.alpha.value or 0.05), "threshold": float(self.thr.value) if self.thr.valid else None,
                "time_unit": d.time_unit, "include_fitted": True}

    def _protection_body(self):
        d = self.ctx.state.display
        return {"states": [s_ for s_ in self._specs() if s_["kind"] == "run"], "reference": 0,
                "unit": d.protection_unit, "method": self.method.value, "n_boot": int(self.nboot.value or 2000),
                "ci_level": float(self.ci.value or 95) / 100, "effect_floor": float(self.floor.value or 0),
                "unresolved_iqr": float(self.uiqr.value or 5)}

    def reload(self):
        if self.ctx.state.view != "differential" or len(self.ctx.state.comparison()) < 2:
            return
        self._gen += 1
        self.ctx.app.page.run_task(self._load, self._gen, self.level)

    async def _load(self, gen, level):
        self.notes.controls = [loading_line()]
        _safe_update(self.notes)
        try:
            if level == "uptake":
                body = self._uptake_body()
                res = await api.differential_uptake(body)
                if gen != self._gen:
                    return
                self.uptake = res
            elif level == "protection":
                body = self._protection_body()
                if len(body["states"]) < 2:
                    self.notes.controls = []
                    self.body.controls = [empty("Residue-level comparison needs two fits",
                                                "At least one selected state is a raw DynamX export, which carries no "
                                                "ln(P) profile. Compare those at the peptide level instead.")]
                    _safe_update(self.notes, self.body)
                    return
                res = await api.differential_protection(body)
                if gen != self._gen:
                    return
                self.protection = res
            else:
                runs = [d for d in self.ctx.state.comparison() if d.kind == "run"]
                if len(runs) < 2:
                    self.notes.controls = []
                    self.body.controls = [notice("Select at least two ExPfact runs to compare protection across states.",
                                                 "info")]
                    _safe_update(self.notes, self.body)
                    return
                res = await api.matrix([d.spec for d in runs], self.ctx.state.display.protection_unit, self.mstat.value)
                if gen != self._gen:
                    return
                self.matrix = res
        except api.DiveError as exc:
            if gen != self._gen:
                return
            self.notes.controls = [notice(str(exc), "error")]
            _safe_update(self.notes)
            if exc.conflict:
                await self._conflict(exc.conflict, level)
            return
        self.notes.controls = [notice(n, "info") for n in res.get("notes", [])]
        _safe_update(self.notes)
        self._render(level)

    async def _conflict(self, detail, level):
        app = self.ctx.app
        rows = []
        for c in detail.get("conflicts", []):
            rows.append(ft.Text(c.get("message", ""), size=15, weight=ft.FontWeight.W_600))
            rows += [ft.Row([ft.Text(str(k), size=14, color=C.ON_SURFACE_VARIANT, width=200),
                             ft.Text(str(v), size=14, font_family="monospace")]) for k, v in c.get("values", {}).items()]
        content = ft.Column([ft.Text("Differencing quantities that are not on the same scale produces a number with no "
                                     "physical meaning. Choose how to reconcile them.", size=14,
                                     color=C.ON_SURFACE_VARIANT), *rows], spacing=8, tight=True)
        opts = [("Cancel", None, False)] + [(o["label"], o["id"], False) for o in detail.get("options", [])]
        choice = await app._dialog("These states cannot be compared as they stand", ft.Column(
            [content] + [ft.Text(f"• {o['label']}: {o['detail']}", size=13, color=C.ON_SURFACE_VARIANT)
                         for o in detail.get("options", [])], spacing=10, tight=True), opts,
            icon=ft.Icons.COMPARE_ARROWS, width=620)
        if choice == "convert_to_fraction":
            self.forced_scale = "fraction"
            self.scale.value = "fraction"
        elif choice == "convert_to_da":
            self.forced_scale = "Da"
            self.scale.value = "Da"
        elif choice == "override":
            self.override = True
            self._sig_panel()
        elif choice is None:
            self.level = "matrix"
            self.tabs.value = "matrix"
            self.on_show()
            return
        self.reload()

    # ── rendering ───────────────────────────────────────────────────────────
    def _comparisons(self):
        res = self.uptake if self.level == "uptake" else self.protection if self.level == "protection" else None
        return (res or {}).get("comparisons", [])

    def _render(self, level):
        cmps = self._comparisons()
        self.cmp_index = min(self.cmp_index, max(len(cmps) - 1, 0))
        self.cmp_select.set_options([(str(i), c["label"]) for i, c in enumerate(cmps)], str(self.cmp_index))
        self.cmp_row.visible = len(cmps) > 1
        _safe_update(self.cmp_row)
        if level == "uptake":
            u = self.uptake
            self.woods_stat.set_options([("sum", "Summed over all exposures")]
                                        + [(str(i), f"{t:.3g} {u['time_unit']}") for i, t in enumerate(u["times"])],
                                        self.woods_stat.value)
            if hasattr(self, "sig_info") and u["comparisons"]:
                self.sig_info.value = (f"{u['comparisons'][0]['summed']['method']} · matched {len(u['peptides'])} "
                                       f"peptides across {len(u['times'])} exposures ({u['time_mode']} matching) · "
                                       f"values in {'daltons' if u['scale'] == 'Da' else 'fractional uptake'}.")
                _safe_update(self.sig_info)
        self._redraw()

    def _redraw(self):
        if self.ctx.state.view != "differential":
            return
        if self.level == "uptake" and self.uptake:
            self._draw_uptake()
        elif self.level == "protection" and self.protection:
            self._draw_protection()
        elif self.level == "matrix" and self.matrix:
            self._draw_matrix()

    # ── Woods plot + difference map ──
    def _draw_uptake(self):
        u = self.uptake
        if not u or not u["comparisons"]:
            return
        cmp_ = u["comparisons"][self.cmp_index]
        ti = self.woods_stat.value
        if ti == "sum":
            deltas, crit, sig = cmp_["summed"]["delta"], cmp_["summed"]["critical"], cmp_["summed"]["significant"]
            fitted = (cmp_.get("fitted") or {}).get("summed")
            pvals = cmp_["summed"].get("p_value")
        else:
            k = int(ti)
            pt = cmp_["per_timepoint"]
            deltas = [row[k] for row in pt["delta"]]
            crit = pt["critical"] if not isinstance(pt["critical"], list) else [row[k] for row in pt["critical"]]
            sig = [row[k] for row in pt["significant"]]
            fitted = [row[k] for row in cmp_["fitted"]["per_timepoint"]] if cmp_.get("fitted") else None
            pvals = [row[k] if row else None for row in pt["p_value"]] if pt.get("p_value") else None
        peps = u["peptides"]
        lims = [crit] * len(peps) if not isinstance(crit, list) else crit
        finite_l = sorted(v for v in lims if v is not None)
        median_l = finite_l[len(finite_l) // 2] if finite_l else None
        n_sig = sum(1 for v in sig if v)
        state_label = cmp_["state"]["label"]

        def build(fig, t):
            ax = fig.add_subplot(111)
            fig.subplots_adjust(left=0.07, right=0.99, top=0.88, bottom=0.12)
            xs0, xs1 = [p["start"] for p in peps], [p["end"] for p in peps]
            if median_l is not None:
                ax.axhspan(-median_l, median_l, color=t.muted, alpha=0.13, lw=0)
            groups = {"none": [], "down": [], "up": []}
            for i, p in enumerate(peps):
                v = deltas[i]
                if v is None:
                    continue
                key = "none" if not sig[i] else ("up" if v > 0 else "down")
                groups[key].append([(p["start"], v), (p["end"], v)])
            lo, mid, hi = t.diverging
            for key, col, lw, a, name in (("none", t.inactive, 2, 0.5, "Not significant"),
                                          ("down", lo, 3, 0.95, f"Less uptake in {state_label}"),
                                          ("up", hi, 3, 0.95, f"More uptake in {state_label}")):
                ax.add_collection(LineCollection(groups[key], colors=col, linewidths=lw, alpha=a,
                                                 label=f"{name} ({len(groups[key])})"))
            if self.show_fit.value and fitted:
                ax.scatter([(p["start"] + p["end"]) / 2 for p in peps], arr(fitted), marker="D", s=30,
                           color=t.categorical[3], edgecolors=t.surface, linewidths=0.8, zorder=5,
                           label="Model difference")
            ax.axhline(0, color=t.axis, lw=1)
            ax.set_xlim(min(xs0) - 1, max(xs1) + 1)
            finite = [v for v in deltas if v is not None] + ([median_l, -median_l] if median_l else [])
            if finite:
                pad = (max(finite) - min(finite)) * 0.08 or 0.1
                ax.set_ylim(min(finite) - pad, max(finite) + pad)
            if self.invert.value:
                ax.invert_yaxis()
            ax.set_xlabel("Residue")
            ax.set_ylabel(u["y_label"])
            h, _ = ax.get_legend_handles_labels()
            ax.legend(loc="lower left", bbox_to_anchor=(0, 1.0), ncol=4, fontsize=11.5)

            def hover(ev):
                best, bi = None, None
                for i, p in enumerate(peps):
                    v = deltas[i]
                    if v is None or not (p["start"] - 0.5 <= ev.xdata <= p["end"] + 0.5):
                        continue
                    dist = abs(v - ev.ydata)
                    if best is None or dist < best:
                        best, bi = dist, i
                if bi is None:
                    return None
                p, lim = peps[bi], lims[bi]
                return (f"{p['start']}–{p['end']} {p.get('sequence') or ''}\nΔ = {deltas[bi]:.3f} {u['scale']}\n"
                        f"limit {'—' if lim is None else f'±{lim:.3f}'}\n"
                        f"{'significant' if sig[bi] else 'not significant'}"
                        + (f"\nmodel Δ = {fitted[bi]:.3f}" if fitted and fitted[bi] is not None else "")), None
            return hover
        self.woods.draw(build)

        # difference map
        delta = np.array([[np.nan if v is None else v for v in row] for row in cmp_["per_timepoint"]["delta"]])
        sigm = np.array(cmp_["per_timepoint"]["significant"], dtype=bool)
        labels = [f"{p['start']}–{p['end']}" for p in peps]
        self.heat.set_height(min(760, 200 + len(peps) * 11))

        def build_h(fig, t):
            ax = fig.add_subplot(111)
            fig.subplots_adjust(left=0.1, right=0.92, top=0.97, bottom=0.08)
            ext = np.nanmax(np.abs(delta)) if np.isfinite(delta).any() else 1
            im = ax.imshow(np.ma.masked_invalid(delta), aspect="auto", cmap=_div(t),
                           norm=TwoSlopeNorm(0, -ext or -1, ext or 1), interpolation="nearest")
            yy, xx = np.where(sigm)
            ax.scatter(xx, yy, s=6, color=t.text, label="significant")
            ax.set_xticks(range(len(u["times"])))
            ax.set_xticklabels([f"{t_:.3g}" for t_ in u["times"]], fontsize=11)
            if len(labels) <= 70:
                ax.set_yticks(range(len(labels)))
                ax.set_yticklabels(labels, fontsize=9.5)
            ax.set_xlabel(f"Exposure ({u['time_unit']})")
            ax.set_ylabel("Peptide")
            ax.grid(False)
            cb = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.01)
            cb.set_label(u["y_label"], fontsize=11)
            cb.outline.set_visible(False)

            def hover(ev):
                i, j = int(round(ev.ydata)), int(round(ev.xdata))
                if not (0 <= i < len(labels) and 0 <= j < len(u["times"])):
                    return None
                v = delta[i, j]
                return (f"{labels[i]} at {u['times'][j]:.3g} {u['time_unit']}\nΔ = {'—' if v != v else f'{v:.3f}'}"
                        + ("\nsignificant" if sigm[i, j] else "")), None
            return hover
        self.heat.draw(build_h)

        lim_txt = ""
        if finite_l:
            lo_l, hi_l = finite_l[0], finite_l[-1]
            varies = median_l and (hi_l - lo_l) / median_l > 0.02
            lim_txt = (f"Significance limit ±{median_l:.3f} {u['scale']} at the median; it ranges ±{lo_l:.3f} to "
                       f"±{hi_l:.3f} across peptides with differing replicate counts, and each peptide is tested "
                       f"against its own. " if varies else f"Significance limit ±{median_l:.3f} {u['scale']}. ")
        sm = cmp_["summed"]
        if sm.get("pooled_sd") is not None:
            lim_txt += f"Pooled replicate SD {sm['pooled_sd']:.4f} {u['scale']} on {sm['dof']} degrees of freedom."
        if sm.get("replicate_design"):
            lim_txt += f" {sm['replicate_design']}."
        uniq = [(k, v) for k, v in (u.get("unique_peptides") or {}).items() if v]
        rows = [{"start": p["start"], "end": p["end"], "sequence": p.get("sequence"), "delta": deltas[i],
                 "limit": lims[i], "p": None if not pvals else pvals[i], "significant": bool(sig[i])}
                for i, p in enumerate(peps)]
        body = [panel(f"Woods plot — {cmp_['label']}", [
            ft.Row([self.woods_stat.control, self.invert.control] + ([self.show_fit.control] if cmp_.get("fitted") else []),
                   spacing=16, vertical_alignment=ft.CrossAxisAlignment.CENTER),
            self.woods.control, ft.Text(lim_txt, size=13, color=C.ON_SURFACE_VARIANT),
            *([notice("Some peptides are reported by only one state and are excluded from the comparison: "
                      + ", ".join(f"{k} ({len(v)})" for k, v in uniq) + ".", "warning")] if uniq else []),
            *([DataTable(self.ctx.app, [("start", "Start", None), ("end", "End", None), ("sequence", "Sequence", None),
                                        ("delta", f"Δ ({u['scale']})", 3), ("limit", "Limit", 3), ("p", "p", 4),
                                        ("significant", "Significant", None)], rows,
                         export_name="woods").control] if self.ctx.state.display.show_tables else []),
        ], description=f"{sm['method']}. The grey band is the significance limit; peptides inside it are not "
                       "distinguishable from no change. Tap a legend entry to hide that group.",
            actions=[ft.Container(ft.Text(f"{n_sig} of {len(peps)} significant", size=14, weight=ft.FontWeight.W_600),
                                  padding=ft.Padding.symmetric(horizontal=10, vertical=4), border_radius=12,
                                  bgcolor=C.SECONDARY_CONTAINER)]),
            panel(f"Difference map — {cmp_['label']}", [self.heat.control],
                  description="Every peptide at every exposure. Dots mark differences the significance test accepts; "
                              "colour carries direction and magnitude."),
            ft.Row([ft.OutlinedButton("Export differential uptake (CSV)", icon=ft.Icons.DOWNLOAD_OUTLINED,
                                      on_click=self._export_uptake)])]
        self.body.controls = body
        _safe_update(self.body)

    async def _export_uptake(self, e=None):
        data, name = await api.export_differential_uptake(self._uptake_body())
        await save_bytes(self.ctx.app, data, name)

    # ── residue protection ──
    def _draw_protection(self):
        r = self.protection
        if not r or not r["comparisons"]:
            return
        c = r["comparisons"][self.cmp_index]
        x = np.array(r["residues"], dtype=float)
        seq = r.get("sequence") or ""

        def status(i):
            return ("significant" if c["significant"][i] else
                    ("no coverage" if c["uncovered"][i] else "solutions disagree") if not c["reportable"][i]
                    else "not significant")

        def build(fig, t):
            ax = fig.add_subplot(111)
            fig.subplots_adjust(left=0.07, right=0.99, top=0.88, bottom=0.12)
            for i in range(len(x)):
                if not c["reportable"][i]:
                    col, a = (t.caution[1], 0.09) if c["uncovered"][i] else (t.caution[0], 0.10)
                    ax.axvspan(x[i] - 0.5, x[i] + 0.5, color=col, alpha=a, lw=0, zorder=0)
            ax.fill_between(x, arr(c["ci_low"]), arr(c["ci_high"]), color=rgba(t.band), lw=0, label="Confidence interval")
            ax.plot(x, arr(c["delta"]), color=t.categorical[0], lw=2, label=c["label"])
            sx = [x[i] for i in range(len(x)) if c["significant"][i]]
            sy = [c["delta"][i] for i in range(len(x)) if c["significant"][i]]
            lo, _, hi = t.diverging
            ax.scatter(sx, sy, s=50, c=[hi if (v or 0) > 0 else lo for v in sy], edgecolors=t.surface, linewidths=1.2,
                       zorder=5, label="Significant residue")
            ax.axhline(0, color=t.axis, lw=1)
            ax.set_xlim(x.min() - 1, x.max() + 1)
            ax.set_xlabel("Residue")
            ax.set_ylabel(r["y_label"])
            ax.legend(loc="lower left", bbox_to_anchor=(0, 1.0), ncol=3, fontsize=11.5)

            def hover(ev):
                i = nearest(list(x), ev.xdata)
                v = c["delta"][i]
                return (f"Residue {int(x[i])} {seq[i] if i < len(seq) else ''}\nΔ = {'—' if v is None else f'{v:.2f}'}"
                        f"\nCI {c['ci_low'][i] if c['ci_low'][i] is not None else '—'} … "
                        f"{c['ci_high'][i] if c['ci_high'][i] is not None else '—'}\n{status(i)}"), int(x[i])
            return hover
        self.delta.draw(build)
        lo, _, hi = self.ctx.tokens.diverging
        body = [panel(f"Differential protection — {c['label']}", [
            self.delta.control,
            legend_key([(hi, f"Higher protection in {c['state']['label']}"),
                        (lo, f"Lower protection in {c['state']['label']}"),
                        (self.ctx.tokens.caution[0], "Solutions disagree"),
                        (self.ctx.tokens.caution[1], "No coverage")]),
            *([notice("Fewer than half the residues are reportable in this comparison. Residue-level differences here "
                      "rest on a small part of the sequence — read the peptide-level Woods plot alongside it.",
                      "warning")] if c["n_reportable"] < len(x) * 0.5 else []),
            *([DataTable(self.ctx.app, [("residue", "Residue", None), ("aa", "AA", None), ("delta", r["y_label"], 3),
                                        ("low", "CI low", 3), ("high", "CI high", 3), ("status", "Status", None)],
                         [{"residue": int(x[i]), "aa": seq[i] if i < len(seq) else "", "delta": c["delta"][i],
                           "low": c["ci_low"][i], "high": c["ci_high"][i], "status": status(i)} for i in range(len(x))],
                         max_rows=2000, export_name="delta_protection").control]
              if self.ctx.state.display.show_tables else []),
        ], description=f"{c['method']}. Shaded stretches are residues one or both runs cannot determine; they are "
                       "excluded from the significance verdict.",
            actions=[ft.Container(ft.Text(f"{c['n_significant']} significant of {c['n_reportable']} reportable",
                                          size=14, weight=ft.FontWeight.W_600),
                                  padding=ft.Padding.symmetric(horizontal=10, vertical=4), border_radius=12,
                                  bgcolor=C.SECONDARY_CONTAINER)]),
            ft.Row([ft.OutlinedButton("Export differential protection (CSV)", icon=ft.Icons.DOWNLOAD_OUTLINED,
                                      on_click=self._export_protection)])]
        self.body.controls = body
        _safe_update(self.body)

    async def _export_protection(self, e=None):
        data, name = await api.export_differential_protection(self._protection_body())
        await save_bytes(self.ctx.app, data, name)

    # ── matrix ──
    def _draw_matrix(self):
        m = self.matrix
        if not m:
            return
        z = np.array([[np.nan if v is None else v for v in row] for row in m["matrix"]], dtype=float)
        diff = self.mview.value == "difference"
        if diff:
            z = z - z[0]
        res = np.array(m["residues"], dtype=float)
        states = m["states"]
        self.mchart.set_height(max(220, 110 + len(states) * 44))

        def build(fig, t):
            ax = fig.add_subplot(111)
            fig.subplots_adjust(left=0.14, right=0.93, top=0.95, bottom=0.25 if len(states) < 4 else 0.15)
            if diff:
                ext = np.nanmax(np.abs(z)) if np.isfinite(z).any() else 1
                im = ax.imshow(np.ma.masked_invalid(z), aspect="auto", cmap=_div(t), norm=TwoSlopeNorm(0, -ext, ext),
                               extent=[res[0] - 0.5, res[-1] + 0.5, len(states) - 0.5, -0.5], interpolation="nearest")
            else:
                im = ax.imshow(np.ma.masked_invalid(z), aspect="auto", cmap=_seq(t),
                               extent=[res[0] - 0.5, res[-1] + 0.5, len(states) - 0.5, -0.5], interpolation="nearest")
            ax.set_yticks(range(len(states)))
            ax.set_yticklabels(states)
            ax.set_xlabel("Residue")
            ax.grid(False)
            cb = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.01)
            cb.set_label(("Δ " if diff else "") + m["value_label"], fontsize=11)
            cb.outline.set_visible(False)

            def hover(ev):
                j = nearest(list(res), ev.xdata)
                i = int(np.clip(round(ev.ydata), 0, len(states) - 1))
                v = z[i, j]
                return f"{states[i]}\nresidue {int(res[j])}\n{'—' if v != v else f'{v:.2f}'}", int(res[j])
            return hover
        self.mchart.draw(build)
        temps = {t_ for t_ in m.get("temperatures", []) if t_ is not None}
        body = [panel("Protection across states", [
            ft.Row([self.mview.control, self.mstat.control], spacing=16),
            self.mchart.control,
            *([notice("These runs were fitted at different temperatures. Free-energy values are each computed with "
                      "their own temperature and are not directly comparable.", "warning")]
              if len(temps) > 1 and self.ctx.state.display.protection_unit.startswith("dG") else []),
        ], description=("One row per state, ordered as selected. Darker means more protected." if not diff else
                        f"Every state minus {states[0]}, on a scale anchored at zero."))]
        self.body.controls = body
        _safe_update(self.body)
