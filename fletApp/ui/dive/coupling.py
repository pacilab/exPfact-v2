"""
DIVE coupling section: interactive residue-correlation map, pairs and residues.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    The Pearson-correlation map between residues across the runs (diverging
    colours, -1..1, lines at resolution-block edges, residue-class strips),
    with display controls (threshold mask, sequence or clustered order,
    block edges, lower triangle) that only redraw the cached payload.

    Tapping a cell opens that pair: a scatter of the two residues' ln P over
    the runs (coloured by cost or by their groups), r, the sum-spread ratio
    and Cramér's V. Tapping an amino-acid label, a diagonal cell, a partner
    or a table row opens that residue: its ln P across the runs by group,
    its correlation with every other residue, ln P against cost, its
    strongest partners, the peptides that cover it with their uptake, and
    its value in every whole-run cluster. All numbers come from the DIVE
    backend (ident.coupling / pair_detail / residue_detail, clustering).
"""

from __future__ import annotations

import csv
import io
import math
from typing import Optional

import flet as ft
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, to_rgba
from matplotlib.patches import Rectangle

from ui.dive import api
from ui.dive.chart import Chart, arr, nearest
from ui.dive.common import loading_line
from ui.dive.ensemble import _Section, _div_cmap
from ui.dive.tokens import CLASS_LABEL, basis_phrase, fmt, ink_on, pct
from ui.dive.uptake_plot import draw_uptake, uptake_hover
from ui.dive.widgets import (DataTable, b, legend_key, notice, panel, s, save_bytes, tile, tiles, verdict)
from ui.theme import C
from ui.widgets import Choice, Select, Toggle, _safe_update

UP_PAGE = 6          # uptake plots of the covering peptides per page (residue view)

GROUP_OTHER = -2


def _cost_cmap(t):
    """Low cost (best) bright, high cost dark: the eye goes to the runs that fit."""
    return LinearSegmentedColormap.from_list("dive_cost", t.cost)


def _pal(t):
    """Group colours, in the order the residue inspector uses."""
    return [t.accent, t.warm] + t.categorical[2:]


class CouplingSection(_Section):
    def __init__(self, view):
        super().__init__(view)
        st = self.ctx.state
        self.c = None
        self.pair: Optional[dict] = None
        self.res: Optional[dict] = None
        self.sel_pair: Optional[tuple] = None
        self.sel_res: Optional[int] = None
        self._pgen = self._rgen = 0
        # controls (pure redraws)
        self.show = Select("Show", [("all", "All cells"), ("0.3", "|r| ≥ 0.3"), ("0.5", "|r| ≥ 0.5")], "all",
                           width=150, on_change=lambda v: self._draw())
        self.order = Choice([("sequence", "Sequence"), ("cluster", "Clustered")], "sequence", label_text="Order",
                            on_change=lambda v: self._draw())
        self.edges = Toggle("block edges", True, on_change=lambda v: self._draw())
        self.lower = Toggle("lower triangle only", False, on_change=lambda v: self._draw())
        self.heat = Chart(self.ctx, height=560, name=f"{self.ds.label}_residue_correlation",
                          on_pick_xy=self._pick_cell, on_pick_tick=self._pick_tick)
        self.heat.publishes_focus = True     # its hover marks the residue in every other chart
        # detail column
        self.detail_tabs = Choice([("pair", "Pair"), ("residue", "Residue")], "pair",
                                  on_change=lambda v: self._show_detail(v))
        self.pair_box = ft.Column([self._hint()], spacing=10)
        self.res_box = ft.Column([self._hint()], spacing=10, visible=False)
        self.pair_colour = Choice([("cost", "Cost"), ("groups", "Groups")], "cost", label_text="Colour runs by",
                                  on_change=lambda v: self._draw_pair())
        self.pair_chart = Chart(self.ctx, height=360, name=f"{self.ds.label}_pair", on_pick_xy=lambda *a: None)
        self.r_dist = Chart(self.ctx, height=230, name=f"{self.ds.label}_residue_distribution")
        self.r_corr = Chart(self.ctx, height=250, residue_axis=True, name=f"{self.ds.label}_residue_correlation_row",
                            on_pick_xy=self._pick_corr_bar)
        self.r_cost = Chart(self.ctx, height=250, name=f"{self.ds.label}_residue_vs_cost",
                            on_pick_xy=lambda *a: None)
        self.r_uptake = Chart(self.ctx, height=260, name=f"{self.ds.label}_residue_peptides_uptake")
        self.up_page = 0                     # page of the covering peptides' uptake plots (6 per page)
        self.up_label = ft.Text("", size=14, font_family="monospace", color=C.ON_SURFACE_VARIANT)
        self.up_prev = ft.IconButton(ft.Icons.CHEVRON_LEFT, tooltip="Previous 6 peptides",
                                     on_click=lambda e: self._up_page(-1))
        self.up_next = ft.IconButton(ft.Icons.CHEVRON_RIGHT, tooltip="Next 6 peptides",
                                     on_click=lambda e: self._up_page(1))
        self.clusters = None
        self.body = ft.Column([loading_line("Computing residue coupling…")], spacing=14)
        self.control = self.body
        self.task(self._load)
        st.on("theme", self._redraw_all)
        st.on("focus", self._focus_changed)
        self._last_focus = None

    @staticmethod
    def _hint():
        return ft.Container(ft.Column([
            ft.Icon(ft.Icons.TOUCH_APP_OUTLINED, size=36, color=C.OUTLINE),
            ft.Text("Tap a cell of the map to compare that pair of residues.", size=14,
                    text_align=ft.TextAlign.CENTER),
            ft.Text("Tap an amino-acid label (e.g. K23), a diagonal cell, a partner or a table row to see "
                    "everything about one residue.", size=14, color=C.ON_SURFACE_VARIANT,
                    text_align=ft.TextAlign.CENTER)], horizontal_alignment=ft.CrossAxisAlignment.CENTER, spacing=8),
            padding=30, alignment=ft.Alignment.CENTER)

    def on_error(self, msg):
        self.body.controls = [notice(msg, "error")]
        _safe_update(self.body)

    async def _load(self, gen):
        c = await api.ensemble_coupling(self.ds.id, self.ctx.state.keep_p, self.data["runs"])
        if gen != self._gen:
            return
        self.c = c
        self._render()

    # ── helpers ──
    def _aa(self, r):
        seq = self.data.get("sequence") or ""
        return f"{seq[r - 1] if 0 < r <= len(seq) else ''}{r}"

    def _order(self):
        n = len(self.c["residues"])
        return list(self.c.get("order_cluster") or range(n)) if self.order.value == "cluster" else list(range(n))

    def _redraw_all(self):
        self._draw()
        self._draw_pair()
        self._draw_residue()

    def _show_detail(self, which):
        self.detail_tabs.value = which
        self.pair_box.visible = which == "pair"
        self.res_box.visible = which == "residue"
        _safe_update(self.pair_box, self.res_box)
        self.ctx.state.shown()

    # ── layout ──
    def _render(self):
        c, d = self.c, self.data
        aa = self._aa
        bp = basis_phrase(d["runs"], d["n_basis"])
        out = [verdict([b("The data fix sums, not single residues. "),
                        s(f"{c['n_compensating_pairs']} residue pairs compensate strongly (r ≤ −0.5); for the tightest, "
                          "the pair sum varies about "),
                        b(pct(c["compensating_pairs"][0]["sum_spread_ratio"]) if c["compensating_pairs"] else "—"),
                        s(f" as much as it would if the two were independent. {c['n_coupled']} pairs of split residues "
                          "have linked group choices, and "), b(len(c["locked_groups"])),
                        s(" locked sets are locked into joint states — report those together.")])]
        lo, _, hi = self.ctx.tokens.diverging
        heat_panel = panel("Residue correlation across runs", [
            ft.Row([self.show.control, self.order.control, self.edges.control, self.lower.control], spacing=16,
                   wrap=True, vertical_alignment=ft.CrossAxisAlignment.END),
            self.heat.control,
            legend_key([(lo, "r = −1: compensating (the pair sum is fixed)"), (hi, "r = +1: move together")]
                       + [(self.ctx.tokens.classes[k], CLASS_LABEL[k]) for k in ("determined", "split", "pinned",
                                                                                 "broad")]),
        ], description=f"Pearson r between residues across {bp}. Off-diagonal cells in the 'compensating' colour are "
                       "pairs the data fix only as a sum. Lines mark resolution-block edges; the strips show each "
                       "residue's class. Hover to read a cell, tap it to see the pair, tap an amino-acid label or "
                       "the diagonal to see everything about that residue.",
            actions=[ft.OutlinedButton("Matrix CSV", icon=ft.Icons.DOWNLOAD_OUTLINED, on_click=self._export_matrix)],
            help="coupling.heat")
        detail = panel("Selection", [self.detail_tabs.control, self.pair_box, self.res_box], help="coupling.selection")
        out.append(ft.ResponsiveRow([ft.Container(heat_panel, col={"xs": 12, "xl": 7}),
                                     ft.Container(detail, col={"xs": 12, "xl": 5})], spacing=14, run_spacing=14))
        self.pairs_rows = c["compensating_pairs"]
        out.append(panel("Compensating pairs", [DataTable(
            self.ctx.app, [("pair", "Pair", None), ("r", "r", 2), ("ratio", "Sum spread ratio", 2), ("gap", "Gap", None),
                           ("block", "Same block", None)],
            [{"pair": f"{aa(p['res_a'])} ↔ {aa(p['res_b'])}", "r": p["r"], "ratio": p["sum_spread_ratio"],
              "gap": p["gap"], "block": p["same_block"]} for p in self.pairs_rows], height=320,
            on_row_click=lambda i: self.select_pair(self.pairs_rows[i]["res_a"], self.pairs_rows[i]["res_b"]),
            caption=(f"Median correlation between sequence neighbours: {fmt(c['adjacent_median_r'])}. Click a row to "
                     "select the pair." if c.get("adjacent_median_r") is not None else "Click a row to select the pair."),
            export_name="compensating_pairs").control],
            description="Strongest anticorrelations. Ratio: spread of the pair sum relative to independent variation — "
                        "below 1, the sum is better determined than either value.", help="coupling.pairs"))
        if c["locked_groups"]:
            boxes = []
            for g in c["locked_groups"]:
                rows = [{"share": pct(st_["share"]), **{aa(r): fmt(v) for r, v in zip(g["residues"], st_["values"])},
                         "cost": f"{st_['best_cost']:.4g}"} for st_ in g["states"]]
                boxes.append(ft.Container(ft.Column([
                    ft.Row([ft.TextButton(aa(r), on_click=lambda e, r=r: self.select_residue(r))
                            for r in g["residues"]], spacing=0, wrap=True),
                    DataTable(self.ctx.app, [("share", "Share", None)] + [(aa(r), aa(r), None) for r in g["residues"]]
                              + [("cost", "Best cost", None)], rows, height=200, export_name="locked_set").control,
                    ft.Text(f"{len(g['states'])} of {g['n_possible']} possible joint states observed", size=13,
                            color=C.ON_SURFACE_VARIANT)], spacing=6), col={"xs": 12, "lg": 6, "xl": 4}))
            out.append(panel("Locked sets", [ft.ResponsiveRow(boxes, spacing=10, run_spacing=10)],
                             description="Split residues whose groups practically fix each other (Cramér's V ≥ 0.8, "
                                         "permutation p < 0.01). Each joint state fits about equally well. Tap a "
                                         "residue to open it.", help="coupling.locked"))
        if c["coupled_modes"]:
            modes = c["coupled_modes"]
            out.append(panel("Linked group choices", [DataTable(
                self.ctx.app, [("pair", "Pair", None), ("v", "Cramér's V", 2), ("p", "p (permutation)", 3),
                               ("gap", "Gap", None), ("locked", "Locked", None)],
                [{"pair": f"{aa(m['res_a'])} ↔ {aa(m['res_b'])}", "v": m["cramers_v"], "p": m["p_perm"],
                  "gap": m["gap"], "locked": m["locked"]} for m in modes],
                on_row_click=lambda i: self.select_pair(modes[i]["res_a"], modes[i]["res_b"]),
                export_name="linked_groups").control],
                description="Pairs of split residues whose group choices are associated (Cramér's V ≥ 0.3, "
                            "permutation p < 0.01). Click a row to select the pair.", help="coupling.linked"))
        self.body.controls = out
        _safe_update(self.body)
        self._draw()

    # ── heatmap ──
    def _matrix(self):
        z = np.array([[np.nan if v is None else v for v in row] for row in self.c["correlation"]], dtype=float)
        thr = None if self.show.value == "all" else float(self.show.value)
        if thr is not None:
            off = ~np.eye(len(z), dtype=bool)
            z = np.where(off & (np.abs(z) < thr), np.nan, z)
        return z

    def _draw(self):
        c = self.c
        if not c:
            return
        res = np.array(c["residues"])
        aa = [f"{a}{r}" for a, r in zip(c.get("aa") or [""] * len(res), res)]
        order = self._order()
        z = self._matrix()[np.ix_(order, order)]
        n = len(order)
        if self.lower.value:
            z = np.where(np.triu(np.ones((n, n), dtype=bool), 1), np.nan, z)
        blocks = [c["blocks"][i] for i in order] if c.get("blocks") else None
        classes = [c["classes"][i] for i in order] if c.get("classes") else None
        sel = self.sel_pair
        pos = {int(res[i]): k for k, i in enumerate(order)}
        st = self.ctx.state

        def build(fig, t):
            ax = fig.add_subplot(111)
            fig.subplots_adjust(left=0.1, right=0.9, top=0.93, bottom=0.1)
            ax.set_facecolor(t.surface_raised)
            im = ax.imshow(np.ma.masked_invalid(z), cmap=_div_cmap(t), vmin=-1, vmax=1, interpolation="nearest",
                           extent=(-0.5, n - 0.5, n - 0.5, -0.5))
            ax.set_xlim(-0.5, n - 0.5)
            ax.set_ylim(n - 0.5, -0.5)
            ax.grid(False)
            if self.edges.value and self.order.value == "sequence" and blocks:
                for k in range(n - 1):
                    if blocks[k] != blocks[k + 1] or blocks[k] < 0:
                        ax.axhline(k + 0.5, color=t.axis, lw=0.6)
                        ax.axvline(k + 0.5, color=t.axis, lw=0.6)
            step = max(1, math.ceil(n / 50))
            ticks = list(range(0, n, step))
            ax.set_xticks(ticks)
            ax.set_xticklabels([aa[order[k]] for k in ticks], rotation=90, fontsize=9.5)
            ax.set_yticks(ticks)
            ax.set_yticklabels([aa[order[k]] for k in ticks], fontsize=9.5)
            ax.tick_params(length=2)
            if classes:
                rgb = np.array([[to_rgba(t.classes.get(cl, t.inactive)) for cl in classes]])
                top = ax.inset_axes([0, 1.01, 1, 0.022])
                top.imshow(rgb, aspect="auto", interpolation="nearest", extent=(-0.5, n - 0.5, 0, 1))
                right = ax.inset_axes([1.01, 0, 0.022, 1])
                right.imshow(np.transpose(rgb, (1, 0, 2)), aspect="auto", interpolation="nearest",
                             extent=(0, 1, n - 0.5, -0.5))
                for strip in (top, right):
                    strip.set_axis_off()
                    strip.set_label("<strip>")
            cb = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.06, ticks=[-1, -0.5, 0, 0.5, 1])
            cb.set_label("Pearson r across runs", fontsize=11)
            cb.outline.set_visible(False)
            if sel and sel[0] in pos and sel[1] in pos:
                for (i, j) in ((pos[sel[0]], pos[sel[1]]), (pos[sel[1]], pos[sel[0]])):
                    ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, edgecolor=t.text, lw=2, zorder=5))
            if self.sel_res in pos:
                k = pos[self.sel_res]
                ax.add_patch(Rectangle((-0.5, k - 0.5), n, 1, fill=False, edgecolor=t.warm, lw=1.4, zorder=5))
                ax.add_patch(Rectangle((k - 0.5, -0.5), 1, n, fill=False, edgecolor=t.warm, lw=1.4, zorder=5))
            self._cross = [ax.add_patch(Rectangle((-0.5, 0), n, 1, fill=False, edgecolor=t.muted, lw=0.8, ls=":",
                                                  visible=False, zorder=4)),
                           ax.add_patch(Rectangle((0, -0.5), 1, n, fill=False, edgecolor=t.muted, lw=0.8, ls=":",
                                                  visible=False, zorder=4))]
            self._pos = pos
            self._apply_cross()

            def hover(ev):
                if ev.inaxes is not ax:
                    return None
                i, j = int(round(ev.ydata)), int(round(ev.xdata))
                if not (0 <= i < n and 0 <= j < n):
                    return None
                ri, rj = int(res[order[i]]), int(res[order[j]])
                v = z[i, j]
                same = blocks and blocks[i] >= 0 and blocks[i] == blocks[j]
                self._hover_cell = (i, j)          # the crosshair meets on this cell (row i, column j)
                st.set_focus(rj, "corr-map")
                self._focus_changed()              # same column, new row: no focus event, move the line anyway
                if i == j:
                    return f"{aa[order[i]]}\ntap: everything about this residue", rj
                return (f"{aa[order[j]]} ↔ {aa[order[i]]}\nr = {'—' if v != v else f'{v:.2f}'}\n"
                        f"{'same block · ' if same else ''}gap {abs(ri - rj)}\ntap: compare this pair"), rj
            return hover
        self.heat.draw(build)

    def _apply_cross(self):
        st = self.ctx.state
        if not getattr(self, "_cross", None):
            return False
        k = self._pos.get(st.focus) if st.focus is not None else None
        # hovering this map: row and column of the cell under the pointer; focus from another chart: that
        # residue's row and column
        cell = getattr(self, "_hover_cell", None) if st.focus_source == "corr-map" else None
        row, col = cell if (cell and k is not None) else (k, k)
        changed = False
        for patch, horiz, at in ((self._cross[0], True, row), (self._cross[1], False, col)):
            vis = at is not None
            if vis != patch.get_visible() or (vis and (patch.get_y() if horiz else patch.get_x()) != at - 0.5):
                patch.set_visible(vis)
                if vis:
                    (patch.set_y if horiz else patch.set_x)(at - 0.5)
                changed = True
        return changed

    def _focus_changed(self):
        if self.c is not None and self.heat._is_shown() and self._apply_cross():
            self.heat.fig.canvas.draw_idle()

    def _pick_cell(self, x, y, ax):
        if not self.c or ax.get_label() == "<strip>":
            return
        order = self._order()
        n = len(order)
        i, j = int(round(y)), int(round(x))
        if not (0 <= i < n and 0 <= j < n):
            return
        res = self.c["residues"]
        ri, rj = res[order[i]], res[order[j]]
        if ri == rj:
            self.select_residue(ri)
        else:
            self.select_pair(rj, ri)

    def _pick_tick(self, which, text):
        digits = "".join(ch for ch in text if ch.isdigit())
        if digits:
            self.select_residue(int(digits))

    async def _export_matrix(self, e=None):
        c = self.c
        if not c:
            return
        labels = [f"{a}{r}" for a, r in zip(c.get("aa") or [""] * len(c["residues"]), c["residues"])]
        buf = io.StringIO()
        w = csv.writer(buf)
        w.writerow(["residue"] + labels)
        for lab, row in zip(labels, c["correlation"]):
            w.writerow([lab] + ["" if v is None else v for v in row])
        await save_bytes(self.ctx.app, buf.getvalue().encode(), f"{self.ds.label}_residue_correlation.csv")

    # ════════════════════════════════════════════════════════════════════════
    # Pair
    # ════════════════════════════════════════════════════════════════════════
    def select_pair(self, ra: int, rb: int):
        ra, rb = sorted((int(ra), int(rb)))
        self.sel_pair = (ra, rb)
        self._show_detail("pair")
        self.pair_box.controls = [loading_line(f"Loading {self._aa(ra)} ↔ {self._aa(rb)}…")]
        _safe_update(self.pair_box)
        self._draw()
        self._pgen += 1
        self.ctx.app.page.run_task(self._load_pair, self._pgen, ra, rb)

    async def _load_pair(self, gen, ra, rb):
        try:
            p = await api.ensemble_pair(self.ds.id, self.ctx.state.keep_p, ra, rb, self.data["runs"])
        except api.DiveError as exc:
            if gen == self._pgen:
                self.pair_box.controls = [notice(str(exc), "error")]
                _safe_update(self.pair_box)
            return
        if gen != self._pgen or self.view.ds is not self.ds:
            return
        self.pair = p
        aa = self._aa
        r = p["r"]
        if r is None:
            sentence = "One of the two residues does not vary across the runs, so there is no correlation to read."
        elif r <= -0.5:
            sentence = (f"Strong anticorrelation: the data fix the sum of {aa(ra)} and {aa(rb)} better than either value"
                        + (f" (the sum spreads {fmt(p['sum_spread_ratio'])}× as much as two independent residues)."
                           if p["sum_spread_ratio"] is not None else "."))
        elif r >= 0.5:
            sentence = f"Strong positive correlation: {aa(ra)} and {aa(rb)} move together across the runs."
        elif abs(r) < 0.3:
            sentence = "Weak coupling: the two residues are determined (or not) independently of each other."
        else:
            sentence = "Moderate coupling."
        ratio_note = ("sum better determined than either value" if (p["sum_spread_ratio"] or 1) < 1
                      else "no gain from the sum")
        cv = p.get("cramers_v")
        self.pair_box.controls = [
            ft.Row([ft.TextButton(f"{aa(ra)} ({CLASS_LABEL[p['class_a']]})", icon=ft.Icons.OPEN_IN_NEW,
                                  on_click=lambda e: self.select_residue(ra)),
                    ft.Text("↔", size=16),
                    ft.TextButton(f"{aa(rb)} ({CLASS_LABEL[p['class_b']]})", icon=ft.Icons.OPEN_IN_NEW,
                                  on_click=lambda e: self.select_residue(rb))], wrap=True, spacing=4),
            tiles(tile("r", fmt(r), f"over {len(p['values_a'])} runs", help="coupling.tile_r"),
                  tile("Sum spread", fmt(p["sum_spread_ratio"]), ratio_note, help="coupling.tile_sum"),
                  tile("Same block", "yes" if p["same_block"] else "no", f"gap {p['gap']} residues",
                       help="coupling.tile_block"),
                  tile("Cramér's V", fmt(cv), f"p = {fmt(p.get('p_perm'), 3)}" if cv is not None
                       else "needs both residues split", help="coupling.tile_v")),
            verdict(sentence, warm=r is not None and r <= -0.5),
            self.pair_colour.control, self.pair_chart.control]
        _safe_update(self.pair_box)
        self._draw_pair()

    def _draw_pair(self):
        p = self.pair
        if not p:
            return
        va, vb, cost = arr(p["values_a"]), arr(p["values_b"]), arr(p["cost_pct"])
        stems = p["run_stems"]
        by_group = self.pair_colour.value == "groups" and p.get("group_a") is not None
        aa_a, aa_b = f"{p['aa_a']}{p['res_a']}", f"{p['aa_b']}{p['res_b']}"

        def build(fig, t):
            ax = fig.add_subplot(111)
            fig.subplots_adjust(left=0.14, right=0.9, top=0.9, bottom=0.14)
            if by_group:
                ga = np.array(p["group_a"])
                gb = np.array(p["group_b"]) if p.get("group_b") is not None else np.zeros_like(ga)
                combos = sorted({(int(x), int(y)) for x, y in zip(ga, gb)},
                                key=lambda q: -int(np.sum((ga == q[0]) & (gb == q[1]))))
                cols = _pal(t)
                for k, (x, y) in enumerate(combos):
                    m = (ga == x) & (gb == y)
                    other = x < 0 or y < 0
                    name = (f"{aa_a} {'other' if x < 0 else f'group {x + 1}'} · "
                            f"{aa_b} {'other' if y < 0 else f'group {y + 1}'} ({m.sum()})")
                    ax.scatter(va[m], vb[m], s=16, color=t.muted if other else cols[k % len(cols)],
                               alpha=0.5 if other else 0.85, lw=0, label=name)
                ax.legend(fontsize=9.5, loc="lower left", bbox_to_anchor=(0, 1.0), ncol=2)
            else:
                order = np.argsort(-cost)                       # best runs drawn last, on top
                sc = ax.scatter(va[order], vb[order], c=cost[order], cmap=_cost_cmap(t), s=16, lw=0,
                                vmin=0, vmax=np.nanpercentile(cost, 95) if np.isfinite(cost).any() else 1)
                cb = fig.colorbar(sc, ax=ax, fraction=0.05, pad=0.02)
                cb.set_label("cost above best (%)", fontsize=11)
                cb.outline.set_visible(False)
            ax.set_xlabel(f"ln P {aa_a}")
            ax.set_ylabel(f"ln P {aa_b}")

            def hover(ev):
                d = (va - ev.xdata) ** 2 + (vb - ev.ydata) ** 2
                if not np.isfinite(d).any():
                    return None
                k = int(np.nanargmin(d))
                return (f"{stems[k]}\n{aa_a} {va[k]:.2f} · {aa_b} {vb[k]:.2f}\nsum {va[k] + vb[k]:.2f}\n"
                        f"cost +{cost[k]:.2f} %"), None
            return hover
        self.pair_chart.draw(build)

    # ════════════════════════════════════════════════════════════════════════
    # Residue
    # ════════════════════════════════════════════════════════════════════════
    def select_residue(self, r: int):
        r = int(r)
        self.sel_res = r
        self._show_detail("residue")
        self.res_box.controls = [loading_line(f"Loading everything about {self._aa(r)}…")]
        _safe_update(self.res_box)
        self._draw()
        self._rgen += 1
        self.ctx.app.page.run_task(self._load_residue, self._rgen, r)

    async def _load_residue(self, gen, r):
        st = self.ctx.state
        try:
            d = await api.ensemble_residue(self.ds.id, st.keep_p, r, self.data["runs"])
        except api.DiveError as exc:
            if gen == self._rgen:
                self.res_box.controls = [notice(str(exc), "error")]
                _safe_update(self.res_box)
            return
        if self.clusters is None:
            try:
                self.clusters = await api.ensemble_clusters(self.ds.id, st.keep_p, self.data["runs"])
            except api.DiveError:
                self.clusters = {}
        self.up_page = 0
        upt = await self._fetch_uptake(d) if d["peptides"] else None
        if gen != self._rgen or self.view.ds is not self.ds:
            return
        self.res, self.res_uptake = d, upt
        self._render_residue()

    async def _fetch_uptake(self, d):
        rows = [p["row"] for p in d["peptides"]][self.up_page * UP_PAGE:(self.up_page + 1) * UP_PAGE]
        try:
            return await api.uptake(path=self.ds.id, peptide_rows=rows, time_unit=self.ctx.state.display.time_unit,
                                    dense=False)
        except api.DiveError:
            return None

    def _up_page(self, step):
        d = self.res
        if not d:
            return
        pages = max(1, math.ceil(len(d["peptides"]) / UP_PAGE))
        self.up_page = min(max(0, self.up_page + step), pages - 1)
        self.ctx.app.page.run_task(self._load_up_page, self._rgen)

    async def _load_up_page(self, gen):
        upt = await self._fetch_uptake(self.res)
        if gen != self._rgen:
            return
        self.res_uptake = upt
        self._up_nav()
        self._draw_residue()

    def _up_nav(self):
        n = len((self.res or {}).get("peptides") or [])
        pages = max(1, math.ceil(n / UP_PAGE))
        lo = self.up_page * UP_PAGE
        self.up_label.value = f"{lo + 1}–{min(n, lo + UP_PAGE)} of {n}  ·  page {self.up_page + 1}/{pages}"
        self.up_prev.disabled = self.up_page == 0
        self.up_next.disabled = self.up_page >= pages - 1
        _safe_update(self.up_label, self.up_prev, self.up_next)

    def _render_residue(self):
        d = self.res
        t = self.ctx.tokens
        row = d.get("row") or {}
        r = d["residue"]
        aa = self._aa
        modes = row.get("modes") or []
        mates = d["block_mates"]
        facts = [("Middle run", fmt(d["medoid_value"])), ("Median · IQR", f"{fmt(row.get('median'))} · "
                                                                           f"{fmt(row.get('iqr'))}"),
                 ("Agreement (±1 ln)", pct(row.get("agreement"))),
                 ("On lower / upper bound", f"{pct(row.get('at_lower'))} / {pct(row.get('at_upper'))}"),
                 ("Covering peptides", str(len(d["peptides"]))),
                 ("Resolution block", f"{mates[0]}–{mates[-1]} ({len(mates)} residues)" if len(mates) > 1
                  else "single residue" if mates else "—"),
                 ("Strong partners (|r| ≥ 0.5)", str(d["n_strong_partners"]))]
        partners = d["partners"]
        cl = self.clusters or {}
        cl_rows = []
        for c in cl.get("clusters", []):
            med = (c.get("profile_median") or [None] * r)[r - 1]
            q1 = (c.get("profile_q25") or [None] * r)[r - 1]
            q3 = (c.get("profile_q75") or [None] * r)[r - 1]
            defining = any(x["residue"] == r for x in c.get("defining", []))
            cl_rows.append({"cluster": ("all runs" if cl.get("one_big_cluster") else f"cluster {c['rank'] + 1}"),
                            "runs": c["runs"], "median": med, "iqr": None if q1 is None or q3 is None else q3 - q1,
                            "defining": defining})
        peps = d["peptides"]
        body = [
            ft.Row([ft.Text(f"{aa(r)}", size=26, weight=ft.FontWeight.W_700),
                    ft.Container(ft.Text(CLASS_LABEL[d["class"]], size=13,
                                                 color=ink_on(t.classes.get(d["class"], t.inactive))),
                                 bgcolor=t.classes.get(d["class"], t.inactive), border_radius=10,
                                 padding=ft.Padding.symmetric(horizontal=8, vertical=3)),
                    ft.Container(expand=True),
                    ft.OutlinedButton("Inspector", icon=ft.Icons.MANAGE_SEARCH,
                                      on_click=lambda e: self.ctx.state.set_pinned(r),
                                      tooltip="Open this residue in the residue inspector")],
                   vertical_alignment=ft.CrossAxisAlignment.CENTER),
            *([verdict(f"Report as a bound: {row['bound_statement']}.", warm=True)] if row.get("bound_statement") else []),
            ft.ResponsiveRow([ft.Column([ft.Text(k, size=12, color=C.ON_SURFACE_VARIANT),
                                         ft.Text(v, size=15, weight=ft.FontWeight.W_600)], spacing=0,
                                        col={"xs": 6, "md": 4}) for k, v in facts], run_spacing=8),
            ft.Text(f"ln P across {basis_phrase(d['runs'], d['n_basis'])}", size=15,
                    weight=ft.FontWeight.W_600),
            self.r_dist.control,
            *([ft.Column([ft.Row([ft.Container(width=10, height=10, border_radius=5,
                                               bgcolor=_pal(t)[k % len(_pal(t))]),
                                  ft.Text(f"group {k + 1}: {m['centre']:.2f} ln P · {pct(m['share'])} of runs "
                                          f"({m['n_runs']}) · IQR {m['q25']:.2f}–{m['q75']:.2f}"
                                          + ("  · middle run" if m.get("holds_medoid") else ""), size=14)], spacing=6)
                           for k, m in enumerate(modes)], spacing=3)] if modes else []),
            ft.Text("Correlation with every residue — tap a bar to open that pair", size=15,
                    weight=ft.FontWeight.W_600),
            self.r_corr.control,
            DataTable(self.ctx.app, [("partner", "Partner", None), ("r", "r", 2), ("ratio", "Sum spread", 2),
                                     ("gap", "Gap", None), ("block", "Same block", None)],
                      [{"partner": f"{q['aa']}{q['residue']}", "r": q["r"], "ratio": q["sum_spread_ratio"],
                        "gap": q["gap"], "block": q["same_block"]} for q in partners], height=230,
                      on_row_click=lambda i: self.select_pair(r, partners[i]["residue"]),
                      caption="Strongest partners by |r|; click a row to open the pair.",
                      export_name=f"{aa(r)}_partners").control,
            ft.Text("ln P AGAINST COST (EACH DOT ONE RUN)", size=12, weight=ft.FontWeight.W_700,
                    color=C.ON_SURFACE_VARIANT),
            self.r_cost.control,
        ]
        if cl_rows:
            body += [ft.Text("Whole-run clusters at this residue", size=15, weight=ft.FontWeight.W_600),
                     DataTable(self.ctx.app, [("cluster", "Cluster", None), ("runs", "Runs", None),
                                              ("median", "Median ln P", 2), ("iqr", "IQR", 2),
                                              ("defining", "Defines the cluster", None)], cl_rows, height=180,
                               caption="From the Clusters section (same settings: defaults unless changed there).",
                               export_name=f"{aa(r)}_clusters").control]
        if peps:
            body += [ft.Text(f"Peptides covering {aa(r)} ({len(peps)})", size=15, weight=ft.FontWeight.W_600),
                     DataTable(self.ctx.app, [("index", "Peptide", None), ("range", "Range", None),
                                              ("sequence", "Sequence", None)],
                               [{"index": p["index"], "range": f"{p['start']}–{p['end']}", "sequence": p["sequence"]}
                                for p in peps], height=200, export_name=f"{aa(r)}_peptides").control]
            if self.res_uptake:
                self._up_nav()
                body += [ft.Row([ft.Text("Their uptake: measured (points) and prediction (dashed)", size=15,
                                         weight=ft.FontWeight.W_600, expand=True),
                                 self.up_prev, self.up_label, self.up_next],
                                vertical_alignment=ft.CrossAxisAlignment.CENTER),
                         self.r_uptake.control]
        self.res_box.controls = body
        _safe_update(self.res_box)
        self._draw_residue()

    def _draw_residue(self):
        d = self.res
        if not d:
            return
        r = d["residue"]
        v, cost = arr(d["values"]), arr(d["cost_pct"])
        groups = np.array(d["groups"]) if d.get("groups") is not None else None
        stems = d["run_stems"]
        row = d.get("row") or {}
        modes = row.get("modes") or []
        name = self._aa(r)
        lb, ub = d["bounds"]

        def colours(t):
            pal = _pal(t)
            if groups is None:
                return [t.accent] * len(v)
            return [t.muted if g < 0 else pal[g % len(pal)] for g in groups]

        def build_dist(fig, t):
            ax = fig.add_subplot(111)
            fig.subplots_adjust(left=0.1, right=0.98, top=0.95, bottom=0.2)
            bins = np.linspace(min(lb, np.nanmin(v)) - 0.25, max(ub, np.nanmax(v)) + 0.25, 41)
            pal = _pal(t)
            if groups is None:
                ax.hist(v[np.isfinite(v)], bins=bins, color=t.accent)
            else:
                keys = sorted(set(groups.tolist()), key=lambda g: (g < 0, g))
                data = [v[groups == g] for g in keys]
                cols = [t.muted if g < 0 else pal[g % len(pal)] for g in keys]
                labels = ["other" if g < 0 else f"group {g + 1}" for g in keys]
                ax.hist(data, bins=bins, color=cols, stacked=True, label=labels)
                ax.legend(fontsize=10)
            ax.axvline(d["medoid_value"], color=t.text, ls=":", lw=1.3)
            ax.set_xlabel(f"ln P of {name}")
            ax.set_ylabel("runs")

            def hover(ev):
                k = int(np.clip(np.searchsorted(bins, ev.xdata) - 1, 0, len(bins) - 2))
                m = (v >= bins[k]) & (v < bins[k + 1])
                return f"ln P {bins[k]:.2f}–{bins[k + 1]:.2f}\n{int(m.sum())} runs", None
            return hover
        self.r_dist.draw(build_dist)

        cres, crow = np.array(d["correlation_residues"]), arr(d["correlation_row"])

        def build_corr(fig, t):
            ax = fig.add_subplot(111)
            fig.subplots_adjust(left=0.1, right=0.98, top=0.95, bottom=0.18)
            lo, mid, hi = t.diverging
            cols = [hi if x >= 0 else lo for x in np.nan_to_num(crow)]
            ax.bar(cres, np.nan_to_num(crow), width=0.85, color=cols)
            ax.axhline(0, color=t.axis, lw=1)
            for yv in (-0.5, 0.5):
                ax.axhline(yv, color=t.muted, lw=0.8, ls=":")
            ax.axvline(r, color=t.warm, lw=1.4)
            for m in d["block_mates"]:
                ax.axvspan(m - 0.5, m + 0.5, color=t.grid, lw=0, zorder=0)
            ax.set_ylim(-1.05, 1.05)
            ax.set_xlabel("Residue")
            ax.set_ylabel(f"r with {name}")

            def hover(ev):
                k = nearest(list(cres), ev.xdata)
                val = crow[k]
                return (f"{self._aa(int(cres[k]))} ↔ {name}\nr = {'—' if val != val else f'{val:.2f}'}\n"
                        "tap: open this pair"), int(cres[k])
            return hover
        self.r_corr.draw(build_corr)

        def build_cost(fig, t):
            ax = fig.add_subplot(111)
            fig.subplots_adjust(left=0.12, right=0.98, top=0.95, bottom=0.18)
            ax.scatter(v, cost, s=12, c=colours(t), lw=0, alpha=0.85)
            for m in modes:
                ax.axvspan(m["q25"], m["q75"], color=t.grid, lw=0, zorder=0)
            ax.axvline(d["medoid_value"], color=t.text, ls=":", lw=1.3)
            ax.set_yscale("symlog", linthresh=1)
            ax.set_ylim(bottom=0)
            ax.set_xlabel(f"ln P of {name}")
            ax.set_ylabel("cost above best (%)")

            def hover(ev):
                dd = (v - ev.xdata) ** 2 + ((np.log1p(np.abs(cost)) - math.log1p(abs(ev.ydata))) * 3) ** 2
                if not np.isfinite(dd).any():
                    return None
                k = int(np.nanargmin(dd))
                g = None if groups is None else int(groups[k])
                return (f"{stems[k]}\nln P {v[k]:.2f}\ncost +{cost[k]:.2f} %"
                        + ("" if g is None else f"\n{'other' if g < 0 else f'group {g + 1}'}")), None
            return hover
        self.r_cost.draw(build_cost)

        u = getattr(self, "res_uptake", None)
        if u:
            n = len(u["peptides"])
            ncol = 3 if n > 2 else n
            nrow = math.ceil(n / ncol)
            self.r_uptake.set_height(max(280, 260 * nrow))
            _safe_update(self.r_uptake.canvas_box)
            log = self.ctx.state.display.log_time

            def build_up(fig, t):
                amap = draw_uptake(fig, u, list(range(n)), t, log=log, cols=ncol, curves=False, font=0.95)
                h = max(fig.get_figheight() * fig.dpi, 1)
                fig.subplots_adjust(left=0.08, right=0.99, top=1 - 70 / h, bottom=55 / h, hspace=0.8, wspace=0.25)
                return uptake_hover(u, amap, False)
            self.r_uptake.draw(build_up)

    def _pick_corr_bar(self, x, y, ax):
        d = self.res
        if not d:
            return
        cres = d["correlation_residues"]
        k = nearest(cres, x)
        other = int(cres[k])
        if other == d["residue"]:
            return
        self.select_pair(d["residue"], other)
