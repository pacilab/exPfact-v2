"""
DIVE resolution section: why each residue is, or is not, determined.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    The Residues tab says which residues the ensemble determines; this tab
    says why the others are not, from DIVE/backend/core/resolvability.py.

    * Window and causes. For every fitted residue, the ln P range its
      labelling times can measure (from its own intrinsic rate: below it the
      residue is >= 95% exchanged by the first time point, above it <= 5%
      exchanged by the last), its groups (filled inside the range, open
      outside), the multi-residue resolution blocks (shaded), the pairs of
      residues in different blocks whose states are a rate swap (arcs), and
      underneath a map of the cause(s) found for each residue.
    * Local against ensemble. The residue correlations a single fit
      predicts from its local information (Fisher, at the middle run)
      against those the runs show, with the Mantel test of the two.
    * Tables of residues, blocks and linked pairs, with every number behind
      a statement.
"""

from __future__ import annotations

import math

import flet as ft
import numpy as np
from matplotlib.patches import Arc, Rectangle

from ui.dive import api
from ui.dive.chart import Chart
from ui.dive.common import loading_line
from ui.dive.ensemble import _Section, _unfitted_spans
from ui.dive.tokens import CLASS_LABEL, basis_phrase, fmt, pct
from ui.dive.widgets import DataTable, b, legend_key, notice, panel, s, tile, tiles, verdict
from ui.widgets import _safe_update

CAUSES = ("block", "swap", "window", "back-exchange", "confounded", "weak", "unprotected", "linked", "unexplained")
CAUSE_LABEL = {"block": "rates reassigned in a block", "swap": "rate swap across blocks",
               "window": "outside the labelling window", "back-exchange": "label lost to back-exchange",
               "confounded": "confounded with neighbours", "weak": "weak signal",
               "unprotected": "unprotected (P ≈ 1)", "linked": "linked group choice", "unexplained": "unexplained"}
MECHANISMS = set(CAUSES) - {"linked", "unexplained"}


def _cause_colour(t, c):
    """Neutral ink: the row says which cause it is, and the class colours above keep their meaning."""
    if c == "unexplained":
        return t.inactive
    if c == "linked":
        return t.muted
    return t.text2


def _v(x, default):
    return default if x is None else x


class ResolutionSection(_Section):
    def __init__(self, view):
        super().__init__(view)
        self.d = None
        self.window = Chart(self.ctx, height=560, residue_axis=True, name=f"{self.ds.label}_resolution")
        self.local = Chart(self.ctx, height=380, name=f"{self.ds.label}_local_vs_ensemble")
        self.body = ft.Column([loading_line("Testing why each residue is or is not determined…")], spacing=14)
        self.control = self.body
        self.task(self._load)
        self.ctx.state.on("theme", self._redraw)

    def on_error(self, msg):
        self.body.controls = [notice(msg, "error")]
        _safe_update(self.body)

    async def _load(self, gen):
        d = await api.ensemble_resolvability(self.ds.id, self.ctx.state.keep_p, self.data["runs"])
        if gen != self._gen:
            return
        self.d = d
        self._render()

    def _redraw(self):
        if self.d:
            self._draw_window()
            self._draw_local()

    # ── layout ──
    def _render(self):
        d = self.d
        cc, n_und = d["cause_counts"], d["n_undetermined"]
        rows = [r for r in d["residues"] if "causes" in r]
        und = [r for r in rows if r["class"] != "determined"]
        explained = sum(1 for r in und if set(r["causes"]) & MECHANISMS)
        m = d["mantel"]
        bp = basis_phrase(self.data["runs"], self.data["n_basis"])
        out = [verdict([
            b(f"{explained} of {n_und} "), s("residues the data do not determine have a physical cause: "),
            b(cc["block"]), s(" trade rates inside a resolution block, "), b(cc["swap"]),
            s(" swap rates with a residue in another block, "), b(cc["window"]),
            s(" have a group outside the labelling window, "), b(cc["back-exchange"]),
            s(" lose their label to back-exchange. "), b(cc["unexplained"]), s(" remain unexplained.")])]
        out.append(tiles(
            tile("Not determined", str(n_und), f"of {len(rows)} fitted residues", help="resolution.tile_und"),
            tile("With a cause", str(explained), "block, swap, window, back-exchange, local, unprotected",
                 help="resolution.tile_cause"),
            tile("Blocks reassigned", str(sum(any(c["reassignment"] for c in bl["comparisons"]) for bl in d["blocks"])),
                 f"of {len(d['blocks'])} multi-residue blocks", help="resolution.tile_blocks"),
            tile("Swap pairs", str(sum(p["swap"] for p in d["pairs"])), f"of {len(d['pairs'])} linked pairs",
                 help="resolution.tile_swaps"),
            tile("Local ↔ ensemble", fmt(m.get("r")), f"Mantel r, p = {fmt(m.get('p'), 3)}",
                 help="resolution.tile_mantel")))
        out.append(panel("Measurable range, groups and causes", [
            self.window.control,
            legend_key([(self.ctx.tokens.classes[k], CLASS_LABEL[k]) for k in ("determined", "split", "pinned")]
                       + [(self.ctx.tokens.warm, "rate swap (arc)")])],
            description=(f"Top: for each residue, the ln P range its labelling times can measure (bar; below it the "
                         "residue is ≥ 95% exchanged by the first time point, above it ≤ 5% exchanged by the last; it "
                         "moves with the residue's intrinsic rate), and its groups from "
                         f"{bp} (size = share; filled inside the range, open outside). Shaded spans are resolution "
                         "blocks of several residues; arcs join residues in different blocks whose states are the same "
                         "two rates swapped. Bottom: the cause(s) found for each residue the runs do not determine."),
            help="resolution.window"))
        out.append(panel("What a single fit predicts against what the runs show", [self.local.control],
                         description=("Every pair of residues: its correlation predicted from the local information "
                                      "of the middle run (Fisher, J^T J / σ²) against the correlation across the runs. "
                                      "Points far from the diagonal are coupling a single fit cannot see: discrete "
                                      "swaps and alternative minima. Highlighted: pairs the runs anticorrelate "
                                      "(r ≤ −0.5) and swap pairs."), help="resolution.local"))
        out.append(panel("Residues", [DataTable(
            self.ctx.app,
            [("res", "Residue", None), ("cls", "Class", None), ("causes", "Causes", None), ("block", "Block", None),
             ("groups", "Groups (ln P, share, window)", None), ("win", "Measurable ln P", None),
             ("se", "Local SE", None), ("own", "Own SE", None), ("surv", "Label kept", None), ("swap", "Swaps with", None),
             ("pep", "Peptides", None)],
            [{"res": f"{r['aa']}{r['residue']}", "cls": CLASS_LABEL.get(r["class"], r["class"]),
              "causes": ", ".join(r["causes"]) or "—",
              "block": "–".join(map(str, (r["block_residues"][0], r["block_residues"][-1])))
              if len(r["block_residues"]) > 1 else "own",
              "groups": " · ".join(f"{g['centre']:.1f} ({g['share'] * 100:.0f}%{'' if g['side'] == 'inside' else ', ' + g['side']})"
                                   for g in r["groups"]),
              "win": f"{fmt(r['window'][0], 1)} – {fmt(r['window'][1], 1)}",
              "se": self._se(r["local_se"]), "own": self._se(r["own_se"]), "surv": pct(r["survival"]),
              "swap": " ".join(map(str, r["swapped_with"])) or "—", "pep": r["n_reporting"]} for r in rows],
            height=380, export_name="resolution_residues").control],
            description="Local SE: the residue's standard error at the middle run with every other residue free; own "
                        "SE: with every other residue known. Label kept: the largest share of its deuterium that "
                        "survives back-exchange in any reporting peptide.", help="resolution.table_res"))
        out.append(panel("Resolution blocks", [DataTable(
            self.ctx.app,
            [("res", "Residues", None), ("kept", "Label kept", None), ("ratio", "Total / members", 2),
             ("states", "Reassigned states", None)],
            [{"res": " ".join(f"{a}{r}" for a, r in zip(bl["aa"], bl["residues"])),
              "kept": " ".join(pct(v) for v in bl["survival"]), "ratio": bl["trade_ratio"],
              "states": "; ".join(f"{'/'.join(map(str, c['moved']))} ({pct(c['share'])}, set gap {c['set_gap']:.1f})"
                                  for c in bl["comparisons"] if c["reassignment"]) or "—"}
             for bl in d["blocks"]], height=260, export_name="resolution_blocks").control],
            description="Total / members: spread of the block's visible uptake across runs relative to its members' "
                        "independent spreads (≤ 0.5: they trade uptake). Reassigned states: joint states that move "
                        "residues by ≥ 1 ln unit while the sorted rates stay within 1.",
            help="resolution.table_blocks"))
        if d["pairs"]:
            out.append(panel("Linked pairs in different blocks", [DataTable(
                self.ctx.app,
                [("pair", "Pair", None), ("v", "Cramér's V", 2), ("shared", "Shared peptides", None),
                 ("sep", "Separating peptides", None), ("swap", "Swap", None)],
                [{"pair": f"{p['res_a']} ↔ {p['res_b']}", "v": p["cramers_v"], "shared": p["shared_peptides"],
                  "sep": p["separating_peptides"], "swap": p["swap"]} for p in d["pairs"]],
                height=260, export_name="resolution_pairs").control],
                description="Split residues whose group choices are linked (Coupling tab). Separating peptides report "
                            "one of the two but not the other; a swap means the states are the same two rates "
                            "exchanged between them.", help="resolution.table_pairs"))
        self.body.controls = out
        _safe_update(self.body)
        self._draw_window()
        self._draw_local()

    def _se(self, v):
        """A standard error wider than the whole ln P range means the data do not bound the residue locally."""
        span = self.d["bounds"][1] - self.d["bounds"][0]
        return "—" if v is None else (f"> {span:.0f}" if v > span else f"{v:.2f}")

    # ── charts ──
    def _draw_window(self):
        d = self.d
        rows = [r for r in d["residues"] if "causes" in r]
        lb, ub = d["bounds"]
        swaps = [p for p in d["pairs"] if p["swap"]]
        table = self.data["table"]

        def build(fig, t):
            gs = fig.add_gridspec(2, 1, height_ratios=[3.2, 1.6], hspace=0.06)
            ax = fig.add_subplot(gs[0])
            axc = fig.add_subplot(gs[1], sharex=ax)
            fig.subplots_adjust(left=0.21, right=0.985, top=0.97, bottom=0.08)
            _unfitted_spans(ax, self.data, t)
            for bl in d["blocks"]:
                for a_ in (ax, axc):
                    a_.axvspan(bl["residues"][0] - 0.5, bl["residues"][-1] + 0.5, color=t.grid, lw=0, zorder=0)
            for r in rows:
                x = r["residue"]
                lo = max(_v(r["window"][0], lb - 1), lb)
                hi = min(_v(r["window"][1], ub + 1), ub)
                ax.add_patch(Rectangle((x - 0.32, lo), 0.64, hi - lo, facecolor=t.accent, alpha=0.16,
                                       edgecolor="none", zorder=1))
                col = t.classes.get(r["class"], t.inactive)
                for g in r["groups"]:
                    inside = g["side"] == "inside"
                    ax.scatter([x], [g["centre"]], s=(5 + 14 * math.sqrt(g["share"])) ** 2 / 2.2,
                               facecolors=col if inside else "none", edgecolors=col if not inside else t.text,
                               linewidths=1.6 if not inside else 0.6, zorder=3)
            top = ub + 0.6
            for p in swaps:
                w = p["res_b"] - p["res_a"]
                ax.add_patch(Arc(((p["res_a"] + p["res_b"]) / 2, top), w, 0.9 + 0.35 * w, theta1=0, theta2=180,
                                 color=t.warm, lw=1.5, zorder=4))
            ax.set_ylim(lb - 0.8, top + 2.2)
            ax.set_ylabel("ln P")
            ax.tick_params(labelbottom=False)
            ax.grid(axis="y", color=t.grid, lw=0.6)
            ax.grid(axis="x", visible=False)
            for k, c in enumerate(CAUSES):
                for r in rows:
                    if c in r["causes"]:
                        axc.add_patch(Rectangle((r["residue"] - 0.42, k - 0.38), 0.84, 0.76,
                                                facecolor=_cause_colour(t, c), edgecolor="none", zorder=2))
            axc.set_ylim(len(CAUSES) - 0.5, -0.5)
            axc.set_yticks(range(len(CAUSES)))
            axc.set_yticklabels([CAUSE_LABEL[c] for c in CAUSES], fontsize=9)
            axc.set_xlim(0.5, len(table) + 0.5)
            axc.set_xlabel("Residue")
            axc.grid(False)
            byres = {r["residue"]: r for r in rows}

            def hover(ev):
                if ev.inaxes not in (ax, axc) or ev.xdata is None:
                    return None
                x = int(round(ev.xdata))
                r = byres.get(x)
                if r is None:
                    return None
                lines = [f"{r['aa']}{x} · {CLASS_LABEL.get(r['class'], r['class'])}",
                         f"measurable ln P {fmt(r['window'][0], 1)} – {fmt(r['window'][1], 1)}",
                         " · ".join(f"{g['centre']:.1f} ({g['share'] * 100:.0f}%, {g['side']})" for g in r["groups"])]
                if r["causes"]:
                    lines.append("cause: " + ", ".join(CAUSE_LABEL[c] for c in r["causes"]))
                if r["swapped_with"]:
                    lines.append("swaps rates with " + ", ".join(map(str, r["swapped_with"])))
                if len(r["block_residues"]) > 1:
                    lines.append(f"block {r['block_residues'][0]}–{r['block_residues'][-1]}")
                return "\n".join(lines), x
            return hover
        self.window.draw(build)

    def _draw_local(self):
        m = self.d["mantel"]
        loc = np.array([[np.nan if v is None else v for v in row] for row in m["local_corr"]], float)
        ens = np.array([[np.nan if v is None else v for v in row] for row in m["ensemble_corr"]], float)
        res = list(m["residues"])
        iu = np.triu_indices(len(res), 1)
        x, y = loc[iu], ens[iu]
        ok = np.isfinite(x) & np.isfinite(y)
        swap = {(p["res_a"], p["res_b"]) for p in self.d["pairs"] if p["swap"]}
        is_swap = np.array([(res[i], res[j]) in swap for i, j in zip(*iu)])
        anti = y <= -0.5

        def build(fig, t):
            ax = fig.add_subplot(111)
            fig.subplots_adjust(left=0.1, right=0.97, top=0.95, bottom=0.14)
            ax.axhline(0, color=t.grid, lw=0.8)
            ax.axvline(0, color=t.grid, lw=0.8)
            ax.plot([-1, 1], [-1, 1], color=t.muted, lw=0.8, ls=":")
            ax.scatter(x[ok], y[ok], s=9, color=t.inactive, alpha=0.6, lw=0, label="pairs of residues")
            sel = ok & anti & ~is_swap
            ax.scatter(x[sel], y[sel], s=40, color=t.accent, edgecolors=t.text, lw=0.5,
                       label="anticorrelated across runs")
            sel = ok & is_swap
            ax.scatter(x[sel], y[sel], s=60, marker="D", color=t.warm, edgecolors=t.text, lw=0.5, label="swap pair")
            ax.set_xlim(-1.05, 1.05)
            ax.set_ylim(-1.05, 1.05)
            ax.set_xlabel("Correlation predicted from one fit's local information")
            ax.set_ylabel("Correlation across the runs")
            ax.text(0.02, 0.97, f"Mantel r = {fmt(m.get('r'))}, p = {fmt(m.get('p'), 3)}", transform=ax.transAxes,
                    va="top", fontsize=10, color=t.text2)
            ax.legend(loc="upper right", fontsize=9, frameon=False)

            def hover(ev):
                if ev.inaxes is not ax or ev.xdata is None:
                    return None
                dd = (x - ev.xdata) ** 2 + (y - ev.ydata) ** 2
                dd[~ok] = np.inf
                k = int(np.argmin(dd))
                if dd[k] > 0.003:
                    return None
                i, j = iu[0][k], iu[1][k]
                return f"{res[i]} ↔ {res[j]}\nlocal r {x[k]:.2f} · runs r {y[k]:.2f}", None
            return hover
        self.local.draw(build)
