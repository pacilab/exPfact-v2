"""
DIVE resolution section: why each residue is, or is not, determined.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    The Residues tab says which residues the ensemble determines; this tab
    says why the others are not, from DIVE/backend/core/resolvability.py.

    * Reasons along the sequence (the paper's Fig. 5a). A class strip (the
      class of every residue, amino acid inside; hatched = not fitted) with
      brackets under it marking resolution blocks; under it, for every
      residue the runs do not determine, one lettered chip per reason,
      coloured by its family, the main reason on top and outlined; and, when
      a reference is loaded, the middle run minus the reference.
    * Tables of residues, blocks and linked pairs, with every number behind
      a statement.
"""

from __future__ import annotations

import math

import flet as ft
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle

from ui.dive import api
from ui.dive.chart import Chart
from ui.dive.common import loading_line
from ui.dive.ensemble import _Section
from ui.dive.tokens import CLASS_LABEL, FITTED, fmt, pct
from ui.dive.widgets import DataTable, b, notice, panel, s, tile, tiles, verdict
from ui.widgets import _safe_update

CAUSES = ("block", "swap", "window", "back-exchange", "unprotected", "linked", "unexplained")
CAUSE_LABEL = {"block": "rates reassigned in a block", "swap": "rate swap across blocks",
               "window": "outside the labelling window", "back-exchange": "label lost to back-exchange",
               "unprotected": "unprotected (P ≈ 1)", "linked": "linked group choice", "unexplained": "unexplained"}
MECHANISMS = set(CAUSES) - {"linked", "unexplained"}
CODE = {"window": "W", "back-exchange": "BX", "block": "B", "swap": "S", "linked": "L", "unprotected": "U",
        "unexplained": "?"}
# family colours: distinct from the class colours of every palette (cb, tol, classic) and readable in both themes
FAMILY_COLOUR = {"out_of_reach": "#8c510a", "entangled": "#01665e", "real": "#000000", "unexplained": "#8f8f8f"}
FAMILY_LABEL = {"out_of_reach": "out of reach", "entangled": "entangled with other residues",
                "real": "real result", "unexplained": "unexplained"}
TEXT_MAX = 80        # residues: above this the cells are too narrow for letters


class ResolutionSection(_Section):
    def __init__(self, view):
        super().__init__(view)
        self.d = None
        self.ref = None
        self.tracks = None
        self.body = ft.Column([loading_line("Testing why each residue is or is not determined…")], spacing=14)
        self.control = self.body
        self.task(self._load)
        self.ctx.state.on("theme", self._redraw)
        self.ctx.state.on("reference", self._reload)   # bound method: held weakly, so old sections drop out

    def _reload(self):
        self.task(self._load)

    def on_error(self, msg):
        self.body.controls = [notice(msg, "error")]
        _safe_update(self.body)

    async def _load(self, gen):
        d = await api.ensemble_resolvability(self.ds.id, self.ctx.state.keep_p, self.data["runs"])
        ref = await self.reference()
        if gen != self._gen:
            return
        self.d, self.ref = d, ref
        self._render()

    def _redraw(self):
        if self.d:
            self._draw_tracks()

    # ── layout ──
    def _render(self):
        d = self.d
        cc, n_und = d["cause_counts"], d["n_undetermined"]
        rows = [r for r in d["residues"] if "causes" in r]
        und = [r for r in rows if r["class"] != "determined"]
        explained = sum(1 for r in und if set(r["causes"]) & MECHANISMS)
        n_stack = max([len(r["causes"]) for r in und] or [1])
        self.tracks = Chart(self.ctx, height=250 + 30 * n_stack + (230 if self.ref else 40), residue_axis=True,
                            name=f"{self.ds.label}_why_not_determined")
        out = [verdict([
            b(f"{explained} of {n_und} "), s("residues the data do not determine have a physical cause: "),
            b(cc["block"]), s(" trade rates inside a resolution block, "), b(cc["swap"]),
            s(" swap rates with a residue in another block, "), b(cc["window"]),
            s(" have a group outside the labelling window, "), b(cc["back-exchange"]),
            s(" lose their label to back-exchange. "), b(cc["unexplained"]), s(" remain unexplained.")])]
        out.append(tiles(
            tile("Not determined", str(n_und), f"of {len(rows)} fitted residues", help="resolution.tile_und"),
            tile("With a cause", str(explained), "block, swap, window, back-exchange, unprotected",
                 help="resolution.tile_cause"),
            tile("Blocks reassigned", str(sum(any(c["reassignment"] for c in bl["comparisons"]) for bl in d["blocks"])),
                 f"of {len(d['blocks'])} multi-residue blocks", help="resolution.tile_blocks"),
            tile("Swap pairs", str(sum(p["swap"] for p in d["pairs"])), f"of {len(d['pairs'])} linked pairs",
                 help="resolution.tile_swaps")))
        out.append(panel("Why each residue is not determined", [self.tracks.control],
            description=("Top: the class of every residue (hatched: not fitted), with brackets marking resolution "
                         "blocks, residues seen by exactly the same peptides. Middle: for every residue the runs do "
                         "not determine, one chip per reason: W labelling window, BX back-exchange, B block, S swap, "
                         "L linked, U unprotected, ? unexplained; the colour gives the family and the outlined chip "
                         "on top is the main reason. "
                         + ("Bottom: the middle run minus the reference (grey band: ±1 ln P)." if self.ref else
                            "Load a reference (e.g. NMR) in the Reference section to add the middle run minus the "
                            "reference underneath.")),
            help="resolution.tracks"))
        out.append(panel("Residues", [DataTable(
            self.ctx.app,
            [("res", "Residue", None), ("cls", "Class", None), ("causes", "Causes", None), ("block", "Block", None),
             ("groups", "Groups (ln P, share, window)", None), ("win", "Measurable ln P", None),
             ("surv", "Label kept", None), ("swap", "Swaps with", None),
             ("pep", "Peptides", None)],
            [{"res": f"{r['aa']}{r['residue']}", "cls": CLASS_LABEL.get(r["class"], r["class"]),
              "causes": ", ".join(r["causes"]) or "—",
              "block": "–".join(map(str, (r["block_residues"][0], r["block_residues"][-1])))
              if len(r["block_residues"]) > 1 else "own",
              "groups": " · ".join(f"{g['centre']:.1f} ({g['share'] * 100:.0f}%{'' if g['side'] == 'inside' else ', ' + g['side']})"
                                   for g in r["groups"]),
              "win": f"{fmt(r['window'][0], 1)} – {fmt(r['window'][1], 1)}",
              "surv": pct(r["survival"]),
              "swap": " ".join(map(str, r["swapped_with"])) or "—", "pep": r["n_reporting"]} for r in rows],
            height=380, export_name="resolution_residues").control],
            description="Measurable ln P: below it the residue is ≥ 95% exchanged by its first time point, above it "
                        "≤ 5% exchanged by its last. Label kept: the largest share of its deuterium that survives "
                        "back-exchange in any reporting peptide.", help="resolution.table_res"))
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
        self._draw_tracks()

    # ── chart ──
    def _draw_tracks(self):
        """Class strip with resolution blocks, the reasons of every residue not determined, and (with a
        reference) the middle run minus the reference. The paper's Fig. 5a is this chart."""
        d, table = self.d, self.data["table"]
        ref, ref_label = getattr(self, "ref", None), getattr(self, "ref_label", "reference")
        family = d["families"]
        n = len(table)
        rows = {r["residue"]: r for r in d["residues"] if "causes" in r}
        reasons = {x: [r["main_cause"]] + [c for c in r["causes"] if c != r["main_cause"]]
                   for x, r in rows.items() if r.get("main_cause")}
        diff = [None] * n
        for i, row in enumerate(table):
            v = ref[i] if ref and i < len(ref) else None
            if row["class"] in FITTED and row.get("medoid") is not None and v is not None and v == v:
                diff[i] = row["medoid"] - v
        has_diff = any(v is not None for v in diff)
        n_stack = max([len(v) for v in reasons.values()] or [1])
        letters = n <= TEXT_MAX

        def build(fig, t):
            hr = [0.75, 0.3 * n_stack] + ([2.0] if has_diff else [])
            gs = fig.add_gridspec(len(hr), 1, height_ratios=hr, hspace=0.12)
            axs = [fig.add_subplot(gs[i]) for i in range(len(hr))]
            ax1, ax2 = axs[0], axs[1]
            for ax in axs:
                ax.set_xlim(0.5, n + 0.5)
            # 1 class strip + resolution blocks
            for row in table:
                r, c = row["residue"], row["class"]
                fitted = c in FITTED
                ax1.add_patch(Rectangle((r - 0.5, 0), 1, 1, facecolor=t.classes[c] if fitted else t.surface_raised,
                                        edgecolor=t.surface_raised if fitted else t.muted, lw=0.6,
                                        hatch=None if fitted else "////"))
                if letters and row.get("aa"):
                    ax1.text(r, 0.5, row["aa"], ha="center", va="center", fontsize=6.5,
                             color="white" if fitted else t.text)
            for bl in d["blocks"]:
                b0, b1 = bl["residues"][0], bl["residues"][-1]
                ax1.plot([b0 - 0.4, b0 - 0.4, b1 + 0.4, b1 + 0.4], [-0.08, -0.3, -0.3, -0.08],
                         color=t.text, lw=0.8, clip_on=False)
            ax1.set_ylim(-0.4, 1)
            ax1.axis("off")
            ax1.text(0.2, 0.5, "class", ha="right", va="center", fontsize=7, color=t.text2)
            # 2 reasons: one chip per reason, main reason on top and outlined
            for r, rs in reasons.items():
                for k, c in enumerate(rs):
                    ax2.add_patch(Rectangle((r - 0.42, -k - 0.9), 0.84, 0.8,
                                            facecolor=FAMILY_COLOUR[family[c]],
                                            edgecolor=t.text if k == 0 else "none", lw=0.7))
                    if letters:
                        ax2.text(r, -k - 0.5, CODE[c], ha="center", va="center", color="white", fontweight="bold",
                                 fontsize=4.2 if len(CODE[c]) > 1 else 5.2)
            ax2.set_ylim(-n_stack - 0.05, 0.05)
            ax2.text(0.2, -0.5, "reasons", ha="right", va="center", fontsize=7, color=t.text2)
            if has_diff:
                ax2.axis("off")
            else:                       # the reasons row carries the residue axis
                ax2.set_yticks([])
                ax2.spines[["left", "right", "top"]].set_visible(False)
                ax2.grid(False)
                ax2.set_xlabel("residue")
            # 3 middle run - reference
            if has_diff:
                ax3 = axs[2]
                x = [i + 1 for i, v in enumerate(diff) if v is not None]
                y = [v for v in diff if v is not None]
                ax3.axhspan(-1, 1, color=t.surface_sunken, zorder=0)
                ax3.bar(x, y, width=0.75, color=t.text2)
                ax3.plot(x, y, "o", ms=2.8, color=t.text, zorder=3)
                ax3.axhline(0, color=t.axis, lw=0.6)
                lim = max(2.0, max(abs(v) for v in y) * 1.1)
                ax3.set_ylim(-lim, lim)
                ax3.set_ylabel(f"middle run $-$ {ref_label}\n($\\ln P$)", fontsize=7)
                ax3.set_xlabel("residue")
                ax3.spines[["top", "right"]].set_visible(False)
                ax3.tick_params(labelsize=7)
                ax3.xaxis.label.set_size(8)
            # legend under the plot
            present = {row["class"] for row in table}
            handles = [Patch(color=t.classes[c], label=CLASS_LABEL[c]) for c in FITTED if c in present]
            handles += [Patch(facecolor=t.surface_raised, edgecolor=t.muted, hatch="////", label="not fitted"),
                        Line2D([], [], color=t.text, lw=0.8, label="resolution block")]
            used = {c for rs in reasons.values() for c in rs}
            for f, col in FAMILY_COLOUR.items():
                codes = ", ".join(f"{CODE[c]} {c}" for c in CODE if family[c] == f and c in used)
                if codes:
                    handles.append(Patch(color=col, label=f"{FAMILY_LABEL[f]}: {codes}"))
            if has_diff:
                handles += [Line2D([], [], ls="", marker="o", ms=3, color=t.text, label=f"residue with {ref_label} value"),
                            Patch(color=t.surface_sunken, label=f"within $\\pm$1 $\\ln P$ of {ref_label}")]
            fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.09, 0.01), ncol=2, fontsize=9,
                       frameon=False, borderaxespad=0, handlelength=1.6, columnspacing=1.5)
            h_in = fig.get_figheight()
            legend_in = 0.21 * math.ceil(len(handles) / 2) + 0.1
            fig.subplots_adjust(left=0.09, right=0.99, top=1 - 0.12 / h_in,
                                bottom=min(0.7, (legend_in + 0.5) / h_in))

            def hover(ev):
                if ev.xdata is None:
                    return None
                x = int(round(ev.xdata))
                if not 1 <= x <= n:
                    return None
                row, r = table[x - 1], rows.get(x)
                lines = [f"{row.get('aa') or ''}{x} · {CLASS_LABEL.get(row['class'], row['class'])}"]
                if r:
                    lines.append(f"measurable ln P {fmt(r['window'][0], 1)} – {fmt(r['window'][1], 1)}")
                    lines.append(" · ".join(f"{g['centre']:.1f} ({g['share'] * 100:.0f}%, {g['side']})"
                                            for g in r["groups"]))
                    if x in reasons:
                        lines.append("reasons: " + ", ".join(CAUSE_LABEL[c] for c in reasons[x]))
                    if r["swapped_with"]:
                        lines.append("swaps rates with " + ", ".join(map(str, r["swapped_with"])))
                    if len(r["block_residues"]) > 1:
                        lines.append(f"block {r['block_residues'][0]}–{r['block_residues'][-1]}")
                if diff[x - 1] is not None:
                    lines.append(f"middle run − {ref_label}: {diff[x - 1]:+.2f} ln P")
                return "\n".join(lines), x
            return hover
        self.tracks.draw(build)
