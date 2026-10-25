"""
DIVE replicate-ensemble view.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    The ensemble sections of the Results view (ui/dive/results.py), from the
    web app's EnsembleView: summary (tiles, verdict, which profile to report,
    cost landscape), residues (class map with the group table, density map),
    reproducibility (whole-profile structure vs null, split-half test) and a
    reference comparison. Coupling and Clusters live in their own modules. Groups/classes/middle run/median/mean are always computed from
    every replicate (all runs).
"""

from __future__ import annotations

import asyncio
import math
import time

import flet as ft
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

from services.progress import estimate_remaining, format_eta
from ui.dive import api
from ui.dive.chart import Chart, arr, nearest, rgba
from ui.dive.common import loading_line
from ui.dive.tokens import CLASS_LABEL, FITTED, basis_phrase, fmt, ink_on, pct, signed_pct
from ui.dive.widgets import (DataTable, b, legend_key, mono, notice, panel, s, save_bytes, tile, tiles,
                             verdict)
from ui.theme import C
from ui.widgets import FileField, Select, Toggle, _safe_update



def _mask_free(data, values):
    return [v if data["classes"][i] not in ("uncovered", "non_exchangeable") else None for i, v in enumerate(values)]


def _mask_fitted(data, values):
    return [v if data["classes"][i] in FITTED else None for i, v in enumerate(values)]


# profiles built from the "indistinguishable runs" subset; the Flet app always uses all runs
# backend candidates the app does not show: subset profiles, and medians (the user dropped the median)
_HIDDEN_ESTIMATORS = ("mean_kept", "median_kept", "median_all", "median_pfact")
# fixed averages replaced in "Which profile to report" by the average of the runs chosen in the profile panel
_FIXED_AVERAGES = ("mean_all", "average_pfact")


def _estimators(data, drop=()):
    """Profiles to show, with the backend's "medoid" labels renamed: outside Clusters it is the middle run."""
    return [{**e, "label": middle_run_text(e["label"]), "note": middle_run_text(e.get("note") or "")}
            for e in data["estimators"] if e["key"] not in _HIDDEN_ESTIMATORS + tuple(drop)]


def _is_kint_note(text: str) -> bool:
    return "kint reference" in text


def middle_run_text(text: str) -> str:
    import re
    text = re.sub(r"\b[Mm]edoid of all runs\b", "Middle run", text)
    text = re.sub(r"\bMedoid\b", "Middle run", text)
    return re.sub(r"\bmedoid\b", "middle run", text)


def _est(data, key):
    return next((e for e in data["estimators"] if e["key"] == key), None)


def _seq_cmap(t):
    return LinearSegmentedColormap.from_list("dive_seq", t.sequential)


def _div_cmap(t):
    lo, mid, hi = t.diverging
    return LinearSegmentedColormap.from_list("dive_div", [lo, mid, hi])


def _legend_top(ax, ncol=4):
    h, _ = ax.get_legend_handles_labels()
    if h:
        ax.legend(loc="lower left", bbox_to_anchor=(0, 1.0), ncol=ncol, fontsize=11.5, borderaxespad=0.2)


def _camp_label(m, bounds):
    if m.get("wall") == "lower":
        return f"≤{round(bounds[0])}"
    if m.get("wall") == "upper":
        return f"≥{round(bounds[1])}"
    return f"{m['centre']:.1f}"


def block_ranges(table) -> dict:
    """Resolution block id -> (first residue, last residue, size). A block is a continuous stretch of residues
    reported by exactly the same peptides, so its range names it better than the backend's running number."""
    out = {}
    for r in table:
        b = r.get("block")
        if b is not None:
            lo, hi, n = out.get(b, (r["residue"], r["residue"], 0))
            out[b] = (min(lo, r["residue"]), max(hi, r["residue"]), n + 1)
    return out


def block_label(rng, dash="–") -> str:
    lo, hi, _ = rng
    return str(lo) if lo == hi else f"{lo}{dash}{hi}"


BOUND_TOL = 0.05     # as the backend: ln P within this of a bound counts as on the bound
CSV_CLASS = {"determined": "Determined", "split": "Split", "pinned": "Pinned", "broad": "Undetermined",
             "uncovered": "Not fitted", "non_exchangeable": "Not fitted"}


def group_table_csv(data: dict) -> bytes:
    """The group table as a CSV a person can read: one row per residue, groups biggest first, a "Report" column
    saying what to report, ln P to 2 decimals, percentages as whole numbers, and short notes where it matters."""
    import csv
    import io
    table, (lb, ub) = data["table"], data["bounds"]
    ranges = block_ranges(table)
    best_est = _est(data, "best")
    best_prof = best_est["profile"] if best_est else []
    best_run = data.get("best_run")
    n_groups = max([len(r.get("modes") or []) for r in table] + [1])

    def f2(v):
        return "" if v is None else f"{v:.2f}"

    def p0(v):
        return "" if v is None else f"{v * 100:.0f}"

    head = ["Residue", "Class", "Report", "Groups"]
    for k in range(1, n_groups + 1):
        head += [f"Group {k} lnP", f"Group {k} runs %", f"Group {k} IQR"]
    head += ["Other runs %", "Agreement %", "Middle run lnP", "Middle run group", "Best run lnP", "Best run group",
             "Reporting peptides", "Block", "Block size", "Note"]
    out = [head]
    for row in table:
        r, aa, cls = row["residue"], row.get("aa") or "", row["class"]
        modes = sorted(row.get("modes") or [], key=lambda m: -m["share"])
        rng = ranges.get(row.get("block")) if row.get("block") is not None else None
        line = [f"{aa}{r}", CSV_CLASS.get(cls, cls)]
        if cls not in FITTED:
            why = "no peptide" if cls == "uncovered" else "proline" if aa == "P" else "N-terminus"
            out.append(line + [f"not fitted ({why})", "0"] + [""] * (3 * n_groups + 6)
                       + [str(row.get("n_peptides") or 0), "", "", ""])
            continue
        if cls == "pinned":
            wall = max((m for m in modes if m.get("wall")), key=lambda m: m["share"])
            bound = f"≤ {lb + BOUND_TOL:.2f}" if wall["wall"] == "lower" else f"≥ {ub - BOUND_TOL:.2f}"
            report = f"{bound} ({wall['share'] * 100:.0f}% of runs)"
        elif cls == "determined":
            report = f2(modes[0]["centre"])
        elif cls == "split":
            report = " or ".join(f"{m['centre']:.2f} ({m['share'] * 100:.0f}%)" for m in modes)
        else:
            report = f"not determined (median {f2(row.get('median'))}, IQR {f2(row.get('q25'))}–{f2(row.get('q75'))})"
        line += [report, str(len(modes))]
        for k in range(n_groups):
            m = modes[k] if k < len(modes) else None
            line += [f2(m["centre"]), p0(m["share"]), f"{m['q25']:.2f}–{m['q75']:.2f}"] if m else ["", "", ""]
        mid_g = next((str(k + 1) for k, m in enumerate(modes) if m.get("holds_medoid")), "other")
        best_g = next((str(k + 1) for k, m in enumerate(modes) if best_run and m.get("best_run") == best_run), "other")
        best_v = best_prof[r - 1] if r - 1 < len(best_prof) else None
        notes = []
        if cls == "pinned":
            notes.append("report as a bound, not a value")
        if len(modes) > 1 and mid_g != best_g:
            notes.append("middle and best run in different groups")
        if (row.get("other") or 0) >= 0.10:
            notes.append(f"{row['other'] * 100:.0f}% of runs in no group")
        if rng and rng[2] > 1:
            notes.append(f"residues {block_label(rng, '-')} share the same peptides: only their combined "
                         "exchange is determined")
        line += [p0(row.get("other")), p0(row.get("agreement")), f2(row.get("medoid")), mid_g, f2(best_v), best_g,
                 str(row.get("n_peptides") or 0), block_label(rng, "-") if rng else "", str(rng[2]) if rng else "",
                 "; ".join(notes)]
        out.append(line)
    buf = io.StringIO()
    csv.writer(buf, lineterminator="\n").writerows(out)
    return buf.getvalue().encode("utf-8")


def _residue_hover(data, extra=None):
    """Hover for residue-axis charts: residue, class, middle run, groups."""
    table = data["table"]

    def hover(ev):
        r = int(round(ev.xdata))
        if not 1 <= r <= len(table):
            return None
        row = table[r - 1]
        lines = [f"{row.get('aa') or ''}{r} · {CLASS_LABEL[row['class']]}"]
        if row.get("medoid") is not None:
            lines.append(f"middle run {row['medoid']:.2f} ln P")
        if len(row.get("modes") or []) > 1:
            lines.append(" · ".join(f"{m['centre']:.1f} ({m['share'] * 100:.0f}%)" for m in row["modes"]))
        if extra:
            lines += extra(r) or []
        return "\n".join(lines), r
    return hover


def _unfitted_spans(ax, data, t):
    for row in data["table"]:
        if row["class"] not in FITTED:
            ax.axvspan(row["residue"] - 0.5, row["residue"] + 0.5, color=t.grid, lw=0, zorder=0)


def _reference_traces(ax, residues, ref, t):
    if not ref:
        return
    y = arr([None if (v is None or v != v) else v for v in ref])
    x = np.array(residues, dtype=float)
    ax.plot(x, y, color=t.text, lw=1.2, ls="--", zorder=6)
    ok = np.isfinite(y)
    ax.scatter(x[ok], y[ok], s=120, color=t.categorical[3], edgecolors=t.text, linewidths=0.8, zorder=7,
               label="reference (NMR)")
    ax.scatter(x[ok], y[ok], s=24, marker="D", color=t.text, zorder=8)


class _Section:
    def __init__(self, view):
        self.view = view
        self.ctx = view.ctx
        self.ds = view.ds
        self.data = view.data
        self._gen = 0

    def task(self, coro_fn, *args):
        self._gen += 1
        self.ctx.app.page.run_task(self._guard, coro_fn, self._gen, *args)

    async def _guard(self, fn, gen, *args):
        if self.view.ds is not self.ds:
            return
        try:
            await fn(gen, *args)
        except Exception as exc:   # every failure stops progress loops and is shown, never swallowed
            if gen != self._gen:
                return   # a newer request owns the progress loop and the panel
            if hasattr(self, "_loading"):
                self._loading = False
            msg = str(exc) if isinstance(exc, api.DiveError) else f"{type(exc).__name__}: {exc}"
            if not isinstance(exc, api.DiveError):
                self.ctx.app.console.write(f"DIVE section failed: {msg}", "err")
            try:
                self.on_error(msg)
            except Exception:
                pass

    def on_error(self, msg):
        self.ctx.app.toast(msg, "error")

    async def reference(self):
        """The reference profile set for this dataset (via the Reference endpoint), or None."""
        st = self.ctx.state
        path = st.references.get(self.ds.id)
        if not path:
            return None
        try:
            r = await api.ensemble_reference(self.ds.id, st.keep_p, path, self.data["runs"])
        except api.DiveError:
            return None
        return r["reference"]


# ════════════════════════════════════════════════════════════════════════════
# Summary
# ════════════════════════════════════════════════════════════════════════════

class SummarySection(_Section):
    PARTS = ("tiles", "verdict", "profile", "which", "cost")

    def __init__(self, view, parts=PARTS):
        """*parts*: which blocks to show (the Results view splits them over Overview and Fit quality)."""
        super().__init__(view)
        self.parts = parts
        d = self.data
        counts, cost, spread = d["class_counts"], d["cost"], d["spread"]
        med, mean_all = _est(d, "medoid"), _est(d, "mean_all")
        multi = sum(1 for r in d["table"] if len(r.get("modes") or []) > 1)
        self.show_best = Toggle("show best run", True, on_change=lambda v: self._rep())
        self.rep = Chart(self.ctx, height=400, residue_axis=True, name=f"{self.ds.label}_representative_profile")
        self.average = None            # the scored average of the runs chosen in the profile panel
        self.est = Chart(self.ctx, height=60 + 34 * (1 + len([e for e in _estimators(d, _FIXED_AVERAGES)
                                                               if e.get("excess_pct") is not None])),
                         name=f"{self.ds.label}_estimators")
        self.est_table = ft.Column()
        self.rank = Chart(self.ctx, height=300, name=f"{self.ds.label}_cost_rank")
        self.hist = Chart(self.ctx, height=300, name=f"{self.ds.label}_cost_hist")
        st = self.ctx.state
        est_notes = [notice(f"Profiles that are not runs cannot be scored: {d['scorer']['error']}", "warning")] \
            if not d["scorer"]["available"] else []
        est_notes += [notice(n, "info") for n in d["scorer"].get("notes", []) if not _is_kint_note(n)]
        blocks = [
            tiles(tile("Runs", f"{d['n_runs']}", "every replicate is used for the groups, classes and the middle "
                       "run", help="tile_runs"),
                  tile("Determined residues", f"{counts['determined']}",
                       f"{counts['split']} split · {counts['pinned']} pinned · {counts['broad']} undetermined",
                       f"/ {d['n_free']}", help="tile_determined"),
                  tile("Parameters vs predictions", fmt(spread["median_lnp_sd"], 2),
                       f"typical spread of a residue across runs, while predicted uptake varies by only "
                       f"{fmt(spread['median_prediction_sd'], 3)} "
                       f"{'Da' if spread['prediction_unit'] == 'Da' else '(fraction)'}", "ln P", help="tile_spread"),
                  tile("Resolution", str(d["n_blocks"]),
                       f"{d['n_peptides']} peptides; {d['single_residue_blocks']} blocks resolve a single residue",
                       "blocks", help="tile_resolution")),
            verdict([b("One solution, and the ambiguity around it. "), s("The middle run "), mono(d["medoid_run"]),
                     s(" is a real run that fits within "), b(signed_pct(med and med.get("excess_pct"), 2)),
                     s(" of the best ("), mono(d["best_run"]), s("). A per-residue average of all runs fits "
                                                                "worse than "),
                     b(pct(mean_all and mean_all.get("runs_fitting_better"))),
                     s(f" of them ({signed_pct(mean_all and mean_all.get('excess_pct'))}): it is a profile no run "
                       "found.")]
                    + ([s(f" {multi} residues fall into two or more groups the data cannot choose between; they are "
                          "reported with every group and its share.")] if multi else [])),
            panel("Representative profile", [ft.Row([self.show_best.control]), self.rep.control],
                  description=f"The middle run of {basis_phrase(d['runs'], d['n_basis'])} over their spread. Markers are "
                              "coloured by residue class; hover for the groups of a split residue, tap to inspect it.",
                  actions=[ft.OutlinedButton("Middle run .pfact", icon=ft.Icons.DOWNLOAD_OUTLINED, on_click=self._medoid),
                           ft.OutlinedButton("Group table CSV", icon=ft.Icons.DOWNLOAD_OUTLINED,
                                             on_click=self._group_csv)]),
            panel("Which profile to report", est_notes + [self.est.control, self.est_table],
                  description="Every candidate scored the same way — through the forward model, against the same "
                              "data. The highlighted bar is the recommended profile (the middle run), grey bars other "
                              "real runs. The average uses the runs chosen in the protection profile above (All, "
                              "Top N or Top %) and is re-scored when that choice changes.",
                  actions=[ft.OutlinedButton("Middle run .pfact", icon=ft.Icons.DOWNLOAD_OUTLINED,
                                             on_click=self._medoid)], help="which"),
            panel("Cost landscape", [
                verdict([s("A typical residual at the best fit is "),
                         b(f"{fmt(cost['typical_residual_best'], 3)} "
                           f"{'Da' if cost['residual_unit'] == 'Da' else '(fraction)'}"),
                         s(" per point." + (f" The cost distribution has {len(cost['peaks'])} separate peaks — distinct solution "
                              "families worth examining." if len(cost["peaks"]) > 1 else ""))]),
                *([notice(f"{len(cost['skipped'])} replicate(s) had no matching prediction file and were skipped.",
                          "warning")] if cost["skipped"] else []),
                ft.ResponsiveRow([ft.Container(self.rank.control, col={"xs": 12, "lg": 6}),
                                  ft.Container(self.hist.control, col={"xs": 12, "lg": 6})], spacing=14),
            ], description="Every replicate's final cost, re-scored from its own stored prediction"
                           + (f" (reproduces the optimiser's record to {cost['cost_check']:.1e})"
                              if cost.get("cost_check") is not None else "")
                           + ".", help="quality.landscape"),
        ]
        self.control = ft.Column([blk for name, blk in zip(self.PARTS, blocks) if name in parts], spacing=14)
        self._redraw_all()
        st.on("theme", self._redraw_all)
        st.on("avg_selection", self._avg_selection_changed)
        if "which" in parts:
            self.task(self._score_average)

    # ── the average of the chosen runs ──
    def _avg_choice(self):
        """(k, label) of the runs chosen in the protection profile; all runs until it says otherwise."""
        k, label = getattr(self.view, "avg_k", None), getattr(self.view, "avg_label", None)
        n = self.data["n_runs"]
        return (k or n), (label or f"all {n} runs")

    def _avg_selection_changed(self):
        if "which" in self.parts:
            self.task(self._score_average)
        if "cost" in self.parts:
            self._cost()

    async def _score_average(self, gen):
        k, label = self._avg_choice()
        avg = await api.ensemble_average(self.ds.id, self.ctx.state.keep_p, k, f"Average of {label}",
                                         self.data["runs"])
        if gen != self._gen:
            return
        self.average = avg
        self._est()
        self._est_rows_table()

    def _rows(self):
        rows = _estimators(self.data, _FIXED_AVERAGES)
        if self.average:
            at = next((i + 1 for i, r in enumerate(rows) if r["key"] == "best"), len(rows))
            rows = rows[:at] + [self.average] + rows[at:]
        return rows

    def _est_rows_table(self):
        rows, st = self._rows(), self.ctx.state
        self.est_table.controls = [DataTable(
            self.ctx.app, [("label", "Profile", None), ("run", "Run", None), ("cost", "Cost", 4),
                           ("excess", "Above best", 2), ("better", "Runs fitting better", 1),
                           ("rms", "RMS to middle run (ln P)", 2)],
            [{"label": r["label"], "run": r.get("run") or "not a run", "cost": r.get("cost"),
              "excess": r.get("excess_pct"),
              "better": None if r.get("runs_fitting_better") is None else r["runs_fitting_better"] * 100,
              "rms": r.get("rms_to_medoid")} for r in rows],
            caption=(" ".join(f"{r['label']}: {r['note']}" for r in rows) if st.display.show_tables else
                     "Cost is the optimiser's own objective (Σ squared residuals / peptides). Percentages are "
                     "percent."), export_name="estimators").control]
        _safe_update(self.est_table)

    def _redraw_all(self):
        if "profile" in self.parts:
            self._rep()
        if "which" in self.parts:
            self._est()
            self._est_rows_table()
        if "cost" in self.parts:
            self._cost()

    async def _medoid(self, e=None):
        st = self.ctx.state
        data, name = await api.export_medoid(self.ds.id, st.keep_p, self.data["runs"])
        await save_bytes(self.ctx.app, data, name.replace("medoid", "middle_run"))

    async def _group_csv(self, e=None):
        await save_bytes(self.ctx.app, group_table_csv(self.data), f"{self.ds.label}_group_table.csv")

    def _rep(self):
        d = self.data
        x = np.array(d["residues"], dtype=float)
        band = d["band"]
        med, best = _est(d, "medoid"), _est(d, "best")

        def build(fig, t):
            ax = fig.add_subplot(111)
            fig.subplots_adjust(left=0.06, right=0.99, top=0.88, bottom=0.12)
            ax.fill_between(x, arr(_mask_free(d, band["5"])), arr(_mask_free(d, band["95"])), color=rgba(t.band), lw=0,
                            label=f"5th–95th percentile of {basis_phrase(d['runs'], d['n_basis'])}")
            ax.fill_between(x, arr(_mask_free(d, band["25"])), arr(_mask_free(d, band["75"])), color=rgba(t.band_inner),
                            lw=0, label="25th–75th percentile")
            if self.show_best.value:
                ax.plot(x, arr(_mask_free(d, best["profile"])), color=t.muted, lw=1.2, ls=":",
                        label=f"Best run ({d['best_run']})")
            y = arr(_mask_free(d, med["profile"]))
            ax.plot(x, y, color=t.accent, lw=2.4, label=f"Middle run ({d['medoid_run']})", zorder=4)
            ax.scatter(x, y, s=34, c=[t.classes[c] for c in d["classes"]], edgecolors=t.surface_raised,
                       linewidths=1.2, zorder=5)
            ax.set_xlabel("Residue")
            ax.set_ylabel("ln P")
            ax.set_xlim(x.min() - 1, x.max() + 1)
            _legend_top(ax)
            return _residue_hover(d)
        self.rep.draw(build)

    def _est(self):
        scored = [r for r in self._rows() if r.get("excess_pct") is not None]

        def build(fig, t):
            ax = fig.add_subplot(111)
            fig.subplots_adjust(left=0.32, right=0.98, top=0.97, bottom=0.18 if len(scored) > 3 else 0.3)
            ys = np.arange(len(scored))
            vals = [max(r["excess_pct"] or 0, 0.001) for r in scored]
            cols = [t.accent if r["key"] == "medoid" else t.muted if r.get("is_run") else t.warm for r in scored]
            ax.barh(ys, vals, color=cols, height=0.65)
            ax.set_yticks(ys)
            ax.set_yticklabels([r["label"] for r in scored], fontsize=11.5)
            ax.invert_yaxis()
            ax.set_xscale("log")
            ax.set_xlabel("Cost above the best run (%, log scale)")
            ax.grid(axis="y", visible=False)

            def hover(ev):
                i = int(round(ev.ydata))
                if not 0 <= i < len(scored):
                    return None
                r = scored[i]
                return (f"{r['label']}\n{r['excess_pct']:.2f}% above the best run\n"
                        f"{pct(r.get('runs_fitting_better'))} of runs fit better · "
                        f"{'a real run' if r.get('is_run') else 'not a run'}"), None
            return hover
        self.est.draw(build)

    def _cost(self):
        c = self.data["cost"]
        idx = np.arange(1, len(c["cost"]) + 1)
        exc = arr(c["excess_pct"])

        def build_rank(fig, t):
            ax = fig.add_subplot(111)
            fig.subplots_adjust(left=0.12, right=0.97, top=0.86, bottom=0.15)
            ax.scatter(idx, exc, s=12, color=t.accent, label="runs", zorder=3)
            k, label = self._avg_choice()          # the runs the Overview average uses
            k = max(1, min(k, len(exc)))
            ax.axvline(k, color=t.warm, lw=1.4, ls="--")
            ax.text(k, 0.96, f"  Average: {label}\n  (≤{exc[k - 1]:.1f}% above best)", transform=ax.get_xaxis_transform(),
                    va="top", fontsize=11, color=t.warm, ha="left" if k < 0.6 * len(exc) else "right")
            ax.set_xlabel("Rank (best first)")
            ax.set_ylabel("Cost above best (%)")
            _legend_top(ax, 2)

            def hover(ev):
                k = nearest(list(idx), ev.xdata)
                return (f"rank {idx[k]} · {c['stems'][k]}\n{exc[k]:.2f}% above best\n"
                        f"beats the best in {pct(c['p_beat_best'][k])} of resamples"), None
            return hover
        self.rank.draw(build_rank)
        costs = arr(c["cost"])

        def build_hist(fig, t):
            ax = fig.add_subplot(111)
            fig.subplots_adjust(left=0.12, right=0.97, top=0.95, bottom=0.15)
            cnt, edges, _ = ax.hist(costs[np.isfinite(costs)], bins=60, color=t.accent, edgecolor=t.surface_raised,
                                    linewidth=0.5)
            if len(c["peaks"]) > 1:
                for p in c["peaks"]:
                    ax.axvline(p["centre"], color=t.warm, lw=1, ls=":")
            ax.set_xlabel(f"Final cost ({'Da²' if c['residual_unit'] == 'Da' else 'fraction²'})")
            ax.set_ylabel("Runs")

            def hover(ev):
                k = int(np.clip(np.searchsorted(edges, ev.xdata) - 1, 0, len(cnt) - 1))
                return f"cost {edges[k]:.4g}–{edges[k + 1]:.4g}\n{int(cnt[k])} runs", None
            return hover
        self.hist.draw(build_hist)


# ════════════════════════════════════════════════════════════════════════════
# Residues
# ════════════════════════════════════════════════════════════════════════════

class ResiduesSection(_Section):
    def __init__(self, view):
        super().__init__(view)
        d = self.data
        self.ref = None
        self.cmap_box = ft.Column()
        self.density = Chart(self.ctx, height=420, residue_axis=True, name=f"{self.ds.label}_residue_density")
        self.branch = Chart(self.ctx, height=440, residue_axis=True, name=f"{self.ds.label}_branch_profile")
        self.branch_err = ft.Column()
        self.br = None              # branch flows (nodes + paths), loaded with the reference
        self.filter = Select("Show", [("all", "All residues"), ("determined", "Determined"), ("split", "Split"),
                                      ("pinned", "Pinned"), ("broad", "Undetermined"), ("uncovered", "Uncovered")],
                             "all", width=200, on_change=lambda v: self._table())
        self.table_box = ft.Column()
        bp = basis_phrase(d["runs"], d["n_basis"])
        self.show_table = Toggle("show group table", False, on_change=lambda v: self._table_visibility())
        self.table_part = ft.Column([ft.Row([self.filter.control], spacing=10), self.table_box], spacing=10,
                                    visible=False)
        self.control = ft.Column([
            panel("Class map and group table", [self.cmap_box, self.show_table.control, self.table_part],
                  description=f"Every residue as a cell coloured by class, from {bp}. In each cell: the value of every "
                              "group (its middle run's ln P; bold = biggest group), the share of runs in it, and other "
                              "= runs in piles too small to be a group. The reference value, when one is loaded, sits "
                              "beneath. The group table lists the same result row by row: a value with its IQR for "
                              "determined residues, every group with its share for split ones, a bound for pinned "
                              "ones. Hover to trace a residue; tap to inspect it.",
                  actions=[ft.OutlinedButton("Group table CSV", icon=ft.Icons.DOWNLOAD_OUTLINED, on_click=self._csv),
                           ft.PopupMenuButton(
                               content=ft.OutlinedButton("Class map figure", icon=ft.Icons.IMAGE_OUTLINED),
                               tooltip="Save the class map as a publication figure",
                               items=[ft.PopupMenuItem(content=label, on_click=lambda e, f=fmt: self.ctx.app.page.run_task(
                                   self._export_class_map, f))
                                      for fmt, label in (("svg", "SVG (vector)"), ("png", "PNG (600 dpi)"),
                                                         ("pdf", "PDF"))])], help="residues.classmap"),
            panel("Branch profile", [self.branch_err, self.branch.control],
                  description=f"ln P along the sequence as a line that splits where {bp} split. Each dot is a group "
                              "(size = share of runs; ▼/▲ = a group on the lower/upper bound), coloured by class. A "
                              "path from a group at one residue to a group at the next is as wide as the share of runs "
                              "that take it; paths used by fewer than 3 % of runs, and runs in no group, are not "
                              "drawn. Grey bands are residues that are not fitted; a loaded reference shows as "
                              "diamonds. Hover for the groups; tap to inspect.", help="residues.branch"),
            panel("Where the runs put each residue", [self.density.control],
                  description=f"Density of ln P across {bp}, normalised per residue. One bright spot is a determined "
                              "residue; two are two groups (rings, sized by share); a spot at the edge is pinned to a "
                              "bound. The dotted line is the middle run. Tap a column to inspect it.",
                  help="residues.density"),
        ], spacing=14)
        self._class_map()
        self._density()
        self._table()
        self.branch.busy(True)
        self.task(self._load)
        self.ctx.state.on("theme", self._redraw)
        self.ctx.state.on("pinned", self._table)

    def _table_visibility(self):
        self.table_part.visible = self.show_table.value
        _safe_update(self.table_part)

    def _redraw(self):
        self._class_map()
        self._density()
        self._branch()

    async def _csv(self, e=None):
        await save_bytes(self.ctx.app, group_table_csv(self.data), f"{self.ds.label}_group_table.csv")

    async def _export_class_map(self, fmt: str):
        """The class map as a publication figure (white, palette colours, PNG at 600 dpi), like fig20; rendered in
        the export process so the app stays responsive."""
        from ui.dive import render_proc
        from ui.dive.chart import PRINT_DPI
        from ui.dive.tokens import print_tokens
        path = await self.ctx.app.pick("save", title=f"Save class map as {fmt.upper()}",
                                       file_name=f"{self.ds.label}_class_map.{fmt}", exts=[fmt])
        if not path:
            return
        title = f"{self.ds.label}: how well each residue's ln(P) is determined (all {self.data['n_runs']} runs)"
        try:
            await render_proc.run(render_proc.class_map, self.data, print_tokens(), self.ref, title, fmt, path,
                                  PRINT_DPI)
        except OSError as exc:
            self.ctx.app.toast(f"Could not save {path}: {exc}", "error")
            return
        self.ctx.app.saved(path)

    async def _load(self, gen):
        self.ref = await self.reference()
        br = await api.ensemble_branches(self.ds.id, self.ctx.state.keep_p, self.data["runs"])
        if gen != self._gen:
            return
        self.br = br
        self.branch.busy(False)
        self._branch()
        if self.ref:
            self._class_map()

    def on_error(self, msg):
        self.branch.busy(False)
        self.branch_err.controls = [notice(msg, "error")]
        _safe_update(self.branch_err)

    # ── branch profile ──
    def _branch(self):
        if not self.br:
            return
        from ui.dive.residue_figures import draw_branch

        def build(fig, t):
            ax = fig.add_subplot(111)
            fig.subplots_adjust(left=0.05, right=0.99, top=0.84, bottom=0.14)
            draw_branch(ax, self.data, self.br, t, self.ref)
            return _residue_hover(self.data)
        self.branch.draw(build)

    # ── class map ──
    def _class_map(self):
        d, t, st = self.data, self.ctx.tokens, self.ctx.state
        ink = "#071116" if t.mode == "dark" else "#ffffff"
        ref = self.ref
        counts = [(c, sum(1 for r in d["table"] if r["class"] == c)) for c in FITTED]

        def lines(r):
            modes = sorted(r.get("modes") or [], key=lambda m: -m["share"])
            multi = len(modes) > 1 or (r.get("other") or 0) >= 0.005
            out = []
            for k, m in enumerate(modes):
                out.append(((("~" if r["class"] == "broad" else "") + _camp_label(m, d["bounds"])),
                            "main" if k == 0 else "value"))
                if multi:
                    out.append((pct(m["share"]), "share"))
            if (r.get("other") or 0) >= 0.005:
                out.append((f"other {pct(r['other'])}", "share"))
            return out
        max_lines = max([1] + [len(lines(r)) for r in d["table"] if r["class"] in FITTED])
        cells = []
        for r in d["table"]:
            fitted = r["class"] in FITTED
            fg = ink_on(t.classes[r["class"]]) if fitted else ink
            items = [ft.Text(r.get("aa") or "·", size=13, weight=ft.FontWeight.W_700, color=fg if fitted else None)]
            if fitted:
                for text, kind in lines(r):
                    items.append(ft.Text(text, size=11.5 if kind != "share" else 10.5, color=fg, no_wrap=True,
                                         weight=ft.FontWeight.W_700 if kind == "main" else None,
                                         opacity=0.8 if kind == "share" else 1))
            rv = ref[r["residue"] - 1] if ref else None
            cells.append(ft.Column([
                ft.Text(str(r["residue"]) if r["residue"] % 5 == 0 or r["residue"] == 1 else " ", size=12,
                        color=C.ON_SURFACE_VARIANT),
                ft.Container(ft.Column(items, spacing=0, horizontal_alignment=ft.CrossAxisAlignment.CENTER),
                             width=54, height=26 + 16 * max_lines, border_radius=5, padding=ft.Padding.only(top=3),
                             bgcolor=t.classes[r["class"]] if fitted else t.surface_sunken,
                             border=ft.Border.all(2, t.warm) if st.pinned == r["residue"] else None,
                             tooltip=f"{r.get('aa') or ''}{r['residue']} · {CLASS_LABEL[r['class']]}",
                             on_hover=lambda e, rr=r["residue"]: st.set_focus(rr if e.data in (True, "true") else None,
                                                                              "ens-classmap"),
                             on_click=lambda e, rr=r["residue"]: st.set_pinned(rr)),
                ft.Text(f"{rv:.1f}" if rv is not None and rv == rv else " ", size=12, font_family="monospace",
                        color=C.ON_SURFACE_VARIANT),
            ], spacing=1, horizontal_alignment=ft.CrossAxisAlignment.CENTER))
        self.cmap_box.controls = [
            legend_key([(t.classes[c], f"{CLASS_LABEL[c]} {n}") for c, n in counts] + [(t.surface_sunken, "Not fitted")]),
            ft.Row(cells, spacing=2, wrap=True, run_spacing=6),
            ft.Text("Numbers beneath the cells: reference ln P." if ref else
                    "Load a reference (e.g. NMR) in the Reference section to see it beneath each cell.", size=13,
                    color=C.ON_SURFACE_VARIANT)]
        _safe_update(self.cmap_box)

    # ── density ──
    def _density(self):
        d = self.data
        dens = d["density"]
        z = np.array([[np.nan if v is None else v for v in row] for row in dens["z"]], dtype=float)
        med = _est(d, "medoid")

        def build(fig, t):
            ax = fig.add_subplot(111)
            fig.subplots_adjust(left=0.06, right=0.91, top=0.97, bottom=0.12)   # room for the colour bar
            x = np.array(d["residues"], dtype=float)
            edges = np.array(dens["edges"])
            mesh = ax.pcolormesh(np.concatenate([x - 0.5, [x[-1] + 0.5]]), edges, np.ma.masked_invalid(z),
                                 cmap=_seq_cmap(t), vmin=0, vmax=1, shading="flat")
            cb = fig.colorbar(mesh, ax=ax, pad=0.01, fraction=0.03, aspect=25)
            cb.set_label("Relative density (1 = the residue's most common ln P)")
            cb.outline.set_visible(False)
            ax.plot(x, arr(_mask_free(d, med["profile"])), color=t.warm, lw=1.6)
            cx, cy, cs = [], [], []
            for r in d["table"]:
                if len(r.get("modes") or []) >= 2:
                    for m in r["modes"]:
                        cx.append(r["residue"])
                        cy.append(m["centre"])
                        cs.append((6 + 16 * math.sqrt(m["share"])) ** 2 / 2.5)
            ax.scatter(cx, cy, s=cs, facecolors="none", edgecolors=t.text, linewidths=1.2)
            ax.grid(False)
            ax.set_xlabel("Residue")
            ax.set_ylabel("ln P")
            cen = dens["centres"]

            def extra(r):
                if not 1 <= r <= z.shape[1] or ev_y[0] is None:
                    return []
                k = nearest(cen, ev_y[0])
                v = z[k, r - 1]
                return [f"ln P {cen[k]:.1f} · relative density {0 if v != v else v:.2f}"]
            ev_y = [None]
            base = _residue_hover(d, extra)

            def hover(ev):
                ev_y[0] = ev.ydata
                return base(ev)
            return hover
        self.density.draw(build)

    # ── table ──
    def _table(self):
        d, st = self.data, self.ctx.state
        f = self.filter.value
        ranges = block_ranges(d["table"])
        rows = []
        for r in d["table"]:
            if r["class"] == "non_exchangeable" or (f != "all" and r["class"] != f):
                continue
            modes = r.get("modes") or []
            if r["class"] == "pinned":
                report = r.get("bound_statement") or ""
            elif len(modes) > 1:
                report = "  ·  ".join(f"{fmt(m['centre'])} ({pct(m['share'])})"
                                      for m in sorted(modes, key=lambda m: -m["share"]))
            elif len(modes) == 1:
                report = f"{fmt(modes[0]['centre'])}  [{fmt(modes[0]['q25'])}–{fmt(modes[0]['q75'])}]"
            else:
                report = "—"
            rows.append({"residue": f"{r.get('aa') or ''}{r['residue']}", "_residue": r["residue"],
                         "cls": CLASS_LABEL[r["class"]], "report": report,
                         "other": None if r.get("other") is None else r["other"] * 100, "medoid": r.get("medoid"),
                         "iqr": r.get("iqr"), "agreement": None if r.get("agreement") is None else r["agreement"] * 100,
                         "peptides": r.get("n_peptides"),
                         "block": block_label(ranges[r["block"]]) if r.get("block") is not None else "—",
                         "bsize": ranges[r["block"]][2] if r.get("block") is not None else None})
        sel = next((i for i, r in enumerate(rows) if r["_residue"] == st.pinned), None)
        self.table_box.controls = [DataTable(self.ctx.app, [
            ("residue", "Residue", None), ("cls", "Class", None), ("report", "Report (ln P)", None),
            ("medoid", "Middle run", 2), ("iqr", "IQR", 2), ("agreement", "Agreement %", 0), ("other", "Other %", 0),
            ("peptides", "Reporting peptides", None), ("block", "Block (residues)", None), ("bsize", "Block size", None)],
            rows, max_rows=1000, height=420,
            selected=sel, on_row_click=lambda i: st.set_pinned(rows[i]["_residue"]),
            caption="Agreement: share of runs within ±1 ln unit of the main group's value (≥ 70% = determined). Other: "
                    "runs in no group. Blocks: runs of residues seen by exactly the same peptides.",
            export_name="group_table_view").control]
        _safe_update(self.table_box)


# ════════════════════════════════════════════════════════════════════════════
# Coupling
# ════════════════════════════════════════════════════════════════════════════

# ════════════════════════════════════════════════════════════════════════════
# Reproducibility
# ════════════════════════════════════════════════════════════════════════════

class ReproducibilitySection(_Section):
    def __init__(self, view):
        super().__init__(view)
        d = self.data
        self.g = None
        self.result = None
        self.gbox = ft.Column([loading_line()])
        self.gchart = Chart(self.ctx, height=300, name=f"{self.ds.label}_structure_null")
        self.n_splits = Select("Splits", [("10", "10 splits"), ("20", "20 splits"), ("40", "40 splits")], "20",
                               width=150)
        self.run_btn = ft.FilledButton("Run test", icon=ft.Icons.PLAY_ARROW_ROUNDED, on_click=self._run)
        self.sbox = ft.Column([ft.Text("Takes a few seconds: each half gets its own peptide bootstrap, middle run, best run "
                                       "and group table.", size=14, color=C.ON_SURFACE_VARIANT)])
        self.schart = Chart(self.ctx, height=300, name=f"{self.ds.label}_split_half")
        self.control = ft.Column([
            panel("Are there families of solutions?", [self.gbox],
                  description="Ward clustering of whole profiles, scored by silhouette, against the same clustering of "
                              "a null that shuffles each residue independently. Only structure that beats the null is "
                              "more than the per-residue distributions.", help="clusters.families"),
            panel("Split-half reproducibility", [self.sbox],
                  description=f"Split the {d['n_runs']} runs into two disjoint halves, redo the whole reporting "
                              "pipeline on each, and compare the answers. The halves share no run, like two "
                              "independent ExPfact campaigns.", actions=[self.n_splits.control, self.run_btn],
                  help="clusters.split"),
        ], spacing=14)
        self.task(self._load)
        self.ctx.state.on("theme", self._redraw)

    def _redraw(self):
        self._draw_g()
        self._draw_s()

    def on_error(self, msg):
        self.gbox.controls = [notice(msg, "error")]
        _safe_update(self.gbox)

    async def _load(self, gen):
        g = await api.ensemble_structure(self.ds.id, self.ctx.state.keep_p)
        if gen != self._gen:
            return
        self.g = g
        self.gbox.controls = [
            verdict([b("Whole-profile clusters beat the null. "),
                     s("There is structure among residues beyond their individual distributions; inspect the "
                       "locked sets.")], warm=True) if g["structure_beyond_marginals"] else
            verdict([b("No global families. "),
                     s(f"The best silhouette is {fmt(g['max_observed'], 2)} and the shuffled null scores as high or "
                       f"higher, so any partition of whole profiles is arbitrary — it follows single ambiguous "
                       f"residues. {g['components_for_80pct']} principal components are needed for 80% of the "
                       "variance. Read ambiguity per residue and per locked set instead.")]),
            self.gchart.control,
            ft.Text(f"{g['n_runs']} runs over {g['n_features']} residues that are free and not pinned.", size=13,
                    color=C.ON_SURFACE_VARIANT)]
        _safe_update(self.gbox)
        self._draw_g()

    def _draw_g(self):
        g = self.g
        if not g:
            return
        k = [r["k"] for r in g["rows"]]

        def build(fig, t):
            ax = fig.add_subplot(111)
            fig.subplots_adjust(left=0.1, right=0.98, top=0.86, bottom=0.15)
            ax.fill_between(k, [r["null_mean"] for r in g["rows"]], [r["null_max"] for r in g["rows"]],
                            color=t.warm, alpha=0.13, lw=0)
            ax.plot(k, [r["null_mean"] for r in g["rows"]], "--o", color=t.warm, lw=2, ms=5,
                    label="column-shuffled null")
            ax.plot(k, [r["observed"] for r in g["rows"]], "-o", color=t.accent, lw=2.4, ms=6, label="real runs")
            ax.set_xlabel("Number of Ward clusters k")
            ax.set_ylabel("Silhouette")
            _legend_top(ax, 2)

            def hover(ev):
                i = nearest(k, ev.xdata)
                r = g["rows"][i]
                return (f"k = {r['k']}\nsilhouette {r['observed']:.3f}\nnull {r['null_mean']:.3f} (max "
                        f"{r['null_max']:.3f})\nlargest cluster {pct(r['largest_cluster_share'])}"), None
            return hover
        self.gchart.draw(build)

    def _on_split(self, done: int, total: int) -> None:
        """Called from the worker thread as each split finishes."""
        self._split_finishes.append(time.time())

    async def _poll_split(self, total: int):
        """Drive the split-half progress bar and time-left line while the test runs."""
        start = time.time()
        while self._splitting:
            done = len(self._split_finishes)
            self._split_bar.value = done / total if total else None
            eta = None if done == 0 else estimate_remaining(self._split_finishes, total - done, start)
            self._split_text.value = (f"Split {done} / {total} · " + (format_eta(eta) if done else "estimating…"))
            _safe_update(self._split_bar, self._split_text)
            await asyncio.sleep(0.5)

    async def _run(self, e=None):
        self.run_btn.disabled = True
        total = int(self.n_splits.value)
        self._split_finishes: list[float] = []
        self._splitting = True
        self._split_bar = ft.ProgressBar(value=0, height=6, border_radius=3)
        self._split_text = ft.Text("Running the split-half test…", size=14, color=C.ON_SURFACE_VARIANT)
        self.sbox.controls = [ft.Column([self._split_bar, self._split_text], spacing=8)]
        _safe_update(self.run_btn, self.sbox)
        self.ctx.app.page.run_task(self._poll_split, total)
        try:
            res = await api.ensemble_split_half(self.ds.id, self.ctx.state.keep_p, total,
                                                self.data["runs"], progress=self._on_split)
        except api.DiveError as exc:
            self._splitting = False
            self.sbox.controls = [notice(str(exc), "error")]
            self.run_btn.disabled = False
            _safe_update(self.run_btn, self.sbox)
            return
        self._splitting = False
        self.result = res
        self.run_btn.disabled = False
        self.run_btn.text = "Run again"
        med, best = res["profile_rms"].get("medoid") or {}, res["profile_rms"].get("best") or {}
        scale = res["scale_two_random_runs"]
        rel = (med.get("mean") or 0) / scale if scale else 0
        self.sbox.controls = [
            tiles(tile("Group table: shares move by", fmt((res.get("camp_share_change_mean") or {}).get("mean", 0) * 100, 1),
                       f"on average per split residue; worst residue "
                       f"{fmt((res.get('camp_share_change_max') or {}).get('mean', 0) * 100, 1)} pts", "pts",
                       help="clusters.tile_shares"),
                  tile("Same main group", pct((res.get("main_camp_same") or {}).get("mean")),
                       f"of {res['n_split_residues']} split residues", help="clusters.tile_main"),
                  tile("Middle run between halves", fmt(med.get("mean")),
                       f"{pct(rel)} of the gap between two random runs; same group at "
                       f"{pct((res['same_camp'].get('medoid') or {}).get('mean'))} of split residues", "ln P",
                       help="clusters.tile_mid"),
                  tile("Best run between halves", fmt(best.get("mean")),
                       f"{pct((best.get('mean') or 0) / scale if scale else 0)} of that gap", "ln P",
                       help="clusters.tile_best")),
            verdict("The per-residue group table is what a second campaign reproduces. A single profile is"
                    + (" fairly reproducible here — the middle run more so than the best run — so it can be shown as one "
                       "solution that fits, not the solution." if rel < 0.5 else
                       " not reproducible here: two campaigns' representatives differ nearly as much as two random "
                       "runs. Do not read single residues of any one profile without the group table.")),
            self.schart.control,
            ft.Text(f"{res['n_splits']} splits of {res['half_size']} runs; on average "
                    f"{fmt(res['mean_kept_per_half'], 0)} runs used per half. The mean is the most reproducible rule but is not a solution of the model.", size=13,
                    color=C.ON_SURFACE_VARIANT)]
        _safe_update(self.run_btn, self.sbox)
        self._draw_s()

    def _draw_s(self):
        res = self.result
        if not res:
            return
        rules = [("best", "Best run"), ("medoid", "Middle run"), ("mean", "Mean of all runs")]

        def build(fig, t):
            ax = fig.add_subplot(111)
            fig.subplots_adjust(left=0.1, right=0.98, top=0.95, bottom=0.12)
            cols = [t.muted, t.accent, t.warm]
            data = [(res["profile_rms"].get(k) or {}).get("values") or [] for k, _ in rules]
            bp = ax.boxplot(data, patch_artist=True, widths=0.5, showfliers=False)
            for patch, col in zip(bp["boxes"], cols):
                patch.set_facecolor(col)
                patch.set_alpha(0.35)
                patch.set_edgecolor(col)
            for i, (vals, col) in enumerate(zip(data, cols)):
                jitter = (np.random.default_rng(i).random(len(vals)) - 0.5) * 0.3
                ax.scatter(np.full(len(vals), i + 1) + jitter, vals, s=12, color=col, zorder=3)
            ax.set_xticks([1, 2, 3])
            ax.set_xticklabels([lab for _, lab in rules])
            ax.axhline(res["scale_two_random_runs"], color=t.muted, ls=":", lw=1)
            ax.text(3.45, res["scale_two_random_runs"], "two random runs", ha="right", va="bottom", fontsize=11,
                    color=t.muted)
            ax.set_ylabel("Difference between halves (RMS ln P)")

            def hover(ev):
                i = int(np.clip(round(ev.xdata) - 1, 0, 2))
                vals = data[i]
                if not vals:
                    return None
                return (f"{rules[i][1]}\nmedian {np.median(vals):.2f} ln P\nrange {min(vals):.2f}–{max(vals):.2f}"), None
            return hover
        self.schart.draw(build)


# ════════════════════════════════════════════════════════════════════════════
# Reference
# ════════════════════════════════════════════════════════════════════════════

class ReferenceSection(_Section):
    def __init__(self, view):
        super().__init__(view)
        st = self.ctx.state
        self.path = FileField(self.ctx.app, "Reference profile (.pfact: 'residue value' per line; sparse is fine)",
                              exts=["pfact", "txt"], value=st.references.get(self.ds.id, ""))
        self.r = None
        self.body = ft.Column(spacing=14)
        self.chart = Chart(self.ctx, height=390, residue_axis=True, name=f"{self.ds.label}_reference")
        self.control = ft.Column([
            panel("Reference profile", [ft.Row([ft.Container(self.path.control, expand=True),
                                                ft.FilledButton("Compare", on_click=self._apply),
                                                ft.TextButton("Clear", on_click=self._clear)],
                                               vertical_alignment=ft.CrossAxisAlignment.START)],
                  description="An independent ln P profile — NMR, MD or a known answer — as 'residue value' lines "
                              "(sparse files are fine; -1 is ignored).", help="reference.input"),
            self.body], spacing=14)
        self._start()
        st.on("theme", self._draw)

    def _apply(self, e=None):
        self.ctx.state.set_reference_profile(self.ds.id, self.path.value)
        self._start()

    def _clear(self, e=None):
        self.path.value = ""
        self.ctx.state.set_reference_profile(self.ds.id, "")
        self._start()

    def _start(self):
        stored = self.ctx.state.references.get(self.ds.id)
        if not stored:
            self.body.controls = [ft.Text("No reference set for this dataset.", size=14, color=C.ON_SURFACE_VARIANT)]
            _safe_update(self.body)
            return
        self.body.controls = [loading_line()]
        _safe_update(self.body)
        self.task(self._load, stored)

    def on_error(self, msg):
        self.body.controls = [notice(msg, "error")]
        _safe_update(self.body)

    async def _load(self, gen, stored):
        r = await api.ensemble_reference(self.ds.id, self.ctx.state.keep_p, stored, self.data["runs"])
        if gen != self._gen:
            return
        self.r = r
        d = self.data
        med = next((e for e in r["estimators"] if e["key"] == "medoid"), {})
        withp = [e for e in _estimators(r) if e.get("pearson") is not None]
        best_corr = max(withp, key=lambda e: e["pearson"]) if withp else None
        out = [tiles(
            tile("Reference residues", str(r["n_measured"]),
                 f"{r['n_quantitative']} quantitative · {r['n_censored']} at the floor {fmt(r['floor'])} (censored)"
                 if r.get("floor") is not None else "no censoring floor detected; all values are quantitative",
                 help="reference.tile_n"),
            tile("Middle run correlation", fmt(med.get("pearson")),
                 f"Spearman {fmt(med.get('spearman'))} · MAE {fmt(med.get('mae'))} · bias {fmt(med.get('bias'))}",
                 help="reference.tile_corr"),
            tile("Inside a reported group", str(r["inside_mode"]), "reference within a group's IQR ± 0.5 ln P",
                 f"/ {r['n_quantitative']}", help="reference.tile_inside"),
            tile("Band coverage", pct(r["band_coverage"]),
                 f"reference inside the 5–95% range of {basis_phrase(d['runs'], d['n_basis'])}",
                 help="reference.tile_band"))]
        if best_corr and best_corr["key"] != "medoid" and not best_corr.get("is_run"):
            out.append(verdict([b(best_corr["label"]),
                                s(f" correlates best with the reference (r = {fmt(best_corr['pearson'])}) but fits the "
                                  f"data {fmt(best_corr.get('excess_pct'), 1)}% worse than the best run. The data do not "
                                  "determine every residue, so fitting better does not make a profile more correct — "
                                  "and averaging pulls values toward the middle, which can look closer to a reference "
                                  "without being a solution. Report it as an ensemble summary, never as the fitted "
                                  "model.")], warm=True))
        out.append(panel("Fit against the reference", [self.chart.control],
                         description="Filled markers fall inside a reported group; hollow ones fall outside every "
                                     "group the runs occupy — a confident miss that no choice of representative can "
                                     "fix.", help="reference.chart"))
        out.append(panel("Every profile against the reference", [DataTable(self.ctx.app, [
            ("label", "Profile", None), ("pearson", "Pearson r", 3), ("spearman", "Spearman ρ", 3), ("rmse", "RMSE", 2),
            ("mae", "MAE", 2), ("bias", "Bias", 2), ("sd", "Profile SD", 2), ("excess", "Fit: above best %", 2),
            ("fast", "Fast residues found %", 0)],
            [{"label": e["label"], "pearson": e.get("pearson"), "spearman": e.get("spearman"), "rmse": e.get("rmse"),
              "mae": e.get("mae"), "bias": e.get("bias"), "sd": e.get("profile_sd"), "excess": e.get("excess_pct"),
              "fast": None if e.get("censored_found") is None else e["censored_found"] * 100}
             for e in _estimators(r)],
            caption=(f"Reference SD across its quantitative residues: {fmt(r['reference_sd'])} ln P — compare with "
                     "each profile's SD to spot flattening." if r.get("reference_sd") is not None else None),
            export_name="reference_comparison").control],
            description="Correlation first: mean absolute error alone rewards flat profiles. The last column scores "
                        "censored residues one-sidedly.", help="reference.table"))
        self.body.controls = out
        _safe_update(self.body)
        self._draw()

    def _draw(self):
        r, d = self.r, self.data
        if not r:
            return
        x = np.array(d["residues"], dtype=float)
        med = _est(d, "medoid")
        ref = r["reference"]

        def build(fig, t):
            ax = fig.add_subplot(111)
            fig.subplots_adjust(left=0.06, right=0.99, top=0.86, bottom=0.12)
            ax.fill_between(x, arr(_mask_free(d, r["band_p5"])), arr(_mask_free(d, r["band_p95"])), color=rgba(t.band),
                            lw=0, label=f"5th–95th percentile of {basis_phrase(d['runs'], d['n_basis'])}")
            ax.plot(x, arr(_mask_free(d, med["profile"])), color=t.accent, lw=2.2, label="Middle run")
            q = [i for i in range(len(x)) if r["quantitative_mask"][i]]
            inside = [i for i in q if r["inside_mode_mask"][i]]
            outside = [i for i in q if not r["inside_mode_mask"][i]]
            ax.scatter(x[inside], [ref[i] for i in inside], s=50, color=t.warm, edgecolors=t.warm, linewidths=1.8,
                       zorder=5, label="Reference (quantitative, inside a group)")
            ax.scatter(x[outside], [ref[i] for i in outside], s=50, facecolors=t.surface_raised, edgecolors=t.warm,
                       linewidths=1.8, zorder=5, label="Reference (outside every group)")
            cens = [i for i in range(len(x)) if r["censored_mask"][i]]
            if cens:
                ax.scatter(x[cens], [r["floor"]] * len(cens), marker="v", s=50, color=t.muted, zorder=5,
                           label=f"Reference floor (fast, ≤ {fmt(r['floor'])})")
            ax.set_xlim(x.min() - 1, x.max() + 1)
            ax.set_xlabel("Residue")
            ax.set_ylabel("ln P")
            _legend_top(ax, 2)

            def extra(res):
                i = res - 1
                out = []
                if ref[i] is not None:
                    out.append(f"reference {ref[i]:.2f}" + (" (inside a reported group)" if r["inside_mode_mask"][i]
                                                            else " (outside every group)" if r["quantitative_mask"][i]
                                                            else ""))
                if r["censored_mask"][i]:
                    out.append("censored: exchanges too fast to quantify")
                return out
            return _residue_hover(d, extra)
        self.chart.draw(build)


