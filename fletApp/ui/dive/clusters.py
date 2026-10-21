"""
DIVE clusters section: whole-run clustering of the replicate ensemble.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    The validated method of the ExPfact 2 ensemble study (z-score -> PCA 80 %
    -> HDBSCAN, column-shuffled null, bootstrap Jaccard stability), computed
    by DIVE/backend/core/clustering.py. Shows the method with its live
    settings, a verdict, tiles, the cluster map (PC1/PC2 or t-SNE for display),
    the cluster profiles along the sequence, the bootstrap stability, the PCA
    scree, and the cluster table. One cluster can be focused (table row, a
    stability column or a centre-run marker); every chart then fades the
    others. Tapping a run on the map draws that run's profile.
"""

from __future__ import annotations

from typing import Optional

import asyncio
import time

import flet as ft
import numpy as np

from ui.dive import api
from services.progress import estimate_remaining, format_eta
from ui.dive.chart import Chart, arr
from ui.dive.ensemble import _Section, _legend_top, _unfitted_spans
from ui.dive.tokens import CLASS_LABEL, basis_phrase, fmt, pct
from ui.dive.widgets import DataTable, b, notice, panel, s, save_bytes, tile, tiles, verdict
from ui.theme import C
from ui.widgets import Choice, NumberField, Select, _safe_update, is_live

MCS_DEFAULT_PCT = 2.0     # default minimum cluster size, % of runs (validated on GR1: 723 / 38 / 30)


def _colour(t, rank: int) -> str:
    return t.muted if rank < 0 else t.categorical[rank % len(t.categorical)]


def _name(rank: int, one_big: bool = False) -> str:
    if one_big:
        return "all runs"
    return "noise" if rank < 0 else f"cluster {rank + 1}"


class ClustersSection(_Section):
    def __init__(self, view):
        super().__init__(view)
        st = self.ctx.state
        self.r: Optional[dict] = None
        self.tapped: Optional[int] = None            # index into r["run_ids"]
        self._loading = False
        self.mcs = NumberField("Min cluster size", MCS_DEFAULT_PCT, min_value=0.01, max_value=100, suffix="% of runs",
                               width=190, on_change=lambda v: self._mcs_hint())
        self.mcs.tf.on_submit = self._mcs_committed     # Enter or leaving the field re-runs the clustering
        self.mcs.tf.on_blur = self._mcs_committed
        self._mcs_hint(update=False)
        self.var = Select("PCA variance", [("0.7", "70 %"), ("0.8", "80 %"), ("0.9", "90 %")], "0.8", width=140)
        self.boot = Select("Bootstrap", [("0", "Off"), ("10", "10 repeats"), ("30", "30 repeats"),
                                         ("100", "100 repeats")], "30", width=160)
        self.emb = Choice([("pca", "PCA"), ("tsne", "t-SNE")], "pca", label_text="Map")
        self.run_btn = ft.FilledButton("Run", icon=ft.Icons.PLAY_ARROW_ROUNDED, on_click=lambda e: self.run())
        self.focus_chip = ft.Container(visible=False)
        self.map = Chart(self.ctx, height=400, name=f"{self.ds.label}_cluster_map", on_pick_xy=self._pick_map)
        self.prof = Chart(self.ctx, height=400, residue_axis=True, name=f"{self.ds.label}_cluster_profiles")
        self.stab = Chart(self.ctx, height=300, name=f"{self.ds.label}_cluster_stability", on_pick_xy=self._pick_stab)
        self.scree = Chart(self.ctx, height=300, name=f"{self.ds.label}_pca_scree")
        self.content = ft.Column(spacing=14)
        self.control = ft.Column([
            panel("Run clustering", [
                ft.Row([self.mcs.control, self.var.control, self.boot.control, self.emb.control, self.run_btn],
                       spacing=14, wrap=True, vertical_alignment=ft.CrossAxisAlignment.END),
            ], description="Whole runs grouped by their ln P profiles: z-score each residue → PCA → HDBSCAN, checked "
                           "against a column-shuffled copy and by bootstrap resampling. Clustering does not replace "
                           "the medoid or the per-residue group table; it adds the small local alternatives.",
                  help="clusters.run"),
            self.content,
        ], spacing=14)
        st.on("theme", self._redraw)
        st.on("cluster_focus", self._focus_changed)
        st.cluster_focus = None
        self.run()

    def _mcs_runs(self) -> Optional[int]:
        """The minimum cluster size in runs for the typed percentage (HDBSCAN needs at least 2)."""
        if not self.mcs.valid:
            return None
        return max(2, int(round(self.mcs.value / 100 * self.data["n_runs"])))

    def _mcs_hint(self, update: bool = True):
        n = self._mcs_runs()
        self.mcs.tf.helper_text = None if n is None else (
            f"= {n} runs" + ("  (below 10: check the shuffled-copy test)" if n < 10 else ""))
        if update:
            _safe_update(self.mcs.tf)

    async def _mcs_committed(self, e=None):
        n = self._mcs_runs()
        used = (getattr(self, "opts_used", None) or {}).get("min_cluster_size")
        if n is not None and n != used and not self._loading:
            self.run()

    def _opts(self) -> dict:
        return {"min_cluster_size": self._mcs_runs(),
                "pca_variance": float(self.var.value), "n_boot": int(self.boot.value), "embedding": self.emb.value}

    def run(self):
        n_boot = int(self.boot.value)
        self._finishes: list[float] = []
        self._boot_total = n_boot
        self._loading = True
        self._bar = ft.ProgressBar(value=0 if n_boot else None, height=6, border_radius=3)
        self._bar_text = ft.Text("Clustering the runs: scale → PCA → HDBSCAN…", size=14,
                                     color=C.ON_SURFACE_VARIANT)
        self.content.controls = [ft.Container(ft.Column([self._bar, self._bar_text], spacing=8),
                                              padding=ft.Padding.symmetric(vertical=10))]
        self.run_btn.disabled = True
        _safe_update(self.content, self.run_btn)
        self.task(self._load, self._opts())
        self.ctx.app.page.run_task(self._poll, self._gen)

    def _on_boot(self, done: int, total: int) -> None:
        """Called from the worker thread as each bootstrap repeat finishes."""
        self._finishes.append(time.time())

    async def _poll(self, gen):
        """Update the bar and the time-left line while the clustering runs."""
        start = time.time()
        while self._loading and gen == self._gen:
            total = self._boot_total
            done = len(self._finishes)
            if total:
                self._bar.value = done / total
                eta = None if done == 0 else estimate_remaining(self._finishes, total - done, start)
                self._bar_text.value = (f"Bootstrap repeat {done} / {total} · "
                                        + (format_eta(eta) if done else "estimating…"))
            else:
                self._bar_text.value = "Clustering the runs…"
            _safe_update(self._bar, self._bar_text)
            await asyncio.sleep(0.5)

    def on_error(self, msg):
        self.content.controls = [notice(msg, "error")]
        self.run_btn.disabled = False
        _safe_update(self.content, self.run_btn)

    async def _load(self, gen, opts):
        r = await api.ensemble_clusters(self.ds.id, self.ctx.state.keep_p, self.data["runs"],
                                        progress=self._on_boot, **opts)
        self._loading = False
        if gen != self._gen:
            return
        self.r, self.opts_used, self.tapped = r, opts, None
        self.ctx.state.cluster_focus = None
        self.run_btn.disabled = False
        self.run_btn.text = "Run again"
        self._render()

    # ── layout ──
    def _method_strip(self) -> ft.Control:
        r = self.r
        steps = [
            ("Residues", f"{r['n_features_used']} used", "fitted, < 20 % of runs on a bound; SD > 0"),
            ("Scale", "z-score", "each residue across the runs"),
            ("Reduce", f"PCA → {r['pca_components']} comp.", f"{pct(r['pca_variance'])} of the variance"),
            ("Cluster", f"HDBSCAN, min {r['min_cluster_size']}",
             "2 % of runs, at least 10" if r["min_cluster_size_auto"] else f"{self.mcs.text} % of runs"),
            ("Null test", f"{r['null_clusters']} in shuffled copy", "must be 0"),
            ("Stability", f"{r['n_boot']} × {pct(r['subsample'])} of runs" if r["n_boot"] else "off",
             "mean Jaccard ≥ 0.75 = stable"),
            ("Centres", "medoid on raw ln P", "same yardstick as the reported medoid"),
        ]
        boxes = []
        for i, (head, val, sub) in enumerate(steps):
            boxes.append(ft.Container(ft.Column([
                ft.Text(head, size=13, weight=ft.FontWeight.W_600, color=C.PRIMARY),
                ft.Text(val, size=14, weight=ft.FontWeight.W_600),
                ft.Text(sub, size=12, color=C.ON_SURFACE_VARIANT)], spacing=2, tight=True),
                width=150, padding=10, border_radius=10, bgcolor=C.SURFACE_CONTAINER,
                border=ft.Border.all(1, C.OUTLINE_VARIANT)))
            if i < len(steps) - 1:
                boxes.append(ft.Icon(ft.Icons.ARROW_FORWARD, size=16, color=C.OUTLINE))
        return ft.ExpansionTile(title=ft.Text("Method and settings used", size=15, weight=ft.FontWeight.W_600),
                                controls=[ft.Row(boxes, wrap=True, spacing=6, run_spacing=8,
                                                 vertical_alignment=ft.CrossAxisAlignment.CENTER)],
                                expanded=False, tile_padding=ft.Padding.symmetric(horizontal=4))

    def _verdict(self) -> ft.Control:
        r = self.r
        cl = r["clusters"]
        main = cl[0]
        c_note = "the reported medoid" if main["is_reported_medoid"] else f"not the reported medoid (#{r['reported_medoid_run']})"
        v = r["verdict"]
        if v == "real_local_groups":
            small = [c for c in cl[1:] if (c["jaccard_mean"] or 0) >= 0.75]
            where = "; ".join(f"cluster {c['rank'] + 1}: " + ", ".join(f"{d['aa']}{d['residue']}"
                                                                        for d in c["defining"][:4]) for c in small)
            return verdict([b("One main crowd plus small local groups. "),
                            s(f"{main['runs']} runs ({pct(main['share'])}) form the main cluster, centred on run "
                              f"#{main['centre_run_raw']} — {c_note}. The small clusters are stable (Jaccard ≥ 0.75) "
                              f"and absent from shuffled data, but they differ only at a few residues ({where or '—'}); "
                              "they are local alternatives, not different solutions.")])
        if v == "one_crowd":
            return verdict([b("No clusters: the runs form one crowd. "),
                            s(f"HDBSCAN finds no dense groups, so all runs are treated as one cluster; its centre is "
                              f"run #{main['centre_run_raw']} — {c_note}.")])
        if v == "null_also_clusters":
            return verdict([b("Not reliable. "),
                            s(f"The same pipeline finds {r['null_clusters']} cluster(s) in shuffled data, where none "
                              "can exist; treat these clusters as artefacts.")], warm=True)
        return verdict([b("Clusters found but not reproducible. "),
                        s("They do not come back when the runs are resampled (Jaccard < 0.75); do not report them."
                          + ("" if r["n_boot"] else " (Bootstrap is off: stability was not tested.)"))], warm=True)

    def _render(self):
        r = self.r
        cl = r["clusters"]
        one = r["one_big_cluster"]
        small = [c for c in cl[1:] if c["jaccard_mean"] is not None]
        best_small = max(small, key=lambda c: c["jaccard_mean"]) if small else None
        main = cl[0]
        self.content.controls = [
            self._method_strip(),
            self._verdict(),
            tiles(tile("Clusters found", str(r["n_clusters"]), "one big cluster used instead" if one
                       else f"from {basis_phrase(r['runs'], r['n_basis'])}", help="clusters.tile_found"),
                  tile("Runs in no cluster", pct(r["noise_share"], 1), "HDBSCAN noise", help="clusters.tile_noise"),
                  tile("Shuffled copy", str(r["null_clusters"]), "clusters (must be 0)", help="clusters.tile_null"),
                  tile("Most stable small cluster", fmt(best_small["jaccard_mean"]) if best_small else "—",
                       f"cluster {best_small['rank'] + 1}: {best_small['n_stable']} of {len(best_small['jaccard_values'])} "
                       "repeats ≥ 0.75" if best_small else ("bootstrap off" if not r["n_boot"] else "no small clusters"),
                       help="clusters.tile_stable"),
                  tile("Main-cluster centre", f"#{main['centre_run_raw']}",
                       "= reported medoid ✓" if main["is_reported_medoid"]
                       else f"≠ reported medoid (#{r['reported_medoid_run']})", help="clusters.tile_centre")),
            self.focus_chip,
            ft.ResponsiveRow([
                ft.Container(panel("Cluster map", [self.map.control], description=(
                    "Each dot is one run. Colours are HDBSCAN clusters found on the scaled, PCA-reduced profiles; grey "
                    "runs belong to no cluster. Diamonds: each cluster's centre run; star: the reported medoid. "
                    "Axes: " + ("t-SNE (display only: clusters are computed in PCA space)." if r["embedding"]["kind"] ==
                                "tsne" else "the first two principal components.")
                    + " Tap a run to draw its profile; tap a diamond to focus its cluster."), help="clusters.map"),
                    col={"xs": 12, "xl": 6}),
                ft.Container(panel("Cluster profiles", [self.prof.control], description=(
                    "Median ln P of each cluster's runs (band: middle 50 %). Shaded residues are where a small cluster "
                    "differs from the main one by at least 1 ln P. Hover a residue to trace it; tap to inspect it."),
                    help="clusters.profiles"),
                    col={"xs": 12, "xl": 6}),
            ], spacing=14, run_spacing=14),
            ft.ResponsiveRow([
                ft.Container(panel("Stability", [self.stab.control] if r["n_boot"] and not one else [notice(
                    "Bootstrap is off — stability not tested." if not r["n_boot"] else
                    "No clusters to test: all runs form one crowd.", "info")], description=(
                    "Each dot is one bootstrap repeat (80 % of the runs, whole pipeline redone): how well the cluster "
                    "comes back (Jaccard; 1 = same runs). Above 0.75 = stable. Tap a column to focus that cluster."),
                    help="clusters.stability"),
                    col={"xs": 12, "xl": 6}),
                ft.Container(panel("PCA scree", [self.scree.control], description=(
                    f"Cumulative variance of the principal components of the scaled profiles; "
                    f"{r['pca_components']} components reach {pct(r['pca_variance'])}. No single direction dominates: "
                    "the runs differ residue by residue, not along one global axis."),
                    help="clusters.scree"), col={"xs": 12, "xl": 6}),
            ], spacing=14, run_spacing=14),
            panel("Cluster table", [self._table()], description="Click a row to focus that cluster in every chart.",
                  actions=[ft.OutlinedButton("Labels CSV", icon=ft.Icons.DOWNLOAD_OUTLINED, on_click=self._exp_labels),
                           ft.OutlinedButton("Table CSV", icon=ft.Icons.DOWNLOAD_OUTLINED, on_click=self._exp_table),
                           ft.PopupMenuButton(content=ft.OutlinedButton("Centre run .pfact",
                                                                        icon=ft.Icons.DOWNLOAD_OUTLINED),
                                              items=[ft.PopupMenuItem(
                                                  content=f"{_name(c['rank'], one)}: run #{c['centre_run_raw']}",
                                                  on_click=lambda e, k=c["rank"]: self.ctx.app.page.run_task(
                                                      self._exp_centre, k)) for c in cl])], help="clusters.table"),
        ]
        self._render_chip()
        _safe_update(self.content)
        self._redraw()

    def _table(self) -> ft.Control:
        r = self.r
        one = r["one_big_cluster"]
        rows = []
        for c in r["clusters"]:
            rows.append({"cluster": _name(c["rank"], one), "runs": c["runs"], "share": pct(c["share"], 1),
                         "centre": f"#{c['centre_run_raw']}" + (" (medoid)" if c["is_reported_medoid"] else ""),
                         "ccost": c["centre_cost_pct"], "mcost": c["median_cost_pct"], "jac": c["jaccard_mean"],
                         "rep": f"{c['n_stable']} / {len(c['jaccard_values'])}" if c["jaccard_values"] else "—",
                         "stab": c["stability"] or "—",
                         "defining": ", ".join(f"{d['aa']}{d['residue']} {d['big']:.1f}→{d['this']:.1f}"
                                               for d in c["defining"][:6]) + (" …" if len(c["defining"]) > 6 else "")})
        sel = self._focus()
        return DataTable(self.ctx.app, [("cluster", "Cluster", None), ("runs", "Runs", None), ("share", "Share", None),
                                        ("centre", "Centre run (raw)", None), ("ccost", "Centre cost %", 2),
                                        ("mcost", "Median cost %", 2), ("jac", "Mean Jaccard", 2),
                                        ("rep", "Repeats ≥ 0.75", None), ("stab", "Stability", None),
                                        ("defining", "Defining residues (main → this, ln P)", None)], rows,
                         height=260, selected=sel,
                         on_row_click=lambda i: self.ctx.state.set_cluster_focus(
                             None if self.ctx.state.cluster_focus == i else i),
                         export_name="clusters_view").control

    def _focus(self) -> Optional[int]:
        """The focused cluster, if this run has it (the focus is shared by every Clusters tab)."""
        k = self.ctx.state.cluster_focus
        return k if self.r and k is not None and 0 <= k < len(self.r["clusters"]) else None

    def _render_chip(self):
        k = self._focus()
        if k is None:
            self.focus_chip.visible = False
        else:
            c = self.r["clusters"][k]
            t = self.ctx.tokens
            self.focus_chip.content = ft.Row([
                ft.Container(width=12, height=12, border_radius=6, bgcolor=_colour(t, k)),
                ft.Text(f"Focused: {_name(k, self.r['one_big_cluster'])} ({c['runs']} runs)", size=14,
                        weight=ft.FontWeight.W_600),
                ft.IconButton(ft.Icons.CLOSE, icon_size=16, tooltip="Clear the focus",
                              on_click=lambda e: self.ctx.state.set_cluster_focus(None))], spacing=8, tight=True)
            self.focus_chip.padding = ft.Padding.only(left=12, right=4)
            self.focus_chip.border_radius = 20
            self.focus_chip.bgcolor = C.SECONDARY_CONTAINER
            self.focus_chip.visible = True

    def _focus_changed(self):
        if not self.r or not is_live(self.control):
            return       # no result yet, or this tab was replaced (another dataset, reload, a new run)
        self._render_chip()
        # rebuild the table so the selected row follows
        tbl = self.content.controls[-1]
        if hasattr(tbl, "content"):
            tbl.content.controls[1] = self._table()
        _safe_update(self.content)
        self._redraw()

    # ── charts ──
    def _redraw(self):
        if not self.r:
            return
        self._draw_map()
        self._draw_profiles()
        if self.r["n_boot"] and not self.r["one_big_cluster"]:
            self._draw_stability()
        self._draw_scree()

    def _alpha(self, rank: int, base: float) -> float:
        k = self._focus()
        return base if k is None or rank == k else 0.12

    def _draw_map(self):
        r = self.r
        emb = r["embedding"]
        x, y = arr(emb["x"]), arr(emb["y"])
        labels = np.array(r["labels"])
        if r["one_big_cluster"]:
            labels = np.zeros(len(labels), dtype=int)
        ids, cost = r["run_ids"], arr(r["cost_pct"])
        centres = {c["rank"]: ids.index(c["centre_run_raw"]) for c in r["clusters"] if c["centre_run_raw"] in ids}
        med_i = ids.index(r["reported_medoid_run"]) if r["reported_medoid_run"] in ids else None
        one = r["one_big_cluster"]

        def build(fig, t):
            ax = fig.add_subplot(111)
            fig.subplots_adjust(left=0.1, right=0.98, top=0.86, bottom=0.12)
            for rank in [-1] + sorted(set(labels.tolist()) - {-1}):
                sel = labels == rank
                if not sel.any():
                    continue
                ax.scatter(x[sel], y[sel], s=9, color=_colour(t, rank), lw=0,
                           alpha=self._alpha(rank, 0.35 if rank < 0 else 0.85),
                           label="noise" if rank < 0 else f"{_name(rank, one)} ({int(sel.sum())} runs)")
            for rank, i in centres.items():
                ax.scatter([x[i]], [y[i]], marker="D", s=70, facecolor=t.surface_raised,
                           edgecolor=_colour(t, rank), lw=2, zorder=5, alpha=self._alpha(rank, 1.0))
            if med_i is not None:
                ax.scatter([x[med_i]], [y[med_i]], marker="*", s=140, color=t.warm, edgecolor=t.text, lw=0.6,
                           zorder=6, label=f"reported medoid #{r['reported_medoid_run']}")
            if self.tapped is not None:
                ax.scatter([x[self.tapped]], [y[self.tapped]], s=120, facecolor="none", edgecolor=t.text, lw=1.6,
                           zorder=7)
            ax.set_xlabel(emb["x_label"])
            ax.set_ylabel(emb["y_label"])
            _legend_top(ax, 3)

            def hover(ev):
                d = (x - ev.xdata) ** 2 + (y - ev.ydata) ** 2
                if not np.isfinite(d).any():
                    return None
                i = int(np.nanargmin(d))
                lab = int(labels[i])
                centre = next((k for k, j in centres.items() if j == i), None)
                return (f"run #{ids[i]}\n{_name(lab, one)}\ncost +{cost[i]:.2f} %"
                        + (f"\ncentre of {_name(centre, one)}" if centre is not None else "")
                        + ("\nreported medoid" if i == med_i else "")), None
            return hover
        self.map.draw(build)

    def _pick_map(self, x, y, ax):
        r = self.r
        if not r:
            return
        ex, ey = arr(r["embedding"]["x"]), arr(r["embedding"]["y"])
        # nearest run in screen-normalised units
        sx = (np.nanmax(ex) - np.nanmin(ex)) or 1
        sy = (np.nanmax(ey) - np.nanmin(ey)) or 1
        i = int(np.nanargmin(((ex - x) / sx) ** 2 + ((ey - y) / sy) ** 2))
        ids = r["run_ids"]
        centre_rank = next((c["rank"] for c in r["clusters"] if c["centre_run_raw"] == ids[i]), None)
        if centre_rank is not None:
            st = self.ctx.state
            st.set_cluster_focus(None if st.cluster_focus == centre_rank else centre_rank)
            return
        self.tapped = None if self.tapped == i else i
        self._tapped_values = None
        self._draw_map()
        self._draw_profiles()
        if self.tapped is not None:
            self.ctx.app.page.run_task(self._load_tapped, i)

    async def _load_tapped(self, i):
        try:
            rep = await api.replicate(self.ds.id, self.r["run_stems"][i])
        except api.DiveError as exc:
            self.ctx.app.toast(str(exc), "error")
            return
        if self.tapped == i:
            self._tapped_values = rep["lnp"]
            self._draw_profiles()

    def _draw_profiles(self):
        r, d = self.r, self.data
        res = np.array(r["residues"], dtype=float)
        one = r["one_big_cluster"]
        tapped_profile = self.tapped

        def build(fig, t):
            ax = fig.add_subplot(111)
            fig.subplots_adjust(left=0.08, right=0.98, top=0.84, bottom=0.12)
            _unfitted_spans(ax, d, t)
            for c in r["clusters"][1:]:
                for dfn in c["defining"]:
                    ax.axvspan(dfn["residue"] - 0.5, dfn["residue"] + 0.5, color=_colour(t, c["rank"]),
                               alpha=0.14 * (1 if self._alpha(c["rank"], 1) == 1 else 0.4), lw=0, zorder=0)
            for c in r["clusters"]:
                col = _colour(t, c["rank"])
                a = self._alpha(c["rank"], 1.0)
                ax.fill_between(res, arr(c["profile_q25"]), arr(c["profile_q75"]), color=col, alpha=0.18 * a, lw=0)
                ax.plot(res, arr(c["profile_median"]), color=col, lw=2.2 if c["rank"] == 0 else 1.5, alpha=a,
                        marker="o", ms=2.5, label=("all runs (one big cluster)" if one else
                                                   f"{_name(c['rank'])}: {c['runs']} runs, centre #{c['centre_run_raw']}"))
            if tapped_profile is not None and getattr(self, "_tapped_values", None):
                ax.plot(res, arr(self._tapped_values), color=t.text, lw=1, ls="--",
                        label=f"run #{r['run_ids'][tapped_profile]} (tapped)")
            ax.set_xlim(res.min() - 1, res.max() + 1)
            ax.set_xlabel("Residue")
            ax.set_ylabel("ln P")
            _legend_top(ax, 2)

            def hover(ev):
                k = int(round(ev.xdata))
                if not 1 <= k <= len(res):
                    return None
                aa = (r.get("sequence") or "")[k - 1:k]
                row = d["table"][k - 1] if k - 1 < len(d["table"]) else {}
                lines = [f"{aa}{k} · {CLASS_LABEL.get(row.get('class'), '')}"]
                for c in r["clusters"]:
                    m, q1, q3 = c["profile_median"][k - 1], c["profile_q25"][k - 1], c["profile_q75"][k - 1]
                    if m is not None:
                        lines.append(f"{_name(c['rank'], one)}: {m:.1f} [{q1:.1f}–{q3:.1f}]")
                return "\n".join(lines), k
            return hover
        self.prof.draw(build)

    def _draw_stability(self):
        r = self.r
        cl = r["clusters"]
        thr = r["thresholds"]

        def build(fig, t):
            ax = fig.add_subplot(111)
            fig.subplots_adjust(left=0.1, right=0.98, top=0.95, bottom=0.15)
            rng = np.random.default_rng(0)
            for c in cl:
                vals = np.array(c["jaccard_values"])
                if not len(vals):
                    continue
                a = self._alpha(c["rank"], 0.9)
                ax.scatter(c["rank"] + (rng.random(len(vals)) - 0.5) * 0.35, vals, s=18, color=_colour(t, c["rank"]),
                           alpha=a, lw=0)
                ax.plot([c["rank"] - 0.3, c["rank"] + 0.3], [vals.mean()] * 2, color=t.text, lw=2, alpha=max(a, 0.3))
            good, bad = t.classes["determined"], t.classes["split"]
            ax.axhline(thr["stable"], color=good, lw=1.2, ls="--")
            ax.axhline(thr["doubtful"], color=bad, lw=1.2, ls="--")
            ax.text(len(cl) - 0.5, thr["stable"] + 0.01, "stable", color=good, fontsize=11, ha="right", va="bottom")
            ax.text(len(cl) - 0.5, thr["doubtful"] - 0.01, "dissolves", color=bad, fontsize=11, ha="right",
                    va="top")
            ax.set_xticks(range(len(cl)))
            ax.set_xticklabels([f"cluster {c['rank'] + 1}\n({c['runs']} runs)" for c in cl], fontsize=11)
            ax.set_xlim(-0.6, len(cl) - 0.4)
            ax.set_ylim(-0.05, 1.05)
            ax.set_ylabel("Jaccard (best match)")
            ax.grid(axis="x", visible=False)

            def hover(ev):
                k = int(round(ev.xdata))
                if not 0 <= k < len(cl):
                    return None
                c = cl[k]
                vals = c["jaccard_values"]
                lost = sum(1 for v in vals if v == 0)
                return (f"cluster {k + 1} ({c['runs']} runs)\nmean {fmt(c['jaccard_mean'])} · min {fmt(c['jaccard_min'])}\n"
                        f"{c['n_stable']} of {len(vals)} repeats ≥ {thr['stable']}"
                        + (f"\n{lost} repeats: not found" if lost else "") + "\ntap: focus this cluster"), None
            return hover
        self.stab.draw(build)

    def _pick_stab(self, x, y, ax):
        if not self.r:
            return
        k = int(round(x))
        if 0 <= k < len(self.r["clusters"]):
            st = self.ctx.state
            st.set_cluster_focus(None if st.cluster_focus == k else k)

    def _draw_scree(self):
        r = self.r
        ev = np.array(r["explained_variance"])
        cum = np.cumsum(ev)
        k = np.arange(1, len(ev) + 1)

        def build(fig, t):
            ax = fig.add_subplot(111)
            fig.subplots_adjust(left=0.12, right=0.98, top=0.95, bottom=0.15)
            ax.bar(k, ev * 100, color=t.categorical[0], alpha=0.6, label="per component")
            ax.plot(k, cum * 100, "-o", color=t.warm, ms=3, lw=1.8, label="cumulative")
            ax.axhline(r["pca_variance"] * 100, color=t.muted, ls=":", lw=1.2)
            ax.axvline(r["pca_components"], color=t.muted, ls=":", lw=1.2)
            ax.set_xlabel("Principal component")
            ax.set_ylabel("Variance explained (%)")
            ax.set_ylim(0, 102)
            ax.legend(fontsize=11, loc="center right")

            def hover(evt):
                i = int(np.clip(round(evt.xdata) - 1, 0, len(ev) - 1))
                return f"PC{i + 1}: {ev[i] * 100:.1f} %\ncumulative {cum[i] * 100:.1f} %", None
            return hover
        self.scree.draw(build)

    # ── exports ──
    async def _exp_labels(self, e=None):
        data, name = await api.export_cluster_labels(self.ds.id, self.ctx.state.keep_p, self.data["runs"],
                                                     self.opts_used)
        await save_bytes(self.ctx.app, data, name)

    async def _exp_table(self, e=None):
        data, name = await api.export_cluster_table(self.ds.id, self.ctx.state.keep_p, self.data["runs"],
                                                    self.opts_used)
        await save_bytes(self.ctx.app, data, name)

    async def _exp_centre(self, rank):
        data, name = await api.export_cluster_centre(self.ds.id, self.ctx.state.keep_p, self.data["runs"],
                                                     self.opts_used, rank)
        await save_bytes(self.ctx.app, data, name)
