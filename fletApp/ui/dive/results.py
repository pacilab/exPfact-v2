"""
DIVE Results view: one fitted run, its fit and its replicate ensemble.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    Merges the web app's "Single result" and "Replicate ensemble" views into
    one set of tabs, without the duplicated charts:

        Overview                    ensemble tiles, the protection profile (every run,
                                    middle run / best / average, band, reference) and
                                    which profile to report
        Fit quality                 residuals, measured vs predicted, cost landscape,
                                    fitted back-exchange
        Residues                    class map with the group table, branch profile,
                                    run density
        Why not determined          per residue: measurable range, blocks, swaps,
                                    back-exchange, local information (resolution.py)
        Deuterium uptake            uptake per peptide
        Coverage                    peptide coverage map and redundancy
        Coupling, Reference         (ensemble analyses)
        Clusters & reproducibility  run clustering, families of solutions, split-half
        Isotopic envelopes          predicted isotopic envelope per peptide

    Panels come from absolute.py (they need the fit-quality data) and from
    ensemble.py / coupling.py / clusters.py (they need the ensemble
    overview); this view loads both and hosts them. A run with fewer than
    10 replicates has no ensemble: its ensemble tabs say so.
"""

from __future__ import annotations

import flet as ft

from ui.dive import api
from ui.dive.absolute import (BackExchangePanel, CoveragePanel, EnvelopePanel, ProfilePanel, QualityPanel,
                              UptakePanel)
from ui.dive.common import DisplayControls, empty, loading_line, page_head
from ui.dive.widgets import Ribbon, notice
from ui.widgets import TabStrip, _safe_update

SECTIONS = [("overview", "Overview"), ("quality", "Fit quality"), ("residues", "Residues"),
            ("resolution", "Why not determined"), ("uptake", "Deuterium uptake"), ("coverage", "Coverage"), ("coupling", "Coupling"),
            ("clusters", "Clusters & reproducibility"), ("reference", "Reference"),
            ("envelope", "Isotopic envelopes")]
ENSEMBLE_ONLY = {"residues", "resolution", "coupling", "clusters", "reference"}
DISPLAY = {"overview": dict(protection=True, uptake=False, time=False),
           "quality": dict(protection=False, uptake=True, time=False),
           "uptake": dict(protection=False, uptake=True, time=True),
           "envelope": dict(protection=False, uptake=False, time=True)}
NO_RIBBON = {"envelope"}


def _ensemble_classes():
    from ui.dive.clusters import ClustersSection
    from ui.dive.coupling import CouplingSection
    from ui.dive.ensemble import ReferenceSection, ReproducibilitySection, ResiduesSection, SummarySection
    return SummarySection, ResiduesSection, CouplingSection, ClustersSection, ReproducibilitySection, ReferenceSection


class ResultsView:
    def __init__(self, ctx):
        self.ctx = ctx
        st = ctx.state
        self.ds = None
        self.data = None                 # ensemble overview (None until loaded, or when there is none)
        self.ens_state = "none"          # loading | ok | none
        self.ens_error = ""
        self.quality = None              # fit-quality payload shared by the fit panels
        self.quality_ready = []
        self.peptides = []
        self.peptide_row = 0
        self.avg_k, self.avg_label = None, None   # runs the average uses (Runs selector of the protection profile)
        self.tabs_built = {}             # section -> Column holding its parts
        self.fit_panels = {}             # kind -> fit panel instance (for open_peptide)
        self.sections = {}               # class name -> ensemble section instance
        self._pending = []               # (holder, factory) waiting for the ensemble overview
        self._gen = 0
        self.tabs = TabStrip(SECTIONS, st.results_section, on_change=self._section)
        self.display = DisplayControls(ctx)
        self.head = ft.Container()
        self.warn = ft.Column()
        self.ribbon_box = ft.Container()
        self.body = ft.Column(spacing=14)
        self.control = ft.Column([self.head, self.warn, self.ribbon_box, self.display.control, self.body],
                                 spacing=14, scroll=ft.ScrollMode.AUTO, expand=True)
        st.on("active", self._dataset_changed)
        st.on("datasets", self._maybe_relabel)
        self._dataset_changed()

    # fit panels read these
    @property
    def ensemble_available(self) -> bool:
        return self.ens_state == "ok"

    def on_show(self):
        if self.ds is None or self.ds.id != getattr(self.ctx.state.active, "id", None):
            self._dataset_changed()

    def rebuild(self):
        """Re-read everything (after "Reload from disk")."""
        self.ds = None
        self._dataset_changed()

    def _maybe_relabel(self):
        if self.ds is None and self.ctx.state.active is not None:
            self._dataset_changed()

    # ── dataset ──────────────────────────────────────────────────────────────
    def _dataset_changed(self):
        st = self.ctx.state
        ds = st.active
        if ds is not None and self.ds is not None and ds.id == self.ds.id and self.tabs_built:
            return
        self.ds = ds
        self._gen += 1
        self.data, self.ens_state, self.ens_error = None, "none", ""
        self.avg_k, self.avg_label = None, None
        self.quality, self.quality_ready, self.peptides = None, [], []
        self.tabs_built, self.fit_panels, self.sections, self._pending = {}, {}, {}, []
        self.body.controls, self.warn.controls, self.ribbon_box.content = [], [], None
        if ds is None or ds.kind != "run":
            self.head.content = None
            self.display.control.visible = False
            self.body.controls = [
                empty("No result selected", "Add a run in the workspace, then pick it from the dataset drawer.",
                      ft.OutlinedButton("Go to workspace", on_click=lambda e: st.set_view("workspace")))
                if ds is None else
                empty("This dataset has no fit", f"{ds.label} is a raw DynamX state. It carries measured uptake but "
                      "no protection factors, so it is available only in the differential view.")]
            _safe_update(self.control)
            return
        self._head()
        self.warn.controls = [notice(w, "warning") for w in ds.warnings]
        self.ens_state = "loading"
        self._show(st.results_section)
        page = self.ctx.app.page
        page.run_task(self._load_quality, self._gen, ds.id)
        page.run_task(self._load_ensemble, self._gen, ds.id)

    def _head(self):
        ds, dt = self.ds, self.ds.details or {}
        chips = [("residues", dt.get("n_residues")), ("peptides", dt.get("n_peptides")),
                 ("runs", dt.get("n_replicates"))]
        if self.data:
            chips.append(("middle run", self.data["medoid_run"]))
        chips.append(("uptake", "absolute (Da)" if dt.get("uptake_scale") == "Da" else "fraction"))
        if dt.get("temperature"):
            chips.append(("T", f"{dt['temperature']} K"))
        self.head.content = page_head("Results", ds.label, ds.id, chips, tabs=self.tabs.control)
        _safe_update(self.head)

    async def _load_quality(self, gen, ds_id):
        try:
            q = await api.fit_quality(ds_id)
        except Exception as exc:
            if gen == self._gen:
                msg = str(exc) if isinstance(exc, api.DiveError) else f"{type(exc).__name__}: {exc}"
                self.ctx.app.toast(f"Fit quality unavailable: {msg}", "error")
                self.ctx.app.console.write(f"DIVE fit quality failed: {msg}", "err")
            return
        if gen != self._gen:
            return
        self.quality, self.peptides = q, q["peptides"]
        for p in self.fit_panels.values():
            if hasattr(p, "peptides_ready"):
                p.peptides_ready()
            if isinstance(p, EnvelopePanel) and p.data is None:
                p.reload()
        for cb in self.quality_ready:
            cb()

    async def _load_ensemble(self, gen, ds_id):
        try:
            data = await self.ctx.state.overview(ds_id)
        except api.DiveError as exc:
            if gen == self._gen:
                self.ens_state, self.ens_error = "none", str(exc)
                self._ensemble_settled()
            return
        if gen != self._gen:
            return
        self.data, self.ens_state = data, "ok"
        self._head()
        self.ribbon = Ribbon(self.ctx, data["sequence"], data["classes"], "What the ensemble determines",
                             "hover a residue to trace it through every chart · tap to inspect", help="ribbon")
        self._ensemble_settled()

    def _ensemble_settled(self):
        """The overview has loaded (or failed): fill the parts that were waiting for it."""
        pending, self._pending = self._pending, []
        for holder, factory, tab in pending:
            holder.controls = [self._make(factory, tab)]
        if "quality" in self.fit_panels:
            self.fit_panels["quality"].redraw()
        if "coverage" in self.fit_panels:
            self.fit_panels["coverage"].redraw()      # fitted residues now come from the ensemble's classes
        self._ribbon_visibility()
        _safe_update(self.body)
        self.ctx.state.shown()

    # ── tabs ─────────────────────────────────────────────────────────────────
    def _section(self, v):
        self.ctx.state.results_section = v
        self._show(v)

    def goto(self, section: str):
        self._section(section)

    def _show(self, v):
        if self.tabs.value != v:
            self.tabs.value = v
        if v not in self.tabs_built:
            col = ft.Column(self._build(v), spacing=14)
            self.tabs_built[v] = col
            self.body.controls.append(col)
        for k, col in self.tabs_built.items():
            col.visible = k == v
        cfg = DISPLAY.get(v)
        self.display.control.visible = cfg is not None
        if cfg:
            self.display.configure(**cfg)
        self._ribbon_visibility()
        _safe_update(self.control)
        self.ctx.state.shown()

    def _ribbon_visibility(self):
        show = self.ens_state == "ok" and self.ctx.state.results_section not in NO_RIBBON
        self.ribbon_box.content = self.ribbon.control if show else None
        _safe_update(self.ribbon_box)

    def _build(self, v):
        Summary, Residues, Coupling, Clusters, Reproducibility, Reference = _ensemble_classes()
        if v == "overview":
            parts = [lambda: Summary(self, parts=("tiles",)), "fit:profile",
                     lambda: Summary(self, parts=("which",))]
        elif v == "residues":
            parts = [lambda: Residues(self)]
        elif v == "resolution":
            from ui.dive.resolution import ResolutionSection
            parts = [lambda: ResolutionSection(self)]
        elif v == "quality":
            parts = ["fit:quality", lambda: Summary(self, parts=("cost",)), "fit:bx"]
        elif v == "uptake":
            parts = ["fit:uptake"]
        elif v == "coverage":
            parts = ["fit:coverage"]
        elif v == "clusters":
            parts = [lambda: Clusters(self), lambda: Reproducibility(self)]
        elif v == "envelope":
            parts = ["fit:envelope"]
        else:
            cls = {"coupling": Coupling, "reference": Reference}[v]
            parts = [lambda: cls(self)]
        out = []
        for part in parts:
            if isinstance(part, str):
                out.append(self._fit_panel(part.split(":", 1)[1]).control)
                continue
            holder = ft.Column(spacing=14)
            if self.ens_state == "loading":
                holder.controls = [loading_line("Reading every replicate and re-scoring it against the data…")]
                self._pending.append((holder, part, v))
            else:
                holder.controls = [self._make(part, v)]
            out.append(holder)
        if v in ENSEMBLE_ONLY and self.ens_state == "none":
            return [self._no_ensemble()]
        return out

    def _make(self, factory, tab: str) -> ft.Control:
        if self.ens_state != "ok":
            return self._no_ensemble() if tab in ENSEMBLE_ONLY else ft.Container()
        sec = factory()
        self.sections[type(sec).__name__] = sec
        return sec.control

    def _no_ensemble(self) -> ft.Control:
        why = self.ens_error or "This run has no replicate ensemble."
        return notice(f"{why}\n\nThe ensemble analyses need at least 10 replicates, each with its .pfact and "
                      ".Dpred file next to all.sp.", "info")

    def _fit_panel(self, kind: str):
        cls = {"profile": ProfilePanel, "quality": QualityPanel, "uptake": UptakePanel, "coverage": CoveragePanel,
               "bx": BackExchangePanel, "envelope": EnvelopePanel}[kind]
        p = cls(self)
        self.fit_panels[kind] = p
        p.reload()
        if self.peptides and hasattr(p, "peptides_ready"):
            p.peptides_ready()
        return p

    # ── links from panels ────────────────────────────────────────────────────
    def set_average_runs(self, k: int, label: str):
        """The protection profile's Runs choice (All / Top N / Top %): the average everywhere uses these runs."""
        self.avg_k, self.avg_label = k, label
        self.ctx.state.emit("avg_selection")

    def open_peptide(self, row: int):
        self.peptide_row = row
        self._section("uptake")
        self.fit_panels["uptake"].select([row])

    def goto_ensemble(self, section: str):
        self._section({"summary": "overview"}.get(section, section))
