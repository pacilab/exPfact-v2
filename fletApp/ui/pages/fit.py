"""
ExPfact fitting page with the live data overview.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Left: the exPfact.py form (inputs, run settings, back-exchange
    correction, initialization, optimizer); the argument list it builds is
    what a command-line user would pass to exPfact.py. Right: as soon as data are loaded,
    an overview of them (peptides, time points, coverage, redundancy, gaps,
    missing values), uptake / coverage / heatmap plots and a peptide
    explorer, all reacting to the form (state, normalization, exclusions).
"""

from __future__ import annotations

import asyncio
import os
import sys
import time
from pathlib import Path
from typing import List, Optional

import flet as ft
import numpy as np

from services import dataset as dsm
from services import plots
from ui import dialogs
from ui.theme import ACCENT, ERR, OK, WARN, C
from ui.widgets import (Check, Choice, FileField, ImageView, NumberField, Select, StatTile, TextInput,
                        Toggle, _safe_update, action_bar, callout, hint, label, run_button, section,
                        set_visible)

# DIVE's ensemble analyses refuse fewer replicates (DIVE/backend/core/replicates.py)
DIVE_MIN_REPLICATES = 10

NORM_OPTIONS = [("3", "No normalization (raw Da)"),
                ("1", "Theoretical MaxUptake × D2O%"),
                ("2", "Fully deuterated reference")]


class FitPage:
    nav_label = "Fit"
    title = "ExPfact fitting"
    subtitle = "Fit residue-resolved protection factors to HDX-MS uptake data"
    icon = ft.Icons.AUTO_GRAPH_OUTLINED
    selected_icon = ft.Icons.AUTO_GRAPH

    def __init__(self, app):
        self.app = app
        self.excluded: List[int] = []
        self.anneal_path: Optional[str] = None
        self.ds: Optional[dsm.Dataset] = None
        self.summary: Optional[dsm.Summary] = None
        self.sel: Optional[int] = None
        self._gen = 0
        self._plot_gen = 0
        self._suppress_nan_prompt = False
        self._ds_key = None
        self._scale_key = None
        self._scale_guessed = False   # True while the uptake scale is only the preset from the values
        self._exclusions_for = None   # data file whose exclusions a settings file just restored
        self._default_optimizer = app.settings.default_optimizer
        self._norm_before_bx: Optional[str] = None
        self.prefix_listeners = []
        self.run_listeners = []   # called with (run_folder, prefix) when a fit starts
        self.control = self._build()

    # ════════════════════════════════════════════════════════════════════════
    # form
    # ════════════════════════════════════════════════════════════════════════
    def _build(self) -> ft.Control:
        app = self.app
        # ── inputs ──
        self.mode = Choice([("dynamx", "DynamX CSV"), ("legacy", "Legacy .dexp + .ass")], "dynamx",
                           on_change=self._mode_changed,
                           icons={"dynamx": ft.Icons.TABLE_CHART_OUTLINED, "legacy": ft.Icons.DESCRIPTION_OUTLINED})
        self.csv = FileField(app, "DynamX CSV  (--dynamix)", exts=["csv"], on_change=self._csv_changed,
                             tooltip="DynamX cluster export. States are read automatically.")
        self.state = Select("Experimental state  (--state)", [], on_change=lambda v: self._reload(),
                            expand=True, tooltip="Experimental condition to fit.")
        self.fmt_chip = ft.Container(ft.Text("", size=13, weight=ft.FontWeight.W_600), visible=False,
                                     padding=ft.Padding.symmetric(horizontal=10, vertical=6), border_radius=20,
                                     bgcolor=C.SECONDARY_CONTAINER, margin=ft.Margin.only(top=6))
        self.norm = Select("Normalization  (--norm_method)", NORM_OPTIONS, "3", on_change=self._norm_changed,
                           expand=True)
        self.d2o = NumberField("D₂O  (--d2o_perc)", 90.0, min_value=0, max_value=100, suffix="%", width=150,
                               on_change=lambda v: self._reload())
        self.time_unit = Select("Time unit in CSV", ["min", "sec", "hr"], "min", width=150,
                                on_change=lambda v: self._reload())
        self.dynamx_panel = ft.Column([
            self.csv.control,
            ft.Row([self.state.control, self.fmt_chip], vertical_alignment=ft.CrossAxisAlignment.START),
            ft.Row([self.norm.control, self.d2o.control], vertical_alignment=ft.CrossAxisAlignment.START),
            self.time_unit.control,
        ], spacing=12)

        self.dexp = FileField(app, "Dexp file  (--dexp)", exts=["dexp", "Dexp", "txt"],
                              on_change=self._dexp_changed)
        self.ass = FileField(app, "Assignments file  (--ass)", exts=["ass", "list", "txt"],
                             on_change=lambda v: self._reload())
        self.dexp_scale = Select("Uptake scale of the .dexp  (--dexp-scale)",
                                 [("Da", "Absolute uptake (Da)"),
                                  ("fraction", "Fraction 0–1 (rescaled to Da by amide count)")], "Da",
                                 on_change=self._scale_chosen, expand=True, tooltip="ExPfact 2 fits absolute uptake in Da. A 0–1 fractional "
                                                      "file is multiplied by each peptide's exchangeable-amide "
                                                      "count before fitting. Preset from the loaded values.")
        self.legacy_panel = ft.Column([self.dexp.control, self.ass.control, self.dexp_scale.control], spacing=12,
                                      visible=False)

        self.seq = FileField(app, "Sequence file  (--seq)", exts=["seq", "txt", "fasta"],
                             on_change=lambda v: self._reload())
        self.weights_on = Toggle("Fit weights file", False, on_change=self._weights_toggled,
                                 tooltip="Optional .dexp-shaped file of per-peptide/timepoint weights.")
        self.weights = FileField(app, "Weights file  (--weights)", exts=["dexp", "Dexp", "txt"])
        self.weights.disabled = True

        inputs = section("Input data", ft.Icons.UPLOAD_FILE_OUTLINED, [
            self.mode.control, self.dynamx_panel, self.legacy_panel, self.seq.control,
            self.weights_on.control, self.weights.control,
        ], subtitle="Uptake data, peptide map and sequence",
            trailing=ft.TextButton("Load settings…", icon=ft.Icons.SETTINGS_BACKUP_RESTORE,
                                   on_click=self._load_settings_file,
                                   tooltip="Fill this form from a previous run's *_settings.txt"))

        # ── run settings ──
        self.temp = NumberField("Temperature  (--temp)", 300.0, min_value=0, max_value=500, suffix="K",
                                expand=True)
        self.ph = NumberField("pH  (--pH)", 7.0, min_value=0, max_value=14, expand=True,
                              tooltip="Used as-is — no D2O/pD correction is applied internally. If your "
                                      "pH-meter reading needs correction (e.g. pD = pH_read + 0.4), apply "
                                      "it before entering this value.")
        self.harm = NumberField("Harmonic penalty  (--harm)", 0.0, min_value=0, expand=True, fmt="g")
        self.rep = NumberField("Replicates  (--rep)", 20, integer=True, min_value=1, max_value=5000, expand=True,
                               on_change=lambda v: self._rep_changed())
        self.rep_hint = hint("Fewer than 10 replicates: DIVE's ensemble analysis needs at least 10.")
        self.rep_hint.visible = False
        max_cores = os.cpu_count() or 1
        self.ncores = NumberField(f"Cores  (--ncores, max {max_cores})", max(1, int(max_cores * 0.25)),
                                  integer=True, min_value=1, max_value=max_cores, expand=True)
        self.out = TextInput("Output prefix  (--out)", "expfact_out", on_change=self._prefix_changed, expand=True)
        self.nterm = Choice([("1", "Exclude 1st residue"), ("2", "Exclude 1st + 2nd")], "1",
                            label_text="N-terminal exclusion  (--n-term-exclude)",
                            on_change=self._nterm_changed)
        self.excl_text = ft.Text("All peptides are included.", size=14, color=C.ON_SURFACE_VARIANT, expand=True)
        excl_row = ft.Row([ft.OutlinedButton("Select peptides…", icon=ft.Icons.FILTER_ALT_OUTLINED,
                                             on_click=self._open_exclusion),
                           self.excl_text], vertical_alignment=ft.CrossAxisAlignment.CENTER)
        self.anneal_on = Toggle("Regularization annealing", False, on_change=self._anneal_toggled,
                                tooltip="Multi-stage fit with decreasing harmonic penalty (--anneal-config).")
        self.anneal_cfg_btn = ft.OutlinedButton("Configure…", icon=ft.Icons.TUNE, disabled=True,
                                                on_click=self._configure_anneal)
        self.anneal_load_btn = ft.TextButton("Load existing…", disabled=True, on_click=self._load_anneal)
        self.anneal_status = ft.Text("Not configured", size=14, color=C.ON_SURFACE_VARIANT)
        run_settings = section("Experiment & run", ft.Icons.SCIENCE_OUTLINED, [
            ft.Row([self.temp.control, self.ph.control]),
            ft.Row([self.harm.control, self.rep.control]), self.rep_hint,
            ft.Row([self.ncores.control, self.out.control]),
            hint("Each run writes into its own folder, results/<prefix> (or <prefix>_2, _3… if it "
                 "already exists), which DIVE can open directly."),
            self.nterm.control,
            ft.Column([label("Peptide exclusion  (--exclude)"), excl_row], spacing=6),
            ft.Column([self.anneal_on.control,
                       ft.Row([self.anneal_cfg_btn, self.anneal_load_btn, self.anneal_status],
                              vertical_alignment=ft.CrossAxisAlignment.CENTER)], spacing=4),
        ], subtitle="Labeling conditions, replicates and output")

        # ── back-exchange ──
        self.bx_on = ft.Switch(value=False, on_change=self._bx_toggled, tooltip="--bx-correct")
        self.bx_mode = Choice([("maxd", "Based on MaxD"), ("joint", "No MaxD (joint fit)")], "maxd",
                              label_text="Strategy  (--bx-mode)", on_change=lambda v: self._bx_refresh())
        self.bx_src = Choice([("last", "Last timepoint as MaxD"), ("file", "MaxD file (.mxd)")], "last",
                             label_text="MaxD source", on_change=lambda v: self._bx_refresh())
        self.bx_maxd = FileField(app, "MaxD file  (--maxd)", exts=["mxd", "txt"],
                                 hint_text="One absolute-uptake (Da) value per peptide")
        self.q_ph = NumberField("Quench pH  (--quench-ph)", 2.5, min_value=0, max_value=14, expand=True)
        self.q_temp = NumberField("Quench temperature  (--quench-temp)", 273.15, min_value=0, max_value=500,
                                  suffix="K", expand=True)
        self.tau_lo = NumberField("τ lower bound  (--tau-lower)", 3.0, min_value=0.1, max_value=60, suffix="min",
                                  expand=True)
        self.tau_hi = NumberField("τ upper bound  (--tau-upper)", 15.0, min_value=1.0, max_value=600, suffix="min",
                                  expand=True)
        self.bx_drop = Check("Drop last timepoint from fit  (--bx-joint-drop-last)", False,
                             on_change=lambda v: self._bx_refresh())
        self.bx_status = hint("")
        self.bx_body = ft.Column([
            self.bx_mode.control, self.bx_src.control, self.bx_maxd.control,
            ft.Row([self.q_ph.control, self.q_temp.control]),
            ft.Row([self.tau_lo.control, self.tau_hi.control]),
            self.bx_drop.control,
        ], spacing=12, visible=False)
        bx = section("Back-exchange correction", ft.Icons.SYNC_ALT, [self.bx_body, self.bx_status],
                     subtitle="Per-peptide τ fitted with ln P", trailing=self.bx_on)

        # ── initialization ──
        self.pfact_on = Toggle("Initial ln P file  (--pfact)", False, on_change=self._init_changed)
        self.pfact = FileField(app, "Pfact file", exts=["pfact", "txt"])
        self.perturb_on = Toggle("Perturb initial values  (--perturb-std)", False, on_change=self._init_changed)
        self.perturb_std = NumberField("Std", 1.0, min_value=0.01, max_value=10, expand=True)
        self.perturb_dist = Select("Distribution  (--perturb-dist)", ["normal", "uniform"], "normal", expand=True)
        self.rand_on = Toggle("Random search  (--rand)", True, on_change=self._init_changed)
        self.rand = NumberField("Search steps", 1000, integer=True, min_value=0, max_value=100000, expand=True)
        self.init_body = ft.Column([
            self.pfact_on.control, self.pfact.control, self.perturb_on.control,
            ft.Row([self.perturb_std.control, self.perturb_dist.control]),
            self.rand_on.control, self.rand.control,
        ], spacing=10)
        self.init_section = section("Initialization", ft.Icons.ROCKET_LAUNCH_OUTLINED, [self.init_body],
                                    subtitle="Starting point of each replicate")

        # ── optimizer ──
        self.method = Select("Optimizer method  (--method)", ["trust-constr", "L-BFGS-B", "Powell"],
                             self.app.settings.default_optimizer, on_change=self._method_changed, expand=True)
        self.tol = NumberField("Tolerance  (--tol)", 1e-10, min_value=0, expand=True, fmt=".1e")
        self._method_changed(self.method.value)
        bounds = ft.Text("", size=14, color=C.ON_SURFACE_VARIANT)
        self.bounds_text = bounds
        self._update_bounds_text()
        optimizer = section("Optimizer", ft.Icons.TUNE, [ft.Row([self.method.control, self.tol.control]), bounds],
                            subtitle="SciPy backend")

        self._mode_changed("dynamx")
        self._bx_refresh()
        self._init_changed()

        form = ft.Container(
            ft.Column([inputs, run_settings, bx, self.init_section, optimizer], spacing=14,
                      scroll=ft.ScrollMode.AUTO),
            width=520, padding=ft.Padding.only(left=20, right=10, top=16, bottom=16),
        )

        # ── run bar ──
        self.run_btn = run_button("Run ExPfact fitting", self._run)
        self.app.register_run_button(self.run_btn)
        self.cmd_preview_btn = ft.TextButton("Preview command", icon=ft.Icons.CODE, on_click=self._preview)
        bar = action_bar(self.cmd_preview_btn, self.run_btn,
                         note=ft.Text("Ctrl+Enter to run", size=13, color=C.ON_SURFACE_VARIANT))

        overview = self._build_overview()
        return ft.Column([
            ft.Row([form, ft.VerticalDivider(width=1, color=C.OUTLINE_VARIANT), overview],
                   expand=True, spacing=0, vertical_alignment=ft.CrossAxisAlignment.START),
            bar,
        ], spacing=0, expand=True)

    # ── form reactions ──────────────────────────────────────────────────────
    def _mode_changed(self, v):
        set_visible(v == "dynamx", self.dynamx_panel)
        set_visible(v == "legacy", self.legacy_panel)
        self._norm_changed(self.norm.value, reload=False)
        self._reload()

    def _norm_changed(self, v, reload: bool = True):
        set_visible(v == "1", self.d2o.control)
        if reload:
            self._reload()

    def _rep_changed(self):
        try:
            low = int(self.rep.value) < 10
        except (TypeError, ValueError):
            low = False
        set_visible(low and not self.anneal_on.value, self.rep_hint)

    def _weights_toggled(self, v):
        self.weights.disabled = not v

    def _prefix_changed(self, v):
        for cb in self.prefix_listeners:
            cb(v)

    def _nterm_changed(self, v=None):
        self._render_peptide()
        self._reload()   # the fit-readiness checks depend on the exclusion

    def _scale_chosen(self, v=None):
        self._scale_guessed = False

    def _bx_toggled(self, e=None):
        on = bool(self.bx_on.value)
        set_visible(on, self.bx_body)
        if on:
            if not self.norm.disabled:
                self._norm_before_bx = self.norm.value
            self.norm.value = "3"
            self.norm.disabled = True
            self.norm.dd.helper_text = "Forced to 3 (raw Da) by back-exchange correction"
        else:
            if self.norm.disabled and self._norm_before_bx:
                # give back the normalization the user had before BX forced raw Da
                self.norm.value = self._norm_before_bx
            self._norm_before_bx = None
            self.norm.disabled = False
            self.norm.dd.helper_text = None
        set_visible(self.norm.value == "1", self.d2o.control)
        self._bx_refresh()
        self._reload()

    def _bx_refresh(self):
        maxd_mode = self.bx_mode.value == "maxd"
        set_visible(maxd_mode, self.bx_src.control)
        set_visible(maxd_mode and self.bx_src.value == "file", self.bx_maxd.control)
        set_visible(not maxd_mode, self.bx_drop.control)
        txt = self.bx_status.controls[1]
        if not self.bx_on.value:
            txt.value = ("When enabled: DynamX --norm_method is forced to 3 (raw Da); "
                         "outputs include .tau and .bx_pct.")
        elif not maxd_mode:
            txt.value = ("Fits per-peptide τ simultaneously with ln P. No MaxD needed; outputs include .tau "
                         "and .bx_pct." + (" Last timepoint excluded from fit." if self.bx_drop.value else ""))
        elif self.bx_src.value == "file":
            txt.value = ("Solves τ per peptide from the .mxd file before fitting ln P. Most accurate when a "
                         "fully-deuterated control is available.")
        else:
            txt.value = "Uses the last labeled timepoint as the MaxD control."
        _safe_update(txt)

    def _init_changed(self, v=None):
        pf, rnd = self.pfact_on.value, self.rand_on.value
        # pfact file and random search are mutually exclusive
        if pf and rnd:
            self.rand_on.value = False
            rnd = False
        self.rand_on.disabled = pf
        self.pfact_on.disabled = rnd
        self.pfact.disabled = not pf
        if not pf:
            self.perturb_on.value = False
        self.perturb_on.disabled = not pf
        self.perturb_std.disabled = not (pf and self.perturb_on.value)
        self.perturb_dist.disabled = not (pf and self.perturb_on.value)
        self.rand.disabled = not rnd

    def _method_changed(self, m):
        default = {"L-BFGS-B": 1e-6, "trust-constr": 1e-10, "Powell": 0.0}.get(m)
        if default is not None:
            self.tol.value = default

    def _anneal_toggled(self, on):
        self.anneal_cfg_btn.disabled = not on
        self.anneal_load_btn.disabled = not on
        for f in (self.harm, self.rep):
            f.disabled = on
        self._rep_changed()
        self.init_section.disabled = on
        self.init_section.opacity = 0.45 if on else 1.0
        for c in (self.anneal_cfg_btn, self.anneal_load_btn, self.init_section):
            c.update()

    async def _configure_anneal(self, e=None):
        path = await dialogs.annealing_config(self.app)
        if path:
            self.anneal_path = path
            self.anneal_status.value = Path(path).name
            self.anneal_status.update()
            self.app.toast(f"Annealing configuration saved to {path}", "ok")

    async def _load_anneal(self, e=None):
        init = str(Path(self.anneal_path).parent) if self.anneal_path else self.app.settings.results_dir
        path = await self.app.pick("file", title="Load annealing config", exts=["json"], initial=init)
        if path:
            self.anneal_path = path
            self.anneal_status.value = Path(path).name
            self.anneal_status.update()

    def _update_bounds_text(self):
        s = self.app.settings
        self.bounds_text.value = (f"ln P bounds {s.pfact_lower_bound:g} – {s.pfact_upper_bound:g} · "
                                  f"kint reference {s.kint_reference}  (change in Settings)")

    def on_settings_changed(self):
        # Only a change of the default optimizer itself may touch the form's
        # method and tolerance; other Settings edits must not reset them.
        default = self.app.settings.default_optimizer
        if default != self._default_optimizer:
            self._default_optimizer = default
            self.method.value = default
            self._method_changed(default)
            _safe_update(self.method.control, self.tol.control)
        self._update_bounds_text()
        _safe_update(self.bounds_text)

    # ── exclusion ───────────────────────────────────────────────────────────
    def _assignments_for_exclusion(self):
        if self.ds is not None:
            return self.ds.assignments, self.ds.sequence
        if self.mode.value == "legacy" and self.ass.value:
            from read import read_assignments
            return read_assignments(self.ass.value), dsm.read_sequence(self.seq.value)
        return None, None

    async def _open_exclusion(self, e=None):
        try:
            ass, seq = self._assignments_for_exclusion()
        except Exception as exc:
            await self.app.alert("Error reading assignments", f"Could not read assignments file:\n{exc}", "error")
            return
        if ass is None:
            await self.app.alert("No peptides loaded",
                                 "Load a DynamX CSV (and pick a state) or an assignments file first.", "warn")
            return
        res = await dialogs.peptide_exclusion(self.app, ass, seq, self.excluded)
        if res is not None:
            self.excluded = res
            self._exclusion_changed()

    def _exclusion_changed(self):
        n = len(self.excluded)
        if n:
            shown = ", ".join(map(str, self.excluded[:8])) + ("…" if n > 8 else "")
            self.excl_text.value = f"Excluding {n} peptide{'s' if n != 1 else ''}: {shown}"
            self.excl_text.color = ACCENT
        else:
            self.excl_text.value = "All peptides are included."
            self.excl_text.color = C.ON_SURFACE_VARIANT
        self.excl_text.update()
        if self.ds is not None:
            self.summary = dsm.summarize(self.ds, self.excluded)
            self._render_stats()
            self._render_peptide()
            self.app.page.run_task(self._render_plot)

    # ════════════════════════════════════════════════════════════════════════
    # data overview
    # ════════════════════════════════════════════════════════════════════════
    def _build_overview(self) -> ft.Control:
        self.ds_title = ft.Text("No data loaded", size=17, weight=ft.FontWeight.W_600)
        self.ds_sub = ft.Text("Pick a DynamX CSV, or a .dexp + .ass pair, to see your data here.", size=14,
                              color=C.ON_SURFACE_VARIANT)
        self.loading = ft.ProgressRing(width=18, height=18, stroke_width=2.5, visible=False)
        head = ft.Row([
            ft.Container(ft.Icon(ft.Icons.INSIGHTS, color=C.ON_PRIMARY, size=20), width=36, height=36,
                         border_radius=10, bgcolor=C.PRIMARY, alignment=ft.Alignment.CENTER),
            ft.Column([self.ds_title, self.ds_sub], spacing=0, expand=True),
            self.loading,
        ], spacing=12, vertical_alignment=ft.CrossAxisAlignment.CENTER)

        self.t_pep = StatTile("Peptides", ft.Icons.VIEW_STREAM_OUTLINED)
        self.t_time = StatTile("Time points", ft.Icons.SCHEDULE)
        self.t_cov = StatTile("Sequence coverage", ft.Icons.DONUT_LARGE)
        self.t_red = StatTile("Redundancy", ft.Icons.LAYERS_OUTLINED,
                              tooltip="Peptides covering each residue (mean over covered residues)")
        self.t_len = StatTile("Peptide length", ft.Icons.STRAIGHTEN)
        self.t_miss = StatTile("Missing values", ft.Icons.GRID_OFF)
        self.t_up = StatTile("Uptake range", ft.Icons.WATER_DROP_OUTLINED)
        self.t_ex = StatTile("Used in fit", ft.Icons.FILTER_ALT_OUTLINED)
        tiles = [self.t_pep, self.t_time, self.t_cov, self.t_red, self.t_len, self.t_miss, self.t_up, self.t_ex]
        self.stats_grid = ft.ResponsiveRow([ft.Container(t.control, col={"xs": 6, "lg": 3}) for t in tiles],
                                           spacing=10, run_spacing=10)
        self.notes = ft.Column(spacing=8)
        self.fill_btn = ft.FilledTonalButton("View / fill missing values…", icon=ft.Icons.GRID_ON,
                                             on_click=self._open_fill_from_overview, visible=False)

        # plots
        self.plot_kind = Choice([("curves", "Uptake curves"), ("coverage", "Coverage map"),
                                 ("heatmap", "Uptake heatmap")], "curves", on_change=lambda v: self._plot_opts())
        self.logx = Toggle("Log time axis", True, on_change=lambda v: self._replot())
        self.t_slider_label = ft.Text("", size=14, color=C.ON_SURFACE_VARIANT, width=150)
        self.t_slider = ft.Slider(min=0, max=1, divisions=1, value=0, expand=True,
                                  on_change_end=lambda e: self._replot(), on_change=self._t_label)
        self.t_row = ft.Row([ft.Text("Colour by time", size=14), self.t_slider, self.t_slider_label],
                            visible=False, vertical_alignment=ft.CrossAxisAlignment.CENTER)
        self.plot_view = ImageView(self.app, "Your uptake data will be plotted here", height=540)
        plot_card = section("Uptake data", ft.Icons.SHOW_CHART, [
            ft.Row([self.plot_kind.control, ft.Container(expand=True), self.logx.control],
                   vertical_alignment=ft.CrossAxisAlignment.CENTER),
            self.t_row, self.plot_view.control,
        ])

        # peptide explorer
        self.pep_slider = ft.Slider(min=1, max=2, divisions=1, value=1, expand=True, label="{value}",
                                    on_change=self._pep_slide, on_change_end=self._pep_slide_end)
        self.pep_title = ft.Text("", size=17, weight=ft.FontWeight.W_700)
        self.pep_seq = ft.Row(spacing=2, wrap=True, run_spacing=2)
        self.pep_facts = ft.Column(spacing=4)
        self.pep_use = Toggle("Use this peptide in the fit", True, on_change=self._pep_use_changed)
        self.pep_img = ImageView(self.app, "", height=290)
        pep_card = section("Peptide explorer", ft.Icons.SEARCH, [
            ft.Row([ft.IconButton(ft.Icons.CHEVRON_LEFT, on_click=lambda e: self._step_pep(-1), tooltip="Previous"),
                    self.pep_slider,
                    ft.IconButton(ft.Icons.CHEVRON_RIGHT, on_click=lambda e: self._step_pep(1), tooltip="Next")],
                   vertical_alignment=ft.CrossAxisAlignment.CENTER),
            ft.Row([
                ft.Column([self.pep_title, self.pep_seq, self.pep_facts, self.pep_use.control], spacing=10,
                          expand=4),
                ft.Container(self.pep_img.control, expand=5),
            ], vertical_alignment=ft.CrossAxisAlignment.START, spacing=16),
        ], subtitle="Step through peptides; the selection is highlighted in every plot")

        self.empty = ft.Container(
            ft.Column([
                ft.Icon(ft.Icons.CLOUD_UPLOAD_OUTLINED, size=64, color=C.OUTLINE),
                ft.Text("Load your HDX-MS data", size=20, weight=ft.FontWeight.W_600),
                ft.Text("Pick a DynamX CSV and a state, or a legacy .dexp file with its assignments.\n"
                        "Coverage, peptides, time points and uptake curves appear here instantly.",
                        size=15, color=C.ON_SURFACE_VARIANT, text_align=ft.TextAlign.CENTER),
                ft.Row([ft.FilledTonalButton("Choose DynamX CSV", icon=ft.Icons.TABLE_CHART_OUTLINED,
                                             on_click=self._quick_csv),
                        ft.OutlinedButton("Choose .dexp file", icon=ft.Icons.DESCRIPTION_OUTLINED,
                                          on_click=self._quick_dexp)],
                       alignment=ft.MainAxisAlignment.CENTER),
            ], horizontal_alignment=ft.CrossAxisAlignment.CENTER, spacing=12),
            padding=40, border_radius=16, border=ft.Border.all(1.5, C.OUTLINE_VARIANT),
            alignment=ft.Alignment.CENTER, height=360,
        )
        self.error_box = callout("", "error", visible=False)
        self.content_box = ft.Column([self.stats_grid, self.notes, self.fill_btn, plot_card, pep_card],
                                     spacing=14, visible=False)
        self.overview_col = ft.Column([head, self.error_box, self.empty, self.content_box], spacing=14,
                                      scroll=ft.ScrollMode.AUTO)
        return ft.Container(
            self.overview_col,
            expand=True, padding=ft.Padding.only(left=18, right=22, top=16, bottom=16),
        )

    async def _quick_csv(self, e=None):
        self.mode.value = "dynamx"
        self._mode_changed("dynamx")
        await self.csv._browse()

    async def _quick_dexp(self, e=None):
        self.mode.value = "legacy"
        self._mode_changed("legacy")
        await self.dexp._browse()

    # ── loading ─────────────────────────────────────────────────────────────
    async def _csv_changed(self, path):
        self.state.set_options([])
        self.fmt_chip.visible = False
        if path and os.path.isfile(path):
            try:
                states = await asyncio.to_thread(self._read_states, path)
            except Exception as exc:
                await self.app.alert("Error reading DynamX file", f"Could not read states:\n{exc}", "error")
                self._reload()
                return
            fmt, st = states
            self.state.set_options(st)
            self.fmt_chip.content.value = f"{fmt} format · {len(st)} state{'s' if len(st) != 1 else ''}"
            self.fmt_chip.visible = True
        self.fmt_chip.update()
        self._reload()

    @staticmethod
    def _read_states(path):
        from read import get_dynamix_states
        try:
            fmt = dsm.detect_csv_format(path)
        except ValueError:
            fmt = "unknown"
        return fmt, get_dynamix_states(path)

    async def _dexp_changed(self, path):
        self._reload()
        if self._suppress_nan_prompt or not path or not os.path.isfile(path):
            return
        try:
            from read import read_dexp
            dexp, times = read_dexp(path)
        except Exception as exc:
            await self.app.alert("Error reading Dexp", f"Could not read dexp file:\n{exc}", "error")
            return
        nan_count = int(np.isnan(dexp).sum())
        if not nan_count:
            return
        total = int(dexp.size)
        choice = await self.app.ask(
            "NaN values detected",
            "Your dexp file contains NaN values (missing peptide/time measurements).\n\n"
            f"If you do not fill them, ExPfact can still run and will ignore missing entries, using "
            f"{total - nan_count} points instead of {total}.\n\nDo you want to fill the NaN values now?",
            [("Cancel", None, False), ("Continue", "continue", False), ("Fill…", "fill", True)])
        if choice == "fill":
            await self._open_fill(path, dexp, times)

    async def _open_fill_from_overview(self, e=None):
        if self.mode.value != "legacy" or not self.dexp.value:
            await self.app.alert("Legacy input only",
                                 "Missing values can be edited for .dexp input. For DynamX input, convert the "
                                 "CSV with Utilities → Process DynamX first.", "info")
            return
        from read import read_dexp
        dexp, times = read_dexp(self.dexp.value)
        await self._open_fill(self.dexp.value, dexp, times)

    async def _open_fill(self, path, dexp, times):
        out_prefix = self.out.value
        if out_prefix:
            p = Path(out_prefix)
            if not p.is_absolute():
                p = Path.cwd() / p
            output_dir = str(p.parent)
        else:
            output_dir = str(Path.cwd())
        try:
            temp, ph = float(self.temp.value), float(self.ph.value)
        except ValueError:
            temp, ph = 300.0, 7.0
        res = await dialogs.dexp_fill(self.app, dexp=dexp, times=times, source_path=path, output_dir=output_dir,
                                      seq_file=self.seq.value, ass_file=self.ass.value, temperature=temp, pH=ph)
        if not res:
            return
        if res.get("seq"):
            self.seq.value = res["seq"]
        if res.get("ass"):
            self.ass.value = res["ass"]
        if "temp" in res:
            self.temp.value = res["temp"]
            self.ph.value = res["ph"]
        self._suppress_nan_prompt = True
        try:
            self.dexp.value = res["path"]
        finally:
            self._suppress_nan_prompt = False
        self._reload()
        await self.app.alert("Saved", f"Filled dexp saved and selected:\n{res['path']}", "info")

    def _reload(self):
        self._gen += 1
        self.app.page.run_task(self._load, self._gen)

    def _load_args(self):
        if self.mode.value == "dynamx":
            csv, state = self.csv.value, self.state.value
            if not csv or not os.path.isfile(csv) or not state:
                return None
            d2o = None
            if self.norm.value == "1":
                if not self.d2o.valid:
                    return None
                d2o = float(self.d2o.value)
            return ("dynamx", csv, state, self.norm.value, d2o, self.time_unit.value, self.seq.value,
                    int(self.nterm.value))
        dexp, ass = self.dexp.value, self.ass.value
        if not (dexp and ass and os.path.isfile(dexp) and os.path.isfile(ass)):
            return None
        return ("dexp", dexp, ass, self.seq.value, int(self.nterm.value))

    async def _load(self, gen: int):
        await asyncio.sleep(0.15)  # debounce bursts of changes
        if gen != self._gen:
            return
        args = self._load_args()
        if args is None:
            self.loading.visible = False
            _safe_update(self.loading)
            self._set_dataset(None)
            return
        self.loading.visible = True
        _safe_update(self.loading)
        try:
            if args[0] == "dynamx":
                ds = await asyncio.to_thread(dsm.load_dynamx, *args[1:])
            else:
                ds = await asyncio.to_thread(dsm.load_dexp, *args[1:])
            err = None
        except Exception as exc:
            ds, err = None, str(exc)
        if gen != self._gen:
            return   # a newer load owns the spinner and will hide it
        self.loading.visible = False
        _safe_update(self.loading)
        self._set_dataset(ds, err)

    def _dataset_key(self, ds: dsm.Dataset):
        """What makes two loads 'the same dataset' for peptide exclusions."""
        src = (self.csv.value, ds.state) if ds.source == "dynamx" else (self.dexp.value, self.ass.value)
        return (ds.source, *src, ds.n_peptides, ds.assignments.tobytes())

    def _set_dataset(self, ds: Optional[dsm.Dataset], err: Optional[str] = None):
        self.ds = ds
        self.app.set_run_blocked(
            self.run_btn,
            "Load data first" if ds is None
            else ("Cannot fit these inputs: " + "; ".join(ds.issues)) if ds.issues else None)
        self.error_box.visible = bool(err)
        if err:
            self.error_box.data.value = f"Could not load the data: {err}"
        if ds is None:
            self.summary = None
            self.empty.visible = not err
            self.content_box.visible = False
            self.ds_title.value = "No data loaded"
            self.ds_sub.value = "Pick a DynamX CSV, or a .dexp + .ass pair, to see your data here."
            _safe_update(self.control)
            return
        key = self._dataset_key(ds)
        src = self.csv.value if ds.source == "dynamx" else self.dexp.value
        pending, self._exclusions_for = self._exclusions_for, None
        if pending:
            # exclusions restored from a settings file belong to that run's data file only
            stale = not (src and os.path.abspath(src) == os.path.abspath(pending))
        else:
            stale = self._ds_key is not None and key != self._ds_key
        if stale and self.excluded:
            # exclusions are peptide numbers of one dataset; never carry them to another
            self.excluded = []
            self._exclusion_changed()
            self.app.toast("Peptide exclusions cleared for the new dataset.", "info")
        self._ds_key = key
        if ds.source == "dexp":
            scale_key = (self.dexp.value,)
            if scale_key != self._scale_key:
                # preset the scale from the values each time a different file is loaded
                self._scale_key = scale_key
                self.dexp_scale.value = ds.uptake_unit
                self._scale_guessed = ds.uptake_unit == "fraction"
                _safe_update(self.dexp_scale.control)
        self.summary = dsm.summarize(ds, self.excluded)
        self.empty.visible = False
        self.content_box.visible = True
        self.ds_title.value = ds.source_label + (f"  ·  {ds.state}" if ds.state else "")
        bits = []
        if ds.source == "dynamx":
            bits.append(f"DynamX {ds.csv_format} export, {ds.n_states} state{'s' if ds.n_states != 1 else ''}")
            bits.append(f"normalization {self.norm.value}")
        else:
            bits.append("legacy .dexp + .ass")
        bits.append("uptake in Da" if ds.uptake_unit == "Da" else "fractional uptake")
        if ds.issues:
            bits.append("not ready to fit")
        if not ds.sequence:
            bits.append("no sequence loaded")
        self.ds_sub.value = " · ".join(bits)
        # sliders
        n_t = max(ds.n_times, 1)
        self.t_slider.max = max(n_t - 1, 1)
        self.t_slider.divisions = max(n_t - 1, 1)
        self.t_slider.value = n_t - 1 if ds.n_times else 0
        self._t_label()
        self.pep_slider.max = max(ds.n_peptides, 2)
        self.pep_slider.divisions = max(ds.n_peptides - 1, 1)
        if self.sel is None or self.sel >= ds.n_peptides:
            self.sel = 0
        self.pep_slider.value = self.sel + 1
        self._render_stats()
        self._render_peptide(update=False)
        self.control.update()
        self.app.page.run_task(self._render_plot)

    # ── rendering ───────────────────────────────────────────────────────────
    def _render_stats(self):
        ds, s = self.ds, self.summary
        self.t_pep.set(f"{s.n_used}", f"of {s.n_peptides} · {s.pep_len_min}–{s.pep_len_max} residues long")
        self.t_time.set(f"{s.n_times}", f"{dsm.fmt_time(float(np.nanmin(s.times)))} – "
                                        f"{dsm.fmt_time(float(np.nanmax(s.times)))} {ds.time_unit}"
                        if s.n_times else "")
        cov_color = OK if s.coverage_pct >= 90 else (WARN if s.coverage_pct >= 70 else ERR)
        self.t_cov.set(f"{s.coverage_pct:.1f}%",
                       f"{s.covered}/{s.seq_len} residues" + ("" if s.seq_len_known else " (to last peptide end)"),
                       cov_color)
        self.t_red.set(f"{s.mean_redundancy:.1f}×", f"max {s.max_redundancy} peptides per residue")
        self.t_len.set(f"{s.pep_len_mean:.1f}", f"mean length · {s.pep_len_min}–{s.pep_len_max} aa")
        pct = 100 * s.n_missing / s.n_values if s.n_values else 0
        self.t_miss.set(f"{s.n_missing}", f"{pct:.1f}% of {s.n_values} values",
                        WARN if s.n_missing else OK)
        unit = "Da" if ds.uptake_unit == "Da" else ""
        self.t_up.set(f"{s.uptake_min:.2f} – {s.uptake_max:.2f} {unit}".strip(),
                      "fraction deuterated" if ds.uptake_unit == "fraction" else "absolute deuterons")
        used = s.n_used
        self.t_ex.set(f"{used}/{s.n_peptides}", f"{s.excluded} excluded" if s.excluded else "all peptides used",
                      ACCENT if s.excluded else None)

        notes = []
        for n in ds.issues:
            notes.append(callout(f"Cannot fit these inputs: {n}", "error"))
        for n in ds.notes:
            notes.append(callout(n, "warn"))
        if s.gaps:
            notes.append(callout(f"{len(s.gaps)} uncovered region{'s' if len(s.gaps) != 1 else ''}: "
                                 f"{dsm.fmt_ranges(s.gaps)}. Residues there get no constraint from the data.",
                                 "info"))
        if s.n_missing:
            notes.append(callout(f"{s.n_missing} missing uptake values. ExPfact ignores them, or you can fill "
                                 "them first.", "warn"))
        if ds.sequence and s.n_prolines:
            notes.append(callout(f"Sequence: {len(ds.sequence)} residues, {s.n_prolines} prolines "
                                 "(no exchangeable amide).", "info"))
        self.notes.controls = notes
        self.fill_btn.visible = bool(s.n_missing) and self.mode.value == "legacy"
        _safe_update(self.notes, self.fill_btn)

    def _plot_opts(self):
        set_visible(self.plot_kind.value == "coverage", self.t_row)
        self.logx.disabled = self.plot_kind.value != "curves"
        self._replot()

    def _t_label(self, e=None):
        if self.ds is not None and self.ds.n_times:
            i = int(round(self.t_slider.value))
            self.t_slider_label.value = f"t = {self.ds.times[i]:.3g} {self.ds.time_unit}"
            if e is not None:
                self.t_slider_label.update()

    def _replot(self):
        self.app.page.run_task(self._render_plot)

    async def _render_plot(self):
        if self.ds is None:
            return
        self._plot_gen += 1
        gen = self._plot_gen
        ds, s, sel, dark = self.ds, self.summary, self.sel, self.app.plot_dark()
        kind, logx = self.plot_kind.value, self.logx.value
        t_idx = int(round(self.t_slider.value)) if ds.n_times else 0
        excl = list(self.excluded)
        self.plot_view.busy(True)
        try:
            if kind == "curves":
                png = await asyncio.to_thread(plots.uptake_curves, ds, sel, logx, dark, excl)
                title = "Uptake curves"
            elif kind == "coverage":
                png = await asyncio.to_thread(plots.coverage_map, ds, s, t_idx, sel, dark, excl)
                title = "Coverage map"
            else:
                png = await asyncio.to_thread(plots.uptake_heatmap, ds, dark, sel)
                title = "Uptake heatmap"
            pep_png = await asyncio.to_thread(plots.peptide_detail, ds, sel, logx, dark) if sel is not None else None
        except Exception as exc:
            self.plot_view.busy(False)
            self.plot_view.placeholder(f"Could not draw the plot: {exc}")
            return
        if gen != self._plot_gen:
            return
        self.plot_view.busy(False)
        self.plot_view.show(png, title)
        self.pep_img.show(pep_png, f"Peptide {sel + 1}" if sel is not None else "")

    def _render_peptide(self, update: bool = True):
        ds = self.ds
        if ds is None or self.sel is None:
            return
        i = self.sel
        idx, s, e = (int(x) for x in ds.assignments[i])
        seq = ds.peptide_seq(i)
        n_term = int(self.nterm.value)
        self.pep_title.value = f"Peptide {idx}  ·  residues {s}–{e}"
        chips = []
        for k, aa in enumerate(seq):
            excluded_aa = k < n_term
            is_pro = aa.upper() == "P"
            chips.append(ft.Container(
                ft.Text(aa, size=14, font_family="monospace", weight=ft.FontWeight.W_600,
                        color=C.ON_SURFACE_VARIANT if (excluded_aa or is_pro) else C.ON_PRIMARY_CONTAINER),
                width=20, height=24, alignment=ft.Alignment.CENTER, border_radius=5,
                bgcolor=C.SURFACE_CONTAINER_HIGHEST if (excluded_aa or is_pro) else C.PRIMARY_CONTAINER,
                tooltip=f"{aa}{s + k}" + (" · N-terminal, not counted" if excluded_aa else "")
                + (" · proline, no amide H" if is_pro and not excluded_aa else ""),
            ))
        self.pep_seq.controls = chips or [ft.Text("Load a sequence file to see residues.", size=14,
                                                  color=C.ON_SURFACE_VARIANT)]
        n_ex = None
        if seq:
            n_ex = sum(1 for k, aa in enumerate(seq) if k >= n_term and aa.upper() != "P")
        vals = ds.dexp[i]
        finite = vals[np.isfinite(vals)]
        unit = " Da" if ds.uptake_unit == "Da" else ""
        facts = [
            ("Length", f"{e - s + 1} residues"),
            ("Exchangeable amides", f"{n_ex}" if n_ex is not None else "— (needs sequence)"),
            ("Uptake", f"{finite.min():.3f} → {finite.max():.3f}{unit}" if finite.size else "no data"),
            ("Missing points", f"{int(np.isnan(vals).sum())} of {len(vals)}"),
        ]
        self.pep_facts.controls = [
            ft.Row([ft.Text(k, size=14, color=C.ON_SURFACE_VARIANT, width=140), ft.Text(v, size=14)], spacing=6)
            for k, v in facts]
        self.pep_use.value = idx not in self.excluded
        if update:
            for c in (self.pep_title, self.pep_seq, self.pep_facts):
                c.update()

    def _pep_slide(self, e):
        if self.ds is None:
            return
        i = int(round(e.control.value)) - 1
        if 0 <= i < self.ds.n_peptides and i != self.sel:
            self.sel = i
            self._render_peptide()

    def _pep_slide_end(self, e):
        self._replot()

    def _step_pep(self, d: int):
        if self.ds is None:
            return
        self.sel = int(np.clip((self.sel or 0) + d, 0, self.ds.n_peptides - 1))
        self.pep_slider.value = self.sel + 1
        self.pep_slider.update()
        self._render_peptide()
        self._replot()

    def _pep_use_changed(self, use: bool):
        if self.ds is None or self.sel is None:
            return
        idx = int(self.ds.assignments[self.sel][0])
        s = set(self.excluded)
        (s.discard if use else s.add)(idx)
        self.excluded = sorted(s)
        self._exclusion_changed()

    async def on_theme_changed(self):
        await self._render_plot()

    # ════════════════════════════════════════════════════════════════════════
    # settings file
    # ════════════════════════════════════════════════════════════════════════
    async def _load_settings_file(self, e=None):
        path = await self.app.pick("file", title="Load settings file", exts=["txt"])
        if not path:
            return
        try:
            from read import read_fitting_settings
            cfg = read_fitting_settings(path)
        except Exception as exc:
            await self.app.alert("Error loading settings", f"Could not parse settings file:\n{exc}", "error")
            return
        await self._populate(cfg)
        self.app.toast(f"Loaded settings from {os.path.basename(path)}", "ok")

    async def _populate(self, cfg: dict):
        if cfg.get("dynamix_file"):
            self.mode.value = "dynamx"
            self._mode_changed("dynamx")
            self.csv.value = cfg["dynamix_file"]
            await self._csv_changed(cfg["dynamix_file"])
            if cfg.get("dynamix_state"):
                self.state.value = cfg["dynamix_state"]
            if cfg.get("dynamix_norm_method") in ("1", "2", "3"):
                self.norm.value = cfg["dynamix_norm_method"]
                self._norm_changed(self.norm.value, reload=False)
            if cfg.get("dynamix_d2o_perc") is not None:
                self.d2o.value = cfg["dynamix_d2o_perc"]
            if cfg.get("dynamix_input_time_unit") in ("min", "sec", "hr"):
                self.time_unit.value = cfg["dynamix_input_time_unit"]
        elif cfg.get("dexp_file"):
            self.mode.value = "legacy"
            self._mode_changed("legacy")
            self._suppress_nan_prompt = True
            self.dexp.value = cfg["dexp_file"]
            self._suppress_nan_prompt = False
            self.dexp_scale.value = cfg.get("dexp_scale") or "Da"
            self._scale_key = (self.dexp.value,)
            self._scale_guessed = False
        if cfg.get("assignments"):
            self.ass.value = cfg["assignments"]
        if cfg.get("sequence_file"):
            self.seq.value = cfg["sequence_file"]
        wf = cfg.get("weights_file")
        self.weights_on.value = bool(wf)
        self.weights.disabled = not wf
        if wf:
            self.weights.value = wf
        if cfg.get("output"):
            self.out.value = cfg["output"]
        for key, field in (("temperature", self.temp), ("pH", self.ph), ("harmonic_factor", self.harm),
                           ("n_rep", self.rep), ("n_cores", self.ncores)):
            if cfg.get(key) is not None:
                field.value = cfg[key]
        self.nterm.value = "2" if cfg.get("n_term_exclude", 1) == 2 else "1"
        ex = cfg.get("exclude")
        self.excluded = [int(x) for x in ex.split(",")] if ex else []
        self._exclusion_changed()
        # these exclusions belong to the run's own data file: keep them when it loads
        self._exclusions_for = cfg.get("dynamix_file") or cfg.get("dexp_file")

        self.pfact_on.value = False
        self.rand_on.value = False
        pf, rs = cfg.get("pfact"), cfg.get("random_search_steps", 0)
        if pf:
            self.pfact_on.value = True
            self.pfact.value = pf
            if cfg.get("perturb_std") is not None:
                self.perturb_on.value = True
                self.perturb_std.value = cfg["perturb_std"]
                if cfg.get("perturb_dist"):
                    self.perturb_dist.value = cfg["perturb_dist"]
            else:
                self.perturb_on.value = False
        elif rs and rs > 0:
            self.rand_on.value = True
            self.rand.value = rs
        self._init_changed()

        if cfg.get("method"):
            self.method.value = cfg["method"]
        if cfg.get("tolerance") is not None:
            self.tol.value = cfg["tolerance"]

        self.bx_on.value = bool(cfg.get("bx_correct"))
        if cfg.get("bx_correct"):
            mode = cfg.get("bx_mode")
            self.bx_mode.value = "joint" if mode == "joint" else "maxd"
            if cfg.get("maxd_file"):
                self.bx_src.value = "file"
                self.bx_maxd.value = cfg["maxd_file"]
            else:
                self.bx_src.value = "last"
            if cfg.get("quench_pH") is not None:
                self.q_ph.value = cfg["quench_pH"]
            if cfg.get("quench_temp") is not None:
                self.q_temp.value = cfg["quench_temp"]
            if cfg.get("tau_lower") is not None:
                self.tau_lo.value = cfg["tau_lower"] * 60.0
            if cfg.get("tau_upper") is not None:
                self.tau_hi.value = cfg["tau_upper"] * 60.0
            if mode == "joint":
                self.bx_drop.value = bool(cfg.get("bx_joint_drop_last"))
        self._bx_toggled()
        self.control.update()
        ref = cfg.get("kint_reference")
        if ref and ref != self.app.settings.kint_reference:
            await self.app.alert(
                "Different kint reference",
                f"This run used the {ref} intrinsic-rate reference, but Settings is set to "
                f"{self.app.settings.kint_reference}. Change it in Settings to reproduce the run.", "warn")

    # ════════════════════════════════════════════════════════════════════════
    # run
    # ════════════════════════════════════════════════════════════════════════
    def build_args(self, run_dir: Optional[str] = None) -> List[str]:
        """exPfact.py arguments. Raises ValueError on bad input.

        *run_dir* is the per-run folder the fit runs in; input paths are made
        absolute so they resolve from there.
        """
        s = self.app.settings
        n_term = self.nterm.value
        use_dynamix = self.mode.value == "dynamx"
        ab = os.path.abspath
        out = (self.out.value or "").strip()
        if not out or os.sep in out or (os.altsep and os.altsep in out):
            raise ValueError("Output prefix is required and must be a plain name (no folder).")
        if use_dynamix:
            missing = [n for n, v in (("DynamX CSV file", self.csv.value), ("Sequence file", self.seq.value))
                       if not v]
            if missing:
                raise ValueError("Missing required fields: " + ", ".join(missing))
            norm = self.norm.value
            args = ["--dynamix", ab(self.csv.value), "--norm_method", norm,
                    "--input_time_unit", self.time_unit.value, "--seq", ab(self.seq.value),
                    "--dynamix-format", (self.ds.csv_format if self.ds is not None and self.ds.csv_format
                                         else "auto")]
            if self.state.value:
                args += ["--state", self.state.value]
            if norm == "1":
                args += ["--d2o_perc", str(float(self.d2o.value))]
        else:
            if not all([self.dexp.value, self.ass.value, self.seq.value]):
                raise ValueError("Dexp, Assignments and Sequence files are required.")
            args = ["--dexp", ab(self.dexp.value), "--ass", ab(self.ass.value), "--seq", ab(self.seq.value),
                    "--dexp-scale", self.dexp_scale.value]

        args += [
            "--temp", str(float(self.temp.value)),
            "--pH", str(float(self.ph.value)),
            "--harm", f"{float(self.harm.value):.10e}",
            "--rep", str(int(self.rep.value)),
            "--ncores", str(int(self.ncores.value)),
            "--out", out,
            "--n-term-exclude", n_term,
            "--kint-reference", s.kint_reference,
        ]
        if run_dir:
            args += ["--base", run_dir]
        if self.pfact_on.value and self.pfact.value:
            args += ["--pfact", ab(self.pfact.value)]
            if self.perturb_on.value:
                args += ["--perturb-std", str(float(self.perturb_std.value)),
                         "--perturb-dist", self.perturb_dist.value]
        if self.rand_on.value:
            args += ["--rand", str(int(self.rand.value))]
        if self.weights_on.value and self.weights.value:
            args += ["--weights", ab(self.weights.value)]
        if self.excluded:
            args += ["--exclude", ",".join(str(i) for i in self.excluded)]
        args += ["--method", self.method.value, "--tol", f"{float(self.tol.value):.1e}"]
        args += ["--lower-bound", str(s.pfact_lower_bound), "--upper-bound", str(s.pfact_upper_bound)]
        if self.anneal_on.value:
            if not self.anneal_path:
                raise ValueError("Annealing is enabled but not configured. Click 'Configure…' first.")
            args += ["--anneal-config", self.anneal_path]

        if self.bx_on.value:
            if not use_dynamix and self.dexp_scale.value == "fraction":
                raise ValueError("Back-exchange correction fits raw uptake in Da, so it cannot use a "
                                 "fractional .dexp. Set the uptake scale to 'Absolute uptake (Da)' or turn "
                                 "back-exchange correction off.")
            joint_drop_last = False
            if self.bx_mode.value == "maxd":
                bx_mode = "maxd"
                maxd_path = ""
                if self.bx_src.value == "file":
                    maxd_path = self.bx_maxd.value
                    if not maxd_path:
                        raise ValueError("You selected 'MaxD file' but no file was provided. Browse for a .mxd "
                                         "file or switch to 'Last timepoint as MaxD'.")
            else:
                bx_mode, maxd_path = "joint", ""
                joint_drop_last = self.bx_drop.value
            if use_dynamix and "--norm_method" in args:
                args[args.index("--norm_method") + 1] = "3"
            if use_dynamix and "--d2o_perc" in args:
                i = args.index("--d2o_perc")
                del args[i:i + 2]
            args += [
                "--bx-correct", "--bx-mode", bx_mode,
                "--quench-ph", f"{float(self.q_ph.value):.4f}",
                "--quench-temp", f"{float(self.q_temp.value):.4f}",
                "--tau-lower", f"{float(self.tau_lo.value) / 60.0:.6f}",
                "--tau-upper", f"{float(self.tau_hi.value) / 60.0:.6f}",
            ]
            if maxd_path:
                args += ["--maxd", ab(maxd_path)]
            if joint_drop_last:
                args.append("--bx-joint-drop-last")
        return args

    async def _preview(self, e=None):
        try:
            run_dir = self._next_run_dir((self.out.value or "").strip())
            args = self.build_args(run_dir)
        except ValueError as exc:
            await self.app.alert("Cannot build command", str(exc), "warn")
            return
        from services.runner import script_path
        q = lambda a: f'"{a}"' if " " in a else a
        # the run folder is created when Run is pressed
        make = (f"mkdir {q(run_dir)} 2>NUL & cd /d {q(run_dir)}" if os.name == "nt"
                else f"mkdir -p {q(run_dir)} && cd {q(run_dir)}")
        cmd = f"{make}\n{q(sys.executable)} {q(script_path('exPfact.py'))} " + " ".join(q(a) for a in args)
        await self.app._dialog("Command preview", ft.Container(
            ft.Text(cmd, font_family="monospace", size=14, selectable=True), padding=12, border_radius=10,
            bgcolor=C.SURFACE_CONTAINER_HIGHEST), [("Close", None, True)], icon=ft.Icons.CODE, width=760)

    async def primary_action(self):
        await self._run()

    def _next_run_dir(self, prefix: str) -> str:
        """results/<prefix>, or <prefix>_2, _3… when that folder already holds files."""
        root = os.path.abspath(self.app.settings.results_dir)
        base = os.path.join(root, prefix)
        cand, n = base, 1
        while os.path.isdir(cand) and os.listdir(cand):
            n += 1
            cand = f"{base}_{n}"
        return cand

    def _new_run_dir(self, prefix: str) -> str:
        cand = self._next_run_dir(prefix)
        os.makedirs(cand, exist_ok=True)
        return cand

    async def _run(self, e=None):
        try:
            self.build_args()   # validate the form before creating a folder
        except ValueError as exc:
            await self.app.alert("Input error", str(exc), "warn")
            return
        if self.ds is None:
            await self.app.alert("Data not loaded",
                                 "The input data could not be loaded (see the overview on the right). "
                                 "Fix the inputs before running.", "warn")
            return
        if self.ds.issues:
            await self.app.alert("Cannot fit these inputs", "\n".join(self.ds.issues), "warn")
            return
        if self.app.runner.busy:
            self.app.toast("Another process is already running.", "warn")
            return
        if self.mode.value != "dynamx" and self.dexp_scale.value == "fraction" and self._scale_guessed:
            if not await self.app.confirm(
                    "Fit as fractional uptake?",
                    "Every uptake value in this .dexp is at most 1, so the uptake scale was set to "
                    "'Fraction': each peptide's values will be multiplied by its amide count before "
                    "fitting. If these values are really daltons, choose Cancel and set the scale to "
                    "'Absolute uptake (Da)'.", yes="Fit as fraction"):
                return
            self._scale_guessed = False
        out = self.out.value.strip()
        run_dir = self._new_run_dir(out)
        args = self.build_args(run_dir)
        for cb in self.run_listeners:
            cb(run_dir, out)
        self.app.console.write(f"Run folder: {run_dir}", "info")
        anneal = bool(self.anneal_on.value and self.anneal_path)
        self.app.run_script("exPfact.py", args, cwd=run_dir,
                            progress=self._progress_watcher(time.time(), run_dir),
                            on_finish=lambda r: self._fit_finished(r, run_dir, out, anneal))

    async def _fit_finished(self, result, run_dir: str, prefix: str, anneal: bool):
        """A plain fit builds its ensemble files at once, so DIVE can open the folder.
        (Annealing builds them per stage itself.)"""
        if not result.ok or anneal:
            return
        self.app.console.write("Building the replicate ensemble (descriptive_statistics.py, all replicates)…",
                               "info")
        kept = _kept_replicates(run_dir, prefix)

        def done(r):
            if not r.ok:
                self.app.console.write("Could not build the ensemble; run Utilities → Statistics on the run "
                                       "folder.", "err")
            elif kept is not None and kept < DIVE_MIN_REPLICATES:
                self.app.console.write(
                    f"Statistics written to {run_dir}, but only {kept} replicate(s) were kept; DIVE's "
                    f"ensemble analyses need at least {DIVE_MIN_REPLICATES}.", "warn")
            else:
                self.app.console.write(f"Ensemble ready: open {run_dir} in DIVE.", "ok")

        self.app.run_script("descriptive_statistics.py", ["--res", prefix, "--top", "100"], cwd=run_dir,
                            on_finish=done)

    def _progress_watcher(self, start: float, run_dir: str):
        """What to count while this fit runs: annealing stages, or the replicates of a plain fit."""
        from services.progress import AnnealWatcher, FitWatcher
        out = self.out.value.strip()
        if not out:
            return None
        cores = int(self.ncores.value)
        if self.anneal_on.value and self.anneal_path:
            return AnnealWatcher.from_config(self.anneal_path, start, out, cores, base_dir=run_dir)
        return FitWatcher(run_dir, out, int(self.rep.value), start, cores)


def _kept_replicates(run_dir: str, prefix: str) -> Optional[int]:
    """Replicates the fit kept (converged), from <prefix>_run.json; None if unknown."""
    import json
    try:
        with open(os.path.join(run_dir, f"{prefix}_run.json")) as fh:
            return int(json.load(fh)["replicates"]["kept"])
    except (OSError, ValueError, KeyError, TypeError):
        return None
