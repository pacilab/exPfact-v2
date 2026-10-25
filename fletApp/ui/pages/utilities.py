"""
Utilities page.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    The utility tools, each running its python/ script with the CLI arguments:
      * DynamX conversions: process_DnXcluster.py, state_to_expfact.py,
        cluster_to_state.py
      * cross_validation.py, descriptive_statistics.py, clustering.py (R)
      * generate_dataset.py
      * ExPfact_to_HXMS.py / HXMS_to_ExPfact.py
"""

from __future__ import annotations

import asyncio
import os

import flet as ft

from ui.outputs import OutputsPanel
from ui.theme import C
from ui.widgets import (Check, Choice, FileField, NumberField, Select, TextInput, about_card,
                        action_bar, callout, run_button, section, set_visible)

PH_TIP = ("Used as-is — no D2O/pD correction is applied internally. If your pH-meter reading needs "
          "correction (e.g. pD = pH_read + 0.4), apply it before entering this value.")
UNITS = [("sec", "sec"), ("min", "min"), ("hr", "hr")]


class _View:
    def layout(self, form, side):
        left = ft.Container(ft.Column(form, spacing=14, scroll=ft.ScrollMode.AUTO), width=580,
                            padding=ft.Padding.only(left=20, right=10, top=4, bottom=16))
        right = ft.Container(ft.Column(side, spacing=14, scroll=ft.ScrollMode.AUTO), expand=True,
                             padding=ft.Padding.only(left=18, right=22, top=4, bottom=16))
        return ft.Row([left, ft.VerticalDivider(width=1, color=C.OUTLINE_VARIANT), right], expand=True, spacing=0,
                      vertical_alignment=ft.CrossAxisAlignment.START)

    def launch(self, script, args, cwd=None):
        self.outputs.start()
        folder = cwd or self.app.settings.results_dir
        self.app.run_script(script, args, cwd=folder,
                            on_finish=lambda r: self.outputs.finish(r, [folder]))


# ── DynamX conversions ─────────────────────────────────────────────────────

class DynamXView(_View):
    def __init__(self, app):
        self.app = app
        self.kind = Choice([("c2e", "Cluster → ExPfact"), ("s2e", "State → ExPfact"), ("c2s", "Cluster → State")],
                           "c2e", label_text="Conversion", on_change=self._kind)
        self.csv = FileField(app, "Input DynamX CSV", exts=["csv"])
        self.in_unit = Choice(UNITS, "min", label_text="Input time unit (CSV)")
        self.out_unit = Choice(UNITS, "hr", label_text="Output time unit")
        self.norm = Select("Normalization method", [("3", "No normalization"),
                                                    ("1", "Theoretical MaxUptake"),
                                                    ("2", "Fully deuterated sample")], "3", expand=True,
                           on_change=self._norm)
        self.d2o = NumberField("D₂O %", 90, integer=True, min_value=0, max_value=100, width=120)
        self.d2o.tf.visible = False          # default is no normalization: no D2O% needed
        self.norm_row = ft.Row([self.norm.control, self.d2o.control])
        self.outputs = OutputsPanel(app, ".dexp / .ass / state CSV files appear here after conversion.")
        self.run_btn = run_button("Convert", self.run, icon=ft.Icons.TRANSFORM)
        self.control = self.layout([
            section("DynamX conversion", ft.Icons.TRANSFORM, [
                self.kind.control, self.csv.control, self.in_unit.control, self.out_unit.control, self.norm_row]),
        ], [self.outputs.control, about_card("Conversions", [
            "Cluster → ExPfact: process_DnXcluster.py writes .dexp, .ass and .seq from a cluster export.",
            "State → ExPfact: state_to_expfact.py does the same from a state export.",
            "Cluster → State: cluster_to_state.py aggregates charge states into a state export."])])

    def _kind(self, v):
        set_visible(v != "c2s", self.norm_row)
        # default output units: cluster→state writes minutes, the others hours
        self.out_unit.value = "min" if v == "c2s" else "hr"
        if v == "s2e":
            self.norm.set_options([("3", "No normalization"), ("1", "Theoretical MaxUptake"),
                                   ("2", "Empirical maximum")], self.norm.value)
        elif v == "c2e":
            self.norm.set_options([("3", "No normalization"), ("1", "Theoretical MaxUptake"),
                                   ("2", "Fully deuterated sample")], self.norm.value)

    def _norm(self, v):
        set_visible(v == "1", self.d2o.control)

    async def run(self, e=None):
        k = self.kind.value
        if not self.csv.value:
            return await self.app.alert("Missing input", "Please select an input CSV file.", "warn")
        if k == "c2s":
            return self.launch("cluster_to_state.py", [self.csv.value, "--input_time_unit", self.in_unit.value,
                                                       "--output_time_unit", self.out_unit.value])
        args = [self.csv.value, "--norm_method", self.norm.value]
        if self.norm.value == "1":
            try:
                args += ["--d2o_perc", str(int(self.d2o.value))]
            except ValueError as exc:
                return await self.app.alert("Input error", str(exc), "warn")
        args += ["--input_time_unit", self.in_unit.value, "--output_time_unit", self.out_unit.value]
        self.launch("process_DnXcluster.py" if k == "c2e" else "state_to_expfact.py", args)


# ── Cross validation ───────────────────────────────────────────────────────

class CVView(_View):
    def __init__(self, app):
        self.app = app
        self.mode = Choice([("dynamx", "DynamX CSV"), ("legacy", "Legacy .dexp + .ass")], "dynamx",
                           label_text="Input mode", on_change=self._mode)
        self.csv = FileField(app, "DynamX CSV  (--dynamix)", exts=["csv"], on_change=self._csv)
        self.fmt = Select("Format  (--dynamix_format)", [("auto", "Detect"), ("cluster", "Cluster"),
                                                          ("state", "State")], "auto",
                          width=180, tooltip="Cluster: raw per-charge-state data (Center/z/MHP columns).\n"
                                             "State: already-aggregated data with a plain Uptake column.")
        self.state = Select("Experimental state  (--state)", [], expand=True)
        self.norm = Select("Normalization  (--norm_method)", [("3", "No normalization (raw Da)"),
                                                              ("1", "Theoretical MaxUptake × D2O%"),
                                                              ("2", "Fully deuterated reference")], "3",
                           expand=True, on_change=lambda v: set_visible(v == "1", self.d2o.control))
        self.d2o = NumberField("D₂O  (--d2o_perc)", 90.0, min_value=0, max_value=100, suffix="%", width=150)
        self.unit = Select("Input time unit", ["min", "sec", "hr"], "min", width=150)
        self.d2o.tf.visible = False          # default is no normalization: no D2O% needed
        self.dyn = ft.Column([self.csv.control, ft.Row([self.fmt.control, self.state.control]),
                              ft.Row([self.norm.control, self.d2o.control]), self.unit.control], spacing=12)
        self.dexp = FileField(app, "Dexp file  (--dexp)", exts=["dexp", "Dexp", "txt"])
        self.ass = FileField(app, "Assignments file  (--ass)", exts=["ass", "list", "txt"])
        self.dexp_scale = Select("Uptake scale of the .dexp  (--dexp-scale)",
                                 [("Da", "Absolute uptake (Da)"), ("fraction", "Fraction 0–1")], "Da", expand=True)
        self.legacy = ft.Column([self.dexp.control, self.ass.control, self.dexp_scale.control], spacing=12,
                                visible=False)
        self.seq = FileField(app, "Sequence file  (--seq)", exts=["seq", "txt"])
        self.temp = NumberField("Temperature  (--temp)", 300.0, min_value=0, max_value=500, suffix="K", expand=True)
        self.ph = NumberField("pH  (--pH)", 7.0, min_value=0, max_value=14, expand=True, tooltip=PH_TIP)
        self.nterm = Choice([("1", "Exclude 1st residue"), ("2", "Exclude 1st + 2nd")], "1",
                            label_text="N-terminal exclusion  (--n-term-exclude)")
        self.cv_out = TextInput("Output prefix  (--out)", "CV", expand=True,
                                tooltip="Results are written to <prefix>_CVtest.res")
        self.outputs = OutputsPanel(app, "Cross-validation curves appear here after a run.")
        self.run_btn = run_button("Run cross validation", self.run)
        self.control = self.layout([
            section("Data", ft.Icons.UPLOAD_FILE_OUTLINED, [self.mode.control, self.dyn, self.legacy,
                                                             self.seq.control]),
            section("Conditions", ft.Icons.SCIENCE_OUTLINED, [ft.Row([self.temp.control, self.ph.control]),
                                                               self.nterm.control, self.cv_out.control],
                    subtitle="Use the same settings as the fit; the kint reference comes from Settings"),
        ], [self.outputs.control, about_card("Cross validation", [
            "Scans the harmonic penalty and scores each value on held-out data, to choose --harm.",
            "15 penalties × one fit per time point, run one after another: expect this to take a while."])])

    def _mode(self, v):
        set_visible(v == "dynamx", self.dyn)
        set_visible(v == "legacy", self.legacy)

    async def _csv(self, path):
        if not path or not os.path.isfile(path):
            return
        try:
            from read import get_dynamix_states
            self.state.set_options(await asyncio.to_thread(get_dynamix_states, path))
        except Exception as exc:
            await self.app.alert("Error reading DynamX file", f"Could not read states:\n{exc}", "error")

    async def run(self, e=None):
        try:
            if self.mode.value == "dynamx":
                if not self.csv.value:
                    return await self.app.alert("Input error", "DynamX CSV file is required.", "warn")
                norm = self.norm.value
                args = ["--dynamix", self.csv.value, "--dynamix_format", self.fmt.value, "--norm_method", norm,
                        "--input_time_unit", self.unit.value]
                if self.state.value:
                    args += ["--state", self.state.value]
                if norm == "1":
                    args += ["--d2o_perc", str(float(self.d2o.value))]
            else:
                if not self.dexp.value or not self.ass.value:
                    return await self.app.alert("Input error", "Dexp and Assignments files are required.", "warn")
                args = ["--dexp", self.dexp.value, "--ass", self.ass.value, "--dexp-scale", self.dexp_scale.value]
            args += ["--seq", self.seq.value, "--temp", str(float(self.temp.value)), "--pH", str(float(self.ph.value)),
                     "--kint-reference", self.app.settings.kint_reference, "--n-term-exclude", self.nterm.value,
                     "--out", (self.cv_out.value or "CV").strip()]
        except ValueError as exc:
            return await self.app.alert("Input error", str(exc), "warn")
        self.launch("cross_validation.py", args)


# ── Descriptive statistics ─────────────────────────────────────────────────

class StatsView(_View):
    def __init__(self, app):
        self.app = app
        self.folder = FileField(app, "Run folder", mode="dir", value=app.settings.results_dir,
                                tooltip="Folder holding the replicate files; set to the last Fit run's folder")
        self.res = TextInput("Results prefix  (--res)", "expfact_out", expand=True,
                             tooltip="Kept in sync with the output prefix on the Fit page")
        self.top = NumberField("Top % of solutions  (--top)", 50, integer=True, min_value=1, max_value=100,
                               width=220)
        self.outputs = OutputsPanel(app, "Summary statistics of the replicate runs appear here.")
        self.run_btn = run_button("Calculate statistics", self.run)
        self.control = self.layout([
            section("Replicate runs", ft.Icons.QUERY_STATS,
                    [self.folder.control, ft.Row([self.res.control]), self.top.control],
                    subtitle="Folder and prefix are synced from the Fit page. A Fit run with several "
                             "replicates already runs this step itself (all replicates)."),
        ], [self.outputs.control])

    async def run(self, e=None):
        if not (self.res.value or "").strip():
            return await self.app.alert("Input error", "A results prefix is required: an empty prefix "
                                        "would match every run in the folder.", "warn")
        folder = self.folder.value or self.app.settings.results_dir
        if not os.path.isdir(folder):
            return await self.app.alert("Folder not found", f"Run folder not found:\n{folder}", "warn")
        try:
            args = ["--res", self.res.value.strip(), "--top", str(int(self.top.value))]
        except ValueError as exc:
            return await self.app.alert("Input error", str(exc), "warn")
        self.launch("descriptive_statistics.py", args, cwd=folder)


# ── Clustering (R) ─────────────────────────────────────────────────────────

class ClusteringView(_View):
    def __init__(self, app):
        self.app = app
        self.ass = FileField(app, "Assignments file  (--ass)", exts=["ass", "list", "txt"])
        self.all_sp = FileField(app, "all.sp data file  (--all_sp)", value="all.sp", must_exist=False)
        self.outputs = OutputsPanel(app, "Cluster assignments and plots appear here.")
        self.run_btn = run_button("Run clustering", self.run)
        self.control = self.layout([
            section("Inputs", ft.Icons.HUB_OUTLINED, [self.ass.control, self.all_sp.control],
                    subtitle="Gaussian-mixture clustering of replicate solutions"),
            callout("Requires R with the 'mclust' package installed.", "info"),
        ], [self.outputs.control])

    async def run(self, e=None):
        args = ["--ass", self.ass.value]
        if self.all_sp.value:
            args += ["--all_sp", self.all_sp.value]
        self.launch("clustering.py", args)


# ── Generate dataset ───────────────────────────────────────────────────────

class GenerateView(_View):
    def __init__(self, app):
        self.app = app
        self.length = NumberField("Protein length", 100, integer=True, min_value=10, max_value=10000, expand=True)
        self.seed = TextInput("Random seed (optional)", hint_text="Leave blank for random", expand=True)
        self.mode = Choice([("Random", "Random peptides"), ("Overlapping", "Overlapping peptides")], "Random",
                           label_text="Peptide generation mode", on_change=self._mode)
        self.min_len = NumberField("Min peptide length", 5, integer=True, min_value=2, max_value=100, expand=True)
        self.max_len = NumberField("Max peptide length", 15, integer=True, min_value=2, max_value=100, expand=True)
        self.count_mode = Choice([("exact", "Exact count"), ("ratio", "Ratio")], "exact",
                                 label_text="Peptide count", on_change=self._count)
        self.num_pep = NumberField("Number of peptides", 100, integer=True, min_value=1, max_value=10000, expand=True)
        self.ratio = NumberField("Peptide ratio (0.7 = 70%)", 0.7, min_value=0.01, max_value=10, expand=True)
        self.ratio.control.visible = False
        self.lnp_mode_r = Choice([("random", "Random ln P"), ("fixed", "Fixed ln P")], "random",
                                 label_text="ln P values",
                                 on_change=lambda v: set_visible(v == "fixed", self.fixed_r.control))
        self.fixed_r = NumberField("Fixed ln P", 10.0, min_value=-100, max_value=100, width=160)
        self.fixed_r.control.visible = False
        self.random_box = ft.Column([ft.Row([self.min_len.control, self.max_len.control]), self.count_mode.control,
                                     ft.Row([self.num_pep.control, self.ratio.control]), self.lnp_mode_r.control,
                                     self.fixed_r.control], spacing=12)
        self.pep_len = NumberField("Peptide length", 2, integer=True, min_value=2, max_value=100, width=180)
        self.lnp_mode_o = Choice([("random", "Random ln P"), ("fixed", "Fixed ln P")], "random",
                                 label_text="ln P values",
                                 on_change=lambda v: set_visible(v == "fixed", self.fixed_o.control))
        self.fixed_o = NumberField("Fixed ln P", 10.0, min_value=-100, max_value=100, width=160)
        self.fixed_o.control.visible = False
        self.overlap_box = ft.Column([self.pep_len.control, self.lnp_mode_o.control, self.fixed_o.control],
                                     spacing=12, visible=False)
        self.outputs = OutputsPanel(app, "Synthetic .seq / .ass / .pfact files appear here.")
        self.run_btn = run_button("Generate dataset", self.run, icon=ft.Icons.AUTO_AWESOME)
        self.control = self.layout([
            section("Protein", ft.Icons.BIOTECH_OUTLINED, [ft.Row([self.length.control, self.seed.control])]),
            section("Peptides", ft.Icons.VIEW_STREAM_OUTLINED, [self.mode.control, self.random_box, self.overlap_box]),
        ], [self.outputs.control, about_card("Synthetic data", [
            "Creates a random sequence, a peptide map and ground-truth ln P values for benchmarking.",
            "Use Pfact → Dpred afterwards to simulate uptake curves."])])

    def _mode(self, v):
        set_visible(v == "Random", self.random_box)
        set_visible(v != "Random", self.overlap_box)

    def _count(self, v):
        set_visible(v == "exact", self.num_pep.control)
        set_visible(v == "ratio", self.ratio.control)

    async def run(self, e=None):
        try:
            args = ["--length", str(int(self.length.value))]
            if self.seed.value:
                args += ["--seed", self.seed.value]
            if self.mode.value == "Random":
                args += ["--min_len", str(int(self.min_len.value)), "--max_len", str(int(self.max_len.value))]
                if self.count_mode.value == "exact":
                    args += ["--num_pep", str(int(self.num_pep.value))]
                else:
                    args += ["--pep_ratio", str(float(self.ratio.value))]
                if self.lnp_mode_r.value == "fixed":
                    args += ["--fixed_lnp", str(float(self.fixed_r.value))]
            else:
                args += ["--peptide_length", str(int(self.pep_len.value))]
                if self.lnp_mode_o.value == "fixed":
                    args += ["--fixed_lnp", str(float(self.fixed_o.value))]
        except ValueError as exc:
            return await self.app.alert("Input error", str(exc), "warn")
        self.launch("generate_dataset.py", args)


# ── HXMS conversion ────────────────────────────────────────────────────────

class HXMSView(_View):
    def __init__(self, app):
        self.app = app
        self.direction = Choice([("h2e", "HXMS → ExPfact"), ("e2h", "ExPfact → HXMS")], "h2e",
                                label_text="Direction", on_change=self._dir)
        # HXMS -> ExPfact
        self.hxms = FileField(app, "HXMS file (.hxms)", exts=["hxms"])
        self.prefix = TextInput("Output prefix", hint_text="Leave blank to use the HXMS file name", expand=True)
        self.coverage = NumberField("Coverage threshold", 0.0, min_value=0, max_value=1, width=180,
                                    tooltip="Minimum fraction of peptide columns present to keep a time row "
                                            "(0 = no filtering)")
        self.norm = Select("Normalization method", ["none", "theoretical", "empirical"], "none", expand=True,
                           tooltip="theoretical: absolute / n_exchangeable\nempirical: absolute / max uptake at "
                                   "final timepoint\nnone: raw absolute deuteron uptake (Da)")
        self.h2e = ft.Column([self.hxms.control, self.prefix.control,
                              ft.Row([self.coverage.control, self.norm.control])], spacing=12)
        # ExPfact -> HXMS
        self.ass = FileField(app, "Assignments file (.ass)", exts=["ass", "list", "txt"])
        self.dexp = FileField(app, "Dexp file (.dexp)", exts=["dexp", "Dexp", "txt"])
        self.seq = FileField(app, "Sequence file (.seq)", exts=["seq", "txt"])
        self.meta = FileField(app, "Metadata file")
        self.env_on = Check("Include envelope file", False, on_change=lambda v: setattr(self.env, "disabled", not v))
        self.env = FileField(app, "Envelope file (.envelope)", exts=["envelope", "txt"])
        self.env.disabled = True
        self.inf = TextInput("Inf token", "inf", width=140)
        self.tfmt = Select("Time format", ["sci", "fixed"], "sci", width=150)
        self.e2h_norm = Select("Uptake scale of the .dexp", [("none", "Absolute Da (ExPfact 2)"),
                                                            ("theoretical", "Fraction 0–1 (legacy)")], "none",
                               expand=True, tooltip="ExPfact 2 .dexp and .Dpred files are absolute Da. Choose "
                                                    "the fraction option only for legacy 0–1 files; they are "
                                                    "multiplied by each peptide's exchangeable-amide count.")
        self.out = FileField(app, "Output file (.hxms)", mode="save", exts=["hxms"],
                             hint_text="Leave blank to auto-generate from the .ass name")
        self.e2h = ft.Column([self.ass.control, self.dexp.control, self.seq.control, self.meta.control,
                              self.env_on.control, self.env.control, ft.Row([self.inf.control, self.tfmt.control]),
                              self.e2h_norm.control, self.out.control], spacing=12, visible=False)
        self.outputs = OutputsPanel(app, "Converted files appear here.")
        self.run_btn = run_button("Convert", self.run, icon=ft.Icons.SWAP_HORIZ)
        self.control = self.layout([
            section("HXMS conversion", ft.Icons.SWAP_HORIZ, [self.direction.control, self.h2e, self.e2h],
                    subtitle="Exchange data with the HXMS community format"),
        ], [self.outputs.control])

    def _dir(self, v):
        set_visible(v == "h2e", self.h2e)
        set_visible(v == "e2h", self.e2h)

    async def run(self, e=None):
        app = self.app
        if self.direction.value == "e2h":
            files = {"Assignments": self.ass.value, "Dexp": self.dexp.value, "Sequence": self.seq.value,
                     "Metadata": self.meta.value}
            if not all(files.values()):
                return await app.alert("Missing required files", "Please provide all required files:\n"
                                       "- Assignments (.ass)\n- Dexp (.dexp)\n- Sequence (.seq)\n- Metadata", "warn")
            for name, p in files.items():
                if not os.path.exists(p):
                    return await app.alert("File not found", f"{name} file not found:\n{p}", "warn")
            args = ["--ass", self.ass.value, "--dexp", self.dexp.value, "--seq", self.seq.value,
                    "--meta", self.meta.value]
            if self.env_on.value and self.env.value and os.path.exists(self.env.value):
                args += ["--envelope", self.env.value]
            args += ["--inf-token", self.inf.value, "--time-format", self.tfmt.value,
                     "--norm-method", self.e2h_norm.value]
            if self.out.value:
                args += ["-o", self.out.value]
            return self.launch("ExPfact_to_HXMS.py", args)
        hx = self.hxms.value
        if not hx:
            return await app.alert("Missing required file", "Please provide the HXMS file (.hxms)", "warn")
        if not os.path.exists(hx):
            return await app.alert("File not found", f"HXMS file not found:\n{hx}", "warn")
        try:
            cov = float(self.coverage.value)
        except ValueError as exc:
            return await app.alert("Input error", str(exc), "warn")
        args = [hx, self.prefix.value or os.path.splitext(os.path.basename(hx))[0],
                "--coverage-threshold", str(cov), "--norm-method", self.norm.value]
        self.launch("HXMS_to_ExPfact.py", args)


# ── page ───────────────────────────────────────────────────────────────────

class UtilitiesPage:
    nav_label = "Utilities"
    title = "Utilities"
    subtitle = "Data conversion, cross validation, statistics and synthetic data"
    icon = ft.Icons.HANDYMAN_OUTLINED
    selected_icon = ft.Icons.HANDYMAN

    def __init__(self, app):
        self.app = app
        self.views = {"dynamx": DynamXView(app), "cv": CVView(app), "stats": StatsView(app),
                      "clustering": ClusteringView(app), "generate": GenerateView(app), "hxms": HXMSView(app)}
        for v in self.views.values():
            app.register_run_button(v.run_btn)
        self.switch = Choice([("dynamx", "DynamX"), ("cv", "Cross validation"), ("stats", "Statistics"),
                              ("clustering", "Clustering"), ("generate", "Generate data"), ("hxms", "HXMS")],
                             "dynamx", on_change=self._switch)
        self.stack = ft.Stack([ft.Container(v.control, expand=True, visible=k == "dynamx")
                               for k, v in self.views.items()], expand=True)
        self.bar_slot = ft.Row([self.views["dynamx"].run_btn])
        self.control = ft.Column([
            ft.Container(self.switch.control, padding=ft.Padding.only(left=20, top=14, bottom=10)),
            self.stack, action_bar(self.bar_slot),
        ], spacing=0, expand=True)

    def _switch(self, key):
        for (k, v), c in zip(self.views.items(), self.stack.controls):
            c.visible = k == key
        self.bar_slot.controls = [self.views[key].run_btn]
        self.control.update()

    def set_results_prefix(self, prefix: str):
        self.views["stats"].res.value = prefix

    def set_run_folder(self, folder: str, prefix: str):
        """Point the statistics view at the folder and prefix of the last Fit run."""
        stats = self.views["stats"]
        stats.folder.value = folder
        stats.res.value = prefix

    async def primary_action(self):
        await self.views[self.switch.value].run()
