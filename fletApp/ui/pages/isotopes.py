"""
Isotopic envelopes page.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Runs python/Hisotope.py (fully protonated envelope) and
    python/isotopic_envelope.py (time-dependent envelope, predict or
    compare mode) with the same arguments as the PyQt IsotopesTab.
"""

from __future__ import annotations

import flet as ft

from ui.outputs import OutputsPanel
from ui.widgets import (Choice, FileField, NumberField, TextInput, about_card, action_bar, run_button, section,
                        set_visible, tool_layout)

PH_TIP = ("Used as-is — no D2O/pD correction is applied internally. If your pH-meter reading needs "
          "correction (e.g. pD = pH_read + 0.4), apply it before entering this value.")


class IsotopesPage:
    nav_label = "Isotopes"
    title = "Isotopic envelopes"
    subtitle = "Peptide isotope patterns, protonated and during labeling"
    icon = ft.Icons.BUBBLE_CHART_OUTLINED
    selected_icon = ft.Icons.BUBBLE_CHART

    def __init__(self, app):
        self.app = app
        # Hisotope
        self.h_seq = TextInput("Peptide sequence  (--seq)", "SAMPLE", expand=True)
        self.h_z = NumberField("Charge  (--z)", 3, integer=True, min_value=1, max_value=10, width=130)
        self.h_btn = ft.FilledTonalButton("Calculate", icon=ft.Icons.PLAY_ARROW_ROUNDED, on_click=self._run_h)
        # isotopic_envelope
        self.mode = Choice([("p", "Predict"), ("c", "Compare")], "p", label_text="Mode  (--mode)",
                           on_change=self._mode)
        self.ass = FileField(app, "Assignments file  (--ass)", exts=["ass", "list", "txt"])
        self.seq = FileField(app, "Sequence file  (--seq)", exts=["seq", "txt"])
        self.pfact = FileField(app, "Pfact file  (--pfact)", exts=["pfact", "txt"])
        self.times = FileField(app, "Labeling times file, hours  (--times)", exts=["times", "txt", "dat"])
        self.t_label = NumberField("Labeling temperature  (--T_label)", 300.0, min_value=0, max_value=500,
                                   suffix="K", expand=True)
        self.ph_label = NumberField("Labeling pH  (--pH_label)", 7.0, min_value=0, max_value=14, expand=True,
                                    tooltip=PH_TIP)
        self.pep = NumberField("Peptide index  (--pep)", 1, integer=True, min_value=1, max_value=10000, expand=True)
        self.z = NumberField("Charge  (--z)", 3, integer=True, min_value=1, max_value=10, expand=True)
        self.prefix = TextInput("Output prefix  (--prefix)", "isotope_env_results", expand=True)
        self.t_quench = NumberField("Quench temperature  (--T_quench)", 277.0, min_value=0, max_value=500,
                                    suffix="K", expand=True)
        self.ph_quench = NumberField("Quench pH  (--pH_quench)", 2.5, min_value=0, max_value=14, expand=True)
        self.quench_row = ft.Row([self.t_quench.control, self.ph_quench.control], visible=False)
        self.outputs = OutputsPanel(app)
        self.run_btn = run_button("Calculate / compare envelopes", self._run_env)
        app.register_run_button(self.run_btn, self.h_btn)
        form = [
            section("Fully protonated envelope", ft.Icons.SCATTER_PLOT_OUTLINED,
                    [ft.Row([self.h_seq.control, self.h_z.control]), ft.Row([self.h_btn])],
                    subtitle="Hisotope.py"),
            section("Time-dependent envelope", ft.Icons.STACKED_BAR_CHART, [
                self.mode.control, self.ass.control, self.seq.control, self.pfact.control, self.times.control,
                ft.Row([self.t_label.control, self.ph_label.control]),
                ft.Row([self.pep.control, self.z.control]), self.prefix.control, self.quench_row,
            ], subtitle="isotopic_envelope.py"),
        ]
        side = [self.outputs.control,
                about_card("Modes", ["Predict: envelopes of one peptide over the labeling times from its ln P.",
                                     "Compare: also models back-exchange at the quench conditions."])]
        self.control = tool_layout(form, side, action_bar(self.run_btn))

    def _mode(self, v):
        set_visible(v == "c", self.quench_row)

    async def _run_h(self, e=None):
        try:
            args = ["--seq", self.h_seq.value, "--z", str(int(self.h_z.value))]
        except ValueError as exc:
            await self.app.alert("Input error", str(exc), "warn")
            return
        self.outputs.start()
        self.app.run_script("Hisotope.py", args,
                            on_finish=lambda r: self.outputs.finish(r, [self.app.settings.results_dir]))

    async def primary_action(self):
        await self._run_env()

    async def _run_env(self, e=None):
        mode = self.mode.value
        try:
            args = [
                "--mode", mode, "--ass", self.ass.value, "--seq", self.seq.value, "--pfact", self.pfact.value,
                "--times", self.times.value, "--prefix", self.prefix.value,
                "--T_label", str(float(self.t_label.value)), "--pH_label", str(float(self.ph_label.value)),
                "--pep", str(int(self.pep.value)), "--z", str(int(self.z.value)),
            ]
            if mode == "c":
                args += ["--T_quench", str(float(self.t_quench.value)),
                         "--pH_quench", str(float(self.ph_quench.value))]
        except ValueError as exc:
            await self.app.alert("Input error", str(exc), "warn")
            return
        self.outputs.start()
        self.app.run_script("isotopic_envelope.py", args,
                            on_finish=lambda r: self.outputs.finish(r, [self.app.settings.results_dir]))
