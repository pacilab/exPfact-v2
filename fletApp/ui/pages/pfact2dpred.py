"""
Pfact → Dpred page.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Runs python/pfact2dpred.py with the same arguments as the PyQt
    Pfact2DpredTab and lists the predicted-uptake files it writes.
"""

from __future__ import annotations

import flet as ft

from ui.outputs import OutputsPanel
from ui.widgets import (Check, Choice, FileField, NumberField, TextInput, about_card, action_bar, run_button,
                        section, tool_layout)

PH_TIP = ("Used as-is — no D2O/pD correction is applied internally. If your pH-meter reading needs "
          "correction (e.g. pD = pH_read + 0.4), apply it before entering this value.")


class Pfact2DpredPage:
    nav_label = "Pfact → Dpred"
    title = "Predict deuterium uptake"
    subtitle = "Forward model: protection factors → peptide uptake curves"
    icon = ft.Icons.TIMELINE_OUTLINED
    selected_icon = ft.Icons.TIMELINE

    def __init__(self, app):
        self.app = app
        self.pfact = FileField(app, "Pfact file  (--pfact)", exts=["pfact", "txt"])
        self.ass = FileField(app, "Assignments file  (--ass)", exts=["ass", "list", "txt"])
        self.times = FileField(app, "Times file  (--times)", exts=["times", "txt", "dat"])
        self.seq = FileField(app, "Sequence file  (--seq)", exts=["seq", "txt"])
        self.temp = NumberField("Temperature  (--temp)", 300.0, min_value=0, max_value=500, suffix="K", expand=True)
        self.ph = NumberField("pH  (--pH)", 7.0, min_value=0, max_value=14, expand=True, tooltip=PH_TIP)
        self.nrep = NumberField("Replicates  (--nrep)", 1, integer=True, min_value=1, max_value=100, expand=True)
        self.eps = NumberField("Noise ε  (--eps)", 0.0, min_value=0, max_value=10, expand=True,
                               tooltip="Gaussian noise std, in the output unit (Da, or fraction with --fraction).")
        self.out = TextInput("Output prefix  (--out)", "dpred_out", expand=True)
        self.nterm = Choice([("1", "Exclude 1st residue"), ("2", "Exclude 1st + 2nd")], "1",
                            label_text="N-terminal exclusion  (--n-term-exclude)")
        self.fraction = Check("Normalized 0–1 output instead of absolute Da  (--fraction)", False)
        self.outputs = OutputsPanel(app)
        self.run_btn = run_button("Predict D-uptake", self._run)
        app.register_run_button(self.run_btn)
        form = [
            section("Inputs", ft.Icons.UPLOAD_FILE_OUTLINED,
                    [self.pfact.control, self.ass.control, self.times.control, self.seq.control]),
            section("Conditions & output", ft.Icons.SCIENCE_OUTLINED, [
                ft.Row([self.temp.control, self.ph.control]), ft.Row([self.nrep.control, self.eps.control]),
                self.out.control, self.nterm.control, self.fraction.control]),
        ]
        side = [self.outputs.control,
                about_card("What this does", [
                    "Computes intrinsic rates for the sequence at the given temperature and pH.",
                    "Predicts each peptide's uptake at the listed times from the protection factors.",
                    "Use ε > 0 with several replicates to add noise and generate synthetic data."])]
        self.control = tool_layout(form, side, action_bar(self.run_btn))

    def _args(self):
        args = [
            "--pfact", self.pfact.value, "--ass", self.ass.value, "--times", self.times.value,
            "--seq", self.seq.value, "--out", self.out.value,
            "--temp", str(float(self.temp.value)), "--pH", str(float(self.ph.value)),
            "--nrep", str(int(self.nrep.value)), "--eps", str(float(self.eps.value)),
            "--n-term-exclude", self.nterm.value,
            "--kint-reference", self.app.settings.kint_reference,
        ]
        if self.fraction.value:
            args.append("--fraction")
        return args

    async def primary_action(self):
        await self._run()

    async def _run(self, e=None):
        try:
            args = self._args()
        except ValueError as exc:
            await self.app.alert("Input error", str(exc), "warn")
            return
        self.outputs.start()
        self.app.run_script("pfact2dpred.py", args,
                            on_finish=lambda r: self.outputs.finish(r, [self.app.settings.results_dir]))
