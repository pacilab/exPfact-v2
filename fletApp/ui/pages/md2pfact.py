"""
MD → Pfact page.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Runs python/MD2Pfact.py (same arguments as the PyQt MD2PfactTab,
    including --json-output) and plots the per-residue ⟨ln P⟩ ± std it
    returns, with a residue inspector.
"""

from __future__ import annotations

import asyncio

import flet as ft
import numpy as np

from services import plots
from ui.outputs import OutputsPanel
from ui.widgets import (FileField, ImageView, NumberField, TextInput, about_card, action_bar, run_button,
                        section, tool_layout)


class MD2PfactPage:
    nav_label = "MD → Pfact"
    title = "Protection factors from MD"
    subtitle = "Estimate ⟨ln P⟩ per residue from a trajectory (Best–Vendruscolo model)"
    icon = ft.Icons.MOVIE_FILTER_OUTLINED
    selected_icon = ft.Icons.MOVIE_FILTER

    def __init__(self, app):
        self.app = app
        self.data = None
        self.pdb = FileField(app, "PDB file  (--pdb)", exts=["pdb"])
        self.dcd = FileField(app, "DCD trajectory  (--dcd)", exts=["dcd"])
        self.bc = NumberField("β_c  (--bc)", 0.35, min_value=0, expand=True, tooltip="Coefficient for heavy contacts")
        self.bh = NumberField("β_h  (--bh)", 2.00, min_value=0, expand=True, tooltip="Coefficient for H-bonds")
        self.step = NumberField("Frame step  (--step)", 100, integer=True, min_value=1, max_value=100000, expand=True)
        self.out = TextInput("Output prefix  (--out)", "md_pfact_results", expand=True)
        self.plot = ImageView(app, "Run the calculation to plot ⟨ln P⟩ per residue", height=470)
        self.res_slider = ft.Slider(min=1, max=2, divisions=1, value=1, expand=True, label="{value}",
                                    on_change=self._inspect, disabled=True)
        self.res_info = ft.Text("", size=15)
        self.outputs = OutputsPanel(app)
        self.run_btn = run_button("Calculate protection factors", self._run)
        app.register_run_button(self.run_btn)
        form = [
            section("Trajectory", ft.Icons.MOVIE_OUTLINED, [self.pdb.control, self.dcd.control],
                    subtitle="Topology and coordinates"),
            section("Model", ft.Icons.FUNCTIONS, [ft.Row([self.bc.control, self.bh.control]),
                                                  ft.Row([self.step.control, self.out.control])],
                    subtitle="ln P = β_c·N_c + β_h·N_h, averaged over frames"),
            about_card("Notes", ["Heavy contacts N_c and hydrogen bonds N_h are counted per residue on every "
                                 "'step'-th frame.", "Results are written to <prefix>.pfact and <prefix>.seq in the results folder (one pair per "
                                 "chain, <prefix>_<chain>.*, for multi-chain systems), ready for Pfact → Dpred."]),
        ]
        side = [
            section("⟨ln P⟩ profile", ft.Icons.SHOW_CHART, [
                self.plot.control,
                ft.Row([ft.Text("Residue", size=14), self.res_slider], vertical_alignment=ft.CrossAxisAlignment.CENTER),
                self.res_info]),
            self.outputs.control,
        ]
        self.control = tool_layout(form, side, action_bar(self.run_btn))

    def _args(self):
        return ["--pdb", self.pdb.value, "--dcd", self.dcd.value, "--out", self.out.value,
                "--bc", str(float(self.bc.value)), "--bh", str(float(self.bh.value)),
                "--step", str(int(self.step.value)), "--json-output"]

    async def primary_action(self):
        await self._run()

    async def _run(self, e=None):
        try:
            args = self._args()
        except ValueError as exc:
            await self.app.alert("Input error", str(exc), "warn")
            return
        if not self.pdb.value or not self.dcd.value:
            await self.app.alert("Input error", "PDB and DCD files are required.", "warn")
            return
        self.plot.placeholder("Calculating…")
        self.outputs.start()
        self.app.run_script("MD2Pfact.py", args, on_finish=self._done)

    async def _done(self, result):
        self.outputs.finish(result, [self.app.settings.results_dir])
        data = result.json
        if result.ok and data and {"residues", "p_avg", "p_std"} <= set(data):
            self.data = data
            await self._draw()
            n = len(data["residues"])
            self.res_slider.max = max(n, 2)
            self.res_slider.divisions = max(n - 1, 1)
            self.res_slider.disabled = False
            self.res_slider.update()
            self._inspect()
        elif not result.ok:
            self.plot.placeholder("The calculation did not finish — see the console for details.")

    async def _draw(self):
        png = await asyncio.to_thread(plots.md_profile, self.data, self.app.plot_dark())
        self.plot.show(png, "⟨ln P⟩ profile")

    def _inspect(self, e=None):
        if not self.data:
            return
        i = int(round(self.res_slider.value)) - 1
        res = np.asarray(self.data["residues"])
        chains = self.data.get("chains") or [""] * len(res)
        if 0 <= i < len(res):
            name = f"{chains[i]}:{int(res[i])}" if chains[i] else f"{int(res[i])}"
            v = self.data["p_avg"][i]
            value = ("non-exchangeable (proline or chain start)" if v is not None and v < 0
                     else f"⟨ln P⟩ = {v:.3f}  ±  {self.data['p_std'][i]:.3f}")
            self.res_info.value = f"Residue {name}:  {value}"
            self.res_info.update()

    async def on_theme_changed(self):
        if self.data:
            await self._draw()
