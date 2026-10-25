"""
Settings page.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Edits config/settings.json (results/logs folders, ln P bounds, default
    optimizer, kint reference) with auto-save.
"""

from __future__ import annotations

import asyncio
import os

import flet as ft

from services import palettes
from services.settings import KINT_REFERENCES, OPTIMIZERS
from ui.theme import OK, C
from ui.widgets import FileField, NumberField, Select, _safe_update, about_card, callout, section


class SettingsPage:
    nav_label = "Settings"
    title = "Settings"
    subtitle = "Saved automatically to config/settings.json"
    icon = ft.Icons.SETTINGS_OUTLINED
    selected_icon = ft.Icons.SETTINGS
    pinned_bottom = True

    def __init__(self, app):
        self.app = app
        self._save_gen = 0
        self._saved_gen = 0     # the _save_gen whose values are on disk
        self._loading = True
        s = app.settings
        self.results = FileField(app, "Results directory", mode="dir", value=s.get("results_dir"),
                                 must_exist=False, on_change=lambda v: self._save())
        self.logs = FileField(app, "Logs directory", mode="dir", value=s.get("logs_dir"), must_exist=False,
                              on_change=lambda v: self._save())
        self.lower = NumberField("Lower bound (ln P)", s.pfact_lower_bound, min_value=-100, max_value=100,
                                 expand=True, on_change=lambda v: self._save())
        self.upper = NumberField("Upper bound (ln P)", s.pfact_upper_bound, min_value=-100, max_value=100,
                                 expand=True, on_change=lambda v: self._save())
        self.optimizer = Select("Default SciPy optimizer", OPTIMIZERS, s.default_optimizer, expand=True,
                                on_change=lambda v: self._save())
        self.kint = Select("kint reference model", list(KINT_REFERENCES.items()), s.kint_reference, expand=True,
                           on_change=lambda v: self._save(),
                           tooltip="PDLA: Nguyen et al. 2018 corrected reference rates.\n"
                                   "3Ala: Bai et al. 1993 alanine-tripeptide rates.")
        self.bounds_err = callout("The lower bound must be smaller than the upper bound — not saved.", "error",
                                  visible=False)
        self.saved = ft.Text("", size=14, color=OK)
        self.file_t = ft.Text(s.config_file, size=14, color=C.ON_SURFACE_VARIANT, selectable=True)
        body = ft.Column([
            section("Output paths", ft.Icons.FOLDER_OUTLINED, [
                self.results.control, self.logs.control,
                ft.Text("Relative paths are resolved against the project root. Scripts run in the results "
                        "directory; a fit runs in its own folder inside it.", size=14,
                        color=C.ON_SURFACE_VARIANT)]),
            section("ln P bounds", ft.Icons.HEIGHT, [ft.Row([self.lower.control, self.upper.control]),
                                                     self.bounds_err,
                                                     ft.Text("Passed to exPfact.py as --lower-bound / --upper-bound.",
                                                             size=14, color=C.ON_SURFACE_VARIANT)]),
            self._colours_card(),
            section("Default parameters", ft.Icons.TUNE, [ft.Row([self.optimizer.control, self.kint.control]),
                                                          ft.Text("Used by the Fit page.", size=14,
                                                                  color=C.ON_SURFACE_VARIANT)]),
            ft.Row([ft.OutlinedButton("Reset to defaults", icon=ft.Icons.RESTART_ALT, on_click=self._reset),
                    self.saved]),
            about_card("Settings file", [s.config_file,
                                         "Theme and sidebar preferences of this app are stored under 'flet_ui'."],
                       icon=ft.Icons.DESCRIPTION_OUTLINED),
        ], spacing=14, scroll=ft.ScrollMode.AUTO, width=760)
        self.control = ft.Container(body, padding=ft.Padding.only(left=24, top=16, bottom=16, right=24),
                                    alignment=ft.Alignment.TOP_LEFT)
        self._loading = False

    # ── colours ─────────────────────────────────────────────────────────────
    def _colours_card(self) -> ft.Control:
        self.palette_group = ft.RadioGroup(ft.Column([self._palette_row(k, p) for k, p in palettes.PALETTES.items()],
                                                     spacing=8),
                                           value=palettes.current_key(), on_change=self._palette_changed)
        self.accent_row = ft.Row(spacing=10, wrap=True)
        self._render_accents()
        return section("Colours", ft.Icons.PALETTE_OUTLINED, [
            ft.Text("Plot palette", size=15, weight=ft.FontWeight.W_600),
            self.palette_group,
            ft.Text("Used by every plot: residue classes, datasets, highlights and colour maps.", size=14,
                    color=C.ON_SURFACE_VARIANT),
            ft.Text("App colour", size=15, weight=ft.FontWeight.W_600),
            self.accent_row,
        ], subtitle="Applied immediately and remembered")

    @staticmethod
    def _palette_row(key, p) -> ft.Control:
        dots = [ft.Container(width=16, height=16, border_radius=4, bgcolor=c, tooltip=n)
                for n, c in (("Determined", p.classes["determined"]), ("Split", p.classes["split"]),
                             ("Pinned", p.classes["pinned"]), ("Undetermined", p.classes["broad"]))]
        series = [ft.Container(width=10, height=16, border_radius=3, bgcolor=c) for c in p.categorical["light"][:6]]
        return ft.Row([
            ft.Radio(value=key),
            ft.Column([ft.Text(p.label + ("  (default)" if key == palettes.DEFAULT_PALETTE else ""), size=14,
                               weight=ft.FontWeight.W_500),
                       ft.Text(p.note, size=13, color=C.ON_SURFACE_VARIANT)], spacing=0, expand=True),
            ft.Row(dots, spacing=4, tooltip="Residue classes"),
            ft.Row(series, spacing=2, tooltip="Data series"),
        ], spacing=10, vertical_alignment=ft.CrossAxisAlignment.CENTER)

    def _render_accents(self):
        cur = palettes.accent_key()
        self.accent_row.controls = [
            ft.Container(
                ft.Icon(ft.Icons.CHECK, size=18, color="#ffffff") if k == cur else None,
                width=34, height=34, border_radius=17, bgcolor=seed, alignment=ft.Alignment.CENTER,
                tooltip=label, border=ft.Border.all(3, C.ON_SURFACE) if k == cur else None,
                on_click=lambda e, k=k: self._accent_changed(k))
            for k, (label, seed) in palettes.ACCENTS.items()]

    def _palette_changed(self, e):
        self.app.set_colours(palette=e.control.value)
        self.app.toast(f"Plot palette: {palettes.current().label}", "ok")

    def _accent_changed(self, key):
        self.app.set_colours(accent=key)
        self._render_accents()
        _safe_update(self.accent_row)

    def _save(self):
        """Debounced: number fields report every keystroke, so save only once typing pauses."""
        if self._loading:
            return
        self._save_gen += 1
        self.app.page.run_task(self._save_later, self._save_gen)

    async def _save_later(self, gen: int):
        await asyncio.sleep(0.8)
        if gen == self._save_gen:
            self._save_now()

    def on_app_close(self):
        """Write an edit still waiting for the debounce before the window closes."""
        if self._save_gen != self._saved_gen:
            self._save_now()

    def _save_now(self):
        self._saved_gen = self._save_gen
        try:
            lower, upper = float(self.lower.value), float(self.upper.value)
        except ValueError:
            return
        if lower >= upper:
            self.bounds_err.visible = True
            self.bounds_err.update()
            return
        self.bounds_err.visible = False
        self.bounds_err.update()
        self.app.settings.update({
            "results_dir": self.results.value or "results",
            "logs_dir": self.logs.value or "logs",
            "pfact_lower_bound": lower,
            "pfact_upper_bound": upper,
            "default_optimizer": self.optimizer.value,
            "kint_reference": self.kint.value,
        })
        os.makedirs(self.app.settings.results_dir, exist_ok=True)
        os.makedirs(self.app.settings.logs_dir, exist_ok=True)
        self.app.on_settings_changed()
        self.saved.value = "✓ Saved"
        self.saved.update()

    async def _reset(self, e=None):
        if not await self.app.confirm("Reset settings", "Reset all settings to their default values?",
                                      yes="Reset"):
            return
        self.app.settings.reset_to_defaults()
        s = self.app.settings
        self._loading = True
        self.results.value = s.get("results_dir")
        self.logs.value = s.get("logs_dir")
        self.lower.value = s.pfact_lower_bound
        self.upper.value = s.pfact_upper_bound
        self.optimizer.value = s.default_optimizer
        self.kint.value = s.kint_reference
        self._loading = False
        self.app.on_settings_changed()
        self.app.toast("All settings were reset to their defaults.", "ok")
