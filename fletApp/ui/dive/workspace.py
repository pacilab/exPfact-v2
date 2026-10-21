"""
DIVE workspace view.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    Where datasets enter the session: ExPfact run folders found on disk
    (browse + scan, annealing stages selectable) and raw DynamX exports for
    differential analysis without a fit. Each dataset's provenance and
    warnings are shown. Port of WorkspaceView.tsx and RunBrowser.tsx.
"""

from __future__ import annotations

import os
import re

import flet as ft

from ui.dive import api
from ui.dive.tokens import series_color
from ui.dive.widgets import notice, panel
from ui.theme import C
from ui.widgets import FileField, NumberField, Select, _safe_update


class WorkspaceView:
    def __init__(self, ctx):
        self.ctx = ctx
        st = ctx.state
        self.error = ft.Column()
        # ── add results: browse for the folder, DIVE works out what it holds ──
        self.busy = ft.ProgressRing(width=18, height=18, stroke_width=2, visible=False)
        self.found_box = ft.Column(spacing=6)
        self.path = ft.TextField(label="…or paste a folder path", dense=True, expand=True, text_size=15,
                                 on_submit=lambda e: ctx.app.page.run_task(self._add_folder, self.path.value))
        add_runs = panel("Add ExPfact results", [
            ft.Row([ft.FilledButton("Browse for results folder…", icon=ft.Icons.FOLDER_OPEN, on_click=self._browse,
                                    style=ft.ButtonStyle(padding=ft.Padding.symmetric(horizontal=20, vertical=14))),
                    self.busy], vertical_alignment=ft.CrossAxisAlignment.CENTER, spacing=14),
            ft.Row([self.path, ft.OutlinedButton("Add", icon=ft.Icons.ADD,
                                                 on_click=lambda e: ctx.app.page.run_task(self._add_folder,
                                                                                          self.path.value))],
                   vertical_alignment=ft.CrossAxisAlignment.CENTER),
            self.error, self.found_box,
        ], description="Pick the folder that holds an ExPfact result (the one with diff.list, all.sp or "
                       "average.pfact). A single result is added straight away; for an annealing run you choose the "
                       "stage; a folder holding several results lists them so you can add the ones you want. "
                       "Results are read in place — nothing is copied.")
        # ── DynamX ──
        self.dx_csv = FileField(ctx.app, "DynamX CSV", exts=["csv"], on_change=self._dx_read)
        self.dx_state = Select("State", [], width=220)
        self.dx_norm = Select("Normalisation", [("3", "No normalisation (raw daltons)"),
                                                ("1", "Theoretical MaxUptake × D₂O%"),
                                                ("2", "Fully deuterated reference")], "3", width=260,
                              on_change=lambda v: setattr(self.dx_d2o.tf, "visible", v == "1") or _safe_update(self.dx_d2o.tf))
        self.dx_d2o = NumberField("D₂O %", 90, min_value=0, max_value=100, width=100)
        self.dx_d2o.tf.visible = False
        self.dx_unit = Select("Time unit in file", [("min", "minutes"), ("sec", "seconds"), ("hr", "hours")], "min",
                              width=150)
        self.dx_note = ft.Text("", size=13, color=C.ON_SURFACE_VARIANT)
        self.dx_err = ft.Column()
        self.dx_opts = ft.Column([
            ft.Row([self.dx_state.control, self.dx_norm.control, self.dx_d2o.control, self.dx_unit.control,
                    ft.FilledButton("Add state", icon=ft.Icons.ADD, on_click=self._dx_add)],
                   vertical_alignment=ft.CrossAxisAlignment.CENTER, wrap=True),
            self.dx_note], visible=False)
        add_dx = panel("Add a DynamX export directly", [self.dx_csv.control, self.dx_err, self.dx_opts],
                       description="Peptide-level differential analysis needs no fit. Load two states from an "
                                   "instrument export to get Woods plots and significance testing before any ExPfact "
                                   "run exists. Such a dataset has no ln(P) profile.")
        self.loaded = ft.Column(spacing=10)
        loaded = panel("Loaded datasets", [self.loaded],
                       description="Colours are fixed when a dataset is added, so removing one never repaints "
                                   "the others.")
        hero = ft.Container(ft.Row([
            ft.Container(ft.Icon(ft.Icons.SCUBA_DIVING, size=72, color=C.ON_PRIMARY_CONTAINER), width=112, height=112,
                         border_radius=28, bgcolor=C.PRIMARY_CONTAINER, alignment=ft.Alignment.CENTER),
            ft.Column([
                ft.Text("DIVE", size=40, weight=ft.FontWeight.W_800, color=C.PRIMARY),
                ft.Text("Deuterium Interactive Visualization Engine", size=15, color=C.ON_SURFACE_VARIANT),
                ft.Text("What ExPfact can tell you about your HDX-MS data, let's DIVE!", size=22,
                        weight=ft.FontWeight.W_600),
            ], spacing=2, expand=True),
        ], spacing=22, vertical_alignment=ft.CrossAxisAlignment.CENTER),
            padding=ft.Padding.symmetric(horizontal=22, vertical=18), border_radius=18,
            bgcolor=C.SURFACE_CONTAINER_LOW, border=ft.Border.all(1, C.OUTLINE_VARIANT))
        self.control = ft.Column([hero, add_runs, add_dx, loaded], spacing=14, scroll=ft.ScrollMode.AUTO,
                                 expand=True)
        st.on("datasets", self._render_loaded)
        self._render_loaded()

    # ── adding results ──────────────────────────────────────────────────────
    def _err(self, box: ft.Column, msg: str | None):
        box.controls = [notice(msg, "error")] if msg else []
        _safe_update(box)

    def _set_busy(self, on):
        self.busy.visible = on
        _safe_update(self.busy)

    async def _browse(self, e=None):
        st = self.ctx.app.settings
        path = await self.ctx.app.pick("dir", title="Folder with ExPfact results",
                                       initial=st.ui_get("dive_last_dir") or st.results_dir)
        if path:
            await self._add_folder(path)

    async def _add_folder(self, path: str):
        """Add *path* if it is one result; offer its stages or the results inside it otherwise."""
        path = (path or "").strip()
        if not path:
            return
        self._set_busy(True)
        self._err(self.error, None)
        self.found_box.controls = []
        _safe_update(self.error, self.found_box)
        try:
            res = await api.scan(path, 3)
        except api.DiveError as exc:
            self._err(self.error, str(exc))
            self._set_busy(False)
            _safe_update(self.error)
            return
        self.ctx.app.settings.ui_set("dive_last_dir", res["root"])
        me = res["self"]
        if me["kind"] == "run" and not me.get("error"):          # one result: add it now
            self._set_busy(False)
            label = me["name"]
            if re.fullmatch(r"stage\d+", label):                 # an annealing stage: say which run it is from
                run_dir = os.path.dirname(me["path"].rstrip("/"))
                label = f"{os.path.basename(os.path.dirname(run_dir))}/{os.path.basename(run_dir)} · {label}"
            await self._add_run(me["path"], label)
            return
        entries = [me] if me["kind"] != "group" else res["entries"]
        if not entries:
            self.found_box.controls = [notice(
                f"No ExPfact results in or below {res['root']}. A result folder contains diff.list, all.sp or "
                "average.pfact — pick that folder (or the one above several of them).", "warning")]
        elif me["kind"] == "annealing":
            self.found_box.controls = [ft.Text("Annealing run: choose the stage to add", size=15,
                                               weight=ft.FontWeight.W_600), self._scan_row(me)]
        else:
            self.found_box.controls = [ft.Text(f"{len(entries)} result{'s' if len(entries) != 1 else ''} in this "
                                               "folder — add the ones you want", size=15, weight=ft.FontWeight.W_600)]
            self.found_box.controls += [self._scan_row(en) for en in entries]
        self._set_busy(False)
        _safe_update(self.found_box)

    async def _add_run(self, path: str, label: str) -> bool:
        st = self.ctx.state
        if any(d.id == path for d in st.datasets):
            self.ctx.app.toast(f"{label} is already loaded", "info")
            return True
        try:
            details = await api.run(path)
        except api.DiveError as exc:
            self._err(self.error, str(exc))
            _safe_update(self.error)
            return False
        st.add_dataset(path, label, "run", {"kind": "run", "path": path, "label": label}, details,
                       details.get("warnings", []))
        self.ctx.app.toast(f"Added {label}", "ok")
        return True

    def _scan_row(self, entry: dict) -> ft.Control:
        st = self.ctx.state
        stage = Select("Stage", [(s["path"], f"{s['name']}" + (f" — harmonic {s['harmonic']}" if s.get("harmonic")
                                                              is not None else "")
                                  + (" (final)" if s.get("index") == len(entry.get("stages") or []) else ""))
                                 for s in entry.get("stages") or []], entry.get("default_stage"), width=300) \
            if entry["kind"] == "annealing" and entry.get("stages") else None
        summ = entry.get("summary")
        if entry.get("error"):
            meta = ft.Text(entry["error"], size=13, color="#c93a3a")
        elif summ:
            meta = ft.Text(f"{summ['n_residues']} residues · {summ['n_peptides']} peptides · {summ['n_solutions']} "
                           f"accepted of {summ['n_replicates']} · "
                           f"{'raw Da' if summ.get('uptake_scale') == 'Da' else 'fractional'}"
                           + (" · BX corrected" if summ.get("bx_correct") else "")
                           + (f" · state {summ['state']}" if summ.get("state") else ""), size=13,
                           color=C.ON_SURFACE_VARIANT)
        elif entry["kind"] == "annealing":
            meta = ft.Text(f"{len(entry.get('stages') or [])} annealing stages", size=13, color=C.ON_SURFACE_VARIANT)
        else:
            meta = ft.Text("")

        def target():
            return stage.value if stage else entry["path"]
        added = any(d.id == target() for d in st.datasets)
        btn = ft.FilledTonalButton("Added" if added else "Add", icon=ft.Icons.CHECK if added else ft.Icons.ADD,
                                   disabled=added or bool(entry.get("error")))

        async def add(e):
            path = target()
            label = entry.get("relpath") or entry["name"]       # e.g. GR1/anneal_bx_maxd: tells proteins apart
            if stage:
                sname = next((s["name"] for s in entry["stages"] if s["path"] == path), "")
                label = f"{label} · {sname}"
            btn.disabled = True
            btn.text = "Adding…"
            _safe_update(btn)
            if await self._add_run(path, label):
                btn.text, btn.icon = "Added", ft.Icons.CHECK
            else:
                btn.disabled, btn.text = False, "Add"
            _safe_update(btn)
        btn.on_click = add
        return ft.Container(ft.Row([
            ft.Column([ft.Text(entry.get("relpath") or entry["name"], size=15, weight=ft.FontWeight.W_600), meta]
                      + ([stage.control] if stage else []), spacing=4, expand=True),
            btn], vertical_alignment=ft.CrossAxisAlignment.CENTER),
            padding=10, border_radius=10, bgcolor=C.SURFACE_CONTAINER, border=ft.Border.all(1, C.OUTLINE_VARIANT))

    # ── DynamX ──────────────────────────────────────────────────────────────
    async def _dx_read(self, path):
        self._err(self.dx_err, None)
        if not path:
            return
        try:
            res = await api.dynamx_states(path)
        except api.DiveError as exc:
            self.dx_opts.visible = False
            self._err(self.dx_err, str(exc))
            _safe_update(self.dx_opts)
            return
        self.dx_state.set_options(res["states"])
        fmt = res["format"]
        self.dx_note.value = (f"Detected a DynamX {fmt} export"
                              + (" — replicate acquisitions are available, so the hybrid significance test can be "
                                 "used." if fmt == "cluster"
                                 else " — aggregated data only; the reported SD column will be used if present."))
        self.dx_opts.visible = True
        _safe_update(self.dx_opts)

    def _dx_add(self, e=None):
        path, state = self.dx_csv.value, self.dx_state.value
        if not path or not state:
            return
        norm = self.dx_norm.value
        try:
            d2o = float(self.dx_d2o.value) if norm == "1" else None
        except ValueError as exc:
            self.ctx.app.toast(str(exc), "warn")
            return
        spec = {"kind": "dataset", "path": path, "state": state, "label": state, "norm_method": norm,
                "time_unit": self.dx_unit.value, "d2o_perc": d2o}
        self.ctx.state.add_dataset(f"{path}::{state}", state, "dataset", spec)
        self.ctx.app.toast(f"Added DynamX state {state}", "ok")

    # ── loaded datasets ─────────────────────────────────────────────────────
    def _render_loaded(self):
        st, t = self.ctx.state, self.ctx.tokens
        if not st.datasets:
            self.loaded.controls = [ft.Container(ft.Column([
                ft.Text("No datasets yet", size=16, weight=ft.FontWeight.W_600),
                ft.Text("Add at least one ExPfact run to begin. Two or more states unlock the differential views.",
                        size=14, color=C.ON_SURFACE_VARIANT)], spacing=4), padding=16)]
        else:
            self.loaded.controls = [self._loaded_row(d, t) for d in st.datasets]
        _safe_update(self.loaded)

    def _loaded_row(self, d, t) -> ft.Control:
        st = self.ctx.state
        name = ft.TextField(value=d.label, dense=True, text_size=15, text_style=ft.TextStyle(weight=ft.FontWeight.W_600),
                            on_blur=lambda e, i=d.id: st.rename(i, e.control.value or d.label),
                            on_submit=lambda e, i=d.id: st.rename(i, e.control.value or d.label))
        info = []
        dt = d.details
        if dt:
            kv = [("Residues", dt["n_residues"]), ("Peptides", dt["n_peptides"]),
                  ("Replicates", f"{dt['n_replicates']} ({dt['n_accepted']} in all.sp)"),
                  ("Uptake scale", "absolute (Da)" if dt["uptake_scale"] == "Da" else "fractional")]
            if dt.get("temperature"):
                kv.append(("Temperature", f"{dt['temperature']} K"))
            if dt.get("experimental"):
                kv.append(("Source", dt["experimental"]["source"]))
            info.append(ft.ResponsiveRow([ft.Column([ft.Text(k, size=12, color=C.ON_SURFACE_VARIANT),
                                                     ft.Text(str(v), size=14, selectable=True)], spacing=0,
                                                    col={"xs": 6, "md": 4, "xl": 2}) for k, v in kv]))
            steps = (dt.get("experimental") or {}).get("steps") or []
            if steps:
                info.append(ft.ExpansionTile(title=ft.Text("How the measured uptake was reconstructed", size=14),
                                             controls=[ft.Text("• " + s_, size=13, color=C.ON_SURFACE_VARIANT)
                                                       for s_ in steps], dense=True, tile_padding=0))
        info += [notice(w, "warning") for w in d.warnings]
        buttons = [ft.FilledButton("Analyse", on_click=lambda e, i=d.id: (
            st.set_active(i), st.set_view("results" if d.kind == "run" else "differential")))]
        buttons.append(ft.TextButton("Remove", icon=ft.Icons.DELETE_OUTLINE, style=ft.ButtonStyle(color="#c93a3a"),
                                     on_click=lambda e, i=d.id: st.remove_dataset(i)))
        return ft.Container(ft.Row([
            ft.Container(width=6, border_radius=3, bgcolor=series_color(t, d.color_index), height=60),
            ft.Column([name, ft.Text(d.id, size=13, font_family="monospace", color=C.ON_SURFACE_VARIANT,
                                     selectable=True), *info], spacing=6, expand=True),
            ft.Column(buttons, spacing=6, horizontal_alignment=ft.CrossAxisAlignment.STRETCH, width=130),
        ], vertical_alignment=ft.CrossAxisAlignment.START, spacing=12), padding=12, border_radius=12,
            bgcolor=C.SURFACE_CONTAINER, border=ft.Border.all(1, C.OUTLINE_VARIANT))
