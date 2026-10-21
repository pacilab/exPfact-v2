"""
Dialogs for the ExPfact fitting page.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Ports of the PyQt dialogs: peptide exclusion (checkbox table), the
    regularization-annealing stage editor (writes reg_annealing_config.json
    to the results directory, same schema), and the Dexp viewer / NaN
    filler (PCHIP interpolation or 1-phase kinetic fit via python/read.py,
    manual edits, saved as <stem>_interpolated/_kinfit/_manual.Dexp).
"""

from __future__ import annotations

import asyncio
import json
from pathlib import Path
from typing import List, Optional, Sequence

import flet as ft
import numpy as np

from ui.theme import ERR, FILLED, OK, SEED, WARN, C, tint
from ui.widgets import Check, Choice, FileField, NumberField, _safe_update, callout, hint

# ── peptide exclusion ───────────────────────────────────────────────────────


async def peptide_exclusion(app, assignments: np.ndarray, sequence: Optional[str],
                            excluded: Sequence[int]) -> Optional[List[int]]:
    """Returns the new list of excluded 1-based peptide indices, or None if cancelled."""
    excluded_set = set(int(i) for i in excluded)
    rows = []
    checks = {}
    for idx, s, e in assignments.astype(int):
        seq = sequence[s - 1:e] if sequence else ""
        cb = ft.Checkbox(value=idx not in excluded_set)
        checks[idx] = cb
        rows.append((idx, s, e, seq, ft.Container(
            ft.Row([
                cb,
                ft.Text(f"{idx}", width=40, size=14, weight=ft.FontWeight.W_600),
                ft.Text(f"{s}–{e}", width=80, size=14),
                ft.Text(f"{e - s + 1}", width=40, size=14),
                ft.Text(seq, size=14, font_family="monospace", expand=True, no_wrap=True,
                        overflow=ft.TextOverflow.ELLIPSIS, tooltip=seq or None),
            ], spacing=8),
            padding=ft.Padding.symmetric(horizontal=6), border_radius=8,
        )))
    lv = ft.ListView([r[4] for r in rows], height=420, spacing=0)
    counter = ft.Text("", size=14, color=C.ON_SURFACE_VARIANT)

    def refresh(e=None):
        n_ex = sum(1 for cb in checks.values() if not cb.value)
        counter.value = f"{len(checks) - n_ex} included · {n_ex} excluded"
        _safe_update(counter)

    for cb in checks.values():
        cb.on_change = refresh

    def set_all(v: Optional[bool]):
        for cb in checks.values():
            cb.value = (not cb.value) if v is None else v
        lv.update()
        refresh()

    def search(e):
        q = (e.control.value or "").strip().upper()
        for idx, s, en, seq, ctl in rows:
            ctl.visible = (not q or q in seq.upper() or q == str(idx) or q in f"{s}-{en}")
        lv.update()

    header = ft.Row([
        ft.TextField(hint_text="Filter by sequence, index or range (e.g. 12-25)", dense=True,
                     prefix_icon=ft.Icons.SEARCH, on_change=search, expand=True, text_size=15),
        ft.TextButton("Include all", on_click=lambda e: set_all(True)),
        ft.TextButton("Exclude all", on_click=lambda e: set_all(False)),
        ft.TextButton("Invert", on_click=lambda e: set_all(None)),
    ], spacing=4)
    cols = ft.Container(ft.Row([
        ft.Text("Use", width=40, size=13, color=C.ON_SURFACE_VARIANT),
        ft.Text("N", width=40, size=13, color=C.ON_SURFACE_VARIANT),
        ft.Text("Range", width=80, size=13, color=C.ON_SURFACE_VARIANT),
        ft.Text("Len", width=40, size=13, color=C.ON_SURFACE_VARIANT),
        ft.Text("Sequence", size=13, color=C.ON_SURFACE_VARIANT),
    ], spacing=8), padding=ft.Padding.only(left=10))
    refresh()
    res = await app._dialog("Peptides used in the fit",
                            ft.Column([header, cols, ft.Divider(height=1), lv, counter], spacing=8, tight=True),
                            [("Cancel", None, False), ("Apply", "ok", True)],
                            icon=ft.Icons.FILTER_ALT_OUTLINED, width=640, modal=True)
    if res != "ok":
        return None
    return sorted(idx for idx, cb in checks.items() if not cb.value)


# ── regularization annealing ────────────────────────────────────────────────

_DEFAULT_HARM = [1e-6, 1e-8, 1e-10, 1e-12, 1e-14]
_DEFAULT_STD = [None, 1.5, 1.5, 2.0, 2.5]
_DEFAULT_REP = 100
_DEFAULT_TOP = 50.0
_DEFAULT_RAND = 10000


def _default_harm(i: int, n: int) -> float:
    if i == n - 1:
        return 0.0
    return _DEFAULT_HARM[i] if i < len(_DEFAULT_HARM) else 0.0


def _default_std(i: int) -> Optional[float]:
    if i == 0:
        return None
    return _DEFAULT_STD[i] if i < len(_DEFAULT_STD) else 2.5


async def annealing_config(app) -> Optional[str]:
    """Edit annealing stages; writes <results>/reg_annealing_config.json and returns its path."""
    state = {"stages": []}
    n_field = NumberField("Number of stages", 3, integer=True, min_value=2, max_value=8, width=150)
    rand_field = NumberField("Stage 1 random search steps", _DEFAULT_RAND, integer=True,
                             min_value=100, max_value=100_000, width=230)
    table = ft.Column(spacing=6)
    err = callout("", "error", visible=False)

    def build(n: int):
        old = state["stages"]
        new = []
        for i in range(n):
            first, last = i == 0, i == n - 1
            prev = old[i] if i < len(old) else None
            was_last = prev is not None and i == len(old) - 1
            harm_v = 0.0 if last else (prev["harm"].value if prev and prev["harm"].valid and not was_last
                                      else _default_harm(i, n))
            std_v = (prev["std"].text if prev and not first and i != 0 and prev["std"].valid
                     else (_default_std(i) or 1.0))
            harm = NumberField("Harm term", harm_v, min_value=0, max_value=100, fmt=".1e", expand=True)
            harm.disabled = last
            std = NumberField("Std", 0.0 if first else std_v, min_value=0, max_value=20, expand=True)
            std.disabled = first
            rep = NumberField("Replicates", prev["rep"].text if prev else _DEFAULT_REP, integer=True,
                              min_value=1, max_value=10_000, expand=True)
            top = NumberField("Top %", prev["top"].text if prev else _DEFAULT_TOP, min_value=1,
                              max_value=100, expand=True)
            lab = "Stage 1 · random" if first else (f"Stage {i + 1} · no harm" if last else f"Stage {i + 1}")
            new.append({"harm": harm, "std": std, "rep": rep, "top": top, "label": lab})
        state["stages"] = new
        table.controls = [
            ft.Container(ft.Row([ft.Text(s["label"], width=130, size=14, weight=ft.FontWeight.W_600),
                                 s["harm"].control, s["std"].control, s["rep"].control, s["top"].control],
                                spacing=8, vertical_alignment=ft.CrossAxisAlignment.CENTER),
                         padding=ft.Padding.symmetric(horizontal=10, vertical=6), border_radius=10,
                         bgcolor=C.SURFACE_CONTAINER)
            for s in new]

    def on_update(e=None):
        try:
            build(int(n_field.value))
        except ValueError:
            return
        table.update()

    n_field.on_change = lambda v: on_update()   # the table follows the stage count as it is typed
    build(3)
    content = ft.Column([
        hint("Each stage warm-starts from the previous stage's average with a smaller harmonic "
             "penalty. The last stage always uses harm = 0 (pure data fit)."),
        ft.Row([n_field.control, ft.OutlinedButton("Update", icon=ft.Icons.REFRESH, on_click=on_update),
                ft.Container(width=12), rand_field.control], vertical_alignment=ft.CrossAxisAlignment.START),
        table, err,
    ], spacing=12, tight=True)

    while True:
        res = await app._dialog("Regularization annealing", content,
                                [("Cancel", None, False), ("Save", "ok", True)],
                                icon=ft.Icons.STACKED_LINE_CHART, width=760, modal=True)
        if res != "ok":
            return None
        try:
            stages = []
            for i, s in enumerate(state["stages"]):
                first = i == 0
                stages.append({
                    "harm": float(s["harm"].value),
                    "std": None if first else float(s["std"].value),
                    "rand": int(rand_field.value) if first else 0,
                    "rep": int(s["rep"].value),
                    "top": float(s["top"].value),
                })
        except ValueError as exc:
            err.data.value = str(exc)
            err.visible = True
            continue
        base_dir = Path(app.settings.results_dir)
        base_dir.mkdir(parents=True, exist_ok=True)
        path = base_dir / "reg_annealing_config.json"
        with open(path, "w") as f:
            json.dump({"base_dir": str(base_dir), "stages": stages}, f, indent=2)
        return str(path)


# ── Dexp viewer / NaN filling ───────────────────────────────────────────────

CELL_W, CELL_H = 74, 26
ROWS_PER_PAGE = 60   # peptides shown at once: the grid is one control per cell


class DexpFill:
    """State and UI of the NaN-filling dialog (rows = peptides, columns = time points)."""

    def __init__(self, app, dexp: np.ndarray, times: np.ndarray, source_path: str, output_dir: str,
                 seq_file: str, ass_file: str, temperature: float, pH: float):
        self.app = app
        self.times = np.asarray(times, dtype=float)
        self.original = np.asarray(dexp, dtype=float)
        self.current = self.original.copy()
        self.orig_nan = np.isnan(self.original)
        self.auto = np.zeros_like(self.original, dtype=bool)
        self.manual = np.zeros_like(self.original, dtype=bool)
        self.last_method = "none"
        self.source_path = source_path
        self.output_dir = output_dir
        self.sel = None

        self.method = Choice([("pchip", "Interpolation (PCHIP)"), ("kinetic", "Kinetic fit (1-phase)")],
                             "pchip", on_change=self._method_changed)
        self.unlock = Check("Allow editing measured cells", False, on_change=lambda v: self._select(*self.sel) if self.sel else None)
        self.seq = FileField(app, "Sequence file", exts=["seq", "txt"], value=seq_file,
                             on_change=lambda v: self._kin_status())
        self.ass = FileField(app, "Assignments file", exts=["ass", "txt", "list"], value=ass_file,
                             on_change=lambda v: self._kin_status())
        self.temp = NumberField("Temperature", temperature, min_value=0, max_value=500, suffix="K", width=150)
        self.ph = NumberField("pH", pH, min_value=0, max_value=14, width=120)
        self.kin_msg = ft.Text("", size=14)
        self.kin_panel = ft.Container(
            ft.Column([ft.Row([self.seq.control], expand=False), self.ass.control,
                       ft.Row([self.temp.control, self.ph.control]), self.kin_msg], spacing=10),
            padding=12, border_radius=12, bgcolor=C.SURFACE_CONTAINER, visible=False)
        self._kin_status()

        self.cells: dict = {}
        self.page_idx = 0
        self.n_pages = max(1, -(-self.current.shape[0] // ROWS_PER_PAGE))
        self.page_label = ft.Text("", size=13, color=C.ON_SURFACE_VARIANT)
        self.prev_btn = ft.IconButton(ft.Icons.CHEVRON_LEFT, on_click=lambda e: self._turn(-1),
                                      tooltip="Previous peptides")
        self.next_btn = ft.IconButton(ft.Icons.CHEVRON_RIGHT, on_click=lambda e: self._turn(1),
                                      tooltip="Next peptides")
        self.fill_btn = ft.FilledButton("Fill NaN cells", icon=ft.Icons.AUTO_FIX_HIGH, on_click=self._fill)
        self.grid = ft.Column(spacing=1, scroll=ft.ScrollMode.AUTO)
        self._build_grid()
        self.sel_label = ft.Text("Click a cell to edit it", size=14, color=C.ON_SURFACE_VARIANT, expand=True)
        self.edit = ft.TextField(dense=True, width=140, text_size=15, disabled=True, on_submit=self._apply_edit)
        self.edit_btn = ft.FilledTonalButton("Set", on_click=self._apply_edit, disabled=True)
        self.nan_btn = ft.TextButton("Set NaN", on_click=self._set_nan, disabled=True)
        self.stats = ft.Text("", size=14, color=C.ON_SURFACE_VARIANT)
        self._stats()

    # ── layout ──
    def content(self) -> ft.Control:
        legend = ft.Row([self._chip("missing (NaN)", ERR), self._chip("auto-filled", FILLED),
                         self._chip("edited", SEED)], spacing=10)
        toolbar = ft.Row([self.method.control, self.unlock.control, ft.Container(expand=True),
                          self.fill_btn,
                          ft.OutlinedButton("Revert", icon=ft.Icons.UNDO, on_click=self._revert)],
                         spacing=10, vertical_alignment=ft.CrossAxisAlignment.CENTER)
        editor = ft.Container(ft.Row([self.sel_label, self.edit, self.edit_btn, self.nan_btn], spacing=8,
                                     vertical_alignment=ft.CrossAxisAlignment.CENTER),
                              padding=ft.Padding.symmetric(horizontal=12, vertical=6), border_radius=10,
                              bgcolor=C.SURFACE_CONTAINER)
        grid_box = ft.Container(ft.Row([self.grid], scroll=ft.ScrollMode.AUTO), height=330,
                                border=ft.Border.all(1, C.OUTLINE_VARIANT), border_radius=10, padding=6)
        return ft.Column([
            hint("Rows are peptides, columns are time points. NaN cells are missing measurements; "
                 "fill them by PCHIP interpolation or a 1-phase kinetic fit, or edit cells by hand."),
            toolbar, self.kin_panel, ft.Row([legend, ft.Container(expand=True), self.stats]),
            grid_box,
            ft.Row([self.prev_btn, self.page_label, self.next_btn], visible=self.n_pages > 1,
                   vertical_alignment=ft.CrossAxisAlignment.CENTER),
            editor,
        ], spacing=10, tight=True)

    @staticmethod
    def _chip(text: str, color: str) -> ft.Control:
        return ft.Row([ft.Container(width=12, height=12, border_radius=3, bgcolor=tint(color, 0.45)),
                       ft.Text(text, size=13)], spacing=5)

    def _build_grid(self) -> None:
        head = [ft.Container(ft.Text("pep", size=13, weight=ft.FontWeight.W_600), width=44)]
        head += [ft.Container(ft.Text(f"{t:.4g}", size=13, weight=ft.FontWeight.W_600,
                                      text_align=ft.TextAlign.CENTER),
                              width=CELL_W, alignment=ft.Alignment.CENTER) for t in self.times]
        rows = [ft.Row(head, spacing=1)]
        n_pep, n_t = self.current.shape
        first = self.page_idx * ROWS_PER_PAGE
        self.cells = {}
        for p in range(first, min(first + ROWS_PER_PAGE, n_pep)):
            line = [ft.Container(ft.Text(str(p + 1), size=13, color=C.ON_SURFACE_VARIANT), width=44,
                                 height=CELL_H, alignment=ft.Alignment.CENTER_LEFT)]
            for t in range(n_t):
                txt = ft.Text("", size=13, font_family="monospace")
                cell = ft.Container(txt, width=CELL_W, height=CELL_H, alignment=ft.Alignment.CENTER,
                                    border_radius=4, on_click=lambda e, p=p, t=t: self._select(p, t))
                self.cells[(p, t)] = (cell, txt)
                line.append(cell)
            rows.append(ft.Row(line, spacing=1))
        self.grid.controls = rows
        for key in self.cells:
            self._paint(*key)
        self.page_label.value = (f"Peptides {first + 1}–{min(first + ROWS_PER_PAGE, n_pep)} of {n_pep}")
        self.prev_btn.disabled = self.page_idx == 0
        self.next_btn.disabled = self.page_idx >= self.n_pages - 1

    def _turn(self, step: int) -> None:
        self.page_idx = int(np.clip(self.page_idx + step, 0, self.n_pages - 1))
        self.sel = None   # the selected cell may not be on the new page
        self.sel_label.value = "Click a cell to edit it"
        for c in (self.edit, self.edit_btn, self.nan_btn):
            c.disabled = True
        self._build_grid()
        _safe_update(self.grid, self.page_label, self.prev_btn, self.next_btn, self.sel_label, self.edit,
                     self.edit_btn, self.nan_btn)

    def _paint(self, p: int, t: int) -> None:
        cell, txt = self.cells[(p, t)]
        v = self.current[p, t]
        txt.value = "NaN" if np.isnan(v) else f"{v:.4g}"
        if self.manual[p, t]:
            cell.bgcolor = tint(SEED, 0.30)
        elif self.auto[p, t]:
            cell.bgcolor = tint(FILLED, 0.30)
        elif self.orig_nan[p, t] and np.isnan(v):
            cell.bgcolor = tint(ERR, 0.30)
        else:
            cell.bgcolor = C.SURFACE_CONTAINER_LOW
        cell.border = ft.Border.all(2, C.PRIMARY) if self.sel == (p, t) else None

    def _stats(self) -> None:
        n_nan = int(np.isnan(self.current).sum())
        self.stats.value = (f"{self.current.shape[0]} peptides × {self.current.shape[1]} time points · "
                            f"{n_nan} NaN remaining · {int(self.auto.sum())} filled · {int(self.manual.sum())} edited")

    def _refresh(self) -> None:
        for key in self.cells:
            self._paint(*key)
        self._stats()
        self.grid.update()
        self.stats.update()

    # ── interaction ──
    def _method_changed(self, v):
        self.kin_panel.visible = v == "kinetic"
        self.kin_panel.update()

    def _kin_status(self) -> None:
        missing = [n for n, f in (("Sequence file", self.seq), ("Assignments file", self.ass)) if not f.value]
        if missing:
            self.kin_msg.value = f"Missing: {', '.join(missing)}. k will be fitted freely (A ≤ 1.0 still enforced)."
            self.kin_msg.color = WARN
        else:
            self.kin_msg.value = "kint constraints active: A ≤ 1.0, k ≤ kint_peptide_avg"
            self.kin_msg.color = OK
        _safe_update(self.kin_msg)

    def _select(self, p: int, t: int) -> None:
        prev = self.sel
        self.sel = (p, t)
        editable = self.unlock.value or self.orig_nan[p, t]
        v = self.current[p, t]
        self.sel_label.value = (f"Peptide {p + 1}, t = {self.times[t]:.4g}"
                                + ("" if editable else "  ·  measured value (tick 'Allow editing' to change)"))
        self.edit.value = "NaN" if np.isnan(v) else f"{v:.6g}"
        for c in (self.edit, self.edit_btn, self.nan_btn):
            c.disabled = not editable
        if prev and prev in self.cells:
            self._paint(*prev)
            self.cells[prev][0].update()
        self._paint(p, t)
        self.cells[(p, t)][0].update()
        for c in (self.sel_label, self.edit, self.edit_btn, self.nan_btn):
            c.update()

    def _apply_edit(self, e=None) -> None:
        if not self.sel:
            return
        p, t = self.sel
        text = (self.edit.value or "").strip()
        if text.lower() in ("nan", ""):
            self._set_nan()
            return
        try:
            val = float(text)
        except ValueError:
            self.app.toast(f"Could not parse '{text}' as a number.", "error")
            return
        self.current[p, t] = val
        self.manual[p, t] = True
        self.auto[p, t] = False
        self.last_method = "manual"
        self._paint(p, t)
        self._stats()
        self.cells[(p, t)][0].update()
        self.stats.update()

    def _set_nan(self, e=None) -> None:
        if not self.sel:
            return
        p, t = self.sel
        self.current[p, t] = np.nan
        self.manual[p, t] = False
        self.auto[p, t] = False
        self.edit.value = "NaN"
        self._paint(p, t)
        self._stats()
        self.cells[(p, t)][0].update()
        self.stats.update()
        self.edit.update()

    async def _fill(self, e=None) -> None:
        still = np.isnan(self.current)
        if not still.any():
            self.app.toast("No NaN values remain to fill.", "info")
            return
        self.fill_btn.disabled = True
        self.stats.value = "Filling…"
        _safe_update(self.fill_btn, self.stats)
        try:
            await self._fill_work(still)
        finally:
            self.fill_btn.disabled = False
            _safe_update(self.fill_btn)

    async def _fill_work(self, still) -> None:
        if self.method.value == "pchip":
            from read import interpolate_dexp
            filled, _ = await asyncio.to_thread(interpolate_dexp, self.current, self.times)
            method = "pchip"
        else:
            kint_arr = ass_arr = None
            try:
                temperature, ph = float(self.temp.value), float(self.ph.value)
            except ValueError as exc:
                self.app.toast(str(exc), "error")
                return
            if self.seq.value and self.ass.value and temperature > 0:
                try:
                    from kint import calculate_kint_for_sequence
                    from read import read_assignments, read_seq
                    sequence = read_seq(self.seq.value)
                    ass_arr = read_assignments(self.ass.value)
                    kint_arr, _ = calculate_kint_for_sequence(1, len(sequence), sequence, temperature, ph,
                                                              reference=self.app.settings.kint_reference)
                except Exception as exc:
                    self.app.toast(f"Could not compute intrinsic rates — k will be fitted freely. {exc}", "warn")
                    kint_arr = ass_arr = None
            from read import fill_dexp_kinetic_1phase
            filled, _ = await asyncio.to_thread(fill_dexp_kinetic_1phase, self.current, self.times,
                                                kint=kint_arr, assignments=ass_arr)
            method = "kinetic"
        new = still & ~np.isnan(filled)
        self.current[new] = filled[new]
        self.auto[new] = True
        self.last_method = method
        self._refresh()

    def _revert(self, e=None) -> None:
        self.current = self.original.copy()
        self.auto[:, :] = False
        self.manual[:, :] = False
        self.last_method = "none"
        self._refresh()

    def save(self) -> str:
        out_dir = Path(self.output_dir) if self.output_dir else Path.cwd()
        out_dir.mkdir(parents=True, exist_ok=True)
        stem = Path(self.source_path).stem
        suffix = {"pchip": "_interpolated", "kinetic": "_kinfit"}.get(self.last_method, "_manual")
        out_path = out_dir / f"{stem}{suffix}.Dexp"
        np.savetxt(out_path, np.vstack([self.times, self.current]).T, fmt="%.6f")
        return str(out_path)


async def dexp_fill(app, **kw) -> Optional[dict]:
    """Run the fill dialog. Returns {'path', 'seq', 'ass', 'temp', 'ph'} or None."""
    d = DexpFill(app, **kw)
    res = await app._dialog("Dexp viewer · NaN filling", d.content(),
                            [("Cancel", None, False), ("Save & use", "ok", True)],
                            icon=ft.Icons.GRID_ON, width=1060, modal=True)
    if res != "ok":
        return None
    if d.last_method == "none":
        if not await app.confirm("No filling applied",
                                 "You did not apply any filling method.\n\nDo you still want to save a copy "
                                 "and switch ExPfact to use it?", yes="Save copy"):
            return None
    remaining = int(np.isnan(d.current).sum())
    if remaining:
        if not await app.confirm("NaNs remaining",
                                 f"There are still {remaining} NaN values.\n\nExPfact can still run (it will "
                                 "ignore them), but the file will contain NaNs.\n\nSave and use this file anyway?",
                                 yes="Save anyway"):
            return None
    try:
        path = d.save()
    except Exception as exc:
        await app.alert("Save failed", f"Could not save filled dexp file:\n{exc}", "error")
        return None
    out = {"path": path, "seq": d.seq.value, "ass": d.ass.value}
    try:
        out["temp"] = float(d.temp.value)
        out["ph"] = float(d.ph.value)
    except ValueError:
        pass
    return out
