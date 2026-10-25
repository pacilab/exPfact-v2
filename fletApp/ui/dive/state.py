"""
DIVE application state for the Flet GUI.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    The equivalent of DIVE/frontend/src/state/store.ts: loaded datasets
    (colours fixed when added), the active dataset, the comparison set and
    its reference, global display settings, the ensemble keep threshold and
    run basis, reference profiles, and the residue under focus / pinned in
    the inspector. Views subscribe to named topics and are told when they
    change; focus updates are coalesced so a fast pointer does not trigger a
    redraw storm.
"""

from __future__ import annotations

import asyncio
import inspect
import logging
import weakref
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional


async def _await(coro):
    try:
        await coro
    except RuntimeError:
        pass
    except Exception:
        logging.exception("DIVE listener failed")


@dataclass
class Dataset:
    id: str                 # run folder path, or "<csv>::<state>" for a raw export
    label: str
    kind: str               # "run" | "dataset"
    color_index: int
    spec: dict
    details: Optional[dict] = None
    warnings: List[str] = field(default_factory=list)


@dataclass
class Display:
    protection_unit: str = "lnP"
    uptake_scale: str = "native"     # native | Da | fraction
    time_unit: str = "min"
    log_time: bool = True
    show_tables: bool = False


class DiveState:
    def __init__(self, page):
        self.page = page
        self.mode = "light"
        self.view = "workspace"
        self.datasets: List[Dataset] = []
        self.active_id: Optional[str] = None
        self.comparison_ids: List[str] = []
        self.reference_id: Optional[str] = None
        self.display = Display()
        self.next_color = 0
        self.results_section = "overview"
        self.focus: Optional[int] = None
        self.focus_source: Optional[str] = None
        self.pinned: Optional[int] = None
        self.cluster_focus: Optional[int] = None
        self.keep_p = 0.05
        self.ensemble_runs = "all"     # fixed: the Flet app always uses every replicate
        self.references: Dict[str, str] = {}
        self._subs: Dict[str, List[Callable]] = {}
        self._overview_cache: Dict[tuple, Any] = {}
        self._focus_task = None

    # ── pub/sub ─────────────────────────────────────────────────────────────
    def on(self, topic: str, cb: Callable) -> None:
        """Subscribe; bound methods are held weakly so discarded panels drop out."""
        ref = weakref.WeakMethod(cb) if inspect.ismethod(cb) else (lambda c=cb: c)
        self._subs.setdefault(topic, []).append(ref)

    def emit(self, topic: str) -> None:
        alive = []
        for ref in self._subs.get(topic, []):
            cb = ref()
            if cb is None:
                continue
            alive.append(ref)
            try:
                res = cb()
            except RuntimeError:   # control no longer on the page
                continue
            except Exception:
                logging.exception("DIVE listener failed")
                continue
            if inspect.iscoroutine(res):
                self.page.run_task(_await, res)
        self._subs[topic] = alive

    # ── datasets ────────────────────────────────────────────────────────────
    @property
    def active(self) -> Optional[Dataset]:
        return next((d for d in self.datasets if d.id == self.active_id), None)

    def comparison(self) -> List[Dataset]:
        chosen = [d for i in self.comparison_ids for d in self.datasets if d.id == i]
        ref = next((d for d in chosen if d.id == self.reference_id), None)
        return chosen if ref is None else [ref] + [d for d in chosen if d.id != ref.id]

    def add_dataset(self, id: str, label: str, kind: str, spec: dict, details=None, warnings=()) -> None:
        if any(d.id == id for d in self.datasets):
            return
        self.datasets.append(Dataset(id, label, kind, self.next_color, spec, details, list(warnings)))
        self.next_color += 1
        if self.active_id is None:
            self.active_id = id
        if len(self.comparison_ids) < 2:
            self.comparison_ids.append(id)
        if self.reference_id is None:
            self.reference_id = id
        self.emit("datasets")

    def remove_dataset(self, id: str) -> None:
        self.datasets = [d for d in self.datasets if d.id != id]
        # free the run's cached results: the backend caches and this view's overviews
        for key in [k for k in self._overview_cache if k and k[0] == id]:
            self._overview_cache.pop(key, None)
        try:
            from core import cache
            cache.forget(str(Path(id).expanduser().resolve()))
        except (ImportError, OSError, ValueError):
            pass
        self.comparison_ids = [c for c in self.comparison_ids if c != id]
        if self.active_id == id:
            self.active_id = self.datasets[0].id if self.datasets else None
        if self.reference_id == id:
            self.reference_id = self.comparison_ids[0] if self.comparison_ids else None
        self.emit("datasets")
        self.emit("active")

    def rename(self, id: str, label: str) -> None:
        for d in self.datasets:
            if d.id == id:
                d.label = label
                d.spec["label"] = label
        self.emit("datasets")

    def set_active(self, id: Optional[str]) -> None:
        self.active_id = id
        self.pinned = None
        self.focus = None
        self.emit("active")
        self.emit("datasets")
        self.emit("pinned")

    def toggle_comparison(self, id: str) -> None:
        if id in self.comparison_ids:
            self.comparison_ids.remove(id)
            if self.reference_id == id:
                self.reference_id = self.comparison_ids[0] if self.comparison_ids else None
        else:
            self.comparison_ids.append(id)
            if self.reference_id is None:
                self.reference_id = id
        self.emit("datasets")
        self.emit("comparison")

    def set_reference_state(self, id: str) -> None:
        self.reference_id = id
        self.emit("datasets")
        self.emit("comparison")

    # ── settings ────────────────────────────────────────────────────────────
    def set_display(self, **kw) -> None:
        for k, v in kw.items():
            setattr(self.display, k, v)
        self.emit("display")

    def set_view(self, view: str) -> None:
        self.view = view
        self.emit("view")

    def set_reference_profile(self, id: str, path: str) -> None:
        self.references[id] = path
        self.emit("reference")

    # ── residue focus ───────────────────────────────────────────────────────
    def set_focus(self, residue: Optional[int], source: Optional[str] = None) -> None:
        if residue == self.focus and source == self.focus_source:
            return
        self.focus, self.focus_source = residue, source
        if self._focus_task is None:
            self._focus_task = self.page.run_task(self._flush_focus)

    async def _flush_focus(self):
        await asyncio.sleep(0.06)
        self._focus_task = None
        self.emit("focus")

    def set_cluster_focus(self, rank: Optional[int]) -> None:
        """Highlight one whole-run cluster in every chart of the Clusters section."""
        self.cluster_focus = rank
        self.emit("cluster_focus")

    def shown(self) -> None:
        """A view, section or panel was just made visible: hidden charts catch up on focus and pin."""
        self.emit("shown")

    def set_pinned(self, residue: Optional[int]) -> None:
        self.pinned = residue
        self.emit("pinned")
        self.emit("focus")

    # ── shared ensemble overview (one load per run/keep/basis) ─────────────
    async def overview(self, path: str):
        from ui.dive import api
        key = (path, self.keep_p, self.ensemble_runs)
        fut = self._overview_cache.get(key)
        if fut is None:
            fut = asyncio.ensure_future(api.ensemble_overview(path, self.keep_p, self.ensemble_runs))
            self._overview_cache[key] = fut
        try:
            return await asyncio.shield(fut)
        except Exception:
            self._overview_cache.pop(key, None)
            raise

    def clear_cache(self) -> None:
        self._overview_cache.clear()
