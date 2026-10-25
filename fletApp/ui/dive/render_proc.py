"""
Publication exports rendered in a separate process.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    Rendering a 600 dpi PNG (or several pages of them) takes seconds of pure
    CPU. Done in the app's own process it blocks the interface (Python runs one
    thread at a time), long enough for the desktop to offer "Force quit". So
    exports run in a worker process on another core; the app only waits for
    the result.

    The worker is started once ("spawn", so it shares nothing with the Flet
    session) and reused; the first export pays its start-up (about a second).

    * run(fn, *args) — await fn(*args) in the worker
    * save_figure(fig_bytes, path, fmt, **savefig) — a pickled figure → file
    * uptake_pages(u, t, log, curves, title, fmt, path) — uptake export pages
    * class_map(data, t, ref, title, fmt, path) — the class-map figure
    Worker functions take plain data and return the written paths.
"""

from __future__ import annotations

import asyncio
import atexit
import multiprocessing
from concurrent.futures import ProcessPoolExecutor
from typing import List, Optional

_pool: Optional[ProcessPoolExecutor] = None


def _get_pool() -> ProcessPoolExecutor:
    global _pool
    if _pool is None:
        _pool = ProcessPoolExecutor(max_workers=1, mp_context=multiprocessing.get_context("spawn"),
                                    initializer=_init_worker)
        atexit.register(_pool.shutdown, wait=False, cancel_futures=True)
    return _pool


async def run(fn, *args):
    """Run *fn(*args)* in the export process; if the process cannot be used, in a thread instead."""
    loop = asyncio.get_running_loop()
    try:
        return await loop.run_in_executor(_get_pool(), fn, *args)
    except Exception as exc:                       # broken pool or unpicklable input: still never block the UI
        from concurrent.futures.process import BrokenProcessPool
        import pickle
        if not isinstance(exc, (BrokenProcessPool, pickle.PicklingError, TypeError, AttributeError)):
            raise
        global _pool
        if isinstance(exc, BrokenProcessPool):
            _pool = None
        return await asyncio.to_thread(fn, *args)


def _init_worker():
    import matplotlib
    matplotlib.use("Agg")


# ── worker functions (run in the export process) ────────────────────────────

def save_figure(fig_bytes: bytes, path: str, fmt: str, savefig: dict) -> List[str]:
    import pickle
    fig = pickle.loads(fig_bytes)
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    FigureCanvasAgg(fig)
    fig.savefig(path, format=fmt, **savefig)
    return [path]


def uptake_pages(u: dict, t, log: bool, curves: bool, title: str, fmt: str, path: str, dpi: int) -> List[str]:
    import os
    import matplotlib
    from ui.dive.chart import rc_for
    from ui.dive.uptake_plot import export_pages
    with matplotlib.rc_context(rc_for(t)):
        figs = export_pages(u, list(range(len(u["peptides"]))), t, log=log, curves=curves, title=title)
        if fmt == "pdf":
            from matplotlib.backends.backend_pdf import PdfPages
            with PdfPages(path) as pdf:
                for f in figs:
                    pdf.savefig(f, facecolor="#ffffff")
            return [path]
        stem, ext = os.path.splitext(path)
        out = []
        for k, f in enumerate(figs):
            p = path if len(figs) == 1 else f"{stem}_p{k + 1}{ext}"
            f.savefig(p, format=fmt, dpi=dpi, facecolor="#ffffff")
            out.append(p)
        return out


def class_map(data: dict, t, ref, title: str, fmt: str, path: str, dpi: int) -> List[str]:
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from ui.dive.residue_figures import draw_class_map
    fig = Figure()
    FigureCanvasAgg(fig)
    fig.set_facecolor("#ffffff")
    draw_class_map(fig, data, t, ref, title)
    fig.savefig(path, format=fmt, dpi=dpi, facecolor="#ffffff")
    return [path]
