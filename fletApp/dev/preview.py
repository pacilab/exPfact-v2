"""
Developer preview: launch the app with sample data preloaded.

Not used by the app itself. Example:
    PREVIEW_CSV=... PREVIEW_SEQ=... PREVIEW_PAGE=0 PREVIEW_DARK=1 python fletApp/dev/preview.py
"""
import asyncio
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import flet as ft  # noqa: E402

import main as app_main  # noqa: E402
from ui.app import App  # noqa: E402


async def preview(page: ft.Page):
    page.on_error = lambda e: print("CLIENT ERROR:", e.data, flush=True)
    app = App(page)
    if os.environ.get("DISPLAY") == ":5":  # nested test display: keep the default size (GL resize is flaky there)
        page.window.width = page.window.height = None
        page.window.min_width = page.window.min_height = None
    if os.environ.get("PREVIEW_RESULTS"):  # scratch results dir, not saved to settings.json
        os.makedirs(os.environ["PREVIEW_RESULTS"], exist_ok=True)
        app.settings._data["results_dir"] = os.environ["PREVIEW_RESULTS"]
        os.chdir(os.environ["PREVIEW_RESULTS"])
    pages = app_main._pages(app)
    app.mount(pages)
    fit = pages[0]
    if os.environ.get("PREVIEW_DARK") == "1" and not app.dark:
        app._toggle_theme()
    if os.environ.get("PREVIEW_LIGHT") == "1" and app.dark:
        app._toggle_theme()
    if os.environ.get("PREVIEW_DEXP"):
        fit.mode.value = "legacy"
        fit._mode_changed("legacy")
        fit._suppress_nan_prompt = True
        fit.dexp.value = os.environ["PREVIEW_DEXP"]
        fit.ass.value = os.environ["PREVIEW_ASS"]
    if os.environ.get("PREVIEW_CSV"):
        fit.csv.value = os.environ["PREVIEW_CSV"]
        await fit._csv_changed(fit.csv.value)
    if os.environ.get("PREVIEW_SEQ"):
        fit.seq.value = os.environ["PREVIEW_SEQ"]
    fit._reload()
    await asyncio.sleep(1.5)
    if os.environ.get("PREVIEW_PLOT"):
        fit.plot_kind.value = os.environ["PREVIEW_PLOT"]
        fit._plot_opts()
    if os.environ.get("PREVIEW_EXCLUDE"):
        fit.excluded = [int(x) for x in os.environ["PREVIEW_EXCLUDE"].split(",")]
        fit._exclusion_changed()
    if os.environ.get("PREVIEW_SCROLL"):
        await asyncio.sleep(1.0)
        await fit.overview_col.scroll_to(offset=float(os.environ["PREVIEW_SCROLL"]), duration=0)
    if os.environ.get("PREVIEW_CONSOLE") == "1":
        app.console.toggle(True)
    if os.environ.get("PREVIEW_RUN") == "1":
        fit.rep.value = int(os.environ.get("PREVIEW_REP", "1"))
        fit.ncores.value = 1
        await fit._run()
    dlg = os.environ.get("PREVIEW_DIALOG")
    if dlg == "exclusion":
        page.run_task(fit._open_exclusion)
    elif dlg == "anneal":
        page.run_task(fit._configure_anneal)
    elif dlg == "fill":
        page.run_task(fit._open_fill_from_overview)
    elif dlg == "preview":
        page.run_task(fit._preview)
    if os.environ.get("PREVIEW_PAGE"):
        app._show(int(os.environ["PREVIEW_PAGE"]))
    if os.environ.get("PREVIEW_DIVE_RUN"):
        from ui.dive import api as dive_api
        dive = next(p for p in pages if p.nav_label == "DIVE")
        for path in os.environ["PREVIEW_DIVE_RUN"].split(","):
            det = await dive_api.run(path)
            dive.state.add_dataset(path, os.path.basename(path), "run", {"kind": "run", "path": path,
                                   "label": os.path.basename(path)}, det, det.get("warnings", []))
        if os.environ.get("PREVIEW_DIVE_REF"):
            dive.state.references[dive.state.active_id] = os.environ["PREVIEW_DIVE_REF"]
        dive.state.set_view(os.environ.get("PREVIEW_DIVE_VIEW", "results"))
        if os.environ.get("PREVIEW_DIVE_SECTION"):
            v = dive.views[dive.state.view]
            v._section(os.environ["PREVIEW_DIVE_SECTION"])
        if os.environ.get("PREVIEW_COUPLING_PICK"):
            await asyncio.sleep(6)
            sec = dive.views["results"].sections.get("CouplingSection")
            kind, _, val = os.environ["PREVIEW_COUPLING_PICK"].partition(":")
            if sec is not None:
                if kind == "res":
                    sec.select_residue(int(val))
                else:
                    a_, b_ = val.split(",")
                    sec.select_pair(int(a_), int(b_))
        if os.environ.get("PREVIEW_CLUSTER_FOCUS"):
            await asyncio.sleep(6)
            dive.state.set_cluster_focus(int(os.environ["PREVIEW_CLUSTER_FOCUS"]))
        if os.environ.get("PREVIEW_DIVE_SCROLL"):
            await asyncio.sleep(3)
            try:
                await dive.views[dive.state.view].control.scroll_to(offset=float(os.environ["PREVIEW_DIVE_SCROLL"]),
                                                                    duration=0)
            except Exception as exc:
                print("scroll failed", exc)
        if os.environ.get("PREVIEW_DIVE_PIN"):
            dive.state.set_pinned(int(os.environ["PREVIEW_DIVE_PIN"]))
    if os.environ.get("PREVIEW_PAGE"):
        app._show(int(os.environ["PREVIEW_PAGE"]))
    if os.environ.get("PREVIEW_CYCLE") == "1":
        for i in range(len(app.pages)):
            app._show(i)
            print("shown", app.pages[i].nav_label, flush=True)
            await asyncio.sleep(1.5)
        for v in ("workspace", "results", "differential"):
            dive = next(p for p in app.pages if p.nav_label == "DIVE")
            app._show(app.pages.index(dive))
            dive.state.set_view(v)
            print("dive view", v, flush=True)
            await asyncio.sleep(2)
        app._toggle_theme()
        await asyncio.sleep(2)
        app._toggle_theme()
        print("cycle done", flush=True)
    if os.environ.get("PREVIEW_SUB"):
        p = app.pages[app.current]
        p.switch.value = os.environ["PREVIEW_SUB"]
        p._switch(os.environ["PREVIEW_SUB"])


if __name__ == "__main__":
    ft.run(preview, assets_dir=os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "assets"))
