"""
Tests for ui.app._route_task_error: in --web mode several windows share one
event loop, and a failed background task must be reported in its own window,
whichever window's code happens to be running when the failure is reported.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Run with:  python -m pytest fletApp/tests -q
"""
from __future__ import annotations

import asyncio
import contextvars
import gc
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from flet.controls import context as flet_context  # noqa: E402

from ui import app as app_mod  # noqa: E402


class _FakeApp:
    def __init__(self, page):
        self.page = page
        self.errors = []

    def _on_task_error(self, loop, context):
        self.errors.append(context)


def _run_with_two_windows(scenario):
    page_a, page_b = object(), object()
    a, b = _FakeApp(page_a), _FakeApp(page_b)
    app_mod._LIVE_APPS.add(a)
    app_mod._LIVE_APPS.add(b)
    try:
        asyncio.run(scenario(page_a, page_b))
    finally:
        app_mod._LIVE_APPS.discard(a)
        app_mod._LIVE_APPS.discard(b)
    return a, b


def test_unretrieved_task_error_goes_to_the_task_window():
    async def scenario(page_a, page_b):
        asyncio.get_running_loop().set_exception_handler(app_mod._route_task_error)

        async def fail():
            raise RuntimeError("boom")

        flet_context._context_page.set(page_b)   # window B starts the task
        task = asyncio.create_task(fail())
        await asyncio.sleep(0.01)
        flet_context._context_page.set(page_a)   # window A's code runs when it is reported
        del task
        gc.collect()
        await asyncio.sleep(0.01)

    a, b = _run_with_two_windows(scenario)
    assert not a.errors and len(b.errors) == 1


def test_failed_callback_error_goes_to_its_window():
    async def scenario(page_a, page_b):
        loop = asyncio.get_running_loop()
        loop.set_exception_handler(app_mod._route_task_error)
        ctx_b = contextvars.copy_context()
        ctx_b.run(flet_context._context_page.set, page_b)
        flet_context._context_page.set(page_a)

        def fail():
            raise RuntimeError("boom")

        # Python 3.12+ calls the handler inside the callback's own context
        loop.call_soon(fail, context=ctx_b)
        await asyncio.sleep(0.01)

    a, b = _run_with_two_windows(scenario)
    assert not a.errors and len(b.errors) == 1
