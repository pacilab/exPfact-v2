"""
Tests for services.runner: Stop must end the whole process tree.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Run with:  python -m pytest fletApp/tests -q
"""
from __future__ import annotations

import asyncio
import os
import sys
import tempfile
import time
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from services import runner as runner_mod  # noqa: E402

PARENT = """
import subprocess, sys, time
child = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(120)"])
print(f"CHILD {child.pid}", flush=True)
time.sleep(120)
"""


def _alive(pid: int) -> bool:
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    # a zombie still answers kill(0); it is dead for our purpose
    try:
        with open(f"/proc/{pid}/stat") as fh:
            return fh.read().split()[2] != "Z"
    except OSError:
        return True


@pytest.mark.skipif(os.name != "posix", reason="process-group test uses POSIX signals")
def test_stop_kills_grandchildren(monkeypatch):
    with tempfile.TemporaryDirectory() as tmp:
        script = Path(tmp) / "parent.py"
        script.write_text(PARENT)
        monkeypatch.setattr(runner_mod, "script_path", lambda name: str(script))
        lines: list[str] = []
        r = runner_mod.ScriptRunner(on_line=lambda t, k: lines.append(t), on_state=lambda: None)

        async def scenario():
            task = asyncio.create_task(r.run("parent.py", [], tmp))
            for _ in range(100):
                if any(t.startswith("CHILD ") for t in lines):
                    break
                await asyncio.sleep(0.05)
            child = int(next(t for t in lines if t.startswith("CHILD ")).split()[1])
            parent = r.job.process.pid
            r.stop()
            result = await asyncio.wait_for(task, 10)
            return parent, child, result

        parent, child, result = asyncio.run(scenario())
        assert result.cancelled
        deadline = time.time() + runner_mod.KILL_GRACE_S + 2
        while time.time() < deadline and (_alive(parent) or _alive(child)):
            time.sleep(0.1)
        assert not _alive(parent)
        assert not _alive(child), "grandchild survived Stop"


def test_long_line_is_split_not_dropped(monkeypatch):
    with tempfile.TemporaryDirectory() as tmp:
        script = Path(tmp) / "long.py"
        n = 3 * runner_mod.MAX_LINE_BYTES
        script.write_text(f"print('x' * {n}); print('END')")
        monkeypatch.setattr(runner_mod, "script_path", lambda name: str(script))
        lines: list[str] = []
        r = runner_mod.ScriptRunner(on_line=lambda t, k: lines.append(t), on_state=lambda: None)
        result = asyncio.run(r.run("long.py", [], tmp))
        assert result.ok
        assert sum(len(t) for t in lines if set(t) == {"x"}) == n
        assert "END" in lines
