"""
Script runner for the Flet GUI.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Runs one python/ script at a time as an asyncio subprocess, the same
    way the PyQt GUI's QProcess did: same interpreter, PYTHONPATH and
    PYTHONHOME removed from the environment, stdout+stderr merged, working
    directory = results directory. Output is streamed line by line to a
    callback, and a JSON object printed by the script (e.g. MD2Pfact.py
    --json-output) is parsed out of the buffered
    output at the end, exactly like the PyQt GUI.
"""

import asyncio
import json
import os
import sys
import time
from dataclasses import dataclass, field
from typing import Any, Awaitable, Callable, List, Optional

from services.paths import script_path


@dataclass
class JobResult:
    script: str
    ok: bool
    exit_code: Optional[int]
    message: str
    json: Optional[dict] = None
    elapsed: float = 0.0
    cancelled: bool = False


@dataclass
class Job:
    script: str
    args: List[str]
    started: float = field(default_factory=time.monotonic)
    process: Optional[asyncio.subprocess.Process] = None
    cancelled: bool = False


LineCallback = Callable[[str, str], None]          # (text, kind) kind: out|cmd|err|info|ok
FinishCallback = Callable[[JobResult], Awaitable[None] | None]


def _extract_json(buffer: str) -> Optional[Any]:
    """First '{' to last '}' of the whole output, as the PyQt GUI did."""
    start, end = buffer.find("{"), buffer.rfind("}")
    if start == -1 or end == -1 or end < start:
        return None
    try:
        return json.loads(buffer[start:end + 1])
    except (json.JSONDecodeError, TypeError):
        return None


def _is_json_line(line: str) -> bool:
    s = line.strip()
    if not (s.startswith("{") and s.endswith("}")):
        return False
    try:
        json.loads(s)
        return True
    except json.JSONDecodeError:
        return False


class ScriptRunner:
    """Single-slot runner; `busy` is True while a script is running."""

    def __init__(self, on_line: LineCallback, on_state: Callable[[], None]):
        self.on_line = on_line
        self.on_state = on_state
        self.job: Optional[Job] = None

    @property
    def busy(self) -> bool:
        return self.job is not None

    def elapsed(self) -> float:
        return time.monotonic() - self.job.started if self.job else 0.0

    async def run(self, script: str, args: List[str], cwd: str,
                  on_finish: Optional[FinishCallback] = None) -> Optional[JobResult]:
        if self.busy:
            self.on_line("Another process is already running.", "err")
            return None
        full = script_path(script)
        if not os.path.exists(full):
            self.on_line(f"Script not found: {full}", "err")
            return None

        env = dict(os.environ)
        env.pop("PYTHONPATH", None)
        env.pop("PYTHONHOME", None)
        env["PYTHONUNBUFFERED"] = "1"
        os.makedirs(cwd, exist_ok=True)

        self.job = Job(script, list(args))
        shown = " ".join(_quote(a) for a in args)
        self.on_line(f"$ {os.path.basename(sys.executable)} {script} {shown}", "cmd")
        self.on_state()

        buffer: List[str] = []
        exit_code: Optional[int] = None
        try:
            proc = await asyncio.create_subprocess_exec(
                sys.executable, full, *args,
                cwd=cwd, env=env,
                stdout=asyncio.subprocess.PIPE,
                stderr=asyncio.subprocess.STDOUT,
            )
            self.job.process = proc
            assert proc.stdout is not None
            while True:
                raw = await proc.stdout.readline()
                if not raw:
                    break
                line = raw.decode(errors="ignore").rstrip("\n")
                buffer.append(line)
                if line.strip() and not _is_json_line(line):
                    kind = "err" if _looks_like_error(line) else "out"
                    self.on_line(line, kind)
            exit_code = await proc.wait()
        except Exception as exc:  # spawn failure
            self.on_line(f"Could not start {script}: {exc}", "err")

        job = self.job
        self.job = None
        elapsed = time.monotonic() - job.started
        output = "\n".join(buffer)
        payload = None
        if job.cancelled:
            result = JobResult(script, False, exit_code, "Process stopped by user.",
                               elapsed=elapsed, cancelled=True)
        elif exit_code == 0:
            payload = _extract_json(output)
            if isinstance(payload, dict) and "error" in payload and len(payload) == 1:
                result = JobResult(script, False, exit_code, str(payload["error"]), elapsed=elapsed)
            else:
                result = JobResult(script, True, exit_code, "Process completed.",
                                   json=payload if isinstance(payload, dict) else None,
                                   elapsed=elapsed)
        else:
            msg = "Process crashed." if exit_code is None or exit_code < 0 else f"Process failed (code: {exit_code})."
            result = JobResult(script, False, exit_code, msg, elapsed=elapsed)

        self.on_line(f"── {result.message}  ({_fmt_elapsed(elapsed)})", "ok" if result.ok else "err")
        self.on_state()
        if on_finish:
            maybe = on_finish(result)
            if asyncio.iscoroutine(maybe):
                await maybe
        return result

    def stop(self) -> None:
        if self.job and self.job.process and self.job.process.returncode is None:
            self.job.cancelled = True
            self.job.process.terminate()


def _quote(arg: str) -> str:
    return f'"{arg}"' if (" " in arg or not arg) else arg


def _looks_like_error(line: str) -> bool:
    low = line.lower()
    return ("traceback" in low or low.startswith("error") or "error:" in low
            or "exception" in low and ":" in low)


def _fmt_elapsed(sec: float) -> str:
    m, s = divmod(int(sec), 60)
    h, m = divmod(m, 60)
    return f"{h:d}:{m:02d}:{s:02d}" if h else f"{m:02d}:{s:02d}"


fmt_elapsed = _fmt_elapsed
