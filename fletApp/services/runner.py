"""
Script runner for the Flet GUI.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Runs one python/ script at a time as an asyncio subprocess: same
    interpreter, PYTHONPATH and PYTHONHOME removed from the environment,
    stdout+stderr merged, working directory = the folder the caller gives
    (the results directory, or a fit's own run folder). Output is streamed line by line to a
    callback, and a JSON object printed by the script (e.g. MD2Pfact.py
    --json-output) is parsed out of the buffered
    output at the end.

    Each script starts in its own process group (a new session on POSIX, a
    new process group on Windows), so Stop ends the whole tree: the script,
    its multiprocessing workers, and the per-stage exPfact.py processes an
    annealing run starts. SIGTERM goes first; whatever is still alive after
    a grace period gets SIGKILL.
"""

import asyncio
import json
import os
import signal
import subprocess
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
    kill_timer: Optional[asyncio.TimerHandle] = None   # pending SIGKILL after Stop


LineCallback = Callable[[str, str], None]          # (text, kind) kind: out|cmd|err|info|ok
KILL_GRACE_S = 5.0          # SIGTERM -> SIGKILL escalation delay
MAX_BUFFER_LINES = 20000    # output kept for the end-of-run JSON scan
MAX_LINE_BYTES = 1 << 20    # longer lines are split rather than failing the reader
FinishCallback = Callable[[JobResult], Awaitable[None] | None]


def _extract_json(buffer: str) -> Optional[Any]:
    """First '{' to last '}' of the whole output."""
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

    def __init__(self, on_line: LineCallback, on_state: Callable[[], None],
                 log_dir: Optional[str] = None):
        self.on_line = on_line
        self.on_state = on_state
        self.log_dir = log_dir     # passed to scripts as EXPFACT_LOG_DIR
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
        # scripts log to the Settings logs folder, tagged with this run's id
        if self.log_dir:
            env["EXPFACT_LOG_DIR"] = self.log_dir
        env["EXPFACT_RUN_ID"] = f"{os.path.splitext(script)[0]}-{time.strftime('%Y%m%dT%H%M%S')}"
        os.makedirs(cwd, exist_ok=True)

        self.job = Job(script, list(args))
        shown = " ".join(_quote(a) for a in args)
        self.on_line(f"$ {os.path.basename(sys.executable)} {script} {shown}", "cmd")
        self.on_state()

        buffer: List[str] = []
        exit_code: Optional[int] = None
        try:
            group = ({"start_new_session": True} if os.name == "posix"
                     else {"creationflags": subprocess.CREATE_NEW_PROCESS_GROUP})
            proc = await asyncio.create_subprocess_exec(
                sys.executable, full, *args,
                cwd=cwd, env=env,
                stdout=asyncio.subprocess.PIPE,
                stderr=asyncio.subprocess.STDOUT,
                limit=MAX_LINE_BYTES,
                **group,
            )
            self.job.process = proc
            assert proc.stdout is not None
            while True:
                try:
                    raw = await proc.stdout.readuntil(b"\n")
                except asyncio.IncompleteReadError as exc:   # end of output (last line may lack \n)
                    raw = exc.partial
                except asyncio.LimitOverrunError as exc:
                    # a line longer than the limit: pass it on in pieces (readline would drop it)
                    raw = await proc.stdout.read(max(exc.consumed, 1))
                if not raw:
                    break
                line = raw.decode(errors="ignore").rstrip("\n")
                buffer.append(line)
                if len(buffer) > MAX_BUFFER_LINES:
                    del buffer[: len(buffer) - MAX_BUFFER_LINES]
                if line.strip() and not _is_json_line(line):
                    kind = "err" if _looks_like_error(line) else "out"
                    self.on_line(line, kind)
            exit_code = await proc.wait()
        except Exception as exc:  # spawn failure
            self.on_line(f"Could not start {script}: {exc}", "err")

        if self.job.kill_timer is not None:
            # the job is over: never let the pending SIGKILL reach a later process that
            # reuses this group id; kill stragglers that ignored SIGTERM now instead
            self.job.kill_timer.cancel()
            _signal_tree(self.job.process.pid, force=True)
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
        """Terminate the running script and everything it started; escalate to a kill."""
        if self.job and self.job.process and self.job.process.returncode is None:
            self.job.cancelled = True
            pid = self.job.process.pid
            _signal_tree(pid, force=False)
            if self.job.kill_timer is not None:   # Stop pressed again: one timer only
                self.job.kill_timer.cancel()
            try:
                self.job.kill_timer = asyncio.get_running_loop().call_later(
                    KILL_GRACE_S, _signal_tree, pid, True)
            except RuntimeError:     # no loop (shutdown): kill at once
                _signal_tree(pid, force=True)

    async def stop_and_wait(self, timeout: float = KILL_GRACE_S + 2.0) -> None:
        """Stop and wait until the process tree is gone (used before the window closes)."""
        job = self.job
        if not (job and job.process and job.process.returncode is None):
            return
        self.stop()
        try:
            await asyncio.wait_for(job.process.wait(), timeout)
        except asyncio.TimeoutError:
            _signal_tree(job.process.pid, force=True)
        _signal_tree(job.process.pid, force=True)   # stragglers in the group


def _signal_tree(pid: int, force: bool) -> None:
    """SIGTERM (or SIGKILL when *force*) the process group led by *pid*."""
    try:
        if os.name == "posix":
            os.killpg(pid, signal.SIGKILL if force else signal.SIGTERM)
        else:
            subprocess.run(["taskkill", "/PID", str(pid), "/T"] + (["/F"] if force else []),
                           capture_output=True, timeout=10)
    except (ProcessLookupError, PermissionError, OSError, subprocess.SubprocessError):
        pass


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
