"""
DIVE - filesystem discovery of ExPfact results.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    Walks a directory the user points at and classifies what it finds:
    plain result folders, regularization-annealing runs (stage1...stageN
    plus reg_annealing_config.json), and grouping directories that merely
    contain other results. Also provides the directory browser the UI uses
    to navigate the local filesystem, since DIVE reads results in
    place rather than uploading them.

Inputs:
    A directory path plus an optional scan depth.

Outputs:
    Serialisable descriptions of runs, annealing stage sets and groups.
"""
from __future__ import annotations

import json
import os
import re
from dataclasses import dataclass, asdict
from pathlib import Path
from typing import Any

from .loaders import is_run_folder, load_run, RunLoadError

STAGE_RE = re.compile(r"^stage(\d+)$", re.IGNORECASE)
ANNEALING_CONFIG = "reg_annealing_config.json"

#: Directories that never contain results worth listing.
_SKIP_DIRS = {"logs", "__pycache__", ".git", ".claude", "node_modules"}


@dataclass
class StageInfo:
    """One stage of a regularization-annealing run."""

    index: int
    name: str
    path: str
    harmonic: float | None = None
    perturb_std: float | None = None
    replicates: int | None = None
    top_percent: float | None = None


@dataclass
class Entry:
    """A discovered item: a run, an annealing set, or a grouping directory."""

    kind: str                      # 'run' | 'annealing' | 'group'
    name: str
    path: str
    relpath: str = ""              # path relative to the scanned root
    n_children: int = 0
    stages: list[StageInfo] | None = None
    default_stage: str | None = None
    summary: dict[str, Any] | None = None
    error: str | None = None


def _stage_dirs(path: Path) -> list[tuple[int, Path]]:
    """Return ``[(stage_number, dir)]`` sorted by stage number."""
    found: list[tuple[int, Path]] = []
    for child in path.iterdir():
        if not child.is_dir():
            continue
        m = STAGE_RE.match(child.name)
        if m and is_run_folder(child):
            found.append((int(m.group(1)), child))
    return sorted(found)


def is_annealing_run(path: Path) -> bool:
    """True when *path* holds a multi-stage regularization-annealing run."""
    if not path.is_dir():
        return False
    return bool(_stage_dirs(path))


def describe_annealing(path: Path) -> Entry:
    """
    Describe an annealing run, attaching each stage's schedule parameters.

    The last stage is the default selection because it carries the final,
    least-regularised solution, but every stage stays individually
    selectable so convergence across the schedule can be inspected.
    """
    stages_raw = _stage_dirs(path)
    schedule: list[dict[str, Any]] = []
    cfg_path = path / ANNEALING_CONFIG
    if cfg_path.is_file():
        try:
            schedule = json.loads(cfg_path.read_text()).get("stages", [])
        except (json.JSONDecodeError, OSError):
            schedule = []

    stages: list[StageInfo] = []
    for idx, stage_dir in stages_raw:
        params = schedule[idx - 1] if 0 < idx <= len(schedule) else {}
        stages.append(
            StageInfo(
                index=idx,
                name=stage_dir.name,
                path=str(stage_dir),
                harmonic=params.get("harm"),
                perturb_std=params.get("std"),
                replicates=params.get("rep"),
                top_percent=params.get("top"),
            )
        )

    return Entry(
        kind="annealing",
        name=path.name,
        path=str(path),
        n_children=len(stages),
        stages=stages,
        default_stage=stages[-1].path if stages else None,
    )


def summarise_run(path: Path) -> dict[str, Any]:
    """Cheap headline facts about a run, for list views and pickers."""
    bundle = load_run(path)
    s = bundle.settings
    return {
        "prefix": bundle.prefix,
        "n_residues": bundle.n_residues,
        "n_peptides": bundle.n_peptides,
        "n_solutions": 0 if bundle.ensemble is None else int(bundle.ensemble.shape[0]),
        "n_replicates": len(bundle.leaderboard),
        "best_cost": bundle.leaderboard[0][1] if bundle.leaderboard else None,
        "temperature": s.get("temperature"),
        "pH": s.get("pH"),
        "bx_correct": bool(s.get("bx_correct")),
        "bx_mode": s.get("bx_mode"),
        "norm_method": s.get("dynamix_norm_method"),
        "uptake_scale": bundle.uptake_scale,
        "state": s.get("dynamix_state"),
        "harmonic_factor": s.get("harmonic_factor"),
        "n_term_exclude": s.get("n_term_exclude"),
        "kint_reference": s.get("kint_reference"),
        "has_experimental": bundle.experimental is not None,
        "has_ensemble": bundle.ensemble is not None,
        "n_warnings": len(bundle.warnings),
    }


def classify(path: Path, with_summary: bool = True) -> Entry:
    """Classify a single directory without descending into its children."""
    if is_run_folder(path):
        entry = Entry(kind="run", name=path.name, path=str(path))
        if with_summary:
            try:
                entry.summary = summarise_run(path)
            except (RunLoadError, OSError, ValueError) as exc:
                entry.error = str(exc)
        return entry
    if is_annealing_run(path):
        return describe_annealing(path)
    n = 0
    try:
        n = sum(1 for c in path.iterdir() if c.is_dir() and c.name not in _SKIP_DIRS)
    except OSError:
        pass
    return Entry(kind="group", name=path.name, path=str(path), n_children=n)


def scan(path: str | Path, max_depth: int = 2, with_summary: bool = True) -> dict[str, Any]:
    """
    Scan *path* for ExPfact results.

    A run folder or annealing run is reported directly. Anything else is
    treated as a container and its subtree searched down to *max_depth*,
    so pointing at a protein directory (which holds several fitting
    conditions) or at a whole project directory both do the right thing.
    """
    root = Path(path).expanduser().resolve()
    if not root.exists():
        raise FileNotFoundError(f"{root} does not exist")
    if not root.is_dir():
        raise NotADirectoryError(f"{root} is not a directory")

    self_entry = classify(root, with_summary=with_summary)
    if self_entry.kind in ("run", "annealing"):
        return {"root": str(root), "self": asdict(self_entry), "entries": []}

    found: list[Entry] = []

    def walk(current: Path, depth: int) -> None:
        if depth > max_depth:
            return
        try:
            children = sorted(
                c for c in current.iterdir() if c.is_dir() and c.name not in _SKIP_DIRS
            )
        except PermissionError:
            return
        for child in children:
            if is_run_folder(child):
                entry = Entry(kind="run", name=child.name, path=str(child))
                if with_summary:
                    try:
                        entry.summary = summarise_run(child)
                    except (RunLoadError, OSError, ValueError) as exc:
                        entry.error = str(exc)
                found.append(entry)
            elif is_annealing_run(child):
                found.append(describe_annealing(child))
            else:
                walk(child, depth + 1)

    walk(root, 1)
    for entry in found:
        try:
            entry.relpath = str(Path(entry.path).relative_to(root))
        except ValueError:  # pragma: no cover - entries always live under root
            entry.relpath = entry.name
    return {
        "root": str(root),
        "self": asdict(self_entry),
        "entries": [asdict(e) for e in found],
    }


def browse(path: str | Path | None = None) -> dict[str, Any]:
    """
    List a directory for the filesystem picker.

    Returns the directory's immediate subdirectories, each tagged with
    whether it is (or contains) ExPfact results, so the user can navigate
    to their results without leaving the app.
    """
    root = Path(path).expanduser().resolve() if path else Path.home()
    if not root.is_dir():
        raise NotADirectoryError(f"{root} is not a directory")

    items: list[dict[str, Any]] = []
    try:
        children = sorted(c for c in root.iterdir() if c.is_dir())
    except PermissionError as exc:
        raise PermissionError(f"Cannot read {root}: {exc}") from exc

    for child in children:
        if child.name.startswith(".") or child.name in _SKIP_DIRS:
            continue
        try:
            kind = (
                "run" if is_run_folder(child)
                else "annealing" if is_annealing_run(child)
                else "group"
            )
        except PermissionError:
            continue
        items.append({"name": child.name, "path": str(child), "kind": kind})

    return {
        "path": str(root),
        "parent": str(root.parent) if root.parent != root else None,
        "home": str(Path.home()),
        "cwd": os.getcwd(),
        "items": items,
    }
