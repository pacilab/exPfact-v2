"""
DIVE - discovery and run-metadata endpoints.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    Endpoints for browsing the local filesystem, scanning for ExPfact
    results and reading a run's provenance. DIVE reads results in
    place, so these replace the upload step an ordinary web app would have.

Inputs:  Directory paths supplied by the user.
Outputs: Discovered runs, run metadata and DynamX state listings.
"""
from __future__ import annotations

from pathlib import Path

from fastapi import APIRouter, HTTPException

from core import bridge, discovery, dynamx
from core.loaders import RunLoadError, clear_cache, load_run
from core.serialize import jsonable
from models import DynamxRequest, PathBody, RunRef

router = APIRouter(prefix="/api", tags=["datasets"])


@router.get("/capabilities")
def capabilities() -> dict:
    """Which optional ExPfact components this installation provides."""
    return bridge.capabilities()


@router.post("/browse")
def browse(body: PathBody) -> dict:
    """List subdirectories of a path, tagging those that hold results."""
    try:
        return discovery.browse(body.path)
    except (NotADirectoryError, PermissionError, FileNotFoundError) as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc


@router.post("/scan")
def scan(body: PathBody) -> dict:
    """Find every ExPfact run beneath a directory."""
    try:
        return jsonable(discovery.scan(body.path, body.max_depth, body.with_summary))
    except (FileNotFoundError, NotADirectoryError) as exc:
        raise HTTPException(status_code=404, detail=str(exc)) from exc


@router.post("/run")
def run_details(body: RunRef) -> dict:
    """Full provenance and inventory for one run folder."""
    try:
        bundle = load_run(body.path)
    except RunLoadError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc

    exp = bundle.experimental
    return jsonable({
        "path": str(bundle.path),
        "label": body.label or bundle.path.name,
        "prefix": bundle.prefix,
        "settings": bundle.settings,
        "warnings": bundle.warnings,
        "n_residues": bundle.n_residues,
        "n_peptides": bundle.n_peptides,
        "sequence": bundle.sequence,
        "uptake_scale": bundle.uptake_scale,
        "temperature": bundle.temperature,
        "best_replicate": bundle.best_replicate,
        "n_replicates": len(bundle.leaderboard),
        "n_accepted": 0 if bundle.ensemble is None else int(bundle.ensemble.shape[0]),
        "has_ensemble": bundle.ensemble is not None,
        "has_back_exchange": bundle.bx_pct is not None or bundle.tau_hr is not None,
        "has_experimental": exp is not None,
        "experimental": None if exp is None else {
            "source": exp.source,
            "scale": exp.scale,
            "steps": exp.steps,
            "n_timepoints": int(len(exp.times_hr)),
            "times_hr": exp.times_hr,
        },
        "assignments": None if bundle.assignments is None else bundle.assignments,
    })


@router.post("/reload")
def reload_all() -> dict:
    """Drop every cached run so edited folders are re-read."""
    clear_cache()
    return {"status": "ok"}


@router.post("/dynamx/states")
def dynamx_states(body: DynamxRequest) -> dict:
    """States available in a DynamX export, and which format it is."""
    path = Path(body.path)
    if not path.is_file():
        raise HTTPException(status_code=404, detail=f"{path} is not a file")
    try:
        return {
            "path": str(path),
            "states": dynamx.list_states(path),
            "format": "state" if dynamx.is_state_format(path) else "cluster",
        }
    except (OSError, ValueError, StopIteration) as exc:
        raise HTTPException(status_code=400, detail=f"Could not read {path.name}: {exc}") from exc
