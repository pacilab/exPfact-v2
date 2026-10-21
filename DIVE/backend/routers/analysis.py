"""
DIVE - single-result analysis endpoints.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    Endpoints backing the absolute-analysis views: protection profile,
    uptake curves, fit diagnostics, the solution ensemble, coverage,
    back-exchange and isotopic envelopes.

Inputs:  Run references plus display options.
Outputs: Plot-ready JSON payloads.
"""
from __future__ import annotations

from pathlib import Path

from fastapi import APIRouter, HTTPException

from core import absolute, envelopes, recompute
from core.identifiability import read_reference
from core.loaders import RunLoadError, load_run
from core.serialize import jsonable
from models import (
    EnsembleRequest,
    EnvelopeRequest,
    ProfileRequest,
    ReplicateRequest,
    RunRef,
    UptakeRequest,
)

router = APIRouter(prefix="/api/absolute", tags=["absolute"])


def _load(path: str):
    try:
        return load_run(path)
    except RunLoadError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc


@router.post("/profile")
def profile(body: ProfileRequest) -> dict:
    """Residue-resolved protection with ensemble uncertainty."""
    bundle = _load(body.path)
    reference = None
    if body.reference_pfact:
        ref_path = Path(body.reference_pfact)
        if not ref_path.is_file():
            raise HTTPException(status_code=404, detail=f"{ref_path} not found")
        try:
            reference = read_reference(ref_path, bundle.n_residues)
        except ValueError as exc:
            raise HTTPException(status_code=400, detail=str(exc)) from exc
    try:
        return jsonable(absolute.protection_profile(
            bundle,
            unit=body.unit,
            percentiles=tuple(body.percentiles),
            unresolved_iqr=body.unresolved_iqr,
            reference_lnp=reference,
            exclude_threshold=body.exclude_threshold,
        ))
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc


@router.post("/uptake")
def uptake(body: UptakeRequest) -> dict:
    """Measured and predicted uptake, with continuous recomputed curves."""
    bundle = _load(body.path)
    try:
        return jsonable(absolute.uptake_curves(
            bundle,
            peptide_rows=body.peptide_rows,
            scale=body.scale,
            time_unit=body.time_unit,
            dense=body.dense,
            t_min=body.t_min,
            t_max=body.t_max,
            n_points=body.n_points,
            kint_reference=body.kint_reference,
            source=body.source,
        ))
    except (ValueError, recompute.RecomputeError) as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc


@router.post("/fit-quality")
def fit_quality(body: RunRef) -> dict:
    """Per-peptide residuals, parity and the replicate cost distribution."""
    return jsonable(absolute.fit_quality(_load(body.path)))


@router.post("/ensemble")
def ensemble(body: EnsembleRequest) -> dict:
    """The accepted solution ensemble as drawn lines."""
    try:
        return jsonable(absolute.ensemble_view(
            _load(body.path),
            unit=body.unit,
            max_lines=body.max_lines,
        ))
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc


@router.post("/coverage")
def coverage(body: RunRef) -> dict:
    """Peptide coverage, redundancy and digestion characteristics."""
    try:
        return jsonable(absolute.coverage_report(_load(body.path)))
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc


@router.post("/back-exchange")
def back_exchange(body: RunRef) -> dict:
    """Fitted back-exchange per peptide."""
    try:
        return jsonable(absolute.back_exchange_report(_load(body.path)))
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc


@router.post("/replicate")
def replicate(body: ReplicateRequest) -> dict:
    """One named replicate's own solution, for leaderboard drill-down."""
    try:
        return jsonable(absolute.replicate_profile(_load(body.path), body.replicate, body.unit))
    except FileNotFoundError as exc:
        raise HTTPException(status_code=404, detail=str(exc)) from exc


@router.post("/envelope")
def envelope(body: EnvelopeRequest) -> dict:
    """Predicted isotopic envelopes for one peptide across the time course."""
    try:
        return jsonable(envelopes.peptide_envelope(
            _load(body.path),
            peptide_row=body.peptide_row,
            charge=body.charge,
            times=body.times,
            time_unit=body.time_unit,
            source=body.source,
            kint_reference=body.kint_reference,
        ))
    except (ValueError, IndexError, recompute.RecomputeError) as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
