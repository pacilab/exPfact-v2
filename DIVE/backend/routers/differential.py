"""
DIVE - differential analysis endpoints.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    Endpoints for comparing two or more states. Incompatible states are
    reported as HTTP 409 with the specific conflicts and the reconciliation
    options available, so the client can present a decision rather than an
    error.

Inputs:  State specifications and comparison options.
Outputs: Woods-plot and residue-level differential payloads.
"""
from __future__ import annotations

from fastapi import APIRouter, HTTPException

from core import differential as diff
from core.serialize import jsonable
from models import (
    DifferentialProtectionRequest,
    DifferentialUptakeRequest,
    MatrixRequest,
)

router = APIRouter(prefix="/api/differential", tags=["differential"])


def _conflict(exc: diff.IncompatibleStatesError) -> HTTPException:
    return HTTPException(
        status_code=409,
        detail={
            "message": str(exc),
            "conflicts": exc.conflicts,
            "options": exc.options,
        },
    )


@router.post("/uptake")
def uptake(body: DifferentialUptakeRequest) -> dict:
    """Peptide-level differential uptake with significance testing."""
    specs = [s.model_dump() for s in body.states]
    try:
        return jsonable(diff.differential_uptake(
            specs,
            reference=body.reference,
            match_mode=body.match_mode,
            time_mode=body.time_mode,
            time_tolerance=body.time_tolerance,
            scale=body.scale,
            allow_mismatch=body.allow_mismatch,
            significance=body.significance,
            confidence=body.confidence,
            alpha=body.alpha,
            threshold=body.threshold,
            sum_over_time=body.sum_over_time,
            time_unit=body.time_unit,
            include_fitted=body.include_fitted,
        ))
    except diff.IncompatibleStatesError as exc:
        raise _conflict(exc) from exc
    except (ValueError, IndexError, KeyError) as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc


@router.post("/protection")
def protection(body: DifferentialProtectionRequest) -> dict:
    """Residue-level differential protection between ExPfact runs."""
    specs = [s.model_dump() for s in body.states]
    try:
        return jsonable(diff.differential_protection(
            specs,
            reference=body.reference,
            unit=body.unit,
            method=body.method,
            n_boot=body.n_boot,
            ci_level=body.ci_level,
            effect_floor=body.effect_floor,
            seed=body.seed,
            unresolved_iqr=body.unresolved_iqr,
        ))
    except diff.IncompatibleStatesError as exc:
        raise _conflict(exc) from exc
    except (ValueError, IndexError) as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc


@router.post("/matrix")
def matrix(body: MatrixRequest) -> dict:
    """Residue x state protection matrix for many-state comparisons."""
    specs = [s.model_dump() for s in body.states]
    try:
        return jsonable(diff.protection_matrix(specs, unit=body.unit, statistic=body.statistic))
    except diff.IncompatibleStatesError as exc:
        raise _conflict(exc) from exc
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
