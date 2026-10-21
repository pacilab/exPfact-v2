"""
DIVE - replicate-ensemble endpoints.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    What the full replicate ensemble determines: the indistinguishable set,
    the representative profile and its competitors, per-residue groups, the
    branching profile, coupling, the global-structure null test, split-half reproducibility
    and comparison with an independent reference. The cheap overview comes
    back in one call; the heavier tests are separate so a view can load
    them only when they are opened.

Inputs:  Run references plus the keep threshold.
Outputs: Plot-ready JSON payloads.
"""
from __future__ import annotations

from pathlib import Path

from fastapi import APIRouter, HTTPException

from core import clustering, identifiability as ident, resolvability
from core.loaders import RunLoadError, load_run
from core.replicates import ReplicateError
from core.serialize import jsonable
from models import (ClusterRequest, IdentifiabilityRequest, PairRequest, ReferenceRequest, ResidueRequest,
                    SplitHalfRequest)

router = APIRouter(prefix="/api/ensemble", tags=["ensemble"])


def _analysis(body: IdentifiabilityRequest) -> ident.Analysis:
    try:
        return ident.analyse(load_run(body.path), keep_p=body.keep_p, runs=body.runs)
    except (RunLoadError, ReplicateError) as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc


@router.post("/overview")
def overview(body: IdentifiabilityRequest) -> dict:
    """Indistinguishable set, estimators, residue groups, density and cost landscape."""
    return jsonable(ident.overview(_analysis(body)))


@router.post("/coupling")
def coupling(body: IdentifiabilityRequest) -> dict:
    """Residue correlations, compensating pairs and locked mode choices."""
    return jsonable(ident.coupling(_analysis(body)))


@router.post("/resolvability")
def resolvability_(body: IdentifiabilityRequest) -> dict:
    """Why each residue is or is not determined: blocks, swaps, time window, back-exchange, local information."""
    analysis = _analysis(body)
    try:
        return jsonable(resolvability.diagnose(analysis, ident.coupling(analysis)))
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc


@router.post("/clusters")
def clusters(body: ClusterRequest) -> dict:
    """Whole-run clustering: z-score -> PCA -> HDBSCAN, null test, bootstrap stability, centres."""
    return jsonable(clustering.run_clustering(
        _analysis(body), min_cluster_size_=body.min_cluster_size, pca_variance=body.pca_variance,
        n_boot=body.n_boot, embedding=body.embedding))


@router.post("/pair")
def pair(body: PairRequest) -> dict:
    """Per-run values of two residues, their groups and correlation."""
    try:
        return jsonable(ident.pair_detail(_analysis(body), body.res_a, body.res_b))
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc


@router.post("/residue")
def residue(body: ResidueRequest) -> dict:
    """One residue: per-run values, groups, correlation with every residue, covering peptides."""
    try:
        return jsonable(ident.residue_detail(_analysis(body), body.residue))
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc


@router.post("/structure")
def structure(body: IdentifiabilityRequest) -> dict:
    """Whole-profile clustering tested against a column-shuffled null."""
    return jsonable(ident.global_structure(_analysis(body)))


@router.post("/branches")
def branches(body: IdentifiabilityRequest) -> dict:
    """Branching profile: groups as nodes, and the share of runs on each group-to-group path."""
    return jsonable(ident.branch_flows(_analysis(body)))


@router.post("/split-half")
def split_half(body: SplitHalfRequest) -> dict:
    """Reproducibility of each reporting rule between two disjoint halves of the runs."""
    return jsonable(ident.split_half(_analysis(body), n_splits=body.n_splits))


@router.post("/reference")
def reference(body: ReferenceRequest) -> dict:
    """Censoring-aware comparison of every estimator with an independent reference."""
    analysis = _analysis(body)
    path = Path(body.reference).expanduser()
    if not path.is_file():
        raise HTTPException(status_code=404, detail=f"{path} not found")
    try:
        ref = ident.read_reference(path, analysis.reps.lnp.shape[1])
        return jsonable(ident.reference_comparison(analysis, ref))
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
