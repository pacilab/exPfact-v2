"""
In-process bridge to the DIVE backend.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    Calls DIVE's own FastAPI router functions directly (no server, no
    HTTP), with the same pydantic request models, so every number shown in
    the desktop app comes from exactly the code that serves the web app.
    HTTP errors raised by the routers are turned into DiveError, and a 409
    "states cannot be compared" error keeps its structured detail so the
    UI can offer the same reconciliation choices.
"""

from __future__ import annotations

import asyncio
import os
import re
import sys
from typing import Any, Callable, Optional

from services.paths import PROJECT_ROOT

DIVE_BACKEND = os.path.join(PROJECT_ROOT, "DIVE", "backend")
if DIVE_BACKEND not in sys.path:
    sys.path.insert(0, DIVE_BACKEND)

from fastapi import HTTPException  # noqa: E402

import models as M  # noqa: E402  (DIVE/backend/models.py)
from routers import analysis, datasets, differential, ensemble, exports  # noqa: E402
from core import identifiability as ident  # noqa: E402
from core.serialize import jsonable  # noqa: E402
from core.loaders import RunLoadError, load_run  # noqa: E402
from core.replicates import ReplicateError  # noqa: E402


class DiveError(Exception):
    def __init__(self, message: str, status: int = 400, detail: Any = None):
        super().__init__(message)
        self.status = status
        self.detail = detail

    @property
    def conflict(self) -> Optional[dict]:
        if self.status == 409 and isinstance(self.detail, dict) and "conflicts" in self.detail:
            return self.detail
        return None


def _call(fn: Callable, *args):
    try:
        return fn(*args)
    except HTTPException as exc:
        detail = exc.detail
        msg = detail.get("message", str(detail)) if isinstance(detail, dict) else str(detail)
        raise DiveError(msg, exc.status_code, detail) from exc
    except ValueError as exc:  # the web app's global handler turns these into 400s
        raise DiveError(str(exc), 400) from exc
    except (OSError, RuntimeError, KeyError, IndexError) as exc:
        # unreadable folders, missing files and failed recomputations must reach
        # the user as a message, not leave a view busy with nothing shown
        raise DiveError(f"{type(exc).__name__}: {exc}", 500) from exc


async def call(fn: Callable, *args):
    return await asyncio.to_thread(_call, fn, *args)


def _download(fn: Callable, body) -> tuple[bytes, str]:
    resp = _call(fn, body)
    m = re.search(r'filename="([^"]+)"', resp.headers.get("content-disposition", ""))
    return bytes(resp.body), (m.group(1) if m else "export")


# ── endpoints (names follow DIVE/frontend/src/api/client.ts) ───────────────

def health() -> dict:
    from core import bridge
    return {"project_root": PROJECT_ROOT, **bridge.capabilities()}


async def browse(path: str):
    return await call(datasets.browse, M.PathBody(path=path))


async def scan(path: str, max_depth: int = 3):
    return await call(datasets.scan, M.PathBody(path=path, max_depth=max_depth))


async def run(path: str):
    return await call(datasets.run_details, M.RunRef(path=path))


async def reload():
    return await call(datasets.reload_all)


async def dynamx_states(path: str):
    return await call(datasets.dynamx_states, M.DynamxRequest(path=path))


async def profile(**body):
    return await call(analysis.profile, M.ProfileRequest(**body))


async def uptake(**body):
    return await call(analysis.uptake, M.UptakeRequest(**body))


async def fit_quality(path: str):
    return await call(analysis.fit_quality, M.RunRef(path=path))


async def coverage(path: str):
    return await call(analysis.coverage, M.RunRef(path=path))


async def back_exchange(path: str):
    return await call(analysis.back_exchange, M.RunRef(path=path))


async def replicate(path: str, replicate: str, unit: str = "lnP"):
    return await call(analysis.replicate, M.ReplicateRequest(path=path, replicate=replicate, unit=unit))


async def envelope(**body):
    return await call(analysis.envelope, M.EnvelopeRequest(**body))


def _ident(path, keep_p, runs, **kw):
    return dict(path=path, keep_p=keep_p, runs=runs, **kw)


async def ensemble_overview(path, keep_p, runs="all"):
    return await call(ensemble.overview, M.IdentifiabilityRequest(**_ident(path, keep_p, runs)))


async def ensemble_coupling(path, keep_p, runs="all"):
    return await call(ensemble.coupling, M.IdentifiabilityRequest(**_ident(path, keep_p, runs)))


async def ensemble_resolvability(path, keep_p, runs="all"):
    return await call(ensemble.resolvability_, M.IdentifiabilityRequest(**_ident(path, keep_p, runs)))


async def ensemble_branches(path, keep_p, runs="all"):
    return await call(ensemble.branches, M.IdentifiabilityRequest(**_ident(path, keep_p, runs)))


async def ensemble_structure(path, keep_p, runs="all"):
    return await call(ensemble.structure, M.IdentifiabilityRequest(**_ident(path, keep_p, runs)))


async def ensemble_split_half(path, keep_p, n_splits=20, runs="all", progress=None):
    """*progress(done, total)* is called from the worker thread as each split finishes."""
    body = M.SplitHalfRequest(**_ident(path, keep_p, runs, n_splits=n_splits))
    return await asyncio.to_thread(_split_half_with_progress, body, progress)


def _split_half_with_progress(body, progress):
    from core import identifiability as _ident_mod
    try:
        analysis = ident.analyse(load_run(body.path), keep_p=body.keep_p, runs=body.runs)
    except (RunLoadError, ReplicateError) as exc:
        raise DiveError(str(exc), 400) from exc
    return jsonable(_ident_mod.split_half(analysis, n_splits=body.n_splits, progress=progress))


async def ensemble_reference(path, keep_p, reference, runs="all"):
    return await call(ensemble.reference, M.ReferenceRequest(**_ident(path, keep_p, runs, reference=reference)))


async def ensemble_average(path, keep_p, k: int, label: str, runs="all"):
    """The average profile of the k best runs (k = all runs when None), scored like every other candidate in
    "Which profile to report": cost through the forward model, % above best, runs fitting better, RMS to the
    middle run. Runs are ordered best first, so this matches the Runs selector of the protection profile."""
    return await asyncio.to_thread(_ensemble_average, path, keep_p, k, label, runs)


def _ensemble_average(path, keep_p, k, label, runs):
    import numpy as np
    try:
        a = ident.analyse(load_run(path), keep_p=keep_p, runs=runs)
    except (RunLoadError, ReplicateError) as exc:
        raise DiveError(str(exc), 400) from exc
    reps = a.reps
    k = reps.n_runs if k is None else max(1, min(int(k), reps.n_runs))
    prof = ident._profile_from(a, reps.lnp[:k].mean(axis=0))
    ssr = ident._score(a, prof)
    cost = None if ssr is None else float(ssr.sum() / reps.n_peptides)
    best = float(reps.cost[reps.best])
    feat, mid = a.features, reps.lnp[a.medoid]
    return jsonable({
        "key": "average", "label": label, "is_run": False, "run": None, "k": k,
        "note": f"Per-residue average of the {k} best runs (by cost): no run found this profile.",
        "cost": cost,
        "excess_pct": None if cost is None else 100.0 * (cost / best - 1.0),
        "runs_fitting_better": None if cost is None else float(np.mean(reps.cost < cost - 1e-12)),
        "rms_to_medoid": float(np.sqrt(np.mean((prof[feat] - mid[feat]) ** 2))),
        "profile": prof,
    })


async def ensemble_clusters(path, keep_p, runs="all", *, min_cluster_size=None, pca_variance=0.8, n_boot=30,
                            embedding="pca", progress=None):
    """*progress(done, total)* is called from the worker thread as bootstrap repeats finish."""
    body = M.ClusterRequest(**_ident(path, keep_p, runs, min_cluster_size=min_cluster_size,
                                     pca_variance=pca_variance, n_boot=n_boot, embedding=embedding))
    return await asyncio.to_thread(_clusters_with_progress, body, progress)


def _clusters_with_progress(body, progress):
    from core import clustering
    try:
        analysis = ident.analyse(load_run(body.path), keep_p=body.keep_p, runs=body.runs)
    except (RunLoadError, ReplicateError) as exc:
        raise DiveError(str(exc), 400) from exc
    return jsonable(clustering.run_clustering(analysis, min_cluster_size_=body.min_cluster_size,
                                              pca_variance=body.pca_variance, n_boot=body.n_boot,
                                              embedding=body.embedding, progress=progress))


async def ensemble_pair(path, keep_p, res_a, res_b, runs="all"):
    return await call(ensemble.pair, M.PairRequest(**_ident(path, keep_p, runs, res_a=res_a, res_b=res_b)))


async def ensemble_residue(path, keep_p, residue, runs="all"):
    return await call(ensemble.residue, M.ResidueRequest(**_ident(path, keep_p, runs, residue=residue)))


async def differential_uptake(body: dict):
    return await call(differential.uptake, M.DifferentialUptakeRequest(**body))


async def differential_protection(body: dict):
    return await call(differential.protection, M.DifferentialProtectionRequest(**body))


async def matrix(states, unit, statistic):
    return await call(differential.matrix, M.MatrixRequest(states=states, unit=unit, statistic=statistic))


# ── exports: (bytes, suggested file name) ──────────────────────────────────

async def export_profile_csv(path, unit):
    return await asyncio.to_thread(_download, exports.profile_csv, M.ProfileRequest(path=path, unit=unit))


async def export_run_report(path):
    return await asyncio.to_thread(_download, exports.run_report, M.RunRef(path=path))


async def export_group_table(path, keep_p, runs):
    return await asyncio.to_thread(_download, exports.camp_table_csv,
                                   M.IdentifiabilityRequest(**_ident(path, keep_p, runs)))


async def export_medoid(path, keep_p, runs):
    return await asyncio.to_thread(_download, exports.medoid_pfact,
                                   M.IdentifiabilityRequest(**_ident(path, keep_p, runs)))


def _cluster_body(path, keep_p, runs, opts, **extra):
    return _ident(path, keep_p, runs, min_cluster_size=opts.get("min_cluster_size"),
                  pca_variance=opts.get("pca_variance", 0.8), n_boot=opts.get("n_boot", 30),
                  embedding=opts.get("embedding", "pca"), **extra)


async def export_cluster_labels(path, keep_p, runs, opts):
    return await asyncio.to_thread(_download, exports.cluster_labels_csv,
                                   M.ClusterRequest(**_cluster_body(path, keep_p, runs, opts)))


async def export_cluster_table(path, keep_p, runs, opts):
    return await asyncio.to_thread(_download, exports.cluster_table_csv,
                                   M.ClusterRequest(**_cluster_body(path, keep_p, runs, opts)))


async def export_cluster_centre(path, keep_p, runs, opts, rank):
    return await asyncio.to_thread(_download, exports.cluster_centre_pfact,
                                   M.ClusterCentreRequest(**_cluster_body(path, keep_p, runs, opts, rank=rank)))


async def export_differential_uptake(body):
    return await asyncio.to_thread(_download, exports.differential_uptake_csv, M.DifferentialUptakeRequest(**body))


async def export_differential_protection(body):
    return await asyncio.to_thread(_download, exports.differential_protection_csv,
                                   M.DifferentialProtectionRequest(**body))
