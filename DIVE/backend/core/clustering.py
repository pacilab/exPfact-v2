"""
DIVE - whole-run clustering of a replicate ensemble.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    The validated method of the ExPfact 2 ensemble study
    (results/clustering/claude/scaled_then_dr.py, method 3):

        selected residues -> z-score per residue -> PCA (80 % variance) -> HDBSCAN

    with two checks that tell real clusters from artefacts: a column-shuffled
    null (no families of runs can exist there) and bootstrap stability (30
    subsamples of 80 % of the runs, the reduction and HDBSCAN refitted each
    time; mean Jaccard of each cluster's best match, >= 0.75 stable). As in
    the study, the z-scores are computed once on all basis runs and the
    bootstrap subsamples those scaled values. Each cluster's centre run is its
    medoid on raw ln P (the yardstick of the reported medoid).

    Runs are clustered in run-number order, as the study did, so its numbers
    (GR1: 3 clusters 723/38/30, Jaccard 0.95/0.89/0.76) reproduce exactly.

Inputs:  an identifiability.Analysis (basis runs, selected residues, medoid).
Outputs: a JSON-ready dict (see run_clustering).
"""
from __future__ import annotations

import os
import re
from concurrent.futures import ThreadPoolExecutor, as_completed
from typing import Any, Callable

import numpy as np
from scipy.spatial.distance import cdist

from .cache import LRUCache

PCA_VARIANCE = 0.80
MCS_FRAC, MCS_FLOOR = 0.02, 10
N_BOOT = 30
SUBSAMPLE = 0.80
STABLE, DOUBTFUL = 0.75, 0.50
DEFINING_DELTA = 1.0
SEED = 0
BOOT_SEED0 = 1000

_CACHE = LRUCache(32)     # (path, ...) -> clustering payload


def clear_cache() -> None:
    _CACHE.clear()


def min_cluster_size(n_runs: int) -> int:
    """2 % of the runs, never below 10 (20 for 1000 runs)."""
    return max(MCS_FLOOR, int(round(MCS_FRAC * n_runs)))


def zscore(F: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Scale each residue across the runs; residues that do not vary are dropped."""
    mu, sd = F.mean(0), F.std(0)
    keep = sd > 1e-9
    return (F[:, keep] - mu[keep]) / sd[keep], keep


def reduce(Z: np.ndarray, variance: float = PCA_VARIANCE) -> tuple[np.ndarray, np.ndarray]:
    """PCA keeping the components that explain *variance*; returns (scores, explained ratios)."""
    from sklearn.decomposition import PCA
    pca = PCA(n_components=variance, svd_solver="full")
    return pca.fit_transform(Z), pca.explained_variance_ratio_


def hdbscan_labels(E: np.ndarray, mcs: int) -> np.ndarray:
    from sklearn.cluster import HDBSCAN
    if len(E) <= mcs:
        return np.full(len(E), -1)
    return HDBSCAN(min_cluster_size=mcs).fit_predict(E)


def column_shuffle(F: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """Shuffle every column with its own permutation (one generator for all columns)."""
    perms = [rng.permutation(len(F)) for _ in range(F.shape[1])]
    if F.shape[1] > 1:
        assert not all(np.array_equal(perms[0], p) for p in perms[1:]), "all columns got the same permutation"
    return np.column_stack([F[p, j] for j, p in enumerate(perms)])


def _boot_one(Z: np.ndarray, b: int, mcs: int, variance: float, frac: float):
    n = len(Z)
    idx = np.sort(np.random.default_rng(BOOT_SEED0 + b).choice(n, int(frac * n), replace=False))
    return idx, hdbscan_labels(reduce(Z[idx], variance)[0], mcs)


def bootstrap(Z: np.ndarray, labels: np.ndarray, mcs: int, variance: float,
              n_boot: int = N_BOOT, frac: float = SUBSAMPLE,
              progress: Callable[[int, int], None] | None = None) -> dict[int, list[float]]:
    """Best-match Jaccard of every cluster in each of *n_boot* subsamples (all values kept).

    *progress*, if given, is called as ``progress(done, total)`` each time a repeat finishes.
    """
    clusters = {k: set(np.flatnonzero(labels == k)) for k in sorted(set(labels) - {-1})}
    if not clusters or not n_boot:
        return {k: [] for k in clusters}
    workers = 1 if n_boot <= 10 else min(8, os.cpu_count() or 1)
    boots: list = [None] * n_boot
    with ThreadPoolExecutor(workers) as pool:
        futures = {pool.submit(_boot_one, Z, b, mcs, variance, frac): b for b in range(n_boot)}
        for done, fut in enumerate(as_completed(futures), 1):
            boots[futures[fut]] = fut.result()
            if progress:
                progress(done, n_boot)
    scores: dict[int, list[float]] = {k: [] for k in clusters}
    for idx, lb in boots:
        present = set(idx.tolist())
        new = [set(idx[lb == d].tolist()) for d in set(lb) - {-1}]
        for k, C in clusters.items():
            Cb = C & present
            if not Cb:
                continue
            scores[k].append(max((len(Cb & D) / len(Cb | D) for D in new), default=0.0))
    return scores


def _run_number(stem: str) -> int | None:
    m = re.search(r"(\d+)$", stem)
    return int(m.group(1)) if m else None


def _medoid_index(M: np.ndarray) -> int:
    return int(np.argmin(cdist(M, M).sum(1)))


def _stability(mean: float | None) -> str | None:
    if mean is None:
        return None
    return "stable" if mean >= STABLE else ("doubtful" if mean >= DOUBTFUL else "dissolves")


def _embedding(kind: str, Z: np.ndarray, E: np.ndarray, ratios: np.ndarray) -> dict[str, Any]:
    if kind == "tsne" and len(Z) > 5:
        from sklearn.manifold import TSNE
        Y = TSNE(n_components=2, perplexity=min(30, len(Z) - 1), init="random", random_state=0).fit_transform(Z)
        return {"kind": "tsne", "x": Y[:, 0], "y": Y[:, 1], "x_label": "t-SNE 1 (display only)",
                "y_label": "t-SNE 2 (display only)"}
    x = E[:, 0] if E.shape[1] > 0 else np.zeros(len(E))
    y = E[:, 1] if E.shape[1] > 1 else np.zeros(len(E))
    r = list(ratios) + [0.0, 0.0]
    return {"kind": "pca", "x": x, "y": y, "x_label": f"PC1 ({100 * r[0]:.1f} %)",
            "y_label": f"PC2 ({100 * r[1]:.1f} %)"}


def run_clustering(a, *, min_cluster_size_: int | None = None, pca_variance: float = PCA_VARIANCE,
                   n_boot: int = N_BOOT, embedding: str = "pca",
                   progress: Callable[[int, int], None] | None = None) -> dict[str, Any]:
    """Cluster the basis runs of analysis *a*; cached per settings."""
    with _CACHE.key_lock(str(a.bundle.path)):
        return _run_clustering(a, min_cluster_size_=min_cluster_size_, pca_variance=pca_variance,
                               n_boot=n_boot, embedding=embedding, progress=progress)


def _run_clustering(a, *, min_cluster_size_, pca_variance, n_boot, embedding, progress) -> dict[str, Any]:
    key = (str(a.bundle.path), id(a.reps), a.runs, round(a.keep_p, 6), min_cluster_size_, pca_variance, n_boot,
           embedding)
    cached = _CACHE.get(key)   # one locked lookup: an entry can be evicted between two
    if cached is not None:
        return cached

    reps = a.reps
    stems = [reps.stems[i] for i in a.basis]
    nums = [_run_number(s) for s in stems]
    order = np.argsort([n if n is not None else 10 ** 9 for n in nums], kind="stable")
    runs_idx = np.asarray(a.basis)[order]                   # indices into reps, in run-number order
    run_ids = [nums[i] if nums[i] is not None else stems[i] for i in order]
    feat = np.where(a.features)[0]
    X = reps.lnp[runs_idx]
    Fall = X[:, feat]
    cost = reps.cost[runs_idx]
    best = float(reps.cost.min())
    cost_pct = (cost / best - 1.0) * 100.0

    mcs_auto = min_cluster_size_ is None
    mcs = min_cluster_size(len(X)) if mcs_auto else int(min_cluster_size_)

    Z, keep = zscore(Fall)
    F = Fall[:, keep]
    used = feat[keep]
    E, ratios = reduce(Z, pca_variance)
    labels_raw = hdbscan_labels(E, mcs)

    Zs, _ = zscore(column_shuffle(F, np.random.default_rng(SEED)))
    null_labels = hdbscan_labels(reduce(Zs, pca_variance)[0], mcs)
    n_null = len(set(null_labels) - {-1})

    scores = bootstrap(Z, labels_raw, mcs, pca_variance, n_boot, progress=progress)

    # rank clusters by size, biggest first
    sizes = {k: int((labels_raw == k).sum()) for k in set(labels_raw) - {-1}}
    ranked = sorted(sizes, key=lambda k: (-sizes[k], k))
    rank_of = {k: r for r, k in enumerate(ranked)}
    labels = np.array([rank_of.get(int(k), -1) for k in labels_raw])
    one_big = not ranked
    groups = [np.arange(len(X))] if one_big else [np.flatnonzero(labels == r) for r in range(len(ranked))]

    seq = a.bundle.sequence or ""
    n_res = reps.lnp.shape[1]
    big_med = np.median(F[groups[0]], axis=0)
    reported = _run_number(reps.stems[a.medoid])
    clusters = []
    for r, idx in enumerate(groups):
        c_raw = idx[_medoid_index(F[idx])]
        c_scaled = idx[_medoid_index(Z[idx])]
        prof = np.full((3, n_res), np.nan)
        q = np.percentile(X[idx], [25, 50, 75], axis=0)
        prof[:, a.free] = q[:, a.free]
        med = np.median(F[idx], axis=0)
        defining = [] if r == 0 else sorted(
            ({"residue": int(j) + 1, "aa": seq[j] if j < len(seq) else "", "big": float(b), "this": float(m)}
             for j, b, m in zip(used, big_med, med) if abs(m - b) >= DEFINING_DELTA),
            key=lambda d: -abs(d["this"] - d["big"]))
        js = [] if one_big else scores.get(ranked[r], [])
        mean = float(np.mean(js)) if js else None
        clusters.append({
            "rank": r, "runs": int(len(idx)), "share": float(len(idx) / len(X)),
            "centre_run_raw": run_ids[c_raw], "centre_run_scaled": run_ids[c_scaled],
            "centre_stem": reps.stems[runs_idx[c_raw]],
            "is_reported_medoid": bool(run_ids[c_raw] == reported),
            "centre_cost_pct": float(cost_pct[c_raw]), "median_cost_pct": float(np.median(cost_pct[idx])),
            "jaccard_values": [float(v) for v in js], "jaccard_mean": mean,
            "jaccard_min": float(min(js)) if js else None,
            "n_stable": int(sum(v >= STABLE for v in js)), "n_dissolved": int(sum(v < DOUBTFUL for v in js)),
            "stability": _stability(mean),
            "profile_q25": prof[0], "profile_median": prof[1], "profile_q75": prof[2],
            "defining": defining,
        })

    if one_big:
        verdict = "one_crowd"
    elif n_null > 0:
        verdict = "null_also_clusters"
    elif any((c["jaccard_mean"] or 0) >= STABLE for c in clusters[1:]):
        verdict = "real_local_groups"
    elif len(clusters) == 1 and (clusters[0]["jaccard_mean"] or 0) >= STABLE:
        verdict = "real_local_groups"
    else:
        verdict = "unstable"

    emb = _embedding(embedding, Z, E, ratios)
    payload = {
        "n_runs": int(reps.n_runs), "runs": a.runs, "n_basis": int(len(X)),
        "n_features": int(len(feat)), "n_features_used": int(keep.sum()),
        "features_used": (used + 1).tolist(),
        "pca_components": int(E.shape[1]), "pca_variance": float(pca_variance),
        "explained_variance": ratios.tolist(),
        "min_cluster_size": int(mcs), "min_cluster_size_auto": bool(mcs_auto),
        "n_boot": int(n_boot), "subsample": SUBSAMPLE,
        "n_clusters": int(len(ranked)), "noise_share": float(np.mean(labels < 0)),
        "null_clusters": int(n_null), "one_big_cluster": bool(one_big),
        "reported_medoid_run": reported,
        "run_ids": run_ids, "run_stems": [reps.stems[i] for i in runs_idx],
        "labels": labels.tolist(), "cost_pct": cost_pct.tolist(),
        "embedding": emb,
        "residues": list(range(1, n_res + 1)), "sequence": seq,
        "clusters": clusters, "verdict": verdict,
        "thresholds": {"stable": STABLE, "doubtful": DOUBTFUL, "defining_delta": DEFINING_DELTA},
    }
    _CACHE[key] = payload
    return payload
