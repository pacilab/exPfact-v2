"""
DIVE - what the replicate ensemble actually determines.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    ExPfact repeats every fit from many independent starts. The replicates
    agree closely on how well they fit the data and disagree, often widely,
    on the protection factors: the data constrain combinations of residues,
    not each residue alone. This module turns that ensemble into things
    that can be reported honestly.

    * Indistinguishable set. A paired peptide bootstrap keeps every run
      that beats the best run in at least 5% of peptide resamples; a fixed
      top-N% either discards runs the data do not reject or keeps ones it
      does.
    * Representative profile. The medoid of the indistinguishable set: a
      real solution that fits as well as the best run and sits in the
      middle of the ensemble. Averages and medians are scored through the
      forward model next to it, because a per-residue mean is a profile no
      run found and it typically fits worse than almost every run.
    * Per-residue camps. Each residue's runs are grouped into camps (piles
      holding >= 10% of the runs, >= 1 ln P apart); runs in smaller piles are
      "other" rather than being pushed into a distant camp. A camp's value
      is its medoid - the ln P of its most central real run. A residue is
      pinned (a camp on a bound holds > 70% of runs), determined (>= 70% of
      runs within ±1 ln P of the main camp's value), split (two or more
      camps) or broad (otherwise). Split residues are reported with every
      camp and its share - the part of the result a second campaign
      reproduces.
    * Run basis. Camps, classes, the medoid, median and mean are computed
      from the indistinguishable runs (runs="good", default) or from every
      replicate (runs="all"); the indistinguishable set itself is unchanged.
    * Coupling. Neighbouring residues compensate for one another; mode
      choices of split residues can be locked together into joint states.
    * Global structure. Whole-profile clustering is tested against a
      column-shuffled null that keeps every per-residue distribution; if it
      does no better, the "clusters" are the marginals, not families.
    * Split-half reproducibility, and comparison with an independent
      reference whose censoring floor is detected rather than assumed.

    The rules and thresholds are those of the ExPfact 2 ensemble study
    (results/clustering/claude, steps 1-3), validated on GR1, GR3 and T4.

Inputs:  A RunBundle with its replicate files.
Outputs: Plot-ready payloads.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Callable

import numpy as np
from scipy.stats import gaussian_kde, pearsonr, spearmanr

from . import recompute as rc
from .cache import LRUCache
from .loaders import RunBundle
from .replicates import (
    NativePredictor,
    ReplicateSet,
    free_residues,
    load_replicates,
    native_predictor,
)
from .units import NON_EXCHANGEABLE

# ── camps and classification rules (ExPfact 2 ensemble study) ────────────────
BOUND_TOL = 0.05        # ln P within this of a bound counts as "at the bound"
MODE_MIN_MASS = 0.10    # a pile must hold ≥ 10% of runs to be a camp (smaller -> "other")
MODE_MIN_SEP = 1.0      # piles closer than 1 ln P are one camp
WALL_FRAC = 0.70        # pinned: a camp sitting on a bound holds more than this share of runs
AGREE_FRAC = 0.70       # determined: at least this share of runs agree on one value ...
AGREE_WINDOW = 1.0      # ... i.e. lie within ±this of the main camp's value
FEATURE_WALL_FRAC = 0.20  # residues with ≥ this share of runs on a bound are left out of
                          # the medoid's distance space (a bound is a limit, not a value)
OTHER = -2              # camp label of runs in piles too small to be a camp
FLOW_MIN = 0.03         # branching profile: paths used by fewer runs are not returned
RUNS = ("good", "all")  # run basis for camps, classes, medoid, median and mean

# ── run filter and coupling (step 2) ─────────────────────────────────────────
N_BOOT = 4000
KEEP_P = 0.05
V_COUPLED = 0.3
V_LOCKED = 0.8
N_PERM = 500
P_COUPLED = 0.01

DENSITY_BINS = 60

CLASSES = ("determined", "split", "pinned", "broad", "uncovered", "non_exchangeable")


# ─────────────────────────────────────────────────────────────────────────────
# Primitives
# ─────────────────────────────────────────────────────────────────────────────

def bootstrap_counts(n_peptides: int, n_boot: int, seed: int = 0) -> np.ndarray:
    """Peptide resampling weights: [n_boot, n_peptides] multinomial counts."""
    rng = np.random.default_rng(seed)
    return rng.multinomial(n_peptides, np.full(n_peptides, 1.0 / n_peptides), size=n_boot)


def p_beats(ssr: np.ndarray, ssr_ref: np.ndarray, counts: np.ndarray) -> np.ndarray:
    """P(run fits better than the reference) over peptide resamples, per run."""
    d = np.atleast_2d(ssr) - ssr_ref
    return (counts @ d.T < 0).mean(axis=0)


def medoid_1d(v: np.ndarray) -> float:
    """The value of the run with the smallest total |distance| to the others - a real value."""
    return float(np.sort(np.asarray(v, float))[(len(v) - 1) // 2])


def modes_with_labels(v: np.ndarray) -> np.ndarray:
    """
    Camps of one residue and the camp label of every run (0 = lowest ln P).

    The runs' values are smoothed into a density; every hilltop is a pile
    and every run joins the pile its value falls in. Piles closer than
    MODE_MIN_SEP are one camp (the smaller is merged into its neighbour).
    Piles holding fewer than MODE_MIN_MASS of the runs are not camps: their
    runs are labelled OTHER rather than pushed into a distant camp. If no
    pile reaches MODE_MIN_MASS, the biggest is kept as the only camp.
    """
    v = np.asarray(v, float)
    if v.size < 5 or np.ptp(v) < 1e-3:
        return np.zeros(len(v), int)
    grid = np.linspace(v.min() - 0.5, v.max() + 0.5, 600)
    try:
        dens = gaussian_kde(v, bw_method=0.15)(grid)
    except np.linalg.LinAlgError:
        return np.zeros(len(v), int)
    peaks = [i for i in range(1, len(grid) - 1) if dens[i] >= dens[i - 1] and dens[i] > dens[i + 1]]
    if len(peaks) < 2:
        return np.zeros(len(v), int)
    cuts = np.array([grid[p0 + np.argmin(dens[p0:p1])] for p0, p1 in zip(peaks[:-1], peaks[1:])])
    lab = np.searchsorted(cuts, v)
    while True:                                    # merge piles closer than MODE_MIN_SEP
        ks = np.unique(lab)
        if len(ks) == 1:
            break
        centre = np.array([medoid_1d(v[lab == k]) for k in ks])
        gaps = np.diff(centre)
        g = int(np.argmin(gaps))
        if gaps[g] >= MODE_MIN_SEP:
            break
        a, b = ks[g], ks[g + 1]
        small, big = (a, b) if np.sum(lab == a) < np.sum(lab == b) else (b, a)
        lab[lab == small] = big
    ks = np.unique(lab)                            # small piles -> OTHER
    share = np.array([np.mean(lab == k) for k in ks])
    keep = [k for k, s in zip(ks, share) if s >= MODE_MIN_MASS] or [ks[int(np.argmax(share))]]
    keep.sort(key=lambda k: medoid_1d(v[lab == k]))
    out = np.full(len(v), OTHER, int)
    for i, k in enumerate(keep):
        out[lab == k] = i
    return out


def camp_summaries(v: np.ndarray, lab: np.ndarray, lb: float, ub: float) -> list[dict[str, float]]:
    """Value (medoid), quartiles, share and bound occupancy of every camp of one residue."""
    out = []
    for m in range(int(lab.max()) + 1):
        vm = v[lab == m]
        out.append({
            "mode": m, "centre": medoid_1d(vm),
            "q25": float(np.quantile(vm, 0.25)), "q75": float(np.quantile(vm, 0.75)),
            "share": float(vm.size / len(v)), "n_runs": int(vm.size),
            "at_lower": float(np.mean(vm <= lb + BOUND_TOL)),
            "at_upper": float(np.mean(vm >= ub - BOUND_TOL)),
        })
    return out


def wall_side(camp: dict[str, float]) -> str | None:
    """'lower' / 'upper' if at least half the camp's runs sit on that bound."""
    if camp["at_lower"] >= 0.5:
        return "lower"
    if camp["at_upper"] >= 0.5:
        return "upper"
    return None


def classify_residue(v: np.ndarray, camps: list[dict[str, float]]) -> str:
    """pinned > determined > split > broad, by the rules at the top of this module."""
    if any(wall_side(c) and c["share"] > WALL_FRAC for c in camps):
        return "pinned"
    main = max(camps, key=lambda c: c["share"])
    if np.mean(np.abs(v - main["centre"]) <= AGREE_WINDOW) >= AGREE_FRAC:
        return "determined"
    return "split" if len(camps) >= 2 else "broad"


def pairwise_distances(x: np.ndarray) -> np.ndarray:
    """Euclidean distance matrix via the Gram trick (memory-light for ~10³ runs)."""
    sq = np.einsum("ij,ij->i", x, x)
    d2 = sq[:, None] + sq[None, :] - 2.0 * (x @ x.T)
    return np.sqrt(np.maximum(d2, 0.0))


def medoid_of(dist: np.ndarray, members: np.ndarray | None = None) -> int:
    """Index (into *members*, or into dist) of the medoid."""
    sub = dist if members is None else dist[np.ix_(members, members)]
    return int(np.argmin(sub.sum(axis=1)))


def cramers_v(a: np.ndarray, b: np.ndarray) -> float:
    """Cramér's V of two integer label vectors."""
    ka, kb = int(a.max()) + 1, int(b.max()) + 1
    tab = np.bincount(a * kb + b, minlength=ka * kb).reshape(ka, kb).astype(float)
    tab = tab[tab.sum(1) > 0][:, tab.sum(0) > 0]
    if min(tab.shape) < 2:
        return 0.0
    exp = tab.sum(1, keepdims=True) * tab.sum(0, keepdims=True) / tab.sum()
    chi2 = ((tab - exp) ** 2 / exp).sum()
    return float(np.sqrt(chi2 / (tab.sum() * (min(tab.shape) - 1))))


def resolution_blocks(bundle: RunBundle, free: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """
    Group consecutive free residues observed by exactly the same peptides.

    Inside a block only the combination of exchange rates is constrained,
    so values can trade between residues without changing the fit.
    Returns (block id per residue, -1 outside blocks; covering-peptide count).
    """
    n = free.size
    ass = bundle.assignments
    nte = int(bundle.settings.get("n_term_exclude", 1) or 0)
    sigs: list[frozenset] = []
    for r in range(1, n + 1):
        sigs.append(frozenset(
            i for i, (_, s, e) in enumerate(ass) if int(s) + nte <= r <= int(e)
        ) if ass is not None else frozenset())
    block = np.full(n, -1)
    b, prev = -1, None
    for i, (sig, ok) in enumerate(zip(sigs, free)):
        if not ok or not sig:
            prev = None
            continue
        if sig != prev:
            b += 1
            prev = sig
        block[i] = b
    return block, np.array([len(s) for s in sigs])


def _kde_peaks(values: np.ndarray, min_mass: float) -> list[dict[str, float]]:
    """Peaks of a 1-D density holding at least *min_mass* of the sample."""
    v = np.asarray(values, float)
    if v.size < 10 or np.ptp(v) <= 0:
        return [{"centre": float(np.median(v)), "share": 1.0}]
    grid = np.linspace(v.min(), v.max(), 512)
    dens = gaussian_kde(v)(grid)
    peaks = [i for i in range(1, len(grid) - 1) if dens[i] >= dens[i - 1] and dens[i] > dens[i + 1]]
    if not peaks:
        return [{"centre": float(np.median(v)), "share": 1.0}]
    cuts = [grid[p0 + np.argmin(dens[p0:p1])] for p0, p1 in zip(peaks[:-1], peaks[1:])]
    edges = [-np.inf, *cuts, np.inf]
    out = [{"centre": float(grid[p]), "share": float(np.mean((v > lo) & (v <= hi)))}
           for p, lo, hi in zip(peaks, edges[:-1], edges[1:])]
    return [o for o in out if o["share"] >= min_mass] or [{"centre": float(np.median(v)), "share": 1.0}]


# ─────────────────────────────────────────────────────────────────────────────
# The core analysis (cached)
# ─────────────────────────────────────────────────────────────────────────────

@dataclass
class Analysis:
    bundle: RunBundle
    reps: ReplicateSet
    keep_p: float
    counts: np.ndarray
    p_beat: np.ndarray            # [n_runs]
    kept: np.ndarray              # indices of the indistinguishable runs
    runs: str                     # "good" (basis = kept) or "all" (basis = every run)
    basis: np.ndarray             # indices of the runs camps / medoid / median / mean use
    free: np.ndarray              # [n_res] bool
    wall_heavy: np.ndarray        # [n_res] bool: ≥ FEATURE_WALL_FRAC of all runs on a bound
    features: np.ndarray          # free & ~wall_heavy, the medoid's distance space
    dist_basis: np.ndarray        # [n_basis, n_basis]
    medoid: int                   # index into runs
    labels: dict[int, np.ndarray] # residue index -> camp label per basis run (OTHER = no camp)
    camps: dict[int, list]        # residue index -> camp summaries (camp_summaries)
    classes: list[str]
    block: np.ndarray
    n_cover: np.ndarray
    predictor: NativePredictor | None
    predictor_error: str | None


_CACHE = LRUCache(32)     # (path, ...) -> Analysis


def analyse(bundle: RunBundle, keep_p: float = KEEP_P, n_boot: int = N_BOOT,
            runs: str = "good") -> Analysis:
    """Run (or fetch) the core ensemble analysis for *bundle*.

    *runs* picks the basis for camps, classes, the medoid, median and mean:
    "good" = the indistinguishable runs, "all" = every replicate.
    """
    if runs not in RUNS:
        raise ValueError(f"runs must be one of {RUNS}, not {runs!r}")
    with _CACHE.key_lock(str(bundle.path)):
        return _analyse(bundle, keep_p, n_boot, runs)


def _analyse(bundle: RunBundle, keep_p: float, n_boot: int, runs: str) -> Analysis:
    reps = load_replicates(bundle)
    key = (str(bundle.path), id(reps), round(keep_p, 6), n_boot, runs)
    cached = _CACHE.get(key)   # one locked lookup: an entry can be evicted between two
    if cached is not None:
        return cached

    x = reps.lnp
    lb, ub = reps.lower_bound, reps.upper_bound
    counts = bootstrap_counts(reps.n_peptides, n_boot)
    best = reps.best
    p = p_beats(reps.ssr, reps.ssr[best], counts)
    p[best] = 1.0
    kept = np.where(p >= keep_p)[0]
    basis = kept if runs == "good" else np.arange(reps.n_runs)

    free = free_residues(bundle, x)
    frac_low_all = np.mean(x <= lb + BOUND_TOL, axis=0)
    frac_up_all = np.mean(x >= ub - BOUND_TOL, axis=0)
    wall_heavy = free & ((frac_low_all >= FEATURE_WALL_FRAC) | (frac_up_all >= FEATURE_WALL_FRAC))
    features = free & ~wall_heavy
    if features.sum() < 2:
        features = free.copy()

    xb = x[basis]
    dist = pairwise_distances(xb[:, features])
    med = int(basis[medoid_of(dist)])

    seq = bundle.sequence or ""
    labels: dict[int, np.ndarray] = {}
    camps: dict[int, list] = {}
    classes: list[str] = []
    for j in range(x.shape[1]):
        cannot_exchange = j == 0 or (j < len(seq) and seq[j] == "P")
        if not free[j] and (cannot_exchange or not seq):
            classes.append("non_exchangeable" if cannot_exchange or x[0, j] == NON_EXCHANGEABLE
                           else "uncovered")
            continue
        if not free[j]:
            classes.append("uncovered")
            continue
        v = xb[:, j]
        lab = modes_with_labels(v)
        labels[j] = lab
        camps[j] = camp_summaries(v, lab, lb, ub)
        classes.append(classify_residue(v, camps[j]))

    block, n_cover = resolution_blocks(bundle, free)

    predictor = error = None
    try:
        predictor = native_predictor(bundle)
    except (rc.RecomputeError, ValueError) as exc:
        error = str(exc)

    result = Analysis(
        bundle=bundle, reps=reps, keep_p=keep_p, counts=counts, p_beat=p, kept=kept,
        runs=runs, basis=basis, free=free, wall_heavy=wall_heavy, features=features,
        dist_basis=dist, medoid=med, labels=labels, camps=camps, classes=classes,
        block=block, n_cover=n_cover, predictor=predictor, predictor_error=error,
    )
    _CACHE[key] = result
    return result


def clear_cache() -> None:
    _CACHE.clear()
    from core import clustering
    clustering.clear_cache()


def _score(a: Analysis, lnp: np.ndarray) -> np.ndarray | None:
    """Per-peptide SSR of an arbitrary profile through the gated forward model."""
    if a.predictor is None:
        return None
    exp = a.bundle.experimental
    pred = a.predictor.predict(lnp, exp.times_hr)
    return exp.sq_residuals(pred).sum(axis=1)


def _profile_from(a: Analysis, values: np.ndarray) -> np.ndarray:
    """A free-residue summary made into a full profile (non-free keep the run convention)."""
    out = a.reps.lnp[a.reps.best].copy()
    out[a.free] = values[a.free]
    return out


# ─────────────────────────────────────────────────────────────────────────────
# Payload builders
# ─────────────────────────────────────────────────────────────────────────────

def estimators(a: Analysis) -> list[dict[str, Any]]:
    """Every candidate for "the" profile, scored the same way."""
    reps = a.reps
    x, cost = reps.lnp, reps.cost
    best_cost = float(cost[reps.best])
    xk = x[a.kept]
    medoid_profile = x[a.medoid]
    feat = a.features

    medoid_label = ("Medoid of indistinguishable runs" if a.runs == "good" else "Medoid of all runs")
    rows: list[tuple[str, str, np.ndarray, int | None, str]] = [
        ("medoid", medoid_label, medoid_profile, a.medoid,
         "A real run: the one closest overall to all the others it is chosen from."),
        ("best", "Best single run", x[reps.best], reps.best,
         "Lowest cost, but one arbitrary pick among runs the data cannot tell apart."),
        ("mean_kept", "Mean of indistinguishable runs", _profile_from(a, xk.mean(0)), None,
         "A per-residue average: no run found this profile."),
        ("median_kept", "Median of indistinguishable runs", _profile_from(a, np.median(xk, 0)), None,
         "A per-residue median: no run found this profile."),
        ("mean_all", "Mean of all runs", _profile_from(a, x.mean(0)), None,
         "A per-residue average over every replicate."),
        ("median_all", "Median of all runs", _profile_from(a, np.median(x, 0)), None,
         "A per-residue median over every replicate."),
    ]
    if a.bundle.mean_lnp is not None and a.bundle.mean_lnp.size == x.shape[1]:
        rows.append(("average_pfact", "average.pfact (ExPfact top 25%)", a.bundle.mean_lnp, None,
                     "What ExPfact writes by default: the mean of the best quarter."))
    if a.bundle.median_lnp is not None and a.bundle.median_lnp.size == x.shape[1]:
        rows.append(("median_pfact", "median.pfact (ExPfact top 25%)", a.bundle.median_lnp, None,
                     "The median of the best quarter."))

    out = []
    for key, label, prof, run, note in rows:
        if run is not None:
            c = float(cost[run])
        else:
            ssr = _score(a, prof)
            c = None if ssr is None else float(ssr.sum() / reps.n_peptides)
        entry = {
            "key": key, "label": label, "note": note, "is_run": run is not None,
            "run": reps.stems[run] if run is not None else None,
            "cost": c,
            "excess_pct": None if c is None else 100.0 * (c / best_cost - 1.0),
            "runs_fitting_better": None if c is None else float(np.mean(cost < c - 1e-12)),
            "rms_to_medoid": float(np.sqrt(np.mean((prof[feat] - medoid_profile[feat]) ** 2))),
            "profile": prof,
        }
        if run is not None:
            entry["p_beat_best"] = float(a.p_beat[run])
        out.append(entry)
    return out


def residue_table(a: Analysis) -> list[dict[str, Any]]:
    """One reportable line per residue: class, camps with shares, 'other', bounds."""
    reps = a.reps
    x, xb = reps.lnp, reps.lnp[a.basis]
    costb = reps.cost[a.basis]
    lb, ub = reps.lower_bound, reps.upper_bound
    seq = a.bundle.sequence or ""
    medoid_pos = int(np.searchsorted(a.basis, a.medoid))
    rows = []
    for j in range(x.shape[1]):
        row: dict[str, Any] = {
            "residue": j + 1,
            "aa": seq[j] if j < len(seq) else "",
            "class": a.classes[j],
            "block": int(a.block[j]) if a.block[j] >= 0 else None,
            "n_peptides": int(a.n_cover[j]),
            "medoid": float(x[a.medoid, j]) if a.free[j] else None,
            "modes": [],
        }
        if a.free[j]:
            v = xb[:, j]
            lab = a.labels[j]
            camps = a.camps[j]
            q25, med, q75 = np.quantile(v, [0.25, 0.5, 0.75])
            main = max(camps, key=lambda c: c["share"])
            row.update({
                "median": float(med), "q25": float(q25), "q75": float(q75),
                "iqr": float(q75 - q25), "sd": float(v.std()),
                "at_lower": float(np.mean(v <= lb + BOUND_TOL)),
                "at_upper": float(np.mean(v >= ub - BOUND_TOL)),
                "agreement": float(np.mean(np.abs(v - main["centre"]) <= AGREE_WINDOW)),
                "other": float(np.mean(lab == OTHER)),
            })
            medoid_label = int(lab[medoid_pos])
            for c in camps:
                m = c["mode"]
                sel = np.where(lab == m)[0]
                local = sel[medoid_of(a.dist_basis, sel)] if sel.size > 1 else sel[0]
                row["modes"].append({
                    **c,
                    "wall": wall_side(c),
                    "best_cost": float(costb[sel].min()),
                    "best_run": reps.stems[int(a.basis[sel[np.argmin(costb[sel])]])],
                    "medoid_run": reps.stems[int(a.basis[local])],
                    "holds_medoid": m == medoid_label,
                })
            if a.classes[j] == "pinned":
                wall = max((c for c in camps if wall_side(c)), key=lambda c: c["share"])
                side = wall_side(wall)
                edge = lb + BOUND_TOL if side == "lower" else ub - BOUND_TOL
                row["bound_statement"] = (
                    f"ln P {'≤' if side == 'lower' else '≥'} {edge:.2f} "
                    f"(group on the {side} bound) in {wall['share']:.0%} of runs"
                )
        rows.append(row)
    return rows


def density_map(a: Analysis) -> dict[str, Any]:
    """Per-residue histogram of ln P across the basis runs (rows normalised)."""
    reps = a.reps
    lb, ub = reps.lower_bound, reps.upper_bound
    edges = np.linspace(min(lb, 0.0), ub, DENSITY_BINS + 1)
    xk = reps.lnp[a.basis]
    z = np.full((DENSITY_BINS, xk.shape[1]), np.nan)
    for j in np.where(a.free)[0]:
        h, _ = np.histogram(np.clip(xk[:, j], edges[0], edges[-1]), bins=edges)
        z[:, j] = h / max(h.max(), 1)
    return {"edges": edges, "centres": 0.5 * (edges[1:] + edges[:-1]), "z": z}


def cost_landscape(a: Analysis) -> dict[str, Any]:
    """Distribution of the final cost across all replicates."""
    reps = a.reps
    cost = reps.cost
    best = float(cost[reps.best])
    excess = 100.0 * (cost / best - 1.0)
    n = reps.n_runs
    quarter = max(1, n // 4)
    per_point = cost * reps.n_peptides / max(reps.n_points, 1)
    return {
        "cost": cost,
        "excess_pct": excess,
        "kept_mask": np.isin(np.arange(n), a.kept),
        "p_beat_best": a.p_beat,
        "stems": reps.stems,
        "recorded_cost": reps.recorded_cost,
        "cost_check": reps.cost_check,
        "best_cost": best,
        "median_cost": float(np.median(cost)),
        "n_runs": n,
        "n_kept": int(a.kept.size),
        "kept_max_excess_pct": float(excess[a.kept].max()),
        "top_quarter_rank": quarter,
        "top_quarter_excess_pct": float(np.sort(excess)[quarter - 1]),
        "within_1pct": int(np.sum(excess <= 1.0)),
        "within_5pct": int(np.sum(excess <= 5.0)),
        "typical_residual_best": float(np.sqrt(per_point[reps.best])),
        "typical_residual_median": float(np.sqrt(np.median(per_point))),
        "residual_unit": a.bundle.uptake_scale,
        "peaks": _kde_peaks(cost, min_mass=0.02),
        "keep_p": a.keep_p,
        "n_boot": int(a.counts.shape[0]),
        "skipped": reps.skipped,
    }


def spread_contrast(a: Analysis) -> dict[str, Any]:
    """Loose parameters, tight predictions: the identifiability signature."""
    reps = a.reps
    xk = reps.lnp[a.kept]
    pk = reps.predictions[a.kept]
    exp = a.bundle.experimental
    valid = ~np.isnan(exp.dexp)
    lnp_sd = xk[:, a.free].std(axis=0)
    pred_sd = pk.std(axis=0)                       # [n_pep, n_t]
    per_peptide = np.array([
        float(np.median(pred_sd[i][valid[i]])) if valid[i].any() else np.nan
        for i in range(pred_sd.shape[0])
    ])
    span = reps.upper_bound - reps.lower_bound
    return {
        "median_lnp_sd": float(np.median(lnp_sd)),
        "median_lnp_iqr": float(np.median(np.subtract(*np.quantile(xk[:, a.free], [0.75, 0.25], axis=0)))),
        "lnp_span": float(span),
        "median_prediction_sd": float(np.median(pred_sd[valid])),
        "prediction_unit": a.bundle.uptake_scale,
        "per_peptide_prediction_sd": per_peptide,
        "residue_lnp_sd": np.where(a.free, reps.lnp[a.kept].std(axis=0), np.nan),
    }


def coupling(a: Analysis, max_pairs: int = 60) -> dict[str, Any]:
    """Residue correlations, compensating pairs, and locked camp choices (basis runs).

    Runs labelled OTHER at a residue belong to no camp and are left out of the
    camp-coupling statistics of the pairs that involve that residue.
    """
    reps = a.reps
    xk = reps.lnp[a.basis]
    costk = reps.cost[a.basis]
    idx = np.where(a.free)[0]
    sub = xk[:, idx]
    sd = sub.std(axis=0)
    varying = sd > 1e-9
    corr = np.full((idx.size, idx.size), np.nan)
    if varying.sum() >= 2:
        c = np.corrcoef(sub[:, varying].T)
        corr[np.ix_(varying, varying)] = c
    np.fill_diagonal(corr, 1.0)

    # compensating pairs: strong anticorrelation; the pair sum is better determined
    pairs = []
    for ii in range(idx.size):
        for jj in range(ii + 1, idx.size):
            r = corr[ii, jj]
            if np.isfinite(r) and r <= -0.5:
                a_, b_ = sub[:, ii], sub[:, jj]
                ratio = float(np.std(a_ + b_) / np.sqrt(np.var(a_) + np.var(b_)))
                ra, rb = int(idx[ii]) + 1, int(idx[jj]) + 1
                pairs.append({
                    "res_a": ra, "res_b": rb, "gap": rb - ra, "r": float(r),
                    "sum_spread_ratio": ratio,
                    "same_block": bool(a.block[ra - 1] >= 0 and a.block[ra - 1] == a.block[rb - 1]),
                })
    pairs.sort(key=lambda p: p["r"])

    # mode coupling among split residues
    rng = np.random.default_rng(1)
    # every residue with two or more camps, including pinned ones whose runs split
    split = [j for j in idx if a.labels[j].max() > 0]
    coupled = []
    for ii, ja in enumerate(split):
        for jb in split[ii + 1:]:
            both = (a.labels[ja] >= 0) & (a.labels[jb] >= 0)
            if both.sum() < 10:
                continue
            la, lb_ = a.labels[ja][both], a.labels[jb][both]
            if la.max() == 0 or lb_.max() == 0:
                continue
            v = cramers_v(la, lb_)
            if v < V_COUPLED:
                continue
            null = np.array([cramers_v(rng.permutation(la), lb_) for _ in range(N_PERM)])
            p = float((1 + np.sum(null >= v)) / (N_PERM + 1))
            if p < P_COUPLED:
                coupled.append({"res_a": ja + 1, "res_b": jb + 1, "gap": jb - ja,
                                "cramers_v": v, "p_perm": p, "locked": v >= V_LOCKED})
    coupled.sort(key=lambda c: -c["cramers_v"])

    # locked groups -> joint states
    locked_adj: dict[int, set[int]] = {}
    for c in coupled:
        if c["locked"]:
            locked_adj.setdefault(c["res_a"], set()).add(c["res_b"])
            locked_adj.setdefault(c["res_b"], set()).add(c["res_a"])
    groups, seen = [], set()
    for r0 in sorted(locked_adj):
        if r0 in seen:
            continue
        stack, comp = [r0], set()
        while stack:
            r = stack.pop()
            if r not in comp:
                comp.add(r)
                stack.extend(locked_adj.get(r, ()))
        seen |= comp
        groups.append(sorted(comp))
    joint = []
    for g in groups:
        cols = [r - 1 for r in g]
        in_camps = np.all([a.labels[c] >= 0 for c in cols], axis=0)
        combo = np.array(["-".join(str(int(a.labels[c][k])) for c in cols) for k in range(len(xk))])
        states = []
        for state in np.unique(combo[in_camps]):
            sel = in_camps & (combo == state)
            share = float(sel.mean())                 # share of all basis runs
            if share < 0.05:
                continue
            states.append({"state": state, "share": share,
                           "values": [medoid_1d(xk[sel, c]) for c in cols],
                           "best_cost": float(costk[sel].min())})
        states.sort(key=lambda s: -s["share"])
        joint.append({"residues": g, "states": states,
                      "n_possible": int(np.prod([a.labels[c].max() + 1 for c in cols]))})

    seq = a.bundle.sequence or ""
    order_cluster = list(range(idx.size))
    if idx.size >= 3:
        from scipy.cluster.hierarchy import leaves_list, linkage
        from scipy.spatial.distance import squareform
        d = 1.0 - np.abs(np.nan_to_num(corr, nan=0.0))
        np.fill_diagonal(d, 0.0)
        d = np.clip((d + d.T) / 2, 0.0, None)
        order_cluster = leaves_list(linkage(squareform(d, checks=False), method="average")).tolist()

    return {
        "residues": (idx + 1).tolist(),
        "aa": [seq[j] if j < len(seq) else "" for j in idx],
        "blocks": [int(a.block[j]) for j in idx],
        "classes": [a.classes[j] for j in idx],
        "order_cluster": order_cluster,
        "correlation": np.round(corr, 3),
        "compensating_pairs": pairs[:max_pairs],
        "n_compensating_pairs": len(pairs),
        "coupled_modes": coupled[:max_pairs],
        "n_coupled": len(coupled),
        "n_split": len(split),
        "locked_groups": joint,
        "adjacent_median_r": float(np.nanmedian([corr[i, i + 1] for i in range(idx.size - 1)
                                                 if idx[i + 1] == idx[i] + 1] or [np.nan])),
    }


def _check_residue(a: Analysis, res: int) -> int:
    n = a.reps.lnp.shape[1]
    if not 1 <= res <= n:
        raise ValueError(f"residue {res} is outside 1-{n}")
    return res - 1


def _cost_pct(a: Analysis) -> np.ndarray:
    cost = a.reps.cost[a.basis]
    return (cost / a.reps.cost.min() - 1.0) * 100.0


def pair_detail(a: Analysis, res_a: int, res_b: int) -> dict[str, Any]:
    """Per-run values of two residues over the basis runs, their groups and coupling."""
    ja, jb = _check_residue(a, res_a), _check_residue(a, res_b)
    xk = a.reps.lnp[a.basis]
    va, vb = xk[:, ja], xk[:, jb]
    seq = a.bundle.sequence or ""
    r = ratio = None
    if va.std() > 1e-9 and vb.std() > 1e-9:
        r = float(np.corrcoef(va, vb)[0, 1])
        ratio = float(np.std(va + vb) / np.sqrt(np.var(va) + np.var(vb)))
    la, lb_ = a.labels.get(ja), a.labels.get(jb)
    v = p = None
    if la is not None and lb_ is not None and la.max() > 0 and lb_.max() > 0:
        both = (la >= 0) & (lb_ >= 0)
        if both.sum() >= 10:
            v = cramers_v(la[both], lb_[both])
            rng = np.random.default_rng(1)
            null = np.array([cramers_v(rng.permutation(la[both]), lb_[both]) for _ in range(N_PERM)])
            p = float((1 + np.sum(null >= v)) / (N_PERM + 1))
    return {
        "res_a": res_a, "res_b": res_b,
        "aa_a": seq[ja] if ja < len(seq) else "", "aa_b": seq[jb] if jb < len(seq) else "",
        "class_a": a.classes[ja], "class_b": a.classes[jb],
        "r": r, "sum_spread_ratio": ratio, "gap": abs(res_b - res_a),
        "same_block": bool(a.block[ja] >= 0 and a.block[ja] == a.block[jb]),
        "values_a": va, "values_b": vb, "cost_pct": _cost_pct(a),
        "run_stems": [a.reps.stems[i] for i in a.basis],
        "group_a": None if la is None else la.tolist(), "group_b": None if lb_ is None else lb_.tolist(),
        "cramers_v": v, "p_perm": p,
    }


def residue_detail(a: Analysis, res: int, top: int = 12) -> dict[str, Any]:
    """Everything the ensemble says about one residue: values per run, groups, partners, peptides."""
    j = _check_residue(a, res)
    xk = a.reps.lnp[a.basis]
    v = xk[:, j]
    seq = a.bundle.sequence or ""
    idx = np.where(a.free)[0]
    corr_row = np.full(idx.size, np.nan)
    if a.free[j] and v.std() > 1e-9:
        for k, jj in enumerate(idx):
            w = xk[:, jj]
            if w.std() > 1e-9:
                corr_row[k] = np.corrcoef(v, w)[0, 1]
    partners = []
    for k, jj in enumerate(idx):
        if jj == j or not np.isfinite(corr_row[k]):
            continue
        w = xk[:, jj]
        partners.append({"residue": int(jj) + 1, "aa": seq[jj] if jj < len(seq) else "", "r": float(corr_row[k]),
                         "sum_spread_ratio": float(np.std(v + w) / np.sqrt(np.var(v) + np.var(w))),
                         "same_block": bool(a.block[j] >= 0 and a.block[j] == a.block[jj]),
                         "gap": abs(int(jj) - j)})
    partners.sort(key=lambda q: -abs(q["r"]))
    peptides = []
    ass = a.bundle.assignments
    if ass is not None:
        for row, (pid, start, end) in enumerate(np.asarray(ass, dtype=int)):
            if start <= res <= end:
                peptides.append({"row": row, "index": int(pid), "start": int(start), "end": int(end),
                                 "sequence": seq[start - 1:end] if seq else ""})
    table = {t["residue"]: t for t in residue_table(a)}
    mates = [int(i) + 1 for i in np.where(a.block == a.block[j])[0]] if a.block[j] >= 0 else []
    lab = a.labels.get(j)
    return {
        "residue": res, "aa": seq[j] if j < len(seq) else "", "class": a.classes[j],
        "row": table.get(res), "bounds": [float(a.reps.lower_bound), float(a.reps.upper_bound)],
        "values": v, "cost_pct": _cost_pct(a), "run_stems": [a.reps.stems[i] for i in a.basis],
        "medoid_value": float(a.reps.lnp[a.medoid, j]),
        "groups": None if lab is None else lab.tolist(),
        "correlation_residues": (idx + 1).tolist(), "correlation_row": corr_row,
        "partners": partners[:top], "n_strong_partners": int(sum(abs(q["r"]) >= 0.5 for q in partners)),
        "block_mates": mates, "peptides": peptides, "runs": a.runs, "n_basis": int(len(a.basis)),
    }


def global_structure(a: Analysis, ks: range = range(2, 7), n_null: int = 3) -> dict[str, Any]:
    """Ward silhouette of whole profiles against a column-shuffled null."""
    from scipy.cluster.hierarchy import fcluster, linkage
    from sklearn.metrics import silhouette_score

    x = a.reps.lnp[:, a.features]
    rng = np.random.default_rng(0)
    real_tree = linkage(x, "ward")
    null_trees = []
    nulls_x = []
    for _ in range(n_null):
        xs = np.column_stack([rng.permutation(c) for c in x.T])
        nulls_x.append(xs)
        null_trees.append(linkage(xs, "ward"))
    rows = []
    for k in ks:
        lab = fcluster(real_tree, k, "maxclust")
        obs = float(silhouette_score(x, lab)) if len(set(lab)) > 1 else np.nan
        null = []
        for xs, tree in zip(nulls_x, null_trees):
            ln = fcluster(tree, k, "maxclust")
            if len(set(ln)) > 1:
                null.append(float(silhouette_score(xs, ln)))
        sizes = np.bincount(lab)[1:]
        rows.append({"k": k, "observed": obs, "null_mean": float(np.mean(null)) if null else None,
                     "null_max": float(np.max(null)) if null else None,
                     "largest_cluster_share": float(sizes.max() / sizes.sum())})
    best_margin = max((r["observed"] - (r["null_max"] or 0)) for r in rows)
    cov = np.cov(x.T)
    ev = np.sort(np.linalg.eigvalsh(cov))[::-1]
    ev = ev[ev > 0]
    cum = np.cumsum(ev) / ev.sum()
    return {
        "rows": rows,
        "n_runs": int(x.shape[0]),
        "n_features": int(x.shape[1]),
        "max_observed": float(np.nanmax([r["observed"] for r in rows])),
        "structure_beyond_marginals": bool(best_margin > 0.05),
        "components_for_80pct": int(np.searchsorted(cum, 0.8) + 1),
    }


def split_half(a: Analysis, n_splits: int = 20, n_boot: int = 1000,
               progress: Callable[[int, int], None] | None = None) -> dict[str, Any]:
    """Two disjoint halves of the runs as two independent campaigns."""
    reps = a.reps
    x, ssr = reps.lnp, reps.ssr
    feat = a.features
    rng = np.random.default_rng(2)
    counts = bootstrap_counts(reps.n_peptides, n_boot, seed=3)
    split_res = [j for j in np.where(a.free)[0] if a.labels[j].max() > 0]
    centres = [np.array([c["centre"] for c in a.camps[j]]) for j in split_res]

    def campaign(idx: np.ndarray) -> dict[str, Any]:
        s = ssr[idx]
        ib = int(np.argmin(s.sum(1)))
        p = p_beats(s, s[ib], counts)
        p[ib] = 1.0
        k = idx[p >= a.keep_p] if a.runs == "good" else idx
        xk = x[k]
        m = medoid_of(pairwise_distances(xk[:, feat]))
        shares = []
        for j, c in zip(split_res, centres):
            lab = np.argmin(np.abs(xk[:, j][:, None] - c[None, :]), axis=1)
            shares.append(np.bincount(lab, minlength=len(c)) / len(lab))
        return {"best": x[idx[ib]], "medoid": xk[m], "mean": xk.mean(0), "shares": shares, "n_kept": k.size}

    def camps(profile: np.ndarray) -> np.ndarray:
        return np.array([int(np.argmin(np.abs(c - profile[j]))) for j, c in zip(split_res, centres)])

    def rms(p, q) -> float:
        return float(np.sqrt(np.mean((p[feat] - q[feat]) ** 2)))

    rows = {r: [] for r in ("best", "medoid", "mean")}
    same_camp = {r: [] for r in ("best", "medoid")}
    tv_mean, tv_max, main_same, n_kept = [], [], [], []
    n = reps.n_runs
    for done in range(1, n_splits + 1):
        perm = rng.permutation(n)
        ha, hb = campaign(perm[: n // 2]), campaign(perm[n // 2:])
        n_kept.append((ha["n_kept"], hb["n_kept"]))
        for r in rows:
            rows[r].append(rms(ha[r], hb[r]))
        for r in same_camp:
            if split_res:
                same_camp[r].append(float(np.mean(camps(ha[r]) == camps(hb[r]))))
        if split_res:
            tv = [0.5 * np.abs(sa - sb).sum() for sa, sb in zip(ha["shares"], hb["shares"])]
            tv_mean.append(float(np.mean(tv)))
            tv_max.append(float(np.max(tv)))
            main_same.append(float(np.mean([np.argmax(sa) == np.argmax(sb)
                                            for sa, sb in zip(ha["shares"], hb["shares"])])))
        if progress:
            progress(done, n_splits)

    kx = x[a.basis]
    pa = rng.integers(0, len(kx), 400)
    pb = rng.integers(0, len(kx), 400)
    scale = float(np.median([rms(kx[i], kx[j]) for i, j in zip(pa, pb) if i != j]))

    def summary(values):
        return {"mean": float(np.mean(values)), "sd": float(np.std(values)), "values": values} if values else None

    return {
        "n_splits": n_splits,
        "half_size": n // 2,
        "scale_two_random_runs": scale,
        "profile_rms": {r: summary(v) for r, v in rows.items()},
        "same_camp": {r: summary(v) for r, v in same_camp.items()},
        "camp_share_change_mean": summary(tv_mean),
        "camp_share_change_max": summary(tv_max),
        "main_camp_same": summary(main_same),
        "n_split_residues": len(split_res),
        "mean_kept_per_half": float(np.mean(n_kept)),
    }


def branch_flows(a: Analysis, min_flow: float = FLOW_MIN) -> dict[str, Any]:
    """
    The branching profile: every camp as a node, and between neighbouring
    residues the share of basis runs that are in camp a at residue i AND in
    camp b at residue i+1. Where runs agree there is one path; where they
    split it branches - only along paths the runs take. Runs labelled OTHER
    take no path; paths used by fewer than *min_flow* of the runs are dropped.
    """
    seq = a.bundle.sequence or ""
    nodes, flows = [], []
    for j, camps in a.camps.items():
        for c in camps:
            side = wall_side(c)
            nodes.append({
                "residue": j + 1, "aa": seq[j] if j < len(seq) else "", "mode": c["mode"],
                "value": a.reps.lower_bound if side == "lower" else a.reps.upper_bound if side == "upper" else c["centre"],
                "centre": c["centre"], "share": c["share"], "wall": side, "class": a.classes[j],
            })
    for j in sorted(a.camps):
        if j + 1 not in a.camps:
            continue
        la, lb_ = a.labels[j], a.labels[j + 1]
        for ca in a.camps[j]:
            for cb in a.camps[j + 1]:
                share = float(np.mean((la == ca["mode"]) & (lb_ == cb["mode"])))
                if share >= min_flow:
                    flows.append({"from_residue": j + 1, "from_mode": ca["mode"],
                                  "to_residue": j + 2, "to_mode": cb["mode"], "share": share})
    return {
        "runs": a.runs, "n_basis": int(a.basis.size), "min_flow": min_flow,
        "bounds": [a.reps.lower_bound, a.reps.upper_bound],
        "nodes": nodes, "flows": flows,
        "other": {j + 1: float(np.mean(a.labels[j] == OTHER)) for j in a.labels},
    }


# ─────────────────────────────────────────────────────────────────────────────
# Reference comparison
# ─────────────────────────────────────────────────────────────────────────────

def read_reference(path, n_residues: int) -> np.ndarray:
    """
    A reference profile as a dense ln P array aligned to residue numbers.

    Accepts the .pfact convention (``resnum value`` per line, possibly
    sparse) and a single-column file of n_residues values. Residues absent
    from the file, and -1 sentinels, become NaN.
    """
    rows = []
    with open(path) as fh:
        for line in fh:
            parts = line.replace(",", " ").split()
            if not parts or parts[0].startswith("#"):
                continue
            try:
                rows.append([float(v) for v in parts[:2]])
            except ValueError:
                continue
    if not rows:
        raise ValueError(f"{path} contains no numeric rows")
    out = np.full(n_residues, np.nan)
    if all(len(r) == 2 for r in rows):
        for res, val in rows:
            i = int(round(res)) - 1
            if 0 <= i < n_residues and val != NON_EXCHANGEABLE:
                out[i] = val
    elif len(rows) == n_residues:
        vals = np.array([r[0] for r in rows])
        out = np.where(vals == NON_EXCHANGEABLE, np.nan, vals)
    else:
        raise ValueError(f"{path}: expected 'residue value' pairs or {n_residues} values")
    if not np.isfinite(out).any():
        raise ValueError(f"{path} shares no residues with this run")
    return out


def detect_floor(ref: np.ndarray) -> float | None:
    """
    The censoring floor of a reference, if it has one.

    NMR references often assign one sentinel value to every residue that
    exchanges too fast to quantify. The minimum counts as that sentinel only
    when it recurs at least three times and covers ≥ 10% of measured residues.
    """
    vals = ref[np.isfinite(ref) & (ref != NON_EXCHANGEABLE)]
    if vals.size == 0:
        return None
    m = float(vals.min())
    n_at = int(np.sum(np.abs(vals - m) < 1e-6))
    return m if n_at >= 3 and n_at >= 0.10 * vals.size else None


def reference_comparison(a: Analysis, ref: np.ndarray) -> dict[str, Any]:
    """Score every estimator against an independent reference, censoring-aware."""
    reps = a.reps
    n = reps.lnp.shape[1]
    ref = np.asarray(ref, float)
    if ref.size != n:
        raise ValueError(
            f"The reference has {ref.size} residues but this run has {n}; they cannot be compared."
        )
    measured = np.isfinite(ref) & (ref != NON_EXCHANGEABLE) & a.free
    floor = detect_floor(np.where(a.free, ref, np.nan))
    censored = measured & (np.abs(ref - floor) < 1e-6) if floor is not None else np.zeros(n, bool)
    quant = measured & ~censored

    xk = reps.lnp[a.basis]
    p5, p95 = np.percentile(xk, [5, 95], axis=0)
    inside_band = quant & (ref >= p5) & (ref <= p95)
    table = residue_table(a)
    inside_mode = np.zeros(n, bool)
    for j in np.where(quant)[0]:
        for mode in table[j]["modes"]:
            if mode["q25"] - 0.5 <= ref[j] <= mode["q75"] + 0.5:
                inside_mode[j] = True

    est_rows = []
    for est in estimators(a):
        prof = np.asarray(est["profile"], float)
        t, p = ref[quant], prof[quant]
        row = {"key": est["key"], "label": est["label"], "is_run": est["is_run"],
               "excess_pct": est["excess_pct"], "n": int(t.size)}
        if t.size >= 3:
            row.update({
                "pearson": float(pearsonr(t, p)[0]), "spearman": float(spearmanr(t, p)[0]),
                "mae": float(np.mean(np.abs(p - t))), "rmse": float(np.sqrt(np.mean((p - t) ** 2))),
                "bias": float(np.mean(p - t)), "profile_sd": float(np.std(prof[a.free])),
            })
        if censored.any():
            row["censored_found"] = float(np.mean(prof[censored] <= floor + 1e-9))
        est_rows.append(row)

    return {
        "reference": np.where(measured, ref, np.nan),
        "floor": floor,
        "n_measured": int(measured.sum()),
        "n_quantitative": int(quant.sum()),
        "n_censored": int(censored.sum()),
        "censored_mask": censored,
        "quantitative_mask": quant,
        "band_p5": p5,
        "band_p95": p95,
        "band_coverage": float(inside_band.sum() / max(quant.sum(), 1)),
        "inside_mode": int(inside_mode.sum()),
        "inside_mode_mask": inside_mode,
        "reference_sd": float(np.std(ref[quant])) if quant.any() else None,
        "estimators": est_rows,
    }


# ─────────────────────────────────────────────────────────────────────────────
# Top-level payload
# ─────────────────────────────────────────────────────────────────────────────

def overview(a: Analysis) -> dict[str, Any]:
    """Everything the ensemble view needs on first load."""
    counts = {c: 0 for c in CLASSES}
    for c in a.classes:
        counts[c] += 1
    ests = estimators(a)
    blocks = [int(b) for b in a.block if b >= 0]
    notes = []
    if a.predictor is not None:
        notes.extend(a.predictor.notes)
        if a.bundle.settings.get("bx_correct") and (a.bundle.settings.get("bx_mode") or "").lower() == "joint":
            notes.append("In joint back-exchange mode every run has its own τ; profiles that "
                         "are not runs are scored with the best run's τ.")
    return {
        "residues": list(range(1, a.reps.lnp.shape[1] + 1)),
        "sequence": a.bundle.sequence,
        "n_runs": a.reps.n_runs,
        "n_kept": int(a.kept.size),
        "runs": a.runs,
        "n_basis": int(a.basis.size),
        "rules": {"camp_min_share": MODE_MIN_MASS, "camp_min_sep": MODE_MIN_SEP,
                  "wall_frac": WALL_FRAC, "agree_frac": AGREE_FRAC, "agree_window": AGREE_WINDOW,
                  "bound_tol": BOUND_TOL},
        "n_peptides": a.reps.n_peptides,
        "n_free": int(a.free.sum()),
        "n_blocks": len(set(blocks)),
        "single_residue_blocks": int(sum(1 for b in set(blocks) if blocks.count(b) == 1)),
        "keep_p": a.keep_p,
        "bounds": [a.reps.lower_bound, a.reps.upper_bound],
        "best_run": a.reps.stems[a.reps.best],
        "medoid_run": a.reps.stems[a.medoid],
        "class_counts": counts,
        "classes": a.classes,
        "estimators": ests,
        "table": residue_table(a),
        "density": density_map(a),
        "band": {q: np.percentile(a.reps.lnp[a.basis], q, axis=0) for q in (5, 25, 50, 75, 95)},
        "cost": cost_landscape(a),
        "spread": spread_contrast(a),
        "scorer": {
            "available": a.predictor is not None,
            "error": a.predictor_error,
            "residual": None if a.predictor is None else a.predictor.residual,
            "notes": notes,
        },
    }
