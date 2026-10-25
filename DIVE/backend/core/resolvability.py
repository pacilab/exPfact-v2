"""
DIVE - why a residue is, or is not, determined.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    The identifiability module says *whether* the ensemble pins a residue
    down; this one says *why not*, using only the forward model
    D_j(t) = sum_i (1 - exp(-r_i t)) b_ji with r_i = k_int,i / (P_i + 1).
    Each limit it can impose is tested separately:

    * Block. Residues reported by exactly the same peptides form a
      resolution block. The data fix the block's combined uptake - its set
      of exchange rates - and not which member carries which rate. Swapping
      rates between members changes their ln P (each has its own k_int) but
      not the fit. Two ensemble tests: the block's visible total uptake
      varies less across runs than its members do (they trade uptake), and
      the joint states the runs take are the same rates reassigned (the
      sorted rates agree while the assignment differs).
    * Swap across blocks. The same reassignment test applied to split
      residues in different blocks whose group choices are linked
      (identifiability.coupling): when the few peptides that separate the
      two do not decide which carries which rate, their states are a swap.
      Linked pairs that fail the test are reported as linked only.
    * Time window. A rate so fast that the residue is >= 95% exchanged by
      the first labelling time, or so slow that it is <= 5% exchanged by the
      last, is bounded on one side only. Each residue's measurable ln P
      range follows from its own k_int and the times its peptides were
      measured at, so the window differs between amino acids.
    * Back-exchange. With the back-exchange model, the share of a residue's
      label that survives to the detector, exp(-k_back tau), is known for
      every peptide; a residue that keeps <= 10% in every peptide is nearly
      invisible to the data.
    * Local information. At the representative run, the Gauss-Newton
      (Fisher) information J^T J / sigma^2 of the cost, with J the
      sensitivity of every measured uptake to every ln P (central
      differences through DIVE's validated forward model) and sigma^2 the
      best run's residual variance, gives each residue's local standard
      error. It splits into the error the residue would have if every other
      residue were known (its own signal: "weak" when above the resolution)
      and the inflation from sharing information with others ("confounded"),
      with the residues it is confounded with. A local analysis cannot see
      a discrete swap; the block and swap tests cover that. The local
      prediction is checked against the ensemble with a Mantel test of the
      two residue-correlation matrices.
    * Unprotected. A residue whose main group sits on the lower bound while
      that bound is inside its measurable range is not ambiguous: the data
      say it is unprotected (P near 1).

Inputs:  An identifiability.Analysis (and optionally its coupling payload).
Outputs: Plot-ready payload: per-residue windows, errors and causes; per-block tests; the
         local-versus-ensemble check.
"""
from __future__ import annotations

from typing import Any

import numpy as np

from . import recompute as rc
from .identifiability import AGREE_WINDOW, OTHER, Analysis, medoid_1d

FAST_FRACTION = 0.95      # exchanged by the first time -> rate known only to be fast
SLOW_FRACTION = 0.05      # exchanged by the last time  -> rate known only to be slow
LN_FAST = -np.log(1.0 - FAST_FRACTION)    # r t at which 95% has exchanged (ln 20)
LN_SLOW = -np.log(1.0 - SLOW_FRACTION)    # r t at which 5% has exchanged
BLOCK_TRADE_RATIO = 0.5   # block total varies at most half as much as independent members would
STATE_MIN_SHARE = 0.05    # joint states held by fewer runs are not compared
FD_STEP = 1e-3            # ln P step of the central differences
EIG_FLOOR = 1e-12         # eigenvalues below this fraction of the largest count as zero information
PARTNER_R = -0.5          # local correlation at or below this: the pair is fixed mainly as a sum
N_MANTEL = 999
SURVIVAL_LOST = 0.10      # at most this share of a residue's label reaches the detector in any peptide
CAUSES = ("block", "swap", "window", "back-exchange", "confounded", "weak", "unprotected", "linked",
          "unexplained")


def _kint(a: Analysis) -> np.ndarray:
    if a.predictor is not None:
        return np.asarray(a.predictor.ctx.kint, float)
    return np.asarray(rc.build_context(a.bundle).kint, float)


def _rates(lnp: np.ndarray, kint: np.ndarray) -> np.ndarray:
    return kint / (np.exp(lnp) + 1.0)


def reporting_peptides(a: Analysis) -> list[list[int]]:
    """Indices of the peptides that report each residue (0-based residues)."""
    ass = a.bundle.assignments
    nte = int(a.bundle.settings.get("n_term_exclude", 1) or 0)
    n = a.reps.lnp.shape[1]
    out: list[list[int]] = [[] for _ in range(n)]
    for p, (_, s, e) in enumerate(ass):
        for r in range(int(s) + nte, int(e) + 1):
            if 1 <= r <= n:
                out[r - 1].append(p)
    return out


def time_limits(a: Analysis, reporters: list[list[int]]) -> tuple[np.ndarray, np.ndarray]:
    """First and last labelling time (h) at which any peptide reporting the residue was measured."""
    exp = a.bundle.experimental
    t = np.asarray(exp.times_hr, float)
    measured = np.isfinite(exp.dexp) & (t[None, :] > 0)
    n = len(reporters)
    first, last = np.full(n, np.nan), np.full(n, np.nan)
    for j, peps in enumerate(reporters):
        if not peps:
            continue
        cols = measured[peps].any(axis=0)
        if cols.any():
            first[j], last[j] = t[cols].min(), t[cols].max()
    return first, last


def measurable_range(kint: np.ndarray, t_first: np.ndarray, t_last: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """
    ln P limits of the labelling window, per residue.

    Below the first limit the residue is >= 95% exchanged by its first measured time (the data say
    only "at least this fast"); above the second it is <= 5% exchanged by its last ("at least this
    slow"). -inf / +inf where the limit is never reached.
    """
    with np.errstate(divide="ignore", invalid="ignore"):
        a_ = kint * t_first / LN_FAST - 1.0
        b_ = kint * t_last / LN_SLOW - 1.0
        lo = np.where(a_ > 0, np.log(np.where(a_ > 0, a_, 1.0)), -np.inf)
        hi = np.where(b_ > 0, np.log(np.where(b_ > 0, b_, 1.0)), np.inf)
    bad = ~np.isfinite(t_first) | (kint <= 0)
    return np.where(bad, np.nan, lo), np.where(bad, np.nan, hi)


def window_side(v: float, lo: float, hi: float) -> str:
    if not np.isfinite(v) or np.isnan(lo) or np.isnan(hi):
        return "inside"
    if v <= lo:
        return "fast"
    if v >= hi:
        return "slow"
    return "inside"


# ─────────────────────────────────────────────────────────────────────────────
# Back-exchange survival, blocks and reassignments
# ─────────────────────────────────────────────────────────────────────────────

def survival(a: Analysis, reporters: list[list[int]]) -> np.ndarray | None:
    """
    Share of each residue's label that survives back-exchange, per peptide: exp(-k_back[p, i] tau_p).

    [n_peptides, n_residues], NaN where the peptide does not report the residue; None when the run
    has no back-exchange model (its data were normalized instead).
    """
    ctx = a.predictor.ctx if a.predictor is not None else None
    tau = a.bundle.tau_hr
    if ctx is None or ctx.kback is None or tau is None or not a.bundle.settings.get("bx_correct"):
        return None
    kb = np.asarray(ctx.kback, float)
    out = np.full(kb.shape, np.nan)
    for j, peps in enumerate(reporters):
        for p in peps:
            if kb[p, j] >= 0:
                out[p, j] = np.exp(-kb[p, j] * float(tau[p]))
    return out


def _clipped_ln_rates(lnp: np.ndarray, kint: np.ndarray, t_first: float, t_last: float) -> np.ndarray:
    """ln r, with rates beyond the labelling window set to the window's edge (the data cannot order them)."""
    lr = np.log(_rates(lnp, kint))
    return np.clip(lr, np.log(LN_SLOW / t_last), np.log(LN_FAST / t_first))


def reassignment(a: Analysis, res: np.ndarray, kint: np.ndarray, t_first: np.ndarray,
                 t_last: np.ndarray) -> dict[str, Any]:
    """
    Joint states of a set of residues (0-based) and whether they are the same rates reassigned.

    A state is a combination of the residues' groups held by >= 5% of the runs; its values are each
    residue's medoid within the state. Every state is compared with the most common one on ln r
    (rates beyond the labelling window set to its edge): the assignment gap is the largest change of
    any residue's rate, the set gap the largest change once both sets are sorted. A state that moves
    some residue by at least the resolution (1 ln unit) while the sorted set stays within it is the
    same rates reassigned between the residues.
    """
    x = a.reps.lnp[a.basis][:, res]
    tf, tl = float(np.nanmin(t_first[res])), float(np.nanmax(t_last[res]))
    multi = [i for i, j in enumerate(res) if j in a.labels and a.labels[j].max() > 0]
    states = []
    if multi:
        labs = np.stack([a.labels[res[i]] for i in multi], axis=1)
        ok = np.all(labs != OTHER, axis=1)
        combo = np.array(["-".join(map(str, row)) for row in labs])
        for s in np.unique(combo[ok]):
            sel = ok & (combo == s)
            if sel.mean() < STATE_MIN_SHARE:
                continue
            vals = np.array([medoid_1d(x[sel, i]) for i in range(res.size)])
            states.append({"state": str(s), "share": float(sel.mean()), "values": vals,
                           "best_cost": float(a.reps.cost[a.basis][sel].min()),
                           "ln_rates": _clipped_ln_rates(vals, kint[res], tf, tl)})
        states.sort(key=lambda d: -d["share"])
    comparisons = []
    for s in states[1:]:
        ref = states[0]
        direct = np.abs(s["ln_rates"] - ref["ln_rates"])
        perm = np.abs(np.sort(s["ln_rates"]) - np.sort(ref["ln_rates"]))
        moved = [int(res[i]) + 1 for i in range(res.size) if abs(s["values"][i] - ref["values"][i]) >= AGREE_WINDOW]
        comparisons.append({
            "state": s["state"], "share": s["share"],
            "assignment_gap": float(direct.max()), "set_gap": float(perm.max()),
            "reassignment": bool(direct.max() >= AGREE_WINDOW and perm.max() < AGREE_WINDOW),
            "moved": moved,
        })
    return {"states": states, "comparisons": comparisons}


def block_tests(a: Analysis, kint: np.ndarray, t_first: np.ndarray, t_last: np.ndarray,
                surv: np.ndarray | None, reporters: list[list[int]]) -> list[dict[str, Any]]:
    """Per multi-residue block: does the block's visible total stay fixed, and are its states reassignments?"""
    xb = a.reps.lnp[a.basis]
    seq = a.bundle.sequence or ""
    t = np.asarray(a.bundle.experimental.times_hr, float)
    t = t[t > 0]
    out = []
    for b in sorted(set(int(v) for v in a.block if v >= 0)):
        mem = np.where((a.block == b) & a.free)[0]
        if mem.size < 2:
            continue
        x = xb[:, mem]
        w = (np.nanmean(surv[reporters[mem[0]]][:, mem], axis=0) if surv is not None and reporters[mem[0]]
             else np.ones(mem.size))                                     # label that reaches the detector
        r = _rates(x, kint[mem])                                         # [runs, members]
        u = w[None, :, None] * (1.0 - np.exp(-r[:, :, None] * t[None, None, :]))   # [runs, members, times]
        total_sd = u.sum(axis=1).std(axis=0)
        indep_sd = np.sqrt((u.var(axis=0)).sum(axis=0))
        k = int(np.argmax(indep_sd))
        ratio = float(total_sd[k] / indep_sd[k]) if indep_sd[k] > 1e-6 else None
        ra = reassignment(a, mem, kint, t_first, t_last)
        out.append({
            "block": b, "residues": (mem + 1).tolist(), "aa": [seq[j] if j < len(seq) else "" for j in mem],
            "log10_kint_per_min": np.log10(kint[mem] / 60.0), "survival": w,
            "classes": [a.classes[j] for j in mem],
            "total_sd": float(total_sd.max()), "member_sd": float(indep_sd.max()),
            "trade_ratio": ratio, "trades": ratio is not None and ratio <= BLOCK_TRADE_RATIO,
            **ra,
        })
    return out


def pair_tests(a: Analysis, coupling: dict[str, Any] | None, kint: np.ndarray, t_first: np.ndarray,
               t_last: np.ndarray, reporters: list[list[int]]) -> list[dict[str, Any]]:
    """Linked split residues in different blocks: their peptides, and whether their states are a swap."""
    out = []
    for m in (coupling or {}).get("coupled_modes", []):
        ra, rb = int(m["res_a"]), int(m["res_b"])
        if a.block[ra - 1] >= 0 and a.block[ra - 1] == a.block[rb - 1]:
            continue
        pa, pb = set(reporters[ra - 1]), set(reporters[rb - 1])
        res = np.array([ra - 1, rb - 1])
        test = reassignment(a, res, kint, t_first, t_last)
        out.append({"res_a": ra, "res_b": rb, "cramers_v": m["cramers_v"], "locked": m["locked"],
                    "shared_peptides": len(pa & pb), "separating_peptides": len(pa ^ pb),
                    "swap": any(c["reassignment"] for c in test["comparisons"]), **test})
    return out


# ─────────────────────────────────────────────────────────────────────────────
# Local information at the representative run
# ─────────────────────────────────────────────────────────────────────────────

def local_information(a: Analysis, run: int | None = None) -> dict[str, Any]:
    """
    Gauss-Newton information of the cost at one run (the medoid by default).

    J[cell, i] = dD_cell / d ln P_i by central differences through the run's own forward model;
    sigma^2 = best run's residual sum of squares / (measured cells - fitted residues).
    """
    if a.predictor is None:
        raise ValueError(a.predictor_error or "The forward model is unavailable for this run.")
    exp = a.bundle.experimental
    t = np.asarray(exp.times_hr, float)
    valid = np.isfinite(exp.dexp)
    run = a.medoid if run is None else int(run)
    x0 = a.reps.lnp[run].astype(float)
    free = np.where(a.free)[0]
    pred = a.predictor.predict
    J = np.empty((int(valid.sum()), free.size))
    for c, j in enumerate(free):
        up, dn = x0.copy(), x0.copy()
        up[j] += FD_STEP
        dn[j] -= FD_STEP
        J[:, c] = ((pred(up, t) - pred(dn, t)) / (2 * FD_STEP))[valid]
    best = a.reps.best
    resid = (pred(a.reps.lnp[best].astype(float), t) - exp.dexp)[valid]
    dof = max(resid.size - free.size, 1)
    sigma2 = float(np.sum(resid ** 2) / dof)
    F = J.T @ J / sigma2
    w, V = np.linalg.eigh(F)
    floor = max(w.max(), 0.0) * EIG_FLOOR
    zero = w <= floor
    winv = np.where(zero, 0.0, 1.0 / np.where(zero, 1.0, w))
    cov = (V * winv) @ V.T
    se = np.sqrt(np.maximum(np.diag(cov), 0.0))
    se = np.where((np.abs(V[:, zero]) > 1e-3).any(axis=1), np.inf, se)   # touches a zero-information direction
    diag = np.diag(F)
    own = np.where(diag > 0, 1.0 / np.sqrt(np.where(diag > 0, diag, 1.0)), np.inf)
    with np.errstate(invalid="ignore", divide="ignore"):
        d = np.sqrt(np.diag(cov))
        corr = cov / np.outer(d, d)
    corr[~np.isfinite(corr)] = np.nan
    np.fill_diagonal(corr, 1.0)
    return {"run": run, "free": free, "se": se, "own_se": own, "corr": corr, "sigma": float(np.sqrt(sigma2)),
            "n_cells": int(resid.size), "n_zero_directions": int(zero.sum())}


def mantel(observed: np.ndarray, predicted: np.ndarray, n_perm: int = N_MANTEL, seed: int = 0) -> dict[str, Any]:
    """Pearson correlation of two residue-correlation matrices (upper triangles) with a label-permutation p."""
    ok = np.isfinite(np.diag(observed)) & np.isfinite(np.diag(predicted))
    o, p = observed[np.ix_(ok, ok)], predicted[np.ix_(ok, ok)]
    n = o.shape[0]
    if n < 4:
        return {"r": None, "p": None, "n_residues": int(n)}
    iu = np.triu_indices(n, 1)
    r0 = float(np.corrcoef(o[iu], p[iu])[0, 1])
    rng = np.random.default_rng(seed)
    hits = 0
    for _ in range(n_perm):
        q = rng.permutation(n)
        if np.corrcoef(o[iu], p[np.ix_(q, q)][iu])[0, 1] >= r0:
            hits += 1
    return {"r": r0, "p": (hits + 1) / (n_perm + 1), "n_residues": int(n), "n_perm": n_perm}


# ─────────────────────────────────────────────────────────────────────────────
# Everything, per residue
# ─────────────────────────────────────────────────────────────────────────────

def diagnose(a: Analysis, coupling: dict[str, Any] | None = None) -> dict[str, Any]:
    """Why each residue is or is not determined, with the tests behind every statement."""
    reps = a.reps
    lb, ub = reps.lower_bound, reps.upper_bound
    seq = a.bundle.sequence or ""
    n = reps.lnp.shape[1]
    kint = _kint(a)
    reporters = reporting_peptides(a)
    t_first, t_last = time_limits(a, reporters)
    win_lo, win_hi = measurable_range(kint, t_first, t_last)
    surv = survival(a, reporters)
    blocks = block_tests(a, kint, t_first, t_last, surv, reporters)
    by_res = {r: blk for blk in blocks for r in blk["residues"]}
    pairs = pair_tests(a, coupling, kint, t_first, t_last, reporters)
    swapped: dict[int, list[int]] = {}
    linked: dict[int, list[int]] = {}
    for pr in pairs:
        moved = {r for c in pr["comparisons"] if c["reassignment"] for r in c["moved"]}
        for r, o in ((pr["res_a"], pr["res_b"]), (pr["res_b"], pr["res_a"])):
            (swapped if pr["swap"] and r in moved else linked).setdefault(r, []).append(o)

    loc = local_information(a)
    pos = {int(j): k for k, j in enumerate(loc["free"])}
    xb = reps.lnp[a.basis][:, loc["free"]]
    sd = xb.std(axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        obs = np.corrcoef(np.where(sd > 1e-9, xb, np.nan).T)
    test = mantel(obs, loc["corr"])
    ens_pairs = []
    for i in range(len(loc["free"])):
        for k in range(i + 1, len(loc["free"])):
            if np.isfinite(obs[i, k]) and obs[i, k] <= PARTNER_R:
                ens_pairs.append({"res_a": int(loc["free"][i]) + 1, "res_b": int(loc["free"][k]) + 1,
                                  "ensemble_r": float(obs[i, k]), "local_r": float(loc["corr"][i, k])})
    test["ensemble_pairs"] = ens_pairs
    test["residues"] = (loc["free"] + 1).tolist()
    test["local_corr"] = np.round(loc["corr"], 3)
    test["ensemble_corr"] = np.round(obs, 3)
    test["predicted_share"] = (float(np.mean([p["local_r"] <= PARTNER_R for p in ens_pairs]))
                               if ens_pairs else None)

    rows = []
    for j in range(n):
        r = j + 1
        row: dict[str, Any] = {"residue": r, "aa": seq[j] if j < len(seq) else "", "class": a.classes[j]}
        if not a.free[j]:
            rows.append(row)
            continue
        blk = by_res.get(r)
        k = pos[j]
        se, own = float(loc["se"][k]), float(loc["own_se"][k])
        partners = sorted(((int(loc["free"][q]) + 1, float(loc["corr"][k, q])) for q in range(len(loc["free"]))
                           if q != k and np.isfinite(loc["corr"][k, q]) and loc["corr"][k, q] <= PARTNER_R),
                          key=lambda z: z[1])
        groups = [{"centre": c["centre"], "share": c["share"],
                   "side": window_side(c["centre"], win_lo[j], win_hi[j])} for c in a.camps[j]]
        sides = sorted({g["side"] for g in groups} - {"inside"})
        kept = (np.nanmax(surv[reporters[j], j]) if surv is not None and reporters[j] else None)
        on_floor = any(c["at_lower"] >= 0.5 and c["share"] >= 0.5 for c in a.camps[j])
        causes = []
        if blk is not None and (blk["trades"] or any(r in c["moved"] and c["reassignment"]
                                                     for c in blk["comparisons"])):
            causes.append("block")
        if r in swapped:
            causes.append("swap")
        if sides:
            causes.append("window")
        lost = kept is not None and kept <= SURVIVAL_LOST
        if lost:
            causes.append("back-exchange")
        if np.isfinite(own) and own <= AGREE_WINDOW < se:
            causes.append("confounded")
        if own > AGREE_WINDOW and not sides and not lost:
            causes.append("weak")
        if on_floor and not sides:
            causes.append("unprotected")
        if r in linked:
            causes.append("linked")
        if a.classes[j] == "determined":
            causes = []                                 # nothing to explain; the tests stay in the row
        elif not causes:
            causes.append("unexplained")
        row.update({
            "block": int(a.block[j]), "block_residues": blk["residues"] if blk else [r],
            "n_reporting": len(reporters[j]),
            "log10_kint_per_min": float(np.log10(kint[j] / 60.0)) if kint[j] > 0 else None,
            "t_first_min": float(t_first[j] * 60.0), "t_last_min": float(t_last[j] * 60.0),
            "window": [float(win_lo[j]), float(win_hi[j])],
            "groups": groups, "window_sides": sides,
            "local_se": se, "own_se": own,
            "inflation": float((se / own) ** 2) if np.isfinite(se) and np.isfinite(own) and own > 0 else None,
            "partners": [{"residue": p, "r": v} for p, v in partners[:6]],
            "survival": None if kept is None else float(kept),
            "swapped_with": sorted(swapped.get(r, [])),
            "linked": sorted(linked.get(r, [])),
            "causes": causes,
        })
        rows.append(row)

    undetermined = [x for x in rows if "causes" in x and x["class"] != "determined"]
    counts = {c: int(sum(c in x["causes"] for x in undetermined)) for c in CAUSES}
    return {
        "residues": rows, "blocks": blocks, "pairs": pairs, "bounds": [lb, ub],
        "local": {"run": reps.stems[loc["run"]], "sigma": loc["sigma"], "unit": a.bundle.uptake_scale,
                  "n_cells": loc["n_cells"], "n_zero_directions": loc["n_zero_directions"]},
        "mantel": test,
        "n_undetermined": len(undetermined), "cause_counts": counts,
        "rules": {"fast_fraction": FAST_FRACTION, "slow_fraction": SLOW_FRACTION,
                  "block_trade_ratio": BLOCK_TRADE_RATIO, "resolution": AGREE_WINDOW,
                  "partner_r": PARTNER_R, "state_min_share": STATE_MIN_SHARE,
                  "survival_lost": SURVIVAL_LOST},
    }
