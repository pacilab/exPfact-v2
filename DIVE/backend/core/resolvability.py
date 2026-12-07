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
    * Unprotected. A residue whose main group sits on the lower bound while
      that bound is inside its measurable range is not ambiguous: the data
      say it is unprotected (P near 1).

Inputs:  An identifiability.Analysis (and optionally its coupling payload).
Outputs: Plot-ready payload: per-residue windows and causes; per-block and per-pair tests.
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
SURVIVAL_LOST = 0.10      # at most this share of a residue's label reaches the detector in any peptide
CAUSES = ("block", "swap", "window", "back-exchange", "unprotected", "linked", "unexplained")
FAMILY = {"window": "out_of_reach", "back-exchange": "out_of_reach", "block": "entangled", "swap": "entangled",
          "linked": "entangled", "unprotected": "real", "unexplained": "unexplained"}


def main_cause(causes: list[str], groups: list[dict[str, Any]]) -> str | None:
    """
    The reason shown first for a residue (None when it has none).

    Unprotected first (a result, not an ambiguity); then what the experiment cannot see - back-exchange,
    or the window when the residue's largest group lies outside it; then entanglement with other residues
    (block, swap, linked); then the window for a smaller group; otherwise unexplained.
    """
    if not causes:
        return None
    biggest = max(groups, key=lambda g: g["share"])
    if "unprotected" in causes:
        return "unprotected"
    if "back-exchange" in causes:
        return "back-exchange"
    if "window" in causes and biggest["side"] != "inside":
        return "window"
    return next((c for c in ("block", "swap", "linked", "window") if c in causes), "unexplained")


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

    rows = []
    for j in range(n):
        r = j + 1
        row: dict[str, Any] = {"residue": r, "aa": seq[j] if j < len(seq) else "", "class": a.classes[j]}
        if not a.free[j]:
            rows.append(row)
            continue
        blk = by_res.get(r)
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
        if kept is not None and kept <= SURVIVAL_LOST:
            causes.append("back-exchange")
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
            "survival": None if kept is None else float(kept),
            "swapped_with": sorted(swapped.get(r, [])),
            "linked": sorted(linked.get(r, [])),
            "causes": causes,
        })
        row["main_cause"] = main_cause(causes, groups)
        row["family"] = FAMILY.get(row["main_cause"])
        rows.append(row)

    undetermined = [x for x in rows if "causes" in x and x["class"] != "determined"]
    counts = {c: int(sum(c in x["causes"] for x in undetermined)) for c in CAUSES}
    return {
        "residues": rows, "blocks": blocks, "pairs": pairs, "bounds": [lb, ub],
        "n_undetermined": len(undetermined), "cause_counts": counts, "families": FAMILY,
        "rules": {"fast_fraction": FAST_FRACTION, "slow_fraction": SLOW_FRACTION,
                  "block_trade_ratio": BLOCK_TRADE_RATIO, "resolution": AGREE_WINDOW,
                  "state_min_share": STATE_MIN_SHARE,
                  "survival_lost": SURVIVAL_LOST},
    }
