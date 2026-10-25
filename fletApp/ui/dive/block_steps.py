"""
Resolution blocks and the peptide "routes" that isolate them (Results → Coverage).

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    A resolution block is a run of consecutive fitted residues reported by
    exactly the same peptides (DIVE/backend/core/identifiability.py,
    resolution_blocks). A peptide covers start..end but reports only from
    start + n_term_exclude, because its first amide(s) lose their deuterium.
    Each peptide measures one number: the total deuterium of the residues it
    reports.

    A route is a combination of whole peptides, each added (+) or subtracted
    (−), whose reported residues cancel down to exactly the block, e.g.
    E38 = pep58 (30–38) − pep57 (30–37). One route is enough to resolve the
    block; several routes are independent checks on it.

    * reporting(p, nte) — the residues a peptide reports
    * block_steps(peptides, r, nte, free) — r's block (and why it has none)
    * RouteFinder(peptides, nte, free).routes(lo, hi) — the shortest routes
      (up to 4 peptides) that isolate residues lo..hi
    * headline(res, seq, n_routes) — the card's one-sentence summary
    * draw_route(ax, terms, block, nte, seq, t) — one route as a chart, in the
      coverage map's colours
"""

from __future__ import annotations

import itertools
from typing import Dict, List, Sequence, Tuple


def reporting(p: dict, nte: int) -> Tuple[int, int]:
    """First and last residue a peptide reports (first > last when it reports none)."""
    return p["start"] + nte, p["end"]


def pep_name(p: dict) -> str:
    return f"peptide {p['index']} ({p['start']}–{p['end']})"


def block_steps(peptides: Sequence[dict], r: int, nte: int, free: Sequence[bool]) -> dict:
    """Steps that narrow residue r down to its resolution block.

    Returns {"residue", "reason" (None, or why r has no block), "reporters", "covers_only", "steps",
    "unused" (reporting peptides that trim nothing), "block": (lo, hi) or None}. Each step is
    {"op": "start" | "and" | "minus" | "cut", "peptide", "span", "before", "range", "removed"}.
    """
    n = len(free)
    reporters = [p for p in peptides if reporting(p, nte)[0] <= r <= p["end"]]
    covers_only = [p for p in peptides if p["start"] <= r < p["start"] + nte and r <= p["end"]]
    out = {"residue": r, "nte": nte, "reason": None, "reporters": reporters, "covers_only": covers_only, "steps": [],
           "unused": 0, "block": None}
    if not 1 <= r <= n or not free[r - 1]:
        out["reason"] = "not fitted"
        return out
    if not reporters:
        out["reason"] = "no peptide reports it"
        return out

    # 1. start: the reporting peptide whose span is narrowest (fewest steps after it)
    first = min(reporters, key=lambda p: (reporting(p, nte)[1] - reporting(p, nte)[0], p["index"]))
    lo, hi = reporting(first, nte)
    steps = [dict(op="start", peptide=first, span=(lo, hi), before=None, range=(lo, hi), removed=0)]

    # 2. intersect with the other reporters, the one that trims most first
    rest = [p for p in reporters if p is not first]
    while True:
        best = None
        for p in rest:
            s, e = reporting(p, nte)
            nlo, nhi = max(lo, s), min(hi, e)
            cut = (hi - lo) - (nhi - nlo)
            if cut > 0 and (best is None or cut > best[0]):
                best = (cut, p, nlo, nhi)
        if best is None:
            break
        cut, p, nlo, nhi = best
        steps.append(dict(op="and", peptide=p, span=reporting(p, nte), before=(lo, hi), range=(nlo, nhi),
                          removed=cut))
        lo, hi = nlo, nhi
        rest.remove(p)
    unused = len(rest)

    # 3. subtract peptides that report residues of the candidate but not r
    others = [p for p in peptides if p not in reporters]
    while True:
        best = None
        for p in others:
            s, e = reporting(p, nte)
            if s > e or e < lo or s > hi:
                continue                        # reports nothing inside the candidate
            nlo, nhi = (max(lo, e + 1), hi) if e < r else (lo, min(hi, s - 1))
            cut = (hi - lo) - (nhi - nlo)
            if cut > 0 and (best is None or cut > best[0]):
                best = (cut, p, nlo, nhi)
        if best is None:
            break
        cut, p, nlo, nhi = best
        steps.append(dict(op="minus", peptide=p, span=reporting(p, nte), before=(lo, hi), range=(nlo, nhi),
                          removed=cut))
        lo, hi = nlo, nhi
        others.remove(p)

    # 4. cut at residues that are not fitted
    a = r
    while a - 1 >= lo and free[a - 2]:
        a -= 1
    b = r
    while b + 1 <= hi and free[b]:
        b += 1
    if (a, b) != (lo, hi):
        dropped = [i for i in range(lo, hi + 1) if not free[i - 1]]
        steps.append(dict(op="cut", peptide=None, span=None, before=(lo, hi), range=(a, b),
                          removed=(hi - lo) - (b - a), dropped=dropped))
    out.update(steps=steps, unused=unused, block=(a, b))
    return out


def residue_name(seq: Sequence[str], r: int) -> str:
    return f"{seq[r - 1] if 0 < r <= len(seq) else ''}{r}"


def block_name(seq: Sequence[str], lo: int, hi: int) -> str:
    return residue_name(seq, lo) if lo == hi else f"{residue_name(seq, lo)}–{residue_name(seq, hi)}"


def headline(res: dict, seq: Sequence[str], n_routes) -> str:
    """One sentence: is the residue resolved on its own, in a block, or not at all, and how many routes
    (*n_routes* None = not counted yet)."""
    r = res["residue"]
    name = residue_name(seq, r)
    if res["reason"] == "not fitted":
        why = "a proline" if 0 < r <= len(seq) and seq[r - 1] == "P" else "the N-terminus" if r == 1 else "not fitted"
        return f"{name} is {why}: it has no exchange rate to resolve."
    if res["reason"]:
        return (f"{name} is covered by {len(res['covers_only'])} peptide(s) but reported by none (it is their "
                "first, excluded amide), so the data say nothing about it.")
    lo, hi = res["block"]
    ways = f"{n_routes} way{'s' if n_routes != 1 else ''}" if n_routes else ""
    if lo == hi:
        head = f"{name} is resolved on its own."
        tail = f" {ways} to isolate it from the peptides:" if n_routes else ""
    else:
        head = (f"{name} can only be resolved together with its block {block_name(seq, lo, hi)} "
                f"({hi - lo + 1} residues): every peptide that reports one of them reports all of them.")
        tail = f" {ways} to isolate their sum:" if n_routes else ""
    if n_routes is None:
        tail = ""
    elif not n_routes:
        tail = " No combination of up to 4 peptides isolates it."
    return head + tail


class RouteFinder:
    """Shortest signed combinations of peptides whose reported residues cancel down to a target set.

    Built once per dataset: every combination of up to two peptides (with + / − signs) is indexed by the
    residues it leaves, so a route of up to four peptides is found by matching two halves. (Halves of three
    peptides would find six-peptide routes but cost ~2 s and ~600 MB for 68 peptides, which froze the app.)
    """

    MAX_HALF = 2          # routes of up to 4 peptides: the index stays small (~0.05 s, a few MB)

    def __init__(self, peptides: Sequence[dict], nte: int, free: Sequence[bool]):
        self.pep = {p["index"]: p for p in peptides}
        self.vec: Dict[int, Dict[int, int]] = {}
        for p in peptides:
            s, e = reporting(p, nte)
            v = {r: 1 for r in range(s, e + 1) if 0 < r <= len(free) and free[r - 1]}
            if v:
                self.vec[p["index"]] = v
        ids = sorted(self.vec)
        self.levels = []
        for k in range(self.MAX_HALF + 1):
            table: Dict[tuple, list] = {}
            for combo in itertools.combinations(ids, k):
                for signs in itertools.product((1, -1), repeat=k):
                    v: Dict[int, int] = {}
                    for i, sg in zip(combo, signs):
                        v = _add(v, self.vec[i], sg)
                    table.setdefault(_key(v), []).append(tuple(zip(combo, signs)))
            self.levels.append(table)

    def routes(self, lo: int, hi: int, limit: int = 4) -> List[List[Tuple[dict, int]]]:
        """Up to *limit* of the shortest routes to residues lo..hi (the shortest length found, plus routes
        one peptide longer); each is [(peptide, +1 | -1), ...], added peptides first."""
        target = {r: 1 for r in range(lo, hi + 1)}
        found: List[tuple] = []
        stop_after = None
        for total in range(1, 2 * self.MAX_HALF + 1):
            if stop_after is not None and total > stop_after:
                break
            for k in range(0, total // 2 + 1):
                j = total - k
                if j > self.MAX_HALF:
                    continue
                for kv, firsts in self.levels[k].items():
                    need = _add(target, dict(kv), -1)
                    for second in self.levels[j].get(_key(need), []):
                        for first in firsts:
                            if {i for i, _ in first} & {i for i, _ in second}:
                                continue
                            route = tuple(sorted(first + second))
                            if route not in found:
                                found.append(route)
            if found and stop_after is None:
                stop_after = total + 1
        out = []
        for route in found[:limit]:
            terms = [(self.pep[i], sg) for i, sg in route]
            terms.sort(key=lambda t: (-t[1], t[0]["start"], t[0]["end"]))
            out.append(terms)
        return out


def _add(a: Dict[int, int], b: Dict[int, int], sign: int) -> Dict[int, int]:
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, 0) + sign * v
        if out[k] == 0:
            del out[k]
    return out


def _key(v: Dict[int, int]) -> tuple:
    return tuple(sorted(v.items()))


def route_text(terms: List[Tuple[dict, int]], lo: int, hi: int, seq: Sequence[str]) -> str:
    """e.g. "pep58 − pep57 = E38"."""
    parts = []
    for k, (p, sg) in enumerate(terms):
        parts.append(("" if k == 0 and sg > 0 else "− " if sg < 0 else "+ ") + f"pep{p['index']}")
    return " ".join(parts) + f" = {block_name(seq, lo, hi)}"


def draw_route(ax, terms: List[Tuple[dict, int]], block: Tuple[int, int], nte: int, seq: Sequence[str], t) -> None:
    """One row per peptide of the route (+ added, − subtracted), then the result. Bold teal = residues the
    peptide reports, faint teal = its first amide (covered, not reported), green = the isolated residue(s)."""
    teal, green = t.categorical[0], t.classes["determined"]
    lo, hi = block
    lo_w = max(1, min(p["start"] for p, _ in terms) - 1)
    hi_w = min(len(seq) or 10 ** 6, max(p["end"] for p, _ in terms) + 1)
    rows = len(terms) + 1
    for y, (p, sg) in enumerate(terms):
        s, e = reporting(p, nte)
        ax.plot([p["start"] - 0.45, e + 0.45], [y] * 2, color=teal, lw=7, alpha=0.3, solid_capstyle="butt")
        ax.plot([s - 0.45, e + 0.45], [y] * 2, color=teal, lw=7, solid_capstyle="butt")
        sign = "+" if sg > 0 else "−"
        ax.text(lo_w - 0.4, y - 0.3, f"{sign}  peptide {p['index']} ({p['start']}–{p['end']}), reports {s}–{e}",
                ha="left", va="bottom", fontsize=10.5, color=t.text, zorder=3,
                bbox=dict(facecolor=t.surface_raised, edgecolor="none", pad=0.5, alpha=0.85))
    y = rows - 1
    ax.barh(y, hi - lo + 1, left=lo - 0.5, height=0.42, color=green, lw=0)
    what = block_name(seq, lo, hi) + ("" if lo == hi else "  (their sum)")
    ax.text(lo_w - 0.4, y - 0.3, f"=  {what}", ha="left", va="bottom", fontsize=11, fontweight="bold",
            color=t.text, zorder=3, bbox=dict(facecolor=t.surface_raised, edgecolor="none", pad=0.5, alpha=0.85))
    ax.axvspan(lo - 0.5, hi + 0.5, color=green, alpha=0.12, lw=0, zorder=0)
    ax.set_ylim(rows - 0.45, -0.95)
    ax.set_yticks([])
    ax.set_xlim(lo_w - 0.5, hi_w + 0.5)
    xs = list(range(lo_w, hi_w + 1))
    ax.set_xticks(xs, [f"{seq[i - 1] if i - 1 < len(seq) else ''}\n{i}" if (i % 5 == 0 or lo <= i <= hi) else
                       (seq[i - 1] if i - 1 < len(seq) else "") for i in xs], fontsize=9, family="monospace")
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="y", visible=False)
