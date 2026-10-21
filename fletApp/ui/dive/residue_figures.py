"""
Residue figures for the Results → Residues tab.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    The branching ln P profile and the class-map figure, drawn like
    results/clustering/claude/branch_plot.py (fig21) and class_map.py (fig20),
    from the data the DIVE backend returns (ensemble overview + branch flows).
    Colours come from the chosen plot palette (services.palettes).

    * draw_branch(ax, data, branches, t, ref) — one node per group at each
      residue (size = share of runs; ▼/▲ = group on the lower/upper bound),
      joined to the next residue's groups by paths as wide as the share of runs
      taking them (paths < 3 % of runs are not returned by the backend).
    * draw_class_map(fig, data, t, ref, title) — the class map as a figure:
      rows of 24 cells with each group's ln P (bold = biggest group), the share
      of runs per group and "other"; reference values beneath; legend.
"""

from __future__ import annotations

import math
from typing import List, Optional, Tuple

from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

from ui.dive.tokens import CLASS_LABEL, FITTED, ink_on

REF_RING = "#ffd60a"     # yellow circle behind the reference diamond (as in branch_plot.py)


def camp_label(m: dict, bounds) -> str:
    """A group's value: its middle run's ln P, or ≤lower / ≥upper when it sits on a bound."""
    if m.get("wall") == "lower":
        return f"≤{round(bounds[0])}"
    if m.get("wall") == "upper":
        return f"≥{round(bounds[1])}"
    return f"{m['centre']:.1f}"


def cell_lines(row: dict, bounds) -> List[Tuple[str, str]]:
    """Text lines of one class-map cell: [(text, kind)], kind = main | value | share; largest group first."""
    modes = sorted(row.get("modes") or [], key=lambda m: -m["share"])
    other = row.get("other") or 0
    multi = len(modes) > 1 or other >= 0.005
    out = []
    for k, m in enumerate(modes):
        out.append((("~" if row["class"] == "broad" else "") + camp_label(m, bounds), "main" if k == 0 else "value"))
        if multi:
            out.append((f"{m['share'] * 100:.0f}%", "share"))
    if other >= 0.005:
        out.append((f"other {other * 100:.0f}%", "share"))
    return out


# ── branching profile ───────────────────────────────────────────────────────

def _node_size(share: float) -> float:
    return 14 + 150 * share


def _path_style(share: float) -> dict:
    return dict(lw=0.4 + 7 * share, alpha=0.30 + 0.5 * share)


def draw_branch(ax, data: dict, branches: dict, t, ref: Optional[list] = None) -> None:
    lb, ub = branches["bounds"]
    edge = t.text2
    nodes = {}                                   # residue -> {group: (y, marker, share, class)}
    for n in branches["nodes"]:
        marker = "v" if n.get("wall") == "lower" else "^" if n.get("wall") == "upper" else "o"
        nodes.setdefault(n["residue"], {})[n["mode"]] = (n["value"], marker, n["share"], n["class"])
    for f in branches["flows"]:                  # paths first, so the nodes sit on top
        a = nodes.get(f["from_residue"], {}).get(f["from_mode"])
        b = nodes.get(f["to_residue"], {}).get(f["to_mode"])
        if a and b:
            ax.plot([f["from_residue"], f["to_residue"]], [a[0], b[0]], color=edge, solid_capstyle="round",
                    zorder=1, **_path_style(f["share"]))
    for r, groups in nodes.items():
        for y, marker, share, cls in groups.values():
            ax.scatter(r, y, s=_node_size(share), marker=marker, color=t.classes.get(cls, t.inactive),
                       edgecolor=t.surface_raised, linewidth=0.8, zorder=3)
    # reference: black diamond in a yellow ring, dashed between neighbouring residues
    if ref:
        pts = [(i + 1, v) for i, v in enumerate(ref) if v is not None and v == v]
        for (r0, y0), (r1, y1) in zip(pts[:-1], pts[1:]):
            if r1 == r0 + 1:
                ax.plot([r0, r1], [y0, y1], color=t.text, lw=1.3, ls=(0, (4, 2)), zorder=5)
        if pts:
            ax.scatter([p[0] for p in pts], [p[1] for p in pts], marker="o", s=130, color=REF_RING,
                       edgecolor=t.text, linewidth=0.8, zorder=6)
            ax.scatter([p[0] for p in pts], [p[1] for p in pts], marker="D", s=30, color=t.text, linewidth=0,
                       zorder=7)
    # axes: amino acids on every residue, numbers every 5, grey bands where nothing is fitted
    table = data["table"]
    res = [row["residue"] for row in table]
    for row in table:
        if row["class"] not in FITTED:
            ax.axvspan(row["residue"] - 0.5, row["residue"] + 0.5, color=t.surface_sunken, zorder=0, lw=0)
    ax.set_xlim(res[0] - 0.7, res[-1] + 0.7)
    ax.set_ylim(lb - 1.0, ub + 1.0)
    ax.set_xticks(res, [row.get("aa") or "" for row in table], family="monospace", fontsize=10)
    ax.tick_params(axis="x", length=0, pad=3)
    for r in res:
        if r % 5 == 0 or r == res[0]:
            ax.annotate(str(r), (r, 0), xycoords=("data", "axes fraction"), xytext=(0, -19), textcoords="offset points",
                        ha="center", va="top", fontsize=9.5, color=t.muted)
    ax.set_yticks([v for v in (0, 5, 10, 15, 20) if lb - 0.5 <= v <= ub + 0.5])
    ax.set_ylabel("ln P")
    for y in (lb, ub):
        ax.axhline(y, color=t.muted, lw=0.8, ls="--", zorder=0)
    ax.grid(axis="x", visible=False)
    # legend, as in fig21
    present = {n["class"] for n in branches["nodes"]}
    handles = [Line2D([], [], ls="none", marker="o", ms=8, color=t.classes[k], label=lab) for k, lab in
               [("determined", "determined (runs agree)"), ("split", "split (one node per group)"),
                ("pinned", f"pinned (▼ at {round(lb):g}, ▲ at {round(ub):g})"), ("broad", "undetermined")]
               if k in present]
    handles += [Line2D([], [], ls="none", marker="o", ms=math.sqrt(_node_size(p)) / 1.2, color=t.muted,
                       label=f"{p:.0%} of runs") for p in (0.25, 1.0)]
    handles += [Line2D([], [], color=edge, label=f"{f:.0%} of runs take this path", **_path_style(f))
                for f in (0.1, 0.5, 1.0)]
    if ref:
        handles.append(Line2D([], [], color=t.text, lw=1.3, ls=(0, (4, 2)), marker="D", ms=6, mfc=t.text,
                              mec=REF_RING, mew=2, label="reference (dashed: neighbouring residues)"))
    ax.legend(handles=handles, loc="lower left", bbox_to_anchor=(0, 1.0), ncol=5, fontsize=11, borderaxespad=0.2)


# ── class map as a figure ───────────────────────────────────────────────────

PER_ROW = 24                                            # residues per line of the map
LETTER_PT, VALUE_PT, SHARE_PT = 9.5, 8.0, 6.3           # font sizes
LETTER_H, VALUE_H, SHARE_H = 14.0, 10.5, 8.5            # line heights (points)
CELL_W_IN = 0.56


def _lines_height(lines) -> float:
    return sum(SHARE_H if kind == "share" else VALUE_H for _, kind in lines)


def draw_class_map(fig, data: dict, t, ref: Optional[list], title: str) -> None:
    """Draw the class map into *fig* and size the figure to fit it."""
    table, bounds = data["table"], data["bounds"]
    has_ref = bool(ref) and any(v is not None and v == v for v in ref)
    tallest = max([_lines_height(cell_lines(r, bounds)) for r in table if r["class"] in FITTED] or [VALUE_H])
    cell_h = (5 + LETTER_H + tallest + 5) / 72                      # inches
    below = (0.20 if has_ref else 0) + 0.22                         # reference line + residue numbers
    gap, top, bottom, left, right = 0.22, 0.85, 0.45, 0.55, 0.2
    n_rows = math.ceil(len(table) / PER_ROW)
    W = left + CELL_W_IN * PER_ROW + right
    H = top + n_rows * (cell_h + below) + (n_rows - 1) * gap + bottom
    fig.set_size_inches(W, H)
    for b in range(n_rows):
        chunk = table[b * PER_ROW:(b + 1) * PER_ROW]
        y0 = H - top - (b + 1) * cell_h - b * (below + gap)
        ax = fig.add_axes((left / W, y0 / H, CELL_W_IN * PER_ROW / W, cell_h / H))
        lo = chunk[0]["residue"]
        ax.set_xlim(lo - 0.5, lo + PER_ROW - 0.5)
        ax.set_ylim(0, 1)
        ax.axis("off")
        for row in chunk:
            x, cls = row["residue"], row["class"]
            if cls in FITTED:
                face = t.classes[cls]
                ink = ink_on(face)
                ax.add_patch(Rectangle((x - 0.5, 0), 1, 1, facecolor=face, edgecolor=t.surface_raised, lw=0.8,
                                       alpha=0.92))
            else:
                ink = t.muted
                ax.add_patch(Rectangle((x - 0.5, 0), 1, 1, facecolor=t.surface_raised, edgecolor=t.muted, lw=0.8,
                                       hatch="///"))
            ax.annotate(row.get("aa") or "", (x, 1), xytext=(0, -5), textcoords="offset points", ha="center",
                        va="top", fontsize=LETTER_PT, family="monospace", color=ink, fontweight="bold")
            if cls in FITTED:
                off = 5 + LETTER_H
                for text, kind in cell_lines(row, bounds):
                    ax.annotate(text, (x, 1), xytext=(0, -off), textcoords="offset points", ha="center", va="top",
                                color=ink, fontsize=SHARE_PT if kind == "share" else VALUE_PT,
                                fontweight="bold" if kind == "main" else "normal")
                    off += SHARE_H if kind == "share" else VALUE_H
            rv = ref[x - 1] if has_ref and x - 1 < len(ref) else None
            if rv is not None and rv == rv:
                ax.annotate(f"{rv:.1f}", (x, 0), xytext=(0, -3), textcoords="offset points", ha="center",
                            va="top", fontsize=7, color=t.text, annotation_clip=False)
            if x % 5 == 0 or x == lo:
                ax.annotate(str(x), (x, 0), xytext=(0, -3 - (15 if has_ref else 0)), textcoords="offset points",
                            ha="center", va="top", fontsize=8, color=t.muted, annotation_clip=False)
        if has_ref:
            ax.annotate("Ref.", (lo - 0.5, 0), xytext=(-4, -3), textcoords="offset points", ha="right", va="top",
                        fontsize=7, color=t.text, annotation_clip=False)
    order = ["determined", "split", "pinned", "broad"]
    handles = [Rectangle((0, 0), 1, 1, facecolor=t.classes[c], alpha=0.92) for c in order]
    handles.append(Rectangle((0, 0), 1, 1, facecolor=t.surface_raised, edgecolor=t.muted, hatch="///"))
    fig.legend(handles, [CLASS_LABEL[c].lower() for c in order] + ["not fitted (Pro / N-term / uncovered)"],
               loc="lower center", ncol=5, frameon=False, fontsize=9, bbox_to_anchor=(0.5, 0.0))
    counts = {c: sum(1 for r in table if r["class"] == c) for c in order}
    tally = "   ".join(f"{counts[c]} {CLASS_LABEL[c].lower()}" for c in order)
    fig.text(0.5, 1 - 0.12 / H, title, ha="center", va="top", fontsize=11, fontweight="bold", color=t.text)
    fig.text(0.5, 1 - 0.42 / H, f"{tally}      In each cell: residue · ln P of each group's middle run (bold = most "
             "common group) · share of runs per group · other = runs in no group."
             + ("  Reference ln P below the cell." if has_ref else ""), ha="center", va="top", fontsize=8.5,
             color=t.text2)
