"""
Per-peptide residuals of every run, from the run folder's *.diff files (Results → Fit quality).

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    ExPfact writes one <run>.diff per replicate: the RMS difference between
    predicted and measured uptake of every peptide (python/write.py,
    write_diff). Plotting them all at once is the `xmgrace *.diff` view; here
    each run is a thin line across the peptides, coloured by how well that run
    fits (best runs dark, on top), with the best run and the middle run drawn
    over the cloud. Peptides that every run fits badly show as a high, tight
    bundle; peptides where runs disagree as a wide spread.

    * load_diffs(folder) — {"stems", "values" [runs × peptides], "peptides"}
    * draw_diffs(fig, d, t, ...) — the chart; returns its hover function
"""

from __future__ import annotations

import glob
import os
from typing import Optional

import numpy as np


def load_diffs(folder: str) -> Optional[dict]:
    """Read every *.diff in *folder* (two columns: peptide number, RMS residual). None when there are none."""
    stems, rows, n = [], [], None
    for path in sorted(glob.glob(os.path.join(folder, "*.diff"))):
        try:
            a = np.loadtxt(path, ndmin=2)
        except (OSError, ValueError):
            continue
        if a.size == 0 or a.shape[1] < 2:
            continue
        if n is None:
            n = a.shape[0]
            peptides = a[:, 0].astype(int).tolist()
        if a.shape[0] != n:
            continue                               # a file from another peptide set: leave it out
        stems.append(os.path.splitext(os.path.basename(path))[0])
        rows.append(a[:, 1])
    if not rows:
        return None
    values = np.vstack(rows)
    score = np.sqrt(np.nanmean(values ** 2, axis=1))      # one number per run, to rank and colour the lines
    return {"stems": stems, "values": values, "peptides": peptides, "score": score}


def draw_diffs(fig, d: dict, t, *, best: Optional[str], middle: Optional[str], band: bool, log: bool,
               spans: Optional[list] = None):
    """All runs' residual lines (or their median and 25–75 % band), best and middle run on top."""
    from matplotlib.collections import LineCollection
    from matplotlib.colors import LinearSegmentedColormap, Normalize
    from matplotlib.cm import ScalarMappable
    v, stems = d["values"], d["stems"]
    x = np.arange(1, v.shape[1] + 1)
    n_runs = len(stems)
    order = np.argsort(d["score"])                        # best first
    rank = np.empty(n_runs)
    rank[order] = np.arange(n_runs) / max(n_runs - 1, 1)  # 0 = best, 1 = worst
    best = best if best in stems else stems[int(order[0])]
    ax = fig.add_subplot(111)
    fig.subplots_adjust(left=0.07, right=0.9 if not band else 0.98, top=0.88, bottom=0.14)
    cmap = LinearSegmentedColormap.from_list("runs", [t.accent, t.inactive])
    if band:
        q25, q50, q75 = np.nanpercentile(v, [25, 50, 75], axis=0)
        ax.fill_between(x, np.nanmin(v, axis=0), np.nanmax(v, axis=0), color=t.inactive, alpha=0.25, lw=0,
                        label="min–max of all runs")
        ax.fill_between(x, q25, q75, color=t.accent, alpha=0.3, lw=0, label="25–75 % of runs")
        ax.plot(x, q50, color=t.accent, lw=1.6, label="median run value")
    else:
        draw = order[::-1]                                # worst first, so the best lines end on top
        segs = [np.column_stack([x, v[k]]) for k in draw]
        lc = LineCollection(segs, colors=cmap(rank[draw]), linewidths=0.6, alpha=0.35)
        ax.add_collection(lc)
        sm = ScalarMappable(norm=Normalize(1, n_runs), cmap=cmap)
        cb = fig.colorbar(sm, ax=ax, fraction=0.03, pad=0.015)
        cb.set_label("run rank by fit (1 = best)", fontsize=10)
        cb.outline.set_visible(False)
    if middle in stems and middle != best:
        ax.plot(x, v[stems.index(middle)], color=t.warm, lw=2.0, ls=(0, (5, 3)), label=f"middle run ({middle})",
                zorder=4)
    ax.plot(x, v[stems.index(best)], color=t.text, lw=2.0, label=f"best run ({best})", zorder=5)
    if log:
        ax.set_yscale("log")
    else:
        ax.set_ylim(bottom=0)
    ax.set_xlim(0.5, x[-1] + 0.5)
    ax.set_xticks([k for k in x if k == 1 or k % 5 == 0])
    ax.set_xlabel("Peptide")
    ax.set_ylabel("RMS residual (.diff)")
    ax.legend(loc="lower left", bbox_to_anchor=(0, 1.0), ncol=4, fontsize=10.5, borderaxespad=0.2)

    def hover(ev):
        if ev.inaxes is not ax or ev.xdata is None:
            return None
        k = int(round(ev.xdata)) - 1
        if not 0 <= k < v.shape[1]:
            return None
        col = v[:, k]
        q25, q50, q75 = np.nanpercentile(col, [25, 50, 75])
        head = f"Peptide {d['peptides'][k]}"
        if spans and k < len(spans):
            head += f" ({spans[k]})"
        lines = [head, f"best run    {v[stems.index(best), k]:.3f}"]
        if middle in stems:
            lines.append(f"middle run  {v[stems.index(middle), k]:.3f}")
        lines += [f"median {q50:.3f}  (25–75 %: {q25:.3f}–{q75:.3f})",
                  f"all {n_runs} runs: {np.nanmin(col):.3f}–{np.nanmax(col):.3f}"]
        return "\n".join(lines), None
    return hover
