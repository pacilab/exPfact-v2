"""
Deuterium uptake panels, one per peptide (Results → Deuterium uptake, Coupling, exports).

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    Drawn in the style of python/compare_results.py (the dexp comparison PDFs):
    a framed panel per peptide with a bold title "Peptide N (start–end)" and
    its fit statistics (R², Pearson r, Spearman ρ, RMSE of measured against
    predicted), a light major and minor grid, y from 0 and a legend at the
    upper left. Measured values are points; the prediction at the measured
    times is a dashed line; the continuous model, when asked for, a thin
    solid line behind it.

    * peptide_stats(measured, predicted) — R², r, ρ, RMSE over the shared times
    * draw_uptake(fig, u, items, t, ...) — panels for u["peptides"][i], i in items
    * export_pages(u, items, t, ...) — the same as print pages (5 × 5 per page)
    * uptake_hover(u, amap, curves) — hover text for the panels
"""

from __future__ import annotations

import math
from typing import Dict, List, Optional, Sequence

import numpy as np

PER_PAGE_PRINT = 25          # 5 × 5 panels per exported page, as in the comparison PDFs
PRINT_COLS = 5
PANEL_IN = (3.7, 3.5)        # exported panel size (inches)


def peptide_stats(measured: Sequence, predicted: Sequence) -> Optional[dict]:
    """Fit statistics of one peptide over the times where both values exist (None below 3 points)."""
    pairs = [(m, p) for m, p in zip(measured, predicted)
             if m is not None and p is not None and np.isfinite(m) and np.isfinite(p)]
    if len(pairs) < 3:
        return None
    m, p = np.array(pairs, dtype=float).T
    ss_tot = float(((m - m.mean()) ** 2).sum())
    out = {"rmse": float(np.sqrt(((m - p) ** 2).mean())), "n": len(m)}
    out["r2"] = 1.0 - float(((m - p) ** 2).sum()) / ss_tot if ss_tot > 0 else None
    if m.std() > 0 and p.std() > 0:
        from scipy.stats import spearmanr
        out["r"] = float(np.corrcoef(m, p)[0, 1])
        out["rho"] = float(spearmanr(m, p).statistic)
    else:
        out["r"] = out["rho"] = None
    return out


def _f(v, spec=".3f"):
    return "—" if v is None else format(v, spec)


def panel_title(pep: dict, st: Optional[dict]) -> str:
    head = f"Peptide {pep['index']} ({pep['start']}–{pep['end']})"
    if not st:
        return head
    return (f"{head}:\nR²={_f(st['r2'])}, r={_f(st['r'])}, ρ={_f(st['rho'])}\n"
            f"RMSE={_f(st['rmse'], '.2e')}")


def _series(times, values):
    xs, ys = [], []
    for x, y in zip(times, values):
        if y is not None and np.isfinite(y):
            xs.append(x)
            ys.append(y)
    return xs, ys


def draw_uptake(fig, u: dict, items: Sequence[int], t, *, log: bool, cols: int, curves: bool,
                legend: bool = True, font: float = 1.0, minor: bool = False) -> Dict[object, int]:
    """Draw one panel per peptide u["peptides"][i] for i in *items*; returns {axes: i} for hover.
    *minor*: minor ticks and grid (exports only: they make a page of panels about 4× slower to render)."""
    n = len(items)
    rows = max(1, math.ceil(n / cols))
    axes = fig.subplots(rows, cols, squeeze=False)
    meas_t = u.get("measured_times") or []
    pred_t = u.get("fitted_times") or meas_t
    amap = {}
    for k, i in enumerate(items):
        ax = axes[k // cols][k % cols]
        amap[ax] = i
        pep = u["peptides"][i]
        measured = (u.get("measured") or [[]] * (i + 1))[i]
        fitted = (u.get("fitted") or [None] * (i + 1))[i]
        # prediction at the times this peptide was measured, as one dashed line
        pred = None
        if fitted:
            if len(fitted) == len(meas_t):          # same time grid (the usual case): match by position
                pred = [f if m is not None else None for f, m in zip(fitted, measured)]
            else:                                    # match times with a tolerance (unit conversion rounds)
                pt = np.asarray(pred_t, dtype=float)
                pred = []
                for x, m in zip(meas_t, measured):
                    k = int(np.argmin(np.abs(pt - x))) if len(pt) else -1
                    ok = m is not None and k >= 0 and np.isclose(pt[k], x, rtol=1e-6, atol=1e-9)
                    pred.append(fitted[k] if ok else None)
        if curves and u.get("curves"):
            cx, cy = _series(u["curve_times"], u["curves"][i])
            ax.plot(cx, cy, color=t.warm, lw=1.1, alpha=0.55, label="Model, continuous", zorder=1)
        if pred:
            px, py = _series(meas_t, pred)
            ax.plot(px, py, color=t.warm, lw=2.0, ls=(0, (5, 3)), label="Predicted", zorder=2)
        mx, my = _series(meas_t, measured)
        ax.plot(mx, my, "o", color=t.text, ms=7 * font ** 0.5, mec=t.surface_raised, mew=0.8, alpha=0.9,
                label="Measured", zorder=3)
        if log:
            ax.set_xscale("log")
        ax.set_ylim(bottom=0)
        for side in ax.spines.values():
            side.set_visible(True)
            side.set_color(t.text)
            side.set_linewidth(1.0)
        ax.grid(True, which="major", color=t.grid, lw=0.8)
        if minor:
            ax.grid(True, which="minor", color=t.grid, lw=0.5, alpha=0.5)
            ax.minorticks_on()
        keep = [k for k, x in enumerate(meas_t) if x and x > 0]          # t = 0 (0 vs 0) would inflate R²
        st = peptide_stats([measured[k] for k in keep], [pred[k] for k in keep] if pred else [])
        ax.set_title(panel_title(pep, st), fontsize=9.5 * font, fontweight="bold", color=t.text)
        ax.tick_params(labelsize=8.5 * font)
        if k % cols == 0:
            ax.set_ylabel(u.get("y_label") or "Deuterium uptake", fontsize=10 * font)
        if k // cols == rows - 1 or k + cols >= n:
            ax.set_xlabel(u.get("x_label") or "Time", fontsize=10 * font)
        if legend:
            ax.legend(loc="upper left", fontsize=8 * font, frameon=True, framealpha=0.85, handlelength=2.2)
    for j in range(n, rows * cols):
        axes[j // cols][j % cols].set_visible(False)
    return amap


def export_pages(u: dict, items: Sequence[int], t, *, log: bool, curves: bool, title: str) -> List:
    """Print figures of the chosen peptides: 5 × 5 panels per page, white background."""
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    pages = [list(items[k:k + PER_PAGE_PRINT]) for k in range(0, len(items), PER_PAGE_PRINT)] or [[]]
    figs = []
    for p, chunk in enumerate(pages):
        cols = min(PRINT_COLS, max(1, len(chunk)))
        rows = max(1, math.ceil(len(chunk) / cols))
        fig = Figure(figsize=(PANEL_IN[0] * cols, PANEL_IN[1] * rows + 0.9))
        FigureCanvasAgg(fig)
        fig.set_facecolor("#ffffff")
        draw_uptake(fig, u, chunk, t, log=log, cols=cols, curves=curves, minor=True)
        page = f" (Page {p + 1}/{len(pages)})" if len(pages) > 1 else ""
        fig.suptitle(f"{title}\nDeuterium uptake: measured vs predicted{page}", fontsize=14, fontweight="bold")
        fig.tight_layout(rect=(0, 0, 1, 1 - 0.75 / fig.get_figheight()))
        figs.append(fig)
    return figs


def uptake_hover(u: dict, amap: dict, curves: bool):
    """Hover text for the uptake panels: peptide, time, measured, predicted (and the continuous model)."""
    peps = u["peptides"]

    def hover(ev):
        i = amap.get(ev.inaxes)
        if i is None or ev.xdata is None:
            return None
        pep = peps[i]
        lines = [f"Peptide {pep['index']} ({pep['start']}–{pep['end']}) {pep.get('sequence') or ''}"]
        if u.get("measured"):
            k = _nearest(u["measured_times"], ev.xdata)
            lines.append(f"t = {u['measured_times'][k]:.3g} {u['time_unit']}")
            m = u["measured"][i][k]
            lines.append(f"measured  {'—' if m is None else f'{m:.3f}'}")
            if u.get("fitted"):
                f = u["fitted"][i][k]
                lines.append(f"predicted {'—' if f is None else f'{f:.3f}'}")
        if u.get("curves") and curves:
            k = _nearest(u["curve_times"], ev.xdata)
            v = u["curves"][i][k]
            lines.append(f"model {'—' if v is None else f'{v:.3f}'} at {u['curve_times'][k]:.3g}")
        return "\n".join(lines), None
    return hover


def _nearest(seq, x) -> int:
    from ui.dive.chart import nearest
    return nearest(seq, x)
