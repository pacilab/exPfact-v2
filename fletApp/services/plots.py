"""
Matplotlib figures for the Flet GUI, rendered to PNG bytes.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Theme-aware (light/dark) figures used by the data overview and result
    panels: uptake curves, coverage/redundancy map, uptake heatmap, a
    single-peptide detail plot and the MD ln(P) profile. Every function returns PNG bytes for an ft.Image.
"""

from __future__ import annotations

import functools
import io
import threading
from typing import Dict, List, Optional, Sequence

import matplotlib
import numpy as np
from matplotlib import cm as mcm
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.colors import Normalize
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle  # noqa: E402
from matplotlib.ticker import MaxNLocator  # noqa: E402

from services import palettes  # noqa: E402



def _hl(dark: bool) -> str:
    """Highlight colour (selected peptide) of the palette chosen in Settings."""
    return palettes.current().warm["dark" if dark else "light"]
#: Matplotlib's rcParams are process-global. Every figure, here and in DIVE's
#: charts (ui/dive/chart.py), is built under this lock and inside an
#: rc_context, so one figure's style never leaks into another being drawn.
MPL_LOCK = threading.RLock()
_LOCK = MPL_LOCK


def _serial(fn):
    """Render one figure at a time, restoring the global rcParams afterwards."""
    @functools.wraps(fn)
    def wrapper(*a, **kw):
        with MPL_LOCK, matplotlib.rc_context():
            return fn(*a, **kw)
    return wrapper


def _cmap(name: str):
    return matplotlib.colormaps[name]


def _style(dark: bool) -> Dict[str, str]:
    if dark:
        return {"fg": "#E3E6EC", "muted": "#9AA3B2", "grid": "#3A4150",
                "missing": "#4A505C", "gap": "#7A2E2E", "bar": palettes.current().accent["dark"]}
    return {"fg": "#1F2430", "muted": "#5F6B7A", "grid": "#DCE1E8",
            "missing": "#C9CED6", "gap": "#F6D3D3", "bar": palettes.current().accent["light"]}


def _fig(w: float, h: float, dark: bool, **kw):
    st = _style(dark)
    matplotlib.rcParams.update({
        "font.size": 12, "axes.titlesize": 13, "axes.labelsize": 12, "legend.fontsize": 11,
        "axes.edgecolor": st["grid"], "axes.labelcolor": st["fg"],
        "xtick.color": st["muted"], "ytick.color": st["muted"],
        "text.color": st["fg"], "axes.titlecolor": st["fg"],
        "legend.frameon": False, "font.family": "DejaVu Sans",
    })
    fig = Figure(figsize=(w, h))
    FigureCanvasAgg(fig)
    axes = fig.subplots(**kw)
    fig.patch.set_alpha(0.0)
    for ax in np.atleast_1d(axes).ravel():
        ax.set_facecolor("none")
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    return fig, axes, st


def _png(fig, dpi: int = 120) -> bytes:
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=dpi, transparent=True, bbox_inches="tight")
    return buf.getvalue()


def _uptake_label(ds) -> str:
    return "D uptake (Da)" if ds.uptake_unit == "Da" else "D uptake (fraction)"


def _time_label(ds) -> str:
    return f"Labeling time ({ds.time_unit})"


# ── data overview ───────────────────────────────────────────────────────────

@_serial
def uptake_curves(ds, selected: Optional[int], logx: bool, dark: bool,
                  excluded: Sequence[int] = ()) -> bytes:
    fig, ax, st = _fig(8.6, 4.4, dark)
    t = np.asarray(ds.times, dtype=float)
    keep = t > 0 if logx else np.ones_like(t, dtype=bool)
    mids = ds.assignments[:, 1:3].mean(axis=1)
    norm = Normalize(mids.min(), mids.max() if mids.max() > mids.min() else mids.min() + 1)
    cmap = _cmap(palettes.current().uptake)
    excluded_set = {int(i) for i in excluded}
    for i in range(ds.n_peptides):
        if i == selected:
            continue
        y = ds.dexp[i, keep]
        is_ex = (i + 1) in excluded_set
        ax.plot(t[keep], y, "-", lw=0.9, alpha=0.18 if is_ex else 0.55,
                color=st["muted"] if is_ex else cmap(norm(mids[i])),
                marker="o", ms=2.2)
    if selected is not None and 0 <= selected < ds.n_peptides:
        ax.plot(t[keep], ds.dexp[selected, keep], "-o", lw=2.6, ms=5, color=_hl(dark),
                zorder=5, label=_pep_label(ds, selected))
        ax.legend(loc="upper left", fontsize=11)
    if logx:
        ax.set_xscale("log")
    ax.set_xlabel(_time_label(ds))
    ax.set_ylabel(_uptake_label(ds))
    ax.grid(True, color=st["grid"], lw=0.6)
    sm = mcm.ScalarMappable(norm=norm, cmap=cmap)
    cb = fig.colorbar(sm, ax=ax, pad=0.015, fraction=0.035)
    cb.set_label("Peptide midpoint (residue)", color=st["muted"])
    cb.outline.set_visible(False)
    cb.ax.tick_params(colors=st["muted"])
    return _png(fig)


def _pack_rows(starts: np.ndarray, ends: np.ndarray) -> List[int]:
    """Greedy interval packing: row index for each peptide."""
    order = np.lexsort((ends, starts))
    row_end: List[int] = []
    rows = [0] * len(starts)
    for i in order:
        for r, last in enumerate(row_end):
            if starts[i] > last + 1:
                rows[i] = r
                row_end[r] = ends[i]
                break
        else:
            rows[i] = len(row_end)
            row_end.append(ends[i])
    return rows


@_serial
def coverage_map(ds, summary, t_index: int, selected: Optional[int], dark: bool,
                 excluded: Sequence[int] = ()) -> bytes:
    starts = ds.assignments[:, 1].astype(int)
    ends = ds.assignments[:, 2].astype(int)
    rows = _pack_rows(starts, ends)
    n_rows = max(rows) + 1 if rows else 1
    h = min(7.5, 2.0 + 0.16 * n_rows)
    fig, (ax_r, ax), st = _fig(8.6, h, dark, nrows=2, sharex=True,
                               gridspec_kw={"height_ratios": [1, 3.2], "hspace": 0.06})
    seq_len = summary.seq_len
    x = np.arange(1, seq_len + 1)
    ax_r.bar(x, summary.redundancy, width=1.0, color=st["bar"], alpha=0.85, lw=0)
    ax_r.set_ylabel("Redund.")
    ax_r.yaxis.set_major_locator(MaxNLocator(integer=True, nbins=3))
    ax_r.grid(True, axis="y", color=st["grid"], lw=0.6)
    for a, b in summary.gaps:
        for axx in (ax_r, ax):
            axx.axvspan(a - 0.5, b + 0.5, color=st["gap"], alpha=0.55, lw=0, zorder=0)

    vals = ds.dexp[:, t_index] if ds.n_times else np.full(ds.n_peptides, np.nan)
    finite = ds.dexp[np.isfinite(ds.dexp)]
    vmax = 1.0 if ds.uptake_unit == "fraction" else (float(finite.max()) if finite.size else 1.0)
    norm = Normalize(0.0, vmax)
    cmap = _cmap("magma_r" if not dark else "magma")
    excluded_set = {int(i) for i in excluded}
    for i, (s, e, r) in enumerate(zip(starts, ends, rows)):
        v = vals[i]
        face = st["missing"] if not np.isfinite(v) else cmap(norm(v))
        is_ex = (i + 1) in excluded_set
        ax.add_patch(Rectangle((s - 0.5, r + 0.1), e - s + 1, 0.8, facecolor=face,
                               edgecolor=st["grid"], lw=0.4, alpha=0.25 if is_ex else 1.0,
                               hatch="///" if is_ex else None))
    if selected is not None and 0 <= selected < ds.n_peptides:
        s, e, r = starts[selected], ends[selected], rows[selected]
        ax.add_patch(Rectangle((s - 0.5, r + 0.05), e - s + 1, 0.9, fill=False,
                               edgecolor=_hl(dark), lw=2.2, zorder=6))
    ax.set_xlim(0.5, seq_len + 0.5)
    ax.set_ylim(n_rows + 0.1, -0.1)
    ax.set_yticks([])
    ax.set_xlabel("Residue")
    ax.xaxis.set_major_locator(MaxNLocator(integer=True, nbins=14))
    sm = mcm.ScalarMappable(norm=norm, cmap=cmap)
    cb = fig.colorbar(sm, ax=[ax_r, ax], pad=0.015, fraction=0.035)
    t_val = ds.times[t_index] if ds.n_times else 0
    cb.set_label(f"{_uptake_label(ds)} at t = {t_val:.3g} {ds.time_unit}", color=st["muted"])
    cb.outline.set_visible(False)
    cb.ax.tick_params(colors=st["muted"])
    return _png(fig)


@_serial
def uptake_heatmap(ds, dark: bool, selected: Optional[int] = None) -> bytes:
    order = np.lexsort((ds.assignments[:, 2], ds.assignments[:, 1]))
    data = ds.dexp[order]
    h = min(8.0, 1.6 + 0.09 * ds.n_peptides)
    fig, ax, st = _fig(8.6, h, dark)
    cmap = _cmap("magma_r" if not dark else "magma").copy()
    cmap.set_bad(st["missing"])
    vmax = 1.0 if ds.uptake_unit == "fraction" else None
    im = ax.imshow(np.ma.masked_invalid(data), aspect="auto", cmap=cmap, vmin=0, vmax=vmax,
                   interpolation="nearest")
    ax.set_xticks(range(ds.n_times))
    ax.set_xticklabels([f"{t:.3g}" for t in ds.times], rotation=45, ha="right")
    ax.set_xlabel(_time_label(ds))
    if ds.n_peptides <= 45:
        ax.set_yticks(range(ds.n_peptides))
        ax.set_yticklabels([f"{int(s)}–{int(e)}" for _, s, e in ds.assignments[order]], fontsize=9.5)
    else:
        ax.set_ylabel("Peptides (sorted by start residue)")
        ax.set_yticks([])
    if selected is not None and 0 <= selected < ds.n_peptides:
        row = int(np.where(order == selected)[0][0])
        ax.add_patch(Rectangle((-0.5, row - 0.5), ds.n_times, 1, fill=False,
                               edgecolor=_hl(dark), lw=2))
    for side in ("left", "bottom"):
        ax.spines[side].set_visible(False)
    cb = fig.colorbar(im, ax=ax, pad=0.015, fraction=0.035)
    cb.set_label(_uptake_label(ds), color=st["muted"])
    cb.outline.set_visible(False)
    cb.ax.tick_params(colors=st["muted"])
    return _png(fig)


@_serial
def peptide_detail(ds, i: int, logx: bool, dark: bool) -> bytes:
    fig, ax, st = _fig(4.6, 2.9, dark)
    t = np.asarray(ds.times, dtype=float)
    keep = t > 0 if logx else np.ones_like(t, dtype=bool)
    y = ds.dexp[i, keep]
    ax.plot(t[keep], y, "-o", color=_hl(dark), lw=2, ms=5)
    miss = keep & ~np.isfinite(ds.dexp[i])
    for tm in t[miss]:
        ax.axvline(tm, color=st["muted"], ls=":", lw=1)
    if logx:
        ax.set_xscale("log")
    if ds.uptake_unit == "fraction":
        ax.set_ylim(-0.03, 1.05)
    ax.set_xlabel(_time_label(ds))
    ax.set_ylabel(_uptake_label(ds))
    ax.grid(True, color=st["grid"], lw=0.6)
    return _png(fig, dpi=130)


def _pep_label(ds, i: int) -> str:
    _, s, e = ds.assignments[i]
    seq = ds.peptide_seq(i)
    return f"#{i + 1}  {int(s)}–{int(e)}" + (f"  {seq}" if seq and len(seq) <= 24 else "")


# ── MD → Pfact ──────────────────────────────────────────────────────────────

@_serial
def md_profile(data: dict, dark: bool) -> bytes:
    fig, ax, st = _fig(8.6, 3.8, dark)
    chains = data.get("chains") or [""] * len(data["residues"])
    # PDB residue numbers for one chain; row positions when several chains are stacked
    res = (np.asarray(data["residues"]) if len(set(chains)) <= 1
           else np.arange(1, len(data["residues"]) + 1))
    avg = np.asarray(data["p_avg"], dtype=float)
    std = np.asarray(data["p_std"], dtype=float)
    avg = np.where(avg < 0, np.nan, avg)   # -1 marks non-exchangeable residues: leave a gap
    ax.fill_between(res, avg - std, avg + std, color=st["bar"], alpha=0.18, lw=0)
    ax.plot(res, avg, "-o", color=st["bar"], ms=3, lw=1.4)
    ax.set_title(f"Protection factors from {data.get('dcd_filename', 'trajectory')}")
    ax.set_xlabel("Residue" if len(set(chains)) <= 1 else "Residue (chains in order)")
    ax.set_ylabel("⟨ln P⟩")
    ax.set_ylim(-1, 21)
    ax.xaxis.set_major_locator(MaxNLocator(integer=True))
    ax.grid(True, color=st["grid"], lw=0.6)
    return _png(fig)
