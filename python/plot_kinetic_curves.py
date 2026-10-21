#!/usr/bin/env python3
"""
ExPfact Kinetic Curves Plotter

Plot the predicted deuterium-uptake kinetic curves for every peptide by
evaluating the forward model over a dense, user-defined log-spaced time grid.
Unlike compare_results.py — which plots predicted vs measured at the few
experimental time points — this script shows the full continuous kinetic
trajectory implied by the optimised ln(P) values.

Inputs  : .pfact  (optimised ln(P) values, one per residue)
          .seq    (plain-text amino acid sequence)
          .ass    (peptide assignments: id  start  end  [sequence])
          temperature, pH, kint_reference  (same values used in the exPfact run)
Optional: .dexp or DynamX CSV  (experimental data overlaid as dots)

Output  : one multi-page PDF per .pfact file, 25 peptides per page (5 × 5),
          300 DPI, same layout as compare_results.py.

Usage examples
--------------
# Minimal — just the smooth curve:
    python plot_kinetic_curves.py \\
        --pfact  results/average.pfact \\
        --seq    protein.seq \\
        --assignments protein.ass \\
        --temperature 293.15 --pH 7.0

# Custom time range and experimental overlay via DynamX:
    python plot_kinetic_curves.py \\
        --pfact  run1/average.pfact run2/average.pfact \\
        --labels "Run 1" "Run 2" \\
        --seq    protein.seq \\
        --assignments protein.ass \\
        --temperature 303.15 --pH 7.4 \\
        --t_min 0.001 --t_max 50000 --t_units hr \\
        --dynamx data.csv --state "WT" --dynamx_time_unit min

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.
"""

import argparse
import math
import logging
import sys
from pathlib import Path
from typing import List, Optional, Tuple

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

# ── make sibling modules importable when run as a script ─────────────────────
_HERE = Path(__file__).resolve().parent
if str(_HERE) not in sys.path:
    sys.path.insert(0, str(_HERE))

from read import read_pfact, read_seq, read_dexp, read_dynamix, read_fitting_settings
from validation import validate_assignments
from kint import calculate_kint_for_sequence
from kback import build_kback_matrix

logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
logger = logging.getLogger(__name__)

# kint is always stored in hr⁻¹; multiply display-unit time by this to get hours
_TO_HOURS: dict = {"sec": 1.0 / 3600.0, "min": 1.0 / 60.0, "hr": 1.0}


# ──────────────────────────────────────────────────────────────────────────────
# I/O helpers
# ──────────────────────────────────────────────────────────────────────────────

def read_assignments_with_info(
    ass_file: Path,
) -> Tuple[np.ndarray, List[Tuple[int, int, int, str]]]:
    """
    Read a .ass file and return:
      - int64 assignment matrix  [[id, start, end], ...]  for calculate_dpred
      - list of (id, start, end, sequence) tuples for plot titles
    """
    rows: List[List[int]] = []
    info: List[Tuple[int, int, int, str]] = []
    with open(ass_file) as fh:
        for line in fh:
            parts = line.strip().split()
            if len(parts) < 3:
                continue
            pep_id = int(float(parts[0]))
            start  = int(float(parts[1]))
            end    = int(float(parts[2]))
            seq    = parts[3] if len(parts) >= 4 else ""
            rows.append([pep_id, start, end])
            info.append((pep_id, start, end, seq))
    return np.array(rows, dtype=np.int64), info


# ──────────────────────────────────────────────────────────────────────────────
# Forward model
# ──────────────────────────────────────────────────────────────────────────────

def _compute_curves_python(
    lnP: np.ndarray,
    kint: np.ndarray,
    assignments: np.ndarray,
    t_hours: np.ndarray,
    n_term_exclude: int = 1,
) -> np.ndarray:
    """
    Pure-Python fallback for compute_curves — correct but slower. Returns
    absolute uptake in Da, like the compiled kernel:

    D_j(t) = N_ex - Σ_i exp(-r_i · t)
    r_i    = kint[i] / (exp(lnP[i]) + 1)        (–1 → non-exchangeable)
    """
    # Build per-residue rates; mark prolines / non-covered residues as –1
    non_exc = (kint == -1) | (lnP == -1)
    safe_lnP = np.where(non_exc, 0.0, lnP)
    rates = np.where(non_exc, -1.0, kint / (np.exp(safe_lnP) + 1.0))

    n_pep  = assignments.shape[0]
    curves = np.zeros((n_pep, len(t_hours)))

    for i in range(n_pep):
        start = assignments[i, 1]
        end   = assignments[i, 2]
        exc   = [j for j in range(start + n_term_exclude - 1, end) if rates[j] >= 0]
        n_ex  = len(exc)
        if n_ex == 0:
            continue
        r = rates[np.array(exc)]                    # (n_ex,)
        # vectorised: exp(–r · t) for all residues × all times
        decay = np.exp(-np.outer(r, t_hours))       # (n_ex, n_time)
        curves[i] = n_ex - decay.sum(axis=0)

    return curves


def compute_n_ex_per_peptide(
    lnP: np.ndarray,
    kint: np.ndarray,
    assignments: np.ndarray,
    n_term_exclude: int = 1,
) -> np.ndarray:
    """Return number of exchangeable amides (N_ex) for each peptide."""
    non_exc = (kint == -1) | (lnP == -1)
    n_pep = assignments.shape[0]
    n_ex_arr = np.zeros(n_pep, dtype=np.float64)
    for i in range(n_pep):
        start = assignments[i, 1]
        end   = assignments[i, 2]
        n_ex_arr[i] = sum(
            1 for j in range(start + n_term_exclude - 1, end) if not non_exc[j]
        )
    return n_ex_arr


def compute_maxd_bx(
    kback: np.ndarray,
    tau: np.ndarray,
    assignments: np.ndarray,
    n_term_exclude: int = 1,
) -> np.ndarray:
    """
    Theoretical MaxD per peptide under bx correction:
        MaxD_j = Σ_i  exp(-kback[j,i] · τ_j)    (sum over exchangeable residues)
    """
    n_pep = assignments.shape[0]
    maxd  = np.zeros(n_pep, dtype=np.float64)
    for i in range(n_pep):
        start = assignments[i, 1]
        end   = assignments[i, 2]
        tau_i = tau[i]
        for j in range(start + n_term_exclude - 1, end):
            kb = kback[i, j]
            if kb >= 0:
                maxd[i] += np.exp(-kb * tau_i)
    return maxd


def compute_curves(
    lnP: np.ndarray,
    kint: np.ndarray,
    assignments: np.ndarray,
    t_hours: np.ndarray,
    n_term_exclude: int = 1,
) -> np.ndarray:
    """
    Evaluate D(t) for every peptide at every time point in t_hours.

    Tries the compiled Cython extension first; falls back to pure Python.
    Returns float64 array of shape [n_peptides × n_timepoints], absolute uptake in Da.
    """
    try:
        from calc_dpred import calculate_dpred
        return calculate_dpred(
            lnP.astype(np.float64),
            t_hours.astype(np.float64),
            kint.astype(np.float64),
            assignments.astype(np.int64),
            n_term_exclude,
        )
    except ImportError:
        logger.warning(
            "calc_dpred Cython extension not found — using pure-Python fallback (slower)."
        )
        return _compute_curves_python(lnP, kint, assignments, t_hours, n_term_exclude)


# ──────────────────────────────────────────────────────────────────────────────
# Back-exchange corrected forward model  (Eq. 7, exPfact 2.0)
# ──────────────────────────────────────────────────────────────────────────────

def read_tau(tau_file: Path) -> np.ndarray:
    """Read a .tau file (one tau per line, or 'idx tau' per line)."""
    vals: List[float] = []
    with open(tau_file) as fh:
        for raw in fh:
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            vals.append(float(parts[1] if len(parts) > 1 else parts[0]))
    return np.asarray(vals, dtype=np.float64)


# ──────────────────────────────────────────────────────────────────────────────
# Folder-based helpers  (mirrors compare_results.py logic)
# ──────────────────────────────────────────────────────────────────────────────

def _read_all_sp(sp_file: Path) -> Tuple[np.ndarray, np.ndarray]:
    """Read all.sp — first row is the best solution."""
    solutions = []
    with open(sp_file) as fh:
        for line in fh:
            parts = line.strip().split()
            if parts:
                solutions.append([float(v) for v in parts])
    arr = np.array(solutions, dtype=np.float64)
    return arr[0], arr


def _read_average_pfact(pfact_file: Path) -> np.ndarray:
    """Read average.pfact — returns the mean ln(P) array."""
    vals = []
    with open(pfact_file) as fh:
        for line in fh:
            parts = line.strip().split()
            if len(parts) >= 2:
                vals.append(float(parts[1]))
    return np.array(vals, dtype=np.float64)


def _read_bx_pct(folder: Path) -> Optional[np.ndarray]:
    """Read D_max_Da column from the *.bx_pct.csv file in a result folder."""
    for csv_file in sorted(folder.glob("*.bx_pct.csv")):
        import csv as _csv
        maxd = []
        with open(csv_file) as fh:
            reader = _csv.DictReader(fh)
            for row in reader:
                maxd.append(float(row["D_max_Da"]))
        return np.array(maxd, dtype=np.float64)
    return None


def _load_folder_dynamix_maxd(folder: Path, folder_label: str) -> Optional[np.ndarray]:
    """
    For a non-BX folder fitted from a DynamX file with norm_method 1 or 2,
    recover the exact per-peptide empirical ceiling (fd - control, or
    d2o_perc-scaled MaxUptake) that was used to build the fractional dexp fed
    to the optimizer. This is the correct de-normalization factor for --raw
    display — unlike the theoretical N_ex amide count, it already accounts
    for back-exchange loss.
    """
    settings_files = sorted(folder.glob("*_settings.txt"))
    if not settings_files:
        return None
    cfg = read_fitting_settings(settings_files[0])
    dynamix_file = cfg.get("dynamix_file")
    norm_method = cfg.get("dynamix_norm_method")
    if not dynamix_file or norm_method not in ("1", "2"):
        return None

    csv_path = Path(dynamix_file)
    if not csv_path.exists():
        for candidate in (folder / csv_path.name, Path(cfg.get("base") or ".") / dynamix_file):
            if candidate.exists():
                csv_path = candidate
                break
        else:
            logger.warning(
                f"  [{folder_label}] DynamX source '{dynamix_file}' not found — "
                f"falling back to theoretical N_ex for --raw de-normalization."
            )
            return None

    _, _, _, max_uptake = read_dynamix(
        csv_path, cfg.get("dynamix_state"), norm_method,
        cfg.get("dynamix_d2o_perc"), cfg.get("dynamix_input_time_unit") or "min", "hr",
    )
    logger.info(
        f"  [{folder_label}] Recovered empirical MaxD (norm_method={norm_method}) "
        f"from {csv_path.name} for accurate --raw de-normalization."
    )
    return max_uptake


def _best_run_prefix(folder: Path) -> Optional[str]:
    """Return the stem of the best run from diff.list (e.g. 'bx_joint_drop_last46')."""
    diff_list = folder / "diff.list"
    if not diff_list.exists():
        return None
    with open(diff_list) as fh:
        for line in fh:
            parts = line.strip().split()
            if parts:
                # first field is e.g. "bx_joint_drop_last46.diff"
                return Path(parts[0]).stem
    return None


def _load_tau(folder: Path, folder_label: str) -> Optional[np.ndarray]:
    """
    Load the best available tau for a folder.

    Priority:
      1. Best run's per-run .tau (e.g. <prefix>.tau from diff.list rank-1)
         — written by exPfact in joint mode since the fix.
      2. Global .tau (shared across all reps; correct for maxd mode, or
         joint runs produced before the per-run fix).
      3. None — non-bx run.
    """
    # Try per-run tau for the best run first
    prefix = _best_run_prefix(folder)
    if prefix:
        per_run_tau = folder / f"{prefix}.tau"
        if per_run_tau.exists():
            logger.info(f"  [{folder_label}] tau: {per_run_tau.name} (best-run, joint mode)")
            return read_tau(per_run_tau)

    # Fall back to the global .tau (maxd mode, or old joint runs)
    tau_files = sorted(folder.glob("*.tau"))
    # Exclude any per-run tau files (those share the stem with a .pfact file)
    pfact_stems = {p.stem for p in folder.glob("*.pfact")}
    global_tau_files = [f for f in tau_files if f.stem not in pfact_stems]
    if global_tau_files:
        logger.info(f"  [{folder_label}] tau: {global_tau_files[0].name} (global)")
        return read_tau(global_tau_files[0])

    logger.info(f"  [{folder_label}] no .tau file found — using non-bx forward model")
    return None


def load_from_folder(
    folder: Path,
    compare_mode: str,
    folder_label: str,
) -> List[Tuple[np.ndarray, Optional[np.ndarray], Optional[np.ndarray], str]]:
    """
    Auto-detect pfact(s), tau, and MaxD from a result folder.

    Returns a list of (lnP, tau_or_None, maxd_or_None, label) tuples.

    File detection:
      best lnP  : first row of all.sp
      average lnP: average.pfact
      tau (best): best run's per-run .tau if present (joint mode), else global .tau (maxd mode)
      tau (avg) : global .tau
      maxd      : D_max_Da column from *.bx_pct.csv (None if absent / non-bx run)
    """
    results: List[Tuple[np.ndarray, Optional[np.ndarray], Optional[np.ndarray], str]] = []

    # ── global tau (used for average, and as fallback) ────────────────────────
    tau_files = sorted(folder.glob("*.tau"))
    pfact_stems = {p.stem for p in folder.glob("*.pfact")}
    global_tau_files = [f for f in tau_files if f.stem not in pfact_stems]
    global_tau: Optional[np.ndarray] = (
        read_tau(global_tau_files[0]) if global_tau_files else None
    )

    # ── MaxD from bx_pct.csv (same for all entries in this folder) ───────────
    folder_maxd: Optional[np.ndarray] = _read_bx_pct(folder)
    if folder_maxd is not None:
        logger.info(f"  [{folder_label}] MaxD loaded from bx_pct.csv ({len(folder_maxd)} peptides)")
    else:
        # Non-BX folder: recover the empirical DynamX MaxD (norm_method 1/2)
        # if this folder's fit used one, for correct --raw de-normalization.
        folder_maxd = _load_folder_dynamix_maxd(folder, folder_label)

    # ── best run ──────────────────────────────────────────────────────────────
    if compare_mode in ("best", "both"):
        all_sp = folder / "all.sp"
        if all_sp.exists():
            best_lnP, _ = _read_all_sp(all_sp)
            best_tau = _load_tau(folder, folder_label)
            results.append((best_lnP.astype(np.float64), best_tau, folder_maxd,
                            f"{folder_label} (best)"))
            logger.info(f"  [{folder_label}] best lnP loaded from all.sp")
        else:
            logger.warning(f"  [{folder_label}] all.sp not found — skipping 'best' entry")

    # ── average ───────────────────────────────────────────────────────────────
    if compare_mode in ("average", "both"):
        avg_pfact = folder / "average.pfact"
        if avg_pfact.exists():
            avg_lnP = _read_average_pfact(avg_pfact)
            if global_tau is not None:
                logger.info(f"  [{folder_label}] tau for average: {global_tau_files[0].name}")
            results.append((avg_lnP.astype(np.float64), global_tau, folder_maxd,
                            f"{folder_label} (average)"))
            logger.info(f"  [{folder_label}] average lnP loaded from average.pfact")
        else:
            logger.warning(f"  [{folder_label}] average.pfact not found — skipping 'average' entry")

    return results


def _compute_curves_bx_python(
    lnP: np.ndarray,
    kint: np.ndarray,
    kback: np.ndarray,
    tau: np.ndarray,
    assignments: np.ndarray,
    t_hours: np.ndarray,
    n_term_exclude: int = 1,
) -> np.ndarray:
    """
    Pure-Python implementation of the bx-corrected forward model (Eq. 7).

    D̂_j(t) = Σ_i  (1 - exp(-r_i · t))  ×  exp(-kback[j,i] · τ_j)

    Returns absolute uptake in Da, shape [n_peptides × n_timepoints].
    """
    non_exc  = (kint == -1) | (lnP == -1)
    safe_lnP = np.where(non_exc, 0.0, lnP)
    rates    = np.where(non_exc, -1.0, kint / (np.exp(safe_lnP) + 1.0))

    n_pep  = assignments.shape[0]
    curves = np.zeros((n_pep, len(t_hours)))

    for i in range(n_pep):
        start = assignments[i, 1]
        end   = assignments[i, 2]
        tau_i = tau[i]
        for j in range(start + n_term_exclude - 1, end):
            r  = rates[j]
            kb = kback[i, j]
            if r < 0 or kb < 0:
                continue
            bx_survival = np.exp(-kb * tau_i)
            curves[i]  += (1.0 - np.exp(-r * t_hours)) * bx_survival

    return curves


def compute_curves_bx(
    lnP: np.ndarray,
    kint: np.ndarray,
    kback: np.ndarray,
    tau: np.ndarray,
    assignments: np.ndarray,
    t_hours: np.ndarray,
    n_term_exclude: int = 1,
) -> np.ndarray:
    """
    Bx-corrected D̂(t) per peptide (absolute Da).

    Tries the Cython extension first; falls back to pure Python.
    """
    try:
        from calc_dpred import calculate_dpred_bx
        return calculate_dpred_bx(
            lnP.astype(np.float64),
            tau.astype(np.float64),
            t_hours.astype(np.float64),
            kint.astype(np.float64),
            kback.astype(np.float64),
            assignments.astype(np.int64),
            n_term_exclude,
        )
    except ImportError:
        logger.warning(
            "calc_dpred Cython extension not found — using pure-Python bx fallback (slower)."
        )
        return _compute_curves_bx_python(
            lnP, kint, kback, tau, assignments, t_hours, n_term_exclude
        )


# ──────────────────────────────────────────────────────────────────────────────
# Plotting
# ──────────────────────────────────────────────────────────────────────────────

def _safe_filename(label: str) -> str:
    return label.replace(" ", "_").replace("/", "-").replace("\\", "-")


def _get_colors(n: int) -> list:
    cmap = plt.colormaps.get_cmap("tab10")
    return [cmap(i % 10) for i in range(n)]


def plot_kinetic_curves(
    curves: np.ndarray,
    t_display: np.ndarray,
    t_units: str,
    output_prefix: str,
    label: str,
    peptide_info: Optional[List[Tuple[int, int, int, str]]] = None,
    dexp: Optional[np.ndarray] = None,
    dexp_times: Optional[np.ndarray] = None,
    raw: bool = False,
    maxd: Optional[np.ndarray] = None,
    show_maxd: bool = False,
    n_ex: Optional[np.ndarray] = None,
    show_theoretical_max: bool = False,
) -> None:
    """
    Write a multi-page PDF of per-peptide kinetic D-uptake curves.

    Layout: 5 columns × 5 rows = 25 peptides per page (matches compare_results.py).
    Each sub-plot shows the smooth forward-model curve on a log time axis.
    If dexp/dexp_times are supplied, experimental points are overlaid as black
    circles so the user can see where the measured data sits on the full curve.

    Parameters
    ----------
    curves       : [n_peptides × n_timepoints] D-uptake (fractional 0–1 or Da if raw=True)
    t_display    : time grid in display units (used for x-axis)
    t_units      : axis label string, e.g. "hr"
    output_prefix: prefix for the output filename
    label        : dataset label (used in the title and filename)
    peptide_info : optional list of (id, start, end, sequence) per peptide
    dexp         : optional [n_peptides × n_exp_times] experimental uptake
    dexp_times   : optional 1-D array of experimental time points (display units)
    raw          : if True, y-axis is absolute D-uptake in Da; else fractional 0–1
    """
    n_peptides     = curves.shape[0]
    n_cols         = 5
    rows_per_page  = 5
    plots_per_page = n_cols * rows_per_page
    n_pages        = math.ceil(n_peptides / plots_per_page)

    output_file = f"{output_prefix}_kinetic_curves_{_safe_filename(label)}.pdf"

    with PdfPages(output_file) as pdf:
        for page in range(n_pages):
            start_pep = page * plots_per_page
            end_pep   = min(start_pep + plots_per_page, n_peptides)
            n_this    = end_pep - start_pep

            fig, axes = plt.subplots(rows_per_page, n_cols,
                                     figsize=(25, 5 * rows_per_page))
            if rows_per_page == 1:
                axes = axes.reshape(1, -1)
            axes_flat = axes.flatten()

            for idx, pep_idx in enumerate(range(start_pep, end_pep)):
                ax = axes_flat[idx]

                # ── smooth kinetic curve ──────────────────────────────────
                ax.plot(t_display, curves[pep_idx], "b-", lw=2,
                        label=label, alpha=0.9)

                # ── experimental overlay (optional) ───────────────────────
                if dexp is not None and dexp_times is not None and pep_idx < dexp.shape[0]:
                    valid = ~np.isnan(dexp[pep_idx])
                    if valid.any():
                        ax.plot(
                            dexp_times[valid], dexp[pep_idx][valid],
                            "ko", markersize=7, label="Dexp", alpha=0.85, zorder=5,
                        )

                # ── MaxD horizontal line (optional) ───────────────────────
                if show_maxd and maxd is not None and pep_idx < len(maxd):
                    ax.axhline(maxd[pep_idx], color="gray", linestyle="--", lw=1.2,
                               alpha=0.8, label=f"MaxD ({maxd[pep_idx]:.2f} Da)", zorder=4)

                # ── theoretical maximum deuteration (N_ex) ────────────────
                if show_theoretical_max and n_ex is not None and pep_idx < len(n_ex):
                    ax.axhline(n_ex[pep_idx], color="purple", linestyle=":", lw=1.2,
                               alpha=0.8,
                               label=f"Theoretical max ({n_ex[pep_idx]:.0f} Da)", zorder=4)

                # ── subplot title ─────────────────────────────────────────
                if peptide_info and pep_idx < len(peptide_info):
                    pep_id, start, end, seq = peptide_info[pep_idx]
                    seq_part = f": {seq}" if seq else ""
                    title = f"Peptide {pep_idx + 1} ({start}–{end}){seq_part}"
                else:
                    title = f"Peptide {pep_idx + 1}"

                ax.set_title(title, fontsize=9, fontweight="bold")
                ax.set_xlabel(f"Time ({t_units})", fontsize=10)
                ax.set_ylabel("D-Uptake (Da)" if raw else "Fractional D-Uptake", fontsize=10)
                ax.set_xscale("log")
                if not raw:
                    ax.set_ylim(-0.05, 1.05)
                ax.legend(fontsize=8, loc="best")
                ax.grid(True, alpha=0.3, which="both")
                ax.tick_params(labelsize=9)

            # hide unused subplots but keep grid spacing consistent
            for idx in range(n_this, len(axes_flat)):
                axes_flat[idx].axis("off")

            page_info = f"(Page {page + 1}/{n_pages})" if n_pages > 1 else ""
            plt.suptitle(
                f"{label} — Predicted D-Uptake Kinetic Curves {page_info}",
                fontsize=16, fontweight="bold",
            )
            plt.tight_layout(rect=[0, 0, 1, 0.96])

            pdf.savefig(fig, dpi=300, bbox_inches="tight")
            plt.close(fig)

    logger.info(f"Saved: {output_file}  ({n_peptides} peptides, {n_pages} page(s))")


def plot_kinetic_curves_together(
    all_curves: List[np.ndarray],
    labels: List[str],
    t_display: np.ndarray,
    t_units: str,
    output_prefix: str,
    peptide_info: Optional[List[Tuple[int, int, int, str]]] = None,
    dexp: Optional[np.ndarray] = None,
    dexp_times: Optional[np.ndarray] = None,
    raw: bool = False,
    all_maxd: Optional[List[Optional[np.ndarray]]] = None,
    shared_maxd: Optional[np.ndarray] = None,
    show_maxd: bool = False,
    n_ex: Optional[np.ndarray] = None,
    show_theoretical_max: bool = False,
) -> None:
    """
    Write a single multi-page PDF with all pfact files overlaid on each peptide subplot.

    Each sub-plot shows one curve per pfact file in a distinct color, making it
    easy to compare kinetic trajectories across runs, conditions, or mutants.
    Experimental data (if supplied) is shown as black circles on every subplot.

    Parameters
    ----------
    all_curves   : list of [n_peptides × n_timepoints] arrays, one per pfact file
    labels       : display label for each pfact file
    t_display    : time grid in display units
    t_units      : axis label string
    output_prefix: prefix for the output filename
    peptide_info : optional list of (id, start, end, sequence) per peptide
    dexp         : optional [n_peptides × n_exp_times] experimental uptake
    dexp_times   : optional 1-D array of experimental time points (display units)
    raw          : if True, y-axis is absolute D-uptake in Da; else fractional 0–1
    shared_maxd  : single MaxD array shared across all folders (e.g. last exp. timepoint);
                   if given, draws one gray dashed line per peptide instead of per-folder lines
    """
    n_peptides     = all_curves[0].shape[0]
    n_cols         = 5
    rows_per_page  = 5
    plots_per_page = n_cols * rows_per_page
    n_pages        = math.ceil(n_peptides / plots_per_page)
    colors         = _get_colors(len(all_curves))

    output_file = f"{output_prefix}_kinetic_curves_together.pdf"

    with PdfPages(output_file) as pdf:
        for page in range(n_pages):
            start_pep = page * plots_per_page
            end_pep   = min(start_pep + plots_per_page, n_peptides)
            n_this    = end_pep - start_pep

            fig, axes = plt.subplots(rows_per_page, n_cols,
                                     figsize=(25, 5 * rows_per_page))
            if rows_per_page == 1:
                axes = axes.reshape(1, -1)
            axes_flat = axes.flatten()

            for idx, pep_idx in enumerate(range(start_pep, end_pep)):
                ax = axes_flat[idx]

                # ── one curve per pfact file ──────────────────────────────
                for ci, (curves, label) in enumerate(zip(all_curves, labels)):
                    ax.plot(t_display, curves[pep_idx], "-", lw=2,
                            color=colors[ci], label=label, alpha=0.9)

                # ── theoretical maximum deuteration (N_ex) ────────────────
                if show_theoretical_max and n_ex is not None and pep_idx < len(n_ex):
                    ax.axhline(n_ex[pep_idx], color="purple", linestyle=":", lw=1.2,
                               alpha=0.8,
                               label=f"Theoretical max ({n_ex[pep_idx]:.0f} Da)", zorder=4)

                # ── MaxD horizontal line ──────────────────────────────────
                if show_maxd:
                    if shared_maxd is not None and pep_idx < len(shared_maxd):
                        # Single shared line (e.g. last experimental timepoint)
                        ax.axhline(shared_maxd[pep_idx], color="gray", linestyle="--",
                                   lw=1.2, alpha=0.8,
                                   label=f"MaxD ({shared_maxd[pep_idx]:.2f} Da)", zorder=4)
                    elif all_maxd is not None:
                        # Per-folder lines (color-coded) when no shared reference
                        for ci, (label, maxd) in enumerate(zip(labels, all_maxd)):
                            if maxd is not None and pep_idx < len(maxd):
                                ax.axhline(maxd[pep_idx], color=colors[ci], linestyle="--",
                                           lw=1.2, alpha=0.6,
                                           label=f"MaxD {label} ({maxd[pep_idx]:.2f} Da)",
                                           zorder=4)

                # ── experimental overlay (optional) ───────────────────────
                if dexp is not None and dexp_times is not None and pep_idx < dexp.shape[0]:
                    valid = ~np.isnan(dexp[pep_idx])
                    if valid.any():
                        ax.plot(
                            dexp_times[valid], dexp[pep_idx][valid],
                            "ko", markersize=7, label="Dexp", alpha=0.85, zorder=5,
                        )

                # ── subplot title ─────────────────────────────────────────
                if peptide_info and pep_idx < len(peptide_info):
                    pep_id, start, end, seq = peptide_info[pep_idx]
                    seq_part = f": {seq}" if seq else ""
                    title = f"Peptide {pep_idx + 1} ({start}–{end}){seq_part}"
                else:
                    title = f"Peptide {pep_idx + 1}"

                ax.set_title(title, fontsize=9, fontweight="bold")
                ax.set_xlabel(f"Time ({t_units})", fontsize=10)
                ax.set_ylabel("D-Uptake (Da)" if raw else "Fractional D-Uptake", fontsize=10)
                ax.set_xscale("log")
                if not raw:
                    ax.set_ylim(-0.05, 1.05)
                ax.legend(fontsize=8, loc="best")
                ax.grid(True, alpha=0.3, which="both")
                ax.tick_params(labelsize=9)

            for idx in range(n_this, len(axes_flat)):
                axes_flat[idx].axis("off")

            page_info = f"(Page {page + 1}/{n_pages})" if n_pages > 1 else ""
            plt.suptitle(
                f"Predicted D-Uptake Kinetic Curves — All Files Together {page_info}",
                fontsize=16, fontweight="bold",
            )
            plt.tight_layout(rect=[0, 0, 1, 0.96])

            pdf.savefig(fig, dpi=300, bbox_inches="tight")
            plt.close(fig)

    logger.info(
        f"Saved: {output_file}  "
        f"({n_peptides} peptides, {n_pages} page(s), {len(all_curves)} files)"
    )


# ──────────────────────────────────────────────────────────────────────────────
# CLI
# ──────────────────────────────────────────────────────────────────────────────

def main() -> None:
    parser = argparse.ArgumentParser(
        description="Plot predicted D-uptake kinetic curves from ExPfact .pfact files.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    req = parser.add_argument_group("required inputs")
    input_ex = req.add_mutually_exclusive_group(required=True)
    input_ex.add_argument(
        "--pfact", nargs="+",
        help=".pfact file(s); one PDF is produced per file (legacy mode)",
    )
    input_ex.add_argument(
        "--folders", nargs="+",
        help="ExPfact result folder(s); auto-detects average.pfact / all.sp and *.tau per folder",
    )
    req.add_argument(
        "--seq", required=True,
        help=".seq file (plain-text amino acid sequence)",
    )
    req.add_argument(
        "--assignments", required=True,
        help=".ass peptide assignment file",
    )

    kint_grp = parser.add_argument_group("kint calculation (same values used in the exPfact run)")
    kint_grp.add_argument("--temperature",      type=float, default=293.15,
                          help="Temperature in Kelvin")
    kint_grp.add_argument("--pH",               type=float, default=7.0,
                          help="pH of the labelling buffer. Used as-is (no D2O/pD correction applied internally) -- if your pH-meter reading needs correction (e.g. pD = pH_read + 0.4), apply it before passing this value.")
    kint_grp.add_argument("--kint_reference",   choices=["PDLA", "3Ala"], default="PDLA",
                          help="Reference model for kint calculation")
    kint_grp.add_argument("--res1",             type=int, default=1,
                          help="1-based index of the first residue in the sequence")

    parser.add_argument(
        "--labels", nargs="+",
        help="Labels for --pfact mode, one per file (default: file stem)",
    )
    parser.add_argument(
        "--folder_labels", nargs="+",
        help="Labels for --folders mode, one per folder (default: folder name)",
    )
    parser.add_argument(
        "--compare_mode", choices=["best", "average", "both"], default="average",
        help="Which pfact to use from each folder: best run (all.sp row 0), "
             "average (average.pfact), or both",
    )

    time_grp = parser.add_argument_group("time grid")
    time_grp.add_argument("--t_min",    type=float, default=0.001,
                          help="Start of the time range")
    time_grp.add_argument("--t_max",    type=float, default=10_000.0,
                          help="End of the time range")
    time_grp.add_argument("--t_units",  choices=["sec", "min", "hr"], default="hr",
                          help="Display unit for the time axis (also applies to t_min/t_max)")
    time_grp.add_argument("--n_points", type=int, default=500,
                          help="Number of log-spaced points in the time grid")

    ov_grp = parser.add_argument_group(
        "experimental overlay (optional; --dexp and --dynamx are mutually exclusive)"
    )
    ov_ex = ov_grp.add_mutually_exclusive_group()
    ov_ex.add_argument(
        "--dexp",
        help=".dexp file for experimental overlay; times assumed to be in --t_units",
    )
    ov_ex.add_argument(
        "--dynamx",
        help="DynamX cluster CSV file for experimental overlay",
    )
    ov_grp.add_argument("--state",    help="DynamX state name (required with --dynamx)")
    ov_grp.add_argument("--norm_method", choices=["1", "2", "3"], default="3",
                        help="DynamX normalisation method")
    ov_grp.add_argument("--d2o_perc", type=float, default=90.0,
                        help="D2O%% used for norm_method 1")
    ov_grp.add_argument(
        "--dynamx_time_unit", choices=["sec", "min", "hr"], default="min",
        help="Time unit inside the DynamX CSV",
    )

    bx_grp = parser.add_argument_group(
        "back-exchange correction (optional; reproduces the bx-corrected .Dpred scale)"
    )
    bx_grp.add_argument(
        "--tau",
        help=".tau file saved by ExPfact during a bx run (per-peptide effective back-exchange times)",
    )
    bx_grp.add_argument("--quench_ph",   type=float, default=2.5,
                        help="Quench pH for kback calculation (default: 2.5)")
    bx_grp.add_argument("--quench_temp", type=float, default=273.15,
                        help="Quench temperature in Kelvin (default: 273.15)")

    parser.add_argument("--plot_together", action="store_true",
                        help="Overlay all pfact files on the same plots (requires 2+ files)")
    parser.add_argument("--raw", action="store_true",
                        help="Plot absolute D-uptake in Da instead of fractional 0–1")
    parser.add_argument("--show_theoretical_max", action="store_true",
                        help="Draw a dotted horizontal line at the theoretical maximum "
                             "deuteration per peptide (N_ex, its count of exchangeable "
                             "amides). The gap between this and the MaxD line is the label "
                             "lost to back-exchange. Raw (Da) display only.")
    parser.add_argument("--show_maxd", action="store_true",
                        help="Draw a dashed horizontal line at the MaxD per peptide. "
                             "In bx folder mode: read from bx_pct.csv. "
                             "In pfact/bx mode: computed from kback+tau. "
                             "In non-bx mode: equals N_ex (raw) or 1.0 (fractional).")
    parser.add_argument("--n_term_exclude", type=int, default=1,
                        help="N-terminal residues to exclude from exchange")
    parser.add_argument("--output", default="kinetic_curves",
                        help="Output filename prefix")

    args = parser.parse_args()

    # ── validate ──────────────────────────────────────────────────────────────
    if args.dynamx and not args.state:
        parser.error("--state is required when --dynamx is used.")
    if args.folders and args.tau:
        parser.error("--tau cannot be used with --folders; tau is auto-detected per folder.")
    if args.folders and args.labels:
        parser.error("Use --folder_labels (not --labels) with --folders.")

    # ── shared inputs ─────────────────────────────────────────────────────────
    logger.info(f"Reading assignments : {args.assignments}")
    assignments, peptide_info = read_assignments_with_info(Path(args.assignments))

    logger.info(f"Reading sequence    : {args.seq}")
    seq  = read_seq(args.seq)
    resn = args.res1 + len(seq) - 1
    # peptide ranges index the rate array directly; reject any outside the sequence
    validate_assignments(np.asarray(assignments), resn, args.n_term_exclude)

    logger.info(
        f"Computing kint  (T={args.temperature} K, pH={args.pH}, "
        f"ref={args.kint_reference}, res1={args.res1}, resn={resn})"
    )
    kint, _ = calculate_kint_for_sequence(
        args.res1, resn, seq, args.temperature, args.pH, reference=args.kint_reference
    )
    kint = kint.astype(np.float64)

    # ── time grid ─────────────────────────────────────────────────────────────
    t_display = np.logspace(np.log10(args.t_min), np.log10(args.t_max), args.n_points)
    t_hours   = t_display * _TO_HOURS[args.t_units]

    # ── experimental overlay ──────────────────────────────────────────────────
    dexp_matrix: Optional[np.ndarray]       = None
    dexp_times_display: Optional[np.ndarray] = None

    if args.dexp:
        logger.info(f"Reading Dexp overlay: {args.dexp}")
        dexp_matrix, dexp_times_raw = read_dexp(args.dexp)
        dexp_times_display = dexp_times_raw

    elif args.dynamx:
        logger.info(f"Reading DynamX overlay: {args.dynamx}")
        dexp_matrix, dexp_times_hr, _, _ = read_dynamix(
            args.dynamx, args.state,
            norm_method=args.norm_method,
            d2o_perc=args.d2o_perc,
            input_time_unit=args.dynamx_time_unit,
            output_time_unit="hr",
        )
        dexp_times_display = dexp_times_hr / _TO_HOURS[args.t_units]

    # ── build (lnP, tau_or_None, maxd_or_None, label) entries ────────────────
    # Each entry drives one curve; tau=None → non-bx forward model.
    entries: List[Tuple[np.ndarray, Optional[np.ndarray], Optional[np.ndarray], str]] = []

    if args.folders:
        folder_paths  = [Path(f) for f in args.folders]
        folder_labels = (args.folder_labels if args.folder_labels
                         else [p.name for p in folder_paths])
        if len(folder_labels) != len(folder_paths):
            parser.error("Number of --folder_labels must match number of --folders.")
        for folder, flabel in zip(folder_paths, folder_labels):
            if not folder.exists():
                logger.warning(f"Folder not found: {folder} — skipping.")
                continue
            logger.info(f"Loading folder: {folder}  [{flabel}]")
            entries.extend(load_from_folder(folder, args.compare_mode, flabel))
    else:
        # legacy --pfact mode
        pfact_files = [Path(p) for p in args.pfact]
        labels = args.labels if args.labels else [p.stem for p in pfact_files]
        if len(labels) != len(pfact_files):
            parser.error("Number of --labels must match number of --pfact files.")

        tau_shared: Optional[np.ndarray] = None
        if args.tau:
            tau_path = Path(args.tau)
            if not tau_path.exists():
                parser.error(f"--tau file not found: {tau_path}")
            tau_shared = read_tau(tau_path)
            logger.info(f"BX mode: tau={tau_path.name}  (quench pH={args.quench_ph}, T={args.quench_temp} K)")

        for pfact_path, label in zip(pfact_files, labels):
            lnP = read_pfact(pfact_path).astype(np.float64)
            entries.append((lnP, tau_shared, None, label))  # maxd computed later

    # ── build kback once if any entry needs bx correction ────────────────────
    any_bx = any(tau is not None for _, tau, _, _ in entries)
    kback: Optional[np.ndarray] = None
    if any_bx:
        logger.info(
            f"Building kback matrix (quench pH={args.quench_ph}, T={args.quench_temp} K) …"
        )
        kback = build_kback_matrix(seq, assignments, args.quench_temp, args.quench_ph)

    # ── compute curves ────────────────────────────────────────────────────────
    all_curves:  List[np.ndarray]           = []
    all_maxd:    List[Optional[np.ndarray]] = []
    valid_labels: List[str]                 = []

    for lnP, tau, entry_maxd, label in entries:
        if len(lnP) != len(kint):
            logger.error(
                f"Residue count mismatch for [{label}]: "
                f"{len(lnP)} residues vs {len(kint)} in kint. Skipping."
            )
            continue
        if tau is not None:
            if len(tau) != assignments.shape[0]:
                logger.error(
                    f"tau length mismatch for [{label}]: "
                    f"{len(tau)} vs {assignments.shape[0]} peptides. Skipping."
                )
                continue
            all_curves.append(
                compute_curves_bx(lnP, kint, kback, tau, assignments, t_hours, args.n_term_exclude)
            )
            # MaxD: prefer folder's bx_pct.csv; fall back to theoretical from kback+tau
            if entry_maxd is not None:
                all_maxd.append(entry_maxd)
            else:
                all_maxd.append(compute_maxd_bx(kback, tau, assignments, args.n_term_exclude))
        else:
            all_curves.append(
                compute_curves(lnP, kint, assignments, t_hours, args.n_term_exclude)
            )
            # MaxD for non-bx = empirical DynamX ceiling (norm_method 1/2) when
            # available; falls back to theoretical N_ex otherwise (meaningful
            # only in raw Da mode, and only an approximation — see --raw docs).
            if entry_maxd is not None:
                all_maxd.append(entry_maxd)
            else:
                all_maxd.append(
                    compute_n_ex_per_peptide(lnP, kint, assignments, args.n_term_exclude)
                )
                if args.raw:
                    logger.info(
                        f"  [{label}] No empirical DynamX MaxD available; using "
                        f"theoretical N_ex as the reference level."
                    )
        valid_labels.append(label)

    if not all_curves:
        logger.error("No valid entries to process.")
        sys.exit(1)

    # ── scale curves to the requested output units ───────────────────────────
    # Both forward models return absolute Da, so --raw is a no-op for the curves
    # themselves. For a 0-1 display each curve is divided by the level it
    # actually saturates at, which differs between the two: a BX-corrected curve
    # comes to rest at the measured MaxD, while an uncorrected one runs to the
    # peptide's full amide count. Dividing both by MaxD would put the
    # uncorrected curve above 1.
    is_raw = args.raw

    display_ref: Optional[np.ndarray] = None   # level the curves were divided by
    valid_entries = [e for e in entries if e[3] in valid_labels]
    for i, (lnP_i, tau_i, _, _) in enumerate(valid_entries):
        if is_raw:
            continue
        if tau_i is not None:
            ref = all_maxd[i]
        else:
            ref = compute_n_ex_per_peptide(lnP_i, kint, assignments, args.n_term_exclude)
        if ref is not None:
            with np.errstate(divide="ignore", invalid="ignore"):
                ref_col = np.asarray(ref, dtype=float)[:, np.newaxis]
                all_curves[i] = np.where(ref_col > 0, all_curves[i] / ref_col, 0.0)
            if display_ref is None:
                display_ref = np.asarray(ref, dtype=float)

    if any_bx:
        logger.info(
            "BX-corrected curves: %s.", "absolute Da" if is_raw else "fractional (Da / saturation level)"
        )

    # ── normalize dexp overlay to match curve scale ───────────────────────────
    # dexp loaded with norm_method=3 is in absolute Da. For a fractional display
    # it must be divided by the same level the curves were divided by, or the
    # points and the curve end up on different axes.
    if not is_raw and dexp_matrix is not None and args.norm_method == "3" \
            and display_ref is not None:
        with np.errstate(divide="ignore", invalid="ignore"):
            ref_col = display_ref[:, np.newaxis]
            dexp_matrix = np.where(ref_col > 0, dexp_matrix / ref_col, np.nan)
        logger.info("Dexp overlay scaled by the same reference as the curves.")

    # ── MaxD line: only meaningful in raw Da mode ─────────────────────────────
    if not is_raw:
        all_maxd = [None] * len(all_maxd)

    # ── shared MaxD: single gray line for all folders ─────────────────────────
    # MaxD is an experimental quantity (last labeling timepoint), same for all
    # folders since they all fit the same data.  Prefer the measured last-tp
    # from the dexp overlay; fall back to the first folder's MaxD from bx_pct.csv.
    # ── theoretical maximum deuteration per peptide (N_ex) ────────────────────
    # Depends only on the sequence and the peptide map, so it is shared by every
    # folder; computed from the first valid lnP purely to identify non-exchangeable
    # positions (prolines and the excluded N-terminal residues).
    n_ex_arr: Optional[np.ndarray] = None
    if args.show_theoretical_max:
        if not is_raw:
            logger.warning("--show_theoretical_max applies to raw (Da) display only; "
                           "ignoring it for fractional plots.")
        else:
            n_ex_arr = compute_n_ex_per_peptide(lnP, kint, assignments,
                                                args.n_term_exclude)

    shared_maxd: Optional[np.ndarray] = None
    if args.show_maxd and is_raw:
        if dexp_matrix is not None:
            shared_maxd = dexp_matrix[:, -1].copy()
        else:
            for maxd in all_maxd:
                if maxd is not None:
                    shared_maxd = maxd
                    break

    # ── plot ──────────────────────────────────────────────────────────────────
    common = dict(
        t_display=t_display, t_units=args.t_units,
        output_prefix=args.output, peptide_info=peptide_info,
        dexp=dexp_matrix, dexp_times=dexp_times_display,
        raw=is_raw, show_maxd=args.show_maxd,
        n_ex=n_ex_arr, show_theoretical_max=bool(args.show_theoretical_max and is_raw),
    )

    if args.plot_together and len(all_curves) > 1:
        plot_kinetic_curves_together(all_curves, valid_labels,
                                     all_maxd=all_maxd, shared_maxd=shared_maxd,
                                     **common)
    else:
        if args.plot_together and len(all_curves) == 1:
            logger.warning("Only one valid pfact file — ignoring --plot_together.")
        for curves, label, maxd in zip(all_curves, valid_labels, all_maxd):
            # When dexp is present, use last timepoint as MaxD; else use per-folder maxd
            effective_maxd = shared_maxd if shared_maxd is not None else maxd
            plot_kinetic_curves(curves, label=label, maxd=effective_maxd, **common)

    logger.info("Done.")


if __name__ == "__main__":
    main()
