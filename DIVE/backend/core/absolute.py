"""
DIVE - single-result (absolute) analysis.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    Everything the app can say about one ExPfact run on its own: the
    residue-resolved protection profile with its ensemble uncertainty,
    measured versus predicted uptake, the diagnostics that reveal whether
    the fit deserves to be believed (per-peptide residuals, replicate cost
    distribution, ensemble structure), peptide coverage, and back-exchange.

Inputs:
    A RunBundle plus display options (units, time grid, peptide selection).

Outputs:
    Plot-ready payloads; every array is aligned to a stated axis and
    non-finite values are preserved as gaps rather than filled.
"""
from __future__ import annotations

from typing import Any

import numpy as np

from . import recompute as rc
from . import stats
from .loaders import RunBundle, read_matrix_file, read_two_column
from .util import quiet_nan
from .units import (
    NON_EXCHANGEABLE,
    convert_protection,
    hours_to_time,
    protection_label,
    protection_scale_factor,
    time_label,
    uptake_label,
)

#: Ensemble spread above which a residue is reported as unresolved: the
#: accepted solutions disagree by more than the dynamic range of a typical
#: protection profile, so no single value should be quoted.
DEFAULT_UNRESOLVED_IQR = 5.0


# ─────────────────────────────────────────────────────────────────────────────
# Protection profile
# ─────────────────────────────────────────────────────────────────────────────

def _identifiability(
    bundle: RunBundle,
    reference: np.ndarray,
    unresolved_iqr: float,
) -> dict[str, Any]:
    """
    Classify every residue by how much the run can actually say about it.

    A residue is only reported as a measurement when it is exchangeable,
    covered by at least one peptide, and the accepted solutions agree on
    it. The other three categories are drawn differently rather than
    silently plotted as confident values.
    """
    n = bundle.n_residues
    sentinel = np.asarray(reference, float) == NON_EXCHANGEABLE
    covered = bundle.coverage_mask()
    if covered.size != n:
        covered = np.zeros(n, dtype=bool)

    iqr = np.full(n, np.nan)
    if bundle.ensemble is not None and bundle.ensemble.shape[0] >= 4:
        masked = np.where(bundle.ensemble == NON_EXCHANGEABLE, np.nan, bundle.ensemble)
        with quiet_nan():
            iqr = np.nanpercentile(masked, 75, axis=0) - np.nanpercentile(masked, 25, axis=0)

    unresolved = np.isfinite(iqr) & (iqr > unresolved_iqr) & ~sentinel & covered

    status = np.full(n, "resolved", dtype=object)
    status[unresolved] = "unresolved"
    status[~covered & ~sentinel] = "uncovered"
    status[sentinel] = "non_exchangeable"

    return {
        "status": status.tolist(),
        "iqr": iqr,
        "unresolved_iqr_threshold": unresolved_iqr,
        "counts": {
            "resolved": int((status == "resolved").sum()),
            "unresolved": int((status == "unresolved").sum()),
            "uncovered": int((status == "uncovered").sum()),
            "non_exchangeable": int((status == "non_exchangeable").sum()),
        },
    }


def _replicate_analysis(bundle: RunBundle):
    """The replicate-ensemble analysis, or None when the run did not keep its replicates."""
    from . import identifiability
    from .replicates import ReplicateError

    try:
        return identifiability.analyse(bundle)
    except (ReplicateError, ValueError, OSError):
        return None


def protection_profile(
    bundle: RunBundle,
    unit: str = "lnP",
    percentiles: tuple[float, ...] = stats.DEFAULT_PERCENTILES,
    unresolved_iqr: float = DEFAULT_UNRESOLVED_IQR,
    reference_lnp: np.ndarray | None = None,
    exclude_threshold: float | None = None,
) -> dict[str, Any]:
    """
    Residue-resolved protection with its uncertainty band.

    When the run kept its replicate files, the band is drawn from every run
    the data cannot tell apart from the best (a paired peptide bootstrap),
    and the headline series is that set's medoid: a real solution that fits
    as well as the best run. Otherwise the band falls back to all.sp, the
    top quarter ExPfact keeps. The per-replicate standard deviation from
    average.pfact is reported too, but a band drawn from it would imply a
    symmetry the ensemble rarely has.
    """
    temp = bundle.temperature
    scale = protection_scale_factor(unit, temp)
    residues = list(range(1, bundle.n_residues + 1))

    best = bundle.best_lnp
    mean = bundle.mean_lnp
    median = bundle.median_lnp
    reference_series = best if best is not None else mean

    series: dict[str, Any] = {}
    if best is not None:
        series["best"] = convert_protection(best, unit, temp)
    if mean is not None:
        series["mean"] = convert_protection(mean, unit, temp)
    if median is not None:
        series["median"] = convert_protection(median, unit, temp)
    if bundle.min_lnp is not None and bundle.max_lnp is not None:
        series["min"] = convert_protection(bundle.min_lnp, unit, temp)
        series["max"] = convert_protection(bundle.max_lnp, unit, temp)

    bands: dict[str, Any] = {}
    band_source = None
    analysis = _replicate_analysis(bundle)
    if analysis is not None:
        kept = analysis.reps.lnp[analysis.kept]
        masked = np.where(kept == NON_EXCHANGEABLE, np.nan, kept)
        with quiet_nan():
            for q in percentiles:
                bands[f"p{q:g}"] = np.nanpercentile(masked, q, axis=0) * scale
        bands["n_solutions"] = int(kept.shape[0])
        band_source = (
            f"{kept.shape[0]} of {analysis.reps.n_runs} runs the data cannot tell apart "
            f"from the best (peptide bootstrap)"
        )
        series["medoid"] = convert_protection(analysis.reps.lnp[analysis.medoid], unit, temp)
        series["best"] = convert_protection(analysis.reps.lnp[analysis.reps.best], unit, temp)
    elif bundle.ensemble is not None:
        ensemble_stats = stats.ensemble_summary(bundle.ensemble, percentiles)
        for q in percentiles:
            key = f"p{q:g}"
            bands[key] = np.asarray(ensemble_stats[key], float) * scale
        bands["n_solutions"] = ensemble_stats["n_solutions"]
        band_source = f"all.sp ({ensemble_stats['n_solutions']} accepted solutions)"

    sd_series = None
    if bundle.sd_lnp is not None:
        sd_series = np.asarray(bundle.sd_lnp, float) * abs(scale)

    # Every run, best first, so the view can draw all of them or the top N/%.
    runs = None
    if analysis is not None:
        reps = analysis.reps
        runs = {
            "source": "replicates",
            "profiles": convert_protection(reps.lnp, unit, temp),
            "stems": reps.stems,
            "costs": reps.cost,
            "ranked_by": "optimiser cost",
            "best_index": reps.best,
            "medoid_index": analysis.medoid,
        }
    elif bundle.ensemble is not None:
        runs = {
            "source": "all.sp",
            "profiles": convert_protection(bundle.ensemble, unit, temp),
            "stems": [name for name, _ in bundle.leaderboard[: bundle.ensemble.shape[0]]],
            "costs": [cost for _, cost in bundle.leaderboard[: bundle.ensemble.shape[0]]],
            "ranked_by": "diff.list",
            "best_index": 0,
            "medoid_index": None,
        }

    ident = _identifiability(
        bundle,
        reference_series if reference_series is not None else np.zeros(bundle.n_residues),
        unresolved_iqr,
    )
    if analysis is not None:
        ident["classes"] = analysis.classes
        ident["n_kept"] = int(analysis.kept.size)
        ident["n_runs"] = analysis.reps.n_runs
        ident["medoid_run"] = analysis.reps.stems[analysis.medoid]

    payload: dict[str, Any] = {
        "residues": residues,
        "sequence": list(bundle.sequence) if bundle.sequence else None,
        "unit": unit,
        "y_label": protection_label(unit),
        "temperature": temp,
        "series": series,
        "bands": bands,
        "replicate_sd": sd_series,
        "identifiability": ident,
        "band_source": band_source,
        "runs": runs,
        "coverage": bundle.coverage_mask().tolist(),
    }

    if reference_lnp is not None:
        ref = np.asarray(reference_lnp, float)
        if ref.size != bundle.n_residues:
            payload["reference_error"] = (
                f"The reference profile has {ref.size} residues but this run has "
                f"{bundle.n_residues}; they cannot be compared."
            )
        else:
            payload["reference"] = convert_protection(ref, unit, temp)
            payload["validation"] = {
                name: stats.comparison_metrics(
                    np.where(ref == NON_EXCHANGEABLE, np.nan, ref),
                    np.where(vals == NON_EXCHANGEABLE, np.nan, vals),
                    exclude_threshold,
                )
                for name, vals in (
                    ("medoid", None if analysis is None else analysis.reps.lnp[analysis.medoid]),
                    # optimiser-best when replicates are available; all.sp row 0 is
                    # ranked by diff.list, a different metric
                    ("best", best if analysis is None else analysis.reps.lnp[analysis.reps.best]),
                    ("mean", mean), ("median", median),
                )
                if vals is not None
            }
    return payload


# ─────────────────────────────────────────────────────────────────────────────
# Uptake curves
# ─────────────────────────────────────────────────────────────────────────────

def peptide_table(bundle: RunBundle) -> list[dict[str, Any]]:
    """Peptide inventory with residue range, length and fit residual."""
    ass = bundle.assignments
    if ass is None:
        return []
    seq = bundle.sequence
    rows: list[dict[str, Any]] = []
    for i, (idx, start, end) in enumerate(ass):
        sub = seq[int(start) - 1:int(end)] if seq and 0 < start <= end <= len(seq) else None
        rows.append({
            "index": int(idx),
            "row": i,
            "start": int(start),
            "end": int(end),
            "length": int(end) - int(start) + 1,
            "sequence": sub,
            "residual": (
                float(bundle.best_diff[i])
                if bundle.best_diff is not None and i < len(bundle.best_diff)
                else None
            ),
        })
    return rows


def uptake_curves(
    bundle: RunBundle,
    peptide_rows: list[int] | None = None,
    scale: str | None = None,
    time_unit: str = "min",
    dense: bool = True,
    t_min: float | None = None,
    t_max: float | None = None,
    n_points: int = 240,
    kint_reference: str | None = None,
    source: str = "best",
) -> dict[str, Any]:
    """
    Measured and predicted uptake for the selected peptides.

    Predictions are given twice: at the measured timepoints, taken straight
    from the run's own .Dpred so that what is shown is what was fitted; and
    as a continuous curve recomputed on a dense log grid, which is the only
    way to see where a peptide is heading between and beyond the measured
    points. Both are labelled so they are never confused.
    """
    exp = bundle.experimental
    if exp is None and bundle.best_dpred is None:
        raise ValueError("This run has neither measured nor predicted uptake available.")

    target_scale = scale or bundle.uptake_scale
    native_scale = bundle.uptake_scale

    ass = bundle.assignments
    n_pep = bundle.n_peptides
    rows = list(range(n_pep)) if peptide_rows is None else [r for r in peptide_rows if 0 <= r < n_pep]

    ctx = None
    denominator = None
    notes: list[str] = []
    try:
        ctx = rc.build_context(
            bundle,
            kint_reference=kint_reference,
            need_kback=bool(bundle.settings.get("bx_correct")) and bundle.tau_hr is not None,
        )
        notes.extend(ctx.notes)
    except rc.RecomputeError as exc:
        notes.append(f"Continuous curves unavailable: {exc}")

    # Prefer the forward model calibrated to the fit's own uptake scale; it is
    # validated against the stored prediction and handles rescaled fractions.
    predictor = None
    if ctx is not None:
        from .replicates import native_predictor
        try:
            predictor = native_predictor(bundle, kint_reference=kint_reference)
            if predictor.calibrated:
                notes.append(predictor.notes[-1])
        except (rc.RecomputeError, ValueError):
            predictor = None

    def forward(profile: np.ndarray, times_hr: np.ndarray) -> np.ndarray | None:
        if predictor is not None:
            return predictor.predict(profile, times_hr)
        return _predict(bundle, ctx, profile, times_hr)

    if target_scale != native_scale:
        try:
            denominator = rc.uptake_denominator(bundle, ctx, bundle.best_lnp)
            notes.append(f"Unit conversion used: {denominator.description}.")
        except rc.RecomputeError as exc:
            raise ValueError(
                f"Cannot express uptake in {target_scale} for this run: {exc}"
            ) from exc

    def to_target(matrix: np.ndarray) -> np.ndarray:
        if target_scale == native_scale:
            return matrix
        return rc.convert_uptake(matrix, native_scale, target_scale, denominator)

    measured = to_target(exp.dexp) if exp is not None else None
    measured_times = (
        hours_to_time(exp.times_hr, time_unit) if exp is not None else None
    )

    lnp = bundle.best_lnp if source == "best" else bundle.mean_lnp
    if lnp is None:
        lnp = bundle.best_lnp if bundle.best_lnp is not None else bundle.mean_lnp
    if bundle.per_replicate_tau and not (source == "best" and bundle.best_dpred is not None):
        # the best run's curves are its own stored prediction (with its own τ);
        # any other profile goes through the model with the best run's τ
        notes.append("Joint back-exchange mode fits a separate τ for every replicate; this "
                     "profile is predicted with the best replicate's τ, so its curves are approximate.")

    fitted = fitted_times = None
    if source == "best" and bundle.best_dpred is not None:
        fitted = to_target(bundle.best_dpred)
        fitted_times = hours_to_time(bundle.best_dpred_times_hr, time_unit)
    elif ctx is not None and ass is not None and exp is not None and lnp is not None:
        pred = forward(lnp, exp.times_hr)
        fitted = to_target(pred) if pred is not None else None
        fitted_times = hours_to_time(exp.times_hr, time_unit)

    curve_times = curves = None
    if dense and ctx is not None and ass is not None and lnp is not None:
        ref_times = (
            exp.times_hr if exp is not None
            else bundle.best_dpred_times_hr
        )
        lo = t_min if t_min is not None else max(
            float(hours_to_time(np.array([np.min(ref_times[ref_times > 0])]), time_unit)[0]) / 50.0,
            1e-4,
        )
        hi = t_max if t_max is not None else float(
            hours_to_time(np.array([np.max(ref_times)]), time_unit)[0]
        ) * 20.0
        grid, grid_hr = rc.dense_time_grid(lo, hi, n_points, time_unit)
        dense_pred = forward(lnp, grid_hr)
        if dense_pred is not None:
            curves = to_target(dense_pred)
            curve_times = grid

    peptides = peptide_table(bundle)
    return {
        "scale": target_scale,
        "native_scale": native_scale,
        "y_label": uptake_label(target_scale),
        "time_unit": time_unit,
        "x_label": time_label(time_unit),
        "rows": rows,
        "peptides": [peptides[r] for r in rows] if peptides else [],
        "measured_times": measured_times,
        "measured": None if measured is None else measured[rows],
        "fitted_times": fitted_times,
        "fitted": None if fitted is None else fitted[rows],
        "curve_times": curve_times,
        "curves": None if curves is None else curves[rows],
        "source": source,
        "notes": notes,
        "context": None if ctx is None else ctx.as_dict(),
    }


def _predict(
    bundle: RunBundle,
    ctx: rc.KineticContext,
    lnp: np.ndarray,
    times_hr: np.ndarray,
) -> np.ndarray | None:
    """Evaluate the forward model appropriate to how the run was fitted."""
    ass = bundle.assignments
    if ass is None:
        return None
    if bundle.settings.get("bx_correct") and bundle.tau_hr is not None and ctx.kback is not None:
        return rc.predict_da_bx(lnp, bundle.tau_hr, ctx, ass, times_hr)
    return rc.predict_fraction(lnp, ctx, ass, times_hr)


# ─────────────────────────────────────────────────────────────────────────────
# Fit diagnostics
# ─────────────────────────────────────────────────────────────────────────────

def fit_quality(bundle: RunBundle, top_n: int = 20) -> dict[str, Any]:
    """
    Where the fit succeeds and where it fails.

    Per-peptide residuals expose the peptides driving the cost, which is
    usually far more informative than a single global number: a fit with a
    respectable mean cost can still be dominated by a handful of peptides
    that the model cannot reproduce at all.
    """
    peptides = peptide_table(bundle)
    residuals = bundle.best_diff

    ranked: list[dict[str, Any]] = []
    if residuals is not None and peptides:
        order = np.argsort(-np.nan_to_num(residuals, nan=-np.inf))
        for rank, row in enumerate(order[: top_n if top_n else len(order)]):
            entry = dict(peptides[int(row)])
            entry["rank"] = rank + 1
            ranked.append(entry)

    observed = predicted = None
    parity: dict[str, Any] = {}
    exp = bundle.experimental
    if exp is not None and bundle.best_dpred is not None and exp.dexp.shape == bundle.best_dpred.shape:
        observed = exp.dexp.ravel()
        predicted = bundle.best_dpred.ravel()
        parity = stats.comparison_metrics(observed, predicted)

    leaderboard = [
        {"replicate": name, "cost": cost} for name, cost in bundle.leaderboard[:200]
    ]

    return {
        "peptides": peptides,
        "residuals": residuals,
        "worst_peptides": ranked,
        "parity": {
            "observed": observed,
            "predicted": predicted,
            "metrics": parity,
            "scale": bundle.uptake_scale,
        },
        "leaderboard": leaderboard,
        "scores": bundle.scores,
        "best_replicate": bundle.best_replicate,
        "n_replicates": len(bundle.leaderboard),
        "n_accepted": 0 if bundle.ensemble is None else int(bundle.ensemble.shape[0]),
    }


def ensemble_view(
    bundle: RunBundle,
    unit: str = "lnP",
    max_lines: int = 200,
) -> dict[str, Any]:
    """
    The accepted solutions in all.sp, drawn together.

    Whole-profile clustering is deliberately not offered: on ExPfact
    ensembles it does no better than a column-shuffled null, i.e. the
    "families" it returns are the per-residue marginals. The replicate
    analyses in identifiability.py report the structure that is real -
    per-residue camps and locked local pairs.
    """
    if bundle.ensemble is None:
        raise ValueError("This run has no all.sp ensemble.")

    temp = bundle.temperature
    ens = bundle.ensemble
    n = ens.shape[0]
    step = max(1, n // max_lines) if max_lines else 1
    shown = list(range(0, n, step))

    return {
        "residues": list(range(1, bundle.n_residues + 1)),
        "unit": unit,
        "y_label": protection_label(unit),
        "n_solutions": n,
        "shown_rows": shown,
        "solutions": np.vstack([convert_protection(ens[i], unit, temp) for i in shown]),
        "costs": [c for _, c in bundle.leaderboard[:n]],
    }


# ─────────────────────────────────────────────────────────────────────────────
# Coverage and back-exchange
# ─────────────────────────────────────────────────────────────────────────────

def coverage_report(bundle: RunBundle) -> dict[str, Any]:
    """
    Peptide coverage, redundancy and digestion characteristics.

    Redundancy - how many peptides report on each residue - is the single
    best predictor of whether residue-level protection is determined at a
    position, so it is shown alongside the profile rather than buried in a
    separate tool.
    """
    ass = bundle.assignments
    n = bundle.n_residues
    if ass is None or n == 0:
        raise ValueError("This run has no peptide assignments to map.")

    skip = int(bundle.settings.get("n_term_exclude", 1) or 0)
    redundancy = np.zeros(n, dtype=int)
    reporting = np.zeros(n, dtype=int)
    for _, start, end in ass:
        lo_raw, hi = max(int(start) - 1, 0), min(int(end), n)
        redundancy[lo_raw:hi] += 1
        lo = max(int(start) + skip - 1, 0)
        if hi > lo:
            reporting[lo:hi] += 1

    lengths = np.array([int(e) - int(s) + 1 for _, s, e in ass], dtype=int)
    seq = bundle.sequence

    n_terms: dict[str, int] = {}
    c_terms: dict[str, int] = {}
    if seq:
        for _, s, e in ass:
            if 1 <= s <= len(seq):
                aa = seq[int(s) - 1]
                n_terms[aa] = n_terms.get(aa, 0) + 1
            if 1 <= e <= len(seq):
                aa = seq[int(e) - 1]
                c_terms[aa] = c_terms.get(aa, 0) + 1

    return {
        "residues": list(range(1, n + 1)),
        "sequence": list(seq) if seq else None,
        "redundancy": redundancy.tolist(),
        "reporting_redundancy": reporting.tolist(),
        "n_term_exclude": skip,
        "peptides": peptide_table(bundle),
        "summary": {
            "n_peptides": int(len(ass)),
            "coverage_percent": float(100.0 * np.count_nonzero(redundancy) / n),
            "reporting_coverage_percent": float(100.0 * np.count_nonzero(reporting) / n),
            "mean_redundancy": float(redundancy.mean()),
            "max_redundancy": int(redundancy.max()),
            "gaps": _gap_ranges(redundancy == 0),
            "mean_length": float(lengths.mean()),
            "min_length": int(lengths.min()),
            "max_length": int(lengths.max()),
        },
        "length_histogram": _histogram(lengths),
        "cleavage": {"n_terminal": n_terms, "c_terminal": c_terms},
    }


def _gap_ranges(mask: np.ndarray) -> list[list[int]]:
    """Contiguous 1-based ranges where *mask* is True."""
    ranges: list[list[int]] = []
    start = None
    for i, flag in enumerate(mask.tolist()):
        if flag and start is None:
            start = i
        elif not flag and start is not None:
            ranges.append([start + 1, i])
            start = None
    if start is not None:
        ranges.append([start + 1, len(mask)])
    return ranges


def _histogram(values: np.ndarray) -> dict[str, list]:
    counts: dict[int, int] = {}
    for v in values.tolist():
        counts[int(v)] = counts.get(int(v), 0) + 1
    keys = sorted(counts)
    return {"length": keys, "count": [counts[k] for k in keys]}


def back_exchange_report(bundle: RunBundle) -> dict[str, Any]:
    """Fitted back-exchange per peptide, for runs that corrected for it."""
    if bundle.bx_pct is None and bundle.tau_hr is None:
        raise ValueError("This run did not apply a back-exchange correction.")

    payload: dict[str, Any] = {
        "mode": bundle.settings.get("bx_mode"),
        "quench_pH": bundle.settings.get("quench_pH"),
        "quench_temp": bundle.settings.get("quench_temp"),
        "tau_bounds": [bundle.settings.get("tau_lower"), bundle.settings.get("tau_upper")],
        "peptides": peptide_table(bundle),
    }
    if bundle.bx_pct is not None:
        payload.update({
            "tau_hr": bundle.bx_pct["tau_hr"],
            "n_amides": bundle.bx_pct["n_amides"],
            "d_max_da": bundle.bx_pct["d_max_da"],
            "bx_percent": bundle.bx_pct["bx_pct"],
        })
    elif bundle.tau_hr is not None:
        payload["tau_hr"] = bundle.tau_hr
    return payload


def replicate_profile(bundle: RunBundle, replicate: str, unit: str = "lnP") -> dict[str, Any]:
    """Load one named replicate's own solution, for drill-down from the leaderboard."""
    path = bundle.replicate_pfact_path(replicate)
    if not path.is_file():
        raise FileNotFoundError(f"{path.name} not found in {bundle.path}")
    lnp = read_two_column(path)
    out: dict[str, Any] = {
        "replicate": replicate,
        "unit": unit,
        "residues": list(range(1, len(lnp) + 1)),
        "lnp": convert_protection(lnp, unit, bundle.temperature),
    }
    diff_path = bundle.replicate_diff_path(replicate)
    if diff_path.is_file():
        out["residuals"] = read_two_column(diff_path)
    dpred_path = bundle.replicate_dpred_path(replicate)
    if dpred_path.is_file():
        matrix, times = read_matrix_file(dpred_path)
        out["dpred"] = matrix
        out["times_hr"] = times
    return out
