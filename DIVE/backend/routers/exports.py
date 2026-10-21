"""
DIVE - data and report exports.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    Figures are exported client-side as vector SVG or high-resolution PNG.
    The numbers behind them are exported here, as CSV, together with plain
    text statistics reports - so a figure in a paper can always be traced
    back to the values that produced it and to the settings of the run.

Inputs:  The same request bodies the analysis endpoints take.
Outputs: text/csv and text/plain downloads.
"""
from __future__ import annotations

import csv
import io
from datetime import datetime, timezone
from typing import Any, Iterable

from fastapi import APIRouter, HTTPException
from fastapi.responses import Response

from core import absolute, clustering, differential as diff, identifiability as ident
from core.loaders import RunLoadError, load_run
from core.replicates import ReplicateError
from models import (
    ClusterCentreRequest,
    ClusterRequest,
    DifferentialProtectionRequest,
    DifferentialUptakeRequest,
    IdentifiabilityRequest,
    ProfileRequest,
    RunRef,
)

router = APIRouter(prefix="/api/export", tags=["export"])

_STAMP = "%Y-%m-%d %H:%M:%S UTC"


def _csv_response(rows: Iterable[Iterable[Any]], filename: str) -> Response:
    buffer = io.StringIO()
    writer = csv.writer(buffer)
    for row in rows:
        writer.writerow(["" if v is None else v for v in row])
    return Response(
        content=buffer.getvalue(),
        media_type="text/csv",
        headers={"Content-Disposition": f'attachment; filename="{filename}"'},
    )


def _text_response(text: str, filename: str) -> Response:
    return Response(
        content=text,
        media_type="text/plain; charset=utf-8",
        headers={"Content-Disposition": f'attachment; filename="{filename}"'},
    )


def _load(path: str):
    try:
        return load_run(path)
    except RunLoadError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc


@router.post("/profile.csv")
def profile_csv(body: ProfileRequest) -> Response:
    """The protection profile and its uncertainty band, one row per residue."""
    bundle = _load(body.path)
    payload = absolute.protection_profile(
        bundle, unit=body.unit, percentiles=tuple(body.percentiles),
        unresolved_iqr=body.unresolved_iqr,
    )
    series = payload["series"]
    bands = payload["bands"]
    band_keys = [k for k in bands if k.startswith("p")]
    series_keys = list(series)

    header = ["residue", "amino_acid", "status", "redundancy_covered"]
    header += [f"{k}_{body.unit}" for k in series_keys]
    header += [f"{k}_{body.unit}" for k in band_keys]
    rows = [header]
    seq = payload["sequence"] or []
    for i, res in enumerate(payload["residues"]):
        row = [
            res,
            seq[i] if i < len(seq) else "",
            payload["identifiability"]["status"][i],
            payload["coverage"][i],
        ]
        row += [_at(series[k], i) for k in series_keys]
        row += [_at(bands[k], i) for k in band_keys]
        rows.append(row)
    return _csv_response(rows, f"{bundle.prefix}_protection_profile.csv")


def _at(values: Any, i: int) -> Any:
    try:
        v = values[i]
    except (IndexError, TypeError):
        return None
    return None if v is None else float(v)


def _analysis(body: IdentifiabilityRequest) -> ident.Analysis:
    try:
        return ident.analyse(_load(body.path), keep_p=body.keep_p, runs=body.runs)
    except ReplicateError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc


@router.post("/group-table.csv")
def camp_table_csv(body: IdentifiabilityRequest) -> Response:
    """
    The reportable per-residue result: one row per group (per-residue cluster of runs).

    Determined residues have one group; split residues one row per group with
    its share of the basis runs (indistinguishable or all); pinned residues
    carry their bound statement. A group's centre is its medoid run's value;
    'other_share' is the share of runs in no group.
    """
    analysis = _analysis(body)
    table = ident.residue_table(analysis)
    header = ["residue", "amino_acid", "class", "resolution_block", "n_peptides",
              "medoid_lnP", "median_lnP", "q25", "q75", "agreement", "other_share", "bound_statement",
              "runs_basis", "group", "group_centre", "group_q25", "group_q75", "group_share", "group_n_runs",
              "group_best_cost", "group_best_run", "group_medoid_run", "group_holds_medoid"]
    rows: list[list[Any]] = [header]
    for r in table:
        base = [r["residue"], r["aa"], r["class"], r["block"], r["n_peptides"],
                r.get("medoid"), r.get("median"), r.get("q25"), r.get("q75"),
                r.get("agreement"), r.get("other"), r.get("bound_statement"), analysis.runs]
        if not r["modes"]:
            rows.append(base + [None] * 10)
        for m in r["modes"]:
            rows.append(base + [m["mode"], m["centre"], m["q25"], m["q75"], m["share"],
                                m["n_runs"], m["best_cost"], m["best_run"], m["medoid_run"],
                                m["holds_medoid"]])
    return _csv_response(rows, f"{analysis.bundle.prefix}_group_table.csv")


@router.post("/medoid.pfact")
def medoid_pfact(body: IdentifiabilityRequest) -> Response:
    """The representative profile in ExPfact's own .pfact format."""
    analysis = _analysis(body)
    prof = analysis.reps.lnp[analysis.medoid]
    text = "".join(f"{i + 1} {v:.10g}\n" for i, v in enumerate(prof))
    return _text_response(text, f"{analysis.reps.stems[analysis.medoid]}_medoid.pfact")


def _clusters(body: ClusterRequest) -> tuple[ident.Analysis, dict]:
    analysis = _analysis(body)
    return analysis, clustering.run_clustering(
        analysis, min_cluster_size_=body.min_cluster_size, pca_variance=body.pca_variance,
        n_boot=body.n_boot, embedding=body.embedding)


@router.post("/cluster-labels.csv")
def cluster_labels_csv(body: ClusterRequest) -> Response:
    """Cluster of every basis run (-1 = noise) and its cost above the best run."""
    analysis, res = _clusters(body)
    rows = [["run", "stem", "cluster", "cost_pct_above_best"]]
    for rid, stem, lab, c in zip(res["run_ids"], res["run_stems"], res["labels"], res["cost_pct"]):
        rows.append([rid, stem, lab + 1 if lab >= 0 else -1, f"{c:.6g}"])
    return _csv_response(rows, f"{analysis.bundle.prefix}_cluster_labels.csv")


@router.post("/cluster-table.csv")
def cluster_table_csv(body: ClusterRequest) -> Response:
    """One row per cluster, with every bootstrap Jaccard value."""
    analysis, res = _clusters(body)
    rows = [["cluster", "runs", "share", "centre_run_raw", "centre_run_scaled", "is_reported_medoid",
             "centre_cost_pct", "median_cost_pct", "jaccard_mean", "jaccard_min", "repeats_stable",
             "repeats_dissolved", "stability", "defining_residues (res: biggest->this ln P)", "jaccard_values",
             "runs_basis", "one_big_cluster", "null_clusters", "verdict"]]
    for c in res["clusters"]:
        rows.append([c["rank"] + 1, c["runs"], f"{c['share']:.4f}", c["centre_run_raw"], c["centre_run_scaled"],
                     c["is_reported_medoid"], f"{c['centre_cost_pct']:.4f}", f"{c['median_cost_pct']:.4f}",
                     "" if c["jaccard_mean"] is None else f"{c['jaccard_mean']:.4f}",
                     "" if c["jaccard_min"] is None else f"{c['jaccard_min']:.4f}", c["n_stable"], c["n_dissolved"],
                     c["stability"] or "", "; ".join(f"{d['aa']}{d['residue']}: {d['big']:.2f}->{d['this']:.2f}"
                                                      for d in c["defining"]),
                     " ".join(f"{v:.3f}" for v in c["jaccard_values"]), res["runs"], res["one_big_cluster"],
                     res["null_clusters"], res["verdict"]])
    return _csv_response(rows, f"{analysis.bundle.prefix}_clusters.csv")


@router.post("/cluster-centre.pfact")
def cluster_centre_pfact(body: ClusterCentreRequest) -> Response:
    """A cluster's centre run (medoid on raw ln P) in .pfact format."""
    analysis, res = _clusters(body)
    if not 0 <= body.rank < len(res["clusters"]):
        raise HTTPException(status_code=400, detail=f"no cluster of rank {body.rank}")
    c = res["clusters"][body.rank]
    i = analysis.reps.stems.index(c["centre_stem"])
    text = "".join(f"{j + 1} {v:.10g}\n" for j, v in enumerate(analysis.reps.lnp[i]))
    return _text_response(text, f"{analysis.bundle.prefix}_cluster{body.rank + 1}_centre_run{c['centre_run_raw']}.pfact")


@router.post("/differential-uptake.csv")
def differential_uptake_csv(body: DifferentialUptakeRequest) -> Response:
    """Every peptide's differential uptake and significance verdict."""
    specs = [s.model_dump() for s in body.states]
    try:
        payload = diff.differential_uptake(
            specs, reference=body.reference, match_mode=body.match_mode,
            time_mode=body.time_mode, time_tolerance=body.time_tolerance,
            scale=body.scale, allow_mismatch=body.allow_mismatch,
            significance=body.significance, confidence=body.confidence,
            alpha=body.alpha, threshold=body.threshold,
            sum_over_time=body.sum_over_time, time_unit=body.time_unit,
            include_fitted=body.include_fitted,
        )
    except diff.IncompatibleStatesError as exc:
        raise HTTPException(status_code=409, detail=str(exc)) from exc
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc

    times = payload["times"]
    header = ["comparison", "start", "end", "sequence", "length",
              "delta_summed", "critical_summed", "p_summed", "significant_summed"]
    header += [f"delta_t{t:g}" for t in times]
    header += [f"significant_t{t:g}" for t in times]
    rows = [header]
    for comparison in payload["comparisons"]:
        summed = comparison["summed"]
        per_time = comparison["per_timepoint"]
        for i, pep in enumerate(payload["peptides"]):
            row = [
                comparison["label"], pep["start"], pep["end"],
                pep["sequence"], pep["length"],
                _at(summed["delta"], i), _at(summed["critical"], i)
                if isinstance(summed["critical"], list) else summed["critical"],
                _at(summed["p_value"], i) if summed["p_value"] else None,
                summed["significant"][i],
            ]
            row += [_at(per_time["delta"][i], j) for j in range(len(times))]
            row += [per_time["significant"][i][j] for j in range(len(times))]
            rows.append(row)
    return _csv_response(rows, "differential_uptake.csv")


@router.post("/differential-protection.csv")
def differential_protection_csv(body: DifferentialProtectionRequest) -> Response:
    """Per-residue differential protection with intervals and verdicts."""
    specs = [s.model_dump() for s in body.states]
    try:
        payload = diff.differential_protection(
            specs, reference=body.reference, unit=body.unit, method=body.method,
            n_boot=body.n_boot, ci_level=body.ci_level,
            effect_floor=body.effect_floor, seed=body.seed,
            unresolved_iqr=body.unresolved_iqr,
        )
    except diff.IncompatibleStatesError as exc:
        raise HTTPException(status_code=409, detail=str(exc)) from exc
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc

    header = ["comparison", "residue", "amino_acid",
              f"delta_{body.unit}", "ci_low", "ci_high", "p_value",
              "significant", "reportable", "unresolved", "uncovered"]
    rows = [header]
    seq = payload["sequence"] or []
    for comparison in payload["comparisons"]:
        for i, res in enumerate(payload["residues"]):
            rows.append([
                comparison["label"], res, seq[i] if i < len(seq) else "",
                _at(comparison["delta"], i),
                _at(comparison["ci_low"], i),
                _at(comparison["ci_high"], i),
                _at(comparison["p_value"], i) if comparison["p_value"] is not None else None,
                comparison["significant"][i],
                comparison["reportable"][i],
                comparison["unresolved"][i],
                comparison["uncovered"][i],
            ])
    return _csv_response(rows, "differential_protection.csv")


@router.post("/run-report.txt")
def run_report(body: RunRef) -> Response:
    """A plain-text summary of a run: provenance, diagnostics and warnings."""
    bundle = _load(body.path)
    quality = absolute.fit_quality(bundle, top_n=15)
    settings = bundle.settings

    out = io.StringIO()
    w = out.write
    w("=" * 78 + "\n")
    w("DIVE run report\n")
    w("=" * 78 + "\n")
    w(f"Generated : {datetime.now(timezone.utc).strftime(_STAMP)}\n")
    w(f"Run       : {bundle.path}\n")
    w(f"Prefix    : {bundle.prefix}\n\n")

    w("-- Fit provenance " + "-" * 60 + "\n")
    for key, label in [
        ("temperature", "Temperature (K)"), ("pH", "pH"),
        ("dynamix_state", "DynamX state"), ("dynamix_norm_method", "Normalisation method"),
        ("bx_correct", "Back-exchange correction"), ("bx_mode", "Back-exchange mode"),
        ("harmonic_factor", "Harmonic penalty"), ("n_term_exclude", "N-terminal exclusion"),
        ("method", "Optimiser"), ("lower_bound", "Lower bound ln(P)"),
        ("upper_bound", "Upper bound ln(P)"), ("n_rep", "Replicates"),
    ]:
        if settings.get(key) is not None:
            w(f"  {label:<28}: {settings[key]}\n")
    if bundle.experimental:
        w(f"  {'Experimental source':<28}: {bundle.experimental.source}\n")
        for step in bundle.experimental.steps:
            w(f"  {'':<28}  - {step}\n")
    w("\n")

    w("-- Inventory " + "-" * 65 + "\n")
    w(f"  Residues                    : {bundle.n_residues}\n")
    w(f"  Peptides                    : {bundle.n_peptides}\n")
    w(f"  Replicates run              : {quality['n_replicates']}\n")
    w(f"  Solutions accepted (all.sp) : {quality['n_accepted']}\n")
    w(f"  Best replicate              : {quality['best_replicate']}\n\n")

    try:
        cov = absolute.coverage_report(bundle)["summary"]
        w("-- Coverage " + "-" * 66 + "\n")
        w(f"  Sequence coverage           : {cov['coverage_percent']:.1f}%\n")
        w(f"  Reporting coverage          : {cov['reporting_coverage_percent']:.1f}%\n")
        w(f"  Mean redundancy             : {cov['mean_redundancy']:.2f}\n")
        w(f"  Peptide length              : {cov['min_length']}-{cov['max_length']} "
          f"(mean {cov['mean_length']:.1f})\n")
        if cov["gaps"]:
            w(f"  Uncovered stretches         : "
              f"{', '.join(f'{a}-{b}' for a, b in cov['gaps'])}\n")
        w("\n")
    except ValueError:
        pass

    metrics = quality["parity"]["metrics"]
    if metrics.get("rmse") is not None:
        w("-- Agreement between measured and predicted uptake " + "-" * 27 + "\n")
        w(f"  Points compared             : {metrics['n_valid']}\n")
        w(f"  RMSE                        : {metrics['rmse']:.5f} "
          f"({quality['parity']['scale']})\n")
        w(f"  MAE                         : {metrics['mae']:.5f}\n")
        w(f"  Bias (predicted - measured) : {metrics['bias']:+.5f}\n")
        if metrics.get("r2") is not None:
            w(f"  R^2                         : {metrics['r2']:.4f}\n")
        if metrics.get("pearson") is not None:
            w(f"  Pearson r                   : {metrics['pearson']:.4f}\n")
        w("\n")

    if quality["worst_peptides"]:
        w("-- Peptides with the largest residuals " + "-" * 39 + "\n")
        w(f"  {'rank':>4}  {'peptide':>7}  {'range':>11}  {'residual':>12}  sequence\n")
        for entry in quality["worst_peptides"]:
            residual = "n/a" if entry["residual"] is None else f"{entry['residual']:.6f}"
            w(f"  {entry['rank']:>4}  {entry['index']:>7}  "
              f"{str(entry['start']) + '-' + str(entry['end']):>11}  "
              f"{residual:>12}  {entry['sequence'] or ''}\n")
        w("\n")

    try:
        analysis = ident.analyse(bundle)
    except (ReplicateError, ValueError):
        analysis = None

    if analysis is None:
        # Without the replicate files only all.sp's spread is available.
        profile = absolute.protection_profile(bundle)
        counts = profile["identifiability"]["counts"]
        w("-- Residue identifiability (all.sp only) " + "-" * 37 + "\n")
        w(f"  Resolved                    : {counts['resolved']}\n")
        w(f"  Unresolved (ensemble IQR >  "
          f"{profile['identifiability']['unresolved_iqr_threshold']:g}): {counts['unresolved']}\n")
        w(f"  Uncovered                   : {counts['uncovered']}\n")
        w(f"  Non-exchangeable            : {counts['non_exchangeable']}\n\n")
    else:
        cls = {c: analysis.classes.count(c) for c in ident.CLASSES}
        cost = ident.cost_landscape(analysis)
        w("-- Replicate ensemble " + "-" * 56 + "\n")
        w(f"  Replicates scored           : {analysis.reps.n_runs} "
          f"(recorded cost reproduced to {cost['cost_check'] or float('nan'):.1e})\n")
        w(f"  Indistinguishable from best : {analysis.kept.size} "
          f"(peptide bootstrap, P >= {analysis.keep_p:g}; <= {cost['kept_max_excess_pct']:.1f}% above best)\n")
        w(f"  Best run (optimiser cost)   : {analysis.reps.stems[analysis.reps.best]}\n")
        w(f"  Representative (medoid)     : {analysis.reps.stems[analysis.medoid]}\n")
        w("  Residue classes             : " + ", ".join(
            f"{k.replace('_', '-')} {v}" for k, v in cls.items() if v) + "\n")
        w("  Profile                           cost    above best   runs fitting better\n")
        for e in ident.estimators(analysis):
            if e["cost"] is None:
                continue
            w(f"    {e['label'][:32]:32s}{e['cost']:9.4g}   {e['excess_pct']:8.2f}%   "
              f"{100 * e['runs_fitting_better']:8.1f}%\n")
        w("\n")

    if bundle.warnings:
        w("-- Warnings " + "-" * 66 + "\n")
        for warning in bundle.warnings:
            w(f"  ! {warning}\n")
        w("\n")

    w("=" * 78 + "\n")
    return _text_response(out.getvalue(), f"{bundle.prefix}_report.txt")
