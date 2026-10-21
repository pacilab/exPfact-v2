"""
DIVE - statistics for absolute and differential HDX-MS analysis.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    Two distinct kinds of uncertainty live here and are deliberately kept
    apart, because conflating them is the classic way to over-state a
    differential HDX result:

    * Measurement uncertainty - the spread between acquisition replicates.
      This drives the hybrid significance test applied to peptide-level
      uptake differences (Hageman & Weis, Anal. Chem. 2019): a difference
      counts only when it exceeds a globally pooled confidence limit *and*
      passes its own two-sample test.

    * Solution non-uniqueness - the spread of the accepted ln(P) ensemble
      in all.sp. This is not experimental error; it is the range of
      protection profiles that fit the same data. It is treated
      non-parametrically, because the ensemble is routinely multi-modal
      and a Gaussian summary of it would be misleading.

Inputs:
    Arrays of measured or fitted values, with replicate or ensemble axes.

Outputs:
    Metric dictionaries and significance verdicts, all NaN-safe.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

import numpy as np
from scipy import stats as sps

from .util import quiet_nan


# ─────────────────────────────────────────────────────────────────────────────
# Agreement metrics (mirrors python/compare_results.py:calculate_metrics)
# ─────────────────────────────────────────────────────────────────────────────

def comparison_metrics(
    true_values: np.ndarray,
    pred_values: np.ndarray,
    exclude_threshold: float | None = None,
) -> dict[str, Any]:
    """
    Agreement between a reference profile and a fitted one.

    NaN in either vector is dropped pairwise. When *exclude_threshold* is
    given, reference residues at or below it are also dropped: ln(P) values
    that low exchange faster than HDX-MS can resolve, so including them
    inflates agreement with values that were never really measured.
    """
    true_values = np.asarray(true_values, dtype=float)
    pred_values = np.asarray(pred_values, dtype=float)
    if true_values.shape != pred_values.shape:
        raise ValueError(
            f"Shape mismatch: reference {true_values.shape} vs fitted {pred_values.shape}"
        )

    excluded = np.zeros(true_values.shape, dtype=bool)
    if exclude_threshold is not None:
        excluded = (true_values <= exclude_threshold) & ~np.isnan(true_values)

    valid = ~(np.isnan(true_values) | np.isnan(pred_values)) & ~excluded
    t, p = true_values[valid], pred_values[valid]

    out: dict[str, Any] = {
        "n_valid": int(valid.sum()),
        "n_total": int(true_values.size),
        "n_excluded_fast": int(excluded.sum()),
        "excluded_positions": (np.where(excluded)[0] + 1).tolist(),
    }
    if t.size == 0:
        out.update({k: None for k in
                    ("mae", "rmse", "r2", "pearson", "pearson_p",
                     "spearman", "spearman_p", "bias", "ttest_p")})
        out["residuals"] = []
        return out

    residuals = p - t
    out["mae"] = float(np.mean(np.abs(residuals)))
    out["rmse"] = float(np.sqrt(np.mean(residuals ** 2)))
    out["bias"] = float(np.mean(residuals))
    out["residuals"] = residuals.tolist()

    ss_res = float(np.sum(residuals ** 2))
    ss_tot = float(np.sum((t - t.mean()) ** 2))
    out["r2"] = float(1.0 - ss_res / ss_tot) if ss_tot > 0 else None

    if t.size >= 3:
        pear = sps.pearsonr(t, p)
        spear = sps.spearmanr(t, p)
        out["pearson"], out["pearson_p"] = float(pear[0]), float(pear[1])
        out["spearman"], out["spearman_p"] = float(spear[0]), float(spear[1])
    else:
        out["pearson"] = out["pearson_p"] = out["spearman"] = out["spearman_p"] = None

    if residuals.size > 1:
        out["ttest_p"] = float(sps.ttest_1samp(residuals, 0.0).pvalue)
    else:
        out["ttest_p"] = None
    return out


# ─────────────────────────────────────────────────────────────────────────────
# Solution-ensemble statistics
# ─────────────────────────────────────────────────────────────────────────────

DEFAULT_PERCENTILES = (10.0, 25.0, 50.0, 75.0, 90.0)


def ensemble_summary(
    ensemble: np.ndarray,
    percentiles: tuple[float, ...] = DEFAULT_PERCENTILES,
    sentinel: float = -1.0,
) -> dict[str, Any]:
    """
    Per-residue percentiles of an accepted-solution ensemble.

    Sentinel values (-1, meaning 'not optimised') are masked out rather
    than averaged in, so a proline never contributes a spurious low value
    to a band.
    """
    arr = np.asarray(ensemble, dtype=float)
    masked = np.where(arr == sentinel, np.nan, arr)
    out: dict[str, Any] = {"n_solutions": int(arr.shape[0])}
    with quiet_nan():
        for q in percentiles:
            out[f"p{q:g}"] = np.nanpercentile(masked, q, axis=0).tolist()
        out["mean"] = np.nanmean(masked, axis=0).tolist()
        out["sd"] = np.nanstd(masked, axis=0, ddof=1).tolist() if arr.shape[0] > 1 else None
        out["min"] = np.nanmin(masked, axis=0).tolist()
        out["max"] = np.nanmax(masked, axis=0).tolist()
        out["iqr"] = (
            np.nanpercentile(masked, 75, axis=0) - np.nanpercentile(masked, 25, axis=0)
        ).tolist()
    return out


@dataclass
class EnsembleDelta:
    """Per-residue difference between two solution ensembles."""

    delta: np.ndarray            # median of the bootstrap difference distribution
    ci_low: np.ndarray
    ci_high: np.ndarray
    p_two_sided: np.ndarray      # bootstrap sign-consistency, 0 = always same sign
    significant: np.ndarray      # CI excludes zero and |delta| exceeds the floor
    n_boot: int
    ci_level: float
    effect_floor: float


def bootstrap_ensemble_delta(
    ensemble_a: np.ndarray,
    ensemble_b: np.ndarray,
    n_boot: int = 2000,
    ci_level: float = 0.95,
    effect_floor: float = 0.0,
    seed: int = 0,
    sentinel: float = -1.0,
) -> EnsembleDelta:
    """
    Non-parametric per-residue difference between two ln(P) ensembles.

    Both ensembles are resampled with replacement and the difference of
    their means is recorded, giving a distribution that reflects how much
    the comparison depends on which solutions the optimiser happened to
    accept. A residue is called significant when the confidence interval
    excludes zero *and* the median difference exceeds *effect_floor* - a
    statistically resolvable difference below the resolution of the method
    is not a biological finding.

    Note this quantifies fit non-uniqueness, not experimental error; a
    residue can be 'significant' here and still rest on a single peptide.
    """
    a = np.where(np.asarray(ensemble_a, float) == sentinel, np.nan, np.asarray(ensemble_a, float))
    b = np.where(np.asarray(ensemble_b, float) == sentinel, np.nan, np.asarray(ensemble_b, float))
    if a.shape[1] != b.shape[1]:
        raise ValueError(
            f"Ensembles cover different residue counts: {a.shape[1]} vs {b.shape[1]}"
        )

    rng = np.random.default_rng(seed)
    n_res = a.shape[1]
    draws = np.empty((n_boot, n_res), dtype=float)
    idx_a = rng.integers(0, a.shape[0], size=(n_boot, a.shape[0]))
    idx_b = rng.integers(0, b.shape[0], size=(n_boot, b.shape[0]))
    with quiet_nan():
        for k in range(n_boot):
            draws[k] = np.nanmean(b[idx_b[k]], axis=0) - np.nanmean(a[idx_a[k]], axis=0)

        alpha = (1.0 - ci_level) / 2.0
        delta = np.nanmedian(draws, axis=0)
        lo = np.nanpercentile(draws, 100 * alpha, axis=0)
        hi = np.nanpercentile(draws, 100 * (1 - alpha), axis=0)
        frac_pos = np.nanmean(draws > 0, axis=0)
        p_two = 2.0 * np.minimum(frac_pos, 1.0 - frac_pos)

    excludes_zero = (lo > 0) | (hi < 0)
    significant = excludes_zero & (np.abs(delta) >= effect_floor) & np.isfinite(delta)

    return EnsembleDelta(
        delta=delta, ci_low=lo, ci_high=hi, p_two_sided=p_two,
        significant=significant, n_boot=n_boot, ci_level=ci_level,
        effect_floor=effect_floor,
    )


def gaussian_delta(
    mean_a: np.ndarray, sd_a: np.ndarray, n_a: int,
    mean_b: np.ndarray, sd_b: np.ndarray, n_b: int,
    ci_level: float = 0.95,
) -> dict[str, Any]:
    """
    Normal-approximation difference of two ln(P) summaries.

    Offered as a fast alternative to the bootstrap, and clearly labelled as
    an approximation: it assumes each ensemble is adequately described by a
    mean and a standard deviation, which multi-modal ensembles are not.
    """
    mean_a, sd_a = np.asarray(mean_a, float), np.asarray(sd_a, float)
    mean_b, sd_b = np.asarray(mean_b, float), np.asarray(sd_b, float)
    delta = mean_b - mean_a
    se = np.sqrt(sd_a ** 2 / max(n_a, 1) + sd_b ** 2 / max(n_b, 1))
    z = sps.norm.ppf(1.0 - (1.0 - ci_level) / 2.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        stat = np.where(se > 0, delta / se, np.nan)
        p = 2.0 * (1.0 - sps.norm.cdf(np.abs(stat)))
    return {
        "delta": delta,
        "se": se,
        "ci_low": delta - z * se,
        "ci_high": delta + z * se,
        "p_value": p,
        "method": "normal approximation",
    }


# ─────────────────────────────────────────────────────────────────────────────
# Peptide-level differential significance
# ─────────────────────────────────────────────────────────────────────────────

@dataclass
class SignificanceResult:
    """Outcome of a differential-uptake significance assessment."""

    delta: np.ndarray                 # [n_pep, n_times] or [n_pep] when summed
    critical: float | np.ndarray      # global confidence limit
    p_value: np.ndarray | None
    significant: np.ndarray
    method: str
    pooled_sd: float | None = None
    dof: float | None = None
    details: dict[str, Any] = field(default_factory=dict)

    def as_dict(self) -> dict[str, Any]:
        return {
            "delta": _to_list(self.delta),
            "critical": _to_list(self.critical),
            "p_value": None if self.p_value is None else _to_list(self.p_value),
            "significant": _to_list(self.significant),
            "method": self.method,
            "pooled_sd": self.pooled_sd,
            "dof": self.dof,
            **self.details,
        }


def _to_list(value: Any) -> Any:
    if isinstance(value, np.ndarray):
        return np.where(np.isfinite(value), value, None).tolist() if value.dtype.kind == "f" else value.tolist()
    if isinstance(value, (np.floating, np.integer)):
        return value.item()
    return value


def pooled_standard_deviation(
    sd_a: np.ndarray, n_a: np.ndarray,
    sd_b: np.ndarray, n_b: np.ndarray,
) -> tuple[float, float]:
    """
    Pool replicate standard deviations across every peptide and timepoint.

    Returns ``(pooled_sd, degrees_of_freedom)``. Pooling globally is what
    makes the hybrid test robust: individual peptide/timepoint cells carry
    only a handful of replicates, so their own SD is a poor variance
    estimate, whereas the instrument's reproducibility is well estimated
    across the whole dataset.
    """
    sds = np.concatenate([np.asarray(sd_a, float).ravel(), np.asarray(sd_b, float).ravel()])
    ns = np.concatenate([np.asarray(n_a, float).ravel(), np.asarray(n_b, float).ravel()])
    ok = np.isfinite(sds) & np.isfinite(ns) & (ns >= 2)
    if not ok.any():
        return float("nan"), 0.0
    dof = float(np.sum(ns[ok] - 1))
    var = float(np.sum((ns[ok] - 1) * sds[ok] ** 2) / dof) if dof > 0 else float("nan")
    return float(np.sqrt(var)), dof


def hybrid_significance(
    uptake_a: np.ndarray,
    uptake_b: np.ndarray,
    confidence: float = 0.98,
    alpha: float = 0.05,
    sum_over_time: bool = False,
) -> SignificanceResult:
    """
    Hybrid significance test for differential uptake.

    Implements the two-condition rule of Hageman & Weis (Anal. Chem. 2019):
    a difference is reported only when it both exceeds a globally pooled
    confidence limit and passes its own Welch two-sample t-test. Requiring
    both controls the false positives that a bare per-peptide t-test
    produces across hundreds of simultaneous comparisons, without the
    over-conservatism of a fully corrected global test.

    Parameters
    ----------
    uptake_a, uptake_b:
        Replicate-resolved uptake, shape ``[n_peptides, n_times, n_reps]``.
        The replicate axis may be ragged in the sense of containing NaN.
    confidence:
        Confidence level of the global limit; 0.98 is the published default.
    alpha:
        Significance level of the per-comparison t-test.
    sum_over_time:
        Test the uptake summed across all labelling times instead of each
        timepoint separately - the common way to draw one Woods plot for a
        whole experiment.
    """
    a = np.asarray(uptake_a, dtype=float)
    b = np.asarray(uptake_b, dtype=float)
    if a.shape[:2] != b.shape[:2]:
        raise ValueError(
            f"States cover different peptide/timepoint grids: {a.shape[:2]} vs {b.shape[:2]}"
        )

    n_a = np.sum(np.isfinite(a), axis=2).astype(float)
    n_b = np.sum(np.isfinite(b), axis=2).astype(float)
    sd_a = _nan_sd(a)
    sd_b = _nan_sd(b)
    mean_a = _nan_mean(a)
    mean_b = _nan_mean(b)

    pooled_sd, dof = pooled_standard_deviation(sd_a, n_a, sd_b, n_b)
    if not np.isfinite(pooled_sd) or dof <= 0:
        raise ValueError(
            "The hybrid test needs at least two replicates for some "
            "peptide/timepoint combinations; none were found."
        )

    t_crit = float(sps.t.ppf(1.0 - (1.0 - confidence) / 2.0, dof))

    if sum_over_time:
        usable = np.isfinite(mean_b - mean_a)
        delta = np.nansum(np.where(usable, mean_b - mean_a, 0.0), axis=1)
        n_times = np.sum(usable, axis=1)
        # Variance of a sum of independent per-timepoint means.
        with np.errstate(divide="ignore", invalid="ignore"):
            per_cell_var = pooled_sd ** 2 * (1.0 / n_a + 1.0 / n_b)
        summed_se = np.sqrt(np.nansum(np.where(usable, per_cell_var, 0.0), axis=1))
        critical = t_crit * summed_se
        delta = np.where(n_times > 0, delta, np.nan)

        crossed = replicates_are_crossed(a) and replicates_are_crossed(b)
        if crossed:
            # Replicates span the whole time course, so each replicate has its
            # own summed uptake and a two-sample test on those sums is valid.
            p_value = _welch_p_sum(a, b)
            design = "replicates crossed with time (summed within replicate)"
        else:
            # Replicates are nested within timepoint - the usual DynamX layout,
            # where each acquisition file covers a single exposure. No replicate
            # spans the time course, so the summed difference is tested against
            # the pooled variance instead.
            with np.errstate(divide="ignore", invalid="ignore"):
                t_stat = np.where(summed_se > 0, delta / summed_se, np.nan)
            p_value = 2.0 * sps.t.sf(np.abs(t_stat), dof)
            design = "replicates nested within timepoint (pooled-variance test on the sum)"

        significant = (np.abs(delta) > critical) & (p_value < alpha) & (n_times > 0)
        details = {"n_timepoints_used": n_times.tolist(), "replicate_design": design}
    else:
        delta = mean_b - mean_a
        with np.errstate(divide="ignore", invalid="ignore"):
            se = pooled_sd * np.sqrt(1.0 / n_a + 1.0 / n_b)
        critical = t_crit * se
        p_value = _welch_p(a, b)
        significant = (np.abs(delta) > critical) & (p_value < alpha)
        details = {"n_replicates_a": n_a.tolist(), "n_replicates_b": n_b.tolist()}

    significant = significant & np.isfinite(delta)

    return SignificanceResult(
        delta=delta,
        critical=critical,
        p_value=p_value,
        significant=significant,
        method=f"hybrid ({confidence:.0%} pooled limit AND Welch t-test p<{alpha})",
        pooled_sd=pooled_sd,
        dof=dof,
        details=details,
    )


def threshold_significance(
    delta: np.ndarray,
    threshold: float,
) -> SignificanceResult:
    """
    Fixed-threshold significance, for datasets without replicates.

    The only defensible fallback when replicate spread is unavailable: the
    user states the smallest difference they are prepared to believe, and
    the app applies it without inventing a statistical claim.
    """
    delta = np.asarray(delta, dtype=float)
    significant = np.isfinite(delta) & (np.abs(delta) > float(threshold))
    return SignificanceResult(
        delta=delta,
        critical=float(threshold),
        p_value=None,
        significant=significant,
        method=f"fixed threshold |delta| > {threshold:g} (no replicate statistics)",
    )


def _nan_mean(x: np.ndarray) -> np.ndarray:
    with np.errstate(invalid="ignore"):
        out = np.full(x.shape[:2], np.nan)
        counts = np.sum(np.isfinite(x), axis=2)
        sums = np.nansum(x, axis=2)
        np.divide(sums, counts, out=out, where=counts > 0)
    return out


def _nan_sd(x: np.ndarray) -> np.ndarray:
    counts = np.sum(np.isfinite(x), axis=2)
    mean = _nan_mean(x)
    dev = x - mean[:, :, None]
    with np.errstate(invalid="ignore"):
        ss = np.nansum(dev ** 2, axis=2)
    out = np.full(x.shape[:2], np.nan)
    np.divide(ss, np.maximum(counts - 1, 1), out=out, where=counts >= 2)
    return np.sqrt(out)


def replicates_are_crossed(x: np.ndarray) -> bool:
    """
    Decide whether replicates span the time course or sit inside one timepoint.

    DynamX acquisitions are usually named per exposure, so a given file
    reports only one labelling time; replicates are then nested within
    timepoint and cannot be summed across it. When a replicate does cover
    several timepoints the design is crossed and per-replicate summing is
    the stronger test. Judged on the median replicate, so a stray file does
    not flip the design.
    """
    present = np.isfinite(x).any(axis=0)          # [n_times, n_reps]
    per_replicate = present.sum(axis=0)           # timepoints seen by each replicate
    used = per_replicate[per_replicate > 0]
    return bool(used.size and float(np.median(used)) > 1.5)


def _welch_p(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Per peptide/timepoint Welch t-test p-value, NaN where undecidable."""
    n_pep, n_time = a.shape[:2]
    out = np.full((n_pep, n_time), np.nan)
    for i in range(n_pep):
        for j in range(n_time):
            xa = a[i, j][np.isfinite(a[i, j])]
            xb = b[i, j][np.isfinite(b[i, j])]
            if xa.size >= 2 and xb.size >= 2:
                out[i, j] = sps.ttest_ind(xa, xb, equal_var=False).pvalue
    return out


def _welch_p_sum(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """
    Welch t-test on the per-replicate sum across timepoints.

    Only meaningful for a crossed design. A replicate is used only when it
    covers every timepoint the peptide has data for, so partial series
    cannot masquerade as smaller total uptake.
    """
    n_pep, n_time, _ = a.shape
    out = np.full(n_pep, np.nan)
    for i in range(n_pep):
        ok_a = np.isfinite(a[i])                    # [n_times, n_reps]
        ok_b = np.isfinite(b[i])
        times_used = ok_a.any(axis=1) & ok_b.any(axis=1)
        if not times_used.any():
            continue
        complete_a = ok_a[times_used].all(axis=0)
        complete_b = ok_b[times_used].all(axis=0)
        xa = a[i][times_used][:, complete_a].sum(axis=0)
        xb = b[i][times_used][:, complete_b].sum(axis=0)
        if xa.size >= 2 and xb.size >= 2:
            out[i] = sps.ttest_ind(xa, xb, equal_var=False).pvalue
    return out


def benjamini_hochberg(p_values: np.ndarray, alpha: float = 0.05) -> np.ndarray:
    """
    Benjamini-Hochberg adjusted p-values, NaN-safe.

    Offered alongside the hybrid test for users who prefer an explicit
    false-discovery-rate control over the pooled-limit convention.
    """
    p = np.asarray(p_values, dtype=float)
    flat = p.ravel()
    finite = np.isfinite(flat)
    out = np.full(flat.shape, np.nan)
    vals = flat[finite]
    if vals.size == 0:
        return out.reshape(p.shape)
    order = np.argsort(vals)
    ranked = vals[order]
    m = ranked.size
    adjusted = ranked * m / np.arange(1, m + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    result = np.empty(m)
    result[order] = np.clip(adjusted, 0.0, 1.0)
    out[finite] = result
    return out.reshape(p.shape)
