"""
DIVE - scientific correctness tests.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    These tests check the claims DIVE makes about its own numbers,
    not merely that the code runs:

    * recomputing the forward model reproduces the .Dpred a run wrote,
      which validates the whole chain (loader, assignments, kint, kback,
      tau, kernel) against ground truth the fit itself produced;
    * the Poisson-binomial envelope equals the reference combinatorial
      implementation in the ExPfact core;
    * the hybrid significance test finds nothing when a state is compared
      with itself, and finds a known perturbation where it was planted;
    * the ensemble bootstrap reports no difference between identical
      ensembles.

Inputs:  ExPfact result folders under results/ (skipped when absent).
Outputs: pytest results.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

BACKEND = Path(__file__).resolve().parents[1]
if str(BACKEND) not in sys.path:
    sys.path.insert(0, str(BACKEND))

from core import differential as diff  # noqa: E402
from core import recompute as rc  # noqa: E402
from core import stats  # noqa: E402
from core.dynamx import read_replicates  # noqa: E402
from core.envelopes import poisson_binomial  # noqa: E402
from core.loaders import load_run, is_run_folder  # noqa: E402

PROJECT_ROOT = BACKEND.parents[1]
RESULTS = PROJECT_ROOT / "results" / "expfact_2"

#: Runs used as fixtures, covering both the plain and back-exchange paths.
CANDIDATES = [
    RESULTS / "gb1" / "no_bx_no_reg",
    RESULTS / "gb1" / "yes_bx_no_reg",
    RESULTS / "gb1" / "yes_bx_yes_reg" / "stage4",
    RESULTS / "1ubq" / "no_bx_no_reg",
    RESULTS / "EEHEE" / "yes_bx_no_reg",
]
AVAILABLE = [p for p in CANDIDATES if is_run_folder(p)]

requires_results = pytest.mark.skipif(
    not AVAILABLE, reason="no ExPfact result folders available in this checkout"
)


@requires_results
@pytest.mark.parametrize("run_dir", AVAILABLE, ids=lambda p: f"{p.parent.name}/{p.name}")
def test_forward_model_reproduces_stored_predictions(run_dir: Path) -> None:
    """
    Re-evaluating the forward model must reproduce the run's own .Dpred.

    This is the strongest available check: the run wrote those predictions
    itself, so agreement means every input DIVE reconstructed - the
    ln(P) vector, the peptide assignments, the intrinsic and back-exchange
    rates, tau, and the exclusion conventions - matches what the fit used.
    """
    bundle = load_run(run_dir)
    assert bundle.best_dpred is not None, "run has no stored predictions"

    is_bx = bool(bundle.settings.get("bx_correct")) and bundle.tau_hr is not None
    ctx = rc.build_context(bundle, need_kback=is_bx)

    if is_bx:
        predicted = rc.predict_da_bx(
            bundle.best_lnp, bundle.tau_hr, ctx,
            bundle.assignments, bundle.best_dpred_times_hr,
        )
    else:
        predicted = rc.predict_fraction(
            bundle.best_lnp, ctx, bundle.assignments, bundle.best_dpred_times_hr,
        )

    deviation = float(np.nanmax(np.abs(predicted - bundle.best_dpred)))
    assert deviation < 1e-4, (
        f"recomputed prediction differs from the stored one by {deviation:.3g}"
    )


@requires_results
@pytest.mark.parametrize("run_dir", AVAILABLE, ids=lambda p: f"{p.parent.name}/{p.name}")
def test_kint_reference_is_recovered_not_assumed(run_dir: Path) -> None:
    """The reference model, absent from the settings file, is inferred from output."""
    bundle = load_run(run_dir)
    reference, residual = rc.infer_kint_reference(bundle)
    assert reference in rc.KINT_REFERENCES
    assert residual is not None and residual < 1e-3


@requires_results
@pytest.mark.parametrize("run_dir", AVAILABLE, ids=lambda p: f"{p.parent.name}/{p.name}")
def test_reconstructed_measurements_align_with_predictions(run_dir: Path) -> None:
    """
    The reconstructed measured matrix must line up with the predicted one.

    A mismatch means the preprocessing replay diverged from what the fit
    did, which would silently misalign every measured-vs-predicted plot.
    """
    bundle = load_run(run_dir)
    if bundle.experimental is None or bundle.best_dpred is None:
        pytest.skip("run lacks a reachable experimental source")
    assert bundle.experimental.dexp.shape == bundle.best_dpred.shape
    assert np.allclose(
        bundle.experimental.times_hr, bundle.best_dpred_times_hr, rtol=1e-6,
    )


def test_poisson_binomial_matches_reference_implementation() -> None:
    """
    The O(n^2) envelope equals the ExPfact core's O(2^n) enumeration.

    DIVE computes the deuteration distribution by convolution rather
    than by enumerating subsets; the two must agree exactly, since the
    convolution is what makes long peptides tractable.
    """
    isenv = pytest.importorskip("isenv_functions")
    rng = np.random.default_rng(11)
    kint = rng.uniform(1.0, 60.0, 7)
    lnp = rng.uniform(0.0, 9.0, 7)
    t = 0.08

    probabilities = np.array(
        [isenv.single_deuterium_uptake(t, kint[j], lnp[j]) for j in range(len(kint))]
    )
    mine = poisson_binomial(probabilities)
    reference = np.array([isenv.probability_uptake(k, t, kint, lnp) for k in range(len(kint) + 1)])

    assert np.allclose(mine[: len(reference)], reference, atol=1e-12)
    assert np.isclose(mine.sum(), 1.0)


def test_poisson_binomial_is_a_distribution() -> None:
    """Degenerate inputs still produce a normalised distribution."""
    assert np.allclose(poisson_binomial(np.array([])), [1.0])
    assert np.allclose(poisson_binomial(np.array([1.0, 1.0])), [0.0, 0.0, 1.0])
    assert np.allclose(poisson_binomial(np.array([0.0, 0.0])), [1.0, 0.0, 0.0])


# ── significance testing ─────────────────────────────────────────────────────

GB1_CSV = RESULTS / "gb1" / "GB1.csv"
requires_dynamx = pytest.mark.skipif(
    not GB1_CSV.is_file(), reason="no DynamX export available in this checkout"
)


@requires_dynamx
def test_hybrid_test_finds_nothing_between_a_state_and_itself() -> None:
    """A state compared with itself must yield no significant differences."""
    data = read_replicates(GB1_CSV, "GB1", "min")
    for summed in (False, True):
        result = stats.hybrid_significance(data.uptake, data.uptake, sum_over_time=summed)
        assert int(np.nansum(result.significant)) == 0


@requires_dynamx
def test_hybrid_test_detects_a_shift_it_should_and_ignores_one_it_should_not() -> None:
    """
    A shift well above the replicate noise is found; one well below is not.

    This pins both error directions at once: the test must have power, and
    it must not manufacture significance from measurement scatter.
    """
    data = read_replicates(GB1_CSV, "GB1", "min")

    large = stats.hybrid_significance(data.uptake, data.uptake + 0.5, sum_over_time=True)
    assert int(np.nansum(large.significant)) == large.significant.size

    tiny = stats.hybrid_significance(data.uptake, data.uptake + 0.005, sum_over_time=True)
    assert int(np.nansum(tiny.significant)) == 0


@requires_dynamx
def test_replicate_design_is_detected() -> None:
    """
    DynamX acquisitions are per-exposure, so the design is nested.

    Getting this wrong would let the summed test treat single-timepoint
    acquisitions as complete replicate series.
    """
    data = read_replicates(GB1_CSV, "GB1", "min")
    assert stats.replicates_are_crossed(data.uptake) is False


def test_threshold_test_requires_an_explicit_threshold() -> None:
    """Without replicates the app must not invent a statistical claim."""
    delta = np.array([0.1, 0.6, -0.9, np.nan])
    result = stats.threshold_significance(delta, 0.5)
    assert result.significant.tolist() == [False, True, True, False]
    assert result.p_value is None


def test_bootstrap_reports_no_difference_between_identical_ensembles() -> None:
    """Identical ensembles must produce no significant residues."""
    rng = np.random.default_rng(5)
    ensemble = rng.normal(6.0, 1.5, (40, 60))
    result = stats.bootstrap_ensemble_delta(ensemble, ensemble.copy(), n_boot=400)
    assert int(result.significant.sum()) == 0


def test_bootstrap_detects_a_uniform_offset() -> None:
    """A clear offset must be found at every residue."""
    rng = np.random.default_rng(6)
    ensemble = rng.normal(6.0, 1.0, (40, 60))
    result = stats.bootstrap_ensemble_delta(ensemble, ensemble + 3.0, n_boot=400)
    assert int(result.significant.sum()) == 60
    assert np.allclose(result.delta, 3.0, atol=0.3)


def test_effect_floor_suppresses_resolvable_but_meaningless_differences() -> None:
    """A statistically clear difference below the effect floor is not reported."""
    rng = np.random.default_rng(7)
    ensemble = rng.normal(6.0, 0.05, (200, 20))
    shifted = ensemble + 0.1
    without_floor = stats.bootstrap_ensemble_delta(ensemble, shifted, n_boot=300)
    with_floor = stats.bootstrap_ensemble_delta(
        ensemble, shifted, n_boot=300, effect_floor=1.0,
    )
    assert int(without_floor.significant.sum()) > 0
    assert int(with_floor.significant.sum()) == 0


def test_benjamini_hochberg_is_monotone_and_nan_safe() -> None:
    p = np.array([0.001, 0.01, 0.03, np.nan, 0.5])
    adjusted = stats.benjamini_hochberg(p)
    finite = adjusted[np.isfinite(adjusted)]
    assert np.all(np.diff(np.sort(finite)) >= -1e-12)
    assert np.isnan(adjusted[3])
    assert np.all(finite <= 1.0)


# ── differential guardrails ──────────────────────────────────────────────────

@requires_results
def test_incompatible_states_are_refused_with_options() -> None:
    """
    Differencing incommensurable states must fail loudly, not silently.

    A fractional and a raw-dalton run produce a difference with no physical
    meaning; the caller has to be told what differs and offered a way out.
    """
    fractional = RESULTS / "gb1" / "no_bx_no_reg"
    absolute = RESULTS / "gb1" / "yes_bx_no_reg"
    if not (is_run_folder(fractional) and is_run_folder(absolute)):
        pytest.skip("required fixture runs are unavailable")

    with pytest.raises(diff.IncompatibleStatesError) as caught:
        diff.differential_uptake([
            {"kind": "run", "path": str(fractional)},
            {"kind": "run", "path": str(absolute)},
        ])
    fields = {conflict["field"] for conflict in caught.value.conflicts}
    assert "scale" in fields
    assert caught.value.options, "the user must be offered a way to reconcile"


@requires_results
def test_identical_sources_give_a_zero_measured_difference() -> None:
    """
    Two fits of the same measurements must differ by exactly zero.

    Any drift here would mean the peptide or timepoint alignment is wrong.
    """
    a = RESULTS / "gb1" / "no_bx_no_reg"
    b = RESULTS / "gb1" / "no_bx_no_reg_yes_harm"
    if not (is_run_folder(a) and is_run_folder(b)):
        pytest.skip("required fixture runs are unavailable")

    result = diff.differential_uptake([
        {"kind": "run", "path": str(a), "label": "a"},
        {"kind": "run", "path": str(b), "label": "b"},
    ])
    delta = np.array(
        [np.nan if v is None else v for v in result["comparisons"][0]["summed"]["delta"]],
        dtype=float,
    )
    assert float(np.nanmax(np.abs(delta))) == 0.0
    assert int(np.nansum(result["comparisons"][0]["summed"]["significant"])) == 0


@requires_results
def test_peptides_unique_to_one_state_are_reported_not_dropped_silently() -> None:
    """State-unique peptides must be surfaced so coverage is not overstated."""
    a = RESULTS / "gb1" / "no_bx_no_reg"
    b = RESULTS / "gb1" / "no_bx_no_reg_yes_harm"
    if not (is_run_folder(a) and is_run_folder(b)):
        pytest.skip("required fixture runs are unavailable")
    result = diff.differential_uptake([
        {"kind": "run", "path": str(a), "label": "a"},
        {"kind": "run", "path": str(b), "label": "b"},
    ])
    assert "unique_peptides" in result
    assert set(result["unique_peptides"]) == {"a", "b"}


@requires_results
def test_unresolved_residues_are_excluded_from_the_verdict() -> None:
    """A difference between two undetermined values is never called significant."""
    a = RESULTS / "gb1" / "no_bx_no_reg"
    b = RESULTS / "gb1" / "no_bx_no_reg_yes_harm"
    if not (is_run_folder(a) and is_run_folder(b)):
        pytest.skip("required fixture runs are unavailable")
    result = diff.differential_protection(
        [{"kind": "run", "path": str(a)}, {"kind": "run", "path": str(b)}], n_boot=300,
    )
    comparison = result["comparisons"][0]
    significant = np.array(comparison["significant"], dtype=bool)
    reportable = np.array(comparison["reportable"], dtype=bool)
    assert not np.any(significant & ~reportable)


# ── unit handling ────────────────────────────────────────────────────────────

def test_non_exchangeable_sentinels_never_become_measurements() -> None:
    """The -1 sentinel must propagate as a gap, never as a value of -1."""
    from core.units import convert_protection

    values = np.array([-1.0, 5.0, 12.0])
    for unit, kwargs in [
        ("lnP", {}), ("log10P", {}), ("dG_kJ", {"temperature": 300.0}),
        ("dG_kcal", {"temperature": 300.0}),
    ]:
        converted = convert_protection(values, unit, **kwargs)
        assert np.isnan(converted[0]), f"sentinel survived conversion to {unit}"
        assert np.all(np.isfinite(converted[1:]))


def test_free_energy_conversion_is_linear_through_the_origin() -> None:
    """Differences must transform with the same factor as absolute values."""
    from core.units import convert_protection, protection_scale_factor

    factor = protection_scale_factor("dG_kJ", 298.15)
    values = np.array([2.0, 7.0])
    converted = convert_protection(values, "dG_kJ", 298.15)
    assert np.allclose(converted, values * factor)
    assert np.isclose(converted[1] - converted[0], (values[1] - values[0]) * factor)
