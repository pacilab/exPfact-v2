"""
DIVE - tests for the replicate-ensemble analyses.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    Two kinds of check. Synthetic cases pin down each rule on data whose
    answer is known by construction. Real runs check the chain end to end:
    re-scoring every replicate must give back the optimiser's own recorded
    cost, and on GR1 the analysis must reproduce the numbers of the ExPfact 2
    ensemble study it implements (results/clustering/claude, step 2).
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

BACKEND = Path(__file__).resolve().parents[1]
if str(BACKEND) not in sys.path:
    sys.path.insert(0, str(BACKEND))

from core import identifiability as ident  # noqa: E402
from core.loaders import is_run_folder, load_run  # noqa: E402
from core.replicates import load_replicates, native_predictor  # noqa: E402

PROJECT_ROOT = BACKEND.parents[1]
_ADIR = PROJECT_ROOT / "results" / "analysis_distrubution_22_09_2026"
# the benchmark folder was renamed nmr_benchmarks -> all_software; accept either
BENCH = next((d for d in (_ADIR / "all_software", _ADIR / "nmr_benchmarks") if d.is_dir()),
             _ADIR / "all_software")
GR1 = BENCH / "expfact_v2_inputs" / "GR1" / "anneal_bx_maxd" / "stage4"
GR1_NMR = BENCH / "compare_between_all" / "GR1" / "GR1_NMR_lnP.pfact"
UBQ_MAXD_CORR = PROJECT_ROOT / "results" / "new_results_15_9_26" / "maxd_corr" / "ubiquitin"

requires_gr1 = pytest.mark.skipif(not is_run_folder(GR1), reason="GR1 benchmark run not present")
requires_ubq = pytest.mark.skipif(
    not is_run_folder(UBQ_MAXD_CORR), reason="ubiquitin maxd_corr run not present"
)


# ─────────────────────────────────────────────────────────────────────────────
# Synthetic
# ─────────────────────────────────────────────────────────────────────────────

def test_modes_separate_two_camps_and_merge_one():
    rng = np.random.default_rng(0)
    two = np.concatenate([rng.normal(4, 0.3, 600), rng.normal(9, 0.3, 400)])
    lab = ident.modes_with_labels(two)
    assert lab.max() == 1
    assert abs(np.mean(lab == 0) - 0.6) < 0.02

    one = rng.normal(6, 0.6, 1000)
    assert ident.modes_with_labels(one).max() == 0


def test_small_pile_is_other_and_close_piles_merge():
    rng = np.random.default_rng(1)
    # a 5% pile is below the camp floor: its runs are "other", not pushed into the far camp
    tiny = np.concatenate([rng.normal(4, 0.2, 950), rng.normal(12, 0.2, 50)])
    lab = ident.modes_with_labels(tiny)
    assert lab.max() == 0
    assert np.all(lab[950:] == ident.OTHER) and np.all(lab[:950] == 0)
    # a pile 0.6 ln P away is below the separation floor: one camp
    close = np.concatenate([rng.normal(4, 0.15, 500), rng.normal(4.6, 0.15, 500)])
    lab = ident.modes_with_labels(close)
    assert lab.max() == 0 and not np.any(lab == ident.OTHER)


def test_camp_value_is_a_real_run_value():
    rng = np.random.default_rng(4)
    v = np.concatenate([rng.normal(4, 0.3, 600), rng.normal(9, 0.3, 400)])
    camps = ident.camp_summaries(v, ident.modes_with_labels(v), 0.0, 20.0)
    for c in camps:
        assert np.any(np.isclose(v, c["centre"], atol=0, rtol=0))
    assert ident.medoid_1d(np.array([7.0, 7.1, 7.2, 7.4])) == 7.1


def test_class_rules():
    rng = np.random.default_rng(5)

    def cls(v):
        v = np.clip(v, 0.0, 20.0)
        lab = ident.modes_with_labels(v)
        return ident.classify_residue(v, ident.camp_summaries(v, lab, 0.0, 20.0))

    # pinned only when a camp on a bound holds more than 70% of the runs
    assert cls(np.r_[np.zeros(800), rng.normal(6, 0.3, 200)]) == "pinned"
    assert cls(np.r_[np.zeros(370), rng.normal(2.4, 0.2, 630)]) == "split"
    # determined when >= 70% of runs agree (±1 ln P), even with a second camp
    assert cls(np.r_[rng.normal(6.6, 0.2, 850), rng.normal(8.6, 0.2, 150)]) == "determined"
    assert cls(np.r_[rng.normal(12.3, 0.2, 500), rng.normal(8.9, 0.2, 500)]) == "split"
    # one camp, runs not agreeing
    assert cls(rng.uniform(2, 14, 1000)) in ("broad", "split")


def test_bootstrap_keeps_indistinguishable_runs_only():
    rng = np.random.default_rng(2)
    n_pep = 60
    base = rng.gamma(2.0, 0.05, n_pep)
    twins = base + rng.normal(0, 0.01, (20, n_pep))          # same fit, peptide noise
    worse = base + 0.2                                         # worse on every peptide
    ssr = np.vstack([base, twins, worse[None, :].repeat(5, 0)])
    counts = ident.bootstrap_counts(n_pep, 2000)
    p = ident.p_beats(ssr, ssr[0], counts)
    assert np.all(p[1:21] > 0.05)
    assert np.all(p[21:] == 0.0)


def test_medoid_is_the_central_run():
    x = np.array([[0.0, 0.0], [1.0, 0.0], [2.0, 0.0], [10.0, 0.0]])
    assert ident.medoid_of(ident.pairwise_distances(x)) in (1, 2)


def test_cramers_v_bounds():
    a = np.array([0, 1] * 50)
    assert ident.cramers_v(a, a) == pytest.approx(1.0)
    rng = np.random.default_rng(3)
    assert ident.cramers_v(rng.integers(0, 2, 5000), rng.integers(0, 2, 5000)) < 0.05


def test_censoring_floor_is_detected_only_when_it_recurs():
    floored = np.array([5.0] * 19 + list(np.linspace(6, 14, 49)))
    assert ident.detect_floor(floored) == pytest.approx(5.0)
    distinct = np.linspace(2, 12, 18)
    assert ident.detect_floor(distinct) is None
    twice = np.array([5.0, 5.0] + list(np.linspace(6, 14, 40)))
    assert ident.detect_floor(twice) is None


def test_sparse_reference_is_aligned_by_residue(tmp_path):
    ref = tmp_path / "ref.pfact"
    ref.write_text("3 7.5\n5 -1\n9 4.2\n")
    out = ident.read_reference(ref, 10)
    assert out[2] == 7.5 and out[8] == 4.2
    assert np.isnan(out[4]) and np.isnan(out[0])


# ─────────────────────────────────────────────────────────────────────────────
# Real runs
# ─────────────────────────────────────────────────────────────────────────────

@requires_gr1
def test_replicate_scores_reproduce_recorded_cost():
    reps = load_replicates(load_run(GR1))
    assert reps.n_runs == 1000
    assert reps.cost_check is not None and reps.cost_check < 1e-5


@requires_ubq
def test_rescaled_fraction_fit_is_reconstructed():
    """maxd_corr fits a fraction rescaled to daltons by N_j; the loader must replay it."""
    bundle = load_run(UBQ_MAXD_CORR)
    assert bundle.uptake_scale == "Da"
    reps = load_replicates(bundle)
    assert reps.cost_check < 1e-5


@requires_gr1
def test_forward_model_scorer_is_validated():
    predictor = native_predictor(load_run(GR1))
    assert predictor.residual < 1e-5


@requires_gr1
def test_gr1_reproduces_the_ensemble_study():
    a = ident.analyse(load_run(GR1))
    reps = a.reps
    assert a.kept.size == 474
    assert reps.stems[reps.best] == "run_s4_787"
    assert reps.stems[a.medoid] == "run_s4_824"
    assert sum(1 for lab in a.labels.values() if lab.max() > 0) == 27
    assert {c: a.classes.count(c) for c in ("determined", "split", "pinned")} == \
        {"determined": 27, "split": 14, "pinned": 4}

    est = {e["key"]: e for e in ident.estimators(a)}
    assert est["medoid"]["excess_pct"] < 0.2
    # a per-residue average is a profile no run found, and it fits worse than most runs
    assert est["mean_kept"]["runs_fitting_better"] > 0.9
    assert est["mean_kept"]["excess_pct"] == pytest.approx(15.3, abs=0.1)

    locked = {tuple(int(r) for r in g["residues"]) for g in ident.coupling(a)["locked_groups"]}
    assert locked == {(18, 20), (42, 45)}


@requires_gr1
def test_gr1_all_runs_basis():
    a = ident.analyse(load_run(GR1), runs="all")
    assert a.basis.size == 1000 and a.kept.size == 474
    assert a.reps.stems[a.medoid] == "run_s4_824"
    assert {c: a.classes.count(c) for c in ("determined", "split", "pinned")} == \
        {"determined": 25, "split": 16, "pinned": 4}
    row8 = ident.residue_table(a)[7]
    assert [round(m["centre"], 2) for m in row8["modes"]] == [8.91, 12.29]
    assert row8["other"] == pytest.approx(0.09, abs=0.005)
    br = ident.branch_flows(a)
    assert br["n_basis"] == 1000 and all(f["share"] >= ident.FLOW_MIN for f in br["flows"])
    # residue 7's 8.6 camp never continues to residue 8's 12.3 camp
    assert not any(f["from_residue"] == 7 and f["from_mode"] == 1 and f["to_mode"] == 1 for f in br["flows"])


@requires_gr1
def test_gr1_has_no_global_clusters():
    g = ident.global_structure(ident.analyse(load_run(GR1)))
    assert not g["structure_beyond_marginals"]
    assert g["max_observed"] < 0.15


@requires_gr1
@pytest.mark.skipif(not GR1_NMR.is_file(), reason="GR1 NMR reference not present")
def test_gr1_reference_comparison():
    a = ident.analyse(load_run(GR1))
    ref = ident.read_reference(GR1_NMR, a.reps.lnp.shape[1])
    out = ident.reference_comparison(a, ref)
    assert out["floor"] is None
    assert out["n_quantitative"] == 18
    assert out["inside_mode"] == 11
    rows = {r["key"]: r for r in out["estimators"]}
    assert rows["medoid"]["rmse"] == pytest.approx(1.82, abs=0.01)


@requires_gr1
def test_ensemble_api_round_trip():
    from fastapi.testclient import TestClient
    from main import app

    client = TestClient(app)
    body = {"path": str(GR1)}
    for endpoint in ("overview", "coupling", "structure", "branches"):
        r = client.post(f"/api/ensemble/{endpoint}", json=body)
        assert r.status_code == 200, r.text
    r = client.post("/api/ensemble/overview", json={**body, "runs": "all"})
    assert r.status_code == 200 and r.json()["runs"] == "all" and r.json()["n_basis"] == 1000
    assert client.post("/api/ensemble/overview", json={**body, "runs": "some"}).status_code == 422
    r = client.post("/api/ensemble/split-half", json={**body, "n_splits": 4})
    assert r.status_code == 200, r.text
    r = client.post("/api/export/group-table.csv", json=body)
    assert r.status_code == 200 and r.text.startswith("residue,amino_acid,class")
    r = client.post("/api/export/medoid.pfact", json=body)
    assert r.status_code == 200 and len(r.text.splitlines()) == 47
    r = client.post("/api/absolute/profile", json={**body, "unit": "lnP"})
    profile = r.json()
    assert profile["identifiability"]["medoid_run"] == "run_s4_824"
    runs = profile["runs"]
    assert len(runs["profiles"]) == 1000 and runs["stems"][runs["medoid_index"]] == "run_s4_824"
    assert runs["costs"] == sorted(runs["costs"]) and runs["best_index"] == 0
