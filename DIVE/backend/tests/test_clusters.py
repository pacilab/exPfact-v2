"""
DIVE - tests for whole-run clustering and the residue-coupling details.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    The clustering (z-score -> PCA 80 % -> HDBSCAN, column-shuffled null,
    bootstrap Jaccard) must reproduce the ExPfact 2 ensemble study
    (results/clustering/claude/scaled_then_dr.py, method 3) on GR1, GR3 and
    T4 with all runs. Pair and residue details are checked on GR1.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

BACKEND = Path(__file__).resolve().parents[1]
if str(BACKEND) not in sys.path:
    sys.path.insert(0, str(BACKEND))

from core import clustering as cl  # noqa: E402
from core import identifiability as ident  # noqa: E402
from core.loaders import is_run_folder, load_run  # noqa: E402
from tests.test_ensemble import BENCH, GR1, requires_gr1  # noqa: E402

GR3 = BENCH / "expfact_v2_inputs" / "GR3" / "anneal_bx_maxd" / "stage4"
T4 = BENCH / "expfact_v2_inputs" / "T4" / "anneal_bx_maxd" / "stage4"
requires_gr3 = pytest.mark.skipif(not is_run_folder(GR3), reason="GR3 benchmark run not present")
requires_t4 = pytest.mark.skipif(not is_run_folder(T4), reason="T4 benchmark run not present")


def _clusters(path, **kw):
    return cl.run_clustering(ident.analyse(load_run(path), runs="all"), **kw)


def test_min_cluster_size_rule():
    assert [cl.min_cluster_size(n) for n in (100, 500, 1000, 2000)] == [10, 10, 20, 40]


def test_column_shuffle_breaks_rows():
    F = np.arange(200, dtype=float).reshape(50, 4)
    S = cl.column_shuffle(F, np.random.default_rng(0))
    for j in range(4):
        assert sorted(S[:, j]) == sorted(F[:, j])
    assert not all(np.array_equal(np.argsort(S[:, 0]), np.argsort(S[:, j])) for j in range(1, 4))


def test_synthetic_two_groups_found_and_stable():
    rng = np.random.default_rng(3)
    a = rng.normal(0, 1, (300, 6))
    b = rng.normal(0, 1, (60, 6))
    b[:, :2] += 6
    X = np.vstack([a, b])
    Z, _ = cl.zscore(X)
    lab = cl.hdbscan_labels(cl.reduce(Z)[0], cl.min_cluster_size(len(X)))
    assert len(set(lab) - {-1}) == 2
    scores = cl.bootstrap(Z, lab, cl.min_cluster_size(len(X)), cl.PCA_VARIANCE, n_boot=5)
    assert all(np.mean(v) > 0.75 for v in scores.values())


@requires_gr1
def test_gr1_clusters_reproduce_study():
    r = _clusters(GR1)
    assert r["n_clusters"] == 3
    assert [c["runs"] for c in r["clusters"]] == [723, 38, 30]
    assert abs(r["noise_share"] - 0.209) < 0.002
    assert r["pca_components"] == 21
    assert r["null_clusters"] == 0
    assert [round(c["jaccard_mean"], 2) for c in r["clusters"]] == pytest.approx([0.95, 0.89, 0.76], abs=0.01)
    assert [c["centre_run_raw"] for c in r["clusters"]] == [824, 389, 535]
    assert r["verdict"] == "real_local_groups"
    assert all(len(c["jaccard_values"]) == 30 for c in r["clusters"])


@requires_gr1
def test_gr1_small_clusters_defining_residues():
    r = _clusters(GR1)
    d2 = {d["residue"]: d for d in r["clusters"][1]["defining"]}
    d3 = {d["residue"]: d for d in r["clusters"][2]["defining"]}
    assert 23 in d2 and abs(d2[23]["big"] - 9.4) < 0.1 and abs(d2[23]["this"] - 6.6) < 0.1
    assert 22 in d3 and abs(d3[22]["big"] - 10.3) < 0.1 and abs(d3[22]["this"] - 5.3) < 0.1


@requires_gr3
def test_gr3_clusters():
    r = _clusters(GR3)
    assert [c["runs"] for c in r["clusters"]] == [798, 67]
    assert [round(c["jaccard_mean"], 2) for c in r["clusters"]] == pytest.approx([0.98, 0.88], abs=0.01)
    assert {12, 13} <= {d["residue"] for d in r["clusters"][1]["defining"]}


@requires_t4
def test_t4_one_big_cluster():
    r = _clusters(T4)
    assert r["n_clusters"] == 0 and r["one_big_cluster"] and r["verdict"] == "one_crowd"
    assert r["clusters"][0]["runs"] == 1000
    assert r["clusters"][0]["centre_run_raw"] == 451 == r["reported_medoid_run"]
    assert r["clusters"][0]["stability"] is None


@requires_gr1
@requires_gr3
def test_main_cluster_centre_is_reported_medoid():
    for path in (GR1, GR3):
        assert _clusters(path)["clusters"][0]["is_reported_medoid"]


@requires_gr1
def test_bootstrap_off():
    r = _clusters(GR1, n_boot=0)
    assert all(c["jaccard_values"] == [] and c["stability"] is None for c in r["clusters"])


@requires_gr1
def test_pair_detail():
    a = ident.analyse(load_run(GR1), runs="all")
    p = ident.pair_detail(a, 27, 28)
    assert p["r"] == pytest.approx(-0.86, abs=0.03)
    assert p["same_block"]
    assert len(p["values_a"]) == len(p["values_b"]) == len(a.basis)


@requires_gr1
def test_residue_detail_and_coupling_fields():
    a = ident.analyse(load_run(GR1), runs="all")
    d = ident.residue_detail(a, 27)
    assert len(d["values"]) == len(a.basis)
    assert d["partners"] and abs(d["partners"][0]["r"]) >= abs(d["partners"][-1]["r"])
    assert any(28 == q["residue"] for q in d["partners"])
    assert all(p["start"] <= 27 <= p["end"] for p in d["peptides"])
    c = ident.coupling(a)
    n = len(c["residues"])
    assert len(c["blocks"]) == len(c["aa"]) == len(c["classes"]) == n
    assert sorted(c["order_cluster"]) == list(range(n))


@requires_gr1
def test_cluster_api_round_trip():
    from fastapi.testclient import TestClient
    from main import app
    client = TestClient(app)
    body = {"path": str(GR1), "keep_p": 0.05, "runs": "all"}
    r = client.post("/api/ensemble/clusters", json=body)
    assert r.status_code == 200 and r.json()["n_clusters"] == 3
    r = client.post("/api/ensemble/pair", json={**body, "res_a": 27, "res_b": 28})
    assert r.status_code == 200 and r.json()["same_block"]
    r = client.post("/api/ensemble/residue", json={**body, "residue": 27})
    assert r.status_code == 200 and r.json()["residue"] == 27
    r = client.post("/api/export/cluster-table.csv", json=body)
    assert r.status_code == 200 and r.text.count("\n") == 4
    r = client.post("/api/export/cluster-centre.pfact", json={**body, "rank": 1})
    assert r.status_code == 200 and "centre_run389" in r.headers["content-disposition"]
