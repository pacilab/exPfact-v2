"""
DIVE - API contract tests.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    Checks that every endpoint answers, that its payload carries the
    fields the frontend reads, and that non-finite values cross the wire
    as null rather than as numbers. A NaN silently becoming 0 would turn
    "not measured" into "measured as zero", so it is tested explicitly.

Inputs:  ExPfact result folders under results/ (skipped when absent).
Outputs: pytest results.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

BACKEND = Path(__file__).resolve().parents[1]
if str(BACKEND) not in sys.path:
    sys.path.insert(0, str(BACKEND))

from fastapi.testclient import TestClient  # noqa: E402

import main  # noqa: E402
from core.loaders import is_run_folder  # noqa: E402

PROJECT_ROOT = BACKEND.parents[1]
RESULTS = PROJECT_ROOT / "results" / "expfact_2"
PLAIN = RESULTS / "gb1" / "no_bx_no_reg"
HARMONIC = RESULTS / "gb1" / "no_bx_no_reg_yes_harm"
BX = RESULTS / "gb1" / "yes_bx_no_reg"

requires_results = pytest.mark.skipif(
    not is_run_folder(PLAIN), reason="no ExPfact result folders available in this checkout"
)


@pytest.fixture(scope="module")
def client() -> TestClient:
    return TestClient(main.app)


def test_health_reports_core_capabilities(client: TestClient) -> None:
    body = client.get("/api/health").json()
    assert body["status"] == "ok"
    assert "cython_forward_model" in body
    assert Path(body["expfact_python"]).is_dir()


@requires_results
def test_scan_finds_runs_and_annealing_sets(client: TestClient) -> None:
    body = client.post("/api/scan", json={"path": str(RESULTS / "gb1")}).json()
    kinds = {entry["kind"] for entry in body["entries"]}
    assert "run" in kinds
    assert all(entry["relpath"] for entry in body["entries"])


@requires_results
@pytest.mark.parametrize(
    "endpoint,body",
    [
        ("/api/run", {"path": str(PLAIN)}),
        ("/api/absolute/profile", {"path": str(PLAIN), "unit": "dG_kcal"}),
        ("/api/absolute/uptake", {"path": str(PLAIN), "peptide_rows": [0, 1]}),
        ("/api/absolute/fit-quality", {"path": str(PLAIN)}),
        ("/api/absolute/ensemble", {"path": str(PLAIN)}),
        ("/api/absolute/coverage", {"path": str(PLAIN)}),
        ("/api/absolute/envelope", {"path": str(PLAIN), "peptide_row": 4, "charge": 2}),
    ],
)
def test_absolute_endpoints_answer(client: TestClient, endpoint: str, body: dict) -> None:
    response = client.post(endpoint, json=body)
    assert response.status_code == 200, response.text


@requires_results
def test_back_exchange_is_available_only_for_corrected_runs(client: TestClient) -> None:
    if is_run_folder(BX):
        assert client.post("/api/absolute/back-exchange", json={"path": str(BX)}).status_code == 200
    assert client.post("/api/absolute/back-exchange", json={"path": str(PLAIN)}).status_code == 400


@requires_results
def test_non_finite_values_are_serialised_as_null(client: TestClient) -> None:
    """
    NaN must reach the client as null.

    JSON has no NaN; coercing it to a number would present a gap in the
    data as a measurement.
    """
    raw = client.post("/api/absolute/profile", json={"path": str(PLAIN)}).text
    assert "NaN" not in raw and "Infinity" not in raw
    payload = json.loads(raw)
    band = payload["bands"]["p10"]
    assert any(value is None for value in band), "expected gaps at non-exchangeable residues"


@requires_results
def test_mismatched_states_return_a_structured_conflict(client: TestClient) -> None:
    if not is_run_folder(BX):
        pytest.skip("back-exchange fixture unavailable")
    response = client.post("/api/differential/uptake", json={
        "states": [{"path": str(PLAIN)}, {"path": str(BX)}],
    })
    assert response.status_code == 409
    detail = response.json()["detail"]
    assert detail["conflicts"] and detail["options"]


@requires_results
def test_differential_endpoints_answer_for_comparable_states(client: TestClient) -> None:
    if not is_run_folder(HARMONIC):
        pytest.skip("second fixture run unavailable")
    states = [{"path": str(PLAIN), "label": "a"}, {"path": str(HARMONIC), "label": "b"}]
    assert client.post(
        "/api/differential/uptake", json={"states": states}
    ).status_code == 200
    assert client.post(
        "/api/differential/protection", json={"states": states, "n_boot": 200}
    ).status_code == 200
    assert client.post(
        "/api/differential/matrix", json={"states": states}
    ).status_code == 200


@requires_results
def test_exports_are_downloadable(client: TestClient) -> None:
    csv = client.post("/api/export/profile.csv", json={"path": str(PLAIN)})
    assert csv.status_code == 200
    assert "attachment" in csv.headers["content-disposition"]
    assert csv.text.splitlines()[0].startswith("residue,amino_acid,status")

    report = client.post("/api/export/run-report.txt", json={"path": str(PLAIN)})
    assert report.status_code == 200
    assert "DIVE run report" in report.text


def test_unknown_run_folder_is_rejected_clearly(client: TestClient) -> None:
    response = client.post("/api/run", json={"path": str(PROJECT_ROOT)})
    assert response.status_code == 400
    assert "ExPfact result folder" in response.json()["detail"]
