"""
Regression tests for uptake scale, missing data and input validation.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Covers: an ExPfact 2 (absolute Da) .dexp -> HXMS -> .dexp round trip with
the default scale; noisy absolute predictions not clipped to 1; exact
replicate matching in descriptive_statistics; assignment validation; and a
fit whose replicate seeds make it reproducible from its settings file.

Run with:  python -m pytest testing -q
"""
import os
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
PY = os.path.join(HERE, "..", "python")
sys.path.insert(0, PY)

from ExPfact_to_HXMS import convert_expfact_to_hxms  # noqa: E402
from HXMS_to_ExPfact import read_hxms_file, write_ass_and_dexp_files  # noqa: E402
from validation import InputError, validate_assignments, validate_times  # noqa: E402
from write import write_dpred  # noqa: E402

SEQ = "MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGK"
PEPTIDES = [(1, 10), (5, 15), (8, 20), (12, 24), (18, 30), (22, 34), (26, 40), (30, 48)]
TIMES = [0.0083, 0.05, 0.5, 3.0, 24.0]


def _write_inputs(folder, uptake):
    with open(os.path.join(folder, "p.seq"), "w") as f:
        f.write(SEQ)
    with open(os.path.join(folder, "p.ass"), "w") as f:
        for i, (a, b) in enumerate(PEPTIDES, 1):
            f.write(f"{i} {a} {b}\n")
    np.savetxt(os.path.join(folder, "p.dexp"), np.column_stack([TIMES, uptake.T]))
    with open(os.path.join(folder, "p_meta.txt"), "w") as f:
        f.write("PROTEIN_NAME: P\nPROTEIN_STATE: apo\nTEMPERATURE(K): 298\npH(READ): 7\n"
                "D2O_SATURATION: 0.9\n")


def _absolute_uptake():
    rng = np.random.default_rng(0)
    out = np.zeros((len(PEPTIDES), len(TIMES)))
    for i, (a, b) in enumerate(PEPTIDES):
        n = b - a  # amides after the N-terminal one (ignoring prolines is fine here)
        out[i] = np.sort(rng.uniform(0.2, 0.95, len(TIMES))) * n
    return out


def test_absolute_da_hxms_round_trip_keeps_values():
    uptake = _absolute_uptake()
    assert uptake.max() > 1.0
    with tempfile.TemporaryDirectory() as tmp:
        _write_inputs(tmp, uptake)
        hx = os.path.join(tmp, "p.hxms")
        convert_expfact_to_hxms(ass_path=os.path.join(tmp, "p.ass"), dexp_path=os.path.join(tmp, "p.dexp"),
                                seq_path=os.path.join(tmp, "p.seq"), meta_path=os.path.join(tmp, "p_meta.txt"),
                                out_path=hx)
        data = read_hxms_file(hx)
        prefix = os.path.join(tmp, "rt")
        write_ass_and_dexp_files(data, prefix)
        back = np.loadtxt(prefix + ".dexp")[:, 1:].T
        assert back.shape == uptake.shape
        np.testing.assert_allclose(back, uptake, atol=1e-4)


def test_noisy_absolute_prediction_is_not_clipped_to_one():
    dpred = np.array([[0.5, 4.0, 7.9], [0.2, 2.0, 3.5]])
    with tempfile.TemporaryDirectory() as tmp:
        out = os.path.join(tmp, "n")
        np.random.seed(1)
        write_dpred(out, dpred, [0.1, 1.0, 10.0], eps=0.1, upper=np.array([9.0, 4.0]))
        noisy = np.loadtxt(out + ".Dpred")[:, 1:].T
    assert noisy.max() > 1.0
    assert np.all(noisy[0] <= 9.0) and np.all(noisy[1] <= 4.0) and np.all(noisy >= 0)
    assert np.abs(noisy - dpred).max() < 0.6


def test_statistics_match_only_this_runs_replicates():
    with tempfile.TemporaryDirectory() as tmp:
        for name, cost in (("run1", 0.3), ("run2", 0.1), ("other_run3", 0.0), ("run_extra", 0.0)):
            with open(os.path.join(tmp, name + ".diff"), "w") as f:
                f.write(f"1 {cost}\n2 {cost}\n")
            with open(os.path.join(tmp, name + ".pfact"), "w") as f:
                f.write("1 -1\n2 3.0\n")
        r = subprocess.run([sys.executable, os.path.join(PY, "descriptive_statistics.py"), "--res", "run",
                            "--top", "100"], cwd=tmp, capture_output=True, text=True)
        assert r.returncode == 0, r.stderr
        listed = [line.split()[0] for line in open(os.path.join(tmp, "diff.list"))]
        assert listed == ["run2.diff", "run1.diff"]
        r = subprocess.run([sys.executable, os.path.join(PY, "descriptive_statistics.py"), "--res", ""],
                           cwd=tmp, capture_output=True, text=True)
        assert r.returncode != 0


@pytest.mark.parametrize("ass", [
    np.array([[1, 0, 5]]),          # start below 1
    np.array([[1, 5, 4]]),          # end before start
    np.array([[1, 40, 51]]),        # beyond the sequence
    np.array([[1, 3, 3]]),          # nothing left after N-terminal exclusion
    np.array([[1, 1, 5], [1, 2, 6]]),  # duplicate index
])
def test_bad_assignments_are_rejected(ass):
    with pytest.raises(InputError):
        validate_assignments(ass, 50, 1)


def test_bad_times_are_rejected():
    for t in ([1.0, 0.5], [0.0, 0.0, 1.0], [-1.0, 2.0], [np.nan]):
        with pytest.raises(InputError):
            validate_times(np.array(t))


def test_fit_replays_from_settings_and_records_status():
    uptake = _absolute_uptake()
    with tempfile.TemporaryDirectory() as tmp:
        _write_inputs(tmp, uptake)
        cmd = [sys.executable, os.path.join(PY, "exPfact.py"), "--dexp", "p.dexp", "--ass", "p.ass",
               "--seq", "p.seq", "--temp", "298", "--pH", "7", "--out", "fit", "--rep", "2",
               "--ncores", "1", "--rand", "20", "--seed", "11", "--kint-reference", "PDLA"]
        r = subprocess.run(cmd, cwd=tmp, capture_output=True, text=True)
        assert r.returncode == 0, r.stdout[-2000:] + r.stderr[-2000:]
        first = pd.read_csv(os.path.join(tmp, "fit_all_scores.csv"))
        assert {"Seed", "Status"} <= set(first.columns)
        settings = open(os.path.join(tmp, "fit_settings.txt")).read()
        assert "kint reference: PDLA" in settings and "Base seed: 11" in settings
        r = subprocess.run([sys.executable, os.path.join(PY, "exPfact.py"), "fit_settings.txt"], cwd=tmp,
                           capture_output=True, text=True)
        assert r.returncode == 0, r.stdout[-2000:] + r.stderr[-2000:]
        second = pd.read_csv(os.path.join(tmp, "fit_all_scores.csv"))
        np.testing.assert_allclose(first["Cost_no_harm"], second["Cost_no_harm"], rtol=1e-9)
        assert list(first["Seed"]) == list(second["Seed"])


def test_pfact_zero_is_a_real_value_and_minus_one_the_sentinel():
    from read import read_pfact
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "p.pfact")
        with open(path, "w") as f:
            f.write("# header\n1 -1\n2 0.0\n3 4.5\n\n4 -1\n")
        np.testing.assert_array_equal(read_pfact(path), [-1.0, 0.0, 4.5, -1.0])


@pytest.mark.parametrize("body", [
    "2 3.0\n3 4.0\n",           # does not start at residue 1
    "1 3.0\n3 4.0\n",           # gap
    "1 3.0\n1 4.0\n",           # duplicate
    "1 3.0\n2\n",               # missing value column
])
def test_pfact_residue_numbering_is_checked(body):
    from read import read_pfact
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "p.pfact")
        with open(path, "w") as f:
            f.write(body)
        with pytest.raises(InputError):
            read_pfact(path)


def test_unconverged_replicate_writes_no_files(monkeypatch):
    import exPfact
    real_fit = exPfact.fit_pfact

    def unconverged_fit(*args, **kwargs):
        res = real_fit(*args, **kwargs)
        res.success = False
        res.message = "ABNORMAL_TERMINATION_IN_LNSRCH"
        return res

    monkeypatch.setattr(exPfact, "fit_pfact", unconverged_fit)
    uptake = _absolute_uptake()
    with tempfile.TemporaryDirectory() as tmp:
        out = os.path.join(tmp, "fit1")
        ass = np.array([[i, a, b] for i, (a, b) in enumerate(PEPTIDES, 1)])
        rep, cost_h, cost, _tau, info = exPfact.run(
            tmp, uptake, ass, None, None, np.array(TIMES), 0.0, out, 1e-6, None,
            7.0, 298.0, SEQ, 1, len(SEQ), seed=3)
        assert info["finite"] and not info["converged"]
        assert np.isfinite(cost)                      # cost is still reported in _all_scores.csv
        assert not any(os.path.exists(out + ext) for ext in (".pfact", ".Dpred", ".diff"))


def test_statistics_skip_unconverged_replicates():
    with tempfile.TemporaryDirectory() as tmp:
        for name, cost in (("run1", 0.3), ("run2", 0.1)):
            with open(os.path.join(tmp, name + ".diff"), "w") as f:
                f.write(f"1 {cost}\n2 {cost}\n")
            with open(os.path.join(tmp, name + ".pfact"), "w") as f:
                f.write("1 -1\n2 3.0\n")
        pd.DataFrame({"Replicate": [1, 2, 3], "Cost_with_harm": [0.3, 0.1, 0.01],
                      "Cost_no_harm": [0.3, 0.1, 0.01], "Seed": [1, 2, 3],
                      "Status": ["converged", "converged", "not_converged"],
                      "Nfev": [1, 1, 1], "Message": ["", "", ""]}).to_csv(
            os.path.join(tmp, "run_all_scores.csv"), index=False)
        r = subprocess.run([sys.executable, os.path.join(PY, "descriptive_statistics.py"), "--res", "run",
                            "--top", "100"], cwd=tmp, capture_output=True, text=True)
        assert r.returncode == 0, r.stderr
        listed = [line.split()[0] for line in open(os.path.join(tmp, "diff.list"))]
        assert listed == ["run2.diff", "run1.diff"]
