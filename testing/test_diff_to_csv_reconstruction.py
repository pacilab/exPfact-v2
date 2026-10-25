"""
Check that the recorded fit costs can be rebuilt from the .diff files.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    The optimizer's cost (Cost_no_harm in <out>_all_scores.csv) is the sum of
    squared residuals over every measured point divided by the number of
    peptides; a .diff file holds each peptide's mean squared residual over its
    measured time points. So for every replicate

        Cost_no_harm = sum_i diff_i * n_measured_i / n_peptides

    which with no missing data is mean(diff) * n_timepoints. A small fit, with
    one missing measurement, is run and the identity checked per replicate.

Run with:  python -m pytest testing -q
"""
import os
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
PY = os.path.join(HERE, "..", "python")

SEQ = "MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGK"
PEPTIDES = [(1, 10), (5, 15), (8, 20), (12, 24), (18, 30), (22, 34), (26, 40), (30, 48)]
TIMES = [0.0083, 0.05, 0.5, 3.0, 24.0]


def _write_inputs(folder):
    rng = np.random.default_rng(1)
    uptake = np.array([np.sort(rng.uniform(0.2, 0.95, len(TIMES))) * (b - a) for a, b in PEPTIDES])
    uptake[2, 1] = np.nan    # one missing measurement
    with open(os.path.join(folder, "p.seq"), "w") as f:
        f.write(SEQ)
    with open(os.path.join(folder, "p.ass"), "w") as f:
        for i, (a, b) in enumerate(PEPTIDES, 1):
            f.write(f"{i} {a} {b}\n")
    np.savetxt(os.path.join(folder, "p.dexp"), np.column_stack([TIMES, uptake.T]))
    return uptake


def test_costs_rebuild_from_diff_files():
    with tempfile.TemporaryDirectory() as tmp:
        uptake = _write_inputs(tmp)
        r = subprocess.run([sys.executable, os.path.join(PY, "exPfact.py"), "--dexp", "p.dexp", "--ass", "p.ass",
                            "--seq", "p.seq", "--temp", "298", "--pH", "7", "--out", "fit", "--rep", "3",
                            "--ncores", "1", "--rand", "20", "--seed", "4"],
                           cwd=tmp, capture_output=True, text=True)
        assert r.returncode == 0, r.stdout[-2000:] + r.stderr[-2000:]
        scores = pd.read_csv(os.path.join(tmp, "fit_all_scores.csv"))
        kept = scores[scores["Status"] == "converged"]
        assert len(kept) > 0
        n_measured = np.isfinite(uptake).sum(axis=1)
        for _, row in kept.iterrows():
            diff = np.loadtxt(os.path.join(tmp, f"fit{int(row['Replicate'])}.diff"))[:, 1]
            rebuilt = float(np.sum(diff * n_measured) / len(PEPTIDES))
            np.testing.assert_allclose(rebuilt, row["Cost_no_harm"], rtol=1e-6)
