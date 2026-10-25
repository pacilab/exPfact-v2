"""
ExPfact Descriptive Statistics

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Descriptive statistics tool for protection factor fitting results.
    Selects the top X% best-scoring solutions of one run (ranked by the
    optimizer's cost in <prefix>_all_scores.csv, or by the mean of their
    .diff files for older runs), aggregates their ln(P) profiles from all.sp, and
    computes average/std, median, and min/max protection factors across
    all residues.

Inputs:
    --res   prefix of result files to analyze (e.g., 'out' for out1.diff,
            out1.pfact, etc.)
    --top   percentage (0-100) of best solutions to include (default: 50)

Outputs:
    diff.list (ranked solution list), all.sp (protection factors of the
    top solutions), average.pfact (mean +/- std), median.pfact, and
    minmax.pfact.
"""

import os
import re
import numpy as np
import pandas as pd
from read import read_pfact
from logger import log
from typing import Dict, List
import argparse

def _replicate_diffs(prefix: str) -> List[str]:
    """
    The .diff files of one run: exactly <prefix>.diff (single replicate) or
    <prefix><N>.diff. A substring match would also pick up other runs whose
    names merely contain the prefix (e.g. 'other_run3.diff' for 'run').
    """
    pattern = re.compile(rf"^{re.escape(prefix)}(\d*)\.diff$")
    return sorted((f for f in os.listdir() if pattern.match(f)),
                  key=lambda f: int(pattern.match(f).group(1) or 0))


def _optimizer_costs(prefix: str) -> Dict[str, float]:
    """
    Cost_no_harm per replicate stem from <prefix>_all_scores.csv: the cost the
    optimizer minimised (weighted when weights were used). Failed and
    unconverged replicates (which write no files) are left out. Empty when
    the file is absent (older runs).
    """
    path = f"{prefix}_all_scores.csv"
    if not os.path.isfile(path):
        return {}
    scores = pd.read_csv(path)
    n = len(scores)
    out = {}
    for _, row in scores.iterrows():
        if str(row.get("Status", "converged")) in ("failed", "not_converged"):
            continue
        rep = int(row["Replicate"])
        stem = f"{prefix}{rep}" if n > 1 else prefix
        out[stem] = float(row["Cost_no_harm"])
    return out


def select_top_solutions(out_file: str, top_percent: float) -> None:
    """
    Selects top scoring protection factor (.pfact) files of one run.

    Replicates are ranked by the optimizer's own cost (Cost_no_harm in
    <prefix>_all_scores.csv) when that file exists, otherwise by the mean of
    their .diff file.

    Parameters
    ----------
    out_file : str
        Prefix of result files to consider (e.g., 'out' for out1.diff, out2.diff, etc.)
    top_percent : float
        Percentage (0-100) of best solutions to keep
    """
    if not out_file or not out_file.strip():
        raise ValueError("An output prefix is required (--res); an empty prefix would "
                         "match every .diff file in the folder.")
    if not 0 < top_percent <= 100:
        raise ValueError(f"--top must be in (0, 100]; got {top_percent}.")

    costs = _optimizer_costs(out_file)
    diff_entries = []
    for file in _replicate_diffs(out_file):
        stem = file[:-len(".diff")]
        if not os.path.isfile(stem + ".pfact"):
            log.warning(f"Skipping {file}: no matching {stem}.pfact")
            continue
        if costs:
            if stem not in costs:
                log.warning(f"Skipping {file}: not listed in {out_file}_all_scores.csv "
                            f"(left over from an earlier run?)")
                continue
            diff_entries.append((file, costs[stem]))
            continue
        try:
            diff_data = pd.read_csv(file, header=None, sep="\\s+")
            diff_entries.append((file, float(np.nanmean(diff_data[1]))))
        except Exception as e:
            log.warning(f"Skipping file {file} due to error: {e}")

    if not diff_entries:
        raise FileNotFoundError(
            f"No replicate files found for prefix '{out_file}' in {os.getcwd()} "
            f"(expected {out_file}.diff or {out_file}<N>.diff with matching .pfact files)."
        )

    # Sort files by ascending cost
    sorted_entries = sorted(diff_entries, key=lambda x: x[1])
    n_top = max(1, int(len(sorted_entries) * top_percent / 100))

    with open("diff.list", "w") as f:
        for file, val in sorted_entries:
            f.write(f"{file} {val:.5f}\n")
    log.info(f"Top {n_top} solutions selected from {len(sorted_entries)} total.")

    # Collect protection factors from selected files
    selected_pfactors: List[List[float]] = []
    for file, _ in sorted_entries[:n_top]:
        pfact_file = file.replace(".diff", ".pfact")
        pfactors = read_pfact(pfact_file)
        selected_pfactors.append(pfactors)

    with open("all.sp", "w") as f:
        for row in selected_pfactors:
            f.write(" ".join(f"{val:.5f}" for val in row) + "\n")

    log.info("Top solution protection factors written to all.sp")

def run_descriptive() -> None:
    """
    Computes descriptive statistics (mean, std, median, min, max) across top solutions in all.sp
    and saves the results to respective .pfact summary files.
    """
    allsp = pd.read_csv("all.sp", header=None, sep="\\s+") # \\s+ handles any whitespace. I used it instead of delim_whitespace=True because it will be deprecated in next versions of pandas

    with open("average.pfact", "w") as f:
        for i in range(allsp.shape[1]):
            mean = np.mean(allsp[i])
            std = np.std(allsp[i])
            f.write(f"{i+1}\t{mean:.5f}\t{std:.5f}\n")
    log.info("Average and std dev saved in average.pfact")

    with open("median.pfact", "w") as f:
        for i in range(allsp.shape[1]):
            median = np.median(allsp[i])
            f.write(f"{i+1}\t{median:.5f}\n")
    log.info("Median protection factors saved in median.pfact")

    with open("minmax.pfact", "w") as f:
        for i in range(allsp.shape[1]):
            min_val = np.min(allsp[i])
            max_val = np.max(allsp[i])
            f.write(f"{i+1}\t{min_val:.5f}\t{max_val:.5f}\n")
    log.info("Min/max protection factors saved in minmax.pfact")


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description="Select and analyze top protection factor solutions.")
    parser.add_argument("--res", required=True,
                        help="Prefix of result files to analyze (e.g., 'out', or 'results/run1/out'); "
                             "the summary files are written next to the replicate files")
    parser.add_argument("--top", type=float, default=50.0, help="Top %% of solutions to include [default: 50]")

    opts = parser.parse_args()

    log.info("Running descriptive_statistics.py")
    folder, prefix = os.path.split(opts.res)
    if folder:
        # the replicate files are matched by name inside their folder, and the
        # summary files (diff.list, all.sp, *.pfact) belong next to them
        os.chdir(folder)
    select_top_solutions(prefix, opts.top)
    run_descriptive()
