"""
ExPfact Cross-Validation

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Performs leave-one-out cross-validation (LOOCV) across a range of
    harmonic penalty values (lambda) to determine model generalizability
    for HDX-MS protection factor fitting. For each lambda, each time point
    is held out in turn, exPfact is refit on the remaining data via
    exPfact.run(), and the train/test error is accumulated.

Inputs:
    --dexp   experimental D-uptake file
    --ass    peptide assignment (.list/.ass) file
    --temp   temperature in Kelvin
    --pH     solution pH
    --seq    sequence file
    (alternatively, a single JSON configuration file path as sys.argv[1])

    Or, in place of --dexp/--ass:
    --dynamix         path to a DynamX CSV file
    --dynamix_format  'cluster' (raw per-charge-state data, Center/z/MHP
                       columns) or 'state' (already-aggregated, plain
                       Uptake column). Default 'cluster'.
    --state           experimental state to use (auto-selected if the CSV
                       has only one)
    --norm_method      1=theoretical MaxUptake x D2O%, 2=fully deuterated
                       reference, 3=no normalization (raw Da)
    --d2o_perc        D2O% of the labeling buffer (required for norm_method 1)
    --input_time_unit time unit in the DynamX CSV ('sec', 'min', or 'hr';
                       default 'min')

Outputs:
    CVtest2.res: one row per lambda with lambda, mean training error, and
    mean test error. Intermediate per-fold .pfact/.Dpred/.diff files are
    written and then removed.
"""

from exPfact import run
from read import (
    read_assignments, read_seq, read_dexp, read_pfact, read_configuration,
    read_dynamix, read_dynamix_state, get_dynamix_states,
)
from calc_dpred import calculate_dpred
from kint import calculate_kint_for_sequence
from logger import log

import numpy as np
import os
import argparse
import sys
from typing import Tuple


# Define lambda range: 15 values log-spaced from 1e-15 to 1e-1
lambdas: np.ndarray = np.logspace(-15, -1, 15, endpoint=True)


def loo_dataset(dexp: np.ndarray, time_points: np.ndarray, k: int) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Split experimental data by leaving out time point k."""
    dexp_train = np.delete(dexp, k, axis=1)
    times_train = np.delete(time_points, k)
    dexp_test = dexp[:, k]
    times_test = np.array([time_points[k]])
    return dexp_train, times_train, dexp_test, times_test


def loo_crossval(
    dexp: np.ndarray,
    time_points: np.ndarray,
    ass: np.ndarray,
    lam: float,
    pH: float,
    temp: float,
    seq: str,
    res1: int,
    resn: int,
    absolute_uptake: bool = False
) -> Tuple[float, float]:
    """Perform leave-one-out cross-validation for a single lambda."""
    cv_train = 0.0
    cv_test = 0.0
    kint, _ = calculate_kint_for_sequence(res1, resn, seq, temp, pH)

    for k in range(len(time_points)):
        out_file = f"CVout.rm{k}"
        dexp_train, times_train, dexp_test, times_test = loo_dataset(dexp, time_points, k)

        run(
            base_dir=os.getcwd(),
            dexp=dexp_train,
            assignments=ass,
            pfact=None,
            random_steps=None,
            time_points=times_train,
            harmonic_term=lam,
            output_file=out_file,
            tolerance=1e-10,
            weights=None,
            pH=pH,
            temperature=temp,
            seq=seq,
            res1=res1,
            resn=resn,
            absolute_uptake=absolute_uptake,
        )

        pfact = read_pfact(out_file + ".pfact")
        dpred_test = calculate_dpred(pfact, times_test, kint, ass, 1,
                                     0 if absolute_uptake else 1)
        mask = ~np.isnan(dexp_test)
        cost_test = np.mean([(pred - exp) ** 2 for pred, exp in zip(dpred_test[mask], dexp_test[mask])])

        diff = np.loadtxt(out_file + ".diff")
        train_error = diff[1] if diff.ndim == 1 else np.sum(diff[:, 1])

        cv_train += train_error
        cv_test += cost_test

        for ext in [".Dpred", ".diff", ".pfact"]:
            try:
                os.remove(out_file + ext)
            except FileNotFoundError:
                pass

    n = len(time_points)
    return cv_train / n, cv_test / n


def cross_validate(
    dexp: np.ndarray,
    time_points: np.ndarray,
    ass: np.ndarray,
    lambdas: np.ndarray,
    pH: float,
    temp: float,
    seq: str,
    res1: int,
    resn: int,
    absolute_uptake: bool = False
) -> None:
    """Run LOOCV for each lambda value and write results."""
    with open("CVtest2.res", "w") as fout:
        for lam in lambdas:
            log.info("Calculating at lambda = %.2e" % lam)
            CVtrain, CVtest = loo_crossval(dexp, time_points, ass, lam, pH, temp, seq, res1, resn,
                                           absolute_uptake=absolute_uptake)
            fout.write(f"{lam:.5e} {CVtrain:.6f} {CVtest:.6f}\n")


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description="Perform LOOCV for exPfact.")
    parser.add_argument("--dexp", help="Path to experimental D-uptake file")
    parser.add_argument("--ass", help="Path to assignment (.list) file")
    parser.add_argument("--temp", help="Temperature in Kelvin", type=float)
    parser.add_argument("--pH", help="Solution pH. Used as-is (no D2O/pD correction applied internally) -- if your pH-meter reading needs correction (e.g. pD = pH_read + 0.4), apply it before passing this value.", type=float)
    parser.add_argument("--seq", help="Path to sequence file")
    parser.add_argument("--dynamix", type=str, default=None, help="Path to DynamX CSV file (replaces --dexp + --ass)")
    parser.add_argument("--dynamix_format", choices=["cluster", "state"], default="cluster", help="DynamX CSV format: 'cluster' (raw per-charge-state data) or 'state' (already-aggregated Uptake column). Default: cluster")
    parser.add_argument("--state", type=str, default=None, help="State name to use from DynamX file (required with --dynamix if it contains multiple states)")
    parser.add_argument("--norm_method", choices=["1", "2", "3"], default=None, help="Normalization method for DynamX: 1=theoretical MaxUptake×D2O%%, 2=fully deuterated reference, 3=no normalization (raw Da)")
    parser.add_argument("--d2o_perc", type=float, default=None, help="D2O%% of labeling buffer (required for --norm_method 1)")
    parser.add_argument("--input_time_unit", choices=["sec", "min", "hr"], default="min", help="Time unit in DynamX CSV (default: min)")

    dexp: np.ndarray
    time_points: np.ndarray
    ass: np.ndarray
    temp: float
    pH: float
    seq: str
    res1: int
    resn: int
    opts = None

    if len(sys.argv) > 1 and sys.argv[1].endswith(".json"):
        config = read_configuration(sys.argv[1])
        dexp = config["dexp"]
        time_points = config["times"]
        ass = config["assignments"]
        temp = config["temperature"]
        pH = config["pH"]
        seq = read_seq(os.path.join(config["base"], config["seq_file"]))
        res1 = 1
        resn = len(seq)
    else:
        opts = parser.parse_args()

        if not all([opts.temp, opts.pH, opts.seq]):
            log.error("Missing required arguments: --temp, --pH, --seq")
            sys.exit(1)

        if opts.dynamix:
            # --- DynamX mode: parse CSV in-memory, no intermediate files ---
            if not opts.norm_method:
                log.error("--norm_method is required when using --dynamix")
                sys.exit(1)
            if opts.norm_method == "1" and opts.d2o_perc is None:
                log.error("--d2o_perc is required when using --norm_method 1")
                sys.exit(1)

            state = opts.state
            if not state:
                available = get_dynamix_states(opts.dynamix)
                if len(available) == 1:
                    state = available[0]
                    log.info(f"DynamX: auto-selected single state '{state}'")
                else:
                    log.error(f"--state is required when the DynamX file contains multiple states: {available}")
                    sys.exit(1)

            reader = read_dynamix_state if opts.dynamix_format == "state" else read_dynamix
            dexp, time_points, ass, _ = reader(
                opts.dynamix, state, opts.norm_method,
                opts.d2o_perc, opts.input_time_unit or "min", "hr",
            )
            log.info(f"DynamX mode ({opts.dynamix_format}): loaded state '{state}' from '{opts.dynamix}' "
                     f"({dexp.shape[0]} peptides, {dexp.shape[1]} timepoints)")
        elif opts.dexp and opts.ass:
            dexp, time_points = read_dexp(opts.dexp)
            ass = read_assignments(opts.ass)
        else:
            log.error("Missing required arguments: either --dynamix, or both --dexp and --ass")
            sys.exit(1)

        temp = float(opts.temp)
        pH = float(opts.pH)
        seq = read_seq(opts.seq)
        res1 = 1
        resn = len(seq)

    # Uptake scale follows the normalization, as in exPfact.py: --norm_method 3
    # supplies raw daltons, and cross-validation has no back-exchange mode, so
    # such a run is fitted as absolute uptake with no back-exchange term.
    absolute_uptake = opts is not None and opts.norm_method == "3"
    if absolute_uptake:
        # norm_method 2 consumes the final DynamX timepoint as the fully deuterated
        # reference; norm_method 3 returns it as an ordinary column. It is not a
        # labelling point, so fitting it -- and holding it out as one of the LOOCV
        # folds -- is meaningless. Drop it, leaving the same kinetic series that a
        # back-exchange-corrected fit would use.
        if dexp.shape[1] > 1:
            dexp = dexp[:, :-1]
            time_points = time_points[:-1]
            log.info(
                f"[ABS] Dropped the final timepoint (fully deuterated control) from "
                f"the cross-validated series: {len(time_points)} labelling timepoints "
                f"remain."
            )
        log.warning(
            "[ABS] --norm_method 3: fitting ABSOLUTE uptake (Da) with no "
            "back-exchange term. lnP is biased upward and the reported errors "
            "are in Da^2, so they are not comparable with normalized runs."
        )

    log.info("Running cross-validation on input data.")
    cross_validate(dexp, time_points, ass, lambdas, pH, temp, seq, res1, resn,
                   absolute_uptake=absolute_uptake)
