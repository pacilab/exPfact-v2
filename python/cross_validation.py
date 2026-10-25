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
    --kint-reference      intrinsic-rate reference (3Ala or PDLA), as in the fit
    --n-term-exclude      N-terminal residues excluded per peptide, as in the fit
    --dexp-scale          'Da' (default) or 'fraction' for a 0-1 .dexp
    --out                 output prefix (default 'CV')

    Or, in place of --dexp/--ass:
    --dynamix         path to a DynamX CSV file
    --dynamix_format  'cluster' (raw per-charge-state data, Center/z/MHP
                       columns), 'state' (already-aggregated, plain
                       Uptake column) or 'auto' (default: detect).
    --state           experimental state to use (auto-selected if the CSV
                       has only one)
    --norm_method      1=theoretical MaxUptake x D2O%, 2=fully deuterated
                       reference, 3=no normalization (raw Da)
    --d2o_perc        D2O% of the labeling buffer (required for norm_method 1)
    --input_time_unit time unit in the DynamX CSV ('sec', 'min', or 'hr';
                       default 'min')

Outputs:
    <out>_CVtest.res: one row per lambda with lambda, mean training error,
    and mean test error (folds whose held-out time point has no data are
    skipped). Intermediate per-fold .pfact/.Dpred/.diff files are written
    and then removed.
"""

import numpy as np
import os
import argparse
import sys
from typing import Tuple

from exPfact import run
from read import read_assignments, read_seq, read_dexp, read_pfact, load_dynamix, get_dynamix_states
from calc_dpred import calculate_dpred
from kint import calculate_kint_for_sequence
from validation import validate_dataset
from logger import log


# Define lambda range: 15 values log-spaced from 1e-15 to 1e-1
lambdas: np.ndarray = np.logspace(-15, -1, 15, endpoint=True)


def loo_dataset(dexp: np.ndarray, time_points: np.ndarray, k: int) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Split experimental data by leaving out time point k."""
    dexp_train = np.delete(dexp, k, axis=1)
    times_train = np.delete(time_points, k)
    dexp_test = dexp[:, k]
    times_test = np.array([time_points[k]])
    return dexp_train, times_train, dexp_test, times_test


def _remove_fold_files(out_file: str) -> None:
    for ext in (".Dpred", ".diff", ".pfact"):
        try:
            os.remove(out_file + ext)
        except FileNotFoundError:
            pass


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
    kint_reference: str = "3Ala",
    n_term_exclude: int = 1,
    prefix: str = "CV",
) -> Tuple[float, float]:
    """Perform leave-one-out cross-validation for a single lambda (same model as the fit)."""
    train, test = [], []
    kint, _ = calculate_kint_for_sequence(res1, resn, seq, temp, pH, reference=kint_reference)

    for k in range(len(time_points)):
        dexp_train, times_train, dexp_test, times_test = loo_dataset(dexp, time_points, k)
        mask = ~np.isnan(dexp_test)
        if not mask.any():
            log.warning(f"Fold {k + 1}: the held-out time point has no data; fold skipped.")
            continue
        out_file = f"{prefix}_CVfold.rm{k}"
        _remove_fold_files(out_file)   # never score a file left over from an earlier run
        *_, info = run(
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
            n_term_exclude=n_term_exclude,
            kint_reference=kint_reference,
        )
        if not (info["finite"] and info["converged"]):
            log.warning(f"Fold {k + 1}: the fit failed or did not converge ({info['message']}); "
                        f"fold skipped.")
            continue

        pfact = read_pfact(out_file + ".pfact")
        dpred_test = calculate_dpred(pfact, times_test, kint, ass, n_term_exclude)[:, 0]
        test.append(float(np.mean((dpred_test[mask] - dexp_test[mask]) ** 2)))

        diff = np.loadtxt(out_file + ".diff")
        train.append(float(diff[1] if diff.ndim == 1 else np.nansum(diff[:, 1])))

        _remove_fold_files(out_file)

    if not test:
        return float("nan"), float("nan")
    return float(np.mean(train)), float(np.mean(test))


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
    kint_reference: str = "3Ala",
    n_term_exclude: int = 1,
    prefix: str = "CV",
) -> str:
    """Run LOOCV for each lambda value and write <prefix>_CVtest.res; returns its path."""
    out = f"{prefix}_CVtest.res"
    n = len(lambdas)
    log.info(f"Cross-validation: {n} lambdas x {len(time_points)} folds = "
             f"{n * len(time_points)} fits; results in {out}")
    with open(out, "w") as fout:
        fout.write("# lambda CV_train CV_test\n")
        for i, lam in enumerate(lambdas, 1):
            log.info(f"[{i}/{n}] lambda = {lam:.2e}")
            print(f"Lambda {i}/{n}: {lam:.2e}", flush=True)
            CVtrain, CVtest = loo_crossval(dexp, time_points, ass, lam, pH, temp, seq, res1, resn,
                                           kint_reference, n_term_exclude, prefix)
            fout.write(f"{lam:.5e} {CVtrain:.6f} {CVtest:.6f}\n")
            fout.flush()
    return out


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description="Perform LOOCV for exPfact.")
    parser.add_argument("--dexp", help="Path to experimental D-uptake file")
    parser.add_argument("--ass", help="Path to assignment (.list) file")
    parser.add_argument("--temp", help="Temperature in Kelvin", type=float)
    parser.add_argument("--pH", help="Solution pH. Used as-is (no D2O/pD correction applied internally) -- if your pH-meter reading needs correction (e.g. pD = pH_read + 0.4), apply it before passing this value.", type=float)
    parser.add_argument("--seq", help="Path to sequence file")
    parser.add_argument("--dynamix", type=str, default=None, help="Path to DynamX CSV file (replaces --dexp + --ass)")
    parser.add_argument("--dynamix_format", "--dynamix-format", choices=["auto", "cluster", "state"], default="auto", help="DynamX CSV format: 'cluster', 'state' or 'auto' (detect from the columns, default)")
    parser.add_argument("--state", type=str, default=None, help="State name to use from DynamX file (required with --dynamix if it contains multiple states)")
    parser.add_argument("--norm_method", choices=["1", "2", "3"], default=None, help="Normalization method for DynamX: 1=theoretical MaxUptake×D2O%%, 2=fully deuterated reference, 3=no normalization (raw Da)")
    parser.add_argument("--d2o_perc", type=float, default=None, help="D2O%% of labeling buffer (required for --norm_method 1)")
    parser.add_argument("--input_time_unit", choices=["sec", "min", "hr"], default="min", help="Time unit in DynamX CSV (default: min)")
    parser.add_argument("--dexp-scale", choices=["Da", "fraction"], default="Da", help="Scale of --dexp values (default Da); 'fraction' is rescaled to Da by the amide count")
    parser.add_argument("--kint-reference", choices=["3Ala", "PDLA"], default="3Ala", help="Intrinsic-rate reference, as used in the fit (default 3Ala)")
    parser.add_argument("--n-term-exclude", type=int, default=1, help="N-terminal residues excluded per peptide, as in the fit (default 1)")
    parser.add_argument("--out", default="CV", help="Output prefix (default 'CV' -> CV_CVtest.res)")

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

        dexp, time_points, ass, _, fmt = load_dynamix(
            opts.dynamix, state, opts.norm_method,
            opts.d2o_perc, opts.input_time_unit or "min", "hr", opts.dynamix_format,
        )
        log.info(f"DynamX mode ({fmt}): loaded state '{state}' from '{opts.dynamix}' "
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
    for w in validate_dataset(dexp, time_points, ass, seq, opts.n_term_exclude, None, temp, pH):
        log.warning(w)

    # ExPfact 2 fits absolute uptake (daltons). Fractions (DynamX normalization
    # 1/2, or a 0-1 .dexp) are scaled by each peptide's exchangeable-amide count
    # N_j before fitting, exactly as exPfact.py does.
    fraction = (str(opts.norm_method or "") in ("1", "2")) if opts.dynamix else opts.dexp_scale == "fraction"
    if fraction:
        from calculate import n_amides_per_peptide
        _kint, _ = calculate_kint_for_sequence(res1, resn, seq, temp, pH, reference=opts.kint_reference)
        _nj = n_amides_per_peptide(_kint, np.asarray(ass), opts.n_term_exclude)
        dexp = np.asarray(dexp, dtype=float) * _nj[:, None]
        log.info(f"[scale] fractional uptake rescaled to daltons by "
                 f"N_j ({_nj.min():.0f}-{_nj.max():.0f} amides per peptide)")

    log.info("Running cross-validation on input data.")
    cross_validate(dexp, time_points, ass, lambdas, pH, temp, seq, res1, resn,
                   opts.kint_reference, opts.n_term_exclude, opts.out)
