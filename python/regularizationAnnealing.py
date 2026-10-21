#!/usr/bin/env python3
"""
Regularization Annealing for exPfact

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Runs multiple exPfact.py stages with progressively decreasing
    harmonic penalty, chaining the average.pfact from each stage as the
    warm start for the next. The final stage always uses harm=0 (pure
    data fit). Supports both legacy (.dexp/.ass) and DynamX input, and
    optional back-exchange correction.

Usage:
    python regularizationAnnealing.py --config /path/to/config.json

Config JSON keys:
    base_dir        (str)  Output root directory. Each stage writes to base_dir/stage{N}/
    out_prefix      (str)  Output file prefix (e.g. "run_")
    seq             (str)  Path to .seq file
    temp            (float) Temperature in K
    pH              (float) pH value. Used as-is (no D2O/pD correction applied
                    internally) -- if your pH-meter reading needs correction
                    (e.g. pD = pH_read + 0.4), apply it before passing this value.
    method          (str)  Optimizer: L-BFGS-B | Powell | trust-constr
    lower_bound     (float) Lower ln(P) bound (default 1e-5)
    upper_bound     (float) Upper ln(P) bound (default 20.0)
    ncores          (int)  CPU cores for parallel replicates
    n_term_exclude  (int)  N-terminal residues to exclude (1 or 2)
    tol             (float) Optimizer tolerance
    exclude         (str)  Comma-separated peptide indices to exclude (optional)
    kint_reference  (str)  Intrinsic-rate reference: 3Ala (default) | PDLA
    weights         (str)  Path to a fit weights file (optional)
    interpolate     (bool) Fill missing values by PCHIP interpolation (optional)
    kinetic_fill    (bool) Fill missing values by a 1-phase kinetic fit (optional)
    seed            (int)  Base seed; stage N uses seed + N (optional)

    --- Input mode A: legacy ---
    dexp            (str)  Path to .dexp file
    ass             (str)  Path to .ass file
    dexp_scale      (str)  "Da" (default) | "fraction"

    --- Input mode B: DynamX ---
    dynamix         (str)  Path to DynamX CSV file
    state           (str)  State name
    norm_method     (str)  "1" | "2" | "3"
    d2o_perc        (float) D2O% for norm_method=1 (optional)
    input_time_unit (str)  sec | min | hr (default: min)
    dynamix_format  (str)  auto (default) | cluster | state

    --- Back-exchange correction (optional) ---
    bx_correct      (bool) Enable back-exchange correction (default: false)
    bx_mode         (str)  "maxd" (default) | "joint"
    bx_joint_drop_last (bool) Joint mode: leave the last timepoint out of the fit
    quench_ph       (float) pH at quench (e.g. 2.5)
    quench_temp     (float) Temperature at quench in K (e.g. 273.15)
    maxd            (str)  Path to .mxd file (optional; omit to use last timepoint)
    tau_lower       (float) Lower bound for tau in hours (optional)
    tau_upper       (float) Upper bound for tau in hours (optional)

    stages: list of dicts, each with:
        harm  (float)      Harmonic penalty for this stage
        std   (float|null) Perturbation std. null = random start (stage 1)
        rand  (int)        Random search steps (only for stage 1, std=null)
        rep   (int)        Number of replicates
        top   (float)      Top % of replicates kept for averaging

Inputs:
    --config: path to a JSON config file (keys documented above).

Outputs:
    base_dir/stage<N>/ directories, each containing the exPfact.py
    output for that stage (including average.pfact used as the warm
    start for the next stage).
"""

import argparse
import json
import subprocess
import sys
from pathlib import Path

from logger import log

PYTHON_DIR = Path(__file__).resolve().parent


def _build_expfact_cmd(config: dict, stage: dict, stage_idx: int,
                       stage_dir: Path, pfact_init=None) -> tuple[list, str]:
    """
    Build exPfact.py command and output prefix for one stage.

    Returns
    -------
    (cmd, prefix) : list of str, str
    """
    prefix = config.get("out_prefix", "run_") + f"s{stage_idx}_"

    cmd = [
        sys.executable, str(PYTHON_DIR / "exPfact.py"),
        "--base",           str(stage_dir),
        "--out",            prefix,
        "--seq",            config["seq"],
        "--temp",           str(config["temp"]),
        "--pH",             str(config["pH"]),
        "--harm",           str(stage["harm"]),
        "--rep",            str(stage["rep"]),
        "--ncores",         str(config.get("ncores", 1)),
        "--n-term-exclude", str(config.get("n_term_exclude", 1)),
        "--tol",            str(config.get("tol", 1e-8)),
        "--method",         config.get("method", "L-BFGS-B"),
        "--kint-reference", config.get("kint_reference", "3Ala"),
    ]
    # Bounds left unset (None) fall back to exPfact.py's own defaults.
    if config.get("lower_bound") is not None:
        cmd += ["--lower-bound", str(config["lower_bound"])]
    if config.get("upper_bound") is not None:
        cmd += ["--upper-bound", str(config["upper_bound"])]
    # Fit-affecting options of the single-stage path, carried to every stage.
    if config.get("weights"):
        cmd += ["--weights", str(config["weights"])]
    if config.get("interpolate"):
        cmd += ["--interpolate"]
    if config.get("kinetic_fill"):
        cmd += ["--kinetic-fill"]
    if config.get("seed") is not None:
        cmd += ["--seed", str(int(config["seed"]) + stage_idx)]

    # Input files: DynamX or legacy
    if config.get("dynamix"):
        cmd += ["--dynamix",    config["dynamix"],
                "--norm_method", str(config["norm_method"])]
        if config.get("state"):
            cmd += ["--state", config["state"]]
        if config.get("d2o_perc") is not None:
            cmd += ["--d2o_perc", str(config["d2o_perc"])]
        if config.get("input_time_unit"):
            cmd += ["--input_time_unit", config["input_time_unit"]]
        if config.get("dynamix_format"):
            cmd += ["--dynamix-format", config["dynamix_format"]]
    else:
        if config.get("dexp"):
            cmd += ["--dexp", config["dexp"]]
        if config.get("dexp_scale"):
            cmd += ["--dexp-scale", config["dexp_scale"]]
        if config.get("ass"):
            cmd += ["--ass", config["ass"]]

    # Initialization
    if pfact_init is None:
        # Stage 1: random search
        rand = stage.get("rand", 0)
        if rand > 0:
            cmd += ["--rand", str(rand)]
    else:
        # Warm start from previous average
        cmd += ["--pfact", str(pfact_init)]
        std = stage.get("std")
        if std is not None:
            cmd += ["--perturb-std", str(std), "--perturb-dist", "normal"]

    if config.get("exclude"):
        cmd += ["--exclude", config["exclude"]]

    # Back-exchange correction (optional)
    if config.get("bx_correct"):
        cmd += ["--bx-correct",
                "--bx-mode",     config.get("bx_mode", "maxd"),
                "--quench-ph",   str(config["quench_ph"]),
                "--quench-temp", str(config["quench_temp"])]
        if config.get("maxd"):
            cmd += ["--maxd", config["maxd"]]
        if config.get("tau_lower") is not None:
            cmd += ["--tau-lower", str(config["tau_lower"])]
        if config.get("tau_upper") is not None:
            cmd += ["--tau-upper", str(config["tau_upper"])]
        if config.get("bx_joint_drop_last"):
            cmd += ["--bx-joint-drop-last"]

    return cmd, prefix


def run_stage(config: dict, stage: dict, stage_idx: int,
              stage_dir: Path, pfact_init=None) -> Path:
    """
    Run one ExPfact stage then compute descriptive statistics.

    Parameters
    ----------
    pfact_init : Path or None
        Previous stage's average.pfact.  None for stage 1 (random start).

    Returns
    -------
    Path
        Path to stage_dir/average.pfact.
    """
    stage_dir.mkdir(parents=True, exist_ok=True)

    cmd, prefix = _build_expfact_cmd(config, stage, stage_idx, stage_dir, pfact_init)

    log.info(f"Stage {stage_idx}: harm={stage['harm']:.2e}  "
             f"std={stage.get('std')}  rep={stage['rep']}  top={stage['top']}%")
    log.info(f"  Dir: {stage_dir}")

    subprocess.run(cmd, cwd=str(stage_dir), check=True)

    stats_cmd = [
        sys.executable, str(PYTHON_DIR / "descriptive_statistics.py"),
        "--res", prefix,
        "--top", str(stage["top"]),
    ]
    subprocess.run(stats_cmd, cwd=str(stage_dir), check=True)

    avg = stage_dir / "average.pfact"
    if not avg.exists():
        raise FileNotFoundError(
            f"average.pfact not created in {stage_dir}. "
            "Check that enough replicates completed successfully."
        )
    return avg


def run_pipeline(config: dict) -> Path:
    """
    Run the full regularization annealing pipeline.

    Returns
    -------
    Path
        Path to the final stage's average.pfact.
    """
    base_dir = Path(config["base_dir"])
    base_dir.mkdir(parents=True, exist_ok=True)

    stages = config["stages"]
    log.info("=" * 60)
    log.info("Regularization Annealing Pipeline")
    log.info(f"  Stages     : {len(stages)}")
    log.info(f"  Optimizer  : {config.get('method', 'L-BFGS-B')}")
    log.info(f"  Harm mode  : {config.get('harmonic_mode', 'quadratic')}")
    log.info(f"  Base dir   : {base_dir}")
    log.info("=" * 60)

    pfact_init = None
    for i, stage in enumerate(stages, 1):
        stage_dir  = base_dir / f"stage{i}"
        pfact_init = run_stage(config, stage, i, stage_dir, pfact_init)
        log.info(f"Stage {i} complete → {pfact_init}")

    log.info("Pipeline complete.")
    log.info(f"Final result: {pfact_init}")
    return pfact_init


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Regularization Annealing pipeline for ExPfact"
    )
    parser.add_argument("--config", required=True,
                        help="Path to JSON config file")
    opts = parser.parse_args(argv)

    with open(opts.config) as f:
        config = json.load(f)

    result = run_pipeline(config)
    print(f"Final average.pfact: {result}")


if __name__ == "__main__":
    main(sys.argv[1:])
