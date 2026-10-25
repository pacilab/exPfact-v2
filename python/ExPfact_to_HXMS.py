#!/usr/bin/env python3
"""
ExPfact to HX/MS Format Converter

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Converts ExPfact input/output files (.ass, .dexp, .seq, plus optional
    .envelope and metadata) back to peptide-major HX/MS format. ExPfact 2
    .dexp/.Dpred values are already absolute deuteron counts (Da) and are
    written as-is (--norm-method none, the default); legacy fractional
    (0-1) files are multiplied by the exchangeable-amide count. The first
    N-terminal residue of each peptide is excluded, per standard HDX-MS
    practice.

Inputs:
    --ass         .ass file (index, start, end, [sequence])
    --dexp        .dexp file (time + per-peptide uptake columns)
    --seq         .seq file (protein sequence)
    --meta        metadata .txt (keys like PROTEIN_NAME, TEMPERATURE(K), etc.)
    --envelope    optional .envelope file (tab-separated, same shape as .dexp)
    -o/--output   output .hxms path (default: <ass basename>.hxms)
    --inf-token, --time-format  formatting options for infinite/scientific times

Outputs:
    A single .hxms file in peptide-major HX/MS format.
"""

import os
import argparse
import math
import numpy as np
import pandas as pd
from datetime import date
import logging

# Set up logging
logging.basicConfig(level=logging.INFO, format='%(levelname)s: %(message)s')
logger = logging.getLogger(__name__)


def calculate_n_exchangeable(start: int, end: int, sequence: str, n_term_exclude: int = 1) -> int:
    """
    Calculate the number of exchangeable amide hydrogens in a peptide.

    Excludes N-terminal residues (default=1, standard HDX-MS practice).

    Parameters:
        start: Start residue position (1-based)
        end: End residue position (1-based, inclusive)
        sequence: Full protein sequence
        n_term_exclude: Number of N-terminal residues to exclude (default=1)

    Returns:
        Number of exchangeable amide hydrogens
    """
    if not sequence or start < 1 or end > len(sequence):
        # If no sequence or invalid range, estimate conservatively
        # Assume no prolines, subtract N-terminal exclusion
        total_residues = end - start + 1
        return max(0, total_residues - n_term_exclude)

    peptide_seq = sequence[start-1:end]

    # Exclude N-terminal residues (standard HDX-MS practice)
    # The first residue has no amide NH to exchange
    exchangeable_seq = peptide_seq[n_term_exclude:]

    # Count prolines in the exchangeable region
    # Proline has no exchangeable amide hydrogen
    n_prolines = exchangeable_seq.count('P')

    # Calculate exchangeable amides
    n_exchangeable = len(exchangeable_seq) - n_prolines

    return max(0, n_exchangeable)


def read_meta_file(meta_path: str) -> dict:
    meta = {}
    if not meta_path or not os.path.exists(meta_path):
        return meta
    with open(meta_path, "r") as f:
        for line in f:
            line = line.rstrip("\n")
            if not line or ":" not in line:
                continue
            k, v = line.split(":", 1)
            meta[k.strip()] = v.strip()
    return meta

def time_to_hxms_token(t: float, inf_token: str = "inf", style: str = "sci") -> str:
    """
    Convert numeric time to HXMS TIME(Sec) token.
    - 9999999 -> inf_token
    - style 'sci' prints like 1.000000e-03
    """
    try:
        t = float(t)
    except Exception:
        return str(t)

    if t == 9999999 or t == 9999999.0:
        return inf_token

    if style == "sci":
        return f"{t:.6e}"
    else:
        return f"{t:.6f}"

def fmt_uptake(x) -> str:
    """Format uptake; NaN -> 'nan', else with two decimals."""
    if x is None:
        return "nan"
    if isinstance(x, float) and math.isnan(x):
        return "nan"
    return f"{float(x):.6f}"

def write_hxms(
    out_path: str,
    protein_sequence: str,
    meta: dict,
    rows: list,
    header_date: str | None = None
):
    """
    rows: list of tuples
      (TITLE_TP, INDEX, MOD, START, END, REP, PTM_ID, TIME(Sec), UPTAKE, ENVELOPE)
    """
    header_date = header_date or date.today().isoformat()
    with open(out_path, "w") as f:
        f.write(f"HEADER       HX/MS DATA FORMAT v1.0 {header_date}\n")
        f.write("HEADER       Hydrogen Exchange Mass Spectrometry Data\n")
        if protein_sequence:
            f.write(f"METADATA     PROTEIN_SEQUENCE      {protein_sequence}\n")
        if meta.get("PROTEIN_NAME"):
            f.write(f"METADATA     PROTEIN_NAME          {meta['PROTEIN_NAME']}\n")
        if meta.get("PROTEIN_STATE"):
            f.write(f"METADATA     PROTEIN_STATE         {meta['PROTEIN_STATE']}\n")
        if meta.get("TEMPERATURE(K)"):
            f.write(f"METADATA     TEMPERATURE(K)        {meta['TEMPERATURE(K)']}\n")
        if meta.get("pH(READ)"):
            f.write(f"METADATA     pH(READ)              {meta['pH(READ)']}\n")
        if meta.get("D2O_SATURATION"):
            f.write(f"METADATA     D2O_SATURATION        {meta['D2O_SATURATION']}\n")
        if meta.get("DOI"):
            f.write(f"REMARK       DOI                   {meta['DOI']}\n")

        f.write("TITLE_TP    INDEX   MOD   START  END    REP  PTM_ID  TIME(Sec)       UPTAKE   ENVELOPE\n")

        for (title_tp, idx, mod, start, end, rep, ptm_id, time_tok, uptake_tok, env_tok) in rows:
            f.write(f"{title_tp:<12}{idx:<8}{mod:<6}{start:<6}{end:<6}{rep:<5}{ptm_id:<7}{time_tok:<16}{uptake_tok:<12}")
            if env_tok:
                f.write(f" {env_tok}")
            f.write("\n")


def convert_expfact_to_hxms(
    ass_path: str,
    dexp_path: str,
    seq_path: str,
    meta_path: str,
    out_path: str,
    envelope_path: str | None = None,
    inf_token: str = "inf",
    time_format: str = "sci",
    n_term_exclude: int = 1,
    norm_method: str = "none"
):
    if not os.path.exists(seq_path):
        raise FileNotFoundError(f"Missing {seq_path}")
    with open(seq_path, "r") as f:
        protein_sequence = f.read().strip()

    if norm_method == "none":
        logger.info(f"Converting ExPfact raw uptake (Da) directly to HXMS absolute deuteron counts")
    else:
        logger.info(f"Converting ExPfact fractional uptake (0-1) to HXMS absolute deuteron counts")
    logger.info(f"Excluding {n_term_exclude} N-terminal residue(s) (standard HDX-MS practice)")

    meta_in = read_meta_file(meta_path)
    meta = {
        "PROTEIN_NAME": meta_in.get("PROTEIN_NAME", ""),
        "PROTEIN_STATE": meta_in.get("PROTEIN_STATE", ""),
        "TEMPERATURE(K)": meta_in.get("TEMPERATURE(K)", ""),
        "pH(READ)": meta_in.get("pH(READ)", ""),
        "D2O_SATURATION": meta_in.get("D2O_SATURATION", ""),
        "DOI": meta_in.get("DOI", meta_in.get("REMARK", "")), 
    }

    ass_df = pd.read_csv(ass_path, sep=r"\s+", header=None, engine="python")
    if ass_df.shape[1] == 3:
        ass_df.columns = ["index", "start", "end"]
        ass_df["sequence"] = ""
    else:
        ass_df = ass_df.iloc[:, :4]
        ass_df.columns = ["index", "start", "end", "sequence"]
    ass_df["index"] = ass_df["index"].astype(int)
    ass_df["start"] = ass_df["start"].astype(int)
    ass_df["end"] = ass_df["end"].astype(int)
    ass_df = ass_df.sort_values("index").reset_index(drop=True)

    dexp_df = pd.read_csv(dexp_path, sep=r"\s+", header=None, engine="python")
    if dexp_df.shape[1] < 2:
        raise ValueError("Invalid .dexp: must have time column + at least one peptide column.")
    time_col = dexp_df.iloc[:, 0].values
    uptake_vals = dexp_df.iloc[:, 1:].values 

    env_vals = None
    if envelope_path and os.path.exists(envelope_path):
        env_df = pd.read_csv(envelope_path, sep=r"\t", header=None, engine="python")
        if env_df.shape != dexp_df.shape:
            raise ValueError(f".envelope shape {env_df.shape} does not match .dexp shape {dexp_df.shape}")
        env_vals = env_df.iloc[:, 1:].astype(object).values

    n_peptides = uptake_vals.shape[1]
    if n_peptides != ass_df.shape[0]:
        raise ValueError(f"Column count mismatch: .dexp has {n_peptides} peptide columns, .ass has {ass_df.shape[0]} rows.")

    # Calculate n_exchangeable for each peptide
    n_exchangeable_list = []
    for j in range(n_peptides):
        start = int(ass_df.loc[j, "start"])
        end = int(ass_df.loc[j, "end"])
        n_exch = calculate_n_exchangeable(start, end, protein_sequence, n_term_exclude=n_term_exclude)
        n_exchangeable_list.append(n_exch)

    # Log n_exchangeable statistics
    logger.info(f"Calculated n_exchangeable for {len(n_exchangeable_list)} peptides:")
    logger.info(f"  Min: {min(n_exchangeable_list)}, Max: {max(n_exchangeable_list)}, Mean: {np.mean(n_exchangeable_list):.1f}")

    rows = []
    idx_counter = 1

    n_times = uptake_vals.shape[0]
    for j in range(n_peptides):
        start = int(ass_df.loc[j, "start"])
        end = int(ass_df.loc[j, "end"])
        n_exch = n_exchangeable_list[j]

        for i in range(n_times):
            uptake_fractional = uptake_vals[i, j]

            if uptake_fractional is None or (isinstance(uptake_fractional, float) and math.isnan(uptake_fractional)):
                continue

            # Convert fractional (0-1) to absolute deuteron count unless norm_method == 'none' (already absolute)
            if norm_method == "none":
                uptake_absolute = uptake_fractional
            elif n_exch > 0:
                uptake_absolute = uptake_fractional * n_exch
            else:
                uptake_absolute = uptake_fractional  # Keep as-is if n_exch is 0

            t_raw = time_col[i]
            t_seconds = t_raw * 3600.0  # Convert hours (ExPfact) to seconds (HXMS)
            time_tok = time_to_hxms_token(t_seconds, inf_token=inf_token, style=time_format)

            uptake_tok = fmt_uptake(uptake_absolute)

            env_tok = ""
            if env_vals is not None:
                cell = env_vals[i, j]
                if not (isinstance(cell, float) and math.isnan(cell)) and cell is not None:
                    env_tok = str(cell)

            rows.append((
                "TP",
                idx_counter,
                "A",          
                start,
                end,
                0,           
                "0000",       
                time_tok,
                uptake_tok,
                env_tok
            ))
            idx_counter += 1

    write_hxms(
        out_path=out_path,
        protein_sequence=protein_sequence,
        meta=meta,
        rows=rows,
        header_date=date.today().isoformat()
    )

    print(f"Generated HXMS file: {out_path}")


def main():
    p = argparse.ArgumentParser(
        description="Convert ExPfact files (ass, dexp, seq[, envelope, meta]) back to HX/MS format (peptide-major). "
                    "Writes ExPfact 2 absolute uptake (Da) as HXMS deuteron counts; legacy 0-1 files need --norm-method theoretical. "
                    "Excludes the first N-terminal residue (standard HDX-MS practice)."
    )
    p.add_argument("--ass", required=True, help="Path to .ass file (index start end [sequence])")
    p.add_argument("--dexp", required=True, help="Path to .dexp file (time + uptake columns)")
    p.add_argument("--seq", required=True, help="Path to .seq file (protein sequence)")
    p.add_argument("--meta", required=True, help="Path to metadata .txt (keys like PROTEIN_NAME, TEMPERATURE(K), etc.)")
    p.add_argument("--envelope", default=None, help="Optional .envelope file (tab-separated, same shape as .dexp)")
    p.add_argument("-o", "--output", default=None, help="Output .hxms file (default: <ass basename>.hxms)")
    p.add_argument("--inf-token", default="inf", help="String token for infinite time (default: 'inf').")
    p.add_argument("--time-format", choices=["sci", "fixed"], default="sci", help="Time number format (default: sci -> 1.000000e-03).")
    p.add_argument("--n-term-exclude", type=int, default=1, help="Number of N-terminal residues to exclude from each peptide (default: 1)")
    p.add_argument("--norm-method", choices=["theoretical", "empirical", "none"], default="none", help="Scale of the .dexp values. 'none' (default): already absolute Da, the scale ExPfact 2 fits and writes. 'theoretical'/'empirical': legacy fractional (0-1) values, multiplied by the exchangeable-amide count.")
    args = p.parse_args()

    out_path = args.output or (os.path.splitext(os.path.basename(args.ass))[0] + ".hxms")

    convert_expfact_to_hxms(
        ass_path=args.ass,
        dexp_path=args.dexp,
        seq_path=args.seq,
        meta_path=args.meta,
        envelope_path=args.envelope,
        out_path=out_path,
        inf_token=args.inf_token,
        time_format=args.time_format,
        n_term_exclude=args.n_term_exclude,
        norm_method=args.norm_method
    )

if __name__ == "__main__":
    main()
