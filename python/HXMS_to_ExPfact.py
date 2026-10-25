"""
HXMS File to exPfact Format Converter

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Parses an HXMS-format deuterium uptake file (METADATA/PTM/TITLE_TP
    table) and converts it into the file formats used by exPfact: a
    protein sequence file, a metadata summary, a peptide assignment
    file, and an uptake file. Uptake is written in absolute daltons by
    default, which is the scale ExPfact 2 fits. The fractional options
    remain available: --norm-method theoretical divides by the number of
    exchangeable amides and --norm-method empirical by the uptake at the
    final labeling timepoint.

Inputs:
    hxms_file (positional): path to the input HXMS file.
    output_prefix (positional): prefix used for all generated output files.
    --coverage-threshold: minimum peptide coverage fraction to keep (default 0.00).
    --n-term-exclude: number of N-terminal residues excluded from each
        peptide when counting exchangeable amides (default 1).
    --norm-method: "theoretical", "empirical", or "none" (raw absolute Da).

Outputs:
    <output_prefix>.seq         - protein sequence
    <output_prefix>_meta.txt    - experiment metadata (protein/state/T/pH/D2O%)
    <output_prefix>.ass         - peptide assignment file
    <output_prefix>.dexp        - uptake file (absolute Da by default; fractional 0-1 with
                                  --norm-method theoretical or empirical)
    <output_prefix>.envelope    - isotopic envelope data (when available)
"""

import os
import sys
import argparse
import collections
import numpy as np
import pandas as pd
import math
import logging

# Set up logging
logging.basicConfig(level=logging.INFO, format='%(levelname)s: %(message)s')
logger = logging.getLogger(__name__)


def calculate_n_exchangeable(start: int, end: int, sequence: str, n_term_exclude: int = 1) -> int:
    """
    Calculate the number of exchangeable amide hydrogens in a peptide.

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
        # Assume no prolines, just subtract N-terminal exclusion
        total_residues = end - start + 1
        return max(0, total_residues - n_term_exclude)

    # Get peptide sequence (convert to 0-based indexing)
    peptide_seq = sequence[start-1:end]

    # Count total residues
    total_residues = len(peptide_seq)

    # Exclude N-terminal residues
    effective_start = n_term_exclude

    # Count prolines in the exchangeable region
    exchangeable_seq = peptide_seq[effective_start:]
    n_prolines = exchangeable_seq.count('P')

    # Calculate exchangeable amides
    n_exchangeable = len(exchangeable_seq) - n_prolines

    return max(0, n_exchangeable)


class HxmsData:
    def __init__(self):
        self.metadata = {
            'protein_sequence': "",
            'protein_name': "",
            'protein_state': "",
            'temperature': "",
            'ph': "",
            'saturation': "",
            'file_type': "",
            'has_envelope': False,
        }
        # protein -> state -> peptide_id (start~end~PTM~replicate) -> list of timepoints
        self.peptides = collections.defaultdict(
            lambda: collections.defaultdict(
                lambda: collections.defaultdict(list)
            )
        )
        self.proteins = []
        self.states = collections.defaultdict(list)

def read_hxms_file(hxms_file_path: str) -> HxmsData:
    hxms_data = HxmsData()
    current_protein = ""
    current_state = ""
    ptm_map = {}

    # ---- First pass: METADATA and PTM
    with open(hxms_file_path, 'r') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith("METADATA"):
                parts = line.split(None, 2)
                if len(parts) == 3:
                    key = parts[1].lower()
                    value = parts[2].strip()
                    if key == 'temperature(k)':
                        hxms_data.metadata['temperature'] = value
                    elif key == 'ph(read)':
                        hxms_data.metadata['ph'] = value
                    elif key == 'd2o_saturation':
                        hxms_data.metadata['saturation'] = value
                    elif key == 'protein_name':
                        hxms_data.metadata['protein_name'] = value
                        current_protein = value
                        if current_protein not in hxms_data.proteins:
                            hxms_data.proteins.append(current_protein)
                    elif key == 'protein_state':
                        hxms_data.metadata['protein_state'] = value
                        current_state = value
                        if current_protein and current_state not in hxms_data.states[current_protein]:
                            hxms_data.states[current_protein].append(current_state)
                    elif key == 'protein_sequence':
                        hxms_data.metadata['protein_sequence'] = value
                    else:
                        hxms_data.metadata[key] = value

            elif line.startswith("PTM"):
                parts = line.split(None, 2)
                if len(parts) == 3:
                    ptm_id = parts[1]
                    ptm_content = parts[2]
                    ptm_map[ptm_id] = ptm_content

    # ---- Find header
    header_idx = None
    with open(hxms_file_path, 'r') as f:
        for i, line in enumerate(f):
            if line.strip().startswith("TITLE_TP"):
                header_idx = i
                break
    if header_idx is None:
        raise ValueError(f"{hxms_file_path}: no 'TITLE_TP' header line, so this is not a readable HXMS file.")

    # The data table has no protein/state column: every row belongs to the one
    # protein and state the metadata declares. A file declaring more cannot be
    # split reliably, so it is refused instead of silently using the last one.
    combos = [(p, st) for p in hxms_data.proteins for st in (hxms_data.states.get(p) or [""])]
    if len(combos) > 1:
        listed = ", ".join(f"{p}/{st}" if st else p for p, st in combos)
        raise ValueError(
            f"{hxms_file_path} declares {len(combos)} protein/state combinations ({listed}), but its "
            f"data table cannot be attributed to them. Split the file into one protein state per file."
        )

    df = pd.read_csv(
        hxms_file_path,
        sep=r"\s+",
        header=header_idx,
        engine="python"
    )

    hxms_data.metadata['has_envelope'] = ('ENVELOPE' in df.columns)
    if 'ENVELOPE' not in df.columns:
        df['ENVELOPE'] = np.nan

    required_cols = ['MOD', 'START', 'END', 'REP', 'PTM_ID', 'TIME(Sec)', 'UPTAKE', 'ENVELOPE']
    miss = [c for c in required_cols if c not in df.columns]
    if miss:
        raise ValueError(f"Missing expected columns in HXMS table: {miss}")

    protein_name = hxms_data.metadata.get('protein_name', '')
    protein_state = hxms_data.metadata.get('protein_state', '')

    # ---- Populate peptide/timepoint data
    for _, row in df.iterrows():
        try:
            mod = str(row['MOD'])
            start = int(row['START'])
            end = int(row['END'])
            replicate = int(row['REP'])
            ptm_id_str = str(row['PTM_ID'])

            time_sec = float(row['TIME(Sec)'])
            # inf -> 9999999; NaN time rows skipped
            if math.isinf(time_sec):
                time_sec = 9999999.0
            if np.isnan(time_sec):
                continue

            uptake = float(row['UPTAKE']) if not pd.isna(row['UPTAKE']) else np.nan
            env_val = row['ENVELOPE']
            envelope = "" if (pd.isna(env_val) or str(env_val).lower() == "nan") else str(env_val)
        except (ValueError, TypeError):
            continue

        ptm_content = ptm_map.get(ptm_id_str, "N/A")
        if str(ptm_content).lower() == "nan":
            ptm_content = "N/A"

        peptide_id = f"{start}~{end}~{ptm_content}~{replicate}"

        if protein_name and protein_state:
            hxms_data.peptides[protein_name][protein_state][peptide_id].append({
                'time': time_sec,
                'uptake': uptake,
                'envelope': envelope,
                'start': start,
                'end': end,
                'mod': mod,
                'replicate': replicate,
                'ptm_content': ptm_content
            })

    if protein_name and protein_name not in hxms_data.proteins:
        hxms_data.proteins.append(protein_name)
    if protein_name and protein_state and protein_state not in hxms_data.states[protein_name]:
        hxms_data.states[protein_name].append(protein_state)

    total_peps = len(hxms_data.peptides[protein_name][protein_state]) if protein_name and protein_state else 0
    if not (protein_name and protein_state):
        raise ValueError(f"{hxms_file_path}: METADATA PROTEIN_NAME and PROTEIN_STATE are required.")
    if total_peps == 0:
        raise ValueError(f"{hxms_file_path}: no peptide rows could be read from the data table.")
    print(f"Total unique peptides collected: {total_peps}")
    return hxms_data

def write_seq_file(hxms_data: HxmsData, output_prefix: str):
    """Keep .seq as before: ONLY the full protein sequence."""
    seq_file_path = f"{output_prefix}.seq"
    with open(seq_file_path, 'w') as f:
        f.write(hxms_data.metadata.get('protein_sequence', ''))
    print(f"Generated {seq_file_path}")

def write_meta_data_file(hxms_data: HxmsData, output_prefix: str):
    meta_file_path = f"{output_prefix}_meta.txt"
    with open(meta_file_path, 'w') as f:
        md = hxms_data.metadata
        f.write(f"PROTEIN_NAME: {md.get('protein_name', '')}\n")
        f.write(f"PROTEIN_STATE: {md.get('protein_state', '')}\n")
        f.write(f"TEMPERATURE(K): {md.get('temperature', '')}\n")
        f.write(f"pH(READ): {md.get('ph', '')}\n")
        f.write(f"D2O_SATURATION: {md.get('saturation', '')}\n")
    print(f"Generated {meta_file_path}")

def write_ass_and_dexp_files(hxms_data: HxmsData, output_prefix: str, coverage_threshold: float = 0.0, n_term_exclude: int = 1, norm_method: str = "none"):
    ass_file_path = f"{output_prefix}.ass"
    dexp_file_path = f"{output_prefix}.dexp"
    envelope_file_path = f"{output_prefix}.envelope"

    protein = hxms_data.proteins[0] if hxms_data.proteins else ""
    state = hxms_data.states[protein][0] if protein and hxms_data.states[protein] else ""
    if not protein or not state:
        raise ValueError("No protein or state found in the HXMS data to process peptides.")

    protein_seq = hxms_data.metadata.get('protein_sequence', "") or ""
    if norm_method == "theoretical" and not protein_seq:
        raise ValueError(
            "'theoretical' normalization divides by each peptide's exchangeable-amide count, which "
            "needs METADATA PROTEIN_SEQUENCE (to leave out prolines). Add it, or use --norm-method none."
        )

    if not protein_seq:
        logger.info("No protein sequence in metadata; N_exchangeable is counted from the peptide sequences.")

    if norm_method == "none":
        logger.info(f"Keeping HXMS absolute deuteron counts (Da) unnormalized")
    else:
        logger.info(f"Converting HXMS absolute deuteron counts to ExPfact fractional uptake (0-1)")
    logger.info(f"Using n_term_exclude = {n_term_exclude}")
    logger.info(f"Normalization method: {norm_method}")

    # ---- Build peptide index, collect times, calculate n_exchangeable
    peptide_id_to_index = {}
    unique_peptides_info = []  # (index, start, end, seq)
    peptide_n_exchangeable = {}  # peptide_id -> n_exchangeable
    peptide_index_counter = 0
    all_times = set()

    for peptide_id, timepoints in hxms_data.peptides[protein][state].items():
        if peptide_id not in peptide_id_to_index:
            peptide_index_counter += 1
            peptide_id_to_index[peptide_id] = peptide_index_counter
            s_str, e_str, *_ = peptide_id.split('~')
            s, e = int(s_str), int(e_str)
            pep_seq = protein_seq[s-1:e] if (protein_seq and 1 <= s <= e <= len(protein_seq)) else ""
            unique_peptides_info.append((peptide_index_counter, s, e, pep_seq))

            # Calculate n_exchangeable for this peptide
            n_exch = calculate_n_exchangeable(s, e, protein_seq, n_term_exclude)
            peptide_n_exchangeable[peptide_id] = n_exch

        for tp in timepoints:
            all_times.add(tp['time'])  # already inf->9999999, NaN times skipped

    sorted_times = sorted(all_times)
    final_timepoint = sorted_times[-1] if sorted_times else None

    # Log n_exchangeable statistics
    n_exch_values = list(peptide_n_exchangeable.values())
    if n_exch_values:
        logger.info(f"Calculated n_exchangeable for {len(n_exch_values)} unique peptides:")
        logger.info(f"  Min: {min(n_exch_values)}, Max: {max(n_exch_values)}, Mean: {np.mean(n_exch_values):.1f}")

    # For empirical normalization: find uptake at final timepoint for each peptide
    peptide_final_uptake = {}  # peptide_id -> uptake at final timepoint
    if norm_method == "empirical" and final_timepoint is not None:
        for peptide_id, timepoints in hxms_data.peptides[protein][state].items():
            # Find the uptake at the final timepoint for this peptide
            for tp in timepoints:
                if tp['time'] == final_timepoint:
                    uptake_absolute = tp['uptake']
                    if not np.isnan(uptake_absolute) and uptake_absolute > 0:
                        peptide_final_uptake[peptide_id] = uptake_absolute
                    break

        # Log empirical normalization info
        n_with_final = len(peptide_final_uptake)
        n_total = len(peptide_id_to_index)
        if n_with_final < n_total:
            logger.warning(f"Empirical normalization: {n_total - n_with_final} peptides missing valid data at final timepoint ({final_timepoint:.1f}s)")
            logger.warning("These peptides will fall back to theoretical normalization")
        if peptide_final_uptake:
            final_values = list(peptide_final_uptake.values())
            logger.info(f"Final timepoint uptake values: Min: {min(final_values):.2f}, Max: {max(final_values):.2f}, Mean: {np.mean(final_values):.2f}")

    # ---- Fill matrices (rows: time, cols: peptide columns in peptide_id_to_index order)
    nT, nP = len(sorted_times), len(unique_peptides_info)
    uptake_matrix = np.full((nT, nP), np.nan)
    envelope_matrix = [[None for _ in range(nP)] for _ in range(nT)]

    time_to_row = {t: i for i, t in enumerate(sorted_times)}

    for peptide_id, timepoints in hxms_data.peptides[protein][state].items():
        j = peptide_id_to_index[peptide_id] - 1
        n_exch = peptide_n_exchangeable[peptide_id]

        for tp in timepoints:
            i = time_to_row.get(tp['time'])
            uptake_absolute = tp['uptake']

            # Convert absolute deuteron count to fractional (0-1), or keep absolute if norm_method == "none"
            if not np.isnan(uptake_absolute):
                if norm_method == "none":
                    uptake_fractional = uptake_absolute
                elif norm_method == "empirical" and peptide_id in peptide_final_uptake:
                    # Empirical: divide by uptake at final timepoint
                    uptake_fractional = uptake_absolute / peptide_final_uptake[peptide_id]
                elif n_exch > 0:
                    # Theoretical: divide by number of exchangeable amides
                    uptake_fractional = uptake_absolute / n_exch
                else:
                    # Fallback: keep as-is if n_exch is 0
                    uptake_fractional = uptake_absolute
            else:
                uptake_fractional = uptake_absolute  # Keep NaN as-is

            uptake_matrix[i, j] = uptake_fractional
            env = tp.get('envelope', "")
            envelope_matrix[i][j] = env if env else None

    # ---- Keep time rows with enough coverage (>= coverage_threshold)
    # coverage per row = fraction of non-NaN in that row
    row_non_nan_frac = 1.0 - np.isnan(uptake_matrix).mean(axis=1)
    valid_row_mask = row_non_nan_frac >= coverage_threshold

    kept_times = [t for t, keep in zip(sorted_times, valid_row_mask) if keep]
    kept_uptake = uptake_matrix[valid_row_mask, :]
    kept_envelope = [row for row, keep in zip(envelope_matrix, valid_row_mask) if keep]

    if kept_uptake.size == 0:
        print(f"Warning: after applying coverage threshold ({coverage_threshold*100:.0f}%), no timepoints remain for .dexp")
        kept_times, kept_envelope = [], []

    # ---- Write .ass  ==> index start end sequence
    with open(ass_file_path, 'w') as f:
        for index, start, end, seq in sorted(unique_peptides_info):
            # Ensure index, start, and end are written as integers
            f.write(f"{int(index)} {int(start)} {int(end)} {seq}\n")
    print(f"Generated {ass_file_path}")

    # ---- Write .dexp (convert time from seconds to hours for ExPfact)
    # Time uses 9 decimal places so sub-second timepoints (down to ~microseconds)
    # survive the seconds->hours conversion instead of rounding to 0.
    with open(dexp_file_path, 'w') as f:
        for i, t in enumerate(kept_times):
            t_hours = t / 3600.0  # Convert seconds to hours
            values = " ".join(f"{v:.6f}" for v in kept_uptake[i, :])
            f.write(f"{t_hours:.9f} {values}\n")
    print(f"Generated {dexp_file_path}")

    # ---- Write .envelope (if present originally) with same rows/cols as .dexp
    if hxms_data.metadata.get('has_envelope', False):
        any_env = any(any(c is not None and str(c) != "" for c in row) for row in kept_envelope)
        if any_env and kept_times:
            with open(envelope_file_path, 'w') as f:
                for i, t in enumerate(kept_times):
                    t_hours = t / 3600.0  # Convert seconds to hours
                    row_vals = [c if (c is not None) else "" for c in kept_envelope[i]]
                    # Use tabs to avoid commas in envelope strings breaking parsing
                    f.write(f"{t_hours:.9f}\t" + "\t".join(row_vals) + "\n")
            print(f"Generated {envelope_file_path}")
        else:
            print("No envelope data to write (none present or dropped by coverage filter).")

def main():
    parser = argparse.ArgumentParser(
        description="Convert HXMS file to ExPfact input files. "
                    "By default keeps the absolute deuteron uptake in Da, the scale ExPfact 2 fits; "
                    "--norm-method theoretical or empirical writes fractional 0-1 uptake instead."
    )
    parser.add_argument("hxms_file", type=str, help="Path to the input HXMS file.")
    parser.add_argument("output_prefix", type=str, help="Prefix for output files.")
    parser.add_argument("--coverage-threshold", type=float, default=0.00,
                        help="Minimum fraction of peptide columns present to keep a time row (default: 0.00) no filtering.")
    parser.add_argument("--n-term-exclude", type=int, default=1,
                        help="Number of N-terminal residues to exclude from each peptide (default: 1)")
    parser.add_argument("--norm-method", type=str, choices=["theoretical", "empirical", "none"], default="none",
                        help="Normalization method: 'none' keeps the raw absolute deuteron uptake in Da, the scale ExPfact 2 fits (default); "
                             "'theoretical' divides by n_exchangeable; 'empirical' divides by uptake at the final timepoint")
    args = parser.parse_args()

    if not os.path.exists(args.hxms_file):
        print(f"Error: HXMS file not found at {args.hxms_file}")
        sys.exit(1)

    try:
        hxms_data = read_hxms_file(args.hxms_file)
    except ValueError as exc:
        print(f"Error: {exc}")
        sys.exit(1)
    write_seq_file(hxms_data, args.output_prefix)          # .seq: full protein sequence only
    write_meta_data_file(hxms_data, args.output_prefix)
    write_ass_and_dexp_files(hxms_data, args.output_prefix,
                             coverage_threshold=args.coverage_threshold,
                             n_term_exclude=args.n_term_exclude,
                             norm_method=args.norm_method)

if __name__ == "__main__":
    main()
