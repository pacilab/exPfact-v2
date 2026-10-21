"""
DynamX State File to exPfact Format Converter

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Processes a DynamX state-format CSV file (already-aggregated,
    mean-uptake data) and generates the peptide assignment (.ass) and
    uptake (.dexp) files needed by exPfact, for
    every state found in the input file.

    Normalization options:
      1. Theoretical maximum uptake (MaxUptake column)
      2. Empirical maximum (highest observed uptake per peptide)
      3. No normalization (raw uptake in Daltons, the scale ExPfact 2 fits;
         1 and 2 give 0-1 fractions: fit those with --dexp-scale fraction)

Inputs:
    input_file (positional): DynamX state CSV export, with columns
        Protein, Start, End, Sequence, State, Exposure, Uptake.
    --norm_method: "1", "2", or "3" (see above).
    --d2o_perc: D2O percentage, used only with norm_method=1.
    --input_time_unit/--output_time_unit: time units (sec/min/hr) for
        the input CSV and the generated .dexp file.

Outputs:
    <state>.ass  - peptide assignment file, per state.
    <state>.dexp - normalized (or raw) uptake file, per state.
"""

import argparse
import pandas as pd
import numpy as np
import os
import sys


def convert_time_units(time_value, from_unit, to_unit):
    """Convert time from one unit to another via seconds as base unit."""
    # Convert to seconds first
    to_seconds = {
        'sec': 1,
        'min': 60,
        'hr': 3600
    }

    # Convert from seconds to target unit
    from_seconds = {
        'sec': 1,
        'min': 1/60,
        'hr': 1/3600
    }

    time_in_seconds = time_value * to_seconds[from_unit]
    return time_in_seconds * from_seconds[to_unit]


def convert_state_to_expfact(input_file, norm_method, d2o_perc=None,
                              input_time_unit='min', output_time_unit='hr'):
    """
    Convert DynamX state format to exPfact format.

    Parameters
    ----------
    input_file : str
        Path to input state CSV file
    norm_method : str
        Normalization method: '1' = theoretical, '2' = empirical
    d2o_perc : float, optional
        D2O percentage (0-100) for normalization (method 1 only)
    input_time_unit : str
        Time unit in input file (sec, min, hr)
    output_time_unit : str
        Time unit for output .dexp file (sec, min, hr)

    Returns
    -------
    None
        Writes .ass and .dexp files to disk
    """
    # 1. Load Data
    if not os.path.isfile(input_file):
        print(f"Error: file '{input_file}' not found.")
        sys.exit(1)

    print(f"Reading state file: {input_file}")
    df = pd.read_csv(input_file)

    # Check for required columns
    required_cols = ['Protein', 'Start', 'End', 'Sequence', 'State', 'Exposure', 'Uptake']
    missing_cols = [col for col in required_cols if col not in df.columns]

    if missing_cols:
        print(f"Error: Input file missing required columns: {missing_cols}")
        print(f"Available columns: {list(df.columns)}")
        sys.exit(1)

    print("\nConverting DynamX state file to exPfact format.")
    print("Time unit conversion:")
    print(f"  Input (State CSV): {input_time_unit}")
    print(f"  Output (.dexp file): {output_time_unit}\n")

    if norm_method == "3":
        print("No normalization: output values are raw uptake in Daltons, the scale")
        print("ExPfact 2 fits natively. Enable back-exchange correction in the fit if you")
        print("want quench/LC label loss corrected.\n")

    # 2. Extract states and times
    states = sorted(df['State'].dropna().unique())
    times = df['Exposure'].dropna().unique()
    times = np.sort(times)

    print("Experimental conditions (States):")
    for i, s in enumerate(states, 1):
        print(f"  {i}) {s}")

    print(f"\nLabeling times (input unit = {input_time_unit}):")
    for i, t in enumerate(times, 1):
        print(f"  {i}) {t:5.1f}")

    # 3. Process each state separately
    for state in states:
        state_data = df[df['State'] == state].copy()

        # Extract unique peptides (sorted by Start, End)
        peptides_df = state_data[['Start', 'End', 'Sequence']].drop_duplicates()
        peptides_df = peptides_df.sort_values(by=['Start', 'End'])
        peptides = peptides_df[['Start', 'End']].values.tolist()
        sequences = peptides_df['Sequence'].values.tolist()

        print(f"\nState: {state} — {len(peptides)} peptides")

        # 4. Create Assignment File (.ass)
        basename = os.path.splitext(os.path.basename(input_file))[0]
        ass_path = f"{basename}_{state}.ass"

        with open(ass_path, 'w') as f:
            for i, ((start, end), sequence) in enumerate(zip(peptides, sequences), 1):
                # Ensure start and end are written as integers
                f.write(f"{i} {int(start)} {int(end)} {sequence}\n")

        # 5. Create Uptake Matrix (.dexp)
        dexp = np.zeros((len(peptides) + 1, len(times)))

        # First row: converted time points
        converted_times = np.array([convert_time_units(t, input_time_unit, output_time_unit)
                                    for t in times])
        dexp[0] = converted_times

        # Determine normalization reference for each peptide
        for i, (start, end) in enumerate(peptides, 1):
            # Get all data for this peptide
            peptide_data = state_data[(state_data['Start'] == start) &
                                      (state_data['End'] == end)]

            if norm_method == "1":
                # Method 1: Use theoretical MaxUptake with D2O correction
                if d2o_perc is None:
                    print(f"  Error: --d2o_perc must be specified when using norm_method 1.")
                    sys.exit(1)

                if 'MaxUptake' in peptide_data.columns:
                    theoretical_max = peptide_data['MaxUptake'].iloc[0]
                    if pd.isna(theoretical_max) or theoretical_max == 0:
                        print(f"  Warning: MaxUptake is 0 or NaN for peptide {sequences[i-1]}, "
                              f"using max observed uptake")
                        max_ref = peptide_data['Uptake'].max()
                    else:
                        # Apply D2O percentage correction
                        max_ref = (d2o_perc / 100) * theoretical_max
                else:
                    print(f"  Warning: MaxUptake column not found, using max observed uptake")
                    max_ref = peptide_data['Uptake'].max()
            elif norm_method == "2":
                # Method 2: Use empirical maximum (highest observed uptake)
                max_ref = peptide_data['Uptake'].max()
                if max_ref == 0 or pd.isna(max_ref):
                    max_ref = 1.0  # Avoid division by zero
            # Method 3: no normalization needed, max_ref not used

            # Process uptake for each timepoint
            for j, t in enumerate(times):
                time_data = peptide_data[peptide_data['Exposure'] == t]

                if not time_data.empty:
                    uptake = time_data['Uptake'].iloc[0]

                    if norm_method == "3":
                        # No normalization: use raw uptake in Daltons
                        output_value = uptake
                    else:
                        # Methods 1 and 2: normalize and clamp to [0, 1]
                        normalized = uptake / max_ref
                        output_value = min(max(normalized, 0), 1)
                else:
                    print(f"  Warning: Missing time {t} {input_time_unit} "
                          f"for peptide {sequences[i-1]} in {state}")
                    output_value = np.nan

                dexp[i][j] = output_value

        # 6. Save .dexp file
        dexp_out = f"{basename}_{state}.dexp"
        np.savetxt(dexp_out, dexp.T, fmt="%5.5f")

        print(f"  ➤ Saved: {ass_path}, {dexp_out}")

    print("\n✓ Conversion complete!")


def main():
    """Main entry point for the script."""
    parser = argparse.ArgumentParser(
        description="Convert DynamX state file to exPfact format.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Using theoretical maximum (method 1) with D2O percentage
  python state_to_expfact.py input_state.csv --norm_method 1 --d2o_perc 90

  # Using empirical maximum (method 2)
  python state_to_expfact.py input_state.csv --norm_method 2

  # Specify time unit conversion
  python state_to_expfact.py input_state.csv --norm_method 1 --d2o_perc 90 \\
      --input_time_unit sec --output_time_unit hr
        """
    )

    parser.add_argument(
        "infile",
        help="Path to input CSV file (DynamX state export)"
    )

    parser.add_argument(
        "--norm_method",
        required=True,
        choices=["1", "2", "3"],
        help="Normalization method: 1 = theoretical MaxUptake; 2 = empirical maximum; 3 = no normalization (raw Da)"
    )

    parser.add_argument(
        "--d2o_perc",
        type=float,
        default=None,
        help="D2O percentage (0-100) for normalization (method 1 only)"
    )

    parser.add_argument(
        "--input_time_unit",
        choices=["sec", "min", "hr"],
        default="min",
        help="Time unit in the input state CSV file (default: min)"
    )

    parser.add_argument(
        "--output_time_unit",
        choices=["sec", "min", "hr"],
        default="hr",
        help="Time unit for the output .dexp file (default: hr)"
    )

    args = parser.parse_args()

    # Perform conversion
    convert_state_to_expfact(
        args.infile,
        args.norm_method,
        args.d2o_perc,
        args.input_time_unit,
        args.output_time_unit
    )


if __name__ == '__main__':
    main()
