"""
DynamX Cluster to State Format Converter

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Converts a DynamX cluster CSV file (replicate-level data) to a state
    format file (aggregated per-protein, per-peptide, per-timepoint data).
    The resulting state format contains mean values across replicates and
    charge states, standard deviations for statistical analysis, and
    deuterium uptake calculated relative to time 0.

Inputs:
    input_file        DynamX cluster CSV file (positional argument)
    -o/--output_file   optional output path (default: <input>_state.csv)
    input/output time units (sec, min, hr)

Outputs:
    A state-format CSV file with columns such as Protein, Start, End,
    Sequence, State, Exposure, Center, Center SD, Uptake, Uptake SD, RT,
    RT SD, Replicate_count; a conversion summary printed to stdout.
"""

import argparse
import pandas as pd
import numpy as np
import os
import sys
from read import select_charge_states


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


def convert_cluster_to_state(input_file, output_file=None, input_time_unit='min', output_time_unit='min'):
    """
    Converts DynamX Cluster Data (raw replicates) to State Data (aggregated uptake).

    Parameters
    ----------
    input_file : str
        Path to input cluster CSV file
    output_file : str, optional
        Path to output state CSV file. If None, generates from input filename.
    input_time_unit : str
        Time unit in input file (sec, min, hr). Default: min
    output_time_unit : str
        Time unit for output file (sec, min, hr). Default: min

    Returns
    -------
    pandas.DataFrame
        Converted state format DataFrame
    """
    print(f"Reading: {input_file}")

    # 1. Load Data
    if not os.path.isfile(input_file):
        print(f"Error: File '{input_file}' not found.")
        sys.exit(1)

    try:
        df = pd.read_csv(input_file)
    except Exception as e:
        print(f"Error reading file: {e}")
        sys.exit(1)

    # Check for required columns
    required_cols = ['Protein', 'Sequence', 'State', 'Exposure', 'Center', 'RT']
    missing_cols = [col for col in required_cols if col not in df.columns]

    if missing_cols:
        print(f"Error: Input file missing required columns: {missing_cols}")
        print(f"Available columns: {list(df.columns)}")
        sys.exit(1)

    # 2. Pre-processing
    # Fill NaN modifications with empty string to ensure grouping works correctly
    if 'Modification' in df.columns:
        df['Modification'] = df['Modification'].fillna('')
    else:
        df['Modification'] = ''

    # Ensure MaxUptake exists, if not, create it (optional, but good for format consistency)
    if 'MaxUptake' not in df.columns:
        df['MaxUptake'] = np.nan

    # Ensure MHP exists
    if 'MHP' not in df.columns:
        df['MHP'] = np.nan

    # Ensure Fragment exists
    if 'Fragment' not in df.columns:
        df['Fragment'] = ''

    # Convert m/z to absolute mass (Daltons) before aggregation
    # This is critical for correctly handling multiple charge states
    # Formula: Dt = (m/z × z) - z (removes proton masses)
    if 'z' not in df.columns:
        print("Error: 'z' (charge state) column not found in input file.")
        print(f"Available columns: {list(df.columns)}")
        sys.exit(1)
    if 'Inten' not in df.columns:
        print("Error: 'Inten' (intensity) column not found in input file.")
        print(f"Available columns: {list(df.columns)}")
        sys.exit(1)

    # One charge state per peptide per state, chosen by intensity (see read.py)
    df = select_charge_states(df).reset_index(drop=True)
    df['Dt'] = df['Center'] * df['z'] - df['z']
    print("Converted m/z to absolute mass (Dt) for correct charge state aggregation...")

    # 3. Define Grouping Columns
    # These define a unique "State" measurement (Peptide + Condition + Time)
    # We explicitly exclude 'z', 'File', 'Inten' so they get aggregated
    group_cols = [
        'Protein', 'Start', 'End', 'Sequence', 'Modification',
        'Fragment', 'MaxUptake', 'MHP', 'State', 'Exposure'
    ]

    # Filter group columns to only those present in the input
    actual_group_cols = [c for c in group_cols if c in df.columns]

    print("Aggregating replicates and charge states...")

    # 4. Aggregation (Calculate Mean and Std Dev)
    # We aggregate Dt (absolute mass in Daltons) and RT (Retention Time)
    # NOTE: We now aggregate absolute mass (Dt), NOT m/z (Center)
    # This ensures correct averaging across different charge states
    agg_dict = {
        'Dt': ['mean', 'std', 'count'],
        'RT': ['mean', 'std']
    }

    # GroupBy with dropna=False to keep empty Modifications
    grouped = df.groupby(actual_group_cols, dropna=False).agg(agg_dict).reset_index()

    # Flatten MultiIndex columns (e.g., ('Dt', 'mean') -> 'Dt mean')
    grouped.columns = [
        col[0] if col[1] == '' else f"{col[0]} {col[1]}"
        for col in grouped.columns.values
    ]

    # Rename columns to match DynamX State format
    # Note: We rename 'Dt' to 'Center' for State format compatibility
    # In State format, 'Center' represents the absolute mass after charge state aggregation
    rename_map = {
        'Dt mean': 'Center',
        'Dt std': 'Center SD',
        'Dt count': 'Replicate_count',
        'RT mean': 'RT',
        'RT std': 'RT SD'
    }
    grouped.rename(columns=rename_map, inplace=True)

    # Handle SD for single replicates (std() returns NaN for n=1, DynamX prefers 0)
    grouped['Center SD'] = grouped['Center SD'].fillna(0)
    grouped['RT SD'] = grouped['RT SD'].fillna(0)

    # 5. Calculate Uptake
    # Uptake = (Mass at Time T) - (Mass at Time 0)
    print("Calculating Deuterium Uptake...")

    # Define what constitutes a "peptide key" (everything except Exposure and Stats)
    # We need to find the T0 mass for every Peptide+State combination
    peptide_keys = [c for c in actual_group_cols if c != 'Exposure']

    # Extract Reference (Time 0) measurements
    # Note: DynamX typically uses 0.0 or 0 for non-deuterated
    ref_df = grouped[grouped['Exposure'] == 0.0].copy()

    if len(ref_df) == 0:
        print("Warning: No time 0 (reference) measurements found. Looking for minimum exposure time...")
        min_exposure = grouped['Exposure'].min()
        ref_df = grouped[grouped['Exposure'] == min_exposure].copy()
        print(f"Using exposure time {min_exposure} as reference.")

    # Keep only keys and the mass (rename to T0_Mass)
    ref_df = ref_df[peptide_keys + ['Center']].rename(columns={'Center': 'T0_Mass'})

    # Merge T0 Mass back into the main dataframe
    grouped = pd.merge(grouped, ref_df, on=peptide_keys, how='left')

    # Calculate Uptake
    grouped['Uptake'] = grouped['Center'] - grouped['T0_Mass']

    # In standard DynamX State files, Uptake SD is usually the same as Center SD
    # (assuming T0 variance is negligible or not propagated in this specific report format)
    grouped['Uptake SD'] = grouped['Center SD']

    # 5.5 Convert time units if needed
    if input_time_unit != output_time_unit:
        print(f"Converting time units from {input_time_unit} to {output_time_unit}...")
        grouped['Exposure'] = grouped['Exposure'].apply(
            lambda t: convert_time_units(t, input_time_unit, output_time_unit)
        )

    # 6. Formatting Output
    # Select and Reorder columns to match standard HDX_Uptakedata format
    final_cols_order = [
        'Protein', 'Start', 'End', 'Sequence', 'Modification', 'Fragment',
        'MaxUptake', 'MHP', 'State', 'Exposure',
        'Center', 'Center SD', 'Uptake', 'Uptake SD', 'RT', 'RT SD',
        'Replicate_count'
    ]

    # Filter for columns that actually exist
    final_cols = [c for c in final_cols_order if c in grouped.columns]
    final_df = grouped[final_cols]

    # Sort data for readability - peptides grouped with all their timepoints underneath
    sort_cols = [c for c in ['Protein', 'Start', 'End', 'State', 'Exposure'] if c in final_df.columns]
    final_df = final_df.sort_values(by=sort_cols)

    # 7. Save
    if output_file is None:
        base, ext = os.path.splitext(input_file)
        output_file = f"{base}_state{ext}"

    final_df.to_csv(output_file, index=False)

    # Print summary statistics
    print("\n" + "="*60)
    print("CONVERSION SUMMARY")
    print("="*60)
    print(f"Input (Cluster):  {len(df)} replicate measurements")
    print(f"Output (State):   {len(final_df)} aggregated entries")
    print(f"Proteins:         {final_df['Protein'].nunique()}")
    print(f"States:           {final_df['State'].nunique()}")
    print(f"Unique peptides:  {final_df['Sequence'].nunique()}")
    print(f"Timepoints:       {final_df['Exposure'].nunique()}")

    if 'Replicate_count' in final_df.columns:
        print(f"\nReplicate count range: {final_df['Replicate_count'].min():.0f} - {final_df['Replicate_count'].max():.0f}")
        print(f"Average replicates per measurement: {final_df['Replicate_count'].mean():.2f}")

    print("="*60)
    print(f"\nSuccess! Converted data saved to: {output_file}")

    return final_df


def main():
    """Main entry point for the script."""
    parser = argparse.ArgumentParser(
        description="Convert DynamX cluster format to state format.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Basic conversion
  python cluster_to_state.py input_cluster.csv

  # Specify output filename
  python cluster_to_state.py input_cluster.csv -o my_state_file.csv

  # View this help
  python cluster_to_state.py --help
        """
    )

    parser.add_argument(
        "input_file",
        help="Path to input DynamX cluster CSV file"
    )

    parser.add_argument(
        "-o", "--output",
        dest="output_file",
        default=None,
        help="Path to output state CSV file (default: <input>_state.csv)"
    )

    parser.add_argument(
        "--input_time_unit",
        choices=["sec", "min", "hr"],
        default="min",
        help="Time unit in the input cluster CSV file (default: min)"
    )

    parser.add_argument(
        "--output_time_unit",
        choices=["sec", "min", "hr"],
        default="min",
        help="Time unit for the output state file (default: min)"
    )

    args = parser.parse_args()

    # Perform conversion
    convert_cluster_to_state(args.input_file, args.output_file,
                            args.input_time_unit, args.output_time_unit)


if __name__ == '__main__':
    main()
