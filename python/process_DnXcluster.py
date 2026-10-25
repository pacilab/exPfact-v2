"""
DynamX Cluster File to exPfact Format Converter

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Processes a DynamX cluster-export CSV file and generates the
    peptide assignment (.ass) and uptake (.dexp)
    files needed by exPfact, for every state found in the input file.

    Normalization options:
      1. Theoretical maximum uptake (MaxUptake column x D2O%)
      2. Fully deuterated sample as reference (last timepoint per peptide)
      3. No normalization (raw uptake in Daltons, the scale ExPfact 2 fits;
         1 and 2 give 0-1 fractions: fit those with --dexp-scale fraction)

Inputs:
    infile (positional): DynamX cluster CSV export.
    --norm_method: "1", "2", or "3" (see above).
    --d2o_perc: D2O percentage, required for norm_method=1.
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

def main():
    parser = argparse.ArgumentParser(description="Convert DynamX cluster file to exPfact format.")
    parser.add_argument("infile", help="Path to input CSV file (DynamX cluster export)")
    parser.add_argument("--norm_method", required=True, choices=["1", "2", "3"],
                        help="Normalization method: 1 = theoretical max uptake; 2 = fully deuterated sample; 3 = no normalization (raw Da)")
    parser.add_argument("--d2o_perc", type=float, default=None,
                        help="D2O percentage (only required for norm_method=1)")
    parser.add_argument("--input_time_unit", choices=["sec", "min", "hr"], default="min",
                        help="Time unit in the input DynamX CSV file (default: min)")
    parser.add_argument("--output_time_unit", choices=["sec", "min", "hr"], default="hr",
                        help="Time unit for the output .dexp file (default: hr)")
    args = parser.parse_args()

    infile = args.infile
    norm_method = args.norm_method
    d2o_perc = args.d2o_perc
    input_time_unit = args.input_time_unit
    output_time_unit = args.output_time_unit

    if not os.path.isfile(infile):
        print(f"Error: file '{infile}' not found.")
        sys.exit(1)

    alldata = pd.read_csv(infile)
    print(f"Converting DynamX cluster '{infile}' into exPfact input files.\n")
    print("Time unit conversion:")
    print(f"  Input (DynamX CSV): {input_time_unit}")
    print(f"  Output (.dexp file): {output_time_unit}\n")

    # Mass correction
    alldata['Dt'] = alldata['Center'] * alldata['z'] - alldata['z']
    alldata['Time'] = round(alldata['Exposure'], 2)
    alldata['CorrDt'] = 0

    # Extract clean state labels and times
    states = sorted(set(str(s) for s in alldata['State'] if pd.notna(s)))
    times = alldata['Time'].dropna().unique()
    times = np.sort(times)

    print("Experimental conditions (States):")
    for i, s in enumerate(states, 1):
        print(f"  {i}) {s}")

    print(f"\nLabeling times (input unit = {input_time_unit}):")
    for i, t in enumerate(times, 1):
        print(f"  {i}) {t:5.1f}")

    if norm_method == "1":
        if d2o_perc is None:
            print("Error: --d2o_perc must be specified when using norm_method 1.")
            sys.exit(1)
    elif norm_method == "3":
        print("\nNo normalization: output values are raw uptake in Daltons (Dt - Control),")
        print("the scale ExPfact 2 fits natively. Enable back-exchange correction in the")
        print("fit if you want quench/LC label loss corrected.\n")
    elif norm_method == "2":
        back_exs = []
        peptides = set(alldata['Sequence'])
        final_time = times[-1]
        for pep in peptides:
            sub = alldata[(alldata["Sequence"] == pep) & (alldata["Time"] == final_time)]   # rounded, like times
            if not sub.empty and sub["MHP"].notna().all() and sub["MaxUptake"].notna().all():
                fd = sub["Dt"].dropna().mean()
                mhp = sub["MHP"].dropna().mean()
                maxu = sub["MaxUptake"].dropna().mean()
                if maxu != 0:
                    back_ex = (fd - mhp) / maxu
                    back_exs.append(back_ex)
        if back_exs:
            back_ex_perc = np.mean(back_exs) * 100
            print(f"\nAverage back-exchange plateau: {back_ex_perc:.2f}%")
        else:
            print("\nWarning: No valid peptides found for estimating back-exchange.")
            back_ex_perc = 0

    for state in states:
        data = alldata[alldata["State"] == state].reset_index()

        peptides = []
        sequences = []
        for i in range(len(data)):
            pair = (data['Start'][i], data['End'][i])
            if pair not in peptides:
                peptides.append(pair)
                sequences.append(data['Sequence'][i])

        print(f"\nState: {state} — {len(peptides)} peptides")

        # Assignment file
        basename = os.path.splitext(os.path.basename(infile))[0]
        ass_path = f"{basename}_{state}.ass"
        with open(ass_path, 'w') as f:
            for i, (start, end) in enumerate(peptides):
                # Ensure start and end are written as integers
                f.write(f"{i+1} {int(start)} {int(end)} {sequences[i]}\n")

        # For method 2, exclude last timepoint from output (it's used only as reference)
        # For methods 1 and 3, include all timepoints
        output_times = times[:-1] if norm_method == "2" else times

        dexp = np.zeros((len(peptides)+1, len(output_times)))
        # Convert times from input unit to output unit
        converted_times = np.array([convert_time_units(t, input_time_unit, output_time_unit) for t in output_times])
        dexp[0] = converted_times

        for i, (start, end) in enumerate(peptides, 1):
            sub = data[(data['Start'] == start) & (data['End'] == end)]
            control = sub[sub['Time'] == times[0]]['Dt'].mean()
            # A missing measurement stays missing (NaN): exPfact skips NaN in
            # the cost, whereas a 0 would be fitted as "no uptake".
            if np.isnan(control):
                print(f"  Warning: no time-0 control for peptide {sequences[i-1]} in {state}; "
                      f"its uptake is written as missing (nan).")
                dexp[i][:] = np.nan
                continue

            denom = None
            if norm_method == "1":
                denom = d2o_perc / 100 * sub['MaxUptake'].iloc[0]
            elif norm_method == "2":
                fd = sub[sub['Time'] == times[-1]]['Dt'].mean(skipna=True)
                maxUptake = fd if not np.isnan(fd) else back_ex_perc / 100 * sub['MaxUptake'].iloc[0]
                denom = maxUptake - control
            # Method 3: no normalization, no denominator
            if denom is not None and not (np.isfinite(denom) and denom > 0):
                print(f"  Warning: normalization reference for peptide {sequences[i-1]} in {state} is "
                      f"{denom} (needs > 0); its uptake is written as missing (nan).")
                dexp[i][:] = np.nan
                continue

            for j, t in enumerate(output_times):
                data_t = sub[sub['Time'] == t]
                if not data_t.empty:
                    if norm_method == "1":
                        dt = (data_t['Dt'].mean() - control) / denom
                    elif norm_method == "2":
                        dt = ((data_t['Dt'] - control) / denom).mean()
                    else:  # Method 3: no normalization
                        dt = data_t['Dt'].mean() - control
                else:
                    print(f"  Missing time {t} {input_time_unit} for peptide {sequences[i-1]} in {state}")
                    dt = np.nan

                # Only clamp to [0,1] for normalized methods; NaN stays NaN
                if norm_method in ["1", "2"] and not np.isnan(dt):
                    dt = min(max(dt, 0), 1)
                dexp[i][j] = dt

        dexp_out = f"{basename}_{state}.dexp"
        np.savetxt(dexp_out, dexp.T, fmt="%5.5f")

        print(f"  ➤ Saved: {ass_path}, {dexp_out}")

if __name__ == '__main__':
    main()
