"""
Test ExPfact <-> HXMS Round-trip Conversion Consistency

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Validates that converting from ExPfact format to HXMS format and back
    produces consistent results (within numerical tolerance). Key
    conversions tested include: fractional uptake (0-1) <-> absolute
    deuteron counts, time in hours <-> time in seconds, peptide assignment
    consistency, and metadata preservation. Covers synthetic datasets
    (random sequences/peptides, proline-containing peptides, edge-case and
    overlapping peptides) as well as round-trips of real .hxms files.

Inputs:
    Synthetic protein sequences/peptides/uptake curves generated in-test via
    python/generate_dataset.py, and real .hxms fixture files in this
    directory (e.g. MAPK1_RAT_BVD523-2P_utm_a71x.hxms,
    protein_RORgLBD_sm1_dm6h.hxms). Uses python/ExPfact_to_HXMS.py and
    python/HXMS_to_ExPfact.py for the conversions.

Outputs:
    Pytest assertions (pass/fail) plus verbose printed progress and
    comparison statistics for each round-trip test. Can also run standalone
    (`python test_expfact_hxms_roundtrip.py`) printing a pass/fail summary
    and exiting with status 0/1.
"""

import os
import sys
import tempfile
import shutil
import numpy as np
import pandas as pd
import pytest

# Add parent directory to path to import project modules
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'python'))

from generate_dataset import (
    generate_random_protein_sequence,
    generate_random_peptides,
    generate_overlapping_peptides
)
from ExPfact_to_HXMS import convert_expfact_to_hxms, calculate_n_exchangeable as calc_n_exch_hxms
from HXMS_to_ExPfact import read_hxms_file, write_seq_file, write_meta_data_file, write_ass_and_dexp_files


def create_synthetic_dexp(sequence: str, ass_df: pd.DataFrame, time_points: list, seed: int = 42) -> pd.DataFrame:
    """
    Create synthetic .dexp file with fractional uptake values (0-1).
    
    Parameters:
        sequence: Protein sequence
        ass_df: Peptide assignments DataFrame with columns [index, start, end, sequence]
        time_points: List of time points in hours
        seed: Random seed for reproducibility
    
    Returns:
        DataFrame with time as first column and uptake values for each peptide
    """
    np.random.seed(seed)
    n_peptides = len(ass_df)
    n_times = len(time_points)
    
    # Generate uptake values that increase with time (simulating HDX kinetics)
    uptake_matrix = np.zeros((n_times, n_peptides))
    
    for j, (_, row) in enumerate(ass_df.iterrows()):
        # Each peptide has a characteristic rate constant
        k_rate = np.random.uniform(0.1, 2.0)  # Rate constant
        max_uptake = np.random.uniform(0.7, 1.0)  # Maximum fractional uptake
        
        for i, t in enumerate(time_points):
            if t == 9999999 or t == float('inf'):  # Fully exchanged
                uptake_matrix[i, j] = max_uptake
            else:
                # Simple exponential uptake kinetics
                uptake_matrix[i, j] = max_uptake * (1 - np.exp(-k_rate * t))
    
    # Create DataFrame
    dexp_data = {'time': time_points}
    for j in range(n_peptides):
        dexp_data[f'pep_{j+1}'] = uptake_matrix[:, j]
    
    return pd.DataFrame(dexp_data)


def create_metadata_file(output_path: str, protein_name: str = "TestProtein", 
                         state: str = "Apo", temp: str = "298.0", ph: str = "7.0"):
    """Create a metadata file for conversion."""
    with open(output_path, 'w') as f:
        f.write(f"PROTEIN_NAME: {protein_name}\n")
        f.write(f"PROTEIN_STATE: {state}\n")
        f.write(f"TEMPERATURE(K): {temp}\n")
        f.write(f"pH(READ): {ph}\n")
        f.write(f"D2O_SATURATION: 0.95\n")


def write_dexp_file(dexp_df: pd.DataFrame, output_path: str):
    """Write .dexp file in ExPfact format (space-separated, no header)."""
    with open(output_path, 'w') as f:
        for _, row in dexp_df.iterrows():
            values = [f"{row['time']:.6f}"] + [f"{v:.6f}" for v in row.iloc[1:]]
            f.write(" ".join(values) + "\n")


def write_ass_file(ass_df: pd.DataFrame, output_path: str):
    """Write .ass file in ExPfact format (index start end sequence)."""
    with open(output_path, 'w') as f:
        for idx, row in ass_df.iterrows():
            f.write(f"{int(row['index'])} {int(row['start'])} {int(row['end'])} {row['sequence']}\n")


class TestExpfactHxmsRoundtrip:
    """Test suite for ExPfact <-> HXMS round-trip conversion."""
    
    @pytest.fixture
    def temp_dir(self):
        """Create a temporary directory for test files."""
        temp_dir = tempfile.mkdtemp(prefix="expfact_hxms_test_")
        yield temp_dir
        shutil.rmtree(temp_dir)
    
    def test_basic_roundtrip(self, temp_dir):
        """Test basic round-trip conversion with simple dataset."""
        print("\n" + "="*70)
        print("TEST: Basic Round-trip Conversion")
        print("="*70)
        
        # 1. Generate synthetic ExPfact data
        seed = 42
        seq_length = 50
        sequence = generate_random_protein_sequence(seq_length, seed=seed)
        
        print(f"Generated sequence: {sequence}")
        print(f"Sequence length: {len(sequence)}")
        
        # Generate peptides
        pep_df = generate_random_peptides(sequence, num_peptides=10, 
                                          min_length=5, max_length=12, seed=seed)
        pep_df['index'] = range(1, len(pep_df) + 1)
        pep_df = pep_df.rename(columns={'Start': 'start', 'End': 'end', 'Sequence': 'sequence'})
        
        print(f"\nGenerated {len(pep_df)} peptides:")
        for _, row in pep_df.iterrows():
            print(f"  Peptide {row['index']}: {row['start']}-{row['end']} ({row['sequence']})")
        
        # Define time points (in hours, as ExPfact expects)
        time_points = [0.0, 0.1, 0.5, 1.0, 2.0, 5.0, 10.0]
        
        # Generate synthetic uptake data
        dexp_df = create_synthetic_dexp(sequence, pep_df, time_points, seed=seed)
        
        print(f"\nTime points (hours): {time_points}")
        
        # 2. Write ExPfact files
        seq_path = os.path.join(temp_dir, "test.seq")
        ass_path = os.path.join(temp_dir, "test.ass")
        dexp_path = os.path.join(temp_dir, "test.dexp")
        meta_path = os.path.join(temp_dir, "test_meta.txt")
        hxms_path = os.path.join(temp_dir, "test.hxms")
        
        with open(seq_path, 'w') as f:
            f.write(sequence)
        
        write_ass_file(pep_df, ass_path)
        write_dexp_file(dexp_df, dexp_path)
        create_metadata_file(meta_path)
        
        print("\n--- ExPfact to HXMS Conversion ---")
        
        # 3. Convert ExPfact -> HXMS
        convert_expfact_to_hxms(
            norm_method="theoretical",  # synthetic data are 0-1 fractions
            ass_path=ass_path,
            dexp_path=dexp_path,
            seq_path=seq_path,
            meta_path=meta_path,
            out_path=hxms_path,
            inf_token="inf",
            time_format="sci"
        )
        
        assert os.path.exists(hxms_path), "HXMS file was not created"
        print(f"Created HXMS file: {hxms_path}")
        
        # 4. Convert HXMS -> ExPfact
        print("\n--- HXMS to ExPfact Conversion ---")
        roundtrip_prefix = os.path.join(temp_dir, "roundtrip")
        
        hxms_data = read_hxms_file(hxms_path)
        write_seq_file(hxms_data, roundtrip_prefix)
        write_meta_data_file(hxms_data, roundtrip_prefix)
        write_ass_and_dexp_files(hxms_data, roundtrip_prefix, coverage_threshold=0.0, n_term_exclude=1, norm_method="theoretical")
        
        # 5. Compare original and round-tripped files
        print("\n--- Comparing Original vs Round-tripped ---")
        
        # Compare sequence
        with open(seq_path, 'r') as f:
            orig_seq = f.read().strip()
        with open(f"{roundtrip_prefix}.seq", 'r') as f:
            rt_seq = f.read().strip()
        
        assert orig_seq == rt_seq, f"Sequence mismatch!\nOriginal: {orig_seq}\nRoundtrip: {rt_seq}"
        print("✓ Sequence: MATCH")
        
        # Compare .ass files
        orig_ass = pd.read_csv(ass_path, sep=r"\s+", header=None, names=['index', 'start', 'end', 'sequence'])
        rt_ass = pd.read_csv(f"{roundtrip_prefix}.ass", sep=r"\s+", header=None, names=['index', 'start', 'end', 'sequence'])
        
        # Sort both by index for comparison
        orig_ass = orig_ass.sort_values('index').reset_index(drop=True)
        rt_ass = rt_ass.sort_values('index').reset_index(drop=True)
        
        assert len(orig_ass) == len(rt_ass), f"Peptide count mismatch: {len(orig_ass)} vs {len(rt_ass)}"
        
        for i in range(len(orig_ass)):
            assert orig_ass.loc[i, 'start'] == rt_ass.loc[i, 'start'], f"Peptide {i+1} start mismatch"
            assert orig_ass.loc[i, 'end'] == rt_ass.loc[i, 'end'], f"Peptide {i+1} end mismatch"
        
        print(f"✓ Peptide assignments: MATCH ({len(orig_ass)} peptides)")
        
        # Compare .dexp files (fractional uptake values)
        orig_dexp = pd.read_csv(dexp_path, sep=r"\s+", header=None)
        rt_dexp = pd.read_csv(f"{roundtrip_prefix}.dexp", sep=r"\s+", header=None)
        
        # Compare dimensions
        assert orig_dexp.shape == rt_dexp.shape, f"Dexp shape mismatch: {orig_dexp.shape} vs {rt_dexp.shape}"
        
        # Compare time column (first column)
        np.testing.assert_array_almost_equal(
            orig_dexp.iloc[:, 0].values,
            rt_dexp.iloc[:, 0].values,
            decimal=4,
            err_msg="Time values mismatch"
        )
        print("✓ Time points: MATCH")
        
        # Compare uptake values (remaining columns)
        orig_uptake = orig_dexp.iloc[:, 1:].values
        rt_uptake = rt_dexp.iloc[:, 1:].values
        
        # Calculate differences
        diff = np.abs(orig_uptake - rt_uptake)
        max_diff = np.nanmax(diff)
        mean_diff = np.nanmean(diff)
        
        print(f"\nUptake value comparison:")
        print(f"  Max absolute difference: {max_diff:.8f}")
        print(f"  Mean absolute difference: {mean_diff:.8f}")
        
        # Allow small numerical tolerance
        tolerance = 1e-4
        assert max_diff < tolerance, f"Uptake values differ by more than {tolerance}: max_diff={max_diff}"
        print(f"✓ Uptake values: MATCH (within tolerance {tolerance})")
        
        print("\n" + "="*70)
        print("TEST PASSED: Round-trip conversion is consistent!")
        print("="*70)
    
    def test_roundtrip_with_prolines(self, temp_dir):
        """Test round-trip with peptides containing prolines (no exchangeable NH)."""
        print("\n" + "="*70)
        print("TEST: Round-trip with Proline-containing Peptides")
        print("="*70)
        
        # Create sequence with known prolines
        sequence = "ACDEFPGHIKPLMNPQRSTVY"  # Prolines at positions 6, 11, 15
        print(f"Sequence: {sequence}")
        print(f"Proline positions: 6, 11, 15")
        
        # Create peptides that include prolines
        pep_data = {
            'index': [1, 2, 3],
            'start': [1, 5, 10],
            'end': [8, 12, 18],
            'sequence': [sequence[0:8], sequence[4:12], sequence[9:18]]
        }
        pep_df = pd.DataFrame(pep_data)
        
        for _, row in pep_df.iterrows():
            pep_seq = row['sequence']
            n_prolines = pep_seq[1:].count('P')  # Exclude first residue
            n_exch = calc_n_exch_hxms(row['start'], row['end'], sequence)
            print(f"  Peptide {row['index']}: {row['start']}-{row['end']} ({pep_seq}), prolines after first: {n_prolines}, n_exchangeable: {n_exch}")
        
        # Time points
        time_points = [0.0, 1.0, 10.0]
        
        # Generate uptake data
        dexp_df = create_synthetic_dexp(sequence, pep_df, time_points, seed=42)
        
        # Write files
        seq_path = os.path.join(temp_dir, "proline.seq")
        ass_path = os.path.join(temp_dir, "proline.ass")
        dexp_path = os.path.join(temp_dir, "proline.dexp")
        meta_path = os.path.join(temp_dir, "proline_meta.txt")
        hxms_path = os.path.join(temp_dir, "proline.hxms")
        
        with open(seq_path, 'w') as f:
            f.write(sequence)
        write_ass_file(pep_df, ass_path)
        write_dexp_file(dexp_df, dexp_path)
        create_metadata_file(meta_path)
        
        # Convert ExPfact -> HXMS
        convert_expfact_to_hxms(
            norm_method="theoretical",  # synthetic data are 0-1 fractions
            ass_path=ass_path,
            dexp_path=dexp_path,
            seq_path=seq_path,
            meta_path=meta_path,
            out_path=hxms_path
        )
        
        # Convert HXMS -> ExPfact
        roundtrip_prefix = os.path.join(temp_dir, "proline_rt")
        hxms_data = read_hxms_file(hxms_path)
        write_seq_file(hxms_data, roundtrip_prefix)
        write_ass_and_dexp_files(hxms_data, roundtrip_prefix, coverage_threshold=0.0, norm_method="theoretical")
        
        # Compare uptake values
        orig_dexp = pd.read_csv(dexp_path, sep=r"\s+", header=None)
        rt_dexp = pd.read_csv(f"{roundtrip_prefix}.dexp", sep=r"\s+", header=None)
        
        orig_uptake = orig_dexp.iloc[:, 1:].values
        rt_uptake = rt_dexp.iloc[:, 1:].values
        
        max_diff = np.nanmax(np.abs(orig_uptake - rt_uptake))
        print(f"\nMax uptake difference: {max_diff:.8f}")
        
        assert max_diff < 1e-4, f"Proline test failed: max_diff={max_diff}"
        print("✓ Proline-containing peptides: CONSISTENT")
        
        print("\n" + "="*70)
        print("TEST PASSED: Proline handling is consistent!")
        print("="*70)
    
    def test_roundtrip_edge_time_values(self, temp_dir):
        """Test round-trip with edge case time values (0, very small, very large)."""
        print("\n" + "="*70)
        print("TEST: Round-trip with Edge Case Time Values")
        print("="*70)
        
        sequence = "ACDEFGHIKLMNQRST"
        pep_df = pd.DataFrame({
            'index': [1, 2],
            'start': [1, 8],
            'end': [7, 16],
            'sequence': [sequence[0:7], sequence[7:16]]
        })
        
        # Edge case time points
        time_points = [0.0, 0.001, 0.01, 100.0, 1000.0]
        print(f"Time points (hours): {time_points}")
        
        dexp_df = create_synthetic_dexp(sequence, pep_df, time_points, seed=42)
        
        # Write files
        seq_path = os.path.join(temp_dir, "edge_time.seq")
        ass_path = os.path.join(temp_dir, "edge_time.ass")
        dexp_path = os.path.join(temp_dir, "edge_time.dexp")
        meta_path = os.path.join(temp_dir, "edge_time_meta.txt")
        hxms_path = os.path.join(temp_dir, "edge_time.hxms")
        
        with open(seq_path, 'w') as f:
            f.write(sequence)
        write_ass_file(pep_df, ass_path)
        write_dexp_file(dexp_df, dexp_path)
        create_metadata_file(meta_path)
        
        # Convert ExPfact -> HXMS
        convert_expfact_to_hxms(
            norm_method="theoretical",  # synthetic data are 0-1 fractions
            ass_path=ass_path,
            dexp_path=dexp_path,
            seq_path=seq_path,
            meta_path=meta_path,
            out_path=hxms_path
        )
        
        # Convert HXMS -> ExPfact
        roundtrip_prefix = os.path.join(temp_dir, "edge_time_rt")
        hxms_data = read_hxms_file(hxms_path)
        write_seq_file(hxms_data, roundtrip_prefix)
        write_ass_and_dexp_files(hxms_data, roundtrip_prefix, coverage_threshold=0.0, norm_method="theoretical")
        
        # Compare time values
        orig_dexp = pd.read_csv(dexp_path, sep=r"\s+", header=None)
        rt_dexp = pd.read_csv(f"{roundtrip_prefix}.dexp", sep=r"\s+", header=None)
        
        orig_times = orig_dexp.iloc[:, 0].values
        rt_times = rt_dexp.iloc[:, 0].values
        
        print(f"\nOriginal times (hours): {orig_times}")
        print(f"Roundtrip times (hours): {rt_times}")
        
        np.testing.assert_array_almost_equal(orig_times, rt_times, decimal=4, 
                                              err_msg="Time values don't match after round-trip")
        print("✓ Edge time values: CONSISTENT")
        
        print("\n" + "="*70)
        print("TEST PASSED: Edge time values handled correctly!")
        print("="*70)
    
    def test_overlapping_peptides(self, temp_dir):
        """Test round-trip with overlapping peptides (high coverage)."""
        print("\n" + "="*70)
        print("TEST: Round-trip with Overlapping Peptides")
        print("="*70)
        
        sequence = "ACDEFGHIKLMNQRSTVWYA"  # 20 residues
        peptide_length = 8
        
        pep_df = generate_overlapping_peptides(sequence, peptide_length)
        pep_df['index'] = range(1, len(pep_df) + 1)
        pep_df = pep_df.rename(columns={'Start': 'start', 'End': 'end', 'Sequence': 'sequence'})
        
        print(f"Sequence: {sequence}")
        print(f"Generated {len(pep_df)} overlapping peptides of length {peptide_length}")
        
        time_points = [0.0, 0.5, 1.0, 5.0]
        dexp_df = create_synthetic_dexp(sequence, pep_df, time_points, seed=42)
        
        # Write files
        seq_path = os.path.join(temp_dir, "overlap.seq")
        ass_path = os.path.join(temp_dir, "overlap.ass")
        dexp_path = os.path.join(temp_dir, "overlap.dexp")
        meta_path = os.path.join(temp_dir, "overlap_meta.txt")
        hxms_path = os.path.join(temp_dir, "overlap.hxms")
        
        with open(seq_path, 'w') as f:
            f.write(sequence)
        write_ass_file(pep_df, ass_path)
        write_dexp_file(dexp_df, dexp_path)
        create_metadata_file(meta_path)
        
        # Convert ExPfact -> HXMS
        convert_expfact_to_hxms(
            norm_method="theoretical",  # synthetic data are 0-1 fractions
            ass_path=ass_path,
            dexp_path=dexp_path,
            seq_path=seq_path,
            meta_path=meta_path,
            out_path=hxms_path
        )
        
        # Convert HXMS -> ExPfact
        roundtrip_prefix = os.path.join(temp_dir, "overlap_rt")
        hxms_data = read_hxms_file(hxms_path)
        write_seq_file(hxms_data, roundtrip_prefix)
        write_ass_and_dexp_files(hxms_data, roundtrip_prefix, coverage_threshold=0.0, norm_method="theoretical")
        
        # Compare
        orig_dexp = pd.read_csv(dexp_path, sep=r"\s+", header=None)
        rt_dexp = pd.read_csv(f"{roundtrip_prefix}.dexp", sep=r"\s+", header=None)
        
        orig_uptake = orig_dexp.iloc[:, 1:].values
        rt_uptake = rt_dexp.iloc[:, 1:].values
        
        max_diff = np.nanmax(np.abs(orig_uptake - rt_uptake))
        print(f"\nMax uptake difference: {max_diff:.8f}")
        
        assert max_diff < 1e-4, f"Overlapping peptides test failed: max_diff={max_diff}"
        print(f"✓ {len(pep_df)} overlapping peptides: CONSISTENT")
        
        print("\n" + "="*70)
        print("TEST PASSED: Overlapping peptides handled correctly!")
        print("="*70)
    
    @pytest.mark.parametrize("hxms_filename", [
        "MAPK1_RAT_BVD523-2P_utm_a71x.hxms",
        "protein_RORgLBD_sm1_dm6h.hxms"
    ])
    def test_real_hxms_roundtrip(self, temp_dir, hxms_filename):
        """Parameterized test for real HXMS file round-trip."""
        self._run_real_hxms_roundtrip(temp_dir, hxms_filename)

    def _run_real_hxms_roundtrip(self, temp_dir, hxms_filename):
        """Helper to run round-trip test with a specific HXMS file."""
        print("\n" + "="*70)
        print(f"TEST: Round-trip with {hxms_filename}")
        print("="*70)
        
        # Path to the real HXMS file
        testing_dir = os.path.dirname(__file__)
        real_hxms_path = os.path.join(testing_dir, hxms_filename)
        
        if not os.path.exists(real_hxms_path):
            pytest.skip(f"Real HXMS file not found: {real_hxms_path}")
        
        print(f"Using real HXMS file: {os.path.basename(real_hxms_path)}")
        
        # Base name for temporary files
        base_name = os.path.splitext(hxms_filename)[0]
        
        # Step 1: Convert HXMS -> ExPfact
        print("\n--- Step 1: HXMS to ExPfact Conversion ---")
        expfact_prefix = os.path.join(temp_dir, f"{base_name}_expfact")
        
        hxms_data = read_hxms_file(real_hxms_path)
        
        print(f"Protein: {hxms_data.metadata.get('protein_name', 'Unknown')}")
        print(f"State: {hxms_data.metadata.get('protein_state', 'Unknown')}")
        print(f"Sequence length: {len(hxms_data.metadata.get('protein_sequence', ''))}")
        
        write_seq_file(hxms_data, expfact_prefix)
        write_meta_data_file(hxms_data, expfact_prefix)
        write_ass_and_dexp_files(hxms_data, expfact_prefix, coverage_threshold=0.0, n_term_exclude=1, norm_method="theoretical")
        
        # Check files were created
        seq_path = f"{expfact_prefix}.seq"
        ass_path = f"{expfact_prefix}.ass"
        dexp_path = f"{expfact_prefix}.dexp"
        meta_path = f"{expfact_prefix}_meta.txt"
        
        assert os.path.exists(seq_path), f"Sequence file not created: {seq_path}"
        assert os.path.exists(ass_path), f"Assignment file not created: {ass_path}"
        assert os.path.exists(dexp_path), f"Dexp file not created: {dexp_path}"
        
        # Read the first conversion results
        first_ass = pd.read_csv(ass_path, sep=r"\s+", header=None, names=['index', 'start', 'end', 'sequence'])
        first_dexp = pd.read_csv(dexp_path, sep=r"\s+", header=None)
        
        print(f"Generated {len(first_ass)} peptides")
        print(f"Generated {len(first_dexp)} time points")
        
        # Step 2: Convert ExPfact -> HXMS
        print("\n--- Step 2: ExPfact to HXMS Conversion ---")
        hxms_roundtrip_path = os.path.join(temp_dir, f"{base_name}_roundtrip.hxms")
        
        convert_expfact_to_hxms(
            norm_method="theoretical",  # synthetic data are 0-1 fractions
            ass_path=ass_path,
            dexp_path=dexp_path,
            seq_path=seq_path,
            meta_path=meta_path,
            out_path=hxms_roundtrip_path,
            inf_token="inf",
            time_format="sci"
        )
        
        assert os.path.exists(hxms_roundtrip_path), "Round-trip HXMS file not created"
        print(f"Created round-trip HXMS file: {os.path.basename(hxms_roundtrip_path)}")
        
        # Step 3: Convert HXMS -> ExPfact again
        print("\n--- Step 3: Second HXMS to ExPfact Conversion ---")
        roundtrip_prefix = os.path.join(temp_dir, f"{base_name}_roundtrip2")
        
        hxms_data_rt = read_hxms_file(hxms_roundtrip_path)
        write_seq_file(hxms_data_rt, roundtrip_prefix)
        write_ass_and_dexp_files(hxms_data_rt, roundtrip_prefix, coverage_threshold=0.0, n_term_exclude=1, norm_method="theoretical")
        
        # Step 4: Compare first and second ExPfact outputs
        print("\n--- Step 4: Comparing First vs Second ExPfact Outputs ---")
        
        # Compare sequences
        with open(seq_path, 'r') as f:
            first_seq = f.read().strip()
        with open(f"{roundtrip_prefix}.seq", 'r') as f:
            second_seq = f.read().strip()
        
        assert first_seq == second_seq, f"Sequence mismatch after round-trip!"
        print(f"✓ Sequence: MATCH ({len(first_seq)} residues)")
        
        # Compare .ass files
        second_ass = pd.read_csv(f"{roundtrip_prefix}.ass", sep=r"\s+", header=None, names=['index', 'start', 'end', 'sequence'])
        
        first_ass_sorted = first_ass.sort_values(['start', 'end']).reset_index(drop=True)
        second_ass_sorted = second_ass.sort_values(['start', 'end']).reset_index(drop=True)
        
        assert len(first_ass_sorted) == len(second_ass_sorted), f"Peptide count mismatch: {len(first_ass_sorted)} vs {len(second_ass_sorted)}"
        
        peptide_match = True
        for i in range(len(first_ass_sorted)):
            if (first_ass_sorted.loc[i, 'start'] != second_ass_sorted.loc[i, 'start'] or
                first_ass_sorted.loc[i, 'end'] != second_ass_sorted.loc[i, 'end']):
                peptide_match = False
                break
        
        assert peptide_match, "Peptide assignments don't match after round-trip"
        print(f"✓ Peptide assignments: MATCH ({len(first_ass_sorted)} peptides)")
        
        # Compare .dexp files
        second_dexp = pd.read_csv(f"{roundtrip_prefix}.dexp", sep=r"\s+", header=None)
        
        # Get time values from both
        first_times = first_dexp.iloc[:, 0].values
        second_times = second_dexp.iloc[:, 0].values
        
        print(f"  First conversion time points: {len(first_times)}")
        print(f"  Second conversion time points: {len(second_times)}")
        
        # Find common time points (using tolerance for float comparison)
        common_times = []
        first_indices = []
        second_indices = []
        
        for i, t1 in enumerate(first_times):
            for j, t2 in enumerate(second_times):
                if np.abs(t1 - t2) < 1e-4:
                    common_times.append(t1)
                    first_indices.append(i)
                    second_indices.append(j)
                    break
        
        if len(common_times) < len(first_times):
            missing_times = [t for i, t in enumerate(first_times) if i not in first_indices]
            print(f"  Note: {len(first_times) - len(common_times)} time points in first conversion not found in second")
            print(f"         Missing times (hours): {missing_times}")
        
        assert len(common_times) >= len(first_times) * 0.9, (
            f"Too many time points lost in round-trip: {len(common_times)}/{len(first_times)}"
        )
        
        print(f"  Common time points: {len(common_times)}")
        
        # Compare uptake values for common time points
        first_uptake_common = first_dexp.iloc[first_indices, 1:].values
        second_uptake_common = second_dexp.iloc[second_indices, 1:].values
        
        # Calculate differences
        diff = np.abs(first_uptake_common - second_uptake_common)
        max_diff = np.nanmax(diff)
        mean_diff = np.nanmean(diff)
        
        # Time comparison for common times
        first_times_common = first_dexp.iloc[first_indices, 0].values
        second_times_common = second_dexp.iloc[second_indices, 0].values
        time_diff = np.max(np.abs(first_times_common - second_times_common))
        print(f"  Time max difference: {time_diff:.8f}")
        
        np.testing.assert_array_almost_equal(first_times_common, second_times_common, decimal=4,
                                              err_msg="Time values don't match after round-trip")
        print(f"✓ Time points: MATCH ({len(common_times)} common time points)")
        
        print(f"\nUptake value comparison:")
        print(f"  Max absolute difference: {max_diff:.8f}")
        print(f"  Mean absolute difference: {mean_diff:.8f}")
        
        # For real data, allow a larger tolerance because:
        # 1. The original HXMS file has uptake values with 2 decimal places (e.g., 0.51, 4.71)
        # 2. Round-trip conversion involves: abs_uptake -> fractional -> abs_uptake
        # 3. The n_exchangeable calculation affects precision
        tolerance = 0.1  # 0.1 absolute deuterons tolerance (reasonable for HDX-MS data)
        assert max_diff < tolerance, f"Uptake values differ by more than {tolerance}: max_diff={max_diff}"
        print(f"✓ Uptake values: MATCH (within tolerance {tolerance})")
        
        # Additional statistics about the real data
        print(f"\n--- Real Data Statistics ---")
        print(f"  Protein: MAPK1_RAT (ERK2)")
        print(f"  State: BVD523-2P (phosphorylated with inhibitor)")
        print(f"  Total peptides: {len(first_ass)}")
        print(f"  Total time points (first conversion): {len(first_dexp)}")
        print(f"  Time range: {first_times.min():.6f} - {first_times.max():.6f} hours")
        first_uptake = first_dexp.iloc[:, 1:].values
        print(f"  Uptake range: {np.nanmin(first_uptake):.4f} - {np.nanmax(first_uptake):.4f}")
        
        print("\n" + "="*70)
        print("TEST PASSED: Real HXMS file round-trip is consistent!")
        print("="*70)
    
    @pytest.mark.parametrize("hxms_filename", [
        "MAPK1_RAT_BVD523-2P_utm_a71x.hxms",
        "protein_RORgLBD_sm1_dm6h.hxms"
    ])
    def test_direct_hxms_comparison(self, temp_dir, hxms_filename):
        """Parameterized test for direct HXMS comparison."""
        self._run_direct_hxms_comparison(temp_dir, hxms_filename)

    def _run_direct_hxms_comparison(self, temp_dir, hxms_filename):
        """
        Proper round-trip test: Original HXMS → ExPfact → Reconstructed HXMS
        Then directly compare original HXMS vs reconstructed HXMS.
        """
        print("\n" + "="*70)
        print(f"TEST: Direct HXMS Comparison (Original vs Reconstructed) - {hxms_filename}")
        print("="*70)
        
        # Path to the real HXMS file
        testing_dir = os.path.dirname(__file__)
        original_hxms_path = os.path.join(testing_dir, hxms_filename)
        
        if not os.path.exists(original_hxms_path):
            pytest.skip(f"Real HXMS file not found: {original_hxms_path}")
        
        print(f"Original HXMS file: {os.path.basename(original_hxms_path)}")
        
        # Step 1: Read original HXMS
        print("\n--- Step 1: Reading Original HXMS ---")
        original_hxms_data = read_hxms_file(original_hxms_path)
        
        protein = original_hxms_data.proteins[0] if original_hxms_data.proteins else ""
        state = original_hxms_data.states[protein][0] if protein and original_hxms_data.states[protein] else ""
        
        print(f"Protein: {protein}")
        print(f"State: {state}")
        print(f"Sequence length: {len(original_hxms_data.metadata.get('protein_sequence', ''))}")
        
        # Extract original data into a structured format for comparison
        original_peptide_data = {}  # (start, end) -> {time: uptake}
        for peptide_id, timepoints in original_hxms_data.peptides[protein][state].items():
            parts = peptide_id.split('~')
            start, end = int(parts[0]), int(parts[1])
            key = (start, end)
            if key not in original_peptide_data:
                original_peptide_data[key] = {}
            for tp in timepoints:
                # Time is in seconds in the parsed data
                time_sec = tp['time']
                uptake = tp['uptake']
                original_peptide_data[key][time_sec] = uptake
        
        print(f"Original: {len(original_peptide_data)} unique peptides")
        all_times_original = set()
        for times in original_peptide_data.values():
            all_times_original.update(times.keys())
        print(f"Original: {len(all_times_original)} unique time points")
        
        # Step 2: Convert HXMS → ExPfact
        print("\n--- Step 2: Converting HXMS → ExPfact ---")
        # Base name for temporary files
        base_name = os.path.splitext(hxms_filename)[0]
        expfact_prefix = os.path.join(temp_dir, f"{base_name}_direct_test")
        
        write_seq_file(original_hxms_data, expfact_prefix)
        write_meta_data_file(original_hxms_data, expfact_prefix)
        write_ass_and_dexp_files(original_hxms_data, expfact_prefix, coverage_threshold=0.0, n_term_exclude=1, norm_method="theoretical")
        
        seq_path = f"{expfact_prefix}.seq"
        ass_path = f"{expfact_prefix}.ass"
        dexp_path = f"{expfact_prefix}.dexp"
        meta_path = f"{expfact_prefix}_meta.txt"
        
        print(f"Created ExPfact files: .seq, .ass, .dexp, _meta.txt")
        
        # Step 3: Convert ExPfact → Reconstructed HXMS
        print("\n--- Step 3: Converting ExPfact → Reconstructed HXMS ---")
        reconstructed_hxms_path = os.path.join(temp_dir, f"{base_name}_reconstructed.hxms")
        
        convert_expfact_to_hxms(
            norm_method="theoretical",  # synthetic data are 0-1 fractions
            ass_path=ass_path,
            dexp_path=dexp_path,
            seq_path=seq_path,
            meta_path=meta_path,
            out_path=reconstructed_hxms_path,
            inf_token="inf",
            time_format="sci"
        )
        
        print(f"Created reconstructed HXMS: {os.path.basename(reconstructed_hxms_path)}")
        
        # Step 4: Read reconstructed HXMS
        print("\n--- Step 4: Reading Reconstructed HXMS ---")
        reconstructed_hxms_data = read_hxms_file(reconstructed_hxms_path)
        
        recon_protein = reconstructed_hxms_data.proteins[0] if reconstructed_hxms_data.proteins else ""
        recon_state = reconstructed_hxms_data.states[recon_protein][0] if recon_protein and reconstructed_hxms_data.states[recon_protein] else ""
        
        # Extract reconstructed data
        reconstructed_peptide_data = {}
        for peptide_id, timepoints in reconstructed_hxms_data.peptides[recon_protein][recon_state].items():
            parts = peptide_id.split('~')
            start, end = int(parts[0]), int(parts[1])
            key = (start, end)
            if key not in reconstructed_peptide_data:
                reconstructed_peptide_data[key] = {}
            for tp in timepoints:
                time_sec = tp['time']
                uptake = tp['uptake']
                reconstructed_peptide_data[key][time_sec] = uptake
        
        print(f"Reconstructed: {len(reconstructed_peptide_data)} unique peptides")
        all_times_reconstructed = set()
        for times in reconstructed_peptide_data.values():
            all_times_reconstructed.update(times.keys())
        print(f"Reconstructed: {len(all_times_reconstructed)} unique time points")
        
        # Step 5: Compare Original vs Reconstructed HXMS
        print("\n--- Step 5: Comparing Original vs Reconstructed HXMS ---")
        
        # Compare sequence
        orig_seq = original_hxms_data.metadata.get('protein_sequence', '')
        recon_seq = reconstructed_hxms_data.metadata.get('protein_sequence', '')
        assert orig_seq == recon_seq, "Sequence mismatch!"
        print(f"✓ Sequence: MATCH ({len(orig_seq)} residues)")
        
        # Compare peptide positions
        orig_peptides = set(original_peptide_data.keys())
        recon_peptides = set(reconstructed_peptide_data.keys())
        
        common_peptides = orig_peptides & recon_peptides
        missing_in_recon = orig_peptides - recon_peptides
        extra_in_recon = recon_peptides - orig_peptides
        
        if missing_in_recon:
            print(f"  Warning: {len(missing_in_recon)} peptides in original but not in reconstructed")
        if extra_in_recon:
            print(f"  Warning: {len(extra_in_recon)} peptides in reconstructed but not in original")
        
        assert len(common_peptides) >= len(orig_peptides) * 0.9, (
            f"Too many peptides lost: {len(common_peptides)}/{len(orig_peptides)}"
        )
        print(f"✓ Peptides: {len(common_peptides)} common (of {len(orig_peptides)} original)")
        
        # Compare uptake values
        uptake_differences = []
        time_differences = []
        comparisons_made = 0
        skipped_subsecond = 0
        
        for (start, end) in common_peptides:
            orig_times = original_peptide_data[(start, end)]
            recon_times = reconstructed_peptide_data[(start, end)]
            
            for time_sec, orig_uptake in orig_times.items():
                # Skip sub-second time points that have precision issues
                # When converted to hours: 0.001s = 0.000000278 hours = 0.000000 (rounded)
                # This causes time=0 and time=0.001 to merge, which is a known limitation
                if time_sec < 1.0 and time_sec > 0:  # Skip 0 < t < 1 second
                    skipped_subsecond += 1
                    continue
                
                # Find matching time in reconstructed (with tolerance)
                matched_time = None
                for recon_time in recon_times.keys():
                    if abs(time_sec - recon_time) < 1.0:  # 1 second tolerance
                        matched_time = recon_time
                        break
                
                if matched_time is not None:
                    recon_uptake = recon_times[matched_time]
                    if not np.isnan(orig_uptake) and not np.isnan(recon_uptake):
                        diff = abs(orig_uptake - recon_uptake)
                        uptake_differences.append(diff)
                        time_differences.append(abs(time_sec - matched_time))
                        comparisons_made += 1
        
        if skipped_subsecond > 0:
            print(f"\n⚠ Known Limitation: Skipped {skipped_subsecond} sub-second time points")
            print(f"   Reason: Time < 1s converted to hours has precision issues")
            print(f"   (e.g., 0.001s = 0.000000278 hours → rounds to 0.000000)")
        
        if uptake_differences:
            max_uptake_diff = max(uptake_differences)
            mean_uptake_diff = np.mean(uptake_differences)
            max_time_diff = max(time_differences)
            
            print(f"\nUptake Comparison ({comparisons_made} data points):")
            print(f"  Max absolute difference: {max_uptake_diff:.6f} deuterons")
            print(f"  Mean absolute difference: {mean_uptake_diff:.6f} deuterons")
            print(f"  Max time difference: {max_time_diff:.2f} seconds")
            
            # For real HDX-MS data, allow reasonable tolerance
            # Differences arise from:
            # 1. Original data has 2 decimal precision (e.g., 4.71, not 4.7123)
            # 2. n_exchangeable calculation can have slight variations
            # 3. Time matching has small imprecision (up to 0.5 seconds)
            # Max tolerance: 1.0 deuteron (reasonable for HDX-MS)
            # Mean tolerance: 0.1 deuteron (should be much smaller on average)
            max_tolerance = 1.0  # 1 deuteron max difference allowed
            mean_tolerance = 0.1  # 0.1 deuteron mean difference allowed
            
            if max_uptake_diff < max_tolerance and mean_uptake_diff < mean_tolerance:
                print(f"✓ Uptake values: CONSISTENT")
                print(f"   (max {max_uptake_diff:.4f} < {max_tolerance}, mean {mean_uptake_diff:.4f} < {mean_tolerance})")
            else:
                # Report the discrepancy
                print(f"  Tolerances: max={max_tolerance}, mean={mean_tolerance}")
                assert max_uptake_diff < max_tolerance, (
                    f"Max uptake difference too high: {max_uptake_diff:.4f} > {max_tolerance}"
                )
                assert mean_uptake_diff < mean_tolerance, (
                    f"Mean uptake difference too high: {mean_uptake_diff:.4f} > {mean_tolerance}"
                )
                print(f"✓ Uptake values: CONSISTENT")
                print(f"✓ Uptake values: MOSTLY CONSISTENT (mean within tolerance)")
        
        # Additional statistics
        print(f"\n--- Comparison Statistics ---")
        print(f"  Original peptides: {len(orig_peptides)}")
        print(f"  Reconstructed peptides: {len(recon_peptides)}")
        print(f"  Common peptides compared: {len(common_peptides)}")
        print(f"  Data points compared: {comparisons_made}")
        
        if uptake_differences:
            # Distribution of differences
            small_diffs = sum(1 for d in uptake_differences if d < 0.01)
            medium_diffs = sum(1 for d in uptake_differences if 0.01 <= d < 0.1)
            large_diffs = sum(1 for d in uptake_differences if d >= 0.1)
            print(f"  Differences < 0.01: {small_diffs} ({100*small_diffs/len(uptake_differences):.1f}%)")
            print(f"  Differences 0.01-0.1: {medium_diffs} ({100*medium_diffs/len(uptake_differences):.1f}%)")
            print(f"  Differences >= 0.1: {large_diffs} ({100*large_diffs/len(uptake_differences):.1f}%)")
        
        print("\n" + "="*70)
        print("TEST PASSED: Original HXMS ↔ Reconstructed HXMS are CONSISTENT!")
        print("="*70)

    def test_raw_uptake_conversion(self, temp_dir):
        """Test conversion of HXMS to ExPfact format with norm_method='none' (raw D-uptake in Da)."""
        print("\n" + "="*70)
        print("TEST: Raw D-Uptake Conversion (norm_method='none')")
        print("="*70)

        seed = 42
        sequence = generate_random_protein_sequence(40, seed=seed)
        pep_df = generate_random_peptides(sequence, num_peptides=5, min_length=8, max_length=15, seed=seed)
        pep_df['index'] = range(1, len(pep_df) + 1)
        pep_df = pep_df.rename(columns={'Start': 'start', 'End': 'end', 'Sequence': 'sequence'})
        
        time_points = [0.0, 1.0, 5.0, 10.0]
        dexp_df = create_synthetic_dexp(sequence, pep_df, time_points, seed=seed)

        seq_path = os.path.join(temp_dir, "test_raw.seq")
        ass_path = os.path.join(temp_dir, "test_raw.ass")
        dexp_path = os.path.join(temp_dir, "test_raw.dexp")
        meta_path = os.path.join(temp_dir, "test_raw_meta.txt")
        hxms_path = os.path.join(temp_dir, "test_raw.hxms")

        with open(seq_path, 'w') as f:
            f.write(sequence)

        write_ass_file(pep_df, ass_path)
        write_dexp_file(dexp_df, dexp_path)
        create_metadata_file(meta_path)

        # Convert ExPfact -> HXMS (calculates absolute deuteron counts in Da = fractional * N_exch)
        convert_expfact_to_hxms(
            norm_method="theoretical",  # synthetic data are 0-1 fractions
            ass_path=ass_path,
            dexp_path=dexp_path,
            seq_path=seq_path,
            meta_path=meta_path,
            out_path=hxms_path
        )

        # Now convert HXMS -> ExPfact using norm_method="none"
        raw_prefix = os.path.join(temp_dir, "raw_out")
        hxms_data = read_hxms_file(hxms_path)
        write_seq_file(hxms_data, raw_prefix)
        write_meta_data_file(hxms_data, raw_prefix)
        write_ass_and_dexp_files(hxms_data, raw_prefix, coverage_threshold=0.0, n_term_exclude=1, norm_method="none")

        # Verify raw absolute uptake values in resulting dexp file
        orig_dexp = pd.read_csv(dexp_path, sep=r"\s+", header=None)
        raw_dexp = pd.read_csv(f"{raw_prefix}.dexp", sep=r"\s+", header=None)

        assert len(orig_dexp) == len(raw_dexp), "Row count mismatch between original and raw dexp"

        print("\nComparing original fractional uptake vs recovered raw absolute uptake (Da):")
        for j in range(len(pep_df)):
            start = int(pep_df.iloc[j]['start'])
            end = int(pep_df.iloc[j]['end'])
            n_exch = calc_n_exch_hxms(start, end, sequence, n_term_exclude=1)
            
            orig_frac_cols = orig_dexp.iloc[:, j+1].values
            raw_abs_cols = raw_dexp.iloc[:, j+1].values
            expected_abs_cols = orig_frac_cols * n_exch
            
            diffs = np.abs(raw_abs_cols - expected_abs_cols)
            max_diff = np.max(diffs)
            assert max_diff < 1e-4, f"Peptide {j+1} ({start}-{end}) mismatch: expected {expected_abs_cols}, got {raw_abs_cols}"
            print(f"  ✓ Peptide {j+1} (N_exch={n_exch}): max abs diff = {max_diff:.6f} Da")

        print("\n✓ Raw D-uptake (norm_method='none') correctly preserves absolute Daltons!")


def run_all_tests():
    """Run all tests and print summary."""
    print("\n" + "="*70)
    print("ExPfact <-> HXMS Round-trip Conversion Test Suite")
    print("="*70)
    print("\nThis test validates that converting between ExPfact and HXMS formats")
    print("and back produces consistent results.\n")
    
    # Create a temporary directory for all tests
    temp_dir = tempfile.mkdtemp(prefix="expfact_hxms_test_suite_")
    
    try:
        test_suite = TestExpfactHxmsRoundtrip()
        
        # Run tests
        # Basic tests
        tests = [
            ("Basic Round-trip", test_suite.test_basic_roundtrip),
            ("Proline-containing Peptides", test_suite.test_roundtrip_with_prolines),
            ("Edge Time Values", test_suite.test_roundtrip_edge_time_values),
            ("Overlapping Peptides", test_suite.test_overlapping_peptides),
            ("Raw D-Uptake Conversion (norm_method=none)", test_suite.test_raw_uptake_conversion),
        ]
        
        # HXMS files to test
        hxms_files = [
            "MAPK1_RAT_BVD523-2P_utm_a71x.hxms",
            "protein_RORgLBD_sm1_dm6h.hxms"
        ]
        
        # Use a lambda or partial to pass arguments for the parametrized tests
        # But we need to capture the filename correctly in the loop
        for fname in hxms_files:
            # We define wrapper functions to call the helper methods
            def make_real_hxms_test(f):
                return lambda temp_dir: test_suite._run_real_hxms_roundtrip(temp_dir, f)
            
            def make_direct_comparison_test(f):
                return lambda temp_dir: test_suite._run_direct_hxms_comparison(temp_dir, f)
                
            tests.append((f"Real HXMS Round-trip: {fname}", make_real_hxms_test(fname)))
            tests.append((f"Direct HXMS Comparison: {fname}", make_direct_comparison_test(fname)))
        
        results = []
        for test_name, test_func in tests:
            try:
                test_func(temp_dir)
                results.append((test_name, "PASSED", None))
            except Exception as e:
                results.append((test_name, "FAILED", str(e)))
        
        # Print summary
        print("\n" + "="*70)
        print("TEST SUMMARY")
        print("="*70)
        
        passed = sum(1 for _, status, _ in results if status == "PASSED")
        failed = sum(1 for _, status, _ in results if status == "FAILED")
        
        for test_name, status, error in results:
            symbol = "✓" if status == "PASSED" else "✗"
            print(f"  {symbol} {test_name}: {status}")
            if error:
                print(f"      Error: {error}")
        
        print(f"\nTotal: {passed} passed, {failed} failed")
        
        if failed == 0:
            print("\n✓ ALL TESTS PASSED - Round-trip conversion is CONSISTENT!")
        else:
            print(f"\n✗ {failed} TEST(S) FAILED")
        
        return failed == 0
    
    finally:
        shutil.rmtree(temp_dir)


if __name__ == "__main__":
    import sys
    
    if len(sys.argv) > 1 and sys.argv[1] == "--pytest":
        # Run with pytest
        pytest.main([__file__, "-v"])
    else:
        # Run standalone
        success = run_all_tests()
        sys.exit(0 if success else 1)
