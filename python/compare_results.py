#!/usr/bin/env python3
"""
ExPfact Results Comparison Script

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Compares ExPfact optimization results against ground truth data: ln(P)
    values vs average.pfact (or the best run from all.sp), and ground
    truth Dexp vs the best Dpred (identified from the diff.list
    leaderboard). Supports multiple result folders for batch comparison
    and reports MAE, RMSE, R^2, Pearson and Spearman correlation for each
    comparison.

Inputs:
    --lnp_true   ground-truth .pfact file (optional)
    --dexp       ground-truth deuterium uptake file (optional)
    --folders    one or more result folders to compare

Outputs:
    ln(P) comparison PNG (600 DPI), deuterium uptake curves as a
    multi-page PDF (300 DPI, all peptides, 5 per row), scatter plot PNGs
    (600 DPI), and printed/logged comparison metrics.

Usage:
    python compare_results.py --lnp_true <file> --folders <folder1> [folder2 ...]
    python compare_results.py --dexp <file> --folders <folder1> [folder2 ...]
    python compare_results.py --lnp_true <file> --dexp <file> --folders <folder1> [folder2 ...]
"""

import argparse
import sys
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.axes import Axes
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.ticker import MaxNLocator
from pathlib import Path
from typing import Dict, List, Tuple, Optional
import logging
import math
from datetime import datetime
from scipy import stats
from sklearn.cluster import KMeans, DBSCAN
from sklearn.preprocessing import StandardScaler
from sklearn.neighbors import NearestNeighbors

# Setup logging
logging.basicConfig(level=logging.INFO, format='%(levelname)s: %(message)s')
logger = logging.getLogger(__name__)


def generate_distinct_colors(n: int) -> List[Tuple[float, float, float, float]]:
    """
    Generate n perceptually distinct colors using HSL color space.

    This function creates maximally distinct colors by:
    - Evenly spacing hues across the color wheel
    - Varying saturation and lightness to increase distinction
    - Optimizing for visibility on both screen and print

    Parameters:
        n: Number of distinct colors needed

    Returns:
        List of RGBA tuples (each value in range [0, 1])
    """
    import colorsys

    colors = []

    # For small numbers, use a carefully selected palette
    if n <= 10:
        # Hand-picked highly distinct colors
        base_colors = [
            '#1f77b4',  # Blue
            '#ff7f0e',  # Orange
            '#2ca02c',  # Green
            '#d62728',  # Red
            '#9467bd',  # Purple
            '#8c564b',  # Brown
            '#e377c2',  # Pink
            '#7f7f7f',  # Gray
            '#bcbd22',  # Olive
            '#17becf',  # Cyan
        ]

        for i in range(n):
            hex_color = base_colors[i]
            # Convert hex to RGB
            rgb = tuple(int(hex_color[j:j+2], 16) / 255.0 for j in (1, 3, 5))
            colors.append((*rgb, 1.0))  # Add alpha channel
    else:
        # For larger numbers, generate colors in HSL space
        for i in range(n):
            # Evenly space hues around the color wheel
            hue = i / n

            # Alternate saturation and lightness to increase distinction
            # High saturation makes colors vivid
            saturation = 0.65 + (i % 3) * 0.125  # Range: 0.65 - 0.90

            # Medium lightness for good visibility
            lightness = 0.45 + (i % 2) * 0.10  # Range: 0.45 - 0.65

            # Convert HSL to RGB
            rgb = colorsys.hls_to_rgb(hue, lightness, saturation)
            colors.append((*rgb, 1.0))  # Add alpha channel

    return colors


def get_marker_styles(n: int) -> List[str]:
    """
    Generate a list of n distinct marker styles for plotting.

    Parameters:
        n: Number of distinct markers needed

    Returns:
        List of matplotlib marker strings
    """
    # Marker styles that are visually distinct and work well for data plots
    base_markers = ['o', 's', '^', 'D', 'v', 'p', '*', 'X', 'P', 'h', '<', '>', 'd', 'H']

    # Cycle through markers if n is larger than the base list
    markers = []
    for i in range(n):
        markers.append(base_markers[i % len(base_markers)])

    return markers


def read_lnp_ground_truth(lnp_file: Path) -> np.ndarray:
    """
    Read ground truth ln(P) values from a .pfact file.

    Format: index ln(P) (can be single-line or multi-line)
    Special values:
        -1: Treated as valid ln(P) value (protection factor < 1)
        nan: Treated as NaN (missing data)

    Parameters:
        lnp_file: Path to the ground truth ln(P) file

    Returns:
        Array of ln(P) values (with NaN for missing data)
    """
    values = []
    with open(lnp_file, 'r') as f:
        content = f.read().strip()

        # Check if it's single-line format (all values on one line)
        lines = content.split('\n')
        if len(lines) == 1:
            # Single-line format: "1 -1 9.82 11.70 ..."
            parts = content.split()
            if len(parts) >= 2:
                # Skip the first value (index), read all remaining as ln(P) values
                for val in parts[1:]:
                    try:
                        num_val = float(val)
                        if np.isnan(num_val):
                            values.append(np.nan)
                        else:
                            values.append(num_val)  # -1 is valid ln(P)
                    except ValueError:
                        # Handle 'nan' strings
                        values.append(np.nan)
        else:
            # Multi-line format: one residue per line
            for line in lines:
                parts = line.strip().split()
                if len(parts) >= 2:
                    try:
                        num_val = float(parts[1])
                        if np.isnan(num_val):
                            values.append(np.nan)
                        else:
                            values.append(num_val)  # -1 is valid ln(P)
                    except ValueError:
                        # Handle 'nan' strings
                        values.append(np.nan)

    result = np.array(values, dtype=float)
    n_nan = np.isnan(result).sum()
    n_total = len(result)
    if n_nan > 0:
        logger.info(f"  Ground truth contains {n_nan}/{n_total} NaN values (will be excluded from analysis)")
    return result



def read_all_sp(sp_file: Path) -> Tuple[np.ndarray, np.ndarray]:
    """
    Read all.sp file containing all replicate solutions.

    Format: space-separated ln(P) values, one row per replicate
    First row is the best solution.

    Parameters:
        sp_file: Path to the all.sp file

    Returns:
        Tuple of (best_solution, all_solutions)
    """
    solutions = []
    with open(sp_file, 'r') as f:
        for line in f:
            parts = line.strip().split()
            if parts:
                solutions.append([float(val) for val in parts])

    all_solutions = np.array(solutions, dtype=float)
    best_solution = all_solutions[0] if len(all_solutions) > 0 else np.array([])
    return best_solution, all_solutions


def read_average_pfact(pfact_file: Path) -> Tuple[np.ndarray, np.ndarray]:
    """
    Read average.pfact file containing average ln(P) and standard deviation.

    Format: index ln(P) std_dev

    Parameters:
        pfact_file: Path to the average.pfact file

    Returns:
        Tuple of (average_lnp, std_lnp)
    """
    averages = []
    stds = []
    with open(pfact_file, 'r') as f:
        for line in f:
            parts = line.strip().split()
            if len(parts) >= 3:
                averages.append(float(parts[1]))
                stds.append(float(parts[2]))
    return np.array(averages, dtype=float), np.array(stds, dtype=float)


def read_diff_list(diff_list_file: Path) -> List[Tuple[str, float]]:
    """
    Read diff.list leaderboard file.

    Format: filename.diff diff_value
    Sorted by diff_value (best = lowest)

    Parameters:
        diff_list_file: Path to the diff.list file

    Returns:
        List of (filename, diff_value) tuples sorted by diff_value
    """
    entries = []
    with open(diff_list_file, 'r') as f:
        for line in f:
            parts = line.strip().split()
            if len(parts) >= 2:
                filename = parts[0]
                diff_value = float(parts[1])
                entries.append((filename, diff_value))
    return entries


def read_dexp_dpred(file_path: Path) -> Tuple[np.ndarray, np.ndarray]:
    """
    Read Dexp or Dpred file.

    Format: time uptake1 uptake2 ... uptakeN

    Parameters:
        file_path: Path to Dexp or Dpred file

    Returns:
        Tuple of (uptake_matrix [peptides x timepoints], time_points)
    """
    uptake_data = []
    time_data = []

    with open(file_path, 'r') as f:
        for line in f:
            tokens = line.strip().split()
            if len(tokens) >= 2:
                time_data.append(float(tokens[0]))
                uptake_values = [float(val) for val in tokens[1:]]
                uptake_data.append(uptake_values)

    return np.array(uptake_data).T, np.array(time_data, dtype=float)


def read_assignments(ass_file: Path) -> List[Tuple[int, int, int, str]]:
    """
    Read peptide assignment file.

    Format: peptide_id start_residue end_residue sequence

    Parameters:
        ass_file: Path to the assignment file

    Returns:
        List of tuples (peptide_id, start, end, sequence)
    """
    assignments = []
    with open(ass_file, 'r') as f:
        for line in f:
            tokens = line.strip().split()
            if len(tokens) >= 4:
                # Convert to float first, then int to handle both '1' and '1.0' formats
                pep_id = int(float(tokens[0]))
                start = int(float(tokens[1]))
                end = int(float(tokens[2]))
                sequence = tokens[3]
                assignments.append((pep_id, start, end, sequence))
    return assignments


def get_best_dpred_file(folder: Path, diff_list_file: Path) -> Optional[Path]:
    """
    Get the best Dpred file based on diff.list leaderboard.

    Parameters:
        folder: Folder containing result files
        diff_list_file: Path to diff.list file

    Returns:
        Path to best Dpred file, or None if not found
    """
    diff_entries = read_diff_list(diff_list_file)
    if not diff_entries:
        logger.warning(f"No entries found in {diff_list_file}")
        return None

    # Best entry is the first one (lowest diff)
    best_diff_file, best_diff_value = diff_entries[0]

    # Convert .diff filename to .Dpred filename
    best_dpred_file = best_diff_file.replace('.diff', '.Dpred')
    best_dpred_path = folder / best_dpred_file

    if not best_dpred_path.exists():
        logger.warning(f"Best Dpred file not found: {best_dpred_path}")
        return None

    logger.info(f"Best run: {best_dpred_file} (diff = {best_diff_value:.6e})")
    return best_dpred_path


def calculate_metrics(true_values: np.ndarray, pred_values: np.ndarray, exclude_threshold: float = None) -> Dict[str, float]:
    """
    Calculate comparison metrics between true and predicted values.

    Parameters:
        true_values: Ground truth values
        pred_values: Predicted values
        exclude_threshold: If provided, exclude residues where true_values <= threshold (e.g., 5 for too-fast exchange)

    Returns:
        Dictionary of metrics including MAE, RMSE, R², Pearson Correlation, Spearman Correlation, p-value, bias, residuals, and counts
        (NaN values and optionally ln(P) <= threshold are filtered out before calculation)
    """
    if len(true_values) != len(pred_values):
        logger.error(f"Length mismatch: true={len(true_values)}, pred={len(pred_values)}")
        return {}

    # Filter out NaN values and optionally ln(P) <= threshold (too fast to measure)
    # Create a mask for valid values in both arrays
    if exclude_threshold is not None:
        valid_mask = ~(np.isnan(true_values) | np.isnan(pred_values) | (true_values <= exclude_threshold))
        # Track excluded residues
        excluded_fast_mask = (true_values <= exclude_threshold) & ~np.isnan(true_values)
    else:
        valid_mask = ~(np.isnan(true_values) | np.isnan(pred_values))
        excluded_fast_mask = np.zeros(len(true_values), dtype=bool)

    excluded_positions = np.where(excluded_fast_mask)[0] + 1  # +1 for 1-based indexing
    n_excluded_fast = int(np.sum(excluded_fast_mask))

    true_valid = true_values[valid_mask]
    pred_valid = pred_values[valid_mask]

    if len(true_valid) == 0:
        logger.warning("No valid (non-NaN) data points for metric calculation")
        return {
            'MAE': np.nan,
            'RMSE': np.nan,
            'Correlation': np.nan,
            'Spearman': np.nan,
            'Spearman_p': np.nan,
            'R²': np.nan,
            'p_value': np.nan,
            'bias': np.nan,
            'valid_count': 0,
            'total_count': len(true_values),
            'excluded_fast_count': n_excluded_fast,
            'excluded_fast_positions': excluded_positions,
            'residuals': np.array([])
        }

    # Calculate residuals (predicted - true)
    residuals = pred_valid - true_valid

    # Mean Absolute Error
    mae = np.mean(np.abs(residuals))

    # Root Mean Square Error
    rmse = np.sqrt(np.mean(residuals ** 2))

    # Pearson correlation
    if len(true_valid) >= 2:
        correlation = np.corrcoef(true_valid, pred_valid)[0, 1]
    else:
        correlation = np.nan

    # Spearman correlation
    if len(true_valid) >= 2:
        spearman_corr, spearman_p = stats.spearmanr(true_valid, pred_valid)
    else:
        spearman_corr = np.nan
        spearman_p = np.nan

    # R-squared
    ss_res = np.sum(residuals ** 2)
    ss_tot = np.sum((true_valid - np.mean(true_valid)) ** 2)
    r_squared = 1 - (ss_res / ss_tot) if ss_tot != 0 else np.nan

    # Paired t-test (tests if residuals are significantly different from zero)
    if len(residuals) > 1:
        t_stat, p_value = stats.ttest_1samp(residuals, 0)
    else:
        p_value = np.nan

    # Mean bias
    bias = np.mean(residuals)

    return {
        'MAE': mae,
        'RMSE': rmse,
        'Correlation': correlation,
        'Spearman': spearman_corr,
        'Spearman_p': spearman_p,
        'R²': r_squared,
        'p_value': p_value,
        'bias': bias,
        'valid_count': int(np.sum(valid_mask)),
        'total_count': len(true_values),
        'excluded_fast_count': n_excluded_fast,
        'excluded_fast_positions': excluded_positions,
        'residuals': residuals
    }


def plot_series_with_nan_connected(
    ax: Axes,
    x_values: np.ndarray,
    y_values: np.ndarray,
    *plot_args: object,
    **plot_kwargs: object
) -> None:
    """
    Plot a 1D series while skipping NaN points and keeping valid points connected.

    Parameters
    ----------
    ax : Axes
        Matplotlib axes where the series will be drawn.
    x_values : np.ndarray
        X-axis values.
    y_values : np.ndarray
        Y-axis values. NaN entries are removed before plotting.
    *plot_args : object
        Positional arguments forwarded to ``Axes.plot``.
    **plot_kwargs : object
        Keyword arguments forwarded to ``Axes.plot``.
    """
    valid_mask = ~(np.isnan(x_values) | np.isnan(y_values))
    if not np.any(valid_mask):
        return

    ax.plot(x_values[valid_mask], y_values[valid_mask], *plot_args, **plot_kwargs)


def perform_anova_analysis(true_values: np.ndarray, predictions: Dict[str, np.ndarray], exclude_threshold: float = None) -> Dict:
    """
    Perform one-way ANOVA and post-hoc Mann-Whitney U tests.

    Tests if there are significant differences in absolute errors between methods.

    Parameters:
        true_values: Ground truth ln(P) values
        predictions: Dictionary mapping method names to predicted values

    Returns:
        Dictionary containing F-statistic, p-value, and post-hoc comparisons
    """
    # Calculate absolute errors for each method
    abs_errors_by_method = []
    method_names = []

    for method_name, pred_values in predictions.items():
        if exclude_threshold is not None:
            valid_mask = ~(np.isnan(true_values) | np.isnan(pred_values) | (true_values <= exclude_threshold))
        else:
            valid_mask = ~(np.isnan(true_values) | np.isnan(pred_values))
        if np.sum(valid_mask) > 0:
            abs_errors = np.abs(pred_values[valid_mask] - true_values[valid_mask])
            abs_errors_by_method.append(abs_errors)
            method_names.append(method_name)

    # Need at least 2 methods for ANOVA
    if len(abs_errors_by_method) < 2:
        return {
            'f_statistic': np.nan,
            'p_value': np.nan,
            'significant': False,
            'post_hoc': {}
        }

    # Perform one-way ANOVA
    f_stat, p_value = stats.f_oneway(*abs_errors_by_method)

    # Post-hoc pairwise comparisons (Mann-Whitney U test)
    post_hoc = {}
    if len(method_names) >= 2:
        # Perform pairwise tests with Bonferroni correction
        n_comparisons = len(method_names) * (len(method_names) - 1) // 2
        alpha_corrected = 0.05 / n_comparisons if n_comparisons > 0 else 0.05

        for i in range(len(method_names)):
            for j in range(i + 1, len(method_names)):
                name1, name2 = method_names[i], method_names[j]
                errors1, errors2 = abs_errors_by_method[i], abs_errors_by_method[j]

                # Use Mann-Whitney U test (non-parametric alternative)
                try:
                    _, p_val = stats.mannwhitneyu(errors1, errors2, alternative='two-sided')
                    post_hoc[f"{name1} vs {name2}"] = {
                        'p_value': p_val,
                        'significant': p_val < alpha_corrected
                    }
                except:
                    post_hoc[f"{name1} vs {name2}"] = {
                        'p_value': np.nan,
                        'significant': False
                    }

    return {
        'f_statistic': f_stat,
        'p_value': p_value,
        'significant': p_value < 0.05,
        'post_hoc': post_hoc
    }


def write_lnp_statistics_table(
    true_lnp: np.ndarray,
    lnp_results: Dict,
    output_prefix: str,
    folder_labels: Dict[str, str],
    folder_paths: List[str],
    exclude_threshold: float = None
):
    """
    Write formatted statistics table for ln(P) comparison to text file.

    Parameters:
        true_lnp: Ground truth ln(P) values
        lnp_results: Dictionary of {folder_name: {'best': array, 'average': array, 'std': array}}
        output_prefix: Prefix for output files
        folder_labels: Dictionary mapping folder names to custom labels
        folder_paths: List of folder paths in order
    """
    stats_file = Path(f"{output_prefix}_lnp_statistics.txt")

    with open(stats_file, 'w') as f:
        # Header
        f.write("=" * 100 + "\n")
        f.write(" " * 30 + "LN(P) COMPARISON STATISTICS\n")
        f.write("=" * 100 + "\n")

        n_residues = len(true_lnp)
        n_valid = np.sum(~np.isnan(true_lnp))

        # Get exclusion info from first folder's metrics
        first_folder_key = folder_paths[0]
        first_data = lnp_results[first_folder_key]
        if first_data['best'] is not None:
            first_metrics = calculate_metrics(true_lnp, first_data['best'], exclude_threshold)
        elif first_data['average'] is not None:
            first_metrics = calculate_metrics(true_lnp, first_data['average'], exclude_threshold)
        else:
            first_metrics = {'excluded_fast_count': 0, 'excluded_fast_positions': np.array([])}

        excluded_fast_count = first_metrics.get('excluded_fast_count', 0)
        excluded_fast_positions = first_metrics.get('excluded_fast_positions', np.array([]))

        f.write(f"Ground Truth:       {n_residues} residues ({n_valid} valid)\n")
        f.write(f"Comparison Folders: {len(folder_paths)}\n")
        f.write(f"Generated:          {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")

        # Report excluded residues
        if exclude_threshold is not None and excluded_fast_count > 0:
            f.write(f"\nEXCLUDED RESIDUES (ln(P) <= {exclude_threshold}, too fast to measure):\n")
            f.write(f"  Count:     {excluded_fast_count}/{n_residues} residues\n")
            f.write(f"  Positions: {', '.join(map(str, excluded_fast_positions))}\n")

        f.write("=" * 100 + "\n\n")

        # Folder paths section
        f.write("─" * 100 + "\n")
        f.write(" " * 40 + "FOLDER PATHS\n")
        f.write("─" * 100 + "\n")
        for folder_key in folder_paths:
            label = folder_labels.get(folder_key, Path(folder_key).name)
            f.write(f"{label:<20} -> {folder_key}\n")
        f.write("─" * 100 + "\n\n")

        # Performance metrics table
        f.write("─" * 118 + "\n")
        f.write(" " * 45 + "PERFORMANCE METRICS\n")
        f.write("─" * 118 + "\n")
        f.write(f"{'Folder':<20} {'Type':<10} {'MAE':>10} {'RMSE':>10} {'R²':>8} {'Pearson':>8} {'Spear':>8} {'Valid':>10} {'t-test p':>10} {'Bias':>8}\n")
        f.write("─" * 118 + "\n")

        for folder_key in folder_paths:
            data = lnp_results[folder_key]
            label = folder_labels.get(folder_key, Path(folder_key).name)

            if data['best'] is not None:
                metrics = calculate_metrics(true_lnp, data['best'], exclude_threshold)

                # Format p-value with significance stars
                p_val = metrics['p_value']
                if np.isnan(p_val):
                    p_str = "N/A"
                elif p_val < 0.001:
                    p_str = "<0.001***"
                elif p_val < 0.01:
                    p_str = f"{p_val:.3f}** "
                elif p_val < 0.05:
                    p_str = f"{p_val:.3f}*  "
                else:
                    p_str = f"{p_val:.3f}   "

                f.write(f"{label:<20} {'Best':<10} "
                       f"{metrics['MAE']:>10.4f} "
                       f"{metrics['RMSE']:>10.4f} "
                       f"{metrics['R²']:>8.4f} "
                       f"{metrics['Correlation']:>8.4f} "
                       f"{metrics['Spearman']:>8.4f} "
                       f"{metrics['valid_count']:>3}/{metrics['total_count']:<3} "
                       f"{p_str:>10} "
                       f"{metrics['bias']:>+8.4f}\n")

            if data['average'] is not None:
                metrics = calculate_metrics(true_lnp, data['average'], exclude_threshold)

                # Format p-value with significance stars
                p_val = metrics['p_value']
                if np.isnan(p_val):
                    p_str = "N/A"
                elif p_val < 0.001:
                    p_str = "<0.001***"
                elif p_val < 0.01:
                    p_str = f"{p_val:.3f}** "
                elif p_val < 0.05:
                    p_str = f"{p_val:.3f}*  "
                else:
                    p_str = f"{p_val:.3f}   "

                f.write(f"{label:<20} {'Average':<10} "
                       f"{metrics['MAE']:>10.4f} "
                       f"{metrics['RMSE']:>10.4f} "
                       f"{metrics['R²']:>8.4f} "
                       f"{metrics['Correlation']:>8.4f} "
                       f"{metrics['Spearman']:>8.4f} "
                       f"{metrics['valid_count']:>3}/{metrics['total_count']:<3} "
                       f"{p_str:>10} "
                       f"{metrics['bias']:>+8.4f}\n")

        f.write("─" * 118 + "\n")
        f.write(" " * 20 + "(* p<0.05, ** p<0.01, *** p<0.001)\n\n")

        # Best performing method (if multiple folders)
        if len(folder_paths) > 1:
            f.write("\n")
            f.write("─" * 95 + "\n")
            f.write(" " * 35 + "BEST PERFORMING METHOD\n")
            f.write("─" * 95 + "\n")

            # Find best for each metric (considering both best and average)
            best_mae = {'folder': None, 'type': None, 'value': float('inf')}
            best_rmse = {'folder': None, 'type': None, 'value': float('inf')}
            best_r2 = {'folder': None, 'type': None, 'value': -float('inf')}
            best_corr = {'folder': None, 'type': None, 'value': -float('inf')}
            best_spearman = {'folder': None, 'type': None, 'value': -float('inf')}

            for folder_key in folder_paths:
                data = lnp_results[folder_key]
                label = folder_labels.get(folder_key, Path(folder_key).name)

                if data['best'] is not None:
                    metrics = calculate_metrics(true_lnp, data['best'], exclude_threshold)
                    if not np.isnan(metrics['MAE']) and metrics['MAE'] < best_mae['value']:
                        best_mae = {'folder': label, 'type': 'Best', 'value': metrics['MAE']}
                    if not np.isnan(metrics['RMSE']) and metrics['RMSE'] < best_rmse['value']:
                        best_rmse = {'folder': label, 'type': 'Best', 'value': metrics['RMSE']}
                    if not np.isnan(metrics['R²']) and metrics['R²'] > best_r2['value']:
                        best_r2 = {'folder': label, 'type': 'Best', 'value': metrics['R²']}
                    if not np.isnan(metrics['Correlation']) and metrics['Correlation'] > best_corr['value']:
                        best_corr = {'folder': label, 'type': 'Best', 'value': metrics['Correlation']}
                    if not np.isnan(metrics['Spearman']) and metrics['Spearman'] > best_spearman['value']:
                        best_spearman = {'folder': label, 'type': 'Best', 'value': metrics['Spearman']}

                if data['average'] is not None:
                    metrics = calculate_metrics(true_lnp, data['average'], exclude_threshold)
                    if not np.isnan(metrics['MAE']) and metrics['MAE'] < best_mae['value']:
                        best_mae = {'folder': label, 'type': 'Average', 'value': metrics['MAE']}
                    if not np.isnan(metrics['RMSE']) and metrics['RMSE'] < best_rmse['value']:
                        best_rmse = {'folder': label, 'type': 'Average', 'value': metrics['RMSE']}
                    if not np.isnan(metrics['R²']) and metrics['R²'] > best_r2['value']:
                        best_r2 = {'folder': label, 'type': 'Average', 'value': metrics['R²']}
                    if not np.isnan(metrics['Correlation']) and metrics['Correlation'] > best_corr['value']:
                        best_corr = {'folder': label, 'type': 'Average', 'value': metrics['Correlation']}
                    if not np.isnan(metrics['Spearman']) and metrics['Spearman'] > best_spearman['value']:
                        best_spearman = {'folder': label, 'type': 'Average', 'value': metrics['Spearman']}

            # Print best results only if a valid method was found
            if best_mae['folder']:
                f.write(f"Lowest MAE:         {best_mae['folder']} ({best_mae['type']}) = {best_mae['value']:.4f}\n")
            else:
                f.write("Lowest MAE:         Cannot determine (all MAE values are NaN)\n")

            if best_rmse['folder']:
                f.write(f"Lowest RMSE:        {best_rmse['folder']} ({best_rmse['type']}) = {best_rmse['value']:.4f}\n")
            else:
                f.write("Lowest RMSE:        Cannot determine (all RMSE values are NaN)\n")

            if best_r2['folder']:
                f.write(f"Highest R²:         {best_r2['folder']} ({best_r2['type']}) = {best_r2['value']:.4f}\n")
            else:
                f.write("Highest R²:         Cannot determine (all R² values are NaN)\n")

            if best_corr['folder']:
                f.write(f"Highest Pearson:    {best_corr['folder']} ({best_corr['type']}) = {best_corr['value']:.4f}\n")
            else:
                f.write("Highest Pearson:    Cannot determine (all Correlation values are NaN)\n")

            if best_spearman['folder']:
                f.write(f"Highest Spearman:   {best_spearman['folder']} ({best_spearman['type']}) = {best_spearman['value']:.4f}\n")
            else:
                f.write("Highest Spearman:   Cannot determine (all Spearman values are NaN)\n")
            f.write("─" * 105 + "\n")

        # ANOVA and statistical significance tests (if multiple folders)
        if len(folder_paths) >= 2:
            # Perform ANOVA for "Best" runs
            best_predictions = {}
            for folder_key in folder_paths:
                data = lnp_results[folder_key]
                label = folder_labels.get(folder_key, Path(folder_key).name)
                if data['best'] is not None:
                    best_predictions[f"{label} (Best)"] = data['best']

            # Perform ANOVA for "Average" runs
            avg_predictions = {}
            for folder_key in folder_paths:
                data = lnp_results[folder_key]
                label = folder_labels.get(folder_key, Path(folder_key).name)
                if data['average'] is not None:
                    avg_predictions[f"{label} (Average)"] = data['average']

            # Run ANOVA for Best runs if we have at least 2
            if len(best_predictions) >= 2:
                f.write("\n")
                f.write("─" * 105 + "\n")
                f.write(" " * 30 + "STATISTICAL SIGNIFICANCE TESTS (BEST RUNS)\n")
                f.write("─" * 105 + "\n")

                anova_best = perform_anova_analysis(true_lnp, best_predictions, exclude_threshold)

                f.write("One-way ANOVA (comparing absolute errors between best runs):\n")
                f.write(f"  F-statistic: {anova_best['f_statistic']:.3f}\n")

                p_val = anova_best['p_value']
                if p_val < 0.001:
                    sig_str = "***"
                elif p_val < 0.01:
                    sig_str = "** "
                elif p_val < 0.05:
                    sig_str = "*  "
                else:
                    sig_str = "   "

                f.write(f"  p-value:     {p_val:.3f} {sig_str}\n")

                if anova_best['significant']:
                    f.write(f"  Conclusion:  Significant differences exist between methods (p < 0.05)\n\n")
                else:
                    f.write(f"  Conclusion:  No significant differences between methods (p >= 0.05)\n\n")

                # Post-hoc comparisons
                if anova_best['post_hoc']:
                    f.write("Post-hoc Pairwise Comparisons (Mann-Whitney U with Bonferroni correction):\n")
                    for comparison, result in anova_best['post_hoc'].items():
                        p_val = result['p_value']
                        if np.isnan(p_val):
                            p_str = "N/A"
                        else:
                            sig_mark = "*" if result['significant'] else " "
                            p_str = f"p = {p_val:.3f} {sig_mark}"
                            if result['significant']:
                                p_str += " (Significant)"
                            else:
                                p_str += " (Not significant)"
                        f.write(f"  {comparison:<40} {p_str}\n")
                    f.write("─" * 105 + "\n\n")

            # Run ANOVA for Average runs if we have at least 2
            if len(avg_predictions) >= 2:
                f.write("\n")
                f.write("─" * 105 + "\n")
                f.write(" " * 28 + "STATISTICAL SIGNIFICANCE TESTS (AVERAGE RUNS)\n")
                f.write("─" * 105 + "\n")

                anova_avg = perform_anova_analysis(true_lnp, avg_predictions, exclude_threshold)

                f.write("One-way ANOVA (comparing absolute errors between average runs):\n")
                f.write(f"  F-statistic: {anova_avg['f_statistic']:.3f}\n")

                p_val = anova_avg['p_value']
                if p_val < 0.001:
                    sig_str = "***"
                elif p_val < 0.01:
                    sig_str = "** "
                elif p_val < 0.05:
                    sig_str = "*  "
                else:
                    sig_str = "   "

                f.write(f"  p-value:     {p_val:.3f} {sig_str}\n")

                if anova_avg['significant']:
                    f.write(f"  Conclusion:  Significant differences exist between methods (p < 0.05)\n\n")
                else:
                    f.write(f"  Conclusion:  No significant differences between methods (p >= 0.05)\n\n")

                # Post-hoc comparisons
                if anova_avg['post_hoc']:
                    f.write("Post-hoc Pairwise Comparisons (Mann-Whitney U with Bonferroni correction):\n")
                    for comparison, result in anova_avg['post_hoc'].items():
                        p_val = result['p_value']
                        if np.isnan(p_val):
                            p_str = "N/A"
                        else:
                            sig_mark = "*" if result['significant'] else " "
                            p_str = f"p = {p_val:.3f} {sig_mark}"
                            if result['significant']:
                                p_str += " (Significant)"
                            else:
                                p_str += " (Not significant)"
                        f.write(f"  {comparison:<40} {p_str}\n")
                    f.write("─" * 105 + "\n\n")

        f.write("=" * 105 + "\n")

    logger.info(f"Generated ln(P) statistics table: {stats_file}")


def create_safe_labels(folder_names: List[str], folder_labels: Dict[str, str]) -> Dict[str, str]:
    """
    Create safe filename labels from folder labels, handling duplicates.

    Parameters:
        folder_names: List of folder paths (keys)
        folder_labels: Dictionary mapping folder paths to display labels

    Returns:
        Dictionary mapping folder paths to safe filename labels
    """
    safe_labels = {}
    label_counts = {}

    for folder_name in folder_names:
        # Get the display label
        label = folder_labels.get(folder_name, Path(folder_name).name)

        # Create a safe version (remove/replace invalid filename characters)
        safe = label.replace('/', '_').replace('\\', '_').replace(' ', '_')
        safe = safe.replace(':', '_').replace('*', '_').replace('?', '_')
        safe = safe.replace('"', '_').replace('<', '_').replace('>', '_').replace('|', '_')

        # Handle duplicates by adding numeric suffix
        if safe in label_counts:
            label_counts[safe] += 1
            safe_labels[folder_name] = f"{safe}_{label_counts[safe]}"
        else:
            label_counts[safe] = 0
            safe_labels[folder_name] = safe

    return safe_labels


def generate_distinct_colors(n: int) -> List:
    """Generate n distinct colors for plotting."""
    import colorsys
    colors = []
    if n <= 10:
        base_colors = [
            '#1f77b4', '#ff7f0e', '#2ca02c', '#d62728', '#9467bd',
            '#8c564b', '#e377c2', '#7f7f7f', '#bcbd22', '#17becf',
        ]
        for i in range(n):
            hex_color = base_colors[i % len(base_colors)]
            rgb = tuple(int(hex_color[j:j+2], 16) / 255.0 for j in (1, 3, 5))
            colors.append((*rgb, 1.0))
    else:
        for i in range(n):
            hue = i / n
            saturation = 0.65 + (i % 3) * 0.125
            lightness = 0.45 + (i % 2) * 0.10
            rgb = colorsys.hls_to_rgb(hue, lightness, saturation)
            colors.append((*rgb, 1.0))
    return colors


def plot_lnp_boxplot(
    true_lnp: np.ndarray,
    lnp_results: Dict[str, Dict],
    output_prefix: str,
    folder_labels: Dict[str, str],
    folder_paths: List[str],
    exclude_threshold: float = None
):
    """
    Generate box plots showing distribution of absolute errors for each folder.

    Parameters:
        true_lnp: Ground truth ln(P) values
        lnp_results: Dictionary of {folder_name: {'best': array, 'average': array, 'std': array}}
        output_prefix: Prefix for output files
        folder_labels: Dictionary mapping folder names to custom labels
        folder_paths: List of folder paths in order
    """
    # Collect metrics for all folders
    # Exclude first amino acid (start from index 1)
    true_lnp_filtered = true_lnp[1:]
    all_metrics_best = {}
    all_metrics_avg = {}

    for folder_key in folder_paths:
        data = lnp_results[folder_key]
        label = folder_labels.get(folder_key, Path(folder_key).name)

        if data['best'] is not None:
            metrics = calculate_metrics(true_lnp_filtered, data['best'][1:], exclude_threshold)
            if len(metrics.get('residuals', [])) > 0:
                all_metrics_best[label] = metrics

        if data['average'] is not None:
            metrics = calculate_metrics(true_lnp_filtered, data['average'][1:], exclude_threshold)
            if len(metrics.get('residuals', [])) > 0:
                all_metrics_avg[label] = metrics

    # Generate box plot for Best runs (if multiple folders)
    if len(all_metrics_best) > 1:
        fig, ax = plt.subplots(figsize=(10, 8))

        abs_errors_list = []
        positions = []
        method_names = list(all_metrics_best.keys())

        for idx, method in enumerate(method_names):
            metrics = all_metrics_best[method]
            abs_errors = np.abs(metrics['residuals'])
            abs_errors_list.append(abs_errors)
            positions.append(idx + 1)

        # Generate colors
        colors = generate_distinct_colors(len(method_names))

        if abs_errors_list:
            bp = ax.boxplot(
                abs_errors_list,
                positions=positions,
                widths=0.6,
                patch_artist=True,
                showmeans=True,
                meanprops=dict(marker='D', markerfacecolor='red', markersize=8)
            )

            # Color boxes
            for idx, patch in enumerate(bp['boxes']):
                patch.set_facecolor(colors[idx])
                patch.set_alpha(0.6)

        ax.set_xticks(positions)
        ax.set_xticklabels(method_names, rotation=45, ha='right', fontsize=12)
        ax.set_ylabel('Absolute Error', fontsize=14, fontweight='bold')
        ax.set_title('Distribution of Absolute Errors (Best Runs)', fontsize=16, fontweight='bold')
        ax.grid(True, alpha=0.3, axis='y', linewidth=1)
        ax.tick_params(labelsize=12)

        plt.tight_layout()
        boxplot_file = f"{output_prefix}_lnp_boxplot_best.png"
        plt.savefig(boxplot_file, dpi=600, bbox_inches='tight')
        logger.info(f"Generated box plot (best runs): {boxplot_file}")
        plt.close()

    # Generate box plot for Average runs (if multiple folders)
    if len(all_metrics_avg) > 1:
        fig, ax = plt.subplots(figsize=(10, 8))

        abs_errors_list = []
        positions = []
        method_names = list(all_metrics_avg.keys())

        for idx, method in enumerate(method_names):
            metrics = all_metrics_avg[method]
            abs_errors = np.abs(metrics['residuals'])
            abs_errors_list.append(abs_errors)
            positions.append(idx + 1)

        # Generate colors
        colors = generate_distinct_colors(len(method_names))

        if abs_errors_list:
            bp = ax.boxplot(
                abs_errors_list,
                positions=positions,
                widths=0.6,
                patch_artist=True,
                showmeans=True,
                meanprops=dict(marker='D', markerfacecolor='red', markersize=8)
            )

            # Color boxes
            for idx, patch in enumerate(bp['boxes']):
                patch.set_facecolor(colors[idx])
                patch.set_alpha(0.6)

        ax.set_xticks(positions)
        ax.set_xticklabels(method_names, rotation=45, ha='right', fontsize=12)
        ax.set_ylabel('Absolute Error', fontsize=14, fontweight='bold')
        ax.set_title('Distribution of Absolute Errors (Average Runs)', fontsize=16, fontweight='bold')
        ax.grid(True, alpha=0.3, axis='y', linewidth=1)
        ax.tick_params(labelsize=12)

        plt.tight_layout()
        boxplot_file = f"{output_prefix}_lnp_boxplot_average.png"
        plt.savefig(boxplot_file, dpi=600, bbox_inches='tight')
        logger.info(f"Generated box plot (average runs): {boxplot_file}")
        plt.close()


def preprocess_for_clustering(data: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """
    Preprocesses the ln(P) data for clustering by:
    1. Converting -1 values to NaN (non-exchangeable residues)
    2. Removing constant columns (e.g., prolines)
    3. Imputing remaining NaN values with column median for clustering

    Parameters:
        data: A numpy array of shape (n_runs, n_residues)

    Returns:
        A tuple containing:
        - The processed data with constant columns removed and NaN imputed.
        - A boolean mask of the original columns that were kept.
    """
    if data.ndim != 2 or data.shape[0] < 2:
        logger.warning("  [Clustering Preprocessing] Not enough data to preprocess for clustering (requires at least 2 runs).")
        return data, np.ones(data.shape[1], dtype=bool)

    # Convert -1 values to NaN (these represent non-exchangeable residues)
    data_clean = data.astype(float).copy()
    data_clean[data_clean == -1] = np.nan

    # Use nanvar to properly compute variance ignoring NaN values
    with np.errstate(all='ignore'):  # Suppress warnings for all-NaN columns
        variances = np.nanvar(data_clean, axis=0)

    # Keep columns with variance > 0 and valid variance (not all NaN)
    keep_mask = (variances > 1e-9) & np.isfinite(variances)

    processed_data = data_clean[:, keep_mask]

    n_original = data.shape[1]
    n_processed = processed_data.shape[1]
    n_removed = n_original - n_processed

    if n_removed > 0:
        logger.info(f"  [Clustering Preprocessing] Removed {n_removed} constant/invalid columns from {n_original} total residues.")
    else:
        logger.info("  [Clustering Preprocessing] No constant columns found to remove.")

    if n_processed == 0:
        logger.warning("  [Clustering Preprocessing] All columns were constant. Clustering cannot be performed.")
        return processed_data, keep_mask

    # Impute remaining NaN values with column median (sklearn can't handle NaN)
    nan_count = np.sum(np.isnan(processed_data))
    if nan_count > 0:
        logger.info(f"  [Clustering Preprocessing] Imputing {nan_count} NaN values with column medians.")
        col_medians = np.nanmedian(processed_data, axis=0)
        for col_idx in range(processed_data.shape[1]):
            nan_mask = np.isnan(processed_data[:, col_idx])
            processed_data[nan_mask, col_idx] = col_medians[col_idx]

    return processed_data, keep_mask


def get_cluster_labels(data: np.ndarray, algorithm: str, k: int, eps_str: str, min_samples: int) -> np.ndarray:
    """
    Performs clustering on the provided data and returns cluster labels.

    Parameters:
        data: Preprocessed data of shape (n_runs, n_features).
        algorithm: The clustering algorithm to use ('kmeans' or 'dbscan').
        k: The number of clusters for KMeans.
        eps_str: The eps parameter for DBSCAN, as a string (can be 'auto' or a float).
        min_samples: The min_samples parameter for DBSCAN.

    Returns:
        A numpy array of cluster labels for each run.
    """
    if data.shape[1] == 0:
        # No features to cluster on
        return np.zeros(data.shape[0], dtype=int)

    # Scale data for distance-based algorithms
    scaler = StandardScaler()
    data_scaled = scaler.fit_transform(data)

    logger.info(f"  [Clustering] Performing clustering with {algorithm}...")

    if algorithm == 'kmeans':
        kmeans = KMeans(n_clusters=k, random_state=42, n_init=10)
        labels = kmeans.fit_predict(data_scaled)
        logger.info(f"  [Clustering] KMeans found {len(np.unique(labels))} clusters.")
    elif algorithm == 'dbscan':
        if eps_str == 'auto':
            eps = find_auto_eps(data_scaled, min_samples)
        else:
            try:
                eps = float(eps_str)
            except ValueError:
                logger.error(f"Invalid eps value for DBSCAN: {eps_str}. Must be a float or 'auto'.")
                return np.zeros(data.shape[0], dtype=int)

        dbscan = DBSCAN(eps=eps, min_samples=min_samples)
        labels = dbscan.fit_predict(data_scaled)
        n_clusters = len(np.unique(labels))
        n_outliers = np.sum(labels == -1)
        logger.info(f"  [Clustering] DBSCAN found {n_clusters - (1 if -1 in labels else 0)} clusters and {n_outliers} outliers.")
    else:
        logger.error(f"Unknown clustering algorithm: {algorithm}")
        labels = np.zeros(data.shape[0], dtype=int)

    return labels


def find_auto_eps(data_scaled: np.ndarray, min_samples: int) -> float:
    """
    Finds an optimal eps value for DBSCAN using the k-distance graph heuristic.
    """
    logger.info(f"  [Clustering] Finding optimal eps for DBSCAN with min_samples={min_samples}...")

    # Calculate the distance to the kth nearest neighbor (k=min_samples)
    nn = NearestNeighbors(n_neighbors=min_samples)
    nn.fit(data_scaled)
    distances, _ = nn.kneighbors(data_scaled)

    # Get the distances to the k-th neighbor (at index min_samples-1) and sort them
    k_distances = np.sort(distances[:, min_samples - 1], axis=0)

    # Find the "elbow" of the k-distance plot.
    # This is the point of maximum curvature, which we approximate by finding
    # the point with the maximum perpendicular distance to the line connecting
    # the first and last points of the sorted distances.
    n_points = len(k_distances)
    x_points = np.arange(n_points)
    
    p1 = np.array([x_points[0], k_distances[0]])
    p2 = np.array([x_points[-1], k_distances[-1]])
    
    line_vec = p2 - p1
    line_vec_norm = line_vec / np.linalg.norm(line_vec)
    
    vec_from_p1 = np.array([x_points - p1[0], k_distances - p1[1]]).T
    
    scalar_proj = np.dot(vec_from_p1, line_vec_norm)
    parallel_vec = np.outer(scalar_proj, line_vec_norm)
    
    perp_vec = vec_from_p1 - parallel_vec
    perp_dist = np.linalg.norm(perp_vec, axis=1)

    elbow_index = np.argmax(perp_dist)
    optimal_eps = k_distances[elbow_index]

    logger.info(f"  [Clustering] Optimal eps found: {optimal_eps:.4f}")
    return optimal_eps



def plot_lnp_comparison(true_lnp: np.ndarray, results: Dict[str, Dict], output_prefix: str,
                        folder_labels: Dict[str, str], plot_together: bool = False, exclude_threshold: float = None,
                        compare_mode: str = 'both', all_runs_alpha: float = 0.01, statistical_bands: bool = False,
                        overlay_runs: bool = False):
    """
    Plot ln(P) comparison between ground truth and predictions.

    Parameters:
        true_lnp: Ground truth ln(P) values
        results: Dictionary of {folder_name: {'best': array, 'average': array, 'std': array, 'all_solutions': array}}
        output_prefix: Prefix for output files
        folder_labels: Dictionary mapping folder names to custom labels
        plot_together: If True, plot all folders on same plot for direct comparison
        exclude_threshold: If provided, exclude points where true_lnp <= threshold from scatter plots
        compare_mode: Comparison mode ('best', 'average', 'both', 'all_runs')
        all_runs_alpha: Alpha value for plotting all runs (only used when all_solutions is available)
        statistical_bands: If True, generate statistical bands plot (10th/25th/50th/75th/90th percentiles)
        overlay_runs: If True, generate overlay plot showing all runs with low transparency
    """
    n_folders = len(results)
    n_residues = len(true_lnp)
    residues = np.arange(1, n_residues + 1)
    folder_names = list(results.keys())

    # Create safe labels for filenames (handles duplicates)
    safe_labels_map = create_safe_labels(folder_names, folder_labels)

    if plot_together and n_folders > 1:
        # Plot all folders together - create separate figures for scatter and residue-wise
        colors = generate_distinct_colors(n_folders)
        markers = get_marker_styles(n_folders)

        # Figure 1: Scatter plot (True vs Best) - all folders
        fig1, ax1 = plt.subplots(figsize=(12, 10))

        for idx, folder_name in enumerate(folder_names):
            folder_data = results[folder_name]
            label = folder_labels.get(folder_name, folder_name)

            if folder_data['best'] is not None:
                # Exclude first amino acid (start from index 1)
                true_lnp_filtered = true_lnp[1:]
                best_filtered = folder_data['best'][1:]

                # Filter out NaN values and optionally threshold values for scatter plot
                if exclude_threshold is not None:
                    valid_mask = ~(np.isnan(true_lnp_filtered) | np.isnan(best_filtered) | (true_lnp_filtered <= exclude_threshold))
                else:
                    valid_mask = ~(np.isnan(true_lnp_filtered) | np.isnan(best_filtered))
                true_valid = true_lnp_filtered[valid_mask]
                pred_valid = best_filtered[valid_mask]

                if len(true_valid) > 0:
                    # Get metrics for this folder (using filtered data starting from index 1)
                    metrics = calculate_metrics(true_lnp[1:], folder_data['best'][1:], exclude_threshold=exclude_threshold)
                    r2 = metrics['R²']
                    corr = metrics['Correlation']
                    ax1.scatter(true_valid, pred_valid, alpha=0.6, s=80,
                               color=colors[idx], edgecolors='k', linewidth=0.5,
                               label=f"{label} (R²={r2:.3f}, r={corr:.3f})",
                               marker=markers[idx])

        # Add diagonal line (using nanmin/nanmax to handle NaN values)
        # Use filtered data (exclude first amino acid)
        all_values = [true_lnp[1:]]
        for folder_data in results.values():
            if folder_data['best'] is not None:
                all_values.append(folder_data['best'][1:])
        min_val = np.nanmin(all_values)
        max_val = np.nanmax(all_values)
        ax1.plot([min_val, max_val], [min_val, max_val], 'r--', lw=3, label='Perfect fit')

        # Set explicit axis limits to ensure diagonal spans full plot
        ax1.set_xlim([min_val, max_val])
        ax1.set_ylim([min_val, max_val])
        ax1.set_aspect('equal', adjustable='box')

        # Calculate metrics for each folder for the title (using filtered data)
        stats_parts = []
        for idx, folder_name in enumerate(folder_names):
            folder_data = results[folder_name]
            label = folder_labels.get(folder_name, folder_name)

            if folder_data['best'] is not None:
                metrics = calculate_metrics(true_lnp[1:], folder_data['best'][1:], exclude_threshold=exclude_threshold)
                stats_parts.append(f'{label}: R²={metrics["R²"]:.3f}, Pearson={metrics["Correlation"]:.3f}, Spearman={metrics["Spearman"]:.3f}, RMSE={metrics["RMSE"]:.2f}')

        # Create title with stats (vertically stacked for better readability)
        title = 'ln(P) Scatter Comparison - All Folders'
        if stats_parts:
            title += '\n' + '\n'.join(stats_parts)

        ax1.set_xlabel('True ln(P)', fontsize=14, fontweight='bold')
        ax1.set_ylabel('Predicted ln(P) (Best Run)', fontsize=14, fontweight='bold')
        ax1.set_title(title, fontsize=14, fontweight='bold')
        ax1.legend(fontsize=11)
        ax1.grid(True, alpha=0.3, linewidth=1)
        ax1.tick_params(labelsize=12)

        plt.tight_layout()
        output_file_scatter = f"{output_prefix}_lnp_scatter_together.png"
        plt.savefig(output_file_scatter, dpi=600, bbox_inches='tight')
        logger.info(f"Saved ln(P) scatter plot: {output_file_scatter}")
        plt.close()

        # Residue-wise comparison - all folders
        # Exclude first residue, replace -1 with NaN to create gaps (each line independent)
        # Start from index 1 (second residue)
        residues_plot = residues[1:]  # Skip first residue
        true_lnp_plot = true_lnp[1:].copy()

        # Replace -1 with NaN in ground truth (NaN already handled by matplotlib)
        true_lnp_plot[true_lnp_plot == -1] = np.nan

        # Apply threshold filtering to ground truth if enabled (creates gaps in plot)
        if exclude_threshold is not None:
            true_lnp_plot[true_lnp_plot <= exclude_threshold] = np.nan
            # Create mask for threshold-excluded residues (used to mask predictions too)
            threshold_mask = true_lnp[1:] <= exclude_threshold
        else:
            threshold_mask = None

        # Generate overlay plot if requested (or if not in all_runs mode for backward compatibility)
        if overlay_runs or compare_mode != 'all_runs':
            fig_overlay, ax_overlay = plt.subplots(figsize=(16, 8))
            ax_overlay.plot(residues_plot, true_lnp_plot, 'k-', lw=3, label='Ground Truth', marker='o', markersize=6)

            for idx, folder_name in enumerate(folder_names):
                folder_data = results[folder_name]
                label = folder_labels.get(folder_name, folder_name)

                # Plot all runs with alpha overlay if in all_runs mode
                if compare_mode == 'all_runs' and folder_data.get('all_solutions') is not None:
                    all_solutions = folder_data['all_solutions']
                    n_runs = len(all_solutions)
                    for run_idx, solution in enumerate(all_solutions):
                        solution_plot = solution[1:].copy()
                        solution_plot[solution_plot == -1] = np.nan
                        # Apply threshold filtering to predictions (mask same residues as ground truth)
                        if threshold_mask is not None:
                            solution_plot[threshold_mask] = np.nan
                        run_label = f'{label} (All {n_runs} runs)' if run_idx == 0 else None
                        ax_overlay.plot(residues_plot, solution_plot, lw=1.5, alpha=all_runs_alpha,
                                       color=colors[idx], label=run_label)

                # Plot best and average if not in all_runs mode
                if compare_mode != 'all_runs' and folder_data['best'] is not None:
                    best_plot = folder_data['best'][1:].copy()
                    best_plot[best_plot == -1] = np.nan
                    # Apply threshold filtering to predictions
                    if threshold_mask is not None:
                        best_plot[threshold_mask] = np.nan
                    ax_overlay.plot(residues_plot, best_plot, lw=2.5, label=f'{label} (Best)',
                                   marker=markers[idx], markersize=5, alpha=0.7, color=colors[idx])

                if compare_mode != 'all_runs' and folder_data['average'] is not None:
                    avg_marker = 'x' if idx % 2 == 0 else '+'
                    average_plot = folder_data['average'][1:].copy()
                    average_plot[average_plot == -1] = np.nan
                    # Apply threshold filtering to predictions
                    if threshold_mask is not None:
                        average_plot[threshold_mask] = np.nan

                    if folder_data['std'] is not None:
                        std_plot = folder_data['std'][1:].copy()
                        std_plot[np.isnan(average_plot)] = np.nan
                        ax_overlay.errorbar(residues_plot, average_plot, yerr=std_plot,
                                           fmt='--', lw=2, label=f'{label} (Avg ± Std)', marker=avg_marker,
                                           markersize=6, alpha=0.7, color=colors[idx], capsize=5)
                    else:
                        ax_overlay.plot(residues_plot, average_plot, '--', lw=2, label=f'{label} (Avg)',
                                       marker=avg_marker, markersize=6, alpha=0.7, color=colors[idx])

            ax_overlay.set_xlabel('Residue Index', fontsize=14, fontweight='bold')
            ax_overlay.set_ylabel('ln(P)', fontsize=14, fontweight='bold')
            title_suffix = ' (All Runs Overlay)' if compare_mode == 'all_runs' else ''
            ax_overlay.set_title(f'Residue-wise Comparison - All Folders{title_suffix}', fontsize=16, fontweight='bold')
            ax_overlay.legend(fontsize=10, loc='best')
            ax_overlay.grid(True, alpha=0.3, linewidth=1)
            ax_overlay.tick_params(labelsize=12)
            ax_overlay.xaxis.set_major_locator(MaxNLocator(integer=True))

            plt.tight_layout()
            # Use distinct filename for overlay when in all_runs mode
            if compare_mode == 'all_runs':
                output_file_overlay = f"{output_prefix}_lnp_residuewise_overlay.png"
            else:
                output_file_overlay = f"{output_prefix}_lnp_residuewise_together.png"
            plt.savefig(output_file_overlay, dpi=600, bbox_inches='tight')
            logger.info(f"Saved ln(P) residue-wise plot: {output_file_overlay}")
            plt.close()

        # Generate statistical bands plot if requested (separate plot file)
        if statistical_bands:
            fig_bands, ax_bands = plt.subplots(figsize=(16, 8))
            ax_bands.plot(residues_plot, true_lnp_plot, 'k-', lw=3, label='Ground Truth', marker='o', markersize=6)

            for idx, folder_name in enumerate(folder_names):
                folder_data = results[folder_name]
                label = folder_labels.get(folder_name, folder_name)

                if folder_data.get('all_solutions') is not None:
                    all_solutions = folder_data['all_solutions']
                    n_runs = len(all_solutions)

                    # Stack all solutions and replace -1 with NaN
                    solutions_array = np.array([sol[1:].copy() for sol in all_solutions])
                    solutions_array[solutions_array == -1] = np.nan

                    # Apply threshold filtering to all solutions (mask same residues as ground truth)
                    if threshold_mask is not None:
                        solutions_array[:, threshold_mask] = np.nan

                    # Calculate percentiles at each residue position
                    with np.errstate(all='ignore'):  # Suppress warnings for all-NaN slices
                        p10 = np.nanpercentile(solutions_array, 10, axis=0)
                        p25 = np.nanpercentile(solutions_array, 25, axis=0)
                        p50 = np.nanpercentile(solutions_array, 50, axis=0)  # Median
                        p75 = np.nanpercentile(solutions_array, 75, axis=0)
                        p90 = np.nanpercentile(solutions_array, 90, axis=0)

                    # Plot outer band (10th-90th percentile) with lighter shade
                    ax_bands.fill_between(residues_plot, p10, p90, alpha=0.2, color=colors[idx],
                                         label=f'{label} (10th-90th %ile)')
                    # Plot inner band (25th-75th percentile / IQR) with darker shade
                    ax_bands.fill_between(residues_plot, p25, p75, alpha=0.4, color=colors[idx],
                                         label=f'{label} (25th-75th %ile)')
                    # Plot median line
                    ax_bands.plot(residues_plot, p50, lw=2.5, color=colors[idx],
                                 label=f'{label} (Median, n={n_runs})', marker=markers[idx], markersize=4)

            ax_bands.set_xlabel('Residue Index', fontsize=14, fontweight='bold')
            ax_bands.set_ylabel('ln(P)', fontsize=14, fontweight='bold')
            ax_bands.set_title('Residue-wise Comparison - Statistical Bands', fontsize=16, fontweight='bold')
            ax_bands.legend(fontsize=10, loc='best')
            ax_bands.grid(True, alpha=0.3, linewidth=1)
            ax_bands.tick_params(labelsize=12)
            ax_bands.xaxis.set_major_locator(MaxNLocator(integer=True))

            plt.tight_layout()
            output_file_bands = f"{output_prefix}_lnp_residuewise_statistical_bands.png"
            plt.savefig(output_file_bands, dpi=600, bbox_inches='tight')
            logger.info(f"Saved ln(P) statistical bands plot: {output_file_bands}")
            plt.close()
    else:
        # Plot each folder separately - create separate figures for scatter and residue-wise
        for folder_name in folder_names:
            folder_data = results[folder_name]
            label = folder_labels.get(folder_name, folder_name)
            safe_label = safe_labels_map[folder_name]

            # Figure 1: Scatter plot (True vs Best)
            if folder_data['best'] is not None:
                fig1, ax1 = plt.subplots(figsize=(10, 8))

                # Exclude first amino acid (start from index 1)
                true_lnp_filtered = true_lnp[1:]
                best_filtered = folder_data['best'][1:]

                metrics_best = calculate_metrics(true_lnp_filtered, best_filtered, exclude_threshold=exclude_threshold)

                # Filter out NaN values and optionally threshold values for scatter plot
                if exclude_threshold is not None:
                    valid_mask = ~(np.isnan(true_lnp_filtered) | np.isnan(best_filtered) | (true_lnp_filtered <= exclude_threshold))
                else:
                    valid_mask = ~(np.isnan(true_lnp_filtered) | np.isnan(best_filtered))
                true_valid = true_lnp_filtered[valid_mask]
                pred_valid = best_filtered[valid_mask]

                if len(true_valid) > 0:
                    ax1.scatter(true_valid, pred_valid, alpha=0.6, s=80, edgecolors='k', linewidth=0.5)

                    # Add diagonal line (using min/max of valid values)
                    min_val = min(true_valid.min(), pred_valid.min())
                    max_val = max(true_valid.max(), pred_valid.max())
                    ax1.plot([min_val, max_val], [min_val, max_val], 'r--', lw=3, label='Perfect fit')

                    # Set explicit axis limits to ensure diagonal spans full plot
                    ax1.set_xlim([min_val, max_val])
                    ax1.set_ylim([min_val, max_val])
                    ax1.set_aspect('equal', adjustable='box')

                ax1.set_xlabel('True ln(P)', fontsize=14, fontweight='bold')
                ax1.set_ylabel('Predicted ln(P) (Best Run)', fontsize=14, fontweight='bold')
                ax1.set_title(f'{label}\nBest Run: R² = {metrics_best["R²"]:.4f}, Pearson = {metrics_best["Correlation"]:.4f}, Spearman = {metrics_best["Spearman"]:.4f}, RMSE = {metrics_best["RMSE"]:.4f}',
                             fontsize=14, fontweight='bold')
                ax1.legend(fontsize=11)
                ax1.grid(True, alpha=0.3, linewidth=1)
                ax1.tick_params(labelsize=12)

                plt.tight_layout()
                output_file_scatter = f"{output_prefix}_lnp_scatter_{safe_label}.png"
                plt.savefig(output_file_scatter, dpi=600, bbox_inches='tight')
                logger.info(f"Saved ln(P) scatter plot: {output_file_scatter}")
                plt.close()

            # Figure 2: Residue-wise comparison
            # Exclude first residue, replace -1 with NaN to create gaps (each line independent)
            # Start from index 1 (second residue)
            residues_plot = residues[1:]  # Skip first residue
            true_lnp_plot = true_lnp[1:].copy()

            # Replace -1 with NaN in ground truth (NaN already handled by matplotlib)
            true_lnp_plot[true_lnp_plot == -1] = np.nan

            # Apply threshold filtering to ground truth if enabled (creates gaps in plot)
            if exclude_threshold is not None:
                true_lnp_plot[true_lnp_plot <= exclude_threshold] = np.nan
                # Create mask for threshold-excluded residues (used to mask predictions too)
                threshold_mask_sep = true_lnp[1:] <= exclude_threshold
            else:
                threshold_mask_sep = None

            # Generate overlay plot if requested (or if not in all_runs mode for backward compatibility)
            if overlay_runs or compare_mode != 'all_runs':
                fig_overlay, ax_overlay = plt.subplots(figsize=(14, 7))
                ax_overlay.plot(residues_plot, true_lnp_plot, 'k-', lw=3, label='Ground Truth', marker='o', markersize=6)

                # Plot all runs with alpha overlay if in all_runs mode
                if compare_mode == 'all_runs' and folder_data.get('all_solutions') is not None:
                    all_solutions = folder_data['all_solutions']
                    n_runs = len(all_solutions)
                    for run_idx, solution in enumerate(all_solutions):
                        solution_plot = solution[1:].copy()
                        solution_plot[solution_plot == -1] = np.nan
                        # Apply threshold filtering to predictions (mask same residues as ground truth)
                        if threshold_mask_sep is not None:
                            solution_plot[threshold_mask_sep] = np.nan
                        run_label = f'All {n_runs} runs' if run_idx == 0 else None
                        ax_overlay.plot(residues_plot, solution_plot, lw=1.5, alpha=all_runs_alpha,
                                       color='blue', label=run_label)

                # Plot best and average if not in all_runs mode
                if compare_mode != 'all_runs' and folder_data['best'] is not None:
                    best_plot = folder_data['best'][1:].copy()
                    best_plot[best_plot == -1] = np.nan
                    # Apply threshold filtering to predictions
                    if threshold_mask_sep is not None:
                        best_plot[threshold_mask_sep] = np.nan
                    ax_overlay.plot(residues_plot, best_plot, 'b--', lw=2.5, label='Best Run',
                                   marker='s', markersize=5, alpha=0.7)

                if compare_mode != 'all_runs' and folder_data['average'] is not None:
                    average_plot = folder_data['average'][1:].copy()
                    average_plot[average_plot == -1] = np.nan
                    # Apply threshold filtering to predictions
                    if threshold_mask_sep is not None:
                        average_plot[threshold_mask_sep] = np.nan

                    if folder_data['std'] is not None:
                        std_plot = folder_data['std'][1:].copy()
                        std_plot[np.isnan(average_plot)] = np.nan
                        ax_overlay.errorbar(residues_plot, average_plot, yerr=std_plot,
                                           fmt='g-.', lw=2.5, label='Average ± Std Dev', marker='^',
                                           markersize=5, alpha=0.7, capsize=5)
                    else:
                        ax_overlay.plot(residues_plot, average_plot, 'g-.', lw=2.5, label='Average',
                                       marker='^', markersize=5, alpha=0.7)

                ax_overlay.set_xlabel('Residue Index', fontsize=14, fontweight='bold')
                ax_overlay.set_ylabel('ln(P)', fontsize=14, fontweight='bold')
                title_suffix = ' (All Runs Overlay)' if compare_mode == 'all_runs' else ''
                ax_overlay.set_title(f'{label}\nResidue-wise Comparison{title_suffix}', fontsize=14, fontweight='bold')
                ax_overlay.legend(fontsize=11)
                ax_overlay.grid(True, alpha=0.3, linewidth=1)
                ax_overlay.tick_params(labelsize=12)
                ax_overlay.xaxis.set_major_locator(MaxNLocator(integer=True))

                plt.tight_layout()
                # Use distinct filename for overlay when in all_runs mode
                if compare_mode == 'all_runs':
                    output_file_overlay = f"{output_prefix}_lnp_residuewise_overlay_{safe_label}.png"
                else:
                    output_file_overlay = f"{output_prefix}_lnp_residuewise_{safe_label}.png"
                plt.savefig(output_file_overlay, dpi=600, bbox_inches='tight')
                logger.info(f"Saved ln(P) residue-wise plot: {output_file_overlay}")
                plt.close()

            # Generate statistical bands plot if requested (separate plot file)
            if statistical_bands and folder_data.get('all_solutions') is not None:
                all_solutions = folder_data['all_solutions']
                n_runs = len(all_solutions)

                fig_bands, ax_bands = plt.subplots(figsize=(14, 7))
                ax_bands.plot(residues_plot, true_lnp_plot, 'k-', lw=3, label='Ground Truth', marker='o', markersize=6)

                # Stack all solutions and replace -1 with NaN
                solutions_array = np.array([sol[1:].copy() for sol in all_solutions])
                solutions_array[solutions_array == -1] = np.nan

                # Apply threshold filtering to all solutions (mask same residues as ground truth)
                if threshold_mask_sep is not None:
                    solutions_array[:, threshold_mask_sep] = np.nan

                # Calculate percentiles at each residue position
                with np.errstate(all='ignore'):  # Suppress warnings for all-NaN slices
                    p10 = np.nanpercentile(solutions_array, 10, axis=0)
                    p25 = np.nanpercentile(solutions_array, 25, axis=0)
                    p50 = np.nanpercentile(solutions_array, 50, axis=0)  # Median
                    p75 = np.nanpercentile(solutions_array, 75, axis=0)
                    p90 = np.nanpercentile(solutions_array, 90, axis=0)

                # Plot outer band (10th-90th percentile) with lighter shade
                ax_bands.fill_between(residues_plot, p10, p90, alpha=0.2, color='blue',
                                     label=f'10th-90th %ile')
                # Plot inner band (25th-75th percentile / IQR) with darker shade
                ax_bands.fill_between(residues_plot, p25, p75, alpha=0.4, color='blue',
                                     label=f'25th-75th %ile')
                # Plot median line
                ax_bands.plot(residues_plot, p50, lw=2.5, color='blue',
                             label=f'Median (n={n_runs})', marker='s', markersize=4)

                ax_bands.set_xlabel('Residue Index', fontsize=14, fontweight='bold')
                ax_bands.set_ylabel('ln(P)', fontsize=14, fontweight='bold')
                ax_bands.set_title(f'{label}\nResidue-wise Comparison - Statistical Bands', fontsize=14, fontweight='bold')
                ax_bands.legend(fontsize=11)
                ax_bands.grid(True, alpha=0.3, linewidth=1)
                ax_bands.tick_params(labelsize=12)
                ax_bands.xaxis.set_major_locator(MaxNLocator(integer=True))

                plt.tight_layout()
                output_file_bands = f"{output_prefix}_lnp_residuewise_statistical_bands_{safe_label}.png"
                plt.savefig(output_file_bands, dpi=600, bbox_inches='tight')
                logger.info(f"Saved ln(P) statistical bands plot: {output_file_bands}")
                plt.close()


def plot_dexp_comparison(true_dexp: np.ndarray, true_times: np.ndarray,
                         results: Dict[str, Tuple[np.ndarray, np.ndarray]],
                         output_prefix: str,
                         folder_labels: Dict[str, str],
                         plot_together: bool = False,
                         peptide_info: Optional[List[Tuple[int, int, int, str]]] = None):
    """
    Plot deuterium uptake comparison between Dexp and best Dpred for ALL peptides.

    Parameters:
        true_dexp: Ground truth deuterium uptake [peptides x timepoints]
        true_times: Time points for Dexp
        results: Dictionary of {folder_name: (dpred_matrix, dpred_times)}
        output_prefix: Prefix for output files
        folder_labels: Dictionary mapping folder names to custom labels
        plot_together: If True, plot all folders on same plots for direct comparison
        peptide_info: Optional list of (peptide_id, start, end, sequence) tuples
    """
    n_peptides = true_dexp.shape[0]
    folder_names = list(results.keys())
    n_folders = len(folder_names)

    # Create safe labels for filenames (handles duplicates)
    safe_labels_map = create_safe_labels(folder_names, folder_labels)

    # Plot all peptides with 5 plots per row
    n_cols = 5
    rows_per_page = 5  # Fixed number of rows per page
    n_rows = math.ceil(n_peptides / n_cols)
    plots_per_page = rows_per_page * n_cols  # Fixed grid: 5 rows x 5 columns per page (25 plots per page)
    n_pages = math.ceil(n_peptides / plots_per_page)

    if plot_together and n_folders > 1:
        # Plot all folders together on the same plots
        colors = generate_distinct_colors(n_folders)
        markers = get_marker_styles(n_folders)
        output_file = f"{output_prefix}_dexp_comparison_together.pdf"

        with PdfPages(output_file) as pdf:
            for page in range(n_pages):
                # Calculate peptide range for this page
                start_pep = page * plots_per_page
                end_pep = min(start_pep + plots_per_page, n_peptides)
                peptides_this_page = end_pep - start_pep

                # Always use fixed rows per page for consistent layout
                rows_this_page = rows_per_page

                # Create figure for this page (larger for better quality)
                fig, axes = plt.subplots(rows_this_page, n_cols,
                                        figsize=(25, 5 * rows_this_page))

                # Handle single row case
                if rows_this_page == 1:
                    axes = axes.reshape(1, -1)

                # Flatten axes for easier indexing
                axes_flat = axes.flatten()

                # Plot peptides for this page
                for idx, pep_idx in enumerate(range(start_pep, end_pep)):
                    ax = axes_flat[idx]

                    # Plot ground truth (larger markers and thicker lines)
                    plot_series_with_nan_connected(
                        ax,
                        true_times,
                        true_dexp[pep_idx],
                        'ko-',
                        lw=2.5,
                        markersize=8,
                        label='Dexp (Ground Truth)',
                        alpha=0.7
                    )

                    # Plot all predicted datasets
                    for folder_idx, folder_name in enumerate(folder_names):
                        dpred_matrix, dpred_times = results[folder_name]
                        label = folder_labels.get(folder_name, folder_name)

                        plot_series_with_nan_connected(
                            ax,
                            dpred_times,
                            dpred_matrix[pep_idx],
                            marker=markers[folder_idx],
                            linestyle='--',
                            lw=2,
                            markersize=7,
                            label=label,
                            alpha=0.7,
                            color=colors[folder_idx]
                        )

                    # Create peptide title with range and sequence if available
                    if peptide_info and pep_idx < len(peptide_info):
                        pep_id, start, end, sequence = peptide_info[pep_idx]
                        seq_part = f': {sequence}' if sequence else ''
                        title = f'Peptide {pep_idx + 1} ({start}-{end}){seq_part}\n'
                    else:
                        title = f'Peptide {pep_idx + 1}\n'

                    # Add metrics for each folder
                    stats_parts = []
                    for folder_idx, folder_name in enumerate(folder_names):
                        dpred_matrix_loop, dpred_times_loop = results[folder_name]
                        label = folder_labels.get(folder_name, folder_name)

                        # Calculate metrics for this peptide and folder
                        if len(true_times) == len(dpred_times_loop):
                            metrics = calculate_metrics(true_dexp[pep_idx], dpred_matrix_loop[pep_idx])
                            # Use compact notation: r=Pearson, ρ=Spearman (rho)
                            stats_parts.append(f'{label}: R²={metrics["R²"]:.3f}, r={metrics["Correlation"]:.3f}, ρ={metrics["Spearman"]:.3f}, RMSE={metrics["RMSE"]:.2e}')

                    # Format stats vertically (one per line) for better readability
                    if stats_parts:
                        title += '\n'.join(stats_parts)

                    ax.set_title(title, fontsize=8, fontweight='bold')
                    ax.set_xlabel('Time', fontsize=10)
                    ax.set_ylabel('Deuterium Uptake', fontsize=10)
                    ax.set_xscale('log')  # Logarithmic scale for time axis
                    ax.legend(fontsize=8, loc='best')
                    ax.grid(True, alpha=0.3, which='both')  # Grid for both major and minor ticks
                    ax.tick_params(labelsize=9)

                # Keep unused subplots visible but empty (for consistent 5x5 grid)
                for idx in range(peptides_this_page, len(axes_flat)):
                    axes_flat[idx].axis('off')  # Turn off axis but keep the space

                # Add overall title
                page_info = f"(Page {page + 1}/{n_pages})" if n_pages > 1 else ""
                plt.suptitle(f'Deuterium Uptake Comparison - All Folders Together {page_info}',
                            fontsize=16, fontweight='bold')
                plt.tight_layout(rect=[0, 0, 1, 0.96])  # Leave room for suptitle and subplot titles

                pdf.savefig(fig, dpi=300, bbox_inches='tight')
                plt.close(fig)

        logger.info(f"Saved Dexp comparison plot (together): {output_file} ({n_peptides} peptides, {n_pages} page(s), {n_folders} folders)")

    else:
        # Create plots for each folder separately (original or when plot_together=False)
        for folder_name in folder_names:
            dpred_matrix, dpred_times = results[folder_name]
            label = folder_labels.get(folder_name, folder_name)
            safe_label = safe_labels_map[folder_name]

            output_file = f"{output_prefix}_dexp_comparison_{safe_label}.pdf"

            with PdfPages(output_file) as pdf:
                for page in range(n_pages):
                    # Calculate peptide range for this page
                    start_pep = page * plots_per_page
                    end_pep = min(start_pep + plots_per_page, n_peptides)
                    peptides_this_page = end_pep - start_pep

                    # Always use fixed rows per page for consistent layout
                    rows_this_page = rows_per_page

                    # Create figure for this page (larger for better quality)
                    fig, axes = plt.subplots(rows_this_page, n_cols,
                                            figsize=(25, 5 * rows_this_page))

                    # Handle single row case
                    if rows_this_page == 1:
                        axes = axes.reshape(1, -1)

                    # Flatten axes for easier indexing
                    axes_flat = axes.flatten()

                    # Plot peptides for this page
                    for idx, pep_idx in enumerate(range(start_pep, end_pep)):
                        ax = axes_flat[idx]

                        # Plot ground truth (larger markers and thicker lines)
                        plot_series_with_nan_connected(
                            ax,
                            true_times,
                            true_dexp[pep_idx],
                            'ko-',
                            lw=2.5,
                            markersize=8,
                            label='Dexp (Ground Truth)',
                            alpha=0.7
                        )

                        # Plot predicted (larger markers and thicker lines)
                        plot_series_with_nan_connected(
                            ax,
                            dpred_times,
                            dpred_matrix[pep_idx],
                            'r^--',
                            lw=2,
                            markersize=7,
                            label=f'{label} (Best Run)',
                            alpha=0.7
                        )

                        # Create peptide title with range and sequence if available
                        if peptide_info and pep_idx < len(peptide_info):
                            pep_id, start, end, sequence = peptide_info[pep_idx]
                            base_title = f'Peptide {pep_idx + 1} ({start}-{end}): {sequence}'
                        else:
                            base_title = f'Peptide {pep_idx + 1}'

                        # Calculate metrics for this peptide
                        if len(true_times) == len(dpred_times):
                            metrics = calculate_metrics(true_dexp[pep_idx], dpred_matrix[pep_idx])
                            # Use compact notation: r=Pearson, ρ=Spearman (rho), split into two lines
                            stats_line1 = f'R²={metrics["R²"]:.3f}, r={metrics["Correlation"]:.3f}, ρ={metrics["Spearman"]:.3f}'
                            stats_line2 = f'RMSE={metrics["RMSE"]:.2e}'
                            ax.set_title(f'{base_title}\n{stats_line1}\n{stats_line2}',
                                       fontsize=9, fontweight='bold')
                        else:
                            ax.set_title(base_title, fontsize=9, fontweight='bold')

                        ax.set_xlabel('Time', fontsize=10)
                        ax.set_ylabel('Deuterium Uptake', fontsize=10)
                        ax.set_xscale('log')  # Logarithmic scale for time axis
                        ax.legend(fontsize=9, loc='best')
                        ax.grid(True, alpha=0.3, which='both')  # Grid for both major and minor ticks
                        ax.tick_params(labelsize=9)

                    # Keep unused subplots visible but empty (for consistent 5x5 grid)
                    for idx in range(peptides_this_page, len(axes_flat)):
                        axes_flat[idx].axis('off')  # Turn off axis but keep the space

                    # Add overall title
                    page_info = f"(Page {page + 1}/{n_pages})" if n_pages > 1 else ""
                    plt.suptitle(f'{label}\nDeuterium Uptake Comparison - All Peptides {page_info}',
                                fontsize=16, fontweight='bold')
                    plt.tight_layout(rect=[0, 0, 1, 0.96])  # Leave room for suptitle and subplot titles

                    pdf.savefig(fig, dpi=300, bbox_inches='tight')
                    plt.close(fig)

            logger.info(f"Saved Dexp comparison plot: {output_file} ({n_peptides} peptides, {n_pages} page(s))")

    # Create overall comparison plot (all peptides, all timepoints)
    for folder_name in folder_names:
        dpred_matrix, dpred_times = results[folder_name]
        label = folder_labels.get(folder_name, folder_name)
        safe_label = safe_labels_map[folder_name]

        if true_dexp.shape != dpred_matrix.shape:
            logger.warning(f"Shape mismatch for {folder_name}: Dexp={true_dexp.shape}, Dpred={dpred_matrix.shape}")
            continue

        fig, ax = plt.subplots(figsize=(12, 12))

        # Flatten all values for scatter plot
        true_flat = true_dexp.flatten()
        pred_flat = dpred_matrix.flatten()
        valid_mask = ~(np.isnan(true_flat) | np.isnan(pred_flat))

        true_valid = true_flat[valid_mask]
        pred_valid = pred_flat[valid_mask]

        if len(true_valid) == 0:
            logger.warning(f"No valid Dexp/Dpred points available for scatter plot in {folder_name}")
            plt.close(fig)
            continue

        ax.scatter(true_valid, pred_valid, alpha=0.5, s=40, edgecolors='k', linewidth=0.5)

        # Add diagonal line
        min_val = min(true_valid.min(), pred_valid.min())
        max_val = max(true_valid.max(), pred_valid.max())
        ax.plot([min_val, max_val], [min_val, max_val], 'r--', lw=3, label='Perfect fit')

        # Calculate overall metrics
        metrics = calculate_metrics(true_flat, pred_flat)

        ax.set_xlabel('True Deuterium Uptake (Dexp)', fontsize=14, fontweight='bold')
        ax.set_ylabel('Predicted Deuterium Uptake (Dpred)', fontsize=14, fontweight='bold')
        # Use compact notation: r=Pearson, ρ=Spearman (rho), split into two lines
        title_line1 = f'{label}'
        title_line2 = f'R²={metrics["R²"]:.3f}, r={metrics["Correlation"]:.3f}, ρ={metrics["Spearman"]:.3f}, RMSE={metrics["RMSE"]:.2e}'
        ax.set_title(f'{title_line1}\n{title_line2}',
                    fontsize=14, fontweight='bold')
        ax.legend(fontsize=12)
        ax.grid(True, alpha=0.3, linewidth=1)
        ax.tick_params(labelsize=12)

        plt.tight_layout()
        output_file = f"{output_prefix}_dexp_scatter_{safe_label}.png"
        plt.savefig(output_file, dpi=600, bbox_inches='tight')
        logger.info(f"Saved Dexp scatter plot: {output_file}")
        plt.close()


def plot_clustered_lnp(
    all_solutions: np.ndarray,
    labels: np.ndarray,
    true_lnp: np.ndarray,
    output_prefix: str,
    folder_label: str,
    viz_style: str,
    highlight_outliers: bool,
    exclude_threshold: float = None
):
    """
    Generates and saves plots for clustered ln(P) results.

    Note: Excludes first amino acid from plots (consistent with other plotting functions).
    Also applies threshold filtering if enabled.
    """
    logger.info(f"  [Clustering] Generating '{viz_style}' plot for folder '{folder_label}'...")

    unique_labels = np.unique(labels)
    n_clusters = len(unique_labels) - (1 if -1 in unique_labels else 0)
    cluster_colors = generate_distinct_colors(n_clusters)

    # Map cluster labels (0, 1, 2...) to colors. Outliers (-1) get a specific color.
    color_map = {label: color for label, color in zip(sorted([l for l in unique_labels if l != -1]), cluster_colors)}
    outlier_color = (0.5, 0.5, 0.5, 0.5)  # Gray for outliers

    fig, ax = plt.subplots(figsize=(16, 8))

    # Exclude first amino acid (start from index 1) - consistent with other plots
    all_solutions_plot = all_solutions[:, 1:]  # All runs, excluding first residue
    residues = np.arange(2, all_solutions.shape[1] + 1)  # Start from residue 2

    # Plot ground truth first
    true_lnp_plot = true_lnp[1:].copy()  # Exclude first residue
    true_lnp_plot[true_lnp_plot == -1] = np.nan

    # Apply threshold filtering to ground truth if enabled
    if exclude_threshold is not None:
        true_lnp_plot[true_lnp_plot <= exclude_threshold] = np.nan
        # Create mask for threshold-excluded residues (used to mask predictions too)
        threshold_mask_cluster = true_lnp[1:] <= exclude_threshold
    else:
        threshold_mask_cluster = None

    ax.plot(residues, true_lnp_plot, 'k-', lw=3, label='Ground Truth', marker='o', markersize=4, zorder=10)

    # --- Plotting logic for different visualization styles ---

    if viz_style == 'color_coded':
        # Plot each run, colored by its cluster
        for i in range(all_solutions_plot.shape[0]):
            label = labels[i]
            run_data = all_solutions_plot[i].copy()
            run_data[run_data == -1] = np.nan
            # Apply threshold filtering to predictions
            if threshold_mask_cluster is not None:
                run_data[threshold_mask_cluster] = np.nan

            if label == -1:
                if highlight_outliers:
                    ax.plot(residues, run_data, color=outlier_color, lw=1.5, alpha=0.7, label='Outliers' if i == np.where(labels == -1)[0][0] else "")
            else:
                cluster_label = f'Cluster {label}' if i == np.where(labels == label)[0][0] else ""
                ax.plot(residues, run_data, color=color_map[label], lw=1.5, alpha=0.8, label=cluster_label)

    elif viz_style in ['representatives', 'combined']:
        # Apply threshold mask to all solutions before calculating centroids
        all_solutions_masked = all_solutions_plot.copy().astype(float)
        all_solutions_masked[all_solutions_masked == -1] = np.nan
        if threshold_mask_cluster is not None:
            all_solutions_masked[:, threshold_mask_cluster] = np.nan

        # Calculate centroids and std devs for each cluster (using masked data)
        centroids = {}
        stds = {}
        cluster_sizes = {}
        for label in unique_labels:
            if label == -1: continue
            cluster_runs = all_solutions_masked[labels == label]
            with np.errstate(all='ignore'):
                centroids[label] = np.nanmean(cluster_runs, axis=0)
                stds[label] = np.nanstd(cluster_runs, axis=0)
            cluster_sizes[label] = cluster_runs.shape[0]

        # Faded runs for 'combined' view
        if viz_style == 'combined':
            for i in range(all_solutions_plot.shape[0]):
                label = labels[i]
                run_data = all_solutions_plot[i].copy()
                run_data[run_data == -1] = np.nan
                # Apply threshold filtering to predictions
                if threshold_mask_cluster is not None:
                    run_data[threshold_mask_cluster] = np.nan

                if label == -1:
                    if highlight_outliers:
                        ax.plot(residues, run_data, color=outlier_color, lw=1, alpha=0.5, label='Outliers' if i == np.where(labels == -1)[0][0] else "")
                else:
                    ax.plot(residues, run_data, color=color_map[label], lw=0.5, alpha=0.2)

        # Plot outliers for 'representatives' view
        if viz_style == 'representatives' and highlight_outliers and -1 in unique_labels:
            outlier_runs = all_solutions_plot[labels == -1]
            for i, run in enumerate(outlier_runs):
                run_data = run.copy()
                run_data[run_data == -1] = np.nan
                # Apply threshold filtering to predictions
                if threshold_mask_cluster is not None:
                    run_data[threshold_mask_cluster] = np.nan
                ax.plot(residues, run_data, color=outlier_color, lw=1, alpha=0.6, label='Outliers' if i == 0 else "")

        # Plot centroids and std deviations (already filtered above)
        for label, centroid in centroids.items():
            centroid_plot = centroid.copy()
            std_plot = stds[label].copy()
            std_plot[np.isnan(centroid_plot)] = np.nan

            # Plot standard deviation bands
            ax.fill_between(residues, centroid_plot - std_plot, centroid_plot + std_plot,
                            color=color_map[label], alpha=0.25)
            # Plot centroid line
            ax.plot(residues, centroid_plot, color=color_map[label], lw=3,
                    label=f'Cluster {label} (n={cluster_sizes[label]})', marker='s', markersize=3, zorder=5)

    ax.set_xlabel('Residue Index', fontsize=14, fontweight='bold')
    ax.set_ylabel('ln(P)', fontsize=14, fontweight='bold')
    ax.set_title(f'Clustering Results for {folder_label}\nStyle: {viz_style.replace("_", " ").title()}', fontsize=16, fontweight='bold')
    ax.legend(fontsize=11, loc='best')
    ax.grid(True, alpha=0.3, linewidth=1)
    ax.tick_params(labelsize=12)
    ax.xaxis.set_major_locator(MaxNLocator(integer=True))

    plt.tight_layout()
    output_file = f"{output_prefix}_{folder_label}_clustering_{viz_style}.png"
    plt.savefig(output_file, dpi=600, bbox_inches='tight')
    logger.info(f"  [Clustering] Saved clustering plot: {output_file}")
    plt.close()


def main():
    parser = argparse.ArgumentParser(
        description='Compare ExPfact results against ground truth',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Compare ln(P) values only
  python compare_results.py --lnp_true ln_p_values.pfact --folders results/di/powell results/di/lbfgsb

  # Compare Dexp only
  python compare_results.py --dexp di_dpred_out.Dexp --folders results/di/powell

  # Compare both ln(P) and Dexp
  python compare_results.py --lnp_true ln_p_values.pfact --dexp di_dpred_out.Dexp --folders results/di/powell

  # Specify output prefix
  python compare_results.py --lnp_true ln_p_values.pfact --folders results/di/powell --output my_comparison

The script will:
1. Compare ground truth ln(P) vs average.pfact and best run from all.sp
2. Compare ground truth Dexp vs best Dpred (identified from diff.list)
3. Generate high-quality plots:
   - ln(P) comparison: PNG at 600 DPI
   - Deuterium uptake curves: Multi-page PDF at 300 DPI (all peptides, 5 per row)
   - Scatter plots: PNG at 600 DPI
4. Calculate and display comprehensive metrics (MAE, RMSE, R², Correlation)
        """
    )

    parser.add_argument('--lnp_true', type=str, help='Ground truth ln(P) file (.pfact)')
    parser.add_argument('--dexp', type=str, help='Ground truth Dexp file (mutually exclusive with --dynamx)')
    parser.add_argument('--dynamx', type=str, help='DynamX cluster CSV file (alternative to --dexp)')
    parser.add_argument('--state', type=str, help='State name in DynamX file (required with --dynamx)')
    parser.add_argument('--norm_method', choices=['1', '2', '3'], default='3',
                       help='DynamX normalization: 1=theoretical MaxUptake×D2O%%, 2=fully deuterated ref, 3=raw Da/no norm (default: 3)')
    parser.add_argument('--d2o_perc', type=float, default=None,
                       help='D2O%% of labeling buffer (required for --norm_method 1)')
    parser.add_argument('--time_unit', choices=['sec', 'min', 'hr'], default='min',
                       help='Time unit in DynamX file (default: min)')
    parser.add_argument('--folders', nargs='+', required=True,
                       help='Folders containing ExPfact results (all.sp, average.pfact, diff.list, etc.)')
    parser.add_argument('--folder_labels', nargs='+',
                       help='Custom labels for each folder (for legends). Must match number of folders.')
    parser.add_argument('--assignments', type=str,
                       help='Peptide assignment file (.ass) to show peptide ranges and sequences in Dexp plots')
    parser.add_argument('--output', type=str, default='comparison',
                       help='Output prefix for plots (default: comparison)')
    parser.add_argument('--compare_mode', choices=['best', 'average', 'both', 'all_runs'], default='both',
                       help='Compare against best run, average, both, or all runs (default: both). "all_runs" plots every run with low alpha to show consensus/divergence.')
    parser.add_argument('--drop_last_tp', action='store_true',
                        help='Remove the last timepoint from the ground truth D-uptake before plotting.')
    parser.add_argument('--plot_together', action='store_true',
                       help='Plot all folders together on the same plot for direct comparison')
    parser.add_argument('--exclude_lnp_threshold', type=float, default=None,
                       help='Exclude residues where ground truth ln(P) <= this threshold (e.g., 5 for too-fast exchange). Default: None (no filtering)')
    parser.add_argument('--all_runs_alpha', type=float, default=0.01,
                       help='Alpha (transparency) value for individual runs in overlay mode (default: 0.01). Lower = more transparent.')
    parser.add_argument('--overlay_runs', action='store_true',
                       help='Generate overlay plot showing all runs with low transparency (each run as a line).')
    parser.add_argument('--statistical_bands', action='store_true',
                       help='Generate statistical bands plot (10th/25th/50th/75th/90th percentiles with shaded bands).')

    # Clustering options
    clustering_group = parser.add_argument_group('Clustering Options')
    clustering_group.add_argument('--clustering', action='store_true',
                                  help='Enable clustering visualization for all runs in each folder.')
    clustering_group.add_argument('--clustering_algorithm', choices=['kmeans', 'dbscan'], default='dbscan',
                                  help='Clustering algorithm to use (default: dbscan).')
    clustering_group.add_argument('--clustering_k', type=int, default=3,
                                  help='Number of clusters (k) for k-means (default: 3).')
    clustering_group.add_argument('--clustering_eps', type=str, default='auto',
                                  help='DBSCAN eps parameter. Can be a float or "auto" to use a heuristic (default: auto).')
    clustering_group.add_argument('--clustering_min_samples', type=int, default=5,
                                  help='DBSCAN min_samples parameter (default: 5).')
    clustering_group.add_argument('--clustering_viz', choices=['color_coded', 'representatives', 'combined'], default='combined',
                                  help='Clustering visualization style (default: combined).')
    clustering_group.add_argument('--highlight_outliers', action='store_true',
                                  help='Mark outliers (cluster label -1) distinctly in plots.')

    args = parser.parse_args()

    # Validate inputs
    if not args.lnp_true and not args.dexp and not args.dynamx:
        logger.error("At least one of --lnp_true, --dexp, or --dynamx is required")
        sys.exit(1)
    if args.dexp and args.dynamx:
        logger.error("--dexp and --dynamx are mutually exclusive")
        sys.exit(1)
    if args.dynamx and not args.state:
        logger.error("--state is required when using --dynamx")
        sys.exit(1)
    if args.dynamx and args.norm_method == '1' and args.d2o_perc is None:
        logger.error("--d2o_perc is required when using --norm_method 1")
        sys.exit(1)

    # Validate folder labels
    if args.folder_labels:
        if len(args.folder_labels) != len(args.folders):
            logger.error(f"Number of folder labels ({len(args.folder_labels)}) must match number of folders ({len(args.folders)})")
            sys.exit(1)

    # Read ground truth data
    true_lnp = None
    if args.lnp_true:
        lnp_path = Path(args.lnp_true)
        if not lnp_path.exists():
            logger.error(f"Ground truth ln(P) file not found: {lnp_path}")
            sys.exit(1)
        true_lnp = read_lnp_ground_truth(lnp_path)

        # Report on excluded residues (ln(P) <= threshold)
        n_total = len(true_lnp)
        n_valid_nonnan = np.sum(~np.isnan(true_lnp))

        if args.exclude_lnp_threshold is not None:
            excluded_fast_mask = (true_lnp <= args.exclude_lnp_threshold) & ~np.isnan(true_lnp)
            n_excluded_fast = int(np.sum(excluded_fast_mask))
            excluded_fast_positions = np.where(excluded_fast_mask)[0] + 1  # 1-based indexing
            n_usable = np.sum(~(np.isnan(true_lnp) | (true_lnp <= args.exclude_lnp_threshold)))

            logger.info(f"Loaded ground truth ln(P): {n_total} residues ({n_valid_nonnan} valid, {n_usable} usable for comparison)")
            if n_excluded_fast > 0:
                logger.info(f"  Excluding {n_excluded_fast} residues with ln(P) <= {args.exclude_lnp_threshold} (too fast to measure)")
                logger.info(f"    Excluded positions: {', '.join(map(str, excluded_fast_positions))}")
        else:
            logger.info(f"Loaded ground truth ln(P): {n_total} residues ({n_valid_nonnan} valid)")
            logger.info(f"  No ln(P) threshold filtering applied")

    true_dexp = None
    true_times = None
    _dynamx_assignments = None  # assignments from DynamX, used as fallback when --assignments not given

    if args.dynamx:
        import os as _os
        import sys as _sys
        _here = _os.path.dirname(_os.path.abspath(__file__))
        if _here not in _sys.path:
            _sys.path.insert(0, _here)
        from read import read_dynamix
        dynamx_path = Path(args.dynamx)
        if not dynamx_path.exists():
            logger.error(f"DynamX file not found: {dynamx_path}")
            sys.exit(1)
        true_dexp, true_times, _ass_arr, _ = read_dynamix(
            dynamx_path, args.state, args.norm_method, args.d2o_perc, args.time_unit, "hr"
        )
        _dynamx_assignments = [(int(r[0]), int(r[1]), int(r[2]), "") for r in _ass_arr]
        logger.info(
            f"Loaded DynamX Dexp: {true_dexp.shape[0]} peptides, {true_dexp.shape[1]} timepoints "
            f"(state={args.state}, norm={args.norm_method})"
        )
    elif args.dexp:
        dexp_path = Path(args.dexp)
        if not dexp_path.exists():
            logger.error(f"Ground truth Dexp file not found: {dexp_path}")
            sys.exit(1)
        true_dexp, true_times = read_dexp_dpred(dexp_path)
        logger.info(f"Loaded ground truth Dexp: {true_dexp.shape[0]} peptides, {true_dexp.shape[1]} timepoints")

    if true_dexp is not None and getattr(args, 'drop_last_tp', False):
        true_dexp  = true_dexp[:, :-1]
        true_times = true_times[:-1]
        logger.info(f"--drop_last_tp: removed last timepoint. Remaining: {true_dexp.shape[1]} timepoints "
                    f"(last kept: {true_times[-1]:.4f})")

    # Read peptide assignments if provided; fall back to DynamX-derived assignments
    peptide_info = None
    if args.assignments:
        ass_path = Path(args.assignments)
        if not ass_path.exists():
            logger.warning(f"Assignment file not found: {ass_path}. Peptide info will not be shown.")
        else:
            peptide_info = read_assignments(ass_path)
            logger.info(f"Loaded peptide assignments: {len(peptide_info)} peptides")
    elif _dynamx_assignments:
        peptide_info = _dynamx_assignments
        logger.info(f"Using peptide assignments from DynamX: {len(peptide_info)} peptides")

    # Create folder path to label mapping (use full path as key for uniqueness)
    folder_labels = {}
    for idx, folder_str in enumerate(args.folders):
        folder_path = str(Path(folder_str).resolve())  # Use full path as unique key
        if args.folder_labels:
            folder_labels[folder_path] = args.folder_labels[idx]
        else:
            folder_labels[folder_path] = Path(folder_str).name
    
    # Create safe labels for filenames (handles duplicates)
    # Use resolved paths as keys to match folder_labels and folder_key usage
    resolved_folders = [str(Path(f).resolve()) for f in args.folders]
    safe_labels_map = create_safe_labels(resolved_folders, folder_labels)

    # Process each folder
    lnp_results = {}
    dexp_results = {}

    for folder_str in args.folders:
        folder = Path(folder_str)
        if not folder.exists():
            logger.warning(f"Folder not found: {folder}")
            continue

        folder_key = str(folder.resolve())  # Use full path as unique key
        logger.info(f"\nProcessing folder: {folder}")

        # Process ln(P) comparison
        if true_lnp is not None:
            best_lnp = None
            avg_lnp = None
            std_lnp = None
            all_solutions = None

            # Read all.sp for best run and/or all runs
            all_sp_file = folder / 'all.sp'
            if all_sp_file.exists() and args.compare_mode in ['best', 'both', 'all_runs']:
                best_lnp, all_solutions = read_all_sp(all_sp_file)
                if args.compare_mode == 'all_runs':
                    logger.info(f"  Loaded all ln(P) runs from all.sp: {len(all_solutions)} runs, {len(best_lnp)} residues each")
                else:
                    logger.info(f"  Loaded best ln(P) from all.sp: {len(best_lnp)} residues")

            # Read average.pfact
            avg_pfact_file = folder / 'average.pfact'
            if avg_pfact_file.exists() and args.compare_mode in ['average', 'both']:
                avg_lnp, std_lnp = read_average_pfact(avg_pfact_file)
                logger.info(f"  Loaded average ln(P): {len(avg_lnp)} residues")

            lnp_results[folder_key] = {
                'best': best_lnp if best_lnp is not None and len(best_lnp) > 0 else None,
                'average': avg_lnp if avg_lnp is not None and len(avg_lnp) > 0 else None,
                'std': std_lnp if std_lnp is not None and len(std_lnp) > 0 else None,
                'all_solutions': all_solutions if all_solutions is not None and len(all_solutions) > 0 else None
            }

        # Process Dexp comparison
        if true_dexp is not None:
            diff_list_file = folder / 'diff.list'
            if diff_list_file.exists():
                best_dpred_path = get_best_dpred_file(folder, diff_list_file)
                if best_dpred_path:
                    dpred_matrix, dpred_times = read_dexp_dpred(best_dpred_path)
                    logger.info(f"  Loaded best Dpred: {dpred_matrix.shape[0]} peptides, {dpred_matrix.shape[1]} timepoints")
                    # Trim Dpred to match Dexp timepoints when drop_last_tp removed one
                    n_tp = true_dexp.shape[1]
                    if dpred_matrix.shape[1] > n_tp:
                        dpred_matrix = dpred_matrix[:, :n_tp]
                        dpred_times  = dpred_times[:n_tp]
                        logger.info(f"  Trimmed Dpred to {n_tp} timepoints to match Dexp")
                    dexp_results[folder_key] = (dpred_matrix, dpred_times)

    # Perform clustering if enabled
    if args.clustering:
        logger.info("\nPerforming clustering analysis...")
        for folder_key, data in lnp_results.items():
            if data.get('all_solutions') is not None and data['all_solutions'].shape[0] > 1:
                folder_label = folder_labels.get(folder_key, Path(folder_key).name)
                logger.info(f"\nClustering runs for folder: {folder_label}")
                
                # 1. Preprocess data
                processed_data, keep_mask = preprocess_for_clustering(data['all_solutions'])
                
                if processed_data.shape[1] > 0:
                    # 2. Get cluster labels
                    labels = get_cluster_labels(
                        processed_data,
                        args.clustering_algorithm,
                        k=args.clustering_k,
                        eps_str=args.clustering_eps,
                        min_samples=args.clustering_min_samples
                    )
                    
                    # 3. Plot the clustered results
                    plot_clustered_lnp(
                        all_solutions=data['all_solutions'],
                        labels=labels,
                        true_lnp=true_lnp,
                        output_prefix=args.output,
                        folder_label=safe_labels_map[folder_key],
                        viz_style=args.clustering_viz,
                        highlight_outliers=args.highlight_outliers,
                        exclude_threshold=args.exclude_lnp_threshold
                    )
                else:
                    logger.warning(f"  Skipping clustering for {folder_label} as no variable data was found after preprocessing.")
            else:
                folder_label = folder_labels.get(folder_key, Path(folder_key).name)
                logger.warning(f"  Skipping clustering for {folder_label} as it does not contain multiple solutions.")
    
    # Generate plots and statistics tables
    if lnp_results and true_lnp is not None:
        logger.info("\nGenerating ln(P) comparison plots...")
        plot_lnp_comparison(true_lnp, lnp_results, args.output, folder_labels, args.plot_together,
                          args.exclude_lnp_threshold, args.compare_mode, args.all_runs_alpha,
                          args.statistical_bands, args.overlay_runs)

        logger.info("Generating ln(P) statistics table...")
        write_lnp_statistics_table(true_lnp, lnp_results, args.output, folder_labels, args.folders, args.exclude_lnp_threshold)

        logger.info("Generating ln(P) box plots...")
        plot_lnp_boxplot(true_lnp, lnp_results, args.output, folder_labels, args.folders, args.exclude_lnp_threshold)

    if dexp_results and true_dexp is not None:
        logger.info("\nGenerating Dexp comparison plots...")
        plot_dexp_comparison(true_dexp, true_times, dexp_results, args.output, folder_labels,
                           args.plot_together, peptide_info)

    # Print summary metrics
    logger.info("\n" + "="*80)
    logger.info("SUMMARY METRICS")
    logger.info("="*80)

    if lnp_results and true_lnp is not None:
        logger.info("\nln(P) Comparison Metrics:")
        for folder_key, data in lnp_results.items():
            display_label = folder_labels.get(folder_key, Path(folder_key).name)
            logger.info(f"\n  {display_label}:")
            if data['best'] is not None:
                metrics = calculate_metrics(true_lnp, data['best'], args.exclude_lnp_threshold)
                logger.info(f"    Best Run  - MAE: {metrics['MAE']:.4f}, RMSE: {metrics['RMSE']:.4f}, "
                          f"R²: {metrics['R²']:.4f}, Pearson: {metrics['Correlation']:.4f}, Spearman: {metrics['Spearman']:.4f}")
            if data['average'] is not None:
                metrics = calculate_metrics(true_lnp, data['average'], args.exclude_lnp_threshold)
                logger.info(f"    Average   - MAE: {metrics['MAE']:.4f}, RMSE: {metrics['RMSE']:.4f}, "
                          f"R²: {metrics['R²']:.4f}, Pearson: {metrics['Correlation']:.4f}, Spearman: {metrics['Spearman']:.4f}")

    if dexp_results and true_dexp is not None:
        logger.info("\nDexp Comparison Metrics:")
        for folder_key, (dpred_matrix, _) in dexp_results.items():
            display_label = folder_labels.get(folder_key, Path(folder_key).name)
            logger.info(f"\n  {display_label}:")
            if true_dexp.shape == dpred_matrix.shape:
                metrics = calculate_metrics(true_dexp.flatten(), dpred_matrix.flatten())
                logger.info(f"    Best Run  - MAE: {metrics['MAE']:.6e}, RMSE: {metrics['RMSE']:.6e}, "
                          f"R²: {metrics['R²']:.4f}, Pearson: {metrics['Correlation']:.4f}, Spearman: {metrics['Spearman']:.4f}")

    logger.info("\n" + "="*80)
    logger.info("Comparison complete!")


if __name__ == '__main__':
    main()
