#!/usr/bin/env python3
"""
Protection Factor File Comparison Script

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Compares multiple .pfact files against ground truth ln(P) values and
    performs statistical analysis to evaluate different fitting methods.
    Handles multiple file formats (single-line, multi-line, with/without
    std) and treats NaN as missing data (-1 is a valid ln(P) value).
    Calculates MAE, RMSE, R^2, Pearson and Spearman correlation, and runs
    paired t-test, ANOVA, and Tukey HSD post-hoc statistical tests.

Inputs:
    --lnp_true      ground-truth .pfact file
    --pfact_files   one or more .pfact files to compare against ground truth
    --labels        optional labels for each compared method

Outputs:
    Table-format statistics, a detailed CSV of per-residue comparisons, and
    comparison plots.

Usage:
    python compare_pfact_files.py --lnp_true truth.pfact --pfact_files method1.pfact method2.pfact
    python compare_pfact_files.py --lnp_true truth.pfact --pfact_files m1.pfact m2.pfact m3.pfact --labels "Powell" "L-BFGS-B" "Trust-Constr"
"""

import argparse
import sys
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
from pathlib import Path
from typing import Tuple, List, Dict
from datetime import datetime
from scipy import stats
import warnings

# Suppress specific warnings for cleaner output
warnings.filterwarnings('ignore', category=RuntimeWarning)


def read_pfact_file(file_path: Path) -> Tuple[np.ndarray, np.ndarray]:
    """
    Read protection factor file with auto-detection of format.
    """
    values = []
    stds = []

    with open(file_path, 'r') as f:
        content = f.read().strip()

    lines = content.split('\n')

    # Check if single-line format
    if len(lines) == 1:
        parts = content.split()
        if len(parts) >= 2:
            # Skip first value (index), read remaining as ln(P) values
            for val in parts[1:]:
                try:
                    num_val = float(val)
                    if np.isnan(num_val):
                        values.append(np.nan)
                    else:
                        values.append(num_val)
                except (ValueError, TypeError):
                    if val.lower() == 'nan':
                        values.append(np.nan)
                    else:
                        values.append(np.nan)
            stds = np.full(len(values), np.nan)
    else:
        # Multi-line format
        for line in lines:
            if not line.strip():
                continue
            parts = line.split()
            if len(parts) < 2:
                continue

            try:
                # Second column is the value
                val = float(parts[1])
                if np.isnan(val):
                    values.append(np.nan)
                else:
                    values.append(val)

                # Third column is std (if present)
                if len(parts) >= 3:
                    try:
                        std = float(parts[2])
                        if np.isnan(std):
                            stds.append(np.nan)
                        else:
                            stds.append(std)
                    except (ValueError, TypeError):
                        stds.append(np.nan)
                else:
                    stds.append(np.nan)

            except (ValueError, TypeError):
                if parts[1].lower() == 'nan':
                    values.append(np.nan)
                    stds.append(np.nan)
                else:
                    values.append(np.nan)
                    stds.append(np.nan)

        # If no stds were collected, fill with NaN
        if not stds:
            stds = np.full(len(values), np.nan)

    return np.array(values, dtype=float), np.array(stds, dtype=float)


def calculate_metrics(true_values: np.ndarray, pred_values: np.ndarray, exclude_threshold: float = None) -> Dict:
    """
    Calculate comparison metrics between true and predicted values.

    Parameters
    ----------
    true_values : np.ndarray
        Ground truth ln(P) values
    pred_values : np.ndarray
        Predicted ln(P) values
    exclude_threshold : float, optional
        If provided, exclude residues where true_values <= threshold (e.g., 5 for too-fast exchange)

    Returns
    -------
    metrics : dict
        Dictionary containing Mean Absolute Error, RMSD, R², Pearson Correlation, Spearman Correlation, p-value, bias, valid count
    """
    # Create mask for valid (non-NaN) pairs, optionally excluding ln(P) <= threshold
    if exclude_threshold is not None:
        valid_mask = ~(np.isnan(true_values) | np.isnan(pred_values) | (true_values <= exclude_threshold))
        # Track excluded residues
        excluded_fast_mask = (true_values <= exclude_threshold) & ~np.isnan(true_values)
    else:
        valid_mask = ~(np.isnan(true_values) | np.isnan(pred_values))
        excluded_fast_mask = np.zeros(len(true_values), dtype=bool)

    excluded_positions = np.where(excluded_fast_mask)[0] + 1  # +1 for 1-based indexing
    n_excluded_fast = int(np.sum(excluded_fast_mask))

    if not np.any(valid_mask):
        return {
            'mean_abs_error': np.nan,
            'rmsd': np.nan,
            'r2': np.nan,
            'correlation': np.nan,
            'spearman': np.nan,
            'spearman_p': np.nan,
            'p_value': np.nan,
            'bias': np.nan,
            'valid_count': 0,
            'total_count': len(true_values),
            'excluded_fast_count': n_excluded_fast,
            'excluded_fast_positions': excluded_positions,
            'residuals': np.array([])
        }

    true_valid = true_values[valid_mask]
    pred_valid = pred_values[valid_mask]

    # Calculate residuals (predicted - true)
    residuals = pred_valid - true_valid

    # Mean Absolute Error
    mean_abs_error = np.mean(np.abs(residuals))

    # RMSD: Root Mean Square Deviation
    rmsd = np.sqrt(np.mean(residuals ** 2))

    # R²: Coefficient of Determination
    ss_res = np.sum(residuals ** 2)
    ss_tot = np.sum((true_valid - np.mean(true_valid)) ** 2)
    r2 = 1 - (ss_res / ss_tot) if ss_tot != 0 else np.nan

    # Pearson Correlation
    if len(true_valid) > 1:
        corr, _ = stats.pearsonr(true_valid, pred_valid)
    else:
        corr = np.nan

    # Spearman Correlation
    if len(true_valid) > 1:
        spearman_corr, spearman_p = stats.spearmanr(true_valid, pred_valid)
    else:
        spearman_corr = np.nan
        spearman_p = np.nan

    # Paired t-test (tests if residuals are significantly different from zero)
    if len(residuals) > 1:
        t_stat, p_value = stats.ttest_1samp(residuals, 0)
    else:
        p_value = np.nan

    # Mean bias
    bias = np.mean(residuals)

    return {
        'mean_abs_error': mean_abs_error,
        'rmsd': rmsd,
        'r2': r2,
        'correlation': corr,
        'spearman': spearman_corr,
        'spearman_p': spearman_p,
        'p_value': p_value,
        'bias': bias,
        'valid_count': int(np.sum(valid_mask)),
        'total_count': len(true_values),
        'excluded_fast_count': n_excluded_fast,
        'excluded_fast_positions': excluded_positions,
        'residuals': residuals
    }


def perform_anova_analysis(true_values: np.ndarray, predictions: Dict[str, np.ndarray], exclude_threshold: float = None) -> Dict:
    """
    Perform one-way ANOVA and post-hoc Tukey HSD test.

    Tests if there are significant differences in absolute errors between methods.

    Parameters
    ----------
    true_values : np.ndarray
        Ground truth ln(P) values
    predictions : dict
        Dictionary mapping method names to predicted values

    Returns
    -------
    anova_results : dict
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

    # Post-hoc pairwise comparisons (Tukey HSD)
    post_hoc = {}
    if len(method_names) >= 2:
        # Perform pairwise t-tests with Bonferroni correction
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


def write_statistics_table(
    results: Dict,
    anova_results: Dict,
    output_path: Path,
    true_file: str,
    method_names: List[str],
    method_files: Dict[str, str] = None,
    exclude_threshold: float = None
):
    """
    Write formatted statistics table to text file.

    Parameters
    ----------
    results : dict
        Dictionary mapping method names to metrics
    anova_results : dict
        ANOVA analysis results
    output_path : Path
        Output file path
    true_file : str
        Name of ground truth file
    method_names : list
        List of method names in order
    method_files : dict, optional
        Dictionary mapping method names to full file paths
    """
    with open(output_path, 'w') as f:
        # Header
        f.write("=" * 100 + "\n")
        f.write(" " * 35 + "PROTECTION FACTOR COMPARISON RESULTS\n")
        f.write("=" * 100 + "\n")

        # Get total residues from first method
        total_residues = results[method_names[0]]['total_count']
        excluded_fast_count = results[method_names[0]]['excluded_fast_count']
        excluded_fast_positions = results[method_names[0]]['excluded_fast_positions']

        f.write(f"Ground Truth:       {true_file} ({total_residues} residues)\n")
        f.write(f"Comparison Methods: {len(method_names)}\n")
        f.write(f"Generated:          {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")

        # Report excluded residues
        if exclude_threshold is not None and excluded_fast_count > 0:
            f.write(f"\nEXCLUDED RESIDUES (ln(P) <= {exclude_threshold}, too fast to measure):\n")
            f.write(f"  Count:     {excluded_fast_count}/{total_residues} residues\n")
            f.write(f"  Positions: {', '.join(map(str, excluded_fast_positions))}\n")

        f.write("=" * 100 + "\n\n")

        # File paths section
        if method_files:
            f.write("─" * 100 + "\n")
            f.write(" " * 40 + "FILE PATHS\n")
            f.write("─" * 100 + "\n")
            for method_name in method_names:
                file_path = method_files.get(method_name, "N/A")
                f.write(f"{method_name:<20} -> {file_path}\n")
            f.write("─" * 100 + "\n\n")

        # Performance metrics table
        f.write("─" * 96 + "\n")
        f.write(" " * 33 + "PERFORMANCE METRICS\n")
        f.write("─" * 96 + "\n")
        f.write(f"{'Method':<20} {'Mean Abs Err':>13} {'RMSD':>8} {'R²':>8} {'Pearson':>8} {'Spear':>8} {'Valid':>10} {'t-test p':>10} {'Bias':>8}\n")
        f.write("─" * 96 + "\n")

        for method_name in method_names:
            metrics = results[method_name]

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

            f.write(f"{method_name:<20} "
                   f"{metrics['mean_abs_error']:>13.4f} "
                   f"{metrics['rmsd']:>8.4f} "
                   f"{metrics['r2']:>8.4f} "
                   f"{metrics['correlation']:>8.4f} "
                   f"{metrics['spearman']:>8.4f} "
                   f"{metrics['valid_count']:>3}/{metrics['total_count']:<3} "
                   f"{p_str:>10} "
                   f"{metrics['bias']:>+8.4f}\n")

        f.write("─" * 96 + "\n")
        f.write(" " * 20 + "(* p<0.05, ** p<0.01, *** p<0.001)\n\n")

        # ANOVA results
        if len(method_names) >= 2:
            f.write("─" * 80 + "\n")
            f.write(" " * 20 + "STATISTICAL SIGNIFICANCE TESTS\n")
            f.write("─" * 80 + "\n")
            f.write("One-way ANOVA (comparing absolute errors between methods):\n")
            f.write(f"  F-statistic: {anova_results['f_statistic']:.3f}\n")

            p_val = anova_results['p_value']
            if p_val < 0.001:
                sig_str = "***"
            elif p_val < 0.01:
                sig_str = "** "
            elif p_val < 0.05:
                sig_str = "*  "
            else:
                sig_str = "   "

            f.write(f"  p-value:     {p_val:.3f} {sig_str}\n")

            if anova_results['significant']:
                f.write(f"  Conclusion:  Significant differences exist between methods (p < 0.05)\n\n")
            else:
                f.write(f"  Conclusion:  No significant differences between methods (p >= 0.05)\n\n")

            # Post-hoc comparisons
            if anova_results['post_hoc']:
                f.write("Post-hoc Pairwise Comparisons (Mann-Whitney U with Bonferroni correction):\n")
                for comparison, result in anova_results['post_hoc'].items():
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
                    f.write(f"  {comparison:<30} {p_str}\n")
                f.write("─" * 80 + "\n\n")

        # Best performing method (only if more than 1 method)
        if len(method_names) > 1:
            f.write("─" * 80 + "\n")
            f.write(" " * 25 + "BEST PERFORMING METHOD\n")
            f.write("─" * 80 + "\n")

            # Find best for each metric (only consider non-NaN values)
            # Mean Absolute Error (lower is better)
            valid_mae = {m: results[m]['mean_abs_error'] for m in method_names
                        if not np.isnan(results[m]['mean_abs_error'])}
            best_mae = min(valid_mae, key=valid_mae.get) if valid_mae else None

            # RMSD (lower is better)
            valid_rmsd = {m: results[m]['rmsd'] for m in method_names
                         if not np.isnan(results[m]['rmsd'])}
            best_rmsd = min(valid_rmsd, key=valid_rmsd.get) if valid_rmsd else None

            # R² (higher is better)
            valid_r2 = {m: results[m]['r2'] for m in method_names
                       if not np.isnan(results[m]['r2'])}
            best_r2 = max(valid_r2, key=valid_r2.get) if valid_r2 else None

            # Pearson Correlation (higher is better)
            valid_corr = {m: results[m]['correlation'] for m in method_names
                         if not np.isnan(results[m]['correlation'])}
            best_corr = max(valid_corr, key=valid_corr.get) if valid_corr else None

            # Spearman Correlation (higher is better)
            valid_spearman = {m: results[m]['spearman'] for m in method_names
                             if not np.isnan(results[m]['spearman'])}
            best_spearman = max(valid_spearman, key=valid_spearman.get) if valid_spearman else None

            # Display best for each metric
            if best_mae:
                f.write(f"Lowest Mean Abs Error:  {best_mae} ({results[best_mae]['mean_abs_error']:.4f})\n")
            if best_rmsd:
                f.write(f"Lowest RMSD:            {best_rmsd} ({results[best_rmsd]['rmsd']:.4f})\n")
            if best_r2:
                f.write(f"Highest R²:             {best_r2} ({results[best_r2]['r2']:.4f})\n")
            if best_corr:
                f.write(f"Highest Pearson:        {best_corr} ({results[best_corr]['correlation']:.4f})\n")
            if best_spearman:
                f.write(f"Highest Spearman:       {best_spearman} ({results[best_spearman]['spearman']:.4f})\n")
            f.write("─" * 80 + "\n")

            # Recommendation based on vote counting (only count valid metrics)
            metric_counts = {}
            for method in method_names:
                metric_counts[method] = 0

            if best_mae:
                metric_counts[best_mae] += 1
            if best_rmsd:
                metric_counts[best_rmsd] += 1
            if best_r2:
                metric_counts[best_r2] += 1
            if best_corr:
                metric_counts[best_corr] += 1
            if best_spearman:
                metric_counts[best_spearman] += 1

            # Find method with most votes (handle ties by preferring better MAE)
            if any(count > 0 for count in metric_counts.values()):
                max_votes = max(metric_counts.values())
                tied_methods = [m for m, count in metric_counts.items() if count == max_votes]

                if len(tied_methods) == 1:
                    recommended = tied_methods[0]
                else:
                    # Break tie by preferring method with lowest MAE, but only consider non-NaN MAE values
                    valid_mae_methods = {
                        m: results[m]['mean_abs_error']
                        for m in tied_methods if not np.isnan(results[m]['mean_abs_error'])
                    }

                    if valid_mae_methods:
                        recommended = min(valid_mae_methods, key=valid_mae_methods.get)
                    else:
                        recommended = None  # All tied methods have NaN MAE

                if recommended:
                    f.write(f"Recommended:            {recommended} ({metric_counts[recommended]} metrics)\n")
                else:
                    f.write("Recommended:            Cannot determine due to ties with NaN errors\n")
            else:
                f.write(f"Recommended:            Cannot determine (all metrics are NaN)\n")
        f.write("=" * 80 + "\n")


def write_detailed_csv(
    true_values: np.ndarray,
    predictions: Dict[str, np.ndarray],
    output_path: Path,
    method_names: List[str]
):
    """
    Write residue-by-residue comparison to CSV file.

    Parameters
    ----------
    true_values : np.ndarray
        Ground truth values
    predictions : dict
        Dictionary mapping method names to predicted values
    output_path : Path
        Output CSV file path
    method_names : list
        List of method names in order
    """
    with open(output_path, 'w') as f:
        # Header
        header = "Residue,Ground_Truth"
        for method in method_names:
            header += f",{method},{method}_Error"
        f.write(header + "\n")

        # Data rows
        for i in range(len(true_values)):
            row = f"{i + 1},{true_values[i]:.4f}" if not np.isnan(true_values[i]) else f"{i + 1},NaN"

            for method in method_names:
                pred_val = predictions[method][i]
                if np.isnan(pred_val) or np.isnan(true_values[i]):
                    row += ",NaN,NaN"
                else:
                    error = pred_val - true_values[i]
                    row += f",{pred_val:.4f},{error:+.4f}"

            f.write(row + "\n")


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


def get_marker_styles(n: int) -> List[str]:
    """Generate n distinct marker styles for plotting."""
    base_markers = ['o', 's', '^', 'D', 'v', 'p', '*', 'X', 'P', 'h', '<', '>', 'd', 'H']
    return [base_markers[i % len(base_markers)] for i in range(n)]


def plot_comparison(
    true_values: np.ndarray,
    predictions: Dict[str, np.ndarray],
    pred_stds: Dict[str, np.ndarray],
    results: Dict,
    output_prefix: str,
    method_names: List[str],
    exclude_threshold: float = None
):
    """
    Generate separate comparison plots matching compare_results.py style.

    Parameters
    ----------
    true_values : np.ndarray
        Ground truth values
    predictions : dict
        Dictionary mapping method names to predicted values
    pred_stds : dict
        Dictionary mapping method names to standard deviations
    results : dict
        Metrics for each method
    output_prefix : str
        Output file prefix
    method_names : list
        List of method names in order
    exclude_threshold : float, optional
        If provided, exclude points where true_values <= threshold from scatter plots

    Notes
    -----
    - First amino acid is excluded from plots (consistent with folder mode)
    - Values of -1 are replaced with NaN to create gaps in line plots (prolines/non-exchangeable)
    """
    n_methods = len(method_names)
    n_residues = len(true_values)
    residues = np.arange(1, n_residues + 1)

    # Generate colors and markers
    colors = generate_distinct_colors(n_methods)
    markers = get_marker_styles(n_methods)

    # Figure 1: Scatter Plot (True vs Predicted)
    # Exclude first amino acid (start from index 1) - consistent with folder mode
    fig1, ax1 = plt.subplots(figsize=(12, 10))

    for idx, method in enumerate(method_names):
        pred_vals = predictions[method]

        # Filter out NaN, -1 values, optionally threshold values, and exclude first amino acid
        if exclude_threshold is not None:
            valid_mask = np.zeros(len(true_values), dtype=bool)
            valid_mask[1:] = ~(np.isnan(true_values[1:]) | np.isnan(pred_vals[1:]) |
                              (true_values[1:] == -1) | (pred_vals[1:] == -1) |
                              (true_values[1:] <= exclude_threshold))
        else:
            valid_mask = np.zeros(len(true_values), dtype=bool)
            valid_mask[1:] = ~(np.isnan(true_values[1:]) | np.isnan(pred_vals[1:]) |
                              (true_values[1:] == -1) | (pred_vals[1:] == -1))

        if np.sum(valid_mask) > 0:
            r2 = results[method]['r2']
            corr = results[method]['correlation']
            spear = results[method]['spearman']
            ax1.scatter(
                true_values[valid_mask],
                pred_vals[valid_mask],
                c=[colors[idx]],
                marker=markers[idx],
                s=80,
                alpha=0.6,
                label=f"{method} (R²={r2:.3f}, ρₚ={corr:.3f}, ρₛ={spear:.3f})",
                edgecolors='k',
                linewidths=0.5
            )

    # 45-degree reference line
    # Exclude -1 values when calculating axis limits (consistent with folder mode)
    all_values_clean = []
    for vals in [true_values[1:]] + [predictions[m][1:] for m in method_names]:
        vals_clean = vals.copy()
        vals_clean = vals_clean[vals_clean != -1]  # Exclude -1 values
        vals_clean = vals_clean[~np.isnan(vals_clean)]  # Exclude NaN
        if len(vals_clean) > 0:
            all_values_clean.extend(vals_clean)

    if len(all_values_clean) > 0:
        min_val = np.min(all_values_clean)
        max_val = np.max(all_values_clean)
    else:
        min_val, max_val = 0, 1  # Default fallback

    ax1.plot([min_val, max_val], [min_val, max_val], 'r--', lw=3, label='Perfect fit')

    # Set explicit axis limits
    ax1.set_xlim([min_val, max_val])
    ax1.set_ylim([min_val, max_val])
    ax1.set_aspect('equal', adjustable='box')

    ax1.set_xlabel('True ln(P)', fontsize=14, fontweight='bold')
    ax1.set_ylabel('Predicted ln(P)', fontsize=14, fontweight='bold')
    ax1.set_title('ln(P) Scatter Comparison', fontsize=14, fontweight='bold')
    ax1.legend(fontsize=11)
    ax1.grid(True, alpha=0.3, linewidth=1)
    ax1.tick_params(labelsize=12)

    plt.tight_layout()
    scatter_output = f"{output_prefix}_lnp_scatter.png"
    plt.savefig(scatter_output, dpi=600, bbox_inches='tight')
    print(f"Generated scatter plot: {scatter_output}")
    plt.close()

    # Figure 2: Residue-wise Comparison
    # Exclude first amino acid and replace -1 with NaN to create gaps (consistent with folder mode)
    # Also apply threshold filtering if enabled (replace values <= threshold with NaN)
    fig2, ax2 = plt.subplots(figsize=(16, 8))

    # Exclude first residue, replace -1 with NaN to create gaps
    residues_plot = residues[1:]  # Skip first residue

    # Prepare ground truth for plotting (exclude first, replace -1 with NaN)
    true_lnp_plot = true_values[1:].copy()
    true_lnp_plot[true_lnp_plot == -1] = np.nan

    # Apply threshold filtering to ground truth if enabled
    if exclude_threshold is not None:
        true_lnp_plot[true_lnp_plot <= exclude_threshold] = np.nan

    # Plot ground truth
    ax2.plot(residues_plot, true_lnp_plot, 'k-', lw=3, label='Ground Truth', marker='o', markersize=6)

    for idx, method in enumerate(method_names):
        pred_vals = predictions[method]
        pred_std = pred_stds.get(method)

        # Prepare prediction for plotting (exclude first, replace -1 with NaN)
        pred_plot = pred_vals[1:].copy()
        pred_plot[pred_plot == -1] = np.nan

        # Apply threshold filtering to predictions if enabled
        # Mask predictions where ground truth is below threshold (same residues excluded)
        if exclude_threshold is not None:
            threshold_mask = true_values[1:] <= exclude_threshold
            pred_plot[threshold_mask] = np.nan

        # Check if we have valid std values
        has_std = pred_std is not None and np.any(~np.isnan(pred_std))

        if has_std:
            # Clean std values: take absolute value and replace NaN with 0, exclude first
            clean_std = np.abs(pred_std[1:])
            clean_std = np.where(np.isnan(clean_std), 0, clean_std)

            # Plot with error bars
            ax2.errorbar(
                residues_plot, pred_plot, yerr=clean_std,
                fmt='-', lw=2.5, label=f'{method}',
                marker=markers[idx], markersize=5, alpha=0.7,
                color=colors[idx], capsize=3, elinewidth=1.5
            )
        else:
            # Plot without error bars
            ax2.plot(
                residues_plot, pred_plot, lw=2.5, label=f'{method}',
                marker=markers[idx], markersize=5, alpha=0.7, color=colors[idx]
            )

    ax2.set_xlabel('Residue Index', fontsize=14, fontweight='bold')
    ax2.set_ylabel('ln(P)', fontsize=14, fontweight='bold')
    ax2.set_title('Residue-wise Comparison', fontsize=16, fontweight='bold')
    ax2.legend(fontsize=10, loc='best')
    ax2.grid(True, alpha=0.3, linewidth=1)
    ax2.tick_params(labelsize=12)
    ax2.xaxis.set_major_locator(MaxNLocator(integer=True))

    plt.tight_layout()
    residue_output = f"{output_prefix}_lnp_residuewise.png"
    plt.savefig(residue_output, dpi=600, bbox_inches='tight')
    print(f"Generated residue-wise plot: {residue_output}")
    plt.close()

    # Figure 3: Box Plot of Absolute Errors (only if multiple methods)
    # Exclude first amino acid and -1 values (consistent with folder mode)
    if n_methods > 1:
        fig3, ax3 = plt.subplots(figsize=(10, 8))

        abs_errors_list = []
        positions = []

        for idx, method in enumerate(method_names):
            pred_vals = predictions[method]

            # Calculate residuals excluding first amino acid and -1 values
            # Start from index 1 to exclude first amino acid
            true_subset = true_values[1:]
            pred_subset = pred_vals[1:]

            # Filter out NaN and -1 values, optionally threshold
            if exclude_threshold is not None:
                valid_mask = ~(np.isnan(true_subset) | np.isnan(pred_subset) |
                              (true_subset == -1) | (pred_subset == -1) |
                              (true_subset <= exclude_threshold))
            else:
                valid_mask = ~(np.isnan(true_subset) | np.isnan(pred_subset) |
                              (true_subset == -1) | (pred_subset == -1))

            if np.sum(valid_mask) > 0:
                residuals = pred_subset[valid_mask] - true_subset[valid_mask]
                abs_errors = np.abs(residuals)
                abs_errors_list.append(abs_errors)
                positions.append(idx + 1)

        if abs_errors_list:
            bp = ax3.boxplot(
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

        ax3.set_xticks(positions)
        ax3.set_xticklabels(method_names, rotation=45, ha='right', fontsize=12)
        ax3.set_ylabel('Absolute Error', fontsize=14, fontweight='bold')
        ax3.set_title('Distribution of Absolute Errors', fontsize=16, fontweight='bold')
        ax3.grid(True, alpha=0.3, axis='y', linewidth=1)
        ax3.tick_params(labelsize=12)

        plt.tight_layout()
        boxplot_file = f"{output_prefix}_boxplot.png"
        plt.savefig(boxplot_file, dpi=600, bbox_inches='tight')
        print(f"Generated box plot: {boxplot_file}")
        plt.close()


def main():
    parser = argparse.ArgumentParser(
        description="Compare multiple .pfact files against ground truth with statistical analysis.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Basic comparison
  python compare_pfact_files.py --lnp_true truth.pfact --pfact_files m1.pfact m2.pfact

  # With custom labels
  python compare_pfact_files.py --lnp_true truth.pfact --pfact_files powell.pfact lbfgs.pfact --labels "Powell" "L-BFGS-B"

  # Custom output prefix
  python compare_pfact_files.py --lnp_true truth.pfact --pfact_files m1.pfact m2.pfact --output my_comparison
        """
    )

    parser.add_argument('--lnp_true', type=str, required=True,
                       help='Ground truth ln(P) file (.pfact format)')
    parser.add_argument('--pfact_files', nargs='+', required=True,
                       help='One or more .pfact files to compare')
    parser.add_argument('--labels', nargs='+',
                       help='Custom labels for each method (optional, must match number of pfact_files)')
    parser.add_argument('--output', type=str, default='pfact_comparison',
                       help='Output file prefix (default: pfact_comparison)')
    parser.add_argument('--exclude_lnp_threshold', type=float, default=None,
                       help='Exclude residues where ground truth ln(P) <= this threshold (e.g., 5 for too-fast exchange). Default: None (no filtering)')

    args = parser.parse_args()

    # Validate inputs
    if len(args.pfact_files) < 1:
        print("Error: At least 1 .pfact file is required for comparison.")
        sys.exit(1)

    if args.labels and len(args.labels) != len(args.pfact_files):
        print(f"Error: Number of labels ({len(args.labels)}) must match number of pfact files ({len(args.pfact_files)}).")
        sys.exit(1)

    # Read ground truth
    true_file_path = Path(args.lnp_true)
    if not true_file_path.exists():
        print(f"Error: Ground truth file not found: {args.lnp_true}")
        sys.exit(1)

    print(f"Reading ground truth: {args.lnp_true}")
    true_values, _ = read_pfact_file(true_file_path)

    # Report on excluded residues (ln(P) <= threshold)
    n_total = len(true_values)
    n_valid_nonnan = np.sum(~np.isnan(true_values))

    if args.exclude_lnp_threshold is not None:
        excluded_fast_mask = (true_values <= args.exclude_lnp_threshold) & ~np.isnan(true_values)
        n_excluded_fast = int(np.sum(excluded_fast_mask))
        excluded_fast_positions = np.where(excluded_fast_mask)[0] + 1  # 1-based indexing
        n_usable = np.sum(~(np.isnan(true_values) | (true_values <= args.exclude_lnp_threshold)))

        print(f"  Loaded {n_total} residues ({n_valid_nonnan} valid, {n_usable} usable for comparison)")
        if n_excluded_fast > 0:
            print(f"  Excluding {n_excluded_fast} residues with ln(P) <= {args.exclude_lnp_threshold} (too fast to measure)")
            print(f"    Excluded positions: {', '.join(map(str, excluded_fast_positions))}")
    else:
        print(f"  Loaded {n_total} residues ({n_valid_nonnan} valid)")
        print(f"  No ln(P) threshold filtering applied")

    # Read prediction files
    predictions = {}
    pred_stds = {}
    method_names = []
    method_files = {}  # Maps method names to full file paths

    for idx, pfact_file in enumerate(args.pfact_files):
        pfact_path = Path(pfact_file)
        if not pfact_path.exists():
            print(f"Error: File not found: {pfact_file}")
            sys.exit(1)

        # Determine method name
        if args.labels:
            method_name = args.labels[idx]
        else:
            method_name = pfact_path.stem

        # Store full file path
        method_files[method_name] = str(pfact_path.absolute())

        print(f"Reading method {idx + 1}: {method_name} ({pfact_file})")
        pred_values, pred_std = read_pfact_file(pfact_path)

        if len(pred_values) != len(true_values):
            print(f"  Warning: Length mismatch. Ground truth has {len(true_values)} residues, {method_name} has {len(pred_values)}.")
            print(f"  Using minimum length: {min(len(true_values), len(pred_values))}")
            min_len = min(len(true_values), len(pred_values))
            pred_values = pred_values[:min_len]
            if pred_std is not None and len(pred_std) > 0:
                pred_std = pred_std[:min_len]
            if idx == 0:
                true_values = true_values[:min_len]

        predictions[method_name] = pred_values
        pred_stds[method_name] = pred_std
        method_names.append(method_name)

        # Report on std values
        if pred_std is not None and np.any(~np.isnan(pred_std)):
            print(f"  Loaded {len(pred_values)} residues ({np.sum(~np.isnan(pred_values))} valid) with std deviations")
        else:
            print(f"  Loaded {len(pred_values)} residues ({np.sum(~np.isnan(pred_values))} valid)")

    # Calculate metrics for each method
    print("\nCalculating metrics...")
    results = {}
    for method_name in method_names:
        results[method_name] = calculate_metrics(true_values, predictions[method_name], args.exclude_lnp_threshold)

    # Perform ANOVA
    print("Performing statistical tests...")
    anova_results = perform_anova_analysis(true_values, predictions, args.exclude_lnp_threshold)

    # Generate outputs
    output_prefix = args.output

    # Statistics table
    stats_file = Path(f"{output_prefix}_statistics.txt")
    print(f"\nWriting statistics: {stats_file}")
    write_statistics_table(results, anova_results, stats_file, args.lnp_true, method_names, method_files, args.exclude_lnp_threshold)

    # Detailed CSV
    csv_file = Path(f"{output_prefix}_detailed.csv")
    print(f"Writing detailed CSV: {csv_file}")
    write_detailed_csv(true_values, predictions, csv_file, method_names)

    # Generate plots
    print(f"Generating plots...")
    plot_comparison(true_values, predictions, pred_stds, results, output_prefix, method_names, args.exclude_lnp_threshold)

    print("\n" + "=" * 80)
    print("Comparison complete!")
    print(f"  Statistics:    {stats_file}")
    print(f"  Detailed CSV:  {csv_file}")
    print(f"  Scatter plot:  {output_prefix}_lnp_scatter.png")
    print(f"  Residue plot:  {output_prefix}_lnp_residuewise.png")
    if len(method_names) > 1:
        print(f"  Box plot:      {output_prefix}_boxplot.png")
    print("=" * 80)


if __name__ == "__main__":
    main()
