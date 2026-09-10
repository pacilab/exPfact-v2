"""
ExPfact Suite GUI - Analysis Tab

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0). See the
LICENSE file at the project root for the full license text.

Description:
    Defines the user interface for the 'Analysis' tab. It provides a nested
    tab widget with multiple analysis tools:
    - Protection Factor Analysis: Compare ExPfact optimization results against ground truth
    - Digestion Analysis: Analyze peptide coverage, redundancy, and cleavage patterns

Inputs:
    User-selected result/ground-truth files and analysis options entered in
    the tab's forms.

Outputs:
    Renders comparison and coverage plots on embedded MplCanvas widgets
    (optionally opened in a detached plot window) and displays computed
    statistics in the UI.
"""
import os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator
from PyQt6.QtWidgets import (
    QWidget, QVBoxLayout, QHBoxLayout, QFormLayout, QLineEdit,
    QPushButton, QComboBox, QGroupBox, QListWidget, QLabel, QMessageBox, QCheckBox,
    QTabWidget, QRadioButton, QStackedWidget, QGridLayout, QTextEdit, QDialog,
    QScrollArea
)
from PyQt6.QtCore import Qt, QSize

from widgets.mpl_canvas import MplCanvas
from matplotlib.backends.backend_qtagg import NavigationToolbar2QT as NavigationToolbar
from settings_manager import settings


class DetachedPlotWindow(QDialog):
    """
    A separate window to display a matplotlib plot in a larger, detached view.
    """
    def __init__(self, plot_function, plot_args, plot_title, parent=None):
        """
        Initialize the detached plot window.

        Parameters:
        -----------
        plot_function : callable
            The function to call to generate the plot (e.g., self._plot_coverage_map)
        plot_args : tuple
            Arguments to pass to the plot function
        plot_title : str
            Title for the window and plot
        parent : QWidget, optional
            Parent widget
        """
        super().__init__(parent)
        self.setWindowTitle(f"ExPfact - {plot_title}")
        self.resize(1200, 800)  # Larger default size for better visualization

        # Create layout
        layout = QVBoxLayout(self)
        layout.setContentsMargins(10, 10, 10, 10)

        # Create matplotlib canvas
        self.canvas = MplCanvas(width=12, height=8, dpi=100)

        # Generate the plot
        plot_function(self.canvas.axes, *plot_args)
        self.canvas.fig.tight_layout()

        # Create toolbar
        toolbar = NavigationToolbar(self.canvas, self)

        # Add widgets to layout
        layout.addWidget(toolbar)
        layout.addWidget(self.canvas)

        # Add close button
        close_button = QPushButton("Close Window")
        close_button.clicked.connect(self.close)
        button_layout = QHBoxLayout()
        button_layout.addStretch()
        button_layout.addWidget(close_button)
        button_layout.addStretch()
        layout.addLayout(button_layout)


class AnalysisTab(QWidget):
    """
    A QWidget that provides the UI for various analysis tools organized in nested tabs.
    """
    def __init__(self, main_window):
        super().__init__()
        self.main_window = main_window
        self.last_digestion_data = None
        self.stats_hidden = True  # Track user preference for stats visibility (default: hidden)
        self._setup_ui()
        self.main_window.processFinishedWithJson.connect(self._handle_json_output)

    @staticmethod
    def _make_scrollable(content: QWidget) -> QWidget:
        """Wrap *content* in a QScrollArea and return the outer container."""
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QScrollArea.Shape.NoFrame)
        scroll.setWidget(content)
        container = QWidget()
        layout = QVBoxLayout(container)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(scroll)
        return container

    def _setup_ui(self):
        """Initializes and lays out the UI components for this tab."""
        main_layout = QVBoxLayout(self)

        # Create nested tab widget for different analysis types
        analysis_tab_widget = QTabWidget(self)

        # Add sub-tabs
        analysis_tab_widget.addTab(self._create_pfact_analysis_tab(), "Protection Factor Analysis")
        analysis_tab_widget.addTab(self._create_digestion_analysis_tab(), "Digestion Analysis")

        main_layout.addWidget(analysis_tab_widget)

    def _handle_json_output(self, data):
        """
        Routes incoming JSON data to the appropriate handler based on content.
        """
        # Only the digestion analysis produces JSON for plotting currently.
        if "coverage_data" in next(iter(data.values()), {}):
             self._update_digestion_plots(data)

    # ===================================================================
    # PROTECTION FACTOR ANALYSIS TAB
    # ===================================================================

    def _create_pfact_analysis_tab(self):
        """Creates the Protection Factor Analysis sub-tab with nested tabs."""
        tab = QWidget()
        layout = QVBoxLayout(tab)

        # Create nested tab widget for folder vs file comparison
        pfact_tab_widget = QTabWidget(tab)

        # Add sub-tabs
        pfact_tab_widget.addTab(self._make_scrollable(self._create_folder_comparison_tab()), "Result Folders")
        pfact_tab_widget.addTab(self._make_scrollable(self._create_file_comparison_tab()), "Result Files")
        pfact_tab_widget.addTab(self._make_scrollable(self._create_kinetic_curves_tab()), "Kinetic Curves")

        layout.addWidget(pfact_tab_widget)

        return tab

    def _create_folder_comparison_tab(self):
        """Creates the folder-based comparison sub-tab."""
        tab = QWidget()
        layout = QVBoxLayout(tab)

        # Information label
        info_label = QLabel(
            "Compare ExPfact optimization results against ground truth data.\n"
            "At least one ground truth file (ln(P) or Dexp) is required."
        )
        info_label.setStyleSheet("font-style: italic; padding: 5px;")
        layout.addWidget(info_label)

        # Ground Truth Files Group
        truth_group = QGroupBox("Ground Truth Files (at least one required)")
        truth_layout = QFormLayout(truth_group)

        # Ground truth ln(P) file
        self.lnp_true_edit = QLineEdit()
        hb_lnp = QHBoxLayout()
        hb_lnp.addWidget(self.lnp_true_edit)
        hb_lnp.addWidget(QPushButton("Browse...", clicked=lambda: self.main_window._browse_file(
            self.lnp_true_edit, "Ground Truth ln(P) File (*.pfact)")))
        clear_lnp_btn = QPushButton("Clear")
        clear_lnp_btn.setMaximumWidth(60)
        clear_lnp_btn.clicked.connect(lambda: self.lnp_true_edit.clear())
        hb_lnp.addWidget(clear_lnp_btn)
        truth_layout.addRow("Ground Truth ln(P) File:", hb_lnp)

        # --- D-uptake input: DynamX (default) or Dexp file ---
        duptake_type_layout = QHBoxLayout()
        self.duptake_dynamx_radio = QRadioButton("DynamX file")
        self.duptake_dexp_radio = QRadioButton("Dexp file (.dexp)")
        self.duptake_dynamx_radio.setChecked(True)
        duptake_type_layout.addWidget(self.duptake_dynamx_radio)
        duptake_type_layout.addWidget(self.duptake_dexp_radio)
        duptake_type_layout.addStretch()
        truth_layout.addRow("D-uptake source:", duptake_type_layout)

        # DynamX widgets (shown by default)
        self.dynamx_widget = QWidget()
        dynamx_form = QFormLayout(self.dynamx_widget)
        dynamx_form.setContentsMargins(0, 0, 0, 0)

        self.dynamx_file_edit = QLineEdit()
        hb_dynamx = QHBoxLayout()
        hb_dynamx.addWidget(self.dynamx_file_edit)
        hb_dynamx.addWidget(QPushButton("Browse...", clicked=lambda: self.main_window._browse_file(
            self.dynamx_file_edit, "DynamX Cluster CSV (*.csv)")))
        clear_dynamx_btn = QPushButton("Clear")
        clear_dynamx_btn.setMaximumWidth(60)
        clear_dynamx_btn.clicked.connect(self.dynamx_file_edit.clear)
        hb_dynamx.addWidget(clear_dynamx_btn)
        dynamx_form.addRow("DynamX CSV:", hb_dynamx)

        self.dynamx_state_edit = QLineEdit()
        hb_state = QHBoxLayout()
        hb_state.addWidget(self.dynamx_state_edit)
        detect_states_btn = QPushButton("Detect States")
        detect_states_btn.clicked.connect(self._detect_dynamx_states)
        hb_state.addWidget(detect_states_btn)
        dynamx_form.addRow("State:", hb_state)

        norm_row = QHBoxLayout()
        self.dynamx_norm_combo = QComboBox()
        self.dynamx_norm_combo.addItem("3 — Raw Da / no normalization (BX correction)", "3")
        self.dynamx_norm_combo.addItem("1 — Theoretical MaxUptake × D2O%", "1")
        self.dynamx_norm_combo.addItem("2 — Fully deuterated reference", "2")
        self.dynamx_norm_combo.setCurrentIndex(0)
        norm_row.addWidget(self.dynamx_norm_combo)
        self.dynamx_d2o_label = QLabel("D2O%:")
        self.dynamx_d2o_edit = QLineEdit("90.0")
        self.dynamx_d2o_edit.setMaximumWidth(70)
        self.dynamx_d2o_label.setEnabled(False)
        self.dynamx_d2o_edit.setEnabled(False)
        norm_row.addWidget(self.dynamx_d2o_label)
        norm_row.addWidget(self.dynamx_d2o_edit)
        norm_row.addStretch()
        self.dynamx_norm_combo.currentIndexChanged.connect(self._on_dynamx_norm_changed)
        dynamx_form.addRow("Norm method:", norm_row)

        self.dynamx_time_unit_combo = QComboBox()
        self.dynamx_time_unit_combo.addItems(["min", "sec", "hr"])
        self.dynamx_time_unit_combo.setCurrentText("min")
        dynamx_form.addRow("Time unit:", self.dynamx_time_unit_combo)

        truth_layout.addRow(self.dynamx_widget)

        # Dexp file widget (hidden by default)
        self.dexp_widget = QWidget()
        dexp_form = QFormLayout(self.dexp_widget)
        dexp_form.setContentsMargins(0, 0, 0, 0)
        self.dexp_true_edit = QLineEdit()
        hb_dexp = QHBoxLayout()
        hb_dexp.addWidget(self.dexp_true_edit)
        hb_dexp.addWidget(QPushButton("Browse...", clicked=lambda: self.main_window._browse_file(
            self.dexp_true_edit, "Ground Truth Dexp File (*.Dexp)")))
        clear_dexp_btn = QPushButton("Clear")
        clear_dexp_btn.setMaximumWidth(60)
        clear_dexp_btn.clicked.connect(self.dexp_true_edit.clear)
        hb_dexp.addWidget(clear_dexp_btn)
        dexp_form.addRow("Dexp file:", hb_dexp)
        self.dexp_widget.setVisible(False)
        truth_layout.addRow(self.dexp_widget)

        self.duptake_dynamx_radio.toggled.connect(self._on_duptake_source_changed)

        # Peptide assignments file (optional)
        self.assignments_edit = QLineEdit()
        hb_ass = QHBoxLayout()
        hb_ass.addWidget(self.assignments_edit)
        hb_ass.addWidget(QPushButton("Browse...", clicked=lambda: self.main_window._browse_file(
            self.assignments_edit, "Peptide Assignments File (*.ass)")))
        clear_ass_btn = QPushButton("Clear")
        clear_ass_btn.setMaximumWidth(60)
        clear_ass_btn.clicked.connect(lambda: self.assignments_edit.clear())
        hb_ass.addWidget(clear_ass_btn)
        info_icon = QLabel("ℹ️")
        info_icon.setToolTip("Optional: Adds peptide ranges and sequences to Dexp plots")
        truth_layout.addRow("Peptide Assignments (optional):", hb_ass)

        layout.addWidget(truth_group)

        # Result Folders Group
        folders_group = QGroupBox("ExPfact Result Folders")
        folders_layout = QVBoxLayout(folders_group)

        folders_info = QLabel(
            "Add folders containing ExPfact results (all.sp, average.pfact, diff.list, *.Dpred).\n"
            "The script will compare results from all selected folders."
        )
        folders_info.setStyleSheet("font-style: italic; font-size: 9pt;")
        folders_layout.addWidget(folders_info)

        # List widget for result folders
        self.folders_list = QListWidget()
        self.folders_list.setMinimumHeight(120)
        self.folder_data = []  # List of (folder_path, custom_label) tuples
        folders_layout.addWidget(self.folders_list)

        # Buttons for managing folders
        folders_buttons_layout = QHBoxLayout()
        add_folder_btn = QPushButton("Add Folder...")
        add_folder_btn.clicked.connect(self._add_result_folder)
        edit_label_btn = QPushButton("Edit Label")
        edit_label_btn.clicked.connect(self._edit_folder_label)
        remove_folder_btn = QPushButton("Remove Selected")
        remove_folder_btn.clicked.connect(self._remove_selected_folders)
        clear_folders_btn = QPushButton("Clear All")
        clear_folders_btn.clicked.connect(self._clear_all_folders)

        folders_buttons_layout.addWidget(add_folder_btn)
        folders_buttons_layout.addWidget(edit_label_btn)
        folders_buttons_layout.addWidget(remove_folder_btn)
        folders_buttons_layout.addWidget(clear_folders_btn)
        folders_buttons_layout.addStretch()
        folders_layout.addLayout(folders_buttons_layout)

        layout.addWidget(folders_group)

        # Comparison Options Group
        options_group = QGroupBox("Comparison Options")
        options_layout = QFormLayout(options_group)

        # Plot together checkbox (at top for visibility)
        self.plot_together_checkbox = QCheckBox("Plot all folders together for direct comparison")
        self.plot_together_checkbox.setToolTip("Overlay multiple datasets on the same plots (requires 2+ folders)")
        options_layout.addRow("Multi-folder:", self.plot_together_checkbox)

        # Drop last timepoint checkbox
        self.drop_last_tp_checkbox = QCheckBox("Remove last timepoint from ground truth before comparison")
        self.drop_last_tp_checkbox.setToolTip("Excludes the last labeled timepoint from Dexp plots and metrics (--drop_last_tp)")
        options_layout.addRow("Ground truth:", self.drop_last_tp_checkbox)

        # Compare mode
        self.compare_mode_combo = QComboBox()
        self.compare_mode_combo.addItems(["Both (Best & Average)", "Best Run Only", "Average Only", "All Runs"])
        self.compare_mode_combo.setCurrentIndex(0)
        self.compare_mode_combo.currentTextChanged.connect(self._on_compare_mode_changed)
        options_layout.addRow("ln(P) Comparison Mode:", self.compare_mode_combo)

        # All Runs Visualization Options (only enabled when "All Runs" mode is selected)
        # Each checkbox produces its own separate plot file

        # Overlay checkbox (default checked when All Runs is selected)
        overlay_layout = QHBoxLayout()
        self.overlay_checkbox = QCheckBox("Overlay runs")
        self.overlay_checkbox.setToolTip("Plot all individual runs with low transparency (overlapping creates darker lines)")
        self.overlay_checkbox.setEnabled(False)  # Disabled by default
        self.overlay_checkbox.setChecked(True)  # Will be shown when All Runs selected
        self.overlay_checkbox.toggled.connect(self._on_overlay_toggled)
        self.all_runs_alpha_edit = QLineEdit("0.01")
        self.all_runs_alpha_edit.setMaximumWidth(60)
        self.all_runs_alpha_edit.setEnabled(False)
        self.all_runs_alpha_edit.setToolTip("Transparency (0.001-1.0). Lower = more transparent.")
        overlay_layout.addWidget(self.overlay_checkbox)
        overlay_layout.addWidget(QLabel("alpha:"))
        overlay_layout.addWidget(self.all_runs_alpha_edit)
        overlay_layout.addStretch()
        options_layout.addRow("All Runs Viz:", overlay_layout)

        # Statistical Bands checkbox
        self.statistical_bands_checkbox = QCheckBox("Statistical Bands (10th/25th/50th/75th/90th percentiles)")
        self.statistical_bands_checkbox.setToolTip("Show percentile bands - median line with shaded IQR and outer ranges")
        self.statistical_bands_checkbox.setEnabled(False)  # Disabled by default
        options_layout.addRow("", self.statistical_bands_checkbox)

        # Exclude ln(P) threshold checkbox and input
        exclude_threshold_layout = QHBoxLayout()
        self.exclude_threshold_checkbox = QCheckBox("Exclude ln(P) ≤")
        self.exclude_threshold_checkbox.setToolTip("Filter out residues with ln(P) below this threshold (e.g., 5 for too-fast exchange)")
        self.exclude_threshold_checkbox.setChecked(False)
        self.exclude_threshold_edit = QLineEdit("5.0")
        self.exclude_threshold_edit.setMaximumWidth(80)
        self.exclude_threshold_edit.setEnabled(False)  # Disabled by default
        self.exclude_threshold_checkbox.toggled.connect(self.exclude_threshold_edit.setEnabled)
        exclude_threshold_layout.addWidget(self.exclude_threshold_checkbox)
        exclude_threshold_layout.addWidget(self.exclude_threshold_edit)
        exclude_threshold_layout.addWidget(QLabel("(too fast to measure)"))
        exclude_threshold_layout.addStretch()
        options_layout.addRow("Filtering:", exclude_threshold_layout)

        # Output prefix
        self.output_prefix_edit = QLineEdit("comparison")
        self.output_prefix_edit.setToolTip("Prefix for output filenames (e.g., 'comparison' -> 'comparison_lnp_scatter.png')")
        options_layout.addRow("Output Prefix:", self.output_prefix_edit)

        layout.addWidget(options_group)

        # Clustering Options Group
        self.clustering_group = self._create_clustering_group()
        layout.addWidget(self.clustering_group)

        # Set initial UI state after all elements are created
        self._on_clustering_algo_changed(self.clustering_algo_combo.currentText())
        self._on_compare_mode_changed(self.compare_mode_combo.currentText())

        # Run button
        run_button_layout = QHBoxLayout()
        run_button_layout.addStretch()
        run_button = QPushButton("Run Comparison Analysis")
        run_button.setObjectName("run_button_analysis")
        run_button.setMinimumWidth(200)
        run_button.clicked.connect(self._run_comparison)
        run_button_layout.addWidget(run_button)
        run_button_layout.addStretch()
        layout.addLayout(run_button_layout)

        layout.addStretch()

        return tab

    def _create_clustering_group(self):
        """Creates the 'Clustering Options' group box."""
        from PyQt6.QtWidgets import QSpinBox
        group = QGroupBox("Clustering Options")
        layout = QFormLayout(group)
        group.setCheckable(True)
        group.setChecked(False)
        group.setTitle("Enable Clustering (requires 'All Runs' mode)")

        # Algorithm selection
        self.clustering_algo_combo = QComboBox()
        self.clustering_algo_combo.addItems(["DBSCAN", "K-means"])
        layout.addRow("Algorithm:", self.clustering_algo_combo)

        # --- Parameter widgets for each algorithm ---
        self.param_stack = QStackedWidget()
        
        # K-means parameters
        kmeans_widget = QWidget()
        kmeans_layout = QFormLayout(kmeans_widget)
        kmeans_layout.setContentsMargins(0, 0, 0, 0)
        self.kmeans_k_spin = QSpinBox()
        self.kmeans_k_spin.setRange(2, 10)
        self.kmeans_k_spin.setValue(3)
        kmeans_layout.addRow("Number of clusters (k):", self.kmeans_k_spin)
        
        # DBSCAN parameters
        dbscan_widget = QWidget()
        dbscan_layout = QFormLayout(dbscan_widget)
        dbscan_layout.setContentsMargins(0, 0, 0, 0)
        self.dbscan_eps_edit = QLineEdit("auto")
        self.dbscan_eps_edit.setToolTip("Enter a number, or 'auto' to use a heuristic to find the value.")
        self.dbscan_min_samples_spin = QSpinBox()
        self.dbscan_min_samples_spin.setRange(2, 100)
        self.dbscan_min_samples_spin.setValue(5)
        dbscan_layout.addRow("Eps:", self.dbscan_eps_edit)
        dbscan_layout.addRow("Min Samples:", self.dbscan_min_samples_spin)

        self.param_stack.addWidget(dbscan_widget) # Index 0
        self.param_stack.addWidget(kmeans_widget) # Index 1
        
        layout.addRow(self.param_stack)
        
        # --- Visualization options ---
        self.clustering_viz_combo = QComboBox()
        self.clustering_viz_combo.addItems(["Combined (runs + centroids)", "Color-coded runs", "Cluster representatives"])
        layout.addRow("Visualization:", self.clustering_viz_combo)
        
        self.highlight_outliers_checkbox = QCheckBox("Highlight outliers")
        self.highlight_outliers_checkbox.setToolTip("For DBSCAN, show outlier runs (label -1) as distinct gray lines.")
        self.highlight_outliers_checkbox.setChecked(True)
        layout.addRow("", self.highlight_outliers_checkbox)

        # --- Connect signals ---
        self.clustering_algo_combo.currentTextChanged.connect(self._on_clustering_algo_changed)
        group.toggled.connect(self._on_clustering_enabled_toggled)

        return group

    def _on_duptake_source_changed(self, dynamx_checked):
        self.dynamx_widget.setVisible(dynamx_checked)
        self.dexp_widget.setVisible(not dynamx_checked)

    def _on_dynamx_norm_changed(self, index):
        norm = self.dynamx_norm_combo.itemData(index)
        enabled = (norm == "1")
        self.dynamx_d2o_label.setEnabled(enabled)
        self.dynamx_d2o_edit.setEnabled(enabled)

    def _detect_dynamx_states(self):
        from PyQt6.QtWidgets import QInputDialog
        csv_path = self.dynamx_file_edit.text().strip()
        if not csv_path:
            QMessageBox.warning(self, "No File", "Please select a DynamX CSV file first.")
            return
        try:
            import sys as _sys, os as _os
            _here = _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..', 'python')
            if _here not in _sys.path:
                _sys.path.insert(0, _here)
            from read import get_dynamix_states
            states = get_dynamix_states(csv_path)
            if not states:
                QMessageBox.information(self, "No States", "No states found in the file.")
                return
            state, ok = QInputDialog.getItem(self, "Select State", "State:", states, 0, False)
            if ok and state:
                self.dynamx_state_edit.setText(state)
        except Exception as e:
            QMessageBox.critical(self, "Error", f"Could not read DynamX file:\n{e}")

    def _add_result_folder(self):
        """Open a directory dialog to add a result folder with custom label."""
        from PyQt6.QtWidgets import QFileDialog, QInputDialog
        from pathlib import Path

        folder = QFileDialog.getExistingDirectory(
            self,
            "Select ExPfact Results Folder",
            settings.results_dir,
            QFileDialog.Option.ShowDirsOnly
        )
        if folder:
            # Check if folder is already in the list
            existing_folders = [path for path, label in self.folder_data]
            if folder in existing_folders:
                QMessageBox.information(self, "Folder Already Added",
                                      f"The folder is already in the list:\n{folder}")
                return

            # Ask for custom label
            default_label = Path(folder).name
            label, ok = QInputDialog.getText(
                self,
                "Set Folder Label",
                f"Enter a custom label for this folder\n(will be used in plot legends):",
                text=default_label
            )

            if ok and label:
                self.folder_data.append((folder, label))
                self.folders_list.addItem(f"{label} ({folder})")

    def _edit_folder_label(self):
        """Edit the label of the selected folder."""
        from PyQt6.QtWidgets import QInputDialog

        current_row = self.folders_list.currentRow()
        if current_row < 0:
            QMessageBox.warning(self, "No Selection", "Please select a folder to edit.")
            return

        folder_path, old_label = self.folder_data[current_row]

        new_label, ok = QInputDialog.getText(
            self,
            "Edit Folder Label",
            f"Enter new label for:\n{folder_path}",
            text=old_label
        )

        if ok and new_label:
            self.folder_data[current_row] = (folder_path, new_label)
            self.folders_list.item(current_row).setText(f"{new_label} ({folder_path})")

    def _remove_selected_folders(self):
        """Remove selected folders from the list."""
        for item in self.folders_list.selectedItems():
            row = self.folders_list.row(item)
            self.folder_data.pop(row)
            self.folders_list.takeItem(row)

    def _clear_all_folders(self):
        """Clear all folders from the list."""
        self.folders_list.clear()
        self.folder_data.clear()

    def _on_clustering_enabled_toggled(self, checked):
        """Enable/disable clustering widgets when the groupbox is toggled."""
        is_all_runs = "All Runs" in self.compare_mode_combo.currentText()
        # The groupbox should only be truly interactive if the mode is 'All Runs'
        if not is_all_runs:
            checked = False

        # Enable/disable all child widgets within the groupbox
        for i in range(self.clustering_group.layout().count()):
            item = self.clustering_group.layout().itemAt(i)
            if item and item.widget():
                item.widget().setEnabled(checked)
        
        # After setting the general state, update algorithm-specific widgets
        if checked:
            self._on_clustering_algo_changed(self.clustering_algo_combo.currentText())

    def _on_clustering_algo_changed(self, algo_name):
        """Show the correct parameter widget for the selected clustering algorithm."""
        if algo_name == "DBSCAN":
            self.param_stack.setCurrentIndex(0)
            self.highlight_outliers_checkbox.setEnabled(True)
        elif algo_name == "K-means":
            self.param_stack.setCurrentIndex(1)
            self.highlight_outliers_checkbox.setEnabled(False) # Outliers are not a concept in k-means
            self.highlight_outliers_checkbox.setChecked(False)

    def _on_compare_mode_changed(self, mode_text):
        """Enable/disable all runs options based on compare mode selection."""
        is_all_runs = "All Runs" in mode_text
        # Enable/disable all visualization checkboxes
        self.overlay_checkbox.setEnabled(is_all_runs)
        self.statistical_bands_checkbox.setEnabled(is_all_runs)
        # Alpha is enabled only if all_runs is selected AND overlay is checked
        self.all_runs_alpha_edit.setEnabled(is_all_runs and self.overlay_checkbox.isChecked())
        
        # Enable/disable the entire clustering groupbox
        self.clustering_group.setEnabled(is_all_runs)
        if not is_all_runs:
            self.clustering_group.setChecked(False) # Uncheck it if mode is not 'All Runs'

    def _on_overlay_toggled(self, checked):
        """Enable/disable alpha input based on overlay checkbox selection."""
        is_all_runs = "All Runs" in self.compare_mode_combo.currentText()
        # Alpha is enabled only if all_runs is selected AND overlay is checked
        self.all_runs_alpha_edit.setEnabled(is_all_runs and checked)

    def _run_comparison(self):
        """Gathers settings and tells the main window to run the comparison script."""
        # Validate inputs
        lnp_file = self.lnp_true_edit.text().strip()

        use_dynamx = self.duptake_dynamx_radio.isChecked()
        dynamx_file = self.dynamx_file_edit.text().strip() if use_dynamx else ""
        dexp_file = self.dexp_true_edit.text().strip() if not use_dynamx else ""

        if not lnp_file and not dynamx_file and not dexp_file:
            QMessageBox.warning(
                self,
                "Input Required",
                "Please provide at least one ground truth file (ln(P), DynamX, or Dexp)."
            )
            return

        if use_dynamx and dynamx_file and not self.dynamx_state_edit.text().strip():
            QMessageBox.warning(self, "State Required",
                                "Please enter or detect the state name for the DynamX file.")
            return

        norm = self.dynamx_norm_combo.itemData(self.dynamx_norm_combo.currentIndex())
        if use_dynamx and dynamx_file and norm == "1":
            d2o_text = self.dynamx_d2o_edit.text().strip()
            try:
                float(d2o_text)
            except ValueError:
                QMessageBox.warning(self, "Invalid D2O%", "Please enter a valid number for D2O%.")
                return

        # Get result folders
        if not self.folder_data:
            QMessageBox.warning(
                self,
                "Folders Required",
                "Please add at least one ExPfact result folder."
            )
            return

        # Extract folder paths and labels
        folders = [path for path, label in self.folder_data]
        labels = [label for path, label in self.folder_data]

        # Build command arguments
        args = []

        if lnp_file:
            args.extend(["--lnp_true", lnp_file])

        if use_dynamx and dynamx_file:
            args.extend(["--dynamx", dynamx_file,
                         "--state", self.dynamx_state_edit.text().strip(),
                         "--norm_method", norm,
                         "--time_unit", self.dynamx_time_unit_combo.currentText()])
            if norm == "1":
                args.extend(["--d2o_perc", self.dynamx_d2o_edit.text().strip()])
        elif dexp_file:
            args.extend(["--dexp", dexp_file])

        args.extend(["--folders"] + folders)

        # Add folder labels
        args.extend(["--folder_labels"] + labels)

        # Add assignments file if provided
        assignments_file = self.assignments_edit.text().strip()
        if assignments_file:
            args.extend(["--assignments", assignments_file])

        # Add output prefix
        output_prefix = self.output_prefix_edit.text().strip()
        if output_prefix:
            args.extend(["--output", output_prefix])

        # Add compare mode
        compare_mode_text = self.compare_mode_combo.currentText()
        if "Best Run Only" in compare_mode_text:
            args.extend(["--compare_mode", "best"])
        elif "Average Only" in compare_mode_text:
            args.extend(["--compare_mode", "average"])
        elif "All Runs" in compare_mode_text:
            args.extend(["--compare_mode", "all_runs"])

            # Check at least one visualization method is selected
            if not self.overlay_checkbox.isChecked() and not self.statistical_bands_checkbox.isChecked():
                QMessageBox.warning(
                    self,
                    "No Visualization Selected",
                    "Please select at least one visualization method (Overlay runs or Statistical Bands)."
                )
                return

            # Add overlay flag and alpha if checked
            if self.overlay_checkbox.isChecked():
                args.append("--overlay_runs")
                try:
                    alpha_value = float(self.all_runs_alpha_edit.text())
                    if alpha_value <= 0 or alpha_value > 1:
                        QMessageBox.warning(
                            self,
                            "Invalid Alpha Value",
                            "Alpha value must be between 0 and 1 (e.g., 0.01 for 1% opacity)."
                        )
                        return
                    args.extend(["--all_runs_alpha", str(alpha_value)])
                except ValueError:
                    QMessageBox.warning(
                        self,
                        "Invalid Alpha Value",
                        "Please enter a valid number for the alpha parameter (e.g., 0.01)."
                    )
                    return

            # Add statistical bands flag if checked
            if self.statistical_bands_checkbox.isChecked():
                args.append("--statistical_bands")
        else:  # Both
            args.extend(["--compare_mode", "both"])

        # Add plot_together flag
        if self.plot_together_checkbox.isChecked():
            args.append("--plot_together")

        # Drop last timepoint
        if self.drop_last_tp_checkbox.isChecked():
            args.append("--drop_last_tp")

        # Add exclude_lnp_threshold if checkbox is checked
        if self.exclude_threshold_checkbox.isChecked():
            try:
                threshold_value = float(self.exclude_threshold_edit.text())
                args.extend(["--exclude_lnp_threshold", str(threshold_value)])
            except ValueError:
                QMessageBox.warning(
                    self,
                    "Invalid Threshold",
                    "Please enter a valid number for the ln(P) exclusion threshold."
                )
                return

        # Add clustering arguments if enabled
        if self.clustering_group.isChecked():
            args.append("--clustering")
            
            # Algorithm and its parameters
            algo_text = self.clustering_algo_combo.currentText().lower()
            algo = "kmeans" if "k-means" in algo_text else "dbscan"
            args.extend(["--clustering_algorithm", algo])

            if algo == "kmeans":
                args.extend(["--clustering_k", str(self.kmeans_k_spin.value())])
            elif algo == "dbscan":
                args.extend(["--clustering_eps", self.dbscan_eps_edit.text()])
                args.extend(["--clustering_min_samples", str(self.dbscan_min_samples_spin.value())])
            
            # Visualization style
            viz_style = self.clustering_viz_combo.currentText()
            if "Color-coded" in viz_style:
                args.extend(["--clustering_viz", "color_coded"])
            elif "representatives" in viz_style:
                args.extend(["--clustering_viz", "representatives"])
            else: # Combined
                args.extend(["--clustering_viz", "combined"])
            
            # Outlier highlighting
            if self.highlight_outliers_checkbox.isChecked():
                args.append("--highlight_outliers")

        # Run the script
        self.main_window._run_script("compare_results.py", args)

    def _create_file_comparison_tab(self):
        """Creates the file-based comparison sub-tab."""
        tab = QWidget()
        layout = QVBoxLayout(tab)

        # Information label
        info_label = QLabel(
            "Compare individual .pfact files directly against ground truth.\n"
            "Simple file-based comparison with statistical analysis."
        )
        info_label.setStyleSheet("font-style: italic; padding: 5px;")
        layout.addWidget(info_label)

        # Ground Truth File Group
        truth_group = QGroupBox("Ground Truth File (required)")
        truth_layout = QFormLayout(truth_group)

        # Ground truth ln(P) file
        self.file_lnp_true_edit = QLineEdit()
        hb_lnp = QHBoxLayout()
        hb_lnp.addWidget(self.file_lnp_true_edit)
        hb_lnp.addWidget(QPushButton("Browse...", clicked=lambda: self.main_window._browse_file(
            self.file_lnp_true_edit, "Ground Truth ln(P) File (*.pfact)")))
        truth_layout.addRow("Ground Truth ln(P) File:", hb_lnp)

        layout.addWidget(truth_group)

        # Result Files Group
        files_group = QGroupBox("Protection Factor Files to Compare")
        files_layout = QVBoxLayout(files_group)

        files_info = QLabel(
            "Add one or more .pfact files to compare against ground truth.\n"
            "Files will be analyzed individually and compared statistically."
        )
        files_info.setStyleSheet("font-style: italic; font-size: 9pt;")
        files_layout.addWidget(files_info)

        # List widget for result files
        self.pfact_files_list = QListWidget()
        self.pfact_files_list.setMinimumHeight(120)
        self.pfact_file_data = []  # List of (file_path, custom_label) tuples
        files_layout.addWidget(self.pfact_files_list)

        # Buttons for managing files
        files_buttons_layout = QHBoxLayout()
        add_file_btn = QPushButton("Add File...")
        add_file_btn.clicked.connect(self._add_pfact_file)
        edit_file_label_btn = QPushButton("Edit Label")
        edit_file_label_btn.clicked.connect(self._edit_pfact_file_label)
        remove_file_btn = QPushButton("Remove Selected")
        remove_file_btn.clicked.connect(self._remove_selected_pfact_files)
        clear_files_btn = QPushButton("Clear All")
        clear_files_btn.clicked.connect(self._clear_all_pfact_files)

        files_buttons_layout.addWidget(add_file_btn)
        files_buttons_layout.addWidget(edit_file_label_btn)
        files_buttons_layout.addWidget(remove_file_btn)
        files_buttons_layout.addWidget(clear_files_btn)
        files_buttons_layout.addStretch()
        files_layout.addLayout(files_buttons_layout)

        layout.addWidget(files_group)

        # Options Group
        options_group = QGroupBox("Output Options")
        options_layout = QFormLayout(options_group)

        # Exclude ln(P) threshold checkbox and input
        file_exclude_threshold_layout = QHBoxLayout()
        self.file_exclude_threshold_checkbox = QCheckBox("Exclude ln(P) ≤")
        self.file_exclude_threshold_checkbox.setToolTip("Filter out residues with ln(P) below this threshold (e.g., 5 for too-fast exchange)")
        self.file_exclude_threshold_checkbox.setChecked(False)
        self.file_exclude_threshold_edit = QLineEdit("5.0")
        self.file_exclude_threshold_edit.setMaximumWidth(80)
        self.file_exclude_threshold_edit.setEnabled(False)  # Disabled by default
        self.file_exclude_threshold_checkbox.toggled.connect(self.file_exclude_threshold_edit.setEnabled)
        file_exclude_threshold_layout.addWidget(self.file_exclude_threshold_checkbox)
        file_exclude_threshold_layout.addWidget(self.file_exclude_threshold_edit)
        file_exclude_threshold_layout.addWidget(QLabel("(too fast to measure)"))
        file_exclude_threshold_layout.addStretch()
        options_layout.addRow("Filtering:", file_exclude_threshold_layout)

        # Output prefix
        self.file_output_prefix_edit = QLineEdit("pfact_comparison")
        options_layout.addRow("Output File Prefix:", self.file_output_prefix_edit)

        layout.addWidget(options_group)

        # Run button
        run_button_layout = QHBoxLayout()
        run_button_layout.addStretch()
        run_button = QPushButton("Run File Comparison")
        run_button.setObjectName("run_button_file_comparison")
        run_button.setMinimumWidth(200)
        run_button.clicked.connect(self._run_file_comparison)
        run_button_layout.addWidget(run_button)
        run_button_layout.addStretch()
        layout.addLayout(run_button_layout)

        layout.addStretch()

        return tab

    def _add_pfact_file(self):
        """Open a file dialog to add a .pfact file with custom label."""
        from PyQt6.QtWidgets import QFileDialog, QInputDialog
        from pathlib import Path

        file_path, _ = QFileDialog.getOpenFileName(
            self,
            "Select Protection Factor File",
            settings.results_dir,
            "Pfact Files (*.pfact);;All Files (*)"
        )

        if file_path:
            # Check if file is already in the list
            existing_files = [path for path, label in self.pfact_file_data]
            if file_path in existing_files:
                QMessageBox.information(self, "File Already Added",
                                      f"The file is already in the list:\n{file_path}")
                return

            # Ask for custom label
            default_label = Path(file_path).stem
            label, ok = QInputDialog.getText(
                self,
                "Set File Label",
                f"Enter a custom label for this file\n(will be used in plots and tables):",
                text=default_label
            )

            if ok and label:
                self.pfact_file_data.append((file_path, label))
                self.pfact_files_list.addItem(f"{label} ({file_path})")

    def _edit_pfact_file_label(self):
        """Edit the label of the selected file."""
        from PyQt6.QtWidgets import QInputDialog

        current_row = self.pfact_files_list.currentRow()
        if current_row < 0:
            QMessageBox.warning(self, "No Selection", "Please select a file to edit.")
            return

        file_path, old_label = self.pfact_file_data[current_row]

        new_label, ok = QInputDialog.getText(
            self,
            "Edit File Label",
            f"Enter new label for:\n{file_path}",
            text=old_label
        )

        if ok and new_label:
            self.pfact_file_data[current_row] = (file_path, new_label)
            self.pfact_files_list.item(current_row).setText(f"{new_label} ({file_path})")

    def _remove_selected_pfact_files(self):
        """Remove selected files from the list."""
        for item in self.pfact_files_list.selectedItems():
            row = self.pfact_files_list.row(item)
            self.pfact_file_data.pop(row)
            self.pfact_files_list.takeItem(row)

    def _clear_all_pfact_files(self):
        """Clear all files from the list."""
        self.pfact_files_list.clear()
        self.pfact_file_data.clear()

    def _run_file_comparison(self):
        """Gathers settings and runs the file-based comparison script."""
        # Validate inputs
        lnp_file = self.file_lnp_true_edit.text().strip()

        if not lnp_file:
            QMessageBox.warning(
                self,
                "Input Required",
                "Please provide a ground truth ln(P) file."
            )
            return

        # Get result files
        if len(self.pfact_file_data) < 1:
            QMessageBox.warning(
                self,
                "Files Required",
                "Please add at least 1 .pfact file to compare."
            )
            return

        # Extract file paths and labels
        files = [path for path, label in self.pfact_file_data]
        labels = [label for path, label in self.pfact_file_data]

        # Build command arguments
        args = ["--lnp_true", lnp_file]
        args.extend(["--pfact_files"] + files)
        args.extend(["--labels"] + labels)

        # Add output prefix
        output_prefix = self.file_output_prefix_edit.text().strip()
        if output_prefix:
            args.extend(["--output", output_prefix])

        # Add exclude_lnp_threshold if checkbox is checked
        if self.file_exclude_threshold_checkbox.isChecked():
            try:
                threshold_value = float(self.file_exclude_threshold_edit.text())
                args.extend(["--exclude_lnp_threshold", str(threshold_value)])
            except ValueError:
                QMessageBox.warning(
                    self,
                    "Invalid Threshold",
                    "Please enter a valid number for the ln(P) exclusion threshold."
                )
                return

        # Run the script
        self.main_window._run_script("compare_pfact_files.py", args)

    # ===================================================================
    # KINETIC CURVES TAB
    # ===================================================================

    def _create_kinetic_curves_tab(self):
        """Creates the Kinetic Curves sub-tab."""
        tab = QWidget()
        layout = QVBoxLayout(tab)

        info_label = QLabel(
            "Plot the predicted D-uptake kinetic curves for all peptides by evaluating\n"
            "the forward model over a dense log-spaced time grid.\n"
            "Unlike the comparison plots, no experimental data is required — only the optimised ln(P) values."
        )
        info_label.setStyleSheet("font-style: italic; padding: 5px;")
        layout.addWidget(info_label)

        # ── Input files ──────────────────────────────────────────────────────
        inputs_group = QGroupBox("Input Files (required)")
        inputs_layout = QFormLayout(inputs_group)

        self.kc_seq_edit = QLineEdit()
        hb_seq = QHBoxLayout()
        hb_seq.addWidget(self.kc_seq_edit)
        hb_seq.addWidget(QPushButton("Browse...", clicked=lambda: self.main_window._browse_file(
            self.kc_seq_edit, "Sequence File (*.seq)")))
        inputs_layout.addRow("Sequence File (.seq):", hb_seq)

        self.kc_ass_edit = QLineEdit()
        hb_ass = QHBoxLayout()
        hb_ass.addWidget(self.kc_ass_edit)
        hb_ass.addWidget(QPushButton("Browse...", clicked=lambda: self.main_window._browse_file(
            self.kc_ass_edit, "Assignments File (*.ass)")))
        inputs_layout.addRow("Assignments File (.ass):", hb_ass)

        layout.addWidget(inputs_group)

        # ── kint parameters ───────────────────────────────────────────────────
        kint_group = QGroupBox("Kint Parameters (must match the exPfact run)")
        kint_layout = QFormLayout(kint_group)

        self.kc_temperature_edit = QLineEdit("293.15")
        self.kc_temperature_edit.setMaximumWidth(90)
        kint_layout.addRow("Temperature (K):", self.kc_temperature_edit)

        self.kc_ph_edit = QLineEdit("7.0")
        self.kc_ph_edit.setMaximumWidth(90)
        self.kc_ph_edit.setToolTip(
            "Used as-is -- no D2O/pD correction applied internally. "
            "If your pH-meter reading needs correction (e.g. pD = pH_read + 0.4), "
            "apply it before entering this value."
        )
        kint_layout.addRow("pH:", self.kc_ph_edit)

        self.kc_kint_ref_combo = QComboBox()
        self.kc_kint_ref_combo.addItems(["PDLA", "3Ala"])
        kint_layout.addRow("Reference model:", self.kc_kint_ref_combo)

        self.kc_res1_edit = QLineEdit("1")
        self.kc_res1_edit.setMaximumWidth(70)
        kint_layout.addRow("First residue number:", self.kc_res1_edit)

        layout.addWidget(kint_group)

        # ── Result folders ────────────────────────────────────────────────────
        pfact_group = QGroupBox("ExPfact Result Folders")
        pfact_layout = QVBoxLayout(pfact_group)

        pfact_info = QLabel(
            "Add ExPfact result folders. The script auto-detects average.pfact / best run\n"
            "and .tau from each folder — no need to specify files individually."
        )
        pfact_info.setStyleSheet("font-style: italic; font-size: 9pt;")
        pfact_layout.addWidget(pfact_info)

        self.kc_folders_list = QListWidget()
        self.kc_folders_list.setMinimumHeight(100)
        self.kc_folder_data = []  # list of (folder_path, label) tuples
        pfact_layout.addWidget(self.kc_folders_list)

        pfact_btns = QHBoxLayout()
        add_folder_btn = QPushButton("Add Folder...")
        add_folder_btn.clicked.connect(self._kc_add_folder)
        edit_folder_btn = QPushButton("Edit Label")
        edit_folder_btn.clicked.connect(self._kc_edit_folder_label)
        remove_folder_btn = QPushButton("Remove Selected")
        remove_folder_btn.clicked.connect(self._kc_remove_folder)
        clear_folders_btn = QPushButton("Clear All")
        clear_folders_btn.clicked.connect(self._kc_clear_folders)
        pfact_btns.addWidget(add_folder_btn)
        pfact_btns.addWidget(edit_folder_btn)
        pfact_btns.addWidget(remove_folder_btn)
        pfact_btns.addWidget(clear_folders_btn)
        pfact_btns.addStretch()
        pfact_layout.addLayout(pfact_btns)

        compare_mode_row = QHBoxLayout()
        self.kc_compare_mode_combo = QComboBox()
        self.kc_compare_mode_combo.addItems(["average", "best", "both"])
        self.kc_compare_mode_combo.setToolTip(
            "average: use average.pfact from each folder\n"
            "best: use the best run (row 0 of all.sp)\n"
            "both: overlay best and average curves from each folder"
        )
        compare_mode_row.addWidget(self.kc_compare_mode_combo)
        compare_mode_row.addStretch()
        compare_mode_form = QFormLayout()
        compare_mode_form.addRow("Use from each folder:", compare_mode_row)
        pfact_layout.addLayout(compare_mode_form)

        layout.addWidget(pfact_group)

        # ── Time grid ─────────────────────────────────────────────────────────
        time_group = QGroupBox("Time Grid")
        time_layout = QFormLayout(time_group)

        time_row = QHBoxLayout()
        self.kc_t_min_edit = QLineEdit("0.001")
        self.kc_t_min_edit.setMaximumWidth(90)
        time_row.addWidget(QLabel("Min:"))
        time_row.addWidget(self.kc_t_min_edit)
        time_row.addWidget(QLabel("Max:"))
        self.kc_t_max_edit = QLineEdit("10000")
        self.kc_t_max_edit.setMaximumWidth(90)
        time_row.addWidget(self.kc_t_max_edit)
        time_row.addWidget(QLabel("Units:"))
        self.kc_t_units_combo = QComboBox()
        self.kc_t_units_combo.addItems(["hr", "min", "sec"])
        self.kc_t_units_combo.setCurrentText("hr")
        time_row.addWidget(self.kc_t_units_combo)
        time_row.addStretch()
        time_layout.addRow("Time range:", time_row)

        self.kc_n_points_edit = QLineEdit("500")
        self.kc_n_points_edit.setMaximumWidth(80)
        time_layout.addRow("Grid points:", self.kc_n_points_edit)

        layout.addWidget(time_group)

        # ── Experimental overlay ──────────────────────────────────────────────
        overlay_group = QGroupBox("Experimental Overlay (optional)")
        overlay_layout = QFormLayout(overlay_group)

        overlay_type_row = QHBoxLayout()
        self.kc_overlay_none_radio   = QRadioButton("None")
        self.kc_overlay_dexp_radio   = QRadioButton("Dexp file (.dexp)")
        self.kc_overlay_dynamx_radio = QRadioButton("DynamX CSV")
        self.kc_overlay_none_radio.setChecked(True)
        overlay_type_row.addWidget(self.kc_overlay_none_radio)
        overlay_type_row.addWidget(self.kc_overlay_dexp_radio)
        overlay_type_row.addWidget(self.kc_overlay_dynamx_radio)
        overlay_type_row.addStretch()
        overlay_layout.addRow("Overlay source:", overlay_type_row)

        # Dexp widget
        self.kc_dexp_widget = QWidget()
        kc_dexp_form = QFormLayout(self.kc_dexp_widget)
        kc_dexp_form.setContentsMargins(0, 0, 0, 0)
        self.kc_dexp_edit = QLineEdit()
        hb_dexp = QHBoxLayout()
        hb_dexp.addWidget(self.kc_dexp_edit)
        hb_dexp.addWidget(QPushButton("Browse...", clicked=lambda: self.main_window._browse_file(
            self.kc_dexp_edit, "Dexp File (*.dexp *.Dexp)")))
        kc_dexp_form.addRow("Dexp file:", hb_dexp)
        self.kc_dexp_widget.setVisible(False)
        overlay_layout.addRow(self.kc_dexp_widget)

        # DynamX widget
        self.kc_dynamx_widget = QWidget()
        kc_dynamx_form = QFormLayout(self.kc_dynamx_widget)
        kc_dynamx_form.setContentsMargins(0, 0, 0, 0)

        self.kc_dynamx_file_edit = QLineEdit()
        hb_dynamx = QHBoxLayout()
        hb_dynamx.addWidget(self.kc_dynamx_file_edit)
        hb_dynamx.addWidget(QPushButton("Browse...", clicked=lambda: self.main_window._browse_file(
            self.kc_dynamx_file_edit, "DynamX Cluster CSV (*.csv)")))
        kc_dynamx_form.addRow("DynamX CSV:", hb_dynamx)

        self.kc_dynamx_state_edit = QLineEdit()
        hb_state = QHBoxLayout()
        hb_state.addWidget(self.kc_dynamx_state_edit)
        detect_btn = QPushButton("Detect States")
        detect_btn.clicked.connect(self._kc_detect_dynamx_states)
        hb_state.addWidget(detect_btn)
        kc_dynamx_form.addRow("State:", hb_state)

        self.kc_dynamx_norm_combo = QComboBox()
        self.kc_dynamx_norm_combo.addItem("3 — Raw Da / no normalization", "3")
        self.kc_dynamx_norm_combo.addItem("1 — Theoretical MaxUptake × D2O%", "1")
        self.kc_dynamx_norm_combo.addItem("2 — Fully deuterated reference", "2")
        kc_dynamx_form.addRow("Norm method:", self.kc_dynamx_norm_combo)

        self.kc_dynamx_time_unit_combo = QComboBox()
        self.kc_dynamx_time_unit_combo.addItems(["min", "sec", "hr"])
        kc_dynamx_form.addRow("Time unit in CSV:", self.kc_dynamx_time_unit_combo)

        self.kc_dynamx_widget.setVisible(False)
        overlay_layout.addRow(self.kc_dynamx_widget)

        self.kc_overlay_none_radio.toggled.connect(self._kc_on_overlay_changed)
        self.kc_overlay_dexp_radio.toggled.connect(self._kc_on_overlay_changed)
        self.kc_overlay_dynamx_radio.toggled.connect(self._kc_on_overlay_changed)

        layout.addWidget(overlay_group)

        # ── Output options ────────────────────────────────────────────────────
        output_group = QGroupBox("Output Options")
        output_layout = QFormLayout(output_group)

        hb_outdir = QHBoxLayout()
        self.kc_output_dir_edit = QLineEdit()
        self.kc_output_dir_edit.setPlaceholderText("Default: current working directory")
        hb_outdir.addWidget(self.kc_output_dir_edit)
        outdir_browse = QPushButton("Browse")
        outdir_browse.clicked.connect(self._kc_browse_output_dir)
        hb_outdir.addWidget(outdir_browse)
        output_layout.addRow("Output directory:", hb_outdir)

        self.kc_output_prefix_edit = QLineEdit("kinetic_curves")
        output_layout.addRow("Output prefix:", self.kc_output_prefix_edit)

        n_term_row = QHBoxLayout()
        self.kc_n_term_edit = QLineEdit("1")
        self.kc_n_term_edit.setMaximumWidth(60)
        n_term_row.addWidget(self.kc_n_term_edit)
        n_term_row.addStretch()
        output_layout.addRow("N-terminal residues to exclude:", n_term_row)

        layout.addWidget(output_group)

        # ── Back-exchange correction ───────────────────────────────────────────
        bx_group = QGroupBox("Back-Exchange Correction (optional)")
        bx_group.setToolTip(
            "Quench conditions used to compute back-exchange rates when a folder\n"
            "contains a .tau file. Tau is auto-detected per folder;\n"
            "leave quench values at defaults (pH 2.5, 273.15 K) if unsure."
        )
        bx_layout = QFormLayout(bx_group)

        quench_row = QHBoxLayout()
        self.kc_quench_ph_edit = QLineEdit("2.5")
        self.kc_quench_ph_edit.setMaximumWidth(70)
        self.kc_quench_ph_label = QLabel("pH:")
        quench_row.addWidget(self.kc_quench_ph_label)
        quench_row.addWidget(self.kc_quench_ph_edit)
        quench_row.addSpacing(16)
        self.kc_quench_temp_edit = QLineEdit("273.15")
        self.kc_quench_temp_edit.setMaximumWidth(80)
        self.kc_quench_temp_label = QLabel("Temp (K):")
        quench_row.addWidget(self.kc_quench_temp_label)
        quench_row.addWidget(self.kc_quench_temp_edit)
        quench_row.addStretch()
        bx_layout.addRow("Quench conditions:", quench_row)

        layout.addWidget(bx_group)

        # ── Plot together ─────────────────────────────────────────────────────
        self.kc_plot_together_checkbox = QCheckBox(
            "Plot all folders together for direct comparison (requires 2+ entries)"
        )
        self.kc_plot_together_checkbox.setToolTip(
            "Overlay all curves on the same subplots instead of producing one PDF per entry."
        )
        layout.addWidget(self.kc_plot_together_checkbox)

        self.kc_raw_checkbox = QCheckBox(
            "Plot absolute D-uptake (Da) instead of fractional 0–1"
        )
        self.kc_raw_checkbox.setToolTip(
            "When checked, the y-axis shows raw deuterium uptake in Daltons.\n"
            "Automatically used when a folder contains a .tau file (bx mode always outputs Da)."
        )
        layout.addWidget(self.kc_raw_checkbox)

        self.kc_show_maxd_checkbox = QCheckBox(
            "Show MaxD line (dashed horizontal line at maximum deuterium uptake per peptide)"
        )
        self.kc_show_maxd_checkbox.setToolTip(
            "Draws a dashed horizontal line at the MaxD value for each peptide.\n"
            "For BX folders: read from bx_pct.csv (empirical). "
            "Without bx_pct.csv but with .tau: computed as Σ exp(-kback·τ). "
            "For non-BX: shows N_exchangeable residues."
        )
        layout.addWidget(self.kc_show_maxd_checkbox)

        self.kc_show_theomax_checkbox = QCheckBox(
            "Show theoretical maximum (dotted line at the exchangeable-amide count per peptide)"
        )
        self.kc_show_theomax_checkbox.setToolTip(
            "Draws a dotted horizontal line at N_ex, the number of exchangeable amides\n"
            "in each peptide, which is the uptake it would show if no label were lost.\n"
            "The gap between this line and the MaxD line is the back-exchange loss.\n"
            "Applies to raw (Da) display only."
        )
        self.kc_show_theomax_checkbox.setEnabled(self.kc_raw_checkbox.isChecked())
        self.kc_raw_checkbox.toggled.connect(self.kc_show_theomax_checkbox.setEnabled)
        self.kc_raw_checkbox.toggled.connect(
            lambda on: None if on else self.kc_show_theomax_checkbox.setChecked(False)
        )
        layout.addWidget(self.kc_show_theomax_checkbox)

        # ── Run button ────────────────────────────────────────────────────────
        run_btn_layout = QHBoxLayout()
        run_btn_layout.addStretch()
        run_btn = QPushButton("Plot Kinetic Curves")
        run_btn.setObjectName("run_button_kinetic_curves")
        run_btn.setMinimumWidth(200)
        run_btn.clicked.connect(self._run_kinetic_curves)
        run_btn_layout.addWidget(run_btn)
        run_btn_layout.addStretch()
        layout.addLayout(run_btn_layout)

        layout.addStretch()
        return tab

    # ── Kinetic Curves helpers ────────────────────────────────────────────────

    def _kc_on_overlay_changed(self):
        self.kc_dexp_widget.setVisible(self.kc_overlay_dexp_radio.isChecked())
        self.kc_dynamx_widget.setVisible(self.kc_overlay_dynamx_radio.isChecked())

    def _kc_browse_output_dir(self):
        from PyQt6.QtWidgets import QFileDialog
        folder = QFileDialog.getExistingDirectory(
            self, "Select Output Directory", settings.results_dir,
            QFileDialog.Option.ShowDirsOnly
        )
        if folder:
            self.kc_output_dir_edit.setText(folder)

    def _kc_build_output_path(self) -> str:
        from pathlib import Path
        prefix = self.kc_output_prefix_edit.text().strip() or "kinetic_curves"
        out_dir = self.kc_output_dir_edit.text().strip()
        if out_dir:
            return str(Path(out_dir) / prefix)
        return prefix

    def _kc_detect_dynamx_states(self):
        from PyQt6.QtWidgets import QInputDialog
        csv_path = self.kc_dynamx_file_edit.text().strip()
        if not csv_path:
            QMessageBox.warning(self, "No File", "Please select a DynamX CSV file first.")
            return
        try:
            import sys as _sys, os as _os
            _here = _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..', 'python')
            if _here not in _sys.path:
                _sys.path.insert(0, _here)
            from read import get_dynamix_states
            states = get_dynamix_states(csv_path)
            if not states:
                QMessageBox.information(self, "No States", "No states found in the file.")
                return
            state, ok = QInputDialog.getItem(self, "Select State", "State:", states, 0, False)
            if ok and state:
                self.kc_dynamx_state_edit.setText(state)
        except Exception as e:
            QMessageBox.critical(self, "Error", f"Could not read DynamX file:\n{e}")

    def _kc_add_folder(self):
        from PyQt6.QtWidgets import QFileDialog, QInputDialog
        from pathlib import Path
        folder = QFileDialog.getExistingDirectory(
            self, "Select ExPfact Result Folder", settings.results_dir,
            QFileDialog.Option.ShowDirsOnly
        )
        if not folder:
            return
        if any(p == folder for p, _ in self.kc_folder_data):
            QMessageBox.information(self, "Already Added", "This folder is already in the list.")
            return
        label, ok = QInputDialog.getText(
            self, "Set Label",
            "Enter a label for this folder (used in plot titles):",
            text=Path(folder).name
        )
        if ok and label:
            self.kc_folder_data.append((folder, label))
            self.kc_folders_list.addItem(f"{label}  ({folder})")

    def _kc_edit_folder_label(self):
        from PyQt6.QtWidgets import QInputDialog
        row = self.kc_folders_list.currentRow()
        if row < 0:
            QMessageBox.warning(self, "No Selection", "Please select a folder to edit.")
            return
        path, old_label = self.kc_folder_data[row]
        new_label, ok = QInputDialog.getText(
            self, "Edit Label", f"New label for:\n{path}", text=old_label
        )
        if ok and new_label:
            self.kc_folder_data[row] = (path, new_label)
            self.kc_folders_list.item(row).setText(f"{new_label}  ({path})")

    def _kc_remove_folder(self):
        for item in self.kc_folders_list.selectedItems():
            row = self.kc_folders_list.row(item)
            self.kc_folder_data.pop(row)
            self.kc_folders_list.takeItem(row)

    def _kc_clear_folders(self):
        self.kc_folders_list.clear()
        self.kc_folder_data.clear()

    def _run_kinetic_curves(self):
        """Validate inputs and launch plot_kinetic_curves.py."""
        seq_file = self.kc_seq_edit.text().strip()
        ass_file = self.kc_ass_edit.text().strip()

        if not seq_file or not ass_file:
            QMessageBox.warning(self, "Input Required",
                                "Please provide both a sequence file and an assignments file.")
            return

        try:
            temperature = float(self.kc_temperature_edit.text())
            ph          = float(self.kc_ph_edit.text())
            res1        = int(self.kc_res1_edit.text())
        except ValueError:
            QMessageBox.warning(self, "Invalid Parameters",
                                "Temperature, pH, and first residue number must be valid numbers.")
            return

        if not self.kc_folder_data:
            QMessageBox.warning(self, "Input Required",
                                "Please add at least one ExPfact result folder.")
            return

        # Validate time grid
        try:
            t_min = float(self.kc_t_min_edit.text())
            t_max = float(self.kc_t_max_edit.text())
            if t_min <= 0 or t_max <= t_min:
                raise ValueError
        except ValueError:
            QMessageBox.warning(self, "Invalid Time Range",
                                "t_min must be > 0 and t_max must be > t_min.")
            return

        try:
            n_points = int(self.kc_n_points_edit.text())
            if n_points < 10:
                raise ValueError
        except ValueError:
            QMessageBox.warning(self, "Invalid Grid Points",
                                "Grid points must be an integer >= 10.")
            return

        try:
            n_term = int(self.kc_n_term_edit.text())
        except ValueError:
            QMessageBox.warning(self, "Invalid Value",
                                "N-terminal exclude must be an integer.")
            return

        try:
            quench_ph   = float(self.kc_quench_ph_edit.text())
            quench_temp = float(self.kc_quench_temp_edit.text())
        except ValueError:
            QMessageBox.warning(self, "Invalid Value",
                                "Quench pH and temperature must be numbers.")
            return

        folder_paths  = [p for p, _ in self.kc_folder_data]
        folder_labels = [l for _, l in self.kc_folder_data]

        args = [
            "--folders"]         + folder_paths + [
            "--folder_labels"]   + folder_labels + [
            "--compare_mode",      self.kc_compare_mode_combo.currentText(),
            "--seq",               seq_file,
            "--assignments",       ass_file,
            "--temperature",       str(temperature),
            "--pH",                str(ph),
            "--kint_reference",    self.kc_kint_ref_combo.currentText(),
            "--res1",              str(res1),
            "--t_min",             str(t_min),
            "--t_max",             str(t_max),
            "--t_units",           self.kc_t_units_combo.currentText(),
            "--n_points",          str(n_points),
            "--n_term_exclude",    str(n_term),
            "--output",            self._kc_build_output_path(),
            "--quench_ph",         str(quench_ph),
            "--quench_temp",       str(quench_temp),
        ]

        if self.kc_plot_together_checkbox.isChecked():
            args.append("--plot_together")

        if self.kc_raw_checkbox.isChecked():
            args.append("--raw")

        if self.kc_show_maxd_checkbox.isChecked():
            args.append("--show_maxd")

        if self.kc_show_theomax_checkbox.isChecked():
            args.append("--show_theoretical_max")

        if self.kc_overlay_dexp_radio.isChecked():
            dexp_path = self.kc_dexp_edit.text().strip()
            if not dexp_path:
                QMessageBox.warning(self, "Input Required",
                                    "Please select a Dexp file for the overlay.")
                return
            args += ["--dexp", dexp_path]

        elif self.kc_overlay_dynamx_radio.isChecked():
            dynamx_path = self.kc_dynamx_file_edit.text().strip()
            state       = self.kc_dynamx_state_edit.text().strip()
            if not dynamx_path or not state:
                QMessageBox.warning(self, "Input Required",
                                    "Please select a DynamX CSV file and enter a state name.")
                return
            norm = self.kc_dynamx_norm_combo.itemData(self.kc_dynamx_norm_combo.currentIndex())
            args += [
                "--dynamx",          dynamx_path,
                "--state",           state,
                "--norm_method",     norm,
                "--dynamx_time_unit", self.kc_dynamx_time_unit_combo.currentText(),
            ]

        self.main_window._run_script("plot_kinetic_curves.py", args)

    # ===================================================================
    # DIGESTION ANALYSIS TAB
    # ===================================================================

    def _create_digestion_analysis_tab(self):
        """Creates the Digestion Analysis sub-tab."""
        tab = QWidget()
        layout = QVBoxLayout(tab)

        input_group = QGroupBox("Input Files")
        input_layout = QVBoxLayout(input_group)
        seq_form = QFormLayout()
        self.analysis_seq_edit = QLineEdit()
        hb_seq = QHBoxLayout()
        hb_seq.addWidget(self.analysis_seq_edit)
        hb_seq.addWidget(QPushButton("Browse...", clicked=lambda: self.main_window._browse_file(
            self.analysis_seq_edit, "Protein Sequence File")))
        seq_form.addRow("Protein Sequence File:", hb_seq)
        input_layout.addLayout(seq_form)

        input_layout.addWidget(QLabel("Peptide Assignment Files for Comparison:"))
        self.analysis_peptide_list = QListWidget()
        self.analysis_peptide_list.setMinimumHeight(80)
        input_layout.addWidget(self.analysis_peptide_list)
        list_buttons_layout = QHBoxLayout()
        add_button = QPushButton("Add...")
        add_button.clicked.connect(lambda: self.main_window._browse_multiple_files(
            self.analysis_peptide_list, "Select Peptide Files"))
        remove_button = QPushButton("Remove Selected")
        remove_button.clicked.connect(lambda: [self.analysis_peptide_list.takeItem(
            self.analysis_peptide_list.row(item)) for item in self.analysis_peptide_list.selectedItems()])
        clear_all_button = QPushButton("Clear All")
        clear_all_button.clicked.connect(self._clear_digestion_inputs)
        list_buttons_layout.addWidget(add_button)
        list_buttons_layout.addWidget(remove_button)
        list_buttons_layout.addWidget(clear_all_button)
        list_buttons_layout.addStretch()
        input_layout.addLayout(list_buttons_layout)

        state_form = QFormLayout()
        self.digestion_state_edit = QLineEdit()
        self.digestion_state_edit.setPlaceholderText("Auto-detected if the file has a single state")
        state_form.addRow("State (for DynamX CSV files):", self.digestion_state_edit)
        input_layout.addLayout(state_form)

        layout.addWidget(input_group)

        run_options_layout = QHBoxLayout()
        self.digestion_plot_together_checkbox = QCheckBox("Plot datasets together in Single View")
        self.digestion_plot_together_checkbox.setChecked(False)

        # Legend position control
        legend_pos_label = QLabel("Legend Position:")
        self.legend_position_combo = QComboBox()
        self.legend_position_combo.addItems([
            "best", "upper right", "upper left", "lower left", "lower right",
            "right", "center left", "center right", "lower center", "upper center", "center"
        ])
        self.legend_position_combo.setCurrentText("best")
        self.legend_position_combo.currentTextChanged.connect(
            lambda: self._update_digestion_plots(self.last_digestion_data) if self.last_digestion_data else None
        )

        run_button = QPushButton("Run Digestion Analysis")
        run_button.setObjectName("run_button_digestion")
        run_button.clicked.connect(self._run_digestion_analysis)
        run_options_layout.addWidget(self.digestion_plot_together_checkbox)
        run_options_layout.addWidget(legend_pos_label)
        run_options_layout.addWidget(self.legend_position_combo)
        run_options_layout.addStretch()
        run_options_layout.addWidget(run_button)
        layout.addLayout(run_options_layout)

        plot_group = QGroupBox("Analysis Plots")
        plot_layout = QVBoxLayout(plot_group)
        view_mode_layout = QHBoxLayout()
        self.single_view_radio = QRadioButton("Single Plot View (Flipper)")
        self.single_view_radio.setChecked(True)
        self.grid_view_radio = QRadioButton("Grid View")
        view_mode_layout.addWidget(self.single_view_radio)
        view_mode_layout.addWidget(self.grid_view_radio)
        plot_layout.addLayout(view_mode_layout)

        self.view_stack = QStackedWidget()
        plot_layout.addWidget(self.view_stack)

        single_view_widget = QWidget()
        single_view_layout = QVBoxLayout(single_view_widget)
        self.analysis_plot_stack = QStackedWidget()
        self.analysis_plot_titles = []
        nav_layout = QHBoxLayout()
        prev_button = QPushButton("< Previous")
        self.analysis_plot_title_label = QLabel("Run analysis to see plots")
        self.analysis_plot_title_label.setAlignment(Qt.AlignmentFlag.AlignCenter)
        next_button = QPushButton("Next >")

        # Add toggle button for statistics visibility
        self.toggle_stats_button = QPushButton("Show Statistics ▼")
        self.toggle_stats_button.setVisible(False)  # Hidden by default until stats are available
        self.toggle_stats_button.clicked.connect(self._toggle_statistics_visibility)

        # Add detach plot button
        self.detach_plot_button = QPushButton("Detach Plot 🗗")
        self.detach_plot_button.setToolTip("Open current plot in a separate window for better visualization")
        self.detach_plot_button.setVisible(False)  # Hidden until plots are available
        self.detach_plot_button.clicked.connect(self._detach_current_plot)

        prev_button.clicked.connect(lambda: self._cycle_analysis_plot(-1))
        next_button.clicked.connect(lambda: self._cycle_analysis_plot(1))
        nav_layout.addWidget(prev_button)
        nav_layout.addWidget(self.analysis_plot_title_label, 1)
        nav_layout.addWidget(self.toggle_stats_button)
        nav_layout.addWidget(self.detach_plot_button)
        nav_layout.addWidget(next_button)
        single_view_layout.addLayout(nav_layout)
        single_view_layout.addWidget(self.analysis_plot_stack, 1)

        # Add statistics text area below plots
        stats_container_layout = QHBoxLayout()
        self.analysis_stats_text = QTextEdit()
        self.analysis_stats_text.setReadOnly(True)
        self.analysis_stats_text.setMaximumHeight(150)
        self.analysis_stats_text.setVisible(False)  # Hidden by default
        stats_container_layout.addWidget(self.analysis_stats_text)

        # Add Save Statistics button
        self.save_stats_button = QPushButton("💾 Save Statistics")
        self.save_stats_button.setMaximumWidth(150)
        self.save_stats_button.setMaximumHeight(150)
        self.save_stats_button.setVisible(False)  # Hidden by default
        self.save_stats_button.clicked.connect(self._save_statistics)
        stats_container_layout.addWidget(self.save_stats_button)

        single_view_layout.addLayout(stats_container_layout)

        self.view_stack.addWidget(single_view_widget)

        grid_view_widget = QWidget()
        self.analysis_grid_layout = QGridLayout(grid_view_widget)
        self.view_stack.addWidget(grid_view_widget)
        self.single_view_radio.toggled.connect(self._toggle_analysis_view_mode)
        self.digestion_plot_together_checkbox.toggled.connect(
            lambda: self._update_digestion_plots(self.last_digestion_data))

        layout.addWidget(plot_group, 1)
        return tab

    def _run_digestion_analysis(self):
        """Execute the digestion analysis script."""
        seq_file = self.analysis_seq_edit.text()
        if not seq_file:
            QMessageBox.warning(self, "Input Error", "A protein sequence file is required.")
            return
        peptide_files = [self.analysis_peptide_list.item(i).text()
                        for i in range(self.analysis_peptide_list.count())]
        if not peptide_files:
            QMessageBox.warning(self, "Input Error", "At least one peptide assignment file is required.")
            return
        args = ["--sequence", seq_file, "--peptides"] + peptide_files
        state = self.digestion_state_edit.text().strip()
        if state:
            args.extend(["--state", state])
        self.main_window._run_script("analyze_digestion.py", args)

    def _clear_digestion_inputs(self):
        """Clear all input fields in the Digestion Analysis tab."""
        self.analysis_seq_edit.clear()
        self.analysis_peptide_list.clear()
        self.digestion_state_edit.clear()

    # --- Digestion Analysis Plotting ---
    def _create_plot_page(self, canvas):
        """Creates a widget page containing a matplotlib canvas with toolbar."""
        page = QWidget()
        layout = QVBoxLayout(page)
        toolbar = NavigationToolbar(canvas, page)
        layout.addWidget(toolbar)
        layout.addWidget(canvas)
        return page

    def _toggle_analysis_view_mode(self, checked):
        """Switch between single plot view and grid view."""
        if self.single_view_radio.isChecked():
            self.view_stack.setCurrentIndex(0)
        else:
            self.view_stack.setCurrentIndex(1)

    def _update_digestion_plots(self, data):
        """Update all digestion analysis plots based on received data."""
        if data is None:
            return
        self.last_digestion_data = data

        # Save the current plot index before clearing
        current_index = self.analysis_plot_stack.currentIndex() if self.analysis_plot_stack.count() > 0 else 0

        while self.analysis_plot_stack.count() > 0:
            widget = self.analysis_plot_stack.widget(0)
            self.analysis_plot_stack.removeWidget(widget)
            widget.deleteLater()
        while self.analysis_grid_layout.count() > 0:
            item = self.analysis_grid_layout.takeAt(0)
            if item and item.widget():
                item.widget().deleteLater()

        self.analysis_plot_titles = []
        file_keys = [k for k in data.keys() if k not in ["protein_sequence_length", "protein_sequence", "error"]]
        if not file_keys:
            return
        seq_len = data["protein_sequence_length"]

        plot_functions = [self._plot_coverage_map, self._plot_redundancy,
                         self._plot_length_distribution, self._plot_cleavage_preferences]
        plot_titles_base = ["Coverage Map", "Redundancy Plot",
                           "Peptide Length Distribution", "Cleavage Site Preferences"]

        # Store plot generation info for creating both single and grid views
        plots_to_create = []

        if self.digestion_plot_together_checkbox.isChecked() or len(file_keys) == 1:
            self.analysis_plot_titles = plot_titles_base
            for i, func in enumerate(plot_functions):
                args = (data, file_keys, seq_len) if i < 2 else (data, file_keys)
                plots_to_create.append((func, args))
        else:
            for base_title, func in zip(plot_titles_base, plot_functions):
                for key in file_keys:
                    args = (data, [key], seq_len) if func in [self._plot_coverage_map,
                           self._plot_redundancy] else (data, [key])
                    plots_to_create.append((func, args))
                    self.analysis_plot_titles.append(f"{base_title} - {os.path.basename(key)}")

        # Create plots for single view (stack)
        for func, args in plots_to_create:
            canvas = MplCanvas()
            func(canvas.axes, *args)
            canvas.fig.tight_layout()
            self.analysis_plot_stack.addWidget(self._create_plot_page(canvas))

        # Create separate plots for grid view
        num_plots = len(plots_to_create)
        if num_plots > 0:
            cols = 2
            rows = (num_plots + cols - 1) // cols
            for i, (func, args) in enumerate(plots_to_create):
                grid_canvas = MplCanvas()
                func(grid_canvas.axes, *args)
                grid_canvas.fig.tight_layout()
                grid_page = self._create_plot_page(grid_canvas)
                self.analysis_grid_layout.addWidget(grid_page, i // cols, i % cols)

        self.analysis_plot_stack.setCurrentIndex(min(current_index, self.analysis_plot_stack.count() - 1))
        self._update_analysis_nav_ui()

    def _cycle_analysis_plot(self, direction):
        """Navigate between plots in single view mode."""
        if not self.analysis_plot_stack.count():
            return
        current_index = self.analysis_plot_stack.currentIndex()
        new_index = (current_index + direction) % self.analysis_plot_stack.count()
        self.analysis_plot_stack.setCurrentIndex(new_index)
        self._update_analysis_nav_ui()

    def _update_analysis_nav_ui(self):
        """Update the navigation label showing current plot info."""
        index = self.analysis_plot_stack.currentIndex()
        if index < len(self.analysis_plot_titles):
            self.analysis_plot_title_label.setText(
                f"Plot {index + 1} of {len(self.analysis_plot_titles)}: {self.analysis_plot_titles[index]}")
            # Update statistics text area visibility and content
            self._update_statistics_display(index)
            # Show detach button when plots are available
            self.detach_plot_button.setVisible(True)
        else:
            self.detach_plot_button.setVisible(False)

    def _get_current_plot_context(self):
        """
        Extract the current plot context (function, arguments, and title).

        Returns:
        --------
        tuple or None
            A tuple of (plot_function, plot_args, plot_title) if successful,
            or None if the context cannot be determined.
        """
        if not self.last_digestion_data or self.analysis_plot_stack.count() == 0:
            return None

        current_index = self.analysis_plot_stack.currentIndex()
        if current_index >= len(self.analysis_plot_titles):
            return None

        plot_title = self.analysis_plot_titles[current_index]
        file_keys = [k for k in self.last_digestion_data.keys()
                     if k not in ["protein_sequence_length", "protein_sequence", "error"]]
        seq_len = self.last_digestion_data["protein_sequence_length"]

        # Helper function to get file keys based on plot mode
        def get_file_keys_for_plot(title_prefix):
            """Get file keys based on whether plots are together or separate."""
            if self.digestion_plot_together_checkbox.isChecked() or len(file_keys) == 1:
                return file_keys
            else:
                filename = plot_title.replace(title_prefix, "")
                return [k for k in file_keys if os.path.basename(k) == filename]

        # Determine which plot function and arguments to use based on the title
        if "Coverage Map" in plot_title:
            matching_keys = get_file_keys_for_plot("Coverage Map - ")
            plot_args = (self.last_digestion_data, matching_keys, seq_len)
            plot_function = self._plot_coverage_map

        elif "Redundancy" in plot_title:
            matching_keys = get_file_keys_for_plot("Redundancy Plot - ")
            plot_args = (self.last_digestion_data, matching_keys, seq_len)
            plot_function = self._plot_redundancy

        elif "Peptide Length Distribution" in plot_title:
            matching_keys = get_file_keys_for_plot("Peptide Length Distribution - ")
            plot_args = (self.last_digestion_data, matching_keys)
            plot_function = self._plot_length_distribution

        elif "Cleavage Site Preferences" in plot_title:
            matching_keys = get_file_keys_for_plot("Cleavage Site Preferences (P1 Position) - ")
            plot_args = (self.last_digestion_data, matching_keys)
            plot_function = self._plot_cleavage_preferences

        else:
            return None

        return plot_function, plot_args, plot_title

    def _detach_current_plot(self):
        """Open the current plot in a separate detached window."""
        plot_context = self._get_current_plot_context()

        if plot_context is None:
            QMessageBox.warning(self, "Error", "Could not determine plot type for detaching.")
            return

        plot_function, plot_args, plot_title = plot_context

        # Create and show the detached window
        detached_window = DetachedPlotWindow(plot_function, plot_args, plot_title, parent=self)
        detached_window.exec()

    def _toggle_statistics_visibility(self):
        """Toggle the visibility of the statistics panel."""
        # Toggle the preference state
        self.stats_hidden = not self.stats_hidden

        # Update visibility based on preference
        self.analysis_stats_text.setVisible(not self.stats_hidden)
        self.save_stats_button.setVisible(not self.stats_hidden)

        # Update button text
        if self.stats_hidden:
            self.toggle_stats_button.setText("Show Statistics ▼")
        else:
            self.toggle_stats_button.setText("Hide Statistics ▲")

    def _update_statistics_display(self, plot_index):
        """Update statistics text area based on current plot."""
        if not self.last_digestion_data or plot_index >= len(self.analysis_plot_titles):
            self.analysis_stats_text.setVisible(False)
            self.save_stats_button.setVisible(False)
            self.toggle_stats_button.setVisible(False)
            return

        title = self.analysis_plot_titles[plot_index]
        stats_available = False

        # Generate statistics based on plot type
        if "Coverage Map" in title:
            stats_html = self._generate_coverage_statistics()
            self.analysis_stats_text.setHtml(stats_html)
            stats_available = True
        elif "Redundancy" in title:
            stats_html = self._generate_redundancy_statistics()
            self.analysis_stats_text.setHtml(stats_html)
            stats_available = True

        # Update visibility based on whether stats are available
        self.toggle_stats_button.setVisible(stats_available)
        if stats_available:
            # Respect user's preference for visibility
            is_visible = not self.stats_hidden
            self.analysis_stats_text.setVisible(is_visible)
            self.save_stats_button.setVisible(is_visible)
            # Update button text based on current state
            self.toggle_stats_button.setText("Hide Statistics ▲" if is_visible else "Show Statistics ▼")
        else:
            self.analysis_stats_text.setVisible(False)
            self.save_stats_button.setVisible(False)

    def _save_statistics(self):
        """Save the current statistics to a text file."""
        from PyQt6.QtWidgets import QFileDialog
        import datetime

        # Get plain text from the HTML content
        plain_text = self.analysis_stats_text.toPlainText()

        if not plain_text.strip():
            QMessageBox.warning(self, "No Data", "No statistics to save.")
            return

        # Generate default filename with timestamp
        timestamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
        current_index = self.analysis_plot_stack.currentIndex()
        plot_type = "coverage" if "Coverage" in self.analysis_plot_titles[current_index] else "redundancy"
        default_filename = f"digestion_stats_{plot_type}_{timestamp}.txt"

        # Open file dialog
        file_path, _ = QFileDialog.getSaveFileName(
            self,
            "Save Statistics",
            default_filename,
            "Text Files (*.txt);;All Files (*)"
        )

        if file_path:
            try:
                with open(file_path, 'w', encoding='utf-8') as f:
                    # Write header
                    f.write("=" * 70 + "\n")
                    f.write("ExPfact Suite - Digestion Analysis Statistics\n")
                    f.write(f"Generated: {datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
                    f.write("=" * 70 + "\n\n")
                    # Write statistics
                    f.write(plain_text)
                    f.write("\n\n" + "=" * 70 + "\n")

                QMessageBox.information(self, "Success", f"Statistics saved to:\n{file_path}")
            except Exception as e:
                QMessageBox.critical(self, "Error", f"Failed to save statistics:\n{str(e)}")

    def _generate_coverage_statistics(self):
        """Generate HTML formatted coverage statistics."""
        data = self.last_digestion_data
        file_keys = [k for k in data.keys() if k not in ["protein_sequence_length", "protein_sequence", "error"]]
        seq_len = data["protein_sequence_length"]
        sequence = data.get("protein_sequence", "")

        html = "<div style='font-family: monospace; font-size: 10pt;'>"
        html += "<h3 style='color: #2e5090;'>Coverage Statistics</h3>"
        html += "<hr style='border: 1px solid #999;'>"

        for key in file_keys:
            # Calculate coverage
            coverage = np.zeros(seq_len, dtype=bool)
            for start, end in data[key]["coverage_data"]:
                if 1 <= start <= end <= seq_len:
                    coverage[start-1:end] = True

            covered_count = np.sum(coverage)
            coverage_percent = (covered_count / seq_len) * 100 if seq_len > 0 else 0

            # Find uncovered positions
            uncovered_positions = [i+1 for i in range(seq_len) if not coverage[i]]
            uncovered_with_aa = [f"{pos}({sequence[pos-1]})" for pos in uncovered_positions[:20]] if sequence else [str(pos) for pos in uncovered_positions[:20]]

            file_label = os.path.basename(key)
            html += f"<p><strong style='color: #2e5090;'>{file_label}:</strong></p>"
            html += f"<p style='color: #28a745; margin-left: 20px;'>✓ Coverage: {coverage_percent:.1f}% ({covered_count}/{seq_len} positions)</p>"

            if uncovered_positions:
                uncovered_str = ", ".join(uncovered_with_aa)
                if len(uncovered_positions) > 20:
                    uncovered_str += f" ... and {len(uncovered_positions) - 20} more"
                html += f"<p style='color: #dc3545; margin-left: 20px;'>✗ Uncovered ({len(uncovered_positions)}): {uncovered_str}</p>"
            else:
                html += f"<p style='color: #28a745; margin-left: 20px;'>✓ All positions covered!</p>"

        html += "</div>"
        return html

    def _generate_redundancy_statistics(self):
        """Generate HTML formatted redundancy statistics."""
        data = self.last_digestion_data
        file_keys = [k for k in data.keys() if k not in ["protein_sequence_length", "protein_sequence", "error"]]

        html = "<div style='font-family: monospace; font-size: 10pt;'>"
        html += "<h3 style='color: #2e5090;'>Redundancy Statistics</h3>"
        html += "<hr style='border: 1px solid #999;'>"

        for key in file_keys:
            redundancy_array = np.array(data[key]["redundancy_data"])

            # Calculate average (only for covered positions)
            covered_positions = redundancy_array > 0
            if np.any(covered_positions):
                avg_redundancy = np.mean(redundancy_array[covered_positions])
            else:
                avg_redundancy = 0

            # Find max redundancy and positions
            max_redundancy = np.max(redundancy_array)
            max_positions = [i+1 for i in range(len(redundancy_array)) if redundancy_array[i] == max_redundancy]

            # Find min redundancy (excluding zeros) and positions
            nonzero_redundancy = redundancy_array[covered_positions]
            if len(nonzero_redundancy) > 0:
                min_redundancy = np.min(nonzero_redundancy)
                min_positions = [i+1 for i in range(len(redundancy_array))
                               if redundancy_array[i] == min_redundancy and redundancy_array[i] > 0]
            else:
                min_redundancy = 0
                min_positions = []

            file_label = os.path.basename(key)
            html += f"<p><strong style='color: #2e5090;'>{file_label}:</strong></p>"
            html += f"<p style='color: #007bff; margin-left: 20px;'>◆ Average Redundancy: {avg_redundancy:.2f}</p>"

            # Format max positions (limit to first 15)
            max_pos_str = ", ".join(map(str, max_positions[:15]))
            if len(max_positions) > 15:
                max_pos_str += f" ... and {len(max_positions) - 15} more"
            html += f"<p style='color: #28a745; margin-left: 20px;'>▲ Max Redundancy: {max_redundancy} at positions: {max_pos_str}</p>"

            # Format min positions (limit to first 15)
            if min_positions:
                min_pos_str = ", ".join(map(str, min_positions[:15]))
                if len(min_positions) > 15:
                    min_pos_str += f" ... and {len(min_positions) - 15} more"
                html += f"<p style='color: #fd7e14; margin-left: 20px;'>▼ Min Redundancy: {min_redundancy} at positions: {min_pos_str}</p>"

        html += "</div>"
        return html

    def _plot_coverage_map(self, ax, data, file_keys, seq_len):
        """Plot peptide coverage map."""
        colors = plt.colormaps.get_cmap('viridis')(np.linspace(0, 1, len(file_keys)))
        all_handles = [Patch(color=colors[i], label=os.path.basename(key)) for i, key in enumerate(file_keys)]
        all_peptide_lists = [data[key]["coverage_data"] for key in file_keys]
        max_len = max(len(p) for p in all_peptide_lists) if all_peptide_lists else 0
        y_pos, tick_positions, tick_labels = 0, [], []
        for i in range(max_len):
            group_start_y = y_pos
            for j, p_list in enumerate(all_peptide_lists):
                if i < len(p_list):
                    start, end = p_list[i]
                    ax.hlines(y=y_pos, xmin=start, xmax=end, color=colors[j], lw=4)
                    y_pos += 1
            if y_pos > group_start_y:
                tick_positions.append(group_start_y + (y_pos - group_start_y - 1) / 2)
                tick_labels.append(str(i + 1))
            if y_pos > 0 and len(all_peptide_lists) > 1:
                ax.axhline(y=y_pos - 0.5, color='grey', linestyle=':', alpha=0.5)
        ax.set_title("Peptide Coverage Map")
        ax.set_xlabel("Amino Acid Position")
        ax.set_ylabel("Peptide Index")
        ax.set_xlim(0, seq_len + 1)
        ax.set_ylim(-1, y_pos)
        ax.set_yticks(tick_positions)
        ax.set_yticklabels(tick_labels)
        ax.xaxis.set_major_locator(MaxNLocator(integer=True))
        legend_pos = self.legend_position_combo.currentText()
        ax.legend(handles=all_handles, loc=legend_pos)
        ax.grid(axis='x', linestyle='--', alpha=0.7)

    def _plot_redundancy(self, ax, data, file_keys, seq_len):
        """Plot residue redundancy (coverage count)."""
        colors = plt.colormaps.get_cmap('viridis')(np.linspace(0, 1, len(file_keys)))
        x_axis = np.arange(1, seq_len + 1)
        for i, key in enumerate(file_keys):
            ax.plot(x_axis, data[key]["redundancy_data"], label=os.path.basename(key), color=colors[i])
        ax.set_title("Residue Redundancy")
        ax.set_xlabel("Amino Acid Position")
        ax.set_ylabel("Redundancy (Coverage Count)")
        ax.set_xlim(0, seq_len + 1)
        ax.xaxis.set_major_locator(MaxNLocator(integer=True))
        ax.yaxis.set_major_locator(MaxNLocator(integer=True))
        legend_pos = self.legend_position_combo.currentText()
        ax.legend(loc=legend_pos)
        ax.grid(True, linestyle='--', alpha=0.7)

    def _plot_length_distribution(self, ax, data, file_keys):
        """Plot peptide length distribution."""
        colors = plt.colormaps.get_cmap('viridis')(np.linspace(0, 1, len(file_keys)))
        labels = list(data[file_keys[0]]["length_distribution"].keys())
        x = np.arange(len(labels))
        num_files = len(file_keys)
        width = 0.8 / (num_files if num_files > 0 else 1)
        for i, key in enumerate(file_keys):
            counts = list(data[key]["length_distribution"].values())
            offset = width * i
            ax.bar(x + offset - (width * (num_files -1) / 2), counts, width,
                  label=os.path.basename(key), color=colors[i])
        ax.set_title("Peptide Length Distribution")
        ax.set_xlabel("Peptide Length (Amino Acids)")
        ax.set_ylabel("Number of Peptides")
        ax.set_xticks(x)
        ax.set_xticklabels(labels)
        ax.yaxis.set_major_locator(MaxNLocator(integer=True))
        legend_pos = self.legend_position_combo.currentText()
        ax.legend(loc=legend_pos)

    def _plot_cleavage_preferences(self, ax, data, file_keys):
        """Plot cleavage site preferences (P1 position)."""
        colors = plt.colormaps.get_cmap('viridis')(np.linspace(0, 1, len(file_keys)))
        aa_labels = sorted(data[file_keys[0]]["cleavage_preferences"].keys())
        x = np.arange(len(aa_labels))
        num_files = len(file_keys)
        width = 0.8 / (num_files if num_files > 0 else 1)
        for i, key in enumerate(file_keys):
            counts = [data[key]["cleavage_counts"].get(aa, 0) for aa in aa_labels]
            offset = width * i
            rects = ax.bar(x + offset - (width * (num_files - 1) / 2), counts, width,
                          label=os.path.basename(key), color=colors[i])
            ax.bar_label(rects, labels=[f'{c}' for c in counts], padding=3, fontsize=8)
        ax.set_title("Cleavage Site Preferences (P1 Position)")
        ax.set_xlabel("P1 Amino Acid")
        ax.set_ylabel("Cleavage Count")
        ax.set_xticks(x)
        ax.set_xticklabels(aa_labels)
        ax.yaxis.set_major_locator(MaxNLocator(integer=True))
        legend_pos = self.legend_position_combo.currentText()
        ax.legend(loc=legend_pos)
        if ax.get_ylim()[1] > 0:
            ax.set_ylim(top=ax.get_ylim()[1] * 1.15)
