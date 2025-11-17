"""
ExPfact Suite GUI - Utilities Tab

This module defines the user interface for the 'Utilities' tab.
This tab is a container for various helper scripts and analysis tools,
organized into a nested QTabWidget. Tools include DynamX file processing,
cross-validation, descriptive statistics, clustering, dataset generation,
and a comprehensive digestion analysis tool with multiple plot outputs.
"""
import os
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from PyQt6.QtWidgets import (
    QWidget, QVBoxLayout, QHBoxLayout, QFormLayout, QLabel, QLineEdit,
    QPushButton, QFileDialog, QSpinBox, QDoubleSpinBox, QCheckBox, QComboBox,
    QMessageBox, QGroupBox, QRadioButton, QListWidget, QStackedWidget,
    QGridLayout, QTabWidget
)
from PyQt6.QtCore import Qt

from widgets.mpl_canvas import MplCanvas
from matplotlib.backends.backend_qtagg import NavigationToolbar2QT as NavigationToolbar

class UtilitiesTab(QWidget):
    """
    A QWidget that contains a QTabWidget for various utility functions.
    """
    def __init__(self, main_window):
        super().__init__()
        self.main_window = main_window
        self.last_digestion_data = None
        self._setup_ui()
        self.main_window.processFinishedWithJson.connect(self._handle_json_output)

    def _setup_ui(self):
        """Initializes and lays out the UI components for this tab."""
        main_layout = QVBoxLayout(self)
        util_tab_widget = QTabWidget(self)

        util_tab_widget.addTab(self._create_dnyx_tab(), "Process DynamX")
        util_tab_widget.addTab(self._create_cv_tab(), "Cross Validation")
        util_tab_widget.addTab(self._create_desc_stats_tab(), "Descriptive Statistics")
        util_tab_widget.addTab(self._create_clustering_tab(), "Clustering")
        util_tab_widget.addTab(self._create_generate_tab(), "Generate Dataset")
        util_tab_widget.addTab(self._create_digestion_analysis_tab(), "Digestion Analysis")

        main_layout.addWidget(util_tab_widget)

    def _handle_json_output(self, data):
        """
        Routes incoming JSON data to the appropriate handler based on the
        currently active utility tab.
        """
        # Only the digestion analysis tab produces JSON for plotting currently.
        if "coverage_data" in next(iter(data.values()), {}):
             self._update_digestion_plots(data)

    # --- Public Methods for Cross-Tab Communication ---
    def update_desc_stats_prefix(self, text):
        """Slot to update the results prefix in the Descriptive Statistics tab."""
        if hasattr(self, 'desc_stats_res_edit'):
            self.desc_stats_res_edit.setText(text)

    # --- Sub-Tab Creation Methods ---
    def _create_dnyx_tab(self):
        tab = QWidget()
        layout = QVBoxLayout(tab)
        form = QFormLayout()
        self.dnyx_csv_edit = QLineEdit()
        hb_csv = QHBoxLayout()
        hb_csv.addWidget(self.dnyx_csv_edit)
        hb_csv.addWidget(QPushButton("Browse...", clicked=lambda: self.main_window._browse_file(self.dnyx_csv_edit, "DynamX CSV File")))
        form.addRow("DynamX .csv File:", hb_csv)

        self.dnyx_norm_method_combo = QComboBox()
        self.dnyx_norm_method_combo.addItems(["1: Theoretical MaxUptake", "2: Fully Deuterated Sample"])
        form.addRow("Normalization Method:", self.dnyx_norm_method_combo)

        self.dnyx_d2o_perc_label = QLabel("D2O Percentage (0-100):")
        self.dnyx_d2o_perc_spin = QSpinBox()
        self.dnyx_d2o_perc_spin.setRange(0, 100)
        self.dnyx_d2o_perc_spin.setValue(90)
        form.addRow(self.dnyx_d2o_perc_label, self.dnyx_d2o_perc_spin)
        self.dnyx_norm_method_combo.currentIndexChanged.connect(lambda i: (self.dnyx_d2o_perc_label.setVisible(i==0), self.dnyx_d2o_perc_spin.setVisible(i==0)))

        layout.addLayout(form)
        run_button = QPushButton("Process DynamX File")
        run_button.setObjectName("run_button_dnyx")
        run_button.clicked.connect(self._run_process_dnyx)
        layout.addWidget(run_button)
        layout.addStretch()
        return tab

    def _create_cv_tab(self):
        tab = QWidget()
        layout = QVBoxLayout(tab)
        form = QFormLayout()
        self.cv_dexp_edit = QLineEdit()
        hb_cv_dexp = QHBoxLayout()
        hb_cv_dexp.addWidget(self.cv_dexp_edit)
        hb_cv_dexp.addWidget(QPushButton("Browse...", clicked=lambda: self.main_window._browse_file(self.cv_dexp_edit, "Dexp File")))
        form.addRow("Dexp File (--dexp):", hb_cv_dexp)

        self.cv_ass_edit = QLineEdit()
        hb_cv_ass = QHBoxLayout()
        hb_cv_ass.addWidget(self.cv_ass_edit)
        hb_cv_ass.addWidget(QPushButton("Browse...", clicked=lambda: self.main_window._browse_file(self.cv_ass_edit, "Assignments File")))
        form.addRow("Assignments File (--ass):", hb_cv_ass)

        self.cv_seq_edit = QLineEdit()
        hb_cv_seq = QHBoxLayout()
        hb_cv_seq.addWidget(self.cv_seq_edit)
        hb_cv_seq.addWidget(QPushButton("Browse...", clicked=lambda: self.main_window._browse_file(self.cv_seq_edit, "Sequence File")))
        form.addRow("Sequence File (--seq):", hb_cv_seq)

        self.cv_temp_spin = QDoubleSpinBox()
        self.cv_temp_spin.setRange(0, 500)
        self.cv_temp_spin.setValue(300)
        form.addRow("Temperature (--temp, K):", self.cv_temp_spin)

        self.cv_ph_spin = QDoubleSpinBox()
        self.cv_ph_spin.setRange(0, 14)
        self.cv_ph_spin.setValue(7.0)
        form.addRow("pH (--pH):", self.cv_ph_spin)

        layout.addLayout(form)
        run_button = QPushButton("Run Cross Validation")
        run_button.setObjectName("run_button_cv")
        run_button.clicked.connect(self._run_cross_validation)
        layout.addWidget(run_button)
        layout.addStretch()
        return tab

    def _create_desc_stats_tab(self):
        tab = QWidget()
        layout = QVBoxLayout(tab)
        info_label = QLabel("Analyzes results from replicate runs.\nPrefix is synced from the 'ExPfact Fitting' tab.")
        info_label.setStyleSheet("font-style: italic")
        layout.addWidget(info_label)

        form = QFormLayout()
        self.desc_stats_res_edit = QLineEdit()
        form.addRow("Results Prefix (--res):", self.desc_stats_res_edit)

        self.desc_stats_top_spin = QSpinBox()
        self.desc_stats_top_spin.setRange(1, 100)
        self.desc_stats_top_spin.setValue(50)
        form.addRow("Analyze Top % of Solutions (--top):", self.desc_stats_top_spin)

        layout.addLayout(form)
        run_button = QPushButton("Calculate Descriptive Statistics")
        run_button.setObjectName("run_button_desc_stats")
        run_button.clicked.connect(self._run_descriptive_stats)
        layout.addWidget(run_button)
        layout.addStretch()
        return tab

    def _create_clustering_tab(self):
        tab = QWidget()
        layout = QVBoxLayout(tab)
        form = QFormLayout()
        self.cluster_ass_edit = QLineEdit()
        hb_ass = QHBoxLayout()
        hb_ass.addWidget(self.cluster_ass_edit)
        hb_ass.addWidget(QPushButton("Browse...", clicked=lambda: self.main_window._browse_file(self.cluster_ass_edit, "Assignments File")))
        form.addRow("Assignments File (--ass):", hb_ass)

        self.cluster_all_sp_edit = QLineEdit("all.sp")
        hb_all_sp = QHBoxLayout()
        hb_all_sp.addWidget(self.cluster_all_sp_edit)
        hb_all_sp.addWidget(QPushButton("Browse...", clicked=lambda: self.main_window._browse_file(self.cluster_all_sp_edit, "all.sp Data File")))
        form.addRow("all.sp Data File (--all_sp):", hb_all_sp)

        layout.addLayout(form)
        run_button = QPushButton("Run Clustering (requires R & mclust)")
        run_button.setObjectName("run_button_clustering")
        run_button.clicked.connect(self._run_clustering)
        layout.addWidget(run_button)
        layout.addStretch()
        return tab

    def _create_generate_tab(self):
        tab = QWidget()
        layout = QVBoxLayout(tab)
        form = QFormLayout()

        self.gen_length_input = QSpinBox()
        self.gen_length_input.setRange(10, 10000)
        self.gen_length_input.setValue(100)
        form.addRow("Protein Sequence Length:", self.gen_length_input)

        self.gen_seed_input = QLineEdit()
        self.gen_seed_input.setPlaceholderText("Leave blank for random")
        form.addRow("Random Seed (optional):", self.gen_seed_input)

        self.gen_mode_combo = QComboBox()
        self.gen_mode_combo.addItems(["Random", "Overlapping"])
        form.addRow("Peptide Generation Mode:", self.gen_mode_combo)

        # --- Options for Random ---
        self.random_pep_options_widget = QWidget()
        random_pep_layout = QFormLayout(self.random_pep_options_widget)
        random_pep_layout.setContentsMargins(0, 0, 0, 0)
        self.gen_min_len_input = QSpinBox()
        self.gen_min_len_input.setRange(2, 100)
        self.gen_min_len_input.setValue(5)
        random_pep_layout.addRow("Min Peptide Length:", self.gen_min_len_input)
        self.gen_max_len_input = QSpinBox()
        self.gen_max_len_input.setRange(2, 100)
        self.gen_max_len_input.setValue(15)
        random_pep_layout.addRow("Max Peptide Length:", self.gen_max_len_input)

        # Peptide Count Mode Selection
        self.pep_count_mode_group = QGroupBox("Peptide Count Mode")
        pep_count_mode_layout = QHBoxLayout()
        self.gen_pep_count_exact_radio = QRadioButton("Exact Count")
        self.gen_pep_count_ratio_radio = QRadioButton("Ratio/Percentage")
        self.gen_pep_count_exact_radio.setChecked(True)
        pep_count_mode_layout.addWidget(self.gen_pep_count_exact_radio)
        pep_count_mode_layout.addWidget(self.gen_pep_count_ratio_radio)
        self.pep_count_mode_group.setLayout(pep_count_mode_layout)
        random_pep_layout.addRow(self.pep_count_mode_group)

        # Exact Count Input
        self.exact_count_widget = QWidget()
        exact_count_layout = QFormLayout(self.exact_count_widget)
        exact_count_layout.setContentsMargins(0, 0, 0, 0)
        self.gen_num_peptides_input = QSpinBox()
        self.gen_num_peptides_input.setRange(1, 10000)
        self.gen_num_peptides_input.setValue(100)
        exact_count_layout.addRow("Number of Peptides:", self.gen_num_peptides_input)
        random_pep_layout.addRow(self.exact_count_widget)

        # Ratio Input
        self.ratio_count_widget = QWidget()
        ratio_count_layout = QFormLayout(self.ratio_count_widget)
        ratio_count_layout.setContentsMargins(0, 0, 0, 0)
        self.gen_pep_ratio_input = QDoubleSpinBox()
        self.gen_pep_ratio_input.setRange(0.01, 10.0)
        self.gen_pep_ratio_input.setSingleStep(0.1)
        self.gen_pep_ratio_input.setDecimals(2)
        self.gen_pep_ratio_input.setValue(0.7)
        ratio_count_layout.addRow("Peptide Ratio (e.g., 0.7 = 70%):", self.gen_pep_ratio_input)
        random_pep_layout.addRow(self.ratio_count_widget)

        # Connect radio buttons to toggle visibility
        self.gen_pep_count_exact_radio.toggled.connect(self._toggle_pep_count_mode)
        self._toggle_pep_count_mode(True)  

        form.addRow(self.random_pep_options_widget)

        # --- Options for Overlapping ---
        self.overlapping_pep_options_widget = QWidget()
        overlapping_pep_layout = QFormLayout(self.overlapping_pep_options_widget)
        overlapping_pep_layout.setContentsMargins(0, 0, 0, 0)
        self.gen_peptide_len_input = QSpinBox()
        self.gen_peptide_len_input.setRange(2, 100)
        self.gen_peptide_len_input.setValue(2)
        overlapping_pep_layout.addRow("Peptide Length:", self.gen_peptide_len_input)

        # New options for ln(p) generation
        self.lnp_mode_group = QGroupBox("ln(p) Value Mode")
        lnp_mode_layout = QHBoxLayout()
        self.gen_lnp_random_radio = QRadioButton("Random")
        self.gen_lnp_fixed_radio = QRadioButton("Fixed")
        self.gen_lnp_random_radio.setChecked(True)
        lnp_mode_layout.addWidget(self.gen_lnp_random_radio)
        lnp_mode_layout.addWidget(self.gen_lnp_fixed_radio)
        self.lnp_mode_group.setLayout(lnp_mode_layout)
        overlapping_pep_layout.addRow(self.lnp_mode_group)

        self.fixed_lnp_widget = QWidget()
        fixed_lnp_layout = QFormLayout(self.fixed_lnp_widget)
        fixed_lnp_layout.setContentsMargins(0, 0, 0, 0)
        self.gen_fixed_lnp_input = QDoubleSpinBox()
        self.gen_fixed_lnp_input.setRange(-100.0, 100.0)
        self.gen_fixed_lnp_input.setValue(10.0)
        fixed_lnp_layout.addRow("Fixed ln(p) Value:", self.gen_fixed_lnp_input)
        overlapping_pep_layout.addRow(self.fixed_lnp_widget)
        
        self.gen_lnp_fixed_radio.toggled.connect(self.fixed_lnp_widget.setVisible)
        self.fixed_lnp_widget.setVisible(False)

        form.addRow(self.overlapping_pep_options_widget)

        self.gen_mode_combo.currentIndexChanged.connect(self._toggle_gen_mode_widgets)
        self._toggle_gen_mode_widgets(0) # Initial state

        layout.addLayout(form)
        generate_btn = QPushButton("Generate Dataset")
        generate_btn.setObjectName("run_button_generate_data")
        generate_btn.clicked.connect(self._run_generate_dataset)
        layout.addWidget(generate_btn)
        layout.addStretch()
        return tab

    def _toggle_gen_mode_widgets(self, index):
        is_random = (index == 0)
        self.random_pep_options_widget.setVisible(is_random)
        self.overlapping_pep_options_widget.setVisible(not is_random)

    def _toggle_pep_count_mode(self, exact_checked):
        """Toggle between exact count and ratio input widgets."""
        self.exact_count_widget.setVisible(exact_checked)
        self.ratio_count_widget.setVisible(not exact_checked)

    def _create_digestion_analysis_tab(self):
        tab = QWidget()
        layout = QVBoxLayout(tab)
        input_group = QGroupBox("Input Files")
        input_layout = QVBoxLayout(input_group)
        seq_form = QFormLayout()
        self.analysis_seq_edit = QLineEdit()
        hb_seq = QHBoxLayout()
        hb_seq.addWidget(self.analysis_seq_edit)
        hb_seq.addWidget(QPushButton("Browse...", clicked=lambda: self.main_window._browse_file(self.analysis_seq_edit, "Protein Sequence File")))
        seq_form.addRow("Protein Sequence File:", hb_seq)
        input_layout.addLayout(seq_form)

        input_layout.addWidget(QLabel("Peptide Assignment Files for Comparison:"))
        self.analysis_peptide_list = QListWidget()
        self.analysis_peptide_list.setMinimumHeight(80)
        input_layout.addWidget(self.analysis_peptide_list)
        list_buttons_layout = QHBoxLayout()
        add_button = QPushButton("Add...")
        add_button.clicked.connect(lambda: self.main_window._browse_multiple_files(self.analysis_peptide_list, "Select Peptide Files"))
        remove_button = QPushButton("Remove Selected")
        remove_button.clicked.connect(lambda: [self.analysis_peptide_list.takeItem(self.analysis_peptide_list.row(item)) for item in self.analysis_peptide_list.selectedItems()])
        list_buttons_layout.addWidget(add_button)
        list_buttons_layout.addWidget(remove_button)
        list_buttons_layout.addStretch()
        input_layout.addLayout(list_buttons_layout)
        layout.addWidget(input_group)

        run_options_layout = QHBoxLayout()
        self.plot_together_checkbox = QCheckBox("Plot datasets together in Single View")
        self.plot_together_checkbox.setChecked(False)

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
        run_options_layout.addWidget(self.plot_together_checkbox)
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
        prev_button.clicked.connect(lambda: self._cycle_analysis_plot(-1))
        next_button.clicked.connect(lambda: self._cycle_analysis_plot(1))
        nav_layout.addWidget(prev_button)
        nav_layout.addWidget(self.analysis_plot_title_label, 1)
        nav_layout.addWidget(next_button)
        single_view_layout.addLayout(nav_layout)
        single_view_layout.addWidget(self.analysis_plot_stack, 1)
        self.view_stack.addWidget(single_view_widget)

        grid_view_widget = QWidget()
        self.analysis_grid_layout = QGridLayout(grid_view_widget)
        self.view_stack.addWidget(grid_view_widget)
        self.single_view_radio.toggled.connect(self._toggle_analysis_view_mode)
        self.plot_together_checkbox.toggled.connect(lambda: self._update_digestion_plots(self.last_digestion_data))

        layout.addWidget(plot_group, 1)
        return tab

    # --- Script Execution Methods ---
    def _run_process_dnyx(self):
        args = [self.dnyx_csv_edit.text(), "--norm_method", self.dnyx_norm_method_combo.currentText().split(':')[0]]
        if self.dnyx_norm_method_combo.currentIndex() == 0:
            args.extend(["--d2o_perc", str(self.dnyx_d2o_perc_spin.value())])
        self.main_window._run_script("process_DnXcluster.py", args)

    def _run_cross_validation(self):
        args = ["--dexp", self.cv_dexp_edit.text(), "--ass", self.cv_ass_edit.text(), "--seq", self.cv_seq_edit.text(), "--temp", str(self.cv_temp_spin.value()), "--pH", str(self.cv_ph_spin.value())]
        self.main_window._run_script("cross_validation.py", args)

    def _run_descriptive_stats(self):
        args = ["--res", self.desc_stats_res_edit.text(), "--top", str(self.desc_stats_top_spin.value())]
        self.main_window._run_script("descriptive_statistics.py", args)

    def _run_clustering(self):
        args = ["--ass", self.cluster_ass_edit.text()]
        if self.cluster_all_sp_edit.text():
            args.extend(["--all_sp", self.cluster_all_sp_edit.text()])
        self.main_window._run_script("clustering.py", args)

    def _run_generate_dataset(self):
        args = ["--length", str(self.gen_length_input.value())]
        if self.gen_seed_input.text():
            args.extend(["--seed", self.gen_seed_input.text()])

        if self.gen_mode_combo.currentText() == "Random":
            args.extend([
                "--min_len", str(self.gen_min_len_input.value()),
                "--max_len", str(self.gen_max_len_input.value())
            ])
            if self.gen_pep_count_exact_radio.isChecked():
                args.extend(["--num_pep", str(self.gen_num_peptides_input.value())])
            else:  
                args.extend(["--pep_ratio", str(self.gen_pep_ratio_input.value())])
        else: 
            args.extend(["--peptide_length", str(self.gen_peptide_len_input.value())])
            if self.gen_lnp_fixed_radio.isChecked():
                args.extend(["--fixed_lnp", str(self.gen_fixed_lnp_input.value())])

        self.main_window._run_script("generate_dataset.py", args)

    def _run_digestion_analysis(self):
        seq_file = self.analysis_seq_edit.text()
        if not seq_file:
            QMessageBox.warning(self, "Input Error", "A protein sequence file is required.")
            return
        peptide_files = [self.analysis_peptide_list.item(i).text() for i in range(self.analysis_peptide_list.count())]
        if not peptide_files:
            QMessageBox.warning(self, "Input Error", "At least one peptide assignment file is required.")
            return
        args = ["--sequence", seq_file, "--peptides"] + peptide_files
        self.main_window._run_script("analyze_digestion.py", args)

    # --- Digestion Analysis Plotting ---
    def _create_plot_page(self, canvas):
        page = QWidget()
        layout = QVBoxLayout(page)
        toolbar = NavigationToolbar(canvas, page)
        layout.addWidget(toolbar)
        layout.addWidget(canvas)
        return page

    def _toggle_analysis_view_mode(self, checked):
        if self.single_view_radio.isChecked():
            self.view_stack.setCurrentIndex(0)
        else:
            self.view_stack.setCurrentIndex(1)

    def _update_digestion_plots(self, data):
        if data is None: return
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
        file_keys = [k for k in data.keys() if k not in ["protein_sequence_length", "error"]]
        if not file_keys: return
        seq_len = data["protein_sequence_length"]

        plot_functions = [self._plot_coverage_map, self._plot_redundancy, self._plot_length_distribution, self._plot_cleavage_preferences]
        plot_titles_base = ["Coverage Map", "Redundancy Plot", "Peptide Length Distribution", "Cleavage Site Preferences"]

        if self.plot_together_checkbox.isChecked() or len(file_keys) == 1:
            self.analysis_plot_titles = plot_titles_base
            for i, func in enumerate(plot_functions):
                canvas = MplCanvas()
                args = (canvas.axes, data, file_keys, seq_len) if i < 2 else (canvas.axes, data, file_keys)
                func(*args)
                canvas.fig.tight_layout()
                self.analysis_plot_stack.addWidget(self._create_plot_page(canvas))
        else:
            for base_title, func in zip(plot_titles_base, plot_functions):
                for key in file_keys:
                    canvas = MplCanvas()
                    args = (canvas.axes, data, [key], seq_len) if func in [self._plot_coverage_map, self._plot_redundancy] else (canvas.axes, data, [key])
                    func(*args)
                    title = f"{base_title}\n({os.path.basename(key)})"
                    canvas.axes.set_title(title)
                    canvas.fig.tight_layout()
                    self.analysis_plot_stack.addWidget(self._create_plot_page(canvas))
                    self.analysis_plot_titles.append(title)

        for i, func in enumerate(plot_functions):
            grid_canvas = MplCanvas()
            args = (grid_canvas.axes, data, file_keys, seq_len) if func in [self._plot_coverage_map, self._plot_redundancy] else (grid_canvas.axes, data, file_keys)
            func(*args)
            grid_canvas.fig.tight_layout()
            self.analysis_grid_layout.addWidget(self._create_plot_page(grid_canvas), i // 2, i % 2)

        # Restore the previous plot index if it's still valid
        if current_index < self.analysis_plot_stack.count():
            self.analysis_plot_stack.setCurrentIndex(current_index)
        else:
            self.analysis_plot_stack.setCurrentIndex(0)
        self._update_analysis_nav_ui()

    def _cycle_analysis_plot(self, direction):
        if not self.analysis_plot_stack.count(): return
        current_index = self.analysis_plot_stack.currentIndex()
        new_index = (current_index + direction) % self.analysis_plot_stack.count()
        self.analysis_plot_stack.setCurrentIndex(new_index)
        self._update_analysis_nav_ui()

    def _update_analysis_nav_ui(self):
        index = self.analysis_plot_stack.currentIndex()
        if index < len(self.analysis_plot_titles):
            self.analysis_plot_title_label.setText(f"Plot {index + 1} of {len(self.analysis_plot_titles)}: {self.analysis_plot_titles[index]}")

    def _plot_coverage_map(self, ax, data, file_keys, seq_len):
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
        legend_pos = self.legend_position_combo.currentText()
        ax.legend(handles=all_handles, loc=legend_pos)
        ax.grid(axis='x', linestyle='--', alpha=0.7)

    def _plot_redundancy(self, ax, data, file_keys, seq_len):
        colors = plt.colormaps.get_cmap('viridis')(np.linspace(0, 1, len(file_keys)))
        x_axis = np.arange(1, seq_len + 1)
        for i, key in enumerate(file_keys):
            ax.plot(x_axis, data[key]["redundancy_data"], label=os.path.basename(key), color=colors[i])
        ax.set_title("Residue Redundancy")
        ax.set_xlabel("Amino Acid Position")
        ax.set_ylabel("Redundancy (Coverage Count)")
        ax.set_xlim(0, seq_len + 1)
        legend_pos = self.legend_position_combo.currentText()
        ax.legend(loc=legend_pos)
        ax.grid(True, linestyle='--', alpha=0.7)

    def _plot_length_distribution(self, ax, data, file_keys):
        colors = plt.colormaps.get_cmap('viridis')(np.linspace(0, 1, len(file_keys)))
        labels = list(data[file_keys[0]]["length_distribution"].keys())
        x = np.arange(len(labels))
        num_files = len(file_keys)
        width = 0.8 / (num_files if num_files > 0 else 1)
        for i, key in enumerate(file_keys):
            counts = list(data[key]["length_distribution"].values())
            offset = width * i
            ax.bar(x + offset - (width * (num_files -1) / 2), counts, width, label=os.path.basename(key), color=colors[i])
        ax.set_title("Peptide Length Distribution")
        ax.set_xlabel("Peptide Length (Amino Acids)")
        ax.set_ylabel("Number of Peptides")
        ax.set_xticks(x)
        ax.set_xticklabels(labels)
        legend_pos = self.legend_position_combo.currentText()
        ax.legend(loc=legend_pos)

    def _plot_cleavage_preferences(self, ax, data, file_keys):
        colors = plt.colormaps.get_cmap('viridis')(np.linspace(0, 1, len(file_keys)))
        aa_labels = sorted(data[file_keys[0]]["cleavage_preferences"].keys())
        x = np.arange(len(aa_labels))
        num_files = len(file_keys)
        width = 0.8 / (num_files if num_files > 0 else 1)
        for i, key in enumerate(file_keys):
            counts = [data[key]["cleavage_counts"].get(aa, 0) for aa in aa_labels]
            offset = width * i
            rects = ax.bar(x + offset - (width * (num_files - 1) / 2), counts, width, label=os.path.basename(key), color=colors[i])
            ax.bar_label(rects, labels=[f'{c}' for c in counts], padding=3, fontsize=8)
        ax.set_title("Cleavage Site Preferences (P1 Position)")
        ax.set_xlabel("P1 Amino Acid")
        ax.set_ylabel("Cleavage Count")
        ax.set_xticks(x)
        ax.set_xticklabels(aa_labels)
        legend_pos = self.legend_position_combo.currentText()
        ax.legend(loc=legend_pos)
        if ax.get_ylim()[1] > 0:
            ax.set_ylim(top=ax.get_ylim()[1] * 1.15)