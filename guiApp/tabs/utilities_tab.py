"""
ExPfact Suite GUI - Utilities Tab

This module defines the user interface for the 'Utilities' tab.
This tab is a container for various helper scripts and analysis tools,
organized into a nested QTabWidget. Tools include DynamX file processing,
cross-validation, descriptive statistics, clustering, and dataset generation.
"""
import os
from PyQt6.QtWidgets import (
    QWidget, QVBoxLayout, QHBoxLayout, QFormLayout, QLabel, QLineEdit,
    QPushButton, QSpinBox, QDoubleSpinBox, QComboBox,
    QMessageBox, QGroupBox, QRadioButton, QTabWidget, QButtonGroup
)

class UtilitiesTab(QWidget):
    """
    A QWidget that contains a QTabWidget for various utility functions.
    """
    def __init__(self, main_window):
        super().__init__()
        self.main_window = main_window
        self._setup_ui()

    def _setup_ui(self):
        """Initializes and lays out the UI components for this tab."""
        main_layout = QVBoxLayout(self)
        util_tab_widget = QTabWidget(self)

        util_tab_widget.addTab(self._create_dnyx_tab(), "Process DynamX")
        util_tab_widget.addTab(self._create_cv_tab(), "Cross Validation")
        util_tab_widget.addTab(self._create_desc_stats_tab(), "Descriptive Statistics")
        util_tab_widget.addTab(self._create_clustering_tab(), "Clustering")
        util_tab_widget.addTab(self._create_generate_tab(), "Generate Dataset")

        main_layout.addWidget(util_tab_widget)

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

        # Input time unit
        input_time_layout = QHBoxLayout()
        self.dnyx_input_time_group = QButtonGroup(self)
        self.dnyx_input_time_sec = QRadioButton("sec")
        self.dnyx_input_time_min = QRadioButton("min")
        self.dnyx_input_time_hr = QRadioButton("hr")
        self.dnyx_input_time_group.addButton(self.dnyx_input_time_sec)
        self.dnyx_input_time_group.addButton(self.dnyx_input_time_min)
        self.dnyx_input_time_group.addButton(self.dnyx_input_time_hr)
        self.dnyx_input_time_min.setChecked(True)  # Default
        input_time_layout.addWidget(self.dnyx_input_time_sec)
        input_time_layout.addWidget(self.dnyx_input_time_min)
        input_time_layout.addWidget(self.dnyx_input_time_hr)
        input_time_layout.addStretch()
        form.addRow("Input Time Unit (CSV):", input_time_layout)

        # Output time unit
        output_time_layout = QHBoxLayout()
        self.dnyx_output_time_group = QButtonGroup(self)
        self.dnyx_output_time_sec = QRadioButton("sec")
        self.dnyx_output_time_min = QRadioButton("min")
        self.dnyx_output_time_hr = QRadioButton("hr")
        self.dnyx_output_time_group.addButton(self.dnyx_output_time_sec)
        self.dnyx_output_time_group.addButton(self.dnyx_output_time_min)
        self.dnyx_output_time_group.addButton(self.dnyx_output_time_hr)
        self.dnyx_output_time_hr.setChecked(True)  # Default
        output_time_layout.addWidget(self.dnyx_output_time_sec)
        output_time_layout.addWidget(self.dnyx_output_time_min)
        output_time_layout.addWidget(self.dnyx_output_time_hr)
        output_time_layout.addStretch()
        form.addRow("Output Time Unit (.dexp):", output_time_layout)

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

        # ln(p) Value Mode for Random
        self.lnp_mode_random_group = QGroupBox("ln(p) Value Mode")
        lnp_mode_random_layout = QHBoxLayout()
        self.gen_lnp_random_mode_radio = QRadioButton("Random")
        self.gen_lnp_fixed_mode_radio = QRadioButton("Fixed")
        self.gen_lnp_random_mode_radio.setChecked(True)
        lnp_mode_random_layout.addWidget(self.gen_lnp_random_mode_radio)
        lnp_mode_random_layout.addWidget(self.gen_lnp_fixed_mode_radio)
        self.lnp_mode_random_group.setLayout(lnp_mode_random_layout)
        random_pep_layout.addRow(self.lnp_mode_random_group)

        self.fixed_lnp_random_widget = QWidget()
        fixed_lnp_random_layout = QFormLayout(self.fixed_lnp_random_widget)
        fixed_lnp_random_layout.setContentsMargins(0, 0, 0, 0)
        self.gen_fixed_lnp_random_input = QDoubleSpinBox()
        self.gen_fixed_lnp_random_input.setRange(-100.0, 100.0)
        self.gen_fixed_lnp_random_input.setValue(10.0)
        fixed_lnp_random_layout.addRow("Fixed ln(p) Value:", self.gen_fixed_lnp_random_input)
        random_pep_layout.addRow(self.fixed_lnp_random_widget)

        self.gen_lnp_fixed_mode_radio.toggled.connect(self.fixed_lnp_random_widget.setVisible)
        self.fixed_lnp_random_widget.setVisible(False)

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

    # --- Script Execution Methods ---
    def _run_process_dnyx(self):
        args = [self.dnyx_csv_edit.text(), "--norm_method", self.dnyx_norm_method_combo.currentText().split(':')[0]]
        if self.dnyx_norm_method_combo.currentIndex() == 0:
            args.extend(["--d2o_perc", str(self.dnyx_d2o_perc_spin.value())])

        # Get selected input time unit
        if self.dnyx_input_time_sec.isChecked():
            input_time_unit = "sec"
        elif self.dnyx_input_time_min.isChecked():
            input_time_unit = "min"
        else:
            input_time_unit = "hr"
        args.extend(["--input_time_unit", input_time_unit])

        # Get selected output time unit
        if self.dnyx_output_time_sec.isChecked():
            output_time_unit = "sec"
        elif self.dnyx_output_time_min.isChecked():
            output_time_unit = "min"
        else:
            output_time_unit = "hr"
        args.extend(["--output_time_unit", output_time_unit])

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
            if self.gen_lnp_fixed_mode_radio.isChecked():
                args.extend(["--fixed_lnp", str(self.gen_fixed_lnp_random_input.value())])
        else:
            args.extend(["--peptide_length", str(self.gen_peptide_len_input.value())])
            if self.gen_lnp_fixed_radio.isChecked():
                args.extend(["--fixed_lnp", str(self.gen_fixed_lnp_input.value())])

        self.main_window._run_script("generate_dataset.py", args)
